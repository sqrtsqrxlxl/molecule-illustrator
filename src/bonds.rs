//! Bond kinds, bond drawing, double-bond placement, crossings, sprouting and
//! the bond-tool click rules (contract C1, work package WP1).
//!
//! Kind codes are documented on [`Bond`]. Double-bond position and the
//! front/back flag live in `Doc::bond_meta`, parallel to `Doc::bonds`.
use crate::{editor::Editor, model::*, render::Mark, style::DrawingStyle};
use eframe::egui::{self, emath::Rot2, Vec2 as V};
use std::f32::consts::{PI, TAU};

/// Bond-tool constraints (ChemDraw's Fixed Angles and Fixed Lengths).
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct BondTools {
    pub fixed_angles: bool,
    pub fixed_lengths: bool,
}
impl Default for BondTools {
    fn default() -> Self {
        Self {
            fixed_angles: true,
            fixed_lengths: true,
        }
    }
}
/// Angle grid used while dragging with Fixed Angles on.
pub const ANGLE_STEP: f32 = 15.;

pub fn kind_name(k: u8) -> &'static str {
    match k {
        1 => "Single",
        2 => "Double",
        3 => "Triple",
        4 => "Wedge",
        5 => "Hash wedge",
        6 => "Dashed",
        7 => "Wavy",
        8 => "Bold",
        9 => "Hash",
        10 => "Quadruple",
        11 => "Bold double",
        12 => "Dashed double",
        13 => "Aromatic",
        14 => "Dative",
        15 => "Hollow wedge",
        16 => "Bold wedge",
        17 => "H-bond",
        18 => "Either double",
        // Query bonds of the Multiple-bonds flyout (R4-5).
        32 => "Any bond (query)",
        36 => "Single or double (query)",
        40 => "Single or aromatic (query)",
        44 => "Double or aromatic (query)",
        _ => "Bond",
    }
}

pub fn settings_ui(e: &mut Editor, ui: &mut egui::Ui, s: &mut DrawingStyle) {
    ui.add(egui::Slider::new(&mut s.bond_length, 10.0..=200.).text("Bond length"));
    ui.add(egui::Slider::new(&mut s.chain_angle, 90.0..=180.).text("Chain angle (°)"));
    ui.checkbox(&mut e.bond_tools.fixed_lengths, "Fixed lengths  (Ctrl+L)");
    ui.checkbox(&mut e.bond_tools.fixed_angles, "Fixed angles, 15°  (Ctrl+E)");
}
impl Editor {
    pub fn toggle_fixed_angles(&mut self) {
        self.bond_tools.fixed_angles ^= true;
        self.status = format!(
            "Fixed angles {}",
            if self.bond_tools.fixed_angles { "on" } else { "off" }
        )
    }
    pub fn toggle_fixed_lengths(&mut self) {
        self.bond_tools.fixed_lengths ^= true;
        self.status = format!(
            "Fixed lengths {}",
            if self.bond_tools.fixed_lengths { "on" } else { "off" }
        )
    }
    /// End point of a bond dragged from `a` toward `q` under the current
    /// constraints. `free` (Alt) lifts both.
    pub fn bond_end(&self, d: &Doc, a: V, q: V, free: bool) -> V {
        let v = q - a;
        let dir = if free || !self.bond_tools.fixed_angles {
            v.normalized()
        } else {
            let step = ANGLE_STEP.to_radians();
            V::angled((v.angle() / step).round() * step)
        };
        let len = if free || !self.bond_tools.fixed_lengths {
            v.length()
        } else {
            // An atom's Object Settings fixed length (R4-3).
            crate::objsettings::length_at(d, a)
        };
        a + dir * len
    }
}

/// Adjacency: for each atom, (neighbor, bond index).
pub struct Graph {
    pub adj: Vec<Vec<(usize, usize)>>,
    /// Bonds drawn as part of a valid delocalized ring (`aromatic::in_circle`).
    circle: Vec<bool>,
}
impl Graph {
    pub fn new(d: &Doc) -> Self {
        let mut adj = vec![vec![]; d.atoms.len()];
        for (k, b) in d.bonds.iter().enumerate() {
            if b.0 < adj.len() && b.1 < adj.len() {
                adj[b.0].push((b.1, k));
                adj[b.1].push((b.0, k))
            }
        }
        let mut g = Self {
            adj,
            circle: vec![false; d.bonds.len()],
        };
        for r in &d.ring_circles {
            let n = r.len();
            let edges: Option<Vec<usize>> = (0..n)
                .map(|k| g.bond(r[k], r[(k + 1) % n]).filter(|&e| d.bonds[e].2 == 13))
                .collect();
            if let Some(edges) = edges.filter(|_| n >= 3) {
                for e in edges {
                    g.circle[e] = true
                }
            }
        }
        g
    }
    /// Bond between atoms `a` and `b` (like `Doc::find`, without scanning
    /// every bond).
    pub fn bond(&self, a: usize, b: usize) -> Option<usize> {
        self.adj.get(a)?.iter().find(|x| x.0 == b).map(|x| x.1)
    }
    /// Shortest atom path `from` .. `to` that avoids bond `skip` and banned
    /// atoms. The search is depth-limited, so it keeps its own small map
    /// instead of arrays the size of the drawing (it runs for every double
    /// bond on every frame).
    fn path(&self, from: usize, to: usize, skip: usize, banned: &[usize]) -> Option<Vec<usize>> {
        let mut prev: std::collections::HashMap<usize, (usize, usize)> =
            std::collections::HashMap::from([(from, (from, 0))]);
        let mut queue = std::collections::VecDeque::from([from]);
        while let Some(x) = queue.pop_front() {
            if x == to {
                let mut out = vec![to];
                let mut y = to;
                while y != from {
                    y = prev[&y].0;
                    out.push(y)
                }
                out.reverse();
                return Some(out);
            }
            let depth = prev[&x].1;
            if depth >= 11 {
                continue;
            }
            for &(y, k) in &self.adj[x] {
                if k != skip && !prev.contains_key(&y) && !banned.contains(&y) {
                    prev.insert(y, (x, depth + 1));
                    queue.push_back(y)
                }
            }
        }
        None
    }
    /// Up to two smallest rings through bond `i` (one on each side for a
    /// ring-fusion bond), as atom lists.
    pub fn rings(&self, d: &Doc, i: usize) -> Vec<Vec<usize>> {
        let Bond(a, b, _) = d.bonds[i];
        let mut out = vec![];
        if let Some(first) = self.path(a, b, i, &[]) {
            let banned = first[1..first.len() - 1].to_vec();
            out.push(first);
            if let Some(second) = self.path(a, b, i, &banned) {
                out.push(second)
            }
        }
        out
    }
}
fn cross(a: V, b: V) -> f32 {
    a.x * b.y - a.y * b.x
}
fn centroid(d: &Doc, ring: &[usize]) -> V {
    ring.iter().fold(V::ZERO, |s, &x| s + d.atoms[x].p) / ring.len() as f32
}
/// Visual side of the second line of a double bond: `1.` on the left of
/// `.0` -> `.1` (the `rot90` normal), `-1.` on the right, `0.` centered.
pub fn double_side(d: &Doc, g: &Graph, i: usize) -> f32 {
    match d.meta(i).pos {
        DoublePos::Left => 1.,
        DoublePos::Right => -1.,
        DoublePos::Center => 0.,
        DoublePos::Auto => auto_side(d, g, i),
    }
}
fn auto_side(d: &Doc, g: &Graph, i: usize) -> f32 {
    let Bond(a, b, _) = d.bonds[i];
    let (pa, pb) = (d.atoms[a].p, d.atoms[b].p);
    let n = (pb - pa).normalized().rot90();
    let mid = (pa + pb) * 0.5;
    let rings = g.rings(d, i);
    if !rings.is_empty() {
        // Prefer the ring with more multiple bonds (the aromatic one), then the smaller.
        let pi = |r: &Vec<usize>| {
            (0..r.len())
                .filter(|&k| {
                    g.bond(r[k], r[(k + 1) % r.len()])
                        .is_some_and(|e| e != i && bond_order(d.bonds[e].2) >= 1.5)
                })
                .count()
        };
        let best = rings
            .iter()
            .enumerate()
            .max_by_key(|(k, r)| (pi(r), usize::MAX - r.len(), usize::MAX - k))
            .map(|x| x.1)
            .unwrap();
        return if (centroid(d, best) - mid).dot(n) >= 0. {
            1.
        } else {
            -1.
        };
    }
    if g.adj[a].len() <= 1 || g.adj[b].len() <= 1 {
        return 0.;
    }
    let mut side = 0.;
    for (end, other) in [(a, b), (b, a)] {
        for &(x, _) in &g.adj[end] {
            if x != other {
                side += (d.atoms[x].p - d.atoms[end].p).dot(n).signum()
            }
        }
    }
    if side > 0. {
        1.
    } else {
        -1.
    }
}

#[derive(Clone, Copy, PartialEq)]
enum Stroke {
    Plain,
    Dashed,
    Bold,
}
fn line(out: &mut Vec<Mark>, a: V, b: V, s: Stroke, style: &DrawingStyle) {
    match s {
        Stroke::Plain => out.push(Mark::Line(a, b)),
        Stroke::Dashed => {
            let c = ((b - a).length() / 8.).round().clamp(3., 12.);
            for i in 0..c as usize {
                let t = i as f32 / c;
                out.push(Mark::Line(a + (b - a) * t, a + (b - a) * (t + 0.55 / c)))
            }
        }
        Stroke::Bold => {
            let n = (b - a).normalized().rot90() * style.bold * 0.5;
            out.push(Mark::Head(a + n, b + n, b - n));
            out.push(Mark::Head(a + n, a - n, b - n))
        }
    }
}
/// Two-line bond: `main` stays on the bond axis unless centered; `second`
/// is the offset (inner) line.
fn double(out: &mut Vec<Mark>, a: V, b: V, side: f32, main: Stroke, second: Stroke, s: &DrawingStyle) {
    let dir = (b - a).normalized();
    let n = dir.rot90();
    if side == 0. {
        let o = n * s.spacing * 0.5;
        line(out, a - o, b - o, main, s);
        line(out, a + o, b + o, second, s);
    } else {
        let o = n * s.spacing * 1.2 * side;
        let inset = dir * (s.spacing * 0.8).min((b - a).length() * 0.2);
        line(out, a, b, main, s);
        line(out, a + inset + o, b - inset + o, second, s);
    }
}

/// Marks of bond `i`. `visible(atom)` says whether the atom shows a label
/// (bonds stop short of labels).
pub fn bond_marks(d: &Doc, g: &Graph, i: usize, visible: &dyn Fn(usize) -> bool) -> Vec<Mark> {
    use Mark::*;
    let style = d.style;
    let Bond(i0, j0, k) = d.bonds[i];
    let k = crate::visual_fix::drawn_kind(d, i, k);
    if let Some(marks) = crate::visual_fix::bridge_marks(d, g, i, visible) {
        return marks;
    }
    let (mut a, mut b) = (d.atoms[i0].p, d.atoms[j0].p);
    // Bonds to multicenter / variable attachment nodes (crate::attach).
    if let Some(p) = crate::attach::bond_end(d, i0, b) {
        a = p
    }
    if let Some(p) = crate::attach::bond_end(d, j0, a) {
        b = p
    }
    // A bond attached to one character of a label (ChemDraw BeginAttach /
    // EndAttach, R8-4) leaves from that character.
    let attach = crate::label_attach::ends(d, i, (i0, j0), &g.adj, visible);
    if let Some((p, _)) = attach[0] {
        a = p
    }
    if let Some((p, _)) = attach[1] {
        b = p
    }
    let dir = (b - a).normalized();
    let n = dir.rot90();
    if let Some((_, half)) = attach[0] {
        a += dir * crate::label_attach::clip(half, dir, d.style.label)
    } else if visible(i0) {
        a += dir * crate::labels::clip_nb(d, i0, dir, &g.adj[i0])
    } else if let Some(r) = crate::newman::clip(d, i0, dir) {
        // The back atom of a Newman projection (R8-O).
        a += dir * r
    }
    if let Some((_, half)) = attach[1] {
        b -= dir * crate::label_attach::clip(half, -dir, d.style.label)
    } else if visible(j0) {
        b -= dir * crate::labels::clip_nb(d, j0, -dir, &g.adj[j0])
    } else if let Some(r) = crate::newman::clip(d, j0, -dir) {
        b -= dir * r
    }
    let mut items = vec![];
    let parallel = |items: &mut Vec<Mark>, count: usize| {
        for m in 0..count {
            let offset = n * (m as f32 - (count - 1) as f32 / 2.) * style.spacing;
            items.push(Line(a + offset, b + offset))
        }
    };
    match k {
        20.. => items.extend(crate::query::bond_lines(a, b, k, style.spacing)),
        2 => double(&mut items, a, b, double_side(d, g, i), Stroke::Plain, Stroke::Plain, &style),
        11 => double(&mut items, a, b, double_side(d, g, i), Stroke::Bold, Stroke::Plain, &style),
        12 => double(&mut items, a, b, double_side(d, g, i), Stroke::Plain, Stroke::Dashed, &style),
        13 if g.circle.get(i).copied().unwrap_or(false) => parallel(&mut items, 1),
        13 => double(&mut items, a, b, double_side(d, g, i), Stroke::Dashed, Stroke::Dashed, &style),
        3 => parallel(&mut items, 3),
        10 => parallel(&mut items, 4),
        6 => {
            for i in 0..6 {
                let x = a + (b - a) * (i as f32 / 6.);
                items.push(Line(x, x + (b - a) / 10.))
            }
        }
        7 => {
            let mut prev = a;
            for i in 1..=48 {
                let t = i as f32 / 48.;
                let pt = a + (b - a) * t + n * 3. * (t * TAU * 4.).sin();
                items.push(Line(prev, pt));
                prev = pt
            }
        }
        8 => line(&mut items, a, b, Stroke::Bold, &style),
        9 => {
            let c = crate::docstyle::hash_count(&style, (b - a).length(), 6);
            for i in 0..=c {
                let x = a + (b - a) * (i as f32 / c as f32);
                items.push(Line(x + n * 4., x - n * 4.))
            }
        }
        4 => items.push(Head(a, b + n * 5., b - n * 5.)),
        5 => {
            let c = crate::docstyle::hash_count(&style, (b - a).length(), 7);
            for x in 1..=c {
                let t = x as f32 / c as f32;
                let p = a + (b - a) * t;
                items.push(Line(p + n * t * 5., p - n * t * 5.))
            }
        }
        14 => {
            // Dative: arrow from donor `.0` to acceptor `.1`.
            let h = ((b - a).length() * 0.3).min(9.);
            let w = h * 0.4;
            let base = b - dir * h;
            items.push(Line(a, base));
            items.push(Head(b, base + n * w, base - n * w))
        }
        15 => {
            let pen = crate::figures::Pen {
                width: style.stroke,
                rgb: style.ink,
                outline: true,
                filled: false,
                dashed: false,
                ..Default::default()
            };
            items.push(Path(vec![a, b + n * 5., b - n * 5., a], pen))
        }
        16 => {
            let (w0, w1) = (style.bold * 0.5, 5. + style.bold * 0.5);
            items.push(Head(a + n * w0, b + n * w1, b - n * w1));
            items.push(Head(a + n * w0, a - n * w0, b - n * w1))
        }
        17 => {
            let c = ((b - a).length() / 4.).round().max(2.) as usize;
            for x in 0..=c {
                let t = x as f32 / c as f32;
                items.push(Dot(a + (b - a) * t, style.stroke * 0.6, style.color()))
            }
        }
        18 => {
            let o = n * style.spacing * 0.5;
            items.push(Line(a + o, b - o));
            items.push(Line(a - o, b + o))
        }
        _ => parallel(&mut items, 1),
    }
    items
}

/// Bond marks for the whole document, with gaps cut into rear bonds where
/// two bonds cross.
#[cfg(test)]
pub fn marks(d: &Doc, visible: &dyn Fn(usize) -> bool) -> Vec<Mark> {
    marks_per_bond(d, visible).into_iter().flatten().collect()
}
/// Bond marks grouped by bond (`[i]` draws bond `i`), crossing gaps cut;
/// `crate::colors` colours them per bond.
pub fn marks_per_bond(d: &Doc, visible: &dyn Fn(usize) -> bool) -> Vec<Vec<Mark>> {
    let g = Graph::new(d);
    let mut per: Vec<Vec<Mark>> = (0..d.bonds.len())
        .map(|i| bond_marks(d, &g, i, visible))
        .collect();
    for (rear, front, x, sin) in crossings(d) {
        let r = (half_width(d.bonds[front].2, &d.style) + (d.style.spacing * 0.5).max(2.))
            / sin.max(0.35);
        per[rear] = cut(std::mem::take(&mut per[rear]), x, r)
    }
    per
}
fn half_width(k: u8, s: &DrawingStyle) -> f32 {
    match k {
        2 | 11 | 12 | 13 | 18 => s.spacing * 1.2,
        3 => s.spacing,
        10 => s.spacing * 1.5,
        4 | 5 | 7 | 9 | 15 | 16 => 3.5,
        8 => s.bold * 0.5,
        _ => s.stroke * 0.5,
    }
}
/// Remove the parts of line and dot marks inside the disk (`x`, `r`).
fn cut(marks: Vec<Mark>, x: V, r: f32) -> Vec<Mark> {
    let mut out = vec![];
    for m in marks {
        match m {
            Mark::Line(p, q) => {
                let v = q - p;
                let (aa, bb, cc) = (v.dot(v), 2. * v.dot(p - x), (p - x).dot(p - x) - r * r);
                let disc = bb * bb - 4. * aa * cc;
                if aa < 1e-6 || disc <= 0. {
                    out.push(Mark::Line(p, q));
                    continue;
                }
                let t1 = (-bb - disc.sqrt()) / (2. * aa);
                let t2 = (-bb + disc.sqrt()) / (2. * aa);
                if t2 <= 0. || t1 >= 1. {
                    out.push(Mark::Line(p, q));
                    continue;
                }
                if t1 > 0. {
                    out.push(Mark::Line(p, p + v * t1))
                }
                if t2 < 1. {
                    out.push(Mark::Line(p + v * t2, q))
                }
            }
            Mark::Dot(p, ..) if (p - x).length() < r => {}
            m => out.push(m),
        }
    }
    out
}
/// Interior intersection parameters of segments `a`-`b` and `c`-`e`.
fn intersect(a: V, b: V, c: V, e: V) -> Option<(f32, f32)> {
    let (r, s) = (b - a, e - c);
    let den = cross(r, s);
    if den.abs() < 1e-6 {
        return None;
    }
    let t = cross(c - a, s) / den;
    let u = cross(c - a, r) / den;
    (0.02..0.98).contains(&t).then_some(())?;
    (0.02..0.98).contains(&u).then_some((t, u))
}
fn crosses(d: &Doc, i: usize, j: usize) -> Option<(V, f32)> {
    let (x, y) = (&d.bonds[i], &d.bonds[j]);
    if x.0 == y.0 || x.0 == y.1 || x.1 == y.0 || x.1 == y.1 {
        return None;
    }
    // Bonds to attachment nodes pass over their ring without gaps.
    if crate::attach::touches(d, x) || crate::attach::touches(d, y) {
        return None;
    }
    let (a, b, c, e) = (d.atoms[x.0].p, d.atoms[x.1].p, d.atoms[y.0].p, d.atoms[y.1].p);
    let (t, _) = intersect(a, b, c, e)?;
    let sin = cross((b - a).normalized(), (e - c).normalized()).abs();
    Some((a + (b - a) * t, sin))
}
/// Bonds that cross bond `i`.
pub fn crossing(d: &Doc, i: usize) -> Vec<usize> {
    (0..d.bonds.len())
        .filter(|&j| j != i && crosses(d, i, j).is_some())
        .collect()
}
/// Every crossing as (rear bond, front bond, point, sine of the angle). The
/// bond flagged `front` wins; otherwise the later-drawn bond is in front.
pub fn crossings(d: &Doc) -> Vec<(usize, usize, V, f32)> {
    let span = |i: usize| {
        let (a, b) = (d.atoms[d.bonds[i].0].p.x, d.atoms[d.bonds[i].1].p.x);
        (a.min(b), a.max(b))
    };
    let mut order: Vec<usize> = (0..d.bonds.len()).collect();
    order.sort_by(|&x, &y| span(x).0.total_cmp(&span(y).0));
    let mut out = vec![];
    for (n, &i) in order.iter().enumerate() {
        let hi = span(i).1;
        for &j in &order[n + 1..] {
            if span(j).0 > hi {
                break;
            }
            if let Some((x, sin)) = crosses(d, i, j) {
                let (lo, hi) = (i.min(j), i.max(j));
                let (fl, fh) = (d.meta(lo).front, d.meta(hi).front);
                let (rear, front) = if fl && !fh { (hi, lo) } else { (lo, hi) };
                out.push((rear, front, x, sin))
            }
        }
    }
    out
}

/// What a bond tool does when it clicks an existing bond.
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum Click {
    Set(u8),
    Reverse,
    CyclePos,
    Nothing,
}
/// ChemDraw click rules for bond tool `tool` on a bond of kind `kind`.
pub fn click_rule(tool: u8, kind: u8) -> Click {
    use Click::*;
    match tool {
        1 => match kind {
            1 => Set(2),
            2 => CyclePos,
            11 | 12 | 13 | 18 => Set(2),
            3 | 10 => Nothing,
            _ => Set(1),
        },
        2 => match kind {
            2 => CyclePos,
            _ => Set(2),
        },
        6 => match kind {
            2 | 11 => Set(12),
            12 => Set(13),
            6 | 13 => Nothing,
            _ => Set(6),
        },
        8 => match kind {
            2 | 12 | 13 => Set(11),
            8 | 11 => Nothing,
            _ => Set(8),
        },
        7 => match kind {
            7 => Set(2),
            2 => Set(18),
            18 => Nothing,
            _ => Set(7),
        },
        4 | 5 | 14 | 15 | 16 if kind == tool => Reverse,
        11..=13 if kind == tool => CyclePos,
        t if kind == t => Nothing,
        t => Set(t),
    }
}
/// New kind when the solid, dashed or bold tool is dragged end to end over an
/// existing bond: single -> double -> triple -> quadruple -> single.
pub fn raise_rule(tool: u8, kind: u8) -> Option<u8> {
    let order = bond_order(kind).round().max(1.) as u8;
    let (single, double) = match tool {
        1 => (1, 2),
        6 => (6, 12),
        8 => (8, 11),
        _ => return None,
    };
    Some(match order {
        1 => double,
        2 => 3,
        3 => 10,
        _ => single,
    })
}
impl Doc {
    /// Apply a bond-tool click to bond `i`.
    pub fn click_bond(&mut self, i: usize, tool: u8) {
        match click_rule(tool, self.bonds[i].2) {
            Click::Set(k) => self.set_kind(i, k),
            Click::Reverse => {
                let b = &mut self.bonds[i];
                std::mem::swap(&mut b.0, &mut b.1);
                let m = self.meta_mut(i);
                m.pos = match m.pos {
                    DoublePos::Left => DoublePos::Right,
                    DoublePos::Right => DoublePos::Left,
                    p => p,
                }
            }
            Click::CyclePos => {
                let side = double_side(self, &Graph::new(self), i);
                let next = if side < 0. {
                    DoublePos::Left
                } else if side > 0. {
                    DoublePos::Center
                } else {
                    DoublePos::Right
                };
                self.set_double_pos(i, next)
            }
            Click::Nothing => {}
        }
    }
    /// Eraser on a bond: lower the order by one, deleting a single bond.
    pub fn erase_bond(&mut self, i: usize) {
        match self.bonds[i].2 {
            3 => self.set_kind(i, 2),
            10 => self.set_kind(i, 3),
            2 | 11 | 12 | 13 | 18 => self.set_kind(i, 1),
            _ => self.remove_bond(i),
        }
    }
    /// Offset (length `bond_length`) for a bond sprouted from atom `i`.
    #[allow(dead_code)] // contract C1 API for hotkey sprouting (WP2)
    pub fn sprout_dir(&self, i: usize) -> V {
        self.sprout_plan(i).0
    }
    /// Direction of the next bond from atom `i`, plus pendant atoms to move
    /// so that a fourth substituent fits (ChemDraw's quaternary cross).
    fn sprout_plan(&self, i: usize) -> (V, Vec<(usize, V)>) {
        let g = Graph::new(self);
        let len = self.bond_length();
        let p = self.atoms[i].p;
        let nb: Vec<usize> = g.adj[i].iter().map(|x| x.0).collect();
        let angle = |j: usize| (self.atoms[j].p - p).angle();
        match nb.len() {
            0 => (V::angled(-PI / 6.) * len, vec![]),
            1 => {
                // Chain angle 120°, continuing the zig-zag away from the grandparent.
                let n = nb[0];
                let u = p - self.atoms[n].p;
                let back = -u.normalized();
                let c1 = Rot2::from_angle(2. * PI / 3.) * back;
                let c2 = Rot2::from_angle(-2. * PI / 3.) * back;
                let side: f32 = g.adj[n]
                    .iter()
                    .filter(|x| x.0 != i)
                    .map(|x| cross(u, self.atoms[x.0].p - self.atoms[n].p).signum())
                    .sum();
                let pick = if side != 0. {
                    if cross(u, c1) * side < 0. {
                        c1
                    } else {
                        c2
                    }
                } else if (c1.x - c2.x).abs() > 1e-3 {
                    if c1.x > c2.x {
                        c1
                    } else {
                        c2
                    }
                } else if c1.y < c2.y {
                    c1
                } else {
                    c2
                };
                (pick * len, vec![])
            }
            3 if nb.iter().any(|&j| g.adj[j].len() == 1) => {
                let mut pend: Vec<usize> =
                    nb.iter().copied().filter(|&j| g.adj[j].len() == 1).collect();
                let mut fixed: Vec<usize> =
                    nb.iter().copied().filter(|&j| g.adj[j].len() != 1).collect();
                if fixed.is_empty() {
                    fixed.push(pend.remove(0))
                }
                let mut fa: Vec<f32> = fixed.iter().map(|&j| angle(j)).collect();
                fa.sort_by(f32::total_cmp);
                let (start, gap) = largest_gap(&fa);
                let m = pend.len() + 1;
                let mut slots: Vec<f32> = if m == 2 && gap >= PI - 1e-3 {
                    let mid = start + gap / 2.;
                    vec![mid - PI / 4., mid + PI / 4.]
                } else {
                    (1..=m).map(|k| start + gap * k as f32 / (m + 1) as f32).collect()
                };
                let mut moves = vec![];
                for j in pend {
                    let cur = angle(j);
                    let diff = |s: f32| (s - cur + PI).rem_euclid(TAU) - PI;
                    let k = (0..slots.len())
                        .min_by(|&x, &y| diff(slots[x]).abs().total_cmp(&diff(slots[y]).abs()))
                        .unwrap();
                    let s = slots.remove(k);
                    moves.push((j, p + V::angled(s) * (self.atoms[j].p - p).length()))
                }
                (V::angled(slots[0]) * len, moves)
            }
            _ => {
                let mut a: Vec<f32> = nb.iter().map(|&j| angle(j)).collect();
                a.sort_by(f32::total_cmp);
                let (start, gap) = largest_gap(&a);
                (V::angled(start + gap / 2.) * len, vec![])
            }
        }
    }
    /// Add a bond of kind `k` from atom `i` in the sprout direction; returns
    /// the new (or merged) atom.
    pub fn sprout(&mut self, i: usize, k: u8) -> usize {
        let (dir, moves) = self.sprout_plan(i);
        for (j, p) in moves {
            self.atoms[j].p = p
        }
        let j = self.vertex(self.atoms[i].p + dir);
        self.link(i, j, k);
        j
    }
}
/// Start angle and size of the largest angular gap between sorted angles.
fn largest_gap(a: &[f32]) -> (f32, f32) {
    let n = a.len();
    (0..n)
        .map(|k| {
            let mut gap = (a[(k + 1) % n] - a[k]).rem_euclid(TAU);
            if gap < 1e-4 {
                gap = TAU
            }
            (a[k], gap)
        })
        .max_by(|x, y| x.1.total_cmp(&y.1))
        .unwrap_or((0., TAU))
}

/// True when atom `i` draws a label (for the label part of the hit radius).
fn label_shown(d: &Doc, i: usize) -> bool {
    let a = &d.atoms[i];
    a.show_c.unwrap_or(d.style.show_c) || a.e != "C" || a.q != 0 || a.isotope != 0 || crate::query::relabeled(a)
}
/// Atom pick radius in world units: the hover tolerance (Preferences, default
/// 5 screen pixels, `prefs::hover_px`) plus the label
/// radius (unlabeled atoms get 3 px extra), capped so bonds stay pickable.
pub fn atom_radius(d: &Doc, i: usize, zoom: f32) -> f32 {
    let px = crate::prefs::hover_px();
    let zoom = zoom.max(1e-3);
    let r = if label_shown(d, i) {
        px / zoom + d.style.label * 0.5
    } else {
        (px + 3.) / zoom
    };
    r.min(0.3 * d.bond_length().max(L))
}
pub fn pick_atom(d: &Doc, p: V, zoom: f32) -> Option<usize> {
    (0..d.atoms.len())
        .map(|i| (i, (d.atoms[i].p - p).length()))
        .filter(|&(i, dist)| dist < atom_radius(d, i, zoom))
        .min_by(|x, y| x.1.total_cmp(&y.1))
        .map(|x| x.0)
}
pub fn pick_bond(d: &Doc, p: V, zoom: f32) -> Option<usize> {
    let tol = crate::prefs::hover_px() / zoom.max(1e-3);
    d.bonds
        .iter()
        .enumerate()
        .map(|(i, b)| (i, segment(p, d.atoms[b.0].p, d.atoms[b.1].p)))
        .filter(|x| x.1 < tol)
        .min_by(|x, y| x.1.total_cmp(&y.1))
        .map(|x| x.0)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::editor::{hit_zoom, Hit, Tool};
    use eframe::egui::vec2;

    fn pair(k: u8) -> Doc {
        let mut d = Doc::default();
        d.add(vec2(0., 0.), "C");
        d.add(vec2(L, 0.), "C");
        d.link(0, 1, k);
        d
    }
    fn lines(m: &[Mark]) -> usize {
        m.iter().filter(|x| matches!(x, Mark::Line(..))).count()
    }
    fn heads(m: &[Mark]) -> usize {
        m.iter().filter(|x| matches!(x, Mark::Head(..))).count()
    }
    fn dots(m: &[Mark]) -> usize {
        m.iter().filter(|x| matches!(x, Mark::Dot(..))).count()
    }
    fn paths(m: &[Mark]) -> usize {
        m.iter().filter(|x| matches!(x, Mark::Path(..))).count()
    }
    fn of(d: &Doc, i: usize) -> Vec<Mark> {
        bond_marks(d, &Graph::new(d), i, &|_| false)
    }

    #[test]
    fn new_kinds_have_their_marks() {
        // (kind, lines, polygons, dots, paths)
        for (k, l, h, dt, p) in [
            (10, 4, 0, 0, 0),
            (11, 1, 2, 0, 0),
            (13, 0, 0, 0, 0),
            (14, 1, 1, 0, 0),
            (15, 0, 0, 0, 1),
            (16, 0, 2, 0, 0),
            (18, 2, 0, 0, 0),
        ] {
            let m = of(&pair(k), 0);
            if k == 13 {
                // Two dashed lines: many short segments, no solid line.
                assert!(lines(&m) >= 6 && heads(&m) == 0, "kind {k}");
                continue;
            }
            assert_eq!((lines(&m), heads(&m), dots(&m), paths(&m)), (l, h, dt, p), "kind {k}");
        }
        // Tautomeric: one full-length solid line plus dashes.
        let m = of(&pair(12), 0);
        let full = m
            .iter()
            .filter(|x| matches!(x, Mark::Line(a, b) if (*b - *a).length() > 40.))
            .count();
        assert_eq!(full, 1);
        assert!(lines(&m) >= 4);
        // H-bond: dotted only.
        let m = of(&pair(17), 0);
        assert!(dots(&m) >= 5 && lines(&m) == 0 && heads(&m) == 0);
        // Double-either: the two lines cross.
        if let [Mark::Line(a, b), Mark::Line(c, e)] = &of(&pair(18), 0)[..] {
            assert!(intersect(*a, *b, *c, *e).is_some())
        } else {
            panic!()
        }
        // Quadruple: four parallel lines.
        for m in of(&pair(10), 0) {
            if let Mark::Line(a, b) = m {
                assert!(((b - a).normalized().y).abs() < 1e-4)
            }
        }
    }

    #[test]
    fn every_kind_is_distinct_in_svg() {
        let mut seen = std::collections::HashSet::new();
        for k in 1..=MAX_BOND_KIND {
            let svg = pair(k).svg(false);
            roxmltree::Document::parse(&svg).unwrap();
            let count = |t: &str| svg.matches(t).count();
            // Sum of path lengths and polygon areas tells same-count kinds apart.
            let doc = pair(k);
            let mut geo = 0.;
            for m in of(&doc, 0) {
                match m {
                    Mark::Line(a, b) => geo += (b - a).length(),
                    Mark::Head(a, b, c) => geo += cross(b - a, c - a).abs() * 0.5,
                    _ => {}
                }
            }
            let sig = (
                count("<path"),
                count("<polygon"),
                count("<circle"),
                count("<polyline"),
                (geo * 10.).round() as i64,
            );
            assert!(sig.0 + sig.1 + sig.2 + sig.3 > 0, "kind {k} draws nothing");
            assert!(seen.insert(sig), "kind {k} looks like another kind: {sig:?}");
        }
        // Gallery of every kind plus naphthalene and a crossing, for eyeballing.
        if let Ok(path) = std::env::var("BONDPAPER_BONDS") {
            let mut g = naphthalene();
            for k in 1..=MAX_BOND_KIND {
                let x = 150. + (k as f32 - 1.) % 6. * 70.;
                let y = -60. + ((k - 1) / 6) as f32 * 60.;
                let a = g.add(vec2(x, y), "C");
                let b = g.add(vec2(x + L, y), "C");
                g.link(a, b, k);
            }
            let a = g.add(vec2(0., 120.), "C");
            let b = g.add(vec2(L, 120.), "C");
            let c = g.add(vec2(L / 2., 100.), "C");
            let e = g.add(vec2(L / 2., 140.), "C");
            g.link(a, b, 2);
            g.link(c, e, 1);
            g.raster(false, 3, true).unwrap().save_png(path).unwrap()
        }
    }

    #[test]
    fn valence_uses_bond_order() {
        let mut d = Doc::default();
        for i in 0..6 {
            d.add(V::angled(i as f32 * PI / 3.) * L, "C");
        }
        for i in 0..6 {
            d.link(i, (i + 1) % 6, 13)
        }
        assert_eq!(d.summary().0, "C6H6");
        let mut m = Doc::default();
        m.add(vec2(0., 0.), "Mo");
        m.add(vec2(L, 0.), "Mo");
        m.link(0, 1, 10);
        assert_eq!(m.valences(), vec![4, 4]);
        assert_eq!(bond_order(12), 1.5);
        assert_eq!(int_order(10), 4);
        // Fused aromatic rings: the fusion carbons have no hydrogen (C10H8).
        let mut n = naphthalene();
        for b in &mut n.bonds {
            b.2 = 13
        }
        assert_eq!(n.summary().0, "C10H8");
    }

    fn naphthalene() -> Doc {
        let mut d = Doc::default();
        d.ring(vec2(0., 0.), 6, true);
        let (a, b) = (d.atoms[1].p, d.atoms[2].p);
        let mid = (a + b) * 0.5;
        d.ring(mid + (mid - vec2(0., 0.)).normalized(), 6, true);
        d
    }
    /// Midpoint of the offset (second) line of a double bond.
    fn second_mid(d: &Doc, i: usize) -> V {
        let Bond(a, b, _) = d.bonds[i];
        let (pa, pb) = (d.atoms[a].p, d.atoms[b].p);
        of(d, i)
            .into_iter()
            .filter_map(|m| match m {
                Mark::Line(p, q) => Some((p + q) * 0.5),
                _ => None,
            })
            .max_by(|x, y| segment(*x, pa, pb).total_cmp(&segment(*y, pa, pb)))
            .unwrap()
    }

    #[test]
    fn double_bond_position() {
        let d = naphthalene();
        assert_eq!(d.atoms.len(), 10);
        let g = Graph::new(&d);
        let mut checked = 0;
        for i in 0..d.bonds.len() {
            if d.bonds[i].2 != 2 {
                continue;
            }
            let Bond(a, b, _) = d.bonds[i];
            let mid = (d.atoms[a].p + d.atoms[b].p) * 0.5;
            let inner = second_mid(&d, i);
            // The second line is closer to the centroid of a ring holding the bond.
            assert!(
                g.rings(&d, i).iter().any(|r| {
                    let c = centroid(&d, r);
                    (inner - c).length() < (mid - c).length() - 3.
                }),
                "bond {i}"
            );
            checked += 1
        }
        assert_eq!(checked, 5);
        // A terminal C=O is centered.
        let mut k = Doc::default();
        k.add(vec2(0., 0.), "C");
        k.add(vec2(L, 0.), "C");
        k.add(vec2(L * 1.5, -L * 0.87), "O");
        k.link(0, 1, 1);
        k.link(1, 2, 2);
        let g = Graph::new(&k);
        assert_eq!(double_side(&k, &g, 1), 0.);
        // A chain C=C goes toward the side with more substituents.
        let mut c = Doc::default();
        c.add(vec2(0., 0.), "C");
        c.add(vec2(L, 0.), "C");
        c.add(vec2(-20., -30.), "C");
        c.add(vec2(-20., 30.), "C");
        c.add(vec2(L + 20., -30.), "C");
        c.link(0, 1, 2);
        c.link(0, 2, 1);
        c.link(0, 3, 1);
        c.link(1, 4, 1);
        let g = Graph::new(&c);
        let n = vec2(L, 0.).normalized().rot90();
        assert_eq!(double_side(&c, &g, 0), if n.y < 0. { 1. } else { -1. });
        // Manual position opposite to the ring side moves the line outside,
        // and survives a .bond round trip.
        let mut d = naphthalene();
        let i = (0..d.bonds.len())
            .find(|&i| d.bonds[i].2 == 2 && Graph::new(&d).rings(&d, i).len() == 1)
            .unwrap();
        let g = Graph::new(&d);
        let auto = double_side(&d, &g, i);
        d.set_double_pos(i, if auto > 0. { DoublePos::Right } else { DoublePos::Left });
        let ring = &g.rings(&d, i)[0];
        let c = centroid(&d, ring);
        let Bond(a, b, _) = d.bonds[i];
        let mid = (d.atoms[a].p + d.atoms[b].p) * 0.5;
        assert!((second_mid(&d, i) - c).length() > (mid - c).length());
        let json = serde_json::to_string(&d).unwrap();
        let back = Doc::parse(&json, "bond").unwrap();
        assert_eq!(back, d);
        assert_eq!(back.meta(i).pos, d.meta(i).pos);
        // Old documents without bond_meta still load.
        let old = r#"{"atoms":[{"p":[0,0],"e":"C","q":0},{"p":[48,0],"e":"C","q":0}],"bonds":[[0,1,2]],"notes":[],"arrows":[]}"#;
        let old = Doc::parse(old, "bond").unwrap();
        assert_eq!(old.meta(0), BondMeta::default());
    }

    fn editor_with(d: Doc) -> Editor {
        Editor {
            doc: d,
            ..Default::default()
        }
    }
    fn click(e: &mut Editor, tool: u8, p: V) {
        let (d, _) = e.gesture(Tool::Draw(tool), p, p, false);
        e.change(d)
    }

    #[test]
    fn solid_tool_clicks_and_drags() {
        let mut e = editor_with(pair(1));
        let mid = vec2(L / 2., 0.);
        click(&mut e, 1, mid);
        assert_eq!(e.doc.bonds[0].2, 2);
        let g = |e: &Editor| double_side(&e.doc, &Graph::new(&e.doc), 0);
        let mut seen = vec![g(&e)];
        for _ in 0..3 {
            click(&mut e, 1, mid);
            assert_eq!(e.doc.bonds[0].2, 2);
            seen.push(g(&e));
        }
        // Three clicks visit the three positions and come back.
        assert_eq!(seen[3], seen[0]);
        let mut three = seen[..3].to_vec();
        three.sort_by(f32::total_cmp);
        assert_eq!(three, vec![-1., 0., 1.]);
        // Undo restores the previous position.
        e.history(true);
        assert_eq!(g(&e), seen[2]);
        // Drag end to end: 1 -> 2 -> 3 -> 4 -> 1.
        let mut e = editor_with(pair(1));
        let mut kinds = vec![];
        for _ in 0..4 {
            let (d, _) = e.gesture(Tool::Draw(1), vec2(0., 0.), vec2(L, 1.), false);
            e.change(d);
            assert_eq!(e.doc.bonds.len(), 1);
            kinds.push(e.doc.bonds[0].2);
        }
        assert_eq!(kinds, vec![2, 3, 10, 1]);
    }

    #[test]
    fn tool_conversion_table() {
        use Click::*;
        for (tool, from, want) in [
            (1, 1, Set(2)),
            (1, 2, CyclePos),
            (1, 4, Set(1)),
            (1, 12, Set(2)),
            (2, 1, Set(2)),
            (6, 1, Set(6)),
            (6, 2, Set(12)),
            (6, 12, Set(13)),
            (8, 1, Set(8)),
            (8, 2, Set(11)),
            (4, 4, Reverse),
            (5, 5, Reverse),
            (15, 15, Reverse),
            (14, 14, Reverse),
            (4, 5, Set(4)),
            (14, 1, Set(14)),
            (7, 1, Set(7)),
            (7, 7, Set(2)),
            (7, 2, Set(18)),
            (3, 1, Set(3)),
            (10, 1, Set(10)),
            (17, 1, Set(17)),
        ] {
            assert_eq!(click_rule(tool, from), want, "tool {tool} on {from}");
        }
        // Through the editor: wavy -> double -> double-either, wedge reversal.
        let mut e = editor_with(pair(7));
        let mid = vec2(L / 2., 0.);
        click(&mut e, 7, mid);
        assert_eq!(e.doc.bonds[0].2, 2);
        click(&mut e, 7, mid);
        assert_eq!(e.doc.bonds[0].2, 18);
        let mut e = editor_with(pair(14));
        click(&mut e, 14, mid);
        assert_eq!((e.doc.bonds[0].0, e.doc.bonds[0].1, e.doc.bonds[0].2), (1, 0, 14));
        let mut e = editor_with(pair(2));
        click(&mut e, 6, mid);
        assert_eq!(e.doc.bonds[0].2, 12);
        click(&mut e, 6, mid);
        assert_eq!(e.doc.bonds[0].2, 13);
    }

    #[test]
    fn eraser_lowers_order() {
        let mut e = editor_with(pair(3));
        let mid = vec2(L / 2., 0.);
        for want in [Some(2), Some(1), None] {
            let (d, _) = e.gesture(Tool::Erase, mid, mid, false);
            e.change(d);
            assert_eq!(e.doc.bonds.first().map(|b| b.2), want);
        }
        assert_eq!(e.doc.atoms.len(), 2);
        // A label is removed before the atom.
        let mut e = editor_with(pair(1));
        e.doc.atoms[1].relabel("N");
        let (d, _) = e.gesture(Tool::Erase, vec2(L, 0.), vec2(L, 0.), false);
        assert_eq!((d.atoms.len(), d.atoms[1].e.as_str()), (2, "C"));
        e.change(d);
        let (d, _) = e.gesture(Tool::Erase, vec2(L, 0.), vec2(L, 0.), false);
        assert_eq!(d.atoms.len(), 1);
    }

    #[test]
    fn fixed_angles_and_lengths() {
        let mut e = Editor::default();
        let to = V::angled(22f32.to_radians()) * 60.;
        let (d, _) = e.gesture(Tool::Draw(1), vec2(0., 0.), to, false);
        let v = d.atoms[1].p - d.atoms[0].p;
        let deg = v.angle().to_degrees();
        assert!((deg - 15.).abs() < 0.01 || (deg - 30.).abs() < 0.01, "{deg}");
        assert!((v.length() - L).abs() < 0.01);
        // Alt frees both constraints.
        let (d, _) = e.gesture(Tool::Draw(1), vec2(0., 0.), to, true);
        assert!(((d.atoms[1].p - d.atoms[0].p) - to).length() < 0.01);
        // Bond length setting drives click-drawn and dragged bonds.
        e.doc.style.bond_length = 30.;
        let (d, _) = e.gesture(Tool::Draw(1), vec2(0., 0.), vec2(0., 0.), false);
        assert!(((d.atoms[1].p - d.atoms[0].p).length() - 30.).abs() < 0.01);
        let (d, _) = e.gesture(Tool::Draw(1), vec2(0., 0.), vec2(70., 0.), false);
        assert!(((d.atoms[1].p - d.atoms[0].p).length() - 30.).abs() < 0.01);
        e.toggle_fixed_lengths();
        let (d, _) = e.gesture(Tool::Draw(1), vec2(0., 0.), vec2(70., 0.), false);
        assert!(((d.atoms[1].p - d.atoms[0].p).length() - 70.).abs() < 0.01);
        e.toggle_fixed_angles();
        let (d, _) = e.gesture(Tool::Draw(1), vec2(0., 0.), to, false);
        assert!(((d.atoms[1].p - d.atoms[0].p) - to).length() < 0.01);
        // Snapping onto an existing atom ignores both constraints.
        let mut e = Editor::default();
        e.doc.add(vec2(0., 0.), "C");
        e.doc.add(vec2(37., 21.), "C");
        let (d, _) = e.gesture(Tool::Draw(1), vec2(0., 0.), vec2(36., 20.), false);
        assert_eq!((d.atoms.len(), d.bonds.len()), (2, 1));
    }

    fn angle_at(d: &Doc, c: usize, a: usize, b: usize) -> f32 {
        let (u, v) = (d.atoms[a].p - d.atoms[c].p, d.atoms[b].p - d.atoms[c].p);
        (u.dot(v) / (u.length() * v.length())).clamp(-1., 1.).acos().to_degrees()
    }

    #[test]
    fn sprouting_zig_zag_and_quaternary() {
        let mut e = Editor::default();
        e.doc.add(vec2(0., 0.), "C");
        let mut last = 0;
        for _ in 0..5 {
            let p = e.doc.atoms[last].p;
            click(&mut e, 1, p);
            last = e.doc.atoms.len() - 1;
        }
        let d = &e.doc;
        assert_eq!((d.atoms.len(), d.bonds.len()), (6, 5));
        assert_eq!(d.summary().0, "C6H14");
        for c in 1..5 {
            assert!((angle_at(d, c, c - 1, c + 1) - 120.).abs() < 1., "atom {c}");
        }
        // Zig-zag: consecutive atoms alternate sides of the chain axis.
        let axis = (d.atoms[5].p - d.atoms[0].p).normalized();
        let side = |i: usize| cross(axis, d.atoms[i].p - d.atoms[0].p).signum();
        assert!(side(1) != side(2) && side(2) != side(3));
        // Tertiary, then quaternary with about 90° between the new pair.
        let p = e.doc.atoms[2].p;
        click(&mut e, 1, p);
        assert_eq!(Graph::new(&e.doc).adj[2].len(), 3);
        let t = e.doc.atoms.len() - 1;
        assert!((angle_at(&e.doc, 2, 1, t) - 120.).abs() < 1.);
        click(&mut e, 1, p);
        let q = e.doc.atoms.len() - 1;
        let d = &e.doc;
        assert!((angle_at(d, 2, t, q) - 90.).abs() < 1.);
        for (x, y) in [(1, t), (3, q), (1, q), (3, t)] {
            assert!(angle_at(d, 2, x, y) > 70., "{x} {y}");
        }
        assert_eq!(d.summary().0, "C8H18");
        // A ring atom sprouts outward along the bisector.
        let mut r = Doc::default();
        r.ring(vec2(0., 0.), 6, false);
        let c = centroid(&r, &[0, 1, 2, 3, 4, 5]);
        let v = r.sprout_dir(0);
        assert!(v.normalized().dot((r.atoms[0].p - c).normalized()) > 0.999);
    }

    #[test]
    fn crossing_gaps() {
        let mut d = Doc::default();
        d.add(vec2(0., 0.), "C");
        d.add(vec2(L, 0.), "C");
        d.add(vec2(L / 2., -L / 2.), "C");
        d.add(vec2(L / 2., L / 2.), "C");
        d.link(0, 1, 1);
        d.link(2, 3, 1);
        let all = marks(&d, &|_| false);
        assert_eq!(lines(&all), 3);
        // The earlier bond (0) is behind: its line is split around the crossing.
        let horizontal = all
            .iter()
            .filter(|m| matches!(m, Mark::Line(a, b) if (b.y - a.y).abs() < 1e-3))
            .count();
        assert_eq!(horizontal, 2);
        d.bring_front(0);
        let all = marks(&d, &|_| false);
        let vertical = all
            .iter()
            .filter(|m| matches!(m, Mark::Line(a, b) if (b.x - a.x).abs() < 1e-3))
            .count();
        assert_eq!((lines(&all), vertical), (3, 2));
        d.send_back(0);
        assert_eq!(crossings(&d)[0].0, 0);
        // Removing an atom keeps the metadata parallel.
        d.remove(vec![0]);
        assert_eq!(d.bonds.len(), 1);
        assert!(d.bond_meta.len() <= 1);
        assert!(d.meta(0).front);
    }

    #[test]
    fn hit_tolerance_is_in_screen_pixels() {
        let d = pair(1);
        let mid = vec2(L / 2., 0.);
        let kind = |h: Hit| match h {
            Hit::Node(i) => format!("atom {i}"),
            Hit::Edge(i) => format!("bond {i}"),
            Hit::Empty => "empty".into(),
            _ => "other".into(),
        };
        for (dir, base, px) in [
            (vec2(0., 1.), mid, 3.),
            (vec2(0., 1.), mid, 7.),
            (vec2(0., 1.), vec2(0., 0.), 2.),
            (vec2(-1., 0.), vec2(0., 0.), 2.),
            (vec2(-1., 0.), vec2(0., 0.), 30.),
        ] {
            let at = |zoom: f32| kind(hit_zoom(&d, base + dir * px / zoom, zoom));
            assert_eq!(at(0.25), at(4.), "{px}px from {base:?}");
            assert_eq!(at(0.25), at(1.), "{px}px from {base:?}");
        }
        assert_eq!(kind(hit_zoom(&d, mid + vec2(0., 3.), 1.)), "bond 0");
        assert_eq!(kind(hit_zoom(&d, mid + vec2(0., 7.), 1.)), "empty");
    }

    #[test]
    fn large_drawings_render_in_linear_time() {
        // 1000 rings: half Kekulé, half delocalized, with some labels. Ring
        // perception, circle lookup and label clipping used to scan every
        // bond per double bond, which made one frame take ~0.3 s here.
        let mut d = Doc::default();
        for k in 0..1000 {
            d.ring(vec2((k % 40) as f32 * 120., (k / 40) as f32 * 120.), 6, true);
            if k % 2 == 1 {
                for b in d.bonds.len() - 6..d.bonds.len() {
                    d.bonds[b].2 = 13
                }
                d.ring_circles.push((6 * k..6 * k + 6).collect());
            }
        }
        for i in (0..d.atoms.len()).step_by(7) {
            d.set_label(i, "OMe");
        }
        assert_eq!(crate::aromatic::marks(&d).len(), 500);
        let t = std::time::Instant::now();
        let m = d.marks(false);
        let ms = t.elapsed().as_secs_f32() * 1000.;
        let limit = if cfg!(debug_assertions) { 1500. } else { 60. };
        assert!(ms < limit, "{ms} ms for {} marks", m.len());
    }
}
