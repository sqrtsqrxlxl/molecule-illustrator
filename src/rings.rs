//! Ring tools: regular rings, benzene and cyclopentadiene Kekulé patterns,
//! delocalized (circle) rings, spiro or sprouted attachment, fusion onto
//! bonds, drag orientation and chair cyclohexanes. Also the generic
//! "place a template on a bond" fusion used by chairs and the template tool.
use crate::{
    bonds::Graph,
    editor::{hit_zoom, Editor, Hit, Tool},
    model::*,
};
use eframe::egui::{emath::Rot2, vec2, Painter, Pos2, Ui, Vec2 as V};
use std::f32::consts::PI;

/// Bond pattern of a ring tool.
#[derive(Clone, Copy, PartialEq, Debug)]
pub enum Pattern {
    Saturated,
    /// Alternating double bonds (benzene and other even rings).
    Benzene,
    /// Five-membered ring with two double bonds and one sp3 carbon.
    Cyclopentadiene,
}
/// Modifiers of a ring gesture.
#[derive(Clone, Copy, Debug, Default)]
pub struct RingOpts {
    /// Ctrl: aromatic bonds plus an inner circle.
    pub delocalized: bool,
    /// Shift: the alternate Kekulé form (first bond single).
    pub alternate: bool,
    /// On an atom: attach through a new bond instead of spiro fusion.
    pub sprout: bool,
    /// Alt: free drag angle.
    pub free: bool,
}
/// What a ring gesture starts on.
#[derive(Clone, Copy, PartialEq, Debug)]
pub enum Target {
    Empty,
    Atom(usize),
    Bond(usize),
}
/// Modifier and drag state shared by the ring, chain and template tools.
#[derive(Default)]
pub struct ToolState {
    pub ctrl: bool,
    pub shift: bool,
    pub chain: crate::chains::ChainState,
}
pub fn target(d: &Doc, p: V, zoom: f32) -> Target {
    match hit_zoom(d, p, zoom) {
        Hit::Node(i) => Target::Atom(i),
        Hit::Edge(i) => Target::Bond(i),
        _ => Target::Empty,
    }
}
/// Target picked with the fixed world tolerances of the hotkey layer.
pub fn legacy_target(d: &Doc, p: V) -> Target {
    if let Some(i) = d.near(p, 11.) {
        Target::Atom(i)
    } else if let Some(i) = d.edge(p) {
        Target::Bond(i)
    } else {
        Target::Empty
    }
}
/// `Doc::ring`: an `n` ring at `p` (spiro on an atom, fused on a bond).
pub fn ring(d: &mut Doc, p: V, n: usize, aromatic: bool) -> Vec<usize> {
    let pattern = match (aromatic, n) {
        (false, _) => Pattern::Saturated,
        (true, 5) => Pattern::Cyclopentadiene,
        _ => Pattern::Benzene,
    };
    place(
        d,
        legacy_target(d, p),
        p,
        p,
        n,
        pattern,
        RingOpts::default(),
    )
}
/// Size and pattern drawn by a ring tool.
pub fn spec(tool: Tool) -> Option<(usize, Pattern)> {
    match tool {
        Tool::Ring(n, true) => Some((
            n,
            if n == 5 {
                Pattern::Cyclopentadiene
            } else {
                Pattern::Benzene
            },
        )),
        Tool::Ring(n, false) => Some((n, Pattern::Saturated)),
        Tool::Cyclopentadiene => Some((5, Pattern::Cyclopentadiene)),
        _ => None,
    }
}
fn snap(v: V, free: bool) -> V {
    if free {
        v.normalized()
    } else {
        let step = PI / 12.;
        V::angled((v.angle() / step).round() * step)
    }
}
/// Direction from atom `i` toward the center of a spiro ring.
fn outward(d: &Doc, i: usize) -> V {
    let g = Graph::new(d);
    let p = d.atoms[i].p;
    match g.adj[i].len() {
        0 => (d.extend(p) - p).normalized(),
        1 => (p - d.atoms[g.adj[i][0].0].p).normalized(),
        _ => d.sprout_dir(i).normalized(),
    }
}
/// Side (+1 / -1 relative to the bond normal `rot90`) for a ring fused on
/// bond `i`, toward `side`; a point on the bond picks the emptier side.
fn fuse_side(d: &Doc, i: usize, side: V) -> f32 {
    let Bond(x, y, _) = d.bonds[i];
    let (a, b) = (d.atoms[x].p, d.atoms[y].p);
    let n = (b - a).rot90().normalized();
    let s = (side - (a + b) / 2.).dot(n);
    if s.abs() > 0.5 {
        return s.signum();
    }
    let crowd: f32 = d
        .bonds
        .iter()
        .filter(|e| {
            (e.0 == x || e.1 == x || e.0 == y || e.1 == y)
                && !(e.0 + e.1 == x + y && (e.0 == x || e.0 == y))
        })
        .map(|e| {
            let far = if e.0 == x || e.0 == y { e.1 } else { e.0 };
            (d.atoms[far].p - (a + b) / 2.).dot(n)
        })
        .sum();
    if crowd > 0. {
        -1.
    } else {
        1.
    }
}
/// Draw an `n` ring for a gesture from `p` to `q` on `t`. Returns the ring
/// atoms in ring order.
pub fn place(
    d: &mut Doc,
    t: Target,
    p: V,
    q: V,
    n: usize,
    pattern: Pattern,
    o: RingOpts,
) -> Vec<usize> {
    let len = d.bond_length();
    let half = PI / n as f32;
    let r = len / (2. * half.sin());
    let drag = (q - p).length() >= 5.;
    let (center, rad) = match t {
        Target::Bond(i) => {
            let Bond(x, y, _) = d.bonds[i];
            let a = d.atoms[x].p;
            let dv = d.atoms[y].p - a;
            let normal = dv.rot90() / (2. * half.tan());
            let c = (a + dv / 2.) + normal * fuse_side(d, i, if drag { q } else { p });
            (c, a - c)
        }
        Target::Atom(i) => {
            let a = d.atoms[i].p;
            if o.sprout {
                let dir = if drag {
                    snap(q - a, o.free)
                } else {
                    d.sprout_dir(i).normalized()
                };
                let j = d.vertex(a + dir * len);
                d.link(i, j, 1);
                let aj = d.atoms[j].p;
                (aj + dir * r, -dir * r)
            } else {
                let dir = if drag {
                    snap(q - a, o.free)
                } else {
                    outward(d, i)
                };
                (a + dir * r, -dir * r)
            }
        }
        Target::Empty => (
            p,
            if drag {
                snap(q - p, o.free) * r
            } else {
                vec2(0., -r)
            },
        ),
    };
    let mut ids: Vec<usize> = vec![];
    for k in 0..n {
        let v = d.vertex(center + Rot2::from_angle(2. * half * k as f32) * rad);
        if ids.contains(&v) {
            // Degenerate overlap: keep the ring closed with a fresh atom.
            ids.push(d.add(center + Rot2::from_angle(2. * half * k as f32) * rad, "C"))
        } else {
            ids.push(v)
        }
    }
    let existing: Vec<Option<usize>> = (0..n).map(|k| d.find(ids[k], ids[(k + 1) % n])).collect();
    if o.delocalized {
        for k in 0..n {
            if existing[k].is_none() {
                d.link(ids[k], ids[(k + 1) % n], 13)
            }
        }
        d.ring_circles.push(ids.clone());
        return ids;
    }
    let doubles = choose_doubles(d, &ids, &existing, pattern, o.alternate);
    for k in 0..n {
        if existing[k].is_none() {
            d.link(
                ids[k],
                ids[(k + 1) % n],
                if doubles.contains(&k) { 2 } else { 1 },
            )
        }
    }
    ids
}
/// Ring positions (bond k joins ring atoms k and k+1) that become double.
fn choose_doubles(
    d: &Doc,
    ids: &[usize],
    existing: &[Option<usize>],
    pattern: Pattern,
    alternate: bool,
) -> Vec<usize> {
    let n = ids.len();
    let mut sets: Vec<Vec<usize>> = match pattern {
        Pattern::Saturated => return vec![],
        Pattern::Benzene if n.is_multiple_of(2) => {
            vec![(0..n).step_by(2).collect(), (1..n).step_by(2).collect()]
        }
        Pattern::Benzene => (0..n)
            .map(|s| (0..n / 2).map(|m| (s + 2 * m) % n).collect())
            .collect(),
        Pattern::Cyclopentadiene => (0..n).map(|s| vec![s, (s + 2) % n]).collect(),
    };
    if alternate {
        sets.swap(0, 1)
    }
    let base: Vec<f32> = ids
        .iter()
        .map(|&i| crate::aromatic::pi_count(d, i, &[]))
        .collect();
    let score = |set: &Vec<usize>| {
        let mut pen = 0;
        let mut count = base.clone();
        for &k in set {
            match existing[k] {
                Some(e) if bond_order(d.bonds[e].2) < 2. => pen += 1,
                Some(_) => {}
                None => {
                    count[k] += 1.;
                    count[(k + 1) % n] += 1.
                }
            }
        }
        pen + 10 * count.iter().filter(|c| **c > 1.01).count()
    };
    let best = sets.iter().map(score).min().unwrap_or(0);
    sets.into_iter()
        .find(|s| score(s) == best)
        .unwrap_or_default()
}

// ---------------------------------------------------------------- chairs

/// Chair cyclohexane template: six points (mean bond length `len`, centered
/// on the origin, long axis horizontal) and whether each carbon lies above
/// the mean ring plane. Generated by projecting an ideal chair (alternating
/// ±z around the ring) viewed slightly from above; `variant` 2 is the mirror
/// image (the other chair orientation).
pub fn chair_points(variant: u8, len: f32) -> ([V; 6], [bool; 6]) {
    let (h, tilt) = (0.25f32, 22f32.to_radians());
    let mut pts = [V::ZERO; 6];
    let mut up = [false; 6];
    for (k, pt) in pts.iter_mut().enumerate() {
        let th = k as f32 * PI / 3.;
        up[k] = k % 2 == 0;
        let z = if up[k] { h } else { -h };
        let x = th.cos();
        let depth = th.sin();
        *pt = vec2(x, -(z * tilt.cos() + depth * tilt.sin()));
        if variant == 2 {
            pt.x = -pt.x
        }
    }
    let mean = (0..6)
        .map(|k| (pts[k] - pts[(k + 1) % 6]).length())
        .sum::<f32>()
        / 6.;
    let c = pts.iter().fold(V::ZERO, |s, p| s + *p) / 6.;
    for pt in &mut pts {
        *pt = (*pt - c) * (len / mean)
    }
    (pts, up)
}
/// Chair template as a document (6 carbons, 6 single bonds).
pub fn chair_doc(variant: u8, len: f32) -> Doc {
    let mut d = Doc::default();
    for p in chair_points(variant, len).0 {
        d.add(p, "C");
    }
    for k in 0..6 {
        d.link(k, (k + 1) % 6, 1)
    }
    d
}
/// Chair cyclohexane `variant` (1 or 2) at `p`, or fused on bond `on_bond`
/// on the side of `p` (the `9` / `0` bond hotkeys).
pub fn chair(d: &mut Doc, p: V, variant: u8, on_bond: Option<usize>) -> Vec<usize> {
    let t = on_bond.map_or_else(|| legacy_target(d, p), Target::Bond);
    chair_at(d, t, p, p, variant, false)
}
/// Chair gesture: click draws a horizontal chair, dragging orients it.
pub fn chair_at(d: &mut Doc, t: Target, p: V, q: V, variant: u8, free: bool) -> Vec<usize> {
    let len = d.bond_length();
    let tpl = chair_doc(variant, len);
    let drag = (q - p).length() >= 5.;
    match t {
        Target::Bond(i) => fuse(d, &tpl, i, if drag { q } else { p }),
        Target::Atom(i) => {
            let a = d.atoms[i].p;
            let w = if drag {
                snap(q - a, free)
            } else {
                outward(d, i)
            };
            // The left tip (atom 3) sits on the atom; the chair extends along `w`.
            let tip = tpl.atoms[3].p;
            let ang = w.angle() - (-tip).angle();
            let f = move |x: V| a + Rot2::from_angle(ang) * (x - tip);
            merge(d, &tpl, &f, &[(3, i)]).0
        }
        Target::Empty => {
            let ang = if drag { snap(q - p, free).angle() } else { 0. };
            let f = move |x: V| p + Rot2::from_angle(ang) * x;
            merge(d, &tpl, &f, &[]).0
        }
    }
}

// ------------------------------------------------- template placement

/// Add template `t` mapped by `f`, merging atoms that land on existing atoms
/// (no duplicates) and keeping existing bonds. `fixed` pins template atoms to
/// existing atoms. Returns the atom id of every template atom and the
/// indices of the bonds that were created.
pub fn merge(
    d: &mut Doc,
    t: &Doc,
    f: &dyn Fn(V) -> V,
    fixed: &[(usize, usize)],
) -> (Vec<usize>, Vec<usize>) {
    let tol = 0.3 * d.bond_length();
    let base = d.atoms.len();
    let mut ids = vec![];
    for (j, a) in t.atoms.iter().enumerate() {
        if let Some(&(_, i)) = fixed.iter().find(|x| x.0 == j) {
            ids.push(i);
            continue;
        }
        let pos = f(a.p);
        let hit = (0..base)
            .filter(|k| !ids.contains(k) && !fixed.iter().any(|x| x.1 == *k))
            .map(|k| (k, (d.atoms[k].p - pos).length()))
            .filter(|x| x.1 < tol)
            .min_by(|x, y| x.1.total_cmp(&y.1));
        if let Some((k, _)) = hit {
            ids.push(k)
        } else {
            let mut atom = a.clone();
            atom.p = pos;
            atom.number = Default::default();
            d.atoms.push(atom);
            ids.push(d.atoms.len() - 1)
        }
    }
    let mut new = vec![];
    for (n, b) in t.bonds.iter().enumerate() {
        let (x, y) = (ids[b.0], ids[b.1]);
        if x == y || d.find(x, y).is_some() {
            continue;
        }
        d.bonds.push(Bond(x, y, b.2));
        let k = d.bonds.len() - 1;
        if t.meta(n) != Default::default() {
            *d.meta_mut(k) = t.meta(n)
        }
        new.push(k)
    }
    let index: Vec<Option<usize>> = ids.iter().map(|&i| Some(i)).collect();
    crate::aromatic::copy_circles(t, &index, d);
    (ids, new)
}
/// Fuse template `t` onto bond `bond`, matching one template edge to the
/// bond, with the template body on the side of `side`. Atoms that land on
/// existing atoms are merged, and the double bonds of the new part are
/// re-paired so that no atom gets two. Returns the template atom ids.
pub fn fuse(d: &mut Doc, t: &Doc, bond: usize, side: V) -> Vec<usize> {
    let len = d.bond_length();
    let Bond(x, y, kind) = d.bonds[bond];
    let (a, b) = (d.atoms[x].p, d.atoms[y].p);
    let want = fuse_side(d, bond, side);
    let tg = Graph::new(t);
    type Score = (bool, bool, usize, usize, usize, bool, i32);
    let mut best: Option<(Score, usize, usize, bool)> = None;
    for (e, tb) in t.bonds.iter().enumerate() {
        if t.atoms[tb.0].e == "*" || t.atoms[tb.1].e == "*" {
            continue;
        }
        let in_ring = !tg.rings(t, e).is_empty();
        for (u, v) in [(tb.0, tb.1), (tb.1, tb.0)] {
            for mirror in [false, true] {
                let f = transform(t, u, v, mirror, a, b);
                let others: Vec<V> = (0..t.atoms.len())
                    .filter(|&j| j != u && j != v)
                    .map(|j| f(t.atoms[j].p))
                    .collect();
                if others.is_empty() {
                    continue;
                }
                let cen = others.iter().fold(V::ZERO, |s, p| s + *p) / others.len() as f32;
                let side_ok = (cen - (a + b) / 2.).dot((b - a).rot90()).signum() == want;
                let (mut merges, mut clashes) = (0, 0);
                for &m in &others {
                    let near = d
                        .atoms
                        .iter()
                        .map(|at| (at.p - m).length())
                        .fold(f32::MAX, f32::min);
                    if near < 0.3 * len {
                        merges += 1
                    } else if near < 0.6 * len {
                        clashes += 1
                    }
                }
                let mismatch = usize::from(t.atoms[u].e != d.atoms[x].e)
                    + usize::from(t.atoms[v].e != d.atoms[y].e);
                let turn = {
                    let g = f(vec2(1., 0.)) - f(V::ZERO);
                    (g.angle().abs() * 100.) as i32
                };
                let score: Score = (
                    !side_ok,
                    !in_ring,
                    clashes,
                    merges,
                    mismatch,
                    tb.2 != kind,
                    turn,
                );
                if best.as_ref().is_none_or(|b| score < b.0) {
                    best = Some((score, u, v, mirror))
                }
            }
        }
    }
    let Some((_, u, v, mirror)) = best else {
        return vec![];
    };
    let f = transform(t, u, v, mirror, a, b);
    let before = d.clone();
    let (ids, new) = merge(d, t, &f, &[(u, x), (v, y)]);
    rekekulize(d, &before, t, &ids, &new);
    ids
}
fn transform(t: &Doc, u: usize, v: usize, mirror: bool, a: V, b: V) -> impl Fn(V) -> V {
    let m = move |p: V| if mirror { vec2(p.x, -p.y) } else { p };
    let (tu, tv) = (m(t.atoms[u].p), m(t.atoms[v].p));
    let k = (b - a).length() / (tv - tu).length().max(1e-3);
    let ang = (b - a).angle() - (tv - tu).angle();
    move |p: V| a + Rot2::from_angle(ang) * (m(p) - tu) * k
}
/// Re-pair the double bonds created from template `t` so that atoms that
/// already had a double bond before the fusion do not get a second one.
fn rekekulize(d: &mut Doc, before: &Doc, t: &Doc, ids: &[usize], new: &[usize]) {
    let pi: Vec<bool> = (0..t.atoms.len())
        .map(|j| t.bonds.iter().any(|b| (b.0 == j || b.1 == j) && b.2 == 2))
        .collect();
    let mut need = vec![false; d.atoms.len()];
    for (j, &i) in ids.iter().enumerate() {
        if pi[j] {
            need[i] = i >= before.atoms.len() || crate::aromatic::pi_count(before, i, &[]) < 0.99
        }
    }
    let tid = |i: usize| ids.iter().position(|&x| x == i);
    let cand: Vec<usize> = new
        .iter()
        .copied()
        .filter(|&e| {
            let Bond(p, q, k) = d.bonds[e];
            matches!(k, 1 | 2) && tid(p).is_some_and(|j| pi[j]) && tid(q).is_some_and(|j| pi[j])
        })
        .collect();
    let saved: Vec<u8> = cand.iter().map(|&e| d.bonds[e].2).collect();
    // Prefer the template's own double bonds.
    let mut order = cand.clone();
    order.sort_by_key(|&e| d.bonds[e].2 != 2);
    for &e in &cand {
        d.set_kind(e, 1)
    }
    let blocked: Vec<bool> = need.iter().map(|n| !n).collect();
    let m = crate::aromatic::matching(d, &order, &blocked);
    let covered = |i: usize| m.iter().any(|&e| d.bonds[e].0 == i || d.bonds[e].1 == i);
    if (0..need.len()).all(|i| !need[i] || covered(i)) {
        for e in m {
            d.set_kind(e, 2)
        }
    } else {
        for (&e, &k) in cand.iter().zip(&saved) {
            d.set_kind(e, k)
        }
    }
}

// ------------------------------------------------------------ editor glue

impl Editor {
    /// Ring options from the current modifiers; Alt (`free`) on an atom
    /// sprouts instead of spiro fusion (the preference swaps the two).
    pub fn ring_opts(&self, free: bool) -> RingOpts {
        RingOpts {
            delocalized: self.ring_tools.ctrl,
            alternate: self.ring_tools.shift,
            sprout: free != crate::prefs::get().sprout_rings,
            free,
        }
    }
}
/// Ring-tool part of `Editor::gesture`.
pub fn gesture(e: &Editor, d: &mut Doc, tool: Tool, p: V, q: V, free: bool) -> Vec<usize> {
    let t = target(d, p, e.zoom);
    if let Tool::Chair(v) = tool {
        return chair_at(d, t, p, q, v, free);
    }
    let Some((n, pattern)) = spec(tool) else {
        return vec![];
    };
    place(d, t, p, q, n, pattern, e.ring_opts(free))
}
/// Record the modifiers for the ring, chain and template tools (called once
/// per canvas frame with the pointer position in world units).
pub fn track(e: &mut Editor, ui: &Ui, q: V) {
    let m = ui.input(|i| i.modifiers);
    e.ring_tools.ctrl = m.command || m.ctrl;
    e.ring_tools.shift = m.shift;
    crate::chains::track(e, q);
}
/// Palette label for the tools added here.
pub fn short_name(t: Tool) -> &'static str {
    match t {
        Tool::Cyclopentadiene => "C5H6",
        Tool::Snake => "Snake",
        _ => t.name(),
    }
}
/// Palette icon for the tools added here.
pub fn icon(t: Tool, p: &Painter, o: Pos2, active: bool) {
    let mut d = Doc::default();
    match t {
        Tool::Cyclopentadiene => {
            place(
                &mut d,
                Target::Empty,
                V::ZERO,
                V::ZERO,
                5,
                Pattern::Cyclopentadiene,
                RingOpts::default(),
            );
        }
        Tool::Chair(v) => d = chair_doc(v, L),
        _ => {
            let color = if active {
                crate::render::BLUE
            } else {
                crate::render::INK
            };
            let pts = vec![
                o + vec2(-13., 3.),
                o + vec2(-8., -5.),
                o + vec2(-1., -1.),
                o + vec2(2., 6.),
                o + vec2(9., 3.),
                o + vec2(12., -5.),
            ];
            p.add(eframe::egui::Shape::line(
                pts,
                eframe::egui::Stroke::new(1.5, color),
            ));
            return;
        }
    }
    let (lo, hi) = d.bounds();
    let s = (26. / (hi - lo).max_elem().max(1.)).min(0.4);
    let c = (lo + hi) * 0.5;
    for m in d.marks(false) {
        m.draw(p, o - c * s, s, active)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    fn cross(a: V, b: V) -> f32 {
        a.x * b.y - a.y * b.x
    }
    fn fresh() -> Editor {
        Editor {
            doc: Doc::default(),
            ..Default::default()
        }
    }
    fn formula(d: &Doc) -> String {
        d.summary().0
    }
    #[test]
    fn alt_click_sprouts_ring_from_methyl() {
        let mut e = fresh();
        e.doc.add(vec2(0., 0.), "C");
        let (d, _) = e.gesture(Tool::Ring(6, false), vec2(0., 0.), vec2(0., 0.), true);
        assert_eq!(formula(&d), "C7H14");
        assert_eq!(d.atoms.len(), 7);
        assert_eq!(d.bonds.len(), 7);
        // Plain click: spiro on the atom (the atom becomes a ring member).
        let (d, _) = e.gesture(Tool::Ring(6, false), vec2(0., 0.), vec2(0., 0.), false);
        assert_eq!(formula(&d), "C6H12");
    }
    #[test]
    fn spiro_on_ring_carbon() {
        let mut d = Doc::default();
        let ids = ring(&mut d, vec2(0., 0.), 6, false);
        let at = d.atoms[ids[2]].p;
        ring(&mut d, at, 5, false);
        assert_eq!(d.atoms.len(), 10);
        assert_eq!(formula(&d), "C10H18");
        assert!(d.analyze().warnings.is_empty());
    }
    #[test]
    fn ctrl_click_benzene_is_delocalized() {
        let mut e = fresh();
        e.ring_tools.ctrl = true;
        let (d, _) = e.gesture(Tool::Ring(6, true), vec2(0., 0.), vec2(0., 0.), false);
        assert_eq!(formula(&d), "C6H6");
        assert_eq!(d.ring_circles.len(), 1);
        assert_eq!(crate::aromatic::marks(&d).len(), 1);
        assert!(d.bonds.iter().all(|b| b.2 == 13));
        assert!(d.analyze().warnings.is_empty());
        // Alt+K twice gives the Kekulé form back.
        e.doc = d;
        e.toggle_aromatic();
        assert!(e.doc.ring_circles.is_empty());
        assert_eq!(e.doc.bonds.iter().filter(|b| b.2 == 2).count(), 3);
        let kekule = e.doc.bonds.clone();
        e.toggle_aromatic();
        assert_eq!(e.doc.ring_circles.len(), 1);
        e.toggle_aromatic();
        assert_eq!(e.doc.bonds, kekule);
        assert_eq!(formula(&e.doc), "C6H6");
    }
    #[test]
    fn shift_starts_with_single_bond() {
        let mut e = fresh();
        let (d, _) = e.gesture(Tool::Ring(6, true), vec2(0., 0.), vec2(0., 0.), false);
        assert_eq!(d.bonds[0].2, 2);
        e.ring_tools.shift = true;
        let (d, _) = e.gesture(Tool::Ring(6, true), vec2(0., 0.), vec2(0., 0.), false);
        assert_eq!(d.bonds[0].2, 1);
        assert_eq!(d.bonds.iter().filter(|b| b.2 == 2).count(), 3);
        let (d, _) = e.gesture(Tool::Cyclopentadiene, vec2(0., 0.), vec2(0., 0.), false);
        assert_eq!(d.bonds[0].2, 1);
        assert_eq!(formula(&d), "C5H6");
    }
    #[test]
    fn cyclopentadiene_has_two_double_bonds() {
        let e = fresh();
        let (d, _) = e.gesture(Tool::Cyclopentadiene, vec2(0., 0.), vec2(0., 0.), false);
        assert_eq!(d.atoms.len(), 5);
        assert_eq!(d.bonds.iter().filter(|b| b.2 == 2).count(), 2);
        assert_eq!(d.bonds[0].2, 2);
        assert_eq!(formula(&d), "C5H6");
        assert!(d.analyze().warnings.is_empty());
        // The legacy aromatic pentagon is also a cyclopentadiene now.
        let mut l = Doc::default();
        ring(&mut l, vec2(0., 0.), 5, true);
        assert_eq!(formula(&l), "C5H6");
    }
    #[test]
    fn fused_benzene_and_cyclopentadiene_stay_valid() {
        let mut d = Doc::default();
        let ids = ring(&mut d, vec2(0., 0.), 6, true);
        for k in 0..6 {
            let mut f = d.clone();
            let (a, b) = (f.atoms[ids[k]].p, f.atoms[ids[(k + 1) % 6]].p);
            let mid = (a + b) / 2.;
            let out = mid + mid.normalized() * 4.;
            ring(&mut f, out, 6, true);
            assert_eq!(formula(&f), "C10H8", "edge {k}");
            assert!(f.analyze().warnings.is_empty(), "edge {k}");
            let mut g = d.clone();
            let e = g.edge(out).unwrap();
            place(
                &mut g,
                Target::Bond(e),
                out,
                out,
                5,
                Pattern::Cyclopentadiene,
                RingOpts::default(),
            );
            assert_eq!(formula(&g), "C9H8", "indene on edge {k}");
            assert!(g.analyze().warnings.is_empty(), "indene edge {k}");
        }
    }
    #[test]
    fn ring_drag_follows_direction() {
        let mut e = fresh();
        let (d, _) = e.gesture(Tool::Ring(6, false), vec2(0., 0.), vec2(100., 0.), false);
        // A vertex points along the drag direction from the click point.
        let far = d.atoms.iter().map(|a| a.p.x).fold(f32::MIN, f32::max);
        assert!((far - d.bond_length()).abs() < 0.5, "{far}");
        let (d2, _) = e.gesture(Tool::Ring(6, false), vec2(0., 0.), vec2(0., 100.), false);
        let low = d2.atoms.iter().map(|a| a.p.y).fold(f32::MIN, f32::max);
        assert!((low - d2.bond_length()).abs() < 0.5);
        // Dragging from an atom orients the spiro ring.
        e.doc.add(vec2(0., 0.), "C");
        let (d3, _) = e.gesture(Tool::Ring(5, false), vec2(0., 0.), vec2(-90., 0.), false);
        let c = d3.atoms.iter().fold(V::ZERO, |s, a| s + a.p) / 5.;
        assert!(c.x < -10. && c.y.abs() < 1.);
    }
    #[test]
    fn chair_geometry() {
        let (pts, up) = chair_points(1, L);
        for k in 0..6 {
            assert_ne!(up[k], up[(k + 1) % 6], "alternating up/down");
            let a = pts[(k + 1) % 6] - pts[k];
            let b = pts[(k + 4) % 6] - pts[(k + 3) % 6];
            assert!(
                cross(a.normalized(), b.normalized()).abs() < 1e-3,
                "opposite bonds parallel"
            );
        }
        let width = pts.iter().map(|p| p.x).fold(f32::MIN, f32::max)
            - pts.iter().map(|p| p.x).fold(f32::MAX, f32::min);
        let height = pts.iter().map(|p| p.y).fold(f32::MIN, f32::max)
            - pts.iter().map(|p| p.y).fold(f32::MAX, f32::min);
        assert!(width > 1.6 * height, "horizontal chair");
        let (mirror, _) = chair_points(2, L);
        assert!((mirror[0].x + pts[0].x).abs() < 1e-4);
        let e = fresh();
        let (d, _) = e.gesture(Tool::Chair(1), vec2(0., 0.), vec2(0., 0.), false);
        assert_eq!(d.atoms.len(), 6);
        assert_eq!(formula(&d), "C6H12");
        // Dragging down gives a vertical chair.
        let (d, _) = e.gesture(Tool::Chair(1), vec2(0., 0.), vec2(0., 90.), false);
        let ys: Vec<f32> = d.atoms.iter().map(|a| a.p.y).collect();
        let xs: Vec<f32> = d.atoms.iter().map(|a| a.p.x).collect();
        let span = |v: &[f32]| {
            v.iter().cloned().fold(f32::MIN, f32::max) - v.iter().cloned().fold(f32::MAX, f32::min)
        };
        assert!(span(&ys) > 1.6 * span(&xs));
    }
    #[test]
    fn chair_fuses_on_bond() {
        let mut d = Doc::default();
        ring(&mut d, vec2(0., 0.), 6, false);
        let (a, b) = (d.atoms[0].p, d.atoms[1].p);
        let mid = (a + b) / 2.;
        let ids = chair(&mut d, mid + mid.normalized() * 5., 2, Some(0));
        assert_eq!(ids.len(), 6);
        assert_eq!(d.atoms.len(), 10);
        assert_eq!(formula(&d), "C10H18");
        // The new atoms lie outside the first ring.
        for &i in &ids[..] {
            assert!(d.atoms[i].p.length() > 30.);
        }
    }
}
