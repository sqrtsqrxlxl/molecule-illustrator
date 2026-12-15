//! Atom sprout templates and bond ring fusion for the hotspot hotkeys (WP2).
//!
//! A sprout grows a small fragment from the hotspot atom. What it grows
//! depends on the atom: primary (at most one bond), secondary (two bonds),
//! tertiary (three or more) or aromatic (in a ring with a multiple bond).
//! Every sprout returns the atom that should carry the hotspot next, so that
//! pressing `1` three times grows a chain.
use crate::bonds::Graph;
use crate::model::*;
use eframe::egui::{emath::Rot2, Vec2 as V};
use std::f32::consts::{PI, TAU};

/// Sprout templates (ChemDraw `SPROUT` values in brackets).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Sprout {
    /// Single bond, zig-zag chain (1).
    Linear,
    /// Single bond turning the other way (ring-like); a longer bond on a
    /// secondary or tertiary atom (0).
    Cyclic,
    /// Acetyl, or C=O on a secondary carbon (2).
    Carbonyl,
    /// Phenyl (3).
    Phenyl,
    /// Wedged bond plus methyl (4).
    Wedge,
    /// Hashed wedged bond plus methyl (5).
    Hash,
    /// Cyclohexyl, or spiro cyclohexane on a ring CH2 (6).
    Cyclohexyl,
    /// Cyclopentyl, or spiro cyclopentane on a ring CH2 (7).
    Cyclopentyl,
    /// Methylidene =CH2 (8).
    Methylidene,
    /// Two methyls: isopropyl end, gem-dimethyl or isopropyl (9).
    Dimethyl,
    /// Ethynyl with linear geometry (10).
    Alkyne,
    /// Cyclopropyl (11).
    Cyclopropyl,
    /// Cyclobutyl (12).
    Cyclobutyl,
    /// tert-Butyl drawn with 90° angles (13).
    TBu,
    /// Sulfonyl SO2 (14).
    Sulfonyl,
    /// Cyclopentadienyl: a ring below or above an isolated metal (15).
    Cp,
    /// Arene pi ligand: a benzene below or above an isolated metal (16).
    Arene,
    /// A new bond whose end atom gets a label typed at once (`?`).
    Generic,
}
impl Sprout {
    /// Template for a hotkeys.xml `SPROUT` value.
    pub fn from_value(v: &str) -> Option<Self> {
        if v.trim() == "?" {
            return Some(Sprout::Generic);
        }
        let n: usize = v.trim().parse().ok()?;
        [
            Sprout::Cyclic,
            Sprout::Linear,
            Sprout::Carbonyl,
            Sprout::Phenyl,
            Sprout::Wedge,
            Sprout::Hash,
            Sprout::Cyclohexyl,
            Sprout::Cyclopentyl,
            Sprout::Methylidene,
            Sprout::Dimethyl,
            Sprout::Alkyne,
            Sprout::Cyclopropyl,
            Sprout::Cyclobutyl,
            Sprout::TBu,
            Sprout::Sulfonyl,
            Sprout::Cp,
            Sprout::Arene,
        ]
        .get(n)
        .copied()
    }
    pub fn name(self) -> &'static str {
        match self {
            Sprout::Linear => "bond (chain)",
            Sprout::Cyclic => "bond (turn) / long bond",
            Sprout::Carbonyl => "C=O or acetyl",
            Sprout::Phenyl => "phenyl",
            Sprout::Wedge => "wedged methyl",
            Sprout::Hash => "hashed methyl",
            Sprout::Cyclohexyl => "cyclohexyl (spiro on ring CH2)",
            Sprout::Cyclopentyl => "cyclopentyl (spiro on ring CH2)",
            Sprout::Methylidene => "=CH2",
            Sprout::Dimethyl => "two methyls",
            Sprout::Alkyne => "ethynyl",
            Sprout::Cyclopropyl => "cyclopropyl",
            Sprout::Cyclobutyl => "cyclobutyl",
            Sprout::TBu => "tert-butyl",
            Sprout::Sulfonyl => "SO2",
            Sprout::Cp => "Cp ring (metal: below, then above)",
            Sprout::Arene => "arene ring (metal: below, then above)",
            Sprout::Generic => "bond and type a label",
        }
    }
}

/// Result of a sprout: where the hotspot goes and whether the new end atom
/// should open the label editor.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct Grown {
    pub hot: usize,
    pub edit_label: bool,
}

fn degree(d: &Doc, i: usize) -> usize {
    d.bonds.iter().filter(|b| b.0 == i || b.1 == i).count()
}
fn neighbors(d: &Doc, i: usize) -> Vec<usize> {
    d.bonds
        .iter()
        .filter(|b| b.0 == i || b.1 == i)
        .map(|b| b.0 + b.1 - i)
        .collect()
}
/// True when atom `i` lies on a ring.
pub fn in_ring(d: &Doc, i: usize) -> bool {
    let g = Graph::new(d);
    g.adj[i].iter().any(|&(_, k)| !g.rings(d, k).is_empty())
}
/// True when atom `i` has a multiple (or aromatic) ring bond.
pub fn aromatic(d: &Doc, i: usize) -> bool {
    let g = Graph::new(d);
    g.adj[i]
        .iter()
        .any(|&(_, k)| matches!(d.bonds[k].2, 2 | 12 | 13) && !g.rings(d, k).is_empty())
}
fn has_multiple(d: &Doc, i: usize) -> bool {
    d.bonds
        .iter()
        .any(|b| (b.0 == i || b.1 == i) && bond_order(b.2) > 1.)
}
const NONMETALS: [&str; 24] = [
    "H", "He", "B", "C", "N", "O", "F", "Ne", "Si", "P", "S", "Cl", "Ar", "Ge", "As", "Se", "Br",
    "Kr", "Sb", "Te", "I", "Xe", "At", "Rn",
];
/// True for a metal element label.
pub fn metal(e: &str) -> bool {
    element(e).is_some() && !special(e) && e != "*" && !NONMETALS.contains(&e)
}
fn unit(v: V) -> V {
    if v.length() < 1e-4 {
        V::angled(-PI / 6.)
    } else {
        v.normalized()
    }
}
/// New atom at `atoms[i] + dir * len` (merging with an atom already there).
fn bond_to(d: &mut Doc, i: usize, dir: V, len: f32, k: u8) -> usize {
    let j = d.vertex(d.atoms[i].p + unit(dir) * len);
    d.link(i, j, k);
    j
}
/// Ring of `n` atoms that contains atom `v0` and extends from it along
/// `dir`. `kind(k)` gives the bond kind between ring atoms k and k+1
/// (atom 0 is `v0`). Returns the ring atoms in order.
pub fn ring_from(d: &mut Doc, v0: usize, dir: V, n: usize, kind: impl Fn(usize) -> u8) -> Vec<usize> {
    let half = PI / n as f32;
    let radius = d.bond_length() / (2. * half.sin());
    let p0 = d.atoms[v0].p;
    let center = p0 + unit(dir) * radius;
    let r = p0 - center;
    let mut ids = vec![v0];
    for k in 1..n {
        ids.push(d.vertex(center + Rot2::from_angle(TAU * k as f32 / n as f32) * r))
    }
    for k in 0..n {
        let (a, b) = (ids[k], ids[(k + 1) % n]);
        if d.find(a, b).is_none() {
            d.link(a, b, kind(k))
        }
    }
    ids
}
fn kekule(k: usize) -> u8 {
    if k.is_multiple_of(2) {
        2
    } else {
        1
    }
}
/// Direction from atom `i` with the most room among `candidates`.
fn roomiest(d: &Doc, i: usize, candidates: &[V]) -> V {
    let p = d.atoms[i].p;
    let others: Vec<V> = neighbors(d, i)
        .into_iter()
        .map(|j| unit(d.atoms[j].p - p))
        .collect();
    *candidates
        .iter()
        .max_by(|a, b| {
            let score = |v: &V| others.iter().map(|o| -v.dot(*o)).fold(2., f32::min);
            score(a).total_cmp(&score(b))
        })
        .unwrap()
}

/// Grows template `s` from atom `i`. Returns `None` when nothing applies.
pub fn apply(d: &mut Doc, i: usize, s: Sprout) -> Option<Grown> {
    if i >= d.atoms.len() {
        return None;
    }
    let len = d.bond_length();
    let n = degree(d, i);
    let arom = aromatic(d, i);
    let carbon = d.atoms[i].e == "C";
    let grown = |hot| Some(Grown { hot, edit_label: false });
    match s {
        Sprout::Linear => {
            // Continue straight through an sp carbon.
            let nb = neighbors(d, i);
            if nb.len() == 1 {
                let k = d.find(i, nb[0]).map(|e| d.bonds[e].2);
                if k == Some(3) {
                    let dir = d.atoms[i].p - d.atoms[nb[0]].p;
                    return grown(bond_to(d, i, dir, len, 1));
                }
            }
            grown(d.sprout(i, 1))
        }
        Sprout::Cyclic => {
            let dir = d.sprout_dir(i);
            let nb = neighbors(d, i);
            match nb.len() {
                0 => grown(d.sprout(i, 1)),
                1 => {
                    // Mirror the zig-zag choice across the existing bond.
                    let u = unit(d.atoms[i].p - d.atoms[nb[0]].p);
                    let v = unit(dir);
                    let m = u * (2. * v.dot(u)) - v;
                    grown(bond_to(d, i, m, len, 1))
                }
                _ => grown(bond_to(d, i, dir, len * 1.5, 1)),
            }
        }
        Sprout::Carbonyl => {
            if carbon && n == 2 && !arom && !has_multiple(d, i) {
                let o = d.sprout(i, 2);
                d.atoms[o].relabel("O");
                grown(o)
            } else {
                let c = d.sprout(i, 1);
                let o = d.sprout(c, 2);
                d.atoms[o].relabel("O");
                grown(d.sprout(c, 1))
            }
        }
        Sprout::Phenyl => {
            let c = d.sprout(i, 1);
            let dir = d.atoms[c].p - d.atoms[i].p;
            let ring = ring_from(d, c, dir, 6, kekule);
            grown(ring[3])
        }
        Sprout::Wedge | Sprout::Hash => {
            let k = if s == Sprout::Wedge { 4 } else { 5 };
            if arom {
                let c = d.sprout(i, 1);
                grown(d.sprout(c, k))
            } else if n >= 3 {
                let dir = roomiest(d, i, &[V::new(0., -1.), V::new(0., 1.)]);
                grown(bond_to(d, i, dir, len, k))
            } else {
                grown(d.sprout(i, k))
            }
        }
        Sprout::Cyclohexyl | Sprout::Cyclopentyl | Sprout::Cyclopropyl | Sprout::Cyclobutyl => {
            let size = match s {
                Sprout::Cyclohexyl => 6,
                Sprout::Cyclopentyl => 5,
                Sprout::Cyclopropyl => 3,
                _ => 4,
            };
            let spiro = matches!(s, Sprout::Cyclohexyl | Sprout::Cyclopentyl)
                && n == 2
                && !arom
                && in_ring(d, i);
            let ring = if spiro {
                let dir = d.sprout_dir(i);
                ring_from(d, i, dir, size, |_| 1)
            } else {
                let c = d.sprout(i, 1);
                let dir = d.atoms[c].p - d.atoms[i].p;
                ring_from(d, c, dir, size, |_| 1)
            };
            grown(ring[size / 2])
        }
        Sprout::Methylidene => {
            if n >= 3 || arom {
                let c = d.sprout(i, 1);
                grown(d.sprout(c, 2))
            } else {
                grown(d.sprout(i, 2))
            }
        }
        Sprout::Dimethyl => {
            let at = if n >= 3 || arom { d.sprout(i, 1) } else { i };
            d.sprout(at, 1);
            grown(d.sprout(at, 1))
        }
        Sprout::Alkyne => {
            if n == 0 {
                grown(d.sprout(i, 3))
            } else {
                let c = d.sprout(i, 1);
                let dir = d.atoms[c].p - d.atoms[i].p;
                grown(bond_to(d, c, dir, len, 3))
            }
        }
        Sprout::TBu => {
            let c = d.sprout(i, 1);
            let dir = unit(d.atoms[c].p - d.atoms[i].p);
            bond_to(d, c, dir.rot90(), len, 1);
            bond_to(d, c, -dir.rot90(), len, 1);
            grown(bond_to(d, c, dir, len, 1))
        }
        Sprout::Sulfonyl => {
            let sx = d.sprout(i, 1);
            d.atoms[sx].relabel("S");
            let dir = unit(d.atoms[sx].p - d.atoms[i].p);
            for side in [dir.rot90(), -dir.rot90()] {
                let o = bond_to(d, sx, side, len, 2);
                d.atoms[o].relabel("O");
            }
            grown(sx)
        }
        Sprout::Cp | Sprout::Arene => {
            let size = if s == Sprout::Cp { 5 } else { 6 };
            let kind = move |k: usize| if size == 5 { 13 } else { kekule(k) };
            if crate::attach::is_node(d, i) {
                return None;
            }
            // Bonds to eta-ligand nodes do not count: `j j` stacks two rings.
            let real = neighbors(d, i)
                .into_iter()
                .filter(|&j| !crate::attach::is_node(d, j))
                .count();
            if real == 0 && metal(&d.atoms[i].e) {
                if n >= 2 {
                    return None; // both faces already carry a ring
                }
                let ring = pi_ligand(d, i, size, kind);
                if size == 5 {
                    // Cp drawn delocalized, as in the metallocene templates.
                    d.ring_circles.push(ring.clone())
                }
                if let Some(node) = crate::attach::add(d, &ring, crate::attach::AttachKind::Multi) {
                    d.link(i, node, 1)
                }
                grown(i)
            } else if n == 1 {
                // The atom becomes a multicenter attachment node at the
                // centre of an eta ring, still bonded to its parent; the
                // hotspot moves to the node (the far end of the bond).
                let parent = neighbors(d, i)[0];
                let dir = unit(d.atoms[i].p - d.atoms[parent].p);
                let radius = len / (2. * (PI / size as f32).sin());
                let center = d.atoms[parent].p + dir * (radius + 0.75 * len);
                // A ring edge faces the parent.
                let r = Rot2::from_angle(PI / size as f32) * (-dir * radius);
                let ids: Vec<usize> = (0..size)
                    .map(|k| d.add(center + Rot2::from_angle(TAU * k as f32 / size as f32) * r, "C"))
                    .collect();
                for k in 0..size {
                    d.link(ids[k], ids[(k + 1) % size], kind(k))
                }
                if size == 5 {
                    d.ring_circles.push(ids.clone())
                }
                crate::attach::make_node(d, i, ids, crate::attach::AttachKind::Multi);
                grown(i)
            } else {
                let c = d.sprout(i, 1);
                let dir = d.atoms[c].p - d.atoms[i].p;
                ring_from(d, c, dir, size, kind);
                grown(i)
            }
        }
        Sprout::Generic => {
            let j = d.sprout(i, 1);
            Some(Grown {
                hot: j,
                edit_label: true,
            })
        }
    }
}

/// Puts a ring below an isolated metal, or above it (staggered) when the
/// space below is already taken.
fn pi_ligand(d: &mut Doc, m: usize, size: usize, kind: impl Fn(usize) -> u8) -> Vec<usize> {
    let len = d.bond_length();
    let p = d.atoms[m].p;
    let radius = len / (2. * (PI / size as f32).sin());
    let gap = radius + 0.75 * len;
    let below_taken = d
        .atoms
        .iter()
        .enumerate()
        .any(|(j, a)| j != m && a.p.y > p.y + 1. && (a.p - (p + V::new(0., gap))).length() < radius + 1.);
    // An edge (not a vertex) faces the metal, so the multicenter bond to
    // the ring centre does not run through a ring atom.
    let (center, turn) = if below_taken {
        (p - V::new(0., gap), if size % 2 == 1 { 0. } else { PI / size as f32 })
    } else {
        (p + V::new(0., gap), PI / size as f32)
    };
    let r = Rot2::from_angle(turn) * V::new(0., -radius);
    let ids: Vec<usize> = (0..size)
        .map(|k| d.add(center + Rot2::from_angle(TAU * k as f32 / size as f32) * r, "C"))
        .collect();
    for k in 0..size {
        d.link(ids[k], ids[(k + 1) % size], kind(k))
    }
    ids
}

/// Ring fusions for the bond hotkeys (ChemDraw `FUSERING` values).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Fuse {
    Cyclopentadiene,
    Benzene,
    Ring(usize),
    Chair1,
    Chair2,
}
impl Fuse {
    pub fn from_value(v: &str) -> Option<Self> {
        match v.trim().parse::<usize>().ok()? {
            1 => Some(Fuse::Cyclopentadiene),
            2 => Some(Fuse::Benzene),
            n @ 3..=8 => Some(Fuse::Ring(n)),
            9 => Some(Fuse::Chair1),
            10 => Some(Fuse::Chair2),
            _ => None,
        }
    }
    pub fn name(self) -> String {
        match self {
            Fuse::Cyclopentadiene => "fuse cyclopentadiene".into(),
            Fuse::Benzene => "fuse benzene".into(),
            Fuse::Ring(n) => format!("fuse {n}-membered ring"),
            Fuse::Chair1 => "fuse chair cyclohexane 1".into(),
            Fuse::Chair2 => "fuse chair cyclohexane 2".into(),
        }
    }
}

/// +1 or -1: the side of bond `i` (left = `rot90` of `.0 -> .1`) for a new
/// ring. A `hint` point (the pointer) wins; otherwise the side with fewer
/// substituents.
pub fn fuse_side(d: &Doc, i: usize, hint: Option<V>) -> f32 {
    let Bond(a, b, _) = d.bonds[i];
    let (pa, pb) = (d.atoms[a].p, d.atoms[b].p);
    let normal = (pb - pa).rot90();
    if let Some(h) = hint {
        let s = (h - (pa + pb) * 0.5).dot(normal);
        if s.abs() > 1e-3 {
            return s.signum();
        }
    }
    let mut score = 0.;
    for (x, y) in [(a, b), (b, a)] {
        for j in neighbors(d, x) {
            if j != y {
                score += (d.atoms[j].p - (pa + pb) * 0.5).dot(normal).signum()
            }
        }
    }
    if score > 0. {
        -1.
    } else {
        1.
    }
}

/// Fuses a ring onto bond `i`, on side `side` (see [`fuse_side`]).
pub fn fuse(d: &mut Doc, i: usize, f: Fuse, side: f32) {
    let Bond(a, b, _) = d.bonds[i];
    let (pa, pb) = (d.atoms[a].p, d.atoms[b].p);
    let normal = (pb - pa).rot90().normalized();
    let mid = (pa + pb) * 0.5;
    match f {
        Fuse::Benzene | Fuse::Ring(_) => {
            let (n, arom) = match f {
                Fuse::Ring(n) => (n, false),
                _ => (6, true),
            };
            // Doc::ring fuses onto the bond nearest the point, on its side.
            let p = mid + normal * side * 2.;
            d.ring(p, n, arom)
        }
        Fuse::Cyclopentadiene => {
            // Ring atoms a, b, c2, c3, c4; two double bonds away from the
            // junction atoms that already carry one.
            let ids = polygon_on(d, a, b, 5, side);
            let ma = has_multiple(d, a);
            let mb = has_multiple(d, b);
            // Bonds after the shared one: 1 = b-c2, 2 = c2-c3, 3 = c3-c4, 4 = c4-a.
            let doubles: &[usize] = match (ma, mb) {
                (false, false) | (true, false) => &[1, 3],
                (false, true) => &[2, 4],
                (true, true) => &[2],
            };
            for k in 1..5 {
                let (x, y) = (ids[k], ids[(k + 1) % 5]);
                if d.find(x, y).is_none() {
                    d.link(x, y, if doubles.contains(&k) { 2 } else { 1 })
                }
            }
        }
        Fuse::Chair1 | Fuse::Chair2 => {
            // Chair templates are owned by rings.rs (WP5); fuse on this bond
            // on the hotspot side.
            let variant = if f == Fuse::Chair2 { 2 } else { 1 };
            crate::rings::chair(d, mid + normal * side * 2., variant, Some(i));
        }
    }
}

/// Regular `n`-gon on bond a-b, on `side`; returns [a, b, others...].
fn polygon_on(d: &mut Doc, a: usize, b: usize, n: usize, side: f32) -> Vec<usize> {
    let (pa, pb) = (d.atoms[a].p, d.atoms[b].p);
    let half = PI / n as f32;
    let e = pb - pa;
    let center = pa + e * 0.5 + e.rot90() * side / (2. * half.tan());
    // Walk from b away from a around the center.
    let r = pb - center;
    let turn = (r.angle() - (pa - center).angle() + PI).rem_euclid(TAU) - PI;
    let step = turn.signum() * TAU / n as f32;
    let mut ids = vec![a, b];
    for k in 1..n - 1 {
        ids.push(d.vertex(center + Rot2::from_angle(step * k as f32) * r))
    }
    ids
}

/// Chair cyclohexane template (unit bond length, the side view of a chair
/// with acute tips); `flip` gives the other orientation. Opposite bonds are
/// parallel. Atoms 0-1 form a side bond with the whole ring on one side.
/// Bond fusion now uses `rings::chair` (WP5); this template is kept for
/// its geometry test.
#[cfg(test)]
pub fn chair(flip: bool) -> [V; 6] {
    let a = V::angled(153.4f32.to_radians());
    let b = V::angled((-151.4f32).to_radians());
    let c = V::angled(120.7f32.to_radians());
    let mut p = [a + b, a + b + c, b + c, c, V::ZERO, a];
    if flip {
        for v in &mut p {
            v.y = -v.y
        }
    }
    p
}

#[cfg(test)]
mod tests {
    use super::*;
    use eframe::egui::vec2;

    fn methane() -> Doc {
        let mut d = Doc::default();
        d.add(V::ZERO, "C");
        d
    }
    fn angle_at(d: &Doc, a: usize, b: usize, c: usize) -> f32 {
        let u = d.atoms[a].p - d.atoms[b].p;
        let v = d.atoms[c].p - d.atoms[b].p;
        (u.dot(v) / (u.length() * v.length())).acos().to_degrees()
    }
    fn formula(d: &Doc) -> String {
        d.analyze().formula()
    }
    fn hexagon() -> Doc {
        let mut d = Doc::default();
        d.ring(V::ZERO, 6, false);
        d
    }

    #[test]
    fn linear_three_times_gives_butane() {
        let mut d = methane();
        let mut hot = 0;
        for _ in 0..3 {
            hot = apply(&mut d, hot, Sprout::Linear).unwrap().hot;
        }
        assert_eq!(d.atoms.len(), 4);
        assert_eq!(formula(&d), "C4H10");
        assert!((angle_at(&d, 0, 1, 2) - 120.).abs() < 1.);
        assert!((angle_at(&d, 1, 2, 3) - 120.).abs() < 1.);
        // Zig-zag: atoms 0 and 3 lie on opposite sides of the 1-2 bond.
        let e = d.atoms[2].p - d.atoms[1].p;
        let side = |k: usize| {
            let v = d.atoms[k].p - d.atoms[1].p;
            e.x * v.y - e.y * v.x
        };
        assert!(side(0) * side(3) < 0.);
    }

    #[test]
    fn cyclic_turns_the_other_way() {
        let mut d = methane();
        let a = apply(&mut d, 0, Sprout::Linear).unwrap().hot;
        let b = apply(&mut d, a, Sprout::Linear).unwrap().hot;
        let c = apply(&mut d, b, Sprout::Cyclic).unwrap().hot;
        let e = d.atoms[b].p - d.atoms[a].p;
        let side = |k: usize| {
            let v = d.atoms[k].p - d.atoms[a].p;
            e.x * v.y - e.y * v.x
        };
        assert!(side(0) * side(c) > 0., "cis turn");
        // On a secondary atom: a longer bond.
        let mut r = hexagon();
        let j = apply(&mut r, 0, Sprout::Cyclic).unwrap().hot;
        assert!(((r.atoms[j].p - r.atoms[0].p).length() - 1.5 * r.bond_length()).abs() < 0.1);
    }

    #[test]
    fn carbonyl_rules() {
        // Ethane: the primary carbon gets an acetyl group.
        let mut d = Doc::default();
        d.add(V::ZERO, "C");
        d.add(vec2(L, 0.), "C");
        d.link(0, 1, 1);
        apply(&mut d, 1, Sprout::Carbonyl).unwrap();
        assert_eq!(formula(&d), "C4H8O");
        let o = d.atoms.iter().position(|a| a.e == "O").unwrap();
        let co = d.bonds.iter().find(|b| b.0 == o || b.1 == o).unwrap();
        assert_eq!(co.2, 2);
        let c = co.0 + co.1 - o;
        let carbons = d
            .bonds
            .iter()
            .filter(|b| (b.0 == c || b.1 == c) && d.atoms[b.0 + b.1 - c].e == "C")
            .count();
        assert_eq!(carbons, 2, "ketone carbon between two carbons");
        // A ring CH2 becomes a ketone.
        let mut r = hexagon();
        apply(&mut r, 0, Sprout::Carbonyl).unwrap();
        assert_eq!(formula(&r), "C6H10O");
        assert_eq!(r.atoms.len(), 7);
    }

    #[test]
    fn rings_and_spiro() {
        let mut d = methane();
        apply(&mut d, 0, Sprout::Phenyl).unwrap();
        assert_eq!(formula(&d), "C7H8");
        let mut d = methane();
        apply(&mut d, 0, Sprout::Cyclohexyl).unwrap();
        assert_eq!(formula(&d), "C7H14");
        let mut r = hexagon();
        apply(&mut r, 0, Sprout::Cyclopentyl).unwrap();
        assert_eq!(r.atoms.len(), 10, "spiro shares the ring atom");
        assert_eq!(formula(&r), "C10H18");
        for (s, f) in [(Sprout::Cyclopropyl, "C4H8"), (Sprout::Cyclobutyl, "C5H10")] {
            let mut d = methane();
            apply(&mut d, 0, s).unwrap();
            assert_eq!(formula(&d), f);
        }
        // Bond lengths stay at the fixed length.
        let len = d.bond_length();
        for b in &d.bonds {
            assert!(((d.atoms[b.0].p - d.atoms[b.1].p).length() - len).abs() < 0.5);
        }
    }

    #[test]
    fn small_groups() {
        let mut d = methane();
        apply(&mut d, 0, Sprout::Methylidene).unwrap();
        assert_eq!(formula(&d), "C2H4");
        let mut d = methane();
        apply(&mut d, 0, Sprout::Dimethyl).unwrap();
        assert_eq!(formula(&d), "C3H8");
        let mut r = hexagon();
        apply(&mut r, 0, Sprout::Dimethyl).unwrap();
        assert_eq!(formula(&r), "C8H16");
        let a = angle_at(&r, 6, 0, 7);
        assert!(a > 80. && a < 100., "gem-dimethyl cross, got {a}");
        let mut d = methane();
        apply(&mut d, 0, Sprout::Alkyne).unwrap();
        assert_eq!(formula(&d), "C2H2");
        let mut d = methane();
        apply(&mut d, 0, Sprout::Linear).unwrap();
        let hot = apply(&mut d, 1, Sprout::Alkyne).unwrap().hot;
        assert_eq!(formula(&d), "C4H6");
        assert!((angle_at(&d, 1, 2, 3) - 180.).abs() < 1.);
        // `1` on the alkyne end continues straight.
        apply(&mut d, hot, Sprout::Linear).unwrap();
        assert!((angle_at(&d, 2, 3, 4) - 180.).abs() < 1.);
        let mut d = methane();
        apply(&mut d, 0, Sprout::TBu).unwrap();
        assert_eq!(formula(&d), "C5H12");
        assert!((angle_at(&d, 2, 1, 3) - 180.).abs() < 1.);
        assert!((angle_at(&d, 0, 1, 2) - 90.).abs() < 1.);
        let mut d = methane();
        let s = apply(&mut d, 0, Sprout::Sulfonyl).unwrap().hot;
        assert_eq!(d.atoms[s].e, "S");
        assert_eq!(d.atoms.iter().filter(|a| a.e == "O").count(), 2);
        let mut d = methane();
        apply(&mut d, 0, Sprout::Wedge).unwrap();
        assert_eq!(d.bonds[0].2, 4);
        let g = apply(&mut d, 0, Sprout::Generic).unwrap();
        assert!(g.edit_label);
    }

    #[test]
    fn metal_pi_ligands() {
        let mut d = Doc::default();
        d.add(V::ZERO, "Fe");
        assert_eq!(apply(&mut d, 0, Sprout::Cp).unwrap().hot, 0);
        assert_eq!(apply(&mut d, 0, Sprout::Cp).unwrap().hot, 0);
        // Two rings plus their multicenter nodes (WP-H: joined to the metal).
        assert_eq!(d.atoms.len(), 13);
        assert_eq!(formula(&d), "C10H10Fe");
        let below = d.atoms[1..7].iter().all(|a| a.p.y > 0.);
        let above = d.atoms[7..13].iter().all(|a| a.p.y < 0.);
        assert!(below && above, "one ring on each face");
        let mut d = Doc::default();
        d.add(V::ZERO, "Cr");
        apply(&mut d, 0, Sprout::Arene).unwrap();
        assert_eq!(formula(&d), "C6H6Cr");
    }

    #[test]
    fn cyclopentadiene_ring_tool() {
        // The J tool (Ring(5, true)) draws two double bonds, never an allene.
        let mut d = Doc::default();
        d.ring(V::ZERO, 5, true);
        assert_eq!(formula(&d), "C5H6");
        assert_eq!(d.bonds.iter().filter(|b| b.2 == 2).count(), 2);
        let mut d = Doc::default();
        d.ring(V::ZERO, 6, true);
        assert_eq!(formula(&d), "C6H6");
    }

    #[test]
    fn fusions() {
        let mut d = hexagon();
        let side = fuse_side(&d, 0, None);
        fuse(&mut d, 0, Fuse::Benzene, side);
        assert_eq!(d.atoms.len(), 10);
        for (f, atoms) in [
            (Fuse::Ring(3), 7),
            (Fuse::Ring(5), 9),
            (Fuse::Chair1, 10),
            (Fuse::Chair2, 10),
            (Fuse::Cyclopentadiene, 9),
        ] {
            let mut d = hexagon();
            let side = fuse_side(&d, 0, None);
            fuse(&mut d, 0, f, side);
            assert_eq!(d.atoms.len(), atoms, "{f:?}");
            // The new atoms are outside the first ring.
            for a in &d.atoms[6..] {
                assert!(a.p.length() > 30., "{f:?} landed inside");
            }
        }
        // Cyclopentadiene on a lone bond: C5H6 with two double bonds.
        let mut d = Doc::default();
        d.add(V::ZERO, "C");
        d.add(vec2(L, 0.), "C");
        d.link(0, 1, 1);
        fuse(&mut d, 0, Fuse::Cyclopentadiene, 1.);
        assert_eq!(formula(&d), "C5H6");
        assert_eq!(d.bonds.iter().filter(|b| b.2 == 2).count(), 2);
        // Chair: opposite bonds parallel, all atoms on one side of bond 0-1,
        // two acute tips.
        for flip in [false, true] {
            let c = chair(flip);
            let e = |k: usize| c[(k + 1) % 6] - c[k];
            for k in 0..3 {
                assert!((e(k) + e(k + 3)).length() < 1e-4);
                assert!((e(k).length() - 1.).abs() < 1e-4);
            }
            let sides: Vec<f32> = c[2..].iter().map(|&v| (e(0).x * (v - c[0]).y - e(0).y * (v - c[0]).x).signum()).collect();
            assert!(sides.iter().all(|&s| s == sides[0]));
            let tips = (0..6)
                .filter(|&k| {
                    let u = c[(k + 5) % 6] - c[k];
                    let v = c[(k + 1) % 6] - c[k];
                    u.normalized().dot(v.normalized()) > 0.5
                })
                .count();
            assert_eq!(tips, 2);
        }
    }
}
