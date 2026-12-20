//! Stereochemistry perception: CIP priorities (hierarchical digraph with
//! duplicate atoms for multiple bonds and ring closures), R/S descriptors from
//! 2D coordinates plus wedge/hash bonds, and E/Z descriptors for double bonds.
//!
//! Implemented rules: 1a (atomic number) and 2 (mass number); ties between
//! two constitutionally identical ligands are then broken by rule 3 (a Z
//! double bond precedes E), rule 4 (4a: chirality centres before
//! pseudo-asymmetric ones in the same sphere; 4b: like
//! descriptor pairs before unlike ones; 4c: r before s; R5-2) and rule 5
//! (R precedes S), the last giving pseudo-asymmetric centres the lowercase
//! descriptors r/s (WP-I) when the two branches are mirror images.
//!
//! Centres with a lone pair (sulfoxides, sulfinamides, sulfinates,
//! selenoxides, sulfonium ions, phosphines, arsines) and P/As/S centres with
//! a formal double bond (phosphine oxides, phosphinates, phosphonates,
//! phosphates, P=S, sulfoximines) are tetrahedral too (R21-1): the lone pair
//! is a phantom ligand of atomic number 0, ranked last, and such a P=O or
//! S=O bond adds no duplicate atoms (the charge-separated P+-O- reading
//! ChemDraw's CIP labels follow: a P=O oxygen ranks below a P-OMe). A free
//! phosphinic, phosphonic or sulfinic acid is labelled as ChemDraw's own
//! library labels it (R22-1: its P-OH ranks above its P=O), though standard
//! InChI, whose mobile hydrogen makes the two oxygens one group, gives it no
//! centre; an anion's P=O and P-O- tie, so it has none. Drawn without a
//! stereo bond such an acid is not listed as an undefined centre (a DNA
//! strand's phosphodiesters are not stereocentres to fill in). A secondary
//! phosphine or S(=O)H centre is one when its hydrogen is a drawn atom (an
//! implicit H and the lone pair cannot both be placed).
//!
//! Show Stereochemistry is per object (WP-I): `Atom::stereo_shown` and
//! `BondMeta::stereo_shown` override the view toggle; forced indicators are
//! part of the drawing and can be erased one by one.
use crate::{
    editor::{Editor, Tool},
    model::*,
    render::Mark,
};
use eframe::egui::{Color32, Ui, Vec2 as V};
use std::cmp::Ordering;

/// A substituent of a stereo unit: a drawn atom, an implicit hydrogen or
/// the lone pair of a three-coordinate S, Se, P or As centre.
#[derive(Clone, Copy, PartialEq, Eq, Debug)]
pub enum Sub {
    Atom(usize),
    H,
    /// Lone pair: a phantom atom (atomic number 0), always ranked last.
    Lp,
}

/// Result of stereo perception for a whole drawing.
#[derive(Clone, Default, PartialEq, Debug)]
pub struct Stereo {
    /// Stereogenic tetrahedral centres: atom index and 'R'/'S', or None when
    /// the drawing does not specify the configuration (no wedge at the centre).
    pub centres: Vec<(usize, Option<char>)>,
    /// Stereogenic double bonds: bond index and 'E'/'Z'.
    pub bonds: Vec<(usize, char)>,
}

/// Node of the hierarchical digraph. Children are kept sorted, highest first.
struct Node {
    z: u16,
    m: u16,
    kids: Vec<Node>,
}

fn by_z(n: &Node) -> u16 {
    n.z
}
fn by_mass(n: &Node) -> u16 {
    n.m
}

/// Sphere-by-sphere comparison under one sequence rule. Sets of substituents
/// are compared in the order of precedence of the atoms they hang from.
fn compare_rule(a: &Node, b: &Node, key: fn(&Node) -> u16) -> Ordering {
    let o = key(a).cmp(&key(b));
    if o != Ordering::Equal {
        return o;
    }
    let mut level: Vec<(Option<&Node>, Option<&Node>)> = vec![(Some(a), Some(b))];
    while !level.is_empty() {
        let mut next = vec![];
        for (x, y) in &level {
            let kx = x.map_or(&[][..], |n| &n.kids[..]);
            let ky = y.map_or(&[][..], |n| &n.kids[..]);
            for i in 0..kx.len().max(ky.len()) {
                let (p, q) = (kx.get(i), ky.get(i));
                // Missing positions are phantom atoms (atomic number 0).
                let o = p.map_or(0, key).cmp(&q.map_or(0, key));
                if o != Ordering::Equal {
                    return o;
                }
                next.push((p, q));
            }
        }
        level = next;
    }
    Ordering::Equal
}

fn compare(a: &Node, b: &Node) -> Ordering {
    compare_rule(a, b, by_z).then_with(|| compare_rule(a, b, by_mass))
}

struct Graph {
    adj: Vec<Vec<(usize, u8)>>,
    h: Vec<u8>,
    z: Vec<u16>,
    m: Vec<u16>,
    /// Centres whose fourth ligand is a lone pair.
    lp: Vec<bool>,
}

const BUDGET: usize = 6000;

impl Graph {
    fn new(doc: &Doc) -> Self {
        let n = doc.atoms.len();
        let mut adj = vec![vec![]; n];
        for &Bond(a, b, k) in &doc.bonds {
            if a == b || a >= n || b >= n {
                continue;
            }
            let order = if (1..=3).contains(&k) { k } else { 1 };
            adj[a].push((b, order));
            adj[b].push((a, order));
        }
        let v = doc.valences();
        let h = (0..n)
            .map(|i| doc.hydrogens(i, v[i]).clamp(0, 4) as u8)
            .collect();
        let (mut z, mut m) = (vec![0; n], vec![0; n]);
        for (i, a) in doc.atoms.iter().enumerate() {
            let symbol = if a.e == "C•" { "C" } else { a.e.as_str() };
            if let Some(e) = element(symbol) {
                let (_, number, _, weight) = ELEMENTS[e];
                z[i] = number as u16;
                m[i] = if a.isotope != 0 {
                    a.isotope
                } else if weight > 0. {
                    weight.round() as u16
                } else {
                    2 * number as u16
                };
            }
        }
        let lp = vec![false; n];
        let mut g = Self { adj, h, z, m, lp };
        for i in 0..n {
            g.lp[i] = lone_pair_centre(doc, &g, i)
        }
        g
    }
    fn duplicate(&self, i: usize) -> Node {
        Node {
            z: self.z[i],
            m: self.m[i],
            kids: vec![],
        }
    }
    fn build(&self, at: usize, from: usize, path: &mut Vec<usize>, budget: &mut usize) -> Node {
        let mut node = self.duplicate(at);
        if *budget == 0 {
            return node;
        }
        *budget -= 1;
        path.push(at);
        for &(j, order) in &self.adj[at] {
            if j != from {
                node.kids.push(if path.contains(&j) {
                    // Ring closure: a duplicate of the atom already on the path.
                    self.duplicate(j)
                } else {
                    self.build(j, at, path, budget)
                });
            }
            // Multiple bonds add duplicate atoms on both ends, except the
            // formal double bond of a P, As, S, Se or Te to O, S, Se, Te or
            // N (P=O, S=O, P=S, S=N), which counts as the single bond of
            // its charge-separated form (P+-O-), as in ChemDraw.
            let ylidic = |x: u16, y: u16| matches!(x, 15 | 33 | 16 | 34 | 52) && matches!(y, 8 | 16 | 34 | 52 | 7);
            let order = if order == 2 && (ylidic(self.z[at], self.z[j]) || ylidic(self.z[j], self.z[at])) { 1 } else { order };
            for _ in 1..order {
                node.kids.push(self.duplicate(j))
            }
        }
        for _ in 0..self.h[at] {
            node.kids.push(Node {
                z: 1,
                m: 1,
                kids: vec![],
            })
        }
        path.pop();
        node.kids.sort_by(|x, y| compare(y, x));
        node
    }
    fn branch(&self, root: usize, sub: Sub) -> Node {
        match sub {
            Sub::H => Node {
                z: 1,
                m: 1,
                kids: vec![],
            },
            Sub::Lp => Node {
                z: 0,
                m: 0,
                kids: vec![],
            },
            Sub::Atom(j) => {
                let mut budget = BUDGET;
                self.build(j, root, &mut vec![root], &mut budget)
            }
        }
    }
    /// Orders substituents of `root` by CIP priority, highest first.
    /// Returns None if any two substituents are tied.
    fn rank(&self, root: usize, subs: &[Sub]) -> Option<Vec<Sub>> {
        let (order, ties) = self.rank_ties(root, subs);
        ties.is_empty().then_some(order)
    }
    /// Substituents by rules 1 and 2, highest first, with the positions `k`
    /// where `order[k]` and `order[k + 1]` are tied.
    fn rank_ties(&self, root: usize, subs: &[Sub]) -> (Vec<Sub>, Vec<usize>) {
        let mut nodes: Vec<(Sub, Node)> = subs.iter().map(|&s| (s, self.branch(root, s))).collect();
        nodes.sort_by(|x, y| compare(&y.1, &x.1));
        let ties = (0..nodes.len().saturating_sub(1))
            .filter(|&k| compare(&nodes[k].1, &nodes[k + 1].1) == Ordering::Equal)
            .collect();
        (nodes.into_iter().map(|n| n.0).collect(), ties)
    }
    /// Stereo descriptors met walking breadth-first from `start` away from
    /// `root`: (sphere, descriptor) for centres and double bonds.
    fn signature(&self, root: usize, start: usize, centre: &[Option<char>], bond: &[(usize, usize, char)]) -> Vec<(usize, char)> {
        let mut seen = vec![false; self.adj.len()];
        seen[root] = true;
        seen[start] = true;
        let mut queue = std::collections::VecDeque::from([(start, 1usize)]);
        let mut out = vec![];
        while let Some((x, depth)) = queue.pop_front() {
            if let Some(c) = centre[x] {
                out.push((depth, c))
            }
            for &(y, _) in &self.adj[x] {
                if let Some(&(_, _, c)) = bond.iter().find(|b| (b.0 == x && b.1 == y) || (b.0 == y && b.1 == x)) {
                    if !seen[y] || x < y {
                        out.push((depth, c))
                    }
                }
                if !seen[y] {
                    seen[y] = true;
                    queue.push_back((y, depth + 1))
                }
            }
        }
        out.sort_by_key(|e| e.0);
        out.dedup();
        out
    }
    fn subs(&self, i: usize, except: Option<usize>) -> Vec<Sub> {
        let mut out: Vec<_> = self.adj[i]
            .iter()
            .filter(|&&(j, _)| Some(j) != except)
            .map(|&(j, _)| Sub::Atom(j))
            .collect();
        out.extend((0..self.h[i]).map(|_| Sub::H));
        if except.is_none() && self.lp[i] {
            out.push(Sub::Lp)
        }
        out
    }
    /// Shortest path length between a and b that avoids their direct bond.
    fn ring_size(&self, a: usize, b: usize) -> Option<usize> {
        let mut dist = vec![usize::MAX; self.adj.len()];
        dist[a] = 0;
        let mut queue = std::collections::VecDeque::from([a]);
        while let Some(i) = queue.pop_front() {
            for &(j, _) in &self.adj[i] {
                if (i == a && j == b) || dist[j] != usize::MAX {
                    continue;
                }
                dist[j] = dist[i] + 1;
                if j == b {
                    return Some(dist[j] + 1);
                }
                queue.push_back(j)
            }
        }
        None
    }
}

/// Ranks two constitutionally identical branches by their stereo
/// descriptors ((sphere, descriptor) lists, nearest first): Some((x
/// first, pseudo-asymmetric)) or None when the rules cannot decide.
pub(crate) fn rules_3_to_5(sx: &[(usize, char)], sy: &[(usize, char)]) -> Option<(bool, bool)> {
    let part = |s: &[(usize, char)], ez: bool| -> Vec<(usize, char)> {
        s.iter().copied().filter(|e| matches!(e.1, 'E' | 'Z') == ez).collect()
    };
    // Rule 3: Z precedes E.
    let (ex, ey) = (part(sx, true), part(sy, true));
    if let Some((a, b)) = ex.iter().zip(&ey).find(|(a, b)| a != b) {
        if a.0 != b.0 {
            return None;
        }
        return match (a.1, b.1) {
            ('Z', 'E') => Some((true, false)),
            ('E', 'Z') => Some((false, false)),
            _ => None,
        };
    }
    if ex.len() != ey.len() {
        return None;
    }
    let (cx, cy) = (part(sx, false), part(sy, false));
    // Constitutionally identical branches have their stereogenic units in
    // the same spheres; anything else is an undefined centre in the drawing.
    if cx.len() != cy.len() || cx.iter().zip(&cy).any(|(a, b)| a.0 != b.0) {
        return None;
    }
    // Rule 4a: at the same sphere a chirality centre (R/S) precedes a
    // pseudo-asymmetric one (r/s).
    for (a, b) in cx.iter().zip(&cy) {
        let (ua, ub) = (a.1.is_ascii_uppercase(), b.1.is_ascii_uppercase());
        if ua != ub {
            return Some((ua, false));
        }
    }
    // Rule 4b: like pairs (relative to the first descriptor) before unlike.
    let rel = |c: &[(usize, char)]| -> Vec<bool> {
        let r = c.iter().find(|e| e.1.is_ascii_uppercase()).map(|e| e.1);
        c.iter().filter(|e| e.1.is_ascii_uppercase()).map(|e| Some(e.1) == r).collect()
    };
    if let Some((a, _)) = rel(&cx).iter().zip(&rel(&cy)).find(|(a, b)| a != b) {
        return Some((*a, false));
    }
    // Rule 4c: r precedes s.
    let low = |c: &[(usize, char)]| -> Vec<char> { c.iter().map(|e| e.1).filter(char::is_ascii_lowercase).collect() };
    if let Some((a, _)) = low(&cx).iter().zip(&low(&cy)).find(|(a, b)| a != b) {
        return Some((*a == 'r', false));
    }
    // Rule 5: R precedes S; mirror-image branches make the centre pseudo-asymmetric.
    let (a, _) = cx.iter().zip(&cy).find(|(a, b)| a.1 != b.1)?;
    let mirror = cx.iter().zip(&cy).all(|(a, b)| match a.1 {
        'R' => b.1 == 'S',
        'S' => b.1 == 'R',
        c => b.1 == c,
    });
    Some((a.1 == 'R', mirror))
}

/// A three-coordinate centre whose lone pair is its fourth ligand: a
/// sulfoxide, sulfinamide, sulfinate or selenoxide S/Se (one double bond), a
/// sulfonium S+/Se+ (single bonds) or a phosphine/arsine (single bonds). Free
/// amines invert and are never centres (nor, as in ChemDraw, aziridine N).
/// A hydrogen counts only as a drawn atom (R2P–H, RS(=O)–H): with an
/// implicit H and the lone pair both unplaced the drawing has no
/// configuration, and ChemScript reads such a molfile as none too (R22-1).
fn lone_pair_centre(doc: &Doc, g: &Graph, i: usize) -> bool {
    if g.adj[i].len() != 3 || g.h[i] != 0 || g.adj[i].iter().any(|e| e.1 > 2) || !doc.atoms[i].radical.absent() {
        return false;
    }
    let doubles = g.adj[i].iter().filter(|e| e.1 == 2).count();
    match (doc.atoms[i].e.as_str(), doc.atoms[i].q) {
        ("S" | "Se" | "Te", 0) => doubles == 1,
        ("S" | "Se" | "Te", 1) | ("P" | "As", 0) => doubles == 0,
        _ => false,
    }
}

/// Two ligands of `i` that are one group in another tautomer or resonance
/// form: terminal O, S or Se of one element, each double-bonded or carrying
/// a hydrogen or a negative charge (P(=O)OH, P(=O)O-, S(=O)OH, P(=S)SH,
/// P(=O)(S-)SH): an acid's proton or charge moves between them, and
/// standard InChI makes them one mobile-H group. (A P(=S)O- or P(=O)SH
/// phosphorothioate keeps an S and an O apart: review-21.) Since R22-1 such
/// a centre is labelled when drawn with a stereo bond (ChemScript labels
/// it) and is otherwise not listed at all.
fn mobile_pair(doc: &Doc, g: &Graph, i: usize) -> bool {
    // Drawn hydrogen atoms (an O–D) count as the atom's hydrogens.
    let drawn_h = |j: usize| g.adj[j].iter().filter(|&&(k, _)| k != i && doc.atoms[k].e == "H").count();
    let terminal: Vec<(usize, u8)> = g.adj[i]
        .iter()
        .copied()
        .filter(|&(j, _)| g.adj[j].len() == 1 + drawn_h(j) && matches!(doc.atoms[j].e.as_str(), "O" | "S" | "Se"))
        .collect();
    let mobile = |y: usize, oy: u8| oy == 2 || g.h[y] > 0 || drawn_h(y) > 0 || doc.atoms[y].q < 0;
    terminal.iter().any(|&(x, ox)| mobile(x, ox) && terminal.iter().any(|&(y, oy)| y != x && doc.atoms[y].e == doc.atoms[x].e && mobile(y, oy)))
}

fn det(a: [f32; 3], b: [f32; 3], c: [f32; 3]) -> f32 {
    a[0] * (b[1] * c[2] - b[2] * c[1]) - a[1] * (b[0] * c[2] - b[2] * c[0])
        + a[2] * (b[0] * c[1] - b[1] * c[0])
}
fn cross(a: V, b: V) -> f32 {
    a.x * b.y - a.y * b.x
}

impl Doc {
    /// CIP ranking of the substituents of atom `i`, highest priority first.
    pub fn cip_rank(&self, i: usize) -> Option<Vec<Sub>> {
        let g = Graph::new(self);
        g.rank(i, &g.subs(i, None))
    }
    fn tetrahedral(&self, g: &Graph, i: usize) -> bool {
        let wavy_or_triple = self.bonds.iter().filter(|b| b.0 == i || b.1 == i).any(|b| matches!(b.2, 3 | 7));
        if wavy_or_triple || special(&self.atoms[i].e) {
            return false;
        }
        let doubles = g.adj[i].iter().filter(|e| e.1 == 2).count();
        let four = g.adj[i].len() + g.h[i] as usize == 4 && g.h[i] <= 1;
        let plain = four && doubles == 0;
        // P=O, P=S, P=N centres (phosphine oxides to phosphates) and
        // sulfoximines: four drawn ligands, the double bonds duplicated.
        // (A secondary phosphine oxide's P–H is its fourth ligand.)
        let hypervalent = four
            && match (self.atoms[i].e.as_str(), self.atoms[i].q) {
                ("P" | "As", 0) => doubles == 1,
                ("S" | "Se", 0) => doubles == 2 && g.h[i] == 0,
                // Oxosulfonium S+(=O) (review-21: isoelectronic with a
                // sulfoximine; ChemScript and the InChI give it a centre).
                ("S" | "Se", 1) => doubles == 1 && g.h[i] == 0,
                _ => false,
            };
        // R22-1 (X10a): a free acid's P(=O)OH, S(=O)OH, P(=S)SH drawn with a
        // stereo bond is a centre too: ChemScript (ChemDraw 23's library)
        // labels it, the OH ranked above the =O (no duplicate atom on the
        // P=O, see `build`); where the two are alike (P(=O)O-, P(=S)S-)
        // they tie and `rank` drops it. Without a stereo bond it is not an
        // undefined centre: like standard InChI, the phosphodiesters of a
        // DNA or RNA strand are not stereocentres to fill in.
        (plain || hypervalent || g.lp[i]) && (self.bonds.iter().any(|b| b.0 == i && matches!(b.2, 4 | 5 | 15 | 16)) || !mobile_pair(self, g, i))
    }
    /// Unit 3D direction from atom i to substituent j, in a right-handed frame
    /// (x right, y up, z toward the viewer).
    fn direction(&self, i: usize, j: usize) -> [f32; 3] {
        let d = (self.atoms[j].p - self.atoms[i].p).normalized();
        let z = self
            .bonds
            .iter()
            .find(|b| b.0 == i && b.1 == j)
            .map_or(0f32, |b| match b.2 {
                // Bold and hollow wedges point up like the plain wedge (as
                // in MOL export and the stereo warnings).
                4 | 15 | 16 => 1.,
                5 => -1.,
                _ => 0.,
            });
        let n = (1. + z * z).sqrt();
        [d.x / n, -d.y / n, z / n]
    }
    fn chirality(&self, i: usize, order: &[Sub]) -> Option<char> {
        let explicit: Vec<[f32; 3]> = order
            .iter()
            .filter_map(|s| match s {
                Sub::Atom(j) => Some(self.direction(i, *j)),
                Sub::H | Sub::Lp => None,
            })
            .collect();
        let sum = explicit
            .iter()
            .fold([0.; 3], |s, v| [s[0] + v[0], s[1] + v[1], s[2] + v[2]]);
        let hydrogen = {
            let len = (sum[0] * sum[0] + sum[1] * sum[1] + sum[2] * sum[2])
                .sqrt()
                .max(1e-6);
            [-sum[0] / len, -sum[1] / len, -sum[2] / len]
        };
        let v: Vec<[f32; 3]> = order
            .iter()
            .map(|s| match s {
                Sub::Atom(j) => self.direction(i, *j),
                Sub::H | Sub::Lp => hydrogen,
            })
            .collect();
        let rel = |k: usize| [v[k][0] - v[3][0], v[k][1] - v[3][1], v[k][2] - v[3][2]];
        let volume = det(rel(0), rel(1), rel(2));
        if volume.abs() < 1e-3 {
            None
        } else if volume < 0. {
            Some('R')
        } else {
            Some('S')
        }
    }
    /// Perceives stereocentres and stereogenic double bonds.
    pub fn stereo(&self) -> Stereo {
        let g = Graph::new(self);
        let mut out = Stereo::default();
        for i in 0..self.atoms.len() {
            if !self.tetrahedral(&g, i) {
                continue;
            }
            let Some(order) = g.rank(i, &g.subs(i, None)) else {
                continue;
            };
            let wedged = self.bonds.iter().any(|b| b.0 == i && matches!(b.2, 4 | 5 | 15 | 16));
            out.centres.push((
                i,
                if wedged {
                    self.chirality(i, &order)
                } else {
                    None
                },
            ));
        }
        let mut pending = vec![];
        for i in 0..self.atoms.len() {
            if self.tetrahedral(&g, i) && !out.centres.iter().any(|c| c.0 == i) {
                pending.push(i)
            }
        }
        let wavy = |i: usize| {
            self.bonds
                .iter()
                .any(|b| b.2 == 7 && (b.0 == i || b.1 == i))
        };
        let doubles = |i: usize| g.adj[i].iter().filter(|e| e.1 >= 2).count();
        for (k, &Bond(a, b, kind)) in self.bonds.iter().enumerate() {
            if kind != 2 || a == b || wavy(a) || wavy(b) || doubles(a) > 1 || doubles(b) > 1 {
                continue;
            }
            if g.ring_size(a, b).is_some_and(|n| n < 8) {
                continue;
            }
            // Review-21: the S=N of a sulfilimine (C=S of a sulfonium ylide)
            // whose S is a configured lone-pair centre is that centre's
            // ligand, not an E/Z double bond (ChemScript, the InChI).
            if [a, b].iter().any(|&e| g.lp[e] && out.centres.iter().any(|c| c.0 == e && c.1.is_some())) {
                continue;
            }
            let axis = self.atoms[b].p - self.atoms[a].p;
            let mut sides = [0f32; 2];
            let mut ok = true;
            for (s, (end, other)) in [(a, b), (b, a)].into_iter().enumerate() {
                let subs = g.subs(end, Some(other));
                let top = match subs.len() {
                    1 if subs[0] != Sub::H => Some(subs.clone()),
                    2 => g.rank(end, &subs),
                    _ => None,
                };
                let Some(top) = top else {
                    ok = false;
                    break;
                };
                let side = |sub: Sub| match sub {
                    Sub::Atom(j) => cross(
                        axis.normalized(),
                        (self.atoms[j].p - self.atoms[end].p).normalized(),
                    ),
                    Sub::H | Sub::Lp => 0.,
                };
                sides[s] = match top[0] {
                    Sub::Atom(_) => side(top[0]),
                    Sub::H | Sub::Lp => -side(top[1]),
                };
                // Reject drawings where the substituent is collinear with the bond.
                if sides[s].abs() < 0.1 {
                    ok = false;
                }
            }
            if ok {
                out.bonds
                    .push((k, if sides[0] * sides[1] > 0. { 'Z' } else { 'E' }));
            }
        }
        // Rules 3 to 5 for centres with two constitutionally identical
        // ligands (see `rules_3_to_5`).
        let mut centre = vec![None; self.atoms.len()];
        for &(i, c) in &out.centres {
            centre[i] = c
        }
        let bond: Vec<(usize, usize, char)> = out
            .bonds
            .iter()
            .map(|&(k, c)| (self.bonds[k].0, self.bonds[k].1, c))
            .collect();
        let mut found = vec![];
        for i in pending {
            let (mut order, ties) = g.rank_ties(i, &g.subs(i, None));
            let [k] = ties[..] else { continue };
            let (Sub::Atom(x), Sub::Atom(y)) = (order[k], order[k + 1]) else {
                continue;
            };
            let (sx, sy) = (g.signature(i, x, &centre, &bond), g.signature(i, y, &centre, &bond));
            let Some((first_x, pseudo)) = rules_3_to_5(&sx, &sy) else {
                continue;
            };
            if !first_x {
                order.swap(k, k + 1)
            }
            let wedged = self.bonds.iter().any(|b| b.0 == i && matches!(b.2, 4 | 5 | 15 | 16));
            let c = wedged
                .then(|| self.chirality(i, &order))
                .flatten()
                .map(|c| if pseudo { c.to_ascii_lowercase() } else { c });
            found.push((i, c))
        }
        out.centres.extend(found);
        out.centres.sort_by_key(|c| c.0);
        out
    }
    /// Where the indicator of each centre and double bond goes, and its text.
    pub fn stereo_items(&self, s: &Stereo) -> Vec<(Shown, V, String)> {
        let mut out = vec![];
        let neighbours = |i: usize| {
            self.bonds
                .iter()
                .filter(move |b| b.0 == i || b.1 == i)
                .map(move |b| (self.atoms[b.0 + b.1 - i].p - self.atoms[i].p).normalized())
        };
        for &(i, label) in &s.centres {
            let Some(c) = label else { continue };
            let dir = crate::enhanced::spots(self, i, 1)[0];
            let r = if self.atoms[i].e == "C" { 17. } else { 22. };
            out.push((Shown::Atom(i), self.atoms[i].p + dir * r, format!("({c})")));
        }
        for &(k, c) in &s.bonds {
            let Bond(a, b, _) = self.bonds[k];
            let (pa, pb) = (self.atoms[a].p, self.atoms[b].p);
            let n = (pb - pa).normalized().rot90();
            let crowd: f32 = neighbours(a).chain(neighbours(b)).map(|d| d.dot(n)).sum();
            let side = if crowd > 0. { -n } else { n };
            out.push((Shown::Bond(k), (pa + pb) * 0.5 + side * 15., format!("({c})")));
        }
        out
    }
    /// Canvas annotations for the given perception result.
    pub fn stereo_marks(&self, s: &Stereo) -> Vec<Mark> {
        const TINT: Color32 = Color32::from_rgb(150, 40, 165);
        self.stereo_items(s)
            .into_iter()
            .map(|(_, p, text)| Mark::Text(p, text, 11., TINT))
            .collect()
    }
    /// Show Stereochemistry override of a centre or double bond.
    pub fn shown(&self, x: Shown) -> Option<bool> {
        match x {
            Shown::Atom(i) => self.atoms[i].stereo_shown,
            Shown::Bond(k) => self.meta(k).stereo_shown,
        }
    }
    fn set_shown(&mut self, x: Shown, v: Option<bool>) {
        match x {
            Shown::Atom(i) => self.atoms[i].stereo_shown = v,
            Shown::Bond(k) => self.meta_mut(k).stereo_shown = v,
        }
    }
    /// The perception result restricted to indicators that are visible
    /// when the view toggle is `global`.
    pub fn visible_stereo(&self, s: &Stereo, global: bool) -> Stereo {
        Stereo {
            centres: s
                .centres
                .iter()
                .copied()
                .filter(|c| self.shown(Shown::Atom(c.0)).unwrap_or(global))
                .collect(),
            bonds: s
                .bonds
                .iter()
                .copied()
                .filter(|b| self.shown(Shown::Bond(b.0)).unwrap_or(global))
                .collect(),
        }
    }
}

/// An object that can show a CIP indicator.
#[derive(Clone, Copy, PartialEq, Eq, Debug)]
pub enum Shown {
    Atom(usize),
    Bond(usize),
}

thread_local! {
    static CACHE: std::cell::RefCell<Option<(Doc, Stereo)>> = const { std::cell::RefCell::new(None) };
}
/// Perception with a one-drawing cache (drawn every frame).
fn cached(d: &Doc) -> Stereo {
    CACHE.with(|c| {
        let mut c = c.borrow_mut();
        if c.as_ref().is_none_or(|x| x.0 != *d) {
            *c = Some((d.clone(), d.stereo()))
        }
        c.as_ref().unwrap().1.clone()
    })
}
/// Indicators switched on per object with Show Stereochemistry: they belong
/// to the drawing, so they print and export.
pub fn doc_marks(d: &Doc) -> Vec<Mark> {
    let atoms = d.atoms.iter().any(|a| a.stereo_shown == Some(true));
    let bonds = d.bond_meta.iter().any(|m| m.stereo_shown == Some(true));
    if !atoms && !bonds {
        return vec![];
    }
    let s = cached(d);
    d.stereo_marks(&d.visible_stereo(&s, false))
}
/// Eraser on a CIP indicator at `p`: hides it for that atom or bond.
pub fn erase_indicator(d: &mut Doc, p: V, global: bool) -> bool {
    let any = global
        || d.atoms.iter().any(|a| a.stereo_shown == Some(true))
        || d.bond_meta.iter().any(|m| m.stereo_shown == Some(true));
    if !any {
        return false;
    }
    let s = cached(d);
    let visible = d.visible_stereo(&s, global);
    let hit = d
        .stereo_items(&visible)
        .into_iter()
        .find(|(_, at, text)| (p - *at).abs().x <= text.len() as f32 * 3.4 + 3. && (p - *at).abs().y <= 9.);
    match hit {
        Some((x, ..)) => {
            d.set_shown(x, Some(false));
            true
        }
        None => false,
    }
}
/// Sets Show Stereochemistry on the centres and double bonds among `atoms`
/// (bonds need both ends); returns how many objects were found.
pub fn show_on(d: &mut Doc, atoms: &[usize], show: Option<bool>) -> usize {
    let s = d.stereo();
    let mut targets: Vec<Shown> = s
        .centres
        .iter()
        .filter(|c| atoms.contains(&c.0))
        .map(|c| Shown::Atom(c.0))
        .collect();
    targets.extend(
        s.bonds
            .iter()
            .filter(|b| atoms.contains(&d.bonds[b.0].0) && atoms.contains(&d.bonds[b.0].1))
            .map(|b| Shown::Bond(b.0)),
    );
    for &x in &targets {
        d.set_shown(x, show)
    }
    targets.len()
}

/// Editor state for the stereochemistry overlay, with a perception cache so
/// the canvas does not recompute CIP ranks every frame.
#[derive(Default)]
pub struct StereoView {
    pub show: bool,
    cache: Option<(Doc, Stereo)>,
}
impl StereoView {
    pub fn get(&mut self, d: &Doc) -> &Stereo {
        if self.cache.as_ref().is_none_or(|c| c.0 != *d) {
            self.cache = Some((d.clone(), d.stereo()))
        }
        &self.cache.as_ref().unwrap().1
    }
    /// Overlay marks for the canvas (never part of exports): objects
    /// without a Show Stereochemistry override, which `doc_marks` handles.
    pub fn marks(&mut self, d: &Doc) -> Vec<Mark> {
        let s = self.get(d).clone();
        let s = Stereo {
            centres: s.centres.into_iter().filter(|c| d.shown(Shown::Atom(c.0)).is_none()).collect(),
            bonds: s.bonds.into_iter().filter(|b| d.shown(Shown::Bond(b.0)).is_none()).collect(),
        };
        d.stereo_marks(&s)
    }
}

impl Editor {
    /// Object > Show Stereochemistry: toggles the indicators of the selected
    /// centres and double bonds, or the view toggle for the whole drawing
    /// (clearing per-object settings) when nothing is selected.
    pub fn toggle_show_stereo(&mut self) {
        let ids: Vec<usize> = self.selection.atoms.iter().copied().filter(|&i| i < self.doc.atoms.len()).collect();
        if ids.is_empty() {
            self.stereo.show = !self.stereo.show;
            let mut d = self.doc.clone();
            for a in &mut d.atoms {
                a.stereo_shown = None
            }
            for m in &mut d.bond_meta {
                m.stereo_shown = None
            }
            if d != self.doc {
                self.cmds.action = Some("Show Stereochemistry".into());
                self.change(d)
            }
            self.status = if self.stereo.show { "Stereochemistry shown" } else { "Stereochemistry hidden" }.into();
            return;
        }
        let s = self.stereo.get(&self.doc).clone();
        let visible = self.doc.visible_stereo(&s, self.stereo.show);
        let selected = |c: usize| ids.contains(&c);
        let all_on = s.centres.iter().filter(|c| selected(c.0)).all(|c| visible.centres.contains(c))
            && s.bonds
                .iter()
                .filter(|b| selected(self.doc.bonds[b.0].0) && selected(self.doc.bonds[b.0].1))
                .all(|b| visible.bonds.contains(b));
        let mut d = self.doc.clone();
        if show_on(&mut d, &ids, Some(!all_on)) == 0 {
            self.status = "No stereocentres or stereo double bonds in the selection".into();
            return;
        }
        self.cmds.action = Some("Show Stereochemistry".into());
        self.change(d)
    }
    pub fn stereo_ui(&mut self, ui: &mut Ui) {
        ui.checkbox(&mut self.stereo.show, "Show stereochemistry (R/S, E/Z)");
        let s = self.stereo.get(&self.doc).clone();
        if s.centres.is_empty() && s.bonds.is_empty() {
            return;
        }
        ui.collapsing(
            format!(
                "Stereochemistry: {} centre{}, {} double bond{}",
                s.centres.len(),
                if s.centres.len() == 1 { "" } else { "s" },
                s.bonds.len(),
                if s.bonds.len() == 1 { "" } else { "s" }
            ),
            |ui| {
                let mut pick = None;
                for &(i, label) in &s.centres {
                    let text = match label {
                        Some(c) => format!("Atom {}   {}   ({c})", i + 1, self.doc.atoms[i].e),
                        None => format!("Atom {}   {}   undefined", i + 1, self.doc.atoms[i].e),
                    };
                    let doc = &self.doc;
                    let r = ui
                        .selectable_label(self.selection.atoms == [i], text)
                        .on_hover_ui(|ui| {
                            if label.is_none() {
                                ui.label("Stereocentre without a wedge or hash bond at this atom");
                            }
                            if let Some(order) = doc.cip_rank(i) {
                                let names: Vec<_> = order
                                    .iter()
                                    .map(|s| match s {
                                        Sub::Atom(j) => format!("{}{}", doc.atoms[*j].e, j + 1),
                                        Sub::H => "H".into(),
                                        Sub::Lp => "lone pair".into(),
                                    })
                                    .collect();
                                ui.label(format!("CIP priority: {}", names.join(" > ")));
                            }
                        });
                    if r.clicked() {
                        pick = Some(vec![i])
                    }
                }
                for &(k, c) in &s.bonds {
                    let Bond(a, b, _) = self.doc.bonds[k];
                    if ui
                        .selectable_label(
                            self.selection.atoms == [a, b],
                            format!("Bond {}={}   ({c})", a + 1, b + 1),
                        )
                        .clicked()
                    {
                        pick = Some(vec![a, b])
                    }
                }
                if let Some(ids) = pick {
                    self.pan = -self.doc.atoms[ids[0]].p;
                    self.selection = Default::default();
                    self.selection.atoms = ids;
                    self.tool = Tool::Select
                }
                ui.small("CIP rules 1, 2, 3 (Z before E), 4 (like before unlike, r before s) and 5 (R before S: pseudo-asymmetric r/s).");
            },
        );
    }
}
