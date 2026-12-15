//! Stereochemistry perception: CIP priorities (hierarchical digraph with
//! duplicate atoms for multiple bonds and ring closures), R/S descriptors from
//! 2D coordinates plus wedge/hash bonds, and E/Z descriptors for double bonds.
//!
//! Implemented rules: 1a (atomic number) and 2 (mass number). Rules 3-5
//! (like/unlike stereo descriptors, pseudo-asymmetry r/s) are not implemented.
use crate::{
    editor::{Editor, Tool},
    model::*,
    render::Mark,
};
use eframe::egui::{vec2, Color32, Ui, Vec2 as V};
use std::cmp::Ordering;

/// A substituent of a stereo unit: a drawn atom or an implicit hydrogen.
#[derive(Clone, Copy, PartialEq, Eq, Debug)]
pub enum Sub {
    Atom(usize),
    H,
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
        Self { adj, h, z, m }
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
            // Multiple bonds add duplicate atoms on both ends.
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
            Sub::Atom(j) => {
                let mut budget = BUDGET;
                self.build(j, root, &mut vec![root], &mut budget)
            }
        }
    }
    /// Orders substituents of `root` by CIP priority, highest first.
    /// Returns None if any two substituents are tied.
    fn rank(&self, root: usize, subs: &[Sub]) -> Option<Vec<Sub>> {
        let mut nodes: Vec<(Sub, Node)> = subs.iter().map(|&s| (s, self.branch(root, s))).collect();
        nodes.sort_by(|x, y| compare(&y.1, &x.1));
        if nodes
            .windows(2)
            .any(|w| compare(&w[0].1, &w[1].1) == Ordering::Equal)
        {
            return None;
        }
        Some(nodes.into_iter().map(|n| n.0).collect())
    }
    fn subs(&self, i: usize, except: Option<usize>) -> Vec<Sub> {
        let mut out: Vec<_> = self.adj[i]
            .iter()
            .filter(|&&(j, _)| Some(j) != except)
            .map(|&(j, _)| Sub::Atom(j))
            .collect();
        out.extend((0..self.h[i]).map(|_| Sub::H));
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
        self.bonds
            .iter()
            .filter(|b| b.0 == i || b.1 == i)
            .all(|b| !matches!(b.2, 2 | 3 | 7))
            && g.adj[i].len() + g.h[i] as usize == 4
            && g.h[i] <= 1
            && !special(&self.atoms[i].e)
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
                Sub::H => None,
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
                Sub::H => hydrogen,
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
                    Sub::H => 0.,
                };
                sides[s] = match top[0] {
                    Sub::Atom(_) => side(top[0]),
                    Sub::H => -side(top[1]),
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
        out
    }
    /// Canvas annotations for the given perception result.
    pub fn stereo_marks(&self, s: &Stereo) -> Vec<Mark> {
        const TINT: Color32 = Color32::from_rgb(150, 40, 165);
        let mut out = vec![];
        let neighbours = |i: usize| {
            self.bonds
                .iter()
                .filter(move |b| b.0 == i || b.1 == i)
                .map(move |b| (self.atoms[b.0 + b.1 - i].p - self.atoms[i].p).normalized())
        };
        for &(i, label) in &s.centres {
            let Some(c) = label else { continue };
            let p = self.atoms[i].p;
            let dir = (0..12)
                .map(|k| V::angled(k as f32 * std::f32::consts::TAU / 12. + 0.26))
                .min_by(|x, y| {
                    let crowd = |d: &V| neighbours(i).map(|n| n.dot(*d)).fold(-1f32, f32::max);
                    crowd(x).total_cmp(&crowd(y))
                })
                .unwrap_or(vec2(0., 1.));
            let r = if self.atoms[i].e == "C" { 17. } else { 22. };
            out.push(Mark::Text(p + dir * r, format!("({c})"), 11., TINT));
        }
        for &(k, c) in &s.bonds {
            let Bond(a, b, _) = self.bonds[k];
            let (pa, pb) = (self.atoms[a].p, self.atoms[b].p);
            let n = (pb - pa).normalized().rot90();
            let crowd: f32 = neighbours(a).chain(neighbours(b)).map(|d| d.dot(n)).sum();
            let side = if crowd > 0. { -n } else { n };
            out.push(Mark::Text(
                (pa + pb) * 0.5 + side * 15.,
                format!("({c})"),
                11.,
                TINT,
            ));
        }
        out
    }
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
    /// Overlay marks for the canvas (never part of exports).
    pub fn marks(&mut self, d: &Doc) -> Vec<Mark> {
        let s = self.get(d).clone();
        d.stereo_marks(&s)
    }
}

impl Editor {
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
                ui.small("CIP rules 1 and 2; pseudo-asymmetric (r/s) centres are not assigned.");
            },
        );
    }
}
