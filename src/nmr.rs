//! Estimated 1H and 13C NMR spectra from additive shift increments.
//!
//! The rules are classic textbook-level approximations: Grant–Paul style
//! alkane increments with functional-group alpha/beta/gamma terms, alkene
//! gem/cis/trans and Z1/Z2 increments, benzene ipso/ortho/meta/para
//! substituent increments, fixed values for carbonyl families and typical
//! ranges for exchangeable protons. Topologically equivalent atoms are merged
//! with an iterative (Morgan-style) refinement so each environment gives one
//! signal. Multiplicity follows the first-order n+1 rule over vicinal,
//! non-equivalent, non-exchangeable protons.
use crate::{editor::Editor, model::*, render::BLUE};
use eframe::egui::*;
use std::collections::{BTreeMap, BTreeSet};

#[derive(Default)]
pub struct NmrPanel {
    pub open: bool,
    pub carbon: bool,
    hover: Option<usize>,
    /// Last prediction, keyed by the drawing and the atoms analysed, so the
    /// window does not re-run the prediction every frame.
    cache: Option<(Doc, Vec<usize>, Spectrum)>,
}

impl NmrPanel {
    pub fn spectrum(&mut self, doc: &Doc, ids: &[usize]) -> Spectrum {
        if !self
            .cache
            .as_ref()
            .is_some_and(|c| c.1 == ids && c.0 == *doc)
        {
            self.cache = Some((doc.clone(), ids.to_vec(), predict(doc, ids)))
        }
        self.cache.as_ref().unwrap().2.clone()
    }
}

#[derive(Clone, Debug, PartialEq)]
pub struct Peak {
    pub shift: f64,
    /// Proton integration (1H) or number of equivalent carbons (13C).
    pub count: usize,
    /// First-order multiplicity (1H) or carbon type such as CH3 (13C).
    pub multiplicity: String,
    /// Document atom indices that give the signal (heavy atom and explicit H atoms).
    pub atoms: Vec<usize>,
}

#[derive(Clone, Debug, Default, PartialEq)]
pub struct Spectrum {
    pub proton: Vec<Peak>,
    pub carbon: Vec<Peak>,
}

#[derive(Clone, Copy, PartialEq, Debug)]
enum G {
    Methyl,
    Alkyl,
    Vinyl,
    Alkynyl,
    Aryl,
    Fused,
    Cho,
    Cor,
    Cooh,
    Coor,
    Conr,
    Cn,
    Oh,
    Or,
    Oar,
    Ocor,
    Nh2,
    Nhr,
    Nr2,
    Nhcor,
    No2,
    F,
    Cl,
    Br,
    I,
    Sh,
    Sr,
    So2,
    Other,
}
use G::*;

fn alkyl(g: G) -> bool {
    matches!(g, Methyl | Alkyl)
}

// ---- increment tables -------------------------------------------------------

/// 1H: effect of a group on the alpha position of an sp3 C–H.
fn h_alpha(g: G) -> f64 {
    match g {
        Methyl | Alkyl | Other => 0.,
        Vinyl => 0.8,
        Alkynyl => 0.9,
        Aryl | Fused => 1.45,
        Cho => 1.3,
        Cor | Cooh => 1.2,
        Coor => 1.15,
        Conr | Cn => 1.1,
        Oh => 2.45,
        Or => 2.35,
        Oar => 2.9,
        Ocor => 2.85,
        Nh2 | Nhr | Nr2 => 1.45,
        Nhcor => 1.95,
        No2 => 3.4,
        F => 3.4,
        Cl => 2.15,
        Br => 1.8,
        I => 1.3,
        Sh | Sr => 1.2,
        So2 => 2.0,
    }
}
/// 1H: effect of a group on the beta position of an sp3 C–H.
fn h_beta(g: G) -> f64 {
    match g {
        Methyl | Alkyl | Other => 0.,
        Vinyl => 0.1,
        Alkynyl => 0.15,
        Aryl | Fused | Oh | Or | F => 0.3,
        Cho | Cor | Cooh | Coor | Conr | Nhcor => 0.2,
        Cn | So2 => 0.4,
        Oar | Ocor | Sh | Sr => 0.35,
        Nh2 | Nhr | Nr2 => 0.15,
        No2 => 0.6,
        Cl => 0.5,
        Br => 0.75,
        I => 0.95,
    }
}
/// 1H: benzene ring substituent increments (ortho, meta, para).
fn h_ring(g: G) -> [f64; 3] {
    match g {
        Methyl => [-0.18, -0.11, -0.21],
        Alkyl => [-0.14, -0.06, -0.17],
        Vinyl => [0.06, -0.03, -0.10],
        Alkynyl => [0.15, -0.02, -0.01],
        Aryl | Fused => [0.37, 0.20, 0.10],
        Cho => [0.56, 0.22, 0.29],
        Cor => [0.62, 0.14, 0.21],
        Cooh => [0.85, 0.18, 0.27],
        Coor => [0.71, 0.11, 0.21],
        Conr => [0.61, 0.10, 0.17],
        Cn => [0.36, 0.18, 0.28],
        Oh => [-0.56, -0.12, -0.45],
        Or => [-0.48, -0.09, -0.44],
        Oar => [-0.29, -0.05, -0.23],
        Ocor => [-0.25, 0.03, -0.13],
        Nh2 => [-0.75, -0.25, -0.65],
        Nhr => [-0.80, -0.22, -0.68],
        Nr2 => [-0.66, -0.18, -0.67],
        Nhcor => [0.12, -0.07, -0.28],
        No2 => [0.95, 0.26, 0.38],
        F => [-0.26, 0.00, -0.20],
        Cl => [0.03, -0.02, -0.09],
        Br => [0.18, -0.08, -0.04],
        I => [0.39, -0.21, 0.00],
        Sh => [-0.08, -0.16, -0.22],
        Sr => [-0.08, -0.10, -0.24],
        So2 => [0.60, 0.25, 0.33],
        Other => [0.; 3],
    }
}
/// 1H: alkene substituent increments (gem, cis, trans) on a base of 5.25 ppm.
fn h_alkene(g: G) -> [f64; 3] {
    match g {
        Methyl | Alkyl => [0.45, -0.22, -0.28],
        Vinyl => [1.00, -0.09, -0.23],
        Alkynyl => [0.47, 0.38, 0.12],
        Aryl | Fused => [1.38, 0.36, -0.07],
        Cho => [1.02, 0.95, 1.17],
        Cor => [1.10, 1.12, 0.87],
        Cooh => [0.97, 1.41, 0.71],
        Coor => [0.80, 1.18, 0.55],
        Conr => [1.37, 0.98, 0.46],
        Cn => [0.27, 0.75, 0.55],
        Oh | Or => [1.22, -1.07, -1.21],
        Oar => [1.21, -0.60, -1.00],
        Ocor => [2.11, -0.35, -0.64],
        Nh2 | Nhr | Nr2 => [0.80, -1.26, -1.21],
        Nhcor => [2.08, -0.57, -0.72],
        No2 => [1.87, 1.32, 0.62],
        F => [1.54, -0.40, -1.02],
        Cl => [1.08, 0.18, 0.13],
        Br => [1.07, 0.45, 0.55],
        I => [1.14, 0.81, 0.88],
        Sh | Sr => [1.11, -0.29, -0.13],
        So2 => [1.55, 1.16, 0.93],
        Other => [0.; 3],
    }
}
/// 13C: alpha, beta and gamma effects of a group on an sp3 carbon (alkyl handled by chain walk).
fn c_sp3(g: G) -> [f64; 3] {
    match g {
        Methyl | Alkyl => [9.1, 9.4, -2.5],
        Vinyl => [21.5, 6.9, -2.1],
        Alkynyl => [4.5, 5.5, -3.5],
        Aryl | Fused => [23.0, 9.3, -2.6],
        Cho => [31.0, -0.5, -2.7],
        Cor => [32.0, 3.0, -3.0],
        Cooh => [21.0, 3.0, -2.8],
        Coor => [23.0, 2.5, -2.8],
        Conr => [22.0, 2.5, -2.0],
        Cn => [4.0, 3.0, -3.0],
        Oh => [49.0, 10.1, -6.2],
        Or => [58.0, 7.2, -5.8],
        Oar => [57.0, 7.0, -5.8],
        Ocor => [54.0, 6.5, -6.0],
        Nh2 => [28.3, 11.3, -5.1],
        Nhr => [36.9, 8.0, -4.6],
        Nr2 => [42.0, 5.0, -3.0],
        Nhcor => [28.3, 7.5, -4.6],
        No2 => [63.0, 3.0, -4.6],
        F => [70.0, 7.8, -6.8],
        Cl => [31.0, 10.5, -5.1],
        Br => [20.0, 10.6, -3.1],
        I => [-6.0, 11.3, -1.0],
        Sh => [11.0, 11.4, -3.6],
        Sr => [20.0, 6.5, -3.0],
        So2 => [44.0, 1.0, -3.0],
        Other => [0.; 3],
    }
}
/// 13C: benzene ring increments (ipso, ortho, meta, para) on a base of 128.5 ppm.
fn c_ring(g: G) -> [f64; 4] {
    match g {
        Methyl => [9.3, 0.7, -0.1, -2.9],
        Alkyl => [15.6, -0.5, 0.0, -2.6],
        Vinyl => [9.1, -2.4, 0.2, -0.5],
        Alkynyl => [-6.2, 3.6, -0.4, -0.3],
        Aryl => [13.1, -1.1, 0.5, -1.1],
        Fused => [5.3, -0.6, 0.5, -3.1],
        Cho => [8.2, 1.2, 0.5, 5.8],
        Cor => [8.9, 0.1, -0.1, 4.4],
        Cooh => [2.1, 1.6, -0.1, 5.2],
        Coor => [2.0, 1.2, -0.1, 4.3],
        Conr => [5.0, -1.2, 0.1, 3.4],
        Cn => [-15.7, 3.6, 0.7, 4.3],
        Oh => [26.9, -12.8, 1.4, -7.4],
        Or => [31.4, -14.4, 1.0, -7.7],
        Oar => [27.6, -11.2, -0.3, -6.9],
        Ocor => [22.4, -7.1, -0.4, -3.2],
        Nh2 => [18.2, -13.4, 0.8, -10.0],
        Nhr => [21.0, -16.2, 0.8, -11.6],
        Nr2 => [22.4, -15.7, 0.8, -11.8],
        Nhcor => [9.7, -8.1, 0.2, -4.4],
        No2 => [19.9, -4.9, 0.9, 6.1],
        F => [34.8, -13.0, 1.6, -4.4],
        Cl => [6.4, 0.2, 1.0, -2.0],
        Br => [-5.4, 3.4, 2.2, -1.0],
        I => [-32.2, 9.9, 2.6, -7.3],
        Sh => [2.1, 0.7, 0.3, -3.2],
        Sr => [10.2, -1.8, 0.4, -3.6],
        So2 => [12.3, -1.4, 0.8, 5.1],
        Other => [0.; 4],
    }
}
/// 13C: alkene increments for a group on the same (Z1) and the far (Z2) carbon, base 123.3 ppm.
fn c_alkene(g: G) -> [f64; 2] {
    match g {
        Methyl | Alkyl => [10.6, -7.9],
        Vinyl => [13.6, -7.0],
        Alkynyl => [-1.0, 3.0],
        Aryl | Fused => [12.5, -11.0],
        Cho => [15.3, 14.5],
        Cor => [15.0, 5.8],
        Cooh => [5.0, 9.8],
        Coor => [6.3, 7.0],
        Conr => [8.0, 4.0],
        Cn => [-15.1, 14.2],
        Oh | Or => [29.4, -38.9],
        Oar => [28.0, -36.0],
        Ocor => [18.4, -26.7],
        Nh2 | Nhr | Nr2 => [28.0, -32.0],
        Nhcor => [10.0, -15.0],
        No2 => [22.3, -0.9],
        F => [24.9, -34.3],
        Cl => [2.8, -6.1],
        Br => [-8.6, -0.9],
        I => [-38.1, 7.0],
        Sh | Sr => [14.0, -12.0],
        So2 => [14.0, 5.0],
        Other => [0.; 2],
    }
}

// ---- molecular graph ---------------------------------------------------------

struct Mol<'a> {
    doc: &'a Doc,
    /// Heavy (non-hydrogen) atoms under consideration.
    ids: Vec<usize>,
    adj: Vec<Vec<(usize, u8)>>,
    hs: Vec<i32>,
    explicit_h: Vec<Vec<usize>>,
    arom: Vec<bool>,
    arom_bonds: BTreeSet<(usize, usize)>,
    ring_bonds: BTreeSet<(usize, usize)>,
    rings: Vec<Vec<usize>>,
    class: Vec<usize>,
}

fn key(a: usize, b: usize) -> (usize, usize) {
    (a.min(b), a.max(b))
}

impl<'a> Mol<'a> {
    fn new(doc: &'a Doc, subset: &[usize]) -> Self {
        let n = doc.atoms.len();
        let mut member = vec![false; n];
        for &i in subset {
            if i < n {
                member[i] = true
            }
        }
        let is_h = |i: usize| doc.atoms[i].e == "H";
        let mut adj = vec![vec![]; n];
        let mut explicit_h = vec![vec![]; n];
        for b in &doc.bonds {
            if b.0 >= n || b.1 >= n || !member[b.0] || !member[b.1] || b.0 == b.1 {
                continue;
            }
            let order = crate::model::int_order(b.2).min(3);
            match (is_h(b.0), is_h(b.1)) {
                (false, false) => {
                    adj[b.0].push((b.1, order));
                    adj[b.1].push((b.0, order));
                }
                (true, false) => explicit_h[b.1].push(b.0),
                (false, true) => explicit_h[b.0].push(b.1),
                _ => {}
            }
        }
        let valences = doc.valences();
        let hs = (0..n)
            .map(|i| {
                if is_h(i) {
                    0
                } else {
                    doc.hydrogens(i, valences[i]).max(0) + explicit_h[i].len() as i32
                }
            })
            .collect();
        let ids = (0..n).filter(|&i| member[i] && !is_h(i)).collect();
        let mut m = Mol {
            doc,
            ids,
            adj,
            hs,
            explicit_h,
            arom: vec![false; n],
            arom_bonds: BTreeSet::new(),
            ring_bonds: BTreeSet::new(),
            rings: vec![],
            class: vec![usize::MAX; n],
        };
        m.find_rings();
        m.aromaticity();
        m.classes();
        m
    }
    fn e(&self, i: usize) -> &str {
        &self.doc.atoms[i].e
    }
    fn nbrs(&self, i: usize) -> impl Iterator<Item = usize> + '_ {
        self.adj[i].iter().map(|x| x.0)
    }
    fn order(&self, a: usize, b: usize) -> u8 {
        self.adj[a].iter().find(|x| x.0 == b).map_or(0, |x| x.1)
    }
    fn multiple(&self, i: usize, k: u8) -> impl Iterator<Item = usize> + '_ {
        self.adj[i].iter().filter(move |x| x.1 == k).map(|x| x.0)
    }
    fn carbonyl(&self, i: usize) -> bool {
        self.e(i) == "C" && self.multiple(i, 2).any(|j| self.e(j) == "O")
    }
    fn hetero(&self, i: usize) -> bool {
        !matches!(self.e(i), "C" | "H")
    }
    fn sp3_carbon(&self, i: usize) -> bool {
        self.e(i) == "C" && !self.arom[i] && self.adj[i].iter().all(|x| x.1 == 1)
    }
    /// Smallest ring through each bond, found by breadth-first search.
    fn find_rings(&mut self) {
        let mut seen = BTreeSet::new();
        for &a in &self.ids {
            for &(b, _) in &self.adj[a] {
                if b < a {
                    continue;
                }
                // Rings larger than 8 are ignored, so the search stops at depth 7;
                // a local map keeps this linear in the size of the drawing.
                let mut prev = std::collections::HashMap::from([(a, (a, 0usize))]);
                let mut queue = std::collections::VecDeque::from([a]);
                while let Some(x) = queue.pop_front() {
                    if x == b {
                        break;
                    }
                    let depth = prev[&x].1;
                    if depth >= 7 {
                        continue;
                    }
                    for &(y, _) in &self.adj[x] {
                        if !(prev.contains_key(&y) || x == a && y == b) {
                            prev.insert(y, (x, depth + 1));
                            queue.push_back(y)
                        }
                    }
                }
                if !prev.contains_key(&b) {
                    continue;
                }
                let mut ring = vec![b];
                let mut x = b;
                while x != a {
                    x = prev[&x].0;
                    ring.push(x)
                }
                if ring.len() > 8 {
                    continue;
                }
                let mut sorted = ring.clone();
                sorted.sort_unstable();
                if seen.insert(sorted) {
                    for k in 0..ring.len() {
                        self.ring_bonds
                            .insert(key(ring[k], ring[(k + 1) % ring.len()]));
                    }
                    self.rings.push(ring)
                }
            }
        }
        self.rings.sort_by_key(Vec::len);
    }
    fn in_ring(&self, i: usize) -> bool {
        self.rings.iter().any(|r| r.contains(&i))
    }
    fn aromaticity(&mut self) {
        let mut flagged = vec![];
        for ring in &self.rings {
            if !(5..=7).contains(&ring.len()) {
                continue;
            }
            let mut electrons = 0;
            let mut ok = true;
            for &x in ring {
                let atom = &self.doc.atoms[x];
                let double = self
                    .multiple(x, 2)
                    .any(|y| matches!(self.e(y), "C" | "N") && self.in_ring(y));
                let other_double = self.multiple(x, 2).next().is_some() && !double;
                let triple = self.multiple(x, 3).next().is_some();
                let pi = match atom.e.as_str() {
                    _ if triple || other_double => None,
                    "C" if double => Some(1),
                    "C" if atom.q == -1 => Some(2),
                    "C" if atom.q == 1 => Some(0),
                    "N" if double => Some(1),
                    "N" if self.adj[x].len() as i32 + self.hs[x] == 3 => Some(2),
                    "O" | "S" if self.adj[x].len() == 2 && atom.q == 0 => Some(2),
                    _ => None,
                };
                match pi {
                    Some(p) => electrons += p,
                    None => {
                        ok = false;
                        break;
                    }
                }
            }
            if ok && electrons % 4 == 2 {
                flagged.push(ring.clone())
            }
        }
        for ring in flagged {
            for k in 0..ring.len() {
                self.arom[ring[k]] = true;
                self.arom_bonds
                    .insert(key(ring[k], ring[(k + 1) % ring.len()]));
            }
        }
    }
    fn bond_code(&self, a: usize, b: usize, order: u8) -> u8 {
        if self.arom_bonds.contains(&key(a, b)) {
            4
        } else {
            order
        }
    }
    /// Topological symmetry classes by iterative neighbourhood refinement.
    fn classes(&mut self) {
        let mut labels: BTreeMap<usize, usize> = BTreeMap::new();
        let init: Vec<_> = self
            .ids
            .iter()
            .map(|&i| {
                let a = &self.doc.atoms[i];
                (
                    a.e.clone(),
                    a.q,
                    self.hs[i],
                    self.adj[i].len(),
                    self.arom[i],
                    a.isotope,
                )
            })
            .collect();
        let mut sorted = init.clone();
        sorted.sort();
        sorted.dedup();
        for (k, &i) in self.ids.iter().enumerate() {
            labels.insert(i, sorted.binary_search(&init[k]).unwrap());
        }
        let mut count = sorted.len();
        loop {
            let sig: Vec<_> = self
                .ids
                .iter()
                .map(|&i| {
                    let mut n: Vec<_> = self.adj[i]
                        .iter()
                        .map(|&(j, o)| (self.bond_code(i, j, o), labels[&j]))
                        .collect();
                    n.sort_unstable();
                    (labels[&i], n)
                })
                .collect();
            let mut s = sig.clone();
            s.sort();
            s.dedup();
            for (k, &i) in self.ids.iter().enumerate() {
                labels.insert(i, s.binary_search(&sig[k]).unwrap());
            }
            if s.len() == count {
                break;
            }
            count = s.len();
        }
        for (i, c) in labels {
            self.class[i] = c
        }
    }
    /// Classify the substituent reached from `a` through neighbour `b`.
    fn group(&self, a: usize, b: usize) -> G {
        let others: Vec<usize> = self.nbrs(b).filter(|&x| x != a).collect();
        match self.e(b) {
            "C" => {
                if self.arom[b] {
                    if self.arom[a] && self.ring_bonds.contains(&key(a, b)) {
                        Fused
                    } else {
                        Aryl
                    }
                } else if self.multiple(b, 3).any(|x| self.e(x) == "N") {
                    Cn
                } else if self.multiple(b, 3).next().is_some() {
                    Alkynyl
                } else if self.carbonyl(b) {
                    let rest: Vec<usize> = others
                        .iter()
                        .copied()
                        .filter(|&x| !(self.e(x) == "O" && self.order(b, x) == 2))
                        .collect();
                    if let Some(&o) = rest.iter().find(|&&x| self.e(x) == "O") {
                        if self.hs[o] > 0 || self.doc.atoms[o].q < 0 {
                            Cooh
                        } else {
                            Coor
                        }
                    } else if rest.iter().any(|&x| self.e(x) == "N") {
                        Conr
                    } else if rest.iter().any(|&x| matches!(self.e(x), "Cl" | "Br" | "F")) {
                        Coor
                    } else if rest.is_empty() && self.hs[b] > 0 {
                        Cho
                    } else {
                        Cor
                    }
                } else if self.multiple(b, 2).next().is_some() {
                    Vinyl
                } else if self.adj[b].len() == 1 {
                    Methyl
                } else {
                    Alkyl
                }
            }
            "O" => match others.first() {
                None => Oh,
                Some(&o) if self.carbonyl(o) => Ocor,
                Some(&o) if self.arom[o] || self.multiple(o, 2).next().is_some() => Oar,
                Some(_) => Or,
            },
            "N" => {
                let oxygens = others.iter().filter(|&&x| self.e(x) == "O").count();
                if self.multiple(b, 2).any(|x| self.e(x) == "O")
                    || (self.doc.atoms[b].q == 1 && oxygens >= 2)
                {
                    No2
                } else if others.iter().any(|&x| self.carbonyl(x)) {
                    Nhcor
                } else if self.arom[b] || self.multiple(b, 2).next().is_some() {
                    Nr2
                } else {
                    match others.len() {
                        0 => Nh2,
                        1 => Nhr,
                        _ => Nr2,
                    }
                }
            }
            "F" => F,
            "Cl" => Cl,
            "Br" => Br,
            "I" => I,
            "S" => {
                if self.multiple(b, 2).any(|x| self.e(x) == "O") {
                    So2
                } else if others.is_empty() {
                    Sh
                } else {
                    Sr
                }
            }
            _ => Other,
        }
    }
    /// Ring used for aromatic increments: the smallest aromatic six-membered ring, else any aromatic ring.
    fn aromatic_ring(&self, i: usize) -> Option<&Vec<usize>> {
        let aromatic = |r: &&Vec<usize>| r.contains(&i) && r.iter().all(|&x| self.arom[x]);
        self.rings
            .iter()
            .filter(aromatic)
            .find(|r| r.len() == 6)
            .or_else(|| self.rings.iter().find(aromatic))
    }
    fn smallest_ring(&self, i: usize) -> Option<usize> {
        self.rings.iter().find(|r| r.contains(&i)).map(Vec::len)
    }
    /// Aromatic shift of ring atom `t`: ring/heteroatom base plus substituent increments.
    fn ring_terms(&self, t: usize, ring: &[usize], carbon: bool) -> f64 {
        let n = ring.len();
        let pos = |x: usize| ring.iter().position(|&y| y == x).unwrap();
        let dist = |a: usize, b: usize| {
            let d = pos(a).abs_diff(pos(b));
            d.min(n - d)
        };
        let mut s = 0.;
        // Heteroatoms inside the ring.
        let donor = ring.iter().copied().find(|&x| {
            matches!(self.e(x), "O" | "S")
                || (self.e(x) == "N" && self.multiple(x, 2).next().is_none())
        });
        if n == 6 {
            s += if carbon { 128.5 } else { 7.27 };
            for &x in ring.iter().filter(|&&x| self.e(x) == "N") {
                let d = dist(t, x);
                s += if carbon {
                    [0., 21.4, -4.7, 7.5][d]
                } else {
                    [0., 1.33, -0.02, 0.37][d]
                };
            }
        } else if n == 5 {
            let base = match donor.map(|x| self.e(x)) {
                Some("O") => [142.8, 109.7, 7.42, 6.38],
                Some("S") => [125.6, 127.3, 7.31, 7.10],
                Some(_) => [118.2, 108.0, 6.68, 6.22],
                None => [128.5, 128.5, 7.27, 7.27],
            };
            let d = donor.map_or(1, |x| dist(t, x));
            s += match (carbon, d) {
                (true, 1) => base[0],
                (true, _) => base[1],
                (false, 1) => base[2],
                (false, _) => base[3],
            };
            for &x in ring
                .iter()
                .filter(|&&x| self.e(x) == "N" && Some(x) != donor)
            {
                let d = dist(t, x);
                s += if carbon {
                    [0., 16.0, 4.0][d]
                } else {
                    [0., 0.95, 0.4][d]
                };
            }
        } else {
            s += if carbon { 128.5 } else { 7.27 };
        }
        for &r in ring {
            for b in self.nbrs(r) {
                if ring.contains(&b) {
                    continue;
                }
                let g = self.group(r, b);
                let d = dist(t, r);
                if n == 5 && (g == Fused || d > 2) {
                    continue;
                }
                s += if carbon {
                    c_ring(g)[d]
                } else if d > 0 {
                    h_ring(g)[d - 1]
                } else {
                    0.
                };
            }
        }
        s
    }
    fn conjugated(&self, i: usize) -> bool {
        self.arom[i] || (self.e(i) == "C" && self.adj[i].iter().any(|x| x.1 >= 2))
    }
    // ---- 1H ----
    fn proton(&self, i: usize) -> Option<f64> {
        let e = self.e(i);
        match e {
            "O" => {
                let nb: Vec<usize> = self.nbrs(i).collect();
                Some(match nb.first() {
                    None => 1.6,
                    Some(&c) if self.carbonyl(c) => 11.5,
                    Some(&c) if self.conjugated(c) => 5.5,
                    Some(_) => 2.0,
                })
            }
            "N" => Some(if self.nbrs(i).any(|c| self.carbonyl(c)) {
                6.0
            } else if self.arom[i] {
                8.0
            } else if self.nbrs(i).any(|c| self.arom[c]) {
                3.6
            } else {
                1.2
            }),
            "S" => Some(if self.nbrs(i).any(|c| self.arom[c]) {
                3.4
            } else {
                1.4
            }),
            "C" => Some(self.proton_carbon(i)),
            _ => None,
        }
    }
    fn proton_carbon(&self, i: usize) -> f64 {
        if self.arom[i] {
            return self
                .aromatic_ring(i)
                .map_or(7.27, |r| self.ring_terms(i, r, false));
        }
        if self.carbonyl(i) {
            // Aldehyde, formate or formamide hydrogen.
            return if self.adj[i]
                .iter()
                .any(|&(x, o)| o == 1 && matches!(self.e(x), "O" | "N"))
            {
                8.05
            } else if self.nbrs(i).any(|x| self.conjugated(x)) {
                9.95
            } else {
                9.75
            };
        }
        if self.multiple(i, 3).next().is_some() {
            return 1.9
                + self
                    .nbrs(i)
                    .filter(|&x| self.order(i, x) == 1)
                    .map(|x| if self.conjugated(x) { 1.1 } else { 0. })
                    .sum::<f64>();
        }
        if let Some(p) = self.multiple(i, 2).find(|&x| self.e(x) == "C") {
            return self.alkene_proton(i, p);
        }
        if self.multiple(i, 2).next().is_some() {
            return 7.8; // imine C–H
        }
        let base = [0., 1.5, 1.25, 0.86, 0.23][self.hs[i].clamp(0, 4) as usize];
        let mut s = base;
        for b in self.nbrs(i) {
            let g = self.group(i, b);
            // N-alkyl on an aromatic ring nitrogen (N-methylpyrrole, imidazoles) sits near 3.6.
            s += if self.e(b) == "N" && self.arom[b] {
                2.75
            } else {
                h_alpha(g)
            };
            if self.sp3_carbon(b) {
                for c in self.nbrs(b).filter(|&c| c != i) {
                    s += h_beta(self.group(b, c));
                }
            }
        }
        if self.smallest_ring(i) == Some(3) {
            s -= 1.0
        }
        s.clamp(0., 7.5)
    }
    fn alkene_proton(&self, c: usize, p: usize) -> f64 {
        let pc = self.doc.atoms[c].p;
        let line = self.doc.atoms[p].p - pc;
        let side = |x: usize| {
            let v = self.doc.atoms[x].p - pc;
            let s = line.x * v.y - line.y * v.x;
            if s.abs() < 1. {
                0
            } else if s > 0. {
                1
            } else {
                -1
            }
        };
        let gems: Vec<usize> = self.nbrs(c).filter(|&x| x != p).collect();
        let mut s = 5.25;
        let tune = |m: &Self, from: usize, b: usize| {
            let g = m.group(from, b);
            if alkyl(g) && m.nbrs(b).any(|x| x != from && m.hetero(x)) {
                [0.64, -0.01, -0.02]
            } else {
                h_alkene(g)
            }
        };
        for &x in &gems {
            s += tune(self, c, x)[0];
        }
        let h_side = match gems.as_slice() {
            [x] => -side(*x),
            _ => 0,
        };
        for x in self.nbrs(p).filter(|&x| x != c) {
            let [_, cis, trans] = tune(self, p, x);
            let sx = side(x);
            s += if h_side == 0 || sx == 0 {
                (cis + trans) / 2.
            } else if sx == h_side {
                cis
            } else {
                trans
            };
        }
        s
    }
    // ---- 13C ----
    fn carbon(&self, i: usize) -> f64 {
        if self.arom[i] {
            return self
                .aromatic_ring(i)
                .map_or(128.5, |r| self.ring_terms(i, r, true));
        }
        let doubles: Vec<usize> = self.multiple(i, 2).collect();
        if let Some(&o) = doubles.iter().find(|&&x| self.e(x) == "O") {
            return self.carbonyl_carbon(i, o);
        }
        if doubles.len() >= 2 {
            return 210.; // allene centre
        }
        if doubles.iter().any(|&x| self.e(x) == "S") {
            return 200.;
        }
        if doubles.iter().any(|&x| self.e(x) == "N") {
            return 160.;
        }
        if self.multiple(i, 3).any(|x| self.e(x) == "N") {
            return 118.;
        }
        if let Some(p) = self.multiple(i, 3).next() {
            return self.alkyne_carbon(i, p);
        }
        if let Some(&p) = doubles.first() {
            if self.multiple(p, 2).count() >= 2 {
                return 75.; // allene terminus
            }
            return self.alkene_carbon(i, p);
        }
        self.sp3_shift(i)
    }
    fn carbonyl_carbon(&self, i: usize, o: usize) -> f64 {
        let rest: Vec<usize> = self.nbrs(i).filter(|&x| x != o).collect();
        let count = |e: &str| rest.iter().filter(|&&x| self.e(x) == e).count();
        let (os, ns) = (count("O"), count("N"));
        let halo = rest
            .iter()
            .any(|&x| matches!(self.e(x), "F" | "Cl" | "Br" | "I"));
        let carbons: Vec<usize> = rest.iter().copied().filter(|&x| self.e(x) == "C").collect();
        let conj = carbons.iter().filter(|&&x| self.conjugated(x)).count();
        if os + ns >= 2 {
            return match (os, ns) {
                (0, _) => 158.,
                (_, 0) => 155.,
                _ => 156.,
            };
        }
        if os == 1 {
            let oxygen = rest.iter().copied().find(|&x| self.e(x) == "O").unwrap();
            let acid = self.hs[oxygen] > 0 || self.doc.atoms[oxygen].q < 0;
            return match (acid, carbons.is_empty(), conj > 0) {
                (true, true, _) => 166.,
                (true, false, false) => 178.,
                (true, false, true) => 172.,
                (false, true, _) => 161.,
                (false, false, false) => 171.,
                (false, false, true) => 166.5,
            };
        }
        if ns == 1 {
            return if carbons.is_empty() {
                163.
            } else if conj > 0 {
                168.
            } else {
                172.
            };
        }
        if halo {
            return if conj > 0 { 168. } else { 170. };
        }
        match carbons.len() {
            0 => 195.,
            1 => {
                if conj > 0 {
                    192.
                } else {
                    201.
                }
            }
            _ => {
                let ring = match self.smallest_ring(i) {
                    Some(5) => 12.,
                    Some(6) => 4.,
                    _ => 0.,
                };
                207. + ring - [0., 8., 11.][conj.min(2)]
            }
        }
    }
    fn alkyne_carbon(&self, i: usize, p: usize) -> f64 {
        let mut s = 71.9;
        for (atom, near) in [(i, true), (p, false)] {
            let other = if near { p } else { i };
            for b in self.nbrs(atom).filter(|&x| x != other) {
                let g = self.group(atom, b);
                if alkyl(g) {
                    s += if near { 6.9 } else { -5.7 };
                    s += self
                        .nbrs(b)
                        .filter(|&c| c != atom && self.e(c) == "C")
                        .count() as f64
                        * if near { 4.8 } else { 2.3 };
                } else if matches!(g, Aryl | Vinyl) {
                    s += if near { 11.8 } else { 5.3 };
                }
            }
        }
        s
    }
    fn alkene_carbon(&self, i: usize, p: usize) -> f64 {
        let mut s = 123.3;
        for (atom, near) in [(i, true), (p, false)] {
            let other = if near { p } else { i };
            for b in self.nbrs(atom).filter(|&x| x != other) {
                let g = self.group(atom, b);
                s += c_alkene(g)[usize::from(!near)];
                if alkyl(g) {
                    for c in self.nbrs(b).filter(|&c| c != atom && self.e(c) == "C") {
                        s += if near { 7.2 } else { -1.8 };
                        if self.sp3_carbon(c) {
                            s += self.nbrs(c).filter(|&d| d != b && self.e(d) == "C").count()
                                as f64
                                * if near { -1.5 } else { 1.5 };
                        }
                    }
                }
            }
        }
        s
    }
    fn sp3_shift(&self, t: usize) -> f64 {
        let mut s = -2.3;
        let degree = |x: usize| self.adj[x].len();
        for b in self.nbrs(t) {
            let g = self.group(t, b);
            if alkyl(g) {
                s += 9.1;
                s += match (degree(t), degree(b)) {
                    (1, 3) => -1.1,
                    (1, 4) => -3.4,
                    (2, 3) => -2.5,
                    (2, 4) => -7.2,
                    (3, 2) => -3.7,
                    (3, 3) => -9.5,
                    (3, 4) => -15.0,
                    (4, 1) => -1.5,
                    (4, 2) => -8.4,
                    (4, 3) => -15.0,
                    (4, 4) => -25.0,
                    _ => 0.,
                };
                for c in self.nbrs(b).filter(|&c| c != t) {
                    let g2 = self.group(b, c);
                    s += c_sp3(g2)[1];
                    if alkyl(g2) {
                        for d in self.nbrs(c).filter(|&d| d != b && d != t) {
                            s += c_sp3(self.group(c, d))[2];
                        }
                    }
                }
            } else {
                s += c_sp3(g)[0];
            }
        }
        s + match self.smallest_ring(t) {
            Some(3) => -37.,
            Some(4) => -7.,
            Some(5) => -4.,
            Some(6) => -2.5,
            _ => 0.,
        }
    }
    // ---- multiplicity ----
    fn exchangeable(&self, i: usize) -> bool {
        matches!(self.e(i), "O" | "N" | "S")
    }
    fn multiplicity(&self, i: usize) -> String {
        if self.exchangeable(i) {
            return "br s".into();
        }
        let mut partners: BTreeMap<usize, i32> = BTreeMap::new();
        for j in self.nbrs(i) {
            if self.hs[j] > 0 && !self.exchangeable(j) && self.class[j] != self.class[i] {
                *partners.entry(self.class[j]).or_default() += self.hs[j];
            }
        }
        let mut counts: Vec<i32> = partners.into_values().collect();
        counts.sort_unstable_by(|a, b| b.cmp(a));
        let aliphatic =
            self.sp3_carbon(i) && self.nbrs(i).all(|j| self.hs[j] == 0 || self.sp3_carbon(j));
        let name = |n: i32| match n {
            0 => "s",
            1 => "d",
            2 => "t",
            3 => "q",
            4 => "quint",
            5 => "sext",
            6 => "sept",
            _ => "m",
        };
        match counts.as_slice() {
            [] => "s".into(),
            [n] => name(*n).into(),
            _ if aliphatic => name(counts.iter().sum()).into(),
            _ if counts.len() <= 3 && counts.iter().all(|&n| n <= 3) => {
                counts.iter().map(|&n| name(n)).collect()
            }
            _ => "m".into(),
        }
    }
    fn spectrum(&self) -> Spectrum {
        let mut by_class: BTreeMap<usize, Vec<usize>> = BTreeMap::new();
        for &i in &self.ids {
            by_class.entry(self.class[i]).or_default().push(i)
        }
        let mut out = Spectrum::default();
        for atoms in by_class.values() {
            let rep = atoms[0];
            let with_h = |atoms: &[usize]| {
                let mut v = atoms.to_vec();
                for &a in atoms {
                    v.extend(&self.explicit_h[a])
                }
                v.sort_unstable();
                v
            };
            if self.e(rep) == "C" {
                let shift = atoms.iter().map(|&a| self.carbon(a)).sum::<f64>() / atoms.len() as f64;
                out.carbon.push(Peak {
                    shift,
                    count: atoms.len(),
                    multiplicity: match self.hs[rep] {
                        0 => "C".into(),
                        1 => "CH".into(),
                        h => format!("CH{h}"),
                    },
                    atoms: atoms.clone(),
                })
            }
            if self.hs[rep] > 0 {
                let shifts: Vec<f64> = atoms.iter().filter_map(|&a| self.proton(a)).collect();
                if shifts.is_empty() {
                    continue;
                }
                out.proton.push(Peak {
                    shift: shifts.iter().sum::<f64>() / shifts.len() as f64,
                    count: atoms.iter().map(|&a| self.hs[a] as usize).sum(),
                    multiplicity: self.multiplicity(rep),
                    atoms: with_h(atoms),
                })
            }
        }
        for v in [&mut out.proton, &mut out.carbon] {
            v.sort_by(|a, b| b.shift.total_cmp(&a.shift))
        }
        out
    }
}

/// Largest molecule the window predicts; equivalence refinement grows
/// quadratically with chain length.
const MAX_ATOMS: usize = 1000;

/// Predict spectra for the given atoms of a drawing (normally one connected molecule).
pub fn predict(doc: &Doc, ids: &[usize]) -> Spectrum {
    // Query atoms and bonds have no definite structure to predict.
    let query = ids.iter().any(|&i| doc.atoms.get(i).is_some_and(|a| a.query.is_some()))
        || doc
            .bonds
            .iter()
            .any(|b| crate::query::is_query_bond(b.2) && ids.contains(&b.0));
    if query {
        return Spectrum::default();
    }
    Mol::new(&crate::aromatic::whole_orders(doc), ids).spectrum()
}

/// Predict spectra for every atom in the drawing.
#[cfg(test)]
pub fn predict_all(doc: &Doc) -> Spectrum {
    predict(doc, &(0..doc.atoms.len()).collect::<Vec<_>>())
}

/// Journal-style peak list, e.g. "1H NMR (predicted): δ 3.70 (q, 2H), 1.16 (t, 3H)".
pub fn report(peaks: &[Peak], carbon: bool) -> String {
    let body: Vec<String> = peaks
        .iter()
        .map(|p| {
            if carbon {
                format!("{:.1}", p.shift)
            } else {
                format!("{:.2} ({}, {}H)", p.shift, p.multiplicity, p.count)
            }
        })
        .collect();
    format!(
        "{} NMR (predicted): δ {}",
        if carbon { "13C" } else { "1H" },
        body.join(", ")
    )
}

/// Spectrometer frequency of the nucleus for the ChemNMR preference (the
/// proton frequency; ¹³C runs at a quarter of it).
pub fn frequency(proton_mhz: u32, carbon: bool) -> u32 {
    if carbon {
        (proton_mhz as f32 / 3.976).round() as u32
    } else {
        proton_mhz
    }
}
/// `report` with the ChemNMR preferences (frequency and solvent), e.g.
/// "1H NMR (300 MHz, CDCl3, predicted): δ 3.70 (q, 2H)".
pub fn report_with_prefs(peaks: &[Peak], carbon: bool) -> String {
    let (mhz, solvent) = crate::prefs::lookup(|p| (p.nmr_mhz, p.nmr_solvent.clone()));
    let head = format!(
        "{} NMR ({} MHz, {solvent}, predicted)",
        if carbon { "13C" } else { "1H" },
        frequency(mhz, carbon)
    );
    report(peaks, carbon).replacen(&format!("{} NMR (predicted)", if carbon { "13C" } else { "1H" }), &head, 1)
}

impl Editor {
    fn nmr_target(&self) -> Vec<usize> {
        let groups = self.doc.groups();
        if let Some(&a) = self.selection.atoms.first() {
            if let Some(g) = groups.iter().find(|g| g.contains(&a)) {
                return g.clone();
            }
        }
        groups.into_iter().max_by_key(Vec::len).unwrap_or_default()
    }
    pub fn nmr_ui(&mut self, ctx: &Context) {
        if !self.nmr.open {
            return;
        }
        let mut ids = self.nmr_target();
        let too_large = ids.len() > MAX_ATOMS;
        if too_large {
            ids.clear()
        }
        let spectrum = self.nmr.spectrum(&self.doc, &ids);
        let mut open = true;
        let mut pick: Option<Vec<usize>> = None;
        let mut hover = None;
        Window::new("NMR prediction")
            .open(&mut open)
            .default_width(460.)
            .resizable(true)
            .show(ctx, |ui| {
                ui.horizontal(|ui| {
                    ui.selectable_value(&mut self.nmr.carbon, false, "¹H");
                    ui.selectable_value(&mut self.nmr.carbon, true, "¹³C");
                    if !ids.is_empty() {
                        ui.separator();
                        ui.strong(self.doc.subset(&ids).analyze().formula());
                    }
                    // Preferences ▸ ChemNMR (R4-3).
                    let (mhz, solvent) = crate::prefs::lookup(|p| (p.nmr_mhz, p.nmr_solvent.clone()));
                    ui.separator();
                    ui.label(format!("{} MHz · {solvent}", frequency(mhz, self.nmr.carbon)))
                        .on_hover_text("Change in Preferences ▸ ChemNMR");
                    let peaks = if self.nmr.carbon {
                        &spectrum.carbon
                    } else {
                        &spectrum.proton
                    };
                    if ui
                        .add_enabled(!peaks.is_empty(), Button::new("Copy peak list"))
                        .clicked()
                    {
                        ctx.copy_text(report_with_prefs(peaks, self.nmr.carbon));
                        self.status = "Copied predicted peak list".into()
                    }
                });
                let carbon = self.nmr.carbon;
                let peaks = if carbon {
                    &spectrum.carbon
                } else {
                    &spectrum.proton
                };
                if peaks.is_empty() {
                    ui.label(if too_large {
                        "Molecule too large for NMR prediction (1000 atom limit)."
                    } else if ids.is_empty() {
                        "Draw a molecule to predict its spectrum."
                    } else {
                        "No signals for this nucleus."
                    });
                    return;
                }
                if let Some(k) = plot(ui, peaks, carbon, self.nmr.hover) {
                    hover = Some(k);
                    if ui.input(|i| i.pointer.primary_clicked()) {
                        pick = Some(peaks[k].atoms.clone())
                    }
                }
                ui.separator();
                ScrollArea::vertical().max_height(220.).show(ui, |ui| {
                    Grid::new("nmr_peaks").striped(true).show(ui, |ui| {
                        ui.strong("δ (ppm)");
                        ui.strong(if carbon { "nC" } else { "Int." });
                        ui.strong(if carbon { "Type" } else { "Mult." });
                        ui.strong("Atoms");
                        ui.end_row();
                        for (k, p) in peaks.iter().enumerate() {
                            let r = ui.selectable_label(
                                self.nmr.hover == Some(k),
                                format!("{:.prec$}", p.shift, prec = if carbon { 1 } else { 2 }),
                            );
                            if r.hovered() {
                                hover = Some(k)
                            }
                            if r.clicked() {
                                pick = Some(p.atoms.clone())
                            }
                            ui.label(if carbon {
                                p.count.to_string()
                            } else {
                                format!("{}H", p.count)
                            });
                            ui.label(&p.multiplicity);
                            let heavy: Vec<String> = p
                                .atoms
                                .iter()
                                .filter(|&&a| self.doc.atoms[a].e != "H")
                                .map(|a| (a + 1).to_string())
                                .collect();
                            ui.label(heavy.join(", "));
                            ui.end_row();
                        }
                    });
                });
                ui.small(
                    "Additive-increment estimate. Typical error about ±0.3 ppm for ¹H and ±5 ppm \
                     for ¹³C; OH and NH shifts depend on solvent and concentration. Atom numbers \
                     match the temporary indices in Analyze.",
                );
            });
        if hover != self.nmr.hover {
            self.nmr.hover = hover;
            if let Some(k) = hover {
                let peaks = if self.nmr.carbon {
                    &spectrum.carbon
                } else {
                    &spectrum.proton
                };
                if let Some(p) = peaks.get(k) {
                    self.selection = Default::default();
                    self.selection.atoms = p.atoms.clone();
                }
            }
        }
        if let Some(atoms) = pick {
            self.selection = Default::default();
            self.selection.atoms = atoms;
            self.status = "Selected atoms for NMR signal".into()
        }
        self.nmr.open = open;
    }
}

/// Draws a stick spectrum with the ppm axis decreasing to the right; returns the hovered peak.
fn plot(ui: &mut Ui, peaks: &[Peak], carbon: bool, active: Option<usize>) -> Option<usize> {
    let width = ui.available_width().max(300.);
    let (rect, response) = ui.allocate_exact_size(vec2(width, 180.), Sense::hover());
    let painter = ui.painter_at(rect);
    let visuals = ui.visuals();
    painter.rect_filled(rect, 4., visuals.extreme_bg_color);
    let max = peaks.iter().map(|p| p.shift).fold(f64::MIN, f64::max);
    let min = peaks.iter().map(|p| p.shift).fold(f64::MAX, f64::min);
    let (lo, hi, step) = if carbon {
        (min.min(0.).floor(), max.max(220.).ceil(), 20.)
    } else {
        (min.min(0.).floor(), max.max(12.).ceil(), 1.)
    };
    let plot = Rect::from_min_max(rect.min + vec2(10., 18.), rect.max - vec2(10., 24.));
    let x_of = |s: f64| plot.left() + ((hi - s) / (hi - lo)) as f32 * plot.width();
    let axis = visuals.text_color();
    painter.line_segment(
        [plot.left_bottom(), plot.right_bottom()],
        Stroke::new(1., axis),
    );
    let mut tick = (lo / step).ceil() * step;
    while tick <= hi + 1e-9 {
        let x = x_of(tick);
        painter.line_segment(
            [pos2(x, plot.bottom()), pos2(x, plot.bottom() + 4.)],
            Stroke::new(1., axis),
        );
        painter.text(
            pos2(x, plot.bottom() + 5.),
            Align2::CENTER_TOP,
            format!("{tick:.0}"),
            FontId::proportional(10.),
            axis,
        );
        tick += step;
    }
    painter.text(
        plot.right_top() - vec2(0., 14.),
        Align2::RIGHT_TOP,
        "ppm",
        FontId::proportional(10.),
        axis,
    );
    let top = peaks.iter().map(|p| p.count).max().unwrap_or(1).max(1) as f32;
    let mut hovered = None;
    if let Some(m) = response.hover_pos() {
        hovered = peaks
            .iter()
            .enumerate()
            .map(|(k, p)| (k, (x_of(p.shift) - m.x).abs()))
            .filter(|(_, d)| *d < 6.)
            .min_by(|a, b| a.1.total_cmp(&b.1))
            .map(|(k, _)| k);
    }
    for (k, p) in peaks.iter().enumerate() {
        let x = x_of(p.shift);
        let h = plot.height() * (0.25 + 0.75 * p.count as f32 / top);
        let lit = hovered == Some(k) || active == Some(k);
        let color = if lit { BLUE } else { axis };
        painter.line_segment(
            [pos2(x, plot.bottom()), pos2(x, plot.bottom() - h)],
            Stroke::new(if lit { 2.5 } else { 1.5 }, color),
        );
        if lit {
            painter.text(
                pos2(x, plot.bottom() - h - 2.),
                Align2::CENTER_BOTTOM,
                format!(
                    "{:.prec$} {}",
                    p.shift,
                    p.multiplicity,
                    prec = if carbon { 1 } else { 2 }
                ),
                FontId::proportional(11.),
                BLUE,
            );
        }
    }
    hovered
}
