//! Chemical properties window: Wildman–Crippen logP and molar refractivity
//! (J. Chem. Inf. Comput. Sci. 1999, 39, 868), Ertl topological polar surface
//! area (J. Med. Chem. 2000, 43, 3714) and Lipinski rule-of-five descriptors.
//!
//! The drawing stores Kekulé bond orders, so this module perceives rings and
//! aromaticity itself before assigning atom types.
use crate::{editor::Editor, model::*};
use eframe::egui::*;
mod estimates;
mod henry;
mod pka;

#[derive(Clone, Copy, PartialEq, Eq, Debug)]
enum B {
    S,
    D,
    T,
    A,
}

/// Hydrogen-suppressed molecular graph with perceived rings and aromaticity.
pub struct Mol {
    el: Vec<String>,
    q: Vec<i32>,
    h: Vec<i32>,
    adj: Vec<Vec<(usize, usize)>>,
    ends: Vec<(usize, usize)>,
    order: Vec<u8>,
    in_ring: Vec<bool>,
    rings: Vec<Vec<usize>>,
    cyclomatic: usize,
    arom: Vec<bool>,
    arom_bond: Vec<bool>,
}

impl Mol {
    pub fn new(doc: &Doc) -> Mol {
        let vals = doc.valences();
        let n0 = doc.atoms.len();
        let mut nbrs = vec![vec![]; n0];
        for b in &doc.bonds {
            nbrs[b.0].push(b.1);
            nbrs[b.1].push(b.0);
        }
        let mut h: Vec<i32> = (0..n0).map(|i| doc.hydrogens(i, vals[i]).max(0)).collect();
        // Fold explicit hydrogen atoms bonded to a single heavy atom into H counts.
        let mut keep = vec![true; n0];
        for (i, a) in doc.atoms.iter().enumerate() {
            if a.e == "H" && a.q == 0 && nbrs[i].len() == 1 && doc.atoms[nbrs[i][0]].e != "H" {
                keep[i] = false;
                h[nbrs[i][0]] += 1 + h[i];
            }
        }
        let mut index = vec![usize::MAX; n0];
        let mut m = Mol {
            el: vec![],
            q: vec![],
            h: vec![],
            adj: vec![],
            ends: vec![],
            order: vec![],
            in_ring: vec![],
            rings: vec![],
            cyclomatic: 0,
            arom: vec![],
            arom_bond: vec![],
        };
        for i in (0..n0).filter(|&i| keep[i]) {
            index[i] = m.el.len();
            m.el.push(doc.atoms[i].e.clone());
            m.q.push(doc.atoms[i].q);
            m.h.push(h[i]);
            m.adj.push(vec![]);
        }
        for b in &doc.bonds {
            let (i, j) = (index[b.0], index[b.1]);
            if i == usize::MAX || j == usize::MAX {
                continue;
            }
            let k = m.ends.len();
            m.ends.push((i, j));
            m.order.push(crate::model::int_order(b.2).min(3));
            m.adj[i].push((j, k));
            m.adj[j].push((i, k));
        }
        m.perceive_rings();
        m.perceive_aromaticity();
        m
    }
    fn n(&self) -> usize {
        self.el.len()
    }
    fn deg(&self, i: usize) -> usize {
        self.adj[i].len()
    }
    fn x(&self, i: usize) -> i32 {
        self.deg(i) as i32 + self.h[i]
    }
    fn bt(&self, k: usize) -> B {
        if self.arom_bond[k] {
            B::A
        } else {
            match self.order[k] {
                2 => B::D,
                3 => B::T,
                _ => B::S,
            }
        }
    }
    fn nb(&self, i: usize) -> Vec<(usize, B)> {
        self.adj[i].iter().map(|&(j, k)| (j, self.bt(k))).collect()
    }
    fn e(&self, i: usize) -> &str {
        &self.el[i]
    }
    /// Smallest set of smallest rings: shortest cycle through every ring bond,
    /// then a GF(2) independent subset of the cyclomatic size.
    fn perceive_rings(&mut self) {
        let (n, nb) = (self.n(), self.ends.len());
        self.in_ring = vec![false; nb];
        let mut cands: Vec<Vec<usize>> = vec![];
        for e in 0..nb {
            let (a, b) = self.ends[e];
            let mut parent = vec![usize::MAX; n];
            let mut seen = vec![false; n];
            seen[a] = true;
            let mut queue = std::collections::VecDeque::from([a]);
            while let Some(x) = queue.pop_front() {
                if x == b {
                    break;
                }
                for &(y, k) in &self.adj[x] {
                    if k != e && !seen[y] {
                        seen[y] = true;
                        parent[y] = k;
                        queue.push_back(y)
                    }
                }
            }
            if !seen[b] {
                continue;
            }
            self.in_ring[e] = true;
            let mut cyc = vec![e];
            let mut x = b;
            while x != a {
                let k = parent[x];
                cyc.push(k);
                x = self.ends[k].0 + self.ends[k].1 - x;
            }
            cyc.sort_unstable();
            if !cands.contains(&cyc) {
                cands.push(cyc)
            }
        }
        let mut seen = vec![false; n];
        let mut comps = 0;
        for s in 0..n {
            if seen[s] {
                continue;
            }
            comps += 1;
            seen[s] = true;
            let mut stack = vec![s];
            while let Some(x) = stack.pop() {
                for &(y, _) in &self.adj[x] {
                    if !seen[y] {
                        seen[y] = true;
                        stack.push(y)
                    }
                }
            }
        }
        self.cyclomatic = (nb + comps).saturating_sub(n);
        cands.sort_by_key(Vec::len);
        let words = nb.div_ceil(64);
        let mut basis: Vec<(usize, Vec<u64>)> = vec![];
        for c in cands {
            if basis.len() >= self.cyclomatic {
                break;
            }
            let mut v = vec![0u64; words];
            for &k in &c {
                v[k / 64] |= 1 << (k % 64)
            }
            for (p, bv) in &basis {
                if v[p / 64] >> (p % 64) & 1 == 1 {
                    for (w, x) in v.iter_mut().zip(bv) {
                        *w ^= x
                    }
                }
            }
            if let Some(w) = v.iter().position(|w| *w != 0) {
                let pivot = w * 64 + v[w].trailing_zeros() as usize;
                basis.push((pivot, v));
                self.rings.push(c);
            }
        }
    }
    fn ring_atoms(&self, bonds: &[usize]) -> Vec<usize> {
        let mut v: Vec<usize> = bonds
            .iter()
            .flat_map(|&k| [self.ends[k].0, self.ends[k].1])
            .collect();
        v.sort_unstable();
        v.dedup();
        v
    }
    /// Pi electrons an atom donates to an aromatic ring, or None if it cannot take part.
    fn pi(&self, i: usize) -> Option<i32> {
        if !self.adj[i].iter().any(|&(_, k)| self.in_ring[k]) {
            return None;
        }
        if self.adj[i].iter().any(|&(_, k)| self.order[k] == 3) {
            return None;
        }
        let doubles: Vec<(usize, usize)> = self.adj[i]
            .iter()
            .copied()
            .filter(|&(_, k)| self.order[k] == 2)
            .collect();
        let (q, conn) = (self.q[i], self.x(i));
        match self.e(i) {
            "C" => match doubles[..] {
                [(j, k)] => {
                    if self.in_ring[k] {
                        Some(1)
                    } else if matches!(self.e(j), "O" | "N" | "S") {
                        Some(0)
                    } else {
                        None
                    }
                }
                [] => match q {
                    -1 => Some(2),
                    1 => Some(0),
                    _ => None,
                },
                _ => None,
            },
            "N" | "P" => match doubles[..] {
                [(_, k)] if self.in_ring[k] && (q == 0 || q == 1) => Some(1),
                [] if q == 0 && conn == 3 || q == -1 && conn == 2 => Some(2),
                _ => None,
            },
            "O" | "S" | "Se" => match doubles[..] {
                [] if q == 0 && conn == 2 => Some(2),
                [(_, k)] if q == 1 && self.in_ring[k] => Some(1),
                _ => None,
            },
            "B" if doubles.is_empty() && q == 0 && conn == 3 => Some(0),
            _ => None,
        }
    }
    fn perceive_aromaticity(&mut self) {
        let pi: Vec<Option<i32>> = (0..self.n()).map(|i| self.pi(i)).collect();
        let huckel = |atoms: &[usize]| {
            let mut sum = 0;
            for &i in atoms {
                match pi[i] {
                    Some(e) => sum += e,
                    None => return false,
                }
            }
            sum % 4 == 2
        };
        let mut arom_bond = vec![false; self.ends.len()];
        let atoms: Vec<Vec<usize>> = self.rings.iter().map(|r| self.ring_atoms(r)).collect();
        for (r, a) in self.rings.iter().zip(&atoms) {
            if huckel(a) {
                for &k in r {
                    arom_bond[k] = true
                }
            }
        }
        // Fused pairs sharing one bond (e.g. azulene) are tested as one perimeter.
        let candidate: Vec<usize> = (0..self.rings.len())
            .filter(|&r| atoms[r].iter().all(|&i| pi[i].is_some()))
            .collect();
        for (x, &r1) in candidate.iter().enumerate() {
            for &r2 in &candidate[x + 1..] {
                let shared = self.rings[r1]
                    .iter()
                    .filter(|k| self.rings[r2].contains(k))
                    .count();
                if shared != 1 {
                    continue;
                }
                let mut union = atoms[r1].clone();
                union.extend(&atoms[r2]);
                union.sort_unstable();
                union.dedup();
                if huckel(&union) {
                    for &k in self.rings[r1].iter().chain(&self.rings[r2]) {
                        arom_bond[k] = true
                    }
                }
            }
        }
        self.arom = (0..self.n())
            .map(|i| self.adj[i].iter().any(|&(_, k)| arom_bond[k]))
            .collect();
        self.arom_bond = arom_bond;
    }
}

/// Wildman–Crippen atom-type parameters: (type, logP contribution, MR contribution).
const PARAMS: &[(&str, f64, f64)] = &[
    ("C1", 0.1441, 2.503),
    ("C2", 0.0, 2.433),
    ("C3", -0.2035, 2.753),
    ("C4", -0.2051, 2.731),
    ("C5", -0.2783, 5.007),
    ("C6", 0.1551, 3.513),
    ("C7", 0.0017, 3.888),
    ("C8", 0.08452, 2.464),
    ("C9", -0.1444, 2.412),
    ("C10", -0.0516, 2.488),
    ("C11", 0.1193, 2.582),
    ("C12", -0.0967, 2.576),
    ("C13", -0.5443, 4.041),
    ("C14", 0.0, 3.257),
    ("C15", 0.245, 3.564),
    ("C16", 0.198, 3.18),
    ("C17", 0.0, 3.104),
    ("C18", 0.1581, 3.35),
    ("C19", 0.2955, 4.346),
    ("C20", 0.2713, 3.904),
    ("C21", 0.136, 3.509),
    ("C22", 0.4619, 3.067),
    ("C23", 0.5437, 3.853),
    ("C24", 0.1893, 2.673),
    ("C25", -0.8186, 3.135),
    ("C26", 0.264, 4.305),
    ("C27", 0.2148, 2.693),
    ("CS", 0.08129, 3.243),
    ("H1", 0.123, 1.057),
    ("H2", -0.2677, 1.395),
    ("H3", 0.2142, 0.9627),
    ("H4", 0.298, 1.805),
    ("HS", 0.1125, 1.112),
    ("N1", -1.019, 2.262),
    ("N2", -0.7096, 2.173),
    ("N3", -1.027, 2.827),
    ("N4", -0.5188, 3.0),
    ("N5", 0.08387, 1.757),
    ("N6", 0.1836, 2.428),
    ("N7", -0.3187, 1.839),
    ("N8", -0.4458, 2.819),
    ("N9", 0.01508, 1.725),
    ("N10", -1.95, 0.0),
    ("N11", -0.3239, 2.202),
    ("N12", -1.119, 0.0),
    ("N13", -0.3396, 0.2604),
    ("N14", 0.2887, 3.359),
    ("NS", -0.4806, 2.134),
    ("O1", 0.1552, 1.08),
    ("O2", -0.2893, 0.8238),
    ("O3", -0.0684, 1.085),
    ("O4", -0.4195, 1.182),
    ("O5", 0.0335, 3.367),
    ("O6", -0.3339, 0.7774),
    ("O7", -1.189, 0.0),
    ("O8", 0.1788, 3.135),
    ("O9", -0.1526, 0.0),
    ("O10", 0.1129, 0.2215),
    ("O11", 0.4833, 0.389),
    ("O12", -1.326, 0.0),
    ("OS", -0.1188, 0.6865),
    ("F", 0.4202, 1.108),
    ("Cl", 0.6895, 5.853),
    ("Br", 0.8456, 8.927),
    ("I", 0.8857, 14.02),
    ("Hal", -2.996, 0.0),
    ("P", 0.8612, 6.92),
    ("S1", 0.6482, 7.591),
    ("S2", -0.0024, 7.365),
    ("S3", 0.6237, 6.691),
];
fn param(t: &str) -> (f64, f64) {
    PARAMS
        .iter()
        .find(|p| p.0 == t)
        .map_or((0., 0.), |p| (p.1, p.2))
}
const HET: [&str; 8] = ["N", "O", "P", "S", "F", "Cl", "Br", "I"];
const COMMON: [&str; 9] = ["C", "N", "O", "P", "S", "F", "Cl", "Br", "I"];

impl Mol {
    fn al(&self, j: usize) -> bool {
        !self.arom[j]
    }
    /// Is there a pair of distinct neighbors (p, r) with f(p) and g(r)?
    fn pair(
        &self,
        list: &[(usize, B)],
        f: impl Fn(usize, B) -> bool,
        g: impl Fn(usize, B) -> bool,
    ) -> bool {
        list.iter().enumerate().any(|(x, &(p, bp))| {
            f(p, bp)
                && list
                    .iter()
                    .enumerate()
                    .any(|(y, &(r, br))| x != y && g(r, br))
        })
    }
    /// Crippen type of a heavy atom, None for elements without parameters.
    pub fn crippen_type(&self, i: usize) -> Option<&'static str> {
        let nb = self.nb(i);
        let (h, x, q) = (self.h[i], self.x(i), self.q[i]);
        let single = |b: B| matches!(b, B::S | B::A);
        let cnt = |f: &dyn Fn(usize, B) -> bool| nb.iter().filter(|&&(j, b)| f(j, b)).count();
        let any = |f: &dyn Fn(usize, B) -> bool| nb.iter().any(|&(j, b)| f(j, b));
        let e = |j: usize| self.e(j);
        Some(match self.e(i) {
            "C" if self.arom[i] => {
                let ar = cnt(&|j, b| b == B::A && self.arom[j]);
                if h == 0
                    && any(&|j, b| {
                        b == B::S && self.al(j) && !COMMON.contains(&e(j)) && e(j) != "H"
                    })
                {
                    "C13"
                } else if any(&|j, _| e(j) == "F") {
                    "C14"
                } else if any(&|j, _| e(j) == "Cl") {
                    "C15"
                } else if any(&|j, _| e(j) == "Br") {
                    "C16"
                } else if any(&|j, _| e(j) == "I") {
                    "C17"
                } else if h == 1 {
                    "C18"
                } else if ar >= 3 {
                    "C19"
                } else if ar >= 2 && any(&|j, b| b == B::S && self.arom[j]) {
                    "C20"
                } else if ar >= 2 && any(&|j, b| b == B::S && self.al(j) && e(j) == "C") {
                    "C21"
                } else if ar >= 2 && any(&|j, b| b == B::S && self.al(j) && e(j) == "N") {
                    "C22"
                } else if ar >= 2 && any(&|j, b| b == B::S && self.al(j) && e(j) == "O") {
                    "C23"
                } else if ar >= 2 && any(&|j, b| b == B::S && self.al(j) && e(j) == "S") {
                    "C24"
                } else if ar >= 2
                    && any(&|j, b| b == B::D && self.al(j) && matches!(e(j), "C" | "N" | "O"))
                {
                    "C25"
                } else {
                    "CS"
                }
            }
            "C" => {
                let c_single = cnt(&|j, b| single(b) && self.al(j) && e(j) == "C");
                let het = cnt(&|j, b| single(b) && self.al(j) && HET.contains(&e(j)));
                let aliph = cnt(&|j, b| single(b) && self.al(j) && e(j) != "H");
                let arom_nb = any(&|j, _| self.arom[j]);
                let dc = cnt(&|j, b| b == B::D && self.al(j) && e(j) == "C");
                if h == 4 || h == 3 && c_single >= 1 || h == 2 && c_single >= 2 {
                    "C1"
                } else if h == 1 && c_single >= 3 || h == 0 && c_single >= 4 {
                    "C2"
                } else if h == 3 && het >= 1 || h == 2 && x == 4 && het >= 1 && aliph >= 2 {
                    "C3"
                } else if x == 4 && het >= 1 && (h == 1 && aliph >= 3 || h == 0 && aliph >= 4) {
                    "C4"
                } else if any(&|j, b| b == B::D && self.al(j) && e(j) != "C" && e(j) != "H") {
                    "C5"
                } else if dc >= 1 && (h == 2 || h == 1 && aliph >= 1 || h == 0 && aliph >= 2)
                    || dc >= 2
                {
                    "C6"
                } else if x == 2 && any(&|j, b| b == B::T && self.al(j)) {
                    "C7"
                } else if h == 3 && any(&|j, _| self.arom[j] && e(j) == "C") {
                    "C8"
                } else if h == 3 && arom_nb {
                    "C9"
                } else if x == 4 && arom_nb && h == 2 {
                    "C10"
                } else if x == 4 && arom_nb && h == 1 {
                    "C11"
                } else if x == 4 && arom_nb && h == 0 {
                    "C12"
                } else if dc >= 1 && arom_nb
                    || any(&|j, b| b == B::D && self.arom[j] && e(j) == "C")
                {
                    "C26"
                } else if x == 4
                    && any(&|j, _| self.al(j) && !COMMON.contains(&e(j)) && e(j) != "H")
                {
                    "C27"
                } else {
                    "CS"
                }
            }
            "N" if self.arom[i] => match q {
                0 => "N11",
                q if q > 0 => "N12",
                _ => "NS",
            },
            "N" if q == 0 => {
                let al_single = cnt(&|j, b| single(b) && self.al(j));
                let heavy_single = cnt(&|_, b| single(b));
                let arom_nb = any(&|j, b| single(b) && self.arom[j]);
                let dbl = any(&|_, b| b == B::D);
                if h == 2 && al_single >= 1 {
                    "N1"
                } else if h == 1 && al_single >= 2 {
                    "N2"
                } else if h == 2 && arom_nb {
                    "N3"
                } else if h == 1 && arom_nb && heavy_single >= 2 {
                    "N4"
                } else if h == 1 && dbl {
                    "N5"
                } else if h == 0 && dbl && heavy_single >= 1 {
                    "N6"
                } else if h == 0 && al_single >= 3 {
                    "N7"
                } else if h == 0 && heavy_single >= 3 && arom_nb {
                    "N8"
                } else if any(&|j, b| b == B::T && self.al(j)) {
                    "N9"
                } else {
                    "NS"
                }
            }
            "N" if q > 0 => {
                let s = cnt(&|_, b| single(b));
                let d = cnt(&|_, b| b == B::D);
                if (1..=3).contains(&h) {
                    "N10"
                } else if h == 0
                    && (s >= 4
                        || d >= 1 && s >= 2
                        || any(&|j, b| b == B::D && e(j) == "C")
                            && any(&|j, b| b == B::D && e(j) == "N"))
                {
                    "N13"
                } else if any(&|_, b| b == B::T) || d == 2 {
                    "N14"
                } else {
                    "NS"
                }
            }
            "N" => "N14",
            "O" if self.arom[i] => "O1",
            "O" => {
                let sing: Vec<(usize, B)> =
                    nb.iter().copied().filter(|&(_, b)| single(b)).collect();
                let carbonyl = nb
                    .iter()
                    .find(|&&(j, b)| b == B::D && self.al(j) && e(j) == "C")
                    .map(|&(j, _)| j);
                if h == 1 || h == 2 {
                    "O2"
                } else if sing.len() >= 2 && sing.iter().filter(|&&(j, _)| self.al(j)).count() >= 2
                {
                    "O3"
                } else if sing.len() >= 2 && sing.iter().any(|&(j, _)| self.arom[j]) {
                    "O4"
                } else if any(&|j, b| b == B::D && matches!(e(j), "N" | "O"))
                    || q == -1 && x == 1 && any(&|j, _| e(j) == "N")
                {
                    "O5"
                } else if q == -1 && x == 1 && any(&|j, _| e(j) == "S") {
                    "O6"
                } else if q == -1
                    && any(&|j, _| {
                        e(j) == "C"
                            && self
                                .nb(j)
                                .iter()
                                .any(|&(k, b)| k != i && b == B::D && e(k) == "O")
                    })
                {
                    "O12"
                } else if q == -1 && x == 1 {
                    "O7"
                } else if any(&|j, b| b == B::D && self.arom[j] && e(j) == "C") {
                    "O8"
                } else if let Some(c) = carbonyl {
                    let hc = self.h[c];
                    let others: Vec<(usize, B)> = self
                        .nb(c)
                        .into_iter()
                        .filter(|&(k, b)| k != i && single(b))
                        .collect();
                    let is = |k: usize, s: &str| self.al(k) && e(k) == s;
                    let al_c = |k: usize, _: B| is(k, "C");
                    let al_heavy = |k: usize, _: B| self.al(k) && e(k) != "H";
                    let arom_any = |k: usize, _: B| self.arom[k] && e(k) != "H";
                    let arom_c = |k: usize, _: B| self.arom[k] && e(k) == "C";
                    let any_c = |k: usize, _: B| e(k) == "C";
                    let co2 = self.x(c) == 2
                        && self
                            .nb(c)
                            .iter()
                            .filter(|&&(k, b)| b == B::D && e(k) == "O")
                            .count()
                            == 2;
                    if hc == 1 && others.iter().any(|&(k, _)| is(k, "C"))
                        || self.pair(&others, al_c, al_heavy)
                        || hc == 1 && others.iter().any(|&(k, _)| is(k, "N") || is(k, "O"))
                        || hc == 2
                        || co2
                    {
                        "O9"
                    } else if hc == 1 && others.iter().any(|&(k, b)| arom_c(k, b))
                        || self.pair(&others, any_c, arom_any)
                        || self.pair(&others, arom_c, al_heavy)
                    {
                        "O10"
                    } else if self.pair(
                        &others,
                        |k, _| e(k) != "C" && e(k) != "H",
                        |k, _| e(k) != "C" && e(k) != "H",
                    ) {
                        "O11"
                    } else {
                        "OS"
                    }
                } else {
                    "OS"
                }
            }
            "F" | "Cl" | "Br" | "I" if q == 0 => match self.e(i) {
                "F" => "F",
                "Cl" => "Cl",
                "Br" => "Br",
                _ => "I",
            },
            "F" | "Cl" | "Br" | "I" => "Hal",
            "P" => "P",
            "S" if self.arom[i] => "S3",
            "S" if q == 0 => "S1",
            "S" => "S2",
            _ => return None,
        })
    }
    /// Crippen type of a hydrogen attached to heavy atom i.
    pub fn hydrogen_type(&self, i: usize) -> &'static str {
        let e = |j: usize| self.e(j);
        match e(i) {
            "C" | "H" => "H1",
            "O" => {
                let nb = self.nb(i);
                if nb.iter().any(|&(j, _)| {
                    e(j) == "C" && (self.arom[j] || self.x(j) == 4)
                        || !matches!(e(j), "C" | "N" | "O" | "S")
                }) {
                    "H2"
                } else if nb.iter().any(|&(j, _)| e(j) == "N") {
                    "H3"
                } else if nb.iter().any(|&(j, _)| {
                    matches!(e(j), "O" | "S")
                        || e(j) == "C"
                            && self.al(j)
                            && self.nb(j).iter().any(|&(k, b)| {
                                k != i && b == B::D && matches!(e(k), "C" | "N" | "O" | "S")
                            })
                }) {
                    "H4"
                } else {
                    "HS"
                }
            }
            "N" => "H3",
            _ => "H2",
        }
    }
    /// Ertl polar surface contribution. `sp` includes S and P (off in the classic TPSA).
    fn tpsa_atom(&self, i: usize, sp: bool) -> f64 {
        let (mut s, mut d, mut t, mut a) = (0, 0, 0, 0);
        for &(_, k) in &self.adj[i] {
            match self.bt(k) {
                B::S => s += 1,
                B::D => d += 1,
                B::T => t += 1,
                B::A => a += 1,
            }
        }
        let (q, h) = (self.q[i], self.h[i]);
        let ring3 = self.rings.iter().any(|r| {
            r.len() == 3
                && r.iter()
                    .any(|&k| self.ends[k].0 == i || self.ends[k].1 == i)
        });
        let deg = self.deg(i) as f64;
        let key = (q, h, s, d, t, a);
        match self.e(i) {
            "N" => match key {
                (0, 0, 3, 0, 0, 0) => {
                    if ring3 {
                        3.01
                    } else {
                        3.24
                    }
                }
                (0, 0, 1, 1, 0, 0) => 12.36,
                (0, 0, 0, 0, 1, 0) => 23.79,
                (0, 0, 1, 2, 0, 0) => 11.68,
                (0, 0, 0, 1, 1, 0) => 13.60,
                (0, 1, 2, 0, 0, 0) => {
                    if ring3 {
                        21.94
                    } else {
                        12.03
                    }
                }
                (0, 1, 0, 1, 0, 0) => 23.85,
                (0, 2, 1, 0, 0, 0) => 26.02,
                (1, 0, 4, 0, 0, 0) => 0.0,
                (1, 0, 2, 1, 0, 0) => 3.01,
                (1, 0, 1, 0, 1, 0) => 4.36,
                (1, 1, 3, 0, 0, 0) => 4.44,
                (1, 1, 1, 1, 0, 0) => 13.97,
                (1, 2, 2, 0, 0, 0) => 16.61,
                (1, 2, 0, 1, 0, 0) => 25.59,
                (1, 3, 1, 0, 0, 0) => 27.64,
                (0, 0, 0, 0, 0, 2) => 12.89,
                (0, 0, 0, 0, 0, 3) => 4.41,
                (0, 0, 1, 0, 0, 2) => 4.93,
                (0, 0, 0, 1, 0, 2) => 8.39,
                (0, 1, 0, 0, 0, 2) => 15.79,
                (1, 0, 0, 0, 0, 3) => 4.10,
                (1, 0, 1, 0, 0, 2) => 3.88,
                (1, 1, 0, 0, 0, 2) => 14.14,
                _ => (30.5 - deg * 8.2 + h as f64 * 1.5).max(0.),
            },
            "O" => match key {
                (0, 0, 2, 0, 0, 0) => {
                    if ring3 {
                        12.53
                    } else {
                        9.23
                    }
                }
                (0, 0, 0, 1, 0, 0) => 17.07,
                (0, 1, 1, 0, 0, 0) => 20.23,
                (-1, 0, 1, 0, 0, 0) => 23.06,
                (0, 0, 0, 0, 0, 2) => 13.14,
                _ => (28.5 - deg * 8.6 + h as f64 * 1.5).max(0.),
            },
            "S" if sp => match key {
                (0, 0, 2, 0, 0, 0) => 25.30,
                (0, 0, 0, 1, 0, 0) => 32.09,
                (0, 0, 2, 1, 0, 0) => 19.21,
                (0, 0, 2, 2, 0, 0) => 8.38,
                (0, 1, 1, 0, 0, 0) => 38.80,
                (0, 0, 0, 0, 0, 2) => 28.24,
                (0, 0, 0, 1, 0, 2) => 21.70,
                _ => 0.,
            },
            "P" if sp => match key {
                (0, 0, 3, 0, 0, 0) => 13.59,
                (0, 0, 1, 1, 0, 0) => 34.14,
                (0, 0, 3, 1, 0, 0) => 9.81,
                (0, 1, 2, 1, 0, 0) => 23.47,
                _ => 0.,
            },
            _ => 0.,
        }
    }
    /// Classic rotatable bond definition: acyclic single bonds between
    /// non-terminal heavy atoms, excluding triple-bond ends and amide C–N.
    fn rotatable(&self) -> usize {
        let amide_nh = |i: usize| {
            self.e(i) == "N"
                && self.h[i] == 1
                && self.adj[i].iter().any(|&(j, k)| {
                    !self.in_ring[k]
                        && self.e(j) == "C"
                        && self.al(j)
                        && self
                            .nb(j)
                            .iter()
                            .any(|&(o, b)| b == B::D && self.e(o) == "O")
                })
        };
        let ok = |i: usize| {
            self.deg(i) > 1 && !self.adj[i].iter().any(|&(_, k)| self.order[k] == 3) && !amide_nh(i)
        };
        (0..self.ends.len())
            .filter(|&k| {
                let (a, b) = self.ends[k];
                self.bt(k) == B::S && !self.in_ring[k] && ok(a) && ok(b)
            })
            .count()
    }
}

#[derive(Clone, Debug)]
pub struct ChemProps {
    pub formula: String,
    pub mw: f64,
    pub exact: Option<f64>,
    pub logp: f64,
    pub mr: f64,
    pub tpsa: f64,
    pub tpsa_sp: f64,
    pub hbd: usize,
    pub hba: usize,
    pub rotatable: usize,
    pub heavy: usize,
    pub rings: usize,
    pub aromatic_rings: usize,
    pub fsp3: Option<f64>,
    pub violations: usize,
    /// Elements without Crippen parameters (contribute zero).
    pub untyped: Vec<String>,
    /// Joback boiling / melting point in K, or why there is none (R4-2).
    pub bp: Option<f64>,
    pub mp: Option<f64>,
    pub joback_note: String,
    /// ESOL log S in mol/L (R4-2).
    pub logs: f64,
    /// Estimated pKa of the most acidic and the most basic site (R5-6).
    pub pka_acid: Option<pka::Site>,
    pub pka_base: Option<pka::Site>,
    /// Joback critical constants, or why there are none (R6-4).
    pub critical: Result<estimates::Critical, String>,
    /// Henry's law constant by bond contributions, or why there is none (R6-4).
    pub henry: Result<henry::Henry, String>,
}
fn pka_text(s: &Option<pka::Site>) -> String {
    s.as_ref().map_or("none found (no group in the estimate table)".into(), pka::Site::text)
}
impl Default for ChemProps {
    fn default() -> Self {
        ChemProps {
            formula: String::new(),
            mw: 0.,
            exact: None,
            logp: 0.,
            mr: 0.,
            tpsa: 0.,
            tpsa_sp: 0.,
            hbd: 0,
            hba: 0,
            rotatable: 0,
            heavy: 0,
            rings: 0,
            aromatic_rings: 0,
            fsp3: None,
            violations: 0,
            untyped: vec![],
            bp: None,
            mp: None,
            joback_note: String::new(),
            logs: 0.,
            pka_acid: None,
            pka_base: None,
            critical: Err("not computed".into()),
            henry: Err("not computed".into()),
        }
    }
}
/// A computed value, or "not available (reason)".
fn or_reason<T>(r: &Result<T, String>, f: impl Fn(&T) -> String) -> String {
    match r {
        Ok(v) => f(v),
        Err(e) => format!("not available ({e})"),
    }
}
fn kelvin(t: Option<f64>, note: &str) -> String {
    match t {
        Some(k) => format!("{k:.1} K ({:.1} °C)", k - 273.15),
        None => format!("not available ({note})"),
    }
}

impl ChemProps {
    pub fn rows(&self) -> Vec<(&'static str, String)> {
        let mut v = vec![
            ("Formula", self.formula.clone()),
            ("Molecular weight", format!("{:.3} g/mol", self.mw)),
            (
                "Exact mass",
                self.exact.map_or("—".into(), |m| format!("{m:.5}")),
            ),
            ("cLogP (Crippen)", format!("{:.3}", self.logp)),
            ("Molar refractivity", format!("{:.3} cm³/mol", self.mr)),
            ("tPSA (N, O)", format!("{:.2} Å²", self.tpsa)),
            ("tPSA (N, O, S, P)", format!("{:.2} Å²", self.tpsa_sp)),
            ("H-bond donors", self.hbd.to_string()),
            ("H-bond acceptors", self.hba.to_string()),
            ("Rotatable bonds", self.rotatable.to_string()),
            ("Heavy atoms", self.heavy.to_string()),
            ("Rings", self.rings.to_string()),
            ("Aromatic rings", self.aromatic_rings.to_string()),
            (
                "Fraction sp3",
                self.fsp3.map_or("—".into(), |f| format!("{f:.3}")),
            ),
            ("Rule-of-5 violations", self.violations.to_string()),
            ("Boiling point (Joback)", kelvin(self.bp, &self.joback_note)),
            ("Melting point (Joback)", kelvin(self.mp, &self.joback_note)),
            ("LogS (ESOL)", format!("{:.2} (S in mol/L)", self.logs)),
            ("pKa, most acidic site", pka_text(&self.pka_acid)),
            ("pKa, most basic site (conjugate acid)", pka_text(&self.pka_base)),
            (
                "Critical temperature (Joback)",
                or_reason(&self.critical, |c| kelvin(Some(c.tc), "")),
            ),
            (
                "Critical pressure (Joback)",
                or_reason(&self.critical, |c| format!("{:.2} bar", c.pc)),
            ),
            (
                "Critical volume (Joback)",
                or_reason(&self.critical, |c| format!("{:.1} cm³/mol", c.vc)),
            ),
            (
                "Henry's law constant (bond contributions)",
                or_reason(&self.henry, henry::Henry::text),
            ),
        ];
        if !self.untyped.is_empty() {
            v.push(("No Crippen type", self.untyped.join(", ")))
        }
        v
    }
    /// Tab-separated table for pasting into spreadsheets or notes.
    pub fn table(&self) -> String {
        let mut s = String::from("Property\tValue\n");
        for (k, v) in self.rows() {
            s += &format!("{k}\t{v}\n")
        }
        s
    }
}

#[cfg(test)]
pub fn atom_types(doc: &Doc) -> Vec<Option<&'static str>> {
    let m = Mol::new(&crate::aromatic::whole_orders(doc));
    (0..m.n()).map(|i| m.crippen_type(i)).collect()
}

pub fn chem_props(doc: &Doc) -> Result<ChemProps, String> {
    if doc.atoms.is_empty() {
        return Err("Draw a molecule to compute properties.".into());
    }
    if doc.atoms.iter().any(|a| special(&a.e) || a.e == "*") || crate::query::has_query(doc) {
        return Err("Replace query atoms and attachment points first.".into());
    }
    let a = doc.analyze();
    if !a.warnings.is_empty() {
        return Err(format!(
            "Check atom {}: {}",
            a.warnings[0].0 + 1,
            a.warnings[0].1
        ));
    }
    let m = Mol::new(&crate::aromatic::whole_orders(doc));
    let mut p = ChemProps {
        formula: a.formula(),
        mw: a.mass,
        exact: a.exact_mass(),
        rings: m.cyclomatic,
        rotatable: m.rotatable(),
        ..Default::default()
    };
    let (mut carbons, mut sp3) = (0, 0);
    for i in 0..m.n() {
        let el = m.e(i);
        if el != "H" {
            p.heavy += 1
        }
        match m.crippen_type(i) {
            Some(t) => {
                let (lp, mr) = param(t);
                p.logp += lp;
                p.mr += mr;
            }
            None if el == "H" => {
                let (lp, mr) = param("HS");
                p.logp += lp;
                p.mr += mr;
            }
            None => {
                if !p.untyped.iter().any(|u| u == el) {
                    p.untyped.push(el.to_string())
                }
            }
        }
        if m.h[i] > 0 {
            let (lp, mr) = param(m.hydrogen_type(i));
            p.logp += lp * m.h[i] as f64;
            p.mr += mr * m.h[i] as f64;
        }
        p.tpsa += m.tpsa_atom(i, false);
        p.tpsa_sp += m.tpsa_atom(i, true);
        if matches!(el, "N" | "O") {
            p.hba += 1;
            p.hbd += m.h[i] as usize;
        }
        if el == "C" {
            carbons += 1;
            if m.adj[i].iter().all(|&(_, k)| m.bt(k) == B::S) {
                sp3 += 1
            }
        }
    }
    p.aromatic_rings = m
        .rings
        .iter()
        .filter(|r| r.iter().all(|&k| m.arom_bond[k]))
        .count();
    p.fsp3 = (carbons > 0).then(|| sp3 as f64 / carbons as f64);
    p.bp = estimates::boiling_point(&m).ok();
    match estimates::melting_point(&m) {
        Ok(t) => p.mp = Some(t),
        Err(e) => p.joback_note = e,
    }
    if let Err(e) = estimates::boiling_point(&m) {
        p.joback_note = e
    }
    p.logs = estimates::esol(p.logp, p.mw, p.rotatable, &m);
    (p.pka_acid, p.pka_base) = pka::estimate(&m);
    p.critical = estimates::critical(&m);
    p.henry = henry::estimate(&m);
    p.violations = usize::from(p.mw > 500.)
        + usize::from(p.logp > 5.)
        + usize::from(p.hbd > 5)
        + usize::from(p.hba > 10);
    Ok(p)
}

/// `chem_props` memoized on the last structure, so an open window does not
/// recompute descriptors every frame.
fn cached_props(doc: &Doc) -> Result<ChemProps, String> {
    thread_local! {
        static LAST: std::cell::RefCell<Option<(Doc, Result<ChemProps, String>)>> =
            const { std::cell::RefCell::new(None) };
    }
    LAST.with(|c| {
        let mut c = c.borrow_mut();
        if !c.as_ref().is_some_and(|(d, _)| d == doc) {
            *c = Some((doc.clone(), chem_props(doc)))
        }
        c.as_ref().unwrap().1.clone()
    })
}

const OPEN: &str = "chemprops_window_open";
/// Show or hide the Chemical Properties window.
pub fn toggle(ctx: &Context) {
    ctx.data_mut(|d| {
        let v = d.get_temp_mut_or_default::<bool>(Id::new(OPEN));
        *v = !*v
    })
}

impl Editor {
    /// Selected structures (whole connected components touched by the selection)
    /// or the whole drawing.
    fn properties_target(&self) -> (String, Doc) {
        if self.selection.atoms.is_empty() {
            return (
                "Whole drawing".into(),
                self.doc
                    .subset(&(0..self.doc.atoms.len()).collect::<Vec<_>>()),
            );
        }
        let mut ids: Vec<usize> = self
            .doc
            .groups()
            .into_iter()
            .filter(|g| g.iter().any(|i| self.selection.atoms.contains(i)))
            .flatten()
            .collect();
        ids.sort_unstable();
        ("Selected structure".into(), self.doc.subset(&ids))
    }
    /// Report: every property row as a caption under the structure (or the
    /// drawing) (R4-2).
    pub fn properties_report(&mut self, p: &ChemProps) {
        let ids: Vec<usize> = if self.selection.atoms.is_empty() {
            (0..self.doc.atoms.len()).collect()
        } else {
            self.doc
                .groups()
                .into_iter()
                .filter(|g| g.iter().any(|i| self.selection.atoms.contains(i)))
                .flatten()
                .collect()
        };
        let r = crate::reaction_layout::molecule_box(&self.doc, &ids);
        let len = self.doc.bond_length().max(1.);
        let text: Vec<String> = p.rows().into_iter().map(|(k, v)| format!("{k}: {v}")).collect();
        let mut d = self.doc.clone();
        let at = if r.is_finite() {
            vec2(r.left(), r.bottom() + 0.8 * len)
        } else {
            Vec2::ZERO
        };
        d.notes.push(crate::captions::Caption::plain(at, text.join("\n")));
        self.cmds.action = Some("Property Report".into());
        self.change(d);
        self.selection = Default::default();
        self.selection.notes = vec![self.doc.notes.len() - 1];
    }
    pub fn properties_ui(&mut self, ctx: &Context) {
        let id = Id::new(OPEN);
        let mut open = ctx.data(|d| d.get_temp::<bool>(id)).unwrap_or(false);
        if !open {
            return;
        }
        let (label, doc) = self.properties_target();
        Window::new("Chemical Properties")
            .open(&mut open)
            .resizable(false)
            .default_width(320.)
            .show(ctx, |ui| {
                ui.label(RichText::new(label).strong());
                if doc.atoms.len() > 2000 {
                    ui.label("Structure too large for property estimation (2000 atom limit).");
                    return;
                }
                match cached_props(&doc) {
                    Err(e) => {
                        ui.label(e);
                    }
                    Ok(p) => {
                        Grid::new("chemprops_grid")
                            .num_columns(2)
                            .striped(true)
                            .spacing([24., 4.])
                            .show(ui, |ui| {
                                for (k, v) in p.rows() {
                                    ui.label(k);
                                    ui.label(RichText::new(v).monospace());
                                    ui.end_row();
                                }
                            });
                        ui.add_space(4.);
                        ui.horizontal(|ui| {
                            if ui.button("Copy table").clicked() {
                                ctx.copy_text(p.table());
                                self.status = "Copied property table".into()
                            }
                            if ui
                                .button("Report")
                                .on_hover_text("Paste every property as a caption under the structure")
                                .clicked()
                            {
                                self.properties_report(&p)
                            }
                        });
                        ui.add_space(2.);
                        ui.small(
                            "cLogP and MR: Wildman–Crippen atom contributions. tPSA: Ertl \
                             fragments. Donors count N–H and O–H; acceptors count N and O \
                             (Lipinski). Rule of 5 uses MW, cLogP, donors and acceptors. \
                             Boiling, melting and critical points: Joback groups. Henry's \
                             law constant: bond-contribution estimate at 25 °C.",
                        );
                    }
                }
            });
        ctx.data_mut(|d| d.insert_temp(id, open));
    }
}
