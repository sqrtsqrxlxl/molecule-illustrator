//! Systematic substitutive nomenclature for acyclic and monocyclic organic
//! compounds made of C, H, N, O and halogens.
//!
//! [`name`] converts a structure to a name and [`parse`] converts a name from the
//! same subset back to SMILES. The parent is chosen by the 2013 recommendations:
//! most principal characteristic groups, then rings before chains, then the
//! longest chain, then the most multiple and double bonds. Numbering gives lowest
//! locants to the suffix, then to multiple bonds, then to all prefixes together,
//! then to the prefix cited first in alphabetical order. Substituent prefixes are
//! numbered from the attachment atom (CAS style), with the usual retained alkyl
//! names isopropyl, isobutyl, sec-butyl, tert-butyl and benzyl.
use crate::model::*;
use std::cell::{Cell, RefCell};
use std::collections::HashMap;

const STEMS: [&str; 31] = [
    "", "meth", "eth", "prop", "but", "pent", "hex", "hept", "oct", "non", "dec", "undec", "dodec",
    "tridec", "tetradec", "pentadec", "hexadec", "heptadec", "octadec", "nonadec", "icos",
    "henicos", "docos", "tricos", "tetracos", "pentacos", "hexacos", "heptacos", "octacos",
    "nonacos", "triacont",
];
const MULT: [&str; 11] = [
    "", "", "di", "tri", "tetra", "penta", "hexa", "hepta", "octa", "nona", "deca",
];
const MULTX: [&str; 11] = [
    "", "", "bis", "tris", "tetrakis", "pentakis", "hexakis", "heptakis", "octakis", "nonakis",
    "decakis",
];

/// Characteristic groups that can be cited as suffixes, in decreasing seniority.
#[derive(Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Debug)]
enum Class {
    Acid,
    Ester,
    Amide,
    Nitrile,
    Aldehyde,
    Ketone,
    Alcohol,
    Amine,
}
use Class::*;
const CLASSES: [Class; 8] = [
    Acid, Ester, Amide, Nitrile, Aldehyde, Ketone, Alcohol, Amine,
];
impl Class {
    /// The suffix includes the functional carbon atom, which ends a chain.
    fn carbon(self) -> bool {
        self <= Aldehyde
    }
    fn chain_suffix(self) -> &'static str {
        match self {
            Acid => "oic acid",
            Ester => "oate",
            Amide => "amide",
            Nitrile => "nitrile",
            Aldehyde => "al",
            Ketone => "one",
            Alcohol => "ol",
            Amine => "amine",
        }
    }
    fn ring_suffix(self) -> &'static str {
        match self {
            Acid => "carboxylic acid",
            Ester => "carboxylate",
            Amide => "carboxamide",
            Nitrile => "carbonitrile",
            Aldehyde => "carbaldehyde",
            c => c.chain_suffix(),
        }
    }
    /// Retained names for benzene carrying one such group.
    fn benzene(self) -> &'static str {
        match self {
            Acid => "benzoic acid",
            Ester => "benzoate",
            Amide => "benzamide",
            Nitrile => "benzonitrile",
            Aldehyde => "benzaldehyde",
            Ketone => "",
            Alcohol => "phenol",
            Amine => "aniline",
        }
    }
}

// ---------------------------------------------------------------- structure to name

#[derive(Clone, Debug)]
struct Sub {
    name: String,
    compound: bool,
}
impl Sub {
    fn plain(s: &str) -> Option<Sub> {
        Some(Sub {
            name: s.into(),
            compound: false,
        })
    }
    fn parens(&self) -> bool {
        self.compound
            || self
                .name
                .contains(|c: char| c.is_ascii_digit() || matches!(c, '-' | '(' | ','))
    }
    fn wrapped(&self) -> String {
        if self.parens() {
            format!("({})", self.name)
        } else {
            self.name.clone()
        }
    }
}
/// Alphanumerical ordering key: first letters of the complete prefix name,
/// ignoring locants, punctuation and the italic sec-/tert- descriptors.
fn alpha(name: &str) -> String {
    let t = name.trim_start_matches(|c: char| !c.is_ascii_lowercase());
    let t = t
        .strip_prefix("sec-")
        .or_else(|| t.strip_prefix("tert-"))
        .unwrap_or(t);
    t.chars().filter(char::is_ascii_lowercase).collect()
}
fn locs(l: &[i32]) -> String {
    l.iter()
        .map(|&x| if x == 0 { "N".into() } else { x.to_string() })
        .collect::<Vec<_>>()
        .join(",")
}
/// Prefix part of a name such as "3-ethyl-2-methyl". Locant 0 stands for N.
fn prefixes(pre: &[(i32, Sub)], omit: bool) -> Option<String> {
    let mut groups: Vec<(&Sub, Vec<i32>)> = vec![];
    for (l, s) in pre {
        match groups.iter_mut().find(|g| g.0.name == s.name) {
            Some(g) => g.1.push(*l),
            None => groups.push((s, vec![*l])),
        }
    }
    groups.sort_by(|a, b| (alpha(&a.0.name), &a.0.name).cmp(&(alpha(&b.0.name), &b.0.name)));
    let mut out = String::new();
    for (s, mut l) in groups {
        l.sort_unstable();
        let m = l.len();
        if m > 10 {
            return None;
        }
        let body = if s.parens() {
            format!("{}{}", MULTX[m], s.wrapped())
        } else {
            format!("{}{}", MULT[m], s.name)
        };
        if !omit || l.contains(&0) {
            if !out.is_empty() {
                out.push('-')
            }
            out += &format!("{}-{body}", locs(&l));
        } else {
            out += &body
        }
    }
    Some(out)
}
/// Substituents on a nitrogen, cited without locants: "dimethyl", "ethyl(methyl)".
fn bare(subs: &[Sub]) -> Option<String> {
    match subs {
        [a] => Some(a.wrapped()),
        [a, b] if a.name == b.name => Some(if a.parens() {
            format!("bis{}", a.wrapped())
        } else {
            format!("di{}", a.name)
        }),
        [a, b] => {
            let (a, b) = if (alpha(&a.name), &a.name) <= (alpha(&b.name), &b.name) {
                (a, b)
            } else {
                (b, a)
            };
            Some(format!("{}({})", a.wrapped(), b.name))
        }
        _ => None,
    }
}
/// Alkoxy name from an alkyl name; methoxy to butoxy and phenoxy are contracted.
fn oxy(inner: &Sub) -> Sub {
    let n = &inner.name;
    let short = ["methyl", "ethyl", "propyl", "butyl", "phenyl"]
        .iter()
        .any(|e| n.ends_with(e))
        && !n.ends_with("cyclopropyl")
        && !n.ends_with("cyclobutyl");
    if short {
        Sub {
            name: format!("{}oxy", &n[..n.len() - 2]),
            compound: inner.compound,
        }
    } else {
        Sub {
            name: format!("{}oxy", inner.wrapped()),
            compound: inner.compound || inner.parens(),
        }
    }
}
/// Parent hydride name ending in "e", e.g. "butane", "buta-1,3-diene".
fn hydride(stem: &str, e: &[i32], y: &[i32], show: bool) -> String {
    if e.is_empty() && y.is_empty() {
        return format!("{stem}ane");
    }
    let mut s = stem.to_string();
    if e.len() > 1 || e.is_empty() && y.len() > 1 {
        s.push('a')
    }
    for (l, w) in [(e, "en"), (y, "yn")] {
        if l.is_empty() {
            continue;
        }
        if show {
            s += &format!("-{}-", locs(l))
        }
        s += MULT[l.len().min(10)];
        s += w;
    }
    s + "e"
}
fn retained(name: &str) -> Option<&'static str> {
    Some(match name {
        "1-methylethyl" => "isopropyl",
        "1-methylpropyl" => "sec-butyl",
        "2-methylpropyl" => "isobutyl",
        "1,1-dimethylethyl" => "tert-butyl",
        "phenylmethyl" => "benzyl",
        _ => return None,
    })
}

struct Mol {
    el: Vec<String>,
    q: Vec<i32>,
    h: Vec<i32>,
    nb: Vec<Vec<(usize, u8)>>,
    ring: Vec<usize>,
    in_ring: Vec<bool>,
    benzene: bool,
    fc: Vec<Option<Class>>,
    cache: RefCell<HashMap<(usize, usize), Option<Sub>>>,
}
/// A candidate parent: atoms in numbering order (index + 1 is the locant).
struct Cand {
    atoms: Vec<usize>,
    ring: bool,
}
struct Decomp {
    pre: Vec<(i32, Sub)>,
    esters: Vec<Sub>,
    sites: Vec<i32>,
}
type Cheap = (i32, i32, i32, i32, i32, Vec<i32>, Vec<i32>, Vec<i32>);
type Full = (i32, Vec<i32>, Vec<i32>, String);
type RingKey = (Vec<i32>, Vec<i32>, Full);

impl Mol {
    fn new(d: &Doc) -> Option<Mol> {
        let all = d.atoms.len();
        if all == 0 || all > 240 {
            return None;
        }
        let vals = d.valences();
        let mut idx = vec![usize::MAX; all];
        let mut heavy = vec![];
        for (i, a) in d.atoms.iter().enumerate() {
            if a.isotope != 0 || !a.radical.absent() || a.e == "H" && a.q != 0 {
                return None;
            }
            if a.e != "H" {
                idx[i] = heavy.len();
                heavy.push(i)
            }
        }
        let n = heavy.len();
        if n == 0 || n > 80 {
            return None;
        }
        let mut m = Mol {
            el: heavy.iter().map(|&i| d.atoms[i].e.clone()).collect(),
            q: heavy.iter().map(|&i| d.atoms[i].q).collect(),
            h: heavy.iter().map(|&i| d.hydrogens(i, vals[i])).collect(),
            nb: vec![vec![]; n],
            ring: vec![],
            in_ring: vec![false; n],
            benzene: false,
            fc: vec![None; n],
            cache: Default::default(),
        };
        let mut hdeg = vec![0; all];
        for b in &d.bonds {
            let o = crate::model::int_order(b.2).min(3);
            let (x, y) = (idx[b.0], idx[b.1]);
            if x != usize::MAX && y != usize::MAX {
                if x == y || m.nb[x].iter().any(|e| e.0 == y) {
                    return None;
                }
                m.nb[x].push((y, o));
                m.nb[y].push((x, o));
            } else if o != 1 || x == usize::MAX && y == usize::MAX {
                return None;
            } else {
                // Explicit hydrogen atom.
                let (heavy_end, h_end) = if x == usize::MAX { (y, b.0) } else { (x, b.1) };
                m.h[heavy_end] += 1;
                hdeg[h_end] += 1;
            }
        }
        if (0..all).any(|i| d.atoms[i].e == "H" && hdeg[i] != 1) {
            return None;
        }
        if !m
            .el
            .iter()
            .all(|e| matches!(e.as_str(), "C" | "N" | "O" | "F" | "Cl" | "Br" | "I"))
            || !m.el.iter().any(|e| e == "C")
        {
            return None;
        }
        for i in 0..n {
            let s = m.h[i] + m.nb[i].iter().map(|e| e.1 as i32).sum::<i32>();
            let ok = m.h[i] >= 0
                && match (m.el[i].as_str(), m.q[i]) {
                    ("C", 0) => s == 4,
                    ("N", 0) => s == 3,
                    ("N", 1) => m.nitro(i),
                    ("O", 0) => s == 2,
                    ("O", -1) => m.nb[i].len() == 1 && m.nitro(m.nb[i][0].0),
                    ("F" | "Cl" | "Br" | "I", 0) => {
                        s == 1 && m.nb[i].len() == 1 && m.el[m.nb[i][0].0] == "C"
                    }
                    _ => false,
                };
            if !ok {
                return None;
            }
        }
        // One connected component.
        let mut seen = vec![false; n];
        let mut stack = vec![0];
        seen[0] = true;
        while let Some(i) = stack.pop() {
            for &(x, _) in &m.nb[i] {
                if !seen[x] {
                    seen[x] = true;
                    stack.push(x)
                }
            }
        }
        if seen.contains(&false) {
            return None;
        }
        let edges = m.nb.iter().map(Vec::len).sum::<usize>() / 2;
        if edges > n {
            return None;
        }
        if edges == n {
            // Prune chains until only the single ring is left, then walk it.
            let mut deg: Vec<usize> = m.nb.iter().map(Vec::len).collect();
            let mut alive = vec![true; n];
            let mut stack: Vec<usize> = (0..n).filter(|&i| deg[i] <= 1).collect();
            while let Some(i) = stack.pop() {
                if !alive[i] {
                    continue;
                }
                alive[i] = false;
                for &(x, _) in &m.nb[i] {
                    if alive[x] {
                        deg[x] -= 1;
                        if deg[x] <= 1 {
                            stack.push(x)
                        }
                    }
                }
            }
            let mut cur = (0..n).find(|&i| alive[i])?;
            loop {
                m.ring.push(cur);
                m.in_ring[cur] = true;
                match m.nb[cur].iter().find(|e| alive[e.0] && !m.in_ring[e.0]) {
                    Some(e) => cur = e.0,
                    None => break,
                }
            }
            let r = m.ring.len();
            if !(3..=30).contains(&r) || m.ring.iter().any(|&a| m.el[a] != "C") {
                return None;
            }
            m.benzene = r == 6
                && m.ring.iter().all(|&a| {
                    let dbl: Vec<_> = m.nb[a].iter().filter(|e| e.1 == 2).collect();
                    dbl.len() == 1 && m.in_ring[dbl[0].0]
                });
        }
        // Carbon-centred characteristic groups.
        for c in 0..n {
            if m.el[c] != "C" {
                continue;
            }
            let (mut dbl_o, mut oh, mut or, mut am, mut tn, mut other, mut cn) =
                (0, 0, 0, 0, 0, 0, 0);
            for &(x, o) in &m.nb[c] {
                let dx = m.nb[x].len();
                match (m.el[x].as_str(), o) {
                    ("C", _) => cn += 1,
                    ("O", 2) if dx == 1 => dbl_o += 1,
                    ("O", 1) if dx == 1 && m.q[x] == 0 => oh += 1,
                    ("O", 1) if dx == 2 => or += 1,
                    ("N", 3) if dx == 1 => tn += 1,
                    ("N", 1) if m.q[x] == 0 => am += 1,
                    _ => other += 1,
                }
            }
            let het = oh + or + am + tn + other;
            let open = !m.in_ring[c] && cn <= 1;
            m.fc[c] = if dbl_o > 1 || tn > 1 {
                return None;
            } else if dbl_o == 1 {
                if het == 0 && (cn == 2 || m.in_ring[c]) {
                    Some(Ketone)
                } else if het == 0 && m.h[c] >= 1 {
                    Some(Aldehyde)
                } else if het == 1 && open && oh == 1 {
                    Some(Acid)
                } else if het == 1 && open && or == 1 {
                    Some(Ester)
                } else if het == 1 && open && am == 1 {
                    Some(Amide)
                } else {
                    return None;
                }
            } else if tn == 1 {
                if het == 1 && cn <= 1 {
                    Some(Nitrile)
                } else {
                    return None;
                }
            } else {
                None
            };
        }
        // Heteroatoms must be recognizable groups.
        for x in 0..n {
            let nb = &m.nb[x];
            match (m.el[x].as_str(), m.q[x]) {
                ("O", 0) if nb.len() == 1 => {
                    let y = nb[0].0;
                    if m.el[y] != "C" && !m.nitro(y) {
                        return None;
                    }
                }
                ("O", 0) => {
                    // Ether or ester oxygen; anhydrides are not supported.
                    if nb.len() != 2
                        || nb.iter().any(|e| m.el[e.0] != "C" || e.1 != 1)
                        || nb.iter().all(|e| m.fc[e.0] == Some(Ester))
                    {
                        return None;
                    }
                }
                ("N", 0) if nb.len() == 1 && nb[0].1 == 3 => {}
                ("N", 0) => {
                    if nb.iter().any(|e| m.el[e.0] != "C" || e.1 != 1)
                        || nb.iter().filter(|e| m.fc[e.0] == Some(Amide)).count() > 1
                    {
                        return None;
                    }
                }
                _ => {}
            }
        }
        Some(m)
    }
    fn nitro(&self, i: usize) -> bool {
        if self.el[i] != "N" || self.q[i] != 1 || self.h[i] != 0 || self.nb[i].len() != 3 {
            return false;
        }
        let mut k = [0; 3];
        for &(x, o) in &self.nb[i] {
            match (self.el[x].as_str(), o, self.q[x], self.nb[x].len()) {
                ("C", 1, _, _) => k[0] += 1,
                ("O", 2, 0, 1) => k[1] += 1,
                ("O", 1, -1, 1) => k[2] += 1,
                _ => {}
            }
        }
        k == [1, 1, 1]
    }
    fn bond(&self, a: usize, b: usize) -> u8 {
        self.nb[a].iter().find(|e| e.0 == b).map_or(0, |e| e.1)
    }
    fn other(&self, x: usize, not: usize) -> usize {
        self.nb[x]
            .iter()
            .map(|e| e.0)
            .find(|&y| y != not)
            .unwrap_or(not)
    }
    fn alcohol(&self, x: usize) -> bool {
        self.el[x] == "O"
            && self.q[x] == 0
            && self.nb[x].len() == 1
            && self.nb[x][0].1 == 1
            && self.el[self.nb[x][0].0] == "C"
            && self.fc[self.nb[x][0].0] != Some(Acid)
    }
    fn amine(&self, x: usize) -> bool {
        self.el[x] == "N"
            && self.q[x] == 0
            && self.nb[x].iter().all(|e| e.1 == 1)
            && self.nb[x].iter().all(|e| self.fc[e.0] != Some(Amide))
    }
    fn principal(&self) -> Option<Class> {
        let n = self.el.len();
        let mut best = self.fc.iter().flatten().min().copied();
        if (0..n).any(|x| self.alcohol(x)) {
            best = best.min(Some(Alcohol)).or(Some(Alcohol))
        }
        if (0..n).any(|x| self.amine(x)) {
            best = best.min(Some(Amine)).or(Some(Amine))
        }
        best
    }
    /// All simple paths from `start` through atoms accepted by `ok`, never entering `avoid`.
    fn chains(&self, ok: &dyn Fn(usize) -> bool, start: usize, avoid: usize) -> Vec<Vec<usize>> {
        fn go(
            m: &Mol,
            ok: &dyn Fn(usize) -> bool,
            path: &mut Vec<usize>,
            avoid: usize,
            out: &mut Vec<Vec<usize>>,
        ) {
            out.push(path.clone());
            let cur = *path.last().unwrap();
            for &(x, _) in &m.nb[cur] {
                if x != avoid && !path.contains(&x) && ok(x) {
                    path.push(x);
                    go(m, ok, path, avoid, out);
                    path.pop();
                }
            }
        }
        let mut out = vec![];
        go(self, ok, &mut vec![start], avoid, &mut out);
        out
    }
    /// Locants of double and triple bonds along a candidate parent.
    fn unsat(&self, c: &Cand) -> (Vec<i32>, Vec<i32>) {
        let (mut e, mut y) = (vec![], vec![]);
        if c.ring && self.benzene {
            return (e, y);
        }
        let n = c.atoms.len();
        let lim = if c.ring { n } else { n.saturating_sub(1) };
        for k in 0..lim {
            match self.bond(c.atoms[k], c.atoms[(k + 1) % n]) {
                2 => e.push(k as i32 + 1),
                3 => y.push(k as i32 + 1),
                _ => {}
            }
        }
        (e, y)
    }
    fn sites(&self, c: &Cand, p: Option<Class>) -> Vec<i32> {
        let mut out = vec![];
        let Some(p) = p else { return out };
        for (k, &a) in c.atoms.iter().enumerate() {
            if (p.carbon() && !c.ring || p == Ketone) && self.fc[a] == Some(p) {
                out.push(k as i32 + 1)
            }
            for &(x, _) in &self.nb[a] {
                if c.atoms.contains(&x) {
                    continue;
                }
                if c.ring && p.carbon() && self.fc[x] == Some(p)
                    || p == Alcohol && self.alcohol(x)
                    || p == Amine && self.amine(x)
                {
                    out.push(k as i32 + 1)
                }
            }
        }
        out
    }
    fn cheap(&self, c: &Cand, p: Option<Class>) -> Cheap {
        let s = self.sites(c, p);
        let (e, y) = self.unsat(c);
        let mut all: Vec<i32> = e.iter().chain(&y).copied().collect();
        all.sort_unstable();
        (
            -(s.len() as i32),
            i32::from(!c.ring),
            -(c.atoms.len() as i32),
            -(all.len() as i32),
            -(e.len() as i32),
            s,
            all,
            e,
        )
    }
    fn name(&self) -> Option<String> {
        let p = self.principal();
        let mut cands = vec![];
        let r = self.ring.len();
        for s in 0..r {
            for dir in [1, r - 1] {
                cands.push(Cand {
                    atoms: (0..r).map(|k| self.ring[(s + dir * k) % r]).collect(),
                    ring: true,
                })
            }
        }
        let ok = |x: usize| {
            self.el[x] == "C"
                && !self.in_ring[x]
                && match self.fc[x] {
                    Some(Acid) => p == Some(Acid),
                    Some(Nitrile) => p == Some(Nitrile),
                    _ => true,
                }
        };
        for s in 0..self.el.len() {
            if ok(s) {
                for atoms in self.chains(&ok, s, usize::MAX) {
                    cands.push(Cand { atoms, ring: false })
                }
            }
        }
        let keys: Vec<Cheap> = cands.iter().map(|c| self.cheap(c, p)).collect();
        let best = keys.iter().min()?.clone();
        let mut top: Option<(Full, String)> = None;
        for (c, k) in cands.iter().zip(&keys) {
            if *k != best {
                continue;
            }
            let Some(found) = self.evaluate(c, p) else {
                continue;
            };
            if top.as_ref().is_none_or(|t| found.0 < t.0) {
                top = Some(found)
            }
        }
        top.map(|t| t.1)
    }
    fn order_key(pre: &[(i32, Sub)], name: &str) -> Full {
        let mut all: Vec<i32> = pre.iter().map(|x| x.0).collect();
        all.sort_unstable();
        let mut order: Vec<(String, &str, i32)> = pre
            .iter()
            .map(|(l, s)| (alpha(&s.name), s.name.as_str(), *l))
            .collect();
        order.sort();
        (
            -(pre.len() as i32),
            all,
            order.iter().map(|x| x.2).collect(),
            name.to_string(),
        )
    }
    fn evaluate(&self, c: &Cand, p: Option<Class>) -> Option<(Full, String)> {
        let d = self.decompose(c, p)?;
        let name = self.parent_name(c, p, &d)?;
        Some((Self::order_key(&d.pre, &name), name))
    }
    fn decompose(&self, c: &Cand, p: Option<Class>) -> Option<Decomp> {
        let mut d = Decomp {
            pre: vec![],
            esters: vec![],
            sites: vec![],
        };
        let mut with_n = 0;
        for (k, &a) in c.atoms.iter().enumerate() {
            let loc = k as i32 + 1;
            let own =
                p.is_some_and(|p| (p.carbon() && !c.ring || p == Ketone) && self.fc[a] == Some(p));
            if own {
                d.sites.push(loc);
                with_n += self.extras(a, None, &mut d)?;
            }
            for &(x, _) in &self.nb[a] {
                if c.atoms.contains(&x) || own && self.el[x] != "C" {
                    continue;
                }
                if let Some(p) = p {
                    if c.ring && p.carbon() && self.fc[x] == Some(p) {
                        d.sites.push(loc);
                        with_n += self.extras(x, Some(a), &mut d)?;
                        continue;
                    }
                    if p == Alcohol && self.alcohol(x) {
                        d.sites.push(loc);
                        continue;
                    }
                    if p == Amine && self.amine(x) {
                        d.sites.push(loc);
                        with_n += self.n_subs(x, a, &mut d)?;
                        continue;
                    }
                }
                d.pre.push((loc, self.sub(x, a)?));
            }
        }
        // N-locants are unambiguous only with one substituted nitrogen.
        (with_n <= 1).then_some(d)
    }
    /// Ester alkyl groups and amide N-substituents of functional carbon `f`.
    fn extras(&self, f: usize, skip: Option<usize>, d: &mut Decomp) -> Option<usize> {
        let mut n = 0;
        for &(x, _) in &self.nb[f] {
            if Some(x) == skip || self.el[x] == "C" {
                continue;
            }
            match self.fc[f] {
                Some(Ester) if self.nb[x].len() == 2 => {
                    d.esters.push(self.sub(self.other(x, f), x)?)
                }
                Some(Amide) if self.el[x] == "N" => n += self.n_subs(x, f, d)?,
                _ => {}
            }
        }
        Some(n)
    }
    fn n_subs(&self, nat: usize, from: usize, d: &mut Decomp) -> Option<usize> {
        let mut any = 0;
        for &(y, _) in &self.nb[nat] {
            if y != from {
                d.pre.push((0, self.sub(y, nat)?));
                any = 1
            }
        }
        Some(any)
    }
    fn parent_name(&self, c: &Cand, p: Option<Class>, d: &Decomp) -> Option<String> {
        let (e, y) = self.unsat(c);
        let n = c.atoms.len();
        let k = d.sites.len();
        if k > 10 {
            return None;
        }
        let p = p.filter(|_| k > 0);
        let total = k + d.pre.iter().filter(|x| x.0 != 0).count();
        let unsat = e.len() + y.len();
        let omit = if c.ring {
            total <= 1 && unsat == 0
        } else {
            n == 1 || n == 2 && total <= 1
        };
        let stem = *STEMS.get(n)?;
        let hyd = if c.ring {
            if self.benzene {
                "benzene".to_string()
            } else {
                hydride(&format!("cyclo{stem}"), &e, &y, !(unsat == 1 && total == 0))
            }
        } else {
            hydride(stem, &e, &y, n > 2)
        };
        let mut sites = d.sites.clone();
        sites.sort_unstable();
        let parent = match p {
            None => hyd,
            Some(p) if c.ring && self.benzene && k == 1 && p != Ketone => p.benzene().to_string(),
            Some(p) => {
                let w = format!(
                    "{}{}",
                    MULT[k],
                    if c.ring {
                        p.ring_suffix()
                    } else {
                        p.chain_suffix()
                    }
                );
                let base = if w.starts_with(['a', 'e', 'i', 'o', 'u']) {
                    hyd[..hyd.len() - 1].to_string()
                } else {
                    hyd
                };
                if omit || p.carbon() && !c.ring {
                    base + &w
                } else {
                    format!("{base}-{}-{w}", locs(&sites))
                }
            }
        };
        let name = prefixes(&d.pre, omit)? + &parent;
        if p != Some(Ester) {
            return Some(name);
        }
        let mut groups: Vec<(&Sub, usize)> = vec![];
        for s in &d.esters {
            match groups.iter_mut().find(|g| g.0.name == s.name) {
                Some(g) => g.1 += 1,
                None => groups.push((s, 1)),
            }
        }
        groups.sort_by_key(|g| (alpha(&g.0.name), g.0.name.clone()));
        let words: Vec<String> = groups
            .iter()
            .map(|&(s, m)| match m {
                1 => s.name.clone(),
                _ if s.parens() => format!("{}{}", MULTX[m.min(10)], s.wrapped()),
                _ => format!("{}{}", MULT[m.min(10)], s.name),
            })
            .collect();
        Some(format!("{} {name}", words.join(" ")))
    }
    fn sub(&self, x: usize, from: usize) -> Option<Sub> {
        if let Some(s) = self.cache.borrow().get(&(x, from)) {
            return s.clone();
        }
        let s = self.sub_raw(x, from);
        self.cache.borrow_mut().insert((x, from), s.clone());
        s
    }
    fn subs_except(&self, x: usize, from: usize) -> Option<Vec<Sub>> {
        self.nb[x]
            .iter()
            .filter(|e| e.0 != from)
            .map(|e| self.sub(e.0, x))
            .collect()
    }
    /// Name of the substituent rooted at `x`, attached to the parent atom `from`.
    fn sub_raw(&self, x: usize, from: usize) -> Option<Sub> {
        let o = self.bond(x, from);
        match self.el[x].as_str() {
            "F" => Sub::plain("fluoro"),
            "Cl" => Sub::plain("chloro"),
            "Br" => Sub::plain("bromo"),
            "I" => Sub::plain("iodo"),
            "O" if self.nb[x].len() == 1 => Sub::plain(if o == 2 { "oxo" } else { "hydroxy" }),
            "O" => Some(oxy(&self.sub(self.other(x, from), x)?)),
            "N" if self.q[x] == 1 => Sub::plain("nitro"),
            "N" if o == 1 => {
                let subs = self.subs_except(x, from)?;
                if subs.is_empty() {
                    Sub::plain("amino")
                } else {
                    Some(Sub {
                        name: bare(&subs)? + "amino",
                        compound: true,
                    })
                }
            }
            "C" => self.carbon_sub(x, from, o),
            _ => None,
        }
    }
    fn carbon_sub(&self, x: usize, from: usize, o: u8) -> Option<Sub> {
        if self.in_ring[x] {
            return self.ring_sub(x, from, o);
        }
        if o == 3 {
            return None;
        }
        if self.el[from] == "C" && o == 1 {
            let het = |e: &str| {
                self.nb[x]
                    .iter()
                    .map(|n| n.0)
                    .find(|&y| self.el[y] == e && self.nb[y].len() >= if e == "O" { 2 } else { 1 })
            };
            match self.fc[x] {
                Some(Acid) => return Sub::plain("carboxy"),
                Some(Nitrile) => return Sub::plain("cyano"),
                Some(Aldehyde) => return Sub::plain("formyl"),
                Some(Amide) => {
                    let n = het("N")?;
                    let subs = self.subs_except(n, x)?;
                    return if subs.is_empty() {
                        Sub::plain("carbamoyl")
                    } else {
                        Some(Sub {
                            name: bare(&subs)? + "carbamoyl",
                            compound: true,
                        })
                    };
                }
                Some(Ester) => {
                    let oo = het("O")?;
                    let alkoxy = oxy(&self.sub(self.other(oo, x), oo)?);
                    return Some(Sub {
                        name: format!("{}carbonyl", alkoxy.wrapped()),
                        compound: true,
                    });
                }
                _ => {}
            }
        }
        let ok = |y: usize| {
            self.el[y] == "C" && !self.in_ring[y] && !matches!(self.fc[y], Some(Acid | Nitrile))
        };
        let paths = self.chains(&ok, x, from);
        let cheap = |path: &Vec<usize>| {
            let (e, y) = self.unsat(&Cand {
                atoms: path.clone(),
                ring: false,
            });
            let mut all: Vec<i32> = e.iter().chain(&y).copied().collect();
            all.sort_unstable();
            (
                -(path.len() as i32),
                -(all.len() as i32),
                -(e.len() as i32),
                all,
                e,
            )
        };
        let keys: Vec<_> = paths.iter().map(cheap).collect();
        let best = keys.iter().min()?.clone();
        let mut top: Option<(Full, Sub)> = None;
        for (path, k) in paths.iter().zip(&keys) {
            if *k != best {
                continue;
            }
            let mut pre = vec![];
            for (i, &a) in path.iter().enumerate() {
                for &(y, _) in &self.nb[a] {
                    if path.contains(&y) || i == 0 && y == from {
                        continue;
                    }
                    pre.push((i as i32 + 1, self.sub(y, a)?));
                }
            }
            let key_pre = pre.clone();
            let Some(s) = self.chain_sub(x, path, pre, o) else {
                continue;
            };
            let key = Self::order_key(&key_pre, &s.name);
            if top.as_ref().is_none_or(|t| key < t.0) {
                top = Some((key, s))
            }
        }
        top.map(|t| t.1)
    }
    fn chain_sub(&self, x: usize, path: &[usize], mut pre: Vec<(i32, Sub)>, o: u8) -> Option<Sub> {
        let n = path.len();
        let (e, y) = self.unsat(&Cand {
            atoms: path.to_vec(),
            ring: false,
        });
        let stem = *STEMS.get(n)?;
        let oxo = pre.iter().position(|(l, s)| *l == 1 && s.name == "oxo");
        let mut acyl = o == 1 && oxo.is_some();
        if acyl && n == 1 {
            let ring_nb = self.nb[x].iter().any(|e| self.in_ring[e.0]);
            let rest: Vec<_> = pre.iter().filter(|(_, s)| s.name != "oxo").collect();
            match rest.as_slice() {
                [] => return Sub::plain("formyl"),
                [(_, s)] if ring_nb && self.benzene && s.name.ends_with("phenyl") => {
                    return Some(Sub {
                        name: format!("{}benzoyl", &s.name[..s.name.len() - 6]),
                        compound: s.name != "phenyl",
                    })
                }
                [(_, s)] if ring_nb => {
                    return Some(Sub {
                        name: format!("{}carbonyl", s.wrapped()),
                        compound: true,
                    })
                }
                _ => acyl = false,
            }
        }
        if acyl {
            pre.remove(oxo?);
        }
        let core = (!e.is_empty() || !y.is_empty()).then(|| hydride(stem, &e, &y, n > 2));
        let show = n > 2;
        let mut base = match (acyl, &core) {
            (true, None) if n == 2 && pre.is_empty() => return Sub::plain("acetyl"),
            (true, None) => format!("{stem}anoyl"),
            (true, Some(h)) => format!("{}oyl", &h[..h.len() - 1]),
            (false, None) => format!("{stem}yl"),
            (false, Some(h)) if show => format!("{}-1-yl", &h[..h.len() - 1]),
            (false, Some(h)) => format!("{}yl", &h[..h.len() - 1]),
        };
        if o == 2 {
            base += "idene"
        }
        let name = prefixes(&pre, n == 1)? + &base;
        Some(match retained(&name) {
            Some(r) => Sub {
                name: r.into(),
                compound: false,
            },
            None => Sub {
                name,
                compound: !pre.is_empty(),
            },
        })
    }
    fn ring_sub(&self, x: usize, from: usize, o: u8) -> Option<Sub> {
        let r = self.ring.len();
        let pos = self.ring.iter().position(|&a| a == x)?;
        let stem = *STEMS.get(r)?;
        if o == 3 || o == 2 && self.benzene {
            return None;
        }
        let mut top: Option<(RingKey, Sub)> = None;
        for dir in [1, r - 1] {
            let c = Cand {
                atoms: (0..r).map(|k| self.ring[(pos + dir * k) % r]).collect(),
                ring: true,
            };
            let (e, y) = self.unsat(&c);
            let mut pre = vec![];
            for (k, &a) in c.atoms.iter().enumerate() {
                for &(z, _) in &self.nb[a] {
                    if self.in_ring[z] || k == 0 && z == from {
                        continue;
                    }
                    pre.push((k as i32 + 1, self.sub(z, a)?));
                }
            }
            let mut base = if self.benzene {
                "phenyl".to_string()
            } else if e.is_empty() && y.is_empty() {
                format!("cyclo{stem}yl")
            } else {
                let h = hydride(&format!("cyclo{stem}"), &e, &y, true);
                format!("{}-1-yl", &h[..h.len() - 1])
            };
            if o == 2 {
                base += "idene"
            }
            let name = prefixes(&pre, false)? + &base;
            let mut all: Vec<i32> = e.iter().chain(&y).copied().collect();
            all.sort_unstable();
            let key = (all, e, Self::order_key(&pre, &name));
            if top.as_ref().is_none_or(|t| key < t.0) {
                top = Some((
                    key,
                    Sub {
                        name,
                        compound: !pre.is_empty(),
                    },
                ))
            }
        }
        top.map(|t| t.1)
    }
}

/// Systematic name of a single acyclic or monocyclic structure, or None when the
/// structure is outside the supported subset.
/// Results are memoized because the Analyze panel asks again every frame.
pub fn name(d: &Doc) -> Option<String> {
    if crate::query::has_query(d) {
        return None;
    }
    let d = &*crate::aromatic::whole_orders(d);
    thread_local! {
        static MEMO: RefCell<HashMap<String, Option<String>>> = RefCell::default();
    }
    let mut key = String::new();
    for a in &d.atoms {
        key += &format!("{}{:?}{}{:?}{:?};", a.e, a.fixed_h, a.q, a.radical, a.isotope);
    }
    for b in &d.bonds {
        key += &format!("{}-{}-{};", b.0, b.1, b.2);
    }
    if let Some(hit) = MEMO.with(|m| m.borrow().get(&key).cloned()) {
        return hit;
    }
    let out = Mol::new(d).and_then(|m| m.name());
    MEMO.with(|m| {
        let mut m = m.borrow_mut();
        if m.len() > 256 {
            m.clear()
        }
        m.insert(key, out.clone());
    });
    out
}

// ---------------------------------------------------------------- name to structure

#[derive(Clone, Debug)]
enum Base {
    Atom(&'static str, u8),
    Nitro,
    Cyano,
    Carboxy,
    Formyl,
    Amino,
    Carbamoyl,
    Oxy(Box<Tree>),
    OxyCarbonyl(Box<Tree>),
    Carbonyl(Box<Tree>),
    Chain {
        n: usize,
        enes: Vec<usize>,
        ynes: Vec<usize>,
        at: usize,
        double: bool,
        acyl: bool,
    },
    Ring {
        n: usize,
        benzene: bool,
        enes: Vec<usize>,
        double: bool,
    },
}
#[derive(Clone, Debug)]
struct Tree {
    base: Base,
    /// (locant, substituent); locant 0 is N.
    subs: Vec<(usize, Tree)>,
}
impl Tree {
    fn leaf(base: Base) -> Tree {
        Tree { base, subs: vec![] }
    }
    fn chain(n: usize, enes: Vec<usize>, subs: Vec<(usize, Tree)>) -> Tree {
        Tree {
            base: Base::Chain {
                n,
                enes,
                ynes: vec![],
                at: 1,
                double: false,
                acyl: false,
            },
            subs,
        }
    }
    fn phenyl() -> Tree {
        Tree::leaf(Base::Ring {
            n: 6,
            benzene: true,
            enes: vec![],
            double: false,
        })
    }
    /// Prefixes of an alkoxy, alkoxycarbonyl or aroyl group belong to its inner group.
    fn attach(&mut self, pre: Vec<(usize, Tree)>) {
        match &mut self.base {
            Base::Oxy(i) | Base::OxyCarbonyl(i) | Base::Carbonyl(i) => i.attach(pre),
            _ => self.subs.extend(pre),
        }
    }
}
/// Locant of a prefix written without locants: the first atom with room for it.
const ANY: usize = usize::MAX;
struct Spec {
    n: usize,
    ring: bool,
    benzene: bool,
    enes: Vec<usize>,
    ynes: Vec<usize>,
    suffix: Option<(Class, Vec<usize>)>,
}

/// Comma-separated locants; "n" (N) is returned as 0.
fn locants(s: &str) -> Option<(Vec<usize>, &str)> {
    let mut out = vec![];
    let mut rest = s;
    loop {
        let (v, r) = if let Some(r) = rest.strip_prefix('n').filter(|r| r.starts_with([',', '-'])) {
            (0, r)
        } else {
            let k = rest
                .find(|c: char| !c.is_ascii_digit())
                .unwrap_or(rest.len());
            if k == 0 || k > 3 {
                return None;
            }
            let v: usize = rest[..k].parse().ok()?;
            if v == 0 {
                return None;
            }
            (v, &rest[k..])
        };
        out.push(v);
        match r.strip_prefix(',') {
            Some(r2) => rest = r2,
            None => return Some((out, r)),
        }
    }
}
/// "-2,4-di" + word, e.g. "-1,3-dien".
fn block<'a>(x: &'a str, word: &str) -> Option<(Vec<usize>, &'a str)> {
    let (l, y) = locants(x.strip_prefix('-')?)?;
    let y = y.strip_prefix('-')?;
    if l.contains(&0) || l.len() > 10 {
        return None;
    }
    let y = y.strip_prefix(MULT[l.len()])?;
    Some((l, y.strip_prefix(word)?))
}
/// Alternative readings of the unsaturation part after a stem.
fn unsat(r: &str) -> Vec<(Vec<usize>, Vec<usize>, &str)> {
    let mut out = vec![(vec![], vec![], r)];
    if let Some(x) = r.strip_prefix("an") {
        out.push((vec![], vec![], x))
    }
    for a in ["", "a"] {
        let Some(x) = r.strip_prefix(a) else { continue };
        if let Some((e, y)) = block(x, "en") {
            out.push((e.clone(), vec![], y));
            if let Some((t, z)) = block(y, "yn") {
                out.push((e, t, z))
            }
        }
        if let Some((t, y)) = block(x, "yn") {
            out.push((vec![], t, y))
        }
        if a.is_empty() {
            if let Some(y) = x.strip_prefix("en") {
                out.push((vec![1], vec![], y))
            }
            if let Some(y) = x.strip_prefix("yn") {
                out.push((vec![], vec![1], y))
            }
        }
    }
    out
}
fn valid_unsat(n: usize, ring: bool, e: &[usize], y: &[usize]) -> bool {
    e.iter()
        .chain(y)
        .all(|&l| l >= 1 && (l < n || ring && l == n))
}
fn close(s: &str) -> Option<usize> {
    let mut depth = 0;
    for (i, c) in s.char_indices() {
        match c {
            '(' => depth += 1,
            ')' => {
                depth -= 1;
                if depth == 0 {
                    return Some(i);
                }
            }
            _ => {}
        }
    }
    None
}
/// Suffix part after the parent hydride ("e", "-2-ol", "dioic acid" ...).
fn ending(r: &str, n: usize, ring: bool) -> Option<Option<(Class, Vec<usize>)>> {
    if r == "e" {
        return Some(None);
    }
    let r = r.strip_prefix('e').unwrap_or(r);
    let (given, r) = match r.strip_prefix('-') {
        Some(x) => {
            let (l, y) = locants(x)?;
            (Some(l), y.strip_prefix('-')?)
        }
        None => (None, r),
    };
    for m in (1..=10).rev() {
        let Some(w) = r.strip_prefix(MULT[m]) else {
            continue;
        };
        let found = CLASSES.into_iter().find(|c| {
            w == if ring && c.carbon() {
                c.ring_suffix()
            } else {
                c.chain_suffix()
            }
        });
        let Some(c) = found else { continue };
        let at = match given.clone() {
            Some(l) => {
                if l.len() != m || l.iter().any(|&x| x == 0 || x > n) {
                    return None;
                }
                l
            }
            None if c.carbon() && !ring => match m {
                1 => vec![1],
                2 if n > 1 => vec![1, n],
                _ => return None,
            },
            None => match m {
                1 => vec![1],
                2 if n == 2 => vec![1, 2],
                _ => return None,
            },
        };
        if c.carbon() && !ring && at.iter().any(|&l| l != 1 && l != n) {
            return None;
        }
        return Some(Some((c, at)));
    }
    None
}

#[derive(Default)]
struct Mg {
    el: Vec<&'static str>,
    q: Vec<i32>,
    bonds: Vec<(usize, usize, u8)>,
}
impl Mg {
    fn add(&mut self, e: &'static str) -> usize {
        self.el.push(e);
        self.q.push(0);
        self.el.len() - 1
    }
    fn bond(&mut self, a: usize, b: usize, o: u8) {
        self.bonds.push((a, b, o))
    }
    fn hang(&mut self, at: usize, e: &'static str, o: u8) -> usize {
        let x = self.add(e);
        self.bond(at, x, o);
        x
    }
    /// Remaining bonding capacity of atom `a`.
    fn free(&self, a: usize) -> i32 {
        let cap = match self.el[a] {
            "C" => 4,
            "N" => 3 + self.q[a],
            "O" => 2 + self.q[a],
            _ => 1,
        };
        cap - self
            .bonds
            .iter()
            .filter(|b| b.0 == a || b.1 == a)
            .map(|b| b.2 as i32)
            .sum::<i32>()
    }
    /// Atom for locant `l` of a skeleton; unspecified locants take the first free atom.
    fn target(&self, skel: &[usize], l: usize, o: u8) -> Option<usize> {
        if l == ANY {
            skel.iter().copied().find(|&a| self.free(a) >= o as i32)
        } else {
            skel.get(l.checked_sub(1)?).copied()
        }
    }
    fn set(&mut self, a: usize, b: usize, o: u8) -> Option<()> {
        let bd = self
            .bonds
            .iter_mut()
            .find(|x| x.0 == a && x.1 == b || x.0 == b && x.1 == a)?;
        if bd.2 != 1 {
            return None;
        }
        bd.2 = o;
        Some(())
    }
    fn skeleton(
        &mut self,
        n: usize,
        ring: bool,
        benzene: bool,
        enes: &[usize],
        ynes: &[usize],
    ) -> Option<Vec<usize>> {
        if n == 0 || n > 30 || ring && n < 3 || !valid_unsat(n, ring, enes, ynes) {
            return None;
        }
        let s: Vec<usize> = (0..n).map(|_| self.add("C")).collect();
        for k in 1..n {
            self.bond(s[k - 1], s[k], 1)
        }
        if ring {
            self.bond(s[n - 1], s[0], 1)
        }
        if benzene {
            for k in [0, 2, 4] {
                self.set(s[k], s[k + 1], 2)?
            }
        }
        for (&l, o) in enes
            .iter()
            .map(|l| (l, 2))
            .chain(ynes.iter().map(|l| (l, 3)))
        {
            self.set(s[l - 1], s[l % n], o)?
        }
        Some(s)
    }
    /// Adds a suffix group to carbon `at`; records the amide/amine N and ester O atoms.
    fn group(&mut self, at: usize, c: Class, n_atom: &mut Option<usize>, ester_o: &mut Vec<usize>) {
        match c {
            Acid => {
                self.hang(at, "O", 2);
                self.hang(at, "O", 1);
            }
            Ester => {
                self.hang(at, "O", 2);
                ester_o.push(self.hang(at, "O", 1));
            }
            Amide => {
                self.hang(at, "O", 2);
                let n = self.hang(at, "N", 1);
                n_atom.get_or_insert(n);
            }
            Nitrile => {
                self.hang(at, "N", 3);
            }
            Aldehyde | Ketone => {
                self.hang(at, "O", 2);
            }
            Alcohol => {
                self.hang(at, "O", 1);
            }
            Amine => {
                let n = self.hang(at, "N", 1);
                n_atom.get_or_insert(n);
            }
        }
    }
    /// Builds a substituent; returns its attachment atom and bond order.
    fn tree(&mut self, t: &Tree) -> Option<(usize, u8)> {
        let mut skel = vec![];
        let mut n_atom = None;
        let (root, order) = match &t.base {
            Base::Atom(e, o) => (self.add(e), *o),
            Base::Nitro => {
                let n = self.add("N");
                self.q[n] = 1;
                self.hang(n, "O", 2);
                let o = self.hang(n, "O", 1);
                self.q[o] = -1;
                (n, 1)
            }
            Base::Cyano => {
                let c = self.add("C");
                self.hang(c, "N", 3);
                (c, 1)
            }
            Base::Carboxy => {
                let c = self.add("C");
                self.group(c, Acid, &mut None, &mut vec![]);
                (c, 1)
            }
            Base::Formyl => {
                let c = self.add("C");
                self.hang(c, "O", 2);
                (c, 1)
            }
            Base::Amino => {
                let n = self.add("N");
                n_atom = Some(n);
                (n, 1)
            }
            Base::Carbamoyl => {
                let c = self.add("C");
                self.group(c, Amide, &mut n_atom, &mut vec![]);
                (c, 1)
            }
            Base::Oxy(i) => {
                let o = self.add("O");
                let (r, k) = self.tree(i)?;
                if k != 1 {
                    return None;
                }
                self.bond(o, r, 1);
                (o, 1)
            }
            Base::OxyCarbonyl(i) => {
                let c = self.add("C");
                self.hang(c, "O", 2);
                let o = self.hang(c, "O", 1);
                let (r, k) = self.tree(i)?;
                if k != 1 {
                    return None;
                }
                self.bond(o, r, 1);
                (c, 1)
            }
            Base::Carbonyl(i) => {
                let c = self.add("C");
                self.hang(c, "O", 2);
                let (r, k) = self.tree(i)?;
                if k != 1 {
                    return None;
                }
                self.bond(c, r, 1);
                (c, 1)
            }
            Base::Chain {
                n,
                enes,
                ynes,
                at,
                double,
                acyl,
            } => {
                skel = self.skeleton(*n, false, false, enes, ynes)?;
                if *acyl {
                    self.hang(skel[0], "O", 2);
                }
                (*skel.get(at.checked_sub(1)?)?, if *double { 2 } else { 1 })
            }
            Base::Ring {
                n,
                benzene,
                enes,
                double,
            } => {
                skel = self.skeleton(*n, true, *benzene, enes, &[])?;
                (skel[0], if *double { 2 } else { 1 })
            }
        };
        for (l, s) in &t.subs {
            let (r, o) = self.tree(s)?;
            let target = match n_atom {
                Some(n) if *l <= 1 || *l == ANY => n,
                Some(_) => return None,
                None => self.target(&skel, *l, o)?,
            };
            self.bond(target, r, o);
        }
        Some((root, order))
    }
    fn smiles(&self) -> Option<String> {
        let mut d = Doc::default();
        for (i, e) in self.el.iter().enumerate() {
            let k = d.add(eframe::egui::vec2(i as f32 * L, 0.), e);
            d.atoms[k].q = self.q[i];
        }
        for &(a, b, o) in &self.bonds {
            if a == b || d.find(a, b).is_some() {
                return None;
            }
            d.link(a, b, o)
        }
        let v = d.valences();
        if (0..d.atoms.len()).any(|i| d.hydrogens(i, v[i]) < 0) {
            return None;
        }
        d.smiles().ok()
    }
}

const PREFIX_MULTS: [(usize, &str); 12] = [
    (4, "tetrakis"),
    (3, "tris"),
    (2, "bis"),
    (10, "deca"),
    (9, "nona"),
    (8, "octa"),
    (7, "hepta"),
    (6, "hexa"),
    (5, "penta"),
    (4, "tetra"),
    (3, "tri"),
    (2, "di"),
];

struct Parser {
    budget: Cell<u32>,
}
type Items<'a> = Vec<(Vec<(usize, Tree)>, &'a str)>;
impl Parser {
    fn tick(&self) -> bool {
        let b = self.budget.get();
        self.budget.set(b.saturating_sub(1));
        b > 0
    }
    /// Prefixes followed by a terminal (parent or substituent base) covering the rest.
    fn prefixed<T>(
        &self,
        s: &str,
        term: &dyn Fn(&Self, &str) -> Option<T>,
    ) -> Option<(Vec<(usize, Tree)>, T)> {
        if !self.tick() {
            return None;
        }
        if let Some(t) = term(self, s) {
            return Some((vec![], t));
        }
        for (items, rest) in self.items(s) {
            let rest = rest.strip_prefix('-').unwrap_or(rest);
            if rest.is_empty() {
                continue;
            }
            if let Some((more, t)) = self.prefixed(rest, term) {
                let mut all = items;
                all.extend(more);
                return Some((all, t));
            }
        }
        None
    }
    /// One prefix item: optional locants, optional multiplier, substituent.
    fn items<'a>(&self, s: &'a str) -> Items<'a> {
        let mut out = vec![];
        let (given, r1) = match locants(s).and_then(|(l, r)| Some((l, r.strip_prefix('-')?))) {
            Some((l, r)) => (Some(l), r),
            None => (None, s),
        };
        let mut mults = vec![];
        if given.is_none() {
            mults.push((1, ""))
        }
        mults.extend(PREFIX_MULTS);
        if given.is_some() {
            mults.push((1, ""))
        }
        for (m, w) in mults {
            if given.as_ref().is_some_and(|l| l.len() != m) {
                continue;
            }
            let Some(r2) = r1.strip_prefix(w) else {
                continue;
            };
            let paren = w.ends_with('s');
            if paren && !r2.starts_with('(') {
                continue;
            }
            let r2 = if m > 1 && !paren {
                r2.strip_prefix('-').unwrap_or(r2)
            } else {
                r2
            };
            for (t, rest) in self.bases(r2) {
                let l = given.clone().unwrap_or_else(|| vec![ANY; m]);
                out.push((l.into_iter().map(|x| (x, t.clone())).collect(), rest));
            }
        }
        out
    }
    fn bases<'a>(&self, s: &'a str) -> Vec<(Tree, &'a str)> {
        if s.starts_with('(') {
            let Some(j) = close(s) else { return vec![] };
            return self
                .sub_full(&s[1..j])
                .map(|t| (t, &s[j + 1..]))
                .into_iter()
                .collect();
        }
        (1..=s.len().min(40))
            .rev()
            .filter_map(|k| self.simple(&s[..k]).map(|t| (t, &s[k..])))
            .collect()
    }
    fn sub_full(&self, s: &str) -> Option<Tree> {
        let (pre, mut base) = self.prefixed(s, &|p: &Self, t: &str| p.simple(t))?;
        base.attach(pre);
        Some(base)
    }
    fn wrapped(&self, t: &str) -> Option<Tree> {
        if t.starts_with('(') && close(t) == Some(t.len() - 1) {
            self.sub_full(&t[1..t.len() - 1])
        } else {
            self.simple(t)
        }
    }
    /// A substituent name without prefixes of its own.
    fn simple(&self, s: &str) -> Option<Tree> {
        if s.is_empty() || !self.tick() {
            return None;
        }
        let methyl = || Tree::chain(1, vec![], vec![]);
        let t = match s {
            "fluoro" => Tree::leaf(Base::Atom("F", 1)),
            "chloro" => Tree::leaf(Base::Atom("Cl", 1)),
            "bromo" => Tree::leaf(Base::Atom("Br", 1)),
            "iodo" => Tree::leaf(Base::Atom("I", 1)),
            "hydroxy" => Tree::leaf(Base::Atom("O", 1)),
            "oxo" => Tree::leaf(Base::Atom("O", 2)),
            "nitro" => Tree::leaf(Base::Nitro),
            "cyano" => Tree::leaf(Base::Cyano),
            "carboxy" => Tree::leaf(Base::Carboxy),
            "formyl" => Tree::leaf(Base::Formyl),
            "amino" => Tree::leaf(Base::Amino),
            "carbamoyl" => Tree::leaf(Base::Carbamoyl),
            "phenyl" => Tree::phenyl(),
            "benzyl" => Tree::chain(1, vec![], vec![(1, Tree::phenyl())]),
            "vinyl" => Tree::chain(2, vec![1], vec![]),
            "allyl" => Tree::chain(3, vec![2], vec![]),
            "isopropyl" => Tree::chain(2, vec![], vec![(1, methyl())]),
            "isobutyl" => Tree::chain(3, vec![], vec![(2, methyl())]),
            "sec-butyl" => Tree::chain(3, vec![], vec![(1, methyl())]),
            "tert-butyl" => Tree::chain(2, vec![], vec![(1, methyl()), (1, methyl())]),
            "acetyl" => Tree::leaf(Base::Chain {
                n: 2,
                enes: vec![],
                ynes: vec![],
                at: 1,
                double: false,
                acyl: true,
            }),
            "benzoyl" => Tree::leaf(Base::Carbonyl(Box::new(Tree::phenyl()))),
            _ => {
                if let Some(t) = s.strip_suffix("carbonyl").filter(|t| !t.is_empty()) {
                    if let Some(inner) = self.wrapped(t) {
                        return Some(Tree::leaf(match inner.base {
                            Base::Oxy(i) if inner.subs.is_empty() => Base::OxyCarbonyl(i),
                            _ => Base::Carbonyl(Box::new(inner)),
                        }));
                    }
                }
                if let Some(t) = s.strip_suffix("oxy").filter(|t| !t.is_empty()) {
                    let inner = self.simple(&format!("{t}yl")).or_else(|| self.wrapped(t));
                    if let Some(inner) = inner {
                        return Some(Tree::leaf(Base::Oxy(Box::new(inner))));
                    }
                }
                return self.alkyl(s);
            }
        };
        Some(t)
    }
    /// Alkyl, alkenyl, alkylidene, acyl and cycloalkyl names.
    fn alkyl(&self, s: &str) -> Option<Tree> {
        let (cyc, body) = match s.strip_prefix("cyclo") {
            Some(b) => (true, b),
            None => (false, s),
        };
        for n in (1..STEMS.len()).rev() {
            let Some(r) = body.strip_prefix(STEMS[n]) else {
                continue;
            };
            if cyc && n < 3 {
                continue;
            }
            for (enes, ynes, r2) in unsat(r) {
                if !valid_unsat(n, cyc, &enes, &ynes) || cyc && !ynes.is_empty() {
                    continue;
                }
                let (at, end) = match r2.strip_prefix('-') {
                    Some(x) => match locants(x) {
                        Some((l, y)) if l.len() == 1 && l[0] > 0 => match y.strip_prefix('-') {
                            Some(y) => (l[0], y),
                            None => continue,
                        },
                        _ => continue,
                    },
                    None => (1, r2),
                };
                let (double, acyl) = match end {
                    "yl" => (false, false),
                    "ylidene" => (true, false),
                    "oyl" if !cyc && at == 1 => (false, true),
                    _ => continue,
                };
                if at > n || cyc && at != 1 {
                    continue;
                }
                let base = if cyc {
                    Base::Ring {
                        n,
                        benzene: false,
                        enes,
                        double,
                    }
                } else {
                    Base::Chain {
                        n,
                        enes,
                        ynes,
                        at,
                        double,
                        acyl,
                    }
                };
                return Some(Tree::leaf(base));
            }
        }
        None
    }
    fn parent(&self, s: &str) -> Option<Spec> {
        if !self.tick() {
            return None;
        }
        let benz = |suffix| {
            Some(Spec {
                n: 6,
                ring: true,
                benzene: true,
                enes: vec![],
                ynes: vec![],
                suffix,
            })
        };
        if let Some(c) = CLASSES.into_iter().find(|c| c.benzene() == s) {
            return benz(Some((c, vec![1])));
        }
        if let Some(r) = s.strip_prefix("benzene") {
            if r.is_empty() {
                return benz(None);
            }
            if let Some(sfx) = ending(r, 6, true) {
                return benz(sfx);
            }
        }
        let (cyc, body) = match s.strip_prefix("cyclo") {
            Some(b) => (true, b),
            None => (false, s),
        };
        for n in (1..STEMS.len()).rev() {
            let Some(r) = body.strip_prefix(STEMS[n]) else {
                continue;
            };
            if cyc && n < 3 {
                continue;
            }
            for (enes, ynes, r2) in unsat(r) {
                if !valid_unsat(n, cyc, &enes, &ynes) {
                    continue;
                }
                if let Some(suffix) = ending(r2, n, cyc) {
                    return Some(Spec {
                        n,
                        ring: cyc,
                        benzene: false,
                        enes,
                        ynes,
                        suffix,
                    });
                }
            }
        }
        None
    }
    fn ester_word(&self, w: &str) -> Option<Vec<Tree>> {
        if let Some(t) = self.sub_full(w) {
            return Some(vec![t]);
        }
        for (m, mw) in PREFIX_MULTS {
            if let Some(t) = w.strip_prefix(mw).and_then(|r| self.wrapped(r)) {
                return Some(vec![t; m]);
            }
        }
        None
    }
    fn build(&self, s: &str) -> Option<Mg> {
        let words: Vec<&str> = s.split(' ').collect();
        let (alkyls, main) = match words.as_slice() {
            [w] => (&[][..], w.to_string()),
            [w, "acid"] => (&[][..], format!("{w} acid")),
            [rest @ .., last] => (rest, last.to_string()),
            [] => return None,
        };
        let (pre, spec) = self.prefixed(&main, &|p: &Self, t: &str| p.parent(t))?;
        let mut rs = vec![];
        for w in alkyls {
            rs.extend(self.ester_word(w)?)
        }
        let mut mg = Mg::default();
        let skel = mg.skeleton(spec.n, spec.ring, spec.benzene, &spec.enes, &spec.ynes)?;
        let (mut n_atom, mut ester_o) = (None, vec![]);
        if let Some((c, at)) = &spec.suffix {
            for &l in at {
                let a = *skel.get(l.checked_sub(1)?)?;
                let target = if spec.ring && c.carbon() {
                    mg.hang(a, "C", 1)
                } else {
                    a
                };
                mg.group(target, *c, &mut n_atom, &mut ester_o);
            }
        }
        if rs.len() != ester_o.len() {
            return None;
        }
        for (l, t) in &pre {
            let (r, o) = mg.tree(t)?;
            let target = if *l == 0 {
                n_atom?
            } else {
                mg.target(&skel, *l, o)?
            };
            mg.bond(target, r, o);
        }
        for (&o, t) in ester_o.iter().zip(&rs) {
            let (r, k) = mg.tree(t)?;
            if k != 1 {
                return None;
            }
            mg.bond(o, r, 1);
        }
        Some(mg)
    }
}
fn normalize(name: &str) -> Option<String> {
    let s: String = name
        .trim()
        .to_lowercase()
        .chars()
        .map(|c| match c {
            '[' | '{' => '(',
            ']' | '}' => ')',
            c => c,
        })
        .collect();
    if s.is_empty() || s.len() > 200 || !s.is_ascii() {
        return None;
    }
    let mut s = s.split_whitespace().collect::<Vec<_>>().join(" ");
    for (a, b) in [
        ("acetic acid", "ethanoic acid"),
        ("formic acid", "methanoic acid"),
        ("acetate", "ethanoate"),
        ("formate", "methanoate"),
        ("acetamide", "ethanamide"),
        ("acetonitrile", "ethanenitrile"),
        ("acetaldehyde", "ethanal"),
    ] {
        if let Some(head) = s.strip_suffix(a) {
            s = format!("{head}{b}")
        }
    }
    Some(s)
}
/// SMILES for a systematic name in the supported subset.
pub fn parse(name: &str) -> Option<String> {
    let s = normalize(name)?;
    let p = Parser {
        budget: Cell::new(200_000),
    };
    p.build(&s)?.smiles()
}
