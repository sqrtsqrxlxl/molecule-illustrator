//! Systematic substitutive nomenclature for organic compounds made of C, H,
//! N, O, S, P, Si, B and halogens: chains, monocycles, fused and heterocyclic
//! parents with retained names (naphthalene, indole, pyridine …), von Baeyer
//! and spiro ring systems (see `crate::ringsys`), with CIP stereodescriptors
//! and rac-/rel- prefixes from enhanced stereo.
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
pub(crate) const MULT: [&str; 11] = [
    "", "", "di", "tri", "tetra", "penta", "hexa", "hepta", "octa", "nona", "deca",
];
pub(crate) const MULTX: [&str; 11] = [
    "", "", "bis", "tris", "tetrakis", "pentakis", "hexakis", "heptakis", "octakis", "nonakis",
    "decakis",
];

/// Characteristic groups that can be cited as suffixes, in decreasing seniority
/// (anions, then cations, then neutral groups; R5-2 adds the ions, acyl
/// halides, carbamates, ureas, guanidines and imines).
#[derive(Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Debug)]
enum Class {
    Carboxylate,
    Sulfonate,
    Olate,
    Aminium,
    Acid,
    SulfonicAcid,
    Ester,
    /// Carbamic acid or carbamate ester (functional parent "carbamate").
    Carbamate,
    AcylHalide,
    Amide,
    /// Urea and guanidine carbons are named as functional parents.
    Urea,
    Guanidine,
    Sulfonamide,
    Nitrile,
    Aldehyde,
    Ketone,
    Alcohol,
    Thiol,
    Amine,
    Imine,
}
use Class::*;
/// Classes whose suffix the name parser reads ("…ol", "…aminium").
const CLASSES: [Class; 15] = [
    Acid, SulfonicAcid, Ester, Amide, Sulfonamide, Nitrile, Aldehyde, Ketone, Alcohol, Thiol, Amine, Sulfonate,
    Olate, Aminium, Imine,
];
impl Class {
    /// The suffix includes the functional carbon atom, which ends a chain.
    fn carbon(self) -> bool {
        matches!(self, Acid | Ester | Amide | Nitrile | Aldehyde | Carboxylate | AcylHalide)
    }
    /// Groups on a carbon atom of the parent itself (=O, =N–).
    fn on_skeleton(self) -> bool {
        matches!(self, Ketone | Imine)
    }
    fn chain_suffix(self) -> &'static str {
        match self {
            Acid => "oic acid",
            Ester | Carboxylate => "oate",
            Amide => "amide",
            Nitrile => "nitrile",
            Aldehyde => "al",
            Ketone => "one",
            Alcohol => "ol",
            Amine => "amine",
            SulfonicAcid => "sulfonic acid",
            Sulfonamide => "sulfonamide",
            Thiol => "thiol",
            Sulfonate => "sulfonate",
            Olate => "olate",
            Aminium => "aminium",
            AcylHalide => "oyl",
            Imine => "imine",
            Carbamate => "carbamate",
            Urea => "urea",
            Guanidine => "guanidine",
        }
    }
    fn ring_suffix(self) -> &'static str {
        match self {
            Acid => "carboxylic acid",
            Ester | Carboxylate => "carboxylate",
            Amide => "carboxamide",
            Nitrile => "carbonitrile",
            Aldehyde => "carbaldehyde",
            AcylHalide => "carbonyl",
            c => c.chain_suffix(),
        }
    }
    /// Retained names for benzene carrying one such group.
    fn benzene(self) -> &'static str {
        match self {
            Acid => "benzoic acid",
            Ester | Carboxylate => "benzoate",
            Amide => "benzamide",
            Nitrile => "benzonitrile",
            Aldehyde => "benzaldehyde",
            Ketone | Imine | Carbamate | Urea | Guanidine => "",
            Alcohol => "phenol",
            Amine => "aniline",
            SulfonicAcid => "benzenesulfonic acid",
            Sulfonamide => "benzenesulfonamide",
            Thiol => "benzenethiol",
            Sulfonate => "benzenesulfonate",
            Olate => "phenolate",
            Aminium => "anilinium",
            AcylHalide => "benzoyl",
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
    locs_l(l, &|k| (k + 1).to_string())
}
fn locs_l(l: &[i32], label: &dyn Fn(usize) -> String) -> String {
    l.iter()
        .map(|&x| if x == 0 { "N".into() } else { label(x as usize - 1) })
        .collect::<Vec<_>>()
        .join(",")
}
/// Prefix part of a name such as "3-ethyl-2-methyl". Locant 0 stands for N.
fn prefixes(pre: &[(i32, Sub)], omit: bool) -> Option<String> {
    prefixes_l(pre, omit, &|k| (k + 1).to_string())
}
/// Prefixes followed by a parent; a hyphen separates them when the parent
/// starts with a locant ("1-methyl-1H-indole").
fn join(pre: String, parent: &str) -> String {
    if !pre.is_empty() && parent.starts_with(|c: char| c.is_ascii_digit()) {
        format!("{pre}-{parent}")
    } else {
        pre + parent
    }
}
/// Prefixes with locant labels of a fused numbering (4a, 8a …).
fn prefixes_l(pre: &[(i32, Sub)], omit: bool, label: &dyn Fn(usize) -> String) -> Option<String> {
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
            out += &format!("{}-{body}", locs_l(&l, label));
        } else {
            out += &body
        }
    }
    Some(out)
}
/// Substituents on a nitrogen or other central atom, cited without
/// locants: "dimethyl", "ethyl(methyl)", "tert-butyl(dimethyl)".
fn bare(subs: &[Sub]) -> Option<String> {
    let mut groups: Vec<(&Sub, usize)> = vec![];
    for s in subs {
        match groups.iter_mut().find(|g| g.0.name == s.name) {
            Some(g) => g.1 += 1,
            None => groups.push((s, 1)),
        }
    }
    groups.sort_by(|a, b| (alpha(&a.0.name), &a.0.name).cmp(&(alpha(&b.0.name), &b.0.name)));
    let mut out = String::new();
    for (k, (s, m)) in groups.iter().enumerate() {
        if *m > 10 {
            return None;
        }
        let w = if s.parens() {
            format!("{}{}", MULTX[*m], s.wrapped())
        } else {
            format!("{}{}", MULT[*m], s.name)
        };
        if k == 0 || w.starts_with('(') {
            out += &w
        } else {
            out += &format!("({w})")
        }
    }
    (!out.is_empty()).then_some(out)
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
/// A substituent written in front of a word without a hyphen
/// ("tert-butylperoxy", "(4-methoxyphenyl)magnesium").
fn glue(s: &Sub) -> String {
    if s.compound || s.name.contains(|c: char| c.is_ascii_digit() || matches!(c, ',' | '(' | ' ')) {
        format!("({})", s.name)
    } else {
        s.name.clone()
    }
}
const SUP: [char; 10] = ['⁰', '¹', '²', '³', '⁴', '⁵', '⁶', '⁷', '⁸', '⁹'];
const SUBS: [char; 10] = ['₀', '₁', '₂', '₃', '₄', '₅', '₆', '₇', '₈', '₉'];
fn digits(n: usize, set: &[char; 10]) -> String {
    n.to_string().bytes().map(|b| set[(b - b'0') as usize]).collect()
}
/// Nuclide symbol with a count, "²H₃" or "¹³C".
fn nuclide(el: &str, mass: u16, count: usize) -> String {
    let n = if count > 1 { digits(count, &SUBS) } else { String::new() };
    format!("{}{el}{n}", digits(mass as usize, &SUP))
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

/// A ring system of the structure.
struct Sys {
    /// Atoms; for a monocyclic carbocycle in ring order.
    atoms: Vec<usize>,
    /// Monocyclic carbocycle named "cyclo…" or "benzene".
    mono: bool,
    benzene: bool,
    /// Allowed numberings of other systems.
    nums: Vec<crate::ringsys::Numbering>,
    /// Seniority among ring parents: nitrogen, any heteroatom, rings, atoms.
    rank: (i32, i32, i32, i32),
}

struct Mol {
    el: Vec<String>,
    q: Vec<i32>,
    h: Vec<i32>,
    nb: Vec<Vec<(usize, u8)>>,
    in_ring: Vec<bool>,
    sys: Vec<Sys>,
    sys_of: Vec<usize>,
    fc: Vec<Option<Class>>,
    /// CIP descriptors of stereocentres and stereogenic double bonds.
    cip: Vec<Option<char>>,
    ez: Vec<(usize, usize, char)>,
    cache: RefCell<HashMap<(usize, usize), Option<Sub>>>,
    /// Mass number of each heavy atom (0 for natural abundance).
    iso: Vec<u16>,
    /// Explicit ²H and ³H atoms on each heavy atom.
    hiso: Vec<[u8; 2]>,
    /// Prefix name of a group collapsed to its attachment atom (azido …).
    grp: Vec<Option<&'static str>>,
    /// Atoms inside such a group other than the attachment atom.
    inner: Vec<bool>,
    /// Halide word of the acyl halides ("chloride").
    halide: &'static str,
}
/// A candidate parent: atoms in numbering order (index + 1 is the locant).
struct Cand {
    atoms: Vec<usize>,
    ring: bool,
    /// Ring system and numbering (usize::MAX for chains and monocycles).
    sys: usize,
    num: usize,
}
impl Cand {
    fn chain(atoms: Vec<usize>) -> Cand {
        Cand {
            atoms,
            ring: false,
            sys: usize::MAX,
            num: usize::MAX,
        }
    }
}
struct Decomp {
    pre: Vec<(i32, Sub)>,
    esters: Vec<Sub>,
    sites: Vec<i32>,
    /// Heteroatoms of the suffix groups, for isotope descriptors such as
    /// "methan(²H)ol".
    suffix_atoms: Vec<usize>,
}
type Cheap = (i32, i32, (i32, i32, i32, i32), i32, i32, i32, Vec<i32>, Vec<i32>, Vec<i32>);
type Full = (i32, Vec<i32>, Vec<i32>, String);
type RingKey = (Vec<i32>, Vec<i32>, Full);

/// Bonds that lie on a cycle (not bridges), by DFS low-link.
fn cyclic_bonds(nb: &[Vec<(usize, u8)>]) -> Vec<(usize, usize)> {
    let n = nb.len();
    let mut disc = vec![usize::MAX; n];
    let mut low = vec![0; n];
    let mut bridges = vec![];
    let mut t = 0;
    for root in 0..n {
        if disc[root] != usize::MAX {
            continue;
        }
        // Iterative DFS: (node, parent, next neighbour index).
        let mut stack = vec![(root, usize::MAX, 0usize)];
        disc[root] = t;
        low[root] = t;
        t += 1;
        while let Some(&mut (u, parent, ref mut k)) = stack.last_mut() {
            if *k < nb[u].len() {
                let v = nb[u][*k].0;
                *k += 1;
                if v == parent {
                    continue;
                }
                if disc[v] == usize::MAX {
                    disc[v] = t;
                    low[v] = t;
                    t += 1;
                    stack.push((v, u, 0));
                } else {
                    low[u] = low[u].min(disc[v]);
                }
            } else {
                stack.pop();
                if parent != usize::MAX {
                    low[parent] = low[parent].min(low[u]);
                    if low[u] > disc[parent] {
                        bridges.push((parent.min(u), parent.max(u)))
                    }
                }
            }
        }
    }
    let mut out = vec![];
    for (a, list) in nb.iter().enumerate() {
        for &(b, _) in list {
            if a < b && !bridges.contains(&(a, b)) {
                out.push((a, b))
            }
        }
    }
    out
}

/// Elements that are not metals, for unsupported-structure reasons.
const NONMETALS: [&str; 18] = [
    "C", "N", "O", "S", "P", "Si", "B", "F", "Cl", "Br", "I", "H", "Se", "Te", "As", "He", "Ne", "Ar",
];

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
            if !a.radical.absent() || a.e == "H" && (a.q != 0 || a.isotope > 3) {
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
            in_ring: vec![false; n],
            sys: vec![],
            sys_of: vec![usize::MAX; n],
            fc: vec![None; n],
            cip: vec![None; n],
            ez: vec![],
            cache: Default::default(),
            iso: heavy.iter().map(|&i| d.atoms[i].isotope).collect(),
            hiso: vec![[0; 2]; n],
            grp: vec![None; n],
            inner: vec![false; n],
            halide: "",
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
                // Explicit hydrogen atom, possibly ²H or ³H.
                let (heavy_end, h_end) = if x == usize::MAX { (y, b.0) } else { (x, b.1) };
                m.h[heavy_end] += 1;
                hdeg[h_end] += 1;
                match d.atoms[h_end].isotope {
                    2 => m.hiso[heavy_end][0] += 1,
                    3 => m.hiso[heavy_end][1] += 1,
                    _ => {}
                }
            }
        }
        if (0..all).any(|i| d.atoms[i].e == "H" && hdeg[i] != 1) {
            return None;
        }
        if !m
            .el
            .iter()
            .all(|e| matches!(e.as_str(), "C" | "N" | "O" | "S" | "P" | "Si" | "B" | "F" | "Cl" | "Br" | "I"))
            || !m.el.iter().any(|e| e == "C")
        {
            return None;
        }
        let cyc = cyclic_bonds(&m.nb);
        for &(a, b) in &cyc {
            m.in_ring[a] = true;
            m.in_ring[b] = true;
        }
        m.groups();
        for i in 0..n {
            if m.inner[i] || m.grp[i].is_some() {
                continue;
            }
            let s = m.h[i] + m.nb[i].iter().map(|e| e.1 as i32).sum::<i32>();
            let single = m.nb[i].iter().all(|e| e.1 == 1);
            let ok = m.h[i] >= 0
                && match (m.el[i].as_str(), m.q[i]) {
                    ("C", 0) => s == 4,
                    ("N", 0) => s == 3,
                    ("N", 1) => m.nitro(i) || s == 4 && single && !m.in_ring[i] && m.nb[i].iter().all(|e| m.el[e.0] == "C"),
                    ("O", 0) => s == 2,
                    ("O", -1) => {
                        s == 1 && m.nb[i].len() == 1 && {
                            let y = m.nb[i][0].0;
                            m.nitro(y) || matches!(m.el[y].as_str(), "C" | "S") && m.q[y] == 0
                        }
                    }
                    ("S", 0) => matches!(s, 2 | 4 | 6),
                    ("P", 0) => matches!(s, 3 | 5),
                    ("Si", 0) => s == 4,
                    ("B", 0) => s == 3,
                    ("F" | "Cl" | "Br" | "I", 0) => {
                        s == 1 && m.nb[i].len() == 1 && matches!(m.el[m.nb[i][0].0].as_str(), "C" | "Si" | "P" | "S")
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
        // Ring systems: atoms joined by bonds that lie on cycles.
        let mut parent: Vec<usize> = (0..n).collect();
        fn find(p: &mut [usize], x: usize) -> usize {
            let mut r = x;
            while p[r] != r {
                r = p[r]
            }
            p[x] = r;
            r
        }
        for &(a, b) in &cyc {
            let (x, y) = (find(&mut parent, a), find(&mut parent, b));
            parent[x] = y;
        }
        let mut roots: Vec<usize> = vec![];
        for a in 0..n {
            if !m.in_ring[a] {
                continue;
            }
            let r = find(&mut parent, a);
            let k = match roots.iter().position(|&x| x == r) {
                Some(k) => k,
                None => {
                    roots.push(r);
                    m.sys.push(Sys {
                        atoms: vec![],
                        mono: false,
                        benzene: false,
                        nums: vec![],
                        rank: (0, 0, 0, 0),
                    });
                    roots.len() - 1
                }
            };
            m.sys_of[a] = k;
            m.sys[k].atoms.push(a);
        }
        for k in 0..m.sys.len() {
            let atoms = m.sys[k].atoms.clone();
            let bonds: Vec<(usize, usize, u8)> = cyc
                .iter()
                .filter(|&&(a, _)| m.sys_of[a] == k)
                .map(|&(a, b)| (a, b, m.bond(a, b)))
                .collect();
            let rings = bonds.len() + 1 - atoms.len();
            let hetero = atoms.iter().filter(|&&a| m.el[a] != "C").count();
            let has_n = atoms.iter().any(|&a| m.el[a] == "N");
            m.sys[k].rank = (-i32::from(has_n), -i32::from(hetero > 0), -(rings as i32), -(atoms.len() as i32));
            if rings == 1 && hetero == 0 {
                // Monocyclic carbocycle: walk it.
                let mut ring = vec![atoms[0]];
                loop {
                    let cur = *ring.last().unwrap();
                    match m.nb[cur]
                        .iter()
                        .find(|e| m.sys_of[e.0] == k && !ring.contains(&e.0) && cyc.contains(&(cur.min(e.0), cur.max(e.0))))
                    {
                        Some(e) => ring.push(e.0),
                        None => break,
                    }
                }
                let r = ring.len();
                if !(3..=30).contains(&r) {
                    return None;
                }
                let benzene = r == 6
                    && ring.iter().all(|&a| {
                        let dbl: Vec<_> = m.nb[a].iter().filter(|e| e.1 == 2).collect();
                        dbl.len() == 1 && m.sys_of[dbl[0].0] == k
                    });
                m.sys[k].atoms = ring;
                m.sys[k].mono = true;
                m.sys[k].benzene = benzene;
                continue;
            }
            let exo = |a: usize| m.nb[a].iter().any(|e| e.1 >= 2 && m.sys_of[e.0] != k);
            let nums = crate::ringsys::numberings(&crate::ringsys::System {
                atoms: &atoms,
                el: &m.el,
                bonds: &bonds,
                exo_double: &exo,
            })?;
            if nums.is_empty() {
                return None;
            }
            m.sys[k].nums = nums;
        }
        // Carbon-centred characteristic groups.
        for c in 0..n {
            if m.el[c] != "C" || m.inner[c] || m.grp[c].is_some() {
                continue;
            }
            let (mut dbl_o, mut oh, mut ox, mut or, mut am, mut tn, mut dn, mut hal, mut other, mut cn, mut rn) =
                (0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0);
            let mut halogen = "";
            for &(x, o) in &m.nb[c] {
                let dx = m.nb[x].len();
                if m.grp[x].is_some() || m.inner[x] {
                    other += 1;
                    continue;
                }
                let peroxy = m.el[x] == "O" && m.nb[x].iter().any(|e| m.el[e.0] == "O");
                match (m.el[x].as_str(), o) {
                    ("C", _) => cn += 1,
                    ("O", 2) if dx == 1 => dbl_o += 1,
                    ("O", 1) if dx == 1 && m.q[x] == 0 => oh += 1,
                    ("O", 1) if dx == 1 && m.q[x] == -1 => ox += 1,
                    ("O", 1) if dx == 2 && !m.in_ring[x] && !peroxy => or += 1,
                    ("N", 3) if dx == 1 => tn += 1,
                    ("N", 2) if !m.in_ring[x] => dn += 1,
                    ("N", 1) if m.q[x] == 0 && !m.in_ring[x] && m.nb[x].iter().all(|e| e.1 == 1) => am += 1,
                    ("N", 1) if m.in_ring[x] && !m.in_ring[c] && m.q[x] == 0 => rn += 1,
                    ("F" | "Cl" | "Br" | "I", 1) => {
                        hal += 1;
                        halogen = match m.el[x].as_str() {
                            "F" => "fluoride",
                            "Cl" => "chloride",
                            "Br" => "bromide",
                            _ => "iodide",
                        }
                    }
                    // Lactone, lactam and cyclic anhydride carbonyls are ring ketones.
                    ("O" | "N" | "S", 1) if m.in_ring[c] && m.in_ring[x] && m.sys_of[x] == m.sys_of[c] => {}
                    _ => other += 1,
                }
            }
            let het = oh + ox + or + am + tn + dn + hal + other;
            let open = !m.in_ring[c] && cn + rn <= 1;
            m.fc[c] = if dbl_o > 1 || tn > 1 || dn > 1 || dbl_o + tn + dn > 1 {
                return None;
            } else if dbl_o == 1 {
                if het == 0 && (cn + rn == 2 || m.in_ring[c]) {
                    Some(Ketone)
                } else if het == 0 && m.h[c] >= 1 {
                    Some(Aldehyde)
                } else if het == 1 && open && oh == 1 {
                    Some(Acid)
                } else if het == 1 && open && ox == 1 {
                    Some(Carboxylate)
                } else if het == 1 && open && or == 1 {
                    Some(Ester)
                } else if het == 1 && open && am == 1 {
                    Some(Amide)
                } else if het == 1 && open && hal == 1 {
                    if !m.halide.is_empty() && m.halide != halogen {
                        return None;
                    }
                    m.halide = halogen;
                    Some(AcylHalide)
                } else if het == 2 && cn + rn == 0 && !m.in_ring[c] && am >= 1 && (or + oh + hal == 1 || am == 2) {
                    if hal == 1 {
                        if !m.halide.is_empty() && m.halide != halogen {
                            return None;
                        }
                        m.halide = halogen;
                    }
                    Some(if am == 2 { Urea } else { Carbamate })
                } else {
                    return None;
                }
            } else if tn == 1 {
                if het == 1 && cn + rn <= 1 {
                    Some(Nitrile)
                } else {
                    return None;
                }
            } else if dn == 1 {
                if het == 1 && (cn + rn <= 2 || m.in_ring[c]) {
                    Some(Imine)
                } else if het == 3 && am == 2 && cn + rn == 0 && !m.in_ring[c] {
                    Some(Guanidine)
                } else {
                    return None;
                }
            } else {
                None
            };
        }
        // Heteroatoms outside rings must be recognizable groups.
        let link = |e: &str| matches!(e, "C" | "P" | "B" | "Si");
        for x in 0..n {
            if m.inner[x] || m.grp[x].is_some() {
                continue;
            }
            let nb = &m.nb[x];
            let ring = m.in_ring[x];
            match (m.el[x].as_str(), m.q[x]) {
                ("O", 0) if nb.len() == 1 => {
                    let y = nb[0].0;
                    let ok = matches!(m.el[y].as_str(), "C" | "S" | "P" | "B")
                        || m.nitro(y)
                        || m.imine_n(y)
                        || m.el[y] == "O" && m.nb[y].len() == 2 && m.nb[y].iter().all(|e| e.0 == x || m.el[e.0] == "C");
                    if !ok {
                        return None;
                    }
                }
                ("O", 0) => {
                    // Ether, ester, peroxide or oxime ether oxygen; anhydrides are named
                    // by `crate::iupac_ext`.
                    let fine = |e: &(usize, u8)| {
                        e.1 == 1
                            && (link(&m.el[e.0])
                                || m.imine_n(e.0)
                                || m.el[e.0] == "O" && m.nb[e.0].iter().all(|f| f.0 == x || m.el[f.0] != "O"))
                    };
                    if nb.len() != 2
                        || !nb.iter().all(fine)
                        || nb.iter().all(|e| m.fc[e.0] == Some(Ester))
                        || !ring && nb.iter().all(|e| m.el[e.0] != "C")
                    {
                        return None;
                    }
                }
                ("N", 0) if nb.len() == 1 && nb[0].1 == 3 => {}
                ("N", 0) if !ring && nb.iter().any(|e| e.1 == 2) => {
                    // Imine, oxime, hydrazone (C=N) or azo (N=N) nitrogen.
                    let d2: Vec<usize> = nb.iter().filter(|e| e.1 == 2).map(|e| e.0).collect();
                    let rest: Vec<usize> = nb.iter().filter(|e| e.1 == 1).map(|e| e.0).collect();
                    if d2.len() != 1 || rest.len() + d2.len() != nb.len() || rest.len() > 1 {
                        return None;
                    }
                    let y = d2[0];
                    let ok = match m.el[y].as_str() {
                        "C" => rest.iter().all(|&z| match m.el[z].as_str() {
                            "C" => true,
                            "O" => true,
                            "N" => m.q[z] == 0 && !m.in_ring[z] && m.nb[z].iter().all(|e| e.1 == 1 && (e.0 == x || m.el[e.0] == "C")),
                            _ => false,
                        }),
                        "N" => {
                            m.azo(x).is_some()
                        }
                        _ => false,
                    };
                    if !ok {
                        return None;
                    }
                }
                ("N", 0) => {
                    let outside = |e: &&(usize, u8)| !ring || !m.in_ring[e.0] || m.sys_of[e.0] != m.sys_of[x];
                    let sulfonyl = |y: usize| m.el[y] == "S" && m.nb[y].iter().filter(|e| e.1 == 2).count() == 2;
                    let acyl = |y: usize| matches!(m.fc[y], Some(Amide | Carbamate | Urea | Guanidine));
                    if nb
                        .iter()
                        .filter(outside)
                        .any(|e| m.el[e.0] != "C" && !sulfonyl(e.0) && !m.imine_n(e.0) || e.1 != 1)
                        || nb.iter().filter(|e| acyl(e.0)).count() > 1
                        || nb.iter().filter(|e| sulfonyl(e.0)).count() > 1
                    {
                        return None;
                    }
                }
                _ => {}
            }
        }
        // Stereodescriptors.
        let st = d.stereo();
        for (a, c) in st.centres {
            match c {
                Some(c) if idx[a] != usize::MAX => m.cip[idx[a]] = Some(c),
                _ => {}
            }
        }
        for (k, c) in st.bonds {
            let b = &d.bonds[k];
            if idx[b.0] != usize::MAX && idx[b.1] != usize::MAX {
                m.ez.push((idx[b.0], idx[b.1], c))
            }
        }
        Some(m)
    }
    /// Groups cited only as prefixes, collapsed to their attachment atom:
    /// isocyanato, isothiocyanato, cyanato, thiocyanato, azido and nitroso.
    fn groups(&mut self) {
        let n = self.el.len();
        for x in 0..n {
            if self.in_ring[x] || self.nb[x].len() != 2 || self.inner[x] {
                continue;
            }
            let term = |m: &Mol, y: usize| m.nb[y].len() == 1 && m.h[y] == 0;
            let found: Option<(&'static str, Vec<usize>)> = (|| {
                for &(r, ro) in &self.nb[x] {
                    if ro != 1 {
                        continue;
                    }
                    let (y, yo) = *self.nb[x].iter().find(|e| e.0 != r)?;
                    let y_other = || self.nb[y].iter().find(|e| e.0 != x).copied();
                    match (self.el[x].as_str(), self.q[x], yo) {
                        ("N", 0, 2) if self.el[y] == "C" && self.nb[y].len() == 2 && self.q[y] == 0 => {
                            let (z, zo) = y_other()?;
                            if zo == 2 && term(self, z) && self.q[z] == 0 {
                                match self.el[z].as_str() {
                                    "O" => return Some(("isocyanato", vec![y, z])),
                                    "S" => return Some(("isothiocyanato", vec![y, z])),
                                    _ => {}
                                }
                            }
                        }
                        ("O" | "S", 0, 1) if self.el[y] == "C" && self.nb[y].len() == 2 && self.el[r] == "C" => {
                            let (z, zo) = y_other()?;
                            if zo == 3 && self.el[z] == "N" && term(self, z) {
                                return Some((if self.el[x] == "O" { "cyanato" } else { "thiocyanato" }, vec![y, z]));
                            }
                        }
                        ("N", 0, 2) | ("N", -1, 1) if self.el[y] == "N" && self.q[y] == 1 && self.nb[y].len() == 2 => {
                            let (z, zo) = y_other()?;
                            let want = if yo == 2 { (2, -1) } else { (3, 0) };
                            if self.el[z] == "N" && term(self, z) && (zo, self.q[z]) == want {
                                return Some(("azido", vec![y, z]));
                            }
                        }
                        ("N", 0, 2) if self.el[y] == "O" && term(self, y) && self.q[y] == 0 => {
                            return Some(("nitroso", vec![y]));
                        }
                        _ => {}
                    }
                }
                None
            })();
            if let Some((name, inner)) = found {
                if inner.iter().any(|&a| self.in_ring[a]) {
                    continue;
                }
                self.grp[x] = Some(name);
                for a in inner {
                    self.inner[a] = true
                }
            }
        }
    }
    /// Acyclic imine nitrogen: one double bond to carbon.
    fn imine_n(&self, x: usize) -> bool {
        self.el[x] == "N"
            && self.q[x] == 0
            && !self.in_ring[x]
            && self.grp[x].is_none()
            && self.nb[x].iter().filter(|e| e.1 == 2 && self.el[e.0] == "C").count() == 1
            && self.nb[x].iter().all(|e| e.1 <= 2)
            && self.nb[x].len() <= 2
    }
    /// Azo partner of nitrogen `x` (R–N=N–R', both acyclic with a carbon substituent).
    fn azo(&self, x: usize) -> Option<usize> {
        let ok = |a: usize| {
            self.el[a] == "N"
                && self.q[a] == 0
                && !self.in_ring[a]
                && self.nb[a].len() == 2
                && self.nb[a].iter().filter(|e| e.1 == 1 && self.el[e.0] == "C").count() == 1
        };
        if !ok(x) {
            return None;
        }
        let y = self.nb[x].iter().find(|e| e.1 == 2 && self.el[e.0] == "N")?.0;
        ok(y).then_some(y)
    }
    /// Isotopic descriptor of `atoms` (locants from `label`): "(²H₃)",
    /// "(1,1-²H₂)", "(2-¹³C)"; empty without isotopes. Locants are left
    /// out for one atom or when every hydrogen is replaced.
    fn iso_desc(&self, atoms: &[usize], label: &dyn Fn(usize) -> String, locs: bool) -> String {
        let mut items: Vec<(&str, u16, usize)> = vec![];
        for (k, &a) in atoms.iter().enumerate() {
            if self.iso[a] != 0 {
                items.push((self.el[a].as_str(), self.iso[a], k))
            }
            for (j, mass) in [2u16, 3].into_iter().enumerate() {
                for _ in 0..self.hiso[a][j] {
                    items.push(("H", mass, k))
                }
            }
        }
        if items.is_empty() {
            return String::new();
        }
        items.sort();
        let kinds: Vec<(&str, u16)> = {
            let mut v: Vec<(&str, u16)> = items.iter().map(|i| (i.0, i.1)).collect();
            v.dedup();
            v
        };
        let full = matches!(kinds.as_slice(), [("H", m)] if atoms.iter().all(|&a| self.h[a] == self.hiso[a][(*m - 2) as usize] as i32));
        let show = locs && atoms.len() > 1 && !full;
        let parts: Vec<String> = kinds
            .iter()
            .map(|&(e, m)| {
                let at: Vec<String> = items.iter().filter(|i| i.0 == e && i.1 == m).map(|i| label(i.2)).collect();
                let nucl = nuclide(e, m, at.len());
                if show {
                    format!("{}-{nucl}", at.join(","))
                } else {
                    nucl
                }
            })
            .collect();
        format!("({})", parts.join(","))
    }
    /// Heteroatoms of the suffix group on functional atom `f`.
    fn suffix_het(&self, f: usize) -> Vec<usize> {
        self.nb[f]
            .iter()
            .map(|e| e.0)
            .filter(|&y| self.el[y] != "C" && (self.nb[y].len() == 1 || self.el[y] == "N"))
            .collect()
    }
    /// Carbamic acid and carbamate esters: "tert-butyl phenylcarbamate".
    fn carbamate_name(&self) -> Option<String> {
        let cs: Vec<usize> = (0..self.el.len()).filter(|&c| self.fc[c] == Some(Carbamate)).collect();
        let [c] = cs[..] else { return None };
        let n = self.nb[c].iter().find(|e| self.el[e.0] == "N")?.0;
        let subs = self.subs_except(n, c)?;
        let core = if subs.is_empty() { String::new() } else { bare(&subs)? };
        let Some(o1) = self.nb[c].iter().find(|e| e.1 == 1 && self.el[e.0] == "O").map(|e| e.0) else {
            // Carbamoyl halide: "dimethylcarbamoyl chloride".
            return Some(format!("{core}carbamoyl {}", self.halide));
        };
        if self.nb[o1].len() == 1 {
            return Some(format!("{core}carbamic acid"));
        }
        let r = self.sub(self.other(o1, c), o1)?;
        Some(format!("{} {core}carbamate", r.name))
    }
    /// Urea and guanidine parents: "1,3-dimethylurea", "1-phenylguanidine".
    fn urea_name(&self) -> Option<String> {
        let cs: Vec<usize> = (0..self.el.len()).filter(|&c| matches!(self.fc[c], Some(Urea | Guanidine))).collect();
        let [c] = cs[..] else { return None };
        let single: Vec<usize> = self.nb[c].iter().filter(|e| e.1 == 1 && self.el[e.0] == "N").map(|e| e.0).collect();
        let [a, b] = single[..] else { return None };
        let imine = self.nb[c].iter().find(|e| e.1 == 2 && self.el[e.0] == "N").map(|e| e.0);
        let word = if imine.is_some() { "guanidine" } else { "urea" };
        let mut top: Option<(Full, String)> = None;
        for (x, y) in [(a, b), (b, a)] {
            let mut pre = vec![];
            for (l, at) in [(1, Some(x)), (2, imine), (3, Some(y))] {
                let Some(at) = at else { continue };
                for s in self.subs_except(at, c)? {
                    pre.push((l, s))
                }
            }
            let name = prefixes(&pre, false)? + word;
            let key = Self::order_key(&pre, &name);
            if top.as_ref().is_none_or(|t| key < t.0) {
                top = Some((key, name))
            }
        }
        top.map(|t| t.1)
    }
    /// Diazene parent of an azo compound without a principal group:
    /// "(E)-1,2-diphenyldiazene".
    fn diazene_name(&self) -> Option<Option<String>> {
        let azo: Vec<(usize, usize)> = (0..self.el.len()).filter_map(|x| self.azo(x).filter(|&y| x < y).map(|y| (x, y))).collect();
        let [(a, b)] = azo[..] else { return None };
        let name = (|| {
            let sa = self.sub(self.other(a, b), a)?;
            let sb = self.sub(self.other(b, a), b)?;
            let mut top: Option<(Full, String)> = None;
            for (x, y) in [(&sa, &sb), (&sb, &sa)] {
                let pre = vec![(1, x.clone()), (2, y.clone())];
                let name = self.descriptors(&[a, b], &|k| (k + 1).to_string()) + &prefixes(&pre, false)? + "diazene";
                let key = Self::order_key(&pre, &name);
                if top.as_ref().is_none_or(|t| key < t.0) {
                    top = Some((key, name))
                }
            }
            top.map(|t| t.1)
        })();
        Some(name)
    }
    fn stereo_count(&self) -> usize {
        self.cip.iter().flatten().count() + self.ez.len()
    }
    /// "(R)-", "(2R,3S)-" or "(E)-" for stereo elements on `atoms`
    /// (in locant order, labelled by `label`).
    fn descriptors(&self, atoms: &[usize], label: &dyn Fn(usize) -> String) -> String {
        let mut items: Vec<(usize, char)> = vec![];
        for (k, &a) in atoms.iter().enumerate() {
            if let Some(c) = self.cip[a] {
                items.push((k, c))
            }
        }
        for &(a, b, c) in &self.ez {
            let (Some(i), Some(j)) = (atoms.iter().position(|&x| x == a), atoms.iter().position(|&x| x == b)) else {
                continue;
            };
            items.push((i.min(j), c))
        }
        items.sort();
        match items.as_slice() {
            [] => String::new(),
            [(_, c)] => format!("({c})-"),
            _ => {
                let v: Vec<String> = items.iter().map(|&(k, c)| format!("{}{c}", label(k))).collect();
                format!("({})-", v.join(","))
            }
        }
    }
    /// Locant labels of a candidate (fused numbering uses 4a, 8a …).
    fn label(&self, c: &Cand, k: usize) -> String {
        if c.sys != usize::MAX && c.num != usize::MAX {
            self.sys[c.sys].nums[c.num].labels[k].clone()
        } else {
            (k + 1).to_string()
        }
    }
    fn benz(&self, c: &Cand) -> bool {
        c.ring && c.sys != usize::MAX && self.sys[c.sys].benzene
    }
    /// Thiol, sulfonic acid and sulfonamide groups on sulfur `x`.
    fn s_class(&self, x: usize) -> Option<Class> {
        if self.el[x] != "S" || self.q[x] != 0 || self.in_ring[x] || self.grp[x].is_some() || self.inner[x] {
            return None;
        }
        let nb = &self.nb[x];
        if nb.len() == 1 && nb[0].1 == 1 && self.h[x] == 1 && self.el[nb[0].0] == "C" {
            return Some(Thiol);
        }
        let oxo = nb.iter().filter(|e| e.1 == 2 && self.el[e.0] == "O" && self.nb[e.0].len() == 1).count();
        let rest: Vec<usize> = nb.iter().filter(|e| e.1 == 1).map(|e| e.0).collect();
        if oxo != 2 || rest.len() != 2 {
            return None;
        }
        let c = rest.iter().filter(|&&y| self.el[y] == "C").count();
        let oh = rest.iter().any(|&y| self.el[y] == "O" && self.nb[y].len() == 1 && self.q[y] == 0);
        let ox = rest.iter().any(|&y| self.el[y] == "O" && self.nb[y].len() == 1 && self.q[y] == -1);
        let n = rest.iter().any(|&y| self.el[y] == "N" && self.q[y] == 0 && !self.in_ring[y]);
        match (c, oh, n) {
            (1, true, _) => Some(SulfonicAcid),
            (1, _, true) => Some(Sulfonamide),
            (1, _, _) if ox => Some(Sulfonate),
            _ => None,
        }
    }
    /// Characteristic group cited by heteroatom `x` as a suffix.
    fn het_class(&self, x: usize) -> Option<Class> {
        if self.grp[x].is_some() || self.inner[x] {
            None
        } else if self.alcohol(x) {
            Some(Alcohol)
        } else if self.olate(x) {
            Some(Olate)
        } else if self.amine(x) {
            Some(Amine)
        } else if self.aminium(x) {
            Some(Aminium)
        } else {
            self.s_class(x)
        }
    }
    /// Alkoxide or phenoxide oxygen.
    fn olate(&self, x: usize) -> bool {
        self.el[x] == "O"
            && self.q[x] == -1
            && self.nb[x].len() == 1
            && self.el[self.nb[x][0].0] == "C"
            && self.fc[self.nb[x][0].0].is_none_or(|c| c.on_skeleton())
    }
    /// Ammonium nitrogen with four single bonds to carbon or hydrogen.
    fn aminium(&self, x: usize) -> bool {
        self.el[x] == "N"
            && self.q[x] == 1
            && !self.in_ring[x]
            && self.nb[x].iter().all(|e| e.1 == 1 && self.el[e.0] == "C")
            && self.h[x] + self.nb[x].len() as i32 == 4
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
            && !matches!(self.fc[self.nb[x][0].0], Some(Acid | Carbamate))
    }
    fn amine(&self, x: usize) -> bool {
        self.el[x] == "N"
            && self.q[x] == 0
            && !self.in_ring[x]
            && self.nb[x].iter().all(|e| e.1 == 1 && self.el[e.0] == "C")
            && self.nb[x]
                .iter()
                .all(|e| !matches!(self.fc[e.0], Some(Amide | Carbamate | Urea | Guanidine)))
    }
    fn principal(&self) -> Option<Class> {
        let n = self.el.len();
        let mut best = self.fc.iter().flatten().min().copied();
        for x in 0..n {
            if let Some(c) = self.het_class(x) {
                best = Some(best.map_or(c, |b| b.min(c)))
            }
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
    /// Locants of double and triple bonds along a candidate parent. For
    /// fixed-numbering ring parents the hydro positions take their place.
    fn unsat(&self, c: &Cand) -> (Vec<i32>, Vec<i32>) {
        let (mut e, mut y) = (vec![], vec![]);
        if self.benz(c) {
            return (e, y);
        }
        if c.num != usize::MAX {
            if let crate::ringsys::Kind::Named { hydro, .. } = &self.sys[c.sys].nums[c.num].kind {
                return (hydro.clone(), y);
            }
        }
        let n = c.atoms.len();
        let closed = c.ring && c.num == usize::MAX;
        let lim = if closed { n } else { n.saturating_sub(1) };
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
            if (p.carbon() && !c.ring || p.on_skeleton()) && self.fc[a] == Some(p) {
                out.push(k as i32 + 1)
            }
            for &(x, _) in &self.nb[a] {
                if c.atoms.contains(&x) {
                    continue;
                }
                if c.ring && p.carbon() && self.fc[x] == Some(p) || !p.carbon() && self.het_class(x) == Some(p) {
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
        let rank = if c.ring { self.sys[c.sys].rank } else { (0, 0, 0, 0) };
        (
            -(s.len() as i32),
            i32::from(!c.ring),
            rank,
            -(c.atoms.len() as i32),
            -(all.len() as i32),
            -(e.len() as i32),
            s,
            all,
            e,
        )
    }
    /// Candidate parents from ring system `k` (all allowed numberings).
    fn ring_cands(&self, k: usize, start: Option<usize>) -> Vec<Cand> {
        let sys = &self.sys[k];
        let mut out = vec![];
        if sys.mono {
            let r = sys.atoms.len();
            for s in 0..r {
                if start.is_some_and(|x| sys.atoms[s] != x) {
                    continue;
                }
                for dir in [1, r - 1] {
                    out.push(Cand {
                        atoms: (0..r).map(|j| sys.atoms[(s + dir * j) % r]).collect(),
                        ring: true,
                        sys: k,
                        num: usize::MAX,
                    })
                }
            }
        } else {
            for (j, num) in sys.nums.iter().enumerate() {
                out.push(Cand {
                    atoms: num.atoms.clone(),
                    ring: true,
                    sys: k,
                    num: j,
                })
            }
        }
        out
    }
    fn name(&self) -> Option<String> {
        if let Some(special) = self.functional_parent() {
            return special;
        }
        let p = self.principal();
        match p {
            Some(Carbamate) => return self.carbamate_name(),
            Some(Urea | Guanidine) => return self.urea_name(),
            None => {
                if let Some(n) = self.diazene_name() {
                    return n;
                }
            }
            _ => {}
        }
        let mut cands = vec![];
        for k in 0..self.sys.len() {
            cands.extend(self.ring_cands(k, None))
        }
        let ok = |x: usize| {
            self.el[x] == "C"
                && !self.in_ring[x]
                && !self.inner[x]
                && match self.fc[x] {
                    Some(c @ (Acid | Nitrile | Carboxylate | AcylHalide)) => p == Some(c),
                    Some(Carbamate | Urea | Guanidine) => false,
                    _ => true,
                }
        };
        for s in 0..self.el.len() {
            if ok(s) {
                for atoms in self.chains(&ok, s, usize::MAX) {
                    cands.push(Cand::chain(atoms))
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
    /// Phosphonic and boronic acids (and phosphonate esters) named as
    /// functional parents, and silane, phosphane and borane parents.
    /// None when the structure is named substitutively.
    fn functional_parent(&self) -> Option<Option<String>> {
        let n = self.el.len();
        let centres: Vec<usize> = (0..n).filter(|&x| matches!(self.el[x].as_str(), "P" | "B" | "Si") && !self.in_ring[x]).collect();
        let [x] = centres.as_slice() else {
            return None;
        };
        let x = *x;
        let nb = &self.nb[x];
        let oxo: Vec<usize> = nb.iter().filter(|e| e.1 == 2 && self.el[e.0] == "O").map(|e| e.0).collect();
        let o1: Vec<usize> = nb.iter().filter(|e| e.1 == 1 && self.el[e.0] == "O").map(|e| e.0).collect();
        let carbons: Vec<usize> = nb.iter().filter(|e| e.1 == 1 && self.el[e.0] == "C").map(|e| e.0).collect();
        let acid_p = matches!(self.principal(), Some(Acid | SulfonicAcid));
        let acid = |kind: &str| -> Option<Option<String>> {
            let [c] = carbons.as_slice() else { return None };
            let oh = o1.iter().filter(|&&o| self.nb[o].len() == 1).count();
            let alkyl: Vec<usize> = o1.iter().copied().filter(|&o| self.nb[o].len() == 2).collect();
            let sub = self.sub(*c, x);
            Some(sub.and_then(|s| {
                let core = format!("{}{kind}", s.wrapped());
                if oh == o1.len() {
                    Some(format!("{core}ic acid"))
                } else if alkyl.len() == o1.len() {
                    let subs: Option<Vec<Sub>> = alkyl.iter().map(|&o| self.sub(self.other(o, x), o)).collect();
                    let subs = subs?;
                    let words = if subs.iter().all(|s| s.name == subs[0].name) {
                        if subs.len() == 1 {
                            subs[0].name.clone()
                        } else if subs[0].parens() {
                            format!("{}{}", MULTX[subs.len()], subs[0].wrapped())
                        } else {
                            format!("{}{}", MULT[subs.len()], subs[0].name)
                        }
                    } else {
                        let mut v: Vec<String> = subs.iter().map(|s| s.name.clone()).collect();
                        v.sort_by_key(|s| alpha(s));
                        v.join(" ")
                    };
                    Some(format!("{words} {core}ate"))
                } else {
                    None
                }
            }))
        };
        match self.el[x].as_str() {
            "P" if oxo.len() == 1 && o1.len() == 2 && nb.len() == 4 && !acid_p => acid("phosphon"),
            "B" if o1.len() == 2 && nb.len() == 3 && o1.iter().all(|&o| self.nb[o].len() == 1) && !acid_p => {
                acid("boron")
            }
            "P" | "B" | "Si" if self.principal().is_none() && nb.iter().all(|e| e.1 == 1) && oxo.is_empty() => {
                if self.el[x] == "P" && nb.len() + self.h[x] as usize != 3 {
                    return Some(None);
                }
                let subs: Option<Vec<Sub>> = nb.iter().map(|e| self.sub(e.0, x)).collect();
                let parent = match self.el[x].as_str() {
                    "P" => "phosphane",
                    "B" => "borane",
                    _ => "silane",
                };
                Some(subs.and_then(|s| Some(bare(&s)? + parent)))
            }
            _ => None,
        }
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
            suffix_atoms: vec![],
        };
        let mut with_n = 0;
        for (k, &a) in c.atoms.iter().enumerate() {
            let loc = k as i32 + 1;
            let own =
                p.is_some_and(|p| (p.carbon() && !c.ring || p.on_skeleton()) && self.fc[a] == Some(p));
            if own {
                d.sites.push(loc);
                d.suffix_atoms.extend(self.suffix_het(a));
                with_n += self.extras(a, None, &mut d)?;
            }
            for &(x, _) in &self.nb[a] {
                // A ketone's ring nitrogen ("1-(piperidin-1-yl)ethan-1-one")
                // is a substituent, not part of the group (R6-3).
                let ring_n = self.fc[a] == Some(Ketone) && self.el[x] == "N" && self.in_ring[x];
                if c.atoms.contains(&x) || own && self.el[x] != "C" && !ring_n {
                    continue;
                }
                if let Some(p) = p {
                    if c.ring && p.carbon() && self.fc[x] == Some(p) {
                        d.sites.push(loc);
                        d.suffix_atoms.extend(self.suffix_het(x));
                        with_n += self.extras(x, Some(a), &mut d)?;
                        continue;
                    }
                    if !p.carbon() && self.het_class(x) == Some(p) {
                        d.sites.push(loc);
                        d.suffix_atoms.push(x);
                        d.suffix_atoms.extend(self.suffix_het(x));
                        match p {
                            Amine | Aminium => with_n += self.n_subs(x, a, &mut d)?,
                            Sulfonamide => {
                                let nat = self.nb[x].iter().map(|e| e.0).find(|&y| self.el[y] == "N")?;
                                with_n += self.n_subs(nat, x, &mut d)?
                            }
                            _ => {}
                        }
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
                Some(Amide | Imine) if self.el[x] == "N" => n += self.n_subs(x, f, d)?,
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
    /// Parent hydride name of a ring candidate ("naphthalene",
    /// "bicyclo[2.2.1]hept-2-ene", "cyclohexa-1,3-diene"), and whether
    /// locants may be omitted for a single substituent.
    fn ring_hydride(&self, c: &Cand, show_single: bool) -> Option<String> {
        let (e, y) = self.unsat(c);
        let n = c.atoms.len();
        if c.num == usize::MAX {
            let stem = *STEMS.get(n)?;
            return Some(if self.benz(c) {
                "benzene".to_string()
            } else {
                hydride(&format!("cyclo{stem}"), &e, &y, show_single)
            });
        }
        match &self.sys[c.sys].nums[c.num].kind {
            crate::ringsys::Kind::Named { hyd, .. } => Some(hyd.clone()),
            crate::ringsys::Kind::Bridged { stem, repl } => {
                // Multiple bonds must join consecutively numbered atoms.
                let total = c
                    .atoms
                    .iter()
                    .enumerate()
                    .flat_map(|(i, &a)| self.nb[a].iter().map(move |e| (i, a, e)))
                    .filter(|(_, a, e)| e.1 >= 2 && *a < e.0 && self.sys_of[e.0] == c.sys)
                    .count();
                if total != e.len() + y.len() {
                    return None;
                }
                Some(format!("{repl}{}", hydride(stem, &e, &y, true)))
            }
        }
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
        let mono = c.ring && c.num == usize::MAX;
        let omit = if c.ring {
            mono && total <= 1 && unsat == 0
        } else {
            n == 1 || n == 2 && total <= 1
        };
        let hyd = if c.ring {
            self.ring_hydride(c, !(unsat == 1 && total == 0))?
        } else {
            hydride(STEMS.get(n)?, &e, &y, n > 2)
        };
        let label = |k: usize| self.label(c, k);
        let mut sites = d.sites.clone();
        sites.sort_unstable();
        // Ring ketones replacing ring double bonds must all be suffixes.
        let mut added = None;
        if c.ring && c.num != usize::MAX {
            if let crate::ringsys::Kind::Named { exo, added: a, .. } = &self.sys[c.sys].nums[c.num].kind {
                if !exo.is_empty() && (!matches!(p, Some(Ketone | Imine)) || exo.iter().any(|x| !sites.contains(x))) {
                    return None;
                }
                added = *a;
            }
        }
        let site_locs = || {
            sites
                .iter()
                .map(|&l| match added {
                    Some((k, h)) if k == l => format!("{}({}H)", label(l as usize - 1), label(h as usize - 1)),
                    _ => label(l as usize - 1),
                })
                .collect::<Vec<_>>()
                .join(",")
        };
        let tag = self.iso_desc(&d.suffix_atoms, &|_| String::new(), false);
        let tail = |k: usize| match p {
            Some(AcylHalide) => format!(" {}{}", MULT[k], self.halide),
            _ => String::new(),
        };
        let parent = match p {
            None => hyd,
            Some(p) if self.benz(c) && k == 1 && !p.benzene().is_empty() => {
                if !tag.is_empty() {
                    return None;
                }
                p.benzene().to_string() + &tail(1)
            }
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
                let base = if w.starts_with(['a', 'e', 'i', 'o', 'u']) && hyd.ends_with('e') {
                    hyd[..hyd.len() - 1].to_string()
                } else {
                    hyd
                };
                if omit || p.carbon() && !c.ring {
                    base + &tag + &w + &tail(k)
                } else {
                    format!("{base}-{}-{tag}{w}{}", site_locs(), tail(k))
                }
            }
        };
        let pre: Vec<(i32, Sub)> = d.pre.clone();
        let iso = self.iso_desc(&c.atoms, &label, true);
        let name = self.descriptors(&c.atoms, &label) + &join(iso, &join(prefixes_l(&pre, omit, &label)?, &parent));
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
    fn compound(name: String) -> Option<Sub> {
        Some(Sub { name, compound: true })
    }
    /// Name of the substituent rooted at `x`, attached to the parent atom `from`.
    fn sub_raw(&self, x: usize, from: usize) -> Option<Sub> {
        let s = self.sub_base(x, from)?;
        if self.el[x] == "C" || self.in_ring[x] {
            return Some(s);
        }
        // Isotopes on a heteroatom group: "(²H₂)amino", "(¹⁸O)hydroxy".
        let mut atoms = vec![x];
        atoms.extend(
            self.nb[x]
                .iter()
                .map(|e| e.0)
                .filter(|&y| y != from && self.nb[y].len() == 1 && self.el[y] != "C" && !self.inner[y]),
        );
        let tag = self.iso_desc(&atoms, &|_| String::new(), false);
        Some(if tag.is_empty() {
            s
        } else {
            Sub {
                name: tag + &s.name,
                compound: true,
            }
        })
    }
    fn sub_base(&self, x: usize, from: usize) -> Option<Sub> {
        let o = self.bond(x, from);
        if self.in_ring[x] {
            return self.ring_sub(x, from, o);
        }
        if let Some(g) = self.grp[x] {
            return (o == 1).then(|| Sub {
                name: g.into(),
                compound: false,
            });
        }
        let terminal_o = |y: usize| self.el[y] == "O" && self.nb[y].len() == 1;
        let oxo = self.nb[x].iter().filter(|e| e.1 == 2 && terminal_o(e.0)).count();
        let rest: Vec<usize> = self.nb[x].iter().filter(|e| e.0 != from && !(e.1 == 2 && terminal_o(e.0))).map(|e| e.0).collect();
        match self.el[x].as_str() {
            "F" => Sub::plain("fluoro"),
            "Cl" => Sub::plain("chloro"),
            "Br" => Sub::plain("bromo"),
            "I" => Sub::plain("iodo"),
            "O" if self.nb[x].len() == 1 && self.q[x] == -1 => Sub::plain("oxido"),
            "O" if self.nb[x].len() == 1 => Sub::plain(if o == 2 { "oxo" } else { "hydroxy" }),
            "O" => {
                let y = self.other(x, from);
                if self.el[y] == "O" {
                    // Peroxides are cited substitutively, as ChemDraw does.
                    if self.nb[y].len() == 1 {
                        return Sub::plain("hydroperoxy");
                    }
                    let r = self.sub(self.other(y, x), y)?;
                    return Self::compound(format!("{}peroxy", glue(&r)));
                }
                Some(oxy(&self.sub(y, x)?))
            }
            "N" if self.aminium(x) => {
                let subs = self.subs_except(x, from)?;
                if subs.is_empty() {
                    Sub::plain("azaniumyl")
                } else {
                    Self::compound(bare(&subs)? + "azaniumyl")
                }
            }
            "N" if self.q[x] == 1 => Sub::plain("nitro"),
            "N" if o == 1 && self.azo(x).is_some() => {
                let y = self.azo(x)?;
                let r = self.sub(self.other(y, x), y)?;
                let desc = self.descriptors(&[x, y], &|k| (k + 1).to_string());
                Self::compound(format!("{desc}{}diazenyl", glue(&r)))
            }
            "N" if o == 2 => {
                let subs = self.subs_except(x, from)?;
                if subs.is_empty() {
                    Sub::plain("imino")
                } else {
                    Self::compound(bare(&subs)? + "imino")
                }
            }
            "N" if o == 1 => {
                let subs = self.subs_except(x, from)?;
                if subs.is_empty() {
                    Sub::plain("amino")
                } else {
                    Self::compound(bare(&subs)? + "amino")
                }
            }
            "S" if o == 1 => match (oxo, rest.as_slice()) {
                (0, []) => Sub::plain("sulfanyl"),
                (0, [y]) => Self::compound(format!("{}sulfanyl", self.sub(*y, x)?.wrapped())),
                (2, [y]) if terminal_o(*y) && self.q[*y] == -1 => Sub::plain("sulfonato"),
                (2, [y]) if terminal_o(*y) => Sub::plain("sulfo"),
                (2, [y]) if self.el[*y] == "N" => {
                    let subs = self.subs_except(*y, x)?;
                    if subs.is_empty() {
                        Sub::plain("sulfamoyl")
                    } else {
                        Self::compound(bare(&subs)? + "sulfamoyl")
                    }
                }
                (2, [y]) if self.el[*y] == "C" => Self::compound(format!("{}sulfonyl", self.sub(*y, x)?.wrapped())),
                (1, [y]) if self.el[*y] == "C" => Self::compound(format!("{}sulfinyl", self.sub(*y, x)?.wrapped())),
                _ => None,
            },
            "P" if o == 1 => {
                if oxo == 1 && rest.len() == 2 && rest.iter().all(|&y| terminal_o(y)) {
                    return Sub::plain("phosphono");
                }
                let subs = self.subs_except(x, from)?;
                let subs: Vec<Sub> = subs.into_iter().filter(|s| s.name != "oxo").collect();
                match oxo {
                    1 => Self::compound(bare(&subs)? + "phosphoryl"),
                    0 if subs.len() == 2 => Self::compound(bare(&subs)? + "phosphanyl"),
                    _ => None,
                }
            }
            "Si" if o == 1 => {
                let subs = self.subs_except(x, from)?;
                if subs.is_empty() {
                    Sub::plain("silyl")
                } else {
                    Self::compound(bare(&subs)? + "silyl")
                }
            }
            "B" if o == 1 && rest.len() == 2 && rest.iter().all(|&y| terminal_o(y)) => Sub::plain("borono"),
            "C" => self.carbon_sub(x, from, o),
            _ => None,
        }
    }
    fn carbon_sub(&self, x: usize, from: usize, o: u8) -> Option<Sub> {
        if o == 3 {
            return None;
        }
        if o == 1 {
            let find = |e: &str| self.nb[x].iter().find(|y| y.0 != from && y.1 == 1 && self.el[y.0] == e).map(|y| y.0);
            let n_group = |n: usize, word: &str| {
                let subs = self.subs_except(n, x)?;
                if subs.is_empty() {
                    Sub::plain(word)
                } else {
                    Self::compound(bare(&subs)? + word)
                }
            };
            match (self.fc[x], self.el[from].as_str()) {
                (Some(Carbamate | Ester), "N") => {
                    let oo = find("O")?;
                    if self.nb[oo].len() == 1 {
                        return Sub::plain("carboxy");
                    }
                    let alkoxy = oxy(&self.sub(self.other(oo, x), oo)?);
                    return Self::compound(format!("{}carbonyl", glue(&alkoxy)));
                }
                (Some(Carbamate), "O") => return n_group(find("N")?, "carbamoyl"),
                (Some(Urea), "N") => return n_group(find("N")?, "carbamoyl"),
                (Some(Guanidine), "N") => {
                    let others: Vec<usize> = self.nb[x].iter().filter(|y| y.0 != from).map(|y| y.0).collect();
                    if others.iter().any(|&y| self.nb[y].len() != 1) {
                        return None;
                    }
                    return Sub::plain("carbamimidoyl");
                }
                (Some(Carboxylate), "C") => return Sub::plain("carboxylato"),
                (Some(AcylHalide), "C") => {
                    let halo = match self.halide {
                        "fluoride" => "fluoro",
                        "chloride" => "chloro",
                        "bromide" => "bromo",
                        _ => "iodo",
                    };
                    return Self::compound(format!("{halo}carbonyl"));
                }
                (Some(Carbamate | Urea | Guanidine), _) => return None,
                _ => {}
            }
        }
        if o == 1 && self.el[from] == "C" {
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
                        Self::compound(bare(&subs)? + "carbamoyl")
                    };
                }
                Some(Ester) => {
                    let oo = het("O")?;
                    let alkoxy = oxy(&self.sub(self.other(oo, x), oo)?);
                    return Self::compound(format!("{}carbonyl", alkoxy.wrapped()));
                }
                _ => {}
            }
        }
        let ok = |y: usize| {
            self.el[y] == "C"
                && !self.in_ring[y]
                && !self.inner[y]
                && !matches!(self.fc[y], Some(Acid | Nitrile | Carboxylate | AcylHalide | Carbamate | Urea | Guanidine))
        };
        let paths = self.chains(&ok, x, from);
        let cheap = |path: &Vec<usize>| {
            let (e, y) = self.unsat(&Cand::chain(path.clone()));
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
        let (e, y) = self.unsat(&Cand::chain(path.to_vec()));
        let stem = *STEMS.get(n)?;
        let oxo = pre.iter().position(|(l, s)| *l == 1 && s.name == "oxo");
        let mut acyl = o == 1 && oxo.is_some();
        let labelled = path.iter().any(|&a| self.iso[a] != 0 || self.hiso[a] != [0, 0]);
        if acyl && n == 1 && !labelled {
            let ring_nb = self.nb[x].iter().find(|e| self.in_ring[e.0]).map(|e| e.0);
            let rest: Vec<_> = pre.iter().filter(|(_, s)| s.name != "oxo").collect();
            match (rest.as_slice(), ring_nb) {
                ([], _) => return Sub::plain("formyl"),
                ([(_, s)], Some(r)) if self.sys[self.sys_of[r]].benzene && s.name.ends_with("phenyl") => {
                    return Some(Sub {
                        name: format!("{}benzoyl", &s.name[..s.name.len() - 6]),
                        compound: s.name != "phenyl",
                    })
                }
                ([(_, s)], Some(_)) => return Self::compound(format!("{}carbonyl", s.wrapped())),
                _ => acyl = false,
            }
        }
        if acyl {
            pre.remove(oxo?);
        }
        let core = (!e.is_empty() || !y.is_empty()).then(|| hydride(stem, &e, &y, n > 2));
        let show = n > 2;
        let mut base = match (acyl, &core) {
            (true, None) if n == 2 && pre.is_empty() && !labelled => return Sub::plain("acetyl"),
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
        let (name, compound) = match retained(&name) {
            Some(r) => (r.to_string(), false),
            None => (name, !pre.is_empty()),
        };
        let desc = self.descriptors(path, &|k| (k + 1).to_string());
        let iso = self.iso_desc(path, &|k| (k + 1).to_string(), true);
        Some(Sub {
            compound: compound || !desc.is_empty() || !iso.is_empty(),
            name: desc + &join(iso, &name),
        })
    }
    fn ring_sub(&self, x: usize, from: usize, o: u8) -> Option<Sub> {
        if o == 3 {
            return None;
        }
        let k = self.sys_of[x];
        let mut top: Option<(RingKey, Sub)> = None;
        for c in self.ring_cands(k, (self.sys[k].mono).then_some(x)) {
            let pos = c.atoms.iter().position(|&a| a == x)?;
            if o == 2 && (self.benz(&c) || c.num != usize::MAX) {
                return None;
            }
            let (e, y) = self.unsat(&c);
            let mut pre = vec![];
            for (j, &a) in c.atoms.iter().enumerate() {
                for &(z, _) in &self.nb[a] {
                    if self.sys_of[z] == k || j == pos && z == from {
                        continue;
                    }
                    pre.push((j as i32 + 1, self.sub(z, a)?));
                }
            }
            let label = |j: usize| self.label(&c, j);
            let mut base = if self.benz(&c) {
                "phenyl".to_string()
            } else if c.num == usize::MAX {
                let stem = *STEMS.get(c.atoms.len())?;
                if e.is_empty() && y.is_empty() {
                    format!("cyclo{stem}yl")
                } else {
                    let h = hydride(&format!("cyclo{stem}"), &e, &y, true);
                    format!("{}-1-yl", &h[..h.len() - 1])
                }
            } else {
                let h = self.ring_hydride(&c, true)?;
                let h = h.strip_suffix('e').unwrap_or(&h);
                format!("{h}-{}-yl", label(pos))
            };
            if o == 2 {
                base += "idene"
            }
            let iso = self.iso_desc(&c.atoms, &label, true);
            let name = self.descriptors(&c.atoms, &label) + &join(iso.clone(), &join(prefixes_l(&pre, false, &label)?, &base));
            let mut all: Vec<i32> = e.iter().chain(&y).copied().collect();
            all.sort_unstable();
            // Lowest locant for the attachment first, then hydro/ene, then prefixes.
            let mut lead = vec![pos as i32 + 1];
            lead.extend(all);
            let key = (lead, e, Self::order_key(&pre, &name));
            if top.as_ref().is_none_or(|t| key < t.0) {
                let compound = !pre.is_empty() || c.num != usize::MAX || name.starts_with('(') || !iso.is_empty();
                top = Some((key, Sub { name, compound }))
            }
        }
        top.map(|t| t.1)
    }
}

/// Systematic name of a single structure, or None when the structure is
/// outside the supported subset (see [`name_or_reason`]).
pub fn name(d: &Doc) -> Option<String> {
    name_or_reason(d).ok()
}

/// Why a structure has no name: "not supported: coordination compound" …
fn reason(d: &Doc) -> String {
    let why = if let Some(i) = d.atoms.iter().position(|a| !NONMETALS.contains(&a.e.as_str())) {
        if d.bonds.iter().any(|b| b.0 == i || b.1 == i) {
            "coordination compound"
        } else {
            "salt or inorganic compound"
        }
    } else if crate::query::has_query(d) {
        "query structure"
    } else if d.atoms.iter().any(|a| a.isotope != 0 || !a.radical.absent()) {
        "isotopes or radicals"
    } else if d.atoms.iter().any(|a| a.q != 0) {
        "charged species"
    } else if !d.atoms.is_empty() && d.component(0).len() != d.atoms.len() {
        "more than one fragment"
    } else {
        "structure class"
    };
    format!("not supported: {why}")
}

/// Swaps R and S descriptors (for rac-/rel- names the first centre is R).
fn mirror(name: &str) -> String {
    name.chars()
        .map(|c| match c {
            'R' => 'S',
            'S' => 'R',
            c => c,
        })
        .collect()
}

/// Systematic name, or the reason the structure cannot be named.
/// Results are memoized because the Analyze panel asks again every frame.
pub fn name_or_reason(d: &Doc) -> Result<String, String> {
    if d.atoms.is_empty() {
        return Err("not supported: empty structure".into());
    }
    if crate::query::has_query(d) {
        return Err(reason(d));
    }
    let d = &*crate::aromatic::whole_orders(d);
    thread_local! {
        static MEMO: RefCell<HashMap<String, Result<String, String>>> = RefCell::default();
    }
    let mut key = String::new();
    for a in &d.atoms {
        key += &format!(
            "{}{:?}{}{:?}{:?}{:?}{:.1},{:.1};",
            a.e, a.fixed_h, a.q, a.radical, a.isotope, a.stereo_group, a.p.x, a.p.y
        );
    }
    for b in &d.bonds {
        key += &format!("{}-{}-{};", b.0, b.1, b.2);
    }
    for f in &d.stereo_flags {
        key += &format!("{:?}", f.kind);
    }
    key += &format!("z{}", crate::prefs::lookup(|p| p.zwitterion_neutral));
    if let Some(hit) = MEMO.with(|m| m.borrow().get(&key).cloned()) {
        return hit;
    }
    let out = crate::iupac_ext::compute(d);
    MEMO.with(|m| {
        let mut m = m.borrow_mut();
        if m.len() > 256 {
            m.clear()
        }
        m.insert(key, out.clone());
    });
    out
}

/// Name of one connected, uncharged-or-organic-ion structure (the salt,
/// reagent and functional-class layer is `crate::iupac_ext`).
pub(crate) fn compute(d: &Doc) -> Result<String, String> {
    let m = Mol::new(d).ok_or_else(|| reason(d))?;
    let name = m.name().ok_or_else(|| reason(d))?;
    // Pseudo-asymmetric r/s count too, inside descriptor lists only.
    let ch: Vec<char> = name.chars().collect();
    let pseudo = (1..ch.len().saturating_sub(1))
        .filter(|&i| matches!(ch[i], 'r' | 's') && (ch[i - 1].is_ascii_digit() || ch[i - 1] == '(') && matches!(ch[i + 1], ',' | ')'))
        .count();
    let shown = name.chars().filter(|c| matches!(c, 'R' | 'S' | 'E' | 'Z')).count() + pseudo;
    if shown != m.stereo_count() {
        return Err("not supported: stereochemistry outside the parent structure".into());
    }
    if (0..m.el.len()).any(|a| m.iso[a] != 0 || m.hiso[a] != [0, 0]) && !isotopes_round_trip(d, &name) {
        return Err("not supported: isotope in this position".into());
    }
    // Enhanced stereo: one "and" group (or racemic flag) gives rac-, one
    // "or" group (or relative flag) gives rel-.
    use crate::enhanced::{FlagKind, StereoGroup};
    let st = d.stereo();
    let groups: Vec<Option<StereoGroup>> = st
        .centres
        .iter()
        .filter(|c| c.1.is_some())
        .map(|c| d.atoms[c.0].stereo_group)
        .collect();
    let flag = d.stereo_flags.first().map(|f| f.kind);
    let kind = if groups.is_empty() {
        None
    } else if groups.iter().all(|g| matches!(g, Some(StereoGroup::And(_)))) && groups.windows(2).all(|w| w[0] == w[1]) {
        Some("rac")
    } else if groups.iter().all(|g| matches!(g, Some(StereoGroup::Or(_)))) && groups.windows(2).all(|w| w[0] == w[1]) {
        Some("rel")
    } else if groups.iter().all(Option::is_none) {
        match flag {
            Some(FlagKind::Racemic) => Some("rac"),
            Some(FlagKind::Relative) => Some("rel"),
            _ => None,
        }
    } else {
        None
    };
    Ok(match kind {
        None => name,
        Some(k) => {
            let first = name.chars().find(|c| matches!(c, 'R' | 'S'));
            let body = if first == Some('S') { mirror(&name) } else { name };
            // The prefix goes in front of the word that carries the first
            // descriptor (after ester words, before "… chloride").
            let at = body.find(['R', 'S']).and_then(|i| body[..i].rfind(' ').map(|j| j + 1)).unwrap_or(0);
            format!("{}{k}-{}", &body[..at], &body[at..])
        }
    })
}

/// Isotope descriptors are only trusted when the name reads back to a
/// structure with the same labels that names the same way.
fn isotopes_round_trip(d: &Doc, name: &str) -> bool {
    thread_local! {
        static DEPTH: Cell<u32> = const { Cell::new(0) };
    }
    if DEPTH.with(|x| x.get()) > 0 {
        return true;
    }
    DEPTH.with(|x| x.set(1));
    let ok = (|| {
        let back = Doc::from_smiles(&parse(name)?).ok()?;
        let labels = |d: &Doc| {
            let mut v: Vec<(String, u16)> = d.atoms.iter().filter(|a| a.isotope != 0).map(|a| (a.e.clone(), a.isotope)).collect();
            v.sort();
            v
        };
        (labels(&back) == labels(d) && compute(&back).ok()? == compute(d).ok()?).then_some(())
    })()
    .is_some();
    DEPTH.with(|x| x.set(0));
    ok
}

/// Name of the group rooted at `root` (attached at `from`) of a structure
/// the namer accepts: "phenyl", "(4-methoxyphenyl)", "isopropyl".
pub(crate) fn group_name(d: &Doc, root: usize, from: usize) -> Option<(String, bool)> {
    let m = Mol::new(d)?;
    let map = |i: usize| (0..d.atoms.len()).filter(|&k| d.atoms[k].e != "H").position(|k| k == i);
    let s = m.sub(map(root)?, map(from)?)?;
    Some((s.name, s.compound))
}

/// Doc atom indices of the principal characteristic groups when they are
/// ketones or aldehydes (functional-class oximes and hydrazones).
pub(crate) fn carbonyl_sites(d: &Doc) -> Option<Vec<usize>> {
    let m = Mol::new(d)?;
    let p = m.principal()?;
    if !matches!(p, Ketone | Aldehyde) {
        return None;
    }
    let heavy: Vec<usize> = (0..d.atoms.len()).filter(|&k| d.atoms[k].e != "H").collect();
    Some((0..m.el.len()).filter(|&a| m.fc[a] == Some(p)).map(|a| heavy[a]).collect())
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
    /// Ring system with fixed numbering; `at` is the attachment atom index.
    Sys {
        sk: crate::ringsys::Skeleton,
        at: usize,
        double: bool,
    },
    /// Heteroatom groups; substituents attach to the central atom.
    Center(Center),
    /// =N– (imino, hydroxyimino …); substituents attach to the nitrogen.
    Imino,
    /// –N⁺H₃ (azaniumyl); substituents attach to the nitrogen.
    Azaniumyl,
    /// –O–O–R and –O–OH.
    Peroxy(Box<Tree>),
    Hydroperoxy,
    /// –N=N–R.
    Diazenyl(Box<Tree>),
    /// Collapsed groups: azido, isocyanato, cyanato, nitroso …
    Group(&'static str),
    /// Ionic groups: –O⁻, –COO⁻, –SO₃⁻.
    Oxido,
    Carboxylato,
    Sulfonato,
    /// –C(=NH)NH₂.
    Carbamimidoyl,
    /// ²H or ³H replacing a hydrogen ("deuterio").
    Hydron(u16),
}
/// Isotopic descriptor item: locants (empty: any position), element,
/// mass number and count, from "(1,1-²H₂)" or "(¹³C)".
#[derive(Clone, Debug, PartialEq)]
pub(crate) struct IsoSpec {
    locs: Vec<usize>,
    el: &'static str,
    mass: u16,
    count: usize,
}
/// Parents named as functional parents (R5-2).
#[derive(Clone, Copy, Debug, PartialEq)]
enum Func {
    Urea,
    Guanidine,
    /// Carbamate ester (true) or carbamic acid.
    Carbamate(bool),
    Diazene,
    Ammonium,
    CarbamoylHalide,
}
#[derive(Clone, Copy, Debug, PartialEq)]
enum Center {
    Sulfanyl,
    Sulfonyl,
    Sulfinyl,
    Sulfo,
    Sulfamoyl,
    Phosphono,
    Phosphoryl,
    Phosphanyl,
    Silyl,
    Borono,
}
/// Static element symbols for built atoms.
pub(crate) fn sym(e: &str) -> Option<&'static str> {
    const ALL: [&str; 25] = [
        "C", "N", "O", "S", "P", "Si", "B", "F", "Cl", "Br", "I", "H", "Li", "Na", "K", "Rb", "Cs", "Mg", "Ca", "Sr",
        "Ba", "Zn", "Ag", "Al", "Cu",
    ];
    ALL.into_iter().find(|&x| x == e)
}
/// Atoms of a fixed-numbering skeleton in numeric locant order
/// (usize::MAX where a number is missing); letters (4a …) are not addressable.
fn numeric_order(labels: &[String], atoms: &[usize]) -> Vec<usize> {
    let max = labels.iter().filter_map(|l| l.parse::<usize>().ok()).max().unwrap_or(0);
    (1..=max)
        .map(|k| labels.iter().position(|l| *l == k.to_string()).map_or(usize::MAX, |i| atoms[i]))
        .collect()
}
#[derive(Clone, Debug)]
struct Tree {
    base: Base,
    /// (locant, substituent); locant 0 is N.
    subs: Vec<(usize, Tree)>,
    /// Isotopic labels of this group ("(²H₃)methyl").
    iso: Vec<IsoSpec>,
}
impl Tree {
    fn leaf(base: Base) -> Tree {
        Tree {
            base,
            subs: vec![],
            iso: vec![],
        }
    }
    fn chain(n: usize, enes: Vec<usize>, subs: Vec<(usize, Tree)>) -> Tree {
        Tree {
            iso: vec![],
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
    /// Ring system parent (replaces the chain/monocycle skeleton).
    sys: Option<crate::ringsys::Skeleton>,
    /// Silane, phosphane, borane or phosphonic/boronic acid parents:
    /// element and the group around it.
    center: Option<(&'static str, Option<bool>)>,
    /// Urea, guanidine, carbamate, diazene and ammonium parents.
    func: Option<Func>,
}
impl Spec {
    fn plain(n: usize, ring: bool, benzene: bool, enes: Vec<usize>, ynes: Vec<usize>, suffix: Option<(Class, Vec<usize>)>) -> Spec {
        Spec {
            n,
            ring,
            benzene,
            enes,
            ynes,
            suffix,
            sys: None,
            center: None,
            func: None,
        }
    }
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
fn ending(r: &str, n: usize, ring: bool, acyl: bool) -> Option<Option<(Class, Vec<usize>)>> {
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
        let found = CLASSES.into_iter().chain(acyl.then_some(AcylHalide)).find(|c| {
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

/// A molecular graph built from a name (one or more fragments).
#[derive(Default, Clone)]
pub(crate) struct Mg {
    pub(crate) el: Vec<&'static str>,
    pub(crate) q: Vec<i32>,
    pub(crate) bonds: Vec<(usize, usize, u8)>,
    /// Mass numbers (0: natural) and radical centres.
    pub(crate) iso: Vec<u16>,
    pub(crate) rad: Vec<bool>,
    /// Heteroatoms of suffix groups, for "methan(²H)ol".
    suffix_het: Vec<usize>,
}
impl Mg {
    pub(crate) fn add(&mut self, e: &'static str) -> usize {
        self.el.push(e);
        self.q.push(0);
        self.iso.push(0);
        self.rad.push(false);
        self.el.len() - 1
    }
    pub(crate) fn bond(&mut self, a: usize, b: usize, o: u8) {
        self.bonds.push((a, b, o))
    }
    /// Appends another graph; returns the index offset of its atoms.
    pub(crate) fn merge(&mut self, other: &Mg) -> usize {
        let k = self.el.len();
        self.el.extend(&other.el);
        self.q.extend(&other.q);
        self.iso.extend(&other.iso);
        self.rad.extend(&other.rad);
        self.bonds.extend(other.bonds.iter().map(|&(a, b, o)| (a + k, b + k, o)));
        k
    }
    /// The graph without atom `x` (bonds to it dropped).
    pub(crate) fn without(&self, x: usize) -> Mg {
        let mut out = Mg::default();
        for i in 0..self.el.len() {
            if i != x {
                let j = out.add(self.el[i]);
                out.q[j] = self.q[i];
                out.iso[j] = self.iso[i];
                out.rad[j] = self.rad[i];
            }
        }
        let m = |i: usize| if i > x { i - 1 } else { i };
        out.bonds = self.bonds.iter().filter(|b| b.0 != x && b.1 != x).map(|&(a, b, o)| (m(a), m(b), o)).collect();
        out
    }
    pub(crate) fn neighbours(&self, a: usize) -> Vec<(usize, u8)> {
        self.bonds
            .iter()
            .filter(|b| b.0 == a || b.1 == a)
            .map(|b| (b.0 + b.1 - a, b.2))
            .collect()
    }
    pub(crate) fn hang(&mut self, at: usize, e: &'static str, o: u8) -> usize {
        let x = self.add(e);
        self.bond(at, x, o);
        x
    }
    /// Remaining bonding capacity of atom `a`.
    fn free(&self, a: usize) -> i32 {
        let oxo = self
            .bonds
            .iter()
            .filter(|b| (b.0 == a || b.1 == a) && b.2 == 2 && self.el[b.0 + b.1 - a] == "O")
            .count() as i32;
        let cap = match self.el[a] {
            "C" | "Si" => 4 - i32::from(self.rad[a]),
            "N" => 3 + self.q[a],
            "O" => 2 + self.q[a] - i32::from(self.rad[a]),
            "S" => 2 + 2 * oxo,
            "P" => 3 + 2 * oxo,
            "B" | "Al" => 3,
            "Mg" | "Ca" | "Sr" | "Ba" | "Zn" => 2,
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
            skel.iter().copied().find(|&a| a != usize::MAX && self.free(a) >= o as i32)
        } else {
            skel.get(l.checked_sub(1)?).copied().filter(|&a| a != usize::MAX)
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
    /// Adds a ring system skeleton; returns its atoms in skeleton order.
    fn system(&mut self, sk: &crate::ringsys::Skeleton) -> Option<Vec<usize>> {
        let mut atoms = vec![];
        for e in &sk.el {
            atoms.push(self.add(sym(e)?))
        }
        for &(a, b, o) in &sk.bonds {
            self.bond(atoms[a], atoms[b], o)
        }
        Some(atoms)
    }
    /// Builds a heteroatom group; returns the attachment atom and the atom
    /// that carries its substituents.
    fn center(&mut self, c: Center) -> (usize, Option<usize>) {
        let (e, oxo, oh) = match c {
            Center::Sulfanyl => ("S", 0, 0),
            Center::Sulfonyl => ("S", 2, 0),
            Center::Sulfinyl => ("S", 1, 0),
            Center::Sulfo => ("S", 2, 1),
            Center::Sulfamoyl => ("S", 2, 0),
            Center::Phosphono => ("P", 1, 2),
            Center::Phosphoryl => ("P", 1, 0),
            Center::Phosphanyl => ("P", 0, 0),
            Center::Silyl => ("Si", 0, 0),
            Center::Borono => ("B", 0, 2),
        };
        let x = self.add(e);
        for _ in 0..oxo {
            self.hang(x, "O", 2);
        }
        for _ in 0..oh {
            self.hang(x, "O", 1);
        }
        match c {
            Center::Sulfamoyl => (x, Some(self.hang(x, "N", 1))),
            Center::Sulfo | Center::Phosphono | Center::Borono => (x, None),
            _ => (x, Some(x)),
        }
    }
    /// Adds a suffix group to carbon `at`; records the amide/amine N and ester O atoms.
    fn group(&mut self, at: usize, c: Class, n_atom: &mut Option<usize>, ester_o: &mut Vec<usize>, halide: &'static str) -> Option<()> {
        let before = self.el.len();
        match c {
            Acid => {
                self.hang(at, "O", 2);
                self.hang(at, "O", 1);
            }
            Ester => {
                self.hang(at, "O", 2);
                ester_o.push(self.hang(at, "O", 1));
            }
            Carboxylate => {
                self.hang(at, "O", 2);
                let o = self.hang(at, "O", 1);
                self.q[o] = -1;
            }
            AcylHalide => {
                self.hang(at, "O", 2);
                self.hang(at, sym(halide)?, 1);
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
            Imine => {
                let n = self.hang(at, "N", 2);
                n_atom.get_or_insert(n);
            }
            Alcohol => {
                self.hang(at, "O", 1);
            }
            Olate => {
                let o = self.hang(at, "O", 1);
                self.q[o] = -1;
            }
            Amine | Aminium => {
                let n = self.hang(at, "N", 1);
                if c == Aminium {
                    self.q[n] = 1
                }
                n_atom.get_or_insert(n);
            }
            Thiol => {
                self.hang(at, "S", 1);
            }
            SulfonicAcid | Sulfonamide | Sulfonate => {
                let s = self.hang(at, "S", 1);
                self.hang(s, "O", 2);
                self.hang(s, "O", 2);
                if c == Sulfonamide {
                    let n = self.hang(s, "N", 1);
                    n_atom.get_or_insert(n);
                } else {
                    let o = self.hang(s, "O", 1);
                    if c == Sulfonate {
                        self.q[o] = -1
                    }
                }
            }
            Carbamate | Urea | Guanidine => return None,
        }
        self.suffix_het.extend((before..self.el.len()).filter(|&a| self.el[a] != "C"));
        Some(())
    }
    /// Applies isotopic labels to `skel` (locant order); unlabelled
    /// positions fill the first atoms with room. `reserve` keeps bonding
    /// capacity on an attachment atom.
    fn label(&mut self, specs: &[IsoSpec], skel: &[usize], reserve: (usize, u8)) -> Option<()> {
        for sp in specs {
            let room = |m: &Mg, a: usize| m.free(a) - if a == reserve.0 { reserve.1 as i32 } else { 0 };
            if sp.el == "H" {
                let mut targets = vec![];
                if sp.locs.is_empty() {
                    let mut left = sp.count;
                    for &a in skel {
                        if a == usize::MAX {
                            continue;
                        }
                        let k = (room(self, a).max(0) as usize).min(left);
                        targets.extend(std::iter::repeat_n(a, k));
                        left -= k;
                    }
                    if left > 0 {
                        return None;
                    }
                } else {
                    if sp.locs.len() != sp.count {
                        return None;
                    }
                    for &l in &sp.locs {
                        targets.push(*skel.get(l.checked_sub(1)?).filter(|&&a| a != usize::MAX)?)
                    }
                }
                for a in targets {
                    if room(self, a) < 1 {
                        return None;
                    }
                    let h = self.hang(a, "H", 1);
                    self.iso[h] = sp.mass;
                }
            } else {
                let atoms: Vec<usize> = if sp.locs.is_empty() {
                    skel.iter().copied().filter(|&a| a != usize::MAX && self.el[a].eq_ignore_ascii_case(sp.el) && self.iso[a] == 0).take(sp.count).collect()
                } else {
                    sp.locs.iter().map(|&l| skel.get(l.wrapping_sub(1)).copied()).collect::<Option<Vec<_>>>()?
                };
                if atoms.len() != sp.count {
                    return None;
                }
                for a in atoms {
                    if a == usize::MAX || !self.el[a].eq_ignore_ascii_case(sp.el) || self.iso[a] != 0 {
                        return None;
                    }
                    self.iso[a] = sp.mass;
                }
            }
        }
        Some(())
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
                self.group(c, Acid, &mut None, &mut vec![], "")?;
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
                self.group(c, Amide, &mut n_atom, &mut vec![], "")?;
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
            Base::Sys { sk, at, double } => {
                let atoms = self.system(sk)?;
                skel = numeric_order(&sk.labels, &atoms);
                (*atoms.get(*at)?, if *double { 2 } else { 1 })
            }
            Base::Center(c) => {
                let (x, carrier) = self.center(*c);
                n_atom = carrier;
                if carrier.is_none() && !t.subs.is_empty() {
                    return None;
                }
                (x, 1)
            }
            Base::Imino => {
                let n = self.add("N");
                n_atom = Some(n);
                (n, 2)
            }
            Base::Azaniumyl => {
                let n = self.add("N");
                self.q[n] = 1;
                n_atom = Some(n);
                (n, 1)
            }
            Base::Hydroperoxy => {
                let o = self.add("O");
                self.hang(o, "O", 1);
                (o, 1)
            }
            Base::Peroxy(i) | Base::Diazenyl(i) => {
                let peroxy = matches!(t.base, Base::Peroxy(_));
                let e = if peroxy { "O" } else { "N" };
                let a = self.add(e);
                let b = self.hang(a, e, if peroxy { 1 } else { 2 });
                let (r, k) = self.tree(i)?;
                if k != 1 {
                    return None;
                }
                self.bond(b, r, 1);
                (a, 1)
            }
            Base::Group(g) => {
                let (x, rest): (&'static str, &[(&'static str, u8, i32)]) = match *g {
                    "isocyanato" => ("N", &[("C", 2, 0), ("O", 2, 0)]),
                    "isothiocyanato" => ("N", &[("C", 2, 0), ("S", 2, 0)]),
                    "cyanato" => ("O", &[("C", 1, 0), ("N", 3, 0)]),
                    "thiocyanato" => ("S", &[("C", 1, 0), ("N", 3, 0)]),
                    "azido" => ("N", &[("N", 2, 1), ("N", 2, -1)]),
                    _ => ("N", &[("O", 2, 0)]),
                };
                let first = self.add(x);
                let mut at = first;
                for &(e, o, q) in rest {
                    at = self.hang(at, e, o);
                    self.q[at] = q;
                }
                (first, 1)
            }
            Base::Oxido => {
                let o = self.add("O");
                self.q[o] = -1;
                (o, 1)
            }
            Base::Carboxylato => {
                let c = self.add("C");
                self.group(c, Carboxylate, &mut None, &mut vec![], "")?;
                (c, 1)
            }
            Base::Sulfonato => {
                let s = self.add("S");
                self.hang(s, "O", 2);
                self.hang(s, "O", 2);
                let o = self.hang(s, "O", 1);
                self.q[o] = -1;
                (s, 1)
            }
            Base::Carbamimidoyl => {
                let c = self.add("C");
                self.hang(c, "N", 2);
                self.hang(c, "N", 1);
                (c, 1)
            }
            Base::Hydron(m) => {
                let h = self.add("H");
                self.iso[h] = *m;
                (h, 1)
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
        if !t.iso.is_empty() {
            let atoms = if skel.is_empty() { vec![root] } else { skel };
            self.label(&t.iso, &atoms, (root, order))?;
        }
        Some((root, order))
    }
    pub(crate) fn smiles(&self) -> Option<String> {
        let mut d = Doc::default();
        for (i, e) in self.el.iter().enumerate() {
            let k = d.add(eframe::egui::vec2(i as f32 * L, 0.), e);
            d.atoms[k].q = self.q[i];
            d.atoms[k].isotope = self.iso[i];
            if self.rad[i] {
                d.atoms[k].radical = crate::atoms::Radical::Doublet;
            }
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

pub(crate) struct Parser {
    budget: Cell<u32>,
    /// Ester oxygens without an alkyl word become O⁻ ("ethanoate" anion).
    anion: Cell<bool>,
    /// Halogen of an acyl halide name ("ethanoyl chloride").
    halide: Cell<&'static str>,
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
        if s.starts_with('(') {
            if let Some((iso, rest)) = iso_group(s) {
                let rest = rest.strip_prefix('-').unwrap_or(rest);
                if !rest.is_empty() {
                    let mut t = self.sub_full(rest)?;
                    t.iso.extend(iso);
                    return Some(t);
                }
            }
        }
        let methyl = || Tree::chain(1, vec![], vec![]);
        let t = match s {
            "imino" => Tree::leaf(Base::Imino),
            "azaniumyl" => Tree::leaf(Base::Azaniumyl),
            "hydroperoxy" => Tree::leaf(Base::Hydroperoxy),
            "oxido" => Tree::leaf(Base::Oxido),
            "carboxylato" => Tree::leaf(Base::Carboxylato),
            "sulfonato" => Tree::leaf(Base::Sulfonato),
            "carbamimidoyl" => Tree::leaf(Base::Carbamimidoyl),
            "deuterio" => Tree::leaf(Base::Hydron(2)),
            "tritio" => Tree::leaf(Base::Hydron(3)),
            "azido" | "isocyanato" | "isothiocyanato" | "cyanato" | "thiocyanato" | "nitroso" => {
                Tree::leaf(Base::Group(["azido", "isocyanato", "isothiocyanato", "cyanato", "thiocyanato", "nitroso"].into_iter().find(|&g| g == s)?))
            }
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
            "sulfanyl" => Tree::leaf(Base::Center(Center::Sulfanyl)),
            "sulfonyl" => Tree::leaf(Base::Center(Center::Sulfonyl)),
            "sulfinyl" => Tree::leaf(Base::Center(Center::Sulfinyl)),
            "sulfo" => Tree::leaf(Base::Center(Center::Sulfo)),
            "sulfamoyl" => Tree::leaf(Base::Center(Center::Sulfamoyl)),
            "phosphono" => Tree::leaf(Base::Center(Center::Phosphono)),
            "phosphoryl" => Tree::leaf(Base::Center(Center::Phosphoryl)),
            "phosphanyl" => Tree::leaf(Base::Center(Center::Phosphanyl)),
            "silyl" => Tree::leaf(Base::Center(Center::Silyl)),
            "borono" => Tree::leaf(Base::Center(Center::Borono)),
            _ => {
                if let Some(t) = self.ring_yl(s) {
                    return Some(t);
                }
                if let Some(t) = s.strip_suffix("carbonyl").filter(|t| !t.is_empty()) {
                    if let Some(inner) = self.wrapped(t) {
                        return Some(Tree::leaf(match inner.base {
                            Base::Oxy(i) if inner.subs.is_empty() => Base::OxyCarbonyl(i),
                            _ => Base::Carbonyl(Box::new(inner)),
                        }));
                    }
                }
                for (word, peroxy) in [("peroxy", true), ("diazenyl", false)] {
                    if let Some(inner) = s.strip_suffix(word).filter(|t| !t.is_empty()).and_then(|t| self.wrapped(t)) {
                        return Some(Tree::leaf(if peroxy {
                            Base::Peroxy(Box::new(inner))
                        } else {
                            Base::Diazenyl(Box::new(inner))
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
        let benz = |suffix| Some(Spec::plain(6, true, true, vec![], vec![], suffix));
        let func = match s {
            "urea" => Some(Func::Urea),
            "guanidine" => Some(Func::Guanidine),
            "carbamate" => Some(Func::Carbamate(true)),
            "carbamic acid" => Some(Func::Carbamate(false)),
            "diazene" => Some(Func::Diazene),
            "ammonium" => Some(Func::Ammonium),
            "carbamoyl" if !self.halide.get().is_empty() => Some(Func::CarbamoylHalide),
            _ => None,
        };
        if func.is_some() {
            let mut sp = Spec::plain(1, false, false, vec![], vec![], None);
            sp.func = func;
            return Some(sp);
        }
        let acyl = !self.halide.get().is_empty();
        for (word, e, group) in [
            ("silane", "Si", None),
            ("phosphane", "P", None),
            ("borane", "B", None),
            ("phosphonic acid", "P", Some(false)),
            ("phosphonate", "P", Some(true)),
            ("boronic acid", "B", Some(false)),
        ] {
            if s == word {
                let mut sp = Spec::plain(1, false, false, vec![], vec![], None);
                sp.center = Some((e, group));
                return Some(sp);
            }
        }
        for (sk, r) in self.ring_parents(s) {
            let max = numeric_order(&sk.labels, &vec![0; sk.labels.len()]).len();
            if let Some(suffix) = ending(&r, max, true, acyl) {
                let mut sp = Spec::plain(sk.el.len(), true, false, vec![], vec![], suffix);
                sp.sys = Some(sk);
                return Some(sp);
            }
        }
        if let Some(c) = CLASSES.into_iter().chain(acyl.then_some(AcylHalide)).find(|c| c.benzene() == s) {
            return benz(Some((c, vec![1])));
        }
        if let Some(r) = s.strip_prefix("benzene") {
            if r.is_empty() {
                return benz(None);
            }
            if let Some(sfx) = ending(r, 6, true, acyl) {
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
                if let Some(suffix) = ending(r2, n, cyc, acyl) {
                    return Some(Spec::plain(n, cyc, false, enes, ynes, suffix));
                }
            }
        }
        None
    }
    /// Ring system parents at the start of `s` with the text after the
    /// hydride stem: "2,3-dihydro-1h-indene" → (indene skeleton, "e").
    fn ring_parents(&self, s: &str) -> Vec<(crate::ringsys::Skeleton, String)> {
        let mut out: Vec<(crate::ringsys::Skeleton, String)> = vec![];
        for t in crate::ringsys::parent_names() {
            let stem = t.strip_suffix('e').unwrap_or(t);
            let mut from = 0;
            while let Some(i) = s[from..].find(stem) {
                let p = from + i;
                from = p + 1;
                let head = format!("{}{t}", &s[..p]);
                let rest = &s[p + stem.len()..];
                // Cores without a final e (furan) take suffixes directly.
                if t == stem && !(rest.is_empty() || rest.starts_with('-')) {
                    continue;
                }
                let (rest, sat) = ring_ketones(rest);
                if let Some(sk) = crate::ringsys::build_named_sat(&head, &sat) {
                    out.push((sk, if rest.is_empty() { "e".into() } else { rest }))
                }
            }
        }
        out.extend(self.bridged(s).into_iter().map(|(sk, r)| (sk, r.to_string())));
        out
    }
    /// Von Baeyer and spiro hydrides with replacement prefixes:
    /// "7-oxabicyclo(2.2.1)hept-2-ene".
    fn bridged<'a>(&self, s: &'a str) -> Vec<(crate::ringsys::Skeleton, &'a str)> {
        let mut out = vec![];
        self.bridged_into(s, &mut out);
        out
    }
    fn bridged_into<'a>(&self, s: &'a str, out: &mut Vec<(crate::ringsys::Skeleton, &'a str)>) -> Option<()> {
        let open = s.find('(')?;
        let words: Vec<String> = ["spiro".to_string(), "bicyclo".to_string()]
            .into_iter()
            .chain((3..=10).map(|k| format!("{}cyclo", MULT[k])))
            .collect();
        let word = words.iter().filter(|w| s[..open].ends_with(w.as_str())).max_by_key(|w| w.len())?;
        let word_start = open - word.len();
        let close = open + close(&s[open..])?;
        let desc = &s[word_start..=close];
        let repl = s[..word_start].trim_end_matches('-');
        let after = &s[close + 1..];
        for n in (3..STEMS.len()).rev() {
            let Some(r) = after.strip_prefix(STEMS[n]) else { continue };
            let Some(bonds) = crate::ringsys::build_bridged(desc, n) else { continue };
            for (enes, ynes, r2) in unsat(r) {
                let mut el = vec!["C".to_string(); n];
                // Replacement prefixes: "7-oxa", "2,4-dioxa-7-aza".
                let mut ok = true;
                let parts: Vec<&str> = if repl.is_empty() { vec![] } else { repl.split('-').collect() };
                if parts.len() % 2 == 1 {
                    continue;
                }
                for pair in parts.chunks(2) {
                    let Some((locs, "")) = locants(pair[0]) else {
                        ok = false;
                        break;
                    };
                    let Some(w) = pair[1].strip_prefix(MULT[locs.len().min(10)]) else {
                        ok = false;
                        break;
                    };
                    let e = match w {
                        "oxa" => "O",
                        "thia" => "S",
                        "aza" => "N",
                        "phospha" => "P",
                        "sila" => "Si",
                        "bora" => "B",
                        _ => {
                            ok = false;
                            break;
                        }
                    };
                    for l in locs {
                        if l == 0 || l > n {
                            ok = false;
                            break;
                        }
                        el[l - 1] = e.to_string()
                    }
                }
                if !ok || !valid_unsat(n, true, &enes, &ynes) {
                    continue;
                }
                let mut bs: Vec<(usize, usize, u8)> = bonds.iter().map(|&(a, b)| (a, b, 1)).collect();
                for (&l, o) in enes.iter().map(|l| (l, 2)).chain(ynes.iter().map(|l| (l, 3))) {
                    let Some(b) = bs.iter_mut().find(|b| b.0.min(b.1) == l - 1 && b.0.max(b.1) == l) else {
                        ok = false;
                        break;
                    };
                    b.2 = o
                }
                if !ok {
                    continue;
                }
                let sk = crate::ringsys::Skeleton {
                    el,
                    bonds: bs,
                    labels: (1..=n).map(|k| k.to_string()).collect(),
                };
                out.push((sk, r2));
            }
        }
        Some(())
    }
    /// Ring system substituents: "naphthalen-2-yl", "1h-indol-3-yl",
    /// "bicyclo(2.2.1)heptan-2-yl", "piperidin-1-ylidene".
    fn ring_yl(&self, s: &str) -> Option<Tree> {
        let (head, end) = s.rsplit_once('-')?;
        let double = match end {
            "yl" => false,
            "ylidene" => true,
            _ => return None,
        };
        let (hyd, loc) = head.rsplit_once('-')?;
        if loc.is_empty() || !loc.as_bytes()[0].is_ascii_digit() {
            return None;
        }
        for (sk, r) in self.ring_parents(hyd).into_iter().chain(self.ring_parents(&format!("{hyd}e"))) {
            if r != "e" {
                continue;
            }
            let at = sk.labels.iter().position(|l| l == loc)?;
            return Some(Tree::leaf(Base::Sys { sk, at, double }));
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
        let mut words: Vec<&str> = s.split(' ').collect();
        // Acyl halides: "ethanoyl chloride", "ethanedioyl dichloride".
        let mut halides = 0;
        if words.len() >= 2 {
            if let Some((m, el)) = halide_word(words[words.len() - 1]) {
                self.halide.set(el);
                halides = m;
                words.pop();
            }
        }
        let (alkyls, main) = match words.as_slice() {
            [w] => (&[][..], w.to_string()),
            [w, "acid"] => (&[][..], format!("{w} acid")),
            [rest @ .., last] => (rest, last.to_string()),
            [] => return None,
        };
        // Isotopic descriptors: one in front of the parent, one before the suffix.
        let (front, main) = match iso_group(&main) {
            Some((iso, rest)) if !rest.is_empty() => (iso, rest.strip_prefix('-').unwrap_or(rest).to_string()),
            _ => (vec![], main),
        };
        let (tag, main) = suffix_iso(&main);
        let (pre, spec) = self.prefixed(&main, &|p: &Self, t: &str| p.parent(t))?;
        let mut rs = vec![];
        for w in alkyls {
            rs.extend(self.ester_word(w)?)
        }
        let mut mg = Mg::default();
        let (mut n_atom, mut ester_o) = (None, vec![]);
        let skel = if let Some(f) = spec.func {
            match f {
                Func::Urea | Func::Guanidine => {
                    let c = mg.add("C");
                    let n1 = mg.hang(c, "N", 1);
                    let mid = if f == Func::Urea {
                        mg.hang(c, "O", 2);
                        c
                    } else {
                        mg.hang(c, "N", 2)
                    };
                    let n3 = mg.hang(c, "N", 1);
                    vec![n1, mid, n3]
                }
                Func::Carbamate(ester) => {
                    let c = mg.add("C");
                    mg.hang(c, "O", 2);
                    let o = mg.hang(c, "O", 1);
                    if ester {
                        ester_o.push(o)
                    }
                    let n = mg.hang(c, "N", 1);
                    n_atom = Some(n);
                    vec![n]
                }
                Func::Diazene => {
                    let a = mg.add("N");
                    vec![a, mg.hang(a, "N", 2)]
                }
                Func::Ammonium => {
                    let n = mg.add("N");
                    mg.q[n] = 1;
                    n_atom = Some(n);
                    vec![n]
                }
                Func::CarbamoylHalide => {
                    let c = mg.add("C");
                    mg.hang(c, "O", 2);
                    mg.hang(c, sym(self.halide.get())?, 1);
                    let n = mg.hang(c, "N", 1);
                    n_atom = Some(n);
                    vec![n]
                }
            }
        } else if let Some(sk) = &spec.sys {
            let atoms = mg.system(sk)?;
            numeric_order(&sk.labels, &atoms)
        } else if let Some((e, group)) = spec.center {
            let x = mg.add(e);
            if let Some(ester) = group {
                if e == "P" {
                    mg.hang(x, "O", 2);
                }
                for _ in 0..2 {
                    let o = mg.hang(x, "O", 1);
                    if ester {
                        ester_o.push(o)
                    }
                }
            }
            vec![x]
        } else {
            mg.skeleton(spec.n, spec.ring, spec.benzene, &spec.enes, &spec.ynes)?
        };
        let mut acyl = usize::from(spec.func == Some(Func::CarbamoylHalide));
        if let Some((c, at)) = &spec.suffix {
            for &l in at {
                let a = mg.target(&skel, l, 1)?;
                let target = if spec.ring && c.carbon() {
                    mg.hang(a, "C", 1)
                } else {
                    a
                };
                mg.group(target, *c, &mut n_atom, &mut ester_o, self.halide.get())?;
                acyl += usize::from(*c == AcylHalide);
            }
        }
        if acyl != halides {
            return None;
        }
        if rs.is_empty() && self.anion.get() && !ester_o.is_empty() {
            for &o in &ester_o {
                mg.q[o] = -1
            }
            mg.suffix_het.extend(&ester_o);
            ester_o.clear();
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
        mg.label(&front, &skel, (usize::MAX, 0))?;
        let het = mg.suffix_het.clone();
        mg.label(&tag, &het, (usize::MAX, 0))?;
        Some(mg)
    }
    /// A substituent name as a free group: the graph and its attachment atom.
    pub(crate) fn group_tree(&self, s: &str) -> Option<(Mg, usize)> {
        let t = self.wrapped(s).or_else(|| self.sub_full(s))?;
        let mut mg = Mg::default();
        let (root, o) = mg.tree(&t)?;
        (o == 1).then_some((mg, root))
    }
}
/// "chloride" → (1, "Cl"), "dibromide" → (2, "Br").
pub(crate) fn halide_word(w: &str) -> Option<(usize, &'static str)> {
    for m in (1..=4).rev() {
        let Some(r) = w.strip_prefix(MULT[m]) else { continue };
        let el = match r {
            "fluoride" => "F",
            "chloride" => "Cl",
            "bromide" => "Br",
            "iodide" => "I",
            _ => continue,
        };
        return Some((m, el));
    }
    None
}
/// An isotopic descriptor at the start of `s` in normalized form:
/// "(2h3)…", "(1,1-2h2,2-13c)…". Returns the items and the rest.
pub(crate) fn iso_group(s: &str) -> Option<(Vec<IsoSpec>, &str)> {
    let inner = s.strip_prefix('(')?;
    let close = inner.find(')')?;
    let body = &inner[..close];
    let mut out = vec![];
    let mut pending: Vec<usize> = vec![];
    for tok in body.split(',') {
        let (locs_part, nucl) = match tok.rsplit_once('-') {
            Some((l, n)) => (Some(l), n),
            None if tok.bytes().all(|b| b.is_ascii_digit()) && !tok.is_empty() => {
                pending.push(tok.parse().ok()?);
                continue;
            }
            None => (None, tok),
        };
        let mut locs = std::mem::take(&mut pending);
        if let Some(l) = locs_part {
            locs.push(l.parse().ok()?);
        }
        let k = nucl.find(|c: char| !c.is_ascii_digit())?;
        let mass: u16 = nucl[..k].parse().ok().filter(|&m| m > 0)?;
        let rest = &nucl[k..];
        let e_len = rest.find(|c: char| !c.is_ascii_alphabetic()).unwrap_or(rest.len());
        let e = &rest[..e_len];
        let mut cap = e.chars();
        let sym_name: String = cap.next()?.to_ascii_uppercase().to_string() + cap.as_str();
        let el = sym(&sym_name)?;
        let count: usize = if e_len == rest.len() { 1 } else { rest[e_len..].parse().ok()? };
        if count == 0 || count > 40 || !locs.is_empty() && locs.len() != count && el == "H" || locs.contains(&0) {
            return None;
        }
        out.push(IsoSpec { locs, el, mass, count });
    }
    if !pending.is_empty() || out.is_empty() {
        return None;
    }
    Some((out, &inner[close + 1..]))
}
/// Splits an isotopic descriptor written before the suffix
/// ("methan(2h)ol" → "methanol" and the descriptor).
fn suffix_iso(s: &str) -> (Vec<IsoSpec>, String) {
    let mut from = 1;
    while let Some(i) = s.get(from..).and_then(|t| t.find('(')).map(|i| i + from) {
        from = i + 1;
        let before = s[..i].chars().last();
        if !before.is_some_and(|c| c.is_ascii_alphabetic() || c == '-') {
            continue;
        }
        if let Some((iso, rest)) = iso_group(&s[i..]) {
            if !rest.is_empty() && rest.chars().all(|c| c.is_ascii_alphabetic() || c == ' ') {
                return (iso, format!("{}{rest}", &s[..i]));
            }
        }
    }
    (vec![], s.to_string())
}
fn normalize(name: &str) -> Option<String> {
    let s: String = name
        .trim()
        .to_lowercase()
        .chars()
        .map(|c| match c {
            '[' | '{' => '(',
            ']' | '}' => ')',
            c => match SUP.iter().chain(&SUBS).position(|&x| x == c) {
                Some(k) => (b'0' + (k % 10) as u8) as char,
                None => c,
            },
        })
        .collect();
    if s.is_empty() || s.len() > 200 || !s.is_ascii() {
        return None;
    }
    let s = s.split_whitespace().collect::<Vec<_>>().join(" ");
    // Retained simple prefixes ("acetamido", "acetoxy"; R6-3).
    let s = crate::name_style::systematic_prefixes(&s);
    // Common and retained names, replaced at the end of a word.
    let mut words: Vec<String> = s.split(' ').map(String::from).collect();
    for (a, b) in [
        ("acetic acid", "ethanoic acid"),
        ("formic acid", "methanoic acid"),
        ("acetic", "ethanoic"),
        ("acetate", "ethanoate"),
        ("formate", "methanoate"),
        ("acetamide", "ethanamide"),
        ("acetonitrile", "ethanenitrile"),
        ("acetaldehyde", "ethanal"),
        ("acetyl chloride", "ethanoyl chloride"),
        ("acetone", "propan-2-one"),
        ("benzylammonium", "phenylmethanaminium"),
        ("methoxide", "methanolate"),
        ("ethoxide", "ethanolate"),
        ("tert-butoxide", "2-methylpropan-2-olate"),
        ("azobenzene", "1,2-diphenyldiazene"),
    ]
    .into_iter()
    .chain(crate::name_style::WORD_ENDS)
    {
        let n = a.split(' ').count();
        let mut k = 0;
        while k + n <= words.len() {
            let joined = words[k..k + n].join(" ");
            if let Some(head) = joined.strip_suffix(a) {
                let repl = format!("{head}{b}");
                words.splice(k..k + n, repl.split(' ').map(String::from).collect::<Vec<_>>());
            }
            k += 1;
        }
    }
    Some(words.join(" "))
}
/// Ring ketone suffix after a fixed-numbering parent: "-2,6(3h)-dione" →
/// ("-2,6-dione", labels 2, 6 and 3 that carry no ring double bond).
fn ring_ketones(rest: &str) -> (String, Vec<String>) {
    let plain = (rest.to_string(), vec![]);
    let (e, body) = match rest.strip_prefix('e') {
        Some(b) => ("e", b),
        None => ("", rest),
    };
    let Some((locs, tail)) = body.strip_prefix('-').and_then(|r| r.split_once('-')) else {
        return plain;
    };
    if !tail.ends_with("one") || !(1..=6).any(|m| tail == format!("{}one", MULT[m])) {
        return plain;
    }
    let mut sat = vec![];
    let mut clean = vec![];
    for l in locs.split(',') {
        let (l, added) = match l.split_once('(') {
            Some((l, h)) => (l, Some(h.strip_suffix("h)").unwrap_or(h))),
            None => (l, None),
        };
        if l.is_empty() || !l.chars().all(|c| c.is_ascii_alphanumeric()) {
            return plain;
        }
        sat.push(l.to_string());
        clean.push(l.to_string());
        if let Some(h) = added {
            if h.is_empty() || !h.chars().all(|c| c.is_ascii_alphanumeric()) {
                return plain;
            }
            sat.push(h.to_string())
        }
    }
    (format!("{e}-{}-{tail}", clean.join(",")), sat)
}
/// Removes rac-/rel- and CIP descriptors such as "(2r,3s)-" or "(e)-" from a
/// normalized name; returns the rest, the descriptor letters in order and
/// the rac/rel prefix.
fn strip_stereo(s: &str) -> (String, Vec<char>, Option<&'static str>) {
    let mut kind = None;
    let mut s = s.to_string();
    for k in ["rac", "rel"] {
        let tag = format!("{k}-");
        if let Some(r) = s.strip_prefix(&tag) {
            s = r.to_string();
            kind = Some(k)
        } else if let Some(i) = s.find(&format!(" {tag}")) {
            s.replace_range(i + 1..i + 1 + tag.len(), "");
            kind = Some(k)
        }
    }
    let b = s.as_bytes();
    let mut out = String::new();
    let mut letters = vec![];
    let mut i = 0;
    while i < b.len() {
        if b[i] == b'(' {
            // ( [locant] letter {, [locant] letter} ) -
            let mut j = i + 1;
            let mut found = vec![];
            loop {
                while j < b.len() && b[j].is_ascii_digit() {
                    j += 1;
                    if j < b.len() && b[j].is_ascii_lowercase() && j + 1 < b.len() && b[j + 1].is_ascii_lowercase() {
                        j += 1 // fused locant such as 4a
                    }
                }
                if j < b.len() && matches!(b[j], b'r' | b's' | b'e' | b'z') {
                    found.push(b[j].to_ascii_uppercase() as char);
                    j += 1;
                } else {
                    found.clear();
                    break;
                }
                if j < b.len() && b[j] == b',' {
                    j += 1;
                    continue;
                }
                break;
            }
            if !found.is_empty() && j + 1 < b.len() && b[j] == b')' && b[j + 1] == b'-' {
                letters.extend(found);
                i = j + 2;
                continue;
            }
        }
        out.push(b[i] as char);
        i += 1;
    }
    (out, letters, kind)
}

fn build_mg(s: &str) -> Option<Mg> {
    parser().build(s).or_else(|| crate::iupac_ext::build(s))
}
/// Builds a single-component name; with `anion`, ester oxygens without an
/// alkyl word are carboxylate oxygens ("ethanoate").
pub(crate) fn build_with(s: &str, anion: bool) -> Option<Mg> {
    let p = parser();
    p.anion.set(anion);
    p.build(s)
}
/// A fresh parser with its own step budget.
pub(crate) fn parser() -> Parser {
    Parser {
        budget: Cell::new(200_000),
        anion: Cell::new(false),
        halide: Cell::new(""),
    }
}

/// SMILES for a systematic name in the supported subset (stereodescriptors
/// are accepted but SMILES output carries no stereochemistry; see
/// [`parse_doc`]).
pub fn parse(name: &str) -> Option<String> {
    let s = normalize(name)?;
    let (plain, _, _) = strip_stereo(&s);
    build_mg(&plain)?.smiles()
}

/// Structure for a systematic name, with wedges and double-bond geometry
/// for CIP descriptors and an enhanced stereo group for rac-/rel-.
pub fn parse_doc(name: &str) -> Option<Doc> {
    let s = normalize(name)?;
    let (plain, letters, kind) = strip_stereo(&s);
    let mg = build_mg(&plain)?;
    mg.smiles()?;
    let el: Vec<String> = mg.el.iter().map(|e| e.to_string()).collect();
    let mut d = crate::inchi::build_doc(&el, &mg.q, &mg.bonds);
    for (i, a) in d.atoms.iter_mut().enumerate().take(mg.el.len()) {
        a.isotope = mg.iso[i];
        if mg.rad[i] {
            a.radical = crate::atoms::Radical::Doublet;
        }
    }
    if letters.is_empty() {
        return Some(d);
    }
    let st = d.stereo();
    let centres: Vec<usize> = st.centres.iter().map(|c| c.0).collect();
    let dbl: Vec<(usize, usize)> = st.bonds.iter().map(|b| (d.bonds[b.0].0, d.bonds[b.0].1)).collect();
    let k = centres.len() + dbl.len();
    if k != letters.len() || k > 10 {
        return None;
    }
    // One wedge per centre, on a bond to an atom that is not a centre.
    let mut wedges = vec![];
    for &a in &centres {
        let pick = d
            .bonds
            .iter()
            .position(|b| (b.0 == a || b.1 == a) && b.2 == 1 && !centres.contains(&(b.0 + b.1 - a)) && !wedges.contains(&(b.0 + b.1 - a)))
            .or_else(|| d.bonds.iter().position(|b| (b.0 == a || b.1 == a) && b.2 == 1))?;
        let other = d.bonds[pick].0 + d.bonds[pick].1 - a;
        d.bonds[pick] = Bond(a, other, 4);
        wedges.push(pick);
    }
    let target = normalize(name)?;
    let mut fallback = None;
    for mask in 0..(1u32 << k) {
        let mut t = d.clone();
        for (j, &w) in wedges.iter().enumerate() {
            if mask >> j & 1 == 1 {
                t.bonds[w].2 = 5
            }
        }
        for (j, &(x, y)) in dbl.iter().enumerate() {
            if mask >> (centres.len() + j) & 1 == 1 && !crate::inchi::reflect_side(&mut t, x, y) {
                continue;
            }
        }
        if kind.is_some() {
            for &a in &centres {
                t.atoms[a].stereo_group = Some(if kind == Some("rac") {
                    crate::enhanced::StereoGroup::And(1)
                } else {
                    crate::enhanced::StereoGroup::Or(1)
                })
            }
        }
        let Some(got) = self::name(&t) else { continue };
        if normalize(&got).as_deref() == Some(target.as_str()) {
            return Some(t);
        }
        let seq: Vec<char> = got.chars().filter(|c| matches!(c, 'R' | 'S' | 'E' | 'Z')).collect();
        if fallback.is_none() && seq == letters {
            fallback = Some(t)
        }
    }
    fallback
}
