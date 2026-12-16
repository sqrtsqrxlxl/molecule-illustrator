//! pKa estimate for the Chemical Properties window (R5-6).
//!
//! A functional-class lookup, not a prediction model: every acidic or basic
//! site gets the textbook pKa (in water, 25 °C) of its class, with a few
//! additive corrections that do not need Hammett constants:
//!
//! - carboxylic acids: aryl (benzoic 4.2), formic 3.75, −1.5 per halogen on
//!   the α carbon, α-amino acids 2.3;
//! - phenols: −2.85 per nitro group and −0.8 per halogen on the ring;
//! - aliphatic amines (conjugate acids): −1.0 for a benzylic α carbon,
//!   −2.0 for a carbonyl on the α carbon, −1.2 per heteroatom or halogen on
//!   the α or β carbon.
//!
//! The most acidic site is the lowest pKa among O–H, S–H, acidic N–H and
//! protonated nitrogen; the most basic site is the highest conjugate-acid
//! pKa among neutral nitrogen bases and anions (carboxylates, phenoxides).
//! Henry's law and critical constants live in `henry.rs` and `estimates.rs`.
use super::{Mol, B};

/// One estimated site.
#[derive(Clone, Debug, PartialEq)]
pub struct Site {
    pub pka: f64,
    pub class: &'static str,
    /// Atom index in the hydrogen-suppressed graph.
    pub atom: usize,
}
impl Site {
    /// "≈ 4.8 (carboxylic acid, estimate)".
    pub fn text(&self) -> String {
        format!("≈ {:.1} ({}, estimate)", self.pka, self.class)
    }
}

fn halogen(e: &str) -> bool {
    matches!(e, "F" | "Cl" | "Br" | "I")
}
/// Carbon (or sulfur, phosphorus) with a double bond to O or S.
fn oxo(m: &Mol, c: usize) -> bool {
    m.nb(c).iter().any(|&(j, b)| b == B::D && matches!(m.e(j), "O" | "S"))
}
fn carbonyl(m: &Mol, c: usize) -> bool {
    m.e(c) == "C" && oxo(m, c)
}
fn sulfonyl(m: &Mol, s: usize) -> bool {
    m.e(s) == "S" && m.nb(s).iter().filter(|&&(j, b)| b == B::D && m.e(j) == "O").count() >= 2
}
fn nitro(m: &Mol, n: usize) -> bool {
    m.e(n) == "N" && m.nb(n).iter().filter(|&&(j, _)| m.e(j) == "O").count() >= 2
}
/// Atoms of the aromatic rings that contain atom `i`.
fn aromatic_ring_atoms(m: &Mol, i: usize) -> Vec<usize> {
    let mut out = vec![];
    for r in &m.rings {
        if !r.iter().all(|&k| m.arom_bond[k]) {
            continue;
        }
        let atoms = m.ring_atoms(r);
        if atoms.contains(&i) {
            out.extend(atoms)
        }
    }
    out.sort_unstable();
    out.dedup();
    out
}
/// Smallest aromatic ring through atom `i`.
fn smallest_aromatic_ring(m: &Mol, i: usize) -> Option<Vec<usize>> {
    m.rings
        .iter()
        .filter(|r| r.iter().all(|&k| m.arom_bond[k]))
        .map(|r| m.ring_atoms(r))
        .filter(|a| a.contains(&i))
        .min_by_key(|a| a.len())
}
/// Substituents (not ring members) on the atoms of `ring`.
fn substituents(m: &Mol, ring: &[usize]) -> Vec<usize> {
    let mut out = vec![];
    for &a in ring {
        for (j, _) in m.nb(a) {
            if !ring.contains(&j) {
                out.push(j)
            }
        }
    }
    out
}

/// pKa and class of an O–H or S–H at atom `i` (also used for the anion).
fn acid_value(m: &Mol, i: usize) -> Option<(f64, &'static str)> {
    if m.deg(i) != 1 {
        return None;
    }
    let (x, bond) = m.nb(i)[0];
    if bond != B::S {
        return None;
    }
    match m.e(i) {
        "O" => {
            if carbonyl(m, x) {
                if m.h[x] > 0 {
                    return Some((3.75, "carboxylic acid"));
                }
                let others: Vec<usize> = m
                    .nb(x)
                    .iter()
                    .filter(|&&(j, b)| j != i && b == B::S && m.e(j) != "O")
                    .map(|x| x.0)
                    .collect();
                let Some(&y) = others.first() else {
                    // Carbonic acid half ester and similar.
                    return Some((4.8, "carboxylic acid"));
                };
                if m.e(y) == "N" {
                    return None; // carbamic acid: not in the table
                }
                if m.arom[y] {
                    let ring = aromatic_ring_atoms(m, y);
                    let n = substituents(m, &ring).into_iter().filter(|&s| nitro(m, s)).count();
                    return Some(((4.2 - 0.8 * n as f64).max(0.5), "aromatic carboxylic acid"));
                }
                if m.nb(y).iter().any(|&(z, b)| b == B::S && m.e(z) == "N" && !carbonyl_neighbour(m, z, y)) {
                    return Some((2.3, "α-amino acid"));
                }
                let hal = m.nb(y).iter().filter(|&&(z, _)| halogen(m.e(z))).count();
                return Some(((4.76 - 1.5 * hal as f64).max(0.2), "carboxylic acid"));
            }
            if sulfonyl(m, x) {
                return Some((-1.9, "sulfonic acid"));
            }
            if m.e(x) == "P" && oxo(m, x) {
                return Some((2.1, "phosphoric or phosphonic acid"));
            }
            if m.e(x) == "N" {
                if m.nb(x).iter().any(|&(z, b)| b == B::D && m.e(z) == "C") {
                    return Some((11.0, "oxime"));
                }
                if m.nb(x).iter().any(|&(z, _)| carbonyl(m, z)) {
                    return Some((9.0, "hydroxamic acid"));
                }
                return None;
            }
            if m.e(x) == "C" && m.arom[x] {
                let ring = aromatic_ring_atoms(m, x);
                let subs = substituents(m, &ring);
                let n = subs.iter().filter(|&&s| nitro(m, s)).count();
                let hal = subs.iter().filter(|&&s| halogen(m.e(s))).count();
                return Some(((10.0 - 2.85 * n as f64 - 0.8 * hal as f64).max(0.3), "phenol"));
            }
            if m.e(x) == "C" && m.nb(x).iter().all(|&(_, b)| b == B::S) {
                return Some((16.0, "alcohol"));
            }
            None
        }
        "S" => {
            if m.e(x) == "C" && m.arom[x] {
                Some((6.6, "thiophenol"))
            } else if m.e(x) == "C" && !oxo(m, x) {
                Some((10.5, "thiol"))
            } else {
                None
            }
        }
        _ => None,
    }
}
/// True when nitrogen `n` carries a carbonyl other than `except` (an amide).
fn carbonyl_neighbour(m: &Mol, n: usize, except: usize) -> bool {
    m.nb(n).iter().any(|&(z, _)| z != except && (carbonyl(m, z) || sulfonyl(m, z)))
}

/// Acidic N–H of a neutral nitrogen: sulfonamides, imides, tetrazoles.
fn nh_acid_value(m: &Mol, i: usize) -> Option<(f64, &'static str)> {
    if m.arom[i] {
        let ring = smallest_aromatic_ring(m, i)?;
        let n = ring.iter().filter(|&&a| m.e(a) == "N").count();
        return (ring.len() == 5 && n == 4).then_some((4.9, "tetrazole"));
    }
    let nb = m.nb(i);
    if nb.iter().any(|&(z, _)| sulfonyl(m, z)) {
        return Some((10.1, "sulfonamide"));
    }
    if nb.iter().filter(|&&(z, _)| carbonyl(m, z)).count() >= 2 {
        return Some((9.6, "imide"));
    }
    None
}

/// Conjugate-acid pKa of nitrogen `i` as a base, with the base's and the
/// cation's class names. `extra_h` is the hydrogen added by protonation
/// (1 for a drawn cation, 0 for the neutral base).
fn base_value(m: &Mol, i: usize, extra_h: i32) -> Option<(f64, &'static str, &'static str)> {
    let h = m.h[i] - extra_h;
    let nb = m.nb(i);
    if nb.iter().any(|&(_, b)| b == B::T) || nitro(m, i) || nb.iter().any(|&(z, _)| m.e(z) == "O") {
        return None;
    }
    if nb.iter().any(|&(z, b)| b != B::D && (carbonyl(m, z) || sulfonyl(m, z))) {
        return None; // amide, carbamate, sulfonamide
    }
    if m.arom[i] {
        // Pyrrole-type nitrogen (lone pair in the ring) is not basic.
        if h > 0 || m.deg(i) >= 3 {
            return None;
        }
        let ring = smallest_aromatic_ring(m, i)?;
        let n = ring.iter().filter(|&&a| m.e(a) == "N").count();
        let other_hetero = ring.iter().any(|&a| matches!(m.e(a), "O" | "S"));
        return Some(match (ring.len(), n, other_hetero) {
            (6, 1, _) => (5.2, "pyridine", "pyridinium"),
            (6, _, _) => (1.3, "diazine", "diazinium"),
            (5, 2, false) => (7.0, "imidazole", "imidazolium"),
            (5, 1, true) => (1.5, "oxazole or thiazole", "azolium"),
            (5, _, _) => (2.2, "triazole", "triazolium"),
            _ => return None,
        });
    }
    if let Some(&(c, _)) = nb.iter().find(|&&(z, b)| b == B::D && m.e(z) == "C") {
        let n_on_c = m.nb(c).iter().filter(|&&(z, _)| m.e(z) == "N").count();
        return Some(match n_on_c {
            3.. => (13.6, "guanidine", "guanidinium"),
            2 => (12.4, "amidine", "amidinium"),
            _ => (7.0, "imine", "iminium"),
        });
    }
    if nb.iter().any(|&(_, b)| b != B::S) {
        return None;
    }
    let aryl = nb.iter().filter(|&&(z, _)| m.arom[z]).count();
    if aryl >= 2 {
        return Some((0.8, "diarylamine", "diarylammonium"));
    }
    if aryl == 1 {
        return Some((4.6, "aniline", "anilinium"));
    }
    if nb.iter().any(|&(z, _)| m.e(z) == "N") {
        return Some((8.0, "hydrazine", "hydrazinium"));
    }
    let heavy = m.deg(i);
    let mut pka = match heavy {
        0 => return Some((9.25, "ammonia", "ammonium")),
        1 => 10.6,
        2 => 11.0,
        3 => 10.5,
        _ => return None,
    };
    for &(a, _) in &nb {
        if m.e(a) != "C" {
            continue;
        }
        for (b, _) in m.nb(a) {
            if b == i {
                continue;
            }
            if carbonyl(m, b) {
                pka -= 2.0;
                continue;
            }
            if m.arom[b] {
                pka -= 1.0;
                continue;
            }
            let withdrawing = |x: usize| matches!(m.e(x), "O" | "N" | "S") || halogen(m.e(x));
            if withdrawing(b) {
                pka -= 1.2;
                continue;
            }
            // Heteroatoms and halogens on the β carbon.
            let beta = m.nb(b).iter().filter(|&&(c, _)| c != a && c != i && withdrawing(c)).count();
            pka -= 1.2 * beta as f64
        }
    }
    let class = match heavy {
        1 => ("primary amine", "primary ammonium"),
        2 => ("secondary amine", "secondary ammonium"),
        _ => ("tertiary amine", "tertiary ammonium"),
    };
    Some((pka.max(0.), class.0, class.1))
}

/// (most acidic site, most basic site) of the molecule.
pub fn estimate(m: &Mol) -> (Option<Site>, Option<Site>) {
    let mut acid: Option<Site> = None;
    let mut base: Option<Site> = None;
    let offer = |slot: &mut Option<Site>, s: Site, lower: bool| {
        let better = match slot {
            None => true,
            Some(o) => (lower && s.pka < o.pka) || (!lower && s.pka > o.pka),
        };
        if better {
            *slot = Some(s)
        }
    };
    for i in 0..m.n() {
        let (e, q, h) = (m.e(i), m.q[i], m.h[i]);
        match e {
            "O" | "S" if q == 0 && h >= 1 => {
                if let Some((pka, class)) = acid_value(m, i) {
                    offer(&mut acid, Site { pka, class, atom: i }, true)
                }
            }
            "O" | "S" if q == -1 => {
                if let Some((pka, class)) = acid_value(m, i) {
                    offer(&mut base, Site { pka, class, atom: i }, false)
                }
            }
            "N" if q == 0 => {
                if h >= 1 {
                    if let Some((pka, class)) = nh_acid_value(m, i) {
                        offer(&mut acid, Site { pka, class, atom: i }, true)
                    }
                }
                if let Some((pka, class, _)) = base_value(m, i, 0) {
                    offer(&mut base, Site { pka, class, atom: i }, false)
                }
            }
            "N" if q == 1 && h >= 1 => {
                if let Some((pka, _, class)) = base_value(m, i, 1) {
                    offer(&mut acid, Site { pka, class, atom: i }, true)
                }
            }
            _ => {}
        }
    }
    (acid, base)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::model::Doc;
    fn sites(smi: &str) -> (Option<Site>, Option<Site>) {
        estimate(&Mol::new(&crate::aromatic::whole_orders(&Doc::from_smiles(smi).unwrap())))
    }
    fn acid(smi: &str) -> f64 {
        sites(smi).0.unwrap_or_else(|| panic!("no acidic site in {smi}")).pka
    }
    fn base(smi: &str) -> f64 {
        sites(smi).1.unwrap_or_else(|| panic!("no basic site in {smi}")).pka
    }
    #[test]
    fn backlog_ranges() {
        let a = acid("CC(=O)O");
        assert!((4. ..=5.5).contains(&a), "acetic acid {a}");
        let a = acid("Oc1ccccc1");
        assert!((9. ..=10.5).contains(&a), "phenol {a}");
        // Pyridinium drawn as the cation, or pyridine as the base.
        let a = acid("C1=CC=[NH+]C=C1");
        assert!((4.5..=5.8).contains(&a), "pyridinium {a}");
        let b = base("c1ccncc1");
        assert!((4.5..=5.8).contains(&b), "pyridine {b}");
        let a = acid("CC[NH+](CC)CC");
        assert!((10. ..=11.5).contains(&a), "triethylammonium {a}");
        let b = base("CCN(CC)CC");
        assert!((10. ..=11.5).contains(&b), "triethylamine {b}");
        assert_eq!(sites("CC(=O)O").0.unwrap().text(), "≈ 4.8 (carboxylic acid, estimate)");
    }
    #[test]
    fn corrections_and_classes() {
        assert!(acid("ClCC(=O)O") < acid("CC(=O)O"));
        assert!(acid("OC(=O)c1ccccc1") < acid("CC(=O)O"));
        assert!(acid("Oc1ccc(cc1)[N+](=O)[O-]") < acid("Oc1ccccc1") - 2.);
        assert!(acid("CS(=O)(=O)O") < 0.);
        assert!((acid("CCO") - 16.).abs() < 1e-9);
        assert!(base("C1COCCN1") < base("C1CCNCC1") - 2., "morpholine below piperidine");
        assert!((base("Nc1ccccc1") - 4.6).abs() < 1e-9);
        assert!((base("c1c[nH]cn1") - 7.).abs() < 1e-9);
        assert!(base("NC(=N)N") > 13.);
        // Amides, nitriles and pyrrole are not bases; benzene has no site.
        assert!(sites("CC(=O)NC").1.is_none());
        assert!(sites("CC#N").1.is_none());
        assert!(sites("c1cc[nH]c1").1.is_none());
        assert_eq!(sites("c1ccccc1"), (None, None));
        // Glycine: the most acidic site is the carboxylic acid, the most basic the amine.
        let (a, b) = sites("NCC(=O)O");
        assert_eq!(a.unwrap().class, "α-amino acid");
        assert_eq!(b.unwrap().class, "primary amine");
        // Acetate is a base whose conjugate acid is acetic acid.
        let b = sites("CC(=O)[O-]").1.unwrap();
        assert!((4. ..=5.5).contains(&b.pka));
    }
}
