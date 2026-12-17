//! Biopolymer sequences: one- and three-letter peptide input, DNA and RNA strands.
//! Full-atom structures are assembled from residue SMILES fragments (stereocentres
//! are not encoded because the SMILES reader is 2D only). Long chains can be drawn
//! as a bead illustration built from ordinary figures and captions.
use crate::{
    analysis::Analysis,
    captions::{Caption, Face, Format, Justify},
    editor::{Editor, Tool},
    figures::{Figure, FigureKind, Pen},
    files::Result,
    model::{Doc, L},
};
use eframe::egui::*;
use std::collections::BTreeMap;

#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub enum Kind {
    #[default]
    Peptide,
    Dna,
    Rna,
}
impl Kind {
    pub fn name(self) -> &'static str {
        match self {
            Kind::Peptide => "Peptide",
            Kind::Dna => "DNA",
            Kind::Rna => "RNA",
        }
    }
}

/// (one-letter, three-letter, side chain attached to Cα). Proline is handled separately.
pub const AMINO_ACIDS: [(char, &str, &str); 20] = [
    ('A', "Ala", "C"),
    ('R', "Arg", "CCCNC(=N)N"),
    ('N', "Asn", "CC(=O)N"),
    ('D', "Asp", "CC(=O)O"),
    ('C', "Cys", "CS"),
    ('E', "Glu", "CCC(=O)O"),
    ('Q', "Gln", "CCC(=O)N"),
    ('G', "Gly", ""),
    ('H', "His", "CC1=CNC=N1"),
    ('I', "Ile", "C(C)CC"),
    ('L', "Leu", "CC(C)C"),
    ('K', "Lys", "CCCCN"),
    ('M', "Met", "CCSC"),
    ('F', "Phe", "CC1=CC=CC=C1"),
    ('P', "Pro", ""),
    ('S', "Ser", "CO"),
    ('T', "Thr", "C(O)C"),
    ('W', "Trp", "CC1=CNC2=CC=CC=C12"),
    ('Y', "Tyr", "CC1=CC=C(O)C=C1"),
    ('V', "Val", "C(C)C"),
];
/// Nucleobases written from the glycosidic nitrogen (N9 purines, N1 pyrimidines).
fn base(c: char) -> &'static str {
    match c {
        'A' => "N2C=NC3=C2N=CN=C3N",
        'G' => "N2C=NC3=C2N=C(N)NC3=O",
        'C' => "N2C(=O)N=C(N)C=C2",
        'T' => "N2C(=O)NC(=O)C(C)=C2",
        _ => "N2C(=O)NC(=O)C=C2",
    }
}

pub fn three_letter(c: char) -> Option<&'static str> {
    AMINO_ACIDS.iter().find(|a| a.0 == c).map(|a| a.1)
}
fn from_three(s: &str) -> Option<char> {
    AMINO_ACIDS
        .iter()
        .find(|a| a.1.eq_ignore_ascii_case(s))
        .map(|a| a.0)
}

/// Parse user text into one-letter residue codes.
pub fn parse(text: &str, kind: Kind) -> Result<Vec<char>> {
    let t = text.trim();
    if t.is_empty() {
        return Err("Enter a sequence".into());
    }
    let out = match kind {
        Kind::Peptide => parse_peptide(t)?,
        Kind::Dna | Kind::Rna => {
            let allowed: &[char] = if kind == Kind::Dna {
                &['A', 'C', 'G', 'T']
            } else {
                &['A', 'C', 'G', 'U']
            };
            let mut v = vec![];
            for (i, ch) in t.chars().filter(|c| !c.is_whitespace()).enumerate() {
                let u = ch.to_ascii_uppercase();
                if !allowed.contains(&u) {
                    return Err(format!(
                        "'{ch}' at position {} is not a {} nucleotide ({})",
                        i + 1,
                        kind.name(),
                        allowed.iter().collect::<String>()
                    ));
                }
                v.push(u)
            }
            v
        }
    };
    if out.is_empty() {
        return Err("Enter a sequence".into());
    }
    if out.len() > 1000 {
        return Err("Sequences are limited to 1000 residues".into());
    }
    Ok(out)
}
fn parse_peptide(t: &str) -> Result<Vec<char>> {
    let t = t.strip_prefix("H-").unwrap_or(t);
    let t = t.strip_suffix("-OH").unwrap_or(t);
    let compact: String = t.chars().filter(|c| !c.is_whitespace()).collect();
    // "AlaGlySer": capitalised triplets that are all valid codes.
    let glued = compact.len() >= 3
        && compact.len().is_multiple_of(3)
        && compact.is_ascii()
        && compact.as_bytes().chunks(3).all(|c| {
            c[0].is_ascii_uppercase()
                && c[1].is_ascii_lowercase()
                && c[2].is_ascii_lowercase()
                && from_three(std::str::from_utf8(c).unwrap()).is_some()
        });
    if glued {
        return Ok(compact
            .as_bytes()
            .chunks(3)
            .filter_map(|c| from_three(std::str::from_utf8(c).unwrap()))
            .collect());
    }
    if t.contains('-') {
        let mut v = vec![];
        for (i, tok) in t.split('-').map(str::trim).enumerate() {
            if tok.is_empty() {
                return Err(format!("Missing residue at position {}", i + 1));
            }
            v.push(from_three(tok).ok_or_else(|| {
                format!("Unknown three-letter code '{tok}' at position {}", i + 1)
            })?)
        }
        return Ok(v);
    }
    let mut v = vec![];
    for (i, ch) in compact.chars().enumerate() {
        let u = ch.to_ascii_uppercase();
        if three_letter(u).is_none() {
            return Err(format!(
                "'{ch}' at position {} is not one of the 20 standard amino acids",
                i + 1
            ));
        }
        v.push(u)
    }
    Ok(v)
}

fn residue(c: char) -> String {
    if c == 'P' {
        return "N1CCCC1C(=O)".into();
    }
    let side = AMINO_ACIDS.iter().find(|a| a.0 == c).map_or("", |a| a.2);
    if side.is_empty() {
        "NCC(=O)".into()
    } else {
        format!("NC({side})C(=O)")
    }
}
fn nucleoside(c: char, kind: Kind) -> String {
    let b = base(c);
    if kind == Kind::Rna {
        format!("OCC1OC({b})C(O)C1O")
    } else {
        format!("OCC1OC({b})CC1O")
    }
}

/// Neutral, free-terminus SMILES: H2N…COOH peptides, 5'-OH…3'-OH strands.
pub fn smiles(seq: &[char], kind: Kind) -> String {
    match kind {
        Kind::Peptide => seq.iter().map(|&c| residue(c)).collect::<String>() + "O",
        _ => seq
            .iter()
            .map(|&c| nucleoside(c, kind))
            .collect::<Vec<_>>()
            .join("P(=O)(O)"),
    }
}

/// Composition by residue increments, valid for any length.
pub fn composition(seq: &[char], kind: Kind) -> Result<Analysis> {
    let mut counts: BTreeMap<String, i64> = BTreeMap::new();
    let mut cache: BTreeMap<char, Analysis> = BTreeMap::new();
    for &c in seq {
        if let std::collections::btree_map::Entry::Vacant(slot) = cache.entry(c) {
            let free = match kind {
                Kind::Peptide => residue(c) + "O",
                _ => nucleoside(c, kind),
            };
            slot.insert(Doc::from_smiles(&free)?.analyze());
        }
        for (e, n) in &cache[&c].counts {
            *counts.entry(e.clone()).or_default() += *n as i64
        }
    }
    let links = seq.len().saturating_sub(1) as i64;
    let delta: &[(&str, i64)] = match kind {
        // Condensation loses one water per peptide bond.
        Kind::Peptide => &[("H", -2), ("O", -1)],
        // Phosphodiester: + H3PO4 − 2 H2O per link.
        _ => &[("H", -1), ("O", 2), ("P", 1)],
    };
    for (e, d) in delta {
        *counts.entry((*e).into()).or_default() += d * links
    }
    let mut a = Analysis::default();
    for (e, n) in counts {
        if n > 0 {
            a.mass += crate::isotopes::weight(&e) * n as f64;
            a.counts.insert(e, n as usize);
        }
    }
    Ok(a)
}

pub fn helm(seq: &[char], kind: Kind) -> String {
    match kind {
        Kind::Peptide => format!(
            "PEPTIDE1{{{}}}$$$$",
            seq.iter()
                .map(char::to_string)
                .collect::<Vec<_>>()
                .join(".")
        ),
        _ => {
            let sugar = if kind == Kind::Dna { "[dR]" } else { "R" };
            format!(
                "RNA1{{{}}}$$$$",
                seq.iter()
                    .map(|c| format!("{sugar}({c})"))
                    .collect::<Vec<_>>()
                    .join("P.")
            )
        }
    }
}

pub fn three_letter_string(seq: &[char]) -> String {
    seq.iter()
        .filter_map(|&c| three_letter(c))
        .collect::<Vec<_>>()
        .join("-")
}

/// A substituent drawn by relative turns. Each entry is (parent, turn in degrees):
/// parent -1 is the anchor atom; the bond direction is the parent's incoming bond
/// direction rotated by the turn. Atom order and bond orders come from the SMILES.
struct Frag {
    smiles: &'static str,
    turns: &'static [(i8, f32)],
}
const fn frag(smiles: &'static str, turns: &'static [(i8, f32)]) -> Frag {
    Frag { smiles, turns }
}
fn side_chain(c: char) -> Option<Frag> {
    Some(match c {
        'A' => frag("C", &[(-1, 0.)]),
        'S' => frag("CO", &[(-1, 0.), (0, -60.)]),
        'C' => frag("CS", &[(-1, 0.), (0, -60.)]),
        'T' => frag("C(O)C", &[(-1, 0.), (0, 60.), (0, -60.)]),
        'V' => frag("C(C)C", &[(-1, 0.), (0, 60.), (0, -60.)]),
        'L' => frag("CC(C)C", &[(-1, 0.), (0, -60.), (1, 60.), (1, -60.)]),
        'I' => frag("C(C)CC", &[(-1, 0.), (0, 60.), (0, -60.), (2, 60.)]),
        'M' => frag("CCSC", &[(-1, 0.), (0, -60.), (1, 60.), (2, -60.)]),
        'K' => frag(
            "CCCCN",
            &[(-1, 0.), (0, -60.), (1, 60.), (2, -60.), (3, 60.)],
        ),
        'R' => frag(
            "CCCNC(=N)N",
            &[
                (-1, 0.),
                (0, -60.),
                (1, 60.),
                (2, -60.),
                (3, 60.),
                (4, -60.),
                (4, 60.),
            ],
        ),
        'N' => frag("CC(=O)N", &[(-1, 0.), (0, -60.), (1, -60.), (1, 60.)]),
        'D' => frag("CC(=O)O", &[(-1, 0.), (0, -60.), (1, -60.), (1, 60.)]),
        'Q' => frag(
            "CCC(=O)N",
            &[(-1, 0.), (0, -60.), (1, 60.), (2, -60.), (2, 60.)],
        ),
        'E' => frag(
            "CCC(=O)O",
            &[(-1, 0.), (0, -60.), (1, 60.), (2, -60.), (2, 60.)],
        ),
        'F' => frag(
            "CC1=CC=CC=C1",
            &[
                (-1, 0.),
                (0, -60.),
                (1, -60.),
                (2, 60.),
                (3, 60.),
                (4, 60.),
                (5, 60.),
            ],
        ),
        'Y' => frag(
            "CC1=CC=C(O)C=C1",
            &[
                (-1, 0.),
                (0, -60.),
                (1, -60.),
                (2, 60.),
                (3, 60.),
                (4, -60.),
                (4, 60.),
                (6, 60.),
            ],
        ),
        'H' => frag(
            "CC1=CNC=N1",
            &[(-1, 0.), (0, -60.), (1, -54.), (2, 72.), (3, 72.), (4, 72.)],
        ),
        'W' => frag(
            "CC1=CNC2=CC=CC=C12",
            &[
                (-1, 0.),
                (0, -60.),
                (1, -54.),
                (2, 72.),
                (3, 72.),
                (4, -48.),
                (5, 60.),
                (6, 60.),
                (7, 60.),
                (8, 60.),
            ],
        ),
        _ => return None,
    })
}
fn nucleobase(c: char) -> Frag {
    match c {
        'A' => frag(
            "N1C=NC2=C1N=CN=C2N",
            &[
                (-1, 0.),
                (0, -54.),
                (1, 72.),
                (2, 72.),
                (3, 72.),
                (4, -60.),
                (5, -60.),
                (6, -60.),
                (7, -60.),
                (8, 60.),
            ],
        ),
        'G' => frag(
            "N1C=NC2=C1N=C(N)NC2=O",
            &[
                (-1, 0.),
                (0, -54.),
                (1, 72.),
                (2, 72.),
                (3, 72.),
                (4, -60.),
                (5, -60.),
                (6, 60.),
                (6, -60.),
                (8, -60.),
                (9, 60.),
            ],
        ),
        'C' => frag(
            "N1C(=O)N=C(N)C=C1",
            &[
                (-1, 0.),
                (0, -60.),
                (1, -60.),
                (1, 60.),
                (3, 60.),
                (4, -60.),
                (4, 60.),
                (6, 60.),
            ],
        ),
        'T' => frag(
            "N1C(=O)NC(=O)C(C)=C1",
            &[
                (-1, 0.),
                (0, -60.),
                (1, -60.),
                (1, 60.),
                (3, 60.),
                (4, -60.),
                (4, 60.),
                (6, -60.),
                (6, 60.),
            ],
        ),
        _ => frag(
            "N1C(=O)NC(=O)C=C1",
            &[
                (-1, 0.),
                (0, -60.),
                (1, -60.),
                (1, 60.),
                (3, 60.),
                (4, -60.),
                (4, 60.),
                (6, 60.),
            ],
        ),
    }
}
fn dir(deg: f32) -> Vec2 {
    Vec2::angled(deg.to_radians())
}
/// Attach a fragment to `anchor`, its first bond pointing along `first`.
fn place(d: &mut Doc, anchor: usize, first: Vec2, f: &Frag, mirror: bool) -> Result<Vec<usize>> {
    let src = Doc::from_smiles(f.smiles)?;
    if src.atoms.len() != f.turns.len() {
        return Err(format!("Internal fragment mismatch for {}", f.smiles));
    }
    let mut ids: Vec<usize> = vec![];
    let mut heading: Vec<Vec2> = vec![];
    for (atom, &(parent, turn)) in src.atoms.iter().zip(f.turns) {
        let (origin, incoming) = if parent < 0 {
            (d.atoms[anchor].p, first)
        } else {
            let p = parent as usize;
            (d.atoms[ids[p]].p, heading[p])
        };
        let turn = if mirror { -turn } else { turn };
        let v = emath::Rot2::from_angle(turn.to_radians()) * incoming;
        let i = d.add(origin + v * L, &atom.e);
        d.atoms[i].q = atom.q;
        ids.push(i);
        heading.push(v);
    }
    for b in &src.bonds {
        d.link(ids[b.0], ids[b.1], b.2)
    }
    d.link(anchor, ids[0], 1);
    Ok(ids)
}

/// Place a side chain, trying the mirror image when the preferred pose is crowded.
fn place_clear(d: &mut Doc, anchor: usize, first: Vec2, f: &Frag, mirror: bool) -> Result<()> {
    let (atoms, bonds) = (d.atoms.len(), d.bonds.len());
    let clearance = |d: &Doc| {
        (atoms..d.atoms.len())
            .flat_map(|i| {
                (0..atoms)
                    .filter(move |&j| j != anchor)
                    .map(move |j| (i, j))
            })
            .map(|(i, j)| (d.atoms[i].p - d.atoms[j].p).length())
            .fold(f32::INFINITY, f32::min)
    };
    place(d, anchor, first, f, mirror)?;
    let preferred = clearance(d);
    if preferred >= 0.75 * L {
        return Ok(());
    }
    d.atoms.truncate(atoms);
    d.bonds.truncate(bonds);
    place(d, anchor, first, f, !mirror)?;
    if clearance(d) < preferred {
        d.atoms.truncate(atoms);
        d.bonds.truncate(bonds);
        place(d, anchor, first, f, mirror)?;
    }
    Ok(())
}

/// Reflect or swing an already placed side chain about its attachment when that
/// gives it more room (used once a following proline ring has been drawn).
fn flip_if_clearer(d: &mut Doc, ids: std::ops::Range<usize>, anchor: usize, axis: Vec2) {
    let clearance = |d: &Doc| {
        ids.clone()
            .flat_map(|i| {
                (0..d.atoms.len())
                    .filter(|j| *j != anchor && !ids.contains(j))
                    .map(move |j| (i, j))
            })
            .map(|(i, j)| (d.atoms[i].p - d.atoms[j].p).length())
            .fold(f32::INFINITY, f32::min)
    };
    let before = clearance(d);
    if before >= 0.75 * L {
        return;
    }
    let origin = d.atoms[anchor].p;
    let old: Vec<Vec2> = ids.clone().map(|i| d.atoms[i].p).collect();
    let mut best = (before, old.clone());
    for reflect in [false, true] {
        for deg in [0., 15., -15., 30., -30., 45., -45.] {
            if !reflect && deg == 0. {
                continue;
            }
            let rot = emath::Rot2::from_angle(f32::to_radians(deg));
            let pose: Vec<Vec2> = old
                .iter()
                .map(|&p| {
                    let v = p - origin;
                    let v = if reflect {
                        axis * (2. * v.dot(axis)) - v
                    } else {
                        v
                    };
                    origin + rot * v
                })
                .collect();
            for (i, p) in ids.clone().zip(&pose) {
                d.atoms[i].p = *p
            }
            // Penalise larger swings slightly so the natural pose wins ties.
            let c = clearance(d) - f32::abs(deg) * 0.002 * L;
            if c > best.0 + 0.02 * L {
                best = (c, pose)
            }
        }
    }
    for (i, p) in ids.clone().zip(best.1) {
        d.atoms[i].p = p
    }
}

/// Swing crowded terminal atoms (carbonyl O, methyl C, …) about their single
/// neighbour to the nearby angle with the most clearance.
fn declutter(d: &mut Doc) {
    let n = d.atoms.len();
    let mut adj = vec![vec![]; n];
    for b in &d.bonds {
        adj[b.0].push(b.1);
        adj[b.1].push(b.0);
    }
    let clearance = |d: &Doc, i: usize, p: Vec2| {
        (0..n)
            .filter(|&j| j != i && !adj[i].contains(&j))
            .map(|j| (d.atoms[j].p - p).length())
            .fold(f32::INFINITY, f32::min)
    };
    for (i, near) in adj.iter().enumerate() {
        if near.len() != 1 || clearance(d, i, d.atoms[i].p) >= 0.75 * L {
            continue;
        }
        let hub = d.atoms[near[0]].p;
        let v = d.atoms[i].p - hub;
        let mut best = (clearance(d, i, d.atoms[i].p), d.atoms[i].p);
        for step in 1..=4 {
            for sign in [1., -1.] {
                let p = hub + emath::Rot2::from_angle((sign * 15. * step as f32).to_radians()) * v;
                let c = clearance(d, i, p);
                // Prefer small swings: demand a real gain for each extra step.
                if c > best.0 + 0.05 * L {
                    best = (c, p)
                }
            }
        }
        d.atoms[i].p = best.1
    }
}

/// Largest full-atom drawing; longer chains should use the bead illustration.
pub const MAX_ATOMS: usize = 600;

/// Full-atom drawing with a hand-laid zig-zag backbone and template side chains.
/// Peptides run left to right (N to C); nucleic acid strands run top to bottom (5′ to 3′).
pub fn structure(seq: &[char], kind: Kind) -> Result<Doc> {
    let mut d = Doc::default();
    match kind {
        Kind::Peptide => {
            // Turtle walk: `h` is the heading (degrees, y down) of the bond into the
            // current backbone atom. A regular zig-zag alternates between +30 and -30.
            let outward = |a: f32, b: f32| -(dir(a + 180.) + dir(b)).normalized();
            let mut h = 30f32;
            let mut at = Vec2::ZERO;
            let mut previous: Option<usize> = None;
            let mut side: Option<(std::ops::Range<usize>, usize, Vec2)> = None;
            for &c in seq {
                if previous.is_some() {
                    at += dir(h) * L
                }
                let n = d.add(at, "N");
                if let Some(p) = previous {
                    d.link(p, n, 1)
                }
                let (co, into, out) = if c == 'P' {
                    // The pyrrolidine ring takes the free side of N; the chain steps
                    // across the ring so it never meets the neighbouring carbonyls.
                    let s = if h > 0. { -1. } else { 1. };
                    let ca = d.add(at + dir(30. * s) * L, "C");
                    d.link(n, ca, 1);
                    let mut last = ca;
                    for turn in [-42., -114., 174.] {
                        let q = d.add(d.atoms[last].p + dir(turn * s) * L, "C");
                        d.link(last, q, 1);
                        last = q
                    }
                    d.link(last, n, 1);
                    if let Some((ids, anchor, axis)) = side.take() {
                        flip_if_clearer(&mut d, ids, anchor, axis);
                    }
                    let co = d.add(d.atoms[ca].p + dir(90. * s) * L, "C");
                    d.link(ca, co, 1);
                    (co, 90. * s, 30. * s)
                } else {
                    let (h1, h2) = (-h, h);
                    let ca = d.add(at + dir(h1) * L, "C");
                    d.link(n, ca, 1);
                    let co = d.add(d.atoms[ca].p + dir(h2) * L, "C");
                    d.link(ca, co, 1);
                    if let Some(f) = side_chain(c) {
                        let start = d.atoms.len();
                        place_clear(&mut d, ca, outward(h1, h2), &f, h2 > h1)?;
                        side = Some((start..d.atoms.len(), ca, outward(h1, h2)));
                    } else {
                        side = None;
                    }
                    (co, h2, -h2)
                };
                let o = d.add(d.atoms[co].p + outward(into, out) * L, "O");
                d.link(co, o, 2);
                at = d.atoms[co].p;
                h = out;
                previous = Some(co);
                if d.atoms.len() > MAX_ATOMS {
                    break;
                }
            }
            let oh = d.add(at + dir(h) * L, "O");
            d.link(previous.unwrap(), oh, 1);
        }
        Kind::Dna | Kind::Rna => {
            let r = 0.5 / (std::f32::consts::PI / 5.).sin();
            let ring = |deg: f32| dir(deg) * r;
            let (o4, c1, c2, c3, c4) = (ring(-90.), ring(-18.), ring(54.), ring(126.), ring(198.));
            let c5 = c4 + dir(-150.);
            let o5 = c5 + dir(-90.);
            let o3 = c3 + dir(126.);
            let p = o3 + dir(90.);
            // Keep 5′ oxygens of successive units vertically aligned.
            let link = (o5.x - p.x).clamp(-1., 1.).acos();
            let next_o5 = p + Vec2::angled(link);
            let step = vec2(0., next_o5.y - o5.y);
            let mut previous: Option<usize> = None;
            for (u, &c) in seq.iter().enumerate() {
                let at = step * u as f32;
                let mut add = |q: Vec2, e: &str| d.add((at + q) * L, e);
                let ids: Vec<usize> = [
                    (o5, "O"),
                    (c5, "C"),
                    (c4, "C"),
                    (o4, "O"),
                    (c1, "C"),
                    (c2, "C"),
                    (c3, "C"),
                    (o3, "O"),
                ]
                .into_iter()
                .map(|(q, e)| add(q, e))
                .collect();
                let [a5, b5, b4, a4, b1, b2, b3, a3] = ids[..] else {
                    unreachable!()
                };
                for (x, y) in [
                    (a5, b5),
                    (b5, b4),
                    (b4, a4),
                    (a4, b1),
                    (b1, b2),
                    (b2, b3),
                    (b3, b4),
                    (b3, a3),
                ] {
                    d.link(x, y, 1)
                }
                if kind == Kind::Rna {
                    let o2 = d.add((at + c2 + dir(54.)) * L, "O");
                    d.link(b2, o2, 1)
                }
                if let Some(prev) = previous {
                    d.link(prev, a5, 1)
                }
                place(&mut d, b1, dir(-18.), &nucleobase(c), false)?;
                if u + 1 < seq.len() {
                    let phosphorus = d.add((at + p) * L, "P");
                    d.link(a3, phosphorus, 1);
                    let oxo = d.add((at + p + dir(18.)) * L, "O");
                    d.link(phosphorus, oxo, 2);
                    let hydroxy = d.add((at + p + dir(198.)) * L, "O");
                    d.link(phosphorus, hydroxy, 1);
                    previous = Some(phosphorus)
                }
                if d.atoms.len() > MAX_ATOMS {
                    break;
                }
            }
        }
    }
    declutter(&mut d);
    if d.atoms.len() > MAX_ATOMS {
        return Err(format!(
            "The full structure would exceed {MAX_ATOMS} atoms. Insert it as a bead illustration."
        ));
    }
    Ok(d)
}

fn bead_color(c: char, kind: Kind) -> [u8; 3] {
    match kind {
        Kind::Peptide => match c {
            'D' | 'E' => [244, 160, 160],
            'K' | 'R' | 'H' => [150, 185, 245],
            'S' | 'T' | 'C' | 'N' | 'Q' | 'Y' => [160, 220, 170],
            _ => [235, 225, 175],
        },
        _ => match c {
            'A' => [160, 220, 170],
            'C' => [150, 185, 245],
            'G' => [245, 205, 140],
            _ => [244, 160, 160],
        },
    }
}

pub const BEAD_R: f32 = 13.;
pub const BEAD_STEP: f32 = 36.;
pub const ROW_STEP: f32 = 48.;

pub fn bead_center(i: usize, per_row: usize) -> Vec2 {
    let per_row = per_row.max(1);
    let (row, col) = (i / per_row, i % per_row);
    let col = if row % 2 == 0 { col } else { per_row - 1 - col };
    vec2(col as f32 * BEAD_STEP, row as f32 * ROW_STEP)
}

fn label(at: Vec2, text: &str, size: f32, flags: u8) -> Caption {
    Caption(
        at,
        text.into(),
        Format {
            align: Justify::Center,
            runs: vec![(
                text.chars().count(),
                Face {
                    flags,
                    size: Some(size),
                    color: None,
                    ..Default::default()
                },
            )],
            ..Default::default()
        },
    )
}

/// Serpentine bead diagram: filled circles, connecting lines, letters and terminus labels.
pub fn beads(seq: &[char], kind: Kind, per_row: usize) -> Doc {
    let mut d = Doc::default();
    let centers: Vec<_> = (0..seq.len()).map(|i| bead_center(i, per_row)).collect();
    let line = Pen {
        width: 1.5,
        ..Default::default()
    };
    for w in centers.windows(2) {
        let dir = (w[1] - w[0]).normalized();
        d.figures.push(Figure::new(
            FigureKind::Line,
            w[0] + dir * BEAD_R,
            w[1] - dir * BEAD_R,
            line,
        ))
    }
    for (i, (&c, &p)) in seq.iter().zip(&centers).enumerate() {
        let pen = Pen {
            width: 1.2,
            filled: true,
            fill: bead_color(c, kind),
            opacity: 100,
            ..Default::default()
        };
        let r = Vec2::splat(BEAD_R);
        d.figures
            .push(Figure::new(FigureKind::Ellipse, p - r, p + r, pen));
        d.notes.push(label(p, &c.to_string(), 12., 1));
        if (i + 1) % 10 == 0 && i + 1 != seq.len() {
            d.notes.push(label(
                p - vec2(0., BEAD_R + 8.),
                &(i + 1).to_string(),
                8.,
                0,
            ));
        }
    }
    let (start, end) = match kind {
        Kind::Peptide => ("N", "C"),
        _ => ("5′", "3′"),
    };
    let away = |i: usize| -> Vec2 {
        if seq.len() == 1 {
            return if i == 0 { vec2(-1., 0.) } else { vec2(1., 0.) };
        }
        let j = if i == 0 { 1 } else { i - 1 };
        let v = (centers[i] - centers[j]).normalized();
        // Vertical links at row ends: place the label to the side instead.
        if v.x.abs() < 0.5 {
            vec2(
                if (i / per_row.max(1)).is_multiple_of(2) {
                    1.
                } else {
                    -1.
                },
                0.,
            )
        } else {
            v
        }
    };
    let last = seq.len() - 1;
    d.notes
        .push(label(centers[0] + away(0) * (BEAD_R + 12.), start, 11., 1));
    d.notes.push(label(
        centers[last] + away(last) * (BEAD_R + 12.),
        end,
        11.,
        1,
    ));
    d
}

#[derive(Clone)]
pub struct Dialog {
    pub open: bool,
    pub kind: Kind,
    pub text: String,
    pub per_row: usize,
}
impl Default for Dialog {
    fn default() -> Self {
        Self {
            open: false,
            kind: Kind::Peptide,
            text: String::new(),
            per_row: 10,
        }
    }
}

impl Editor {
    /// Merge a drawing to the right of the current content and select it.
    pub fn insert_drawing(&mut self, mut add: Doc) {
        let delta = if self.doc.atoms.is_empty()
            && self.doc.notes.is_empty()
            && self.doc.figures.is_empty()
            && self.doc.arrows.is_empty()
            && self.doc.plates.is_empty()
        {
            -add.bounds().0
        } else {
            vec2(
                self.doc.bounds().1.x - add.bounds().0.x + 60.,
                self.doc.bounds().0.y - add.bounds().0.y,
            )
        };
        let mut d = self.doc.clone();
        let offset = d.atoms.len();
        for mut a in add.atoms.drain(..) {
            a.p += delta;
            d.atoms.push(a)
        }
        for b in add.bonds.drain(..) {
            d.link(b.0 + offset, b.1 + offset, b.2)
        }
        for mut n in add.notes.drain(..) {
            n.0 += delta;
            d.notes.push(n)
        }
        for mut f in add.figures.drain(..) {
            f.center += delta;
            d.figures.push(f)
        }
        self.selection = Default::default();
        self.selection.atoms = (offset..d.atoms.len()).collect();
        self.selection.notes = (self.doc.notes.len()..d.notes.len()).collect();
        self.selection.figures = (self.doc.figures.len()..d.figures.len()).collect();
        self.tool = Tool::Select;
        self.fit = true;
        self.change(d)
    }
    pub fn sequence_ui(&mut self, ctx: &Context) {
        if !self.sequence.open {
            return;
        }
        let mut open = true;
        let mut action: Option<bool> = None;
        Window::new("Insert sequence")
            .open(&mut open)
            .collapsible(false)
            .resizable(false)
            .default_width(420.)
            .show(ctx, |ui| {
                let s = &mut self.sequence;
                ui.horizontal(|ui| {
                    for k in [Kind::Peptide, Kind::Dna, Kind::Rna] {
                        ui.radio_value(&mut s.kind, k, k.name());
                    }
                });
                ui.add(
                    TextEdit::multiline(&mut s.text)
                        .desired_rows(3)
                        .desired_width(400.)
                        .hint_text(match s.kind {
                            Kind::Peptide => "GAS   or   Gly-Ala-Ser",
                            Kind::Dna => "ATGC",
                            Kind::Rna => "AUGC",
                        }),
                );
                ui.small(match s.kind {
                    Kind::Peptide => {
                        "One-letter codes (20 standard amino acids) or three-letter codes separated by hyphens. Free H2N/COOH termini."
                    }
                    Kind::Dna => "A C G T. Linear strand with free 5′-OH and 3′-OH, neutral phosphodiesters.",
                    Kind::Rna => "A C G U. Linear strand with free 5′-OH and 3′-OH, neutral phosphodiesters.",
                });
                ui.separator();
                let parsed = parse(&s.text, s.kind);
                match &parsed {
                    Err(e) => {
                        if !s.text.trim().is_empty() {
                            ui.colored_label(Color32::from_rgb(190, 40, 40), e);
                        }
                    }
                    Ok(seq) => {
                        ui.label(format!("{} residues", seq.len()));
                        if s.kind == Kind::Peptide {
                            ui.small(three_letter_string(seq));
                        }
                        match composition(seq, s.kind) {
                            Ok(a) => {
                                Grid::new("seq_props").num_columns(2).show(ui, |ui| {
                                    ui.label("Formula");
                                    ui.strong(a.formula());
                                    ui.end_row();
                                    ui.label("Average mass");
                                    ui.label(format!("{:.4} g/mol", a.mass));
                                    ui.end_row();
                                    if let Some(m) = a.exact_mass() {
                                        ui.label("Monoisotopic mass");
                                        ui.label(format!("{m:.4} Da"));
                                        ui.end_row();
                                    }
                                });
                            }
                            Err(e) => {
                                ui.colored_label(Color32::from_rgb(190, 40, 40), e);
                            }
                        }
                        if ui.small_button("Copy SMILES").clicked() {
                            ui.ctx().copy_text(smiles(seq, s.kind))
                        }
                        let h = helm(seq, s.kind);
                        ui.horizontal(|ui| {
                            ui.label("HELM");
                            ui.monospace(if h.len() > 60 {
                                format!("{}…", &h[..57])
                            } else {
                                h.clone()
                            });
                            if ui.small_button("Copy").clicked() {
                                ui.ctx().copy_text(h.clone())
                            }
                        });
                    }
                }
                ui.separator();
                ui.horizontal(|ui| {
                    ui.label("Beads per row");
                    ui.add(DragValue::new(&mut s.per_row).range(2..=40));
                });
                ui.add_enabled_ui(parsed.is_ok(), |ui| {
                    ui.horizontal(|ui| {
                        if ui.button("Insert structure").clicked() {
                            action = Some(true)
                        }
                        if ui.button("Insert beads").clicked() {
                            action = Some(false)
                        }
                    });
                });
            });
        if let (Some(full), Ok(seq)) = (action, parse(&self.sequence.text, self.sequence.kind)) {
            let kind = self.sequence.kind;
            let built = if full {
                structure(&seq, kind)
            } else {
                Ok(beads(&seq, kind, self.sequence.per_row))
            };
            match built {
                Ok(d) => {
                    self.insert_drawing(d);
                    self.status = format!("Inserted {} {}", seq.len(), kind.name());
                    open = false
                }
                Err(e) => self.error = Some(e),
            }
        }
        self.sequence.open = open;
    }
}
