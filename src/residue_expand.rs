//! Expand and Contract Residues for a chain with atoms drawn on its
//! residues (R17-3).
//!
//! A chain whose residue carries a hand-drawn substituent (a methyl on the
//! nitrogen of Ile, a Boc on the side chain of Lys) has no HELM of library
//! monomers, so Expand Residues expands it label by label, and labels carry
//! no stereo: every residue of the chain lost its configuration (the
//! S-expand row). Two parts fix that:
//!
//! - [`configure`] runs after the label-by-label expansion
//!   (`biopoly::expand`): each peptide residue that is a library monomer gets
//!   the wedges of that monomer's own built structure (`Monomer::build`, the
//!   structure `helm_build` assembles a chain from) through
//!   `monomer_stereo::configure_like`, the atoms of the residue found by the
//!   expansion's origin map and everything outside it (the next residue, the
//!   drawn substituent) standing in as attachment points. The drawn atoms
//!   stay where the expansion grafted them.
//! - [`contracted_with_extras`] is Contract Residues' second reading: when
//!   the drawing reads as a HELM with inline-SMILES residues, each one is
//!   compared with the library monomers that fit inside it; the atoms left
//!   over (one bond to the monomer each) are looked for in the drawing as
//!   branches with the same formula on the same element, cut off, and the
//!   rest is read again. When every residue is then a library monomer, the
//!   chain is contracted and the cut-off atoms are drawn on their residues
//!   again. The answer is kept only if expanding its labels gives the same
//!   molecule (InChI without the stereo layers) as the drawing.
use crate::biopoly::{self, BioDisplay};
use crate::helm::{Elem, Helm};
use crate::model::{Bond, Doc};
use crate::monomers::PolymerType;
use eframe::egui::Vec2 as V;
use std::collections::HashMap;

// ------------------------------------------------------------- expand

/// Gives each library peptide residue of `residues` (atoms of `before`,
/// the drawing before the label-by-label expansion) the configuration of
/// its monomer, as wedges on `d` (the expanded drawing; `origin[a]` is the
/// atom of `before` that atom `a` came from). Returns the number of
/// stereocentres set.
pub fn configure(d: &mut Doc, before: &Doc, origin: &[usize], residues: &[usize]) -> usize {
    let mut done = 0;
    // Nucleotides built once per label (a strand repeats a few of them).
    let mut nucleotides: HashMap<String, Option<Doc>> = HashMap::new();
    for &i in residues {
        let Some(a) = before.atoms.get(i) else { continue };
        let peptide = crate::residue_lib::monomer_of(&a.e).filter(|m| m.polymer == PolymerType::Peptide).and_then(|m| m.build().ok());
        let lib: &Doc = match peptide {
            Some(b) => &b.doc,
            // A nucleotide residue (R19-P): the structure of its sugar, base
            // and phosphate as its HELM builds them, so a strand expanded
            // label by label (and the export expansion) keeps each sugar's
            // configuration as Expand Residues' strand build does.
            None => match nucleotides.entry(a.e.clone()).or_insert_with(|| nucleotide(&a.e)) {
                Some(doc) => doc,
                None => continue,
            },
        };
        let own: Vec<usize> = (0..d.atoms.len()).filter(|&x| origin.get(x) == Some(&i)).collect();
        if own.len() < 2 || own.len() > 200 {
            continue;
        }
        done += stamp(d, &own, lib);
    }
    done
}

/// The built structure of nucleotide residue `label` (its 5' phosphate, if
/// any, sugar and base), caps included.
fn nucleotide(label: &str) -> Option<Doc> {
    let (p, sugar, base) = crate::nucleotide_parts::parts_of(label)?;
    let id = crate::monomers::helm_id;
    let unit = format!("{}({})", id(&sugar), id(&base));
    let helm = match p {
        Some(p) => format!("RNA1{{{}.{unit}}}$$$$V2.0", id(&p)),
        None => format!("RNA1{{{unit}}}$$$$V2.0"),
    };
    crate::helm_build::structure(&helm, crate::monomers::global()).ok()
}

/// Wedges on the atoms `own` of `d` (one residue) copied from `lib`.
fn stamp(d: &mut Doc, own: &[usize], lib: &Doc) -> usize {
    let mut nd = Doc::default();
    let mut index: HashMap<usize, usize> = HashMap::new();
    for &a in own {
        index.insert(a, nd.atoms.len());
        let mut x = d.atoms[a].clone();
        x.map = 0;
        nd.atoms.push(x);
    }
    for b in &d.bonds {
        match (index.get(&b.0), index.get(&b.1)) {
            (Some(&x), Some(&y)) => nd.bonds.push(Bond(x, y, b.2)),
            // Whatever is outside the residue is an attachment point.
            (Some(&x), None) => {
                let s = nd.add(d.atoms[b.1].p, "*");
                nd.bonds.push(Bond(x, s, 1))
            }
            (None, Some(&y)) => {
                let s = nd.add(d.atoms[b.0].p, "*");
                nd.bonds.push(Bond(y, s, 1))
            }
            _ => {}
        }
    }
    let n = crate::monomer_stereo::configure_like(&mut nd, lib, &[]);
    if n == 0 {
        return 0;
    }
    for b in &nd.bonds {
        if !matches!(b.2, 4 | 5) || b.0 >= own.len() || b.1 >= own.len() {
            continue;
        }
        let (x, y) = (own[b.0], own[b.1]);
        if let Some(k) = d.find(x, y) {
            d.bonds[k] = Bond(x, y, b.2)
        }
    }
    n
}

// ----------------------------------------------------------- contract

/// Most readings of the drawing tried before Contract gives up.
const TRIES: usize = 48;
/// A reading of up to this many atoms counts as one; a larger one counts
/// as the square of its size in these (a reading takes about the square of
/// the time), so a large drawing gets fewer readings (review-17: 48 readings
/// of a 1300-atom chain took 21 s, and right-clicking a chain runs Contract
/// Residues to offer it).
const ATOMS_PER_TRY: usize = 300;

/// Counts one reading of `atoms` atoms; false once the budget is spent.
fn spend(tries: &mut usize, atoms: usize) -> bool {
    let a = atoms.max(ATOMS_PER_TRY);
    *tries += a * a;
    *tries <= TRIES * ATOMS_PER_TRY * ATOMS_PER_TRY
}
/// Largest drawn group looked for on a residue.
const MAX_EXTRA: usize = 64;

/// The monomers of each polymer of `h`, repeats written out.
fn flat(h: &Helm) -> Option<Vec<Vec<Elem>>> {
    h.polymers.iter().map(|p| p.expanded(crate::helm_build::MAX_MONOMERS).ok()).collect()
}

/// An inline-SMILES monomer (one no library has).
fn inline(e: &Elem) -> bool {
    e.id.contains('*')
}

/// A group of atoms drawn on a monomer: the formula of the group on its
/// own and the element of the monomer atom it is bonded to.
#[derive(Clone, PartialEq, Debug)]
struct Shape {
    formula: String,
    anchor: String,
    /// The group is where label expansion puts a group drawn on the
    /// monomer (R18-1: its side-chain point when it has one, else its
    /// nitrogen).
    fits: bool,
}

/// The groups an inline residue has beyond a library monomer that fits in
/// it, for the largest few monomers that fit (largest first).
fn shapes(smiles: &str) -> Vec<Vec<Shape>> {
    let Ok(mut p) = Doc::from_smiles(smiles) else { return vec![] };
    for a in &mut p.atoms {
        match a.map {
            0 if a.e == "H" => a.e = "*".into(),
            0 => {}
            1 => a.e = "\u{1}R1".into(),
            2 => a.e = "\u{1}R2".into(),
            _ => a.e = "*".into(),
        }
    }
    let real = |d: &Doc| d.atoms.iter().filter(|a| a.e != "*").count();
    let count = |d: &Doc| {
        let mut c: HashMap<String, usize> = HashMap::new();
        for a in d.atoms.iter().filter(|a| a.e != "*") {
            *c.entry(a.e.clone()).or_default() += 1
        }
        c
    };
    let (pn, pc) = (real(&p), count(&p));
    // A chain end reads with one backbone point (an N-methyl on the first
    // residue leaves it no R1).
    let has = |r: &str| p.atoms.iter().any(|a| a.e == r);
    let (r1, r2) = (has("\u{1}R1"), has("\u{1}R2"));
    if pn > 300 {
        return vec![];
    }
    let mut pats: Vec<(Doc, bool)> = vec![];
    for m in &crate::monomers::global().monomers {
        if m.polymer != PolymerType::Peptide || !m.has_r(1) || !m.has_r(2) {
            continue;
        }
        let Ok(b) = m.build() else { continue };
        let mut pat = b.doc.clone();
        let caps: Vec<usize> = b.attach.iter().map(|x| x.1).collect();
        for &(r, cap, _) in &b.attach {
            pat.atoms[cap].e = match r {
                1 if r1 => "\u{1}R1".into(),
                2 if r2 => "\u{1}R2".into(),
                // An open end keeps its cap (the OH of a C-terminal acid).
                1 | 2 if pat.atoms[cap].e != "H" => continue,
                _ => "*".into(),
            }
        }
        for (k, a) in pat.atoms.iter_mut().enumerate() {
            if a.e == "H" && !caps.contains(&k) {
                a.e = "*".into()
            }
        }
        let n = real(&pat);
        if n >= pn || n < 4 || count(&pat).iter().any(|(e, c)| pc.get(e).copied().unwrap_or(0) < *c) {
            continue;
        }
        let side = crate::residue_lib::peptide_label(&m.symbol).is_some_and(|l| biopoly::site(&l, 3).is_some());
        pats.push((pat, side))
    }
    pats.sort_by_key(|x| std::cmp::Reverse(real(&x.0)));
    let mut out: Vec<Vec<Shape>> = vec![];
    for (pat, side) in pats {
        if out.len() >= 4 {
            break;
        }
        let Some(map) = crate::monomer_stereo::embed(&pat, &p) else { continue };
        let image: Vec<usize> = map.iter().flatten().copied().collect();
        let extra: Vec<usize> = (0..p.atoms.len()).filter(|&a| !image.contains(&a) && p.atoms[a].e != "*" && !p.atoms[a].e.starts_with('\u{1}')).collect();
        if extra.is_empty() {
            continue;
        }
        let Some(set) = groups(&p, &extra, &image, side) else { continue };
        if !out.contains(&set) {
            out.push(set)
        }
    }
    out
}

/// The connected groups of `extra` in `p`, each bonded once to `image`.
fn groups(p: &Doc, extra: &[usize], image: &[usize], side: bool) -> Option<Vec<Shape>> {
    let mut seen = vec![false; p.atoms.len()];
    let mut out = vec![];
    for &s in extra {
        if seen[s] {
            continue;
        }
        let mut comp = vec![s];
        seen[s] = true;
        let mut k = 0;
        while k < comp.len() {
            let a = comp[k];
            for b in &p.bonds {
                let o = if b.0 == a { b.1 } else if b.1 == a { b.0 } else { continue };
                if extra.contains(&o) && !seen[o] {
                    seen[o] = true;
                    comp.push(o)
                }
            }
            k += 1
        }
        let joins: Vec<usize> = p
            .bonds
            .iter()
            .filter_map(|b| match (comp.contains(&b.0), comp.contains(&b.1)) {
                (true, false) if image.contains(&b.1) => Some(b.1),
                (false, true) if image.contains(&b.0) => Some(b.0),
                _ => None,
            })
            .collect();
        let [anchor] = joins[..] else { return None };
        comp.sort_unstable();
        out.push(Shape { formula: p.subset(&comp).analyze().formula(), anchor: p.atoms[anchor].e.clone(), fits: side != alpha_nitrogen(p, anchor) })
    }
    Some(out)
}

/// A branch of the drawing: the atoms cut off by one bond, the atom on the
/// other side of that bond, the atom on this side, and the bond's order.
#[derive(Clone)]
struct Branch {
    atoms: Vec<usize>,
    anchor: usize,
    attach: usize,
    order: u8,
}

/// The neighbours of each atom of `d` for [`branches`] (R24-0: once per
/// drawing read, not once per shape tried; the same lists).
fn neighbours(d: &Doc) -> Vec<Vec<usize>> {
    let mut nb: Vec<Vec<usize>> = vec![vec![]; d.atoms.len()];
    for b in &d.bonds {
        if b.0 < d.atoms.len() && b.1 < d.atoms.len() && b.0 != b.1 {
            nb[b.0].push(b.1);
            nb[b.1].push(b.0);
        }
    }
    nb
}

/// The branches of `d` with the shape `s`.
fn branches(d: &Doc, nb: &[Vec<usize>], s: &Shape) -> Vec<Branch> {
    let mut out = vec![];
    for b in &d.bonds {
        for (u, v) in [(b.0, b.1), (b.1, b.0)] {
            if u >= d.atoms.len() || v >= d.atoms.len() || d.atoms[u].e != s.anchor {
                continue;
            }
            // The side of v without the bond u–v; a ring or a large side
            // is no branch.
            let mut side = vec![v];
            let mut k = 0;
            let mut ok = true;
            'walk: while k < side.len() {
                for &o in &nb[side[k]] {
                    if side[k] == v && o == u {
                        continue;
                    }
                    if o == u || side.len() > MAX_EXTRA {
                        ok = false;
                        break 'walk;
                    }
                    if !side.contains(&o) {
                        side.push(o)
                    }
                }
                k += 1
            }
            if !ok {
                continue;
            }
            side.sort_unstable();
            if d.subset(&side).analyze().formula() == s.formula {
                out.push(Branch { atoms: side, anchor: u, attach: v, order: b.2 })
            }
        }
    }
    out
}

/// Choices of one branch per list, no two sharing an atom, at most `cap`.
fn combos(lists: &[Vec<Branch>], cap: usize) -> Vec<Vec<Branch>> {
    let mut out: Vec<Vec<Branch>> = vec![vec![]];
    for list in lists {
        let mut next = vec![];
        for c in &out {
            for b in list {
                if c.iter().any(|x| x.atoms.iter().any(|a| b.atoms.contains(a))) {
                    continue;
                }
                let mut n = c.clone();
                n.push(b.clone());
                next.push(n);
                if next.len() >= cap {
                    break;
                }
            }
            if next.len() >= cap {
                break;
            }
        }
        out = next
    }
    out
}

type Read<'a> = dyn Fn(&[usize]) -> Option<(Helm, Vec<Vec<Elem>>)> + 'a;
/// A peeled branch, its polymer and position, the atoms kept and the
/// monomers read from them.
type Peeled = (Branch, usize, usize, Vec<usize>, Vec<Vec<Elem>>);

/// The first branch of `sub` (the atoms `keep`) whose removal lets the
/// drawing be read: a lone label first, then an acyl group on a
/// heteroatom, then the smallest. With the residue it was on (polymer,
/// position), found by marking the atom it was bonded to with an isotope
/// so that residue alone reads as an inline monomer.
fn peel(sub: &Doc, keep: &[usize], read: &Read, tries: &mut usize, allowed: &[(usize, usize)]) -> Option<Peeled> {
    let other_inline = |f: &[Vec<Elem>]| f.iter().enumerate().any(|(k, ms)| ms.iter().enumerate().any(|(i, e)| inline(e) && !allowed.contains(&(k, i))));
    let cur = sub.subset(keep);
    let n = cur.atoms.len();
    let mut nb: Vec<Vec<(usize, u8)>> = vec![vec![]; n];
    for b in &cur.bonds {
        if b.0 < n && b.1 < n && b.0 != b.1 {
            nb[b.0].push((b.1, b.2));
            nb[b.1].push((b.0, b.2));
        }
    }
    let carbonyl = |c: usize| cur.atoms[c].e == "C" && nb[c].iter().any(|&(o, k)| k == 2 && cur.atoms[o].e == "O");
    let mut cands: Vec<(u8, usize, Branch)> = vec![];
    for b in &cur.bonds {
        for (u, v) in [(b.0, b.1), (b.1, b.0)] {
            if u >= n || v >= n || cur.atoms[v].e == "H" {
                continue;
            }
            let mut side = vec![v];
            let mut k = 0;
            let mut ok = true;
            'walk: while k < side.len() {
                for &(o, _) in &nb[side[k]] {
                    if side[k] == v && o == u {
                        continue;
                    }
                    if o == u || side.len() > MAX_EXTRA || side.len() * 2 >= n {
                        ok = false;
                        break 'walk;
                    }
                    if !side.contains(&o) {
                        side.push(o)
                    }
                }
                k += 1
            }
            // No amide inside: that would be part of the chain.
            if !ok || side.iter().any(|&a| cur.atoms[a].e == "N" && nb[a].iter().any(|&(c, _)| side.contains(&c) && carbonyl(c))) {
                continue;
            }
            let class = if side.len() == 1 && crate::labels::is_label(&cur, v) {
                0
            } else if carbonyl(v) && cur.atoms[u].e != "C" {
                1
            } else {
                2
            };
            side.sort_unstable();
            cands.push((class, side.len(), Branch { atoms: side, anchor: u, attach: v, order: b.2 }));
        }
    }
    cands.sort_by_key(|c| (c.0, c.1));
    for (_, _, b) in cands {
        if !spend(tries, keep.len()) {
            return None;
        }
        let gone: Vec<usize> = b.atoms.iter().map(|&a| keep[a]).collect();
        let next: Vec<usize> = keep.iter().copied().filter(|a| !gone.contains(a)).collect();
        let Some((_, f)) = read(&next) else { continue };
        // (Inline residues left as atoms, `allowed`, stay inline.)
        if other_inline(&f) {
            continue;
        }
        // The residue the branch was on.
        let mut marked = sub.subset(&next);
        let at = next.iter().position(|&a| a == keep[b.anchor])?;
        let a = &mut marked.atoms[at];
        a.isotope = match a.e.as_str() {
            "C" => 13,
            "N" => 15,
            "O" => 18,
            "S" => 34,
            _ => return None,
        };
        let h = Helm::parse(&crate::helm_read::helm_of(&marked).ok()?).ok()?;
        let g = flat(&h)?;
        if g.len() != f.len() || g.iter().zip(&f).any(|(x, y)| x.len() != y.len()) {
            return None;
        }
        let spots: Vec<(usize, usize)> = g
            .iter()
            .enumerate()
            .flat_map(|(k, ms)| ms.iter().enumerate().filter(|(_, e)| inline(e)).map(move |(i, _)| (k, i)))
            .filter(|s| !allowed.contains(s))
            .collect();
        let [(k, i)] = spots[..] else { return None };
        let m = |a: usize| keep[a];
        let branch = Branch { atoms: gone, anchor: m(b.anchor), attach: m(b.attach), order: b.order };
        return Some((branch, k, i, next, f));
    }
    None
}

/// R18-1: whether atom `a` of `d` is an α-nitrogen (N–C–C=O): a group on
/// it is on the backbone, not on a side chain.
fn alpha_nitrogen(d: &Doc, a: usize) -> bool {
    let nb = |i: usize| d.bonds.iter().filter(move |b| b.0 == i || b.1 == i).map(move |b| b.0 + b.1 - i);
    let carbonyl = |c: usize| d.atoms[c].e == "C" && d.bonds.iter().any(|b| crate::model::bond_order(b.2) == 2. && (b.0 == c || b.1 == c) && d.atoms[b.0 + b.1 - c].e == "O");
    d.atoms.get(a).is_some_and(|x| x.e == "N") && nb(a).any(|c| d.atoms[c].e == "C" && nb(c).any(|z| z != a && carbonyl(z)))
}

/// Number of amide bonds (N–C with C=O) of `d`: a chain of residues has one
/// between each two.
fn amides(d: &Doc) -> usize {
    let carbonyl = |c: usize| d.atoms[c].e == "C" && d.bonds.iter().any(|b| b.2 == 2 && (b.0 == c || b.1 == c) && d.atoms[b.0 + b.1 - c].e == "O");
    d.bonds
        .iter()
        .filter(|b| b.2 == 1 && b.0 < d.atoms.len() && b.1 < d.atoms.len())
        .filter(|b| (d.atoms[b.0].e == "N" && carbonyl(b.1)) || (d.atoms[b.1].e == "N" && carbonyl(b.0)))
        .count()
}

/// InChI without its stereo layers.
pub(crate) fn plain_inchi(d: &Doc) -> Option<String> {
    let s = crate::inchi::inchi(d).ok()?;
    Some(s.split('/').filter(|l| !l.starts_with(['t', 'm', 's', 'b'])).collect::<Vec<_>>().join("/"))
}

/// Contract Residues' reading of `sub` (a full-atom drawing) as library
/// residues with atoms drawn on them; the contracted chains from `at`.
/// `None` when the drawing is no such chain. `whole` is the HELM text of
/// all of `sub` when the caller has already read it (`Some(None)`: it does
/// not read), so each reading starts from it instead of reading `sub` again
/// (R23 review: a protected 120-mer was read three times per right-click,
/// 0.3 s each).
pub fn contracted_with_extras(sub: &Doc, at: V, display: &BioDisplay, step: f32, whole: Option<Option<&str>>) -> Option<Doc> {
    if sub.atoms.len() > 1500 || amides(sub) == 0 {
        return None;
    }
    let mut mismatch = false;
    if let Some(d) = attempt(sub, at, display, step, false, &mut mismatch, whole) {
        return Some(d);
    }
    // R18-1: a group whose shape also fits a smaller monomer (NH-Boc off
    // Lys leaves norleucine) was taken off at the wrong atom, and the
    // answer did not expand to the drawing: each drawn group is then
    // peeled off whole instead (Boc off Lys's Nε).
    if mismatch {
        return attempt(sub, at, display, step, true, &mut false, whole);
    }
    None
}

/// One reading for [`contracted_with_extras`]: `peel_only` skips the
/// search by monomer shapes. `mismatch` is set when an answer was built but
/// does not expand to the drawing.
fn attempt(sub: &Doc, at: V, display: &BioDisplay, step: f32, peel_only: bool, mismatch: &mut bool, whole: Option<Option<&str>>) -> Option<Doc> {
    let parsed = |text: &str| -> Option<(Helm, Vec<Vec<Elem>>)> {
        let h = Helm::parse(text).ok()?;
        let f = flat(&h)?;
        Some((h, f))
    };
    let read = |keep: &[usize]| -> Option<(Helm, Vec<Vec<Elem>>)> { parsed(&crate::helm_read::helm_of(&sub.subset(keep)).ok()?) };
    let mut keep: Vec<usize> = (0..sub.atoms.len()).collect();
    let mut tries = 0;
    // Inline residues left as atoms (R18-1): (polymer, position).
    let mut culprits: Vec<(usize, usize)> = vec![];
    // Atoms of `sub` that start a group of such a residue.
    let mut skip: Vec<usize> = vec![];
    // Whether a group bonded at `anchor` (an atom of `sub`) is where label
    // expansion puts a group drawn on monomer `id`: its side-chain point
    // when it has one (`crate::side_groups`), else its nitrogen.
    let fits = |anchor: usize, id: &str| -> bool {
        let side = crate::residue_lib::peptide_label(id).is_some_and(|l| biopoly::site(&l, 3).is_some());
        side != alpha_nitrogen(sub, anchor)
    };
    // (Branch in `sub`'s atoms, polymer, position.)
    let mut found: Vec<(Branch, usize, usize)> = vec![];
    // (`keep` is every atom, and `sub.subset` of every atom is `sub`.)
    let first = match whole {
        Some(text) => text.and_then(parsed),
        None => read(&keep),
    };
    let mut now = match first {
        Some((_, f)) => f,
        // A drawn group can keep the drawing from being read at all (the
        // carbamate of a Boc on Lys is cut as if it were a peptide bond).
        None => {
            let (b, k, n, next, f) = peel(sub, &keep, &read, &mut tries, &[])?;
            found.push((b, k, n));
            keep = next;
            f
        }
    };
    let places: Vec<(usize, usize)> = now
        .iter()
        .enumerate()
        .flat_map(|(k, ms)| ms.iter().enumerate().filter(|(_, e)| inline(e)).map(move |(n, _)| (k, n)))
        .collect();
    if places.is_empty() && found.is_empty() {
        return None;
    }
    // `sub.subset(&keep)` and its neighbour lists, for that `keep`.
    let mut drawn: Option<(Vec<usize>, Doc, Vec<Vec<usize>>)> = None;
    for &(k, n) in &places {
        if now.get(k)?.get(n).is_none_or(|e| !inline(e)) {
            continue;
        }
        let mut done = None;
        let sets = if peel_only { vec![] } else { shapes(&now[k][n].id) };
        // The largest monomer that fits in the residue has its group where
        // a label would not put it (an Nα-methyl on Lys): the residue stays
        // inline, without peeling every branch of the drawing to find out.
        if sets.first().is_some_and(|set| set.iter().any(|s| !s.fits)) {
            culprits.push((k, n));
            continue;
        }
        'shapes: for set in sets.into_iter().filter(|set| set.iter().all(|s| s.fits)) {
            // R24-0: the drawing left (and its neighbour lists) is made
            // once for every place and shape until an answer changes it.
            if drawn.as_ref().is_none_or(|c| c.0 != keep) {
                let cur = sub.subset(&keep);
                let nb = neighbours(&cur);
                drawn = Some((keep.clone(), cur, nb));
            }
            let (_, cur, nb) = drawn.as_ref()?;
            let lists: Vec<Vec<Branch>> = set.iter().map(|s| branches(cur, nb, s)).collect();
            if lists.iter().any(Vec::is_empty) {
                continue;
            }
            let lists: Vec<Vec<Branch>> = lists.into_iter().map(|l| l.into_iter().filter(|b| !skip.contains(&keep[b.attach])).collect()).collect();
            if lists.iter().any(Vec::is_empty) {
                continue;
            }
            for combo in combos(&lists, 16) {
                if !spend(&mut tries, keep.len()) {
                    return None;
                }
                let gone: Vec<usize> = combo.iter().flat_map(|b| b.atoms.iter().map(|&a| keep[a])).collect();
                let next: Vec<usize> = keep.iter().copied().filter(|a| !gone.contains(a)).collect();
                let Some((_, f)) = read(&next) else { continue };
                // A group of a residue left inline (an Nα-methyl on Lys has
                // the shape of a methyl elsewhere) is not tried again.
                let theirs = culprits.iter().any(|&(j, i)| f.get(j).and_then(|m| m.get(i)).is_some_and(|e| !inline(e)));
                if theirs {
                    skip.extend(combo.iter().map(|b| keep[b.attach]));
                    continue;
                }
                // The residue is now a library monomer and nothing else
                // changed.
                let same = f.len() == now.len()
                    && f.iter().zip(&now).enumerate().all(|(j, (a, b))| {
                        a.len() == b.len() && a.iter().zip(b).enumerate().all(|(i, (x, y))| (j, i) == (k, n) || x.id == y.id)
                    });
                if same && !inline(&f[k][n]) && combo.iter().all(|b| fits(keep[b.anchor], &f[k][n].id)) {
                    done = Some((combo, next, f));
                    break 'shapes;
                }
            }
        }
        let Some((combo, next, f)) = done else {
            // A drawn label (a tBu on Ser) is one atom, so no branch has
            // the group's formula: it is peeled off as a lone label instead
            // (verify-17: such a chain contracted with the residue left as
            // inline atoms).
            // R18-1: a group that label expansion would put elsewhere (an
            // Nα-methyl on Lys, whose drawn groups go on Nε) leaves its
            // residue inline, drawn as atoms.
            match peel(sub, &keep, &read, &mut tries, &culprits) {
                Some((b, k2, n2, next, f)) if f.get(k2).and_then(|m| m.get(n2)).is_some_and(|e| fits(b.anchor, &e.id)) => {
                    found.push((b, k2, n2));
                    keep = next;
                    now = f;
                }
                _ => culprits.push((k, n)),
            }
            continue;
        };
        for b in combo {
            let m = |a: usize| keep[a];
            found.push((Branch { atoms: b.atoms.iter().map(|&a| m(a)).collect(), anchor: m(b.anchor), attach: m(b.attach), order: b.order }, k, n));
        }
        keep = next;
        now = f;
    }
    if found.is_empty() {
        return None;
    }
    let (h, _) = read(&keep)?;
    // The residue atom of each (polymer, position) in the drawing built.
    let (mut built, residue_at): (Doc, Vec<Vec<Option<usize>>>) = if culprits.is_empty() {
        let built = biopoly::contracted(&h, at, display, step).ok()?;
        let mut chains = biopoly::chains(&built);
        chains.sort_by_key(|c| c.residues.iter().min().copied());
        if chains.len() != h.polymers.len() {
            return None;
        }
        let mut map = vec![];
        for (k, p) in h.polymers.iter().enumerate() {
            let spot = biopoly::polymer_labels(p).ok()?.1;
            map.push(spot.iter().map(|&s| chains[k].residues.get(s).copied()).collect());
        }
        (built, map)
    } else {
        // Library residues as labels, the culprits as their atoms (as
        // Paste Special ▸ HELM draws an inline residue).
        let full = crate::helm_build::to_doc(&h, crate::monomers::global()).ok()?;
        let mut target = sub.clone();
        target.display.bio = display.clone();
        let (mut out, map) = crate::inline_chain::paste_mapped(&h, &target, &full, step)?;
        let shift = at - out.bounds().0;
        for a in &mut out.atoms {
            a.p += shift
        }
        (out, map)
    };
    for (b, k, n) in &found {
        let r = residue_at.get(*k)?.get(*n).copied().flatten()?;
        let shift = built.atoms[r].p - sub.atoms[b.anchor].p;
        let offset = built.atoms.len();
        for &a in &b.atoms {
            let mut x = sub.atoms[a].clone();
            x.p += shift;
            built.atoms.push(x)
        }
        let local = |a: usize| b.atoms.iter().position(|&x| x == a).map(|i| i + offset);
        for (j, bond) in sub.bonds.iter().enumerate() {
            if let (Some(x), Some(y)) = (local(bond.0), local(bond.1)) {
                built.bonds.push(Bond(x, y, bond.2));
                let meta = sub.meta(j);
                if meta != Default::default() {
                    *built.meta_mut(built.bonds.len() - 1) = meta
                }
            }
        }
        built.bonds.push(Bond(r, local(b.attach)?, b.order));
    }
    // Expanding the answer must give the drawing back.
    let same = same_skeleton(&crate::labels::expanded_plain(sub), &crate::labels::expanded_plain(&built));
    *mismatch |= !same;
    same.then_some(built)
}

/// Whether `a` and `b` are the same molecule without stereo: the same
/// atoms, hydrogens, charges and connections (what the InChI main layers
/// say). A canonical numbering decides it quickly; only when the two
/// numberings differ is it settled by the InChI (review-17: the InChI of a
/// 600-atom chain took seconds, and right-clicking such a chain runs
/// Contract Residues to offer it).
pub(crate) fn same_skeleton(a: &Doc, b: &Doc) -> bool {
    if skeleton_key(a) == skeleton_key(b) {
        return true;
    }
    matches!((plain_inchi(a), plain_inchi(b)), (Some(x), Some(y)) if x == y)
}

/// The atoms of `d` (element, charge, isotope, hydrogens drawn or not,
/// radical) and its connections (bond orders left out, so where a ring's
/// double bonds are drawn does not matter) written in a canonical order. Two
/// drawings with the same key are the same graph; the same graph may, rarely
/// (ties the order breaks differently), give two keys.
fn skeleton_key(d: &Doc) -> String {
    use std::hash::{Hash, Hasher};
    let hash = |t: &dyn Fn(&mut std::collections::hash_map::DefaultHasher)| {
        let mut h = std::collections::hash_map::DefaultHasher::new();
        t(&mut h);
        h.finish()
    };
    let all = d.atoms.len();
    let vals = d.valences();
    let mut nb: Vec<Vec<usize>> = vec![vec![]; all];
    for b in &d.bonds {
        if b.0 < all && b.1 < all && b.0 != b.1 {
            nb[b.0].push(b.1);
            nb[b.1].push(b.0);
        }
    }
    // A drawn hydrogen (plain, on one other atom) counts on its atom.
    let plain_h = |i: usize| {
        let a = &d.atoms[i];
        a.e == "H" && a.q == 0 && a.isotope == 0 && nb[i].len() == 1 && d.atoms[nb[i][0]].e != "H"
    };
    let kept: Vec<usize> = (0..all).filter(|&i| !plain_h(i)).collect();
    let mut index = vec![usize::MAX; all];
    for (k, &i) in kept.iter().enumerate() {
        index[i] = k
    }
    let n = kept.len();
    let adj: Vec<Vec<usize>> = kept.iter().map(|&i| nb[i].iter().filter(|&&j| index[j] != usize::MAX).map(|&j| index[j]).collect()).collect();
    let atom: Vec<String> = kept
        .iter()
        .map(|&i| {
            let a = &d.atoms[i];
            let h = d.hydrogens(i, vals[i]) + nb[i].iter().filter(|&&j| plain_h(j)).count() as i32;
            format!("{}/{}/{}/{h}/{:?}", a.e, a.q, a.isotope, a.radical)
        })
        .collect();
    let classes = |r: &[u64]| r.iter().collect::<std::collections::HashSet<_>>().len();
    let refine = |mut rank: Vec<u64>| loop {
        let next: Vec<u64> = (0..n)
            .map(|i| {
                let mut v: Vec<u64> = adj[i].iter().map(|&j| rank[j]).collect();
                v.sort_unstable();
                hash(&|h| (rank[i], &v).hash(h))
            })
            .collect();
        let done = classes(&next) == classes(&rank);
        rank = next;
        if done {
            return rank;
        }
    };
    let mut rank = refine((0..n).map(|i| hash(&|h| (&atom[i], adj[i].len()).hash(h))).collect());
    // Ties broken one at a time (the first atom of the lowest tied class).
    for _ in 0..n {
        if classes(&rank) == n {
            break;
        }
        let mut count: HashMap<u64, usize> = HashMap::new();
        for &r in &rank {
            *count.entry(r).or_default() += 1
        }
        let Some(tied) = (0..n).filter(|&i| count[&rank[i]] > 1).min_by_key(|&i| (rank[i], i)) else { break };
        rank[tied] = hash(&|h| (rank[tied], "picked").hash(h));
        rank = refine(rank);
    }
    let mut order: Vec<usize> = (0..n).collect();
    order.sort_by_key(|&i| (rank[i], i));
    let mut place = vec![0; n];
    for (k, &i) in order.iter().enumerate() {
        place[i] = k
    }
    let mut out = String::new();
    for &i in &order {
        let mut around: Vec<usize> = adj[i].iter().map(|&j| place[j]).collect();
        around.sort_unstable();
        out += &format!("{}:{around:?};", atom[i]);
    }
    out
}
