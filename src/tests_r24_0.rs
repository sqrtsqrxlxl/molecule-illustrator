//! R24-0 acceptance tests: Contract Residues of long protected chains is
//! quick and gives what it gave before.
//!
//! Right-clicking a protected 120-mer (every other residue Lys(Boc),
//! Asp(OtBu) or Cys(Trt)) took 1.3–1.4 s alone and more than 10 s under the
//! parallel fuzz run (`review18_long_protected_chains_stay_quick`). Each
//! reading of the chain (Copy As HELM's reading, the second reading of
//! `residue_expand::contracted_with_extras` per trial cut, the check that
//! the inline-residue drawing of `inline_chain::paste` reads back) spent
//! nearly all of its time in two places:
//!
//! - stereo perception (`Doc::stereo`): each centre's CIP digraph was built
//!   over the whole molecule (every centre of a chain sees the whole chain
//!   behind each ligand), scanning the path from the root at every atom.
//!   The path is now a flag per atom, and a subtree reached across a bridge
//!   (a bond in no ring) holds only atoms on its own side, so it is the same
//!   tree from every root: it is built once per drawing and shared. A shared
//!   tree is only used when the budget left covers what building it took,
//!   so trees the budget cuts short are cut exactly as before.
//! - the canonical SMILES of each inline residue (up to 16 orders written per
//!   residue): the text is now remembered by the drawing's exact contents
//!   (the hash of its `Debug` text: positions to the bit, wedges, every
//!   field; and `==`), so a residue read again (the next trial cut, the
//!   next right-click) costs a lookup.
//!
//! Under the parallel fuzz run every allocation of 16 KB or more was slow
//! (milliseconds), and the menu made hundreds to thousands of them: the
//! atom index of `Doc::subset` is now reused, a drawing with no library
//! residue is lent to the reading instead of copied, ring searches skip
//! bridges and keep their lists, and `contracted_with_extras` makes the part
//! left once per kept cut.
//!
//! None of this changes a result: [`crate::stereo::with_reference`] turns
//! the shortcuts off, the reused index is checked against fresh threads
//! below, and the tests below (and `review24_contract_shortcuts_change_nothing`
//! in `tests_review.rs`) compare every output in both modes. Unloaded, the
//! protected 120-mer now takes about 0.3 s to right-click after Copy As
//! HELM and 0.43 s from a cold start, the 200-mer 0.42 s and 0.68 s (from
//! 1.4 s and 1.8 s).
use crate::model::*;
use eframe::egui::vec2;

/// A small xorshift generator (the tests' own, so a drawing is the same in
/// every build it is generated in).
pub(crate) struct Rng24(pub u64);
impl Rng24 {
    pub(crate) fn next(&mut self) -> u64 {
        self.0 ^= self.0 << 13;
        self.0 ^= self.0 >> 7;
        self.0 ^= self.0 << 17;
        self.0
    }
    pub(crate) fn below(&mut self, n: usize) -> usize {
        if n == 0 {
            0
        } else {
            (self.next() % n as u64) as usize
        }
    }
    pub(crate) fn f(&mut self, lo: f32, hi: f32) -> f32 {
        lo + (self.next() % 10_000) as f32 / 10_000. * (hi - lo)
    }
}

/// The protected residues of `review18_long_protected_chains_stay_quick`.
pub(crate) const PROTECTED: [&str; 3] = ["[CC(C)(C)OC(=O)NCCCC[C@H](N[*:1])C([*:2])=O]", "[CC(C)(C)OC(=O)C[C@H](N[*:1])C([*:2])=O]", "[C(SC[C@H](N[*:1])C([*:2])=O)(c1ccccc1)(c1ccccc1)c1ccccc1]"];

/// More inline residues: N-methyl, side-chain protected, unnatural.
const INLINE: [&str; 9] = [
    "[C[C@H](N(C)[*:1])C([*:2])=O]",
    "[CC(C)C[C@H](N(C)[*:1])C([*:2])=O]",
    "[CC(C)(C)OC[C@H](N[*:1])C([*:2])=O]",
    "[O=C(CC[C@H](N[*:1])C([*:2])=O)OCc1ccccc1]",
    "[C(c1ccc(OCc2ccccc2)cc1)[C@H](N[*:1])C([*:2])=O]",
    "[C(C1CCCCC1)C[C@H](N[*:1])C([*:2])=O]",
    "[O=C(NCCCC[C@H](N[*:1])C([*:2])=O)OCC1c2ccccc2-c2ccccc12]",
    "[CCC(CC)(N[*:1])C([*:2])=O]",
    "[C[C@@H](O)[C@H](N(C)[*:1])C([*:2])=O]",
];

/// Library residues, some D.
const LIBRARY: [&str; 24] = ["A", "C", "D", "E", "F", "G", "H", "I", "K", "L", "M", "N", "P", "Q", "R", "S", "T", "V", "W", "Y", "[dA]", "[dF]", "[dK]", "[dL]"];

/// Small molecules drawn beside a chain (rings, cages, stereo).
const SMALL: [&str; 10] = [
    "COC(=O)[C@H](Cc1ccccc1)NC(=O)[C@@H](N)CC(=O)O",
    "C[C@H](CS)C(=O)N1CCC[C@H]1C(O)=O",
    "O=C1CCC(N2C(=O)c3ccccc3C2=O)C(=O)N1",
    "C1C2CC3CC1CC(C2)C3",
    "C12C3C4C1C5C2C3C45",
    "CC1(C)S[C@@H]2[C@H](NC(=O)Cc3ccccc3)C(=O)N2[C@H]1C(O)=O",
    "N[C@@H](CCC(=O)N[C@@H](CS)C(=O)NCC(O)=O)C(O)=O",
    "C[C@H]1CC[C@@H](O)CC1",
    "CC(C)C[C@@H](NC(=O)[C@H](Cc1ccccc1)NC(=O)c1cnccn1)B(O)O",
    "OC1C2C3C4C1C5C2C3C45",
];

/// The chain of `review18_long_protected_chains_stay_quick`: `n` residues,
/// every other one protected when `protected`.
pub(crate) fn protected_chain(n: usize, protected: bool) -> Doc {
    let units: Vec<String> = (0..n).map(|k| if protected && k % 2 == 1 { PROTECTED[(k / 2) % 3].to_string() } else { ["A", "K", "D", "C"][k % 4].to_string() }).collect();
    let h0 = format!("PEPTIDE1{{{}}}$$$$V2.0", units.join("."));
    crate::helm_build::structure(&h0, crate::monomers::global()).unwrap()
}

/// `b` drawn to the right of `a`, in one document.
fn beside(a: &Doc, b: &Doc) -> Doc {
    let mut d = a.clone();
    let dx = if a.atoms.is_empty() { 0. } else { a.bounds().1.x + 60. - b.bounds().0.x };
    let off = d.atoms.len();
    d.atoms.extend(b.atoms.iter().cloned().map(|mut x| {
        x.p.x += dx;
        x
    }));
    for k in 0..b.bonds.len() {
        let Bond(x, y, o) = b.bonds[k];
        d.bonds.push(Bond(x + off, y + off, o));
        let m = b.meta(k);
        if m != Default::default() {
            *d.meta_mut(d.bonds.len() - 1) = m
        }
    }
    d
}

/// A random graph of `n` atoms with rings, cages and wedges: stereo
/// perception's trees, the budget cutting them short (dense cages), two
/// bonds between one pair of atoms.
pub(crate) fn random_graph(r: &mut Rng24, n: usize) -> Doc {
    let mut d = Doc::default();
    let els = ["C", "C", "C", "C", "N", "O", "S", "P", "Cl", "Br", "F", "Si"];
    for i in 0..n {
        let e = if i == 0 { "C" } else { els[r.below(els.len())] };
        d.add(vec2(r.f(0., 400.), r.f(0., 400.)), e);
    }
    for i in 1..n {
        let j = r.below(i);
        d.link(i, j, if r.below(6) == 0 { 2 } else { 1 });
    }
    let extra = r.below(n / 2 + 2);
    for _ in 0..extra {
        let (a, b) = (r.below(n), r.below(n));
        if a != b {
            if r.below(15) == 0 {
                d.bonds.push(Bond(a, b, 1));
            } else {
                d.link(a, b, 1);
            }
        }
    }
    for k in 0..d.bonds.len() {
        if d.bonds[k].2 == 1 && r.below(3) == 0 {
            d.bonds[k].2 = if r.below(2) == 0 { 4 } else { 5 };
        }
    }
    d
}

/// A random HELM peptide: library and inline residues, caps, a
/// head-to-tail ring or a disulfide; `long` for 40 to 120 residues.
fn random_helm(r: &mut Rng24, long: bool) -> String {
    let n = if long { 40 + r.below(81) } else { 2 + r.below(14) };
    let mut units: Vec<String> = vec![];
    let dense = r.below(3);
    for k in 0..n {
        let u = match r.below(10) {
            x if x < 3 + dense => {
                if r.below(2) == 0 {
                    PROTECTED[r.below(3)].to_string()
                } else {
                    INLINE[r.below(INLINE.len())].to_string()
                }
            }
            _ => LIBRARY[r.below(LIBRARY.len())].to_string(),
        };
        // Long chains as in review 18: alternate, from a few patterns.
        let u = if long && r.below(4) != 0 { if k % 2 == 1 { PROTECTED[(k / 2) % 3].to_string() } else { ["A", "K", "D", "C"][k % 4].to_string() } } else { u };
        units.push(u);
    }
    let cyclic = n >= 3 && r.below(5) == 0;
    if !cyclic {
        if r.below(5) == 0 {
            units.insert(0, "[ac]".into());
        }
        if r.below(5) == 0 {
            units.push("[am]".into());
        }
    }
    let len = units.len();
    let mut conn = String::new();
    if cyclic {
        conn = format!("PEPTIDE1,PEPTIDE1,1:R1-{len}:R2");
    } else {
        let cys: Vec<usize> = (0..len).filter(|&k| units[k] == "C").collect();
        if cys.len() >= 2 && r.below(2) == 0 {
            conn = format!("PEPTIDE1,PEPTIDE1,{}:R3-{}:R3", cys[0] + 1, cys[cys.len() - 1] + 1);
        }
    }
    format!("PEPTIDE1{{{}}}${conn}$$$V2.0", units.join("."))
}

/// A random drawing for Contract Residues: a full-atom chain (protected,
/// inline, capped, cyclic, long), a chain with a group drawn on a residue
/// and expanded, a chain pasted with labels, a chain beside a small
/// molecule, a random ring-rich graph; atoms sometimes moved, wedged or
/// removed. Also the atoms a right-click on a random atom takes.
pub(crate) fn drawing(r: &mut Rng24) -> (Doc, Vec<usize>) {
    let kind = r.below(12);
    let long = r.below(60) == 0;
    let mut d = match kind {
        0..=4 => crate::helm_build::structure(&random_helm(r, long), crate::monomers::global()).unwrap_or_default(),
        5 => {
            let letters: Vec<char> = "ACDEFGHIKLMNPQRSTVWY".chars().collect();
            let groups = ["C", "Boc", "Fmoc", "tBu", "Bn", "Trt", "Ac", "OH", "Cbz", "Alloc", "OMe", "Me"];
            let n = 2 + r.below(6);
            let text: String = (0..n).map(|_| letters[r.below(letters.len())]).collect();
            let ds: Vec<usize> = (0..n).filter(|&k| !text[k..].starts_with('G') && r.below(4) == 0).collect();
            let mut e = crate::editor::Editor { doc: crate::tests_r18_1::typed_with(&text, &ds, r.below(n), groups[r.below(groups.len())]), ..Default::default() };
            e.selection.atoms = (0..e.doc.atoms.len()).collect();
            e.bio_expand();
            e.doc
        }
        6 => crate::residue_lib::paste(&random_helm(r, false), &Doc::default()).map(|x| x.0).unwrap_or_default(),
        7 | 8 => {
            let chain = crate::helm_build::structure(&random_helm(r, false), crate::monomers::global()).unwrap_or_default();
            let small = Doc::from_smiles(SMALL[r.below(SMALL.len())]).unwrap_or_default();
            if r.below(2) == 0 {
                beside(&chain, &small)
            } else {
                beside(&small, &chain)
            }
        }
        9 => {
            let a = crate::helm_build::structure(&random_helm(r, false), crate::monomers::global()).unwrap_or_default();
            let b = crate::helm_build::structure(&random_helm(r, false), crate::monomers::global()).unwrap_or_default();
            beside(&a, &b)
        }
        _ => {
            let big = r.below(4) == 0;
            let n = 4 + r.below(if big { 60 } else { 20 });
            random_graph(r, n)
        }
    };
    if d.atoms.is_empty() {
        d = Doc::from_smiles(SMALL[r.below(SMALL.len())]).unwrap_or_default();
    }
    // Damage: an atom moved, a wedge turned, an atom removed.
    match r.below(8) {
        0 => {
            let i = r.below(d.atoms.len());
            let (dx, dy) = (r.f(-20., 20.), r.f(-20., 20.));
            d.atoms[i].p += vec2(dx, dy);
        }
        1 if !d.bonds.is_empty() => {
            let k = r.below(d.bonds.len());
            d.bonds[k].2 = match d.bonds[k].2 {
                1 => 4,
                4 => 5,
                5 => 1,
                x => x,
            };
        }
        2 if d.atoms.len() > 4 => {
            let i = r.below(d.atoms.len());
            d.remove(vec![i]);
        }
        _ => {}
    }
    let i = r.below(d.atoms.len().max(1));
    let atoms = if d.atoms.is_empty() { vec![] } else { crate::helm_extra::contract_atoms(&d, &[], i) };
    (d, atoms)
}

/// Contract Residues of `atoms` of `d` (all when empty): the document it
/// gives, to the bit, or its message; and what `helm_extra::contractable`
/// computes for those atoms (without its per-structure memo).
pub(crate) fn contract_outputs(d: &Doc, atoms: &[usize]) -> (String, bool) {
    let mut t = d.clone();
    match crate::biopoly::contract(&mut t, atoms) {
        Ok(()) => {
            let ok = !crate::biopoly::chains(&t).is_empty();
            (format!("{t:?}"), ok)
        }
        Err(e) => (format!("Err {e}"), false),
    }
}

/// Every output R24-0 could change, for drawing `d` (`atoms`: a right-click's
/// atoms): stereo perception, Copy As HELM, the canonical SMILES of the
/// drawing, Contract Residues of everything and of `atoms`.
pub(crate) fn outputs(d: &Doc, atoms: &[usize]) -> Vec<String> {
    let mut out = vec![format!("{:?}", d.stereo()), format!("{:?}", crate::helm_read::helm_of(d))];
    // (The canonical SMILES of a whole chain takes seconds.)
    out.push(if d.atoms.len() <= 40 { format!("{:?}", crate::helm_read::canonical_smiles(d)) } else { "-".into() });
    let (all, ok) = contract_outputs(d, &[]);
    out.push(all);
    out.push(ok.to_string());
    if !atoms.is_empty() {
        let (part, ok) = contract_outputs(d, atoms);
        out.push(part);
        out.push(ok.to_string());
    }
    out
}

fn hash(s: &str) -> u64 {
    use std::hash::{Hash, Hasher};
    let mut h = std::collections::hash_map::DefaultHasher::new();
    s.hash(&mut h);
    h.finish()
}

/// With `R24_0_DUMP=<file>`: the outputs of `R24_0_DUMP_N` (default 1000)
/// random drawings, one line each (hashes), to compare two builds line by
/// line (this file builds in the R23 tree with a `with_reference` that
/// only runs its closure).
#[test]
fn r24_0_dump_outputs() {
    let Ok(path) = std::env::var("R24_0_DUMP") else { return };
    let n: usize = std::env::var("R24_0_DUMP_N").ok().and_then(|v| v.parse().ok()).unwrap_or(1000);
    crate::monomer_libs::reset_test_state();
    let mut r = Rng24(0x2424_0d0d);
    let mut text = String::new();
    for k in 0..n {
        let (d, atoms) = drawing(&mut r);
        let o = outputs(&d, &atoms);
        let line: Vec<String> = o.iter().map(|s| format!("{:016x}", hash(s))).collect();
        text += &format!("{k} atoms {} {}\n", d.atoms.len(), line.join(" "));
    }
    std::fs::write(path, text).unwrap();
    crate::monomer_libs::reset_test_state();
}

/// The review-18 chains, protected and not, at 40, 120 and 200 residues:
/// every output is what the reference mode gives, and the right-click
/// (`helm_extra::contractable`) stays quick even under the parallel suite.
#[test]
fn r24_0_long_chains_contract_as_before_and_quickly() {
    crate::monomer_libs::reset_test_state();
    for protected in [true, false] {
        for n in [40usize, 120, 200] {
            let d = protected_chain(n, protected);
            let all: Vec<usize> = (0..d.atoms.len()).collect();
            let fast = crate::stereo::with_reference(false, || {
                let t = std::time::Instant::now();
                let ok = crate::helm_extra::contractable(&d, &all);
                let tc = t.elapsed().as_secs_f32();
                eprintln!("protected {protected} n={n}: contractable {ok} {tc:.2} s");
                assert!(ok, "n={n}");
                // (Alone, cold: 0.43 s at n = 120 and 0.68 s at n = 200; the
                // limit is review 18's, for the loaded fuzz run.)
                assert!(tc < 4. + n as f32 * 0.05, "n={n}: contractable {tc:.2} s");
                (outputs(&d, &[]), contract_outputs(&d, &all).1)
            });
            assert!(fast.1, "n={n}");
            // The reference reading of the longest chains is slow (seconds):
            // compared at 40 and 120.
            if n <= 120 {
                let slow = crate::stereo::with_reference(true, || (outputs(&d, &[]), contract_outputs(&d, &all).1));
                assert!(fast == slow, "protected {protected} n={n}: the outputs differ from the reference");
            }
        }
    }
    crate::monomer_libs::reset_test_state();
}

/// Stereo perception of drawings whose CIP trees the budget cuts short
/// (cages, fused rings with long chains on them), with a bridge in front of
/// the cut part: the same centres and labels as the reference.
#[test]
fn r24_0_stereo_of_cut_trees_is_unchanged() {
    let mut r = Rng24(0x2424_57e0);
    crate::stereo::COUNTS.with(|c| c.set([0; 3]));
    for round in 0..300 {
        let n = 10 + r.below(70);
        let mut d = random_graph(&mut r, n);
        // A chain of stereocentres in front of the graph.
        let mut prev = 0;
        for k in 0..1 + r.below(12) {
            let a = d.add(vec2(-30. * (k + 1) as f32, r.f(-20., 20.)), "C");
            d.link(prev, a, if r.below(2) == 0 { 4 } else { 1 });
            let m = d.add(d.atoms[a].p + vec2(0., 25.), ["F", "Cl", "O", "N"][r.below(4)]);
            d.link(a, m, 1);
            prev = a;
        }
        let fast = crate::stereo::with_reference(false, || d.stereo());
        let slow = crate::stereo::with_reference(true, || d.stereo());
        assert_eq!(fast, slow, "round {round}: {:?}", d.bonds);
    }
    // Trees were shared, shared trees refused for want of budget, and trees
    // cut short.
    let [shared, refused, cut] = crate::stereo::COUNTS.with(|c| c.get());
    eprintln!("shared {shared}, refused {refused}, cut {cut}");
    assert!(shared > 1000 && refused > 0 && cut > 0, "shared {shared}, refused {refused}, cut {cut}");
}

/// Unloaded timing (run alone, `--ignored`): the protected 120-mer's
/// right-click under 0.5 s, the 200-mer's under 1 s, its first reading
/// included (no residue text remembered).
#[test]
#[ignore]
fn r24_0_protected_chains_contract_quickly_alone() {
    crate::monomer_libs::reset_test_state();
    for (n, limit) in [(40usize, 0.5f32), (120, 0.5), (200, 1.)] {
        let d = protected_chain(n, true);
        let all: Vec<usize> = (0..d.atoms.len()).collect();
        crate::stereo::with_reference(false, || {
            let t = std::time::Instant::now();
            let ok = crate::helm_extra::contractable(&d, &all);
            let tc = t.elapsed().as_secs_f32();
            let t = std::time::Instant::now();
            let h = crate::helm_read::helm_of(&d);
            let th = t.elapsed().as_secs_f32();
            eprintln!("protected n={n}: contractable {ok} {tc:.3} s, Copy As HELM after it {th:.3} s");
            assert!(ok && h.is_ok());
            assert!(tc < limit, "n={n}: contractable {tc:.3} s");
        });
    }
    crate::monomer_libs::reset_test_state();
}

/// `Doc::subset` reuses the thread's atom index (R24-0): parts of drawings
/// of every size, taken in turn on one thread, are the parts a fresh thread
/// takes (whose index is new), including atoms listed twice.
#[test]
fn r24_0_subset_reuses_its_index_cleanly() {
    let mut r = Rng24(0x5b5e_7024);
    let mut cases = vec![];
    for round in 0..120 {
        let size = 2 + r.below(if round % 7 == 0 { 400 } else { 40 });
        let d = if round % 3 == 0 { protected_chain(1 + size % 12, round % 2 == 0) } else { random_graph(&mut r, size) };
        let n = d.atoms.len();
        let take = r.below(n + 1);
        let mut ids: Vec<usize> = (0..take).map(|_| r.below(n)).collect();
        if round % 5 == 0 {
            ids.sort_unstable();
            ids.dedup();
        }
        cases.push((d, ids));
    }
    let here: Vec<String> = cases.iter().map(|(d, ids)| format!("{:?}", d.subset(ids))).collect();
    for (k, (d, ids)) in cases.iter().enumerate() {
        let fresh = std::thread::scope(|s| s.spawn(|| format!("{:?}", d.subset(ids))).join().unwrap());
        assert_eq!(here[k], fresh, "case {k}");
    }
}
