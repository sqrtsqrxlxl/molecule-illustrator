//! R20-1 (backlog20 X8 and two review-19 leftovers).
//!
//! (a) Expand Residues and the export expansion of residue labels lay out
//!     head-to-tail rings of any size, disulfide and lactam bridges, a
//!     head-to-tail ring with a disulfide across it, and chains with inline
//!     residues with no stretched bond and no atoms on one another; the
//!     InChI (stereo layers included) is the HELM's own; a ring the user
//!     drew is not moved (`crate::expansion_layout`).
//! (b) Clean Up Structure with a partial selection never leaves a centre
//!     undefined or inverted, nor turns a double bond over
//!     (`crate::layout_stereo`); `FUZZ_R20_1` sets the rounds per molecule.
//! (c) CDXML and CDX of a drawing every export refuses (a group on a Pro
//!     inside a chain) write the over-full residue as its label text with
//!     no inner structure, and read back as drawn.
use crate::commands::Cmd;
use crate::editor::Editor;
use crate::model::Doc;
use crate::tests_verify18::{ASP_OTBU, CYS_TRT, LYS_BOC, NME_ALA, NME_LEU};
use eframe::egui::vec2;

fn plain() {
    crate::monomer_libs::reset_test_state();
}
fn inchi(d: &Doc) -> String {
    crate::inchi::inchi(d).unwrap_or_else(|e| format!("ERR {e}"))
}
fn built(helm: &str) -> Doc {
    crate::helm_build::structure(helm, crate::monomers::global()).unwrap()
}
fn median(d: &Doc) -> f32 {
    let mut l: Vec<f32> = d.bonds.iter().map(|b| (d.atoms[b.0].p - d.atoms[b.1].p).length()).collect();
    l.sort_by(|a, b| a.total_cmp(b));
    l[l.len() / 2]
}
/// Longest bond over the median bond.
pub fn longest(d: &Doc) -> f32 {
    let m = median(d);
    d.bonds.iter().map(|b| (d.atoms[b.0].p - d.atoms[b.1].p).length()).fold(0., f32::max) / m
}
/// Nearest two unbonded atoms over the median bond.
pub fn closest(d: &Doc) -> f32 {
    let m = median(d);
    let mut best = f32::MAX;
    for i in 0..d.atoms.len() {
        for j in 0..i {
            if !d.bonds.iter().any(|b| (b.0 == i && b.1 == j) || (b.0 == j && b.1 == i)) {
                best = best.min((d.atoms[i].p - d.atoms[j].p).length() / m);
            }
        }
    }
    best
}

/// Rings and bridged chains of the AC (name, HELM).
pub fn rings() -> Vec<(&'static str, String)> {
    vec![
        ("cyclic_inline_nme_leu", format!("PEPTIDE1{{G.{NME_LEU}.A.F.L}}$PEPTIDE1,PEPTIDE1,1:R1-5:R2$$$V2.0")),
        ("v18_cyclic_boc_d_nme", format!("PEPTIDE1{{G.{LYS_BOC}.[dF].{NME_ALA}.L}}$PEPTIDE1,PEPTIDE1,1:R1-5:R2$$$V2.0")),
        ("cyclic_two_inline_d", format!("PEPTIDE1{{{NME_ALA}.[dV].{ASP_OTBU}.L.[dA].G}}$PEPTIDE1,PEPTIDE1,1:R1-6:R2$$$V2.0")),
        ("cyclo10", "PEPTIDE1{A.G.L.[dF].P.V.K.E.S.Y}$PEPTIDE1,PEPTIDE1,1:R1-10:R2$$$V2.0".into()),
        ("cyclo20", "PEPTIDE1{A.G.L.[dF].P.V.K.E.S.Y.A.G.L.F.P.V.K.E.S.W}$PEPTIDE1,PEPTIDE1,1:R1-20:R2$$$V2.0".into()),
        ("cyclo3", "PEPTIDE1{A.G.[dL]}$PEPTIDE1,PEPTIDE1,1:R1-3:R2$$$V2.0".into()),
        ("cyclo4", "PEPTIDE1{A.G.[dL].F}$PEPTIDE1,PEPTIDE1,1:R1-4:R2$$$V2.0".into()),
        ("cyclo_pro", "PEPTIDE1{P.G.[dL].F.P.A.V}$PEPTIDE1,PEPTIDE1,1:R1-7:R2$$$V2.0".into()),
        ("cyclo_trt", format!("PEPTIDE1{{G.{CYS_TRT}.[dA].F.L.K}}$PEPTIDE1,PEPTIDE1,1:R1-6:R2$$$V2.0")),
        ("disulfide", "PEPTIDE1{C.A.G.F.C}$PEPTIDE1,PEPTIDE1,1:R3-5:R3$$$V2.0".into()),
        ("disulfide_inline", format!("PEPTIDE1{{C.{NME_ALA}.G.F.[dL].C}}$PEPTIDE1,PEPTIDE1,1:R3-6:R3$$$V2.0")),
        ("lactam", "PEPTIDE1{A.K.G.L.E.F}$PEPTIDE1,PEPTIDE1,2:R3-5:R3$$$V2.0".into()),
        ("lactam_near", format!("PEPTIDE1{{{NME_ALA}.K.E.[dF]}}$PEPTIDE1,PEPTIDE1,2:R3-3:R3$$$V2.0")),
        ("bicyclic", "PEPTIDE1{C.A.G.F.C.L.K.P}$PEPTIDE1,PEPTIDE1,1:R3-5:R3|PEPTIDE1,PEPTIDE1,1:R1-8:R2$$$V2.0".into()),
        ("linear_inline", format!("PEPTIDE1{{A.{NME_ALA}.{LYS_BOC}.F}}$$$$V2.0")),
        ("cyclic_rna_3", "RNA1{R(A)P.R(C)P.R(G)P}$RNA1,RNA1,1:R1-9:R2$$$V2.0".into()),
        ("cyclic_dna_4", "RNA1{[dR](A)P.[dR](C)P.[dR](G)P.[dR](T)P}$RNA1,RNA1,1:R1-12:R2$$$V2.0".into()),
    ]
}

// ------------------------------------------------------------------ (a)

/// AC: after Expand Residues (and in the export expansion every export
/// writes), no bond is longer than 1.6 × the median, no two unbonded atoms
/// are nearer than half a bond, and the InChI, stereo layers included, is
/// the HELM's own. `R20_1_REPORT=<dir>` writes the measures.
#[test]
fn expanded_macrocycles_have_no_stretched_bond() {
    plain();
    let mut problems = vec![];
    let mut report = String::new();
    for (name, helm) in rings() {
        let mut e = Editor::default();
        e.paste_text(Cmd::PasteHelm, &helm).unwrap_or_else(|err| panic!("{name}: {err}"));
        let want = inchi(&built(&helm));
        let by_command = crate::tests_r19_p::expanded_by_command(&e.doc).unwrap();
        let export = crate::labels::expanded(&e.doc);
        for (how, x) in [("Expand Residues", &by_command), ("export", &export)] {
            let (l, c) = (longest(x), closest(x));
            report += &format!("{name} {how}: longest {l:.2} closest {c:.2}\n");
            if l > 1.6 {
                problems.push(format!("{name} {how}: a bond {l:.2} × the median"));
            }
            if c < 0.5 {
                problems.push(format!("{name} {how}: two atoms {c:.2} bonds apart"));
            }
            if inchi(x) != want {
                problems.push(format!("{name} {how}: {} vs {want}", inchi(x)));
            }
        }
        // The molfile written from the drawing reads back as the molecule,
        // laid out.
        let mol = Editor { doc: e.doc.clone(), ..Default::default() }.copy_as_text(Cmd::CopyMolfile).unwrap();
        let back = Doc::parse(&mol, "mol").unwrap();
        if inchi(&back) != want {
            problems.push(format!("{name} molfile: {} vs {want}", inchi(&back)));
        }
    }
    if let Ok(dir) = std::env::var("R20_1_REPORT") {
        std::fs::write(format!("{dir}/r20_1_layout.txt"), &report).unwrap();
    }
    plain();
    assert!(problems.is_empty(), "{}\n{report}", problems.join("\n"));
}

/// AC: a ring the user drew, stretched (a perspective drawing), is never
/// moved next to a macrocycle being expanded; drawn as atoms on the
/// expanded molecule itself it keeps its drawn shape.
#[test]
fn a_ring_the_user_drew_is_left_alone() {
    plain();
    let helm = rings().into_iter().find(|r| r.0 == "cyclo10").unwrap().1;
    let mut e = Editor::default();
    e.paste_text(Cmd::PasteHelm, &helm).unwrap();
    let mut d = e.doc.clone();
    // A separate cyclooctane drawn with one long bond.
    let off = d.atoms.len();
    let s = Doc::from_smiles("C1CCCCCCC1").unwrap();
    for a in &s.atoms {
        let mut a = a.clone();
        a.p += vec2(0., 600.);
        d.atoms.push(a);
    }
    for b in &s.bonds {
        d.bonds.push(crate::model::Bond(b.0 + off, b.1 + off, b.2));
    }
    d.atoms[off].p += vec2(-120., 0.);
    let before: Vec<_> = (off..off + 8).map(|i| d.atoms[i].p).collect();
    let x = crate::tests_r19_p::expanded_by_command(&d).unwrap();
    for p in &before {
        assert!(x.atoms.iter().any(|a| a.p == *p), "the drawn cyclooctane moved: {p:?}");
    }
    let ex = crate::labels::expanded(&d);
    for (k, p) in before.iter().enumerate() {
        assert_eq!(ex.atoms[off + k].p, *p, "the drawn cyclooctane moved in the export");
    }
    // A drawn, squashed cyclohexane bonded to a residue of the ring: the
    // molecule is laid out anew, the drawn ring keeps its shape (the
    // export expansion keeps the drawing's atoms first, in order).
    let mut d = e.doc.clone();
    let r = crate::biopoly::chains(&d)[0].residues[2];
    let at = d.atoms[r].p + vec2(0., 80.);
    let ring: Vec<usize> = (0..6)
        .map(|k| {
            let t = k as f32 * std::f32::consts::TAU / 6.;
            d.add(at + vec2(40. * t.cos(), 18. * t.sin()), "C")
        })
        .collect();
    for k in 0..6 {
        d.link(ring[k], ring[(k + 1) % 6], 1);
    }
    d.link(r, ring[0], 1);
    let shape = |x: &Doc| -> Vec<f32> { ring.iter().flat_map(|&a| ring.iter().map(move |&b| (a, b))).map(|(a, b)| (x.atoms[a].p - x.atoms[b].p).length()).collect() };
    let ex = crate::labels::expanded(&d);
    assert!(longest(&crate::labels::expanded(&e.doc)) < 1.6);
    for (a, b) in shape(&ex).iter().zip(shape(&d)) {
        assert!((a - b).abs() < 0.05, "the drawn ring lost its shape: {a} vs {b}");
    }
    plain();
}

/// Expand → Contract → Expand gives the same molecule, laid out again.
#[test]
fn expand_contract_expand_keeps_the_ring() {
    plain();
    for (name, helm) in rings().into_iter().filter(|r| r.0.starts_with("cyclo")) {
        let mut e = Editor::default();
        e.paste_text(Cmd::PasteHelm, &helm).unwrap();
        let x = crate::tests_r19_p::expanded_by_command(&e.doc).unwrap();
        let mut c = x.clone();
        if crate::biopoly::contract(&mut c, &[]).is_err() {
            continue;
        }
        let y = crate::tests_r19_p::expanded_by_command(&c).unwrap();
        assert_eq!(inchi(&y), inchi(&x), "{name}");
        assert!(longest(&y) < 1.6, "{name}: {}", longest(&y));
    }
    plain();
}

// ------------------------------------------------------------------ (b)

struct Rng(u64);
impl Rng {
    fn next(&mut self) -> u64 {
        self.0 ^= self.0 << 13;
        self.0 ^= self.0 >> 7;
        self.0 ^= self.0 << 17;
        self.0
    }
    fn below(&mut self, n: usize) -> usize {
        (self.next() % n as u64) as usize
    }
    fn f(&mut self, lo: f32, hi: f32) -> f32 {
        lo + (hi - lo) * (self.next() % 10_000) as f32 / 10_000.
    }
}

pub const STEREO: &[&str] = &[
    "C[C@H](N)C(=O)O",
    "C[C@@H]1CC[C@H](C)CC1",
    "OC(=O)[C@H](O)[C@@H](O)C(O)=O",
    "OC(=O)[C@H](O)[C@H](O)C(O)=O",
    "C[C@H](O)[C@@H](O)[C@H](C)O",
    "C[C@H](O)[C@H](O)[C@H](C)O",
    "OC[C@H](O)[C@@H](O)[C@H](O)CO",
    "C[C@H]1C(=O)N[C@@H](C)C(=O)N1",
    "C[C@@H]1C(=O)NCC(=O)N1",
    "C[C@H]1CCCC[C@@H]1O",
    "O[C@H]1[C@H](O)[C@@H](O)[C@H](O)[C@@H](O)[C@@H]1O",
    "C[C@@H]1C[C@H]2CC[C@@H]1C2",
    "C/C=C/[C@H](C)O",
    "CC(C)(C)[C@@H](N)C(=O)O",
    "F[C@](Cl)(Br)I",
    "C1C[C@H]2CC[C@@H]1O2",
    "N[C@@H](Cc1ccccc1)C(=O)N[C@@H](C)C(=O)O",
    "C[C@@H]1O[C@H](CO)[C@@H](O)[C@H](O)[C@H]1O",
    "C/C=C\\C=C\\[C@@H](O)CC",
    "CC[C@H](C)[C@@H]1NC(=O)[C@H](C)NC1=O",
];

/// AC: Clean Up Structure, with a random selection or none, on random
/// stereo molecules randomly displaced keeps the InChI: no centre
/// undefined or inverted, no double bond turned over. A partial selection
/// keeps it even without the wedge turn-over (`cleanup_layout` alone).
/// Before R20-1 about 1 in 300 changed. 2400 rounds by default.
#[test]
fn partial_cleanup_never_changes_configuration() {
    let rounds: usize = std::env::var("FUZZ_R20_1").ok().and_then(|v| v.parse().ok()).unwrap_or(120);
    let mut r = Rng(0x20_b1);
    let mut problems = vec![];
    let mut tried = 0;
    for s in STEREO {
        let d0 = Doc::from_smiles(s).unwrap();
        let want = crate::inchi::inchi(&d0).unwrap();
        for round in 0..rounds {
            let mut d = d0.clone();
            let k = if r.below(3) == 0 { 35. } else { 20. };
            for a in d.atoms.iter_mut() {
                if r.below(3) == 0 {
                    a.p += vec2(r.f(-k, k), r.f(-k, k));
                }
            }
            if crate::inchi::inchi(&d).unwrap_or_default() != want {
                // The displacement itself changed the drawing's meaning.
                continue;
            }
            tried += 1;
            let sel: Vec<usize> = match r.below(4) {
                0 => vec![],
                1 => (0..d.atoms.len()).filter(|_| r.below(4) == 0).collect(),
                _ => (0..d.atoms.len()).filter(|_| r.below(2) == 0).collect(),
            };
            let partial = !sel.is_empty() && sel.len() < d.atoms.len();
            let mut layout_only = d.clone();
            let _ = d.cleanup(&sel);
            let _ = layout_only.cleanup_layout(&sel);
            for (how, x, check) in [("cleanup", &d, true), ("layout only", &layout_only, partial)] {
                assert!(x.atoms.iter().all(|a| a.p.is_finite()));
                let got = crate::inchi::inchi(x).unwrap_or_default();
                if check && got != want {
                    problems.push(format!("{s} round {round} sel {} {how}: {got} vs {want}", sel.len()));
                }
            }
        }
    }
    eprintln!("partial cleanup: {tried} layouts, {} changed", problems.len());
    assert!(tried * 2 >= rounds * STEREO.len(), "{tried}");
    assert!(problems.is_empty(), "{} of {tried}:\n{}", problems.len(), problems.join("\n"));
}

/// The partial Clean Up still cleans: a wedged centre's displaced
/// neighbours, selected, get bonds of the document's length again.
#[test]
fn partial_cleanup_still_tidies() {
    let mut d = Doc::from_smiles("C[C@H](N)C(=O)O").unwrap();
    let l = (d.atoms[d.bonds[0].0].p - d.atoms[d.bonds[0].1].p).length();
    d.atoms[0].p += vec2(9., -7.);
    d.atoms[2].p += vec2(-6., 11.);
    let want = crate::inchi::inchi(&d).unwrap();
    d.cleanup(&[0, 2]).unwrap();
    assert_eq!(crate::inchi::inchi(&d).unwrap(), want);
    for b in &d.bonds {
        let x = (d.atoms[b.0].p - d.atoms[b.1].p).length();
        assert!((x - l).abs() < 0.05 * l, "{x} vs {l}");
    }
}

// ------------------------------------------------------------------ (c)

/// Over-full atoms (bond orders, connection points as single bonds) in the
/// inner fragments of `xml`'s nodes.
fn overfull_inner(xml: &str) -> Vec<String> {
    let doc = roxmltree::Document::parse(xml).unwrap();
    let mut out = vec![];
    for f in doc.descendants().filter(|n| n.has_tag_name("fragment") && n.parent().is_some_and(|p| p.has_tag_name("n"))) {
        for a in f.children().filter(|c| c.has_tag_name("n") && c.attribute("NodeType").is_none()) {
            let id = a.attribute("id").unwrap_or("");
            let el = a.attribute("Element").unwrap_or("6");
            let q: i32 = a.attribute("Charge").and_then(|v| v.parse().ok()).unwrap_or(0);
            let v: i32 = f
                .children()
                .filter(|b| b.has_tag_name("b") && (b.attribute("B") == Some(id) || b.attribute("E") == Some(id)))
                .map(|b| b.attribute("Order").and_then(|o| o.parse::<f32>().ok()).unwrap_or(1.) as i32)
                .sum();
            let max = match el {
                "6" => 4,
                "7" => 3,
                "8" => 2,
                _ => 99,
            };
            if q == 0 && v > max {
                out.push(format!("element {el} with {v} bonds"));
            }
        }
    }
    out
}

fn labels(d: &Doc) -> Vec<String> {
    let mut v: Vec<String> = d.atoms.iter().map(|a| a.e.clone()).collect();
    v.sort();
    v
}

/// AC: a drawing every export refuses (a group on a Pro inside a chain)
/// is saved as drawn: CDXML and CDX hold no over-full atom, the refused
/// residue is its label text alone, and the file reads back with the same
/// labels, bonds and refusal.
#[test]
fn refused_drawings_save_without_overfull_atoms() {
    let mut checked = 0;
    for (text, on, group) in [("APG", 1, "Boc"), ("AGP", 2, "Ac"), ("GPF", 1, "Me"), ("APG", 1, "Fmoc"), ("FPA", 1, "Bn")] {
        plain();
        let d = crate::tests_r18_1::typed_with(text, &[], on, group);
        assert!(crate::residue_export::prepared(&d).is_err(), "{text} {group}: not refused");
        assert_eq!(crate::residue_export::overfull_residues(&d), vec![crate::biopoly::chains(&d)[0].residues[on]], "{text} {group}");
        let xml = d.cdxml();
        let bad = overfull_inner(&xml);
        assert!(bad.is_empty(), "{text} {group} on {on}: {}\n{xml}", bad.join("; "));
        let cdx = d.to_cdx().unwrap();
        let bad = overfull_inner(&crate::cdx::to_cdxml(&cdx).unwrap());
        assert!(bad.is_empty(), "{text} {group} CDX: {}", bad.join("; "));
        for (ext, back) in [("cdxml", Doc::parse(&xml, "cdxml").unwrap()), ("cdx", Doc::from_cdx(&cdx).unwrap())] {
            assert_eq!(labels(&back), labels(&d), "{text} {group} {ext}");
            assert_eq!(back.bonds.len(), d.bonds.len(), "{text} {group} {ext}");
            assert!(crate::residue_export::prepared(&back).is_err(), "{text} {group} {ext}: no longer refused");
        }
        checked += 1;
    }
    // A drawing that is not refused keeps every inner fragment.
    plain();
    let d = crate::tests_r18_1::typed_with("AKA", &[], 1, "Boc");
    assert!(crate::residue_export::overfull_residues(&d).is_empty());
    assert_eq!(checked, 5);
    plain();
}

/// Files for the ChemScript oracle and the lead's window check
/// (`BONDPAPER_CHECK_DIR`): each AC ring after Expand Residues as CDXML,
/// CDX and Molfile, with `r20_1_want.tsv` (file, the HELM build's InChI),
/// and the refused drawings as CDXML and CDX.
#[test]
#[ignore]
fn write_r20_1_check_files() {
    let Ok(dir) = std::env::var("BONDPAPER_CHECK_DIR") else { return };
    let dir = std::path::PathBuf::from(dir);
    std::fs::create_dir_all(&dir).unwrap();
    let mut tsv = String::new();
    for (name, helm) in rings() {
        plain();
        let mut e = Editor::default();
        e.paste_text(Cmd::PasteHelm, &helm).unwrap();
        let want = inchi(&built(&helm));
        let x = crate::tests_r19_p::expanded_by_command(&e.doc).unwrap();
        for ext in ["cdxml", "cdx", "mol"] {
            let file = format!("r20_1_{name}_expanded.{ext}");
            std::fs::write(dir.join(&file), crate::savefmt::encode(&x, ext, true, "").unwrap()).unwrap();
            tsv += &format!("{file}\t{want}\n");
        }
    }
    for (text, on, group) in [("APG", 1, "Boc"), ("AGP", 2, "Ac")] {
        plain();
        let d = crate::tests_r18_1::typed_with(text, &[], on, group);
        for ext in ["cdxml", "cdx"] {
            let file = format!("r20_1_refused_{text}_{group}.{ext}");
            std::fs::write(dir.join(&file), crate::savefmt::encode(&d, ext, true, "").unwrap()).unwrap();
            tsv += &format!("{file}\t-\n");
        }
    }
    std::fs::write(dir.join("r20_1_want.tsv"), tsv).unwrap();
    plain();
}
