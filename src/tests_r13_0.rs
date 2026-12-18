//! R13-0: hygiene leftovers of the round-13 wave-1 packages.
//!
//! - A DNA or RNA strand typed or edited as residue labels is the strand:
//!   every nucleotide after the first carries its 5'-phosphate (`dA` then
//!   `DNAC` …), as Contract Residues reads strands. Typing `ACG` used to
//!   join three nucleosides with O–O bonds and no phosphate.
//! - Copy As HELM of a contracted strand gives the strand back (the parity
//!   tracker still said "Not a biopolymer").
use crate::biopoly;
use crate::model::Doc;
use crate::monomers::Library;

fn strand(labels: &[&str]) -> Doc {
    let v: Vec<String> = labels.iter().map(|s| (*s).to_string()).collect();
    biopoly::build(&v, Default::default(), &Default::default()).unwrap_or_else(|e| panic!("{e}"))
}
fn labels(d: &Doc) -> Vec<String> {
    biopoly::chain_at(d, 0).map(|c| c.residues.iter().map(|&i| d.atoms[i].e.clone()).collect()).unwrap_or_default()
}
fn termini(d: &Doc) -> (String, String) {
    let c = biopoly::chain_at(d, 0).unwrap();
    let t = |i: Option<usize>| i.map(|i| d.atoms[i].e.clone()).unwrap_or_default();
    (t(c.n_term), t(c.c_term))
}
fn formula(d: &Doc) -> String {
    crate::labels::expanded(d).analyze().formula()
}
/// The HELM of a DNA (`d`) or RNA (`r`) strand of these bases.
fn helm(kind: char, bases: &str) -> String {
    let sugar = if kind == 'd' { "[dR]" } else { "R" };
    let units: Vec<String> = bases.chars().map(|b| format!("{sugar}({b})")).collect();
    format!("RNA1{{{}}}$$$$V2.0", units.join("P."))
}
fn built(kind: char, bases: &str) -> Doc {
    crate::helm_build::structure(&helm(kind, bases), &Library::built_in()).unwrap_or_else(|e| panic!("{e}"))
}
/// Same molecule as the HELM build of the strand, and Copy As HELM gives
/// that HELM back.
fn is_strand(d: &Doc, kind: char, bases: &str) {
    let want = built(kind, bases);
    assert_eq!(formula(d), want.analyze().formula(), "{:?}", labels(d));
    assert_eq!(crate::biopolymer::helm_text(d).as_deref(), Ok(helm(kind, bases).as_str()), "{:?}", labels(d));
}

/// Building a strand from nucleoside labels gives the phosphate forms after
/// the first, so the labels are the strand typed.
#[test]
fn a_typed_strand_carries_its_phosphates() {
    let d = strand(&["dA", "dC", "dG", "dT"]);
    assert_eq!(labels(&d), ["dA", "DNAC", "DNAG", "DNAT"]);
    assert_eq!(termini(&d), ("H".into(), "H".into()));
    is_strand(&d, 'd', "ACGT");
    let r = strand(&["rA", "rC", "rU"]);
    assert_eq!(labels(&r), ["rA", "RNAC", "RNAU"]);
    is_strand(&r, 'r', "ACU");
    // Labels that already carry their phosphate are left as they are.
    is_strand(&strand(&["dA", "DNAC", "DNAG"]), 'd', "ACG");
    // Peptides are untouched.
    let p = strand(&["Ala", "Gly"]);
    assert_eq!(labels(&p), ["Ala", "Gly"]);
}

/// Appending, prepending and inserting in the middle keep the strand one
/// molecule in the order typed.
#[test]
fn inserting_into_a_strand_keeps_the_phosphodiesters() {
    let mut d = strand(&["dA", "dC"]);
    // Append (the Monomer tool after the last residue).
    let c = biopoly::chain_at(&d, 0).unwrap();
    biopoly::insert(&mut d, &c, 2, "dG").unwrap();
    is_strand(&d, 'd', "ACG");
    // Prepend: the old first nucleotide takes its phosphate.
    let c = biopoly::chain_at(&d, 0).unwrap();
    biopoly::insert(&mut d, &c, 0, "dT").unwrap();
    assert_eq!(labels(&d), ["dT", "DNAA", "DNAC", "DNAG"]);
    is_strand(&d, 'd', "TACG");
    // Middle.
    let c = biopoly::chain_at(&d, 0).unwrap();
    biopoly::insert(&mut d, &c, 2, "dA").unwrap();
    is_strand(&d, 'd', "TAACG");
    // RNA the same way.
    let mut r = strand(&["rG"]);
    for (pos, b) in [(1, "rC"), (0, "rU"), (3, "rA")] {
        let c = biopoly::chain_at(&r, 0).unwrap();
        biopoly::insert(&mut r, &c, pos, b).unwrap();
    }
    is_strand(&r, 'r', "UGCA");
}

/// Deleting the first nucleotide gives the next its 5'-OH back; deleting
/// any other leaves the rest joined.
#[test]
fn deleting_from_a_strand_keeps_it_one_molecule() {
    let mut d = strand(&["dA", "dC", "dG", "dT"]);
    let first = biopoly::chain_at(&d, 0).unwrap().residues[0];
    biopoly::delete(&mut d, first).unwrap();
    assert_eq!(labels(&d), ["dC", "DNAG", "DNAT"]);
    assert_eq!(termini(&d), ("H".into(), "H".into()));
    is_strand(&d, 'd', "CGT");
    let middle = biopoly::chain_at(&d, 0).unwrap().residues[1];
    biopoly::delete(&mut d, middle).unwrap();
    is_strand(&d, 'd', "CT");
    let last = *biopoly::chain_at(&d, 0).unwrap().residues.last().unwrap();
    biopoly::delete(&mut d, last).unwrap();
    is_strand(&d, 'd', "C");
}

/// Replacing a nucleotide anywhere gives the form its place needs.
#[test]
fn replacing_in_a_strand_keeps_the_phosphates() {
    let mut d = strand(&["dA", "dC", "dG"]);
    let c = biopoly::chain_at(&d, 0).unwrap();
    biopoly::replace(&mut d, c.residues[1], "dT").unwrap();
    biopoly::replace(&mut d, c.residues[0], "DNAG").unwrap();
    assert_eq!(labels(&d), ["dG", "DNAT", "DNAG"]);
    is_strand(&d, 'd', "GTG");
}

/// A strand prepended to a 5'-phosphate end gets an H cap, not an O–OH.
#[test]
fn a_strand_with_a_5_phosphate_end_keeps_its_caps_right() {
    // A strand whose first nucleotide carries its phosphate, capped with OH
    // (what deleting can never make, but a file or a hand edit can).
    let mut d = strand(&["dA", "dC"]);
    let c = biopoly::chain_at(&d, 0).unwrap();
    let (t, first) = (c.n_term.unwrap(), c.residues[0]);
    d.atoms[t].e = "OH".into();
    d.set_label(first, "DNAA");
    let f = formula(&d);
    // Read again: the phosphate end stays a phosphate, capped OH.
    let c = biopoly::chain_at(&d, 0).unwrap();
    assert_eq!(c.residues.iter().map(|&i| d.atoms[i].e.as_str()).collect::<Vec<_>>(), ["DNAA", "DNAC"]);
    let mut e = d.clone();
    biopoly::insert(&mut e, &c, 0, "dT").unwrap();
    assert_eq!(labels(&e), ["dT", "DNAA", "DNAC"]);
    assert_eq!(termini(&e).0, "H");
    is_strand(&e, 'd', "TAC");
    assert_ne!(formula(&e), f);
}

/// Copy As HELM of a strand Contract Residues made gives the strand back,
/// and so does a saved and reopened one.
#[test]
fn contracted_strands_copy_as_helm() {
    for (kind, bases) in [('d', "ACGTAC"), ('r', "ACGU")] {
        let mut d = built(kind, bases);
        biopoly::contract(&mut d, &[]).unwrap();
        is_strand(&d, kind, bases);
        for format in ["cdxml", "cdx", "bond"] {
            let bytes = crate::savefmt::encode(&d, format, true, "").unwrap();
            let back = if format == "cdx" {
                Doc::from_cdx(&bytes).unwrap()
            } else {
                Doc::parse(std::str::from_utf8(&bytes).unwrap(), format).unwrap()
            };
            is_strand(&back, kind, bases);
        }
    }
}

/// Center on Page with nothing selected moves gels and TLC plates with the
/// rest of the drawing, so they keep their place beside it (R13-8 left them
/// behind).
#[test]
fn center_on_page_takes_gels_and_plates_along() {
    use crate::commands::Cmd;
    use eframe::egui::{vec2, Context};
    let mut d = Doc::from_smiles("CCO").unwrap();
    d.gels.push(crate::gel::Gel::new(vec2(160., 60.), 3));
    d.plates.push(crate::tlc::Plate::new(vec2(20., 60.), 2));
    let mut e = crate::editor::Editor::default();
    e.change(d);
    let (g0, p0, a0) = (e.doc.gels[0].p, e.doc.plates[0].p, e.doc.atoms[0].p);
    e.exec(Cmd::CenterOnPage, &Context::default());
    // The gel and the plate keep their places relative to the molecule
    // (before, the molecule alone was centred and moved away from them).
    let moved = e.doc.atoms[0].p - a0;
    assert!((e.doc.gels[0].p - (g0 + moved)).length() < 1e-3);
    assert!((e.doc.plates[0].p - (p0 + moved)).length() < 1e-3);
    // The whole drawing, gels included, is centred on the page.
    let (lo, hi) = e.doc.bounds();
    let page = crate::docstyle::page_rect(&e.doc).center().to_vec2();
    assert!(((lo + hi) * 0.5 - page).length() < 0.5, "{lo:?} {hi:?} {page:?}");
}

/// Copy As HELM tells stereoisomers of one skeleton apart however many a
/// library holds: it used to look at the first six matches only, so with
/// threonine in every installed library allo-threonine was never reached
/// and read as "Not a biopolymer" (4 of the 1233 installed monomers).
#[test]
fn allo_threonine_is_recognised_behind_many_threonines() {
    let entry = |symbol: &str, smiles: &str| {
        format!(
            r#"{{"symbol": "{symbol}", "polymerType": "PEPTIDE", "monomerType": "Backbone", "naturalAnalog": "T", "smiles": "{smiles}",
                "rgroups": [{{"label": "R1", "capGroupName": "H"}}, {{"label": "R2", "capGroupName": "OH"}}]}}"#
        )
    };
    // L-threonine is (2S,3R), L-allo-threonine (2S,3S).
    let mut entries: Vec<String> = (1..=6).map(|k| entry(&format!("Thr{k}"), "C[C@@H](O)[C@H](N[H:1])C([OH:2])=O")).collect();
    entries.push(entry("aThr", "C[C@H](O)[C@H](N[H:1])C([OH:2])=O"));
    let mut l = Library::built_in();
    assert_eq!(l.load_json(&format!("[{}]", entries.join(",")), "test"), 7, "{:?}", l.skipped);
    let ix = crate::helm_read::Index::new(&l);
    for (helm, want) in [("PEPTIDE1{[aThr]}$$$$V2.0", "[aThr]"), ("PEPTIDE1{A.[aThr].G}$$$$V2.0", "[aThr]")] {
        let d = crate::helm_build::structure(helm, &l).unwrap();
        let back = crate::helm_read::recognize(&d, &l, &ix).unwrap_or_else(|e| panic!("{helm}: {e}")).write();
        assert!(back.contains(want), "{helm} -> {back}");
    }
    // Threonine itself is still the first of its kind.
    let d = crate::helm_build::structure("PEPTIDE1{T}$$$$V2.0", &l).unwrap();
    assert_eq!(crate::helm_read::recognize(&d, &l, &ix).unwrap().write(), "PEPTIDE1{T}$$$$V2.0");
}

/// Writes the round-13 drawings the lead opens in ChemDraw into
/// `BONDPAPER_CHECK_DIR` (or the temp folder), as CDXML and CDX, plus
/// `r13_check.txt` with each one's formula and Copy As HELM text:
/// typed and contracted strands, a lactam, a side-chain-to-tail
/// macrolactam, Show Unlinked Branches, a 2D spectrum, a baseline
/// correction and a style sheet without paper. The R13-2/R13-3 files come
/// from `write_biopolymer_check_files` and `write_r13_3_check_files`.
/// Run with `cargo test --release write_r13_check_files -- --ignored`.
#[test]
#[ignore]
fn write_r13_check_files() {
    use crate::spectrum::{Class, Spectrum};
    use crate::spectrum_edit::Op;
    use crate::spectrum_ext::SAct;
    let dir = std::env::var("BONDPAPER_CHECK_DIR").map(std::path::PathBuf::from).unwrap_or_else(|_| std::env::temp_dir());
    std::fs::create_dir_all(&dir).unwrap();
    let mut docs: Vec<(&str, Doc)> = vec![];
    docs.push(("r13_dna_typed", strand(&["dA", "dC", "dG", "dT", "dA", "dC"])));
    docs.push(("r13_rna_typed", strand(&["rA", "rC", "rG", "rU"])));
    let mut contracted = built('d', "ACGTAC");
    biopoly::contract(&mut contracted, &[]).unwrap();
    docs.push(("r13_dna_contracted", contracted));
    // H-Cys-Ala-Lys-Gly-Asp-OH with a Lys–Asp side-chain lactam.
    let mut lactam = strand(&["Cys", "Ala", "Lys", "Gly", "Asp"]);
    let c = biopoly::chain_at(&lactam, 0).unwrap();
    biopoly::cross_link_at(&mut lactam, c.residues[2], 3, c.residues[4], 3).unwrap();
    docs.push(("r13_lactam", lactam));
    // Lys side chain to the chain's own C terminus.
    let mut tail = strand(&["Ala", "Lys", "Gly", "Phe"]);
    let c = biopoly::chain_at(&tail, 0).unwrap();
    biopoly::cross_link_at(&mut tail, c.residues[1], 3, c.residues[3], 2).unwrap();
    docs.push(("r13_side_chain_to_tail", tail));
    let mut unlinked = strand(&["Cys", "Gly", "Lys", "Ser"]);
    unlinked.display.bio.unlinked_branches = true;
    docs.push(("r13_unlinked_branches", unlinked));
    docs.push(("r13_2d_spectrum", crate::spectrum::doc_from_jcamp(&crate::tests_r13_8::jcamp_2d(64, 96)).unwrap()));
    // A UV trace on a curved baseline, and below it the same trace after
    // Correct Baseline ▸ Polynomial ▸ Order 2.
    let gauss = |x: f64, at: f64, w: f64| (-(x - at) * (x - at) / (2. * w * w)).exp();
    let ys: Vec<f64> = (0..=800).map(|i| i as f64).map(|x| 0.5 + 0.004 * x - 6e-6 * x * x + 10. * gauss(x, 200., 6.) + 6. * gauss(x, 520., 9.)).collect();
    let mut s = Spectrum { class: Class::UVVis, x_type: "Other".into(), y_type: "Absorbance".into(), x_label: "nm".into(), x_first: 0., x_step: 1., ys, ..Default::default() };
    s.full_view();
    s.find_peaks();
    let mut e = crate::editor::Editor::default();
    let mut d = e.doc.clone();
    d.figures.push(crate::spectrum::figure(s.clone(), eframe::egui::Vec2::ZERO));
    d.figures.push(crate::spectrum::figure(s, eframe::egui::vec2(0., 320.)));
    e.change(d);
    e.act(crate::menus::Act::Spectrum(SAct::Edit(1, Op::Polynomial(2))), &eframe::egui::Context::default());
    docs.push(("r13_baseline_before_after", e.doc.clone()));
    let mut text = String::new();
    for (name, d) in &docs {
        std::fs::write(dir.join(format!("{name}.cdxml")), d.cdxml()).unwrap();
        std::fs::write(dir.join(format!("{name}.cdx")), d.to_cdx().unwrap()).unwrap();
        let helm = crate::biopolymer::helm_text(d).unwrap_or_else(|e| e);
        text += &format!("{name}\tformula {}\tHELM {helm}\n", crate::labels::expanded(d).analyze().formula());
    }
    let mut sheet = crate::item_export::builtin_sheets().into_iter().next().unwrap();
    sheet.style.paper = crate::style::Paper::Drawing;
    sheet.chemdraw.clear();
    sheet.chemdraw_page.clear();
    std::fs::write(dir.join("r13_drawing_page.cds"), crate::item_export::sheet_cds(&sheet).unwrap()).unwrap();
    std::fs::write(dir.join("r13_check.txt"), text).unwrap();
}
