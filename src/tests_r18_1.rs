//! R18-1: side-chain protecting groups as inline residues (X6c).
//!
//! A peptide with a protecting group on a side chain (Boc or Fmoc on Lys,
//! OtBu on Asp, OBn on Glu, Trt on Cys) copies as HELM with that residue as
//! one inline-SMILES monomer that keeps its configuration, and is saved in
//! ChemDraw's monomer form. The carbamate of a Boc is no peptide bond
//! (`helm_read::backbone_cut`, `side_chain_merge`), and a group drawn on a
//! residue label goes on its side-chain point (`side_groups`), so the label
//! drawing and the atom drawing are the same molecule and copy the same.
use crate::biopoly;
use crate::commands::Cmd;
use crate::editor::{Editor, Tool};
use crate::model::Doc;
use crate::tests_r7_3::{elements, hill};
use eframe::egui::vec2;

fn plain() {
    crate::monomer_libs::reset_test_state();
}
fn formula(d: &Doc) -> String {
    hill(&elements(d))
}
fn copied(d: &Doc) -> Result<String, String> {
    let e = Editor { doc: d.clone(), ..Default::default() };
    e.copy_as_text(Cmd::CopyHelm)
}
fn built(helm: &str) -> Doc {
    crate::helm_build::structure(helm, crate::monomers::global()).unwrap()
}
/// CIP labels of the defined centres, sorted, and the undefined count.
fn cip(d: &Doc) -> (Vec<char>, usize) {
    let s = d.stereo();
    let mut v: Vec<char> = s.centres.iter().filter_map(|c| c.1).collect();
    v.sort_unstable();
    (v, s.centres.iter().filter(|c| c.1.is_none()).count())
}
fn monomer_form(d: &Doc) -> bool {
    String::from_utf8_lossy(&crate::savefmt::encode(d, "cdxml", true, "").unwrap()).contains(r#"NodeType="Monomer""#)
}
/// Saved as `ext` and reopened in a fresh session.
fn through(d: &Doc, ext: &str) -> Doc {
    let bytes = crate::savefmt::encode(d, ext, true, "").unwrap();
    plain();
    if ext == "cdx" {
        Doc::from_cdx(&bytes).unwrap()
    } else {
        Doc::parse(&String::from_utf8_lossy(&bytes), ext).unwrap()
    }
}
fn labels(d: &Doc) -> Vec<String> {
    biopoly::chains(d).into_iter().next().map(|c| c.residues.iter().map(|&i| d.atoms[i].e.clone()).collect()).unwrap_or_default()
}
fn run(d: &Doc, f: impl FnOnce(&mut Editor)) -> Result<Doc, String> {
    let mut e = Editor { doc: d.clone(), ..Default::default() };
    e.selection.atoms = (0..e.doc.atoms.len()).collect();
    f(&mut e);
    match e.error {
        Some(err) => Err(err),
        None => Ok(e.doc),
    }
}
fn expand(d: &Doc) -> Result<Doc, String> {
    run(d, |e| e.bio_expand())
}
fn contract(d: &Doc) -> Result<Doc, String> {
    run(d, |e| {
        e.selection = Default::default();
        e.bio_contract()
    })
}

/// `text` typed with the Monomer tool, residues `ds` switched to D, and
/// `group` drawn on residue `on`.
pub fn typed_with(text: &str, ds: &[usize], on: usize, group: &str) -> Doc {
    let mut e = Editor { tool: Tool::Monomer, ..Default::default() };
    e.bio.set = 0;
    for c in text.chars() {
        assert!(e.hotkey_char(c), "{c}");
    }
    if !ds.is_empty() {
        let c = biopoly::chains(&e.doc)[0].clone();
        e.selection.atoms = ds.iter().map(|&k| c.residues[k]).collect();
        e.bio_switch_stereo();
        e.selection = Default::default();
    }
    let r = biopoly::chains(&e.doc)[0].residues[on];
    let p = e.doc.atoms[r].p + vec2(0., 30.);
    let g = e.doc.add(p, group);
    e.doc.link(r, g, 1);
    e.doc
}

/// The monomers of the first polymer of `helm`.
fn units(helm: &str) -> Vec<String> {
    let h = crate::helm::Helm::parse(helm).unwrap();
    h.polymers[0].expanded(100).unwrap().into_iter().map(|e| e.id).collect()
}

/// The protected chains of the AC: (typed text, D residues, residue with
/// the group, group label, the same peptide as SMILES (H-…-OH), the library
/// monomers expected around the inline one, CIP labels of the whole chain).
type Case = (&'static str, Vec<usize>, usize, &'static str, &'static str, Vec<&'static str>, Vec<char>);
fn cases() -> Vec<Case> {
    vec![
        ("AKA", vec![0, 2], 1, "Boc", "C[C@@H](N)C(=O)N[C@@H](CCCCNC(=O)OC(C)(C)C)C(=O)N[C@H](C)C(O)=O", vec!["dA", "", "dA"], vec!['R', 'R', 'S']),
        ("FKLKA", vec![1], 3, "Boc", "N[C@@H](Cc1ccccc1)C(=O)N[C@H](CCCCN)C(=O)N[C@@H](CC(C)C)C(=O)N[C@@H](CCCCNC(=O)OC(C)(C)C)C(=O)N[C@@H](C)C(O)=O", vec!["F", "dK", "L", "", "A"], vec!['R', 'S', 'S', 'S', 'S']),
        ("AKA", vec![], 1, "Fmoc", "C[C@H](N)C(=O)N[C@@H](CCCCNC(=O)OCC1c2ccccc2-c2ccccc12)C(=O)N[C@@H](C)C(O)=O", vec!["A", "", "A"], vec!['S', 'S', 'S']),
        ("ADA", vec![], 1, "tBu", "C[C@H](N)C(=O)N[C@@H](CC(=O)OC(C)(C)C)C(=O)N[C@@H](C)C(O)=O", vec!["A", "", "A"], vec!['S', 'S', 'S']),
        ("AEA", vec![], 1, "Bn", "C[C@H](N)C(=O)N[C@@H](CCC(=O)OCc1ccccc1)C(=O)N[C@@H](C)C(O)=O", vec!["A", "", "A"], vec!['S', 'S', 'S']),
        ("ACA", vec![], 1, "Trt", "C[C@H](N)C(=O)N[C@@H](CSC(c1ccccc1)(c1ccccc1)c1ccccc1)C(=O)N[C@@H](C)C(O)=O", vec!["A", "", "A"], vec!['R', 'S', 'S']),
    ]
}

// ------------------------------------------------ AC 1 and 2: Copy As HELM

#[test]
fn protected_side_chains_copy_as_one_inline_residue() {
    plain();
    for (text, ds, on, group, smiles, around, centres) in cases() {
        let name = format!("{text}{ds:?}+{group}@{on}");
        let d = typed_with(text, &ds, on, group);
        let h = copied(&d).unwrap_or_else(|e| panic!("{name}: {e}"));
        let us = units(&h);
        // The library residues around, and one inline residue (the group
        // is not a monomer of its own).
        assert_eq!(us.len(), around.len(), "{name}: {h}");
        for (u, a) in us.iter().zip(&around) {
            if a.is_empty() {
                assert!(u.contains("[*:1]") && u.contains("[*:2]") && !u.contains("[*:3]"), "{name}: {h}");
            } else {
                assert_eq!(u, a, "{name}: {h}");
            }
        }
        assert_eq!(h.matches("[*:").count(), 2, "{name}: {h}");
        // The configuration of every centre, the protected residue's
        // included, and the formula.
        let b = built(&h);
        assert_eq!(cip(&b), (centres.clone(), 0), "{name}: {h}");
        assert_eq!(formula(&b), formula(&d), "{name}: {h}");
        // The group is on the side chain: the drawing is the peptide
        // written as SMILES (H-…-OH), atom for atom.
        let atoms = Doc::from_smiles(smiles).unwrap();
        assert_eq!(crate::residue_expand::plain_inchi(&b), crate::residue_expand::plain_inchi(&atoms), "{name}: {h}");
        assert_eq!(crate::inchi::inchi(&b).unwrap(), crate::inchi::inchi(&atoms).unwrap(), "{name}: {h}");
        // The same peptide drawn atom by atom copies the same HELM.
        assert_eq!(copied(&atoms).unwrap(), h, "{name}: drawn as atoms");
    }
    plain();
}

#[test]
fn protected_chains_save_in_monomer_form_and_reopen() {
    plain();
    for (text, ds, on, group, _, _, centres) in cases() {
        let name = format!("{text}{ds:?}+{group}@{on}");
        let d = typed_with(text, &ds, on, group);
        let h = copied(&d).unwrap();
        let f = formula(&d);
        assert!(monomer_form(&d), "{name}");
        for ext in ["cdxml", "cdx"] {
            let r = through(&d, ext);
            assert_eq!(formula(&r), f, "{name} {ext}");
            assert_eq!(copied(&r).unwrap(), h, "{name} {ext}");
            assert!(monomer_form(&r), "{name} {ext}: saved again");
            // The reopened chain expands with every centre defined.
            let x = expand(&r).unwrap();
            assert_eq!(formula(&x), f, "{name} {ext}");
            assert_eq!(cip(&x), (centres.clone(), 0), "{name} {ext}");
        }
    }
    plain();
}

// --------------------------------------------- side chain vs backbone cut

#[test]
fn a_carbamate_or_ester_on_a_side_chain_is_never_a_backbone_cut() {
    plain();
    // Boc on Lys's Nε: one residue, never "Boc" as a monomer or a cap.
    let d = typed_with("AKA", &[], 1, "Boc");
    let h = copied(&d).unwrap();
    assert_eq!(units(&h).len(), 3, "{h}");
    // An isopeptide between two library residues is still a connection
    // (K side chain to E side chain), not one merged residue.
    let iso = "PEPTIDE1{A.K.G.E.A}$PEPTIDE1,PEPTIDE1,2:R3-4:R3$$$V2.0";
    let b = built(iso);
    let back = crate::helm_read::helm_of(&b).unwrap();
    assert_eq!(units(&back), ["A", "K", "G", "E", "A"], "{back}");
    assert!(back.contains("R3"), "{back}");
    // A Boc-protected N terminus (no residue's side chain) is not merged
    // into a residue by this rule: the backbone amides stay cuts, and the
    // N-terminal Boc is read as before (or refused), never as a backbone
    // amide to the next residue.
    let nboc = Doc::from_smiles("CC(C)(C)OC(=O)N[C@@H](C)C(=O)NCC(=O)O").unwrap();
    if let Ok(h) = crate::helm_read::helm_of(&nboc) {
        assert!(units(&h).last().is_some_and(|u| u == "G"), "{h}");
        assert_eq!(formula(&built(&h)), formula(&nboc), "{h}");
    }
    // Two protected residues in one chain: two inline residues.
    let two = Doc::from_smiles("N[C@@H](CCCCNC(=O)OC(C)(C)C)C(=O)NCC(=O)N[C@@H](CC(=O)OC(C)(C)C)C(=O)O").unwrap();
    let h = crate::helm_read::helm_of(&two).unwrap();
    assert_eq!(units(&h).len(), 3, "{h}");
    assert_eq!(units(&h)[1], "G", "{h}");
    assert_eq!(formula(&built(&h)), formula(&two), "{h}");
    plain();
}

// ------------------------------------------- AC 3: the substituted.txt rows

#[test]
fn every_substituted_row_copies_as_helm() {
    plain();
    for (text, ds, on, group) in [("AIG", vec![], 1, "C"), ("AKA", vec![0, 2], 1, "Boc"), ("GSF", vec![2], 1, "tBu"), ("FKLKA", vec![1], 3, "Boc"), ("VIV", vec![0], 1, "C")] {
        let name = format!("{text}{ds:?}+{group}@{on}");
        let d = typed_with(text, &ds, on, group);
        let h = copied(&d).unwrap_or_else(|e| panic!("{name}: {e}"));
        assert!(!h.is_empty(), "{name}");
        for ext in ["cdxml", "cdx"] {
            let r = through(&d, ext);
            assert_eq!(copied(&r).unwrap(), h, "{name} {ext}");
        }
    }
    plain();
}

// -------------------------------------------------- AC 4: Expand/Contract

#[test]
fn protected_chains_expand_and_contract_back() {
    plain();
    for (text, ds, on, group, smiles, _, centres) in cases() {
        let name = format!("{text}{ds:?}+{group}@{on}");
        let d = typed_with(text, &ds, on, group);
        let names = labels(&d);
        let f = formula(&d);
        let x = expand(&d).unwrap_or_else(|e| panic!("{name}: {e}"));
        assert_eq!(formula(&x), f, "{name}");
        assert_eq!(cip(&x), (centres.clone(), 0), "{name}");
        // The group is on the side chain of the expansion too.
        let atoms = Doc::from_smiles(smiles).unwrap();
        assert_eq!(
            crate::residue_expand::plain_inchi(&crate::labels::expanded(&x)),
            crate::residue_expand::plain_inchi(&atoms),
            "{name}"
        );
        let c = contract(&x).unwrap_or_else(|e| panic!("{name}: {e}"));
        assert_eq!(labels(&c), names, "{name}");
        assert_eq!(formula(&c), f, "{name}");
        assert_eq!(copied(&c).unwrap(), copied(&d).unwrap(), "{name}");
        // The drawing from SMILES contracts to the same labels and group.
        let c2 = contract(&atoms).unwrap_or_else(|e| panic!("{name}: atoms: {e}"));
        assert_eq!(labels(&c2), names, "{name}: atoms");
        assert_eq!(copied(&c2).unwrap(), copied(&d).unwrap(), "{name}: atoms");
    }
    plain();
}

/// A group on a residue with no side-chain point (Ile) stays on its
/// nitrogen, as before; a methyl on Lys's Nα drawn as atoms is no longer
/// contracted onto the Lys label (a label puts it on Nε) and stays inline.
#[test]
fn groups_without_a_side_chain_point_stay_on_the_nitrogen() {
    plain();
    let d = typed_with("AIG", &[], 1, "C");
    let h = copied(&d).unwrap();
    let inline = units(&h)[1].clone();
    let m = Doc::from_smiles(&inline.replace("[*:1]", "[H]").replace("[*:2]", "O")).unwrap();
    // N-methyl: the nitrogen has two carbons.
    assert!(
        (0..m.atoms.len()).any(|i| m.atoms[i].e == "N" && m.bonds.iter().filter(|b| (b.0 == i || b.1 == i) && m.atoms[b.0 + b.1 - i].e == "C").count() == 2),
        "{h}"
    );
    let nme_lys = Doc::from_smiles("C[C@H](N)C(=O)N(C)[C@@H](CCCCN)C(=O)NCC(=O)O").unwrap();
    let c = contract(&nme_lys).unwrap();
    assert_eq!(formula(&c), formula(&nme_lys));
    assert!(!labels(&c).contains(&"Lys".to_string()) || crate::residue_expand::plain_inchi(&crate::labels::expanded(&c)) == crate::residue_expand::plain_inchi(&nme_lys));
    plain();
}

/// Check files for the window session: `AKA+Boc` (D-Ala ends) and the other
/// protected chains as CDXML and CDX in `BONDPAPER_CHECK_DIR`. Run with
/// `BONDPAPER_CHECK_DIR=<dir> cargo test --release
/// tests_r18_1::write_r18_1_check_files -- --ignored`.
#[test]
#[ignore]
fn write_r18_1_check_files() {
    let Some(dir) = std::env::var_os("BONDPAPER_CHECK_DIR") else { return };
    let dir = std::path::PathBuf::from(dir);
    std::fs::create_dir_all(&dir).unwrap();
    plain();
    let mut index = String::new();
    for (text, ds, on, group, _, _, _) in cases() {
        let d = typed_with(text, &ds, on, group);
        let name = format!("r18_1_{text}_{group}_at{on}{}", if ds.is_empty() { String::new() } else { "_d".into() });
        for ext in ["cdxml", "cdx"] {
            std::fs::write(dir.join(format!("{name}.{ext}")), crate::savefmt::encode(&d, ext, true, "").unwrap()).unwrap();
        }
        index += &format!("{name}\t{}\t{}\tmonomer form {}\n", formula(&d), copied(&d).unwrap_or_default(), monomer_form(&d));
    }
    std::fs::write(dir.join("r18_1_index.txt"), index).unwrap();
    plain();
}
