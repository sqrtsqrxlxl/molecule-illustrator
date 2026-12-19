//! R15-5: small leftovers of the monomer work.
//!
//! - Merge Side Chains With Residue keeps the residue's configuration in
//!   the document monomer it makes (`monomer_stereo::configure_like`).
//! - Monomer SMILES carry double-bond geometry as `/` `\`
//!   (`monomer_manager::stereo_smiles`, `monomer_stereo::double_bond_marks`).
//! - An opened document whose monomer has the symbol of an installed one
//!   but another structure keeps its own molecule under a new symbol, with
//!   a note (`monomer_libs::rename_conflicts`).
use crate::biopoly;
use crate::editor::{Editor, Tool};
use crate::model::Doc;
use crate::monomer_manager::stereo_smiles;
use crate::monomers::PolymerType;
use eframe::egui::vec2;

fn labels(d: &Doc) -> Vec<String> {
    let c = biopoly::chains(d).into_iter().next().expect("a chain");
    c.residues.iter().map(|&i| d.atoms[i].e.clone()).collect()
}
fn formula(d: &Doc) -> String {
    d.analyze().formula()
}
fn helm(d: &Doc) -> String {
    crate::biopolymer::helm_text(d).unwrap_or_else(|e| panic!("{e}"))
}
fn typed(text: &str) -> Editor {
    let mut e = Editor { tool: Tool::Monomer, ..Default::default() };
    e.bio.set = 0;
    for c in text.chars() {
        assert!(e.hotkey_char(c), "{c}");
        assert!(e.error.is_none(), "{c}: {:?}", e.error);
    }
    e
}
/// Ala-Lys-Gly with a methyl on the Lys side chain, merged into `Lys1`.
fn merged_methyl_lysine() -> Editor {
    let mut e = typed("AKG");
    let lys = biopoly::chains(&e.doc)[0].residues[1];
    let p = e.doc.atoms[lys].p + vec2(0., 30.);
    let m = e.doc.add(p, "C");
    e.doc.link(lys, m, 1);
    e.selection.atoms = vec![lys];
    e.bio_merge();
    assert!(e.error.is_none(), "{:?}", e.error);
    assert_eq!(labels(&e.doc), ["Ala", "Lys1", "Gly"]);
    e
}
/// CIP labels of the defined centres of `d`.
fn cip(d: &Doc) -> Vec<char> {
    d.stereo().centres.iter().filter_map(|c| c.1).collect()
}

// ------------------------------------------------- merge keeps stereo

#[test]
fn a_merged_side_chain_keeps_the_residues_configuration() {
    crate::monomer_libs::reset_test_state();
    // The library's lysine is L, (S) at the α-carbon.
    let k = crate::residue_lib::monomer_of("Lys").unwrap();
    assert_eq!(cip(&k.build().unwrap().doc), ['S']);
    let e = merged_methyl_lysine();
    let m = crate::residue_lib::monomer_of("Lys1").expect("the document monomer");
    assert!(m.smiles.contains('@'), "{}", m.smiles);
    // Its structure has the residue's CIP label …
    assert_eq!(cip(&m.build().unwrap().doc), ['S'], "{}", m.smiles);
    // … and the formula of Nε-methyl lysine.
    let mut free = m.build().unwrap().doc.clone();
    for a in &mut free.atoms {
        a.map = 0
    }
    assert_eq!(formula(&free), "C7H16N2O2");
    // The SMILES reads back as L-Nε-methyl lysine.
    let back = Doc::from_smiles(&m.smiles.replace(":1]", "]").replace(":2]", "]")).unwrap();
    assert_eq!(cip(&back), ['S'], "{}", m.smiles);
    // Expand Residues draws the chain with the centre defined.
    let mut x = e.doc.clone();
    let c = biopoly::chains(&x)[0].clone();
    biopoly::expand(&mut x, &c).unwrap();
    assert!(cip(&x).contains(&'S'), "{:?}", cip(&x));
    // The chain is the same molecule and HELM.
    assert_eq!(helm(&e.doc), "PEPTIDE1{A.[Lys1].G}$$$$V2.0");
    crate::monomer_libs::reset_test_state();
}

#[test]
fn configure_like_copies_both_handednesses() {
    // A nickname-like structure without stereo takes the configuration of
    // the library structure, L or D.
    for (lib, want) in [("N[C@@H](CCCCN)C(=O)O", 'S'), ("N[C@H](CCCCN)C(=O)O", 'R'), ("N[C@@H](CS)C(=O)O", 'R')] {
        let lib = Doc::from_smiles(lib).unwrap();
        // Without the wedges (since verify-19 `Doc::smiles` writes them).
        let plain = {
            let mut f = lib.clone();
            for b in &mut f.bonds {
                if matches!(b.2, 4 | 5) {
                    b.2 = 1
                }
            }
            f.smiles().unwrap()
        };
        let mut nd = Doc::from_smiles(&plain).unwrap();
        assert!(cip(&nd).is_empty());
        assert_eq!(crate::monomer_stereo::configure_like(&mut nd, &lib, &[]), 1);
        assert_eq!(cip(&nd), [want]);
        assert_eq!(formula(&nd), formula(&lib));
    }
    // Nothing to copy from a structure that is not the same skeleton.
    let lib = Doc::from_smiles("N[C@@H](C)C(=O)O").unwrap();
    let mut nd = Doc::from_smiles("NC(CC)C(=O)O").unwrap();
    // (an extra carbon: Ala embeds in it, so its centre is still copied)
    assert!(crate::monomer_stereo::configure_like(&mut nd, &lib, &[]) <= 1);
    let mut other = Doc::from_smiles("OCCO").unwrap();
    assert_eq!(crate::monomer_stereo::configure_like(&mut other, &lib, &[]), 0);
}

// ------------------------------------------------- E/Z in monomer SMILES

#[test]
fn monomer_smiles_write_double_bond_geometry() {
    for (smiles, want) in [("C/C=C/C(=O)O", 'E'), ("C/C=C\\C(=O)O", 'Z'), ("OC(=O)/C=C/C(=O)O", 'E'), ("OC(=O)/C=C\\C(=O)O", 'Z')] {
        let d = Doc::from_smiles(smiles).unwrap();
        assert_eq!(d.stereo().bonds.iter().map(|b| b.1).collect::<Vec<_>>(), [want], "{smiles}");
        let s = stereo_smiles(&d).unwrap();
        assert!(s.contains('/') || s.contains('\\'), "{smiles} → {s}");
        let back = Doc::from_smiles(&s).unwrap();
        assert_eq!(back.stereo().bonds.iter().map(|b| b.1).collect::<Vec<_>>(), [want], "{smiles} → {s}");
        assert_eq!(formula(&back), formula(&d));
    }
    // With a stereocentre and attachment caps, as the Monomer Manager
    // writes them.
    let d = Doc::from_smiles("[H:1]N[C@@H](C/C=C/C)C(=O)[OH:2]").unwrap();
    let s = stereo_smiles(&d).unwrap();
    assert!(s.contains("@") && (s.contains('/') || s.contains('\\')), "{s}");
    assert!(s.contains(":1]") && s.contains(":2]"), "{s}");
    let back = Doc::from_smiles(&s).unwrap();
    assert_eq!(cip(&back), cip(&d), "{s}");
    assert_eq!(back.stereo().bonds.iter().map(|b| b.1).collect::<Vec<_>>(), ['E'], "{s}");
    let z = Doc::from_smiles("[H:1]N[C@@H](C/C=C\\C)C(=O)[OH:2]").unwrap();
    let sz = stereo_smiles(&z).unwrap();
    assert_eq!(Doc::from_smiles(&sz).unwrap().stereo().bonds.iter().map(|b| b.1).collect::<Vec<_>>(), ['Z'], "{sz}");
    // Two conjugated double bonds share a single bond.
    let d = Doc::from_smiles("C/C=C/C=C\\C(=O)O").unwrap();
    let want: Vec<char> = d.stereo().bonds.iter().map(|b| b.1).collect();
    assert_eq!(want.len(), 2);
    let s = stereo_smiles(&d).unwrap();
    let mut got: Vec<char> = Doc::from_smiles(&s).unwrap().stereo().bonds.iter().map(|b| b.1).collect();
    let mut want = want;
    got.sort();
    want.sort();
    assert_eq!(got, want, "{s}");
    // No geometry to write: the plain SMILES, as before.
    for plain in ["NC(C)C(=O)O", "C1CC=CCC1", "C=CC(=O)O", "CC(C)=CC"] {
        let d = Doc::from_smiles(plain).unwrap();
        assert_eq!(stereo_smiles(&d).unwrap(), d.smiles().unwrap(), "{plain}");
    }
}

#[test]
fn the_monomer_manager_captures_a_drawn_double_bond() {
    // A drawn (E)-alkene side chain made into a monomer keeps E.
    let d = Doc::from_smiles("[*:1]N[C@@H](C/C=C/C)C(=O)[*:2]").unwrap();
    let all: Vec<usize> = (0..d.atoms.len()).collect();
    let c = crate::monomer_manager::capture(&d, &all).unwrap();
    let draft = crate::monomer_manager::Draft::from_captured(&c).unwrap();
    assert!(draft.smiles.contains('/') || draft.smiles.contains('\\'), "{}", draft.smiles);
    let mut x = draft.clone();
    x.symbol = "Eal".into();
    x.name = "test".into();
    let m = x.monomer().unwrap();
    let b = m.build().unwrap();
    assert_eq!(b.doc.stereo().bonds.iter().map(|b| b.1).collect::<Vec<_>>(), ['E'], "{}", m.smiles);
    assert_eq!(cip(&b.doc), ['S'], "{}", m.smiles);
}

// ------------------------------------------------- clash with an installed monomer

/// The entry of the document monomer `Lys1` under the symbol `K` (so it
/// clashes with the built-in lysine), and a .bond text whose middle residue
/// is drawn with it.
fn clashing_k() -> (crate::monomer_libs::Entry, String, String) {
    crate::monomer_libs::reset_test_state();
    let e = merged_methyl_lysine();
    let f = formula(&e.doc);
    let mut entry = crate::monomer_libs::documents().into_iter().next().expect("a document monomer");
    entry.symbol = "K".into();
    let mut d = e.doc.clone();
    for a in &mut d.atoms {
        if a.e == "Lys1" {
            a.e = "Lys".into()
        }
    }
    d.monomers = vec![entry.clone()];
    let bond = serde_json::to_string(&d).unwrap();
    crate::monomer_libs::reset_test_state();
    (entry, bond, f)
}

#[test]
fn an_opened_monomer_clashing_with_an_installed_one_keeps_its_chemistry() {
    let (_, bond, f) = clashing_k();
    // The same drawing with the library's lysine is one CH2 lighter.
    assert_eq!(f, "C12H24N4O4");
    let dir = std::env::temp_dir().join(format!("bondpaper-r15-5-{}", std::process::id()));
    let _ = std::fs::remove_dir_all(&dir);
    std::fs::create_dir_all(&dir).unwrap();
    let p = dir.join("Methyl K.bond");
    std::fs::write(&p, &bond).unwrap();
    let mut e = Editor::default();
    e.load(p).unwrap();
    // The document's K is Lys2 here, with a note naming the library's K.
    assert!(e.status.contains("monomer K differs from the K of the"), "{}", e.status);
    assert!(e.status.contains("it is Lys2 here"), "{}", e.status);
    assert_eq!(labels(&e.doc), ["Ala", "Lys2", "Gly"]);
    // The molecule is the one saved, not the library's lysine.
    assert_eq!(formula(&e.doc), f);
    assert_eq!(helm(&e.doc), "PEPTIDE1{A.[Lys2].G}$$$$V2.0");
    // The library's own K is unchanged.
    let k = crate::residue_lib::monomer_of("Lys").unwrap();
    assert_eq!((k.symbol.as_str(), k.origin.as_str() != "Document"), ("K", true));
    // Saving carries the renamed definition; it reads back the same in a
    // fresh session.
    let cdxml = e.doc.cdxml();
    assert!(cdxml.contains("Lys2"));
    crate::monomer_libs::reset_test_state();
    let back = Doc::parse(&cdxml, "cdxml").unwrap();
    assert_eq!(labels(&back), ["Ala", "Lys2", "Gly"]);
    assert_eq!(formula(&back), f);
    // Opening the file again in the same session reuses Lys2 (no Lys3).
    let mut e2 = Editor::default();
    e2.load(dir.join("Methyl K.bond")).unwrap();
    assert_eq!(labels(&e2.doc), ["Ala", "Lys2", "Gly"], "{}", e2.status);
    let _ = std::fs::remove_dir_all(&dir);
    crate::monomer_libs::reset_test_state();
}

#[test]
fn the_same_monomer_written_differently_is_not_a_clash() {
    crate::monomer_libs::reset_test_state();
    let k = crate::residue_lib::monomer_of("Lys").unwrap().clone();
    let mut entry = crate::monomer_libs::entry_of(&k);
    // The same L-lysine, its SMILES written from the other end.
    entry.smiles = "[*:2]C(=O)[C@@H](N[*:1])CCCCN[*:3]".into();
    assert_ne!(entry.smiles, k.smiles);
    assert!(entry.same_chemistry(&k), "{}", k.smiles);
    // The mirror image is not the same monomer.
    let mut mirror = entry.clone();
    mirror.smiles = "[*:2]C(=O)[C@H](N[*:1])CCCCN[*:3]".into();
    assert!(!mirror.same_chemistry(&k));
    // R1 and R2 swapped is not the same either.
    let mut swapped = entry.clone();
    swapped.smiles = "[*:1]C(=O)[C@@H](N[*:2])CCCCN[*:3]".into();
    assert!(!swapped.same_chemistry(&k));
    // A document carrying the same lysine opens without a rename or note.
    let mut renamed = vec![entry];
    assert!(crate::monomer_libs::rename_conflicts(&mut renamed).is_empty());
    assert_eq!(renamed[0].symbol, "K");
    assert!(crate::monomer_libs::register(&renamed).is_empty());
    let _ = crate::monomer_libs::take_notes();
    // The mirror image clashes: renamed, nothing silently changed.
    let mut renamed = vec![mirror];
    let r = crate::monomer_libs::rename_conflicts(&mut renamed);
    assert_eq!(r, [("Lys".to_string(), "Lys2".to_string())]);
    assert_eq!(renamed[0].symbol, "Lys2");
    let notes = crate::monomer_libs::take_notes();
    assert!(notes.iter().any(|n| n.contains("it is Lys2 here")), "{notes:?}");
    assert_eq!(crate::monomers::global().find(PolymerType::Peptide, "K").map(|m| m.smiles.clone()), Some(k.smiles.clone()));
    crate::monomer_libs::reset_test_state();
}
