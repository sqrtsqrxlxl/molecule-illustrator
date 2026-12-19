//! R14-3: HELM and editing leftovers.
//!
//! - DNA/RNA HELM pastes as a contracted strand (`helm_extra::STRANDS_AS_RESIDUES`).
//! - Repeats are written out on paste and in the Biomolecule Editor; `?`
//!   is an unknown residue with no structure, left out of the formula.
//! - Copy As HELM cuts a thioether bridge between two cysteines out as an
//!   inline CHEM linker; a cyclic dipeptide and a bicyclic K–E peptide
//!   paste as residues and copy back.
//! - Contract Residues on the context menu of an expanded biopolymer.
use crate::biopoly;
use crate::model::Doc;
use crate::monomers::Library;

fn lib() -> Library {
    Library::built_in()
}
fn formula(d: &Doc) -> String {
    d.analyze().formula()
}
fn full(helm: &str) -> Doc {
    crate::helm_build::structure(helm, &lib()).unwrap_or_else(|e| panic!("{helm}: {e}"))
}
fn helm_of(d: &Doc) -> String {
    crate::helm_read::helm_of(d).unwrap_or_else(|e| panic!("{e}"))
}
fn paste(helm: &str) -> Doc {
    let (d, residues) = crate::residue_lib::paste(helm, &Doc::default()).unwrap_or_else(|e| panic!("{helm}: {e}"));
    assert!(residues, "{helm} pastes as residues");
    d
}
fn labels(d: &Doc) -> Vec<Vec<String>> {
    biopoly::chains(d).iter().map(|c| c.residues.iter().map(|&i| d.atoms[i].e.clone()).collect()).collect()
}
fn residue_count(d: &Doc) -> usize {
    biopoly::chains(d).iter().map(|c| c.len()).sum()
}

/// AC: `RNA1{R(A)P.R(C)P.R(G)}$$$$V2.0` pastes as a contracted strand of
/// three nucleotides with the HELM formula, and copies back as itself.
#[test]
fn rna_and_dna_helm_paste_as_contracted_strands() {
    const { assert!(crate::helm_extra::STRANDS_AS_RESIDUES, "the switch is on by default") };
    for (helm, want) in [
        ("RNA1{R(A)P.R(C)P.R(G)}$$$$V2.0", "C29H37N13O18P2"),
        ("RNA1{[dR](A)P.[dR](C)P.[dR](G)}$$$$V2.0", ""),
        ("RNA1{R(A)P.R(C)P.R(G)P.R(U)}$$$$V2.0", ""),
    ] {
        let d = paste(helm);
        assert_eq!(residue_count(&d), helm.matches('(').count(), "{helm}: {:?}", labels(&d));
        let f = formula(&full(helm));
        if !want.is_empty() {
            assert_eq!(f, want);
        }
        assert_eq!(formula(&d), f, "{helm}");
        assert_eq!(helm_of(&d), helm, "{helm} copies back");
        // Expand Residues gives the same molecule.
        let mut x = d.clone();
        let c = biopoly::chain_at(&x, biopoly::chains(&x)[0].residues[0]).unwrap();
        biopoly::expand(&mut x, &c).unwrap();
        assert_eq!(formula(&x), f, "{helm} expanded");
    }
    // The paste command says so.
    let mut e = crate::editor::Editor::default();
    e.paste_text(crate::commands::Cmd::PasteHelm, "RNA1{R(A)P.R(C)P.R(G)}$$$$V2.0").unwrap();
    assert_eq!(residue_count(&e.doc), 3, "{}", e.status);
    assert!(e.status.starts_with("Pasted 3 residues"), "{}", e.status);
}

/// AC: `PEPTIDE1{(A.G)'3'}$$$$V2.0` pastes 6 residues; repeats of one
/// monomer and nested groups too; a range has no single structure.
#[test]
fn repeats_are_written_out_on_paste() {
    let d = paste("PEPTIDE1{(A.G)'3'}$$$$V2.0");
    assert_eq!(labels(&d), [["Ala", "Gly", "Ala", "Gly", "Ala", "Gly"]]);
    assert_eq!(formula(&d), formula(&full("PEPTIDE1{(A.G)'3'}$$$$V2.0")));
    assert_eq!(formula(&d), "C15H26N6O7");
    assert_eq!(helm_of(&d), "PEPTIDE1{A.G.A.G.A.G}$$$$V2.0");
    let d = paste("PEPTIDE1{C.W'2'.(A.(G.K)'2')'2'.C}$PEPTIDE1,PEPTIDE1,1:R3-14:R3$$$V2.0");
    assert_eq!(residue_count(&d), 14);
    assert_eq!(formula(&d), formula(&full("PEPTIDE1{C.W'2'.(A.(G.K)'2')'2'.C}$PEPTIDE1,PEPTIDE1,1:R3-14:R3$$$V2.0")));
    // A repeat inside a strand.
    let d = paste("RNA1{R(A)P.(R(C)P)'2'.R(G)}$$$$V2.0");
    assert_eq!(residue_count(&d), 4);
    // A range is refused with the reader's reason.
    let e = crate::residue_lib::paste("PEPTIDE1{A'2-4'}$$$$V2.0", &Doc::default()).unwrap_err();
    assert!(e.contains("no single structure"), "{e}");
}

/// The Biomolecule Editor applies a repeat as residues.
#[test]
fn the_biomolecule_editor_applies_repeats_as_residues() {
    let mut e = crate::editor::Editor::default();
    e.bio_editor_open();
    e.bio_editor.edit_helm("PEPTIDE1{(A.G)'3'}$$$$V2.0");
    assert!(e.bio_editor.message.is_none(), "{:?}", e.bio_editor.message);
    e.bio_editor_apply();
    assert!(e.error.is_none(), "{:?}", e.error);
    let nd = e.query_search.expand_spawn.take().expect("a new document");
    assert_eq!(labels(&nd), [["Ala", "Gly", "Ala", "Gly", "Ala", "Gly"]]);
}

/// `?` is an unknown residue: drawn, kept and copied as `?`, left out of
/// the formula with a warning and a status note, not expandable.
#[test]
fn unknown_monomers_are_residues_without_structure() {
    let helm = "PEPTIDE1{A.?.G}$$$$V2.0";
    let d = paste(helm);
    assert_eq!(labels(&d), [["Ala", "?", "Gly"]]);
    let q = d.atoms.iter().position(|a| a.e == "?").unwrap();
    assert!(biopoly::is_residue(&d, q));
    // H-Ala-·  and  ·-Gly-OH: the unknown monomer adds nothing.
    let a = d.analyze();
    assert_eq!(a.formula(), "C5H10N2O3");
    assert!(a.warnings.iter().any(|w| w.0 == q && w.1.contains("Unknown monomer")), "{:?}", a.warnings);
    assert_eq!(helm_of(&d), helm);
    assert_eq!(crate::helm_read::natural_analog_of(&d).unwrap(), helm);
    assert!(crate::helm_extra::unknown_note(&d).contains("1 unknown monomer"));
    let mut e = crate::editor::Editor::default();
    e.paste_text(crate::commands::Cmd::PasteHelm, helm).unwrap();
    assert!(e.status.contains("left out of the formula"), "{}", e.status);
    // Expand Residues refuses it.
    let mut x = d.clone();
    let c = biopoly::chain_at(&x, 0).unwrap();
    assert!(biopoly::expand(&mut x, &c).unwrap_err().contains("unknown monomer"));
    // Saved and read again: still a residue (the .bond flag; in CDXML by
    // its residue neighbours).
    for format in ["bond", "cdxml"] {
        let text = String::from_utf8(crate::savefmt::encode(&d, format, true, "").unwrap()).unwrap();
        let back = Doc::parse(&text, format).unwrap_or_else(|e| panic!("{format}: {e}"));
        assert_eq!(residue_count(&back), 3, "{format}");
        assert_eq!(formula(&back), "C5H10N2O3", "{format}");
    }
    // A `?` drawn on its own is not a residue.
    let mut lone = Doc::default();
    lone.add(Default::default(), "?");
    assert!(!biopoly::is_residue(&lone, 0));
    // Unknown monomers only: nothing says what kind of sequence it is.
    assert!(crate::residue_lib::paste("PEPTIDE1{?.?}$$$$V2.0", &Doc::default()).is_err());
    // A `?` at an end, and several in a row.
    let d = paste("PEPTIDE1{?.?.A.?}$$$$V2.0");
    assert_eq!(labels(&d), [["?", "?", "Ala", "?"]]);
    assert_eq!(helm_of(&d), "PEPTIDE1{?.?.A.?}$$$$V2.0");
}

/// AC: a Cys–CH2–S–CH2–Cys bridge (the two cysteine sulfurs joined by
/// CH2–S–CH2) copies as HELM with a CHEM linker and pastes back with the
/// same formula; so does an ethylene staple.
#[test]
fn a_thioether_bridge_copies_with_a_chem_linker() {
    // Drawn as atoms, no stereo: H-Cys-Gly-Cys-OH, sulfurs bridged.
    let drawn = Doc::from_smiles("NC1CSCSCSCC(NC(=O)CNC1=O)C(=O)O").unwrap();
    let helm = helm_of(&drawn);
    assert!(helm.starts_with("PEPTIDE1{C.G.C}|CHEM1{["), "{helm}");
    assert!(helm.contains("PEPTIDE1,CHEM1,1:R3-1:R") && helm.contains("PEPTIDE1,CHEM1,3:R3-1:R"), "{helm}");
    let back = full(&helm);
    assert_eq!(formula(&back), formula(&drawn));
    // The pasted structure reads as the same HELM again.
    assert_eq!(helm_of(&back), helm);
    // Built from HELM with a staple between residues 2 and 4.
    let staple = "PEPTIDE1{A.C.G.C.A}|CHEM1{[[*:1]CC[*:2]]}$PEPTIDE1,CHEM1,2:R3-1:R1|PEPTIDE1,CHEM1,4:R3-1:R2$$$V2.0";
    let d = full(staple);
    let h = helm_of(&d);
    assert!(h.starts_with("PEPTIDE1{A.C.G.C.A}|CHEM1{"), "{h}");
    assert_eq!(formula(&full(&h)), formula(&d));
    // Methionine's own thioether is not cut, and an S-methyl cysteine (one
    // bond to the rest, a cap, not a bridge) is no CHEM linker. Since R18-1
    // it is one inline-SMILES residue (a group on a side chain stays with
    // its residue, as ChemDraw writes a residue it has no monomer for); it
    // was "Not a biopolymer".
    assert_eq!(helm_of(&full("PEPTIDE1{M.G.M}$$$$V2.0")), "PEPTIDE1{M.G.M}$$$$V2.0");
    let capped = Doc::from_smiles("NC(CSC)C(=O)NCC(=O)O").unwrap();
    let h = crate::helm_read::helm_of(&capped).unwrap();
    assert!(h.starts_with("PEPTIDE1{[") && h.ends_with("].G}$$$$V2.0") && !h.contains("CHEM"), "{h}");
    assert_eq!(formula(&full(&h)), formula(&capped));
}

/// A cyclic dipeptide (diketopiperazine) and a bicyclic K–E peptide paste
/// as residues (the second link rides on the bond the two residues already
/// share) and copy back; Expand gives the same molecule.
#[test]
fn doubly_linked_residues_paste_and_copy_back() {
    for helm in [
        "PEPTIDE1{A.G}$PEPTIDE1,PEPTIDE1,1:R1-2:R2$$$V2.0",
        "PEPTIDE1{K.A.A.E}$PEPTIDE1,PEPTIDE1,1:R1-4:R2|PEPTIDE1,PEPTIDE1,1:R3-4:R3$$$V2.0",
        "PEPTIDE1{A.C.C.A}$PEPTIDE1,PEPTIDE1,2:R3-3:R3$$$V2.0",
        "PEPTIDE1{K.E}$PEPTIDE1,PEPTIDE1,1:R3-2:R3$$$V2.0",
    ] {
        let f = formula(&full(helm));
        let d = paste(helm);
        assert_eq!(formula(&d), f, "{helm}: {:?}", labels(&d));
        assert_eq!(biopoly::chains(&d).len(), 1, "{helm}");
        // Copy As HELM of the residues and of the full structure.
        let h = helm_of(&d);
        assert_eq!(formula(&full(&h)), f, "{helm} → {h}");
        let h2 = helm_of(&full(helm));
        assert_eq!(formula(&full(&h2)), f, "{helm} as atoms → {h2}");
        // Expand Residues.
        let mut x = d.clone();
        let c = biopoly::chains(&x)[0].clone();
        biopoly::expand(&mut x, &c).unwrap_or_else(|e| panic!("{helm}: {e}"));
        assert_eq!(formula(&x), f, "{helm} expanded");
        // Contract Residues of the atoms gives residues again.
        let mut y = full(helm);
        biopoly::contract(&mut y, &[]).unwrap_or_else(|e| panic!("{helm}: {e}"));
        assert_eq!(formula(&y), f, "{helm} contracted");
        assert_eq!(residue_count(&y), residue_count(&d), "{helm}");
    }
    assert_eq!(helm_of(&full("PEPTIDE1{A.G}$PEPTIDE1,PEPTIDE1,1:R1-2:R2$$$V2.0")), "PEPTIDE1{A.G}$PEPTIDE1,PEPTIDE1,1:R1-2:R2$$$V2.0");
    // The second link is kept by .bond and Bondpaper's CDXML.
    let d = paste("PEPTIDE1{A.G}$PEPTIDE1,PEPTIDE1,1:R1-2:R2$$$V2.0");
    for format in ["bond", "cdxml"] {
        let text = String::from_utf8(crate::savefmt::encode(&d, format, true, "").unwrap()).unwrap();
        let back = Doc::parse(&text, format).unwrap_or_else(|e| panic!("{format}: {e}"));
        assert_eq!(formula(&back), "C5H8N2O2", "{format}");
    }
    // A residue cannot be inserted into a doubly linked pair.
    let c = biopoly::chains(&d)[0].clone();
    let mut x = d.clone();
    assert!(biopoly::insert(&mut x, &c, 1, "Gly").is_err());
    // Its used points are not offered again.
    assert!(biopoly::attachment_points(&d, c.residues[0]).iter().all(|p| p.r != 1));
}

/// Contract Residues is on the context menu of an expanded peptide (atom,
/// bond or selection) and contracts its structure; a plain molecule has no
/// such item.
#[test]
fn contract_residues_is_on_the_context_menu() {
    use crate::context_menu::Target;
    use crate::menus::{context_layout, Act, Item};
    let mut e = crate::editor::Editor { doc: full("PEPTIDE1{A.C.D.E.F.G}$$$$V2.0"), ..Default::default() };
    let f = formula(&e.doc);
    let find = |items: &[Item]| {
        items.iter().find_map(|i| match i {
            Item::Act { text, act: Act::Bio(a), enabled: true, .. } if text == "Contract Residues" => Some(*a),
            _ => None,
        })
    };
    for t in [Target::Atom(3), Target::Bond(2)] {
        assert!(find(&context_layout(&e, t, Default::default())).is_some(), "{t:?}");
    }
    e.selection.atoms = (0..e.doc.atoms.len()).collect();
    let act = find(&context_layout(&e, Target::Selection, Default::default())).expect("on the selection");
    e.selection = Default::default();
    e.bio_act(act);
    assert!(e.error.is_none(), "{:?}", e.error);
    assert_eq!(residue_count(&e.doc), 6);
    assert_eq!(formula(&e.doc), f);
    assert!(e.status.contains("6 residues"), "{}", e.status);
    // A residue's own menu has none, and neither has benzene.
    assert!(find(&context_layout(&e, Target::Atom(biopoly::chains(&e.doc)[0].residues[0]), Default::default())).is_none());
    let b = crate::editor::Editor { doc: Doc::from_smiles("c1ccccc1C(=O)NC").unwrap(), ..Default::default() };
    assert!(find(&context_layout(&b, Target::Atom(0), Default::default())).is_none());
    // Two peptides drawn apart: the right-clicked one is contracted.
    let mut two = crate::editor::Editor { doc: full("PEPTIDE1{A.G}|PEPTIDE2{K.K}$$$$V2.0"), ..Default::default() };
    let groups = two.doc.groups();
    assert_eq!(groups.len(), 2);
    two.bio_act(crate::bio_display::BioAct::Contract(groups[1][0]));
    assert!(two.error.is_none(), "{:?}", two.error);
    assert_eq!(residue_count(&two.doc), 2);
}

