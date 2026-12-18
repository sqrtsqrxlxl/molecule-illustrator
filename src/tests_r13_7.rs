//! R13-7: File ▸ Biomolecule Editor (`crate::bio_editor`).
use crate::bio_editor::{self, View};
use crate::biopoly;
use crate::commands::Cmd;
use crate::editor::Editor;
use crate::helm::Helm;
use crate::model::Doc;

const CYCLIC: &str = "PEPTIDE1{A.C.D.E.F.G}$PEPTIDE1,PEPTIDE1,1:R1-6:R2$$$V2.0";
const LINEAR: &str = "PEPTIDE1{A.G.S.W}$$$$V2.0";

fn run(e: &mut Editor, cmd: Cmd) {
    e.exec(cmd, &eframe::egui::Context::default());
}
fn formula(d: &Doc) -> String {
    d.analyze().formula()
}
fn json(d: &Doc) -> String {
    serde_json::to_string(d).unwrap()
}
/// A drawing with a pasted HELM selected, as the user would have it.
fn pasted(text: &str) -> Editor {
    let mut e = Editor::default();
    e.doc.add(emath::vec2(40., 40.), "C");
    e.paste_text(Cmd::PasteHelm, text).unwrap();
    assert!(e.error.is_none(), "{:?}", e.error);
    e
}
/// What Paste Special ▸ HELM of `text` gives.
fn paste_formula(text: &str) -> String {
    let mut e = Editor::default();
    e.paste_text(Cmd::PasteHelm, text).unwrap();
    formula(&e.doc)
}
fn labels(d: &Doc) -> Vec<Vec<String>> {
    biopoly::chains(d).iter().map(|c| c.residues.iter().map(|&i| d.atoms[i].e.clone()).collect()).collect()
}

/// The backlog's acceptance case: the HELM of a cyclic peptide edited in
/// the editor and applied gives the formula of Paste Special ▸ HELM of
/// that text, the chain stays a ring of residues in place, and Undo
/// restores the original exactly.
#[test]
fn editing_the_helm_of_a_cyclic_peptide_applies_as_paste_special_would() {
    let mut e = pasted(CYCLIC);
    let before = e.doc.clone();
    let stays = e.doc.atoms[0].clone();
    let ring = biopoly::chains(&e.doc)[0].clone();
    assert!(ring.cyclic && ring.len() == 6);
    let old_centre = {
        let ps: Vec<_> = ring.atoms().iter().map(|&i| e.doc.atoms[i].p).collect();
        let lo = ps.iter().fold(emath::Vec2::splat(f32::MAX), |a, &b| a.min(b));
        let hi = ps.iter().fold(emath::Vec2::splat(f32::MIN), |a, &b| a.max(b));
        (lo + hi) * 0.5
    };
    e.selection = Default::default();
    e.selection.atoms = vec![ring.residues[2]];
    run(&mut e, Cmd::BiomoleculeEditor);
    let ed = &e.bio_editor;
    assert!(ed.open && ed.target.is_some());
    assert_eq!(ed.helm, CYCLIC, "the HELM view shows the selected ring");
    assert_eq!(ed.sequence, "Peptide 1: cyclo(Ala-Cys-Asp-Glu-Phe-Gly)");
    assert_eq!(ed.rows.len(), 6);
    // Edit the HELM: Ala → Ser, add a Lys before Gly.
    let edited = "PEPTIDE1{S.C.D.E.F.K.G}$PEPTIDE1,PEPTIDE1,1:R1-7:R2$$$V2.0";
    e.bio_editor.edit_helm(edited);
    assert!(e.bio_editor.message.is_none(), "{:?}", e.bio_editor.message);
    assert_eq!(e.bio_editor.sequence, "Peptide 1: cyclo(Ser-Cys-Asp-Glu-Phe-Lys-Gly)", "the sequence view follows");
    assert_eq!(e.bio_editor.rows.len(), 7, "the residue list follows");
    e.bio_editor_apply();
    assert!(e.error.is_none(), "{:?}", e.error);
    // The other atom is untouched, the ring is replaced, the formula is
    // Paste Special's.
    assert_eq!(e.doc.atoms[0], stays);
    let c = biopoly::chains(&e.doc);
    assert_eq!(c.len(), 1);
    assert!(c[0].cyclic && c[0].len() == 7);
    let sub = e.doc.subset(&c[0].atoms());
    assert_eq!(formula(&sub), paste_formula(edited));
    assert_eq!(crate::biopolymer::helm_text(&sub).unwrap(), edited);
    // In place: the new ring's centre is the old one's.
    let ps: Vec<_> = c[0].atoms().iter().map(|&i| e.doc.atoms[i].p).collect();
    let lo = ps.iter().fold(emath::Vec2::splat(f32::MAX), |a, &b| a.min(b));
    let hi = ps.iter().fold(emath::Vec2::splat(f32::MIN), |a, &b| a.max(b));
    assert!(((lo + hi) * 0.5 - old_centre).length() < 0.5, "kept in place");
    // One undo step restores the original exactly.
    assert_eq!(e.menu_text(Cmd::Undo), "Undo Biomolecule Editor");
    run(&mut e, Cmd::Undo);
    assert_eq!(json(&e.doc), json(&before));
    assert_eq!(e.doc, before);
}

/// The sequence text of a linear peptide, edited, replaces the chain.
#[test]
fn editing_the_sequence_text_of_a_linear_peptide_replaces_the_chain() {
    let mut e = pasted(LINEAR);
    let before = e.doc.clone();
    let c = biopoly::chains(&e.doc)[0].clone();
    e.selection.atoms = vec![c.residues[0]];
    e.bio_editor_open();
    // The document's three-letter style first, then one-letter codes.
    assert_eq!(e.bio_editor.sequence, "Peptide 1: Ala-Gly-Ser-Trp");
    e.bio_editor.set_one_letter(true);
    assert_eq!(e.bio_editor.sequence, "Peptide 1: AGSW");
    e.bio_editor.set_one_letter(false);
    // A D residue and a library monomer, typed three-letter.
    e.bio_editor.edit_sequence("Peptide 1: Ala-D-Ala-Aib-Ser-Trp");
    assert!(e.bio_editor.message.is_none(), "{:?}", e.bio_editor.message);
    let want = "PEPTIDE1{A.[dA].[Aib].S.W}$$$$V2.0";
    assert_eq!(e.bio_editor.helm, want, "the HELM view follows");
    e.bio_editor.set_one_letter(true);
    assert_eq!(e.bio_editor.sequence, "Peptide 1: Aa[Aib]SW", "lower case is the D form");
    e.bio_editor_apply();
    assert!(e.error.is_none(), "{:?}", e.error);
    assert_eq!(labels(&e.doc), [["Ala", "D-Ala", "Aib", "Ser", "Trp"]]);
    let c = biopoly::chains(&e.doc)[0].clone();
    assert_eq!(formula(&e.doc.subset(&c.atoms())), paste_formula(want));
    assert_eq!(e.copy_as_text(Cmd::CopyHelm).unwrap(), want);
    // Apply again (the editor now points at the new chain): one-letter text.
    e.bio_editor.edit_sequence("GGG");
    assert!(e.bio_editor.message.is_none(), "{:?}", e.bio_editor.message);
    e.bio_editor_apply();
    assert!(e.error.is_none(), "{:?}", e.error);
    assert_eq!(labels(&e.doc), [["Gly", "Gly", "Gly"]]);
    run(&mut e, Cmd::Undo);
    run(&mut e, Cmd::Undo);
    assert_eq!(e.doc, before, "two applies, two undo steps");
}

/// Invalid HELM shows the parser error and changes nothing, Apply
/// included.
#[test]
fn invalid_helm_shows_the_error_and_changes_nothing() {
    let mut e = pasted(CYCLIC);
    let before = e.doc.clone();
    e.selection.atoms = vec![biopoly::chains(&e.doc)[0].residues[0]];
    e.bio_editor_open();
    let seq = e.bio_editor.sequence.clone();
    let rows = e.bio_editor.rows.clone();
    let draft = e.bio_editor.draft.clone();
    for (bad, why) in [
        ("PEPTIDE1{A.C.D", Helm::parse("PEPTIDE1{A.C.D").unwrap_err()),
        ("PEPTIDE1{A.C}$$$$V9.9", Helm::parse("PEPTIDE1{A.C}$$$$V9.9").unwrap_err()),
        ("PEPTIDE1{A.[Zzz]}$$$$V2.0", crate::helm_build::structure("PEPTIDE1{A.[Zzz]}$$$$V2.0", crate::monomers::global()).unwrap_err()),
    ] {
        e.bio_editor.edit_helm(bad);
        let (v, m) = e.bio_editor.message.clone().expect("an error is shown");
        assert_eq!(v, View::Helm);
        assert_eq!(m, why, "the parser's own message");
        assert_eq!(e.bio_editor.helm, bad, "the typed text stays for fixing");
        assert_eq!(e.bio_editor.sequence, seq);
        assert_eq!(e.bio_editor.rows, rows);
        assert_eq!(e.bio_editor.draft, draft);
        e.bio_editor_apply();
        assert!(e.error.as_ref().is_some_and(|x| x.contains(&why)), "{:?}", e.error);
        e.error = None;
        assert_eq!(e.doc, before, "nothing changed");
        assert!(e.undo.len() <= 1, "no undo step was added");
    }
    // A bad sequence line likewise.
    e.bio_editor.edit_helm(CYCLIC);
    e.bio_editor.edit_sequence("Peptide 1: AC?D");
    assert_eq!(e.bio_editor.message.as_ref().map(|m| m.0), Some(View::Sequence));
    assert_eq!(e.bio_editor.helm, CYCLIC);
    e.bio_editor_apply();
    assert!(e.error.is_some());
    assert_eq!(e.doc, before);
}

/// The residue list edits the draft: change, insert and delete renumber
/// the connections, a ring stays a ring, and the details come from the
/// library.
#[test]
fn the_residue_list_edits_with_connections_renumbered() {
    let mut ed = bio_editor::BioEditor::default();
    ed.load("PEPTIDE1{C.A.G.C.K}$PEPTIDE1,PEPTIDE1,1:R3-4:R3$$$V2.0").unwrap();
    assert_eq!(ed.rows.len(), 5);
    let d = bio_editor::details(&ed.rows[0]);
    assert!(d.iter().any(|(k, v)| k == "Attachment points" && v.contains("R3")), "{d:?}");
    assert!(d.iter().any(|(k, v)| k == "Residue label" && v == "Cys"), "{d:?}");
    // Insert after Ala: the second Cys moves to 5.
    ed.insert_after(Some(1), "Aib");
    assert!(ed.message.is_none(), "{:?}", ed.message);
    assert_eq!(ed.helm, "PEPTIDE1{C.A.[Aib].G.C.K}$PEPTIDE1,PEPTIDE1,1:R3-5:R3$$$V2.0");
    // Delete Gly: back to 4.
    ed.delete_row(3);
    assert_eq!(ed.helm, "PEPTIDE1{C.A.[Aib].C.K}$PEPTIDE1,PEPTIDE1,1:R3-4:R3$$$V2.0");
    // Replace Ala with a three-letter label.
    ed.set_row(1, "Ser");
    assert_eq!(ed.helm, "PEPTIDE1{C.S.[Aib].C.K}$PEPTIDE1,PEPTIDE1,1:R3-4:R3$$$V2.0");
    assert_eq!(ed.sequence, "Peptide 1: Cys-Ser-Aib-Cys-Lys");
    // A cross-linked Cys cannot become Gly (no R3): error, nothing changes.
    let h = ed.helm.clone();
    ed.set_row(0, "G");
    assert_eq!(ed.message.as_ref().map(|m| m.0), Some(View::Residues));
    assert_eq!(ed.helm, h);
    assert!(ed.ready().is_err());
    // A ring stays a ring when residues come and go.
    let mut ring = bio_editor::BioEditor::default();
    ring.load(CYCLIC).unwrap();
    ring.delete_row(5);
    assert_eq!(ring.helm, "PEPTIDE1{A.C.D.E.F}$PEPTIDE1,PEPTIDE1,1:R1-5:R2$$$V2.0");
    ring.insert_after(None, "W");
    assert_eq!(ring.helm, "PEPTIDE1{W.A.C.D.E.F}$PEPTIDE1,PEPTIDE1,1:R1-6:R2$$$V2.0");
    assert_eq!(ring.sequence, "Peptide 1: cyclo(Trp-Ala-Cys-Asp-Glu-Phe)");
}

/// Sequence text of strands and several polymers reads back the same
/// HELM; cross-links survive a sequence edit at their positions.
#[test]
fn sequence_text_round_trips_strands_and_keeps_cross_links() {
    for helm in [
        "RNA1{[dR](A)P.[dR](C)P.[dR](G)P.[dR](T)}$$$$V2.0",
        "RNA1{R(A)P.R(C)P.R(G)P.R(U)}$$$$V2.0",
        "RNA1{R(A)P.[mR](C)P.R(G)P}$$$$V2.0",
        "PEPTIDE1{C.Y.F.Q}|PEPTIDE2{G.C.N.K}$PEPTIDE1,PEPTIDE2,1:R3-2:R3$$$V2.0",
        "PEPTIDE1{A.G'3'.W}$$$$V2.0",
        "PEPTIDE1{A.[dC].[Nle]}$PEPTIDE1,PEPTIDE1,1:R1-3:R2$$$V2.0",
    ] {
        let Ok(h) = Helm::parse(helm) else { panic!("{helm}") };
        if bio_editor::check(&h).is_err() {
            // A monomer only the installed libraries have.
            continue;
        }
        for one in [true, false] {
            let s = bio_editor::to_sequence(&h, one);
            let back = bio_editor::from_sequence(&s, Some(&h)).unwrap_or_else(|e| panic!("{s}: {e}"));
            assert_eq!(back.write(), helm, "{s}");
            // Read without the old draft, the text alone gives the same
            // polymers (the cross-link needs the draft).
            let alone = bio_editor::from_sequence(&s, None).unwrap();
            assert_eq!(alone.polymers, h.polymers, "{s}");
        }
    }
    let h = Helm::parse("PEPTIDE1{C.Y.F.Q}|PEPTIDE2{G.C.N.K}$PEPTIDE1,PEPTIDE2,1:R3-2:R3$$$V2.0").unwrap();
    assert_eq!(bio_editor::to_sequence(&h, true), "Peptide 1: CYFQ\nPeptide 2: GCNK");
    let edited = bio_editor::from_sequence("Peptide 1: CYFA\nPeptide 2: GCNKW", Some(&h)).unwrap();
    assert_eq!(edited.write(), "PEPTIDE1{C.Y.F.A}|PEPTIDE2{G.C.N.K.W}$PEPTIDE1,PEPTIDE2,1:R3-2:R3$$$V2.0");
    // DNA typed without a head: a strand of deoxynucleotides.
    let dna = bio_editor::from_sequence("DNA: acgt", None).unwrap();
    assert_eq!(dna.write(), "RNA1{[dR](A)P.[dR](C)P.[dR](G)P.[dR](T)}$$$$V2.0");
    // Terminal groups and letter case in the three-letter style.
    let p = bio_editor::from_sequence("H-ala-GLY-d-Ala-OH", None).unwrap();
    assert_eq!(p.write(), "PEPTIDE1{A.G.[dA]}$$$$V2.0");
    assert_eq!(bio_editor::from_sequence("Ala", None).unwrap().write(), "PEPTIDE1{A}$$$$V2.0");
}

/// With nothing selected the editor starts empty and Apply opens the
/// biopolymer in a new document; a full-atom selection stays atoms.
#[test]
fn nothing_selected_makes_a_new_document_and_atoms_stay_atoms() {
    let mut e = Editor::default();
    e.bio_editor_open();
    assert!(e.bio_editor.target.is_none() && e.bio_editor.draft.is_none());
    e.bio_editor_apply();
    assert!(e.error.take().is_some(), "nothing to apply yet");
    e.bio_editor.edit_sequence("cyclo(ACDEFG)");
    assert!(e.bio_editor.message.is_none(), "{:?}", e.bio_editor.message);
    assert_eq!(e.bio_editor.helm, CYCLIC);
    let before = e.doc.clone();
    e.bio_editor_apply();
    assert!(e.error.is_none(), "{:?}", e.error);
    assert_eq!(e.doc, before, "this drawing is untouched");
    let nd = e.query_search.expand_spawn.take().expect("a new document");
    assert_eq!(formula(&nd), paste_formula(CYCLIC));
    assert!(biopoly::chains(&nd)[0].cyclic);
    // A full-atom peptide selected: Apply draws atoms again.
    let mut e = Editor { doc: crate::helm_build::structure(LINEAR, crate::monomers::global()).unwrap(), ..Default::default() };
    e.selection.atoms = vec![0];
    e.bio_editor_open();
    assert!(e.bio_editor.message.is_none(), "{:?}", e.bio_editor.message);
    assert_eq!(e.bio_editor.helm, LINEAR);
    e.bio_editor.edit_sequence("AGSWG");
    e.bio_editor_apply();
    assert!(e.error.is_none(), "{:?}", e.error);
    assert!(biopoly::chains(&e.doc).is_empty(), "atoms, not residues");
    assert_eq!(e.copy_as_text(Cmd::CopyHelm).unwrap(), "PEPTIDE1{A.G.S.W.G}$$$$V2.0");
    // A selection that is no biopolymer says so.
    let mut e = Editor { doc: Doc::from_smiles("c1ccccc1").unwrap(), ..Default::default() };
    e.selection.atoms = vec![0];
    e.bio_editor_open();
    assert!(e.bio_editor.target.is_none());
    assert!(e.bio_editor.message.as_ref().is_some_and(|m| m.1.contains("not a biopolymer")));
}

/// A drawing changed behind the editor is not overwritten.
#[test]
fn a_drawing_changed_after_loading_is_not_overwritten() {
    let mut e = pasted(LINEAR);
    let c = biopoly::chains(&e.doc)[0].clone();
    e.selection.atoms = vec![c.residues[0]];
    e.bio_editor_open();
    let mut d = e.doc.clone();
    biopoly::replace(&mut d, c.residues[1], "Pro").unwrap();
    e.change(d);
    let now = e.doc.clone();
    e.bio_editor.edit_sequence("AAAA");
    e.bio_editor_apply();
    assert!(e.error.as_ref().is_some_and(|x| x.contains("Reload")), "{:?}", e.error);
    assert_eq!(e.doc, now);
    e.error = None;
    e.bio_editor_reload();
    assert_eq!(e.bio_editor.sequence, "Peptide 1: Ala-Pro-Ser-Trp");
}

/// The menu item is in the File menu and opens the window.
#[test]
fn the_file_menu_opens_the_editor() {
    let mut e = Editor::default();
    let items = crate::menus::menu_layout(&e, crate::commands::Menu::File);
    assert!(crate::menus::flat_cmds(&items).contains(&Cmd::BiomoleculeEditor));
    assert!(e.enabled(Cmd::BiomoleculeEditor));
    run(&mut e, Cmd::BiomoleculeEditor);
    assert!(e.bio_editor.open);
}
