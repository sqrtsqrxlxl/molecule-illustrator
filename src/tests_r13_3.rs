//! R13-3: HELM paste as residues, any library monomer as a residue,
//! Switch Amino Acid Stereo (L ↔ D), the one-letter style, Replace
//! Current Monomer.
use crate::biopoly::{self, BioDisplay};
use crate::commands::Cmd;
use crate::editor::{Editor, Tool};
use crate::model::Doc;
use crate::monomers::{Library, PolymerType};
use crate::residue_lib;
use eframe::egui::Vec2 as V;

const AC: &str = "PEPTIDE1{[dA].[Aib].C.[Nle]}$$$$V2.0";

fn formula(d: &Doc) -> String {
    d.analyze().formula()
}
fn labels(d: &Doc) -> Vec<String> {
    let c = biopoly::chains(d);
    assert_eq!(c.len(), 1, "one chain");
    c[0].residues.iter().map(|&i| d.atoms[i].e.clone()).collect()
}
fn chain(names: &[&str]) -> Doc {
    let l: Vec<String> = names.iter().map(|s| s.to_string()).collect();
    biopoly::build(&l, V::ZERO, &BioDisplay::default()).unwrap()
}
fn editor(d: Doc) -> Editor {
    Editor { doc: d, ..Default::default() }
}
/// CIP labels of the drawing's stereocentres.
fn cips(d: &Doc) -> Vec<char> {
    d.stereo().centres.into_iter().filter_map(|c| c.1).collect()
}
fn reopened(d: &Doc) -> Vec<(&'static str, Doc)> {
    vec![
        ("cdxml", Doc::parse(&d.cdxml(), "cdxml").unwrap()),
        ("cdx", Doc::from_cdx(&d.to_cdx().unwrap()).unwrap()),
        ("bond", Doc::parse(&serde_json::to_string(d).unwrap(), "bond").unwrap()),
    ]
}

/// The backlog's acceptance case: four residue labels with the residue-sum
/// formula; Expand gives the full-atom structure with the same formula;
/// Contract gives the residues back; Copy As HELM gives the HELM back at
/// every step.
#[test]
fn helm_pastes_as_residues_and_expands_and_contracts() {
    let full = crate::helm_build::structure(AC, crate::monomers::global()).unwrap();
    let want = formula(&full);
    // D-Ala C3H7NO2 + Aib C4H9NO2 + Cys C3H7NO2S + Nle C6H13NO2 − 3 H2O.
    assert_eq!(want, "C16H30N4O5S");
    let mut e = Editor::default();
    e.paste_text(Cmd::PasteHelm, AC).unwrap();
    assert_eq!(labels(&e.doc), ["D-Ala", "Aib", "Cys", "Nle"]);
    assert!(e.doc.atoms.iter().any(|a| a.e == "H") && e.doc.atoms.iter().any(|a| a.e == "OH"), "termini drawn");
    assert_eq!(e.doc.atoms.len(), 6);
    assert_eq!(formula(&e.doc), want);
    assert_eq!(e.menu_text(Cmd::Undo), "Undo Paste HELM");
    assert_eq!(e.copy_as_text(Cmd::CopyHelm).unwrap(), AC);
    // Residues keep their spacing (no rescaling to a bond length).
    let c = biopoly::chains(&e.doc)[0].clone();
    let gap = (e.doc.atoms[c.residues[1]].p - e.doc.atoms[c.residues[0]].p).length();
    assert!(gap < e.doc.bond_length(), "{gap}");
    // Expand Residues: atoms, same formula, the monomers' stereo.
    e.selection.atoms = vec![c.residues[0]];
    e.bio_expand();
    assert!(e.error.is_none(), "{:?}", e.error);
    assert!(biopoly::chains(&e.doc).is_empty() && !crate::labels::has_custom(&e.doc));
    assert_eq!(formula(&e.doc), want);
    assert_eq!(cips(&e.doc).len(), 3, "D-Ala, Cys and Nle are stereocentres");
    assert_eq!(e.copy_as_text(Cmd::CopyHelm).unwrap(), AC);
    // Contract Residues: the four labels again.
    e.selection = Default::default();
    e.bio_contract();
    assert!(e.error.is_none(), "{:?}", e.error);
    assert_eq!(labels(&e.doc), ["D-Ala", "Aib", "Cys", "Nle"]);
    assert_eq!(formula(&e.doc), want);
    assert_eq!(e.copy_as_text(Cmd::CopyHelm).unwrap(), AC);
    // The residues survive CDXML, CDX and .bond.
    for (how, r) in reopened(&e.doc) {
        assert_eq!(labels(&r), ["D-Ala", "Aib", "Cys", "Nle"], "{how}");
        assert_eq!(formula(&r), want, "{how}");
        assert_eq!(biopoly::helm_of(&r).unwrap(), AC, "{how}");
    }
}

/// Ring closures and cross-links paste as residues too, with the same
/// formula as the full build and the same HELM back; what cannot be drawn
/// as residues (RNA, CHEM) still pastes as atoms.
#[test]
fn cyclic_and_cross_linked_helm_paste_as_residues() {
    for helm in [
        "PEPTIDE1{A.C.D.E.F.G}$PEPTIDE1,PEPTIDE1,1:R1-6:R2$$$V2.0",
        "PEPTIDE1{C.Y.F.Q}|PEPTIDE2{G.C.N.K}$PEPTIDE1,PEPTIDE2,1:R3-2:R3$$$V2.0",
        "PEPTIDE1{C.Y.F.Q.N.C.P.L.G}$PEPTIDE1,PEPTIDE1,1:R3-6:R3$$$V2.0",
    ] {
        let full = crate::helm_build::structure(helm, crate::monomers::global()).unwrap();
        let mut e = Editor::default();
        e.paste_text(Cmd::PasteHelm, helm).unwrap();
        assert!(!biopoly::chains(&e.doc).is_empty(), "{helm}");
        assert!(e.doc.atoms.len() < 25, "{helm}: residues, not atoms");
        assert_eq!(formula(&e.doc), formula(&full), "{helm}");
        assert_eq!(e.copy_as_text(Cmd::CopyHelm).unwrap(), helm);
        // Expand gives the same molecule.
        let mut x = e.doc.clone();
        for c in biopoly::chains(&x.clone()).into_iter().take(1) {
            biopoly::expand(&mut x, &c).unwrap();
        }
        assert_eq!(formula(&x), formula(&full), "{helm}");
    }
    // A strand pastes as residues too since R14-3 (one switch,
    // `helm_extra::STRANDS_AS_RESIDUES`); a CHEM polymer stays atoms.
    let mut e = Editor::default();
    e.paste_text(Cmd::PasteHelm, "RNA1{R(A)P.R(C)}$$$$").unwrap();
    assert_eq!(biopoly::chains(&e.doc).is_empty(), !crate::helm_extra::STRANDS_AS_RESIDUES);
    let mut e = Editor::default();
    e.paste_text(Cmd::PasteHelm, "CHEM1{[PEG2]}$$$$").unwrap();
    assert!(biopoly::chains(&e.doc).is_empty());
    assert!(!crate::labels::has_custom(&e.doc), "CHEM: atoms");
}

/// Library monomers as residues: the label of each, the monomer of each
/// label, and the structure behind a label that has no Bondpaper
/// nickname (D-Ala) through formula, Expand Label and the palette.
#[test]
fn library_monomers_are_residues() {
    let lib = crate::monomers::global();
    let label = |s: &str| residue_lib::label_of(lib.find(PolymerType::Peptide, s).unwrap(), lib);
    assert_eq!(label("A").as_deref(), Some("Ala"));
    assert_eq!(label("dA").as_deref(), Some("D-Ala"));
    assert_eq!(label("dC").as_deref(), Some("D-Cys"));
    assert_eq!(label("Aib").as_deref(), Some("Aib"));
    assert_eq!(label("Nle").as_deref(), Some("Nle"));
    // Caps of one point only are not residues.
    assert_eq!(label("ac"), None);
    assert_eq!(label("am"), None);
    assert_eq!(residue_lib::monomer_of("D-Ala").unwrap().symbol, "dA");
    assert_eq!(residue_lib::monomer_of("Ala").unwrap().symbol, "A");
    assert!(residue_lib::monomer_of("C").is_none(), "an element is never a residue");
    assert_eq!(residue_lib::peptide_label("dA").as_deref(), Some("D-Ala"));
    // `dA` is still the deoxyadenosine nucleotide as a label.
    assert_eq!(biopoly::residue_kind("dA"), Some(PolymerType::Rna));
    assert_eq!(biopoly::residue_kind("D-Ala"), Some(PolymerType::Peptide));
    // D-Ala has a structure: the formula of a lone residue and of a chain.
    let d = chain(&["D-Ala", "Gly"]);
    assert_eq!(formula(&d), formula(&chain(&["Ala", "Gly"])));
    // A D-Cys can be cross-linked (its thiol is found).
    assert!(biopoly::site("D-Cys", 3).is_some_and(|s| s.elem == "S"));
    // Every library peptide with R1 and R2 is drawable from the palette.
    for m in lib.monomers.iter().filter(|m| m.polymer == PolymerType::Peptide) {
        assert_eq!(biopoly::drawable(m), m.has_r(1) && m.has_r(2), "{}", m.symbol);
    }
    // The Monomer tool places the palette's peptide `dA` as D-Ala.
    let mut e = Editor::default();
    e.bio.monomer = "dA".into();
    e.bio.set = 0;
    assert_eq!(e.bio.label().as_deref(), Some("D-Ala"));
    e.tool = Tool::Monomer;
    let mut d = Doc::default();
    biopoly::gesture(&e, &mut d, V::new(100., 100.));
    assert!(d.atoms.iter().any(|a| a.e == "D-Ala"));
}

/// A monomer read from a library file (not the built-in set) becomes a
/// residue nickname: R1 and R2 as the two attachment points, the third
/// point's cap kept, stereo marks left out.
#[test]
fn a_loaded_monomer_becomes_a_two_point_nickname() {
    let mut lib = Library::built_in();
    lib.load_json(
        r#"[{"symbol": "Hcy", "name": "Homocysteine", "polymerType": "PEPTIDE", "monomerType": "Backbone", "naturalAnalog": "C",
              "smiles": "[*:1]N[C@@H](CCS[*:3])C(=O)[*:2]",
              "rgroups": [{"label": "R1", "capGroupName": "H"}, {"label": "R2", "capGroupName": "OH"}, {"label": "R3", "capGroupName": "H"}]},
             {"symbol": "Dab", "name": "Diaminobutyric acid", "polymerType": "PEPTIDE", "monomerType": "Backbone", "naturalAnalog": "X",
              "smiles": "NCC[C@H](N[H:1])C([OH:2])=O",
              "rgroups": [{"label": "R1", "capGroupName": "H"}, {"label": "R2", "capGroupName": "OH"}]},
             {"symbol": "Rev", "polymerType": "PEPTIDE", "monomerType": "Backbone",
              "smiles": "[*:2]C(=O)CN[*:1]",
              "rgroups": [{"label": "R1", "capGroupName": "H"}, {"label": "R2", "capGroupName": "OH"}]},
             {"symbol": "Mn", "polymerType": "PEPTIDE", "monomerType": "Backbone", "smiles": "[*:1]N[Mn]C(=O)[*:2]",
              "rgroups": [{"label": "R1", "capGroupName": "H"}, {"label": "R2", "capGroupName": "OH"}]}]"#,
        "test.json",
    );
    let m = |s: &str| lib.monomers.iter().find(|m| m.symbol == s).unwrap();
    assert_eq!(residue_lib::label_of(m("Hcy"), &lib).as_deref(), Some("Hcy"));
    assert_eq!(residue_lib::nickname_smiles(m("Hcy")).as_deref(), Some("*N[CH](CCS)C(=O)*"));
    assert_eq!(residue_lib::nickname_smiles(m("Dab")).as_deref(), Some("NCC[CH](N*)C(*)=O"));
    // R2 before R1 in the text: written again from R1's cap.
    assert_eq!(residue_lib::nickname_smiles(m("Rev")).as_deref(), Some("*NCC(*)=O"));
    // An element symbol is not a label.
    assert_eq!(residue_lib::label_of(m("Mn"), &lib), None);
    // The nickname is the residue: Hcy in a chain is Met minus CH2.
    let hcy = crate::nicknames::parse(&residue_lib::nickname_smiles(m("Hcy")).unwrap()).unwrap();
    assert_eq!(hcy.atoms.iter().filter(|a| a.e == "*").count(), 2);
}

/// Switch Amino Acid Stereo on Ala gives D-Ala, which expands with the
/// opposite CIP label; switching again gives Ala back; glycine and Aib
/// have no stereo form and say so.
#[test]
fn switch_stereo_turns_ala_into_d_ala() {
    let cip_after_expand = |d: &Doc| {
        let mut x = d.clone();
        let c = biopoly::chains(&x)[0].clone();
        biopoly::expand(&mut x, &c).unwrap();
        cips(&x)
    };
    let d = chain(&["Ala", "Gly"]);
    assert_eq!(cip_after_expand(&d), ['S']);
    let mut e = editor(d.clone());
    let ala = biopoly::chains(&e.doc)[0].residues[0];
    e.selection.atoms = vec![ala];
    assert!(e.enabled(Cmd::BioSwitchStereo));
    e.exec(Cmd::BioSwitchStereo, &Default::default());
    assert!(e.error.is_none(), "{:?}", e.error);
    assert_eq!(labels(&e.doc), ["D-Ala", "Gly"]);
    assert_eq!(cip_after_expand(&e.doc), ['R']);
    assert_eq!(formula(&e.doc), formula(&d));
    assert_eq!(biopoly::helm_of(&e.doc).unwrap(), "PEPTIDE1{[dA].G}$$$$V2.0");
    assert_eq!(e.menu_text(Cmd::Undo), "Undo Switch Amino Acid Stereo");
    e.exec(Cmd::BioSwitchStereo, &Default::default());
    assert_eq!(labels(&e.doc), ["Ala", "Gly"]);
    // Nothing selected: the whole sequence; glycine is left as it is.
    let mut e = editor(chain(&["Cys", "Gly", "Nle"]));
    e.exec(Cmd::BioSwitchStereo, &Default::default());
    assert_eq!(labels(&e.doc), ["D-Cys", "Gly", "Nle"], "no D-Nle in the built-in library");
    // Only achiral residues selected: an error that says why.
    let mut e = editor(chain(&["Gly", "Aib"]));
    e.exec(Cmd::BioSwitchStereo, &Default::default());
    assert!(e.error.as_deref().is_some_and(|m| m.contains("no stereocentre")), "{:?}", e.error);
    // A cross-linked Cys stays linked as D-Cys.
    let mut d = chain(&["Cys", "Ala", "Ala", "Cys"]);
    let c = biopoly::chains(&d)[0].clone();
    biopoly::cross_link(&mut d, c.residues[0], c.residues[3]).unwrap();
    let mut e = editor(d.clone());
    e.selection.atoms = vec![c.residues[0]];
    e.exec(Cmd::BioSwitchStereo, &Default::default());
    assert!(e.error.is_none(), "{:?}", e.error);
    assert_eq!(labels(&e.doc)[0], "D-Cys");
    assert_eq!(formula(&e.doc), formula(&d));
    assert_eq!(biopoly::helm_of(&e.doc).unwrap(), "PEPTIDE1{[dC].A.A.C}$PEPTIDE1,PEPTIDE1,1:R3-4:R3$$$V2.0");
}

/// Toggle Standard Amino Acid Style: one-letter codes on the canvas and
/// in the file (the code as the monomer node's text, as ChemDraw 23 writes
/// it: R16-1; `SequenceType="Peptide1"` in the text-label form),
/// back to three letters; both survive CDXML, CDX and `.bond`.
#[test]
fn one_letter_style_round_trips() {
    let d = chain(&["Ala", "D-Cys", "Aib", "Gly"]);
    let mut e = editor(d.clone());
    assert!(e.enabled(Cmd::BioToggleStyle));
    assert_eq!(e.checked(Cmd::BioToggleStyle), Some(false));
    e.exec(Cmd::BioToggleStyle, &Default::default());
    assert_eq!(e.checked(Cmd::BioToggleStyle), Some(true));
    let c = biopoly::chains(&e.doc)[0].clone();
    let shown: Vec<Option<String>> = c.residues.iter().map(|&i| residue_lib::shown(&e.doc, i)).collect();
    assert_eq!(shown, [Some("A".into()), Some("c".into()), None, Some("G".into())]);
    // The labels stay what they are: only the text changes.
    assert_eq!(labels(&e.doc), ["Ala", "D-Cys", "Aib", "Gly"]);
    assert_eq!(formula(&e.doc), formula(&d));
    // The canvas draws the code.
    let marks = crate::labels::label_marks_nb(&e.doc, c.residues[0], false, &[]);
    assert!(marks.iter().any(|m| matches!(m, crate::render::Mark::Text(_, t, _, _) if t == "A")));
    let xml = e.doc.cdxml();
    assert!(xml.contains(r#"NodeType="Monomer""#), "{xml}");
    assert!(xml.contains(">A</s>") && xml.contains(">c</s>") && xml.contains(">Aib</s>"));
    assert!(crate::monomer_write::text_label_form(|| e.doc.cdxml()).contains(r#"SequenceType="Peptide1""#));
    for (how, r) in reopened(&e.doc) {
        assert!(r.display.bio.one_letter, "{how}");
        assert_eq!(labels(&r), ["Ala", "D-Cys", "Aib", "Gly"], "{how}");
        assert_eq!(formula(&r), formula(&d), "{how}");
    }
    e.exec(Cmd::BioToggleStyle, &Default::default());
    assert!(!e.doc.display.bio.one_letter);
    let xml = e.doc.cdxml();
    assert!(xml.contains(r#"NodeType="Monomer""#) && xml.contains(">Ala</s>"));
    assert!(crate::monomer_write::text_label_form(|| e.doc.cdxml()).contains(r#"SequenceType="Peptide3""#));
    for (how, r) in reopened(&e.doc) {
        assert!(!r.display.bio.one_letter, "{how}");
        assert_eq!(labels(&r), ["Ala", "D-Cys", "Aib", "Gly"], "{how}");
    }
}

/// Replace Current Monomer: a command and a Monomers-window button that
/// give the selected residues (or the one at the insertion point) the
/// palette's monomer; another kind of monomer is refused.
#[test]
fn replace_current_monomer_command() {
    let d = chain(&["Ala", "Gly", "Ser"]);
    let mut e = editor(d);
    e.bio.set = 0;
    e.bio.monomer = "Nle".into();
    assert!(!e.enabled(Cmd::BioReplaceMonomer), "nothing selected");
    let c = biopoly::chains(&e.doc)[0].clone();
    e.selection.atoms = vec![c.residues[1]];
    assert!(e.enabled(Cmd::BioReplaceMonomer));
    e.exec(Cmd::BioReplaceMonomer, &Default::default());
    assert!(e.error.is_none(), "{:?}", e.error);
    assert_eq!(labels(&e.doc), ["Ala", "Nle", "Ser"]);
    assert_eq!(e.menu_text(Cmd::Undo), "Undo Replace Monomer");
    assert_eq!(biopoly::helm_of(&e.doc).unwrap(), "PEPTIDE1{A.[Nle].S}$$$$V2.0");
    // The insertion point when nothing is selected.
    e.selection = Default::default();
    e.bio.cursor.set(Some(c.residues[2]));
    e.bio.monomer = "dA".into();
    e.exec(Cmd::BioReplaceMonomer, &Default::default());
    assert_eq!(labels(&e.doc), ["Ala", "Nle", "D-Ala"]);
    // A peptide monomer on a DNA strand is refused.
    let dna: Vec<String> = "AC".chars().map(|c| biopoly::code_label(c, crate::sequence::Kind::Dna).unwrap()).collect();
    let mut e = editor(biopoly::build(&dna, V::ZERO, &BioDisplay::default()).unwrap());
    e.bio.monomer = "Aib".into();
    e.selection.atoms = vec![biopoly::chains(&e.doc)[0].residues[0]];
    e.exec(Cmd::BioReplaceMonomer, &Default::default());
    assert!(e.error.is_some());
    // R13-0: the second nucleotide carries its 5'-phosphate.
    assert_eq!(labels(&e.doc), ["dA", "DNAC"]);
    // The commands are in Structure ▸ Biopolymer.
    let items = crate::menus::flat_cmds(&crate::menus::menu_layout(&editor(Doc::default()), crate::commands::Menu::Structure));
    for cmd in [Cmd::BioSwitchStereo, Cmd::BioToggleStyle, Cmd::BioReplaceMonomer] {
        assert!(items.contains(&cmd), "{cmd:?}");
    }
}

/// Review-12 nit: a lone residue with its termini hidden analysed as a
/// radical (one attachment point stayed open). It is the free amino acid.
#[test]
fn a_lone_residue_without_termini_is_the_free_amino_acid() {
    let hidden = BioDisplay { termini: false, ..Default::default() };
    for (label, want) in [("Ala", "C3H7NO2"), ("D-Ala", "C3H7NO2"), ("Cys", "C3H7NO2S"), ("Aib", "C4H9NO2")] {
        let d = biopoly::build(&[label.to_string()], V::ZERO, &hidden).unwrap();
        assert_eq!(d.atoms.len(), 1);
        let a = d.analyze();
        assert_eq!(a.formula(), want, "{label}");
        let x = crate::labels::expanded(&d);
        assert!(x.atoms.iter().all(|a| a.radical.absent()), "{label}");
        // With the termini shown it is the same molecule.
        let shown = biopoly::build(&[label.to_string()], V::ZERO, &BioDisplay::default()).unwrap();
        assert_eq!(formula(&shown), want, "{label}");
    }
}

/// The installed ChemDraw monomer libraries (read at run time, skipped
/// when ChemDraw is not installed): how many peptide monomers become
/// residue labels, and that each such nickname builds the monomer's own
/// formula. Prints the counts (`--nocapture`).
#[test]
fn installed_peptide_monomers_as_residues() {
    let dirs = crate::monomers::chemdraw_dirs();
    if dirs.is_empty() {
        return;
    }
    let mut lib = Library::built_in();
    for d in &dirs {
        lib.load_dir(d);
    }
    let (mut peptides, mut two_point, mut labeled, mut usable) = (0, 0, 0, 0);
    let mut why: std::collections::BTreeMap<&str, Vec<String>> = Default::default();
    for m in lib.monomers.iter().filter(|m| m.polymer == PolymerType::Peptide && m.origin != "built-in") {
        peptides += 1;
        if !(m.has_r(1) && m.has_r(2)) {
            continue;
        }
        two_point += 1;
        let Some(_) = residue_lib::label_of(m, &lib) else {
            why.entry("label").or_default().push(m.symbol.clone());
            continue;
        };
        labeled += 1;
        let Some(s) = residue_lib::nickname_smiles(m) else {
            why.entry("R2 before R1").or_default().push(m.symbol.clone());
            continue;
        };
        // The nickname with both points capped as in the monomer is the
        // monomer's own molecule.
        let nick = crate::nicknames::parse(&s).unwrap_or_else(|e| panic!("{}: {} -> {s}: {e}", m.symbol, m.smiles));
        let Ok(b) = m.build() else {
            why.entry("monomer does not build").or_default().push(m.symbol.clone());
            continue;
        };
        let heavy = |d: &Doc| d.atoms.iter().filter(|a| a.e != "*" && a.e != "H").count();
        assert_eq!(heavy(&nick) + b.attach.iter().filter(|x| matches!(x.0, 1 | 2) && b.doc.atoms[x.1].e != "H").count(), heavy(&b.doc), "{}", m.symbol);
        usable += 1;
    }
    println!("installed peptide monomers: {peptides}, with R1 and R2: {two_point}, labeled: {labeled}, usable as residues: {usable}");
    for (k, v) in &why {
        println!("  not usable ({k}): {} {}", v.len(), v.iter().take(12).cloned().collect::<Vec<_>>().join(" "));
    }
    assert!(usable * 10 >= two_point * 9, "{usable} of {two_point}");
}

/// Found by the R13-3 fuzzing: a ring of residues read its direction from
/// atom order, so a ring with an inserted residue was read backwards (the
/// reverse peptide, a different molecule) and changed direction after a
/// save. It runs the way its backbone bonds point.
#[test]
fn a_ring_with_an_inserted_residue_keeps_its_direction() {
    let mut d = chain(&["Trp", "Lys", "Ser", "Lys", "Trp", "D-Ala"]);
    let c = biopoly::chains(&d)[0].clone();
    biopoly::insert(&mut d, &c, 1, "Ala").unwrap();
    let c = biopoly::chains(&d)[0].clone();
    biopoly::cyclize(&mut d, &c).unwrap();
    let want = "PEPTIDE1{W.A.K.S.K.W.[dA]}$PEPTIDE1,PEPTIDE1,1:R1-7:R2$$$V2.0";
    assert_eq!(biopoly::helm_of(&d).unwrap(), want);
    for (how, r) in reopened(&d) {
        assert_eq!(biopoly::helm_of(&r).unwrap(), want, "{how}");
    }
    // Expanded, it is that peptide too.
    let mut x = d.clone();
    biopoly::expand(&mut x, &biopoly::chains(&d)[0]).unwrap();
    assert_eq!(biopoly::helm_of(&x).unwrap(), want);
}

/// Gated (ChemDraw's installed Samples): the two peptide Samples as read
/// toggle to the one-letter style and back, switch a residue to its D
/// form and replace one, and every such document saves and reopens with
/// the residues, the style and the same formula. An unchanged sample gets
/// no `SequenceType` of Bondpaper's own.
#[test]
fn chemdraw_peptide_samples_take_the_new_commands() {
    let base = std::env::var_os("ProgramData").map(std::path::PathBuf::from).unwrap_or_else(|| "C:/ProgramData".into());
    let dir = base.join("RevvitySignalsSoftware/ChemDrawApplications/ChemDraw/Samples");
    for name in ["Vasopressin Peptides.cdxml", "Pituitary Hormones.cdxml"] {
        let Ok(text) = std::fs::read_to_string(dir.join(name)) else { continue };
        let d = Doc::parse(&text, "cdxml").unwrap();
        let cs = biopoly::chains(&d);
        assert!(!cs.is_empty(), "{name}");
        let f = formula(&d);
        let seqs = |r: &Doc| biopoly::chains(r).iter().map(|c| c.residues.iter().map(|&i| r.atoms[i].e.clone()).collect::<Vec<_>>()).collect::<Vec<_>>();
        // Unchanged: ChemDraw's own SequenceType values only.
        let orig = text.matches("SequenceType=").count();
        assert_eq!(d.cdxml().matches("SequenceType=").count(), orig, "{name}");
        // One-letter style, then back.
        let mut e = editor(d.clone());
        e.exec(Cmd::BioToggleStyle, &Default::default());
        let x = e.doc.cdxml();
        assert!(x.contains(r#"SequenceType="Peptide1""#), "{name}");
        let r = Doc::parse(&x, "cdxml").unwrap();
        assert!(r.display.bio.one_letter, "{name}");
        assert_eq!(seqs(&r), seqs(&d), "{name}");
        assert_eq!(formula(&r), f, "{name}");
        e.exec(Cmd::BioToggleStyle, &Default::default());
        let r = Doc::parse(&e.doc.cdxml(), "cdxml").unwrap();
        assert!(!r.display.bio.one_letter, "{name}");
        assert_eq!(seqs(&r), seqs(&d), "{name}");
        // Switch the first residue of the first chain, replace another.
        let mut e = editor(d.clone());
        let first = cs[0].residues[0];
        let first_label = d.atoms[first].e.clone();
        e.selection.atoms = vec![first];
        e.exec(Cmd::BioSwitchStereo, &Default::default());
        assert!(e.error.is_none(), "{name}: {:?}", e.error);
        e.bio.set = 0;
        e.bio.monomer = "Nle".into();
        e.selection.atoms = vec![cs[0].residues[2]];
        e.exec(Cmd::BioReplaceMonomer, &Default::default());
        assert!(e.error.is_none(), "{name}: {:?}", e.error);
        let r = Doc::parse(&e.doc.cdxml(), "cdxml").unwrap();
        let got = seqs(&r);
        assert_eq!(got.len(), seqs(&d).len(), "{name}");
        let one = got.iter().find(|s| s[0].starts_with("D-")).unwrap_or_else(|| panic!("{name}: {got:?}"));
        assert_eq!(one[0], format!("D-{first_label}"), "{name}");
        assert_eq!(one[2], "Nle", "{name}");
    }
}

/// Files for checking in ChemDraw: the acceptance HELM pasted as residues,
/// the same chain in the one-letter style, and Ala-Gly-Ala with its first
/// residue switched to D-Ala by Switch Amino Acid Stereo; CDXML, CDX and
/// .bond into `BONDPAPER_CHECK_DIR` (or the temp folder).
/// Run with `cargo test --release write_r13_3_check_files -- --ignored`.
#[test]
#[ignore]
fn write_r13_3_check_files() {
    let dir = std::env::var("BONDPAPER_CHECK_DIR").map(std::path::PathBuf::from).unwrap_or_else(|_| std::env::temp_dir());
    std::fs::create_dir_all(&dir).unwrap();
    let mut e = Editor::default();
    e.paste_text(Cmd::PasteHelm, AC).unwrap();
    let pasted = e.doc.clone();
    e.exec(Cmd::BioToggleStyle, &Default::default());
    let one = e.doc.clone();
    let mut e = editor(chain(&["Ala", "Gly", "Ala"]));
    e.selection.atoms = vec![biopoly::chains(&e.doc)[0].residues[0]];
    e.exec(Cmd::BioSwitchStereo, &Default::default());
    assert!(e.error.is_none(), "{:?}", e.error);
    let switched = e.doc.clone();
    for (name, d) in [("helm_ac_residues", pasted), ("helm_ac_one_letter", one), ("d_ala_gly_ala", switched)] {
        std::fs::write(dir.join(format!("{name}.cdxml")), d.cdxml()).unwrap();
        std::fs::write(dir.join(format!("{name}.cdx")), d.to_cdx().unwrap()).unwrap();
        std::fs::write(dir.join(format!("{name}.bond")), serde_json::to_vec_pretty(&d).unwrap()).unwrap();
    }
}
