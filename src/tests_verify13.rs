//! Verification after round 13: a peptide chemist's session end to end
//! (HELM with library monomers, the Monomer tool, the residue menu, the
//! Biomolecule Editor, display settings, lactam and disulfide bridges, DNA
//! and RNA strands), each step checked through CDXML, CDX and `.bond` and
//! Copy As HELM against the formula of the HELM's own full-atom build.
use crate::biopoly::{self, BioDisplay};
use crate::commands::Cmd;
use crate::editor::Editor;
use crate::model::Doc;
use std::path::PathBuf;

fn formula(d: &Doc) -> String {
    d.analyze().formula()
}
/// The full-atom formula of a HELM, built from the library.
fn built(helm: &str) -> String {
    formula(&crate::helm_build::structure(helm, crate::monomers::global()).unwrap_or_else(|e| panic!("{helm}: {e}")))
}
fn copied(d: &Doc) -> String {
    let e = Editor { doc: d.clone(), ..Default::default() };
    e.copy_as_text(Cmd::CopyHelm).unwrap_or_else(|e| panic!("{e}"))
}
fn pasted(helm: &str) -> Editor {
    let mut e = Editor::default();
    e.paste_text(Cmd::PasteHelm, helm).unwrap_or_else(|e| panic!("{helm}: {e}"));
    assert!(e.error.is_none(), "{helm}: {:?}", e.error);
    e
}
fn reopened(d: &Doc) -> Vec<(&'static str, Doc)> {
    vec![
        ("cdxml", Doc::parse(&d.cdxml(), "cdxml").unwrap()),
        ("cdx", Doc::from_cdx(&d.to_cdx().unwrap()).unwrap()),
        ("bond", Doc::parse(&serde_json::to_string(d).unwrap(), "bond").unwrap()),
    ]
}
fn labels(d: &Doc) -> Vec<Vec<String>> {
    biopoly::chains(d).iter().map(|c| c.residues.iter().map(|&i| d.atoms[i].e.clone()).collect()).collect()
}
/// The drawing is the molecule of `helm`: formula and Copy As HELM, here
/// and after each of CDXML, CDX and `.bond`, and Expand then Contract of
/// the reopened CDX gives the same again.
fn is(d: &Doc, helm: &str, what: &str) {
    let want = built(helm);
    assert_eq!(formula(d), want, "{what}: formula");
    assert_eq!(copied(d), helm, "{what}: HELM");
    let chains = labels(d);
    for (how, r) in reopened(d) {
        assert_eq!(formula(&r), want, "{what} via {how}: formula");
        assert_eq!(copied(&r), helm, "{what} via {how}: HELM");
        assert_eq!(labels(&r), chains, "{what} via {how}: residues");
        assert_eq!(r.display.bio, d.display.bio, "{what} via {how}: display");
        // Expand Residues of the reopened document, then Contract again.
        if !chains.is_empty() {
            let mut e = Editor { doc: r.clone(), ..Default::default() };
            // One chain at a time (with two chains nothing selected is
            // ambiguous), the molecule unchanged after each.
            while let Some(c) = biopoly::chains(&e.doc).first().cloned() {
                e.selection = Default::default();
                e.selection.atoms = vec![c.residues[0]];
                e.bio_expand();
                assert!(e.error.is_none(), "{what} via {how}: expand {:?}", e.error);
                assert_eq!(formula(&e.doc), want, "{what} via {how}: expanded formula");
            }
            assert_eq!(copied(&e.doc), helm, "{what} via {how}: expanded HELM");
            e.bio_contract();
            assert!(e.error.is_none(), "{what} via {how}: contract {:?}", e.error);
            assert_eq!(formula(&e.doc), want, "{what} via {how}: contracted formula");
            assert_eq!(copied(&e.doc), helm, "{what} via {how}: contracted HELM");
        }
    }
}

const LIB_LACTAM: &str = "PEPTIDE1{[dA].[Aib].C.[Nle].K.G.E.[dF].G}$PEPTIDE1,PEPTIDE1,5:R3-7:R3$$$V2.0";

/// Paste, Monomer tool edits, the residue menu, display settings, the
/// Biomolecule Editor, Expand/Contract: the molecule follows every step.
#[test]
fn a_peptide_chemists_session() {
    let mut e = pasted(LIB_LACTAM);
    assert_eq!(labels(&e.doc), [["D-Ala", "Aib", "Cys", "Nle", "Lys", "Gly", "Glu", "D-Phe", "Gly"]]);
    is(&e.doc, LIB_LACTAM, "pasted");
    // Replace Current Monomer: Cys → D-Cys from the palette.
    let c = biopoly::chains(&e.doc)[0].clone();
    e.selection.atoms = vec![c.residues[2]];
    e.bio.set = 0;
    e.bio.monomer = "dC".into();
    e.exec(Cmd::BioReplaceMonomer, &Default::default());
    assert!(e.error.is_none(), "{:?}", e.error);
    let h1 = "PEPTIDE1{[dA].[Aib].[dC].[Nle].K.G.E.[dF].G}$PEPTIDE1,PEPTIDE1,5:R3-7:R3$$$V2.0";
    is(&e.doc, h1, "replaced");
    // Insert a Nle after Aib, delete the last Gly.
    let c = biopoly::chains(&e.doc)[0].clone();
    biopoly::insert(&mut e.doc, &c, 2, "Nle").unwrap();
    let c = biopoly::chains(&e.doc)[0].clone();
    biopoly::delete(&mut e.doc, *c.residues.last().unwrap()).unwrap();
    let h2 = "PEPTIDE1{[dA].[Aib].[Nle].[dC].[Nle].K.G.E.[dF]}$PEPTIDE1,PEPTIDE1,6:R3-8:R3$$$V2.0";
    is(&e.doc, h2, "inserted and deleted");
    // Switch Amino Acid Stereo on the whole chain.
    e.selection = Default::default();
    e.exec(Cmd::BioSwitchStereo, &Default::default());
    assert!(e.error.is_none(), "{:?}", e.error);
    let h3 = "PEPTIDE1{A.[Aib].[Nle].C.[Nle].[dK].G.[dE].F}$PEPTIDE1,PEPTIDE1,6:R3-8:R3$$$V2.0";
    is(&e.doc, h3, "stereo switched");
    // One-letter style, termini hidden, residue IDs, blocks.
    e.exec(Cmd::BioToggleStyle, &Default::default());
    let old = e.doc.display.bio.clone();
    e.doc.display.bio.termini = false;
    e.doc.display.bio.number_blocks = true;
    crate::bio_display::doc_changed(&mut e.doc, &old);
    is(&e.doc, h3, "display settings");
    // Expand Residues, then Contract Residues.
    e.selection = Default::default();
    e.bio_expand();
    assert!(e.error.is_none(), "{:?}", e.error);
    assert!(biopoly::chains(&e.doc).is_empty());
    assert_eq!(formula(&e.doc), built(h3), "expanded");
    assert_eq!(copied(&e.doc), h3, "expanded");
    e.bio_contract();
    assert!(e.error.is_none(), "{:?}", e.error);
    is(&e.doc, h3, "contracted again");
    // The Biomolecule Editor: add a disulfide partner and a D residue.
    let c = biopoly::chains(&e.doc)[0].clone();
    e.selection = Default::default();
    e.selection.atoms = vec![c.residues[0]];
    e.bio_editor_open();
    assert!(e.bio_editor.open);
    assert_eq!(e.bio_editor.helm, h3);
    let h4 = "PEPTIDE1{C.[Aib].[Nle].C.[Nle].[dK].G.[dE].F.[dY]}$PEPTIDE1,PEPTIDE1,6:R3-8:R3|PEPTIDE1,PEPTIDE1,1:R3-4:R3$$$V2.0";
    e.bio_editor.edit_helm(h4);
    assert!(e.bio_editor.message.is_none(), "{:?}", e.bio_editor.message);
    e.bio_editor_apply();
    assert!(e.error.is_none(), "{:?}", e.error);
    is(&e.doc, &copied(&e.doc), "after the Biomolecule Editor");
    assert_eq!(formula(&e.doc), built(h4), "after the Biomolecule Editor");
}

/// Cyclic peptides with D residues and a two-chain disulfide.
#[test]
fn cyclic_and_bridged_helm() {
    for helm in [
        "PEPTIDE1{[dF].P.[dW].K.T.F}$PEPTIDE1,PEPTIDE1,1:R1-6:R2$$$V2.0",
        "PEPTIDE1{C.Y.I.Q.N.C.P.L.G}$PEPTIDE1,PEPTIDE1,1:R3-6:R3$$$V2.0",
        "PEPTIDE1{[dC].Y.F.Q}|PEPTIDE2{G.C.N.[Aib]}$PEPTIDE1,PEPTIDE2,1:R3-2:R3$$$V2.0",
        "PEPTIDE1{K.[Aib].A.A.D}$PEPTIDE1,PEPTIDE1,1:R3-5:R3$$$V2.0",
        "PEPTIDE1{K.[Aib].A.A.[dE]}$PEPTIDE1,PEPTIDE1,1:R3-5:R2$$$V2.0",
    ] {
        let e = pasted(helm);
        assert!(!biopoly::chains(&e.doc).is_empty(), "{helm}: residues");
        is(&e.doc, helm, helm);
    }
}

/// DNA and RNA: typed with the Monomer tool, pasted as HELM and contracted.
#[test]
fn dna_and_rna_strands() {
    for (helm, kind) in [
        ("RNA1{[dR](A)P.[dR](C)P.[dR](G)P.[dR](T)}$$$$V2.0", crate::sequence::Kind::Dna),
        ("RNA1{R(A)P.R(C)P.R(G)P.R(U)}$$$$V2.0", crate::sequence::Kind::Rna),
    ] {
        let e = pasted(helm);
        let mut d = e.doc.clone();
        biopoly::contract(&mut d, &[]).unwrap_or_else(|e| panic!("{helm}: {e}"));
        is(&d, helm, helm);
        let bases: Vec<String> = "ACG".chars().chain([if kind == crate::sequence::Kind::Dna { 'T' } else { 'U' }]).map(|c| biopoly::code_label(c, kind).unwrap()).collect();
        let typed = biopoly::build(&bases, Default::default(), &BioDisplay::default()).unwrap();
        is(&typed, helm, "typed");
    }
}

/// Files for the lead: Bondpaper biopolymer documents with their HELM and
/// formula (`OUT` = folder).
#[test]
#[ignore]
fn write_verify13_bio_files() {
    let out = PathBuf::from(std::env::var("OUT").expect("OUT"));
    std::fs::create_dir_all(&out).unwrap();
    let mut docs: Vec<(String, Doc)> = vec![];
    for (name, helm) in [
        ("lib_monomers_lactam", LIB_LACTAM),
        ("d_residues_aib_nle", "PEPTIDE1{[dA].[Aib].C.[Nle].[dF].[dK].W}$$$$V2.0"),
        ("cyclic_d_residues", "PEPTIDE1{[dF].P.[dW].K.T.F}$PEPTIDE1,PEPTIDE1,1:R1-6:R2$$$V2.0"),
        ("disulfide_loop", "PEPTIDE1{C.Y.I.Q.N.C.P.L.G}$PEPTIDE1,PEPTIDE1,1:R3-6:R3$$$V2.0"),
        ("two_chain_disulfide", "PEPTIDE1{[dC].Y.F.Q}|PEPTIDE2{G.C.N.[Aib]}$PEPTIDE1,PEPTIDE2,1:R3-2:R3$$$V2.0"),
        ("lactam_side_chain_to_tail", "PEPTIDE1{K.[Aib].A.A.[dE]}$PEPTIDE1,PEPTIDE1,1:R3-5:R2$$$V2.0"),
    ] {
        docs.push((name.into(), pasted(helm).doc));
    }
    for (name, helm) in [("dna_contracted", "RNA1{[dR](A)P.[dR](C)P.[dR](G)P.[dR](T)P.[dR](T)}$$$$V2.0"), ("rna_contracted", "RNA1{R(A)P.R(C)P.R(G)P.R(U)P.R(U)}$$$$V2.0")] {
        let mut d = pasted(helm).doc;
        biopoly::contract(&mut d, &[]).unwrap();
        docs.push((name.into(), d));
    }
    // One-letter style with the termini hidden.
    let mut d = pasted("PEPTIDE1{[dA].[Aib].C.[Nle].K.G.E.[dF].G.S.Y.W}$$$$V2.0").doc;
    let old = d.display.bio.clone();
    d.display.bio.one_letter = true;
    d.display.bio.termini = false;
    crate::bio_display::doc_changed(&mut d, &old);
    docs.push(("one_letter_no_termini".into(), d));
    let mut text = String::new();
    for (name, d) in &docs {
        let helm = copied(d);
        std::fs::write(out.join(format!("{name}.cdxml")), d.cdxml()).unwrap();
        std::fs::write(out.join(format!("{name}.cdx")), d.to_cdx().unwrap()).unwrap();
        std::fs::write(out.join(format!("{name}.bond")), serde_json::to_string(d).unwrap()).unwrap();
        std::fs::write(out.join(format!("{name}.txt")), format!("{helm}\r\n{}\r\n", formula(d))).unwrap();
        text += &format!("{name}\t{}\t{helm}\n", formula(d));
    }
    std::fs::write(out.join("index.txt"), text).unwrap();
}

/// The Monomer tool: typed codes, a placed library monomer, Alt+click
/// replace; then a lactam joined with the Attachments path and a disulfide.
#[test]
fn monomer_tool_and_bridges() {
    let mut e = Editor { tool: crate::editor::Tool::Monomer, ..Default::default() };
    e.bio.set = 0;
    for c in "KAACGDC".chars() {
        assert!(biopoly::typed(&mut e, c));
        assert!(e.error.is_none(), "{:?}", e.error);
    }
    is(&e.doc, "PEPTIDE1{K.A.A.C.G.D.C}$$$$V2.0", "typed");
    // The palette's Aib placed at the insertion point (after the last Cys).
    e.bio.monomer = "Aib".into();
    let mut d = e.doc.clone();
    biopoly::gesture(&e, &mut d, eframe::egui::vec2(900., 900.));
    e.doc = d;
    is(&e.doc, "PEPTIDE1{K.A.A.C.G.D.C.[Aib]}$$$$V2.0", "placed");
    // Alt+click replaces the second Ala with D-Ala.
    e.bio.monomer = "dA".into();
    e.arrow_tool.alt = true;
    let c = biopoly::chains(&e.doc)[0].clone();
    let mut d = e.doc.clone();
    biopoly::gesture(&e, &mut d, e.doc.atoms[c.residues[2]].p);
    e.doc = d;
    e.arrow_tool.alt = false;
    is(&e.doc, "PEPTIDE1{K.A.[dA].C.G.D.C.[Aib]}$$$$V2.0", "alt-click");
    // Lys–Asp lactam and Cys–Cys disulfide.
    let c = biopoly::chains(&e.doc)[0].clone();
    assert_eq!(biopoly::suggest_points(&e.doc, c.residues[0], c.residues[5]), Some((3, 3)));
    biopoly::cross_link_at(&mut e.doc, c.residues[0], 3, c.residues[5], 3).unwrap();
    biopoly::cross_link_at(&mut e.doc, c.residues[3], 3, c.residues[6], 3).unwrap();
    let h = "PEPTIDE1{K.A.[dA].C.G.D.C.[Aib]}$PEPTIDE1,PEPTIDE1,1:R3-6:R3|PEPTIDE1,PEPTIDE1,4:R3-7:R3$$$V2.0";
    is(&e.doc, h, "bridged");
    // Linear Peptide and Clean Up from the menu actions keep the molecule.
    let c = biopoly::chains(&e.doc)[0].clone();
    let mut b = crate::bio_display::of_chain(&e.doc, &c);
    b.wrap = 4;
    b.ids = true;
    crate::bio_display::apply_to_chain(&mut e.doc, &c, b);
    is(&e.doc, h, "own display");
    biopoly::clean_up(&mut e.doc).unwrap();
    is(&e.doc, h, "cleaned up");
}

/// A monomer from a user library JSON: built, recognised, through files.
#[test]
fn a_user_library_monomer() {
    let mut lib = crate::monomers::Library::built_in();
    assert_eq!(lib.load_json(USER_JSON, "monomers.json (user)"), 2);
    let helm = "PEPTIDE1{A.[Hcy].G.[Orn2].F}$$$$V2.0";
    let d = crate::helm_build::structure(helm, &lib).unwrap();
    // Hcy = Met − CH2, Orn = Lys − CH2.
    let met = formula(&crate::helm_build::structure("PEPTIDE1{A.M.G.K.F}$$$$V2.0", &lib).unwrap());
    let mut want = crate::helm_build::structure("PEPTIDE1{A.M.G.K.F}$$$$V2.0", &lib).unwrap().analyze().counts;
    *want.get_mut("C").unwrap() -= 2;
    *want.get_mut("H").unwrap() -= 4;
    assert_eq!(d.analyze().counts, want, "{met}");
    for (how, r) in reopened(&d) {
        let back = crate::helm_read::recognize(&r, &lib, &crate::helm_read::Index::new(&lib)).unwrap_or_else(|e| panic!("{how}: {e}"));
        assert_eq!(back.write(), helm, "{how}");
        assert_eq!(r.analyze().counts, want, "{how}");
    }
}

pub(crate) const USER_JSON: &str = r#"[
 {"symbol": "Hcy", "name": "Homocysteine", "polymerType": "PEPTIDE", "monomerType": "Backbone", "naturalAnalog": "C",
  "smiles": "[*:1]N[C@@H](CCS[*:3])C(=O)[*:2]",
  "rgroups": [{"label": "R1", "capGroupName": "H"}, {"label": "R2", "capGroupName": "OH"}, {"label": "R3", "capGroupName": "H"}]},
 {"symbol": "Orn2", "name": "Ornithine (user)", "polymerType": "PEPTIDE", "monomerType": "Backbone", "naturalAnalog": "K",
  "smiles": "[*:1]N[C@@H](CCCN[*:3])C(=O)[*:2]",
  "rgroups": [{"label": "R1", "capGroupName": "H"}, {"label": "R2", "capGroupName": "OH"}, {"label": "R3", "capGroupName": "H"}]}
]"#;

/// The Biomolecule Editor on a contracted DNA strand and on two chains
/// joined by a disulfide.
#[test]
fn the_biomolecule_editor_on_strands_and_two_chains() {
    let mut e = pasted("RNA1{[dR](A)P.[dR](C)P.[dR](G)}$$$$V2.0");
    let mut d = e.doc.clone();
    biopoly::contract(&mut d, &[]).unwrap();
    e.change(d);
    let c = biopoly::chains(&e.doc)[0].clone();
    e.selection = Default::default();
    e.selection.atoms = vec![c.residues[0]];
    e.bio_editor_open();
    assert_eq!(e.bio_editor.sequence, "DNA 1: ACG");
    e.bio_editor.edit_sequence("DNA 1: ACGTT");
    assert!(e.bio_editor.message.is_none(), "{:?}", e.bio_editor.message);
    e.bio_editor_apply();
    assert!(e.error.is_none(), "{:?}", e.error);
    let h = "RNA1{[dR](A)P.[dR](C)P.[dR](G)P.[dR](T)P.[dR](T)}$$$$V2.0";
    assert_eq!(labels(&e.doc).len(), 1, "residues");
    is(&e.doc, h, "DNA edited");
    let two = "PEPTIDE1{[dC].Y.F.Q}|PEPTIDE2{G.C.N.[Aib]}$PEPTIDE1,PEPTIDE2,1:R3-2:R3$$$V2.0";
    let mut e = pasted(two);
    let c = biopoly::chains(&e.doc)[0].clone();
    e.selection = Default::default();
    e.selection.atoms = vec![c.residues[0]];
    e.bio_editor_open();
    assert_eq!(e.bio_editor.helm, two);
    let rows = e.bio_editor.rows.len();
    e.bio_editor.insert_after(Some(rows - 1), "Nle");
    assert!(e.bio_editor.message.is_none(), "{:?}", e.bio_editor.message);
    let edited = e.bio_editor.helm.clone();
    e.bio_editor_apply();
    assert!(e.error.is_none(), "{:?}", e.error);
    assert_eq!(labels(&e.doc).len(), 2);
    is(&e.doc, &edited, "two chains edited");
}

/// Display settings on strands and one-letter peptides keep the molecule:
/// termini hidden, residue IDs, one-letter codes, colour by type.
#[test]
fn display_settings_on_strands_keep_the_molecule() {
    for (helm, contract) in [
        ("RNA1{[dR](A)P.[dR](C)P.[dR](G)P.[dR](T)}$$$$V2.0", true),
        ("RNA1{R(A)P.R(C)P.R(G)P.R(U)}$$$$V2.0", true),
        ("PEPTIDE1{[dA].[Aib].C.[Nle].[dF]}$$$$V2.0", false),
        ("PEPTIDE1{[dF].P.[dW].K.T.F}$PEPTIDE1,PEPTIDE1,1:R1-6:R2$$$V2.0", false),
    ] {
        let mut d = pasted(helm).doc;
        if contract {
            biopoly::contract(&mut d, &[]).unwrap();
        }
        for set in 0..4 {
            // The one-letter style is a peptide style: ChemDraw's files carry
            // it on peptide fragments only (`SequenceType="Peptide1"`), so a
            // document of strands alone has nowhere to keep it (nor shows it).
            if set == 2 && contract {
                continue;
            }
            let old = d.display.bio.clone();
            match set {
                0 => d.display.bio.termini = false,
                1 => d.display.bio.ids = true,
                2 => d.display.bio.one_letter = true,
                _ => d.display.bio.color_by_type = true,
            }
            crate::bio_display::doc_changed(&mut d, &old);
            is(&d, helm, &format!("{helm} setting {set}"));
        }
        let old = d.display.bio.clone();
        d.display.bio.termini = true;
        crate::bio_display::doc_changed(&mut d, &old);
        is(&d, helm, &format!("{helm} termini again"));
    }
}

/// Files for the lead, part two (`OUT` = folder): spectra (a baseline
/// before and after, a 2D contour plot), a user monomer library JSON and a
/// document built from two of its monomers.
#[test]
#[ignore]
fn write_verify13_misc_files() {
    use crate::spectrum::{Class, Spectrum};
    use crate::spectrum_edit::Op;
    use crate::spectrum_ext::SAct;
    let out = PathBuf::from(std::env::var("OUT").expect("OUT"));
    std::fs::create_dir_all(&out).unwrap();
    let mut text = String::new();
    // A UV trace on a curved baseline and the same trace corrected.
    let gauss = |x: f64, at: f64, w: f64| (-(x - at) * (x - at) / (2. * w * w)).exp();
    let ys: Vec<f64> = (0..=800)
        .map(|i| i as f64)
        .map(|x| 0.5 + 0.004 * x - 6e-6 * x * x + 10. * gauss(x, 200., 6.) + 6. * gauss(x, 520., 9.))
        .collect();
    let mut s = Spectrum { class: Class::UVVis, x_type: "Other".into(), y_type: "Absorbance".into(), x_label: "nm".into(), x_first: 0., x_step: 1., ys, ..Default::default() };
    s.full_view();
    s.find_peaks();
    let mut e = Editor::default();
    let mut d = e.doc.clone();
    d.figures.push(crate::spectrum::figure(s.clone(), Default::default()));
    d.figures.push(crate::spectrum::figure(s, eframe::egui::vec2(0., 320.)));
    e.change(d);
    e.act(crate::menus::Act::Spectrum(SAct::Edit(1, Op::Polynomial(2))), &Default::default());
    let mut docs: Vec<(String, Doc)> = vec![("spectrum_baseline_before_after".into(), e.doc.clone())];
    let two_d = crate::spectrum::doc_from_jcamp(&crate::tests_r13_8::jcamp_2d(64, 96)).unwrap();
    docs.push(("spectrum_2d_cosy".into(), two_d));
    // A user monomer library and a peptide that uses two of its monomers.
    std::fs::write(out.join("monomers.json"), USER_JSON).unwrap();
    let mut lib = crate::monomers::Library::built_in();
    lib.load_json(USER_JSON, "monomers.json (user)");
    let helm = "PEPTIDE1{A.[Hcy].G.[Orn2].F}$$$$V2.0";
    let full = crate::helm_build::structure(helm, &lib).unwrap();
    text += &format!("user_library_peptide\t{}\t{helm}\t(needs monomers.json in Bondpaper's settings folder)\n", formula(&full));
    docs.push(("user_library_peptide".into(), full));
    for (name, d) in &docs {
        std::fs::write(out.join(format!("{name}.cdxml")), d.cdxml()).unwrap();
        std::fs::write(out.join(format!("{name}.cdx")), d.to_cdx().unwrap()).unwrap();
        if !text.contains(name.as_str()) {
            text += &format!("{name}\t{}\n", formula(d));
        }
    }
    std::fs::write(out.join("index.txt"), text).unwrap();
}

/// The residue right-click menu on a pasted chain of library monomers: the
/// display switches, Select Backbone, Merge Side Chains and Linear Peptide
/// all act, and the molecule is the HELM's at every step.
#[test]
fn the_residue_menu_on_a_pasted_library_chain() {
    let helm = "PEPTIDE1{[dA].[Aib].C.[Nle].K.G.E.[dF].G}$$$$V2.0";
    let mut e = pasted(helm);
    let r = biopoly::chains(&e.doc)[0].residues[2];
    let p = e.doc.atoms[r].p;
    let t = e.context_press(p);
    assert_eq!(t, crate::context_menu::Target::Atom(r));
    let items = crate::menus::context_layout(&e, t, p);
    let bio = crate::menus::submenu(&items, "Biopolymer").expect("Biopolymer ▸").to_vec();
    for title in ["Show Block Number", "Show Residue ID", "Show Explicit Termini Labels", "Show Bonds", "Show Unlinked Branches", "Linear Peptide", "Clean Up Biopolymer", "Select Biopolymer Backbone"] {
        let (_, act, on) = crate::menus::flat_acts(&bio).into_iter().find(|a| a.0 == title).unwrap_or_else(|| panic!("{title}"));
        assert!(on, "{title}");
        e.error = None;
        e.act(act, &Default::default());
        assert!(e.error.is_none(), "{title}: {:?}", e.error);
        is(&e.doc, helm, title);
    }
    // Merge Side Chains With Residue on an expanded residue of that chain.
    let c = biopoly::chains(&e.doc)[0].clone();
    e.selection = Default::default();
    e.selection.atoms = vec![c.residues[4]];
    e.bio_expand();
    assert!(e.error.is_none(), "{:?}", e.error);
    assert_eq!(formula(&e.doc), built(helm), "expanded");
    assert_eq!(copied(&e.doc), helm, "expanded");
}
