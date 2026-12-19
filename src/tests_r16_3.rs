//! R16-3: per-residue biopolymer display (fixtures 41f, 41g).
//!
//! ChemDraw 23 keeps the amino-acid style and Show Residue ID per residue:
//! 41f is 41e with Ala toggled to three letters and its residue ID shown;
//! 41g is 41f with the whole chain selected and the style toggled (each
//! residue flipped by its own state; Ala's ID went away).
use crate::bio_display::{BioAct, Field};
use crate::biopoly;
use crate::commands::Cmd;
use crate::context_menu::Target;
use crate::editor::Editor;
use crate::menus::{context_layout, Act, Item};
use crate::model::Doc;
use crate::residue_display;
use std::path::PathBuf;

fn authored() -> PathBuf {
    PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("tests/fixtures/chemdraw_authored")
}

fn read(name: &str, ext: &str) -> Doc {
    crate::monomer_libs::reset_test_state();
    let bytes = std::fs::read(authored().join(format!("{name}.{ext}"))).unwrap();
    if ext == "cdx" {
        Doc::from_cdx(&bytes).unwrap_or_else(|e| panic!("{name}.{ext}: {e}"))
    } else {
        Doc::parse(&String::from_utf8_lossy(&bytes), ext).unwrap_or_else(|e| panic!("{name}.{ext}: {e}"))
    }
}

/// What each residue of the one chain shows: its code or its name.
fn texts(d: &Doc) -> Vec<String> {
    let cs = biopoly::chains(d);
    assert_eq!(cs.len(), 1, "one chain");
    cs[0].residues.iter().map(|&i| crate::residue_lib::shown(d, i).unwrap_or_else(|| d.atoms[i].e.clone())).collect()
}

/// The residue numbers drawn, by residue.
fn numbers(d: &Doc) -> Vec<String> {
    let cs = biopoly::chains(d);
    cs[0].residues.iter().map(|&i| d.atoms[i].number.text.clone()).collect()
}

fn select_all(e: &mut Editor) {
    e.selection.atoms = (0..e.doc.atoms.len()).collect();
    e.selection.bonds = (0..e.doc.bonds.len()).collect();
}

fn reopened(d: &Doc) -> Vec<(&'static str, Doc)> {
    vec![
        ("cdxml", Doc::parse(&d.cdxml(), "cdxml").unwrap()),
        ("cdx", Doc::from_cdx(&d.to_cdx().unwrap()).unwrap()),
        ("bond", Doc::parse(&serde_json::to_string(d).unwrap(), "bond").unwrap()),
    ]
}

/// (Text, ShowResidueID, residueID tag shown) of each peptide monomer node
/// of the written fragment, caps left out.
fn node_display(xml: &str) -> Vec<(String, Option<String>, bool)> {
    let opts = roxmltree::ParsingOptions { allow_dtd: true, nodes_limit: 4_000_000 };
    let doc = roxmltree::Document::parse_with_options(xml, opts).unwrap();
    let mut out = vec![];
    for n in doc.descendants().filter(|n| crate::monomer_form::is_monomer_node(*n) && n.attribute("ExternalConnectionType") == Some("Peptide")) {
        let symbol = crate::monomer_form::tag(n, "monomerSymbol").unwrap_or("");
        if matches!(symbol, "ac" | "am") {
            continue;
        }
        let tag_shown = n.children().any(|c| {
            c.has_tag_name("objecttag") && c.attribute("Name") == Some("residueID") && c.attribute("Visible") != Some("no")
        });
        out.push((crate::monomer_form::label_text(n).trim().to_string(), n.attribute("ShowResidueID").map(String::from), tag_shown));
    }
    out
}

const STYLE_41G: [&str; 8] = ["A", "Gly", "Leu", "Gly", "Leu", "Gly", "Leu", "Phe"];
const STYLE_41F: [&str; 8] = ["Ala", "G", "L", "G", "L", "G", "L", "F"];

/// The acceptance criterion: 41g read shows A-Gly-Leu-…-Phe; toggling the
/// whole chain gives Ala-G-L-…-F (each residue by its own state), as
/// ChemDraw did; the document's default is left alone; undo is one step.
#[test]
fn toggling_41g_whole_chain_flips_each_residue_by_its_own_state() {
    for ext in ["cdxml", "cdx"] {
        let d = read("41g_display_toggle_all", ext);
        assert_eq!(texts(&d), STYLE_41G, "{ext}");
        let default = d.display.bio.one_letter;
        let mut e = Editor { doc: d.clone(), ..Default::default() };
        select_all(&mut e);
        assert_eq!(e.checked(Cmd::BioToggleStyle), Some(false), "mixed: not all one-letter");
        e.exec(Cmd::BioToggleStyle, &Default::default());
        assert!(e.error.is_none(), "{:?}", e.error);
        assert_eq!(texts(&e.doc), STYLE_41F, "{ext}");
        assert_eq!(e.doc.display.bio.one_letter, default, "the document's default stays");
        // The chemistry is unchanged.
        assert_eq!(e.doc.analyze().formula(), d.analyze().formula());
        // Saved and reopened: each residue keeps its own style, and the
        // written nodes show it.
        for (how, r) in reopened(&e.doc) {
            assert_eq!(texts(&r), STYLE_41F, "{ext} {how}");
        }
        let shown: Vec<String> = node_display(&e.doc.cdxml()).into_iter().map(|x| x.0).collect();
        assert_eq!(shown, STYLE_41F, "{ext}");
        // One undo step back to what was read.
        e.exec(Cmd::Undo, &Default::default());
        assert_eq!(texts(&e.doc), STYLE_41G, "{ext}");
        assert_eq!(e.doc, d, "{ext}: undo restores the document");
    }
}

/// 41f toggled as the lead toggled it gives 41g: the styles flip and Ala's
/// own residue ID goes away.
#[test]
fn toggling_41f_whole_chain_gives_41g() {
    let g = read("41g_display_toggle_all", "cdxml");
    for ext in ["cdxml", "cdx"] {
        let f = read("41f_display_per_residue", ext);
        let mut e = Editor { doc: f, ..Default::default() };
        select_all(&mut e);
        e.exec(Cmd::BioToggleStyle, &Default::default());
        assert_eq!(texts(&e.doc), texts(&g), "{ext}");
        assert_eq!(numbers(&e.doc), numbers(&g), "{ext}");
        assert!(numbers(&e.doc).iter().all(|n| n.is_empty()), "{ext}");
        // Written as 41g has them: no residue ID on any node.
        let ours = node_display(&e.doc.cdxml());
        let theirs = node_display(&std::fs::read_to_string(authored().join("41g_display_toggle_all.cdxml")).unwrap());
        let strip = |v: &[(String, Option<String>, bool)]| v.iter().map(|x| (x.0.clone(), x.2)).collect::<Vec<_>>();
        assert_eq!(strip(&ours), strip(&theirs), "{ext}");
        assert!(ours.iter().all(|x| x.1.is_none()), "{ext}");
    }
}

/// 41f: the ID shows on Ala alone, numbered 2 as ChemDraw numbers it (the
/// `ac` cap is residue 1); Ala alone is three-letter. Unchanged, the file
/// saves as ChemDraw wrote it; once the chain is edited, Bondpaper's own
/// monomer-node writer gives every node the text and residue ID of the
/// fixture, and that reads back the same.
#[test]
fn fixture_41f_shows_the_id_only_on_ala_and_writes_it_back() {
    let orig = std::fs::read_to_string(authored().join("41f_display_per_residue.cdxml")).unwrap();
    let theirs = node_display(&orig);
    assert_eq!(theirs[0], ("Ala".to_string(), Some("yes".to_string()), true));
    for ext in ["cdxml", "cdx"] {
        let d = read("41f_display_per_residue", ext);
        assert_eq!(texts(&d), STYLE_41F, "{ext}");
        let mut want = vec![String::new(); 8];
        want[0] = "2".into();
        assert_eq!(numbers(&d), want, "{ext}");
        let ala = biopoly::chains(&d)[0].residues[0];
        assert!(residue_display::shows_id(&d, ala));
        assert!(!d.display.bio.ids, "the document's setting stays off");
        // Unchanged: ChemDraw's own fragment (tests_verify15 counts the
        // rows of the whole file).
        assert_eq!(node_display(&d.cdxml()), theirs, "{ext}");
        // Edited (one residue moved a little): written by Bondpaper.
        let mut moved = d.clone();
        let last = *biopoly::chains(&moved)[0].residues.last().unwrap();
        moved.atoms[last].p.y += 1.;
        let xml = moved.cdxml();
        assert!(!xml.contains("BondpaperKeep") || xml.contains(r#"NodeType="Monomer""#));
        let ours = node_display(&xml);
        assert_eq!(ours, theirs, "{ext}: the node texts and the residue ID as in 41f");
        for (how, r) in reopened(&moved) {
            assert_eq!(texts(&r), STYLE_41F, "{ext} {how}");
            assert_eq!(numbers(&r), want, "{ext} {how}");
        }
        // CDX of the edited chain keeps them too.
        let cdx = Doc::from_cdx(&moved.to_cdx().unwrap()).unwrap();
        assert_eq!(numbers(&cdx), want);
    }
}

fn residue_menu(e: &mut Editor, i: usize) -> Vec<Item> {
    let p = e.doc.atoms[i].p;
    let t = e.context_press(p);
    assert_eq!(t, Target::Atom(i), "the right-click lands on the residue");
    context_layout(e, t, p)
}

fn acts(items: &[Item]) -> Vec<(String, Act, Option<bool>)> {
    let mut out = vec![];
    for it in items {
        match it {
            Item::Act { text, act, on, .. } => out.push((text.clone(), act.clone(), *on)),
            Item::Sub(_, v, _) => out.extend(acts(v)),
            _ => {}
        }
    }
    out
}

/// The residue menu has ChemDraw's items (Show Block Number, Show Residue
/// ID, Show Explicit Termini Labels, Annotate…); Show Residue ID numbers
/// the clicked residue alone, its check mark follows that residue, and it
/// is one undo step.
#[test]
fn the_residue_menu_shows_the_clicked_residues_id() {
    let d = read("41e_helm_caps_repeat", "cdxml");
    let mut e = Editor { doc: d.clone(), ..Default::default() };
    let c = biopoly::chains(&e.doc)[0].clone();
    let leu = c.residues[2];
    let items = residue_menu(&mut e, leu);
    let a = acts(&items);
    for t in ["Show Block Number", "Show Residue ID", "Show Explicit Termini Labels", "Annotate…", "Show Bonds", "Show Unlinked Branches", "Select Biopolymer Backbone"] {
        assert!(a.iter().any(|x| x.0 == t), "{t} in the residue menu");
    }
    let bio = match &items[0] {
        Item::Sub("Biopolymer", v, _) => v.clone(),
        _ => panic!("Biopolymer first"),
    };
    let annotate = acts(&bio).into_iter().find(|x| x.0 == "Annotate…").expect("Annotate… in the Biopolymer submenu");
    assert_eq!(annotate.1, Act::Annot(crate::annotate::AnnotAct::Annotate(crate::annotate::Subject::Atom(leu))));
    let (_, act, on) = acts(&bio).into_iter().find(|x| x.0 == "Show Residue ID").unwrap();
    assert_eq!(on, Some(false));
    assert_eq!(act, Act::Bio(BioAct::Toggle(leu, Field::ResidueIds)));
    e.act(act, &Default::default());
    assert!(e.error.is_none(), "{:?}", e.error);
    let mut want = vec![String::new(); 8];
    want[2] = "4".into();
    assert_eq!(numbers(&e.doc), want, "Leu is residue 4 after ac, A, G");
    let items = residue_menu(&mut e, leu);
    assert_eq!(acts(&items).into_iter().find(|x| x.0 == "Show Residue ID").unwrap().2, Some(true));
    let other = residue_menu(&mut e, c.residues[3]);
    assert_eq!(acts(&other).into_iter().find(|x| x.0 == "Show Residue ID").unwrap().2, Some(false));
    // Written in ChemDraw's form, read back.
    let nodes = node_display(&e.doc.cdxml());
    assert_eq!(nodes.iter().filter(|x| x.1.as_deref() == Some("yes") && x.2).count(), 1);
    assert_eq!(nodes[2].1.as_deref(), Some("yes"));
    for (how, r) in reopened(&e.doc) {
        assert_eq!(numbers(&r), want, "{how}");
    }
    e.exec(Cmd::Undo, &Default::default());
    assert_eq!(e.doc, d, "one undo step");
}

/// With the sequence numbered (the document's Show Residue ID), the menu
/// hides the clicked residue's number alone; Document Settings keeps the
/// document's default style, which residues with their own style ignore.
#[test]
fn own_values_override_the_document_and_follow_it_again_when_equal() {
    let labels: Vec<String> = ["Ala", "Gly", "Ser", "Aib"].iter().map(|s| s.to_string()).collect();
    let d = biopoly::build(&labels, emath::Vec2::ZERO, &Default::default()).unwrap();
    let mut e = Editor { doc: d, ..Default::default() };
    e.exec(Cmd::BioResidueIds, &Default::default());
    assert!(e.doc.display.bio.ids, "nothing picked: the document's setting");
    assert_eq!(numbers(&e.doc), ["1", "2", "3", "4"]);
    let c = biopoly::chains(&e.doc)[0].clone();
    e.bio_act(BioAct::Toggle(c.residues[1], Field::ResidueIds));
    assert_eq!(numbers(&e.doc), ["1", "", "3", "4"]);
    // Picked residues: Structure ▸ Biopolymer acts on them.
    e.selection.atoms = vec![c.residues[1], c.residues[2]];
    assert_eq!(e.checked(Cmd::BioResidueIds), Some(false));
    e.exec(Cmd::BioResidueIds, &Default::default());
    assert_eq!(numbers(&e.doc), ["1", "2", "3", "4"]);
    // Agreeing with the sequence again, nothing of its own is kept.
    assert!(c.residues.iter().all(|&i| residue_display::own_id(&e.doc, i).is_none()));
    // Style: one residue, then the document's default.
    e.selection.atoms = vec![c.residues[0]];
    e.exec(Cmd::BioToggleStyle, &Default::default());
    assert_eq!(texts(&e.doc), ["A", "Gly", "Ser", "Aib"]);
    let old = e.doc.display.bio.clone();
    e.doc.display.bio.one_letter = true;
    crate::bio_display::doc_changed(&mut e.doc, &old);
    // Ala keeps its own style; the others follow the document.
    assert_eq!(texts(&e.doc), ["A", "G", "S", "Aib"]);
    e.selection.atoms = vec![c.residues[2]];
    e.exec(Cmd::BioToggleStyle, &Default::default());
    assert_eq!(texts(&e.doc), ["A", "G", "Ser", "Aib"]);
    let old = e.doc.display.bio.clone();
    e.doc.display.bio.one_letter = false;
    crate::bio_display::doc_changed(&mut e.doc, &old);
    assert_eq!(texts(&e.doc), ["A", "Gly", "Ser", "Aib"], "own styles stay as picked");
    // A selection with no standard residue changes nothing.
    e.selection.atoms = vec![c.residues[3]];
    let before = e.doc.clone();
    e.exec(Cmd::BioToggleStyle, &Default::default());
    assert_eq!(e.doc, before);
    // A selected terminus names its whole sequence.
    e.selection.atoms = vec![c.n_term.unwrap()];
    e.exec(Cmd::BioToggleStyle, &Default::default());
    assert_eq!(texts(&e.doc), ["Ala", "G", "S", "Aib"]);
    // Nothing picked: every residue flips by its own state and the
    // document's default with them.
    e.selection = Default::default();
    e.exec(Cmd::BioToggleStyle, &Default::default());
    assert_eq!(texts(&e.doc), ["A", "Gly", "Ser", "Aib"]);
    assert!(e.doc.display.bio.one_letter);
}

/// Bondpaper's text-label form keeps the same: each node's text in its
/// residue's style, `ShowResidueID` on the node, `SequenceType` by the
/// style most residues show; read back per residue.
#[test]
fn the_text_label_form_keeps_each_residues_style_and_id() {
    let labels: Vec<String> = ["Ala", "Gly", "Leu", "D-Phe"].iter().map(|s| s.to_string()).collect();
    let d = biopoly::build(&labels, emath::Vec2::ZERO, &Default::default()).unwrap();
    let mut e = Editor { doc: d, ..Default::default() };
    let c = biopoly::chains(&e.doc)[0].clone();
    e.selection.atoms = vec![c.residues[1], c.residues[2], c.residues[3]];
    e.exec(Cmd::BioToggleStyle, &Default::default());
    e.bio_act(BioAct::Toggle(c.residues[0], Field::ResidueIds));
    assert_eq!(texts(&e.doc), ["Ala", "G", "L", "f"]);
    assert_eq!(numbers(&e.doc), ["1", "", "", ""]);
    let xml = crate::monomer_write::text_label_form(|| e.doc.cdxml());
    assert!(xml.contains(r#"SequenceType="Peptide1""#), "{xml}");
    assert_eq!(xml.matches(r#"ShowResidueID="yes""#).count(), 1);
    let r = Doc::parse(&xml, "cdxml").unwrap();
    assert_eq!(texts(&r), ["Ala", "G", "L", "f"]);
    assert_eq!(numbers(&r), ["1", "", "", ""]);
    let cdx = Doc::from_cdx(&crate::monomer_write::text_label_form(|| e.doc.to_cdx().unwrap())).unwrap();
    assert_eq!(texts(&cdx), ["Ala", "G", "L", "f"]);
    assert_eq!(numbers(&cdx), ["1", "", "", ""]);
}

/// Files for the lead's ChemDraw check: 41g with its whole chain toggled
/// (Ala-G-L-G-L-G-L-F, written by Bondpaper), and a fresh `Ac-A-G-L-F-NH2`
/// with Gly three-letter and Leu's residue ID shown; CDXML and CDX into
/// `BONDPAPER_CHECK_DIR` (or the temp folder).
/// Run with `cargo test --release write_r16_3_check_files -- --ignored`.
#[test]
#[ignore]
fn write_r16_3_check_files() {
    let dir = std::env::var("BONDPAPER_CHECK_DIR").map(PathBuf::from).unwrap_or_else(|_| std::env::temp_dir());
    std::fs::create_dir_all(&dir).unwrap();
    let mut e = Editor { doc: read("41g_display_toggle_all", "cdxml"), ..Default::default() };
    select_all(&mut e);
    e.exec(Cmd::BioToggleStyle, &Default::default());
    let toggled = e.doc.clone();
    let mut e = Editor::default();
    e.paste_text(Cmd::PasteHelm, "PEPTIDE1{[ac].A.G.L.F.[am]}$$$$V2.0").unwrap();
    e.selection = Default::default();
    e.exec(Cmd::BioToggleStyle, &Default::default());
    let c = biopoly::chains(&e.doc)[0].clone();
    e.selection.atoms = vec![c.residues[1]];
    e.exec(Cmd::BioToggleStyle, &Default::default());
    e.bio_act(BioAct::Toggle(c.residues[2], Field::ResidueIds));
    assert_eq!(texts(&e.doc), ["A", "Gly", "L", "F"]);
    let fresh = e.doc.clone();
    let mut notes = String::new();
    for (name, d) in [("r16_3_41g_toggled", toggled), ("r16_3_per_residue", fresh)] {
        std::fs::write(dir.join(format!("{name}.cdxml")), d.cdxml()).unwrap();
        std::fs::write(dir.join(format!("{name}.cdx")), d.to_cdx().unwrap()).unwrap();
        notes += &format!("{name}\tshown {:?}\tnumbers {:?}\n", texts(&d), numbers(&d));
    }
    std::fs::write(dir.join("r16_3_check.txt"), notes).unwrap();
}

/// An acetyl cap is residue 1 in ChemDraw's numbering (41f numbers Ala 2):
/// the drawn numbers, each node's `ResidueID` and its `Residue`
/// annotation agree after an edit.
#[test]
fn numbers_count_an_acetyl_cap_as_chemdraw_does() {
    let mut e = Editor::default();
    e.paste_text(Cmd::PasteHelm, "PEPTIDE1{[ac].A.G.L.F.[am]}$$$$V2.0").unwrap();
    e.selection = Default::default();
    e.exec(Cmd::BioResidueIds, &Default::default());
    assert_eq!(numbers(&e.doc), ["2", "3", "4", "5"]);
    let xml = e.doc.cdxml();
    let opts = roxmltree::ParsingOptions { allow_dtd: true, nodes_limit: 4_000_000 };
    let doc = roxmltree::Document::parse_with_options(&xml, opts).unwrap();
    let mut seen = 0;
    for n in doc.descendants().filter(|n| crate::monomer_form::is_monomer_node(*n)) {
        let id = n.attribute("ResidueID").unwrap();
        let ann: Vec<&str> = n.children().filter(|c| c.has_tag_name("annotation") && c.attribute("Keyword") == Some("Residue")).filter_map(|c| c.attribute("Content")).collect();
        assert_eq!(ann, [id], "{xml}");
        seen += 1;
    }
    assert_eq!(seen, 6);
    // A chain without the cap starts at 1.
    let mut e = Editor::default();
    e.paste_text(Cmd::PasteHelm, "PEPTIDE1{A.G.L}$$$$V2.0").unwrap();
    e.selection = Default::default();
    e.exec(Cmd::BioResidueIds, &Default::default());
    assert_eq!(numbers(&e.doc), ["1", "2", "3"]);
}
