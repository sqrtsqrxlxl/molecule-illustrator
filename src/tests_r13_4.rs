//! R13-4: the residue menu (Biopolymer ▸), Biopolymer Display in Document
//! Settings and Object Settings, Show Bonds, Linear Peptide, Select
//! Biopolymer Backbone, Merge Side Chains With Residue and Alt+Enter line
//! breaks.
use crate::bio_display::{self, BioAct, Field, TerminiStyle};
use crate::biopoly::{self, BioDisplay};
use crate::commands::Cmd;
use crate::context_menu::Target;
use crate::editor::Editor;
use crate::menus::{context_layout, flat_acts, flat_cmds, submenu, Act, Item};
use crate::model::Doc;
use crate::render::Mark;
use eframe::egui::{self, Vec2 as V};

fn chain(names: &[&str]) -> Doc {
    let l: Vec<String> = names.iter().map(|s| s.to_string()).collect();
    biopoly::build(&l, V::ZERO, &BioDisplay::default()).unwrap()
}
fn editor(d: Doc) -> Editor {
    Editor { doc: d, ..Default::default() }
}
fn formula(d: &Doc) -> String {
    d.analyze().formula()
}
fn reopened(d: &Doc) -> Vec<(&'static str, Doc)> {
    vec![
        ("cdxml", Doc::parse(&d.cdxml(), "cdxml").unwrap()),
        ("cdx", Doc::from_cdx(&d.to_cdx().unwrap()).unwrap()),
        ("bond", Doc::parse(&serde_json::to_string(d).unwrap(), "bond").unwrap()),
    ]
}
fn seqs(d: &Doc) -> Vec<Vec<String>> {
    biopoly::chains(d).iter().map(|c| c.residues.iter().map(|&i| d.atoms[i].e.clone()).collect()).collect()
}
/// The residue menu of atom `i` after a right-click on it.
fn residue_menu(e: &mut Editor, i: usize) -> Vec<Item> {
    let p = e.doc.atoms[i].p;
    let t = e.context_press(p);
    assert_eq!(t, Target::Atom(i), "the right-click lands on the residue");
    context_layout(e, t, p)
}
const TWENTY_THREE: &[&str] = &[
    "Ala", "Cys", "Asp", "Glu", "Phe", "Gly", "His", "Ile", "Lys", "Leu", "Met", "Asn", "Pro", "Gln", "Arg", "Ser", "Thr", "Val", "Trp", "Tyr", "Ala", "Gly", "Ser",
];

/// The menu test the backlog asks for: a residue's right-click has the
/// Biopolymer submenu with every item, a plain atom's has none.
#[test]
fn a_residue_right_click_has_the_biopolymer_submenu_and_a_plain_atom_none() {
    let mut d = chain(&["Ala", "Cys", "Gly"]);
    let far = d.add(V::new(0., 200.), "C");
    let o = d.add(V::new(30., 200.), "O");
    d.link(far, o, 1);
    let mut e = editor(d);
    let r = biopoly::chains(&e.doc)[0].residues[1];
    let items = residue_menu(&mut e, r);
    let bio = submenu(&items, "Biopolymer").expect("Biopolymer ▸ on a residue");
    assert!(matches!(items[0], Item::Sub("Biopolymer", ..)), "first in the menu");
    let texts: Vec<String> = flat_acts(bio).into_iter().map(|a| a.0).collect();
    for t in [
        "Clean Up Biopolymer",
        "Linear Peptide",
        "Show Block Number",
        "Show Residue ID",
        "Show Explicit Termini Labels",
        "Show Bonds",
        "Show Unlinked Branches",
        "Select Biopolymer Backbone",
        "Merge Side Chains With Residue",
        "Insert Line Break",
        "Biopolymer Display…",
    ] {
        assert!(texts.iter().any(|x| x == t), "{t} in {texts:?}");
    }
    let cmds = flat_cmds(bio);
    for c in [Cmd::BioExpandResidues, Cmd::BioToggleStyle, Cmd::BioSwitchStereo, Cmd::BioReplaceMonomer] {
        assert!(cmds.contains(&c), "{c:?}");
    }
    // The atom menu is still there below it.
    assert!(flat_cmds(&items).contains(&Cmd::AtomProperties));
    // A plain atom: no Biopolymer submenu.
    let items = residue_menu(&mut e, far);
    assert!(submenu(&items, "Biopolymer").is_none());
    assert!(flat_acts(&items).iter().all(|a| !matches!(a.1, Act::Bio(_))));
    // A terminus label is not a residue either.
    let t = biopoly::chains(&e.doc)[0].n_term.unwrap();
    let items = residue_menu(&mut e, t);
    assert!(submenu(&items, "Biopolymer").is_none());
}

/// Every action of the submenu does its job on a sequence of Bondpaper's
/// own, from the menu itself.
#[test]
fn every_item_of_the_residue_menu_works() {
    let ctx = egui::Context::default();
    let mut e = editor(chain(TWENTY_THREE));
    let f0 = formula(&e.doc);
    let c = biopoly::chains(&e.doc)[0].clone();
    let r = c.residues[0];
    let run = |e: &mut Editor, title: &str| {
        let items = residue_menu(e, r);
        let bio = submenu(&items, "Biopolymer").unwrap().to_vec();
        let (_, act, enabled) = flat_acts(&bio).into_iter().find(|a| a.0 == title).unwrap_or_else(|| panic!("{title}"));
        assert!(enabled, "{title} enabled");
        e.error = None;
        e.act(act, &ctx);
        assert!(e.error.is_none(), "{title}: {:?}", e.error);
    };
    // Show Block Number: the ends of each block of ten, a gap between blocks.
    run(&mut e, "Show Block Number");
    let c = biopoly::chains(&e.doc)[0].clone();
    let shown: Vec<usize> = (0..c.len()).filter(|&k| !e.doc.atoms[c.residues[k]].number.empty()).map(|k| k + 1).collect();
    assert_eq!(shown, [1, 10, 11, 20, 21]);
    let s = biopoly::step(&e.doc);
    let x = |k: usize| e.doc.atoms[c.residues[k]].p.x;
    assert!((x(10) - x(9) - 2. * s).abs() < 0.01, "a residue's width between blocks");
    assert!((x(1) - x(0) - s).abs() < 0.01);
    // It is this sequence's setting, not the document's.
    assert!(bio_display::of_chain(&e.doc, &c).number_blocks && !e.doc.display.bio.number_blocks);
    run(&mut e, "Show Block Number");
    // Show Residue ID: the clicked residue alone (R16-3: per residue, as
    // ChemDraw keeps it, fixture 41f).
    run(&mut e, "Show Residue ID");
    let c = biopoly::chains(&e.doc)[0].clone();
    assert!(!e.doc.atoms[r].number.empty());
    assert!(c.residues.iter().filter(|&&i| i != r).all(|&i| e.doc.atoms[i].number.empty()));
    run(&mut e, "Show Residue ID");
    let c = biopoly::chains(&e.doc)[0].clone();
    assert!(c.residues.iter().all(|&i| e.doc.atoms[i].number.empty()));
    // Show Explicit Termini Labels: off and on again, same molecule.
    run(&mut e, "Show Explicit Termini Labels");
    let c = biopoly::chains(&e.doc)[0].clone();
    assert!(c.n_term.is_none() && c.c_term.is_none());
    run(&mut e, "Show Explicit Termini Labels");
    let c = biopoly::chains(&e.doc)[0].clone();
    assert!(c.n_term.is_some() && c.c_term.is_some());
    assert_eq!(formula(&e.doc), f0);
    // Show Bonds: the backbone bonds are not drawn.
    let lines = |d: &Doc| bio_display::bond_marks(d, crate::objsettings::marks_per_bond(d, &|_| true));
    run(&mut e, "Show Bonds");
    let c = biopoly::chains(&e.doc)[0].clone();
    let k = e.doc.find(c.residues[0], c.residues[1]).unwrap();
    assert!(lines(&e.doc)[k].is_empty(), "hidden");
    run(&mut e, "Show Bonds");
    assert!(!lines(&e.doc)[k].is_empty(), "shown again");
    // Show Unlinked Branches, for this sequence.
    run(&mut e, "Show Unlinked Branches");
    assert!(!biopoly::unlinked_marks(&e.doc).is_empty());
    run(&mut e, "Show Unlinked Branches");
    assert!(biopoly::unlinked_marks(&e.doc).is_empty());
    // Linear Peptide: one straight row, no wrapping.
    run(&mut e, "Linear Peptide");
    let c = biopoly::chains(&e.doc)[0].clone();
    let y0 = e.doc.atoms[c.residues[0]].p.y;
    assert!(c.residues.iter().all(|&i| (e.doc.atoms[i].p.y - y0).abs() < 0.01), "one row");
    run(&mut e, "Linear Peptide");
    // Clean Up Biopolymer: zig-zag rows again.
    e.doc.atoms[c.residues[5]].p += V::new(40., 40.);
    run(&mut e, "Clean Up Biopolymer");
    let c = biopoly::chains(&e.doc)[0].clone();
    assert!((e.doc.atoms[c.residues[5]].p.x - e.doc.atoms[c.residues[0]].p.x - 5. * s).abs() < 0.01);
    // Select Biopolymer Backbone: residues, termini and their bonds.
    run(&mut e, "Select Biopolymer Backbone");
    let mut want = c.atoms();
    want.sort_unstable();
    let mut got = e.selection.atoms.clone();
    got.sort_unstable();
    assert_eq!(got, want);
    assert_eq!(e.selection.bonds.len(), c.len() + 1, "22 backbone bonds and the two termini");
    // The registered commands of the submenu run on the clicked residue.
    e.selection = Default::default();
    for cmd in [Cmd::BioSwitchStereo, Cmd::BioToggleStyle, Cmd::BioToggleStyle] {
        residue_menu(&mut e, r);
        assert!(e.enabled(cmd), "{cmd:?}");
        e.exec(cmd, &ctx);
        assert!(e.error.is_none(), "{cmd:?}: {:?}", e.error);
    }
    assert_eq!(seqs(&e.doc)[0][0], "D-Ala");
    residue_menu(&mut e, r);
    e.bio.monomer = "Gly".into();
    e.exec(Cmd::BioReplaceMonomer, &ctx);
    assert_eq!(seqs(&e.doc)[0][0], "Gly");
    // Insert Line Break from the menu: after the clicked residue.
    e.selection = Default::default();
    let items = residue_menu(&mut e, c.residues[2]);
    let (_, act, enabled) = flat_acts(&items).into_iter().find(|a| a.0 == "Insert Line Break").unwrap();
    assert!(enabled && act == Act::Bio(BioAct::LineBreak(c.residues[2])));
    e.act(act, &ctx);
    let c = biopoly::chains(&e.doc)[0].clone();
    assert!(e.doc.atoms[c.residues[3]].p.y > e.doc.atoms[c.residues[2]].p.y + s);
    // Biopolymer Display…: Object Settings on its Biopolymer tab.
    run(&mut e, "Biopolymer Display…");
    assert!(e.object_settings_bio_open());
    // Expand Residues from the submenu.
    residue_menu(&mut e, r);
    e.exec(Cmd::BioExpandResidues, &ctx);
    assert!(e.error.is_none(), "{:?}", e.error);
    assert!(biopoly::chains(&e.doc).is_empty());
}

/// Alt+Enter is the shortcut; again removes the break. A ring and the last
/// residue have no line to break.
#[test]
fn alt_enter_breaks_the_line_after_the_selected_residue() {
    let ctx = egui::Context::default();
    let mut e = editor(chain(&["Ala", "Cys", "Asp", "Glu", "Phe", "Gly", "His", "Ile"]));
    let c = biopoly::chains(&e.doc)[0].clone();
    e.selection.atoms = vec![c.residues[3]];
    let press = |e: &mut Editor| {
        let input = egui::RawInput {
            events: vec![egui::Event::Key {
                key: egui::Key::Enter,
                physical_key: None,
                pressed: true,
                repeat: false,
                modifiers: egui::Modifiers::ALT,
            }],
            modifiers: egui::Modifiers::ALT,
            ..Default::default()
        };
        let mut handled = false;
        let _ = ctx.run(input, |c| handled = e.dispatch(c));
        handled
    };
    assert!(press(&mut e));
    assert!(e.error.is_none(), "{:?}", e.error);
    let c = biopoly::chains(&e.doc)[0].clone();
    let p = |k: usize| e.doc.atoms[c.residues[k]].p;
    assert!(p(4).y > p(3).y + biopoly::step(&e.doc), "a new row");
    assert!((p(4).x - p(0).x).abs() < 0.01, "starting under the first residue");
    assert!(bio_display::line_break(&e.doc, c.residues[3]));
    // It survives a save and Clean Up.
    for (how, r) in reopened(&e.doc) {
        let rc = biopoly::chains(&r)[0].clone();
        assert!(bio_display::line_break(&r, rc.residues[3]), "{how}");
        let mut r = r.clone();
        biopoly::clean_up(&mut r).unwrap();
        let rc = biopoly::chains(&r)[0].clone();
        assert!(r.atoms[rc.residues[4]].p.y > r.atoms[rc.residues[3]].p.y, "{how}");
    }
    assert_eq!(e.menu_text(Cmd::Undo), "Undo Line Break");
    // Again: removed.
    e.selection.atoms = vec![c.residues[3]];
    assert!(press(&mut e));
    let c = biopoly::chains(&e.doc)[0].clone();
    assert!(!bio_display::line_break(&e.doc, c.residues[3]));
    assert!((e.doc.atoms[c.residues[4]].p.y - e.doc.atoms[c.residues[3]].p.y).abs() < biopoly::step(&e.doc));
    // The last residue: nothing to break.
    e.selection.atoms = vec![*c.residues.last().unwrap()];
    assert!(!e.enabled(Cmd::BioLineBreak));
    // Nothing selected and no insertion point: not available.
    e.selection = Default::default();
    assert!(!e.enabled(Cmd::BioLineBreak));
}

/// Linear Peptide opens a ring into one row, its closing bond drawn as a
/// bracket under the row; the chemistry stays the cyclic peptide.
#[test]
fn linear_peptide_opens_a_ring_into_a_row() {
    let mut d = chain(&["Ala", "Cys", "Gly", "Lys", "Ser"]);
    let c = biopoly::chains(&d)[0].clone();
    biopoly::cyclize(&mut d, &c).unwrap();
    let f = formula(&d);
    let helm = biopoly::helm_of(&d).unwrap();
    let mut e = editor(d);
    let c = biopoly::chains(&e.doc)[0].clone();
    assert!(c.cyclic);
    e.selection.atoms = vec![c.residues[0]];
    assert!(!e.bio_linear_on());
    e.exec(Cmd::BioLinearPeptide, &Default::default());
    assert!(e.bio_linear_on());
    let c = biopoly::chains(&e.doc)[0].clone();
    assert!(c.cyclic, "still a ring");
    let y0 = e.doc.atoms[c.residues[0]].p.y;
    assert!(c.residues.iter().all(|&i| (e.doc.atoms[i].p.y - y0).abs() < 0.01));
    assert_eq!(formula(&e.doc), f);
    assert_eq!(biopoly::helm_of(&e.doc).unwrap(), helm);
    let k = e.doc.find(c.residues[4], c.residues[0]).unwrap();
    let per = bio_display::bond_marks(&e.doc, crate::objsettings::marks_per_bond(&e.doc, &|_| true));
    assert_eq!(per[k].len(), 3, "down, across, up");
    assert!(per[k].iter().all(|m| matches!(m, Mark::Line(a, b) if a.y >= y0 && b.y >= y0)), "under the row");
    // Saved and reopened, still a row with its bracket.
    for (how, r) in reopened(&e.doc) {
        let rc = biopoly::chains(&r)[0].clone();
        assert!(rc.cyclic && bio_display::of_chain(&r, &rc).linear, "{how}");
        assert_eq!(formula(&r), f, "{how}");
    }
    let xml = e.doc.cdxml();
    // Kept as the layout since R14-2 (the reference program has no
    // attribute for it); the reopened documents above read it back.
    assert!(!xml.contains("BondpaperLinearPeptide"));
    // And back to a ring.
    e.exec(Cmd::BioLinearPeptide, &Default::default());
    let c = biopoly::chains(&e.doc)[0].clone();
    assert!(c.residues.iter().any(|&i| (e.doc.atoms[i].p.y - y0).abs() > 1.));
}

/// Merge Side Chains With Residue: an aspartate with NH2 drawn on it is
/// asparagine, a glutamate glutamine, a cysteine with a methyl on its sulfur
/// is refused unless the library knows it; a glycine has no side chain to
/// merge into.
#[test]
fn merge_side_chains_gives_the_library_monomer() {
    for (from, to) in [("Asp", "Asn"), ("Glu", "Gln")] {
        let mut d = chain(&["Ala", from, "Gly"]);
        let r = biopoly::chains(&d)[0].residues[1];
        let p = d.atoms[r].p + V::new(0., 30.);
        let n = d.add(p, "N");
        d.link(r, n, 1);
        let want = formula(&chain(&["Ala", to, "Gly"]));
        let mut e = editor(d);
        e.selection.atoms = vec![r];
        assert!(e.enabled(Cmd::BioMergeSidechains), "{from}");
        e.exec(Cmd::BioMergeSidechains, &Default::default());
        assert!(e.error.is_none(), "{from}: {:?}", e.error);
        assert_eq!(seqs(&e.doc), [["Ala", to, "Gly"]], "{from}");
        assert_eq!(formula(&e.doc), want, "{from}");
        assert_eq!(e.doc.atoms.len(), 5, "{from}: the side chain is part of the residue");
    }
    // Glycine: no side-chain attachment point.
    let mut d = chain(&["Ala", "Gly", "Ala"]);
    let r = biopoly::chains(&d)[0].residues[1];
    let p = d.atoms[r].p + V::new(0., 30.);
    let n = d.add(p, "C");
    d.link(r, n, 1);
    let before = d.clone();
    assert!(bio_display::merge(&mut d, r).is_err());
    assert_eq!(d, before, "a refusal changes nothing");
    // Nothing drawn: not available.
    let e = editor(chain(&["Ala", "Asp"]));
    assert!(!bio_display::can_merge(&e));
    // A side chain reaching another residue is not one residue's.
    let mut d = chain(&["Asp", "Gly", "Lys"]);
    let c = biopoly::chains(&d)[0].clone();
    let x = d.add(V::new(0., 50.), "C");
    d.link(c.residues[0], x, 1);
    d.link(x, c.residues[2], 1);
    assert!(bio_display::side_atoms(&d, c.residues[0]).is_err());
}

/// Document Settings ▸ Biopolymer Display: residues per line and per block,
/// numbered blocks, H/OH or NH2/COOH, one- or three-letter code; written
/// with the reference program's names and read back from CDXML, CDX and
/// .bond.
#[test]
fn document_biopolymer_display_round_trips_with_chemdraw_names() {
    let ctx = egui::Context::default();
    let d = chain(TWENTY_THREE);
    let f = formula(&d);
    let mut b = d.display.bio.clone();
    b.wrap = 8;
    b.block_count = 4;
    b.number_blocks = true;
    b.termini_style = TerminiStyle::AmineCarboxyl;
    b.one_letter = true;
    b.bonds = false;
    b.zigzag = false;
    crate::docsettings::draft_bio(&ctx, &d, b.clone());
    let out = crate::docsettings::dialog_apply(&ctx, &d).expect("changed");
    assert_eq!(out.display.bio, b);
    assert_eq!(formula(&out), f, "same chemistry");
    // Rows of eight, blocks of four with a gap.
    let c = biopoly::chains(&out)[0].clone();
    let s = biopoly::step(&out);
    let p = |k: usize| out.atoms[c.residues[k]].p;
    assert!(p(8).y > p(7).y + s && (p(8).x - p(0).x).abs() < 0.01, "wraps after eight");
    assert!((p(4).x - p(3).x - 2. * s).abs() < 0.01, "a gap between blocks");
    // NH2/COOH: the terminus labels drawn, chemistry unchanged.
    let texts = bio_display::termini_texts(&out);
    assert_eq!(texts.len(), 2);
    assert!(texts.iter().any(|t| t.1 == "NH2") && texts.iter().any(|t| t.1 == "COOH"));
    assert_ne!(out.svg(false), d.svg(false));
    // The names in the file.
    let xml = out.cdxml();
    let root = &xml[xml.find("<CDXML").unwrap()..];
    let root = &root[..root.find('>').unwrap()];
    for a in [
        r#"ResidueWrapCount="8""#,
        r#"ResidueBlockCount="4""#,
        r#"NumberResidueBlocks="yes""#,
        r#"AminoAcidTermini="NH2COOH""#,
        r#"ShowSequenceBonds="no""#,
        r#"ResidueZigZag="no""#,
        r#"ShowResidueID="no""#,
        r#"ShowSequenceTermini="yes""#,
    ] {
        assert!(root.contains(a), "{a} on the root: {root}");
    }
    // One-letter codes as the monomer nodes' text (R16-1), or
    // `SequenceType="Peptide1"` in the text-label form.
    assert!(xml.contains(r#"LabelJustification="Left" LabelAlignment="Center"><s font="3" size="10">A</s>"#), "{xml}");
    assert!(crate::monomer_write::text_label_form(|| out.cdxml()).contains(r#"SequenceType="Peptide1""#));
    for (how, r) in reopened(&out) {
        assert_eq!(r.display.bio, b, "{how}");
        let rc = biopoly::chains(&r)[0].clone();
        assert!(bio_display::own(&r, &rc).is_none(), "{how}: the document's, not the chain's");
        assert_eq!(formula(&r), f, "{how}");
        assert_eq!(seqs(&r), seqs(&out), "{how}");
    }
    // The CDX holds them as native properties (AminoAcidTermini NH2COOH = 2).
    let cdx = out.to_cdx().unwrap();
    assert!(cdx.windows(5).any(|w| w == [0x28, 0x08, 0x01, 0x00, 2]), "AminoAcidTermini 2");
    assert!(cdx.windows(5).any(|w| w == [0x2b, 0x08, 0x01, 0x00, 8]), "ResidueWrapCount 8");
    // Unchanged settings: nothing to apply.
    crate::docsettings::draft_bio(&ctx, &out, out.display.bio.clone());
    assert!(crate::docsettings::dialog_apply(&ctx, &out).is_none());
}

/// Object Settings ▸ Biopolymer Display: one sequence's own settings, kept
/// on its fragment with the reference program's names; the other sequence
/// follows the document.
#[test]
fn object_settings_give_one_sequence_its_own_display() {
    let mut d = chain(&["Ala", "Cys", "Asp", "Glu", "Phe", "Gly"]);
    let two = chain(&["Lys", "Leu", "Met", "Asn"]);
    let off = biopoly::append(&mut d, &two);
    for k in off..d.atoms.len() {
        d.atoms[k].p += V::new(0., 120.);
    }
    let mut e = editor(d);
    let cs = biopoly::chains(&e.doc);
    assert_eq!(cs.len(), 2);
    let second = cs.iter().find(|c| c.residues.contains(&off)).unwrap().clone();
    e.selection.atoms = vec![second.residues[1]];
    e.open_object_settings_bio();
    assert!(e.object_settings_bio_open());
    let mut v = crate::objsettings::values(&e.doc, &e.selection);
    let b = v.bio.as_mut().expect("a residue is selected");
    b.ids = true;
    b.termini = false;
    b.termini_style = TerminiStyle::AmineCarboxyl;
    b.linear = true;
    e.object_settings_ok(&v);
    assert!(e.error.is_none(), "{:?}", e.error);
    let cs = biopoly::chains(&e.doc);
    let mine = cs.iter().find(|c| c.len() == 4).unwrap().clone();
    let other = cs.iter().find(|c| c.len() == 6).unwrap().clone();
    assert!(mine.n_term.is_none() && mine.c_term.is_none(), "its termini hidden");
    assert!(other.n_term.is_some(), "the other keeps its termini");
    assert!(mine.residues.iter().all(|&i| !e.doc.atoms[i].number.empty()));
    assert!(other.residues.iter().all(|&i| e.doc.atoms[i].number.empty()));
    assert!(!e.doc.display.bio.ids, "the document is unchanged");
    // The selection still names the same residue.
    assert!(e.selection.atoms.iter().all(|&i| biopoly::is_residue(&e.doc, i)));
    let xml = e.doc.cdxml();
    assert!(xml.contains(r#"ShowResidueID="yes""#) && xml.contains(r#"ShowResidueID="no""#), "both, on their fragments and the root");
    for (how, r) in reopened(&e.doc) {
        let cs = biopoly::chains(&r);
        let m = cs.iter().find(|c| c.len() == 4).unwrap();
        let o = cs.iter().find(|c| c.len() == 6).unwrap();
        let mb = bio_display::of_chain(&r, m);
        assert!(mb.ids && !mb.termini && mb.linear && mb.termini_style == TerminiStyle::AmineCarboxyl, "{how}");
        assert!(bio_display::own(&r, o).is_none(), "{how}");
        assert!(!r.display.bio.ids, "{how}");
    }
    // Apply Object Settings from ▸ Current Document: back to the document's.
    e.selection.atoms = mine.residues.clone();
    e.apply_object_settings_from(crate::objsettings::Source::Document);
    e.answer_object_prompt(Some(false));
    let cs = biopoly::chains(&e.doc);
    let m = cs.iter().find(|c| c.len() == 4).unwrap();
    assert!(bio_display::own(&e.doc, m).is_none());
}

/// Structure ▸ Biopolymer ▸ Show Bonds is the document's switch; a sequence
/// with its own settings keeps them.
#[test]
fn show_bonds_is_a_document_setting_too() {
    let ctx = egui::Context::default();
    let mut e = editor(chain(&["Ala", "Gly", "Ser"]));
    assert_eq!(e.checked(Cmd::BioShowBonds), Some(true));
    e.exec(Cmd::BioShowBonds, &ctx);
    assert_eq!(e.checked(Cmd::BioShowBonds), Some(false));
    let c = biopoly::chains(&e.doc)[0].clone();
    let per = bio_display::bond_marks(&e.doc, crate::objsettings::marks_per_bond(&e.doc, &|_| true));
    for w in c.residues.windows(2) {
        assert!(per[e.doc.find(w[0], w[1]).unwrap()].is_empty());
    }
    let xml = e.doc.cdxml();
    assert!(xml.contains(r#"ShowSequenceBonds="no""#));
    for (how, r) in reopened(&e.doc) {
        assert!(!r.display.bio.bonds, "{how}");
    }
    assert_eq!(e.menu_text(Cmd::Undo), "Undo Show Bonds");
}

/// Old files: a .bond file without the new fields, and a CDXML of an
/// earlier Bondpaper (settings on the fragment only), read as before.
#[test]
fn older_files_read_as_before() {
    let d = chain(&["Ala", "Gly"]);
    let json = serde_json::to_string(&d).unwrap();
    assert!(!json.contains("termini_style") && !json.contains("\"linear\"") && !json.contains("line_break"));
    for f in ["examples/captions.bond", "examples/arrows.bond"] {
        if let Ok(text) = std::fs::read_to_string(f) {
            assert!(Doc::parse(&text, "bond").is_ok(), "{f}");
        }
    }
    let xml = r#"<?xml version="1.0" encoding="UTF-8"?><CDXML BondLength="30"><page id="1"><fragment id="2" SequenceType="Peptide3" AminoAcidTermini="HOH" ShowSequenceTermini="yes" ShowSequenceBonds="yes" ShowResidueID="yes" ResidueZigZag="yes" ResidueWrapCount="12" ResidueBlocks="yes" ResidueBlockCount="5"><n id="3" p="0 0"><t><s>Ala</s></t></n><n id="4" p="20 0"><t><s>Gly</s></t></n><b id="5" B="3" E="4"/></fragment></page></CDXML>"#;
    let r = Doc::parse(xml, "cdxml").unwrap();
    assert!(r.display.bio.ids && r.display.bio.blocks && r.display.bio.wrap == 12 && r.display.bio.block_count == 5);
    assert!(bio_display::block_mode(&r.display.bio));
    // Hostile values in a .bond file are refused.
    let mut bad = chain(&["Ala", "Gly"]);
    let c = biopoly::chains(&bad)[0].clone();
    let b = BioDisplay { wrap: 3, ..Default::default() };
    bio_display::set_own(&mut bad, &c, Some(b));
    let text = serde_json::to_string(&bad).unwrap().replace("\"wrap\":3", "\"wrap\":0");
    assert!(Doc::parse(&text, "bond").is_err());
}

fn field_of(title: &str) -> Option<Field> {
    [Field::BlockNumbers, Field::ResidueIds, Field::Termini, Field::Bonds, Field::Unlinked, Field::Linear]
        .into_iter()
        .find(|f| f.title() == title)
}

/// The residue menu acts only on the sequence that was clicked.
#[test]
fn the_menu_switches_act_on_the_clicked_sequence() {
    let mut d = chain(&["Ala", "Gly", "Ser"]);
    let two = chain(&["Lys", "Leu"]);
    let off = biopoly::append(&mut d, &two);
    for k in off..d.atoms.len() {
        d.atoms[k].p += V::new(0., 100.);
    }
    let mut e = editor(d);
    // (R16-3: Show Residue ID is the clicked residue's own, as ChemDraw
    // keeps it in fixture 41f; Show Block Number is the sequence's.)
    e.bio_act(BioAct::Toggle(off, Field::ResidueIds));
    let cs = biopoly::chains(&e.doc);
    let lk = cs.iter().find(|c| c.len() == 2).unwrap().clone();
    let ags = cs.iter().find(|c| c.len() == 3).unwrap().clone();
    let shown = |e: &Editor, c: &biopoly::Chain| c.residues.iter().map(|&i| !e.doc.atoms[i].number.empty()).collect::<Vec<_>>();
    assert_eq!(shown(&e, &lk), [true, false]);
    assert_eq!(shown(&e, &ags), [false, false, false]);
    e.bio_act(BioAct::Toggle(off, Field::ResidueIds));
    e.bio_act(BioAct::Toggle(off, Field::BlockNumbers));
    assert_eq!(shown(&e, &lk), [true, false]);
    assert_eq!(shown(&e, &ags), [false, false, false]);
    assert!(bio_display::of_chain(&e.doc, &lk).number_blocks && !bio_display::of_chain(&e.doc, &ags).number_blocks);
    // A right-click on something that is no longer a residue says so.
    e.bio_act(BioAct::CleanUp(10_000));
    assert!(e.error.is_some());
}

/// Gated (the reference program's installed Samples): every item of the
/// residue menu works on Vasopressin Peptides and Pituitary Hormones as
/// read, and the documents save and reopen with the same sequences,
/// chemistry and settings. Unchanged, they get no sequence setting of
/// Bondpaper's own, and Human Insulin's per-sequence block numbers are kept.
#[test]
fn chemdraw_peptide_samples_take_the_residue_menu() {
    let base = std::env::var_os("ProgramData").map(std::path::PathBuf::from).unwrap_or_else(|| "C:/ProgramData".into());
    let dir = base.join("RevvitySignalsSoftware/ChemDrawApplications/ChemDraw/Samples");
    let ctx = egui::Context::default();
    let mut checked = 0;
    for name in ["Vasopressin Peptides.cdxml", "Pituitary Hormones.cdxml"] {
        let Ok(text) = std::fs::read_to_string(dir.join(name)) else { continue };
        let d = Doc::parse(&text, "cdxml").unwrap();
        let cs = biopoly::chains(&d);
        assert!(!cs.is_empty(), "{name}");
        let f = formula(&d);
        let n_seq = seqs(&d).len();
        // Unchanged: the same sequence settings, none added.
        let again = d.cdxml();
        for k in ["ResidueWrapCount=", "AminoAcidTermini=", "NumberResidueBlocks=", "ShowSequenceBonds=", "BondpaperLinearPeptide", "BondpaperLineBreak"] {
            assert_eq!(again.matches(k).count(), text.matches(k).count(), "{name}: {k}");
        }
        // Every action of the submenu, on the first residue of each sequence.
        let titles: Vec<String> = {
            let mut e = editor(d.clone());
            let items = residue_menu(&mut e, cs[0].residues[0]);
            flat_acts(submenu(&items, "Biopolymer").unwrap()).into_iter().map(|a| a.0).collect()
        };
        for title in &titles {
            for (k, c) in cs.iter().enumerate().take(3) {
                let mut e = editor(d.clone());
                let r = c.residues[0];
                let items = residue_menu(&mut e, r);
                let bio = submenu(&items, "Biopolymer").unwrap().to_vec();
                let (_, act, enabled) = flat_acts(&bio).into_iter().find(|a| a.0 == *title).unwrap();
                if !enabled {
                    assert!(title == "Merge Side Chains With Residue" || title.starts_with("Show Explicit") || title == "Linear Peptide", "{name} {title}");
                    continue;
                }
                e.act(act, &ctx);
                assert!(e.error.is_none(), "{name} chain {k} {title}: {:?}", e.error);
                if title == "Select Biopolymer Backbone" {
                    assert_eq!(e.selection.atoms.len(), c.atoms().len(), "{name}");
                    continue;
                }
                if title == "Biopolymer Display…" {
                    assert!(e.object_settings_bio_open(), "{name}");
                    continue;
                }
                let r2 = Doc::parse(&e.doc.cdxml(), "cdxml").unwrap();
                assert_eq!(seqs(&r2).len(), n_seq, "{name} {title}");
                if !title.starts_with("Show Explicit") {
                    assert_eq!(formula(&r2), f, "{name} {title}");
                }
                // The chains' settings come back from the file: as many
                // sequences with each value of the switch as before.
                if title == "Show Residue ID" {
                    // Per residue since R16-3 (fixture 41f).
                    let numbered = |x: &Doc| x.atoms.iter().filter(|a| !a.number.empty()).count();
                    assert_eq!(numbered(&r2), numbered(&e.doc), "{name} {title}");
                    assert_ne!(numbered(&e.doc), numbered(&d), "{name} {title}: the switch changed the residue");
                } else if let Some(field) = field_of(title) {
                    let count = |x: &Doc, on: bool| biopoly::chains(x).iter().filter(|c| field.get(&bio_display::of_chain(x, c)) == on).count();
                    assert_eq!(count(&r2, true), count(&e.doc, true), "{name} {title}");
                    assert!(count(&e.doc, true) != count(&d, true), "{name} {title}: the switch changed one sequence");
                }
            }
        }
        // The registered commands of the submenu.
        for cmd in [Cmd::BioExpandResidues, Cmd::BioToggleStyle, Cmd::BioSwitchStereo, Cmd::BioReplaceMonomer, Cmd::BioLineBreak] {
            // (Alt+Enter on the selected residue; the menu's own item is
            // one of the actions above.)
            let mut e = editor(d.clone());
            residue_menu(&mut e, cs[0].residues[1]);
            assert!(e.enabled(cmd), "{name} {cmd:?}");
            e.exec(cmd, &ctx);
            assert!(e.error.is_none(), "{name} {cmd:?}: {:?}", e.error);
            let r2 = Doc::parse(&e.doc.cdxml(), "cdxml").unwrap();
            if cmd == Cmd::BioLineBreak {
                let c = biopoly::chains(&r2).into_iter().find(|c| (0..c.len()).any(|k| bio_display::line_break(&r2, c.residues[k]))).expect("the break is kept");
                let k = (0..c.len()).find(|&k| bio_display::line_break(&r2, c.residues[k])).unwrap();
                assert!(r2.atoms[c.residues[k + 1]].p.y > r2.atoms[c.residues[k]].p.y, "{name}");
            }
            if cmd != Cmd::BioExpandResidues {
                assert_eq!(seqs(&r2).len(), n_seq, "{name} {cmd:?}");
            }
        }
        // Document Settings on the sample: rows of five, NH2/COOH, written
        // on the root and read back; chemistry unchanged.
        let mut b = d.display.bio.clone();
        b.wrap = 5;
        b.termini_style = TerminiStyle::AmineCarboxyl;
        crate::docsettings::draft_bio(&ctx, &d, b.clone());
        let out = crate::docsettings::dialog_apply(&ctx, &d).unwrap();
        let xml = out.cdxml();
        let root = &xml[xml.find("<CDXML").unwrap()..];
        let root = &root[..root.find('>').unwrap()];
        assert!(root.contains(r#"ResidueWrapCount="5""#) && root.contains(r#"AminoAcidTermini="NH2COOH""#), "{name}: {root}");
        for (how, r) in reopened(&out) {
            assert_eq!(r.display.bio.wrap, 5, "{name} {how}");
            assert_eq!(r.display.bio.termini_style, TerminiStyle::AmineCarboxyl, "{name} {how}");
            assert_eq!(formula(&r), f, "{name} {how}");
            assert_eq!(seqs(&r), seqs(&out), "{name} {how}");
        }
        checked += 1;
    }
    // Human Insulin keeps NumberResidueBlocks on its fragment only.
    if let Ok(text) = std::fs::read_to_string(dir.join("Human Insulin.cdxml")) {
        let d = Doc::parse(&text, "cdxml").unwrap();
        assert!(!d.display.bio.number_blocks, "the root says no");
        let again = d.cdxml();
        assert_eq!(again.matches(r#"NumberResidueBlocks="yes""#).count(), text.matches(r#"NumberResidueBlocks="yes""#).count());
        assert_eq!(again.matches("NumberResidueBlocks=").count(), text.matches("NumberResidueBlocks=").count());
    }
    if checked == 0 {
        eprintln!("ChemDraw Samples not installed: skipped");
    }
}
