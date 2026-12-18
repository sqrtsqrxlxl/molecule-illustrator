//! Round 15, wave-1 leftovers.
//!
//! - D7, page definitions: fixture 36 (Document Settings ▸ Layout in
//!   ChemDraw 23, which has no Page Definition command) carries no
//!   `PageDefinition` attribute. Bondpaper reads both files with Center and
//!   no stored definition, and writes them back without one.
//! - Fixture 42 (ChemDraw's Copy As HELM after its own Paste Special ▸
//!   HELM): the HELM ChemDraw copies back pastes into Bondpaper as the same
//!   molecule as the HELM pasted in, and Bondpaper's own Copy As HELM of a
//!   strand or capped peptide gives ChemDraw's text.
//! - Ctrl+V with no text on the clipboard (window check H1,
//!   `crate::paste_key`).
use crate::commands::Cmd;
use crate::editor::Editor;
use crate::model::Doc;
use crate::pagedef::PageDef;
use eframe::egui::{Event, Key, Modifiers, RawInput};
use std::path::PathBuf;

fn authored(name: &str) -> PathBuf {
    PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("tests/fixtures/chemdraw_authored").join(name)
}
fn open(p: &std::path::Path) -> Doc {
    let bytes = std::fs::read(p).unwrap_or_else(|e| panic!("{}: {e}", p.display()));
    if p.extension().is_some_and(|e| e == "cdx") {
        Doc::from_cdx(&bytes).unwrap_or_else(|e| panic!("{}: {e}", p.display()))
    } else {
        Doc::parse(&String::from_utf8_lossy(&bytes), "cdxml").unwrap_or_else(|e| panic!("{}: {e}", p.display()))
    }
}
/// The start tag of the first `<page` element.
fn page_tag(xml: &str) -> String {
    let at = xml.find("<page").expect("a page");
    let end = xml[at..].find('>').expect("page end") + at;
    xml[at..end].to_string()
}

// ------------------------------------------------------------ D7, fixture 36

/// ChemDraw 23 writes no `PageDefinition`, neither for Pages nor for
/// Poster; Bondpaper reads Center and keeps the files that way.
#[test]
fn fixture_36_has_no_page_definition_and_resaves_without_one() {
    let mut seen = 0;
    for (name, poster) in [("36_page_definitions", false), ("36_page_definitions_user", true)] {
        for ext in ["cdxml", "cdx"] {
            let p = authored(&format!("{name}.{ext}"));
            if !p.exists() {
                continue;
            }
            seen += 1;
            if ext == "cdxml" {
                let text = std::fs::read_to_string(&p).unwrap();
                assert!(!text.contains("PageDefinition"), "{name}: ChemDraw 23 wrote a PageDefinition");
            }
            let d = open(&p);
            assert_eq!(d.print.page_def, PageDef::Center, "{name}.{ext}");
            assert!(!d.print.def_stored, "{name}.{ext}");
            assert_eq!(d.print.poster, poster, "{name}.{ext}");
            assert!(d.print.marks, "{name}.{ext}: PrintTrimMarks=yes");
            assert_eq!((d.print.header_pos, d.print.footer_pos), (36., 36.), "{name}.{ext}");
            if poster {
                // 1 cm overlap.
                assert!((d.print.overlap - 28.35).abs() < 0.01, "{name}.{ext}: {}", d.print.overlap);
            }
            // Written back: no page definition, no Bondpaper page attribute.
            let page = page_tag(&d.cdxml());
            assert!(!page.contains("PageDefinition") && !page.contains("Bondpaper"), "{name}.{ext}: {page}");
            assert_eq!(page.contains(r#"DrawingSpace="poster""#), poster, "{name}.{ext}: {page}");
            if poster {
                let overlap: f32 = page.split(r#"PageOverlap=""#).nth(1).and_then(|v| v.split('"').next()).and_then(|v| v.parse().ok()).unwrap_or(0.);
                assert!((overlap - 28.35).abs() < 0.01, "{name}.{ext}: {page}");
            }
            // And through CDX.
            let again = Doc::from_cdx(&d.to_cdx().unwrap()).unwrap();
            assert_eq!((again.print.page_def, again.print.def_stored, again.print.poster), (PageDef::Center, false, poster), "{name}.{ext}");
        }
    }
    if seen == 0 {
        eprintln!("fixture 36 is not present: skipped");
    }
}

/// A definition chosen in Bondpaper is still written with the CDXML
/// specification's name and read back; Center chosen on a ChemDraw file
/// that had none adds nothing.
#[test]
fn a_chosen_page_definition_is_written_and_center_adds_nothing() {
    let p = authored("36_page_definitions.cdxml");
    if !p.exists() {
        return;
    }
    let mut d = open(&p);
    d.print.page_def = PageDef::Tl4;
    let page = page_tag(&d.cdxml());
    assert!(page.contains(r#"PageDefinition="TL4""#), "{page}");
    let back = Doc::parse(&d.cdxml(), "cdxml").unwrap();
    assert_eq!(back.print.page_def, PageDef::Tl4);
    d.print.page_def = PageDef::Center;
    assert!(!page_tag(&d.cdxml()).contains("PageDefinition"));
}

// ------------------------------------------------------- fixture 42, HELM

/// `(fixture, HELM pasted into ChemDraw, HELM ChemDraw copied back)`.
fn chemdraw_helm() -> Vec<(String, String, String)> {
    let Ok(text) = std::fs::read_to_string(authored("42_chemdraw_helm.txt")) else { return vec![] };
    text.lines()
        .filter(|l| !l.starts_with('#') && !l.trim().is_empty())
        .filter_map(|l| {
            let mut f = l.split('\t');
            Some((f.next()?.to_string(), f.next()?.trim().to_string(), f.next()?.trim().to_string()))
        })
        .collect()
}
fn pasted(h: &str) -> Result<(Doc, bool), String> {
    crate::residue_lib::paste(h, &Doc::default())
}
fn formula(d: &Doc) -> String {
    crate::labels::expanded(d).analyze().formula()
}
/// The library: built in, plus ChemDraw's installed files when present.
fn library() -> &'static crate::monomers::Library {
    let mut lib = crate::monomers::Library::built_in();
    for d in crate::monomers::chemdraw_dirs() {
        lib.load_dir(&d);
    }
    crate::monomers::install(lib)
}

/// Where ChemDraw kept every link (strands, bridges, cycles, caps,
/// repeats, modified nucleotides), its copied-back HELM pastes into
/// Bondpaper as the same molecule as the HELM pasted in. Where ChemDraw
/// dropped a link (an unknown BLOB or monomer split off, an inline-SMILES
/// monomer split out), the two are different molecules and only both
/// pasting is checked.
#[test]
fn chemdraw_copied_helm_pastes_as_the_same_molecule() {
    let rows = chemdraw_helm();
    if rows.is_empty() {
        eprintln!("fixture 42 is not present: skipped");
        return;
    }
    library();
    let mut same = 0;
    for (name, sent, back) in &rows {
        let (a, b) = (pasted(sent), pasted(back));
        // A monomer neither library has (BpZq, a user monomer of the lead's
        // ChemDraw) cannot be built in Bondpaper either.
        let (Ok((a, _)), Ok((b, _))) = (a, b) else {
            eprintln!("{name}: not both pasted");
            assert!(sent.contains("BpZq") || sent.contains("MeAib") || crate::monomers::chemdraw_dirs().is_empty(), "{name}: {sent} / {back}");
            continue;
        };
        let split = back.matches('{').count() > sent.matches('{').count() || (sent.contains(",BLOB") && !back.contains(",BLOB"));
        if split {
            eprintln!("{name}: ChemDraw split the polymers; {} / {}", formula(&a), formula(&b));
            continue;
        }
        assert_eq!(formula(&a), formula(&b), "{name}: {sent} / {back}");
        same += 1;
    }
    eprintln!("fixture 42: {same} of {} rows paste as the same molecule both ways", rows.len());
    assert!(same >= 5, "{same}");
}

/// Bondpaper's Copy As HELM of its own paste gives ChemDraw's copied-back
/// text for the strands and the capped peptide with a repeat (ChemDraw
/// writes the repeat out, as Bondpaper does). Bridges and cycles are the
/// same molecule but ChemDraw orders them its own way (fixture 42:
/// `5:R3-4:R3`, a cyclic peptide rotated to start at L), which Bondpaper
/// does not copy.
#[test]
fn bondpaper_copies_chemdraws_helm_for_strands_and_caps() {
    let rows = chemdraw_helm();
    if rows.is_empty() {
        return;
    }
    library();
    let mut checked = 0;
    for (name, sent, back) in &rows {
        if !["41a_helm_dna", "41b_helm_rna", "41e_helm_caps_repeat", "44_helm_modified_strand"].contains(&name.as_str()) {
            continue;
        }
        let Ok((d, residues)) = pasted(sent) else {
            // 44 needs LR, MOE and fR from an installed library.
            assert!(name.starts_with("44"), "{name}");
            continue;
        };
        assert!(residues, "{name}: pasted as residues");
        let ours = crate::helm_read::helm_of(&d).unwrap_or_else(|e| panic!("{name}: {e}"));
        assert_eq!(&ours, back, "{name}");
        checked += 1;
    }
    assert!(checked >= 3, "{checked}");
}

// ------------------------------------------------------------- Ctrl+V, H1

fn ctrl() -> Modifiers {
    Modifiers { ctrl: true, command: true, ..Default::default() }
}
fn raw(modifiers: Modifiers, events: Vec<Event>) -> RawInput {
    RawInput { modifiers, events, ..Default::default() }
}

/// A V press with Ctrl and no paste event of its own gets one; without
/// Ctrl, with Alt, with the window library's own paste event, or without
/// a press, nothing is added.
#[test]
fn ctrl_v_without_clipboard_text_becomes_a_paste_event() {
    let mut r = raw(ctrl(), vec![]);
    assert!(crate::paste_key::amend(&mut r, 1));
    assert!(matches!(r.events.as_slice(), [Event::Paste(t)] if t.is_empty()));
    // Two presses in one frame: one paste, as for one Ctrl+V.
    let mut r = raw(ctrl(), vec![]);
    assert!(crate::paste_key::amend(&mut r, 2));
    assert_eq!(r.events.len(), 1);
    // The clipboard had text: the window library's event stays alone.
    let mut r = raw(ctrl(), vec![Event::Paste("CCO".into())]);
    assert!(!crate::paste_key::amend(&mut r, 1));
    assert_eq!(r.events.len(), 1);
    for m in [Modifiers::default(), Modifiers { alt: true, ..ctrl() }, Modifiers { shift: true, ..Default::default() }] {
        let mut r = raw(m, vec![]);
        assert!(!crate::paste_key::amend(&mut r, 1), "{m:?}");
        assert!(r.events.is_empty());
    }
    let mut r = raw(ctrl(), vec![]);
    assert!(!crate::paste_key::amend(&mut r, 0));
    // A V key event of its own (another platform) is not doubled.
    let mut r = raw(
        ctrl(),
        vec![Event::Key { key: Key::V, physical_key: None, pressed: true, repeat: false, modifiers: ctrl() }],
    );
    assert!(!crate::paste_key::amend(&mut r, 1));
    // The counter is taken once.
    crate::paste_key::note();
    assert_eq!(crate::paste_key::take(), 1);
    assert_eq!(crate::paste_key::take(), 0);
}

/// The added event runs Paste on the canvas exactly once (here the
/// internal buffer, as unit tests do not read the desktop clipboard).
#[test]
fn the_added_paste_event_pastes_once_on_the_canvas() {
    let mut e = Editor { doc: Doc::from_smiles("CCO").unwrap(), ..Default::default() };
    e.select_all();
    e.exec(Cmd::Copy, &eframe::egui::Context::default());
    e.selection = Default::default();
    let before = e.doc.atoms.len();
    let ctx = eframe::egui::Context::default();
    let mut input = raw(ctrl(), vec![]);
    assert!(crate::paste_key::amend(&mut input, 1));
    let mut handled = false;
    let _ = ctx.run(input, |c| handled = e.dispatch(c));
    assert!(handled);
    assert_eq!(e.doc.atoms.len(), before * 2, "{:?} {:?}", e.error, e.status);
}

/// Two library sugars that differ only in stereo (2'-fluoro ribose and
/// its arabino form, hand-written): a strand of generated residues copies
/// back with the sugar each label names, whichever comes first in the
/// library (the stereo-free residue structure fits both).
#[test]
fn a_generated_residue_copies_as_the_stereoisomer_its_label_names() {
    use crate::monomers::{Library, Monomer, PolymerType, Role};
    let mut lib = Library::built_in();
    let caps = [(1, "H"), (2, "H"), (3, "OH")];
    lib.monomers.insert(0, Monomer::new("aFR", "2'-Fluoroarabinose", PolymerType::Rna, Role::Backbone, "R", "[*:1]OC[C@H]1O[C@@H]([*:3])[C@H](F)[C@@H]1O[*:2]", &caps));
    lib.monomers.insert(1, Monomer::new("fR", "2'-Fluororibose", PolymerType::Rna, Role::Backbone, "R", "[*:1]OC[C@H]1O[C@@H]([*:3])[C@@H](F)[C@@H]1O[*:2]", &caps));
    crate::monomers::install(lib);
    for h in ["RNA1{[fR](A)P.[aFR](C)P.[fR](U)}$$$$V2.0", "RNA1{[aFR](A)P.[fR](C)}$$$$V2.0"] {
        let (d, residues) = pasted(h).unwrap_or_else(|e| panic!("{h}: {e}"));
        assert!(residues, "{h}");
        assert_eq!(crate::helm_read::helm_of(&d).unwrap(), h);
    }
}
