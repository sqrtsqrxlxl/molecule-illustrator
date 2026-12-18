//! R14-4: Monomer Libraries preferences, the Monomer Manager and document
//! monomers. Every test works on its own thread's library and settings
//! (`crate::monomers::install`, `monomer_libs::set_test_settings`) and on
//! files in its own scratch folder.
use crate::biopoly::{self, BioDisplay};
use crate::commands::Cmd;
use crate::editor::{Editor, Tool};
use crate::model::Doc;
use crate::monomer_libs::{self as libs, LibrarySetting, Source};
use crate::monomer_manager::{self as mm, Draft};
use crate::monomers::PolymerType;
use crate::residue_lib;
use eframe::egui::Vec2 as V;
use std::path::PathBuf;

fn scratch(name: &str) -> PathBuf {
    let d = std::env::temp_dir().join(format!("bondpaper_r14_4_{name}_{}", std::process::id()));
    let _ = std::fs::remove_dir_all(&d);
    std::fs::create_dir_all(&d).unwrap();
    d
}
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
/// A drawn structure: `smiles` with each `[*:n]` drawn as an `Rn` label.
fn drawn(smiles: &str) -> Doc {
    let mut d = Doc::from_smiles(smiles).unwrap();
    for a in &mut d.atoms {
        if a.e == "*" && a.map > 0 {
            a.e = format!("R{}", a.map);
            a.map = 0
        }
    }
    d
}
/// Only the built-in set (and the empty document library) in use.
fn clear() {
    libs::reset_test_state();
}
/// An editor whose drawing is `d`, all selected.
fn selecting(d: Doc) -> Editor {
    let mut e = Editor { doc: d, ..Default::default() };
    e.selection.atoms = (0..e.doc.atoms.len()).collect();
    e
}
/// Makes the user library "Peptide extras" in `dir` and the monomer
/// `symbol` from `smiles` (R labels) in it, through the Manager.
fn make_monomer(dir: &std::path::Path, symbol: &str, smiles: &str) -> PathBuf {
    let path = mm::create_library_in(dir, "Peptide extras").unwrap();
    let mut e = selecting(drawn(smiles));
    e.monomer_from_selection().unwrap();
    e.monomer_manager.draft.symbol = symbol.into();
    e.monomer_manager.draft.name = format!("{symbol} (test)");
    e.monomer_manager.draft.natural = "A".into();
    let msg = e.monomer_manager_save().unwrap();
    assert!(msg.contains(symbol), "{msg}");
    path
}

const IVA: &str = "[*:1]NC(C)(CC)C(=O)[*:2]";

/// The acceptance case: a monomer made from a drawn Aib-like structure with
/// R1/R2 is placeable, contractable, copies as HELM with its symbol,
/// survives save and reopen (CDXML, CDX, .bond) with the user library
/// gone, and its library file reads back and writes out the same.
#[test]
fn a_drawn_aib_like_monomer_is_a_residue_everywhere() {
    clear();
    let dir = scratch("ac");
    // The Manager reads R1/R2 and gives R2 (on the carbonyl) an OH cap.
    let c = mm::capture(&drawn(IVA), &(0..9).collect::<Vec<_>>()).unwrap();
    assert_eq!(c.default_caps(), vec![(1, "H".to_string()), (2, "O".to_string())]);
    let path = make_monomer(&dir, "BpIva", IVA);
    let lib = crate::monomers::global();
    let m = lib.find(PolymerType::Peptide, "BpIva").expect("in the editor's library");
    assert_eq!(m.origin, "Peptide extras");
    assert_eq!(m.caps, vec![(1, "H".to_string()), (2, "O".to_string())]);
    // Free isovaline: C5H11NO2.
    assert_eq!(m.build().unwrap().doc.analyze().formula(), "C5H11NO2");
    assert_eq!(residue_lib::label_of(m, lib).as_deref(), Some("BpIva"));
    assert!(biopoly::drawable(m));

    // Placeable: the Monomer tool puts the residue down.
    let mut e = Editor::default();
    e.bio.monomer = "BpIva".into();
    e.bio.set = 0;
    assert_eq!(e.bio.label().as_deref(), Some("BpIva"));
    e.tool = Tool::Monomer;
    let mut d = Doc::default();
    biopoly::gesture(&e, &mut d, V::new(100., 100.));
    assert!(d.atoms.iter().any(|a| a.e == "BpIva"));

    // Copies as HELM with its symbol, alone and in a chain.
    let one = Editor { doc: chain(&["BpIva"]), ..Default::default() };
    assert_eq!(one.copy_as_text(Cmd::CopyHelm).unwrap(), "PEPTIDE1{[BpIva]}$$$$V2.0");
    let helm = "PEPTIDE1{A.[BpIva].G}$$$$V2.0";
    let mut e = Editor { doc: chain(&["Ala", "BpIva", "Gly"]), ..Default::default() };
    assert_eq!(e.copy_as_text(Cmd::CopyHelm).unwrap(), helm);
    let full = crate::helm_build::structure(helm, crate::monomers::global()).unwrap();
    let want = formula(&full);
    assert_eq!(want, "C10H19N3O4");
    assert_eq!(formula(&e.doc), want);
    // Paste Special ▸ HELM gives the residues.
    let mut p = Editor::default();
    p.paste_text(Cmd::PasteHelm, helm).unwrap();
    assert_eq!(labels(&p.doc), ["Ala", "BpIva", "Gly"]);

    // Expand Residues, then Contract Residues gives the label back.
    let c = biopoly::chains(&e.doc)[0].clone();
    e.selection.atoms = vec![c.residues[1]];
    e.bio_expand();
    assert!(e.error.is_none(), "{:?}", e.error);
    assert!(biopoly::chains(&e.doc).is_empty());
    assert_eq!(formula(&e.doc), want);
    assert_eq!(e.copy_as_text(Cmd::CopyHelm).unwrap(), helm);
    e.selection = Default::default();
    e.bio_contract();
    assert!(e.error.is_none(), "{:?}", e.error);
    assert_eq!(labels(&e.doc), ["Ala", "BpIva", "Gly"]);
    assert_eq!(e.copy_as_text(Cmd::CopyHelm).unwrap(), helm);

    // The document carries the monomer.
    let carried = libs::carried(&e.doc);
    assert_eq!(carried.len(), 1);
    assert_eq!(carried[0].symbol, "BpIva");
    let files: Vec<(&str, Vec<u8>)> = ["cdxml", "cdx", "bond"].iter().map(|&x| (x, crate::savefmt::encode(&e.doc, x, true, "").unwrap())).collect();
    // (R15-2: on the residue node in ChemDraw 23's monomer form, fixture
    // 41b_user_monomer, in place of the private root attribute.)
    let xml = String::from_utf8_lossy(&files[0].1).to_string();
    assert!(!xml.contains("BondpaperMonomers") && xml.contains(r#"NodeType="Monomer""#) && xml.contains(r#"Name="monomerSymbol" Value="BpIva""#), "{xml}");

    // The saved library re-reads and writes out the same.
    let text = std::fs::read_to_string(&path).unwrap();
    let entries = libs::read_file(&path).unwrap();
    assert_eq!(entries.len(), 1);
    assert_eq!(libs::file_text(&entries).unwrap(), text);
    assert_eq!(libs::parse_entries(&libs::file_text(&entries).unwrap()).unwrap(), entries);
    for key in ["\"symbol\": \"BpIva\"", "\"polymerType\": \"PEPTIDE\"", "\"monomerType\": \"Backbone\"", "\"naturalAnalog\": \"A\"", "\"capGroupName\": \"OH\"", "\"label\": \"R2\"", "M  RGP", "\"createDate\""] {
        assert!(text.contains(key), "{key} in {text}");
    }

    // Without the user library the label means nothing …
    clear();
    assert!(residue_lib::monomer_of("BpIva").is_none());
    // … until a document that carries it is opened.
    for (ext, bytes) in &files {
        clear();
        let r = if *ext == "cdx" { Doc::from_cdx(bytes).unwrap() } else { Doc::parse(&String::from_utf8_lossy(bytes), ext).unwrap() };
        assert_eq!(labels(&r), ["Ala", "BpIva", "Gly"], "{ext}");
        assert_eq!(formula(&r), want, "{ext}");
        assert_eq!(biopoly::helm_of(&r).unwrap(), helm, "{ext}");
        assert_eq!(r.monomers.len(), 1, "{ext}");
        let m = residue_lib::monomer_of("BpIva").expect("registered");
        assert_eq!(m.origin, "Document");
        // Saved again, it still carries the definition.
        assert_eq!(libs::carried(&r), r.monomers, "{ext}");
    }
    clear();
    let _ = std::fs::remove_dir_all(dir);
}

/// Edit saves a new version; Deprecate leaves the entry in the file but
/// out of the library; Activate brings it back. The Manager lists the
/// deprecated entry.
#[test]
fn edit_deprecate_and_activate_a_user_monomer() {
    clear();
    let dir = scratch("edit");
    let path = make_monomer(&dir, "BpCpg", "[*:1]NC1(CC1)C(=O)[*:2]");
    let first = libs::read_file(&path).unwrap().remove(0);
    assert_eq!(first.version, None);
    // Edit: a new name and the N-methyl form, saved as version 2.
    let mut d = Draft::of_entry(&first);
    assert_eq!(d.caps, vec![(1, "H".to_string()), (2, "O".to_string())]);
    d.name = "Cyclopropylglycine-like, N-methyl".into();
    d.smiles = "CN([H:1])C1(CC1)C([OH:2])=O".into();
    let e2 = mm::new_version(&path, "PEPTIDE", "BpCpg", &d).unwrap();
    assert_eq!(e2.version, Some(2));
    assert_eq!(e2.id, first.id);
    assert_eq!(e2.created, first.created);
    libs::reload();
    let m = crate::monomers::global().find(PolymerType::Peptide, "BpCpg").unwrap();
    assert_eq!(m.name, "Cyclopropylglycine-like, N-methyl");
    assert_eq!(m.build().unwrap().doc.analyze().formula(), "C5H9NO2");
    // Deprecate.
    mm::set_deprecated(&path, "PEPTIDE", "BpCpg", true).unwrap();
    libs::reload();
    assert!(crate::monomers::global().find(PolymerType::Peptide, "BpCpg").is_none());
    assert!(residue_lib::monomer_of("BpCpg").is_none());
    let rows = mm::rows();
    let r = rows.iter().find(|r| r.symbol == "BpCpg").expect("listed");
    assert!(r.deprecated && r.user.as_deref() == Some(path.as_path()));
    let f = mm::Filter { text: "cpg".into(), ..Default::default() };
    assert!(!rows.iter().any(|r| f.keeps(r)), "deprecated entries are hidden by default");
    let f = mm::Filter { text: "cpg".into(), deprecated: true, ..Default::default() };
    assert_eq!(rows.iter().filter(|r| f.keeps(r)).count(), 1);
    // A new monomer with the symbol of a deprecated one may be added; the
    // old one cannot then be activated.
    mm::set_deprecated(&path, "PEPTIDE", "BpCpg", false).unwrap();
    libs::reload();
    assert!(crate::monomers::global().find(PolymerType::Peptide, "BpCpg").is_some());
    // Adding it twice is refused.
    assert!(mm::add(&path, &d).unwrap_err().contains("already"));
    clear();
    let _ = std::fs::remove_dir_all(dir);
}

/// Library order decides which definition of a symbol is used; a library
/// switched off is not read; the settings survive the preferences file.
#[test]
fn library_order_and_switches() {
    clear();
    let dir = scratch("order");
    let a = dir.join("a.json");
    let b = dir.join("b.json");
    let entry = |smiles: &str, name: &str| {
        let d = Draft {
            symbol: "BpX".into(),
            name: name.into(),
            smiles: smiles.into(),
            caps: vec![(1, "H".into()), (2, "O".into())],
            ..Default::default()
        };
        d.entry(None, 1).unwrap()
    };
    libs::write_file(&a, &[entry("[*:1]NCC(=O)[*:2]", "from a")]).unwrap();
    libs::write_file(&b, &[entry("[*:1]NCCC(=O)[*:2]", "from b")]).unwrap();
    let mut v = vec![
        LibrarySetting::new("Bondpaper natural set", Source::BuiltIn),
        LibrarySetting::new("A", Source::User(a.clone())),
        LibrarySetting::new("B", Source::File(b.clone())),
        LibrarySetting::new("Document", Source::Document),
    ];
    let lib = libs::save_settings(v.clone());
    assert_eq!(lib.find(PolymerType::Peptide, "BpX").unwrap().name, "from a");
    assert_eq!(libs::counts(lib).get("B"), Some(&1));
    // B before A.
    v.swap(1, 2);
    let lib = libs::save_settings(v.clone());
    assert_eq!(lib.find(PolymerType::Peptide, "BpX").unwrap().name, "from b");
    assert_eq!(residue_lib::monomer_of("BpX").unwrap().name, "from b");
    // B switched off.
    v[1].enabled = false;
    let lib = libs::save_settings(v.clone());
    assert_eq!(lib.find(PolymerType::Peptide, "BpX").unwrap().name, "from a");
    // The built-in set switched off: no Ala.
    v[0].enabled = false;
    let lib = libs::save_settings(v.clone());
    assert!(lib.find(PolymerType::Peptide, "A").is_none());
    // The rows that must be there come back; a removed user library stays
    // out.
    let shown = libs::settings();
    assert_eq!(shown.len(), 4);
    libs::set_test_settings(vec![LibrarySetting::new("B", Source::File(b.clone()))]);
    let shown = libs::settings();
    assert_eq!(shown.iter().map(|s| s.source.kind()).collect::<Vec<_>>(), ["Built-in", "File (read only)", "Document"]);
    // Saved in the preferences; old preference files load without them.
    let p = crate::prefs::Prefs { monomer_libraries: v.clone(), ..Default::default() };
    let back: crate::prefs::Prefs = serde_json::from_str(&serde_json::to_string(&p).unwrap()).unwrap();
    assert_eq!(back.monomer_libraries, v);
    let old: crate::prefs::Prefs = serde_json::from_str(r#"{"hover_px": 6.0}"#).unwrap();
    assert!(old.monomer_libraries.is_empty());
    // A missing library file is reported, not fatal.
    let lib = libs::compose_from(&[LibrarySetting::new("Gone", Source::File(dir.join("gone.json")))], &[]);
    assert_eq!(lib.sources, vec![("Gone".to_string(), 0)]);
    assert_eq!(libs::unique_name(&v, "A"), "A 2");
    clear();
    let _ = std::fs::remove_dir_all(dir);
}

/// Fields Bondpaper does not know are kept; a file in ChemDraw's layout
/// (mapped caps, `deprecated`, `version`) writes out unchanged.
#[test]
fn a_pistoia_shaped_file_writes_out_unchanged() {
    let text = r#"[
  {
    "id": 7,
    "name": "Test residue",
    "naturalAnalog": "G",
    "polymerType": "PEPTIDE",
    "monomerType": "Backbone",
    "createDate": "Mon Jan 05 10:00:00 UTC 2026",
    "symbol": "BpT",
    "smiles": "C(N[H:1])C([OH:2])=O",
    "author": "Someone",
    "version": 3,
    "deprecated": true,
    "topologyType": "alpha",
    "stereoType": "l",
    "rgroups": [
      {
        "alternateId": "R1-H",
        "id": 0,
        "label": "R1",
        "capGroupSMILES": "[*:1][H]",
        "capGroupName": "H",
        "note": "kept"
      },
      {
        "alternateId": "R2-OH",
        "id": 0,
        "label": "R2",
        "capGroupSMILES": "O[*:2]",
        "capGroupName": "OH"
      }
    ],
    "comment": {
      "a": 1
    }
  }
]"#;
    let e = libs::parse_entries(text).unwrap();
    assert_eq!(libs::file_text(&e).unwrap(), text);
    assert!(e[0].is_deprecated());
    assert!(e[0].monomer("x").unwrap().is_none(), "deprecated entries are not loaded");
    // An object with a monomer list reads too; garbage does not.
    assert_eq!(libs::parse_entries(&format!("{{\"monomers\": {text}}}")).unwrap(), e);
    assert!(libs::parse_entries("{\"x\": 1}").is_err());
    assert!(libs::parse_entries("").unwrap().is_empty());
}

/// What the Manager refuses when making a monomer.
#[test]
fn making_a_monomer_from_a_structure_checks_its_points() {
    let all = |d: &Doc| (0..d.atoms.len()).collect::<Vec<_>>();
    let none = drawn("NCC(=O)O");
    assert!(mm::capture(&none, &all(&none)).unwrap_err().contains("attachment points"));
    assert!(mm::capture(&none, &[]).unwrap_err().contains("Select"));
    let twice = drawn("[*:1]NCC(=O)[*:1]");
    assert!(mm::capture(&twice, &all(&twice)).unwrap_err().contains("twice"));
    // `*` atoms without numbers take the next free ones.
    let stars = Doc::from_smiles("*NCC(=O)*").unwrap();
    let c = mm::capture(&stars, &all(&stars)).unwrap();
    assert_eq!(c.points.iter().map(|p| p.0).collect::<Vec<_>>(), [1, 2]);
    // A symbol that is an element or has spaces is refused.
    let mut d = Draft::from_captured(&c).unwrap();
    d.symbol = "Bp Gly".into();
    assert!(d.monomer().is_err());
    d.symbol = "BpG".into();
    d.natural = "GG".into();
    assert!(d.monomer().is_err());
    d.natural = "G".into();
    let m = d.monomer().unwrap();
    assert_eq!(m.build().unwrap().doc.analyze().formula(), "C2H5NO2");
    // A three-point monomer: the third cap from the chemistry (thiol H).
    let cys = drawn("[*:1]NC(CS[*:3])C(=O)[*:2]");
    let c = mm::capture(&cys, &all(&cys)).unwrap();
    assert_eq!(c.default_caps(), vec![(1, "H".into()), (2, "O".into()), (3, "H".into())]);
}

/// A document's monomer that the library defines otherwise is reported;
/// the library's definition is used.
#[test]
fn a_conflicting_document_monomer_is_reported() {
    clear();
    let d = Draft {
        symbol: "Aib".into(),
        smiles: "[*:1]NCCC(=O)[*:2]".into(),
        caps: vec![(1, "H".into()), (2, "O".into())],
        ..Default::default()
    };
    let e = d.entry(None, 1).unwrap();
    let notes = libs::register(&[e]);
    assert_eq!(notes.len(), 1, "{notes:?}");
    assert_eq!(residue_lib::monomer_of("Aib").unwrap().origin, "built-in");
    // The built-in definition itself is not a conflict.
    let same = libs::entry_of(crate::monomers::global().find(PolymerType::Peptide, "Aib").unwrap());
    assert!(libs::register(&[same]).is_empty());
    // Built-in residues are never carried.
    assert!(libs::carried(&chain(&["Ala", "Aib", "D-Ala"])).is_empty());
    clear();
}

/// Substructure filter of the Manager's list.
#[test]
fn manager_substructure_and_text_filters() {
    clear();
    let rows = mm::rows();
    assert!(rows.len() >= 40);
    // A quaternary α-carbon: Aib only among the built-in peptides.
    let hits = mm::substructure(&rows, "NC(C)(C)C(=O)O").unwrap();
    let found: Vec<&str> = rows.iter().zip(&hits).filter(|x| *x.1 && x.0.polymer == PolymerType::Peptide).map(|x| x.0.symbol.as_str()).collect();
    assert_eq!(found, ["Aib"]);
    assert!(mm::substructure(&rows, "((").is_err());
    let f = mm::Filter { polymer: Some(PolymerType::Rna), natural: "A".into(), ..Default::default() };
    let rna: Vec<&str> = rows.iter().filter(|r| f.keeps(r)).map(|r| r.symbol.as_str()).collect();
    assert_eq!(rna, ["A"]);
}

/// The window and the menu: the command opens the Manager, the Biopolymer
/// menu lists it, the preferences page and the window draw.
#[test]
fn manager_command_menu_and_windows_draw() {
    clear();
    let mut e = Editor::default();
    assert!(e.enabled(Cmd::MonomerManager));
    let items = crate::menus::menu_layout(&e, crate::commands::Menu::Structure);
    assert!(crate::menus::flat_cmds(&items).contains(&Cmd::MonomerManager));
    e.exec(Cmd::MonomerManager, &eframe::egui::Context::default());
    assert!(e.monomer_manager.open);
    e.cmds.prefs_open = true;
    e.cmds.prefs_page = crate::prefs::Page::Monomers;
    let ctx = eframe::egui::Context::default();
    for _ in 0..2 {
        let _ = ctx.run(Default::default(), |ctx| {
            e.monomer_manager_ui(ctx);
            e.prefs_ui(ctx);
        });
    }
    assert!(e.monomer_manager.open);
    clear();
}

/// Files for the lead's ChemDraw check (ignored; `BONDPAPER_CHECK_DIR`):
/// `r14_user_monomers.json` (a user library made by the Manager: load it
/// in ChemDraw's Monomer Libraries) and `r14_user_monomer.cdxml/.cdx`
/// (H-Ala-BpIva-Gly-OH with the carried definition: ChemDraw should show
/// the residue and give C10H19N3O4).
#[test]
#[ignore]
fn write_r14_4_check_files() {
    clear();
    let out = std::env::var("BONDPAPER_CHECK_DIR").map(PathBuf::from).unwrap_or_else(|_| std::env::temp_dir());
    std::fs::create_dir_all(&out).unwrap();
    let dir = scratch("check");
    let path = make_monomer(&dir, "BpIva", IVA);
    std::fs::copy(&path, out.join("r14_user_monomers.json")).unwrap();
    let d = chain(&["Ala", "BpIva", "Gly"]);
    std::fs::write(out.join("r14_user_monomer.cdxml"), crate::savefmt::encode(&d, "cdxml", true, "").unwrap()).unwrap();
    std::fs::write(out.join("r14_user_monomer.cdx"), crate::savefmt::encode(&d, "cdx", true, "").unwrap()).unwrap();
    println!("{}", std::fs::read_to_string(&path).unwrap());
    clear();
}

/// With the installed ChemDraw libraries (read at run time, skipped when
/// ChemDraw is not installed): the composed library in the default order
/// holds what the round-13 loader read, a user monomer joins it, and the
/// recognition index is rebuilt for the new library.
#[test]
fn installed_libraries_in_the_settings_order() {
    let dirs = crate::monomers::chemdraw_dirs();
    if dirs.is_empty() {
        return;
    }
    clear();
    let mut old = crate::monomers::Library::built_in();
    for d in &dirs {
        old.load_dir(d);
    }
    let mut files: Vec<PathBuf> = std::fs::read_dir(&dirs[0]).unwrap().flatten().map(|e| e.path()).filter(|p| p.extension().is_some_and(|x| x == "json")).collect();
    let rank = |p: &PathBuf| {
        let n = p.file_name().unwrap().to_string_lossy().to_lowercase();
        (["natural", "pistoia", "signals"].iter().position(|k| n.starts_with(k)).unwrap_or(if n.starts_with("user") { 4 } else { 3 }), n)
    };
    files.sort_by_key(rank);
    let dir = scratch("installed");
    let user = dir.join("user.json");
    let mut v = vec![LibrarySetting::new("Bondpaper natural set", Source::BuiltIn)];
    for f in &files {
        v.push(LibrarySetting::new(&f.file_name().unwrap().to_string_lossy(), Source::File(f.clone())));
    }
    v.push(LibrarySetting::new("Mine", Source::User(user.clone())));
    v.push(LibrarySetting::new("Document", Source::Document));
    let t = std::time::Instant::now();
    let lib = libs::save_settings(v.clone());
    let syms = |l: &crate::monomers::Library| l.monomers.iter().map(|m| (m.polymer, m.symbol.clone())).collect::<Vec<_>>();
    assert_eq!(syms(lib), syms(&old));
    let helm = "PEPTIDE1{A.[Aib].G}$$$$V2.0";
    assert_eq!(biopoly::helm_of(&chain(&["Ala", "Aib", "Gly"])).unwrap(), helm);
    let first = t.elapsed();
    // A user monomer added to the end of the list. (Isovaline itself is
    // in the installed Signals library as `Iva`, which comes first and is
    // what Copy As HELM then writes; this one has no installed twin.)
    let mut e = selecting(drawn("[*:1]NC(C)(CCF)C(=O)[*:2]"));
    e.monomer_from_selection().unwrap();
    e.monomer_manager.draft.symbol = "BpIva".into();
    let added = mm::add(&user, &e.monomer_manager.draft).unwrap();
    assert_eq!(added.symbol, "BpIva");
    let t = std::time::Instant::now();
    libs::reload();
    assert_eq!(biopoly::helm_of(&chain(&["Ala", "BpIva", "Gly"])).unwrap(), "PEPTIDE1{A.[BpIva].G}$$$$V2.0");
    println!("library + index with the installed files: first {first:?}, after adding a monomer {:?}", t.elapsed());
    clear();
    let _ = std::fs::remove_dir_all(dir);
}
