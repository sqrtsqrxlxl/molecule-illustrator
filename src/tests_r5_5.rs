//! R5-5: ChemDraw style sheet and template import, Curves toolbar,
//! template strips, Large theme, Document Properties, Getting Started and
//! the welcome panel.
use crate::{
    commands::{Cmd, Menu},
    docprops::{problems, valid_date, DocProperty, PropRule, PropType},
    editor::{Editor, Tool},
    menus::{flat_acts, flat_cmds, menu_layout, submenu, Act},
    migrate::{self, MAct},
    model::{Doc, L},
    prefs::Prefs,
    toolbars::Toolbar,
};
use eframe::egui::{Context, OutputCommand};
use std::path::PathBuf;

fn scratch(tag: &str) -> PathBuf {
    let d = std::env::temp_dir().join(format!("bondpaper-r55-{tag}-{}-{}", std::process::id(), crate::prefs::new_slot()));
    let _ = std::fs::remove_dir_all(&d);
    std::fs::create_dir_all(&d).unwrap();
    d
}

/// A synthetic ChemDraw style sheet with the ACS Document 1996 values
/// (features.md §10): 14.4 pt bonds, 0.6 pt lines, 2 pt bold, 2.5 pt
/// hashes, 18 % spacing, 1.6 pt margin, Arial 10 pt labels.
const ACS_CDXML: &str = r#"<?xml version="1.0" encoding="UTF-8"?><CDXML BondLength="14.4" LineWidth="0.6" BoldWidth="2" HashSpacing="2.5" MarginWidth="1.6" BondSpacing="18" ChainAngle="120" LabelFont="3" LabelSize="10" LabelFace="96" CaptionFont="4" CaptionSize="10" CaptionFace="0"><fonttable><font id="3" charset="iso-8859-1" name="Arial"/><font id="4" charset="iso-8859-1" name="Times New Roman"/></fonttable><colortable><color r="1" g="1" b="1"/><color r="0" g="0" b="0"/><color r="1" g="0" b="0"/></colortable></CDXML>"#;

#[test]
fn acs_style_sheet_imports_with_its_values() {
    let cds = crate::cdx::from_cdxml(ACS_CDXML).unwrap();
    for bytes in [cds.clone(), ACS_CDXML.as_bytes().to_vec()] {
        let sheet = migrate::style_sheet("ACS Document 1996", &bytes).unwrap();
        let s = sheet.style;
        assert!((L * s.scale - 14.4).abs() < 1e-3, "bond {}", L * s.scale);
        assert!((s.stroke * s.scale - 0.6).abs() < 1e-3, "line {}", s.stroke * s.scale);
        assert!((s.bold * s.scale - 2.).abs() < 1e-3);
        assert!((s.hash * s.scale - 2.5).abs() < 1e-3);
        assert!((s.margin_width * s.scale - 1.6).abs() < 1e-3);
        assert!((s.label * s.scale - 10.).abs() < 1e-3, "label {}", s.label * s.scale);
        assert_eq!(sheet.settings.label_font.as_deref(), Some("Arial"));
        assert_eq!(sheet.settings.caption_font.as_deref(), Some("Times New Roman"));
        assert!(!sheet.settings.label_bold && !sheet.settings.label_italic);
        assert_eq!(sheet.palette, vec![[255, 0, 0]]);
    }
    // The file's name becomes the sheet's name; applying it rescales the
    // drawing to 14.4 pt bonds.
    let dir = scratch("cds");
    let file = dir.join("ACS Document 1996.cds");
    std::fs::write(&file, &cds).unwrap();
    let styles = dir.join("styles");
    assert_eq!(migrate::import_style_sheet_in(&styles, &file).unwrap(), "ACS Document 1996");
    let list = crate::stylesheets::list_in(&styles);
    assert_eq!(list.len(), 1);
    assert_eq!(list[0].0, "ACS Document 1996");
    let sheet = crate::stylesheets::StyleSheet::load(&list[0].1).unwrap();
    let mut d = Doc::from_smiles("CCO").unwrap();
    crate::stylesheets::apply(&mut d, &sheet);
    assert!((crate::docstyle::mean_bond_pt(&d).unwrap() - 14.4).abs() < 0.01);
    assert_eq!(d.doc_settings.label_font.as_deref(), Some("Arial"));
    // Not a ChemDraw document.
    assert!(migrate::style_sheet("x", b"hello").is_err());
    assert!(migrate::style_sheet("x", b"VjCD0100").is_err());
    let _ = std::fs::remove_dir_all(&dir);
}

/// One page: ethane, cyclopropane, and a group of two fragments with a
/// caption (sodium acetate).
pub const TEMPLATE_CDXML: &str = r#"<?xml version="1.0" encoding="UTF-8"?><CDXML BondLength="14.4"><fonttable><font id="3" charset="iso-8859-1" name="Arial"/></fonttable><page id="1"><fragment id="10"><n id="11" p="0 0"/><n id="12" p="14.4 0"/><b id="13" B="11" E="12"/></fragment><fragment id="20"><n id="21" p="100 0"/><n id="22" p="114.4 0"/><n id="23" p="107.2 12.5"/><b id="24" B="21" E="22"/><b id="25" B="22" E="23"/><b id="26" B="23" E="21"/></fragment><group id="30"><fragment id="31"><n id="32" p="200 0" Element="11" Charge="1"/></fragment><fragment id="33"><n id="34" p="220 0"/><n id="35" p="234.4 0"/><n id="36" p="241.6 -12.5" Element="8"/><n id="37" p="241.6 12.5" Element="8" Charge="-1"/><b id="38" B="34" E="35"/><b id="39" B="35" E="36" Order="2"/><b id="41" B="35" E="37"/></fragment><t id="40" p="210 30"><s font="3" size="10" face="0">Sodium acetate</s></t></group></page></CDXML>"#;

/// The template page as a document (also used by the random sessions).
pub fn template_doc() -> Doc {
    Doc::parse(TEMPLATE_CDXML, "cdxml").unwrap()
}

#[test]
fn template_palette_with_n_structures_gives_n_templates() {
    let ctp = crate::cdx::from_cdxml(TEMPLATE_CDXML).unwrap();
    let list = migrate::templates("Rings", &ctp).unwrap();
    let names: Vec<&str> = list.iter().map(|t| t.0.as_str()).collect();
    assert_eq!(names, ["Rings 1", "Rings 2", "Sodium acetate"]);
    assert_eq!(list[0].1.atoms.len(), 2);
    assert_eq!(list[1].1.bonds.len(), 3);
    // The grouped salt is one template with both ions and no caption.
    assert_eq!(list[2].1.atoms.len(), 5);
    assert!(list[2].1.notes.is_empty());
    // Templates are centred and drawn at the standard bond length.
    for (_, t) in &list {
        let (lo, hi) = t.bounds();
        assert!(((lo + hi) * 0.5).length() < 1e-3);
        let b = &t.bonds[0];
        assert!(((t.atoms[b.0].p - t.atoms[b.1].p).length() - L).abs() < 0.5);
    }
    // Two pages: every page's structures, numbered on.
    let two = TEMPLATE_CDXML.replace("</page>", "</page><page id=\"90\"><fragment id=\"91\"><n id=\"92\" p=\"0 0\" Element=\"7\"/><n id=\"93\" p=\"14.4 0\"/><b id=\"94\" B=\"92\" E=\"93\"/></fragment></page>");
    let list = migrate::templates("Rings", two.as_bytes()).unwrap();
    assert_eq!(list.len(), 4);
    assert_eq!(list[3].0, "Rings 3");
    // Duplicate captions get unique names.
    let dup = TEMPLATE_CDXML.replace("<fragment id=\"20\">", "<group id=\"80\"><t id=\"81\" p=\"100 30\"><s font=\"3\" size=\"10\" face=\"0\">sodium ACETATE</s></t><fragment id=\"20\">").replace("<b id=\"26\" B=\"23\" E=\"21\"/></fragment>", "<b id=\"26\" B=\"23\" E=\"21\"/></fragment></group>");
    let list = migrate::templates("Rings", dup.as_bytes()).unwrap();
    let names: Vec<&str> = list.iter().map(|t| t.0.as_str()).collect();
    assert_eq!(names, ["Rings 1", "sodium ACETATE", "Sodium acetate (2)"]);
    assert!(migrate::templates("Empty", br#"<CDXML><page id="1"/></CDXML>"#).is_err());
}

#[test]
fn imported_set_is_a_library_set_and_a_strip() {
    let dir = scratch("sets");
    migrate::TEST_SETS.with(|c| *c.borrow_mut() = Some(dir.join("template sets")));
    let file = dir.join("My Rings.ctp");
    std::fs::write(&file, crate::cdx::from_cdxml(TEMPLATE_CDXML).unwrap()).unwrap();
    let sets_dir = migrate::sets_dir().unwrap();
    assert_eq!(migrate::import_templates_in(&sets_dir, &file).unwrap(), ("My Rings".to_string(), 3));
    // Importing again replaces the set.
    assert_eq!(migrate::import_templates_in(&sets_dir, &file).unwrap().1, 3);
    let sets = migrate::sets();
    assert_eq!(sets.len(), 1);
    assert_eq!(sets[0].0, "My Rings");
    assert_eq!(sets[0].1.len(), 3);
    assert!(migrate::strip_names().contains(&"My Rings".to_string()));
    let first_builtin = crate::templates::palettes()[0].0;
    assert_eq!(migrate::strip_names()[0], first_builtin);
    assert_eq!(migrate::set_entries("My Rings").unwrap().len(), 3);
    assert!(migrate::set_entries("No such set").is_none());
    // A strip click makes the template active; the Template tool places it.
    let (name, t) = migrate::set_entries("My Rings").unwrap()[1].clone();
    let mut e = Editor::default();
    e.choose_template(name.clone(), t);
    assert!(e.tool == Tool::Template);
    assert_eq!(e.library.name, name);
    let (d, _) = e.gesture(Tool::Template, emath::vec2(50., 50.), emath::vec2(50., 50.), false);
    assert_eq!(d.atoms.len(), 3);
    assert_eq!(d.bonds.len(), 3);
    // View ▸ Templates lists built-in and imported sets with check marks.
    let mut list = vec![];
    migrate::toggle_strip(&mut list, "My Rings");
    assert_eq!(list, ["My Rings"]);
    let prefs = Prefs { template_strips: list.clone(), ..Default::default() };
    let view = crate::prefs::with_test(prefs, || menu_layout(&e, Menu::View));
    let strips = flat_acts(submenu(&view, "Templates").unwrap());
    assert!(strips.iter().any(|a| a.0 == first_builtin));
    let mine = strips.iter().find(|a| a.0 == "My Rings").unwrap();
    assert_eq!(mine.1, Act::Migrate(MAct::Strip("My Rings".into())));
    migrate::toggle_strip(&mut list, "My Rings");
    assert!(list.is_empty());
    // The strip and the library window draw without panicking.
    let ctx = Context::default();
    let prefs = Prefs { template_strips: vec!["My Rings".into(), first_builtin.into()], ..Default::default() };
    crate::prefs::with_test(prefs, || {
        let _ = ctx.run(Default::default(), |c| {
            e.template_strips_ui(c);
            e.library.open = true;
            e.library_ui(c);
        });
    });
    migrate::TEST_SETS.with(|c| *c.borrow_mut() = None);
    let _ = std::fs::remove_dir_all(&dir);
}

#[test]
fn chemdraw_items_folder_lists_style_sheets_and_templates() {
    let dir = scratch("items");
    std::fs::create_dir_all(dir.join("Templates")).unwrap();
    for f in ["ACS.cds", "notes.txt", "Templates/Rings.ctp", "Templates/Aromatics.CTR", "x.cdx"] {
        std::fs::write(dir.join(f), b"x").unwrap();
    }
    let names: Vec<String> = migrate::items_in(&dir)
        .iter()
        .map(|p| p.file_name().unwrap().to_string_lossy().into_owned())
        .collect();
    // R6-1: a .ctr is ChemDraw's toolbar resource, not a template
    // document; the .ctp beside it is offered instead.
    assert_eq!(names, ["ACS.cds", "Rings.ctp"]);
    let e = Editor::default();
    let prefs = Prefs { chemdraw_items_dir: Some(dir.clone()), ..Default::default() };
    let file = crate::prefs::with_test(prefs, || menu_layout(&e, Menu::File));
    let items = submenu(&file, "ChemDraw Items").unwrap();
    assert!(flat_cmds(items).contains(&Cmd::ImportStyleSheet) && flat_cmds(items).contains(&Cmd::ImportTemplates));
    let acts = flat_acts(items);
    assert!(acts.iter().any(|a| a.0 == "Style sheet: ACS.cds" && a.1 == Act::Migrate(MAct::Import(dir.join("ACS.cds")))));
    assert!(acts.iter().any(|a| a.0 == "Templates: Rings.ctp"));
    // A broken item reports an error instead of importing.
    let mut e = Editor::default();
    e.import_item(&dir.join("notes.txt"), true);
    assert!(e.error.is_some());
    // Without a folder the submenu says where to set it.
    let file = menu_layout(&Editor::default(), Menu::File);
    assert!(flat_acts(submenu(&file, "ChemDraw Items").unwrap()).iter().any(|a| !a.2));
    assert!(flat_cmds(submenu(&file, "Style Sheets").unwrap()).contains(&Cmd::ImportStyleSheet));
    let _ = std::fs::remove_dir_all(&dir);
}

#[test]
fn curves_toolbar_strip() {
    let cmds: Vec<Cmd> = Toolbar::Curves.buttons().iter().map(|b| b.0).collect();
    assert_eq!(
        cmds,
        [
            Cmd::CurvePlain,
            Cmd::CurveClosed,
            Cmd::CurveDashed,
            Cmd::CurveBold,
            Cmd::CurveDoubled,
            Cmd::CurveFaded,
            Cmd::CurveShaded,
            Cmd::CurveFilled
        ]
    );
    for c in crate::menus::CURVE_STYLES {
        assert!(cmds.contains(&c));
    }
    assert_eq!(Toolbar::of(Cmd::ToolbarCurves), Some(Toolbar::Curves));
    let mut p = Prefs::default();
    assert!(!Toolbar::Curves.shown(&p));
    Toolbar::Curves.toggle(&mut p);
    assert!(p.toolbar_curves);
    let e = Editor::default();
    assert_eq!(crate::prefs::with_test(p, || e.checked(Cmd::ToolbarCurves)), Some(true));
    let view = menu_layout(&e, Menu::View);
    assert!(flat_cmds(submenu(&view, "Toolbars").unwrap()).contains(&Cmd::ToolbarCurves));
    // Old preference files without the key keep the strip hidden.
    let old: Prefs = serde_json::from_str(r#"{"toolbar_style": true}"#).unwrap();
    assert!(!old.toolbar_curves && old.toolbar_style);
}

#[test]
fn large_theme_scales_the_interface() {
    let p: Prefs = serde_json::from_str(r#"{"theme": "Large"}"#).unwrap();
    assert_eq!(p.theme, crate::welcome::Theme::Large);
    assert_eq!(Prefs::default().theme, crate::welcome::Theme::Normal);
    // The new scale takes effect from the next frame.
    let ctx = Context::default();
    let frame = |p: Prefs| {
        crate::prefs::with_test(p, || {
            let _ = ctx.run(Default::default(), crate::welcome::apply_theme);
        });
        let _ = ctx.run(Default::default(), |_| {});
        ctx.zoom_factor()
    };
    assert!((frame(p.clone()) - 1.25).abs() < 1e-6);
    // Unchanged preference: a user zoom (Ctrl+Plus) is left alone.
    ctx.set_zoom_factor(1.5);
    assert!((frame(p.clone()) - 1.5).abs() < 1e-6);
    assert!((frame(Prefs::default()) - 1.).abs() < 1e-6);
    // Persisted with the preferences.
    let dir = scratch("theme");
    p.save_to(&dir.join("prefs.json")).unwrap();
    assert_eq!(Prefs::load_from(&dir.join("prefs.json")).theme, crate::welcome::Theme::Large);
    let _ = std::fs::remove_dir_all(&dir);
}

fn props() -> Vec<DocProperty> {
    vec![
        // R10-4: ChemDraw's types and rules (was Text/Number/Date with a
        // Required flag).
        DocProperty::new("Notebook", PropType::String, "NB-12 p. 34", PropRule::Required),
        DocProperty::new("Yield", PropType::Decimal, "87.5", PropRule::Optional),
        DocProperty::new("Batch", PropType::WholeNumber, "12", PropRule::Required),
    ]
}

#[test]
fn document_properties_are_typed_and_exchanged() {
    assert!(valid_date("2024-02-29") && !valid_date("2026-02-29") && !valid_date("2026-13-01"));
    assert!(!valid_date("16.12.2026") && !valid_date("2026-1-01"));
    assert!(problems(&props()).is_empty());
    let mut bad = props();
    bad[0].value.clear();
    bad[1].value = "eighty".into();
    bad[2].value = "12.5".into();
    let p = problems(&bad);
    assert_eq!(p.len(), 3, "{p:?}");
    assert!(p[0].contains("Notebook") && p[0].contains("required"));
    // Optional and empty is fine.
    bad = props();
    bad[1].value.clear();
    assert!(problems(&bad).is_empty());
    // Duplicate names are refused.
    bad = props();
    bad[1].name = "notebook".into();
    assert!(!problems(&bad).is_empty());

    let mut d = Doc::from_smiles("CCO").unwrap();
    d.properties = props();
    // CDXML: ChemDraw's <DocumentProperties> after the page (R11-3; this
    // was Bondpaper's own <property> page children before).
    let xml = d.cdxml();
    assert!(xml.contains(r#"Name="Notebook" Rule="Required" Type="String">NB-12 p. 34</Property>"#), "{xml}");
    let page_end = xml.find("</page>").unwrap();
    assert!(xml.find("<DocumentProperties>").unwrap() > page_end);
    assert_eq!(Doc::parse(&xml, "cdxml").unwrap().properties, props());
    // CDX keeps them in ChemDraw's objects.
    assert_eq!(Doc::from_cdx(&d.to_cdx().unwrap()).unwrap().properties, props());
    // .bond keeps them; old files load without any.
    let json = serde_json::to_string(&d).unwrap();
    assert_eq!(Doc::parse(&json, "bond").unwrap().properties, props());
    assert!(Doc::parse(include_str!("../examples/steps.bond"), "bond").unwrap().properties.is_empty());
    assert!(!serde_json::to_string(&Doc::default()).unwrap().contains("properties"));
    // Hostile input is cleaned on load.
    let hostile = xml.replace("Name=\"Yield\"", "Name=\" &#9; \"");
    assert_eq!(Doc::parse(&hostile, "cdxml").unwrap().properties.len(), 2);
}

#[test]
fn save_asks_for_required_properties() {
    let ctx = Context::default();
    let dir = scratch("props");
    let path = dir.join("x.bond");
    std::fs::write(&path, serde_json::to_string(&Doc::from_smiles("CCO").unwrap()).unwrap()).unwrap();
    let mut e = Editor::default();
    e.load(path.clone()).unwrap();
    // Document Properties… opens the dialog; OK applies in one undo step.
    assert!(flat_cmds(&menu_layout(&e, Menu::File)).contains(&Cmd::DocumentProperties));
    e.exec(Cmd::DocumentProperties, &ctx);
    let mut draft = e.r55.props.take().expect("dialog");
    assert!(draft.save.is_none());
    let mut rows = props();
    rows[0].value.clear();
    draft.rows = rows;
    // A required property left empty keeps the dialog open.
    assert!(!e.finish_doc_properties(draft.clone()));
    assert!(e.r55.props.is_some());
    e.r55.props = None;
    // Accept with the empty required value set through the API, then Save.
    let mut rows = props();
    rows[0].value.clear();
    e.set_doc_properties(rows);
    assert_eq!(e.menu_text(Cmd::Undo), "Undo Document Properties");
    let before = std::fs::read_to_string(&path).unwrap();
    e.exec(Cmd::Save, &ctx);
    assert_eq!(std::fs::read_to_string(&path).unwrap(), before, "save waits");
    let mut draft = e.r55.props.take().expect("Save opens Document Properties");
    assert_eq!(draft.save, Some((false, None)));
    draft.rows[0].value = "NB-7".into();
    assert!(e.finish_doc_properties(draft));
    assert!(e.r55.props.is_none());
    let saved = Doc::parse(&std::fs::read_to_string(&path).unwrap(), "bond").unwrap();
    assert_eq!(saved.properties[0].value, "NB-7");
    assert_eq!(e.doc, e.saved);
    // The canvas menu's Document Properties… opens the same dialog.
    let canvas = crate::menus::context_layout(&e, crate::context_menu::Target::Canvas, emath::Vec2::ZERO);
    let a = flat_acts(&canvas).into_iter().find(|a| a.0 == "Document Properties…").unwrap();
    e.act(a.1, &ctx);
    assert_eq!(e.r55.props.as_ref().unwrap().rows, e.doc.properties);
    // The dialog draws, and blocks canvas hotkeys while open.
    assert!(e.dialog_open());
    let _ = ctx.run(Default::default(), |c| e.doc_properties_ui(c));
    assert!(e.r55.props.is_some());
    let _ = std::fs::remove_dir_all(&dir);
}

#[test]
fn getting_started_and_welcome() {
    let md = crate::welcome::getting_started_md();
    assert!(md.starts_with("## Getting started"), "{md}");
    assert!(md.contains("point at an atom and type"), "{md}");
    assert!(!md[3..].contains("\n## "), "one section only");
    let html = crate::shell::render_html("Getting Started", &md);
    assert!(html.contains("<h2>Getting started</h2>") && html.contains("<title>Getting Started</title>"));
    assert!(crate::shell::help_html().contains("<h2>Getting started</h2>"));
    let help = flat_cmds(&menu_layout(&Editor::default(), Menu::Help));
    assert_eq!(&help[..3], [Cmd::HelpContents, Cmd::GettingStarted, Cmd::Welcome]);
    let ctx = Context::default();
    let mut e = Editor::default();
    let out = ctx.run(Default::default(), |c| {
        assert!(e.exec(Cmd::GettingStarted, c));
    });
    assert!(out
        .platform_output
        .commands
        .iter()
        .any(|c| matches!(c, OutputCommand::OpenUrl(u) if u.url.starts_with("file:"))));
    assert!(std::env::temp_dir().join("Bondpaper Getting Started.html").exists());
    // Help ▸ Welcome Panel toggles the panel; it draws; Start drawing closes it.
    e.exec(Cmd::Welcome, &ctx);
    assert!(e.r55.welcome && e.checked(Cmd::Welcome) == Some(true));
    let _ = ctx.run(Default::default(), |c| e.welcome_ui(c));
    assert!(e.r55.welcome);
    e.welcome_act(crate::welcome::WelcomeAct::Shortcuts, &ctx);
    assert!(!e.r55.welcome && e.help);
    // Tests never initialise the preferences, so no welcome at startup.
    assert!(!crate::welcome::show_at_startup());
}
