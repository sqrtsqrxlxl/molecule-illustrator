//! R9-X: the rest of the R9-3 exchange (poster pages, header and footer
//! positions, trim marks, line-height fallbacks, label display,
//! perspective flags, plasmid marker offsets, linked caption positioning,
//! gel band values) and R9-5 page definitions (User Defined, Individual
//! Definition). The gated corpus test counts attribute values over every
//! CDXML ChemDraw installs (nothing is copied from those files); the
//! fixtures here are written by hand.
use crate::model::Doc;
use crate::pagedef::PageDef;
use std::collections::BTreeMap;
use std::path::{Path, PathBuf};

fn chemdraw_dir() -> Option<PathBuf> {
    let base = std::env::var_os("ProgramData").map(PathBuf::from).unwrap_or_else(|| PathBuf::from("C:/ProgramData"));
    let d = base.join("RevvitySignalsSoftware/ChemDrawApplications/ChemDraw");
    d.is_dir().then_some(d)
}
fn walk(dir: &Path, out: &mut Vec<PathBuf>) {
    for e in std::fs::read_dir(dir).into_iter().flatten().flatten() {
        let p = e.path();
        if p.is_dir() {
            walk(&p, out)
        } else if p.extension().is_some_and(|x| x.eq_ignore_ascii_case("cdxml")) {
            out.push(p)
        }
    }
}
fn via_cdxml(d: &Doc) -> Doc {
    Doc::parse(&d.cdxml(), "cdxml").unwrap()
}
fn via_cdx(d: &Doc) -> Doc {
    Doc::from_cdx(&d.to_cdx().unwrap()).unwrap()
}

/// The attributes R9-3 asks to carry, by element.
const ATTRS: &[(&str, &str)] = &[
    ("page", "DrawingSpace"),
    ("page", "PageOverlap"),
    ("page", "PrintTrimMarks"),
    ("page", "HeaderPosition"),
    ("page", "FooterPosition"),
    ("t", "CaptionLineHeight"),
    ("t", "LabelLineHeight"),
    ("n", "LabelDisplay"),
    ("n", "ShowPerspective"),
    ("b", "ShowPerspective"),
    ("plasmidmarker", "MarkerOffset"),
    ("plasmidmarker", "MarkerAngle"),
    ("chemicalproperty", "PositioningType"),
    ("gepband", "BandValue"),
    ("gepband", "ShowValue"),
];
/// Attributes Bondpaper writes from its own model (a drawing without the
/// kept ChemDraw source writes them too). Line heights are the caption's
/// line spacing, written as `LineHeight`.
fn modelled(tag: &str, name: &str) -> bool {
    !matches!(name, "CaptionLineHeight" | "LabelLineHeight" | "MarkerOffset" | "MarkerAngle") && tag != "t"
}

type Counts = BTreeMap<(&'static str, &'static str, String), usize>;
fn count(xml: &str) -> Counts {
    let x = roxmltree::Document::parse_with_options(xml, roxmltree::ParsingOptions { allow_dtd: true, nodes_limit: 4_000_000 }).unwrap();
    let mut out = Counts::new();
    // Not counted: shown CIP and enhanced-stereo descriptors, which are
    // Bondpaper's own perception (R7-1, written from the stereo model), and
    // the inner fragment of an abbreviation label, which Bondpaper writes
    // from its abbreviation table.
    let descriptor = |n: &roxmltree::Node| {
        n.parent_element().is_some_and(|p| p.has_tag_name("objecttag") && matches!(p.attribute("Name"), Some("stereo" | "enhancedstereo")))
            || n.ancestors().filter(|a| a.has_tag_name("n")).count() >= 2
    };
    for n in x.descendants().filter(|n| n.is_element() && !descriptor(n)) {
        for &(tag, name) in ATTRS {
            if n.has_tag_name(tag) {
                if let Some(v) = n.attribute(name) {
                    *out.entry((tag, name, v.trim().to_string())).or_default() += 1
                }
            }
        }
    }
    out
}
/// The entries where two counts differ.
fn diff(a: &Counts, b: &Counts) -> String {
    let mut keys: Vec<_> = a.keys().chain(b.keys()).collect();
    keys.sort();
    keys.dedup();
    keys.into_iter()
        .filter(|k| a.get(*k) != b.get(*k))
        .map(|k| format!("{}.{}={:?}: {} -> {}", k.0, k.1, k.2, a.get(k).unwrap_or(&0), b.get(k).unwrap_or(&0)))
        .collect::<Vec<_>>()
        .join(", ")
}
fn only(c: &Counts, keep: impl Fn(&str, &str) -> bool) -> Counts {
    c.iter().filter(|(k, _)| keep(k.0, k.1)).map(|(k, v)| (k.clone(), *v)).collect()
}

#[test]
fn corpus_r9_3_attribute_values_survive_cdxml_and_cdx() {
    let Some(dir) = chemdraw_dir() else { return };
    let mut files = vec![];
    walk(&dir, &mut files);
    let mut total = Counts::new();
    let mut bad = vec![];
    let mut opened = 0;
    let mut multi = 0;
    for p in &files {
        let name = p.file_name().unwrap().to_string_lossy().to_string();
        let Ok(text) = std::fs::read_to_string(p) else { continue };
        let Ok(d) = Doc::parse(&text, "cdxml") else { continue };
        opened += 1;
        // Bondpaper holds one page: a document of many pages is merged.
        if text.matches("<page").count() > 1 {
            multi += 1;
            continue;
        }
        let src = count(&text);
        for (k, v) in &src {
            *total.entry(k.clone()).or_default() += v
        }
        let cdxml = count(&via_cdxml(&d).cdxml());
        let cdx = count(&via_cdx(&d).cdxml());
        if cdxml != src {
            bad.push(format!("{name} CDXML: {}", diff(&src, &cdxml)))
        }
        if cdx != src {
            bad.push(format!("{name} CDX: {}", diff(&src, &cdx)))
        }
        // Without the kept source, from Bondpaper's own model.
        let mut fresh = d.clone();
        fresh.source = None;
        let want = only(&src, modelled);
        let mut got = only(&count(&via_cdxml(&fresh).cdxml()), modelled);
        // ChemDraw writes header/footer positions and trim marks on every
        // page; Bondpaper writes them on its one page too, so they are only
        // compared where the file has them.
        for k in ["HeaderPosition", "FooterPosition", "PrintTrimMarks"] {
            if !want.keys().any(|w| w.1 == k) {
                got.retain(|g, _| g.1 != k)
            }
        }
        // Perspective flags are compared per object kind present.
        if got != want {
            bad.push(format!("{name} model: {}", diff(&want, &got)))
        }
    }
    assert!(opened >= 600, "{opened} files opened");
    assert!(multi <= 2, "{multi} documents of several pages");
    // The numbers the corpus scan found (R9-X notes).
    let sum = |tag: &str, name: &str| total.iter().filter(|(k, _)| k.0 == tag && k.1 == name).map(|(_, v)| v).sum::<usize>();
    assert_eq!(sum("page", "DrawingSpace"), 7);
    assert_eq!(sum("n", "LabelDisplay"), 37);
    assert_eq!(sum("chemicalproperty", "PositioningType"), 55);
    assert_eq!(sum("gepband", "BandValue"), 16);
    assert!(bad.is_empty(), "{} of {opened} files differ:\n{}", bad.len(), bad.join("\n"));
}

#[test]
fn cyclic_peptide_opens_as_a_poster() {
    let Some(dir) = chemdraw_dir() else { return };
    let mut files = vec![];
    walk(&dir, &mut files);
    let Some(p) = files.iter().find(|p| p.file_stem().is_some_and(|s| s.to_string_lossy() == "Cyclic Peptide")) else { return };
    let d = Doc::parse(&std::fs::read_to_string(p).unwrap(), "cdxml").unwrap();
    assert!(d.print.poster);
    assert_eq!((d.print.across, d.print.down), (2, 2));
    assert_eq!(d.print.overlap, 0.);
    // Poster pages print as four tiles.
    assert_eq!(crate::print::page_svgs(&d, false, "x").len(), 4);
    for back in [via_cdxml(&d), via_cdx(&d)] {
        assert!(back.print.poster && (back.print.across, back.print.down) == (2, 2));
    }
}

#[test]
fn line_height_falls_back_to_caption_then_label_line_height() {
    let xml = |attrs: &str| {
        format!(
            r#"<?xml version="1.0" encoding="UTF-8"?><CDXML BondLength="30"><page id="1"><t id="2" p="10 10"{attrs}><s font="3" size="10">A
B</s></t></page></CDXML>"#
        )
    };
    use crate::captions::LineSpacing;
    let spacing = |a: &str| Doc::parse(&xml(a), "cdxml").unwrap().notes[0].2.spacing;
    assert_eq!(spacing(r#" CaptionLineHeight="14""#), spacing(r#" LineHeight="14""#));
    assert_eq!(spacing(r#" LabelLineHeight="14""#), spacing(r#" LineHeight="14""#));
    assert_eq!(spacing(r#" CaptionLineHeight="variable""#), LineSpacing::Variable);
    // LineHeight wins over both.
    assert_eq!(spacing(r#" LineHeight="auto" CaptionLineHeight="14""#), spacing(r#" LineHeight="auto""#));
}

#[test]
fn linked_caption_positioning_round_trips_and_absolute_stays_put() {
    use crate::linked::{Link, Prop};
    let mut d = Doc::from_smiles("CCO").unwrap();
    let mut c = crate::captions::Caption::plain(eframe::egui::vec2(40., 80.), "C2H6O".into());
    c.2.link = Some(Link { prop: Prop::Formula, anchor: 0, auto: true, decimals: 2, at: c.0, absolute: Some(true), kept: None, chem: None });
    d.notes.push(c);
    let xml = d.cdxml();
    assert!(xml.contains(r#"PositioningType="absolute""#), "{xml}");
    for back in [via_cdxml(&d), via_cdx(&d)] {
        assert_eq!(back.notes[0].2.link.as_ref().unwrap().absolute, Some(true));
    }
    d.notes[0].2.link.as_mut().unwrap().absolute = Some(false);
    let xml = d.cdxml();
    assert!(xml.contains(r#"PositioningType="offset""#));
    assert_eq!(via_cdxml(&d).notes[0].2.link.as_ref().unwrap().absolute, Some(false));
    // Moving the structure: an absolute caption stays, an offset one follows.
    for (abs, moves) in [(true, false), (false, true)] {
        let mut e = d.clone();
        e.notes[0].2.link.as_mut().unwrap().absolute = Some(abs);
        let old = e.clone();
        for a in &mut e.atoms {
            a.p.x += 30.
        }
        crate::linked::after_edit(&old, &mut e);
        assert_eq!(e.notes[0].0 != old.notes[0].0, moves, "absolute {abs}");
    }
}

#[test]
fn plasmid_marker_offset_follows_the_leader() {
    let r = 60.;
    assert_eq!(crate::plasmid_edit::marker_offset(0., r), 0);
    // A leader as long as the radius is 20 × 65536 / 20.
    assert_eq!(crate::plasmid_edit::marker_offset(r, r), 3277);
    assert_eq!(crate::plasmid_edit::marker_offset(1., 0.), 0);
}

#[test]
fn user_defined_and_individual_definitions_round_trip() {
    use crate::pagedef::HAlign;
    use crate::pagedef_user::UserDef;
    let mut d = Doc::from_smiles("CCCC.c1ccccc1").unwrap();
    d.print.page_def = PageDef::UserDefined;
    d.print.user = UserDef { h: HAlign::Right, top: false, max_width: 200., indent: 12. };
    let items = crate::pagedef::items(&d);
    let ring = items.iter().find(|s| s.atoms.len() == 6).unwrap().clone();
    crate::pagedef_user::set_individual(&mut d, &ring, Some(PageDef::Tl4));
    d.notes.push(crate::captions::Caption::plain(eframe::egui::vec2(0., 120.), "note".into()));
    let note = crate::selection::Selection { notes: vec![d.notes.len() - 1], ..Default::default() };
    crate::pagedef_user::set_individual(&mut d, &note, Some(PageDef::FlushLeft));
    let xml = d.cdxml();
    assert!(xml.contains(r#"PageDefinition="UserDefined""#) && xml.contains("BondpaperUserDef="), "{xml}");
    assert_eq!(xml.matches(r#"BondpaperPageDefinition="TL4""#).count(), 6);
    assert_eq!(xml.matches(r#"BondpaperPageDefinition="FlushLeft""#).count(), 1);
    let bond = Doc::parse(&serde_json::to_string(&d).unwrap(), "bond").unwrap();
    for back in [bond, via_cdxml(&d), via_cdx(&d)] {
        assert_eq!(back.print.page_def, PageDef::UserDefined);
        assert_eq!(back.print.user, d.print.user);
        assert_eq!(back.atoms.iter().filter(|a| a.extra.page_def == Some(PageDef::Tl4)).count(), 6);
        assert_eq!(back.notes.iter().filter(|c| c.2.page_def == Some(PageDef::FlushLeft)).count(), 1);
    }
    // Print, PDF and the page outline follow both.
    let sp = crate::pagedef_user::split(&d).unwrap();
    assert_eq!(sp.parts.len(), 2);
    assert_eq!(crate::pagedef_user::part_rects(&d).len(), 2);
    let page = &crate::print::page_svgs(&d, false, "x")[0];
    assert_eq!(page.matches("<svg").count(), 4);
    let l = crate::print::layout(&d);
    let (lo, hi) = crate::pagedef_user::main_bounds(&d);
    let free = l.total(&d) - (hi - lo + eframe::egui::Vec2::splat(120.)) * l.scale;
    assert!((l.offset.x - free.x).abs() < 1e-3 && (l.offset.y - free.y * 0.5).abs() < 1e-3);
    assert!(crate::print::pdf(&d, false, "x").unwrap().starts_with(b"%PDF"));
}

#[test]
fn losses_prompt_when_a_format_drops_the_new_settings() {
    let mut d = Doc::from_smiles("CCO").unwrap();
    assert_eq!(crate::savefmt::losses(&d, "cdxml").unwrap(), None);
    d.print.poster = true;
    d.print.across = 2;
    d.print.header_pos = 50.;
    d.atoms[2].extra.label_display = Some(crate::node_display::LabelDisplay::Right);
    let all = crate::pagedef::items(&d)[0].clone();
    crate::pagedef_user::set_individual(&mut d, &all, Some(PageDef::FlushRight));
    assert_eq!(crate::savefmt::losses(&d, "cdxml").unwrap(), None);
    assert_eq!(crate::savefmt::losses(&d, "cdx").unwrap(), None);
    let lost = crate::savefmt::losses(&d, "mol").unwrap().unwrap();
    for what in ["poster page layout", "header and footer positions", "individual page definitions", "label display settings"] {
        assert!(lost.contains(what), "{lost}");
    }
}

#[test]
fn individual_definition_from_the_canvas_menu_is_one_undo_step() {
    let mut e = crate::editor::Editor::default();
    e.doc = Doc::from_smiles("CC.CCC").unwrap();
    e.selection = crate::pagedef::items(&e.doc)[0].clone();
    let before = e.doc.clone();
    e.page_def_act(crate::pagedef_user::PdAct::Individual(Some(PageDef::FlushLeft)));
    assert!(crate::pagedef_user::has_individual(&e.doc));
    assert!(e.doc.atoms.iter().filter(|a| a.extra.page_def.is_some()).count() == 2);
    assert_eq!(e.menu_text(crate::commands::Cmd::Undo), "Undo Individual Definition Flush Left");
    e.history(true);
    assert_eq!(e.doc, before);
    // The context menu offers it on a selection.
    let mut v = vec![];
    e.selection = crate::pagedef::items(&e.doc)[0].clone();
    crate::pagedef_user::context_extras(&e, crate::context_menu::Target::Selection, &mut v);
    assert!(v.iter().any(|i| matches!(i, crate::menus::Item::Sub("Individual Definition", _, true))));
}

// Integration review (R9-X merged): the random sessions found these.

/// A shape with an arrowhead at both ends writes `ArrowheadType` once, so
/// the file opens again.
#[test]
fn shape_with_two_arrowheads_writes_one_arrowhead_type() {
    use crate::figures::{Figure, FigureKind, Pen, Tip};
    let mut d = Doc::default();
    let pen = Pen { start: Tip::Full, end: Tip::Left, ..Default::default() };
    d.figures.push(Figure::new(FigureKind::Rectangle, emath::vec2(0., 0.), emath::vec2(80., 40.), pen));
    let xml = d.cdxml();
    assert_eq!(xml.matches("ArrowheadType=").count(), 1, "{xml}");
    assert!(Doc::parse(&xml, "cdxml").is_ok());
    assert!(d.to_cdx().is_ok());
}

/// An Individual Definition on a plasmid map or bio shape read from
/// Bondpaper's own file is written once, from the model, on the next save.
#[test]
fn individual_definition_is_written_once_on_kept_shapes() {
    let mut e = crate::editor::Editor::default();
    let p = emath::vec2(100., 100.);
    let (d, ids) = e.gesture(crate::editor::Tool::Plasmid, p, p + emath::vec2(60., 0.), false);
    e.selection = ids;
    e.change(d);
    e.selection = crate::pagedef::items(&e.doc)[0].clone();
    e.page_def_act(crate::pagedef_user::PdAct::Individual(Some(PageDef::FlushLeft)));
    let a = Doc::parse(&e.doc.cdxml(), "cdxml").unwrap();
    let xml = a.cdxml();
    assert!(xml.contains(r#"<plasmidmap"#) && xml.contains(r#"BondpaperPageDefinition="FlushLeft""#), "{xml}");
    assert!(Doc::parse(&xml, "cdxml").is_ok(), "second save reopens");
    for tag in xml.split('<').filter(|t| t.contains("BondpaperPageDefinition")) {
        assert_eq!(tag.matches("BondpaperPageDefinition=").count(), 1, "{tag}");
    }
    // Clearing it on the reopened copy leaves no kept value behind.
    let mut b = a.clone();
    b.figures.iter_mut().for_each(|f| f.look.page_def = None);
    assert!(!b.cdxml().contains("BondpaperPageDefinition"));
}

/// `insert_attrs` replaces an attribute the element already has.
#[test]
fn inserted_attributes_replace_kept_ones() {
    let mut s = r#"<a x="1" B="old"/>"#.to_string();
    crate::resave::insert_attrs(&mut s, r#" B="new" C="2""#);
    assert_eq!(s, r#"<a x="1" B="new" C="2"/>"#);
}

/// Aligned inner labels kept from a ChemDraw residue go when the residue
/// is relabeled or becomes a plain atom.
#[test]
fn inner_residue_labels_follow_the_label() {
    use crate::residue_labels::InnerLabel;
    let mut e = crate::editor::Editor::default();
    let mut d = Doc::default();
    let a = d.add(emath::vec2(0., 0.), "Cys");
    let b = d.add(emath::vec2(30., 0.), "Cys");
    d.link(a, b, 1);
    for atom in [a, b] {
        d.display.inner_labels.push(InnerLabel { atom, element: "N".into(), nth: 0, text: "NH".into(), align: crate::textfmt::LabelAlign::Below });
    }
    e.change(d);
    assert_eq!(e.doc.display.inner_labels.len(), 2);
    e.apply_label(&[a], "Tyr");
    assert_eq!(e.doc.display.inner_labels.iter().map(|l| l.atom).collect::<Vec<_>>(), vec![b]);
    let mut d = e.doc.clone();
    d.atoms[b].relabel("N");
    e.change(d);
    assert!(e.doc.display.inner_labels.is_empty());
}
