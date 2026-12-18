//! R12-W: writing ChemDraw style sheets (.cds) and template documents
//! (.ctp). Bondpaper's reader reads back every setting and template it
//! wrote, and every installed ChemDraw style sheet and template document
//! survives read → write → read unchanged (gated on the installation).
use crate::{
    commands::Menu,
    item_export::{self, builtin_sheets, chemdraw_sheet, set_ctp, sheet_cdxml, sheet_cds},
    menus::{flat_acts, menu_layout, submenu, Act},
    migrate::{self, MAct},
    model::{Doc, L},
    style::{DrawingStyle, Paper},
    stylesheets::StyleSheet,
};
use std::path::{Path, PathBuf};

fn chemdraw_items() -> Option<PathBuf> {
    let base = std::env::var_os("ProgramData").map(PathBuf::from).unwrap_or_else(|| PathBuf::from("C:/ProgramData"));
    let d = base.join("RevvitySignalsSoftware/ChemDrawApplications/ChemDraw/ChemDraw Items");
    d.is_dir().then_some(d)
}
fn files(dir: &Path, ext: &str) -> Vec<PathBuf> {
    let mut v: Vec<PathBuf> = std::fs::read_dir(dir)
        .into_iter()
        .flatten()
        .flatten()
        .map(|e| e.path())
        .filter(|p| p.extension().is_some_and(|x| x.eq_ignore_ascii_case(ext)))
        .collect();
    v.sort();
    v
}
fn scratch(tag: &str) -> PathBuf {
    let d = std::env::temp_dir().join(format!("bondpaper-r12w-{tag}-{}-{}", std::process::id(), crate::prefs::new_slot()));
    let _ = std::fs::remove_dir_all(&d);
    std::fs::create_dir_all(&d).unwrap();
    d
}
fn parse(xml: &str) -> roxmltree::Document<'_> {
    roxmltree::Document::parse_with_options(xml, roxmltree::ParsingOptions { allow_dtd: true, nodes_limit: 4_000_000 }).unwrap()
}
fn close(a: f32, b: f32) -> bool {
    (a - b).abs() <= 1e-3 * a.abs().max(b.abs()).max(1.)
}

/// The settings a ChemDraw window shows for sheet `b` agree with `a`'s:
/// everything ChemDraw has a value for.
fn chemdraw_values_agree(a: &StyleSheet, b: &StyleSheet) -> Result<(), String> {
    let (s, t) = (&a.style, &b.style);
    let pt = |x: f32, y: f32, what: &str| if close(x, y) { Ok(()) } else { Err(format!("{what}: {x} vs {y}")) };
    pt(L * s.scale, L * t.scale, "bond length")?;
    pt(s.bond_length * s.scale, t.bond_length * t.scale, "fixed bond length")?;
    pt(s.stroke * s.scale, t.stroke * t.scale, "line width")?;
    pt(s.bold * s.scale, t.bold * t.scale, "bold width")?;
    pt(s.hash * s.scale, t.hash * t.scale, "hash spacing")?;
    // CDX stores the bond spacing in tenths of a per cent.
    if (s.spacing - t.spacing).abs() > 0.01 * s.spacing {
        return Err(format!("bond spacing: {} vs {}", s.spacing, t.spacing));
    }
    pt(s.chain_angle, t.chain_angle, "chain angle")?;
    pt(s.label * s.scale, t.label * t.scale, "label size")?;
    pt(s.caption * s.scale, t.caption * t.scale, "caption size")?;
    pt(s.margin_width * s.scale, t.margin_width * t.scale, "margin width")?;
    pt(s.margin, t.margin, "print margin")?;
    let arial = |f: &Option<String>| f.clone().unwrap_or_else(|| "Arial".into());
    let checks = [
        (s.show_c == t.show_c, "carbon labels"),
        (s.ink == t.ink, "foreground"),
        (a.settings.background == b.settings.background, "background"),
        (arial(&a.settings.label_font) == arial(&b.settings.label_font), "label font"),
        (arial(&a.settings.caption_font) == arial(&b.settings.caption_font), "caption font"),
        (a.settings.label_bold == b.settings.label_bold && a.settings.label_italic == b.settings.label_italic, "label face"),
        // The drawing-bounds page is written as ChemDraw's New Document
        // page of no size (R13-8), which has no orientation.
        ((s.paper == Paper::Drawing && t.paper == Paper::Drawing) || (s.paper, s.landscape) == (t.paper, t.landscape), "paper"),
    ];
    for (ok, what) in checks {
        if !ok {
            return Err(what.into());
        }
    }
    // Colours that are the foreground or background are not palette entries.
    let skip = |c: &[u8; 3]| Some(*c) == a.settings.background || *c == s.ink;
    let pa: Vec<_> = a.palette.iter().filter(|c| !skip(c)).collect();
    if pa != b.palette.iter().collect::<Vec<_>>() {
        return Err(format!("palette {:?} vs {:?}", a.palette, b.palette));
    }
    Ok(())
}

#[test]
fn every_builtin_style_sheet_exports_as_a_chemdraw_style_sheet_and_reads_back_identically() {
    let sheets = builtin_sheets();
    assert_eq!(sheets.len(), crate::docstyle::PRESETS.len());
    for sheet in &sheets {
        let bytes = sheet_cds(sheet).unwrap();
        // A CDX document with ChemDraw's 28-byte header.
        assert!(bytes.starts_with(crate::cdx::HEADER), "{}", sheet.name);
        assert_eq!(crate::cdx::unknown_objects(&bytes), 0);
        let xml = crate::cdx::to_cdxml(&bytes).unwrap();
        let doc = parse(&xml);
        let root = doc.root_element();
        // The layout of ChemDraw's own sheets: the settings, the font and
        // colour tables, and one empty page.
        let kids: Vec<&str> = root.children().filter(|c| c.is_element()).map(|c| c.tag_name().name()).collect();
        assert_eq!(kids, ["fonttable", "colortable", "page"], "{}", sheet.name);
        let page = root.children().find(|c| c.has_tag_name("page")).unwrap();
        assert_eq!(page.children().filter(|c| c.is_element()).count(), 0);
        for key in ["BondLength", "LineWidth", "BoldWidth", "BondSpacing", "ChainAngle", "LabelFont", "LabelSize", "CaptionFont", "CaptionSize", "MarginWidth", "PrintMargins", "ShowTerminalCarbonLabels"] {
            assert!(root.attribute(key).is_some(), "{}: {key}", sheet.name);
        }
        // Read back: the same sheet, from the CDX and from its CDXML text.
        let back = migrate::style_sheet(&sheet.name, &bytes).unwrap();
        assert_eq!(&back, sheet, "{}", sheet.name);
        let text = sheet_cdxml(sheet);
        assert_eq!(&migrate::style_sheet(&sheet.name, text.as_bytes()).unwrap(), sheet);
        // What ChemDraw reads (its own values only) is the same sheet.
        let seen = chemdraw_sheet(&sheet.name, root).unwrap();
        chemdraw_values_agree(sheet, &seen).unwrap_or_else(|e| panic!("{}: {e}", sheet.name));
    }
}

#[test]
fn exported_style_sheets_carry_the_preset_values_in_chemdraws_units() {
    let get = |name: &str| builtin_sheets().into_iter().find(|s| s.name == name).unwrap();
    let decoded = |s: &StyleSheet| crate::cdx::to_cdxml(&sheet_cds(s).unwrap()).unwrap();
    let attr = |xml: &str, k: &str| parse(xml).root_element().attribute(k).map(str::to_string);
    let value = |xml: &str, k: &str| attr(xml, k).and_then(|v| v.parse::<f32>().ok()).unwrap_or(f32::NAN);
    // ACS Document 1996: 14.4 pt bonds, 0.6 pt lines, 2 pt bold, 2.5 pt
    // hashes, 18 % spacing, 10 pt labels.
    let acs = decoded(&get("ACS Document 1996"));
    for (k, v) in [("BondLength", 14.4), ("LineWidth", 0.6), ("BoldWidth", 2.), ("HashSpacing", 2.5), ("BondSpacing", 18.), ("LabelSize", 10.), ("CaptionSize", 10.), ("ChainAngle", 120.)] {
        assert!((value(&acs, k) - v).abs() < 0.01, "{k} {}", value(&acs, k));
    }
    assert_eq!(attr(&acs, "ShowTerminalCarbonLabels").as_deref(), Some("no"));
    // A4 less 36 pt margins is the page.
    let doc = parse(&acs);
    let page = doc.root_element().children().find(|c| c.has_tag_name("page")).unwrap();
    assert_eq!(page.attribute("BoundingBox"), Some("0 0 523.28 769.89"));
    assert_eq!(doc.root_element().attribute("PrintMargins"), Some("36 36 36 36"));
    // Dark Mode: foreground and background are colour-table entries.
    let dark = decoded(&get("Dark Mode"));
    let doc = parse(&dark);
    let colors = crate::captions::palette(doc.root_element());
    let entry = |k: &str| colors[doc.root_element().attribute(k).unwrap().parse::<usize>().unwrap() - 2];
    assert_eq!(entry("bgcolor"), [30, 34, 42]);
    assert_eq!(entry("color"), [236, 240, 246]);
    // Show Terminal Carbon Labels shows them.
    let shown = decoded(&get("Show Terminal Carbon Labels"));
    assert_eq!(attr(&shown, "ShowTerminalCarbonLabels").as_deref(), Some("yes"));
    // A second face is font 4; New Slide's caption is Times New Roman 16 pt.
    let slide = decoded(&get("New Slide"));
    let doc = parse(&slide);
    let r = doc.root_element();
    assert_eq!(r.attribute("CaptionFont"), Some("4"));
    assert!(r.descendants().any(|f| f.has_tag_name("font") && f.attribute("id") == Some("4") && f.attribute("name") == Some("Times New Roman")));
    assert_eq!(r.attribute("CaptionSize"), Some("16"));
    // Bondpaper default: no hash spacing (a fixed line count) is left out.
    let own = decoded(&get("Bondpaper default"));
    assert_eq!(attr(&own, "HashSpacing"), None);
    assert!((value(&own, "BondLength") - 48.).abs() < 0.01);
}

/// A sheet with every setting away from its default.
fn odd_sheet() -> StyleSheet {
    let mut d = Doc::default();
    crate::docstyle::apply_preset(&mut d, crate::docstyle::preset("RSC style").unwrap());
    let st = &mut d.style;
    st.bond_length = 40.;
    st.hash = 7.25;
    st.chain_angle = 110.;
    st.margin_width = 3.3;
    st.ink = [10, 120, 60];
    st.show_c = true;
    st.paper = Paper::Custom(400., 500.);
    st.landscape = true;
    st.margin = 20.5;
    st.png_scale = 5;
    st.page_scale = 1.5;
    st.paper_source = 7;
    st.rxn_numbers.start = 4;
    let s = &mut d.doc_settings;
    s.label_font = Some("Courier New".into());
    s.label_bold = true;
    s.label_italic = true;
    s.caption_font = Some("Georgia & \"Sons\"".into());
    s.caption_spacing = crate::captions::LineSpacing::Fixed(14.);
    s.background = Some([250, 240, 200]);
    s.property_labels.insert("Formula".into(), "Summenformel".into());
    d.palette = (0..20).map(|i| [i * 12, 255 - i * 10, 100]).collect();
    let mut sheet = StyleSheet::from_doc("Odd <sheet>", &d);
    sheet.chemdraw.insert("CaptionFace".into(), "1".into());
    sheet.chemdraw.insert("ShowAtomNumber".into(), "yes".into());
    sheet
}

#[test]
fn a_sheet_with_every_setting_changed_reads_back_identically() {
    let sheet = odd_sheet();
    assert!(sheet.valid());
    let bytes = sheet_cds(&sheet).unwrap();
    let back = migrate::style_sheet(&sheet.name, &bytes).unwrap();
    assert_eq!(back, sheet);
    // ChemDraw sees the values it has: line widths, fonts, faces, colours,
    // custom landscape paper, kept display flags.
    let xml = crate::cdx::to_cdxml(&bytes).unwrap();
    let doc = parse(&xml);
    let seen = chemdraw_sheet(&sheet.name, doc.root_element()).unwrap();
    chemdraw_values_agree(&sheet, &seen).unwrap();
    assert_eq!(doc.root_element().attribute("ShowAtomNumber"), Some("yes"));
    assert_eq!(doc.root_element().attribute("CaptionFace"), Some("1"));
    assert_eq!(doc.root_element().attribute("LabelFace"), Some("99"));
    // The exported file imports like a ChemDraw sheet, named after the file.
    let dir = scratch("odd");
    let path = dir.join("Odd.cds");
    item_export::export_sheet(&path, &sheet).unwrap();
    let styles = dir.join("styles");
    assert_eq!(migrate::import_style_sheet_in(&styles, &path).unwrap(), "Odd");
    let list = crate::stylesheets::list_in(&styles);
    let loaded = StyleSheet::load(&list[0].1).unwrap();
    assert_eq!(StyleSheet { name: sheet.name.clone(), ..loaded }, sheet);
    let _ = std::fs::remove_dir_all(&dir);
}

#[test]
fn a_sheet_changed_elsewhere_is_read_from_its_chemdraw_values() {
    let sheet = builtin_sheets().into_iter().find(|s| s.name == "ACS Document 1996").unwrap();
    let text = sheet_cdxml(&sheet);
    // Another program changed the bond length but kept Bondpaper's copy.
    let changed = text.replacen(r#"BondLength="14.4""#, r#"BondLength="20""#, 1);
    assert_ne!(changed, text);
    let back = migrate::style_sheet("x", changed.as_bytes()).unwrap();
    assert!((L * back.style.scale - 20.).abs() < 1e-3);
    // A damaged copy is ignored too.
    let broken = text.replacen("{&quot;", "{&quot;oops", 1);
    let back = migrate::style_sheet("x", broken.as_bytes()).unwrap();
    assert!((L * back.style.scale - 14.4).abs() < 1e-3);
    chemdraw_values_agree(&sheet, &back).unwrap();
    // Unsafe kept attributes are refused.
    let mut bad = sheet.clone();
    bad.chemdraw.insert("BondLength".into(), "5".into());
    assert!(sheet_cds(&bad).is_err());
    bad.chemdraw.clear();
    bad.chemdraw.insert("x y".into(), "1".into());
    assert!(!bad.valid());
}

/// ChemDraw's clamps in Bondpaper: a value outside Bondpaper's range is
/// read at the bound, so it is written back at the bound.
fn clamped(a: &StyleSheet, key: &str) -> bool {
    let s = &a.style;
    let at = |v: f32, lo: f32, hi: f32| close(v, lo) || close(v, hi);
    match key {
        "LineWidth" => at(s.stroke, 0.5, 4.),
        "BoldWidth" => at(s.bold, 1., 16.),
        "HashSpacing" => at(s.hash, 2., 24.),
        "LabelSize" => at(s.label, 6., 48.),
        "CaptionSize" => at(s.caption, 6., 48.),
        "BondSpacing" => at(s.spacing, 3., 12.),
        "MarginWidth" => at(s.margin_width, 0., 24.),
        _ => false,
    }
}
fn same_value(a: &str, b: &str) -> bool {
    let (x, y): (Vec<f32>, Vec<f32>) = (a.split_whitespace().filter_map(|v| v.parse().ok()).collect(), b.split_whitespace().filter_map(|v| v.parse().ok()).collect());
    a == b || (!x.is_empty() && x.len() == y.len() && x.iter().zip(&y).all(|(p, q)| (p - q).abs() < 0.01))
}

#[test]
fn every_installed_chemdraw_style_sheet_survives_read_write_read() {
    let Some(dir) = chemdraw_items() else { return };
    let list = files(&dir, "cds");
    assert_eq!(list.len(), 21);
    let mut clamps = vec![];
    for p in &list {
        let name = migrate::item_name(p);
        let original = std::fs::read(p).unwrap();
        let a = migrate::style_sheet(&name, &original).unwrap();
        let written = sheet_cds(&a).unwrap();
        let b = migrate::style_sheet(&name, &written).unwrap();
        assert_eq!(a, b, "{name}");
        // ChemDraw sees its own values again: every attribute of the
        // original document and page, colours and fonts by value.
        let (x0, x1) = (crate::cdx::to_cdxml(&original).unwrap(), crate::cdx::to_cdxml(&written).unwrap());
        let (d0, d1) = (parse(&x0), parse(&x1));
        let (r0, r1) = (d0.root_element(), d1.root_element());
        let (c0, c1) = (crate::captions::palette(r0), crate::captions::palette(r1));
        // No foreground is black, no background white.
        let color = |colors: &[[u8; 3]], v: Option<&str>, none: [u8; 3]| match v.and_then(|v| v.parse::<usize>().ok()) {
            None => none,
            Some(0) => [0, 0, 0],
            Some(1) => [255, 255, 255],
            Some(i) => colors[i - 2],
        };
        let font = |r: roxmltree::Node, k: &str| {
            let id = r.attribute(k);
            r.descendants().find(|f| f.has_tag_name("font") && f.attribute("id") == id).and_then(|f| f.attribute("name")).map(str::to_string)
        };
        for at in r0.attributes().filter(|a| a.name() != "BoundingBox") {
            let k = at.name();
            let ok = match k {
                "color" | "bgcolor" => {
                    let none = if k == "color" { [0, 0, 0] } else { [255, 255, 255] };
                    color(&c0, Some(at.value()), none) == color(&c1, r1.attribute(k), none)
                }
                "LabelFont" | "CaptionFont" => font(r0, k) == font(r1, k),
                _ => r1.attribute(k).is_some_and(|v| same_value(at.value(), v)),
            };
            if !ok {
                assert!(clamped(&a, k), "{name}: {k}={} written as {:?}", at.value(), r1.attribute(k));
                clamps.push(format!("{name}: {k}"));
            }
        }
        let (p0, p1) = (r0.children().find(|c| c.has_tag_name("page")).unwrap(), r1.children().find(|c| c.has_tag_name("page")).unwrap());
        for at in p0.attributes().filter(|a| a.name() != "id") {
            assert!(p1.attribute(at.name()).is_some_and(|v| same_value(at.value(), v)), "{name}: page {}", at.name());
        }
        for c in &c0 {
            assert!(c1.contains(c), "{name}: colour {c:?}");
        }
    }
    // Dark Mode's 1.61 pt lines on 14.4 pt bonds are wider than Bondpaper's widest.
    assert_eq!(clamps, ["Dark Mode: LineWidth"]);
}

#[test]
fn importing_chemdraws_sheets_reads_their_page_colours_and_carbon_labels() {
    let Some(dir) = chemdraw_items() else { return };
    let read = |f: &str| migrate::style_sheet("x", &std::fs::read(dir.join(f)).unwrap()).unwrap();
    let acs = read("ACS Document 1996.cds");
    assert_eq!((acs.style.paper, acs.style.landscape), (Paper::Letter, false));
    assert_eq!(acs.style.margin, 36.);
    assert!(!acs.style.show_c);
    let shown = read("Show Terminal Carbon Labels.cds");
    assert!(shown.style.show_c);
    let dark = read("Dark Mode.cds");
    assert_eq!(dark.settings.background, Some([31, 27, 36]));
    assert_eq!(dark.style.ink, [254, 255, 255]);
    assert!(!dark.palette.contains(&[31, 27, 36]));
    let a4 = read("New A4 Document.cds");
    assert_eq!(a4.style.paper, Paper::A4);
    let slide = read("New Slide.cds");
    assert!(matches!(slide.style.paper, Paper::Custom(..)) && slide.style.landscape);
}

// ------------------------------------------------------------ templates

/// `d` centred on the origin, as the reader gives templates.
fn centred(d: &Doc) -> Doc {
    let mut t = d.clone();
    let (lo, hi) = t.bounds();
    let c = (lo + hi) * 0.5;
    for a in &mut t.atoms {
        a.p -= c
    }
    for f in &mut t.figures {
        f.map(&|v| v - c)
    }
    for a in &mut t.arrows {
        a.0 -= c;
        a.1 -= c
    }
    t
}
/// `d` with its atoms in position order and its bonds in atom order (a
/// written document lists nodes in its own order).
fn canonical(d: &Doc) -> Doc {
    // A label text that no longer matches its atom is not drawn or
    // written (the atom's own label is), so it is not compared; one that
    // matches is drawn in both, whatever atom state it was read with (a
    // zigzag's side sits on the threshold, so the last digit of a
    // coordinate can tip it).
    let mut d = d.clone();
    for i in 0..d.atoms.len() {
        if crate::labeltext::current(&d, i).is_none() {
            d.atoms[i].written = None
        } else if let Some(w) = d.atoms[i].written.as_mut() {
            w.sig = Default::default()
        }
    }
    let d = &d;
    let mut ids: Vec<usize> = (0..d.atoms.len()).collect();
    let key = |i: usize| {
        let p = d.atoms[i].p;
        // (Atoms drawn on top of each other: by their bonds.)
        let s = crate::labeltext::sig(d, i);
        ((p.y * 20.).round() as i64, (p.x * 20.).round() as i64, d.atoms[i].e.clone(), s.bonds, s.side)
    };
    ids.sort_by_key(|&i| key(i));
    let mut new_of_old = vec![0; d.atoms.len()];
    for (k, &i) in ids.iter().enumerate() {
        new_of_old[i] = k
    }
    let mut t = d.subset(&ids);
    let mut bonds: Vec<(crate::model::Bond, crate::model::BondMeta)> =
        t.bonds.iter().enumerate().map(|(k, b)| (b.clone(), t.meta(k))).collect();
    bonds.sort_by_key(|(b, _)| (b.0.min(b.1), b.0.max(b.1)));
    t.bond_meta = bonds.iter().map(|b| b.1).collect();
    t.bonds = bonds.into_iter().map(|b| b.0).collect();
    for r in &mut t.ring_circles {
        if let Some(k) = r.iter().enumerate().min_by_key(|x| x.1).map(|x| x.0) {
            r.rotate_left(k)
        }
        // Either way round the ring.
        if r.len() > 2 && r[r.len() - 1] < r[1] {
            r[1..].reverse()
        }
    }
    t.ring_circles.sort();
    t.figures = d.figures.clone();
    t.arrows = d.arrows.clone();
    t.notes = d.notes.clone();
    t.symbols = d.symbols.iter().map(|s| crate::symbols::Symbol { atom: new_of_old[s.atom], ..*s }).collect();
    t
}
/// The first difference between two templates: every field of the model,
/// numbers to 0.02 units, without the drawing style (the document's) and
/// the handles of kept ChemDraw attributes.
fn template_diff(a: &Doc, b: &Doc) -> Option<String> {
    fn strip(v: &mut serde_json::Value) {
        match v {
            serde_json::Value::Object(m) => {
                m.remove("keep");
                m.remove("style");
                // Drawing order is the order of the lists; ChemDraw's Z
                // numbers are renumbered on writing.
                m.remove("z");

                for x in m.values_mut() {
                    strip(x)
                }
            }
            serde_json::Value::Array(a) => a.iter_mut().for_each(strip),
            _ => {}
        }
    }
    fn diff(a: &serde_json::Value, b: &serde_json::Value, path: &str) -> Option<String> {
        use serde_json::Value::*;
        match (a, b) {
            (Number(x), Number(y)) => {
                let (x, y) = (x.as_f64()?, y.as_f64()?);
                ((x - y).abs() > 0.02).then(|| format!("{path}: {x} vs {y}"))
            }
            (Array(x), Array(y)) => {
                if x.len() != y.len() {
                    return Some(format!("{path}: {} vs {} entries", x.len(), y.len()));
                }
                x.iter().zip(y).enumerate().find_map(|(i, (p, q))| diff(p, q, &format!("{path}[{i}]")))
            }
            (Object(x), Object(y)) => {
                let keys: std::collections::BTreeSet<&std::string::String> = x.keys().chain(y.keys()).collect();
                keys.into_iter().find_map(|k| diff(x.get(k).unwrap_or(&Null), y.get(k).unwrap_or(&Null), &format!("{path}.{k}")))
            }
            // A kept run whose font id is not in the file's font table is
            // written in the caption font.
            (Null, String(_)) if path.contains(".kept_runs.") && path.ends_with(".font") => None,
            _ => (a != b).then(|| format!("{path}: {a} vs {b}")),
        }
    }
    let (mut x, mut y) = (serde_json::to_value(canonical(a)).ok()?, serde_json::to_value(canonical(b)).ok()?);
    strip(&mut x);
    strip(&mut y);
    diff(&x, &y, "")
}

/// Exports `list`, reads it back and checks names and templates.
fn round_trip(set: &str, list: &[(String, Doc)]) -> Vec<(String, Doc)> {
    let (bytes, n) = set_ctp(list).unwrap_or_else(|e| panic!("{set}: {e}"));
    assert_eq!(n, list.len(), "{set}");
    let (back, skipped) = migrate::templates_report(set, &bytes).unwrap_or_else(|e| panic!("{set}: {e}"));
    assert_eq!(skipped, 0, "{set}");
    let names: Vec<&str> = back.iter().map(|t| t.0.as_str()).collect();
    let want: Vec<&str> = list.iter().map(|t| t.0.as_str()).collect();
    assert_eq!(names, want, "{set}");
    for ((name, a), (_, b)) in list.iter().zip(&back) {
        if let Some(e) = template_diff(&centred(a), b) {
            panic!("{set} / {name}: {e}")
        }
    }
    back
}

#[test]
fn every_builtin_template_set_exports_as_chemdraw_templates_and_reads_back_identically() {
    let palettes = crate::templates::palettes();
    assert!(palettes.len() >= 8);
    for (name, list) in palettes {
        round_trip(name, list);
        // ChemDraw's layout: one page per pane, exactly rows × columns
        // pages, each template in one group, then the grid.
        let (bytes, _) = set_ctp(list).unwrap();
        assert_eq!(crate::cdx::unknown_objects(&bytes), 0);
        let xml = crate::cdx::to_cdxml(&bytes).unwrap();
        let doc = parse(&xml);
        let root = doc.root_element();
        let (rows, cols) = item_export::grid(list.len());
        let pages: Vec<_> = root.children().filter(|c| c.has_tag_name("page")).collect();
        assert_eq!(pages.len(), rows * cols, "{name}");
        let grid = root.children().find(|c| c.has_tag_name("templategrid")).unwrap();
        assert_eq!(grid.attribute("NumRows"), Some(rows.to_string().as_str()));
        assert_eq!(grid.attribute("NumColumns"), Some(cols.to_string().as_str()));
        assert_eq!(grid.attribute("Extent"), Some("2.75 2.75"));
        for (i, page) in pages.iter().enumerate() {
            let groups: Vec<_> = page.children().filter(|c| c.is_element()).collect();
            if i < list.len() {
                assert_eq!(groups.len(), 1, "{name} page {i}");
                assert!(groups[0].has_tag_name("group"));
                assert_eq!(groups[0].attribute(item_export::NAME_ATTR), Some(list[i].0.as_str()));
            } else {
                assert!(groups.is_empty())
            }
        }
        // The style is ChemDraw's New Document: 30 pt bonds.
        assert_eq!(root.attribute("BondLength"), Some("30"));
    }
}

#[test]
fn templates_with_drawings_arrows_and_odd_names_round_trip() {
    let mut list: Vec<(String, Doc)> = crate::templates::palettes()[0].1.iter().take(3).cloned().collect();
    // A reaction arrow template and a shape template.
    let mut arrow = Doc::default();
    arrow.arrows.push(crate::arrows::Shaft::from((emath::vec2(0., 0.), emath::vec2(96., 0.))));
    list.push(("Arrow".into(), arrow));
    let shapes = crate::templates::palettes().iter().flat_map(|p| p.1.iter()).find(|t| !t.1.figures.is_empty()).cloned();
    if let Some(s) = shapes {
        list.push(s)
    }
    list.push(("Ünïcode & <name> \"quoted\"".into(), Doc::from_smiles("CC(=O)O").unwrap()));
    list[0].0 = "  padded  ".into();
    let back = round_trip("Odd", &list[1..]);
    assert_eq!(back.len(), list.len() - 1);
    // An empty template is left out; an empty set is refused.
    let mut with_empty = list[1..3].to_vec();
    with_empty.insert(1, ("Nothing".into(), Doc::default()));
    let (bytes, n) = set_ctp(&with_empty).unwrap();
    assert_eq!(n, 2);
    assert_eq!(migrate::templates("x", &bytes).unwrap().len(), 2);
    assert!(set_ctp(&[("Nothing".into(), Doc::default())]).is_err());
    assert!(set_ctp(&[]).is_err());
    // Exported, then imported like a ChemDraw template document (a
    // template set keeps structures only).
    let dir = scratch("sets");
    let path = dir.join("My set.ctp");
    let structures: Vec<(String, Doc)> = list.iter().filter(|t| t.1.arrows.is_empty() && t.1.figures.is_empty()).cloned().collect();
    assert_eq!(item_export::export_set(&path, &structures).unwrap(), structures.len());
    let (name, count) = migrate::import_templates_in(&dir.join("template sets"), &path).unwrap();
    assert_eq!((name.as_str(), count), ("My set", structures.len()));
    let set = migrate::load_sets_in(&dir.join("template sets"));
    let mut names: Vec<&str> = set[0].1.iter().map(|t| t.0.as_str()).collect();
    let mut want: Vec<&str> = structures.iter().map(|t| t.0.trim()).collect();
    names.sort();
    want.sort();
    assert_eq!(names, want);
    let _ = std::fs::remove_dir_all(&dir);
}

#[test]
fn every_installed_chemdraw_template_document_survives_read_write_read() {
    let Some(dir) = chemdraw_items() else { return };
    let list = files(&dir, "ctp");
    assert_eq!(list.len(), 29);
    let mut total = 0;
    let mut open = vec![];
    for p in &list {
        let name = migrate::item_name(p);
        let original = std::fs::read(p).unwrap();
        let (a, _) = migrate::templates_report(&name, &original).unwrap();
        // Written with the document's own settings (a template keeps its
        // geometry, not the settings its line widths are relative to).
        let xml = migrate::cdxml_text(&original).unwrap();
        let style = crate::cdxml_doc::style_from(roxmltree::Document::parse(&xml).unwrap().root_element());
        // Templates are read centred already.
        let (bytes, n) = item_export::set_ctp_styled(&a, &style).unwrap_or_else(|e| panic!("{name}: {e}"));
        assert_eq!(n, a.len(), "{name}");
        let (b, skipped) = migrate::templates_report(&name, &bytes).unwrap();
        assert_eq!(skipped, 0, "{name}");
        assert_eq!(a.iter().map(|t| &t.0).collect::<Vec<_>>(), b.iter().map(|t| &t.0).collect::<Vec<_>>(), "{name}");
        for ((t, x), (_, y)) in a.iter().zip(&b) {
            if let Some(e) = template_diff(x, y) {
                open.push(format!("{name} / {t}: {e}"))
            }
        }
        total += a.len();
    }
    assert!(open.is_empty(), "{} open differences:\n{}", open.len(), open.join("\n"));
    assert!(total > 500, "{total}");
}

#[test]
fn the_file_menu_offers_both_exports() {
    let e = crate::editor::Editor::default();
    let file = menu_layout(&e, Menu::File);
    let sheets = flat_acts(submenu(&file, "Style Sheets").unwrap());
    assert!(sheets.iter().any(|a| a.0 == "Export as ChemDraw Style Sheet…" && a.1 == Act::Migrate(MAct::ExportStyleSheet) && a.2));
    let export = flat_acts(submenu(&file, "Export Template Set as ChemDraw Templates").unwrap());
    let names = migrate::strip_names();
    assert_eq!(export.len(), names.len());
    for (a, n) in export.iter().zip(&names) {
        assert_eq!(a.0, format!("{n}…"));
        assert_eq!(a.1, Act::Migrate(MAct::ExportSet(n.clone())));
        // Every offered set has templates to export.
        assert!(item_export::set_entries(n).is_some_and(|l| !l.is_empty()), "{n}");
    }
    assert!(item_export::set_entries("No such set").is_none());
}

#[test]
fn template_grids_are_about_square() {
    assert_eq!(item_export::grid(1), (1, 1));
    assert_eq!(item_export::grid(20), (4, 5));
    assert_eq!(item_export::grid(30), (5, 6));
    assert_eq!(item_export::grid(42), (6, 7));
    assert_eq!(item_export::grid(1000), (112, 9));
    let _ = DrawingStyle::default();
}

/// The files the lead opens in ChemDraw (OUT = folder): one style sheet per
/// built-in style and the built-in template sets.
#[test]
#[ignore]
fn write_files_for_the_chemdraw_check() {
    let out = PathBuf::from(std::env::var("OUT").expect("OUT"));
    std::fs::create_dir_all(&out).unwrap();
    for s in builtin_sheets() {
        let stem: String = s.name.chars().map(|c| if c.is_alphanumeric() || " -_.(),".contains(c) { c } else { '_' }).collect();
        item_export::export_sheet(&out.join(format!("{stem}.cds")), &s).unwrap();
    }
    for (name, list) in crate::templates::palettes() {
        let stem: String = name.chars().map(|c| if c.is_alphanumeric() || " -_.(),".contains(c) { c } else { '_' }).collect();
        item_export::export_set(&out.join(format!("Bondpaper {stem}.ctp")), list).unwrap();
    }
}
