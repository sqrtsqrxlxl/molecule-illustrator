//! R11-0 leftovers of round 11 wave 1.
//!
//! - A ChemDraw text object's own `CaptionFont`/`LabelFont`, and the runs
//!   inside an expanded label's structure, keep their font by name
//!   (`crate::kept_fonts`); before, they were written as Arial (the a4
//!   differ's `t CaptionFont` row in 5 + 2 corpus files, a2's
//!   `renumber_inner` limitation).
//! - The ChemDraw-authored fixture check (`tests_r7_3`) compares Document
//!   Properties one by one, and runs on fixture 33.
//!
//! The fixtures here are hand-written in ChemDraw's form; nothing is copied
//! from the installed files.
use crate::model::Doc;
use std::collections::HashMap;
use std::path::PathBuf;

pub(crate) const FONTS: &str = r#"<CDXML BondLength="14.4" LabelFont="3" LabelSize="10" CaptionFont="3" CaptionSize="10"><fonttable><font id="3" charset="iso-8859-1" name="Arial"/><font id="4" charset="iso-8859-1" name="Times New Roman"/></fonttable><colortable><color r="1" g="1" b="1"/><color r="0" g="0" b="0"/></colortable><page id="1"><t id="20" p="100 40" CaptionFont="4" CaptionSize="12" CaptionFace="1" Justification="Center"><s font="4" size="12" face="1" color="0">Table 1</s></t><group id="30"><t id="31" p="100 80" CaptionFont="4" LabelFont="4"><s font="3" size="10" color="0">grouped</s></t><t id="32" p="100 100"><s font="3" size="10" color="0">other</s></t></group><fragment id="40"><n id="41" p="0 0"/><n id="42" p="30 0" NodeType="Nickname"><fragment id="50"><n id="51" p="30 0" Element="8"><t p="30 0" LabelFont="4"><s font="4" size="10" face="96">O</s></t></n><n id="52" p="45 -26"/><n id="59" NodeType="ExternalConnectionPoint" p="0 0"/><b id="60" B="59" E="51"/><b id="61" B="51" E="52"/></fragment><t p="30 0"><s font="4" size="10" face="96">OMe</s></t></n><b id="70" B="41" E="42"/></fragment></page></CDXML>"#;

/// The font name each element of `xml` that matches `pick` gives in
/// attribute `attr`, through the file's own font table.
fn fonts_of(xml: &str, attr: &str, pick: &dyn Fn(roxmltree::Node) -> bool) -> Vec<String> {
    let x = roxmltree::Document::parse(xml).unwrap();
    let table: HashMap<&str, &str> =
        x.descendants().filter(|n| n.has_tag_name("font")).filter_map(|n| Some((n.attribute("id")?, n.attribute("name")?))).collect();
    x.descendants()
        .filter(|n| n.is_element() && pick(*n))
        .filter_map(|n| n.attribute(attr))
        .map(|id| table.get(id).map_or(format!("(id {id} not in the table)"), |s| s.to_string()))
        .collect()
}

fn text_of(n: roxmltree::Node) -> String {
    n.descendants().filter(|c| c.is_text()).map(|c| c.text().unwrap_or("")).collect()
}

fn round_trips(xml: &str) -> Vec<(&'static str, String)> {
    let d = Doc::xml_report(xml).unwrap().0;
    let once = d.cdxml();
    let via_cdx = Doc::from_cdx(&d.to_cdx().unwrap()).unwrap().cdxml();
    // (And a .bond file in between.)
    let bond: Doc = serde_json::from_str(&serde_json::to_string(&d).unwrap()).unwrap();
    vec![("cdxml", once), ("cdx", via_cdx), ("bond", bond.cdxml())]
}

#[test]
fn a_captions_own_font_is_kept_by_name() {
    for (path, out) in round_trips(FONTS) {
        fn caption(t: &'static str) -> impl Fn(roxmltree::Node) -> bool {
            move |n| n.has_tag_name("t") && text_of(n) == t
        }
        assert_eq!(fonts_of(&out, "CaptionFont", &caption("Table 1")), ["Times New Roman"], "{path}: {out}");
        assert_eq!(fonts_of(&out, "CaptionFont", &caption("grouped")), ["Times New Roman"], "{path}");
        assert_eq!(fonts_of(&out, "LabelFont", &caption("grouped")), ["Times New Roman"], "{path}");
        // A caption that named no font of its own still names none.
        assert!(fonts_of(&out, "CaptionFont", &caption("other")).is_empty(), "{path}");
        // Its runs keep theirs (R11-2).
        fn run(t: &'static str) -> impl Fn(roxmltree::Node) -> bool {
            move |n| n.has_tag_name("s") && text_of(n) == t
        }
        assert_eq!(fonts_of(&out, "font", &run("Table 1")), ["Times New Roman"], "{path}");
        assert_eq!(fonts_of(&out, "font", &run("grouped")), ["Arial"], "{path}");
    }
}

#[test]
fn an_expanded_labels_inner_runs_keep_their_font() {
    for (path, out) in round_trips(FONTS) {
        let x = roxmltree::Document::parse(&out).unwrap();
        let nick = x.descendants().find(|n| n.attribute("NodeType") == Some("Nickname")).unwrap_or_else(|| panic!("{path}: {out}"));
        assert!(nick.children().any(|c| c.has_tag_name("fragment")), "{path}: the inner structure is written");
        let inner = |n: roxmltree::Node| n.has_tag_name("s") && n.ancestors().filter(|a| a.has_tag_name("fragment")).count() >= 2;
        assert_eq!(fonts_of(&out, "font", &inner), ["Times New Roman"], "{path}: {out}");
        let inner_t = |n: roxmltree::Node| n.has_tag_name("t") && n.ancestors().filter(|a| a.has_tag_name("fragment")).count() >= 2;
        assert_eq!(fonts_of(&out, "LabelFont", &inner_t), ["Times New Roman"], "{path}");
    }
}

#[test]
fn an_edited_caption_follows_the_model() {
    let mut d = Doc::xml_report(FONTS).unwrap().0;
    let k = d.notes.iter().position(|c| c.1 == "Table 1").unwrap();
    d.notes[k].1 = "Table 2".into();
    let out = d.cdxml();
    // Its runs and font are now Bondpaper's; no stale font id is written.
    for id in fonts_of(&out, "CaptionFont", &|n| n.has_tag_name("t")) {
        assert!(!id.starts_with("(id"), "{id}: {out}")
    }
    for id in fonts_of(&out, "font", &|n| n.has_tag_name("s")) {
        assert!(!id.starts_with("(id"), "{id}: {out}")
    }
    assert!(!out.contains("@font:"), "{out}");
}

#[test]
fn bondpapers_own_captions_name_no_caption_font() {
    let d = Doc::xml_report(FONTS).unwrap().0;
    let mine = Doc::xml_report(&d.cdxml()).unwrap().0.cdxml();
    let mut fresh = Doc::default();
    fresh.notes.push(crate::captions::Caption::plain(eframe::egui::vec2(10., 10.), "new".into()));
    let out = fresh.cdxml();
    assert!(fonts_of(&out, "CaptionFont", &|n| n.has_tag_name("t")).is_empty(), "{out}");
    assert!(!mine.contains("@font:"));
}

// ------------------------------------------------- brackets, properties

/// A bracketed group as ChemDraw wrote one in b-Cypermethrin: a repeat
/// count and no usage (hand-written, R11-0).
pub(crate) const BRACKET: &str = r#"<?xml version="1.0" encoding="UTF-8"?>
<CDXML BondLength="14.4" LineWidth="0.6"><page id="1"><fragment id="10"><n id="11" p="100 100"/><n id="12" p="114.4 100"/><b id="13" B="11" E="12"/></fragment>
<graphic id="20" GraphicType="Bracket" BracketType="Square" LipSize="60" BoundingBox="130 80 130 120"/>
<graphic id="21" GraphicType="Bracket" BracketType="Square" LipSize="60" BoundingBox="85 120 85 80"/>
<bracketedgroup id="30" BracketedObjectIDs="11 12" RepeatCount="2"><bracketattachment id="31" GraphicID="20"/><bracketattachment id="32" GraphicID="21"/></bracketedgroup></page></CDXML>"#;

fn group_attrs(xml: &str) -> (Option<String>, Option<String>) {
    let x = roxmltree::Document::parse(xml).unwrap();
    let g = x.descendants().find(|n| n.has_tag_name("bracketedgroup")).unwrap_or_else(|| panic!("{xml}"));
    (g.attribute("BracketUsage").map(String::from), g.attribute("RepeatCount").map(String::from))
}

#[test]
fn a_bracketed_group_without_a_usage_keeps_its_repeat_count() {
    use crate::brackets::{bracket, set_usage, Usage};
    let d = Doc::xml_report(BRACKET).unwrap().0;
    let b = d.figures.iter().find_map(bracket).unwrap();
    assert_eq!((b.usage, b.no_usage, b.kept_count), (Usage::Unspecified, true, Some(2)));
    for (path, out) in round_trips(BRACKET) {
        assert_eq!(group_attrs(&out), (None, Some("2".into())), "{path}: {out}");
    }
    // A usage chosen in Bondpaper is written, and the stale count is not.
    let mut e = d.clone();
    let k = e.figures.iter().position(|f| bracket(f).is_some()).unwrap();
    set_usage(&mut e.figures[k], Usage::Sru);
    assert_eq!(group_attrs(&e.cdxml()), (Some("SRU".into()), None));
    set_usage(&mut e.figures[k], Usage::Multiple(3));
    assert_eq!(group_attrs(&e.cdxml()), (Some("MultipleGroup".into()), Some("3".into())));
    // ChemDraw's explicit usages are unchanged.
    let multiple = BRACKET.replace(r#" RepeatCount="2""#, r#" BracketUsage="MultipleGroup" RepeatCount="4""#);
    let m = Doc::xml_report(&multiple).unwrap().0;
    assert_eq!(group_attrs(&m.cdxml()), (Some("MultipleGroup".into()), Some("4".into())));
    let unspecified = BRACKET.replace(r#" RepeatCount="2""#, r#" BracketUsage="Unspecified""#);
    let u = Doc::xml_report(&unspecified).unwrap().0;
    assert_eq!(group_attrs(&u.cdxml()), (Some("Unspecified".into()), None));
}

#[test]
fn chemical_properties_are_written_in_chemdraws_attribute_order() {
    let d = Doc::xml_report(crate::tests_r11_l::PEPTIDE).unwrap().0;
    let out = d.cdxml();
    let x = roxmltree::Document::parse(&out).unwrap();
    let order = ["id", "ChemicalPropertyDisplayID", "Name", "ChemicalPropertyIsActive", "ChemicalPropertyType", "PositioningType", "PositioningOffset", "BasisObjects"];
    let mut seen = 0;
    for c in x.descendants().filter(|n| n.has_tag_name("chemicalproperty")) {
        let names: Vec<&str> = c.attributes().map(|a| a.name()).filter(|n| order.contains(n)).collect();
        let mut sorted = names.clone();
        sorted.sort_by_key(|n| order.iter().position(|o| o == n));
        assert_eq!(names, sorted, "{out}");
        seen += 1;
    }
    assert!(seen >= 3, "{out}");
}

// ------------------------------------------------- authored fixture 33

fn authored(name: &str) -> PathBuf {
    PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("tests/fixtures/chemdraw_authored").join(name)
}

/// tests_r7_3's fixture check runs on fixture 33 with its expected row,
/// and catches a property that changes or goes missing.
#[test]
fn authored_fixture_33_is_checked_property_by_property() {
    let tsv = std::fs::read_to_string(authored("expected.tsv")).unwrap();
    let rows = crate::tests_r7_3::expectations(&tsv);
    let row: Vec<(String, String)> = rows.iter().filter(|(n, _)| n == "33_document_properties").flat_map(|(_, kv)| kv.clone()).collect();
    assert_eq!(row, [("properties".to_string(), "4".to_string())]);
    for ext in ["cdxml", "cdx"] {
        let p = authored(&format!("33_document_properties.{ext}"));
        assert!(p.exists(), "{p:?}");
        assert_eq!(crate::tests_r7_3::check_authored(&p, &row), Vec::<String>::new(), "{ext}");
        // A wrong count is reported.
        assert_eq!(crate::tests_r7_3::check_authored(&p, &[("properties".into(), "5".into())]).len(), 1);
    }
    // The CDX and the CDXML read the same properties.
    let a = Doc::from_cdx(&std::fs::read(authored("33_document_properties.cdx")).unwrap()).unwrap();
    let b = Doc::xml_report(&std::fs::read_to_string(authored("33_document_properties.cdxml")).unwrap()).unwrap().0;
    assert_eq!(a.properties, b.properties);
    assert_eq!(a.properties.len(), 4);
    // A CDXML twin that differs only in one property's value is caught.
    let dir = std::env::temp_dir().join(format!("bondpaper-r110-{}", std::process::id()));
    std::fs::create_dir_all(&dir).unwrap();
    let cdx = dir.join("33.cdx");
    std::fs::copy(authored("33_document_properties.cdx"), &cdx).unwrap();
    std::fs::copy(authored("33_document_properties.cdxml"), dir.join("33.cdxml")).unwrap();
    assert_eq!(crate::tests_r7_3::check_twin(&cdx), None);
    let text = std::fs::read_to_string(authored("33_document_properties.cdxml")).unwrap();
    let changed = text.replacen(">42</Property>", ">43</Property>", 1);
    assert_ne!(changed, text);
    std::fs::write(dir.join("33.cdxml"), &changed).unwrap();
    assert!(crate::tests_r7_3::check_twin(&cdx).is_some());
    let _ = std::fs::remove_dir_all(&dir);
}
