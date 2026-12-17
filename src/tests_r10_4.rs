//! R10-4: Document Properties in ChemDraw's model (types String / Whole
//! Number / Decimal, rules Required / Recommended / Optional, a status
//! column, sorting), the upgrade of older files, and the round trip through
//! .bond, CDXML and CDX.
use crate::{
    commands::Cmd,
    docprops::{problems, sort_rows, suggestions, valid_decimal, valid_whole, Column, DocProperty, PropRule, PropType, Status},
    editor::Editor,
    model::Doc,
};
use eframe::egui::Context;

/// One property of every type with every rule (9 rows).
fn all_combinations() -> Vec<DocProperty> {
    let mut v = vec![];
    for (i, t) in PropType::ALL.into_iter().enumerate() {
        for (j, r) in PropRule::ALL.into_iter().enumerate() {
            let value = match t {
                PropType::WholeNumber => format!("-{}", 10 * i + j),
                PropType::Decimal => format!("{i}.{j}5"),
                _ => format!("Text & <{i}{j}> \"quoted\""),
            };
            v.push(DocProperty::new(&format!("{} {}", t.name(), r.name()), t, &value, r));
        }
    }
    v
}

fn scratch(name: &str) -> std::path::PathBuf {
    let dir = std::env::temp_dir().join(format!("bondpaper_r10_4_{name}_{}", std::process::id()));
    let _ = std::fs::remove_dir_all(&dir);
    std::fs::create_dir_all(&dir).unwrap();
    dir
}

#[test]
fn every_type_and_rule_round_trips_through_bond_cdxml_and_cdx() {
    let mut d = Doc::from_smiles("CCO").unwrap();
    d.properties = all_combinations();
    assert_eq!(d.properties.len(), 9);
    assert!(problems(&d.properties).is_empty(), "{:?}", problems(&d.properties));
    // .bond
    let json = serde_json::to_string(&d).unwrap();
    assert_eq!(Doc::parse(&json, "bond").unwrap().properties, d.properties);
    // CDXML: ChemDraw's form since R11-3 (rule by name, types String /
    // Integer / Float, the value as the element's text).
    let xml = d.cdxml();
    assert!(xml.contains(r#"Rule="Recommended" Type="Integer">-11</Property>"#), "{xml}");
    assert!(xml.contains(r#"Rule="Required" Type="Float">2.05</Property>"#), "{xml}");
    assert!(xml.contains(r#"Type="String""#) && xml.contains(r#"Rule="Optional""#));
    assert_eq!(Doc::parse(&xml, "cdxml").unwrap().properties, d.properties);
    // CDX
    let cdx = d.to_cdx().unwrap();
    assert_eq!(Doc::from_cdx(&cdx).unwrap().properties, d.properties);
    // And CDX → CDXML → .bond again.
    let again = Doc::from_cdx(&cdx).unwrap();
    let again = Doc::parse(&again.cdxml(), "cdxml").unwrap();
    assert_eq!(Doc::parse(&serde_json::to_string(&again).unwrap(), "bond").unwrap().properties, d.properties);
}

#[test]
fn values_are_checked_per_type() {
    for ok in ["0", "42", "-7", "+3", " 12 ", "9223372036854775807"] {
        assert!(valid_whole(ok), "{ok}");
    }
    for bad in ["", "1.0", "1e3", "12a", "--1", "+", "9223372036854775808", "٣"] {
        assert!(!valid_whole(bad), "{bad}");
    }
    for ok in ["0", "87.5", "-0.25", ".5", "1e-3", "+2.", "6.02E23"] {
        assert!(valid_decimal(ok), "{ok}");
    }
    for bad in ["", "inf", "NaN", "infinity", "1,5", "e", ".", "1.2.3", "1e999"] {
        assert!(!valid_decimal(bad), "{bad}");
    }
    let p = |t, v: &str, r| DocProperty::new("P", t, v, r);
    assert_eq!(p(PropType::String, "anything 1.2", PropRule::Optional).status(), Status::Ok);
    assert_eq!(p(PropType::WholeNumber, "1.5", PropRule::Optional).status(), Status::Invalid);
    assert_eq!(p(PropType::Decimal, "abc", PropRule::Recommended).status(), Status::Invalid);
    assert_eq!(p(PropType::Decimal, "", PropRule::Required).status(), Status::Missing);
    assert_eq!(p(PropType::Decimal, "  ", PropRule::Recommended).status(), Status::Suggested);
    assert_eq!(p(PropType::WholeNumber, "", PropRule::Optional).status(), Status::Ok);
    assert!(Status::Missing.blocks() && Status::Invalid.blocks());
    assert!(!Status::Suggested.blocks() && !Status::Ok.blocks());
    let rows = vec![
        p(PropType::WholeNumber, "1.5", PropRule::Optional),
        DocProperty::new("Q", PropType::String, "", PropRule::Required),
        DocProperty::new("R", PropType::Decimal, "", PropRule::Recommended),
    ];
    let msgs = problems(&rows);
    assert_eq!(msgs, vec!["P is not a whole number".to_string(), "Q is required".to_string()]);
    assert_eq!(suggestions(&rows), vec!["R".to_string()]);
}

#[test]
fn old_bond_and_cdxml_properties_are_upgraded() {
    // A .bond from before R10-4: Text/Number/Date and a Required flag.
    let mut v: serde_json::Value = serde_json::to_value(Doc::from_smiles("CCO").unwrap()).unwrap();
    v["properties"] = serde_json::json!([
        {"name": "Notebook", "kind": "Text", "value": "NB-1", "required": true},
        {"name": "Yield", "kind": "Number", "value": "87.5", "required": false},
        {"name": "Count", "kind": "Number", "value": "12", "required": true},
        {"name": "Empty", "kind": "Number", "value": "", "required": false},
        {"name": "Date", "kind": "Date", "value": "2026-12-16", "required": true},
        {"name": "Bare"}
    ]);
    let d = Doc::parse(&v.to_string(), "bond").unwrap();
    let got: Vec<_> = d.properties.iter().map(|p| (p.name.as_str(), p.kind, p.value.as_str(), p.rule, p.required)).collect();
    use PropRule::*;
    use PropType::*;
    assert_eq!(
        got,
        vec![
            ("Notebook", String, "NB-1", Some(Required), true),
            ("Yield", Decimal, "87.5", Some(Optional), false),
            ("Count", WholeNumber, "12", Some(Required), true),
            ("Empty", Decimal, "", Some(Optional), false),
            ("Date", String, "2026-12-16", Some(Required), true),
            ("Bare", String, "", Some(Optional), false),
        ]
    );
    // The migration function alone, as migrate.rs runs it.
    let mut list = vec![DocProperty { name: "N".into(), kind: Number, value: "-3".into(), required: false, rule: None }];
    crate::migrate::upgrade_doc_properties(&mut list);
    assert_eq!(list[0], DocProperty::new("N", WholeNumber, "-3", Optional));
    // A CDXML written before R10-4 (no Rule attribute). Bondpaper writes
    // ChemDraw's form since R11-3, so the older form is written by hand.
    let old = |attrs: &str| format!(r#"<CDXML><page id="1"><property id="2" Name="X" {attrs}/></page></CDXML>"#);
    let xml = old(r#"Type="Number" Value="1.25" Required="yes""#);
    assert_eq!(Doc::parse(&xml, "cdxml").unwrap().properties, vec![DocProperty::new("X", Decimal, "1.25", Required)]);
    // Rule wins over the Required flag when both are present.
    let xml = old(r#"Type="String" Value="1" Rule="Recommended" Required="yes""#);
    assert_eq!(Doc::parse(&xml, "cdxml").unwrap().properties[0].effective_rule(), Recommended);
}

#[test]
fn changing_a_rule_sticks() {
    let mut e = Editor { doc: Doc::from_smiles("CCO").unwrap(), ..Default::default() };
    e.set_doc_properties(vec![DocProperty::new("A", PropType::String, "", PropRule::Required)]);
    assert!(e.doc.properties[0].required);
    // Required → Optional as the dialog's Rule menu sets it.
    let mut rows = e.doc.properties.clone();
    rows[0].set_rule(PropRule::Optional);
    e.set_doc_properties(rows);
    assert_eq!(e.doc.properties[0].effective_rule(), PropRule::Optional);
    assert!(!e.doc.properties[0].required);
    let back = Doc::parse(&serde_json::to_string(&e.doc).unwrap(), "bond").unwrap();
    assert_eq!(back.properties[0].effective_rule(), PropRule::Optional);
    assert_eq!(e.menu_text(Cmd::Undo), "Undo Document Properties");
}

#[test]
fn columns_sort_both_ways() {
    let mut rows = vec![
        DocProperty::new("b", PropType::Decimal, "10", PropRule::Optional),
        DocProperty::new("A", PropType::WholeNumber, "", PropRule::Required),
        DocProperty::new("c", PropType::String, "9", PropRule::Recommended),
    ];
    let names = |r: &[DocProperty]| r.iter().map(|p| p.name.clone()).collect::<Vec<_>>().join("");
    sort_rows(&mut rows, Column::Name);
    assert_eq!(names(&rows), "Abc");
    sort_rows(&mut rows, Column::Name);
    assert_eq!(names(&rows), "cbA");
    sort_rows(&mut rows, Column::Rule);
    assert_eq!(names(&rows), "Acb");
    // Already in status order (missing required first): a second click
    // reverses it.
    sort_rows(&mut rows, Column::Status);
    assert_eq!(names(&rows), "cbA");
    // Numbers sort as numbers and before text: 9 < 10 < "" (already in
    // order, so this click reverses).
    sort_rows(&mut rows, Column::Value);
    assert_eq!(names(&rows), "Abc");
    // A total order on mixed values (no panic, every adjacent pair in order).
    let mut mixed: Vec<_> = ["10", "9", "1a", "", "b", "-2", "1a"]
        .iter()
        .map(|v| DocProperty::new(v, PropType::String, v, PropRule::Optional))
        .collect();
    sort_rows(&mut mixed, Column::Value);
    assert_eq!(mixed.iter().map(|p| p.value.as_str()).collect::<Vec<_>>(), ["-2", "9", "10", "", "1a", "1a", "b"]);
    sort_rows(&mut rows, Column::Type);
    assert_eq!(names(&rows), "bcA");
}

#[test]
fn required_blocks_save_recommended_does_not() {
    let ctx = Context::default();
    let dir = scratch("save");
    let path = dir.join("x.bond");
    std::fs::write(&path, serde_json::to_string(&Doc::from_smiles("CCO").unwrap()).unwrap()).unwrap();
    let mut e = Editor::default();
    e.load(path.clone()).unwrap();
    // An empty Recommended property: Save asks, and Save Anyway goes
    // ahead (R11-3; it went ahead silently before).
    e.set_doc_properties(vec![DocProperty::new("Notes", PropType::String, "", PropRule::Recommended)]);
    e.exec(Cmd::Save, &ctx);
    assert!(e.r55.props.is_none(), "no dialog for a recommended property");
    e.answer_recommended(crate::docprops::RecommendedAnswer::SaveAnyway);
    let saved = Doc::parse(&std::fs::read_to_string(&path).unwrap(), "bond").unwrap();
    assert_eq!(saved.properties, e.doc.properties);
    // An empty Required one: Save holds and opens the dialog.
    let mut rows = e.doc.properties.clone();
    rows.push(DocProperty::new("Batch", PropType::WholeNumber, "", PropRule::Required));
    e.set_doc_properties(rows);
    let before = std::fs::read_to_string(&path).unwrap();
    e.exec(Cmd::Save, &ctx);
    assert_eq!(std::fs::read_to_string(&path).unwrap(), before, "save waits");
    let mut draft = e.r55.props.take().expect("dialog");
    // A value of the wrong type still holds it.
    draft.rows[1].value = "7.5".into();
    assert!(!e.finish_doc_properties(draft.clone()));
    let mut draft = e.r55.props.take().unwrap();
    draft.rows[1].value = "7".into();
    assert!(e.finish_doc_properties(draft));
    let saved = Doc::parse(&std::fs::read_to_string(&path).unwrap(), "bond").unwrap();
    assert_eq!(saved.properties[1], DocProperty::new("Batch", PropType::WholeNumber, "7", PropRule::Required));
    // The dialog draws with its status column.
    e.open_doc_properties(None);
    let _ = ctx.run(Default::default(), |c| e.doc_properties_ui(c));
    assert!(e.r55.props.is_some());
    let _ = std::fs::remove_dir_all(&dir);
}
