//! R11-3: Document Properties in ChemDraw's file form. Ground truth is
//! fixture 33 (tests/fixtures/chemdraw_authored/33_document_properties,
//! saved by ChemDraw 23): CDXML `<DocumentProperties><Property id Name Rule
//! Type>value</Property></DocumentProperties>` as the last child of
//! `<CDXML>`, CDX objects 0x8030 (id 0) and 0x8031 with Name 0x0008,
//! Rule 0x1600 (Optional 0, Recommended 1, Required 2), Type 0x1601
//! (String 0, Integer 1, Float 2) and the value 0x1602.
use crate::{
    commands::Cmd,
    docprops::{DocProperty, PropRule, PropType, RecommendedAnswer},
    editor::Editor,
    model::Doc,
};
use eframe::egui::Context;
use std::path::PathBuf;

fn fixture(ext: &str) -> PathBuf {
    PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("tests/fixtures/chemdraw_authored").join(format!("33_document_properties.{ext}"))
}

/// What the lead entered in ChemDraw's Document Properties dialog.
fn expected() -> Vec<DocProperty> {
    vec![
        DocProperty::new("Project", PropType::String, "Bondpaper fixture", PropRule::Required),
        DocProperty::new("Batch", PropType::WholeNumber, "42", PropRule::Recommended),
        DocProperty::new("Yield", PropType::Decimal, "87.5", PropRule::Optional),
        DocProperty::new("Notebook", PropType::String, "", PropRule::Recommended),
    ]
}

/// One property of every type with every rule, plus awkward values.
fn bondpaper_list() -> Vec<DocProperty> {
    let mut v = vec![];
    for (i, t) in PropType::ALL.into_iter().enumerate() {
        for (j, r) in PropRule::ALL.into_iter().enumerate() {
            let value = match t {
                PropType::WholeNumber => format!("-{}", 10 * i + j),
                PropType::Decimal => format!("{i}.{j}5e-3"),
                _ => format!("Text & <{i}{j}> \"quoted\" 'apos'"),
            };
            v.push(DocProperty::new(&format!("{} {}", t.name(), r.name()), t, &value, r));
        }
    }
    v.push(DocProperty::new("Empty optional", PropType::String, "", PropRule::Optional));
    v.push(DocProperty::new("Unicode αβ → °C", PropType::String, "  spaced  é ü 化合物 ", PropRule::Optional));
    v.push(DocProperty::new("Big", PropType::WholeNumber, "9223372036854775807", PropRule::Optional));
    v
}

/// The document's 0x8030 object (its whole record, children included),
/// object ids zeroed. ChemDraw pads the file after the document, so the
/// object is found by walking its records.
fn properties_bytes(cdx: &[u8]) -> Vec<u8> {
    let at = cdx.windows(6).rposition(|w| w == [0x30, 0x80, 0, 0, 0, 0]).expect("DocumentProperties object (0x8030, id 0)");
    let mut v = cdx[at..].to_vec();
    let mut i = 6;
    let mut depth = 1;
    while depth > 0 {
        let t = u16::from_le_bytes([v[i], v[i + 1]]);
        i += 2;
        if t == 0 {
            depth -= 1;
            continue;
        }
        if t & 0x8000 != 0 {
            assert_eq!(t, 0x8031, "only Property objects inside");
            v[i..i + 4].fill(0);
            i += 4;
            depth += 1;
            continue;
        }
        let n = u16::from_le_bytes([v[i], v[i + 1]]) as usize;
        i += 2 + n;
    }
    v.truncate(i);
    // The collection is the document's last child.
    assert_eq!(&cdx[at + i..at + i + 2], &[0, 0], "document ends after the collection");
    v
}

#[test]
fn fixture_33_reads_every_property_from_cdxml_and_cdx() {
    let xml = std::fs::read_to_string(fixture("cdxml")).unwrap();
    let d = Doc::parse(&xml, "cdxml").unwrap();
    assert_eq!(d.properties, expected());
    let cdx = std::fs::read(fixture("cdx")).unwrap();
    let d = Doc::from_cdx(&cdx).unwrap();
    assert_eq!(d.properties, expected());
    // Nothing in either file is left unread.
    assert_eq!(crate::savefmt::unread_cdxml(&xml), None);
    assert_eq!(crate::cdx::unknown_objects(&cdx), 0);
    // The CDX decodes to ChemDraw's CDXML form.
    let decoded = crate::cdx::to_cdxml(&cdx).unwrap();
    let t = roxmltree::Document::parse(&decoded).unwrap();
    let dp = t.root_element().last_element_child().unwrap();
    assert_eq!(dp.tag_name().name(), "DocumentProperties");
    assert_eq!(dp.attribute("id"), None);
    let first = dp.first_element_child().unwrap();
    assert_eq!(
        (first.attribute("id"), first.attribute("Name"), first.attribute("Rule"), first.attribute("Type"), first.text()),
        (Some("7"), Some("Project"), Some("Required"), Some("String"), Some("Bondpaper fixture"))
    );
}

#[test]
fn written_cdxml_has_chemdraws_document_properties_last() {
    let mut d = Doc::from_smiles("CCO").unwrap();
    d.properties = expected();
    let xml = d.cdxml();
    assert!(!xml.contains("<property"), "no old form: {xml}");
    let t = roxmltree::Document::parse(&xml).unwrap();
    let root = t.root_element();
    let dp = root.last_element_child().unwrap();
    assert_eq!(dp.tag_name().name(), "DocumentProperties");
    assert_eq!(dp.attributes().count(), 0);
    let rows: Vec<_> = dp
        .children()
        .filter(|c| c.is_element())
        .map(|p| {
            assert_eq!(p.tag_name().name(), "Property");
            let names: Vec<&str> = p.attributes().map(|a| a.name()).collect();
            assert_eq!(names, ["id", "Name", "Rule", "Type"]);
            assert!(p.attribute("id").unwrap().parse::<u32>().is_ok());
            (p.attribute("Name").unwrap(), p.attribute("Rule").unwrap(), p.attribute("Type").unwrap(), p.text().unwrap_or(""))
        })
        .collect();
    // The same rows as the ChemDraw-written fixture.
    let f = std::fs::read_to_string(fixture("cdxml")).unwrap();
    let ft = roxmltree::Document::parse_with_options(&f, roxmltree::ParsingOptions { allow_dtd: true, ..Default::default() }).unwrap();
    let fdp = ft.root_element().last_element_child().unwrap();
    let frows: Vec<_> = fdp
        .children()
        .filter(|c| c.is_element())
        .map(|p| (p.attribute("Name").unwrap(), p.attribute("Rule").unwrap(), p.attribute("Type").unwrap(), p.text().unwrap_or("")))
        .collect();
    assert_eq!(rows, frows);
    // Object ids are unique in the document (font ids are their own).
    let mut ids: Vec<&str> = root.descendants().filter(|n| !n.has_tag_name("font")).filter_map(|n| n.attribute("id")).collect();
    let n = ids.len();
    ids.sort_unstable();
    ids.dedup();
    assert_eq!(ids.len(), n, "{xml}");
    // A document without properties writes no element.
    assert!(!Doc::from_smiles("CCO").unwrap().cdxml().contains("DocumentProperties"));
}

#[test]
fn written_cdx_matches_chemdraws_bytes() {
    let mut d = Doc::from_smiles("CCO").unwrap();
    d.properties = expected();
    let ours = d.to_cdx().unwrap();
    let theirs = std::fs::read(fixture("cdx")).unwrap();
    assert_eq!(properties_bytes(&ours), properties_bytes(&theirs));
    // And Bondpaper's resave of the fixture keeps them byte for byte too.
    let back = Doc::from_cdx(&theirs).unwrap().to_cdx().unwrap();
    assert_eq!(properties_bytes(&back), properties_bytes(&theirs));
}

#[test]
fn bondpaper_properties_round_trip_through_cdxml_and_cdx() {
    let mut d = Doc::from_smiles("c1ccccc1C(=O)O").unwrap();
    d.properties = bondpaper_list();
    crate::docprops::sanitize(&mut d);
    assert_eq!(d.properties, bondpaper_list(), "nothing cleaned away");
    let via_xml = Doc::parse(&d.cdxml(), "cdxml").unwrap();
    assert_eq!(via_xml.properties, d.properties);
    let via_cdx = Doc::from_cdx(&d.to_cdx().unwrap()).unwrap();
    assert_eq!(via_cdx.properties, d.properties);
    // Twice through, and through both in turn.
    let again = Doc::parse(&via_cdx.cdxml(), "cdxml").unwrap();
    assert_eq!(again.properties, d.properties);
    let again = Doc::from_cdx(&again.to_cdx().unwrap()).unwrap();
    assert_eq!(again.properties, d.properties);
    // Through the save encoder Bondpaper uses for files.
    for ext in ["cdxml", "cdx"] {
        let bytes = crate::savefmt::encode(&d, ext, true, "").unwrap();
        let back = if ext == "cdx" { Doc::from_cdx(&bytes).unwrap() } else { Doc::parse(&String::from_utf8(bytes).unwrap(), "cdxml").unwrap() };
        assert_eq!(back.properties, d.properties, "{ext}");
    }
    // A ChemDraw document edited in Bondpaper writes its edited list.
    let mut f = Doc::parse(&std::fs::read_to_string(fixture("cdxml")).unwrap(), "cdxml").unwrap();
    f.properties[3].value = "NB-7/12".into();
    f.properties.push(DocProperty::new("Added", PropType::Decimal, "-1.5", PropRule::Required));
    let xml = f.cdxml();
    assert_eq!(xml.matches("<DocumentProperties>").count(), 1, "{xml}");
    assert_eq!(Doc::parse(&xml, "cdxml").unwrap().properties, f.properties);
    assert_eq!(Doc::from_cdx(&f.to_cdx().unwrap()).unwrap().properties, f.properties);
}

#[test]
fn older_bondpaper_form_and_odd_chemdraw_tokens_are_read() {
    // Bondpaper's form up to R10 (page children).
    let old = r#"<CDXML><page id="1"><property id="2" Name="Batch" Type="Whole Number" Value="12" Rule="Required" Required="yes"/><property id="3" Name="Old" Type="Number" Value="1.25" Required="no"/></page></CDXML>"#;
    let d = Doc::parse(old, "cdxml").unwrap();
    assert_eq!(
        d.properties,
        vec![
            DocProperty::new("Batch", PropType::WholeNumber, "12", PropRule::Required),
            DocProperty::new("Old", PropType::Decimal, "1.25", PropRule::Optional),
        ]
    );
    // Written back in ChemDraw's form.
    let xml = d.cdxml();
    assert!(xml.contains(r#"Name="Old" Rule="Optional" Type="Float">1.25</Property>"#), "{xml}");
    // Tokens ChemDraw does not write: rule Optional, type String; no
    // name: dropped; escaped and empty text.
    let odd = r#"<CDXML><page id="1"/><DocumentProperties><Property id="5" Name="A" Rule="Sometimes" Type="Blob">x &amp; y</Property><Property id="6" Rule="Required" Type="Integer">1</Property><Property id="7" Name="B"/></DocumentProperties></CDXML>"#;
    let d = Doc::parse(odd, "cdxml").unwrap();
    assert_eq!(
        d.properties,
        vec![
            DocProperty::new("A", PropType::String, "x & y", PropRule::Optional),
            DocProperty::new("B", PropType::String, "", PropRule::Optional),
        ]
    );
}

fn scratch(name: &str) -> PathBuf {
    let dir = std::env::temp_dir().join(format!("bondpaper_r11_3_{name}_{}", std::process::id()));
    let _ = std::fs::remove_dir_all(&dir);
    std::fs::create_dir_all(&dir).unwrap();
    dir
}

#[test]
fn save_asks_when_recommended_properties_are_empty() {
    let ctx = Context::default();
    let dir = scratch("save");
    let path = dir.join("x.cdxml");
    std::fs::write(&path, Doc::from_smiles("CCO").unwrap().cdxml()).unwrap();
    let mut e = Editor::default();
    e.load(path.clone()).unwrap();
    let before = std::fs::read_to_string(&path).unwrap();
    e.set_doc_properties(vec![
        DocProperty::new("Project", PropType::String, "P1", PropRule::Required),
        DocProperty::new("Notebook", PropType::String, "", PropRule::Recommended),
    ]);
    // Save asks; Cancel leaves the file alone.
    e.exec(Cmd::Save, &ctx);
    let q = e.r55.recommended.clone().expect("question");
    assert_eq!(q.names, ["Notebook"]);
    assert!(e.r55.props.is_none());
    assert!(e.r55.modal());
    e.answer_recommended(RecommendedAnswer::Cancel);
    assert!(e.r55.recommended.is_none());
    assert_eq!(std::fs::read_to_string(&path).unwrap(), before);
    // Save Anyway writes the file with the empty property.
    e.exec(Cmd::Save, &ctx);
    e.answer_recommended(RecommendedAnswer::SaveAnyway);
    assert!(!e.r55.past_recommended, "the confirmation is for one save");
    let saved = Doc::parse(&std::fs::read_to_string(&path).unwrap(), "cdxml").unwrap();
    assert_eq!(saved.properties, e.doc.properties);
    // Fill In opens the dialog holding the save; OK with the value filled
    // in saves without asking again.
    let mut rows = e.doc.properties.clone();
    rows[0].value = "P2".into();
    e.set_doc_properties(rows);
    e.exec(Cmd::Save, &ctx);
    e.answer_recommended(RecommendedAnswer::FillIn);
    let mut draft = e.r55.props.take().expect("dialog");
    assert!(draft.save.is_some());
    draft.rows[1].value = "NB-1".into();
    assert!(e.finish_doc_properties(draft));
    assert!(e.r55.recommended.is_none());
    let saved = Doc::parse(&std::fs::read_to_string(&path).unwrap(), "cdxml").unwrap();
    assert_eq!(saved.properties[1].value, "NB-1");
    assert_eq!(saved.properties[0].value, "P2");
    // Leaving it empty in the dialog also saves (the dialog showed it).
    let mut rows = e.doc.properties.clone();
    rows[1].value.clear();
    rows[0].value.clear();
    e.set_doc_properties(rows);
    e.exec(Cmd::Save, &ctx);
    assert!(e.r55.recommended.is_none(), "an empty Required property comes first");
    let mut draft = e.r55.props.take().expect("dialog");
    draft.rows[0].value = "P3".into();
    assert!(e.finish_doc_properties(draft));
    assert!(e.r55.recommended.is_none());
    let saved = Doc::parse(&std::fs::read_to_string(&path).unwrap(), "cdxml").unwrap();
    assert_eq!((saved.properties[0].value.as_str(), saved.properties[1].value.as_str()), ("P3", ""));
    // The question draws.
    e.exec(Cmd::Save, &ctx);
    assert!(e.r55.recommended.is_some());
    let _ = ctx.run(Default::default(), |c| e.doc_properties_ui(c));
    assert!(e.r55.recommended.is_some());
    let _ = std::fs::remove_dir_all(&dir);
}

/// Writes the files the lead opens in ChemDraw (File ▸ Document
/// Properties should list the same rows). Run with
/// `OUT=<folder> cargo test --release write_chemdraw_check_files -- --ignored`.
#[test]
#[ignore]
fn write_chemdraw_check_files() {
    let out = PathBuf::from(std::env::var("OUT").expect("OUT"));
    std::fs::create_dir_all(&out).unwrap();
    let mut d = Doc::from_smiles("CCO").unwrap();
    d.properties = vec![
        DocProperty::new("Project", PropType::String, "Bondpaper written", PropRule::Required),
        DocProperty::new("Batch", PropType::WholeNumber, "-17", PropRule::Recommended),
        DocProperty::new("Yield", PropType::Decimal, "0.125", PropRule::Optional),
        DocProperty::new("Notebook", PropType::String, "", PropRule::Recommended),
        DocProperty::new("Solvent & notes", PropType::String, "EtOH <dry> \"99%\" é", PropRule::Optional),
    ];
    std::fs::write(out.join("r11_3_bondpaper_properties.cdxml"), crate::savefmt::encode(&d, "cdxml", true, "").unwrap()).unwrap();
    std::fs::write(out.join("r11_3_bondpaper_properties.cdx"), crate::savefmt::encode(&d, "cdx", true, "").unwrap()).unwrap();
    // The ChemDraw fixture resaved by Bondpaper.
    let f = Doc::parse(&std::fs::read_to_string(fixture("cdxml")).unwrap(), "cdxml").unwrap();
    std::fs::write(out.join("r11_3_fixture33_resaved.cdxml"), crate::savefmt::encode(&f, "cdxml", true, "").unwrap()).unwrap();
    let f = Doc::from_cdx(&std::fs::read(fixture("cdx")).unwrap()).unwrap();
    std::fs::write(out.join("r11_3_fixture33_resaved.cdx"), crate::savefmt::encode(&f, "cdx", true, "").unwrap()).unwrap();
}
