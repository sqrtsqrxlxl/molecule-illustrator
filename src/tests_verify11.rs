//! Verify-11 fixes, each with a hand-written fixture in ChemDraw's CDXML
//! vocabulary: a terminus label's own text size, and a free lone pair
//! that stays in its ChemDraw group.
use crate::tests_r9_r::resaves;

fn doc(body: &str) -> String {
    format!(
        r#"<?xml version="1.0" encoding="UTF-8"?>
<CDXML BondLength="14.40" LabelFont="3" LabelSize="10" LabelFace="96" CaptionFont="3" CaptionSize="10">
<colortable><color r="1" g="1" b="1"/><color r="0" g="0" b="0"/></colortable>
<fonttable><font id="3" charset="iso-8859-1" name="Arial"/></fonttable>
<page id="1" BoundingBox="0 0 540 720">{body}</page></CDXML>"#
    )
}

/// The label `<t>` of the (outermost, last) node labelled `text`.
fn label_t<'a>(d: &'a roxmltree::Document<'a>, text: &str) -> roxmltree::Node<'a, 'a> {
    let all = d.input_text();
    d.descendants()
        .rev()
        .find(|t| t.has_tag_name("t") && t.parent_element().is_some_and(|n| n.has_tag_name("n")) && t.descendants().filter(|x| x.is_text()).filter_map(|x| x.text()).collect::<String>() == text)
        .unwrap_or_else(|| panic!("no {text} label in {all}"))
}

#[test]
fn a_terminus_label_keeps_its_own_text_size() {
    // A 7 pt terminus node whose "OH" ChemDraw wrote at 6.3 pt (as in a
    // peptide's C-terminus), next to a carbon.
    let orig = doc(
        r#"<fragment id="2" Z="1"><n id="3" Z="2" p="50 50" LabelSize="7" LabelFace="65535" NodeType="Fragment" ExternalConnectionType="Terminus"><fragment id="4"><n id="5" p="50 50" Element="8" NumHydrogens="1"><t p="46.5 53.5" BoundingBox="46.5 46 60 54" LabelJustification="Left" LabelAlignment="Left"><s font="3" size="10" face="96">OH</s></t></n><n id="6" p="35.6 50" NodeType="ExternalConnectionPoint"/><b id="7" B="6" E="5"/></fragment><t p="47.6 52.5" BoundingBox="47.6 47.2 57 52.6" LabelSize="6.3" LabelFace="65535" LabelJustification="Left" LabelAlignment="Left"><s font="3" size="6.3" face="96">OH</s></t></n><n id="8" Z="3" p="35.6 50"/><b id="9" Z="4" B="8" E="3"/></fragment>"#,
    );
    let (xml, back) = resaves(&orig).unwrap();
    for out in [&xml, &back] {
        let d = roxmltree::Document::parse(out).unwrap();
        let t = label_t(&d, "OH");
        assert_eq!(t.attribute("LabelSize"), Some("6.3"), "{out}");
        assert_eq!(t.attribute("LabelFace"), Some("65535"), "{out}");
        assert_eq!(t.attribute("LabelAlignment"), Some("Left"), "{out}");
    }
}

#[test]
fn a_label_without_its_own_size_takes_bondpapers() {
    // No LabelSize on ChemDraw's <t>: none is invented for it.
    let orig = doc(
        r#"<fragment id="2" Z="1"><n id="3" Z="2" p="50 50" Element="8" NumHydrogens="1"><t p="46.5 53.5" BoundingBox="46.5 46 60 54" LabelJustification="Left"><s font="3" size="10" face="96">OH</s></t></n><n id="8" Z="3" p="35.6 50"/><b id="9" Z="4" B="8" E="3"/></fragment>"#,
    );
    let (xml, _) = resaves(&orig).unwrap();
    let d = roxmltree::Document::parse(&xml).unwrap();
    assert_eq!(label_t(&d, "OH").attribute("LabelSize"), None, "{xml}");
}

/// The node positions of the fragment(s) in the group that holds the
/// lone pair symbol, in `out`.
fn lone_pair_group_atoms(out: &str) -> Vec<String> {
    let d = roxmltree::Document::parse(out).unwrap();
    let g = d.descendants().find(|n| n.has_tag_name("graphic") && n.attribute("SymbolType") == Some("LonePair")).expect("lone pair");
    let group = g.ancestors().find(|a| a.has_tag_name("group")).expect("in a group");
    let mut v: Vec<String> = group.descendants().filter(|n| n.has_tag_name("n")).filter_map(|n| n.attribute("p")).map(|p| p.split_whitespace().map(|x| format!("{:.0}", x.parse::<f64>().unwrap())).collect::<Vec<_>>().join(" ")).collect();
    v.sort();
    v
}

#[test]
fn a_free_lone_pair_stays_in_its_chemdraw_group() {
    // Two grouped ethane-like fragments; a lone pair that represents no
    // atom sits in the first group, a little nearer an atom of the second.
    let orig = doc(
        r#"<group id="10" Z="1"><fragment id="11" Z="2"><n id="12" Z="3" p="100 100"/><n id="13" Z="4" p="114.4 100"/><b id="14" Z="5" B="12" E="13"/></fragment><graphic id="15" Z="6" BoundingBox="122 98 124 102" GraphicType="Symbol" SymbolType="LonePair"/></group><group id="20" Z="7"><fragment id="21" Z="8"><n id="22" Z="9" p="130 100"/><n id="23" Z="10" p="144.4 100"/><b id="24" Z="11" B="22" E="23"/></fragment></group>"#,
    );
    let (xml, back) = resaves(&orig).unwrap();
    for out in [&xml, &back] {
        assert_eq!(lone_pair_group_atoms(out), vec!["100 100", "114 100"], "{out}");
    }
    // Without groups the nearest atom still takes it.
    let d = crate::model::Doc::parse(&orig.replace(r#"<group id="10" Z="1">"#, "").replace(r#"<group id="20" Z="7">"#, "").replace("</group>", ""), "cdxml").unwrap();
    let s = d.symbols.iter().find(|s| s.kind == crate::symbols::SymKind::LonePair).unwrap();
    let mut xs: Vec<f32> = d.atoms.iter().map(|a| a.p.x).collect();
    xs.sort_by(f32::total_cmp);
    assert_eq!(d.atoms[s.atom].p.x, xs[2], "the nearest atom: the second fragment's first {xs:?}");
}

#[test]
fn a_shape_without_a_colour_takes_its_tables() {
    // A blue table (colour 3) whose cell holds an integral group with a
    // filled curve that states no colour, and a red one that does: ChemDraw
    // draws the first blue.
    let orig = doc(r#"<table id="10" BoundingBox="10 40 210 80" Z="1" color="3"><page id="11" BoundingBox="10 40 110 80" BoundsInParent="10 40 110 80"><group id="12" Z="2" Integral="yes"><curve id="13" Z="3" FillType="Solid" Closed="yes" CurvePoints="20 20 25 15 30 20 30 25 25 30 20 25"/><curve id="14" Z="4" color="2" FillType="Solid" Closed="yes" CurvePoints="50 20 55 15 60 20 60 25 55 30 50 25"/></group></page></table>"#)
    .replace(r#"<color r="0" g="0" b="0"/>"#, r#"<color r="0" g="0" b="0"/><color r="1" g="0" b="0"/><color r="0" g="0" b="1"/>"#)
    .replace(r#" color="2""#, r#" color="4""#)
    .replace(r#" color="3""#, r#" color="5""#);
    let d = crate::model::Doc::parse(&orig, "cdxml").unwrap();
    let mut rgbs: Vec<[u8; 3]> = d.figures.iter().map(|f| f.pen.rgb).collect();
    rgbs.sort();
    assert_eq!(rgbs, vec![[0, 0, 255], [255, 0, 0]]);
    let (xml, back) = resaves(&orig).unwrap();
    for out in [&xml, &back] {
        let open: Vec<String> = crate::tests_r11_a4::diff(&orig, out)
            .into_iter()
            .filter(|x| matches!(x.attr.as_str(), "color" | "bgcolor"))
            .map(|x| format!("{} {}: {} | {}", x.kind, x.attr, x.a, x.b))
            .collect();
        assert_eq!(open, Vec::<String>::new(), "{out}");
    }
}

#[test]
fn a_gel_is_written_in_chemdraws_units() {
    // ChemDraw's plate: range 5-300 in its UnitID, a 30 x 2 pt band in
    // each of two lanes.
    let orig = doc(r#"<gepplate id="2" TopLeft="100 100" TopRight="300 100" BottomRight="300 400" BottomLeft="100 400" ShowBorders="yes" Z="1" UnitID="2" StartRange="5" EndRange="300" ShowScale="yes" AxisWidth="803" LabelsAngle="-25"><geplane id="3"><gepband id="4" BandValue="10" Width="1966080" Height="131072" CurveType="128"/></geplane><geplane id="5"><gepband id="6" BandValue="100" Width="1966080" Height="131072" CurveType="128"/></geplane></gepplate>"#);
    let d = crate::model::Doc::parse(&orig, "cdxml").unwrap();
    let g = &d.gels[0];
    // 30 pt of a 100 pt lane.
    assert!((g.lanes[0].bands[0].width - 0.3).abs() < 0.01, "{}", g.lanes[0].bands[0].width);
    let (xml, back) = resaves(&orig).unwrap();
    for out in [&xml, &back] {
        let open: Vec<String> = crate::tests_r11_a4::diff(&orig, out)
            .into_iter()
            .filter(|x| !x.attr.starts_with("Bondpaper") && x.attr != "BoundingBox" && x.kind != "/CDXML" && x.kind != "CDXML/page")
            .map(|x| format!("{} {}: {} | {}", x.kind, x.attr, x.a, x.b))
            .collect();
        assert_eq!(open, Vec::<String>::new(), "{out}");
    }
    // Bondpaper's own gel round-trips with its widths and run places.
    let mut e = crate::model::Doc::default();
    e.gels.push(crate::gel::Gel::new(emath::vec2(100., 100.), 3));
    e.gels[0].lanes[1].bands.push(crate::gel::Band { t: 0.4, width: 0.5, height: 5., ..Default::default() });
    for back in [crate::model::Doc::parse(&e.cdxml(), "cdxml").unwrap(), crate::model::Doc::from_cdx(&e.to_cdx().unwrap()).unwrap()] {
        let b = &back.gels[0].lanes[1].bands[0];
        assert!((b.t - 0.4).abs() < 1e-4 && (b.width - 0.5).abs() < 1e-3 && (b.height - 5.).abs() < 0.01, "{b:?}");
        assert_eq!(back.gels[0].lanes[0].bands.len(), e.gels[0].lanes[0].bands.len());
    }
    let x = e.cdxml();
    assert!(x.contains(" StartRange=") && x.contains(" EndRange=") && !x.contains(" MinRange="), "{x}");
}

/// The id of the innermost group around the lone pair at `x` in `out`,
/// as the ids of the nodes in that group, or "page".
fn home_of_lone_pair(out: &str, x: f64) -> String {
    let d = roxmltree::Document::parse(out).unwrap();
    let g = d
        .descendants()
        .find(|n| {
            n.attribute("SymbolType") == Some("LonePair")
                && n.attribute("BoundingBox").and_then(|b| b.split_whitespace().next()?.parse::<f64>().ok()).is_some_and(|v| (v - x).abs() < 3.)
        })
        .unwrap_or_else(|| panic!("lone pair at {x} in {out}"));
    match g.ancestors().skip(1).find(|a| a.has_tag_name("group")) {
        None => "page".into(),
        Some(grp) => format!("{} nodes, {} groups", grp.descendants().filter(|n| n.has_tag_name("n")).count(), grp.descendants().filter(|n| n.has_tag_name("group")).count()),
    }
}

#[test]
fn symbols_keep_chemdraws_group_when_their_atoms_are_deeper() {
    // An outer group holding an inner group (with the molecule) and a lone
    // pair; a second lone pair on the page beside the group.
    let orig = doc(
        r#"<group id="10" Z="1"><group id="11" Z="2"><fragment id="12" Z="3"><n id="13" Z="4" p="100 100"/><n id="14" Z="5" p="114.4 100"/><b id="15" Z="6" B="13" E="14"/></fragment></group><graphic id="16" Z="7" BoundingBox="98 92 102 92" GraphicType="Symbol" SymbolType="LonePair"/></group><graphic id="17" Z="8" BoundingBox="118 106 118 110" GraphicType="Symbol" SymbolType="LonePair"/>"#,
    );
    let (xml, back) = resaves(&orig).unwrap();
    for out in [&xml, &back] {
        assert_eq!(home_of_lone_pair(out, 98.), "2 nodes, 1 groups", "{out}");
        assert_eq!(home_of_lone_pair(out, 118.), "page", "{out}");
    }
    // Once moved, a symbol follows its atom as in Bondpaper's own files.
    let mut d = crate::model::Doc::parse(&orig, "cdxml").unwrap();
    let shift = emath::vec2(40., 0.);
    for a in &mut d.atoms {
        a.p += shift
    }
    let x = d.cdxml();
    let doc = roxmltree::Document::parse(&x).unwrap();
    for g in doc.descendants().filter(|n| n.attribute("SymbolType") == Some("LonePair")) {
        let grp = g.ancestors().skip(1).find(|a| a.has_tag_name("group")).expect("in the atom's group");
        assert!(grp.children().any(|c| c.has_tag_name("fragment")), "{x}");
    }
}

/// Writes Bondpaper documents with Document Properties of every type and
/// rule, as .cdxml and .cdx, for opening in ChemDraw (File ▸ Document
/// Properties). Run with
/// `OUT=<folder> cargo test --release write_property_check_files -- --ignored`.
#[test]
#[ignore]
fn write_property_check_files() {
    use crate::docprops::{DocProperty, PropRule, PropType};
    let out = std::path::PathBuf::from(std::env::var("OUT").expect("OUT"));
    std::fs::create_dir_all(&out).unwrap();
    let save = |name: &str, props: Vec<DocProperty>| {
        let mut d = crate::model::Doc::from_smiles("CC(=O)O").unwrap();
        d.properties = props;
        for ext in ["cdxml", "cdx"] {
            std::fs::write(out.join(format!("{name}.{ext}")), crate::savefmt::encode(&d, ext, true, "").unwrap()).unwrap();
        }
    };
    // Every type with every rule, each with a value.
    let mut all = vec![];
    for t in [PropType::String, PropType::WholeNumber, PropType::Decimal] {
        for r in PropRule::ALL {
            let v = match t {
                PropType::WholeNumber => "42",
                PropType::Decimal => "3.25",
                _ => "acetic acid",
            };
            all.push(DocProperty::new(&format!("{} {}", t.name(), r.name()), t, v, r));
        }
    }
    save("v11_props_each_type_and_rule", all);
    // Empty values (ChemDraw asks for Required ones on save).
    save(
        "v11_props_empty_values",
        vec![
            DocProperty::new("Required text", PropType::String, "", PropRule::Required),
            DocProperty::new("Recommended number", PropType::WholeNumber, "", PropRule::Recommended),
            DocProperty::new("Optional decimal", PropType::Decimal, "", PropRule::Optional),
        ],
    );
    // Edge values: negatives, exponents, markup characters, accents.
    save(
        "v11_props_edge_values",
        vec![
            DocProperty::new("Batch", PropType::WholeNumber, "-17", PropRule::Required),
            DocProperty::new("Yield", PropType::Decimal, "0.000125", PropRule::Recommended),
            DocProperty::new("Notes & <remarks>", PropType::String, "EtOH \"99%\" é, 2 h @ 78 °C", PropRule::Optional),
        ],
    );
}
