//! R12-4: an unchanged ChemDraw object gains no `Bondpaper…` attribute
//! when Bondpaper saves it; one is written only for a value ChemDraw's own
//! attributes cannot state, and Bondpaper's own objects still read back
//! exactly (`crate::clean_attrs`). The gated corpus check is
//! `tests_r11_a4`, whose allowlist now names the one private attribute
//! left (a caption's fractional wrap width in CDX).
use crate::gel::{Gel, Units};
use crate::model::Doc;
use crate::tests_r9_r::resaves;
use emath::vec2;

/// Every `Bondpaper…` attribute name in `xml`.
fn private(xml: &str) -> Vec<String> {
    let d = roxmltree::Document::parse(xml).unwrap();
    let mut v: Vec<String> =
        d.descendants().flat_map(|n| n.attributes().filter(|a| a.name().starts_with("Bondpaper")).map(move |a| format!("{}@{}", a.name(), n.tag_name().name()))).collect();
    v.sort();
    v.dedup();
    v
}

pub(crate) const GEL: &str = r#"<?xml version="1.0" encoding="UTF-8"?>
<CDXML BondLength="14.40" LabelFont="3" LabelSize="10" LabelFace="96" CaptionFont="3" CaptionSize="10">
<colortable><color r="1" g="1" b="1"/><color r="0" g="0" b="0"/><color r="0" g="0" b="1"/></colortable>
<fonttable><font id="3" charset="iso-8859-1" name="Arial"/></fonttable>
<page id="1" BoundingBox="0 0 540 720"><gepplate id="2" TopLeft="100 100" TopRight="300 100" BottomRight="300 400" BottomLeft="100 400" ShowBorders="yes" Z="1" UnitID="2" StartRange="5" EndRange="300" ShowScale="yes" AxisWidth="803" LabelsAngle="-25"><geplane id="3"><gepband id="4" BandValue="12.345" ShowValue="yes" Width="1966080" Height="131072" CurveType="128" color="4"><marker id="7" TagType="Unknown" color="4" CaptionLineHeight="variable" Name="marker"><t id="8" p="205 340" BoundingBox="203 332.5 240 340.1" color="4" CaptionLineHeight="variable"><s font="3" size="9" color="4">12 kDa</s></t></marker></gepband></geplane><geplane id="5"><gepband id="6" BandValue="100" Width="1966080" Height="131072" CurveType="128"/></geplane></gepplate></page></CDXML>"#;

#[test]
fn an_unchanged_chemdraw_gel_writes_no_private_attribute() {
    let (xml, back) = resaves(GEL).unwrap();
    for out in [&xml, &back] {
        assert_eq!(private(out), Vec::<String>::new(), "{out}");
        // ChemDraw's value as ChemDraw wrote it, not rounded to 12.3.
        assert!(out.contains(r#"BandValue="12.345""#), "{out}");
    }
    // And it reads back the same gel.
    let d = Doc::parse(GEL, "cdxml").unwrap();
    for b in [Doc::parse(&xml, "cdxml").unwrap(), Doc::from_cdx(&d.to_cdx().unwrap()).unwrap()] {
        let (x, y) = (&d.gels[0], &b.gels[0]);
        assert_eq!((x.units, x.mass_range, x.dist_range, x.lane_labels), (y.units, y.mass_range, y.dist_range, y.lane_labels));
        assert!((x.well - y.well).abs() < 1e-3 && (x.bottom - y.bottom).abs() < 1e-3);
        for (la, lb) in x.lanes.iter().zip(&y.lanes) {
            assert_eq!(la.label, lb.label);
            for (p, q) in la.bands.iter().zip(&lb.bands) {
                assert_eq!((p.t, p.show_size, p.marked, p.style), (q.t, q.show_size, q.marked, q.style));
            }
        }
    }
}

#[test]
fn an_edited_chemdraw_gel_states_what_chemdraw_cannot() {
    let mut d = Doc::parse(GEL, "cdxml").unwrap();
    {
        let g = &mut d.gels[0];
        g.units = Units::Distance;
        g.dist_range = [0., 8.];
        g.lane_labels = false;
        g.lanes[1].label = "Sample".into();
        g.lanes[1].bands[0].style = crate::chrom::SpotStyle::Hollow;
        g.lanes[1].bands[0].show_size = true;
    }
    let out = d.cdxml();
    let p = private(&out);
    for name in ["BondpaperUnits@gepplate", "BondpaperDistanceRange@gepplate", "BondpaperLaneLabels@gepplate", "BondpaperLabel@geplane", "BondpaperStyle@gepband"] {
        assert!(p.contains(&name.to_string()), "{name}: {p:?}\n{out}");
    }
    // Not the ones ChemDraw's attributes still say.
    for name in ["BondpaperMassRange@gepplate", "BondpaperWell@gepplate", "BondpaperBottom@gepplate", "BondpaperT@gepband"] {
        assert!(!p.contains(&name.to_string()), "{name}: {p:?}");
    }
    for b in [Doc::parse(&out, "cdxml").unwrap(), Doc::from_cdx(&d.to_cdx().unwrap()).unwrap()] {
        let g = &b.gels[0];
        assert_eq!((g.units, g.dist_range, g.lane_labels), (Units::Distance, [0., 8.], false));
        assert_eq!(g.lanes[1].label, "Sample");
        assert_eq!(g.lanes[0].label, "1");
        assert_eq!(g.lanes[1].bands[0].style, crate::chrom::SpotStyle::Hollow);
        assert!(g.lanes[1].bands[0].show_size);
    }
}

#[test]
fn a_gel_made_in_bondpaper_still_reads_back_exactly() {
    let mut d = Doc::default();
    let mut g = Gel::new(vec2(100., 100.), 3);
    g.lanes[1].bands.push(crate::gel::Band { t: 0.37, width: 0.5, height: 5., style: crate::chrom::SpotStyle::Doubled, ..Default::default() });
    g.lanes[2].bands.push(crate::gel::Band { t: 0.81, show_size: true, ..Default::default() });
    g.well = 22.;
    g.bottom = 9.;
    g.mass_range = [12.5, 4.5e5];
    g.dist_range = [1., 3.];
    g.units = Units::LogMass;
    d.gels.push(g);
    let out = d.cdxml();
    for back in [Doc::parse(&out, "cdxml").unwrap(), Doc::from_cdx(&d.to_cdx().unwrap()).unwrap()] {
        let (a, b) = (&d.gels[0], &back.gels[0]);
        assert_eq!((a.units, a.mass_range, a.dist_range, a.lane_labels), (b.units, b.mass_range, b.dist_range, b.lane_labels));
        assert!((a.well - b.well).abs() < 1e-3 && (a.bottom - b.bottom).abs() < 1e-3, "{} {} {} {}", a.well, b.well, a.bottom, b.bottom);
        for (la, lb) in a.lanes.iter().zip(&b.lanes) {
            assert_eq!(la.label, lb.label);
            assert_eq!(la.bands.len(), lb.bands.len());
            for (p, q) in la.bands.iter().zip(&lb.bands) {
                assert!((p.t - q.t).abs() < 1e-6, "{} {}", p.t, q.t);
                assert_eq!((p.style, p.show_size, p.marked), (q.style, q.show_size, q.marked));
            }
        }
    }
    // Its lane names (M, 1, 2) and wells are its own: stated.
    let p = private(&out);
    assert!(p.contains(&"BondpaperLabel@geplane".to_string()) && p.contains(&"BondpaperWell@gepplate".to_string()), "{p:?}");
}

#[test]
fn residue_properties_from_chemdraw_carry_no_private_attribute() {
    let (xml, back) = resaves(crate::tests_r11_l::PEPTIDE).unwrap();
    for out in [&xml, &back] {
        assert_eq!(private(out), Vec::<String>::new(), "{out}");
    }
    // Changed decimals and Auto-update are stated, and read back.
    let mut d = Doc::parse(crate::tests_r11_l::PEPTIDE, "cdxml").unwrap();
    let i = d.notes.iter().position(|n| n.2.link.is_some()).unwrap();
    let auto = d.notes[i].2.link.as_ref().unwrap().auto;
    {
        let l = d.notes[i].2.link.as_mut().unwrap();
        l.decimals = 4;
        l.auto = !auto;
    }
    let out = d.cdxml();
    let p = private(&out);
    assert!(p.contains(&"BondpaperDecimals@chemicalproperty".to_string()) && p.contains(&"BondpaperActive@chemicalproperty".to_string()), "{p:?}");
    assert!(!p.contains(&"BondpaperProperty@chemicalproperty".to_string()), "{p:?}");
    let back = Doc::parse(&out, "cdxml").unwrap();
    let l = back.notes.iter().filter_map(|n| n.2.link.as_ref()).find(|l| l.decimals == 4).expect("decimals read back");
    assert_eq!(l.auto, !auto);
    assert!(l.chem.is_some(), "still ChemDraw's basis");
    // A caption linked in Bondpaper states its property as before.
    let mut own = Doc::default();
    let a = own.add(vec2(0., 0.), "C");
    let b = own.add(vec2(30., 0.), "O");
    own.link(a, b, 1);
    let mut e = crate::editor::Editor { doc: own, ..Default::default() };
    e.toggle_analysis(crate::linked::Prop::Formula);
    let x = e.doc.cdxml();
    assert!(private(&x).contains(&"BondpaperProperty@chemicalproperty".to_string()), "{x}");
    let r = Doc::parse(&x, "cdxml").unwrap();
    assert!(r.notes.iter().filter_map(|n| n.2.link.as_ref()).all(|l| l.chem.is_none() && l.prop == crate::linked::Prop::Formula));
}

#[test]
fn a_chemdraw_document_root_carries_no_bondpaper_marker() {
    let (xml, back) = resaves(crate::tests_r11_l::PEPTIDE).unwrap();
    for out in [&xml, &back] {
        let root = roxmltree::Document::parse(out).unwrap();
        let names: Vec<&str> = root.root_element().attributes().map(|a| a.name()).filter(|n| n.starts_with("Bondpaper")).collect();
        assert!(names.is_empty(), "{names:?}");
    }
    // It still reads as a ChemDraw document (kept data, ChemDraw's bond
    // colours), and saving it again changes nothing the differ sees.
    let again = Doc::parse(&xml, "cdxml").unwrap();
    assert!(again.source.is_some() && again.display.plain_bonds);
    let second = String::from_utf8(crate::savefmt::encode(&again, "cdxml", true, "").unwrap()).unwrap();
    let open: Vec<String> = crate::tests_r11_a4::diff(&xml, &second)
        .into_iter()
        .filter(|x| x.attr != "BoundingBox")
        .map(|x| format!("{} {}: {} | {}", x.kind, x.attr, x.a, x.b))
        .collect();
    assert_eq!(open, Vec::<String>::new());
    // Numbering ChemDraw cannot state (lower-case Roman) keeps the markers,
    // and reads back.
    let mut d = Doc::parse(crate::tests_r11_l::PEPTIDE, "cdxml").unwrap();
    d.style.rxn_numbers.kind = crate::autonumber::NumberKind::RomanLower;
    let x = String::from_utf8(crate::savefmt::encode(&d, "cdxml", true, "").unwrap()).unwrap();
    assert!(x.contains("BondpaperRxnAutonumberStyle=") && x.contains(r#"BondpaperSource="yes""#), "{}", &x[..400.min(x.len())]);
    assert_eq!(Doc::parse(&x, "cdxml").unwrap().style.rxn_numbers.kind, crate::autonumber::NumberKind::RomanLower);
    // A drawing of Bondpaper's own keeps its marker.
    let mut own = Doc::default();
    own.add(vec2(100., 100.), "C");
    assert!(own.cdxml().contains("BondpaperRxnAutonumberStyle="));
}
