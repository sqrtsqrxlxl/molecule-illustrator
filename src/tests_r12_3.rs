//! R12-3 (N3): ChemDraw's derived geometry of plasmid regions and gel
//! plates is written back as read while the object is unchanged, moved
//! with it, and worked out again after any other edit
//! (`crate::kept_geometry`).
use crate::model::Doc;
use crate::tests_r9_r::{nums, resaves};
use emath::vec2;

/// A ChemDraw-style map whose region states bounds and axes Bondpaper
/// would not compute itself (hand-written).
pub(crate) const MAP: &str = r#"<?xml version="1.0" encoding="UTF-8"?>
<CDXML BondLength="14.4"><colortable><color r="1" g="1" b="1"/><color r="0" g="0" b="0"/><color r="1" g="0" b="0"/></colortable><page id="1" BoundingBox="0 0 540 720">
<plasmidmap id="2" NumberBasePairs="1000" RingRadius="3276800" p="200 200" Z="1">
<graphic id="3" BoundingBox="250 200 200 200" GraphicType="Oval" OvalType="Circle" Center3D="200 200 0" MajorAxisEnd3D="250 200 0" MinorAxisEnd3D="200 250 0"/>
<plasmidregion id="4" BoundingBox="211.11 141.22 259.33 197.44" RegionStart="100" RegionEnd="250" RegionOffset="60" color="4" FillType="Solid" ArrowheadTail="Full" ArrowheadType="Solid" HeadSize="1000" ArrowheadWidth="200" ArrowShaftSpacing="800" Head3D="231.2 157.3 0" Tail3D="251.1 200 0" Center3D="200 200 0" MajorAxisEnd3D="251.13 200 0" MinorAxisEnd3D="200 251.17 0"/>
</plasmidmap></page></CDXML>"#;

/// The attribute `k` of the first `tag` of `xml`.
fn attr(xml: &str, tag: &str, k: &str) -> Option<String> {
    let d = roxmltree::Document::parse(xml).unwrap();
    let v = d.descendants().find(|n| n.has_tag_name(tag))?.attribute(k).map(str::to_string);
    v
}

fn near(a: &[f64], b: &[f64]) -> bool {
    a.len() == b.len() && a.iter().zip(b).all(|(x, y)| (x - y).abs() < 0.011)
}

/// `v` shifted by (dx, dy) on every x, y pair (3D points: x y z).
fn shifted(v: &[f64], d: [f64; 2], stride: usize) -> Vec<f64> {
    v.iter().enumerate().map(|(i, x)| if i % stride < 2 { x + d[i % stride] } else { *x }).collect()
}

#[test]
fn an_unchanged_plasmid_region_keeps_chemdraws_bounds_and_axes() {
    for out in {
        let (x, b) = resaves(MAP).unwrap();
        [x, b]
    } {
        for k in ["BoundingBox", "MajorAxisEnd3D", "MinorAxisEnd3D"] {
            let (a, b) = (attr(MAP, "plasmidregion", k).unwrap(), attr(&out, "plasmidregion", k).unwrap());
            assert!(near(&nums(&a), &nums(&b)), "{k}: {a} | {b}\n{out}");
        }
    }
    // A .bond file keeps them.
    let d = Doc::parse(MAP, "cdxml").unwrap();
    let again: Doc = serde_json::from_str(&serde_json::to_string(&d).unwrap()).unwrap();
    assert_eq!(attr(&again.cdxml(), "plasmidregion", "BoundingBox"), attr(&d.cdxml(), "plasmidregion", "BoundingBox"));
}

#[test]
fn a_moved_or_recoloured_region_keeps_them_moved_and_an_edited_one_gets_its_own() {
    let d = Doc::parse(MAP, "cdxml").unwrap();
    let before = d.cdxml();
    let map_p = |x: &str| nums(&attr(x, "plasmidmap", "p").unwrap());
    // Moved (and its region recoloured): the same bounds, moved as far as
    // the map.
    let mut m = d.clone();
    m.figures[0].map(&|p| p + vec2(40., 10.));
    if let Some(crate::bioshapes::Bio::Plasmid(p)) = m.figures[0].bio.as_deref_mut() {
        p.regions[0].rgb = [0, 0, 255]
    }
    let after = m.cdxml();
    let (p0, p1) = (map_p(&before), map_p(&after));
    let delta = [p1[0] - p0[0], p1[1] - p0[1]];
    assert!(delta[0].abs() > 1., "{delta:?}");
    for (k, stride) in [("BoundingBox", 2), ("MajorAxisEnd3D", 3), ("MinorAxisEnd3D", 3)] {
        let (a, b) = (nums(&attr(&before, "plasmidregion", k).unwrap()), nums(&attr(&after, "plasmidregion", k).unwrap()));
        assert!(near(&shifted(&a, delta, stride), &b), "{k}: {a:?} {b:?}");
    }
    // A longer region, and a turned map: Bondpaper's own bounds.
    let mut e = d.clone();
    if let Some(crate::bioshapes::Bio::Plasmid(p)) = e.figures[0].bio.as_deref_mut() {
        p.regions[0].sweep += 30.
    }
    let mut t = d.clone();
    let c = t.figures[0].center;
    t.figures[0].map(&|p| c + emath::Rot2::from_angle(0.5) * (p - c));
    for x in [e.cdxml(), t.cdxml()] {
        let b = nums(&attr(&x, "plasmidregion", "BoundingBox").unwrap());
        assert!(!near(&b, &nums(&attr(&before, "plasmidregion", "BoundingBox").unwrap())), "{x}");
    }
    // The edited region's axes are Bondpaper's: ring radius + offset.
    let maj = nums(&attr(&e.cdxml(), "plasmidregion", "MajorAxisEnd3D").unwrap());
    // (RingRadius 50 pt + RegionOffset 60 x 1200/65536 pt = 251.0986.)
    assert!((maj[0] - 251.0986).abs() < 0.011 && (maj[1] - 200.).abs() < 0.011, "{maj:?}");
}

/// ChemDraw's gel plate with its own bounds (they take in the scale
/// labels), hand-written.
pub(crate) const GEL: &str = r#"<?xml version="1.0" encoding="UTF-8"?>
<CDXML BondLength="14.40" LabelFont="3" LabelSize="10" LabelFace="96" CaptionFont="3" CaptionSize="10">
<colortable><color r="1" g="1" b="1"/><color r="0" g="0" b="0"/></colortable>
<fonttable><font id="3" charset="iso-8859-1" name="Arial"/></fonttable>
<page id="1" BoundingBox="0 0 540 720"><gepplate id="2" BoundingBox="71.25 91.5 300 412.75" TopLeft="100 100" TopRight="300 100" BottomRight="300 400" BottomLeft="100 400" ShowBorders="yes" Z="1" UnitID="2" StartRange="5" EndRange="300" ShowScale="yes" AxisWidth="803" LabelsAngle="-25"><geplane id="3"><gepband id="4" BandValue="10" Width="1966080" Height="131072" CurveType="128"/></geplane><geplane id="5"><gepband id="6" BandValue="100" Width="1966080" Height="131072" CurveType="128"/></geplane></gepplate></page></CDXML>"#;

#[test]
fn an_unchanged_gel_plate_keeps_chemdraws_bounds() {
    let (xml, back) = resaves(GEL).unwrap();
    for out in [&xml, &back] {
        assert_eq!(nums(&attr(out, "gepplate", "BoundingBox").unwrap()), vec![71.25, 91.5, 300., 412.75], "{out}");
    }
    // Moved: moved with it.
    let mut d = Doc::parse(GEL, "cdxml").unwrap();
    let k = d.style.bond_length / 14.4;
    d.gels[0].translate(vec2(20., -10.) * k);
    let out = d.cdxml();
    let tl = nums(&attr(&out, "gepplate", "TopLeft").unwrap());
    let delta = [tl[0] - 100., tl[1] - 100.];
    assert!(near(&nums(&attr(&out, "gepplate", "BoundingBox").unwrap()), &shifted(&[71.25, 91.5, 300., 412.75], delta, 2)), "{out}");
    // A lane added: ChemDraw works the bounds out again.
    let mut e = Doc::parse(GEL, "cdxml").unwrap();
    e.gels[0].add_lane();
    assert_eq!(attr(&e.cdxml(), "gepplate", "BoundingBox"), None);
    // A gel made in Bondpaper states none, as before.
    let mut n = Doc::default();
    n.gels.push(crate::gel::Gel::new(vec2(100., 100.), 3));
    assert_eq!(attr(&n.cdxml(), "gepplate", "BoundingBox"), None);
}

#[test]
fn odd_kept_geometry_never_breaks_the_written_file() {
    // Bounds and axes that are not numbers, too short, 3D or huge: read
    // without them, and the file still writes and reads.
    let bad = ["", "1 2 3", "a b c d", "NaN 0 0 0", "1e30 0 0 1", "1 2 3 4 5"];
    for (i, b) in bad.iter().enumerate() {
        let map = MAP.replace(r#"BoundingBox="211.11 141.22 259.33 197.44""#, &format!(r#"BoundingBox="{b}""#)).replace(
            r#"MajorAxisEnd3D="251.13 200 0""#,
            if i % 2 == 0 { r#"MajorAxisEnd3D="251 200 7""# } else { r#"MajorAxisEnd3D="x""# },
        );
        let gel = GEL.replace(r#"BoundingBox="71.25 91.5 300 412.75""#, &format!(r#"BoundingBox="{b}""#));
        for x in [map, gel] {
            let d = Doc::parse(&x, "cdxml").unwrap();
            let out = d.cdxml();
            assert!(!out.contains("NaN") && !out.contains("inf"), "{out}");
            Doc::parse(&out, "cdxml").unwrap();
            Doc::from_cdx(&d.to_cdx().unwrap()).unwrap();
        }
    }
    // A hand-edited .bond with kept values out of range is refused by the
    // gel's and the map's checks, not written.
    let mut d = Doc::parse(GEL, "cdxml").unwrap();
    d.gels[0].chemdraw_bounds = Some(crate::kept_geometry::KeptBox { sig: 0, lo: vec2(f32::NAN, 0.), hi: vec2(1., 1.) });
    assert!(!d.gels[0].valid());
    let mut m = Doc::parse(MAP, "cdxml").unwrap();
    if let Some(crate::bioshapes::Bio::Plasmid(p)) = m.figures[0].bio.as_deref_mut() {
        p.regions[0].chemdraw_geo = Some(crate::kept_geometry::RegionGeo { major: Some(vec2(1e9, 0.)), ..Default::default() });
        assert!(!p.valid());
    }
}
