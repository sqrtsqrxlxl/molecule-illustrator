//! ChemDraw `MarkerAngle` and `MarkerOffset` of a plasmid marker (R10-3).
//!
//! Both describe where the marker's label anchor (the `<t>`'s `p`) sits,
//! in polar coordinates about the map's centre. Measured on the 16 markers
//! of the installed pBI Plasmid sample:
//!
//! - `MarkerOffset` is the anchor's distance beyond the ring in twentieths
//!   of the ring radius, 16.16 fixed point: `(|p − c| − R) / (20 R) × 65536`
//!   (all 16 to five digits).
//! - `MarkerAngle` 0 puts the anchor on the marker's own radius (the 6
//!   markers with 0 lie on it to 0.001°). Any other value is the anchor's
//!   own angle, clockwise from the top, in units of 1/220 of a turn, 16.16
//!   fixed point: `angle / 360 × 220 × 65536` (the 10 others to 0.08°).
//!
//! A marker read from ChemDraw keeps its two values while its label stays
//! where they put it; a label that was moved, a map that was moved,
//! scaled or turned, and a new marker are written with the values
//! computed from the drawing, so ChemDraw places the label where Bondpaper
//! drew it.
use crate::figures::Figure;
use crate::plasmid::{polar, world, Marker};
use emath::Vec2 as V;

/// Degrees per unit of `MarkerAngle`.
pub const ANGLE_UNIT: f64 = 360. / (220. * 65536.);
/// Largest difference (degrees) between the kept angle and the drawing
/// for which the kept value is written as read.
const ANGLE_TOLERANCE: f64 = 0.2;
/// The same for the distance (points).
const DISTANCE_TOLERANCE: f64 = 0.1;

fn angle_of(c: V, p: V) -> f64 {
    let d = p - c;
    f64::from(d.x).atan2(f64::from(-d.y)).to_degrees().rem_euclid(360.)
}
fn turn(a: f64, b: f64) -> f64 {
    ((a - b + 180.).rem_euclid(360.) - 180.).abs()
}
fn get(extra: &[(String, String)], k: &str) -> Option<i64> {
    extra.iter().find(|e| e.0 == k)?.1.trim().parse::<i64>().ok()
}
fn set(extra: &mut Vec<(String, String)>, k: &str, v: String) {
    match extra.iter_mut().find(|e| e.0 == k) {
        Some(e) => e.1 = v,
        None => extra.push((k.into(), v)),
    }
}

/// The label anchor of marker `m` (drawing units), if it has a label.
pub fn anchor(f: &Figure, m: &Marker) -> Option<V> {
    m.label.as_ref().map(|l| world(f, l.at) + l.anchor)
}

/// Where ChemDraw puts the anchor for `MarkerAngle` `ma` and
/// `MarkerOffset` `mo`: (angle in degrees clockwise from the top, distance
/// from the centre), on a ring of radius `r` for a marker at `radial`.
pub fn decode(ma: i64, mo: i64, radial: f64, r: f64) -> (f64, f64) {
    let angle = if ma == 0 { radial } else { (ma as f64 * ANGLE_UNIT).rem_euclid(360.) };
    (angle, r * (1. + 20. * mo as f64 / 65536.))
}

/// `MarkerAngle` and `MarkerOffset` for an anchor at angle `angle` and
/// distance `dist` from the centre, on a ring of radius `r`, for a marker
/// at `radial`.
pub fn encode(angle: f64, dist: f64, radial: f64, r: f64) -> (i64, i64) {
    let mo = crate::plasmid_edit::marker_offset((dist - r) as f32, r as f32);
    let ma = if turn(angle, radial) < 0.01 {
        0
    } else {
        // 0 would mean "on the marker's radius".
        ((angle.rem_euclid(360.) / ANGLE_UNIT).round() as i64).max(1)
    };
    (ma, mo)
}

/// The marker's attributes with `MarkerAngle` and `MarkerOffset` as
/// ChemDraw needs them for the label where it is drawn; `at` maps drawing
/// units to the page.
pub fn synced(f: &Figure, m: &Marker, at: &dyn Fn(V) -> V) -> Vec<(String, String)> {
    let mut extra = m.extra.clone();
    let Some(p) = anchor(f, m) else { return extra };
    let c = at(f.center);
    let r = f64::from((at(f.center + f.x) - c).length());
    let (p, ring) = (at(p), at(polar(f, m.angle, f.x.length())));
    if r <= 0. || r.is_nan() || !p.is_finite() || !ring.is_finite() {
        return extra;
    }
    let (angle, dist, radial) = (angle_of(c, p), f64::from((p - c).length()), angle_of(c, ring));
    if let (Some(ma), Some(mo)) = (get(&extra, "MarkerAngle"), get(&extra, "MarkerOffset")) {
        let (ka, kd) = decode(ma, mo, radial, r);
        if turn(ka, angle) <= ANGLE_TOLERANCE && (kd - dist).abs() <= DISTANCE_TOLERANCE {
            return extra;
        }
    }
    let (ma, mo) = encode(angle, dist, radial, r);
    set(&mut extra, "MarkerOffset", mo.to_string());
    set(&mut extra, "MarkerAngle", ma.to_string());
    extra
}

/// Stores the values for the drawing in marker `i` of the map (after an
/// edit in Bondpaper).
pub fn sync(f: &mut Figure, i: usize) {
    let Some(m) = crate::plasmid_edit::map_of(f).and_then(|p| p.markers.get(i)) else { return };
    let Some(p) = anchor(f, m) else { return };
    let (c, r) = (f.center, f.x.length());
    let (ma, mo) = encode(angle_of(c, p), f64::from((p - c).length()), angle_of(c, polar(f, m.angle, r)), f64::from(r));
    if let Some(crate::bioshapes::Bio::Plasmid(p)) = f.bio.as_deref_mut() {
        if let Some(m) = p.markers.get_mut(i) {
            set(&mut m.extra, "MarkerOffset", mo.to_string());
            set(&mut m.extra, "MarkerAngle", ma.to_string());
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::model::Doc;

    /// A 1000 bp map of radius 100 pt at (300, 300) with three markers:
    /// one on its radius, one moved by ChemDraw (MarkerAngle set) and one
    /// whose values disagree with its label (stale).
    const XML: &str = r#"<?xml version="1.0" encoding="UTF-8"?>
<CDXML BondLength="14.4"><page id="1">
<plasmidmap id="2" NumberBasePairs="1000" RingRadius="6553600" p="300 300" Z="1">
<graphic BoundingBox="400 300 300 300" GraphicType="Oval" OvalType="Circle" Center3D="300 300 0" MajorAxisEnd3D="400 300 0" MinorAxisEnd3D="300 400 0"/>
<plasmidmarker id="3" MarkerOffset="3277" MarkerAngle="0" TagType="Long" Name="marker" Value="250"><t id="3" p="500 300" BoundingBox="500 290 530 302"><s font="3" size="10">A(250)</s></t><curve id="3" ArrowheadType="Solid" CurvePoints="400 300 400 300 400 300 500 300 500 300 500 300"/></plasmidmarker>
<plasmidmarker id="4" MarkerOffset="2621" MarkerAngle="400498" TagType="Long" Name="marker" Value="0"><t id="4" p="331.26 122.74" BoundingBox="331.26 112 360 124"><s font="3" size="10">B(0)</s></t><curve id="4" ArrowheadType="Solid" CurvePoints="300 200 300 200 300 200 331.26 124 331.26 124 331.26 124"/></plasmidmarker>
<plasmidmarker id="5" MarkerOffset="9999" MarkerAngle="0" TagType="Long" Name="marker" Value="500"><t id="5" p="300 480" BoundingBox="290 470 310 482"><s font="3" size="10">C(500)</s></t></plasmidmarker>
</plasmidmap></page></CDXML>"#;

    fn values(xml: &str) -> Vec<(String, String)> {
        let x = roxmltree::Document::parse(xml).unwrap();
        x.descendants()
            .filter(|n| n.has_tag_name("plasmidmarker"))
            .map(|n| (n.attribute("MarkerAngle").unwrap().to_string(), n.attribute("MarkerOffset").unwrap().to_string()))
            .collect()
    }
    fn s(a: &str, b: &str) -> (String, String) {
        (a.to_string(), b.to_string())
    }

    #[test]
    fn decoding_matches_the_measured_form() {
        // On its radius, one radius beyond the ring.
        assert_eq!(decode(0, 3277, 90., 100.).0, 90.);
        assert!((decode(0, 3277, 90., 100.).1 - 200.).abs() < 0.01);
        // 400498 units are 10.0 degrees.
        assert!((decode(400_498, 0, 0., 100.).0 - 10.).abs() < 0.001);
        assert_eq!(encode(10., 180., 0., 100.), (400_498, 2621));
        assert_eq!(encode(90., 200., 90., 100.), (0, 3277));
        // An anchor at the top for a marker elsewhere is not "radial".
        assert_eq!(encode(0., 200., 90., 100.).0, 1);
    }

    #[test]
    fn values_are_kept_while_labels_stay_and_follow_a_moved_label() {
        let d = Doc::parse(XML, "cdxml").unwrap();
        let out = values(&d.cdxml());
        // A and B as read; C's stale offset is written for where its label is.
        assert_eq!(out[0], s("0", "3277"));
        assert_eq!(out[1], s("400498", "2621"));
        assert_eq!(out[2].0, "0");
        let (_, dist) = decode(0, out[2].1.parse().unwrap(), 180., 100.);
        assert!((dist - 180.).abs() < 0.02, "{dist}");
        for back in [Doc::parse(&d.cdxml(), "cdxml").unwrap(), Doc::from_cdx(&d.to_cdx().unwrap()).unwrap()] {
            assert_eq!(values(&back.cdxml()), out)
        }
        // Dragging A's label 40 pt down: its anchor is now at (500, 340).
        let mut e = d.clone();
        let k = e.style.bond_length / 14.4;
        crate::plasmid_edit::move_marker_label(&mut e.figures[0], 0, emath::vec2(0., 40.) * k);
        let v = values(&e.cdxml());
        let (angle, dist) = decode(v[0].0.parse().unwrap(), v[0].1.parse().unwrap(), 90., 100.);
        let want = (200f64.hypot(40.), (200f64).atan2(-40.).to_degrees());
        assert!((dist - want.0).abs() < 0.05 && (angle - want.1).abs() < 0.01, "{v:?} {angle} {dist}");
        // Moving the whole map keeps every value.
        let mut m = d.clone();
        m.figures[0].center += emath::vec2(25., -10.) * k;
        assert_eq!(values(&m.cdxml()), out);
    }

    #[test]
    fn a_new_marker_is_written_where_it_is_drawn() {
        let mut d = Doc::parse(XML, "cdxml").unwrap();
        let k = d.style.bond_length / 14.4;
        let i = crate::plasmid_edit::add_marker(&mut d.figures[0], 125., "D(125)", k).unwrap();
        let f = &d.figures[0];
        let m = &crate::plasmid_edit::map_of(f).unwrap().markers[i];
        let p = anchor(f, m).unwrap();
        let x = values(&d.cdxml());
        let (angle, dist) = decode(x[i].0.parse().unwrap(), x[i].1.parse().unwrap(), 45., 100.);
        let want_angle = angle_of(f.center, p);
        let want_dist = f64::from((p - f.center).length() / k);
        assert!((angle - want_angle).abs() < 0.01 && (dist - want_dist).abs() < 0.02, "{angle} {want_angle} {dist} {want_dist}");
        // The model holds the same values.
        assert_eq!(get(&m.extra, "MarkerAngle").unwrap().to_string(), x[i].0);
    }
}
