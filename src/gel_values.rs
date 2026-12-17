//! ChemDraw gel band values (R9-X): `<gepband BandValue ShowValue>` and the
//! plate's `StartRange`/`EndRange`.
//!
//! ChemDraw stores a band by its value (a size such as 10 for 10 kDa), not
//! by position. The plate's range runs on a log scale from `StartRange`
//! near the bottom to `EndRange` near the wells: in ChemDraw's templates
//! the end value sits 5 pt below the top edge and the start value 12.7 pt
//! above the bottom edge (measured from the band marker captions). A gel
//! read without Bondpaper's own range attributes takes that range and run,
//! so each band lands where ChemDraw draws it.
//!
//! `ShowValue="yes"` shows the value: ChemDraw writes it as a `<marker>`
//! caption inside the band, which Bondpaper reads as a free caption, so
//! such a band only remembers the flag (`Band::marked`); a band with
//! `ShowValue` and no marker prints its size itself (`Band::show_size`).
use crate::gel::{Band, Gel};

/// ChemDraw's run: the end of the range below the top edge and the start
/// of the range above the bottom edge (points).
pub const TOP: f32 = 5.;
pub const BOTTOM: f32 = 12.7;

fn num(n: roxmltree::Node, k: &str) -> Option<f32> {
    n.attribute(k)?.trim().parse::<f32>().ok().filter(|v| v.is_finite())
}

/// Reads ChemDraw's range into a gel that has no Bondpaper range.
pub fn read_plate(n: roxmltree::Node, scale: f32, g: &mut Gel) {
    if n.attribute("BondpaperMassRange").is_some() || n.attribute("MinRange").is_some() {
        // (Bondpaper's own range; its StartRange/EndRange say the same.)
        return;
    }
    let (Some(lo), Some(hi)) = (num(n, "StartRange"), num(n, "EndRange")) else { return };
    if !(lo > 0. && hi > lo) {
        return;
    }
    g.mass_range = [lo, hi];
    let room = (g.size.y - 10.).max(0.) * 0.5;
    if n.attribute("BondpaperWell").is_none() {
        g.well = (TOP * scale).clamp(0., room)
    }
    if n.attribute("BondpaperBottom").is_none() {
        g.bottom = (BOTTOM * scale).clamp(0., room)
    }
}

/// Run fraction of a band from its ChemDraw value.
pub fn band_t(b: roxmltree::Node, g: &Gel) -> Option<f32> {
    let v = num(b, "BandValue")?;
    g.t_of_mass(v).or(Some(if v < g.mass_range[0] { 1. } else { 0. }))
}

fn has_marker(b: roxmltree::Node) -> bool {
    b.children().any(|c| c.has_tag_name("marker"))
}
fn show_value(b: roxmltree::Node) -> bool {
    b.attribute("ShowValue").is_some_and(|v| v.trim() == "yes")
}
/// Bondpaper prints the size: its own flag, or ChemDraw's without a marker.
pub fn shows_size(b: roxmltree::Node) -> bool {
    match b.attribute("BondpaperShowSize").or(b.attribute("ShowSize")) {
        Some(v) => v == "yes",
        None => show_value(b) && !has_marker(b),
    }
}
/// The value is shown, but not by Bondpaper: ChemDraw's marker caption
/// (or, written back by Bondpaper, `ShowSize="no"` with `ShowValue`).
pub fn marked(b: roxmltree::Node) -> bool {
    show_value(b) && !shows_size(b)
}
/// ChemDraw plate and band attributes Bondpaper does not model, kept as
/// read (verify-11).
pub const KEPT_PLATE: &[&str] = &["UnitID", "AxisWidth", "LabelsAngle"];
pub const KEPT_BAND: &[&str] = &["CurveType"];

/// The attributes `names` of `n` that are short plain numbers.
pub fn kept(n: roxmltree::Node, names: &[&str]) -> Vec<(String, String)> {
    names
        .iter()
        .filter_map(|k| {
            let v = n.attribute(*k)?.trim();
            (v.len() <= 16 && v.parse::<f64>().is_ok_and(f64::is_finite)).then(|| (k.to_string(), v.to_string()))
        })
        .collect()
}

/// ` name="value"` for each kept attribute that is still a plain number.
pub fn kept_xml(kept: &[(String, String)]) -> String {
    kept.iter()
        .filter(|(k, v)| (KEPT_PLATE.contains(&k.as_str()) || KEPT_BAND.contains(&k.as_str())) && v.len() <= 16 && v.parse::<f64>().is_ok_and(f64::is_finite))
        .map(|(k, v)| format!(r#" {k}="{v}""#))
        .collect()
}

/// A length in points as a CDX coordinate (1/65536 pt), as ChemDraw
/// writes a band's `Width` and `Height`.
pub fn fixed(pt: f32) -> i64 {
    (pt * 65536.).round().clamp(0., i32::MAX as f32) as i64
}

/// Band width as a fraction of a lane `pitch` points wide: ChemDraw
/// writes it in 1/65536 pt, Bondpaper's older files as the fraction.
pub fn band_width(b: roxmltree::Node, pitch: f32) -> Option<f32> {
    let w = num(b, "Width")?;
    Some(if w > 4096. { w / 65536. / pitch.max(1e-3) } else { w })
}

/// Band height in points: ChemDraw writes it in 1/65536 pt.
pub fn band_height(b: roxmltree::Node) -> Option<f32> {
    let h = num(b, "Height")?;
    Some(if b.attribute("BandValue").is_some() && h > 4096. { h / 65536. } else { h })
}

/// ` BandValue=".." ShowValue="yes"` for a band of gel `g`.
pub fn band_attrs(g: &Gel, b: &Band) -> String {
    let mut s = format!(r#" BandValue="{}""#, crate::gel::fmt_value(g.mass(b.t)));
    if b.show_size || b.marked {
        s += r#" ShowValue="yes""#
    }
    s
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::model::Doc;

    #[test]
    fn chemdraw_band_values_place_the_bands_and_round_trip() {
        // A hand-written plate in ChemDraw's shape: range 5–300, two bands.
        let xml = r#"<?xml version="1.0" encoding="UTF-8"?>
<CDXML BondLength="30"><page id="1">
<gepplate id="2" TopLeft="100 100" TopRight="200 100" BottomRight="200 400" BottomLeft="100 400" ShowBorders="yes" UnitID="2" StartRange="5" EndRange="300" ShowScale="yes">
<geplane id="3"><gepband id="4" BandValue="10" ShowValue="yes" Width="1966080" Height="131072"/>
<gepband id="5" BandValue="100" Width="1966080" Height="131072"/></geplane>
</gepplate></page></CDXML>"#;
        let d = Doc::parse(xml, "cdxml").unwrap();
        let g = &d.gels[0];
        let k = d.style.bond_length / 30.;
        let y = |v: f32| g.y_for(g.t_of_mass(v).unwrap()) / k;
        // 5 at 12.7 pt above the bottom, 300 at 5 pt below the top, log scale.
        assert!((y(5.) - (400. - BOTTOM)).abs() < 0.05 && (y(300.) - (100. + TOP)).abs() < 0.05);
        let bands = &g.lanes[0].bands;
        assert!((g.mass(bands[0].t) - 10.).abs() < 0.01 && (g.mass(bands[1].t) - 100.).abs() < 0.1);
        assert!(bands[0].show_size && !bands[1].show_size);
        for back in [Doc::parse(&d.cdxml(), "cdxml").unwrap(), Doc::from_cdx(&d.to_cdx().unwrap()).unwrap()] {
            let b = &back.gels[0].lanes[0].bands;
            assert!((back.gels[0].mass(b[0].t) - 10.).abs() < 0.01 && b[0].show_size && !b[1].show_size);
        }
        let out = d.cdxml();
        assert!(out.contains(r#"BandValue="10" ShowValue="yes""#) && out.contains(r#"BandValue="100" BondpaperT"#), "{out}");
    }
}
