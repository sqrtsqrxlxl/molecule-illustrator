//! Exact `ArrowShaftSpacing` of equilibrium, retrosynthetic and block
//! arrows (R8-4).
//!
//! ChemDraw stores the distance between the two shafts of an equilibrium
//! arrow, and the shaft width of a hollow block arrow, in hundredths of the
//! arrow's line width. Bondpaper used the value only to tell the arrow
//! kinds apart and wrote its own 400 or 600 back; now a value other than
//! Bondpaper's own is kept, drawn (equilibrium gap, block-arrow shaft) and
//! written back unchanged.
use crate::arrows::Kind;
use serde::{Deserialize, Serialize};

/// The spacing value with the line width (drawing units) it refers to.
#[derive(Clone, Copy, Debug, PartialEq, Serialize, Deserialize)]
pub struct Spacing {
    pub value: u16,
    pub lw: f32,
}
impl Spacing {
    pub fn valid(&self) -> bool {
        (1..=20000).contains(&self.value) && self.lw.is_finite() && (0.01..=40.).contains(&self.lw)
    }
    /// The distance in drawing units.
    pub fn length(&self) -> f32 {
        f32::from(self.value) / 100. * self.lw
    }
}

/// The value Bondpaper writes for its own arrows of `kind`.
pub fn default_for(kind: Kind) -> u16 {
    match kind {
        Kind::Hollow => 600,
        _ => 400,
    }
}

/// `ArrowShaftSpacing` of an `<arrow>` of `kind` when it differs from
/// Bondpaper's own value. `scale` is points per drawing unit.
pub fn read(n: roxmltree::Node, kind: Kind, scale: f32) -> Option<Spacing> {
    if !matches!(kind, Kind::Equilibrium | Kind::Unbalanced | Kind::Retro | Kind::Hollow) {
        return None;
    }
    let value = n.attribute("ArrowShaftSpacing")?.trim().parse::<f32>().ok()?.round();
    if !(1.0..=20000.).contains(&value) || value as u16 == default_for(kind) {
        return None;
    }
    let root = n.document().root_element();
    let num = |m: roxmltree::Node, k: &str| m.attribute(k).and_then(|v| v.trim().parse::<f32>().ok()).filter(|w| w.is_finite() && *w > 0.);
    let lw_pt = num(n, "LineWidth").or_else(|| num(root, "LineWidth")).unwrap_or(1.);
    let s = Spacing {
        value: value as u16,
        lw: (lw_pt / scale.max(1e-6)).clamp(0.01, 40.),
    };
    s.valid().then_some(s)
}

/// The `ArrowShaftSpacing` value to write for an arrow of `kind`.
pub fn value(kind: Kind, s: Option<Spacing>) -> u16 {
    s.map_or(default_for(kind), |s| s.value)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn spacing_is_hundredths_of_the_line_width() {
        let xml = r#"<CDXML BondLength="30" LineWidth="1.5"><page><arrow ArrowShaftSpacing="300"/><arrow ArrowShaftSpacing="400"/><arrow LineWidth="2" ArrowShaftSpacing="2800"/></page></CDXML>"#;
        let doc = roxmltree::Document::parse(xml).unwrap();
        let arrows: Vec<_> = doc.descendants().filter(|n| n.has_tag_name("arrow")).collect();
        // 30 pt per 48 units.
        let k = 30. / crate::model::L;
        let s = read(arrows[0], Kind::Equilibrium, k).unwrap();
        assert_eq!(s.value, 300);
        assert!((s.length() * k - 4.5).abs() < 1e-3);
        // Bondpaper's own value stays implicit.
        assert!(read(arrows[1], Kind::Equilibrium, k).is_none());
        let s = read(arrows[2], Kind::Hollow, k).unwrap();
        assert!((s.length() * k - 56.).abs() < 1e-3);
        assert!(read(arrows[2], Kind::Forward, k).is_none());
        assert_eq!(value(Kind::Hollow, None), 600);
        assert_eq!(value(Kind::Equilibrium, Some(s)), 2800);
    }
}
