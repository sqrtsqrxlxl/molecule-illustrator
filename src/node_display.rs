//! ChemDraw node and bond display flags (R9-X): `LabelDisplay` on `<n>`
//! and `ShowPerspective` on `<n>` and `<b>`, plus the per-atom record
//! `AtomExtra` that also holds the Individual Definition (R9-5).
//!
//! - `LabelDisplay` (Auto, Left, Center, Right, Above, Below, BestInitial;
//!   CDX 0x0401, one byte, checked against the installed ChemDraw
//!   templates, which carry 1, 2 and 3) says which part of a label sits on
//!   the atom. A label whose `<t>` gives no alignment of its own uses it
//!   (`cdxml_attrs::align_of`), so Left keeps the first character on the
//!   atom (NH2), Right the last one (HO) and Center the whole label.
//! - `ShowPerspective="yes"` turns on Structure Perspective depth shading
//!   for that atom or bond (`perspective::depth_cue`, `fade_label`). The
//!   document-wide Structure Perspective (`Doc::depth_cue`) is written as
//!   the flag on every atom and bond and read back when all atoms carry
//!   it.
use crate::{model::Doc, pagedef::PageDef, textfmt::LabelAlign};
use serde::{Deserialize, Serialize};

#[derive(Clone, Copy, Debug, PartialEq, Eq, Serialize, Deserialize)]
pub enum LabelDisplay {
    Auto,
    Left,
    Center,
    Right,
    Above,
    Below,
    BestInitial,
}
/// CDXML names in CDX order (the CDX value is the index).
pub const NAMES: [(&str, LabelDisplay); 7] = [
    ("Auto", LabelDisplay::Auto),
    ("Left", LabelDisplay::Left),
    ("Center", LabelDisplay::Center),
    ("Right", LabelDisplay::Right),
    ("Above", LabelDisplay::Above),
    ("Below", LabelDisplay::Below),
    ("BestInitial", LabelDisplay::BestInitial),
];
impl LabelDisplay {
    pub fn name(self) -> &'static str {
        NAMES.iter().find(|n| n.1 == self).map_or("Auto", |n| n.0)
    }
    pub fn from_name(s: &str) -> Option<Self> {
        NAMES.iter().find(|n| n.0 == s.trim()).map(|n| n.1)
    }
    /// The label alignment it stands for (`None`: automatic).
    pub fn align(self) -> Option<LabelAlign> {
        Some(match self {
            LabelDisplay::Left => LabelAlign::Left,
            LabelDisplay::Center => LabelAlign::Center,
            LabelDisplay::Right => LabelAlign::Right,
            LabelDisplay::Above => LabelAlign::Above,
            LabelDisplay::Below => LabelAlign::Below,
            LabelDisplay::Auto | LabelDisplay::BestInitial => return None,
        })
    }
}

/// Per-atom data added in round 9.
#[derive(Clone, Debug, Default, PartialEq, Serialize, Deserialize)]
#[serde(default)]
pub struct AtomExtra {
    /// ChemDraw `LabelDisplay`.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub label_display: Option<LabelDisplay>,
    /// ChemDraw `ShowPerspective`: depth shading for this atom.
    #[serde(skip_serializing_if = "std::ops::Not::not")]
    pub perspective: bool,
    /// Individual Definition of the atom's structure (R9-5,
    /// `crate::pagedef_user`).
    #[serde(skip_serializing_if = "Option::is_none")]
    pub page_def: Option<PageDef>,
    /// ChemDraw's `CaptionLineHeight`/`LabelLineHeight` on the label
    /// `<t>`, written back on it.
    #[serde(skip_serializing_if = "Vec::is_empty")]
    pub label_heights: Vec<(String, String)>,
    /// A residue's sequence settings and line break (R13-4,
    /// `crate::bio_display`).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub bio: Option<Box<crate::bio_display::ResidueExtra>>,
    /// The atom is a BLOB monomer (R14-5, `crate::blob`): a labelled box
    /// with no structure.
    #[serde(default, skip_serializing_if = "std::ops::Not::not")]
    pub blob: bool,
}
impl AtomExtra {
    pub fn is_default(&self) -> bool {
        *self == Self::default()
    }
}

/// Alignment a label left on Automatic takes from its `LabelDisplay`.
pub fn display_align(a: &crate::model::Atom) -> Option<LabelAlign> {
    a.extra.label_display.and_then(LabelDisplay::align)
}

/// True when some atom or bond asks for depth shading of its own.
pub fn any_perspective(d: &Doc) -> bool {
    d.atoms.iter().any(|a| a.extra.perspective) || (0..d.bonds.len()).any(|i| d.meta(i).perspective)
}

/// Extra `<n>` attributes of atom `j`.
pub fn node_attrs(d: &Doc, j: usize) -> String {
    let a = &d.atoms[j];
    let mut s = String::new();
    if let Some(x) = a.extra.label_display {
        s += &format!(r#" LabelDisplay="{}""#, x.name())
    }
    if a.extra.perspective || d.depth_cue {
        s += r#" ShowPerspective="yes""#
    }
    s + &crate::pagedef_user::attr(a.extra.page_def)
}
/// Extra `<b>` attributes of bond `i`.
pub fn bond_attrs(d: &Doc, i: usize) -> String {
    if d.meta(i).perspective || d.depth_cue {
        r#" ShowPerspective="yes""#.into()
    } else {
        String::new()
    }
}

fn yes(v: Option<&str>) -> bool {
    v.is_some_and(|v| v.trim() == "yes")
}
/// Reads the flags of `<n>` element `n` into atom `i`.
pub fn read_node(n: roxmltree::Node, d: &mut Doc, i: usize) {
    let Some(a) = d.atoms.get_mut(i) else { return };
    if let Some(x) = n.attribute("LabelDisplay").and_then(LabelDisplay::from_name) {
        a.extra.label_display = Some(x)
    }
    if yes(n.attribute("ShowPerspective")) {
        a.extra.perspective = true
    }
    if let Some(def) = n.attribute(crate::pagedef_user::ATTR).and_then(crate::page_exchange::def_from) {
        a.extra.page_def = Some(def)
    }
    if let Some(t) = n.children().find(|c| c.has_tag_name("t")) {
        a.extra.label_heights = read_line_heights(t)
    }
}
/// Reads the flag of `<b>` element `b` into bond `i`.
pub fn read_bond(b: roxmltree::Node, d: &mut Doc, i: usize) {
    if i < d.bonds.len() && yes(b.attribute("ShowPerspective")) {
        d.meta_mut(i).perspective = true
    }
}
/// After reading: a drawing whose every atom and bond carries the flag
/// has Structure Perspective on (Bondpaper writes it that way).
pub fn finish(d: &mut Doc) {
    if !d.atoms.is_empty() && d.atoms.iter().all(|a| a.extra.perspective) && (0..d.bonds.len()).all(|i| d.meta(i).perspective) {
        d.depth_cue = true
    }
}
/// Structure Perspective off also clears the per-object flags.
pub fn clear_perspective(d: &mut Doc) {
    for a in &mut d.atoms {
        a.extra.perspective = false
    }
    for i in 0..d.bonds.len() {
        if d.meta(i).perspective {
            d.meta_mut(i).perspective = false
        }
    }
}

/// ChemDraw's two fallback line heights of a `<t>`, as written.
pub fn read_line_heights(t: roxmltree::Node) -> Vec<(String, String)> {
    ["CaptionLineHeight", "LabelLineHeight"]
        .iter()
        .filter_map(|k| {
            let v = t.attribute(*k)?.trim();
            (v.len() <= 16 && v.chars().all(|c| c.is_ascii_alphanumeric() || c == '.' || c == '-')).then(|| (k.to_string(), v.to_string()))
        })
        .collect()
}
/// ` CaptionLineHeight=".." LabelLineHeight=".."` as read.
pub fn line_heights_attr(h: &[(String, String)]) -> String {
    h.iter().map(|(k, v)| format!(r#" {k}="{v}""#)).collect()
}

/// Counts for `savefmt::losses`: atoms with a label display, objects with
/// their own perspective flag.
pub fn counts(d: &Doc) -> Vec<(usize, &'static str)> {
    let shown = d.atoms.iter().filter(|a| a.extra.label_display.is_some()).count();
    let persp = d.atoms.iter().filter(|a| a.extra.perspective).count() + (0..d.bonds.len()).filter(|&i| d.meta(i).perspective).count();
    vec![(shown, "label display settings"), (persp, "per-object perspective flags")]
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn label_display_and_perspective_round_trip_through_cdxml_and_cdx() {
        let mut d = Doc::from_smiles("NCCO").unwrap();
        d.atoms[0].extra.label_display = Some(LabelDisplay::Left);
        d.atoms[3].extra.label_display = Some(LabelDisplay::Right);
        d.atoms[1].extra.perspective = true;
        d.meta_mut(1).perspective = true;
        let xml = d.cdxml();
        assert_eq!(xml.matches("LabelDisplay=").count(), 2);
        assert_eq!(xml.matches(r#"ShowPerspective="yes""#).count(), 2);
        for back in [Doc::parse(&xml, "cdxml").unwrap(), Doc::from_cdx(&d.to_cdx().unwrap()).unwrap()] {
            assert_eq!(back.atoms[0].extra.label_display, Some(LabelDisplay::Left));
            assert_eq!(back.atoms[3].extra.label_display, Some(LabelDisplay::Right));
            assert!(back.atoms[1].extra.perspective && back.meta(1).perspective);
            assert!(!back.atoms[0].extra.perspective && !back.depth_cue);
        }
        // An automatic label takes its display as its alignment.
        assert_eq!(crate::cdxml_attrs::align_of(&d, &d.atoms[3]), LabelAlign::Right);
        // Document-wide perspective is the flag on everything.
        let mut e = Doc::from_smiles("CCO").unwrap();
        e.depth_cue = true;
        let back = Doc::parse(&e.cdxml(), "cdxml").unwrap();
        assert!(back.depth_cue);
    }
}
