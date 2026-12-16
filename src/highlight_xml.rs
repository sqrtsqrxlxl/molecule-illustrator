//! ChemDraw's per-atom and per-bond `highlightColor` (R8-4).
//!
//! ChemDraw 22 and later highlight an atom or bond with a `highlightColor`
//! attribute on its `<n>` or `<b>` (the two Shortcuts Cheat Sheets hold 25).
//! Bondpaper read highlights only from `<ColoredMolecularArea>`, so these
//! opened plain. They are read into `Atom::highlight` /
//! `BondMeta::highlight` (drawn as the usual halo) unless a coloured area
//! already highlights the object, so nothing is highlighted twice, and
//! written back as `highlightColor`, not as an area.
use crate::model::*;
use std::collections::HashMap;

fn rgb_of(v: Option<&str>, colors: &[[u8; 3]]) -> Option<[u8; 3]> {
    match v?.trim().parse::<usize>().ok()? {
        0 => Some([0, 0, 0]),
        1 => Some([255, 255, 255]),
        k => colors.get(k - 2).copied(),
    }
}

/// Reads `highlightColor` of every node and bond (after the coloured areas).
pub fn read(root: roxmltree::Node, d: &mut Doc, map: &HashMap<&str, usize>, colors: &[[u8; 3]]) {
    for n in root.descendants().filter(|n| n.has_tag_name("n")) {
        let Some(rgb) = rgb_of(n.attribute("highlightColor"), colors) else { continue };
        let Some(&i) = n.attribute("id").and_then(|id| map.get(id)) else { continue };
        if let Some(a) = d.atoms.get_mut(i) {
            if a.highlight.is_none() {
                a.highlight = Some(rgb);
                a.highlight_own = true
            }
        }
    }
    for b in root.descendants().filter(|n| n.has_tag_name("b")) {
        let Some(rgb) = rgb_of(b.attribute("highlightColor"), colors) else { continue };
        let (Some(&x), Some(&y)) = (b.attribute("B").and_then(|v| map.get(v)), b.attribute("E").and_then(|v| map.get(v))) else {
            continue;
        };
        let Some(k) = d.find(x, y) else { continue };
        if d.meta(k).highlight.is_none() {
            let m = d.meta_mut(k);
            m.highlight = Some(rgb);
            m.highlight_own = true
        }
    }
}

fn attr(rgb: Option<[u8; 3]>, own: bool, colors: &mut Vec<[u8; 3]>) -> String {
    match rgb {
        Some(_) if own => crate::files::color_attribute(rgb, colors).replacen(" color=", " highlightColor=", 1),
        _ => String::new(),
    }
}

/// ` highlightColor="n"` for atom `j` when its highlight came from one.
pub fn atom_attr(d: &Doc, j: usize, colors: &mut Vec<[u8; 3]>) -> String {
    attr(d.atoms[j].highlight, d.atoms[j].highlight_own, colors)
}

/// ` highlightColor="n"` for bond `k` when its highlight came from one.
pub fn bond_attr(d: &Doc, k: usize, colors: &mut Vec<[u8; 3]>) -> String {
    let m = d.meta(k);
    attr(m.highlight, m.highlight_own, colors)
}

/// `xml` (a `<n …>` element) with `attr` added to its start tag.
pub fn insert(mut xml: String, attr: &str) -> String {
    if !attr.is_empty() && xml.starts_with("<n ") {
        xml.insert_str(2, attr)
    }
    xml
}

/// Number of atoms and bonds with a ChemDraw highlightColor.
pub fn count(d: &Doc) -> usize {
    d.atoms.iter().filter(|a| a.highlight.is_some() && a.highlight_own).count()
        + d.bond_meta.iter().filter(|m| m.highlight.is_some() && m.highlight_own).count()
}

#[cfg(test)]
mod tests {
    use super::*;

    const XML: &str = r#"<CDXML BondLength="30"><colortable><color r="1" g="1" b="1"/><color r="0" g="0" b="0"/><color r="1" g="0" b="0"/><color r="0" g="1" b="0"/></colortable><page><fragment>
<n id="1" p="0 0" highlightColor="4"/><n id="2" p="30 0"/><n id="3" p="60 0" highlightColor="5"/>
<b id="4" B="1" E="2" highlightColor="4"/><b id="5" B="2" E="3"/>
<ColoredMolecularArea id="9" bgcolor="4" BasisObjects="3"/>
</fragment></page></CDXML>"#;

    #[test]
    fn highlight_color_reads_draws_and_writes_back() {
        let d = Doc::parse(XML, "cdxml").unwrap();
        assert_eq!(d.atoms[0].highlight, Some([255, 0, 0]));
        assert!(d.atoms[0].highlight_own);
        assert_eq!(d.meta(0).highlight, Some([255, 0, 0]));
        // Atom 3 is highlighted by the area (red); its own green highlight
        // is not added on top.
        assert_eq!(d.atoms[2].highlight, Some([255, 0, 0]));
        assert!(!d.atoms[2].highlight_own);
        assert_eq!(count(&d), 2);
        // Drawn: the halo marks exist on screen and in the exporters.
        let plain = {
            let mut e = d.clone();
            e.atoms[0].highlight = None;
            e.meta_mut(0).highlight = None;
            e
        };
        assert_ne!(d.svg(true), plain.svg(true));
        // Written back as highlightColor (2 objects) and one area, through
        // CDXML and CDX.
        let xml = d.cdxml();
        assert_eq!(xml.matches("highlightColor=").count(), 2, "{xml}");
        assert_eq!(xml.matches("<ColoredMolecularArea").count(), 1);
        for back in [Doc::parse(&xml, "cdxml").unwrap(), Doc::from_cdx(&d.to_cdx().unwrap()).unwrap()] {
            assert_eq!(count(&back), 2);
            assert_eq!(back.atoms[0].highlight, Some([255, 0, 0]));
            assert_eq!(back.atoms[2].highlight, Some([255, 0, 0]));
        }
    }
}
