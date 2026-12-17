//! ChemDraw `PositioningOffset` of a linked caption (`<chemicalproperty>`,
//! R10-3).
//!
//! Measured on the installed samples (26 offset captions in Cyclic Peptide
//! and Pituitary Hormones): ChemDraw stores the caption's `p` minus the
//! centre of the bounding box of its basis atoms, label boxes included
//! (to 0.01 pt for 21 of them, within 0.3 pt for the rest, where a wedge
//! widens the box). `PositioningType="absolute"` stores the caption's `p`
//! itself. Both are written to two decimals, as ChemDraw does.
//!
//! ChemDraw's basis can be a part of the molecule (one residue of a
//! peptide); Bondpaper links a caption to the whole molecule. So the
//! reference point read from the file is kept ([`Kept`]), relative to the
//! caption's anchor atom: while the molecule's own box is unchanged (only
//! moved), the caption is written with ChemDraw's reference, so an
//! unchanged file keeps its values and a moved caption gets the offset
//! ChemDraw would compute. Once the molecule is edited, the offset is
//! computed from Bondpaper's basis (the whole molecule, which is what
//! `BasisObjects` then lists).
use crate::model::Doc;
use emath::{vec2, Vec2 as V};
use serde::{Deserialize, Serialize};

/// ChemDraw's reference point of an offset caption, as read.
#[derive(Clone, Copy, Debug, Default, PartialEq, Serialize, Deserialize)]
#[serde(default)]
pub struct Kept {
    /// ChemDraw's reference point minus the centre of Bondpaper's basis
    /// (drawing units).
    pub reference: V,
    /// Size of Bondpaper's basis box when read: a different size means the
    /// molecule was edited.
    pub basis: V,
    /// Where the basis's first atom was relative to the box's centre: a
    /// molecule turned half round or mirrored has a box of the same size,
    /// but its reference point turned with it (review).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub first: Option<V>,
}

/// The first atom of `atoms` (lowest index) relative to `centre`.
fn first_of(d: &Doc, atoms: &[usize], centre: V) -> Option<V> {
    atoms.iter().copied().filter(|&i| i < d.atoms.len()).min().map(|i| d.atoms[i].p - centre)
}

/// Box of atom `i`: its point, or its label's glyphs.
fn atom_box(d: &Doc, i: usize) -> (V, V) {
    let p = d.atoms[i].p;
    let (mut lo, mut hi) = (p, p);
    for m in crate::labels::label_marks_nb(d, i, false, &[]) {
        if let crate::render::Mark::Text(at, t, size, _) = m {
            let w = t.chars().count() as f32 * size * 0.3;
            lo = lo.min(at - vec2(w, size * 0.45));
            hi = hi.max(at + vec2(w, size * 0.4));
        }
    }
    (lo, hi)
}

/// Bounding box of `atoms` with their labels.
pub fn basis_box(d: &Doc, atoms: &[usize]) -> Option<(V, V)> {
    let mut b: Option<(V, V)> = None;
    for &i in atoms.iter().filter(|&&i| i < d.atoms.len()) {
        let (lo, hi) = atom_box(d, i);
        b = Some(b.map_or((lo, hi), |(a, c)| (a.min(lo), c.max(hi))));
    }
    b
}
/// Centre of the bounding box of `atoms` with their labels (ChemDraw's
/// reference for `PositioningOffset`).
#[cfg(test)]
pub fn basis_centre(d: &Doc, atoms: &[usize]) -> Option<V> {
    basis_box(d, atoms).map(|(lo, hi)| (lo + hi) * 0.5)
}

/// The kept reference of an offset caption whose `p` is `p` (drawing
/// units), read with `offset` (drawing units) and linked to the molecule
/// of `anchor`.
pub fn read(d: &Doc, anchor: usize, p: V, offset: V) -> Option<Kept> {
    d.atoms.get(anchor)?;
    let members = d.component(anchor);
    let (lo, hi) = basis_box(d, &members)?;
    let k = Kept { reference: p - offset - (lo + hi) * 0.5, basis: hi - lo, first: first_of(d, &members, (lo + hi) * 0.5) };
    (k.reference.is_finite() && k.basis.is_finite() && k.reference.abs().max_elem() < 1e5).then_some(k)
}

/// `PositioningOffset` value (page points) of a caption at `p` linked to
/// `members`; `place` maps drawing units to the page.
pub fn offset(d: &Doc, members: &[usize], kept: Option<&Kept>, p: V, place: &dyn Fn(V) -> V) -> Option<V> {
    let (lo, hi) = basis_box(d, members)?;
    let centre = (lo + hi) * 0.5;
    let k = (place(vec2(1., 0.)) - place(V::ZERO)).x.abs();
    let reference = match kept {
        Some(kept) if ((hi - lo) - kept.basis).length() * k < 0.05 && kept.first.is_none_or(|f| first_of(d, members, centre).is_some_and(|g| (g - f).length() * k < 0.05)) => centre + kept.reference,
        _ => centre,
    };
    let off = place(p) - place(reference);
    off.is_finite().then_some(off)
}

/// A value to two decimals, without a negative zero.
pub fn num2(v: f32) -> String {
    let r = (v * 100.).round() / 100.;
    crate::cdxml_doc::num(if r == 0. { 0. } else { r })
}

#[cfg(test)]
mod tests {
    use super::*;

    /// A propane-like chain with an offset Formula caption below it.
    const XML: &str = r#"<?xml version="1.0" encoding="UTF-8"?>
<CDXML BondLength="14.4"><page id="1">
<fragment id="2"><n id="3" p="100 100"/><n id="4" p="112.47 107.2"/><n id="5" p="124.94 100" Element="8" NumHydrogens="1"><t p="121.47 103.6"><s font="3" size="10" face="96">OH</s></t></n>
<b id="6" B="3" E="4"/><b id="7" B="4" E="5"/></fragment>
<t id="8" p="112.47 140" Justification="Center"><s font="3" size="10" face="0">C3H8O</s></t>
<chemicalproperty id="9" ChemicalPropertyDisplayID="8" ChemicalPropertyIsActive="yes" ChemicalPropertyType="4" BasisObjects="3 4 5 6 7" PositioningType="offset" PositioningOffset="1.23 37.5"/>
</page></CDXML>"#;

    fn offset_of(xml: &str) -> String {
        let i = xml.find("PositioningOffset=\"").expect(xml) + 19;
        xml[i..].split('"').next().unwrap().to_string()
    }

    #[test]
    fn an_unchanged_caption_keeps_chemdraws_offset_and_a_moved_one_follows() {
        let mut d = Doc::parse(XML, "cdxml").unwrap();
        assert_eq!(offset_of(&d.cdxml()), "1.23 37.5");
        for back in [Doc::parse(&d.cdxml(), "cdxml").unwrap(), Doc::from_cdx(&d.to_cdx().unwrap()).unwrap()] {
            assert_eq!(offset_of(&back.cdxml()), "1.23 37.5")
        }
        // Moving the caption by 10 pt to the right adds 10 pt.
        let k = d.style.bond_length / 14.4;
        d.notes[0].0.x += 10. * k;
        assert_eq!(offset_of(&d.cdxml()), "11.23 37.5");
        // Moving the molecule and its caption together keeps the offset.
        let mut e = Doc::parse(XML, "cdxml").unwrap();
        for a in &mut e.atoms {
            a.p += vec2(30., 5.) * k
        }
        e.notes[0].0 += vec2(30., 5.) * k;
        assert_eq!(offset_of(&e.cdxml()), "1.23 37.5");
    }

    #[test]
    fn an_edited_molecule_gets_the_offset_chemdraw_computes() {
        let mut d = Doc::parse(XML, "cdxml").unwrap();
        let k = d.style.bond_length / 14.4;
        // A new atom far to the left widens the box.
        let i = d.add(vec2(60., 100.) * k, "C");
        d.link(0, i, 1);
        let xml = d.cdxml();
        let v: Vec<f32> = offset_of(&xml).split(' ').map(|x| x.parse().unwrap()).collect();
        // p minus the centre of the box with the OH label: x from 60 to
        // about 132 (label), y from 96 to 107.2.
        let p = d.notes[0].baseline_anchor(d.style.caption) / k;
        let c = basis_centre(&d, &d.component(0)).unwrap() / k;
        assert!((v[0] - (p.x - c.x)).abs() < 0.02 && (v[1] - (p.y - c.y)).abs() < 0.02, "{v:?}");
        assert!(c.x > 90. && c.x < 100., "{c:?}");
    }

    #[test]
    fn absolute_positions_are_written_to_two_decimals() {
        assert_eq!(num2(765.1501), "765.15");
        assert_eq!(num2(-0.001), "0");
        assert_eq!(num2(-0.13), "-0.13");
    }
}
