//! Bonds drawn to one character of a label (R8-4).
//!
//! ChemDraw records in `BeginAttach`/`EndAttach` which character of a
//! multi-character label a bond attaches to (the "s" of Cys or the "T" of
//! Tyr in a peptide chain). Round 7 kept the numbers (`BondMeta::attach`);
//! here the bond is drawn from that character: the bond end moves from the
//! atom to the character's centre and stops at the character's box, on
//! screen and in every exporter (both draw `bonds::bond_marks`).
use crate::model::Doc;
use emath::Vec2 as V;

/// Per bond end (begin, end): the character centre and the half size of
/// its box, when bond `k` attaches to a character of a shown label.
pub fn ends(d: &Doc, k: usize, atoms: (usize, usize), adj: &[Vec<(usize, usize)>], visible: &dyn Fn(usize) -> bool) -> [Option<(V, V)>; 2] {
    let meta = d.meta(k);
    if crate::cdxml_attrs::no_attach(&meta.attach) {
        return [None, None];
    }
    let one = |at: usize, c: Option<u8>| -> Option<(V, V)> {
        let c = c?;
        if !visible(at) {
            return None;
        }
        let (off, half) = crate::labels::char_box(d, at, usize::from(c), adj.get(at)?)?;
        Some((d.atoms[at].p + off, half))
    };
    [one(atoms.0, meta.attach[0]), one(atoms.1, meta.attach[1])]
}

/// Distance from a character centre along unit direction `dir` to the
/// edge of its box of half size `half`.
pub fn clip(half: V, dir: V, _label: f32) -> f32 {
    (half.x / dir.x.abs().max(1e-4)).min(half.y / dir.y.abs().max(1e-4)).max(0.)
}

#[cfg(test)]
mod tests {
    use crate::model::*;
    use emath::vec2;

    /// Two residue labels in a row and one below; the bond from the last
    /// character of "Cys" leaves under the "s", not under the label centre.
    fn chain() -> Doc {
        let mut d = Doc::default();
        let a = d.add(vec2(0., 0.), "Cys");
        let b = d.add(vec2(60., 0.), "Tyr");
        let c = d.add(vec2(0., 60.), "Gly");
        d.link(a, b, 1);
        d.link(a, c, 1);
        d
    }

    fn bond_lines(d: &Doc, k: usize) -> Vec<(V2, V2)> {
        let g = crate::bonds::Graph::new(d);
        crate::bonds::bond_marks(d, &g, k, &|_| true)
            .into_iter()
            .filter_map(|m| match m {
                crate::Mark::Line(p, q) => Some((p, q)),
                _ => None,
            })
            .collect()
    }
    type V2 = emath::Vec2;

    #[test]
    fn bond_leaves_from_the_attachment_character() {
        let d = chain();
        let plain = bond_lines(&d, 1);
        let mut e = d.clone();
        e.meta_mut(1).attach = [Some(2), None];
        let moved = bond_lines(&e, 1);
        assert_eq!(plain.len(), 1);
        assert_eq!(moved.len(), 1);
        // Without the attribute the vertical bond starts under the label
        // centre; with it, under the "s" (right of the centre).
        assert!(plain[0].0.x.abs() < 0.5, "{plain:?}");
        let (off, _) = crate::labels::char_box(&e, 0, 2, &crate::bonds::Graph::new(&e).adj[0]).unwrap();
        assert!(off.x > 3., "{off:?}");
        // The bond runs from the "s" towards Gly: it starts right of the
        // centre, on the line from the character to the other atom.
        assert!(moved[0].0.x > 5., "{moved:?} {off:?}");
        let along = (moved[0].1 - moved[0].0).normalized();
        let from_char = (moved[0].0 - off).normalized();
        assert!(along.dot(from_char) > 0.999, "{moved:?} {off:?}");
        // It still stops short of the label.
        assert!(moved[0].0.y > 5.);
        // The first character of "Tyr" is left of its centre.
        let (t, _) = crate::labels::char_box(&e, 1, 0, &crate::bonds::Graph::new(&e).adj[1]).unwrap();
        assert!(t.x < -3.);
        // An index past the label is ignored.
        let mut f = d.clone();
        f.meta_mut(1).attach = [Some(9), None];
        assert_eq!(bond_lines(&f, 1), plain);
        // Every exporter draws the moved bond (they all draw `bond_marks`).
        assert_ne!(e.svg(false), d.svg(false));
        assert_ne!(e.pdf(false).unwrap(), d.pdf(false).unwrap());
        use crate::imgexport::{export, ImageFormat, ImageOptions};
        for f in [ImageFormat::Png, ImageFormat::Emf, ImageFormat::Eps, ImageFormat::Wmf] {
            let o = ImageOptions { dpi: 150, transparent: false };
            assert_ne!(export(&e, f, false, o).unwrap(), export(&d, f, false, o).unwrap(), "{f:?}");
        }
    }
}
