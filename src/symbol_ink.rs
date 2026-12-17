//! Chemical symbols as ChemDraw places and colours them (R9-V, backlog9
//! V3, V4 and V5).
//!
//! - Position: ChemDraw stores a charge, radical or electron symbol's
//!   `BoundingBox` as its position followed by a second point one symbol
//!   width to the left, so the symbol sits at the first point, not between
//!   the two (measured on the Sn2 Sample: the circled minus beside the
//!   iodide sits right of the I with a gap, as ChemDraw draws it). A lone
//!   pair's two points are its two dots, so its centre is their middle.
//!   Bondpaper writes both points at the centre, which reads the same either
//!   way. The Sn2 "extra minus" (V3) was this offset: at its first point the
//!   minus lies on the reaction arrow, where ChemDraw draws it too.
//! - Colour: a symbol has its own colour in ChemDraw. One without a `color`
//!   is drawn in the foreground even on a coloured atom (the blue PR'3 of
//!   Sn2 has a black circled plus). Symbols drawn in Bondpaper keep
//!   following their atom ([`SymInk::Atom`]), and the writer gives them the
//!   atom's colour, so ChemDraw shows them as Bondpaper does.
//! - Weight: charge circles and signs are stroked at the document line
//!   width, as ChemDraw draws them, not a lighter fraction of it (V4).
use crate::{model::Doc, symbols::SymKind, symbols::Symbol};
use emath::{vec2, Vec2 as V};
use serde::{Deserialize, Serialize};

#[derive(Clone, Copy, Debug, Default, PartialEq, Eq, Serialize, Deserialize)]
pub enum SymInk {
    /// The atom's colour (Bondpaper's own symbols).
    #[default]
    Atom,
    /// The document foreground, whatever the atom's colour.
    Foreground,
    /// This colour.
    Rgb([u8; 3]),
}
pub fn is_atom(i: &SymInk) -> bool {
    *i == SymInk::Atom
}

/// The colour `s` is drawn in; `None` is the foreground.
pub fn color(d: &Doc, s: &Symbol) -> Option<[u8; 3]> {
    match s.ink {
        SymInk::Atom => d.atoms.get(s.atom).and_then(|a| a.color),
        SymInk::Foreground => None,
        SymInk::Rgb(c) => Some(c),
    }
}

/// A ChemDraw symbol's colour: its `color`, else the foreground (black is
/// the foreground too).
pub fn read(n: roxmltree::Node, table: &[[u8; 3]]) -> SymInk {
    let rgb = n.attribute("color").and_then(|v| v.trim().parse::<usize>().ok()).and_then(|k| match k {
        0 => Some([0, 0, 0]),
        1 => Some([255, 255, 255]),
        k => table.get(k - 2).copied(),
    });
    match rgb {
        Some(c) if c != [0, 0, 0] => SymInk::Rgb(c),
        _ => SymInk::Foreground,
    }
}

/// Where a symbol with box `bb` (x1 y1 x2 y2, in the file's points) sits:
/// the first point, or for a lone pair the middle of its two dots.
pub fn position(kind: SymKind, bb: &[f32]) -> V {
    let first = vec2(bb[0], bb[1]);
    match kind {
        SymKind::LonePair => (first + vec2(bb[2], bb[3])) * 0.5,
        _ => first,
    }
}

/// Stroke width of charge circles and signs for document line width
/// `stroke` (drawing units).
pub fn pen_width(stroke: f32) -> f32 {
    stroke.max(0.8)
}

#[cfg(test)]
mod tests {
    use super::*;

    /// A hand-written PR'3 / I⁻ pair: a blue phosphorus with a circled plus
    /// stored above it and a circled minus stored beside the iodide, both
    /// without a colour, ChemDraw's way (first point = position, second one
    /// symbol width to the left).
    fn pair_xml() -> &'static str {
        r#"<CDXML BondLength="14.4" LineWidth="0.6" LabelSize="12"><colortable><color r="1" g="1" b="1"/><color r="0" g="0" b="0"/><color r="0" g="0" b="1"/></colortable><page id="1">
        <fragment id="10"><n id="11" p="70 230" color="4" NodeType="Unspecified"><t p="66 234.7"><s font="3" size="12" color="4" face="97">PR'3</s></t></n>
        <graphic id="20" BoundingBox="70.4 219.5 62.9 219.5" GraphicType="Symbol" SymbolType="CirclePlus"><represent attribute="Charge" object="11"/></graphic>
        <graphic id="21" BoundingBox="74.9 242.1 67.4 242.1" GraphicType="Symbol" SymbolType="CircleMinus"><represent attribute="Charge" object="11"/></graphic></fragment>
        <fragment id="30"><n id="31" p="68 244" Element="53"/></fragment>
        </page></CDXML>"#
    }

    #[test]
    fn charge_symbols_sit_at_their_first_point_in_the_foreground() {
        let d = Doc::parse(pair_xml(), "cdxml").unwrap();
        let k = d.style.scale;
        assert_eq!(d.symbols.len(), 2);
        let at: Vec<V> = d.symbols.iter().map(|s| s.pos(&d) * k).collect();
        assert!((at[0] - vec2(70.4, 219.5)).length() < 0.01, "{:?}", at[0]);
        assert!((at[1] - vec2(74.9, 242.1)).length() < 0.01, "{:?}", at[1]);
        // The minus clears the iodide (68 ± 2 pt wide at 12 pt) to its right.
        assert!(at[1].x - 68. > 5.);
        // Neither takes the blue of the phosphorus.
        assert!(d.atoms[0].color.is_some());
        for s in &d.symbols {
            assert_eq!(s.ink, SymInk::Foreground);
            assert_eq!(color(&d, s), None);
        }
        let marks = crate::colors::symbol_marks(&d);
        for m in &marks {
            if let crate::render::Mark::Path(_, pen) = m {
                assert_eq!(pen.rgb, d.style.ink, "{pen:?}");
                // V4: at the document line width.
                assert!((pen.width - d.style.stroke).abs() < 1e-4, "{} {}", pen.width, d.style.stroke);
            }
        }
    }

    #[test]
    fn symbol_colours_survive_a_round_trip_and_bondpaper_symbols_follow_their_atom() {
        let mut d = Doc::parse(pair_xml(), "cdxml").unwrap();
        d.symbols[1].ink = SymInk::Rgb([200, 0, 0]);
        let again = Doc::parse(&d.cdxml(), "cdxml").unwrap();
        assert_eq!(again.symbols[0].ink, SymInk::Foreground);
        assert_eq!(again.symbols[1].ink, SymInk::Rgb([200, 0, 0]));
        let (a, b) = (again.symbols[1].pos(&again) - again.symbols[0].pos(&again), d.symbols[1].pos(&d) - d.symbols[0].pos(&d));
        assert!((a - b).length() < 0.01);
        // A symbol added in Bondpaper to a coloured atom is drawn and saved
        // in the atom's colour.
        let mut e = Doc::default();
        e.add(V::ZERO, "N");
        e.atoms[0].color = Some([0, 0, 255]);
        crate::symbols::attach(&mut e, 0, SymKind::CirclePlus, None);
        assert_eq!(color(&e, &e.symbols[0]), Some([0, 0, 255]));
        let back = Doc::parse(&e.cdxml(), "cdxml").unwrap();
        assert_eq!(color(&back, &back.symbols[0]), Some([0, 0, 255]));
        // Old .bond symbols (no ink) still read and follow the atom.
        let json = r#"{"atom":0,"kind":"CirclePlus","offset":[1.0,2.0]}"#;
        let s: Symbol = serde_json::from_str(json).unwrap();
        assert_eq!(s.ink, SymInk::Atom);
    }

    #[test]
    fn a_lone_pair_is_centred_between_its_dots() {
        let p = position(SymKind::LonePair, &[446.98, 360.56, 449.88, 360.56]);
        assert!((p - vec2(448.43, 360.56)).length() < 0.01);
        assert_eq!(position(SymKind::Radical, &[191.89, 248.44, 182.87, 248.44]), vec2(191.89, 248.44));
    }
}
