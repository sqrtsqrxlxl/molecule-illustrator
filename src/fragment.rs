//! Mass Fragmentation and Synthesis / Retrosynthesis cut tools (R4-2).
//!
//! Both tools are a drag across bonds. Mass Fragmentation breaks the
//! crossed bonds homolytically for analysis only: every resulting piece
//! keeps its original hydrogens (a radical), and a formula and exact-mass
//! caption is placed beside it. The drawing itself is not changed. The cut
//! line disappears on release; with Alt it is a curved line that stays as a
//! curve object. A cut that only opens rings leaves one piece and one label.
//!
//! Synthesis and Retrosynthesis cut the crossed bonds of a product into
//! fragments, cap the open valences with implicit hydrogens and lay out a
//! scheme (`crate::reaction_builder::scheme_from_cut`).
use crate::{
    captions::{Caption, Face},
    editor::{Editor, Tool},
    model::*,
    selection::Selection,
};
use eframe::egui::{Painter, Pos2, Stroke};
use emath::{vec2, Vec2 as V};

/// Cubic Bézier control points of the cut from `p` to `q`; curved (Alt)
/// cuts bow to the left of travel.
pub fn controls(p: V, q: V, curved: bool) -> [V; 4] {
    let d = q - p;
    let bow = if curved { d.rot90() * 0.3 } else { V::ZERO };
    [p, p + d / 3. + bow, p + d * (2. / 3.) + bow, q]
}
/// The cut as a polyline.
pub fn cut_path(p: V, q: V, curved: bool) -> Vec<V> {
    if !curved {
        return vec![p, q];
    }
    let [a, b, c, e] = controls(p, q, true);
    (0..=32)
        .map(|k| {
            let t = k as f32 / 32.;
            let s = 1. - t;
            a * (s * s * s) + b * (3. * s * s * t) + c * (3. * s * t * t) + e * (t * t * t)
        })
        .collect()
}
fn cross(a: V, b: V) -> f32 {
    a.x * b.y - a.y * b.x
}
/// Proper intersection of segments `ab` and `cd`.
fn intersects(a: V, b: V, c: V, d: V) -> bool {
    let r = b - a;
    let s = d - c;
    let den = cross(r, s);
    if den.abs() < 1e-9 {
        return false;
    }
    let t = cross(c - a, s) / den;
    let u = cross(c - a, r) / den;
    (0. ..=1.).contains(&t) && (0. ..=1.).contains(&u)
}
/// Bonds crossed by the polyline `path`.
pub fn crossed(d: &Doc, path: &[V]) -> Vec<usize> {
    (0..d.bonds.len())
        .filter(|&k| {
            let b = &d.bonds[k];
            let (a, c) = (d.atoms[b.0].p, d.atoms[b.1].p);
            path.windows(2).any(|w| intersects(w[0], w[1], a, c))
        })
        .collect()
}
/// Connected pieces of the molecules touched by `cut` once the cut bonds
/// are removed (sorted atom lists).
pub fn pieces(d: &Doc, cut: &[usize]) -> Vec<Vec<usize>> {
    let mut touched: Vec<usize> = cut.iter().flat_map(|&k| [d.bonds[k].0, d.bonds[k].1]).collect();
    touched.sort_unstable();
    touched.dedup();
    let mut kept = d.clone();
    let mut gone = cut.to_vec();
    gone.sort_unstable();
    for &k in gone.iter().rev() {
        kept.remove_bond(k)
    }
    let mut out: Vec<Vec<usize>> = kept
        .groups()
        .into_iter()
        .filter(|g| g.iter().any(|i| touched.binary_search(i).is_ok()))
        .collect();
    out.sort();
    out
}
/// One fragment of a mass-fragmentation cut.
#[derive(Clone, Debug, PartialEq)]
pub struct Piece {
    pub atoms: Vec<usize>,
    pub formula: String,
    pub exact: Option<f64>,
    pub mass: f64,
}
impl Piece {
    /// Caption text: formula, then the exact mass (average mass when the
    /// exact one is undefined).
    pub fn text(&self) -> String {
        match self.exact {
            Some(m) => format!("{}\n{m:.4}", self.formula),
            None => format!("{}\n{:.2}", self.formula, self.mass),
        }
    }
}
/// Homolytic pieces of the cut: each piece keeps the hydrogens its atoms
/// had in the whole molecule.
pub fn analyze_cut(d: &Doc, cut: &[usize]) -> Vec<Piece> {
    let full = d.valences();
    let mut kept = d.clone();
    let mut gone = cut.to_vec();
    gone.sort_unstable();
    gone.dedup();
    for &k in gone.iter().rev() {
        kept.remove_bond(k)
    }
    let open = kept.valences();
    pieces(d, cut)
        .into_iter()
        .map(|ids| {
            let mut a = kept.subset(&ids).analyze();
            // Hydrogens the subset added on the cut atoms come off again.
            let added: i32 = ids
                .iter()
                .map(|&i| (kept.hydrogens(i, open[i]) - d.hydrogens(i, full[i])).max(0))
                .sum();
            if added > 0 {
                if let Some(h) = a.counts.get_mut("H") {
                    *h = h.saturating_sub(added as usize)
                }
                a.counts.retain(|_, n| *n > 0);
                a.mass = a
                    .counts
                    .iter()
                    .map(|(e, n)| crate::isotopes::weight(e) * *n as f64)
                    .sum();
            }
            Piece {
                atoms: ids,
                formula: a.formula(),
                exact: a.exact_mass(),
                mass: a.mass,
            }
        })
        .collect()
}
/// A caption centred at `at` with the formula digits (first line) lowered.
pub fn label(d: &Doc, at: V, text: String) -> Caption {
    let mut c = Caption::plain(at, text);
    let mut faces = c.faces();
    for (k, ch) in c.1.chars().enumerate() {
        if ch == '\n' {
            break;
        }
        if ch.is_ascii_digit() {
            faces[k] = Face {
                flags: 32,
                ..Default::default()
            }
        }
    }
    c.set_faces(&faces);
    c.2.align = crate::captions::Justify::Center;
    let r = c.layout(d.style).0;
    c.0 += at - r.center().to_vec2();
    c
}
/// Where the labels of `pieces` go for a cut from `p` to `q`: beside the
/// end of the cut line, one on each side, or under each piece when the cut
/// makes more than two.
fn anchors(d: &Doc, pieces: &[Piece], p: V, q: V) -> Vec<V> {
    let len = d.bond_length().max(1.);
    let u = if (q - p).length() > 1e-3 { (q - p).normalized() } else { vec2(1., 0.) };
    let n = u.rot90();
    let mid = (p + q) * 0.5;
    let side = |ids: &[usize]| {
        let c = ids.iter().fold(V::ZERO, |s, &i| s + d.atoms[i].p) / ids.len().max(1) as f32;
        if (c - mid).dot(n) >= 0. {
            1.
        } else {
            -1.
        }
    };
    if pieces.len() == 1 {
        return vec![q + u * 0.9 * len];
    }
    if let [a, b] = pieces {
        if side(&a.atoms) != side(&b.atoms) {
            return [a, b]
                .iter()
                .map(|x| q + u * 0.5 * len + n * side(&x.atoms) * 0.9 * len)
                .collect();
        }
    }
    pieces
        .iter()
        .map(|x| {
            let r = crate::reaction_layout::molecule_box(d, &x.atoms);
            vec2(r.center().x, r.bottom() + 0.8 * len)
        })
        .collect()
}
/// The Mass Fragmentation gesture: labels for each piece of the cut from
/// `p` to `q`; `curved` (Alt) also keeps the cut line as a curve.
pub fn gesture(d: &mut Doc, ids: &mut Selection, p: V, q: V, curved: bool) {
    if (q - p).length() < 5. {
        return;
    }
    let path = cut_path(p, q, curved);
    let cut = crossed(d, &path);
    if cut.is_empty() {
        return;
    }
    let pieces = analyze_cut(d, &cut);
    let first = d.notes.len();
    for (piece, at) in pieces.iter().zip(anchors(d, &pieces, p, q)) {
        let c = label(d, at, piece.text());
        d.notes.push(c)
    }
    ids.notes = (first..d.notes.len()).collect();
    if curved {
        let pen = crate::figures::Pen {
            width: d.style.stroke,
            rgb: d.style.ink,
            ..Default::default()
        };
        d.figures.push(crate::curves::new_curve(&controls(p, q, true), pen));
    }
}
/// The Synthesis / Retrosynthesis gesture across product bonds.
pub fn synth_gesture(d: &mut Doc, ids: &mut Selection, p: V, q: V, retro: bool) {
    if (q - p).length() < 5. {
        return;
    }
    let cut = crossed(d, &[p, q]);
    if cut.is_empty() {
        return;
    }
    if let Ok(atoms) = crate::reaction_builder::scheme_from_cut(d, &cut, retro) {
        ids.atoms = atoms
    }
}
/// The cut line while dragging.
pub fn overlay(e: &Editor, painter: &Painter, o: Pos2, z: f32, q: V, free: bool) {
    let Some(p) = e.start else { return };
    let curved = match e.tool {
        Tool::MassFrag => free,
        Tool::SynthCut(_) => false,
        _ => return,
    };
    if (q - p).length() < 5. {
        return;
    }
    let pts: Vec<Pos2> = cut_path(p, q, curved).into_iter().map(|v| o + v * z).collect();
    painter.extend(eframe::egui::Shape::dashed_line(
        &pts,
        Stroke::new(1.4, crate::render::BLUE),
        5.,
        3.,
    ));
}

#[cfg(test)]
mod tests {
    use super::*;

    fn ethanol() -> Doc {
        let mut d = Doc::default();
        let a = d.add(vec2(0., 0.), "C");
        let b = d.add(vec2(48., 0.), "C");
        let c = d.add(vec2(72., -42.), "O");
        d.link(a, b, 1);
        d.link(b, c, 1);
        d
    }

    #[test]
    fn ethanol_cc_cut_gives_methyl_and_hydroxymethyl() {
        let mut d = ethanol();
        let mut ids = Selection::default();
        gesture(&mut d, &mut ids, vec2(24., -40.), vec2(24., 40.), false);
        let mut texts: Vec<String> = d.notes.iter().map(|c| c.1.replace('\n', " ")).collect();
        texts.sort();
        assert_eq!(texts, ["CH3 15.0235", "CH3O 31.0184"]);
        // Only analysis: the bond stays, no line is kept, labels are selected.
        assert_eq!(d.bonds.len(), 2);
        assert!(d.figures.is_empty());
        assert_eq!(ids.notes, vec![0, 1]);
        // The labels sit on opposite sides of the cut line.
        let x: Vec<f32> = d.notes.iter().map(|c| c.layout(d.style).0.center().x).collect();
        assert!((x[0] - 24.) * (x[1] - 24.) < 0., "{x:?}");
        // Formula digits are lowered, the mass is not.
        let c = d.notes.iter().find(|c| c.1.starts_with("CH3\n")).unwrap();
        let f = c.faces();
        assert_eq!(f[2].flags, 32);
        assert!(f[4..].iter().all(|x| x.flags == 0));
    }

    #[test]
    fn alt_keeps_a_curved_line_and_ring_cut_gives_one_label() {
        let mut d = Doc::default();
        d.ring(V::ZERO, 6, false);
        let (lo, hi) = d.bounds();
        let c = (lo + hi) * 0.5;
        let mut ids = Selection::default();
        // Across one ring bond only: the ring opens, one piece.
        let b = &d.bonds[0];
        let m = (d.atoms[b.0].p + d.atoms[b.1].p) * 0.5;
        let out = (m - c).normalized();
        gesture(&mut d, &mut ids, m + out * 15. + out.rot90() * 3., m - out * 15., true);
        assert_eq!(d.notes.len(), 1);
        assert_eq!(d.notes[0].1, "C6H12\n84.0939");
        assert_eq!(d.figures.len(), 1);
        assert_eq!(d.figures[0].kind, crate::figures::FigureKind::Curve);
        // Labels are ordinary captions: the eraser removes one.
        let e = Editor {
            doc: d,
            ..Default::default()
        };
        let at = e.doc.notes[0].layout(e.doc.style).0.center().to_vec2();
        let (d, _) = e.gesture(Tool::Erase, at, at, false);
        assert!(d.notes.is_empty());
    }

    #[test]
    fn no_bond_crossed_changes_nothing() {
        let mut d = ethanol();
        let before = d.clone();
        gesture(&mut d, &mut Selection::default(), vec2(200., 0.), vec2(260., 0.), false);
        assert_eq!(d, before);
        synth_gesture(&mut d, &mut Selection::default(), vec2(200., 0.), vec2(260., 0.), true);
        assert_eq!(d, before);
    }

    #[test]
    fn three_pieces_are_labelled_under_each() {
        // Propane cut across both bonds: two methyls and a methylene.
        let mut d = Doc::default();
        let a = d.add(vec2(0., 0.), "C");
        let b = d.add(vec2(48., -24.), "C");
        let c = d.add(vec2(96., 0.), "C");
        d.link(a, b, 1);
        d.link(b, c, 1);
        let (p, q) = (vec2(-10., -10.), vec2(110., -12.));
        let pieces = analyze_cut(&d, &crossed(&d, &[p, q]));
        let mut f: Vec<String> = pieces.iter().map(|x| x.formula.clone()).collect();
        f.sort();
        assert_eq!(f, ["CH2", "CH3", "CH3"]);
        gesture(&mut d, &mut Selection::default(), p, q, false);
        assert_eq!(d.notes.len(), 3);
        for (k, c) in d.notes.iter().enumerate() {
            let r = c.layout(d.style).0;
            let at = d.atoms[k].p;
            assert!((r.center().x - at.x).abs() < 0.5 && r.center().y > at.y + 20.);
        }
    }
}
