//! Chemical symbols attached to atoms: charges, radicals, lone pairs, H-dot
//! and H-dash, attachment points and polymer beads (WP8). A symbol stores
//! its atom index and an offset, so it moves with the atom; charge and
//! radical symbols change the atom's charge and radical state.
use crate::{
    figures::Pen,
    model::{Doc, Radical},
    render::Mark,
};
use eframe::egui::{vec2, Vec2 as V};
use serde::{Deserialize, Serialize};
use std::f32::consts::{FRAC_1_SQRT_2, TAU};

const UP_RIGHT: V = vec2(FRAC_1_SQRT_2, -FRAC_1_SQRT_2);
/// `Symbol::atom` of a free-standing symbol (a reaction "+" between
/// molecules, R4-2): its `offset` is its absolute position and it changes no
/// atom.
pub const FREE: usize = usize::MAX;

#[derive(Clone, Copy, Debug, Default, PartialEq, Eq, Serialize, Deserialize)]
pub enum SymKind {
    #[default]
    CirclePlus,
    Plus,
    CircleMinus,
    Minus,
    RadicalCation,
    RadicalAnion,
    Radical,
    LonePair,
    LonePairBar,
    HDot,
    HDash,
    /// Numbered attachment point.
    Diamond,
    Star,
    /// Wavy attachment mark.
    Wavy,
    /// Polymer bead.
    Bead,
}
use SymKind::*;
impl SymKind {
    /// Palette order (the lone-pair bar comes from Alt with the lone pair).
    pub const ALL: [Self; 14] = [
        CirclePlus,
        Plus,
        CircleMinus,
        Minus,
        RadicalCation,
        RadicalAnion,
        Radical,
        LonePair,
        HDot,
        HDash,
        Diamond,
        Star,
        Wavy,
        Bead,
    ];
    pub fn name(self) -> &'static str {
        match self {
            CirclePlus => "Circled plus",
            Plus => "Plus",
            CircleMinus => "Circled minus",
            Minus => "Minus",
            RadicalCation => "Radical cation",
            RadicalAnion => "Radical anion",
            Radical => "Radical",
            LonePair => "Lone pair",
            LonePairBar => "Lone pair (bar)",
            HDot => "H dot",
            HDash => "H dash",
            Diamond => "Attachment (numbered)",
            Star => "Attachment (star)",
            Wavy => "Attachment (wavy)",
            Bead => "Polymer bead",
        }
    }
    /// Charge change and whether it makes the atom a radical.
    pub fn effect(self) -> (i32, bool) {
        match self {
            CirclePlus | Plus => (1, false),
            CircleMinus | Minus => (-1, false),
            RadicalCation => (1, true),
            RadicalAnion => (-1, true),
            Radical => (0, true),
            _ => (0, false),
        }
    }
    /// Distance from the atom centre at label size 18.
    fn radius(self) -> f32 {
        match self {
            HDot | HDash => 0.,
            LonePair | LonePairBar | Radical => 11.,
            Wavy => 16.,
            _ => 14.,
        }
    }
}
#[derive(Clone, Copy, Debug, PartialEq, Serialize, Deserialize)]
pub struct Symbol {
    pub atom: usize,
    pub kind: SymKind,
    pub offset: V,
    /// Rank of a numbered attachment point.
    #[serde(default, skip_serializing_if = "crate::model::is_zero")]
    pub n: u8,
    /// ChemDraw drawing order (`Z`) when read from a file: the symbol is
    /// drawn among the shapes, under those drawn after it (R8-V).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub z: Option<i64>,
    /// Colour of the symbol (R9-V, `crate::symbol_ink`): by default it
    /// follows its atom; a symbol read from ChemDraw keeps its own colour,
    /// or the foreground when it has none.
    #[serde(default, skip_serializing_if = "crate::symbol_ink::is_atom")]
    pub ink: crate::symbol_ink::SymInk,
}
impl Symbol {
    pub fn pos(&self, d: &Doc) -> V {
        d.atoms
            .get(self.atom)
            .map_or(self.offset, |a| a.p + self.offset)
    }
}
fn dir(v: V) -> V {
    if v.length() < 1e-6 {
        UP_RIGHT
    } else {
        v.normalized()
    }
}
pub fn valid(d: &Doc) -> bool {
    d.symbols.len() <= 10000
        && d.symbols.iter().all(|s| {
            s.offset.is_finite() && s.offset.length() < if s.atom == FREE { 1e7 } else { 1000. }
        })
}
/// Drop symbols and arrow links whose atoms no longer exist.
pub fn sanitize(d: &mut Doc) {
    let n = d.atoms.len();
    d.symbols.retain(|s| s.atom < n || s.atom == FREE && s.kind == Plus);
    for a in &mut d.arrows {
        crate::arrows::remap(a, &|i| (i < n).then_some(i))
    }
}
/// The atom has a charge symbol, which then stands for its charge.
pub fn charge_shown(d: &Doc, i: usize) -> bool {
    d.symbols
        .iter()
        .any(|s| s.atom == i && s.kind.effect().0 != 0)
}
pub fn radical_shown(d: &Doc, i: usize) -> bool {
    d.symbols.iter().any(|s| s.atom == i && s.kind.effect().1)
}
/// Symbol under `p` (world units, tolerance in pixels at `zoom`).
pub fn pick(d: &Doc, p: V, zoom: f32) -> Option<usize> {
    let tol = 7. / zoom.max(1e-3);
    d.symbols
        .iter()
        .enumerate()
        .map(|(j, s)| (j, (s.pos(d) - p).length()))
        .filter(|x| x.1 <= tol)
        .min_by(|x, y| x.1.total_cmp(&y.1))
        .map(|x| x.0)
}
/// The direction around atom `i` farthest from its bonds and symbols,
/// preferring upper right.
pub fn free_direction(d: &Doc, i: usize) -> V {
    let p = d.atoms[i].p;
    let mut taken: Vec<V> = d
        .bonds
        .iter()
        .filter(|b| b.0 == i || b.1 == i)
        .map(|b| dir(d.atoms[b.0 + b.1 - i].p - p))
        .collect();
    taken.extend(
        d.symbols
            .iter()
            .filter(|s| s.atom == i && s.offset.length() > 0.1)
            .map(|s| dir(s.offset)),
    );
    let start = -std::f32::consts::FRAC_PI_4;
    (0..16)
        .map(|k| V::angled(start + k as f32 * TAU / 16.))
        .max_by(|x, y| {
            let gap = |v: &V| taken.iter().map(|t| t.dot(*v)).fold(-1f32, f32::max);
            // Earlier candidates win ties.
            gap(y).total_cmp(&gap(x)).then(std::cmp::Ordering::Greater)
        })
        .unwrap_or(UP_RIGHT)
}
fn apply(d: &mut Doc, i: usize, kind: SymKind, sign: i32) {
    let (dq, radical) = kind.effect();
    let a = &mut d.atoms[i];
    a.q = (a.q + dq * sign).clamp(-8, 8);
    if radical {
        if sign > 0 {
            if a.radical.absent() {
                a.radical = Radical::Doublet
            }
        } else if !radical_shown(d, i) {
            d.atoms[i].radical = Radical::None
        }
    }
}
/// Add a symbol to atom `i` in direction `toward` (None: the free side).
pub fn attach(d: &mut Doc, i: usize, kind: SymKind, toward: Option<V>) -> usize {
    let scale = d.style.label / 18.;
    let direction = toward.map(dir).unwrap_or_else(|| free_direction(d, i));
    let n = if kind == Diamond {
        d.symbols
            .iter()
            .filter(|s| s.kind == Diamond)
            .map(|s| s.n)
            .max()
            .unwrap_or(0)
            .saturating_add(1)
    } else {
        0
    };
    d.symbols.push(Symbol {
        atom: i,
        kind,
        offset: direction * kind.radius() * scale,
        n,
        z: None,
        ink: Default::default(),
    });
    apply(d, i, kind, 1);
    d.symbols.len() - 1
}
/// Remove symbol `j`, undoing its effect on the atom.
pub fn detach(d: &mut Doc, j: usize) {
    let s = d.symbols.remove(j);
    if s.atom < d.atoms.len() {
        apply(d, s.atom, s.kind, -1)
    }
}
/// Erase-tool hook: removes the symbol under `p`.
pub fn erase(d: &mut Doc, p: V, zoom: f32) -> bool {
    match pick(d, p, zoom) {
        Some(j) => {
            detach(d, j);
            true
        }
        None => false,
    }
}
/// Move symbol `j` around its atom toward `q`, keeping its distance.
pub fn reposition(d: &mut Doc, j: usize, q: V) {
    let s = d.symbols[j];
    if s.kind.radius() == 0. {
        return;
    }
    let Some(a) = d.atoms.get(s.atom) else { return };
    let r = s.offset.length();
    d.symbols[j].offset = dir(q - a.p) * r
}
/// The Chemical Symbols tool gesture. A click on or near an atom (within
/// the fixed bond length) attaches the symbol to the nearest atom; a drag
/// from the atom sets its direction; a drag that starts on an existing
/// symbol (Shift+drag in ChemDraw terms) moves it around its atom. Alt
/// turns the lone pair into a lone-pair bar.
pub fn gesture(d: &mut Doc, kind: SymKind, p: V, q: V, alt: bool, zoom: f32) {
    let click = (q - p).length() < 5.;
    if let Some(j) = pick(d, p, zoom) {
        if !click {
            reposition(d, j, q)
        }
        return;
    }
    let reach = d.bond_length().max(1.);
    let Some(i) = crate::bonds::pick_atom(d, p, zoom).or_else(|| d.near(p, reach)) else {
        return;
    };
    let kind = if alt && kind == LonePair {
        LonePairBar
    } else {
        kind
    };
    let a = d.atoms[i].p;
    let toward = if !click {
        Some(q - a)
    } else if (p - a).length() * zoom > 8. {
        Some(p - a)
    } else {
        None
    };
    attach(d, i, kind, toward);
}
/// Renumber after atom `gone` was removed (symbols on it go with it) and
/// fix electron-pushing arrow links.
pub fn atom_removed(d: &mut Doc, gone: usize) {
    d.symbols.retain(|s| s.atom != gone);
    for s in &mut d.symbols {
        s.atom -= usize::from(s.atom > gone && s.atom != FREE)
    }
    crate::arrows::atom_removed(d, gone)
}
/// Carry symbols and arrow links into a cropped copy whose atoms are
/// `ids` (in order) from `src`.
pub fn crop(src: &Doc, ids: &[usize], out: &mut Doc) {
    let index = |i: usize| ids.iter().position(|&x| x == i);
    out.symbols = src
        .symbols
        .iter()
        .filter_map(|s| {
            Some(Symbol {
                atom: index(s.atom)?,
                ..*s
            })
        })
        .collect();
    for a in &mut out.arrows {
        crate::arrows::remap(a, &index)
    }
}
/// After pasting `clip` with its atoms appended at `offset` and its arrows
/// appended from `first_arrow`, carry symbols and links along.
pub fn pasted(d: &mut Doc, clip: &Doc, offset: usize, first_arrow: usize) {
    let n = clip.atoms.len();
    for a in &mut d.arrows[first_arrow..] {
        crate::arrows::remap(a, &|i| (i < n).then_some(i + offset))
    }
    d.symbols
        .extend(clip.symbols.iter().filter(|s| s.atom < n).map(|s| Symbol {
            atom: s.atom + offset,
            ..*s
        }));
}
fn circle(c: V, r: f32, pen: Pen) -> Mark {
    Mark::Path(
        (0..=28)
            .map(|k| c + V::angled(k as f32 * TAU / 28.) * r)
            .collect(),
        pen,
    )
}
pub fn marks(d: &Doc) -> Vec<Mark> {
    let mut out = vec![];
    let scale = d.style.label / 18.;
    let ink = d.style.color();
    let pen = Pen {
        rgb: d.style.ink,
        width: crate::symbol_ink::pen_width(d.style.stroke),
        filled: false,
        dashed: false,
        outline: true,
        ..Pen::default()
    };
    let line = |a: V, b: V| Mark::Path(vec![a, b], pen);
    for s in &d.symbols {
        if s.atom == FREE {
            // A reaction "+" is drawn at caption size.
            let r = free_radius(d);
            out.push(line(s.offset - vec2(r, 0.), s.offset + vec2(r, 0.)));
            out.push(line(s.offset - vec2(0., r), s.offset + vec2(0., r)));
            continue;
        }
        let Some(atom) = d.atoms.get(s.atom) else {
            continue;
        };
        let c = atom.p + s.offset;
        let k = scale;
        let along = dir(s.offset);
        let across = vec2(-along.y, along.x);
        let plus = |out: &mut Vec<Mark>, c: V, r: f32| {
            out.push(line(c - vec2(r, 0.), c + vec2(r, 0.)));
            out.push(line(c - vec2(0., r), c + vec2(0., r)));
        };
        match s.kind {
            CirclePlus => {
                out.push(circle(c, 5.5 * k, pen));
                plus(&mut out, c, 3.2 * k)
            }
            CircleMinus => {
                out.push(circle(c, 5.5 * k, pen));
                out.push(line(c - vec2(3.2 * k, 0.), c + vec2(3.2 * k, 0.)))
            }
            Plus => plus(&mut out, c, 4. * k),
            Minus => out.push(line(c - vec2(4. * k, 0.), c + vec2(4. * k, 0.))),
            RadicalCation | RadicalAnion => {
                out.push(Mark::Dot(c - vec2(4. * k, 0.), 1.6 * k, ink));
                let m = c + vec2(3. * k, 0.);
                if s.kind == RadicalCation {
                    plus(&mut out, m, 3. * k)
                } else {
                    out.push(line(m - vec2(3. * k, 0.), m + vec2(3. * k, 0.)))
                }
            }
            Radical => out.push(Mark::Dot(c, 1.7 * k, ink)),
            LonePair => {
                for sgn in [-1., 1.] {
                    out.push(Mark::Dot(c + across * 2.3 * sgn * k, 1.45 * k, ink))
                }
            }
            LonePairBar => out.push(line(c - across * 3.5 * k, c + across * 3.5 * k)),
            HDot => out.push(Mark::Dot(c, 3. * k, ink)),
            HDash => {
                out.push(circle(c, 3. * k, pen));
                out.push(line(c - vec2(3. * k, 0.), c + vec2(3. * k, 0.)))
            }
            Diamond => {
                let r = 6.5 * k;
                out.push(Mark::Path(
                    vec![
                        c + vec2(0., -r),
                        c + vec2(r, 0.),
                        c + vec2(0., r),
                        c + vec2(-r, 0.),
                        c + vec2(0., -r),
                    ],
                    pen,
                ));
                // Building/Display ▸ hide alternative-group ranks (R4-3).
                if s.n > 0 && !crate::prefs::lookup(|p| p.hide_alt_rank) {
                    out.push(Mark::Text(c, s.n.to_string(), 8. * k, ink))
                }
            }
            Star => {
                for t in 0..3 {
                    let v = V::angled(t as f32 * TAU / 6. + TAU / 4.) * 4. * k;
                    out.push(line(c - v, c + v))
                }
            }
            Wavy => {
                let pts = (0..=24)
                    .map(|t| {
                        let x = (t as f32 / 24. - 0.5) * 16. * k;
                        c + across * x + along * (x * 0.8).sin() * 2.2 * k
                    })
                    .collect();
                out.push(Mark::Path(pts, pen))
            }
            Bead => {
                let mut filled = pen;
                filled.filled = true;
                filled.fill = d.style.ink;
                filled.opacity = 100;
                out.push(circle(c, 5. * k, filled))
            }
        }
    }
    out
}
/// Half the width of a free-standing "+" (caption size).
pub fn free_radius(d: &Doc) -> f32 {
    (d.style.caption * 0.36).max(2.)
}
/// A free-standing "+" at `at` (R4-2).
pub fn free_plus(at: V) -> Symbol {
    Symbol {
        atom: FREE,
        kind: Plus,
        offset: at,
        n: 0,
        z: None,
        ink: Default::default(),
    }
}
/// Box of free symbol `s`.
pub fn free_box(d: &Doc, s: &Symbol) -> emath::Rect {
    emath::Rect::from_center_size(s.offset.to_pos2(), V::splat(2. * free_radius(d)))
}
/// Free symbol under `p` (tolerance in pixels at `zoom`).
pub fn pick_free(d: &Doc, p: V, zoom: f32) -> Option<usize> {
    let tol = 4. / zoom.max(1e-3);
    d.symbols
        .iter()
        .position(|s| s.atom == FREE && free_box(d, s).expand(tol).contains(p.to_pos2()))
}
/// Indices of the free symbols.
pub fn free_ids(d: &Doc) -> Vec<usize> {
    (0..d.symbols.len()).filter(|&j| d.symbols[j].atom == FREE).collect()
}
/// Paste: free symbols of `clip`, moved by `delta` (their positions are
/// absolute). Returns their new indices.
pub fn pasted_free(d: &mut Doc, clip: &Doc, delta: V) -> Vec<usize> {
    let first = d.symbols.len();
    for s in clip.symbols.iter().filter(|s| s.atom == FREE) {
        d.symbols.push(Symbol {
            offset: s.offset + delta,
            ..*s
        })
    }
    (first..d.symbols.len()).collect()
}
/// Selection boxes of the selected free symbols.
pub fn paint_selected(ids: &[usize], d: &Doc, p: &eframe::egui::Painter, o: eframe::egui::Pos2, z: f32) {
    for s in ids.iter().filter_map(|&j| d.symbols.get(j)).filter(|s| s.atom == FREE) {
        let b = free_box(d, s);
        p.rect_filled(
            emath::Rect::from_min_max(o + b.min.to_vec2() * z, o + b.max.to_vec2() * z).expand(3.),
            3.,
            crate::render::BLUE.gamma_multiply(0.16),
        );
    }
}
/// Palette glyph for a symbol tool, drawn by the same code.
pub fn icon(kind: SymKind) -> Vec<Mark> {
    let mut d = Doc::default();
    d.add(V::ZERO, "C");
    d.symbols.push(Symbol {
        atom: 0,
        kind,
        offset: V::ZERO,
        n: 1,
        z: None,
        ink: Default::default(),
    });
    marks(&d)
}
#[cfg(test)]
mod tests {
    use super::*;
    use crate::editor::{Editor, Tool};

    fn ammonia() -> Doc {
        Doc::from_smiles("N").unwrap()
    }
    #[test]
    fn circle_plus_on_ammonia_gives_ammonium() {
        let mut d = ammonia();
        assert_eq!(d.analyze().formula(), "H3N");
        let n = d.atoms.iter().position(|a| a.e == "N").unwrap();
        let p = d.atoms[n].p;
        gesture(&mut d, CirclePlus, p, p, false, 1.);
        assert_eq!(d.symbols.len(), 1);
        assert_eq!(d.atoms[n].q, 1);
        let a = d.analyze();
        assert_eq!(a.counts.get("H"), Some(&4));
        assert_eq!(a.charge, 1);
        // The symbol stands for the charge: no "+" text is drawn.
        let texts: Vec<String> = d
            .marks(false)
            .into_iter()
            .filter_map(|m| {
                if let Mark::Text(_, t, ..) = m {
                    Some(t)
                } else {
                    None
                }
            })
            .collect();
        assert!(!texts.iter().any(|t| t.contains('+')), "{texts:?}");
        // Erasing it restores NH3.
        let at = p + d.symbols[0].offset;
        assert!(erase(&mut d, at, 1.));
        assert_eq!(d.atoms[n].q, 0);
        assert_eq!(d.analyze().counts.get("H"), Some(&3));
    }
    #[test]
    fn symbols_move_with_the_molecule() {
        let mut e = Editor {
            doc: Doc::from_smiles("CO").unwrap(),
            ..Default::default()
        };
        let o = e.doc.atoms.iter().position(|a| a.e == "O").unwrap();
        let p = e.doc.atoms[o].p;
        let (d, _) = e.gesture(Tool::Symbol(CircleMinus), p, p, false);
        e.change(d);
        let before = e.doc.symbols[0].pos(&e.doc);
        e.select_all();
        e.nudge(vec2(30., -12.));
        assert_eq!(e.doc.symbols[0].pos(&e.doc), before + vec2(30., -12.));
        assert_eq!(e.doc.atoms[o].q, -1);
        // Copy/paste carries the symbol to the copy's atom.
        e.copy();
        e.paste();
        assert_eq!(e.doc.symbols.len(), 2);
        assert_eq!(e.doc.symbols[1].atom, o + 2);
        assert_eq!(e.doc.atoms[o + 2].q, -1);
        // Deleting an atom removes its symbol and renumbers the rest.
        e.selection = Default::default();
        e.selection.atoms = vec![o];
        e.delete();
        assert_eq!(e.doc.symbols.len(), 1);
        assert_eq!(e.doc.symbols[0].atom, o + 1);
        let back = Doc::parse(&serde_json::to_string(&e.doc).unwrap(), "bond").unwrap();
        assert_eq!(back.symbols, e.doc.symbols);
    }
    #[test]
    fn nearest_atom_within_fixed_length_and_drag_reposition() {
        let mut d = Doc::from_smiles("CC").unwrap();
        let a0 = d.atoms[0].p;
        // Click 30 units from atom 0 (inside one bond length).
        let far = a0 + vec2(0., -30.);
        gesture(&mut d, Radical, far, far, false, 1.);
        assert_eq!(d.symbols[0].atom, 0);
        assert!(!d.atoms[0].radical.absent());
        assert!(dir(d.symbols[0].offset).y < -0.99);
        // Nothing within reach: ignored.
        let none = a0 + vec2(0., 400.);
        gesture(&mut d, Plus, none, none, false, 1.);
        assert_eq!(d.symbols.len(), 1);
        // Drag the symbol around the atom; the distance stays.
        let r = d.symbols[0].offset.length();
        let at = d.symbols[0].pos(&d);
        gesture(&mut d, Radical, at, a0 + vec2(50., 0.), false, 1.);
        assert!((d.symbols[0].offset - vec2(r, 0.)).length() < 1e-3);
        assert_eq!(d.symbols.len(), 1);
        // Alt turns a lone pair into a bar.
        let p1 = d.atoms[1].p;
        gesture(&mut d, LonePair, p1, p1, true, 1.);
        assert_eq!(d.symbols[1].kind, LonePairBar);
        // Numbered attachment points count up.
        gesture(&mut d, Diamond, p1, p1 + vec2(0., 40.), false, 1.);
        gesture(&mut d, Diamond, a0, a0 + vec2(0., 40.), false, 1.);
        assert_eq!((d.symbols[2].n, d.symbols[3].n), (1, 2));
        for k in SymKind::ALL {
            assert!(!icon(k).is_empty(), "{k:?}");
        }
    }
    #[test]
    fn radical_symbol_changes_hydrogen_count() {
        let mut d = Doc::from_smiles("C").unwrap();
        let p = d.atoms[0].p;
        gesture(&mut d, Radical, p, p, false, 1.);
        assert_eq!(d.analyze().counts.get("H"), Some(&3));
        detach(&mut d, 0);
        assert!(d.atoms[0].radical.absent());
        assert_eq!(d.analyze().counts.get("H"), Some(&4));
    }

    #[test]
    fn copy_keeps_symbols_on_their_atoms() {
        let mut d = Doc::from_smiles("CCN").unwrap();
        let n = d.atoms.iter().position(|a| a.e == "N").unwrap();
        attach(&mut d, n, CirclePlus, None);
        let mut e = Editor {
            doc: d,
            ..Default::default()
        };
        // Shift-click order (N first) is not index order.
        let mut sel = vec![n];
        sel.extend((0..e.doc.atoms.len()).filter(|&i| i != n));
        e.selection.atoms = sel;
        e.copy();
        assert_eq!(e.clip.symbols.len(), 1);
        assert_eq!(e.clip.atoms[e.clip.symbols[0].atom].e, "N");
        e.paste();
        let s = e.doc.symbols.last().unwrap();
        assert!(s.atom >= 3 && e.doc.atoms[s.atom].e == "N");
        // Atoms selected through a bond bring their symbols too.
        let k = (0..e.doc.bonds.len())
            .find(|&k| e.doc.bonds[k].0 == n || e.doc.bonds[k].1 == n)
            .unwrap();
        e.selection = Default::default();
        e.selection.bonds = vec![k];
        e.copy();
        assert_eq!(e.clip.symbols.len(), 1);
        assert_eq!(e.clip.atoms[e.clip.symbols[0].atom].e, "N");
    }

    #[test]
    fn flip_and_rotate_turn_symbols_with_their_atom() {
        let mut d = Doc::from_smiles("CN").unwrap();
        let n = d.atoms.iter().position(|a| a.e == "N").unwrap();
        attach(&mut d, n, CirclePlus, Some(V::new(1., 0.2)));
        let mut e = Editor {
            doc: d,
            ..Default::default()
        };
        e.selection = crate::selection::Selection::all(&e.doc);
        let before = e.doc.symbols[0].offset;
        e.exec(crate::commands::Cmd::FlipH, &eframe::egui::Context::default());
        let after = e.doc.symbols[0].offset;
        assert!((after.x + before.x).abs() < 1e-3 && (after.y - before.y).abs() < 1e-3);
        // Rotating by 90° turns the offset, keeping its length.
        e.selection = crate::selection::Selection::all(&e.doc);
        e.rotate_selection(std::f32::consts::FRAC_PI_2);
        let turned = e.doc.symbols[0].offset;
        assert!((turned.length() - after.length()).abs() < 1e-3);
        assert!(turned.dot(after).abs() < 1e-3 * after.length_sq());
    }
}
