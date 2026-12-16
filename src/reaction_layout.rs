//! Structure > Clean Up Reaction (Ctrl+Shift+X).
//!
//! Lays a reaction scheme out in reading order on one baseline: reactants,
//! "+" signs, the arrow with its conditions above and below, products. The
//! gaps between neighbouring objects are equal, "+" signs are regenerated
//! centred between molecules as free-standing Plus symbols (R4-2; older "+"
//! captions are accepted and replaced), each arrow is sized to its widest condition
//! text, and a scheme wider than the wrap width continues on a new row.
//! Captions under a molecule (compound labels) move with it.
use crate::{captions::Caption, editor::Editor, files::Result, model::*};
use eframe::egui::Rect;
use emath::{vec2, Vec2 as V};

/// Gap between neighbouring objects, in bond lengths.
pub const GAP: f32 = 0.6;
/// Shortest reaction arrow, in bond lengths.
pub const ARROW: f32 = 2.5;
/// Width at which a scheme wraps, in bond lengths.
pub const WRAP: f32 = 30.;
/// Clearance between an arrow end and its widest reagent line, in bond
/// lengths (the arrow is at least the widest line plus twice this).
pub const MARGIN: f32 = 0.5;
/// Largest scale of a molecule drawn over or under an arrow.
pub const REAGENT_SCALE: f32 = 0.8;

fn straight(a: &crate::arrows::Shaft) -> bool {
    a.2.reaction() && !a.2.curved() && a.3 == 0.
}
pub fn has_reaction(d: &Doc) -> bool {
    d.arrows.iter().any(straight)
}
fn is_plus(c: &Caption) -> bool {
    matches!(c.1.trim(), "+" | "＋")
}

/// Box of a molecule including its atom labels.
pub fn molecule_box(d: &Doc, ids: &[usize]) -> Rect {
    let v = d.valences();
    let size = d.style.label;
    let mut r = Rect::NOTHING;
    for &i in ids {
        let a = &d.atoms[i];
        let labeled = a.e != "C" || a.q != 0 || a.isotope != 0 || a.show_c == Some(true);
        let half = if labeled {
            let h = d.hydrogens(i, v[i]).clamp(0, 9) as usize;
            let chars = a.e.chars().count() + usize::from(h > 0) + usize::from(h > 1);
            vec2(0.3 * size * chars as f32, 0.5 * size)
        } else {
            V::ZERO
        };
        r = r.union(Rect::from_center_size(a.p.to_pos2(), half * 2.))
    }
    r
}
fn caption_box(d: &Doc, c: &Caption) -> Rect {
    c.layout(d.style).0
}
fn move_caption(c: &mut Caption, by: V) {
    c.0 += by
}

enum Item {
    Molecule(Vec<usize>),
    Arrow(usize),
}
/// An object stacked over or under an arrow: a caption or a molecule.
#[derive(Clone, Copy)]
enum Stacked {
    Note(usize),
    Molecule(usize),
}

/// Mean bond length of molecule `ids`.
fn mean_bond(d: &Doc, ids: &[usize]) -> Option<f32> {
    let lengths: Vec<f32> = d
        .bonds
        .iter()
        .filter(|b| ids.contains(&b.0) && ids.contains(&b.1))
        .map(|b| (d.atoms[b.0].p - d.atoms[b.1].p).length())
        .collect();
    (!lengths.is_empty()).then(|| lengths.iter().sum::<f32>() / lengths.len() as f32)
}

impl Doc {
    /// Clean Up Reaction. `scope` limits it to the selected atoms and arrows
    /// (both empty: the whole drawing).
    pub fn cleanup_reaction(&mut self, atoms: &[usize], arrows: &[usize]) -> Result<()> {
        let len = if self.bond_length() > 1. {
            self.bond_length()
        } else {
            L
        };
        let gap = GAP * len;
        let all = atoms.is_empty() && arrows.is_empty();
        let arrow_ids: Vec<usize> = (0..self.arrows.len())
            .filter(|&k| straight(&self.arrows[k]) && (all || arrows.contains(&k)))
            .collect();
        if arrow_ids.is_empty() {
            return Err("Select a reaction with a straight reaction arrow".into());
        }
        let molecules: Vec<Vec<usize>> = self
            .groups()
            .into_iter()
            .filter(|ids| all || ids.iter().any(|i| atoms.contains(i)))
            .collect();
        // Caption roles: conditions belong to the nearest arrow they sit
        // over or under, labels to the molecule they sit under.
        let mut conditions: Vec<Vec<usize>> = vec![vec![]; arrow_ids.len()];
        let mut attached: Vec<Vec<usize>> = vec![vec![]; molecules.len()];
        let mut pluses = vec![];
        let mut boxes: Vec<Rect> = molecules.iter().map(|m| molecule_box(self, m)).collect();
        // Molecules over or under an arrow's shaft are reagents: they are
        // stacked with the condition text, scaled to at most 0.8 (WP-F).
        let mut reagents: Vec<Vec<usize>> = vec![vec![]; arrow_ids.len()];
        let mut is_reagent = vec![false; molecules.len()];
        for (m, b) in boxes.iter().enumerate() {
            let c = b.center();
            let slot = arrow_ids.iter().position(|&k| {
                let a = &self.arrows[k];
                let (lo, hi) = (a.0.x.min(a.1.x), a.0.x.max(a.1.x));
                let y = (a.0.y + a.1.y) * 0.5;
                c.x > lo && c.x < hi && (c.y - y).abs() <= 3. * len
            });
            if let Some(slot) = slot {
                reagents[slot].push(m);
                is_reagent[m] = true
            }
        }
        for m in (0..molecules.len()).filter(|&m| is_reagent[m]) {
            let ids = &molecules[m];
            if let Some(mean) = mean_bond(self, ids) {
                if mean > REAGENT_SCALE * len * 1.001 {
                    let f = REAGENT_SCALE * len / mean;
                    let c = boxes[m].center().to_vec2();
                    for &i in ids {
                        self.atoms[i].p = c + (self.atoms[i].p - c) * f
                    }
                    boxes[m] = molecule_box(self, ids)
                }
            }
        }
        let mut extent = Rect::NOTHING;
        for b in &boxes {
            extent = extent.union(*b)
        }
        for &k in &arrow_ids {
            let a = &self.arrows[k];
            extent = extent.union(Rect::from_two_pos(a.0.to_pos2(), a.1.to_pos2()))
        }
        let extent = extent.expand(len);
        // Free "+" symbols of the scheme are regenerated too (R4-2).
        let old_symbols: Vec<usize> = (0..self.symbols.len())
            .filter(|&j| {
                let s = &self.symbols[j];
                s.atom == crate::symbols::FREE
                    && s.kind == crate::symbols::SymKind::Plus
                    && extent.contains(s.offset.to_pos2())
            })
            .collect();
        for (n, c) in self.notes.iter().enumerate() {
            let r = caption_box(self, c);
            let center = r.center();
            if is_plus(c) {
                if extent.contains(center) {
                    pluses.push(n)
                }
                continue;
            }
            // Linked captions (compound numbers, analysis) stay with their
            // molecule.
            if let Some(l) = &c.2.link {
                if let Some(m) = molecules.iter().position(|ids| ids.contains(&l.anchor)) {
                    attached[m].push(n)
                }
                continue;
            }
            let near_arrow = arrow_ids
                .iter()
                .enumerate()
                .filter_map(|(slot, &k)| {
                    let a = &self.arrows[k];
                    let (lo, hi) = (a.0.x.min(a.1.x), a.0.x.max(a.1.x));
                    let y = (a.0.y + a.1.y) * 0.5;
                    let dy = (center.y - y).abs();
                    // Mostly over or under the shaft, within two bond lengths.
                    let overlap = r.right().min(hi) - r.left().max(lo);
                    (overlap >= 0.5 * r.width().min(hi - lo) && dy <= 2. * len)
                        .then_some((slot, dy))
                })
                .min_by(|x, y| x.1.total_cmp(&y.1));
            if let Some((slot, _)) = near_arrow {
                conditions[slot].push(n);
                continue;
            }
            if let Some(m) = (0..molecules.len()).find(|&m| {
                let b = boxes[m];
                center.x >= b.left()
                    && center.x <= b.right()
                    && center.y > b.bottom()
                    && center.y - b.bottom() <= 2. * len
            }) {
                attached[m].push(n)
            }
        }
        // Reading order: rows top to bottom, then left to right.
        let mut items: Vec<(Rect, Item)> = vec![];
        for (m, ids) in molecules.iter().enumerate() {
            if !is_reagent[m] {
                items.push((boxes[m], Item::Molecule(ids.clone())))
            }
        }
        for &k in &arrow_ids {
            let a = &self.arrows[k];
            items.push((
                Rect::from_two_pos(a.0.to_pos2(), a.1.to_pos2()),
                Item::Arrow(k),
            ))
        }
        items.sort_by(|a, b| a.0.center().y.total_cmp(&b.0.center().y));
        let mut rows: Vec<Vec<(Rect, Item)>> = vec![];
        let mut row_y = f32::NAN;
        for it in items {
            let y = it.0.center().y;
            if rows.is_empty() || (y - row_y).abs() > 2. * len {
                rows.push(vec![]);
                row_y = y
            }
            rows.last_mut().unwrap().push(it)
        }
        let mut sequence = vec![];
        for mut row in rows {
            row.sort_by(|a, b| a.0.center().x.total_cmp(&b.0.center().x));
            sequence.extend(row)
        }
        let start = sequence[0].0.left();
        let first_arrow = &self.arrows[arrow_ids[0]];
        let mut baseline = (first_arrow.0.y + first_arrow.1.y) * 0.5;
        let mut cursor = start;
        let mut row_high = baseline;
        let mut previous_molecule = false;
        let mut new_plus: Vec<V> = vec![];
        let plus_w = 2. * crate::symbols::free_radius(self);
        let slot_of = |k: usize| arrow_ids.iter().position(|&x| x == k).unwrap();
        for (r, item) in sequence {
            match item {
                Item::Molecule(ids) => {
                    if previous_molecule {
                        new_plus.push(vec2(cursor + plus_w * 0.5, baseline));
                        cursor += plus_w + gap
                    }
                    if cursor > start && cursor + r.width() > start + WRAP * len {
                        // Continue the scheme on a new row.
                        baseline = row_high + gap * 2. + r.height() * 0.5;
                        cursor = start;
                        row_high = baseline
                    }
                    let by = vec2(cursor - r.left(), baseline - r.center().y);
                    let m = molecules.iter().position(|x| *x == ids).unwrap();
                    for &i in &ids {
                        self.atoms[i].p += by
                    }
                    for &n in &attached[m] {
                        move_caption(&mut self.notes[n], by)
                    }
                    row_high = row_high.max(r.bottom() + by.y);
                    for &n in &attached[m] {
                        row_high = row_high.max(caption_box(self, &self.notes[n]).bottom())
                    }
                    cursor += r.width() + gap;
                    previous_molecule = true
                }
                Item::Arrow(k) => {
                    let slot = slot_of(k);
                    // Conditions and reagent molecules, above or below.
                    let mut above: Vec<(Stacked, Rect)> = vec![];
                    let mut below: Vec<(Stacked, Rect)> = vec![];
                    let stacked = conditions[slot]
                        .iter()
                        .map(|&n| (Stacked::Note(n), caption_box(self, &self.notes[n])))
                        .chain(
                            reagents[slot]
                                .iter()
                                .map(|&m| (Stacked::Molecule(m), boxes[m])),
                        );
                    for (s, b) in stacked {
                        if b.center().y < r.center().y {
                            above.push((s, b))
                        } else {
                            below.push((s, b))
                        }
                    }
                    let widest = above
                        .iter()
                        .chain(&below)
                        .map(|x| x.1.width())
                        .fold(0., f32::max);
                    let length = (ARROW * len).max(widest + 2. * MARGIN * len);
                    let a = &mut self.arrows[k];
                    let forward = a.1.x >= a.0.x;
                    let (tail, head) = (vec2(cursor, baseline), vec2(cursor + length, baseline));
                    if forward {
                        a.0 = tail;
                        a.1 = head
                    } else {
                        a.0 = head;
                        a.1 = tail
                    }
                    let mid = cursor + length * 0.5;
                    // One object per line, centred, nearest the arrow first;
                    // equal leading between lines.
                    above.sort_by(|x, y| y.1.center().y.total_cmp(&x.1.center().y));
                    below.sort_by(|x, y| x.1.center().y.total_cmp(&y.1.center().y));
                    let pad = 0.25 * len;
                    let lead = |s: Stacked| match s {
                        Stacked::Note(_) => 0.1 * len,
                        Stacked::Molecule(_) => 0.25 * len,
                    };
                    let shift = |doc: &mut Doc, s: Stacked, by: V| match s {
                        Stacked::Note(n) => move_caption(&mut doc.notes[n], by),
                        Stacked::Molecule(m) => {
                            for &i in &molecules[m] {
                                doc.atoms[i].p += by
                            }
                            for &n in &attached[m] {
                                move_caption(&mut doc.notes[n], by)
                            }
                        }
                    };
                    let mut edge = baseline - pad;
                    for (s, b) in above {
                        let by = vec2(mid - b.center().x, edge - b.bottom());
                        shift(self, s, by);
                        edge -= b.height() + lead(s)
                    }
                    let mut edge = baseline + pad;
                    for (s, b) in below {
                        let by = vec2(mid - b.center().x, edge - b.top());
                        shift(self, s, by);
                        edge += b.height() + lead(s);
                        row_high = row_high.max(edge)
                    }
                    cursor += length + gap;
                    previous_molecule = false
                }
            }
        }
        // Replace the old "+" signs (captions or symbols) with the
        // regenerated Plus symbols.
        pluses.sort_unstable();
        for n in pluses.into_iter().rev() {
            crate::groups::remove_object(self, crate::groups::Kind::Note, n);
        }
        for j in old_symbols.into_iter().rev() {
            self.symbols.remove(j);
        }
        self.symbols
            .extend(new_plus.into_iter().map(crate::symbols::free_plus));
        Ok(())
    }
}

impl Editor {
    pub fn cleanup_reaction(&mut self) {
        let mut d = self.doc.clone();
        match d.cleanup_reaction(&self.selection.atoms, &self.selection.arrows) {
            Ok(()) => {
                self.selection = Default::default();
                self.change(d)
            }
            Err(e) => self.status = e,
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn example() -> Doc {
        let text = std::fs::read_to_string(concat!(
            env!("CARGO_MANIFEST_DIR"),
            "/examples/reaction.cdxml"
        ))
        .unwrap();
        Doc::parse(&text, "cdxml").unwrap()
    }
    /// Boxes of the scheme in reading order.
    fn scheme(d: &Doc) -> Vec<(char, Rect)> {
        let mut out: Vec<(char, Rect)> = d
            .groups()
            .iter()
            .map(|g| ('M', molecule_box(d, g)))
            .collect();
        for a in &d.arrows {
            out.push(('A', Rect::from_two_pos(a.0.to_pos2(), a.1.to_pos2())))
        }
        for s in d.symbols.iter().filter(|s| s.atom == crate::symbols::FREE) {
            out.push(('+', crate::symbols::free_box(d, s)))
        }
        out.sort_by(|a, b| a.1.left().total_cmp(&b.1.left()));
        out
    }

    #[test]
    fn bundled_example_is_laid_out_evenly() {
        let mut d = example();
        assert_eq!(d.arrows.len(), 1);
        // Add a long condition caption over the arrow.
        let a = d.arrows[0].clone();
        let mid = (a.0 + a.1) * 0.5;
        d.notes.push(Caption::plain(
            mid + vec2(-20., -30.),
            "H2SO4 (cat.), reflux, 12 h".into(),
        ));
        d.cleanup_reaction(&[], &[]).unwrap();
        let s = scheme(&d);
        let kinds: String = s.iter().map(|x| x.0).collect();
        assert_eq!(kinds, "M+MAM+M");
        let len = L;
        for w in s.windows(2) {
            let g = w[1].1.left() - w[0].1.right();
            assert!((g - GAP * len).abs() < 0.5, "gap {g} in {kinds}");
        }
        // Everything sits on the arrow's baseline.
        let y = d.arrows[0].0.y;
        for (_, r) in &s {
            assert!((r.center().y - y).abs() < 0.5)
        }
        // The arrow is longer than its condition caption, which is centred.
        let cond = d.notes.iter().find(|c| c.1.starts_with("H2SO4")).unwrap();
        let cb = caption_box(&d, cond);
        let arrow = (d.arrows[0].1 - d.arrows[0].0).length();
        assert!(arrow > cb.width());
        assert!((cb.center().x - (d.arrows[0].0.x + d.arrows[0].1.x) * 0.5).abs() < 0.5);
        assert!(cb.bottom() < y);
        // Running it again changes nothing.
        let once = d.clone();
        d.cleanup_reaction(&[], &[]).unwrap();
        for (a, b) in once.atoms.iter().zip(&d.atoms) {
            assert!((a.p - b.p).length() < 0.01)
        }
        assert_eq!(once.notes.len(), d.notes.len());
        assert_eq!(once.symbols, d.symbols);
        // The bundled "+" captions became Plus symbols.
        assert!(!d.notes.iter().any(is_plus));
    }

    #[test]
    fn plus_signs_are_inserted_and_long_schemes_wrap() {
        let mut d = Doc::default();
        // Five methanes and an arrow, drawn untidily, no "+" captions.
        let xs = [0., 150., 300., 700., 900.];
        for (k, x) in xs.iter().enumerate() {
            let a = d.add(vec2(*x, (k as f32 * 13.) % 20.), "C");
            let b = d.add(vec2(*x + 48., (k as f32 * 13.) % 20.), "O");
            d.link(a, b, 1);
        }
        d.arrows.push(crate::arrows::Shaft::new(
            vec2(450., 5.),
            vec2(600., 5.),
            Default::default(),
        ));
        d.cleanup_reaction(&[], &[]).unwrap();
        assert_eq!(d.symbols.len(), 3);
        // A very long scheme wraps onto a second row.
        let mut long = Doc::default();
        for k in 0..30 {
            let a = long.add(vec2(k as f32 * 200., 0.), "C");
            let b = long.add(vec2(k as f32 * 200. + 48., 0.), "C");
            long.link(a, b, 1);
        }
        long.arrows.push(crate::arrows::Shaft::new(
            vec2(2950., 0.),
            vec2(3050., 0.),
            Default::default(),
        ));
        long.cleanup_reaction(&[], &[]).unwrap();
        let ys: std::collections::BTreeSet<i32> =
            long.atoms.iter().map(|a| a.p.y.round() as i32).collect();
        assert!(ys.len() >= 2, "{ys:?}");
        let width = long.atoms.iter().map(|a| a.p.x).fold(f32::MIN, f32::max)
            - long.atoms.iter().map(|a| a.p.x).fold(f32::MAX, f32::min);
        assert!(width <= WRAP * L + 1.);
    }

    #[test]
    fn condition_captions_stack_one_per_line() {
        let mut d = example();
        let a = d.arrows[0].clone();
        let mid = (a.0 + a.1) * 0.5;
        // Three conditions above the arrow, drawn untidily.
        for (text, dx, dy) in [
            ("Pd(PPh3)4 (5 mol%)", -30., -22.),
            ("K2CO3", 10., -50.),
            ("toluene, 80 °C", -5., -75.),
        ] {
            d.notes
                .push(Caption::plain(mid + vec2(dx, dy), text.into()));
        }
        d.cleanup_reaction(&[], &[]).unwrap();
        let a = d.arrows[0].clone();
        let (y, x) = (a.0.y, (a.0.x + a.1.x) * 0.5);
        let mut lines: Vec<Rect> = d
            .notes
            .iter()
            .filter(|c| !is_plus(c))
            .map(|c| caption_box(&d, c))
            .collect();
        assert_eq!(lines.len(), 3);
        lines.sort_by(|p, q| q.center().y.total_cmp(&p.center().y));
        for r in &lines {
            assert!(r.bottom() < y, "above the arrow");
            assert!((r.center().x - x).abs() < 0.5, "centred");
        }
        // Stacked vertically, without overlap, with equal leading.
        let pitch: Vec<f32> = lines
            .windows(2)
            .map(|w| w[0].center().y - w[1].center().y)
            .collect();
        assert!(lines.windows(2).all(|w| w[1].bottom() <= w[0].top() + 0.01));
        assert!((pitch[0] - pitch[1]).abs() < 0.01, "{pitch:?}");
        // Nearest line first: the original top-to-bottom order is kept.
        let nearest = d.notes.iter().find(|c| c.1.starts_with("Pd")).unwrap();
        assert_eq!(caption_box(&d, nearest), lines[0]);
        // The arrow fits the widest line plus a margin at each end.
        let widest = lines.iter().map(|r| r.width()).fold(0., f32::max);
        let length = (a.1 - a.0).length();
        assert!(
            length + 0.01 >= widest + 2. * MARGIN * L,
            "{length} vs {widest}"
        );
    }

    #[test]
    fn reagent_molecules_are_scaled_and_centred_over_the_arrow() {
        let mut d = example();
        let a = d.arrows[0].clone();
        let mid = (a.0 + a.1) * 0.5;
        // A full-size benzene drawn over the arrow, a caption under it.
        let mut ring = Doc::default();
        ring.ring(V::ZERO, 6, true);
        let (lo, hi) = ring.bounds();
        let shift = mid + vec2(5., -70.) - (lo + hi) * 0.5;
        let base = d.atoms.len();
        for at in &ring.atoms {
            let mut at = at.clone();
            at.p += shift;
            d.atoms.push(at)
        }
        for b in &ring.bonds {
            d.link(b.0 + base, b.1 + base, b.2);
        }
        d.notes
            .push(Caption::plain(mid + vec2(0., 25.), "hv, 3 h".into()));
        let molecules_before = d.groups().len();
        d.cleanup_reaction(&[], &[]).unwrap();
        assert_eq!(d.groups().len(), molecules_before);
        // The reaction row is unchanged: the reagent is not a reactant.
        let row: String = scheme(&d)
            .iter()
            .filter(|x| x.0 != 'M' || (x.1.center().y - d.arrows[0].0.y).abs() < 1.)
            .map(|x| x.0)
            .collect();
        assert_eq!(row, "M+MAM+M");
        let ids: Vec<usize> = (base..d.atoms.len()).collect();
        let mean = mean_bond(&d, &ids).unwrap();
        assert!(mean <= REAGENT_SCALE * L + 0.01, "{mean}");
        let b = molecule_box(&d, &ids);
        let a = d.arrows[0].clone();
        assert!((b.center().x - (a.0.x + a.1.x) * 0.5).abs() < 0.5);
        assert!(b.bottom() < a.0.y);
        assert!((a.1 - a.0).length() + 0.01 >= b.width() + 2. * MARGIN * L);
        // Clean-up is stable.
        let once = d.clone();
        d.cleanup_reaction(&[], &[]).unwrap();
        for (p, q) in once.atoms.iter().zip(&d.atoms) {
            assert!((p.p - q.p).length() < 0.01)
        }
    }

    #[test]
    fn needs_an_arrow() {
        let mut d = Doc::from_smiles("CC").unwrap();
        assert!(d.cleanup_reaction(&[], &[]).is_err());
        assert!(!has_reaction(&d));
    }
}
