//! Ctrl+Arrow reaction builder (WP8): with a molecule selected, adds a
//! reaction arrow in the pressed direction and a copy of the selection
//! beyond it. The copy becomes the selection, so Enter can place the
//! hotspot on the product.
use crate::{
    arrows::{Kind, Shaft},
    editor::Editor,
    model::Doc,
};
use eframe::egui::{vec2, Context, Event, Key, Vec2 as V};

/// Append `src` to `d` moved by `shift`; returns the new atom indices.
pub fn append(d: &mut Doc, src: &Doc, shift: V) -> Vec<usize> {
    let offset = d.atoms.len();
    for a in &src.atoms {
        let mut a = a.clone();
        a.p += shift;
        d.atoms.push(a)
    }
    for (n, b) in src.bonds.iter().enumerate() {
        d.link(b.0 + offset, b.1 + offset, b.2);
        if let Some(e) = d.find(b.0 + offset, b.1 + offset) {
            if src.meta(n) != Default::default() {
                *d.meta_mut(e) = src.meta(n)
            }
        }
    }
    for note in &src.notes {
        let mut note = note.clone();
        note.0 += shift;
        d.notes.push(note)
    }
    for f in &src.figures {
        let mut f = f.clone();
        f.center += shift;
        d.figures.push(f)
    }
    let first = d.arrows.len();
    for s in &src.arrows {
        let mut s = s.clone();
        s.0 += shift;
        s.1 += shift;
        d.arrows.push(s)
    }
    crate::symbols::pasted(d, src, offset, first);
    (offset..d.atoms.len()).collect()
}
/// Build one reaction step in direction `dir` (a unit axis vector).
pub fn build(e: &mut Editor, dir: V) -> bool {
    if e.selection.atoms.is_empty() {
        e.status = "Select a structure first".into();
        return false;
    }
    let mut d = e.doc.clone();
    let sub = e.selection.crop(&d);
    let (lo, hi) = sub.bounds();
    let size = hi - lo;
    let center = (lo + hi) * 0.5;
    let bond = d.bond_length().max(1.);
    let gap = bond * 0.75;
    let len = bond * 2.5;
    let extent = dir.x.abs() * size.x + dir.y.abs() * size.y;
    let tail = center + dir * (extent * 0.5 + gap);
    let head = tail + dir * len;
    d.arrows.push(Shaft::new(tail, head, Kind::Forward));
    let product = append(&mut d, &sub, dir * (extent + 2. * gap + len));
    e.cmds.action = Some("Reaction Step".into());
    e.change(d);
    e.selection = Default::default();
    e.selection.atoms = product;
    true
}
/// Ctrl+Arrow key handling; true when a step was built.
pub fn keys(e: &mut Editor, c: &Context) -> bool {
    let dir = c.input(|i| {
        i.events.iter().find_map(|ev| match ev {
            Event::Key {
                key,
                pressed: true,
                modifiers,
                ..
            } if (modifiers.command || modifiers.ctrl) && !modifiers.alt && !modifiers.shift => {
                match key {
                    Key::ArrowRight => Some(vec2(1., 0.)),
                    Key::ArrowLeft => Some(vec2(-1., 0.)),
                    Key::ArrowUp => Some(vec2(0., -1.)),
                    Key::ArrowDown => Some(vec2(0., 1.)),
                    _ => None,
                }
            }
            _ => None,
        })
    });
    match dir {
        Some(v) => build(e, v),
        None => false,
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::selection::Selection;

    #[test]
    fn ctrl_right_on_benzene() {
        let mut e = Editor::default();
        e.doc.ring(V::ZERO, 6, true);
        e.selection = Selection::all(&e.doc);
        assert!(build(&mut e, vec2(1., 0.)));
        let d = &e.doc;
        assert_eq!(d.atoms.len(), 12);
        assert_eq!(d.bonds.len(), 12);
        assert_eq!(d.groups().len(), 2);
        assert_eq!(d.arrows.len(), 1);
        let a = &d.arrows[0];
        assert_eq!(a.2, Kind::Forward);
        let max_x =
            |ids: std::ops::Range<usize>| ids.map(|i| d.atoms[i].p.x).fold(f32::MIN, f32::max);
        let min_x =
            |ids: std::ops::Range<usize>| ids.map(|i| d.atoms[i].p.x).fold(f32::MAX, f32::min);
        // reactant | arrow (left to right) | product
        assert!(max_x(0..6) < a.0.x && a.0.x < a.1.x && a.1.x < min_x(6..12));
        assert!((a.0.y - d.atoms[0..6].iter().map(|x| x.p.y).sum::<f32>() / 6.).abs() < 1e-3);
        assert_eq!(e.selection.atoms, (6..12).collect::<Vec<_>>());
        // Aromatic bonds survive the copy.
        assert_eq!(d.bonds.iter().filter(|b| b.2 == 2).count(), 6);
        // The reaction is recognised.
        assert!(d.reaction().is_ok());
    }
    #[test]
    fn other_directions_and_empty_selection() {
        let mut e = Editor::default();
        e.doc.ring(V::ZERO, 6, false);
        assert!(!build(&mut e, vec2(1., 0.)));
        e.selection = Selection::all(&e.doc);
        assert!(build(&mut e, vec2(0., 1.)));
        let a = &e.doc.arrows[0];
        assert!(a.1.y > a.0.y && (a.1.x - a.0.x).abs() < 1e-3);
        let min_y = e.doc.atoms[6..]
            .iter()
            .map(|x| x.p.y)
            .fold(f32::MAX, f32::min);
        assert!(min_y > a.1.y);
        assert!(build(&mut e, vec2(-1., 0.)));
        let b = &e.doc.arrows[1];
        assert!(b.1.x < b.0.x);
        assert_eq!(e.doc.atoms.len(), 18);
    }
}
