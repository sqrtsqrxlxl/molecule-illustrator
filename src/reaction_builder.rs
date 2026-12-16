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
/// Synthesis / Retrosynthesis (R4-2): cut bonds `cut` of the product(s)
/// they belong to into fragments (open valences capped with implicit H) and
/// lay out `fragments + … -> product` (synthesis, the product moves right)
/// or `product => fragments` with a retrosynthetic arrow (the product stays).
/// Returns the atoms of the new fragments.
pub fn scheme_from_cut(d: &mut Doc, cut: &[usize], retro: bool) -> crate::files::Result<Vec<usize>> {
    use crate::reaction_layout::{molecule_box, ARROW, GAP};
    if cut.is_empty() || cut.iter().any(|&k| k >= d.bonds.len()) {
        return Err("Drag across the bonds to cut".into());
    }
    let mut product: Vec<usize> = cut
        .iter()
        .flat_map(|&k| d.component(d.bonds[k].0))
        .collect();
    product.sort_unstable();
    product.dedup();
    // The fragments: the product without the cut bonds, H-capped.
    let mut open = d.subset(&product);
    let at = |i: usize| product.binary_search(&i).ok();
    let mut gone: Vec<usize> = cut
        .iter()
        .filter_map(|&k| {
            let b = &d.bonds[k];
            open.find(at(b.0)?, at(b.1)?)
        })
        .collect();
    gone.sort_unstable();
    gone.dedup();
    let mut hydrolytic = vec![];
    for &k in gone.iter().rev() {
        let b = open.bonds[k].clone();
        for i in [b.0, b.1] {
            open.atoms[i].fixed_h = None;
            open.atoms[i].radical = crate::atoms::Radical::None;
        }
        // An acyl bond to a heteroatom is disconnected hydrolytically: the
        // acyl side keeps an OH (ester -> acid + alcohol, amide -> acid +
        // amine), the heteroatom side takes the hydrogen.
        let acyl = |c: usize, x: usize| {
            open.atoms[c].e == "C"
                && matches!(open.atoms[x].e.as_str(), "O" | "N" | "S")
                && open
                    .bonds
                    .iter()
                    .enumerate()
                    .any(|(j, y)| j != k && (y.0 == c || y.1 == c) && y.2 == 2 && open.atoms[y.0 + y.1 - c].e == "O")
        };
        if acyl(b.0, b.1) {
            hydrolytic.push((b.0, b.1))
        } else if acyl(b.1, b.0) {
            hydrolytic.push((b.1, b.0))
        }
        open.remove_bond(k)
    }
    for (c, x) in hydrolytic {
        // Beside the broken bond, so it cannot fall onto the old partner.
        let len = open.bond_length().max(1.);
        let away = open.atoms[c].p - open.atoms[x].p;
        let dir = if away.length() > 1e-3 { away.normalized() } else { vec2(1., 0.) };
        let at = open.atoms[c].p + emath::Rot2::from_angle(0.5) * dir * len;
        let j = open.add(at, "O");
        open.link(c, j, 1);
    }
    let fragments: Vec<Doc> = open.groups().iter().map(|g| open.subset(g)).collect();
    let len = d.bond_length().max(1.);
    let gap = GAP * len;
    let pbox = molecule_box(d, &product);
    let baseline = pbox.center().y;
    let plus_w = 2. * crate::symbols::free_radius(d);
    let mut cursor = pbox.left();
    let mut new_atoms = vec![];
    let mut place_fragments = |d: &mut Doc, cursor: &mut f32| {
        for (n, f) in fragments.iter().enumerate() {
            if n > 0 {
                d.symbols.push(crate::symbols::free_plus(vec2(*cursor + plus_w * 0.5, baseline)));
                *cursor += plus_w + gap
            }
            let all: Vec<usize> = (0..f.atoms.len()).collect();
            let r = molecule_box(f, &all);
            let shift = vec2(*cursor - r.left(), baseline - r.center().y);
            new_atoms.extend(append(d, f, shift));
            *cursor += r.width() + gap
        }
    };
    if retro {
        cursor = pbox.right() + gap;
        d.arrows.push(Shaft::new(vec2(cursor, baseline), vec2(cursor + ARROW * len, baseline), Kind::Retro));
        cursor += ARROW * len + gap;
        place_fragments(d, &mut cursor);
    } else {
        place_fragments(d, &mut cursor);
        d.arrows.push(Shaft::new(vec2(cursor, baseline), vec2(cursor + ARROW * len, baseline), Kind::Forward));
        cursor += ARROW * len + gap;
        let by = vec2(cursor - pbox.left(), 0.);
        for &i in &product {
            d.atoms[i].p += by
        }
    }
    Ok(new_atoms)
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
