//! Right-click context menus. A right-click selects the object under the
//! pointer (unless it is already selected) and opens a menu for it. It never
//! deletes anything; Delete is an explicit menu item.
use crate::{
    editor::{hit_zoom, Editor, Hit},
    model::{Doc, Radical},
    selection::Selection,
};
use eframe::egui::*;
use emath::Vec2 as V;

#[derive(Clone, Copy, Debug, PartialEq)]
pub enum Target {
    Canvas,
    Atom(usize),
    Bond(usize),
    Arrow(usize),
    Caption(usize),
    Figure(usize),
    /// A TLC spot or plate.
    Plate,
    /// A chemical symbol (charge, radical, lone pair…) attached to an atom.
    Symbol(usize),
    /// An object inside a selection of two or more objects.
    Selection,
    /// A table (R4-6); the menu acts on the cell under the click point.
    Table,
    /// An Attach Data caption (R4-6).
    Data(usize),
}

/// Single-bond styles (C1 bond codes).
pub const SINGLE: [(&str, u8); 10] = [
    ("Plain", 1),
    ("Dashed", 6),
    ("Hashed", 9),
    ("Hashed Wedged", 5),
    ("Bold", 8),
    ("Wedged", 4),
    ("Bold Wedged", 16),
    ("Hollow Wedged", 15),
    ("Dative", 14),
    ("Wavy", 7),
];
/// Double-bond styles (C1 bond codes).
pub const DOUBLE: [(&str, u8); 5] = [
    ("Plain", 2),
    ("Bold", 11),
    ("Either", 18),
    ("Tautomeric", 12),
    ("Aromatic", 13),
];
#[cfg(test)]
pub fn bond_code(group: &str, name: &str) -> Option<u8> {
    let list: &[(&str, u8)] = match group {
        "Single" => &SINGLE,
        "Double" => &DOUBLE,
        "Triple" => &[("Plain", 3)],
        "Quadruple" => &[("Plain", 10)],
        _ => return None,
    };
    list.iter().find(|x| x.0 == name).map(|x| x.1)
}

pub fn target_at(d: &Doc, p: V, zoom: f32) -> Target {
    // Symbols sit on top of their atoms, so they are picked first.
    if let Some(j) = crate::symbols::pick(d, p, zoom) {
        return Target::Symbol(j);
    }
    match hit_zoom(d, p, zoom) {
        Hit::Node(i) => Target::Atom(i),
        Hit::Edge(i) => Target::Bond(i),
        Hit::Note(i) => Target::Caption(i),
        Hit::Arr(i) => Target::Arrow(i),
        Hit::Graphic(i) => Target::Figure(i),
        Hit::Empty => {
            if let Some(t) = crate::annotate::context_target(d, p, zoom) {
                return t;
            }
            let mut t = d.clone();
            if t.erase_plate_item(p) {
                Target::Plate
            } else {
                Target::Canvas
            }
        }
    }
}
fn contains(outer: &Selection, inner: &Selection) -> bool {
    inner.atoms.iter().all(|i| outer.atoms.contains(i))
        && inner.notes.iter().all(|i| outer.notes.contains(i))
        && inner.figures.iter().all(|i| outer.figures.contains(i))
        && inner.arrows.iter().all(|i| outer.arrows.contains(i))
}

impl Editor {
    /// Secondary click on the canvas at world point `p`.
    pub fn context_press(&mut self, p: V) -> Target {
        let t = target_at(&self.doc, p, self.zoom);
        self.start = None;
        let mut s = Selection::default();
        match t {
            Target::Atom(i) => s.atoms = vec![i],
            Target::Bond(i) => {
                let b = &self.doc.bonds[i];
                s.atoms = vec![b.0.min(b.1), b.0.max(b.1)]
            }
            Target::Arrow(i) => s.arrows = vec![i],
            Target::Caption(i) => s.notes = vec![i],
            Target::Figure(i) => s.figures = vec![i],
            Target::Canvas | Target::Plate | Target::Symbol(_) | Target::Selection | Target::Table | Target::Data(_) => {}
        }
        let mut t = t;
        if s.len() > 0 && !contains(&self.selection, &s) {
            self.selection = s
        } else if s.len() > 0 && self.objects().len() >= 2 {
            // Right-click inside a multi-object selection acts on all of it.
            t = Target::Selection
        }
        self.cmds.context = Some((t, p));
        t
    }
    pub fn set_bond_kind(&mut self, i: usize, k: u8) {
        if i >= self.doc.bonds.len() {
            return;
        }
        let mut d = self.doc.clone();
        d.set_kind(i, k);
        self.cmds.action = Some("Bond Style".into());
        self.change(d)
    }
    pub fn set_charge(&mut self, i: usize, delta: Option<i32>) {
        let mut d = self.doc.clone();
        let a = &mut d.atoms[i];
        a.q = delta.map_or(0, |x| (a.q + x).clamp(-8, 8));
        self.cmds.action = Some("Charge".into());
        self.change(d)
    }
    pub fn set_radical(&mut self, i: usize, r: Radical) {
        let mut d = self.doc.clone();
        let a = &mut d.atoms[i];
        if a.radical != r {
            a.fixed_h = None
        }
        a.radical = r;
        self.cmds.action = Some("Radical".into());
        self.change(d)
    }
    /// Shows or hides the atom's index as its atom number.
    pub fn toggle_atom_number(&mut self, i: usize) {
        let mut d = self.doc.clone();
        let n = &mut d.atoms[i].number;
        if n.visible() {
            n.set(String::new())
        } else {
            n.set((i + 1).to_string())
        }
        self.cmds.action = Some("Atom Number".into());
        self.change(d)
    }
    pub fn context_menu_ui(&mut self, ui: &mut Ui) {
        let Some((t, p)) = self.cmds.context else {
            ui.close_menu();
            return;
        };
        let ctx = ui.ctx().clone();
        ui.set_min_width(200.);
        // The menu stays valid only while the object it was opened on exists.
        let stale = match t {
            Target::Atom(i) => i >= self.doc.atoms.len(),
            Target::Bond(i) => i >= self.doc.bonds.len(),
            Target::Arrow(i) => i >= self.doc.arrows.len(),
            Target::Caption(i) => i >= self.doc.notes.len(),
            Target::Figure(i) => i >= self.doc.figures.len(),
            Target::Symbol(j) => j >= self.doc.symbols.len(),
            Target::Plate => !crate::chrom::under(&self.doc, p),
            Target::Table => self.doc.table_at(p, 4. / self.zoom.max(0.05)).is_none(),
            Target::Data(k) => k >= self.doc.data_attachments.len(),
            _ => false,
        };
        if stale {
            ui.close_menu();
            return;
        }
        let items = crate::menus::context_layout(self, t, p);
        self.show_items(ui, &ctx, &items)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::commands::Cmd;
    use eframe::egui::vec2;
    fn drawing() -> Editor {
        let mut e = Editor::default();
        e.doc.add(vec2(0., 0.), "C");
        e.doc.add(vec2(48., 0.), "C");
        e.doc.add(vec2(72., 40.), "O");
        e.doc.link(0, 1, 2);
        e.doc.link(1, 2, 1);
        e.doc.arrows.push(crate::arrows::Shaft::new(
            vec2(200., 0.),
            vec2(320., 0.),
            Default::default(),
        ));
        e.doc.notes.push(crate::captions::Caption::plain(
            vec2(0., 200.),
            "Note".into(),
        ));
        e
    }
    #[test]
    fn right_click_selects_and_never_deletes() {
        let mut e = drawing();
        let before = e.doc.clone();
        for (p, t) in [
            (vec2(0., 0.), Target::Atom(0)),
            (vec2(24., 0.), Target::Bond(0)),
            (vec2(260., 0.), Target::Arrow(0)),
            (vec2(600., 600.), Target::Canvas),
        ] {
            assert_eq!(e.context_press(p), t);
            assert_eq!(e.doc, before, "right-click must not change the drawing");
        }
        assert!(e.undo.is_empty());
        assert_eq!(e.context_press(vec2(24., 0.)), Target::Bond(0));
        assert_eq!(e.selection.atoms, vec![0, 1]);
        // An object inside an existing selection keeps the selection.
        e.select_all();
        e.context_press(vec2(0., 0.));
        assert_eq!(e.selection, Selection::all(&e.doc));
    }
    #[test]
    fn bond_menu_sets_styles() {
        let mut e = drawing();
        let Target::Bond(i) = e.context_press(vec2(24., 0.)) else {
            panic!("expected a bond")
        };
        e.set_bond_kind(i, bond_code("Double", "Tautomeric").unwrap());
        assert_eq!(e.doc.bonds[i].2, 12);
        assert_eq!(e.menu_text(Cmd::Undo), "Undo Bond Style");
        assert_eq!(bond_code("Single", "Hashed Wedged"), Some(5));
        assert_eq!(bond_code("Quadruple", "Plain"), Some(10));
        assert_eq!(bond_code("Double", "Aromatic"), Some(13));
    }
    #[test]
    fn right_click_uses_zoomed_pick_and_keeps_bond_meta() {
        // WP1 screen-pixel picking: 8 world units off a bond is 4 px at zoom 0.5.
        let mut e = drawing();
        e.zoom = 0.5;
        assert_eq!(e.context_press(vec2(24., 8.)), Target::Bond(0));
        e.zoom = 4.;
        assert_eq!(e.context_press(vec2(24., 8.)), Target::Canvas);
        e.doc.set_double_pos(0, crate::model::DoublePos::Left);
        e.set_bond_kind(0, 11);
        assert_eq!(e.doc.bonds[0].2, 11);
        assert_eq!(e.doc.meta(0).pos, crate::model::DoublePos::Left);
    }
    #[test]
    fn atom_menu_actions() {
        let mut e = drawing();
        e.context_press(vec2(72., 40.));
        e.set_charge(2, Some(-1));
        assert_eq!(e.doc.atoms[2].q, -1);
        e.set_charge(2, None);
        assert_eq!(e.doc.atoms[2].q, 0);
        e.set_radical(1, Radical::Doublet);
        assert_eq!(e.doc.atoms[1].radical, Radical::Doublet);
        e.toggle_atom_number(1);
        assert_eq!(e.doc.atoms[1].number.text, "2");
        e.toggle_atom_number(1);
        assert!(e.doc.atoms[1].number.empty());
        // Labels go through WP3's editor API (the interim WP6 element-only
        // dialog was replaced by it at integration, so free text is allowed).
        e.apply_label(&[0], "N");
        assert_eq!(e.doc.atoms[0].e, "N");
        assert_eq!(e.labels.last, "N");
        e.repeat_label(1);
        assert_eq!(e.doc.atoms[1].e, "N");
    }
}
