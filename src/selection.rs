use crate::{
    editor::{Editor, Hit, Tool},
    model::Doc,
};
use emath::{Rect, Vec2 as V};
#[derive(Default, Clone, Debug, PartialEq)]
pub struct Selection {
    pub atoms: Vec<usize>,
    pub notes: Vec<usize>,
    pub figures: Vec<usize>,
    pub arrows: Vec<usize>,
    /// Bonds selected as such; moving one moves both of its atoms, deleting
    /// one keeps the atoms.
    pub bonds: Vec<usize>,
    /// Free-standing symbols (reaction "+" signs, R4-2); symbols on atoms
    /// go with their atoms.
    pub symbols: Vec<usize>,
    /// Gels and TLC plates, selected by Select All (R13-8): they move,
    /// copy and delete with the rest.
    pub gels: Vec<usize>,
    pub plates: Vec<usize>,
}
impl Selection {
    /// Lasso rule: objects entirely enclosed.
    fn inside(d: &Doc, contains: impl Fn(V) -> bool) -> Self {
        let mut ids = Self::default();
        for (i, a) in d.atoms.iter().enumerate() {
            if contains(a.p) {
                ids.atoms.push(i)
            }
        }
        for (i, note) in d.notes.iter().enumerate() {
            if contains(note.0) {
                ids.notes.push(i)
            }
        }
        for (i, a) in d.arrows.iter().enumerate() {
            if contains(a.0) && contains(a.1) {
                ids.arrows.push(i)
            }
        }
        for (i, f) in d.figures.iter().enumerate() {
            if f.paths().iter().flatten().all(|p| contains(*p)) {
                ids.figures.push(i)
            }
        }
        ids.symbols = crate::symbols::free_ids(d)
            .into_iter()
            .filter(|&j| contains(d.symbols[j].offset))
            .collect();
        ids
    }
    /// Marquee rule: atoms whose position is inside, other objects whose
    /// center is inside.
    pub fn marquee(d: &Doc, r: Rect) -> Self {
        let inside = |p: V| r.contains(p.to_pos2());
        let center = |pts: &mut dyn Iterator<Item = V>| {
            let mut b = Rect::NOTHING;
            for p in pts {
                b.extend_with(p.to_pos2())
            }
            b.is_finite().then(|| b.center().to_vec2())
        };
        let mut ids = Self::default();
        for (i, a) in d.atoms.iter().enumerate() {
            if inside(a.p) {
                ids.atoms.push(i)
            }
        }
        for (i, note) in d.notes.iter().enumerate() {
            if inside(note.layout(d.style).0.center().to_vec2()) {
                ids.notes.push(i)
            }
        }
        for (i, a) in d.arrows.iter().enumerate() {
            if center(&mut a.path().into_iter()).is_some_and(inside) {
                ids.arrows.push(i)
            }
        }
        for (i, f) in d.figures.iter().enumerate() {
            if center(&mut f.paths().into_iter().flatten()).is_some_and(inside) {
                ids.figures.push(i)
            }
        }
        ids.symbols = crate::symbols::free_ids(d)
            .into_iter()
            .filter(|&j| inside(d.symbols[j].offset))
            .collect();
        ids
    }
    pub fn lassoed(&self, d: &Doc, path: &[V], shift: bool) -> Self {
        if path.len() < 3 {
            return if shift { self.clone() } else { Self::default() };
        }
        let mut bounds = Rect::NOTHING;
        for p in path {
            bounds.extend_with(p.to_pos2())
        }
        let mut ids = Self::inside(d, |p| {
            if !bounds.contains(p.to_pos2()) {
                return false;
            }
            let mut inside = false;
            let mut a = path[path.len() - 1];
            for &b in path {
                if (a.y > p.y) != (b.y > p.y) && p.x < (b.x - a.x) * (p.y - a.y) / (b.y - a.y) + a.x
                {
                    inside = !inside
                }
                a = b
            }
            inside
        });
        crate::groups::expand(d, &mut ids);
        if shift {
            let mut combined = self.clone();
            combined.toggle(&ids);
            combined
        } else {
            ids
        }
    }
    pub fn all(d: &Doc) -> Self {
        Self {
            atoms: (0..d.atoms.len()).collect(),
            notes: (0..d.notes.len()).collect(),
            figures: (0..d.figures.len()).collect(),
            arrows: (0..d.arrows.len()).collect(),
            bonds: vec![],
            symbols: crate::symbols::free_ids(d),
            gels: vec![],
            plates: vec![],
        }
    }
    /// Every object, gels and TLC plates included: what Select All selects.
    /// [`Selection::all`] leaves them out because the whole-drawing moves
    /// and scalings that use it (insert, presets, scaling) handle gels and
    /// plates on their own.
    pub fn everything(d: &Doc) -> Self {
        Self {
            gels: (0..d.gels.len()).collect(),
            plates: (0..d.plates.len()).collect(),
            ..Self::all(d)
        }
    }
    pub fn len(&self) -> usize {
        self.atoms.len()
            + self.figures.len()
            + self.notes.len()
            + self.arrows.len()
            + self.bonds.len()
            + self.symbols.len()
            + self.gels.len()
            + self.plates.len()
    }
    /// Selected atoms plus the atoms of selected bonds, sorted.
    pub fn atom_set(&self, d: &Doc) -> Vec<usize> {
        let mut out: Vec<usize> = self
            .atoms
            .iter()
            .copied()
            .filter(|&i| i < d.atoms.len())
            .collect();
        for &b in &self.bonds {
            if let Some(bond) = d.bonds.get(b) {
                out.extend([bond.0, bond.1])
            }
        }
        out.sort_unstable();
        out.dedup();
        out
    }
    /// The same objects with bonds folded into their atoms.
    pub fn normalized(&self, d: &Doc) -> Self {
        Self {
            atoms: self.atom_set(d),
            bonds: vec![],
            ..self.clone()
        }
    }
    /// True when every object of `other` is already selected (a bond counts
    /// as selected when both of its atoms are).
    pub fn covers(&self, other: &Self, d: &Doc) -> bool {
        let mine = self.atom_set(d);
        other.atoms.iter().all(|i| mine.contains(i))
            && other.bonds.iter().all(|&b| {
                self.bonds.contains(&b)
                    || d.bonds
                        .get(b)
                        .is_some_and(|x| mine.contains(&x.0) && mine.contains(&x.1))
            })
            && other.figures.iter().all(|i| self.figures.contains(i))
            && other.notes.iter().all(|i| self.notes.contains(i))
            && other.arrows.iter().all(|i| self.arrows.contains(i))
            && other.symbols.iter().all(|i| self.symbols.contains(i))
            && other.gels.iter().all(|i| self.gels.contains(i))
            && other.plates.iter().all(|i| self.plates.contains(i))
    }
    pub fn crop(&self, d: &Doc) -> Doc {
        // Symbols and arrow links are renumbered with the same (sorted) atom
        // list `subset` used, which also holds the atoms of selected bonds.
        let atoms = self.atom_set(d);
        let mut out = d.subset(&atoms);
        out.style = d.style;
        out.figures = self.figures.iter().map(|&i| d.figures[i].clone()).collect();
        out.notes = self.notes.iter().map(|&i| d.notes[i].clone()).collect();
        out.arrows = self.arrows.iter().map(|&i| d.arrows[i].clone()).collect();
        crate::symbols::crop(d, &atoms, &mut out);
        out.symbols.extend(self.free_symbols(d).map(|j| d.symbols[j]));
        crate::groups::crop(d, self, &atoms, &mut out);
        crate::annotate::crop(d, &atoms, &mut out);
        // Linked captions and stereo flags follow the cropped atom numbering.
        let at = |i: usize| atoms.binary_search(&i).ok();
        crate::linked::remap(&mut out.notes, at);
        crate::spectrum::remap(&mut out.figures, at);
        crate::linked::copy_flags(d, &mut out, at);
        out.gels = self.gels.iter().filter_map(|&i| d.gels.get(i).cloned()).collect();
        out.plates = self.plates.iter().filter_map(|&i| d.plates.get(i).cloned()).collect();
        out
    }
    pub fn delete(&self, d: &mut Doc) {
        // Bonds selected on their own go first; their atoms stay.
        let mut bonds = self.bonds.clone();
        bonds.sort_unstable();
        bonds.dedup();
        for &b in bonds.iter().rev() {
            if b < d.bonds.len() {
                d.remove_bond(b)
            }
        }
        let mut free: Vec<usize> = self.free_symbols(d).collect();
        free.sort_unstable();
        free.dedup();
        for j in free.into_iter().rev() {
            d.symbols.remove(j);
        }
        d.remove(self.atoms.clone());
        let mut gels: Vec<usize> = self.gels.iter().copied().filter(|&i| i < d.gels.len()).collect();
        gels.sort_unstable();
        gels.dedup();
        for i in gels.into_iter().rev() {
            d.gels.remove(i);
        }
        let mut plates: Vec<usize> = self.plates.iter().copied().filter(|&i| i < d.plates.len()).collect();
        plates.sort_unstable();
        plates.dedup();
        for i in plates.into_iter().rev() {
            d.plates.remove(i);
        }
        use crate::groups::{forget, Kind};
        for (kind, ids) in [
            (Kind::Figure, &self.figures),
            (Kind::Note, &self.notes),
            (Kind::Arrow, &self.arrows),
        ] {
            let mut ids = ids.clone();
            ids.sort_unstable();
            ids.dedup();
            forget(d, kind, &ids);
            for &i in ids.iter().rev() {
                match kind {
                    Kind::Figure => {
                        d.figures.remove(i);
                    }
                    Kind::Note => {
                        d.notes.remove(i);
                    }
                    _ => {
                        d.arrows.remove(i);
                    }
                }
            }
        }
    }
    /// Selected free-standing symbols that still exist.
    pub fn free_symbols<'a>(&'a self, d: &'a Doc) -> impl Iterator<Item = usize> + 'a {
        self.symbols
            .iter()
            .copied()
            .filter(|&j| d.symbols.get(j).is_some_and(|s| s.atom == crate::symbols::FREE))
    }
    pub fn map(&self, d: &mut Doc, f: impl Fn(V) -> V) {
        for &i in &self.figures {
            d.figures[i].map(&f)
        }
        // Gels and TLC plates do not turn or flip: they move with their
        // centre (R13-8).
        for &i in &self.gels {
            if let Some(g) = d.gels.get_mut(i) {
                let c = g.rect().center().to_vec2();
                let v = f(c) - c;
                if v.is_finite() {
                    g.translate(v)
                }
            }
        }
        for &i in &self.plates {
            if let Some(p) = d.plates.get_mut(i) {
                let c = p.rect().center().to_vec2();
                let v = f(c) - c;
                if v.is_finite() {
                    p.translate(v)
                }
            }
        }
        let free: Vec<usize> = self.free_symbols(d).collect();
        for j in free {
            d.symbols[j].offset = f(d.symbols[j].offset)
        }
        let atoms = self.atom_set(d);
        // Attached symbols turn with their atoms (rotate, flip) but keep
        // their distance.
        for s in &mut d.symbols {
            if atoms.binary_search(&s.atom).is_ok() {
                let p = d.atoms[s.atom].p;
                let v = f(p + s.offset) - f(p);
                if v.length() > 1e-6 && v.is_finite() {
                    s.offset = v.normalized() * s.offset.length()
                }
            }
        }
        // Arrow ends linked to these atoms follow them (WP-E).
        crate::gestures::carry_links(d, &self.arrows, &atoms, &f);
        for i in atoms {
            let a = &mut d.atoms[i];
            let new = f(a.p);
            if let Some(v) = a.number.offset {
                a.number.offset = Some(f(a.p + v) - new)
            }
            a.p = new
        }
        for &i in &self.notes {
            // Captions turn with a rotation and stay readable after a
            // flip (R7-1).
            let n = &mut d.notes[i];
            n.2.angle = crate::cdxml_attrs::mapped_angle(n.2.angle, n.0, &f);
            n.0 = f(n.0)
        }
        for &i in &self.arrows {
            let arrow = &mut d.arrows[i];
            arrow.0 = f(arrow.0);
            arrow.1 = f(arrow.1);
            crate::arrows::refresh_offsets(d, i)
        }
        crate::arrows::reroute(d)
    }
    pub(crate) fn toggle(&mut self, other: &Self) {
        for (ids, add) in [
            (&mut self.atoms, &other.atoms),
            (&mut self.figures, &other.figures),
            (&mut self.arrows, &other.arrows),
            (&mut self.notes, &other.notes),
            (&mut self.bonds, &other.bonds),
            (&mut self.symbols, &other.symbols),
            (&mut self.gels, &other.gels),
            (&mut self.plates, &other.plates),
        ] {
            for i in add {
                if ids.contains(i) {
                    ids.retain(|j| j != i)
                } else {
                    ids.push(*i)
                }
            }
            ids.sort_unstable()
        }
    }
}
impl Editor {
    pub fn select_all(&mut self) {
        self.tool = Tool::Select;
        self.selection = Selection::everything(&self.doc)
    }
    pub fn nudge(&mut self, delta: V) {
        let mut d = self.doc.clone();
        self.selection.map(&mut d, |p| p + delta);
        self.change(d)
    }
    /// Rotates (and optionally mirrors) about the bounds center. The menu
    /// commands go through `crate::transform`; kept for the older tests.
    #[cfg(test)]
    pub fn transform(&mut self, angle: f32, flip: bool) {
        let mut d = self.doc.clone();
        let ids = if self.selection.len() == 0 {
            Selection::all(&d)
        } else {
            self.selection.clone()
        };
        let (lo, hi) = ids.crop(&d).bounds();
        let center = (lo + hi) * 0.5;
        ids.map(&mut d, |p| {
            let mut v = p - center;
            if flip {
                v.x *= -1.
            }
            center + emath::Rot2::from_angle(angle) * v
        });
        if flip {
            for i in ids.arrows {
                d.arrows[i].3 *= -1.
            }
        }
        self.change(d)
    }
    pub fn select_drag(&self, p: V, q: V, shift: bool) -> (Doc, Selection) {
        let mut d = self.doc.clone();
        let mut ids = Selection::default();
        let mut delta = q - p;
        let click = delta.length() < 5.;
        if self.edit_points && self.selection.len() == 1 {
            if let Some(&i) = self.selection.figures.first() {
                let free = matches!(
                    crate::editor::hit_zoom(&self.doc, p, self.zoom),
                    Hit::Empty | Hit::Graphic(_)
                );
                if free && d.figures[i].edit_vertex(p, q, shift, self.zoom) {
                    return (d, self.selection.clone());
                }
            }
        }
        if !shift && !click && self.selection.len() == 1 {
            if let Some(&i) = self.selection.figures.first() {
                let figure = &mut d.figures[i];
                if !self.edit_points || figure.vertices.is_empty() {
                    if let Some(j) = figure
                        .corners()
                        .iter()
                        .position(|&c| (c - p).length() * self.zoom <= 8.)
                    {
                        figure.resize(j, q);
                        return (d, self.selection.clone());
                    }
                }
            }
        }
        // Wrap handle of a lone caption (R8-T): drawn on top, so it wins
        // over a plate, gel or data caption underneath.
        if let Some(r) = crate::capwrap::drag(self, p, q) {
            return r;
        }
        if let Some(r) = crate::tlc::plate_drag(self, p, q) {
            return r;
        }
        if let Some(r) = crate::annotate::drag(self, p, q) {
            return r;
        }
        // Rotate, resize and distort handles of the selection frame.
        if let Some(h) = crate::transform::handle_at(self, p) {
            if h != crate::transform::Handle::Center {
                return crate::transform::drag_handle(self, h, p, q);
            }
        }
        if let Some((i, c)) = d.label_hit(p) {
            ids.atoms.push(i);
            if shift {
                let mut combined = self.selection.clone();
                combined.toggle(&ids);
                return (d, combined);
            }
            if !click {
                let offset = c + delta - d.atoms[i].p;
                if offset.length() <= 10000. {
                    d.atoms[i].number.offset = Some(offset)
                }
            }
            return (d, ids);
        }
        let target = crate::editor::hit_zoom(&d, p, self.zoom);
        // A free "+" (R4-2) lies where nothing else is.
        let free = matches!(target, crate::editor::Hit::Empty)
            .then(|| crate::symbols::pick_free(&d, p, self.zoom))
            .flatten();
        match target {
            Hit::Empty if free.is_some() => ids.symbols.extend(free),
            Hit::Node(i) => ids.atoms.push(i),
            Hit::Graphic(i) => ids.figures.push(i),
            Hit::Edge(i) => ids.bonds.push(i),
            Hit::Note(i) => ids.notes.push(i),
            Hit::Arr(i) => {
                ids.arrows.push(i);
                if !click
                    && self.selection.len() <= 1
                    && !shift
                    && crate::arrows::handle_drag(self, &mut d, i, p, q)
                {
                    return (d, ids);
                }
            }
            Hit::Empty => {
                let r = Rect::from_two_pos(p.to_pos2(), q.to_pos2());
                ids = Selection::marquee(&d, r);
            }
        }
        crate::groups::expand(&d, &mut ids);
        let empty = matches!(target, Hit::Empty) && free.is_none();
        if shift && (click || empty) {
            let mut combined = self.selection.clone();
            combined.toggle(&ids);
            return (d, combined);
        }
        if empty || click {
            return (d, ids);
        }
        // Dragging an object: the whole selection moves when the object is
        // part of it. Shift+drag on an unselected atom moves only that atom;
        // otherwise Shift constrains the move to horizontal or vertical.
        let covered = self.selection.covers(&ids, &d);
        if covered {
            ids = self.selection.clone()
        }
        if shift && (covered || !matches!(target, Hit::Node(_))) {
            delta = crate::transform::constrain(delta)
        }
        // Ctrl+drag, or Alt+drag of the selection, duplicates (WP4, WP-E).
        if crate::gestures::clone_drag(self, covered) {
            return crate::transform::duplicate(&d, &ids, delta);
        }
        ids.map(&mut d, |a| a + delta);
        crate::transform::merge_dropped(&mut d, &mut ids, self.zoom);
        (d, ids)
    }
}
