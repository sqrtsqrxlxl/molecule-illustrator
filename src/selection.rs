use crate::{
    editor::{hit, Editor, Hit, Tool},
    model::Doc,
};
use emath::{Rect, Rot2, Vec2 as V};
#[derive(Default, Clone, Debug, PartialEq)]
pub struct Selection {
    pub atoms: Vec<usize>,
    pub notes: Vec<usize>,
    pub figures: Vec<usize>,
    pub arrows: Vec<usize>,
}
impl Selection {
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
        let ids = Self::inside(d, |p| {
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
        }
    }
    pub fn len(&self) -> usize {
        self.atoms.len() + self.figures.len() + self.notes.len() + self.arrows.len()
    }
    pub fn crop(&self, d: &Doc) -> Doc {
        let mut out = d.subset(&self.atoms);
        out.style = d.style;
        out.figures = self.figures.iter().map(|&i| d.figures[i].clone()).collect();
        out.notes = self.notes.iter().map(|&i| d.notes[i].clone()).collect();
        out.arrows = self.arrows.iter().map(|&i| d.arrows[i].clone()).collect();
        out
    }
    pub fn delete(&self, d: &mut Doc) {
        d.remove(self.atoms.clone());
        for &i in self.figures.iter().rev() {
            d.figures.remove(i);
        }
        for &i in self.notes.iter().rev() {
            d.notes.remove(i);
        }
        for &i in self.arrows.iter().rev() {
            d.arrows.remove(i);
        }
    }
    pub fn map(&self, d: &mut Doc, f: impl Fn(V) -> V) {
        for &i in &self.figures {
            d.figures[i].map(&f)
        }
        for &i in &self.atoms {
            let a = &mut d.atoms[i];
            let new = f(a.p);
            if let Some(v) = a.number.offset {
                a.number.offset = Some(f(a.p + v) - new)
            }
            a.p = new
        }
        for &i in &self.notes {
            d.notes[i].0 = f(d.notes[i].0)
        }
        for &i in &self.arrows {
            let arrow = &mut d.arrows[i];
            arrow.0 = f(arrow.0);
            arrow.1 = f(arrow.1)
        }
    }
    fn toggle(&mut self, other: &Self) {
        for (ids, add) in [
            (&mut self.atoms, &other.atoms),
            (&mut self.figures, &other.figures),
            (&mut self.arrows, &other.arrows),
            (&mut self.notes, &other.notes),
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
        self.selection = Selection::all(&self.doc)
    }
    pub fn nudge(&mut self, delta: V) {
        let mut d = self.doc.clone();
        self.selection.map(&mut d, |p| p + delta);
        self.change(d)
    }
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
            center + Rot2::from_angle(angle) * v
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
        let delta = q - p;
        let click = delta.length() < 5.;
        if self.edit_points && self.selection.len() == 1 {
            if let Some(&i) = self.selection.figures.first() {
                if d.figures[i].edit_vertex(p, q, shift, self.zoom) {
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
        let target = hit(&d, p);
        match target {
            Hit::Node(i) => ids.atoms.push(i),
            Hit::Graphic(i) => ids.figures.push(i),
            Hit::Edge(i) => {
                let b = &d.bonds[i];
                ids.atoms = vec![b.0, b.1];
                ids.atoms.sort_unstable()
            }
            Hit::Note(i) => ids.notes.push(i),
            Hit::Arr(i) => {
                ids.arrows.push(i);
                if !click && self.selection.len() <= 1 && !shift {
                    let arrow = &d.arrows[i];
                    let (a, b) = (arrow.0, arrow.1);
                    if arrow.2.curved() && (p - arrow.middle()).length() < 9. {
                        d.arrows[i].bend(q);
                        return (d, ids);
                    }
                    if (p - a).length() < 10. && (q - b).length() > 10. {
                        d.arrows[i].0 = q;
                        return (d, ids);
                    }
                    if (p - b).length() < 10. && (q - a).length() > 10. {
                        d.arrows[i].1 = q;
                        return (d, ids);
                    }
                }
            }
            Hit::Empty => {
                let r = Rect::from_two_pos(p.to_pos2(), q.to_pos2());
                ids = Selection::inside(&d, |v| r.contains(v.to_pos2()));
            }
        }
        if shift {
            let mut combined = self.selection.clone();
            combined.toggle(&ids);
            return (d, combined);
        }
        if !matches!(target, Hit::Empty) && !click {
            if ids.atoms.iter().all(|i| self.selection.atoms.contains(i))
                && ids
                    .figures
                    .iter()
                    .all(|i| self.selection.figures.contains(i))
                && ids.notes.iter().all(|i| self.selection.notes.contains(i))
                && ids.arrows.iter().all(|i| self.selection.arrows.contains(i))
            {
                ids = self.selection.clone()
            }
            ids.map(&mut d, |a| a + delta)
        }
        (d, ids)
    }
}
