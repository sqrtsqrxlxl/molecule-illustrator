use crate::selection::Selection;
use crate::{model::*, render::*};
use eframe::egui::*;
use emath::Vec2 as V;
use std::path::PathBuf;
#[derive(Clone, Copy, PartialEq)]
pub enum Tool {
    Template,
    Select,
    Number,
    Lasso,
    Figure(crate::figures::FigureKind),
    Erase,
    Draw(u8),
    Ring(usize, bool),
    Atom(usize),
    Labeled(usize, u16),
    Charge(i32),
    Text,
    Arrow,
    Pan,
    Chain,
}
use Tool::*;
impl Tool {
    pub fn name(self) -> &'static str {
        match self {
            Template => "Template",
            Select => "Select",
            Number => "Atom numbering",
            Lasso => "Lasso",
            Figure(k) => k.name(),
            Erase => "Erase",
            Draw(k) => [
                "",
                "Single",
                "Double",
                "Triple",
                "Wedge",
                "Hash wedge",
                "Dashed",
                "Wavy",
                "Bold",
                "Hash",
            ][k as usize],
            Ring(_, true) => "Benzene",
            Ring(n, _) => [
                "", "", "", "Triangle", "Square", "Pentagon", "Hexagon", "Heptagon", "Octagon",
            ][n],
            Atom(i) | Labeled(i, _) => ELEMENTS[i].0,
            Charge(1) => "Charge +",
            Charge(_) => "Charge −",
            Text => "Text",
            Arrow => "Arrow",
            Pan => "Pan",
            Chain => "Chain",
        }
    }
}
#[derive(Clone, Copy)]
pub(crate) enum Hit {
    Node(usize),
    Edge(usize),
    Note(usize),
    Arr(usize),
    Graphic(usize),
    Empty,
}
pub(crate) fn hit(d: &Doc, p: V) -> Hit {
    if let Some(i) = d.near(p, 12.) {
        Hit::Node(i)
    } else if let Some(i) = d.edge(p) {
        Hit::Edge(i)
    } else if let Some(i) = d
        .notes
        .iter()
        .rposition(|note| note.layout(d.style).0.expand(4.).contains(p.to_pos2()))
    {
        Hit::Note(i)
    } else if let Some(i) = d.arrows.iter().position(|arrow| arrow.touches(p)) {
        Hit::Arr(i)
    } else if let Some(i) = d.figures.iter().rposition(|f| f.touches(p)) {
        Hit::Graphic(i)
    } else {
        Hit::Empty
    }
}
pub struct Editor {
    pub periodic: crate::periodic::Picker,
    pub library: crate::templates::Library,
    pub doc: Doc,
    pub saved: Doc,
    pub command: Option<&'static str>,
    pub source: Option<PathBuf>,
    pub path: Option<PathBuf>,
    pub undo: Vec<Doc>,
    pub redo: Vec<Doc>,
    pub tool: Tool,
    pub arrow_kind: crate::arrows::Kind,
    pub selection: Selection,
    pub pen: crate::figures::Pen,
    pub sides: usize,
    pub edit_points: bool,
    pub lasso: Vec<V>,
    pub zoom: f32,
    pub pan: V,
    pub fit: bool,
    pub analysis_open: bool,
    pub numbering: bool,
    pub numbers: crate::numbering::Numbering,
    pub reaction_step: usize,
    pub map_number: u16,
    pub grid: bool,
    pub colors: bool,
    pub snap: bool,
    pub status: String,
    pub caption: Option<crate::captions::Draft>,
    pub smiles_input: Option<String>,
    pub clip: Doc,
    pub start: Option<V>,
    pub hotspot: Option<V>,
    pub pending: Option<&'static str>,
    pub error: Option<String>,
}
impl Default for Editor {
    fn default() -> Self {
        Self {
            periodic: Default::default(),
            library: Default::default(),
            doc: Doc::default(),
            saved: Doc::default(),
            source: None,
            command: None,
            path: None,
            undo: vec![],
            redo: vec![],
            tool: Draw(1),
            arrow_kind: Default::default(),
            selection: Default::default(),
            pen: Default::default(),
            sides: 6,
            edit_points: false,
            lasso: vec![],
            zoom: 1.,
            pan: V::ZERO,
            fit: false,
            analysis_open: false,
            numbering: false,
            numbers: Default::default(),
            reaction_step: 0,
            map_number: 1,
            grid: true,
            colors: true,
            snap: true,
            status: "Ready".into(),
            caption: None,
            smiles_input: None,
            clip: Doc::default(),
            start: None,
            hotspot: None,
            pending: None,
            error: None,
        }
    }
}
impl Editor {
    pub fn change(&mut self, d: Doc) {
        if self.doc != d {
            self.undo.push(std::mem::replace(&mut self.doc, d));
            if self.undo.len() > 100 {
                self.undo.remove(0);
            }
            self.redo.clear()
        }
    }
    pub fn history(&mut self, back: bool) {
        let (src, dst) = if back {
            (&mut self.undo, &mut self.redo)
        } else {
            (&mut self.redo, &mut self.undo)
        };
        if let Some(d) = src.pop() {
            dst.push(std::mem::replace(&mut self.doc, d));
            self.selection = Default::default();
            self.start = None
        }
    }
    pub fn delete(&mut self) {
        let mut d = self.doc.clone();
        std::mem::take(&mut self.selection).delete(&mut d);
        self.change(d)
    }
    pub fn copy(&mut self) {
        self.clip = if self.selection.len() == 0 {
            self.doc.clone()
        } else {
            self.selection.crop(&self.doc)
        }
    }
    pub fn paste(&mut self) {
        let mut d = self.doc.clone();
        let offset = d.atoms.len();
        let delta = vec2(32., 32.);
        for a in &mut self.clip.atoms {
            a.p += delta;
            d.atoms.push(a.clone())
        }
        for &Bond(a, b, k) in &self.clip.bonds {
            d.link(a + offset, b + offset, k)
        }
        for note in &mut self.clip.notes {
            note.0 += delta;
            d.notes.push(note.clone())
        }
        for f in &mut self.clip.figures {
            f.center += delta;
            d.figures.push(f.clone())
        }
        for arrow in &mut self.clip.arrows {
            arrow.0 += delta;
            arrow.1 += delta;
            d.arrows.push(arrow.clone())
        }
        self.selection = Default::default();
        self.selection.atoms = (offset..d.atoms.len()).collect();
        self.selection.notes = (self.doc.notes.len()..d.notes.len()).collect();
        self.selection.figures = (self.doc.figures.len()..d.figures.len()).collect();
        self.selection.arrows = (self.doc.arrows.len()..d.arrows.len()).collect();
        self.tool = Select;
        self.change(d)
    }
    pub fn gesture(&self, tool: Tool, p: V, q: V, free: bool) -> (Doc, Selection) {
        let mut d = self.doc.clone();
        let mut ids = Selection::default();
        let h = hit(&d, p);
        let delta = q - p;
        let click = delta.length() < 5.;
        let a = if let Hit::Node(i) = h {
            d.atoms[i].p
        } else {
            p
        };
        match tool {
            Figure(k) => {
                let end = if click {
                    p + vec2(
                        96.,
                        match k {
                            crate::figures::FigureKind::Line => 0.,
                            crate::figures::FigureKind::Polygon => 96.,
                            _ => 64.,
                        },
                    )
                } else {
                    q
                };
                let mut figure = crate::figures::Figure::new(k, p, end, self.pen);
                if k == crate::figures::FigureKind::Polygon {
                    figure.vertices = crate::figures::regular(self.sides)
                }
                d.figures.push(figure);
            }
            Select | Lasso => return self.select_drag(p, q, false),
            Erase => match h {
                Hit::Graphic(i) => {
                    d.figures.remove(i);
                }
                Hit::Node(i) => d.remove(vec![i]),
                Hit::Edge(i) => {
                    d.bonds.remove(i);
                }
                Hit::Note(i) => {
                    d.notes.remove(i);
                }
                Hit::Arr(i) => {
                    d.arrows.remove(i);
                }
                _ => {}
            },
            Draw(k) => {
                if let Hit::Edge(i) = h {
                    if click {
                        let b = &mut d.bonds[i];
                        if b.2 == k && k >= 4 {
                            std::mem::swap(&mut b.0, &mut b.1)
                        } else {
                            b.2 = if k == 1 && b.2 <= 3 { b.2 % 3 + 1 } else { k }
                        }
                        return (d, ids);
                    }
                }
                let end = if click {
                    d.extend(a)
                } else if let Some(j) = d.near(q, 12.) {
                    d.atoms[j].p
                } else if free {
                    q
                } else {
                    let step = std::f32::consts::PI / 6.;
                    a + V::angled(((q - a).angle() / step).round() * step) * L
                };
                if (a - end).length() > 11. {
                    let i = d.vertex(a);
                    let j = d.vertex(end);
                    d.link(i, j, k)
                }
            }
            Chain => {
                let n = if click {
                    4
                } else {
                    (delta.length() / 41.57).round().clamp(1., 100.) as usize
                };
                let angle = if click { 0. } else { delta.angle() };
                let mut prev = d.vertex(a);
                for j in 1..=n {
                    let b = d.vertex(
                        a + emath::Rot2::from_angle(angle)
                            * vec2(j as f32 * 41.57, (j % 2) as f32 * (-24.)),
                    );
                    d.link(prev, b, 1);
                    prev = b
                }
            }
            Template => ids.atoms = d.stamp(&self.library.active, p, q),
            Ring(n, arom) => d.ring(p, n, arom),
            Atom(i) | Labeled(i, _) => {
                let j = d.vertex(a);
                d.atoms[j].relabel(ELEMENTS[i].0);
                if let Labeled(_, n) = tool {
                    d.atoms[j].isotope = n
                }
            }
            Charge(x) => {
                if let Hit::Node(i) = h {
                    d.atoms[i].q = (d.atoms[i].q + x).clamp(-8, 8)
                }
            }
            Text | Number => {}
            Arrow => d.arrows.push(crate::arrows::Shaft::new(
                p,
                if click {
                    p + vec2(120., 0.)
                } else if free {
                    q
                } else {
                    let step = std::f32::consts::PI / 12.;
                    p + V::angled((delta.angle() / step).round() * step) * delta.length()
                },
                self.arrow_kind,
            )),
            Pan => {}
        }
        (d, ids)
    }
    pub fn hotkey(&mut self, key: Key, shift: bool) -> bool {
        let Some(p) = self.hotspot else { return false };
        let mut d = self.doc.clone();
        match hit(&d, p) {
            Hit::Node(i) => {
                let a = &mut d.atoms[i];
                match key {
                    Key::Plus => a.q = (a.q + 1).min(8),
                    Key::Minus => a.q = (a.q - 1).max(-8),
                    Key::G => {
                        self.tool = Select;
                        self.selection = Default::default();
                        self.selection.atoms = vec![i];
                        return true;
                    }
                    Key::Backspace | Key::Delete if self.selection.len() == 0 => {
                        a.relabel("C");
                        a.isotope = 0;
                        a.fixed_h = None;
                        a.radical = Radical::None;
                        a.q = 0
                    }
                    _ => {
                        let s = match (key, shift) {
                            (Key::C, true) | (Key::L, false) => "Cl",
                            (Key::L, true) => "Li",
                            (Key::S, true) => "Si",
                            (Key::B, true) => "B",
                            (Key::B, false) => "Br",
                            (Key::H, false) => "H",
                            (Key::P, false) => "P",
                            (Key::I, false) => "I",
                            (Key::K, false) => "K",
                            (Key::C, false) => "C",
                            (Key::N | Key::W, false) => "N",
                            (Key::O | Key::Q, false) => "O",
                            (Key::F, false) => "F",
                            (Key::S, false) => "S",
                            (Key::Period, _) => "*",
                            _ => return false,
                        };
                        a.relabel(s)
                    }
                }
            }
            Hit::Edge(i) => {
                let b = &mut d.bonds[i];
                match key {
                    Key::Num1 => b.2 = 1,
                    Key::Num2 => b.2 = 2,
                    Key::Num3 => b.2 = 3,
                    Key::W => b.2 = 4,
                    Key::H => b.2 = if shift { 9 } else { 5 },
                    Key::B => b.2 = 8,
                    Key::D => b.2 = 6,
                    Key::Y => b.2 = 7,
                    Key::G => {
                        self.tool = Select;
                        self.selection = Default::default();
                        self.selection.atoms = vec![b.0, b.1];
                        return true;
                    }
                    Key::A => d.ring(p, 6, true),
                    Key::Num4 => d.ring(p, 4, false),
                    Key::Num5 => d.ring(p, 5, false),
                    Key::Num6 => d.ring(p, 6, false),
                    Key::Num7 => d.ring(p, 7, false),
                    Key::Num8 => d.ring(p, 8, false),
                    _ => return false,
                }
            }
            _ => return false,
        }
        self.change(d);
        true
    }
    pub fn canvas(&mut self, ui: &mut Ui) {
        let (r, response) = ui.allocate_exact_size(ui.available_size(), Sense::click_and_drag());
        let painter = ui.painter_at(r);
        let c = r.center();
        if self.fit {
            let (lo, hi) = self.doc.drawing_bounds();
            self.pan = -(hi + lo) * 0.5;
            self.zoom = ((r.width() - 96.) / (hi.x - lo.x + 80.))
                .min((r.height() - 96.) / (hi.y - lo.y + 80.))
                .clamp(0.1, 1.5);
            self.fit = false
        }
        let pos = ui.input(|i| i.pointer.interact_pos()).unwrap_or(c);
        let (pressed, released, free, space, mid, move_by, scroll) = ui.input(|i| {
            (
                i.pointer.primary_pressed(),
                i.pointer.primary_released(),
                i.modifiers.alt || !self.snap,
                i.key_down(Key::Space) && !ui.ctx().wants_keyboard_input(),
                i.pointer.middle_down(),
                i.pointer.delta(),
                i.smooth_scroll_delta.y,
            )
        });
        if response.hovered() && scroll != 0. {
            let z = self.zoom;
            self.zoom = (z * (scroll * 0.003).exp()).clamp(0.1, 5.);
            self.pan += (pos - c) * (1. / self.zoom - 1. / z)
        }
        if response.hovered()
            && (mid || ((space || self.tool == Pan) && ui.input(|i| i.pointer.primary_down())))
        {
            self.pan += move_by / self.zoom;
            self.start = None
        }
        let z = self.zoom;
        let o = c + self.pan * z;
        let q = (pos - o) / z;
        self.hotspot = response.hovered().then_some(q);
        painter.rect_filled(r, 0., Color32::WHITE);
        if self.grid {
            let mut gap = 24. * z;
            while gap < 15. {
                gap *= 2.
            }
            let mut x = r.left() + (o.x - r.left()).rem_euclid(gap);
            while x < r.right() {
                let mut y = r.top() + (o.y - r.top()).rem_euclid(gap);
                while y < r.bottom() {
                    painter.circle_filled(pos2(x, y), 0.85, Color32::from_rgb(217, 225, 236));
                    y += gap
                }
                x += gap
            }
        }
        if response.hovered() {
            ui.ctx().set_cursor_icon(if space || self.tool == Pan {
                CursorIcon::Grab
            } else if matches!(self.tool, Select | Lasso) {
                CursorIcon::Default
            } else {
                CursorIcon::Crosshair
            });
            if pressed && !space && self.tool != Pan {
                self.lasso.clear();
                self.start = Some(q)
            }
            if response.secondary_clicked() {
                let (d, _) = self.gesture(Erase, q, q, false);
                self.selection = Default::default();
                self.change(d)
            }
            if matches!(self.tool, Select | Lasso) && response.double_clicked() {
                if let Hit::Note(i) = hit(&self.doc, q) {
                    self.begin_caption(q, Some(i));
                    self.start = None
                } else if let Some(i) = self.doc.near(q, 12.) {
                    self.selection = Default::default();
                    self.selection.atoms = self.doc.component(i);
                    self.start = None
                }
            }
        }
        let mut preview = None;
        if let Some(p) = self.start {
            let shift = ui.input(|i| i.modifiers.shift);
            let (d, ids) = if self.tool == Lasso && matches!(hit(&self.doc, p), Hit::Empty) {
                if self.lasso.is_empty() {
                    self.lasso.push(p)
                }
                if self.lasso.len() < 2048 && (q - *self.lasso.last().unwrap()).length() * z >= 2. {
                    self.lasso.push(q)
                }
                if !released && self.lasso.len() >= 2 {
                    let points: Vec<_> = self.lasso.iter().map(|&v| o + v * z).collect();
                    painter.add(Shape::line(points, Stroke::new(1.7, BLUE)));
                    painter.extend(Shape::dashed_line(
                        &[o + p * z, pos],
                        Stroke::new(1., BLUE),
                        4.,
                        3.,
                    ));
                }
                let ids = if released {
                    self.selection.lassoed(&self.doc, &self.lasso, shift)
                } else {
                    self.selection.clone()
                };
                (self.doc.clone(), ids)
            } else if matches!(self.tool, Select | Lasso) {
                self.select_drag(p, q, shift)
            } else if let Figure(k) = self.tool {
                let mut v = q - p;
                if shift {
                    if k == crate::figures::FigureKind::Line {
                        let step = std::f32::consts::FRAC_PI_4;
                        v = V::angled((v.angle() / step).round() * step) * v.length()
                    } else {
                        v = vec2(v.x.signum(), v.y.signum()) * v.abs().max_elem()
                    }
                }
                self.gesture(self.tool, p, p + v, free)
            } else {
                self.gesture(self.tool, p, q, free)
            };
            if released {
                if r.contains(pos) {
                    if self.tool == Number {
                        self.click_number(p, shift)
                    } else if self.tool == Text {
                        let index = self.doc.notes.iter().rposition(|note| {
                            note.layout(self.doc.style)
                                .0
                                .expand(4.)
                                .contains(p.to_pos2())
                        });
                        self.begin_caption(p, index);
                    } else {
                        self.selection = ids;
                        self.change(d)
                    }
                }
                self.start = None
            } else {
                if self.tool == Select && matches!(hit(&self.doc, p), Hit::Empty) && d == self.doc {
                    painter.rect_filled(
                        Rect::from_two_pos(o + p * z, pos),
                        0.,
                        BLUE.gamma_multiply(0.12),
                    );
                }
                preview = Some(d)
            }
        } else if response.hovered() && matches!(self.tool, Ring(..) | Chain | Template) {
            preview = Some(self.gesture(self.tool, q, q, false).0)
        }
        let d = preview.as_ref().unwrap_or(&self.doc);
        let marks = d.marks(self.colors);
        for m in &marks {
            if matches!(m, Mark::Path(..)) {
                m.paint(&painter, o, z, d.style.color(), d.style.stroke, false)
            }
        }
        for &i in &self.selection.figures {
            if let Some(f) = d.figures.get(i) {
                if self.edit_points && self.selection.len() == 1 && !f.vertices.is_empty() {
                    for v in f.world_vertices() {
                        painter.circle_filled(o + v * z, 4., BLUE);
                    }
                } else {
                    crate::figures::preview_handles(f, &painter, o, z)
                }
            }
        }
        for &i in &self.selection.notes {
            if let Some(note) = d.notes.get(i) {
                let bounds = note.layout(d.style).0;
                painter.rect_filled(
                    Rect::from_min_max(o + bounds.min.to_vec2() * z, o + bounds.max.to_vec2() * z)
                        .expand(3.),
                    3.,
                    BLUE.gamma_multiply(0.16),
                );
            }
        }
        for &i in &self.selection.arrows {
            if let Some(arrow) = d.arrows.get(i) {
                let (a, b) = (arrow.0, arrow.1);
                if arrow.2.curved() {
                    painter.circle_stroke(o + arrow.middle() * z, 5., Stroke::new(2., BLUE));
                }
                for p in [a, b] {
                    painter.circle_filled(o + p * z, 5., BLUE);
                }
                painter.add(Shape::line(
                    arrow.path().into_iter().map(|p| o + p * z).collect(),
                    Stroke::new(10. * z, BLUE.gamma_multiply(0.16)),
                ));
            }
        }
        for &i in &self.selection.atoms {
            if let Some(a) = d.atoms.get(i) {
                painter.circle_filled(o + a.p * z, 12. * z, Color32::from_rgb(191, 220, 255));
            }
        }
        if response.hovered() {
            if let Some(i) = d.near(q, 12.) {
                painter.circle_stroke(o + d.atoms[i].p * z, 12. * z, Stroke::new(1.4, BLUE));
            }
        }
        if self.numbering {
            for (i, a) in d.atoms.iter().enumerate() {
                painter.text(
                    o + (a.p + vec2(-10., -15.)) * z,
                    Align2::CENTER_CENTER,
                    (i + 1).to_string(),
                    FontId::proportional((10. * z).max(8.)),
                    BLUE,
                );
            }
        }
        for m in marks {
            if !matches!(m, Mark::Path(..)) {
                m.paint(&painter, o, z, d.style.color(), d.style.stroke, false)
            }
        }
        if self.doc.atoms.is_empty()
            && self.doc.notes.is_empty()
            && self.doc.figures.is_empty()
            && self.doc.arrows.is_empty()
            && preview.is_none()
        {
            painter.text(
                c - vec2(0., 18.),
                Align2::CENTER_CENTER,
                "Draw your first structure",
                FontId::proportional(23.),
                INK,
            );
            painter.text(
                c + vec2(0., 14.),
                Align2::CENTER_CENTER,
                "Click or drag to draw a bond, or choose a ring on the left.",
                FontId::proportional(15.),
                Color32::GRAY,
            );
        }
    }
}
