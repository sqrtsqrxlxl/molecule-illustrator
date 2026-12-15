use crate::{model::*, render::*};
use eframe::egui::*;
use emath::Vec2 as V;
use std::path::PathBuf;
#[derive(Clone, Copy, PartialEq)]
pub enum Tool {
    Template,
    Select,
    Erase,
    Draw(u8),
    Ring(usize, bool),
    Atom(usize),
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
            Atom(i) => ELEMENTS[i].0,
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
enum Hit {
    Node(usize),
    Edge(usize),
    Note(usize),
    Arr(usize),
    Empty,
}
fn hit(d: &Doc, p: V) -> Hit {
    if let Some(i) = d.near(p, 12.) {
        Hit::Node(i)
    } else if let Some(i) = d.edge(p) {
        Hit::Edge(i)
    } else if let Some(i) = d.notes.iter().position(|(a, s)| {
        (p.y - a.y).abs() < 12. && p.x >= a.x - 4. && p.x <= a.x + 11. * s.chars().count() as f32
    }) {
        Hit::Note(i)
    } else if let Some(i) = d.arrows.iter().position(|&(a, b)| segment(p, a, b) < 9.) {
        Hit::Arr(i)
    } else {
        Hit::Empty
    }
}
pub struct Editor {
    pub library: crate::templates::Library,
    pub doc: Doc,
    pub saved: Doc,
    pub command: Option<&'static str>,
    pub source: Option<PathBuf>,
    pub path: Option<PathBuf>,
    pub undo: Vec<Doc>,
    pub redo: Vec<Doc>,
    pub tool: Tool,
    pub selected: Vec<usize>,
    pub zoom: f32,
    pub pan: V,
    pub fit: bool,
    pub analysis_open: bool,
    pub numbering: bool,
    pub extent: f64,
    pub grid: bool,
    pub colors: bool,
    pub snap: bool,
    pub status: String,
    pub label: String,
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
            library: Default::default(),
            doc: Doc::default(),
            saved: Doc::default(),
            source: None,
            command: None,
            path: None,
            undo: vec![],
            redo: vec![],
            tool: Draw(1),
            selected: vec![],
            zoom: 1.,
            pan: V::ZERO,
            fit: false,
            analysis_open: false,
            numbering: false,
            extent: 1.,
            grid: true,
            colors: true,
            snap: true,
            status: "Ready".into(),
            label: "R".into(),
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
            self.selected.clear();
            self.start = None
        }
    }
    pub fn delete(&mut self) {
        let mut d = self.doc.clone();
        d.remove(std::mem::take(&mut self.selected));
        self.change(d)
    }
    pub fn copy(&mut self) {
        if self.selected.is_empty() {
            self.clip = self.doc.clone()
        } else {
            let mut d = self.doc.clone();
            d.notes.clear();
            d.arrows.clear();
            d.remove(
                (0..d.atoms.len())
                    .filter(|i| !self.selected.contains(i))
                    .collect(),
            );
            self.clip = d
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
        for (p, t) in &mut self.clip.notes {
            *p += delta;
            d.notes.push((*p, t.clone()))
        }
        for (p, q) in &mut self.clip.arrows {
            *p += delta;
            *q += delta;
            d.arrows.push((*p, *q))
        }
        self.selected = (offset..d.atoms.len()).collect();
        self.tool = Select;
        self.change(d)
    }
    pub fn transform(&mut self, angle: f32, flip: bool) {
        let mut d = self.doc.clone();
        let ids = if self.selected.is_empty() {
            (0..d.atoms.len()).collect()
        } else {
            self.selected.clone()
        };
        if ids.is_empty() {
            return;
        }
        let center = ids
            .iter()
            .map(|&i| d.atoms[i].p)
            .fold(V::ZERO, |a, b| a + b)
            / ids.len() as f32;
        for i in ids {
            let mut v = d.atoms[i].p - center;
            if flip {
                v.x *= -1.
            }
            d.atoms[i].p = center + emath::Rot2::from_angle(angle) * v
        }
        self.change(d)
    }
    pub fn gesture(&self, tool: Tool, p: V, q: V, free: bool) -> (Doc, Vec<usize>) {
        let mut d = self.doc.clone();
        let mut ids = vec![];
        let h = hit(&d, p);
        let delta = q - p;
        let click = delta.length() < 5.;
        let a = if let Hit::Node(i) = h {
            d.atoms[i].p
        } else {
            p
        };
        match tool {
            Select => {
                match h {
                    Hit::Node(i) => {
                        ids = if self.selected.contains(&i) {
                            self.selected.clone()
                        } else {
                            vec![i]
                        }
                    }
                    Hit::Edge(i) => ids = vec![d.bonds[i].0, d.bonds[i].1],
                    Hit::Note(i) => d.notes[i].0 += delta,
                    Hit::Arr(i) => {
                        d.arrows[i].0 += delta;
                        d.arrows[i].1 += delta
                    }
                    Hit::Empty => {
                        let r = Rect::from_two_pos(p.to_pos2(), q.to_pos2());
                        ids = d
                            .atoms
                            .iter()
                            .enumerate()
                            .filter_map(|(i, a)| r.contains(a.p.to_pos2()).then_some(i))
                            .collect();
                        return (d, ids);
                    }
                }
                if !click {
                    for &i in &ids {
                        d.atoms[i].p += delta
                    }
                }
            }
            Erase => match h {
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
            Template => ids = d.stamp(&self.library.active, p, q),
            Ring(n, arom) => d.ring(p, n, arom),
            Atom(i) => {
                let j = d.vertex(a);
                d.atoms[j].e = ELEMENTS[i].0.into()
            }
            Charge(x) => {
                if let Hit::Node(i) = h {
                    d.atoms[i].q = (d.atoms[i].q + x).clamp(-8, 8)
                }
            }
            Text => {
                if !self.label.trim().is_empty() {
                    if let Hit::Note(i) = h {
                        d.notes[i].1 = self.label.clone()
                    } else {
                        d.notes.push((p, self.label.clone()))
                    }
                }
            }
            Arrow => d.arrows.push((
                p,
                if click {
                    p + vec2(120., 0.)
                } else if free {
                    q
                } else {
                    let step = std::f32::consts::PI / 12.;
                    p + V::angled((delta.angle() / step).round() * step) * delta.length()
                },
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
                        self.selected = vec![i];
                        return true;
                    }
                    Key::Backspace | Key::Delete if self.selected.is_empty() => {
                        a.e = "C".into();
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
                        a.e = s.into()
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
                        self.selected = vec![b.0, b.1];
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
            let (lo, hi) = self.doc.bounds();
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
            } else if self.tool == Select {
                CursorIcon::Default
            } else {
                CursorIcon::Crosshair
            });
            if pressed && !space && self.tool != Pan {
                self.start = Some(q)
            }
            if response.secondary_clicked() {
                let (d, _) = self.gesture(Erase, q, q, false);
                self.selected.clear();
                self.change(d)
            }
            if self.tool == Select && response.double_clicked() {
                if let Some(i) = self.doc.near(q, 12.) {
                    self.selected = self.doc.component(i);
                    self.start = None
                }
            }
        }
        let mut preview = None;
        if let Some(p) = self.start {
            let (d, ids) = self.gesture(self.tool, p, q, free);
            if released {
                if r.contains(pos) {
                    self.selected = ids;
                    self.change(d)
                }
                self.start = None
            } else {
                if self.tool == Select && matches!(hit(&self.doc, p), Hit::Empty) {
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
        for &i in &self.selected {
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
        for m in d.marks(self.colors) {
            m.paint(&painter, o, z, d.style.color(), d.style.stroke, false)
        }
        if self.doc.atoms.is_empty()
            && self.doc.notes.is_empty()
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
