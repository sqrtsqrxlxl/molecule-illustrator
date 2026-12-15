//! Thin-layer chromatography plates: lanes, spots placed by retention factor,
//! origin line, solvent front and optional Rf labels.
//!
//! Geometry: the plate is an axis-aligned rectangle with its top-left corner at
//! `p`. The origin (base) line sits `base` units above the bottom edge and the
//! solvent front `front` units below the top edge. A spot with retention factor
//! Rf = (distance travelled by the spot) / (distance travelled by the solvent)
//! is drawn at y = origin_y - Rf * (origin_y - front_y).
use crate::{
    editor::{hit_zoom, Editor, Hit},
    figures::Pen,
    model::Doc,
    render::{Mark, BLUE},
    selection::Selection,
};
use eframe::egui::*;
use serde::{Deserialize, Serialize};
use std::cell::Cell;

#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(default)]
pub struct Spot {
    /// Retention factor, 0 (origin) to 1 (solvent front).
    pub rf: f32,
    /// Horizontal radius of the spot in drawing units.
    pub size: f32,
    /// Length of a streak trailing toward the origin, in Rf units (0 = none).
    pub tail: f32,
}
impl Default for Spot {
    fn default() -> Self {
        Self {
            rf: 0.5,
            size: 6.,
            tail: 0.,
        }
    }
}
#[derive(Clone, Debug, Default, PartialEq, Serialize, Deserialize)]
#[serde(default)]
pub struct Lane {
    pub label: String,
    pub spots: Vec<Spot>,
}
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(default)]
pub struct Plate {
    /// Top-left corner.
    pub p: Vec2,
    pub size: Vec2,
    /// Distance of the origin line above the bottom edge.
    pub base: f32,
    /// Distance of the solvent front below the top edge.
    pub front: f32,
    pub lanes: Vec<Lane>,
    pub rf_labels: bool,
    pub origin_marks: bool,
    pub lane_labels: bool,
    /// Eluent description printed above the plate, e.g. "Hexane/EtOAc 3:1".
    pub solvent: String,
    pub spot_color: [u8; 3],
    /// Show the origin (base) line.
    pub origin_line: bool,
    /// Show the solvent-front line.
    pub front_line: bool,
    /// Show the plate border.
    pub border: bool,
}
impl Default for Plate {
    fn default() -> Self {
        Self::new(Vec2::ZERO, 3)
    }
}
pub const LANE_WIDTH: f32 = 40.;
/// Retention factor from measured distances (same units for both).
pub fn rf(spot_distance: f32, front_distance: f32) -> Option<f32> {
    (front_distance > 0. && spot_distance >= 0. && spot_distance <= front_distance)
        .then(|| spot_distance / front_distance)
}
fn pen(rgb: [u8; 3], width: f32) -> Pen {
    Pen {
        width,
        rgb,
        phases: false,
        ..Pen::default()
    }
}
fn ellipse(c: Vec2, rx: f32, ry: f32) -> Vec<Vec2> {
    (0..=40)
        .map(|i| {
            let t = std::f32::consts::TAU * i as f32 / 40.;
            c + vec2(rx * t.cos(), ry * t.sin())
        })
        .collect()
}
impl Plate {
    pub fn new(p: Vec2, lanes: usize) -> Self {
        let n = lanes.clamp(1, 64);
        Self {
            p,
            size: vec2(LANE_WIDTH * n as f32 + 16., 200.),
            base: 24.,
            front: 20.,
            lanes: (0..n)
                .map(|i| Lane {
                    label: ((b'A' + (i % 26) as u8) as char).to_string(),
                    spots: vec![],
                })
                .collect(),
            rf_labels: true,
            origin_marks: true,
            lane_labels: true,
            solvent: String::new(),
            spot_color: [96, 72, 150],
            origin_line: true,
            front_line: true,
            border: true,
        }
    }
    pub fn origin_y(&self) -> f32 {
        self.p.y + self.size.y - self.base
    }
    pub fn front_y(&self) -> f32 {
        self.p.y + self.front
    }
    /// Canvas y coordinate of a spot with the given Rf.
    pub fn y_for(&self, rf: f32) -> f32 {
        let (o, f) = (self.origin_y(), self.front_y());
        o - rf.clamp(0., 1.) * (o - f)
    }
    /// Rf of a canvas y coordinate, clamped to the developed region.
    pub fn rf_at(&self, y: f32) -> f32 {
        let (o, f) = (self.origin_y(), self.front_y());
        ((o - y) / (o - f).max(1e-3)).clamp(0., 1.)
    }
    pub fn lane_x(&self, i: usize) -> f32 {
        self.p.x + self.size.x * (i as f32 + 0.5) / self.lanes.len().max(1) as f32
    }
    pub fn spot_pos(&self, lane: usize, spot: usize) -> Vec2 {
        vec2(self.lane_x(lane), self.y_for(self.lanes[lane].spots[spot].rf))
    }
    pub fn corners(&self) -> [Vec2; 4] {
        let (a, s) = (self.p, self.size);
        [a, a + vec2(s.x, 0.), a + s, a + vec2(0., s.y)]
    }
    pub fn rect(&self) -> Rect {
        Rect::from_min_size(self.p.to_pos2(), self.size)
    }
    pub fn contains(&self, q: Vec2) -> bool {
        self.rect().expand(4.).contains(q.to_pos2())
    }
    pub fn spot_at(&self, q: Vec2) -> Option<(usize, usize)> {
        for (l, lane) in self.lanes.iter().enumerate().rev() {
            for (s, spot) in lane.spots.iter().enumerate().rev() {
                let d = q - self.spot_pos(l, s);
                let (rx, ry) = (spot.size + 3., spot.size * 0.7 + 3.);
                if (d.x / rx).powi(2) + (d.y / ry).powi(2) <= 1. {
                    return Some((l, s));
                }
            }
        }
        None
    }
    pub fn translate(&mut self, delta: Vec2) {
        self.p += delta
    }
    pub fn add_lane(&mut self) {
        if self.lanes.len() >= 64 {
            return;
        }
        let pitch = self.size.x / self.lanes.len().max(1) as f32;
        let i = self.lanes.len();
        self.lanes.push(Lane {
            label: ((b'A' + (i % 26) as u8) as char).to_string(),
            spots: vec![],
        });
        self.size.x = (self.size.x + pitch).min(5000.)
    }
    pub fn remove_lane(&mut self, i: usize) {
        if self.lanes.len() <= 1 || i >= self.lanes.len() {
            return;
        }
        let pitch = self.size.x / self.lanes.len() as f32;
        self.lanes.remove(i);
        self.size.x = (self.size.x - pitch).max(40.)
    }
    /// Lane whose column contains `x` (clamped to the plate).
    pub fn lane_at(&self, x: f32) -> usize {
        let n = self.lanes.len().max(1);
        let t = ((x - self.p.x) / self.size.x.max(1e-3) * n as f32).floor();
        (t.max(0.) as usize).min(n - 1)
    }
    /// Inserts a copy of lane `i` (label and spots) after it.
    pub fn duplicate_lane(&mut self, i: usize) {
        if i >= self.lanes.len() || self.lanes.len() >= 64 {
            return;
        }
        let pitch = self.size.x / self.lanes.len() as f32;
        let copy = self.lanes[i].clone();
        self.lanes.insert(i + 1, copy);
        self.size.x = (self.size.x + pitch).min(5000.)
    }
    pub fn add_spot(&mut self, lane: usize, rf: f32) {
        if let Some(l) = self.lanes.get_mut(lane) {
            if l.spots.len() < 64 {
                l.spots.push(Spot {
                    rf: rf.clamp(0., 1.),
                    ..Spot::default()
                })
            }
        }
    }
    pub fn valid(&self) -> bool {
        let finite = |v: Vec2| v.is_finite() && v.abs().max_elem() < 1e6;
        finite(self.p)
            && finite(self.size)
            && (20. ..=5000.).contains(&self.size.x)
            && (40. ..=5000.).contains(&self.size.y)
            && self.base >= 0.
            && self.front >= 0.
            && self.base + self.front <= self.size.y - 10.
            && (1..=64).contains(&self.lanes.len())
            && self.solvent.chars().count() <= 200
            && self.lanes.iter().all(|l| {
                l.label.chars().count() <= 64
                    && l.spots.len() <= 64
                    && l.spots.iter().all(|s| {
                        (0. ..=1.).contains(&s.rf)
                            && (1. ..=60.).contains(&s.size)
                            && (0. ..=1.).contains(&s.tail)
                    })
            })
    }
    pub fn marks(&self) -> Vec<Mark> {
        let mut out = vec![];
        let gray = [70, 78, 90];
        let mut frame = pen([24, 36, 54], 1.2);
        frame.filled = true;
        frame.fill = [246, 246, 240];
        frame.opacity = 100;
        let [a, b, c, d] = self.corners();
        if !self.border {
            frame.outline = false;
        }
        out.push(Mark::Path(vec![a, b, c, d, a], frame));
        let (x0, x1) = (self.p.x, self.p.x + self.size.x);
        let oy = self.origin_y();
        if self.origin_line {
            out.push(Mark::Path(vec![vec2(x0, oy), vec2(x1, oy)], pen(gray, 0.9)));
        }
        let mut dashed = pen(gray, 0.9);
        dashed.dashed = true;
        let fy = self.front_y();
        if self.front_line {
            out.push(Mark::Path(vec![vec2(x0, fy), vec2(x1, fy)], dashed));
        }
        let ink = Color32::from_rgb(gray[0], gray[1], gray[2]);
        for (l, lane) in self.lanes.iter().enumerate() {
            let x = self.lane_x(l);
            if self.origin_marks {
                out.push(Mark::Path(
                    vec![vec2(x, oy - 3.5), vec2(x, oy + 3.5)],
                    pen(gray, 1.2),
                ));
            }
            for spot in &lane.spots {
                let y = self.y_for(spot.rf);
                let (rx, ry) = (spot.size, spot.size * 0.7);
                if spot.tail > 0. {
                    let end = self.y_for(spot.rf - spot.tail).max(y);
                    let mut streak = pen(self.spot_color, 0.5);
                    streak.filled = true;
                    streak.outline = false;
                    streak.fill = self.spot_color;
                    streak.opacity = 35;
                    out.push(Mark::Path(
                        vec![
                            vec2(x - rx * 0.85, y),
                            vec2(x + rx * 0.85, y),
                            vec2(x + rx * 0.3, end),
                            vec2(x - rx * 0.3, end),
                            vec2(x - rx * 0.85, y),
                        ],
                        streak,
                    ));
                }
                let mut blob = pen(self.spot_color, 0.8);
                blob.filled = true;
                blob.fill = self.spot_color;
                blob.opacity = 70;
                out.push(Mark::Path(ellipse(vec2(x, y), rx, ry), blob));
                if self.rf_labels {
                    out.push(Mark::Text(
                        vec2(x + rx + 11., y),
                        format!("{:.2}", spot.rf),
                        9.,
                        ink,
                    ));
                }
            }
            if self.lane_labels && !lane.label.is_empty() {
                out.push(Mark::Text(
                    vec2(x, self.p.y + self.size.y + 11.),
                    lane.label.clone(),
                    12.,
                    ink,
                ));
            }
        }
        if !self.solvent.is_empty() {
            out.push(Mark::Text(
                vec2(self.p.x + self.size.x * 0.5, self.p.y - 11.),
                self.solvent.clone(),
                12.,
                ink,
            ));
        }
        out
    }
}
impl Doc {
    pub fn plate_at(&self, q: Vec2) -> Option<usize> {
        self.plates.iter().rposition(|p| p.contains(q))
    }
    /// (plate, lane, spot) under the point.
    pub fn plate_spot_at(&self, q: Vec2) -> Option<(usize, usize, usize)> {
        self.plates
            .iter()
            .enumerate()
            .rev()
            .find_map(|(k, p)| p.spot_at(q).map(|(l, s)| (k, l, s)))
    }
    /// Erase the spot under the point, otherwise the plate under it.
    pub fn erase_plate_item(&mut self, q: Vec2) -> bool {
        if let Some((k, l, s)) = self.plate_spot_at(q) {
            self.plates[k].lanes[l].spots.remove(s);
            true
        } else if let Some(k) = self.plate_at(q) {
            self.plates.remove(k);
            true
        } else {
            false
        }
    }
}
/// Smallest plate the TLC tool draws, in drawing units.
pub const MIN_TOOL_HEIGHT: f32 = 80.;
/// TLC tool gesture. A click inside a plate adds a spot to the lane under the
/// pointer at the clicked Rf; a click elsewhere places a 3-lane plate there;
/// a drag fills the dragged rectangle with one lane per [`LANE_WIDTH`].
/// Returns the index of the plate that was created or changed.
pub fn gesture(d: &mut Doc, p: Vec2, q: Vec2) -> Option<usize> {
    let delta = q - p;
    let click = delta.length() < 5.;
    if click {
        if let Some(k) = d.plate_at(p) {
            let plate = &mut d.plates[k];
            let lane = plate.lane_at(p.x);
            let rf = (plate.rf_at(p.y) * 100.).round() / 100.;
            plate.add_spot(lane, rf);
            return Some(k);
        }
        d.plates.push(Plate::new(p, 3));
        return Some(d.plates.len() - 1);
    }
    let lo = p.min(q);
    let size = delta.abs();
    let lanes = ((size.x / LANE_WIDTH).round() as usize).clamp(1, 64);
    let mut plate = Plate::new(lo, lanes);
    plate.size = vec2(size.x.clamp(20., 5000.), size.y.clamp(MIN_TOOL_HEIGHT, 5000.));
    // Keep the origin and front inside short plates.
    let room = plate.size.y - 10.;
    plate.base = plate.base.min(room * 0.3);
    plate.front = plate.front.min(room * 0.3);
    d.plates.push(plate);
    Some(d.plates.len() - 1)
}
/// Editor state for the plate panel. Cells allow updates from the `&self`
/// drag preview path.
#[derive(Default)]
pub struct TlcState {
    pub open: Cell<bool>,
    pub active: Cell<Option<usize>>,
    pub new_rf: f32,
    pub spot_distance: f32,
    pub front_distance: f32,
}
/// Select-tool drag on a plate: moving a spot changes only its Rf; dragging
/// elsewhere on the plate moves the whole plate. Returns None when the press
/// is on another object or on empty canvas.
pub fn plate_drag(ed: &Editor, p: Vec2, q: Vec2) -> Option<(Doc, Selection)> {
    if !matches!(hit_zoom(&ed.doc, p, ed.zoom), Hit::Empty) || ed.doc.label_hit(p).is_some() {
        return None;
    }
    let mut d = ed.doc.clone();
    let delta = q - p;
    if let Some((k, l, s)) = d.plate_spot_at(p) {
        ed.tlc.active.set(Some(k));
        ed.tlc.open.set(true);
        let plate = &mut d.plates[k];
        let y = plate.spot_pos(l, s).y + delta.y;
        let rf = (plate.rf_at(y) * 1000.).round() / 1000.;
        plate.lanes[l].spots[s].rf = rf;
    } else if let Some(k) = d.plate_at(p) {
        ed.tlc.active.set(Some(k));
        ed.tlc.open.set(true);
        if delta.length() >= 5. {
            d.plates[k].translate(delta)
        }
    } else {
        return None;
    }
    Some((d, Selection::default()))
}
/// Outline the plate being edited in the panel.
pub fn highlight(ed: &Editor, d: &Doc, painter: &Painter, o: Pos2, z: f32) {
    if !ed.tlc.open.get() {
        return;
    }
    if let Some(plate) = ed.tlc.active.get().and_then(|k| d.plates.get(k)) {
        let r = plate.rect();
        painter.rect_stroke(
            Rect::from_min_max(o + r.min.to_vec2() * z, o + r.max.to_vec2() * z).expand(4.),
            3.,
            Stroke::new(1.5, BLUE.gamma_multiply(0.6)),
            StrokeKind::Outside,
        );
    }
}
impl Editor {
    pub fn insert_plate(&mut self, lanes: usize) {
        let mut d = self.doc.clone();
        let mut plate = Plate::new(Vec2::ZERO, lanes);
        let empty = d.atoms.is_empty()
            && d.notes.is_empty()
            && d.figures.is_empty()
            && d.arrows.is_empty()
            && d.plates.is_empty();
        plate.p = if empty {
            -plate.size * 0.5
        } else {
            let (lo, hi) = d.drawing_bounds();
            vec2(hi.x + 60., (lo.y + hi.y) * 0.5 - plate.size.y * 0.5)
        };
        d.plates.push(plate);
        self.tlc.active.set(Some(d.plates.len() - 1));
        self.tlc.open.set(true);
        self.selection = Default::default();
        self.tool = crate::editor::Tool::Select;
        self.fit = true;
        self.change(d)
    }
    pub fn tlc_menu(&mut self, ui: &mut Ui) {
        for n in [1, 2, 3, 4, 5, 6] {
            let label = if n == 1 {
                "Insert 1-lane plate".to_string()
            } else {
                format!("Insert {n}-lane plate")
            };
            if ui.button(label).clicked() {
                self.insert_plate(n);
                ui.close_menu()
            }
        }
        ui.separator();
        if ui.button("Plate editor…").clicked() {
            self.tlc.open.set(true);
            ui.close_menu()
        }
    }
    pub fn tlc_ui(&mut self, ctx: &Context) {
        let mut open = self.tlc.open.get();
        if !open {
            return;
        }
        let n = self.doc.plates.len();
        let mut index = self
            .tlc
            .active
            .get()
            .filter(|&k| k < n)
            .or(n.checked_sub(1));
        let mut d = self.doc.clone();
        let mut insert = None;
        let state = &mut self.tlc;
        Window::new("TLC plate")
            .open(&mut open)
            .default_width(340.)
            .resizable(true)
            .show(ctx, |ui| {
                let Some(mut k) = index else {
                    ui.label("No plates in this drawing.");
                    ui.horizontal(|ui| {
                        for n in [2, 3, 4] {
                            if ui.button(format!("Insert {n}-lane plate")).clicked() {
                                insert = Some(n)
                            }
                        }
                    });
                    return;
                };
                if d.plates.len() > 1 {
                    ComboBox::from_label("Plate")
                        .selected_text(format!("Plate {}", k + 1))
                        .show_ui(ui, |ui| {
                            for i in 0..d.plates.len() {
                                ui.selectable_value(&mut k, i, format!("Plate {}", i + 1));
                            }
                        });
                    index = Some(k);
                }
                let mut delete = false;
                let plate = &mut d.plates[k];
                ui.horizontal(|ui| {
                    ui.label("Eluent");
                    ui.add(
                        TextEdit::singleline(&mut plate.solvent)
                            .char_limit(200)
                            .hint_text("e.g. Hexane/EtOAc 3:1"),
                    );
                });
                Grid::new("tlc_geometry").num_columns(4).show(ui, |ui| {
                    ui.label("Width");
                    ui.add(DragValue::new(&mut plate.size.x).range(40. ..=2000.));
                    ui.label("Height");
                    ui.add(DragValue::new(&mut plate.size.y).range(80. ..=2000.));
                    ui.end_row();
                    let room = plate.size.y - 10.;
                    ui.label("Origin from bottom");
                    ui.add(DragValue::new(&mut plate.base).range(0. ..=room - plate.front));
                    ui.label("Front from top");
                    ui.add(DragValue::new(&mut plate.front).range(0. ..=room - plate.base));
                    ui.end_row();
                });
                let room = (plate.size.y - 10.).max(0.);
                plate.base = plate.base.min(room);
                plate.front = plate.front.min(room - plate.base);
                ui.horizontal_wrapped(|ui| {
                    ui.checkbox(&mut plate.rf_labels, "Rf labels");
                    ui.checkbox(&mut plate.origin_marks, "Origin marks");
                    ui.checkbox(&mut plate.lane_labels, "Lane labels");
                    ui.label("Spot color");
                    ui.color_edit_button_srgb(&mut plate.spot_color);
                });
                ui.separator();
                ui.horizontal(|ui| {
                    ui.label("New spot Rf");
                    ui.add(
                        DragValue::new(&mut state.new_rf)
                            .range(0. ..=1.)
                            .speed(0.005)
                            .fixed_decimals(2),
                    );
                });
                let mut remove_lane = None;
                let mut add_spot = None;
                ScrollArea::vertical().max_height(320.).show(ui, |ui| {
                    let lanes = plate.lanes.len();
                    for (l, lane) in plate.lanes.iter_mut().enumerate() {
                        ui.group(|ui| {
                            ui.horizontal(|ui| {
                                ui.strong(format!("Lane {}", l + 1));
                                ui.add(
                                    TextEdit::singleline(&mut lane.label)
                                        .char_limit(64)
                                        .desired_width(90.),
                                );
                                if ui
                                    .add_enabled(lanes > 1, Button::new("Remove lane"))
                                    .clicked()
                                {
                                    remove_lane = Some(l)
                                }
                            });
                            let mut remove_spot = None;
                            for (s, spot) in lane.spots.iter_mut().enumerate() {
                                ui.horizontal(|ui| {
                                    ui.add(
                                        DragValue::new(&mut spot.rf)
                                            .range(0. ..=1.)
                                            .speed(0.005)
                                            .fixed_decimals(2)
                                            .prefix("Rf "),
                                    );
                                    ui.add(
                                        DragValue::new(&mut spot.size)
                                            .range(1. ..=60.)
                                            .speed(0.2)
                                            .prefix("Size "),
                                    );
                                    ui.add(
                                        DragValue::new(&mut spot.tail)
                                            .range(0. ..=1.)
                                            .speed(0.005)
                                            .fixed_decimals(2)
                                            .prefix("Tail "),
                                    );
                                    if ui.small_button("✕").on_hover_text("Remove spot").clicked()
                                    {
                                        remove_spot = Some(s)
                                    }
                                });
                            }
                            if let Some(s) = remove_spot {
                                lane.spots.remove(s);
                            }
                            if lane.spots.len() < 64
                                && ui
                                    .button(format!("Add spot at Rf {:.2}", state.new_rf))
                                    .clicked()
                            {
                                add_spot = Some(l)
                            }
                        });
                    }
                });
                if let Some(l) = add_spot {
                    plate.add_spot(l, state.new_rf)
                }
                if let Some(l) = remove_lane {
                    plate.remove_lane(l)
                }
                ui.horizontal(|ui| {
                    if ui.button("Add lane").clicked() {
                        plate.add_lane()
                    }
                    if ui.button("Delete plate").clicked() {
                        delete = true
                    }
                });
                ui.separator();
                ui.label("Rf from measured distances (same units)");
                ui.horizontal(|ui| {
                    ui.add(
                        DragValue::new(&mut state.spot_distance)
                            .range(0. ..=1000.)
                            .speed(0.05)
                            .prefix("Spot "),
                    );
                    ui.add(
                        DragValue::new(&mut state.front_distance)
                            .range(0. ..=1000.)
                            .speed(0.05)
                            .prefix("Front "),
                    );
                    match rf(state.spot_distance, state.front_distance) {
                        Some(v) => {
                            ui.strong(format!("Rf = {v:.3}"));
                            if ui.small_button("Use").clicked() {
                                state.new_rf = v
                            }
                        }
                        None => {
                            ui.weak("Spot must lie between origin and front");
                        }
                    }
                });
                ui.small("Select tool: drag a spot to change its Rf, drag the plate to move it. Right-click erases a spot or plate.");
                if delete {
                    d.plates.remove(k);
                    index = d.plates.len().checked_sub(1);
                }
            });
        if let Some(n) = insert {
            self.insert_plate(n);
            return;
        }
        self.tlc.open.set(open);
        self.tlc.active.set(index);
        if d != self.doc && d.plates.iter().all(Plate::valid) {
            self.change(d)
        }
    }
}

#[cfg(test)]
mod tool_tests {
    use super::*;
    use crate::editor::Tool;
    #[test]
    fn g_then_drag_of_three_lane_widths_makes_three_lanes() {
        let mut e = Editor::default();
        assert!(e.hotkey_char('g'));
        assert!(e.tool == Tool::Tlc);
        let (p, q) = (vec2(10., 20.), vec2(10. + 3. * LANE_WIDTH, 220.));
        let (d, _) = e.gesture(e.tool, p, q, false);
        e.change(d);
        assert_eq!(e.doc.plates.len(), 1);
        let plate = &e.doc.plates[0];
        assert_eq!(plate.lanes.len(), 3);
        assert_eq!(plate.p, p);
        assert_eq!(plate.size, q - p);
        assert!(plate.valid());
        assert_eq!(e.menu_text(crate::commands::Cmd::Undo), "Undo TLC Plate");
        // A drag in the other direction uses the same rectangle.
        let (d, _) = e.gesture(Tool::Tlc, q + vec2(200., 0.), p + vec2(200., 0.), false);
        assert_eq!(d.plates[1].p, p + vec2(200., 0.));
        // A click inside a plate adds a spot in the lane under the pointer.
        let mid = vec2(10. + 1.5 * LANE_WIDTH, plate.y_for(0.5));
        let (d, _) = e.gesture(Tool::Tlc, mid, mid, false);
        assert_eq!(d.plates.len(), 1);
        assert_eq!(d.plates[0].lanes[1].spots.len(), 1);
        assert!((d.plates[0].lanes[1].spots[0].rf - 0.5).abs() < 0.011);
        // A click on empty canvas places a default 3-lane plate.
        let (d, _) = e.gesture(Tool::Tlc, vec2(600., 0.), vec2(600., 0.), false);
        assert_eq!(d.plates.len(), 2);
        assert_eq!(d.plates[1].lanes.len(), 3);
    }
    #[test]
    fn lanes_duplicate_and_display_flags() {
        let mut plate = Plate::new(Vec2::ZERO, 2);
        plate.add_spot(0, 0.4);
        plate.lanes[0].label = "SM".into();
        plate.duplicate_lane(0);
        assert_eq!(plate.lanes.len(), 3);
        assert_eq!(plate.lanes[1], plate.lanes[0]);
        assert_eq!(plate.lane_at(plate.lane_x(2)), 2);
        assert_eq!(plate.lane_at(-100.), 0);
        let all = plate.marks().len();
        plate.origin_line = false;
        plate.front_line = false;
        assert_eq!(plate.marks().len(), all - 2);
        // Old files without the new flags show everything.
        let old: Plate = serde_json::from_str("{\"lanes\":[{\"label\":\"A\"}]}").unwrap();
        assert!(old.origin_line && old.front_line && old.border);
    }
}
