//! Thin-layer chromatography plates: lanes, spots placed by retention factor,
//! origin line, solvent front and optional Rf labels.
//!
//! Geometry: the plate is an axis-aligned rectangle with its top-left corner at
//! `p`. The origin (base) line sits `base` units above the bottom edge and the
//! solvent front `front` units below the top edge. A spot with retention factor
//! Rf = (distance travelled by the spot) / (distance travelled by the solvent)
//! is drawn at y = origin_y - Rf * (origin_y - front_y).
use crate::{
    chrom::{read_color, yes, SpotImage, SpotStyle},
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
    /// Vertical radius in drawing units; 0 = 0.7 × `size` (R4-7).
    pub height: f32,
    /// Filled, Hollow, Dashed, Bold, Doubled or Hollow Doubled (R4-7).
    pub style: crate::chrom::SpotStyle,
    /// Spot colour; None uses the plate's spot colour (R4-7).
    pub color: Option<[u8; 3]>,
    /// Custom spot picture (R4-7).
    pub image: Option<crate::chrom::SpotImage>,
}
impl Default for Spot {
    fn default() -> Self {
        Self {
            rf: 0.5,
            size: 6.,
            tail: 0.,
            height: 0.,
            style: Default::default(),
            color: None,
            image: None,
        }
    }
}
impl Spot {
    /// Vertical radius as drawn.
    pub fn ry(&self) -> f32 {
        if self.height > 0. {
            self.height
        } else {
            self.size * 0.7
        }
    }
}
#[derive(Clone, Debug, Default, PartialEq, Serialize, Deserialize)]
#[serde(default)]
pub struct Lane {
    pub label: String,
    pub spots: Vec<Spot>,
    /// Horizontal shift of the lane from its evenly spaced position, in
    /// drawing units (Alt+drag with the TLC tool, R5-6).
    #[serde(default)]
    pub offset: f32,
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
    /// Short ticks on both side edges at the origin and solvent front (R4-7).
    pub ticks: bool,
    /// No plate background (R4-7).
    pub transparent: bool,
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
    crate::chrom::pen(rgb, width)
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
                    ..Lane::default()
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
            ticks: false,
            transparent: false,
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
        let shift = self.lanes.get(i).map_or(0., |l| l.offset);
        self.p.x + self.size.x * (i as f32 + 0.5) / self.lanes.len().max(1) as f32 + shift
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
                let (rx, ry) = (spot.size + 3., spot.ry() + 3.);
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
            ..Lane::default()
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
    /// Lane whose centre line is nearest to `x` (lanes moved with Alt+drag
    /// included); with evenly spaced lanes this is the column containing `x`.
    pub fn lane_at(&self, x: f32) -> usize {
        crate::chrom_lanes::nearest((0..self.lanes.len()).map(|i| self.lane_x(i)), x)
    }
    /// Alt+drag over a lane (TLC tool): moves lane `i` sideways by `dx`,
    /// keeping its centre inside the plate. Spots and label move with it.
    pub fn adjust_lane(&mut self, i: usize, dx: f32) {
        let (lo, hi) = (self.p.x, self.p.x + self.size.x);
        if let Some(even) = self.lanes.get(i).map(|_| self.lane_x(i) - self.lanes[i].offset) {
            let off = crate::chrom_lanes::shifted(self.lanes[i].offset, dx, even, lo, hi);
            self.lanes[i].offset = off
        }
    }
    /// Ctrl+drag of a lane label: a copy of lane `from` (label, spots and
    /// shift) is inserted, then dropped at the lane under `x`. Returns the
    /// copy's index.
    pub fn duplicate_lane_to(&mut self, from: usize, x: f32) -> Option<usize> {
        if from >= self.lanes.len() || self.lanes.len() >= 64 {
            return None;
        }
        self.duplicate_lane(from);
        let to = self.lane_at(x);
        self.move_lane(from + 1, to);
        Some(to)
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
    /// Moves lane `from` to position `to` (drag of a lane label).
    pub fn move_lane(&mut self, from: usize, to: usize) {
        if from < self.lanes.len() && to < self.lanes.len() && from != to {
            let mut lane = self.lanes.remove(from);
            // The lane takes its new slot's even position.
            lane.offset = 0.;
            self.lanes.insert(to, lane)
        }
    }
    /// Lane whose label (below the plate) lies under the point.
    pub fn lane_label_at(&self, q: Vec2) -> Option<usize> {
        if !self.lane_labels {
            return None;
        }
        let pitch = self.size.x / self.lanes.len().max(1) as f32;
        let y = self.p.y + self.size.y + 11.;
        (0..self.lanes.len()).find(|&l| (q.x - self.lane_x(l)).abs() <= pitch * 0.5 - 1. && (q.y - y).abs() <= 8.)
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
                    && l.offset.is_finite()
                    && l.offset.abs() <= 5000.
                    && l.spots.len() <= 64
                    && l.spots.iter().all(|s| {
                        (0. ..=1.).contains(&s.rf)
                            && (1. ..=60.).contains(&s.size)
                            && (0. ..=1.).contains(&s.tail)
                            && (s.height == 0. || (1. ..=60.).contains(&s.height))
                            && s.image.as_ref().is_none_or(SpotImage::valid)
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
        if self.transparent {
            frame.filled = false;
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
        if self.ticks {
            for y in [oy, fy] {
                out.push(Mark::Path(vec![vec2(x0, y), vec2(x0 + 5., y)], pen(gray, 1.)));
                out.push(Mark::Path(vec![vec2(x1 - 5., y), vec2(x1, y)], pen(gray, 1.)));
            }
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
                let (rx, ry) = (spot.size, spot.ry());
                let rgb = spot.color.unwrap_or(self.spot_color);
                if spot.tail > 0. {
                    let end = self.y_for(spot.rf - spot.tail).max(y);
                    let mut streak = pen(rgb, 0.5);
                    streak.filled = true;
                    streak.outline = false;
                    streak.fill = rgb;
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
                match &spot.image {
                    Some(img) => out.extend(img.marks(vec2(x, y), rx, ry)),
                    None => out.extend(crate::chrom::blob(vec2(x, y), rx, ry, false, spot.style, rgb)),
                }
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
    /// Erase the gel band or TLC spot under the point, otherwise the gel or
    /// plate under it. Erasing the last spot of a lane deletes the lane
    /// (unless it is the plate's only lane).
    pub fn erase_plate_item(&mut self, q: Vec2) -> bool {
        use crate::chrom::At;
        match crate::chrom::at(self, q) {
            Some(At::Band(g, l, b)) => {
                self.gels[g].lanes[l].bands.remove(b);
                return true;
            }
            Some(At::Gel(g)) => {
                self.gels.remove(g);
                return true;
            }
            _ => {}
        }
        if let Some((k, l, s)) = self.plate_spot_at(q) {
            let plate = &mut self.plates[k];
            plate.lanes[l].spots.remove(s);
            if plate.lanes[l].spots.is_empty() && plate.lanes.len() > 1 {
                plate.remove_lane(l)
            }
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
/// Spot and lane-label edits shared by the Select and TLC tools (R4-7).
/// Plain drag changes a spot's Rf; Ctrl+drag copies the spot into the lane
/// under the release point; Shift+drag reshapes it: the horizontal motion
/// sets the width, the vertical motion the height (upper half of the spot)
/// or the smear toward the origin (lower half). Dragging a lane label
/// reorders the lanes; Ctrl+drag of a label duplicates that lane at the
/// release point. Returns the plate that changed.
pub fn edit_item(d: &mut Doc, m: Modifiers, p: Vec2, q: Vec2) -> Option<usize> {
    let delta = q - p;
    if let Some((k, l, s)) = d.plate_spot_at(p) {
        let plate = &mut d.plates[k];
        let c = plate.spot_pos(l, s);
        let travel = (plate.origin_y() - plate.front_y()).max(1e-3);
        if m.ctrl || m.command {
            if delta.length() >= 5. {
                let mut copy = plate.lanes[l].spots[s].clone();
                copy.rf = (plate.rf_at(c.y + delta.y) * 1000.).round() / 1000.;
                let to = plate.lane_at(q.x);
                if plate.lanes[to].spots.len() < 64 {
                    plate.lanes[to].spots.push(copy)
                }
            }
        } else if m.shift {
            let spot = &mut plate.lanes[l].spots[s];
            let ry = spot.ry();
            let sx = if p.x >= c.x { 1. } else { -1. };
            spot.size = (spot.size + delta.x * sx).clamp(1., 60.);
            if delta.y != 0. {
                if p.y > c.y {
                    spot.tail = ((spot.tail + delta.y / travel) * 1000.).round().clamp(0., 1000.) / 1000.;
                } else {
                    spot.height = (ry - delta.y).clamp(1., 60.);
                }
            }
        } else {
            let rf = (plate.rf_at(c.y + delta.y) * 1000.).round() / 1000.;
            plate.lanes[l].spots[s].rf = rf;
        }
        return Some(k);
    }
    let (k, from) = d
        .plates
        .iter()
        .enumerate()
        .rev()
        .find_map(|(k, pl)| pl.lane_label_at(p).map(|l| (k, l)))?;
    if delta.length() >= 5. {
        let plate = &mut d.plates[k];
        if m.ctrl || m.command {
            // Ctrl+drag of a lane label duplicates the lane (R5-6).
            plate.duplicate_lane_to(from, q.x);
        } else {
            let to = plate.lane_at(q.x);
            plate.move_lane(from, to)
        }
    }
    Some(k)
}
/// TLC tool Alt+drag over a lane of a plate: shifts that lane sideways
/// (R5-6). Returns the plate, or None when the press is not on a plate or
/// the motion is a click.
pub fn alt_drag(d: &mut Doc, p: Vec2, q: Vec2) -> Option<usize> {
    let delta = q - p;
    if delta.length() < 5. {
        return None;
    }
    let k = d.plate_at(p)?;
    let plate = &mut d.plates[k];
    let lane = plate.lane_at(p.x);
    plate.adjust_lane(lane, delta.x);
    Some(k)
}
/// TLC tool gesture: Alt+drag over a lane shifts it ([`alt_drag`]); drags
/// on a spot or lane label edit it (see [`edit_item`]); everything else goes
/// to [`gesture`].
pub fn tool_gesture(ed: &Editor, d: &mut Doc, p: Vec2, q: Vec2) -> Option<usize> {
    if ed.frame.mods.alt {
        if let Some(k) = alt_drag(d, p, q) {
            return Some(k);
        }
    }
    if d.gel_band_at(p).is_none() {
        if let Some(k) = edit_item(d, ed.frame.mods, p, q) {
            return Some(k);
        }
    }
    gesture(d, p, q)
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
    /// Open Set Rf / Set Size / Add Bands / Set Range dialog (R4-7).
    pub dialog: Option<crate::chrom::Dialog>,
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
    if d.gel_band_at(p).is_some() || d.gel_at(p).is_some() {
        crate::gel::select_drag(ed, &mut d, p, q);
    } else if let Some(k) = edit_item(&mut d, ed.frame.mods, p, q) {
        ed.tlc.active.set(Some(k));
        ed.tlc.open.set(true);
    } else if crate::gel::select_drag(ed, &mut d, p, q) {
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
            && d.plates.is_empty()
            && d.gels.is_empty();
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
        for n in [2, 4, 6] {
            if ui.button(format!("Insert {n}-lane gel")).clicked() {
                self.insert_gel(n);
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
        self.chrom_dialog_ui(ctx);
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
                    ui.checkbox(&mut plate.ticks, "Side ticks");
                    ui.checkbox(&mut plate.transparent, "Transparent");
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
                                    ComboBox::from_id_salt(("tlc_spot_style", l, s))
                                        .width(70.)
                                        .selected_text(spot.style.name())
                                        .show_ui(ui, |ui| {
                                            for st in SpotStyle::ALL {
                                                ui.selectable_value(&mut spot.style, st, st.name());
                                            }
                                        });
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
                ui.small("Select tool: drag a spot to change its Rf, Ctrl+drag to copy it, Shift+drag to resize or smear it; drag a lane label to reorder lanes, Ctrl+drag it to duplicate the lane. TLC tool: Alt+drag over a lane to shift it sideways. Right-click for styles, colours and Set Rf.");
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

/// Extra CDXML attributes of a spot: style, colour, custom picture (R4-7).
pub fn spot_xml(spot: &Spot, colors: &mut Vec<[u8; 3]>) -> String {
    let mut s = format!(r#" BondpaperStyle="{}""#, spot.style.key());
    s += &crate::files::color_attribute(spot.color, colors);
    if let Some(img) = &spot.image {
        s += &format!(r#" BondpaperImage="{}""#, img.attr())
    }
    s
}
/// Lane attributes added in R5-6 (`k`: points per drawing unit).
pub fn lane_xml_extra(lane: &Lane, k: f32) -> String {
    if lane.offset == 0. {
        String::new()
    } else {
        format!(r#" BondpaperOffset="{}""#, crate::cdxml_doc::num(lane.offset * k))
    }
}
/// Reads the R5-6 lane shift (`scale`: drawing units per point).
pub fn lane_offset_from(n: roxmltree::Node, scale: f32) -> f32 {
    n.attribute("BondpaperOffset")
        .and_then(|v| v.parse::<f32>().ok())
        .map(|v| v * scale)
        .filter(|v| v.is_finite() && v.abs() <= 5000.)
        .unwrap_or(0.)
}
/// Plate attributes added in R4-7.
pub fn plate_xml_extra(p: &Plate) -> String {
    format!(r#" ShowSideTicks="{}" Transparent="{}""#, yes(p.ticks), yes(p.transparent))
}
/// Reads the R4-7 plate attributes.
pub fn plate_from_extra(n: roxmltree::Node, p: &mut Plate) {
    p.ticks = n.attribute("ShowSideTicks") == Some("yes");
    p.transparent = n.attribute("Transparent") == Some("yes");
}
/// Reads the spot height, style, colour and picture from a `<tlcspot>`.
pub fn spot_from_xml(n: roxmltree::Node, spot: &mut Spot, scale: f32, colors: &[[u8; 3]]) {
    if let Some(h) = n.attribute("Height").and_then(|v| v.parse::<f32>().ok()) {
        let ry = (h * scale / 2.).clamp(1., 60.);
        if (ry - spot.size * 0.7).abs() > 0.01 {
            spot.height = ry
        }
    }
    spot.style = n.attribute("BondpaperStyle").and_then(SpotStyle::from_key).unwrap_or_default();
    spot.color = read_color(n, colors);
    spot.image = n.attribute("BondpaperImage").and_then(SpotImage::from_attr);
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
