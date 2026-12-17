//! Gel electrophoresis plates (R4-7): lanes with wells at the top, bands that
//! migrate downward, a ladder lane, a scale in Mass, Log(Mass) or Distance
//! units, lane labels, band styles and colours.
//!
//! Geometry: the gel is an axis-aligned rectangle with its top-left corner at
//! `p`. The wells sit `well` units below the top edge and the run ends
//! `bottom` units above the bottom edge. A band stores its run fraction `t`
//! (0 at the wells, 1 at the end of the run). Sizes map to `t` on a log
//! scale: t = (log hi − log m) / (log hi − log lo), so large molecules stay
//! near the wells and log(size) is linear in distance.
use crate::{
    chrom::{blob, pen, read_color, yes, SpotImage, SpotStyle},
    editor::Editor,
    model::Doc,
    render::Mark,
    selection::Selection,
};
use eframe::egui::*;
use serde::{Deserialize, Serialize};
type V = Vec2;

/// Scale units of a gel.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq, Serialize, Deserialize)]
pub enum Units {
    #[default]
    Mass,
    LogMass,
    Distance,
}
impl Units {
    pub const ALL: [Self; 3] = [Self::LogMass, Self::Mass, Self::Distance];
    pub fn name(self) -> &'static str {
        match self {
            Self::Mass => "Mass",
            Self::LogMass => "Log(Mass)",
            Self::Distance => "Distance",
        }
    }
    fn key(self) -> &'static str {
        match self {
            Self::Mass => "Mass",
            Self::LogMass => "LogMass",
            Self::Distance => "Distance",
        }
    }
    fn from_key(s: &str) -> Option<Self> {
        Self::ALL.into_iter().find(|u| u.key() == s)
    }
}
/// Display switches of a gel (context menu).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum GelFlag {
    Borders,
    Scale,
    LaneLabels,
    Transparent,
}

#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(default)]
pub struct Band {
    /// Run fraction: 0 at the wells, 1 at the end of the run.
    pub t: f32,
    /// Width as a fraction of the lane pitch.
    pub width: f32,
    /// Height in drawing units.
    pub height: f32,
    pub style: SpotStyle,
    /// None: the gel's band colour.
    pub color: Option<[u8; 3]>,
    /// Print the band's size beside it.
    pub show_size: bool,
    pub image: Option<SpotImage>,
    /// Shift of the size label from its place beside the band (Alt+drag
    /// of the label with the gel tool, R5-6).
    #[serde(default)]
    pub label_offset: V,
    /// ChemDraw shows the band's value with a marker caption of its own
    /// (`ShowValue` with a `<marker>` child; R9-X, `crate::gel_values`).
    #[serde(skip_serializing_if = "std::ops::Not::not")]
    pub marked: bool,
    /// That marker, read from ChemDraw and written back inside the band
    /// (R10-3, `crate::gel_marker`).
    #[serde(skip_serializing_if = "Option::is_none")]
    pub marker: Option<Box<crate::gel_marker::BandMarker>>,
    /// ChemDraw's band attributes Bondpaper does not model (`CurveType`),
    /// written back as read (verify-11, `crate::gel_values::KEPT_BAND`).
    #[serde(skip_serializing_if = "Vec::is_empty")]
    pub kept: Vec<(String, String)>,
}
impl Default for Band {
    fn default() -> Self {
        Self {
            t: 0.5,
            width: 0.7,
            height: 4.,
            style: SpotStyle::Filled,
            color: None,
            show_size: false,
            image: None,
            label_offset: V::ZERO,
            marked: false,
            marker: None,
            kept: vec![],
        }
    }
}
#[derive(Clone, Debug, Default, PartialEq, Serialize, Deserialize)]
#[serde(default)]
pub struct GelLane {
    pub label: String,
    pub bands: Vec<Band>,
    /// Horizontal shift from the evenly spaced position (Alt+drag over the
    /// lane with the gel tool, R5-6).
    #[serde(default)]
    pub offset: f32,
}
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(default)]
pub struct Gel {
    /// Top-left corner.
    pub p: V,
    pub size: V,
    /// Distance of the wells below the top edge.
    pub well: f32,
    /// Distance of the end of the run above the bottom edge.
    pub bottom: f32,
    pub lanes: Vec<GelLane>,
    pub units: Units,
    /// Mass at the end of the run and at the wells (lo < hi).
    pub mass_range: [f32; 2],
    /// Distance scale at the wells and at the end of the run.
    pub dist_range: [f32; 2],
    pub show_scale: bool,
    pub lane_labels: bool,
    pub border: bool,
    pub transparent: bool,
    pub band_color: [u8; 3],
    /// ChemDraw's plate attributes Bondpaper does not model (`UnitID`,
    /// `AxisWidth`, `LabelsAngle`), written back as read (verify-11).
    #[serde(skip_serializing_if = "Vec::is_empty")]
    pub kept: Vec<(String, String)>,
    /// Markers ChemDraw 23 keeps on the plate besides the bands' own
    /// (R12-2), relative to `p`: written back, not drawn.
    #[serde(skip_serializing_if = "Vec::is_empty")]
    pub plate_markers: Vec<crate::gel_marker::BandMarker>,
    /// ChemDraw's plate `BoundingBox` as read, written back while the gel
    /// is unchanged (R12-3, `crate::kept_geometry`).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub chemdraw_bounds: Option<crate::kept_geometry::KeptBox>,
}
impl Default for Gel {
    fn default() -> Self {
        Self::new(V::ZERO, 4)
    }
}
pub const LANE_WIDTH: f32 = 40.;
pub const MIN_TOOL_HEIGHT: f32 = 80.;
fn lane_name(i: usize) -> String {
    if i == 0 {
        "M".into()
    } else {
        i.to_string()
    }
}
/// A size with three significant digits and no trailing zeros.
pub fn fmt_value(v: f32) -> String {
    if !v.is_finite() {
        return "?".into();
    }
    let a = v.abs();
    let decimals = if a >= 100. || a == 0. {
        0
    } else {
        (2 - a.log10().floor() as i32).clamp(0, 6) as usize
    };
    let s = format!("{v:.decimals$}");
    let s = if s.contains('.') {
        s.trim_end_matches('0').trim_end_matches('.').to_string()
    } else {
        s
    };
    if s == "-0" {
        "0".into()
    } else {
        s
    }
}
/// Compact scale label: 1k, 10k, 1M.
fn fmt_compact(v: f32) -> String {
    if v >= 1e6 {
        format!("{}M", fmt_value(v / 1e6))
    } else if v >= 1e3 {
        format!("{}k", fmt_value(v / 1e3))
    } else {
        fmt_value(v)
    }
}
impl Gel {
    /// A gel with `lanes` lanes; with two or more, lane 0 is a ladder with a
    /// band at every power of ten in the mass range, sizes shown.
    pub fn new(p: V, lanes: usize) -> Self {
        let n = lanes.clamp(1, 64);
        let mut g = Self {
            p,
            size: vec2(LANE_WIDTH * n as f32 + 16., 220.),
            well: 18.,
            bottom: 12.,
            lanes: (0..n)
                .map(|i| GelLane {
                    label: if n == 1 { "1".into() } else { lane_name(i) },
                    ..GelLane::default()
                })
                .collect(),
            units: Units::Mass,
            mass_range: [10., 1e6],
            dist_range: [0., 1.],
            show_scale: true,
            lane_labels: true,
            border: true,
            transparent: false,
            band_color: [40, 60, 110],
            kept: vec![],
            plate_markers: vec![],
            chemdraw_bounds: None,
        };
        if n >= 2 {
            g.fill_ladder(0)
        }
        g
    }
    /// Ladder bands at each power of ten inside the mass range.
    pub fn fill_ladder(&mut self, lane: usize) {
        let (lo, hi) = (self.mass_range[0].log10(), self.mass_range[1].log10());
        let mut e = lo.ceil() as i32;
        let mut bands = vec![];
        while (e as f32) <= hi + 1e-4 && bands.len() < 64 {
            if let Some(t) = self.t_of_mass(10f32.powi(e)) {
                bands.push(Band {
                    t,
                    show_size: true,
                    ..Band::default()
                })
            }
            e += 1
        }
        if let Some(l) = self.lanes.get_mut(lane) {
            l.bands = bands
        }
    }
    pub fn run_top(&self) -> f32 {
        self.p.y + self.well
    }
    pub fn run_bottom(&self) -> f32 {
        self.p.y + self.size.y - self.bottom
    }
    pub fn y_for(&self, t: f32) -> f32 {
        self.run_top() + t.clamp(0., 1.) * (self.run_bottom() - self.run_top())
    }
    pub fn t_at(&self, y: f32) -> f32 {
        ((y - self.run_top()) / (self.run_bottom() - self.run_top()).max(1e-3)).clamp(0., 1.)
    }
    fn logs(&self) -> (f32, f32) {
        (self.mass_range[0].log10(), self.mass_range[1].log10())
    }
    /// Run fraction of a mass, None outside the range.
    pub fn t_of_mass(&self, m: f32) -> Option<f32> {
        let (lo, hi) = self.logs();
        (m > 0. && m.is_finite()).then(|| (hi - m.log10()) / (hi - lo)).filter(|t| (-1e-4..=1.0001).contains(t)).map(|t| t.clamp(0., 1.))
    }
    pub fn mass(&self, t: f32) -> f32 {
        let (lo, hi) = self.logs();
        10f32.powf(hi - t * (hi - lo))
    }
    /// Size of a run fraction in the current units.
    pub fn value_of(&self, t: f32) -> f32 {
        match self.units {
            Units::Mass => self.mass(t),
            Units::LogMass => {
                let (lo, hi) = self.logs();
                hi - t * (hi - lo)
            }
            Units::Distance => self.dist_range[0] + t * (self.dist_range[1] - self.dist_range[0]),
        }
    }
    /// Run fraction of a size in the current units, None outside the range.
    pub fn t_of(&self, v: f32) -> Option<f32> {
        if !v.is_finite() {
            return None;
        }
        match self.units {
            Units::Mass => self.t_of_mass(v),
            Units::LogMass => self.t_of_mass(10f32.powf(v)),
            Units::Distance => {
                let [a, b] = self.dist_range;
                let t = (v - a) / (b - a);
                (-1e-4..=1.0001).contains(&t).then(|| t.clamp(0., 1.))
            }
        }
    }
    /// Scale range (low, high) in the current units.
    pub fn range(&self) -> (f32, f32) {
        match self.units {
            Units::Mass => (self.mass_range[0], self.mass_range[1]),
            Units::LogMass => self.logs(),
            Units::Distance => (self.dist_range[0], self.dist_range[1]),
        }
    }
    /// Set Range in the current units; bands keep their sizes when they still
    /// fit (in Mass and Log(Mass) units), otherwise their positions.
    pub fn set_range(&mut self, lo: f32, hi: f32) -> Result<(), String> {
        if !(lo.is_finite() && hi.is_finite() && lo < hi) {
            return Err("The range needs two numbers, low before high".into());
        }
        let old = self.clone();
        match self.units {
            Units::Mass | Units::LogMass => {
                let (a, b) = if self.units == Units::Mass { (lo, hi) } else { (10f32.powf(lo), 10f32.powf(hi)) };
                if !(a > 0. && b <= 1e12 && b / a >= 1.0001) {
                    return Err("Masses must be positive, at most 1e12, and differ".into());
                }
                self.mass_range = [a, b];
                let probe = self.clone();
                for band in self.lanes.iter_mut().flat_map(|l| &mut l.bands) {
                    if let Some(t) = probe.t_of_mass(old.mass(band.t)) {
                        band.t = t
                    }
                }
            }
            Units::Distance => {
                if lo.abs().max(hi.abs()) > 1e6 {
                    return Err("Distances must lie within ±1e6".into());
                }
                self.dist_range = [lo, hi]
            }
        }
        Ok(())
    }
    pub fn pitch(&self) -> f32 {
        self.size.x / self.lanes.len().max(1) as f32
    }
    pub fn lane_x(&self, i: usize) -> f32 {
        let shift = self.lanes.get(i).map_or(0., |l| l.offset);
        self.p.x + self.pitch() * (i as f32 + 0.5) + shift
    }
    /// Lane whose centre line is nearest to `x`.
    pub fn lane_at(&self, x: f32) -> usize {
        crate::chrom_lanes::nearest((0..self.lanes.len()).map(|i| self.lane_x(i)), x)
    }
    /// Alt+drag over a lane: moves lane `i` sideways by `dx`, keeping it on
    /// the gel. Bands, well and label move with it.
    pub fn adjust_lane(&mut self, i: usize, dx: f32) {
        if i < self.lanes.len() {
            let even = self.lane_x(i) - self.lanes[i].offset;
            let (lo, hi) = (self.p.x, self.p.x + self.size.x);
            self.lanes[i].offset = crate::chrom_lanes::shifted(self.lanes[i].offset, dx, even, lo, hi)
        }
    }
    /// Ctrl+drag of a lane label: inserts a copy of lane `from` and drops it
    /// at the lane under `x`. Returns the copy's index.
    pub fn duplicate_lane_to(&mut self, from: usize, x: f32) -> Option<usize> {
        if from >= self.lanes.len() || self.lanes.len() >= 64 {
            return None;
        }
        self.duplicate_lane(from);
        let to = self.lane_at(x);
        self.move_lane(from + 1, to);
        Some(to)
    }
    /// Centre of the size label of band `b` in lane `l`.
    pub fn size_label_pos(&self, l: usize, b: usize) -> V {
        let band = &self.lanes[l].bands[b];
        let at = self.band_pos(l, b);
        vec2(at.x + self.half(band).x + 13., at.y) + band.label_offset
    }
    /// Band whose size label (marker label) lies under the point.
    pub fn size_label_at(&self, q: V) -> Option<(usize, usize)> {
        for (l, lane) in self.lanes.iter().enumerate().rev() {
            for (b, band) in lane.bands.iter().enumerate().rev() {
                if !band.show_size {
                    continue;
                }
                let chars = fmt_value(self.value_of(band.t)).chars().count() as f32;
                let d = (q - self.size_label_pos(l, b)).abs();
                if d.x <= chars * 2.6 + 3. && d.y <= 6. {
                    return Some((l, b));
                }
            }
        }
        None
    }
    /// Alt+drag of a marker label: moves the label only, at most 500 units
    /// from its place beside the band.
    pub fn move_size_label(&mut self, l: usize, b: usize, delta: V) {
        if let Some(band) = self.lanes.get_mut(l).and_then(|x| x.bands.get_mut(b)) {
            let v = band.label_offset + delta;
            if v.is_finite() {
                band.label_offset = v.clamp(V::splat(-500.), V::splat(500.))
            }
        }
    }
    pub fn band_pos(&self, l: usize, b: usize) -> V {
        vec2(self.lane_x(l), self.y_for(self.lanes[l].bands[b].t))
    }
    fn half(&self, band: &Band) -> V {
        vec2(band.width * self.pitch() * 0.5, band.height * 0.5)
    }
    pub fn band_at(&self, q: V) -> Option<(usize, usize)> {
        for (l, lane) in self.lanes.iter().enumerate().rev() {
            for (b, band) in lane.bands.iter().enumerate().rev() {
                let d = (q - self.band_pos(l, b)).abs();
                let h = self.half(band) + V::splat(2.5);
                if d.x <= h.x && d.y <= h.y {
                    return Some((l, b));
                }
            }
        }
        None
    }
    /// Lane whose label (above the gel) lies under the point.
    pub fn lane_label_at(&self, q: V) -> Option<usize> {
        if !self.lane_labels {
            return None;
        }
        let y = self.p.y - 10.;
        (0..self.lanes.len())
            .find(|&l| (q.x - self.lane_x(l)).abs() <= self.pitch() * 0.5 - 1. && (q.y - y).abs() <= 8.)
    }
    pub fn rect(&self) -> Rect {
        Rect::from_min_size(self.p.to_pos2(), self.size)
    }
    pub fn contains(&self, q: V) -> bool {
        self.rect().expand(4.).contains(q.to_pos2())
    }
    pub fn corners(&self) -> [V; 4] {
        let (a, s) = (self.p, self.size);
        [a, a + vec2(s.x, 0.), a + s, a + vec2(0., s.y)]
    }
    /// Corners of the gel with its scale and lane labels.
    pub fn extent(&self) -> [V; 2] {
        let left = if self.show_scale { 40. } else { 0. };
        let top = if self.lane_labels { 18. } else { 0. };
        let right = if self.lanes.iter().flat_map(|l| &l.bands).any(|b| b.show_size) { 30. } else { 0. };
        let (mut lo, mut hi) = (self.p - vec2(left, top), self.p + self.size + vec2(right, 0.));
        // Marker labels moved away from their bands (R5-6).
        for (l, lane) in self.lanes.iter().enumerate() {
            for (b, band) in lane.bands.iter().enumerate() {
                if band.show_size && band.label_offset != V::ZERO {
                    let c = self.size_label_pos(l, b);
                    lo = lo.min(c - vec2(20., 6.));
                    hi = hi.max(c + vec2(20., 6.));
                }
            }
        }
        // ChemDraw value markers (R10-3).
        for c in crate::gel_marker::extent(self) {
            lo = lo.min(c);
            hi = hi.max(c);
        }
        [lo, hi]
    }
    pub fn translate(&mut self, delta: V) {
        self.p += delta
    }
    pub fn add_lane(&mut self) {
        if self.lanes.len() >= 64 {
            return;
        }
        let pitch = self.pitch();
        let i = self.lanes.len();
        self.lanes.push(GelLane {
            label: lane_name(i),
            ..GelLane::default()
        });
        self.size.x = (self.size.x + pitch).min(5000.)
    }
    pub fn remove_lane(&mut self, i: usize) {
        if self.lanes.len() <= 1 || i >= self.lanes.len() {
            return;
        }
        let pitch = self.pitch();
        self.lanes.remove(i);
        self.size.x = (self.size.x - pitch).max(20.)
    }
    pub fn duplicate_lane(&mut self, i: usize) {
        if i >= self.lanes.len() || self.lanes.len() >= 64 {
            return;
        }
        let pitch = self.pitch();
        let copy = self.lanes[i].clone();
        self.lanes.insert(i + 1, copy);
        self.size.x = (self.size.x + pitch).min(5000.)
    }
    /// Moves lane `from` to position `to` (drag of a lane label).
    pub fn move_lane(&mut self, from: usize, to: usize) {
        if from < self.lanes.len() && to < self.lanes.len() && from != to {
            let mut lane = self.lanes.remove(from);
            lane.offset = 0.;
            self.lanes.insert(to, lane)
        }
    }
    pub fn add_band(&mut self, lane: usize, t: f32) {
        if let Some(l) = self.lanes.get_mut(lane) {
            if l.bands.len() < 64 {
                l.bands.push(Band {
                    t: t.clamp(0., 1.),
                    ..Band::default()
                })
            }
        }
    }
    pub fn valid(&self) -> bool {
        let finite = |v: V| v.is_finite() && v.abs().max_elem() < 1e6;
        let [lo, hi] = self.mass_range;
        let [d0, d1] = self.dist_range;
        finite(self.p)
            && finite(self.size)
            && (20. ..=5000.).contains(&self.size.x)
            && (40. ..=5000.).contains(&self.size.y)
            && self.well >= 0.
            && self.bottom >= 0.
            && self.well + self.bottom <= self.size.y - 10.
            && lo > 0.
            && hi <= 1e12
            && hi / lo >= 1.0001
            && d0.is_finite()
            && d1.is_finite()
            && d0 < d1
            && d0.abs().max(d1.abs()) <= 1e6
            && self.chemdraw_bounds.as_ref().is_none_or(crate::kept_geometry::KeptBox::valid)
            && (1..=64).contains(&self.lanes.len())
            && self.plate_markers.len() <= 256
            && self.lanes.iter().all(|l| {
                l.label.chars().count() <= 64
                    && l.offset.is_finite()
                    && l.offset.abs() <= 5000.
                    && l.bands.len() <= 64
                    && l.bands.iter().all(|b| {
                        b.label_offset.is_finite()
                            && b.label_offset.abs().max_elem() <= 500.
                            && (0. ..=1.).contains(&b.t)
                            && (0.1..=1.).contains(&b.width)
                            && (1. ..=30.).contains(&b.height)
                            && b.image.as_ref().is_none_or(SpotImage::valid)
                    })
            })
    }
    /// Scale ticks: (run fraction, label).
    pub fn ticks(&self) -> Vec<(f32, String)> {
        match self.units {
            Units::Mass | Units::LogMass => {
                let (lo, hi) = self.logs();
                let mut out = vec![];
                let mut e = lo.ceil() as i32;
                while e as f32 <= hi + 1e-4 && out.len() < 13 {
                    let t = ((hi - e as f32) / (hi - lo)).clamp(0., 1.);
                    out.push((
                        t,
                        if self.units == Units::Mass {
                            fmt_compact(10f32.powi(e))
                        } else {
                            e.to_string()
                        },
                    ));
                    e += 1
                }
                if out.len() < 2 {
                    out = [0., 1.].into_iter().map(|t| (t, fmt_value(self.value_of(t)))).collect()
                }
                out
            }
            Units::Distance => (0..=4)
                .map(|i| {
                    let t = i as f32 / 4.;
                    (t, fmt_value(self.value_of(t)))
                })
                .collect(),
        }
    }
    pub fn marks(&self) -> Vec<Mark> {
        let mut out = vec![];
        let gray = [70, 78, 90];
        let ink = Color32::from_rgb(gray[0], gray[1], gray[2]);
        let mut frame = pen([24, 36, 54], 1.2);
        frame.filled = !self.transparent;
        frame.fill = [232, 236, 242];
        frame.opacity = 100;
        frame.outline = self.border;
        let [a, b, c, d] = self.corners();
        out.push(Mark::Path(vec![a, b, c, d, a], frame));
        let pitch = self.pitch();
        let top = self.run_top();
        for (l, lane) in self.lanes.iter().enumerate() {
            let x = self.lane_x(l);
            let x_label = |b: usize| self.size_label_pos(l, b);
            // The well the sample was loaded into.
            let mut well = pen(gray, 0.8);
            well.filled = true;
            well.fill = [200, 206, 216];
            well.opacity = 100;
            let (w0, w1) = (vec2(x - pitch * 0.3, top - 6.), vec2(x + pitch * 0.3, top - 1.));
            out.push(Mark::Path(vec![w0, vec2(w1.x, w0.y), w1, vec2(w0.x, w1.y), w0], well));
            for (b, band) in lane.bands.iter().enumerate() {
                let at = vec2(x, self.y_for(band.t));
                let h = self.half(band);
                let rgb = band.color.unwrap_or(self.band_color);
                match &band.image {
                    Some(img) => out.extend(img.marks(at, h.x, h.y.max(h.x * 0.4))),
                    None => out.extend(blob(at, h.x, h.y, true, band.style, rgb)),
                }
                if band.show_size {
                    out.push(Mark::Text(
                        x_label(b),
                        fmt_value(self.value_of(band.t)),
                        8.,
                        ink,
                    ));
                }
            }
            if self.lane_labels && !lane.label.is_empty() {
                out.push(Mark::Text(vec2(x, self.p.y - 10.), lane.label.clone(), 11., ink));
            }
        }
        if self.show_scale {
            let x = self.p.x - 4.;
            out.push(Mark::Path(
                vec![vec2(x, top), vec2(x, self.run_bottom())],
                pen(gray, 0.8),
            ));
            for (t, label) in self.ticks() {
                let y = self.y_for(t);
                out.push(Mark::Path(vec![vec2(x - 4., y), vec2(x, y)], pen(gray, 0.8)));
                out.push(Mark::Text(vec2(x - 18., y), label, 8., ink));
            }
        }
        out
    }
    /// Uniform rescale about `c` (document presets).
    pub fn rescale(&mut self, c: V, k: f32) {
        let mut s = self.clone();
        s.p = c + (self.p - c) * k;
        s.size = self.size * k;
        s.well = self.well * k;
        s.bottom = self.bottom * k;
        for lane in &mut s.lanes {
            lane.offset *= k
        }
        for b in s.lanes.iter_mut().flat_map(|l| &mut l.bands) {
            b.height = (b.height * k).clamp(1., 30.);
            b.label_offset = (b.label_offset * k).clamp(V::splat(-500.), V::splat(500.));
            if let Some(m) = &mut b.marker {
                crate::gel_marker::rescale(m, k)
            }
        }
        for m in &mut s.plate_markers {
            crate::gel_marker::rescale(m, k)
        }
        if s.valid() {
            *self = s
        } else {
            let centre = self.p + self.size * 0.5;
            self.translate(c + (centre - c) * k - centre)
        }
    }
    /// CDXML `<gepplate>`: coordinates through `at`, lengths times `k`.
    /// Bondpaper's private attributes are written only for values a
    /// reader cannot work out from ChemDraw's own (R12-4).
    pub fn to_cdxml(&self, id: &mut usize, k: f32, at: &dyn Fn(V) -> V, colors: &mut Vec<[u8; 3]>, style: crate::style::DrawingStyle) -> String {
        let need = crate::clean_attrs::gel_need(self, k, at, colors, style);
        self.write_xml(id, k, at, colors, style, &need)
    }
    /// [`Gel::to_cdxml`] with the private attributes `need` asks for.
    pub fn write_xml(
        &self,
        id: &mut usize,
        k: f32,
        at: &dyn Fn(V) -> V,
        colors: &mut Vec<[u8; 3]>,
        style: crate::style::DrawingStyle,
        need: &crate::clean_attrs::GelNeed,
    ) -> String {
        use crate::cdxml_doc::num;
        let private = |on: bool, text: String| if on { text } else { String::new() };
        let pt = |v: V| {
            let q = at(v);
            format!("{} {}", num(q.x), num(q.y))
        };
        let [a, b, c, e] = self.corners();
        let mut s = format!(
            r#"<gepplate id="{id}"{} TopLeft="{}" TopRight="{}" BottomRight="{}" BottomLeft="{}" ShowBorders="{}" ShowScale="{}"{}{}{} StartRange="{}" EndRange="{}"{}{}{}{}{}{}>"#,
            crate::kept_geometry::gel_attr(self, at),
            pt(a),
            pt(b),
            pt(c),
            pt(e),
            yes(self.border),
            yes(self.show_scale),
            private(need.lane_labels, format!(r#" BondpaperLaneLabels="{}""#, yes(self.lane_labels))),
            if self.transparent { r#" Transparent="yes""# } else { "" },
            private(need.units, format!(r#" BondpaperUnits="{}""#, self.units.key())),
            // ChemDraw places bands by value over this range (verify-11).
            num(self.mass_range[0]),
            num(self.mass_range[1]),
            private(need.mass_range, format!(r#" BondpaperMassRange="{} {}""#, self.mass_range[0], self.mass_range[1])),
            private(need.dist_range, format!(r#" BondpaperDistanceRange="{} {}""#, self.dist_range[0], self.dist_range[1])),
            private(need.well, format!(r#" BondpaperWell="{}""#, num(self.well * k))),
            private(need.bottom, format!(r#" BondpaperBottom="{}""#, num(self.bottom * k))),
            crate::files::color_attribute(Some(self.band_color), colors),
            crate::gel_values::kept_xml(&self.kept)
        );
        *id += 1;
        // ChemDraw 23's markers stay on the plate, before the lanes (R12-2).
        s += &crate::gel_marker::plate_xml(self, id, at, colors, style);
        for (l, lane) in self.lanes.iter().enumerate() {
            let shift = if lane.offset == 0. { String::new() } else { format!(r#" BondpaperOffset="{}""#, num(lane.offset * k)) };
            let label = private(need.label(l), format!(r#" BondpaperLabel="{}""#, crate::files::escape(&lane.label)));
            s += &format!(r#"<geplane id="{id}"{label}{shift}>"#);
            *id += 1;
            for (b, band) in lane.bands.iter().enumerate() {
                let bn = need.band(l, b);
                s += &format!(
                    r#"<gepband id="{id}"{}{} Width="{}" Height="{}"{}{}{}{}{}{}/>"#,
                    crate::gel_values::band_attrs(self, band),
                    private(bn.t, format!(r#" BondpaperT="{}""#, band.t)),
                    // ChemDraw's CDX coordinates (1/65536 pt), verify-11.
                    crate::gel_values::fixed(band.width * self.pitch() * k),
                    crate::gel_values::fixed(band.height * k),
                    private(bn.show_size, format!(r#" BondpaperShowSize="{}""#, yes(band.show_size))),
                    private(bn.style, format!(r#" BondpaperStyle="{}""#, band.style.key())),
                    crate::gel_values::kept_xml(&band.kept),
                    crate::files::color_attribute(band.color, colors),
                    band.image
                        .as_ref()
                        .map(|i| format!(r#" BondpaperImage="{}""#, i.attr()))
                        .unwrap_or_default(),
                    if band.label_offset == V::ZERO {
                        String::new()
                    } else {
                        format!(
                            r#" BondpaperLabelOffset="{} {}""#,
                            num(band.label_offset.x * k),
                            num(band.label_offset.y * k)
                        )
                    }
                );
                *id += 1;
                // R10-3: the value marker inside the band, as ChemDraw writes it.
                let marker = crate::gel_marker::xml(self, l, b, id, at, colors, style);
                if !marker.is_empty() {
                    s.truncate(s.len() - 2);
                    s += &format!(">{marker}</gepband>")
                }
            }
            s += "</geplane>"
        }
        s + "</gepplate>"
    }
    /// A gel from `<gepplate>`; `scale` converts points to drawing units.
    pub fn from_cdxml(n: roxmltree::Node, scale: f32, colors: &[[u8; 3]]) -> crate::files::Result<Self> {
        let nums = |k: &str| -> Option<Vec<f32>> {
            n.attribute(k)?.split_whitespace().map(|x| x.parse().ok()).collect()
        };
        let f = |node: roxmltree::Node, k: &str| node.attribute(k).and_then(|v| v.parse::<f32>().ok());
        let corner = |k: &str| nums(k).filter(|v| v.len() == 2).map(|v| vec2(v[0], v[1]) * scale);
        let (a, c) = match (corner("TopLeft"), corner("BottomRight")) {
            (Some(a), Some(c)) => (a, c),
            _ => return Err("Gel plate without corners".into()),
        };
        let on = |k: &str, d: bool| n.attribute(k).map_or(d, |v| v == "yes");
        let mut g = Gel::new(a.min(c), 1);
        // At least the smallest gel (as for TLC plates): a minimum-size gel
        // from a drawing whose bonds are longer than L shrinks below it
        // when read back and would otherwise be dropped.
        g.size = (a - c).abs().max(vec2(20., 40.));
        g.well = f(n, "BondpaperWell").map_or(18., |v| v * scale);
        g.bottom = f(n, "BondpaperBottom").map_or(12., |v| v * scale);
        let room = (g.size.y - 10.).max(0.);
        g.well = g.well.clamp(0., room * 0.5);
        g.bottom = g.bottom.clamp(0., room * 0.5);
        g.border = on("ShowBorders", true);
        g.show_scale = on("ShowScale", true);
        g.lane_labels = on("BondpaperLaneLabels", on("ShowLaneLabels", true));
        g.transparent = on("Transparent", false);
        g.units = n.attribute("BondpaperUnits").or(n.attribute("Units")).and_then(Units::from_key).unwrap_or_default();
        g.kept = crate::gel_values::kept(n, crate::gel_values::KEPT_PLATE);
        let pitch = g.size.x / n.children().filter(|l| l.has_tag_name("geplane")).take(64).count().max(1) as f32;
        if let Some(v) = nums("BondpaperMassRange").filter(|v| v.len() == 2) {
            g.mass_range = [v[0], v[1]]
        } else if let (Some(lo), Some(hi)) = (f(n, "MinRange"), f(n, "MaxRange")) {
            match g.units {
                Units::Mass => g.mass_range = [lo, hi],
                Units::LogMass => g.mass_range = [10f32.powf(lo), 10f32.powf(hi)],
                Units::Distance => g.dist_range = [lo, hi],
            }
        }
        if let Some(v) = nums("BondpaperDistanceRange").filter(|v| v.len() == 2) {
            g.dist_range = [v[0], v[1]]
        }
        // ChemDraw's own range and run (R9-X).
        crate::gel_values::read_plate(n, scale, &mut g);
        if let Some(c) = read_color(n, colors) {
            g.band_color = c
        } else if n.attribute("BondpaperMassRange").is_none() {
            // ChemDraw's plate without a colour draws in the foreground.
            g.band_color = [0, 0, 0]
        }
        let lanes: Vec<GelLane> = n
            .children()
            .filter(|l| l.has_tag_name("geplane"))
            .take(64)
            .enumerate()
            .map(|(i, l)| GelLane {
                label: l
                    .attribute("BondpaperLabel")
                    .map(|s| s.chars().take(64).collect())
                    .unwrap_or_else(|| (i + 1).to_string()),
                offset: crate::tlc::lane_offset_from(l, scale),
                bands: l
                    .children()
                    .filter(|b| b.has_tag_name("gepband"))
                    .take(64)
                    .map(|b| Band {
                        t: f(b, "BondpaperT")
                            .or_else(|| f(b, "Value"))
                            .or_else(|| f(b, "Mass").and_then(|m| g.t_of_mass(m)))
                            .or_else(|| crate::gel_values::band_t(b, &g))
                            .unwrap_or(0.5)
                            .clamp(0., 1.),
                        width: crate::gel_values::band_width(b, pitch / scale.max(1e-6)).unwrap_or(0.7).clamp(0.1, 1.),
                        height: crate::gel_values::band_height(b).map_or(4., |h| h * scale).clamp(1., 30.),
                        style: b
                            .attribute("BondpaperStyle")
                            .and_then(SpotStyle::from_key)
                            .unwrap_or_default(),
                        color: read_color(b, colors),
                        show_size: crate::gel_values::shows_size(b),
                        marked: crate::gel_values::marked(b),
                        image: b.attribute("BondpaperImage").and_then(SpotImage::from_attr),
                        label_offset: b
                            .attribute("BondpaperLabelOffset")
                            .and_then(|v| {
                                let v: Vec<f32> = v.split_whitespace().filter_map(|x| x.parse().ok()).collect();
                                (v.len() == 2).then(|| vec2(v[0], v[1]) * scale)
                            })
                            .filter(|v| v.is_finite() && v.abs().max_elem() <= 500.)
                            .unwrap_or(V::ZERO),
                        marker: None,
                        kept: crate::gel_values::kept(b, crate::gel_values::KEPT_BAND),
                    })
                    .collect(),
            })
            .collect();
        g.lanes = if lanes.is_empty() { vec![GelLane::default()] } else { lanes };
        // ChemDraw's value markers, now that the bands have their places (R10-3).
        crate::gel_marker::read_all(n, &mut g, scale, colors);
        // ChemDraw's plate bounds, kept while the gel is unchanged (R12-3).
        crate::kept_geometry::read_gel(n, scale, &mut g);
        if !g.valid() {
            return Err("Invalid gel plate".into());
        }
        Ok(g)
    }
}
impl Doc {
    pub fn gel_at(&self, q: V) -> Option<usize> {
        self.gels.iter().rposition(|g| g.contains(q))
    }
    /// (gel, lane, band) under the point.
    pub fn gel_band_at(&self, q: V) -> Option<(usize, usize, usize)> {
        self.gels
            .iter()
            .enumerate()
            .rev()
            .find_map(|(k, g)| g.band_at(q).map(|(l, b)| (k, l, b)))
    }
}
/// Rescales every gel about `c` (document presets).
pub fn rescale_all(gels: &mut [Gel], c: V, k: f32) {
    for g in gels {
        g.rescale(c, k)
    }
}

/// Band and lane-label edits shared by the Select and Gel tools.
/// Plain drag moves a band along its lane; Ctrl+drag copies it into the lane
/// under the release point; Shift+drag resizes it (width from the horizontal
/// motion, height from the vertical); dragging a lane label reorders lanes,
/// Ctrl+dragging it duplicates the lane.
/// Returns the gel that changed.
pub fn edit_item(d: &mut Doc, m: Modifiers, p: V, q: V) -> Option<usize> {
    let delta = q - p;
    if let Some((g, l, b)) = d.gel_band_at(p) {
        let gel = &mut d.gels[g];
        let c = gel.band_pos(l, b);
        let pitch = gel.pitch();
        if m.ctrl || m.command {
            if delta.length() >= 5. {
                let mut copy = gel.lanes[l].bands[b].clone();
                copy.t = gel.t_at(c.y + delta.y);
                let to = gel.lane_at(q.x);
                if gel.lanes[to].bands.len() < 64 {
                    gel.lanes[to].bands.push(copy)
                }
            }
        } else if m.shift {
            let band = &mut gel.lanes[l].bands[b];
            let sx = if p.x >= c.x { 1. } else { -1. };
            let sy = if p.y >= c.y { 1. } else { -1. };
            band.width = (band.width + 2. * delta.x * sx / pitch.max(1.)).clamp(0.1, 1.);
            band.height = (band.height + 2. * delta.y * sy).clamp(1., 30.);
        } else {
            let t = gel.t_at(c.y + delta.y);
            gel.lanes[l].bands[b].t = t;
        }
        return Some(g);
    }
    let (g, from) = d
        .gels
        .iter()
        .enumerate()
        .rev()
        .find_map(|(k, g)| g.lane_label_at(p).map(|l| (k, l)))?;
    if delta.length() >= 5. {
        let gel = &mut d.gels[g];
        if m.ctrl || m.command {
            // Ctrl+drag of a lane label duplicates the lane (R5-6).
            gel.duplicate_lane_to(from, q.x);
        } else {
            let to = gel.lane_at(q.x);
            gel.move_lane(from, to)
        }
    }
    Some(g)
}
/// Gel tool Alt+drag (R5-6): on a marker (size) label it moves the label
/// only; elsewhere on a gel it shifts the lane under the press sideways.
/// None for a click or a press outside every gel.
pub fn alt_drag(d: &mut Doc, p: V, q: V) -> Option<usize> {
    let delta = q - p;
    if delta.length() < 5. {
        return None;
    }
    if let Some((g, l, b)) = d
        .gels
        .iter()
        .enumerate()
        .rev()
        .find_map(|(k, g)| g.size_label_at(p).map(|(l, b)| (k, l, b)))
    {
        d.gels[g].move_size_label(l, b, delta);
        return Some(g);
    }
    let g = d.gel_at(p)?;
    let gel = &mut d.gels[g];
    let lane = gel.lane_at(p.x);
    gel.adjust_lane(lane, delta.x);
    Some(g)
}
/// Select-tool drag on a gel: band and label edits, or moving the gel.
pub fn select_drag(ed: &Editor, d: &mut Doc, p: V, q: V) -> bool {
    if edit_item(d, ed.frame.mods, p, q).is_some() {
        return true;
    }
    if let Some(g) = d.gel_at(p) {
        if (q - p).length() >= 5. {
            d.gels[g].translate(q - p)
        }
        return true;
    }
    false
}
/// Gel tool gesture: Alt+click in a lane adds a band there; Alt+drag moves a
/// marker label or shifts a lane ([`alt_drag`]); drags on a band
/// or lane label edit it; other clicks place a 4-lane gel (ladder plus three
/// lanes) and drags fill the rectangle with one lane per [`LANE_WIDTH`].
pub fn tool_gesture(ed: &Editor, d: &mut Doc, p: V, q: V, alt: bool) -> Option<usize> {
    let delta = q - p;
    let click = delta.length() < 5.;
    if alt && !click {
        if let Some(g) = alt_drag(d, p, q) {
            return Some(g);
        }
    }
    if click && alt {
        if let Some(g) = d.gel_at(p) {
            let gel = &mut d.gels[g];
            let lane = gel.lane_at(p.x);
            let t = gel.t_at(p.y);
            gel.add_band(lane, t);
            return Some(g);
        }
    }
    if let Some(g) = edit_item(d, ed.frame.mods, p, q) {
        return Some(g);
    }
    if click {
        if d.gel_at(p).is_some() {
            return None;
        }
        d.gels.push(Gel::new(p, 4));
        return Some(d.gels.len() - 1);
    }
    let lo = p.min(q);
    let size = delta.abs();
    let lanes = ((size.x / LANE_WIDTH).round() as usize).clamp(1, 64);
    let mut g = Gel::new(lo, lanes);
    g.size = vec2(size.x.clamp(20., 5000.), size.y.clamp(MIN_TOOL_HEIGHT, 5000.));
    let room = g.size.y - 10.;
    g.well = g.well.min(room * 0.3);
    g.bottom = g.bottom.min(room * 0.3);
    d.gels.push(g);
    Some(d.gels.len() - 1)
}
impl Editor {
    /// Inserts a gel beside the drawing (menu command).
    pub fn insert_gel(&mut self, lanes: usize) {
        let mut d = self.doc.clone();
        let mut g = Gel::new(V::ZERO, lanes);
        let empty = d.atoms.is_empty()
            && d.notes.is_empty()
            && d.figures.is_empty()
            && d.arrows.is_empty()
            && d.plates.is_empty()
            && d.gels.is_empty();
        g.p = if empty {
            -g.size * 0.5
        } else {
            let (lo, hi) = d.drawing_bounds();
            vec2(hi.x + 80., (lo.y + hi.y) * 0.5 - g.size.y * 0.5)
        };
        d.gels.push(g);
        self.selection = Selection::default();
        self.tool = crate::editor::Tool::Select;
        self.fit = true;
        self.cmds.action = Some("Gel Plate".into());
        self.change(d)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::editor::Tool;
    #[test]
    fn add_bands_on_mass_scale_is_log_linear_and_survives_reload() {
        let mut e = Editor::default();
        e.insert_gel(3);
        let g = &e.doc.gels[0];
        assert_eq!(g.units, Units::Mass);
        assert_eq!(g.range(), (10., 1e6));
        // Lane 0 is the ladder with sizes shown.
        assert_eq!(g.lanes[0].bands.len(), 6);
        assert!(g.lanes[0].bands.iter().all(|b| b.show_size));
        let at = vec2(g.lane_x(1), g.y_for(0.5));
        assert_eq!(e.add_bands_at(at, "10 50 100"), Ok(3));
        let g = &e.doc.gels[0];
        let ys: Vec<f32> = g.lanes[1].bands.iter().map(|b| g.y_for(b.t)).collect();
        let logs = [10f32.log10(), 50f32.log10(), 100f32.log10()];
        // Distance is linear in log(mass): equal slope between every pair.
        let s1 = (ys[1] - ys[0]) / (logs[1] - logs[0]);
        let s2 = (ys[2] - ys[1]) / (logs[2] - logs[1]);
        assert!((s1 - s2).abs() < 1e-2, "{s1} {s2}");
        assert!(s1 < 0., "larger molecules run less far");
        assert!((ys[0] - g.run_bottom()).abs() < 1e-3, "10 sits at the end of the run");
        for (b, v) in g.lanes[1].bands.iter().zip([10., 50., 100.]) {
            assert_eq!(fmt_value(g.value_of(b.t)), fmt_value(v));
        }
        assert!(e.add_bands_at(at, "5").is_err(), "outside the range");
        assert!(e.add_bands_at(at, "abc").is_err());
        // .bond, CDXML and CDX keep the bands.
        let json = serde_json::to_string(&e.doc).unwrap();
        let back = Doc::parse(&json, "bond").unwrap();
        assert_eq!(back.gels, e.doc.gels);
        for back in [
            Doc::parse(&e.doc.cdxml(), "cdxml").unwrap(),
            Doc::from_cdx(&e.doc.to_cdx().unwrap()).unwrap(),
        ] {
            assert_eq!(back.gels.len(), 1);
            let (a, b) = (&e.doc.gels[0], &back.gels[0]);
            assert_eq!(a.lanes.len(), b.lanes.len());
            for (la, lb) in a.lanes.iter().zip(&b.lanes) {
                assert_eq!(la.label, lb.label);
                assert_eq!(la.bands.len(), lb.bands.len());
                for (x, y) in la.bands.iter().zip(&lb.bands) {
                    assert!((x.t - y.t).abs() < 1e-5);
                    assert_eq!((x.style, x.color, x.show_size), (y.style, y.color, y.show_size));
                }
            }
            assert_eq!(a.mass_range, b.mass_range);
            // The page origin may move; the size and margins are kept.
            assert!((a.size - b.size).length() < 0.01);
            assert!((a.well - b.well).abs() < 0.01 && (a.bottom - b.bottom).abs() < 0.01);
        }
    }
    #[test]
    fn units_range_and_size() {
        let mut g = Gel::new(V::ZERO, 2);
        g.units = Units::LogMass;
        assert_eq!(g.range(), (1., 6.));
        assert!((g.t_of(3.).unwrap() - 0.6).abs() < 1e-5);
        g.units = Units::Distance;
        assert_eq!(g.range(), (0., 1.));
        assert!((g.value_of(0.25) - 0.25).abs() < 1e-6);
        assert!(g.set_range(1., 0.).is_err());
        g.units = Units::Mass;
        // A band at 1000 keeps its size when the range changes.
        g.add_band(1, g.t_of(1000.).unwrap());
        g.set_range(100., 1e4).unwrap();
        assert!((g.mass(g.lanes[1].bands[0].t) - 1000.).abs() < 0.5);
        assert!((g.lanes[1].bands[0].t - 0.5).abs() < 1e-4);
        assert!(g.set_range(0., 10.).is_err());
        assert!(g.valid());
        let marks = g.marks().len();
        g.show_scale = false;
        assert!(g.marks().len() < marks);
    }
    #[test]
    fn gel_tool_gestures() {
        let mut e = Editor {
            tool: Tool::Gel,
            ..Default::default()
        };
        let (d, _) = e.gesture(Tool::Gel, vec2(0., 0.), vec2(160., 220.), false);
        e.change(d);
        assert_eq!(e.doc.gels.len(), 1);
        assert_eq!(e.doc.gels[0].lanes.len(), 4);
        assert_eq!(e.menu_text(crate::commands::Cmd::Undo), "Undo Gel Plate");
        let g = e.doc.gels[0].clone();
        // Alt+click in lane 2 adds a band there.
        let p = vec2(g.lane_x(2), g.y_for(0.4));
        let (d, _) = e.gesture(Tool::Gel, p, p, true);
        e.change(d);
        assert_eq!(e.doc.gels[0].lanes[2].bands.len(), 1);
        // A plain click inside the gel changes nothing.
        let (d, _) = e.gesture(Tool::Gel, p + vec2(0., 30.), p + vec2(0., 30.), false);
        assert_eq!(d, e.doc);
        // Drag moves the band; Ctrl+drag duplicates it.
        let (d, _) = e.select_drag(p, p + vec2(0., 20.), false);
        assert!(d.gels[0].lanes[2].bands[0].t > 0.4);
        e.frame.mods = Modifiers::COMMAND;
        let (d, _) = e.select_drag(p, p + vec2(0., 40.), false);
        assert_eq!(d.gels[0].lanes[2].bands.len(), 2);
        e.frame.mods = Modifiers::SHIFT;
        let (d, _) = e.select_drag(p + vec2(5., 1.), p + vec2(9., 4.), false);
        let b = &d.gels[0].lanes[2].bands[0];
        assert!(b.width > 0.7 && b.height > 4.);
        e.frame.mods = Modifiers::NONE;
        // Dragging the label of lane 2 onto lane 0 reorders lanes.
        let label = vec2(g.lane_x(2), g.p.y - 10.);
        let (d, _) = e.select_drag(label, vec2(g.lane_x(0), g.p.y - 10.), false);
        assert_eq!(d.gels[0].lanes[0].bands.len(), 1);
        assert_eq!(d.gels[0].lanes[0].label, "2");
        // The eraser removes the band, then the gel.
        let (d, _) = e.gesture(Tool::Erase, p, p, false);
        assert!(d.gels[0].lanes[2].bands.is_empty());
        e.change(d);
        let (d, _) = e.gesture(Tool::Erase, p, p, false);
        assert!(d.gels.is_empty());
    }
}
