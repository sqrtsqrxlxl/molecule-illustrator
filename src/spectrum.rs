//! Spectrum objects (R6-6): a JCAMP-DX spectrum (`crate::jcamp`) drawn as a
//! scalable figure with an x axis, an optional y axis, a title and peak
//! labels, written to CDXML as `<spectrum>`.
//!
//! A spectrum is a rectangle [`Figure`] that carries a [`Spectrum`], so it
//! selects, moves, resizes, copies, groups, stacks and undoes like any
//! other shape. The pen colour and width draw the trace. Inside the frame
//! the layout is, from the top: the title, the peak-label row with its
//! leader lines, the plot, the x axis with ticks and its label. The y axis
//! (optional) sits on the left.
//!
//! The axes, the displayed x and y ranges, the title, the peak labels and
//! the peak threshold are edited in the Spectrum bar that appears under
//! the Illustration bar while one spectrum is selected.
//!
//! Peak assignment: with the Peak Assignment tool, click a peak and then an
//! atom (or drag from one to the other) to link them; doing it again
//! removes the link. Hovering a peak rings its atoms, hovering an atom
//! marks its peaks. Links are kept with the atom indices and follow edits
//! (`atom_removed`, `remap`).
use crate::{
    editor::Editor,
    figures::{Figure, FigureKind, Pen},
    model::Doc,
    render::{Mark, BLUE},
};
use eframe::egui::*;
use serde::{Deserialize, Serialize};
use std::cell::Cell;
type V = Vec2;

/// Most peaks a spectrum keeps.
pub const MAX_PEAKS: usize = 128;
/// Most data points a spectrum keeps.
pub const MAX_POINTS: usize = crate::jcamp::MAX_POINTS;
const INK: [u8; 3] = [24, 36, 54];

/// Kind of spectrum (CDXML `Class`).
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq, Serialize, Deserialize)]
pub enum Class {
    #[default]
    Unknown,
    Chromatogram,
    Infrared,
    UVVis,
    XRayDiffraction,
    MassSpectrum,
    Nmr,
    Raman,
    Fluorescence,
    Atomic,
}
/// CDXML names and CDX values of [`Class`], in declaration order.
pub const CLASS_NAMES: &[(&str, i32)] = &[
    ("Unknown", 0),
    ("Chromatogram", 1),
    ("Infrared", 2),
    ("UVVis", 3),
    ("XRayDiffraction", 4),
    ("MassSpectrum", 5),
    ("NMR", 6),
    ("Raman", 7),
    ("Fluorescence", 8),
    ("Atomic", 9),
];
impl Class {
    pub const ALL: [Self; 10] = [
        Self::Unknown,
        Self::Chromatogram,
        Self::Infrared,
        Self::UVVis,
        Self::XRayDiffraction,
        Self::MassSpectrum,
        Self::Nmr,
        Self::Raman,
        Self::Fluorescence,
        Self::Atomic,
    ];
    pub fn key(self) -> &'static str {
        CLASS_NAMES[self as usize].0
    }
    fn from_key(s: &str) -> Self {
        Self::ALL.into_iter().find(|c| c.key().eq_ignore_ascii_case(s)).unwrap_or_default()
    }
    pub fn name(self) -> &'static str {
        match self {
            Self::Unknown => "Other",
            Self::Chromatogram => "Chromatogram",
            Self::Infrared => "IR",
            Self::UVVis => "UV-Vis",
            Self::XRayDiffraction => "X-ray diffraction",
            Self::MassSpectrum => "Mass spectrum",
            Self::Nmr => "NMR",
            Self::Raman => "Raman",
            Self::Fluorescence => "Fluorescence",
            Self::Atomic => "Atomic",
        }
    }
}
/// CDXML `XType` names and CDX values.
pub const XTYPE_NAMES: &[(&str, i32)] = &[
    ("Unknown", 0),
    ("Wavenumbers", 1),
    ("Microns", 2),
    ("Hertz", 3),
    ("MassUnits", 4),
    ("PartsPerMillion", 5),
    ("Other", 6),
];
/// CDXML `YType` names and CDX values.
pub const YTYPE_NAMES: &[(&str, i32)] = &[
    ("Unknown", 0),
    ("Absorbance", 1),
    ("Transmittance", 2),
    ("PercentTransmittance", 3),
    ("Other", 4),
    ("ArbitraryUnits", 5),
];

/// A labelled peak.
#[derive(Clone, Debug, Default, PartialEq, Serialize, Deserialize)]
#[serde(default)]
pub struct Peak {
    /// Position on the x axis, in data units.
    pub x: f64,
    /// Label text; empty shows the position.
    pub label: String,
    /// Kept in the list but not drawn.
    pub hidden: bool,
    /// Assigned atoms (indices into `Doc::atoms`).
    pub atoms: Vec<usize>,
}

#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(default)]
pub struct Spectrum {
    pub class: Class,
    /// CDXML `XType` / `YType` names (kept for writing back).
    pub x_type: String,
    pub y_type: String,
    pub title: String,
    pub x_label: String,
    pub y_label: String,
    /// Evenly spaced data: x of the first point, step and ordinates.
    pub x_first: f64,
    pub x_step: f64,
    pub ys: Vec<f64>,
    /// Unevenly spaced data or sticks, (x, y); used when not empty.
    pub points: Vec<[f64; 2]>,
    /// Draw `points` as sticks (a peak table, a mass spectrum).
    pub sticks: bool,
    /// x at the left and at the right edge of the plot (left > right for
    /// a reversed axis such as ppm or wavenumbers).
    pub view: [f64; 2],
    /// Fixed y range; `None` fits the data in view.
    pub y_view: Option<[f64; 2]>,
    pub show_x_axis: bool,
    pub show_y_axis: bool,
    pub show_title: bool,
    /// Peaks point down (transmittance).
    pub inverted: bool,
    /// Peak finding threshold, a fraction of the intensity range.
    pub threshold: f32,
    /// Decimals of automatic peak labels.
    pub decimals: u8,
    pub peaks: Vec<Peak>,
    /// Integrated regions (R7-6, `crate::spectrum_ext`).
    #[serde(default)]
    pub integrals: Vec<crate::spectrum_ext::Integral>,
    /// Displayed value per unit of area; `None` makes the smallest
    /// integral 1.
    #[serde(default)]
    pub integral_scale: Option<f64>,
    /// Other traces drawn on the same axes (R7-6).
    #[serde(default)]
    pub overlays: Vec<crate::spectrum_ext::Overlay>,
    /// The last Mass Spec Analysis (R7-6, `crate::ms_analysis`).
    #[serde(default)]
    pub ms: crate::ms_analysis::MsResult,
    /// Baseline points (x values) placed with the Baseline tool or the
    /// Spectrum bar (R13-8, `crate::spectrum_edit`).
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub baseline: Vec<f64>,
    /// The intensity matrix of a 2D spectrum, drawn as contours (R13-8,
    /// `crate::spectrum2d`); the trace data is then its F2 projection.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub matrix: Option<Box<crate::spectrum2d::Matrix>>,
}
impl Default for Spectrum {
    fn default() -> Self {
        Self {
            class: Class::Unknown,
            x_type: String::new(),
            y_type: String::new(),
            title: String::new(),
            x_label: String::new(),
            y_label: String::new(),
            x_first: 0.,
            x_step: 1.,
            ys: vec![],
            points: vec![],
            sticks: false,
            view: [0., 1.],
            y_view: None,
            show_x_axis: true,
            show_y_axis: false,
            show_title: true,
            inverted: false,
            threshold: 0.05,
            decimals: 2,
            peaks: vec![],
            integrals: vec![],
            integral_scale: None,
            overlays: vec![],
            ms: Default::default(),
            baseline: vec![],
            matrix: None,
        }
    }
}

/// Numbers with `d` decimals, no "-0".
pub fn fmt(v: f64, d: usize) -> String {
    let s = format!("{v:.d$}");
    if s.trim_start_matches('-').chars().all(|c| c == '0' || c == '.') {
        s.trim_start_matches('-').to_string()
    } else {
        s
    }
}
/// 1, 2 or 5 times a power of ten, at least `raw`.
pub(crate) fn nice(raw: f64) -> f64 {
    if !(raw.is_finite() && raw > 0.) {
        return 1.;
    }
    let e = 10f64.powf(raw.log10().floor());
    for m in [1., 2., 5., 10.] {
        if m * e >= raw {
            return m * e;
        }
    }
    10. * e
}

impl Spectrum {
    /// A spectrum from a JCAMP-DX reading: kind, axis labels, reading
    /// direction and the first peak list.
    pub fn from_jcamp(j: &crate::jcamp::Jcamp) -> Self {
        use crate::jcamp::Data;
        let t = &j.data_type;
        let class = if t.contains("NMR") {
            Class::Nmr
        } else if t.contains("INFRARED") || t.contains("IR SPECTRUM") || (j.x_units == "1/CM" && !t.contains("RAMAN")) {
            Class::Infrared
        } else if t.contains("RAMAN") {
            Class::Raman
        } else if t.contains("MASS") || j.x_units == "M/Z" {
            Class::MassSpectrum
        } else if t.contains("UV") || t.contains("VIS") {
            Class::UVVis
        } else if t.contains("CHROMATOGRAM") {
            Class::Chromatogram
        } else if t.contains("FLUORESCENCE") {
            Class::Fluorescence
        } else if t.contains("DIFFRACTION") {
            Class::XRayDiffraction
        } else {
            Class::Unknown
        };
        let (x_type, x_label) = match j.x_units.as_str() {
            "PPM" => ("PartsPerMillion", "ppm".to_string()),
            "1/CM" => ("Wavenumbers", "cm-1".to_string()),
            "HZ" => ("Hertz", "Hz".to_string()),
            "M/Z" => ("MassUnits", "m/z".to_string()),
            "MICROMETERS" => ("Microns", "µm".to_string()),
            "NANOMETERS" => ("Other", "nm".to_string()),
            "" => ("Unknown", String::new()),
            u => ("Other", u.to_lowercase()),
        };
        let y_up = j.y_units.as_str();
        let (y_type, y_label) = match y_up {
            "ABSORBANCE" => ("Absorbance", "Absorbance"),
            "TRANSMITTANCE" => ("Transmittance", "Transmittance"),
            "%T" | "PERCENT TRANSMITTANCE" => ("PercentTransmittance", "%T"),
            "ARBITRARY UNITS" | "" => ("ArbitraryUnits", ""),
            "RELATIVE ABUNDANCE" => ("Other", "Relative abundance"),
            _ => ("Other", ""),
        };
        let mut s = Self {
            class,
            x_type: x_type.into(),
            y_type: y_type.into(),
            title: j.title.clone(),
            x_label,
            y_label: if y_label.is_empty() && !y_up.is_empty() && y_up != "ARBITRARY UNITS" {
                y_up.to_lowercase()
            } else {
                y_label.to_string()
            },
            ..Default::default()
        };
        match &j.data {
            Data::Even { first, step, ys } => {
                s.x_first = *first;
                s.x_step = *step;
                s.ys = ys.clone();
            }
            Data::Points(p) => s.points = p.clone(),
            Data::Sticks(p) => {
                s.points = p.clone();
                s.sticks = true
            }
        }
        s.finish(j.nucleus.contains("13"));
        s
    }
    /// Reading direction, label decimals, axes, view and peaks of freshly
    /// imported data (JCAMP-DX, SPC).
    pub fn finish(&mut self, carbon13: bool) {
        let s = self;
        let class = s.class;
        s.inverted = s.inverted || matches!(s.y_type.as_str(), "Transmittance" | "PercentTransmittance");
        s.decimals = match class {
            Class::Nmr if carbon13 => 1,
            Class::Nmr => 2,
            Class::Infrared | Class::Raman | Class::UVVis => 0,
            Class::MassSpectrum => {
                if s.xy().all(|(x, _)| (x - x.round()).abs() < 1e-6) {
                    0
                } else {
                    1
                }
            }
            _ => 2,
        };
        s.show_y_axis = matches!(class, Class::MassSpectrum | Class::UVVis | Class::Chromatogram);
        s.full_view();
        s.find_peaks();
    }
    pub fn count(&self) -> usize {
        if self.points.is_empty() {
            self.ys.len()
        } else {
            self.points.len()
        }
    }
    /// Every (x, y), in data order.
    pub fn xy(&self) -> Box<dyn Iterator<Item = (f64, f64)> + '_> {
        if self.points.is_empty() {
            Box::new(self.ys.iter().enumerate().map(|(i, &y)| (self.x_first + self.x_step * i as f64, y)))
        } else {
            Box::new(self.points.iter().map(|p| (p[0], p[1])))
        }
    }
    pub fn x_range(&self) -> (f64, f64) {
        self.xy()
            .fold((f64::INFINITY, f64::NEG_INFINITY), |(lo, hi), (x, _)| (lo.min(x), hi.max(x)))
    }
    /// x at the left edge is the larger value for NMR and IR.
    pub fn reversed_by_default(&self) -> bool {
        matches!(self.class, Class::Nmr | Class::Infrared | Class::Raman)
    }
    /// Shows the whole x range in the conventional direction.
    pub fn full_view(&mut self) {
        let (lo, hi) = self.x_range();
        let (lo, hi) = if self.sticks {
            // Room either side of the first and last stick.
            let pad = ((hi - lo) * 0.04).max(1.);
            ((lo - pad).max(if lo >= 0. { 0. } else { f64::MIN }), hi + pad)
        } else if hi > lo {
            (lo, hi)
        } else {
            (lo - 1., hi + 1.)
        };
        self.view = if self.reversed_by_default() { [hi, lo] } else { [lo, hi] };
    }
    pub fn valid(&self) -> bool {
        let fin = |v: f64| v.is_finite() && v.abs() < 1e300;
        self.count() >= 1
            && self.count() <= MAX_POINTS
            && fin(self.x_first)
            && fin(self.x_step)
            && self.ys.iter().all(|y| y.is_finite() || y.is_nan())
            && self.points.iter().all(|p| fin(p[0]) && fin(p[1]))
            && self.view.iter().all(|&v| fin(v))
            && self.view[0] != self.view[1]
            && self.y_view.is_none_or(|v| fin(v[0]) && fin(v[1]) && v[0] < v[1])
            && (0.0..=1.).contains(&self.threshold)
            && self.decimals <= 6
            && self.peaks.len() <= MAX_PEAKS
            && self.peaks.iter().all(|p| fin(p.x) && p.label.chars().count() <= 40 && p.atoms.len() <= 64)
            && [&self.title, &self.x_label, &self.y_label, &self.x_type, &self.y_type]
                .iter()
                .all(|t| t.chars().count() <= 200)
            && crate::spectrum_ext::valid(self)
            && crate::spectrum_edit::valid(self)
            && self.matrix.as_deref().is_none_or(crate::spectrum2d::Matrix::valid)
    }
    /// Data value nearest to `x`.
    pub fn value_at(&self, x: f64) -> f64 {
        if self.points.is_empty() {
            if self.ys.is_empty() || self.x_step == 0. {
                return 0.;
            }
            let i = ((x - self.x_first) / self.x_step).round().clamp(0., (self.ys.len() - 1) as f64) as usize;
            let y = self.ys[i];
            if y.is_finite() {
                y
            } else {
                0.
            }
        } else {
            self.points
                .iter()
                .min_by(|a, b| (a[0] - x).abs().total_cmp(&(b[0] - x).abs()))
                .map_or(0., |p| p[1])
        }
    }
    /// Signed intensity: larger is more of a peak.
    fn strength(&self, y: f64) -> f64 {
        if self.inverted {
            -y
        } else {
            y
        }
    }
    /// The extreme within ±1 % of the x range of `x` (or the nearest stick).
    pub fn snap(&self, x: f64) -> f64 {
        let (lo, hi) = self.x_range();
        let w = ((hi - lo) * 0.01).max(f64::EPSILON);
        let near = self.xy().filter(|(px, y)| (px - x).abs() <= w && y.is_finite());
        near.max_by(|a, b| self.strength(a.1).total_cmp(&self.strength(b.1)))
            .map_or(x, |p| p.0)
    }
    /// Positions of the peaks: local extremes standing out by at least the
    /// threshold, at most [`MAX_PEAKS`] (the tallest), in x order.
    pub fn detect(&self) -> Vec<f64> {
        let pts: Vec<(f64, f64)> = self.xy().filter(|p| p.1.is_finite()).collect();
        let v: Vec<f64> = pts.iter().map(|p| self.strength(p.1)).collect();
        let (lo, hi) = v.iter().fold((f64::INFINITY, f64::NEG_INFINITY), |(a, b), &y| (a.min(y), b.max(y)));
        let range = hi - lo;
        if range.is_nan() || range <= 0. {
            return vec![];
        }
        let floor = if self.sticks { lo.min(0.) } else { lo };
        let cut = floor + f64::from(self.threshold) * (hi - floor);
        let mut found: Vec<(f64, f64)> = if self.sticks {
            pts.iter().zip(&v).filter(|(_, &s)| s >= cut).map(|(p, &s)| (p.0, s)).collect()
        } else {
            let mut cands = vec![];
            let mut i = 1;
            while i + 1 < v.len() {
                if v[i] >= cut && v[i] > v[i - 1] && v[i] >= v[i + 1] {
                    // A flat top counts once, at its middle.
                    let mut j = i;
                    while j + 1 < v.len() && v[j + 1] == v[i] {
                        j += 1
                    }
                    if j + 1 < v.len() {
                        cands.push(((i + j) / 2, v[i]));
                    }
                    i = j + 1
                } else {
                    i += 1
                }
            }
            cands.sort_by(|a, b| b.1.total_cmp(&a.1));
            cands.truncate(4 * MAX_PEAKS);
            let need = 0.5 * f64::from(self.threshold) * range;
            cands
                .into_iter()
                .filter(|&(i, top)| {
                    let side = |it: &mut dyn Iterator<Item = usize>| {
                        let mut m = top;
                        for j in it {
                            if v[j] > top {
                                break;
                            }
                            m = m.min(v[j])
                        }
                        m
                    };
                    let left = side(&mut (0..i).rev());
                    let right = side(&mut (i + 1..v.len()));
                    top - left.max(right) >= need
                })
                .map(|(i, s)| (pts[i].0, s))
                .collect()
        };
        found.sort_by(|a, b| b.1.total_cmp(&a.1));
        found.truncate(MAX_PEAKS);
        let mut xs: Vec<f64> = found.into_iter().map(|f| f.0).collect();
        xs.sort_by(f64::total_cmp);
        xs
    }
    /// Finds the peaks again; a peak at the same place keeps its label and
    /// atoms.
    pub fn find_peaks(&mut self) {
        let old = std::mem::take(&mut self.peaks);
        let (lo, hi) = self.x_range();
        let tol = (if self.points.is_empty() { self.x_step.abs() * 2. } else { 0. }).max((hi - lo) * 1e-4);
        self.peaks = self
            .detect()
            .into_iter()
            .map(|x| match old.iter().find(|p| (p.x - x).abs() <= tol) {
                Some(p) => Peak { x, ..p.clone() },
                None => Peak { x, ..Default::default() },
            })
            .collect();
    }
    /// Adds a peak at the extreme nearest `x` (unless one is there).
    pub fn add_peak(&mut self, x: f64) -> Option<usize> {
        let x = self.snap(x);
        let (lo, hi) = self.x_range();
        if self.peaks.len() >= MAX_PEAKS || self.peaks.iter().any(|p| (p.x - x).abs() <= (hi - lo) * 1e-6) {
            return None;
        }
        self.peaks.push(Peak { x, ..Default::default() });
        self.peaks.sort_by(|a, b| a.x.total_cmp(&b.x));
        self.peaks.iter().position(|p| p.x == x)
    }
    pub fn label(&self, p: &Peak) -> String {
        if p.label.is_empty() {
            fmt(p.x, self.decimals as usize)
        } else {
            p.label.clone()
        }
    }
    /// Toggles the link between peak `k` and atom `a`; true when linked.
    pub fn toggle_link(&mut self, k: usize, a: usize) -> bool {
        let atoms = &mut self.peaks[k].atoms;
        match atoms.iter().position(|&x| x == a) {
            Some(i) => {
                atoms.remove(i);
                false
            }
            None => {
                atoms.push(a);
                atoms.sort_unstable();
                true
            }
        }
    }
}

// ------------------------------------------------------------ layout

const TICK: f32 = 12.;
const AXIS_LABEL: f32 = 13.;
const PEAK_LABEL: f32 = 11.;
const TITLE: f32 = 14.;
/// Default size of an imported spectrum, in drawing units.
pub const DEFAULT_SIZE: V = V::new(520., 280.);

/// Where everything of a spectrum figure goes, in the figure's local frame
/// (u to the right, v down, from the top-left corner).
pub struct Layout {
    origin: V,
    ux: V,
    uy: V,
    pub w: f32,
    pub left: f32,
    pub right: f32,
    pub top: f32,
    pub bottom: f32,
    pub(crate) x0: f64,
    pub(crate) x1: f64,
    pub(crate) y0: f64,
    pub(crate) y1: f64,
    /// Peak tips and label centres (local), for visible peaks: (index, tip, label).
    pub peaks: Vec<(usize, V, V, f32)>,
    label_row: f32,
    flip: bool,
}
impl Layout {
    pub fn world(&self, l: V) -> V {
        self.origin + self.ux * l.x + self.uy * l.y
    }
    pub fn local(&self, p: V) -> V {
        let d = p - self.origin;
        vec2(d.dot(self.ux), d.dot(self.uy))
    }
    pub fn u(&self, x: f64) -> f32 {
        self.left + ((x - self.x0) / (self.x1 - self.x0)) as f32 * (self.right - self.left)
    }
    pub fn v(&self, y: f64) -> f32 {
        let t = ((y - self.y0) / (self.y1 - self.y0)) as f32;
        (self.bottom - t * (self.bottom - self.top)).clamp(self.top, self.bottom)
    }
    /// Data x at local `u` (the inverse of [`Layout::u`]).
    pub fn x_at(&self, u: f32) -> f64 {
        self.x0 + f64::from((u - self.left) / (self.right - self.left).max(1e-3)) * (self.x1 - self.x0)
    }
}
fn text_width(s: &str, size: f32) -> f32 {
    s.chars().count() as f32 * size * 0.56 + 4.
}

pub fn layout(f: &Figure, s: &Spectrum) -> Layout {
    let c = f.corners();
    let (w, h) = (f.x.length() * 2., f.y.length() * 2.);
    let visible: Vec<usize> = (0..s.peaks.len())
        .filter(|&k| !s.peaks[k].hidden && {
            let (a, b) = (s.view[0].min(s.view[1]), s.view[0].max(s.view[1]));
            (a..=b).contains(&s.peaks[k].x)
        })
        .collect();
    let mut top = 6.;
    if s.show_title && !s.title.is_empty() {
        top += TITLE + 6.
    }
    let label_row;
    let mut bottom = h - if s.show_x_axis { 2. * TICK + 18. } else { 6. };
    if !visible.is_empty() && !s.inverted {
        label_row = top + PEAK_LABEL * 0.6;
        top += PEAK_LABEL + 26.
    } else if !visible.is_empty() {
        bottom -= PEAK_LABEL + 26.;
        label_row = bottom + 26. + PEAK_LABEL * 0.4;
    } else {
        label_row = top
    }
    let left = if s.show_y_axis { 58. } else { 8. };
    let right = w - 10.;
    // Very small frames squeeze the margins rather than invert the plot.
    let (top, bottom) = if bottom - top < 12. { (h * 0.3, h * 0.7) } else { (top, bottom) };
    let (left, right) = if right - left < 12. { (w * 0.1, w * 0.9) } else { (left, right) };
    let (x0, x1) = (s.view[0], s.view[1]);
    let (lo, hi) = (x0.min(x1), x0.max(x1));
    let (y0, y1) = match s.y_view {
        Some(v) => (v[0], v[1]),
        None => {
            let (mut a, b) = s
                .xy()
                .chain(crate::spectrum_ext::fit_points(s))
                .filter(|p| p.0 >= lo && p.0 <= hi && p.1.is_finite())
                .fold((f64::INFINITY, f64::NEG_INFINITY), |(a, b), p| (a.min(p.1), b.max(p.1)));
            if s.sticks {
                a = a.min(0.)
            }
            if !(a.is_finite() && b.is_finite()) {
                (0., 1.)
            } else if b - a <= 0. {
                (a - 1., b + 1.)
            } else {
                let pad = (b - a) * 0.05;
                if s.inverted {
                    (a - pad, b + if s.sticks { 0. } else { pad * 0.2 })
                } else {
                    (a - if s.sticks { 0. } else { pad * 0.2 }, b + pad)
                }
            }
        }
    };
    let mut l = Layout {
        origin: c[0],
        ux: f.x.normalized(),
        uy: f.y.normalized(),
        w,
        left,
        right,
        top,
        bottom,
        x0,
        x1,
        y0,
        y1,
        peaks: vec![],
        label_row,
        flip: s.inverted,
    };
    // Labels spread along their row so that none overlap.
    let mut items: Vec<(usize, f32, f32)> = visible
        .iter()
        .map(|&k| (k, l.u(s.peaks[k].x), text_width(&s.label(&s.peaks[k]), PEAK_LABEL)))
        .collect();
    items.sort_by(|a, b| a.1.total_cmp(&b.1));
    let mut pos: Vec<f32> = items.iter().map(|i| i.1).collect();
    for k in 1..pos.len() {
        let min = pos[k - 1] + (items[k - 1].2 + items[k].2) * 0.5;
        pos[k] = pos[k].max(min)
    }
    if let (Some(last), Some(it)) = (pos.last().copied(), items.last()) {
        let over = last + it.2 * 0.5 - w;
        if over > 0. {
            let n = pos.len();
            pos[n - 1] -= over;
            for k in (0..n - 1).rev() {
                let max = pos[k + 1] - (items[k].2 + items[k + 1].2) * 0.5;
                pos[k] = pos[k].min(max)
            }
        }
    }
    for ((k, u, wid), lu) in items.into_iter().zip(pos) {
        let tip = vec2(u, l.v(s.value_at(s.peaks[k].x)));
        l.peaks.push((k, tip, vec2(lu, label_row), wid))
    }
    l
}

/// Points of the trace within view, thinned to about two per drawing unit
/// (the extremes of each column are kept, so no peak is lost).
fn trace(s: &Spectrum, l: &Layout) -> Vec<Vec<V>> {
    trace_points(s.xy(), s.sticks, s.inverted, l)
}
/// [`trace`] of any (x, y) data drawn on the layout `l`.
pub(crate) fn trace_points(xy: impl Iterator<Item = (f64, f64)>, sticks: bool, inverted: bool, l: &Layout) -> Vec<Vec<V>> {
    let (lo, hi) = (l.x0.min(l.x1), l.x0.max(l.x1));
    let pts: Vec<(f64, f64)> = xy.filter(|p| p.0 >= lo && p.0 <= hi).collect();
    let mut runs = vec![];
    if sticks {
        let base = l.v(if inverted { l.y1.min(0f64.max(l.y0)) } else { 0f64.clamp(l.y0, l.y1) });
        for (x, y) in pts {
            if y.is_finite() {
                let u = l.u(x);
                runs.push(vec![vec2(u, base), vec2(u, l.v(y))])
            }
        }
        return runs;
    }
    let cols = ((l.right - l.left) * 2.).clamp(50., 4000.) as usize;
    let mut cur: Vec<V> = vec![];
    if pts.len() <= cols * 2 {
        for (x, y) in pts {
            if y.is_finite() {
                cur.push(vec2(l.u(x), l.v(y)))
            } else if cur.len() > 1 {
                runs.push(std::mem::take(&mut cur))
            } else {
                cur.clear()
            }
        }
    } else {
        let per = pts.len() as f64 / cols as f64;
        for c in 0..cols {
            let a = (c as f64 * per) as usize;
            let b = (((c + 1) as f64 * per) as usize).min(pts.len());
            let (mut mn, mut mx) = (None::<usize>, None::<usize>);
            for (j, p) in pts.iter().enumerate().take(b).skip(a) {
                let y = p.1;
                if !y.is_finite() {
                    continue;
                }
                if mn.is_none_or(|m| y < pts[m].1) {
                    mn = Some(j)
                }
                if mx.is_none_or(|m| y > pts[m].1) {
                    mx = Some(j)
                }
            }
            if let (Some(a), Some(b)) = (mn, mx) {
                // In data order, so the trace never doubles back.
                for j in [a.min(b), a.max(b)] {
                    cur.push(vec2(l.u(pts[j].0), l.v(pts[j].1)))
                }
            }
        }
    }
    if cur.len() > 1 {
        runs.push(cur)
    }
    runs
}

/// Drawing marks of a spectrum figure.
pub fn marks(f: &Figure, s: &Spectrum) -> Vec<Mark> {
    // A 2D spectrum is drawn as contours (R13-8).
    if let Some(m) = s.matrix.as_deref() {
        return crate::spectrum2d::marks(f, s, m);
    }
    let l = layout(f, s);
    let ink = Color32::from_rgb(INK[0], INK[1], INK[2]);
    let axis = Pen {
        width: 1.,
        rgb: INK,
        ..Default::default()
    };
    let thin = Pen { width: 0.6, rgb: [110, 118, 130], ..axis };
    let w = |x: f32, y: f32| l.world(vec2(x, y));
    let mut out = vec![];
    let trace_pen = Pen {
        filled: false,
        dashed: false,
        doubled: false,
        closed: false,
        start: crate::figures::Tip::None,
        end: crate::figures::Tip::None,
        outline: true,
        ..f.pen
    };
    for run in trace(s, &l) {
        out.push(Mark::Path(run.into_iter().map(|p| l.world(p)).collect(), trace_pen))
    }
    // Overlaid traces, integrals and the legend (R7-6).
    crate::spectrum_ext::marks(f, s, &l, &mut out);
    if s.show_title && !s.title.is_empty() {
        out.push(Mark::Text(w(l.w * 0.5, 6. + TITLE * 0.5), s.title.clone(), TITLE, ink))
    }
    let tick_text = |step: f64| (-step.log10().floor()).clamp(0., 6.) as usize;
    if s.show_x_axis {
        let y = l.bottom + 3.;
        out.push(Mark::Path(vec![w(l.left, y), w(l.right, y)], axis));
        let span = (l.x1 - l.x0).abs();
        let step = nice(span / f64::from(((l.right - l.left) / 64.).max(1.)));
        let (lo, hi) = (l.x0.min(l.x1), l.x0.max(l.x1));
        let mut t = (lo / step).ceil() * step;
        let mut n = 0;
        while t <= hi + step * 1e-9 && n < 200 {
            let u = l.u(t);
            out.push(Mark::Path(vec![w(u, y), w(u, y + 4.)], axis));
            out.push(Mark::Text(w(u, y + 5. + TICK * 0.6), fmt(t, tick_text(step)), TICK, ink));
            t += step;
            n += 1
        }
        if !s.x_label.is_empty() {
            out.push(Mark::Text(
                w((l.left + l.right) * 0.5, y + 8. + TICK + AXIS_LABEL * 0.6),
                s.x_label.clone(),
                AXIS_LABEL,
                ink,
            ))
        }
    }
    if s.show_y_axis {
        let x = l.left - 3.;
        out.push(Mark::Path(vec![w(x, l.top), w(x, l.bottom)], axis));
        let step = nice((l.y1 - l.y0).abs() / f64::from(((l.bottom - l.top) / 36.).max(1.)));
        let mut t = (l.y0 / step).ceil() * step;
        let mut n = 0;
        while t <= l.y1 + step * 1e-9 && n < 100 {
            let v = l.v(t);
            out.push(Mark::Path(vec![w(x - 4., v), w(x, v)], axis));
            let label = fmt(t, tick_text(step));
            let tw = text_width(&label, TICK);
            out.push(Mark::Text(w(x - 6. - tw * 0.5, v), label, TICK, ink));
            t += step;
            n += 1
        }
        if !s.y_label.is_empty() {
            let tw = text_width(&s.y_label, AXIS_LABEL);
            out.push(Mark::Text(
                w((x + tw * 0.5 - 30.).max(tw * 0.5 + 2.), l.top - AXIS_LABEL * 0.9),
                s.y_label.clone(),
                AXIS_LABEL,
                ink,
            ))
        }
    }
    // Peak labels with leader lines to the peak tips.
    for &(k, tip, label, _) in &l.peaks {
        let text = s.label(&s.peaks[k]);
        out.push(Mark::Text(l.world(label), text, PEAK_LABEL, ink));
        let path = if l.flip {
            let y0 = l.label_row - PEAK_LABEL * 0.6;
            vec![vec2(label.x, y0), vec2(label.x, y0 - 5.), vec2(tip.x, y0 - 14.), vec2(tip.x, (tip.y + 3.).min(y0 - 14.))]
        } else {
            let y0 = l.label_row + PEAK_LABEL * 0.6;
            vec![vec2(label.x, y0), vec2(label.x, y0 + 5.), vec2(tip.x, y0 + 14.), vec2(tip.x, (tip.y - 3.).max(y0 + 14.))]
        };
        out.push(Mark::Path(path.into_iter().map(|p| l.world(p)).collect(), thin))
    }
    out
}

/// The peak of spectrum figure `f` at `p` (its label or its tip).
pub fn peak_at(f: &Figure, p: V) -> Option<usize> {
    let s = f.spectrum.as_deref()?;
    let l = layout(f, s);
    let q = l.local(p);
    l.peaks
        .iter()
        .filter(|(_, tip, label, wid)| {
            ((q.x - label.x).abs() <= wid * 0.5 && (q.y - label.y).abs() <= PEAK_LABEL * 0.7)
                || (q - *tip).length() <= 7.
        })
        .min_by(|a, b| (q - a.1).length().total_cmp(&(q - b.1).length()))
        .map(|t| t.0)
}
/// (figure, peak) under `p`, the topmost figure first.
pub fn find_peak(d: &Doc, p: V) -> Option<(usize, usize)> {
    (0..d.figures.len()).rev().find_map(|i| peak_at(&d.figures[i], p).map(|k| (i, k)))
}
/// World position of the tip of peak `k` of figure `f`.
pub fn tip(f: &Figure, k: usize) -> Option<V> {
    let s = f.spectrum.as_deref()?;
    let l = layout(f, s);
    let local = match l.peaks.iter().find(|t| t.0 == k) {
        Some(t) => t.1,
        None => {
            let x = s.peaks.get(k)?.x;
            vec2(l.u(x), l.v(s.value_at(x)))
        }
    };
    Some(l.world(local))
}

// ------------------------------------------------------------ document

/// The figure of an imported spectrum, its top-left corner at `at`.
pub fn figure(s: Spectrum, at: V) -> Figure {
    let pen = Pen {
        width: 1.2,
        rgb: INK,
        ..Default::default()
    };
    let mut f = Figure::new(FigureKind::Rectangle, at, at + DEFAULT_SIZE, pen);
    f.spectrum = Some(Box::new(s));
    f
}
/// A document holding the spectrum of a JCAMP-DX file.
pub fn doc_from_jcamp(text: &str) -> crate::files::Result<Doc> {
    let s = if crate::spectrum2d::is_2d(text) {
        // A 2D spectrum (R13-8): a square-ish frame for the contour plot.
        crate::spectrum2d::from_jcamp(text)?
    } else {
        Spectrum::from_jcamp(&crate::jcamp::parse(text)?)
    };
    let mut d = crate::docstyle::new_doc();
    let two_d = s.matrix.is_some();
    let mut f = figure(s, V::ZERO);
    if two_d {
        let spectrum = f.spectrum.take();
        f = Figure::new(FigureKind::Rectangle, V::ZERO, SIZE_2D, f.pen);
        f.spectrum = spectrum;
    }
    d.figures.push(f);
    Ok(d)
}
/// Default size of an imported 2D spectrum, in drawing units.
pub const SIZE_2D: V = V::new(380., 340.);
/// "Spectrum: title · 1024 points · 6 peaks" for the open status.
pub fn summary(d: &Doc) -> Option<String> {
    let s = d.figures.iter().find_map(|f| f.spectrum.as_deref())?;
    let name = if s.title.is_empty() { s.class.name().to_string() } else { s.title.clone() };
    Some(format!("Spectrum: {name} · {} points · {} peaks", s.count(), s.peaks.len()))
}

/// Atom `i` was removed: links to it go, later atoms move down.
pub fn atom_removed(d: &mut Doc, i: usize) {
    for f in &mut d.figures {
        if let Some(s) = f.spectrum.as_deref_mut() {
            for p in &mut s.peaks {
                p.atoms.retain(|&a| a != i);
                for a in &mut p.atoms {
                    *a -= usize::from(*a > i)
                }
            }
        }
    }
}
/// Renumbers the links of copied figures through `f` (`None` drops a link).
pub fn remap(figures: &mut [Figure], f: impl Fn(usize) -> Option<usize>) {
    for fig in figures {
        if let Some(s) = fig.spectrum.as_deref_mut() {
            for p in &mut s.peaks {
                p.atoms = p.atoms.iter().filter_map(|&a| f(a)).collect();
            }
        }
    }
}
/// Drops links to atoms that do not exist.
pub fn prune(d: &mut Doc) {
    let n = d.atoms.len();
    for f in &mut d.figures {
        if let Some(s) = f.spectrum.as_deref_mut() {
            for p in &mut s.peaks {
                if p.atoms.iter().any(|&a| a >= n) {
                    p.atoms.retain(|&a| a < n)
                }
            }
        }
    }
}

// ------------------------------------------------------------ CDXML

fn num(v: f64) -> String {
    let s = format!("{v}");
    if s == "-0" {
        "0".into()
    } else {
        s
    }
}
/// An evenly spaced copy of uneven data or sticks for readers that only
/// know `XLow`/`XSpacing` data (sticks fall into their nearest column).
fn resampled(s: &Spectrum) -> (f64, f64, Vec<f64>) {
    if s.points.is_empty() {
        return (s.x_first, s.x_step, s.ys.clone());
    }
    let (lo, hi) = s.x_range();
    let n = if s.sticks { (((hi - lo) * 10.).round() as usize).saturating_add(1).clamp(2, 32768) } else { s.points.len().clamp(2, 32768) };
    let step = if hi > lo { (hi - lo) / (n - 1) as f64 } else { 1. };
    let mut ys = vec![0f64; n];
    if s.sticks {
        for p in &s.points {
            let i = (((p[0] - lo) / step).round().max(0.) as usize).min(n - 1);
            if p[1].abs() > ys[i].abs() {
                ys[i] = p[1]
            }
        }
    } else {
        let mut pts = s.points.clone();
        pts.sort_by(|a, b| a[0].total_cmp(&b[0]));
        let mut j = 0;
        for (i, y) in ys.iter_mut().enumerate() {
            let x = lo + step * i as f64;
            while j + 2 < pts.len() && pts[j + 1][0] < x {
                j += 1
            }
            let (a, b) = (pts[j], pts[(j + 1).min(pts.len() - 1)]);
            *y = if b[0] > a[0] { a[1] + (b[1] - a[1]) * (x - a[0]) / (b[0] - a[0]) } else { a[1] };
        }
    }
    (lo, step, ys)
}
/// The `<spectrum>` element of a spectrum figure: ChemDraw's attributes
/// and data, plus Bondpaper's view, labels and assignments (atom ids are
/// written as the CDXML writer numbers atoms, index + 2).
pub fn to_cdxml(s: &Spectrum, id: usize, lo: V, hi: V, color: usize, width: f32) -> String {
    use crate::files::escape;
    let (xlow, step, ys) = resampled(s);
    let mut x = format!(
        r#"<spectrum id="{id}" BoundingBox="{:.4} {:.4} {:.4} {:.4}" Class="{}" XType="{}" YType="{}" XAxisLabel="{}" YAxisLabel="{}" XLow="{}" XSpacing="{}" color="{color}" LineWidth="{:.4}""#,
        lo.x,
        lo.y,
        hi.x,
        hi.y,
        s.class.key(),
        escape(if s.x_type.is_empty() { "Unknown" } else { &s.x_type }),
        escape(if s.y_type.is_empty() { "Unknown" } else { &s.y_type }),
        escape(&s.x_label),
        escape(&s.y_label),
        num(xlow),
        num(step),
        width
    );
    if !s.title.is_empty() {
        x += &format!(r#" BondpaperTitle="{}""#, escape(&s.title))
    }
    x += &format!(
        r#" BondpaperView="{} {}" BondpaperShow="{}{}{}{}" BondpaperThreshold="{}" BondpaperDecimals="{}""#,
        num(s.view[0]),
        num(s.view[1]),
        if s.show_x_axis { "x" } else { "" },
        if s.show_y_axis { "y" } else { "" },
        if s.show_title { "t" } else { "" },
        if s.inverted { "i" } else { "" },
        s.threshold,
        s.decimals
    );
    if let Some(v) = s.y_view {
        x += &format!(r#" BondpaperYView="{} {}""#, num(v[0]), num(v[1]))
    }
    if !s.points.is_empty() {
        let pts: Vec<String> = s.points.iter().map(|p| format!("{},{}", num(p[0]), num(p[1]))).collect();
        x += &format!(r#" BondpaperPoints="{}" BondpaperSticks="{}""#, pts.join(" "), if s.sticks { "yes" } else { "no" })
    }
    if !s.peaks.is_empty() {
        let ids: Vec<Peak> = s
            .peaks
            .iter()
            .map(|p| Peak { atoms: p.atoms.iter().map(|a| a + 2).collect(), ..p.clone() })
            .collect();
        x += &format!(r#" BondpaperPeaks="{}""#, escape(&serde_json::to_string(&ids).unwrap_or_default()))
    }
    x += &crate::spectrum_ext::cdxml_attrs(s);
    let data: Vec<String> = ys.iter().map(|&y| if y.is_finite() { num(y) } else { "0".into() }).collect();
    x + ">" + &data.join(" ") + "</spectrum>"
}
fn floats(s: &str) -> Option<Vec<f64>> {
    s.split_whitespace().map(|v| v.parse::<f64>().ok().filter(|x| x.is_finite())).collect()
}
/// A spectrum figure from a CDXML `<spectrum>` (ChemDraw's or ours). Peak
/// atoms hold CDXML ids until [`read_links`] resolves them.
pub fn from_cdxml(n: roxmltree::Node, scale: f32, colors: &[[u8; 3]]) -> Option<Figure> {
    let bb = floats(n.attribute("BoundingBox")?)?;
    if bb.len() != 4 {
        return None;
    }
    let a = vec2(bb[0].min(bb[2]) as f32, bb[1].min(bb[3]) as f32) * scale;
    let b = vec2(bb[0].max(bb[2]) as f32, bb[1].max(bb[3]) as f32) * scale;
    let b = b.max(a + V::splat(40.));
    let attr = |k: &str| n.attribute(k).unwrap_or("").to_string();
    let mut s = Spectrum {
        class: Class::from_key(&attr("Class")),
        x_type: attr("XType"),
        y_type: attr("YType"),
        x_label: attr("XAxisLabel"),
        y_label: attr("YAxisLabel"),
        title: attr("BondpaperTitle"),
        ..Default::default()
    };
    let text: String = n.children().filter(|c| c.is_text()).filter_map(|c| c.text()).collect();
    s.ys = text
        .split_whitespace()
        .take(MAX_POINTS + 1)
        .map(|v| v.parse::<f64>().ok().filter(|y| y.is_finite()).unwrap_or(f64::NAN))
        .collect();
    let f = |k: &str| n.attribute(k).and_then(|v| v.trim().parse::<f64>().ok()).filter(|v| v.is_finite());
    // ChemDraw may store the values offset and scaled.
    if let (Some(k), low) = (f("YScale").filter(|k| *k != 0.), f("YLow").unwrap_or(0.)) {
        for y in &mut s.ys {
            *y = *y * k + low
        }
    }
    s.x_first = f("XLow").unwrap_or(0.);
    s.x_step = f("XSpacing").filter(|v| *v != 0.).unwrap_or(1.);
    if let Some(p) = n.attribute("BondpaperPoints") {
        s.points = p
            .split_whitespace()
            .take(MAX_POINTS + 1)
            .filter_map(|xy| {
                let (x, y) = xy.split_once(',')?;
                Some([x.parse().ok()?, y.parse().ok()?])
            })
            .collect();
        s.sticks = n.attribute("BondpaperSticks") == Some("yes");
        if !s.points.is_empty() {
            s.ys.clear()
        }
    }
    let flags = n.attribute("BondpaperShow");
    if let Some(fl) = flags {
        s.show_x_axis = fl.contains('x');
        s.show_y_axis = fl.contains('y');
        s.show_title = fl.contains('t');
        s.inverted = fl.contains('i');
    } else {
        s.inverted = matches!(s.y_type.as_str(), "Transmittance" | "PercentTransmittance");
    }
    s.decimals = n
        .attribute("BondpaperDecimals")
        .and_then(|v| v.parse().ok())
        .unwrap_or(match s.class {
            Class::Infrared | Class::Raman | Class::UVVis | Class::MassSpectrum => 0,
            _ => 2,
        })
        .min(6);
    if let Some(t) = f("BondpaperThreshold") {
        s.threshold = (t as f32).clamp(0., 1.)
    }
    match n.attribute("BondpaperView").and_then(floats) {
        Some(v) if v.len() == 2 && v[0] != v[1] => s.view = [v[0], v[1]],
        _ => s.full_view(),
    }
    if let Some(v) = n.attribute("BondpaperYView").and_then(floats).filter(|v| v.len() == 2 && v[0] < v[1]) {
        s.y_view = Some([v[0], v[1]])
    }
    match n.attribute("BondpaperPeaks") {
        Some(json) => s.peaks = serde_json::from_str(json).unwrap_or_default(),
        // A spectrum from ChemDraw gets peak labels found here.
        None if flags.is_none() => s.find_peaks(),
        None => {}
    }
    s.peaks.truncate(MAX_PEAKS);
    crate::spectrum_ext::read_attrs(n, &mut s);
    let mut pen = Pen { width: 1.2, rgb: INK, ..Default::default() };
    if let Some(w) = f("LineWidth") {
        pen.width = ((w as f32) * scale).clamp(0.25, 16.)
    }
    if let Some(k) = n.attribute("color").and_then(|v| v.parse::<usize>().ok()) {
        let rgb = match k {
            0 => Some([0, 0, 0]),
            1 => Some([255, 255, 255]),
            k => colors.get(k - 2).copied(),
        };
        if let Some(rgb) = rgb.filter(|c| *c != [0, 0, 0] && *c != [255, 255, 255]) {
            pen.rgb = rgb
        }
    }
    let mut fig = Figure::new(FigureKind::Rectangle, a, b, pen);
    fig.spectrum = Some(Box::new(s));
    fig.valid().then_some(fig)
}
/// Resolves the CDXML atom ids of the peak links read by [`from_cdxml`].
pub fn read_links(
    root: roxmltree::Node,
    d: &mut Doc,
    map: &std::collections::HashMap<&str, usize>,
    objects: &[(roxmltree::NodeId, crate::groups::Kind, usize)],
) {
    for &(node, kind, i) in objects {
        if kind != crate::groups::Kind::Figure {
            continue;
        }
        let Some(n) = root.document().get_node(node) else { continue };
        if !n.has_tag_name("spectrum") {
            continue;
        }
        let Some(s) = d.figures.get_mut(i).and_then(|f| f.spectrum.as_deref_mut()) else { continue };
        for p in &mut s.peaks {
            p.atoms = p
                .atoms
                .iter()
                .filter_map(|id| map.get(id.to_string().as_str()).copied())
                .collect();
            p.atoms.sort_unstable();
            p.atoms.dedup();
        }
    }
}

// ------------------------------------------------------------ editing

/// Peak assignment state: the peak clicked first.
#[derive(Default)]
pub struct AssignState {
    pub pending: Cell<Option<(usize, usize)>>,
}

/// Peak Assignment tool release: links a peak and an atom (click one,
/// then the other, or drag between them). Returns true when handled.
pub fn release(e: &mut Editor, p: V, q: V) -> bool {
    if e.tool != crate::editor::Tool::PeakAssign {
        return false;
    }
    let d = &e.doc;
    let peak = |v: V| find_peak(d, v);
    let atom = |v: V| crate::bonds::pick_atom(d, v, e.zoom);
    let click = (q - p).length() * e.zoom < 5.;
    let pair = if click {
        match (peak(p), atom(p), e.assign.pending.get()) {
            (Some(pk), _, _) => {
                e.assign.pending.set(Some(pk));
                e.status = "Now click the atom for this peak".into();
                return true;
            }
            (None, Some(a), Some(pk)) => Some((pk, a)),
            _ => {
                e.assign.pending.set(None);
                return true;
            }
        }
    } else {
        match (peak(p), atom(q), atom(p), peak(q)) {
            (Some(pk), Some(a), _, _) | (_, _, Some(a), Some(pk)) => Some((pk, a)),
            _ => None,
        }
    };
    e.assign.pending.set(None);
    let Some(((fi, k), a)) = pair else {
        return true;
    };
    let mut d = e.doc.clone();
    let Some(s) = d.figures.get_mut(fi).and_then(|f| f.spectrum.as_deref_mut()) else {
        return true;
    };
    if k >= s.peaks.len() {
        return true;
    }
    let linked = s.toggle_link(k, a);
    let label = s.label(&s.peaks[k]);
    e.cmds.action = Some(if linked { "Assign Peak" } else { "Remove Peak Assignment" }.into());
    e.change(d);
    e.status = if linked {
        format!("Peak {label} assigned to atom {}", a + 1)
    } else {
        format!("Peak {label} no longer assigned to atom {}", a + 1)
    };
    true
}

/// Canvas overlay: assignment links of the selected spectra (all of them
/// with the Peak Assignment tool), the hovered peak's atoms, the pending
/// peak and the drag line.
pub fn paint(e: &Editor, d: &Doc, painter: &Painter, o: Pos2, z: f32, q: V, hovered: bool) {
    if !d.figures.iter().any(|f| f.spectrum.is_some()) {
        return;
    }
    let tool = e.tool == crate::editor::Tool::PeakAssign;
    let link = Color32::from_rgb(214, 96, 0);
    let at = |v: V| o + v * z;
    for (i, f) in d.figures.iter().enumerate() {
        let Some(s) = f.spectrum.as_deref() else { continue };
        if !(tool || e.selection.figures.contains(&i)) {
            continue;
        }
        for (k, p) in s.peaks.iter().enumerate() {
            let Some(t) = tip(f, k) else { continue };
            for &a in &p.atoms {
                if let Some(atom) = d.atoms.get(a) {
                    painter.extend(Shape::dashed_line(&[at(t), at(atom.p)], Stroke::new(1., link.gamma_multiply(0.7)), 4., 3.));
                }
            }
        }
    }
    let ring = |p: V| {
        painter.circle_stroke(at(p), 10. * z.max(0.5), Stroke::new(2., link));
    };
    if hovered {
        if let Some((fi, k)) = find_peak(d, q) {
            if let Some(t) = tip(&d.figures[fi], k) {
                painter.circle_stroke(at(t), 5., Stroke::new(2., link));
            }
            if let Some(s) = d.figures[fi].spectrum.as_deref() {
                for &a in &s.peaks[k].atoms {
                    if let Some(atom) = d.atoms.get(a) {
                        ring(atom.p)
                    }
                }
            }
        } else if let Some(a) = crate::bonds::pick_atom(d, q, z) {
            for f in &d.figures {
                let Some(s) = f.spectrum.as_deref() else { continue };
                for (k, p) in s.peaks.iter().enumerate() {
                    if p.atoms.contains(&a) {
                        if let Some(t) = tip(f, k) {
                            painter.circle_stroke(at(t), 5., Stroke::new(2., link));
                        }
                    }
                }
            }
        }
    }
    if !tool {
        return;
    }
    if let Some((fi, k)) = e.assign.pending.get() {
        if let Some(t) = d.figures.get(fi).and_then(|f| tip(f, k)) {
            painter.circle_filled(at(t), 4., BLUE);
            if hovered {
                painter.extend(Shape::dashed_line(&[at(t), at(q)], Stroke::new(1.2, BLUE), 4., 3.));
            }
        }
    }
    if let Some(p) = e.start {
        painter.extend(Shape::dashed_line(&[at(p), at(q)], Stroke::new(1.2, BLUE), 4., 3.));
    }
}

/// The selected spectrum figure, when exactly one figure is selected.
pub fn selected(e: &Editor) -> Option<usize> {
    match e.selection.figures[..] {
        [i] if e.doc.figures.get(i).is_some_and(|f| f.spectrum.is_some()) => Some(i),
        _ => None,
    }
}

/// The Spectrum bar: axes, ranges, title, peak labels and assignment.
pub fn options_ui(e: &mut Editor, ui: &mut Ui) {
    let Some(i) = selected(e) else { return };
    let mut d = e.doc.clone();
    let Some(s) = d.figures[i].spectrum.as_deref_mut() else { return };
    let mut export = false;
    ui.separator();
    ui.horizontal_wrapped(|ui| {
        ui.strong("Spectrum");
        ComboBox::from_id_salt("spectrum_class")
            .selected_text(s.class.name())
            .show_ui(ui, |ui| {
                for c in Class::ALL {
                    ui.selectable_value(&mut s.class, c, c.name());
                }
            });
        ui.label("Title");
        ui.add(TextEdit::singleline(&mut s.title).desired_width(140.).char_limit(200));
        ui.checkbox(&mut s.show_title, "Show");
        ui.label("X label");
        ui.add(TextEdit::singleline(&mut s.x_label).desired_width(60.).char_limit(200));
        ui.label("Y label");
        ui.add(TextEdit::singleline(&mut s.y_label).desired_width(60.).char_limit(200));
        ui.checkbox(&mut s.show_x_axis, "X axis");
        ui.checkbox(&mut s.show_y_axis, "Y axis");
    });
    ui.horizontal_wrapped(|ui| {
        let (lo, hi) = s.x_range();
        let speed = ((hi - lo).abs() / 500.).max(1e-6);
        ui.label("X from");
        let mut v = s.view;
        ui.add(DragValue::new(&mut v[0]).speed(speed).max_decimals(4));
        ui.label("to");
        ui.add(DragValue::new(&mut v[1]).speed(speed).max_decimals(4));
        if v[0] != v[1] && v.iter().all(|x| x.is_finite()) {
            s.view = v
        }
        if ui.button("Reverse").clicked() {
            s.view.swap(0, 1)
        }
        if ui.button("Full range").clicked() {
            s.full_view()
        }
        let mut auto = s.y_view.is_none();
        if ui.checkbox(&mut auto, "Fit Y").changed() {
            s.y_view = if auto {
                None
            } else {
                let l = layout(&d_fig_stub(), s);
                Some([l.y0, l.y1])
            }
        }
        if let Some(mut y) = s.y_view {
            let sp = ((y[1] - y[0]).abs() / 500.).max(1e-9);
            ui.label("Y from");
            ui.add(DragValue::new(&mut y[0]).speed(sp).max_decimals(4));
            ui.label("to");
            ui.add(DragValue::new(&mut y[1]).speed(sp).max_decimals(4));
            if y[0] < y[1] {
                s.y_view = Some(y)
            }
        }
        ui.checkbox(&mut s.inverted, "Peaks point down");
    });
    let two_d = s.matrix.is_some();
    ui.horizontal_wrapped(|ui| {
        if two_d {
            // A 2D spectrum has no peak labels (R13-8).
            if ui.button("Export JCAMP-DX…").clicked() {
                export = true
            }
            return;
        }
        let mut pct = s.threshold * 100.;
        ui.label("Peak threshold");
        if ui
            .add(DragValue::new(&mut pct).range(0.0..=100.).speed(0.5).suffix("%"))
            .changed()
        {
            s.threshold = (pct / 100.).clamp(0., 1.)
        }
        if ui.button("Find peaks").clicked() {
            s.find_peaks()
        }
        if ui.button("No labels").clicked() {
            s.peaks.clear()
        }
        ui.add(DragValue::new(&mut s.decimals).range(0..=6).prefix("Decimals "));
        let id = Id::new("spectrum_add_peak");
        let mut at: f64 = ui.data(|m| m.get_temp(id)).unwrap_or((s.view[0] + s.view[1]) * 0.5);
        ui.add(DragValue::new(&mut at).max_decimals(4).prefix("Peak at "));
        ui.data_mut(|m| m.insert_temp(id, at));
        if ui.button("Add").clicked() {
            s.add_peak(at);
        }
        if ui
            .selectable_label(e.tool == crate::editor::Tool::PeakAssign, "Assign peaks")
            .on_hover_text(crate::toolhelp::tool_help(crate::editor::Tool::PeakAssign))
            .clicked()
        {
            e.tool = if e.tool == crate::editor::Tool::PeakAssign {
                crate::editor::Tool::Select
            } else {
                crate::editor::Tool::PeakAssign
            };
        }
        if ui.button("Export JCAMP-DX…").clicked() {
            export = true
        }
    });
    if !s.peaks.is_empty() {
        CollapsingHeader::new(format!("Peak labels ({})", s.peaks.len()))
            .id_salt("spectrum_peaks")
            .show(ui, |ui| {
                ScrollArea::vertical().max_height(150.).show(ui, |ui| {
                    let mut remove = None;
                    Grid::new("spectrum_peak_grid").num_columns(5).spacing([10., 2.]).show(ui, |ui| {
                        for (k, p) in s.peaks.iter_mut().enumerate() {
                            ui.label(fmt(p.x, 4));
                            ui.add(
                                TextEdit::singleline(&mut p.label)
                                    .desired_width(90.)
                                    .char_limit(40)
                                    .hint_text("position"),
                            );
                            let mut shown = !p.hidden;
                            if ui.checkbox(&mut shown, "Shown").changed() {
                                p.hidden = !shown
                            }
                            let atoms: Vec<String> = p.atoms.iter().map(|a| (a + 1).to_string()).collect();
                            ui.label(if atoms.is_empty() { "—".to_string() } else { format!("atoms {}", atoms.join(", ")) });
                            if ui.small_button("Remove").clicked() {
                                remove = Some(k)
                            }
                            ui.end_row();
                        }
                    });
                    if let Some(k) = remove {
                        s.peaks.remove(k);
                    }
                });
            });
    }
    // A 2D spectrum's levels and F1 range; a 1D spectrum's integrals,
    // overlays, Mass Spec Analysis (R7-6), baseline and trace (R13-8).
    let (request, named) = if s.matrix.is_some() {
        (crate::spectrum_ext::Request::None, crate::spectrum2d::bar(ui, s))
    } else {
        let r = crate::spectrum_ext::bar(ui, s);
        (r, crate::spectrum_edit::bar(ui, s))
    };
    let snapshot = s.clone();
    if d != e.doc && d.figures[i].valid() {
        e.cmds.action = Some(named.unwrap_or("Spectrum").into());
        e.change(d)
    }
    if export {
        export_dialog(e, &snapshot)
    }
    crate::spectrum_ext::run_request(e, i, request);
}
/// A unit frame for layouts that only need the y range.
fn d_fig_stub() -> Figure {
    Figure::new(FigureKind::Rectangle, V::ZERO, DEFAULT_SIZE, Pen::default())
}

/// The spectrum as a JCAMP-DX file.
pub fn to_jcamp(s: &Spectrum) -> String {
    if let Some(m) = s.matrix.as_deref() {
        return crate::spectrum2d::to_jcamp(s, m);
    }
    let data_type = match s.class {
        Class::Nmr => "NMR SPECTRUM",
        Class::Infrared => "INFRARED SPECTRUM",
        Class::UVVis => "UV/VIS SPECTRUM",
        Class::MassSpectrum => "MASS SPECTRUM",
        Class::Raman => "RAMAN SPECTRUM",
        Class::Chromatogram => "CHROMATOGRAM",
        Class::Fluorescence => "FLUORESCENCE SPECTRUM",
        Class::XRayDiffraction => "X-RAY DIFFRACTION",
        _ => "UNKNOWN",
    };
    let x_units = match s.x_type.as_str() {
        "PartsPerMillion" => "PPM".to_string(),
        "Wavenumbers" => "1/CM".to_string(),
        "Hertz" => "HZ".to_string(),
        "MassUnits" => "M/Z".to_string(),
        "Microns" => "MICROMETERS".to_string(),
        _ if s.x_label == "nm" => "NANOMETERS".to_string(),
        _ => s.x_label.to_uppercase(),
    };
    let y_units = match s.y_type.as_str() {
        "Absorbance" => "ABSORBANCE".to_string(),
        "Transmittance" => "TRANSMITTANCE".to_string(),
        "PercentTransmittance" => "%T".to_string(),
        "ArbitraryUnits" => "ARBITRARY UNITS".to_string(),
        _ => s.y_label.to_uppercase(),
    };
    let title = if s.title.is_empty() { "Spectrum" } else { &s.title };
    if s.sticks || !s.points.is_empty() {
        crate::jcamp::write_sticks(title, data_type, &x_units, &y_units, &s.points)
            .replace("##PEAK TABLE=", if s.sticks { "##PEAK TABLE=" } else { "##XYPOINTS=" })
    } else {
        crate::jcamp::write_even(title, data_type, &x_units, &y_units, s.x_first, s.x_step, &s.ys, true)
    }
}
fn export_dialog(e: &mut Editor, s: &Spectrum) {
    let Some(p) = crate::docstyle::dialog()
        .add_filter("JCAMP-DX spectrum", &["jdx", "dx"])
        .set_file_name("spectrum.jdx")
        .save_file()
    else {
        return;
    };
    crate::docstyle::remember(&p);
    match std::fs::write(&p, to_jcamp(s)) {
        Ok(()) => e.status = format!("Exported {}", p.file_name().unwrap_or_default().to_string_lossy()),
        Err(err) => e.error = Some(err.to_string()),
    }
}
