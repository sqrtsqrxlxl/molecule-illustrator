//! Spectrum integrals and overlays (R7-6).
//!
//! Integrals: a region of the x axis whose area under the trace is shown as
//! a running-sum curve over the region and a value. The values are
//! relative: the smallest integral is 1 until the user gives one integral a
//! value (for example 3 for a methyl group), which fixes the value per unit
//! of area for all of them. The area is measured above a straight baseline
//! drawn between the two ends of the region, so a constant offset of the
//! trace does not count; for a stick spectrum it is the sum of the sticks.
//! The Integrate tool adds one by dragging across a spectrum; a click on an
//! integral removes it.
//!
//! Overlays: other traces drawn on the same axes in their own colours, with
//! a legend. Spectra are overlaid by selecting them and choosing Overlay
//! Spectra (the first selected keeps its frame), or by adding a JCAMP-DX or
//! SPC file from the Spectrum bar; Separate Overlays turns them back into
//! spectra of their own. Each overlay has a scale (Normalize matches its
//! tallest point to the main trace) and an upward offset for a stacked
//! display.
//!
//! Both are written to CDXML as Bondpaper attributes on `<spectrum>`
//! (`BondpaperIntegrals`, `BondpaperIntegralScale`, `BondpaperOverlays`), and
//! through CDX as private properties.
use crate::{
    editor::Editor,
    figures::{Figure, Pen},
    menus::{Act, Item},
    model::Doc,
    render::Mark,
    selection::Selection,
    spectrum::{fmt, layout, Layout, Spectrum},
};
use eframe::egui::*;
use serde::{Deserialize, Serialize};
type V = Vec2;

/// Most integrals a spectrum keeps.
pub const MAX_INTEGRALS: usize = 64;
/// Most overlaid traces a spectrum keeps.
pub const MAX_OVERLAYS: usize = 16;
const INTEGRAL_INK: [u8; 3] = [0, 118, 108];
const LABEL: f32 = 10.;
/// Colours given to overlaid traces in turn.
pub const OVERLAY_COLORS: [[u8; 3]; 6] = [[200, 40, 40], [30, 100, 200], [20, 140, 60], [205, 120, 0], [130, 60, 170], [90, 90, 90]];

/// An integrated region of a spectrum.
#[derive(Clone, Debug, Default, PartialEq, Serialize, Deserialize)]
#[serde(default)]
pub struct Integral {
    /// Ends of the region in data units (any order).
    pub from: f64,
    pub to: f64,
    /// Text shown instead of the value when not empty.
    pub label: String,
}
impl Integral {
    pub fn lo(&self) -> f64 {
        self.from.min(self.to)
    }
    pub fn hi(&self) -> f64 {
        self.from.max(self.to)
    }
}

/// A trace drawn over a spectrum.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(default)]
pub struct Overlay {
    pub title: String,
    /// Evenly spaced data (as [`Spectrum`]).
    pub x_first: f64,
    pub x_step: f64,
    pub ys: Vec<f64>,
    /// Uneven data or sticks; used when not empty.
    pub points: Vec<[f64; 2]>,
    pub sticks: bool,
    pub rgb: [u8; 3],
    /// Multiplier on the values.
    pub scale: f64,
    /// Upward shift, a fraction of the plot height.
    pub offset: f32,
    pub hidden: bool,
    /// What the trace was, for Separate Overlays.
    pub class: crate::spectrum::Class,
    pub x_type: String,
    pub y_type: String,
    pub x_label: String,
    pub y_label: String,
}
impl Default for Overlay {
    fn default() -> Self {
        Self {
            title: String::new(),
            x_first: 0.,
            x_step: 1.,
            ys: vec![],
            points: vec![],
            sticks: false,
            rgb: OVERLAY_COLORS[0],
            scale: 1.,
            offset: 0.,
            hidden: false,
            class: Default::default(),
            x_type: String::new(),
            y_type: String::new(),
            x_label: String::new(),
            y_label: String::new(),
        }
    }
}
impl Overlay {
    /// The data of `s` as an overlay in colour `rgb`.
    pub fn from_spectrum(s: &Spectrum, rgb: [u8; 3]) -> Self {
        Self {
            title: if s.title.is_empty() { s.class.name().to_string() } else { s.title.clone() },
            x_first: s.x_first,
            x_step: s.x_step,
            ys: s.ys.clone(),
            points: s.points.clone(),
            sticks: s.sticks,
            rgb,
            class: s.class,
            x_type: s.x_type.clone(),
            y_type: s.y_type.clone(),
            x_label: s.x_label.clone(),
            y_label: s.y_label.clone(),
            ..Default::default()
        }
    }
    /// A spectrum of its own with the data (and the view of `like`).
    pub fn to_spectrum(&self, like: &Spectrum) -> Spectrum {
        let mut s = Spectrum {
            class: self.class,
            x_type: self.x_type.clone(),
            y_type: self.y_type.clone(),
            title: self.title.clone(),
            x_label: self.x_label.clone(),
            y_label: self.y_label.clone(),
            x_first: self.x_first,
            x_step: self.x_step,
            ys: self.ys.clone(),
            points: self.points.clone(),
            sticks: self.sticks,
            view: like.view,
            show_x_axis: like.show_x_axis,
            show_y_axis: like.show_y_axis,
            inverted: like.inverted,
            decimals: like.decimals,
            threshold: like.threshold,
            ..Default::default()
        };
        s.find_peaks();
        s
    }
    pub fn count(&self) -> usize {
        if self.points.is_empty() {
            self.ys.len()
        } else {
            self.points.len()
        }
    }
    /// Every (x, y × scale), in data order.
    pub fn xy(&self) -> Box<dyn Iterator<Item = (f64, f64)> + '_> {
        let k = self.scale;
        if self.points.is_empty() {
            Box::new(self.ys.iter().enumerate().map(move |(i, &y)| (self.x_first + self.x_step * i as f64, y * k)))
        } else {
            Box::new(self.points.iter().map(move |p| (p[0], p[1] * k)))
        }
    }
    fn valid(&self) -> bool {
        let fin = |v: f64| v.is_finite() && v.abs() < 1e300;
        self.count() >= 1
            && self.count() <= crate::spectrum::MAX_POINTS
            && fin(self.x_first)
            && fin(self.x_step)
            && fin(self.scale)
            && self.offset.is_finite()
            && (-1.0..=1.).contains(&self.offset)
            && self.ys.iter().all(|y| y.is_finite() || y.is_nan())
            && self.points.iter().all(|p| fin(p[0]) && fin(p[1]))
            && [&self.title, &self.x_type, &self.y_type, &self.x_label, &self.y_label].iter().all(|t| t.chars().count() <= 200)
    }
    /// Largest |y| (before scaling).
    fn peak(&self) -> f64 {
        let k = self.scale;
        self.xy().map(|p| (p.1 / k).abs()).filter(|v| v.is_finite()).fold(0., f64::max)
    }
}

/// Integrals and overlays of `s` are within limits.
pub fn valid(s: &Spectrum) -> bool {
    s.integrals.len() <= MAX_INTEGRALS
        && s.integrals.iter().all(|g| {
            g.from.is_finite() && g.to.is_finite() && g.from.abs() < 1e300 && g.to.abs() < 1e300 && g.label.chars().count() <= 40
        })
        && s.integral_scale.is_none_or(|k| k.is_finite() && k != 0. && k.abs() < 1e300)
        && s.overlays.len() <= MAX_OVERLAYS
        && s.overlays.iter().all(Overlay::valid)
        && s.overlays.iter().map(Overlay::count).sum::<usize>() <= 4 * crate::spectrum::MAX_POINTS
        && crate::ms_analysis::valid(&s.ms)
}

/// Overlay points that take part in fitting the y range.
pub fn fit_points(s: &Spectrum) -> Box<dyn Iterator<Item = (f64, f64)> + '_> {
    Box::new(s.overlays.iter().filter(|o| !o.hidden && o.offset == 0.).flat_map(|o| o.xy()))
}

// ------------------------------------------------------------ integrals

/// Peak strength: larger is more of a peak (transmittance is turned over).
fn strength(s: &Spectrum, y: f64) -> f64 {
    if s.inverted {
        -y
    } else {
        y
    }
}
/// (x, strength) of the data between `lo` and `hi`, in x order.
fn window(s: &Spectrum, lo: f64, hi: f64) -> Vec<(f64, f64)> {
    let mut v: Vec<(f64, f64)> = s
        .xy()
        .filter(|p| p.0 >= lo && p.0 <= hi && p.1.is_finite())
        .map(|p| (p.0, strength(s, p.1)))
        .collect();
    v.sort_by(|a, b| a.0.total_cmp(&b.0));
    v
}
/// Running area from the low end of the region: (x, area so far).
pub fn running(s: &Spectrum, g: &Integral) -> Vec<(f64, f64)> {
    let pts = window(s, g.lo(), g.hi());
    if s.sticks {
        let mut sum = 0.;
        return pts
            .into_iter()
            .map(|(x, y)| {
                sum += y;
                (x, sum)
            })
            .collect();
    }
    if pts.len() < 2 {
        return pts.into_iter().map(|(x, _)| (x, 0.)).collect();
    }
    let (a, b) = (pts[0], pts[pts.len() - 1]);
    let base = |x: f64| if b.0 > a.0 { a.1 + (b.1 - a.1) * (x - a.0) / (b.0 - a.0) } else { a.1 };
    let mut sum = 0.;
    let mut out = vec![(a.0, 0.)];
    for w in pts.windows(2) {
        let (p, q) = (w[0], w[1]);
        sum += 0.5 * ((p.1 - base(p.0)) + (q.1 - base(q.0))) * (q.0 - p.0);
        out.push((q.0, sum));
    }
    out
}
/// Area of the region (see the module notes).
pub fn area(s: &Spectrum, g: &Integral) -> f64 {
    running(s, g).last().map_or(0., |p| p.1)
}
/// Displayed value of every integral.
pub fn values(s: &Spectrum) -> Vec<f64> {
    let areas: Vec<f64> = s.integrals.iter().map(|g| area(s, g)).collect();
    let k = s.integral_scale.unwrap_or_else(|| {
        let small = areas.iter().map(|a| a.abs()).filter(|a| *a > 0.).fold(f64::INFINITY, f64::min);
        if small.is_finite() {
            1. / small
        } else {
            1.
        }
    });
    areas.into_iter().map(|a| a * k).collect()
}
/// Gives integral `k` the value `v`; the others follow in proportion.
pub fn set_value(s: &mut Spectrum, k: usize, v: f64) -> bool {
    let Some(g) = s.integrals.get(k) else { return false };
    let a = area(s, g);
    if a == 0. || !v.is_finite() || v == 0. {
        return false;
    }
    s.integral_scale = Some(v / a);
    true
}
/// Adds the region from `a` to `b`, kept in x order; its index.
pub fn add_integral(s: &mut Spectrum, a: f64, b: f64) -> Option<usize> {
    let (lo, hi) = (a.min(b), a.max(b));
    if s.integrals.len() >= MAX_INTEGRALS || hi - lo <= 0. || !(lo.is_finite() && hi.is_finite()) || s.matrix.is_some() {
        return None;
    }
    s.integrals.push(Integral { from: lo, to: hi, label: String::new() });
    s.integrals.sort_by(|x, y| x.lo().total_cmp(&y.lo()));
    s.integrals.iter().position(|g| g.from == lo && g.to == hi)
}
/// Text shown for integral `k`.
pub fn integral_text(s: &Spectrum, k: usize, values: &[f64]) -> String {
    let g = &s.integrals[k];
    if g.label.is_empty() {
        fmt(values.get(k).copied().unwrap_or(0.), 2)
    } else {
        g.label.clone()
    }
}

// ------------------------------------------------------------ drawing

fn text_width(s: &str, size: f32) -> f32 {
    s.chars().count() as f32 * size * 0.56 + 4.
}

/// Overlays, integrals and the legend of spectrum figure `f`.
pub fn marks(f: &Figure, s: &Spectrum, l: &Layout, out: &mut Vec<Mark>) {
    let base = Pen {
        filled: false,
        dashed: false,
        doubled: false,
        closed: false,
        start: crate::figures::Tip::None,
        end: crate::figures::Tip::None,
        outline: true,
        ..f.pen
    };
    let h = l.bottom - l.top;
    for o in s.overlays.iter().filter(|o| !o.hidden) {
        let pen = Pen { rgb: o.rgb, width: (f.pen.width * 0.9).max(0.4), ..base };
        let lift = o.offset * h;
        for run in crate::spectrum::trace_points(o.xy(), o.sticks, s.inverted, l) {
            out.push(Mark::Path(run.into_iter().map(|p| l.world(vec2(p.x, p.y - lift))).collect(), pen))
        }
    }
    if !s.integrals.is_empty() {
        let vals = values(s);
        let curves: Vec<Vec<(f64, f64)>> = s.integrals.iter().map(|g| running(s, g)).collect();
        let max = curves.iter().filter_map(|c| c.last()).map(|p| p.1.abs()).fold(0., f64::max);
        let ink = Color32::from_rgb(INTEGRAL_INK[0], INTEGRAL_INK[1], INTEGRAL_INK[2]);
        let pen = Pen { rgb: INTEGRAL_INK, width: 0.9, ..base };
        let (vlo, vhi) = (l.x0.min(l.x1), l.x0.max(l.x1));
        let foot = l.bottom - 2.;
        let rise = h * 0.4;
        for (k, c) in curves.iter().enumerate() {
            let g = &s.integrals[k];
            if g.hi() < vlo || g.lo() > vhi {
                continue;
            }
            let pts: Vec<V> = c
                .iter()
                .filter(|p| p.0 >= vlo && p.0 <= vhi)
                .map(|p| vec2(l.u(p.0), (foot - if max > 0. { (p.1 / max) as f32 * rise } else { 0. }).clamp(l.top, l.bottom)))
                .collect();
            if pts.len() > 1 {
                out.push(Mark::Path(pts.iter().map(|&p| l.world(p)).collect(), pen));
            }
            let (u0, u1) = (l.u(g.lo().max(vlo)), l.u(g.hi().min(vhi)));
            out.push(Mark::Path(
                [vec2(u0, l.bottom - 3.), vec2(u0, l.bottom), vec2(u1, l.bottom), vec2(u1, l.bottom - 3.)]
                    .into_iter()
                    .map(|p| l.world(p))
                    .collect(),
                pen,
            ));
            let top = pts.iter().map(|p| p.y).fold(foot, f32::min);
            out.push(Mark::Text(l.world(vec2((u0 + u1) * 0.5, (top - LABEL * 0.8).max(l.top - LABEL))), integral_text(s, k, &vals), LABEL, ink));
        }
    }
    let shown: Vec<&Overlay> = s.overlays.iter().filter(|o| !o.hidden).collect();
    if !shown.is_empty() {
        let main = if s.title.is_empty() { s.class.name().to_string() } else { s.title.clone() };
        let rows: Vec<(String, [u8; 3])> = std::iter::once((main, f.pen.rgb)).chain(shown.iter().map(|o| (o.title.clone(), o.rgb))).collect();
        let wide = rows.iter().map(|r| text_width(&r.0, LABEL)).fold(0., f32::max).min(l.w * 0.5);
        let x = (l.right - wide - 22.).max(l.left);
        for (i, (t, rgb)) in rows.into_iter().enumerate() {
            let y = l.top + 6. + i as f32 * (LABEL + 3.);
            out.push(Mark::Path(vec![l.world(vec2(x, y)), l.world(vec2(x + 14., y))], Pen { rgb, width: 1.6, ..base }));
            let tw = text_width(&t, LABEL);
            out.push(Mark::Text(l.world(vec2(x + 18. + tw * 0.5, y)), t, LABEL, Color32::from_rgb(rgb[0], rgb[1], rgb[2])));
        }
    }
}

// ------------------------------------------------------------ CDXML

/// Bondpaper attributes of the integrals, overlays and MS analysis.
pub fn cdxml_attrs(s: &Spectrum) -> String {
    use crate::files::escape;
    let mut x = String::new();
    if !s.integrals.is_empty() {
        x += &format!(r#" BondpaperIntegrals="{}""#, escape(&serde_json::to_string(&s.integrals).unwrap_or_default()));
    }
    if let Some(k) = s.integral_scale {
        x += &format!(r#" BondpaperIntegralScale="{k}""#);
    }
    if !s.overlays.is_empty() {
        x += &format!(r#" BondpaperOverlays="{}""#, escape(&serde_json::to_string(&s.overlays).unwrap_or_default()));
    }
    if !s.ms.matches.is_empty() || s.ms.mode.is_some() {
        x += &format!(r#" BondpaperMassAnalysis="{}""#, escape(&serde_json::to_string(&s.ms).unwrap_or_default()));
    }
    // Baseline points (R13-8, `crate::spectrum_edit`).
    if !s.baseline.is_empty() {
        let v: Vec<String> = s.baseline.iter().map(|x| x.to_string()).collect();
        x += &format!(r#" BondpaperBaseline="{}""#, v.join(" "));
    }
    x
}
/// Reads what [`cdxml_attrs`] wrote; anything malformed is left out.
pub fn read_attrs(n: roxmltree::Node, s: &mut Spectrum) {
    if let Some(mut v) = n.attribute("BondpaperIntegrals").and_then(|j| serde_json::from_str::<Vec<Integral>>(j).ok()) {
        v.truncate(MAX_INTEGRALS);
        s.integrals = v;
    }
    s.integral_scale = n
        .attribute("BondpaperIntegralScale")
        .and_then(|v| v.trim().parse::<f64>().ok())
        .filter(|k| k.is_finite() && *k != 0.);
    if let Some(mut v) = n.attribute("BondpaperOverlays").and_then(|j| serde_json::from_str::<Vec<Overlay>>(j).ok()) {
        v.truncate(MAX_OVERLAYS);
        v.retain(Overlay::valid);
        s.overlays = v;
    }
    if let Some(m) = n.attribute("BondpaperMassAnalysis").and_then(|j| serde_json::from_str(j).ok()) {
        s.ms = m;
        if !crate::ms_analysis::valid(&s.ms) {
            s.ms = Default::default()
        }
    }
    if let Some(v) = n.attribute("BondpaperBaseline") {
        s.baseline = v.split_whitespace().filter_map(|x| x.parse::<f64>().ok()).filter(|x| x.is_finite()).take(crate::spectrum_edit::MAX_POINTS).collect();
    }
    if !valid(s) {
        s.integrals.clear();
        s.overlays.clear();
        s.integral_scale = None;
    }
}

// ------------------------------------------------------------ tool

/// The topmost spectrum figure whose frame holds `p`.
pub fn spectrum_at(d: &Doc, p: V) -> Option<usize> {
    (0..d.figures.len()).rev().find(|&i| {
        let f = &d.figures[i];
        f.spectrum.as_deref().is_some_and(|s| {
            let l = layout(f, s);
            let q = l.local(p);
            let h = f.y.length() * 2.;
            q.x >= 0. && q.x <= l.w && q.y >= 0. && q.y <= h
        })
    })
}
/// Integrate tool: a drag across a spectrum integrates that x range; a
/// click on an integral (its curve, bracket or value) removes it.
pub fn gesture(d: &mut Doc, ids: &mut Selection, p: V, q: V, zoom: f32) {
    let Some(i) = spectrum_at(d, p) else { return };
    let f = &d.figures[i];
    let Some(s) = f.spectrum.as_deref() else { return };
    let l = layout(f, s);
    let (a, b) = (l.local(p), l.local(q));
    let click = (b - a).length() * zoom.max(0.05) < 4.;
    let clamp = |u: f32| u.clamp(l.left, l.right);
    let mut s = s.clone();
    if click {
        let x = l.x_at(a.x);
        let Some(k) = s.integrals.iter().position(|g| x >= g.lo() && x <= g.hi()) else {
            ids.figures = vec![i];
            return;
        };
        s.integrals.remove(k);
    } else {
        let (x0, x1) = (l.x_at(clamp(a.x)), l.x_at(clamp(b.x)));
        if add_integral(&mut s, x0, x1).is_none() {
            return;
        }
    }
    d.figures[i].spectrum = Some(Box::new(s));
    ids.figures = vec![i];
}
/// Canvas overlay while integrating: the region being dragged.
pub fn paint(e: &Editor, painter: &Painter, o: Pos2, z: f32, q: V) {
    if e.tool != crate::editor::Tool::Integrate {
        return;
    }
    let Some(p) = e.start else { return };
    let Some(i) = spectrum_at(&e.doc, p) else { return };
    let f = &e.doc.figures[i];
    let Some(s) = f.spectrum.as_deref() else { return };
    let l = layout(f, s);
    let (a, b) = (l.local(p).x.clamp(l.left, l.right), l.local(q).x.clamp(l.left, l.right));
    let quad = [vec2(a, l.top), vec2(b, l.top), vec2(b, l.bottom), vec2(a, l.bottom)].map(|v| o + l.world(v) * z);
    painter.add(Shape::convex_polygon(quad.to_vec(), Color32::from_rgba_unmultiplied(0, 118, 108, 40), Stroke::new(1., Color32::from_rgb(0, 118, 108))));
}

// ------------------------------------------------------------ overlays

/// Overlays the other selected spectra on the first one (their figures go).
pub fn overlay_figures(d: &mut Doc, figs: &[usize]) -> Option<usize> {
    let mut figs: Vec<usize> = figs.iter().copied().filter(|&i| d.figures.get(i).is_some_and(|f| f.spectrum.is_some())).collect();
    figs.dedup();
    let (&first, rest) = figs.split_first()?;
    if rest.is_empty() {
        return None;
    }
    let mut main = d.figures[first].spectrum.as_deref()?.clone();
    for &k in rest {
        let other = d.figures[k].spectrum.as_deref()?;
        if main.overlays.len() >= MAX_OVERLAYS {
            break;
        }
        let rgb = OVERLAY_COLORS[main.overlays.len() % OVERLAY_COLORS.len()];
        main.overlays.push(Overlay::from_spectrum(other, rgb));
        // Overlays of the other spectrum come along.
        for o in &other.overlays {
            if main.overlays.len() < MAX_OVERLAYS {
                main.overlays.push(o.clone())
            }
        }
    }
    d.figures[first].spectrum = Some(Box::new(main));
    let mut gone: Vec<usize> = rest.to_vec();
    gone.sort_unstable();
    for &k in gone.iter().rev() {
        crate::groups::remove_object(d, crate::groups::Kind::Figure, k);
    }
    Some(first - gone.iter().filter(|&&k| k < first).count())
}
/// Turns the overlays of spectrum `i` into spectra of their own, stacked
/// below it; their indices.
pub fn separate(d: &mut Doc, i: usize) -> Vec<usize> {
    let Some(f) = d.figures.get(i).cloned() else { return vec![] };
    let Some(s) = f.spectrum.as_deref() else { return vec![] };
    if s.overlays.is_empty() {
        return vec![];
    }
    let mut main = s.clone();
    let overlays = std::mem::take(&mut main.overlays);
    let step = f.y * 2. + f.y.normalized() * 16.;
    let mut out = vec![];
    for (n, o) in overlays.iter().enumerate() {
        let mut g = f.clone();
        g.map(&|p| p + step * (n + 1) as f32);
        g.pen.rgb = o.rgb;
        g.spectrum = Some(Box::new(o.to_spectrum(&main)));
        d.figures.push(g);
        out.push(d.figures.len() - 1);
    }
    d.figures[i].spectrum = Some(Box::new(main));
    out
}
/// The first spectrum of a JCAMP-DX or SPC file, with its overlays.
pub fn spectra_of_file(path: &std::path::Path) -> crate::files::Result<Vec<Spectrum>> {
    let d = crate::shell::read_doc(path)?;
    let mut v = vec![];
    for f in &d.figures {
        if let Some(s) = f.spectrum.as_deref() {
            v.push(s.clone())
        }
    }
    if v.is_empty() {
        return Err("The file holds no spectrum".into());
    }
    Ok(v)
}
/// Adds the spectra (and their overlays) as overlays of `s`; how many.
pub fn add_overlays(s: &mut Spectrum, others: &[Spectrum]) -> usize {
    let mut n = 0;
    for o in others {
        for ov in std::iter::once(Overlay::from_spectrum(o, [0, 0, 0])).chain(o.overlays.iter().cloned()) {
            if s.overlays.len() >= MAX_OVERLAYS {
                return n;
            }
            let mut ov = ov;
            if ov.rgb == [0, 0, 0] {
                ov.rgb = OVERLAY_COLORS[s.overlays.len() % OVERLAY_COLORS.len()];
            }
            s.overlays.push(ov);
            n += 1
        }
    }
    n
}
/// Scales overlay `k` so its tallest point matches the main trace's.
pub fn normalize(s: &mut Spectrum, k: usize) {
    let main = s.xy().map(|p| p.1.abs()).filter(|v| v.is_finite()).fold(0., f64::max);
    if let Some(o) = s.overlays.get_mut(k) {
        let top = o.peak();
        if top > 0. && main > 0. {
            o.scale = main / top
        }
    }
}
/// Stacks the overlays evenly upward (or flat again when already stacked).
pub fn stack(s: &mut Spectrum) {
    let n = s.overlays.len();
    let stacked = s.overlays.iter().any(|o| o.offset != 0.);
    for (k, o) in s.overlays.iter_mut().enumerate() {
        o.offset = if stacked { 0. } else { (k + 1) as f32 / (n + 1) as f32 * 0.6 };
    }
}

// ------------------------------------------------------------ Spectrum bar

/// Work the Spectrum bar asks for that needs the editor.
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub enum Request {
    #[default]
    None,
    Analysis(crate::ms_analysis::Mode),
    AddOverlayFile,
    Separate,
}

/// The Integrals, Overlays and Mass Spec Analysis sections of the
/// Spectrum bar.
pub fn bar(ui: &mut Ui, s: &mut Spectrum) -> Request {
    let mut req = Request::None;
    ui.horizontal_wrapped(|ui| {
        let id = Id::new("spectrum_integral_range");
        let mid = (s.view[0] + s.view[1]) * 0.5;
        let mut r: [f64; 2] = ui.data(|m| m.get_temp(id)).unwrap_or([mid, mid]);
        ui.label("Integrate from");
        ui.add(DragValue::new(&mut r[0]).max_decimals(4));
        ui.label("to");
        ui.add(DragValue::new(&mut r[1]).max_decimals(4));
        ui.data_mut(|m| m.insert_temp(id, r));
        if ui.button("Add integral").clicked() {
            add_integral(s, r[0], r[1]);
        }
        if !s.integrals.is_empty() && ui.button("No integrals").clicked() {
            s.integrals.clear();
            s.integral_scale = None
        }
        if s.integral_scale.is_some() && ui.button("Relative values").on_hover_text("The smallest integral becomes 1").clicked() {
            s.integral_scale = None
        }
        ui.separator();
        if ui.button("Overlay file…").on_hover_text("Draw a JCAMP-DX or SPC spectrum on these axes").clicked() {
            req = Request::AddOverlayFile
        }
        if !s.overlays.is_empty() {
            if ui.button("Stack").clicked() {
                stack(s)
            }
            if ui.button("Separate overlays").clicked() {
                req = Request::Separate
            }
        }
        if crate::ms_analysis::applies(s) {
            ui.separator();
            ui.menu_button("Mass Spec Analysis", |ui| {
                for m in crate::ms_analysis::Mode::ALL {
                    if ui.button(m.name()).on_hover_text(m.help()).clicked() {
                        req = Request::Analysis(m);
                        ui.close_menu();
                    }
                }
            });
            let mut tol = s.ms.tolerance;
            if ui
                .add(DragValue::new(&mut tol).range(0.0..=5.).speed(0.01).max_decimals(4).prefix("± "))
                .on_hover_text("Match tolerance in m/z (0: from the label decimals)")
                .changed()
            {
                s.ms.tolerance = tol
            }
        }
    });
    if !s.integrals.is_empty() {
        let vals = values(s);
        CollapsingHeader::new(format!("Integrals ({})", s.integrals.len())).id_salt("spectrum_integrals").show(ui, |ui| {
            let mut remove = None;
            let mut set = None;
            Grid::new("spectrum_integral_grid").num_columns(5).spacing([10., 2.]).show(ui, |ui| {
                for (k, g) in s.integrals.iter_mut().enumerate() {
                    ui.label(format!("{} – {}", fmt(g.lo(), 3), fmt(g.hi(), 3)));
                    let mut v = vals[k];
                    if ui.add(DragValue::new(&mut v).speed(0.01).max_decimals(3).prefix("value ")).changed() {
                        set = Some((k, v))
                    }
                    ui.add(TextEdit::singleline(&mut g.label).desired_width(70.).char_limit(40).hint_text("label"));
                    if ui.small_button("Remove").clicked() {
                        remove = Some(k)
                    }
                    ui.end_row();
                }
            });
            if let Some((k, v)) = set {
                set_value(s, k, v);
            }
            if let Some(k) = remove {
                s.integrals.remove(k);
            }
        });
    }
    if !s.overlays.is_empty() {
        CollapsingHeader::new(format!("Overlays ({})", s.overlays.len())).id_salt("spectrum_overlays").show(ui, |ui| {
            let mut remove = None;
            let mut norm = None;
            Grid::new("spectrum_overlay_grid").num_columns(6).spacing([10., 2.]).show(ui, |ui| {
                for (k, o) in s.overlays.iter_mut().enumerate() {
                    ui.add(TextEdit::singleline(&mut o.title).desired_width(110.).char_limit(200));
                    ui.color_edit_button_srgb(&mut o.rgb);
                    let mut shown = !o.hidden;
                    if ui.checkbox(&mut shown, "Shown").changed() {
                        o.hidden = !shown
                    }
                    ui.add(DragValue::new(&mut o.scale).speed(0.01).range(1e-9..=1e9).max_decimals(4).prefix("× "));
                    ui.add(DragValue::new(&mut o.offset).speed(0.01).range(-1.0..=1.).max_decimals(2).prefix("offset "));
                    ui.horizontal(|ui| {
                        if ui.small_button("Normalize").clicked() {
                            norm = Some(k)
                        }
                        if ui.small_button("Remove").clicked() {
                            remove = Some(k)
                        }
                    });
                    ui.end_row();
                }
            });
            if let Some(k) = norm {
                normalize(s, k)
            }
            if let Some(k) = remove {
                s.overlays.remove(k);
            }
        });
    }
    crate::ms_analysis::results_ui(ui, s);
    req
}
/// Runs a bar request on spectrum figure `i`.
pub fn run_request(e: &mut Editor, i: usize, req: Request) {
    match req {
        Request::None => {}
        Request::Analysis(m) => crate::ms_analysis::run(e, i, m),
        Request::Separate => separate_cmd(e, i),
        Request::AddOverlayFile => {
            let Some(p) = crate::docstyle::dialog()
                .add_filter("Spectra", &["jdx", "dx", "jcamp", "spc"])
                .pick_file()
            else {
                return;
            };
            crate::docstyle::remember(&p);
            overlay_file(e, i, &p)
        }
    }
}
/// Adds the spectra of the file at `path` as overlays of figure `i`.
pub fn overlay_file(e: &mut Editor, i: usize, path: &std::path::Path) {
    match spectra_of_file(path) {
        Ok(v) => {
            let mut d = e.doc.clone();
            let Some(s) = d.figures.get_mut(i).and_then(|f| f.spectrum.as_deref_mut()) else { return };
            let n = add_overlays(s, &v);
            if n == 0 {
                e.status = format!("A spectrum holds at most {MAX_OVERLAYS} overlays");
                return;
            }
            e.cmds.action = Some("Overlay Spectrum".into());
            e.change(d);
            e.status = format!("Overlaid {n} trace{}", if n == 1 { "" } else { "s" });
        }
        Err(err) => e.error = Some(err),
    }
}
fn separate_cmd(e: &mut Editor, i: usize) {
    let mut d = e.doc.clone();
    let made = separate(&mut d, i);
    if made.is_empty() {
        return;
    }
    e.cmds.action = Some("Separate Overlays".into());
    e.change(d);
    e.selection = Selection { figures: std::iter::once(i).chain(made).collect(), ..Default::default() };
}
fn overlay_cmd(e: &mut Editor) {
    let figs: Vec<usize> = e.selection.figures.clone();
    let mut d = e.doc.clone();
    let Some(first) = overlay_figures(&mut d, &figs) else { return };
    e.cmds.action = Some("Overlay Spectra".into());
    e.change(d);
    e.selection = Selection { figures: vec![first], ..Default::default() };
}

// ------------------------------------------------------------ context menu

/// Spectrum context actions.
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum SAct {
    Analysis(usize, crate::ms_analysis::Mode),
    Overlay,
    Separate(usize),
    ClearIntegrals(usize),
    /// Baseline correction or smoothing (R13-8, `crate::spectrum_edit`).
    Edit(usize, crate::spectrum_edit::Op),
}
fn item(text: &str, a: SAct, enabled: bool) -> Item {
    Item::Act { text: text.into(), act: Act::Spectrum(a), on: None, enabled }
}
/// The selected spectrum figures.
fn selected_spectra(e: &Editor) -> Vec<usize> {
    e.selection.figures.iter().copied().filter(|&i| e.doc.figures.get(i).is_some_and(|f| f.spectrum.is_some())).collect()
}
/// Mass Spec Analysis, overlay and integral items for spectrum menus.
pub fn context_extras(e: &Editor, t: crate::context_menu::Target, v: &mut Vec<Item>) {
    use crate::context_menu::Target;
    let spectra = selected_spectra(e);
    let fig = match t {
        Target::Figure(i) if e.doc.figures.get(i).is_some_and(|f| f.spectrum.is_some()) => Some(i),
        Target::Selection if spectra.len() == 1 => Some(spectra[0]),
        Target::Selection if spectra.len() >= 2 => {
            v.push(Item::Sep);
            v.push(item("Overlay Spectra", SAct::Overlay, true));
            return;
        }
        _ => None,
    };
    let Some(i) = fig else { return };
    let Some(s) = e.doc.figures[i].spectrum.as_deref() else { return };
    let ms = crate::ms_analysis::applies(s) && !e.doc.atoms.is_empty();
    v.push(Item::Sep);
    v.push(Item::Sub(
        "Mass Spec Analysis",
        crate::ms_analysis::Mode::ALL.iter().map(|&m| item(m.name(), SAct::Analysis(i, m), ms)).collect(),
        ms,
    ));
    v.push(item("Separate Overlays", SAct::Separate(i), !s.overlays.is_empty()));
    v.push(item("Remove Integrals", SAct::ClearIntegrals(i), !s.integrals.is_empty()));
    // Baseline correction and smoothing (R13-8).
    use crate::spectrum_edit::{editable, Op};
    let can = editable(s);
    let mut sub: Vec<Item> = (1..=4u8).map(|k| item(&format!("Polynomial, Order {k}"), SAct::Edit(i, Op::Polynomial(k)), can)).collect();
    sub.push(item("Through Baseline Points", SAct::Edit(i, Op::Points), can && !s.baseline.is_empty()));
    v.push(Item::Sub("Correct Baseline", sub, can));
    v.push(item("Smooth Trace", SAct::Edit(i, Op::Smooth), can));
}
impl Editor {
    pub fn spectrum_act(&mut self, a: SAct) {
        match a {
            SAct::Analysis(i, m) => crate::ms_analysis::run(self, i, m),
            SAct::Overlay => overlay_cmd(self),
            SAct::Separate(i) => separate_cmd(self, i),
            SAct::Edit(i, op) => crate::spectrum_edit::run(self, i, op),
            SAct::ClearIntegrals(i) => {
                let mut d = self.doc.clone();
                if let Some(s) = d.figures.get_mut(i).and_then(|f| f.spectrum.as_deref_mut()) {
                    s.integrals.clear();
                    s.integral_scale = None;
                    self.cmds.action = Some("Remove Integrals".into());
                    self.change(d)
                }
            }
        }
    }
}
