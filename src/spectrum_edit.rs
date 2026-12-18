//! Baseline correction and trace editing of 1D spectra (R13-8).
//!
//! Baseline correction subtracts a curve under the trace so that the parts
//! without peaks lie flat:
//! - Polynomial: a polynomial of order 0 to [`MAX_ORDER`] fitted to the
//!   trace again and again by least squares in which the points above the
//!   curve (below it for a spectrum whose peaks point down) count a
//!   thousandth, until the weights no longer change: the curve settles
//!   under the peaks (asymmetric least squares).
//! - Through points: straight lines through baseline points the user
//!   places with the Baseline tool (or types in the Spectrum bar); each
//!   point takes the mean of the trace around it.
//!
//! The corrected baseline lies at 0, or for a spectrum whose peaks point
//! down (transmittance) at the level the baseline had on average, so the
//! trace keeps its units.
//!
//! Trace editing: Smooth (Savitzky–Golay, quadratic, 5 to 51 points), Flatten
//! a range (the trace there becomes the straight line between its ends:
//! a solvent or artefact peak is cut out), Crop to a range, and for peak
//! tables and unevenly spaced data, Set or Delete one point.
//!
//! Every edit goes through `Editor::change`, so it is one undo step. The
//! edited data is the spectrum's own data, so CDXML, CDX and JCAMP-DX carry
//! the corrected trace and ChemDraw shows it as Bondpaper does. Baseline
//! points are written to CDXML as `BondpaperBaseline`.
use crate::{
    editor::Editor,
    model::Doc,
    selection::Selection,
    spectrum::{fmt, layout, Spectrum},
};
use eframe::egui::*;
type V = Vec2;

/// Highest polynomial order.
pub const MAX_ORDER: usize = 6;
/// Most baseline points a spectrum keeps.
pub const MAX_POINTS: usize = 64;
/// Smoothing windows, in points.
pub const SMOOTH_RANGE: std::ops::RangeInclusive<usize> = 5..=51;

pub fn valid(s: &Spectrum) -> bool {
    s.baseline.len() <= MAX_POINTS && s.baseline.iter().all(|x| x.is_finite() && x.abs() < 1e300)
}
/// True when the trace can be baseline-corrected and smoothed: a
/// continuous 1D trace (not sticks, not a 2D spectrum) of at least 3 points.
pub fn editable(s: &Spectrum) -> bool {
    !s.sticks && s.matrix.is_none() && s.count() >= 3
}

/// x of every data point.
fn xs(s: &Spectrum) -> Vec<f64> {
    s.xy().map(|p| p.0).collect()
}
fn ys(s: &Spectrum) -> Vec<f64> {
    s.xy().map(|p| p.1).collect()
}
fn set_ys(s: &mut Spectrum, v: &[f64]) {
    if s.points.is_empty() {
        s.ys.copy_from_slice(v)
    } else {
        for (p, y) in s.points.iter_mut().zip(v) {
            p[1] = *y
        }
    }
}

/// Least-squares polynomial of `order` through (t, y) (t in −1…1); the
/// coefficients, lowest power first.
fn fit(t: &[f64], y: &[f64], w: &[f64], order: usize) -> Option<Vec<f64>> {
    let n = order + 1;
    let mut a = vec![vec![0f64; n + 1]; n];
    for ((&ti, &yi), &wi) in t.iter().zip(y).zip(w) {
        let mut p = vec![1f64; 2 * n];
        for k in 1..2 * n {
            p[k] = p[k - 1] * ti
        }
        for r in 0..n {
            for c in 0..n {
                a[r][c] += wi * p[r + c]
            }
            a[r][n] += wi * p[r] * yi
        }
    }
    // Gaussian elimination with partial pivoting.
    for c in 0..n {
        let piv = (c..n).max_by(|&i, &j| a[i][c].abs().total_cmp(&a[j][c].abs()))?;
        if a[piv][c].abs() < 1e-300 {
            return None;
        }
        a.swap(c, piv);
        let pivot = a[c].clone();
        for (r, row) in a.iter_mut().enumerate() {
            if r != c {
                let k = row[c] / pivot[c];
                for (x, p) in row.iter_mut().zip(&pivot).skip(c) {
                    *x -= k * p
                }
            }
        }
    }
    let out: Vec<f64> = (0..n).map(|i| a[i][n] / a[i][i]).collect();
    out.iter().all(|v| v.is_finite()).then_some(out)
}
fn eval(c: &[f64], t: f64) -> f64 {
    c.iter().rev().fold(0., |acc, k| acc * t + k)
}

/// The polynomial baseline of `order` under the trace, one value per data
/// point (`None` for a trace that cannot be corrected).
pub fn polynomial(s: &Spectrum, order: usize) -> Option<Vec<f64>> {
    if !editable(s) {
        return None;
    }
    let order = order.min(MAX_ORDER);
    let x = xs(s);
    let y0 = ys(s);
    let (lo, hi) = x.iter().fold((f64::INFINITY, f64::NEG_INFINITY), |(a, b), &v| (a.min(v), b.max(v)));
    let span = (hi - lo).max(1e-300);
    let keep: Vec<usize> = (0..x.len()).filter(|&i| y0[i].is_finite()).collect();
    if keep.len() <= order {
        return None;
    }
    let t: Vec<f64> = keep.iter().map(|&i| (x[i] - lo) / span * 2. - 1.).collect();
    let y: Vec<f64> = keep.iter().map(|&i| y0[i]).collect();
    let down = s.inverted;
    // Asymmetric weights: a point on the peak side of the curve counts a
    // thousandth of one under it, so the curve settles under the peaks.
    let mut w = vec![1f64; y.len()];
    let mut c = fit(&t, &y, &w, order)?;
    for _ in 0..60 {
        let next: Vec<f64> = y
            .iter()
            .zip(&t)
            .map(|(&yk, &tk)| {
                let b = eval(&c, tk);
                let over = if down { b - yk } else { yk - b };
                if over > 0. { 1e-3 } else { 1. }
            })
            .collect();
        if next == w {
            break;
        }
        w = next;
        c = fit(&t, &y, &w, order)?;
    }
    Some(x.iter().map(|&xi| eval(&c, (xi - lo) / span * 2. - 1.)).collect())
}

/// The trace's mean around `x`: ±0.5 % of the x range, at least the
/// nearest point.
fn level_at(s: &Spectrum, x: f64) -> f64 {
    let (lo, hi) = s.x_range();
    let w = (hi - lo).abs() * 0.005;
    let near: Vec<f64> = s.xy().filter(|p| (p.0 - x).abs() <= w && p.1.is_finite()).map(|p| p.1).collect();
    if near.is_empty() {
        s.value_at(x)
    } else {
        near.iter().sum::<f64>() / near.len() as f64
    }
}
/// The baseline through points `at` (x values): straight lines between
/// them, level beyond the outermost ones. Needs at least one point.
pub fn through_points(s: &Spectrum, at: &[f64]) -> Option<Vec<f64>> {
    if !editable(s) || at.is_empty() {
        return None;
    }
    let mut knots: Vec<(f64, f64)> = at.iter().filter(|x| x.is_finite()).map(|&x| (x, level_at(s, x))).collect();
    knots.sort_by(|a, b| a.0.total_cmp(&b.0));
    knots.dedup_by(|a, b| a.0 == b.0);
    let first = *knots.first()?;
    let last = *knots.last()?;
    Some(
        xs(s)
            .into_iter()
            .map(|x| {
                if x <= first.0 {
                    first.1
                } else if x >= last.0 {
                    last.1
                } else {
                    let k = knots.partition_point(|p| p.0 <= x).clamp(1, knots.len() - 1);
                    let (a, b) = (knots[k - 1], knots[k]);
                    a.1 + (b.1 - a.1) * (x - a.0) / (b.0 - a.0)
                }
            })
            .collect(),
    )
}
/// Subtracts `base` from the trace: the baseline then lies at 0, or at its
/// mean level for a spectrum whose peaks point down.
pub fn subtract(s: &mut Spectrum, base: &[f64]) -> bool {
    let y = ys(s);
    if base.len() != y.len() || !base.iter().all(|b| b.is_finite()) {
        return false;
    }
    let level = if s.inverted { base.iter().sum::<f64>() / base.len() as f64 } else { 0. };
    let out: Vec<f64> = y.iter().zip(base).map(|(y, b)| if y.is_finite() { y - b + level } else { *y }).collect();
    set_ys(s, &out);
    s.y_view = None;
    true
}
/// Polynomial baseline correction of `order`.
pub fn correct_polynomial(s: &mut Spectrum, order: usize) -> bool {
    polynomial(s, order).is_some_and(|b| subtract(s, &b))
}
/// Baseline correction through the spectrum's baseline points (which are
/// then cleared).
pub fn correct_points(s: &mut Spectrum) -> bool {
    let at = s.baseline.clone();
    let ok = through_points(s, &at).is_some_and(|b| subtract(s, &b));
    if ok {
        s.baseline.clear()
    }
    ok
}
/// Adds a baseline point at `x`, or removes the one within `tol` of it.
/// Returns true when one was added.
pub fn toggle_point(s: &mut Spectrum, x: f64, tol: f64) -> bool {
    if let Some(k) = s.baseline.iter().position(|b| (b - x).abs() <= tol) {
        s.baseline.remove(k);
        return false;
    }
    if s.baseline.len() >= MAX_POINTS || !x.is_finite() {
        return false;
    }
    s.baseline.push(x);
    s.baseline.sort_by(f64::total_cmp);
    true
}
/// Baseline points at the quietest place of each of `n` equal parts of
/// the x range (the place where the trace changes least).
pub fn auto_points(s: &Spectrum, n: usize) -> Vec<f64> {
    if !editable(s) {
        return vec![];
    }
    let pts: Vec<(f64, f64)> = s.xy().filter(|p| p.1.is_finite()).collect();
    let n = n.clamp(2, MAX_POINTS).min(pts.len());
    let mut out = vec![];
    for k in 0..n {
        let (a, b) = (k * pts.len() / n, ((k + 1) * pts.len() / n).min(pts.len()));
        let part = &pts[a..b];
        // The point with the smallest local spread, then the lowest (the
        // highest for downward peaks).
        let spread = |i: usize| {
            let w = &part[i.saturating_sub(2)..(i + 3).min(part.len())];
            let (lo, hi) = w.iter().fold((f64::INFINITY, f64::NEG_INFINITY), |(l, h), p| (l.min(p.1), h.max(p.1)));
            (hi - lo, if s.inverted { -part[i].1 } else { part[i].1 })
        };
        if let Some(i) = (0..part.len()).min_by(|&i, &j| spread(i).partial_cmp(&spread(j)).unwrap_or(std::cmp::Ordering::Equal)) {
            out.push(part[i].0)
        }
    }
    out
}

/// Savitzky–Golay smoothing (quadratic) over `width` points (odd, 5 to 51).
pub fn smooth(s: &mut Spectrum, width: usize) -> bool {
    if !editable(s) {
        return false;
    }
    let w = (width.clamp(*SMOOTH_RANGE.start(), *SMOOTH_RANGE.end()) | 1) as i64;
    let m = w / 2;
    let y = ys(s);
    if (y.len() as i64) < w {
        return false;
    }
    // Quadratic Savitzky–Golay weights: (3m(m+1) − 1 − 5i²) / norm.
    let norm = ((2 * m + 1) * (4 * m * m + 4 * m - 3)) as f64 / 3.;
    let weight = |i: i64| (3 * m * (m + 1) - 1 - 5 * i * i) as f64 / norm;
    let n = y.len() as i64;
    let out: Vec<f64> = (0..n)
        .map(|k| {
            if !y[k as usize].is_finite() {
                return y[k as usize];
            }
            // Near the ends the window is mirrored.
            (-m..=m)
                .map(|i| {
                    let mut j = k + i;
                    if j < 0 {
                        j = -j
                    }
                    if j >= n {
                        j = 2 * (n - 1) - j
                    }
                    let v = y[j.clamp(0, n - 1) as usize];
                    weight(i) * if v.is_finite() { v } else { y[k as usize] }
                })
                .sum()
        })
        .collect();
    set_ys(s, &out);
    true
}
/// The points with x between `a` and `b` (any order), as indices.
fn range(s: &Spectrum, a: f64, b: f64) -> Vec<usize> {
    let (lo, hi) = (a.min(b), a.max(b));
    s.xy().enumerate().filter(|(_, p)| p.0 >= lo && p.0 <= hi).map(|(i, _)| i).collect()
}
/// Replaces the trace between `a` and `b` by the straight line between the
/// trace just outside the range (a peak cut out). Needs a point inside.
pub fn flatten(s: &mut Spectrum, a: f64, b: f64) -> bool {
    if !(editable(s) && a.is_finite() && b.is_finite()) || a == b {
        return false;
    }
    let inside = range(s, a, b);
    let (Some(&first), Some(&last)) = (inside.first(), inside.last()) else { return false };
    let x = xs(s);
    let mut y = ys(s);
    let n = y.len();
    let (i0, i1) = (first.saturating_sub(1), (last + 1).min(n - 1));
    let (x0, y0, x1, y1) = (x[i0], y[i0], x[i1], y[i1]);
    for i in first..=last {
        y[i] = if x1 != x0 && y0.is_finite() && y1.is_finite() {
            y0 + (y1 - y0) * (x[i] - x0) / (x1 - x0)
        } else if y0.is_finite() {
            y0
        } else {
            0.
        }
    }
    set_ys(s, &y);
    s.peaks.retain(|p| p.x < a.min(b) || p.x > a.max(b));
    true
}
/// Keeps only the data between `a` and `b`; peaks, integrals and baseline
/// points outside go and the view fits the rest. Needs two points inside.
pub fn crop(s: &mut Spectrum, a: f64, b: f64) -> bool {
    if s.matrix.is_some() || !(a.is_finite() && b.is_finite()) {
        return false;
    }
    let (lo, hi) = (a.min(b), a.max(b));
    let inside = range(s, lo, hi);
    if inside.len() < 2 || inside.len() == s.count() {
        return false;
    }
    if s.points.is_empty() {
        let (i0, i1) = (inside[0], *inside.last().unwrap());
        s.x_first += s.x_step * i0 as f64;
        s.ys = s.ys[i0..=i1].to_vec();
    } else {
        s.points.retain(|p| p[0] >= lo && p[0] <= hi)
    }
    s.peaks.retain(|p| p.x >= lo && p.x <= hi);
    s.integrals.retain(|g| g.lo() >= lo && g.hi() <= hi);
    s.baseline.retain(|x| *x >= lo && *x <= hi);
    s.y_view = None;
    s.full_view();
    true
}
/// Sets the y of the data point nearest `x` (a stick or an uneven point;
/// an evenly spaced trace changes the nearest value).
pub fn set_point(s: &mut Spectrum, x: f64, y: f64) -> bool {
    if s.matrix.is_some() || !(x.is_finite() && y.is_finite()) || s.count() == 0 {
        return false;
    }
    let k = nearest(s, x);
    if s.points.is_empty() {
        s.ys[k] = y
    } else {
        s.points[k][1] = y
    }
    true
}
/// Deletes the stick or uneven point nearest `x` (an evenly spaced trace
/// has no points of its own to delete: use Flatten). Keeps one point.
pub fn delete_point(s: &mut Spectrum, x: f64) -> bool {
    if s.points.len() < 2 || !x.is_finite() || s.matrix.is_some() {
        return false;
    }
    let k = nearest(s, x);
    let gone = s.points.remove(k)[0];
    s.peaks.retain(|p| p.x != gone);
    true
}
fn nearest(s: &Spectrum, x: f64) -> usize {
    s.xy().enumerate().min_by(|a, b| (a.1 .0 - x).abs().total_cmp(&(b.1 .0 - x).abs())).map_or(0, |p| p.0)
}

// ------------------------------------------------------------ Baseline tool

/// Baseline tool: a click on a spectrum places a baseline point there (or
/// removes the point under it); a drag across a range flattens the trace
/// there.
pub fn gesture(d: &mut Doc, ids: &mut Selection, p: V, q: V, zoom: f32) {
    let Some(i) = crate::spectrum_ext::spectrum_at(d, p) else { return };
    let f = &d.figures[i];
    let Some(s) = f.spectrum.as_deref() else { return };
    if !editable(s) {
        ids.figures = vec![i];
        return;
    }
    let l = layout(f, s);
    let (a, b) = (l.local(p), l.local(q));
    let click = (b - a).length() * zoom.max(0.05) < 4.;
    let clamp = |u: f32| u.clamp(l.left, l.right);
    let mut s = s.clone();
    if click {
        // Within 6 screen pixels of a point removes it.
        let tol = (l.x_at(l.left + 6. / zoom.max(0.05)) - l.x_at(l.left)).abs();
        toggle_point(&mut s, l.x_at(clamp(a.x)), tol);
    } else if !flatten(&mut s, l.x_at(clamp(a.x)), l.x_at(clamp(b.x))) {
        return;
    }
    d.figures[i].spectrum = Some(Box::new(s));
    ids.figures = vec![i];
}
/// Canvas overlay: the baseline points of the selected spectra (of every
/// spectrum with the Baseline tool), the line through them, and the range
/// being dragged.
pub fn paint(e: &Editor, painter: &Painter, o: Pos2, z: f32, q: V) {
    let tool = e.tool == crate::editor::Tool::Baseline;
    for (i, f) in e.doc.figures.iter().enumerate() {
        let Some(s) = f.spectrum.as_deref() else { continue };
        if s.baseline.is_empty() || !(tool || e.selection.figures.contains(&i)) {
            continue;
        }
        let l = layout(f, s);
        let (lo, hi) = (l.x0.min(l.x1), l.x0.max(l.x1));
        let pts: Vec<Pos2> = s
            .baseline
            .iter()
            .filter(|x| (lo..=hi).contains(*x))
            .map(|&x| o + l.world(vec2(l.u(x), l.v(level_at(s, x)))) * z)
            .collect();
        let teal = Color32::from_rgb(0, 118, 108);
        if pts.len() > 1 {
            painter.add(Shape::line(pts.clone(), Stroke::new(1., teal.gamma_multiply(0.7))));
        }
        for p in pts {
            painter.add(Shape::convex_polygon(
                vec![p + vec2(0., -4.), p + vec2(4., 0.), p + vec2(0., 4.), p + vec2(-4., 0.)],
                teal,
                Stroke::new(1., Color32::WHITE),
            ));
        }
    }
    if !tool {
        return;
    }
    let Some(p) = e.start else { return };
    let Some(i) = crate::spectrum_ext::spectrum_at(&e.doc, p) else { return };
    let f = &e.doc.figures[i];
    let Some(s) = f.spectrum.as_deref() else { return };
    let l = layout(f, s);
    let (a, b) = (l.local(p).x.clamp(l.left, l.right), l.local(q).x.clamp(l.left, l.right));
    if (a - b).abs() * z < 4. {
        return;
    }
    let quad = [vec2(a, l.top), vec2(b, l.top), vec2(b, l.bottom), vec2(a, l.bottom)].map(|v| o + l.world(v) * z);
    painter.add(Shape::convex_polygon(quad.to_vec(), Color32::from_rgba_unmultiplied(200, 120, 0, 36), Stroke::new(1., Color32::from_rgb(200, 120, 0))));
}

// ------------------------------------------------------------ Spectrum bar

/// The Baseline and trace section of the Spectrum bar. Edits `s` in place;
/// returns the action name of an edit.
pub fn bar(ui: &mut Ui, s: &mut Spectrum) -> Option<&'static str> {
    let mut done = None;
    CollapsingHeader::new("Baseline and trace").id_salt("spectrum_baseline").show(ui, |ui| {
        let can = editable(s);
        ui.horizontal_wrapped(|ui| {
            let id = Id::new("spectrum_baseline_order");
            let mut order: usize = ui.data(|m| m.get_temp(id)).unwrap_or(3);
            ui.label("Baseline");
            ui.add(DragValue::new(&mut order).range(0..=MAX_ORDER).prefix("polynomial order "));
            ui.data_mut(|m| m.insert_temp(id, order));
            if ui.add_enabled(can, Button::new("Subtract polynomial")).clicked() && correct_polynomial(s, order) {
                done = Some("Baseline Correction")
            }
            ui.separator();
            ui.label(format!("{} baseline point{}", s.baseline.len(), if s.baseline.len() == 1 { "" } else { "s" }));
            if ui.add_enabled(can && !s.baseline.is_empty(), Button::new("Subtract through points")).clicked() && correct_points(s) {
                done = Some("Baseline Correction")
            }
            if ui.add_enabled(can, Button::new("Auto points")).on_hover_text("Place a point at the quietest place of each tenth of the range").clicked() {
                s.baseline = auto_points(s, 10);
                done = Some("Baseline Points")
            }
            if ui.add_enabled(!s.baseline.is_empty(), Button::new("Clear points")).clicked() {
                s.baseline.clear();
                done = Some("Baseline Points")
            }
        });
        ui.horizontal_wrapped(|ui| {
            let id = Id::new("spectrum_smooth_width");
            let mut width: usize = ui.data(|m| m.get_temp(id)).unwrap_or(9);
            ui.add(DragValue::new(&mut width).range(SMOOTH_RANGE).prefix("Smooth over ").suffix(" points"));
            ui.data_mut(|m| m.insert_temp(id, width | 1));
            if ui.add_enabled(can, Button::new("Smooth")).clicked() && smooth(s, width) {
                done = Some("Smooth Spectrum")
            }
            ui.separator();
            let id = Id::new("spectrum_edit_range");
            let mut r: [f64; 2] = ui.data(|m| m.get_temp(id)).unwrap_or(s.view);
            ui.label("Range");
            ui.add(DragValue::new(&mut r[0]).max_decimals(4));
            ui.label("to");
            ui.add(DragValue::new(&mut r[1]).max_decimals(4));
            ui.data_mut(|m| m.insert_temp(id, r));
            if ui.add_enabled(can, Button::new("Flatten")).on_hover_text("Replace the trace in the range by a straight line").clicked() && flatten(s, r[0], r[1]) {
                done = Some("Flatten Spectrum")
            }
            if ui.button("Crop").on_hover_text("Keep only the data in the range").clicked() && crop(s, r[0], r[1]) {
                done = Some("Crop Spectrum")
            }
        });
        if !s.points.is_empty() {
            ui.horizontal_wrapped(|ui| {
                let id = Id::new("spectrum_edit_point");
                let mut pt: [f64; 2] = ui.data(|m| m.get_temp(id)).unwrap_or([s.view[0], 0.]);
                ui.label(if s.sticks { "Stick at" } else { "Point at" });
                ui.add(DragValue::new(&mut pt[0]).max_decimals(4));
                ui.label("height");
                ui.add(DragValue::new(&mut pt[1]).max_decimals(4));
                ui.data_mut(|m| m.insert_temp(id, pt));
                if ui.button("Set").clicked() && set_point(s, pt[0], pt[1]) {
                    done = Some("Edit Spectrum Point")
                }
                if ui.button("Delete").clicked() && delete_point(s, pt[0]) {
                    done = Some("Delete Spectrum Point")
                }
                ui.label(format!("nearest: {}", fmt(s.xy().map(|p| p.0).min_by(|a, b| (a - pt[0]).abs().total_cmp(&(b - pt[0]).abs())).unwrap_or(0.), 4)));
            });
        }
    });
    done
}

/// Runs a baseline or smoothing command on spectrum figure `i` as one undo
/// step (the context menu).
pub fn run(e: &mut Editor, i: usize, what: Op) {
    let mut d = e.doc.clone();
    let Some(s) = d.figures.get_mut(i).and_then(|f| f.spectrum.as_deref_mut()) else { return };
    let (ok, name) = match what {
        Op::Polynomial(k) => (correct_polynomial(s, usize::from(k)), "Baseline Correction"),
        Op::Points => (correct_points(s), "Baseline Correction"),
        Op::Smooth => (smooth(s, 9), "Smooth Spectrum"),
    };
    if ok {
        e.cmds.action = Some(name.into());
        e.change(d)
    }
}
/// Context menu commands.
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum Op {
    Polynomial(u8),
    Points,
    Smooth,
}
