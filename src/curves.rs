//! Curves (WP-C): Bézier curves drawn with the Pen tool, Edit Curve, and the
//! Curves-menu styles that are not plain pen settings (arrowheads on lines
//! and curves, Doubled, Closed, Shaded, Faded).
//!
//! A curve is a [`Figure`] of kind [`FigureKind::Curve`]. Its `vertices`
//! are cubic Bézier control points in the figure's local frame, in the order
//! anchor, out-handle, in-handle, anchor, …, so `3n - 2` points describe `n`
//! anchors. Moving, rotating and scaling the figure maps the frame, which
//! keeps the control points with it.
use crate::{
    editor::{hit_zoom, Editor, Hit},
    figures::{Figure, FigureKind, Pen, Tip},
    model::{segment, Doc},
    render::{Mark, BLUE},
    selection::Selection,
};
use eframe::egui::*;
use emath::Vec2 as V;

/// Anchors of a control-point list.
pub fn anchors(ctrl: &[V]) -> usize {
    ctrl.len().div_ceil(3)
}
/// Local control points: `3n - 2` finite points (n ≥ 2) inside the frame.
pub fn valid_points(v: &[V]) -> bool {
    valid_points_len(v.len())
        && v.iter().all(|p| p.is_finite() && p.abs().max_elem() <= 1.0001)
}
/// True when `n` control points describe a curve (`3k - 2`, k ≥ 2).
pub fn valid_points_len(n: usize) -> bool {
    (4..=3 * 256).contains(&n) && (n - 1).is_multiple_of(3)
}
fn cubic(p: [V; 4], t: f32) -> V {
    let s = 1. - t;
    p[0] * (s * s * s) + p[1] * (3. * s * s * t) + p[2] * (3. * s * t * t) + p[3] * (t * t * t)
}
/// Polyline through the curve; `closed` adds a smooth closing segment from
/// the last anchor back to the first.
pub fn sample(c: &[V], closed: bool) -> Vec<V> {
    if c.len() < 4 {
        return c.to_vec();
    }
    let mut segs: Vec<[V; 4]> = c
        .chunks(3)
        .zip(c.chunks(3).skip(1))
        .map(|(a, b)| [a[0], a[1], a[2], b[0]])
        .collect();
    if closed {
        let (first, last) = (c[0], c[c.len() - 1]);
        segs.push([
            last,
            last + (last - c[c.len() - 2]),
            first - (c[1] - first),
            first,
        ])
    }
    let mut out = vec![c[0]];
    for s in segs {
        // Up to 24 points per segment, fewer for short ones: ChemDraw
        // outlines have hundreds of small segments, drawn and filled every
        // frame (round-6 review).
        let len = (s[1] - s[0]).length() + (s[2] - s[1]).length() + (s[3] - s[2]).length();
        let n = if len.is_finite() { (len / 1.5).ceil().clamp(4., 24.) as usize } else { 24 };
        for k in 1..=n {
            out.push(cubic(s, k as f32 / n as f32))
        }
    }
    out
}
/// Moves the control points of curve `f` to the world points `pts`,
/// re-fitting the frame around them along its current axes.
pub fn set_world(f: &mut Figure, pts: &[V]) {
    let (x, y) = (f.x.normalized(), f.y.normalized());
    let local: Vec<V> = pts
        .iter()
        .map(|&v| vec2(x.dot(v - f.center), y.dot(v - f.center)))
        .collect();
    let mut b = Rect::NOTHING;
    for v in &local {
        b.extend_with(v.to_pos2())
    }
    let mid = b.center().to_vec2();
    let r = (b.size() * 0.5).max(V::splat(1.));
    f.vertices = local.iter().map(|&v| (v - mid) / r).collect();
    f.center += x * mid.x + y * mid.y;
    f.x = x * r.x;
    f.y = y * r.y;
}
/// A curve figure through the world control points `pts`.
pub fn new_curve(pts: &[V], pen: Pen) -> Figure {
    let mut f = Figure::new(FigureKind::Curve, pts[0], pts[0] + vec2(2., 2.), pen);
    f.x = vec2(1., 0.);
    f.y = vec2(0., 1.);
    set_world(&mut f, pts);
    f
}
fn dir(v: V) -> V {
    if v.length() < 1e-6 {
        vec2(1., 0.)
    } else {
        v.normalized()
    }
}
/// The two parallel strokes of a Doubled line.
pub fn doubled(path: &[V], width: f32) -> Vec<Vec<V>> {
    let s = (width * 1.1).max(1.6);
    let n = path.len();
    let normal = |k: usize| {
        let a = dir(path[k.min(n - 1)] - path[k.saturating_sub(1)]);
        let b = dir(path[(k + 1).min(n - 1)] - path[k]);
        let t = if k == 0 {
            b
        } else if k == n - 1 {
            a
        } else {
            dir(a + b)
        };
        vec2(-t.y, t.x)
    };
    let normals: Vec<V> = (0..n).map(normal).collect();
    [-1., 1.]
        .iter()
        .map(|&side| {
            path.iter()
                .zip(&normals)
                .map(|(&p, &m)| p + m * s * side)
                .collect()
        })
        .collect()
}
/// Shortens `pts` by `cut` at its end.
fn trim_end(pts: &mut Vec<V>, mut cut: f32) {
    while pts.len() >= 2 && cut > 0. {
        let n = pts.len();
        let seg = (pts[n - 1] - pts[n - 2]).length();
        if seg > cut {
            pts[n - 1] = pts[n - 1] + (pts[n - 2] - pts[n - 1]) * (cut / seg);
            return;
        }
        cut -= seg;
        if n == 2 {
            return;
        }
        pts.pop();
    }
}
/// Arrowhead marks for the open path of a line or curve with Curves-menu
/// arrowheads; the path is shortened so the stroke does not poke through
/// a full head.
pub fn tips(paths: &mut [Vec<V>], pen: &Pen) -> Vec<Mark> {
    let mut out = vec![];
    let [path] = paths else { return out };
    if path.len() < 2 || pen.start == Tip::None && pen.end == Tip::None {
        return out;
    }
    let h = 7. + 2.2 * pen.width;
    let w = h * 0.42;
    for (tip, at_end) in [(pen.end, true), (pen.start, false)] {
        if tip == Tip::None {
            continue;
        }
        if !at_end {
            path.reverse()
        }
        let end = path[path.len() - 1];
        // Direction from a point at least half a head back.
        let back = path
            .iter()
            .rev()
            .find(|&&p| (end - p).length() >= h * 0.5)
            .copied()
            .unwrap_or(path[0]);
        let d = dir(end - back);
        let base = end - d * h;
        let left = vec2(d.y, -d.x) * w;
        let tri = match tip {
            Tip::Left => vec![end, base + left, base, end],
            Tip::Right => vec![end, base, base - left, end],
            _ => vec![end, base + left, base - left, end],
        };
        if tip == Tip::Full {
            trim_end(path, h * 0.6)
        }
        out.push(Mark::Path(
            tri,
            Pen {
                filled: true,
                fill: pen.rgb,
                opacity: 100,
                outline: false,
                doubled: false,
                ..*pen
            },
        ));
        if !at_end {
            path.reverse()
        }
    }
    out
}

// ------------------------------------------------------------ editing

/// Index of the control point of `f` within 7 screen pixels of `p`.
fn control_at(f: &Figure, p: V, zoom: f32) -> Option<usize> {
    let w = f.world_vertices();
    (0..w.len())
        .filter(|&k| (w[k] - p).length() * zoom <= 7.)
        .min_by(|&a, &b| {
            // Anchors win over handles lying on them.
            let key = |k: usize| ((w[k] - p).length(), !k.is_multiple_of(3));
            key(a).1.cmp(&key(b).1).then(key(a).0.total_cmp(&key(b).0))
        })
}
/// Removes anchor `k` (and its handles); a curve keeps at least 2 anchors.
fn remove_anchor(w: &mut Vec<V>, k: usize) -> bool {
    let n = anchors(w);
    if n <= 2 {
        return false;
    }
    let i = 3 * k;
    let range = if k == 0 {
        0..3
    } else if k == n - 1 {
        i - 2..i + 1
    } else {
        i - 1..i + 2
    };
    w.drain(range);
    true
}
/// Appends an anchor at `p` whose incoming handle is `handle`; the last
/// anchor's outgoing handle continues its incoming one smoothly.
fn append(w: &mut Vec<V>, p: V, handle: V) {
    let n = w.len();
    let last = w[n - 1];
    let out = last + (last - w[n - 2]);
    w.extend([out, handle, p]);
}
/// Edit Curve: drag an anchor (with its handles) or a handle (the opposite
/// handle follows, keeping the curve smooth); `remove`-click an anchor to
/// delete it; click empty space to append a segment. Returns false when
/// the gesture is not about the curve.
pub fn edit(f: &mut Figure, p: V, q: V, remove: bool, zoom: f32) -> bool {
    let mut w = f.world_vertices();
    if w.len() < 4 {
        return false;
    }
    let click = (q - p).length() * zoom < 4.;
    if let Some(k) = control_at(f, p, zoom) {
        if click {
            if remove && k.is_multiple_of(3) && remove_anchor(&mut w, k / 3) {
                set_world(f, &w);
            }
            return true;
        }
        let delta = q - p;
        if k.is_multiple_of(3) {
            for j in k.saturating_sub(1)..(k + 2).min(w.len()) {
                w[j] += delta
            }
        } else {
            // Handle k belongs to the anchor next to it.
            let (anchor, opposite) = if k % 3 == 1 {
                (k - 1, k.checked_sub(2))
            } else {
                (k + 1, Some(k + 2).filter(|&o| o < w.len()))
            };
            w[k] = q;
            if let Some(o) = opposite {
                let a = w[anchor];
                let len = (w[o] - a).length();
                if len > 0.5 && (q - a).length() > 0.5 {
                    w[o] = a - (q - a).normalized() * len
                }
            }
        }
        set_world(f, &w);
        return true;
    }
    let on_curve = f
        .paths()
        .iter()
        .any(|line| line.windows(2).any(|s| segment(p, s[0], s[1]) * zoom <= 6.));
    if click && !on_curve && !remove && !f.pen.closed {
        append(&mut w, q, q);
        set_world(f, &w);
        return true;
    }
    false
}
fn curve_index(d: &Doc, s: &Selection) -> Option<usize> {
    match s.figures[..] {
        [i] if s.len() == 1 && d.figures.get(i).is_some_and(|f| f.kind == FigureKind::Curve) => {
            Some(i)
        }
        _ => None,
    }
}
/// Pen tools. Draw Curve: drag to start a curve, then each press-drag adds
/// an anchor (the drag sets its direction handle); click the first anchor to
/// close the curve. Edit Curve: see [`edit`]; clicking a curve selects it.
/// Alt+Shift+click on an anchor removes that segment with either tool.
pub fn gesture(ed: &Editor, edit_mode: bool, d: &mut Doc, ids: &mut Selection, p: V, q: V) {
    let zoom = ed.zoom;
    let click = (q - p).length() * zoom < 4.;
    let m = ed.frame.mods;
    let remove = m.alt && m.shift;
    let active = curve_index(d, &ed.selection);
    if remove && click {
        let target = active
            .into_iter()
            .chain((0..d.figures.len()).rev())
            .find(|&i| {
                d.figures[i].kind == FigureKind::Curve
                    && control_at(&d.figures[i], p, zoom).is_some_and(|k| k.is_multiple_of(3))
            });
        if let Some(i) = target {
            let f = &mut d.figures[i];
            let k = control_at(f, p, zoom).unwrap_or(0) / 3;
            let mut w = f.world_vertices();
            if remove_anchor(&mut w, k) {
                set_world(f, &w);
                ids.figures = vec![i];
            } else {
                crate::groups::remove_object(d, crate::groups::Kind::Figure, i);
            }
        }
        return;
    }
    if edit_mode {
        let free = matches!(hit_zoom(d, p, zoom), Hit::Empty | Hit::Graphic(_));
        if let Some(i) = active {
            if free && edit(&mut d.figures[i], p, q, false, zoom) {
                ids.figures = vec![i];
                return;
            }
        }
        if let Some(i) = (0..d.figures.len())
            .rev()
            .find(|&i| d.figures[i].kind == FigureKind::Curve && d.figures[i].touches(p))
        {
            ids.figures = vec![i]
        }
        return;
    }
    if let Some(i) = active.filter(|&i| !d.figures[i].pen.closed) {
        let f = &mut d.figures[i];
        let mut w = f.world_vertices();
        if click && anchors(&w) >= 3 && (w[0] - p).length() * zoom <= 7. {
            f.pen.closed = true;
        } else if click && (w[w.len() - 1] - p).length() * zoom <= 7. {
            // A second click on the last anchor finishes the curve.
            return;
        } else {
            append(&mut w, p, if click { p } else { p - (q - p) });
            set_world(f, &w);
        }
        ids.figures = vec![i];
        return;
    }
    if click {
        return;
    }
    let pts = [p, p + (q - p) / 3., p + (q - p) * (2. / 3.), q];
    let mut pen = ed.pen;
    pen.closed = false;
    d.figures.push(new_curve(&pts, pen));
    ids.figures = vec![d.figures.len() - 1];
}
/// Anchors (squares), handles (dots) and handle lines of a curve being drawn
/// or edited.
pub fn paint_handles(f: &Figure, painter: &Painter, o: Pos2, z: f32) {
    let w = f.world_vertices();
    let at = |v: V| o + v * z;
    for k in 0..w.len() {
        if k.is_multiple_of(3) {
            painter.rect_filled(Rect::from_center_size(at(w[k]), Vec2::splat(7.)), 1., BLUE);
        } else {
            let anchor = if k % 3 == 1 { k - 1 } else { k + 1 };
            painter.line_segment([at(w[anchor]), at(w[k])], Stroke::new(1., BLUE.gamma_multiply(0.6)));
            painter.circle_filled(at(w[k]), 3.2, BLUE);
        }
    }
}

// ------------------------------------------------------------ Curves menu

/// Curves-menu styles handled here.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Style {
    Closed,
    Doubled,
    Shaded,
    Faded,
    /// Arrowhead at the start (`true`) or end.
    Tip(bool, Tip),
}
/// True when every selected figure already has the style (the menu shows a
/// check and choosing it again turns it off).
pub fn all_on(d: &Doc, s: &Selection, style: Style) -> bool {
    let figs: Vec<&Figure> = s.figures.iter().filter_map(|&i| d.figures.get(i)).collect();
    let arrows: Vec<&crate::arrows::Shaft> = s.arrows.iter().filter_map(|&i| d.arrows.get(i)).collect();
    if figs.is_empty() && arrows.is_empty() {
        return false;
    }
    figs.iter().all(|f| on(&f.pen, style))
        && arrows.iter().all(|a| match style {
            Style::Tip(start, tip) => arrow_tip(a, start) == tip,
            _ => false,
        })
}
fn on(p: &Pen, style: Style) -> bool {
    match style {
        Style::Closed => p.closed,
        Style::Doubled => p.doubled,
        Style::Shaded => p.filled && p.shade == crate::figures::Shade::Shaded,
        Style::Faded => p.filled && p.shade == crate::figures::Shade::Faded,
        Style::Tip(true, t) => p.start == t,
        Style::Tip(false, t) => p.end == t,
    }
}
fn arrow_tip(a: &crate::arrows::Shaft, start: bool) -> Tip {
    use crate::arrows::Half;
    if start && !a.5.both {
        return Tip::None;
    }
    match a.5.half {
        Half::Full => Tip::Full,
        Half::Left => Tip::Left,
        Half::Right => Tip::Right,
    }
}
/// Applies (or, when every selected object has it, removes) a Curves-menu
/// style on the selected figures and arrows.
pub fn apply(d: &mut Doc, s: &Selection, style: Style) {
    use crate::figures::Shade;
    let off = all_on(d, s, style);
    for &i in &s.figures {
        let Some(f) = d.figures.get_mut(i) else { continue };
        let p = &mut f.pen;
        match style {
            Style::Closed => p.closed = !off,
            Style::Doubled => p.doubled = !off,
            Style::Shaded | Style::Faded => {
                p.filled = !off;
                p.shade = match (off, style) {
                    (true, _) => Shade::Flat,
                    (_, Style::Shaded) => Shade::Shaded,
                    _ => Shade::Faded,
                };
                if !off && p.fill == Pen::default().fill {
                    p.fill = p.rgb
                }
            }
            Style::Tip(start, t) => {
                let t = if off { Tip::None } else { t };
                if start {
                    p.start = t
                } else {
                    p.end = t
                }
            }
        }
    }
    if let Style::Tip(start, t) = style {
        use crate::arrows::Half;
        for &i in &s.arrows {
            let Some(a) = d.arrows.get_mut(i) else { continue };
            let half = match t {
                Tip::Left => Half::Left,
                Tip::Right => Half::Right,
                _ => Half::Full,
            };
            if start {
                a.5.both = !off;
                if !off {
                    a.5.half = half
                }
            } else if !off {
                a.5.half = half
            }
        }
    }
}
impl Editor {
    pub fn curve_style(&mut self, style: Style) {
        let mut d = self.doc.clone();
        apply(&mut d, &self.selection, style);
        self.cmds.action = Some("Curve Style".into());
        self.change(d)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::editor::Tool;
    use crate::figures::Shade;

    fn line(pen: Pen) -> Figure {
        Figure::new(FigureKind::Line, vec2(0., 0.), vec2(100., 0.), pen)
    }
    fn doc_with(f: Figure) -> Doc {
        let mut d = Doc::default();
        d.figures.push(f);
        d
    }
    fn pen_drag(e: &mut Editor, p: V, q: V) {
        let (d, ids) = e.gesture(e.tool, p, q, false);
        e.selection = ids;
        e.change(d)
    }

    #[test]
    fn full_arrow_at_end_exports_a_head_polygon() {
        let mut d = doc_with(line(Pen::default()));
        let s = Selection {
            figures: vec![0],
            ..Default::default()
        };
        apply(&mut d, &s, Style::Tip(false, Tip::Full));
        assert_eq!(d.figures[0].pen.end, Tip::Full);
        let svg = d.svg(false);
        roxmltree::Document::parse(&svg).unwrap();
        assert_eq!(svg.matches("<polygon").count(), 1, "{svg}");
        let m: Vec<Mark> = d.figures[0].marks().collect();
        let Some(Mark::Path(tri, _)) = m.iter().find(|m| matches!(m, Mark::Path(_, p) if p.filled)) else {
            panic!("no head")
        };
        assert!((tri[0] - vec2(100., 0.)).length() < 1e-3, "tip at the end");
        // The stroke stops short of the tip.
        let Mark::Path(stroke, _) = &m[0] else { panic!() };
        assert!(stroke[1].x < 99.);
        // Choosing it again removes it; half heads are one-sided.
        apply(&mut d, &s, Style::Tip(false, Tip::Full));
        assert_eq!(d.figures[0].pen.end, Tip::None);
        apply(&mut d, &s, Style::Tip(true, Tip::Left));
        let m: Vec<Mark> = d.figures[0].marks().collect();
        let Some(Mark::Path(tri, _)) = m.iter().find(|m| matches!(m, Mark::Path(_, p) if p.filled)) else {
            panic!("no half head")
        };
        assert!((tri[0] - vec2(0., 0.)).length() < 1e-3);
        assert!(tri.iter().all(|p| p.y <= 1e-3) || tri.iter().all(|p| p.y >= -1e-3));
        // CDXML round trip keeps the arrowheads.
        let back = Doc::parse(&d.cdxml(), "cdxml").unwrap();
        assert_eq!(back.figures[0].pen.start, Tip::Left);
    }
    #[test]
    fn doubled_draws_two_parallel_strokes() {
        let mut d = doc_with(line(Pen::default()));
        let s = Selection {
            figures: vec![0],
            ..Default::default()
        };
        apply(&mut d, &s, Style::Doubled);
        let m: Vec<Mark> = d.figures[0].marks().collect();
        let strokes: Vec<&Vec<V>> = m
            .iter()
            .filter_map(|m| match m {
                Mark::Path(p, pen) if pen.outline => Some(p),
                _ => None,
            })
            .collect();
        assert_eq!(strokes.len(), 2);
        let gap = strokes[0][0] - strokes[1][0];
        assert!(gap.x.abs() < 1e-3 && gap.y.abs() > 2.);
        assert!(((strokes[0][1] - strokes[0][0]).y).abs() < 1e-3, "parallel");
        assert_eq!(d.svg(false).matches("<polyline").count(), 2);
        let back = Doc::parse(&d.cdxml(), "cdxml").unwrap();
        assert!(back.figures[0].pen.doubled);
    }
    #[test]
    fn closed_shaded_and_faded() {
        let mut d = doc_with(Figure::new(FigureKind::Arc180, vec2(0., 0.), vec2(80., 40.), Pen::default()));
        let s = Selection {
            figures: vec![0],
            ..Default::default()
        };
        apply(&mut d, &s, Style::Closed);
        let m: Vec<Mark> = d.figures[0].marks().collect();
        let Mark::Path(p, _) = &m[0] else { panic!() };
        assert!((p[0] - p[p.len() - 1]).length() < 1e-3);
        apply(&mut d, &s, Style::Shaded);
        assert!(d.figures[0].pen.filled && d.figures[0].pen.shade == Shade::Shaded);
        let svg = d.svg(false);
        // Since R8-F Shaded is ChemDraw's shading, drawn as flat bands in
        // every renderer (it was a linear gradient, now Shade::Linear).
        assert!(!svg.contains("<linearGradient") && svg.matches("<polygon").count() >= 8, "{svg}");
        crate::style::parse_svg(&svg).unwrap();
        apply(&mut d, &s, Style::Faded);
        let pen = d.figures[0].pen;
        assert_eq!(pen.shade, Shade::Faded);
        let (f, plain) = (pen.fill_rgb(), pen.fill);
        assert!(f.iter().zip(plain).all(|(a, b)| *a >= b) && f != plain, "lighter tint");
        let back = Doc::parse(&d.cdxml(), "cdxml").unwrap();
        assert_eq!(back.figures[0].pen.shade, Shade::Faded);
        assert!(back.figures[0].pen.closed);
    }
    #[test]
    fn pen_tool_draws_appends_closes_and_removes() {
        let mut e = Editor {
            doc: Doc::default(),
            tool: Tool::Pen(false),
            ..Default::default()
        };
        // A click alone starts nothing.
        pen_drag(&mut e, vec2(0., 0.), vec2(0., 0.));
        assert!(e.doc.figures.is_empty());
        pen_drag(&mut e, vec2(0., 0.), vec2(60., 0.));
        assert_eq!(e.doc.figures.len(), 1);
        let f = &e.doc.figures[0];
        assert_eq!((f.kind, anchors(&f.vertices)), (FigureKind::Curve, 2));
        assert!(f.valid());
        // Press-drag adds a smooth anchor; its handle follows the drag.
        pen_drag(&mut e, vec2(120., 60.), vec2(150., 60.));
        let w = e.doc.figures[0].world_vertices();
        assert_eq!(anchors(&w), 3);
        assert!((w[6] - vec2(120., 60.)).length() < 1e-3);
        assert!((w[5] - vec2(90., 60.)).length() < 1e-3);
        pen_drag(&mut e, vec2(60., 120.), vec2(60., 120.));
        assert_eq!(anchors(&e.doc.figures[0].world_vertices()), 4);
        // Clicking the first anchor closes the curve.
        pen_drag(&mut e, vec2(0., 0.), vec2(0., 0.));
        assert!(e.doc.figures[0].pen.closed);
        assert!(e.doc.figures[0].is_closed());
        // Alt+Shift+click removes a segment.
        e.frame.mods = Modifiers {
            alt: true,
            shift: true,
            ..Default::default()
        };
        pen_drag(&mut e, vec2(120., 60.), vec2(120., 60.));
        let w = e.doc.figures[0].world_vertices();
        assert_eq!(anchors(&w), 3);
        assert!(!w.iter().step_by(3).any(|p| (*p - vec2(120., 60.)).length() < 1e-3));
        // Undo restores it.
        e.history(true);
        assert_eq!(anchors(&e.doc.figures[0].world_vertices()), 4);
        // The curve survives a save and a CDXML round trip.
        let json = serde_json::to_string(&e.doc).unwrap();
        assert_eq!(Doc::parse(&json, "bond").unwrap().figures, e.doc.figures);
        let back = Doc::parse(&e.doc.cdxml(), "cdxml").unwrap();
        let (a, b) = (back.figures[0].world_vertices(), e.doc.figures[0].world_vertices());
        assert_eq!(a.len(), b.len());
        // CDXML moves the drawing to the page origin; the shape is the same.
        let shift = a[0] - b[0];
        assert!(a.iter().zip(&b).all(|(p, q)| (*p - *q - shift).length() < 0.05));
        assert!(back.figures[0].pen.closed);
    }
    #[test]
    fn edit_curve_moves_anchors_and_handles_and_appends() {
        let pts = [vec2(0., 0.), vec2(20., -20.), vec2(40., -20.), vec2(60., 0.)];
        let mut f = new_curve(&pts, Pen::default());
        // Drag the end anchor: its handle moves with it.
        assert!(edit(&mut f, vec2(60., 0.), vec2(70., 10.), false, 1.));
        let w = f.world_vertices();
        assert!((w[3] - vec2(70., 10.)).length() < 1e-3 && (w[2] - vec2(50., -10.)).length() < 1e-3);
        // Click empty space: a new segment.
        assert!(edit(&mut f, vec2(140., 10.), vec2(140., 10.), false, 1.));
        let w = f.world_vertices();
        assert_eq!(anchors(&w), 3);
        // The middle anchor's handles stay opposite when one is dragged.
        assert!(edit(&mut f, w[4], vec2(90., 30.), false, 1.));
        let w = f.world_vertices();
        let (a, h1, h0) = (w[3], w[4], w[2]);
        assert!((h1 - a).normalized().dot((h0 - a).normalized()) < -0.999);
        // Shift-click (Edit points) removes an anchor.
        assert!(edit(&mut f, w[3], w[3], true, 1.));
        assert_eq!(anchors(&f.world_vertices()), 2);
        // Rotating the figure keeps its control points with it.
        let before = f.world_vertices();
        f.map(&|v: V| vec2(-v.y, v.x));
        let after = f.world_vertices();
        assert!(before
            .iter()
            .zip(&after)
            .all(|(b, a)| (vec2(-b.y, b.x) - *a).length() < 1e-3));
        assert!(f.valid());
    }
    #[test]
    fn edit_curve_tool_selects_and_edits() {
        let mut e = Editor {
            doc: doc_with(new_curve(
                &[vec2(0., 0.), vec2(20., -20.), vec2(40., -20.), vec2(60., 0.)],
                Pen::default(),
            )),
            tool: Tool::Pen(true),
            ..Default::default()
        };
        let on = sample(&e.doc.figures[0].world_vertices(), false)[12];
        pen_drag(&mut e, on, on);
        assert_eq!(e.selection.figures, vec![0]);
        pen_drag(&mut e, vec2(0., 0.), vec2(0., 30.));
        assert!((e.doc.figures[0].world_vertices()[0] - vec2(0., 30.)).length() < 1e-3);
    }
    #[test]
    fn add_frame_with_shadow() {
        let mut e = Editor::default();
        e.doc.add(vec2(0., 0.), "C");
        e.doc.add(vec2(48., 0.), "C");
        e.doc.link(0, 1, 1);
        e.selection.atoms = vec![0, 1];
        e.add_frame(FigureKind::Rounded, true);
        let f = &e.doc.figures[0];
        assert!(f.shadow && f.kind == FigureKind::Rounded);
        let shadows = f
            .marks()
            .filter(|m| matches!(m, Mark::Path(_, p) if p.filled && !p.outline))
            .count();
        assert_eq!(shadows, 1);
        e.selection = Selection {
            atoms: vec![0, 1],
            ..Default::default()
        };
        e.add_frame(FigureKind::Rectangle, false);
        assert!(!e.doc.figures[1].shadow);
    }
    #[test]
    fn arrow_tips_from_the_curves_menu() {
        let mut d = Doc::default();
        d.arrows.push(crate::arrows::Shaft::new(vec2(0., 0.), vec2(80., 0.), Default::default()));
        let s = Selection {
            arrows: vec![0],
            ..Default::default()
        };
        apply(&mut d, &s, Style::Tip(true, Tip::Full));
        assert!(d.arrows[0].5.both);
        assert!(all_on(&d, &s, Style::Tip(true, Tip::Full)));
        apply(&mut d, &s, Style::Tip(false, Tip::Right));
        assert_eq!(d.arrows[0].5.half, crate::arrows::Half::Right);
    }
}
