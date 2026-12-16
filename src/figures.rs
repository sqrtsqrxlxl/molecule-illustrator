//! Original vector illustrations in an oriented local coordinate system.
use crate::{
    editor::{Editor, Tool},
    model::segment,
    render::{Mark, BLUE},
};
use eframe::egui::*;
use serde::{Deserialize, Serialize};
use std::f32::consts::{PI, TAU};

#[derive(Clone, Copy, Debug, Default, PartialEq, Serialize, Deserialize)]
pub enum FigureKind {
    Line,
    #[default]
    Rectangle,
    Rounded,
    Ellipse,
    Brackets,
    Parentheses,
    Braces,
    POrbital,
    DOrbital,
    Hybrid,
    Polygon,
    // WP8 additions (add-only).
    WavyLine,
    BoldLine,
    Arc90,
    Arc120,
    Arc180,
    Arc270,
    /// Single bracket, parenthesis and brace, drawn end to end at any angle.
    Bracket,
    Paren,
    Brace,
    Dagger,
    DoubleDagger,
    SOrbital,
    Sigma,
    SpLobe,
    Dz2,
    // WP-C addition (add-only): a Bézier curve drawn with the Pen tool. Its
    // control points are `vertices` (see `crate::curves`). Not in `ALL`.
    Curve,
    // R4-4 orbital variants (add-only): a second sp3 lobe (one slim lobe, no
    // back lobe), dxy (lobes between the axes) and a second dz² (the
    // collar drawn as a ring).
    Hybrid2,
    Dxy,
    Dz2Ring,
}
use FigureKind::*;
/// Fill style of a filled shape (Curves > Filled / Shaded / Faded).
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq, Serialize, Deserialize)]
pub enum Shade {
    #[default]
    Flat,
    /// Linear gradient from white to the fill colour.
    Shaded,
    /// The fill colour as a lighter tint.
    Faded,
    /// Linear gradient from white at the top left to the fill colour (R8-F;
    /// `Shaded` is ChemDraw's shading since then).
    Linear,
}
/// Arrowhead at one end of a line or curve (Curves menu).
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq, Serialize, Deserialize)]
pub enum Tip {
    #[default]
    None,
    Full,
    /// Half arrowhead on the left of the direction of travel.
    Left,
    Right,
}
/// `a` blended toward `b` by `t` (0 gives `a`).
pub fn blend(a: [u8; 3], b: [u8; 3], t: f32) -> [u8; 3] {
    let t = t.clamp(0., 1.);
    [0, 1, 2].map(|k| (a[k] as f32 + (b[k] as f32 - a[k] as f32) * t).round() as u8)
}
impl FigureKind {
    pub const ALL: [Self; 29] = [
        Line,
        Rectangle,
        Rounded,
        Ellipse,
        Brackets,
        Parentheses,
        Braces,
        POrbital,
        DOrbital,
        Hybrid,
        Polygon,
        WavyLine,
        BoldLine,
        Arc90,
        Arc120,
        Arc180,
        Arc270,
        Bracket,
        Paren,
        Brace,
        Dagger,
        DoubleDagger,
        SOrbital,
        Sigma,
        SpLobe,
        Dz2,
        Hybrid2,
        Dxy,
        Dz2Ring,
    ];
    pub fn closed(self) -> bool {
        matches!(self, Rectangle | Rounded | Ellipse | Polygon) || self.orbital()
    }
    pub fn orbital(self) -> bool {
        matches!(
            self,
            POrbital
                | DOrbital
                | Hybrid
                | SOrbital
                | Sigma
                | SpLobe
                | Dz2
                | Hybrid2
                | Dxy
                | Dz2Ring
        )
    }
    /// Defined by two end points (no height).
    pub fn linear(self) -> bool {
        matches!(self, Line | WavyLine | BoldLine)
    }
    /// Single bracket kinds: drawn from one end to the other at any angle.
    pub fn single(self) -> bool {
        matches!(self, Bracket | Paren | Brace)
    }
    /// Paired brackets carry a repeat-count or label.
    pub fn paired(self) -> bool {
        matches!(self, Brackets | Parentheses | Braces)
    }
    pub fn sweep(self) -> Option<f32> {
        match self {
            Arc90 => Some(90.),
            Arc120 => Some(120.),
            Arc180 => Some(180.),
            Arc270 => Some(270.),
            _ => None,
        }
    }
    pub fn name(self) -> &'static str {
        match self {
            Line => "Line",
            Rectangle => "Rectangle",
            Rounded => "Rounded",
            Ellipse => "Ellipse",
            Brackets => "Brackets",
            Parentheses => "Parentheses",
            Braces => "Braces",
            POrbital => "p orbital",
            DOrbital => "d orbital",
            Hybrid => "Hybrid",
            Polygon => "Polygon",
            WavyLine => "Wavy line",
            BoldLine => "Bold line",
            Arc90 => "Arc 90°",
            Arc120 => "Arc 120°",
            Arc180 => "Arc 180°",
            Arc270 => "Arc 270°",
            Bracket => "Single bracket",
            Paren => "Single parenthesis",
            Brace => "Single brace",
            Dagger => "Dagger",
            DoubleDagger => "Double dagger",
            SOrbital => "s orbital",
            Sigma => "σ orbital",
            SpLobe => "sp lobe",
            Dz2 => "dz² orbital",
            Curve => "Curve",
            Hybrid2 => "sp3 lobe (single)",
            Dxy => "dxy orbital",
            Dz2Ring => "dz² orbital (ring)",
        }
    }
}
#[derive(Clone, Copy, Debug, PartialEq, Serialize, Deserialize)]
#[serde(default)]
pub struct Pen {
    pub width: f32,
    pub dashed: bool,
    pub filled: bool,
    pub fill: [u8; 3],
    pub opacity: u8,
    pub phases: bool,
    pub alternate: [u8; 3],
    pub outline: bool,
    pub rgb: [u8; 3],
    /// Curves > Shaded / Faded (WP-C).
    pub shade: Shade,
    /// Curves > Doubled: two parallel strokes.
    pub doubled: bool,
    /// Curves > Closed: the ends of an open line or curve are joined.
    pub closed: bool,
    /// Arrowheads at the start and end of an open line or curve.
    pub start: Tip,
    pub end: Tip,
}
impl Pen {
    /// Fill colour as drawn (Faded lightens it).
    pub fn fill_rgb(&self) -> [u8; 3] {
        if self.shade == Shade::Faded {
            blend(self.fill, [255, 255, 255], 0.55)
        } else {
            self.fill
        }
    }
}
impl Default for Pen {
    fn default() -> Self {
        Self {
            width: 1.8,
            dashed: false,
            filled: false,
            fill: [118, 185, 245],
            opacity: 80,
            phases: true,
            alternate: [247, 146, 104],
            outline: true,
            rgb: [24, 36, 54],
            shade: Shade::Flat,
            doubled: false,
            closed: false,
            start: Tip::None,
            end: Tip::None,
        }
    }
}
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct Figure {
    pub kind: FigureKind,
    pub center: Vec2,
    pub x: Vec2,
    pub y: Vec2,
    #[serde(default)]
    pub pen: Pen,
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub vertices: Vec<Vec2>,
    /// Drop shadow (closed shapes).
    #[serde(default, skip_serializing_if = "std::ops::Not::not")]
    pub shadow: bool,
    /// Repeat count or label of a paired bracket.
    #[serde(default, skip_serializing_if = "String::is_empty")]
    pub label: String,
    /// Query semantics: polymer bracket usage or alternative group (WP-I,
    /// `crate::brackets`).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub semantic: Option<Box<crate::brackets::Semantic>>,
    /// Picture data of a ChemDraw embedded object this rectangle stands in
    /// for (R6-1, `crate::cdxml_compat`).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub embedded: Option<Box<crate::cdxml_compat::Embedded>>,
    /// A ChemDraw bio shape or plasmid map drawn in this figure's frame
    /// (R6-5, `crate::bioshapes`).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub bio: Option<Box<crate::bioshapes::Bio>>,
    /// Spectrum drawn in this rectangle (R6-6, `crate::spectrum`).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub spectrum: Option<Box<crate::spectrum::Spectrum>>,
    /// ChemDraw Bold line type and rounded-rectangle corner radius (R7-1,
    /// `crate::cdxml_attrs`).
    #[serde(default, skip_serializing_if = "crate::cdxml_attrs::FigureAttrs::is_default")]
    pub attrs: crate::cdxml_attrs::FigureAttrs,
    /// Shadow size and fade (R8-F, `crate::fills`).
    #[serde(default, skip_serializing_if = "crate::fills::Look::is_default")]
    pub look: crate::fills::Look,
    /// The minus phase of a hybrid or dz² orbital: ChemDraw fills the
    /// other part (R8-O, `crate::orbitals`).
    #[serde(default, skip_serializing_if = "std::ops::Not::not")]
    pub minus: bool,
}

pub fn regular(n: usize) -> Vec<Vec2> {
    let n = n.clamp(3, 64);
    (0..n)
        .map(|i| Vec2::angled(TAU * i as f32 / n as f32 - PI / 2.))
        .collect()
}
fn inside(line: &[Vec2], p: Vec2) -> bool {
    line.windows(2)
        .filter(|w| {
            let (a, b) = (w[0], w[1]);
            (a.y > p.y) != (b.y > p.y) && p.x < a.x + (b.x - a.x) * (p.y - a.y) / (b.y - a.y)
        })
        .count()
        % 2
        == 1
}
fn simple(v: &[Vec2]) -> bool {
    let n = v.len();
    if !(3..=64).contains(&n)
        || v.iter()
            .any(|p| !p.is_finite() || p.abs().max_elem() > 1.0001)
    {
        return false;
    }
    let cross = |a: Vec2, b: Vec2| a.x * b.y - a.y * b.x;
    let mut area = 0.;
    for i in 0..n {
        let (a, b, c) = (v[i], v[(i + 1) % n], v[(i + 2) % n]);
        area += cross(a, b);
        if (a - b).length() < 0.0001
            || (cross(b - a, c - b).abs() < 1e-7 && (b - a).dot(c - b) < 0.)
        {
            return false;
        }
        for j in i + 2..n {
            if i == 0 && j == n - 1 {
                continue;
            }
            let (c, d) = (v[j], v[(j + 1) % n]);
            if Rect::from_two_pos(a.to_pos2(), b.to_pos2())
                .intersects(Rect::from_two_pos(c.to_pos2(), d.to_pos2()))
                && cross(b - a, c - a) * cross(b - a, d - a) <= 0.
                && cross(d - c, a - c) * cross(d - c, b - c) <= 0.
            {
                return false;
            }
        }
    }
    area.abs() > 0.0001
}

// Each band between successive vertex heights consists of disjoint trapezoids.
// A single mesh avoids alpha seams at internal edges of a concave shape.
pub fn fill_mesh(points: &[Pos2], color: Color32) -> Mesh {
    let mut ys: Vec<_> = points.iter().map(|p| p.y).collect();
    ys.sort_unstable_by(f32::total_cmp);
    ys.dedup();
    let mut mesh = Mesh::default();
    // Sweep over the bands with the edges that cross each one (round-6
    // review: testing every edge against every band was quadratic, and
    // ChemDraw's filled outlines have thousands of points, every frame).
    let mut all: Vec<(Pos2, Pos2)> = points
        .windows(2)
        .map(|w| if w[0].y < w[1].y { (w[0], w[1]) } else { (w[1], w[0]) })
        .filter(|(a, b)| a.y < b.y && a.is_finite() && b.is_finite())
        .collect();
    all.sort_unstable_by(|p, q| p.0.y.total_cmp(&q.0.y));
    let mut next = 0;
    let mut active: Vec<(Pos2, Pos2)> = vec![];
    let mut edges = vec![];
    for pair in ys.windows(2) {
        let (top, bottom) = (pair[0], pair[1]);
        while next < all.len() && all[next].0.y <= top {
            active.push(all[next]);
            next += 1
        }
        // Band edges are consecutive vertex heights, so an edge reaching
        // below `top` reaches `bottom`.
        active.retain(|(_, b)| b.y >= bottom);
        edges.clear();
        for &(a, b) in &active {
            let x = |y| a.x + (b.x - a.x) * ((y - a.y) / (b.y - a.y));
            edges.push((x(top), x(bottom)));
        }
        edges.sort_unstable_by(|a, b| (a.0 + a.1).total_cmp(&(b.0 + b.1)));
        for e in edges.chunks_exact(2) {
            let i = mesh.vertices.len() as u32;
            for p in [
                pos2(e[0].0, top),
                pos2(e[1].0, top),
                pos2(e[1].1, bottom),
                pos2(e[0].1, bottom),
            ] {
                mesh.colored_vertex(p, color)
            }
            mesh.add_triangle(i, i + 1, i + 2);
            mesh.add_triangle(i, i + 2, i + 3);
        }
    }
    mesh
}
impl Figure {
    pub fn regularize(&mut self, n: usize) {
        let radius = (self.x.length() + self.y.length()) * 0.5;
        self.x = self.x.normalized() * radius;
        self.y = self.y.normalized() * radius;
        self.vertices = regular(n);
    }
    pub fn world_vertices(&self) -> Vec<Vec2> {
        self.vertices
            .iter()
            .map(|v| self.center + self.x * v.x + self.y * v.y)
            .collect()
    }
    pub fn edit_vertex(&mut self, p: Vec2, q: Vec2, shift: bool, zoom: f32) -> bool {
        if self.kind == Curve {
            return crate::curves::edit(self, p, q, shift, zoom);
        }
        let mut points = self.world_vertices();
        if points.is_empty() {
            return false;
        }
        let click = (p - q).length() * zoom < 4.;
        if let Some(index) = points.iter().position(|v| (*v - p).length() * zoom <= 7.) {
            if click && shift {
                points.remove(index);
            } else if click {
                return true;
            } else {
                points[index] = q
            }
        } else if let Some(index) = (0..points.len())
            .find(|&i| segment(p, points[i], points[(i + 1) % points.len()]) * zoom <= 5.)
        {
            points.insert(index + 1, q);
        } else {
            return false;
        }
        let (x, y) = (self.x.normalized(), self.y.normalized());
        let mut box2 = Rect::NOTHING;
        for v in &mut points {
            let delta = *v - self.center;
            *v = vec2(x.dot(delta), y.dot(delta));
            box2.extend_with(v.to_pos2())
        }
        let radius = box2.size() * 0.5;
        if radius.min_elem() < 1. {
            return true;
        }
        let mid = box2.center().to_vec2();
        for v in &mut points {
            *v = (*v - mid) / radius
        }
        if simple(&points) {
            self.vertices = points;
            self.center += x * mid.x + y * mid.y;
            self.x = x * radius.x;
            self.y = y * radius.y
        }
        true
    }

    pub fn new(kind: FigureKind, p: Vec2, q: Vec2, pen: Pen) -> Self {
        let delta = (q - p) * 0.5;
        let mut x = vec2(delta.x, 0.);
        let mut y = vec2(0., delta.y);
        if kind.linear() {
            x = delta;
            y = Vec2::ZERO
        } else if kind.single() {
            x = if delta.length() < 1. {
                vec2(0., 24.)
            } else {
                delta
            };
            y = vec2(x.y, -x.x).normalized() * 10.
        } else {
            if x.x.abs() < 3. {
                x.x = x.x.signum() * 3.
            }
            if y.y.abs() < 3. {
                y.y = y.y.signum() * 3.
            }
        }
        Self {
            kind,
            center: if kind.single() { p + x } else { p + x + y },
            x,
            y,
            pen,
            vertices: if kind == Polygon { regular(6) } else { vec![] },
            shadow: false,
            label: String::new(),
            semantic: None,
            embedded: None,
            bio: None,
            spectrum: None,
            attrs: Default::default(),
            look: Default::default(),
            minus: false,
        }
    }
    pub fn valid(&self) -> bool {
        // Bio shapes may be very thin (a membrane arc of almost no width).
        let min = if self.bio.is_some() { 0.05 } else { 1. };
        self.corners()
            .iter()
            .all(|p| p.is_finite() && p.abs().max_elem() < 1e6)
            && (1..=100).contains(&self.pen.opacity)
            && if self.kind == Polygon {
                simple(&self.vertices)
            } else if self.kind == Curve {
                crate::curves::valid_points(&self.vertices)
            } else {
                self.vertices.is_empty()
            }
            && (0.25..=16.).contains(&self.pen.width)
            && self.label.chars().count() <= 64
            && self.semantic.as_ref().is_none_or(|s| s.valid())
            && self.x.length() >= min
            && self.spectrum.as_ref().is_none_or(|s| s.valid())
            && if self.kind.linear() {
                self.y == Vec2::ZERO
            } else {
                self.y.length() >= min && self.x.normalized().dot(self.y.normalized()).abs() < 0.01
            }
            && self.bio.as_ref().is_none_or(|b| b.valid())
            && self.look.valid()
    }
    pub fn corners(&self) -> [Vec2; 4] {
        let (c, x, y) = (self.center, self.x, self.y);
        [c - x - y, c + x - y, c + x + y, c - x + y]
    }
    pub fn map(&mut self, f: &impl Fn(Vec2) -> Vec2) {
        let c = f(self.center);
        self.x = f(self.center + self.x) - c;
        self.y = f(self.center + self.y) - c;
        self.center = c;
    }
    pub fn resize(&mut self, i: usize, p: Vec2) {
        let anchor = self.corners()[(i + 2) % 4];
        let v = (p - anchor) * 0.5;
        if self.kind.linear() {
            if v.length() < 2. {
                return;
            }
            self.x = if i == 0 { -v } else { v };
        } else {
            let x = self.x.normalized();
            let y = self.y.normalized();
            let w = x.dot(v);
            let h = y.dot(v);
            if w.abs() < 2. || h.abs() < 2. {
                return;
            }
            self.x = x * if i == 0 || i == 3 { -w } else { w };
            self.y = y * if i < 2 { -h } else { h };
        }
        self.center = anchor + v;
    }
    pub fn paths(&self) -> Vec<Vec<Vec2>> {
        if let Some(b) = &self.bio {
            return crate::bioshapes::paths(self, b);
        }
        let pt = |x: f32, y: f32| self.center + self.x * x + self.y * y;
        let curve = |n: usize, f: &dyn Fn(f32) -> Vec2| {
            (0..=n).map(|i| f(i as f32 / n as f32)).collect::<Vec<_>>()
        };
        let tip = (10. / self.x.length()).min(0.45);
        match self.kind {
            Polygon => {
                let mut points = self.world_vertices();
                points.push(points[0]);
                vec![points]
            }
            Curve => vec![crate::curves::sample(&self.world_vertices(), self.pen.closed)],
            Line | BoldLine => vec![vec![self.center - self.x, self.center + self.x]],
            WavyLine => {
                let waves = (self.x.length() / 5.).round().max(1.);
                let side = vec2(-self.x.y, self.x.x).normalized() * 3.;
                vec![curve((waves * 12.) as usize, &|t| {
                    self.center + self.x * (2. * t - 1.) + side * (t * waves * TAU).sin()
                })]
            }
            Arc90 | Arc120 | Arc180 | Arc270 => {
                let s = self.kind.sweep().unwrap_or(180.).to_radians();
                vec![curve(64, &|t| {
                    let a = s * (t - 0.5);
                    pt(a.sin(), -a.cos())
                })]
            }
            Bracket => vec![vec![pt(-1., 1.), pt(-1., 0.), pt(1., 0.), pt(1., 1.)]],
            Paren => vec![curve(48, &|t| pt(2. * t - 1., (2. * t - 1.).powi(2)))],
            Brace => vec![curve(80, &|t| {
                let s = 2. * t - 1.;
                let bend =
                    (1. - s.abs() * 5.).max(0.).powi(2) - ((s.abs() - 0.8) * 5.).max(0.).powi(2);
                pt(s, 0.5 * (1. - bend))
            })],
            Dagger | DoubleDagger => {
                let mut v = vec![
                    vec![pt(0., -1.), pt(0., 1.)],
                    vec![pt(-0.6, -0.45), pt(0.6, -0.45)],
                ];
                if self.kind == DoubleDagger {
                    v.push(vec![pt(-0.6, 0.45), pt(0.6, 0.45)])
                }
                v
            }
            SOrbital => vec![curve(64, &|t| pt((TAU * t).cos(), (TAU * t).sin()))],
            // ChemDraw's oval orbital is an ellipse (R8-O).
            Sigma => vec![curve(96, &|t| pt((TAU * t).cos(), (TAU * t).sin()))],
            Hybrid2 => vec![curve(64, &|t| {
                // A slimmer, longer lobe than the sp lobe.
                let axial = (1. - (t * TAU).cos()) * 0.5;
                let lateral = (t * TAU).sin() * axial.powf(0.7) * 0.42;
                pt(axial, lateral)
            })],
            Dxy => (0..4)
                .map(|i| {
                    curve(64, &|t| {
                        let angle = TAU * (i as f32 + 0.5) / 4.;
                        let axial = (1. - (t * TAU).cos()) * 0.5;
                        let lateral = (t * TAU).sin() * axial.sqrt() * 0.39 * 1.299038;
                        let v = emath::Rot2::from_angle(angle) * vec2(axial, lateral);
                        pt(v.x, v.y)
                    })
                })
                .collect(),
            Dz2Ring => {
                let lobe = |angle: f32| {
                    curve(64, &|t| {
                        let axial = (1. - (t * TAU).cos()) * 0.5;
                        let lateral = (t * TAU).sin() * axial.sqrt() * 1.1;
                        let v = emath::Rot2::from_angle(angle) * vec2(axial, lateral);
                        pt(v.x, v.y)
                    })
                };
                vec![
                    lobe(0.),
                    lobe(PI),
                    curve(64, &|t| pt(0.3 * (TAU * t).sin(), 0.78 * (TAU * t).cos())),
                    curve(48, &|t| pt(0.12 * (TAU * t).sin(), 0.42 * (TAU * t).cos())),
                ]
            }
            SpLobe | Dz2 => {
                let lobe = |angle: f32| {
                    curve(64, &|t| {
                        let axial = (1. - (t * TAU).cos()) * 0.5;
                        let lateral = (t * TAU).sin() * axial.sqrt() * 1.299038;
                        let v = emath::Rot2::from_angle(angle) * vec2(axial, lateral);
                        pt(v.x, v.y)
                    })
                };
                if self.kind == SpLobe {
                    vec![lobe(0.)]
                } else {
                    vec![
                        lobe(0.),
                        lobe(PI),
                        // A flat collar wider than the lobes (R8-O).
                        curve(48, &|t| pt(0.14 * (TAU * t).sin(), 1.5 * (TAU * t).cos())),
                    ]
                }
            }
            Rectangle => vec![vec![
                pt(-1., -1.),
                pt(1., -1.),
                pt(1., 1.),
                pt(-1., 1.),
                pt(-1., -1.),
            ]],
            Rounded => {
                let r = self.attrs.radius.unwrap_or(12.).min(self.x.length() * 0.5).min(self.y.length() * 0.5);
                let (rx, ry) = (r / self.x.length(), r / self.y.length());
                let mut path = vec![];
                for (i, (x, y)) in [(1., 1.), (-1., 1.), (-1., -1.), (1., -1.)]
                    .into_iter()
                    .enumerate()
                {
                    path.extend(curve(10, &|t| {
                        let theta = (i as f32 + t) * PI / 2.;
                        pt(
                            x * (1. - rx) + rx * theta.cos(),
                            y * (1. - ry) + ry * theta.sin(),
                        )
                    }))
                }
                path.push(path[0]);
                vec![path]
            }
            Ellipse => vec![curve(96, &|t| pt((TAU * t).cos(), (TAU * t).sin()))],
            Brackets | Parentheses | Braces => [-1., 1.]
                .map(|s| match self.kind {
                    Brackets => vec![
                        pt(s * (1. - tip), -1.),
                        pt(s, -1.),
                        pt(s, 1.),
                        pt(s * (1. - tip), 1.),
                    ],
                    Parentheses => curve(48, &|t| {
                        pt(s * (1. - tip * (2. * t - 1.).powi(2)), 2. * t - 1.)
                    }),
                    _ => curve(80, &|t| {
                        let y = 2. * t - 1.;
                        let bend = (1. - y.abs() * 5.).max(0.).powi(2)
                            - ((y.abs() - 0.8) * 5.).max(0.).powi(2);
                        pt(s * (1. - tip * 0.5 * (1. - bend)), y)
                    }),
                })
                .to_vec(),
            POrbital | DOrbital | Hybrid => {
                let count = if self.kind == DOrbital { 4 } else { 2 };
                (0..count)
                    .map(|i| {
                        curve(64, &|t| {
                            let angle = TAU * i as f32 / count as f32;
                            let r = if self.kind == Hybrid && i == 1 {
                                0.33
                            } else {
                                1.
                            };
                            let axial = (1. - (t * TAU).cos()) * 0.5;
                            let width = if count == 4 { 0.39 } else { 1. };
                            let lateral = (t * TAU).sin() * axial.sqrt() * width * 1.299038;
                            let v = emath::Rot2::from_angle(angle) * vec2(axial, lateral) * r;
                            pt(v.x, v.y)
                        })
                    })
                    .collect()
            }
        }
    }
    pub fn touches(&self, p: Vec2) -> bool {
        // A spectrum is picked anywhere inside its frame (R6-6).
        if self.spectrum.is_some() {
            let c = self.corners();
            if inside(&[c[0], c[1], c[2], c[3], c[0]], p) {
                return true;
            }
        }
        self.paths().iter().any(|line| {
            (self.pen.filled && self.kind.closed() && inside(line, p))
                || line
                    .windows(2)
                    .any(|w| segment(p, w[0], w[1]) <= 5. + self.pen.width * 0.5)
        })
    }
    /// Closed shape: closed kinds, and open ones with Curves > Closed.
    pub fn is_closed(&self) -> bool {
        self.kind.closed() || self.pen.closed && self.kind != Polygon
    }
    pub fn marks(&self) -> impl Iterator<Item = Mark> {
        if let Some(b) = &self.bio {
            return crate::bioshapes::marks(self, b).into_iter();
        }
        if let Some(s) = &self.spectrum {
            return crate::spectrum::marks(self, s).into_iter();
        }
        // Decoded embedded pictures and ChemDraw-style orbitals (R8-O).
        if let Some(m) = crate::pictures::marks(self).or_else(|| crate::orbitals::marks(self)) {
            return m.into_iter();
        }
        let mut pen = self.pen;
        let closed = self.is_closed();
        let fill_pen = pen;
        pen.filled &= closed;
        pen.outline |= !pen.filled;
        if self.kind == BoldLine {
            pen.width = (pen.width * 2.5).max(4.)
        }
        let phases = self.kind.orbital() && pen.phases;
        let mut paths = self.paths();
        if self.pen.closed && !self.kind.closed() && self.kind != Curve {
            if let [path] = &mut paths[..] {
                if path.len() >= 2 {
                    path.push(path[0])
                }
            }
        }
        // ChemDraw fills open curves too (R8-F).
        let mut out = crate::fills::open_fill(self, &paths, &fill_pen);
        let heads = if closed {
            vec![]
        } else {
            crate::curves::tips(&mut paths, &pen)
        };
        if self.shadow && closed {
            // ChemDraw's shadow (R8-F): a tint of the shape's colour.
            out.extend(crate::fills::shadow_marks(self, &paths, &pen))
        }
        for (i, path) in paths.into_iter().enumerate() {
            let mut style = pen;
            if phases && i % 2 == 1 {
                style.fill = style.alternate;
            }
            if pen.doubled && path.len() >= 2 {
                // Curves > Doubled: the fill, then two parallel strokes.
                style.doubled = false;
                if style.filled {
                    out.push(Mark::Path(
                        path.clone(),
                        Pen {
                            outline: false,
                            ..style
                        },
                    ))
                }
                if style.outline {
                    for side in crate::curves::doubled(&path, pen.width) {
                        out.push(Mark::Path(
                            side,
                            Pen {
                                filled: false,
                                ..style
                            },
                        ))
                    }
                }
                continue;
            }
            out.push(Mark::Path(path, style))
        }
        out.extend(heads);
        out.extend(crate::cdxml_compat::placeholder_marks(self));
        if self.kind.paired() && !self.label.is_empty() {
            let [r, g, b] = pen.rgb;
            let corner = self.corners()[2];
            out.push(Mark::Text(
                corner + vec2(8., 2.),
                self.label.clone(),
                12.,
                Color32::from_rgb(r, g, b),
            ))
        }
        out.into_iter()
    }
}
impl Editor {
    #[cfg(test)]
    pub fn enclose(&mut self, kind: FigureKind) {
        self.add_frame(kind, false)
    }
    /// Object > Add Frame: encloses the selection in a frame; `shadow` gives
    /// Rectangle / Rounded Rectangle with Shadow.
    pub fn add_frame(&mut self, kind: FigureKind, shadow: bool) {
        if self.selection.len() == 0 {
            return;
        }
        let mut d = self.doc.clone();
        let (lo, hi) = self.selection.crop(&d).bounds();
        let mut half = (hi - lo) * 0.5 + vec2(38., 28.);
        if kind == Ellipse {
            half *= std::f32::consts::SQRT_2
        }
        let center = (lo + hi) * 0.5;
        self.selection.figures.push(d.figures.len());
        let mut frame = Figure::new(kind, center - half, center + half, self.pen);
        frame.shadow = shadow && kind.closed() && !kind.orbital();
        d.figures.push(frame);
        self.tool = Tool::Select;
        self.change(d)
    }
    pub fn figure_options(&mut self, ui: &mut Ui) {
        let ids = &self.selection.figures;
        let mut pen = ids
            .first()
            .map(|&i| self.doc.figures[i].pen)
            .unwrap_or(self.pen);
        let before = pen;
        let mut reset = false;
        let mut order = None;
        let mut reshape = None;
        let mut kinds: Vec<_> = ids.iter().map(|&i| self.doc.figures[i].kind).collect();
        if kinds.is_empty() {
            if let Tool::Figure(k) = self.tool {
                kinds.push(k)
            }
        }
        ui.horizontal_wrapped(|ui| {
            ui.strong("Illustration");
            if ids.is_empty() {
                let mut kind = if let Tool::Figure(k) = self.tool {
                    k
                } else {
                    Rectangle
                };
                ComboBox::from_id_salt("figure_kind")
                    .selected_text(kind.name())
                    .show_ui(ui, |ui| {
                        for k in FigureKind::ALL {
                            if ui.selectable_value(&mut kind, k, k.name()).clicked() {
                                self.tool = Tool::Figure(k)
                            }
                        }
                    });
            }
            ui.color_edit_button_srgb(&mut pen.rgb);
            ui.add(
                DragValue::new(&mut pen.width)
                    .speed(0.1)
                    .range(0.25..=16.)
                    .prefix("Width "),
            );
            ui.checkbox(&mut pen.dashed, "Dashed");
            if kinds.iter().any(|k| k.closed()) {
                ui.checkbox(&mut pen.filled, "Fill");
                if pen.filled {
                    ui.color_edit_button_srgb(&mut pen.fill);
                    ui.add(
                        DragValue::new(&mut pen.opacity)
                            .range(1..=100)
                            .suffix("%")
                            .prefix("Opacity "),
                    );
                    ui.checkbox(&mut pen.outline, "Outline");
                    if kinds.iter().any(|k| k.orbital()) {
                        ui.checkbox(&mut pen.phases, "Two phases");
                        if pen.phases {
                            ui.color_edit_button_srgb(&mut pen.alternate);
                            if ui.button("Swap").clicked() {
                                std::mem::swap(&mut pen.fill, &mut pen.alternate)
                            }
                        }
                    }
                }
            }
            if ui.button("Reset pen").clicked() {
                reset = true;
                pen = Pen::default()
            }
            if !ids.is_empty() && ids.len() < self.doc.figures.len() {
                if ui.button("To front").clicked() {
                    order = Some(true)
                }
                if ui.button("To back").clicked() {
                    order = Some(false)
                }
            }
            let polygon = kinds == [Polygon] && self.selection.len() <= 1;
            if polygon {
                let mut n = ids
                    .first()
                    .map(|&i| self.doc.figures[i].vertices.len())
                    .unwrap_or(self.sides);
                if ui
                    .add(DragValue::new(&mut n).range(3..=64).prefix("Sides "))
                    .changed()
                {
                    if ids.is_empty() {
                        self.sides = n
                    } else {
                        reshape = Some(n)
                    }
                }
                if !ids.is_empty() {
                    ui.checkbox(&mut self.edit_points, "Edit points");
                    if ui.button("Regularize").clicked() {
                        reshape = Some(n)
                    }
                }
            }
            if polygon && self.edit_points && !ids.is_empty() {
                ui.small("Drag a point, click an edge to insert, Shift-click a point to remove.");
            } else if ids.len() == 1 && self.selection.len() == 1 {
                ui.small("Drag a blue handle to resize.");
            } else if !ids.is_empty() {
                ui.small("Select one illustration to resize it.");
            } else {
                ui.small("Drag to draw. Hold Shift for equal sides or 45° lines.");
            }
        });
        if reset || pen != before || reshape.is_some() {
            if ids.is_empty() {
                self.pen = pen
            } else {
                let mut d = self.doc.clone();
                for &i in ids {
                    if let Some(n) = reshape {
                        d.figures[i].regularize(n)
                    }
                    let old = &mut d.figures[i].pen;
                    if reset {
                        *old = pen;
                        continue;
                    }
                    macro_rules! changed {
                        ($($field:ident),*)=>{$(if before.$field!=pen.$field {old.$field=pen.$field})*}
                    }
                    changed!(rgb, width, dashed, filled, fill, opacity, phases, alternate, outline);
                }
                self.change(d)
            }
        }
        if let Some(front) = order {
            self.stack_figures(front)
        }
        self.figure_extras(ui);
        // Fill style, shadow offset and corner radius (R8-F).
        self.fill_options(ui);
        // The Spectrum bar for a selected spectrum (R6-6).
        crate::spectrum::options_ui(self, ui);
        // The Plasmid bar for a selected plasmid map (R7-6).
        crate::plasmid_edit::options_ui(self, ui)
    }
    pub fn stack_figures(&mut self, front: bool) {
        let mut d = self.doc.clone();
        let mut indices: Vec<_> = (0..d.figures.len()).collect();
        indices.sort_by_key(|i| self.selection.figures.contains(i) == front);
        let mut selected = vec![];
        for (to, &from) in indices.iter().enumerate() {
            if self.selection.figures.contains(&from) {
                selected.push(to)
            }
            d.figures[to] = self.doc.figures[from].clone()
        }
        self.selection.figures = selected;
        self.change(d)
    }
}
pub fn preview_handles(f: &Figure, painter: &Painter, o: Pos2, z: f32) {
    let corners = f.corners();
    if !f.kind.linear() {
        painter.add(Shape::closed_line(
            corners.iter().map(|&v| o + v * z).collect(),
            Stroke::new(1., BLUE.gamma_multiply(0.4)),
        ));
    }
    for p in corners {
        painter.circle_filled(o + p * z, 4., BLUE);
    }
}

/// WP8 placement rules. Orbitals clicked or dragged from an atom sit on it
/// (node at the atom, size as a share of the fixed bond length); paired
/// brackets are selected on release so their label field appears; single
/// brackets run end to end; daggers drop at a click. Returns false for
/// kinds that use the plain box drag.
pub fn place(
    d: &mut crate::model::Doc,
    k: FigureKind,
    p: Vec2,
    q: Vec2,
    pen: Pen,
    zoom: f32,
    ids: &mut crate::selection::Selection,
) -> bool {
    let click = (q - p).length() < 5.;
    if k.orbital() {
        let Some(i) = crate::bonds::pick_atom(d, p, zoom) else {
            return false;
        };
        let c = d.atoms[i].p;
        let size = if click {
            d.bond_length()
        } else {
            (q - c).length().max(4.)
        };
        let axis = if click {
            vec2(0., -1.)
        } else {
            (q - c).normalized()
        };
        let side = vec2(-axis.y, axis.x);
        // Lobes as wide as ChemDraw draws them (R8-O).
        let (x, y) = if k == SOrbital {
            (axis * size * 0.5, side * size * 0.5)
        } else {
            (axis * size, side * size * crate::orbitals::default_minor(k))
        };
        let mut f = Figure::new(k, c - vec2(1., 1.), c + vec2(1., 1.), pen);
        f.center = c;
        f.x = x;
        f.y = y;
        // A drag that runs past the coordinate limit places nothing.
        if f.valid() {
            d.figures.push(f);
            ids.figures = vec![d.figures.len() - 1];
        }
        return true;
    }
    let f = if k.paired() {
        Figure::new(k, p, if click { p + vec2(96., 64.) } else { q }, pen)
    } else if k.single() {
        Figure::new(k, p, if click { p + vec2(0., 48.) } else { q }, pen)
    } else if matches!(k, Dagger | DoubleDagger) {
        if click {
            Figure::new(k, p - vec2(5., 9.), p + vec2(5., 9.), pen)
        } else {
            Figure::new(k, p, q, pen)
        }
    } else {
        return false;
    };
    if f.valid() {
        d.figures.push(f);
        ids.figures = vec![d.figures.len() - 1];
    }
    true
}
impl Editor {
    /// Shadow, orbital shading and bracket label controls.
    fn figure_extras(&mut self, ui: &mut Ui) {
        let ids = self.selection.figures.clone();
        if ids.is_empty() || ids.iter().any(|&i| i >= self.doc.figures.len()) {
            return;
        }
        let mut d = self.doc.clone();
        ui.horizontal_wrapped(|ui| {
            let kinds: Vec<_> = ids.iter().map(|&i| d.figures[i].kind).collect();
            if kinds.iter().any(|k| k.closed() && !k.orbital()) {
                let mut on = ids.iter().all(|&i| d.figures[i].shadow);
                if ui.checkbox(&mut on, "Shadow").changed() {
                    for &i in &ids {
                        d.figures[i].shadow = on
                    }
                }
            }
            if kinds.iter().any(|k| k.orbital()) {
                // ChemDraw's open, shaded and filled orbitals (R8-O).
                for (name, fill) in [
                    ("Open", crate::orbitals::Fill::Open),
                    ("Shaded", crate::orbitals::Fill::Shaded),
                    ("Solid", crate::orbitals::Fill::Filled),
                ] {
                    if ui.button(name).clicked() {
                        for &i in &ids {
                            crate::orbitals::set_fill(&mut d.figures[i], fill)
                        }
                    }
                }
                if ui.button("Swap phases").on_hover_text("Fill the other phase").clicked() {
                    for &i in &ids {
                        crate::orbitals::swap_phases(&mut d.figures[i])
                    }
                }
            }
            if let [i] = ids[..] {
                if d.figures[i].kind.paired() {
                    ui.label("Repeat count / label");
                    ui.add(
                        TextEdit::singleline(&mut d.figures[i].label)
                            .desired_width(70.)
                            .char_limit(64),
                    );
                }
            }
        });
        if d != self.doc {
            self.cmds.action = Some("Shape".into());
            self.change(d)
        }
    }
}

#[cfg(test)]
mod wp8_tests {
    use super::*;
    use crate::editor::Tool;
    use crate::model::Doc;

    #[test]
    fn new_figure_kinds_render_and_round_trip() {
        let mut d = Doc::default();
        for (n, k) in FigureKind::ALL.into_iter().enumerate() {
            let p = vec2(0., 80. * n as f32);
            let mut f = Figure::new(k, p, p + vec2(60., 40.), Pen::default());
            if k.paired() {
                f.label = "n".into()
            }
            f.shadow = k.closed();
            assert!(f.valid(), "{k:?}");
            assert!(f.marks().count() > 0, "{k:?}");
            assert!(f.paths().iter().all(|p| p.len() >= 2), "{k:?}");
            d.figures.push(f)
        }
        let back = Doc::parse(&serde_json::to_string(&d).unwrap(), "bond").unwrap();
        assert_eq!(back.figures, d.figures);
        roxmltree::Document::parse(&d.svg(false)).unwrap();
        // Old figures without the new fields still load.
        let old = r#"{"atoms":[],"bonds":[],"notes":[],"arrows":[],"figures":[{"kind":"Brackets","center":[0,0],"x":[10,0],"y":[0,10]}]}"#;
        let d = Doc::parse(old, "bond").unwrap();
        assert!(!d.figures[0].shadow && d.figures[0].label.is_empty());
    }
    #[test]
    fn orbital_on_atom_and_bracket_label() {
        let mut e = Editor::default();
        e.doc.add(vec2(10., 10.), "C");
        let (d, ids) = e.gesture(
            Tool::Figure(POrbital),
            vec2(11., 10.),
            vec2(11., 10.),
            false,
        );
        let f = &d.figures[0];
        assert_eq!(f.center, vec2(10., 10.));
        assert!((f.x.length() - d.bond_length()).abs() < 1e-3);
        assert_eq!(ids.figures, vec![0]);
        // Drag outward: lobe follows the drag.
        let (d, _) = e.gesture(Tool::Figure(SpLobe), vec2(10., 10.), vec2(40., 10.), false);
        assert!((d.figures[0].x - vec2(30., 0.)).length() < 1e-3);
        // Paired bracket is selected so its label field shows.
        let (d, ids) = e.gesture(
            Tool::Figure(Brackets),
            vec2(100., 0.),
            vec2(160., 50.),
            false,
        );
        assert_eq!(ids.figures, vec![0]);
        assert!(d.figures[0].kind.paired());
        // Single bracket at any angle.
        let (d, _) = e.gesture(
            Tool::Figure(Bracket),
            vec2(100., 0.),
            vec2(140., 40.),
            false,
        );
        let f = &d.figures[0];
        assert!(f.valid());
        let spine = &f.paths()[0];
        assert!((spine[1] - vec2(100., 0.)).length() < 1e-3);
        assert!((spine[2] - vec2(140., 40.)).length() < 1e-3);
    }
}
