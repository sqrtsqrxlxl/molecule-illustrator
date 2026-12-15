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
}
use FigureKind::*;
impl FigureKind {
    pub const ALL: [Self; 11] = [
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
    ];
    pub fn closed(self) -> bool {
        matches!(self, Rectangle | Rounded | Ellipse | Polygon) || self.orbital()
    }
    pub fn orbital(self) -> bool {
        matches!(self, POrbital | DOrbital | Hybrid)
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
    let mut edges = vec![];
    for pair in ys.windows(2) {
        let (top, bottom) = (pair[0], pair[1]);
        edges.clear();
        for w in points.windows(2) {
            let (a, b) = if w[0].y < w[1].y {
                (w[0], w[1])
            } else {
                (w[1], w[0])
            };
            if a.y <= top && b.y >= bottom {
                let x = |y| a.x + (b.x - a.x) * ((y - a.y) / (b.y - a.y));
                edges.push((x(top), x(bottom)));
            }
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
        if kind == Line {
            x = delta;
            y = Vec2::ZERO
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
            center: p + x + y,
            x,
            y,
            pen,
            vertices: if kind == Polygon { regular(6) } else { vec![] },
        }
    }
    pub fn valid(&self) -> bool {
        self.corners()
            .iter()
            .all(|p| p.is_finite() && p.abs().max_elem() < 1e6)
            && (1..=100).contains(&self.pen.opacity)
            && if self.kind == Polygon {
                simple(&self.vertices)
            } else {
                self.vertices.is_empty()
            }
            && (0.25..=16.).contains(&self.pen.width)
            && self.x.length() >= 1.
            && if self.kind == Line {
                self.y == Vec2::ZERO
            } else {
                self.y.length() >= 1. && self.x.normalized().dot(self.y.normalized()).abs() < 0.01
            }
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
        if self.kind == Line {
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
            Line => vec![vec![self.center - self.x, self.center + self.x]],
            Rectangle => vec![vec![
                pt(-1., -1.),
                pt(1., -1.),
                pt(1., 1.),
                pt(-1., 1.),
                pt(-1., -1.),
            ]],
            Rounded => {
                let r = 12f32.min(self.x.length() * 0.5).min(self.y.length() * 0.5);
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
        self.paths().iter().any(|line| {
            (self.pen.filled && self.kind.closed() && inside(line, p))
                || line
                    .windows(2)
                    .any(|w| segment(p, w[0], w[1]) <= 5. + self.pen.width * 0.5)
        })
    }
    pub fn marks(&self) -> impl Iterator<Item = Mark> {
        let mut pen = self.pen;
        pen.filled &= self.kind.closed();
        pen.outline |= !pen.filled;
        let phases = self.kind.orbital() && pen.phases;
        self.paths().into_iter().enumerate().map(move |(i, path)| {
            let mut style = pen;
            if phases && i % 2 == 1 {
                style.fill = style.alternate;
            }
            Mark::Path(path, style)
        })
    }
}
impl Editor {
    pub fn enclose(&mut self, kind: FigureKind) {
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
        d.figures
            .push(Figure::new(kind, center - half, center + half, self.pen));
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
    if f.kind != Line {
        painter.add(Shape::closed_line(
            corners.iter().map(|&v| o + v * z).collect(),
            Stroke::new(1., BLUE.gamma_multiply(0.4)),
        ));
    }
    for p in corners {
        painter.circle_filled(o + p * z, 4., BLUE);
    }
}
