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
}
use FigureKind::*;
impl FigureKind {
    pub const ALL: [Self; 10] = [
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
    ];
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
        }
    }
}
#[derive(Clone, Copy, Debug, PartialEq, Serialize, Deserialize)]
#[serde(default)]
pub struct Pen {
    pub width: f32,
    pub dashed: bool,
    pub rgb: [u8; 3],
}
impl Default for Pen {
    fn default() -> Self {
        Self {
            width: 1.8,
            dashed: false,
            rgb: [24, 36, 54],
        }
    }
}
#[derive(Clone, Copy, Debug, PartialEq, Serialize, Deserialize)]
pub struct Figure {
    pub kind: FigureKind,
    pub center: Vec2,
    pub x: Vec2,
    pub y: Vec2,
    #[serde(default)]
    pub pen: Pen,
}
impl Figure {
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
        }
    }
    pub fn valid(&self) -> bool {
        self.corners()
            .iter()
            .all(|p| p.is_finite() && p.abs().max_elem() < 1e6)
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
            line.windows(2)
                .any(|w| segment(p, w[0], w[1]) <= 5. + self.pen.width * 0.5)
        })
    }
    pub fn marks(&self) -> impl Iterator<Item = Mark> {
        let pen = self.pen;
        self.paths()
            .into_iter()
            .map(move |path| Mark::Path(path, pen))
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
            if ui.button("Reset pen").clicked() {
                reset = true;
                pen = Pen::default()
            }
            if ids.len() == 1 && self.selection.len() == 1 {
                ui.small("Drag a blue handle to resize.");
            } else if !ids.is_empty() {
                ui.small("Select one illustration to resize it.");
            } else {
                ui.small("Drag to draw. Hold Shift for equal sides or 45° lines.");
            }
        });
        if reset || pen != before {
            if ids.is_empty() {
                self.pen = pen
            } else {
                let mut d = self.doc.clone();
                for &i in ids {
                    let old = &mut d.figures[i].pen;
                    if reset {
                        *old = pen;
                        continue;
                    }
                    if before.rgb != pen.rgb {
                        old.rgb = pen.rgb
                    }
                    if before.width != pen.width {
                        old.width = pen.width
                    }
                    if before.dashed != pen.dashed {
                        old.dashed = pen.dashed
                    }
                }
                self.change(d)
            }
        }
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
