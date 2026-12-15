use crate::{
    editor::{Editor, Tool},
    files::Result,
    model::segment,
    render::Mark,
};
use eframe::egui::*;
use emath::{Rot2, Vec2 as V};
use serde::{Deserialize, Serialize};

#[derive(Clone, Copy, Debug, Default, Serialize, Deserialize, PartialEq, Eq)]
pub enum Kind {
    #[default]
    Forward,
    Equilibrium,
    Resonance,
    Retro,
    Dashed,
    Blocked,
    Dipole,
    Pair,
    Fishhook,
}
use Kind::*;
impl Kind {
    pub const ALL: [Self; 9] = [
        Forward,
        Equilibrium,
        Resonance,
        Retro,
        Dashed,
        Blocked,
        Dipole,
        Pair,
        Fishhook,
    ];
    pub fn name(self) -> &'static str {
        match self {
            Forward => "Forward",
            Equilibrium => "Equilibrium",
            Resonance => "Resonance",
            Retro => "Retrosynthesis",
            Dashed => "Dashed",
            Blocked => "No reaction",
            Dipole => "Dipole",
            Pair => "Electron pair",
            Fishhook => "Fishhook",
        }
    }
    pub fn curved(self) -> bool {
        matches!(self, Pair | Fishhook)
    }
    pub fn reaction(self) -> bool {
        matches!(self, Forward | Equilibrium | Dashed)
    }
}
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(default)]
pub struct Quantities {
    pub extent: f64,
    pub yield_percent: f64,
    pub basis: usize,
    pub basis_mass: bool,
    #[serde(skip_serializing_if = "Vec::is_empty")]
    pub inputs: Vec<crate::amounts::Input>,
    pub use_basis: bool,
}
impl Default for Quantities {
    fn default() -> Self {
        Self {
            extent: 1.,
            yield_percent: 100.,
            basis: 0,
            basis_mass: false,
            inputs: vec![],
            use_basis: false,
        }
    }
}
impl Quantities {
    pub fn individual(&self) -> bool {
        !self.use_basis && !self.inputs.is_empty()
    }
    pub fn valid(&self) -> bool {
        self.inputs.len() <= 32
            && self.inputs.iter().all(|i| i.valid())
            && self.extent.is_finite()
            && self.extent > 0.
            && self.extent <= 1e9
            && (0.0..=100.).contains(&self.yield_percent)
    }
}
// Leading coordinates retain the original two-item project representation.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct Shaft(
    pub V,
    pub V,
    #[serde(default)] pub Kind,
    #[serde(default)] pub f32,
    #[serde(default)] pub Quantities,
);
impl From<(V, V)> for Shaft {
    fn from((a, b): (V, V)) -> Self {
        Self::new(a, b, Forward)
    }
}
impl Shaft {
    pub fn new(a: V, b: V, kind: Kind) -> Self {
        Self(
            a,
            b,
            kind,
            if kind.curved() { 105. } else { 0. },
            Default::default(),
        )
    }
    pub fn set_kind(&mut self, k: Kind) {
        if k.curved() != self.2.curved() {
            self.3 = if k.curved() { 105. } else { 0. }
        }
        self.2 = k
    }
    pub fn reverse(&mut self) {
        std::mem::swap(&mut self.0, &mut self.1);
        self.4.inputs.clear();
        self.3 = -self.3
    }
    pub fn valid(&self) -> bool {
        self.4.valid()
            && self.3.is_finite()
            && self.3.abs() <= 300.
            && (self.2.curved() || self.3 == 0.)
    }
    fn normal(&self) -> V {
        let v = self.1 - self.0;
        vec2(v.y, -v.x).normalized()
    }
    pub fn middle(&self) -> V {
        (self.0 + self.1) * 0.5
            + self.normal() * (self.1 - self.0).length() * 0.5 * (self.3.to_radians() / 4.).tan()
    }
    pub fn bend(&mut self, p: V) {
        let sag = (p - (self.0 + self.1) * 0.5).dot(self.normal());
        self.3 = (4.
            * (2. * sag / (self.1 - self.0).length().max(1.))
                .atan()
                .to_degrees())
        .clamp(-300., 300.);
    }
    fn center(&self) -> V {
        (self.0 + self.1) * 0.5
            - self.normal() * ((self.1 - self.0).length() * 0.5 / (self.3.to_radians() * 0.5).tan())
    }
    pub fn path(&self) -> Vec<V> {
        if !self.2.curved() || self.3.abs() < 0.1 {
            return vec![self.0, self.1];
        }
        let c = self.center();
        let steps = 2 * ((self.3.abs() / 6.).ceil() as usize).max(6);
        let mut pts = Vec::with_capacity(steps + 1);
        pts.push(self.0);
        for i in 1..steps {
            pts.push(
                c + Rot2::from_angle(self.3.to_radians() * i as f32 / steps as f32) * (self.0 - c),
            )
        }
        pts.push(self.1);
        pts
    }
    pub fn touches(&self, p: V) -> bool {
        self.path().windows(2).any(|w| segment(p, w[0], w[1]) < 9.)
    }
    pub fn marks(&self) -> Vec<Mark> {
        use Mark::{Head, Line};
        let Self(a, b, kind, angle, _) = *self;
        let u = (b - a).normalized();
        let len = (b - a).length();
        let n = self.normal();
        let mut out = vec![];
        if len < 0.01 {
            return out;
        }
        let h = (len * 0.28).min(13.);
        let w = h * 0.4;
        let mid = (a + b) * 0.5;
        let tip = |p: V, d: V| Head(p, p - d * h + d.rot90() * w, p - d * h - d.rot90() * w);
        match kind {
            Equilibrium => {
                for (end, d) in [(b, u), (a, -u)] {
                    let offset = vec2(d.y, -d.x);
                    let point = end + offset * w * 0.75;
                    out.push(Line(point - d * len, point));
                    out.push(Head(point, point - d * h, point - d * h + offset * w));
                }
            }
            Retro => {
                for sign in [-1., 1.] {
                    out.push(Line(a + n * w * sign, b - u * h * 0.5 + n * w * sign));
                    out.push(Line(b, b - u * h + n * w * sign * 2.))
                }
            }
            Pair | Fishhook => {
                let pts = self.path();
                let last = pts.len() - 1;
                let d = (b - pts[last - 1]).normalized();
                for s in pts.windows(2) {
                    out.push(Line(s[0], s[1]))
                }
                let side = d.rot90() * w * if angle < 0. { -1. } else { 1. };
                out.push(Line(b, b - d * h + side));
                if kind == Pair {
                    out.push(Line(b, b - d * h - side))
                }
            }
            _ => {
                if kind == Dashed {
                    let count = (len / 10.).ceil().clamp(1., 2048.) as usize;
                    let step = (b - a) / count as f32;
                    for i in 0..count {
                        let from = a + step * i as f32;
                        out.push(Line(from, from + step * 0.6))
                    }
                } else {
                    out.push(Line(a, b - u * h * 0.5))
                }
                out.push(tip(b, u));
                match kind {
                    Resonance => out.push(tip(a, -u)),
                    Dipole => out.push(Line(a + n * w * 1.6, a - n * w * 1.6)),
                    Blocked => {
                        for s in [-1., 1.] {
                            let v = (n + u * s) * w * 1.5;
                            out.push(Line(mid - v, mid + v))
                        }
                    }
                    _ => {}
                }
            }
        }
        out
    }
    pub fn from_xml(node: roxmltree::Node, a: V, b: V) -> Result<Self> {
        let attr = |key| node.attribute(key).unwrap_or("");
        let head = node
            .attribute("ArrowheadHead")
            .or_else(|| node.attribute("ArrowHeadHead"))
            .unwrap_or("Full");
        let tail = node
            .attribute("ArrowheadTail")
            .or_else(|| node.attribute("ArrowHeadTail"))
            .unwrap_or("None");
        let angle = if attr("AngularSize").is_empty() {
            0.
        } else {
            attr("AngularSize")
                .parse::<f32>()
                .map_err(|_| "Bad arc angle")?
        };
        let kind = if attr("Dipole") == "yes" {
            Dipole
        } else if !matches!(attr("NoGo"), "" | "None" | "no") {
            Blocked
        } else if attr("ArrowType") == "RetroSynthetic"
            || attr("ArrowType") == "RetroSynthesis"
            || attr("ArrowheadType") == "Angle" && !attr("ArrowShaftSpacing").is_empty()
        {
            Retro
        } else if head.starts_with("Half") && tail.starts_with("Half") {
            Equilibrium
        } else if head == "Full" && tail == "Full" {
            Resonance
        } else if head.starts_with("Half") {
            Fishhook
        } else if angle != 0. || attr("ArrowheadType") == "Angle" {
            Pair
        } else if attr("LineType") == "Dashed" {
            Dashed
        } else if head == "Full" && tail == "None" {
            Forward
        } else {
            return Err("Unsupported arrowhead combination".into());
        };
        let arrow = Self(a, b, kind, angle, Default::default());
        if !arrow.valid() {
            return Err("Unsupported arrow curvature".into());
        }
        Ok(arrow)
    }
    pub fn attributes(&self, pos: &impl Fn(V) -> String) -> String {
        let mut attrs=match self.2{
Forward=>r#"ArrowheadHead="Full" ArrowheadType="Solid""#,
Resonance=>r#"ArrowheadHead="Full" ArrowheadTail="Full" ArrowheadType="Solid""#,
Equilibrium=>r#"ArrowheadHead="HalfLeft" ArrowheadTail="HalfLeft" ArrowShaftSpacing="400" ArrowheadType="Solid""#,
Retro=>r#"ArrowheadHead="Full" ArrowheadType="Angle" ArrowShaftSpacing="400" ArrowType="RetroSynthetic""#,
Dashed=>r#"ArrowheadHead="Full" LineType="Dashed""#,
Blocked=>r#"ArrowheadHead="Full" NoGo="Cross""#,
Dipole=>r#"ArrowheadHead="Full" Dipole="yes""#,
Pair=>r#"ArrowheadHead="Full" ArrowheadType="Angle""#,
Fishhook=>r#"ArrowheadHead="HalfLeft" ArrowheadType="Angle""#
}.to_string();
        if self.2.curved() && self.3.abs() >= 0.1 {
            let c = self.center();
            let radius = (self.0 - c).length();
            attrs += &format!(
                r#" AngularSize="{}" Center3D="{} 0" MajorAxisEnd3D="{} 0" MinorAxisEnd3D="{} 0""#,
                self.3,
                pos(c),
                pos(c + vec2(radius, 0.)),
                pos(c + vec2(0., radius))
            )
        }
        attrs
    }
}
impl Editor {
    pub fn arrow_options(&mut self, ui: &mut Ui) {
        let selected = &self.selection.arrows;
        let kind = selected
            .first()
            .map(|&i| self.doc.arrows[i].2)
            .unwrap_or(self.arrow_kind);
        let mut choice = kind;
        ComboBox::from_id_salt("arrow_style")
            .selected_text(kind.name())
            .show_ui(ui, |ui| {
                for k in Kind::ALL {
                    ui.horizontal(|ui| {
                        let (r, _) = ui.allocate_exact_size(vec2(52., 26.), Sense::hover());
                        let o = r.center() + vec2(0., if k.curved() { 7. } else { 0. });
                        for mark in Shaft::new(vec2(-34., 0.), vec2(34., 0.), k).marks() {
                            mark.draw(ui.painter(), o, 0.64, false)
                        }
                        ui.selectable_value(&mut choice, k, k.name());
                    });
                }
            });
        let mut d = self.doc.clone();
        if choice != kind {
            self.arrow_kind = choice;
            for &i in selected {
                d.arrows[i].set_kind(choice)
            }
        }
        if !selected.is_empty() {
            if ui.button("Reverse").clicked() {
                for &i in selected {
                    d.arrows[i].reverse()
                }
            }
            if choice.curved() && ui.button("Flip arc").clicked() {
                for &i in selected {
                    d.arrows[i].3 *= -1.
                }
            }
        } else if self.tool == Tool::Arrow && choice.curved() {
            ui.small("Drag the midpoint with Select to bend.");
        }
        self.change(d)
    }
}
