//! Arrows: the catalog (straight, block, equilibrium, retrosynthetic, arc
//! and electron-pushing kinds), their styles and adjustment handles, and
//! electron-pushing arrows linked to atoms and bonds (WP8).
use crate::{
    editor::{hit_zoom, Editor, Hit, Tool},
    files::Result,
    model::{segment, Doc},
    render::{Mark, BLUE},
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
    Bold,
    /// Hollow block arrow.
    Hollow,
    /// Equilibrium whose reverse half is shorter.
    Unbalanced,
    /// No-go arrow with a hash through the shaft.
    NoGoHash,
}
use Kind::*;
impl Kind {
    pub const ALL: [Self; 13] = [
        Forward,
        Equilibrium,
        Resonance,
        Retro,
        Dashed,
        Blocked,
        Dipole,
        Pair,
        Fishhook,
        Bold,
        Hollow,
        Unbalanced,
        NoGoHash,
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
            Bold => "Bold",
            Hollow => "Block (hollow)",
            Unbalanced => "Unbalanced equilibrium",
            NoGoHash => "No reaction (hash)",
        }
    }
    /// Electron-pushing kinds: drawn curved by default and linked to atoms
    /// and bonds.
    pub fn curved(self) -> bool {
        matches!(self, Pair | Fishhook)
    }
    /// Kinds whose single shaft can be bent into an arc with the middle
    /// handle (block arrows too since R8-F, as in ChemDraw).
    pub fn arcs(self) -> bool {
        !matches!(self, Equilibrium | Unbalanced | Retro)
    }
    pub fn equilibrium(self) -> bool {
        matches!(self, Equilibrium | Unbalanced)
    }
    pub fn reaction(self) -> bool {
        matches!(self, Forward | Equilibrium | Dashed | Bold | Unbalanced | Retro)
    }
    /// A retrosynthetic arrow points from the product to its precursors
    /// (R4-2): the reactants are at its head.
    pub fn retro(self) -> bool {
        self == Retro
    }
}
/// Arrowhead size from the catalog (Large is the original geometry).
#[derive(Clone, Copy, Debug, Default, Serialize, Deserialize, PartialEq, Eq)]
pub enum Size {
    #[default]
    Large,
    Medium,
    Small,
}
impl Size {
    pub const ALL: [Self; 3] = [Size::Large, Size::Medium, Size::Small];
    pub fn factor(self) -> f32 {
        match self {
            Size::Large => 1.,
            Size::Medium => 0.75,
            Size::Small => 0.5,
        }
    }
    pub fn letter(self) -> &'static str {
        match self {
            Size::Large => "L",
            Size::Medium => "M",
            Size::Small => "S",
        }
    }
}
#[derive(Clone, Copy, Debug, Default, Serialize, Deserialize, PartialEq, Eq)]
pub enum Head {
    /// Solid for straight kinds, angled for electron-pushing kinds.
    #[default]
    Auto,
    Solid,
    Hollow,
    Angled,
}
/// One-sided ("half") arrowheads, relative to the direction of travel.
#[derive(Clone, Copy, Debug, Default, Serialize, Deserialize, PartialEq, Eq)]
pub enum Half {
    #[default]
    Full,
    Left,
    Right,
}
#[derive(Clone, Copy, Debug, Default, Serialize, Deserialize, PartialEq)]
#[serde(default)]
pub struct Style {
    pub size: Size,
    pub head: Head,
    pub half: Half,
    /// A second head at the tail.
    pub both: bool,
    /// Head-size multiplier from the head-shape handle (0 means 1).
    pub scale: f32,
    /// Equilibrium: fraction cut from the tail of the forward half.
    pub cut_a: f32,
    /// Equilibrium: fraction cut from the tail of the reverse half.
    pub cut_b: f32,
    /// Arrow colour; `None` draws in the foreground colour (WP-C).
    #[serde(skip_serializing_if = "Option::is_none")]
    pub color: Option<[u8; 3]>,
    /// Exact ChemDraw arrowhead geometry (R7-1): `HeadSize`,
    /// `ArrowheadCenterSize` and `ArrowheadWidth`; `None` uses `size`.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub exact: Option<crate::cdxml_attrs::HeadGeom>,
    /// Line width of this arrow in drawing units (ChemDraw `LineWidth` on
    /// the arrow, R7-1); `None` uses the document line width.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub line_width: Option<f32>,
    /// Block arrow shaft and fill (ChemDraw `ArrowShaftSpacing` and
    /// `FadePercent` on a hollow arrow, R8-F `crate::fills`). On a block
    /// arrow it takes precedence over `spacing`.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub block: Option<crate::fills::Block>,
    /// ChemDraw `ArrowShaftSpacing` other than Bondpaper's own (R8-4,
    /// `crate::arrow_spacing`): equilibrium shaft gap, block shaft width.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub spacing: Option<crate::arrow_spacing::Spacing>,
    /// ChemDraw drawing order (`Z`) when read from a file: the arrow is
    /// drawn among the shapes, under those drawn after it (R8-V,
    /// `crate::visual_fix`).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub z: Option<i64>,
    /// Attributes kept from the ChemDraw file (R9-R, `crate::resave`).
    #[serde(default, skip_serializing_if = "crate::resave::no_keep")]
    pub keep: u64,
    /// Elliptical arc: axis ratio and direction of a ChemDraw arc whose
    /// `MajorAxisEnd3D` and `MinorAxisEnd3D` differ (R9-V,
    /// `crate::arc_ellipse`); `None` is a circular arc.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub ellipse: Option<crate::arc_ellipse::Ellipse>,
    /// Individual Definition (R9-5, `crate::pagedef_user`).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub page_def: Option<crate::pagedef::PageDef>,
}
impl Style {
    pub fn k(&self) -> f32 {
        self.size.factor() * if self.scale > 0. { self.scale } else { 1. }
    }
    fn valid(&self) -> bool {
        self.exact.is_none_or(|g| g.valid())
            && self.ellipse.is_none_or(|e| e.valid())
            && self.block.is_none_or(|b| b.valid())
            && self.line_width.is_none_or(|w| w.is_finite() && (0.05..=40.).contains(&w))
            && self.spacing.is_none_or(|s| s.valid())
            && self.scale.is_finite()
            && (0.0..=4.).contains(&self.scale)
            && (0.0..=0.9).contains(&self.cut_a)
            && (0.0..=0.9).contains(&self.cut_b)
    }
}
/// What an electron-pushing arrow end is attached to. Bonds are named by
/// their atoms so bond renumbering never detaches an arrow.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Serialize, Deserialize)]
pub enum Target {
    Atom(usize),
    Bond(usize, usize),
}
impl Target {
    pub fn pos(self, d: &Doc) -> Option<V> {
        match self {
            Target::Atom(i) => d.atoms.get(i).map(|a| a.p),
            Target::Bond(i, j) => Some((d.atoms.get(i)?.p + d.atoms.get(j)?.p) * 0.5),
        }
    }
    /// Renumber after atom `gone` was removed; None when it referenced it.
    fn without(self, gone: usize) -> Option<Self> {
        let f = |i: usize| (i != gone).then(|| i - usize::from(i > gone));
        Some(match self {
            Target::Atom(i) => Target::Atom(f(i)?),
            Target::Bond(i, j) => Target::Bond(f(i)?, f(j)?),
        })
    }
    fn map(self, f: &dyn Fn(usize) -> Option<usize>) -> Option<Self> {
        Some(match self {
            Target::Atom(i) => Target::Atom(f(i)?),
            Target::Bond(i, j) => Target::Bond(f(i)?, f(j)?),
        })
    }
}
#[derive(Clone, Copy, Debug, PartialEq, Serialize, Deserialize)]
pub struct Anchor {
    pub target: Target,
    /// Arrow end relative to the target position.
    pub offset: V,
}
#[derive(Clone, Copy, Debug, Default, PartialEq, Serialize, Deserialize)]
#[serde(default)]
pub struct Links {
    pub from: Option<Anchor>,
    pub to: Option<Anchor>,
}
impl Links {
    pub fn is_empty(&self) -> bool {
        self.from.is_none() && self.to.is_none()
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
    #[serde(default)] pub Style,
    #[serde(default)] pub Links,
);
impl From<(V, V)> for Shaft {
    fn from((a, b): (V, V)) -> Self {
        Self::new(a, b, Forward)
    }
}
fn dir(v: V) -> V {
    if v.length() < 1e-6 {
        vec2(1., 0.)
    } else {
        v.normalized()
    }
}
/// Left of travel for direction `d` (y points down).
fn left(d: V) -> V {
    vec2(d.y, -d.x)
}
fn polyline_len(pts: &[V]) -> f32 {
    pts.windows(2).map(|w| (w[1] - w[0]).length()).sum()
}
/// Shorten a polyline by `cut` at its end.
fn trim_end(mut pts: Vec<V>, mut cut: f32) -> Vec<V> {
    while pts.len() >= 2 && cut > 0. {
        let n = pts.len();
        let seg = (pts[n - 1] - pts[n - 2]).length();
        if seg > cut {
            pts[n - 1] = pts[n - 1] + (pts[n - 2] - pts[n - 1]) * (cut / seg);
            break;
        }
        cut -= seg;
        if n == 2 {
            pts[1] = pts[0];
            break;
        }
        pts.pop();
    }
    pts
}
fn dashed(out: &mut Vec<Mark>, pts: &[V]) {
    let (on, off) = (6., 4.);
    let mut phase = 0f32;
    for w in pts.windows(2) {
        let (a, b) = (w[0], w[1]);
        let len = (b - a).length();
        let mut t = 0.;
        while t < len {
            let period = phase % (on + off);
            if period < on {
                let step = (on - period).min(len - t);
                out.push(Mark::Line(
                    a + (b - a) * (t / len),
                    a + (b - a) * ((t + step) / len),
                ));
                t += step;
                phase += step
            } else {
                let step = (on + off - period).min(len - t);
                t += step;
                phase += step
            }
        }
    }
}
fn bold(out: &mut Vec<Mark>, pts: &[V], half: f32) {
    for w in pts.windows(2) {
        let n = left(dir(w[1] - w[0])) * half;
        out.push(Mark::Head(w[0] + n, w[1] + n, w[1] - n));
        out.push(Mark::Head(w[0] + n, w[1] - n, w[0] - n));
    }
}
/// An arrowhead with its tip at `p`, pointing along `d`.
fn head(out: &mut Vec<Mark>, p: V, d: V, h: f32, w: f32, shape: Head, half: Half) {
    let base = p - d * h;
    let (l, r) = (base + left(d) * w, base - left(d) * w);
    let (hl, hr) = match half {
        Half::Full => (l, r),
        Half::Left => (l, base),
        Half::Right => (base, r),
    };
    match shape {
        Head::Hollow => {
            out.push(Mark::Line(p, hl));
            out.push(Mark::Line(hl, hr));
            out.push(Mark::Line(hr, p))
        }
        Head::Angled => {
            if half != Half::Right {
                out.push(Mark::Line(p, l))
            }
            if half != Half::Left {
                out.push(Mark::Line(p, r))
            }
        }
        _ => out.push(Mark::Head(p, hl, hr)),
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
            Default::default(),
            Default::default(),
        )
    }
    pub fn set_kind(&mut self, k: Kind) {
        if k.curved() != self.2.curved() {
            self.3 = if k.curved() { 105. } else { 0. }
        }
        if !k.arcs() {
            self.3 = 0.
        }
        if !k.curved() {
            self.6 = Links::default()
        }
        self.2 = k
    }
    pub fn reverse(&mut self) {
        std::mem::swap(&mut self.0, &mut self.1);
        self.4.inputs.clear();
        let st = &mut self.5;
        std::mem::swap(&mut st.cut_a, &mut st.cut_b);
        let links = &mut self.6;
        std::mem::swap(&mut links.from, &mut links.to);
        self.3 = -self.3
    }
    pub fn valid(&self) -> bool {
        let anchor =
            |a: &Option<Anchor>| a.is_none_or(|a| a.offset.is_finite() && a.offset.length() < 1e4);
        self.4.valid()
            && self.3.is_finite()
            && self.3.abs() <= 300.
            && (self.2.arcs() || self.3 == 0.)
            && self.5.valid()
            && anchor(&self.6.from)
            && anchor(&self.6.to)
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
        if !self.2.curved() && self.3.abs() < 1. {
            self.3 = 0.
        }
    }
    /// Centre of a circular arc through the two ends.
    pub fn arc_center(&self) -> V {
        self.center()
    }
    fn center(&self) -> V {
        (self.0 + self.1) * 0.5
            - self.normal() * ((self.1 - self.0).length() * 0.5 / (self.3.to_radians() * 0.5).tan())
    }
    pub fn path(&self) -> Vec<V> {
        // A sweep read from a file is checked only after the arrow is built
        // (R8-F reads block arrows first): never size by a wild angle.
        if !self.2.arcs() || self.3.abs() < 0.1 || !self.3.is_finite() {
            return vec![self.0, self.1];
        }
        if let Some(e) = self.5.ellipse {
            return crate::arc_ellipse::path(self, e);
        }
        let c = self.center();
        let steps = 2 * ((self.3.abs().min(360.) / 6.).ceil() as usize).max(6);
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
    /// Head length and half width.
    pub fn head_size(&self) -> (f32, f32) {
        if let Some(g) = self.5.exact {
            let k = if self.5.scale > 0. { self.5.scale } else { 1. };
            return (g.length() * k, g.half_width() * k);
        }
        let len = (self.1 - self.0).length();
        let h = (len * 0.28).min(13.) * self.5.k();
        (h, h * 0.4)
    }
    fn shape(&self) -> Head {
        match self.5.head {
            Head::Auto if self.2.curved() => Head::Angled,
            Head::Auto => Head::Solid,
            h => h,
        }
    }
    fn half(&self) -> Half {
        if self.2 == Fishhook && self.5.half == Half::Full {
            if self.3 < 0. {
                Half::Left
            } else {
                Half::Right
            }
        } else {
            self.5.half
        }
    }
    /// The head-shape handle: the outer corner of the head at `.1`.
    pub fn head_handle(&self) -> Option<V> {
        if matches!(self.2, Retro | Hollow) || self.2.equilibrium() {
            return None;
        }
        let pts = self.path();
        let d = dir(self.1 - pts[pts.len() - 2]);
        let (h, w) = self.head_size();
        Some(self.1 - d * h + left(d) * w)
    }
    pub fn marks(&self) -> Vec<Mark> {
        use Mark::{Head as Tri, Line};
        let (a, b, kind) = (self.0, self.1, self.2);
        let st = self.5;
        let u = dir(b - a);
        let len = (b - a).length();
        let n = self.normal();
        let mut out = vec![];
        if len < 0.01 {
            return out;
        }
        let (h, w) = self.head_size();
        match kind {
            Equilibrium | Unbalanced => {
                // Each shaft sits half the ChemDraw spacing off the axis.
                let side = st.spacing.map_or(w * 0.75, |s| s.length() * 0.5);
                for (i, (end, d)) in [(b, u), (a, -u)].into_iter().enumerate() {
                    let offset = vec2(d.y, -d.x);
                    let (mut cut, mut shrink) = (if i == 0 { st.cut_a } else { st.cut_b }, 0.);
                    if kind == Unbalanced && i == 1 {
                        shrink = 0.25;
                        cut = cut.max(0.)
                    }
                    let point = end + offset * side - d * len * shrink;
                    let span = len * (1. - 2. * shrink) * (1. - cut);
                    out.push(Line(point - d * span, point));
                    if self.shape() == Head::Angled {
                        out.push(Line(point, point - d * h + offset * w))
                    } else {
                        out.push(Tri(point, point - d * h, point - d * h + offset * w));
                    }
                }
            }
            Retro => {
                for sign in [-1., 1.] {
                    out.push(Line(a + n * w * sign, b - u * h * 0.5 + n * w * sign));
                    out.push(Line(b, b - u * h + n * w * sign * 2.))
                }
            }
            Hollow => {
                // Block arrow outline, curved with an arc (R8-F); its tinted
                // fill is drawn under it by `fills::block_fills_of`; shaft and
                // head sizes from `ArrowShaftSpacing` and `HeadSize` (R8-4).
                for s in crate::fills::block_outline(self).windows(2) {
                    out.push(Line(s[0], s[1]))
                }
            }
            _ => {
                let pts = self.path();
                let last = pts.len() - 1;
                let d_end = dir(b - pts[last - 1]);
                let d_start = dir(a - pts[1]);
                let shape = self.shape();
                let straight = pts.len() == 2;
                // Exact ChemDraw heads end the shaft at their centre notch.
                let notch = st.exact.map(|g| g.center() * if st.scale > 0. { st.scale } else { 1. });
                let cut = |s: Head| match (s, notch) {
                    (Head::Solid | Head::Hollow, Some(c)) => c.min(h),
                    (Head::Solid, None) => h * 0.5,
                    (Head::Hollow, None) => h,
                    _ => 0.,
                };
                let two = st.both || kind == Resonance;
                let mut shaft = pts.clone();
                if straight {
                    shaft = trim_end(shaft, cut(shape));
                    if two {
                        shaft.reverse();
                        shaft = trim_end(shaft, cut(shape));
                        shaft.reverse()
                    }
                }
                match kind {
                    Dashed => dashed(&mut out, &shaft),
                    Bold => bold(&mut out, &shaft, 1.7 * st.k().max(0.6)),
                    _ => {
                        if straight {
                            out.push(Line(shaft[0], shaft[1]))
                        } else {
                            for s in shaft.windows(2) {
                                out.push(Line(s[0], s[1]))
                            }
                        }
                    }
                }
                let half = self.half();
                match notch {
                    Some(c) if matches!(shape, Head::Solid | Head::Hollow) => {
                        crate::cdxml_attrs::notched_head(&mut out, b, d_end, h, w, c, shape == Head::Hollow, half);
                        if two {
                            crate::cdxml_attrs::notched_head(&mut out, a, d_start, h, w, c, shape == Head::Hollow, half);
                        }
                    }
                    _ => {
                        head(&mut out, b, d_end, h, w, shape, half);
                        if two {
                            head(&mut out, a, d_start, h, w, shape, half);
                        }
                    }
                }
                // Midpoint and its tangent for the no-go marks.
                let total = polyline_len(&pts);
                let mut walked = 0.;
                let (mut mid, mut tangent) = ((a + b) * 0.5, u);
                for s in pts.windows(2) {
                    let seg = (s[1] - s[0]).length();
                    if walked + seg >= total * 0.5 && seg > 0. {
                        mid = s[0] + (s[1] - s[0]) * ((total * 0.5 - walked) / seg);
                        tangent = dir(s[1] - s[0]);
                        break;
                    }
                    walked += seg
                }
                let tn = left(tangent);
                let w0 = (len * 0.28).min(13.) * 0.4;
                match kind {
                    Dipole => {
                        let dn = left(-d_start);
                        let foot = a - d_start * w0 * 0.9;
                        out.push(Line(foot + dn * w0 * 1.6, foot - dn * w0 * 1.6))
                    }
                    Blocked => {
                        for s in [-1., 1.] {
                            let v = (tn + tangent * s) * w0 * 1.5;
                            out.push(Line(mid - v, mid + v))
                        }
                    }
                    NoGoHash => {
                        for s in [-1., 1.] {
                            let c = mid + tangent * s * w0 * 0.7;
                            let v = (tn * 1.2 + tangent * 0.5) * w0 * 1.4;
                            out.push(Line(c - v, c + v))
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
        // ChemDraw counts AngularSize counter-clockwise on the page, the
        // opposite of Bondpaper's bend (checked against ChemDraw's drawing
        // of the Alcohol Metabolism sample).
        let angle = if attr("AngularSize").is_empty() {
            0.
        } else {
            -attr("AngularSize")
                .parse::<f32>()
                .map_err(|_| "Bad arc angle")?
        };
        let head_type = attr("ArrowheadType");
        let half_head = head.starts_with("Half");
        // A curve without arrowheads is a line figure, not an arrow (R8-V).
        if head == "None" && matches!(tail, "None" | "") {
            return Err("No arrowheads".into());
        }
        let kind = if attr("Dipole") == "yes" {
            Dipole
        } else if attr("NoGo") == "Hash" {
            NoGoHash
        } else if !matches!(attr("NoGo"), "" | "None" | "no") {
            Blocked
        } else if attr("ArrowType") == "RetroSynthetic"
            || attr("ArrowType") == "RetroSynthesis"
            || head_type == "Angle" && !attr("ArrowShaftSpacing").is_empty()
        {
            Retro
        } else if head_type == "Hollow" && !attr("ArrowShaftSpacing").is_empty() {
            Hollow
        } else if half_head && tail.starts_with("Half") {
            if matches!(attr("EquilibriumRatio"), "" | "1") {
                Equilibrium
            } else {
                Unbalanced
            }
        } else if attr("LineType") == "Bold" {
            Bold
        } else if angle != 0. {
            if half_head {
                Fishhook
            } else {
                Pair
            }
        } else if head == "Full" && tail == "Full" {
            Resonance
        } else if attr("LineType") == "Dashed" {
            Dashed
        } else if half_head && head_type == "Angle" {
            Fishhook
        } else if head == "Full" || half_head {
            Forward
        } else {
            return Err("Unsupported arrowhead combination".into());
        };
        let mut style = Style {
            exact: crate::cdxml_attrs::head_geom(node),
            line_width: crate::cdxml_attrs::own_line_width(node),
            spacing: crate::arrow_spacing::read(node, kind, crate::cdxml_attrs::points_per_unit(node)),
            ..Style::default()
        };
        if let Ok(size) = attr("HeadSize").parse::<f32>() {
            style.size = if size >= 875. {
                Size::Large
            } else if size >= 625. {
                Size::Medium
            } else {
                Size::Small
            }
        }
        let auto = if kind.curved() { "Angle" } else { "Solid" };
        if !kind.equilibrium() && !matches!(kind, Retro | Hollow) && head_type != auto {
            style.head = match head_type {
                "Hollow" => Head::Hollow,
                "Angle" => Head::Angled,
                "Solid" => Head::Solid,
                _ => Head::Auto,
            }
        }
        if !kind.equilibrium() && kind != Fishhook {
            style.half = match head {
                "HalfLeft" => Half::Left,
                "HalfRight" => Half::Right,
                _ => Half::Full,
            };
            style.both = kind != Resonance && tail != "None" && !tail.is_empty();
        }
        let mut arrow = Self(
            a,
            b,
            kind,
            angle,
            Default::default(),
            style,
            Default::default(),
        );
        if arrow.2.arcs() && arrow.3.abs() >= 0.1 {
            arrow.5.ellipse = crate::arc_ellipse::read(node);
        }
        crate::fills::read_arrow(node, &mut arrow);
        if !arrow.valid() {
            return Err("Unsupported arrow curvature".into());
        }
        Ok(arrow)
    }
    pub fn attributes(&self, pos: &impl Fn(V) -> String) -> String {
        let st = self.5;
        let kind = self.2;
        let half = |fallback: &'static str| match st.half {
            Half::Left => "HalfLeft",
            Half::Right => "HalfRight",
            Half::Full => fallback,
        };
        let head_type = match self.shape() {
            Head::Hollow => "Hollow",
            Head::Angled => "Angle",
            _ => "Solid",
        };
        let gap = crate::arrow_spacing::value(kind, st.spacing);
        let mut attrs = match kind {
            Equilibrium => format!(r#"ArrowheadHead="HalfLeft" ArrowheadTail="HalfLeft" ArrowShaftSpacing="{gap}" ArrowheadType="Solid""#),
            Unbalanced => format!(r#"ArrowheadHead="HalfLeft" ArrowheadTail="HalfLeft" ArrowShaftSpacing="{gap}" ArrowheadType="Solid" EquilibriumRatio="2""#),
            Retro => format!(r#"ArrowheadHead="Full" ArrowheadType="Angle" ArrowShaftSpacing="{gap}" ArrowType="RetroSynthetic""#),
            Hollow => crate::fills::block_attrs(self),
            Fishhook => format!(r#"ArrowheadHead="{}" ArrowheadType="{head_type}""#, half("HalfLeft")),
            _ => {
                let mut s = format!(r#"ArrowheadHead="{}" ArrowheadType="{head_type}""#, half("Full"));
                if kind == Resonance || st.both {
                    s += &format!(r#" ArrowheadTail="{}""#, half("Full"))
                }
                s += match kind {
                    Dashed => r#" LineType="Dashed""#,
                    Bold => r#" LineType="Bold""#,
                    Blocked => r#" NoGo="Cross""#,
                    NoGoHash => r#" NoGo="Hash""#,
                    Dipole => r#" Dipole="yes""#,
                    _ => "",
                };
                s
            }
        };
        if let Some(g) = st.exact {
            attrs += &g.attributes(st.scale)
        } else if st.size != Size::Large {
            attrs += &format!(r#" HeadSize="{}""#, (st.size.factor() * 1000.) as i32)
        }
        if self.2.arcs() && self.3.abs() >= 0.1 {
            let c = self.center();
            let radius = (self.0 - c).length();
            // An elliptical arc keeps its axes (R9-V).
            let (c, major, minor) = match st.ellipse {
                Some(e) => crate::arc_ellipse::axes(self, e),
                None => (c, c + vec2(radius, 0.), c + vec2(0., radius)),
            };
            attrs += &format!(
                r#" AngularSize="{}" Center3D="{} 0" MajorAxisEnd3D="{} 0" MinorAxisEnd3D="{} 0""#,
                -self.3,
                pos(c),
                pos(major),
                pos(minor)
            )
        }
        attrs
    }
}

// ------------------------------------------------------------------ catalog

/// One entry of the arrow catalog: what the Arrow tool draws.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Preset {
    pub kind: Kind,
    pub style: Style,
    /// Arc angle in degrees (positive bows to the left of travel).
    pub arc: f32,
}
impl Preset {
    pub fn of(kind: Kind) -> Self {
        Self {
            kind,
            style: Style::default(),
            arc: if kind.curved() { 105. } else { 0. },
        }
    }
    pub fn shaft(self, a: V, b: V) -> Shaft {
        let mut s = Shaft::new(a, b, self.kind);
        s.3 = self.arc;
        s.5 = self.style;
        s
    }
}
/// The full catalog, grouped as (group, label, preset).
pub fn catalog() -> Vec<(&'static str, String, Preset)> {
    let mut out = vec![];
    let with = |kind: Kind, f: &dyn Fn(&mut Style)| {
        let mut p = Preset::of(kind);
        f(&mut p.style);
        p
    };
    for size in Size::ALL {
        let l = size.letter();
        for (name, p) in [
            ("Solid", Preset::of(Forward)),
            ("Bold", Preset::of(Bold)),
            ("Dashed", Preset::of(Dashed)),
            ("One-sided left", with(Forward, &|s| s.half = Half::Left)),
            ("One-sided right", with(Forward, &|s| s.half = Half::Right)),
            ("Resonance", Preset::of(Resonance)),
            ("No-go cross", Preset::of(Blocked)),
            ("No-go hash", Preset::of(NoGoHash)),
            ("Equilibrium", Preset::of(Equilibrium)),
            ("Unbalanced equilibrium", Preset::of(Unbalanced)),
        ] {
            let mut p = p;
            p.style.size = size;
            out.push(("Straight", format!("{name} ({l})"), p))
        }
    }
    for size in [Size::Large, Size::Medium] {
        let mut p = Preset::of(Hollow);
        p.style.size = size;
        out.push(("Block", format!("Hollow block ({})", size.letter()), p))
    }
    for size in [Size::Large, Size::Small] {
        let mut p = Preset::of(Retro);
        p.style.size = size;
        out.push(("Other", format!("Retrosynthetic ({})", size.letter()), p))
    }
    out.push(("Other", "Dipole".into(), Preset::of(Dipole)));
    for deg in [90., 120., 180., 270.] {
        for (dir, sign) in [("clockwise", 1.), ("counter-clockwise", -1.)] {
            let full = Preset {
                kind: Pair,
                style: with(Pair, &|s| s.head = Head::Solid).style,
                arc: deg * sign,
            };
            out.push(("Arc", format!("Arc {deg}° {dir}"), full));
            out.push((
                "Arc",
                format!("Arc {deg}° {dir}, half head"),
                Preset {
                    kind: Fishhook,
                    style: with(Fishhook, &|s| s.head = Head::Solid).style,
                    arc: deg * sign,
                },
            ));
            let mut two = full;
            two.style.both = true;
            out.push(("Arc", format!("Arc {deg}° {dir}, two heads"), two));
        }
    }
    out.push(("Mechanism", "Electron pushing".into(), Preset::of(Pair)));
    out.push(("Mechanism", "Radical pushing".into(), Preset::of(Fishhook)));
    out
}

/// Arrow-tool state on the editor.
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct ToolState {
    pub style: Style,
    /// Arc for new arrows; None uses the kind's default.
    pub arc: Option<f32>,
    /// Modifiers held during the current canvas drag.
    pub shift: bool,
    pub alt: bool,
}
impl Editor {
    pub fn arrow_preset(&self) -> Preset {
        let mut p = Preset::of(self.arrow_kind);
        p.style = self.arrow_tool.style;
        if let Some(a) = self.arrow_tool.arc {
            if self.arrow_kind.arcs() {
                p.arc = a
            }
        }
        p
    }
    pub fn set_arrow_preset(&mut self, p: Preset) {
        self.arrow_kind = p.kind;
        self.arrow_tool.style = p.style;
        self.arrow_tool.arc = Some(p.arc);
    }
}

// --------------------------------------------------------------- drawing

/// Where an electron-pushing arrow end snaps: an atom or a bond centre.
pub fn snap_target(d: &Doc, p: V, zoom: f32) -> Option<Target> {
    match hit_zoom(d, p, zoom) {
        Hit::Node(i) => Some(Target::Atom(i)),
        Hit::Edge(i) => {
            let b = &d.bonds[i];
            Some(Target::Bond(b.0, b.1))
        }
        _ => None,
    }
}
/// The arrow end beside `t`, offset toward `toward` so it clears the label.
fn beside(d: &Doc, t: Target, toward: V) -> Option<V> {
    let p = t.pos(d)?;
    let gap = match t {
        Target::Atom(_) => 11.,
        Target::Bond(..) => 5.,
    };
    Some(p + dir(toward - p) * gap)
}
fn anchor(d: &Doc, t: Target, end: V) -> Option<Anchor> {
    Some(Anchor {
        target: t,
        offset: end - t.pos(d)?,
    })
}
/// A point that a Shift-started arrow connects to: an end or the middle of
/// an existing arrow.
pub fn connect_point(d: &Doc, p: V, zoom: f32) -> Option<V> {
    let tol = 10. / zoom.max(1e-3);
    d.arrows
        .iter()
        .flat_map(|a| {
            let pts = a.path();
            [a.0, a.1, pts[pts.len() / 2]]
        })
        .filter(|c| (*c - p).length() <= tol)
        .min_by(|x, y| (*x - p).length().total_cmp(&(*y - p).length()))
}
fn snap15(from: V, to: V) -> V {
    let delta = to - from;
    let step = std::f32::consts::PI / 12.;
    from + V::angled((delta.angle() / step).round() * step) * delta.length()
}
/// The Arrow tool gesture from `p` to `q`.
pub fn draw(e: &Editor, d: &mut Doc, p: V, q: V, free: bool) {
    let click = (q - p).length() < 5.;
    let preset = e.arrow_preset();
    if click {
        if let Hit::Arr(i) = hit_zoom(d, p, e.zoom) {
            reset_or_reverse(&mut d.arrows[i], preset);
            return;
        }
    }
    let mut start = p;
    if e.arrow_tool.shift {
        if let Some(c) = connect_point(d, p, e.zoom) {
            start = c
        }
    }
    let electron = preset.kind.curved();
    let from = electron.then(|| snap_target(d, p, e.zoom)).flatten();
    let to = (electron && !click)
        .then(|| snap_target(d, q, e.zoom))
        .flatten()
        .filter(|t| Some(*t) != from);
    let target_pos = |t: Option<Target>| t.and_then(|t| t.pos(d));
    let raw_end = if let Some(t) = target_pos(to) {
        t
    } else if click {
        start + vec2(120., 0.)
    } else if free {
        q
    } else {
        snap15(start, q)
    };
    let raw_start = target_pos(from).unwrap_or(start);
    let a = from
        .and_then(|t| beside(d, t, raw_end))
        .unwrap_or(raw_start);
    let b = to.and_then(|t| beside(d, t, raw_start)).unwrap_or(raw_end);
    if (b - a).length() < 2. {
        return;
    }
    let mut s = preset.shaft(a, b);
    s.6 = Links {
        from: from.and_then(|t| anchor(d, t, a)),
        to: to.and_then(|t| anchor(d, t, b)),
    };
    d.arrows.push(s)
}
/// Clicking an arrow with the arrow tool: a modified arrow (or one of
/// another kind) is reset to the tool's arrow keeping its ends; an
/// unmodified one is reversed.
pub fn reset_or_reverse(s: &mut Shaft, preset: Preset) {
    let same =
        s.2 == preset.kind && s.5 == preset.style && (s.3.abs() - preset.arc.abs()).abs() < 0.5;
    if same {
        s.reverse()
    } else {
        let sign = if s.3 < 0. && s.2.curved() { -1. } else { 1. };
        s.set_kind(preset.kind);
        s.5 = preset.style;
        s.3 = if preset.kind.arcs() {
            preset.arc * sign
        } else {
            0.
        };
    }
}
/// Arrow handles under Select/Lasso: head shape, middle arc, ends (15°
/// angle snap unless Alt; Alt on an equilibrium end shortens one half).
/// Returns true when `p` grabbed a handle.
pub fn handle_drag(e: &Editor, d: &mut Doc, i: usize, p: V, q: V) -> bool {
    let arrow = d.arrows[i].clone();
    let (a, b) = (arrow.0, arrow.1);
    let alone = e.selection.arrows == [i] && e.selection.len() == 1;
    let alt = e.arrow_tool.alt;
    if alone {
        if let Some(c) = arrow.head_handle() {
            if (p - c).length() < 5. {
                let pts = arrow.path();
                let dv = dir(b - pts[pts.len() - 2]);
                let len = (b - a).length();
                let base = (len * 0.28).min(13.) * arrow.5.size.factor();
                let h = (b - q).dot(dv).max(1.);
                d.arrows[i].5.scale = (h / base.max(0.1)).clamp(0.3, 4.);
                return true;
            }
        }
    }
    if (arrow.2.curved() || (arrow.2.arcs() && alone)) && (p - arrow.middle()).length() < 9. {
        d.arrows[i].bend(q);
        return true;
    }
    let len = (b - a).length().max(1.);
    let u = dir(b - a);
    for end in [0, 1] {
        let (this, other) = if end == 0 { (a, b) } else { (b, a) };
        if (p - this).length() < 10. && (q - other).length() > 10. {
            let s = &mut d.arrows[i];
            if alt && s.2.equilibrium() {
                let inward = if end == 0 {
                    (q - a).dot(u)
                } else {
                    (b - q).dot(u)
                };
                let cut = (inward / len).clamp(0., 0.9);
                if end == 0 {
                    s.5.cut_a = cut
                } else {
                    s.5.cut_b = cut
                }
                return true;
            }
            let mut pos = if alt { q } else { snap15(other, q) };
            let mut link = None;
            if arrow.2.curved() {
                if let Some(t) = snap_target(d, q, e.zoom) {
                    pos = beside(d, t, other).unwrap_or(pos);
                    link = anchor(d, t, pos)
                }
            }
            let s = &mut d.arrows[i];
            if end == 0 {
                s.0 = pos;
                s.6.from = link
            } else {
                s.1 = pos;
                s.6.to = link
            }
            return true;
        }
    }
    false
}

// --------------------------------------------------------------- links

/// Move linked arrow ends after their atoms or bonds moved.
pub fn reroute(d: &mut Doc) {
    for k in 0..d.arrows.len() {
        let links = d.arrows[k].6;
        if links.is_empty() {
            continue;
        }
        for (end, slot) in [(0, links.from), (1, links.to)] {
            let Some(anchor) = slot else { continue };
            match anchor.target.pos(d) {
                Some(p) => {
                    let s = &mut d.arrows[k];
                    if end == 0 {
                        s.0 = p + anchor.offset
                    } else {
                        s.1 = p + anchor.offset
                    }
                }
                None => {
                    let l = &mut d.arrows[k].6;
                    if end == 0 {
                        l.from = None
                    } else {
                        l.to = None
                    }
                }
            }
        }
    }
}
/// After an arrow itself was moved, keep its links with new offsets.
pub fn refresh_offsets(d: &mut Doc, i: usize) {
    let s = d.arrows[i].clone();
    let mut links = s.6;
    for (end, slot) in [(s.0, &mut links.from), (s.1, &mut links.to)] {
        if let Some(a) = slot {
            match a.target.pos(d) {
                Some(p) => a.offset = end - p,
                None => *slot = None,
            }
        }
    }
    d.arrows[i].6 = links
}
/// Renumber links after atom `gone` was removed.
pub fn atom_removed(d: &mut Doc, gone: usize) {
    for s in &mut d.arrows {
        for slot in [&mut s.6.from, &mut s.6.to] {
            if let Some(a) = slot {
                match a.target.without(gone) {
                    Some(t) => a.target = t,
                    None => *slot = None,
                }
            }
        }
    }
}
/// Renumber links with an atom index map (copy, paste, duplicate).
pub fn remap(s: &mut Shaft, f: &dyn Fn(usize) -> Option<usize>) {
    for slot in [&mut s.6.from, &mut s.6.to] {
        if let Some(a) = slot {
            match a.target.map(f) {
                Some(t) => a.target = t,
                None => *slot = None,
            }
        }
    }
}
/// Hovering an electron-pushing arrow highlights the linked atoms and bonds.
pub fn paint_hover(d: &Doc, p: V, painter: &Painter, o: Pos2, z: f32) {
    let Some(s) = d.arrows.iter().find(|a| !a.6.is_empty() && a.touches(p)) else {
        return;
    };
    for anchor in [s.6.from, s.6.to].into_iter().flatten() {
        match anchor.target {
            Target::Atom(i) => {
                if let Some(a) = d.atoms.get(i) {
                    painter.circle_stroke(o + a.p * z, 12. * z, Stroke::new(2., BLUE));
                }
            }
            Target::Bond(i, j) => {
                if let (Some(x), Some(y)) = (d.atoms.get(i), d.atoms.get(j)) {
                    painter.line_segment(
                        [o + x.p * z, o + y.p * z],
                        Stroke::new(9. * z, BLUE.gamma_multiply(0.3)),
                    );
                }
            }
        }
    }
}
/// Selection decorations: end handles, the middle arc handle with its
/// angle, and the head-shape handle.
pub fn paint_selected(s: &Shaft, alone: bool, painter: &Painter, o: Pos2, z: f32) {
    if s.2.curved() || (s.2.arcs() && alone) {
        let m = o + s.middle() * z;
        painter.circle_stroke(m, 5., Stroke::new(2., BLUE));
        if alone && s.3.abs() >= 0.5 {
            painter.text(
                m + vec2(0., -14.),
                Align2::CENTER_CENTER,
                format!("{:.0}°", s.3.abs()),
                FontId::proportional(11.),
                BLUE,
            );
        }
    }
    for p in [s.0, s.1] {
        painter.circle_filled(o + p * z, 5., BLUE);
    }
    if alone {
        if let Some(c) = s.head_handle() {
            let c = o + c * z;
            painter.add(Shape::convex_polygon(
                vec![
                    c + vec2(0., -4.),
                    c + vec2(4., 0.),
                    c + vec2(0., 4.),
                    c + vec2(-4., 0.),
                ],
                Color32::WHITE,
                Stroke::new(1.5, BLUE),
            ));
        }
    }
    painter.add(Shape::line(
        s.path().into_iter().map(|p| o + p * z).collect(),
        Stroke::new(10. * z, BLUE.gamma_multiply(0.16)),
    ));
}

impl Editor {
    pub fn arrow_options(&mut self, ui: &mut Ui) {
        let selected = self.selection.arrows.clone();
        let current = selected
            .first()
            .map(|&i| {
                let s = &self.doc.arrows[i];
                Preset {
                    kind: s.2,
                    style: s.5,
                    arc: s.3,
                }
            })
            .unwrap_or_else(|| self.arrow_preset());
        let mut choice = None;
        let label = catalog()
            .into_iter()
            .find(|(_, _, p)| {
                p.kind == current.kind
                    && p.style == current.style
                    && (p.arc.abs() - current.arc.abs()).abs() < 0.5
            })
            .map_or_else(|| current.kind.name().to_string(), |x| x.1);
        ComboBox::from_id_salt("arrow_style")
            .selected_text(label)
            .height(420.)
            .show_ui(ui, |ui| {
                let mut group = "";
                for (g, name, p) in catalog() {
                    if g != group {
                        ui.label(RichText::new(g).small().strong());
                        group = g
                    }
                    ui.horizontal(|ui| {
                        let (r, _) = ui.allocate_exact_size(vec2(52., 26.), Sense::hover());
                        let o = r.center() + vec2(0., if p.arc != 0. { 7. } else { 0. });
                        for mark in p.shaft(vec2(-24., 0.), vec2(24., 0.)).marks() {
                            mark.draw(ui.painter(), o, 0.8, false)
                        }
                        if ui.selectable_label(false, name).clicked() {
                            choice = Some(p)
                        }
                    });
                }
            });
        let mut d = self.doc.clone();
        if let Some(p) = choice {
            self.set_arrow_preset(p);
            for &i in &selected {
                let s = &mut d.arrows[i];
                s.set_kind(p.kind);
                s.5 = p.style;
                if p.kind.arcs() {
                    s.3 = p.arc
                }
            }
        }
        let mut style = current.style;
        let before = style;
        ComboBox::from_id_salt("arrow_head")
            .selected_text(match style.head {
                Head::Auto => "Head: default",
                Head::Solid => "Head: solid",
                Head::Hollow => "Head: hollow",
                Head::Angled => "Head: angled",
            })
            .show_ui(ui, |ui| {
                for (h, n) in [
                    (Head::Auto, "Default"),
                    (Head::Solid, "Solid"),
                    (Head::Hollow, "Hollow"),
                    (Head::Angled, "Angled"),
                ] {
                    ui.selectable_value(&mut style.head, h, n);
                }
            });
        ComboBox::from_id_salt("arrow_size")
            .selected_text(format!("Size {}", style.size.letter()))
            .show_ui(ui, |ui| {
                for s in Size::ALL {
                    ui.selectable_value(&mut style.size, s, s.letter());
                }
            });
        ui.checkbox(&mut style.both, "Both ends");
        // Block arrow fill and shaft width (R8-F).
        crate::fills::arrow_ui(ui, current.kind, &mut style, self.doc.style.stroke);
        if style != before && choice.is_none() {
            if selected.is_empty() {
                self.arrow_tool.style = style
            }
            for &i in &selected {
                d.arrows[i].5 = style
            }
        }
        if !selected.is_empty() {
            if ui.button("Reverse").clicked() {
                for &i in &selected {
                    d.arrows[i].reverse()
                }
            }
            if current.kind.arcs() && ui.button("Flip arc").clicked() {
                for &i in &selected {
                    d.arrows[i].3 *= -1.
                }
            }
            if ui.button("Straighten").clicked() {
                for &i in &selected {
                    d.arrows[i].3 = 0.
                }
            }
        } else if self.tool == Tool::Arrow {
            ui.small("Click an arrow to reset or reverse it. Shift starts at an arrow's end.");
        }
        self.change(d)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::editor::Tool;

    #[test]
    fn catalog_entries_render_and_round_trip() {
        let cat = catalog();
        assert!(cat.len() >= 50);
        let mut d = Doc::default();
        for (n, (_, name, p)) in cat.iter().enumerate() {
            let y = 60. * n as f32;
            let s = p.shaft(vec2(0., y), vec2(96., y));
            assert!(s.valid(), "{name}");
            assert!(!s.marks().is_empty(), "{name}");
            assert!(s.touches(s.path()[s.path().len() / 2]), "{name}");
            d.arrows.push(s);
        }
        let json = serde_json::to_string(&d).unwrap();
        let back = Doc::parse(&json, "bond").unwrap();
        assert_eq!(back.arrows, d.arrows);
        roxmltree::Document::parse(&d.svg(false)).unwrap();
        // CDXML keeps kinds, sizes, half heads and arcs.
        let other = Doc::parse(&d.cdxml(), "cdxml").unwrap();
        for (a, b) in d.arrows.iter().zip(&other.arrows) {
            assert_eq!(a.5.size, b.5.size);
            assert!((a.3 - b.3).abs() < 0.01);
            if a.3 == 0. {
                assert_eq!(a.2, b.2);
                assert_eq!(a.5.half, b.5.half);
            }
        }
    }
    #[test]
    fn sizes_and_heads_differ() {
        let big = Preset::of(Forward).shaft(V::ZERO, vec2(100., 0.));
        let mut small = big.clone();
        small.5.size = Size::Small;
        assert!(small.head_size().0 < big.head_size().0);
        let mut hollow = big.clone();
        hollow.5.head = Head::Hollow;
        assert!(hollow.marks().iter().all(|m| matches!(m, Mark::Line(..))));
        let mut half = big.clone();
        half.5.half = Half::Left;
        // The half head lies on the left of travel (negative y).
        let tri = half
            .marks()
            .into_iter()
            .find_map(|m| {
                if let Mark::Head(a, b, c) = m {
                    Some([a, b, c])
                } else {
                    None
                }
            })
            .unwrap();
        assert!(tri.iter().all(|p| p.y <= 0.01));
    }
    #[test]
    fn any_straight_arrow_bends_with_middle_handle() {
        let mut e = Editor::default();
        e.doc
            .arrows
            .push(Shaft::new(V::ZERO, vec2(120., 0.), Forward));
        e.selection.arrows = vec![0];
        let (d, _) = e.select_drag(vec2(60., 0.), vec2(60., -30.), false);
        assert!(d.arrows[0].3 > 10.);
        assert!(d.arrows[0].valid());
        assert!(d.arrows[0].path().len() > 2);
        // Equilibrium arrows cannot be arced.
        let mut s = Shaft::new(V::ZERO, vec2(120., 0.), Equilibrium);
        s.3 = 40.;
        assert!(!s.valid());
    }
    #[test]
    fn end_handle_snaps_to_15_degrees_unless_alt() {
        let mut e = Editor::default();
        e.doc
            .arrows
            .push(Shaft::new(V::ZERO, vec2(100., 0.), Forward));
        let (d, _) = e.select_drag(vec2(100., 0.), vec2(100., 21.), false);
        let angle = d.arrows[0].1.angle().to_degrees();
        assert!((angle - 15.).abs() < 0.01, "{angle}");
        e.arrow_tool.alt = true;
        let (d, _) = e.select_drag(vec2(100., 0.), vec2(100., 21.), false);
        assert_eq!(d.arrows[0].1, vec2(100., 21.));
    }
    #[test]
    fn alt_drag_shortens_one_equilibrium_half() {
        let mut e = Editor::default();
        e.doc
            .arrows
            .push(Shaft::new(V::ZERO, vec2(100., 0.), Equilibrium));
        e.arrow_tool.alt = true;
        let (d, _) = e.select_drag(vec2(100., 0.), vec2(70., 0.), false);
        let s = &d.arrows[0];
        assert_eq!((s.0, s.1), (V::ZERO, vec2(100., 0.)));
        assert!((s.5.cut_b - 0.3).abs() < 1e-4);
        assert_eq!(s.5.cut_a, 0.);
        let lens: Vec<f32> = s
            .marks()
            .iter()
            .filter_map(|m| {
                if let Mark::Line(a, b) = m {
                    Some((*b - *a).length())
                } else {
                    None
                }
            })
            .collect();
        assert!(
            (lens[0] - 100.).abs() < 0.01 && (lens[1] - 70.).abs() < 0.01,
            "{lens:?}"
        );
    }
    #[test]
    fn head_shape_handle_scales_head() {
        let mut e = Editor::default();
        e.doc
            .arrows
            .push(Shaft::new(V::ZERO, vec2(100., 0.), Forward));
        e.selection.arrows = vec![0];
        let c = e.doc.arrows[0].head_handle().unwrap();
        let (d, _) = e.select_drag(c, c - vec2(13., 0.), false);
        assert!((d.arrows[0].5.scale - 2.).abs() < 0.01);
        assert!(d.arrows[0].head_size().0 > 25.);
    }
    #[test]
    fn same_tool_click_resets_then_reverses() {
        let mut e = Editor {
            tool: Tool::Arrow,
            ..Default::default()
        };
        let (d, _) = e.gesture(Tool::Arrow, V::ZERO, vec2(100., 0.), false);
        e.change(d);
        // Modify: bend it.
        e.doc.arrows[0].3 = 50.;
        let (d, _) = e.gesture(Tool::Arrow, vec2(50., -10.), vec2(50., -10.), false);
        e.change(d);
        let s = &e.doc.arrows[0];
        assert_eq!(e.doc.arrows.len(), 1);
        assert_eq!((s.0, s.1, s.3), (V::ZERO, vec2(100., 0.), 0.));
        let (d, _) = e.gesture(Tool::Arrow, vec2(50., 0.), vec2(50., 0.), false);
        e.change(d);
        assert_eq!(
            (e.doc.arrows[0].0, e.doc.arrows[0].1),
            (vec2(100., 0.), V::ZERO)
        );
    }
    #[test]
    fn shift_connects_new_arrow_to_existing_end() {
        let mut e = Editor::default();
        e.doc
            .arrows
            .push(Shaft::new(V::ZERO, vec2(100., 0.), Forward));
        e.arrow_tool.shift = true;
        let (d, _) = e.gesture(Tool::Arrow, vec2(104., 3.), vec2(104., 100.), false);
        assert_eq!(d.arrows.len(), 2);
        assert_eq!(d.arrows[1].0, vec2(100., 0.));
        e.arrow_tool.shift = false;
        let (d, _) = e.gesture(Tool::Arrow, vec2(104., 3.), vec2(104., 100.), false);
        assert_eq!(d.arrows[1].0, vec2(104., 3.));
    }
    #[test]
    fn electron_arrows_link_and_follow_structure() {
        let mut e = Editor {
            arrow_kind: Pair,
            ..Default::default()
        };
        e.doc.add(V::ZERO, "O");
        e.doc.add(vec2(48., 0.), "C");
        e.doc.add(vec2(96., 0.), "C");
        e.doc.link(0, 1, 1);
        e.doc.link(1, 2, 2);
        // From the O atom to the C=C bond.
        let (d, _) = e.gesture(Tool::Arrow, V::ZERO, vec2(72., 1.), false);
        e.change(d);
        let s = e.doc.arrows[0].clone();
        assert_eq!(s.6.from.unwrap().target, Target::Atom(0));
        assert_eq!(s.6.to.unwrap().target, Target::Bond(1, 2));
        assert!((s.0 - V::ZERO).length() < 12.);
        assert!((s.1 - vec2(72., 0.)).length() < 6.);
        // Moving the molecule without the arrow re-routes it.
        e.selection.atoms = vec![0, 1, 2];
        e.nudge(vec2(10., 20.));
        let t = e.doc.arrows[0].clone();
        assert!((t.0 - (s.0 + vec2(10., 20.))).length() < 1e-3);
        assert!((t.1 - (s.1 + vec2(10., 20.))).length() < 1e-3);
        // Moving only the atom at one end moves only that end.
        e.selection = Default::default();
        e.selection.atoms = vec![0];
        e.nudge(vec2(0., 30.));
        let u = e.doc.arrows[0].clone();
        assert!((u.0 - (t.0 + vec2(0., 30.))).length() < 1e-3);
        assert!((u.1 - t.1).length() < 1e-3);
        // Moving the arrow alone keeps it where it was put, still linked.
        e.selection = Default::default();
        e.selection.arrows = vec![0];
        e.nudge(vec2(5., 0.));
        let w = e.doc.arrows[0].clone();
        assert!((w.0 - (u.0 + vec2(5., 0.))).length() < 1e-3);
        assert!(w.6.from.is_some());
        // Deleting the source atom unlinks that end only; renumbering keeps
        // the bond link.
        e.selection = Default::default();
        e.selection.atoms = vec![0];
        e.delete();
        let x = &e.doc.arrows[0];
        assert!(x.6.from.is_none());
        assert_eq!(x.6.to.unwrap().target, Target::Bond(0, 1));
        // Survives the .bond format.
        let back = Doc::parse(&serde_json::to_string(&e.doc).unwrap(), "bond").unwrap();
        assert_eq!(back.arrows, e.doc.arrows);
    }
    #[test]
    fn legacy_five_field_arrows_load() {
        let json = r#"{"atoms":[],"bonds":[],"notes":[],"arrows":[[[0,0],[50,0],"Pair",90.0,{"extent":1.0,"yield_percent":100.0,"basis":0,"basis_mass":false,"use_basis":false}]]}"#;
        let d = Doc::parse(json, "bond").unwrap();
        assert_eq!(d.arrows[0].2, Pair);
        assert_eq!(d.arrows[0].5, Style::default());
        assert!(d.arrows[0].6.is_empty());
    }
}
