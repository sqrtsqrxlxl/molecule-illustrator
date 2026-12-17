//! BioDraw shapes (R6-5): ChemDraw `<bioshape>` objects.
//!
//! A bio shape is a figure (`Figure::bio`) whose frame is the shape's own
//! frame in the file: `xyz` is the centre, `MajorAxisEnd3D` the end of the
//! x axis and `MinorAxisEnd3D` the end of the y axis. Every shape type is
//! drawn as a parametric outline in that frame, so selecting, moving,
//! turning, flipping, scaling and recolouring work as for any figure, and
//! the object is written back as a `<bioshape>` with the same type and
//! parameters. Plasmid maps share the figure slot (`Bio::Plasmid`,
//! `crate::plasmid`).
//!
//! The outlines are Bondpaper's own drawings of each kind of object; only
//! the frame, the size parameters and the colour come from the file.
use crate::{
    figures::{blend, Figure, FigureKind, Pen, Shade},
    files::escape,
    render::Mark,
};
use emath::{vec2, Vec2 as V};
use serde::{Deserialize, Serialize};
use std::f32::consts::{PI, TAU};

/// Drawing units per point at the default bond length (30 pt).
pub const PT: f32 = crate::model::L / 30.;

/// ChemDraw's bio shape types, in the order of their CDX values.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq, Hash, Serialize, Deserialize)]
pub enum BioKind {
    #[default]
    Undefined,
    Enzyme1,
    Enzyme2,
    Receptor,
    GProteinAlpha,
    GProteinBeta,
    GProteinGamma,
    Immunoglobin,
    IonChannel,
    EndoplasmicReticulum,
    Golgi,
    MembraneLine,
    MembraneArc,
    MembraneEllipse,
    MembraneMicelle,
    Dna,
    HelixProtein,
    Mitochondrion,
    Cloud,
    TRna,
    RibosomeA,
    RibosomeB,
}
use BioKind::*;

/// (kind, CDXML `BioShapeType`, name shown in Bondpaper).
const NAMES: [(BioKind, &str, &str); 22] = [
    (Undefined, "Undefined", "Bio shape"),
    (Enzyme1, "1SubstrateEnzyme", "1-substrate enzyme"),
    (Enzyme2, "2SubstrateEnzyme", "2-substrate enzyme"),
    (Receptor, "Receptor", "Receptor"),
    (GProteinAlpha, "GProteinAlpha", "G protein α"),
    (GProteinBeta, "GProteinBeta", "G protein β"),
    (GProteinGamma, "GProteinGamma", "G protein γ"),
    (Immunoglobin, "Immunoglobin", "Immunoglobulin"),
    (IonChannel, "IonChannel", "Ion channel"),
    (EndoplasmicReticulum, "EndoplasmicReticulum", "Endoplasmic reticulum"),
    (Golgi, "Golgi", "Golgi apparatus"),
    (MembraneLine, "MembraneLine", "Membrane line"),
    (MembraneArc, "MembraneArc", "Membrane arc"),
    (MembraneEllipse, "MembraneEllipse", "Membrane ellipse"),
    (MembraneMicelle, "MembraneMicelle", "Micelle"),
    (Dna, "DNA", "DNA double helix"),
    (HelixProtein, "HelixProtein", "Helix protein"),
    (Mitochondrion, "Mitochondrion", "Mitochondrion"),
    (Cloud, "Cloud", "Cloud"),
    (TRna, "tRNA", "tRNA"),
    (RibosomeA, "RibosomeA", "Ribosome (large subunit)"),
    (RibosomeB, "RibosomeB", "Ribosome (small subunit)"),
];
impl BioKind {
    /// Every type (CDX value = index).
    #[cfg(test)]
    pub const ALL: [BioKind; 22] = {
        let mut a = [Undefined; 22];
        let mut i = 0;
        while i < 22 {
            a[i] = NAMES[i].0;
            i += 1
        }
        a
    };
    /// The kinds offered in the Bio shapes palette flyout.
    pub const PALETTE: [BioKind; 21] = {
        let mut a = [Undefined; 21];
        let mut i = 0;
        while i < 21 {
            a[i] = NAMES[i + 1].0;
            i += 1
        }
        a
    };
    pub fn cdxml(self) -> &'static str {
        NAMES[self as usize].1
    }
    pub fn name(self) -> &'static str {
        NAMES[self as usize].2
    }
    pub fn from_cdxml(s: &str) -> Option<Self> {
        NAMES.iter().find(|n| n.1.eq_ignore_ascii_case(s.trim())).map(|n| n.0)
    }
    /// Kinds whose height comes from their parameters, not the minor axis.
    fn fixed_height(self) -> bool {
        matches!(self, MembraneLine | Dna | HelixProtein)
    }
    /// Default half width and half height in points.
    fn default_size(self) -> (f32, f32) {
        match self {
            Undefined => (24., 18.),
            Enzyme1 | Enzyme2 => (24., 22.),
            Receptor => (15., 45.),
            GProteinAlpha | GProteinBeta => (11., 18.),
            GProteinGamma => (17., 9.),
            Immunoglobin => (24., 40.),
            IonChannel => (30., 45.),
            EndoplasmicReticulum => (30., 30.),
            Golgi => (28., 24.),
            MembraneLine => (120., 15.),
            MembraneArc => (100., 60.),
            MembraneEllipse => (60., 45.),
            MembraneMicelle => (25., 25.),
            Dna => (60., 10.),
            HelixProtein => (50., 40.),
            Mitochondrion => (22., 13.),
            Cloud => (40., 22.),
            TRna => (20., 26.),
            RibosomeA => (12., 9.),
            RibosomeB => (9., 6.),
        }
    }
}

/// CDXML size attributes that are lengths in points (kept in drawing units).
const LENGTHS: [&str; 10] = [
    "MembraneElementSize",
    "DNAWaveLength",
    "DNAWaveWidth",
    "DNAWaveOffset",
    "DNAWaveHeight",
    "CylinderWidth",
    "CylinderHeight",
    "CylinderDistance",
    "PipeWidth",
    "HelixProteinExtra",
];
/// CDXML size attributes that are proportions (kept as read).
const RATIOS: [&str; 3] = ["EnzymeReceptorSize", "NeckWidth", "GproteinUpperHeight"];
/// Attributes written from the figure itself rather than kept verbatim.
const OWN: [&str; 12] = [
    "id",
    "xyz",
    "BoundingBox",
    "color",
    "FillType",
    "BioShapeType",
    "MajorAxisEnd3D",
    "MinorAxisEnd3D",
    "MembraneStartAngle",
    "MembraneEndAngle",
    "Z",
    "LineWidth",
];

/// A ChemDraw bio shape.
#[derive(Clone, Debug, Default, PartialEq, Serialize, Deserialize)]
pub struct BioShape {
    pub kind: BioKind,
    /// The file's minor axis is `y + skew · x` (ChemDraw's axes need not be
    /// exactly perpendicular).
    #[serde(default)]
    pub skew: f32,
    /// The file gave no minor axis (it is written back as the centre).
    #[serde(default)]
    pub no_minor: bool,
    /// Size parameters by CDXML name; lengths in drawing units.
    #[serde(default)]
    pub params: Vec<(String, f32)>,
    /// Membrane arc: first angle and sweep in degrees, measured in the
    /// figure frame (`centre + cos t · x + sin t · y`).
    #[serde(default)]
    pub arc: Option<(f32, f32)>,
    /// Other attributes, written back unchanged.
    #[serde(default)]
    pub extra: Vec<(String, String)>,
}
impl BioShape {
    pub fn param(&self, k: &str) -> Option<f32> {
        self.params.iter().find(|p| p.0 == k).map(|p| p.1)
    }
    fn set(&mut self, k: &str, v: f32) {
        match self.params.iter_mut().find(|p| p.0 == k) {
            Some(p) => p.1 = v,
            None => self.params.push((k.to_string(), v)),
        }
    }
    fn valid(&self) -> bool {
        self.skew.is_finite()
            && self.skew.abs() < 100.
            && self.params.len() <= 32
            && self.params.iter().all(|p| p.1.is_finite() && p.1.abs() < 1e5 && xml_name(&p.0))
            && self.arc.is_none_or(|(a, s)| a.is_finite() && s.is_finite() && a.abs() <= 1e4 && (0. ..=360.).contains(&s))
            && extra_ok(&self.extra)
    }
}

/// What a bio figure stands for.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub enum Bio {
    Shape(BioShape),
    Plasmid(crate::plasmid::PlasmidMap),
}
impl Bio {
    pub fn valid(&self) -> bool {
        match self {
            Bio::Shape(s) => s.valid(),
            Bio::Plasmid(p) => p.valid(),
        }
    }
}

pub(crate) fn xml_name(s: &str) -> bool {
    let mut c = s.chars();
    s.len() <= 64
        && c.next().is_some_and(|f| f.is_ascii_alphabetic())
        && c.all(|x| x.is_ascii_alphanumeric() || x == '_' || x == '-')
}
pub(crate) fn extra_ok(v: &[(String, String)]) -> bool {
    v.len() <= 64 && v.iter().all(|(k, x)| xml_name(k) && x.len() <= 4096)
}

// ------------------------------------------------------------ reading

pub(crate) fn floats(s: &str) -> Option<Vec<f32>> {
    s.split_whitespace().map(|v| v.parse::<f32>().ok().filter(|x| x.is_finite())).collect()
}
pub(crate) fn point(n: roxmltree::Node, k: &str) -> Option<V> {
    let v = floats(n.attribute(k)?)?;
    (v.len() >= 2).then(|| vec2(v[0], v[1]))
}
pub(crate) fn number(n: roxmltree::Node, k: &str) -> Option<f32> {
    n.attribute(k)?.trim().parse::<f32>().ok().filter(|v| v.is_finite())
}
/// A CDXML colour index (`palette[i - 2]`).
pub(crate) fn color(n: roxmltree::Node, k: &str, palette: &[[u8; 3]]) -> Option<[u8; 3]> {
    n.attribute(k)?.trim().parse::<usize>().ok()?.checked_sub(2).and_then(|i| palette.get(i).copied())
}
/// A colour's CDXML index in the colour table being written.
pub(crate) fn color_index(palette: &mut Vec<[u8; 3]>, rgb: [u8; 3]) -> usize {
    palette.iter().position(|&c| c == rgb).unwrap_or_else(|| {
        palette.push(rgb);
        palette.len() - 1
    }) + 2
}
/// Fill as ChemDraw writes it: `FillType`, or the value a CDX file stores
/// under the same property number as `ArrowheadType` (1 = none, 2 = solid).
pub(crate) fn fill_type<'a>(n: roxmltree::Node<'a, '_>) -> Option<&'a str> {
    n.attribute("FillType").or_else(|| match n.attribute("ArrowheadType") {
        Some("Solid") => Some("None"),
        Some("Hollow") => Some("Solid"),
        _ => None,
    })
}
pub(crate) fn apply_fill(pen: &mut Pen, fill: Option<&str>) {
    pen.filled = fill.is_some_and(|t| t != "None" && t != "Unspecified");
    pen.shade = match fill {
        Some(t) if t.contains("Shad") || t.contains("Gradient") => Shade::Shaded,
        Some(t) if t.contains("Fade") => Shade::Faded,
        _ => Shade::Flat,
    };
    if pen.filled {
        pen.opacity = 100
    }
}
pub(crate) fn fill_name(pen: &Pen) -> &'static str {
    match (pen.filled, pen.shade) {
        (false, _) => "None",
        (true, Shade::Flat) => "Solid",
        (true, Shade::Shaded | Shade::Linear) => "Shaded",
        (true, Shade::Faded) => "Faded",
    }
}
/// Screen perpendicular of `v` (turned a quarter clockwise on screen, so
/// "up" for a rightward axis).
fn up(v: V) -> V {
    vec2(v.y, -v.x)
}

/// A figure for a `<bioshape>`; `None` when it has no usable frame.
pub fn from_cdxml(n: roxmltree::Node, scale: f32, palette: &[[u8; 3]]) -> Option<Figure> {
    let c = point(n, "xyz")? * scale;
    let major = point(n, "MajorAxisEnd3D")? * scale - c;
    let minor = point(n, "MinorAxisEnd3D").map_or(V::ZERO, |m| m * scale - c);
    if !(major.length() >= 0.05 && c.abs().max_elem() < 1e6 && major.length() < 1e6 && minor.length() < 1e6) {
        return None;
    }
    let raw_type = n.attribute("BioShapeType").unwrap_or("Undefined");
    let kind = BioKind::from_cdxml(raw_type).unwrap_or(Undefined);
    let mut s = BioShape { kind, ..Default::default() };
    for k in LENGTHS {
        if let Some(v) = number(n, k) {
            s.params.push((k.to_string(), v * scale))
        }
    }
    for k in RATIOS {
        if let Some(v) = number(n, k) {
            s.params.push((k.to_string(), v))
        }
    }
    let ax = major.normalized();
    let along = minor.dot(ax);
    s.skew = along / major.length();
    let mut y = minor - ax * along;
    if y.length() < 0.5 {
        s.no_minor = true;
        s.skew = if minor.length() < 1e-3 { 0. } else { s.skew };
        y = up(ax) * default_height(&s, major.length());
    }
    if kind == MembraneArc {
        let a = number(n, "MembraneStartAngle").unwrap_or(0.);
        let b = number(n, "MembraneEndAngle").unwrap_or(a + 180.);
        let mut sweep = (b - a).rem_euclid(360.);
        if sweep < 1e-3 {
            sweep = 360.
        }
        // ChemDraw measures from the major axis towards the axis a quarter
        // turn clockwise on screen, whatever the minor axis's sign.
        let sign = if y.dot(up(ax) * -1.) >= 0. { 1. } else { -1. };
        s.arc = Some(if sign > 0. { (a, sweep) } else { (-a - sweep, sweep) });
    }
    for a in n.attributes() {
        let k = a.name();
        // Bondpaper's private attributes are read into the model (e.g. the
        // R9-5 `BondpaperPageDefinition`) and written from it.
        if OWN.contains(&k) || LENGTHS.contains(&k) || RATIOS.contains(&k) || k.starts_with("Bondpaper") {
            continue;
        }
        // A CDX fill read under the arrowhead property's name.
        if k == "ArrowheadType" && n.attribute("FillType").is_none() {
            continue;
        }
        if xml_name(k) && s.extra.len() < 64 {
            s.extra.push((k.to_string(), a.value().to_string()))
        }
    }
    if kind == Undefined && raw_type != "Undefined" && xml_name(raw_type) {
        s.extra.push(("BioShapeType".into(), raw_type.to_string()))
    }
    let mut pen = Pen::default();
    if let Some(rgb) = color(n, "color", palette) {
        pen.rgb = rgb
    }
    let bold = n.attribute("LineType").is_some_and(|t| t.contains("Bold"));
    pen.width = (number(n, "LineWidth").unwrap_or(if bold { 2. } else { 1. }) * scale).clamp(0.25, 16.);
    pen.dashed = n.attribute("LineType").is_some_and(|t| t.contains("Dash"));
    apply_fill(&mut pen, fill_type(n));
    let mut f = Figure::new(FigureKind::Ellipse, c - V::splat(4.), c + V::splat(4.), pen);
    f.center = c;
    f.x = major;
    f.y = y;
    f.bio = Some(Box::new(Bio::Shape(s)));
    f.valid().then_some(f)
}
/// Half height of a shape whose file gives no minor axis.
fn default_height(s: &BioShape, half_width: f32) -> f32 {
    let e = s.param("MembraneElementSize").unwrap_or(10. * PT);
    match s.kind {
        MembraneLine => 1.5 * e,
        MembraneMicelle => half_width,
        Dna => s.param("DNAWaveHeight").map_or(half_width * 0.25, |h| h * 0.5),
        HelixProtein => s.param("CylinderHeight").map_or(half_width * 0.8, |h| h * 0.5),
        _ => half_width * 0.6,
    }
    .max(1.)
}

// ------------------------------------------------------------ writing

fn pt(v: V) -> String {
    format!("{} {}", crate::cdxml_doc::num(v.x), crate::cdxml_doc::num(v.y))
}
/// The bounding box of points as CDXML `BoundingBox`.
pub(crate) fn bbox(points: impl IntoIterator<Item = V>, at: &dyn Fn(V) -> V) -> String {
    let (mut lo, mut hi) = (V::splat(f32::INFINITY), V::splat(f32::NEG_INFINITY));
    for p in points {
        let q = at(p);
        lo = lo.min(q);
        hi = hi.max(q);
    }
    if !lo.is_finite() {
        return "0 0 0 0".into();
    }
    format!("{} {}", pt(lo), pt(hi))
}

/// The CDXML element of a bio figure; `next` gives ids.
pub fn to_xml(f: &Figure, bio: &Bio, next: &mut usize, at: &dyn Fn(V) -> V, k: f32, palette: &mut Vec<[u8; 3]>) -> String {
    match bio {
        Bio::Shape(s) => shape_xml(f, s, next, at, k, palette),
        Bio::Plasmid(p) => crate::plasmid::to_xml(f, p, next, at, k, palette),
    }
}
fn shape_xml(f: &Figure, s: &BioShape, next: &mut usize, at: &dyn Fn(V) -> V, k: f32, palette: &mut Vec<[u8; 3]>) -> String {
    let id = *next;
    *next += 1;
    let minor = if s.no_minor { f.x * s.skew } else { f.y + f.x * s.skew };
    let ty = s
        .extra
        .iter()
        .find(|e| e.0 == "BioShapeType")
        .map_or(s.kind.cdxml().to_string(), |e| escape(&e.1));
    let mut x = format!(
        r#"<bioshape id="{id}" xyz="{} 0" BoundingBox="{}" color="{}" FillType="{}" BioShapeType="{ty}" MajorAxisEnd3D="{} 0" MinorAxisEnd3D="{} 0""#,
        pt(at(f.center)),
        bbox(extent(f), at),
        color_index(palette, f.pen.rgb),
        fill_name(&f.pen),
        pt(at(f.center + f.x)),
        pt(at(f.center + minor)),
    );
    if (f.pen.width * k - if bold(s) { 2. } else { 1. }).abs() > 0.05 {
        x += &format!(r#" LineWidth="{}""#, crate::cdxml_doc::num(f.pen.width * k))
    }
    for (name, v) in &s.params {
        let v = if LENGTHS.contains(&name.as_str()) { v * k } else { *v };
        x += &format!(r#" {name}="{}""#, crate::cdxml_doc::num(v));
    }
    if let Some((t0, sweep)) = s.arc {
        // Back to ChemDraw's convention (see `from_cdxml`).
        let ax = f.x.normalized();
        let sign = if f.y.dot(up(ax) * -1.) >= 0. { 1. } else { -1. };
        let start = if sign > 0. { t0 } else { -(t0 + sweep) };
        let mut end = start + sweep;
        if sweep < 359.99 && end > 360. {
            end -= 360.
        }
        x += &format!(
            r#" MembraneStartAngle="{}" MembraneEndAngle="{}""#,
            crate::cdxml_doc::num(start),
            crate::cdxml_doc::num(end)
        );
    }
    for (name, v) in &s.extra {
        if name != "BioShapeType" && xml_name(name) {
            x += &format!(r#" {name}="{}""#, escape(v))
        }
    }
    x + "/>"
}
fn bold(s: &BioShape) -> bool {
    s.extra.iter().any(|e| e.0 == "LineType" && e.1.contains("Bold"))
}

// ------------------------------------------------------------ drawing

/// One outline: points, closed (last point repeats the first), fillable.
struct Outline {
    points: Vec<V>,
    closed: bool,
    /// A thin stroke (tails, rungs) that never takes the fill.
    thin: bool,
}
fn closed(mut points: Vec<V>) -> Outline {
    if let Some(&p) = points.first() {
        points.push(p)
    }
    Outline { points, closed: true, thin: false }
}
fn open(points: Vec<V>) -> Outline {
    Outline { points, closed: false, thin: false }
}
fn thin(points: Vec<V>) -> Outline {
    Outline { points, closed: false, thin: true }
}

/// Frame of a figure: unit coordinates (u, v) → drawing units; +v is the
/// shape's top (its minor axis).
struct Frame {
    c: V,
    x: V,
    y: V,
}
impl Frame {
    fn of(f: &Figure) -> Self {
        Frame { c: f.center, x: f.x, y: f.y }
    }
    fn at(&self, u: f32, v: f32) -> V {
        self.c + self.x * u + self.y * v
    }
    fn map(&self, pts: &[(f32, f32)]) -> Vec<V> {
        pts.iter().map(|&(u, v)| self.at(u, v)).collect()
    }
}
fn ellipse_uv(cu: f32, cv: f32, ru: f32, rv: f32, n: usize) -> Vec<(f32, f32)> {
    (0..n).map(|i| {
        let t = TAU * i as f32 / n as f32;
        (cu + ru * t.cos(), cv + rv * t.sin())
    })
    .collect()
}
/// The unit ellipse with circular notches cut at the given angles: (angle
/// of the notch centre on the ellipse, notch radius).
fn notched(notches: &[(f32, f32)]) -> Vec<(f32, f32)> {
    let n = 160;
    let mut out = vec![];
    let centre = |a: f32| (a.cos(), a.sin());
    let inside = |p: (f32, f32)| {
        notches.iter().position(|&(a, r)| {
            let c = centre(a);
            (p.0 - c.0).hypot(p.1 - c.1) < r
        })
    };
    let mut i = 0;
    while i < n {
        let t = TAU * i as f32 / n as f32;
        let p = (t.cos(), t.sin());
        match inside(p) {
            None => {
                out.push(p);
                i += 1
            }
            Some(k) => {
                // Walk past the notch, then trace its arc through the shape.
                let (a, r) = notches[k];
                let c = centre(a);
                let entry = out.last().copied().unwrap_or(p);
                let mut j = i;
                while j < i + n && inside({
                    let t = TAU * j as f32 / n as f32;
                    (t.cos(), t.sin())
                }) == Some(k)
                {
                    j += 1
                }
                let t = TAU * j as f32 / n as f32;
                let exit = (t.cos(), t.sin());
                let a0 = (entry.1 - c.1).atan2(entry.0 - c.0);
                let mut a1 = (exit.1 - c.1).atan2(exit.0 - c.0);
                // Through the inside of the shape: the turn that passes the
                // direction towards the centre.
                let inward = (-c.1).atan2(-c.0);
                let norm = |x: f32| (x + 3. * TAU) % TAU;
                let ccw_has = norm(inward - a0) < norm(a1 - a0);
                if ccw_has {
                    while a1 < a0 {
                        a1 += TAU
                    }
                } else {
                    while a1 > a0 {
                        a1 -= TAU
                    }
                }
                for s in 1..24 {
                    let a = a0 + (a1 - a0) * s as f32 / 24.;
                    out.push((c.0 + r * a.cos(), c.1 + r * a.sin()))
                }
                i = j;
            }
        }
    }
    out
}
fn quad(a: (f32, f32), c: (f32, f32), b: (f32, f32), n: usize) -> Vec<(f32, f32)> {
    (1..=n)
        .map(|i| {
            let t = i as f32 / n as f32;
            let s = 1. - t;
            (s * s * a.0 + 2. * s * t * c.0 + t * t * b.0, s * s * a.1 + 2. * s * t * c.1 + t * t * b.1)
        })
        .collect()
}
fn rounded_rect(u0: f32, v0: f32, u1: f32, v1: f32, r: f32) -> Vec<(f32, f32)> {
    let mut out = vec![];
    let ru = r.min((u1 - u0) * 0.5);
    let rv = r.min((v1 - v0) * 0.5);
    for (cu, cv, a) in [(u1 - ru, v1 - rv, 0.), (u0 + ru, v1 - rv, 0.5 * PI), (u0 + ru, v0 + rv, PI), (u1 - ru, v0 + rv, 1.5 * PI)] {
        for i in 0..=8 {
            let t = a + 0.5 * PI * i as f32 / 8.;
            out.push((cu + ru * t.cos(), cv + rv * t.sin()))
        }
    }
    out
}

fn outlines(f: &Figure, s: &BioShape) -> Vec<Outline> {
    let fr = Frame::of(f);
    let ratio = |k: &str, d: f32| s.param(k).map_or(d, |v| (v / 100.).clamp(0.05, 0.95));
    match s.kind {
        Undefined => vec![closed(fr.map(&ellipse_uv(0., 0., 1., 1., 96)))],
        Enzyme1 => {
            let r = ratio("EnzymeReceptorSize", 0.25) * 1.6;
            vec![closed(fr.map(&notched(&[(0.5 * PI, r)])))]
        }
        Enzyme2 => {
            let r = ratio("EnzymeReceptorSize", 0.25) * 1.2;
            vec![closed(fr.map(&notched(&[(0.5 * PI - 0.55, r), (0.5 * PI + 0.55, r)])))]
        }
        Receptor => {
            let hw = ratio("NeckWidth", 0.25).max(0.12);
            let mut p = vec![(-hw, -1.), (hw, -1.), (hw, 0.)];
            p.extend(quad((hw, 0.), (1., 0.05), (1., 0.55), 10));
            p.extend([(1., 1.), (0.45, 1.)]);
            for i in 1..24 {
                let a = -PI * i as f32 / 24.;
                p.push((0.45 * a.cos(), 1. + 0.45 * a.sin()))
            }
            p.extend([(-0.45, 1.), (-1., 1.), (-1., 0.55)]);
            p.extend(quad((-1., 0.55), (-1., 0.05), (-hw, 0.), 10));
            vec![closed(fr.map(&p))]
        }
        GProteinAlpha => vec![closed(fr.map(&notched(&[(0., 0.42)])))],
        GProteinBeta => {
            // A rounded square body with seven blades around it.
            let p: Vec<(f32, f32)> = (0..140)
                .map(|i| {
                    let t = TAU * i as f32 / 140.;
                    let r = 0.9 + 0.1 * (7. * t).cos().abs().powf(0.5);
                    let (c, sn) = (t.cos(), t.sin());
                    let k = (c.abs().powi(4) + sn.abs().powi(4)).powf(-0.25);
                    (r * k.min(1.15) * c / 1.15, r * k.min(1.15) * sn / 1.15)
                })
                .collect();
            vec![closed(fr.map(&p))]
        }
        GProteinGamma => {
            let h = ratio("GproteinUpperHeight", 0.25);
            let mut p = vec![];
            // Lower body: half an ellipse below the waist.
            for i in 0..=32 {
                let t = PI + PI * i as f32 / 32.;
                p.push((t.cos(), (1. - 2. * h).max(0.2) * t.sin() - 0.1))
            }
            p.push((1., 0.2));
            // Upper dome over the left part.
            for i in 0..=24 {
                let t = PI * i as f32 / 24.;
                p.push((-0.1 + 0.55 * t.cos(), 0.2 + 0.8 * t.sin()))
            }
            p.push((-1., 0.2));
            vec![closed(fr.map(&p))]
        }
        Immunoglobin => {
            let p = [
                (-0.22, -1.),
                (0.22, -1.),
                (0.22, -0.05),
                (0.98, 0.72),
                (0.72, 0.98),
                (0., 0.28),
                (-0.72, 0.98),
                (-0.98, 0.72),
                (-0.22, -0.05),
            ];
            // Light chains along the outer edges of the arms.
            vec![
                closed(fr.map(&p)),
                open(fr.map(&[(0.38, 0.27), (0.95, 0.85)])),
                open(fr.map(&[(-0.38, 0.27), (-0.95, 0.85)])),
                thin(fr.map(&[(-0.22, -0.3), (0.22, -0.3)])),
            ]
        }
        IonChannel => vec![
            closed(fr.map(&rounded_rect(-1., -1., -0.15, 1., 0.3))),
            closed(fr.map(&rounded_rect(0.15, -1., 1., 1., 0.3))),
        ],
        EndoplasmicReticulum => (0..3)
            .map(|k| {
                let base = 0.62 - 0.62 * k as f32;
                let len = 1. - 0.08 * k as f32;
                let mut top = vec![];
                let mut bottom = vec![];
                for i in 0..=48 {
                    let u = -len + 2. * len * i as f32 / 48.;
                    let v = base + 0.16 * (2.5 * PI * u + k as f32).sin();
                    top.push((u, v + 0.11));
                    bottom.push((u, v - 0.11));
                }
                bottom.reverse();
                top.extend(bottom);
                closed(fr.map(&top))
            })
            .collect(),
        Golgi => (0..4)
            .map(|k| {
                let base = 0.62 - 0.45 * k as f32;
                let len = 1. - 0.12 * k as f32;
                let mut top = vec![];
                let mut bottom = vec![];
                for i in 0..=40 {
                    let u = -len + 2. * len * i as f32 / 40.;
                    let v = base - 0.35 * (u / len).powi(2);
                    let w = 0.1 * (1. - (u / len).powi(8)).max(0.).sqrt().max(0.25);
                    top.push((u, v + w));
                    bottom.push((u, v - w));
                }
                bottom.reverse();
                top.extend(bottom);
                closed(fr.map(&top))
            })
            .collect(),
        MembraneLine | MembraneArc | MembraneEllipse | MembraneMicelle => membrane(f, s),
        Dna => dna(f, s),
        HelixProtein => helix(f, s),
        Mitochondrion => {
            let inner: Vec<(f32, f32)> = (0..200)
                .map(|i| {
                    let t = TAU * i as f32 / 200.;
                    let k = 1. - 0.3 * (0.5 + 0.5 * (11. * t).cos()).powi(3);
                    (0.84 * k * t.cos(), 0.7 * k * t.sin())
                })
                .collect();
            vec![closed(fr.map(&ellipse_uv(0., 0., 1., 1., 96))), closed(fr.map(&inner))]
        }
        Cloud => {
            let p: Vec<(f32, f32)> = (0..180)
                .map(|i| {
                    let t = TAU * i as f32 / 180.;
                    let k = 0.84 + 0.16 * (5. * t).sin().abs().powf(0.6);
                    (k * t.cos(), k * t.sin())
                })
                .collect();
            vec![closed(fr.map(&p))]
        }
        TRna => {
            let mut v = vec![
                closed(fr.map(&rounded_rect(-0.16, -1., 0.16, -0.25, 0.08))),
                closed(fr.map(&ellipse_uv(-0.68, 0.12, 0.3, 0.24, 40))),
                closed(fr.map(&ellipse_uv(0., 0.72, 0.28, 0.27, 40))),
                closed(fr.map(&ellipse_uv(0.68, 0.12, 0.3, 0.24, 40))),
            ];
            for (a, b) in [((-0.08, -0.25), (-0.4, 0.06)), ((0., -0.25), (0., 0.45)), ((0.08, -0.25), (0.4, 0.06))] {
                v.push(open(fr.map(&[a, b])))
            }
            v
        }
        RibosomeA => vec![closed(fr.map(&notched(&[(-0.5 * PI, 0.45)])))],
        RibosomeB => vec![closed(fr.map(&notched(&[(0.5 * PI, 0.3)])))],
    }
}

/// Points along a membrane's centre line with outward normals.
fn membrane_line(f: &Figure, s: &BioShape) -> Vec<(V, V)> {
    let (c, x, y) = (f.center, f.x, f.y);
    let n = 600;
    let param = |a: f32, b: f32| -> Vec<(V, V)> {
        (0..=n)
            .map(|i| {
                let t = (a + (b - a) * i as f32 / n as f32).to_radians();
                let p = c + x * t.cos() + y * t.sin();
                let d = -x * t.sin() + y * t.cos();
                let mut nrm = vec2(-d.y, d.x).normalized();
                if nrm.dot(p - c) < 0. {
                    nrm = -nrm
                }
                (p, nrm)
            })
            .collect()
    };
    match s.kind {
        MembraneLine => {
            let nrm = y.normalized();
            (0..=n).map(|i| (c + x * (2. * i as f32 / n as f32 - 1.), nrm)).collect()
        }
        MembraneArc => {
            let (a, sw) = s.arc.unwrap_or((0., 180.));
            param(a, a + sw)
        }
        MembraneMicelle => {
            let r = x.length();
            let (ux, uy) = (x.normalized() * r, up(x.normalized()) * -r);
            (0..=n)
                .map(|i| {
                    let t = TAU * i as f32 / n as f32;
                    let p = c + ux * t.cos() + uy * t.sin();
                    (p, (p - c).normalized())
                })
                .collect()
        }
        _ => param(0., 360.),
    }
}
fn circle(c: V, r: f32) -> Vec<V> {
    let mut v: Vec<V> = (0..10).map(|i| c + V::angled(TAU * i as f32 / 10.) * r).collect();
    v.push(v[0]);
    v
}
/// Lipid bilayer (or a micelle's single layer) along the centre line.
fn membrane(f: &Figure, s: &BioShape) -> Vec<Outline> {
    let line = membrane_line(f, s);
    let micelle = s.kind == MembraneMicelle;
    let e = s
        .param("MembraneElementSize")
        .unwrap_or(if micelle { 3. * PT } else { 10. * PT })
        .max(0.2);
    let length: f32 = line.windows(2).map(|w| (w[1].0 - w[0].0).length()).sum();
    // A micelle's heads are as small and as close as a bilayer's: about
    // 125 heads round the HIV Sample's capsid membrane, as ChemDraw draws
    // it (R9-V, backlog9 V6), with the outer edge where its box ends.
    let step0 = 0.9 * e;
    let step = step0.max(length / 700.).max(0.3);
    let mut out = vec![];
    let mut next = 0.;
    let mut walked = 0.;
    for w in line.windows(2) {
        let seg = (w[1].0 - w[0].0).length();
        while next <= walked + seg && seg > 0. {
            let t = (next - walked) / seg;
            let p = w[0].0 + (w[1].0 - w[0].0) * t;
            let nrm = (w[0].1 + (w[1].1 - w[0].1) * t).normalized();
            let tan = vec2(-nrm.y, nrm.x);
            if micelle {
                let head = p + nrm * 4.8 * e;
                out.push(closed_pts(circle(head, 0.4 * e)));
                for side in [-0.12, 0.12] {
                    out.push(thin(vec![head - nrm * 0.4 * e + tan * side * e, p + nrm * 0.5 * e + tan * side * e * 1.5]));
                }
            } else {
                for sgn in [-1., 1.] {
                    let head = p + nrm * sgn * 1.1 * e;
                    out.push(closed_pts(circle(head, 0.4 * e)));
                    for side in [-0.12, 0.12] {
                        out.push(thin(vec![head - nrm * sgn * 0.4 * e + tan * side * e, p + nrm * sgn * 0.12 * e + tan * side * e * 1.5]));
                    }
                }
            }
            next += step;
        }
        walked += seg;
    }
    out
}
fn closed_pts(points: Vec<V>) -> Outline {
    Outline { points, closed: true, thin: false }
}
fn dna(f: &Figure, s: &BioShape) -> Vec<Outline> {
    let (c, x) = (f.center, f.x);
    let len = 2. * x.length();
    let ax = x.normalized();
    let nrm = if s.no_minor { up(ax) } else { f.y.normalized() };
    let lambda = s.param("DNAWaveLength").unwrap_or(len / 3.).max(len / 400.).max(0.5);
    let amp = s.param("DNAWaveHeight").map_or(if s.no_minor { len * 0.12 } else { f.y.length() }, |h| h * 0.5);
    let shift = PI - TAU * s.param("DNAWaveOffset").unwrap_or(lambda * 0.15) / lambda;
    let start = c - x;
    let n = ((len / lambda * 24.) as usize).clamp(24, 4000);
    let strand = |phase: f32| -> Vec<V> {
        (0..=n)
            .map(|i| {
                let d = len * i as f32 / n as f32;
                start + ax * d + nrm * amp * (TAU * d / lambda + phase).sin()
            })
            .collect()
    };
    let mut out = vec![open(strand(0.)), open(strand(shift))];
    let rungs = ((len / (lambda / 5.)) as usize).min(800);
    for i in 0..rungs {
        let d = (i as f32 + 0.5) * len / rungs as f32;
        let a = amp * (TAU * d / lambda).sin();
        let b = amp * (TAU * d / lambda + shift).sin();
        if (a - b).abs() > amp * 0.2 {
            out.push(thin(vec![start + ax * d + nrm * a, start + ax * d + nrm * b]))
        }
    }
    out
}
fn helix(f: &Figure, s: &BioShape) -> Vec<Outline> {
    let (c, x) = (f.center, f.x);
    let len = 2. * x.length();
    let ax = x.normalized();
    let nrm = if s.no_minor { up(ax) } else { f.y.normalized() };
    let width = s.param("CylinderWidth").unwrap_or(len / 9.4).max(0.5);
    let gap = s.param("CylinderDistance").unwrap_or(width * 0.4).max(0.);
    let height = s.param("CylinderHeight").unwrap_or(if s.no_minor { width * 6. } else { 2. * f.y.length() }).max(1.);
    let extra = s.param("HelixProteinExtra").unwrap_or(width * 0.8).max(0.);
    let count = (((len + gap) / (width + gap)).round() as usize).clamp(1, 24);
    let total = count as f32 * width + (count - 1) as f32 * gap;
    let first = c - ax * (total * 0.5) + ax * (width * 0.5);
    let cap = width * 0.22;
    let mut out = vec![];
    let at = |u: f32, v: f32, o: V| o + ax * u + nrm * v;
    for i in 0..count {
        let o = first + ax * (i as f32 * (width + gap));
        let (hw, hh) = (width * 0.5, height * 0.5);
        let mut p = vec![];
        for k in 0..=12 {
            let t = PI * k as f32 / 12.;
            p.push(at(hw * t.cos(), hh + cap * t.sin(), o));
        }
        for k in 0..=12 {
            let t = PI + PI * k as f32 / 12.;
            p.push(at(hw * t.cos(), -hh + cap * t.sin(), o));
        }
        out.push(closed(p));
        // The top rim, for a cylinder seen from the side.
        let rim: Vec<V> = (0..=24)
            .map(|k| {
                let t = PI + PI * k as f32 / 24.;
                at(hw * t.cos(), hh + cap * t.sin(), o)
            })
            .collect();
        out.push(open(rim));
        if i + 1 < count {
            let top = i % 2 == 0;
            let sgn = if top { 1. } else { -1. };
            let loop_pts: Vec<V> = (0..=16)
                .map(|k| {
                    let t = PI * k as f32 / 16.;
                    let u = -((width + gap) * 0.5) * t.cos() + (width + gap) * 0.5;
                    at(u, sgn * (height * 0.5 + cap + extra * t.sin()), o)
                })
                .collect();
            out.push(open(loop_pts));
        }
    }
    out
}

/// Outline paths of a bio figure (hit testing, bounds).
pub fn paths(f: &Figure, bio: &Bio) -> Vec<Vec<V>> {
    match bio {
        Bio::Shape(s) => outlines(f, s).into_iter().map(|o| o.points).collect(),
        Bio::Plasmid(p) => crate::plasmid::paths(f, p),
    }
}
/// Drawing marks of a bio figure.
pub fn marks(f: &Figure, bio: &Bio) -> Vec<Mark> {
    match bio {
        Bio::Shape(s) => shape_marks(f, s),
        Bio::Plasmid(p) => crate::plasmid::marks(f, p),
    }
}
fn shape_marks(f: &Figure, s: &BioShape) -> Vec<Mark> {
    let pen = f.pen;
    let fill_pen = Pen {
        filled: true,
        fill: if pen.shade == Shade::Flat { blend(pen.rgb, [255, 255, 255], 0.3) } else { pen.rgb },
        opacity: pen.opacity.max(1),
        outline: true,
        closed: false,
        start: crate::figures::Tip::None,
        end: crate::figures::Tip::None,
        doubled: false,
        ..pen
    };
    let line_pen = Pen { filled: false, ..fill_pen };
    let thin_pen = Pen {
        width: (pen.width * 0.6).max(0.25),
        dashed: false,
        ..line_pen
    };
    outlines(f, s)
        .into_iter()
        .filter(|o| o.points.len() >= 2)
        .map(|o| {
            let style = if o.thin {
                thin_pen
            } else if o.closed && pen.filled {
                fill_pen
            } else {
                line_pen
            };
            Mark::Path(o.points, style)
        })
        .collect()
}
/// Points that bound a figure's drawing: its corners, plus for a bio
/// figure everything it draws.
pub fn extent(f: &Figure) -> Vec<V> {
    let Some(b) = &f.bio else { return f.corners().to_vec() };
    let mut v = vec![];
    {
        let pad = f.pen.width * 0.5;
        for p in paths(f, b).into_iter().flatten() {
            v.push(p - V::splat(pad));
            v.push(p + V::splat(pad));
        }
        if let Bio::Plasmid(p) = &**b {
            v.extend(crate::plasmid::label_corners(f, p));
        }
    }
    v
}

// ------------------------------------------------------------ authoring

/// A new bio shape of `kind`: a click places the default size with its top
/// up; a drag from `p` to `q` sets the major axis (and turns the shape).
pub fn new_shape(kind: BioKind, p: V, q: V, pen: Pen) -> Option<Figure> {
    let (hw, hh) = kind.default_size();
    let (hw, hh) = (hw * PT, hh * PT);
    let click = (q - p).length() < 5.;
    let (center, x) = if click { (p, vec2(hw, 0.)) } else { ((p + q) * 0.5, (q - p) * 0.5) };
    let ax = x.normalized();
    let height = if click || kind.fixed_height() { hh } else { x.length() * hh / hw };
    let mut s = BioShape { kind, ..Default::default() };
    match kind {
        Enzyme1 | Enzyme2 => s.set("EnzymeReceptorSize", 25.),
        Receptor => s.set("NeckWidth", 25.),
        GProteinGamma => s.set("GproteinUpperHeight", 25.),
        MembraneLine | MembraneArc | MembraneEllipse => s.set("MembraneElementSize", 10. * PT),
        MembraneMicelle => s.set("MembraneElementSize", 3. * PT),
        Dna => {
            s.no_minor = true;
            for (k, v) in [("DNAWaveLength", 24.), ("DNAWaveWidth", 3.), ("DNAWaveOffset", 4.), ("DNAWaveHeight", 20.)] {
                s.set(k, v * PT)
            }
        }
        HelixProtein => {
            s.no_minor = true;
            for (k, v) in [("CylinderWidth", 9.), ("CylinderHeight", 72.), ("CylinderDistance", 5.), ("PipeWidth", 1.8), ("HelixProteinExtra", 7.5)] {
                s.set(k, v * PT)
            }
        }
        _ => {}
    }
    if kind == MembraneLine || kind == MembraneMicelle {
        s.no_minor = true
    }
    if kind == MembraneArc {
        s.arc = Some((0., 180.))
    }
    s.extra.push(("FadePercent".into(), "300".into()));
    let mut pen = pen;
    pen.closed = false;
    pen.start = crate::figures::Tip::None;
    pen.end = crate::figures::Tip::None;
    let mut f = Figure::new(FigureKind::Ellipse, center - V::splat(4.), center + V::splat(4.), pen);
    f.center = center;
    f.x = x;
    f.y = up(ax) * height;
    f.bio = Some(Box::new(Bio::Shape(s)));
    f.valid().then_some(f)
}
/// The bio shape tool's gesture.
pub fn place(d: &mut crate::model::Doc, kind: BioKind, p: V, q: V, pen: Pen, ids: &mut crate::selection::Selection) {
    if let Some(f) = new_shape(kind, p, q, pen) {
        d.figures.push(f);
        ids.figures = vec![d.figures.len() - 1];
    }
}
/// A small figure of `kind` for its palette button, centred on the origin.
pub fn icon(kind: BioKind, active: bool) -> Option<Figure> {
    let mut pen = Pen::default();
    if active {
        pen.rgb = [26, 95, 205]
    }
    let (hw, hh) = kind.default_size();
    let k = 15. / hw.max(hh * 1.3);
    let mut f = new_shape(kind, V::ZERO, V::ZERO, pen)?;
    f.x = vec2(hw * k, 0.);
    f.y = vec2(0., -hh * k);
    if let Some(Bio::Shape(s)) = f.bio.as_deref_mut() {
        for (name, v) in &mut s.params {
            if LENGTHS.contains(&name.as_str()) {
                *v *= k / PT
            }
        }
    }
    Some(f)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::model::Doc;

    fn doc(xml: &str) -> Doc {
        Doc::parse(xml, "cdxml").unwrap()
    }
    const SHAPES: &str = r#"<?xml version="1.0"?><CDXML BondLength="30"><colortable><color r="1" g="1" b="1"/><color r="0" g="0" b="0"/><color r="0" g="0.5" b="0"/></colortable><page id="1">
<group id="10"><bioshape id="2" xyz="100 100 0" BioShapeType="MembraneArc" MajorAxisEnd3D="200 100 0" MinorAxisEnd3D="100 40 0" MembraneElementSize="8" MembraneStartAngle="-90" MembraneEndAngle="0" FillType="None" color="4" FadePercent="300"/>
<bioshape id="3" xyz="300 100 0" BioShapeType="DNA" MajorAxisEnd3D="340 100 0" MinorAxisEnd3D="300 100 0" DNAWaveHeight="8" DNAWaveLength="10" DNAWaveWidth="3" DNAWaveOffset="2" FillType="None"/></group>
<bioshape id="4" xyz="100 300 0" BioShapeType="Receptor" MajorAxisEnd3D="115 300 0" MinorAxisEnd3D="100 240 0" NeckWidth="25" FillType="Solid" LineType="Bold" color="4"/>
</page></CDXML>"#;

    #[test]
    fn bio_shapes_read_draw_and_write_back() {
        let d = doc(SHAPES);
        assert_eq!(d.figures.len(), 3);
        assert_eq!(d.groups.len(), 1);
        assert_eq!(d.groups[0].figures.len(), 2);
        let kinds: Vec<BioKind> = d
            .figures
            .iter()
            .filter_map(|f| match f.bio.as_deref() {
                Some(Bio::Shape(s)) => Some(s.kind),
                _ => None,
            })
            .collect();
        assert_eq!(kinds, vec![MembraneArc, Dna, Receptor]);
        // Colour from the colour table, fill and bold line.
        assert_eq!(d.figures[0].pen.rgb, [0, 128, 0]);
        assert!(d.figures[2].pen.filled && !d.figures[0].pen.filled);
        // The arc covers the upper right quarter only (screen y down).
        let (lo, hi) = {
            let e = extent(&d.figures[0]);
            let lo = e.iter().fold(V::splat(f32::INFINITY), |a, &b| a.min(b));
            let hi = e.iter().fold(V::splat(f32::NEG_INFINITY), |a, &b| a.max(b));
            (lo, hi)
        };
        let s = crate::model::L / 30.;
        assert!(lo.x > 90. * s && hi.y < 115. * s && lo.y < 45. * s && hi.x > 200. * s, "{lo:?} {hi:?}");
        // Drawn as outlines, not as a plain ellipse.
        for f in &d.figures {
            assert!(f.marks().count() >= 1 && f.paths() != crate::figures::Figure { bio: None, ..f.clone() }.paths());
        }
        let xml = d.cdxml();
        assert_eq!(xml.matches("<bioshape ").count(), 3);
        assert!(xml.contains(r#"BioShapeType="MembraneArc""#) && xml.contains(r#"FadePercent="300""#));
        assert!(xml.contains(r#"MembraneStartAngle="-90" MembraneEndAngle="0""#), "{xml}");
        let back = doc(&xml);
        assert_eq!(back.figures.len(), 3);
        assert_eq!(back.groups.len(), 1);
        // Positions are written from the drawing's corner: compare offsets.
        let (o, p) = (d.figures[0].center, back.figures[0].center);
        for (a, b) in d.figures.iter().zip(&back.figures) {
            assert!((a.center - o - (b.center - p)).length() < 0.05 && (a.x - b.x).length() < 0.05 && (a.y - b.y).length() < 0.05);
            assert_eq!(a.bio, b.bio);
            assert_eq!(a.pen.rgb, b.pen.rgb);
            assert_eq!(a.pen.filled, b.pen.filled);
        }
        // Also through CDX.
        let cdx = d.to_cdx().unwrap();
        let back = Doc::from_cdx(&cdx).unwrap();
        assert_eq!(back.figures.len(), 3);
        for (a, b) in d.figures.iter().zip(&back.figures) {
            assert_eq!(a.bio, b.bio);
        }
    }

    #[test]
    fn moving_and_recolouring_keep_the_shape() {
        let mut d = doc(SHAPES);
        let before = d.figures[0].clone();
        d.figures[0].map(&|p| p + vec2(50., -20.));
        d.figures[0].pen.rgb = [200, 0, 0];
        let xml = d.cdxml();
        let back = doc(&xml);
        let f = &back.figures[0];
        // Written relative to the drawing's corner: compare with an
        // unmoved shape.
        let rel = |d: &Doc| d.figures[0].center - d.figures[2].center;
        assert!((rel(&back) - rel(&doc(SHAPES)) - vec2(50., -20.)).length() < 0.05);
        assert_eq!(f.pen.rgb, [200, 0, 0]);
        assert_eq!(f.bio, before.bio);
        // A mirrored arc stays the same arc, mirrored.
        let mut m = before.clone();
        m.map(&|p| vec2(-p.x, p.y));
        let xml = {
            let mut d2 = Doc::default();
            d2.figures.push(m.clone());
            d2.cdxml()
        };
        let back = doc(&xml);
        let a: Vec<V> = paths(&m, m.bio.as_deref().unwrap()).concat();
        let b: Vec<V> = paths(&back.figures[0], back.figures[0].bio.as_deref().unwrap()).concat();
        let centre = |v: &[V]| v.iter().fold(V::ZERO, |s, &p| s + p) / v.len() as f32;
        let shift = back.figures[0].center - m.center;
        assert!((centre(&a) + shift - centre(&b)).length() < 1.0, "{:?} {:?}", centre(&a), centre(&b));
    }

    #[test]
    fn every_kind_draws_and_round_trips() {
        let mut d = Doc::default();
        for (i, &k) in BioKind::ALL.iter().enumerate() {
            let p = vec2((i % 6) as f32 * 300., (i / 6) as f32 * 300.);
            let f = new_shape(k, p, p, Pen::default()).unwrap();
            assert!(f.valid(), "{k:?}");
            assert!(f.marks().count() >= 1, "{k:?}");
            assert!(f.touches(f.paths()[0][0]), "{k:?}");
            d.figures.push(f);
        }
        let back = doc(&d.cdxml());
        assert_eq!(back.figures.len(), BioKind::ALL.len());
        for (a, b) in d.figures.iter().zip(&back.figures) {
            let (Some(Bio::Shape(x)), Some(Bio::Shape(y))) = (a.bio.as_deref(), b.bio.as_deref()) else { panic!() };
            assert_eq!(x.kind, y.kind);
            assert_eq!(x.arc.is_some(), y.arc.is_some());
        }
        // Each CDXML type name is distinct and maps back.
        for k in BioKind::ALL {
            assert_eq!(BioKind::from_cdxml(k.cdxml()), Some(k));
        }
    }

    #[test]
    fn shapes_without_a_frame_are_skipped_and_cdx_fill_is_understood() {
        let d = doc(r#"<CDXML><page id="1"><bioshape id="2" BioShapeType="Cloud"/></page></CDXML>"#);
        assert!(d.figures.is_empty());
        // CDX stores the fill under the arrowhead property's number.
        let d = doc(r#"<CDXML><page id="1"><bioshape id="2" xyz="0 0 0" MajorAxisEnd3D="20 0 0" MinorAxisEnd3D="0 -10 0" BioShapeType="Cloud" ArrowheadType="Hollow"/></page></CDXML>"#);
        assert!(d.figures[0].pen.filled);
        assert!(!d.cdxml().contains("ArrowheadType"));
    }

    #[test]
    fn bio_tool_places_shapes() {
        let mut d = Doc::default();
        let mut ids = crate::selection::Selection::default();
        place(&mut d, MembraneLine, vec2(0., 0.), vec2(200., 0.), Pen::default(), &mut ids);
        place(&mut d, Enzyme1, vec2(0., 100.), vec2(0., 100.), Pen::default(), &mut ids);
        assert_eq!(d.figures.len(), 2);
        assert_eq!(ids.figures, vec![1]);
        assert!((d.figures[0].x.length() - 100.).abs() < 1e-3);
        for k in BioKind::PALETTE {
            assert!(icon(k, false).is_some_and(|f| f.valid()), "{k:?}");
        }
    }
}
