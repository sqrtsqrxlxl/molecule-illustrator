//! ChemDraw orbitals (R8-O): every `OrbitalType` read and written as its
//! own kind, with its fill, and drawn the way ChemDraw draws them.
//!
//! ChemDraw stores an orbital by two points: the centre (the nucleus end of
//! a lobe, the middle of an s or oval orbital) and the end of the major
//! axis (the far tip of a lobe). Its `BoundingBox` holds the same two
//! points, major end first; s and oval orbitals add `Center3D`,
//! `MajorAxisEnd3D` and `MinorAxisEnd3D`. A lobe has no minor axis: its
//! width is a fixed share of its length.
//!
//! The type name is the shape (`s`, `oval`, `lobe`, `p`, `hybridPlus`,
//! `hybridMinus`, `dz2Plus`, `dz2Minus`, `dxy`) followed by nothing (open),
//! `Shaded` or `Filled`. ChemDraw fills one phase of a two-phase orbital
//! and leaves the other open: the first lobe of p, the large lobe of
//! hybridPlus, the small lobe of hybridMinus, the lobes of dz2Plus, the
//! collar of dz2Minus and two opposite lobes of dxy. An open orbital or
//! phase is opaque: white inside, or the `FadePercent` tint of its colour.
use crate::{
    figures::{Figure, FigureKind, Pen, Shade},
    render::Mark,
};
use emath::{vec2, Vec2 as V};
use FigureKind::*;

/// How a ChemDraw orbital type fills its first phase.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Fill {
    Open,
    Shaded,
    Filled,
}

/// ChemDraw orbital shapes, the Bondpaper kind of each and whether it is
/// the minus phase.
const TYPES: [(&str, FigureKind, bool); 9] = [
    ("s", SOrbital, false),
    ("oval", Sigma, false),
    ("lobe", SpLobe, false),
    ("p", POrbital, false),
    ("hybridPlus", Hybrid, false),
    ("hybridMinus", Hybrid, true),
    ("dz2Plus", Dz2, false),
    ("dz2Minus", Dz2, true),
    ("dxy", DOrbital, false),
];

/// Every ChemDraw orbital type name.
pub const TYPE_NAMES: [&str; 27] = [
    "s", "sShaded", "sFilled", "oval", "ovalShaded", "ovalFilled", "lobe", "lobeShaded", "lobeFilled",
    "p", "pShaded", "pFilled", "hybridPlus", "hybridPlusShaded", "hybridPlusFilled", "hybridMinus",
    "hybridMinusShaded", "hybridMinusFilled", "dz2Plus", "dz2PlusShaded", "dz2PlusFilled", "dz2Minus",
    "dz2MinusShaded", "dz2MinusFilled", "dxy", "dxyShaded", "dxyFilled",
];

/// Kind, minus phase and fill of a ChemDraw `OrbitalType`.
pub fn parse(s: &str) -> Option<(FigureKind, bool, Fill)> {
    let s = s.trim();
    let (base, fill) = if let Some(b) = s.strip_suffix("Shaded") {
        (b, Fill::Shaded)
    } else if let Some(b) = s.strip_suffix("Filled") {
        (b, Fill::Filled)
    } else {
        (s, Fill::Open)
    };
    TYPES.iter().find(|t| t.0 == base).map(|t| (t.1, t.2, fill))
}

/// The ChemDraw shape a Bondpaper orbital kind is written as. Kinds
/// ChemDraw has no shape for (single slim sp3 lobe, dxy between the axes,
/// dz² with a ring collar) use the nearest one and keep their kind in
/// `BondpaperKind`.
fn base(kind: FigureKind, minus: bool) -> Option<&'static str> {
    Some(match kind {
        SOrbital => "s",
        Sigma => "oval",
        SpLobe | Hybrid2 => "lobe",
        POrbital => "p",
        Hybrid if minus => "hybridMinus",
        Hybrid => "hybridPlus",
        Dz2 | Dz2Ring if minus => "dz2Minus",
        Dz2 | Dz2Ring => "dz2Plus",
        DOrbital | Dxy => "dxy",
        _ => return None,
    })
}
/// True for orbital kinds that are exactly one ChemDraw shape.
pub fn native(kind: FigureKind) -> bool {
    matches!(kind, SOrbital | Sigma | SpLobe | POrbital | Hybrid | Dz2 | DOrbital)
}

fn fill_of(pen: &Pen) -> Fill {
    match (pen.filled, pen.shade) {
        (false, _) => Fill::Open,
        (true, Shade::Shaded | Shade::Linear) => Fill::Shaded,
        (true, _) => Fill::Filled,
    }
}

/// The `OrbitalType` of an orbital figure.
pub fn type_name(f: &Figure) -> Option<String> {
    let b = base(f.kind, f.minus)?;
    Some(match fill_of(&f.pen) {
        Fill::Open => b.to_string(),
        Fill::Shaded => format!("{b}Shaded"),
        Fill::Filled => format!("{b}Filled"),
    })
}

/// Half width of a lobe (or the minor semi-axis) as a share of the major
/// axis when the file gives no minor axis, as ChemDraw draws them.
pub fn default_minor(kind: FigureKind) -> f32 {
    match kind {
        SOrbital => 1.,
        Sigma => 0.6,
        DOrbital | Dxy => 1.,
        _ => 0.33,
    }
}

fn point(n: roxmltree::Node, k: &str, scale: f32) -> Option<V> {
    let v: Vec<f32> = n.attribute(k)?.split_whitespace().filter_map(|v| v.parse().ok()).collect();
    (v.len() >= 2 && v[0].is_finite() && v[1].is_finite()).then(|| vec2(v[0], v[1]) * scale)
}
fn color(n: roxmltree::Node, k: &str, palette: &[[u8; 3]]) -> Option<[u8; 3]> {
    n.attribute(k)?.trim().parse::<usize>().ok().and_then(|i| match i {
        0 => Some([0, 0, 0]),
        1 => Some([255, 255, 255]),
        i => palette.get(i - 2).copied(),
    })
}
fn rot45(v: V, sign: f32) -> V {
    emath::Rot2::from_angle(sign * std::f32::consts::FRAC_PI_4) * v
}

/// An orbital from a CDXML `<graphic GraphicType="Orbital">`. `pen` is the
/// pen read from the common attributes; the type decides the fill.
pub fn from_xml(n: roxmltree::Node, scale: f32, palette: &[[u8; 3]], mut pen: Pen) -> Option<Figure> {
    let (cd_kind, minus, fill) = parse(n.attribute("OrbitalType").unwrap_or("")).unwrap_or((Hybrid, false, Fill::Open));
    let own = n
        .attribute("BondpaperKind")
        .and_then(|k| FigureKind::ALL.into_iter().find(|f| f.orbital() && format!("{f:?}") == k));
    let kind = own.unwrap_or(cd_kind);
    let bb: Vec<f32> = n.attribute("BoundingBox").unwrap_or("").split_whitespace().filter_map(|v| v.parse().ok()).collect();
    let (c, major) = match (point(n, "Center3D", scale), point(n, "MajorAxisEnd3D", scale)) {
        (Some(c), Some(m)) => (c, m),
        _ if bb.len() == 4 && bb.iter().all(|v| v.is_finite()) => (vec2(bb[2], bb[3]) * scale, vec2(bb[0], bb[1]) * scale),
        _ => return None,
    };
    let mut x = major - c;
    if x.length() < 1e-6 {
        x = vec2(1e-3, 0.)
    }
    let side = vec2(-x.y, x.x).normalized();
    let mut y = match point(n, "MinorAxisEnd3D", scale) {
        Some(m) => m - c,
        None => side * x.length() * default_minor(kind),
    };
    if !matches!(kind, SOrbital | Sigma) {
        // A lobe's width is across its axis.
        let w = y.dot(side);
        y = side * if w.abs() > 1e-6 { w } else { x.length() * default_minor(kind) };
    }
    if own == Some(Dxy) {
        // Written turned by 45° so that ChemDraw shows the lobes between
        // the axes (`to_xml`).
        x = rot45(x, -1.);
        y = rot45(y, -1.);
    }
    pen.closed = false;
    pen.start = Default::default();
    pen.end = Default::default();
    match fill {
        Fill::Open => pen.filled = false,
        Fill::Shaded | Fill::Filled => {
            pen.filled = true;
            pen.fill = color(n, "bgcolor", palette).unwrap_or(pen.rgb);
            pen.opacity = 100;
            pen.shade = if fill == Fill::Shaded { Shade::Shaded } else { Shade::Flat };
            pen.outline = true;
        }
    }
    // ChemDraw leaves the other phase open; Bondpaper's two-colour phases
    // keep their second colour in a private attribute.
    match color(n, "BondpaperAlternate", palette) {
        Some(c) if pen.filled => {
            pen.phases = true;
            pen.alternate = c
        }
        _ if pen.filled => pen.phases = false,
        _ => {}
    }
    let mut f = Figure::new(kind, c - vec2(1., 1.), c + vec2(1., 1.), pen);
    f.center = c;
    f.x = x;
    f.y = y;
    f.minus = minus;
    Some(f)
}

/// The CDXML element of an orbital figure. `style` holds the common
/// attributes (colour, line width, line type, private extras).
pub fn to_xml(f: &Figure, id: usize, pos: &dyn Fn(V) -> V, style: &str, index: &mut dyn FnMut([u8; 3]) -> usize) -> Option<String> {
    let ty = type_name(f)?;
    let (mut x, mut y) = (f.x, f.y);
    if f.kind == Dxy {
        x = rot45(x, 1.);
        y = rot45(y, 1.);
    }
    let (c, m, n) = (pos(f.center), pos(f.center + x), pos(f.center + y));
    let mut extra = String::new();
    // ChemDraw writes the oval flags on s and oval orbitals as well.
    let fill = fill_of(&f.pen);
    let flag = match fill {
        Fill::Open => "",
        Fill::Shaded => "Shaded",
        Fill::Filled => "Filled",
    };
    match f.kind {
        SOrbital => extra += &format!(r#" OvalType="{}""#, if flag.is_empty() { "Circle".to_string() } else { format!("Circle {flag}") }),
        Sigma if !flag.is_empty() => extra += &format!(r#" OvalType="{flag}""#),
        _ => {}
    }
    if !native(f.kind) {
        extra += &format!(r#" BondpaperKind="{:?}""#, f.kind)
    }
    if fill != Fill::Open {
        if f.pen.fill != f.pen.rgb {
            extra += &format!(r#" bgcolor="{}""#, index(f.pen.fill))
        }
        if f.pen.phases {
            extra += &format!(r#" BondpaperAlternate="{}""#, index(f.pen.alternate))
        }
    }
    Some(format!(
        r#"<graphic id="{id}" GraphicType="Orbital" OrbitalType="{ty}"{extra} BoundingBox="{:.4} {:.4} {:.4} {:.4}" Center3D="{:.4} {:.4} 0" MajorAxisEnd3D="{:.4} {:.4} 0" MinorAxisEnd3D="{:.4} {:.4} 0"{style}/>"#,
        m.x, m.y, c.x, c.y, c.x, c.y, m.x, m.y, n.x, n.y
    ))
}

/// Open, Shaded and Solid in the shape bar: ChemDraw's fills, in the
/// object colour, with the other phase open.
pub fn set_fill(f: &mut Figure, fill: Fill) {
    if !f.kind.orbital() {
        return;
    }
    let pen = &mut f.pen;
    match fill {
        Fill::Open => pen.filled = false,
        Fill::Shaded | Fill::Filled => {
            pen.filled = true;
            pen.fill = pen.rgb;
            pen.opacity = 100;
            pen.outline = true;
            pen.phases = false;
            pen.shade = if fill == Fill::Shaded { Shade::Shaded } else { Shade::Flat };
        }
    }
}

/// Fills the other phase: the minus type of a hybrid or dz² orbital, the
/// other lobe of a p orbital and the other lobe pair of a d orbital.
pub fn swap_phases(f: &mut Figure) {
    match f.kind {
        Hybrid | Dz2 | Dz2Ring => f.minus = !f.minus,
        POrbital => {
            f.x = -f.x;
            f.y = -f.y
        }
        DOrbital | Dxy => {
            let (x, y) = (f.x, f.y);
            // A quarter turn keeps the frame's handedness.
            f.x = y.normalized() * x.length();
            f.y = -x.normalized() * y.length();
        }
        _ => {}
    }
}

/// Which paths of an orbital (in `Figure::paths` order) are its first
/// phase, the one ChemDraw fills.
pub fn first_phase(kind: FigureKind, count: usize, minus: bool) -> Vec<bool> {
    let base: Vec<bool> = match kind {
        POrbital | Hybrid => vec![true, false],
        DOrbital | Dxy => vec![true, false, true, false],
        Dz2 => vec![true, true, false],
        Dz2Ring => vec![true, true, false, false],
        _ => vec![true; count],
    };
    (0..count).map(|i| base.get(i).copied().unwrap_or(true) != (minus && matches!(kind, Hybrid | Dz2 | Dz2Ring))).collect()
}

/// The marks of an orbital: the filled phase with the pen's fill (shading
/// is banded by `fills::expand`), the other phase open (opaque, white or
/// the fade of the colour) or in the alternate colour of Bondpaper's
/// two-colour phases. `None` for other figures.
pub fn marks(f: &Figure) -> Option<Vec<Mark>> {
    if !f.kind.orbital() || f.bio.is_some() || f.spectrum.is_some() || f.embedded.is_some() {
        return None;
    }
    let pen = f.pen;
    let paths = f.paths();
    let phase = first_phase(f.kind, paths.len(), f.minus);
    let open = Pen {
        filled: true,
        fill: crate::fills::faded(pen.rgb, f.look.fade.unwrap_or(0)),
        opacity: 100,
        shade: Shade::Flat,
        outline: true,
        doubled: false,
        ..pen
    };
    let mut out = Vec::with_capacity(paths.len());
    for (i, path) in paths.into_iter().enumerate() {
        let style = if !pen.filled {
            open
        } else if phase[i] {
            Pen { doubled: false, ..pen }
        } else if pen.phases {
            Pen { fill: pen.alternate, doubled: false, ..pen }
        } else {
            open
        };
        out.push(Mark::Path(path, style))
    }
    Some(out)
}

/// Orbitals by ChemDraw type, arcs, single brackets and daggers, for
/// `savefmt::losses`: a save that changes a kind or a type prompts.
pub fn counts(d: &crate::model::Doc) -> Vec<(usize, &'static str)> {
    let mut out = vec![];
    for t in TYPE_NAMES {
        let n = d.figures.iter().filter(|f| f.kind.orbital() && type_name(f).as_deref() == Some(t)).count();
        out.push((n, t));
    }
    for k in [Arc90, Arc120, Arc180, Arc270, Bracket, Paren, Brace, Dagger, DoubleDagger] {
        out.push((d.figures.iter().filter(|f| f.kind == k).count(), k.name()));
    }
    out
}

/// Orbital type counts for the corpus test (`type name → count`).
#[cfg(test)]
pub fn corpus_counts(d: &crate::model::Doc) -> std::collections::BTreeMap<String, usize> {
    let mut m = std::collections::BTreeMap::new();
    for f in d.figures.iter().filter(|f| f.kind.orbital()) {
        if let Some(t) = type_name(f) {
            *m.entry(t).or_insert(0) += 1
        }
    }
    m
}
