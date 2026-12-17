//! Filled, shaded and shadowed shapes, block arrows and the page
//! background colour, drawn and stored the way ChemDraw does (R8-F).
//!
//! ChemDraw keeps the fill of a rectangle or oval in its type flags
//! (`RectangleType="RoundEdge Shaded Shadow"`, `OvalType="Circle Filled"`),
//! fills with the object colour, shades as a light spot towards the upper
//! left that deepens to the full colour at the far rim, draws a shadow as
//! the shape moved down and right by `ShadowSize` in a light tint of its
//! colour, fills a shadowed shape that has a `FadePercent` with that tint
//! of its colour, and draws hollow arrows with `ArrowShaftSpacing` as block
//! arrows. Shading and shadows are turned into plain filled paths here
//! (`expand`, `shadow_marks`), so the canvas and every exporter draw the
//! same bands without gradient support.
use crate::{
    arrows::{Kind, Shaft},
    figures::{blend, Figure, FigureKind, Pen, Shade},
    model::Doc,
    render::Mark,
};
use emath::{vec2, Vec2 as V};
use serde::{Deserialize, Serialize};

const WHITE: [u8; 3] = [255, 255, 255];
/// Shadow offset in drawing units when a figure does not give one.
pub const SHADOW: f32 = 4.;
/// ChemDraw's fade: 30 % of the object colour (tenths of a percent).
pub const FADE: u16 = 300;
/// Opacity of a shadow (ChemDraw's shadows are a light tint of the colour).
const SHADOW_OPACITY: u8 = 30;

/// Shadow size and fade of a figure (ChemDraw `ShadowSize`, `FadePercent`).
#[derive(Clone, Copy, Debug, Default, PartialEq, Serialize, Deserialize)]
#[serde(default)]
pub struct Look {
    /// Shadow offset in drawing units; `None` is `SHADOW`.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub shadow: Option<f32>,
    /// Fade in tenths of a percent of the object colour: a shadowed shape
    /// without a fill flag is filled with this tint.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub fade: Option<u16>,
    /// ChemDraw drawing order (`Z`) as read, which places arrows and
    /// symbols among the shapes (R8-V, `crate::visual_fix`).
    #[serde(skip_serializing_if = "Option::is_none")]
    pub z: Option<i64>,
    /// Attributes kept from the ChemDraw file (R9-R, `crate::resave`).
    #[serde(skip_serializing_if = "crate::resave::no_keep")]
    pub keep: u64,
    /// Individual Definition (R9-5, `crate::pagedef_user`).
    #[serde(skip_serializing_if = "Option::is_none")]
    pub page_def: Option<crate::pagedef::PageDef>,
}
impl Look {
    pub fn is_default(&self) -> bool {
        *self == Self::default()
    }
    pub fn valid(&self) -> bool {
        self.shadow.is_none_or(|s| s.is_finite() && (0.0..=200.).contains(&s)) && self.fade.is_none_or(|f| f <= 1000)
    }
    pub fn offset(&self) -> f32 {
        self.shadow.unwrap_or(SHADOW)
    }
}

/// A block (hollow) arrow's shaft and fill (ChemDraw `ArrowShaftSpacing`
/// and `FadePercent` on a `Hollow` arrow).
#[derive(Clone, Copy, Debug, PartialEq, Serialize, Deserialize)]
pub struct Block {
    /// Shaft width in hundredths of `lw`.
    pub spacing: u16,
    /// Line width the spacing and head sizes are measured in (drawing units).
    pub lw: f32,
    /// Interior tint in tenths of a percent of the arrow colour; `None` is
    /// an open (unfilled) block arrow.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub fade: Option<u16>,
}
impl Block {
    pub fn shaft(&self) -> f32 {
        f32::from(self.spacing) / 100. * self.lw
    }
    pub fn valid(&self) -> bool {
        (1..=20000).contains(&self.spacing)
            && self.lw.is_finite()
            && (0.01..=40.).contains(&self.lw)
            && self.fade.is_none_or(|f| f <= 1000)
    }
}

/// `rgb` faded to `fade` tenths of a percent over white.
pub fn faded(rgb: [u8; 3], fade: u16) -> [u8; 3] {
    blend(WHITE, rgb, f32::from(fade.min(1000)) / 1000.)
}

// ---------------------------------------------------------------- geometry

/// The outline as a polygon: consecutive repeats and the closing point
/// dropped.
fn polygon(path: &[V]) -> Vec<V> {
    let mut out: Vec<V> = Vec::with_capacity(path.len());
    for &p in path {
        if p.is_finite() && out.last().is_none_or(|q| (*q - p).length() > 1e-4) {
            out.push(p)
        }
    }
    while out.len() > 1 && (out[0] - out[out.len() - 1]).length() <= 1e-4 {
        out.pop();
    }
    out
}
fn closed(mut poly: Vec<V>) -> Vec<V> {
    if let Some(&p) = poly.first() {
        poly.push(p)
    }
    poly
}
fn bounds(poly: &[V]) -> (V, V) {
    poly.iter()
        .fold((V::splat(f32::INFINITY), V::splat(f32::NEG_INFINITY)), |(lo, hi), &p| (lo.min(p), hi.max(p)))
}
fn inside(poly: &[V], p: V) -> bool {
    let n = poly.len();
    (0..n)
        .filter(|&i| {
            let (a, b) = (poly[i], poly[(i + 1) % n]);
            (a.y > p.y) != (b.y > p.y) && p.x < a.x + (b.x - a.x) * (p.y - a.y) / (b.y - a.y)
        })
        .count()
        % 2
        == 1
}
fn area(poly: &[V]) -> f32 {
    let n = poly.len();
    (0..n).map(|i| poly[i].x * poly[(i + 1) % n].y - poly[(i + 1) % n].x * poly[i].y).sum::<f32>() * 0.5
}
/// Sutherland–Hodgman: the part of `poly` where `f(p) <= c`.
fn clip(poly: &[V], f: &dyn Fn(V) -> f32, c: f32) -> Vec<V> {
    let n = poly.len();
    let mut out = vec![];
    for i in 0..n {
        let (a, b) = (poly[i], poly[(i + 1) % n]);
        let (fa, fb) = (f(a) - c, f(b) - c);
        if fa <= 0. {
            out.push(a)
        }
        if (fa < 0. && fb > 0.) || (fa > 0. && fb < 0.) {
            out.push(a + (b - a) * (fa / (fa - fb)))
        }
    }
    out
}
fn flat(pts: Vec<V>, rgb: [u8; 3], opacity: u8) -> Mark {
    Mark::Path(
        pts,
        Pen {
            filled: true,
            fill: rgb,
            rgb,
            opacity,
            outline: false,
            dashed: false,
            doubled: false,
            shade: Shade::Flat,
            ..Pen::default()
        },
    )
}

// ----------------------------------------------------------------- shading

/// Share of the fill colour at `s` (0 at the light spot, 1 at the rim).
fn depth(s: f32) -> f32 {
    0.06 + 0.94 * s.clamp(0., 1.).powf(2.5)
}
fn band_count(lo: V, hi: V) -> usize {
    ((hi - lo).max_elem() / 4.).clamp(8., 24.) as usize
}
/// The light spot of ChemDraw's shading: up and to the left of the centre,
/// or the centre (then the vertex mean) for outlines it falls outside.
fn spot(poly: &[V]) -> Option<V> {
    let (lo, hi) = bounds(poly);
    let mid = (lo + hi) * 0.5;
    let mean = poly.iter().fold(V::ZERO, |a, &p| a + p) / poly.len() as f32;
    [mid - (hi - lo) * 0.25, mid, mean].into_iter().find(|&p| inside(poly, p))
}

/// ChemDraw's shading (`Shade::Shaded`): rings of the outline scaled
/// towards the light spot, white-tinted near it and the full colour at the
/// rim. Opaque fills stack whole rings (no seams); translucent ones use
/// rings with holes so the opacity stays even.
fn radial(poly: &[V], rgb: [u8; 3], opacity: u8) -> Vec<Mark> {
    let Some(f) = spot(poly) else {
        return vec![flat(closed(poly.to_vec()), blend(WHITE, rgb, depth(0.7)), opacity)];
    };
    let (lo, hi) = bounds(poly);
    let n = band_count(lo, hi);
    let scaled = |s: f32| poly.iter().map(|&p| f + (p - f) * s).collect::<Vec<_>>();
    let mut out = Vec::with_capacity(n);
    for k in 0..n {
        let (s0, s1) = (1. - k as f32 / n as f32, 1. - (k + 1) as f32 / n as f32);
        let color = blend(WHITE, rgb, depth((s0 + s1) * 0.5));
        let outer = closed(scaled(s0));
        if opacity >= 100 || k + 1 == n {
            out.push(flat(outer, color, opacity))
        } else {
            let mut ring = outer;
            let inner = scaled(s1);
            ring.push(inner[0]);
            ring.extend(inner.iter().rev());
            ring.push(ring[0]);
            out.push(flat(ring, color, opacity))
        }
    }
    out
}

/// Bondpaper's linear gradient (`Shade::Linear`): white at the top left
/// corner to the fill colour at the bottom right, in bands.
fn linear(poly: &[V], rgb: [u8; 3], opacity: u8) -> Vec<Mark> {
    let (lo, hi) = bounds(poly);
    let span = ((hi.x - lo.x) + (hi.y - lo.y)).max(1e-3);
    let t = move |p: V| ((p.x - lo.x) + (p.y - lo.y)) / span;
    let n = band_count(lo, hi);
    let color = |m: f32| blend(WHITE, rgb, m);
    let mut out = vec![];
    if opacity >= 100 {
        out.push(flat(closed(poly.to_vec()), color(1. - 0.5 / n as f32), opacity));
        for k in 1..n {
            let cut = 1. - k as f32 / n as f32;
            let part = clip(poly, &t, cut);
            if part.len() >= 3 {
                out.push(flat(closed(part), color(cut - 0.5 / n as f32), opacity))
            }
        }
    } else {
        for k in 0..n {
            let (a, b) = (k as f32 / n as f32, (k + 1) as f32 / n as f32);
            let below = clip(poly, &t, b);
            let slab = clip(&below, &|p| -t(p), -a);
            if slab.len() >= 3 {
                out.push(flat(closed(slab), color((a + b) * 0.5), opacity))
            }
        }
    }
    out
}

fn shaded(pen: &Pen) -> bool {
    pen.filled && matches!(pen.shade, Shade::Shaded | Shade::Linear)
}

/// Replaces every shaded fill in `items` by flat bands under its outline,
/// so that every renderer draws ChemDraw's shading the same way.
pub fn expand(items: &mut Vec<Mark>) {
    if !items.iter().any(|m| matches!(m, Mark::Path(_, pen) if shaded(pen))) {
        return;
    }
    for m in std::mem::take(items) {
        match m {
            Mark::Path(path, pen) if shaded(&pen) => {
                let poly = polygon(&path);
                if poly.len() >= 3 {
                    let rgb = pen.fill_rgb();
                    items.extend(match pen.shade {
                        Shade::Linear => linear(&poly, rgb, pen.opacity),
                        _ => radial(&poly, rgb, pen.opacity),
                    });
                }
                if pen.outline {
                    items.push(Mark::Path(path, Pen { filled: false, ..pen }))
                }
            }
            m => items.push(m),
        }
    }
}

// ----------------------------------------------------------------- shadows

fn convex(poly: &[V]) -> bool {
    let n = poly.len();
    let cross = |i: usize| {
        let (a, b, c) = (poly[i], poly[(i + 1) % n], poly[(i + 2) % n]);
        (b - a).x * (c - b).y - (b - a).y * (c - b).x
    };
    let (mut pos, mut neg) = (false, false);
    for i in 0..n {
        let c = cross(i);
        pos |= c > 1e-6;
        neg |= c < -1e-6;
    }
    !(pos && neg)
}
/// `region` clipped to the inside of the convex polygon `poly`.
fn clip_convex(region: &[V], poly: &[V]) -> Vec<V> {
    let sign = area(poly).signum();
    let n = poly.len();
    let mut out = region.to_vec();
    for i in 0..n {
        let (a, b) = (poly[i], poly[(i + 1) % n]);
        let e = b - a;
        out = clip(&out, &|p: V| -(e.x * (p - a).y - e.y * (p - a).x) * sign, 0.);
        if out.len() < 3 {
            return vec![];
        }
    }
    out
}

/// The area a convex outline covers when moved by `v` that it did not
/// cover before: the edges facing `v`, swept by `v`, cut to the moved
/// outline.
fn crescents(poly: &[V], v: V) -> Vec<Vec<V>> {
    let n = poly.len();
    if n < 3 || v.length() < 1e-4 {
        return vec![];
    }
    let sign = area(poly).signum();
    let front: Vec<bool> = (0..n)
        .map(|i| {
            let e = poly[(i + 1) % n] - poly[i];
            vec2(e.y, -e.x).dot(v) * sign > 1e-9
        })
        .collect();
    if front.iter().all(|&f| f) {
        return vec![];
    }
    let moved: Vec<V> = poly.iter().map(|&p| p + v).collect();
    let cut = convex(poly);
    let mut out = vec![];
    for start in (0..n).filter(|&i| front[i] && !front[(i + n - 1) % n]) {
        let mut chain = vec![poly[start]];
        let mut i = start;
        while front[i] {
            i = (i + 1) % n;
            chain.push(poly[i]);
            if i == start {
                break;
            }
        }
        let mut region = chain.clone();
        region.extend(chain.iter().rev().map(|&p| p + v));
        if cut {
            region = clip_convex(&region, &moved)
        }
        if region.len() >= 3 {
            out.push(closed(region))
        }
    }
    out
}

/// A figure's shadow, drawn under it: the outline moved down and right by
/// the shadow size in a light tint of its colour (the fill colour when it
/// is filled). Behind an opaque fill the whole moved outline is drawn;
/// otherwise only the part outside the shape, so its inside stays clear.
pub fn shadow_marks(f: &Figure, paths: &[Vec<V>], pen: &Pen) -> Vec<Mark> {
    let o = f.look.offset();
    let v = vec2(o, o);
    let rgb = if pen.filled { pen.fill_rgb() } else { pen.rgb };
    let solid = pen.filled && pen.opacity >= 100;
    let mut out = vec![];
    for path in paths {
        let poly = polygon(path);
        if poly.len() < 3 {
            continue;
        }
        if solid {
            out.push(flat(closed(poly.iter().map(|&p| p + v).collect()), rgb, SHADOW_OPACITY))
        } else {
            out.extend(crescents(&poly, v).into_iter().map(|r| flat(r, rgb, SHADOW_OPACITY)))
        }
    }
    out
}

// ------------------------------------------------------------ block arrows

fn dir(v: V) -> V {
    if v.length() < 1e-6 {
        vec2(1., 0.)
    } else {
        v.normalized()
    }
}
fn left(d: V) -> V {
    vec2(d.y, -d.x)
}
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

/// Head length, head half width and shaft half width of a block arrow.
/// ChemDraw measures `HeadSize` and `ArrowShaftSpacing` in hundredths of
/// the line width. The shaft is as wide as the spacing (the R8-F `block`,
/// else the R8-4 `spacing`); a head with `HeadSize` is that long and as
/// wide on each side (a right-angled tip, as ChemDraw draws HIV
/// Infections), else about 2.3 times the shaft.
fn block_sizes(s: &Shaft, total: f32) -> (f32, f32, f32) {
    let st = s.5;
    let k = if st.scale > 0. { st.scale } else { 1. };
    let shaft = st.block.map(|b| b.shaft()).or(st.spacing.map(|p| p.length()));
    let (hh, wide, t) = match shaft {
        Some(w) => {
            let t = w * 0.5;
            match st.exact.map(|g| g.length() * k).filter(|l| *l > t) {
                Some(l) => {
                    let hh = l.min(total * 0.7);
                    (hh, hh.max(t * 1.2), t)
                }
                None => {
                    let wide = t * 2.3;
                    ((wide * 0.9).min(total * 0.6), wide, t)
                }
            }
        }
        None => {
            let hh = (total * 0.4).min(18. * st.k());
            (hh, hh * 0.8, hh * 0.8 * 0.45)
        }
    };
    let hh = hh.min(total * 0.9).max(0.);
    (hh, wide.max(t), t)
}

/// The closed outline of a block (hollow) arrow, following the arc of a
/// curved one.
pub fn block_outline(s: &Shaft) -> Vec<V> {
    let pts = s.path();
    let total: f32 = pts.windows(2).map(|w| (w[1] - w[0]).length()).sum();
    if total < 0.01 {
        return vec![];
    }
    let (hh, wide, t) = block_sizes(s, total);
    let tip = s.1;
    // The head points along the shaft's direction at the tip (the arc's
    // tangent for a curved arrow), as ChemDraw draws it.
    let d = dir(tip - pts[pts.len() - 2]);
    let mut shaft = trim_end(pts, hh);
    let m = shaft.len();
    let base = tip - d * hh;
    shaft[m - 1] = base;
    let nl = left(d);
    let normal = |i: usize| {
        if i + 1 == m {
            return nl;
        }
        let a = if i == 0 { shaft[0] } else { shaft[i - 1] };
        let b = shaft[(i + 1).min(m - 1)];
        left(dir(b - a))
    };
    let mut out: Vec<V> = (0..m).map(|i| shaft[i] + normal(i) * t).collect();
    out.extend([base + nl * wide, tip, base - nl * wide]);
    out.extend((0..m).rev().map(|i| shaft[i] - normal(i) * t));
    out.push(out[0]);
    out
}

/// Tinted interiors of the block arrows `keep` accepts, drawn under their outlines.
pub fn block_fills_of(d: &Doc, keep: &dyn Fn(usize) -> bool) -> Vec<Mark> {
    d.arrows
        .iter()
        .enumerate()
        .filter(|(i, _)| keep(*i))
        .map(|(_, a)| a)
        .filter(|a| a.2 == Kind::Hollow)
        .filter_map(|a| {
            let fade = a.5.block?.fade?;
            let poly = block_outline(a);
            (poly.len() >= 4).then(|| flat(poly, faded(a.5.color.unwrap_or(d.style.ink), fade), 100))
        })
        .collect()
}

// --------------------------------------------------------------- reading

fn f32_attr(n: roxmltree::Node, k: &str) -> Option<f32> {
    n.attribute(k)?.trim().parse::<f32>().ok().filter(|v| v.is_finite())
}
fn fade_attr(n: roxmltree::Node) -> Option<u16> {
    f32_attr(n, "FadePercent").map(|v| v.round().clamp(0., 1000.) as u16)
}
fn is_graphic_shape(n: roxmltree::Node, f: &Figure) -> bool {
    n.has_tag_name("graphic")
        && matches!(n.attribute("GraphicType"), Some("Oval" | "Rectangle"))
        && matches!(f.kind, FigureKind::Rectangle | FigureKind::Rounded | FigureKind::Ellipse)
}

/// Fill, shading, shadow and fade of a ChemDraw `<graphic>` or `<curve>`,
/// read after the figure itself (`figure_xml::from_xml`). `scale` is
/// drawing units per point.
pub fn read(n: roxmltree::Node, f: &mut Figure, scale: f32, palette: &[[u8; 3]]) {
    let color = |attr: &str| {
        n.attribute(attr)
            .and_then(|v| v.trim().parse::<usize>().ok())
            .and_then(|i| match i {
                0 => Some([0, 0, 0]),
                1 => Some(WHITE),
                i => palette.get(i - 2).copied(),
            })
    };
    // ChemDraw fills are opaque; Bondpaper writes its own opacity.
    if n.attribute("FillType").is_some_and(|t| t != "None") {
        f.pen.opacity = 100
    }
    let graphic = is_graphic_shape(n, f);
    if graphic {
        let flags = n.attribute("RectangleType").or_else(|| n.attribute("OvalType")).unwrap_or("");
        let has = |x: &str| flags.split_whitespace().any(|w| w == x);
        if has("Dashed") {
            f.pen.dashed = true
        }
        if has("Bold") && f.attrs.bold.is_none() {
            let root = n.document().root_element();
            let bold = f32_attr(n, "BoldWidth")
                .or_else(|| f32_attr(root, "BoldWidth"))
                .filter(|w| *w > 0.)
                .unwrap_or(4.);
            let w = (bold * scale).clamp(0.25, 16.);
            f.pen.width = w;
            f.attrs.bold = Some(w)
        }
        if has("Shadow") || has("Shadowed") {
            f.shadow = true
        }
        if has("Filled") || has("Shaded") {
            f.pen.filled = true;
            f.pen.fill = color("bgcolor").unwrap_or(f.pen.rgb);
            f.pen.opacity = 100;
            f.pen.shade = if has("Shaded") { Shade::Shaded } else { Shade::Flat };
        }
    }
    if n.attribute("BondpaperShadow") == Some("yes") {
        f.shadow = true
    }
    if f.shadow {
        if let Some(s) = f32_attr(n, "ShadowSize").filter(|s| *s >= 0.) {
            f.look.shadow = Some((s / 100. * scale).min(200.))
        }
    }
    f.look.fade = fade_attr(n);
    if let (true, false, Some(fade)) = (graphic && f.shadow, f.pen.filled, f.look.fade) {
        f.pen.filled = true;
        f.pen.fill = faded(f.pen.rgb, fade);
        f.pen.opacity = 100;
        f.pen.shade = Shade::Flat;
    }
    match n.attribute("BondpaperShade") {
        Some("Faded") if f.pen.filled => f.pen.shade = Shade::Faded,
        Some("Linear") if f.pen.filled => f.pen.shade = Shade::Linear,
        _ => {}
    }
    if let Some(o) = n.attribute("BondpaperOpacity").and_then(|v| v.parse::<u8>().ok()).filter(|o| (1..=100).contains(o)) {
        f.pen.opacity = o
    }
}

/// Shaft width and fill of a ChemDraw block arrow (`ArrowheadType="Hollow"`
/// with `ArrowShaftSpacing`).
pub fn read_arrow(n: roxmltree::Node, s: &mut Shaft) {
    bend_towards_center(n, s);
    if s.2 != Kind::Hollow {
        return;
    }
    let Some(spacing) = f32_attr(n, "ArrowShaftSpacing").map(|v| v.round().clamp(1., 20000.) as u16) else {
        return;
    };
    let root = n.document().root_element();
    // In the drawing's own units (a Bondpaper file may use another bond
    // length than `L`, `cdxml_doc::model_bond`).
    let pt_per_unit = crate::cdxml_attrs::points_per_unit(n);
    let lw_pt = f32_attr(n, "LineWidth").or_else(|| f32_attr(root, "LineWidth")).filter(|w| *w > 0.).unwrap_or(1.);
    let block = Block {
        spacing,
        lw: (lw_pt / pt_per_unit).clamp(0.01, 40.),
        fade: fade_attr(n),
    };
    if block.valid() {
        s.5.block = Some(block)
    }
}

fn point3(n: roxmltree::Node, k: &str) -> Option<V> {
    let mut it = n.attribute(k)?.split_whitespace().map(|v| v.parse::<f32>().ok());
    Some(vec2(it.next()??, it.next()??))
}
fn cross(a: V, b: V) -> f32 {
    a.x * b.y - a.y * b.x
}
/// A curved arrow bends away from its `Center3D` (towards it when it
/// sweeps more than half a turn). The centre decides, so ChemDraw files and
/// Bondpaper files written before the AngularSize sign was corrected both
/// read as drawn.
fn bend_towards_center(n: roxmltree::Node, s: &mut Shaft) {
    let (Some(c), Some(head), Some(tail)) = (point3(n, "Center3D"), point3(n, "Head3D"), point3(n, "Tail3D")) else {
        return;
    };
    if s.3.abs() < 0.1 {
        return;
    }
    let file = cross(head - tail, c - tail);
    let path = s.path();
    let bulge = cross(s.1 - s.0, path[path.len() / 2] - s.0);
    // The centre lies opposite the bulge, unless the arc is the long way round.
    if file != 0. && bulge != 0. && (file.signum() == bulge.signum()) != (s.3.abs() > 180.) {
        s.3 = -s.3
    }
}

/// The document background colour from the root `bgcolor` (white is no
/// background).
pub fn read_root(root: roxmltree::Node, d: &mut Doc, palette: &[[u8; 3]]) {
    let bg = root
        .attribute("bgcolor")
        .and_then(|v| v.trim().parse::<usize>().ok())
        .and_then(|i| match i {
            0 => Some([0, 0, 0]),
            1 => None,
            i => palette.get(i - 2).copied(),
        });
    if let Some(c) = bg.filter(|c| *c != WHITE) {
        d.doc_settings.background = Some(c)
    }
}

/// Figures in ChemDraw's drawing order (`Z`), with the object list that
/// maps file elements to figures renumbered to match. Figures without a
/// `Z` keep their place after the figure before them.
pub fn sort_by_z(root: roxmltree::Node, d: &mut Doc, objects: &mut [(roxmltree::NodeId, crate::groups::Kind, usize)]) {
    let n = d.figures.len();
    let mut z: Vec<Option<i64>> = vec![None; n];
    for &(node, kind, i) in objects.iter() {
        if kind == crate::groups::Kind::Figure && i < n {
            z[i] = root.document().get_node(node).and_then(|x| x.attribute("Z")).and_then(|v| v.trim().parse().ok());
        }
    }
    for (f, v) in d.figures.iter_mut().zip(&z) {
        f.look.z = *v
    }
    if z.iter().all(|v| v.is_none()) {
        return;
    }
    let mut last = i64::MIN;
    let key: Vec<i64> = z
        .iter()
        .map(|v| {
            if let Some(v) = v {
                last = *v
            }
            last
        })
        .collect();
    let mut order: Vec<usize> = (0..n).collect();
    order.sort_by_key(|&i| key[i]);
    if order.iter().enumerate().all(|(a, &b)| a == b) {
        return;
    }
    let mut to = vec![0; n];
    for (new, &old) in order.iter().enumerate() {
        to[old] = new
    }
    let old = std::mem::take(&mut d.figures);
    let mut slots: Vec<Option<Figure>> = old.into_iter().map(Some).collect();
    d.figures = order.iter().map(|&i| slots[i].take().expect("each figure once")).collect();
    for o in objects.iter_mut() {
        if o.1 == crate::groups::Kind::Figure && o.2 < n {
            o.2 = to[o.2]
        }
    }
}

// --------------------------------------------------------------- writing

/// Closed figures and curves: ChemDraw fills an open curve too, across the
/// gap between its ends.
pub fn fillable(f: &Figure) -> bool {
    f.is_closed() || f.kind == FigureKind::Curve
}

/// The fill of a filled open curve, drawn under its open outline.
pub fn open_fill(f: &Figure, paths: &[Vec<V>], pen: &Pen) -> Vec<Mark> {
    if f.kind != FigureKind::Curve || f.is_closed() || !pen.filled {
        return vec![];
    }
    paths
        .iter()
        .filter(|p| p.len() >= 3)
        .map(|p| Mark::Path(closed(p.clone()), Pen { outline: false, ..*pen }))
        .collect()
}

/// True when a figure's fill is the fade of its colour that ChemDraw gives
/// a shadowed shape without a fill flag.
fn fade_fill(f: &Figure) -> bool {
    match f.look.fade {
        Some(fade) => {
            f.shadow && f.pen.filled && f.pen.shade == Shade::Flat && f.pen.fill == faded(f.pen.rgb, fade) && f.pen.opacity >= 100
        }
        None => false,
    }
}
fn circle(f: &Figure) -> bool {
    (f.x.length() - f.y.length()).abs() <= 1e-3 * f.x.length().max(1.)
}

/// `RectangleType` / `OvalType` of a rectangle, rounded rectangle or
/// ellipse, with ChemDraw's fill, shading, shadow, dash and bold flags.
/// `None` for other kinds.
pub fn type_attr(f: &Figure) -> Option<String> {
    let rect = match f.kind {
        FigureKind::Rectangle | FigureKind::Rounded => true,
        FigureKind::Ellipse => false,
        _ => return None,
    };
    let pen = &f.pen;
    let mut flags: Vec<&str> = vec![];
    if f.kind == FigureKind::Rounded {
        flags.push("RoundEdge")
    }
    if !rect && circle(f) {
        flags.push("Circle")
    }
    // ChemDraw's order: "RoundEdge Shadow Shaded", "Shadow Bold".
    if f.shadow {
        flags.push(if rect { "Shadow" } else { "Shadowed" })
    }
    if pen.filled && !fade_fill(f) {
        flags.push(match pen.shade {
            Shade::Shaded | Shade::Linear => "Shaded",
            Shade::Flat | Shade::Faded => "Filled",
        })
    }
    if pen.dashed {
        flags.push("Dashed")
    }
    if crate::cdxml_attrs::still_bold(f) {
        flags.push("Bold")
    }
    let name = if rect { "RectangleType" } else { "OvalType" };
    Some(match (flags.is_empty(), rect) {
        (true, true) => format!(r#" {name}="Plain""#),
        (true, false) => String::new(),
        _ => format!(r#" {name}="{}""#, flags.join(" ")),
    })
}

/// The `FillType` of a filled figure written as a `<curve>` or a graphic
/// without type flags (ChemDraw knows Solid and Shaded).
pub fn fill_type(pen: &Pen) -> &'static str {
    match pen.shade {
        Shade::Flat | Shade::Faded => "Solid",
        Shade::Shaded | Shade::Linear => "Shaded",
    }
}

/// Shadow size, fade, Bondpaper's own shades and opacity, and a fill
/// colour that differs from the line colour. `k` is points per drawing
/// unit; `index` gives a colour's table index.
pub fn attrs(f: &Figure, k: f32, index: &mut dyn FnMut([u8; 3]) -> usize) -> String {
    let mut s = String::new();
    let pen = &f.pen;
    if f.shadow {
        if type_attr(f).is_none() {
            s += r#" BondpaperShadow="yes""#
        }
        s += &format!(r#" ShadowSize="{}""#, (f.look.offset() * k * 100.).round().clamp(0., 20000.) as i64)
    }
    // ChemDraw fills a shadowed rectangle or oval with its fade even without
    // a fill flag, so an unfilled one (fill turned off in Bondpaper) must
    // not carry it.
    let unfilled_shadow = f.shadow && !pen.filled && type_attr(f).is_some();
    if let Some(fade) = f.look.fade.filter(|_| !unfilled_shadow) {
        s += &format!(r#" FadePercent="{fade}""#)
    }
    if pen.filled && fillable(f) {
        match pen.shade {
            Shade::Faded => s += r#" BondpaperShade="Faded""#,
            Shade::Linear => s += r#" BondpaperShade="Linear""#,
            _ => {}
        }
        if pen.opacity != 100 {
            s += &format!(r#" BondpaperOpacity="{}""#, pen.opacity)
        }
        if type_attr(f).is_some() && pen.fill != pen.rgb && !fade_fill(f) {
            s += &format!(r#" bgcolor="{}""#, index(pen.fill))
        }
    }
    s
}

/// `ArrowShaftSpacing`, `FillType` and `FadePercent` of a block arrow.
pub fn block_attrs(s: &Shaft) -> String {
    let mut out = String::from(r#"ArrowheadHead="Full" ArrowheadType="Hollow""#);
    match s.5.block {
        Some(b) => {
            out += &format!(r#" ArrowShaftSpacing="{}" FillType="None""#, b.spacing);
            if let Some(fade) = b.fade {
                out += &format!(r#" FadePercent="{fade}""#)
            }
        }
        None => out += &format!(r#" ArrowShaftSpacing="{}" FillType="None""#, crate::arrow_spacing::value(Kind::Hollow, s.5.spacing)),
    }
    out
}

/// The arrow as written, with its block shaft and shaft spacing measured in
/// `lw`, the line width (drawing units) the file gives the arrow, so that
/// they read back at the same size: ChemDraw counts `ArrowShaftSpacing` in
/// hundredths of the arrow's written line width, while Bondpaper keeps the
/// width they were made with (the document line width may have changed
/// since, or the arrow came from a file with another line width).
pub fn for_line_width(s: &Shaft, lw: f32) -> Shaft {
    let mut s = s.clone();
    if !(lw.is_finite() && lw > 0.) {
        return s;
    }
    let lw = lw.clamp(0.01, 40.);
    let value = |len: f32| (len / lw * 100.).round().clamp(1., 20000.) as u16;
    if let Some(b) = &mut s.5.block {
        if (b.lw - lw).abs() > 1e-4 {
            *b = Block { spacing: value(b.shaft()), lw, fade: b.fade }
        }
    }
    if let Some(p) = &mut s.5.spacing {
        if (p.lw - lw).abs() > 1e-4 {
            *p = crate::arrow_spacing::Spacing { value: value(p.length()), lw }
        }
    }
    s
}

/// The root `bgcolor` for the document background, adding the colour to
/// the table (`colors`, written from index 2).
pub fn root_attr(d: &Doc, colors: &mut Vec<[u8; 3]>) -> String {
    match d.doc_settings.background {
        Some(c) => {
            let i = colors.iter().position(|&x| x == c).unwrap_or_else(|| {
                colors.push(c);
                colors.len() - 1
            });
            format!(r#" bgcolor="{}""#, i + 2)
        }
        None => String::new(),
    }
}

// ----------------------------------------------------------------- counts

fn shape(f: &Figure) -> bool {
    f.bio.is_none() && f.spectrum.is_none() && f.embedded.is_none()
}
/// Filled, shaded and shadowed shapes, block arrows and the background,
/// for `savefmt::losses`.
pub fn counts(d: &Doc) -> Vec<(usize, &'static str)> {
    let closed = |f: &&Figure| shape(f) && f.pen.filled && f.is_closed();
    vec![
        (
            d.figures.iter().filter(closed).filter(|f| matches!(f.pen.shade, Shade::Flat | Shade::Faded)).count(),
            "filled shapes",
        ),
        (
            d.figures.iter().filter(closed).filter(|f| matches!(f.pen.shade, Shade::Shaded | Shade::Linear)).count(),
            "shaded shapes",
        ),
        (d.figures.iter().filter(|f| shape(f) && f.shadow).count(), "shadowed shapes"),
        (d.arrows.iter().filter(|a| a.2 == Kind::Hollow && a.5.block.is_some()).count(), "block arrows"),
        (
            d.arrows.iter().filter(|a| a.5.block.is_some_and(|b| b.fade.is_some())).count(),
            "filled block arrows",
        ),
        (usize::from(d.doc_settings.background.is_some()), "background colour"),
    ]
}

/// Filled, shaded and shadowed rectangles and ovals, block arrows, and
/// filled and shaded curves, as the corpus test compares them with the raw
/// file: `[filled, shaded, shadowed, block arrows, solid curves, shaded
/// curves]`.
#[cfg(test)]
pub fn corpus_counts(d: &Doc) -> [usize; 6] {
    let curve = |f: &&Figure| shape(f) && matches!(f.kind, FigureKind::Curve | FigureKind::Polygon) && f.pen.filled;
    let graphic = |f: &&Figure| {
        shape(f) && matches!(f.kind, FigureKind::Rectangle | FigureKind::Rounded | FigureKind::Ellipse)
    };
    [
        d.figures
            .iter()
            .filter(graphic)
            .filter(|f| f.pen.filled && !fade_fill(f) && matches!(f.pen.shade, Shade::Flat | Shade::Faded))
            .count(),
        d.figures.iter().filter(graphic).filter(|f| f.pen.filled && matches!(f.pen.shade, Shade::Shaded | Shade::Linear)).count(),
        d.figures.iter().filter(graphic).filter(|f| f.shadow).count(),
        d.arrows.iter().filter(|a| a.2 == Kind::Hollow && a.5.block.is_some()).count(),
        d.figures.iter().filter(curve).filter(|f| matches!(f.pen.shade, Shade::Flat | Shade::Faded)).count(),
        d.figures.iter().filter(curve).filter(|f| matches!(f.pen.shade, Shade::Shaded | Shade::Linear)).count(),
    ]
}

// --------------------------------------------------------------------- UI

/// Fill styles offered in the shape bar.
const STYLES: [(&str, bool, Shade); 5] = [
    ("No fill", false, Shade::Flat),
    ("Solid", true, Shade::Flat),
    ("Shaded", true, Shade::Shaded),
    ("Gradient", true, Shade::Linear),
    ("Faded", true, Shade::Faded),
];

impl crate::editor::Editor {
    /// Fill style, shadow offset and corner radius of the selected shapes
    /// (or of the Shape tool's pen when nothing is selected).
    pub fn fill_options(&mut self, ui: &mut eframe::egui::Ui) {
        use eframe::egui::{ComboBox, DragValue};
        let ids: Vec<usize> = self.selection.figures.iter().copied().filter(|&i| i < self.doc.figures.len()).collect();
        let kinds: Vec<FigureKind> = if ids.is_empty() {
            match self.tool {
                crate::editor::Tool::Figure(k) => vec![k],
                _ => vec![],
            }
        } else {
            ids.iter().map(|&i| self.doc.figures[i].kind).collect()
        };
        if !kinds.iter().any(|k| k.closed() && !k.orbital()) {
            return;
        }
        let pen = ids.first().map(|&i| self.doc.figures[i].pen).unwrap_or(self.pen);
        let mut d = self.doc.clone();
        let mut tool_pen = self.pen;
        ui.horizontal_wrapped(|ui| {
            let current = STYLES
                .iter()
                .find(|s| s.1 == pen.filled && (!pen.filled || s.2 == pen.shade))
                .map_or("No fill", |s| s.0);
            ComboBox::from_id_salt("fill_style").selected_text(format!("Fill: {current}")).show_ui(ui, |ui| {
                for (name, filled, shade) in STYLES {
                    if ui.selectable_label(current == name, name).clicked() {
                        let set = |p: &mut Pen| {
                            p.filled = filled;
                            p.shade = shade;
                            if filled && pen.fill == Pen::default().fill {
                                // ChemDraw fills with the object colour.
                                p.fill = p.rgb
                            }
                        };
                        if ids.is_empty() {
                            set(&mut tool_pen)
                        }
                        for &i in &ids {
                            set(&mut d.figures[i].pen)
                        }
                    }
                }
            });
            if ids.is_empty() {
                return;
            }
            if ids.iter().any(|&i| d.figures[i].shadow) {
                let mut o = d.figures[ids[0]].look.offset();
                if ui
                    .add(DragValue::new(&mut o).speed(0.1).range(0.5..=40.).prefix("Shadow offset "))
                    .changed()
                {
                    for &i in &ids {
                        d.figures[i].look.shadow = Some(o)
                    }
                }
            }
            if let Some(&i) = ids.iter().find(|&&i| d.figures[i].kind == FigureKind::Rounded) {
                let f = &d.figures[i];
                let max = f.x.length().min(f.y.length());
                let mut r = f.attrs.radius.unwrap_or(12.).min(max);
                if ui
                    .add(DragValue::new(&mut r).speed(0.2).range(0.0..=max.max(0.)).prefix("Corner radius "))
                    .changed()
                {
                    for &j in &ids {
                        if d.figures[j].kind == FigureKind::Rounded {
                            d.figures[j].attrs.radius = Some(r)
                        }
                    }
                }
            }
        });
        if tool_pen != self.pen {
            self.pen = tool_pen
        }
        if d != self.doc {
            self.cmds.action = Some("Shape fill".into());
            self.change(d)
        }
    }
}

/// Block arrow fill and shaft width in the arrow bar (`style` is the
/// selected arrows' or the Arrow tool's style; `stroke` the document line
/// width).
pub fn arrow_ui(ui: &mut eframe::egui::Ui, kind: Kind, style: &mut crate::arrows::Style, stroke: f32) {
    use eframe::egui::DragValue;
    if kind != Kind::Hollow {
        return;
    }
    let lw = stroke.clamp(0.01, 40.);
    let mut b = style.block.unwrap_or(match style.spacing {
        Some(p) => Block { spacing: p.value, lw: p.lw, fade: None },
        None => Block {
            spacing: ((7.2 * style.k()) / lw * 100.).round().clamp(1., 20000.) as u16,
            lw,
            fade: None,
        },
    });
    let before = b;
    let mut filled = b.fade.is_some();
    if ui.checkbox(&mut filled, "Tinted fill").changed() {
        b.fade = filled.then_some(FADE)
    }
    if let Some(fade) = &mut b.fade {
        let mut pct = f32::from(*fade) / 10.;
        if ui.add(DragValue::new(&mut pct).speed(1.).range(5.0..=100.).suffix(" %").prefix("Tint ")).changed() {
            *fade = (pct * 10.).round() as u16
        }
    }
    let mut w = b.shaft();
    if ui.add(DragValue::new(&mut w).speed(0.2).range(1.0..=200.).prefix("Shaft ")).changed() {
        b.spacing = (w / b.lw * 100.).round().clamp(1., 20000.) as u16
    }
    if b != before {
        style.block = Some(b);
        // Keep the R8-4 shaft spacing in step (Bondpaper's own 600 stays
        // implicit).
        style.spacing = (b.spacing != crate::arrow_spacing::default_for(kind)).then_some(crate::arrow_spacing::Spacing { value: b.spacing, lw: b.lw })
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn square() -> Vec<V> {
        vec![vec2(0., 0.), vec2(100., 0.), vec2(100., 50.), vec2(0., 50.), vec2(0., 0.)]
    }

    #[test]
    fn shading_is_light_near_the_upper_left_and_full_at_the_far_rim() {
        let pen = Pen {
            filled: true,
            fill: [0, 0, 200],
            rgb: [0, 0, 200],
            opacity: 100,
            shade: Shade::Shaded,
            ..Pen::default()
        };
        let mut items = vec![Mark::Path(square(), pen)];
        expand(&mut items);
        let fills: Vec<&Mark> = items.iter().filter(|m| matches!(m, Mark::Path(_, p) if p.filled)).collect();
        assert!(fills.len() >= 8, "bands");
        assert!(fills.iter().all(|m| matches!(m, Mark::Path(_, p) if p.shade == Shade::Flat && !p.outline)));
        // The first (outermost) band is close to the fill colour, the last
        // (the spot) close to white; the outline stays.
        let Mark::Path(_, outer) = fills[0] else { panic!() };
        let Mark::Path(spot_band, inner) = fills[fills.len() - 1] else { panic!() };
        assert!(outer.fill[2] > 190 && outer.fill[0] < 40, "{:?}", outer.fill);
        assert!(inner.fill[0] > 220, "{:?}", inner.fill);
        let c = spot_band.iter().fold(V::ZERO, |a, &p| a + p) / spot_band.len() as f32;
        assert!(c.x < 50. && c.y < 25., "spot up and left: {c:?}");
        assert!(matches!(items.last(), Some(Mark::Path(_, p)) if p.outline && !p.filled));
    }

    #[test]
    fn translucent_shading_uses_rings_and_linear_uses_slabs() {
        let pen = Pen { filled: true, opacity: 50, shade: Shade::Shaded, ..Pen::default() };
        let mut items = vec![Mark::Path(square(), pen)];
        expand(&mut items);
        let rings = items.iter().filter(|m| matches!(m, Mark::Path(p, q) if q.filled && p.len() > 10)).count();
        assert!(rings >= 7);
        let pen = Pen { filled: true, opacity: 100, shade: Shade::Linear, fill: [200, 0, 0], ..Pen::default() };
        let mut items = vec![Mark::Path(square(), pen)];
        expand(&mut items);
        let Some(Mark::Path(_, first)) = items.first() else { panic!() };
        assert!(first.fill[1] < 30, "bottom layer is the full colour");
        let pen = Pen { opacity: 40, ..pen };
        let mut items = vec![Mark::Path(square(), pen)];
        expand(&mut items);
        // Slabs do not overlap: their areas add up to the square's.
        let total: f32 = items
            .iter()
            .filter_map(|m| match m {
                Mark::Path(p, q) if q.filled => Some(area(&polygon(p)).abs()),
                _ => None,
            })
            .sum();
        assert!((total - 5000.).abs() < 1., "{total}");
    }

    #[test]
    fn open_shadow_is_only_outside_the_shape() {
        let poly = polygon(&square());
        let parts = crescents(&poly, vec2(4., 4.));
        assert_eq!(parts.len(), 1);
        let a = area(&polygon(&parts[0])).abs();
        // The moved rectangle less the overlap: 100 × 50 − 96 × 46.
        assert!((a - 584.).abs() < 1e-2, "{a}");
        for p in &parts[0] {
            assert!(p.x >= 99.99 || p.y >= 49.99, "outside the shape: {p:?}");
        }
    }

    #[test]
    fn clipping_and_faded_colours() {
        let poly = polygon(&square());
        let half = clip(&poly, &|p| p.x, 50.);
        assert!((area(&half).abs() - 2500.).abs() < 1e-3);
        assert_eq!(faded([255, 0, 0], 300), [255, 179, 179]);
        assert_eq!(faded([10, 20, 30], 1000), [10, 20, 30]);
    }

    #[test]
    fn curved_block_arrow_bends_away_from_its_center() {
        // Bent to the right of travel around a centre on the left.
        let xml = r#"<CDXML BondLength="14.4" LineWidth="0.4"><page id="1"><arrow id="2" ArrowheadHead="Full" ArrowheadType="Hollow" HeadSize="2000" ArrowheadCenterSize="2000" ArrowheadWidth="500" AngularSize="-60" ArrowShaftSpacing="2000" Tail3D="100 100 0" Head3D="150 186.6 0" Center3D="0 186.6 0"/></page></CDXML>"#;
        let d = Doc::parse(xml, "cdxml").unwrap();
        let a = &d.arrows[0];
        let path = a.path();
        let mid = path[path.len() / 2];
        // The middle of the shaft lies right of the chord (away from the
        // centre).
        assert!(cross(a.1 - a.0, mid - a.0) < 0., "{mid:?}");
        let back = Doc::parse(&d.cdxml(), "cdxml").unwrap();
        assert!((back.arrows[0].3 - a.3).abs() < 1e-3);
        // The head points along the arc at the tip.
        let o = block_outline(a);
        assert!(o.len() > 8);
    }
}
