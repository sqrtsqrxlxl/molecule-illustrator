//! Plasmid maps (R6-5): ChemDraw `<plasmidmap>` with its `<plasmidregion>`s
//! and `<plasmidmarker>`s.
//!
//! A map is one figure (`Figure::bio`, `Bio::Plasmid`) whose frame is the
//! ring: centre and radius vectors. Everything inside the map (the base-pair
//! caption, the ring, region arrows, marker labels and their leader lines)
//! is kept in that frame, so the map selects, moves, turns, scales and
//! recolours as one object and is written back with the same elements.
//! Regions are drawn as arc arrows between their base-pair positions
//! (clockwise from the top, as ChemDraw lays them out); attributes Bondpaper
//! does not interpret are written back unchanged.
use crate::{
    bioshapes::{apply_fill, bbox, color, color_index, extra_ok, fill_name, fill_type, floats, number, point, xml_name, Bio, PT},
    figures::{blend, Figure, FigureKind, Pen, Shade},
    files::escape,
    render::Mark,
};
use eframe::egui::Color32;
use emath::{vec2, Vec2 as V};
use serde::{Deserialize, Serialize};

/// A text inside a map: the title or a marker label. Positions are in the
/// map's frame (units of the ring's radius vectors).
#[derive(Clone, Debug, Default, PartialEq, Serialize, Deserialize)]
pub struct Label {
    pub text: String,
    /// Centre of the text box, in the frame.
    pub at: V,
    /// Font size in drawing units.
    pub size: f32,
    /// Half width and half height of the text box in drawing units.
    #[serde(default)]
    pub half: V,
    /// The text's anchor point (`p`) relative to the box centre.
    #[serde(default)]
    pub anchor: V,
    #[serde(default)]
    pub rgb: Option<[u8; 3]>,
    /// Other `<t>` attributes (justification…), written back unchanged.
    #[serde(default)]
    pub extra: Vec<(String, String)>,
    /// Font name of the text as read (R11-2); `None` is Arial.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub font: Option<String>,
}

/// A region: an arc arrow along the ring.
#[derive(Clone, Debug, Default, PartialEq, Serialize, Deserialize)]
pub struct Region {
    /// Start angle and sweep in degrees, clockwise from the top of the ring.
    pub start: f32,
    pub sweep: f32,
    pub rgb: [u8; 3],
    #[serde(default)]
    pub filled: bool,
    #[serde(default)]
    pub shade: Shade,
    /// Arrowheads at the start (`ArrowheadHead`) and the end (`ArrowheadTail`).
    #[serde(default)]
    pub head: bool,
    #[serde(default)]
    pub tail: bool,
    /// Band width, arrowhead length and arrowhead overhang (drawing units).
    pub shaft: f32,
    pub head_len: f32,
    pub head_width: f32,
    /// Outward shift from the ring (drawing units).
    #[serde(default)]
    pub offset: f32,
    #[serde(default)]
    pub width: f32,
    /// Other attributes (base-pair range, ChemDraw arrow sizes…).
    #[serde(default)]
    pub extra: Vec<(String, String)>,
    /// ChemDraw's derived geometry as read, written back while the region
    /// is unchanged (R12-3, `crate::kept_geometry`).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub chemdraw_geo: Option<crate::kept_geometry::RegionGeo>,
}

/// A marker: a labelled position on the ring.
#[derive(Clone, Debug, Default, PartialEq, Serialize, Deserialize)]
pub struct Marker {
    /// Position on the ring, degrees clockwise from the top.
    pub angle: f32,
    pub label: Option<Label>,
    /// Leader line from the ring to the label, in the frame.
    #[serde(default)]
    pub leader: Option<(V, V)>,
    /// Attributes of the leader `<curve>` other than its points.
    #[serde(default)]
    pub leader_extra: Vec<(String, String)>,
    /// Other attributes (name, value, tag type…), written back unchanged.
    #[serde(default)]
    pub extra: Vec<(String, String)>,
    /// The leader was an `<arrow>` (ChemDraw 23, R12-2) rather than a
    /// `<curve>`: its other points, written back as an arrow.
    #[serde(default)]
    pub leader_arrow: Option<LeaderArrow>,
}

/// ChemDraw 23's leader arrow of a marker: `Head3D` on the ring and
/// `Tail3D` at the label are the marker's `leader`; the arrow's other
/// points and its bounds are kept here, in the frame.
#[derive(Clone, Debug, Default, PartialEq, Serialize, Deserialize)]
#[serde(default)]
pub struct LeaderArrow {
    /// `Center3D`, `MajorAxisEnd3D`, `MinorAxisEnd3D` with their `z`.
    pub points: Vec<(String, V, String)>,
    /// `BoundingBox` as read, and the leader it was read with (written
    /// only while the leader is unchanged).
    pub bbox: Option<[V; 2]>,
    pub read: Option<(V, V)>,
}

#[derive(Clone, Debug, Default, PartialEq, Serialize, Deserialize)]
pub struct PlasmidMap {
    pub base_pairs: Option<u32>,
    #[serde(default)]
    pub title: Option<Label>,
    /// The ring is drawn (ChemDraw stores it as an oval graphic).
    #[serde(default)]
    pub ring: bool,
    #[serde(default)]
    pub regions: Vec<Region>,
    #[serde(default)]
    pub markers: Vec<Marker>,
    #[serde(default)]
    pub extra: Vec<(String, String)>,
    /// ChemDraw's `<plasmidmap>` stated no `BoundingBox`: none is written
    /// for it (ChemDraw works its bounds out; verify-11).
    #[serde(default, skip_serializing_if = "std::ops::Not::not")]
    pub unbounded: bool,
}
impl PlasmidMap {
    pub fn valid(&self) -> bool {
        let label_ok = |l: &Label| {
            l.text.chars().count() <= 500
                && l.at.is_finite()
                && l.at.abs().max_elem() < 1e4
                && l.size.is_finite()
                && (0.5..=500.).contains(&l.size)
                && l.half.is_finite()
                && l.half.abs().max_elem() < 1e5
                && l.anchor.is_finite()
                && l.anchor.abs().max_elem() < 1e5
                && extra_ok(&l.extra)
        };
        let finite = |v: f32| v.is_finite() && v.abs() < 1e5;
        self.base_pairs.is_none_or(|n| n >= 1)
            && self.title.as_ref().is_none_or(label_ok)
            && self.regions.len() <= 1000
            && self.markers.len() <= 1000
            && self.regions.iter().all(|r| {
                [r.start, r.sweep, r.shaft, r.head_len, r.head_width, r.offset, r.width].into_iter().all(finite)
                    && (0. ..=360.).contains(&r.sweep)
                    && extra_ok(&r.extra)
                    && r.chemdraw_geo.as_ref().is_none_or(crate::kept_geometry::RegionGeo::valid)
            })
            && self.markers.iter().all(|m| {
                finite(m.angle)
                    && m.label.as_ref().is_none_or(label_ok)
                    && m.leader.is_none_or(|(a, b)| a.is_finite() && b.is_finite() && a.abs().max_elem() < 1e4 && b.abs().max_elem() < 1e4)
                    && extra_ok(&m.extra)
                    && extra_ok(&m.leader_extra)
                    && m.leader_arrow.as_ref().is_none_or(|a| a.points.len() <= 8 && a.points.iter().all(|p| p.1.is_finite() && p.1.abs().max_elem() < 1e4))
            })
            && extra_ok(&self.extra)
    }
}

// ------------------------------------------------------------ frame

pub(crate) fn local(f: &Figure, p: V) -> V {
    let d = p - f.center;
    vec2(d.dot(f.x) / f.x.length_sq(), d.dot(f.y) / f.y.length_sq())
}
pub(crate) fn world(f: &Figure, l: V) -> V {
    f.center + f.x * l.x + f.y * l.y
}
/// The point at `angle` (degrees clockwise from the top) and `r` drawing
/// units from the centre.
pub(crate) fn polar(f: &Figure, angle: f32, r: f32) -> V {
    let a = angle.to_radians();
    let k = r / f.x.length().max(1e-3);
    world(f, vec2(a.sin(), -a.cos()) * k)
}
/// Clockwise angle from the top of a point in the file (screen y down).
fn angle_of(c: V, p: V) -> f32 {
    let d = p - c;
    d.x.atan2(-d.y).to_degrees().rem_euclid(360.)
}

// ------------------------------------------------------------ reading

/// True for elements inside a plasmid map (read with the map).
pub fn inside(n: roxmltree::Node) -> bool {
    n.ancestors().skip(1).any(|a| a.has_tag_name("plasmidmap"))
}
fn text_of(t: roxmltree::Node) -> String {
    let runs: Vec<&str> = t
        .children()
        .filter(|c| c.has_tag_name("s"))
        .flat_map(|s| s.children().filter(|x| x.is_text()).filter_map(|x| x.text()))
        .collect();
    if runs.is_empty() {
        t.children().filter(|x| x.is_text()).filter_map(|x| x.text()).collect::<String>().trim().to_string()
    } else {
        runs.concat()
    }
}
fn read_label(t: roxmltree::Node, f: &Figure, scale: f32, palette: &[[u8; 3]]) -> Option<Label> {
    let text = text_of(t);
    let first = t.children().find(|c| c.has_tag_name("s"));
    let size = first.and_then(|s| number(s, "size")).unwrap_or(12.).clamp(1., 300.) * scale;
    let p = point(t, "p").map(|p| p * scale);
    let bb = t.attribute("BoundingBox").and_then(floats).filter(|v| v.len() == 4);
    let (centre, half) = match (&bb, p) {
        (Some(b), _) => (
            vec2(b[0] + b[2], b[1] + b[3]) * 0.5 * scale,
            vec2((b[2] - b[0]).abs(), (b[3] - b[1]).abs()) * 0.5 * scale,
        ),
        (None, Some(p)) => {
            let half = vec2(text.chars().count() as f32 * size * 0.28, size * 0.5);
            (p - vec2(0., size * 0.35), half)
        }
        (None, None) => return None,
    };
    let anchor = p.map_or(V::ZERO, |p| p - centre);
    let extra = t
        .attributes()
        .filter(|a| !matches!(a.name(), "id" | "p" | "BoundingBox" | "Z" | "BondpaperPageDefinition") && xml_name(a.name()))
        .take(64)
        .map(|a| (a.name().to_string(), a.value().to_string()))
        .collect();
    Some(Label {
        text,
        at: local(f, centre),
        size,
        half,
        anchor,
        rgb: first.and_then(|s| color(s, "color", palette)),
        extra,
        font: first.and_then(|s| crate::fonts::read_table(t.document()).remove(s.attribute("font")?)).filter(|f| crate::kept_runs::sane_name(f)),
    })
}
fn keep(n: roxmltree::Node, skip: &[&str]) -> Vec<(String, String)> {
    // The Individual Definition (R9-5) is read into the figure and written
    // from it.
    n.attributes()
        .filter(|a| !skip.contains(&a.name()) && a.name() != "BondpaperPageDefinition" && xml_name(a.name()))
        .take(64)
        .map(|a| (a.name().to_string(), a.value().to_string()))
        .collect()
}
fn get(extra: &[(String, String)], k: &str) -> Option<f32> {
    extra.iter().find(|e| e.0 == k)?.1.trim().parse::<f32>().ok().filter(|v| v.is_finite())
}

/// Points per unit of a region's `RegionOffset`: ChemDraw stores it in
/// units of 1200/65536 pt, as measured against the region's own drawing frame
/// (`MajorAxisEnd3D` − `Center3D` = ring radius + offset), which holds for
/// every offset ring in the installed samples (R8-V).
pub(crate) const OFFSET_UNIT: f32 = 1200. / 65536.;

/// A figure for a `<plasmidmap>`; `None` when it has no position.
pub fn from_cdxml(n: roxmltree::Node, scale: f32, palette: &[[u8; 3]]) -> Option<Figure> {
    let ring = n.children().find(|c| c.has_tag_name("graphic"));
    let first_region = n.children().find(|c| c.has_tag_name("plasmidregion"));
    let centre = point(n, "p")
        .or_else(|| ring.and_then(|g| point(g, "Center3D")))
        .or_else(|| first_region.and_then(|r| point(r, "Center3D")))?;
    let radius = number(n, "RingRadius")
        .map(|r| r / 65536.)
        .filter(|r| *r >= 0.5)
        .or_else(|| {
            let g = ring.or(first_region)?;
            let c = point(g, "Center3D")?;
            Some((point(g, "MajorAxisEnd3D")? - c).length())
        })
        .filter(|r| *r >= 0.5 && *r < 1e5)
        .unwrap_or(100.);
    let (c, r) = (centre * scale, radius * scale);
    if !c.is_finite() || c.abs().max_elem() >= 1e6 {
        return None;
    }
    let mut pen = Pen::default();
    if let Some(rgb) = color(n, "color", palette).or_else(|| ring.and_then(|g| color(g, "color", palette))) {
        pen.rgb = rgb
    }
    let lw = number(n, "LineWidth").or_else(|| ring.and_then(|g| number(g, "LineWidth"))).unwrap_or(1.);
    pen.width = (lw * scale).clamp(0.25, 16.);
    let mut f = Figure::new(FigureKind::Ellipse, c - V::splat(r), c + V::splat(r), pen);
    f.center = c;
    f.x = vec2(r, 0.);
    f.y = vec2(0., r);
    let bp = n.attribute("NumberBasePairs").and_then(|v| v.trim().parse::<u32>().ok()).filter(|&v| v >= 1);
    let mut map = PlasmidMap {
        base_pairs: bp,
        ring: ring.is_some(),
        extra: keep(n, &["id", "p", "RingRadius", "NumberBasePairs", "BoundingBox", "Z", "color", "LineWidth"]),
        unbounded: !n.has_attribute("BoundingBox"),
        ..Default::default()
    };
    map.title = n.children().find(|c| c.has_tag_name("t")).and_then(|t| read_label(t, &f, scale, palette));
    let to_angle = |bp_value: Option<f32>, p: Option<V>| -> Option<f32> {
        match (bp, bp_value) {
            (Some(total), Some(v)) => Some(v / total as f32 * 360.),
            _ => p.map(|p| angle_of(centre, p)),
        }
    };
    for m in n.children().filter(|c| c.has_tag_name("plasmidmarker")) {
        let curve = m.children().find(|c| c.has_tag_name("curve"));
        let pts = curve.and_then(|c| c.attribute("CurvePoints")).and_then(floats).filter(|v| v.len() >= 4);
        let mut leader = pts.as_ref().map(|v| (vec2(v[0], v[1]) * scale, vec2(v[v.len() - 2], v[v.len() - 1]) * scale));
        // ChemDraw 23 draws the leader as an arrow from the ring (head) to
        // the label (tail).
        let arrow = m.children().find(|c| c.has_tag_name("arrow")).filter(|_| curve.is_none());
        let mut leader_arrow = None;
        if let Some((a, h, t)) = arrow.and_then(|a| Some((a, point(a, "Head3D")?, point(a, "Tail3D")?))) {
            let (h, t) = (h * scale, t * scale);
            leader = Some((h, t));
            let points = ["Center3D", "MajorAxisEnd3D", "MinorAxisEnd3D"]
                .iter()
                .filter_map(|&k| {
                    let v = floats(a.attribute(k)?)?;
                    (v.len() >= 2).then(|| (k.to_string(), local(&f, vec2(v[0], v[1]) * scale), v.get(2).map_or("0".into(), |z| crate::cdxml_doc::num(*z))))
                })
                .collect();
            let bbox = a.attribute("BoundingBox").and_then(floats).filter(|v| v.len() == 4).map(|v| {
                let (p, q) = (vec2(v[0], v[1]) * scale, vec2(v[2], v[3]) * scale);
                [local(&f, p.min(q)), local(&f, p.max(q))]
            });
            leader_arrow = Some(LeaderArrow { points, bbox, read: Some((local(&f, h), local(&f, t))) });
        }
        let curve_or_arrow = curve.or(arrow);
        let Some(angle) = to_angle(number(m, "Value"), leader.map(|l| l.0 / scale)) else {
            continue;
        };
        map.markers.push(Marker {
            angle,
            label: m.children().find(|c| c.has_tag_name("t")).and_then(|t| read_label(t, &f, scale, palette)),
            leader: leader.map(|(a, b)| (local(&f, a), local(&f, b))),
            leader_extra: curve_or_arrow
                .map(|c| keep(c, &["id", "CurvePoints", "Z", "BoundingBox", "Head3D", "Tail3D", "Center3D", "MajorAxisEnd3D", "MinorAxisEnd3D"]))
                .unwrap_or_default(),
            extra: keep(m, &["id", "BoundingBox", "Z"]),
            leader_arrow,
        });
    }
    for g in n.children().filter(|c| c.has_tag_name("plasmidregion")) {
        let (Some(a), Some(b)) = (
            to_angle(number(g, "RegionStart"), point(g, "Head3D")),
            to_angle(number(g, "RegionEnd"), point(g, "Tail3D")),
        ) else {
            continue;
        };
        let w = number(g, "LineWidth").unwrap_or(1.);
        let hundredths = |k: &str, d: f32| number(g, k).map_or(d, |v| v / 100. * w) * scale;
        let mut region = Region {
            start: a,
            sweep: (b - a).rem_euclid(360.),
            rgb: color(g, "color", palette).unwrap_or(pen.rgb),
            head: g.attribute("ArrowheadHead").is_some_and(|h| h != "None" && h != "Unspecified"),
            tail: g.attribute("ArrowheadTail").is_some_and(|h| h != "None" && h != "Unspecified"),
            shaft: hundredths("ArrowShaftSpacing", 6.).max(0.5),
            head_len: hundredths("HeadSize", 6.),
            head_width: hundredths("ArrowheadWidth", 1.5),
            offset: number(g, "RegionOffset").unwrap_or(0.) * OFFSET_UNIT * scale,
            width: (w * scale).clamp(0.25, 16.),
            extra: keep(
                g,
                &["id", "BoundingBox", "color", "Head3D", "Tail3D", "Center3D", "MajorAxisEnd3D", "MinorAxisEnd3D", "Z", "FillType"],
            ),
            ..Default::default()
        };
        let mut p = Pen::default();
        apply_fill(&mut p, fill_type(g));
        region.filled = p.filled;
        region.shade = p.shade;
        crate::kept_geometry::read_region(g, scale, &f, &mut region);
        map.regions.push(region);
    }
    f.bio = Some(Box::new(Bio::Plasmid(map)));
    f.valid().then_some(f)
}

// ------------------------------------------------------------ drawing

/// The closed outline of a region's arc arrow.
pub(crate) fn region_outline(f: &Figure, r: &Region) -> Vec<V> {
    let rad = f.x.length() + r.offset;
    let hw = r.shaft * 0.5;
    let head_deg = (r.head_len / rad.max(1.)).to_degrees().min(r.sweep * 0.5);
    let (mut a0, mut a1) = (r.start, r.start + r.sweep.max(0.1));
    if r.head {
        a0 += head_deg
    }
    if r.tail {
        a1 -= head_deg
    }
    let steps = ((a1 - a0).abs() / 2.).ceil().clamp(2., 360.) as usize;
    let arc = |from: f32, to: f32, radius: f32| -> Vec<V> {
        (0..=steps).map(|i| polar(f, from + (to - from) * i as f32 / steps as f32, radius)).collect()
    };
    let mut out = arc(a0, a1, rad + hw);
    if r.tail {
        out.push(polar(f, a1, rad + hw + r.head_width));
        out.push(polar(f, r.start + r.sweep, rad));
        out.push(polar(f, a1, rad - hw - r.head_width));
    }
    out.extend(arc(a1, a0, rad - hw));
    if r.head {
        out.push(polar(f, a0, rad - hw - r.head_width));
        out.push(polar(f, r.start, rad));
        out.push(polar(f, a0, rad + hw + r.head_width));
    }
    out.push(out[0]);
    out
}
fn ring_path(f: &Figure) -> Vec<V> {
    (0..=120)
        .map(|i| {
            let t = std::f32::consts::TAU * i as f32 / 120.;
            f.center + f.x * t.cos() + f.y * t.sin()
        })
        .collect()
}
fn leader(f: &Figure, m: &Marker) -> (V, V) {
    match m.leader {
        Some((a, b)) => (world(f, a), world(f, b)),
        None => {
            let r = f.x.length();
            (polar(f, m.angle, r), polar(f, m.angle, r + 10. * PT))
        }
    }
}
pub(crate) fn label_box(f: &Figure, l: &Label) -> [V; 4] {
    let c = world(f, l.at);
    let h = l.half;
    [c - h, c + vec2(h.x, -h.y), c + h, c + vec2(-h.x, h.y)]
}
pub fn label_corners(f: &Figure, p: &PlasmidMap) -> Vec<V> {
    let mut v: Vec<V> = p.title.iter().chain(p.markers.iter().filter_map(|m| m.label.as_ref())).flat_map(|l| label_box(f, l)).collect();
    // Region names (R7-6).
    for (c, text, size) in crate::plasmid_edit::region_names(f, p) {
        let h = vec2(text.chars().count() as f32 * size * 0.28, size * 0.5);
        v.extend([c - h, c + h]);
    }
    v
}
pub fn paths(f: &Figure, p: &PlasmidMap) -> Vec<Vec<V>> {
    let mut out = vec![ring_path(f)];
    out.extend(p.regions.iter().map(|r| region_outline(f, r)));
    for m in &p.markers {
        let (a, b) = leader(f, m);
        out.push(vec![a, b]);
        if let Some(l) = &m.label {
            let mut b = label_box(f, l).to_vec();
            b.push(b[0]);
            out.push(b)
        }
    }
    out
}
pub fn marks(f: &Figure, p: &PlasmidMap) -> Vec<Mark> {
    let pen = Pen {
        filled: false,
        closed: false,
        start: crate::figures::Tip::None,
        end: crate::figures::Tip::None,
        doubled: false,
        ..f.pen
    };
    let mut out = vec![];
    if p.ring {
        out.push(Mark::Path(ring_path(f), pen));
    }
    for r in &p.regions {
        let fill = if r.shade == Shade::Flat { blend(r.rgb, [255, 255, 255], 0.35) } else { r.rgb };
        // Line style set in the map (R7-6): dashed or bold outline.
        let line = crate::plasmid_edit::line_style(r);
        out.push(Mark::Path(
            region_outline(f, r),
            Pen {
                rgb: r.rgb,
                width: r.width.max(0.25) * if line == crate::plasmid_edit::LineStyle::Bold { 2.5 } else { 1. },
                filled: r.filled,
                fill,
                opacity: 100,
                shade: r.shade,
                outline: true,
                dashed: line == crate::plasmid_edit::LineStyle::Dashed,
                ..pen
            },
        ))
    }
    for (c, text, size) in crate::plasmid_edit::region_names(f, p) {
        let rgb = f.pen.rgb;
        out.push(Mark::Text(c, text, size, Color32::from_rgb(rgb[0], rgb[1], rgb[2])))
    }
    let thin = Pen { width: (pen.width * 0.8).max(0.25), dashed: false, ..pen };
    let text = |l: &Label| {
        let [r, g, b] = l.rgb.unwrap_or(f.pen.rgb);
        Mark::Text(world(f, l.at), l.text.clone(), l.size, Color32::from_rgb(r, g, b))
    };
    for m in &p.markers {
        let (a, b) = leader(f, m);
        out.push(Mark::Path(vec![a, b], thin));
        if let Some(l) = &m.label {
            out.push(text(l))
        }
    }
    // A title ChemDraw hides (`Visible="no"`) is kept but not drawn (R8-V).
    if let Some(t) = p.title.as_ref().filter(|t| !t.extra.iter().any(|(k, v)| k == "Visible" && v == "no")) {
        out.push(text(t))
    }
    out
}

// ------------------------------------------------------------ writing

fn pt(v: V) -> String {
    format!("{} {}", crate::cdxml_doc::num(v.x), crate::cdxml_doc::num(v.y))
}
fn attrs(extra: &[(String, String)], skip: &[&str]) -> String {
    extra
        .iter()
        .filter(|(k, _)| xml_name(k) && !skip.contains(&k.as_str()))
        .map(|(k, v)| format!(r#" {k}="{}""#, escape(v)))
        .collect()
}
fn label_xml(f: &Figure, l: &Label, next: &mut usize, at: &dyn Fn(V) -> V, k: f32, palette: &mut Vec<[u8; 3]>) -> String {
    let id = *next;
    *next += 1;
    let c = world(f, l.at);
    let color = l.rgb.map_or(String::new(), |rgb| format!(r#" color="{}""#, color_index(palette, rgb)));
    format!(
        r#"<t id="{id}" p="{}" BoundingBox="{}"{}><s font="{}" size="{}"{color}>{}</s></t>"#,
        pt(at(c + l.anchor)),
        bbox(label_box(f, l), at),
        attrs(&l.extra, &[]),
        crate::kept_runs::noted_id(l.font.as_deref()),
        crate::cdxml_doc::num(l.size * k),
        escape(&l.text)
    )
}
pub fn to_xml(f: &Figure, p: &PlasmidMap, next: &mut usize, at: &dyn Fn(V) -> V, k: f32, palette: &mut Vec<[u8; 3]>) -> String {
    let id = *next;
    *next += 1;
    let r = f.x.length();
    let mut x = format!(
        r#"<plasmidmap id="{id}" p="{}" RingRadius="{}""#,
        pt(at(f.center)),
        (r * k * 65536.).round().clamp(0., i32::MAX as f32) as i64,
    );
    if !p.unbounded {
        x += &format!(r#" BoundingBox="{}""#, bbox(crate::bioshapes::extent(f), at))
    }
    if let Some(n) = p.base_pairs {
        x += &format!(r#" NumberBasePairs="{n}""#)
    }
    if (f.pen.width * k - 1.).abs() > 0.05 {
        x += &format!(r#" LineWidth="{}""#, crate::cdxml_doc::num(f.pen.width * k))
    }
    x += &format!(r#" color="{}""#, color_index(palette, f.pen.rgb));
    x += &attrs(&p.extra, &[]);
    x += ">";
    if let Some(t) = &p.title {
        x += &label_xml(f, t, next, at, k, palette)
    }
    let (c, maj, min) = (at(f.center), at(f.center + f.x), at(f.center + f.y));
    let frame = format!(r#" Center3D="{} 0" MajorAxisEnd3D="{} 0" MinorAxisEnd3D="{} 0""#, pt(c), pt(maj), pt(min));
    if p.ring {
        let gid = *next;
        *next += 1;
        x += &format!(
            r#"<graphic id="{gid}" BoundingBox="{} {}" GraphicType="Oval" OvalType="Circle"{frame}/>"#,
            pt(maj),
            pt(c)
        );
    }
    for m in &p.markers {
        let mid = *next;
        *next += 1;
        // R10-3: MarkerAngle and MarkerOffset for the label as drawn.
        x += &format!(r#"<plasmidmarker id="{mid}"{}>"#, attrs(&crate::plasmid_marker::synced(f, m, at), &[]));
        if let Some(l) = &m.label {
            x += &label_xml(f, l, next, at, k, palette)
        }
        if let Some((a, b)) = m.leader {
            let cid = *next;
            *next += 1;
            if let Some(arrow) = &m.leader_arrow {
                // ChemDraw 23's form, as read (R12-2).
                let bbox = match arrow.bbox {
                    Some(bb) if arrow.read == Some((a, b)) => format!(" BoundingBox=\"{} {}\"", pt(at(world(f, bb[0])).min(at(world(f, bb[1])))), pt(at(world(f, bb[0])).max(at(world(f, bb[1]))))),
                    _ => String::new(),
                };
                let more: String = arrow.points.iter().map(|(k, v, z)| format!(r#" {k}="{} {z}""#, pt(at(world(f, *v))))).collect();
                x += &format!(
                    r#"<arrow id="{cid}"{bbox}{} Head3D="{} 0" Tail3D="{} 0"{more}/>"#,
                    attrs(&m.leader_extra, &[]),
                    pt(at(world(f, a))),
                    pt(at(world(f, b)))
                );
            } else {
                let (a, b) = (pt(at(world(f, a))), pt(at(world(f, b))));
                x += &format!(
                    r#"<curve id="{cid}" CurvePoints="{a} {a} {a} {b} {b} {b}"{}/>"#,
                    attrs(&m.leader_extra, &[])
                );
            }
        }
        x += "</plasmidmarker>";
    }
    for g in &p.regions {
        let rid = *next;
        *next += 1;
        let total = p.base_pairs.map(|n| n as f32);
        let mut extra_skip: Vec<&str> = vec![];
        let mut bp = String::new();
        // Base-pair range from the angles when the file did not give it.
        if let Some(n) = total {
            for (key, angle) in [("RegionStart", g.start), ("RegionEnd", g.start + g.sweep)] {
                if get(&g.extra, key).is_none() {
                    bp += &format!(r#" {key}="{}""#, ((angle / 360. * n).round() as i64).rem_euclid(n as i64 + 1));
                    extra_skip.push(key);
                }
            }
        }
        let rad = r + g.offset;
        let pts: Vec<V> = region_outline(f, g);
        // The region's own frame: an offset region's axes reach its own
        // ring (ring radius + offset), as ChemDraw writes them (verify-11).
        let s = if r > 1e-6 { rad / r } else { 1. };
        // ChemDraw's own bounds and axes while the region is unchanged
        // (R12-3).
        let kept = crate::kept_geometry::region_geo(f, g);
        let axis = |v: Option<V>, own: V| match v {
            Some(v) => crate::kept_geometry::point_text(v, f.center, at),
            None => format!("{} 0", pt(at(own))),
        };
        let frame = format!(
            r#" Center3D="{} 0" MajorAxisEnd3D="{}" MinorAxisEnd3D="{}""#,
            pt(c),
            axis(kept.and_then(|k| k.major), f.center + f.x * s),
            axis(kept.and_then(|k| k.minor), f.center + f.y * s)
        );
        let bounds = match kept.and_then(|k| k.bbox) {
            Some(b) => crate::kept_geometry::box_text(b, f.center, at),
            None => bbox(pts, at),
        };
        x += &format!(
            r#"<plasmidregion id="{rid}" BoundingBox="{}" color="{}" FillType="{}"{bp} Head3D="{} 0" Tail3D="{} 0"{frame}{}/>"#,
            bounds,
            color_index(palette, g.rgb),
            fill_name(&Pen { filled: g.filled, shade: g.shade, ..Default::default() }),
            pt(at(polar(f, g.start, rad))),
            pt(at(polar(f, g.start + g.sweep, rad))),
            attrs(&g.extra, &extra_skip)
        );
    }
    x + "</plasmidmap>"
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::model::Doc;

    /// A hand-written map in the shape ChemDraw writes: base-pair caption,
    /// ring, two markers with leaders and three regions.
    pub const MAP: &str = include_str!("../tests/fixtures/chemdraw/plasmid_map.cdxml");

    fn count(xml: &str, tag: &str) -> usize {
        xml.matches(&format!("<{tag} ")).count() + xml.matches(&format!("<{tag}>")).count()
    }
    fn map(d: &Doc) -> &PlasmidMap {
        d.figures.iter().find_map(|f| match f.bio.as_deref() {
            Some(Bio::Plasmid(p)) => Some(p),
            _ => None,
        })
        .unwrap()
    }

    #[test]
    fn plasmid_map_reads_as_one_object() {
        let d = Doc::parse(MAP, "cdxml").unwrap();
        // The page title is a caption; everything inside the map is the map.
        assert_eq!(d.notes.len(), 1);
        assert_eq!(d.figures.len(), 1);
        let p = map(&d);
        assert_eq!(p.base_pairs, Some(2000));
        assert_eq!(p.regions.len(), 3);
        assert_eq!(p.markers.len(), 2);
        assert!(p.ring);
        assert_eq!(p.title.as_ref().unwrap().text, "2000bp");
        // 500 of 2000 bp is a quarter turn clockwise from the top.
        assert!((p.markers[0].angle - 90.).abs() < 1e-3);
        assert!((p.regions[0].start - 18.).abs() < 1e-3 && (p.regions[0].sweep - 54.).abs() < 1e-3);
        assert_eq!(p.regions[0].rgb, [255, 0, 0]);
        assert!(p.regions[0].tail && !p.regions[0].head && p.regions[1].head && p.regions[1].filled);
        let f = &d.figures[0];
        let s = crate::model::L / 30.;
        assert!((f.x.length() - 100. * s).abs() < 1e-3);
        // Drawn: ring, three regions, two leaders, two labels and the title.
        let marks: Vec<Mark> = f.marks().collect();
        assert_eq!(marks.len(), 1 + 3 + 2 + 2 + 1);
        assert!(marks.iter().any(|m| matches!(m, Mark::Text(_, t, _, _) if t == "EcoRI(500)")));
        // The first region's arrow lies in the upper right of the ring.
        let pts = region_outline(f, &p.regions[0]);
        assert!(pts.iter().all(|q| q.x > 200. * s - 1. && q.y < 200. * s), "{pts:?}");
        // The ring is clickable, the inside of the ring is not.
        assert!(f.touches(f.center + f.x));
        assert!(!f.touches(f.center));
    }

    #[test]
    fn plasmid_map_writes_back_the_same_elements() {
        let d = Doc::parse(MAP, "cdxml").unwrap();
        let xml = d.cdxml();
        for (tag, n) in [("plasmidmap", 1), ("plasmidmarker", 2), ("plasmidregion", 3), ("curve", 2), ("t", 4), ("graphic", 1)] {
            assert_eq!(count(&xml, tag), n, "{tag}: {xml}");
        }
        assert!(xml.contains(r#"NumberBasePairs="2000""#) && xml.contains(r#"Name="marker""#) && xml.contains(r#"RegionStart="1000""#));
        assert!(xml.contains("EcoRI(500)") && xml.contains("BamHI(1500)"));
        let back = Doc::parse(&xml, "cdxml").unwrap();
        assert_eq!(back.figures.len(), 1);
        assert_eq!(back.notes.len(), 1);
        let (a, b) = (map(&d), map(&back));
        assert_eq!(a.regions.len(), b.regions.len());
        for (x, y) in a.regions.iter().zip(&b.regions) {
            assert!((x.start - y.start).abs() < 1e-3 && (x.sweep - y.sweep).abs() < 1e-3);
            assert_eq!((x.rgb, x.head, x.tail, x.filled), (y.rgb, y.head, y.tail, y.filled));
            assert!((x.shaft - y.shaft).abs() < 1e-3);
        }
        for (x, y) in a.markers.iter().zip(&b.markers) {
            assert_eq!(x.label.as_ref().map(|l| &l.text), y.label.as_ref().map(|l| &l.text));
            assert!((x.angle - y.angle).abs() < 1e-3);
        }
        // CDX keeps it too.
        let back = Doc::from_cdx(&d.to_cdx().unwrap()).unwrap();
        assert_eq!(map(&back).regions.len(), 3);
        assert_eq!(map(&back).markers.len(), 2);
        assert_eq!(map(&back).base_pairs, Some(2000));
    }

    #[test]
    fn moving_and_recolouring_a_map() {
        let mut d = Doc::parse(MAP, "cdxml").unwrap();
        let before: Vec<Mark> = d.figures[0].marks().collect();
        d.figures[0].map(&|p| p + vec2(40., 10.));
        d.figures[0].pen.rgb = [0, 120, 0];
        let after: Vec<Mark> = d.figures[0].marks().collect();
        // Labels move with the map.
        let label = |m: &[Mark]| {
            m.iter()
                .find_map(|x| match x {
                    Mark::Text(p, t, _, c) if t == "EcoRI(500)" => Some((*p, *c)),
                    _ => None,
                })
                .unwrap()
        };
        assert!((label(&after).0 - label(&before).0 - vec2(40., 10.)).length() < 1e-3);
        assert_eq!(label(&after).1, Color32::from_rgb(0, 120, 0));
        let back = Doc::parse(&d.cdxml(), "cdxml").unwrap();
        assert_eq!(back.figures[0].pen.rgb, [0, 120, 0]);
        let rel = |d: &Doc| d.figures[0].center - d.notes[0].0;
        assert!((rel(&back) - rel(&d)).length() < 0.05);
        // Turning the map turns its regions.
        let mut t = Doc::parse(MAP, "cdxml").unwrap();
        let c = t.figures[0].center;
        t.figures[0].map(&|p| c + emath::Rot2::from_angle(std::f32::consts::FRAC_PI_2) * (p - c));
        let pts = region_outline(&t.figures[0], &map(&t).regions[0]);
        assert!(pts.iter().all(|q| q.y > c.y - 1. && q.x > c.x - 1.), "{pts:?}");
    }

    #[test]
    fn maps_without_base_pairs_use_the_drawn_positions() {
        // A CDX from ChemDraw may carry the map without its base-pair
        // properties: angles then come from the region ends.
        let xml = r#"<CDXML><page id="1"><plasmidmap id="2" p="100 100"><plasmidregion id="3" Head3D="100 0 0" Tail3D="200 100 0" Center3D="100 100 0" MajorAxisEnd3D="200 100 0" MinorAxisEnd3D="100 200 0"/></plasmidmap></page></CDXML>"#;
        let d = Doc::parse(xml, "cdxml").unwrap();
        let p = map(&d);
        assert_eq!(p.base_pairs, None);
        assert!((p.regions[0].start).abs() < 1e-3 && (p.regions[0].sweep - 90.).abs() < 1e-3);
        assert!(!p.ring);
        let back = Doc::parse(&d.cdxml(), "cdxml").unwrap();
        assert!((map(&back).regions[0].sweep - 90.).abs() < 1e-2);
    }
}
