//! Plasmid map authoring (R7-6): new maps, base pairs, and regions and
//! markers added, moved, resized, restyled, recoloured, named and deleted.
//!
//! Positions are base pairs when the map has a base-pair count (and
//! degrees clockwise from the top when it has none). The Plasmid Map tool
//! does everything by dragging:
//!
//! - click empty space: a new map of 2000 bp; drag: a map of that radius;
//! - drag along the ring: a new region from the press to the release point,
//!   its arrow pointing the way of the drag;
//! - click the ring: a marker there, labelled with its position;
//! - drag either end of a region: resize it; drag its middle: move it;
//! - drag a marker's leader: move the marker; drag its label: move the
//!   label (the leader follows).
//!
//! The Plasmid bar (shown while one map is selected) sets the base-pair
//! count, shows or hides it, and lists regions and markers with their
//! positions, names, colours, fills, line styles and arrows. The map's
//! context menu has the same commands for the region or marker clicked.
//!
//! Every edit keeps the ChemDraw attributes of the region or marker in step
//! (`RegionStart`/`RegionEnd`, `Value`, arrowhead sizes, `LineType`), so a
//! map edited here reads the same in ChemDraw. Region names are kept as a
//! Bondpaper attribute (`BondpaperName`).
use crate::{
    bioshapes::{Bio, PT},
    editor::Editor,
    figures::{Figure, FigureKind, Pen, Shade},
    menus::{Act, Item},
    model::Doc,
    plasmid::{label_box, local, polar, world, Label, Marker, PlasmidMap, Region},
    selection::Selection,
};
use eframe::egui::*;
type V = Vec2;

/// Base pairs of a new map.
pub const DEFAULT_BP: u32 = 2000;
/// Ring radius of a map placed with a click.
pub const DEFAULT_RADIUS: f32 = 72. * PT;
/// Colours given to new regions in turn.
pub const REGION_COLORS: [[u8; 3]; 6] = [[214, 60, 50], [40, 110, 200], [40, 150, 70], [225, 140, 0], [140, 70, 180], [0, 150, 160]];
/// Gap between the ring and a marker label.
const LEADER: f32 = 12. * PT;

#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub enum LineStyle {
    #[default]
    Plain,
    Dashed,
    Bold,
}
impl LineStyle {
    pub const ALL: [LineStyle; 3] = [LineStyle::Plain, LineStyle::Dashed, LineStyle::Bold];
    pub fn name(self) -> &'static str {
        match self {
            LineStyle::Plain => "Plain",
            LineStyle::Dashed => "Dashed",
            LineStyle::Bold => "Bold",
        }
    }
}
/// Region fill.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub enum Fill {
    None,
    #[default]
    Filled,
    Shaded,
    Faded,
}
impl Fill {
    pub const ALL: [Fill; 4] = [Fill::None, Fill::Filled, Fill::Shaded, Fill::Faded];
    pub fn name(self) -> &'static str {
        match self {
            Fill::None => "No fill",
            Fill::Filled => "Filled",
            Fill::Shaded => "Shaded",
            Fill::Faded => "Faded",
        }
    }
    pub fn of(r: &Region) -> Fill {
        match (r.filled, r.shade) {
            (false, _) => Fill::None,
            (true, Shade::Flat) => Fill::Filled,
            (true, Shade::Shaded | Shade::Linear) => Fill::Shaded,
            (true, Shade::Faded) => Fill::Faded,
        }
    }
    fn apply(self, r: &mut Region) {
        r.filled = self != Fill::None;
        r.shade = match self {
            Fill::Shaded => Shade::Shaded,
            Fill::Faded => Shade::Faded,
            _ => Shade::Flat,
        };
    }
}

// ------------------------------------------------------------ helpers

fn get<'a>(extra: &'a [(String, String)], k: &str) -> Option<&'a str> {
    extra.iter().find(|e| e.0 == k).map(|e| e.1.as_str())
}
fn set(extra: &mut Vec<(String, String)>, k: &str, v: Option<String>) {
    match (extra.iter().position(|e| e.0 == k), v) {
        (Some(i), Some(v)) => extra[i].1 = v,
        (Some(i), None) => {
            extra.remove(i);
        }
        (None, Some(v)) => extra.push((k.into(), v)),
        (None, None) => {}
    }
}
fn num(v: f32) -> String {
    crate::cdxml_doc::num(v)
}
pub fn line_style(r: &Region) -> LineStyle {
    match get(&r.extra, "LineType") {
        Some(t) if t.contains("Dash") => LineStyle::Dashed,
        Some(t) if t.contains("Bold") => LineStyle::Bold,
        _ => LineStyle::Plain,
    }
}
pub fn region_name(r: &Region) -> &str {
    get(&r.extra, "BondpaperName").unwrap_or("")
}
pub fn map_of(f: &Figure) -> Option<&PlasmidMap> {
    match f.bio.as_deref() {
        Some(Bio::Plasmid(p)) => Some(p),
        _ => None,
    }
}
fn map_mut(f: &mut Figure) -> Option<&mut PlasmidMap> {
    match f.bio.as_deref_mut() {
        Some(Bio::Plasmid(p)) => Some(p),
        _ => None,
    }
}
/// Clockwise angle from the top of `p` in the map's frame, and its
/// distance from the centre in drawing units.
pub fn frame_angle(f: &Figure, p: V) -> (f32, f32) {
    let l = local(f, p);
    (l.x.atan2(-l.y).to_degrees().rem_euclid(360.), l.length() * f.x.length())
}
/// The angle of base-pair position `bp`.
pub fn angle_of(m: &PlasmidMap, bp: f64) -> f32 {
    match m.base_pairs {
        Some(n) => (bp / f64::from(n) * 360.) as f32,
        None => bp as f32,
    }
    .rem_euclid(360.)
}
/// The base-pair position (degrees without a count) of `angle`.
pub fn bp_of(m: &PlasmidMap, angle: f32) -> f64 {
    let a = f64::from(angle.rem_euclid(360.));
    match m.base_pairs {
        Some(n) => (a / 360. * f64::from(n)).round() % f64::from(n),
        None => a.round() % 360.,
    }
}
/// Start and end positions of a region.
pub fn region_bp(m: &PlasmidMap, r: &Region) -> (f64, f64) {
    let total = m.base_pairs.map_or(360., f64::from);
    let s = bp_of(m, r.start);
    let mut e = (s + f64::from(r.sweep) / 360. * total).round();
    if e > total {
        e -= total
    }
    (s, e)
}
/// Signed shortest turn from `a` to `b` (degrees, −180…180).
fn turn(a: f32, b: f32) -> f32 {
    let d = (b - a).rem_euclid(360.);
    if d > 180. {
        d - 360.
    } else {
        d
    }
}
/// Region names and where they are drawn: (centre, text, size).
pub fn region_names(f: &Figure, p: &PlasmidMap) -> Vec<(V, String, f32)> {
    let r = f.x.length();
    p.regions
        .iter()
        .filter(|g| !region_name(g).is_empty())
        .map(|g| {
            let size = 10. * PT;
            let out = r + g.offset + g.shaft * 0.5 + g.head_width + size;
            let c = polar(f, g.start + g.sweep * 0.5, out);
            let text = region_name(g).to_string();
            // Push the text outward by half its width on the sides.
            let dir = (c - f.center).normalized();
            let half = text.chars().count() as f32 * size * 0.28;
            (c + vec2(dir.x * half, 0.), text, size)
        })
        .collect()
}

// ------------------------------------------------------------ keeping ChemDraw attributes in step

/// Writes the region's geometry into its ChemDraw attributes. `k` is CDXML
/// points per drawing unit.
pub fn sync_region(m_total: Option<u32>, r: &mut Region, k: f32) {
    let w = r.width.max(1e-3);
    if let Some(n) = m_total {
        let total = f64::from(n);
        let s = (f64::from(r.start) / 360. * total).round() % total;
        let mut e = (s + f64::from(r.sweep) / 360. * total).round();
        if e > total {
            e -= total
        }
        set(&mut r.extra, "RegionStart", Some(format!("{s}")));
        set(&mut r.extra, "RegionEnd", Some(format!("{e}")));
    }
    if get(&r.extra, "AngularSize").is_some() {
        set(&mut r.extra, "AngularSize", Some(num(r.sweep)));
    }
    let arrow = |on: bool, old: Option<&str>| -> Option<String> {
        on.then(|| old.filter(|v| *v != "None" && *v != "Unspecified").unwrap_or("Full").to_string())
    };
    let head = arrow(r.head, get(&r.extra, "ArrowheadHead"));
    let tail = arrow(r.tail, get(&r.extra, "ArrowheadTail"));
    set(&mut r.extra, "ArrowheadHead", head);
    set(&mut r.extra, "ArrowheadTail", tail);
    set(&mut r.extra, "ArrowShaftSpacing", Some(num((r.shaft / w * 100.).round())));
    set(&mut r.extra, "HeadSize", Some(num((r.head_len / w * 100.).round())));
    set(&mut r.extra, "ArrowheadWidth", Some(num((r.head_width / w * 100.).round())));
    set(&mut r.extra, "RegionOffset", Some(num((r.offset * k / crate::plasmid::OFFSET_UNIT).round())));
    let lw = r.width * k;
    let keep = (lw - 1.).abs() > 0.01 || get(&r.extra, "LineWidth").is_some();
    set(&mut r.extra, "LineWidth", keep.then(|| num(lw)));
}
fn sync_marker(total: Option<u32>, mk: &mut Marker) {
    if let Some(n) = total {
        let v = (f64::from(mk.angle) / 360. * f64::from(n)).round() % f64::from(n);
        set(&mut mk.extra, "Value", Some(format!("{v}")));
    }
}
/// Brings every region and marker attribute in step with the drawing.
pub fn sync(f: &mut Figure, k: f32) {
    if let Some(m) = map_mut(f) {
        let n = m.base_pairs;
        for r in &mut m.regions {
            sync_region(n, r, k)
        }
        for mk in &mut m.markers {
            sync_marker(n, mk)
        }
    }
}

// ------------------------------------------------------------ editing

fn label(text: &str, size: f32) -> Label {
    Label {
        text: text.into(),
        at: V::ZERO,
        size,
        half: vec2(text.chars().count() as f32 * size * 0.28 + 1., size * 0.5),
        anchor: vec2(0., size * 0.35),
        rgb: None,
        extra: vec![("Justification".into(), "Center".into())],
    }
}
fn bp_text(n: u32) -> String {
    format!("{n} bp")
}
/// A new map of `bp` base pairs centred at `c`.
pub fn new_map(c: V, radius: f32, bp: u32, pen: Pen) -> Figure {
    let r = radius.clamp(10. * PT, 2000. * PT);
    let pen = Pen {
        closed: false,
        filled: false,
        start: crate::figures::Tip::None,
        end: crate::figures::Tip::None,
        ..pen
    };
    let mut f = Figure::new(FigureKind::Ellipse, c - V::splat(r), c + V::splat(r), pen);
    f.center = c;
    f.x = vec2(r, 0.);
    f.y = vec2(0., r);
    f.bio = Some(Box::new(Bio::Plasmid(PlasmidMap {
        base_pairs: Some(bp.max(1)),
        title: Some(label(&bp_text(bp.max(1)), 12. * PT)),
        ring: true,
        ..Default::default()
    })));
    f
}
/// Changes the base-pair count; regions and markers keep their base-pair
/// positions. A shorter plasmid loses the regions and markers that start
/// past its end, and regions running past the end are cut there. A title
/// that showed the old count shows the new one.
pub fn set_base_pairs(f: &mut Figure, n: u32, k: f32) {
    let Some(m) = map_mut(f) else { return };
    let n = n.clamp(1, 1_000_000_000);
    let old = m.base_pairs;
    let total_old = old.map_or(360., f64::from);
    let total = f64::from(n);
    let bp = |a: f32| (f64::from(a) / 360. * total_old).round();
    let to_new = |b: f64| (b / total * 360.) as f32;
    m.regions.retain(|r| bp(r.start) < total);
    for r in &mut m.regions {
        let (s, len) = (bp(r.start), bp(r.sweep));
        let e = (s + len).min(total);
        r.start = to_new(s);
        r.sweep = to_new(e - s).clamp(0.5, 360.);
    }
    m.markers.retain(|mk| bp(mk.angle) < total);
    for mk in &mut m.markers {
        mk.angle = to_new(bp(mk.angle))
    }
    if let Some(t) = &mut m.title {
        if let Some(o) = old {
            let digits = o.to_string();
            if t.text.trim_start().starts_with(&digits) && t.text.to_lowercase().contains("bp") {
                t.text = t.text.replacen(&digits, &n.to_string(), 1);
                t.half.x = t.text.chars().count() as f32 * t.size * 0.28 + 1.;
            }
        }
    }
    m.base_pairs = Some(n);
    // Markers moved: their leaders and labels follow.
    let count = map_of(f).map_or(0, |m| m.markers.len());
    for i in 0..count {
        let a = map_of(f).map_or(0., |m| m.markers[i].angle);
        place_marker(f, i, a);
    }
    sync(f, k);
}
/// Shows the base-pair count in the middle of the ring, or hides it.
pub fn show_base_pairs(f: &mut Figure, show: bool) {
    let Some(m) = map_mut(f) else { return };
    if show && m.title.is_none() {
        let n = m.base_pairs.unwrap_or(DEFAULT_BP);
        m.title = Some(label(&bp_text(n), 12. * PT));
    } else if !show {
        m.title = None
    }
}
/// Adds a region between two positions; its index.
pub fn add_region(f: &mut Figure, start: f64, end: f64, k: f32) -> Option<usize> {
    let width = f.pen.width;
    let m = map_mut(f)?;
    if m.regions.len() >= 1000 {
        return None;
    }
    let a0 = angle_of(m, start);
    let sweep = (angle_of(m, end) - a0).rem_euclid(360.);
    if sweep < 0.5 {
        return None;
    }
    let rgb = REGION_COLORS[m.regions.len() % REGION_COLORS.len()];
    m.regions.push(Region {
        start: a0,
        sweep,
        rgb,
        filled: true,
        shade: Shade::Flat,
        head: false,
        tail: true,
        shaft: 8. * PT,
        head_len: 10. * PT,
        head_width: 2.5 * PT,
        offset: 0.,
        width: width.max(0.25),
        extra: vec![],
    });
    let i = m.regions.len() - 1;
    let n = m.base_pairs;
    sync_region(n, &mut m.regions[i], k);
    Some(i)
}
/// Sets the start and end positions of region `i`.
pub fn set_region(f: &mut Figure, i: usize, start: f64, end: f64, k: f32) -> bool {
    let Some(m) = map_mut(f) else { return false };
    let (a0, a1) = (angle_of(m, start), angle_of(m, end));
    let sweep = (a1 - a0).rem_euclid(360.);
    let n = m.base_pairs;
    let Some(r) = m.regions.get_mut(i) else { return false };
    if sweep < 0.5 {
        return false;
    }
    r.start = a0;
    r.sweep = sweep;
    sync_region(n, r, k);
    true
}
/// Turns region `i` by `deg` degrees clockwise.
pub fn rotate_region(f: &mut Figure, i: usize, deg: f32, k: f32) {
    let Some(m) = map_mut(f) else { return };
    let n = m.base_pairs;
    if let Some(r) = m.regions.get_mut(i) {
        // Whole base pairs.
        let a = r.start + deg;
        r.start = match n {
            Some(n) => ((f64::from(a) / 360. * f64::from(n)).round() / f64::from(n) * 360.) as f32,
            None => a.round(),
        }
        .rem_euclid(360.);
        sync_region(n, r, k)
    }
}
/// Moves the start (or end) of region `i` to `angle`, keeping the other end.
pub fn resize_region(f: &mut Figure, i: usize, start: bool, angle: f32, k: f32) {
    let Some(m) = map_mut(f) else { return };
    let snap = bp_of(m, angle);
    let angle = angle_of(m, snap);
    let n = m.base_pairs;
    let Some(r) = m.regions.get_mut(i) else { return };
    let end = r.start + r.sweep;
    let (s, e) = if start { (angle, end) } else { (r.start, angle) };
    let sweep = (e - s).rem_euclid(360.);
    if sweep < 0.5 {
        return;
    }
    r.start = s.rem_euclid(360.);
    r.sweep = sweep;
    sync_region(n, r, k)
}
pub fn delete_region(f: &mut Figure, i: usize) {
    if let Some(m) = map_mut(f) {
        if i < m.regions.len() {
            m.regions.remove(i);
        }
    }
}
pub fn set_line(f: &mut Figure, i: usize, s: LineStyle) {
    if let Some(r) = map_mut(f).and_then(|m| m.regions.get_mut(i)) {
        set(
            &mut r.extra,
            "LineType",
            match s {
                LineStyle::Plain => None,
                LineStyle::Dashed => Some("Dashed".into()),
                LineStyle::Bold => Some("Bold".into()),
            },
        );
    }
}
pub fn set_fill(f: &mut Figure, i: usize, fill: Fill) {
    if let Some(r) = map_mut(f).and_then(|m| m.regions.get_mut(i)) {
        fill.apply(r)
    }
}
/// Toggles the arrowhead at the start (or end) of region `i`.
pub fn toggle_arrow(f: &mut Figure, i: usize, start: bool, k: f32) {
    let Some(m) = map_mut(f) else { return };
    let n = m.base_pairs;
    if let Some(r) = m.regions.get_mut(i) {
        if start {
            r.head = !r.head
        } else {
            r.tail = !r.tail
        }
        sync_region(n, r, k)
    }
}
pub fn set_region_name(f: &mut Figure, i: usize, name: &str) {
    if let Some(r) = map_mut(f).and_then(|m| m.regions.get_mut(i)) {
        let name: String = name.chars().take(200).collect();
        set(&mut r.extra, "BondpaperName", (!name.is_empty()).then_some(name));
    }
}
/// Puts marker `i` at `angle` with its leader and label at the default
/// distance outside the ring.
fn place_marker(f: &mut Figure, i: usize, angle: f32) {
    let r = f.x.length();
    let a = polar(f, angle, r);
    let b = polar(f, angle, r + LEADER);
    let dir = (b - a).normalized();
    let (la, lb) = (local(f, a), local(f, b));
    let half = map_of(f).and_then(|m| m.markers.get(i)?.label.as_ref().map(|l| l.half)).unwrap_or(V::ZERO);
    let c = b + vec2(dir.x * (half.x + 2. * PT), dir.y * (half.y + 2. * PT));
    let lc = local(f, c);
    let Some(m) = map_mut(f) else { return };
    let Some(mk) = m.markers.get_mut(i) else { return };
    mk.angle = angle.rem_euclid(360.);
    mk.leader = Some((la, lb));
    if let Some(l) = &mut mk.label {
        l.at = lc
    }
    // R9-X: ChemDraw's leader length; 0 is a radial leader.
    set(&mut mk.extra, "MarkerOffset", Some(marker_offset(LEADER, r).to_string()));
    set(&mut mk.extra, "MarkerAngle", Some("0".into()));
}
/// ChemDraw `MarkerOffset` of a leader `len` long on a ring of radius `r`
/// (16.16 fixed point, in twentieths of the radius; checked against the
/// installed plasmid templates to within 2.5 %).
pub fn marker_offset(len: f32, r: f32) -> i64 {
    if r <= 0. || !len.is_finite() {
        return 0;
    }
    (len / r / 20. * 65536.).round().clamp(0., 1e9) as i64
}
/// Adds a marker at position `bp` labelled `text`; its index.
pub fn add_marker(f: &mut Figure, bp: f64, text: &str, k: f32) -> Option<usize> {
    let m = map_mut(f)?;
    if m.markers.len() >= 1000 {
        return None;
    }
    let angle = angle_of(m, bp);
    let text: String = text.chars().take(200).collect();
    m.markers.push(Marker {
        angle,
        label: (!text.is_empty()).then(|| label(&text, 10. * PT)),
        leader: None,
        leader_extra: vec![],
        extra: vec![("TagType".into(), "Long".into()), ("Name".into(), "marker".into())],
    });
    let i = m.markers.len() - 1;
    place_marker(f, i, angle);
    sync(f, k);
    Some(i)
}
/// Moves marker `i` to `angle` (snapped to a whole base pair).
pub fn move_marker(f: &mut Figure, i: usize, angle: f32, k: f32) {
    let Some(m) = map_of(f) else { return };
    let a = angle_of(m, bp_of(m, angle));
    place_marker(f, i, a);
    sync(f, k)
}
/// Moves the label of marker `i` by `delta`; the leader ends at the label.
pub fn move_marker_label(f: &mut Figure, i: usize, delta: V) {
    let r = f.x.length();
    let Some(mk) = map_of(f).and_then(|m| m.markers.get(i)).cloned() else { return };
    let Some(l) = &mk.label else { return };
    let c = world(f, l.at) + delta;
    let ring = polar(f, mk.angle, r);
    let end = ring.clamp(c - l.half, c + l.half);
    let (lc, la, lb) = (local(f, c), local(f, ring), local(f, end));
    if let Some(mk) = map_mut(f).and_then(|m| m.markers.get_mut(i)) {
        if let Some(l) = &mut mk.label {
            l.at = lc
        }
        mk.leader = Some((la, lb));
        // R9-X: ChemDraw's leader length follows the moved label.
        set(&mut mk.extra, "MarkerOffset", Some(marker_offset((end - ring).length(), r).to_string()));
    }
}
pub fn set_marker_text(f: &mut Figure, i: usize, text: &str) {
    let text: String = text.chars().take(200).collect();
    if let Some(mk) = map_mut(f).and_then(|m| m.markers.get_mut(i)) {
        match &mut mk.label {
            Some(l) if !text.is_empty() => {
                l.half.x = text.chars().count() as f32 * l.size * 0.28 + 1.;
                l.text = text;
            }
            Some(_) => mk.label = None,
            None if !text.is_empty() => {
                mk.label = Some(label(&text, 10. * PT));
                let a = mk.angle;
                place_marker(f, i, a)
            }
            None => {}
        }
    }
}
pub fn delete_marker(f: &mut Figure, i: usize) {
    if let Some(m) = map_mut(f) {
        if i < m.markers.len() {
            m.markers.remove(i);
        }
    }
}

// ------------------------------------------------------------ hit testing

/// Which end of a region.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Grip {
    Start,
    End,
    Body,
}
/// Part of a map under a point.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Part {
    Region(usize, Grip),
    Marker(usize),
    MarkerLabel(usize),
    Ring,
    Inside,
}
/// The part of map `f` at `p`; `tol` in drawing units.
pub fn part_at(f: &Figure, m: &PlasmidMap, p: V, tol: f32) -> Option<Part> {
    for (i, mk) in m.markers.iter().enumerate().rev() {
        if let Some(l) = &mk.label {
            let b = label_box(f, l);
            let (lo, hi) = (b[0].min(b[2]) - V::splat(tol), b[0].max(b[2]) + V::splat(tol));
            if p.x >= lo.x && p.x <= hi.x && p.y >= lo.y && p.y <= hi.y {
                return Some(Part::MarkerLabel(i));
            }
        }
    }
    let r = f.x.length();
    let (a, dist) = frame_angle(f, p);
    let arc = |deg: f32| deg.abs().to_radians() * r;
    for (i, g) in m.regions.iter().enumerate().rev() {
        let band = g.shaft * 0.5 + g.head_width + tol;
        if (dist - (r + g.offset)).abs() > band {
            continue;
        }
        let from_start = (a - g.start).rem_euclid(360.);
        let to_end = turn(a, g.start + g.sweep);
        let grip = (6. * PT).max(tol);
        if arc(turn(g.start, a)) <= grip {
            return Some(Part::Region(i, Grip::Start));
        }
        if arc(to_end) <= grip {
            return Some(Part::Region(i, Grip::End));
        }
        if from_start <= g.sweep {
            return Some(Part::Region(i, Grip::Body));
        }
    }
    for (i, mk) in m.markers.iter().enumerate().rev() {
        if arc(turn(mk.angle, a)) <= tol.max(3. * PT) && dist >= r - tol && dist <= r + LEADER + tol {
            return Some(Part::Marker(i));
        }
    }
    if (dist - r).abs() <= tol.max(8. * PT) {
        return Some(Part::Ring);
    }
    (dist < r).then_some(Part::Inside)
}
/// The topmost map with a part at `p`.
pub fn find(d: &Doc, p: V, tol: f32) -> Option<(usize, Part)> {
    (0..d.figures.len()).rev().find_map(|i| {
        let f = &d.figures[i];
        part_at(f, map_of(f)?, p, tol).map(|t| (i, t))
    })
}

// ------------------------------------------------------------ the tool

/// Plasmid Map tool gesture from `p` to `q` (see the module notes).
pub fn gesture(d: &mut Doc, ids: &mut Selection, p: V, q: V, pen: Pen, zoom: f32) {
    let k = d.style.scale;
    let z = zoom.max(0.05);
    let tol = 6. / z;
    let click = (q - p).length() * z < 4.;
    let Some((i, part)) = find(d, p, tol) else {
        let r = if click { DEFAULT_RADIUS } else { (q - p).length().max(20. * PT) };
        d.figures.push(new_map(p, r, DEFAULT_BP, pen));
        ids.figures = vec![d.figures.len() - 1];
        return;
    };
    ids.figures = vec![i];
    let f = &mut d.figures[i];
    let (ap, aq) = (frame_angle(f, p).0, frame_angle(f, q).0);
    match part {
        Part::MarkerLabel(m) if !click => move_marker_label(f, m, q - p),
        Part::Marker(m) if !click => move_marker(f, m, aq, k),
        Part::Region(r, Grip::Start) if !click => resize_region(f, r, true, aq, k),
        Part::Region(r, Grip::End) if !click => resize_region(f, r, false, aq, k),
        Part::Region(r, Grip::Body) if !click => rotate_region(f, r, turn(ap, aq), k),
        Part::Ring if click => {
            let Some(m) = map_of(f) else { return };
            let bp = bp_of(m, ap);
            let text = format!("{bp}");
            add_marker(f, bp, &text, k);
        }
        Part::Ring => {
            let Some(m) = map_of(f) else { return };
            let delta = turn(ap, aq);
            if delta.abs() < 1. {
                return;
            }
            let (s, e, back) = if delta > 0. { (ap, aq, false) } else { (aq, ap, true) };
            let (s, e) = (bp_of(m, s), bp_of(m, e));
            if let Some(r) = add_region(f, s, e, k) {
                if back {
                    if let Some(g) = map_mut(f).and_then(|m| m.regions.get_mut(r)) {
                        g.head = true;
                        g.tail = false;
                    }
                    sync(f, k)
                }
            }
        }
        _ => {}
    }
}

// ------------------------------------------------------------ the Plasmid bar

/// Sections of the Plasmid bar a context command opens.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Section {
    BasePairs,
    Regions,
    Markers,
}
fn open_id(s: Section) -> Id {
    Id::new(("plasmid_open", s as u8))
}
/// The selected plasmid map, when exactly one figure is selected.
pub fn selected(e: &Editor) -> Option<usize> {
    match e.selection.figures[..] {
        [i] if e.doc.figures.get(i).and_then(map_of).is_some() => Some(i),
        _ => None,
    }
}
fn bp_drag(v: &mut f64, total: Option<u32>) -> DragValue<'_> {
    let max = total.map_or(359., f64::from);
    DragValue::new(v).range(0.0..=max).speed(1.).max_decimals(0).suffix(if total.is_some() { " bp" } else { "°" })
}
/// The Plasmid bar.
pub fn options_ui(e: &mut Editor, ui: &mut Ui) {
    let Some(i) = selected(e) else { return };
    let k = e.doc.style.scale;
    let mut d = e.doc.clone();
    let f = &mut d.figures[i];
    let Some(m) = map_of(f).cloned() else { return };
    ui.separator();
    let open = |ui: &mut Ui, s: Section| -> Option<bool> { ui.data_mut(|d| d.remove_temp::<bool>(open_id(s))) };
    ui.horizontal_wrapped(|ui| {
        ui.strong("Plasmid map");
        let mut n = m.base_pairs.unwrap_or(DEFAULT_BP);
        let focus = open(ui, Section::BasePairs).is_some();
        let r = ui.add(DragValue::new(&mut n).range(1..=1_000_000_000).speed(10.).suffix(" bp").prefix("Base pairs "));
        if focus {
            r.request_focus()
        }
        if r.changed() || (m.base_pairs.is_none() && r.lost_focus()) {
            set_base_pairs(f, n, k)
        }
        let mut shown = m.title.is_some();
        if ui.checkbox(&mut shown, "Show base pairs").changed() {
            show_base_pairs(f, shown)
        }
        ui.label("Plasmid Map tool: drag along the ring for a region, click it for a marker");
    });
    let total = m.base_pairs;
    CollapsingHeader::new(format!("Regions ({})", m.regions.len()))
        .id_salt("plasmid_regions")
        .open(open(ui, Section::Regions))
        .show(ui, |ui| {
            let mut remove = None;
            Grid::new("plasmid_region_grid").num_columns(8).spacing([8., 2.]).show(ui, |ui| {
                for (k_r, g) in m.regions.iter().enumerate() {
                    let mut name = region_name(g).to_string();
                    if ui.add(TextEdit::singleline(&mut name).desired_width(80.).char_limit(200).hint_text("name")).changed() {
                        set_region_name(f, k_r, &name)
                    }
                    let (mut s, mut en) = region_bp(&m, g);
                    let a = ui.add(bp_drag(&mut s, total).prefix("from "));
                    let b = ui.add(bp_drag(&mut en, total).prefix("to "));
                    if a.changed() || b.changed() {
                        set_region(f, k_r, s, en, k);
                    }
                    let mut rgb = g.rgb;
                    if ui.color_edit_button_srgb(&mut rgb).changed() {
                        if let Some(r) = map_mut(f).and_then(|m| m.regions.get_mut(k_r)) {
                            r.rgb = rgb
                        }
                    }
                    let fill = Fill::of(g);
                    ComboBox::from_id_salt(("plasmid_fill", k_r)).selected_text(fill.name()).width(80.).show_ui(ui, |ui| {
                        for x in Fill::ALL {
                            if ui.selectable_label(x == fill, x.name()).clicked() {
                                set_fill(f, k_r, x)
                            }
                        }
                    });
                    let line = line_style(g);
                    ComboBox::from_id_salt(("plasmid_line", k_r)).selected_text(line.name()).width(70.).show_ui(ui, |ui| {
                        for x in LineStyle::ALL {
                            if ui.selectable_label(x == line, x.name()).clicked() {
                                set_line(f, k_r, x)
                            }
                        }
                    });
                    ui.horizontal(|ui| {
                        let mut h = g.head;
                        if ui.checkbox(&mut h, "start arrow").changed() {
                            toggle_arrow(f, k_r, true, k)
                        }
                        let mut t = g.tail;
                        if ui.checkbox(&mut t, "end arrow").changed() {
                            toggle_arrow(f, k_r, false, k)
                        }
                    });
                    if ui.small_button("Delete").clicked() {
                        remove = Some(k_r)
                    }
                    ui.end_row();
                }
            });
            if let Some(r) = remove {
                delete_region(f, r)
            }
            ui.horizontal(|ui| {
                let id = Id::new("plasmid_new_region");
                let quarter = total.map_or(90., |n| (f64::from(n) / 4.).round());
                let mut v: [f64; 2] = ui.data(|m| m.get_temp(id)).unwrap_or([0., quarter]);
                ui.add(bp_drag(&mut v[0], total).prefix("New region from "));
                ui.add(bp_drag(&mut v[1], total).prefix("to "));
                ui.data_mut(|m| m.insert_temp(id, v));
                if ui.button("Add region").clicked() {
                    add_region(f, v[0], v[1], k);
                }
            });
        });
    CollapsingHeader::new(format!("Markers ({})", m.markers.len()))
        .id_salt("plasmid_markers")
        .open(open(ui, Section::Markers))
        .show(ui, |ui| {
            let mut remove = None;
            Grid::new("plasmid_marker_grid").num_columns(4).spacing([8., 2.]).show(ui, |ui| {
                for (k_m, mk) in m.markers.iter().enumerate() {
                    let mut text = mk.label.as_ref().map(|l| l.text.clone()).unwrap_or_default();
                    if ui.add(TextEdit::singleline(&mut text).desired_width(110.).char_limit(200).hint_text("label")).changed() {
                        set_marker_text(f, k_m, &text)
                    }
                    let mut bp = bp_of(&m, mk.angle);
                    if ui.add(bp_drag(&mut bp, total).prefix("at ")).changed() {
                        let a = angle_of(&m, bp);
                        move_marker(f, k_m, a, k)
                    }
                    let mut rgb = mk.label.as_ref().and_then(|l| l.rgb).unwrap_or(f.pen.rgb);
                    if ui.color_edit_button_srgb(&mut rgb).changed() {
                        if let Some(l) = map_mut(f).and_then(|m| m.markers.get_mut(k_m)).and_then(|mk| mk.label.as_mut()) {
                            l.rgb = Some(rgb)
                        }
                    }
                    if ui.small_button("Delete").clicked() {
                        remove = Some(k_m)
                    }
                    ui.end_row();
                }
            });
            if let Some(r) = remove {
                delete_marker(f, r)
            }
            ui.horizontal(|ui| {
                let id = Id::new("plasmid_new_marker");
                let mut v: (f64, String) = ui.data(|m| m.get_temp(id)).unwrap_or((0., String::new()));
                ui.add(bp_drag(&mut v.0, total).prefix("New marker at "));
                ui.add(TextEdit::singleline(&mut v.1).desired_width(90.).char_limit(200).hint_text("label"));
                if ui.button("Add marker").clicked() {
                    let text = if v.1.is_empty() { format!("{}", v.0) } else { v.1.clone() };
                    add_marker(f, v.0, &text, k);
                }
                ui.data_mut(|m| m.insert_temp(id, v));
            });
        });
    if d != e.doc && d.figures[i].valid() {
        e.cmds.action = Some("Plasmid Map".into());
        e.change(d)
    }
}

// ------------------------------------------------------------ context menu

/// Plasmid map context actions: (figure, …).
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum PAct {
    ShowBasePairs(usize),
    Open(usize, Section),
    DeleteRegion(usize, usize),
    RegionLine(usize, usize, LineStyle),
    RegionArrow(usize, usize, bool),
    RegionFill(usize, usize, Fill),
    DeleteMarker(usize, usize),
}
fn item(text: &str, a: PAct, on: Option<bool>) -> Item {
    Item::Act { text: text.into(), act: Act::Plasmid(a), on, enabled: true }
}
/// Items for a right-click on a plasmid map at `p`.
pub fn context_extras(e: &Editor, t: crate::context_menu::Target, p: V, v: &mut Vec<Item>) {
    let crate::context_menu::Target::Figure(i) = t else { return };
    let Some(f) = e.doc.figures.get(i) else { return };
    let Some(m) = map_of(f) else { return };
    let mut items = vec![
        item("Set Base Pairs…", PAct::Open(i, Section::BasePairs), None),
        item("Show Base Pairs", PAct::ShowBasePairs(i), Some(m.title.is_some())),
        item("Regions…", PAct::Open(i, Section::Regions), None),
        item("Markers…", PAct::Open(i, Section::Markers), None),
    ];
    match part_at(f, m, p, 6. / e.zoom.max(0.05)) {
        Some(Part::Region(r, _)) => {
            let g = &m.regions[r];
            items.push(Item::Sep);
            let line = line_style(g);
            items.push(Item::Sub("Region Line", LineStyle::ALL.iter().map(|&s| item(s.name(), PAct::RegionLine(i, r, s), Some(s == line))).collect(), true));
            items.push(item("Arrow at Start", PAct::RegionArrow(i, r, true), Some(g.head)));
            items.push(item("Arrow at End", PAct::RegionArrow(i, r, false), Some(g.tail)));
            let fill = Fill::of(g);
            items.push(Item::Sub("Region Fill", Fill::ALL.iter().map(|&x| item(x.name(), PAct::RegionFill(i, r, x), Some(x == fill))).collect(), true));
            items.push(item("Delete Region", PAct::DeleteRegion(i, r), None));
        }
        Some(Part::Marker(k)) | Some(Part::MarkerLabel(k)) => {
            items.push(Item::Sep);
            items.push(item("Delete Marker", PAct::DeleteMarker(i, k), None));
        }
        _ => {}
    }
    // In front of the generic figure items.
    items.push(Item::Sep);
    v.splice(0..0, items);
}
impl Editor {
    pub fn plasmid_act(&mut self, a: PAct, ctx: &Context) {
        let k = self.doc.style.scale;
        let mut d = self.doc.clone();
        let (fi, name) = match a {
            PAct::Open(i, s) => {
                self.selection = Selection { figures: vec![i], ..Default::default() };
                ctx.data_mut(|m| m.insert_temp(open_id(s), true));
                return;
            }
            PAct::ShowBasePairs(i) => {
                let shown = d.figures.get(i).and_then(map_of).is_some_and(|m| m.title.is_some());
                if let Some(f) = d.figures.get_mut(i) {
                    show_base_pairs(f, !shown)
                }
                (i, "Show Base Pairs")
            }
            PAct::DeleteRegion(i, r) => {
                if let Some(f) = d.figures.get_mut(i) {
                    delete_region(f, r)
                }
                (i, "Delete Region")
            }
            PAct::RegionLine(i, r, s) => {
                if let Some(f) = d.figures.get_mut(i) {
                    set_line(f, r, s)
                }
                (i, "Region Line")
            }
            PAct::RegionArrow(i, r, start) => {
                if let Some(f) = d.figures.get_mut(i) {
                    toggle_arrow(f, r, start, k)
                }
                (i, "Region Arrow")
            }
            PAct::RegionFill(i, r, x) => {
                if let Some(f) = d.figures.get_mut(i) {
                    set_fill(f, r, x)
                }
                (i, "Region Fill")
            }
            PAct::DeleteMarker(i, m) => {
                if let Some(f) = d.figures.get_mut(i) {
                    delete_marker(f, m)
                }
                (i, "Delete Marker")
            }
        };
        if d != self.doc && d.figures.get(fi).is_some_and(|f| f.valid()) {
            self.cmds.action = Some(name.into());
            self.change(d)
        }
    }
}
