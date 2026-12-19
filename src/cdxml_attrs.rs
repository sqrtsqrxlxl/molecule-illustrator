//! ChemDraw display attributes (R7-1): what an exchanged document looks
//! like, read from and written to CDXML (and through it CDX).
//!
//! - Show Stereochemistry: `ShowAtomStereo` / `ShowBondStereo` on the
//!   document, `<n>` and `<b>`, and the `stereo` object tags ⇄
//!   `Atom::stereo_shown` / `BondMeta::stereo_shown`.
//! - Atom label alignment: `LabelAlignment` (and `LabelJustification`) on a
//!   node's `<t>` ⇄ `AtomText::align`, including Stacked Below; the document
//!   default from `CDXML.LabelJustification`.
//! - Rotation: `RotationAngle` (degrees × 65536, clockwise on screen) ⇄
//!   `Atom::label_angle` and the caption angle `captions::Format::angle`.
//! - Arrowheads: exact `HeadSize`, `ArrowheadCenterSize`, `ArrowheadWidth`
//!   (hundredths of the line width) and the arrow's own `LineWidth`.
//! - Atom maps: `ReactionStepAtomMap` (pairs of node ids) on reaction steps,
//!   plus `ReactionStepPlusses`.
//! - Document flags: carbon labels, hidden implicit hydrogens, page tiling
//!   (`WidthPages`/`HeightPages`), `PrintMargins` and the reaction
//!   autonumber settings.
//! - Linked captions: `<chemicalproperty>` ⇄ `linked::Link`; residue-ID
//!   object tags are kept and drawn.
//! - Figures: `LineType="Bold"` and `CornerRadius`; bonds: `BeginAttach` /
//!   `EndAttach`.
//!
//! `counts` lists these per feature for `savefmt::losses`, so saving to a
//! format that cannot hold one of them prompts first.
use crate::{
    cdxml_doc::num,
    files::escape,
    groups::Kind,
    linked::{Link, Prop},
    model::*,
    render::Mark,
    textfmt::LabelAlign,
};
use eframe::egui::Color32;
use emath::{vec2, Rect, Rot2, Vec2 as V};
use serde::{Deserialize, Serialize};
use std::collections::HashMap;

/// CDXML angles are degrees × 65536.
const ANGLE_UNIT: f64 = 65536.;

// ------------------------------------------------------------------ model

/// Document display settings read from (and written back to) ChemDraw.
#[derive(Clone, Debug, Default, PartialEq, Serialize, Deserialize)]
#[serde(default)]
pub struct DocDisplay {
    /// Show Terminal Carbon Labels (CH3 at chain ends).
    #[serde(skip_serializing_if = "std::ops::Not::not")]
    pub terminal_c: bool,
    /// Show Non-Terminal Carbon Labels.
    #[serde(skip_serializing_if = "std::ops::Not::not")]
    pub nonterminal_c: bool,
    /// Hide Implicit Hydrogens: labels show the element only, unless the
    /// atom has a fixed hydrogen count.
    #[serde(skip_serializing_if = "std::ops::Not::not")]
    pub hide_h: bool,
    /// Document default label alignment (`CDXML.LabelJustification`).
    #[serde(skip_serializing_if = "is_auto")]
    pub label_align: LabelAlign,
    /// `PrintMargins` in points as read (top, left, bottom, right order of
    /// the file); written back while `style.margin` is unchanged.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub margins: Option<[f32; 4]>,
    /// Reaction autonumber format (`#` is the number, e.g. "(#)").
    #[serde(skip_serializing_if = "Option::is_none")]
    pub rxn_format: Option<String>,
    /// Reaction autonumber "number conditions" switch.
    #[serde(skip_serializing_if = "std::ops::Not::not")]
    pub rxn_conditions: bool,
    /// Object tags kept with their atom (ChemDraw residue IDs).
    #[serde(skip_serializing_if = "Vec::is_empty")]
    pub tags: Vec<KeptTag>,
    /// Aligned labels inside contracted residue nicknames (R8-4,
    /// `crate::residue_labels`).
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub inner_labels: Vec<crate::residue_labels::InnerLabel>,
    /// Sequence display settings (R12-H2, `crate::biopoly`).
    #[serde(default, skip_serializing_if = "crate::biopoly::BioDisplay::is_default")]
    pub bio: crate::biopoly::BioDisplay,
    /// Uncoloured bonds keep the foreground colour next to a coloured
    /// unlabeled atom, as ChemDraw draws them (documents from ChemDraw;
    /// R8-V, `crate::visual_fix`).
    #[serde(default, skip_serializing_if = "std::ops::Not::not")]
    pub plain_bonds: bool,
}
fn is_auto(a: &LabelAlign) -> bool {
    *a == LabelAlign::Auto
}
impl DocDisplay {
    pub fn is_default(&self) -> bool {
        *self == Self::default()
    }
}
/// A text tag of an atom (residue ID), drawn at `offset` from it.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct KeptTag {
    pub atom: usize,
    pub name: String,
    pub text: String,
    /// Baseline start of the text relative to the atom.
    pub offset: V,
    /// Text size in drawing units.
    pub size: f32,
    pub visible: bool,
    /// Text colour (none: black), R11-4.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub color: Option<[u8; 3]>,
}

/// Exact arrowhead geometry in ChemDraw units (hundredths of the arrow's
/// line width) with that line width in drawing units.
#[derive(Clone, Copy, Debug, PartialEq, Serialize, Deserialize)]
pub struct HeadGeom {
    pub size: u16,
    pub center: u16,
    pub width: u16,
    pub lw: f32,
}
impl HeadGeom {
    pub fn valid(&self) -> bool {
        (1..=20000).contains(&self.size)
            && self.center <= 20000
            && self.width <= 20000
            && self.lw.is_finite()
            && (0.01..=40.).contains(&self.lw)
    }
    /// Head length (tip to the back corners) in drawing units.
    pub fn length(&self) -> f32 {
        f32::from(self.size) / 100. * self.lw
    }
    /// Tip to the centre notch where the shaft ends.
    pub fn center(&self) -> f32 {
        f32::from(self.center) / 100. * self.lw
    }
    pub fn half_width(&self) -> f32 {
        f32::from(self.width) / 100. * self.lw
    }
    /// CDXML attributes; the head-shape handle multiplier `scale` (0 = 1)
    /// scales all three values.
    pub fn attributes(&self, scale: f32) -> String {
        let k = if scale > 0. { scale } else { 1. };
        let v = |x: u16| ((f32::from(x) * k).round() as i64).clamp(0, 20000);
        format!(
            r#" HeadSize="{}" ArrowheadCenterSize="{}" ArrowheadWidth="{}""#,
            v(self.size),
            v(self.center),
            v(self.width)
        )
    }
}

/// Bold line type and rounded corner radius of a ChemDraw figure.
#[derive(Clone, Copy, Debug, Default, PartialEq, Serialize, Deserialize)]
#[serde(default)]
pub struct FigureAttrs {
    /// Pen width (drawing units) of a `LineType="Bold"` figure; written
    /// back as Bold while the pen keeps that width.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub bold: Option<f32>,
    /// Corner radius of a rounded rectangle in drawing units.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub radius: Option<f32>,
}
impl FigureAttrs {
    pub fn is_default(&self) -> bool {
        *self == Self::default()
    }
    pub fn valid(&self) -> bool {
        self.bold.is_none_or(|w| w.is_finite() && (0.05..=40.).contains(&w))
            && self.radius.is_none_or(|r| r.is_finite() && (0.0..=1e4).contains(&r))
    }
}

pub fn no_attach(a: &[Option<u8>; 2]) -> bool {
    a[0].is_none() && a[1].is_none()
}
pub fn upright(a: &f32) -> bool {
    a.abs() < 1e-4
}

/// Degrees in [0, 360).
fn wrap(deg: f32) -> f32 {
    let d = deg.rem_euclid(360.);
    if (d - 360.).abs() < 1e-4 || d.abs() < 1e-4 {
        0.
    } else {
        d
    }
}

// ------------------------------------------------------- shared helpers

/// ` RotationAngle="…"` for an angle in degrees (empty when upright).
pub fn rotation_attr(deg: f32) -> String {
    let d = wrap(deg);
    if upright(&d) {
        return String::new();
    }
    format!(r#" RotationAngle="{}""#, (f64::from(d) * ANGLE_UNIT).round() as i64)
}
/// `RotationAngle` of an element in degrees in [0, 360).
pub fn rotation_of(n: roxmltree::Node) -> f32 {
    n.attribute("RotationAngle")
        .and_then(|v| v.trim().parse::<f64>().ok())
        .filter(|v| v.is_finite())
        .map_or(0., |v| wrap((v / ANGLE_UNIT) as f32))
}

/// Caption spans and bounds turned by `deg` (clockwise) about `anchor`.
pub fn turn_caption(anchor: V, deg: f32, bounds: Rect, mut spans: Vec<crate::captions::Span>) -> (Rect, Vec<crate::captions::Span>) {
    if upright(&deg) || !deg.is_finite() {
        return (bounds, spans);
    }
    let rad = deg.to_radians();
    let r = Rot2::from_angle(rad);
    let turn = |p: V| anchor + r * (p - anchor);
    for s in &mut spans {
        let half = vec2(s.width() / 2., 0.);
        s.p = turn(s.p + half) - half;
        s.angle += rad
    }
    let mut out = Rect::NOTHING;
    if bounds.is_positive() {
        for c in [bounds.left_top(), bounds.right_top(), bounds.right_bottom(), bounds.left_bottom()] {
            out.extend_with(turn(c.to_vec2()).to_pos2())
        }
    }
    (out, spans)
}

/// New caption angle after mapping its anchor's neighbourhood with `f`
/// (Rotate, Flip, Scale): the text turns with a rotation and stays
/// readable after a mirror.
pub fn mapped_angle(deg: f32, at: V, f: &dyn Fn(V) -> V) -> f32 {
    let base = f(at);
    let dir = V::angled(deg.to_radians());
    let e1 = f(at + vec2(1., 0.)) - base;
    let e2 = f(at + vec2(0., 1.)) - base;
    let v = f(at + dir) - base;
    if !v.is_finite() || v.length() < 1e-6 {
        return deg;
    }
    let mirrored = e1.x * e2.y - e1.y * e2.x < 0.;
    let mut out = v.angle().to_degrees();
    if mirrored {
        out += 180.
    }
    // Remove float noise so a translated caption stays exactly upright.
    let snapped = (wrap(out) * 1000.).round() / 1000.;
    wrap(snapped)
}

/// A compound number in the document's autonumber format (ChemDraw's
/// `RxnAutonumberFormat`, `#` standing for the number, e.g. "(#)").
pub fn number_format(d: &Doc, n: String) -> String {
    match d.display.rxn_format.as_deref() {
        Some(f) if f.contains('#') => f.replacen('#', &n, 1),
        _ => n,
    }
}

/// Effective label alignment of atom `a` (the document default applies to
/// labels left on Automatic).
pub fn align_of(d: &Doc, a: &Atom) -> LabelAlign {
    match a.label_fmt.align {
        // R9-X: the node's `LabelDisplay` when its label sets nothing.
        LabelAlign::Auto => crate::node_display::display_align(a).unwrap_or(d.display.label_align),
        x => x,
    }
}
/// Side of the hydrogens of an element label: `Err(dy)` stacks them above
/// (-1) or below (+1) the element; `Ok(side)` puts them right (+1) or left.
pub fn h_place(d: &Doc, a: &Atom, auto: f32) -> Result<f32, f32> {
    match align_of(d, a) {
        LabelAlign::Above => Err(-1.),
        LabelAlign::Below => Err(1.),
        LabelAlign::Left | LabelAlign::Center => Ok(1.),
        LabelAlign::Right => Ok(-1.),
        LabelAlign::Auto if crate::prefs::label_options().0 => Ok(auto),
        LabelAlign::Auto => Ok(1.),
    }
}
/// Hide Implicit Hydrogens hides the inferred hydrogens of atom `i`.
pub fn hides_h(d: &Doc, i: usize) -> bool {
    d.display.hide_h && d.atoms[i].fixed_h.is_none()
}
/// Bond counts per atom when the document shows carbon labels by position
/// (empty otherwise), computed once per drawing pass.
pub fn carbon_degrees(d: &Doc) -> Vec<usize> {
    if !d.display.terminal_c && !d.display.nonterminal_c {
        return vec![];
    }
    let mut v = vec![0; d.atoms.len()];
    for b in &d.bonds {
        for k in [b.0, b.1] {
            if let Some(n) = v.get_mut(k) {
                *n += 1
            }
        }
    }
    v
}
/// Carbon `i` shows its label from the document's terminal / non-terminal
/// carbon label settings; `degrees` comes from [`carbon_degrees`].
pub fn carbon_shown(d: &Doc, i: usize, degrees: &[usize]) -> bool {
    let x = &d.display;
    if !x.terminal_c && !x.nonterminal_c || d.atoms[i].e != "C" {
        return false;
    }
    let degree = degrees.get(i).copied().unwrap_or(0);
    if degree <= 1 {
        x.terminal_c
    } else {
        x.nonterminal_c
    }
}

/// Marks of the kept object tags (residue IDs) that are visible.
pub fn marks(d: &Doc) -> Vec<Mark> {
    let ink = Color32::from_rgb(d.style.ink[0], d.style.ink[1], d.style.ink[2]);
    d.display
        .tags
        .iter()
        .filter(|t| t.visible && t.atom < d.atoms.len())
        .map(|t| {
            let w = t.size * 0.55 * t.text.chars().count() as f32;
            Mark::Text(d.atoms[t.atom].p + t.offset + vec2(w / 2., -0.33 * t.size), t.text.clone(), t.size, ink)
        })
        .collect()
}

/// Keeps kept tags on their atoms after atom `i` is removed.
pub fn atom_removed(d: &mut Doc, i: usize) {
    d.display.tags.retain(|t| t.atom != i);
    for t in &mut d.display.tags {
        if t.atom > i {
            t.atom -= 1
        }
    }
}
/// Drops tags that point nowhere and clamps values (file validation).
pub fn sanitize(d: &mut Doc) {
    let n = d.atoms.len();
    let x = &mut d.display;
    x.tags.retain(|t| {
        t.atom < n
            && t.offset.is_finite()
            && t.offset.length() < 1e4
            && t.size.is_finite()
            && (1.0..=200.).contains(&t.size)
            && t.text.chars().count() <= 64
            && t.name.chars().count() <= 64
    });
    x.tags.truncate(20000);
    if x.margins.is_some_and(|m| m.iter().any(|v| !v.is_finite() || !(0.0..=1000.).contains(v))) {
        x.margins = None
    }
    if let Some(f) = &mut x.rxn_format {
        *f = f.chars().filter(|c| !c.is_control()).take(32).collect()
    }
    for f in &mut d.figures {
        if !f.attrs.valid() {
            f.attrs = FigureAttrs::default()
        }
    }
}

/// An arrowhead with a centre notch: tip `p`, direction `d`, length `h`,
/// half width `w`, notch at `c` from the tip.
#[allow(clippy::too_many_arguments)]
pub fn notched_head(out: &mut Vec<Mark>, p: V, d: V, h: f32, w: f32, c: f32, hollow: bool, half: crate::arrows::Half) {
    use crate::arrows::Half;
    let left = vec2(d.y, -d.x);
    let base = p - d * h;
    let notch = p - d * c.min(h);
    let (l, r) = (base + left * w, base - left * w);
    let sides: &[V] = match half {
        Half::Full => &[l, r],
        Half::Left => &[l],
        Half::Right => &[r],
    };
    for &wing in sides {
        if hollow {
            out.push(Mark::Line(p, wing));
            out.push(Mark::Line(wing, notch));
        } else {
            out.push(Mark::Head(p, wing, notch));
            // ChemDraw outlines a solid head with the arrow's line, so it is
            // half a line width fuller all round than its polygon (R9-V, V9:
            // Grignard C-C heads measure 7 pt wide for a 5.8 pt polygon).
            out.push(Mark::Line(p, wing));
            out.push(Mark::Line(wing, notch));
        }
    }
    if hollow && half != Half::Full {
        out.push(Mark::Line(notch, p))
    }
}

// ------------------------------------------------------------------ arrows

fn f32_attr(n: roxmltree::Node, k: &str) -> Option<f32> {
    n.attribute(k)?.trim().parse::<f32>().ok().filter(|v| v.is_finite())
}
/// Points per drawing unit of the document `n` belongs to.
pub fn points_per_unit(n: roxmltree::Node) -> f32 {
    doc_scale(n)
}
fn doc_scale(n: roxmltree::Node) -> f32 {
    let root = n.document().root_element();
    let bond = f32_attr(root, "BondLength").filter(|b| *b > 0.).unwrap_or(30.);
    bond / crate::cdxml_doc::model_bond(root)
}
/// Exact arrowhead geometry of a ChemDraw `<arrow>`: present when the
/// file gives the centre size or width, or a head size other than
/// Bondpaper's three presets.
pub fn head_geom(n: roxmltree::Node) -> Option<HeadGeom> {
    let int = |k: &str| f32_attr(n, k).map(|v| v.round().clamp(0., 20000.) as u16);
    let (size, center, width) = (int("HeadSize"), int("ArrowheadCenterSize"), int("ArrowheadWidth"));
    let preset = size.is_none_or(|s| matches!(s, 500 | 750 | 1000));
    if center.is_none() && width.is_none() && preset {
        return None;
    }
    let size = size.unwrap_or(1000).max(1);
    let k = doc_scale(n);
    let root = n.document().root_element();
    let lw_pt = f32_attr(n, "LineWidth").or_else(|| f32_attr(root, "LineWidth")).filter(|w| *w > 0.).unwrap_or(1.);
    let g = HeadGeom {
        size,
        center: center.unwrap_or((f32::from(size) * 0.875) as u16),
        width: width.unwrap_or(size / 4),
        lw: (lw_pt / k).clamp(0.01, 40.),
    };
    g.valid().then_some(g)
}
/// The arrow's own `LineWidth` in drawing units when it differs from the
/// document's.
pub fn own_line_width(n: roxmltree::Node) -> Option<f32> {
    let w = f32_attr(n, "LineWidth").filter(|w| *w > 0.)?;
    let root = n.document().root_element();
    let doc = f32_attr(root, "LineWidth").unwrap_or(1.);
    ((w - doc).abs() > 1e-3).then(|| (w / doc_scale(n)).clamp(0.05, 40.))
}
/// Extra `<arrow>` attributes: its own line width in points.
pub fn arrow_attrs(a: &crate::arrows::Shaft, k: f32) -> String {
    a.5.line_width
        .map(|w| format!(r#" LineWidth="{}""#, num(w * k)))
        .unwrap_or_default()
}

// ----------------------------------------------------------------- figures

/// Bold line type and corner radius of a ChemDraw graphic or curve.
pub fn read_figure(n: roxmltree::Node, f: &mut crate::figures::Figure, scale: f32) {
    if n.attribute("LineType").is_some_and(|t| t.split_whitespace().any(|x| x == "Bold")) {
        let root = n.document().root_element();
        let bold = f32_attr(root, "BoldWidth").filter(|w| *w > 0.).unwrap_or(4.);
        let w = (bold * scale).clamp(0.25, 16.);
        f.pen.width = w;
        f.attrs.bold = Some(w)
    }
    if let Some(r) = f32_attr(n, "CornerRadius").filter(|r| *r >= 0.) {
        // Hundredths of a point.
        f.attrs.radius = Some((r / 100. * scale).min(1e4))
    }
}
/// `CornerRadius` of a figure (Bold is written with the line type).
pub fn figure_attrs(f: &crate::figures::Figure, k: f32) -> String {
    match f.attrs.radius {
        Some(r) if f.kind == crate::figures::FigureKind::Rounded => {
            format!(r#" CornerRadius="{}""#, (r * k * 100.).round() as i64)
        }
        _ => String::new(),
    }
}
/// True when a figure read as Bold still has its bold width.
pub fn still_bold(f: &crate::figures::Figure) -> bool {
    f.attrs.bold.is_some_and(|w| (f.pen.width - w).abs() < 1e-3)
}

// ------------------------------------------------------------ atom labels

fn align_name(a: LabelAlign) -> &'static str {
    match a {
        LabelAlign::Auto => "Auto",
        LabelAlign::Left => "Left",
        LabelAlign::Center => "Center",
        LabelAlign::Right => "Right",
        LabelAlign::Above => "Above",
        LabelAlign::Below => "Below",
    }
}
fn align_from(s: &str) -> Option<LabelAlign> {
    Some(match s.trim() {
        "Auto" | "Best" => LabelAlign::Auto,
        "Left" => LabelAlign::Left,
        "Center" => LabelAlign::Center,
        "Right" => LabelAlign::Right,
        "Above" => LabelAlign::Above,
        "Below" => LabelAlign::Below,
        _ => return None,
    })
}
/// Attributes of a node label's `<t>`: justification, alignment, rotation.
pub fn label_t_attrs(a: &Atom) -> String {
    let al = a.label_fmt.align;
    let just = match al {
        LabelAlign::Right => "Right",
        LabelAlign::Center => "Center",
        _ => "Left",
    };
    let mut s = format!(r#" LabelJustification="{just}""#);
    if al != LabelAlign::Auto {
        s += &format!(r#" LabelAlignment="{}""#, align_name(al))
    }
    // ChemDraw's line heights of the label as read (R9-X).
    s + &rotation_attr(a.label_angle) + &crate::node_display::line_heights_attr(&a.extra.label_heights)
}
// ------------------------------------------------------------------ writing

/// Attributes of the `<CDXML>` root.
pub fn root_attrs(d: &Doc) -> String {
    let yes = |b: bool| if b { "yes" } else { "no" };
    let x = &d.display;
    let st = d.style.rxn_numbers;
    use crate::autonumber::NumberKind::*;
    let style = match st.kind {
        Arabic => "Arabic",
        Roman | RomanLower => "Roman",
        Alpha | AlphaUpper => "Alphabetic",
    };
    let margins = match x.margins {
        Some(m) if m.iter().all(|v| (v - d.style.margin).abs() < 0.01) || margin_of(&m) == d.style.margin => m,
        _ => [d.style.margin; 4],
    };
    format!(
        r#" ShowAtomStereo="no" ShowBondStereo="no" ShowTerminalCarbonLabels="{}" ShowNonTerminalCarbonLabels="{}" HideImplicitHydrogens="{}" LabelJustification="{}" PrintMargins="{} {} {} {}" RxnAutonumberStyle="{style}" BondpaperRxnAutonumberStyle="{:?}" RxnAutonumberStart="{}" RxnAutonumberConditions="{}" RxnAutonumberFormat="{}""#,
        yes(d.style.show_c || x.terminal_c),
        yes(d.style.show_c || x.nonterminal_c),
        yes(x.hide_h),
        align_name(x.label_align),
        num(margins[0]),
        num(margins[1]),
        num(margins[2]),
        num(margins[3]),
        st.kind,
        st.start,
        yes(x.rxn_conditions),
        escape(x.rxn_format.as_deref().unwrap_or("#"))
    ) + crate::visual_fix::root_attr(d)
        // Sequence display settings of the document (R13-4).
        + &crate::bio_display::root_attrs(d)
}
/// The single print margin Bondpaper keeps for ChemDraw's four.
fn margin_of(m: &[f32; 4]) -> f32 {
    m.iter().copied().fold(f32::INFINITY, f32::min).clamp(0., 100.)
}
/// Attributes of the `<page>`: page tiling.
pub fn page_attrs(d: &Doc) -> String {
    // Poster, header/footer positions, trim marks, page definition (R9-X).
    format!(r#" WidthPages="{}" HeightPages="{}""#, d.print.across, d.print.down) + &crate::page_exchange::attrs(d)
}
/// Attributes of atom `j`'s `<n>`.
pub fn node_attrs(d: &Doc, j: usize) -> String {
    let a = &d.atoms[j];
    let mut s = String::new();
    if let Some(v) = a.stereo_shown {
        s += if v { r#" ShowAtomStereo="yes""# } else { r#" ShowAtomStereo="no""# }
    }
    if a.map != 0 {
        s += &format!(r#" BondpaperMap="{}""#, a.map)
    }
    s + &crate::node_display::node_attrs(d, j)
}
/// Children of atom `j`'s `<n>`: a label `<t>` carrying alignment or
/// rotation (element labels only; label nodes write their own), the shown
/// CIP descriptor and kept tags.
pub fn node_children(d: &Doc, j: usize, pos: &dyn Fn(V) -> String, stereo: &Stereo, k: f32) -> String {
    let a = &d.atoms[j];
    let mut s = String::new();
    let labeled = crate::labels::is_label(d, j);
    // A kept ChemDraw label text is written by the caller (R8-T); a lone
    // shown carbon writes its "CH4" so that ChemDraw shows it too.
    let kept = crate::labeltext::current(d, j).is_some();
    let lone_c = crate::labeltext::lone_carbon_shown(d, j);
    let heights = !a.extra.label_heights.is_empty();
    if !kept && !labeled && (a.label_fmt.align != LabelAlign::Auto || !upright(&a.label_angle) || lone_c || heights) {
        s += &format!(
            r#"<t p="{}"{}><s font="3" size="{}" face="96">{}</s></t>"#,
            pos(a.p),
            label_t_attrs(a),
            num(d.style.label * k),
            escape(&crate::textfmt::display_text(d, j))
        )
    }
    s += &stereo_tag(stereo.atom(j), pos);
    s += &tags_xml(d, j, pos, k);
    s
}
fn stereo_tag(item: Option<&(V, String)>, pos: &dyn Fn(V) -> String) -> String {
    match item {
        Some((p, text)) => format!(
            r#"<objecttag TagType="Unknown" Name="stereo"><t p="{}" CaptionLineHeight="variable"><s font="3" size="7.5" face="2">{}</s></t></objecttag>"#,
            pos(*p),
            escape(text)
        ),
        None => String::new(),
    }
}
fn tags_xml(d: &Doc, j: usize, pos: &dyn Fn(V) -> String, k: f32) -> String {
    let mut s = String::new();
    for t in d.display.tags.iter().filter(|t| t.atom == j) {
        // (A colour gets its index when the file is finished, R11-4.)
        let color = t.color.map_or(String::new(), |c| format!(r#" color="{}""#, crate::fidelity::rgb_value(c)));
        s += &format!(
            r#"<objecttag TagType="Unknown" Name="{}"{}><t p="{}"{color} CaptionLineHeight="variable"><s font="3" size="{}"{color}>{}</s></t></objecttag>"#,
            escape(&t.name),
            if t.visible { "" } else { r#" Visible="no""# },
            pos(d.atoms[j].p + t.offset),
            num(t.size * k),
            escape(&t.text)
        )
    }
    s
}
/// A label node written by `exchange_labels` with the node attributes and
/// children of atom `j` added.
pub fn decorate_label_node(d: &Doc, j: usize, xml: String, pos: &dyn Fn(V) -> String, stereo: &Stereo, k: f32) -> String {
    let attrs = node_attrs(d, j);
    let inner = node_children(d, j, pos, stereo, k);
    let mut xml = xml;
    if !attrs.is_empty() && xml.starts_with("<n ") {
        xml.insert_str(2, &attrs)
    }
    if !inner.is_empty() && xml.ends_with("</n>") {
        let at = xml.len() - 4;
        xml.insert_str(at, &inner)
    }
    xml
}
/// Attributes of bond `i`'s `<b>`: shown stereo and label attachment.
pub fn bond_attrs(d: &Doc, i: usize) -> String {
    let m = d.meta(i);
    let mut s = String::new();
    if let Some(v) = m.stereo_shown {
        s += if v { r#" ShowBondStereo="yes""# } else { r#" ShowBondStereo="no""# }
    }
    for (name, v) in [("BeginAttach", m.attach[0]), ("EndAttach", m.attach[1])] {
        if let Some(v) = v {
            s += &format!(r#" {name}="{v}""#)
        }
    }
    s + &crate::node_display::bond_attrs(d, i)
}
/// Children of bond `i`'s `<b>`: its shown E/Z descriptor.
pub fn bond_children(i: usize, pos: &dyn Fn(V) -> String, stereo: &Stereo) -> String {
    stereo_tag(stereo.bond(i), pos)
}

/// Shown CIP descriptors (position and text) of the atoms and bonds whose
/// Show Stereochemistry is on, computed once per write.
#[derive(Default)]
pub struct Stereo {
    atoms: HashMap<usize, (V, String)>,
    bonds: HashMap<usize, (V, String)>,
}
impl Stereo {
    pub fn new(d: &Doc) -> Self {
        let any = d.atoms.iter().any(|a| a.stereo_shown == Some(true))
            || d.bond_meta.iter().any(|m| m.stereo_shown == Some(true));
        let mut out = Self::default();
        if !any {
            return out;
        }
        let s = d.stereo();
        for (x, p, text) in d.stereo_items(&d.visible_stereo(&s, false)) {
            match x {
                crate::stereo::Shown::Atom(i) => out.atoms.insert(i, (p, text)),
                crate::stereo::Shown::Bond(k) => out.bonds.insert(k, (p, text)),
            };
        }
        out
    }
    fn atom(&self, i: usize) -> Option<&(V, String)> {
        self.atoms.get(&i)
    }
    fn bond(&self, k: usize) -> Option<&(V, String)> {
        self.bonds.get(&k)
    }
}

fn prop_type(p: Prop) -> u8 {
    match p {
        Prop::Name => 1,
        Prop::Formula => 2,
        Prop::ExactMass => 3,
        Prop::MolWeight => 4,
        Prop::MassCharge => 5,
        Prop::Elemental => 6,
        Prop::All | Prop::Compound | Prop::Kept => 0,
    }
}
fn prop_from(n: roxmltree::Node) -> Prop {
    if let Some(p) = n.attribute("BondpaperProperty") {
        for q in Prop::ALL.into_iter().chain([Prop::Compound, Prop::Kept]) {
            if format!("{q:?}") == p {
                return q;
            }
        }
    }
    // Only the name type (1) is confirmed on ChemDraw's own files; other
    // types keep their text without recomputing it.
    match n.attribute("ChemicalPropertyType").map(str::trim) {
        Some("1") => Prop::Name,
        _ => Prop::Kept,
    }
}

/// Reaction steps for mapped reactions that no stored scheme writes, and
/// `<chemicalproperty>` elements for linked captions (page level).
#[allow(clippy::too_many_arguments)]
pub fn page_xml(
    d: &Doc,
    fragment: &[usize],
    notes: &[usize],
    bond_ids: &HashMap<(usize, usize), usize>,
    arrows: &[usize],
    plusses: &[usize],
    next: &mut usize,
    place: &dyn Fn(V) -> V,
) -> String {
    let mut s = String::new();
    if d.atoms.iter().any(|a| a.map != 0) {
        let groups = d.groups();
        let mut steps = String::new();
        for st in crate::reaction_view::steps(d, &groups) {
            if crate::cdxml_compat::stored_step(d, st.arrow).is_some() {
                continue; // written by `cdxml_compat::schemes_xml`
            }
            let Some(&arrow) = arrows.get(st.arrow) else { continue };
            let ids = |role: crate::reaction_view::Role| -> Vec<usize> {
                let mut v = vec![];
                for m in st.molecules(role) {
                    if let Some(&id) = groups.get(m).and_then(|g| g.first()).and_then(|&a| fragment.get(a)) {
                        if !v.contains(&id) {
                            v.push(id)
                        }
                    }
                }
                v
            };
            let notes_of = |role: crate::reaction_view::Role| -> Vec<usize> {
                st.parts
                    .iter()
                    .filter_map(|&(r, p)| match p {
                        crate::reaction_view::Part::Note(n) if r == role => notes.get(n).copied(),
                        _ => None,
                    })
                    .collect()
            };
            use crate::reaction_view::Role::*;
            let list = |v: Vec<usize>| v.iter().map(|x| x.to_string()).collect::<Vec<_>>().join(" ");
            // Marked as worked out from the drawing: reading it back keeps
            // the maps but does not freeze the reaction roles as a stored
            // ChemDraw step would (round-7 review).
            let mut x = format!(r#"<step id="{next}" BondpaperComputed="yes""#);
            *next += 1;
            for (name, v) in [
                ("ReactionStepReactants", ids(Reactant)),
                ("ReactionStepProducts", ids(Product)),
            ] {
                if !v.is_empty() {
                    x += &format!(r#" {name}="{}""#, list(v))
                }
            }
            x += &format!(r#" ReactionStepArrows="{arrow}""#);
            for (name, role) in [("ReactionStepObjectsAboveArrow", Above), ("ReactionStepObjectsBelowArrow", Below)] {
                let mut v: Vec<usize> = st
                    .molecules(role)
                    .filter_map(|m| groups.get(m).and_then(|g| g.first()).and_then(|&a| fragment.get(a)).copied())
                    .collect();
                v.extend(notes_of(role));
                if !v.is_empty() {
                    x += &format!(r#" {name}="{}""#, list(v))
                }
            }
            let parts = st.parts.clone();
            x += &step_extras(d, &parts, &groups, plusses);
            x += "/>";
            steps += &x;
        }
        if !steps.is_empty() {
            s += &format!(r#"<scheme id="{next}">{steps}</scheme>"#);
            *next += 1
        }
    }
    // Linked captions.
    for (i, c) in d.notes.iter().enumerate() {
        let (Some(l), Some(&id)) = (&c.2.link, notes.get(i)) else { continue };
        if l.anchor >= d.atoms.len() {
            continue;
        }
        let mut members = d.component(l.anchor);
        members.sort_unstable();
        // R11-L: ChemDraw's own basis (a residue's atoms and bonds) while
        // any of it is left; else the whole molecule.
        let kept = crate::link_basis::ids(d, l, &|a, b| bond_ids.get(&(a.min(b), a.max(b))).copied(), fragment.get(l.anchor).copied());
        let basis = kept.clone().unwrap_or_else(|| {
            let mut basis: Vec<usize> = members.iter().map(|&a| a + 2).collect();
            for b in &d.bonds {
                if members.binary_search(&b.0).is_ok() {
                    if let Some(&id) = bond_ids.get(&(b.0.min(b.1), b.0.max(b.1))) {
                        basis.push(id)
                    }
                }
            }
            basis
        });
        // ChemDraw's reference box is that of the basis atoms.
        let members = if kept.is_some() { crate::link_basis::atoms(d, l) } else { members };
        let chem = l.chem.as_ref().filter(|_| kept.is_some());
        let active = match chem {
            Some(c) if c.auto == l.auto => c.active,
            _ => Some(l.auto && l.prop == Prop::Name),
        };
        let mut stated = String::new();
        if let Some(name) = chem.and_then(|c| c.name.as_ref()) {
            stated += &format!(r#" Name="{}""#, crate::files::escape(name))
        }
        // (In ChemDraw's order: Name, IsActive, Type, positioning, basis;
        // R11-0.)
        if let Some(on) = active {
            stated += &format!(r#" ChemicalPropertyIsActive="{}""#, if on { "yes" } else { "no" })
        }
        let kind = chem.and_then(|c| c.kind).unwrap_or(u32::from(prop_type(l.prop)));
        stated += &format!(r#" ChemicalPropertyType="{kind}""#);
        // R9-X: absolute or offset positioning, with the caption's point
        // (absolute) or its offset from the structure's centre.
        let positioning = match l.absolute {
            None => String::new(),
            Some(abs) => {
                // R10-3: as ChemDraw computes it (`crate::positioning`).
                let p = c.baseline_anchor(d.style.caption);
                let off = if abs { Some(place(p)) } else { crate::positioning::offset(d, &members, l.kept.as_ref(), p, place) };
                off.map_or(String::new(), |off| {
                    format!(
                        r#" PositioningType="{}" PositioningOffset="{} {}""#,
                        if abs { "absolute" } else { "offset" },
                        crate::positioning::num2(off.x),
                        crate::positioning::num2(off.y)
                    )
                })
            }
        };
        s += &format!(
            r#"<chemicalproperty id="{next}" ChemicalPropertyDisplayID="{id}"{stated}{positioning} BasisObjects="{}"{}/>"#,
            basis.iter().map(|x| x.to_string()).collect::<Vec<_>>().join(" "),
            // R12-4: only what ChemDraw's attributes do not say.
            crate::clean_attrs::property_attrs(l, chem.is_some(), kind, active)
        );
        *next += 1
    }
    s
}

/// `ReactionStepAtomMap` and `ReactionStepPlusses` of a reaction step with
/// `parts` (the step's molecules among `groups`).
pub fn step_extras(
    d: &Doc,
    parts: &[(crate::reaction_view::Role, crate::reaction_view::Part)],
    groups: &[Vec<usize>],
    plusses: &[usize],
) -> String {
    use crate::reaction_view::{Part, Role};
    let atoms_of = |role: Role| -> Vec<usize> {
        parts
            .iter()
            .filter_map(|&(r, p)| match p {
                Part::Molecule(m) if r == role => groups.get(m),
                _ => None,
            })
            .flatten()
            .copied()
            .collect()
    };
    let (left, right) = (atoms_of(Role::Reactant), atoms_of(Role::Product));
    let mut s = String::new();
    let mut pairs = vec![];
    let mut auto = vec![];
    for &r in &left {
        let m = d.atoms[r].map;
        if m == 0 {
            continue;
        }
        if let Some(&p) = right.iter().find(|&&p| d.atoms[p].map == m) {
            pairs.push(format!("{} {}", r + 2, p + 2));
            if d.atoms[r].rxn.auto_map {
                auto.push(format!("{} {}", r + 2, p + 2))
            }
        }
    }
    if !pairs.is_empty() {
        s += &format!(r#" ReactionStepAtomMap="{}""#, pairs.join(" "));
        let manual: Vec<&String> = pairs.iter().filter(|p| !auto.contains(p)).collect();
        if !manual.is_empty() {
            s += &format!(
                r#" ReactionStepAtomMapManual="{}""#,
                manual.iter().map(|x| x.as_str()).collect::<Vec<_>>().join(" ")
            )
        }
        if !auto.is_empty() {
            s += &format!(r#" ReactionStepAtomMapAuto="{}""#, auto.join(" "))
        }
    }
    // Free "+" signs between two molecules of the same side.
    let free: Vec<&crate::symbols::Symbol> = d.symbols.iter().filter(|x| x.atom == crate::symbols::FREE).collect();
    let mut ids = vec![];
    for role in [Role::Reactant, Role::Product] {
        let boxes: Vec<Rect> = parts
            .iter()
            .filter_map(|&(r, p)| match p {
                Part::Molecule(m) if r == role => groups.get(m).map(|g| crate::reaction_layout::molecule_box(d, g)),
                _ => None,
            })
            .collect();
        for (k, sym) in free.iter().enumerate() {
            let c = crate::symbols::free_box(d, sym).center();
            let between = boxes.iter().any(|a| {
                boxes.iter().any(|b| {
                    a.center().x < c.x
                        && c.x < b.center().x
                        && c.y > a.top().min(b.top()) - L
                        && c.y < a.bottom().max(b.bottom()) + L
                })
            });
            if between {
                if let Some(&id) = plusses.get(k) {
                    if !ids.contains(&id) {
                        ids.push(id)
                    }
                }
            }
        }
    }
    if !ids.is_empty() {
        s += &format!(
            r#" ReactionStepPlusses="{}""#,
            ids.iter().map(|x| x.to_string()).collect::<Vec<_>>().join(" ")
        )
    }
    s
}

// ------------------------------------------------------------------ reading

fn yes_no(v: Option<&str>) -> Option<bool> {
    match v?.trim() {
        "yes" | "true" | "1" => Some(true),
        "no" | "false" | "0" => Some(false),
        _ => None,
    }
}
fn text_of(t: roxmltree::Node) -> String {
    t.descendants()
        .filter(|x| x.is_text() && x.parent().is_some_and(|p| p.has_tag_name("s") || p == t))
        .filter_map(|x| x.text())
        .collect::<String>()
}

/// Reads the display attributes once every object of the page is read.
/// `map` maps node ids to atoms, `objects` lists captions and arrows per
/// element.
pub fn read(
    root: roxmltree::Node,
    d: &mut Doc,
    map: &HashMap<&str, usize>,
    objects: &[(roxmltree::NodeId, Kind, usize)],
    scale: f32,
) {
    let doc_atoms = yes_no(root.attribute("ShowAtomStereo")) == Some(true);
    let doc_bonds = yes_no(root.attribute("ShowBondStereo")) == Some(true);
    // Document flags.
    let terminal = yes_no(root.attribute("ShowTerminalCarbonLabels")) == Some(true);
    let nonterminal = yes_no(root.attribute("ShowNonTerminalCarbonLabels")) == Some(true);
    if terminal && nonterminal {
        d.style.show_c = true
    } else {
        d.display.terminal_c = terminal;
        d.display.nonterminal_c = nonterminal;
    }
    d.display.hide_h = yes_no(root.attribute("HideImplicitHydrogens")) == Some(true);
    d.display.label_align = root.attribute("LabelJustification").and_then(align_from).unwrap_or_default();
    if let Some(m) = root.attribute("PrintMargins") {
        let v: Vec<f32> = m.split_whitespace().filter_map(|x| x.parse().ok()).collect();
        if let [a, b, c, e] = v[..] {
            let m = [a, b, c, e];
            if m.iter().all(|x| x.is_finite() && (0.0..=1000.).contains(x)) {
                d.style.margin = margin_of(&m);
                d.display.margins = Some(m)
            }
        }
    }
    use crate::autonumber::NumberKind;
    let kind = root
        .attribute("BondpaperRxnAutonumberStyle")
        .and_then(|s| NumberKind::ALL.into_iter().find(|k| format!("{k:?}") == s))
        .or(match root.attribute("RxnAutonumberStyle") {
            Some("Roman") => Some(NumberKind::Roman),
            Some("Arabic") => Some(NumberKind::Arabic),
            Some("Alphabetic" | "Alpha") => Some(NumberKind::Alpha),
            _ => None,
        });
    if let Some(k) = kind {
        d.style.rxn_numbers.kind = k
    }
    if let Some(n) = root.attribute("RxnAutonumberStart").and_then(|v| v.trim().parse::<u32>().ok()) {
        d.style.rxn_numbers.start = n.clamp(1, 9999)
    }
    d.display.rxn_conditions = yes_no(root.attribute("RxnAutonumberConditions")) == Some(true);
    d.display.rxn_format = root
        .attribute("RxnAutonumberFormat")
        .filter(|f| *f != "#")
        .map(|f| f.chars().filter(|c| !c.is_control()).take(32).collect());
    if let Some(page) = root.children().find(|n| n.has_tag_name("page")) {
        let pages = |k: &str| page.attribute(k).and_then(|v| v.trim().parse::<u8>().ok()).map(|v| v.clamp(1, crate::print::MAX_PAGES));
        if let Some(w) = pages("WidthPages") {
            d.print.across = w
        }
        if let Some(h) = pages("HeightPages") {
            d.print.down = h
        }
        // The tiling set in Bondpaper when the page was enlarged to hold
        // the drawing (R9-R).
        let own: Vec<u8> = page.attribute("BondpaperPages").unwrap_or("").split_whitespace().filter_map(|v| v.parse().ok()).collect();
        if let [w, h] = own[..] {
            d.print.across = w.clamp(1, crate::print::MAX_PAGES);
            d.print.down = h.clamp(1, crate::print::MAX_PAGES)
        }
        crate::page_exchange::read(page, d);
    }
    // Atoms: shown stereo, label alignment and rotation, kept tags, maps.
    let mut mapped_by_file = false;
    let palette = crate::captions::palette(root);
    for n in root.descendants().filter(|n| n.has_tag_name("n")) {
        let Some(&i) = n.attribute("id").and_then(|id| map.get(id)) else { continue };
        if i >= d.atoms.len() || expanded(n, map) {
            continue;
        }
        // An unlabeled atom without bonds is invisible in ChemDraw (R8-T).
        crate::labeltext::read_unlabeled(n, d, i);
        // LabelDisplay and ShowPerspective (R9-X).
        crate::node_display::read_node(n, d, i);
        let tag = |name: &str| {
            n.children()
                .find(|c| c.has_tag_name("objecttag") && c.attribute("Name") == Some(name))
        };
        let shown = yes_no(n.attribute("ShowAtomStereo"))
            .or_else(|| tag("stereo").map(|_| true))
            .or(doc_atoms.then_some(true));
        if shown.is_some() {
            d.atoms[i].stereo_shown = shown
        }
        if let Some(t) = n.children().find(|c| c.has_tag_name("t")) {
            if let Some(al) = t.attribute("LabelAlignment").and_then(align_from) {
                d.atoms[i].label_fmt.align = al
            }
            let deg = rotation_of(t);
            if !upright(&deg) {
                d.atoms[i].label_angle = deg
            }
        }
        // Label text as ChemDraw wrote it (R8-T), after the rotation above.
        crate::labeltext::read(n, d, i, scale, &palette);
        if let Some(m) = n.attribute("BondpaperMap").and_then(|v| v.trim().parse::<u16>().ok()) {
            d.atoms[i].map = m;
            mapped_by_file = true
        }
        for c in n.children().filter(|c| c.has_tag_name("objecttag")) {
            let name = c.attribute("Name").unwrap_or("");
            if matches!(name, "stereo" | "enhancedstereo" | "") {
                continue;
            }
            let Some(t) = c.children().find(|x| x.has_tag_name("t")) else { continue };
            let Some(p) = t
                .attribute("p")
                .and_then(|v| {
                    let v: Vec<f32> = v.split_whitespace().filter_map(|x| x.parse().ok()).collect();
                    (v.len() >= 2).then(|| vec2(v[0], v[1]))
                })
                .filter(|p| p.is_finite())
            else {
                continue;
            };
            let size = t
                .descendants()
                .find(|s| s.has_tag_name("s"))
                .and_then(|s| f32_attr(s, "size"))
                .unwrap_or(10.)
                * scale;
            let visible = yes_no(c.attribute("Visible")) != Some(false) && yes_no(t.attribute("Visible")) != Some(false);
            d.display.tags.push(KeptTag {
                atom: i,
                name: name.chars().take(64).collect(),
                text: text_of(t).chars().take(64).collect(),
                offset: p * scale - d.atoms[i].p,
                size: size.clamp(1., 200.),
                visible,
                color: t
                    .attribute("color")
                    .or_else(|| t.descendants().find(|s| s.has_tag_name("s")).and_then(|s| s.attribute("color")))
                    .and_then(|v| crate::fidelity::table_color(v, &palette)),
            })
        }
    }
    // Bonds: shown stereo and attachment characters.
    for b in root.descendants().filter(|n| n.has_tag_name("b")) {
        let (Some(&x), Some(&y)) = (
            b.attribute("B").and_then(|v| map.get(v)),
            b.attribute("E").and_then(|v| map.get(v)),
        ) else {
            continue;
        };
        let Some(k) = d.find(x, y) else { continue };
        crate::node_display::read_bond(b, d, k);
        let shown = yes_no(b.attribute("ShowBondStereo"))
            .or_else(|| {
                b.children()
                    .any(|c| c.has_tag_name("objecttag") && c.attribute("Name") == Some("stereo"))
                    .then_some(true)
            })
            .or(doc_bonds.then_some(true));
        if shown.is_some() {
            d.meta_mut(k).stereo_shown = shown
        }
        let at = |key: &str| b.attribute(key).and_then(|v| v.trim().parse::<u8>().ok());
        let (begin, end) = (at("BeginAttach"), at("EndAttach"));
        if begin.is_some() || end.is_some() {
            // Bondpaper may store the bond reversed (wedge direction).
            let forward = d.bonds[k].0 == x;
            d.meta_mut(k).attach = if forward { [begin, end] } else { [end, begin] }
        }
    }
    // Atom maps from reaction steps.
    if !mapped_by_file {
        let mut next = d.atoms.iter().map(|a| a.map).max().unwrap_or(0);
        for step in root.descendants().filter(|n| n.has_tag_name("step")) {
            let list = |k: &str| -> Vec<&str> { step.attribute(k).unwrap_or("").split_whitespace().collect() };
            let (all, manual, auto) = (
                list("ReactionStepAtomMap"),
                list("ReactionStepAtomMapManual"),
                list("ReactionStepAtomMapAuto"),
            );
            let mut pairs: Vec<[&str; 2]> = all.chunks_exact(2).map(|c| [c[0], c[1]]).collect();
            for c in manual.chunks_exact(2).chain(auto.chunks_exact(2)) {
                if !pairs.contains(&[c[0], c[1]]) {
                    pairs.push([c[0], c[1]])
                }
            }
            for pair in pairs {
                let (Some(&r), Some(&p)) = (map.get(pair[0]), map.get(pair[1])) else { continue };
                if r == p || r >= d.atoms.len() || p >= d.atoms.len() {
                    continue;
                }
                let m = match (d.atoms[r].map, d.atoms[p].map) {
                    (0, 0) => {
                        if next == u16::MAX {
                            continue;
                        }
                        next += 1;
                        next
                    }
                    (0, m) | (m, _) => m,
                };
                let is_auto = auto.chunks_exact(2).any(|q| q == pair);
                for a in [r, p] {
                    d.atoms[a].map = m;
                    d.atoms[a].rxn.auto_map = is_auto
                }
            }
        }
    }
    crate::node_display::finish(d);
    // Linked captions.
    let doc = root.document();
    let note_of: HashMap<&str, usize> = objects
        .iter()
        .filter(|o| o.1 == Kind::Note)
        .filter_map(|&(node, _, i)| Some((doc.get_node(node)?.attribute("id")?, i)))
        .collect();
    let mut basis_ids = None;
    for c in root.descendants().filter(|n| n.has_tag_name("chemicalproperty")) {
        let Some(&note) = c.attribute("ChemicalPropertyDisplayID").and_then(|id| note_of.get(id.trim())) else {
            continue;
        };
        let Some(first) = c
            .attribute("BasisObjects")
            .unwrap_or("")
            .split_whitespace()
            .find_map(|id| map.get(id).copied())
        else {
            continue;
        };
        if note >= d.notes.len() || first >= d.atoms.len() || d.notes[note].2.link.is_some() {
            continue;
        }
        let prop = prop_from(c);
        let auto = match c.attribute("BondpaperActive") {
            Some(v) => yes_no(Some(v)) == Some(true),
            None => yes_no(c.attribute("ChemicalPropertyIsActive")) == Some(true) && prop != Prop::Kept,
        };
        let decimals = c
            .attribute("BondpaperDecimals")
            .and_then(|v| v.parse::<u8>().ok())
            .unwrap_or(2)
            .min(6);
        let at = d.notes[note].0;
        // R11-L: ChemDraw's basis, Name, type and IsActive as read.
        let ids = basis_ids.get_or_insert_with(|| crate::link_basis::Ids::new(root));
        let chem = crate::link_basis::read(c, d, ids, map, auto);
        let mut link = Link { prop, anchor: first, auto, decimals, at, absolute: None, kept: None, chem };
        link.anchor = crate::link_basis::first_atom(&link).filter(|&a| a < d.atoms.len()).unwrap_or(first);
        let basis_atoms = crate::link_basis::atoms(d, &link);
        let absolute = match c.attribute("PositioningType").map(str::trim) {
            Some("absolute") => Some(true),
            Some("offset") => Some(false),
            _ => None,
        };
        // R10-3: ChemDraw's reference point, kept while the molecule is unchanged.
        let kept = match (absolute, c.attribute("PositioningOffset").and_then(|v| {
            let v: Vec<f32> = v.split_whitespace().filter_map(|x| x.parse().ok()).collect();
            (v.len() == 2).then(|| vec2(v[0], v[1])).filter(|v| v.is_finite())
        })) {
            (Some(false), Some(off)) => crate::positioning::read(d, &basis_atoms, d.notes[note].baseline_anchor(d.style.caption), off * scale),
            _ => None,
        };
        d.notes[note].2.link = Some(Link { absolute, kept, ..link })
    }
}
/// True for a node whose inner fragment Bondpaper expanded (its id then
/// aliases an inner atom, and its label `<t>` describes the whole group).
fn expanded(n: roxmltree::Node, map: &HashMap<&str, usize>) -> bool {
    n.children()
        .filter(|c| c.has_tag_name("fragment"))
        .flat_map(|f| f.children())
        .any(|x| x.has_tag_name("n") && x.attribute("id").is_some_and(|id| map.contains_key(id)))
}

// ------------------------------------------------------------------ counts

/// Display attributes per feature, for `savefmt::losses`.
pub fn counts(d: &Doc) -> Vec<(usize, &'static str)> {
    vec![
        (d.notes.iter().filter(|c| !upright(&c.2.angle)).count(), "rotated captions"),
        (d.atoms.iter().filter(|a| !upright(&a.label_angle)).count(), "rotated atom labels"),
        (d.atoms.iter().filter(|a| a.label_fmt.align != LabelAlign::Auto).count(), "aligned atom labels"),
        (d.notes.iter().filter(|c| c.2.link.as_ref().is_some_and(|l| l.absolute.is_some())).count(), "linked caption positioning"),
        (
            d.atoms.iter().filter(|a| a.stereo_shown.is_some()).count()
                + d.bond_meta.iter().filter(|m| m.stereo_shown.is_some()).count(),
            "Show Stereochemistry settings",
        ),
        (d.arrows.iter().filter(|a| a.5.exact.is_some()).count(), "custom arrowheads"),
        (d.arrows.iter().filter(|a| a.5.line_width.is_some()).count(), "arrow line widths"),
        (usize::from(d.print.pages() > 1), "page tiling"),
        (d.notes.iter().filter(|c| c.2.link.is_some()).count(), "linked captions"),
        (d.display.tags.len(), "residue tags"),
        (d.figures.iter().filter(|f| !f.attrs.is_default()).count(), "bold or rounded shapes"),
        (
            usize::from(d.display.terminal_c || d.display.nonterminal_c || d.display.hide_h),
            "label display settings",
        ),
        // R8-T: wrap widths and label texts kept from ChemDraw.
        (d.notes.iter().filter(|c| c.2.wrap.is_some()).count(), "caption wrap widths"),
        ((0..d.atoms.len()).filter(|&i| crate::labeltext::current(d, i).is_some()).count(), "label texts"),
        // R8-4.
        (d.display.inner_labels.len(), "residue label alignments"),
        (d.arrows.iter().filter(|a| a.5.spacing.is_some()).count(), "arrow shaft spacings"),
        (crate::highlight_xml::count(d), "atom and bond highlight colours"),
        (usize::from(d.display.rxn_conditions), "numbered reaction conditions"),
    ]
}

/// Counts the corpus test compares: rotated texts, stacked/forced label
/// alignments, shown stereo, non-default head sizes, tiled pages and
/// linked properties of a drawing.
#[cfg(test)]
pub fn corpus_counts(d: &Doc) -> [usize; 6] {
    [
        d.notes.iter().filter(|c| !upright(&c.2.angle)).count()
            + d.atoms.iter().filter(|a| !upright(&a.label_angle)).count(),
        d.atoms.iter().filter(|a| a.label_fmt.align != LabelAlign::Auto).count(),
        d.atoms.iter().filter(|a| a.stereo_shown == Some(true)).count(),
        d.arrows.iter().filter(|a| a.5.exact.is_some_and(|g| g.size != 1000)).count(),
        usize::from(d.print.across > 1),
        d.notes.iter().filter(|c| c.2.link.as_ref().is_some_and(|l| l.prop != Prop::Compound)).count(),
    ]
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn rotation_units_and_wrapping() {
        assert_eq!(rotation_attr(54.), r#" RotationAngle="3538944""#);
        assert_eq!(rotation_attr(-72.), r#" RotationAngle="18874368""#);
        assert_eq!(rotation_attr(360.), "");
        let xml = r#"<t RotationAngle="18874368"/>"#;
        let doc = roxmltree::Document::parse(xml).unwrap();
        assert!((rotation_of(doc.root_element()) - 288.).abs() < 1e-3);
    }

    #[test]
    fn mapped_angle_turns_with_rotation_and_reads_after_a_mirror() {
        let rot = |p: V| Rot2::from_angle(30f32.to_radians()) * p;
        assert!((mapped_angle(0., vec2(5., 5.), &rot) - 30.).abs() < 1e-2);
        let flip = |p: V| vec2(-p.x, p.y);
        assert!(mapped_angle(0., vec2(5., 5.), &flip).abs() < 1e-2);
        assert!((mapped_angle(30., vec2(5., 5.), &flip) - 330.).abs() < 1e-2);
        let shift = |p: V| p + vec2(3., 4.);
        assert_eq!(mapped_angle(0., vec2(5., 5.), &shift), 0.);
    }

    #[test]
    fn head_geometry_follows_the_line_width() {
        let xml = r#"<CDXML BondLength="30" LineWidth="1"><page><arrow HeadSize="1500" ArrowheadCenterSize="1300" ArrowheadWidth="375"/></page></CDXML>"#;
        let doc = roxmltree::Document::parse(xml).unwrap();
        let a = doc.descendants().find(|n| n.has_tag_name("arrow")).unwrap();
        let g = head_geom(a).unwrap();
        // 15 pt long, 3.75 pt half width, at 30 pt per 48 units.
        assert!((g.length() * 30. / L - 15.).abs() < 1e-3);
        assert!((g.half_width() * 30. / L - 3.75).abs() < 1e-3);
        assert_eq!(g.attributes(0.), r#" HeadSize="1500" ArrowheadCenterSize="1300" ArrowheadWidth="375""#);
        // Bondpaper's own preset sizes stay presets.
        let xml = r#"<CDXML><page><arrow HeadSize="750"/></page></CDXML>"#;
        let doc = roxmltree::Document::parse(xml).unwrap();
        assert!(head_geom(doc.descendants().find(|n| n.has_tag_name("arrow")).unwrap()).is_none());
    }
}
