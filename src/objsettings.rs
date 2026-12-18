//! Object ▸ Object Settings… and Apply Object Settings from ▸ (R4-3).
//!
//! An atom or bond can carry an [`ObjStyle`]: drawing values (fixed bond
//! length, line and bold width, hash and bond spacing, margin width) that
//! override the document's Drawing settings for that object only. Bond
//! marks are built with the overriding style (`marks_per_bond`), label
//! clearance reads the atom's margin width (`atom_style`), new bonds drawn
//! from an atom use its fixed length (`length_at`), and CDXML carries the
//! values as `LineWidth`, `BoldWidth`, `HashSpacing`, `BondSpacing`,
//! `MarginWidth` and `BondLength` attributes on `<n>` and `<b>`.
//!
//! The text part of Object Settings writes the existing per-object text
//! formatting (atom `label_fmt`, caption `Format` and faces), and Colour
//! writes the existing per-object colours.
//!
//! After OK the user is asked whether new objects should use the settings
//! too. Yes also makes them the document settings; every other object keeps
//! its look because the old document values are written into it first. No
//! changes the selection only.
use crate::{
    captions::Face,
    docsettings::DocSettings,
    editor::Editor,
    model::*,
    render::Mark,
    selection::Selection,
    style::DrawingStyle,
};
use eframe::egui::{self, Color32, Context, Pos2, Stroke};
use serde::{Deserialize, Serialize};

const BOLD: u8 = 1;
const ITALIC: u8 = 2;
const UNDERLINE: u8 = 4;

/// Drawing values of one atom or bond that override the document.
#[derive(Clone, Copy, Debug, Default, PartialEq, Serialize, Deserialize)]
#[serde(default)]
pub struct ObjStyle {
    #[serde(skip_serializing_if = "Option::is_none")]
    pub bond_length: Option<f32>,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub stroke: Option<f32>,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub bold: Option<f32>,
    /// Hash spacing; 0 keeps the fixed line count.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub hash: Option<f32>,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub spacing: Option<f32>,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub margin_width: Option<f32>,
}
impl ObjStyle {
    pub fn is_empty(&self) -> bool {
        *self == Self::default()
    }
    /// `s` with the overriding values.
    pub fn apply(&self, mut s: DrawingStyle) -> DrawingStyle {
        if let Some(v) = self.bond_length {
            s.bond_length = v
        }
        if let Some(v) = self.stroke {
            s.stroke = v
        }
        if let Some(v) = self.bold {
            s.bold = v
        }
        if let Some(v) = self.hash {
            s.hash = v
        }
        if let Some(v) = self.spacing {
            s.spacing = v
        }
        if let Some(v) = self.margin_width {
            s.margin_width = v
        }
        s
    }
    /// The fields set in `o` replace ours.
    fn with(self, o: ObjStyle) -> Self {
        Self {
            bond_length: o.bond_length.or(self.bond_length),
            stroke: o.stroke.or(self.stroke),
            bold: o.bold.or(self.bold),
            hash: o.hash.or(self.hash),
            spacing: o.spacing.or(self.spacing),
            margin_width: o.margin_width.or(self.margin_width),
        }
    }
    /// Values of `s` for the fields set in `self`.
    fn values_of(&self, s: &DrawingStyle) -> Self {
        Self {
            bond_length: self.bond_length.map(|_| s.bond_length),
            stroke: self.stroke.map(|_| s.stroke),
            bold: self.bold.map(|_| s.bold),
            hash: self.hash.map(|_| s.hash),
            spacing: self.spacing.map(|_| s.spacing),
            margin_width: self.margin_width.map(|_| s.margin_width),
        }
    }
    /// Fields whose value differs between `a` and `b` (values from `b`).
    pub fn diff(a: &DrawingStyle, b: &DrawingStyle) -> Self {
        let ch = |x: f32, y: f32| ((x - y).abs() > 1e-4).then_some(y);
        Self {
            bond_length: ch(a.bond_length, b.bond_length),
            stroke: ch(a.stroke, b.stroke),
            bold: ch(a.bold, b.bold),
            hash: ch(a.hash, b.hash),
            spacing: ch(a.spacing, b.spacing),
            margin_width: ch(a.margin_width, b.margin_width),
        }
    }
    /// Values clamped to the Document Settings ranges.
    pub(crate) fn clamped(self) -> Self {
        let c = |v: Option<f32>, lo: f32, hi: f32| v.map(|v| v.clamp(lo, hi));
        Self {
            bond_length: c(self.bond_length, 10., 200.),
            stroke: c(self.stroke, 0.5, 4.),
            bold: c(self.bold, 1., 16.),
            hash: self.hash.map(|h| if h <= 0. { 0. } else { h.clamp(2., 24.) }),
            spacing: c(self.spacing, 3., 12.),
            margin_width: c(self.margin_width, 0., 24.),
        }
    }
}
/// Loading a `.bond` file: overrides stay inside the Document Settings
/// ranges (a tiny hash spacing or huge width would stall every frame).
pub fn sanitize(d: &mut Doc) {
    let fix = |o: &mut Option<ObjStyle>| *o = o.map(|s| s.clamped()).and_then(normalized);
    for a in &mut d.atoms {
        fix(&mut a.obj_style)
    }
    for m in &mut d.bond_meta {
        fix(&mut m.obj_style)
    }
}
fn normalized(o: ObjStyle) -> Option<ObjStyle> {
    (!o.is_empty()).then_some(o)
}

/// The drawing style of atom `i`: the document's with the atom's override.
pub fn atom_style(d: &Doc, i: usize) -> DrawingStyle {
    match d.atoms.get(i).and_then(|a| a.obj_style) {
        Some(o) => o.apply(d.style),
        None => d.style,
    }
}
/// The drawing style of bond `k`.
pub fn bond_style(d: &Doc, k: usize) -> DrawingStyle {
    match d.bond_meta.get(k).and_then(|m| m.obj_style) {
        Some(o) => o.apply(d.style),
        None => d.style,
    }
}
/// Fixed length of a bond drawn from the atom at `p` (or the document's).
pub fn length_at(d: &Doc, p: emath::Vec2) -> f32 {
    d.atoms
        .iter()
        .position(|a| a.obj_style.is_some_and(|o| o.bond_length.is_some()) && (a.p - p).length() < 0.5)
        .map_or(d.bond_length(), |i| atom_style(d, i).bond_length)
}

/// `bonds::marks_per_bond` with each bond drawn in its own style.
pub fn marks_per_bond(d: &Doc, visible: &dyn Fn(usize) -> bool) -> Vec<Vec<Mark>> {
    let mut per = crate::bonds::marks_per_bond(d, visible);
    let mut groups: Vec<(ObjStyle, Vec<usize>)> = vec![];
    for (k, m) in d.bond_meta.iter().enumerate().take(d.bonds.len()) {
        let Some(o) = m.obj_style.filter(|o| !o.is_empty()) else {
            continue;
        };
        match groups.iter_mut().find(|g| g.0 == o) {
            Some(g) => g.1.push(k),
            None => groups.push((o, vec![k])),
        }
    }
    for (o, ks) in groups {
        let mut alt = d.clone();
        alt.style = o.apply(d.style);
        let mut marks = crate::bonds::marks_per_bond(&alt, visible);
        let stroke = alt.style.stroke;
        let own_width = (stroke - d.style.stroke).abs() > 1e-4;
        for k in ks {
            let Some(m) = marks.get_mut(k) else { continue };
            let m = std::mem::take(m);
            per[k] = if own_width {
                // Lines carry no width: give them this bond's.
                m.into_iter()
                    .map(|x| match x {
                        Mark::Line(..) => crate::colors::tint(x, d.style.ink, stroke),
                        x => x,
                    })
                    .collect()
            } else {
                m
            }
        }
    }
    per
}

// ------------------------------------------------------------------- CDXML

fn attrs(o: &ObjStyle, d: &Doc) -> String {
    use crate::cdxml_doc::num;
    let k = d.style.scale;
    let mut s = String::new();
    if let Some(v) = o.bond_length {
        s += &format!(r#" BondLength="{}""#, num(v * k))
    }
    if let Some(v) = o.stroke {
        s += &format!(r#" LineWidth="{}""#, num(v * k))
    }
    if let Some(v) = o.bold {
        s += &format!(r#" BoldWidth="{}""#, num(v * k))
    }
    if let Some(v) = o.hash.filter(|h| *h > 0.) {
        s += &format!(r#" HashSpacing="{}""#, num(v * k))
    }
    if let Some(v) = o.spacing {
        // Per cent of the standard length, as the document's BondSpacing
        // and as `read_attrs` reads it (R12-W: was the object's own length,
        // so a bond with its own length and spacing changed on reading).
        s += &format!(r#" BondSpacing="{}""#, num(v / L * 100.))
    }
    if let Some(v) = o.margin_width {
        s += &format!(r#" MarginWidth="{}""#, num(v * k))
    }
    s
}
/// Object Settings attributes of `<n>` for atom `i` (leading space).
pub fn atom_cdxml(d: &Doc, i: usize) -> String {
    d.atoms[i].obj_style.map_or_else(String::new, |o| attrs(&o, d))
}
/// Object Settings attributes of `<b>` for bond `k` (leading space).
pub fn bond_cdxml(d: &Doc, k: usize) -> String {
    d.meta(k).obj_style.map_or_else(String::new, |o| attrs(&o, d))
}
/// Object Settings from the attributes of `<n>` or `<b>`; `scale` converts
/// points to drawing units. Values equal to the document's are not kept.
fn read_attrs(n: roxmltree::Node, scale: f32) -> Option<ObjStyle> {
    let root = n.document().root_element();
    let f = |node: roxmltree::Node, k: &str| node.attribute(k).and_then(|v| v.trim().parse::<f32>().ok()).filter(|v| v.is_finite());
    let own = |k: &str| {
        let v = f(n, k)?;
        match f(root, k) {
            Some(doc) if (doc - v).abs() < 1e-3 => None,
            _ => Some(v),
        }
    };
    let o = ObjStyle {
        bond_length: own("BondLength").map(|v| v * scale),
        stroke: own("LineWidth").map(|v| v * scale),
        bold: own("BoldWidth").map(|v| v * scale),
        hash: own("HashSpacing").map(|v| v * scale),
        spacing: own("BondSpacing").map(|v| v / 100. * L),
        margin_width: own("MarginWidth").map(|v| v * scale),
    }
    .clamped();
    normalized(o)
}
pub fn read_cdxml_atom(n: roxmltree::Node, a: &mut Atom, scale: f32) {
    a.obj_style = read_attrs(n, scale)
}
pub fn read_cdxml_bond(n: roxmltree::Node, d: &mut Doc, k: usize, scale: f32) {
    if let Some(o) = read_attrs(n, scale) {
        d.meta_mut(k).obj_style = Some(o)
    }
}
/// Document attributes of the `<CDXML>` root written by Bondpaper: the
/// document comment (leading space).
pub fn root_cdxml(d: &Doc) -> String {
    if d.comment.is_empty() {
        String::new()
    } else {
        format!(r#" Comment="{}""#, crate::files::escape(&d.comment))
    }
}
pub fn read_cdxml_root(root: roxmltree::Node, d: &mut Doc) {
    if let Some(c) = root.attribute("Comment") {
        d.comment = c.chars().filter(|c| !c.is_control() || *c == '\n').take(2000).collect()
    }
}

// ------------------------------------------------------------ the settings

/// The values shown in the Object Settings dialog.
#[derive(Clone, Debug, PartialEq)]
pub struct Values {
    pub style: DrawingStyle,
    pub label_font: Option<String>,
    pub label_size: f32,
    pub label_bold: bool,
    pub label_italic: bool,
    pub caption_font: Option<String>,
    pub caption_size: f32,
    pub caption_bold: bool,
    pub caption_italic: bool,
    pub color: [u8; 3],
    /// Biopolymer Display of the selected sequence (R13-4); `None` when no
    /// residue is selected.
    pub bio: Option<crate::biopoly::BioDisplay>,
}
/// What to change: only the fields that are set.
#[derive(Clone, Debug, Default, PartialEq)]
pub struct Patch {
    pub draw: ObjStyle,
    pub label_font: Option<Option<String>>,
    pub label_size: Option<f32>,
    pub label_bold: Option<bool>,
    pub label_italic: Option<bool>,
    pub caption_font: Option<Option<String>>,
    pub caption_size: Option<f32>,
    pub caption_bold: Option<bool>,
    pub caption_italic: Option<bool>,
    pub color: Option<[u8; 3]>,
}
impl Patch {
    pub fn is_empty(&self) -> bool {
        *self == Self::default()
    }
}

/// The selection's objects: atoms, bonds (selected, or with both atoms
/// selected) and captions.
fn targets(d: &Doc, sel: &Selection) -> (Vec<usize>, Vec<usize>, Vec<usize>) {
    let mut atoms: Vec<usize> = sel.atoms.iter().copied().filter(|&i| i < d.atoms.len()).collect();
    atoms.sort_unstable();
    atoms.dedup();
    let bonds = (0..d.bonds.len())
        .filter(|k| {
            sel.bonds.contains(k)
                || atoms.binary_search(&d.bonds[*k].0).is_ok() && atoms.binary_search(&d.bonds[*k].1).is_ok()
        })
        .collect();
    let mut notes: Vec<usize> = sel.notes.iter().copied().filter(|&k| k < d.notes.len()).collect();
    notes.sort_unstable();
    notes.dedup();
    (atoms, bonds, notes)
}
/// True when the selection holds something Object Settings can change.
pub fn applicable(d: &Doc, sel: &Selection) -> bool {
    let (a, b, n) = targets(d, sel);
    !(a.is_empty() && b.is_empty() && n.is_empty())
}

/// Current values of the first selected object (document values for the
/// parts it does not have).
pub fn values(d: &Doc, sel: &Selection) -> Values {
    let (atoms, bonds, notes) = targets(d, sel);
    let s = &d.doc_settings;
    let mut style = atoms.first().map_or(d.style, |&i| atom_style(d, i));
    if let Some(&k) = bonds.first() {
        let b = bond_style(d, k);
        style = DrawingStyle {
            stroke: b.stroke,
            bold: b.bold,
            hash: b.hash,
            spacing: b.spacing,
            ..style
        }
    }
    let atom = atoms.first().map(|&i| &d.atoms[i]);
    let label = atom.map(|a| &a.label_fmt);
    let face = notes.first().and_then(|&k| d.notes[k].faces().first().copied()).unwrap_or_default();
    let note = notes.first().map(|&k| &d.notes[k]);
    let color = atom
        .and_then(|a| a.color)
        .or_else(|| bonds.first().and_then(|&k| d.meta(k).color))
        .or(face.color.filter(|_| note.is_some()))
        .unwrap_or(d.style.ink);
    Values {
        style,
        label_font: label.and_then(|l| l.font.clone()).or_else(|| s.label_font.clone()),
        label_size: label.and_then(|l| l.size).unwrap_or(d.style.label),
        label_bold: label.map_or(s.label_bold, |l| l.flags & BOLD != 0 || s.label_bold),
        label_italic: label.map_or(s.label_italic, |l| l.flags & ITALIC != 0 || s.label_italic),
        caption_font: note.and_then(|n| n.2.font.clone()).or_else(|| s.caption_font.clone()),
        caption_size: face.size.unwrap_or(d.style.caption),
        caption_bold: face.flags & BOLD != 0,
        caption_italic: face.flags & ITALIC != 0,
        color,
        bio: crate::bio_display::chains_of(d, &atoms).first().map(|c| crate::bio_display::of_chain(d, c)),
    }
}
/// The fields changed between `a` and `b`.
pub fn diff(a: &Values, b: &Values) -> Patch {
    let ch = |x: f32, y: f32| ((x - y).abs() > 1e-4).then_some(y);
    let flag = |x: bool, y: bool| (x != y).then_some(y);
    Patch {
        draw: ObjStyle::diff(&a.style, &b.style),
        label_font: (a.label_font != b.label_font).then(|| b.label_font.clone()),
        label_size: ch(a.label_size, b.label_size),
        label_bold: flag(a.label_bold, b.label_bold),
        label_italic: flag(a.label_italic, b.label_italic),
        caption_font: (a.caption_font != b.caption_font).then(|| b.caption_font.clone()),
        caption_size: ch(a.caption_size, b.caption_size),
        caption_bold: flag(a.caption_bold, b.caption_bold),
        caption_italic: flag(a.caption_italic, b.caption_italic),
        color: (a.color != b.color).then_some(b.color),
    }
}
/// Every setting of a document or style sheet (`style`, `settings`), in
/// the units of `d` (so bonds print at the source's length).
pub fn patch_from(d: &Doc, style: &DrawingStyle, settings: &DocSettings) -> Patch {
    let f = style.scale / d.style.scale.max(1e-4);
    let len = style.bond_length * f;
    Patch {
        draw: ObjStyle {
            bond_length: Some(len),
            stroke: Some(style.stroke * f),
            bold: Some(style.bold * f),
            hash: Some(style.hash * f),
            spacing: Some(style.spacing / style.bond_length.max(1.) * len),
            margin_width: Some(style.margin_width * f),
        }
        .clamped(),
        label_font: Some(settings.label_font.clone()),
        label_size: Some((style.label * f).clamp(1., 512.)),
        label_bold: Some(settings.label_bold),
        label_italic: Some(settings.label_italic),
        caption_font: Some(settings.caption_font.clone()),
        caption_size: Some((style.caption * f).clamp(1., 512.)),
        caption_bold: None,
        caption_italic: None,
        color: None,
    }
}

/// Scales each connected part of the selected atoms about its centre so
/// its bonds get length `len` (from the part's current fixed length).
fn rescale(d: &mut Doc, atoms: &[usize], len: f32) {
    let mut done = vec![false; d.atoms.len()];
    for &start in atoms {
        if done[start] {
            continue;
        }
        let part: Vec<usize> = d.component(start).into_iter().filter(|i| atoms.binary_search(i).is_ok()).collect();
        for &i in &part {
            done[i] = true
        }
        let old = atom_style(d, start).bond_length;
        if (old - len).abs() < 1e-3 || old <= 0. {
            continue;
        }
        let c = part.iter().fold(emath::Vec2::ZERO, |s, &i| s + d.atoms[i].p) / part.len() as f32;
        for &i in &part {
            d.atoms[i].p = c + (d.atoms[i].p - c) * (len / old)
        }
    }
}
fn set_flag(flags: &mut u8, bit: u8, on: bool) {
    if on {
        *flags |= bit
    } else {
        *flags &= !bit
    }
}

/// Object Settings: applies `p` to the selection. With `future`, the
/// changed values also become the document settings, and every other object
/// keeps its present look.
pub fn apply(d: &mut Doc, sel: &Selection, p: &Patch, future: bool) {
    let (atoms, bonds, notes) = targets(d, sel);
    let old = d.clone();
    let draw = p.draw.clamped();
    if let Some(len) = draw.bond_length {
        rescale(d, &atoms, len)
    }
    if !draw.is_empty() {
        for &i in &atoms {
            let o = d.atoms[i].obj_style.unwrap_or_default().with(draw);
            d.atoms[i].obj_style = normalized(o)
        }
        for &k in &bonds {
            let m = d.meta_mut(k);
            m.obj_style = normalized(m.obj_style.unwrap_or_default().with(draw))
        }
    }
    for &i in &atoms {
        let l = &mut d.atoms[i].label_fmt;
        if let Some(f) = &p.label_font {
            l.font = f.clone()
        }
        if let Some(s) = p.label_size {
            l.size = Some(s)
        }
        if let Some(b) = p.label_bold {
            set_flag(&mut l.flags, BOLD, b)
        }
        if let Some(b) = p.label_italic {
            set_flag(&mut l.flags, ITALIC, b)
        }
        if let Some(c) = p.color {
            d.atoms[i].color = Some(c)
        }
    }
    if let Some(c) = p.color {
        for &k in &bonds {
            d.meta_mut(k).color = Some(c)
        }
    }
    for &k in &notes {
        let c = &mut d.notes[k];
        if let Some(f) = &p.caption_font {
            c.2.font = f.clone()
        }
        let mut faces = c.faces();
        for face in &mut faces {
            if let Some(s) = p.caption_size {
                face.size = Some(s)
            }
            if let Some(b) = p.caption_bold {
                set_flag(&mut face.flags, BOLD, b)
            }
            if let Some(b) = p.caption_italic {
                set_flag(&mut face.flags, ITALIC, b)
            }
            if let Some(rgb) = p.color {
                face.color = Some(rgb)
            }
        }
        c.set_faces(&faces)
    }
    if future {
        make_default(d, &old, (&atoms, &bonds, &notes), p, draw)
    }
}

/// Yes in the Object Settings prompt: the patch becomes the document
/// settings, and objects outside the selection get the old document values
/// for what changed.
fn make_default(d: &mut Doc, old: &Doc, (atoms, bonds, notes): (&[usize], &[usize], &[usize]), p: &Patch, draw: ObjStyle) {
    // The old document values of what changes.
    let changed = ObjStyle::diff(&old.style, &draw.apply(old.style));
    let keep = changed.values_of(&old.style);
    if !keep.is_empty() {
        for i in (0..d.atoms.len()).filter(|i| atoms.binary_search(i).is_err()) {
            let o = d.atoms[i].obj_style.unwrap_or_default();
            d.atoms[i].obj_style = normalized(keep.with(o))
        }
        for k in (0..d.bonds.len()).filter(|k| !bonds.contains(k)) {
            let m = d.meta_mut(k);
            m.obj_style = normalized(keep.with(m.obj_style.unwrap_or_default()))
        }
    }
    d.style = draw.apply(d.style);
    let s = old.doc_settings.clone();
    fn others(n: usize, mine: &[usize]) -> impl Iterator<Item = usize> + '_ {
        (0..n).filter(move |k| !mine.contains(k))
    }
    // Atom labels.
    if let Some(f) = &p.label_font {
        for i in others(d.atoms.len(), atoms) {
            let l = &mut d.atoms[i].label_fmt;
            if l.font.is_none() {
                l.font = Some(s.label_font.clone().unwrap_or_else(|| "Arial".into()))
            }
        }
        d.doc_settings.label_font = f.clone()
    }
    if let Some(size) = p.label_size {
        for i in others(d.atoms.len(), atoms) {
            let l = &mut d.atoms[i].label_fmt;
            l.size = l.size.or(Some(old.style.label))
        }
        d.style.label = size.clamp(6., 48.)
    }
    for (value, bit, doc) in [(p.label_bold, BOLD, s.label_bold), (p.label_italic, ITALIC, s.label_italic)] {
        let Some(on) = value else { continue };
        if doc && !on {
            // The old document face stays on the other labels.
            for i in others(d.atoms.len(), atoms) {
                d.atoms[i].label_fmt.flags |= bit
            }
        }
        if bit == BOLD {
            d.doc_settings.label_bold = on
        } else {
            d.doc_settings.label_italic = on
        }
    }
    // Captions.
    if let Some(f) = &p.caption_font {
        for k in others(d.notes.len(), notes) {
            let c = &mut d.notes[k].2;
            if c.font.is_none() {
                c.font = Some(s.caption_font.clone().unwrap_or_else(|| "Arial".into()))
            }
        }
        d.doc_settings.caption_font = f.clone()
    }
    if let Some(size) = p.caption_size {
        for k in others(d.notes.len(), notes) {
            let c = &mut d.notes[k];
            let mut faces = c.faces();
            for face in &mut faces {
                face.size = face.size.or(Some(old.style.caption))
            }
            c.set_faces(&faces)
        }
        d.style.caption = size.clamp(6., 48.)
    }
    // Colour: the new foreground; other objects keep the old one.
    if let Some(rgb) = p.color {
        let ink = old.style.ink;
        for i in others(d.atoms.len(), atoms) {
            d.atoms[i].color.get_or_insert(ink);
        }
        for k in (0..d.bonds.len()).filter(|k| !bonds.contains(k)) {
            d.meta_mut(k).color.get_or_insert(ink);
        }
        for k in others(d.notes.len(), notes) {
            let c = &mut d.notes[k];
            let mut faces: Vec<Face> = c.faces();
            for face in &mut faces {
                face.color.get_or_insert(ink);
            }
            c.set_faces(&faces)
        }
        for a in &mut d.arrows {
            a.5.color.get_or_insert(ink);
        }
        d.style.ink = rgb
    }
}

/// Apply Object Settings from ▸ Current Document: the selection drops its
/// own drawing values, label faces and caption faces and follows the
/// document again (rescaled to the document's fixed length).
pub fn apply_document(d: &mut Doc, sel: &Selection) {
    let (atoms, bonds, notes) = targets(d, sel);
    rescale(d, &atoms, d.style.bond_length);
    for &i in &atoms {
        let a = &mut d.atoms[i];
        a.obj_style = None;
        a.label_fmt.font = None;
        a.label_fmt.size = None;
        a.label_fmt.flags &= !(BOLD | ITALIC | UNDERLINE);
    }
    // Sequences follow the document's Biopolymer Display again (R13-4).
    crate::bio_display::clear_own(d, &atoms);
    for &k in &bonds {
        if let Some(m) = d.bond_meta.get_mut(k) {
            m.obj_style = None
        }
    }
    for &k in &notes {
        let c = &mut d.notes[k];
        c.2.font = None;
        let mut faces = c.faces();
        for face in &mut faces {
            face.size = None
        }
        c.set_faces(&faces)
    }
}

// ------------------------------------------------------------------ editor

/// Where Apply Object Settings from ▸ takes the settings.
#[derive(Clone, Debug, PartialEq)]
pub enum Source {
    Document,
    /// A saved style sheet (`stylesheets::dir`) by file path.
    Sheet(std::path::PathBuf),
    /// A drawing or style sheet chosen in a file dialog.
    Other,
}
#[derive(Clone, Debug, PartialEq)]
enum Pending {
    Patch(Patch),
    Document,
}
#[derive(Clone, Copy, Debug, Default, PartialEq)]
enum Tab {
    #[default]
    Drawing,
    Labels,
    Captions,
    Color,
    /// Biopolymer Display (R13-4).
    Bio,
}
/// Per-tab Object Settings state (`Editor::objset`).
#[derive(Default)]
pub struct ObjState {
    dialog: Option<(Values, Values, Tab)>,
    prompt: Option<(Pending, String)>,
    /// Prompt for Comment before a save: (comment, Save As).
    pub comment: Option<(String, bool)>,
}

impl Editor {
    /// Object ▸ Object Settings…
    pub fn open_object_settings(&mut self) {
        if !applicable(&self.doc, &self.selection) {
            self.status = "Select atoms, bonds or captions first".into();
            return;
        }
        let v = values(&self.doc, &self.selection);
        self.objset.dialog = Some((v.clone(), v, Tab::Drawing))
    }
    /// Object Settings opened on its Biopolymer Display tab (the residue
    /// menu, R13-4).
    pub fn open_object_settings_bio(&mut self) {
        self.open_object_settings();
        if let Some(x) = self.objset.dialog.as_mut().filter(|x| x.0.bio.is_some()) {
            x.2 = Tab::Bio
        }
    }
    /// The Biopolymer Display tab is showing (tests).
    #[cfg(test)]
    pub fn object_settings_bio_open(&self) -> bool {
        self.objset.dialog.as_ref().is_some_and(|x| x.2 == Tab::Bio)
    }
    /// Runs a confirmed Object Settings change (`future`: the prompt's Yes).
    fn finish_object_settings(&mut self, pending: Pending, future: bool) {
        let mut d = self.doc.clone();
        match pending {
            Pending::Patch(p) => apply(&mut d, &self.selection, &p, future),
            Pending::Document => apply_document(&mut d, &self.selection),
        }
        self.cmds.action = Some("Object Settings".into());
        self.change(d)
    }
    /// Object Settings applied directly (tests).
    #[cfg(test)]
    pub fn object_settings(&mut self, p: &Patch, future: bool) {
        self.finish_object_settings(Pending::Patch(p.clone()), future)
    }
    /// True while the Object Settings dialog is open.
    #[cfg(test)]
    pub fn object_settings_open(&self) -> bool {
        self.objset.dialog.is_some()
    }
    /// True while the "new objects too?" question waits for an answer.
    #[cfg(test)]
    pub fn object_prompt_open(&self) -> bool {
        self.objset.prompt.is_some()
    }
    /// Answers the question: Some(true) Yes (selection and new objects),
    /// Some(false) No (selection only), None Cancel.
    pub fn answer_object_prompt(&mut self, answer: Option<bool>) {
        if let Some((pending, _)) = self.objset.prompt.take() {
            if let Some(future) = answer {
                self.finish_object_settings(pending, future)
            }
        }
    }
    /// The dialog's OK with the edited values `v` (tests and the window).
    pub fn object_settings_ok(&mut self, v: &Values) {
        if let Some((initial, ..)) = self.objset.dialog.take() {
            // The sequence's own Biopolymer Display (R13-4).
            if let (Some(a), Some(b)) = (&initial.bio, &v.bio) {
                if a != b && b.valid() {
                    let mut d = self.doc.clone();
                    let chains = crate::bio_display::chains_of(&d, &self.selection.atoms);
                    let gone = crate::bio_display::apply_to_chains(&mut d, &chains, b.clone());
                    self.selection.atoms = crate::bio_display::renumbered(&self.selection.atoms, &gone);
                    self.selection.bonds.clear();
                    self.cmds.action = Some("Object Settings".into());
                    self.change(d)
                }
            }
            let p = diff(&initial, v);
            if !p.is_empty() {
                self.objset.prompt = Some((Pending::Patch(p), "this dialog".into()))
            }
        }
    }
    /// Apply Object Settings from ▸ `src`: asks whether new objects should
    /// use the settings too.
    pub fn apply_object_settings_from(&mut self, src: Source) {
        if !applicable(&self.doc, &self.selection) {
            self.status = "Select atoms, bonds or captions first".into();
            return;
        }
        let loaded = match src {
            Source::Document => {
                self.objset.prompt = Some((Pending::Document, "the current document".into()));
                return;
            }
            Source::Sheet(path) => crate::stylesheets::StyleSheet::load(&path).map(|s| (s.name, s.style, s.settings)),
            Source::Other => {
                let Some(path) = crate::docstyle::dialog()
                    .add_filter("Drawing or style sheet", &["bond", "cdxml", "cdx", "json"])
                    .pick_file()
                else {
                    return;
                };
                load_settings(&path)
            }
        };
        match loaded {
            Ok((name, style, settings)) => {
                let p = patch_from(&self.doc, &style, &settings);
                self.objset.prompt = Some((Pending::Patch(p), name))
            }
            Err(e) => self.error = Some(e),
        }
    }
    /// Apply Object Settings from ▸ panel: the saved style sheets.
    pub fn object_sheets_menu(&mut self, ui: &mut egui::Ui) {
        let sheets = crate::stylesheets::dir().map(|d| crate::stylesheets::list_in(&d)).unwrap_or_default();
        if sheets.is_empty() {
            ui.add_enabled(false, egui::Button::new("(no saved style sheets)"));
        }
        for (name, path) in sheets {
            if ui.button(name).clicked() {
                ui.close_menu();
                self.apply_object_settings_from(Source::Sheet(path))
            }
        }
    }
    /// Object Settings dialog, the new-objects prompt and the Prompt for
    /// Comment dialog.
    pub fn objsettings_ui(&mut self, ctx: &Context) {
        self.comment_ui(ctx);
        if let Some((_, from)) = self.objset.prompt.clone() {
            let mut answer = None;
            egui::Window::new("Object Settings ")
                .collapsible(false)
                .resizable(false)
                .anchor(egui::Align2::CENTER_CENTER, [0., 0.])
                .show(ctx, |ui| {
                    ui.label(format!("Apply the settings of {from} to the selection."));
                    ui.label("Should new objects use these settings too?");
                    ui.horizontal(|ui| {
                        if ui.button("Yes").on_hover_text("Selection and new objects").clicked() {
                            answer = Some(Some(true))
                        }
                        if ui.button("No").on_hover_text("Selection only").clicked() {
                            answer = Some(Some(false))
                        }
                        if ui.button("Cancel").clicked() {
                            answer = Some(None)
                        }
                    });
                });
            if let Some(a) = answer {
                self.answer_object_prompt(a)
            }
        }
        let Some((initial, mut v, mut tab)) = self.objset.dialog.take() else {
            return;
        };
        let mut open = true;
        let mut close = None;
        let unit = crate::docstyle::prefs().unit;
        let k = self.doc.style.scale.max(1e-4);
        egui::Window::new("Object Settings")
            .open(&mut open)
            .collapsible(false)
            .resizable(false)
            .show(ctx, |ui| {
                ui.horizontal(|ui| {
                    for (t, name) in [
                        (Tab::Drawing, "Drawing"),
                        (Tab::Labels, "Atom Labels"),
                        (Tab::Captions, "Captions"),
                        (Tab::Color, "Color"),
                        (Tab::Bio, "Biopolymer Display"),
                    ] {
                        if t != Tab::Bio || v.bio.is_some() {
                            ui.selectable_value(&mut tab, t, name);
                        }
                    }
                });
                ui.separator();
                let s = &mut v.style;
                let per = k / unit.points();
                let length = |ui: &mut egui::Ui, label: &str, value: &mut f32, lo: f32, hi: f32| {
                    ui.label(label);
                    let mut shown = *value * per;
                    ui.add(
                        egui::DragValue::new(&mut shown)
                            .range(lo * per..=hi * per)
                            .speed(0.01 * per.max(0.01))
                            .fixed_decimals(3)
                            .suffix(format!(" {}", unit.name())),
                    );
                    *value = (shown / per.max(1e-6)).clamp(lo, hi);
                    ui.end_row();
                };
                match tab {
                    Tab::Drawing => {
                        egui::Grid::new("objset_drawing").num_columns(2).show(ui, |ui| {
                            length(ui, "Fixed length", &mut s.bond_length, 10., 200.);
                            length(ui, "Line width", &mut s.stroke, 0.5, 4.);
                            length(ui, "Bold width", &mut s.bold, 1., 16.);
                            length(ui, "Margin width", &mut s.margin_width, 0., 24.);
                            ui.label("Bond spacing");
                            let mut pct = s.spacing / s.bond_length.max(1.) * 100.;
                            ui.add(egui::DragValue::new(&mut pct).range(1.0..=40.).suffix(" % of length"));
                            s.spacing = (pct * s.bond_length / 100.).clamp(3., 12.);
                            ui.end_row();
                            ui.label("Hash spacing");
                            ui.horizontal(|ui| {
                                let mut fixed = s.hash == 0.;
                                ui.checkbox(&mut fixed, "Fixed count");
                                if fixed {
                                    s.hash = 0.
                                } else {
                                    if s.hash == 0. {
                                        s.hash = 4.
                                    }
                                    ui.add(egui::DragValue::new(&mut s.hash).range(2.0..=24.).speed(0.05));
                                }
                            });
                            ui.end_row();
                        });
                        ui.small("Changing the fixed length rescales the selected structures.");
                    }
                    Tab::Labels => {
                        egui::Grid::new("objset_labels").num_columns(2).show(ui, |ui| {
                            ui.label("Font");
                            crate::textfmt::font_combo(ui, "objset_label_font", &mut v.label_font);
                            ui.end_row();
                            ui.label("Size");
                            ui.add(egui::DragValue::new(&mut v.label_size).range(6.0..=48.).suffix(" pt"));
                            ui.end_row();
                            ui.label("Style");
                            ui.horizontal(|ui| {
                                ui.checkbox(&mut v.label_bold, "Bold");
                                ui.checkbox(&mut v.label_italic, "Italic");
                            });
                            ui.end_row();
                        });
                    }
                    Tab::Captions => {
                        egui::Grid::new("objset_captions").num_columns(2).show(ui, |ui| {
                            ui.label("Font");
                            crate::textfmt::font_combo(ui, "objset_caption_font", &mut v.caption_font);
                            ui.end_row();
                            ui.label("Size");
                            ui.add(egui::DragValue::new(&mut v.caption_size).range(6.0..=48.).suffix(" pt"));
                            ui.end_row();
                            ui.label("Style");
                            ui.horizontal(|ui| {
                                ui.checkbox(&mut v.caption_bold, "Bold");
                                ui.checkbox(&mut v.caption_italic, "Italic");
                            });
                            ui.end_row();
                        });
                    }
                    Tab::Color => {
                        ui.horizontal(|ui| {
                            ui.color_edit_button_srgb(&mut v.color);
                            ui.label("Color of the selected objects");
                        });
                    }
                    Tab::Bio => {
                        if let Some(b) = v.bio.as_mut() {
                            crate::bio_display::settings_ui(ui, b, true)
                        }
                    }
                }
                ui.separator();
                ui.horizontal(|ui| {
                    if ui.button("OK").clicked() {
                        close = Some(true)
                    }
                    if ui.button("Cancel").clicked() {
                        close = Some(false)
                    }
                });
            });
        match close {
            Some(true) => {
                self.objset.dialog = Some((initial, v.clone(), tab));
                self.object_settings_ok(&v)
            }
            Some(false) => {}
            None if open => self.objset.dialog = Some((initial, v, tab)),
            None => {}
        }
    }
}

/// Settings of a drawing or style sheet file: (name, style, settings).
fn load_settings(path: &std::path::Path) -> crate::files::Result<(String, DrawingStyle, DocSettings)> {
    let name = path.file_name().map_or_else(String::new, |n| n.to_string_lossy().into_owned());
    if path.extension().is_some_and(|e| e.eq_ignore_ascii_case("json")) {
        let s = crate::stylesheets::StyleSheet::load(path)?;
        return Ok((s.name, s.style, s.settings));
    }
    let d = crate::shell::read_doc(path)?;
    Ok((name, d.style, d.doc_settings))
}

// ------------------------------------------------------- canvas overlays

/// Building/Display ▸ 35 mm slide guides: a 7 × 10.5 in (2:3) frame centred
/// on the page, drawn on the canvas only.
pub fn slide_guides(d: &Doc) -> egui::Rect {
    let page = crate::docstyle::page_rect(d);
    let k = d.style.scale.max(1e-4);
    let (w, h) = (7. * 72. / k, 10.5 * 72. / k);
    let (w, h) = if page.width() > page.height() { (h, w) } else { (w, h) };
    egui::Rect::from_center_size(page.center(), egui::vec2(w, h))
}
/// Canvas overlays of the R4-3 preferences: 35 mm slide guides, and atom-map
/// numbers while the map tool is active when they are not always shown.
pub fn paint(e: &Editor, d: &Doc, painter: &egui::Painter, o: Pos2, z: f32) {
    let (guides, maps) = crate::prefs::lookup(|p| (p.slide_guides, p.show_atom_map));
    if guides {
        let r = slide_guides(d);
        let r = egui::Rect::from_min_max(o + r.min.to_vec2() * z, o + r.max.to_vec2() * z);
        let c = Color32::from_rgb(120, 170, 220);
        let s = Stroke::new(1., c);
        painter.extend(egui::Shape::dashed_line(
            &[r.left_top(), r.right_top(), r.right_bottom(), r.left_bottom(), r.left_top()],
            s,
            6.,
            4.,
        ));
    }
    if !maps && e.tool == crate::editor::Tool::AtomMap {
        for m in map_marks(d) {
            m.paint(painter, o, z, d.style.color(), d.style.stroke, false)
        }
    }
}
/// Atom-map number marks (`render.rs` draws them in `base_marks` when the
/// Always display preference is on).
pub fn map_marks(d: &Doc) -> Vec<Mark> {
    let mut out = vec![];
    for (i, a) in d.atoms.iter().enumerate() {
        if a.map == 0 {
            continue;
        }
        let down = emath::vec2(0., 1.);
        let mut directions = vec![down, emath::vec2(0., -1.), emath::vec2(0.7, 0.8), emath::vec2(-0.7, 0.8)];
        if a.q != 0 || a.isotope != 0 || !a.radical.absent() {
            directions.remove(1);
        }
        let score = |dir: emath::Vec2| {
            d.bonds
                .iter()
                .filter(|b| b.0 == i || b.1 == i)
                .map(|b| (d.atoms[b.0 + b.1 - i].p - a.p).normalized().dot(dir.normalized()))
                .fold(-1f32, f32::max)
        };
        let dir = directions
            .into_iter()
            .min_by(|x, y| score(*x).total_cmp(&score(*y)))
            .unwrap_or(down);
        out.push(Mark::Text(
            a.p + dir * 19.,
            format!(":{}", a.map),
            11.,
            Color32::from_rgb(0, 117, 115),
        ));
    }
    out
}
