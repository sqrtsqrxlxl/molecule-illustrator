//! Document style presets, persisted application preferences, rulers and the
//! page outline shown on the canvas.
//!
//! Drawings are always edited at the model bond length `L`. A preset fixes the
//! printed size through `DrawingStyle::scale` (points per drawing unit) and
//! expresses line widths, spacings and label sizes in drawing units so that
//! they print at the preset's point sizes.
use crate::{
    editor::Editor,
    files::Result,
    model::{Doc, L},
    selection::Selection,
    style::{DrawingStyle, Paper},
};
use eframe::egui::*;
use serde::{Deserialize, Serialize};
use std::{
    path::{Path, PathBuf},
    sync::Mutex,
};

/// A named document style. Lengths are printed points.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Preset {
    pub name: &'static str,
    pub bond_pt: f32,
    pub line_pt: f32,
    pub bold_pt: f32,
    /// Multiple-bond spacing as a fraction of the bond length.
    pub spacing: f32,
    /// Distance between hash lines; 0 keeps Bondpaper's fixed line count.
    pub hash_pt: f32,
    pub label_pt: f32,
    pub caption_pt: f32,
    /// Label and caption faces (empty: Arial), foreground and background
    /// colours and paper of the generated journal styles (WP-G).
    pub label_font: &'static str,
    pub caption_font: &'static str,
    pub ink: Option<[u8; 3]>,
    pub background: Option<[u8; 3]>,
    pub paper: Option<Paper>,
    /// Show carbon labels (R4-4: "Show Terminal Carbon Labels"); `None`
    /// keeps the document's choice.
    pub show_c: Option<bool>,
}

const BASE: Preset = Preset {
    name: "",
    bond_pt: 30.,
    line_pt: 1.,
    bold_pt: 2.,
    spacing: 0.12,
    hash_pt: 2.7,
    label_pt: 10.,
    caption_pt: 10.,
    label_font: "",
    caption_font: "",
    ink: None,
    background: None,
    paper: None,
    show_c: None,
};

/// Built-in presets. The ACS 1996 values follow the widely published ACS
/// structure-drawing settings; the other journal styles are compact
/// approximations, so check the publisher's current author guidelines.
pub const PRESETS: &[Preset] = &[
    Preset {
        name: "ACS Document 1996",
        bond_pt: 14.4,
        line_pt: 0.6,
        bold_pt: 2.0,
        spacing: 0.18,
        hash_pt: 2.5,
        label_pt: 10.,
        caption_pt: 10.,
        ..BASE
    },
    Preset {
        name: "New Document",
        bond_pt: 30.,
        line_pt: 1.0,
        bold_pt: 4.0,
        spacing: 0.2,
        hash_pt: 2.7,
        label_pt: 10.,
        caption_pt: 10.,
        ..BASE
    },
    Preset {
        name: "RSC style",
        bond_pt: 16.,
        line_pt: 0.75,
        bold_pt: 2.4,
        spacing: 0.2,
        hash_pt: 2.6,
        label_pt: 9.,
        caption_pt: 9.,
        ..BASE
    },
    Preset {
        name: "Wiley style",
        bond_pt: 17.,
        line_pt: 0.7,
        bold_pt: 2.2,
        spacing: 0.18,
        hash_pt: 2.5,
        label_pt: 9.5,
        caption_pt: 9.5,
        ..BASE
    },
    Preset {
        name: "Bondpaper default",
        bond_pt: 48.,
        line_pt: 1.8,
        bold_pt: 5.,
        spacing: 5. / 48.,
        hash_pt: 0.,
        label_pt: 18.,
        caption_pt: 18.,
        ..BASE
    },
    // Generated journal and presentation styles (features inventory sec. 10).
    Preset {
        name: "New Slide",
        bond_pt: 30.,
        line_pt: 1.6,
        bold_pt: 4.,
        spacing: 0.15,
        hash_pt: 2.7,
        label_pt: 12.,
        caption_pt: 16.,
        caption_font: "Times New Roman",
        ..BASE
    },
    Preset {
        name: "Dark Mode",
        bond_pt: 14.4,
        line_pt: 0.6,
        bold_pt: 2.,
        spacing: 0.18,
        hash_pt: 2.5,
        label_pt: 10.,
        caption_pt: 10.,
        ink: Some([236, 240, 246]),
        background: Some([30, 34, 42]),
        ..BASE
    },
    Preset {
        name: "J. Mol. Mod. 1 Column",
        bond_pt: 14.4,
        line_pt: 0.6,
        bold_pt: 2.,
        spacing: 0.18,
        hash_pt: 2.5,
        label_pt: 10.,
        caption_pt: 10.,
        label_font: "Times New Roman",
        caption_font: "Times New Roman",
        ..BASE
    },
    Preset {
        name: "J. Mol. Mod. 2 Column",
        bond_pt: 14.4,
        line_pt: 0.6,
        bold_pt: 2.,
        spacing: 0.18,
        hash_pt: 2.5,
        label_pt: 10.,
        caption_pt: 10.,
        label_font: "Times New Roman",
        caption_font: "Times New Roman",
        ..BASE
    },
    Preset {
        name: "SYNTHESIS/SYNLETT",
        bond_pt: 17.,
        line_pt: 0.6,
        bold_pt: 2.,
        spacing: 0.18,
        hash_pt: 2.5,
        label_pt: 9.,
        caption_pt: 9.,
        paper: Some(Paper::A4),
        ..BASE
    },
    // R4-4 presets. Phytomedicine (20 pt bond, 1.33 pt bold) and New A4
    // Document (the New Document values on A4) use the published numbers;
    // the remaining values are approximations, so check the publisher's
    // current author guidelines.
    Preset {
        name: "Nature Research",
        bond_pt: 14.4,
        line_pt: 0.6,
        bold_pt: 2.,
        spacing: 0.18,
        hash_pt: 2.5,
        label_pt: 8.,
        caption_pt: 8.,
        ..BASE
    },
    Preset {
        name: "Adv. Synth. Catal.",
        bond_pt: 17.,
        line_pt: 0.75,
        bold_pt: 2.6,
        spacing: 0.18,
        hash_pt: 2.5,
        label_pt: 9.,
        caption_pt: 9.,
        ..BASE
    },
    Preset {
        name: "J. Het. Chem.",
        bond_pt: 15.,
        line_pt: 0.6,
        bold_pt: 2.,
        spacing: 0.18,
        hash_pt: 2.5,
        label_pt: 9.,
        caption_pt: 9.,
        label_font: "Times New Roman",
        caption_font: "Times New Roman",
        ..BASE
    },
    Preset {
        name: "Science of Synthesis",
        bond_pt: 17.,
        line_pt: 0.6,
        bold_pt: 2.,
        spacing: 0.18,
        hash_pt: 2.5,
        label_pt: 8.5,
        caption_pt: 8.5,
        paper: Some(Paper::A4),
        ..BASE
    },
    Preset {
        name: "New A4 Document",
        bond_pt: 30.,
        line_pt: 1.,
        bold_pt: 2.,
        spacing: 0.12,
        hash_pt: 2.7,
        label_pt: 10.,
        caption_pt: 12.,
        caption_font: "Times New Roman",
        paper: Some(Paper::A4),
        ..BASE
    },
    Preset {
        name: "Phytomedicine",
        bond_pt: 20.,
        line_pt: 0.6,
        bold_pt: 1.33,
        spacing: 0.18,
        hash_pt: 2.5,
        label_pt: 10.,
        caption_pt: 10.,
        ..BASE
    },
    Preset {
        name: "Show Terminal Carbon Labels",
        bond_pt: 14.4,
        line_pt: 0.6,
        bold_pt: 2.,
        spacing: 0.18,
        hash_pt: 2.5,
        label_pt: 10.,
        caption_pt: 10.,
        show_c: Some(true),
        ..BASE
    },
    Preset {
        name: "Helv. Chim. Acta",
        bond_pt: 17.,
        line_pt: 0.54,
        bold_pt: 2.9,
        spacing: 0.18,
        hash_pt: 2.5,
        label_pt: 9.,
        caption_pt: 9.,
        ..BASE
    },
];

/// Column width of the J. Mol. Mod. styles, in points (8.5 / 17 cm); the
/// page definition limits the printed width to it.
pub fn column_def(name: &str) -> Option<crate::pagedef::PageDef> {
    match name {
        "J. Mol. Mod. 1 Column" => Some(crate::pagedef::PageDef::Reaction1),
        "J. Mol. Mod. 2 Column" => Some(crate::pagedef::PageDef::Reaction2),
        _ => None,
    }
}

/// The preset a style was made with; presets that also fix the carbon
/// labels win over those that leave them alone.
pub fn current_preset(s: &DrawingStyle) -> Option<&'static Preset> {
    PRESETS
        .iter()
        .filter(|p| p.matches(s))
        .min_by_key(|p| p.show_c.is_none())
}
pub fn preset(name: &str) -> Option<&'static Preset> {
    PRESETS.iter().find(|p| p.name == name)
}

impl Preset {
    /// The drawing style this preset produces, keeping ink, carbon display and
    /// output options from `base`.
    pub fn style(&self, base: DrawingStyle) -> DrawingStyle {
        let f = L / self.bond_pt;
        DrawingStyle {
            stroke: (self.line_pt * f).clamp(0.5, 4.),
            bold: (self.bold_pt * f).clamp(1., 16.),
            spacing: (self.spacing * L).clamp(3., 12.),
            hash: if self.hash_pt > 0. {
                (self.hash_pt * f).clamp(2., 24.)
            } else {
                0.
            },
            label: (self.label_pt * f).clamp(6., 48.),
            caption: (self.caption_pt * f).clamp(6., 48.),
            scale: self.bond_pt / L,
            ink: self.ink.unwrap_or(base.ink),
            paper: self.paper.unwrap_or(base.paper),
            show_c: self.show_c.unwrap_or(base.show_c),
            ..base
        }
    }
    /// Faces and background of this preset in `settings`.
    pub fn settings(&self, settings: &mut crate::docsettings::DocSettings) {
        let face = |f: &str| (!f.is_empty()).then(|| f.to_string());
        settings.label_font = face(self.label_font);
        settings.caption_font = face(self.caption_font);
        settings.background = self.background;
    }
    /// True when `s` was produced by this preset (ignoring ink and output).
    pub fn matches(&self, s: &DrawingStyle) -> bool {
        let t = self.style(*s);
        let close = |a: f32, b: f32| (a - b).abs() <= 1e-3 * b.abs().max(1.);
        self.show_c.is_none_or(|c| c == s.show_c)
            && close(s.scale, t.scale)
            && close(s.stroke, t.stroke)
            && close(s.bold, t.bold)
            && close(s.spacing, t.spacing)
            && close(s.hash, t.hash)
            && close(s.label, t.label)
            && close(s.caption, t.caption)
    }
}

pub fn mean_bond_length(d: &Doc) -> Option<f32> {
    if d.bonds.is_empty() {
        return None;
    }
    let sum: f32 = d
        .bonds
        .iter()
        .map(|b| (d.atoms[b.0].p - d.atoms[b.1].p).length())
        .sum();
    Some(sum / d.bonds.len() as f32)
}

/// Mean bond length as printed, in points.
pub fn mean_bond_pt(d: &Doc) -> Option<f32> {
    mean_bond_length(d).map(|m| m * d.style.scale)
}

/// Rescale every object so the mean bond length equals `L`, then set the
/// style from the preset so that bonds print at `preset.bond_pt`.
pub fn apply_preset(d: &mut Doc, p: &Preset) {
    if let Some(m) = mean_bond_length(d).filter(|m| *m > 1e-3) {
        let k = L / m;
        if (k - 1.).abs() > 1e-5 {
            let (lo, hi) = d.bounds();
            let c = (lo + hi) * 0.5;
            let ids = Selection::all(d);
            ids.map(d, |v| c + (v - c) * k);
            // TLC plates are not part of `Selection`; scale them too so they keep
            // their place and size relative to the drawing (falling back to
            // moving only when the scaled plate would be out of range).
            crate::gel::rescale_all(&mut d.gels, c, k);
            for plate in &mut d.plates {
                let mut scaled = plate.clone();
                scaled.p = c + (plate.p - c) * k;
                scaled.size = plate.size * k;
                scaled.base = plate.base * k;
                scaled.front = plate.front * k;
                for lane in &mut scaled.lanes {
                    lane.offset *= k
                }
                for spot in scaled.lanes.iter_mut().flat_map(|l| &mut l.spots) {
                    spot.size = (spot.size * k).clamp(1., 60.)
                }
                if scaled.valid() {
                    *plate = scaled
                } else {
                    let centre = plate.p + plate.size * 0.5;
                    plate.translate(c + (centre - c) * k - centre)
                }
            }
        }
    }
    // Leaving a dark style restores the default foreground.
    let was_dark = d.doc_settings.background.is_some() && p.background.is_none();
    // Leaving the carbon-label preset turns the labels off again.
    let was_labelled = current_preset(&d.style).is_some_and(|q| q.show_c == Some(true)) && p.show_c.is_none();
    d.style = p.style(d.style);
    if was_labelled {
        d.style.show_c = false
    }
    if was_dark && p.ink.is_none() {
        d.style.ink = DrawingStyle::default().ink
    }
    p.settings(&mut d.doc_settings);
    if let Some(def) = column_def(p.name) {
        d.print.page_def = def
    }
}

/// Number of hash intervals for a hashed bond of drawn length `len`.
pub fn hash_count(s: &DrawingStyle, len: f32, legacy: usize) -> usize {
    if s.hash > 0. && len.is_finite() {
        ((len / s.hash).round() as usize).clamp(3, 40)
    } else {
        legacy
    }
}

/// Page placement used by PDF export: page size in points, points per
/// drawing unit, and the page position of the SVG origin (`lo - 60`).
pub fn layout(d: &Doc) -> (Vec2, f32, Vec2) {
    let s = d.style;
    let (lo, hi) = d.drawing_bounds();
    let size = if lo.x.is_finite() && hi.x >= lo.x {
        hi - lo + Vec2::splat(120.)
    } else {
        Vec2::splat(120.)
    };
    if s.paper == Paper::Drawing {
        let k = s.scale * s.page_scale;
        return (size * k, k, Vec2::ZERO);
    }
    // One page of the page grid; shares the page definition placement with
    // printing (crate::print, crate::pagedef).
    let l = crate::print::layout(d);
    (l.page, l.scale, l.offset + Vec2::splat(l.margin()))
}

/// The exported page in drawing units.
pub fn page_rect(d: &Doc) -> Rect {
    let (page, k, offset) = layout(d);
    let (lo, _) = crate::pagedef_user::main_bounds(d);
    let origin = if lo.x.is_finite() {
        lo - Vec2::splat(60.)
    } else {
        Vec2::splat(-60.)
    };
    let min = origin - offset / k;
    Rect::from_min_size(min.to_pos2(), page / k)
}

#[derive(Clone, Copy, Debug, PartialEq, Eq, Serialize, Deserialize, Default)]
pub enum Unit {
    #[default]
    Cm,
    In,
    Pt,
}
impl Unit {
    pub const ALL: [Unit; 3] = [Unit::Cm, Unit::In, Unit::Pt];
    pub fn points(self) -> f32 {
        match self {
            Unit::Cm => 72. / 2.54,
            Unit::In => 72.,
            Unit::Pt => 1.,
        }
    }
    pub fn name(self) -> &'static str {
        match self {
            Unit::Cm => "cm",
            Unit::In => "in",
            Unit::Pt => "pt",
        }
    }
}

#[derive(Clone, Debug, PartialEq)]
pub struct Tick {
    /// Position in points from the ruler origin.
    pub pt: f32,
    pub major: bool,
    pub label: Option<String>,
}

/// Ticks covering `[start, end]` (points) for a ruler drawn at `px_per_pt`.
/// Major ticks are labelled in `unit` and at least ~50 px apart.
pub fn ruler_ticks(start: f32, end: f32, px_per_pt: f32, unit: Unit) -> Vec<Tick> {
    let mut out = vec![];
    if !(start.is_finite() && end.is_finite() && px_per_pt > 0.) || end <= start {
        return out;
    }
    let u = unit.points();
    let px_per_unit = u * px_per_pt;
    let mut magnitude = 1e-3f32;
    let (step, divisions) = loop {
        let found = [(1., 10), (2., 4), (5., 5)]
            .into_iter()
            .map(|(m, n)| (m * magnitude, n))
            .find(|(s, _)| s * px_per_unit >= 50.);
        if let Some((s, n)) = found {
            let n = if unit == Unit::In && (s - 1.).abs() < 1e-6 {
                8
            } else {
                n
            };
            break (s, n);
        }
        magnitude *= 10.;
        if magnitude > 1e7 {
            return out;
        }
    };
    let minor = step / divisions as f32;
    let divisions = if minor * px_per_unit < 4. {
        1
    } else {
        divisions
    };
    let minor = step / divisions as f32;
    let first = (start / u / minor).floor() as i64;
    let last = (end / u / minor).ceil() as i64;
    if last - first > 20000 {
        return out;
    }
    for i in first..=last {
        let value = i as f32 * minor;
        let major = i.rem_euclid(divisions as i64) == 0;
        let label = major.then(|| {
            let v = (value * 1000.).round() / 1000.;
            if v == v.trunc() {
                format!("{}", v as i64)
            } else {
                format!("{v}")
            }
        });
        out.push(Tick {
            pt: value * u,
            major,
            label,
        })
    }
    out
}

/// Application preferences stored in `%LOCALAPPDATA%\Bondpaper\settings.json`.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(default)]
pub struct Settings {
    pub grid: bool,
    pub snap: bool,
    pub colors: bool,
    /// Preset applied to new documents; empty for the built-in style.
    pub preset: String,
    pub last_folder: Option<PathBuf>,
    pub rulers: bool,
    pub show_page: bool,
    pub unit: Unit,
    /// Print ▸ Print Background Color (WP-G).
    pub print_background: bool,
    /// Raster export resolution and PNG transparency (WP-G).
    pub image_dpi: u32,
    pub png_transparent: bool,
}
impl Default for Settings {
    fn default() -> Self {
        Self {
            grid: true,
            snap: true,
            colors: true,
            preset: String::new(),
            last_folder: None,
            rulers: false,
            show_page: false,
            unit: Unit::Cm,
            print_background: false,
            image_dpi: 300,
            png_transparent: false,
        }
    }
}
pub fn location() -> Result<PathBuf> {
    crate::prefs::app_dir().map(|p| p.join("settings.json"))
}
impl Settings {
    pub fn load_from(path: &Path) -> Self {
        std::fs::read_to_string(path)
            .ok()
            .and_then(|s| serde_json::from_str(&s).ok())
            .unwrap_or_default()
    }
    pub fn save_to(&self, path: &Path) -> Result<()> {
        if let Some(dir) = path.parent() {
            std::fs::create_dir_all(dir).map_err(|e| e.to_string())?
        }
        let json = serde_json::to_string_pretty(self).map_err(|e| e.to_string())?;
        crate::atomic_save(path, json.as_bytes())
    }
    /// The style a new document starts with.
    pub fn new_style(&self) -> DrawingStyle {
        preset(&self.preset)
            .map(|p| p.style(DrawingStyle::default()))
            .unwrap_or_default()
    }
    /// The document settings a new document starts with.
    pub fn new_settings(&self) -> crate::docsettings::DocSettings {
        let mut s = crate::docsettings::DocSettings::default();
        if let Some(p) = preset(&self.preset) {
            p.settings(&mut s)
        }
        s
    }
}

// `None` until `init` runs at startup, so tests never read or write the
// user's preferences.
static PREFS: Mutex<Option<Settings>> = Mutex::new(None);
pub fn init() {
    let s = location()
        .map(|p| Settings::load_from(&p))
        .unwrap_or_default();
    *PREFS.lock().unwrap_or_else(|e| e.into_inner()) = Some(s)
}
pub fn prefs() -> Settings {
    PREFS
        .lock()
        .unwrap_or_else(|e| e.into_inner())
        .clone()
        .unwrap_or_default()
}
fn update(f: impl FnOnce(&mut Settings)) {
    let mut guard = PREFS.lock().unwrap_or_else(|e| e.into_inner());
    if let Some(s) = guard.as_mut() {
        let before = s.clone();
        f(s);
        if *s != before {
            if let Ok(p) = location() {
                let _ = s.save_to(&p);
            }
        }
    }
}
/// A new, empty document in the preferred style.
pub fn new_doc() -> Doc {
    let p = prefs();
    let mut d = Doc {
        style: p.new_style(),
        doc_settings: p.new_settings(),
        ..Doc::default()
    };
    if let Some(def) = column_def(&p.preset) {
        d.print.page_def = def
    }
    d
}
/// File dialog opened in the last used folder.
pub fn dialog() -> rfd::FileDialog {
    let d = rfd::FileDialog::new();
    // Preferences ▸ Directories ▸ documents folder first (R4-3).
    match crate::prefs::documents_dir().or_else(|| prefs().last_folder.filter(|p| p.is_dir())) {
        Some(dir) => d.set_directory(dir),
        None => d,
    }
}
pub fn remember(path: &Path) {
    if let Some(dir) = path.parent().filter(|p| p.is_dir()) {
        update(|s| s.last_folder = Some(dir.to_path_buf()))
    }
}

/// View > Rulers (F11).
pub fn set_rulers(on: bool) {
    update(|s| s.rulers = on)
}
/// Ruler and Document Settings unit.
pub fn set_unit(unit: Unit) {
    update(|s| s.unit = unit)
}
pub fn set_print_background(on: bool) {
    update(|s| s.print_background = on)
}
/// Image export resolution (72–1200 dpi) and PNG transparency.
pub fn set_image_options(dpi: u32, transparent: bool) {
    update(|s| {
        s.image_dpi = dpi.clamp(72, 1200);
        s.png_transparent = transparent
    })
}
/// Canvas rectangle, origin and zoom recorded by the last canvas pass.
pub fn canvas_view(ctx: &Context) -> Option<(Rect, Pos2, f32)> {
    ctx.data(|m| m.get_temp::<CanvasView>(Id::new("docstyle_view")))
        .map(|CanvasView(r, o, z)| (r, o, z))
}

const RULER: f32 = 18.;
#[derive(Clone, Copy)]
struct CanvasView(Rect, Pos2, f32);

/// Called from the canvas under the drawing: paints the page outline and
/// records the view transform for the rulers.
pub fn page_overlay(d: &Doc, ui: &Ui, painter: &Painter, r: Rect, o: Pos2, z: f32) {
    ui.ctx()
        .data_mut(|m| m.insert_temp(Id::new("docstyle_view"), CanvasView(r, o, z)));
    if !prefs().show_page {
        return;
    }
    // Where objects with an Individual Definition print (R9-5).
    crate::pagedef_user::paint_parts(d, painter, o, z);
    if d.print.pages() > 1 && d.style.paper != Paper::Drawing {
        // Multi-page documents show every page (crate::print).
        return crate::print::paint_breaks(d, painter, o, z);
    }
    let page = page_rect(d);
    let screen = Rect::from_min_max(o + page.min.to_vec2() * z, o + page.max.to_vec2() * z);
    let shade = Color32::from_rgba_unmultiplied(120, 135, 160, 26);
    for band in [
        Rect::from_min_max(r.min, pos2(r.max.x, screen.min.y)),
        Rect::from_min_max(pos2(r.min.x, screen.max.y), r.max),
        Rect::from_min_max(
            pos2(r.min.x, screen.min.y),
            pos2(screen.min.x, screen.max.y),
        ),
        Rect::from_min_max(
            pos2(screen.max.x, screen.min.y),
            pos2(r.max.x, screen.max.y),
        ),
    ] {
        if band.is_positive() {
            painter.rect_filled(band, 0., shade);
        }
    }
    painter.rect_stroke(
        screen,
        0.,
        Stroke::new(1., Color32::from_rgb(140, 152, 172)),
        StrokeKind::Outside,
    );
    let s = d.style;
    if s.paper != Paper::Drawing && s.margin > 0. {
        let k = layout(d).1;
        let inner = screen.shrink(s.margin / k * z);
        if inner.is_positive() {
            let c = Color32::from_rgb(196, 206, 222);
            let pts = [
                inner.left_top(),
                inner.right_top(),
                inner.right_bottom(),
                inner.left_bottom(),
                inner.left_top(),
            ];
            painter.extend(Shape::dashed_line(&pts, Stroke::new(1., c), 4., 4.));
        }
    }
    let name = s.paper.name();
    let orientation = if s.paper == Paper::Drawing {
        ""
    } else if s.landscape {
        " landscape"
    } else {
        " portrait"
    };
    painter.text(
        screen.left_top() + vec2(4., 4.),
        Align2::LEFT_TOP,
        format!("{name}{orientation}"),
        FontId::proportional(10.),
        Color32::from_rgb(120, 132, 150),
    );
}

impl Editor {
    /// Per-frame work: rulers over the canvas and preference persistence.
    pub fn docstyle_ui(&mut self, ctx: &Context) {
        self.snap = self.bond_tools.fixed_angles;
        let (grid, snap, colors) = (self.grid, self.snap, self.colors);
        update(|s| {
            s.grid = grid;
            s.snap = snap;
            s.colors = colors
        });
        let p = prefs();
        if !p.rulers {
            return;
        }
        let Some(CanvasView(r, o, z)) = ctx.data(|m| m.get_temp(Id::new("docstyle_view"))) else {
            return;
        };
        let painter = ctx.layer_painter(LayerId::background()).with_clip_rect(r);
        let scale = self.doc.style.scale.max(1e-4);
        let origin = page_rect(&self.doc).min;
        let px_per_pt = z / scale;
        let band = Color32::from_rgb(236, 241, 248);
        let ink = Color32::from_rgb(90, 102, 122);
        let top = Rect::from_min_size(r.min, vec2(r.width(), RULER));
        let left = Rect::from_min_size(r.min, vec2(RULER, r.height()));
        painter.rect_filled(top, 0., band);
        painter.rect_filled(left, 0., band);
        let font = FontId::proportional(9.);
        // Model coordinate of a screen position, in points from the page origin.
        let to_pt = |screen: f32, o: f32, origin: f32| ((screen - o) / z - origin) * scale;
        let to_screen = |pt: f32, o: f32, origin: f32| o + (origin + pt / scale) * z;
        for t in ruler_ticks(
            to_pt(r.left() + RULER, o.x, origin.x),
            to_pt(r.right(), o.x, origin.x),
            px_per_pt,
            p.unit,
        ) {
            let x = to_screen(t.pt, o.x, origin.x);
            if x < r.left() + RULER {
                continue;
            }
            let h = if t.major { RULER } else { RULER * 0.3 };
            painter.line_segment(
                [pos2(x, top.bottom() - h), pos2(x, top.bottom())],
                Stroke::new(1., ink),
            );
            if let Some(l) = t.label {
                painter.text(
                    pos2(x + 2., top.top() + 1.),
                    Align2::LEFT_TOP,
                    l,
                    font.clone(),
                    ink,
                );
            }
        }
        for t in ruler_ticks(
            to_pt(r.top() + RULER, o.y, origin.y),
            to_pt(r.bottom(), o.y, origin.y),
            px_per_pt,
            p.unit,
        ) {
            let y = to_screen(t.pt, o.y, origin.y);
            if y < r.top() + RULER {
                continue;
            }
            let w = if t.major { RULER } else { RULER * 0.3 };
            painter.line_segment(
                [pos2(left.right() - w, y), pos2(left.right(), y)],
                Stroke::new(1., ink),
            );
            if let Some(l) = t.label {
                painter.text(
                    pos2(left.left() + 1., y + 2.),
                    Align2::LEFT_TOP,
                    l,
                    font.clone(),
                    ink,
                );
            }
        }
        painter.rect_filled(Rect::from_min_size(r.min, Vec2::splat(RULER)), 0., band);
        painter.text(
            r.min + Vec2::splat(RULER * 0.5),
            Align2::CENTER_CENTER,
            p.unit.name(),
            font,
            ink,
        );
        painter.line_segment(
            [pos2(r.left(), top.bottom()), pos2(r.right(), top.bottom())],
            Stroke::new(1., Color32::from_rgb(200, 208, 220)),
        );
        painter.line_segment(
            [pos2(left.right(), r.top()), pos2(left.right(), r.bottom())],
            Stroke::new(1., Color32::from_rgb(200, 208, 220)),
        );
    }
    /// Preset section at the top of the Style menu. Returns true when the
    /// document changed so the caller does not overwrite it.
    pub fn preset_menu(&mut self, ui: &mut Ui) -> bool {
        ui.strong("Document style");
        let current = current_preset(&self.doc.style).map_or("Custom", |p| p.name);
        let bond = match mean_bond_pt(&self.doc) {
            Some(b) => format!("   mean bond {b:.1} pt"),
            None => format!("   bond {:.1} pt", L * self.doc.style.scale),
        };
        ui.small(format!("{current}{bond}"));
        let mut applied = false;
        ui.horizontal_wrapped(|ui| {
            for p in PRESETS {
                let tip = format!(
                    "Bond {} pt, line {} pt, bold {} pt, spacing {:.0}% of bond, hash {}, labels {} pt",
                    p.bond_pt,
                    p.line_pt,
                    p.bold_pt,
                    p.spacing * 100.,
                    if p.hash_pt > 0. {
                        format!("{} pt", p.hash_pt)
                    } else {
                        "fixed".into()
                    },
                    p.label_pt
                );
                if ui.button(p.name).on_hover_text(tip).clicked() {
                    let mut d = self.doc.clone();
                    apply_preset(&mut d, p);
                    self.change(d);
                    self.status = format!("Applied {}", p.name);
                    self.fit = true;
                    applied = true;
                    ui.close_menu()
                }
            }
        });
        let mut default = prefs().preset;
        ComboBox::from_label("New documents")
            .selected_text(if default.is_empty() {
                "Bondpaper default"
            } else {
                default.as_str()
            })
            .show_ui(ui, |ui| {
                ui.selectable_value(&mut default, String::new(), "Bondpaper default");
                for p in PRESETS.iter().filter(|p| p.name != "Bondpaper default") {
                    ui.selectable_value(&mut default, p.name.to_string(), p.name);
                }
            });
        update(|s| s.preset = default);
        ui.separator();
        // User style sheets (crate::stylesheets).
        let before = self.doc.clone();
        self.style_sheet_menu(ui);
        ui.separator();
        ui.menu_button("Page Definition", |ui| self.page_definition_menu(ui));
        if ui.button("Document Settings…").clicked() {
            self.open_document_settings();
            ui.close_menu()
        }
        ui.separator();
        applied || self.doc != before
    }
    pub fn view_menu(&mut self, ui: &mut Ui) {
        let mut p = prefs();
        ui.checkbox(&mut p.rulers, "Rulers");
        ui.horizontal(|ui| {
            ui.label("Units");
            for u in Unit::ALL {
                ui.selectable_value(&mut p.unit, u, u.name());
            }
        });
        ui.checkbox(&mut p.show_page, "Show page");
        let mut s = self.doc.style;
        ui.horizontal(|ui| {
            ui.label("Page");
            crate::pagesize::paper_combo(ui, "view_paper", &mut s.paper);
        });
        if s.paper != Paper::Drawing {
            ui.horizontal(|ui| {
                ui.selectable_value(&mut s.landscape, false, "Portrait");
                ui.selectable_value(&mut s.landscape, true, "Landscape");
            });
        }
        ui.small("The page matches PDF export.");
        ui.separator();
        ui.checkbox(&mut self.grid, "Grid");
        ui.checkbox(&mut self.bond_tools.fixed_angles, "Snap angles (Fixed Angles)");
        ui.checkbox(&mut self.colors, "Element colors");
        update(|old| {
            old.rulers = p.rulers;
            old.unit = p.unit;
            old.show_page = p.show_page
        });
        if s != self.doc.style {
            let mut d = self.doc.clone();
            d.style = s;
            self.change(d)
        }
    }
}
