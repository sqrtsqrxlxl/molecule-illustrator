//! Caption ranges count Unicode scalar values, matching the editor's character cursors.
use crate::{
    files::{escape, Result},
    style::DrawingStyle,
};
use eframe::egui::*;
use serde::{Deserialize, Serialize};
use std::{ops::Range, sync::OnceLock};

pub const LIMIT: usize = 16384;
const BOLD: u8 = 1;
const ITALIC: u8 = 2;
const UNDERLINE: u8 = 4;
const SUB: u8 = 32;
const SUP: u8 = 64;
const SCRIPT: u8 = SUB | SUP;

#[derive(Debug, Clone, Copy, Default, PartialEq, Serialize, Deserialize)]
#[serde(default)]
pub struct Face {
    pub flags: u8,
    pub size: Option<f32>,
    pub color: Option<[u8; 3]>,
    /// The character came from a Symbol-font run of a ChemDraw document
    /// (R11-2): written back in the Symbol font while it has a Symbol code.
    #[serde(default, skip_serializing_if = "std::ops::Not::not")]
    pub symbol: bool,
}
#[derive(Clone, Copy, Debug, Default, PartialEq, Serialize, Deserialize)]
pub enum Justify {
    #[default]
    Left,
    Center,
    Right,
    /// Text ▸ Justified (Ctrl+Shift+J): lines except the last fill the
    /// caption's widest line.
    Justified,
}
/// Text ▸ Line Spacing: Automatic uses the tallest character of the whole
/// caption for every line, Variable the tallest of each line, Fixed a
/// distance in drawing units.
#[derive(Clone, Copy, Debug, Default, PartialEq, Serialize, Deserialize)]
pub enum LineSpacing {
    #[default]
    Auto,
    Variable,
    Fixed(f32),
}
#[derive(Clone, Debug, Default, PartialEq, Serialize, Deserialize)]
#[serde(default)]
pub struct Format {
    pub align: Justify,
    // Consecutive (exclusive end, format) pairs. Missing suffix inherits the document.
    pub runs: Vec<(usize, Face)>,
    /// Text ▸ Font family; `None` is the document face (Arial).
    #[serde(skip_serializing_if = "Option::is_none")]
    pub font: Option<String>,
    #[serde(skip_serializing_if = "crate::captions::is_auto")]
    pub spacing: LineSpacing,
    /// Interpret Chemically: the text is read as a formula.
    #[serde(skip_serializing_if = "std::ops::Not::not")]
    pub interpret: bool,
    /// Linked analysis caption (crate::linked).
    #[serde(skip_serializing_if = "Option::is_none")]
    pub link: Option<crate::linked::Link>,
    /// Rotation in degrees, clockwise on screen, about the caption's anchor
    /// (R7-1: ChemDraw `RotationAngle`; rotation handle and Rotate/Flip).
    #[serde(default, skip_serializing_if = "crate::cdxml_attrs::upright")]
    pub angle: f32,
    /// Word-wrap width in drawing units: lines longer than this break at
    /// spaces and hyphens (R8-T: ChemDraw `WordWrapWidth`, the caption's
    /// wrap handle).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub wrap: Option<f32>,
    /// Attributes kept from the ChemDraw file (R9-R, `crate::resave`).
    #[serde(default, skip_serializing_if = "crate::resave::no_keep")]
    pub keep: u64,
    /// Individual Definition: printed apart by its own page definition
    /// (R9-5, `crate::pagedef_user`).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub page_def: Option<crate::pagedef::PageDef>,
    /// ChemDraw's `CaptionLineHeight` and `LabelLineHeight` as read,
    /// written back (R9-X, `crate::node_display::line_heights_attr`).
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub chem_heights: Vec<(String, String)>,
    /// The `<s>` runs ChemDraw wrote, written back as they were while the
    /// text and its formatting are unchanged (R11-2, `crate::kept_runs`).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub kept_runs: Option<Box<crate::kept_runs::Kept>>,
}
pub fn is_auto(s: &LineSpacing) -> bool {
    *s == LineSpacing::Auto
}
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct Caption(pub Vec2, pub String, #[serde(default)] pub Format);

fn typefaces() -> &'static [Option<Vec<u8>>; 4] {
    static FONTS: OnceLock<[Option<Vec<u8>>; 4]> = OnceLock::new();
    FONTS.get_or_init(|| {
        ["arial.ttf", "arialbd.ttf", "ariali.ttf", "arialbi.ttf"].map(|name| {
            let dir = std::env::var_os("WINDIR")?;
            std::fs::read(std::path::Path::new(&dir).join("Fonts").join(name)).ok()
        })
    })
}
/// True when the document face (Arial) could be read for measuring.
#[cfg(test)]
pub fn face_installed() -> bool {
    metrics(0).is_some()
}
fn family(i: usize) -> FontFamily {
    FontFamily::Name(format!("caption{i}").into())
}
fn symbols() -> Option<&'static [u8]> {
    static DATA: OnceLock<Option<Vec<u8>>> = OnceLock::new();
    DATA.get_or_init(|| {
        let dir = std::env::var_os("WINDIR")?;
        std::fs::read(
            std::path::Path::new(&dir)
                .join("Fonts")
                .join("seguisym.ttf"),
        )
        .ok()
    })
    .as_deref()
}
fn metrics(i: usize) -> Option<&'static ttf_parser::Face<'static>> {
    static FACES: OnceLock<[Option<ttf_parser::Face<'static>>; 5]> = OnceLock::new();
    FACES.get_or_init(|| {
        std::array::from_fn(|idx| {
            let data = if idx == 4 {
                symbols()
            } else {
                typefaces()[idx].as_deref()
            };
            ttf_parser::Face::parse(data?, 0).ok()
        })
    })[i]
        .as_ref()
}
/// Advance of each character of `text` drawn with `flags`, `size` and the
/// family `font` (`None` or Arial for the caption face).
pub fn advances(text: &str, flags: u8, size: f32, font: Option<&str>) -> Vec<f32> {
    let idx = (flags & 3) as usize;
    let custom = font.filter(|f| !crate::fonts::is_default(f));
    let face = match custom {
        Some(name) => crate::fonts::metrics(name, flags & BOLD != 0, flags & ITALIC != 0).or_else(|| metrics(idx)),
        None => metrics(idx),
    };
    text.chars()
        .map(|c| {
            face.filter(|f| f.glyph_index(c).is_some())
                .or_else(|| metrics(4))
                .and_then(|f| Some(f.glyph_hor_advance(f.glyph_index(c)?)? as f32 / f.units_per_em() as f32))
                .unwrap_or(if c.is_ascii() { 0.57 } else { 1. })
                * size
        })
        .collect()
}
pub fn install(ctx: &Context) {
    let mut defs = FontDefinitions::default();
    if let Some(data) = symbols() {
        defs.font_data
            .insert("symbols".into(), FontData::from_static(data).into());
        defs.families
            .get_mut(&FontFamily::Proportional)
            .unwrap()
            .push("symbols".into());
    }
    for (i, data) in typefaces().iter().enumerate() {
        let mut names = defs.families[&FontFamily::Proportional].clone();
        if let Some(data) = data {
            let name = format!("caption{i}");
            defs.font_data
                .insert(name.clone(), FontData::from_owned(data.clone()).into());
            names.insert(0, name);
        }
        defs.families.insert(family(i), names);
    }
    crate::fonts::remember(&defs);
    ctx.set_fonts(defs)
}
/// A laid-out caption row: spans with their sizes, width, tallest size.
type Row = (Vec<(Span, f32)>, f32, f32);

#[derive(Clone, Debug)]
pub struct Span {
    pub p: Vec2,
    pub text: String,
    pub flags: u8,
    pub size: f32,
    pub rgb: [u8; 3],
    width: f32,
    /// Font family other than the document face (Text ▸ Font).
    pub font: Option<String>,
    /// Rotation about the span's centre in radians, clockwise on screen
    /// (rotated atom labels, WP-E); 0 for captions.
    pub angle: f32,
}
impl Span {
    /// A span whose left end is at `p.x` and vertical centre at `p.y`.
    pub fn new(p: Vec2, text: String, flags: u8, size: f32, rgb: [u8; 3], font: Option<String>) -> Self {
        let mut s = Self {
            p,
            text,
            flags,
            size,
            rgb,
            width: 0.,
            font,
            angle: 0.,
        };
        s.width = s.measure();
        s
    }
    pub fn width(&self) -> f32 {
        self.width
    }
    fn custom_font(&self) -> Option<&str> {
        self.font
            .as_deref()
            .filter(|f| !crate::fonts::is_default(f))
    }
    fn measure(&self) -> f32 {
        advances(&self.text, self.flags, self.size, self.font.as_deref()).iter().sum()
    }
    pub fn paint(&self, p: &Painter, o: Pos2, z: f32) {
        let [r, g, b] = self.rgb;
        let color = Color32::from_rgb(r, g, b);
        let idx = (self.flags & 3) as usize;
        let (bold, italic) = (self.flags & BOLD != 0, self.flags & ITALIC != 0);
        let custom = self
            .custom_font()
            .and_then(|name| Some((crate::fonts::family(p.ctx(), name, bold, italic)?, name)));
        let own_face = custom.is_some();
        let (face, available, fallback) = match custom {
            Some((face, name)) => {
                let (b, i) = crate::fonts::has_style(name, bold, italic);
                (face, true, (bold && !b) || (italic && !i))
            }
            None => {
                let face = family(idx);
                let available = p.fonts(|f| f.families().contains(&face));
                (face, available, !available || typefaces()[idx].is_none())
            }
        };
        let font_id = FontId::new(
            self.size * z,
            if available {
                face
            } else {
                FontFamily::Proportional
            },
        );
        let mut job = epaint::text::LayoutJob::default();
        job.append(
            &self.text,
            0.,
            TextFormat {
                font_id,
                color,
                italics: fallback && self.flags & ITALIC != 0,
                underline: if self.flags & UNDERLINE != 0 {
                    Stroke::new((self.size * z * 0.055).max(0.6), color)
                } else {
                    Stroke::NONE
                },
                ..Default::default()
            },
        );
        let galley = p.layout_job(job);
        // Glyphs at the font's own advances, not egui's pixel-rounded ones
        // (R9-V): the canvas shows the widths the layout and exports use.
        let galley = if available && (own_face || !fallback) {
            crate::screen_text::fit_cached(galley, || {
                advances(&self.text, self.flags, self.size, self.font.as_deref()).iter().map(|a| a * z).collect()
            })
        } else {
            galley
        };
        let pos = o + self.p * z - vec2(0., galley.size().y * 0.5);
        if self.angle != 0. {
            // Rotated atom label (WP-E): turn about the span's centre.
            let half = galley.size() * 0.5;
            let at = pos + half - emath::Rot2::from_angle(self.angle) * half;
            p.add(epaint::TextShape::new(at, galley, color).with_angle(self.angle));
            return;
        }
        if fallback && self.flags & BOLD != 0 {
            p.galley(pos + vec2(self.size * z * 0.04, 0.), galley.clone(), color)
        }
        p.galley(pos, galley, color)
    }
    pub fn svg(&self) -> String {
        let [r, g, b] = self.rgb;
        let face = self.custom_font().map(crate::fonts::svg_face);
        let weight = match face.as_ref().and_then(|f| f.1) {
            Some(w) => w.to_string(),
            None if self.flags & BOLD != 0 => "bold".into(),
            None => "normal".into(),
        };
        let italic = if self.flags & ITALIC != 0 {
            "italic"
        } else {
            "normal"
        };
        let decoration = if self.flags & UNDERLINE != 0 {
            "underline"
        } else {
            "none"
        };
        let family = face
            .map(|(f, _, stretch)| {
                let stretch = stretch.map(|s| format!(r#" font-stretch="{s}""#)).unwrap_or_default();
                format!(r#" font-family="{}"{stretch}"#, escape(&f))
            })
            .unwrap_or_default();
        let family = if self.angle != 0. {
            format!(
                r#"{family} transform="rotate({} {} {})""#,
                self.angle.to_degrees(),
                self.p.x + self.width / 2.,
                self.p.y
            )
        } else {
            family
        };
        format!(
            r##"<text x="{}" y="{}" font-size="{}"{family} fill="#{r:02x}{g:02x}{b:02x}" font-weight="{weight}" font-style="{italic}" text-decoration="{decoration}" xml:space="preserve" dominant-baseline="central">{}</text>"##,
            self.p.x,
            self.p.y,
            self.size,
            escape(&self.text)
        )
    }
}
impl Caption {
    pub fn plain(at: Vec2, text: String) -> Self {
        Self(at, text, Default::default())
    }
    pub fn valid(&self) -> bool {
        let len = self.1.chars().count();
        let mut last = 0;
        len <= LIMIT
            && self
                .2
                .font
                .as_ref()
                .is_none_or(|f| f.chars().count() <= 64 && !f.chars().any(char::is_control))
            && match self.2.spacing {
                LineSpacing::Fixed(v) => (1.0..=500.).contains(&v),
                _ => true,
            }
            && self.2.angle.is_finite()
            && (0.0..360.).contains(&self.2.angle)
            && self.2.wrap.is_none_or(|w| (1.0..=100_000.).contains(&w))
            && self
                .1
                .chars()
                .all(|c| !c.is_control() || matches!(c, '\t' | '\n' | '\r'))
            && self.2.runs.iter().all(|&(end, face)| {
                let ok = end > last
                    && end <= len
                    && face.flags & !(7 | SCRIPT) == 0
                    && face.flags & SCRIPT != SCRIPT
                    && face.size.is_none_or(|s| (1.0..=512.).contains(&s));
                last = end;
                ok
            })
    }
    pub fn faces(&self) -> Vec<Face> {
        let mut out = vec![Face::default(); self.1.chars().count()];
        let mut start = 0;
        for &(end, face) in &self.2.runs {
            out[start..end].fill(face);
            start = end
        }
        out
    }
    pub fn set_faces(&mut self, faces: &[Face]) {
        let runs = &mut self.2.runs;
        runs.clear();
        for (i, &face) in faces.iter().enumerate() {
            if let Some((end, old)) = runs.last_mut() {
                if *old == face {
                    *end = i + 1;
                    continue;
                }
            }
            runs.push((i + 1, face))
        }
        if runs.last().is_some_and(|r| r.1 == Face::default()) {
            runs.pop();
        }
    }
    fn chunks(&self) -> Vec<(Face, &str)> {
        let mut chars = self.1.chars();
        let mut start = 0;
        let mut chunks = vec![];
        for &(end, face) in &self.2.runs {
            let rest = chars.as_str();
            chars.nth(end - start - 1);
            chunks.push((face, &rest[..rest.len() - chars.as_str().len()]));
            start = end
        }
        if !chars.as_str().is_empty() {
            chunks.push((Face::default(), chars.as_str()))
        }
        chunks
    }
    /// Rows of (face, text) pieces: hard line breaks, the Formula reading of
    /// interpreted captions and, with a wrap width, soft breaks (R8-T).
    fn rows(&self, style: DrawingStyle) -> Vec<Vec<(Face, String)>> {
        let chars: Vec<char> = self.1.chars().collect();
        let mut faces = self.faces();
        if self.2.interpret {
            // Interpreted captions read as formulas: digits go down and
            // trailing signs up, like formula labels.
            for (f, bit) in faces.iter_mut().zip(crate::chemtext::formula_scripts(&self.1, None)) {
                if f.flags & SCRIPT == 0 {
                    f.flags |= bit
                }
            }
        }
        let mut hard: Vec<(Vec<char>, Vec<Face>)> = vec![(vec![], vec![])];
        for (&c, &f) in chars.iter().zip(&faces) {
            if c == '\n' {
                hard.push((vec![], vec![]));
            } else if c != '\r' {
                let row = hard.last_mut().unwrap();
                row.0.push(c);
                row.1.push(f)
            }
        }
        let mut lines: Vec<(Vec<char>, Vec<Face>)> = vec![];
        for (cs, fs) in hard {
            let width = self.2.wrap.filter(|w| w.is_finite() && *w > 0.);
            let breaks = match width {
                Some(w) if !cs.is_empty() => {
                    let adv: Vec<f32> = cs
                        .iter()
                        .zip(&fs)
                        .map(|(c, f)| {
                            let size = f.size.unwrap_or(style.caption) * if f.flags & SCRIPT != 0 { 0.7 } else { 1. };
                            advances(&c.to_string(), f.flags, size, self.2.font.as_deref())[0]
                        })
                        .collect();
                    crate::chemtext::wrap_points(&cs, &adv, w)
                }
                _ => vec![],
            };
            let mut start = 0;
            for end in breaks.into_iter().chain([cs.len()]) {
                let mut stop = end;
                if end < cs.len() {
                    // Spaces at a soft break hang past the edge.
                    while stop > start && cs[stop - 1] == ' ' {
                        stop -= 1
                    }
                }
                lines.push((cs[start..stop].to_vec(), fs[start..stop].to_vec()));
                start = end
            }
        }
        lines
            .into_iter()
            .map(|(cs, fs)| {
                let mut row: Vec<(Face, String)> = vec![];
                for (c, f) in cs.into_iter().zip(fs) {
                    match row.last_mut() {
                        Some(last) if last.0 == f => last.1.push(c),
                        _ => row.push((f, c.to_string())),
                    }
                }
                row
            })
            .collect()
    }
    /// Size of the tallest character on the first line (the anchor's line):
    /// the first character's size when that line is empty.
    pub fn first_size(&self, default: f32) -> f32 {
        let faces = self.faces();
        let first = self
            .1
            .chars()
            .zip(&faces)
            .take_while(|(c, _)| *c != '\n')
            .map(|(_, f)| f.size.unwrap_or(default))
            .fold(0f32, f32::max);
        if first > 0. {
            first
        } else {
            faces.first().and_then(|f| f.size).unwrap_or(default)
        }
    }
    /// The point ChemDraw stores as the caption's `p`: the start of the
    /// first line's baseline (its centre or end when centred or
    /// right-justified), turned with the caption.
    pub fn baseline_anchor(&self, default: f32) -> Vec2 {
        let drop = vec2(0., crate::chemtext::BASE * self.first_size(default));
        self.0 + emath::Rot2::from_angle(self.2.angle.to_radians()) * drop
    }
    /// Anchor for a ChemDraw `p` (see `baseline_anchor`).
    pub fn set_baseline_anchor(&mut self, p: Vec2, default: f32) {
        let drop = vec2(0., crate::chemtext::BASE * self.first_size(default));
        self.0 = p - emath::Rot2::from_angle(self.2.angle.to_radians()) * drop
    }
    pub fn layout(&self, style: DrawingStyle) -> (Rect, Vec<Span>) {
        let rows = self.rows(style);
        let font = self.2.font.clone();
        let tallest = |row: &[(Face, String)]| {
            row.iter()
                .map(|(f, _)| f.size.unwrap_or(style.caption))
                .fold(0f32, f32::max)
        };
        let all_tallest = rows
            .iter()
            .map(|r| tallest(r))
            .fold(0f32, f32::max)
            .max(if rows.iter().all(|r| r.is_empty()) { style.caption } else { 0. });
        // Each row: its spans with their sizes, its width and tallest size.
        let mut built: Vec<Row> = vec![];
        for row in rows {
            let mut x = 0.;
            let mut spans = vec![];
            let height = Some(tallest(&row))
                .filter(|&h| h != 0.)
                .unwrap_or(style.caption);
            for (face, text) in row {
                let size = face.size.unwrap_or(style.caption);
                let shift = match face.flags & SCRIPT {
                    SUB => 0.24,
                    SUP => -0.39,
                    _ => 0.,
                };
                let span = Span::new(
                    vec2(x, 0.),
                    text,
                    face.flags,
                    if shift == 0. { size } else { size * 0.7 },
                    face.color.unwrap_or(style.ink),
                    font.clone(),
                );
                x += span.width;
                // Every piece of a line sits on the line's baseline.
                spans.push((span, (shift - crate::chemtext::BASE) * size))
            }
            built.push((spans, x, height));
        }
        let widest = built.iter().map(|r| r.1).fold(0f32, f32::max);
        let count = built.len();
        let mut bounds = Rect::NOTHING;
        let mut out = vec![];
        // Baseline of the first line (the anchor is that line's centre).
        let mut y = self.0.y + crate::chemtext::BASE * self.first_size(style.caption);
        let mut previous = 0.;
        let pitch = crate::chemtext::AUTO_PITCH;
        for (k, (spans, mut x, height)) in built.into_iter().enumerate() {
            if k > 0 {
                y += match self.2.spacing {
                    LineSpacing::Variable => 0.5 * pitch * (previous + height),
                    LineSpacing::Auto => pitch * all_tallest,
                    LineSpacing::Fixed(v) => v,
                }
            }
            previous = height;
            let mut spans: Vec<Span> = spans
                .into_iter()
                .map(|(mut s, dy)| {
                    s.p.y = dy;
                    s
                })
                .collect();
            if self.2.align == Justify::Justified && k + 1 < count && x < widest {
                spans = justify(spans, widest - x);
                x = widest
            }
            let left = self.0.x
                - x * match self.2.align {
                    Justify::Left | Justify::Justified => 0.,
                    Justify::Center => 0.5,
                    Justify::Right => 1.,
                };
            for span in &mut spans {
                span.p += vec2(left, y)
            }
            bounds = bounds.union(Rect::from_min_max(
                pos2(left, y - 0.92 * height),
                pos2(left + x, y + 0.26 * height),
            ));
            out.extend(spans)
        }
        crate::cdxml_attrs::turn_caption(self.0, self.2.angle, bounds, out)
    }
    pub fn xml(
        &self,
        at: &str,
        id: usize,
        style: DrawingStyle,
        palette: &mut Vec<[u8; 3]>,
    ) -> String {
        let justification = match self.2.align {
            Justify::Justified => "Full".to_string(),
            a => format!("{a:?}"),
        };
        let spacing = match self.2.spacing {
            // Written out: without it ChemDraw applies the document's
            // CaptionLineHeight, which may be a fixed size.
            LineSpacing::Auto => r#" LineHeight="auto""#.into(),
            LineSpacing::Variable => r#" LineHeight="variable""#.into(),
            LineSpacing::Fixed(v) => format!(r#" LineHeight="{}""#, v * style.scale),
        };
        let interpret = if self.2.interpret {
            r#" InterpretChemically="yes""#
        } else {
            ""
        };
        let turn = crate::cdxml_attrs::rotation_attr(self.2.angle);
        let wrap = crate::capwrap::wrap_attr(self.2.wrap, style.scale);
        let xml = format!(
            r#"<t id="{id}" p="{at}" Justification="{justification}"{spacing}{interpret}{turn}{wrap}>"#
        );
        xml + &self.runs_xml(style, palette) + "</t>"
    }
    /// The `<s>` runs of the caption's text.
    pub fn runs_xml(&self, style: DrawingStyle, palette: &mut Vec<[u8; 3]>) -> String {
        // ChemDraw's own runs while the text is unchanged (R11-2).
        if let Some(k) = crate::kept_runs::current(self) {
            return crate::kept_runs::xml(k, self.2.font.as_deref(), style, palette);
        }
        let font = crate::fonts::cdxml_id(self.2.font.as_deref());
        let mut xml = String::new();
        for (face, text) in crate::kept_runs::symbol_split(&self.chunks()) {
            let font = if face.symbol { crate::kept_runs::symbol_id() } else { font };
            let rgb = face.color.unwrap_or(style.ink);
            // (The ink is ChemDraw's black, R11-4.)
            let index = if rgb == style.ink { 0 } else { crate::fidelity::color_index(palette, rgb) };
            let size = face.size.unwrap_or(style.caption) * style.scale;
            xml += &format!(
                r#"<s font="{font}" size="{size}" face="{}" color="{index}">{}</s>"#,
                face.flags,
                escape(&text)
            )
        }
        xml
    }
    pub fn from_xml(n: roxmltree::Node, at: Vec2, scale: f32, palette: &[[u8; 3]]) -> Result<Self> {
        let mut label = Self::plain(at, String::new());
        label.2.align = match n.attribute("Justification") {
            Some("Center") => Justify::Center,
            Some("Right") => Justify::Right,
            Some("Full" | "Justified") => Justify::Justified,
            _ => Justify::Left,
        };
        // R9-X: without `LineHeight`, ChemDraw's caption (then label) line
        // height of the text object applies.
        // Failing those, the document's CaptionLineHeight applies.
        let height = n
            .attribute("LineHeight")
            .or(n.attribute("CaptionLineHeight"))
            .or(n.attribute("LabelLineHeight"))
            .or(n.document().root_element().attribute("CaptionLineHeight"));
        label.2.chem_heights = crate::node_display::read_line_heights(n);
        label.2.spacing = match height {
            Some("variable") => LineSpacing::Variable,
            Some(v) => v
                .parse::<f32>()
                .ok()
                .filter(|v| (1.0..=500.).contains(v))
                .map_or(LineSpacing::Auto, |v| LineSpacing::Fixed(v * scale)),
            None => LineSpacing::Auto,
        };
        label.2.interpret = n.attribute("InterpretChemically") == Some("yes");
        label.2.angle = crate::cdxml_attrs::rotation_of(n);
        let fonts = crate::fonts::read_table(n.document());
        // R8-T: each run keeps its own typeface. Symbol runs are Greek and
        // math letters written in Latin codes; they become the Unicode
        // characters ChemDraw shows. "Arial Bold" and the like are the
        // family with a style. The caption takes the family of most of its
        // other characters.
        let mut families: Vec<(String, usize)> = vec![];
        let mut faces = vec![];
        let styled = n.children().any(|s| s.has_tag_name("s"));
        for s in n.children().filter(|s| {
            if styled {
                s.has_tag_name("s")
            } else {
                s.is_text()
            }
        }) {
            let mut text = s
                .text()
                .unwrap_or("")
                .replace("\r\n", "\n")
                .replace('\r', "\n");
            let flags = s
                .attribute("face")
                .unwrap_or("0")
                .parse::<u8>()
                .map_err(|_| "Invalid caption face")?;
            let name = s.attribute("font").and_then(|id| fonts.get(id));
            let mut style_bits = 0;
            match name {
                Some(f) if crate::chemtext::is_symbol(f) => text = text.chars().map(crate::chemtext::from_symbol).collect(),
                Some(f) => {
                    let (family, bits) = crate::chemtext::family_and_style(f);
                    style_bits = bits;
                    let count = text.chars().filter(|c| !c.is_whitespace()).count();
                    match families.iter_mut().find(|x| x.0.eq_ignore_ascii_case(&family)) {
                        Some(x) => x.1 += count,
                        None => families.push((family, count)),
                    }
                }
                None => {}
            }
            let size = s
                .attribute("size")
                .and_then(|v| v.parse::<f32>().ok())
                .map(|v| v * scale)
                // (A size a .bond file can hold, review.)
                .filter(|v| v.is_finite() && *v > 0.);
            // Colour 0 is black and 1 white before the table's own (R8-T:
            // "CH3" red and "MgBr" color="0" in one label). Black is the
            // foreground ink, as it is for atoms and shapes (R11-4).
            let color = s.attribute("color").and_then(|v| v.parse::<usize>().ok()).and_then(|id| match id {
                0 => Some(crate::fidelity::INK_RGB),
                1 => Some([255, 255, 255]),
                _ => palette.get(id - 2).copied(),
            });
            let base = (flags & 7) | style_bits;
            let symbol = name.is_some_and(|f| crate::chemtext::is_symbol(f));
            for _ in text.chars() {
                if faces.len() >= LIMIT {
                    return Err("Caption is too long".into());
                }
                // Formula runs (both script bits) are read in context below.
                faces.push(Face { flags: base | (flags & SCRIPT), size, color, symbol });
            }
            label.1 += &text;
        }
        // The Formula face looks across runs ("DMSO" "-" "H2O").
        for (f, bit) in faces.iter_mut().zip(crate::chemtext::formula_scripts(&label.1, None)) {
            if f.flags & SCRIPT == SCRIPT {
                f.flags = (f.flags & !SCRIPT) | bit
            }
        }
        let mut best: Option<&(String, usize)> = None;
        for f in &families {
            if best.is_none_or(|b| f.1 > b.1) {
                best = Some(f)
            }
        }
        label.2.font = best.map(|b| b.0.clone()).filter(|name| !crate::fonts::is_default(name));
        label.2.wrap = n
            .attribute("BondpaperWordWrapWidth")
            .or(n.attribute("WordWrapWidth"))
            .and_then(|v| v.trim().parse::<f32>().ok())
            .map(|v| v * scale)
            .filter(|v| (1.0..=100_000.).contains(v));
        label.set_faces(&faces);
        // ChemDraw's `p` is on the first line's baseline (R8-T).
        let default = n
            .document()
            .root_element()
            .attribute("CaptionSize")
            .and_then(|v| v.parse::<f32>().ok())
            .filter(|v| (1.0..=512.).contains(v))
            .unwrap_or(12.)
            * scale;
        label.set_baseline_anchor(at, default);
        if styled && !crate::kept_runs::own_file(n.document().root_element()) {
            label.2.kept_runs = crate::kept_runs::read(n, &fonts, scale, palette, &label).map(Box::new);
        }
        Ok(label)
    }
}
/// Spreads `extra` width over the word gaps of one line.
fn justify(spans: Vec<Span>, extra: f32) -> Vec<Span> {
    let gaps: usize = spans
        .iter()
        .map(|s| s.text.matches(' ').count())
        .sum();
    if gaps == 0 {
        return spans;
    }
    let step = extra / gaps as f32;
    let mut out = vec![];
    let mut shift = 0.;
    for s in spans {
        let words: Vec<&str> = s.text.split_inclusive(' ').collect();
        let mut x = s.p.x;
        for w in words {
            let piece = Span::new(
                vec2(x + shift, s.p.y),
                w.to_string(),
                s.flags,
                s.size,
                s.rgb,
                s.font.clone(),
            );
            x += piece.width;
            if w.ends_with(' ') {
                shift += step
            }
            out.push(piece)
        }
    }
    out
}
pub fn palette(root: roxmltree::Node) -> Vec<[u8; 3]> {
    root.children()
        .filter(|n| n.has_tag_name("colortable"))
        .flat_map(|t| t.children())
        .filter(|n| n.has_tag_name("color"))
        .map(|n| {
            ["r", "g", "b"].map(|k| {
                (n.attribute(k)
                    .and_then(|v| v.parse::<f32>().ok())
                    .unwrap_or(0.)
                    .clamp(0., 1.)
                    * 255.)
                    .round() as u8
            })
        })
        .collect()
}
pub fn color_table(colors: &[[u8; 3]]) -> String {
    let mut out = String::from("<colortable>");
    for &[r, g, b] in colors {
        out += &format!(
            r#"<color r="{}" g="{}" b="{}"/>"#,
            r as f32 / 255.,
            g as f32 / 255.,
            b as f32 / 255.
        )
    }
    out + "</colortable>"
}
pub struct Draft {
    pub index: Option<usize>,
    pub caption: Caption,
    range: Range<usize>,
    fresh: bool,
    /// First caption of the current Tab table row (WP-B text tables).
    pub row: Option<usize>,
}

impl Caption {
    pub fn replace_text(&mut self, text: String) {
        let old: Vec<char> = self.1.chars().collect();
        let new: Vec<char> = text.chars().collect();
        let prefix = old.iter().zip(&new).take_while(|(a, b)| a == b).count();
        let suffix = old[prefix..]
            .iter()
            .rev()
            .zip(new[prefix..].iter().rev())
            .take_while(|(a, b)| a == b)
            .count();
        let mut faces = self.faces();
        let base = faces
            .get(prefix.saturating_sub(1))
            .copied()
            .unwrap_or_default();
        faces.splice(
            prefix..old.len() - suffix,
            std::iter::repeat_n(base, new.len() - prefix - suffix),
        );
        self.1 = text;
        self.set_faces(&faces);
    }
}
impl Draft {
    fn toolbar(&mut self, ui: &mut Ui, style: DrawingStyle) {
        let mut faces = self.caption.faces();
        let range = if self.range.is_empty() {
            0..faces.len()
        } else {
            self.range.clone()
        };
        let selected = &mut faces[range.clone()];
        let first = selected.first().copied().unwrap_or_default();
        let mut size = first.size.unwrap_or(style.caption);
        let mut color = first.color.unwrap_or(style.ink);
        ui.horizontal_wrapped(|ui| {
            let mut change = |flag: u8, text: &str| {
                let on = first.flags & flag != 0;
                if ui.selectable_label(on, text).clicked() {
                    for f in selected.iter_mut() {
                        if flag & SCRIPT != 0 {
                            f.flags &= !SCRIPT
                        }
                        if on {
                            f.flags &= !flag
                        } else {
                            f.flags |= flag
                        }
                    }
                }
            };
            change(BOLD, "Bold");
            change(ITALIC, "Italic");
            change(UNDERLINE, "Underline");
            change(SUB, "Subscript");
            change(SUP, "Superscript");
            if ui
                .button("Formula")
                .on_hover_text(
                    "Lower digits and raise plus and minus signs in the selected formula",
                )
                .clicked()
            {
                // The Formula face reads digits and signs in context (R8-T).
                let text: String = self.caption.1.chars().skip(range.start).take(range.len()).collect();
                let before = range.start.checked_sub(1).and_then(|k| self.caption.1.chars().nth(k));
                for (face, bit) in selected.iter_mut().zip(crate::chemtext::formula_scripts(&text, before)) {
                    face.flags = (face.flags & !SCRIPT) | bit
                }
            }
        });
        ui.horizontal_wrapped(|ui| {
            if ui
                .add(
                    DragValue::new(&mut size)
                        .prefix("Size ")
                        .range(1.0..=512.)
                        .speed(0.25),
                )
                .changed()
            {
                for f in selected.iter_mut() {
                    f.size = Some(size)
                }
            }
            if ui.color_edit_button_srgb(&mut color).changed() {
                for f in selected.iter_mut() {
                    f.color = Some(color)
                }
            }
            if ui.button("Clear formatting").clicked() {
                selected.fill(Face::default())
            }
            ui.separator();
            for align in [Justify::Left, Justify::Center, Justify::Right, Justify::Justified] {
                ui.selectable_value(&mut self.caption.2.align, align, format!("{align:?}"));
            }
        });
        ui.horizontal_wrapped(|ui| {
            crate::textfmt::font_combo(ui, "caption_font", &mut self.caption.2.font);
            crate::textfmt::spacing_ui(ui, &mut self.caption.2.spacing, style.caption);
            crate::capwrap::wrap_ui(ui, &mut self.caption.2.wrap, 20. * style.caption);
            ui.checkbox(&mut self.caption.2.interpret, "Interpret chemically")
                .on_hover_text("Read the caption as a chemical formula");
            if let Some(link) = self.caption.2.link.as_mut() {
                ui.checkbox(&mut link.auto, "Auto-update")
                    .on_hover_text("Keep this analysis caption in step with its structure");
            }
        });
        self.caption.set_faces(&faces);
        if self.range.is_empty() {
            ui.small(
                "Formatting applies to the whole caption. Select text to change only part of it.",
            );
        } else {
            ui.small(format!(
                "Formatting {} selected characters",
                self.range.len()
            ));
        }
    }
}
impl crate::editor::Editor {
    pub fn begin_caption(&mut self, at: Vec2, index: Option<usize>) {
        let caption = index
            .map(|i| self.doc.notes[i].clone())
            .unwrap_or_else(|| crate::docsettings::new_caption(&self.doc, at));
        let end = caption.1.chars().count();
        self.caption = Some(Draft {
            index,
            caption,
            range: end..end,
            fresh: true,
            row: None,
        })
    }
    /// Tab in the caption editor (text tables): commits the caption and
    /// starts the next cell 20 pt to its right; Tab in an empty cell starts
    /// a new row 20 pt below the first caption of the row.
    pub fn caption_tab(&mut self) {
        let Some(draft) = self.caption.take() else {
            return;
        };
        let style = self.doc.style;
        let gap = 20. / style.scale.max(0.01);
        let mut format = draft.caption.2.clone();
        format.runs.clear();
        format.link = None;
        if draft.caption.1.trim().is_empty() {
            let first = draft.row.filter(|&i| i < self.doc.notes.len());
            let Some(first) = first else {
                self.caption = Some(draft);
                return;
            };
            let note = &self.doc.notes[first];
            let bounds = note.layout(style).0;
            let at = vec2(note.0.x, bounds.max.y + gap + 0.8 * style.caption);
            self.begin_caption(at, None);
            if let Some(d) = self.caption.as_mut() {
                d.caption.2 = format
            }
            return;
        }
        let row = draft.row;
        self.caption = Some(draft);
        self.apply_caption(false);
        let Some(&i) = self.selection.notes.last() else {
            return;
        };
        let Some(note) = self.doc.notes.get(i) else {
            return;
        };
        let bounds = note.layout(style).0;
        let at = vec2(bounds.max.x + gap, note.0.y);
        self.begin_caption(at, None);
        if let Some(d) = self.caption.as_mut() {
            d.caption.2 = format;
            d.row = Some(row.unwrap_or(i));
        }
    }
    /// Inserts `c` at the caption editor's cursor (Character Map).
    pub fn caption_insert(&mut self, c: char) -> bool {
        let Some(d) = self.caption.as_mut() else {
            return false;
        };
        let mut chars: Vec<char> = d.caption.1.chars().collect();
        let at = d.range.end.min(chars.len());
        let end = if d.range.is_empty() { at } else { d.range.end.min(chars.len()) };
        let start = if d.range.is_empty() { at } else { d.range.start.min(end) };
        chars.splice(start..end, [c]);
        d.caption.replace_text(chars.into_iter().collect());
        d.range = start + 1..start + 1;
        d.fresh = true;
        true
    }
    pub fn apply_caption(&mut self, remove: bool) {
        let Some(draft) = self.caption.take() else {
            return;
        };
        let mut d = self.doc.clone();
        self.selection = Default::default();
        if remove {
            // Groups and annotations of later captions keep their indices.
            if let Some(i) = draft.index.filter(|&i| i < d.notes.len()) {
                crate::groups::remove_object(&mut d, crate::groups::Kind::Note, i);
            }
        } else if draft.caption.valid() && !draft.caption.1.trim().is_empty() {
            let i = draft.index.unwrap_or(d.notes.len());
            if i == d.notes.len() {
                d.notes.push(draft.caption)
            } else {
                d.notes[i] = draft.caption
            }
            self.selection.notes.push(i);
        }
        self.change(d)
    }
    pub fn caption_ui(&mut self, ctx: &Context) {
        let Some(draft) = self.caption.as_mut() else {
            return;
        };
        let style = self.doc.style;
        // Preferences ▸ new-line key: with "Alt+Enter inserts a new line" on,
        // Enter applies the caption like the label editor; otherwise Enter is
        // a line break and Ctrl+Enter applies.
        let enter_commits = crate::prefs::get().alt_enter_newline;
        let shortcut = crate::textfmt::take_key(ctx, Key::Enter, Modifiers::COMMAND)
            || enter_commits && crate::textfmt::take_key(ctx, Key::Enter, Modifiers::NONE);
        let tab = crate::textfmt::take_key(ctx, Key::Tab, Modifiers::NONE);
        let mut commit = None;
        let mut cancel = false;
        let mut picked = None;
        let font = draft.caption.2.font.clone();
        let charmap = &mut self.text_tools.charmap;
        Modal::new(Id::new("caption")).show(ctx, |ui| {
            ui.set_width(540.);
            ui.heading(if draft.index.is_some() {
                "Edit caption"
            } else {
                "New caption"
            });
            let mut text = draft.caption.1.clone();
            let id = ui.make_persistent_id("caption_text");
            if draft.fresh {
                ui.memory_mut(|m| m.request_focus(id));
                let mut state = text_edit::TextEditState::load(ctx, id).unwrap_or_default();
                let at = text::CCursor::new(draft.range.end);
                state
                    .cursor
                    .set_char_range(Some(text::CCursorRange::one(at)));
                state.store(ctx, id);
                draft.fresh = ui.is_sizing_pass()
            }
            let output = ScrollArea::vertical()
                .id_salt("caption_scroll")
                .max_height(140.)
                .show(ui, |ui| {
                    TextEdit::multiline(&mut text)
                        .id(id)
                        .desired_width(510.)
                        .desired_rows(3)
                        .char_limit(LIMIT)
                        .return_key(if enter_commits {
                            Some(KeyboardShortcut::new(Modifiers::ALT, Key::Enter))
                        } else {
                            Some(KeyboardShortcut::new(Modifiers::NONE, Key::Enter))
                        })
                        .hint_text("Enter a caption or formula")
                        .show(ui)
                })
                .inner;
            if text != draft.caption.1 {
                draft.caption.replace_text(text)
            }
            if output.response.has_focus() {
                if let Some(range) = output.cursor_range {
                    draft.range = range.as_sorted_char_range()
                }
            }
            let len = draft.caption.1.chars().count();
            if draft.range.end > len {
                draft.range = 0..0
            }
            ui.add_enabled_ui(len > 0, |ui| draft.toolbar(ui, style));
            CollapsingHeader::new("Character map")
                .id_salt("caption_charmap")
                .default_open(charmap.open)
                .show(ui, |ui| picked = crate::charmap::grid(ui, charmap, font.as_deref()));
            ui.separator();
            ui.strong("Preview");
            let (bounds, spans) = draft.caption.layout(style);
            let (rect, _) =
                ui.allocate_exact_size(vec2(ui.available_width(), 105.), Sense::hover());
            ui.painter().rect_filled(rect, 3., Color32::WHITE);
            let z = (rect.width() / (bounds.width() + 18.))
                .min(rect.height() / (bounds.height() + 12.))
                .min(1.5);
            let p = ui.painter_at(rect);
            for span in spans {
                span.paint(&p, rect.center() - bounds.center().to_vec2() * z, z)
            }
            ui.horizontal(|ui| {
                let valid = draft.caption.valid() && !draft.caption.1.trim().is_empty();
                if ui.add_enabled(valid, Button::new("Apply")).clicked() || valid && shortcut {
                    commit = Some(false)
                }
                if ui.button("Cancel").clicked() || ctx.input(|i| i.key_pressed(Key::Escape)) {
                    cancel = true
                }
                if draft.index.is_some() && ui.button("Delete caption").clicked() {
                    commit = Some(true)
                }
                ui.small(if enter_commits {
                    "Enter applies · Alt+Enter new line · Tab next cell"
                } else {
                    "Ctrl+Enter applies · Tab next cell"
                });
            });
        });
        if let Some(c) = picked {
            self.caption_insert(c);
        }
        if cancel {
            self.caption = None
        } else if let Some(remove) = commit {
            self.apply_caption(remove)
        } else if tab {
            self.caption_tab()
        }
    }
}
