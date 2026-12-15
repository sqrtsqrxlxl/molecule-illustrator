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
}
#[derive(Clone, Copy, Debug, Default, PartialEq, Serialize, Deserialize)]
pub enum Justify {
    #[default]
    Left,
    Center,
    Right,
}
#[derive(Clone, Debug, Default, PartialEq, Serialize, Deserialize)]
#[serde(default)]
pub struct Format {
    pub align: Justify,
    // Consecutive (exclusive end, format) pairs. Missing suffix inherits the document.
    pub runs: Vec<(usize, Face)>,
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
    ctx.set_fonts(defs)
}
#[derive(Clone)]
pub struct Span {
    pub p: Vec2,
    pub text: String,
    pub flags: u8,
    pub size: f32,
    pub rgb: [u8; 3],
    width: f32,
}
impl Span {
    fn measure(&self) -> f32 {
        let idx = (self.flags & 3) as usize;
        let font = metrics(idx);
        self.text
            .chars()
            .map(|c| {
                font.filter(|f| f.glyph_index(c).is_some())
                    .or_else(|| metrics(4))
                    .and_then(|f| {
                        Some(
                            f.glyph_hor_advance(f.glyph_index(c)?)? as f32
                                / f.units_per_em() as f32,
                        )
                    })
                    .unwrap_or(if c.is_ascii() { 0.57 } else { 1. })
            })
            .sum::<f32>()
            * self.size
    }
    pub fn paint(&self, p: &Painter, o: Pos2, z: f32) {
        let [r, g, b] = self.rgb;
        let color = Color32::from_rgb(r, g, b);
        let idx = (self.flags & 3) as usize;
        let face = family(idx);
        let available = p.fonts(|f| f.families().contains(&face));
        let fallback = !available || typefaces()[idx].is_none();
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
        let pos = o + self.p * z - vec2(0., galley.size().y * 0.5);
        if fallback && self.flags & BOLD != 0 {
            p.galley(pos + vec2(self.size * z * 0.04, 0.), galley.clone(), color)
        }
        p.galley(pos, galley, color)
    }
    pub fn svg(&self) -> String {
        let [r, g, b] = self.rgb;
        let weight = if self.flags & BOLD != 0 {
            "bold"
        } else {
            "normal"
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
        format!(
            r##"<text x="{}" y="{}" font-size="{}" fill="#{r:02x}{g:02x}{b:02x}" font-weight="{weight}" font-style="{italic}" text-decoration="{decoration}" xml:space="preserve" dominant-baseline="central">{}</text>"##,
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
    pub fn layout(&self, style: DrawingStyle) -> (Rect, Vec<Span>) {
        let mut rows = vec![Vec::new()];
        for (face, text) in self.chunks() {
            for (i, part) in text.split('\n').enumerate() {
                if i > 0 {
                    rows.push(vec![])
                }
                if !part.is_empty() {
                    rows.last_mut().unwrap().push((face, part))
                }
            }
        }
        let mut bounds = Rect::NOTHING;
        let mut spans = vec![];
        let mut y = self.0.y;
        let mut previous = 0.;
        for row in rows {
            let mut x = 0.;
            let first = spans.len();
            let mut height = 0f32;
            for (face, text) in row {
                let size = face.size.unwrap_or(style.caption);
                height = height.max(size);
                let shift = match face.flags & SCRIPT {
                    SUB => 0.24,
                    SUP => -0.39,
                    _ => 0.,
                };
                let mut span = Span {
                    p: vec2(x, shift * size),
                    text: text.into(),
                    flags: face.flags,
                    size: if shift == 0. { size } else { size * 0.7 },
                    rgb: face.color.unwrap_or(style.ink),
                    width: 0.,
                };
                span.width = span.measure();
                x += span.width;
                spans.push(span)
            }
            if height == 0. {
                height = style.caption
            }
            if previous != 0. {
                y += 0.68 * (previous + height)
            }
            previous = height;
            let left = self.0.x
                - x * match self.2.align {
                    Justify::Left => 0.,
                    Justify::Center => 0.5,
                    Justify::Right => 1.,
                };
            for span in &mut spans[first..] {
                span.p += vec2(left, y)
            }
            bounds = bounds.union(Rect::from_min_max(
                pos2(left, y - height * 0.8),
                pos2(left + x, y + height * 0.7),
            ));
        }
        (bounds, spans)
    }
    pub fn xml(
        &self,
        at: &str,
        id: usize,
        style: DrawingStyle,
        palette: &mut Vec<[u8; 3]>,
    ) -> String {
        let mut xml = format!(
            r#"<t id="{id}" p="{at}" Justification="{:?}">"#,
            self.2.align
        );
        for (face, text) in self.chunks() {
            let rgb = face.color.unwrap_or(style.ink);
            let index = palette.iter().position(|&c| c == rgb).unwrap_or_else(|| {
                palette.push(rgb);
                palette.len() - 1
            }) + 2;
            let size = face.size.unwrap_or(style.caption) * 0.625;
            xml += &format!(
                r#"<s font="3" size="{size}" face="{}" color="{index}">{}</s>"#,
                face.flags,
                escape(text)
            )
        }
        xml + "</t>"
    }
    pub fn from_xml(n: roxmltree::Node, at: Vec2, scale: f32, palette: &[[u8; 3]]) -> Result<Self> {
        let mut label = Self::plain(at, String::new());
        label.2.align = match n.attribute("Justification") {
            Some("Center") => Justify::Center,
            Some("Right") => Justify::Right,
            _ => Justify::Left,
        };
        let mut faces = vec![];
        let styled = n.children().any(|s| s.has_tag_name("s"));
        for s in n.children().filter(|s| {
            if styled {
                s.has_tag_name("s")
            } else {
                s.is_text()
            }
        }) {
            let text = s
                .text()
                .unwrap_or("")
                .replace("\r\n", "\n")
                .replace('\r', "\n");
            let flags = s
                .attribute("face")
                .unwrap_or("0")
                .parse::<u8>()
                .map_err(|_| "Invalid caption face")?;
            let size = s
                .attribute("size")
                .and_then(|v| v.parse::<f32>().ok())
                .map(|v| v * scale);
            let color = s
                .attribute("color")
                .and_then(|v| v.parse::<usize>().ok())
                .and_then(|id| id.checked_sub(2))
                .and_then(|i| palette.get(i).copied());
            let mut face = Face {
                flags: flags & 7,
                size,
                color,
            };
            for c in text.chars() {
                if faces.len() >= LIMIT {
                    return Err("Caption is too long".into());
                }
                face.flags = (flags & 7)
                    | match flags & SCRIPT {
                        SCRIPT => formula_script(c),
                        f => f,
                    };
                faces.push(face)
            }
            label.1 += &text;
        }
        label.set_faces(&faces);
        Ok(label)
    }
}
fn formula_script(c: char) -> u8 {
    if c.is_ascii_digit() {
        SUB
    } else if matches!(c, '+' | '-' | '−') {
        SUP
    } else {
        0
    }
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
                for (face, c) in selected
                    .iter_mut()
                    .zip(self.caption.1.chars().skip(range.start))
                {
                    face.flags = (face.flags & !SCRIPT) | formula_script(c)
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
            for align in [Justify::Left, Justify::Center, Justify::Right] {
                ui.selectable_value(&mut self.caption.2.align, align, format!("{align:?}"));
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
            .unwrap_or_else(|| Caption::plain(at, String::new()));
        self.caption = Some(Draft {
            index,
            caption,
            range: 0..0,
            fresh: true,
        })
    }
    pub fn apply_caption(&mut self, remove: bool) {
        let Some(draft) = self.caption.take() else {
            return;
        };
        let mut d = self.doc.clone();
        self.selection = Default::default();
        if remove {
            if let Some(i) = draft.index {
                d.notes.remove(i);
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
        let shortcut = ctx.input_mut(|i| i.consume_key(Modifiers::COMMAND, Key::Enter));
        let mut commit = None;
        let mut cancel = false;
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
                text_edit::TextEditState::default().store(ctx, id);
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
                ui.small("Ctrl+Enter applies changes");
            });
        });
        if cancel {
            self.caption = None
        } else if let Some(remove) = commit {
            self.apply_caption(remove)
        }
    }
}
