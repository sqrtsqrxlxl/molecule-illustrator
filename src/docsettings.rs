//! File ▸ Document Settings (WP-G): the per-document settings that are not
//! drawing geometry — label and caption faces, caption line spacing and the
//! background colour — and the tabbed dialog that edits them together with
//! the `DrawingStyle` lengths (shown in the chosen ruler unit).
use crate::{
    captions::{Caption, LineSpacing},
    docstyle::Unit,
    files::escape,
    model::{Doc, L},
    style::DrawingStyle,
};
use eframe::egui::{self, Color32};
use serde::{Deserialize, Serialize};

#[derive(Clone, Debug, Default, PartialEq, Serialize, Deserialize)]
#[serde(default)]
pub struct DocSettings {
    /// Atom label face; `None` is Arial.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub label_font: Option<String>,
    #[serde(skip_serializing_if = "std::ops::Not::not")]
    pub label_bold: bool,
    #[serde(skip_serializing_if = "std::ops::Not::not")]
    pub label_italic: bool,
    /// Face and line spacing given to new captions.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub caption_font: Option<String>,
    #[serde(skip_serializing_if = "crate::captions::is_auto")]
    pub caption_spacing: LineSpacing,
    /// Background colour of the canvas, exports and (optionally) printouts;
    /// `None` is white on screen and transparent or white in exports.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub background: Option<[u8; 3]>,
    /// Property Labels: renamed analysis property labels, keyed by the
    /// property's built-in title (R4-3). Missing keys use the title.
    #[serde(skip_serializing_if = "std::collections::BTreeMap::is_empty")]
    pub property_labels: std::collections::BTreeMap<String, String>,
}
impl DocSettings {
    pub fn is_default(&self) -> bool {
        *self == Self::default()
    }
    pub fn valid(&self) -> bool {
        let face = |f: &Option<String>| {
            f.as_ref()
                .is_none_or(|f| !f.trim().is_empty() && f.len() <= 64 && !f.chars().any(char::is_control))
        };
        face(&self.label_font)
            && face(&self.caption_font)
            && self
                .property_labels
                .values()
                .all(|v| v.chars().count() <= 64 && !v.chars().any(char::is_control))
            && match self.caption_spacing {
                LineSpacing::Fixed(v) => (1.0..=500.).contains(&v),
                _ => true,
            }
    }
}

/// Text shown before the value of an analysis property in linked captions
/// and Analysis ▸ Paste (Document Settings ▸ Property Labels).
pub fn property_label(d: &Doc, prop: crate::linked::Prop) -> String {
    d.doc_settings
        .property_labels
        .get(prop.title())
        .map(|s| s.trim())
        .filter(|s| !s.is_empty())
        .unwrap_or(prop.title())
        .to_string()
}

fn hex([r, g, b]: [u8; 3]) -> String {
    format!("#{r:02x}{g:02x}{b:02x}")
}

/// Font attributes of the SVG root: the atom label face and style. Captions
/// set their own weight and style, so only labels and other text marks
/// inherit the weight and style.
pub fn svg_root_attrs(d: &Doc) -> String {
    let s = &d.doc_settings;
    let family = match s.label_font.as_deref().filter(|f| !f.trim().is_empty()) {
        Some(f) => format!("{},Arial,sans-serif", escape(f)),
        None => "Arial,sans-serif".into(),
    };
    let mut out = format!(r#" font-family="{family}""#);
    if s.label_bold {
        out += r#" font-weight="bold""#
    }
    if s.label_italic {
        out += r#" font-style="italic""#
    }
    out
}

/// A rectangle filling the SVG viewport with the background colour.
pub fn svg_background(d: &Doc, x: f32, y: f32, w: f32, h: f32) -> String {
    match d.doc_settings.background {
        Some(c) => format!(
            r#"<rect x="{x}" y="{y}" width="{w}" height="{h}" fill="{}" stroke="none"/>"#,
            hex(c)
        ),
        None => String::new(),
    }
}

/// SVG for a caption span: spans in the document face take the document's
/// caption face.
pub fn caption_svg(d: &Doc, span: &crate::captions::Span) -> String {
    let inner = span.svg();
    match (&d.doc_settings.caption_font, &span.font) {
        (Some(f), None) if !f.trim().is_empty() => {
            format!(r#"<g font-family="{},Arial,sans-serif">{inner}</g>"#, escape(f))
        }
        _ => inner,
    }
}

/// A new, empty caption with the document's caption face and spacing.
pub fn new_caption(d: &Doc, at: emath::Vec2) -> Caption {
    let mut c = Caption::plain(at, String::new());
    c.2.font = d.doc_settings.caption_font.clone();
    c.2.spacing = d.doc_settings.caption_spacing;
    c
}

/// Canvas fill behind the drawing.
pub fn canvas_background(d: &Doc) -> Color32 {
    match d.doc_settings.background {
        Some([r, g, b]) => Color32::from_rgb(r, g, b),
        None => Color32::WHITE,
    }
}

/// The document as printed: the background is dropped unless Print
/// Background Color is on.
pub fn for_print(d: &Doc, print_background: bool) -> Doc {
    let mut out = d.clone();
    if !print_background {
        out.doc_settings.background = None
    }
    out
}

/// Dialog tabs.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub enum Tab {
    #[default]
    Drawing,
    Labels,
    Captions,
    Colors,
    PropertyLabels,
    /// Biopolymer Display (R13-4).
    Biopolymer,
}

#[derive(Clone, Default)]
struct Draft {
    style: DrawingStyle,
    settings: DocSettings,
    tab: Tab,
    print_background: bool,
    /// The document's sequence display settings (R13-4).
    bio: crate::biopoly::BioDisplay,
}

fn draft_id() -> egui::Id {
    egui::Id::new("document_settings_draft")
}

/// A length edited in `unit`; `value` is in drawing units, `scale` printed
/// points per drawing unit.
fn length(ui: &mut egui::Ui, label: &str, value: &mut f32, scale: f32, unit: Unit, range: (f32, f32)) {
    ui.label(label);
    let per = scale / unit.points();
    let mut shown = *value * per;
    let decimals = if unit == Unit::Pt { 2 } else { 3 };
    ui.add(
        egui::DragValue::new(&mut shown)
            .range(range.0 * per..=range.1 * per)
            .speed(0.01 * per.max(0.01))
            .fixed_decimals(decimals)
            .suffix(format!(" {}", unit.name())),
    );
    *value = (shown / per.max(1e-6)).clamp(range.0, range.1);
    ui.end_row();
}

/// Document Settings dialog body. Edits a draft kept until OK or Cancel.
pub fn dialog_ui(ui: &mut egui::Ui, d: &Doc) {
    let mut draft = ui.ctx().data(|m| m.get_temp::<Draft>(draft_id())).unwrap_or_else(|| Draft {
        style: d.style,
        settings: d.doc_settings.clone(),
        tab: Tab::Drawing,
        print_background: crate::docstyle::prefs().print_background,
        bio: d.display.bio.clone(),
    });
    ui.heading("Document Settings");
    ui.horizontal(|ui| {
        for (t, name) in [
            (Tab::Drawing, "Drawing"),
            (Tab::Labels, "Atom Labels"),
            (Tab::Captions, "Text Captions"),
            (Tab::Colors, "Colors"),
            (Tab::PropertyLabels, "Property Labels"),
            (Tab::Biopolymer, "Biopolymer Display"),
        ] {
            ui.selectable_value(&mut draft.tab, t, name);
        }
    });
    ui.separator();
    let mut unit = crate::docstyle::prefs().unit;
    let s = &mut draft.style;
    let k = s.scale.max(1e-4);
    match draft.tab {
        Tab::Drawing => {
            ui.horizontal(|ui| {
                ui.label("Units");
                for u in Unit::ALL {
                    ui.selectable_value(&mut unit, u, u.name());
                }
            });
            egui::Grid::new("doc_settings_drawing").num_columns(2).show(ui, |ui| {
                length(ui, "Fixed length", &mut s.bond_length, k, unit, (10., 200.));
                ui.label("Bond spacing");
                let mut pct = s.spacing / L * 100.;
                ui.add(egui::DragValue::new(&mut pct).range(3. / L * 100.0..=12. / L * 100.).suffix(" % of length"));
                s.spacing = (pct * L / 100.).clamp(3., 12.);
                ui.end_row();
                length(ui, "Line width", &mut s.stroke, k, unit, (0.5, 4.));
                length(ui, "Bold width", &mut s.bold, k, unit, (1., 16.));
                length(ui, "Margin width", &mut s.margin_width, k, unit, (0., 24.));
                let mut fixed = s.hash == 0.;
                ui.label("Hash spacing");
                ui.horizontal(|ui| {
                    ui.checkbox(&mut fixed, "Fixed count");
                    if fixed {
                        s.hash = 0.
                    } else {
                        if s.hash == 0. {
                            s.hash = 4.
                        }
                        let per = k / unit.points();
                        let mut shown = s.hash * per;
                        ui.add(
                            egui::DragValue::new(&mut shown)
                                .range(2. * per..=24. * per)
                                .speed(0.01 * per.max(0.01))
                                .fixed_decimals(3)
                                .suffix(format!(" {}", unit.name())),
                        );
                        s.hash = (shown / per.max(1e-6)).clamp(2., 24.)
                    }
                });
                ui.end_row();
                ui.label("Chain angle");
                ui.add(egui::DragValue::new(&mut s.chain_angle).range(1.0..=179.).suffix("°"));
                ui.end_row();
            });
            ui.small(format!("Bonds print at {:.2} pt.", L * k));
        }
        Tab::Labels => {
            egui::Grid::new("doc_settings_labels").num_columns(2).show(ui, |ui| {
                ui.label("Font");
                crate::textfmt::font_combo(ui, "doc_label_font", &mut draft.settings.label_font);
                ui.end_row();
                length(ui, "Size", &mut s.label, k, Unit::Pt, (6., 48.));
                ui.label("Style");
                ui.horizontal(|ui| {
                    ui.checkbox(&mut draft.settings.label_bold, "Bold");
                    ui.checkbox(&mut draft.settings.label_italic, "Italic");
                });
                ui.end_row();
                ui.label("");
                ui.checkbox(&mut s.show_c, "Show terminal carbon labels");
                ui.end_row();
            });
            ui.small("The label face is used in exports and printouts.");
        }
        Tab::Captions => {
            egui::Grid::new("doc_settings_captions").num_columns(2).show(ui, |ui| {
                ui.label("Font");
                crate::textfmt::font_combo(ui, "doc_caption_font", &mut draft.settings.caption_font);
                ui.end_row();
                length(ui, "Size", &mut s.caption, k, Unit::Pt, (6., 48.));
            });
            ui.horizontal(|ui| {
                crate::textfmt::spacing_ui(ui, &mut draft.settings.caption_spacing, s.caption)
            });
            ui.small("New captions use this face and spacing.");
        }
        Tab::Colors => {
            ui.horizontal(|ui| {
                ui.color_edit_button_srgb(&mut s.ink);
                ui.label("Foreground");
            });
            ui.horizontal(|ui| {
                let mut on = draft.settings.background.is_some();
                let mut c = draft.settings.background.unwrap_or([255, 255, 255]);
                ui.checkbox(&mut on, "Background");
                ui.add_enabled_ui(on, |ui| ui.color_edit_button_srgb(&mut c));
                draft.settings.background = on.then_some(c);
            });
            ui.checkbox(&mut draft.print_background, "Print background color")
                .on_hover_text("Off: printouts use white paper whatever the background");
        }
        Tab::PropertyLabels => {
            egui::Grid::new("doc_settings_property_labels").num_columns(2).show(ui, |ui| {
                for prop in &crate::linked::Prop::ALL[..6] {
                    let key = prop.title();
                    ui.label(key);
                    let mut text = draft.settings.property_labels.get(key).cloned().unwrap_or_else(|| key.into());
                    ui.add(egui::TextEdit::singleline(&mut text).desired_width(180.).char_limit(64));
                    let text = text.trim();
                    if text.is_empty() || text == key {
                        draft.settings.property_labels.remove(key);
                    } else {
                        draft.settings.property_labels.insert(key.into(), text.into());
                    }
                    ui.end_row();
                }
            });
            ui.small("Labels used by linked analysis captions and Analysis ▸ Paste; captions update after OK.");
        }
        Tab::Biopolymer => crate::bio_display::settings_ui(ui, &mut draft.bio, false),
    }
    if unit != crate::docstyle::prefs().unit {
        crate::docstyle::set_unit(unit)
    }
    ui.ctx().data_mut(|m| m.insert_temp(draft_id(), draft));
}

/// The document with the draft applied (None when unchanged or invalid);
/// clears the draft. Call on OK.
pub fn dialog_apply(ctx: &egui::Context, d: &Doc) -> Option<Doc> {
    let draft = ctx.data_mut(|m| m.remove_temp::<Draft>(draft_id()))?;
    crate::docstyle::set_print_background(draft.print_background);
    if !draft.style.valid() || !draft.settings.valid() || !draft.bio.valid() {
        return None;
    }
    let mut out = d.clone();
    out.style = draft.style;
    out.doc_settings = draft.settings;
    // Sequences that follow the document are redrawn (R13-4).
    out.display.bio = draft.bio;
    crate::bio_display::doc_changed(&mut out, &d.display.bio);
    (out != *d).then_some(out)
}

/// Puts a draft with Biopolymer Display `bio` in place, as the dialog
/// would after editing that tab (tests).
#[cfg(test)]
pub fn draft_bio(ctx: &egui::Context, d: &Doc, bio: crate::biopoly::BioDisplay) {
    let draft = Draft {
        style: d.style,
        settings: d.doc_settings.clone(),
        tab: Tab::Biopolymer,
        print_background: crate::docstyle::prefs().print_background,
        bio,
    };
    ctx.data_mut(|m| m.insert_temp(draft_id(), draft));
}

/// Discards the draft (Cancel).
pub fn dialog_cancel(ctx: &egui::Context) {
    ctx.data_mut(|m| m.remove_temp::<Draft>(draft_id()));
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn margin_width_widens_the_gap_between_bond_end_and_label() {
        let mut d = Doc::from_smiles("CO").unwrap();
        // The O end of the C–O bond.
        let (c, o) = (d.atoms[0].p, d.atoms[1].p);
        let dir = (c - o).normalized();
        let nb = |d: &Doc| -> Vec<(usize, usize)> {
            d.bonds
                .iter()
                .enumerate()
                .filter(|(_, b)| b.0 == 1 || b.1 == 1)
                .map(|(k, b)| (b.0 + b.1 - 1, k))
                .collect()
        };
        let before = crate::labels::clip_nb(&d, 1, dir, &nb(&d));
        let old = d.style.margin_width;
        d.style.margin_width = 4.;
        let after = crate::labels::clip_nb(&d, 1, dir, &nb(&d));
        assert!((after - before - (4. - old)).abs() < 1e-4, "{before} {after}");
        // The drawn bond stops correspondingly earlier.
        let svg_wide = d.svg(false);
        d.style.margin_width = old;
        assert_ne!(svg_wide, d.svg(false));
    }

    #[test]
    fn old_documents_load_with_default_settings() {
        let json = serde_json::to_string(&Doc::from_smiles("C").unwrap()).unwrap();
        assert!(!json.contains("doc_settings"));
        assert!(!json.contains("margin_width") || json.contains("\"margin_width\":2"));
        let mut v: serde_json::Value = serde_json::from_str(&json).unwrap();
        v["style"].as_object_mut().unwrap().remove("margin_width");
        let d = Doc::parse(&v.to_string(), "bond").unwrap();
        assert_eq!(d.style.margin_width, crate::style::MARGIN_WIDTH);
        assert!(d.doc_settings.is_default());
        for f in ["examples/captions.bond", "examples/arrows.bond"] {
            if let Ok(text) = std::fs::read_to_string(f) {
                let d = Doc::parse(&text, "bond").unwrap();
                assert!(d.doc_settings.is_default());
            }
        }
    }

    #[test]
    fn background_and_faces_reach_svg_and_new_captions() {
        let mut d = Doc::from_smiles("CO").unwrap();
        assert!(!d.svg(false).contains("<rect"));
        d.doc_settings.background = Some([10, 20, 30]);
        d.doc_settings.label_font = Some("Times New Roman".into());
        d.doc_settings.label_bold = true;
        d.doc_settings.caption_font = Some("Courier New".into());
        d.doc_settings.caption_spacing = LineSpacing::Variable;
        let svg = d.svg(false);
        assert!(svg.contains(r##"fill="#0a141e""##), "{svg}");
        assert!(svg.contains(r#"font-family="Times New Roman,Arial,sans-serif" font-weight="bold""#));
        assert_eq!(canvas_background(&d), Color32::from_rgb(10, 20, 30));
        let c = new_caption(&d, emath::Vec2::ZERO);
        assert_eq!(c.2.font.as_deref(), Some("Courier New"));
        assert_eq!(c.2.spacing, LineSpacing::Variable);
        d.notes.push(Caption::plain(emath::vec2(0., 80.), "Note".into()));
        assert!(d.svg(false).contains(r#"<g font-family="Courier New,Arial,sans-serif">"#));
        // Printing drops the background unless asked for.
        assert!(!for_print(&d, false).svg(false).contains("#0a141e"));
        assert!(for_print(&d, true).svg(false).contains("#0a141e"));
    }
}
