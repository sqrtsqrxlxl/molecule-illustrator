use crate::{editor::Editor, files::Result, model::Doc};
use eframe::egui::*;
use resvg::usvg;
use serde::{Deserialize, Serialize};
#[derive(Clone, Copy, Debug, Serialize, Deserialize, PartialEq)]
#[serde(default)]
pub struct DrawingStyle {
    pub stroke: f32,
    pub label: f32,
    pub caption: f32,
    pub spacing: f32,
    pub ink: [u8; 3],
    pub show_c: bool,
    pub paper: Paper,
    pub landscape: bool,
    pub margin: f32,
    pub png_scale: u32,
    /// Printed points per drawing unit (bond length L is 48 units).
    pub scale: f32,
    /// Bold bond width in drawing units.
    pub bold: f32,
    /// Hashed bond line spacing in drawing units; 0 keeps the fixed line count.
    pub hash: f32,
    /// Length of new bonds in drawing units while Fixed Lengths is on.
    pub bond_length: f32,
    /// Angle between successive bonds of chains drawn with the chain tools.
    pub chain_angle: f32,
    /// Autonumber Reaction style and first value (WP-F).
    #[serde(default)]
    pub rxn_numbers: crate::autonumber::NumberStyle,
    /// Margin Width: clearance between a bond end and an atom label, in
    /// drawing units (Document Settings ▸ Drawing, WP-G).
    #[serde(default = "default_margin_width")]
    pub margin_width: f32,
    /// Page Setup ▸ Scaling: printed size as a multiple of the document
    /// scale (1 = 100 %), applied to printing and PDF pages (R4-4).
    #[serde(default = "default_page_scale")]
    pub page_scale: f32,
    /// Page Setup ▸ Paper source: the printer bin (`DMBIN_*` number); 0 lets
    /// the printer choose (R4-4, `crate::pagesize`).
    #[serde(default)]
    pub paper_source: u16,
}
fn default_page_scale() -> f32 {
    1.
}
/// Margin width that reproduces the clearance used before the setting existed.
pub const MARGIN_WIDTH: f32 = 2.;
fn default_margin_width() -> f32 {
    MARGIN_WIDTH
}
#[derive(Clone, Copy, Debug, Serialize, Deserialize, PartialEq)]
pub enum Paper {
    A4,
    Letter,
    Drawing,
    // R4-4 additions (add-only); sizes and names in `crate::pagesize`.
    Legal,
    Tabloid,
    A3,
    A5,
    B5,
    /// Custom width and height in points (portrait orientation).
    Custom(f32, f32),
}
impl Default for DrawingStyle {
    fn default() -> Self {
        Self {
            stroke: 1.8,
            label: 18.,
            caption: 18.,
            spacing: 5.,
            ink: [24, 36, 54],
            show_c: false,
            paper: Paper::A4,
            landscape: false,
            margin: 36.,
            png_scale: 3,
            scale: 1.,
            bold: 5.,
            hash: 0.,
            bond_length: crate::model::L,
            chain_angle: 120.,
            rxn_numbers: Default::default(),
            margin_width: MARGIN_WIDTH,
            page_scale: 1.,
            paper_source: 0,
        }
    }
}
impl DrawingStyle {
    pub fn valid(&self) -> bool {
        (0.5..=4.).contains(&self.stroke)
            && (6.0..=48.).contains(&self.label)
            && (6.0..=48.).contains(&self.caption)
            && (3.0..=12.).contains(&self.spacing)
            && (0.05..=4.).contains(&self.scale)
            && (1.0..=16.).contains(&self.bold)
            && (self.hash == 0. || (2.0..=24.).contains(&self.hash))
            && (0.0..=100.).contains(&self.margin)
            && (1..=6).contains(&self.png_scale)
            && (10.0..=200.).contains(&self.bond_length)
            && (0.0..=24.).contains(&self.margin_width)
            && crate::pagesize::valid_scale(self.page_scale)
            && self.paper.valid()
    }
    pub fn color(self) -> Color32 {
        Color32::from_rgb(self.ink[0], self.ink[1], self.ink[2])
    }
}
pub fn parse_svg(source: &str) -> Result<usvg::Tree> {
    static FONTS: std::sync::OnceLock<std::sync::Arc<usvg::fontdb::Database>> =
        std::sync::OnceLock::new();
    let db = FONTS.get_or_init(|| {
        let mut db = usvg::fontdb::Database::new();
        db.load_system_fonts();
        std::sync::Arc::new(db)
    });
    let options = usvg::Options {
        fontdb: db.clone(),
        ..Default::default()
    };
    usvg::Tree::from_str(source, &options).map_err(|e| e.to_string())
}
impl Doc {
    pub fn pdf(&self, colored: bool) -> Result<Vec<u8>> {
        let style = self.style;
        let svg = self.svg(colored);
        let source = if style.paper == Paper::Drawing && style.scale == 1. && style.page_scale == 1. {
            svg
        } else {
            // Shared with the canvas page outline so both always agree.
            let (page, scale, offset) = crate::docstyle::layout(self);
            let (w, h, x, y) = (page.x, page.y, offset.x, offset.y);
            format!(
                r#"<svg xmlns="http://www.w3.org/2000/svg" width="{w}" height="{h}"><g transform="translate({x} {y}) scale({scale})">{svg}</g></svg>"#
            )
        };
        let tree = parse_svg(&source)?;
        svg2pdf::to_pdf(&tree, Default::default(), Default::default()).map_err(|e| e.to_string())
    }
}
impl Editor {
    pub fn style_menu(&mut self, ui: &mut Ui) {
        let mut s = self.doc.style;
        if self.preset_menu(ui) {
            return;
        }
        ui.strong("Drawing settings");
        ui.horizontal(|ui| {
            ui.color_edit_button_srgb(&mut s.ink);
            ui.label("Ink");
        });
        ui.checkbox(&mut s.show_c, "Show carbon labels");
        ui.add(Slider::new(&mut s.stroke, 0.5..=4.).text("Line width"));
        ui.add(Slider::new(&mut s.spacing, 3.0..=12.).text("Bond spacing"));
        ui.add(Slider::new(&mut s.bold, 1.0..=16.).text("Bold width"));
        crate::bonds::settings_ui(self, ui, &mut s);
        ui.add(Slider::new(&mut s.label, 6.0..=48.).text("Atom size"));
        ui.add(Slider::new(&mut s.caption, 6.0..=48.).text("Text size"));
        ui.separator();
        // R16-4: folded by default so the submenu fits a 1366 × 768 screen
        // at 150 %.
        CollapsingHeader::new("Output").id_salt("docstyle_output").show(ui, |ui| {
            let mut o = crate::imgexport::ImageOptions::saved();
            ui.horizontal(|ui| {
                ui.add(DragValue::new(&mut o.dpi).range(72..=1200).suffix(" dpi"));
                ui.label("Image resolution");
            });
            ui.checkbox(&mut o.transparent, "Transparent PNG/GIF");
            if o != crate::imgexport::ImageOptions::saved() {
                crate::docstyle::set_image_options(o.dpi, o.transparent)
            }
            ui.horizontal(|ui| {
                ui.label("PDF");
                crate::pagesize::paper_combo(ui, "style_paper", &mut s.paper);
            });
            if s.paper != Paper::Drawing {
                ui.checkbox(&mut s.landscape, "Landscape");
                ui.add(Slider::new(&mut s.margin, 0.0..=100.).text("Margin (pt)"));
            }
        });
        if ui.button("Restore defaults").clicked() {
            s = DrawingStyle::default()
        }
        if self.doc.style != s {
            let mut d = self.doc.clone();
            d.style = s;
            self.change(d)
        }
    }
}
