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
}
#[derive(Clone, Copy, Debug, Serialize, Deserialize, PartialEq)]
pub enum Paper {
    A4,
    Letter,
    Drawing,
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
        }
    }
}
impl DrawingStyle {
    pub fn valid(&self) -> bool {
        (0.5..=4.).contains(&self.stroke)
            && (12.0..=24.).contains(&self.label)
            && (10.0..=40.).contains(&self.caption)
            && (3.0..=10.).contains(&self.spacing)
            && (0.0..=100.).contains(&self.margin)
            && (1..=6).contains(&self.png_scale)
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
        let source = if style.paper == Paper::Drawing {
            svg
        } else {
            let (mut w, mut h) = if style.paper == Paper::Letter {
                (612., 792.)
            } else {
                (595.28, 841.89)
            };
            if style.landscape {
                std::mem::swap(&mut w, &mut h)
            }
            let (lo, hi) = self.drawing_bounds();
            let size = hi - lo + Vec2::splat(120.);
            let scale = ((w - style.margin * 2.) / size.x)
                .min((h - style.margin * 2.) / size.y)
                .min(1.);
            let x = (w - scale * size.x) * 0.5;
            let y = (h - scale * size.y) * 0.5;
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
        ui.strong("Drawing settings");
        ui.horizontal(|ui| {
            ui.color_edit_button_srgb(&mut s.ink);
            ui.label("Ink");
        });
        ui.checkbox(&mut s.show_c, "Show carbon labels");
        ui.add(Slider::new(&mut s.stroke, 0.5..=4.).text("Line width"));
        ui.add(Slider::new(&mut s.spacing, 3.0..=10.).text("Bond spacing"));
        ui.add(Slider::new(&mut s.label, 12.0..=24.).text("Atom size"));
        ui.add(Slider::new(&mut s.caption, 10.0..=40.).text("Text size"));
        ui.separator();
        ui.strong("Output");
        ui.add(Slider::new(&mut s.png_scale, 1..=6).text("PNG scale"));
        ui.horizontal(|ui| {
            ui.label("PDF");
            ui.selectable_value(&mut s.paper, Paper::A4, "A4");
            ui.selectable_value(&mut s.paper, Paper::Letter, "Letter");
            ui.selectable_value(&mut s.paper, Paper::Drawing, "Drawing");
        });
        if s.paper != Paper::Drawing {
            ui.checkbox(&mut s.landscape, "Landscape");
            ui.add(Slider::new(&mut s.margin, 0.0..=100.).text("Margin (pt)"));
        }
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
