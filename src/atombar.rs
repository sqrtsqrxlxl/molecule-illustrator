//! The atom bar under the menu bar (R5-1).
//!
//! One compact row that fits a 1366-pixel laptop window: the eighteen common
//! elements, Periodic (the periodic table), the Atom, Label and Isotope
//! menus, Numbers, More (three further elements, Reaction Map and Query),
//! Templates, and Analyze / Color / Grid at the right. The tool's gesture
//! help lives in the status bar (`toolhelp`), not here.
use crate::editor::{Editor, Tool};
use crate::model::ELEMENTS;
use crate::render::{color, BLUE};
use eframe::egui::*;

/// Elements with their own button.
pub const SHOWN: usize = 18;
/// Text of the periodic-table button (never "Table": that is the Table tool).
pub const PERIODIC: &str = "Periodic";

impl Editor {
    pub fn atom_bar(&mut self, ui: &mut Ui) {
        ui.horizontal_wrapped(|ui| {
            ui.spacing_mut().item_spacing.x = 4.;
            ui.spacing_mut().button_padding.x = 7.;
            for (i, e) in ELEMENTS.iter().take(SHOWN).enumerate() {
                if ui
                    .add_sized(
                        [26., 24.],
                        Button::new(RichText::new(e.0).color(color(e.0)).strong()).selected(self.tool == Tool::Atom(i)),
                    )
                    .on_hover_text(format!("{} tool: click an atom to change it, or empty space for a new atom", e.0))
                    .clicked()
                {
                    self.tool = Tool::Atom(i);
                    self.selection = Default::default()
                }
            }
            if ui.button(PERIODIC).on_hover_text("Periodic table (Ctrl+Shift+T)").clicked() {
                self.open_table()
            }
            ui.menu_button("Atom", |ui| self.atom_menu(ui));
            ui.menu_button("Label", |ui| self.label_menu(ui));
            ui.menu_button("Isotope", |ui| self.isotope_menu(ui));
            if ui
                .selectable_label(self.tool == Tool::Number, "Numbers")
                .on_hover_text("Atom numbering tool")
                .clicked()
            {
                self.start_numbering()
            }
            ui.menu_button("More", |ui| {
                for (i, e) in ELEMENTS.iter().enumerate().skip(SHOWN).take(3) {
                    if ui.button(e.0).clicked() {
                        self.tool = Tool::Atom(i);
                        self.selection = Default::default();
                        ui.close_menu()
                    }
                }
                ui.separator();
                ui.menu_button("Reaction map", |ui| self.map_menu(ui));
                ui.menu_button("Query", |ui| self.query_menu(ui));
            });
            if ui.button("Templates").clicked() {
                self.library.open = true;
                self.library.reload()
            }
            if self.tool == Tool::Template {
                ui.label(RichText::new(&self.library.name).color(BLUE));
            }
            ui.with_layout(Layout::right_to_left(Align::Center), |ui| {
                if ui.toggle_value(&mut self.analysis_open, "Analyze").changed() && !self.doc.atoms.is_empty() {
                    self.fit = true
                }
                ui.checkbox(&mut self.colors, "Color");
                ui.checkbox(&mut self.grid, "Grid");
            });
        });
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Height of the atom bar in a window `width` pixels wide, with the
    /// application's button padding.
    fn bar_height(width: f32) -> f32 {
        let ctx = Context::default();
        ctx.style_mut(|s| s.spacing.button_padding = vec2(9., 6.));
        let mut e = Editor::default();
        let mut h = 0.;
        for _ in 0..2 {
            let input = RawInput {
                screen_rect: Some(Rect::from_min_size(Pos2::ZERO, vec2(width, 768.))),
                ..Default::default()
            };
            let _ = ctx.run(input, |c| {
                TopBottomPanel::top("header").show(c, |ui| {
                    h = ui.scope(|ui| e.atom_bar(ui)).response.rect.height();
                });
            });
        }
        h
    }

    #[test]
    fn the_header_fits_a_laptop_window_on_one_row() {
        let one_row = bar_height(1920.);
        assert!(one_row > 10. && one_row < 34., "{one_row}");
        let laptop = bar_height(1366.);
        assert!((laptop - one_row).abs() < 1., "wraps at 1366 px: {laptop} vs {one_row}");
        // A narrow window still shows everything, on two rows.
        assert!(bar_height(700.) > one_row + 10.);
    }
}
