//! "Change Settings?" on paste (WP-A): a CDX/CDXML drawing pasted into an
//! empty document whose drawing settings differ can either bring its own
//! settings (bond length, line widths, label and caption sizes; the drawing
//! keeps its printed size) or be scaled to the document's bond length.
use crate::{editor::Editor, model::Doc, style::DrawingStyle};
use eframe::egui::*;

fn empty(d: &Doc) -> bool {
    d.atoms.is_empty()
        && d.notes.is_empty()
        && d.figures.is_empty()
        && d.arrows.is_empty()
        && d.plates.is_empty()
}
/// Printed bond length, line width, label and caption size in points.
fn printed(s: &DrawingStyle) -> [f32; 4] {
    [s.bond_length, s.stroke, s.label, s.caption].map(|v| v * s.scale)
}
/// True when pasting `src` into `doc` should ask whether to adopt its settings.
pub fn should_ask(doc: &Doc, src: &Doc) -> bool {
    empty(doc)
        && !empty(src)
        && printed(&doc.style)
            .iter()
            .zip(printed(&src.style))
            .any(|(a, b)| (a - b).abs() > 0.05)
}
/// `target` with the drawing settings of `src` (paper and output options stay).
pub fn adopted(target: DrawingStyle, src: DrawingStyle) -> DrawingStyle {
    DrawingStyle {
        stroke: src.stroke,
        label: src.label,
        caption: src.caption,
        spacing: src.spacing,
        scale: src.scale,
        bold: src.bold,
        hash: src.hash,
        bond_length: src.bond_length,
        chain_angle: src.chain_angle,
        ..target
    }
}

impl Editor {
    /// Finishes a paste waiting on the Change Settings question: `adopt`
    /// takes the pasted drawing's settings, otherwise it is autoscaled.
    pub fn resolve_paste_settings(&mut self, adopt: bool) {
        let Some(d) = self.paste_settings.take() else {
            return;
        };
        if adopt {
            let style = adopted(self.doc.style, d.style);
            self.insert_doc(*d);
            // Same undo step as the paste: the entry holds the old settings.
            self.doc.style = style;
            self.status = "Pasted with the drawing's own settings".into()
        } else {
            self.insert_external(*d);
            self.status = "Pasted and scaled to this document".into()
        }
    }
    pub fn paste_settings_ui(&mut self, ctx: &Context) {
        let Some(d) = &self.paste_settings else {
            return;
        };
        let [bond, line, label, _] = printed(&d.style);
        let [own, ..] = printed(&self.doc.style);
        let mut answer = None;
        Modal::new(Id::new("paste_settings")).show(ctx, |ui| {
            ui.heading("Use the pasted drawing's settings?");
            ui.label(format!(
                "The drawing on the clipboard was made with {bond:.1} pt bonds, {line:.2} pt lines and {label:.1} pt labels. This document uses {own:.1} pt bonds."
            ));
            ui.small("Adopting keeps the pasted drawing at its original size; otherwise it is scaled to this document's bond length.");
            ui.horizontal(|ui| {
                if ui.button("Adopt settings").clicked() {
                    answer = Some(true)
                }
                if ui.button("Scale to document").clicked() {
                    answer = Some(false)
                }
            });
        });
        if let Some(a) = answer {
            self.resolve_paste_settings(a)
        }
    }
}
