//! View zoom (WP-D): the header zoom combo with fixed presets and Other…,
//! the 1–999 % range, and Magnify/Reduce that keep the selection (or the
//! last drawn object) in view.
use crate::{commands::Cmd, editor::Editor};
use eframe::egui::*;
use emath::Vec2 as V;

/// Header combo presets, in percent.
pub const PRESETS: [f32; 10] = [12., 25., 50., 75., 100., 150., 200., 400., 600., 800.];
pub const MIN_PERCENT: f32 = 1.;
pub const MAX_PERCENT: f32 = 999.;
/// Magnify (F7) multiplies, Reduce (F8) divides by this factor.
pub const STEP: f32 = 1.5;
/// Pixels kept between the focus point and the canvas edge.
const MARGIN: f32 = 24.;

pub fn clamp(zoom: f32) -> f32 {
    if zoom.is_finite() {
        zoom.clamp(MIN_PERCENT / 100., MAX_PERCENT / 100.)
    } else {
        1.
    }
}

/// True when world point `p` is inside a canvas of `view` pixels drawn with
/// `pan` and `zoom` (see `Editor::canvas`: screen = centre + (pan + p) * zoom).
pub fn visible(p: V, pan: V, zoom: f32, view: V) -> bool {
    let off = (pan + p) * zoom;
    let half = (view * 0.5 - V::splat(MARGIN)).max(V::ZERO);
    off.x.abs() <= half.x && off.y.abs() <= half.y
}

impl Editor {
    /// The point Magnify and Reduce keep in view: the selection centre, or
    /// else the last drawn object.
    pub fn zoom_focus(&self) -> Option<V> {
        if self.selection.len() > 0 {
            let (lo, hi) = self.selection.crop(&self.doc).bounds();
            return Some((lo + hi) * 0.5);
        }
        let d = &self.doc;
        d.atoms
            .last()
            .map(|a| a.p)
            .or_else(|| d.notes.last().map(|n| n.0))
            .or_else(|| d.figures.last().map(|f| f.center))
            .or_else(|| d.arrows.last().map(|a| (a.0 + a.1) * 0.5))
            .or_else(|| d.plates.last().map(|p| p.rect().center().to_vec2()))
    }
    /// Zooms about the canvas centre; when the focus point would leave the
    /// canvas it is centred instead.
    pub fn zoom_to(&mut self, zoom: f32) {
        self.zoom = clamp(zoom);
        if let Some(f) = self.zoom_focus() {
            let view = self.cmds.view;
            if view.min_elem() <= 0. || !visible(f, self.pan, self.zoom, view) {
                self.pan = -f
            }
        }
    }
    pub fn zoom_by(&mut self, factor: f32) {
        self.zoom_to(self.zoom * factor)
    }
    pub fn set_zoom_percent(&mut self, percent: f32) {
        self.zoom_to(percent / 100.)
    }
    /// The zoom combo in the menu bar.
    pub fn zoom_combo(&mut self, ui: &mut Ui, ctx: &Context) {
        let current = format!("{:.0}%", self.zoom * 100.);
        ComboBox::from_id_salt("zoom_combo")
            .width(72.)
            .selected_text(current)
            .show_ui(ui, |ui| self.zoom_presets(ui, ctx))
            .response
            .on_hover_text("Zoom (F5 actual size)");
    }
    /// Zoom presets and Other…, shared by the combo and View > Zoom.
    pub fn zoom_presets(&mut self, ui: &mut Ui, ctx: &Context) {
        for p in PRESETS {
            let on = (self.zoom * 100. - p).abs() < 0.5;
            if ui.selectable_label(on, format!("{p:.0}%")).clicked() {
                self.set_zoom_percent(p);
                ui.close_menu()
            }
        }
        ui.separator();
        if ui.button(crate::commands::label(Cmd::ZoomOther)).clicked() {
            self.exec(Cmd::ZoomOther, ctx);
            ui.close_menu()
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::commands::Dialog;
    use eframe::egui::vec2;
    #[test]
    fn presets_and_other() {
        let ctx = Context::default();
        let mut e = Editor::default();
        e.set_zoom_percent(400.);
        assert_eq!(e.zoom, 4.0);
        e.set_zoom_percent(800.);
        assert_eq!(e.zoom, 8.0);
        e.set_zoom_percent(5000.);
        assert!((e.zoom - 9.99).abs() < 1e-6, "limit is 999 %");
        e.set_zoom_percent(0.);
        assert!((e.zoom - 0.01).abs() < 1e-6);
        assert!(e.exec(Cmd::ZoomOther, &ctx));
        assert!(matches!(e.cmds.dialog, Some(Dialog::Zoom { .. })));
        // Magnify reaches past the old 5x ceiling.
        e.zoom = 6.;
        e.exec(Cmd::Magnify, &ctx);
        assert!((e.zoom - 9.).abs() < 1e-4);
        e.exec(Cmd::Magnify, &ctx);
        assert!((e.zoom - 9.99).abs() < 1e-4);
    }
    #[test]
    fn magnify_keeps_the_selection_in_view() {
        let ctx = Context::default();
        let mut e = Editor::default();
        e.doc.add(vec2(0., 0.), "C");
        let far = e.doc.add(vec2(300., 180.), "O");
        e.cmds.view = vec2(800., 600.);
        e.pan = V::ZERO;
        e.zoom = 1.;
        e.selection.atoms = vec![far];
        assert!(visible(vec2(300., 180.), e.pan, e.zoom, e.cmds.view));
        e.exec(Cmd::Magnify, &ctx);
        let centre = vec2(300., 180.);
        assert!(visible(centre, e.pan, e.zoom, e.cmds.view), "pan {:?}", e.pan);
        // A selection already in view does not move the view.
        e.selection.atoms = vec![0];
        e.pan = V::ZERO;
        e.exec(Cmd::Reduce, &ctx);
        assert_eq!(e.pan, V::ZERO);
        // Without a selection the last drawn object stays in view.
        e.selection = Default::default();
        e.zoom = 4.;
        e.pan = V::ZERO;
        e.exec(Cmd::Magnify, &ctx);
        assert!(visible(centre, e.pan, e.zoom, e.cmds.view));
    }
}
