//! View ▸ Add Splitter (Ctrl+Shift+Alt+S, R6-6): the canvas splits into
//! two views of the same document, one above the other. Each view has its
//! own scroll position and magnification; an edit in either shows in both
//! at once, because both draw the one document.
//!
//! The editor's own `zoom`, `pan` and `fit` always belong to the view under
//! the pointer (the active view), so every view command (F5–F8, Zoom,
//! Show Document, the scroll wheel) acts on that view; the other view's
//! values wait in [`Split::other`]. Drag the bar between the views to
//! resize them; choose the command again (Remove Splitter) to go back to
//! one view, which keeps the active view's position.
use crate::editor::Editor;
use eframe::egui::*;

/// Height of the bar between the two views.
pub const BAR: f32 = 7.;
/// Smallest height of a view.
const MIN_VIEW: f32 = 40.;

pub struct Split {
    pub on: bool,
    /// Share of the height given to the upper view.
    pub frac: f32,
    /// Zoom, pan and fit of the view the editor is not showing.
    pub other: (f32, Vec2, bool),
    /// The view the editor's own values belong to: 0 upper, 1 lower.
    pub active: usize,
    /// True while the inactive view draws (no gesture, label editor or
    /// drop target there).
    pub passive: bool,
}
impl Default for Split {
    fn default() -> Self {
        Self {
            on: false,
            frac: 0.5,
            other: (1., Vec2::ZERO, false),
            active: 0,
            passive: false,
        }
    }
}

/// Adds the splitter (the second view starts where the first is) or
/// removes it (the active view stays).
pub fn toggle(e: &mut Editor) {
    let s = &mut e.split;
    if s.on {
        s.on = false;
        e.status = "Splitter removed".into();
    } else {
        *s = Split {
            on: true,
            other: (e.zoom, e.pan, false),
            ..Default::default()
        };
        e.status = "Two views: scroll each on its own; edits show in both".into();
    }
}
/// View ▸ Add Splitter, after Show Reaction Interpretation.
pub fn menu_extras(menu: crate::commands::Menu, v: &mut Vec<crate::menus::Item>) {
    use crate::{commands::Cmd, menus::Item};
    if menu == crate::commands::Menu::View {
        let at = v
            .iter()
            .position(|it| matches!(it, Item::Cmd(Cmd::ShowReactionInterpretation)))
            .map_or(v.len(), |i| i + 1);
        v.insert(at, Item::Cmd(Cmd::Splitter))
    }
}
fn swap_view(e: &mut Editor) {
    let mine = (e.zoom, e.pan, e.fit);
    (e.zoom, e.pan, e.fit) = e.split.other;
    e.split.other = mine;
}
/// Makes view `k` the active one.
pub fn activate(e: &mut Editor, k: usize) {
    if e.split.on && k != e.split.active && k < 2 {
        swap_view(e);
        e.split.active = k
    }
}
/// Zoom and pan of view `k` (0 upper, 1 lower).
#[cfg(test)]
pub fn view(e: &Editor, k: usize) -> (f32, Vec2) {
    if !e.split.on || k == e.split.active {
        (e.zoom, e.pan)
    } else {
        (e.split.other.0, e.split.other.1)
    }
}
/// The two view rectangles and the bar inside `full`.
pub fn rects(full: Rect, frac: f32) -> [Rect; 3] {
    let room = (full.height() - BAR).max(0.);
    let top = (room * frac).clamp(MIN_VIEW.min(room * 0.5), (room - MIN_VIEW).max(room * 0.5));
    let upper = Rect::from_min_size(full.min, vec2(full.width(), top));
    let bar = Rect::from_min_size(pos2(full.left(), full.top() + top), vec2(full.width(), BAR));
    let lower = Rect::from_min_max(pos2(full.left(), bar.bottom()), full.max);
    [upper, lower, bar]
}

/// The central canvas: one view, or two with the splitter.
pub fn show(e: &mut Editor, ui: &mut Ui) {
    if !e.split.on {
        e.canvas(ui);
        return;
    }
    let full = ui.available_rect_before_wrap();
    let [upper, lower, bar] = rects(full, e.split.frac);
    let grip = ui.interact(bar, ui.id().with("splitter_bar"), Sense::click_and_drag());
    if grip.hovered() || grip.dragged() {
        ui.ctx().set_cursor_icon(CursorIcon::ResizeVertical)
    }
    if grip.dragged() {
        if let Some(p) = ui.input(|i| i.pointer.interact_pos()) {
            let room = (full.height() - BAR).max(1.);
            e.split.frac = ((p.y - full.top() - BAR * 0.5) / room).clamp(0.05, 0.95)
        }
    }
    if grip.double_clicked() {
        e.split.frac = 0.5
    }
    let painter = ui.painter();
    painter.rect_filled(bar, 0., Color32::from_rgb(214, 221, 231));
    let c = bar.center();
    for dx in [-14., 0., 14.] {
        painter.circle_filled(c + vec2(dx, 0.), 1.6, Color32::from_rgb(120, 130, 145));
    }
    // The view under the pointer becomes active, unless a gesture that
    // started in the other one is still going.
    if e.start.is_none() && !grip.dragged() {
        if let Some(p) = ui.input(|i| i.pointer.hover_pos()) {
            if upper.contains(p) {
                activate(e, 0)
            } else if lower.contains(p) {
                activate(e, 1)
            }
        }
    }
    let views = [upper, lower];
    let active = e.split.active;
    // The inactive view first, so the active view's pointer tracking,
    // hot spot and view size are what the rest of the frame sees.
    for k in [1 - active, active] {
        let mut child = ui.new_child(UiBuilder::new().max_rect(views[k]).id_salt(("splitter_view", k)));
        child.set_clip_rect(views[k]);
        if k == active {
            e.canvas(&mut child)
        } else {
            swap_view(e);
            let start = e.start.take();
            let lasso = std::mem::take(&mut e.lasso);
            e.split.passive = true;
            e.canvas(&mut child);
            e.split.passive = false;
            e.start = start;
            e.lasso = lasso;
            swap_view(e)
        }
    }
    ui.advance_cursor_after_rect(full);
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::model::L;

    fn frame(ctx: &Context, e: &mut Editor, pointer: Option<Pos2>, scroll: f32) -> FullOutput {
        let mut events = vec![];
        if let Some(p) = pointer {
            events.push(Event::PointerMoved(p))
        }
        if scroll != 0. {
            events.push(Event::MouseWheel {
                unit: MouseWheelUnit::Point,
                delta: vec2(0., scroll),
                modifiers: Modifiers::NONE,
            })
        }
        let input = RawInput {
            screen_rect: Some(Rect::from_min_size(Pos2::ZERO, vec2(800., 600.))),
            events,
            ..Default::default()
        };
        ctx.run(input, |ctx| {
            CentralPanel::default().frame(Frame::NONE).show(ctx, |ui| show(e, ui));
        })
    }
    /// Texts painted inside `r` that read `t`.
    fn painted(out: &FullOutput, r: Rect, t: &str) -> usize {
        out.shapes
            .iter()
            .filter(|s| r.contains_rect(s.clip_rect))
            .filter(|s| matches!(&s.shape, epaint::Shape::Text(x) if x.galley.text() == t))
            .count()
    }

    #[test]
    fn two_views_scroll_alone_and_show_every_edit() {
        let ctx = Context::default();
        let mut e = Editor {
            pan: vec2(10., 20.),
            ..Default::default()
        };
        toggle(&mut e);
        assert!(e.split.on);
        assert_eq!(view(&e, 1), (e.zoom, vec2(10., 20.)), "the second view starts where the first is");
        let full = Rect::from_min_size(Pos2::ZERO, vec2(800., 600.));
        let [upper, lower, _] = rects(full, 0.5);
        assert!(upper.bottom() < lower.top() && upper.height() > 250. && lower.height() > 250.);
        // Pointer in the lower view: it becomes active; scrolling there
        // zooms only that view.
        frame(&ctx, &mut e, Some(lower.center()), 0.);
        frame(&ctx, &mut e, Some(lower.center()), 0.);
        assert_eq!(e.split.active, 1);
        for _ in 0..4 {
            frame(&ctx, &mut e, Some(lower.center()), 120.);
        }
        // Let smooth scrolling finish in the lower view.
        for _ in 0..120 {
            frame(&ctx, &mut e, Some(lower.center()), 0.);
        }
        let (z_low, _) = view(&e, 1);
        let (z_up, p_up) = view(&e, 0);
        assert!(z_low > 1.05, "lower view zoomed: {z_low}");
        assert_eq!((z_up, p_up), (1., vec2(10., 20.)), "upper view unchanged");
        // Back to the upper view: its own values come back.
        frame(&ctx, &mut e, Some(upper.center()), 0.);
        assert_eq!(e.split.active, 0);
        assert_eq!((e.zoom, e.pan), (1., vec2(10., 20.)));
        assert!((view(&e, 1).0 - z_low).abs() < 1e-6);
        // An edit appears in both views (both draw more shapes).
        let before = frame(&ctx, &mut e, Some(upper.center()), 0.);
        assert_eq!((painted(&before, upper, "O"), painted(&before, lower, "O")), (0, 0));
        let mut d = e.doc.clone();
        let i = d.add(vec2(-10., -10.), "C");
        let j = d.add(vec2(-10. + L, -10.), "O");
        d.link(i, j, 1);
        e.change(d);
        let after = frame(&ctx, &mut e, Some(upper.center()), 0.);
        assert_eq!(painted(&after, upper, "O"), 1, "upper view shows the new atom");
        assert_eq!(painted(&after, lower, "O"), 1, "lower view shows the new atom");
        // Removing the splitter keeps the active view.
        toggle(&mut e);
        assert!(!e.split.on);
        assert_eq!((e.zoom, e.pan), (1., vec2(10., 20.)));
        frame(&ctx, &mut e, Some(upper.center()), 0.);
    }

    #[test]
    fn bar_limits_and_menu_text() {
        let full = Rect::from_min_size(Pos2::ZERO, vec2(400., 300.));
        for f in [0., 0.05, 0.5, 0.95, 1.] {
            let [u, l, b] = rects(full, f);
            assert!(u.height() >= MIN_VIEW - 0.01 && l.height() >= MIN_VIEW - 0.01, "{f}");
            assert!((u.height() + l.height() + b.height() - 300.).abs() < 0.01);
        }
        let mut e = Editor::default();
        assert_eq!(e.menu_text(crate::commands::Cmd::Splitter), "Add Splitter");
        toggle(&mut e);
        assert_eq!(e.menu_text(crate::commands::Cmd::Splitter), "Remove Splitter");
        assert_eq!(
            crate::commands::lookup(Modifiers { ctrl: true, command: true, shift: true, alt: true, ..Default::default() }, Key::S),
            Some(crate::commands::Cmd::Splitter)
        );
    }
}
