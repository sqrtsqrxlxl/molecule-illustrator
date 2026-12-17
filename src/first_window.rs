//! The first window on common laptop and desktop screens (R9-4).
//!
//! - `style`: the application style, shared by `main` and the headless
//!   layout test so both lay out the same widgets.
//! - `fit_to_monitor`: the window opens at `START` points; on a screen where
//!   that does not fit (1366 × 768 at 100 %, anything at 150 % below
//!   1920 × 1200), the first frames maximize it instead, so no part of the
//!   window starts below the taskbar or past the screen edge. `MIN` is small
//!   enough for the work area of a 1366 × 768 screen at 150 %.
//! - `probe`/`probed`: the rectangles of the atom bar, the palette content
//!   and the status-bar row, recorded each frame so the layout test can check
//!   that nothing is clipped or overlaps.
use eframe::egui::*;

/// Inner size the window opens at, in points.
pub const START: [f32; 2] = [1220., 745.];
/// Smallest inner size, in points (the work area of 1366 × 768 at 150 % is
/// about 910 × 450).
pub const MIN: [f32; 2] = [720., 420.];
/// Points the title bar and the taskbar take from the monitor height, and
/// the window frame from its width.
const RESERVE_Y: f32 = 90.;
const RESERVE_X: f32 = 16.;

/// The application's widget style.
pub fn style(ctx: &Context) {
    let mut style = Style {
        visuals: Visuals::light(),
        ..Default::default()
    };
    style.visuals.panel_fill = Color32::from_rgb(245, 248, 252);
    style.visuals.selection.bg_fill = crate::render::BLUE;
    style.visuals.selection.stroke.color = Color32::WHITE;
    style.visuals.widgets.inactive.weak_bg_fill = Color32::from_rgb(231, 237, 245);
    style.spacing.button_padding = vec2(9., 6.);
    ctx.set_style(style);
}

/// True when a window with `inner` points fits a monitor of `monitor`
/// points, with its title bar and the taskbar.
pub fn fits(monitor: Vec2, inner: Vec2) -> bool {
    inner.x + RESERVE_X <= monitor.x && inner.y + RESERVE_Y <= monitor.y
}

/// Run at the top of every frame: once the monitor size is known, maximize
/// a window that does not fit. Acts once per run.
pub fn fit_to_monitor(ctx: &Context) {
    let id = Id::new("bondpaper first window fitted");
    if ctx.data(|m| m.get_temp::<bool>(id)).is_some() {
        return;
    }
    let (monitor, inner) = ctx.input(|i| (i.viewport().monitor_size, i.viewport().inner_rect));
    let (Some(monitor), Some(inner)) = (monitor, inner) else {
        // Not known yet on the very first frame.
        let n: u32 = ctx.data(|m| m.get_temp(id.with("frames"))).unwrap_or(0);
        if n > 10 {
            ctx.data_mut(|m| m.insert_temp(id, false));
        } else {
            ctx.data_mut(|m| m.insert_temp(id.with("frames"), n + 1));
            ctx.request_repaint();
        }
        return;
    };
    let fit = fits(monitor, inner.size());
    if !fit {
        ctx.send_viewport_cmd(ViewportCommand::Maximized(true));
    }
    ctx.data_mut(|m| m.insert_temp(id, !fit));
}

fn probe_id(name: &str) -> Id {
    Id::new(("bondpaper layout probe", name))
}
/// Records where a part of the window was laid out this frame.
pub fn probe(ctx: &Context, name: &str, r: Rect) {
    ctx.data_mut(|m| m.insert_temp(probe_id(name), r))
}
/// The rectangle `probe` recorded last.
#[cfg(test)]
pub fn probed(ctx: &Context, name: &str) -> Option<Rect> {
    ctx.data(|m| m.get_temp(probe_id(name)))
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::editor::Editor;
    use eframe::egui::containers::panel::PanelState;

    /// Inner size of the first window, in points, on a `w` × `h` pixel
    /// screen at `ppp` pixels per point: `START` when it fits, otherwise the
    /// maximized work area (taskbar 48 px and title bar 31 px, both scaled).
    fn first_window(w: f32, h: f32, ppp: f32) -> Vec2 {
        let monitor = vec2(w, h) / ppp;
        if fits(monitor, START.into()) {
            START.into()
        } else {
            vec2(w / ppp, (h - (48. + 31.) * ppp) / ppp)
        }
    }

    /// Lays out the first window headlessly and returns what is wrong.
    fn check(w: f32, h: f32, ppp: f32, smiles: Option<&str>) -> Vec<String> {
        let size = first_window(w, h, ppp);
        let screen = Rect::from_min_size(Pos2::ZERO, size);
        let ctx = Context::default();
        style(&ctx);
        crate::captions::install(&ctx);
        let mut e = Editor::default();
        e.r55.welcome = true;
        if let Some(smi) = smiles {
            e.doc = crate::model::Doc::from_smiles(smi).unwrap();
        }
        for _ in 0..4 {
            let mut input = RawInput {
                screen_rect: Some(screen),
                ..Default::default()
            };
            input.viewports.entry(ViewportId::ROOT).or_default().native_pixels_per_point = Some(ppp);
            let _ = ctx.run(input, |c| e.draw_ui(c));
        }
        assert!((ctx.pixels_per_point() - ppp).abs() < 1e-3);
        if std::env::var("LAYOUT_LOG").is_ok() {
            let pr = |id: &str| PanelState::load(&ctx, Id::new(id)).map(|p| p.rect);
            eprintln!("{w}x{h}@{ppp}: screen {screen:?} header {:?} palette {:?} status {:?} atom bar {:?} palette content {:?} status text {:?} welcome {:?}",
                pr("header"), pr("tools"), pr("info"), probed(&ctx, "atom bar"), probed(&ctx, "palette"), probed(&ctx, "status"),
                ctx.memory(|m| m.area_rect(Id::new("Welcome to Bondpaper"))));
            eprintln!("  message {:?} formula {:?}", probed(&ctx, "message"), probed(&ctx, "formula"));
        }
        let mut bad = vec![];
        let panel = |id: &str| PanelState::load(&ctx, Id::new(id)).map(|p| p.rect);
        let inside = |what: &str, r: Rect, bad: &mut Vec<String>| {
            if !screen.expand(0.5).contains_rect(r) {
                bad.push(format!("{what} {r:?} leaves the screen {screen:?}"))
            }
        };
        let (Some(header), Some(palette), Some(status)) = (panel("header"), panel("tools"), panel("info")) else {
            return vec!["a panel is missing".into()];
        };
        let atom_bar = probed(&ctx, "atom bar").expect("atom bar laid out");
        let palette_content = probed(&ctx, "palette").expect("palette laid out");
        let status_row = probed(&ctx, "status").expect("status bar laid out");
        let welcome = ctx
            .memory(|m| m.area_rect(Id::new("Welcome to Bondpaper")))
            .expect("welcome panel shown");
        for (what, r) in [
            ("header", header),
            ("atom bar", atom_bar),
            ("palette", palette),
            ("status bar", status),
            ("status text", status_row),
            ("welcome panel", welcome),
        ] {
            inside(what, r, &mut bad)
        }
        // Nothing is clipped inside its panel.
        if !header.expand(0.5).contains_rect(atom_bar) {
            bad.push(format!("atom bar {atom_bar:?} clipped by the header {header:?}"))
        }
        if palette_content.width() > palette.width() + 0.5 {
            bad.push(format!("palette content {palette_content:?} wider than the palette {palette:?}"))
        }
        if status_row.right() > status.right() + 0.5 {
            bad.push(format!("status text {status_row:?} runs past the status bar {status:?}"))
        }
        // The status message never runs under the formula and mass.
        let message = probed(&ctx, "message").expect("status message laid out");
        inside("status message", message, &mut bad);
        if smiles.is_some() {
            let formula = probed(&ctx, "formula").expect("formula laid out");
            inside("formula", formula, &mut bad);
            if message.right() > formula.left() + 0.5 {
                bad.push(format!("status message {message:?} overlaps the formula {formula:?}"))
            }
        }
        // The panels do not overlap one another.
        if palette.top() < header.bottom() - 0.5 || palette.bottom() > status.top() + 0.5 {
            bad.push(format!("palette {palette:?} overlaps the header {header:?} or status bar {status:?}"))
        }
        // The welcome panel sits on the canvas, clear of every panel.
        let canvas = Rect::from_min_max(pos2(palette.right(), header.bottom()), pos2(screen.right(), status.top()));
        if !canvas.expand(0.5).contains_rect(welcome) {
            bad.push(format!("welcome panel {welcome:?} is not inside the canvas {canvas:?}"))
        }
        bad
    }

    #[test]
    fn first_window_fits_laptop_and_desktop_screens_at_100_and_150_percent() {
        let mut all = vec![];
        for (w, h) in [(1366., 768.), (1920., 1080.)] {
            for ppp in [1.0, 1.5] {
                // The empty first window, and with a drawing (the status bar
                // then also shows its formula and mass).
                for smiles in [None, Some("CC(=O)Oc1ccccc1C(=O)O")] {
                    for b in check(w, h, ppp, smiles) {
                        all.push(format!("{w}x{h} at {}% ({smiles:?}): {b}", ppp * 100.))
                    }
                }
            }
        }
        assert!(all.is_empty(), "{all:#?}");
    }

    #[test]
    fn the_window_is_maximized_where_the_start_size_does_not_fit() {
        // 1920 × 1080 at 100 % keeps the start size; the other three are
        // maximized, and the minimum fits every work area.
        assert!(fits(vec2(1920., 1080.), START.into()));
        assert!(!fits(vec2(1366., 768.), START.into()));
        assert!(!fits(vec2(1920., 1080.) / 1.5, START.into()));
        assert!(!fits(vec2(1366., 768.) / 1.5, START.into()));
        for (w, h, ppp) in [(1366., 768., 1.0), (1366., 768., 1.5), (1920., 1080., 1.5)] {
            let work = first_window(w, h, ppp);
            assert!(work.x >= MIN[0] && work.y >= MIN[1], "{w}x{h}@{ppp}: {work:?}");
        }
        // The command is sent once, on a frame that knows the monitor.
        let ctx = Context::default();
        let mut sent = 0;
        for _ in 0..3 {
            let mut input = RawInput::default();
            let vp = input.viewports.entry(ViewportId::ROOT).or_default();
            vp.monitor_size = Some(vec2(1366., 768.));
            vp.inner_rect = Some(Rect::from_min_size(Pos2::ZERO, START.into()));
            let out = ctx.run(input, fit_to_monitor);
            sent += out
                .viewport_output
                .get(&ViewportId::ROOT)
                .map_or(0, |v| v.commands.iter().filter(|c| **c == ViewportCommand::Maximized(true)).count());
        }
        assert_eq!(sent, 1);
        // On a large monitor nothing is sent.
        let ctx = Context::default();
        let mut input = RawInput::default();
        let vp = input.viewports.entry(ViewportId::ROOT).or_default();
        vp.monitor_size = Some(vec2(2560., 1440.));
        vp.inner_rect = Some(Rect::from_min_size(Pos2::ZERO, START.into()));
        let out = ctx.run(input, fit_to_monitor);
        assert!(out.viewport_output.get(&ViewportId::ROOT).is_none_or(|v| v.commands.is_empty()));
    }
}
