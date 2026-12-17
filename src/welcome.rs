//! First-launch welcome panel, Help ▸ Getting Started and the interface
//! theme (Preferences ▸ General ▸ Theme) (R5-5).
use crate::{commands::Cmd, editor::Editor};
use eframe::egui::*;
use serde::{Deserialize, Serialize};

/// Interface size: Large draws menus, toolbars, palettes and the canvas
/// at 125 %.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq, Serialize, Deserialize)]
pub enum Theme {
    #[default]
    Normal,
    Large,
}
impl Theme {
    pub const ALL: [Self; 2] = [Self::Normal, Self::Large];
    pub fn name(self) -> &'static str {
        match self {
            Self::Normal => "Normal",
            Self::Large => "Large (125 %)",
        }
    }
    pub fn scale(self) -> f32 {
        match self {
            Self::Normal => 1.,
            Self::Large => 1.25,
        }
    }
}
/// Applies the theme's interface scale when the preference changes (the
/// user's own Ctrl+Plus/Minus zoom is left alone otherwise).
pub fn apply_theme(ctx: &Context) {
    let want = crate::prefs::lookup(|p| p.theme).scale();
    let id = Id::new("bondpaper theme scale");
    let last: Option<f32> = ctx.data(|m| m.get_temp(id));
    if last != Some(want) {
        ctx.set_zoom_factor(want);
        ctx.data_mut(|m| m.insert_temp(id, want))
    }
}
/// The Theme row of Preferences ▸ General (inside its grid).
pub fn theme_row(ui: &mut Ui, theme: &mut Theme) {
    ui.label("Theme");
    ComboBox::from_id_salt("ui_theme")
        .selected_text(theme.name())
        .show_ui(ui, |ui| {
            for t in Theme::ALL {
                ui.selectable_value(theme, t, t.name());
            }
        });
    ui.end_row();
}

/// The "## Getting started" section of the user guide.
pub fn getting_started_md() -> String {
    let guide = include_str!("../docs/guide.md");
    let mut out = String::new();
    let mut inside = false;
    for line in guide.lines() {
        if line.starts_with("## ") {
            if inside {
                break;
            }
            inside = line.trim() == "## Getting started";
        }
        if inside {
            out += line;
            out.push('\n')
        }
    }
    out
}

/// What the welcome panel offers.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum WelcomeAct {
    GettingStarted,
    Shortcuts,
    ImportStyle,
    ImportTemplates,
    Templates,
    Close,
}

impl Editor {
    /// Help ▸ Getting Started: the short first-steps page in the browser.
    pub fn getting_started(&mut self, ctx: &Context) {
        let html = crate::shell::render_html("Bondpaper: Getting Started", &getting_started_md());
        let p = std::env::temp_dir().join("Bondpaper Getting Started.html");
        match std::fs::write(&p, html) {
            Ok(()) => {
                ctx.open_url(OpenUrl::new_tab(crate::shell::file_url(&p)));
                self.status = "Opened Getting Started in the browser".into()
            }
            Err(e) => self.error = Some(e.to_string()),
        }
    }
    pub fn welcome_act(&mut self, a: WelcomeAct, ctx: &Context) {
        match a {
            WelcomeAct::GettingStarted => self.getting_started(ctx),
            WelcomeAct::Shortcuts => self.help = true,
            WelcomeAct::ImportStyle => self.import_style_sheet_dialog(),
            WelcomeAct::ImportTemplates => self.import_templates_dialog(),
            WelcomeAct::Templates => {
                // Load the user's catalog, as the other ways of opening the
                // library do (R5 review).
                self.library.open = true;
                self.library.reload()
            }
            WelcomeAct::Close => {}
        }
        self.r55.welcome = false
    }
    /// The welcome panel (first launch and Help ▸ Welcome).
    pub fn welcome_ui(&mut self, ctx: &Context) {
        if !self.r55.welcome {
            return;
        }
        let mut open = true;
        let mut act = None;
        // R9-4: centred on the canvas (between the palette, the header and
        // the status bar), scrolling when the canvas is short (1366 × 768
        // at 150 %).
        let canvas = ctx.available_rect();
        let offset = canvas.center() - ctx.screen_rect().center();
        let room = (canvas.height() - 56.).max(120.);
        Window::new("Welcome to Bondpaper")
            .open(&mut open)
            .collapsible(false)
            .resizable(false)
            .anchor(Align2::CENTER_CENTER, offset)
            .default_width(430.)
            .show(ctx, |ui| {
                ScrollArea::vertical().max_height(room).show(ui, |ui| {
                ui.label("A few things to try in your first minutes:");
                ui.add_space(4.);
                Grid::new("welcome_steps").num_columns(2).spacing([14., 5.]).show(ui, |ui| {
                    for (what, how) in [
                        ("Draw", "Click or drag on the canvas for a bond; click an atom to grow a chain."),
                        ("Label", "Point at an atom and type: O, N, Cl, or m for a methyl."),
                        ("Rings", "Pick a ring on the left and click; click a bond to fuse a ring."),
                        ("Reactions", "Draw an arrow, or select a structure and press Ctrl+Right."),
                        ("Save", "Ctrl+S. CDXML and CDX files open in other chemistry programs."),
                    ] {
                        ui.strong(what);
                        ui.label(how);
                        ui.end_row();
                    }
                });
                ui.add_space(6.);
                ui.horizontal_wrapped(|ui| {
                    if ui.button("Getting Started page").clicked() {
                        act = Some(WelcomeAct::GettingStarted)
                    }
                    if ui.button("Keyboard shortcuts").clicked() {
                        act = Some(WelcomeAct::Shortcuts)
                    }
                    if ui.button("Templates").clicked() {
                        act = Some(WelcomeAct::Templates)
                    }
                });
                ui.add_space(4.);
                ui.label("Coming from ChemDraw? Bring your settings along:");
                ui.horizontal_wrapped(|ui| {
                    if ui.button("Import style sheet (.cds)…").clicked() {
                        act = Some(WelcomeAct::ImportStyle)
                    }
                    if ui.button("Import templates (.ctp)…").clicked() {
                        act = Some(WelcomeAct::ImportTemplates)
                    }
                });
                ui.separator();
                ui.horizontal(|ui| {
                    let mut always = crate::prefs::lookup(|p| p.welcome_at_startup);
                    if ui.checkbox(&mut always, "Show at startup").changed() {
                        crate::prefs::set(|p| p.welcome_at_startup = always)
                    }
                    ui.with_layout(Layout::right_to_left(Align::Center), |ui| {
                        if ui.button("Start drawing").clicked() {
                            act = Some(WelcomeAct::Close)
                        }
                    });
                });
                ui.small(format!(
                    "Reopen this panel from Help ▸ {}.",
                    crate::commands::label(Cmd::Welcome)
                ));
                });
            });
        if let Some(a) = act {
            self.welcome_act(a, ctx)
        } else if !open {
            self.r55.welcome = false
        }
    }
}
/// Shown on the first launch and, when chosen, at every startup.
pub fn show_at_startup() -> bool {
    crate::prefs::initialized() && {
        let p = crate::prefs::get();
        !p.welcome_seen || p.welcome_at_startup
    }
}
