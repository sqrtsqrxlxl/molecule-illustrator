//! The window side of Office embedding (R7-5): the embedded drawing's tab,
//! File ▸ Update / Close and Return, the window title, and the
//! Preferences ▸ Open/Save registration buttons.
use crate::{
    commands::Menu,
    editor::Editor,
    menus::{Act, Item},
    model::Doc,
    ole::{self, ToUi},
    workspace::Workspace,
};
use eframe::egui::*;
use std::time::Duration;

/// A tab that edits a drawing embedded in another program.
#[derive(Clone, Debug, Default)]
pub struct Embed {
    /// The container application ("Microsoft Word").
    pub app: String,
    /// The container document's name for the object.
    pub object: String,
    /// The drawing last handed to the server.
    pub sent: Option<Doc>,
}

/// File menu actions of an embedded drawing.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum OAct {
    /// Write the drawing back into the container now.
    Update,
    /// Update, then close the drawing.
    CloseReturn,
}

/// "Microsoft Word" → "Word" for menu text.
pub fn short_app(app: &str) -> String {
    let a = app.trim();
    let a = a.strip_prefix("Microsoft ").unwrap_or(a);
    if a.is_empty() {
        "the container".into()
    } else {
        a.to_string()
    }
}

/// File ▸ Update <app> and Close and Return to <app>, for an embedded
/// drawing only.
pub fn menu_extras(e: &Editor, menu: Menu, v: &mut Vec<Item>) {
    let Some(embed) = &e.embed else { return };
    if menu != Menu::File {
        return;
    }
    let app = short_app(&embed.app);
    let at = v
        .iter()
        .position(|it| matches!(it, Item::Cmd(crate::commands::Cmd::Close)))
        .map_or(0, |i| i + 1);
    v.insert(
        at,
        Item::Act {
            text: format!("Update {app}"),
            act: Act::Ole(OAct::Update),
            on: None,
            enabled: true,
        },
    );
    v.insert(
        at + 1,
        Item::Act {
            text: format!("Close and Return to {app}"),
            act: Act::Ole(OAct::CloseReturn),
            on: None,
            enabled: true,
        },
    );
}

impl Editor {
    pub fn ole_act(&mut self, a: OAct) {
        match a {
            OAct::Update => self.ole_update(),
            OAct::CloseReturn => {
                self.ole_update();
                self.command = Some("Close")
            }
        }
    }
    /// Sends the drawing to the container; the tab is then up to date.
    pub fn ole_update(&mut self) {
        let Some(embed) = &mut self.embed else { return };
        embed.sent = Some(self.doc.clone());
        ole::update(self.doc.clone());
        self.saved = self.doc.clone();
        self.status = format!("Updated the drawing in {}", short_app(&embed.app));
    }
}

/// "Drawing in Report.docx (Word)": an embedded drawing's name, for the
/// window title and its tab.
pub fn object_name(embed: &Embed) -> String {
    let what = if embed.object.trim().is_empty() {
        "Drawing".to_string()
    } else {
        format!("Drawing in {}", embed.object.trim())
    };
    format!("{what} ({})", short_app(&embed.app))
}

/// The window title for the current tab. An embedded drawing is named after
/// its container document on every open (R16-2, E5); the title is built in
/// this one place, so no other title can replace it in the same frame.
pub fn window_title(e: &Editor) -> String {
    let name = match &e.embed {
        Some(embed) => object_name(embed),
        None => e.filename(),
    };
    format!("{name}{}   —   Bondpaper", if e.doc != e.saved { " *" } else { "" })
}

/// The tab strip's name for a tab.
pub fn tab_name(e: &Editor) -> String {
    match &e.embed {
        Some(embed) => object_name(embed),
        None => e.filename(),
    }
}

impl Workspace {
    fn embedded(&self) -> Option<usize> {
        self.tabs.iter().position(|t| t.embed.is_some())
    }
    /// True when no tab holds anything worth keeping the window open for.
    fn only_blank(&self) -> bool {
        self.tabs.iter().all(|t| t.embed.is_none() && t.doc == t.saved && t.path.is_none() && t.source.is_none())
    }
    /// Runs once per frame before anything else: server messages, the
    /// newest drawing for the server, and closing without a save prompt.
    pub fn ole_frame(&mut self, ctx: &Context) {
        if !ole::serving() {
            return;
        }
        for m in ole::poll() {
            self.ole_message(m, ctx)
        }
        for t in &mut self.tabs {
            if let Some(embed) = &mut t.embed {
                if embed.sent.as_ref() != Some(&t.doc) {
                    embed.sent = Some(t.doc.clone());
                    ole::send_edits(t.doc.clone())
                }
            }
        }
        if ctx.input(|i| i.viewport().close_requested()) {
            // The container gets the drawing; there is no file to save.
            for t in &mut self.tabs {
                if t.embed.is_some() && t.doc != t.saved {
                    t.ole_update()
                }
            }
        }
    }
    pub fn ole_message(&mut self, m: ToUi, ctx: &Context) {
        match m {
            ToUi::Open { doc, app, object } => {
                let status = format!(
                    "Editing a drawing from {0} • File ▸ Update {0} sends it back",
                    short_app(&app)
                );
                let e = Editor {
                    saved: (*doc).clone(),
                    doc: *doc,
                    fit: true,
                    embed: Some(Embed {
                        app,
                        object,
                        sent: None,
                    }),
                    status,
                    ..Default::default()
                };
                if let Some(i) = self.embedded() {
                    self.tabs[i] = e;
                    self.activate(i)
                } else if self.blank() {
                    self.tabs[self.current] = e
                } else {
                    self.insert(e)
                }
            }
            ToUi::Show => {
                if let Some(i) = self.embedded() {
                    self.activate(i)
                }
                ctx.send_viewport_cmd(ViewportCommand::Visible(true));
                ctx.send_viewport_cmd(ViewportCommand::Minimized(false));
                ctx.send_viewport_cmd(ViewportCommand::Focus);
            }
            ToUi::Hide => {
                if self.tabs.iter().all(|t| t.embed.is_some() || (t.doc == t.saved && t.path.is_none())) {
                    ctx.send_viewport_cmd(ViewportCommand::Visible(false))
                }
            }
            ToUi::Closed => {
                // The container closed the object and kept its last edits.
                if let Some(i) = self.embedded() {
                    let t = &mut self.tabs[i];
                    t.saved = t.doc.clone();
                    t.embed = None;
                    self.current = i;
                    self.close_tab()
                }
                if self.only_blank() {
                    ctx.send_viewport_cmd(ViewportCommand::Close)
                }
            }
            ToUi::Names { app, object } => {
                if let Some(i) = self.embedded() {
                    if let Some(embed) = &mut self.tabs[i].embed {
                        embed.app = app;
                        embed.object = object;
                    }
                }
            }
            ToUi::Released => {
                if let Some(i) = self.embedded() {
                    // Nothing receives this drawing any more: it becomes an
                    // ordinary unsaved document.
                    let t = &mut self.tabs[i];
                    t.embed = None;
                    t.saved = Doc::default();
                    t.status = "The other program let go of this drawing; save it to keep it".into();
                } else if self.only_blank() {
                    ctx.send_viewport_cmd(ViewportCommand::Close)
                }
            }
        }
        ctx.request_repaint()
    }
    /// The embedded tab is being closed: send it back and end the object.
    pub fn ole_tab_closing(&mut self) {
        let t = &mut self.tabs[self.current];
        if t.embed.take().is_some() {
            let doc = (t.doc != t.saved).then(|| t.doc.clone());
            ole::close(doc, None);
        }
    }
    /// The window closes: finish the container's save before the process
    /// ends (at most ten seconds).
    pub fn ole_exit(&mut self) {
        if !ole::serving() {
            return;
        }
        let doc = self
            .embedded()
            .map(|i| &self.tabs[i])
            .filter(|t| t.embed.as_ref().and_then(|e| e.sent.as_ref()) != Some(&t.doc))
            .map(|t| t.doc.clone());
        ole::close(doc, Some(Duration::from_secs(10)));
    }
}

/// Last registration result shown in Preferences.
static MESSAGE: std::sync::Mutex<Option<(String, crate::ole_reg::Status)>> = std::sync::Mutex::new(None);

/// Preferences ▸ Open/Save ▸ Office embedding.
pub fn prefs_section(ui: &mut Ui) {
    use crate::ole_reg as reg;
    ui.separator();
    ui.strong("Office embedding");
    let mut m = MESSAGE.lock().unwrap_or_else(|e| e.into_inner());
    let status = match &*m {
        Some((_, s)) => s.clone(),
        None => {
            let s = reg::current_status();
            *m = Some((String::new(), s.clone()));
            s
        }
    };
    ui.label(reg::describe(&status));
    ui.horizontal(|ui| {
        let again = matches!(status, reg::Status::Registered { current: true, .. });
        if ui
            .button(if again { "Register again" } else { "Register for Office" })
            .on_hover_text(
                "Adds Bondpaper Drawing to Insert ▸ Object for this Windows user \
                 (HKEY_CURRENT_USER, no administrator rights)",
            )
            .clicked()
        {
            let text = reg::register_current_user().unwrap_or_else(|e| format!("Registration failed: {e}"));
            // R16-4 (P3): warn when Office will not see this registration.
            let text = crate::reg_visibility::after_register(text, &crate::reg_visibility::check());
            *m = Some((text, reg::current_status()));
        }
        if ui
            .add_enabled(status != reg::Status::NotRegistered, Button::new("Unregister"))
            .on_hover_text("Removes Bondpaper Drawing from this user's registry")
            .clicked()
        {
            let text = reg::unregister_current_user().unwrap_or_else(|e| format!("Unregistering failed: {e}"));
            *m = Some((text, reg::current_status()));
        }
    });
    if let Some((text, _)) = &*m {
        if !text.is_empty() {
            ui.small(text.as_str());
        }
    }
    ui.small("Also from a command prompt: bondpaper --register or --unregister.");
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::ole::{poll, take_edits, take_requests, with, ToCom};

    fn serving_workspace() -> Workspace {
        with(|s| s.running = true);
        Workspace::new()
    }
    fn open(w: &mut Workspace, smiles: &str, ctx: &Context) {
        w.ole_message(
            ToUi::Open {
                doc: Box::new(Doc::from_smiles(smiles).unwrap()),
                app: "Microsoft Word".into(),
                object: "Report.docx".into(),
            },
            ctx,
        );
    }

    #[test]
    fn open_edit_update_and_close() {
        let ctx = Context::default();
        let mut w = serving_workspace();
        open(&mut w, "c1ccccc1", &ctx);
        assert_eq!(w.tabs.len(), 1, "the blank start-up tab is reused");
        let t = &w.tabs[w.current];
        assert_eq!(t.doc.atoms.len(), 6);
        assert_eq!(t.doc, t.saved);
        assert_eq!(t.embed.as_ref().unwrap().app, "Microsoft Word");
        // File menu offers Update Word and Close and Return to Word.
        let items = crate::menus::menu_layout(t, Menu::File);
        let texts: Vec<String> = items
            .iter()
            .filter_map(|i| match i {
                Item::Act { text, .. } => Some(text.clone()),
                _ => None,
            })
            .collect();
        assert!(texts.contains(&"Update Word".to_string()), "{texts:?}");
        assert!(texts.contains(&"Close and Return to Word".to_string()));
        // An ordinary tab has neither.
        let plain = crate::menus::menu_layout(&Editor::default(), Menu::File);
        assert!(!plain.iter().any(|i| matches!(i, Item::Act { act: Act::Ole(_), .. })));

        // An edit reaches the server as the newest drawing on the next frame.
        let i = w.current;
        let mut d = w.tabs[i].doc.clone();
        d.add(vec2(100., 100.), "Cl");
        w.tabs[i].doc = d.clone();
        w.ole_frame(&ctx);
        assert_eq!(take_edits().unwrap(), d);
        // Update sends it and marks the tab up to date.
        w.tabs[i].act(Act::Ole(OAct::Update), &ctx);
        assert_eq!(take_requests(), vec![ToCom::Update]);
        assert_eq!(take_edits().unwrap(), d);
        assert_eq!(w.tabs[i].saved, d);
        // Close and Return updates and closes the tab, which closes the object.
        w.tabs[i].act(Act::Ole(OAct::CloseReturn), &ctx);
        assert_eq!(w.tabs[i].command, Some("Close"));
        w.tabs[i].command = None;
        w.ole_tab_closing();
        assert_eq!(take_requests(), vec![ToCom::Update, ToCom::UserClosed]);
        assert!(w.tabs[i].embed.is_none());
    }

    #[test]
    fn container_close_and_release() {
        let ctx = Context::default();
        let mut w = serving_workspace();
        open(&mut w, "CCO", &ctx);
        // A second document opened by the user stays open.
        w.insert(Editor {
            doc: Doc::from_smiles("N").unwrap(),
            ..Default::default()
        });
        w.ole_message(ToUi::Closed, &ctx);
        assert_eq!(w.tabs.len(), 1);
        assert!(w.tabs.iter().all(|t| t.embed.is_none()));
        assert_eq!(w.tabs[0].doc.atoms[0].e, "N");

        // Released while still editing: the tab becomes an unsaved document.
        let mut w = serving_workspace();
        open(&mut w, "CCO", &ctx);
        w.ole_message(ToUi::Released, &ctx);
        let t = &w.tabs[0];
        assert!(t.embed.is_none());
        assert_ne!(t.doc, t.saved, "closing now asks to save");
        assert!(poll().is_empty());
    }

    #[test]
    fn short_names() {
        assert_eq!(short_app("Microsoft Word"), "Word");
        assert_eq!(short_app("Microsoft PowerPoint"), "PowerPoint");
        assert_eq!(short_app("LibreOffice"), "LibreOffice");
        assert_eq!(short_app(""), "the container");
    }
}
