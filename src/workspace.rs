use crate::{editor::Editor, model::Doc};
use eframe::egui::*;
use std::path::PathBuf;
pub struct Workspace {
    pub(crate) tabs: Vec<Editor>,
    pub(crate) current: usize,
    clip: Doc,
    /// Drag and drop of selections between tabs and programs (R15-4).
    pub(crate) dnd: crate::dragdrop::WsDrag,
}
impl Workspace {
    pub fn new() -> Self {
        Self {
            tabs: vec![Editor::default()],
            current: 0,
            clip: Doc::default(),
            dnd: Default::default(),
        }
    }
    pub(crate) fn blank(&self) -> bool {
        let e = &self.tabs[self.current];
        e.source.is_none()
            && e.path.is_none()
            && e.doc
                == Doc {
                    style: e.doc.style,
                    doc_settings: e.doc.doc_settings.clone(),
                    ..Doc::default()
                }
            && e.undo.is_empty()
            && e.redo.is_empty()
            && e.error.is_none()
    }
    pub(crate) fn activate(&mut self, id: usize) {
        self.tabs[self.current].start = None;
        self.tabs[self.current].hotspot = None;
        self.current = id;
        if self.tabs[id].library.open {
            self.tabs[id].library.reload();
        }
    }
    pub(crate) fn insert(&mut self, doc: Editor) {
        self.tabs.push(doc);
        self.activate(self.tabs.len() - 1)
    }
    pub fn open(&mut self, p: PathBuf) {
        if let Some(i) = self
            .tabs
            .iter()
            .position(|t| t.path.as_ref() == Some(&p) || t.source.as_ref() == Some(&p))
        {
            self.activate(i);
            return;
        }
        let mut e = Editor::default();
        match e.load(p.clone()) {
            Ok(()) => {
                crate::shell::remember_recent(&p);
                if self.blank() {
                    self.tabs[self.current] = e
                } else {
                    self.insert(e)
                }
            }
            Err(error) => {
                if !p.exists() {
                    crate::prefs::set(|prefs| crate::shell::forget_recent(&mut prefs.recent, &p))
                }
                self.tabs[self.current].error = Some(error)
            }
        }
    }
    /// Shows the welcome panel on the first launch (and at every startup
    /// when chosen); the panel links the keyboard cheat sheet (R5-5).
    pub fn first_launch(&mut self) {
        if crate::welcome::show_at_startup() {
            self.tabs[self.current].r55.welcome = true;
            crate::prefs::set(|p| {
                p.welcome_seen = true;
                p.cheat_sheet_seen = true
            })
        }
    }
    /// Reopens drawings autosaved by a session that ended without saving.
    pub fn recover(&mut self) {
        for e in crate::prefs::recover() {
            if self.blank() {
                self.tabs[self.current] = e
            } else {
                self.insert(e)
            }
        }
    }
    pub(crate) fn close_tab(&mut self) {
        // R7-5: closing an embedded drawing returns it to its container.
        self.ole_tab_closing();
        crate::prefs::forget(&mut self.tabs[self.current]);
        self.tabs.remove(self.current);
        if self.tabs.is_empty() {
            self.tabs.push(Editor::default())
        }
        self.current = self.current.min(self.tabs.len() - 1)
    }
    fn next_dirty(&mut self, from: usize) -> bool {
        if let Some(i) = (from..self.tabs.len()).find(|&i| self.tabs[i].doc != self.tabs[i].saved) {
            self.activate(i);
            self.tabs[i].pending = Some("Exit");
            true
        } else {
            false
        }
    }
    fn handle(&mut self, cmd: &str, ctx: &Context) {
        match cmd {
            "New" => self.insert(Editor::default()),
            "Open" => {
                // Open/Save ▸ "Open dialog shows" picks the first filter (R4-3).
                let mut dialog = crate::docstyle::dialog();
                for (name, exts) in crate::prefs::open_filters() {
                    dialog = dialog.add_filter(name, &exts)
                }
                if let Some(paths) = dialog.pick_files() {
                    for p in paths {
                        crate::docstyle::remember(&p);
                        self.open(p);
                        if self.tabs[self.current].error.is_some() {
                            break;
                        }
                    }
                }
            }
            "Close" => self.close_tab(),
            "Exit" => {
                if !self.next_dirty(self.current + 1) {
                    for t in &mut self.tabs {
                        t.saved = t.doc.clone()
                    }
                    ctx.send_viewport_cmd(ViewportCommand::Close)
                }
            }
            _ => {}
        }
        ctx.request_repaint()
    }
}
impl Editor {
    pub fn filename(&self) -> String {
        self.path
            .as_ref()
            .or(self.source.as_ref())
            .and_then(|p| p.file_name())
            .map(|s| s.to_string_lossy().into_owned())
            .unwrap_or_else(|| "Untitled".into())
    }
}
impl eframe::App for Workspace {
    fn update(&mut self, ctx: &Context, frame: &mut eframe::Frame) {
        let library = crate::monomers::global();
        self.frame(ctx);
        self.drag_frame(ctx, Some(frame));
        self.keep_monomers(library);
        crate::paste_key::install(frame);
    }
    fn raw_input_hook(&mut self, _: &Context, raw: &mut RawInput) {
        // Ctrl+V with no text on the clipboard (crate::paste_key).
        crate::paste_key::amend(raw, crate::paste_key::take());
    }
    fn on_exit(&mut self, _: Option<&eframe::glow::Context>) {
        self.exit()
    }
}
impl Workspace {
    /// After the editor's library changed from `before` (Preferences ▸
    /// Monomer Libraries, the Monomer Manager): every open drawing, its undo
    /// history and its last saved state keep the user monomers they use
    /// (review 14; `crate::monomer_libs::keep_lost`).
    pub(crate) fn keep_monomers(&self, before: &'static crate::monomers::Library) {
        if std::ptr::eq(before, crate::monomers::global()) {
            return;
        }
        let docs: Vec<&crate::model::Doc> = self
            .tabs
            .iter()
            .flat_map(|t| std::iter::once(&t.doc).chain(t.undo.iter()).chain(t.redo.iter()).chain(std::iter::once(&t.saved)))
            .collect();
        crate::monomer_libs::keep_lost(&docs, before);
    }
    fn frame(&mut self, ctx: &Context) {
        crate::first_window::fit_to_monitor(ctx);
        self.ole_frame(ctx);
        if ctx.input(|i| i.viewport().close_requested())
            && (self.tabs[self.current].caption.is_some() || self.next_dirty(0))
        {
            ctx.send_viewport_cmd(ViewportCommand::CancelClose)
        }
        let e = &self.tabs[self.current];
        let blocked = e.pending.is_some()
            || e.error.is_some()
            || e.smiles_input.is_some()
            || e.caption.is_some()
            || e.periodic.open;
        if !blocked {
            for path in ctx.input(|i| {
                i.raw
                    .dropped_files
                    .iter()
                    .filter_map(|f| f.path.clone())
                    .collect::<Vec<_>>()
            }) {
                self.open(path)
            }
            // R15-4: structures and files dropped from other programs.
            self.take_system_drops();
            if ctx.input(|i| i.modifiers.command && i.key_pressed(Key::Tab)) {
                self.activate((self.current + 1) % self.tabs.len())
            }
        }
        let mut switch = None;
        let mut close = false;
        self.dnd.tab_rects.clear();
        if self.tabs.len() > 1 {
            TopBottomPanel::top("tabs").show(ctx, |ui| {
                ui.add_enabled_ui(!blocked, |ui| {
                    ScrollArea::horizontal().show(ui, |ui| {
                        ui.horizontal(|ui| {
                            for (i, t) in self.tabs.iter().enumerate() {
                                let name = format!(
                                    "{}  {}{}",
                                    i + 1,
                                    t.filename(),
                                    if t.doc != t.saved { " *" } else { "" }
                                );
                                let tab = ui.selectable_label(i == self.current, name);
                                self.dnd.tab_rects.push(tab.rect);
                                if tab.clicked() {
                                    switch = Some(i)
                                }
                                if i == self.current
                                    && ui
                                        .small_button("×")
                                        .on_hover_text("Close drawing (Ctrl+W)")
                                        .clicked()
                                {
                                    close = true
                                }
                                ui.separator();
                            }
                        });
                    });
                });
            });
        }
        if let Some(i) = switch {
            self.activate(i)
        }
        for t in &mut self.tabs {
            crate::prefs::autosave(t, ctx)
        }
        let names: Vec<String> = self
            .tabs
            .iter()
            .map(|t| format!("{}{}", t.filename(), if t.doc != t.saved { " *" } else { "" }))
            .collect();
        let editor = &mut self.tabs[self.current];
        editor.cmds.tabs = names;
        editor.cmds.current_tab = self.current;
        editor.clip = std::mem::take(&mut self.clip);
        if close {
            editor.request("Close", ctx)
        }
        editor.draw_ui(ctx);
        crate::ole_ui::title(editor, ctx);
        self.clip = std::mem::take(&mut editor.clip);
        // Expand Generic Structure opens its result in a new document (R4-5).
        let spawn = editor.query_search.expand_spawn.take();
        let switch = editor.cmds.switch_tab.take();
        let open = editor.cmds.open_path.take();
        if let Some(cmd) = editor.command.take() {
            self.handle(cmd, ctx)
        }
        if let Some(d) = spawn {
            self.insert(Editor { doc: d, ..Default::default() });
            ctx.request_repaint()
        }
        if let Some(p) = open {
            self.open(p);
            ctx.request_repaint()
        }
        if let Some(i) = switch.filter(|&i| i < self.tabs.len()) {
            self.activate(i)
        }
    }
    fn exit(&mut self) {
        self.ole_exit();
        // A normal exit leaves no recovery files behind.
        for t in &mut self.tabs {
            crate::prefs::forget(t)
        }
    }
}
#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn unsaved_tabs() {
        let mut w = Workspace::new();
        w.tabs[0].doc.add(Vec2::ZERO, "C");
        w.insert(Editor::default());
        w.insert(Editor::default());
        w.tabs[2].doc.add(Vec2::ZERO, "O");
        assert!(w.next_dirty(0));
        assert_eq!(w.current, 0);
        assert!(w.next_dirty(1));
        assert_eq!(w.current, 2);
        assert!(!w.next_dirty(3));
        w.close_tab();
        w.close_tab();
        assert_eq!(w.tabs[0].doc.atoms[0].e, "C");
        w.close_tab();
        assert!(w.blank())
    }
}
