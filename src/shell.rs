//! Application shell file commands (WP-D): Recent Files, Open Samples,
//! Revert, Insert File and Help ▸ Contents.
use crate::{editor::Editor, files::Result, model::Doc};
use eframe::egui::*;
use std::path::{Path, PathBuf};

/// Length of File ▸ Recent Files.
pub const RECENT_MAX: usize = 10;
/// Extensions Bondpaper opens.
/// RDfile, RGfile and metafile pictures with an embedded structure (R4-8).
pub const OPENABLE: [&str; 17] = [
    "bond", "cdx", "cdxml", "cml", "mol", "rxn", "sdf", "smi", "rdf", "rgf", "emf", "wmf",
    // R6-6: JCAMP-DX spectra and CIF crystal structures.
    "jdx", "dx", "jcamp", "cif",
    // R7-6: Galactic SPC spectra.
    "spc",
];

fn same_file(a: &Path, b: &Path) -> bool {
    if cfg!(windows) {
        a.to_string_lossy().eq_ignore_ascii_case(&b.to_string_lossy())
    } else {
        a == b
    }
}
/// Puts `p` first in the most-recently-used list, without duplicates.
pub fn push_recent(list: &mut Vec<PathBuf>, p: &Path) {
    list.retain(|q| !same_file(q, p));
    list.insert(0, p.to_path_buf());
    list.truncate(RECENT_MAX);
}
pub fn forget_recent(list: &mut Vec<PathBuf>, p: &Path) {
    list.retain(|q| !same_file(q, p));
}
/// Records an opened or saved file in the persisted Recent Files list.
pub fn remember_recent(p: &Path) {
    let p = std::fs::canonicalize(p).map_or_else(|_| p.to_path_buf(), strip_unc);
    crate::prefs::set(|prefs| push_recent(&mut prefs.recent, &p))
}
fn strip_unc(p: PathBuf) -> PathBuf {
    let s = p.to_string_lossy();
    match s.strip_prefix(r"\\?\") {
        Some(rest) if !rest.starts_with("UNC") => PathBuf::from(rest),
        _ => p,
    }
}

/// The `examples` folder: next to the executable, in one of its parents
/// (a build tree), or in the source tree this binary was built from.
pub fn samples_dir() -> Option<PathBuf> {
    let mut candidates = vec![];
    if let Ok(exe) = std::env::current_exe() {
        candidates.extend(exe.ancestors().skip(1).take(4).map(|d| d.join("examples")));
    }
    candidates.push(Path::new(env!("CARGO_MANIFEST_DIR")).join("examples"));
    // Cargo's build tree has its own (empty) `examples` folder: skip folders
    // without drawings.
    candidates.into_iter().find(|d| !samples_in(d).is_empty())
}
/// Openable drawings in `dir`, sorted by name.
pub fn samples_in(dir: &Path) -> Vec<PathBuf> {
    let Ok(entries) = std::fs::read_dir(dir) else {
        return vec![];
    };
    let mut out: Vec<PathBuf> = entries
        .filter_map(|e| e.ok().map(|e| e.path()))
        .filter(|p| p.is_file())
        .filter(|p| {
            p.extension()
                .is_some_and(|x| OPENABLE.iter().any(|o| x.eq_ignore_ascii_case(o)))
        })
        .collect();
    out.sort_by_key(|p| p.file_name().map(|n| n.to_string_lossy().to_lowercase()));
    out
}

/// Reads a drawing in any format Bondpaper opens.
pub fn read_doc(path: &Path) -> Result<Doc> {
    let ext = path
        .extension()
        .unwrap_or_default()
        .to_string_lossy()
        .to_lowercase();
    if ext == "cdx" {
        Doc::from_cdx(&std::fs::read(path).map_err(|e| e.to_string())?)
    } else if ext == "spc" {
        crate::spc::doc_from_spc(&std::fs::read(path).map_err(|e| e.to_string())?)
    } else if matches!(ext.as_str(), "jdx" | "dx" | "jcamp" | "cif") {
        // Spectra and CIF files are often Latin-1 (R6-6).
        let bytes = std::fs::read(path).map_err(|e| e.to_string())?;
        Doc::parse(&String::from_utf8_lossy(&bytes), &ext)
    } else if ext == "emf" || ext == "wmf" {
        crate::emf::embed::read_metafile(&std::fs::read(path).map_err(|e| e.to_string())?)
    } else {
        Doc::parse(&std::fs::read_to_string(path).map_err(|e| e.to_string())?, &ext)
    }
}

/// Help ▸ Contents: docs/guide.md as a standalone HTML page.
pub fn help_html() -> String {
    render_html("Bondpaper Help", include_str!("../docs/guide.md"))
}
/// The guide's Markdown subset (headings, paragraphs, `- ` lists, fenced
/// code) as a standalone HTML page called `title`.
pub fn render_html(title: &str, md: &str) -> String {
    fn esc(s: &str) -> String {
        s.replace('&', "&amp;").replace('<', "&lt;").replace('>', "&gt;")
    }
    let mut out = format!(
        "<!DOCTYPE html><html><head><meta charset=\"utf-8\"><title>{}</title>\
         <style>body{{font-family:Segoe UI,sans-serif;max-width:52em;margin:2em auto;line-height:1.5;color:#18243a}}\
         code,pre{{background:#eef2f7;border-radius:3px}}pre{{padding:.6em}}h2,h3{{color:#1a5fcd}}</style></head><body>\n",
        esc(title)
    );
    let mut in_list = false;
    let mut in_code = false;
    for line in md.lines() {
        if line.starts_with("```") {
            if in_list {
                out += "</ul>\n";
                in_list = false
            }
            out += if in_code { "</pre>\n" } else { "<pre>" };
            in_code = !in_code;
            continue;
        }
        if in_code {
            out += &esc(line);
            out.push('\n');
            continue;
        }
        let t = line.trim_start();
        let item = t.strip_prefix("- ");
        if in_list && item.is_none() {
            out += "</ul>\n";
            in_list = false
        }
        if let Some(rest) = item {
            if !in_list {
                out += "<ul>\n";
                in_list = true
            }
            out += &format!("<li>{}</li>\n", esc(rest));
        } else if let Some(h) = t.strip_prefix('#') {
            let level = 1 + h.chars().take_while(|&c| c == '#').count();
            let text = h.trim_start_matches('#').trim();
            out += &format!("<h{level}>{}</h{level}>\n", esc(text));
        } else if !t.is_empty() {
            out += &format!("<p>{}</p>\n", esc(t));
        }
    }
    if in_list {
        out += "</ul>\n";
    }
    out + "</body></html>\n"
}
/// Writes the help page to the temp folder and returns its path.
pub fn write_help() -> Result<PathBuf> {
    let p = std::env::temp_dir().join("Bondpaper Help.html");
    std::fs::write(&p, help_html()).map_err(|e| e.to_string())?;
    Ok(p)
}
pub fn file_url(p: &Path) -> String {
    let s = p.to_string_lossy().replace('\\', "/").replace(' ', "%20");
    if s.starts_with('/') {
        format!("file://{s}")
    } else {
        format!("file:///{s}")
    }
}

impl Editor {
    /// File ▸ Revert is available for a changed drawing that came from a file.
    pub fn can_revert(&self) -> bool {
        self.doc != self.saved && self.path.as_ref().or(self.source.as_ref()).is_some()
    }
    /// Reloads the drawing from its file, discarding changes and undo history.
    pub fn revert(&mut self) -> Result<()> {
        let Some(p) = self.path.clone().or_else(|| self.source.clone()) else {
            return Err("This drawing has not been saved".into());
        };
        let d = read_doc(&p)?;
        self.saved = d.clone();
        self.doc = d;
        self.undo.clear();
        self.redo.clear();
        self.cmds.undo_names.clear();
        self.cmds.redo_names.clear();
        self.selection = Default::default();
        self.start = None;
        self.status = format!(
            "Reverted to {}",
            p.file_name().unwrap_or_default().to_string_lossy()
        );
        Ok(())
    }
    /// Edit ▸ Insert File: adds the drawing in `path` beside this one.
    pub fn insert_file(&mut self, path: &Path) -> Result<()> {
        let d = read_doc(path)?.validate()?;
        self.cmds.action = Some("Insert File".into());
        self.insert_doc(d);
        self.status = format!(
            "Inserted {}",
            path.file_name().unwrap_or_default().to_string_lossy()
        );
        Ok(())
    }
    pub fn insert_file_dialog(&mut self) {
        let Some(p) = crate::docstyle::dialog()
            .add_filter("Chemical drawing", &OPENABLE)
            .pick_file()
        else {
            return;
        };
        crate::docstyle::remember(&p);
        if let Err(e) = self.insert_file(&p) {
            self.error = Some(e)
        }
    }
    /// Help ▸ Contents (F1) opens the user guide in the browser.
    pub fn help_contents(&mut self, ctx: &Context) {
        match write_help() {
            Ok(p) => {
                ctx.open_url(OpenUrl::new_tab(file_url(&p)));
                self.status = "Opened the user guide in the browser".into()
            }
            Err(e) => self.error = Some(e),
        }
    }
    /// The atom Atom Properties… opens: the first selected atom, otherwise
    /// the hotspot atom.
    pub fn property_atom(&self) -> Option<usize> {
        self.selection
            .atoms
            .first()
            .copied()
            .filter(|&i| i < self.doc.atoms.len())
            .or(match self.hot() {
                Some(crate::hotkeys::Hot::Atom(i)) => Some(i),
                _ => None,
            })
    }
    /// The bond Bond Properties… opens: a selected bond (both atoms
    /// selected), otherwise the hotspot bond.
    pub fn property_bond(&self) -> Option<usize> {
        let s = &self.selection;
        s.bonds
            .first()
            .copied()
            .filter(|&e| e < self.doc.bonds.len())
            .or_else(|| {
                self.doc
                    .bonds
                    .iter()
                    .position(|b| s.atoms.contains(&b.0) && s.atoms.contains(&b.1))
            })
            .or(match self.hot() {
                Some(crate::hotkeys::Hot::Bond(i)) => Some(i),
                _ => None,
            })
    }
    /// Recent Files submenu.
    pub fn recent_menu(&mut self, ui: &mut Ui) {
        let recent = crate::prefs::get().recent;
        if recent.is_empty() {
            ui.add_enabled(false, Button::new("No recent files"));
            return;
        }
        for (i, p) in recent.iter().enumerate() {
            let name = p.file_name().unwrap_or_default().to_string_lossy();
            if ui
                .button(format!("{}  {name}", (i + 1) % 10))
                .on_hover_text(p.display().to_string())
                .clicked()
            {
                self.cmds.open_path = Some(p.clone());
                ui.close_menu()
            }
        }
        ui.separator();
        if ui.button("Clear Recent Files").clicked() {
            crate::prefs::set(|p| p.recent.clear());
            ui.close_menu()
        }
    }
    /// Open Samples submenu.
    pub fn samples_menu(&mut self, ui: &mut Ui) {
        let files = samples_dir().map(|d| samples_in(&d)).unwrap_or_default();
        if files.is_empty() {
            ui.add_enabled(false, Button::new("No sample folder found"));
        }
        for p in files {
            let name = p.file_name().unwrap_or_default().to_string_lossy().into_owned();
            if ui.button(name).clicked() {
                self.cmds.open_path = Some(p);
                ui.close_menu()
            }
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::commands::Cmd;
    fn scratch(name: &str) -> PathBuf {
        let d = std::env::temp_dir().join(format!(
            "bondpaper-shell-{name}-{}-{}",
            std::process::id(),
            crate::prefs::new_slot()
        ));
        let _ = std::fs::remove_dir_all(&d);
        std::fs::create_dir_all(&d).unwrap();
        d
    }
    #[test]
    fn recent_files_last_opened_first() {
        let mut list = vec![];
        for n in 0..12 {
            push_recent(&mut list, Path::new(&format!("C:/d/{n}.bond")));
        }
        assert_eq!(list.len(), RECENT_MAX);
        assert_eq!(list[0], PathBuf::from("C:/d/11.bond"));
        push_recent(&mut list, Path::new("C:/d/5.bond"));
        assert_eq!(list[0], PathBuf::from("C:/d/5.bond"));
        assert_eq!(list.iter().filter(|p| p.ends_with("5.bond")).count(), 1);
        forget_recent(&mut list, Path::new("C:/d/5.bond"));
        assert_eq!(list[0], PathBuf::from("C:/d/11.bond"));
        // The list persists with the preferences.
        let dir = scratch("mru");
        let prefs = crate::prefs::Prefs {
            recent: list.clone(),
            ..Default::default()
        };
        prefs.save_to(&dir.join("prefs.json")).unwrap();
        assert_eq!(crate::prefs::Prefs::load_from(&dir.join("prefs.json")).recent, list);
        let _ = std::fs::remove_dir_all(&dir);
    }
    #[test]
    fn revert_restores_the_saved_drawing() {
        let ctx = Context::default();
        let dir = scratch("revert");
        let path = dir.join("ketone.bond");
        let mut d = Doc::default();
        d.add(eframe::egui::vec2(0., 0.), "C");
        d.add(eframe::egui::vec2(48., 0.), "O");
        d.link(0, 1, 2);
        std::fs::write(&path, serde_json::to_string(&d).unwrap()).unwrap();
        let mut e = Editor::default();
        e.load(path.clone()).unwrap();
        assert!(!e.enabled(Cmd::Revert), "nothing to revert");
        let saved = e.doc.clone();
        let mut changed = e.doc.clone();
        changed.add(eframe::egui::vec2(100., 0.), "N");
        e.change(changed);
        assert!(e.enabled(Cmd::Revert));
        e.exec(Cmd::Revert, &ctx);
        assert!(matches!(e.cmds.dialog, Some(crate::commands::Dialog::Revert)));
        e.revert().unwrap();
        assert_eq!(e.doc, saved);
        assert_eq!(e.doc, e.saved);
        assert!(e.undo.is_empty());
        // An untitled drawing cannot be reverted.
        let mut u = Editor::default();
        u.doc.add(eframe::egui::vec2(0., 0.), "C");
        assert!(!u.enabled(Cmd::Revert));
        assert!(u.revert().is_err());
        let _ = std::fs::remove_dir_all(&dir);
    }
    #[test]
    fn samples_and_insert_file() {
        let dir = samples_dir().expect("examples folder");
        let files = samples_in(&dir);
        assert!(files.iter().any(|p| p.ends_with("aspirin.smi")), "{files:?}");
        assert!(files.iter().all(|p| p.extension().is_some()));
        for p in &files {
            assert!(read_doc(p).is_ok(), "{p:?} must open");
        }
        let mut e = Editor::default();
        e.doc.add(eframe::egui::vec2(0., 0.), "C");
        e.insert_file(&dir.join("aspirin.smi")).unwrap();
        assert_eq!(e.doc.atoms.len(), 14);
        assert!(e.doc.atoms[1..].iter().all(|a| a.p.x > 0.));
        assert_eq!(e.menu_text(Cmd::Undo), "Undo Insert File");
    }
    #[test]
    fn help_contents_opens_the_guide() {
        let ctx = Context::default();
        let mut e = Editor::default();
        let out = ctx.run(Default::default(), |c| {
            assert!(e.exec(Cmd::HelpContents, c));
        });
        let url = out
            .platform_output
            .commands
            .iter()
            .find_map(|c| match c {
                OutputCommand::OpenUrl(u) => Some(u.url.clone()),
                _ => None,
            })
            .expect("F1 opens a URL");
        assert!(url.starts_with("file:///") || url.starts_with("file://"), "{url}");
        let html = help_html();
        assert!(html.contains("<h2>Using the editor</h2>"));
        assert!(!html.contains("<script"));
        assert!(std::env::temp_dir().join("Bondpaper Help.html").exists());
        assert_eq!(crate::commands::shortcut_text(Cmd::HelpContents).as_deref(), Some("F1"));
        assert_eq!(crate::commands::shortcut_text(Cmd::Shortcuts), None);
    }
}
