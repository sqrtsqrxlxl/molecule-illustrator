//! Application preferences (Preferences dialog) and crash recovery.
//!
//! Preferences live in `%LOCALAPPDATA%\Bondpaper\prefs.json`, next to the
//! document-style `settings.json` written by `docstyle`. Unsaved drawings are
//! autosaved to `%LOCALAPPDATA%\Bondpaper\recovery` and reopened after a crash.
use crate::{editor::Editor, editor::Tool, files::Result, model::Doc};
use eframe::egui::*;
use serde::{Deserialize, Serialize};
use std::{
    collections::BTreeMap,
    fs::File,
    path::{Path, PathBuf},
    sync::{
        atomic::{AtomicU64, Ordering},
        Mutex,
    },
    time::{Duration, Instant},
};

/// Structure-warning categories that can be switched off individually.
/// Unknown keys default to enabled, so new checks can add their own key.
pub const WARNINGS: [(&str, &str); 9] = [
    ("valence", "Unusual valence"),
    ("charge", "Unusual formal charge"),
    ("label", "Unrecognized atom label"),
    ("stereo", "Stereo bond on a non-stereocenter"),
    ("overlap", "Overlapping atoms"),
    ("reaction", "Unbalanced reaction"),
    ("near", "Atom lying on another bond"),
    ("isolated", "Isolated bond"),
    ("unspecified", "Unspecified stereocenter"),
];
/// Categories that start switched off.
const WARNINGS_OFF: [&str; 1] = ["unspecified"];

#[derive(Clone, Copy, Debug, Default, PartialEq, Eq, Serialize, Deserialize)]
pub enum StartTool {
    #[default]
    SolidBond,
    Select,
    Lasso,
    Benzene,
    Text,
}
impl StartTool {
    pub const ALL: [Self; 5] = [
        Self::SolidBond,
        Self::Select,
        Self::Lasso,
        Self::Benzene,
        Self::Text,
    ];
    pub fn name(self) -> &'static str {
        match self {
            Self::SolidBond => "Solid bond",
            Self::Select => "Marquee selection",
            Self::Lasso => "Lasso",
            Self::Benzene => "Benzene ring",
            Self::Text => "Text",
        }
    }
    pub fn tool(self) -> Tool {
        match self {
            Self::SolidBond => Tool::Draw(1),
            Self::Select => Tool::Select,
            Self::Lasso => Tool::Lasso,
            Self::Benzene => Tool::Ring(6, true),
            Self::Text => Tool::Text,
        }
    }
}

#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(default)]
pub struct Prefs {
    /// Hover/hit tolerance in screen pixels (independent of zoom).
    pub hover_px: f32,
    /// Tool selected in a new document.
    pub start_tool: StartTool,
    /// When true, Alt+Enter inserts a line break in labels and Enter finishes.
    pub alt_enter_newline: bool,
    pub auto_label_align: bool,
    pub rectify_h: bool,
    pub sprout_rings: bool,
    pub normalize_aromatic: bool,
    pub warnings: BTreeMap<String, bool>,
    /// Minutes between autosaves of unsaved drawings; 0 turns recovery off.
    pub autosave_minutes: u32,
    pub undo_depth: usize,
    /// Object > Fixed Lengths (Ctrl+L). Fixed Angles is the `snap` setting.
    pub fixed_lengths: bool,
    pub crosshair: bool,
    pub info_window: bool,
    pub show_palette: bool,
    pub show_atom_bar: bool,
    /// View > Show Chemical Warnings (WP7).
    pub show_warnings: bool,
    /// Run Check Structure after Copy (WP7).
    pub check_on_copy: bool,
    /// Last-used variant of each palette flyout group (WP-D, `palette.rs`).
    #[serde(default)]
    pub palette: BTreeMap<String, usize>,
    /// File > Recent Files, most recent first (WP-D, `shell.rs`).
    #[serde(default)]
    pub recent: Vec<PathBuf>,
    /// View > Toolbars (WP-D, `toolbars.rs`).
    #[serde(default)]
    pub toolbar_general: bool,
    #[serde(default)]
    pub toolbar_style: bool,
    #[serde(default)]
    pub toolbar_object: bool,
    #[serde(default)]
    pub toolbar_structure: bool,
    /// The keyboard cheat sheet was shown on first launch.
    #[serde(default)]
    pub cheat_sheet_seen: bool,
    /// Color by Element colours chosen in the periodic table (WP-C).
    pub element_colors: BTreeMap<String, [u8; 3]>,
}
impl Default for Prefs {
    fn default() -> Self {
        Self {
            hover_px: 5.,
            start_tool: StartTool::SolidBond,
            alt_enter_newline: false,
            auto_label_align: true,
            rectify_h: true,
            sprout_rings: false,
            normalize_aromatic: false,
            warnings: BTreeMap::new(),
            autosave_minutes: 5,
            undo_depth: 100,
            fixed_lengths: true,
            crosshair: false,
            info_window: false,
            show_palette: true,
            show_atom_bar: true,
            show_warnings: true,
            check_on_copy: false,
            palette: BTreeMap::new(),
            recent: vec![],
            toolbar_general: false,
            toolbar_style: false,
            toolbar_object: false,
            toolbar_structure: false,
            cheat_sheet_seen: false,
            element_colors: BTreeMap::new(),
        }
    }
}
impl Prefs {
    pub fn warning(&self, key: &str) -> bool {
        self.warnings
            .get(key)
            .copied()
            .unwrap_or(!WARNINGS_OFF.contains(&key))
    }
    pub fn load_from(path: &Path) -> Self {
        std::fs::read_to_string(path)
            .ok()
            .and_then(|s| serde_json::from_str(&s).ok())
            .unwrap_or_default()
    }
    pub fn save_to(&self, path: &Path) -> Result<()> {
        if let Some(dir) = path.parent() {
            std::fs::create_dir_all(dir).map_err(|e| e.to_string())?
        }
        let json = serde_json::to_string_pretty(self).map_err(|e| e.to_string())?;
        crate::atomic_save(path, json.as_bytes())
    }
}

fn folder() -> Result<PathBuf> {
    let p = crate::catalog::location()?;
    Ok(p.parent().map(Path::to_path_buf).unwrap_or(p))
}
pub fn location() -> Result<PathBuf> {
    folder().map(|p| p.join("prefs.json"))
}
pub fn recovery_dir() -> Result<PathBuf> {
    folder().map(|p| p.join("recovery"))
}

// `None` until `init` runs at startup, so tests never touch the user's files.
static PREFS: Mutex<Option<Prefs>> = Mutex::new(None);
static INSTANCE_LOCK: Mutex<Option<File>> = Mutex::new(None);
pub fn init() {
    let p = location().map(|p| Prefs::load_from(&p)).unwrap_or_default();
    *PREFS.lock().unwrap_or_else(|e| e.into_inner()) = Some(p);
    if let Ok(dir) = recovery_dir() {
        *INSTANCE_LOCK.lock().unwrap_or_else(|e| e.into_inner()) =
            claim_instance(&dir, std::process::id());
    }
}
pub fn initialized() -> bool {
    PREFS.lock().unwrap_or_else(|e| e.into_inner()).is_some()
}
pub fn get() -> Prefs {
    #[cfg(test)]
    if let Some(p) = TEST_PREFS.with(|c| c.borrow().clone()) {
        return p;
    }
    PREFS
        .lock()
        .unwrap_or_else(|e| e.into_inner())
        .clone()
        .unwrap_or_default()
}
/// Changes the preferences and persists them when they differ.
pub fn set(f: impl FnOnce(&mut Prefs)) {
    let mut guard = PREFS.lock().unwrap_or_else(|e| e.into_inner());
    if let Some(p) = guard.as_mut() {
        let before = p.clone();
        f(p);
        if *p != before {
            if let Ok(path) = location() {
                let _ = p.save_to(&path);
            }
        }
    }
}
pub fn undo_depth() -> usize {
    get().undo_depth.clamp(1, 10_000)
}
/// Hover tolerance in screen pixels (read by `bonds::pick_atom`/`pick_bond`),
/// without cloning the preferences.
pub fn hover_px() -> f32 {
    PREFS
        .lock()
        .unwrap_or_else(|e| e.into_inner())
        .as_ref()
        .map_or(Prefs::default().hover_px, |p| p.hover_px)
        .clamp(1., 30.)
}
#[cfg(test)]
thread_local! {
    /// Per-test override of `get` (tests never load prefs.json).
    pub static TEST_PREFS: std::cell::RefCell<Option<Prefs>> = const { std::cell::RefCell::new(None) };
}
#[cfg(test)]
thread_local! {
    /// Per-test override of `label_options` (tests never load prefs.json).
    pub static LABEL_OPTIONS: std::cell::Cell<Option<(bool, bool)>> = const { std::cell::Cell::new(None) };
}
/// (Automatic label alignment, Rectify hydrogens in labels), read while
/// laying out labels without cloning the preferences.
pub fn label_options() -> (bool, bool) {
    #[cfg(test)]
    if let Some(o) = LABEL_OPTIONS.with(|c| c.get()) {
        return o;
    }
    let d = Prefs::default();
    PREFS
        .lock()
        .unwrap_or_else(|e| e.into_inner())
        .as_ref()
        .map_or((d.auto_label_align, d.rectify_h), |p| (p.auto_label_align, p.rectify_h))
}
/// Hover tolerance in world units at the given zoom.
#[allow(dead_code)]
pub fn hover_tolerance(zoom: f32) -> f32 {
    hover_px() / zoom.max(0.01)
}
/// Read by the structure-warning checks.
#[allow(dead_code)]
pub fn warning_enabled(key: &str) -> bool {
    get().warning(key)
}

// ---------------------------------------------------------------- recovery

static NEXT_SLOT: AtomicU64 = AtomicU64::new(1);
/// A process-unique recovery slot for one editor tab.
pub fn new_slot() -> u64 {
    NEXT_SLOT.fetch_add(1, Ordering::Relaxed)
}
#[derive(Serialize, Deserialize)]
pub struct Snapshot {
    pub path: Option<PathBuf>,
    pub source: Option<PathBuf>,
    pub doc: Doc,
}
fn snapshot_file(dir: &Path, pid: u32, slot: u64) -> PathBuf {
    dir.join(format!("{pid}-{slot}.bondrec"))
}
fn lock_file(dir: &Path, pid: u32) -> PathBuf {
    dir.join(format!("instance-{pid}.lock"))
}
/// Holds an exclusive lock for the running instance; other instances skip
/// recovery files whose owner still holds its lock.
pub fn claim_instance(dir: &Path, pid: u32) -> Option<File> {
    std::fs::create_dir_all(dir).ok()?;
    let f = File::create(lock_file(dir, pid)).ok()?;
    f.try_lock().ok()?;
    Some(f)
}
pub fn write_snapshot(dir: &Path, pid: u32, slot: u64, e: &Editor) -> Result<()> {
    std::fs::create_dir_all(dir).map_err(|e| e.to_string())?;
    let snap = Snapshot {
        path: e.path.clone(),
        source: e.source.clone(),
        doc: e.doc.clone(),
    };
    let json = serde_json::to_string(&snap).map_err(|e| e.to_string())?;
    let target = snapshot_file(dir, pid, slot);
    let _ = std::fs::remove_file(&target);
    crate::atomic_save(&target, json.as_bytes())
}
pub fn discard_snapshot(dir: &Path, pid: u32, slot: u64) {
    let _ = std::fs::remove_file(snapshot_file(dir, pid, slot));
}
fn owner_alive(dir: &Path, pid: u32) -> bool {
    let Ok(f) = File::options().write(true).open(lock_file(dir, pid)) else {
        return false;
    };
    match f.try_lock() {
        Ok(()) => {
            let _ = f.unlock();
            false
        }
        Err(_) => true,
    }
}
/// Reads and removes the recovery files left by instances that are no longer
/// running. `own` is the current process id, whose files are never taken.
pub fn recover_from(dir: &Path, own: u32) -> Vec<Editor> {
    let Ok(entries) = std::fs::read_dir(dir) else {
        return vec![];
    };
    let mut files: Vec<PathBuf> = entries
        .filter_map(|e| e.ok().map(|e| e.path()))
        .filter(|p| p.extension().is_some_and(|x| x == "bondrec"))
        .collect();
    files.sort();
    let mut stale = std::collections::BTreeSet::new();
    let mut out = vec![];
    for p in files {
        let stem = p
            .file_stem()
            .unwrap_or_default()
            .to_string_lossy()
            .into_owned();
        let Some(pid) = stem.split('-').next().and_then(|s| s.parse::<u32>().ok()) else {
            continue;
        };
        if pid == own || owner_alive(dir, pid) {
            continue;
        }
        stale.insert(pid);
        let snap = std::fs::read_to_string(&p)
            .ok()
            .and_then(|s| serde_json::from_str::<Snapshot>(&s).ok());
        let _ = std::fs::remove_file(&p);
        let Some(snap) = snap else { continue };
        let Ok(doc) = snap.doc.validate() else {
            continue;
        };
        out.push(Editor {
            doc,
            path: snap.path,
            source: snap.source,
            fit: true,
            status: "Recovered unsaved changes. Save to keep them.".into(),
            ..Default::default()
        });
    }
    for pid in stale {
        let _ = std::fs::remove_file(lock_file(dir, pid));
    }
    out
}
/// Startup: drawings left behind by a crashed session.
pub fn recover() -> Vec<Editor> {
    if !initialized() {
        return vec![];
    }
    recovery_dir()
        .map(|d| recover_from(&d, std::process::id()))
        .unwrap_or_default()
}
/// Per-frame autosave of one tab. Returns how long until the next autosave.
pub fn autosave_in(dir: &Path, pid: u32, e: &mut Editor, now: Instant) -> Option<Duration> {
    let minutes = get().autosave_minutes;
    let dirty = e.doc != e.saved;
    if minutes == 0 || !dirty {
        if e.cmds.snapshot {
            discard_snapshot(dir, pid, e.cmds.slot);
            e.cmds.snapshot = false
        }
        e.cmds.autosave_due = None;
        return None;
    }
    let interval = Duration::from_secs(u64::from(minutes) * 60);
    let due = *e.cmds.autosave_due.get_or_insert(now + interval);
    if now >= due {
        if write_snapshot(dir, pid, e.cmds.slot, e).is_ok() {
            e.cmds.snapshot = true
        }
        e.cmds.autosave_due = Some(now + interval);
        return Some(interval);
    }
    Some(due - now)
}
pub fn autosave(e: &mut Editor, ctx: &Context) {
    if !initialized() {
        return;
    }
    if let Ok(dir) = recovery_dir() {
        if let Some(wait) = autosave_in(&dir, std::process::id(), e, Instant::now()) {
            ctx.request_repaint_after(wait)
        }
    }
}
/// Called when a tab closes normally.
pub fn forget(e: &mut Editor) {
    if e.cmds.snapshot && initialized() {
        if let Ok(dir) = recovery_dir() {
            discard_snapshot(&dir, std::process::id(), e.cmds.slot)
        }
    }
    e.cmds.snapshot = false
}

// ---------------------------------------------------------------- dialog

#[derive(Clone, Copy, Default, PartialEq)]
pub enum Page {
    #[default]
    General,
    Warnings,
    OpenSave,
}
impl Editor {
    pub fn prefs_ui(&mut self, ctx: &Context) {
        if !self.cmds.prefs_open {
            return;
        }
        let mut open = true;
        let mut p = get();
        Window::new("Preferences")
            .open(&mut open)
            .collapsible(false)
            .resizable(false)
            .show(ctx, |ui| {
                ui.horizontal(|ui| {
                    for (page, name) in [
                        (Page::General, "General"),
                        (Page::Warnings, "Warnings"),
                        (Page::OpenSave, "Open and save"),
                    ] {
                        ui.selectable_value(&mut self.cmds.prefs_page, page, name);
                    }
                });
                ui.separator();
                match self.cmds.prefs_page {
                    Page::General => {
                        Grid::new("prefs_general").num_columns(2).show(ui, |ui| {
                            ui.label("Hover tolerance");
                            ui.add(
                                DragValue::new(&mut p.hover_px)
                                    .range(1.0..=30.)
                                    .suffix(" px"),
                            );
                            ui.end_row();
                            ui.label("Tool for new documents");
                            ComboBox::from_id_salt("start_tool")
                                .selected_text(p.start_tool.name())
                                .show_ui(ui, |ui| {
                                    for t in StartTool::ALL {
                                        ui.selectable_value(&mut p.start_tool, t, t.name());
                                    }
                                });
                            ui.end_row();
                            ui.label("Undo levels");
                            ui.add(DragValue::new(&mut p.undo_depth).range(1..=10_000));
                            ui.end_row();
                        });
                        ui.checkbox(
                            &mut p.alt_enter_newline,
                            "Alt+Enter inserts a new line in labels (Enter finishes)",
                        );
                        ui.checkbox(&mut p.auto_label_align, "Automatic label alignment");
                        ui.checkbox(&mut p.rectify_h, "Rectify hydrogens in labels");
                        ui.checkbox(&mut p.sprout_rings, "Sprout rings instead of spiro fusion");
                        ui.checkbox(&mut p.normalize_aromatic, "Normalize aromatic ring display");
                        ui.checkbox(&mut p.fixed_lengths, "Fixed bond lengths");
                        ui.checkbox(&mut self.snap, "Fixed bond angles");
                    }
                    Page::Warnings => {
                        ui.checkbox(&mut p.show_warnings, "Show chemical warnings on the canvas");
                        ui.checkbox(&mut p.check_on_copy, "Check structure when copying");
                        ui.separator();
                        ui.label("Show these structure warnings:");
                        for (key, name) in WARNINGS {
                            let mut on = p.warning(key);
                            if ui.checkbox(&mut on, name).changed() {
                                p.warnings.insert(key.into(), on);
                            }
                        }
                    }
                    Page::OpenSave => {
                        let mut on = p.autosave_minutes > 0;
                        ui.horizontal(|ui| {
                            ui.checkbox(&mut on, "Save recovery information every");
                            let mut m = p.autosave_minutes.max(1);
                            ui.add_enabled(on, DragValue::new(&mut m).range(1..=120));
                            ui.label("minutes");
                            p.autosave_minutes = if on { m } else { 0 };
                        });
                        if let Ok(d) = recovery_dir() {
                            ui.small(format!("Recovery folder: {}", d.display()));
                        }
                        ui.small("Unsaved drawings reopen automatically after a crash.");
                    }
                }
                ui.separator();
                if ui.button("Restore defaults").clicked() {
                    p = Prefs::default();
                }
            });
        if p.fixed_lengths != get().fixed_lengths {
            self.bond_tools.fixed_lengths = p.fixed_lengths;
        }
        set(|old| *old = p);
        self.cmds.prefs_open = open;
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    fn scratch(name: &str) -> PathBuf {
        let d = std::env::temp_dir().join(format!(
            "bondpaper-prefs-{name}-{}-{}",
            std::process::id(),
            new_slot()
        ));
        let _ = std::fs::remove_dir_all(&d);
        d
    }
    #[test]
    fn prefs_round_trip_and_defaults() {
        let d = scratch("roundtrip");
        let path = d.join("prefs.json");
        let mut p = Prefs::default();
        assert_eq!(p.undo_depth, 100);
        assert!(p.fixed_lengths && p.warning("valence"));
        p.warnings.insert("valence".into(), false);
        p.autosave_minutes = 3;
        p.start_tool = StartTool::Lasso;
        p.save_to(&path).unwrap();
        let q = Prefs::load_from(&path);
        assert_eq!(q, p);
        assert!(!q.warning("valence") && q.warning("something-new"));
        assert!(q.start_tool.tool() == Tool::Lasso);
        // Old or partial files keep defaults for missing keys.
        std::fs::write(&path, "{\"undo_depth\": 7}").unwrap();
        let r = Prefs::load_from(&path);
        assert_eq!(r.undo_depth, 7);
        assert_eq!(r.hover_px, 5.);
        let _ = std::fs::remove_dir_all(&d);
    }
    #[test]
    fn recovery_after_crash() {
        let dir = scratch("crash");
        let dead_pid = 4_000_000_001;
        {
            let mut e = Editor::default();
            e.doc.add(Vec2::ZERO, "C");
            e.doc.add(vec2(48., 0.), "O");
            e.doc.link(0, 1, 2);
            e.path = Some(PathBuf::from("C:/drawings/ketone.bond"));
            write_snapshot(&dir, dead_pid, e.cmds.slot, &e).unwrap();
            // The editor is dropped without saving: a simulated crash.
        }
        let back = recover_from(&dir, std::process::id());
        assert_eq!(back.len(), 1);
        let e = &back[0];
        assert_eq!(e.doc.atoms.len(), 2);
        assert_eq!(e.doc.bonds[0].2, 2);
        assert_eq!(e.path, Some(PathBuf::from("C:/drawings/ketone.bond")));
        assert!(e.doc != e.saved, "recovered drawing must stay unsaved");
        // Files are consumed once.
        assert!(recover_from(&dir, std::process::id()).is_empty());
        let _ = std::fs::remove_dir_all(&dir);
    }
    #[test]
    fn running_instance_keeps_its_files() {
        let dir = scratch("alive");
        let other = 4_000_000_002;
        let lock = claim_instance(&dir, other).expect("lock");
        let mut e = Editor::default();
        e.doc.add(Vec2::ZERO, "N");
        write_snapshot(&dir, other, 1, &e).unwrap();
        assert!(recover_from(&dir, std::process::id()).is_empty());
        drop(lock);
        assert_eq!(recover_from(&dir, std::process::id()).len(), 1);
        let _ = std::fs::remove_dir_all(&dir);
    }
    #[test]
    fn autosave_writes_then_discards() {
        let dir = scratch("autosave");
        let pid = 4_000_000_003;
        let mut e = Editor::default();
        let t0 = Instant::now();
        assert_eq!(autosave_in(&dir, pid, &mut e, t0), None);
        e.doc.add(Vec2::ZERO, "C");
        let wait = autosave_in(&dir, pid, &mut e, t0).unwrap();
        assert!(!e.cmds.snapshot && wait > Duration::ZERO);
        autosave_in(&dir, pid, &mut e, t0 + wait);
        assert!(e.cmds.snapshot);
        assert!(snapshot_file(&dir, pid, e.cmds.slot).exists());
        e.saved = e.doc.clone();
        autosave_in(&dir, pid, &mut e, t0 + wait * 2);
        assert!(!snapshot_file(&dir, pid, e.cmds.slot).exists());
        let _ = std::fs::remove_dir_all(&dir);
    }
}
