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
pub const WARNINGS: [(&str, &str); 13] = [
    ("valence", "Unusual valence"),
    ("charge", "Unusual formal charge"),
    ("label", "Unrecognized atom label"),
    ("stereo", "Stereo bond on a non-stereocenter"),
    ("overlap", "Overlapping atoms"),
    ("reaction", "Unbalanced reaction"),
    ("near", "Atom lying on another bond"),
    ("isolated", "Isolated bond"),
    ("unspecified", "Unspecified stereocenter"),
    ("hbond", "Hydrogen bond not from H to an acceptor"),
    ("linear", "Bent linear (sp) atom"),
    ("parens", "Unbalanced parentheses in a label or caption"),
    ("isotope", "Unknown isotope"),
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
    /// Undo levels; 0 (the default) keeps every step (R5-1).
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
    /// View > Toolbars (WP-D, `toolbars.rs`). The General toolbar starts
    /// shown (R5-1); a prefs file that has the key keeps its value.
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
    // ------------------------------------------------ R4-3 preference tabs
    /// General: show the Absolute stereo flag as "Chiral".
    pub show_chiral: bool,
    /// Building/Display: locants next to the part they number
    /// ("butan-2-ol"); off gives the traditional order ("2-butanol").
    pub iupac_numbering: bool,
    /// Building/Display: stereo descriptors in names keep their parentheses.
    pub stereo_parens: bool,
    /// Building/Display: Structure to Name names a drawn zwitterion as its
    /// neutral form ("2-aminoethanoic acid", not "2-azaniumylethanoate").
    #[serde(default)]
    pub zwitterion_neutral: bool,
    /// Building/Display: hide the rank numbers of alternative-group
    /// attachment points.
    pub hide_alt_rank: bool,
    /// Building/Display: atom-map numbers always shown and printed; off
    /// shows them only while the Reaction Atom Map tool is active.
    pub show_atom_map: bool,
    /// Building/Display: a map-tool drag re-maps the remaining atoms.
    pub auto_reaction_map: bool,
    /// Building/Display: non-printing 35 mm slide guides on the canvas.
    pub slide_guides: bool,
    /// Stereo flags: MDL chiral flags become Absolute flags on open.
    pub mdl_show_flags: bool,
    /// Stereo flags: MOL V3000 export leaves out the default `STEABS`
    /// collection.
    pub mdl_suppress_abs: bool,
    /// Stereo flags: no top-level chiral flag in MOL export; Molfiles are
    /// written as V3000 so the configuration lives in the collections.
    pub ignore_chiral_flag: bool,
    /// Open/Save: file type selected first in the Open dialog ("" = all).
    pub open_filter: String,
    /// Open/Save: format written by Save for a new document: "auto" (CDXML
    /// when it keeps everything in the drawing, else .bond; the default
    /// since R6-3), "cdxml" or "bond". A prefs file that has the key keeps
    /// its value.
    pub save_format: String,
    /// Open/Save: ask for a document comment on Save.
    pub prompt_comment: bool,
    /// Directories: templates, nicknames and style sheets (None: default).
    pub items_dir: Option<PathBuf>,
    /// Directories: crash-recovery folder (None: default).
    pub recovery_dir: Option<PathBuf>,
    /// Directories: where Open and Save dialogs start (None: last folder).
    pub documents_dir: Option<PathBuf>,
    /// ChemNMR: spectrometer frequency in MHz and solvent.
    pub nmr_mhz: u32,
    pub nmr_solvent: String,
    // ------------------------------------------------ R5-5
    /// View ▸ Toolbars ▸ Curves.
    #[serde(default)]
    pub toolbar_curves: bool,
    /// General ▸ Theme: interface scale.
    #[serde(default)]
    pub theme: crate::welcome::Theme,
    /// The welcome panel was shown on first launch.
    #[serde(default)]
    pub welcome_seen: bool,
    /// Show the welcome panel at every startup.
    #[serde(default)]
    pub welcome_at_startup: bool,
    /// View ▸ Templates: template sets shown as strips beside the canvas.
    #[serde(default)]
    pub template_strips: Vec<String>,
    /// Directories: a ChemDraw Items folder listed under File ▸ ChemDraw Items.
    #[serde(default)]
    pub chemdraw_items_dir: Option<PathBuf>,
    // ------------------------------------------------ R6-3
    /// Building/Display: fully systematic names ("ethanoic acid") instead
    /// of the retained names ("acetic acid", `crate::name_style`).
    #[serde(default)]
    pub systematic_names: bool,
    // ------------------------------------------------ R9-4
    /// "Don't ask again" on the Register for Office notice
    /// (`crate::office_notice`).
    #[serde(default)]
    pub office_notice_off: bool,
    /// The last User Defined page definition set in Page Setup (R9-5,
    /// `crate::pagedef_user`).
    #[serde(default)]
    pub page_user_def: Option<crate::pagedef_user::UserDef>,
    // ------------------------------------------------ R14-4
    /// Monomer Libraries: the libraries in search order, each on or off
    /// (`crate::monomer_libs`; empty: the default list).
    #[serde(default)]
    pub monomer_libraries: Vec<crate::monomer_libs::LibrarySetting>,
    // ------------------------------------------------ R16-2
    /// Open/Save: Copy also puts the CDXML on the clipboard as plain text.
    /// Off by default, as in ChemDraw, so Office pastes the drawing and not
    /// its XML (`crate::clipboard::payload`).
    #[serde(default)]
    pub copy_cdxml_text: bool,
}
/// Save formats offered by Open/Save ▸ default save format.
pub const SAVE_FORMATS: [(&str, &str); 3] = [
    ("auto", "CDXML, or .bond when CDXML would lose something"),
    ("cdxml", "CDXML (.cdxml)"),
    ("bond", "Bondpaper (.bond)"),
];
/// Open dialog filters: (extension, name); "" lists every chemical file.
pub const OPEN_FILTERS: [(&str, &str); 16] = [
    ("", "All chemical drawings"),
    ("bond", "Bondpaper"),
    ("cdxml", "CDXML"),
    ("cdx", "CDX"),
    ("mol", "MDL Molfile"),
    ("rxn", "MDL Rxnfile"),
    ("sdf", "SD file"),
    ("cml", "CML"),
    ("smi", "SMILES"),
    ("rdf", "RDfile"),
    ("rgf", "RGfile"),
    ("emf", "Enhanced metafile"),
    ("wmf", "Windows metafile"),
    ("jdx", "JCAMP-DX spectrum"),
    ("spc", "SPC spectrum"),
    ("cif", "Crystallographic (CIF)"),
];
/// ChemNMR solvents.
pub const SOLVENTS: [&str; 6] = ["CDCl3", "DMSO-d6", "CD3OD", "D2O", "C6D6", "acetone-d6"];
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
            undo_depth: 0,
            fixed_lengths: true,
            crosshair: false,
            info_window: false,
            show_palette: true,
            show_atom_bar: true,
            show_warnings: true,
            check_on_copy: false,
            palette: BTreeMap::new(),
            recent: vec![],
            toolbar_general: true,
            toolbar_style: false,
            toolbar_object: false,
            toolbar_structure: false,
            cheat_sheet_seen: false,
            element_colors: BTreeMap::new(),
            show_chiral: false,
            iupac_numbering: true,
            stereo_parens: true,
            zwitterion_neutral: false,
            hide_alt_rank: false,
            show_atom_map: true,
            auto_reaction_map: true,
            slide_guides: false,
            mdl_show_flags: true,
            mdl_suppress_abs: false,
            ignore_chiral_flag: false,
            open_filter: String::new(),
            save_format: "auto".into(),
            prompt_comment: false,
            items_dir: None,
            recovery_dir: None,
            documents_dir: None,
            nmr_mhz: 300,
            nmr_solvent: "CDCl3".into(),
            toolbar_curves: false,
            theme: Default::default(),
            welcome_seen: false,
            welcome_at_startup: false,
            template_strips: vec![],
            chemdraw_items_dir: None,
            systematic_names: false,
            office_notice_off: false,
            page_user_def: None,
            monomer_libraries: vec![],
            copy_cdxml_text: false,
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

/// `%LOCALAPPDATA%\Bondpaper`: preferences, settings and (by default)
/// templates and recovery files.
pub fn app_dir() -> Result<PathBuf> {
    let base = std::env::var_os("LOCALAPPDATA")
        .filter(|s| !s.is_empty())
        .map(PathBuf::from)
        .or_else(|| std::env::var_os("HOME").map(|s| PathBuf::from(s).join(".local/share")))
        .filter(|p| p.is_absolute())
        .ok_or("No local application data folder available")?;
    Ok(base.join("Bondpaper"))
}
fn folder() -> Result<PathBuf> {
    app_dir()
}
pub fn location() -> Result<PathBuf> {
    folder().map(|p| p.join("prefs.json"))
}
/// Preferences ▸ Directories ▸ recovery folder, or `<app>\recovery`.
pub fn recovery_dir() -> Result<PathBuf> {
    match lookup(|p| p.recovery_dir.clone()).filter(|p| p.is_absolute()) {
        Some(p) => Ok(p),
        None => folder().map(|p| p.join("recovery")),
    }
}
/// Preferences ▸ Directories ▸ items folder (templates, nicknames and
/// style sheets), when one is set.
pub fn items_dir() -> Option<PathBuf> {
    lookup(|p| p.items_dir.clone()).filter(|p| p.is_absolute())
}
/// Preferences ▸ Directories ▸ documents folder, when one is set.
pub fn documents_dir() -> Option<PathBuf> {
    lookup(|p| p.documents_dir.clone()).filter(|p| p.is_dir())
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
/// Undo steps kept: 0 in the preferences means no limit (R5-1).
pub fn undo_depth() -> usize {
    match lookup(|p| p.undo_depth) {
        0 => usize::MAX,
        n => n.min(10_000),
    }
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
/// Reads one value without cloning the preferences (defaults before `init`
/// and in tests unless `TEST_PREFS` is set).
pub fn lookup<T>(f: impl FnOnce(&Prefs) -> T) -> T {
    #[cfg(test)]
    if let Some(p) = TEST_PREFS.with(|c| c.borrow().clone()) {
        return f(&p);
    }
    let guard = PREFS.lock().unwrap_or_else(|e| e.into_inner());
    match guard.as_ref() {
        Some(p) => f(p),
        None => f(&Prefs::default()),
    }
}
/// Runs `f` with `p` as the preferences of this test thread.
#[cfg(test)]
pub fn with_test<T>(p: Prefs, f: impl FnOnce() -> T) -> T {
    let old = TEST_PREFS.with(|c| c.replace(Some(p)));
    let out = f();
    TEST_PREFS.with(|c| *c.borrow_mut() = old);
    out
}

/// Building/Display name options applied to a generated name: retained
/// names ("acetic acid") unless fully systematic names are on (R6-3), the
/// traditional locant order when IUPAC numbering is off, and stereo
/// descriptors without parentheses when that option is off.
pub fn style_name(name: &str) -> String {
    let (iupac, parens, systematic) = lookup(|p| (p.iupac_numbering, p.stereo_parens, p.systematic_names));
    let mut out = if systematic {
        name.to_string()
    } else {
        crate::name_style::retained(name)
    };
    if !parens {
        out = strip_stereo_parens(&out)
    }
    if !iupac {
        out = traditional_locants(&out)
    }
    out
}
fn stereo_descriptor(s: &str) -> bool {
    !s.is_empty()
        && s.chars().any(|c| matches!(c, 'R' | 'S' | 'E' | 'Z' | 'r' | 's'))
        && s.chars().all(|c| c.is_ascii_digit() || matches!(c, ',' | 'R' | 'S' | 'E' | 'Z' | 'r' | 's' | '*'))
}
/// "(2R,3S)-x" → "2R,3S-x".
fn strip_stereo_parens(name: &str) -> String {
    let mut out = String::new();
    let mut rest = name;
    while let Some(open) = rest.find('(') {
        let Some(close) = rest[open..].find(')').map(|c| open + c) else {
            break;
        };
        let inner = &rest[open + 1..close];
        out += &rest[..open];
        if stereo_descriptor(inner) && rest[close + 1..].starts_with('-') {
            out += inner
        } else {
            out += &rest[open..=close]
        }
        rest = &rest[close + 1..]
    }
    out + rest
}
/// Chain roots used to find the parent name inside a word.
const ROOTS: [&str; 12] = [
    "meth", "eth", "prop", "but", "pent", "hex", "hept", "oct", "non", "dec", "benz", "cyclo",
];
/// "2-methylbutan-2-ol" → "2-methyl-2-butanol", "but-2-ene" → "2-butene",
/// "ethane-1,2-diol" → "1,2-ethanediol". Names without a trailing
/// "-locants-suffix" are unchanged.
fn traditional_locants(name: &str) -> String {
    let parts: Vec<&str> = name.rsplitn(3, '-').collect();
    let [suffix, locants, rest] = parts[..] else {
        return name.into();
    };
    let is_locants = !locants.is_empty() && locants.chars().all(|c| c.is_ascii_digit() || c == ',');
    if !is_locants || suffix.is_empty() || !suffix.chars().all(|c| c.is_ascii_lowercase()) {
        return name.into();
    }
    // The word holding the parent: after the last hyphen or bracket of `rest`.
    let start = rest.rfind(['-', ')', ']', ' ']).map_or(0, |k| k + 1);
    let word = &rest[start..];
    if word.is_empty() || !word.chars().all(|c| c.is_ascii_lowercase()) {
        return name.into();
    }
    let at = ROOTS
        .iter()
        .filter_map(|r| word.rfind(r).map(|k| (k, r)))
        .max_by_key(|(k, _)| *k)
        .map(|(k, r)| {
            // "cyclo" belongs to the parent that follows it.
            if *r != "cyclo" && word[..k].ends_with("cyclo") {
                k - 5
            } else {
                k
            }
        })
        .unwrap_or(0);
    let (prefix, parent) = word.split_at(at);
    // "butane" + "-2-ol" drops the final "e" before a vowel ("2-butanol").
    let parent = match (parent.strip_suffix('e'), suffix.chars().next()) {
        (Some(p), Some('a' | 'e' | 'i' | 'o' | 'u' | 'y')) => p,
        _ => parent,
    };
    let mut out = rest[..start].to_string() + prefix;
    if !prefix.is_empty() && !prefix.ends_with('-') {
        out.push('-')
    }
    out + locants + "-" + parent + suffix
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
    /// Structures of labels a read file defined (R14-0), registered again
    /// on recovery as a `.bond` file's are.
    #[serde(default)]
    pub label_structures: std::collections::BTreeMap<String, String>,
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
    // The document monomers it uses travel with it, as in a `.bond` file
    // (R14-4), so a recovered drawing still reads its residues.
    let snap = Snapshot {
        path: e.path.clone(),
        source: e.source.clone(),
        doc: crate::monomer_libs::for_bond(&e.doc).unwrap_or_else(|| e.doc.clone()),
        label_structures: crate::nickname_read::defs(&e.doc),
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
        let Some(mut snap) = snap else { continue };
        crate::nickname_read::register_defs(&snap.label_structures);
        crate::monomer_libs::register_doc(&mut snap.doc);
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

// ---------------------------------------------------------------- open/save

/// Every chemical file type Open accepts.
pub use crate::shell::OPENABLE;
/// Open dialog filters: Open/Save ▸ "Open dialog shows" first, then all.
pub fn open_filters() -> Vec<(String, Vec<&'static str>)> {
    let first = lookup(|p| p.open_filter.clone());
    let mut out = vec![];
    if let Some((ext, name)) = OPEN_FILTERS.iter().find(|f| !f.0.is_empty() && f.0 == first) {
        out.push((name.to_string(), vec![*ext]))
    }
    out.push(("Chemical drawing".into(), OPENABLE.to_vec()));
    out
}
/// Format Save writes: a project keeps .bond, an opened .cdxml, .cdx, .mol,
/// .rxn or .cml file keeps its format (R5-1); a new document uses Open/Save
/// ▸ "Save new documents as".
#[allow(dead_code)] // Save itself uses `save_choice`.
pub fn save_ext(e: &Editor) -> &'static str {
    save_choice(e).0
}
/// The format Save writes and, when "Save new documents as" is automatic
/// and the drawing needs a .bond project, the reason for the status bar.
pub fn save_choice(e: &Editor) -> (&'static str, Option<String>) {
    if let Some(ext) = crate::savefmt::in_place_ext(e) {
        return (ext, None);
    }
    match lookup(|p| p.save_format.clone()).as_str() {
        "cdxml" => ("cdxml", None),
        "bond" => ("bond", None),
        _ => crate::savefmt::new_document_format(&e.doc),
    }
}
thread_local! {
    static NATIVE: std::cell::Cell<bool> = const { std::cell::Cell::new(false) };
}
/// True while File ▸ Save / Save As writes the document in its save format
/// (a CDXML save then becomes the document's file).
pub fn native_save() -> bool {
    NATIVE.with(|c| c.get())
}
/// Molfile text for Save and Copy As: V3000 when the top-level chiral flag
/// is ignored (stereo flag options), otherwise V2000.
pub fn molfile(d: &Doc) -> Result<String> {
    if lookup(|p| p.ignore_chiral_flag) {
        crate::v3000::write(d)
    } else {
        d.to_mol()
    }
}
impl Editor {
    /// File ▸ Save / Save As: asks for a comment first when Prompt for
    /// Comment is on.
    pub fn save_document(&mut self, save_as: bool) {
        if lookup(|p| p.prompt_comment) {
            self.objset.comment = Some((self.doc.comment.clone(), save_as));
            return;
        }
        self.save_now(save_as);
    }
    fn save_now(&mut self, save_as: bool) -> bool {
        self.save_native(save_as, None)
    }
    /// Saves the document itself as `ext` (not an export copy).
    pub fn write_native(&mut self, ext: &str, save_as: bool) -> bool {
        NATIVE.with(|c| c.set(true));
        let ok = self.save(ext, save_as);
        NATIVE.with(|c| c.set(false));
        ok
    }
    /// Sets the document comment and saves (the Prompt for Comment OK).
    pub fn save_with_comment(&mut self, comment: &str, save_as: bool) -> bool {
        let comment: String = comment.chars().filter(|c| !c.is_control() || *c == '\n').take(2000).collect();
        if comment != self.doc.comment {
            self.doc.comment = comment
        }
        self.save_now(save_as)
    }
    /// Prompt for Comment dialog.
    pub fn comment_ui(&mut self, ctx: &Context) {
        let Some((mut text, save_as)) = self.objset.comment.take() else {
            return;
        };
        let mut answer = None;
        Window::new("Document comment")
            .collapsible(false)
            .resizable(false)
            .anchor(Align2::CENTER_CENTER, [0., 0.])
            .show(ctx, |ui| {
                ui.label("Comment saved with the document:");
                ui.add(TextEdit::multiline(&mut text).desired_rows(4).desired_width(320.).char_limit(2000));
                ui.horizontal(|ui| {
                    if ui.button("Save").clicked() {
                        answer = Some(true)
                    }
                    if ui.button("Cancel").clicked() {
                        answer = Some(false)
                    }
                });
            });
        match answer {
            Some(true) => {
                self.save_with_comment(&text, save_as);
            }
            Some(false) => {}
            None => self.objset.comment = Some((text, save_as)),
        }
    }
}

// ---------------------------------------------------------------- dialog

#[derive(Clone, Copy, Default, PartialEq)]
pub enum Page {
    #[default]
    General,
    Building,
    OpenSave,
    Directories,
    Warnings,
    Nmr,
    /// Monomer Libraries (R14-4).
    Monomers,
}
/// A folder field of the Directories page: path text, Browse and Default.
fn folder_row(ui: &mut Ui, label: &str, value: &mut Option<PathBuf>, default: Option<PathBuf>) {
    ui.label(label);
    ui.horizontal(|ui| {
        let shown = value
            .as_ref()
            .or(default.as_ref())
            .map_or_else(|| "(not set)".to_string(), |p| p.display().to_string());
        ui.add(Label::new(RichText::new(shown).monospace()).truncate());
    });
    ui.horizontal(|ui| {
        if ui.button("Browse…").clicked() {
            let mut dialog = rfd::FileDialog::new();
            if let Some(dir) = value.as_ref().or(default.as_ref()).filter(|p| p.is_dir()) {
                dialog = dialog.set_directory(dir)
            }
            if let Some(dir) = dialog.pick_folder() {
                *value = Some(dir)
            }
        }
        if ui.add_enabled(value.is_some(), Button::new("Default")).clicked() {
            *value = None
        }
    });
    ui.add_space(4.);
}
impl Editor {
    pub fn prefs_ui(&mut self, ctx: &Context) {
        if !self.cmds.prefs_open {
            return;
        }
        let mut open = true;
        let mut p = get();
        let mut doc_prefs = crate::docstyle::prefs();
        let mut forget_docs = false;
        let libraries_before = crate::monomer_libs::settings();
        Window::new("Preferences")
            .open(&mut open)
            .collapsible(false)
            .resizable(false)
            .show(ctx, |ui| {
                ui.horizontal(|ui| {
                    for (page, name) in [
                        (Page::General, "General"),
                        (Page::Building, "Building/Display"),
                        (Page::OpenSave, "Open/Save"),
                        (Page::Directories, "Directories"),
                        (Page::Warnings, "Warnings"),
                        (Page::Nmr, "ChemNMR"),
                        (Page::Monomers, "Monomer Libraries"),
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
                            ui.horizontal(|ui| {
                                let mut unlimited = p.undo_depth == 0;
                                if ui.checkbox(&mut unlimited, "Unlimited").changed() {
                                    p.undo_depth = if unlimited { 0 } else { 100 };
                                }
                                if !unlimited {
                                    ui.add(DragValue::new(&mut p.undo_depth).range(1..=10_000));
                                }
                            });
                            ui.end_row();
                            crate::welcome::theme_row(ui, &mut p.theme);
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
                        ui.checkbox(&mut p.show_chiral, "Label the Absolute stereo flag \"Chiral\"");
                    }
                    Page::Building => {
                        ui.strong("Names");
                        ui.checkbox(&mut p.iupac_numbering, "IUPAC locant placement (butan-2-ol, not 2-butanol)");
                        ui.checkbox(&mut p.stereo_parens, "Parentheses around stereo descriptors");
                        ui.checkbox(&mut p.zwitterion_neutral, "Name zwitterions as the neutral compound")
                            .on_hover_text("On: 2-aminoacetic acid. Off: 2-azaniumylacetate, as drawn");
                        ui.checkbox(&mut p.systematic_names, "Fully systematic names (ethanoic acid, not acetic acid)")
                            .on_hover_text("Off: retained names such as acetic acid, ethyl acetate, N,N-dimethylformamide and 2-aminoacetic acid");
                        ui.separator();
                        ui.strong("Display");
                        ui.checkbox(&mut p.hide_alt_rank, "Hide attachment-point ranks of alternative groups");
                        ui.checkbox(&mut p.show_atom_map, "Always display and print atom-map numbers")
                            .on_hover_text("Off: map numbers show only while the Reaction Atom Map tool is active");
                        ui.checkbox(&mut p.auto_reaction_map, "Automatic reaction mapping")
                            .on_hover_text("A map-tool drag also maps the remaining atoms of the step");
                        ui.checkbox(&mut doc_prefs.print_background, "Print background color");
                        ui.checkbox(&mut p.slide_guides, "Show 35 mm slide guides (7 × 10.5 in, not printed)");
                        ui.separator();
                        ui.strong("Stereo flags");
                        ui.checkbox(&mut p.mdl_show_flags, "Show stereo flags when opening MDL files");
                        ui.checkbox(&mut p.mdl_suppress_abs, "Leave out the default Abs collection in MOL V3000");
                        ui.checkbox(&mut p.ignore_chiral_flag, "Ignore the top-level chiral flag (Molfiles as V3000)");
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
                        Grid::new("prefs_open_save").num_columns(2).show(ui, |ui| {
                            ui.label("Open dialog shows");
                            let name = |e: &str| {
                                OPEN_FILTERS.iter().find(|f| f.0 == e).map_or("All chemical drawings", |f| f.1)
                            };
                            ComboBox::from_id_salt("open_filter")
                                .selected_text(name(&p.open_filter))
                                .show_ui(ui, |ui| {
                                    for (ext, label) in OPEN_FILTERS {
                                        ui.selectable_value(&mut p.open_filter, ext.to_string(), label);
                                    }
                                });
                            ui.end_row();
                            ui.label("Save new documents as");
                            let name = |e: &str| SAVE_FORMATS.iter().find(|f| f.0 == e).map_or(SAVE_FORMATS[0].1, |f| f.1);
                            ComboBox::from_id_salt("save_format")
                                .selected_text(name(&p.save_format))
                                .show_ui(ui, |ui| {
                                    for (ext, label) in SAVE_FORMATS {
                                        ui.selectable_value(&mut p.save_format, ext.to_string(), label);
                                    }
                                });
                            ui.end_row();
                        });
                        ui.checkbox(&mut p.prompt_comment, "Prompt for a document comment when saving");
                        ui.separator();
                        let mut on = p.autosave_minutes > 0;
                        ui.horizontal(|ui| {
                            ui.checkbox(&mut on, "Save recovery information every");
                            let mut m = p.autosave_minutes.max(1);
                            ui.add_enabled(on, DragValue::new(&mut m).range(1..=120));
                            ui.label("minutes");
                            p.autosave_minutes = if on { m } else { 0 };
                        });
                        ui.small("Unsaved drawings reopen automatically after a crash.");
                        ui.separator();
                        ui.checkbox(&mut p.copy_cdxml_text, "Copy CDXML as text")
                            .on_hover_text("Copy also offers the drawing's CDXML as plain text, for text editors. Office then may paste the XML instead of the drawing.");
                        crate::ole_ui::prefs_section(ui);
                    }
                    Page::Directories => {
                        ui.set_max_width(420.);
                        let app = app_dir().ok();
                        folder_row(ui, "Items (templates, nicknames, style sheets)", &mut p.items_dir, app.clone());
                        folder_row(ui, "ChemDraw Items folder (listed under File ▸ ChemDraw Items)", &mut p.chemdraw_items_dir, None);
                        folder_row(
                            ui,
                            "Recovery files",
                            &mut p.recovery_dir,
                            app.map(|a| a.join("recovery")),
                        );
                        folder_row(
                            ui,
                            "Documents (Open and Save start here)",
                            &mut p.documents_dir,
                            crate::docstyle::prefs().last_folder,
                        );
                        ui.small("Changes to the items folder apply to templates, nicknames and style sheets loaded from now on.");
                    }
                    Page::Nmr => {
                        Grid::new("prefs_nmr").num_columns(2).show(ui, |ui| {
                            ui.label("Spectrometer frequency");
                            ui.add(DragValue::new(&mut p.nmr_mhz).range(40..=1200).suffix(" MHz"));
                            ui.end_row();
                            ui.label("Solvent");
                            ComboBox::from_id_salt("nmr_solvent")
                                .selected_text(p.nmr_solvent.clone())
                                .show_ui(ui, |ui| {
                                    for s in SOLVENTS {
                                        ui.selectable_value(&mut p.nmr_solvent, s.to_string(), s);
                                    }
                                });
                            ui.end_row();
                        });
                        ui.small("Used in the NMR prediction window and its copied peak lists.");
                    }
                    Page::Monomers => {
                        let st = &mut self.monomer_manager.prefs;
                        if crate::monomer_manager::prefs_page(ui, &mut p.monomer_libraries, st) == crate::monomer_manager::PrefsAction::ClearDocuments {
                            forget_docs = true
                        }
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
        if doc_prefs.print_background != crate::docstyle::prefs().print_background {
            crate::docstyle::set_print_background(doc_prefs.print_background)
        }
        if p.monomer_libraries != get().monomer_libraries {
            // The drawing keeps the monomers it uses (verify-14).
            crate::monomer_libs::keep_used(&self.doc);
        }
        set(|old| *old = p);
        // Monomer Libraries (R14-4): a changed list or order rebuilds the
        // editor's library.
        if forget_docs {
            crate::monomer_libs::clear_documents();
            self.monomer_manager.invalidate();
        } else if crate::monomer_libs::settings() != libraries_before {
            crate::monomer_libs::reload();
            self.monomer_manager.invalidate();
        }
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
        // Undo is limited only by memory, as in the reference program (R5-1).
        assert_eq!(p.undo_depth, 0);
        assert!(p.toolbar_general);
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
