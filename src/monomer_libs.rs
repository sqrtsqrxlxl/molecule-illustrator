//! Monomer libraries (R14-4): which libraries the editor reads, in which
//! order, user libraries and the monomers a document carries.
//!
//! - **Settings** ([`LibrarySetting`], saved in `Prefs::monomer_libraries`,
//!   shown in Preferences ▸ Monomer Libraries): one row per library in
//!   lookup order (the first monomer with a symbol wins), each with an
//!   on/off switch. Bondpaper's built-in natural set, the files an installed
//!   ChemDraw keeps in its `Monomers` folder (read at run time, never
//!   copied) and the document library are always listed; library files the
//!   user added and user libraries can also be removed.
//! - **User libraries**: JSON files in the Pistoia shape of ChemDraw's own
//!   monomer files (an array of [`Entry`]). Fields Bondpaper does not know
//!   are kept, so a file reads back and writes out the same.
//! - **Document monomers**: a document whose residue labels use a monomer
//!   of a user library, an added file or another document carries the
//!   monomer's definition ([`carried`]; `Doc::monomers` in `.bond`, the private root
//!   attribute `BondpaperMonomers` in CDXML and CDX, where ChemDraw reads
//!   the residue's structure from the nickname node instead). Opening the
//!   document registers the definitions ([`register`]), so its residues
//!   keep their structure on a machine without that library. ChemDraw's own
//!   form for document monomers is not known yet (fixture 41b).
//!
//! Under `cfg(test)` the settings and the document library are per thread
//! (as `crate::monomers::global`) and ChemDraw's folder is not read.
use crate::{
    files::Result,
    model::Doc,
    monomers::{Library, Monomer, PolymerType, Role},
};
use serde::{Deserialize, Serialize};
use serde_json::Value;
use std::collections::HashMap;
use std::path::{Path, PathBuf};
use std::sync::Mutex;

// ------------------------------------------------------------ settings

/// Where a library comes from.
#[derive(Clone, Debug, PartialEq, Eq, Serialize, Deserialize)]
pub enum Source {
    /// Bondpaper's natural set (`Library::built_in`).
    BuiltIn,
    /// A file (by name) in the installed ChemDraw's `Monomers` folder.
    ChemDraw(String),
    /// A monomer file the user added (read only).
    File(PathBuf),
    /// A user library Bondpaper writes (Monomer Manager).
    User(PathBuf),
    /// The monomers carried by documents opened in this session.
    Document,
}
impl Source {
    pub fn kind(&self) -> &'static str {
        match self {
            Self::BuiltIn => "Built-in",
            Self::ChemDraw(_) => "ChemDraw (read only)",
            Self::File(_) => "File (read only)",
            Self::User(_) => "User",
            Self::Document => "Document",
        }
    }
    /// Rows the user may remove from the list.
    pub fn removable(&self) -> bool {
        matches!(self, Self::File(_) | Self::User(_))
    }
    pub fn path(&self) -> Option<PathBuf> {
        match self {
            Self::File(p) | Self::User(p) => Some(p.clone()),
            Self::ChemDraw(f) => chemdraw_files().into_iter().find(|x| &x.1 == f).map(|x| x.0),
            _ => None,
        }
    }
}

fn yes() -> bool {
    true
}

/// One row of Preferences ▸ Monomer Libraries.
#[derive(Clone, Debug, PartialEq, Eq, Serialize, Deserialize)]
pub struct LibrarySetting {
    pub name: String,
    pub source: Source,
    #[serde(default = "yes")]
    pub enabled: bool,
}
impl LibrarySetting {
    pub fn new(name: &str, source: Source) -> Self {
        Self { name: name.into(), source, enabled: true }
    }
}

#[cfg(test)]
thread_local! {
    static TEST_SETTINGS: std::cell::RefCell<Vec<LibrarySetting>> = const { std::cell::RefCell::new(Vec::new()) };
    static TEST_DOCS: std::cell::RefCell<Vec<Entry>> = const { std::cell::RefCell::new(Vec::new()) };
}
#[cfg(not(test))]
static DOCS: Mutex<Vec<Entry>> = Mutex::new(Vec::new());

fn saved() -> Vec<LibrarySetting> {
    #[cfg(test)]
    {
        TEST_SETTINGS.with(|s| s.borrow().clone())
    }
    #[cfg(not(test))]
    {
        crate::prefs::lookup(|p| p.monomer_libraries.clone())
    }
}

/// The installed ChemDraw's monomer files in ChemDraw's order (natural,
/// Pistoia, Signals, others, its user file last), as (path, file name).
/// None under `cfg(test)`.
pub fn chemdraw_files() -> Vec<(PathBuf, String)> {
    if cfg!(test) {
        return vec![];
    }
    let mut out = vec![];
    for d in crate::monomers::chemdraw_dirs() {
        let Ok(rd) = std::fs::read_dir(&d) else { continue };
        let mut files: Vec<PathBuf> = rd
            .flatten()
            .map(|e| e.path())
            .filter(|p| p.extension().is_some_and(|x| x.eq_ignore_ascii_case("json")))
            .collect();
        files.sort_by_key(|p| {
            let n = p.file_name().map(|n| n.to_string_lossy().to_lowercase()).unwrap_or_default();
            let rank = ["natural", "pistoia", "signals"].iter().position(|k| n.starts_with(k)).unwrap_or(if n.starts_with("user") { 4 } else { 3 });
            (rank, n)
        });
        for f in files {
            let name = f.file_name().map(|n| n.to_string_lossy().into_owned()).unwrap_or_default();
            out.push((f, name))
        }
    }
    out
}

/// The library list in use: the saved one with the rows that must always
/// be there added (built-in first, the installed ChemDraw files after the
/// last built-in or ChemDraw row, the document library last); a first run
/// also lists `monomers.json` as the user library (the file read since
/// R12-H1), so the default order is the one before R14-4.
pub fn settings() -> Vec<LibrarySetting> {
    let saved = saved();
    let first_run = saved.is_empty();
    let mut v: Vec<LibrarySetting> = saved.into_iter().filter(|s| !s.name.trim().is_empty()).collect();
    if !v.iter().any(|s| s.source == Source::BuiltIn) {
        v.insert(0, LibrarySetting::new("Bondpaper natural set", Source::BuiltIn));
    }
    for (_, name) in chemdraw_files() {
        let src = Source::ChemDraw(name.clone());
        if !v.iter().any(|s| s.source == src) {
            let at = v.iter().rposition(|s| matches!(s.source, Source::BuiltIn | Source::ChemDraw(_))).map_or(0, |k| k + 1);
            let n = unique_name(&v, &format!("ChemDraw {}", name.trim_end_matches(".json")));
            v.insert(at, LibrarySetting::new(&n, src));
        }
    }
    if first_run && !cfg!(test) {
        if let Some(p) = crate::monomers::user_file() {
            let n = unique_name(&v, "User");
            v.push(LibrarySetting::new(&n, Source::User(p)));
        }
    }
    if !v.iter().any(|s| s.source == Source::Document) {
        v.push(LibrarySetting::new("Document", Source::Document));
    }
    let mut seen: Vec<Source> = vec![];
    v.retain(|s| {
        let new = !seen.contains(&s.source);
        seen.push(s.source.clone());
        new
    });
    v
}

/// A row name no other row has (`name`, `name 2`, …).
pub fn unique_name(v: &[LibrarySetting], name: &str) -> String {
    let base = name.trim();
    let base = if base.is_empty() { "Library" } else { base };
    let taken = |n: &str| v.iter().any(|s| s.name.eq_ignore_ascii_case(n));
    if !taken(base) {
        return base.into();
    }
    (2..10_000).map(|k| format!("{base} {k}")).find(|n| !taken(n)).unwrap_or_else(|| base.into())
}

/// Saves the library list and makes the editor use it.
pub fn save_settings(v: Vec<LibrarySetting>) -> &'static Library {
    #[cfg(test)]
    TEST_SETTINGS.with(|s| *s.borrow_mut() = v);
    #[cfg(not(test))]
    crate::prefs::set(|p| p.monomer_libraries = v);
    reload()
}

/// Rebuilds the editor's library from the settings and document monomers.
pub fn reload() -> &'static Library {
    crate::monomers::install(compose())
}

/// The library the settings and the document monomers give.
pub fn compose() -> Library {
    compose_from(&settings(), &documents())
}

/// A library from the enabled rows of `settings`, in order, with `docs` as
/// the document library.
pub fn compose_from(settings: &[LibrarySetting], docs: &[Entry]) -> Library {
    let mut lib = Library::default();
    for s in settings.iter().filter(|s| s.enabled) {
        match &s.source {
            Source::BuiltIn => {
                let b = Library::built_in();
                lib.sources.push((s.name.clone(), b.monomers.len()));
                lib.monomers.extend(b.monomers);
            }
            Source::Document => {
                let mut n = 0;
                for e in docs {
                    match e.monomer(&s.name) {
                        Ok(Some(m)) => {
                            lib.monomers.push(m);
                            n += 1
                        }
                        Ok(None) => lib.not_loaded += 1,
                        Err(why) => lib.skipped.push(format!("{} {}: {why}", s.name, e.symbol)),
                    }
                }
                lib.sources.push((s.name.clone(), n));
            }
            src => match src.path() {
                Some(p) => load_cached(&mut lib, &p, &s.name),
                None => {
                    lib.skipped.push(format!("{}: file not found", s.name));
                    lib.sources.push((s.name.clone(), 0));
                }
            },
        }
    }
    lib
}

/// Loads a library file, reusing the monomers (with their built
/// structures) of an earlier load of the same unchanged file.
fn load_cached(lib: &mut Library, path: &Path, name: &str) {
    type Key = (PathBuf, String, u64, Option<std::time::SystemTime>);
    static CACHE: Mutex<Vec<(Key, Library)>> = Mutex::new(Vec::new());
    let meta = std::fs::metadata(path).ok();
    let key: Key = (path.to_path_buf(), name.to_string(), meta.as_ref().map_or(0, |m| m.len()), meta.as_ref().and_then(|m| m.modified().ok()));
    let hit = CACHE.lock().unwrap_or_else(|e| e.into_inner()).iter().find(|c| c.0 == key).map(|c| c.1.clone());
    let one = match hit {
        Some(l) => l,
        None => {
            let mut one = Library::default();
            match std::fs::read(path) {
                Ok(b) if b.len() <= 64 << 20 => {
                    one.load_json(&String::from_utf8_lossy(&b), name);
                }
                Ok(_) => {
                    one.skipped.push(format!("{name}: file too large"));
                    one.sources.push((name.into(), 0));
                }
                Err(e) => {
                    // A user library that was never saved is simply empty.
                    if e.kind() != std::io::ErrorKind::NotFound {
                        one.skipped.push(format!("{name}: {e}"));
                    }
                    one.sources.push((name.into(), 0));
                }
            }
            let mut c = CACHE.lock().unwrap_or_else(|e| e.into_inner());
            c.retain(|x| x.0 .0 != key.0 || x.0 .1 != key.1);
            if c.len() > 16 {
                c.remove(0);
            }
            c.push((key, one.clone()));
            one
        }
    };
    lib.monomers.extend(one.monomers);
    lib.skipped.extend(one.skipped);
    lib.not_loaded += one.not_loaded;
    lib.sources.extend(one.sources);
}

/// Folder of the user libraries made in Preferences.
pub fn user_dir() -> Option<PathBuf> {
    crate::prefs::app_dir().ok().map(|d| d.join("monomer libraries"))
}

/// A file name for a new user library called `name` in `dir`.
pub fn new_library_path(dir: &Path, name: &str) -> PathBuf {
    let stem: String = name.chars().map(|c| if c.is_alphanumeric() || " -_".contains(c) { c } else { '_' }).collect();
    let stem = stem.trim();
    let stem = if stem.is_empty() { "library" } else { stem };
    let mut p = dir.join(format!("{stem}.json"));
    let mut k = 2;
    while p.exists() {
        p = dir.join(format!("{stem} {k}.json"));
        k += 1;
    }
    p
}

// ------------------------------------------------------- JSON entries

/// One R-group of an entry (`rgroups` item).
#[derive(Clone, Debug, Default, PartialEq, Serialize, Deserialize)]
pub struct RGroup {
    #[serde(rename = "alternateId", default)]
    pub alternate_id: String,
    #[serde(default)]
    pub id: Value,
    #[serde(default)]
    pub label: String,
    #[serde(rename = "capGroupSMILES", default)]
    pub cap_smiles: String,
    #[serde(rename = "capGroupName", default)]
    pub cap_name: String,
    #[serde(flatten)]
    pub extra: serde_json::Map<String, Value>,
}

/// One monomer in the Pistoia JSON shape ChemDraw's monomer files use,
/// fields in the order of those files; fields Bondpaper does not know are
/// kept in `extra` (written after the known ones).
#[derive(Clone, Debug, Default, PartialEq, Serialize, Deserialize)]
pub struct Entry {
    #[serde(default, skip_serializing_if = "Value::is_null")]
    pub id: Value,
    #[serde(default)]
    pub name: String,
    #[serde(rename = "naturalAnalog", default)]
    pub natural: String,
    #[serde(rename = "polymerType", default)]
    pub polymer: String,
    #[serde(rename = "monomerType", default)]
    pub role: String,
    #[serde(rename = "createDate", default, skip_serializing_if = "String::is_empty")]
    pub created: String,
    #[serde(default, skip_serializing_if = "String::is_empty")]
    pub molfile: String,
    #[serde(default)]
    pub symbol: String,
    #[serde(default)]
    pub smiles: String,
    #[serde(default, skip_serializing_if = "String::is_empty")]
    pub author: String,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub version: Option<u64>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub deprecated: Option<bool>,
    #[serde(rename = "topologyType", default, skip_serializing_if = "Option::is_none")]
    pub topology: Option<String>,
    #[serde(rename = "stereoType", default, skip_serializing_if = "Option::is_none")]
    pub stereo: Option<String>,
    #[serde(default)]
    pub rgroups: Vec<RGroup>,
    #[serde(flatten)]
    pub extra: serde_json::Map<String, Value>,
}
impl Entry {
    pub fn kind(&self) -> Option<PolymerType> {
        PolymerType::parse(&self.polymer)
    }
    pub fn is_deprecated(&self) -> bool {
        self.deprecated == Some(true)
    }
    /// The entry as a library monomer (`None` when deprecated).
    pub fn monomer(&self, origin: &str) -> Result<Option<Monomer>> {
        let v = serde_json::to_value(self).map_err(|e| e.to_string())?;
        crate::monomers::parse_entry(&v, origin)
    }
    /// The same chemistry: polymer type, symbol, SMILES (as the library
    /// reads it) and caps.
    pub fn same_chemistry(&self, m: &Monomer) -> bool {
        // By structure, not SMILES text (R15-5: the same monomer written by
        // ChemDraw and by Bondpaper differs only in how its SMILES reads).
        matches!(self.monomer("?"), Ok(Some(x)) if crate::monomer_stereo::same_structure(&x, m))
    }
}

pub fn role_name(r: Role) -> &'static str {
    match r {
        Role::Backbone => "Backbone",
        Role::Branch => "Branch",
        Role::Unspecified => "Undefined",
    }
}

/// The name of a single-atom cap ("H", "OH", "NH2" …).
pub fn cap_name(cap: &str) -> String {
    match cap {
        "H" => "H".into(),
        "O" => "OH".into(),
        "S" => "SH".into(),
        "N" => "NH2".into(),
        "C" => "CH3".into(),
        e => e.into(),
    }
}

/// The cap SMILES ChemDraw's files write: `[*:1][H]`, `O[*:2]`.
pub fn cap_smiles(r: u8, cap: &str) -> String {
    if cap == "H" {
        format!("[*:{r}][H]")
    } else if matches!(cap, "B" | "C" | "N" | "O" | "P" | "S" | "F" | "Cl" | "Br" | "I") {
        format!("{cap}[*:{r}]")
    } else {
        format!("[{cap}][*:{r}]")
    }
}

/// The R-group list of a monomer's caps.
pub fn rgroups(caps: &[(u8, String)]) -> Vec<RGroup> {
    caps.iter()
        .map(|(r, cap)| RGroup {
            alternate_id: format!("R{r}-{}", cap_name(cap)),
            id: Value::from(0),
            label: format!("R{r}"),
            cap_smiles: cap_smiles(*r, cap),
            cap_name: cap_name(cap),
            extra: Default::default(),
        })
        .collect()
}

/// The JSON entry of a library monomer (what a document carries).
pub fn entry_of(m: &Monomer) -> Entry {
    Entry {
        name: m.name.clone(),
        natural: m.natural.clone(),
        polymer: m.polymer.name().into(),
        role: role_name(m.role).into(),
        symbol: m.symbol.clone(),
        smiles: m.smiles.clone(),
        rgroups: rgroups(&m.caps),
        ..Default::default()
    }
}

/// Reads a monomer file: a JSON array of entries (or `{"monomers": […]}`).
/// A missing or empty file is an empty library.
pub fn read_file(path: &Path) -> Result<Vec<Entry>> {
    let text = match std::fs::read(path) {
        Ok(b) if b.len() > 64 << 20 => return Err(format!("{}: file too large", path.display())),
        Ok(b) => String::from_utf8_lossy(&b).into_owned(),
        Err(e) if e.kind() == std::io::ErrorKind::NotFound => return Ok(vec![]),
        Err(e) => return Err(format!("{}: {e}", path.display())),
    };
    parse_entries(&text)
}

pub fn parse_entries(text: &str) -> Result<Vec<Entry>> {
    let text = text.trim_start_matches('\u{feff}');
    if text.trim().is_empty() {
        return Ok(vec![]);
    }
    let v: Value = serde_json::from_str(text).map_err(|e| format!("Not a monomer file: {e}"))?;
    let list = match v {
        Value::Array(a) => a,
        Value::Object(mut o) => match o.remove("monomers") {
            Some(Value::Array(a)) => a,
            _ => return Err("Not a monomer file: no monomer list".into()),
        },
        _ => return Err("Not a monomer file".into()),
    };
    list.into_iter().map(|e| serde_json::from_value(e).map_err(|e| format!("Not a monomer entry: {e}"))).collect()
}

/// The text of a monomer file: entries as a pretty-printed JSON array (two
/// spaces, as ChemDraw's files).
pub fn file_text(entries: &[Entry]) -> Result<String> {
    serde_json::to_string_pretty(entries).map_err(|e| e.to_string())
}

/// Writes a user library.
pub fn write_file(path: &Path, entries: &[Entry]) -> Result<()> {
    if let Some(dir) = path.parent() {
        std::fs::create_dir_all(dir).map_err(|e| e.to_string())?;
    }
    crate::atomic_save(path, file_text(entries)?.as_bytes())
}

// ------------------------------------------------- document monomers

/// The document monomers registered in this session.
pub fn documents() -> Vec<Entry> {
    #[cfg(test)]
    {
        TEST_DOCS.with(|d| d.borrow().clone())
    }
    #[cfg(not(test))]
    {
        DOCS.lock().unwrap_or_else(|e| e.into_inner()).clone()
    }
}

fn set_documents(v: Vec<Entry>) {
    #[cfg(test)]
    TEST_DOCS.with(|d| *d.borrow_mut() = v);
    #[cfg(not(test))]
    {
        *DOCS.lock().unwrap_or_else(|e| e.into_inner()) = v;
    }
}

/// Keeps the user and file monomers drawing `d` uses in this session's
/// document library, before the library list changes (a library switched
/// off or removed, a monomer deprecated). The drawing keeps its meaning
/// and its next save still carries the definitions (verify-14: a drawing
/// made with a user library and saved after that library was switched off
/// lost them, and its residues read as unknown). The document library
/// comes last, so while the library is on its own definition is used.
pub fn keep_used(d: &Doc) {
    let used = carried(d);
    if used.is_empty() {
        return;
    }
    let mut docs = documents();
    let before = docs.len();
    for e in used {
        if !docs.iter().any(|x| x.polymer == e.polymer && x.symbol == e.symbol) {
            docs.push(e)
        }
    }
    if docs.len() != before {
        set_documents(docs);
    }
}

/// After the editor's library changed from `before`: keeps in this
/// session's document library every user or file monomer that a label of
/// `docs` stood for in `before` and stands for nothing now (review 14:
/// [`keep_used`] covers only the drawing Preferences or the Monomer Manager
/// was opened from, so switching a user library off emptied the residues of
/// the other open drawings and of the undo history, and their saves lost the
/// definitions). True when the library was rebuilt.
pub fn keep_lost(docs: &[&Doc], before: &'static Library) -> bool {
    let now = crate::monomers::global();
    if std::ptr::eq(now, before) {
        return false;
    }
    // Built-in and installed ChemDraw monomers are never carried; document
    // monomers gone from the library were forgotten on purpose.
    let fixed: Vec<String> = settings()
        .into_iter()
        .filter(|s| matches!(s.source, Source::BuiltIn | Source::ChemDraw(_) | Source::Document))
        .map(|s| s.name)
        .collect();
    let mut docs_lib = documents();
    let n = docs_lib.len();
    let mut seen: std::collections::HashSet<&str> = Default::default();
    for d in docs {
        for a in &d.atoms {
            let label = a.e.as_str();
            if label.len() < 2 || !seen.insert(label) || crate::residue_lib::monomer_of(label).is_some() {
                continue;
            }
            let Some(m) = crate::residue_lib::monomer_in(label, before) else { continue };
            if fixed.contains(&m.origin) {
                continue;
            }
            let e = entry_of(m);
            if !docs_lib.iter().any(|x| x.polymer == e.polymer && x.symbol == e.symbol) {
                docs_lib.push(e)
            }
        }
    }
    if docs_lib.len() == n {
        return false;
    }
    set_documents(docs_lib);
    reload();
    true
}

/// Forgets the document monomers of this session (Preferences).
pub fn clear_documents() {
    set_documents(vec![]);
    reload();
}

/// Registers the monomers a document carries. Entries the editor's library
/// already has with the same chemistry change nothing; the others join the
/// document library and the library is rebuilt. Returns one note per
/// monomer whose symbol the library already uses for another structure and
/// that [`rename_conflicts`] could not give a symbol of its own (the
/// library's definition is then used, as it comes first, and the note says
/// so).
pub fn register(entries: &[Entry]) -> Vec<String> {
    if entries.is_empty() {
        return vec![];
    }
    let lib = crate::monomers::global();
    let mut docs = documents();
    let mut changed = false;
    let mut notes = vec![];
    for e in entries.iter().take(1000) {
        let Some(kind) = e.kind() else { continue };
        if let Some(m) = lib.find(kind, e.symbol.trim()) {
            if !e.same_chemistry(m) {
                notes.push(format!("The document's monomer {} differs from the one in {}; that one is used", e.symbol, m.origin));
            }
            continue;
        }
        if !matches!(e.monomer("document"), Ok(Some(_))) {
            continue;
        }
        if docs.iter().any(|d| d.polymer == e.polymer && d.symbol == e.symbol) {
            continue;
        }
        docs.push(e.clone());
        changed = true;
    }
    if changed {
        set_documents(docs);
        reload();
    }
    NOTES.with(|n| {
        let mut n = n.borrow_mut();
        for s in &notes {
            if !n.contains(s) && n.len() < 20 {
                n.push(s.clone())
            }
        }
    });
    notes
}

thread_local! {
    /// Notes of `register` not yet shown (R14 wave 2: the open and paste
    /// paths show them in the status line).
    static NOTES: std::cell::RefCell<Vec<String>> = const { std::cell::RefCell::new(Vec::new()) };
}

/// Takes the notes `register` left since the last call.
pub fn take_notes() -> Vec<String> {
    NOTES.with(|n| std::mem::take(&mut *n.borrow_mut()))
}

/// `status` followed by the notes `register` left (" · " between them).
pub fn with_notes(status: String) -> String {
    let notes = take_notes();
    if notes.is_empty() {
        status
    } else {
        format!("{status} · {}", notes.join(" · "))
    }
}

/// The definitions `d` carries: every monomer its labels use that comes
/// from a user library, an added library file or another document, in
/// drawing order. Bondpaper's built-in set and ChemDraw's installed
/// libraries are not carried (ChemDraw has them, and an unchanged ChemDraw
/// document gets nothing new). Entries the document was opened with are
/// kept as they were, also for labels the current library cannot read.
pub fn carried(d: &Doc) -> Vec<Entry> {
    let mut out: Vec<Entry> = vec![];
    if !d.atoms.iter().any(|a| a.e.len() >= 2) {
        return out;
    }
    let custom: Vec<String> = settings()
        .into_iter()
        .filter(|s| matches!(s.source, Source::User(_) | Source::File(_) | Source::Document))
        .map(|s| s.name)
        .collect();
    // Each carried entry's label once (review 14: looked up again for every
    // label, a document carrying 1000 monomers with 1000 other labels took
    // 4.6 s to save, and as long at each crash-recovery snapshot).
    let mut by_label: HashMap<String, &Entry> = HashMap::new();
    for e in &d.monomers {
        if let Some(l) = entry_label(e) {
            by_label.entry(l).or_insert(e);
        }
    }
    let mut seen: std::collections::HashSet<&str> = Default::default();
    for a in &d.atoms {
        let label = a.e.as_str();
        if label.len() < 2 || seen.contains(label) || crate::model::element(label).is_some() {
            continue;
        }
        seen.insert(label);
        let kept = by_label.get(label).copied();
        match crate::residue_lib::monomer_of(label) {
            Some(m) if custom.contains(&m.origin) => {
                let e = match kept {
                    Some(k) if k.same_chemistry(m) => k.clone(),
                    _ => entry_of(m),
                };
                if !out.iter().any(|x| x.polymer == e.polymer && x.symbol == e.symbol) {
                    out.push(e)
                }
            }
            Some(_) => {}
            None => {
                if let Some(k) = kept {
                    if !out.iter().any(|x| x.polymer == k.polymer && x.symbol == k.symbol) {
                        out.push(k.clone())
                    }
                }
            }
        }
    }
    out
}

/// The residue label an entry's monomer is drawn with.
pub fn entry_label(e: &Entry) -> Option<String> {
    let m = e.monomer("?").ok()??;
    crate::residue_lib::label_of(&m, crate::monomers::global())
}

/// Root attribute name of the carried definitions in CDXML and CDX.
pub const ROOT_ATTR: &str = "BondpaperMonomers";

/// ` BondpaperMonomers="…"` for the CDXML root, or nothing: since R15-2
/// only the carried monomers no residue node carries in ChemDraw's own
/// form (`crate::monomer_form::residue_node`, peptide monomers): nucleotide
/// and CHEM monomers, whose ChemDraw form is not known yet, and monomers
/// the drawing does not use as residues.
///
/// R16-1: also without the monomers `on_nodes` (polymer type, symbol)
/// that the written fragments carry on their monomer nodes (every chain
/// written in ChemDraw 23's monomer-node form, nucleotide parts
/// included), so a fresh file has the attribute only for chains kept in
/// the text-label form. The attribute is still read.
pub fn root_attr_except(d: &Doc, on_nodes: &[(PolymerType, String)]) -> String {
    let e: Vec<Entry> = carried(d)
        .into_iter()
        .filter(|e| !crate::monomer_form::written_on_node(d, e) && !e.kind().is_some_and(|k| on_nodes.iter().any(|(p, s)| *p == k && *s == e.symbol)))
        .collect();
    if e.is_empty() {
        return String::new();
    }
    match serde_json::to_string(&e) {
        Ok(json) => format!(r#" {ROOT_ATTR}="{}""#, crate::files::escape(&json)),
        Err(_) => String::new(),
    }
}

/// Reads the carried definitions of a CDXML root into `d` and registers
/// them (before any node is read, so residue labels resolve). Returns the
/// residue labels to rename once the nodes are read ([`relabel`]).
pub fn read_root(root: roxmltree::Node, d: &mut Doc) -> Vec<(String, String)> {
    let Some(v) = root.attribute(ROOT_ATTR) else { return vec![] };
    let Ok(list) = parse_entries(v) else { return vec![] };
    d.monomers = list.into_iter().take(1000).collect();
    let renames = rename_conflicts(&mut d.monomers);
    register(&d.monomers);
    renames
}

/// Registers the monomers a `.bond` document carries, renaming those that
/// clash with another document's monomer first ([`rename_conflicts`]).
pub fn register_doc(d: &mut Doc) {
    let renames = rename_conflicts(&mut d.monomers);
    register(&d.monomers);
    relabel(d, &renames);
}

/// Gives residues the labels [`read_root`] or [`rename_conflicts`] renamed
/// (CDXML and CDX: after the nodes are read).
pub fn relabel(d: &mut Doc, renames: &[(String, String)]) {
    if renames.is_empty() {
        return;
    }
    for a in &mut d.atoms {
        if let Some((_, new)) = renames.iter().find(|(old, _)| *old == a.e) {
            a.e = new.clone()
        }
    }
}

/// Carried monomers whose symbol another document opened in this session
/// already gave to a different structure get a free symbol of their own
/// (`Lys1` → `Lys2`), so each document keeps its chemistry (review 14: Merge
/// Side Chains names its monomers `Lys1`, `Lys2` … in every session, so two
/// documents made on different days both had a `Lys1`; the second one
/// opened read as the first one's structure, and saving it replaced its
/// definition for good). Since R15-5 a clash with a monomer of an installed
/// or user library is renamed the same way (`K` → `K2`), with a note naming
/// that library: the document keeps the molecule it was saved with instead
/// of silently taking the library's structure (ChemDraw's own rule is not
/// known yet; this one never changes a molecule). Returns (old label, new
/// label) pairs for the residues.
pub fn rename_conflicts(entries: &mut [Entry]) -> Vec<(String, String)> {
    let lib = crate::monomers::global();
    let doc_rows: Vec<String> = settings().into_iter().filter(|s| s.source == Source::Document).map(|s| s.name).collect();
    let mut out = vec![];
    for k in 0..entries.len().min(1000) {
        let Some(kind) = entries[k].kind() else { continue };
        let symbol = entries[k].symbol.trim().to_string();
        let Some(m) = lib.find(kind, &symbol) else { continue };
        if entries[k].same_chemistry(m) {
            continue;
        }
        let other = if doc_rows.contains(&m.origin) { format!("another document's {symbol}") } else { format!("the {symbol} of the {} library", m.origin) };
        let Some(old_label) = entry_label(&entries[k]) else { continue };
        let base = symbol.trim_end_matches(|c: char| c.is_ascii_digit());
        let base = if base.is_empty() { symbol.as_str() } else { base };
        // A one-letter symbol plus a number reads as a formula (`K2`): the
        // residue label then gives the name (`Lys2`).
        let from_label: String = old_label.chars().filter(|c| c.is_ascii_alphanumeric()).collect();
        let from_label = from_label.trim_end_matches(|c: char| c.is_ascii_digit()).to_string();
        let names = (2..1000).map(|n| format!("{base}{n}")).chain((2..1000).map(|n| format!("{from_label}{n}")).filter(|_| !from_label.is_empty() && from_label != base));
        // Peptide residues are drawn with their symbol, so only a symbol a
        // label can be is tried (cheap; `entry_label` below builds).
        let peptide = kind == crate::monomers::PolymerType::Peptide;
        for cand in names.filter(|c| !peptide || crate::residue_lib::usable_symbol(c)) {
            if cand.len() > 12 || entries.iter().any(|e| e.symbol == cand) {
                continue;
            }
            let mut e = entries[k].clone();
            e.symbol = cand.clone();
            let Some(new_label) = entry_label(&e) else { continue };
            // The same document opened again: the symbol it got then.
            let again = lib.find(kind, &cand).is_some_and(|x| doc_rows.contains(&x.origin) && e.same_chemistry(x));
            let free = lib.find(kind, &cand).is_none()
                && crate::nicknames::nickname(&cand).is_none()
                && crate::model::element(&cand).is_none()
                && crate::residue_lib::monomer_of(&new_label).is_none();
            if new_label != cand || !(again || free) {
                continue;
            }
            NOTES.with(|n| {
                let mut n = n.borrow_mut();
                let note = format!("The document's monomer {symbol} differs from {other}; it is {cand} here");
                if n.len() < 20 && !n.contains(&note) {
                    n.push(note)
                }
            });
            entries[k] = e;
            out.push((old_label, new_label));
            break;
        }
    }
    out
}

/// Fills `Doc::monomers` for a `.bond` file.
pub fn for_bond(d: &Doc) -> Option<Doc> {
    let e = carried(d);
    if e == d.monomers {
        return None;
    }
    let mut out = d.clone();
    out.monomers = e;
    Some(out)
}

/// Monomers per library row, for the Preferences list.
pub fn counts(lib: &Library) -> HashMap<String, usize> {
    lib.sources.iter().cloned().collect()
}

/// Every entry of a user library file with its index, for the Monomer
/// Manager (deprecated ones included).
pub fn user_entries(path: &Path) -> Vec<Entry> {
    read_file(path).unwrap_or_default()
}

#[cfg(test)]
pub fn set_test_settings(v: Vec<LibrarySetting>) {
    TEST_SETTINGS.with(|s| *s.borrow_mut() = v);
}
#[cfg(test)]
pub fn reset_test_state() {
    TEST_SETTINGS.with(|s| s.borrow_mut().clear());
    TEST_DOCS.with(|s| s.borrow_mut().clear());
    reload();
}
