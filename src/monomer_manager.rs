//! Monomer Manager (R14-4): browse every monomer of the libraries in use,
//! make new monomers from a drawn structure, edit them (a new version of
//! the entry) and deprecate or activate them. Monomers are written to a
//! user library (`crate::monomer_libs`), a Pistoia-shaped JSON file.
//!
//! A new monomer's attachment points come from the selected structure:
//! atoms labeled `R1`, `R2` … (the number is the point), `*` atoms and
//! atoms marked with the attachment-point symbol (numbered after the
//! labeled ones, in drawing order). Each point's cap is the atom that
//! leaves when the point is linked: OH on a carbonyl carbon, H elsewhere,
//! changeable in the window.
//!
//! Also Preferences ▸ Monomer Libraries ([`prefs_page`]).
use crate::{
    editor::Editor,
    files::Result,
    model::Doc,
    monomer_libs::{self as libs, Entry, LibrarySetting, Source},
    monomers::{Monomer, PolymerType, Role},
};
use std::path::PathBuf;

// ------------------------------------------------- structure → monomer

/// A selected structure with its attachment points.
#[derive(Clone, Debug, Default)]
pub struct Captured {
    /// The structure; each point is an atom of its own (its cap).
    pub doc: Doc,
    /// (R number, cap atom, attachment atom), by R number.
    pub points: Vec<(u8, usize, usize)>,
}

fn r_number(label: &str) -> Option<u8> {
    let d = label.strip_prefix('R')?;
    if d.is_empty() || !d.chars().all(|c| c.is_ascii_digit()) {
        return None;
    }
    d.parse().ok().filter(|n| (1..=32).contains(n))
}

/// The atoms `ids` of `d` with their attachment points (see the module
/// notes). An error names what is missing.
pub fn capture(d: &Doc, ids: &[usize]) -> Result<Captured> {
    let mut ids: Vec<usize> = ids.iter().copied().filter(|&i| i < d.atoms.len()).collect();
    ids.sort_unstable();
    ids.dedup();
    if ids.is_empty() {
        return Err("Select the monomer's structure, with its attachment points as R1, R2 … labels".into());
    }
    if ids.len() > 400 {
        return Err("A monomer has at most 400 atoms".into());
    }
    let sub = crate::attach::with_point_stars(d, &ids);
    let neighbours = |i: usize| -> Vec<usize> { sub.bonds.iter().filter(|b| b.0 == i || b.1 == i).map(|b| b.0 + b.1 - i).collect() };
    let mut numbered: Vec<(u8, usize)> = vec![];
    let mut unnumbered: Vec<usize> = vec![];
    for (i, a) in sub.atoms.iter().enumerate() {
        if let Some(r) = r_number(&a.e) {
            numbered.push((r, i))
        } else if a.e == "*" {
            match u8::try_from(a.map).ok().filter(|r| (1..=32).contains(r)) {
                Some(r) => numbered.push((r, i)),
                None => unnumbered.push(i),
            }
        }
    }
    for i in unnumbered {
        let Some(r) = (1..=32u8).find(|r| !numbered.iter().any(|x| x.0 == *r)) else {
            return Err("A monomer has at most 32 attachment points".into());
        };
        numbered.push((r, i))
    }
    numbered.sort_unstable();
    if numbered.is_empty() {
        return Err("Mark the attachment points: label them R1, R2 … or add attachment-point symbols".into());
    }
    if let Some(w) = numbered.windows(2).find(|w| w[0].0 == w[1].0) {
        return Err(format!("R{} is used twice", w[0].0));
    }
    let mut points = vec![];
    for &(r, i) in &numbered {
        let nb = neighbours(i);
        let [a] = nb[..] else {
            return Err(format!("R{r} must be bonded to exactly one atom"));
        };
        if numbered.iter().any(|x| x.1 == a) {
            return Err(format!("R{r} is bonded to another attachment point"));
        }
        if sub.bonds.iter().any(|b| (b.0 == i || b.1 == i) && b.2 != 1) {
            return Err(format!("R{r} must be joined by a single bond"));
        }
        points.push((r, i, a));
    }
    if sub.atoms.len() <= points.len() {
        return Err("Select the atoms of the monomer, not only its attachment points".into());
    }
    Ok(Captured { doc: sub, points })
}

impl Captured {
    /// The usual cap of each point: OH on a carbonyl carbon, H elsewhere.
    pub fn default_caps(&self) -> Vec<(u8, String)> {
        let d = &self.doc;
        self.points
            .iter()
            .map(|&(r, _, a)| {
                let carbonyl = d.atoms[a].e == "C"
                    && d.bonds.iter().any(|b| (b.0 == a || b.1 == a) && b.2 == 2 && d.atoms[b.0 + b.1 - a].e == "O");
                (r, if carbonyl { "O".to_string() } else { "H".to_string() })
            })
            .collect()
    }
    /// The monomer SMILES with each cap atom carrying its R number
    /// (`[H:1]`, `[OH:2]`), the form of ChemDraw's monomer files.
    pub fn smiles(&self, caps: &[(u8, String)]) -> Result<String> {
        let mut d = self.doc.clone();
        for a in &mut d.atoms {
            a.map = 0
        }
        for &(r, i, _) in &self.points {
            let cap = caps.iter().find(|c| c.0 == r).map_or("H", |c| c.1.as_str());
            if crate::model::element(cap).is_none() {
                return Err(format!("R{r}: {cap} is not an element"));
            }
            let a = &mut d.atoms[i];
            a.relabel(cap);
            a.e = cap.into();
            a.map = r as u16;
            a.q = 0;
            a.fixed_h = None;
            a.isotope = 0;
        }
        stereo_smiles(&crate::labels::expanded(&d))
    }
}

/// `d` with a methyl added on each terminal OH, SH or SeH of a P, As, S or
/// Se that carries a stereo bond (its acid read as an ester; the atoms of
/// `d` keep their indices). `None` when there is none.
fn acid_as_ester(d: &Doc) -> Option<Doc> {
    let wedge = |k: u8| matches!(k, 4 | 5 | 15 | 16);
    let degree = |j: usize| d.bonds.iter().filter(|b| b.0 == j || b.1 == j).count();
    let v = d.valences();
    let mut e = d.clone();
    let mut any = false;
    for i in 0..d.atoms.len() {
        if !matches!(d.atoms[i].e.as_str(), "P" | "As" | "S" | "Se") || !d.bonds.iter().any(|b| b.0 == i && wedge(b.2)) {
            continue;
        }
        for b in d.bonds.iter().filter(|b| (b.0 == i || b.1 == i) && (b.2 == 1 || wedge(b.2))) {
            let j = b.0 + b.1 - i;
            if matches!(d.atoms[j].e.as_str(), "O" | "S" | "Se") && d.atoms[j].q == 0 && degree(j) == 1 && d.hydrogens(j, v[j]) > 0 {
                let c = e.add(d.atoms[j].p + (d.atoms[j].p - d.atoms[i].p), "C");
                e.link(j, c, 1);
                any = true;
            }
        }
    }
    any.then_some(e)
}

/// SMILES of `d` with its wedged stereocentres as `@`/`@@` (verify-14: the
/// SMILES writer refuses wedge bonds, so a monomer drawn with its
/// configuration could not be made at all). The structure is written
/// without the wedges, and each centre whose configuration the drawing
/// defines gets the mark of its drawn parity for the neighbour order the
/// SMILES lists (`Doc::plain_smiles`). Since R20-S that is every centre the
/// InChI records (`inchi::defined_centres`), not only those with an R/S:
/// ring cis/trans (trans-1,4-dimethylcyclohexane, inositols), pseudo-
/// asymmetric r/s, sulfoxides and phosphorus centres, CHD centres. Since
/// R15-5 the drawn geometry of its double bonds is written too, as `/` `\`
/// marks (`monomer_stereo::double_bond_marks`).
pub fn stereo_smiles(d: &Doc) -> Result<String> {
    let wedge = |k: u8| matches!(k, 4 | 5 | 15 | 16);
    let wedged = d.bonds.iter().any(|b| wedge(b.2));
    let st = if wedged || d.bonds.iter().any(|b| b.2 == 2) { d.stereo() } else { Default::default() };
    if !wedged && st.bonds.is_empty() {
        return d.smiles();
    }
    // CIP-labelled centres keep a tag so the double-bond marks can check
    // they still read the same.
    let centres: Vec<(usize, char)> = if wedged { st.centres.iter().filter_map(|&(i, c)| c.map(|c| (i, c))).collect() } else { vec![] };
    let mut marked = vec![false; d.atoms.len()];
    if wedged {
        for &(i, _) in &centres {
            marked[i] = true
        }
        for i in crate::inchi::defined_centres(d) {
            if let Some(m) = marked.get_mut(i) {
                *m = true
            }
        }
        // Review-22: a wedged free acid P(=O)OH, S(=O)OH whose configuration
        // has no R/S (a ring's cis/trans, `C[C@H]1CC[P@](=O)(O)CC1`, r/s
        // for ChemScript) is no InChI centre either (one mobile-H group), so
        // it and its ring partner lost their marks. Read as its methyl
        // ester, which the InChI records, the drawing gives those centres.
        if let Some(e) = acid_as_ester(d) {
            for i in crate::inchi::defined_centres(&e) {
                if let Some(m) = marked.get_mut(i) {
                    *m = true
                }
            }
        }
    }
    let mut flat = d.clone();
    for b in &mut flat.bonds {
        if wedge(b.2) {
            b.2 = 1
        }
    }
    // Atom ids: the atom's own map number when no other atom has it, else
    // a tag of ours (removed at the end).
    let max_map = d.atoms.iter().map(|a| a.map).max().unwrap_or(0);
    let first_tag = max_map.max(899) as u32 + 1;
    if first_tag + d.atoms.len() as u32 >= u16::MAX as u32 {
        return Err("Too many atom maps for a monomer SMILES".into());
    }
    let mut id = vec![0u16; d.atoms.len()];
    let mut ours: Vec<u16> = vec![];
    let mut give = |i: usize, id: &mut Vec<u16>| {
        if id[i] != 0 {
            return;
        }
        let m = d.atoms[i].map;
        if m != 0 && d.atoms.iter().filter(|a| a.map == m).count() == 1 {
            id[i] = m
        } else if m == 0 {
            let t = (first_tag + ours.len() as u32) as u16;
            ours.push(t);
            id[i] = t
        }
    };
    if !st.bonds.is_empty() {
        for &(i, _) in &centres {
            give(i, &mut id)
        }
    }
    for &(k, _) in &st.bonds {
        let Some(&crate::model::Bond(a, b, _)) = flat.bonds.get(k) else { continue };
        for e in [a, b] {
            give(e, &mut id);
            for x in &flat.bonds {
                if (x.0 == e || x.1 == e) && x.2 != 2 {
                    give(x.0 + x.1 - e, &mut id)
                }
            }
        }
    }
    for (i, a) in flat.atoms.iter_mut().enumerate() {
        if id[i] != 0 {
            a.map = id[i]
        }
    }
    let mut s = if crate::labels::has_custom(&flat) || !flat.arrows.is_empty() {
        flat.smiles()?
    } else {
        let mark = |i: usize, order: &[Option<usize>]| if marked[i] { crate::inchi::handedness(d, i, order) } else { None };
        flat.plain_smiles(Some(&mark))?
    };
    if !st.bonds.is_empty() {
        let kept: Vec<(u16, char)> = centres.iter().filter(|c| id[c.0] != 0).map(|&(i, c)| (id[i], c)).collect();
        s = crate::monomer_stereo::double_bond_marks(s, &flat, &id, &kept, &st.bonds);
    }
    for t in ours {
        s = s.replace(&format!(":{t}]"), "]");
    }
    Ok(s)
}

/// The fields of the New / Edit form.
#[derive(Clone, Debug)]
pub struct Draft {
    pub symbol: String,
    pub name: String,
    pub natural: String,
    pub polymer: PolymerType,
    pub role: Role,
    pub author: String,
    pub smiles: String,
    pub caps: Vec<(u8, String)>,
}
impl Default for Draft {
    fn default() -> Self {
        Draft {
            symbol: String::new(),
            name: String::new(),
            natural: "X".into(),
            polymer: PolymerType::Peptide,
            role: Role::Backbone,
            author: String::new(),
            smiles: String::new(),
            caps: vec![],
        }
    }
}
impl Draft {
    /// A draft from a captured structure with the usual caps.
    pub fn from_captured(c: &Captured) -> Result<Self> {
        let caps = c.default_caps();
        let smiles = c.smiles(&caps)?;
        let polymer = PolymerType::Peptide;
        let role = if c.points.len() == 1 { Role::Branch } else { Role::Backbone };
        Ok(Draft { smiles, caps, polymer, role, ..Default::default() })
    }
    /// A draft of an existing monomer (Edit, Copy to user library).
    pub fn of_entry(e: &Entry) -> Self {
        let m = e.monomer("?").ok().flatten();
        Draft {
            symbol: e.symbol.clone(),
            name: e.name.clone(),
            natural: e.natural.clone(),
            polymer: e.kind().unwrap_or(PolymerType::Peptide),
            role: match e.role.as_str() {
                "Backbone" => Role::Backbone,
                "Branch" => Role::Branch,
                _ => Role::Unspecified,
            },
            author: e.author.clone(),
            smiles: e.smiles.clone(),
            caps: m.map(|m| m.caps).unwrap_or_default(),
        }
    }
    /// The checked monomer the draft describes.
    pub fn monomer(&self) -> Result<Monomer> {
        let e = self.entry(None, 1)?;
        let m = e.monomer("draft")?.ok_or("The monomer is deprecated")?;
        m.build()?;
        Ok(m)
    }
    /// The library entry: a new one with id `id`, or the next version of
    /// `old` (its id, creation date and unknown fields kept).
    pub fn entry(&self, old: Option<&Entry>, id: u64) -> Result<Entry> {
        let symbol = self.symbol.trim();
        if symbol.is_empty() {
            return Err("Give the monomer a symbol".into());
        }
        if symbol.len() > 64 || symbol.contains(|c: char| "[]{}().|$\"',".contains(c) || c.is_whitespace()) {
            return Err("A symbol has no spaces, brackets, dots, commas, quotes, | or $".into());
        }
        if self.polymer == PolymerType::Blob {
            return Err("BLOB monomers have no structure".into());
        }
        if self.caps.is_empty() {
            return Err("The monomer has no attachment points".into());
        }
        let natural = self.natural.trim();
        if natural.chars().count() > 1 || !natural.chars().all(|c| c.is_ascii_alphabetic()) {
            return Err("The natural analog is one letter (X when there is none)".into());
        }
        let mut e = match old {
            Some(o) => {
                let mut e = o.clone();
                e.version = Some(o.version.unwrap_or(1) + 1);
                e
            }
            None => Entry { id: serde_json::Value::from(id), created: now(), ..Default::default() },
        };
        e.symbol = symbol.into();
        e.name = if self.name.trim().is_empty() { symbol.into() } else { self.name.trim().into() };
        e.natural = natural.to_ascii_uppercase();
        e.polymer = self.polymer.name().into();
        e.role = libs::role_name(self.role).into();
        e.author = self.author.trim().into();
        e.smiles = self.smiles.trim().into();
        e.rgroups = libs::rgroups(&self.caps);
        let m = e.monomer("draft")?.ok_or("The monomer is deprecated")?;
        let built = m.build()?;
        e.molfile = molfile(built);
        Ok(e)
    }
}

/// A V2000 molfile of a built monomer with each cap as an R# atom, as the
/// installed libraries write it (empty when it cannot be written).
fn molfile(b: &crate::monomers::Built) -> String {
    let mut d = b.doc.clone();
    for &(r, cap, _) in &b.attach {
        d.atoms[cap].e = format!("R{r}");
        d.atoms[cap].fixed_h = None;
    }
    let s = d.to_mol().unwrap_or_default();
    if s.contains("$MDL") {
        return String::new();
    }
    // A leading blank line, as ChemDraw's entries.
    if s.starts_with('\n') {
        s
    } else {
        format!("\n{}", s.split_once('\n').map_or(s.as_str(), |x| x.1))
    }
}

/// A creation date in the style of the installed files (UTC).
fn now() -> String {
    let secs = std::time::SystemTime::now().duration_since(std::time::UNIX_EPOCH).map_or(0, |d| d.as_secs()) as i64;
    let days = secs.div_euclid(86_400);
    let rem = secs.rem_euclid(86_400);
    // Civil date from days since 1970-01-01 (Howard Hinnant's method).
    let z = days + 719_468;
    let era = z.div_euclid(146_097);
    let doe = z - era * 146_097;
    let yoe = (doe - doe / 1460 + doe / 36_524 - doe / 146_096) / 365;
    let doy = doe - (365 * yoe + yoe / 4 - yoe / 100);
    let mp = (5 * doy + 2) / 153;
    let day = doy - (153 * mp + 2) / 5 + 1;
    let month = if mp < 10 { mp + 3 } else { mp - 9 };
    let year = yoe + era * 400 + i64::from(month <= 2);
    let weekday = ["Thu", "Fri", "Sat", "Sun", "Mon", "Tue", "Wed"][days.rem_euclid(7) as usize];
    let mon = ["Jan", "Feb", "Mar", "Apr", "May", "Jun", "Jul", "Aug", "Sep", "Oct", "Nov", "Dec"][(month - 1) as usize];
    format!("{weekday} {mon} {day:02} {:02}:{:02}:{:02} UTC {year}", rem / 3600, rem / 60 % 60, rem % 60)
}

// ------------------------------------------------------ library edits

fn next_id(entries: &[Entry]) -> u64 {
    entries.iter().filter_map(|e| e.id.as_u64()).max().unwrap_or(0) + 1
}

/// Adds a new monomer to the user library at `path`. Refused when the
/// library already has an active monomer of that type and symbol.
pub fn add(path: &std::path::Path, draft: &Draft) -> Result<Entry> {
    let mut list = libs::read_file(path)?;
    let e = draft.entry(None, next_id(&list))?;
    if list.iter().any(|x| !x.is_deprecated() && x.polymer == e.polymer && x.symbol == e.symbol) {
        return Err(format!("{} is already in this library: edit it instead", e.symbol));
    }
    list.push(e.clone());
    libs::write_file(path, &list)?;
    Ok(e)
}

/// Replaces the entry of that type and symbol in `path` by the next
/// version of it built from `draft` (the symbol may change).
pub fn new_version(path: &std::path::Path, polymer: &str, symbol: &str, draft: &Draft) -> Result<Entry> {
    let mut list = libs::read_file(path)?;
    let k = list.iter().position(|x| x.polymer == polymer && x.symbol == symbol).ok_or_else(|| format!("{symbol} is not in this library"))?;
    let e = draft.entry(Some(&list[k]), 0)?;
    if list.iter().enumerate().any(|(j, x)| j != k && !x.is_deprecated() && x.polymer == e.polymer && x.symbol == e.symbol) {
        return Err(format!("Another {} is already in this library", e.symbol));
    }
    list[k] = e.clone();
    libs::write_file(path, &list)?;
    Ok(e)
}

/// Deprecates (true) or activates (false) a monomer of `path`. A
/// deprecated monomer stays in the file but is not loaded.
pub fn set_deprecated(path: &std::path::Path, polymer: &str, symbol: &str, on: bool) -> Result<()> {
    let mut list = libs::read_file(path)?;
    let k = list.iter().position(|x| x.polymer == polymer && x.symbol == symbol).ok_or_else(|| format!("{symbol} is not in this library"))?;
    if !on && list.iter().enumerate().any(|(j, x)| j != k && !x.is_deprecated() && x.polymer == polymer && x.symbol == symbol) {
        return Err(format!("Another {symbol} is active in this library"));
    }
    list[k].deprecated = if on { Some(true) } else { None };
    libs::write_file(path, &list)
}

// ------------------------------------------------------------- listing

/// One row of the Manager's list.
#[derive(Clone, Debug)]
pub struct Row {
    pub symbol: String,
    pub name: String,
    pub polymer: PolymerType,
    pub natural: String,
    /// Library row name.
    pub library: String,
    pub deprecated: bool,
    /// The user library file the entry is in (editable), if any.
    pub user: Option<PathBuf>,
    pub entry: Entry,
}

/// Every monomer of the editor's library, then the deprecated entries of
/// the user libraries.
pub fn rows() -> Vec<Row> {
    let lib = crate::monomers::global();
    let set = libs::settings();
    let user_of = |name: &str| set.iter().find(|s| s.name == name).and_then(|s| if let Source::User(p) = &s.source { Some(p.clone()) } else { None });
    let mut out: Vec<Row> = lib
        .monomers
        .iter()
        .map(|m| Row {
            symbol: m.symbol.clone(),
            name: m.name.clone(),
            polymer: m.polymer,
            natural: m.natural.clone(),
            library: m.origin.clone(),
            deprecated: false,
            user: user_of(&m.origin),
            entry: libs::entry_of(m),
        })
        .collect();
    // The user libraries' own entries (for Edit, with their fields), and
    // their deprecated ones.
    for s in &set {
        let Source::User(p) = &s.source else { continue };
        for e in libs::user_entries(p) {
            let kind = e.kind().unwrap_or(PolymerType::Chem);
            if e.is_deprecated() {
                out.push(Row {
                    symbol: e.symbol.clone(),
                    name: e.name.clone(),
                    polymer: kind,
                    natural: e.natural.clone(),
                    library: s.name.clone(),
                    deprecated: true,
                    user: Some(p.clone()),
                    entry: e,
                });
            } else if let Some(r) = out.iter_mut().find(|r| r.library == s.name && r.symbol == e.symbol && r.polymer == kind) {
                r.entry = e;
            }
        }
    }
    out
}

/// Filters of the Manager's list.
#[derive(Clone, Debug, Default)]
pub struct Filter {
    /// Part of the symbol or name.
    pub text: String,
    /// None: every type.
    pub polymer: Option<PolymerType>,
    /// Natural analog letter ("" = any).
    pub natural: String,
    /// Library row name ("" = any).
    pub library: String,
    pub deprecated: bool,
}
impl Filter {
    pub fn keeps(&self, r: &Row) -> bool {
        let t = self.text.trim().to_lowercase();
        (t.is_empty() || r.symbol.to_lowercase().contains(&t) || r.name.to_lowercase().contains(&t))
            && self.polymer.is_none_or(|p| p == r.polymer)
            && (self.natural.trim().is_empty() || r.natural.eq_ignore_ascii_case(self.natural.trim()))
            && (self.library.is_empty() || r.library == self.library)
            && (self.deprecated || !r.deprecated)
    }
}

/// The rows whose structure contains the SMARTS/SMILES `query`.
pub fn substructure(rows: &[Row], query: &str) -> Result<Vec<bool>> {
    let p = crate::query::parse_smarts(query.trim())?;
    Ok(rows
        .iter()
        .map(|r| {
            let Ok(Some(m)) = r.entry.monomer("?") else { return false };
            let Ok(b) = m.build() else { return false };
            !crate::query::find(&p, &crate::query::Target::new(&b.doc), None, 1).is_empty()
        })
        .collect())
}

// ------------------------------------------------------------ the window

/// What the form is doing.
#[derive(Clone, Debug, Default, PartialEq)]
pub enum Mode {
    #[default]
    New,
    /// A new version of (user library file, polymer, symbol).
    Edit(PathBuf, String, String),
}

/// Monomer Manager state (on `Editor::monomer_manager`).
#[derive(Default)]
pub struct Manager {
    pub open: bool,
    pub filter: Filter,
    pub sub_query: String,
    /// Substructure hits of the current rows (None: no substructure filter).
    pub sub_hits: Option<Vec<bool>>,
    rows: Vec<Row>,
    rows_gen: Option<u64>,
    pub picked: Option<usize>,
    pub draft: Draft,
    pub mode: Mode,
    /// Index into the user libraries the form saves to.
    pub target: usize,
    pub message: String,
    captured: Option<Captured>,
    /// Preferences ▸ Monomer Libraries.
    pub prefs: PrefsState,
}

impl Manager {
    fn refresh(&mut self) {
        let g = crate::monomers::generation();
        if self.rows_gen != Some(g) {
            self.rows = rows();
            self.rows_gen = Some(g);
            self.sub_hits = None;
            self.picked = None;
        }
    }
    /// Forces the list to be read again (after a library file changed).
    pub fn invalidate(&mut self) {
        self.rows_gen = None;
    }
}

/// The user libraries of the settings, as (row name, file).
pub fn user_libraries() -> Vec<(String, PathBuf)> {
    libs::settings()
        .into_iter()
        .filter_map(|s| if let Source::User(p) = s.source { Some((s.name, p)) } else { None })
        .collect()
}

/// Makes a user library (file and settings row) and returns its file.
pub fn create_library(name: &str) -> Result<PathBuf> {
    let dir = libs::user_dir().ok_or("No settings folder for user libraries")?;
    create_library_in(&dir, name)
}

pub fn create_library_in(dir: &std::path::Path, name: &str) -> Result<PathBuf> {
    let mut v = libs::settings();
    let name = libs::unique_name(&v, name);
    let path = libs::new_library_path(dir, &name);
    libs::write_file(&path, &[])?;
    // Before the document library, so documents do not override it.
    let at = v.iter().position(|s| s.source == Source::Document).unwrap_or(v.len());
    v.insert(at, LibrarySetting::new(&name, Source::User(path.clone())));
    libs::save_settings(v);
    Ok(path)
}

impl Editor {
    pub fn monomer_manager_open(&mut self) {
        self.monomer_manager.open = true;
        self.monomer_manager.invalidate();
    }
    /// Takes the selected structure into the New form.
    pub fn monomer_from_selection(&mut self) -> Result<()> {
        let ids = self.selection.atom_set(&self.doc);
        let c = capture(&self.doc, &ids)?;
        let mut d = Draft::from_captured(&c)?;
        let old = &self.monomer_manager.draft;
        d.symbol = old.symbol.clone();
        d.name = old.name.clone();
        d.author = old.author.clone();
        if old.polymer != PolymerType::Peptide {
            d.polymer = old.polymer;
        }
        self.monomer_manager.draft = d;
        self.monomer_manager.captured = Some(c);
        Ok(())
    }
    /// Saves the form: a new monomer, or a new version of the edited one.
    pub fn monomer_manager_save(&mut self) -> Result<String> {
        let mm = &mut self.monomer_manager;
        let msg = match mm.mode.clone() {
            Mode::New => {
                let libsv = user_libraries();
                let (name, path) = match libsv.get(mm.target).or(libsv.first()) {
                    Some(x) => x.clone(),
                    None => {
                        let p = create_library("My monomers")?;
                        ("My monomers".to_string(), p)
                    }
                };
                let e = add(&path, &mm.draft)?;
                format!("Added {} to {name}", e.symbol)
            }
            Mode::Edit(path, polymer, symbol) => {
                let e = new_version(&path, &polymer, &symbol, &mm.draft)?;
                mm.mode = Mode::New;
                format!("Saved version {} of {}", e.version.unwrap_or(2), e.symbol)
            }
        };
        libs::reload();
        mm.invalidate();
        // Another library earlier in the list may have the same symbol.
        let lib = crate::monomers::global();
        let first = lib.find(mm.draft.polymer, mm.draft.symbol.trim()).map(|m| m.origin.clone());
        Ok(match first {
            Some(o) if !user_libraries().iter().any(|u| u.0 == o) => format!("{msg}. {o} also has {} and comes first in Monomer Libraries", mm.draft.symbol.trim()),
            _ => msg,
        })
    }

    pub fn monomer_manager_ui(&mut self, ctx: &eframe::egui::Context) {
        use eframe::egui::*;
        if !self.monomer_manager.open {
            return;
        }
        self.monomer_manager.refresh();
        let mut open = true;
        let mut take = false;
        let mut save = false;
        let mut use_tool: Option<String> = None;
        let mut deprecate: Option<(PathBuf, String, String, bool)> = None;
        let libraries: Vec<String> = libs::settings().into_iter().filter(|s| s.enabled).map(|s| s.name).collect();
        let users = user_libraries();
        let has_selection = !self.selection.atoms.is_empty();
        Window::new("Monomer Manager").open(&mut open).default_width(560.).resizable(true).show(ctx, |ui| {
            let mm = &mut self.monomer_manager;
            // Filters.
            ui.horizontal(|ui| {
                ui.label("Find");
                ui.add(TextEdit::singleline(&mut mm.filter.text).desired_width(140.).hint_text("symbol or name"));
                ComboBox::from_id_salt("mm_type")
                    .selected_text(mm.filter.polymer.map_or("All types", |p| p.name()))
                    .show_ui(ui, |ui| {
                        ui.selectable_value(&mut mm.filter.polymer, None, "All types");
                        for p in [PolymerType::Peptide, PolymerType::Rna, PolymerType::Chem] {
                            ui.selectable_value(&mut mm.filter.polymer, Some(p), p.name());
                        }
                    });
                ui.label("Analog");
                ui.add(TextEdit::singleline(&mut mm.filter.natural).desired_width(24.));
            });
            ui.horizontal(|ui| {
                ComboBox::from_id_salt("mm_lib")
                    .selected_text(if mm.filter.library.is_empty() { "All libraries" } else { mm.filter.library.as_str() })
                    .show_ui(ui, |ui| {
                        ui.selectable_value(&mut mm.filter.library, String::new(), "All libraries");
                        for l in &libraries {
                            ui.selectable_value(&mut mm.filter.library, l.clone(), l);
                        }
                    });
                ui.checkbox(&mut mm.filter.deprecated, "Show deprecated");
            });
            ui.horizontal(|ui| {
                ui.label("Substructure");
                ui.add(TextEdit::singleline(&mut mm.sub_query).desired_width(160.).hint_text("SMILES or SMARTS"));
                if ui.button("Search").clicked() {
                    match substructure(&mm.rows, &mm.sub_query) {
                        Ok(h) => {
                            mm.message = format!("{} monomers contain {}", h.iter().filter(|x| **x).count(), mm.sub_query.trim());
                            mm.sub_hits = Some(h)
                        }
                        Err(e) => mm.message = e,
                    }
                }
                if mm.sub_hits.is_some() && ui.button("Clear").clicked() {
                    mm.sub_hits = None
                }
            });
            ui.separator();
            let shown: Vec<usize> = (0..mm.rows.len())
                .filter(|&k| mm.filter.keeps(&mm.rows[k]) && mm.sub_hits.as_ref().is_none_or(|h| h.get(k).copied().unwrap_or(false)))
                .collect();
            ui.label(format!("{} monomers", shown.len()));
            ScrollArea::vertical().max_height(220.).id_salt("mm_rows").show_rows(ui, 18., shown.len(), |ui, range| {
                for &k in &shown[range] {
                    let r = &mm.rows[k];
                    let text = format!(
                        "{}  ·  {}  ·  {}  ·  {}  ·  {}{}",
                        r.symbol,
                        r.name,
                        r.polymer.name(),
                        if r.natural.is_empty() { "—" } else { &r.natural },
                        r.library,
                        if r.deprecated { "  (deprecated)" } else { "" }
                    );
                    if ui.selectable_label(mm.picked == Some(k), text).clicked() {
                        mm.picked = Some(k)
                    }
                }
            });
            if let Some(r) = mm.picked.and_then(|k| mm.rows.get(k)).cloned() {
                ui.separator();
                ui.horizontal_wrapped(|ui| {
                    ui.strong(&r.symbol);
                    ui.label(format!("{} · {} · natural analog {} · {}", r.name, r.polymer.name(), if r.natural.is_empty() { "—" } else { &r.natural }, r.library));
                });
                ui.monospace(&r.entry.smiles);
                ui.horizontal(|ui| {
                    if !r.deprecated && r.polymer != PolymerType::Blob && ui.button("Use in the Monomer tool").clicked() {
                        use_tool = Some(r.symbol.clone())
                    }
                    match &r.user {
                        Some(p) => {
                            if !r.deprecated && ui.button("Edit…").on_hover_text("Saves a new version of this monomer").clicked() {
                                mm.draft = Draft::of_entry(&r.entry);
                                mm.mode = Mode::Edit(p.clone(), r.entry.polymer.clone(), r.entry.symbol.clone());
                                mm.captured = None;
                            }
                            let label = if r.deprecated { "Activate" } else { "Deprecate" };
                            if ui.button(label).clicked() {
                                deprecate = Some((p.clone(), r.entry.polymer.clone(), r.entry.symbol.clone(), !r.deprecated))
                            }
                        }
                        None => {
                            if ui.button("Copy to a user library…").clicked() {
                                mm.draft = Draft::of_entry(&r.entry);
                                mm.mode = Mode::New;
                                mm.captured = None;
                            }
                        }
                    }
                });
            }
            ui.separator();
            // The New / Edit form.
            match &mm.mode {
                Mode::New => ui.strong("New monomer"),
                Mode::Edit(_, _, s) => ui.strong(format!("Edit {s} (saved as a new version)")),
            };
            ui.horizontal(|ui| {
                if ui.add_enabled(has_selection, Button::new("Take the selected structure")).on_hover_text("Attachment points: R1, R2 … labels, * atoms or attachment-point symbols").clicked() {
                    take = true
                }
                if mm.mode != Mode::New && ui.button("Cancel edit").clicked() {
                    mm.mode = Mode::New
                }
            });
            Grid::new("mm_form").num_columns(2).show(ui, |ui| {
                ui.label("Symbol");
                ui.text_edit_singleline(&mut mm.draft.symbol);
                ui.end_row();
                ui.label("Name");
                ui.text_edit_singleline(&mut mm.draft.name);
                ui.end_row();
                ui.label("Natural analog");
                ui.add(TextEdit::singleline(&mut mm.draft.natural).desired_width(24.));
                ui.end_row();
                ui.label("Type");
                ui.horizontal(|ui| {
                    for p in [PolymerType::Peptide, PolymerType::Rna, PolymerType::Chem] {
                        ui.selectable_value(&mut mm.draft.polymer, p, p.name());
                    }
                });
                ui.end_row();
                ui.label("Role");
                ui.horizontal(|ui| {
                    for (r, n) in [(Role::Backbone, "Backbone"), (Role::Branch, "Branch"), (Role::Unspecified, "Undefined")] {
                        ui.selectable_value(&mut mm.draft.role, r, n);
                    }
                });
                ui.end_row();
                ui.label("Author");
                ui.text_edit_singleline(&mut mm.draft.author);
                ui.end_row();
                ui.label("SMILES");
                ui.add(TextEdit::singleline(&mut mm.draft.smiles).desired_width(320.).font(TextStyle::Monospace));
                ui.end_row();
            });
            // Caps of the attachment points.
            let mut recap = false;
            for (r, cap) in mm.draft.caps.iter_mut() {
                ui.horizontal(|ui| {
                    ui.label(format!("R{r} leaves as"));
                    for (e, n) in [("H", "H"), ("O", "OH"), ("N", "NH2"), ("S", "SH"), ("Cl", "Cl")] {
                        if ui.selectable_label(cap == e, n).clicked() && cap != e {
                            *cap = e.into();
                            recap = true
                        }
                    }
                });
            }
            if recap {
                if let Some(c) = &mm.captured {
                    match c.smiles(&mm.draft.caps) {
                        Ok(s) => mm.draft.smiles = s,
                        Err(e) => mm.message = e,
                    }
                }
            }
            match mm.draft.monomer() {
                Ok(m) => {
                    let b = m.build().ok();
                    let f = b.map(|b| b.doc.analyze().formula()).unwrap_or_default();
                    let residue = if m.polymer == PolymerType::Peptide {
                        match crate::residue_lib::label_of(&m, crate::monomers::global()) {
                            Some(l) => format!("drawn as the residue {l}"),
                            None => "cannot be drawn as one residue (it needs R1 with an H cap and R2 with an OH cap, and a symbol that is not an element, formula or nickname)".into(),
                        }
                    } else {
                        String::new()
                    };
                    ui.small(format!("{f} {residue}"));
                }
                Err(e) if !mm.draft.symbol.trim().is_empty() || !mm.draft.smiles.is_empty() => {
                    ui.small(RichText::new(e).color(Color32::from_rgb(170, 40, 40)));
                }
                Err(_) => {}
            }
            ui.horizontal(|ui| {
                if mm.mode == Mode::New {
                    ui.label("Save to");
                    let names: Vec<&str> = users.iter().map(|u| u.0.as_str()).collect();
                    let shown = names.get(mm.target).or(names.first()).copied().unwrap_or("a new user library");
                    ComboBox::from_id_salt("mm_target").selected_text(shown).show_ui(ui, |ui| {
                        for (k, n) in names.iter().enumerate() {
                            ui.selectable_value(&mut mm.target, k, *n);
                        }
                    });
                }
                if ui.button("Save").clicked() {
                    save = true
                }
            });
            if !mm.message.is_empty() {
                ui.small(&mm.message);
            }
        });
        if take {
            if let Err(e) = self.monomer_from_selection() {
                self.monomer_manager.message = e
            } else {
                self.monomer_manager.message = "Structure taken; give it a symbol and save".into()
            }
        }
        if save {
            self.monomer_manager.message = match self.monomer_manager_save() {
                Ok(m) => {
                    self.status = m.clone();
                    m
                }
                Err(e) => e,
            }
        }
        if let Some((p, poly, sym, on)) = deprecate {
            if on {
                libs::keep_used(&self.doc);
            }
            self.monomer_manager.message = match set_deprecated(&p, &poly, &sym, on) {
                Ok(()) => {
                    libs::reload();
                    self.monomer_manager.invalidate();
                    format!("{sym} {}", if on { "deprecated" } else { "activated" })
                }
                Err(e) => e,
            }
        }
        if let Some(s) = use_tool {
            self.bio.open = true;
            self.bio.set = crate::biopoly::palette_kinds()
                .iter()
                .position(|k| crate::monomers::global().find(k.0, &s).is_some())
                .unwrap_or(0);
            self.bio.monomer = s;
            self.tool = crate::editor::Tool::Monomer;
        }
        self.monomer_manager.open = open;
    }
}

// --------------------------------------------- Preferences ▸ Monomer Libraries

/// Transient state of the Preferences page.
#[derive(Default)]
pub struct PrefsState {
    pub new_name: String,
    /// Row whose file Delete asked about.
    pub confirm_delete: Option<usize>,
    /// Row being renamed, with the new name typed so far.
    pub renaming: Option<(usize, String)>,
    pub message: String,
}

/// What the page asks the caller to do after the settings were saved.
#[derive(Clone, Debug, PartialEq)]
pub enum PrefsAction {
    None,
    /// Forget the document monomers.
    ClearDocuments,
}

/// Preferences ▸ Monomer Libraries on `v` (the saved rows; filled with the
/// rows in use when empty).
pub fn prefs_page(ui: &mut eframe::egui::Ui, v: &mut Vec<LibrarySetting>, st: &mut PrefsState) -> PrefsAction {
    use eframe::egui::*;
    let mut action = PrefsAction::None;
    if v.is_empty() {
        *v = libs::settings();
    }
    let lib = crate::monomers::global();
    let counts = libs::counts(lib);
    ui.label("Libraries are searched from the top: the first monomer with a symbol is used.");
    let mut swap: Option<(usize, usize)> = None;
    let mut remove: Option<(usize, bool)> = None;
    let mut rename: Option<(usize, String)> = None;
    ScrollArea::vertical().max_height(240.).id_salt("mono_libs").show(ui, |ui| {
        Grid::new("mono_libs_grid").num_columns(6).striped(true).show(ui, |ui| {
            ui.strong("On");
            ui.strong("Library");
            ui.strong("Origin");
            ui.strong("Monomers");
            ui.strong("");
            ui.strong("");
            ui.end_row();
            let n = v.len();
            for (k, s) in v.iter_mut().enumerate() {
                ui.checkbox(&mut s.enabled, "");
                match &mut st.renaming {
                    Some((j, text)) if *j == k => {
                        ui.horizontal(|ui| {
                            ui.add(TextEdit::singleline(text).desired_width(120.));
                            if ui.small_button("OK").clicked() {
                                rename = Some((k, text.clone()))
                            }
                        });
                    }
                    _ => {
                        ui.horizontal(|ui| {
                            ui.label(&s.name);
                            if s.source.removable() && ui.small_button("Rename").clicked() {
                                st.renaming = Some((k, s.name.clone()))
                            }
                        });
                    }
                }
                let r = ui.label(s.source.kind());
                if let Some(p) = s.source.path() {
                    r.on_hover_text(p.display().to_string());
                }
                ui.label(if s.enabled { counts.get(&s.name).map_or("—".into(), |c| c.to_string()) } else { "off".into() });
                ui.horizontal(|ui| {
                    if ui.add_enabled(k > 0, Button::new("▲").small()).on_hover_text("Earlier in the search order").clicked() {
                        swap = Some((k - 1, k))
                    }
                    if ui.add_enabled(k + 1 < n, Button::new("▼").small()).on_hover_text("Later in the search order").clicked() {
                        swap = Some((k, k + 1))
                    }
                });
                ui.horizontal(|ui| match &s.source {
                    Source::File(_) => {
                        if ui.small_button("Remove").on_hover_text("Leave the file out; the file itself is kept").clicked() {
                            remove = Some((k, false))
                        }
                    }
                    Source::User(_) => {
                        if ui.small_button("Remove").on_hover_text("Leave the library out; its file is kept").clicked() {
                            remove = Some((k, false))
                        }
                        if st.confirm_delete == Some(k) {
                            if ui.small_button("Delete the file").on_hover_text("The library's file is deleted and cannot be restored").clicked() {
                                remove = Some((k, true))
                            }
                        } else if ui.small_button("Delete…").clicked() {
                            st.confirm_delete = Some(k)
                        }
                    }
                    Source::Document => {
                        if ui.small_button("Forget").on_hover_text("Forget the monomers of the documents opened so far").clicked() {
                            action = PrefsAction::ClearDocuments
                        }
                    }
                    _ => {}
                });
                ui.end_row();
            }
        });
    });
    if let Some((a, b)) = swap {
        v.swap(a, b);
        st.confirm_delete = None;
        st.renaming = None
    }
    if let Some((k, name)) = rename {
        st.renaming = None;
        if k < v.len() {
            let others: Vec<LibrarySetting> = v.iter().enumerate().filter(|(j, _)| *j != k).map(|x| x.1.clone()).collect();
            v[k].name = libs::unique_name(&others, &name);
        }
    }
    if let Some((k, delete)) = remove {
        let s = v.remove(k);
        st.confirm_delete = None;
        st.renaming = None;
        if delete {
            if let Source::User(p) = &s.source {
                st.message = match std::fs::remove_file(p) {
                    Ok(()) => format!("Deleted {}", p.display()),
                    Err(e) if e.kind() == std::io::ErrorKind::NotFound => format!("Removed {}", s.name),
                    Err(e) => format!("{}: {e}", p.display()),
                }
            }
        } else {
            st.message = format!("Removed {}", s.name)
        }
    }
    ui.horizontal(|ui| {
        if ui.button("Add library file…").clicked() {
            if let Some(p) = rfd::FileDialog::new().add_filter("Monomer library", &["json"]).pick_file() {
                st.message = match libs::read_file(&p) {
                    Ok(list) => {
                        let stem = p.file_stem().map(|s| s.to_string_lossy().into_owned()).unwrap_or_default();
                        let name = libs::unique_name(v, &stem);
                        let at = v.iter().position(|s| s.source == Source::Document).unwrap_or(v.len());
                        if !v.iter().any(|s| s.source == Source::File(p.clone())) {
                            v.insert(at, LibrarySetting::new(&name, Source::File(p)));
                        }
                        format!("Added {name} ({} entries)", list.len())
                    }
                    Err(e) => e,
                }
            }
        }
    });
    ui.horizontal(|ui| {
        ui.add(TextEdit::singleline(&mut st.new_name).desired_width(140.).hint_text("library name"));
        if ui.button("New user library").clicked() {
            st.message = match libs::user_dir() {
                Some(dir) => {
                    let name = libs::unique_name(v, &st.new_name);
                    let path = libs::new_library_path(&dir, &name);
                    match libs::write_file(&path, &[]) {
                        Ok(()) => {
                            let at = v.iter().position(|s| s.source == Source::Document).unwrap_or(v.len());
                            v.insert(at, LibrarySetting::new(&name, Source::User(path)));
                            st.new_name.clear();
                            format!("Created {name}")
                        }
                        Err(e) => e,
                    }
                }
                None => "No settings folder for user libraries".into(),
            }
        }
    });
    // Names must stay unique (rows are found by name).
    for k in 0..v.len() {
        let clash = v[..k].iter().any(|s| s.name.eq_ignore_ascii_case(&v[k].name)) || v[k].name.trim().is_empty();
        if clash {
            let others: Vec<LibrarySetting> = v.iter().enumerate().filter(|(j, _)| *j != k).map(|x| x.1.clone()).collect();
            let base = if v[k].name.trim().is_empty() { "Library".to_string() } else { v[k].name.clone() };
            v[k].name = libs::unique_name(&others, &base);
        }
    }
    if !lib.skipped.is_empty() {
        ui.small(format!("{} entries could not be read", lib.skipped.len())).on_hover_text(lib.skipped.iter().take(20).cloned().collect::<Vec<_>>().join("\n"));
    }
    if !st.message.is_empty() {
        ui.small(&st.message);
    }
    action
}
