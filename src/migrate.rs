//! ChemDraw migration and shell leftovers (R5-5).
//!
//! - **Import ChemDraw Style Sheet…** reads a ChemDraw style sheet (`.cds`,
//!   a CDX container; CDXML text is accepted too) and keeps its drawing and
//!   text settings as a Bondpaper style sheet under the file's name.
//! - **Import ChemDraw Templates…** reads a template document (`.ctp`,
//!   `.ctr`, `.cts`) into a new template set: one template per structure
//!   group (a top-level group, or a single connected structure outside any
//!   group). A caption inside the group names the template.
//! - Imported sets live as template libraries in the items folder
//!   (`template sets\<name>.bondlib`); they appear in the template library
//!   window and under View ▸ Templates, which docks any set (built-in or
//!   imported) as a scrollable strip beside the canvas.
//! - Preferences ▸ Directories ▸ ChemDraw Items folder lists the ChemDraw
//!   items of an existing installation under File ▸ ChemDraw Items.
use crate::{
    catalog::Catalog,
    commands::{Cmd, Menu},
    editor::{Editor, Tool},
    files::Result,
    menus::{Act, Item},
    model::Doc,
    stylesheets::StyleSheet,
};
use eframe::egui::*;
use std::path::{Path, PathBuf};
use std::sync::{Arc, Mutex};

/// Largest ChemDraw item read.
const LIMIT: u64 = 32 * 1024 * 1024;
/// ChemDraw style sheet extensions.
pub const STYLE_EXTS: [&str; 1] = ["cds"];
/// ChemDraw template document extensions.
pub const TEMPLATE_EXTS: [&str; 3] = ["ctp", "ctr", "cts"];

/// A template set: name and templates.
pub type Set = (String, Vec<(String, Doc)>);

// ------------------------------------------------------------ reading

/// The CDXML text of a ChemDraw item: binary CDX (any reserved header
/// bytes) or CDXML text.
pub fn cdxml_text(bytes: &[u8]) -> Result<String> {
    let head = crate::cdx::HEADER;
    if bytes.len() >= head.len() && bytes.starts_with(&head[..8]) {
        let mut b = head.to_vec();
        b.extend_from_slice(&bytes[head.len()..]);
        return crate::cdx::to_cdxml(&b);
    }
    let text = std::str::from_utf8(bytes).map_err(|_| "Not a ChemDraw document")?;
    let text = text.trim_start_matches('\u{feff}');
    if text.trim_start().starts_with('<') && text.contains("<CDXML") {
        Ok(text.to_string())
    } else {
        Err("Not a ChemDraw document".into())
    }
}
fn parse(xml: &str) -> Result<roxmltree::Document<'_>> {
    let doc = roxmltree::Document::parse_with_options(
        xml,
        roxmltree::ParsingOptions {
            allow_dtd: true,
            nodes_limit: 1_000_000,
        },
    )
    .map_err(|e| e.to_string())?;
    if !doc.root_element().has_tag_name("CDXML") {
        return Err("Expected a ChemDraw document".into());
    }
    Ok(doc)
}
fn read(path: &Path) -> Result<Vec<u8>> {
    use std::io::Read;
    let f = std::fs::File::open(path).map_err(|e| e.to_string())?;
    let mut bytes = vec![];
    f.take(LIMIT + 1).read_to_end(&mut bytes).map_err(|e| e.to_string())?;
    if bytes.len() as u64 > LIMIT {
        return Err("The file is larger than 32 MiB".into());
    }
    Ok(bytes)
}
/// A display name from a file stem: at most 64 characters, no controls.
pub fn item_name(path: &Path) -> String {
    let s: String = path
        .file_stem()
        .map(|s| s.to_string_lossy().into_owned())
        .unwrap_or_default()
        .chars()
        .filter(|c| !c.is_control())
        .take(64)
        .collect();
    let s = s.trim().to_string();
    if s.is_empty() {
        "Imported".into()
    } else {
        s
    }
}

/// The font name of font id `id` in the document font table.
fn font_name(root: roxmltree::Node, id: &str) -> Option<String> {
    root.children()
        .filter(|n| n.has_tag_name("fonttable"))
        .flat_map(|t| t.children())
        .find(|f| f.has_tag_name("font") && f.attribute("id") == Some(id))
        .and_then(|f| f.attribute("name"))
        .map(|n| n.trim().chars().take(64).collect::<String>())
        .filter(|n| !n.is_empty() && !n.chars().any(char::is_control))
}

/// A ChemDraw style sheet as a Bondpaper style sheet called `name`: bond
/// length, line, bold, hash, spacing, margin and chain angle, label and
/// caption sizes, faces and bold/italic, and the colour table.
pub fn style_sheet(name: &str, bytes: &[u8]) -> Result<StyleSheet> {
    let xml = cdxml_text(bytes)?;
    let doc = parse(&xml)?;
    let root = doc.root_element();
    let mut style = crate::cdxml_doc::style_from(root);
    let s = style.scale;
    if let Some(m) = root
        .attribute("MarginWidth")
        .and_then(|v| v.trim().parse::<f32>().ok())
        .filter(|v| v.is_finite() && *v >= 0.)
    {
        style.margin_width = (m / s).clamp(0., 24.)
    }
    let face = |k: &str| root.attribute(k).and_then(|v| v.trim().parse::<u16>().ok()).unwrap_or(0);
    let mut settings = crate::docsettings::DocSettings {
        label_font: root.attribute("LabelFont").and_then(|id| font_name(root, id)),
        caption_font: root.attribute("CaptionFont").and_then(|id| font_name(root, id)),
        ..Default::default()
    };
    // CDX face bits: 1 bold, 2 italic (formula and script bits are per run).
    settings.label_bold = face("LabelFace") & 1 != 0;
    settings.label_italic = face("LabelFace") & 2 != 0;
    let mut palette: Vec<[u8; 3]> = vec![];
    for c in crate::captions::palette(root) {
        if c != [0, 0, 0] && c != [255, 255, 255] && !palette.contains(&c) && palette.len() < 20 {
            palette.push(c)
        }
    }
    let sheet = StyleSheet {
        name: name.trim().chars().take(64).collect(),
        style,
        settings,
        palette,
    };
    if !sheet.valid() {
        return Err("The style sheet has values Bondpaper cannot use".into());
    }
    Ok(sheet)
}
/// Saves `sheet` in the style sheet folder `dir`.
pub fn save_sheet_in(dir: &Path, sheet: &StyleSheet) -> Result<PathBuf> {
    let d = Doc {
        style: sheet.style,
        doc_settings: sheet.settings.clone(),
        palette: sheet.palette.clone(),
        ..Doc::default()
    };
    crate::stylesheets::save_in(dir, &sheet.name, &d)
}
/// Imports the ChemDraw style sheet at `path` into the style sheet folder
/// `dir`; returns its name.
pub fn import_style_sheet_in(dir: &Path, path: &Path) -> Result<String> {
    let sheet = style_sheet(&item_name(path), &read(path)?)?;
    save_sheet_in(dir, &sheet)?;
    Ok(sheet.name)
}

/// The templates of a ChemDraw template document, `set` naming those
/// without a caption ("<set> 1", "<set> 2", …). Every page is read.
pub fn templates(set: &str, bytes: &[u8]) -> Result<Vec<(String, Doc)>> {
    let xml = cdxml_text(bytes)?;
    let doc = parse(&xml)?;
    let root = doc.root_element();
    // Each page is read as a document of its own with the shared settings,
    // fonts and colours.
    let mut head = String::from("<CDXML");
    for a in root.attributes() {
        head += &format!(r#" {}="{}""#, a.name(), crate::files::escape(a.value()));
    }
    head.push('>');
    for c in root
        .children()
        .filter(|c| c.has_tag_name("fonttable") || c.has_tag_name("colortable"))
    {
        head += &xml[c.range()];
    }
    let mut out: Vec<(String, Doc)> = vec![];
    let mut unnamed = 0;
    for page in root.children().filter(|n| n.has_tag_name("page")) {
        let text = format!("{head}{}</CDXML>", &xml[page.range()]);
        let d = Doc::parse(&text, "cdxml")?;
        for (name, t) in split(&d) {
            let name = name.unwrap_or_else(|| {
                unnamed += 1;
                format!("{set} {unnamed}")
            });
            out.push((name, t))
        }
    }
    if out.is_empty() {
        return Err("The document has no structures".into());
    }
    if out.len() > 1000 {
        return Err("A template set can hold up to 1000 templates".into());
    }
    unique_names(&mut out);
    Ok(out)
}
/// One template per structure group: atoms of a top-level group form one
/// template, other connected structures one each. A caption in the group
/// names its template.
pub fn split(d: &Doc) -> Vec<(Option<String>, Doc)> {
    let n = d.atoms.len();
    let comps = d.groups();
    let mut comp = vec![0usize; n];
    for (k, c) in comps.iter().enumerate() {
        for &i in c {
            comp[i] = k
        }
    }
    let mut parent: Vec<usize> = (0..comps.len()).collect();
    fn find(p: &mut [usize], mut x: usize) -> usize {
        while p[x] != x {
            p[x] = p[p[x]];
            x = p[x]
        }
        x
    }
    let mut names: Vec<(usize, String)> = vec![];
    for g in d.groups.iter().filter(|g| g.parent.is_none()) {
        let atoms: Vec<usize> = g.atoms.iter().copied().filter(|&i| i < n).collect();
        let Some(&first) = atoms.first() else { continue };
        for &a in &atoms[1..] {
            let (x, y) = (find(&mut parent, comp[first]), find(&mut parent, comp[a]));
            parent[y] = x
        }
        let caption = g
            .notes
            .iter()
            .filter_map(|&k| d.notes.get(k))
            .filter_map(|c| c.1.lines().map(str::trim).find(|l| !l.is_empty()))
            .map(|l| l.chars().filter(|c| !c.is_control()).take(64).collect::<String>())
            .find(|l| !l.trim().is_empty());
        if let Some(c) = caption {
            names.push((first, c.trim().to_string()))
        }
    }
    let mut sets: Vec<(usize, Vec<usize>)> = vec![];
    for (k, c) in comps.iter().enumerate() {
        let root = find(&mut parent, k);
        match sets.iter_mut().find(|s| s.0 == root) {
            Some(s) => s.1.extend(c),
            None => sets.push((root, c.clone())),
        }
    }
    let mut out = vec![];
    for (root, mut ids) in sets {
        ids.sort_unstable();
        let name = names
            .iter()
            .find(|(a, _)| find(&mut parent, comp[*a]) == root)
            .map(|x| x.1.clone());
        let mut t = d.subset(&ids);
        // Centred on the origin, as the built-in templates are.
        let (lo, hi) = t.bounds();
        let c = (lo + hi) * 0.5;
        for a in &mut t.atoms {
            a.p -= c
        }
        out.push((ids[0], name, t))
    }
    out.sort_by_key(|x| x.0);
    out.into_iter().map(|(_, n, t)| (n, t)).collect()
}
/// Makes template names unique (case-insensitively) with " (2)", " (3)"….
fn unique_names(list: &mut [(String, Doc)]) {
    let mut seen = std::collections::HashSet::new();
    for (name, _) in list.iter_mut() {
        let base: String = name.chars().take(58).collect();
        let mut k = 1;
        while !seen.insert(name.to_lowercase()) {
            k += 1;
            *name = format!("{base} ({k})")
        }
    }
}

// ------------------------------------------------------------ template sets

/// `template sets` in the items folder (Preferences ▸ Directories) or in
/// the application folder.
pub fn sets_dir() -> Result<PathBuf> {
    #[cfg(test)]
    if let Some(d) = TEST_SETS.with(|c| c.borrow().clone()) {
        return Ok(d);
    }
    match crate::prefs::items_dir() {
        Some(d) => Ok(d.join("template sets")),
        None => crate::prefs::app_dir().map(|d| d.join("template sets")),
    }
}
#[cfg(test)]
thread_local! {
    /// Template set folder of this test thread (tests never read the user's).
    pub static TEST_SETS: std::cell::RefCell<Option<PathBuf>> = const { std::cell::RefCell::new(None) };
}
fn set_path(dir: &Path, name: &str) -> PathBuf {
    let stem: String = name
        .chars()
        .map(|c| if c.is_alphanumeric() || " -_.()".contains(c) { c } else { '_' })
        .collect();
    let stem = stem.trim().trim_matches('.');
    dir.join(format!("{}.bondlib", if stem.is_empty() { "Imported" } else { stem }))
}
/// Saves (or replaces) template set `name` in `dir`.
pub fn save_set_in(dir: &Path, name: &str, templates: Vec<(String, Doc)>) -> Result<PathBuf> {
    std::fs::create_dir_all(dir).map_err(|e| e.to_string())?;
    let path = set_path(dir, name);
    let mut current = match Catalog::load(&path) {
        Ok(c) => c,
        Err(_) => {
            // An unreadable file of the same name is replaced.
            std::fs::remove_file(&path).map_err(|e| e.to_string())?;
            Catalog::default()
        }
    };
    current.commit(
        &path,
        Catalog {
            fragments: templates,
            notes: Default::default(),
        },
    )?;
    let _ = std::fs::remove_file(path.with_extension("lock"));
    Ok(path)
}
/// The template sets in `dir`, by name.
pub fn load_sets_in(dir: &Path) -> Vec<Set> {
    let mut out: Vec<Set> = std::fs::read_dir(dir)
        .into_iter()
        .flatten()
        .flatten()
        .map(|e| e.path())
        .filter(|p| p.extension().is_some_and(|e| e.eq_ignore_ascii_case("bondlib")))
        .filter_map(|p| {
            let c = Catalog::load(&p).ok()?;
            (!c.fragments.is_empty()).then(|| (item_name(&p), c.fragments))
        })
        .collect();
    out.sort_by_key(|s| s.0.to_lowercase());
    out
}
static SETS: Mutex<Option<Arc<Vec<Set>>>> = Mutex::new(None);
/// The imported template sets (read once, again after an import).
pub fn sets() -> Arc<Vec<Set>> {
    #[cfg(test)]
    if TEST_SETS.with(|c| c.borrow().is_none()) {
        return Arc::new(vec![]);
    }
    let mut guard = SETS.lock().unwrap_or_else(|e| e.into_inner());
    #[cfg(test)]
    {
        *guard = None
    }
    guard
        .get_or_insert_with(|| Arc::new(sets_dir().map(|d| load_sets_in(&d)).unwrap_or_default()))
        .clone()
}
fn reload_sets() {
    *SETS.lock().unwrap_or_else(|e| e.into_inner()) = None
}
/// Imports the ChemDraw template document at `path` as set `<file name>`
/// in `dir`; returns the set name and template count.
pub fn import_templates_in(dir: &Path, path: &Path) -> Result<(String, usize)> {
    let name = item_name(path);
    let list = templates(&name, &read(path)?)?;
    let n = list.len();
    save_set_in(dir, &name, list)?;
    reload_sets();
    Ok((name, n))
}

/// Names of every set View ▸ Templates offers: built-in palettes, then
/// imported sets.
pub fn strip_names() -> Vec<String> {
    let mut v: Vec<String> = crate::templates::palettes().iter().map(|p| p.0.to_string()).collect();
    for (name, _) in sets().iter() {
        if !v.contains(name) {
            v.push(name.clone())
        }
    }
    v
}
/// Templates of set `name` (built-in palettes first).
#[cfg(test)]
pub fn set_entries(name: &str) -> Option<Vec<(String, Doc)>> {
    if let Some(p) = crate::templates::palettes().iter().find(|p| p.0 == name) {
        return Some(p.1.clone());
    }
    sets().iter().find(|s| s.0 == name).map(|s| s.1.clone())
}
/// Shows or hides the strip of set `name`.
pub fn toggle_strip(list: &mut Vec<String>, name: &str) {
    if let Some(i) = list.iter().position(|n| n == name) {
        list.remove(i);
    } else {
        list.push(name.to_string())
    }
}

/// ChemDraw items (style sheets and template documents) in `dir` and its
/// subfolders one level down, sorted by name.
pub fn items_in(dir: &Path) -> Vec<PathBuf> {
    let wanted = |p: &Path| {
        p.extension().is_some_and(|x| {
            STYLE_EXTS.iter().chain(TEMPLATE_EXTS.iter()).any(|e| x.eq_ignore_ascii_case(e))
        })
    };
    let mut out = vec![];
    let list = |d: &Path| -> Vec<PathBuf> {
        std::fs::read_dir(d).into_iter().flatten().flatten().map(|e| e.path()).collect()
    };
    for p in list(dir) {
        if p.is_dir() {
            out.extend(list(&p).into_iter().filter(|q| q.is_file() && wanted(q)))
        } else if wanted(&p) {
            out.push(p)
        }
    }
    out.sort_by_key(|p| p.file_name().map(|n| n.to_string_lossy().to_lowercase()));
    out.truncate(200);
    out
}
fn is_style(p: &Path) -> bool {
    p.extension().is_some_and(|x| STYLE_EXTS.iter().any(|e| x.eq_ignore_ascii_case(e)))
}

// ------------------------------------------------------------ editor

/// Menu actions of this module.
#[derive(Clone, Debug, PartialEq)]
pub enum MAct {
    /// View ▸ Templates ▸ <set>: show or hide its strip.
    Strip(String),
    /// File ▸ ChemDraw Items ▸ <file>: import it.
    Import(PathBuf),
    /// Canvas ▸ Document Properties….
    DocProperties,
    /// A disabled hint line.
    Hint,
}

/// File, View and Help entries of this package (one call in
/// `menus::menu_layout`).
pub fn menu_extras(_e: &Editor, menu: Menu, v: &mut Vec<Item>) {
    let act = |text: String, a: MAct, on: Option<bool>, enabled: bool| Item::Act {
        text,
        act: Act::Migrate(a),
        on,
        enabled,
    };
    match menu {
        Menu::File => {
            let at = v
                .iter()
                .position(|it| matches!(it, Item::Act { act: Act::DocumentSettings, .. }))
                .map_or(v.len(), |i| i + 1);
            v.insert(at, Item::Cmd(Cmd::DocumentProperties));
            for it in v.iter_mut() {
                if let Item::Sub("Style Sheets", items, _) = it {
                    items.push(Item::Sep);
                    items.push(Item::Cmd(Cmd::ImportStyleSheet));
                }
            }
            let mut items = vec![Item::Cmd(Cmd::ImportStyleSheet), Item::Cmd(Cmd::ImportTemplates), Item::Sep];
            match crate::prefs::lookup(|p| p.chemdraw_items_dir.clone()).filter(|d| d.is_dir()) {
                Some(dir) => {
                    let files = items_in(&dir);
                    if files.is_empty() {
                        items.push(act("No ChemDraw items in the folder".into(), MAct::Hint, None, false));
                    }
                    for p in files {
                        let kind = if is_style(&p) { "Style sheet" } else { "Templates" };
                        let name = p.file_name().unwrap_or_default().to_string_lossy().into_owned();
                        items.push(act(format!("{kind}: {name}"), MAct::Import(p), None, true));
                    }
                }
                None => items.push(act(
                    "Set the folder in Preferences ▸ Directories".into(),
                    MAct::Hint,
                    None,
                    false,
                )),
            }
            let at = v
                .iter()
                .position(|it| matches!(it, Item::Sub("Style Sheets", ..)))
                .map_or(v.len(), |i| i + 1);
            v.insert(at, Item::Sub("ChemDraw Items", items, true));
        }
        Menu::View => {
            let shown = crate::prefs::lookup(|p| p.template_strips.clone());
            let items = strip_names()
                .into_iter()
                .map(|n| {
                    let on = shown.contains(&n);
                    act(n.clone(), MAct::Strip(n), Some(on), true)
                })
                .collect();
            for it in v.iter_mut() {
                if let Item::Sub("Toolbars", list, _) = it {
                    if let Some(i) = list.iter().position(|x| *x == Item::Cmd(Cmd::ToolbarStructure)) {
                        list.insert(i + 1, Item::Cmd(Cmd::ToolbarCurves))
                    }
                }
            }
            let at = v
                .iter()
                .position(|it| matches!(it, Item::Sub("Toolbars", ..)))
                .map_or(v.len(), |i| i + 1);
            v.insert(at, Item::Sub("Templates", items, true));
        }
        Menu::Help => {
            let at = v
                .iter()
                .position(|it| *it == Item::Cmd(Cmd::HelpContents))
                .map_or(0, |i| i + 1);
            v.insert(at, Item::Cmd(Cmd::Welcome));
            v.insert(at, Item::Cmd(Cmd::GettingStarted));
        }
        _ => {}
    }
}

/// UI state of this package, kept on the editor.
#[derive(Default)]
pub struct R55Ui {
    /// The welcome panel is open.
    pub welcome: bool,
    /// Document Properties dialog draft.
    pub props: Option<crate::docprops::Draft>,
}
impl R55Ui {
    /// True while a window of this package takes typed keys.
    pub fn modal(&self) -> bool {
        self.props.is_some()
    }
}

impl Editor {
    pub fn migrate_act(&mut self, a: MAct) {
        match a {
            MAct::Strip(name) => crate::prefs::set(|p| toggle_strip(&mut p.template_strips, &name)),
            MAct::Import(p) => self.import_item(&p, is_style(&p)),
            MAct::DocProperties => self.open_doc_properties(None),
            MAct::Hint => {}
        }
    }
    /// Imports a ChemDraw style sheet (`style`) or template document.
    pub fn import_item(&mut self, path: &Path, style: bool) {
        let result = if style {
            crate::stylesheets::dir().and_then(|dir| import_style_sheet_in(&dir, path)).map(|name| {
                format!("Imported style sheet {name}; apply it from File ▸ Style Sheets")
            })
        } else {
            sets_dir().and_then(|dir| import_templates_in(&dir, path)).map(|(name, n)| {
                crate::prefs::set(|p| {
                    if !p.template_strips.contains(&name) {
                        p.template_strips.push(name.clone())
                    }
                });
                format!("Imported {n} templates as the set {name} (View ▸ Templates)")
            })
        };
        match result {
            Ok(msg) => self.status = msg,
            Err(e) => self.error = Some(format!("{}: {e}", path.file_name().unwrap_or_default().to_string_lossy())),
        }
    }
    fn items_dialog(name: &str, exts: &[&str]) -> rfd::FileDialog {
        let mut d = crate::docstyle::dialog().add_filter(name, exts);
        if let Some(dir) = crate::prefs::lookup(|p| p.chemdraw_items_dir.clone()).filter(|d| d.is_dir()) {
            d = d.set_directory(dir)
        }
        d
    }
    /// File ▸ Import ChemDraw Style Sheet….
    pub fn import_style_sheet_dialog(&mut self) {
        let exts = [STYLE_EXTS[0], "cdx", "cdxml"];
        if let Some(p) = Self::items_dialog("ChemDraw style sheet", &exts).pick_file() {
            self.import_item(&p, true)
        }
    }
    /// File ▸ Import ChemDraw Templates….
    pub fn import_templates_dialog(&mut self) {
        let exts = [TEMPLATE_EXTS[0], TEMPLATE_EXTS[1], TEMPLATE_EXTS[2], "cdx", "cdxml"];
        if let Some(list) = Self::items_dialog("ChemDraw templates", &exts).pick_files() {
            for p in list {
                self.import_item(&p, false);
                if self.error.is_some() {
                    break;
                }
            }
        }
    }
    /// Makes `t` the active template, as a click in a palette does.
    pub fn choose_template(&mut self, name: String, t: Doc) {
        self.status = format!("Template {name}: click to place, drag to rotate");
        self.library.name = name;
        self.library.active = t;
        self.tool = Tool::Template;
        self.selection = Default::default()
    }
    /// View ▸ Templates: each shown set as a docked strip at the right of
    /// the canvas (drawn before the canvas panel).
    pub fn template_strips_ui(&mut self, ctx: &Context) {
        let shown = crate::prefs::lookup(|p| p.template_strips.clone());
        let mut choice = None;
        let mut hide = None;
        // Borrowed, not cloned: this runs every frame (R5 review).
        let imported = sets();
        for (k, name) in shown.iter().enumerate() {
            let entries: &[(String, Doc)] = match crate::templates::palettes().iter().find(|p| p.0 == name) {
                Some(p) => &p.1,
                None => match imported.iter().find(|s| &s.0 == name) {
                    Some(s) => &s.1,
                    None => continue,
                },
            };
            SidePanel::right(Id::new(("template strip", name)))
                .resizable(true)
                .default_width(150.)
                .width_range(96.0..=340.)
                .show(ctx, |ui| {
                    ui.horizontal(|ui| {
                        ui.strong(name);
                        if ui.small_button("×").on_hover_text("Hide this template strip").clicked() {
                            hide = Some(name.clone())
                        }
                    });
                    ScrollArea::vertical().show(ui, |ui| {
                        if let Some(c) = crate::templates::palette_buttons(ui, 10_000 + k, entries, "") {
                            choice = Some(c)
                        }
                    });
                });
        }
        if let Some(name) = hide {
            crate::prefs::set(|p| toggle_strip(&mut p.template_strips, &name))
        }
        if let Some((name, d)) = choice {
            self.choose_template(name, d)
        }
    }
    /// Imported sets in the template library window; returns a clicked
    /// template.
    pub fn library_sets_ui(ui: &mut Ui, query: &str) -> Option<(String, Doc)> {
        let sets = sets();
        if sets.is_empty() {
            return None;
        }
        let mut out = None;
        ui.strong("Imported template sets");
        for (k, (title, entries)) in sets.iter().enumerate() {
            if !query.is_empty() && !entries.iter().any(|(n, _)| n.to_lowercase().contains(query)) {
                continue;
            }
            CollapsingHeader::new(title).id_salt(("imported set", k)).show(ui, |ui| {
                if let Some(c) = crate::templates::palette_buttons(ui, 20_000 + k, entries, query) {
                    out = Some(c)
                }
            });
        }
        out
    }
}
