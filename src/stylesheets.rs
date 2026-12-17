//! User style sheets (WP-G): the document's drawing style, document
//! settings and palette saved under a name in
//! `%APPDATA%\Bondpaper\styles\<name>.json`, listed under Document Style,
//! and merged into a document by Apply Settings from.
use crate::{
    docsettings::DocSettings,
    files::Result,
    model::{Doc, L},
    style::DrawingStyle,
};
use serde::{Deserialize, Serialize};
use std::path::{Path, PathBuf};

#[derive(Clone, Debug, Default, PartialEq, Serialize, Deserialize)]
#[serde(default)]
pub struct StyleSheet {
    pub name: String,
    pub style: DrawingStyle,
    pub settings: DocSettings,
    pub palette: Vec<[u8; 3]>,
    /// Attributes of an imported ChemDraw style sheet that Bondpaper has no
    /// setting for (display flags, caption face, print record…), written
    /// back when the sheet is exported as a ChemDraw style sheet (R12-W,
    /// `crate::item_export`).
    #[serde(default, skip_serializing_if = "std::collections::BTreeMap::is_empty")]
    pub chemdraw: std::collections::BTreeMap<String, String>,
    /// The same for the sheet's page.
    #[serde(default, skip_serializing_if = "std::collections::BTreeMap::is_empty")]
    pub chemdraw_page: std::collections::BTreeMap<String, String>,
}
/// `%APPDATA%\Bondpaper\styles` (`$XDG_CONFIG_HOME` or `~/.config` elsewhere).
pub fn dir() -> Result<PathBuf> {
    // Preferences ▸ Directories ▸ items folder (R4-3).
    if let Some(dir) = crate::prefs::items_dir() {
        return Ok(dir.join("styles"));
    }
    let base = std::env::var_os("APPDATA")
        .or_else(|| std::env::var_os("XDG_CONFIG_HOME"))
        .map(PathBuf::from)
        .or_else(|| std::env::var_os("HOME").map(|h| PathBuf::from(h).join(".config")))
        .ok_or("No settings folder")?;
    Ok(base.join("Bondpaper").join("styles"))
}

/// File-name-safe version of a style sheet name.
fn file_stem(name: &str) -> String {
    name.chars()
        .map(|c| if c.is_alphanumeric() || " -_.()".contains(c) { c } else { '_' })
        .collect::<String>()
        .trim()
        .trim_matches('.')
        .to_string()
}

impl StyleSheet {
    pub fn from_doc(name: &str, d: &Doc) -> Self {
        Self {
            name: name.trim().to_string(),
            style: d.style,
            settings: d.doc_settings.clone(),
            palette: d.palette.clone(),
            ..Default::default()
        }
    }
    pub fn valid(&self) -> bool {
        !self.name.trim().is_empty()
            && self.name.chars().count() <= 64
            && self.style.valid()
            && self.settings.valid()
            && self.palette.len() <= 20
            && crate::item_export::kept_valid(&self.chemdraw, true)
            && crate::item_export::kept_valid(&self.chemdraw_page, false)
    }
    pub fn load(path: &Path) -> Result<Self> {
        let text = std::fs::read_to_string(path).map_err(|e| e.to_string())?;
        let mut s: Self = serde_json::from_str(&text).map_err(|e| format!("Not a style sheet: {e}"))?;
        if s.name.trim().is_empty() {
            s.name = path
                .file_stem()
                .map_or_else(String::new, |n| n.to_string_lossy().into_owned())
        }
        if !s.valid() {
            return Err("The style sheet has values out of range".into());
        }
        Ok(s)
    }
}

/// Saves the document's settings as style sheet `name` in `dir`.
pub fn save_in(dir: &Path, name: &str, d: &Doc) -> Result<PathBuf> {
    save_sheet_in(dir, &StyleSheet::from_doc(name, d))
}
/// Saves `sheet` under its name in `dir` (an imported ChemDraw sheet keeps
/// the ChemDraw attributes it carries, R12-W).
pub fn save_sheet_in(dir: &Path, sheet: &StyleSheet) -> Result<PathBuf> {
    let stem = file_stem(&sheet.name);
    if stem.is_empty() || !sheet.valid() {
        return Err("Enter a style sheet name".into());
    }
    std::fs::create_dir_all(dir).map_err(|e| e.to_string())?;
    let path = dir.join(format!("{stem}.json"));
    let json = serde_json::to_string_pretty(sheet).map_err(|e| e.to_string())?;
    if path.exists() {
        std::fs::remove_file(&path).map_err(|e| e.to_string())?
    }
    crate::atomic_save(&path, json.as_bytes())?;
    Ok(path)
}

/// Style sheets in `dir`, sorted by name.
pub fn list_in(dir: &Path) -> Vec<(String, PathBuf)> {
    let mut out: Vec<(String, PathBuf)> = std::fs::read_dir(dir)
        .into_iter()
        .flatten()
        .flatten()
        .map(|e| e.path())
        .filter(|p| p.extension().is_some_and(|e| e.eq_ignore_ascii_case("json")))
        .filter_map(|p| StyleSheet::load(&p).ok().map(|s| (s.name, p)))
        .collect();
    out.sort_by_key(|a| a.0.to_lowercase());
    out
}

/// Apply Settings from: the drawing is rescaled so bonds print at the sheet's
/// bond length, the sheet's style and settings replace the document's, and
/// its palette colours are merged in (existing colours are not duplicated).
pub fn apply(d: &mut Doc, sheet: &StyleSheet) {
    let preset = crate::docstyle::Preset {
        name: "",
        bond_pt: L * sheet.style.scale,
        ..crate::docstyle::PRESETS[0]
    };
    // Reuse the preset rescaling (objects, TLC plates) and then take the
    // sheet's exact values.
    crate::docstyle::apply_preset(d, &preset);
    d.style = sheet.style;
    d.doc_settings = sheet.settings.clone();
    for c in &sheet.palette {
        if d.palette.len() < 20 && !d.palette.contains(c) {
            d.palette.push(*c)
        }
    }
}

impl crate::editor::Editor {
    /// Style sheet section of the Document Style menu.
    pub fn style_sheet_menu(&mut self, ui: &mut eframe::egui::Ui) {
        use eframe::egui;
        ui.strong("Style sheets");
        let Ok(dir) = dir() else {
            ui.small("No settings folder");
            return;
        };
        let sheets = list_in(&dir);
        if sheets.is_empty() {
            ui.small("No saved style sheets");
        }
        for (name, path) in &sheets {
            if ui
                .button(name)
                .on_hover_text("Apply this style sheet to the document")
                .clicked()
            {
                match StyleSheet::load(path) {
                    Ok(sheet) => {
                        let mut d = self.doc.clone();
                        apply(&mut d, &sheet);
                        self.cmds.action = Some(format!("Apply {name}"));
                        self.change(d);
                        self.status = format!("Applied style sheet {name}");
                        self.fit = true;
                    }
                    Err(e) => self.error = Some(e),
                }
                ui.close_menu()
            }
        }
        let id = egui::Id::new("style_sheet_name");
        let mut name: String = ui.ctx().data(|m| m.get_temp(id)).unwrap_or_default();
        ui.horizontal(|ui| {
            ui.add(
                egui::TextEdit::singleline(&mut name)
                    .hint_text("Style sheet name")
                    .desired_width(130.),
            );
            if ui
                .add_enabled(!name.trim().is_empty(), egui::Button::new("Save"))
                .on_hover_text("Save the current document settings as a style sheet")
                .clicked()
            {
                match save_in(&dir, &name, &self.doc) {
                    Ok(_) => {
                        self.status = format!("Saved style sheet {}", name.trim());
                        name.clear()
                    }
                    Err(e) => self.error = Some(e),
                }
            }
        });
        ui.ctx().data_mut(|m| m.insert_temp(id, name));
        if ui.button("Apply Settings from…").clicked() {
            ui.close_menu();
            if let Some(p) = crate::docstyle::dialog()
                .add_filter("Style sheet", &["json"])
                .set_directory(&dir)
                .pick_file()
            {
                match StyleSheet::load(&p) {
                    Ok(sheet) => {
                        let mut d = self.doc.clone();
                        apply(&mut d, &sheet);
                        self.cmds.action = Some("Apply Settings".into());
                        self.change(d);
                        self.fit = true;
                    }
                    Err(e) => self.error = Some(e),
                }
            }
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn temp_dir(tag: &str) -> PathBuf {
        let d = std::env::temp_dir().join(format!("bondpaper-styles-{tag}-{}", std::process::id()));
        let _ = std::fs::remove_dir_all(&d);
        d
    }

    #[test]
    fn save_restart_apply_keeps_the_bond_length() {
        let dir = temp_dir("roundtrip");
        let mut source = Doc::from_smiles("c1ccccc1").unwrap();
        crate::docstyle::apply_preset(&mut source, crate::docstyle::preset("ACS Document 1996").unwrap());
        source.style.bond_length = 36.;
        source.style.margin_width = 3.5;
        source.doc_settings.caption_font = Some("Times New Roman".into());
        source.palette = vec![[200, 0, 0]];
        let path = save_in(&dir, "My ACS", &source).unwrap();
        assert!(path.ends_with("My ACS.json"));
        // "Restart": nothing is kept in memory, the list is read from disk.
        let list = list_in(&dir);
        assert_eq!(list.len(), 1);
        assert_eq!(list[0].0, "My ACS");
        let sheet = StyleSheet::load(&list[0].1).unwrap();
        let mut d = Doc::from_smiles("CCO").unwrap();
        d.palette = vec![[200, 0, 0], [0, 0, 200]];
        apply(&mut d, &sheet);
        assert_eq!(d.style.bond_length, 36.);
        assert_eq!(d.style.margin_width, 3.5);
        assert!((L * d.style.scale - 14.4).abs() < 1e-4);
        let printed = crate::docstyle::mean_bond_pt(&d).unwrap();
        assert!((printed - 14.4).abs() < 0.01, "{printed}");
        assert_eq!(d.doc_settings.caption_font.as_deref(), Some("Times New Roman"));
        // Palette merged without duplicates.
        assert_eq!(d.palette, vec![[200, 0, 0], [0, 0, 200]]);
        // Saving again under the same name replaces the sheet.
        save_in(&dir, "My ACS", &d).unwrap();
        assert_eq!(list_in(&dir).len(), 1);
        assert!(save_in(&dir, "  ", &d).is_err());
        let _ = std::fs::remove_dir_all(&dir);
    }

    #[test]
    fn generated_journal_presets_carry_their_values() {
        use crate::docstyle::preset;
        let slide = preset("New Slide").unwrap();
        assert_eq!((slide.bond_pt, slide.bold_pt, slide.line_pt), (30., 4., 1.6));
        assert_eq!((slide.label_pt, slide.caption_pt), (12., 16.));
        let mut d = Doc::from_smiles("CCO").unwrap();
        crate::docstyle::apply_preset(&mut d, preset("Dark Mode").unwrap());
        assert!(d.doc_settings.background.is_some());
        assert!(d.style.ink.iter().all(|c| *c > 200));
        assert!((crate::docstyle::mean_bond_pt(&d).unwrap() - 14.4).abs() < 0.01);
        crate::docstyle::apply_preset(&mut d, preset("Helv. Chim. Acta").unwrap());
        assert!(d.doc_settings.background.is_none());
        assert_eq!(d.style.ink, DrawingStyle::default().ink);
        assert!((d.style.bold * d.style.scale - 2.9).abs() < 1e-3);
        crate::docstyle::apply_preset(&mut d, preset("J. Mol. Mod. 2 Column").unwrap());
        assert_eq!(d.print.page_def, crate::pagedef::PageDef::Reaction2);
        assert_eq!(d.doc_settings.label_font.as_deref(), Some("Times New Roman"));
        crate::docstyle::apply_preset(&mut d, preset("SYNTHESIS/SYNLETT").unwrap());
        assert_eq!(d.style.paper, crate::style::Paper::A4);
        assert!((crate::docstyle::mean_bond_pt(&d).unwrap() - 17.).abs() < 0.01);
    }
}
