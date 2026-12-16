//! File ▸ Document Properties… (R5-5): typed name/value pairs kept with the
//! document. Each property is Text, Number or Date (YYYY-MM-DD) and may be
//! required; Save asks for required properties that are still empty (or
//! values that do not match their type) before it writes the file.
//! Properties are stored in .bond and written as CDXML `<property>`
//! children of the page (`Name`, `Type`, `Value`, `Required`), so CDX keeps
//! them too.
use crate::{editor::Editor, model::Doc};
use eframe::egui::*;
use serde::{Deserialize, Serialize};

/// Most properties a document keeps.
pub const MAX: usize = 100;
const NAME_LIMIT: usize = 64;
const VALUE_LIMIT: usize = 4096;

#[derive(Clone, Copy, Debug, Default, PartialEq, Eq, Serialize, Deserialize)]
pub enum PropType {
    #[default]
    Text,
    Number,
    Date,
}
impl PropType {
    pub const ALL: [Self; 3] = [Self::Text, Self::Number, Self::Date];
    pub fn name(self) -> &'static str {
        match self {
            Self::Text => "Text",
            Self::Number => "Number",
            Self::Date => "Date",
        }
    }
    pub fn from_name(s: &str) -> Self {
        Self::ALL
            .into_iter()
            .find(|t| t.name().eq_ignore_ascii_case(s.trim()))
            .unwrap_or_default()
    }
}

#[derive(Clone, Debug, Default, PartialEq, Serialize, Deserialize)]
#[serde(default)]
pub struct DocProperty {
    pub name: String,
    pub kind: PropType,
    pub value: String,
    pub required: bool,
}
/// True for a calendar date written YYYY-MM-DD.
pub fn valid_date(s: &str) -> bool {
    let p: Vec<&str> = s.split('-').collect();
    if p.len() != 3 || p[0].len() != 4 || p[1].len() != 2 || p[2].len() != 2 {
        return false;
    }
    if !p.iter().all(|x| x.chars().all(|c| c.is_ascii_digit())) {
        return false;
    }
    let (y, m, d): (u32, u32, u32) = (p[0].parse().unwrap_or(0), p[1].parse().unwrap_or(0), p[2].parse().unwrap_or(0));
    let leap = y % 4 == 0 && (y % 100 != 0 || y % 400 == 0);
    let days = match m {
        1 | 3 | 5 | 7 | 8 | 10 | 12 => 31,
        4 | 6 | 9 | 11 => 30,
        2 if leap => 29,
        2 => 28,
        _ => return false,
    };
    y >= 1 && (1..=days).contains(&d)
}
impl DocProperty {
    /// What is wrong with the value, if anything.
    pub fn problem(&self) -> Option<&'static str> {
        let v = self.value.trim();
        if v.is_empty() {
            return self.required.then_some("is required");
        }
        match self.kind {
            PropType::Text => None,
            PropType::Number => (!v.parse::<f64>().is_ok_and(f64::is_finite)).then_some("is not a number"),
            PropType::Date => (!valid_date(v)).then_some("is not a date (YYYY-MM-DD)"),
        }
    }
}
/// Problems that keep a document from being saved, one line each.
pub fn problems(list: &[DocProperty]) -> Vec<String> {
    let mut out = vec![];
    let mut seen = std::collections::HashSet::new();
    for p in list {
        let name = p.name.trim();
        if name.is_empty() {
            out.push("A property has no name".into());
            continue;
        }
        if !seen.insert(name.to_lowercase()) {
            out.push(format!("{name} is listed twice"));
        }
        if let Some(why) = p.problem() {
            out.push(format!("{name} {why}"))
        }
    }
    out
}
/// Cleans properties read from a file: names trimmed and unique, no
/// control characters, lengths and count limited.
pub fn sanitize(d: &mut Doc) {
    let mut seen = std::collections::HashSet::new();
    let clean = |s: &str, n: usize| -> String { s.chars().filter(|c| !c.is_control()).take(n).collect() };
    d.properties.retain_mut(|p| {
        p.name = clean(&p.name, NAME_LIMIT).trim().to_string();
        p.value = clean(&p.value, VALUE_LIMIT);
        !p.name.is_empty() && seen.insert(p.name.to_lowercase())
    });
    d.properties.truncate(MAX);
}

/// `<property>` elements for the CDXML page.
pub fn cdxml(d: &Doc, next: &mut usize) -> String {
    let mut s = String::new();
    for p in &d.properties {
        s += &format!(
            r#"<property id="{next}" Name="{}" Type="{}" Value="{}" Required="{}"/>"#,
            crate::files::escape(&p.name),
            p.kind.name(),
            crate::files::escape(&p.value),
            if p.required { "yes" } else { "no" }
        );
        *next += 1
    }
    s
}
/// Reads `<property>` elements of the page (or document).
pub fn read_cdxml(root: roxmltree::Node, d: &mut Doc) {
    for n in root.descendants().filter(|n| n.has_tag_name("property")) {
        let parent = n.parent_element().map(|p| p.tag_name().name().to_string());
        if !matches!(parent.as_deref(), Some("page" | "CDXML")) {
            continue;
        }
        d.properties.push(DocProperty {
            name: n.attribute("Name").unwrap_or_default().to_string(),
            kind: PropType::from_name(n.attribute("Type").unwrap_or_default()),
            value: n.attribute("Value").unwrap_or_default().to_string(),
            required: n.attribute("Required") == Some("yes"),
        })
    }
    sanitize(d)
}

/// The Document Properties dialog: rows being edited and, when Save
/// opened it, the save to finish.
#[derive(Clone, Debug, Default, PartialEq)]
pub struct Draft {
    pub rows: Vec<DocProperty>,
    /// (Save As, command after saving) when the dialog stands in for Save.
    pub save: Option<(bool, Option<&'static str>)>,
}

impl Editor {
    /// Opens Document Properties; `save` is the save it holds back.
    pub fn open_doc_properties(&mut self, save: Option<(bool, Option<&'static str>)>) {
        self.r55.props = Some(Draft {
            rows: self.doc.properties.clone(),
            save,
        })
    }
    /// Replaces the document properties (one undo step).
    pub fn set_doc_properties(&mut self, rows: Vec<DocProperty>) {
        let mut d = self.doc.clone();
        d.properties = rows;
        sanitize(&mut d);
        if d.properties != self.doc.properties {
            self.cmds.action = Some("Document Properties".into());
            self.change(d)
        }
    }
    /// Save checks the document properties first: with a required property
    /// empty or a value of the wrong type, the dialog opens and the save
    /// waits for it. Returns true when the save is held back.
    pub fn hold_save_for_properties(&mut self, save_as: bool, then: Option<&'static str>) -> bool {
        if problems(&self.doc.properties).is_empty() {
            return false;
        }
        self.open_doc_properties(Some((save_as, then)));
        self.pending = None;
        self.status = "Fill in the required document properties to save".into();
        true
    }
    /// OK (or Save) in the dialog.
    pub fn finish_doc_properties(&mut self, draft: Draft) -> bool {
        if !problems(&draft.rows).is_empty() {
            self.r55.props = Some(draft);
            return false;
        }
        self.set_doc_properties(draft.rows);
        if let Some((save_as, then)) = draft.save {
            self.save_native(save_as, then);
        }
        true
    }
    pub fn doc_properties_ui(&mut self, ctx: &Context) {
        let Some(mut draft) = self.r55.props.take() else {
            return;
        };
        let mut answer = None;
        let mut open = true;
        Window::new("Document Properties")
            .open(&mut open)
            .collapsible(false)
            .resizable(true)
            .default_width(520.)
            .show(ctx, |ui| {
                if draft.save.is_some() {
                    ui.colored_label(
                        Color32::from_rgb(170, 90, 0),
                        "This document has required properties. Fill them in to save.",
                    );
                }
                ui.small("Typed name and value pairs saved with the document. Dates are YYYY-MM-DD.");
                let mut remove = None;
                ScrollArea::vertical().max_height(320.).show(ui, |ui| {
                    Grid::new("doc_props").num_columns(5).spacing([6., 4.]).show(ui, |ui| {
                        ui.strong("Name");
                        ui.strong("Type");
                        ui.strong("Value");
                        ui.strong("Required");
                        ui.end_row();
                        for (i, p) in draft.rows.iter_mut().enumerate() {
                            ui.add(TextEdit::singleline(&mut p.name).desired_width(120.).char_limit(NAME_LIMIT));
                            ComboBox::from_id_salt(("prop type", i))
                                .selected_text(p.kind.name())
                                .width(80.)
                                .show_ui(ui, |ui| {
                                    for t in PropType::ALL {
                                        ui.selectable_value(&mut p.kind, t, t.name());
                                    }
                                });
                            let hint = match p.kind {
                                PropType::Text => "",
                                PropType::Number => "0.0",
                                PropType::Date => "YYYY-MM-DD",
                            };
                            let bad = p.problem().is_some();
                            let mut edit = TextEdit::singleline(&mut p.value)
                                .desired_width(190.)
                                .char_limit(VALUE_LIMIT)
                                .hint_text(hint);
                            if bad {
                                edit = edit.text_color(Color32::from_rgb(180, 30, 30))
                            }
                            ui.add(edit);
                            ui.checkbox(&mut p.required, "");
                            if ui.small_button("Remove").clicked() {
                                remove = Some(i)
                            }
                            ui.end_row();
                        }
                    });
                });
                if let Some(i) = remove {
                    draft.rows.remove(i);
                }
                if ui
                    .add_enabled(draft.rows.len() < MAX, Button::new("Add Property"))
                    .clicked()
                {
                    draft.rows.push(DocProperty::default())
                }
                let issues = problems(&draft.rows);
                for p in issues.iter().take(6) {
                    ui.colored_label(Color32::from_rgb(180, 30, 30), p);
                }
                ui.separator();
                ui.horizontal(|ui| {
                    let ok = if draft.save.is_some() { "Save" } else { "OK" };
                    if ui.add_enabled(issues.is_empty(), Button::new(ok)).clicked() {
                        answer = Some(true)
                    }
                    if ui.button("Cancel").clicked() {
                        answer = Some(false)
                    }
                });
            });
        match answer {
            Some(true) => {
                self.finish_doc_properties(draft);
            }
            Some(false) => {}
            None if open => self.r55.props = Some(draft),
            None => {}
        }
    }
}
