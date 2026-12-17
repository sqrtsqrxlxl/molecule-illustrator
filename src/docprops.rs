//! File ▸ Document Properties… (R5-5, ChemDraw's model since R10-4): typed
//! name/value pairs kept with the document. Each property is a String, a
//! Whole Number or a Decimal and has a rule, Required, Recommended or
//! Optional. The dialog shows a status per row and sorts by any column.
//! Save holds back while a Required property is empty or a value does not
//! match its type; an empty Recommended property asks before saving (R11-3).
//!
//! In CDXML and CDX properties are written in ChemDraw's own form (R11-3,
//! checked against a file saved by ChemDraw 23): a `<DocumentProperties>`
//! element as the last child of `<CDXML>`, holding one
//! `<Property id Name Rule Type>value</Property>` per property, with the
//! rules `Required` / `Recommended` / `Optional` and the types `String` /
//! `Integer` / `Float` (Whole Number and Decimal here). In CDX these are
//! objects 0x8030 and 0x8031 (see `cdx.rs`). Bondpaper's older form,
//! `<property Name Type Value Rule Required/>` children of the page, is
//! still read. Files from before R10-4 (Text/Number/Date and a Required
//! flag) are upgraded by [`crate::migrate::upgrade_doc_properties`].
use crate::{editor::Editor, model::Doc};
use eframe::egui::*;
use serde::{Deserialize, Serialize};

/// Most properties a document keeps.
pub const MAX: usize = 100;
const NAME_LIMIT: usize = 64;
const VALUE_LIMIT: usize = 4096;

/// The type of a property value. `Text`, `Number` and `Date` are the types
/// of files from before R10-4; they load and are upgraded on load.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq, Serialize, Deserialize)]
pub enum PropType {
    Text,
    Number,
    Date,
    #[default]
    String,
    WholeNumber,
    Decimal,
}
impl PropType {
    /// The types the dialog offers.
    pub const ALL: [Self; 3] = [Self::String, Self::WholeNumber, Self::Decimal];
    pub fn name(self) -> &'static str {
        match self {
            Self::Text => "Text",
            Self::Number => "Number",
            Self::Date => "Date",
            Self::String => "String",
            Self::WholeNumber => "Whole Number",
            Self::Decimal => "Decimal",
        }
    }
    pub fn from_name(s: &str) -> Self {
        let key: String = s.chars().filter(|c| !c.is_whitespace()).collect::<String>().to_lowercase();
        match key.as_str() {
            "text" => Self::Text,
            "number" => Self::Number,
            "date" => Self::Date,
            "wholenumber" | "integer" | "int" => Self::WholeNumber,
            "decimal" | "float" | "double" | "real" => Self::Decimal,
            _ => Self::String,
        }
    }
}

/// How much a property asks to be filled in.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq, PartialOrd, Ord, Serialize, Deserialize)]
pub enum PropRule {
    Required,
    Recommended,
    #[default]
    Optional,
}
impl PropRule {
    pub const ALL: [Self; 3] = [Self::Required, Self::Recommended, Self::Optional];
    pub fn name(self) -> &'static str {
        match self {
            Self::Required => "Required",
            Self::Recommended => "Recommended",
            Self::Optional => "Optional",
        }
    }
    pub fn from_name(s: &str) -> Option<Self> {
        Self::ALL.into_iter().find(|r| r.name().eq_ignore_ascii_case(s.trim()))
    }
}

/// What the Status column shows for a property.
#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord)]
pub enum Status {
    /// A Required property without a value: Save holds back.
    Missing,
    /// A value that does not match the type: Save holds back.
    Invalid,
    /// A Recommended property without a value: shown, Save goes ahead.
    Suggested,
    Ok,
}
impl Status {
    pub fn name(self) -> &'static str {
        match self {
            Self::Missing => "Missing (required)",
            Self::Invalid => "Invalid value",
            Self::Suggested => "Missing (recommended)",
            Self::Ok => "OK",
        }
    }
    /// True when Save waits for this property.
    pub fn blocks(self) -> bool {
        matches!(self, Self::Missing | Self::Invalid)
    }
}

#[derive(Clone, Debug, Default, PartialEq, Serialize, Deserialize)]
#[serde(default)]
pub struct DocProperty {
    pub name: String,
    pub kind: PropType,
    pub value: String,
    /// Kept equal to `rule == Required` so older Bondpaper versions read it;
    /// it alone decides the rule of a property saved before R10-4.
    pub required: bool,
    /// Required / Recommended / Optional (R10-4). `None` only in files from
    /// before R10-4; [`DocProperty::effective_rule`] reads `required` then.
    #[serde(default)]
    pub rule: Option<PropRule>,
}
/// True for a calendar date written YYYY-MM-DD (a String value pasted from
/// a pre-R10-4 Date property is accepted as is).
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
/// True for a whole number: an optional sign and digits, within 64 bits.
pub fn valid_whole(s: &str) -> bool {
    let t = s.trim();
    let digits = t.strip_prefix(['+', '-']).unwrap_or(t);
    !digits.is_empty() && digits.chars().all(|c| c.is_ascii_digit()) && t.parse::<i64>().is_ok()
}
/// True for a decimal number: sign, digits, one point and an optional
/// exponent (no "inf" or "NaN").
pub fn valid_decimal(s: &str) -> bool {
    let t = s.trim();
    t.chars().any(|c| c.is_ascii_digit())
        && t.chars().all(|c| c.is_ascii_digit() || matches!(c, '+' | '-' | '.' | 'e' | 'E'))
        && t.parse::<f64>().is_ok_and(f64::is_finite)
}
impl DocProperty {
    /// A property of ChemDraw's model.
    pub fn new(name: &str, kind: PropType, value: &str, rule: PropRule) -> Self {
        Self {
            name: name.into(),
            kind,
            value: value.into(),
            required: rule == PropRule::Required,
            rule: Some(rule),
        }
    }
    /// The rule, reading the Required flag of a property saved before R10-4.
    pub fn effective_rule(&self) -> PropRule {
        self.rule.unwrap_or(if self.required { PropRule::Required } else { PropRule::Optional })
    }
    /// Sets the rule and keeps the Required flag in step.
    pub fn set_rule(&mut self, rule: PropRule) {
        self.rule = Some(rule);
        self.required = rule == PropRule::Required;
    }
    pub fn status(&self) -> Status {
        let v = self.value.trim();
        if v.is_empty() {
            return match self.effective_rule() {
                PropRule::Required => Status::Missing,
                PropRule::Recommended => Status::Suggested,
                PropRule::Optional => Status::Ok,
            };
        }
        let ok = match self.kind {
            PropType::Text | PropType::String => true,
            PropType::WholeNumber => valid_whole(v),
            PropType::Decimal | PropType::Number => valid_decimal(v),
            PropType::Date => valid_date(v),
        };
        if ok {
            Status::Ok
        } else {
            Status::Invalid
        }
    }
    /// What is wrong with the value, if Save has to wait for it.
    pub fn problem(&self) -> Option<&'static str> {
        match self.status() {
            Status::Missing => Some("is required"),
            Status::Invalid => Some(match self.kind {
                PropType::WholeNumber => "is not a whole number",
                PropType::Decimal | PropType::Number => "is not a decimal number",
                PropType::Date => "is not a date (YYYY-MM-DD)",
                _ => "is not valid",
            }),
            _ => None,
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
/// Names of Recommended properties that are still empty.
pub fn suggestions(list: &[DocProperty]) -> Vec<String> {
    list.iter().filter(|p| p.status() == Status::Suggested).map(|p| p.name.trim().to_string()).collect()
}
/// Cleans properties read from a file or set by the dialog: old types and
/// flags upgraded, names trimmed and unique, no control characters,
/// lengths and count limited.
pub fn sanitize(d: &mut Doc) {
    crate::migrate::upgrade_doc_properties(&mut d.properties);
    let mut seen = std::collections::HashSet::new();
    let clean = |s: &str, n: usize| -> String { s.chars().filter(|c| !c.is_control()).take(n).collect() };
    d.properties.retain_mut(|p| {
        p.name = clean(&p.name, NAME_LIMIT).trim().to_string();
        p.value = clean(&p.value, VALUE_LIMIT);
        !p.name.is_empty() && seen.insert(p.name.to_lowercase())
    });
    d.properties.truncate(MAX);
}

/// ChemDraw's type token for a property type (`String`, `Integer`,
/// `Float`). Types of files from before R10-4 map to the type they are
/// upgraded to (a Number that is a whole number is upgraded on load, so
/// only a fractional one is left here).
pub fn chemdraw_type(t: PropType) -> &'static str {
    match t {
        PropType::WholeNumber => "Integer",
        PropType::Decimal | PropType::Number => "Float",
        PropType::Text | PropType::Date | PropType::String => "String",
    }
}
/// The property type of ChemDraw's type token; `None` for a token ChemDraw
/// does not write.
pub fn from_chemdraw_type(s: &str) -> Option<PropType> {
    match s.trim() {
        "String" => Some(PropType::String),
        "Integer" => Some(PropType::WholeNumber),
        "Float" => Some(PropType::Decimal),
        _ => None,
    }
}

/// The document's `<DocumentProperties>` element in ChemDraw's form (empty
/// when there are none). It goes after the page, as the last child of
/// `<CDXML>`.
pub fn cdxml(d: &Doc, next: &mut usize) -> String {
    if d.properties.is_empty() {
        return String::new();
    }
    let mut s = String::from("<DocumentProperties>");
    for p in &d.properties {
        s += &format!(
            r#"<Property id="{next}" Name="{}" Rule="{}" Type="{}">{}</Property>"#,
            crate::files::escape(&p.name),
            p.effective_rule().name(),
            chemdraw_type(p.kind),
            crate::files::escape(&p.value),
        );
        *next += 1
    }
    s + "</DocumentProperties>"
}
/// Reads ChemDraw's `<DocumentProperties>` (a child of `<CDXML>`) and
/// Bondpaper's older `<property>` elements of the page (or document).
pub fn read_cdxml(root: roxmltree::Node, d: &mut Doc) {
    for n in root.descendants().filter(|n| n.is_element()) {
        let parent = n.parent_element();
        let parent_is = |tag: &str| parent.is_some_and(|p| p.has_tag_name(tag));
        if n.has_tag_name("Property") && parent_is("DocumentProperties") {
            let kind = n.attribute("Type").map_or(PropType::String, |t| from_chemdraw_type(t).unwrap_or_else(|| PropType::from_name(t)));
            let rule = n.attribute("Rule").and_then(PropRule::from_name).unwrap_or(PropRule::Optional);
            let value: String = n.children().filter(|c| c.is_text()).filter_map(|c| c.text()).collect();
            d.properties.push(DocProperty::new(n.attribute("Name").unwrap_or_default(), kind, &value, rule));
        } else if n.has_tag_name("property") && (parent_is("page") || parent_is("CDXML")) {
            d.properties.push(DocProperty {
                name: n.attribute("Name").unwrap_or_default().to_string(),
                kind: PropType::from_name(n.attribute("Type").unwrap_or_default()),
                value: n.attribute("Value").unwrap_or_default().to_string(),
                required: n.attribute("Required") == Some("yes"),
                rule: n.attribute("Rule").and_then(PropRule::from_name),
            })
        }
    }
    sanitize(d)
}

/// A column of the dialog, for sorting.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Column {
    Name,
    Type,
    Value,
    Rule,
    Status,
}
impl Column {
    pub const ALL: [Self; 5] = [Self::Name, Self::Type, Self::Value, Self::Rule, Self::Status];
    pub fn name(self) -> &'static str {
        match self {
            Self::Name => "Name",
            Self::Type => "Type",
            Self::Value => "Value",
            Self::Rule => "Rule",
            Self::Status => "Status",
        }
    }
}
/// Sorts rows by a column, ascending; when they already are, descending.
pub fn sort_rows(rows: &mut [DocProperty], col: Column) {
    let key = |a: &DocProperty, b: &DocProperty| -> std::cmp::Ordering {
        match col {
            Column::Name => a.name.to_lowercase().cmp(&b.name.to_lowercase()),
            Column::Type => a.kind.name().cmp(b.kind.name()),
            Column::Value => match (a.value.trim().parse::<f64>(), b.value.trim().parse::<f64>()) {
                (Ok(x), Ok(y)) => x.total_cmp(&y),
                // Numbers before text, so the order stays total.
                (Ok(_), Err(_)) => std::cmp::Ordering::Less,
                (Err(_), Ok(_)) => std::cmp::Ordering::Greater,
                _ => a.value.to_lowercase().cmp(&b.value.to_lowercase()),
            },
            Column::Rule => a.effective_rule().cmp(&b.effective_rule()),
            Column::Status => a.status().cmp(&b.status()),
        }
    };
    if rows.windows(2).all(|w| key(&w[0], &w[1]) != std::cmp::Ordering::Greater) {
        rows.sort_by(|a, b| key(b, a))
    } else {
        rows.sort_by(key)
    }
}

/// The Document Properties dialog: rows being edited and, when Save
/// opened it, the save to finish.
#[derive(Clone, Debug, Default, PartialEq)]
pub struct Draft {
    pub rows: Vec<DocProperty>,
    /// (Save As, command after saving) when the dialog stands in for Save.
    pub save: Option<(bool, Option<&'static str>)>,
}

/// The question Save asks while Recommended properties are empty (R11-3):
/// save anyway, fill them in, or cancel.
#[derive(Clone, Debug, PartialEq)]
pub struct Recommended {
    /// The empty Recommended properties, by name.
    pub names: Vec<String>,
    /// Save As, and the command to run after saving.
    pub save_as: bool,
    pub then: Option<&'static str>,
}
/// An answer to [`Recommended`].
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum RecommendedAnswer {
    SaveAnyway,
    FillIn,
    Cancel,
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
    /// Save checks the document properties first: with a Required property
    /// empty or a value of the wrong type, the dialog opens and the save
    /// waits for it. Returns true when the save is held back. Empty
    /// Recommended properties do not hold the save back.
    ///
    /// With every Required property filled in but a Recommended one empty,
    /// Save asks first (R11-3): save anyway, fill them in, or cancel.
    pub fn hold_save_for_properties(&mut self, save_as: bool, then: Option<&'static str>) -> bool {
        let past = std::mem::take(&mut self.r55.past_recommended);
        if problems(&self.doc.properties).is_empty() {
            let names = suggestions(&self.doc.properties);
            if past || names.is_empty() {
                return false;
            }
            self.r55.recommended = Some(Recommended { names, save_as, then });
            self.pending = None;
            self.status = "Some recommended document properties are empty".into();
            return true;
        }
        self.open_doc_properties(Some((save_as, then)));
        self.pending = None;
        self.status = "Fill in the required document properties to save".into();
        true
    }
    /// Answers the Recommended-properties question.
    pub fn answer_recommended(&mut self, answer: RecommendedAnswer) {
        let Some(q) = self.r55.recommended.take() else { return };
        match answer {
            RecommendedAnswer::SaveAnyway => {
                self.r55.past_recommended = true;
                self.save_native(q.save_as, q.then);
                self.r55.past_recommended = false;
            }
            RecommendedAnswer::FillIn => self.open_doc_properties(Some((q.save_as, q.then))),
            RecommendedAnswer::Cancel => self.status = "Save cancelled".into(),
        }
    }
    /// The Recommended-properties question, while Save asks it.
    pub fn recommended_properties_ui(&mut self, ctx: &Context) {
        let Some(q) = self.r55.recommended.clone() else { return };
        let mut answer = None;
        Modal::new(Id::new("recommended-properties")).show(ctx, |ui| {
            ui.heading("Recommended properties are empty");
            ui.label(format!(
                "This document recommends filling in {}. You can save it as it is, or fill {} in first.",
                q.names.join(", "),
                if q.names.len() == 1 { "it" } else { "them" }
            ));
            ui.separator();
            ui.horizontal(|ui| {
                if ui.button("Save Anyway").clicked() {
                    answer = Some(RecommendedAnswer::SaveAnyway)
                }
                if ui.button("Fill In…").clicked() {
                    answer = Some(RecommendedAnswer::FillIn)
                }
                if ui.button("Cancel").clicked() || ui.input(|i| i.key_pressed(Key::Escape)) {
                    answer = Some(RecommendedAnswer::Cancel)
                }
            });
        });
        if let Some(a) = answer {
            self.answer_recommended(a)
        }
    }
    /// OK (or Save) in the dialog.
    pub fn finish_doc_properties(&mut self, draft: Draft) -> bool {
        if !problems(&draft.rows).is_empty() {
            self.r55.props = Some(draft);
            return false;
        }
        self.set_doc_properties(draft.rows);
        if let Some((save_as, then)) = draft.save {
            // The dialog has just shown any empty Recommended property.
            self.r55.past_recommended = true;
            self.save_native(save_as, then);
            self.r55.past_recommended = false;
        }
        true
    }
    pub fn doc_properties_ui(&mut self, ctx: &Context) {
        self.recommended_properties_ui(ctx);
        let Some(mut draft) = self.r55.props.take() else {
            return;
        };
        let mut answer = None;
        let mut open = true;
        let red = Color32::from_rgb(180, 30, 30);
        let amber = Color32::from_rgb(170, 90, 0);
        Window::new("Document Properties")
            .open(&mut open)
            .collapsible(false)
            .resizable(true)
            .default_width(640.)
            .show(ctx, |ui| {
                if draft.save.is_some() {
                    ui.colored_label(amber, "This document has required properties. Fill them in to save.");
                }
                ui.small("Typed name and value pairs saved with the document. Click a column heading to sort.");
                let mut remove = None;
                let mut sort = None;
                ScrollArea::vertical().max_height(320.).show(ui, |ui| {
                    Grid::new("doc_props").num_columns(6).spacing([6., 4.]).show(ui, |ui| {
                        for c in Column::ALL {
                            if ui.add(Button::new(RichText::new(c.name()).strong()).frame(false)).clicked() {
                                sort = Some(c)
                            }
                        }
                        ui.end_row();
                        for (i, p) in draft.rows.iter_mut().enumerate() {
                            ui.add(TextEdit::singleline(&mut p.name).desired_width(120.).char_limit(NAME_LIMIT));
                            ComboBox::from_id_salt(("prop type", i))
                                .selected_text(p.kind.name())
                                .width(100.)
                                .show_ui(ui, |ui| {
                                    for t in PropType::ALL {
                                        ui.selectable_value(&mut p.kind, t, t.name());
                                    }
                                });
                            let hint = match p.kind {
                                PropType::WholeNumber => "0",
                                PropType::Decimal | PropType::Number => "0.0",
                                PropType::Date => "YYYY-MM-DD",
                                _ => "",
                            };
                            let status = p.status();
                            let mut edit = TextEdit::singleline(&mut p.value)
                                .desired_width(170.)
                                .char_limit(VALUE_LIMIT)
                                .hint_text(hint);
                            if status == Status::Invalid {
                                edit = edit.text_color(red)
                            }
                            ui.add(edit);
                            let mut rule = p.effective_rule();
                            ComboBox::from_id_salt(("prop rule", i))
                                .selected_text(rule.name())
                                .width(100.)
                                .show_ui(ui, |ui| {
                                    for r in PropRule::ALL {
                                        ui.selectable_value(&mut rule, r, r.name());
                                    }
                                });
                            if Some(rule) != p.rule {
                                p.set_rule(rule)
                            }
                            let color = match status {
                                Status::Ok => ui.visuals().weak_text_color(),
                                Status::Suggested => amber,
                                _ => red,
                            };
                            ui.colored_label(color, status.name());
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
                if let Some(c) = sort {
                    sort_rows(&mut draft.rows, c)
                }
                if ui
                    .add_enabled(draft.rows.len() < MAX, Button::new("Add Property"))
                    .clicked()
                {
                    draft.rows.push(DocProperty::new("", PropType::String, "", PropRule::Optional))
                }
                let issues = problems(&draft.rows);
                for p in issues.iter().take(6) {
                    ui.colored_label(red, p);
                }
                let later = suggestions(&draft.rows);
                if !later.is_empty() {
                    ui.colored_label(amber, format!("Recommended but empty: {}", later.join(", ")));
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
