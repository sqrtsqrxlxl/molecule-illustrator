//! Name dialogs (R4-1): Structure ▸ Convert Name to Structure… with the
//! "Paste name below structure" option, and Structure ▸ Add Structure to
//! Dictionary… for the user dictionary (`crate::names`).
use crate::captions::Caption;
use crate::editor::Editor;
use eframe::egui::{vec2, Context, Id, Modal, TextEdit};
use std::cell::RefCell;

/// Structure menu entries of this module (after Convert Structure to Name).
pub const STRUCTURE_MENU: &[crate::commands::Cmd] = &[crate::commands::Cmd::AddToDictionary];

#[derive(Default)]
struct State {
    /// Convert Name to Structure: also paste the typed name as a caption.
    paste_name: bool,
    /// Add Structure to Dictionary: the name being typed.
    dict_name: Option<String>,
}
thread_local! {
    static STATE: RefCell<State> = RefCell::default();
}

impl Editor {
    /// Both name dialogs; called once per frame.
    pub fn name_dialogs_ui(&mut self, ctx: &Context) {
        self.name_to_structure_ui(ctx);
        self.dictionary_ui(ctx);
    }
    /// Inserts the structure for a typed name (user dictionary, built-in
    /// names, systematic names, SMILES), optionally with the name below it.
    pub fn insert_named(&mut self, text: &str, with_name: bool) -> Result<(), String> {
        let d = crate::names::resolve(text)?;
        let first = self.doc.atoms.len();
        self.insert_doc(d);
        if with_name && self.doc.atoms.len() > first {
            let pts: Vec<_> = self.doc.atoms[first..].iter().map(|a| a.p).collect();
            let lo_x = pts.iter().map(|p| p.x).fold(f32::INFINITY, f32::min);
            let hi_y = pts.iter().map(|p| p.y).fold(f32::NEG_INFINITY, f32::max);
            let mut doc = self.doc.clone();
            doc.notes.push(Caption::plain(vec2(lo_x, hi_y + 30.), text.trim().to_string()));
            self.change(doc);
        }
        Ok(())
    }
    fn name_to_structure_ui(&mut self, ctx: &Context) {
        if self.error.is_some() || self.smiles_input.is_none() {
            return;
        }
        let mut paste_name = STATE.with(|s| s.borrow().paste_name);
        Modal::new(Id::new("smi")).show(ctx, |ui| {
            ui.heading("Insert structure from SMILES or name");
            let text = self.smiles_input.as_mut().unwrap();
            ui.add(TextEdit::singleline(text).desired_width(380.));
            ui.label("SMILES, a name, a reagent abbreviation, a CAS Registry Number, a dictionary entry or an IUPAC name   e.g. CC(=O)Oc1ccccc1C(=O)O, DMAP, m-CPBA, 50-78-2, (R)-butan-2-ol");
            // What the typed text resolves to, with its CAS number.
            if let Some(e) = crate::names::entry(text) {
                ui.label(match e.cas {
                    Some(cas) => format!("{}   CAS {cas}", e.names[0]),
                    None => e.names[0].to_string(),
                });
            }
            let mut sugg: Vec<String> = crate::names::user_names()
                .into_iter()
                .filter(|n| !text.trim().is_empty() && n.to_lowercase().contains(&text.trim().to_lowercase()))
                .collect();
            sugg.extend(crate::names::suggestions(text).into_iter().map(str::to_string));
            sugg.dedup();
            sugg.truncate(8);
            if let Some(pick) = sugg.iter().find(|n| ui.small_button(n.as_str()).clicked()) {
                *text = pick.clone()
            }
            ui.checkbox(&mut paste_name, "Paste name below structure");
            ui.horizontal(|ui| {
                if ui.button("Insert").clicked() {
                    let typed = self.smiles_input.clone().unwrap_or_default();
                    match self.insert_named(&typed, paste_name) {
                        Ok(()) => {
                            self.fit = true;
                            self.smiles_input = None
                        }
                        Err(e) => self.error = Some(e),
                    }
                }
                if ui.button("Cancel").clicked() {
                    self.smiles_input = None
                }
            });
        });
        STATE.with(|s| s.borrow_mut().paste_name = paste_name);
    }
    /// Structure ▸ Add Structure to Dictionary…
    pub fn open_add_to_dictionary(&mut self) {
        STATE.with(|s| s.borrow_mut().dict_name = Some(String::new()))
    }
    /// Stores the selected structure (or the whole drawing) under `name`.
    pub fn add_to_dictionary(&mut self, name: &str) -> Result<(), String> {
        let d = if self.selection.atoms.is_empty() {
            self.doc.clone()
        } else {
            self.doc.subset(&self.selection.atoms)
        };
        crate::names::add_to_dictionary(name, &d)?;
        self.status = format!("Added \u{201c}{}\u{201d} to the dictionary", name.trim());
        Ok(())
    }
    fn dictionary_ui(&mut self, ctx: &Context) {
        let Some(mut name) = STATE.with(|s| s.borrow().dict_name.clone()) else {
            return;
        };
        let mut open = true;
        Modal::new(Id::new("add_to_dictionary")).show(ctx, |ui| {
            ui.heading("Add Structure to Dictionary");
            ui.label("Name");
            ui.add(TextEdit::singleline(&mut name).desired_width(320.));
            ui.label("Convert Name to Structure finds this name before built-in and systematic names.");
            ui.horizontal(|ui| {
                if ui.button("Add").clicked() {
                    match self.add_to_dictionary(&name) {
                        Ok(()) => open = false,
                        Err(e) => self.status = e,
                    }
                }
                if ui.button("Cancel").clicked() {
                    open = false
                }
            });
        });
        STATE.with(|s| s.borrow_mut().dict_name = open.then_some(name));
    }
}
