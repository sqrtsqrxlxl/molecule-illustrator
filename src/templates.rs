use crate::{
    editor::{Editor, Tool},
    files::Result,
    model::*,
};
use eframe::egui::*;

const BUILTINS: &[(&str, &str)] = &[
    ("Me", "*C"),
    ("Et", "*CC"),
    ("iPr", "*C(C)C"),
    ("tBu", "*C(C)(C)C"),
    ("Ac", "*C(=O)C"),
    ("Ph", "*c1ccccc1"),
    ("Bn", "*Cc1ccccc1"),
    ("OMe", "*OC"),
    ("OEt", "*OCC"),
    ("CF3", "*C(F)(F)F"),
    ("CO2Me", "*C(=O)OC"),
    ("CN", "*C#N"),
    ("NO2", "*[N+](=O)[O-]"),
    ("Pyridine", "n1ccccc1"),
    ("Furan", "o1cccc1"),
    ("Thiophene", "s1cccc1"),
    ("Pyrrole", "[nH]1cccc1"),
    ("Piperidine", "N1CCCCC1"),
    ("Morpholine", "O1CCNCC1"),
    ("nPr", "*CCC"),
    ("nBu", "*CCCC"),
    ("sBu", "*C(C)CC"),
    ("iBu", "*CC(C)C"),
    ("Allyl", "*CC=C"),
    ("Vinyl", "*C=C"),
    ("Ethynyl", "*C#C"),
    ("Propargyl", "*CC#C"),
    ("Formyl", "*C=O"),
    ("Carboxyl", "*C(=O)O"),
    ("Amide", "*C(=O)N"),
    ("CO2Et", "*C(=O)OCC"),
    ("NH2", "*N"),
    ("NMe2", "*N(C)C"),
    ("NEt2", "*N(CC)CC"),
    ("OH", "*O"),
    ("OBn", "*OCc1ccccc1"),
    ("Boc", "*C(=O)OC(C)(C)C"),
    ("Cbz", "*C(=O)OCc1ccccc1"),
    ("TMS", "*[Si](C)(C)C"),
    ("TBS", "*[Si](C)(C)C(C)(C)C"),
    ("SMe", "*SC"),
    ("SO2Me", "*S(=O)(=O)C"),
    ("Oxirane", "C1CO1"),
    ("Oxetane", "C1COC1"),
    ("THF", "C1CCOC1"),
    ("THP", "C1CCOCC1"),
    ("1,4-Dioxane", "O1CCOCC1"),
    ("Pyrrolidine", "N1CCCC1"),
    ("Piperazine", "N1CCNCC1"),
    ("Imidazole", "c1ncc[nH]1"),
    ("Pyrazole", "c1cn[nH]c1"),
    ("Pyrimidine", "n1cnccc1"),
    ("Indole", "c1ccc2[nH]ccc2c1"),
    ("Quinoline", "c1ccc2ncccc2c1"),
    ("Naphthalene", "c1ccc2ccccc2c1"),
];

#[derive(Default)]
pub struct Library {
    pub open: bool,
    pub query: String,
    catalog: crate::catalog::Catalog,
    editing: Option<(usize, String)>,
    removing: Option<usize>,
    warning: Option<String>,
    pub new_name: String,
    pub active: Doc,
    pub name: String,
}
impl Library {
    pub fn builtin(name: &str) -> Result<Doc> {
        let s = BUILTINS
            .iter()
            .find(|x| x.0 == name)
            .ok_or("Unknown fragment")?
            .1;
        Doc::from_smiles(s)
    }
}
impl Doc {
    pub fn stamp(&mut self, template: &Doc, p: Vec2, q: Vec2) -> Vec<usize> {
        let base = self.atoms.len();
        let star = template.atoms.iter().position(|a| a.e == "*");
        let anchor = self.near(p, 12.);
        let mut skip = None;
        let (lo, hi) = template.bounds();
        let mut origin = (lo + hi) * 0.5;
        let mut dest = p;
        let mut angle = 0.;
        if let Some(star) = star {
            origin = template.atoms[star].p;
            if let Some(edge) = template.bonds.iter().find(|b| b.0 == star || b.1 == star) {
                let v = template.atoms[edge.0 + edge.1 - star].p - origin;
                if let Some(i) = anchor {
                    skip = Some(star);
                    dest = self.atoms[i].p;
                    angle = if (q - p).length() > 8. {
                        (q - p).angle()
                    } else {
                        (self.extend(dest) - dest).angle()
                    };
                    angle -= v.angle();
                } else if (q - p).length() > 8. {
                    angle = (q - p).angle() - v.angle()
                }
            }
        } else if (q - p).length() > 8. {
            angle = (q - p).angle()
        }
        let mut ids = vec![];
        for (j, a) in template.atoms.iter().enumerate() {
            if skip == Some(j) {
                ids.push(anchor.unwrap());
                continue;
            }
            let i = self.add(dest + emath::Rot2::from_angle(angle) * (a.p - origin), &a.e);
            self.atoms[i].q = a.q;
            self.atoms[i].isotope = a.isotope;
            self.atoms[i].map = a.map;
            self.atoms[i].number = a.number.clone();
            if let Some(v) = self.atoms[i].number.offset.as_mut() {
                *v = emath::Rot2::from_angle(angle) * *v
            }
            self.atoms[i].fixed_h = a.fixed_h;
            self.atoms[i].radical = a.radical;
            ids.push(i)
        }
        for &Bond(a, b, k) in &template.bonds {
            self.link(ids[a], ids[b], k)
        }
        (base..self.atoms.len()).collect()
    }
}

fn preview(ui: &mut Ui, d: &Doc) {
    let (r, _) = ui.allocate_exact_size(vec2(192., 116.), Sense::hover());
    let p = ui.painter_at(r);
    p.rect_filled(r, 4., Color32::WHITE);
    let (lo, hi) = d.drawing_bounds();
    let z = (vec2(162., 88.) / (hi - lo + Vec2::splat(20.)))
        .min_elem()
        .min(1.4);
    for m in d.marks(true) {
        m.draw(&p, r.center() - (lo + hi) * 0.5 * z, z, false)
    }
}
enum Action {
    Add(String, Doc),
    Rename(usize, String),
    Remove(usize),
    Import,
    Export,
    Reload,
}
impl Library {
    pub fn reload(&mut self) {
        self.editing = None;
        self.removing = None;
        match crate::catalog::location().and_then(|p| crate::catalog::Catalog::load(&p)) {
            Ok(c) => {
                self.catalog = c;
                self.warning = None
            }
            Err(e) => self.warning = Some(e),
        }
    }
    fn apply(&mut self, action: Action) -> Result<()> {
        let path = crate::catalog::location()?;
        let mut next = self.catalog.clone();
        let dialog = || rfd::FileDialog::new().add_filter("Template library", &["bondlib"]);
        match action {
            Action::Add(name, d) => next.fragments.push((name, d)),
            Action::Rename(i, name) => next.fragments[i].0 = name,
            Action::Remove(i) => {
                next.fragments.remove(i);
            }
            Action::Reload => {
                self.reload();
                return Ok(());
            }
            Action::Export => {
                if let Some(mut dest) = dialog().set_file_name("My templates.bondlib").save_file() {
                    if dest.extension().is_none() {
                        dest.set_extension("bondlib");
                        if dest.exists() {
                            return Err(
                                "Choose the existing file explicitly to overwrite it.".into()
                            );
                        }
                    }
                    if !dest
                        .extension()
                        .unwrap_or_default()
                        .eq_ignore_ascii_case("bondlib")
                    {
                        return Err("Choose a .bondlib file".into());
                    }
                    if dest.exists() && dest.canonicalize().ok() == path.canonicalize().ok() {
                        return Err("Choose a different destination from the active library".into());
                    }
                    self.catalog.export(&dest)?;
                }
                self.warning = None;
                return Ok(());
            }
            Action::Import => {
                let Some(source) = dialog().pick_file() else {
                    return Ok(());
                };
                next.merge(&source)?;
            }
        }
        self.catalog.commit(&path, next)?;
        self.warning = None;
        self.new_name.clear();
        self.query.clear();
        self.editing = None;
        self.removing = None;
        Ok(())
    }
}
impl Editor {
    pub fn library_ui(&mut self, ctx: &Context) {
        if !self.library.open {
            return;
        }
        let mut open = true;
        Window::new("Structure templates")
            .open(&mut open)
            .default_width(390.)
            .show(ctx, |ui| {
                ui.add(TextEdit::singleline(&mut self.library.query).hint_text("Find a fragment"));
                ui.small("Click to place, drag to rotate. A star connects to an existing atom.");
                let query = self.library.query.to_lowercase();
                let mut choice = None;
                let mut action = None;
                ui.separator();
                ui.horizontal(|ui| {
                    ui.add(
                        TextEdit::singleline(&mut self.library.new_name)
                            .char_limit(64)
                            .hint_text("New template name")
                            .desired_width(165.),
                    );
                    let name = self.library.new_name.trim().to_owned();
                    if ui
                        .add_enabled(
                            !name.is_empty() && !self.doc.atoms.is_empty(),
                            Button::new("Add from drawing"),
                        )
                        .clicked()
                    {
                        let d = if self.selection.atoms.is_empty() {
                            self.doc
                                .subset(&(0..self.doc.atoms.len()).collect::<Vec<_>>())
                        } else {
                            self.doc.subset(&self.selection.atoms)
                        };
                        action = Some(Action::Add(name, d));
                    }
                });
                ui.small("Saves selected atoms or the whole structure on this computer.");
                let lib = &mut self.library;
                ui.horizontal(|ui| {
                    ui.strong("My templates");
                    if ui.small_button("Import").clicked() {
                        action = Some(Action::Import)
                    }
                    if ui
                        .add_enabled(
                            !lib.catalog.fragments.is_empty(),
                            Button::new("Export").small(),
                        )
                        .clicked()
                    {
                        action = Some(Action::Export)
                    }
                    if ui.small_button("Reload").clicked() {
                        action = Some(Action::Reload)
                    }
                });
                if let Some(w) = &lib.warning {
                    ui.colored_label(Color32::DARK_RED, w);
                }
                ScrollArea::vertical().max_height(335.).show(ui, |ui| {
                    for (i, (name, d)) in lib.catalog.fragments.iter().enumerate() {
                        if !name.to_lowercase().contains(&query) {
                            continue;
                        }
                        ui.push_id(i, |ui| {
                            ui.horizontal_wrapped(|ui| {
                                if lib.removing == Some(i) {
                                    ui.label(format!("Remove {name}?"));
                                    if ui.small_button("Remove").clicked() {
                                        action = Some(Action::Remove(i))
                                    }
                                    if ui.small_button("Cancel").clicked() {
                                        lib.removing = None
                                    }
                                } else if let Some((_, text)) =
                                    lib.editing.as_mut().filter(|(id, _)| *id == i)
                                {
                                    ui.add(
                                        TextEdit::singleline(text)
                                            .desired_width(160.)
                                            .char_limit(64),
                                    );
                                    if ui.small_button("Save").clicked() {
                                        action = Some(Action::Rename(i, text.trim().into()))
                                    }
                                    if ui.small_button("Cancel").clicked() {
                                        lib.editing = None
                                    }
                                } else {
                                    if ui.button(name).on_hover_ui(|ui| preview(ui, d)).clicked() {
                                        choice = Some((name.clone(), Ok(d.clone())))
                                    }
                                    if ui.small_button("Rename").clicked() {
                                        lib.editing = Some((i, name.clone()));
                                        lib.removing = None
                                    }
                                    if ui.small_button("Remove").clicked() {
                                        lib.removing = Some(i);
                                        lib.editing = None
                                    }
                                }
                            })
                        });
                    }
                    ui.strong("Functional groups and ring systems");
                    ui.horizontal_wrapped(|ui| {
                        for &(name, _) in BUILTINS {
                            if name.to_lowercase().contains(&query)
                                && ui
                                    .button(name)
                                    .on_hover_ui(|ui| {
                                        if let Ok(d) = Library::builtin(name) {
                                            preview(ui, &d)
                                        }
                                    })
                                    .clicked()
                            {
                                choice = Some((name.to_string(), Library::builtin(name)))
                            }
                        }
                    });
                    ui.strong("Regular rings");
                    ui.horizontal_wrapped(|ui| {
                        for n in 3..=16 {
                            let name = format!("Cyclo C{n}");
                            if name.to_lowercase().contains(&query) && ui.button(&name).clicked() {
                                let mut d = Doc::default();
                                d.ring(Vec2::ZERO, n, false);
                                choice = Some((name, Ok(d)))
                            }
                        }
                    });
                });
                if let Some(a) = action {
                    if let Err(e) = lib.apply(a) {
                        lib.warning = Some(e)
                    }
                }
                if let Some((name, res)) = choice {
                    match res {
                        Ok(d) => {
                            self.library.name = name;
                            self.library.active = d;
                            self.tool = Tool::Template;
                            self.library.open = false;
                            self.selection = Default::default()
                        }
                        Err(e) => self.error = Some(e),
                    }
                }
            });
        self.library.open &= open
    }
}
#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn all_generated_fragments() {
        for &(name, _) in BUILTINS {
            let d = Library::builtin(name).unwrap_or_else(|e| panic!("{name}: {e}"));
            assert!(
                d.analyze()
                    .warnings
                    .iter()
                    .all(|(i, _)| d.atoms[*i].e == "*"),
                "{name}"
            )
        }
    }
}
