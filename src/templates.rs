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
    /// Template whose annotation (tooltip) is being edited (R4-4).
    noting: Option<(usize, String)>,
    warning: Option<String>,
    pub new_name: String,
    pub active: Doc,
    pub name: String,
    /// Palettes torn off into their own floating windows.
    pub torn: Vec<usize>,
}
impl Library {
    /// Templates in the loaded user catalog.
    #[cfg(test)]
    pub fn catalog_len(&self) -> usize {
        self.catalog.fragments.len()
    }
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
            // Template colours travel with the template (R4-4).
            self.atoms[i].color = a.color;
            self.atoms[i].highlight = a.highlight;
            ids.push(i)
        }
        for (n, &Bond(a, b, k)) in template.bonds.iter().enumerate() {
            self.link(ids[a], ids[b], k);
            let m = template.meta(n);
            if m.color.is_some() || m.highlight.is_some() {
                if let Some(e) = self.find(ids[a], ids[b]) {
                    let meta = self.meta_mut(e);
                    meta.color = m.color;
                    meta.highlight = m.highlight
                }
            }
        }
        let index: Vec<Option<usize>> = ids.iter().map(|&i| Some(i)).collect();
        crate::aromatic::copy_circles(template, &index, self);
        crate::attach::copy(template, &index, self);
        // Drawing objects of a template (imported ChemDraw art) come along
        // with the same placement (R6-1).
        let rot = emath::Rot2::from_angle(angle);
        let place = |v: Vec2| dest + rot * (v - origin);
        for f in &template.figures {
            let mut f = f.clone();
            f.map(&place);
            self.figures.push(f)
        }
        for a in &template.arrows {
            let mut a = a.clone();
            a.0 = place(a.0);
            a.1 = place(a.1);
            a.6 = Default::default();
            self.arrows.push(a)
        }
        (base..self.atoms.len()).collect()
    }
}

/// Tooltip of a template: its name, annotation and formula over a preview.
fn tooltip(ui: &mut Ui, name: &str, note: Option<&str>, d: &Doc) {
    ui.strong(name);
    if let Some(n) = note.filter(|n| !n.is_empty()) {
        ui.label(n);
    }
    let formula = d.summary().0;
    if !formula.is_empty() {
        ui.small(formula);
    }
    preview(ui, d)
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
#[allow(clippy::large_enum_variant)] // short-lived UI action; Doc grows with new layers
enum Action {
    Add(String, Doc),
    Rename(usize, String),
    Note(usize, String),
    Remove(usize),
    Import,
    Export,
    Reload,
}
impl Library {
    pub fn reload(&mut self) {
        self.editing = None;
        self.removing = None;
        self.noting = None;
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
            Action::Rename(i, name) => next.rename(i, name),
            Action::Note(i, note) => {
                let name = next.fragments[i].0.clone();
                next.notes.insert(name, note);
            }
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
        self.noting = None;
        Ok(())
    }
}
impl Editor {
    pub fn library_ui(&mut self, ctx: &Context) {
        self.torn_palettes_ui(ctx);
        if !self.library.open {
            return;
        }
        let mut open = true;
        let mut import_chemdraw = false;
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
                    // ChemDraw template documents become sets (R5-5).
                    if ui
                        .small_button("Import ChemDraw…")
                        .on_hover_text("Import a ChemDraw template document (.ctp, .ctr, .cts) as a template set")
                        .clicked()
                    {
                        import_chemdraw = true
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
                                    lib.noting.as_mut().filter(|(id, _)| *id == i)
                                {
                                    ui.add(
                                        TextEdit::singleline(text)
                                            .hint_text("Tooltip annotation")
                                            .desired_width(160.)
                                            .char_limit(crate::catalog::NOTE_LIMIT),
                                    );
                                    if ui.small_button("Save").clicked() {
                                        action = Some(Action::Note(i, text.trim().into()))
                                    }
                                    if ui.small_button("Cancel").clicked() {
                                        lib.noting = None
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
                                    let note = lib.catalog.note(name).or_else(|| crate::annotate::tooltip_of(d));
                                    if ui
                                        .button(name)
                                        .on_hover_ui(|ui| tooltip(ui, name, note, d))
                                        .clicked()
                                    {
                                        choice = Some((name.clone(), Ok(d.clone())))
                                    }
                                    if ui.small_button("Rename").clicked() {
                                        lib.editing = Some((i, name.clone()));
                                        lib.noting = None;
                                        lib.removing = None
                                    }
                                    if ui
                                        .small_button("Note")
                                        .on_hover_text("Annotate: the text becomes the template's tooltip")
                                        .clicked()
                                    {
                                        lib.noting = Some((i, note.unwrap_or_default().to_string()));
                                        lib.editing = None;
                                        lib.removing = None
                                    }
                                    if ui.small_button("Remove").clicked() {
                                        lib.removing = Some(i);
                                        lib.editing = None;
                                        lib.noting = None
                                    }
                                }
                            })
                        });
                    }
                    ui.strong("Palettes");
                    ui.small("Drag a template onto the drawing, or tear a palette off.");
                    for (k, (title, entries)) in palettes().iter().enumerate() {
                        if !query.is_empty()
                            && !entries.iter().any(|(n, _)| n.to_lowercase().contains(&query))
                        {
                            continue;
                        }
                        CollapsingHeader::new(*title).id_salt(("palette", k)).show(ui, |ui| {
                            if ui.small_button("Tear off").clicked() && !lib.torn.contains(&k) {
                                lib.torn.push(k)
                            }
                            if let Some(c) = palette_buttons(ui, k, entries, &query) {
                                choice = Some((c.0, Ok(c.1)))
                            }
                        });
                    }
                    if let Some(c) = Editor::library_sets_ui(ui, &query) {
                        choice = Some((c.0, Ok(c.1)))
                    }
                    ui.strong("Functional groups and ring systems");
                    ui.horizontal_wrapped(|ui| {
                        for &(name, _) in BUILTINS {
                            if name.to_lowercase().contains(&query)
                                && ui
                                    .button(name)
                                    .on_hover_ui(|ui| {
                                        if let Ok(d) = Library::builtin(name) {
                                            tooltip(ui, name, note(name), &d)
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
        self.library.open &= open;
        if import_chemdraw {
            self.import_templates_dialog()
        }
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

// ------------------------------------------------------------- palettes

/// Template dragged from a palette onto the drawing.
#[derive(Clone)]
pub struct TemplateDrag(pub String, pub Doc);

/// Buttons of one palette; returns the clicked template.
pub(crate) fn palette_buttons(ui: &mut Ui, k: usize, entries: &[(String, Doc)], query: &str) -> Option<(String, Doc)> {
    let mut out = None;
    ui.horizontal_wrapped(|ui| {
        for (j, (name, d)) in entries.iter().enumerate() {
            if !name.to_lowercase().contains(query) {
                continue;
            }
            let payload = TemplateDrag(name.clone(), d.clone());
            let r = ui
                .dnd_drag_source(Id::new(("template", k, j)), payload, |ui| {
                    ui.button(name).on_hover_ui(|ui| tooltip(ui, name, note(name), d))
                })
                .inner;
            if r.clicked() {
                out = Some((name.clone(), d.clone()))
            }
        }
    });
    out
}
/// Generated template palettes (no data copied from other programs).
type Palette = (&'static str, Vec<(String, Doc)>);
pub fn palettes() -> &'static [Palette] {
    static P: std::sync::OnceLock<Vec<Palette>> = std::sync::OnceLock::new();
    P.get_or_init(build_palettes)
}
fn smiles(name: &str, s: &str) -> Option<(String, Doc)> {
    Doc::from_smiles(s).ok().map(|d| (name.to_string(), d))
}
fn fused(sizes: &[(usize, bool)], linear: bool) -> Doc {
    use crate::rings::{place, Pattern, RingOpts, Target};
    let mut d = Doc::default();
    let mut last: Vec<usize> = vec![];
    for (k, &(n, ar)) in sizes.iter().enumerate() {
        let pat = if ar { Pattern::Benzene } else { Pattern::Saturated };
        last = if k == 0 {
            place(&mut d, Target::Empty, Vec2::ZERO, Vec2::ZERO, n, pat, RingOpts::default())
        } else {
            // Fuse on the edge opposite the previous fusion (linear) or the
            // next one around (angular).
            let m = last.len();
            let e = if linear { m / 2 } else { m / 2 - 1 };
            let (a, b) = (last[e % m], last[(e + 1) % m]);
            let bond = d.find(a, b).unwrap();
            let c = last.iter().fold(Vec2::ZERO, |s, &i| s + d.atoms[i].p) / m as f32;
            let mid = (d.atoms[a].p + d.atoms[b].p) / 2.;
            let side = mid + (mid - c).normalized() * 5.;
            let mut ids = place(&mut d, Target::Bond(bond), side, side, n, pat, RingOpts::default());
            // Number the new ring from the shared edge.
            let n = ids.len();
            let k = (0..n)
                .find(|&k| {
                    let (x, y) = (ids[k], ids[(k + 1) % n]);
                    (x == a && y == b) || (x == b && y == a)
                })
                .unwrap_or(0);
            ids.rotate_left(k);
            ids
        };
    }
    d
}
fn circle_ring(n: usize) -> Doc {
    use crate::rings::{place, Pattern, RingOpts, Target};
    let mut d = Doc::default();
    let o = RingOpts {
        delocalized: true,
        ..Default::default()
    };
    place(&mut d, Target::Empty, Vec2::ZERO, Vec2::ZERO, n, Pattern::Saturated, o);
    d
}
fn metallocene(metal: &str) -> Doc {
    let mut d = Doc::default();
    d.add(Vec2::ZERO, metal);
    for dy in [-1.7 * L, 1.7 * L] {
        let mut cp = circle_ring(5);
        // Flatten the ring into a perspective ellipse above / below the metal.
        for a in &mut cp.atoms {
            a.p = vec2(a.p.x * 1.15, a.p.y * 0.45 + dy)
        }
        let index: Vec<Option<usize>> = (0..cp.atoms.len()).map(|i| Some(i + d.atoms.len())).collect();
        let off = d.atoms.len();
        d.atoms.extend(cp.atoms.iter().cloned());
        for b in &cp.bonds {
            d.bonds.push(Bond(b.0 + off, b.1 + off, b.2))
        }
        crate::aromatic::copy_circles(&cp, &index, &mut d);
        // The ring is an eta-5 ligand: a multicenter node bonded to the metal.
        let ring: Vec<usize> = (off..d.atoms.len()).collect();
        if let Some(node) = crate::attach::add(&mut d, &ring, crate::attach::AttachKind::Multi) {
            d.link(0, node, 1)
        }
    }
    d
}
fn star_bond(e: &str, kind: u8) -> Doc {
    let mut d = Doc::default();
    d.add(Vec2::ZERO, "*");
    d.add(vec2(L * 0.866, L * 0.5), e);
    d.link(0, 1, kind);
    d
}
fn stereocenter(kinds: [u8; 4]) -> Doc {
    let mut d = Doc::default();
    d.add(Vec2::ZERO, "C");
    for (k, ang) in [-150f32, -30., 70., 110.].iter().enumerate() {
        let i = d.add(Vec2::angled(ang.to_radians()) * L, "C");
        d.link(0, i, kinds[k]);
    }
    d
}
/// Projected six-ring conformer: `z` gives each atom's height above the mean
/// plane (in bond-length units).
fn conformer(z: [f32; 6]) -> Doc {
    let tilt = 22f32.to_radians();
    let mut d = Doc::default();
    for (k, h) in z.iter().enumerate() {
        let th = k as f32 * std::f32::consts::PI / 3.;
        d.add(vec2(th.cos(), -(h * tilt.cos() + th.sin() * tilt.sin())) * L * 1.15, "C");
    }
    for k in 0..6 {
        d.link(k, (k + 1) % 6, 1)
    }
    d
}
fn sawhorse() -> Doc {
    let mut d = Doc::default();
    let back = vec2(0.55, -0.85) * L;
    d.add(Vec2::ZERO, "C");
    d.add(back, "C");
    d.link(0, 1, 1);
    for (c, base) in [(0usize, 90f32), (1, -90.)] {
        for k in 0..3 {
            let ang = (base + 120. * k as f32 + if c == 0 { 60. } else { 0. }).to_radians();
            let from = d.atoms[c].p;
            let i = d.add(from + Vec2::angled(ang) * L * 0.8, "H");
            d.link(c, i, 1);
        }
    }
    d
}
fn build_palettes() -> Vec<Palette> {
    let ring = |n: usize, ar: bool| {
        let mut d = Doc::default();
        crate::rings::place(
            &mut d,
            crate::rings::Target::Empty,
            Vec2::ZERO,
            Vec2::ZERO,
            n,
            if ar { crate::rings::Pattern::Benzene } else { crate::rings::Pattern::Saturated },
            Default::default(),
        );
        d
    };
    let named = |v: Vec<(&str, Doc)>| v.into_iter().map(|(n, d)| (n.to_string(), d)).collect::<Vec<_>>();
    let mut aromatics = named(vec![
        ("Benzene", ring(6, true)),
        ("Benzene (circle)", circle_ring(6)),
        ("Naphthalene", fused(&[(6, true), (6, true)], true)),
        ("Anthracene", fused(&[(6, true), (6, true), (6, true)], true)),
        ("Phenanthrene", fused(&[(6, true), (6, true), (6, true)], false)),
    ]);
    aromatics.extend(
        [
            ("Biphenyl", "c1ccccc1-c1ccccc1"),
            ("Pyridine", "n1ccccc1"),
            ("Pyrimidine", "n1cnccc1"),
            ("Pyrrole", "[nH]1cccc1"),
            ("Furan", "o1cccc1"),
            ("Thiophene", "s1cccc1"),
            ("Imidazole", "c1ncc[nH]1"),
            ("Indole", "c1ccc2[nH]ccc2c1"),
            ("Quinoline", "c1ccc2ncccc2c1"),
        ]
        .iter()
        .filter_map(|(n, s)| smiles(n, s)),
    );
    let cyclo = ["Cyclopropane", "Cyclobutane", "Cyclopentane", "Cyclohexane", "Cycloheptane", "Cyclooctane"];
    let cycloalkanes = (3..=8).map(|n| (cyclo[n - 3].to_string(), ring(n, false))).collect();
    // The same depiction Clean Up uses for bicyclo[2.2.1] (crate::cage).
    let norbornane = crate::template_sets::cage_doc("bicyclo[2.2.1]heptane").unwrap_or_default();
    let mut spiro = ring(6, false);
    let at = spiro.atoms[1].p;
    spiro.ring(at, 5, false);
    let mut bicyclics = named(vec![
        ("Decalin", fused(&[(6, false), (6, false)], true)),
        ("Hydrindane", fused(&[(6, false), (5, false)], true)),
        ("Tetralin", fused(&[(6, true), (6, false)], true)),
        ("Indane", fused(&[(6, true), (5, false)], true)),
        ("Norbornane", norbornane),
        ("Spiro[4.5]decane", spiro),
    ]);
    // The Clean Up cage depictions (crate::cage) and their natural
    // products (R4-4).
    if let Some(d) = crate::template_sets::cage_doc("bicyclo[2.2.2]octane") {
        bicyclics.push(("Bicyclo[2.2.2]octane".into(), d))
    }
    bicyclics.extend(crate::template_sets::extra_bicyclics());
    let groups = BUILTINS
        .iter()
        .filter(|(_, s)| s.starts_with('*'))
        .filter_map(|(n, s)| smiles(n, s))
        .collect();
    let mut cp = Doc::default();
    crate::rings::place(
        &mut cp,
        crate::rings::Target::Empty,
        Vec2::ZERO,
        Vec2::ZERO,
        5,
        crate::rings::Pattern::Cyclopentadiene,
        Default::default(),
    );
    let mut cp_star = circle_ring(5);
    for i in 0..5 {
        cp_star.sprout(i, 1);
    }
    let cps = named(vec![
        ("Cyclopentadiene", cp),
        ("Cyclopentadienyl", circle_ring(5)),
        ("Pentamethyl-Cp", cp_star),
        ("Ferrocene", metallocene("Fe")),
        ("Ruthenocene", metallocene("Ru")),
    ]);
    let stereo = named(vec![
        ("Wedged Me", star_bond("C", 4)),
        ("Hashed Me", star_bond("C", 5)),
        ("Wedged OH", star_bond("O", 4)),
        ("Hashed OH", star_bond("O", 5)),
        ("Wedged H", star_bond("H", 4)),
        ("Hashed H", star_bond("H", 5)),
        ("Tetrahedral C", stereocenter([1, 1, 4, 5])),
    ]);
    let h = 0.25;
    let mut conformers = named(vec![
        ("Chair 1", crate::rings::chair_doc(1, L)),
        ("Chair 2", crate::rings::chair_doc(2, L)),
        ("Boat", conformer([2. * h, 0., 0., 2. * h, 0., 0.])),
        ("Twist boat", conformer([h, -h, 2. * h, h, -h, 2. * h])),
        ("Sawhorse ethane", sawhorse()),
    ]);
    conformers.extend(crate::template_sets::extra_conformers());
    let mut stereo = stereo;
    stereo.extend(crate::template_sets::extra_stereo());
    let amino = [
        ("Glycine", "NCC(=O)O"),
        ("Alanine", "NC(C)C(=O)O"),
        ("Valine", "NC(C(C)C)C(=O)O"),
        ("Leucine", "NC(CC(C)C)C(=O)O"),
        ("Isoleucine", "NC(C(C)CC)C(=O)O"),
        ("Proline", "OC(=O)C1CCCN1"),
        ("Phenylalanine", "NC(Cc1ccccc1)C(=O)O"),
        ("Tryptophan", "NC(Cc1c[nH]c2ccccc12)C(=O)O"),
        ("Methionine", "NC(CCSC)C(=O)O"),
        ("Serine", "NC(CO)C(=O)O"),
        ("Threonine", "NC(C(C)O)C(=O)O"),
        ("Cysteine", "NC(CS)C(=O)O"),
        ("Tyrosine", "NC(Cc1ccc(O)cc1)C(=O)O"),
        ("Asparagine", "NC(CC(N)=O)C(=O)O"),
        ("Glutamine", "NC(CCC(N)=O)C(=O)O"),
        ("Aspartic acid", "NC(CC(=O)O)C(=O)O"),
        ("Glutamic acid", "NC(CCC(=O)O)C(=O)O"),
        ("Lysine", "NC(CCCCN)C(=O)O"),
        ("Arginine", "NC(CCCNC(N)=N)C(=O)O"),
        ("Histidine", "NC(Cc1c[nH]cn1)C(=O)O"),
    ]
    .iter()
    .filter_map(|(n, s)| smiles(n, s))
    .collect();
    vec![
        ("Aromatics", aromatics),
        ("Cycloalkanes", cycloalkanes),
        ("Bicyclics", bicyclics),
        ("Functional Groups", groups),
        ("Cp Rings & Metallocenes", cps),
        ("Stereocenters", stereo),
        ("Conformers", conformers),
        ("Amino Acids", amino),
        // R4-4 palettes.
        ("Hexoses", crate::template_sets::hexoses()),
        ("Polyhedra", crate::template_sets::polyhedra()),
        ("Amino Acid Side Chains", crate::template_sets::side_chains()),
    ]
}
/// Annotation (tooltip) of a built-in template.
fn note(name: &str) -> Option<&'static str> {
    crate::template_sets::note(name)
}
/// Template tool part of `Editor::gesture`: on a bond a template without an
/// attachment star fuses onto it; Alt+drag resizes the template.
pub fn place(e: &Editor, d: &mut Doc, p: Vec2, q: Vec2, free: bool) -> Vec<usize> {
    let t = &fixed_length(e, d);
    let ids = place_scaled(d, t, p, q, free, e.zoom);
    // Colours used in the template join the document palette (R4-4).
    if !ids.is_empty() {
        for rgb in template_colors(t) {
            crate::colors::add_to_palette(d, rgb)
        }
    }
    ids
}
/// Distinct colours used by a template's atoms, bonds and ring fills, in
/// first-use order.
pub fn template_colors(t: &Doc) -> Vec<[u8; 3]> {
    let mut out: Vec<[u8; 3]> = vec![];
    let atoms = t.atoms.iter().flat_map(|a| [a.color, a.highlight]);
    let bonds = (0..t.bonds.len()).flat_map(|i| {
        let m = t.meta(i);
        [m.color, m.highlight]
    });
    let fills = t.ring_fills.iter().map(|f| Some(f.rgb));
    for rgb in atoms.chain(bonds).chain(fills).flatten() {
        if !out.contains(&rgb) {
            out.push(rgb)
        }
    }
    out
}
fn place_scaled(d: &mut Doc, t: &Doc, p: Vec2, q: Vec2, free: bool, zoom: f32) -> Vec<usize> {
    let drag = (q - p).length() > 8.;
    let star = t.atoms.iter().any(|a| a.e == "*");
    if !star && !t.bonds.is_empty() {
        if let crate::rings::Target::Bond(i) = crate::rings::target(d, p, zoom) {
            return crate::rings::fuse(d, t, i, if drag { q } else { p });
        }
    }
    if free && drag {
        let (lo, hi) = t.bounds();
        let c = (lo + hi) * 0.5;
        let radius = t.atoms.iter().map(|a| (a.p - c).length()).fold(1f32, f32::max);
        let k = ((q - p).length() / radius).clamp(0.1, 10.);
        let mut s = t.clone();
        for a in &mut s.atoms {
            a.p = c + (a.p - c) * k
        }
        return d.stamp(&s, p, p);
    }
    d.stamp(t, p, q)
}
/// The active template scaled so that its median bond matches the
/// document's bond length while Fixed Lengths is on (templates are stored at
/// the default length).
fn fixed_length(e: &Editor, d: &Doc) -> Doc {
    let mut t = e.library.active.clone();
    if !e.bond_tools.fixed_lengths {
        return t;
    }
    let mut lens: Vec<f32> = t
        .bonds
        .iter()
        .filter(|b| b.0 < t.atoms.len() && b.1 < t.atoms.len())
        .map(|b| (t.atoms[b.0].p - t.atoms[b.1].p).length())
        .filter(|l| *l > 1e-3)
        .collect();
    if lens.is_empty() {
        return t;
    }
    lens.sort_by(f32::total_cmp);
    let k = d.bond_length() / lens[lens.len() / 2];
    if (k - 1.).abs() > 1e-3 && k.is_finite() {
        let (lo, hi) = t.bounds();
        let c = (lo + hi) * 0.5;
        for a in &mut t.atoms {
            a.p = c + (a.p - c) * k
        }
    }
    t
}
/// A palette template dropped on the canvas is placed at the pointer.
pub fn drop_payload(e: &mut Editor, response: &Response, q: Vec2) {
    let Some(t) = response.dnd_release_payload::<TemplateDrag>() else {
        return;
    };
    e.library.name = t.0.clone();
    e.library.active = t.1.clone();
    e.tool = Tool::Template;
    e.start = None;
    let mut d = e.doc.clone();
    let ids = place(e, &mut d, q, q, false);
    e.selection = Default::default();
    e.selection.atoms = ids;
    e.change(d)
}
impl Editor {
    /// Floating windows for palettes torn off the template library.
    pub fn torn_palettes_ui(&mut self, ctx: &Context) {
        let torn = self.library.torn.clone();
        let mut keep = vec![];
        for k in torn {
            let Some((title, entries)) = palettes().get(k) else {
                continue;
            };
            let mut open = true;
            let mut choice = None;
            Window::new(*title)
                .id(Id::new(("torn palette", k)))
                .open(&mut open)
                .default_width(240.)
                .resizable(true)
                .show(ctx, |ui| choice = palette_buttons(ui, k, entries, ""));
            if let Some((name, d)) = choice {
                self.library.name = name;
                self.library.active = d;
                self.tool = Tool::Template;
                self.selection = Default::default()
            }
            if open {
                keep.push(k)
            }
        }
        self.library.torn = keep
    }
}

#[cfg(test)]
mod palette_tests {
    use super::*;
    #[test]
    fn palettes_are_generated_and_valid() {
        let p = palettes();
        let titles: Vec<&str> = p.iter().map(|x| x.0).collect();
        assert_eq!(
            titles,
            [
                "Aromatics",
                "Cycloalkanes",
                "Bicyclics",
                "Functional Groups",
                "Cp Rings & Metallocenes",
                "Stereocenters",
                "Conformers",
                "Amino Acids",
                "Hexoses",
                "Polyhedra",
                "Amino Acid Side Chains"
            ]
        );
        assert_eq!(p[7].1.len(), 20, "all amino acids parse");
        for (title, entries) in p {
            assert!(!entries.is_empty(), "{title}");
            for (name, d) in entries {
                let bad: Vec<_> = d
                    .analyze()
                    .warnings
                    .iter()
                    .filter(|(i, _)| d.atoms[*i].e != "*")
                    .cloned()
                    .collect();
                assert!(bad.is_empty(), "{title} / {name}: {bad:?}");
            }
        }
        let f = |name: &str| {
            p.iter()
                .flat_map(|x| x.1.iter())
                .find(|x| x.0 == name)
                .map(|x| x.1.summary().0)
                .unwrap()
        };
        assert_eq!(f("Naphthalene"), "C10H8");
        assert_eq!(f("Anthracene"), "C14H10");
        assert_eq!(f("Phenanthrene"), "C14H10");
        assert_eq!(f("Norbornane"), "C7H12");
        assert_eq!(f("Ferrocene"), "C10H10Fe");
        assert_eq!(f("Chair 1"), "C6H12");
        assert_eq!(f("Decalin"), "C10H18");
        assert_eq!(f("Spiro[4.5]decane"), "C10H18");
    }
    fn editor_with(t: Doc) -> Editor {
        let mut e = Editor {
            doc: Doc::default(),
            ..Default::default()
        };
        e.library.active = t;
        e
    }
    fn naphthalene() -> Doc {
        palettes()[0].1.iter().find(|x| x.0 == "Naphthalene").unwrap().1.clone()
    }
    #[test]
    fn template_fuses_on_bond_without_duplicates() {
        let mut e = editor_with(naphthalene());
        e.doc.ring(Vec2::ZERO, 6, true);
        for k in 0..6 {
            let (a, b) = (e.doc.atoms[k].p, e.doc.atoms[(k + 1) % 6].p);
            let mid = (a + b) / 2.;
            let out = mid + mid.normalized() * 4.;
            let (d, _) = e.gesture(Tool::Template, out, out, false);
            assert_eq!(d.atoms.len(), 14, "edge {k}");
            assert_eq!(d.bonds.len(), 16, "edge {k}");
            assert_eq!(d.summary().0, "C14H10", "edge {k}");
            assert!(d.analyze().warnings.is_empty(), "edge {k}");
            // No two atoms share a position.
            for i in 0..d.atoms.len() {
                for j in 0..i {
                    assert!((d.atoms[i].p - d.atoms[j].p).length() > 20.);
                }
            }
            // The template lies outside the benzene ring.
            assert!(d.atoms[6..].iter().all(|a| a.p.length() > 40.));
        }
    }
    #[test]
    fn delocalized_templates_keep_circles() {
        let cp = palettes()[4].1.iter().find(|x| x.0 == "Ferrocene").unwrap().1.clone();
        let mut e = editor_with(cp);
        let (d, _) = e.gesture(Tool::Template, vec2(300., 0.), vec2(300., 0.), false);
        assert_eq!(d.ring_circles.len(), 2);
        assert_eq!(crate::aromatic::marks(&d).len(), 2);
        // Copy and paste keep the circles too.
        e.doc = d;
        e.selection.atoms = (0..e.doc.atoms.len()).collect();
        e.copy();
        e.paste();
        assert_eq!(e.doc.ring_circles.len(), 4);
        assert_eq!(crate::aromatic::marks(&e.doc).len(), 4);
    }
    #[test]
    fn alt_drag_resizes_template() {
        let mut d = Doc::default();
        d.ring(Vec2::ZERO, 6, false);
        let e = editor_with(d);
        let (small, _) = e.gesture(Tool::Template, Vec2::ZERO, vec2(24., 0.), true);
        let (big, _) = e.gesture(Tool::Template, Vec2::ZERO, vec2(96., 0.), true);
        let len = |d: &Doc| (d.atoms[0].p - d.atoms[1].p).length();
        assert!((len(&small) - 24.).abs() < 0.5, "{}", len(&small));
        assert!((len(&big) - 96.).abs() < 0.5);
    }
    #[test]
    fn templates_follow_the_document_bond_length() {
        let mut d = Doc::default();
        d.ring(Vec2::ZERO, 6, false);
        let mut e = editor_with(Doc::default());
        e.library.active = d;
        e.doc.style.bond_length = 30.;
        let (out, _) = e.gesture(Tool::Template, vec2(200., 0.), vec2(200., 0.), false);
        for b in &out.bonds {
            let len = (out.atoms[b.0].p - out.atoms[b.1].p).length();
            assert!((len - 30.).abs() < 0.1, "{len}");
        }
        // With Fixed Lengths off the template keeps its own size.
        e.toggle_fixed_lengths();
        let (out, _) = e.gesture(Tool::Template, vec2(200., 0.), vec2(200., 0.), false);
        let len = (out.atoms[0].p - out.atoms[1].p).length();
        assert!((len - crate::model::L).abs() < 0.1, "{len}");
    }
}
