use crate::{
    editor::{Editor, Tool},
    model::*,
    render::BLUE,
};
use eframe::egui::*;
use std::collections::BTreeMap;

#[derive(Default)]
pub struct Analysis {
    pub counts: BTreeMap<String, usize>,
    pub mass: f64,
    pub charge: i32,
    pub warnings: Vec<(usize, String)>,
}
impl Doc {
    pub fn analyze(&self) -> Analysis {
        let mut a = Analysis::default();
        for (i, v) in self.valences().into_iter().enumerate() {
            let atom = &self.atoms[i];
            let h = self.hydrogens(i, v);
            if special(&atom.e) {
                a.warnings.push((i, "Query atom — verify manually".into()))
            }
            if atom.needs_isotope() {
                a.warnings.push((
                    i,
                    format!(
                        "{} has no standard atomic weight. Select an isotope.",
                        atom.e
                    ),
                ))
            }
            if atom.e == "*" {
                a.warnings.push((i, "Unresolved attachment point".into()))
            }
            if atom.fixed_h.is_some() && atom.has_target() && h > atom.inferred(v) {
                a.warnings
                    .push((i, "Fixed H count exceeds simple valence".into()))
            }
            if h < 0 {
                a.warnings
                    .push((i, format!("{} exceeds simple valence by {}", atom.e, -h)))
            }
            a.charge += atom.q;
            *a.counts.entry(atom.composition_key()).or_default() += 1;
            if h > 0 {
                *a.counts.entry("H".into()).or_default() += h as usize
            }
        }
        for (e, n) in &a.counts {
            a.mass += crate::isotopes::weight(e) * (*n as f64)
        }
        a
    }
    pub fn groups(&self) -> Vec<Vec<usize>> {
        let mut adj = vec![vec![]; self.atoms.len()];
        for &Bond(i, j, _) in &self.bonds {
            adj[i].push(j);
            adj[j].push(i)
        }
        let mut seen = vec![false; adj.len()];
        let mut out = vec![];
        for i in 0..adj.len() {
            if seen[i] {
                continue;
            }
            seen[i] = true;
            let mut ids = vec![i];
            let mut k = 0;
            while k < ids.len() {
                for &j in &adj[ids[k]] {
                    if !seen[j] {
                        seen[j] = true;
                        ids.push(j)
                    }
                }
                k += 1
            }
            ids.sort_unstable();
            out.push(ids)
        }
        out
    }
    pub fn subset(&self, ids: &[usize]) -> Doc {
        let mut doc = Doc::default();
        let mut index = vec![None; self.atoms.len()];
        for &i in ids {
            index[i] = Some(doc.atoms.len());
            doc.atoms.push(self.atoms[i].clone())
        }
        for &Bond(a, b, k) in &self.bonds {
            if let (Some(i), Some(j)) = (index[a], index[b]) {
                doc.bonds.push(Bond(i, j, k))
            }
        }
        doc
    }
}
impl Analysis {
    pub fn formula(&self) -> String {
        let mut f = String::new();
        let mut keys: Vec<_> = self.counts.keys().collect();
        let organic = keys.iter().any(|s| crate::isotopes::split_key(s).0 == "C");
        keys.sort_by_key(|&s| {
            let (symbol, n) = crate::isotopes::split_key(s);
            let order = match (organic, symbol) {
                (true, "C") => 0,
                (true, "H") => 1,
                _ => 2,
            };
            (order, symbol, n)
        });
        for s in keys {
            let n = self.counts[s];
            f += s;
            if n > 1 {
                f += &n.to_string()
            }
        }
        if self.charge != 0 {
            f += &format!(" ({:+})", self.charge)
        }
        f
    }
    pub fn percentages(&self) -> Vec<(&str, f64)> {
        self.counts
            .iter()
            .map(|(s, n)| {
                (
                    s.as_str(),
                    100. * crate::isotopes::weight(s) * (*n as f64) / self.mass.max(f64::EPSILON),
                )
            })
            .collect()
    }
}
impl Editor {
    pub fn inspect(&mut self, ui: &mut Ui) {
        ui.add_space(8.);
        ui.heading("Structure analysis");
        ui.checkbox(&mut self.numbering, "Show temporary atom indices");
        if self.doc.arrows.iter().any(|a| a.2.reaction()) {
            self.reaction_panel(ui)
        }
        let groups = self.doc.groups();
        if groups.is_empty() {
            ui.label("Draw a molecule to inspect it.");
            return;
        }
        ui.separator();
        ui.strong("Molecules");
        for (k, ids) in groups.iter().enumerate().take(80) {
            let d = self.doc.subset(ids);
            let (f, _) = d.summary();
            if ui
                .selectable_label(self.selection.atoms == *ids, format!("{}    {}", k + 1, f))
                .clicked()
            {
                self.selection = Default::default();
                self.selection.atoms = ids.clone();
                self.tool = Tool::Select
            }
        }
        ui.separator();
        let mut ids = self.selection.atoms.clone();
        ids.sort_unstable();
        let d = if groups.contains(&ids) {
            ui.label("Selected molecule");
            self.doc.subset(&ids)
        } else {
            ids = (0..self.doc.atoms.len()).collect();
            ui.label("Whole drawing");
            self.doc.clone()
        };
        let a = d.analyze();
        ui.label(RichText::new(a.formula()).strong().size(20.).color(BLUE));
        if !a.warnings.is_empty() {
            for (j, msg) in a.warnings {
                if ui.button(format!("Atom {}   {msg}", ids[j] + 1)).clicked() {
                    self.selection = Default::default();
                    self.selection.atoms = vec![ids[j]];
                    self.pan = -self.doc.atoms[ids[j]].p;
                    self.tool = Tool::Select
                }
            }
            return;
        }
        ui.label(format!("{:.4} g/mol", a.mass));
        a.spectrum_ui(ui);
        ui.label(format!("Formal charge   {:+}", a.charge));
        for (i, atom) in d
            .atoms
            .iter()
            .enumerate()
            .filter(|(_, a)| !a.radical.absent())
        {
            ui.label(format!(
                "Atom {}   {} · {:?}",
                ids[i] + 1,
                atom.e,
                atom.radical
            ));
        }
        ui.separator();
        ui.strong("Mass composition");
        for (s, pct) in a.percentages() {
            ui.horizontal(|ui| {
                ui.label(format!("{s}   {}", a.counts[s]));
                ui.with_layout(Layout::right_to_left(Align::Center), |ui| {
                    ui.label(format!("{pct:.2}%"));
                });
            });
            ui.add(
                ProgressBar::new(pct as f32 / 100.)
                    .desired_height(4.)
                    .fill(BLUE),
            );
        }
        ui.separator();
        ui.small("Estimates use simple valence rules and abridged atomic weights.");
        if d.atoms
            .iter()
            .any(|a| element(&a.e).is_some_and(|i| ELEMENTS[i].2 == 0))
        {
            ui.small(
                "No hydrogens inferred for metals or extended elements. Check explicit bonds.",
            );
        }
        if let Ok(smiles) = d.smiles() {
            if ui.button("Copy SMILES").clicked() {
                ui.ctx().copy_text(smiles)
            }
        }
    }
}
