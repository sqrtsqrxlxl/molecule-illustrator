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
        // BLOBs: the residues they are joined to lose that cap (R14-5).
        if let Some(a) = crate::blob::analyze(self) {
            return a;
        }
        // Labels with Interpret Chemically off add nothing (WP-B).
        if let Some((d, keep)) = crate::textfmt::strip_plain(self) {
            let mut a = d.analyze();
            for w in &mut a.warnings {
                w.0 = keep[w.0]
            }
            return a;
        }
        // A group replacing the drawn H terminus on a residue's nitrogen
        // (R19-P): the molecule every export writes.
        if let Ok(gone) = crate::residue_export::replaced_termini(self, None) {
            if !gone.is_empty() {
                let keep: Vec<usize> = (0..self.atoms.len()).filter(|i| !gone.contains(i)).collect();
                let mut d = self.clone();
                d.remove(gone);
                let mut a = d.analyze();
                for w in &mut a.warnings {
                    w.0 = keep.get(w.0).copied().unwrap_or(w.0)
                }
                return a;
            }
        }
        if let Some((d, origin)) = crate::labels::expand_all(self) {
            let mut a = d.analyze();
            for w in &mut a.warnings {
                w.0 = origin[w.0];
                if w.1 == crate::helm_extra::UNKNOWN_WARNING {
                    continue;
                }
                if let Some(msg) = crate::labels::warning(self, w.0) {
                    w.1 = msg
                }
            }
            a.warnings.dedup();
            return a;
        }
        let mut a = Analysis::default();
        let nodes = crate::attach::nodes(self);
        for (i, v) in self.valences().into_iter().enumerate() {
            if nodes[i] {
                // Attachment pseudo-atoms are not atoms of the formula.
                continue;
            }
            let atom = &self.atoms[i];
            // An unknown monomer has no structure (R14-3).
            if crate::helm_extra::is_unknown_atom(atom) {
                a.warnings.push((i, crate::helm_extra::UNKNOWN_WARNING.into()));
                continue;
            }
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
        // A variable attachment replaces one ring hydrogen per bond to it.
        let taken = crate::attach::substituted_h(self);
        if taken > 0 {
            if let Some(h) = a.counts.get_mut("H") {
                *h = h.saturating_sub(taken)
            }
            a.counts.retain(|_, n| *n > 0)
        }
        for (e, n) in &a.counts {
            a.mass += crate::isotopes::weight(e) * (*n as f64)
        }
        // Multiple groups and Define Average Molecular Weight (WP-I).
        crate::brackets::adjust(self, &mut a);
        a
    }
    pub fn groups(&self) -> Vec<Vec<usize>> {
        let mut adj = vec![vec![]; self.atoms.len()];
        for &Bond(i, j, _) in &self.bonds {
            adj[i].push(j);
            adj[j].push(i)
        }
        for (i, j) in crate::attach::edges(self) {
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
        // R24-0: the index of a large drawing is a large allocation, and
        // Contract Residues takes hundreds of small parts of one; the
        // thread's index is reused, all `None` between calls (a call made
        // inside this one finds none and makes its own).
        thread_local! {
            static INDEX: std::cell::Cell<Vec<Option<usize>>> = const { std::cell::Cell::new(Vec::new()) };
        }
        // (The atoms' list made at its size: grown by doubling, the list
        // of a large part was made again several times.)
        let doc = Doc {
            atoms: Vec::with_capacity(ids.len()),
            ..Doc::default()
        };
        let mut index = INDEX.with(|c| c.take());
        index.truncate(self.atoms.len());
        index.resize(self.atoms.len(), None);
        let doc = self.subset_with(ids, &mut index, doc);
        for &i in ids {
            index[i] = None
        }
        if index.capacity() <= 1 << 20 {
            INDEX.with(|c| c.set(index));
        }
        doc
    }
    fn subset_with(&self, ids: &[usize], index: &mut [Option<usize>], mut doc: Doc) -> Doc {
        for &i in ids {
            index[i] = Some(doc.atoms.len());
            doc.atoms.push(self.atoms[i].clone())
        }
        for (n, &Bond(a, b, k)) in self.bonds.iter().enumerate() {
            if let (Some(i), Some(j)) = (index[a], index[b]) {
                doc.bonds.push(Bond(i, j, k));
                if self.meta(n) != Default::default() {
                    *doc.meta_mut(doc.bonds.len() - 1) = self.meta(n)
                }
            }
        }
        crate::aromatic::copy_circles(self, index, &mut doc);
        crate::attach::copy(self, index, &mut doc);
        crate::residue_labels::copy(self, index, &mut doc);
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
        self.stereo_ui(ui);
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
        // BLOBs have no structure (R14-5).
        if let Some(note) = crate::blob::formula_note(&d) {
            ui.small(note);
        }
        if groups.contains(&ids) || groups.len() == 1 {
            match crate::names::name_of(&d).map(|n| crate::prefs::style_name(&n)) {
                Some(n) => {
                    ui.horizontal(|ui| {
                        ui.label(RichText::new(&n).italics().size(15.));
                        if ui.small_button("Copy name").clicked() {
                            ui.ctx().copy_text(n.clone())
                        }
                    });
                }
                None => {
                    ui.small("Name: not in the built-in dictionary");
                }
            }
        }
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
        // Decimals and Paste (WP-B linked analysis).
        ui.horizontal(|ui| {
            ui.label("Decimals");
            ui.add(DragValue::new(&mut self.text_tools.decimals).range(0..=6));
            if ui
                .button("Paste")
                .on_hover_text("Add these values as a caption below the selection")
                .clicked()
            {
                self.paste_analysis()
            }
            ui.menu_button("Analysis captions", |ui| self.analysis_menu(ui));
        });
        let dp = usize::from(self.text_tools.decimals);
        ui.label(format!("{:.*} g/mol", dp, a.mass));
        a.spectrum_ui(ui);
        ui.label(format!("Formal charge   {:+}", a.charge));
        let pr = d.props();
        ui.label(format!(
            "{} heavy atoms · {} rings · {} rotatable bonds",
            pr.heavy, pr.rings, pr.rotatable
        ));
        ui.label(format!("H-bond donors {} · N/O acceptors {}", pr.donors, pr.acceptors));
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
