//! One-to-one correspondence of explicitly drawn atoms within a reaction step.
use crate::{editor::Editor, files::Result, model::*};
use eframe::egui::*;
use std::collections::{BTreeMap, BTreeSet};

struct StepMap {
    sides: [Vec<usize>; 2],
    pairs: BTreeMap<u16, [Option<usize>; 2]>,
}

impl Doc {
    pub fn check_unmapped(&self) -> Result<()> {
        if self.atoms.iter().any(|a| a.map != 0) {
            return Err("Use a project, SMILES or V2000 file to preserve atom maps".into());
        }
        Ok(())
    }
    fn mapped_step(&self, step: usize) -> Result<StepMap> {
        let (groups, left) = self.step_groups(step)?;
        let sides = [groups[..left].concat(), groups[left..].concat()];
        let mut pairs = BTreeMap::new();
        for (side, ids) in sides.iter().enumerate() {
            for &i in ids {
                let a = &self.atoms[i];
                if a.map == 0 {
                    continue;
                }
                let pair = pairs.entry(a.map).or_insert([None; 2]);
                if pair[side].replace(i).is_some() {
                    return Err(format!("Map {} repeats on one side", a.map));
                }
                if let Some(j) = pair[1 - side] {
                    if a.composition_key() != self.atoms[j].composition_key() {
                        return Err(format!("Map {} changes element or isotope", a.map));
                    }
                }
            }
        }
        Ok(StepMap { sides, pairs })
    }
    pub fn assign_map(&self, step: usize, ids: &[usize], number: u16) -> Result<Self> {
        if ids.is_empty() || (number != 0 && ids.len() > 2) {
            return Err("Select one atom or a pair".into());
        }
        let mut d = self.clone();
        for &i in ids {
            d.atoms.get_mut(i).ok_or("Unknown atom")?.map = number
        }
        if number == 0 {
            return Ok(d);
        }
        if self.arrows.iter().any(|a| a.2.reaction()) {
            let m = d.mapped_step(step)?;
            if ids.iter().any(|i| !m.sides.iter().any(|s| s.contains(i))) {
                return Err("Choose atoms in the active reaction step".into());
            }
        } else if ids.len() != 1 || d.atoms.iter().filter(|a| a.map == number).count() > 1 {
            return Err("Assign a unique number to one atom or draw a reaction arrow".into());
        }
        Ok(d)
    }
    pub fn suggest_maps(&self, step: usize) -> Result<(Self, usize)> {
        let m = self.mapped_step(step)?;
        let mut d = self.clone();
        let used: BTreeSet<_> = self.atoms.iter().map(|a| a.map).collect();
        let mut available = (1..=u16::MAX).filter(|n| !used.contains(n));
        let mut adjacent = vec![vec![]; self.atoms.len()];
        for &Bond(i, j, _) in &self.bonds {
            adjacent[i].push(j);
            adjacent[j].push(i)
        }
        let mut count = 0;
        let mut anchors: BTreeSet<_> = m
            .pairs
            .iter()
            .filter(|(_, p)| p.iter().all(Option::is_some))
            .map(|(&n, _)| n)
            .collect();
        // First match unique elements. Then use shared, already paired neighbors.
        for pass in 0..=64 {
            let mut buckets = BTreeMap::new();
            for (side, ids) in m.sides.iter().enumerate() {
                for &i in ids {
                    let a = &d.atoms[i];
                    if a.map != 0 || a.e == "*" || special(&a.e) {
                        continue;
                    }
                    let mut key = vec![];
                    if pass > 0 {
                        key = adjacent[i]
                            .iter()
                            .map(|&j| d.atoms[j].map)
                            .filter(|n| anchors.contains(n))
                            .collect();
                        if key.is_empty() {
                            continue;
                        }
                        key.sort_unstable();
                    }
                    buckets
                        .entry((a.composition_key(), key))
                        .or_insert_with(|| [vec![], vec![]])[side]
                        .push(i)
                }
            }
            let before = count;
            for [l, r] in buckets.values() {
                if let ([i], [j]) = (l.as_slice(), r.as_slice()) {
                    let n = available.next().ok_or("No available map numbers")?;
                    d.atoms[*i].map = n;
                    d.atoms[*j].map = n;
                    anchors.insert(n);
                    count += 1
                }
            }
            if pass > 0 && before == count {
                break;
            }
        }
        Ok((d, count))
    }
    pub fn map_changes(&self, step: usize) -> Result<Vec<String>> {
        let m = self.mapped_step(step)?;
        let mut side_of = vec![None; self.atoms.len()];
        let mut matched = 0;
        let mut changes = vec![];
        for (&n, p) in &m.pairs {
            if let [Some(i), Some(j)] = *p {
                matched += 1;
                side_of[i] = Some(0);
                side_of[j] = Some(1);
                let (a, b) = (&self.atoms[i], &self.atoms[j]);
                if a.radical != b.radical {
                    changes.push(format!("Radical :{n}   {:?} → {:?}", a.radical, b.radical))
                }
                if a.q != b.q {
                    changes.push(format!("Charge :{n}   {:+} → {:+}", a.q, b.q))
                }
            } else {
                changes.push(format!("Unpaired map :{n}"))
            }
        }
        let mut orders = BTreeMap::new();
        for &Bond(i, j, k) in &self.bonds {
            if let (Some(side), Some(_)) = (side_of[i], side_of[j]) {
                let (a, b) = (self.atoms[i].map, self.atoms[j].map);
                orders.entry((a.min(b), a.max(b))).or_insert([0; 2])[side] =
                    crate::model::int_order(k);
            }
        }
        for ((a, b), [l, r]) in orders {
            if l != r {
                changes.push(match (l, r) {
                    (0, _) => format!("Formed :{a} – :{b}   order {r}"),
                    (_, 0) => format!("Broken :{a} – :{b}   order {l}"),
                    _ => format!("Bond :{a} – :{b}   {l} → {r}"),
                })
            }
        }
        let remaining = m.sides[0].len() + m.sides[1].len() - matched * 2;
        changes.insert(0, format!("{matched} pairs · {remaining} unmatched atoms"));
        Ok(changes)
    }
}

impl Editor {
    pub fn map_menu(&mut self, ui: &mut Ui) {
        if ui
            .selectable_label(
                self.tool == crate::editor::Tool::AtomMap,
                "Reaction map tool",
            )
            .on_hover_text(
                "Drag from a reactant atom to its product atom; drag to empty space to unmap",
            )
            .clicked()
        {
            self.tool = crate::editor::Tool::AtomMap;
            self.selection = Default::default();
            ui.close_menu()
        }
        if ui
            .button("Map whole scheme")
            .on_hover_text("Map Reaction Atoms: every step of the scheme at once")
            .clicked()
        {
            self.map_reaction_atoms();
            ui.close_menu()
        }
        ui.separator();
        let ids = &self.selection.atoms;
        let step = self.reaction_step;
        ui.strong(format!("Atom maps · Step {}", step + 1));
        ui.small("Shift-click two atoms on opposite sides.");
        let mut action = None;
        ui.horizontal(|ui| {
            ui.add(
                DragValue::new(&mut self.map_number)
                    .range(1..=u16::MAX)
                    .prefix(":"),
            );
            if ui
                .add_enabled((1..=2).contains(&ids.len()), Button::new("Assign"))
                .clicked()
            {
                action = Some(
                    self.doc
                        .assign_map(step, ids, self.map_number)
                        .map(|d| (d, format!("Assigned :{}", self.map_number))),
                );
            }
        });
        if ui
            .add_enabled(!ids.is_empty(), Button::new("Clear selected"))
            .clicked()
        {
            action = Some(
                self.doc
                    .assign_map(step, ids, 0)
                    .map(|d| (d, "Cleared selected maps".into())),
            )
        }
        if ui.button("Suggest pairs for step").clicked() {
            action = Some(
                self.doc
                    .suggest_maps(step)
                    .map(|(d, n)| (d, format!("Suggested {n} new pairs. Review in Analyze."))),
            )
        }
        if ui.button("Clear all maps").clicked() {
            let mut d = self.doc.clone();
            for a in &mut d.atoms {
                a.map = 0
            }
            action = Some(Ok((d, "Cleared all maps".into())))
        }
        if let Some(result) = action {
            match result {
                Ok((d, msg)) => {
                    self.change(d);
                    self.status = msg;
                    let used: BTreeSet<_> = self.doc.atoms.iter().map(|a| a.map).collect();
                    self.map_number = (1..=u16::MAX).find(|n| !used.contains(n)).unwrap_or(1)
                }
                Err(e) => self.error = Some(e),
            }
            ui.close_menu()
        }
    }
    pub fn map_report(&self, ui: &mut Ui) {
        if self.doc.atoms.iter().all(|a| a.map == 0) {
            return;
        }
        ui.collapsing("Atom maps and changes", |ui| {
            match self.doc.map_changes(self.reaction_step) {
                Err(e) => {
                    ui.label(e);
                }
                Ok(lines) => {
                    for line in lines {
                        ui.label(line);
                    }
                    ui.small("Only paired atoms and their mutual bonds are compared.");
                }
            }
        });
    }
}
