//! Single-step reaction accounting. The diagram supplies species and direction.
use crate::{editor::Editor, files::Result, model::Doc};
use eframe::egui::*;
use std::collections::BTreeSet;
pub struct Reaction {
    pub molecules: Vec<Doc>,
    pub groups: Vec<Vec<usize>>,
    pub left: usize,
    pub equilibrium: bool,
    pub coefficients: Vec<i64>,
}
fn gcd(mut a: i64, mut b: i64) -> i64 {
    while b != 0 {
        (a, b) = (b, a % b)
    }
    a.abs()
}
fn reduce(row: &mut [i64]) {
    let divisor = row.iter().copied().reduce(gcd).unwrap_or(1).max(1);
    for x in row {
        *x /= divisor
    }
}
fn solve(mut rows: Vec<Vec<i64>>, cols: usize) -> Result<Vec<i64>> {
    // Integer Gauss-Jordan elimination, leaving a single free coefficient.
    let mut rank = 0;
    let mut pivots = vec![];
    for col in 0..cols {
        let Some(i) = (rank..rows.len()).find(|&i| rows[i][col] != 0) else {
            continue;
        };
        rows.swap(i, rank);
        let pivot = rows[rank].clone();
        for (j, row) in rows.iter_mut().enumerate() {
            if j == rank || row[col] == 0 {
                continue;
            }
            let scale = row[col];
            for k in 0..cols {
                let v = row[k] as i128 * pivot[col] as i128 - scale as i128 * pivot[k] as i128;
                if v.unsigned_abs() > 1_000_000_000_000 {
                    return Err("Balance exceeds arithmetic limits".into());
                }
                row[k] = v as i64
            }
            reduce(row)
        }
        pivots.push(col);
        rank += 1
    }
    if rank + 1 != cols {
        return Err(if rank == cols {
            "No balance with these species"
        } else {
            "Multiple independent balances"
        }
        .into());
    }
    let free = (0..cols).find(|j| !pivots.contains(j)).unwrap();
    let mut multiple = 1i64;
    for (r, &j) in pivots.iter().enumerate() {
        let den = rows[r][j].abs();
        multiple = (multiple / gcd(den, multiple))
            .checked_mul(den)
            .filter(|x| *x < 1_000_000)
            .ok_or("Coefficients too large")?
    }
    let mut coeff = vec![multiple; cols];
    for (r, &j) in pivots.iter().enumerate() {
        coeff[j] = -rows[r][free] * (multiple / rows[r][j]);
        if coeff[j] <= 0 {
            return Err("No positive balance with this direction".into());
        }
    }
    reduce(&mut coeff);
    Ok(coeff)
}
impl Doc {
    pub fn reaction(&self) -> Result<Reaction> {
        self.step(0)
    }
    pub fn step_groups(&self, index: usize) -> Result<(Vec<Vec<usize>>, usize)> {
        let arrows: Vec<_> = self.arrows.iter().filter(|a| a.2.reaction()).collect();
        let arrow = arrows.get(index).ok_or("Choose a reaction arrow")?;
        let (a, b) = if arrow.2.retro() {
            (arrow.1, arrow.0)
        } else {
            (arrow.0, arrow.1)
        };
        let v = b - a;
        if v.length() < 10. {
            return Err("Arrow too short".into());
        }
        let u = v.normalized();
        let n = u.rot90();
        // Along each lane, neighboring shafts bound the shared intermediate.
        // Across lanes a species belongs to the nearest centerline.
        let mut low = f32::NEG_INFINITY;
        let mut high = f32::INFINITY;
        let mut bottom = f32::NEG_INFINITY;
        let mut top = f32::INFINITY;
        for (j, other) in arrows.iter().enumerate() {
            if j == index {
                continue;
            }
            let w = other.1 - other.0;
            if w.length() < 10. || w.normalized().dot(u).abs() < 0.999 {
                return Err("Use parallel arrows for multi-step analysis".into());
            }
            let offset = ((other.0 + other.1) * 0.5 - a).dot(n);
            if offset.abs() > 24. {
                if offset > 0. {
                    top = top.min(offset * 0.5)
                } else {
                    bottom = bottom.max(offset * 0.5)
                }
                continue;
            }
            let x = (other.0 - a).dot(u);
            let y = (other.1 - a).dot(u);
            if x.max(y) < 0. {
                low = low.max(x.max(y))
            } else if x.min(y) > v.length() {
                high = high.min(x.min(y))
            } else {
                return Err("Separate consecutive reaction arrows".into());
            }
        }
        let mut lhs = vec![];
        let mut rhs = vec![];
        for ids in self.groups() {
            let molecule = self.subset(&ids);
            let (lo, hi) = molecule.bounds();
            let pos = (lo + hi) * 0.5 - a;
            let t = pos.dot(u);
            let lane = pos.dot(n);
            if lane == bottom || lane == top {
                return Err("A molecule is midway between two reaction rows".into());
            }
            if t < low || t > high || lane < bottom || lane > top {
                continue;
            }
            if t <= 0. {
                lhs.push(ids)
            } else if t >= v.length() {
                rhs.push(ids)
            } else {
                return Err("Move molecules beyond the arrow endpoints".into());
            }
        }
        if lhs.is_empty() || rhs.is_empty() {
            return Err("Place molecules on both sides".into());
        }
        let left = lhs.len();
        lhs.extend(rhs);
        Ok((lhs, left))
    }
    pub fn step(&self, index: usize) -> Result<Reaction> {
        let (groups, left) = self.step_groups(index)?;
        let arrow = self
            .arrows
            .iter()
            .filter(|a| a.2.reaction())
            .nth(index)
            .ok_or("Choose a reaction arrow")?;
        let lhs: Vec<_> = groups.iter().map(|ids| self.subset(ids)).collect();
        let n = lhs.len();
        if n > 32 {
            return Err("Up to 32 species per step".into());
        }
        let data: Vec<_> = lhs.iter().map(Doc::analyze).collect();
        if data.iter().any(|a| !a.warnings.is_empty()) {
            return Err("Resolve structure warnings first".into());
        }
        let elements: BTreeSet<_> = data.iter().flat_map(|a| a.counts.keys()).collect();
        let sign = |i| if i < left { 1i64 } else { -1i64 };
        let mut rows: Vec<Vec<_>> = elements
            .iter()
            .map(|&e| {
                data.iter()
                    .enumerate()
                    .map(|(i, a)| sign(i) * a.counts.get(e).copied().unwrap_or(0) as i64)
                    .collect()
            })
            .collect();
        rows.push(
            data.iter()
                .enumerate()
                .map(|(i, a)| sign(i) * a.charge as i64)
                .collect(),
        );
        let coefficients = solve(rows, n)?;
        Ok(Reaction {
            molecules: lhs,
            groups,
            equilibrium: arrow.2.equilibrium(),
            left,
            coefficients,
        })
    }
}
impl Reaction {
    pub fn equation(&self) -> String {
        let mut out = String::new();
        for (i, (d, k)) in self.molecules.iter().zip(&self.coefficients).enumerate() {
            if i == self.left {
                out += if self.equilibrium { " <=> " } else { " -> " }
            } else if i > 0 {
                out += " + "
            }
            if *k != 1 {
                out += &format!("{k} ")
            }
            out += &d.analyze().formula()
        }
        out
    }
}
impl Reaction {
    pub fn scale_for(&self, i: usize, amount: f64, by_mass: bool) -> f64 {
        let factor = if by_mass {
            self.molecules[i].analyze().mass
        } else {
            1.
        };
        amount / (factor * self.coefficients[i] as f64)
    }
    pub fn amounts(&self, i: usize, scale: f64, yield_percent: f64) -> (f64, f64) {
        let amount = self.coefficients[i] as f64
            * scale
            * if i >= self.left {
                yield_percent / 100.
            } else {
                1.
            };
        (amount, amount * self.molecules[i].analyze().mass)
    }
    pub fn table(&self, scale: f64, yield_percent: f64) -> String {
        let mut text = String::from("Role\tFormula\tCoefficient\tmmol\tmg\tProduct yield (%)\n");
        for (i, d) in self.molecules.iter().enumerate() {
            let (amount, mass) = self.amounts(i, scale, yield_percent);
            let (role, yield_cell) = if i < self.left {
                ("Reactant", String::new())
            } else {
                ("Product", yield_percent.to_string())
            };
            text += &format!(
                "{role}\t{}\t{}\t{amount:.6}\t{mass:.6}\t{yield_cell}\n",
                d.analyze().formula(),
                self.coefficients[i]
            )
        }
        text
    }
}
impl Editor {
    pub fn reaction_panel(&mut self, ui: &mut Ui) {
        ui.separator();
        ui.strong("Reaction balance");
        let steps: Vec<_> = self
            .doc
            .arrows
            .iter()
            .enumerate()
            .filter_map(|(i, a)| a.2.reaction().then_some(i))
            .collect();
        if steps.is_empty() {
            return;
        }
        self.reaction_step = self.reaction_step.min(steps.len() - 1);
        if steps.len() > 1 {
            if let [i] = self.selection.arrows.as_slice() {
                if let Some(step) = steps.iter().position(|j| j == i) {
                    self.reaction_step = step
                }
            }
            ComboBox::from_id_salt("step")
                .selected_text(format!(
                    "Step {} of {}",
                    self.reaction_step + 1,
                    steps.len()
                ))
                .show_ui(ui, |ui| {
                    for (i, &id) in steps.iter().enumerate() {
                        if ui
                            .selectable_value(&mut self.reaction_step, i, format!("Step {}", i + 1))
                            .clicked()
                        {
                            self.tool = crate::editor::Tool::Select;
                            self.selection = Default::default();
                            self.selection.arrows.push(id)
                        }
                    }
                });
        }
        if steps.len() > 1 && ui.button("Copy all step amounts").clicked() {
            match self.doc.pathway_table() {
                Ok(text) => ui.ctx().copy_text(text),
                Err(e) => self.error = Some(e),
            }
        }
        self.map_report(ui);
        let result = if steps.len() == 1 {
            self.doc.reaction()
        } else {
            self.doc.step(self.reaction_step)
        };
        match result {
            Err(e) => {
                ui.label(e);
            }
            Ok(r) => {
                let equation = r.equation();
                ui.label(&equation);
                let id = steps[self.reaction_step];
                let mut params = self.doc.arrows[id].4.clone();
                params.basis = params.basis.min(r.left - 1);
                let before = params.clone();
                let mut individual = params.individual();
                if ui
                    .checkbox(&mut individual, "Individual reactant amounts")
                    .changed()
                {
                    params.use_basis = !individual;
                    if individual && params.inputs.is_empty() {
                        params.inputs = r.default_inputs(params.extent)
                    }
                }
                if individual {
                    r.edit_inputs(ui, &mut params)
                } else {
                    let label =
                        |i: usize| format!("{}  {}", i + 1, r.molecules[i].analyze().formula());
                    ui.small("Reactant basis");
                    ComboBox::from_id_salt("basis")
                        .selected_text(label(params.basis))
                        .show_ui(ui, |ui| {
                            for i in 0..r.left {
                                ui.selectable_value(&mut params.basis, i, label(i));
                            }
                        });
                    ui.horizontal(|ui| {
                        let (mol, mg) = r.amounts(params.basis, params.extent, 100.);
                        let mut value = if params.basis_mass { mg } else { mol };
                        if ui
                            .add(
                                DragValue::new(&mut value)
                                    .speed(0.1)
                                    .range(0.000001..=1e9)
                                    .max_decimals(6),
                            )
                            .changed()
                        {
                            params.extent = r.scale_for(params.basis, value, params.basis_mass);
                        }
                        ui.selectable_value(&mut params.basis_mass, false, "mmol");
                        ui.selectable_value(&mut params.basis_mass, true, "mg");
                    });
                }
                ui.add(
                    Slider::new(&mut params.yield_percent, 0.0..=100.)
                        .suffix("%")
                        .text("Yield"),
                );
                if params != before && params.valid() {
                    let mut doc = self.doc.clone();
                    doc.arrows[id].4 = params.clone();
                    self.change(doc)
                }
                if individual {
                    match self.doc.batch(self.reaction_step) {
                        Ok(batch) => batch.show(ui, &r, &equation),
                        Err(e) => {
                            ui.label(e);
                        }
                    }
                } else {
                    Grid::new("stoich").striped(true).show(ui, |ui| {
                        ui.small("Species");
                        ui.small("mmol");
                        ui.small("mg");
                        ui.end_row();
                        for (i, d) in r.molecules.iter().enumerate() {
                            let (amount, mass) = r.amounts(i, params.extent, params.yield_percent);
                            ui.label(format!(
                                "{} {}",
                                if i < r.left { "In" } else { "Out" },
                                d.analyze().formula()
                            ));
                            ui.label(format!("{amount:.3}"));
                            ui.label(format!("{mass:.2}"));
                            ui.end_row()
                        }
                    });
                    ui.horizontal_wrapped(|ui| {
                        if ui.button("Copy equation").clicked() {
                            ui.ctx().copy_text(equation)
                        }
                        if ui.button("Copy table").clicked() {
                            ui.ctx()
                                .copy_text(r.table(params.extent, params.yield_percent))
                        }
                    });
                    ui.small("Assumed yield scales all products. Reactant amounts use the balanced ratio. Settings apply to the displayed step.");
                }
            }
        }
        ui.separator();
    }
}
