//! Quantities are local to an arrow. A link follows the drawn component, never a formula search.
use crate::{arrows::Quantities, files::Result, model::Doc, reaction::Reaction};
use eframe::egui::*;
use serde::{Deserialize, Serialize};
use std::collections::BTreeMap;

#[derive(Clone, Copy, Debug, PartialEq, Serialize, Deserialize)]
pub enum Unit {
    Mmol,
    Mg,
    Solution,
    Linked,
}
impl Unit {
    fn name(self) -> &'static str {
        match self {
            Self::Mmol => "mmol",
            Self::Mg => "mg",
            Self::Solution => "mL",
            Self::Linked => "From step",
        }
    }
}
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct Input {
    pub formula: String,
    pub value: f64,
    pub unit: Unit,
    pub purity: f64,
    pub molarity: f64,
}
impl Input {
    pub fn valid(&self) -> bool {
        !self.formula.is_empty()
            && (0.0..=1e15).contains(&self.value)
            && (0.0..=100.).contains(&self.purity)
            && (1e-12..=1e6).contains(&self.molarity)
    }
    fn factor(&self, mass: f64) -> f64 {
        match self.unit {
            Unit::Mg => 1. / mass,
            Unit::Solution => self.molarity,
            _ => 1.,
        }
    }
    fn edit(&mut self, ui: &mut Ui, mass: f64) {
        ui.horizontal_wrapped(|ui| {
            if self.unit != Unit::Linked {
                ui.add(
                    DragValue::new(&mut self.value)
                        .speed(0.05)
                        .range(0.0..=1e15)
                        .max_decimals(8),
                );
            }
            let old = self.unit;
            let raw = self.value * self.factor(mass);
            ComboBox::from_id_salt("unit")
                .width(95.)
                .selected_text(self.unit.name())
                .show_ui(ui, |ui| {
                    for unit in [Unit::Mmol, Unit::Mg, Unit::Solution, Unit::Linked] {
                        ui.selectable_value(&mut self.unit, unit, unit.name());
                    }
                });
            if self.unit != old {
                self.value = raw / self.factor(mass);
            }
        });
        if self.unit != Unit::Linked {
            ui.horizontal_wrapped(|ui| {
                if self.unit == Unit::Solution {
                    ui.add(
                        DragValue::new(&mut self.molarity)
                            .range(1e-12..=1e6)
                            .speed(0.01)
                            .max_decimals(8)
                            .suffix(" mol/L"),
                    );
                }
                ui.add(
                    DragValue::new(&mut self.purity)
                        .range(0.0..=100.)
                        .speed(0.1)
                        .suffix("% purity"),
                );
            });
        }
    }
}
pub struct Batch {
    individual: bool,
    pub supplied: Vec<f64>,
    pub sources: Vec<Option<usize>>,
    pub limiting: Vec<usize>,
    pub extent: f64,
    pub yield_percent: f64,
}
impl Reaction {
    pub fn default_inputs(&self, extent: f64) -> Vec<Input> {
        (0..self.left)
            .map(|i| Input {
                formula: self.molecules[i].analyze().formula(),
                value: self.amounts(i, extent, 100.).0,
                unit: Unit::Mmol,
                purity: 100.,
                molarity: 1.,
            })
            .collect()
    }
    fn matches_inputs(&self, inputs: &[Input]) -> bool {
        inputs.len() == self.left
            && inputs
                .iter()
                .enumerate()
                .all(|(i, v)| v.formula == self.molecules[i].analyze().formula())
    }
    pub fn edit_inputs(&self, ui: &mut Ui, p: &mut Quantities) {
        if !self.matches_inputs(&p.inputs) {
            ui.label("Reactants changed. Reset amounts to use this balance.");
        } else {
            for (i, input) in p.inputs.iter_mut().enumerate() {
                ui.push_id(i, |ui| {
                    ui.label(format!("{}   {}", i + 1, input.formula));
                    input.edit(ui, self.molecules[i].analyze().mass);
                });
            }
        }
        if ui.small_button("Reset inputs to balanced ratio").clicked() {
            p.inputs = self.default_inputs(p.extent)
        }
    }
}
struct Pathway<'a> {
    doc: &'a Doc,
    params: Vec<&'a Quantities>,
    products: BTreeMap<usize, Vec<usize>>,
    cache: BTreeMap<usize, (Reaction, Batch)>,
}
impl Doc {
    pub fn pathway_table(&self) -> Result<String> {
        let mut path = self.pathway(true);
        for i in 0..path.params.len() {
            path.resolve(i, &mut vec![])?;
        }
        let mut text = String::new();
        for (i, (reaction, batch)) in path.cache {
            let table = batch.table(&reaction);
            let mut lines = table.lines();
            let header = lines.next().unwrap();
            if i == 0 {
                text += &format!("Step\tEquation\t{header}\n")
            }
            let equation = reaction.equation();
            for line in lines {
                text += &format!("{}\t{equation}\t{line}\n", i + 1)
            }
        }
        Ok(text)
    }
    pub fn batch(&self, step: usize) -> Result<Batch> {
        let current = &self
            .arrows
            .iter()
            .filter(|a| a.2.reaction())
            .nth(step)
            .ok_or("Choose a reaction step")?
            .4;
        let mut path = self
            .pathway(current.individual() && current.inputs.iter().any(|v| v.unit == Unit::Linked));
        path.resolve(step, &mut vec![])?;
        Ok(path.cache.remove(&step).unwrap().1)
    }
    fn pathway(&self, links: bool) -> Pathway<'_> {
        let params: Vec<_> = self
            .arrows
            .iter()
            .filter(|a| a.2.reaction())
            .map(|a| &a.4)
            .collect();
        let mut products = BTreeMap::<usize, Vec<usize>>::new();
        if links {
            for j in 0..params.len() {
                if let Ok((groups, left)) = self.step_groups(j) {
                    for ids in &groups[left..] {
                        products.entry(ids[0]).or_default().push(j)
                    }
                }
            }
        }
        Pathway {
            doc: self,
            params,
            products,
            cache: BTreeMap::new(),
        }
    }
}
impl Pathway<'_> {
    fn resolve(&mut self, step: usize, stack: &mut Vec<usize>) -> Result<()> {
        if self.cache.contains_key(&step) {
            return Ok(());
        }
        if stack.contains(&step) || stack.len() >= 64 {
            return Err("Circular link or more than 64 linked steps".into());
        }
        stack.push(step);
        let r = self
            .doc
            .step(step)
            .map_err(|e| format!("Step {} — {e}", step + 1))?;
        let p = self.params[step];
        let inputs = if !p.individual() {
            r.default_inputs(p.extent)
        } else {
            p.inputs.clone()
        };
        if !r.matches_inputs(&inputs) {
            return Err(format!("Reset inputs in step {}", step + 1));
        }
        let mut supplied = vec![];
        let mut sources = vec![];
        let mut scales = vec![];
        for (i, v) in inputs.iter().enumerate() {
            let amount = if v.unit == Unit::Linked {
                let key = r.groups[i][0];
                let producer = match self.products.get(&key).map(Vec::as_slice) {
                    Some(&[j]) => j,
                    Some(_) => return Err(format!("{} has multiple sources", v.formula)),
                    None => {
                        return Err(format!(
                            "{} must be drawn as a shared product of another step",
                            v.formula
                        ))
                    }
                };
                self.resolve(producer, stack)?;
                let (up, batch) = &self.cache[&producer];
                let j = up
                    .groups
                    .iter()
                    .position(|g| g == &r.groups[i])
                    .ok_or("Intermediate changed")?;
                sources.push(Some(producer));
                up.amounts(j, batch.extent, batch.yield_percent).0
            } else {
                sources.push(None);
                v.value * v.factor(r.molecules[i].analyze().mass) * v.purity / 100.
            };
            if !amount.is_finite() || amount < 0. {
                return Err("Check the supplied amount and molecular mass".into());
            }
            supplied.push(amount);
            scales.push(amount / r.coefficients[i] as f64)
        }
        let extent = scales.iter().copied().fold(f64::INFINITY, f64::min);
        let limiting = scales
            .iter()
            .enumerate()
            .filter_map(|(i, &x)| (x <= extent * (1. + 1e-9)).then_some(i))
            .collect();
        let batch = Batch {
            individual: p.individual(),
            supplied,
            sources,
            limiting,
            extent,
            yield_percent: p.yield_percent,
        };
        self.cache.insert(step, (r, batch));
        stack.pop();
        Ok(())
    }
}
impl Batch {
    pub fn excess(&self, r: &Reaction, i: usize) -> f64 {
        (self.supplied[i] - r.amounts(i, self.extent, 100.).0).max(0.)
    }
    pub fn table(&self, r: &Reaction) -> String {
        let mut text=String::from("Role\tFormula\tCoefficient\tSource step\tSupplied mmol\tExcess mmol\tBalanced mmol\tEstimated mmol\tEstimated mg\tProduct yield (%)\n");
        for (i, d) in r.molecules.iter().enumerate() {
            let (amt, mg) = r.amounts(i, self.extent, self.yield_percent);
            let balanced = r.amounts(i, self.extent, 100.).0;
            let formula = d.analyze().formula();
            let k = r.coefficients[i];
            if i < r.left && !self.individual {
                text += &format!(
                    "Balanced input\t{formula}\t{k}\t\t\t\t{balanced:.8}\t{amt:.8}\t{mg:.8}\t\n"
                );
            } else if i < r.left {
                let role = if self.limiting.contains(&i) {
                    "Limiting"
                } else {
                    "Reactant"
                };
                let from = self.sources[i]
                    .map(|j| (j + 1).to_string())
                    .unwrap_or_default();
                text+=&format!("{role}\t{formula}\t{k}\t{from}\t{:.8}\t{:.8}\t{balanced:.8}\t{amt:.8}\t{mg:.8}\t\n",self.supplied[i],self.excess(r,i));
            } else {
                text += &format!(
                    "Product\t{formula}\t{k}\t\t\t\t{balanced:.8}\t{amt:.8}\t{mg:.8}\t{}\n",
                    self.yield_percent
                );
            }
        }
        text
    }
    pub fn show(&self, ui: &mut Ui, r: &Reaction, equation: &str) {
        ui.strong("Reactant availability");
        for (i, &amount) in self.supplied.iter().enumerate() {
            let from = self.sources[i]
                .map(|j| format!(" from step {}", j + 1))
                .unwrap_or_default();
            ui.label(format!(
                "{}   {}   {amount:.4} mmol{from}",
                i + 1,
                r.molecules[i].analyze().formula()
            ));
            if self.limiting.contains(&i) {
                ui.colored_label(crate::render::BLUE, "Limiting");
            } else {
                ui.small(format!("{:.4} mmol excess", self.excess(r, i)));
            }
        }
        ui.strong("Estimated products");
        for i in r.left..r.molecules.len() {
            let (amt, mg) = r.amounts(i, self.extent, self.yield_percent);
            ui.label(format!(
                "{}   {amt:.4} mmol · {mg:.3} mg",
                r.molecules[i].analyze().formula()
            ));
            ui.small(format!(
                "At 100%   {:.4} mmol",
                r.amounts(i, self.extent, 100.).0
            ));
        }
        ui.horizontal_wrapped(|ui| {
            if ui.button("Copy equation").clicked() {
                ui.ctx().copy_text(equation.to_owned())
            }
            if ui.button("Copy table").clicked() {
                ui.ctx().copy_text(self.table(r))
            }
        });
        ui.small("Excess assumes full conversion. Yield scales products only. A link uses the full estimated output of the shared intermediate.");
    }
}
