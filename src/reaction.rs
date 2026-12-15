//! Single-step reaction accounting. The diagram supplies species and direction.
use crate::{editor::Editor, files::Result, model::Doc};
use eframe::egui::*;
use std::collections::BTreeSet;
pub struct Reaction {
    pub molecules: Vec<Doc>,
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
        let arrows: Vec<_> = self.arrows.iter().filter(|a| a.2.reaction()).collect();
        let [arrow] = arrows.as_slice() else {
            return Err("Draw exactly one reaction arrow".into());
        };
        let (a, b) = (arrow.0, arrow.1);
        let v = b - a;
        if v.length() < 10. {
            return Err("Arrow too short".into());
        }
        let mut lhs = vec![];
        let mut rhs = vec![];
        for ids in self.groups() {
            let molecule = self.subset(&ids);
            let (lo, hi) = molecule.bounds();
            let t = (((lo + hi) * 0.5 - a).dot(v)) / v.length_sq();
            if t <= 0. {
                lhs.push(molecule)
            } else if t >= 1. {
                rhs.push(molecule)
            } else {
                return Err("Move molecules beyond the arrow endpoints".into());
            }
        }
        if lhs.is_empty() || rhs.is_empty() {
            return Err("Place molecules on both sides".into());
        }
        let left = lhs.len();
        lhs.extend(rhs);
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
            equilibrium: arrow.2 == crate::arrows::Kind::Equilibrium,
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
impl Editor {
    pub fn reaction_panel(&mut self, ui: &mut Ui) {
        ui.separator();
        ui.strong("Reaction balance");
        match self.doc.reaction() {
            Err(e) => {
                ui.label(e);
            }
            Ok(r) => {
                let equation = r.equation();
                ui.label(&equation);
                if ui.button("Copy equation").clicked() {
                    ui.ctx().copy_text(equation)
                }
                ui.horizontal(|ui| {
                    ui.label("Scale (mmol)");
                    ui.add(
                        DragValue::new(&mut self.extent)
                            .speed(0.1)
                            .range(0.001..=1e6),
                    );
                });
                Grid::new("stoich").striped(true).show(ui, |ui| {
                    ui.small("Species");
                    ui.small("mmol");
                    ui.small("mg");
                    ui.end_row();
                    for (i, (d, k)) in r.molecules.iter().zip(r.coefficients).enumerate() {
                        let amount = k as f64 * self.extent;
                        let a = d.analyze();
                        ui.label(format!(
                            "{} {}",
                            if i < r.left { "In" } else { "Out" },
                            a.formula()
                        ));
                        ui.label(format!("{amount:.3}"));
                        ui.label(format!("{:.2}", amount * a.mass));
                        ui.end_row()
                    }
                });
                ui.small("Theoretical amounts assume complete conversion. Coefficients use formulas and charge only.");
            }
        }
        ui.separator();
    }
}
