//! Isotopic masses and representative abundances from NIST SRD 144.
//! https://physics.nist.gov/cgi-bin/Compositions/stand_alone.pl?ele=&ascii=ascii2&isotype=some
use crate::{analysis::Analysis, editor::Editor, model::*, render::BLUE};
use eframe::egui::*;
use std::collections::BTreeMap;

// Mass number, relative atomic mass, and representative natural fraction.
pub fn nuclides(symbol: &str) -> &'static [(u16, f64, f64)] {
    match symbol {
        "H" => &[
            (1, 1.00782503223f64, 0.999885f64),
            (2, 2.01410177812f64, 0.000115f64),
            (3, 3.0160492779f64, 0f64),
        ],
        "Li" => &[
            (6, 6.0151228874f64, 0.0759f64),
            (7, 7.0160034366f64, 0.9241f64),
        ],
        "B" => &[
            (10, 10.01293695f64, 0.199f64),
            (11, 11.00930536f64, 0.801f64),
        ],
        "C" => &[
            (12, 12f64, 0.9893f64),
            (13, 13.00335483507f64, 0.0107f64),
            (14, 14.0032419884f64, 0f64),
        ],
        "N" => &[
            (14, 14.00307400443f64, 0.99636f64),
            (15, 15.00010889888f64, 0.00364f64),
        ],
        "O" => &[
            (16, 15.99491461957f64, 0.99757f64),
            (17, 16.9991317565f64, 0.00038f64),
            (18, 17.99915961286f64, 0.00205f64),
        ],
        "F" => &[(19, 18.99840316273f64, 1f64)],
        "Na" => &[(23, 22.989769282f64, 1f64)],
        "Mg" => &[
            (24, 23.985041697f64, 0.7899f64),
            (25, 24.985836976f64, 0.1f64),
            (26, 25.982592968f64, 0.1101f64),
        ],
        "Si" => &[
            (28, 27.97692653465f64, 0.92223f64),
            (29, 28.9764946649f64, 0.04685f64),
            (30, 29.973770136f64, 0.03092f64),
        ],
        "P" => &[(31, 30.97376199842f64, 1f64)],
        "S" => &[
            (32, 31.9720711744f64, 0.9499f64),
            (33, 32.9714589098f64, 0.0075f64),
            (34, 33.967867004f64, 0.0425f64),
            (36, 35.96708071f64, 0.0001f64),
        ],
        "Cl" => &[
            (35, 34.968852682f64, 0.7576f64),
            (37, 36.965902602f64, 0.2424f64),
        ],
        "K" => &[
            (39, 38.9637064864f64, 0.932581f64),
            (40, 39.963998166f64, 0.000117f64),
            (41, 40.9618252579f64, 0.067302f64),
        ],
        "Se" => &[
            (74, 73.922475934f64, 0.0089f64),
            (76, 75.919213704f64, 0.0937f64),
            (77, 76.919914154f64, 0.0763f64),
            (78, 77.91730928f64, 0.2377f64),
            (80, 79.9165218f64, 0.4961f64),
            (82, 81.9166995f64, 0.0873f64),
        ],
        "Br" => &[
            (79, 78.9183376f64, 0.5069f64),
            (81, 80.9162897f64, 0.4931f64),
        ],
        "I" => &[(127, 126.9044719f64, 1f64)],
        _ => &[],
    }
}
pub fn isotope_mass(e: &str, n: u16) -> Option<f64> {
    nuclides(e).iter().find(|x| x.0 == n).map(|x| x.1)
}
pub fn principal(e: &str) -> Option<(u16, f64)> {
    nuclides(e)
        .iter()
        .max_by(|a, b| a.2.total_cmp(&b.2))
        .map(|x| (x.0, x.1))
}
impl Atom {
    pub fn composition_key(&self) -> String {
        if self.isotope == 0 {
            self.e.clone()
        } else {
            format!("[{}{}]", self.isotope, self.e)
        }
    }
    pub fn relabel(&mut self, s: &str) {
        if self.e != s {
            self.isotope = 0;
            self.e = s.into()
        }
    }
}
pub fn weight(key: &str) -> f64 {
    if let Some(i) = element(key) {
        return ELEMENTS[i].3;
    }
    let (symbol, num) = split_key(key);
    isotope_mass(symbol, num).unwrap_or(0.)
}
pub fn split_key(key: &str) -> (&str, u16) {
    if let Some(label) = key.strip_prefix('[').and_then(|x| x.strip_suffix(']')) {
        let i = label.bytes().take_while(u8::is_ascii_digit).count();
        if let Ok(n) = label[..i].parse() {
            return (&label[i..], n);
        }
    }
    (key, 0)
}
#[derive(Clone, Copy, Default)]
pub struct Peak {
    pub mass: f64,
    pub fraction: f64,
}
impl Analysis {
    pub fn exact_mass(&self) -> Option<f64> {
        if !self.warnings.is_empty() || self.counts.is_empty() {
            return None;
        }
        let mut total = 0.;
        for (key, count) in &self.counts {
            let (s, n) = split_key(key);
            let m = if n == 0 {
                principal(s)?.1
            } else {
                isotope_mass(s, n)?
            };
            total += m * (*count as f64)
        }
        Some(total)
    }
    /// Combine isotopologues of equal nominal mass. Track their first moments
    /// separately so each bucket retains its probability-weighted centroid.
    pub fn peaks(&self) -> Option<Vec<Peak>> {
        self.exact_mass()?;
        if self.counts.values().sum::<usize>() > 512 {
            return None;
        }
        let mut bins = BTreeMap::from([(
            0u32,
            Peak {
                mass: 0.,
                fraction: 1.,
            },
        )]);
        for (key, count) in &self.counts {
            let (s, n) = split_key(key);
            let variants = if n != 0 {
                vec![(n, isotope_mass(s, n)?, 1.)]
            } else {
                nuclides(s).iter().copied().filter(|x| x.2 > 0.).collect()
            };
            for _ in 0..*count {
                let mut next: BTreeMap<u32, Peak> = BTreeMap::new();
                for (&num, p) in &bins {
                    for &(k, m, f) in &variants {
                        let entry = next.entry(num + k as u32).or_default();
                        entry.fraction += p.fraction * f;
                        entry.mass += (p.mass + m * p.fraction) * f;
                    }
                }
                next.retain(|_, p| p.fraction > 1e-16);
                bins = next;
            }
        }
        Some(
            bins.into_values()
                .map(|p| Peak {
                    mass: p.mass / p.fraction,
                    fraction: p.fraction,
                })
                .collect(),
        )
    }
    pub fn spectrum_ui(&self, ui: &mut Ui) {
        let Some(m) = self.exact_mass() else { return };
        ui.label(format!("Exact mass   {m:.6} Da")).on_hover_text("Most abundant isotope per element, with explicit labels fixed. Atomic masses, without ion charge correction.");
        ui.collapsing("Isotope distribution", |ui| {
            let Some(peaks) = self.peaks() else {
                ui.label("Limited to 512 atoms including H.");
                return;
            };
            let max = peaks.iter().map(|p| p.fraction).fold(0., f64::max);
            let peaks: Vec<_> = peaks
                .iter()
                .filter(|p| p.fraction >= max * 0.0001)
                .collect();
            if peaks.is_empty() {
                return;
            }
            let (r, _) = ui.allocate_exact_size(vec2(ui.available_width(), 88.), Sense::hover());
            let p = ui.painter();
            let area = r.shrink(6.);
            let min = peaks[0].mass - 0.5;
            let span = peaks.last().unwrap().mass + 0.5 - min;
            p.hline(
                area.x_range(),
                area.bottom(),
                Stroke::new(1., Color32::GRAY),
            );
            for peak in &peaks {
                let x = area.left() + area.width() * ((peak.mass - min) / span) as f32;
                let y = area.bottom() - area.height() * (peak.fraction / max) as f32;
                p.line_segment([pos2(x, area.bottom()), pos2(x, y)], Stroke::new(2., BLUE));
            }
            ui.small("Centroid (Da)       Relative intensity");
            for peak in &peaks {
                ui.monospace(format!(
                    "{:>11.5}    {:>7.2}%",
                    peak.mass,
                    peak.fraction / max * 100.
                ));
            }
            if ui.button("Copy peak table").clicked() {
                let mut text = String::from("Mass (Da)\tRelative intensity (%)\tProbability\n");
                for peak in peaks {
                    text += &format!(
                        "{:.7}\t{:.5}\t{:.10}\n",
                        peak.mass,
                        peak.fraction / max * 100.,
                        peak.fraction
                    )
                }
                ui.ctx().copy_text(text)
            }
            ui.small("Grouped by nominal mass. Peaks below 0.01% of the maximum are hidden.");
        });
    }
}
impl Editor {
    pub fn set_isotope(&mut self, n: u16) {
        let mut d = self.doc.clone();
        for &i in &self.selection.atoms {
            let a = &mut d.atoms[i];
            if n != 0 && isotope_mass(&a.e, n).is_none() {
                return;
            }
            a.isotope = n
        }
        self.change(d)
    }
    pub fn isotope_menu(&mut self, ui: &mut Ui) {
        let Some(&i) = self.selection.atoms.first() else {
            ui.label("Select atoms of one element first.");
            return;
        };
        let a = &self.doc.atoms[i];
        if self
            .selection
            .atoms
            .iter()
            .any(|&j| self.doc.atoms[j].e != a.e)
            || nuclides(&a.e).is_empty()
        {
            ui.label("Select atoms of one supported element.");
            return;
        }
        let mut edit = None;
        if ui
            .selectable_label(a.isotope == 0, "Natural abundance")
            .clicked()
        {
            edit = Some(0)
        }
        for &(n, m, _) in nuclides(&a.e) {
            if ui
                .selectable_label(a.isotope == n, format!("{n}{}    {m:.6}", a.e))
                .clicked()
            {
                edit = Some(n)
            }
        }
        if let Some(n) = edit {
            self.set_isotope(n);
            ui.close_menu()
        }
    }
}
