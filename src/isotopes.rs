//! NIST SRD 144 numeric data. See tools/periodic_data.py.
use crate::{analysis::Analysis, editor::Editor, model::*, render::BLUE};
use eframe::egui::*;
use std::collections::BTreeMap;
use std::sync::OnceLock;

type Nuclide = (u16, f64, f64);
#[derive(Default)]
struct Table {
    rows: Vec<Vec<Nuclide>>,
    estimates: std::collections::BTreeSet<(usize, u16)>,
}
fn table() -> &'static Table {
    static DATA: OnceLock<Table> = OnceLock::new();
    DATA.get_or_init(|| {
        let mut t = Table {
            rows: vec![vec![]; 119],
            ..Default::default()
        };
        for line in include_str!("isotopes.tsv").lines().skip(1) {
            let mut fields = line.split_whitespace();
            let z: usize = fields.next().unwrap().parse().unwrap();
            let n = fields.next().unwrap().parse().unwrap();
            let mass = fields.next().unwrap().parse().unwrap();
            let fraction = fields.next().unwrap().parse().unwrap();
            if fields.next() == Some("1") {
                t.estimates.insert((z, n));
            }
            t.rows[z].push((n, mass, fraction));
        }
        t
    })
}
pub fn estimated(symbol: &str, n: u16) -> bool {
    element(symbol).is_some_and(|i| table().estimates.contains(&(ELEMENTS[i].1, n)))
}
pub fn nuclides(symbol: &str) -> &'static [Nuclide] {
    element(symbol).map_or(&[], |i| table().rows[ELEMENTS[i].1].as_slice())
}
pub fn isotope_mass(e: &str, n: u16) -> Option<f64> {
    nuclides(e).iter().find(|x| x.0 == n).map(|x| x.1)
}
pub fn principal(e: &str) -> Option<(u16, f64)> {
    nuclides(e)
        .iter()
        .filter(|x| x.2 > 0.)
        .max_by(|a, b| a.2.total_cmp(&b.2))
        .map(|x| (x.0, x.1))
}
impl Atom {
    pub fn needs_isotope(&self) -> bool {
        self.isotope == 0
            && element(&self.e).is_some_and(|i| ELEMENTS[i].1 > 0 && ELEMENTS[i].3 == 0.)
    }
    pub fn composition_key(&self) -> String {
        if self.isotope == 0 {
            self.e.clone()
        } else {
            format!("[{}{}]", self.isotope, self.e)
        }
    }
    pub fn relabel(&mut self, s: &str) {
        if s == "C•" {
            self.relabel("C");
            self.radical = Radical::Doublet;
            self.fixed_h = None;
            return;
        }
        if let Some(x) = crate::labels::simple(s) {
            self.relabel(&x.e);
            self.isotope = x.isotope;
            self.q = x.q;
            self.fixed_h = None;
            return;
        }
        if self.e != s {
            self.radical = Radical::None;
            self.fixed_h = None;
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
        if self.counts.keys().any(|key| {
            let (e, n) = split_key(key);
            n != 0 && estimated(e, n)
        }) {
            ui.small("Includes estimated isotope masses.");
        }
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
            .selectable_label(a.isotope == 0, "No isotope label")
            .clicked()
        {
            edit = Some(0)
        }
        crate::periodic::isotope_list(ui, &a.e, a.isotope, &mut edit);
        if let Some(n) = edit {
            self.set_isotope(n);
            ui.close_menu()
        }
    }
}
