//! Atom-level properties, separate from the identity of the element.
use crate::{editor::Editor, files::Result, model::*};
use eframe::egui::*;
use serde::{Deserialize, Serialize};
#[derive(Clone, Copy, Default, Serialize, Deserialize, Debug, PartialEq, Eq)]
#[repr(u8)]
pub enum Radical {
    #[default]
    None = 0,
    Singlet = 1,
    Doublet = 2,
    Triplet = 3,
}
impl Radical {
    pub fn decode(code: i32) -> Result<Self> {
        match code {
            0 => Ok(Self::None),
            1 => Ok(Self::Singlet),
            2 => Ok(Self::Doublet),
            3 => Ok(Self::Triplet),
            _ => Err("Unknown radical state".into()),
        }
    }
    pub fn from_xml(s: &str) -> Result<Self> {
        match s {
            "None" => Ok(Self::None),
            "Singlet" => Ok(Self::Singlet),
            "Doublet" => Ok(Self::Doublet),
            "Triplet" => Ok(Self::Triplet),
            _ => Err("Unknown radical state".into()),
        }
    }
    pub fn absent(&self) -> bool {
        *self == Self::None
    }
    pub fn deficit(self) -> i32 {
        match self {
            Self::None => 0,
            Self::Doublet => 1,
            _ => 2,
        }
    }
}
impl Atom {
    pub fn has_target(&self) -> bool {
        element(&self.e).is_some_and(|i| ELEMENTS[i].2 > 0)
    }
    pub fn capacity(&self, v: i32) -> i32 {
        let Some(i) = element(&self.e) else { return 0 };
        let target = ELEMENTS[i].2;
        if target == 0 {
            return 0;
        }
        let mut target = target
            + match self.e.as_str() {
                "C" | "H" => -self.q.abs(),
                "B" => -self.q,
                _ => self.q,
            };
        // Expanded valences of neutral S and P only: a sulfonium S+ or a
        // phosphonium P+ is full at three or four bonds (R20-S: Me3S+ took
        // an H, or a radical when read with none).
        if self.e == "S" && self.q == 0 && v > 2 {
            target = if v <= 4 { 4 } else { 6 }
        }
        if self.e == "P" && self.q == 0 && v > 3 {
            target = 5
        }
        if target < v && crate::smiles_stereo::hypervalent(&self.e, self.q, v) {
            // An expanded octet at exactly one of the element's higher
            // valences (I in PhI(OAc)2 and Dess-Martin periodinane, PF6-,
            // SeO2, sulfoxonium S+): no hydrogens and no valence error.
            return 0;
        }
        target - v
    }
    pub fn inferred(&self, v: i32) -> i32 {
        if !self.has_target() {
            return 0;
        }
        self.capacity(v) - self.radical.deficit()
    }
    // A single missing valence can be shown as a doublet. A pair of missing
    // valences alone cannot distinguish singlet and triplet multiplicity.
    pub fn read_count(&mut self, v: i32, h: i32) -> Result<()> {
        if !(0..=9).contains(&h) {
            return Err("Hydrogen count outside 0–9".into());
        }
        if self.has_target() && self.radical.absent() {
            match self.capacity(v) - h {
                0 | 2 => {}
                1 => self.radical = Radical::Doublet,
                _ => return Err("Unsupported valence or hydrogen count".into()),
            }
        }
        self.fixed_h = Some(h as u8);
        Ok(())
    }
}
impl Doc {
    pub fn expand_h(&self, selected: &[usize]) -> Result<Self> {
        let mut d = self.clone();
        let val = self.valences();
        let mut todo = vec![];
        for (i, a) in self.atoms.iter().enumerate() {
            if a.e == "H"
                || special(&a.e)
                || a.e == "*"
                || (!selected.is_empty() && !selected.contains(&i))
            {
                continue;
            }
            let h = self.hydrogens(i, val[i]);
            if h < 0 || a.has_target() && h > a.inferred(val[i]) {
                return Err("Resolve valence warnings before expanding H".into());
            }
            if h > 0 {
                todo.push((i, h as usize))
            }
        }
        if self.atoms.len() + todo.iter().map(|x| x.1).sum::<usize>() > 5000 {
            return Err("Expansion exceeds 5000 atoms".into());
        }
        for (i, h) in todo {
            let center = d.atoms[i].p;
            if d.atoms[i].fixed_h.is_some() {
                d.atoms[i].fixed_h = Some(0)
            }
            let neighbors: Vec<_> = self
                .bonds
                .iter()
                .filter(|b| b.0 == i || b.1 == i)
                .map(|b| (self.atoms[b.0 + b.1 - i].p - center).angle())
                .collect();
            let step = std::f32::consts::TAU / (neighbors.len() + h) as f32;
            let mut angles = vec![];
            if neighbors.len() <= 1 {
                let first = neighbors
                    .first()
                    .copied()
                    .map_or(-std::f32::consts::FRAC_PI_2, |t| t + step);
                for j in 0..h {
                    angles.push(first + j as f32 * step)
                }
            } else {
                for _ in 0..h {
                    let mut occupied = neighbors.clone();
                    occupied.extend(&angles);
                    occupied.sort_by(f32::total_cmp);
                    occupied.push(occupied[0] + std::f32::consts::TAU);
                    let gap = occupied
                        .windows(2)
                        .max_by(|a, b| (a[1] - a[0]).total_cmp(&(b[1] - b[0])))
                        .unwrap();
                    angles.push((gap[0] + gap[1]) * 0.5)
                }
            }
            for theta in angles {
                let mut best = None;
                for delta in [0., 15., -15., 30., -30., 45., -45., 60., -60.] {
                    let p = center + Vec2::angled(theta + f32::to_radians(delta)) * L;
                    let clearance = d
                        .atoms
                        .iter()
                        .map(|a| (a.p - p).length())
                        .fold(32., f32::min);
                    if best.is_none_or(|(score, _)| clearance > score) {
                        best = Some((clearance, p))
                    }
                    if clearance >= 32. {
                        break;
                    }
                }
                let (clearance, p) = best.unwrap();
                if clearance < 14. {
                    return Err("Make more room around the selected atoms".into());
                }
                let j = d.add(p, "H");
                d.link(i, j, 1)
            }
        }
        Ok(d)
    }
    pub fn collapse_h(&self, selected: &[usize]) -> Self {
        let mut d = self.clone();
        let v = self.valences();
        let mut removed = vec![];
        let mut counts = vec![0; self.atoms.len()];
        for &Bond(a, b, k) in &self.bonds {
            if k != 1 || !selected.is_empty() && !selected.contains(&a) && !selected.contains(&b) {
                continue;
            }
            let (i, j) = if self.atoms[a].e == "H" {
                (a, b)
            } else {
                (b, a)
            };
            let h = &self.atoms[i];
            let parent = &self.atoms[j];
            if h.e != "H"
                || v[i] != 1
                || h.map != 0
                || !h.number.empty()
                || h.isotope != 0
                || h.q != 0
                || !h.radical.absent()
                || h.fixed_h.unwrap_or(0) > 0
                || parent.e == "H"
                || parent.e == "*"
                || special(&parent.e)
            {
                continue;
            }
            if self.hydrogens(j, v[j]) < 0 || self.hydrogens(j, v[j]) + counts[j] >= 9 {
                continue;
            }
            counts[j] += 1;
            removed.push(i)
        }
        for (j, &count) in counts.iter().enumerate() {
            if count == 0 {
                continue;
            }
            let total = self.hydrogens(j, v[j]) + count;
            let parent = &mut d.atoms[j];
            if parent.fixed_h.is_some() || parent.inferred(v[j] - count) != total {
                parent.fixed_h = Some(total as u8)
            }
        }
        d.remove(removed);
        d
    }
}
impl Editor {
    pub fn hydrogen_action(&mut self, expand: bool) {
        if self.selection.len() != 0 && self.selection.atoms.is_empty() {
            self.status = "Select atoms first".into();
            return;
        }
        let result = if expand {
            self.doc.expand_h(&self.selection.atoms)
        } else {
            Ok(self.doc.collapse_h(&self.selection.atoms))
        };
        match result {
            Ok(d) => {
                let count = d.atoms.len().abs_diff(self.doc.atoms.len());
                self.status = format!(
                    "{count} H atoms {}",
                    if expand { "expanded" } else { "collapsed" }
                );
                if count != 0 {
                    self.selection = Default::default();
                    self.change(d)
                }
            }
            Err(e) => self.error = Some(e),
        }
    }
    pub fn atom_menu(&mut self, ui: &mut Ui) {
        let ids = &self.selection.atoms;
        let mut d = self.doc.clone();
        let mut changed = false;
        if let Some(&i) = ids.first().filter(|_| {
            ids.iter()
                .all(|&i| !special(&d.atoms[i].e) && d.atoms[i].e != "*")
        }) {
            let first = &d.atoms[i];
            ui.strong(format!("{} selected · {}", ids.len(), first.e));
            ui.small("Formal charge");
            let mut charge = first.q;
            if ui.add(DragValue::new(&mut charge).range(-8..=8)).changed() {
                for &j in ids {
                    d.atoms[j].q = charge
                }
                changed = true
            }
            ui.separator();
            ui.small("Attached hydrogens");
            let mut h = d.atoms[i].fixed_h;
            let mut apply_h = false;
            ui.horizontal(|ui| {
                if ui.selectable_label(h.is_none(), "Auto").clicked() {
                    h = None;
                    apply_h = true
                }
                let mut num = h.unwrap_or_else(|| {
                    self.doc.hydrogens(i, self.doc.valences()[i]).clamp(0, 9) as u8
                });
                if ui.selectable_label(h.is_some(), "Fixed").clicked() {
                    h = Some(num);
                    apply_h = true
                }
                if ui.add(DragValue::new(&mut num).range(0..=9)).changed() {
                    h = Some(num);
                    apply_h = true
                }
            });
            if apply_h {
                for &j in ids {
                    d.atoms[j].fixed_h = h
                }
                changed = true
            }
            ui.small("Radical state");
            for state in [
                Radical::None,
                Radical::Singlet,
                Radical::Doublet,
                Radical::Triplet,
            ] {
                if ui
                    .selectable_label(
                        ids.iter().all(|&j| d.atoms[j].radical == state),
                        format!("{state:?}"),
                    )
                    .clicked()
                {
                    let vals = d.valences();
                    for &j in ids {
                        let a = &mut d.atoms[j];
                        if a.radical != state
                            && a.fixed_h.map(i32::from) == Some(a.inferred(vals[j]))
                        {
                            a.fixed_h = None;
                        }
                        a.radical = state
                    }
                    changed = true
                }
            }
        } else {
            ui.small("Select element atoms to edit their properties.");
        }
        if changed {
            self.change(d)
        }
        ui.separator();
        for (label, expand) in [("Expand hydrogens", true), ("Collapse hydrogens", false)] {
            if ui.button(label).clicked() {
                self.hydrogen_action(expand);
                ui.close_menu()
            }
        }
        ui.small("With no selection, H commands apply to the drawing.");
    }
}
