use eframe::egui::{vec2, Vec2 as V};
use serde::{Deserialize, Serialize};
use std::collections::BTreeMap;
pub const L: f32 = 48.;
pub const ELEMENTS: [(&str, usize, i32, f64); 17] = [
    ("H", 1, 1, 1.008),
    ("B", 5, 3, 10.81),
    ("C", 6, 4, 12.011),
    ("N", 7, 3, 14.007),
    ("O", 8, 2, 15.999),
    ("F", 9, 1, 18.998),
    ("Si", 14, 4, 28.085),
    ("P", 15, 3, 30.974),
    ("S", 16, 2, 32.06),
    ("Cl", 17, 1, 35.45),
    ("Br", 35, 1, 79.904),
    ("I", 53, 1, 126.904),
    ("Na", 11, 0, 22.99),
    ("K", 19, 0, 39.098),
    ("Li", 3, 0, 6.94),
    ("Mg", 12, 0, 24.305),
    ("*", 0, 0, 0.),
];
pub fn element(s: &str) -> Option<usize> {
    ELEMENTS.iter().position(|e| e.0 == s)
}
#[derive(Clone, PartialEq, Serialize, Deserialize, Debug)]
pub struct Atom {
    pub p: V,
    pub e: String,
    pub q: i32,
}
#[derive(Clone, PartialEq, Serialize, Deserialize, Debug)]
pub struct Bond(pub usize, pub usize, pub u8);
#[derive(Default, Clone, PartialEq, Serialize, Deserialize, Debug)]
pub struct Doc {
    pub atoms: Vec<Atom>,
    pub bonds: Vec<Bond>,
    pub notes: Vec<(V, String)>,
    pub arrows: Vec<(V, V)>,
}
pub fn segment(p: V, a: V, b: V) -> f32 {
    let d = b - a;
    (p - a - d * ((p - a).dot(d) / d.length_sq().max(0.001)).clamp(0., 1.)).length()
}
impl Doc {
    pub fn add(&mut self, p: V, e: &str) -> usize {
        self.atoms.push(Atom {
            p,
            e: e.into(),
            q: 0,
        });
        self.atoms.len() - 1
    }
    pub fn near(&self, p: V, r: f32) -> Option<usize> {
        self.atoms
            .iter()
            .enumerate()
            .map(|(i, a)| (i, (a.p - p).length()))
            .filter(|(_, d)| *d < r)
            .min_by(|a, b| a.1.total_cmp(&b.1))
            .map(|a| a.0)
    }
    pub fn vertex(&mut self, p: V) -> usize {
        self.near(p, 11.).unwrap_or_else(|| self.add(p, "C"))
    }
    pub fn edge(&self, p: V) -> Option<usize> {
        self.bonds
            .iter()
            .position(|b| segment(p, self.atoms[b.0].p, self.atoms[b.1].p) < 8.)
    }
    pub fn find(&self, a: usize, b: usize) -> Option<usize> {
        self.bonds
            .iter()
            .position(|x| (x.0 == a && x.1 == b) || (x.1 == a && x.0 == b))
    }
    pub fn link(&mut self, a: usize, b: usize, k: u8) {
        if a != b {
            if let Some(i) = self.find(a, b) {
                self.bonds[i] = Bond(a, b, k)
            } else {
                self.bonds.push(Bond(a, b, k))
            }
        }
    }
    pub fn remove(&mut self, mut ids: Vec<usize>) {
        ids.sort_unstable();
        ids.dedup();
        for i in ids.into_iter().rev() {
            self.atoms.remove(i);
            self.bonds.retain_mut(|b| {
                if b.0 == i || b.1 == i {
                    return false;
                }
                b.0 -= usize::from(b.0 > i);
                b.1 -= usize::from(b.1 > i);
                true
            })
        }
    }
    pub fn component(&self, start: usize) -> Vec<usize> {
        let mut out = vec![start];
        let mut i = 0;
        while i < out.len() {
            for b in &self.bonds {
                if b.0 == out[i] || b.1 == out[i] {
                    let j = b.0 + b.1 - out[i];
                    if !out.contains(&j) {
                        out.push(j)
                    }
                }
            }
            i += 1
        }
        out
    }
    pub fn extend(&self, p: V) -> V {
        let mut best = (0., V::ZERO);
        for angle in [
            -30., 30., -90., 90., 150., -150., 0., 60., 120., 180., 240., 300.,
        ] {
            let d = V::angled(f32::to_radians(angle)) * L;
            let score = self
                .atoms
                .iter()
                .filter(|a| (a.p - p).length() > 1.)
                .map(|a| (a.p - p - d).length().min(2. * L))
                .fold(2. * L, f32::min);
            if score > best.0 + 0.01 {
                best = (score, d)
            }
        }
        p + best.1
    }
    pub fn ring(&mut self, p: V, n: usize, aromatic: bool) {
        let half = std::f32::consts::PI / n as f32;
        let (center, rad) = if let Some(i) = self.near(p, 11.) {
            let a = self.atoms[i].p;
            let r = (self.extend(a) - a) / (2. * half.sin());
            (a + r, -r)
        } else if let Some(i) = self.edge(p) {
            let b = &self.bonds[i];
            let a = self.atoms[b.0].p;
            let d = self.atoms[b.1].p - a;
            let normal = d.rot90() / (2. * half.tan());
            let middle = a + d / 2.;
            let c = if (p - middle).dot(normal) >= 0. {
                middle + normal
            } else {
                middle - normal
            };
            (c, a - c)
        } else {
            (p, vec2(0., -L / (2. * half.sin())))
        };
        let ids: Vec<_> = (0..n)
            .map(|i| {
                self.vertex(
                    center + eframe::egui::emath::Rot2::from_angle(2. * half * i as f32) * rad,
                )
            })
            .collect();
        let shared = (0..n).find(|&i| self.find(ids[i], ids[(i + 1) % n]).is_some());
        let parity = shared.map_or(0, |i| {
            // Existing pi bonds already satisfy both junction atoms in a fused aromatic pair.
            if self
                .bonds
                .iter()
                .any(|b| b.2 == 2 && (b.0 == ids[i] || b.1 == ids[i]))
            {
                i % 2
            } else {
                1 - i % 2
            }
        });
        for i in 0..n {
            let (a, b) = (ids[i], ids[(i + 1) % n]);
            if self.find(a, b).is_none() {
                self.link(a, b, if aromatic && i % 2 == parity { 2 } else { 1 })
            }
        }
    }
    pub fn valences(&self) -> Vec<i32> {
        let mut v = vec![0; self.atoms.len()];
        for b in &self.bonds {
            let k = if b.2 > 3 { 1 } else { b.2 as i32 };
            v[b.0] += k;
            v[b.1] += k
        }
        v
    }
    pub fn hydrogens(&self, i: usize, v: i32) -> i32 {
        let a = &self.atoms[i];
        let e = a.e.as_str();
        if matches!(e, "*" | "Li" | "K" | "Na" | "Mg") {
            return 0;
        }
        let mut target = ELEMENTS[element(e).unwrap()].2
            + match e {
                "C" | "H" => -a.q.abs(),
                "B" => -a.q,
                _ => a.q,
            };
        if e == "S" && v > 2 {
            target = if v <= 4 { 4 } else { 6 }
        }
        if e == "P" && v > 3 {
            target = 5
        }
        target - v
    }
    pub fn summary(&self) -> (String, String) {
        let mut counts = BTreeMap::new();
        let mut mass = 0.;
        let mut bad = false;
        let mut charge = 0;
        for (i, v) in self.valences().into_iter().enumerate() {
            let a = &self.atoms[i];
            if a.e == "*" {
                return ("Attachment point".into(), "Mass unavailable".into());
            }
            let h = self.hydrogens(i, v);
            bad |= h < 0;
            charge += a.q;
            *counts.entry(a.e.as_str()).or_insert(0) += 1;
            *counts.entry("H").or_insert(0) += h.max(0);
            mass += ELEMENTS[element(&a.e).unwrap()].3 + h.max(0) as f64 * 1.008
        }
        let mut f = String::new();
        let mut keys: Vec<_> = counts.keys().copied().collect();
        if counts.contains_key("C") {
            keys.sort_by_key(|&s| match s {
                "C" => 0,
                "H" => 1,
                _ => 2,
            })
        }
        for s in keys {
            let n = counts[s];
            if n > 0 {
                f += s;
                if n > 1 {
                    f += &n.to_string()
                }
            }
        }
        if charge != 0 {
            f += &format!(" ({charge:+})")
        }
        (
            f,
            if bad {
                "Check valence".into()
            } else {
                format!("{mass:.3} g/mol")
            },
        )
    }
}
