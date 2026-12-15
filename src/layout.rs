use crate::{files::Result, model::*};
use emath::Vec2;
// Pair constraints for bond lengths and angles, with short-range repulsion.
// Relax only selected positions so the rest of the diagram stays anchored.
impl Doc {
    pub fn cleanup(&mut self, selection: &[usize]) -> Result<()> {
        let n = self.atoms.len();
        if n > 400 {
            return Err("Clean up supports up to 400 atoms".into());
        }
        let mut adj = vec![Vec::new(); n];
        let mut constraints = vec![];
        let mut linked = vec![false; n * n];
        for &Bond(i, j, k) in &self.bonds {
            adj[i].push((j, k));
            adj[j].push((i, k));
            constraints.push((i, j, L, 0.35));
            linked[i * n + j] = true;
            linked[j * n + i] = true
        }
        for (i, neighbors) in adj.iter().enumerate() {
            if neighbors.len() > 4 {
                continue;
            }
            let linear = neighbors.iter().any(|x| x.1 == 3)
                || neighbors.iter().filter(|x| x.1 == 2).count() == 2;
            let mut around = neighbors.clone();
            around.sort_by(|a, b| {
                (self.atoms[a.0].p - self.atoms[i].p)
                    .angle()
                    .total_cmp(&(self.atoms[b.0].p - self.atoms[i].p).angle())
            });
            for (k, &(a, _)) in around.iter().enumerate() {
                for (l, &(b, _)) in around[..k].iter().enumerate() {
                    if linked[a * n + b] {
                        continue;
                    }
                    let length = if linear {
                        2.
                    } else if around.len() == 4 {
                        if k - l == 2 {
                            2.
                        } else {
                            2f32.sqrt()
                        }
                    } else {
                        3f32.sqrt()
                    };
                    constraints.push((a, b, L * length, 0.09))
                }
            }
        }
        let active: Vec<_> = (0..n)
            .map(|i| selection.is_empty() || selection.contains(&i))
            .collect();
        let mut delta = vec![Vec2::ZERO; n];
        for step in 0..150 {
            delta.fill(Vec2::ZERO);
            let mut push = |i: usize, j: usize, target: f32, weight: f32| {
                let v = self.atoms[j].p - self.atoms[i].p;
                let dir = if v.length() < 0.001 {
                    Vec2::angled((i * 37 + j * 11) as f32)
                } else {
                    v.normalized()
                };
                let f = dir * (v.length() - target) * weight;
                delta[i] += f;
                delta[j] -= f
            };
            for &(i, j, target, w) in &constraints {
                push(i, j, target, w)
            }
            for i in 0..n {
                for j in 0..i {
                    if !linked[i * n + j]
                        && (self.atoms[i].p - self.atoms[j].p).length_sq() < (1.25 * L).powi(2)
                    {
                        push(i, j, 1.25 * L, 0.12)
                    }
                }
            }
            for i in 0..n {
                if active[i] {
                    let v = delta[i];
                    self.atoms[i].p +=
                        v * (0.7 - 0.4 * step as f32 / 150.) / (v.length() / 10.).max(1.)
                }
            }
        }
        Ok(())
    }
}
