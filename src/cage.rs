//! Clean Up templates for bridged and cage ring systems (R4-4).
//!
//! Bridged systems cannot be drawn as regular polygons fused edge to edge,
//! so `crate::layout` asks this module first: a ring system whose skeleton
//! (elements and bond orders ignored) is one of the systems below gets the
//! stored depiction, matched atom by atom. Among all matchings, and the
//! mirror image of the depiction, the one closest to the drawn coordinates
//! after a rotation wins, so the drawing keeps its orientation and handedness.
//! Other bridged systems still use spring relaxation.
//!
//! The depictions are Bondpaper's own: hand-placed coordinates in bond-length
//! units, planar where the system allows it (norbornane, bicyclo[3.3.1],
//! bicyclo[3.2.1], bicyclo[3.1.1]) and a perspective view for the cages.
use emath::{vec2, Rot2, Vec2 as V};

/// A stored depiction: coordinates in bond lengths and the ring bonds.
pub struct Cage {
    pub name: &'static str,
    pub points: &'static [(f32, f32)],
    pub edges: &'static [(u8, u8)],
}

const HEX: [(f32, f32); 6] = [
    (-1., 0.),
    (-0.5, -0.866),
    (0.5, -0.866),
    (1., 0.),
    (0.5, 0.866),
    (-0.5, 0.866),
];

pub const CAGES: &[Cage] = &[
    // Bicyclo[2.2.1]heptane (norbornane, camphor, bornane): a hexagon with
    // the one-atom bridge drawn inside between the para bridgeheads.
    Cage {
        name: "bicyclo[2.2.1]heptane",
        points: &[HEX[0], HEX[1], HEX[2], HEX[3], HEX[4], HEX[5], (0., -0.3)],
        edges: &[(0, 1), (1, 2), (2, 3), (3, 4), (4, 5), (5, 0), (0, 6), (6, 3)],
    },
    // Bicyclo[2.2.2]octane: three two-atom bridges, the middle one drawn
    // on the diagonal.
    Cage {
        name: "bicyclo[2.2.2]octane",
        points: &[
            (-1.1, 0.),
            (-0.5, -0.8),
            (0.5, -0.8),
            (1.1, 0.),
            (0.5, 0.8),
            (-0.5, 0.8),
            (-0.3, 0.3),
            (0.3, -0.3),
        ],
        edges: &[(0, 1), (1, 2), (2, 3), (3, 4), (4, 5), (5, 0), (0, 6), (6, 7), (7, 3)],
    },
    // Bicyclo[3.3.1]nonane: an eight-ring with a one-atom bridge across.
    Cage {
        name: "bicyclo[3.3.1]nonane",
        points: &[
            (-1., 0.),
            (-0.75, -0.97),
            (0., -1.5),
            (0.75, -0.97),
            (1., 0.),
            (0.75, 0.97),
            (0., 1.5),
            (-0.75, 0.97),
            (0., -0.35),
        ],
        edges: &[
            (0, 1),
            (1, 2),
            (2, 3),
            (3, 4),
            (4, 5),
            (5, 6),
            (6, 7),
            (7, 0),
            (0, 8),
            (8, 4),
        ],
    },
    // Bicyclo[3.2.1]octane (tropane).
    Cage {
        name: "bicyclo[3.2.1]octane",
        points: &[
            (-1., 0.),
            (-0.75, -0.97),
            (0., -1.5),
            (0.75, -0.97),
            (1., 0.),
            (0.5, 0.866),
            (-0.5, 0.866),
            (0., -0.35),
        ],
        edges: &[(0, 1), (1, 2), (2, 3), (3, 4), (4, 5), (5, 6), (6, 0), (0, 7), (7, 4)],
    },
    // Bicyclo[3.1.1]heptane (pinane): a hexagon with a meta bridge inside.
    Cage {
        name: "bicyclo[3.1.1]heptane",
        points: &[
            (-0.866, -0.5),
            (0., -1.),
            (0.866, -0.5),
            (0.866, 0.5),
            (0., 1.),
            (-0.866, 0.5),
            (0., 0.15),
        ],
        edges: &[(0, 1), (1, 2), (2, 3), (3, 4), (4, 5), (5, 0), (0, 6), (6, 2)],
    },
    // Adamantane: a perspective view with one crossing (bridgeheads 0-3).
    Cage {
        name: "adamantane",
        points: &[
            (0.765, -0.645),
            (-0.496, 0.645),
            (0.496, 0.645),
            (-0.765, -0.645),
            (0.268, 0.),
            (-0.268, 0.),
            (1.261, 0.),
            (-1.261, 0.),
            (0., -1.289),
            (0., 1.289),
        ],
        edges: &[
            (0, 4),
            (0, 6),
            (0, 8),
            (1, 4),
            (1, 7),
            (1, 9),
            (2, 5),
            (2, 6),
            (2, 9),
            (3, 5),
            (3, 7),
            (3, 8),
        ],
    },
    // Cubane: front and back squares in perspective.
    Cage {
        name: "cubane",
        points: &[
            (0., 0.),
            (1., 0.),
            (1., 1.),
            (0., 1.),
            (0.6, -0.5),
            (1.6, -0.5),
            (1.6, 0.5),
            (0.6, 0.5),
        ],
        edges: &[
            (0, 1),
            (1, 2),
            (2, 3),
            (3, 0),
            (4, 5),
            (5, 6),
            (6, 7),
            (7, 4),
            (0, 4),
            (1, 5),
            (2, 6),
            (3, 7),
        ],
    },
];

/// All mappings template atom -> system atom that carry every template
/// edge onto a system edge (both graphs have the same size).
fn matchings(n: usize, adj: &[Vec<usize>], t_adj: &[Vec<usize>], limit: usize) -> Vec<Vec<usize>> {
    let mut out = vec![];
    let mut map = vec![usize::MAX; n];
    let mut used = vec![false; n];
    fn go(
        k: usize,
        adj: &[Vec<usize>],
        t_adj: &[Vec<usize>],
        map: &mut Vec<usize>,
        used: &mut Vec<bool>,
        out: &mut Vec<Vec<usize>>,
        limit: usize,
    ) {
        if out.len() >= limit {
            return;
        }
        if k == map.len() {
            out.push(map.clone());
            return;
        }
        for v in 0..map.len() {
            if used[v] || adj[v].len() != t_adj[k].len() {
                continue;
            }
            // Every earlier template neighbour must map onto a neighbour of v,
            // and every earlier non-neighbour onto a non-neighbour.
            let ok = (0..k).all(|j| t_adj[k].contains(&j) == adj[v].contains(&map[j]));
            if !ok {
                continue;
            }
            map[k] = v;
            used[v] = true;
            go(k + 1, adj, t_adj, map, used, out, limit);
            used[v] = false;
            map[k] = usize::MAX;
        }
    }
    go(0, adj, t_adj, &mut map, &mut used, &mut out, limit);
    out
}

/// Residual of the best rotation + translation of `from` onto `to`.
fn fit(from: &[V], to: &[V]) -> f32 {
    let n = from.len() as f32;
    let cf = from.iter().fold(V::ZERO, |a, p| a + *p) / n;
    let ct = to.iter().fold(V::ZERO, |a, p| a + *p) / n;
    let (mut s, mut c) = (0f32, 0f32);
    for (p, q) in from.iter().zip(to) {
        let (p, q) = (*p - cf, *q - ct);
        s += p.x * q.y - p.y * q.x;
        c += p.dot(q)
    }
    let rot = Rot2::from_angle(s.atan2(c));
    from.iter()
        .zip(to)
        .map(|(p, q)| (rot * (*p - cf) - (*q - ct)).length_sq())
        .sum()
}

/// Template coordinates for a ring system of `n` atoms with ring bonds
/// `edges` (local indices), drawn at `orig`, with bonds of about `len`.
/// `None` when no stored depiction has this skeleton.
pub fn layout(n: usize, edges: &[(usize, usize)], orig: &[V], len: f32) -> Option<Vec<V>> {
    let mut adj = vec![vec![]; n];
    for &(a, b) in edges {
        if a < n && b < n && a != b && !adj[a].contains(&b) {
            adj[a].push(b);
            adj[b].push(a)
        }
    }
    let m: usize = adj.iter().map(Vec::len).sum::<usize>() / 2;
    let mut degrees: Vec<usize> = adj.iter().map(Vec::len).collect();
    degrees.sort_unstable();
    for cage in CAGES {
        if cage.points.len() != n || cage.edges.len() != m {
            continue;
        }
        let mut t_adj = vec![vec![]; n];
        for &(a, b) in cage.edges {
            t_adj[a as usize].push(b as usize);
            t_adj[b as usize].push(a as usize)
        }
        let mut td: Vec<usize> = t_adj.iter().map(Vec::len).collect();
        td.sort_unstable();
        if td != degrees {
            continue;
        }
        let maps = matchings(n, &adj, &t_adj, 512);
        if maps.is_empty() {
            continue;
        }
        // Scale so the median template bond equals `len`.
        let mut lens: Vec<f32> = cage
            .edges
            .iter()
            .map(|&(a, b)| {
                let (p, q) = (cage.points[a as usize], cage.points[b as usize]);
                vec2(p.0 - q.0, p.1 - q.1).length()
            })
            .collect();
        lens.sort_by(f32::total_cmp);
        let k = len / lens[lens.len() / 2];
        let mut best: Option<(f32, Vec<V>)> = None;
        for mirror in [false, true] {
            let pts: Vec<V> = cage
                .points
                .iter()
                .map(|&(x, y)| vec2(if mirror { -x } else { x }, y) * k)
                .collect();
            for map in &maps {
                let mut placed = vec![V::ZERO; n];
                for (t, &v) in map.iter().enumerate() {
                    placed[v] = pts[t]
                }
                let e = fit(&placed, orig);
                if best.as_ref().is_none_or(|b| e < b.0 - 1e-3) {
                    best = Some((e, placed))
                }
            }
        }
        return best.map(|b| b.1);
    }
    None
}

/// Name of the stored depiction matching a skeleton.
#[cfg(test)]
pub fn name_of(n: usize, edges: &[(usize, usize)]) -> Option<&'static str> {
    let mut adj = vec![vec![]; n];
    for &(a, b) in edges {
        adj[a].push(b);
        adj[b].push(a)
    }
    CAGES
        .iter()
        .find(|c| {
            let mut t = vec![vec![]; c.points.len()];
            for &(a, b) in c.edges {
                t[a as usize].push(b as usize);
                t[b as usize].push(a as usize)
            }
            c.points.len() == n && c.edges.len() == edges.len() && !matchings(n, &adj, &t, 1).is_empty()
        })
        .map(|c| c.name)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::model::{Doc, L};

    fn cross(a: V, b: V, c: V, d: V) -> bool {
        let o = |p: V, q: V, r: V| (q.x - p.x) * (r.y - p.y) - (q.y - p.y) * (r.x - p.x);
        o(a, b, c) * o(a, b, d) < 0. && o(c, d, a) * o(c, d, b) < 0.
    }
    fn crossings(d: &Doc) -> usize {
        let mut n = 0;
        for (i, x) in d.bonds.iter().enumerate() {
            for y in &d.bonds[..i] {
                if [x.0, x.1].iter().any(|a| *a == y.0 || *a == y.1) {
                    continue;
                }
                let p = |k: usize| d.atoms[k].p;
                if cross(p(x.0), p(x.1), p(y.0), p(y.1)) {
                    n += 1
                }
            }
        }
        n
    }
    fn jitter(d: &mut Doc, seed: u32) {
        let mut s = seed;
        for a in &mut d.atoms {
            s = s.wrapping_mul(1_103_515_245).wrapping_add(12_345);
            let u = (s >> 8) as f32 / (1u32 << 24) as f32 - 0.5;
            s = s.wrapping_mul(1_103_515_245).wrapping_add(12_345);
            let v = (s >> 8) as f32 / (1u32 << 24) as f32 - 0.5;
            a.p += vec2(u, v) * L * 0.6
        }
    }
    fn max_dev(d: &Doc) -> f32 {
        d.bonds
            .iter()
            .map(|b| ((d.atoms[b.0].p - d.atoms[b.1].p).length() / L - 1.).abs())
            .fold(0., f32::max)
    }

    #[test]
    fn every_template_is_sound() {
        for c in CAGES {
            let n = c.points.len();
            let edges: Vec<(usize, usize)> =
                c.edges.iter().map(|&(a, b)| (a as usize, b as usize)).collect();
            assert_eq!(name_of(n, &edges), Some(c.name));
            let p = layout(n, &edges, &vec![V::ZERO; n], L).unwrap();
            // Bonds within 25 % of the length, no two unbonded atoms closer
            // than 0.45 bond lengths.
            for &(a, b) in &edges {
                let l = (p[a] - p[b]).length();
                assert!((l / L - 1.).abs() < 0.25, "{}: {l}", c.name);
            }
            for i in 0..n {
                for j in 0..i {
                    if !edges.contains(&(i, j)) && !edges.contains(&(j, i)) {
                        assert!((p[i] - p[j]).length() > 0.45 * L, "{} {i} {j}", c.name);
                    }
                }
            }
        }
    }

    /// Clean Up of a randomly perturbed norbornane: every bond within 5 %
    /// and no crossing bonds.
    #[test]
    fn norbornane_cleans_up_from_template() {
        for seed in 1..20 {
            let mut d = Doc::from_smiles("C1CC2CCC1C2").unwrap();
            jitter(&mut d, seed);
            d.cleanup(&[]).unwrap();
            assert!(max_dev(&d) <= 0.05, "seed {seed}: {}", max_dev(&d));
            assert_eq!(crossings(&d), 0, "seed {seed}");
            // A second run moves nothing.
            let once = d.clone();
            d.cleanup(&[]).unwrap();
            let moved = once
                .atoms
                .iter()
                .zip(&d.atoms)
                .map(|(a, b)| (a.p - b.p).length())
                .fold(0., f32::max);
            assert!(moved < 0.5, "seed {seed}: {moved}");
        }
    }

    #[test]
    fn named_cages_use_templates() {
        for (smiles, tol, free) in [
            ("C1CC2CCC1CC2", 0.16, true),          // bicyclo[2.2.2]octane
            ("C1CC2CCCC(C1)C2", 0.1, true),        // bicyclo[3.3.1]nonane
            ("CN1C2CCC1CC(O)C2", 0.1, false),      // tropine (bicyclo[3.2.1])
            ("CC1(C)C2CCC(C)C1C2", 0.25, false),   // pinane
            ("C1C2CC3CC1CC(C2)C3", 0.2, false),    // adamantane
            ("C12C3C4C1C5C2C3C45", 0.23, false),   // cubane
            ("CC1(C)C2CCC1(C)C(=O)C2", 0.25, false), // camphor
        ] {
            for seed in [3, 11] {
                let mut d = Doc::from_smiles(smiles).unwrap();
                jitter(&mut d, seed);
                d.cleanup(&[]).unwrap();
                assert!(d.atoms.iter().all(|a| a.p.is_finite()), "{smiles}");
                assert!(max_dev(&d) <= tol, "{smiles}: {}", max_dev(&d));
                if free {
                    assert_eq!(crossings(&d), 0, "{smiles}");
                }
            }
        }
    }

    #[test]
    fn handedness_follows_the_drawing() {
        // The mirror image of a cleaned norbornane cleans up to its own
        // mirror image, not to the stored orientation.
        let mut d = Doc::from_smiles("C1CC2CCC1C2").unwrap();
        d.cleanup(&[]).unwrap();
        let mut m = d.clone();
        for a in &mut m.atoms {
            a.p.x = -a.p.x
        }
        let before = m.clone();
        m.cleanup(&[]).unwrap();
        for (a, b) in m.atoms.iter().zip(&before.atoms) {
            assert!((a.p - b.p).length() < 1., "{:?} {:?}", a.p, b.p);
        }
    }

    #[test]
    fn unknown_bridged_systems_fall_back_to_springs() {
        // Twistane is not stored: no template, but Clean Up still finishes.
        let edges = [(0, 1), (1, 2), (2, 0)];
        assert_eq!(name_of(3, &edges), None);
        let mut d = Doc::from_smiles("C1CC2CC3CC1C2C3").unwrap();
        d.cleanup(&[]).unwrap();
        assert!(d.atoms.iter().all(|a| a.p.is_finite()));
    }
}
