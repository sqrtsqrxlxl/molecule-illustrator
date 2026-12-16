//! Structure ▸ 3D Clean Up (R5-4, Ctrl+Shift+D).
//!
//! A light-weight 2D → 3D embedder: the drawing is the starting geometry
//! (wedges and hashed wedges give their wide ends depth, a small fixed
//! jitter breaks the plane), then a few thousand steepest-descent steps of
//! a small force field place the atoms. Terms: bond lengths by order, bond
//! angles by hybridization (as 1–3 distances), planarity of sp2 centres,
//! the drawn cis/trans geometry of double bonds (1–4 distances), the drawn
//! configuration of wedged stereocentres (signed volumes) and a soft
//! non-bonded repulsion. A structure that already has depth is refined from
//! its current coordinates, so repeated runs improve the result.
//!
//! This is not a full distance-geometry embedder: very strained cages may
//! need a second run, and implicit hydrogens are not placed.
use crate::model::*;

type P3 = [f32; 3];

const MAX_ATOMS: usize = 500;
const STEPS: usize = 3000;
const STEP: f32 = 0.04;

fn sub(a: P3, b: P3) -> P3 {
    [a[0] - b[0], a[1] - b[1], a[2] - b[2]]
}
fn dot(a: P3, b: P3) -> f32 {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}
fn cross(a: P3, b: P3) -> P3 {
    [
        a[1] * b[2] - a[2] * b[1],
        a[2] * b[0] - a[0] * b[2],
        a[0] * b[1] - a[1] * b[0],
    ]
}
fn volume(c: P3, a: P3, b: P3, d: P3) -> f32 {
    dot(sub(a, c), cross(sub(b, c), sub(d, c)))
}

struct Field {
    /// (i, j, target distance, weight): bonds, 1–3 and 1–4 distances.
    dist: Vec<(usize, usize, f32, f32)>,
    /// sp2 centre with its three neighbours: volume → 0.
    planar: Vec<[usize; 4]>,
    /// Stereocentre, three neighbours and the sign of their volume.
    chiral: Vec<([usize; 4], f32)>,
    /// Pairs three or more bonds apart: repelled inside `REPEL`.
    far: Vec<(usize, usize)>,
}
const REPEL: f32 = 1.6;

/// Atoms the command acts on: whole structures touched by `ids`, or all.
fn scope(d: &Doc, ids: &[usize]) -> Vec<usize> {
    let mut out: Vec<usize> = if ids.is_empty() {
        (0..d.atoms.len()).collect()
    } else {
        ids.iter().flat_map(|&i| d.component(i)).collect()
    };
    out.sort_unstable();
    out.dedup();
    out
}

/// Places the structures holding `ids` (all when empty) in 3D. Returns the
/// number of atoms placed.
pub fn clean_up(d: &mut Doc, ids: &[usize]) -> Result<usize, String> {
    let set = scope(d, ids);
    let local: std::collections::HashMap<usize, usize> =
        set.iter().enumerate().map(|(k, &i)| (i, k)).collect();
    let bonds: Vec<(usize, usize, u8)> = d
        .bonds
        .iter()
        .filter_map(|b| Some((*local.get(&b.0)?, *local.get(&b.1)?, b.2)))
        .filter(|b| bond_order(b.2) > 0.)
        .collect();
    if bonds.is_empty() {
        return Err("3D Clean Up needs a structure with bonds".into());
    }
    // The force field is quadratic in the atoms of each structure and runs
    // on the UI thread: limit the whole run, not each structure, so a page
    // of many structures cannot freeze the window (R5 review).
    if set.len() > MAX_ATOMS {
        return Err(format!("3D Clean Up handles at most {MAX_ATOMS} atoms at a time; select fewer structures"));
    }
    let n = set.len();
    let mut adj = vec![vec![]; n];
    for &(a, b, k) in &bonds {
        adj[a].push((b, k));
        adj[b].push((a, k));
    }
    // Unit: the median drawn bond length.
    let mut lens: Vec<f32> = bonds
        .iter()
        .map(|&(a, b, _)| {
            let (p, q) = (&d.atoms[set[a]], &d.atoms[set[b]]);
            ((p.p - q.p).length_sq() + (p.z - q.z).powi(2)).sqrt()
        })
        .collect();
    lens.sort_by(f32::total_cmp);
    let unit = lens[lens.len() / 2].max(1.);
    // Starting geometry in units of one bond.
    let deep = set.iter().any(|&i| d.atoms[i].z != 0.);
    if !deep {
        lift(d, &set);
    }
    let mut x: Vec<P3> = set
        .iter()
        .enumerate()
        .map(|(k, &i)| {
            let a = &d.atoms[i];
            let jitter = if deep { 0. } else { 0.3 * (hash(k) - 0.5) };
            [a.p.x / unit, a.p.y / unit, a.z / unit + jitter]
        })
        .collect();
    let start = x.clone();
    let field = build(&start, &adj, &bonds, d, &set);
    for step in 0..STEPS {
        let mut g = vec![[0f32; 3]; n];
        gradient(&field, &x, &mut g);
        // Ease the repulsion in during the first steps.
        let s = STEP * if step < 200 { 0.5 } else { 1. };
        for (p, gi) in x.iter_mut().zip(&g) {
            let len = dot(*gi, *gi).sqrt();
            let k = if len * s > 0.2 { 0.2 / (len * s) } else { 1. };
            for c in 0..3 {
                p[c] -= gi[c] * s * k
            }
        }
    }
    // Keep each structure where it was drawn; centre the depth on 0.
    let mean = |v: &[P3]| {
        let mut m = [0.; 3];
        for p in v {
            for c in 0..3 {
                m[c] += p[c] / v.len() as f32
            }
        }
        m
    };
    let (m0, m1) = (mean(&start), mean(&x));
    for (k, &i) in set.iter().enumerate() {
        let p = x[k];
        let a = &mut d.atoms[i];
        a.p = emath::vec2(p[0] - m1[0] + m0[0], p[1] - m1[1] + m0[1]) * unit;
        let z = (p[2] - m1[2]) * unit;
        if !a.p.is_finite() || !z.is_finite() {
            return Err("3D Clean Up did not converge".into());
        }
        a.z = if z == 0. { 0. } else { z };
    }
    crate::perspective::fix_wedges(d, &set);
    Ok(n)
}

/// Fixed jitter in [0, 1) for atom `k`.
fn hash(k: usize) -> f32 {
    let v = (k as u64 + 1).wrapping_mul(0x9E37_79B9_7F4A_7C15) >> 40;
    (v % 1000) as f32 / 1000.
}

/// Wide ends of flat wedges toward the viewer, of hashed wedges away.
fn lift(d: &mut Doc, set: &[usize]) {
    for k in 0..d.bonds.len() {
        let Bond(a, b, kind) = d.bonds[k];
        if !set.contains(&a) || !set.contains(&b) {
            continue;
        }
        let dz = 0.6 * (d.atoms[b].p - d.atoms[a].p).length();
        match kind {
            4 | 15 | 16 => d.atoms[b].z = d.atoms[a].z - dz,
            5 => d.atoms[b].z = d.atoms[a].z + dz,
            _ => {}
        }
    }
}

fn build(x: &[P3], adj: &[Vec<(usize, u8)>], bonds: &[(usize, usize, u8)], d: &Doc, set: &[usize]) -> Field {
    let n = x.len();
    let len = |k: u8| match bond_order(k) {
        o if o >= 2.5 => 0.78,
        o if o >= 1.5 => 0.87,
        _ => 1.,
    };
    let mut f = Field {
        dist: vec![],
        planar: vec![],
        chiral: vec![],
        far: vec![],
    };
    for &(a, b, k) in bonds {
        f.dist.push((a, b, len(k), 2.))
    }
    for c in 0..n {
        let nb = &adj[c];
        // Multiple bonds: aromatic (1.5) and double make sp2, a triple bond
        // or two double bonds (allene) sp.
        let doubles = nb.iter().filter(|e| bond_order(e.1) >= 1.5).count();
        let true_doubles = nb.iter().filter(|e| (1.9..2.5).contains(&bond_order(e.1))).count();
        let triple = nb.iter().any(|e| bond_order(e.1) >= 2.5);
        let angle: f32 = match (nb.len(), triple || true_doubles >= 2, doubles >= 1) {
            (0..=2, true, _) => 180.,
            (0..=3, _, true) => 120.,
            (0..=4, _, _) => 109.47,
            _ => 90.,
        };
        let cos = angle.to_radians().cos();
        for i in 0..nb.len() {
            for j in i + 1..nb.len() {
                let (l1, l2) = (len(nb[i].1), len(nb[j].1));
                // Six or more neighbours: trans pairs sit at 180°.
                let target = (l1 * l1 + l2 * l2 - 2. * l1 * l2 * cos).sqrt();
                f.dist.push((nb[i].0, nb[j].0, target, 1.))
            }
        }
        if nb.len() == 3 && doubles >= 1 && !triple {
            f.planar.push([c, nb[0].0, nb[1].0, nb[2].0])
        }
        // Stereocentre: the narrow end of a wedge or hashed wedge.
        let wedged = d.bonds.iter().any(|b| {
            matches!(b.2, 4 | 5 | 15 | 16) && b.0 == set[c] && set.contains(&b.1)
        });
        if wedged && nb.len() >= 3 && doubles == 0 {
            let mut best = (0., [0; 4]);
            for i in 0..nb.len() {
                for j in i + 1..nb.len() {
                    for k in j + 1..nb.len() {
                        let q = [c, nb[i].0, nb[j].0, nb[k].0];
                        let v = volume(x[q[0]], x[q[1]], x[q[2]], x[q[3]]);
                        if v.abs() > f32::abs(best.0) {
                            best = (v, q)
                        }
                    }
                }
            }
            if best.0.abs() > 1e-3 {
                f.chiral.push((best.1, best.0.signum()))
            }
        }
    }
    // Drawn cis/trans geometry across double bonds.
    for &(a, b, k) in bonds {
        if bond_order(k) < 1.5 || bond_order(k) >= 2.5 {
            continue;
        }
        for &(p, _) in adj[a].iter().filter(|e| e.0 != b) {
            for &(q, _) in adj[b].iter().filter(|e| e.0 != a) {
                if p != q {
                    let v = sub(x[p], x[q]);
                    f.dist.push((p, q, dot(v, v).sqrt(), 0.5));
                    // p, a, b and q in one plane (planar torsion).
                    f.planar.push([a, p, b, q])
                }
            }
        }
    }
    // Topological distances (BFS to depth 2) for the repulsion list.
    let mut comp = vec![usize::MAX; n];
    for s in 0..n {
        if comp[s] != usize::MAX {
            continue;
        }
        let mut stack = vec![s];
        comp[s] = s;
        while let Some(i) = stack.pop() {
            for &(j, _) in &adj[i] {
                if comp[j] == usize::MAX {
                    comp[j] = s;
                    stack.push(j)
                }
            }
        }
    }
    for i in 0..n {
        let mut near = vec![i];
        for &(j, _) in &adj[i] {
            near.push(j);
            near.extend(adj[j].iter().map(|e| e.0));
        }
        for j in i + 1..n {
            if !near.contains(&j) && comp[i] == comp[j] {
                f.far.push((i, j))
            }
        }
    }
    f
}

fn gradient(f: &Field, x: &[P3], g: &mut [P3]) {
    let mut push = |i: usize, v: P3, k: f32| {
        for c in 0..3 {
            g[i][c] += v[c] * k
        }
    };
    for &(i, j, r0, w) in &f.dist {
        let v = sub(x[i], x[j]);
        let r = dot(v, v).sqrt().max(1e-4);
        let k = 2. * w * (r - r0) / r;
        push(i, v, k);
        push(j, v, -k);
    }
    for &(i, j) in &f.far {
        let v = sub(x[i], x[j]);
        let r = dot(v, v).sqrt().max(1e-4);
        if r < REPEL {
            let k = 2. * 0.5 * (r - REPEL) / r;
            push(i, v, k);
            push(j, v, -k);
        }
    }
    let mut vol = |q: [usize; 4], k: f32| {
        let (c, a, b, d) = (x[q[0]], x[q[1]], x[q[2]], x[q[3]]);
        let (u, v, w) = (sub(a, c), sub(b, c), sub(d, c));
        let (ga, gb, gd) = (cross(v, w), cross(w, u), cross(u, v));
        push(q[1], ga, k);
        push(q[2], gb, k);
        push(q[3], gd, k);
        let gc = [
            -(ga[0] + gb[0] + gd[0]),
            -(ga[1] + gb[1] + gd[1]),
            -(ga[2] + gb[2] + gd[2]),
        ];
        push(q[0], gc, k);
    };
    for &q in &f.planar {
        let v = volume(x[q[0]], x[q[1]], x[q[2]], x[q[3]]);
        vol(q, 2. * v);
    }
    for &(q, s) in &f.chiral {
        let v = volume(x[q[0]], x[q[1]], x[q[2]], x[q[3]]);
        let short = 0.4 - s * v;
        if short > 0. {
            vol(q, -2. * 2. * short * s);
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn dist(d: &Doc, a: usize, b: usize) -> f32 {
        let (p, q) = (&d.atoms[a], &d.atoms[b]);
        ((p.p - q.p).length_sq() + (p.z - q.z).powi(2)).sqrt()
    }

    #[test]
    fn cyclohexane_becomes_a_puckered_ring_with_even_bonds() {
        let mut d = Doc::default();
        d.ring(emath::Vec2::ZERO, 6, false);
        let unit = dist(&d, d.bonds[0].0, d.bonds[0].1);
        assert_eq!(clean_up(&mut d, &[]).unwrap(), 6);
        assert!(crate::perspective::has_depth(&d));
        for b in &d.bonds {
            let r = dist(&d, b.0, b.1) / unit;
            assert!((r - 1.).abs() < 0.05, "bond {r}");
        }
        // Puckered: the ring atoms leave the mean plane.
        let zs: Vec<f32> = d.atoms.iter().map(|a| a.z / unit).collect();
        let spread = zs.iter().cloned().fold(f32::MIN, f32::max) - zs.iter().cloned().fold(f32::MAX, f32::min);
        assert!(spread > 0.2, "flat ring {zs:?}");
        // C–C–C angles close to tetrahedral.
        for c in 0..6 {
            let nb: Vec<usize> = d.bonds.iter().filter_map(|b| if b.0 == c { Some(b.1) } else if b.1 == c { Some(b.0) } else { None }).collect();
            let r13 = dist(&d, nb[0], nb[1]) / unit;
            assert!((r13 - 1.633).abs() < 0.12, "1-3 {r13}");
        }
    }

    #[test]
    fn benzene_stays_flat_and_wedge_keeps_its_side() {
        let mut d = Doc::from_smiles("c1ccccc1").unwrap();
        clean_up(&mut d, &[]).unwrap();
        // Planar (the plane may tilt a little): every atom on the plane of
        // the first three, within 2 % of a bond.
        let x: Vec<P3> = d.atoms.iter().map(|a| [a.p.x, a.p.y, a.z]).collect();
        let unit = dist(&d, d.bonds[0].0, d.bonds[0].1);
        let n = cross(sub(x[1], x[0]), sub(x[2], x[0]));
        let n = [n[0] / dot(n, n).sqrt(), n[1] / dot(n, n).sqrt(), n[2] / dot(n, n).sqrt()];
        for p in &x {
            let off = dot(sub(*p, x[0]), n).abs() / unit;
            assert!(off < 0.02, "benzene not planar: {off}");
        }
        // A wedged methyl ends in front of its centre, a hashed one behind.
        let mut d = Doc::default();
        let c = d.add(emath::vec2(0., 0.), "C");
        let a = d.add(emath::vec2(-41.6, 24.), "C");
        let b = d.add(emath::vec2(41.6, 24.), "O");
        let w = d.add(emath::vec2(0., -48.), "C");
        let h = d.add(emath::vec2(20., -40.), "N");
        d.link(c, a, 1);
        d.link(c, b, 1);
        d.link(c, w, 4);
        d.link(c, h, 5);
        clean_up(&mut d, &[]).unwrap();
        assert!(d.atoms[w].z < d.atoms[c].z && d.atoms[h].z > d.atoms[c].z);
        assert_eq!((d.bonds[2].2, d.bonds[3].2), (4, 5));
    }

    #[test]
    fn refuses_without_bonds() {
        let mut d = Doc::default();
        d.add(emath::vec2(0., 0.), "C");
        assert!(clean_up(&mut d, &[]).is_err());
    }
}
