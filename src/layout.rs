//! Clean Up Structure (Ctrl+Shift+K).
//!
//! A fully selected molecule (or every molecule when nothing is selected) is
//! rebuilt from its graph: ring systems become regular polygons fused edge
//! to edge, chains zig-zag at 120°, quaternary centres form a cross, and
//! triple bonds and cumulated double bonds stay linear. Every atom keeps the
//! cyclic order of its neighbours and every chain keeps its turning side, so
//! wedges stay on their side and R/S and E/Z do not change. The new layout is
//! then rotated onto the drawing (rotation only, never a mirror image) and
//! turned to the nearest 15° bond grid, so a second run moves nothing.
//!
//! Bridged and cage ring systems with a stored depiction (norbornane,
//! bicyclo[2.2.2], [3.3.1], [3.2.1], [3.1.1], adamantane, cubane) are drawn
//! from that template (`crate::cage`). Partly selected molecules, and other
//! bridged ring systems that cannot be laid out as fused polygons, are
//! relaxed with length and angle springs instead;
//! only the selected atoms move. Repulsion uses a sparse neighbour grid, so
//! the cost grows linearly with the drawing.
use crate::{files::Result, model::*};
use emath::{Rot2, Vec2 as V};
use std::collections::HashMap;
use std::f32::consts::{PI, TAU};

/// Bonds that do not take part in the geometry (dotted hydrogen bonds).
fn skeletal(kind: u8) -> bool {
    kind != 17
}
fn cross(a: V, b: V) -> f32 {
    a.x * b.y - a.y * b.x
}
/// Angle wrapped into [0, 2π).
fn positive(a: f32) -> f32 {
    a.rem_euclid(TAU)
}
/// Angle wrapped into (-π, π].
fn wrap(a: f32) -> f32 {
    let a = positive(a);
    if a > PI {
        a - TAU
    } else {
        a
    }
}
fn shoelace(points: &[V]) -> f32 {
    (0..points.len())
        .map(|i| cross(points[i], points[(i + 1) % points.len()]))
        .sum()
}

/// Atoms of a ring system and its ring bonds (indices within the system).
type Members = (Vec<usize>, Vec<(usize, usize)>);

/// Connectivity of one molecule in local indices.
struct Graph {
    /// Global atom index of each local atom.
    atoms: Vec<usize>,
    /// (neighbour, local edge id).
    adj: Vec<Vec<(usize, usize)>>,
    /// (a, b, bond kind).
    edges: Vec<(usize, usize, u8)>,
}
impl Graph {
    fn new(d: &Doc, atoms: &[usize]) -> Self {
        let mut local = HashMap::new();
        for (k, &i) in atoms.iter().enumerate() {
            local.insert(i, k);
        }
        let mut adj = vec![vec![]; atoms.len()];
        let mut edges = vec![];
        for b in &d.bonds {
            if !skeletal(b.2) || b.0 == b.1 {
                continue;
            }
            if let (Some(&x), Some(&y)) = (local.get(&b.0), local.get(&b.1)) {
                adj[x].push((y, edges.len()));
                adj[y].push((x, edges.len()));
                edges.push((x, y, b.2));
            }
        }
        Self {
            atoms: atoms.to_vec(),
            adj,
            edges,
        }
    }
    /// Bridges (edges in no cycle), by an iterative Tarjan search.
    fn bridges(&self) -> Vec<bool> {
        let n = self.adj.len();
        let mut bridge = vec![false; self.edges.len()];
        let mut disc = vec![usize::MAX; n];
        let mut low = vec![0; n];
        let mut timer = 0;
        for s in 0..n {
            if disc[s] != usize::MAX {
                continue;
            }
            disc[s] = timer;
            low[s] = timer;
            timer += 1;
            let mut stack = vec![(s, usize::MAX, 0usize)];
            while let Some(top) = stack.last_mut() {
                let (v, parent_edge) = (top.0, top.1);
                if top.2 < self.adj[v].len() {
                    let (w, e) = self.adj[v][top.2];
                    top.2 += 1;
                    if e == parent_edge {
                        continue;
                    }
                    if disc[w] == usize::MAX {
                        disc[w] = timer;
                        low[w] = timer;
                        timer += 1;
                        stack.push((w, e, 0))
                    } else {
                        low[v] = low[v].min(disc[w])
                    }
                } else {
                    stack.pop();
                    if let Some(&(p, _, _)) = stack.last() {
                        low[p] = low[p].min(low[v]);
                        if low[v] > disc[p] {
                            bridge[parent_edge] = true
                        }
                    }
                }
            }
        }
        bridge
    }
    /// Ring systems (atoms joined by ring bonds) and a smallest set of
    /// smallest rings for each, as cycles of local atom indices. `None` when
    /// a system's cycle basis could not be completed.
    fn ring_systems(&self) -> Vec<Option<Vec<Vec<usize>>>> {
        let bridge = self.bridges();
        let n = self.adj.len();
        let ring_edge = |e: usize| !bridge[e];
        let mut system = vec![usize::MAX; n];
        let mut out = vec![];
        for s in 0..n {
            if system[s] != usize::MAX || !self.adj[s].iter().any(|x| ring_edge(x.1)) {
                continue;
            }
            let id = out.len();
            let mut atoms = vec![s];
            system[s] = id;
            let mut k = 0;
            while k < atoms.len() {
                for &(w, e) in &self.adj[atoms[k]] {
                    if ring_edge(e) && system[w] == usize::MAX {
                        system[w] = id;
                        atoms.push(w)
                    }
                }
                k += 1
            }
            let edges: Vec<usize> = (0..self.edges.len())
                .filter(|&e| ring_edge(e) && system[self.edges[e].0] == id)
                .collect();
            out.push(self.sssr(&atoms, &edges, &system, id));
        }
        out
    }
    fn sssr(
        &self,
        atoms: &[usize],
        edges: &[usize],
        system: &[usize],
        id: usize,
    ) -> Option<Vec<Vec<usize>>> {
        let need = edges.len() + 1 - atoms.len();
        let slot: HashMap<usize, usize> = edges.iter().enumerate().map(|(k, &e)| (e, k)).collect();
        let words = edges.len().div_ceil(64);
        let mut candidates: Vec<(Vec<usize>, Vec<u64>)> = vec![];
        for &e in edges {
            let (u, v, _) = self.edges[e];
            // Shortest path u -> v that avoids e, inside the ring system.
            let mut prev: HashMap<usize, (usize, usize)> = HashMap::new();
            let mut queue = std::collections::VecDeque::from([u]);
            prev.insert(u, (u, usize::MAX));
            while let Some(x) = queue.pop_front() {
                if x == v {
                    break;
                }
                for &(w, f) in &self.adj[x] {
                    if f == e || !slot.contains_key(&f) || system[w] != id || prev.contains_key(&w)
                    {
                        continue;
                    }
                    prev.insert(w, (x, f));
                    queue.push_back(w)
                }
            }
            if !prev.contains_key(&v) {
                continue;
            }
            let mut cycle = vec![v];
            let mut bits = vec![0u64; words];
            let set = |bits: &mut Vec<u64>, f: usize| {
                let k = slot[&f];
                bits[k / 64] |= 1 << (k % 64)
            };
            set(&mut bits, e);
            let mut x = v;
            while x != u {
                let (p, f) = prev[&x];
                set(&mut bits, f);
                x = p;
                cycle.push(x)
            }
            cycle.reverse();
            if !candidates.iter().any(|c| c.1 == bits) {
                candidates.push((cycle, bits))
            }
        }
        candidates.sort_by_key(|c| c.0.len());
        // Greedy selection of independent cycles over GF(2).
        let mut basis: Vec<(usize, Vec<u64>)> = vec![];
        let mut rings = vec![];
        for (cycle, bits) in candidates {
            if rings.len() == need {
                break;
            }
            let mut v = bits.clone();
            for (pivot, row) in &basis {
                if v[pivot / 64] >> (pivot % 64) & 1 == 1 {
                    for (a, b) in v.iter_mut().zip(row) {
                        *a ^= b
                    }
                }
            }
            if let Some(pivot) = (0..edges.len()).find(|&k| v[k / 64] >> (k % 64) & 1 == 1) {
                for (_, row) in basis.iter_mut() {
                    if row[pivot / 64] >> (pivot % 64) & 1 == 1 {
                        for (a, b) in row.iter_mut().zip(&v) {
                            *a ^= b
                        }
                    }
                }
                basis.push((pivot, v));
                rings.push(cycle)
            }
        }
        (rings.len() == need).then_some(rings)
    }
    /// Atoms of each ring system, in the order of [`Graph::ring_systems`],
    /// and the ring bonds among them (local indices within the system).
    fn system_members(&self) -> Vec<Members> {
        let bridge = self.bridges();
        let n = self.adj.len();
        let mut system = vec![usize::MAX; n];
        let mut out = vec![];
        for s in 0..n {
            if system[s] != usize::MAX || !self.adj[s].iter().any(|x| !bridge[x.1]) {
                continue;
            }
            let id = out.len();
            let mut atoms = vec![s];
            system[s] = id;
            let mut k = 0;
            while k < atoms.len() {
                for &(w, e) in &self.adj[atoms[k]] {
                    if !bridge[e] && system[w] == usize::MAX {
                        system[w] = id;
                        atoms.push(w)
                    }
                }
                k += 1
            }
            let local: HashMap<usize, usize> = atoms.iter().enumerate().map(|(k, &i)| (i, k)).collect();
            let edges = (0..self.edges.len())
                .filter(|&e| !bridge[e] && system[self.edges[e].0] == id)
                .map(|e| (local[&self.edges[e].0], local[&self.edges[e].1]))
                .collect();
            out.push((atoms, edges))
        }
        out
    }
    fn linear(&self, i: usize) -> bool {
        let orders: Vec<f32> = self.adj[i]
            .iter()
            .map(|x| bond_order(self.edges[x.1].2))
            .collect();
        orders.len() == 2 && (orders.iter().any(|&o| o >= 3.) || orders.iter().all(|&o| o == 2.))
    }
}

/// Regular-polygon layout of one ring system, in its own frame. Rings are
/// added one at a time across a shared bond (fusion) or a shared atom
/// (spiro). `None` for bridged systems.
fn ring_layout(g: &Graph, rings: &[Vec<usize>], orig: &[V], len: f32) -> Option<HashMap<usize, V>> {
    let mut pos: HashMap<usize, V> = HashMap::new();
    let mut centers: Vec<(usize, V)> = vec![];
    let mut done = vec![false; rings.len()];
    let shared = |a: usize, b: usize| rings[b].iter().filter(|x| rings[a].contains(x)).count();
    // Start with the most fused ring, larger first on ties.
    let first = (0..rings.len()).max_by_key(|&r| {
        let fused = (0..rings.len())
            .filter(|&o| o != r && shared(r, o) > 0)
            .count();
        (fused, rings[r].len(), usize::MAX - r)
    })?;
    let polygon = |ring: &[usize], center: V, start: f32, step: f32, at: usize| -> Vec<V> {
        let s = ring.len();
        let r = len / (2. * (PI / s as f32).sin());
        (0..s)
            .map(|j| center + V::angled(start + step * (j as f32 - at as f32)) * r)
            .collect()
    };
    let winding = |ring: &[usize]| {
        let pts: Vec<V> = ring.iter().map(|&i| orig[i]).collect();
        if shoelace(&pts) < 0. {
            -1.
        } else {
            1.
        }
    };
    {
        let ring = &rings[first];
        let step = TAU / ring.len() as f32 * winding(ring);
        let pts = polygon(ring, V::ZERO, -PI / 2., step, 0);
        for (k, &i) in ring.iter().enumerate() {
            pos.insert(i, pts[k]);
        }
        centers.push((first, V::ZERO));
        done[first] = true;
    }
    while let Some(r) = (0..rings.len()).filter(|&r| !done[r]).max_by_key(|&r| {
        (
            rings[r].iter().filter(|i| pos.contains_key(i)).count(),
            usize::MAX - r,
        )
    }) {
        done[r] = true;
        let ring = &rings[r];
        let s = ring.len();
        let placed: Vec<bool> = ring.iter().map(|i| pos.contains_key(i)).collect();
        let count = placed.iter().filter(|&&x| x).count();
        let apothem = len / (2. * (PI / s as f32).tan());
        let radius = len / (2. * (PI / s as f32).sin());
        let fits = |pts: &[V]| -> f32 {
            ring.iter()
                .zip(pts)
                .filter_map(|(i, p)| pos.get(i).map(|q| (*q - *p).length()))
                .fold(0., f32::max)
        };
        let pts = match count {
            0 => return None,
            1 => {
                // Spiro: the new ring points away from the atom's placed bonds.
                let at = placed.iter().position(|&x| x)?;
                let a = pos[&ring[at]];
                let mut away = V::ZERO;
                for &(w, _) in &g.adj[ring[at]] {
                    if let Some(&p) = pos.get(&w) {
                        away -= (p - a).normalized()
                    }
                }
                let away = if away.length() < 1e-3 {
                    V::X
                } else {
                    away.normalized()
                };
                let center = a + away * radius;
                let start = (a - center).angle();
                let step = TAU / s as f32 * winding(ring);
                polygon(ring, center, start, step, at)
            }
            _ if count == s => {
                // Already closed by its neighbours; it must be consistent.
                let pts: Vec<V> = ring.iter().map(|i| pos[i]).collect();
                let ok =
                    (0..s).all(|k| ((pts[k] - pts[(k + 1) % s]).length() - len).abs() < 0.1 * len);
                if !ok {
                    return None;
                }
                continue;
            }
            _ => {
                // The placed atoms must form one contiguous arc.
                let starts = (0..s)
                    .filter(|&k| placed[k] && !placed[(k + s - 1) % s])
                    .count();
                if starts != 1 {
                    return None;
                }
                let k = (0..s).find(|&k| placed[k] && placed[(k + 1) % s])?;
                let (ia, ib) = (k, (k + 1) % s);
                let (a, b) = (pos[&ring[ia]], pos[&ring[ib]]);
                let mid = (a + b) * 0.5;
                let normal = (b - a).normalized().rot90();
                let others: Vec<V> = centers
                    .iter()
                    .filter(|(o, _)| rings[*o].contains(&ring[ia]) || rings[*o].contains(&ring[ib]))
                    .map(|c| c.1)
                    .collect();
                let mut best: Option<(f32, f32, Vec<V>)> = None;
                for side in [1., -1.] {
                    let center = mid + normal * side * apothem;
                    let ta = (a - center).angle();
                    let step = wrap((b - center).angle() - ta);
                    let pts = polygon(ring, center, ta, step, ia);
                    let error = fits(&pts);
                    let clearance: f32 = others.iter().map(|o| (*o - center).length()).sum();
                    let better = match &best {
                        None => true,
                        Some((e, c, _)) => {
                            error < e - 0.05 * len
                                || (error - e).abs() <= 0.05 * len && clearance > *c
                        }
                    };
                    if better {
                        best = Some((error, clearance, pts))
                    }
                }
                let (error, _, pts) = best?;
                // Two rings of one size sharing a longer path fit each
                // other exactly on top of one another (R20-1).
                let c = pts.iter().fold(V::ZERO, |a, p| a + *p) / s as f32;
                let on_top = count > 2 && centers.iter().any(|o| (o.1 - c).length() < 0.3 * len);
                if error > 0.15 * len || on_top {
                    // A macrocycle sharing a longer path with the rings
                    // placed (a head-to-tail ring with a disulfide bridge):
                    // its other atoms go on an arc outside (R20-1).
                    let pts = (s >= 8).then(|| crate::expansion_layout::outer_arc(ring, &placed, &pos, len)).flatten()?;
                    let center = pts.iter().fold(V::ZERO, |a, p| a + *p) / s as f32;
                    for (k, &i) in ring.iter().enumerate() {
                        pos.entry(i).or_insert(pts[k]);
                    }
                    centers.push((r, center));
                    continue;
                }
                pts
            }
        };
        let center = pts.iter().fold(V::ZERO, |a, p| a + *p) / s as f32;
        for (k, &i) in ring.iter().enumerate() {
            pos.entry(i).or_insert(pts[k]);
        }
        centers.push((r, center));
    }
    Some(pos)
}

/// Ideal coordinates for one molecule, in an arbitrary frame with the
/// drawing's orientation (never mirrored). `None` when a small ring system
/// is bridged. A bridged system with a ring of eight or more atoms and no
/// template is laid out from as many of its rings as fit as fused polygons (largest first),
/// the rest closing with stretched bonds that the caller relaxes (R20-1:
/// a head-to-tail ring with a disulfide bridge). The flag says whether a
/// system was reduced.
fn build(g: &Graph, orig: &[V], len: f32) -> Option<(Vec<V>, bool)> {
    let n = g.atoms.len();
    let mut reduced = false;
    let systems = g.ring_systems();
    let all_rings: Vec<&Vec<usize>> = systems.iter().flatten().flatten().collect();
    let mut layouts = vec![];
    let mut member = vec![usize::MAX; n];
    let members = g.system_members();
    for (s, rings) in systems.iter().enumerate() {
        // Bridged systems with a stored depiction use it (R4-4,
        // crate::cage); the rest are fused polygons, or springs when
        // neither fits.
        let (atoms, edges) = members.get(s)?;
        let drawn: Vec<V> = atoms.iter().map(|&i| orig[i]).collect();
        let layout = match crate::cage::layout(atoms.len(), edges, &drawn, len) {
            Some(pts) => atoms.iter().copied().zip(pts).collect(),
            None => match ring_layout(g, rings.as_ref()?, orig, len) {
                Some(l) => l,
                // Only macrocyclic systems; small bridged ones relax from
                // the drawing as before.
                None if rings.as_ref()?.iter().any(|r| r.len() >= 8) => {
                    reduced = true;
                    crate::expansion_layout::fused_subset(rings.as_ref()?, &|r: &[Vec<usize>]| ring_layout(g, r, orig, len))?
                }
                None => return None,
            },
        };
        for &i in layout.keys() {
            member[i] = s
        }
        layouts.push(layout)
    }
    let mut pos: Vec<Option<V>> = vec![None; n];
    let mut turn = vec![0f32; n];
    let mut queue = std::collections::VecDeque::new();
    let mut placed_system = vec![false; layouts.len()];
    // Start from the largest ring system, else from a chain end.
    if let Some(s) = (0..layouts.len()).max_by_key(|&s| (layouts[s].len(), usize::MAX - s)) {
        let mut ids: Vec<_> = layouts[s].keys().copied().collect();
        ids.sort_unstable();
        for i in ids {
            pos[i] = Some(layouts[s][&i]);
            queue.push_back(i)
        }
        placed_system[s] = true;
    } else {
        let start = (0..n).find(|&i| g.adj[i].len() <= 1).unwrap_or(0);
        pos[start] = Some(V::ZERO);
        queue.push_back(start)
    }
    while let Some(a) = queue.pop_front() {
        let pa = pos[a]?;
        let placed: Vec<usize> = g.adj[a]
            .iter()
            .map(|x| x.0)
            .filter(|&w| pos[w].is_some())
            .collect();
        let mut free: Vec<usize> = g.adj[a]
            .iter()
            .map(|x| x.0)
            .filter(|&w| pos[w].is_none())
            .collect();
        if free.is_empty() {
            continue;
        }
        let mut dirs: Vec<f32> = vec![];
        if placed.len() == 1 && free.len() == 1 {
            let p = placed[0];
            let u = free[0];
            let incoming = (pa - pos[p]?).angle();
            let d = if g.linear(a) {
                incoming
            } else {
                let before = orig[a] - orig[p];
                let after = orig[u] - orig[a];
                let sine = cross(before, after) / (before.length() * after.length()).max(1e-6);
                // Double bonds keep their drawn side (E/Z); plain chains
                // zig-zag, which keeps them extended.
                let double = |x: usize, y: usize| {
                    g.adj[x]
                        .iter()
                        .any(|e| e.0 == y && bond_order(g.edges[e.1].2) == 2.)
                };
                // A double bond keeps any side it is drawn on, however
                // flat (R20-1: a diene drawn nearly straight came out
                // turned over).
                let forced = double(p, a) || double(a, u);
                let drawn = (sine.abs() > if forced { 1e-3 } else { 0.1 }).then_some(sine.signum());
                let side = match drawn {
                    Some(s) if forced || turn[p] == 0. => s,
                    _ if turn[p] != 0. => -turn[p],
                    _ => 1.,
                };
                turn[a] = side;
                incoming + side * PI / 3.
            };
            dirs.push(d)
        } else {
            let mut around: Vec<(f32, usize)> = placed
                .iter()
                .map(|&w| (positive((pos[w].unwrap() - pa).angle()), w))
                .collect();
            around.sort_by(|x, y| x.0.total_cmp(&y.0));
            let (start, gap, reference) = if around.is_empty() {
                (0., TAU, None)
            } else {
                // The widest gap that is not inside a ring (an angular
                // methyl at a ring fusion points away from both rings).
                let mut best = (0., 0., around[0].1);
                let mut best_inside = true;
                for k in 0..around.len() {
                    let (next, other) = if k + 1 < around.len() {
                        (around[k + 1].0, around[k + 1].1)
                    } else {
                        (around[0].0 + TAU, around[0].1)
                    };
                    let gap = next - around[k].0;
                    let x = around[k].1;
                    let inside = around.len() > 1
                        && all_rings
                            .iter()
                            .any(|r| r.contains(&a) && r.contains(&x) && r.contains(&other));
                    if (best_inside && !inside) || (inside == best_inside && gap > best.1 + 1e-4) {
                        best = (around[k].0, gap, x);
                        best_inside = inside
                    }
                }
                (best.0, best.1, Some(best.2))
            };
            // Keep the drawn cyclic order of the new neighbours.
            let base = reference.map_or(0., |r| (orig[r] - orig[a]).angle());
            free.sort_by(|&x, &y| {
                let ax = positive((orig[x] - orig[a]).angle() - base);
                let ay = positive((orig[y] - orig[a]).angle() - base);
                ax.total_cmp(&ay).then(x.cmp(&y))
            });
            let k = free.len() as f32;
            let full = around.is_empty();
            for j in 0..free.len() {
                let t = if full {
                    // An isolated start atom: spread evenly from the first bond.
                    base + TAU * j as f32 / k
                } else {
                    start + gap * (j as f32 + 1.) / (k + 1.)
                };
                dirs.push(t)
            }
            if full && free.len() == 1 {
                dirs[0] = (orig[free[0]] - orig[a]).angle()
            }
        }
        for (&u, &d) in free.iter().zip(&dirs) {
            if pos[u].is_some() {
                continue;
            }
            let target = pa + V::angled(d) * len;
            if member[u] != usize::MAX && !placed_system[member[u]] {
                // Attach a whole ring system by its exterior direction.
                let s = member[u];
                placed_system[s] = true;
                let layout = &layouts[s];
                let lu = layout[&u];
                let mut inward = V::ZERO;
                for &(w, _) in &g.adj[u] {
                    if let Some(p) = layout.get(&w) {
                        inward += (*p - lu).normalized()
                    }
                }
                let exterior = if inward.length() < 1e-3 {
                    V::X
                } else {
                    -inward.normalized()
                };
                let rot = Rot2::from_angle((pa - target).angle() - exterior.angle());
                let mut ids: Vec<_> = layout.keys().copied().collect();
                ids.sort_unstable();
                for i in ids {
                    pos[i] = Some(target + rot * (layout[&i] - lu));
                    queue.push_back(i)
                }
            } else {
                pos[u] = Some(target);
                queue.push_back(u)
            }
        }
    }
    pos.into_iter().collect::<Option<Vec<V>>>().map(|p| (p, reduced))
}

/// Rotation (never reflection) and translation that best map `from` onto
/// `to`, then turned so the bonds sit on the nearest 15° grid.
fn align(from: &[V], to: &[V], bonds: &[(usize, usize)]) -> Vec<V> {
    let n = from.len() as f32;
    let cf = from.iter().fold(V::ZERO, |a, p| a + *p) / n;
    let ct = to.iter().fold(V::ZERO, |a, p| a + *p) / n;
    let (mut s, mut c) = (0f32, 0f32);
    for (p, q) in from.iter().zip(to) {
        let (p, q) = (*p - cf, *q - ct);
        s += cross(p, q);
        c += p.dot(q)
    }
    let theta = if s.abs() + c.abs() < 1e-6 {
        0.
    } else {
        s.atan2(c)
    };
    // Snap: circular mean of bond directions on a 15° period.
    let grid = TAU / 24.;
    let (mut gs, mut gc) = (0f32, 0f32);
    for &(a, b) in bonds {
        let phi = (from[b] - from[a]).angle() + theta;
        let x = phi * (TAU / grid);
        gs += x.sin();
        gc += x.cos()
    }
    let snap = if gs.abs() + gc.abs() < 1e-4 {
        0.
    } else {
        -gs.atan2(gc) * grid / TAU
    };
    let rot = Rot2::from_angle(theta + snap);
    from.iter().map(|p| ct + rot * (*p - cf)).collect()
}

/// Sparse grid of atom positions for short-range neighbour queries.
pub struct Grid {
    cell: f32,
    map: HashMap<(i32, i32), Vec<usize>>,
}
impl Grid {
    pub fn new(points: impl Iterator<Item = (usize, V)>, cell: f32) -> Self {
        let mut map: HashMap<(i32, i32), Vec<usize>> = HashMap::new();
        for (i, p) in points {
            map.entry(Self::key(p, cell)).or_default().push(i)
        }
        Self { cell, map }
    }
    fn key(p: V, cell: f32) -> (i32, i32) {
        ((p.x / cell).floor() as i32, (p.y / cell).floor() as i32)
    }
    /// Indices in the 3×3 cells around `p` (a superset of those within one cell).
    pub fn around(&self, p: V) -> impl Iterator<Item = usize> + '_ {
        let (x, y) = Self::key(p, self.cell);
        (-1..=1)
            .flat_map(move |dx| (-1..=1).map(move |dy| (x + dx, y + dy)))
            .filter_map(|k| self.map.get(&k))
            .flatten()
            .copied()
    }
}

/// [`Grid`] as one array of cells over the bounding box (the relaxation of
/// a 2000-atom expanded strand rebuilt a hash map every step). Same cells,
/// same order of atoms within a cell. `None` when the box is far larger
/// than the atom count or a position is not finite.
struct FlatGrid {
    cell: f32,
    x0: i32,
    y0: i32,
    w: i32,
    h: i32,
    start: Vec<u32>,
    ids: Vec<u32>,
}
impl FlatGrid {
    fn new(pos: &[V], cell: f32) -> Option<Self> {
        if !(cell.is_finite() && cell > 0.) || pos.is_empty() {
            return None;
        }
        let mut keys = Vec::with_capacity(pos.len());
        let (mut x0, mut y0, mut x1, mut y1) = (i32::MAX, i32::MAX, i32::MIN, i32::MIN);
        for q in pos {
            let (fx, fy) = ((q.x / cell).floor(), (q.y / cell).floor());
            if !(fx.abs() < 1e6 && fy.abs() < 1e6) {
                return None;
            }
            let (x, y) = (fx as i32, fy as i32);
            x0 = x0.min(x);
            y0 = y0.min(y);
            x1 = x1.max(x);
            y1 = y1.max(y);
            keys.push((x, y));
        }
        let (w, h) = (x1 - x0 + 1, y1 - y0 + 1);
        if (w as i64) * (h as i64) > 16 * pos.len() as i64 + 64 {
            return None;
        }
        let cells = (w * h) as usize;
        let mut start = vec![0u32; cells + 1];
        let id = |(x, y): (i32, i32)| ((y - y0) * w + (x - x0)) as usize;
        for &k in &keys {
            start[id(k) + 1] += 1;
        }
        for c in 0..cells {
            start[c + 1] += start[c];
        }
        let mut fill = start.clone();
        let mut ids = vec![0u32; pos.len()];
        for (i, &k) in keys.iter().enumerate() {
            let c = id(k);
            ids[fill[c] as usize] = i as u32;
            fill[c] += 1;
        }
        Some(Self { cell, x0, y0, w, h, start, ids })
    }
    /// The indices in cell (`x`, `y`) (by [`Grid::key`]), in order.
    fn cell_ids(&self, x: i32, y: i32) -> &[u32] {
        let (cx, cy) = (x - self.x0, y - self.y0);
        if cx < 0 || cy < 0 || cx >= self.w || cy >= self.h {
            return &[];
        }
        let c = (cy * self.w + cx) as usize;
        &self.ids[self.start[c] as usize..self.start[c + 1] as usize]
    }
}

/// Length and angle springs with short-range repulsion. Only `active` atoms
/// move; rings get their regular interior angle.
fn relax(d: &mut Doc, g: &Graph, active: &[bool], len: f32, steps: usize) {
    let n = g.atoms.len();
    let rings: Vec<Vec<usize>> = g.ring_systems().into_iter().flatten().flatten().collect();
    let mut springs: Vec<(usize, usize, f32, f32)> = vec![];
    for &(a, b, _) in &g.edges {
        springs.push((a, b, len, 0.35))
    }
    let p = |d: &Doc, i: usize| d.atoms[g.atoms[i]].p;
    for i in 0..n {
        let deg = g.adj[i].len();
        if deg < 2 {
            continue;
        }
        let mut around: Vec<usize> = g.adj[i].iter().map(|x| x.0).collect();
        around.sort_by(|&x, &y| {
            (p(d, x) - p(d, i))
                .angle()
                .total_cmp(&(p(d, y) - p(d, i)).angle())
        });
        let ring_angle = |x: usize, y: usize| {
            rings
                .iter()
                .filter(|r| r.contains(&i) && r.contains(&x) && r.contains(&y))
                .map(|r| PI * (r.len() as f32 - 2.) / r.len() as f32)
                .reduce(f32::max)
        };
        let pairs: Vec<(usize, usize)> = if deg == 2 {
            vec![(around[0], around[1])]
        } else {
            (0..deg)
                .map(|k| (around[k], around[(k + 1) % deg]))
                .collect()
        };
        let fixed: Vec<Option<f32>> = pairs.iter().map(|&(x, y)| ring_angle(x, y)).collect();
        let used: f32 = fixed.iter().flatten().sum();
        let open = fixed.iter().filter(|f| f.is_none()).count();
        for (&(x, y), f) in pairs.iter().zip(&fixed) {
            let theta = match f {
                Some(t) => *t,
                None if deg == 2 => {
                    if g.linear(i) {
                        PI
                    } else {
                        TAU / 3.
                    }
                }
                None => ((TAU - used) / open.max(1) as f32).min(PI),
            };
            springs.push((x, y, 2. * len * (theta / 2.).sin(), 0.1))
        }
    }
    let reach = 1.25 * len;
    let mut delta = vec![V::ZERO; n];
    let mut pos: Vec<V> = vec![V::ZERO; n];
    for step in 0..steps {
        delta.fill(V::ZERO);
        for (k, q) in pos.iter_mut().enumerate() {
            *q = p(d, k);
        }
        let push = |pos: &[V], delta: &mut Vec<V>, i: usize, j: usize, target: f32, w: f32| {
            let v = pos[j] - pos[i];
            // One length per spring (R23-0: `hypot` three times was most
            // of a step on a 2000-atom strand); the same values as
            // `normalized`, which divides by the same length.
            let l = v.length();
            let dir = if l < 0.001 { V::angled((i * 37 + j * 11) as f32) } else { v / l };
            let f = dir * (l - target) * w;
            delta[i] += f;
            delta[j] -= f
        };
        for &(i, j, target, w) in &springs {
            push(&pos, &mut delta, i, j, target, w)
        }
        let r2 = reach * reach;
        if let Some(flat) = FlatGrid::new(&pos, reach) {
            for i in 0..n {
                let pi = pos[i];
                let (x, y) = Grid::key(pi, flat.cell);
                for dx in -1..=1 {
                    for dy in -1..=1 {
                        for &j in flat.cell_ids(x + dx, y + dy) {
                            let j = j as usize;
                            if j < i && (pi - pos[j]).length_sq() < r2 && !g.adj[i].iter().any(|&(k, _)| k == j) {
                                push(&pos, &mut delta, i, j, reach, 0.12)
                            }
                        }
                    }
                }
            }
        } else {
            let grid = Grid::new(pos.iter().copied().enumerate(), reach);
            for i in 0..n {
                for j in grid.around(pos[i]) {
                    if j < i && (pos[i] - pos[j]).length_sq() < r2 && !g.adj[i].iter().any(|&(k, _)| k == j) {
                        push(&pos, &mut delta, i, j, reach, 0.12)
                    }
                }
            }
        }
        let scale = 0.7 - 0.4 * step as f32 / steps as f32;
        for i in 0..n {
            if active[i] {
                let v = delta[i];
                d.atoms[g.atoms[i]].p += v * scale / (v.length() / 10.).max(1.)
            }
        }
    }
    // Finally project the bonds onto the fixed length.
    for _ in 0..30 {
        for &(a, b, _) in &g.edges {
            let (ma, mb) = match (active[a], active[b]) {
                (true, true) => (0.5, 0.5),
                (true, false) => (1., 0.),
                (false, true) => (0., 1.),
                _ => continue,
            };
            let v = p(d, b) - p(d, a);
            let l = v.length();
            if l < 1e-3 {
                continue;
            }
            let fix = v / l * (l - len);
            d.atoms[g.atoms[a]].p += fix * ma;
            d.atoms[g.atoms[b]].p -= fix * mb
        }
    }
}

impl Doc {
    /// Clean Up Structure. With an empty selection every molecule is cleaned.
    pub fn cleanup(&mut self, selection: &[usize]) -> Result<()> {
        let wedged = self.bonds.iter().any(|b| matches!(b.2, 4 | 5 | 15 | 16));
        let before = if wedged { self.stereo().centres } else { vec![] };
        let r = self.cleanup_layout(selection);
        // A ring drawn as a zig-zag closed by a long bond cannot keep every
        // atom's cyclic order as a polygon, so a wedged centre on it could
        // come out inverted (verify-19: cyclo(Gly-D-Ala) became L). Such a
        // centre gets its wedges turned over.
        if !before.is_empty() {
            let after = self.stereo().centres;
            for &(i, c) in &before {
                let Some(c) = c else { continue };
                if after.iter().any(|&(j, x)| j == i && x.is_some_and(|x| x != c)) {
                    for b in self.bonds.iter_mut().filter(|b| b.0 == i) {
                        b.2 = match b.2 {
                            4 | 15 | 16 => 5,
                            5 => 4,
                            k => k,
                        }
                    }
                }
            }
        }
        r
    }
    pub(crate) fn cleanup_layout(&mut self, selection: &[usize]) -> Result<()> {
        let len = if self.bond_length() > 1. {
            self.bond_length()
        } else {
            L
        };
        let selected: Vec<bool> = if selection.is_empty() {
            vec![true; self.atoms.len()]
        } else {
            let mut s = vec![false; self.atoms.len()];
            for &i in selection {
                if i < s.len() {
                    s[i] = true
                }
            }
            s
        };
        // Attachment nodes and their atoms stay where they are (WP-H).
        let frozen = crate::attach::frozen(self);
        for ids in self.skeleton_groups() {
            if ids.len() < 2 || !ids.iter().any(|&i| selected[i] && !frozen[i]) {
                continue;
            }
            let g = Graph::new(self, &ids);
            let orig: Vec<V> = ids.iter().map(|&i| self.atoms[i].p).collect();
            let whole = ids.iter().all(|&i| selected[i] && !frozen[i]);
            if whole {
                if let Some((ideal, reduced)) = build(&g, &orig, len) {
                    let bonds: Vec<(usize, usize)> = g.edges.iter().map(|e| (e.0, e.1)).collect();
                    let placed = align(&ideal, &orig, &bonds);
                    for (k, &i) in ids.iter().enumerate() {
                        self.atoms[i].p = placed[k]
                    }
                    // A bridged system laid out from part of its rings is
                    // relaxed from there (R20-1); the springs keep the
                    // stereo of the new layout (`layout_stereo`), and
                    // `cleanup` turns over what the layout inverted.
                    let steps = if reduced { 300 } else { 60 };
                    if reduced || crowded(&placed, &g, len) {
                        let all = vec![true; ids.len()];
                        crate::layout_stereo::relax_keeping_stereo(self, &ids, &all, &mut |d: &mut Doc, active: &[bool]| relax(d, &g, active, len, steps))
                    }
                    continue;
                }
            }
            let active: Vec<bool> = ids.iter().map(|&i| selected[i] && !frozen[i]).collect();
            crate::layout_stereo::relax_keeping_stereo(self, &ids, &active, &mut |d: &mut Doc, active: &[bool]| relax(d, &g, active, len, 150))
        }
        Ok(())
    }
    /// Spring relaxation of the molecule made of `ids` (every atom moves),
    /// keeping its stereo arrangement (`layout_stereo`); R20-1 uses it on
    /// an expanded molecule whose layout still has atoms on one another.
    pub(crate) fn relax_molecule(&mut self, ids: &[usize], steps: usize) {
        let len = if self.bond_length() > 1. { self.bond_length() } else { L };
        let g = Graph::new(self, ids);
        let all = vec![true; ids.len()];
        crate::layout_stereo::relax_keeping_stereo(self, ids, &all, &mut |d: &mut Doc, active: &[bool]| relax(d, &g, active, len, steps))
    }
    /// Molecules joined by skeletal bonds (hydrogen bonds do not join).
    fn skeleton_groups(&self) -> Vec<Vec<usize>> {
        let n = self.atoms.len();
        let mut adj = vec![vec![]; n];
        for b in &self.bonds {
            if skeletal(b.2) && b.0 < n && b.1 < n {
                adj[b.0].push(b.1);
                adj[b.1].push(b.0)
            }
        }
        let mut seen = vec![false; n];
        let mut out = vec![];
        for s in 0..n {
            if seen[s] {
                continue;
            }
            seen[s] = true;
            let mut ids = vec![s];
            let mut k = 0;
            while k < ids.len() {
                for &j in &adj[ids[k]] {
                    if !seen[j] {
                        seen[j] = true;
                        ids.push(j)
                    }
                }
                k += 1
            }
            ids.sort_unstable();
            out.push(ids)
        }
        out
    }
}

/// True when two unbonded atoms of the new layout nearly coincide.
fn crowded(p: &[V], g: &Graph, len: f32) -> bool {
    let r = 0.4 * len;
    let grid = Grid::new(p.iter().copied().enumerate(), len);
    (0..p.len()).any(|i| {
        grid.around(p[i])
            .any(|j| j < i && (p[i] - p[j]).length() < r && !g.adj[i].iter().any(|x| x.0 == j))
    })
}

#[cfg(test)]
mod tests {
    use super::*;
    use emath::vec2;

    fn angle_at(d: &Doc, i: usize, a: usize, b: usize) -> f32 {
        let u = d.atoms[a].p - d.atoms[i].p;
        let v = d.atoms[b].p - d.atoms[i].p;
        (u.dot(v) / (u.length() * v.length()))
            .clamp(-1., 1.)
            .acos()
            .to_degrees()
    }
    fn neighbours(d: &Doc, i: usize) -> Vec<usize> {
        d.bonds
            .iter()
            .filter(|b| b.0 == i || b.1 == i)
            .map(|b| b.0 + b.1 - i)
            .collect()
    }
    fn assert_ideal_bonds(d: &Doc) {
        for b in &d.bonds {
            let l = (d.atoms[b.0].p - d.atoms[b.1].p).length();
            assert!((l - L).abs() <= 0.01 * L, "bond {b:?} has length {l}");
        }
    }
    fn distorted_cyclohexane() -> Doc {
        let mut d = Doc::default();
        let pts = [
            vec2(0., 0.),
            vec2(55., -8.),
            vec2(80., 35.),
            vec2(52., 90.),
            vec2(-6., 75.),
            vec2(-30., 30.),
        ];
        for p in pts {
            d.add(p, "C");
        }
        for i in 0..6 {
            d.link(i, (i + 1) % 6, 1);
        }
        d
    }
    fn max_move(a: &Doc, b: &Doc) -> f32 {
        a.atoms
            .iter()
            .zip(&b.atoms)
            .map(|(x, y)| (x.p - y.p).length())
            .fold(0., f32::max)
    }

    #[test]
    fn distorted_cyclohexane_becomes_regular() {
        let mut d = distorted_cyclohexane();
        d.cleanup(&[]).unwrap();
        assert_ideal_bonds(&d);
        for i in 0..6 {
            let a = angle_at(&d, i, (i + 5) % 6, (i + 1) % 6);
            assert!((a - 120.).abs() <= 1., "angle {a} at {i}");
        }
        // Bonds lie on the 15° grid.
        for b in &d.bonds {
            let t = (d.atoms[b.1].p - d.atoms[b.0].p).angle().to_degrees();
            let off = (t / 15. - (t / 15.).round()).abs() * 15.;
            assert!(off < 0.1, "{t}");
        }
    }

    #[test]
    fn second_run_moves_nothing() {
        let mut samples = vec![distorted_cyclohexane()];
        let mut chain = Doc::default();
        for (k, p) in [
            (0., 0.),
            (40., -30.),
            (95., -10.),
            (130., -50.),
            (170., 5.),
            (220., -20.),
        ]
        .iter()
        .enumerate()
        {
            chain.add(vec2(p.0, p.1), if k == 3 { "O" } else { "C" });
        }
        for i in 0..5 {
            chain.link(i, i + 1, if i == 1 { 2 } else { 1 });
        }
        let extra = chain.add(vec2(60., -80.), "C");
        chain.link(2, extra, 1);
        samples.push(chain);
        let mut naph = Doc::from_smiles("c1ccc2ccccc2c1CC(C)(C)C#N").unwrap();
        for (k, a) in naph.atoms.iter_mut().enumerate() {
            a.p += vec2((k as f32 * 7.3).sin() * 9., (k as f32 * 3.1).cos() * 9.)
        }
        samples.push(naph);
        for mut d in samples {
            d.cleanup(&[]).unwrap();
            assert_ideal_bonds(&d);
            let once = d.clone();
            d.cleanup(&[]).unwrap();
            assert!(max_move(&once, &d) <= 0.5, "moved {}", max_move(&once, &d));
        }
    }

    #[test]
    fn stereo_is_preserved() {
        // (R)-butan-2-ol style centre with a wedge, drawn roughly.
        let mut d = Doc::default();
        let c = d.add(vec2(0., 0.), "C");
        let me = d.add(vec2(-50., 20.), "C");
        let et = d.add(vec2(45., 25.), "C");
        let et2 = d.add(vec2(95., 0.), "C");
        let o = d.add(vec2(5., -55.), "O");
        let h = d.add(vec2(-25., -40.), "F");
        d.link(c, me, 1);
        d.link(c, et, 1);
        d.link(et, et2, 1);
        d.link(c, o, 1);
        d.bonds.push(Bond(c, h, 4));
        let before = d.stereo();
        assert!(before.centres.iter().any(|x| x.0 == c && x.1.is_some()));
        d.cleanup(&[]).unwrap();
        assert_eq!(d.stereo(), before);
        assert_ideal_bonds(&d);
        // Quaternary centre: a cross with 90° between neighbours.
        let around = neighbours(&d, c);
        for &x in &around {
            let min = around
                .iter()
                .filter(|&&y| y != x)
                .map(|&y| angle_at(&d, c, x, y))
                .fold(360., f32::min);
            assert!((min - 90.).abs() < 1., "{min}");
        }
        // E/Z of a drawn alkene survives as well.
        let mut e = Doc::from_smiles("CC=CC").unwrap();
        e.atoms[0].p += vec2(5., 12.);
        let ez = e.stereo();
        assert_eq!(ez.bonds.len(), 1);
        e.cleanup(&[]).unwrap();
        assert_eq!(e.stereo(), ez);
    }

    #[test]
    fn linear_and_fused_geometry() {
        let mut d = Doc::from_smiles("CC#CC").unwrap();
        d.cleanup(&[]).unwrap();
        assert!((angle_at(&d, 1, 0, 2) - 180.).abs() < 0.5);
        assert!((angle_at(&d, 2, 1, 3) - 180.).abs() < 0.5);
        // Indane: a hexagon fused to a pentagon, both regular.
        let mut d = Doc::from_smiles("c1ccc2CCCc2c1").unwrap();
        d.cleanup(&[]).unwrap();
        assert_ideal_bonds(&d);
        // Spiro[4.5]decane keeps both rings regular.
        let mut d = Doc::from_smiles("C1CCC2(CC1)CCCC2").unwrap();
        d.cleanup(&[]).unwrap();
        assert_ideal_bonds(&d);
        // Norbornane is bridged: relaxed instead, bonds near the target.
        let mut d = Doc::from_smiles("C1CC2CCC1C2").unwrap();
        d.cleanup(&[]).unwrap();
        for b in &d.bonds {
            let l = (d.atoms[b.0].p - d.atoms[b.1].p).length();
            assert!((l - L).abs() < 0.2 * L, "{l}");
        }
    }

    #[test]
    fn partial_selection_moves_only_selected_and_keeps_rings() {
        let mut d = distorted_cyclohexane();
        let tail = d.add(vec2(140., 60.), "C");
        d.link(2, tail, 1);
        let before = d.clone();
        d.cleanup(&[tail]).unwrap();
        for i in 0..6 {
            assert_eq!(d.atoms[i].p, before.atoms[i].p);
        }
        let l = (d.atoms[tail].p - d.atoms[2].p).length();
        assert!((l - L).abs() < 0.01 * L, "{l}");
    }

    /// 200 ms target in release builds (debug builds are far slower).
    const LIMIT_MS: u128 = if cfg!(debug_assertions) { 3000 } else { 200 };

    #[test]
    fn rings_examples_and_awkward_shapes() {
        for s in [
            "c1ccc2cc3ccccc3cc2c1",              // anthracene
            "c1cc2ccc3cccc4ccc(c1)c2c34",        // pyrene (perimeter fusion)
            "CC12CCC3C(CCC4CC(O)CCC34C)C1CCC2O", // steroid skeleton
            "C1C2CC3CC1CC(C2)C3",                // adamantane (bridged)
            "C12C3C4C1C5C2C3C45",                // cubane
            "C1CCCCCCCCCCC1",                    // macrocycle
            "CC(C)(C)C(C)(C)C(C)(C)C",           // crowded quaternary chain
            "C=C=C=C",                           // cumulene
        ] {
            let mut d = Doc::from_smiles(s).unwrap();
            d.cleanup(&[]).unwrap();
            assert!(d.atoms.iter().all(|a| a.p.is_finite()), "{s}");
            for b in &d.bonds {
                let l = (d.atoms[b.0].p - d.atoms[b.1].p).length();
                assert!((l - L).abs() < 0.25 * L, "{s}: {l}");
            }
        }
        let mut d = Doc::from_smiles("c1cc2ccc3cccc4ccc(c1)c2c34").unwrap();
        d.cleanup(&[]).unwrap();
        assert_ideal_bonds(&d);
        let dir = concat!(env!("CARGO_MANIFEST_DIR"), "/examples");
        for entry in std::fs::read_dir(dir).unwrap() {
            let path = entry.unwrap().path();
            let ext = path
                .extension()
                .and_then(|e| e.to_str())
                .unwrap_or("")
                .to_string();
            let Ok(text) = std::fs::read_to_string(&path) else {
                continue;
            };
            let Ok(mut d) = Doc::parse(&text, &ext) else {
                continue;
            };
            d.cleanup(&[]).unwrap();
            assert!(d.atoms.iter().all(|a| a.p.is_finite()), "{path:?}");
            let once = d.clone();
            d.cleanup(&[]).unwrap();
            assert!(
                max_move(&once, &d) <= 0.5,
                "{path:?} moved {}",
                max_move(&once, &d)
            );
        }
    }

    #[test]
    fn large_drawings_are_fast() {
        // 2,000 atoms: chains and benzene rings, all jittered.
        let mut d = Doc::default();
        for k in 0..100 {
            let mut s = Doc::from_smiles("c1ccccc1CCCCCCCCCCCCCC").unwrap();
            for (j, a) in s.atoms.iter_mut().enumerate() {
                a.p += vec2(k as f32 * 900., ((j * 13 + k) % 7) as f32 * 3.)
            }
            let off = d.atoms.len();
            d.atoms.extend(s.atoms);
            for b in s.bonds {
                d.bonds.push(Bond(b.0 + off, b.1 + off, b.2))
            }
        }
        assert_eq!(d.atoms.len(), 2000);
        let t = std::time::Instant::now();
        d.cleanup(&[]).unwrap();
        let ms = t.elapsed().as_millis();
        assert!(ms < LIMIT_MS, "{ms} ms");
        assert_ideal_bonds(&d);
        // One big connected molecule also works (no atom cap).
        let mut big = Doc::default();
        for k in 0..2000 {
            big.add(vec2(k as f32 * 40., ((k * 7) % 5) as f32 * 9.), "C");
            if k > 0 {
                big.link(k - 1, k, 1)
            }
        }
        let t = std::time::Instant::now();
        big.cleanup(&[]).unwrap();
        assert!(t.elapsed().as_millis() < LIMIT_MS);
        assert_ideal_bonds(&big);
    }
}
