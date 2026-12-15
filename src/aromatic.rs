//! Delocalized (circle) aromatic rings and Toggle Aromatic Display (Alt+K).
//!
//! A delocalized ring stores its bonds as aromatic bonds (kind 13, order
//! 1.5, so valence and formulas see an aromatic ring) and lists its atoms in
//! `Doc::ring_circles`. Bonds of a valid circle ring draw as plain lines and
//! the ring gets an inner circle instead of dashed second lines.
use crate::{editor::Editor, model::*, render::Mark};
use eframe::egui::Vec2 as V;

/// True when circle `ring` is still a closed ring of aromatic bonds.
pub fn valid(d: &Doc, ring: &[usize]) -> bool {
    ring.len() >= 3
        && ring.iter().all(|&i| i < d.atoms.len())
        && (0..ring.len()).all(|k| {
            d.find(ring[k], ring[(k + 1) % ring.len()])
                .is_some_and(|e| d.bonds[e].2 == 13)
        })
}
/// True when the bond between atoms `a` and `b` belongs to a valid circle.
pub fn in_circle(d: &Doc, a: usize, b: usize) -> bool {
    d.ring_circles.iter().any(|r| {
        let n = r.len();
        (0..n).any(|k| {
            let (x, y) = (r[k], r[(k + 1) % n]);
            (x == a && y == b) || (x == b && y == a)
        }) && valid(d, r)
    })
}
/// Keep `ring_circles` consistent after atom `i` was removed.
pub fn forget_atom(d: &mut Doc, i: usize) {
    d.ring_circles.retain(|r| !r.contains(&i));
    for r in &mut d.ring_circles {
        for x in r.iter_mut() {
            *x -= usize::from(*x > i)
        }
    }
}
/// Drop circles that no longer describe an aromatic ring.
pub fn prune(d: &mut Doc) {
    let keep: Vec<bool> = d.ring_circles.iter().map(|r| valid(d, r)).collect();
    let mut k = 0;
    d.ring_circles.retain(|_| {
        k += 1;
        keep[k - 1]
    })
}
/// Copy the circles of `src` whose atoms all map through `index` into `dst`.
pub fn copy_circles(src: &Doc, index: &[Option<usize>], dst: &mut Doc) {
    // Ring fills (WP-C) follow the same atoms.
    crate::colors::copy_fills(src, index, dst);
    for r in &src.ring_circles {
        if let Some(m) = r
            .iter()
            .map(|&i| index.get(i).copied().flatten())
            .collect::<Option<Vec<_>>>()
        {
            dst.ring_circles.push(m)
        }
    }
}
/// Circle marks for every valid delocalized ring.
pub fn marks(d: &Doc) -> Vec<Mark> {
    let mut out = vec![];
    if d.ring_circles.is_empty() {
        return out;
    }
    // `valid` without a bond scan per ring edge (this runs every frame).
    let g = crate::bonds::Graph::new(d);
    let ok = |r: &[usize]| {
        r.len() >= 3
            && r.iter().all(|&i| i < d.atoms.len())
            && (0..r.len()).all(|k| {
                g.bond(r[k], r[(k + 1) % r.len()])
                    .is_some_and(|e| d.bonds[e].2 == 13)
            })
    };
    for r in &d.ring_circles {
        if !ok(r) {
            continue;
        }
        let c = r.iter().fold(V::ZERO, |s, &i| s + d.atoms[i].p) / r.len() as f32;
        // Inradius of the ring: distance from the centroid to the nearest bond.
        let inner = (0..r.len())
            .map(|k| segment(c, d.atoms[r[k]].p, d.atoms[r[(k + 1) % r.len()]].p))
            .fold(f32::MAX, f32::min);
        let rad = inner * 0.62;
        if rad < 1. {
            continue;
        }
        let pts = (0..=48)
            .map(|k| c + V::angled(k as f32 * std::f32::consts::TAU / 48.) * rad)
            .collect();
        let pen = crate::figures::Pen {
            width: d.style.stroke,
            rgb: d.style.ink,
            ..Default::default()
        };
        out.push(Mark::Path(pts, pen))
    }
    out
}
/// Number of double bonds (aromatic bonds count one half) at atom `i`,
/// ignoring the bonds listed in `skip`.
pub fn pi_count(d: &Doc, i: usize, skip: &[usize]) -> f32 {
    d.bonds
        .iter()
        .enumerate()
        .filter(|(k, b)| (b.0 == i || b.1 == i) && !skip.contains(k))
        .map(|(_, b)| (bond_order(b.2) - 1.).max(0.))
        .sum()
}
/// Maximum set of bonds from `edges` (bond indices, in order of preference)
/// that share no atom and avoid `blocked` atoms. Earlier edges win ties, so
/// the first edge of a ring becomes double when possible.
pub fn matching(d: &Doc, edges: &[usize], blocked: &[bool]) -> Vec<usize> {
    struct S<'a> {
        d: &'a Doc,
        edges: &'a [usize],
        used: Vec<bool>,
        cur: Vec<usize>,
        best: Vec<usize>,
        budget: usize,
    }
    fn go(s: &mut S, k: usize) {
        if s.cur.len() > s.best.len() {
            s.best = s.cur.clone()
        }
        if k == s.edges.len() || s.budget == 0 {
            return;
        }
        s.budget -= 1;
        // Upper bound: free atoms among the remaining edges, halved.
        let mut seen = vec![];
        for &e in &s.edges[k..] {
            let Bond(a, b, _) = s.d.bonds[e];
            for x in [a, b] {
                if !s.used[x] && !seen.contains(&x) {
                    seen.push(x)
                }
            }
        }
        if s.cur.len() + seen.len() / 2 <= s.best.len() {
            return;
        }
        let Bond(a, b, _) = s.d.bonds[s.edges[k]];
        if !s.used[a] && !s.used[b] {
            s.used[a] = true;
            s.used[b] = true;
            s.cur.push(s.edges[k]);
            go(s, k + 1);
            s.cur.pop();
            s.used[a] = false;
            s.used[b] = false;
        }
        go(s, k + 1)
    }
    let mut s = S {
        d,
        edges,
        used: (0..d.atoms.len())
            .map(|i| blocked.get(i).copied().unwrap_or(false))
            .collect(),
        cur: vec![],
        best: vec![],
        budget: 200_000,
    };
    go(&mut s, 0);
    s.best
}
/// Smallest rings (up to 8 atoms) through the bonds among `atoms`, as ordered
/// atom cycles, without duplicates.
pub fn rings_among(d: &Doc, atoms: &[usize]) -> Vec<Vec<usize>> {
    let g = crate::bonds::Graph::new(d);
    let mut out: Vec<Vec<usize>> = vec![];
    for (k, b) in d.bonds.iter().enumerate() {
        if !(atoms.contains(&b.0) && atoms.contains(&b.1)) {
            continue;
        }
        for r in g.rings(d, k) {
            if r.len() > 8 || !r.iter().all(|x| atoms.contains(x)) {
                continue;
            }
            let mut key = r.clone();
            key.sort_unstable();
            if !out.iter().any(|o| {
                let mut s = o.clone();
                s.sort_unstable();
                s == key
            }) {
                out.push(r)
            }
        }
    }
    out
}
fn ring_bonds(d: &Doc, r: &[usize]) -> Vec<usize> {
    (0..r.len())
        .filter_map(|k| d.find(r[k], r[(k + 1) % r.len()]))
        .collect()
}
/// Toggle the rings among `atoms` between the Kekulé form and the circle
/// form. Rings already drawn with a circle become Kekulé; otherwise every
/// fully conjugated ring gets a circle. Returns the number of rings changed.
pub fn toggle(d: &mut Doc, atoms: &[usize]) -> usize {
    prune(d);
    let circles: Vec<usize> = (0..d.ring_circles.len())
        .filter(|&k| d.ring_circles[k].iter().all(|x| atoms.contains(x)))
        .collect();
    if !circles.is_empty() {
        let rings: Vec<Vec<usize>> = circles.iter().map(|&k| d.ring_circles[k].clone()).collect();
        for &k in circles.iter().rev() {
            d.ring_circles.remove(k);
        }
        to_kekule(d, &rings);
        return rings.len();
    }
    // Kekulé -> circle: rings of single/double/aromatic bonds whose atoms all
    // carry a double bond inside the conjugated system.
    let mut rings: Vec<Vec<usize>> = rings_among(d, atoms)
        .into_iter()
        .filter(|r| {
            ring_bonds(d, r).len() == r.len()
                && ring_bonds(d, r)
                    .iter()
                    .all(|&e| matches!(d.bonds[e].2, 1 | 2 | 13))
        })
        .collect();
    loop {
        let system: Vec<usize> = rings.concat();
        let before = rings.len();
        rings.retain(|r| {
            r.iter().all(|&i| {
                d.bonds.iter().any(|b| {
                    (b.0 == i && system.contains(&b.1) || b.1 == i && system.contains(&b.0))
                        && matches!(b.2, 2 | 13)
                })
            })
        });
        if rings.len() == before {
            break;
        }
    }
    for r in &mut rings {
        // Start the stored cycle at a double bond so that toggling back
        // restores the same Kekulé form.
        let n = r.len();
        if let Some(s) = (0..n).find(|&k| {
            d.find(r[k], r[(k + 1) % n])
                .is_some_and(|e| d.bonds[e].2 == 2)
        }) {
            r.rotate_left(s)
        }
    }
    for r in &rings {
        for e in ring_bonds(d, r) {
            d.set_kind(e, 13)
        }
        d.ring_circles.push(r.clone())
    }
    rings.len()
}
/// The drawing as modules that read whole bond orders (naming, NMR,
/// properties) expect it: aromatic (kind 13) bonds become a Kekulé pattern
/// and hydrogen bonds (17, not covalent) are left out. Atom indices are
/// unchanged. Borrowed when there is nothing to change.
pub fn whole_orders(d: &Doc) -> std::borrow::Cow<'_, Doc> {
    if !d.bonds.iter().any(|b| matches!(b.2, 13 | 17)) {
        return std::borrow::Cow::Borrowed(d);
    }
    let mut out = d.clone();
    out.ring_circles.clear();
    out.bond_meta.clear();
    out.bonds.retain(|b| b.2 != 17);
    let edges: Vec<usize> = (0..out.bonds.len()).filter(|&e| out.bonds[e].2 == 13).collect();
    for &e in &edges {
        out.bonds[e].2 = 1
    }
    let blocked: Vec<bool> = (0..out.atoms.len())
        .map(|i| pi_count(&out, i, &edges) >= 0.99)
        .collect();
    for e in matching(&out, &edges, &blocked) {
        out.bonds[e].2 = 2
    }
    std::borrow::Cow::Owned(out)
}
/// Replace the aromatic bonds of `rings` (no longer circles) by alternating
/// single and double bonds.
pub fn to_kekule(d: &mut Doc, rings: &[Vec<usize>]) {
    let mut edges = vec![];
    for r in rings {
        for e in ring_bonds(d, r) {
            if d.bonds[e].2 == 13
                && !edges.contains(&e)
                && !in_circle(d, d.bonds[e].0, d.bonds[e].1)
            {
                edges.push(e)
            }
        }
    }
    for &e in &edges {
        d.set_kind(e, 1)
    }
    let blocked: Vec<bool> = (0..d.atoms.len())
        .map(|i| pi_count(d, i, &edges) >= 0.99)
        .collect();
    for e in matching(d, &edges, &blocked) {
        d.set_kind(e, 2)
    }
}
impl Editor {
    /// Structure > Toggle Aromatic Display (Alt+K) on the selected atoms, or
    /// on the whole drawing when nothing is selected.
    pub fn toggle_aromatic(&mut self) {
        let atoms: Vec<usize> = if self.selection.atoms.is_empty() {
            (0..self.doc.atoms.len()).collect()
        } else {
            self.selection.atoms.clone()
        };
        let mut d = self.doc.clone();
        let n = toggle(&mut d, &atoms);
        self.status = if n == 0 {
            "No aromatic ring to toggle".into()
        } else {
            format!("Toggled {n} ring{}", if n == 1 { "" } else { "s" })
        };
        self.change(d)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use eframe::egui::vec2;
    fn benzene() -> Doc {
        let mut d = Doc::default();
        d.ring(vec2(0., 0.), 6, true);
        d
    }
    #[test]
    fn toggle_twice_restores_kekule() {
        let start = benzene();
        let mut d = start.clone();
        let all: Vec<usize> = (0..6).collect();
        assert_eq!(toggle(&mut d, &all), 1);
        assert_eq!(d.ring_circles.len(), 1);
        assert!(d.bonds.iter().all(|b| b.2 == 13));
        assert_eq!(d.summary().0, "C6H6");
        assert_eq!(marks(&d).len(), 1);
        assert_eq!(toggle(&mut d, &all), 1);
        assert!(d.ring_circles.is_empty());
        assert_eq!(d.bonds, start.bonds);
    }
    #[test]
    fn naphthalene_round_trip_keeps_valence() {
        let mut d = benzene();
        let (a, b) = (d.atoms[0].p, d.atoms[1].p);
        let mid = (a + b) / 2.;
        d.ring(mid + (mid - vec2(0., 0.)).normalized() * 3., 6, true);
        let all: Vec<usize> = (0..d.atoms.len()).collect();
        assert_eq!(toggle(&mut d, &all), 2);
        assert_eq!(d.summary().0, "C10H8");
        assert_eq!(toggle(&mut d, &all), 2);
        assert_eq!(d.summary().0, "C10H8");
        assert_eq!(d.bonds.iter().filter(|b| b.2 == 2).count(), 5);
        assert!(d.analyze().warnings.is_empty());
    }
    #[test]
    fn removing_an_atom_drops_its_circle() {
        let mut d = benzene();
        toggle(&mut d, &(0..6).collect::<Vec<_>>());
        d.add(vec2(200., 0.), "O");
        d.ring_circles.push(vec![0, 1, 2, 3, 4, 5]);
        d.remove(vec![6]);
        assert_eq!(d.ring_circles.len(), 2);
        d.remove(vec![0]);
        assert!(d.ring_circles.is_empty());
    }
    #[test]
    fn circles_survive_json_and_old_files_load() {
        let mut d = benzene();
        toggle(&mut d, &(0..6).collect::<Vec<_>>());
        let s = serde_json::to_string(&d).unwrap();
        let back: Doc = serde_json::from_str(&s).unwrap();
        assert_eq!(back.ring_circles, d.ring_circles);
        let plain = serde_json::to_string(&benzene()).unwrap();
        assert!(!plain.contains("ring_circles"));
        let old: Doc = serde_json::from_str(&plain).unwrap();
        assert!(old.ring_circles.is_empty());
    }
    #[test]
    fn cyclohexane_is_not_aromatic() {
        let mut d = Doc::default();
        d.ring(vec2(0., 0.), 6, false);
        assert_eq!(toggle(&mut d, &(0..6).collect::<Vec<_>>()), 0);
    }

    #[test]
    fn delocalized_rings_name_predict_and_type_like_kekule() {
        // Toluene drawn with a circle ring (Ctrl+click) must name, predict
        // and compute properties like the Kekulé drawing.
        let kekule = Doc::from_smiles("Cc1ccccc1").unwrap();
        let mut circle = kekule.clone();
        let ring: Vec<usize> = (0..circle.atoms.len())
            .filter(|&i| circle.bonds.iter().filter(|b| b.0 == i || b.1 == i).count() >= 2)
            .collect();
        assert_eq!(toggle(&mut circle, &ring), 1);
        assert!(circle.bonds.iter().any(|b| b.2 == 13));
        assert_eq!(crate::iupac::name(&circle), crate::iupac::name(&kekule));
        assert!(crate::iupac::name(&circle).is_some());
        let h = |d: &Doc| crate::nmr::report(&crate::nmr::predict_all(d).proton, false);
        assert_eq!(h(&circle), h(&kekule));
        let p = |d: &Doc| {
            let p = crate::chemprops::chem_props(d).unwrap();
            (p.aromatic_rings, p.fsp3, (p.logp * 1000.).round())
        };
        assert_eq!(p(&circle), p(&kekule));
        // A hydrogen bond does not join two molecules for these modules.
        let mut dimer = Doc::from_smiles("CO.CO").unwrap();
        let (o1, o2) = (1, 3);
        dimer.link(o1, o2, 17);
        assert_eq!(whole_orders(&dimer).bonds.len(), 2);
        assert_eq!(h(&dimer), h(&Doc::from_smiles("CO.CO").unwrap()));
    }
}
