//! R20-1 (b): Clean Up Structure's spring relaxation (a partly selected
//! molecule, or a bridged ring system with no template) keeps every drawn
//! stereo element as drawn.
//!
//! The springs only know distances, which a mirror image satisfies as well,
//! so an atom could be pulled through its neighbours: a wedged centre came
//! out inverted, or with two neighbours in line and so undefined (review-19:
//! about 1 in 300 random layouts). The drawing's meaning only depends on the
//! arrangement around each stereo element: for a wedged centre the cyclic
//! order of its neighbours and which gaps between them are wider than a
//! straight line, for a double bond the side of the axis each substituent
//! is on. Both are compared before and after with a margin; an element whose
//! arrangement changed (or became nearly degenerate) has its atoms held where
//! they were drawn and the relaxation is run again from the drawing. Held
//! atoms keep their arrangement exactly, so the loop ends; at worst every
//! stereo element stays as drawn and only the other atoms move.
use crate::model::{Bond, Doc};
use emath::Vec2 as V;
use std::collections::HashMap;
use std::f32::consts::{PI, TAU};

/// Gap (and distance from a straight line) between two neighbours of a
/// centre that reads unambiguously, in radians (8°).
const MARGIN: f32 = 8. * PI / 180.;
/// |Sine| of a double bond substituent off its axis that reads
/// unambiguously (`Doc::stereo` takes 0.1).
const SIDE: f32 = 0.2;

/// One stereo element: the atoms its arrangement depends on.
#[derive(Debug, Clone)]
enum Element {
    /// A wedged centre and its neighbours (sorted by index).
    Centre(usize, Vec<usize>),
    /// A double bond (a, b) and the other neighbours of each end.
    Double(usize, usize, Vec<usize>, Vec<usize>),
}

impl Element {
    fn atoms(&self) -> Vec<usize> {
        match self {
            Element::Centre(c, n) => std::iter::once(*c).chain(n.iter().copied()).collect(),
            Element::Double(a, b, na, nb) => [*a, *b].into_iter().chain(na.iter().copied()).chain(nb.iter().copied()).collect(),
        }
    }
}

/// Arrangement of an element: a key that must not change, and how clear
/// of the degenerate cases it is (1 or more: by the full margin).
fn arrangement(d: &Doc, e: &Element) -> (Vec<i32>, f32) {
    match e {
        Element::Centre(c, n) => {
            let at = d.atoms[*c].p;
            let mut around: Vec<(f32, usize)> = n.iter().map(|&j| ((d.atoms[j].p - at).angle().rem_euclid(TAU), j)).collect();
            around.sort_by(|x, y| x.0.total_cmp(&y.0).then(x.1.cmp(&y.1)));
            let k = around.len();
            if k < 2 {
                return (vec![], 1.);
            }
            // Cyclic order, turned to start at the smallest index.
            let start = (0..k).min_by_key(|&s| around[s].1).unwrap_or(0);
            let mut key = vec![];
            let mut clear = f32::MAX;
            for s in 0..k {
                let (a, j) = around[(start + s) % k];
                let next = around[(start + s + 1) % k].0;
                let gap = (next - a).rem_euclid(TAU);
                key.push(j as i32);
                // Gaps wider than a straight line (a "T" or a half-plane
                // arrangement) read differently from narrower ones.
                key.push(i32::from(gap > PI));
                let off = if (d.atoms[j].p - at).length() < 1e-3 { 0. } else { gap.min((gap - PI).abs()) };
                clear = clear.min(off / MARGIN);
            }
            (key, clear)
        }
        Element::Double(a, b, na, nb) => {
            let axis = d.atoms[*b].p - d.atoms[*a].p;
            if axis.length() < 1e-3 {
                return (vec![], 0.);
            }
            let axis = axis.normalized();
            let mut key = vec![];
            let mut clear = f32::MAX;
            for (end, subs) in [(*a, na), (*b, nb)] {
                for &j in subs {
                    let v = d.atoms[j].p - d.atoms[end].p;
                    let s = if v.length() < 1e-3 { 0. } else { cross(axis, v.normalized()) };
                    key.push(j as i32);
                    key.push(if s > 0. { 1 } else { -1 });
                    clear = clear.min(s.abs() / SIDE);
                }
            }
            (key, clear)
        }
    }
}

fn cross(a: V, b: V) -> f32 {
    a.x * b.y - a.y * b.x
}

/// The stereo elements among `ids`: wedged centres (the narrow end of a
/// wedge or hash) and double bonds outside rings of fewer than eight atoms
/// with a substituent on each end.
fn elements(d: &Doc, ids: &[usize]) -> Vec<Element> {
    let inside: std::collections::HashSet<usize> = ids.iter().copied().collect();
    let n = d.atoms.len();
    let mut adj: Vec<Vec<usize>> = vec![vec![]; n];
    for &Bond(a, b, _) in &d.bonds {
        if a != b && a < n && b < n {
            adj[a].push(b);
            adj[b].push(a);
        }
    }
    for l in adj.iter_mut() {
        l.sort_unstable();
        l.dedup();
    }
    let mut out = vec![];
    let mut centres: Vec<usize> = d.bonds.iter().filter(|b| matches!(b.2, 4 | 5 | 15 | 16) && b.0 != b.1 && b.0 < n && inside.contains(&b.0)).map(|b| b.0).collect();
    centres.sort_unstable();
    centres.dedup();
    for c in centres {
        if adj[c].len() >= 2 {
            out.push(Element::Centre(c, adj[c].clone()));
        }
    }
    // Ring of fewer than eight atoms through a-b (a path a→b of at most
    // six bonds without the bond itself).
    let small_ring = |a: usize, b: usize| {
        let mut dist: HashMap<usize, usize> = HashMap::from([(a, 0)]);
        let mut q = std::collections::VecDeque::from([a]);
        while let Some(x) = q.pop_front() {
            let dx = dist[&x];
            if dx >= 6 {
                continue;
            }
            for &y in &adj[x] {
                if x == a && y == b {
                    continue;
                }
                if y == b {
                    return true;
                }
                if let std::collections::hash_map::Entry::Vacant(e) = dist.entry(y) {
                    e.insert(dx + 1);
                    q.push_back(y);
                }
            }
        }
        false
    };
    for &Bond(a, b, k) in &d.bonds {
        if k != 2 || a == b || a >= n || b >= n || !inside.contains(&a) {
            continue;
        }
        let na: Vec<usize> = adj[a].iter().copied().filter(|&x| x != b).collect();
        let nb: Vec<usize> = adj[b].iter().copied().filter(|&x| x != a).collect();
        if na.is_empty() || nb.is_empty() || na.len() > 2 || nb.len() > 2 || small_ring(a, b) {
            continue;
        }
        out.push(Element::Double(a, b, na, nb));
    }
    out
}

/// Runs `relax(doc, active)` (local indices of `ids`) so that no stereo
/// element touched by an active atom changes its arrangement: see the
/// module notes.
pub fn relax_keeping_stereo(d: &mut Doc, ids: &[usize], active: &[bool], relax: &mut dyn FnMut(&mut Doc, &[bool])) {
    let local: HashMap<usize, usize> = ids.iter().enumerate().map(|(k, &i)| (i, k)).collect();
    let moving = |e: &Element| e.atoms().iter().any(|i| local.get(i).is_some_and(|&k| active[k]));
    let elems: Vec<Element> = elements(d, ids).into_iter().filter(moving).collect();
    if elems.is_empty() {
        relax(d, active);
        return;
    }
    let start: Vec<V> = ids.iter().map(|&i| d.atoms[i].p).collect();
    let before: Vec<(Vec<i32>, f32)> = elems.iter().map(|e| arrangement(d, e)).collect();
    let mut hold = vec![false; ids.len()];
    const TRIES: usize = 3;
    for attempt in 0..=TRIES {
        if attempt > 0 {
            for (k, &i) in ids.iter().enumerate() {
                d.atoms[i].p = start[k];
            }
        }
        if attempt == TRIES {
            // Every element as drawn.
            for e in &elems {
                for i in e.atoms() {
                    if let Some(&k) = local.get(&i) {
                        hold[k] = true
                    }
                }
            }
        }
        let now: Vec<bool> = active.iter().zip(&hold).map(|(&a, &h)| a && !h).collect();
        relax(d, &now);
        let mut changed = false;
        for (e, b) in elems.iter().zip(&before) {
            let a = arrangement(d, e);
            // Not nearer a degenerate case than the drawing was (or than
            // the margin).
            if a.0 != b.0 || a.1 < 0.98 * b.1.min(1.) {
                for i in e.atoms() {
                    if let Some(&k) = local.get(&i) {
                        changed |= !hold[k];
                        hold[k] = true
                    }
                }
            }
        }
        if !changed {
            return;
        }
    }
}
