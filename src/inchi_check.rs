//! InChI reader: choosing the structure that reads back (R8-5).
//!
//! An InChI does not say where mobile hydrogens sit, which atoms carry the
//! charges, or which acidic sites lost the protons of the `/p` layer. The
//! reader in `inchi.rs` used to take the first tautomer with valid bond
//! orders and a generic proton rule, so guanine, sodium ascorbate, Oxone
//! and others came back as a structure with a different InChI. Here each
//! component's candidates (charge sites, mobile-H placements, protons
//! removed or added) are checked by computing that component's layers with
//! the writer's own rules; the first candidate whose formula, connection,
//! hydrogen and charge layers (and stereo double-bond pairs) match is used,
//! and the protons are shared out so their total is the `/p` layer.
//!
//! This is a child module of `inchi`, so it uses the writer's private
//! functions directly.
use super::*;

/// Per-component layers of the InChI being read (multipliers expanded).
#[derive(Default)]
pub(super) struct Targets {
    pub formula: Vec<String>,
    pub c: Vec<String>,
    pub h: Vec<String>,
    pub q: Vec<String>,
    pub b: Vec<String>,
}

#[derive(Clone)]
struct Cand {
    h: Vec<i32>,
    q: Vec<i32>,
    ord: Vec<u8>,
}

/// Candidates checked with the writer's layer rules, per component.
const MOL_CHECKS: u32 = 6000;
/// Candidates also checked by drawing them and writing their `/b` layer.
const DOC_CHECKS: u32 = 16;
/// Kekulé structures tried per hydrogen placement when `/b` is given.
const KEKULE: usize = 5000;
/// Proton site sets tried per candidate structure and proton count.
const SITE_SETS: usize = 400;

fn mol_of(p: &Parsed, h: &[i32], q: &[i32], ord: &[u8]) -> Mol {
    let n = p.el.len();
    let mut nb = vec![vec![]; n];
    for (k, &(a, b)) in p.bonds.iter().enumerate() {
        nb[a].push((b, ord[k]));
        nb[b].push((a, ord[k]));
    }
    Mol::bare(p.el.clone(), q.to_vec(), h.to_vec(), nb, (0..n).collect())
}

/// Formula, connection layer, hydrogen layer, charge and protons of one
/// component, as `part` writes them.
fn layers(mut m: Mol) -> (String, String, String, i32, i32) {
    let p = normalize_charges(&mut m);
    let groups = tautomer_groups(&m);
    let canon = canonicalize(&m, &groups);
    let mut num = vec![0u32; m.n()];
    for (k, &a) in canon.order.iter().enumerate() {
        num[a] = k as u32 + 1
    }
    (formula(&m), connections(&m, &num), hydrogens(&m, &num, &groups), m.q.iter().sum(), p)
}

/// Atom pairs of a `/b` layer item ("9-8+,11-10-" → (8,9), (10,11)).
fn pairs(b: &str) -> Vec<(u32, u32)> {
    let mut out: Vec<(u32, u32)> = b
        .split(',')
        .filter_map(|x| {
            let x = x.trim_end_matches(['+', '-', '?']);
            let (a, c) = x.split_once('-')?;
            let (a, c): (u32, u32) = (a.parse().ok()?, c.parse().ok()?);
            Some((a.min(c), a.max(c)))
        })
        .collect();
    out.sort_unstable();
    out
}

/// The `/b` layer of a written InChI (empty when it has none).
fn b_layer(inchi: &str) -> String {
    inchi.split('/').find_map(|l| l.strip_prefix('b')).unwrap_or("").to_string()
}

struct Goal<'a> {
    formula: &'a str,
    c: &'a str,
    h: &'a str,
    q: i32,
    b: Vec<(u32, u32)>,
}

/// Charge placements to try: the writer's charge sites first, every set
/// of `|charge|` among the first ten, and for a neutral component one
/// onium/anion pair (a charge-separated ylide such as the Burgess reagent).
fn charge_options(p: &Parsed, charge: i32) -> Vec<Vec<(usize, i32)>> {
    let mut options: Vec<Vec<(usize, i32)>> = vec![];
    if charge == 0 {
        options.push(vec![]);
        let deg = |i: usize| p.bonds.iter().filter(|b| b.0 == i || b.1 == i).count() as i32;
        let pos: Vec<usize> = (0..p.el.len())
            .filter(|&i| p.q[i] == 0 && matches!(p.el[i].as_str(), "N" | "P") && deg(i) + p.h[i] == 4)
            .collect();
        for &a in pos.iter().take(4) {
            for &b in charge_sites(p, -1).iter().filter(|&&b| b != a).take(6) {
                options.push(vec![(a, 1), (b, -1)])
            }
        }
        return options;
    }
    let sites: Vec<usize> = charge_sites(p, charge).into_iter().take(10).collect();
    let count = charge.unsigned_abs() as usize;
    let unit = charge.signum();
    let mut combo = vec![];
    fn sets(sites: &[usize], from: usize, k: usize, cur: &mut Vec<usize>, out: &mut Vec<Vec<usize>>) {
        if out.len() > 300 {
            return;
        }
        if cur.len() == k {
            out.push(cur.clone());
            return;
        }
        for i in from..sites.len() {
            cur.push(sites[i]);
            sets(sites, i + 1, k, cur, out);
            cur.pop();
        }
    }
    let mut all = vec![];
    sets(&sites, 0, count, &mut combo, &mut all);
    for set in all {
        options.push(set.into_iter().map(|a| (a, unit)).collect())
    }
    options
}

/// Sets of `k` atoms from `sites`, at most [`SITE_SETS`].
fn site_sets(sites: &[usize], k: usize) -> Vec<Vec<usize>> {
    fn go(sites: &[usize], from: usize, k: usize, cur: &mut Vec<usize>, out: &mut Vec<Vec<usize>>) {
        if out.len() >= SITE_SETS {
            return;
        }
        if cur.len() == k {
            out.push(cur.clone());
            return;
        }
        for i in from..sites.len() {
            cur.push(sites[i]);
            go(sites, i + 1, k, cur, out);
            cur.pop();
        }
    }
    let mut out = vec![];
    go(sites, 0, k, &mut vec![], &mut out);
    out
}

/// The first checked candidate of one component for each proton count in
/// `rs` (protons removed from the normalized structure; negative: added).
fn component(p: &Parsed, charge: i32, goal: &Goal, rs: &[i32]) -> BTreeMap<i32, Cand> {
    let mut found: BTreeMap<i32, Cand> = BTreeMap::new();
    let mut mol_checks = MOL_CHECKS;
    let mut doc_checks = DOC_CHECKS;
    let mut forbidden: Vec<(u32, u32)> = vec![];
    let mut try_one = |pp: &Parsed, ord: &[u8], found: &mut BTreeMap<i32, Cand>| -> bool {
        for &r in rs {
            if found.contains_key(&r) {
                continue;
            }
            let n = pp.el.len();
            let sites: Vec<usize> = (0..n)
                .filter(|&i| {
                    let e = pp.el[i].as_str();
                    if r > 0 {
                        pp.h[i] > 0 && pp.q[i] == 0 && (hetero(e) || matches!(e, "F" | "Cl" | "Br" | "I"))
                    } else {
                        pp.q[i] == 0 && matches!(e, "N" | "P" | "O" | "S")
                    }
                })
                .collect();
            let double = |&(a, b): &(u32, u32)| {
                let (a, b) = (a as usize - 1, b as usize - 1);
                pp.bonds.iter().zip(ord).any(|(e, &o)| o == 2 && (e.0.min(e.1), e.0.max(e.1)) == (a, b))
            };
            if !goal.b.iter().all(double) || forbidden.iter().any(double) {
                break;
            }
            for set in site_sets(&sites, r.unsigned_abs() as usize) {
                if mol_checks == 0 {
                    return true;
                }
                mol_checks -= 1;
                let (mut h, mut q) = (pp.h.clone(), pp.q.clone());
                for &a in &set {
                    h[a] -= r.signum();
                    q[a] -= r.signum();
                }
                let (f, c, hl, qt, pr) = layers(mol_of(pp, &h, &q, ord));
                if pr != -r || qt != goal.q || f != goal.formula || c != goal.c || hl != goal.h {
                    continue;
                }
                // Stereo double bonds depend on the bond orders chosen: draw
                // the candidate and compare its /b pairs.
                if ord.contains(&2) || !goal.b.is_empty() {
                    if doc_checks == 0 {
                        continue;
                    }
                    doc_checks -= 1;
                    let mut d = build_doc(&pp.el, &q, &pp.bonds.iter().zip(ord).map(|(e, &o)| (e.0, e.1, o)).collect::<Vec<_>>());
                    let vals = d.valences();
                    for (i, &hi) in h.iter().enumerate() {
                        if d.hydrogens(i, vals[i]) != hi {
                            d.atoms[i].fixed_h = Some(hi.max(0) as u8)
                        }
                    }
                    let Ok(w) = inchi(&d) else { continue };
                    let got = pairs(&b_layer(&w));
                    if got != goal.b {
                        // A double bond the writer finds stereogenic but
                        // the InChI does not list must be single.
                        forbidden.extend(got.into_iter().filter(|x| !goal.b.contains(x)));
                        continue;
                    }
                }
                found.insert(r, Cand { h, q, ord: ord.to_vec() });
                break;
            }
        }
        rs.iter().all(|r| found.contains_key(r)) || mol_checks == 0
    };
    let mut w = p.clone();
    let groups = std::mem::take(&mut w.groups);
    // Other Kekulé structures only matter when the InChI names stereo
    // double bonds: those must be double in the candidate.
    let alts = if goal.b.is_empty() { 1 } else { KEKULE };
    if w.el.len() == 1 && w.bonds.is_empty() {
        w.q[0] = charge;
        try_one(&w, &[], &mut found);
        return found;
    }
    for relaxed in [false, true] {
        for opt in charge_options(&w, charge) {
            for &(a, u) in &opt {
                w.q[a] += u
            }
            let mut budget = 3000;
            let stop = place_mobile_each(&mut w, &groups, 0, &mut budget, relaxed, alts, &mut |pp, ord| {
                try_one(pp, &ord, &mut found)
            });
            for &(a, u) in &opt {
                w.q[a] -= u
            }
            if stop {
                return found;
            }
        }
        if !found.is_empty() {
            break;
        }
    }
    found
}

/// Chooses every component's structure so the drawing reads back to the
/// layers in `t` with `protons` in total; sets `h` and `q` of each parsed
/// component and returns the bond orders. None when some component has no
/// checked candidate (the caller then uses the generic rules).
pub(super) fn choose(parsed: &mut [Parsed], charge_of: &dyn Fn(usize) -> i32, t: &Targets, protons: i32) -> Option<Vec<Vec<u8>>> {
    let at = |v: &[String], k: usize| v.get(k).map(String::as_str).unwrap_or("").to_string();
    // Protons removed per component: 0..=-p for a negative /p, p..=0 for a
    // positive one; identical components share their search.
    let rs: Vec<i32> = if protons <= 0 { (0..=-protons).collect() } else { (-protons..=0).rev().collect() };
    type Key = (String, String, String, String, String, i32);
    let mut cache: BTreeMap<Key, BTreeMap<i32, Cand>> = BTreeMap::new();
    let mut options: Vec<BTreeMap<i32, Cand>> = vec![];
    for (k, p) in parsed.iter().enumerate() {
        let key = (at(&t.formula, k), at(&t.c, k), at(&t.h, k), at(&t.q, k), at(&t.b, k), charge_of(k));
        if !cache.contains_key(&key) {
            let q = if key.3.is_empty() { 0 } else { key.3.parse().ok()? };
            let goal = Goal {
                formula: &key.0,
                c: &key.1,
                h: &key.2,
                q,
                b: pairs(&key.4),
            };
            let found = component(p, key.5, &goal, &rs);
            cache.insert(key.clone(), found);
        }
        let found = cache[&key].clone();
        if found.is_empty() {
            return None;
        }
        options.push(found)
    }
    // Share out the protons, unchanged components first.
    fn pick(options: &[BTreeMap<i32, Cand>], k: usize, left: i32, out: &mut Vec<i32>) -> bool {
        if k == options.len() {
            return left == 0;
        }
        let mut rs: Vec<i32> = options[k].keys().copied().collect();
        rs.sort_by_key(|r| r.abs());
        for r in rs {
            if r.signum() * left.signum() < 0 || r.abs() > left.abs() {
                continue;
            }
            out.push(r);
            if pick(options, k + 1, left - r, out) {
                return true;
            }
            out.pop();
        }
        false
    }
    let mut chosen = vec![];
    if !pick(&options, 0, -protons, &mut chosen) {
        return None;
    }
    let mut ords = vec![];
    for (k, p) in parsed.iter_mut().enumerate() {
        let c = &options[k][&chosen[k]];
        p.h = c.h.clone();
        p.q = c.q.clone();
        ords.push(c.ord.clone())
    }
    Some(ords)
}

