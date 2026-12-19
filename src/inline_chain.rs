//! R17-1: peptide chains with residues that are no library monomer.
//!
//! ChemDraw 23 writes a HELM monomer it has no definition for as an
//! inline-SMILES `Monomer` node (fixture 41h: no structure inside, the
//! SMILES as its `monomerSymbol` and label, empty formula, attachments,
//! name and natural analog). Bondpaper draws such a residue as atoms between
//! the residue labels of its neighbours ([`paste`]: Paste Special ▸ HELM of
//! `PEPTIDE1{A.[CCC(CC)(N[*:1])C([*:2])=O].G}` gives `Ala`, the residue's
//! atoms and `Gly`, where it drew every atom before), and reads atoms drawn
//! on a residue label (a methyl on `Ile`) together with that residue as one
//! such monomer ([`units`]), as Copy As HELM does (`helm_read`, verify-16).
//! `crate::monomer_write` writes these chains in the monomer form with one
//! inline node per such residue ([`inline_node`]), and `crate::monomer_form`
//! reads the node back into the same atoms.
use crate::biopoly;
use crate::helm::{Helm, Unit};
use crate::model::Doc;
use crate::monomers::{Monomer, PolymerType, Role};
use emath::{vec2, Vec2 as V};
use std::collections::{HashMap, HashSet};

/// True for a HELM monomer id that is inline SMILES (`[*:n]` points) and
/// no monomer of the library.
pub fn is_inline_id(id: &str) -> bool {
    id.contains("[*:") && crate::monomers::global().find(PolymerType::Peptide, id).is_none()
}

/// The inline peptide monomer of SMILES `smiles`, as `helm_build` makes it
/// (every point capped with H).
pub fn inline_monomer(smiles: &str) -> Option<Monomer> {
    let caps: Vec<(u8, &str)> = marks(smiles).into_iter().map(|r| (r, "H")).collect();
    if caps.is_empty() || smiles.len() > 2000 {
        return None;
    }
    let m = Monomer::new(smiles, "inline", PolymerType::Peptide, Role::Backbone, "", smiles, &caps);
    m.build().ok()?;
    Some(m)
}

/// An inline SMILES in Bondpaper's canonical text (the text Copy As HELM
/// and the writer give the same structure), for comparing two spellings.
#[cfg(test)]
pub fn canonical(smiles: &str) -> Option<String> {
    let mut d = Doc::from_smiles(smiles).ok()?;
    for a in &mut d.atoms {
        a.fixed_h = None
    }
    crate::monomer_manager::stereo_smiles(&crate::helm_read::in_canonical_order(&d)).ok()
}

/// The R numbers of the `[*:n]` points of an inline SMILES, ascending.
pub fn marks(smiles: &str) -> Vec<u8> {
    let mut out = vec![];
    let mut rest = smiles;
    while let Some(s) = rest.find("[*:") {
        let digits: String = rest[s + 3..].chars().take_while(char::is_ascii_digit).collect();
        if let Ok(n) = digits.parse::<u8>() {
            if n > 0 && !out.contains(&n) {
                out.push(n)
            }
        }
        rest = &rest[s + 3..];
    }
    out.sort_unstable();
    out
}

fn has_inline(u: &Unit) -> bool {
    match u {
        Unit::Plain(elems, _) => elems.iter().any(|e| is_inline_id(&e.id)),
        Unit::Group(units, _) => units.iter().any(has_inline),
    }
}

/// `u` with every inline monomer replaced by glycine (the placeholder the
/// residue's atoms are grafted on).
fn placeholders(u: &Unit) -> Unit {
    match u {
        Unit::Plain(elems, n) => Unit::Plain(
            elems
                .iter()
                .map(|e| {
                    let mut e = e.clone();
                    if is_inline_id(&e.id) {
                        e.id = "G".into();
                        e.bracket = false;
                    }
                    e
                })
                .collect(),
            n.clone(),
        ),
        Unit::Group(units, n) => Unit::Group(units.iter().map(placeholders).collect(), n.clone()),
    }
}

/// Paste Special ▸ HELM of peptides with inline-SMILES residues: the library
/// residues as labels and each inline residue as its atoms, bonded to the
/// residues (or termini) beside it. `None` when the HELM has no inline
/// peptide residue, has other polymers, a branch, or a connection to an
/// inline residue, or when the drawing would not be the HELM's molecule
/// (the caller then draws every atom, as before).
pub fn paste(h: &Helm, target: &Doc, full: &Doc, step: f32) -> Option<Doc> {
    if h.polymers.is_empty() || h.polymers.iter().any(|p| p.kind != PolymerType::Peptide) {
        return None;
    }
    if !h.polymers.iter().any(|p| p.units.iter().any(has_inline)) {
        return None;
    }
    // Inline positions (polymer index, 1-based position) and their SMILES,
    // and per polymer whether its first monomer is an `[ac]` cap (drawn as
    // the chain's "Ac" terminus, not a residue).
    let mut inline: Vec<(usize, usize, String)> = vec![];
    let mut acetyl: Vec<bool> = vec![];
    for (k, p) in h.polymers.iter().enumerate() {
        let flat = p.expanded(crate::helm_build::MAX_MONOMERS).ok()?;
        if flat.iter().any(|e| e.branch) {
            return None;
        }
        for (i, e) in flat.iter().enumerate() {
            if is_inline_id(&e.id) {
                // Each needs its R1 and R2 (a backbone residue).
                // R1 and R2, or one of them at its chain end (the residue
                // Copy As HELM reads at a free end has only the other).
                let m = marks(&e.id);
                let (first, last) = (i == 0, i + 1 == flat.len());
                if !(m.contains(&1) || first) || !(m.contains(&2) || last) || !(m.contains(&1) || m.contains(&2)) || inline_monomer(&e.id).is_none() {
                    return None;
                }
                inline.push((k, i + 1, e.id.clone()));
            }
        }
        // The caps of a chain whose end is an inline residue are the
        // residue's own: an `[ac]` / `[am]` next to it is left to the
        // full-atom drawing. Caps at ends away from the inline residues are
        // the chain's termini (verify-17: any capped chain was drawn atom by
        // atom, so never written in the monomer form).
        let n = flat.len();
        let cap = |i: usize, id: &str| n > 1 && flat.get(i).is_some_and(|e| e.id == id);
        let inline_at = |i: usize| flat.get(i).is_some_and(|e| is_inline_id(&e.id));
        if (cap(0, "ac") && inline_at(1)) || (cap(n.wrapping_sub(1), "am") && inline_at(n.wrapping_sub(2))) {
            return None;
        }
        // Caps anywhere else are left to the full-atom drawing.
        if flat.iter().enumerate().any(|(i, e)| matches!(e.id.as_str(), "ac" | "am") && !(i == 0 && e.id == "ac" || i + 1 == n && e.id == "am")) {
            return None;
        }
        acetyl.push(cap(0, "ac"));
    }
    let at_inline = |id: &str, pos: &str| h.polymers.iter().position(|p| p.id == id).is_some_and(|k| inline.iter().any(|x| x.0 == k && pos.parse() == Ok(x.1)));
    if h.connections.iter().any(|c| at_inline(&c.from, &c.from_pos) || at_inline(&c.to, &c.to_pos)) {
        return None;
    }
    let mut h2 = h.clone();
    for p in &mut h2.polymers {
        p.units = p.units.iter().map(placeholders).collect();
    }
    let mut d = biopoly::contracted(&h2, V::ZERO, &target.display.bio, step).ok()?;
    // Residue atoms of each chain in HELM order (chains as `contracted`
    // draws them: one per polymer, in order).
    let chains = biopoly::chains(&d);
    if chains.len() != h.polymers.len() {
        return None;
    }
    let bond_length = target.bond_length().max(1.);
    let mut remove: Vec<usize> = vec![];
    for (k, pos, smiles) in &inline {
        let c = &chains[*k];
        // HELM position 1 is the `[ac]` cap, which has no residue.
        let ix = pos - 1 - usize::from(acetyl[*k]);
        let j = *c.residues.get(ix)?;
        if d.atoms[j].e != "Gly" {
            return None;
        }
        let prev = if ix > 0 { Some(c.residues[ix - 1]) } else if c.cyclic { c.residues.last().copied() } else { c.n_term };
        let next = if ix + 1 < c.len() { Some(c.residues[ix + 1]) } else if c.cyclic { c.residues.first().copied() } else { c.c_term };
        // A terminus beside the inline residue goes: its cap is the
        // residue's own H (as the full build has it).
        let prev = match prev {
            Some(t) if Some(t) == c.n_term => {
                remove.push(t);
                None
            }
            x => x,
        };
        let next = match next {
            Some(t) if Some(t) == c.c_term => {
                remove.push(t);
                None
            }
            x => x,
        };
        let m = inline_monomer(smiles)?;
        let built = m.build().ok()?;
        graft(&mut d, j, built, prev, next, bond_length, step, c)?;
        remove.push(j);
    }
    d.remove(remove);
    // The same molecule as every atom of the HELM, and Copy As HELM reads it.
    if d.analyze().formula() != full.analyze().formula() {
        return None;
    }
    let read = crate::helm_read::helm_of(&d).ok()?;
    let again = crate::helm_build::structure(&read, crate::monomers::global()).ok()?;
    if again.analyze().formula() != full.analyze().formula() {
        return None;
    }
    // Every library residue reads back as itself: a residue label next to
    // drawn atoms is read through its nickname, which has no stereo, so a
    // D residue (`dA`) would copy as its L form; such a chain keeps every
    // atom drawn (and its configuration) until labels are read with their
    // library structure.
    let back = Helm::parse(&read).ok()?;
    if back.polymers.len() != h.polymers.len() {
        return None;
    }
    for (p, q) in h.polymers.iter().zip(&back.polymers) {
        let (a, b) = (p.expanded(crate::helm_build::MAX_MONOMERS).ok()?, q.expanded(crate::helm_build::MAX_MONOMERS).ok()?);
        if a.len() != b.len() || a.iter().zip(&b).any(|(x, y)| if is_inline_id(&x.id) { !y.id.contains("[*:") } else { x.id != y.id }) {
            return None;
        }
    }
    Some(d)
}

/// Grafts the atoms of inline monomer `built` in place of placeholder
/// residue `j`: its R1 atom bonded to `prev`, its R2 atom to `next`, laid
/// along the chain and the residues after it moved on to make room. The
/// placeholder itself is left for the caller to remove.
#[allow(clippy::too_many_arguments)]
fn graft(d: &mut Doc, j: usize, built: &crate::monomers::Built, prev: Option<usize>, next: Option<usize>, bond_length: f32, step: f32, c: &biopoly::Chain) -> Option<()> {
    let x = &built.doc;
    let caps: HashSet<usize> = built.attach.iter().map(|a| a.1).collect();
    let r_atom = |r: u8| built.attach.iter().find(|a| a.0 == r).map(|a| a.2);
    let (a1, a2) = (r_atom(1), r_atom(2));
    if (a1.is_none() && prev.is_some()) || (a2.is_none() && next.is_some()) {
        return None;
    }
    let lengths: Vec<f32> = x.bonds.iter().map(|b| (x.atoms[b.0].p - x.atoms[b.1].p).length()).filter(|l| *l > 1e-3).collect();
    let mean = if lengths.is_empty() { 1. } else { lengths.iter().sum::<f32>() / lengths.len() as f32 };
    let scale = bond_length / mean.max(1e-3);
    // Along the chain: R1 → R2 points the way the chain runs.
    let way = match (prev, next) {
        (Some(p), Some(n)) => d.atoms[n].p - d.atoms[p].p,
        (Some(p), None) => d.atoms[j].p - d.atoms[p].p,
        (None, Some(n)) => d.atoms[n].p - d.atoms[j].p,
        _ => vec2(1., 0.),
    };
    let way = if way.length() > 1e-3 { way.normalized() } else { vec2(1., 0.) };
    let body: Vec<usize> = (0..x.atoms.len()).filter(|i| !caps.contains(i)).collect();
    let centre = body.iter().map(|&i| x.atoms[i].p).fold(V::ZERO, |s, p| s + p) / body.len().max(1) as f32;
    let (from, to) = match (a1, a2) {
        (Some(a), Some(b)) => (x.atoms[a].p, x.atoms[b].p),
        (Some(a), None) => (x.atoms[a].p, centre),
        (None, Some(b)) => (centre, x.atoms[b].p),
        (None, None) => return None,
    };
    let inner = to - from;
    let inner = if inner.length() > 1e-3 { inner.normalized() } else { vec2(1., 0.) };
    // Rotation taking `inner` onto `way`.
    let (cos, sin) = (inner.x * way.x + inner.y * way.y, inner.x * way.y - inner.y * way.x);
    let rot = |v: V| vec2(v.x * cos - v.y * sin, v.x * sin + v.y * cos);
    let mid = (from + to) * 0.5;
    let local: Vec<V> = body.iter().map(|&i| rot((x.atoms[i].p - mid) * scale)).collect();
    // Room: how far the atoms reach along the chain beyond the residue.
    let (lo, hi) = local.iter().map(|v| v.dot(way)).fold((0f32, 0f32), |(l, h), a| (l.min(a), h.max(a)));
    let at = d.atoms[j].p - way * lo;
    let shift = (hi - lo) + step;
    // The residues after it (and the chain's C end) move on.
    if !c.cyclic {
        let ix = c.index_of(j)?;
        let mut later: Vec<usize> = c.residues[ix + 1..].to_vec();
        later.extend(c.c_term);
        // Their own side-chain bridges and drawn atoms stay with them only
        // when they are residues of this chain (the paste has no others).
        for i in later {
            d.atoms[i].p += way * shift;
        }
    }
    let mut map: HashMap<usize, usize> = HashMap::new();
    for (k, &i) in body.iter().enumerate() {
        let mut a = x.atoms[i].clone();
        a.p = at + local[k];
        a.map = 0;
        let n = d.atoms.len();
        d.atoms.push(a);
        map.insert(i, n);
    }
    for (bi, b) in x.bonds.iter().enumerate() {
        if let (Some(&p), Some(&q)) = (map.get(&b.0), map.get(&b.1)) {
            d.bonds.push(crate::model::Bond(p, q, b.2));
            let m = x.meta(bi);
            if m != Default::default() {
                *d.meta_mut(d.bonds.len() - 1) = m
            }
        }
    }
    // The backbone bonds: the N side first in the neighbour's bond list is
    // already so for `prev` (its bond to the placeholder came first); the
    // bond to `next` goes where the placeholder's was, so `next` keeps its
    // N side first.
    if let Some(p) = prev {
        let k = d.find(p, j)?;
        let b = &mut d.bonds[k];
        if b.0 == j {
            b.0 = map[&a1?]
        } else {
            b.1 = map[&a1?]
        }
    }
    if let Some(n) = next {
        let k = d.find(n, j)?;
        let b = &mut d.bonds[k];
        if b.0 == j {
            b.0 = map[&a2?]
        } else {
            b.1 = map[&a2?]
        }
    }
    Some(())
}

// ---------------------------------------------------------------- writing

use crate::monomer_write::{End, Link, Plan, Unit as Node};

fn find(parent: &mut [usize], x: usize) -> usize {
    let mut r = x;
    while parent[r] != r {
        r = parent[r]
    }
    let mut x = x;
    while parent[x] != r {
        let next = parent[x];
        parent[x] = r;
        x = next
    }
    r
}

fn union(parent: &mut [usize], a: usize, b: usize) {
    let (ra, rb) = (find(parent, a), find(parent, b));
    if ra != rb {
        parent[ra.max(rb)] = ra.min(rb)
    }
}

fn carbonyl(e: &Doc, c: usize) -> bool {
    e.atoms[c].e == "C" && e.bonds.iter().any(|b| (b.0 == c || b.1 == c) && crate::model::bond_order(b.2) == 2. && e.atoms[b.0 + b.1 - c].e == "O")
}

/// The point an amide bond takes on each side: (R at `a`, R at `b`), R1
/// on the nitrogen and R2 on the carbonyl carbon; `None` for any other bond.
fn amide(e: &Doc, a: usize, b: usize) -> Option<(u8, u8)> {
    match (e.atoms[a].e.as_str(), e.atoms[b].e.as_str()) {
        ("N", "C") if carbonyl(e, b) => Some((1, 2)),
        ("C", "N") if carbonyl(e, a) => Some((2, 1)),
        _ => None,
    }
}

/// R17-1: the plan of nodes for a peptide `group` whose residues are
/// library (or carried) monomers and whose other atoms are inline-SMILES
/// residues: atoms between residues (a pasted inline residue) or atoms
/// drawn on a residue (that residue and the atoms are one inline residue).
/// Every bond leaving an inline residue must be a backbone amide (R1 at its
/// nitrogen, R2 at its carbonyl carbon), as Copy As HELM reads such a piece
/// (`helm_read::inline_residue`). `None` for anything else (the text-label
/// form is written): `?`, BLOBs, nucleotides, rings, no residue label, or no
/// inline residue at all (`monomer_write`'s own plan has those).
pub(crate) fn plan(d: &Doc, group: &[usize]) -> Option<Plan> {
    if group.is_empty() || group.len() > 4000 || crate::monomer_write::from_text_labels(d, group) {
        return None;
    }
    let mut ids = group.to_vec();
    ids.sort_unstable();
    ids.dedup();
    if !ids.iter().any(|&j| biopoly::is_residue(d, j)) || ids.iter().any(|&j| crate::blob::is_blob(d, j) || crate::helm_extra::is_unknown(d, j)) {
        return None;
    }
    let sub = d.subset(&ids);
    let n = sub.atoms.len();
    let residue: Vec<bool> = (0..n).map(|i| biopoly::is_residue(&sub, i)).collect();
    if (0..n).any(|i| residue[i] && biopoly::residue_kind(&sub.atoms[i].e) != Some(PolymerType::Peptide)) {
        return None;
    }
    let chains = biopoly::chains(&sub);
    if chains.iter().any(|c| c.cyclic || c.kind != PolymerType::Peptide) {
        return None;
    }
    // Termini drawn on residues: atom → (residue, at the N end).
    let mut terminus: HashMap<usize, (usize, bool)> = HashMap::new();
    for c in &chains {
        if let (Some(t), Some(&r)) = (c.n_term, c.residues.first()) {
            terminus.insert(t, (r, true));
        }
        if let (Some(t), Some(&r)) = (c.c_term, c.residues.last()) {
            terminus.insert(t, (r, false));
        }
    }
    let (mut e, origin) = crate::labels::expand_all(&sub)?;
    // A residue with atoms drawn on it keeps its monomer's configuration in
    // the inline SMILES, as Copy As HELM reads it (`helm_read`, verify-17).
    let residues: Vec<usize> = (0..n).filter(|&i| residue[i]).collect();
    crate::residue_expand::configure(&mut e, &sub, &origin, &residues);
    // The bonds of the expansion between the atoms of drawing atoms x, y.
    let between = |x: usize, y: usize| -> Vec<(usize, usize)> {
        e.bonds
            .iter()
            .filter_map(|b| {
                let (ox, oy) = (*origin.get(b.0)?, *origin.get(b.1)?);
                if (ox, oy) == (x, y) {
                    Some((b.0, b.1))
                } else if (ox, oy) == (y, x) {
                    Some((b.1, b.0))
                } else {
                    None
                }
            })
            .collect()
    };
    // Which residue ends are free for a backbone bond to drawn atoms.
    let free_end = |r: usize, point: u8| {
        chains.iter().any(|c| match point {
            1 => c.residues.first() == Some(&r) && c.n_term.is_none(),
            _ => c.residues.last() == Some(&r) && c.c_term.is_none(),
        })
    };
    // Units: drawn atoms joined; a residue with atoms drawn on it (not by a
    // backbone amide at a free end) joins them.
    let mut parent: Vec<usize> = (0..n).collect();
    for b in &sub.bonds {
        let (x, y) = (b.0, b.1);
        if terminus.contains_key(&x) || terminus.contains_key(&y) {
            continue;
        }
        match (residue[x], residue[y]) {
            (false, false) => union(&mut parent, x, y),
            (true, true) => {}
            _ => {
                let (r, a) = if residue[x] { (x, y) } else { (y, x) };
                let backbone = match between(r, a)[..] {
                    [(er, ea)] => amide(&e, er, ea).is_some_and(|(pr, _)| free_end(r, pr)),
                    _ => false,
                };
                if !backbone {
                    union(&mut parent, r, a)
                }
            }
        }
    }
    // A residue's terminus goes with it into an inline residue.
    let mut classes: HashMap<usize, Vec<usize>> = HashMap::new();
    for i in 0..n {
        if !terminus.contains_key(&i) {
            let c = find(&mut parent, i);
            classes.entry(c).or_default().push(i)
        }
    }
    let inline_class = |c: &[usize]| c.iter().any(|&i| !residue[i]);
    for (t, (r, _)) in terminus.clone() {
        let c = find(&mut parent, r);
        if classes.get(&c).is_some_and(|m| inline_class(m)) {
            classes.get_mut(&c)?.push(t);
            terminus.remove(&t);
            union(&mut parent, t, r);
        }
    }
    let mut members: Vec<Vec<usize>> = classes.into_values().collect();
    members.sort_by_key(|m| m.iter().min().copied());
    if !members.iter().any(|m| inline_class(m)) || members.len() > 2000 {
        return None;
    }
    let mut unit_of: HashMap<usize, usize> = HashMap::new();
    for (k, m) in members.iter().enumerate() {
        for &i in m {
            unit_of.insert(i, k);
        }
    }
    let lib = crate::monomers::global();
    let carried: std::cell::OnceCell<Vec<crate::monomer_libs::Entry>> = Default::default();
    let mut plan = Plan::default();
    // Per unit: (node, inline cuts (inside atom of e, R, outside atom of e)).
    let mut cuts: Vec<Vec<(usize, u8, usize)>> = vec![];
    for m in &members {
        if inline_class(m) {
            let set: HashSet<usize> = m.iter().copied().collect();
            let atoms: Vec<usize> = (0..e.atoms.len()).filter(|&x| origin.get(x).is_some_and(|o| set.contains(o)) && e.atoms[x].e != "H").collect();
            let inside: HashSet<usize> = atoms.iter().copied().collect();
            let mut mine: Vec<(usize, u8, usize)> = vec![];
            for b in &e.bonds {
                let (a, o) = match (inside.contains(&b.0), inside.contains(&b.1)) {
                    (true, false) => (b.0, b.1),
                    (false, true) => (b.1, b.0),
                    _ => continue,
                };
                if e.atoms[o].e == "H" {
                    continue;
                }
                let (r, _) = amide(&e, a, o)?;
                if mine.iter().any(|x| x.1 == r) {
                    return None;
                }
                mine.push((a, r, o));
            }
            if mine.is_empty() {
                return None;
            }
            let ends: Vec<(usize, u8)> = mine.iter().map(|x| (x.0, x.1)).collect();
            let smiles = crate::helm_read::inline_smiles(&e, &atoms, &ends)?;
            // Where it was drawn: on its residue, else on its backbone (amid
            // the atoms that bond to its neighbours), so the node sits in
            // the row of its chain and not among its side chain's atoms.
            let rs: Vec<usize> = m.iter().copied().filter(|&i| residue[i]).collect();
            let ends_at: Vec<V> = mine.iter().filter_map(|x| origin.get(x.0)).map(|&o| sub.atoms[o].p).collect();
            let p = match rs[..] {
                [r] => sub.atoms[r].p,
                _ if !ends_at.is_empty() => ends_at.iter().fold(V::ZERO, |s, p| s + *p) / ends_at.len() as f32,
                _ => m.iter().map(|&i| sub.atoms[i].p).fold(V::ZERO, |s, p| s + p) / m.len() as f32,
            };
            let atom = match rs[..] {
                [r] => Some(ids[r]),
                _ => None,
            };
            plan.units.push(Node { m: None, atom, p, residue: None, text: smiles.clone(), smiles: Some(smiles) });
            cuts.push(mine);
        } else {
            let [j] = m[..] else { return None };
            let label = sub.atoms[j].e.as_str();
            let mono = match crate::residue_lib::monomer_of(label).filter(|m| m.polymer == PolymerType::Peptide) {
                Some(m) => m.clone(),
                None => {
                    let carried = carried.get_or_init(|| crate::monomer_libs::carried(d));
                    crate::monomer_form::carried_residue(d, ids[j], carried)?.1
                }
            };
            if !mono.has_r(1) || !mono.has_r(2) || mono.build().is_err() {
                return None;
            }
            let text = crate::residue_lib::shown(d, ids[j]).unwrap_or_else(|| label.to_string());
            plan.units.push(Node { m: Some(mono), atom: Some(ids[j]), p: sub.atoms[j].p, residue: None, text, smiles: None });
            cuts.push(vec![]);
        }
    }
    let step = biopoly::step(d);
    // Links from the inline residues' cuts (once per pair).
    for (u, mine) in cuts.iter().enumerate() {
        for &(a_in, r, o) in mine {
            let v = *unit_of.get(origin.get(o)?)?;
            let (_, ro) = amide(&e, a_in, o)?;
            if plan.units[v].smiles.is_some() && v < u {
                continue;
            }
            let (a, ra, b, rb) = if r == 2 { (u, r, v, ro) } else { (v, ro, u, r) };
            plan.links.push(Link { a, ra, b, rb, conn: "Staggered" });
        }
    }
    // Bonds between two library residues.
    for (k, b) in sub.bonds.iter().enumerate() {
        let (x, y) = (b.0, b.1);
        if !(residue[x] && residue[y]) {
            continue;
        }
        let (Some(&ux), Some(&uy)) = (unit_of.get(&x), unit_of.get(&y)) else { continue };
        if ux == uy || plan.units[ux].smiles.is_some() || plan.units[uy].smiles.is_some() {
            continue;
        }
        if b.2 != 1 {
            return None;
        }
        let ra = crate::bio_forms::point_of(&sub, &chains, x, k)?;
        let rb = crate::bio_forms::point_of(&sub, &chains, y, k)?;
        let conn = if biopoly::bridge_points(&sub, k).is_some() || ra >= 3 || rb >= 3 || !matches!((ra, rb), (1, 2) | (2, 1)) { "Bridged" } else { "Staggered" };
        plan.links.push(Link { a: ux, ra, b: uy, rb, conn });
        if sub.meta(k).also.is_some() {
            return None;
        }
    }
    // Termini of library residues: a cap monomer (Ac, NH2) or a terminus.
    let mut termini: Vec<(usize, (usize, bool))> = terminus.iter().map(|(&t, &x)| (t, x)).collect();
    termini.sort_unstable();
    for (t, (r, n_end)) in termini {
        let u = *unit_of.get(&r)?;
        let label = sub.atoms[t].e.as_str();
        let point = if n_end { 1 } else { 2 };
        match (label, n_end) {
            ("Ac", true) | ("NH2", false) => {
                let (sym, has, lacks) = if n_end { ("ac", 2, 1) } else { ("am", 1, 2) };
                let m = lib.find(PolymerType::Peptide, sym).filter(|m| m.has_r(has) && !m.has_r(lacks))?.clone();
                plan.units.push(Node { text: m.symbol.clone(), m: Some(m), atom: Some(ids[t]), p: sub.atoms[t].p, residue: None, smiles: None });
                let c = plan.units.len() - 1;
                let (a, ra, b, rb) = if n_end { (c, 2, u, 1) } else { (u, 2, c, 1) };
                plan.links.push(Link { a, ra, b, rb, conn: "Staggered" });
            }
            _ => {
                let cap = plan.units[u].m.as_ref()?.caps.iter().find(|x| x.0 == point)?.1.clone();
                if crate::monomer_write::cap_label(&cap) != label {
                    return None;
                }
                plan.ends.push(End { unit: u, r: point, cap, p: sub.atoms[t].p, atom: Some(ids[t]), terminus: true });
            }
        }
    }
    // Every point at most once, and only points the monomer has.
    let mut used: HashSet<(usize, u8)> = HashSet::new();
    for l in &plan.links {
        for (u, r) in [(l.a, l.ra), (l.b, l.rb)] {
            if plan.units[u].m.as_ref().is_some_and(|m| !m.has_r(r)) || !used.insert((u, r)) {
                return None;
            }
        }
    }
    for x in &plan.ends {
        if !used.insert((x.unit, x.r)) {
            return None;
        }
    }
    // Free points of library monomers: a hidden terminus at a backbone end,
    // else an unlinked branch.
    let mut free = vec![];
    for (u, unit) in plan.units.iter().enumerate() {
        let Some(m) = &unit.m else { continue };
        for (r, cap) in &m.caps {
            if used.contains(&(u, *r)) {
                continue;
            }
            let terminus = *r <= 2;
            if terminus && !matches!(cap.as_str(), "H" | "O") {
                return None;
            }
            let off = match r {
                1 => vec2(-step, 0.),
                2 => vec2(step, 0.),
                _ => vec2(0., -step),
            };
            free.push(End { unit: u, r: *r, cap: cap.clone(), p: unit.p + off, atom: None, terminus });
        }
    }
    plan.ends.extend(free);
    // Residue numbers along each backbone (R2 → R1), from its first unit.
    let next_of: HashMap<usize, usize> = plan.links.iter().filter(|l| (l.ra, l.rb) == (2, 1)).map(|l| (l.a, l.b)).collect();
    let has_prev: HashSet<usize> = next_of.values().copied().collect();
    for start in 0..plan.units.len() {
        if has_prev.contains(&start) {
            continue;
        }
        let (mut u, mut k) = (start, 1);
        let mut seen = HashSet::new();
        while seen.insert(u) {
            plan.units[u].residue = Some(k);
            k += 1;
            match next_of.get(&u) {
                Some(&v) => u = v,
                None => break,
            }
        }
    }
    Some(plan)
}

/// The inline-SMILES monomer node, in the shape of fixture 41h's: no
/// structure inside, the SMILES as label and `monomerSymbol`, empty
/// formula, attachments, name and natural analog, polymer type 4, type 2
/// (backbone), `monomerInline` 0. In a chain (where ChemDraw's paste split
/// it off) it also has the chain's `ResidueID`, `BondOrdering` (its bonds
/// in R order: the R numbers are its SMILES's `[*:n]` points in order) and
/// residue annotation, as every monomer node of a chain has.
#[allow(clippy::too_many_arguments)]
pub(crate) fn inline_node(smiles: &str, id: usize, ports: &[(u8, usize)], residue: Option<usize>, annotated: bool, p: V, pos: &dyn Fn(V) -> String, next: &mut usize) -> String {
    let text = crate::files::escape(smiles);
    let number = residue.map(|n| format!(r#" ResidueID="{n}""#)).unwrap_or_default();
    let order = if ports.is_empty() { String::new() } else { format!(r#" BondOrdering="{}""#, ports.iter().map(|x| x.1.to_string()).collect::<Vec<_>>().join(" ")) };
    let mut s = format!(r#"<n id="{id}" p="{}" NodeType="Monomer" ExternalConnectionType="Peptide"{number}{order}>"#, pos(p));
    s += &format!(r#"<t p="{}" LabelJustification="Center" Justification="Center" LabelAlignment="Center"><s font="3" size="10">{text}</s></t>"#, pos(p));
    let mut tag = |kind: &str, name: &str, value: Option<String>| {
        let v = value.map(|v| format!(r#" Value="{}""#, crate::files::escape(&v))).unwrap_or_default();
        s += &format!(r#"<objecttag id="{}" TagType="{kind}" Visible="no" Name="{name}"{v}/>"#, *next);
        *next += 1;
    };
    tag("String", "monomerFormula", None);
    tag("String", "monomerAttachments", None);
    tag("String", "monomerSymbol", Some(smiles.to_string()));
    tag("String", "monomerCreatedDate", None);
    tag("String", "monomerNaturalAnalog", None);
    tag("Long", "monomerPolymerType", Some(crate::monomer_form::polymer_code(PolymerType::Peptide).to_string()));
    tag("String", "monomerName", None);
    tag("Long", "monomerType", Some(crate::monomer_form::role_code(Role::Backbone).to_string()));
    tag("Long", "monomerInline", Some("0".into()));
    if let Some(n) = residue.filter(|_| !annotated) {
        s += &format!(r#"<annotation Keyword="Residue" Content="{n}"/>"#);
    }
    s + "</n>"
}

/// Whether fragment `xml` (an [`plan`] chain) reads back as the drawing:
/// its HELM is the group's Copy As HELM, builds the group's formula, and
/// pasted again (as the reader does) copies as that HELM once more.
pub(crate) fn reads_back(d: &Doc, group: &[usize], xml: &str) -> bool {
    let Ok(doc) = roxmltree::Document::parse(xml) else { return false };
    let f = doc.root_element();
    if !crate::monomer_form::is_form(f) {
        return false;
    }
    let Ok((helm, _)) = crate::monomer_form::helm_of(f) else { return false };
    let mut ids = group.to_vec();
    ids.sort_unstable();
    ids.dedup();
    let sub = d.subset(&ids);
    if crate::biopolymer::helm_text(&sub).ok().as_deref() != Some(helm.as_str()) {
        return false;
    }
    let Ok(built) = crate::helm_build::structure(&helm, crate::monomers::global()) else { return false };
    if built.analyze().formula() != crate::labels::expanded(&sub).analyze().formula() {
        return false;
    }
    let shell = Doc { display: d.display.clone(), monomers: d.monomers.clone(), style: d.style, ..Default::default() };
    let Ok((pasted, _)) = crate::residue_lib::paste(&helm, &shell) else { return false };
    crate::biopolymer::helm_text(&pasted).ok().as_deref() == Some(helm.as_str())
}
