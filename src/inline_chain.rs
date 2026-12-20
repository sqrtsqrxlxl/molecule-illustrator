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
//! inline node per such residue (`crate::inline_node`, since R19-1 with the
//! residue's structure inside), and `crate::monomer_form` reads the node
//! back into the same atoms.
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
    crate::helm_read::canonical_smiles(&d).ok()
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
/// inline residue other than a ring closure, or when the drawing would not
/// be the HELM's molecule (the caller then draws every atom, as before).
/// A head-to-tail ring (R18-2: `1:R1-n:R2`, cyclosporin-type rings of
/// N-methyl residues) is drawn as a ring of residues with each inline
/// residue's atoms in its place on a circle made wide enough for them.
pub fn paste(h: &Helm, target: &Doc, full: &Doc, step: f32) -> Option<Doc> {
    paste_mapped(h, target, full, step).map(|x| x.0)
}

/// [`paste`], with the residue atom of each HELM position (per polymer,
/// 0-based; `None` for an inline residue or a cap): R18-1, Contract
/// Residues bonds the groups drawn on library residues to them.
pub(crate) fn paste_mapped(h: &Helm, target: &Doc, full: &Doc, step: f32) -> Option<(Doc, Vec<Vec<Option<usize>>>)> {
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
    let mut lens: Vec<usize> = vec![];
    for (k, p) in h.polymers.iter().enumerate() {
        let flat = p.expanded(crate::helm_build::MAX_MONOMERS).ok()?;
        lens.push(flat.len());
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
        // An `[ac]` / `[am]` at a chain end is the chain's Ac / NH2 terminus
        // (verify-17: any capped chain was drawn atom by atom, so never
        // written in the monomer form). Verify-20: next to an inline residue
        // too, bonded to the residue's R1 / R2 atom (Ac-Hcha-G-dA-NH2 was
        // drawn atom by atom); the checks below keep the full-atom drawing
        // when that does not read back. Caps anywhere else are left to the
        // full-atom drawing.
        let n = flat.len();
        let cap = |i: usize, id: &str| n > 1 && flat.get(i).is_some_and(|e| e.id == id);
        if flat.iter().enumerate().any(|(i, e)| matches!(e.id.as_str(), "ac" | "am") && !(i == 0 && e.id == "ac" || i + 1 == n && e.id == "am")) {
            return None;
        }
        acetyl.push(cap(0, "ac"));
    }
    let at_inline = |id: &str, pos: &str| h.polymers.iter().position(|p| p.id == id).is_some_and(|k| inline.iter().any(|x| x.0 == k && pos.parse() == Ok(x.1)));
    // A polymer's own head-to-tail closure (R18-2) is the ring itself, not
    // a link to the inline residue's atoms.
    let closure = |c: &crate::helm::Connection| {
        let Some(k) = h.polymers.iter().position(|p| p.id == c.from) else { return false };
        let n = lens[k].to_string();
        let ends = [(c.from_pos.as_str(), c.from_r.as_str()), (c.to_pos.as_str(), c.to_r.as_str())];
        c.from == c.to && lens[k] >= 3 && (ends == [("1", "R1"), (n.as_str(), "R2")] || ends == [(n.as_str(), "R2"), ("1", "R1")])
    };
    if h.connections.iter().any(|c| !closure(c) && (at_inline(&c.from, &c.from_pos) || at_inline(&c.to, &c.to_pos))) {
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
    // A ring with inline residues: the residues on a circle wide enough for
    // the inline residues' atoms (R18-2).
    for (k, c) in chains.iter().enumerate() {
        if !c.cyclic || !inline.iter().any(|x| x.0 == k) {
            continue;
        }
        let mut arcs = vec![step; c.len()];
        for (_, pos, smiles) in inline.iter().filter(|x| x.0 == k) {
            let ix = pos.checked_sub(1)?;
            let m = inline_monomer(smiles)?;
            *arcs.get_mut(ix)? = extent(m.build().ok()?, bond_length)? + step;
        }
        ring_layout(&mut d, c, &arcs, step);
    }
    let mut remove: Vec<usize> = vec![];
    // Placeholder → the (R1, R2) atoms grafted in its place.
    let mut grafted: HashMap<usize, (Option<usize>, Option<usize>)> = HashMap::new();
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
        // residue's own H (as the full build has it). An `[ac]` / `[am]`
        // cap's terminus stays, bonded to the residue's R1 / R2 atom.
        let am = h.polymers[*k].expanded(crate::helm_build::MAX_MONOMERS).ok()?.last().is_some_and(|e| e.id == "am");
        let prev = match prev {
            Some(t) if Some(t) == c.n_term && !(acetyl[*k] && ix == 0) => {
                remove.push(t);
                None
            }
            x => x,
        };
        let next = match next {
            Some(t) if Some(t) == c.c_term && !(am && ix + 1 == c.len()) => {
                remove.push(t);
                None
            }
            x => x,
        };
        // Verify-18: a neighbour that is itself an inline residue grafted
        // already is its R2 (before) or R1 (after) atom, which took the
        // placeholder's bond to this one.
        let prev = prev.map(|p| grafted.get(&p).and_then(|g| g.1).unwrap_or(p));
        let next = next.map(|n| grafted.get(&n).and_then(|g| g.0).unwrap_or(n));
        let m = inline_monomer(smiles)?;
        let built = m.build().ok()?;
        let ends = graft(&mut d, j, built, prev, next, bond_length, step, c)?;
        grafted.insert(j, ends);
        remove.push(j);
    }
    // The library residue of each position, followed through the removal
    // by a temporary map number.
    let mut flats: Vec<usize> = vec![];
    for p in &h.polymers {
        flats.push(p.expanded(crate::helm_build::MAX_MONOMERS).ok()?.len());
    }
    let mut tags: Vec<(usize, usize, u16)> = vec![];
    for (k, &len) in flats.iter().enumerate() {
        for i in 0..len {
            if inline.iter().any(|x| x.0 == k && x.1 == i + 1) || (acetyl[k] && i == 0) {
                continue;
            }
            let Some(&j) = chains[k].residues.get(i - usize::from(acetyl[k])) else { continue };
            tags.push((k, i, d.atoms[j].map));
            d.atoms[j].map = u16::try_from(50000 + tags.len()).ok()?;
        }
    }
    d.remove(remove);
    let mut map: Vec<Vec<Option<usize>>> = flats.iter().map(|&len| vec![None; len]).collect();
    for (j, a) in d.atoms.iter_mut().enumerate() {
        if let Some(t) = (a.map as usize).checked_sub(50001).filter(|&t| t < tags.len()) {
            let (k, i, saved) = tags[t];
            map[k][i] = Some(j);
            a.map = saved;
        }
    }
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
        let same = |o: usize| a.iter().enumerate().all(|(i, x)| {
            let y = &b[(i + o) % b.len()];
            if is_inline_id(&x.id) { y.id.contains("[*:") } else { x.id == y.id }
        });
        // A ring reads from its first-drawn residue (R18-2: an inline
        // residue first in the HELM is drawn after the others), so it may
        // copy as the same ring started elsewhere.
        let ring = h.connections.iter().any(|c| c.from == p.id && closure(c));
        if a.len() != b.len() || a.is_empty() || !(0..if ring { a.len() } else { 1 }).any(same) {
            return None;
        }
    }
    Some((d, map))
}

/// Grafts the atoms of inline monomer `built` in place of placeholder
/// residue `j`: its R1 atom bonded to `prev`, its R2 atom to `next`, laid
/// along the chain and the residues after it moved on to make room. The
/// placeholder itself is left for the caller to remove. Returns the atoms
/// of `d` that are its R1 and R2 atoms.
#[allow(clippy::too_many_arguments)]
fn graft(d: &mut Doc, j: usize, built: &crate::monomers::Built, prev: Option<usize>, next: Option<usize>, bond_length: f32, step: f32, c: &biopoly::Chain) -> Option<(Option<usize>, Option<usize>)> {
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
    // In a ring that is not so: the first residue's bond to the second came
    // before the ring closure. A residue label beside drawn atoms is read
    // through its nickname, whose points follow its bonds in order (N side
    // first), so `prev`'s bond to the residue goes last and `next`'s first.
    if c.cyclic {
        if let Some(p) = prev {
            let k = d.find(p, map[&a1?])?;
            move_bond(d, k, false);
        }
        if let Some(n) = next {
            let k = d.find(n, map[&a2?])?;
            move_bond(d, k, true);
        }
    }
    Some((a1.and_then(|a| map.get(&a).copied()), a2.and_then(|a| map.get(&a).copied())))
}

/// Moves bond `k` (with its settings) to the front or the end of the bond
/// list; only its two atoms see their bonds in another order.
fn move_bond(d: &mut Doc, k: usize, front: bool) {
    let (b, m) = (d.bonds[k].clone(), d.meta(k));
    d.remove_bond(k);
    if front {
        if d.bond_meta.len() < d.bonds.len() {
            d.bond_meta.resize(d.bonds.len(), Default::default())
        }
        d.bonds.insert(0, b);
        d.bond_meta.insert(0, m);
    } else {
        d.bonds.push(b);
        let last = d.bonds.len() - 1;
        if m != Default::default() {
            *d.meta_mut(last) = m
        }
    }
}

/// How far the atoms of inline monomer `built` reach along its R1 → R2
/// axis, drawn at `bond_length` (as [`graft`] lays them).
fn extent(built: &crate::monomers::Built, bond_length: f32) -> Option<f32> {
    let x = &built.doc;
    let caps: HashSet<usize> = built.attach.iter().map(|a| a.1).collect();
    let r_atom = |r: u8| built.attach.iter().find(|a| a.0 == r).map(|a| a.2);
    let lengths: Vec<f32> = x.bonds.iter().map(|b| (x.atoms[b.0].p - x.atoms[b.1].p).length()).filter(|l| *l > 1e-3).collect();
    let mean = if lengths.is_empty() { 1. } else { lengths.iter().sum::<f32>() / lengths.len() as f32 };
    let scale = bond_length / mean.max(1e-3);
    let body: Vec<usize> = (0..x.atoms.len()).filter(|i| !caps.contains(i)).collect();
    let centre = body.iter().map(|&i| x.atoms[i].p).fold(V::ZERO, |s, p| s + p) / body.len().max(1) as f32;
    let (from, to) = match (r_atom(1), r_atom(2)) {
        (Some(a), Some(b)) => (x.atoms[a].p, x.atoms[b].p),
        (Some(a), None) => (x.atoms[a].p, centre),
        (None, Some(b)) => (centre, x.atoms[b].p),
        (None, None) => return None,
    };
    let axis = to - from;
    let axis = if axis.length() > 1e-3 { axis.normalized() } else { vec2(1., 0.) };
    let (lo, hi) = body.iter().map(|&i| (x.atoms[i].p - from).dot(axis) * scale).fold((f32::MAX, f32::MIN), |(l, h), a| (l.min(a), h.max(a)));
    (lo <= hi && (hi - lo).is_finite()).then_some((hi - lo).min(1e5))
}

/// Puts the residues of ring `c` on a circle, residue k taking `arcs[k]`
/// of its circumference, centred where `biopoly::layout` centres a ring.
fn ring_layout(d: &mut Doc, c: &biopoly::Chain, arcs: &[f32], step: f32) {
    let n = c.len();
    if n < 3 || arcs.len() != n {
        return;
    }
    let total: f32 = arcs.iter().sum::<f32>().max(step * n as f32);
    let r = (total / std::f32::consts::TAU).max(step);
    let first = d.atoms[c.residues[0]].p;
    let centre = first + vec2(0., r);
    let mut run = 0.;
    for (k, &i) in c.residues.iter().enumerate() {
        let mid = run + arcs[k] * 0.5;
        run += arcs[k];
        let a = mid / total * std::f32::consts::TAU - std::f32::consts::FRAC_PI_2 - arcs[0] * 0.5 / total * std::f32::consts::TAU;
        d.atoms[i].p = centre + vec2(a.cos(), a.sin()) * r;
    }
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

/// Verify-18: whether expansion bond `a`–`b` is a peptide bond between two
/// amino acids' backbones: an amide whose nitrogen is an α-nitrogen
/// (N–Cα–C=O) and whose carbonyl carbon is a backbone carbonyl
/// (O=C–Cα–N), as `helm_read::backbone_cut` reads it. A carbamate (Boc,
/// Fmoc) or an ester on a side chain is none.
fn backbone_amide(e: &Doc, a: usize, b: usize) -> bool {
    let Some((ra, _)) = amide(e, a, b) else { return false };
    let (n, c) = if ra == 1 { (a, b) } else { (b, a) };
    let near = |x: usize| -> Vec<usize> { e.bonds.iter().filter(|q| q.0 == x || q.1 == x).map(|q| q.0 + q.1 - x).filter(|&y| e.atoms[y].e != "H").collect() };
    let alpha_n = near(n).into_iter().any(|ca| ca != c && e.atoms[ca].e == "C" && near(ca).into_iter().any(|z| z != n && carbonyl(e, z)));
    let backbone_c = near(c).into_iter().any(|ca| ca != n && e.atoms[ca].e == "C" && near(ca).into_iter().any(|z| z != c && e.atoms[z].e == "N"));
    alpha_n && backbone_c
}

/// R23-1 (X9d): whether `group` (drawn without residue labels) is a chain
/// of inline residues only, as Paste Special ▸ HELM draws one and as Copy
/// As HELM reads it back: one linear peptide (no connection, no branch, so
/// no ring: a 2,5-diketopiperazine such as tadalafil copies as a cyclic
/// chain and stays a small molecule) whose units are inline residues and
/// the `[ac]` / `[am]` caps, at least one inline residue. ChemDraw keeps such
/// a chain as monomer nodes (Paste Special ▸ HELM of
/// `PEPTIDE1{[NMeAla].[NMeLeu]}`); Bondpaper wrote its atoms, so the file
/// opened in ChemDraw as a small molecule. A molecule Copy As HELM does not
/// read as such a chain (every small molecule of the dictionary and the
/// InChI corpus) is never one; a quick look for a drawn amide or the two cap
/// labels comes first, so a save reads no other drawing.
pub(crate) fn inline_only(d: &Doc, group: &[usize]) -> bool {
    if group.len() < 3 || group.len() > 600 {
        return false;
    }
    let inside: HashSet<usize> = group.iter().copied().collect();
    if inside.iter().any(|&j| biopoly::is_residue(d, j) || crate::blob::is_blob(d, j) || crate::helm_extra::is_unknown(d, j)) {
        return false;
    }
    let carbonyl = |c: usize| d.atoms[c].e == "C" && d.bonds.iter().any(|b| (b.0 == c || b.1 == c) && crate::model::bond_order(b.2) == 2. && d.atoms[b.0 + b.1 - c].e == "O");
    let amide = d.bonds.iter().any(|b| {
        inside.contains(&b.0) && inside.contains(&b.1) && crate::model::bond_order(b.2) == 1. && {
            let (x, y) = (b.0, b.1);
            (d.atoms[x].e == "N" && carbonyl(y)) || (d.atoms[y].e == "N" && carbonyl(x))
        }
    });
    let label = |t: &str| group.iter().any(|&j| d.atoms[j].e == t);
    let caps = label("Ac") && label("NH2");
    if !(amide || caps) {
        return false;
    }
    let mut ids = group.to_vec();
    ids.sort_unstable();
    ids.dedup();
    let Ok(text) = crate::biopolymer::helm_text(&d.subset(&ids)) else { return false };
    let Ok(h) = Helm::parse(&text) else { return false };
    let [p] = &h.polymers[..] else { return false };
    if p.kind != PolymerType::Peptide || !h.connections.is_empty() {
        return false;
    }
    let Ok(flat) = p.expanded(crate::helm_build::MAX_MONOMERS) else { return false };
    let last = flat.len() - 1;
    flat.iter().any(|e| is_inline_id(&e.id))
        && flat.iter().enumerate().all(|(k, e)| !e.branch && (matches!(e.id.as_str(), "ac" | "am") || is_inline_id(&e.id) && amino_acid_unit(&e.id, k == 0, k == last)))
}

/// Review-23: whether inline unit `id` of an [`inline_only`] chain is an
/// α-amino acid residue as a pasted chain of N-alkyl amino acids reads
/// back: its α-carbon (sp3) carries its nitrogen and its carbonyl carbon;
/// the nitrogen is at `[*:1]` (or, at the chain's start, a free amine) with
/// no other group than sp3 carbons (an N-alkyl, a ring back), and the
/// carbonyl is at `[*:2]` (or, at the chain's end, a free acid or the
/// aldehyde of a pasted chain's uncapped end). Copy As
/// HELM also reads peptidomimetic drugs as chains of inline units
/// (bortezomib as a pyrazinoyl and a Phe-boroLeu unit; saquinavir,
/// boceprevir, telaprevir, Boc- or Cbz-protected peptides, nitrile or
/// ketone ends), which are small molecules and keep their atoms.
fn amino_acid_unit(id: &str, first: bool, last: bool) -> bool {
    // (`id` is the SMILES, the HELM brackets around it already taken off.)
    let Ok(u) = Doc::from_smiles(id) else { return false };
    let n = u.atoms.len();
    let mut adj: Vec<Vec<(usize, f32)>> = vec![vec![]; n];
    for b in &u.bonds {
        let o = crate::model::bond_order(b.2);
        adj[b.0].push((b.1, o));
        adj[b.1].push((b.0, o));
    }
    let point = |r: u16| (0..n).find(|&i| u.atoms[i].e == "*" && u.atoms[i].map == r);
    if (0..n).any(|i| u.atoms[i].e == "*" && !matches!(u.atoms[i].map, 1 | 2)) {
        return false;
    }
    let (r1, r2) = (point(1), point(2));
    if r1.is_none() && !first || r2.is_none() && !last {
        return false;
    }
    let heavy = |i: usize| u.atoms[i].e != "H";
    let sp3_c = |i: usize| u.atoms[i].e == "C" && u.atoms[i].q == 0 && adj[i].iter().all(|&(_, o)| o == 1.);
    let single = |a: usize, b: usize| adj[a].iter().any(|&(x, o)| x == b && o == 1.);
    // The nitrogen: at `[*:1]` or free; its other groups sp3 carbons.
    let amine = |x: usize, alpha: usize| {
        u.atoms[x].e == "N"
            && u.atoms[x].q == 0
            && single(x, alpha)
            && adj[x].iter().filter(|&&(y, _)| heavy(y)).count() <= 3
            && adj[x].iter().all(|&(y, o)| o == 1. && (Some(y) == r1 || y == alpha || !heavy(y) || sp3_c(y)))
            && (r1.is_none() || adj[x].iter().any(|&(y, _)| Some(y) == r1))
    };
    // The carbonyl: =O, the α-carbon and `[*:2]`; at the chain's end a
    // free acid, or the bare C=O (an aldehyde) a pasted chain ends with
    // (Paste Special ▸ HELM caps an inline unit's free R2 with H).
    let carbonyl = |c: usize, alpha: usize| {
        let others: Vec<(usize, f32)> = adj[c].iter().copied().filter(|&(y, _)| y != alpha && heavy(y)).collect();
        let oxo = |&(y, o): &(usize, f32)| o == 2. && u.atoms[y].e == "O";
        let end = |&(y, o): &(usize, f32)| {
            o == 1.
                && match r2 {
                    Some(r) => y == r,
                    None => u.atoms[y].e == "O" && matches!(u.atoms[y].q, 0 | -1) && adj[y].iter().filter(|&&(z, _)| heavy(z)).count() == 1,
                }
        };
        u.atoms[c].e == "C"
            && u.atoms[c].q == 0
            && single(c, alpha)
            && match others[..] {
                [a, b] => oxo(&a) && end(&b) || oxo(&b) && end(&a),
                [a] => r2.is_none() && oxo(&a),
                _ => false,
            }
    };
    (0..n).filter(|&a| sp3_c(a)).any(|a| {
        let near: Vec<usize> = adj[a].iter().map(|&(y, _)| y).collect();
        near.iter().any(|&x| amine(x, a)) && near.iter().any(|&c| carbonyl(c, a))
    })
}

/// R17-1: the plan of nodes for a peptide `group` whose residues are
/// library (or carried) monomers and whose other atoms are inline-SMILES
/// residues: atoms between residues (a pasted inline residue) or atoms
/// drawn on a residue (that residue and the atoms are one inline residue).
/// Every bond leaving an inline residue must be a backbone amide (R1 at its
/// nitrogen, R2 at its carbonyl carbon), as Copy As HELM reads such a piece
/// (`helm_read::inline_residue`). A head-to-tail ring (R18-2) starts where
/// Copy As HELM starts it and its closure is a `Cyclic` bond. `None` for
/// anything else (the text-label form is written): `?`, BLOBs, nucleotides,
/// no residue label, or no inline residue at all (`monomer_write`'s own
/// plan has those).
///
/// With `split` (verify-18), drawn atoms joined by a peptide bond between
/// two amino acids' backbones (`backbone_amide`) are two inline residues,
/// not one: two inline residues side by side, as Paste Special ▸ HELM draws
/// `[Boc-Ala].[Lys(Boc)].F`. `crate::monomer_write` tries the plan without
/// the split first.
///
/// With `caps` (R22-1, X9c), an `Ac` label on an inline residue's nitrogen
/// and an `NH2` label on its carbonyl carbon (Paste Special ▸ HELM draws an
/// `[ac]` / `[am]` next to an inline residue so) are cap monomer nodes
/// linked to the residue's node, as ChemDraw writes them (fixtures 41e,
/// 41h) and as [`crate::monomer_write`]'s own plan writes them beside
/// library residues; without, they are atoms of the residue. `None` with
/// `caps` when there is no such label.
///
/// R23-1 (X9d): with `bare` (the caller's [`inline_only`] answer), a group
/// with no residue label at all is planned: every unit an inline node (and
/// the `Ac` / `NH2` labels cap nodes). Without, such a group is `None`.
pub(crate) fn plan_with(d: &Doc, group: &[usize], split: bool, caps: bool, bare: bool) -> Option<Plan> {
    if group.is_empty() || group.len() > 4000 || crate::monomer_write::from_text_labels(d, group) {
        return None;
    }
    let mut ids = group.to_vec();
    ids.sort_unstable();
    ids.dedup();
    if !(bare || ids.iter().any(|&j| biopoly::is_residue(d, j))) || ids.iter().any(|&j| crate::blob::is_blob(d, j) || crate::helm_extra::is_unknown(d, j)) {
        return None;
    }
    let sub = d.subset(&ids);
    let n = sub.atoms.len();
    let residue: Vec<bool> = (0..n).map(|i| biopoly::is_residue(&sub, i)).collect();
    if (0..n).any(|i| residue[i] && biopoly::residue_kind(&sub.atoms[i].e) != Some(PolymerType::Peptide)) {
        return None;
    }
    let chains = biopoly::chains(&sub);
    if chains.iter().any(|c| c.kind != PolymerType::Peptide) {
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
    // R22-1 (X9c): cap labels on drawn atoms: (atom, at the N end).
    let mut cap_atoms: Vec<(usize, bool)> = vec![];
    if caps {
        for i in 0..n {
            let n_end = match sub.atoms[i].e.as_str() {
                "Ac" => true,
                "NH2" => false,
                _ => continue,
            };
            if residue[i] || terminus.contains_key(&i) {
                continue;
            }
            let at: Vec<&crate::model::Bond> = sub.bonds.iter().filter(|b| b.0 == i || b.1 == i).collect();
            let [b] = at[..] else { continue };
            let o = b.0 + b.1 - i;
            if b.2 == 1 && !residue[o] && !terminus.contains_key(&o) && sub.atoms[o].e == if n_end { "N" } else { "C" } {
                cap_atoms.push((i, n_end));
            }
        }
        if cap_atoms.is_empty() {
            return None;
        }
    }
    let is_cap = |i: usize| cap_atoms.iter().any(|c| c.0 == i);
    // R23-1: a chain drawn as atoms only has nothing to expand.
    let (mut e, origin) = match crate::labels::expand_all(&sub) {
        Some(x) => x,
        None if bare => (sub.clone(), (0..n).collect()),
        None => return None,
    };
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
        if terminus.contains_key(&x) || terminus.contains_key(&y) || is_cap(x) || is_cap(y) {
            continue;
        }
        match (residue[x], residue[y]) {
            (false, false) => {
                let peptide_bond = split && matches!(between(x, y)[..], [(ex, ey)] if backbone_amide(&e, ex, ey));
                if !peptide_bond {
                    union(&mut parent, x, y)
                }
            }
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
        if !terminus.contains_key(&i) && !is_cap(i) {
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
    // Verify-18: a chain whose every residue is inline (a methyl drawn on
    // the one library residue between two inline residues) has no residue
    // label once read back (Paste Special ▸ HELM of such a chain draws every
    // atom), so its second save would change form: it keeps the atoms.
    // R23-1: a group drawn without residue labels that reads as such a
    // chain ([`inline_only`]) is written so, and reads back so.
    if !bare && plan.units.iter().all(|u| u.smiles.is_some()) {
        return None;
    }
    // The cap labels' nodes, linked below from their residue's cut.
    for &(i, n_end) in &cap_atoms {
        let (sym, has, lacks) = if n_end { ("ac", 2, 1) } else { ("am", 1, 2) };
        let m = lib.find(PolymerType::Peptide, sym).filter(|m| m.has_r(has) && !m.has_r(lacks))?.clone();
        unit_of.insert(i, plan.units.len());
        plan.units.push(Node { text: m.symbol.clone(), m: Some(m), atom: Some(ids[i]), p: sub.atoms[i].p, residue: None, smiles: None });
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
    // Every cap node is linked to an inline residue's end.
    if cap_atoms.iter().any(|&(i, _)| unit_of.get(&i).is_none_or(|&u| !plan.links.iter().any(|l| l.a == u || l.b == u))) {
        return None;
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
        // A backbone link runs R2 → R1, as the numbering below follows it.
        let link = if (ra, rb) == (1, 2) { Link { a: uy, ra: rb, b: ux, rb: ra, conn } } else { Link { a: ux, ra, b: uy, rb, conn } };
        plan.links.push(link);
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
    // Rings (R18-2): every unit has one before it.
    if plan.units.iter().enumerate().any(|(u, x)| x.residue.is_none() && next_of.contains_key(&u)) {
        ring_order(&mut plan, &next_of, &sub)?;
    }
    Some(plan)
}

/// Numbers the units of each head-to-tail ring of `plan` from the monomer
/// Copy As HELM starts the ring with (`helm_read` starts a ring at its
/// first-drawn monomer, and the reader of the monomer form starts it at
/// residue 1), and makes the link from the last unit back to it `Cyclic`.
fn ring_order(plan: &mut Plan, next_of: &HashMap<usize, usize>, sub: &Doc) -> Option<()> {
    let helm = Helm::parse(&crate::biopolymer::helm_text(sub).ok()?).ok()?;
    let token = |u: &Node| u.smiles.clone().or_else(|| u.m.as_ref().map(|m| m.symbol.clone())).unwrap_or_default();
    let mut taken: HashSet<usize> = HashSet::new();
    for start in 0..plan.units.len() {
        if plan.units[start].residue.is_some() || !next_of.contains_key(&start) || taken.contains(&start) {
            continue;
        }
        let mut ring = vec![start];
        let mut u = start;
        loop {
            u = *next_of.get(&u)?;
            if u == start {
                break;
            }
            if ring.contains(&u) || ring.len() > 4000 {
                return None;
            }
            ring.push(u);
        }
        let n = ring.len();
        if n < 3 {
            return None;
        }
        taken.extend(ring.iter().copied());
        let tokens: Vec<String> = ring.iter().map(|&u| token(&plan.units[u])).collect();
        // The HELM polymer this ring is, and where in the ring it starts.
        let mut offset = None;
        for p in &helm.polymers {
            let Ok(flat) = p.expanded(crate::helm_build::MAX_MONOMERS) else { continue };
            if flat.len() != n {
                continue;
            }
            let same = |x: &String, e: &crate::helm::Elem| x == &e.id || (x.contains("[*:") && e.id.contains("[*:"));
            offset = (0..n).find(|&o| (0..n).all(|k| same(&tokens[(o + k) % n], &flat[k])));
            if offset.is_some() {
                break;
            }
        }
        let o = offset?;
        ring.rotate_left(o);
        for (k, &u) in ring.iter().enumerate() {
            plan.units[u].residue = Some(k + 1);
        }
        let (first, last) = (ring[0], ring[n - 1]);
        // From the last residue to the first, as ChemDraw writes it
        // (fixture 41d).
        plan.links.iter_mut().find(|l| (l.a, l.ra, l.b, l.rb) == (last, 2, first, 1))?.conn = "Cyclic";
    }
    Some(())
}

/// Whether fragment `xml` (an [`plan_with`] chain) reads back as the drawing:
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
    if !crate::biopolymer::helm_text(&sub).is_ok_and(|h| same_helm(&h, &helm)) {
        return false;
    }
    let Ok(built) = crate::helm_build::structure(&helm, crate::monomers::global()) else { return false };
    if built.analyze().formula() != crate::labels::expanded(&sub).analyze().formula() {
        return false;
    }
    let shell = Doc { display: d.display.clone(), monomers: d.monomers.clone(), style: d.style, ..Default::default() };
    let Ok((pasted, _)) = crate::residue_lib::paste(&helm, &shell) else { return false };
    crate::biopolymer::helm_text(&pasted).is_ok_and(|h| same_helm(&h, &helm))
}

/// Whether HELM texts `a` and `b` are the same, a connection written from
/// either end (a ring closure read from ChemDraw's last-to-first `Cyclic`
/// bond is `5:R2-1:R1`, Copy As HELM writes `1:R1-5:R2`).
pub(crate) fn same_helm(a: &str, b: &str) -> bool {
    if a == b {
        return true;
    }
    let norm = |t: &str| -> Option<(Helm, Vec<[String; 2]>)> {
        let mut h = Helm::parse(t).ok()?;
        let mut conns: Vec<[String; 2]> = h
            .connections
            .iter()
            .map(|c| {
                let mut e = [format!("{} {} {}", c.from, c.from_pos, c.from_r), format!("{} {} {}", c.to, c.to_pos, c.to_r)];
                e.sort();
                e
            })
            .collect();
        conns.sort();
        h.connections.clear();
        Some((h, conns))
    };
    matches!((norm(a), norm(b)), (Some(x), Some(y)) if x == y)
}
