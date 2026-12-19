//! R18-1: a group drawn on a peptide residue whose backbone points are both
//! taken goes on the residue's side-chain point (R3), as a bond to a
//! monomer takes its free attachment point: a Boc drawn on Lys is
//! Lys(Boc) (on Nε), a Trt on Cys is Cys(Trt) (on S), a tBu on Ser is
//! Ser(tBu) (on Oγ) and a tBu on Asp is Asp(OtBu) (on the side-chain
//! acid's hydroxyl, which keeps its oxygen: an ester, as a chemist means
//! it). Residues with no side-chain point (Ile, Gly) keep the group on
//! their nitrogen, as before. The formula is the same either way (the group
//! takes one hydrogen).
use crate::biopoly;
use crate::model::Doc;
use crate::monomers::PolymerType;

/// One group to move: (residue atom of `doc`, drawn atom of `doc`, the
/// place in the residue's expansion the bond goes to; 0 is the residue
/// atom itself).
fn moves(doc: &Doc) -> Vec<(usize, usize, usize)> {
    let mut out = vec![];
    let degree = |i: usize| doc.bonds.iter().filter(|b| b.0 == i || b.1 == i).count();
    if !doc.atoms.iter().enumerate().any(|(i, _)| degree(i) >= 3 && biopoly::is_residue(doc, i)) {
        return out;
    }
    for c in biopoly::chains(doc) {
        if c.kind != PolymerType::Peptide {
            continue;
        }
        let n = c.residues.len();
        for (pos, &r) in c.residues.iter().enumerate() {
            // An inline residue drawn as atoms next to a chain end (review-18:
            // the Boc on Lys in A-NMeAla-Lys-G went on Nα, as the chain read
            // from the Lys label had no residue before it).
            let inline_before = (pos == 0 && !c.cyclic && c.n_term.is_none()).then(|| inline_neighbour(doc, r, true)).flatten();
            let inline_after = (pos + 1 == n && !c.cyclic && c.c_term.is_none()).then(|| inline_neighbour(doc, r, false)).flatten();
            // Both backbone points taken: by a residue, a drawn terminus,
            // the ring closure or an inline residue.
            let before = pos > 0 || c.cyclic || c.n_term.is_some() || inline_before.is_some();
            let after = pos + 1 < n || c.cyclic || c.c_term.is_some() || inline_after.is_some();
            if !before || !after {
                continue;
            }
            let backbone: Vec<usize> = [
                pos.checked_sub(1).map(|p| c.residues[p]),
                c.residues.get(pos + 1).copied(),
                (pos == 0).then_some(c.n_term).flatten(),
                (pos + 1 == n).then_some(c.c_term).flatten(),
                inline_before,
                inline_after,
            ]
            .into_iter()
            .flatten()
            .chain(if c.cyclic && n > 1 { vec![c.residues[(pos + n - 1) % n], c.residues[(pos + 1) % n]] } else { vec![] })
            .collect();
            let mut extra = vec![];
            for (k, b) in doc.bonds.iter().enumerate() {
                if b.0 != r && b.1 != r {
                    continue;
                }
                let g = b.0 + b.1 - r;
                if backbone.contains(&g) || biopoly::is_cross_link(doc, k) || doc.meta(k).also.is_some() {
                    continue;
                }
                extra.push((k, g));
            }
            let [(k, g)] = extra[..] else { continue };
            if crate::model::bond_order(doc.bonds[k].2) != 1.
                || biopoly::is_residue(doc, g)
                || crate::blob::is_blob(doc, g)
                || crate::helm_extra::is_unknown(doc, g)
                || crate::helm_extra::also_uses(doc, r, 3)
            {
                continue;
            }
            // R3 is free (no side-chain bridge on it).
            let bridged = (0..doc.bonds.len()).any(|j| {
                (doc.bonds[j].0 == r || doc.bonds[j].1 == r)
                    && biopoly::is_cross_link(doc, j)
                    && biopoly::bridge_points(doc, j).map(|p| if doc.bonds[j].0 == r { p.0 } else { p.1 }) == Some(3)
            });
            if bridged {
                continue;
            }
            let Some(site) = biopoly::site(&doc.atoms[r].e, 3) else { continue };
            // A side-chain acid keeps its hydroxyl: the group goes on it.
            let place = site.leaves.unwrap_or(site.at);
            out.push((r, g, place));
        }
    }
    out
}

/// The atom of an inline residue (drawn as atoms) bonded to residue `r` of
/// `doc` on its N side (`n_side`: the inline residue's backbone carbonyl
/// carbon, O=C–Cα–N) or its C side (its α-nitrogen, N–Cα–C=O), if any.
fn inline_neighbour(doc: &Doc, r: usize, n_side: bool) -> Option<usize> {
    let around = |a: usize| -> Vec<(usize, u8)> { doc.bonds.iter().filter(|b| b.0 == a || b.1 == a).map(|b| (b.0 + b.1 - a, b.2)).collect() };
    let el = |a: usize| doc.atoms[a].e.as_str();
    let carbonyl = |c: usize| el(c) == "C" && around(c).iter().any(|&(o, k)| el(o) == "O" && crate::model::bond_order(k) == 2.);
    around(r).into_iter().map(|(g, _)| g).find(|&g| {
        if biopoly::is_residue(doc, g) {
            return false;
        }
        let alpha = |ca: usize, want: &dyn Fn(usize) -> bool| ca != r && el(ca) == "C" && around(ca).iter().any(|&(z, _)| z != g && want(z));
        if n_side {
            carbonyl(g) && around(g).iter().any(|&(ca, k)| crate::model::bond_order(k) == 1. && alpha(ca, &|z| el(z) == "N"))
        } else {
            el(g) == "N" && around(g).iter().any(|&(ca, k)| crate::model::bond_order(k) == 1. && alpha(ca, &|z| carbonyl(z)))
        }
    })
}

/// Moves each group drawn on a residue (see the module) from where Expand
/// Label put it (the residue's first atom, its nitrogen) to the residue's
/// side-chain point in the expansion `d` of `doc` (`origin`: the atom of
/// `doc` each atom of `d` came from). Runs before
/// `biopoly::reattach`, while the residues' atoms are in fragment order.
pub fn to_side_chain(d: &mut Doc, doc: &Doc, origin: &[usize]) {
    for (r, g, place) in moves(doc) {
        let added: Vec<usize> = (0..d.atoms.len()).filter(|&i| i != r && origin.get(i) == Some(&r)).collect();
        let target = if place == 0 { Some(r) } else { added.get(place - 1).copied() };
        let Some(target) = target else { continue };
        // The bond between the residue's atoms and the group.
        let Some(k) = d.bonds.iter().position(|b| {
            let (o0, o1) = (origin.get(b.0), origin.get(b.1));
            (o0 == Some(&r) && b.1 == g || o1 == Some(&r) && b.0 == g) && o0 != o1
        }) else {
            continue;
        };
        let from = if d.bonds[k].0 == g { d.bonds[k].1 } else { d.bonds[k].0 };
        // The target must have a hydrogen to give; the old place gets one
        // back.
        let valences = d.valences();
        if from == target || d.hydrogens(target, valences[target]) <= 0 || d.find(target, g).is_some() {
            continue;
        }
        if let Some(h) = d.atoms[target].fixed_h {
            d.atoms[target].fixed_h = Some(h.saturating_sub(1));
        }
        if let Some(h) = d.atoms[from].fixed_h {
            d.atoms[from].fixed_h = Some(h.saturating_add(1).min(9));
        }
        let b = &mut d.bonds[k];
        if b.0 == g {
            b.1 = target
        } else {
            b.0 = target
        }
    }
}
