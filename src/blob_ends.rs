//! A BLOB on a chain end follows the chain (R14 wave 2, after R14-5).
//!
//! A BLOB bonded to the last residue of a chain whose C (3') end has no
//! terminus label is joined at that end (R2), and one on the first residue
//! of a chain without an N (5') terminus at R1 (`blob::point_of`). Three
//! edits used to leave it behind:
//!
//! - appending a residue after that end kept the BLOB on the old last
//!   residue, which then had no attachment point for it, so Copy As HELM
//!   failed and the formula changed ([`after_insert`] moves it to the new
//!   end residue, prepending likewise);
//! - Show Terminal Groups added an OH (or H) at the end the BLOB already
//!   takes ([`end_blob`] lets `biopoly::chain_termini_shown` skip it);
//! - Biopolymer Clean Up and the layout after an insert left the box where
//!   it was ([`follow`] puts it beside its residue again).
use crate::biopoly::{self, Chain};
use crate::model::Doc;
use eframe::egui::vec2;

/// The BLOB bonded to residue `r`, if any.
fn blob_on(d: &Doc, r: usize) -> Option<usize> {
    d.bonds
        .iter()
        .filter(|b| b.0 == r || b.1 == r)
        .map(|b| b.0 + b.1 - r)
        .find(|&j| crate::blob::is_blob(d, j))
}

/// The BLOB joined at the free C/3' end (`last`) or N/5' end of `c`: a
/// BLOB bonded to that end residue when the end has no terminus label. A
/// one-residue chain without a C terminus counts its BLOB at the C end, as
/// Copy As HELM does.
pub fn end_blob(d: &Doc, c: &Chain, last: bool) -> Option<usize> {
    if c.cyclic || c.residues.is_empty() || c.residues.iter().any(|&r| r >= d.atoms.len()) {
        return None;
    }
    if last {
        if c.c_term.is_some() {
            return None;
        }
        blob_on(d, *c.residues.last()?)
    } else {
        if c.n_term.is_some() || (c.residues.len() == 1 && c.c_term.is_none()) {
            return None;
        }
        blob_on(d, c.residues[0])
    }
}

/// After `biopoly::insert` joined residue `new` at position `pos` of the
/// chain `before` (as it was): a BLOB that was on the end the residue went
/// past moves to `new`, which is now that end.
pub fn after_insert(d: &mut Doc, before: &Chain, pos: usize, new: usize) {
    if before.cyclic || before.residues.is_empty() || new >= d.atoms.len() {
        return;
    }
    let end = if pos >= before.residues.len() {
        end_blob(d, before, true).map(|b| (*before.residues.last().unwrap(), b))
    } else if pos == 0 {
        end_blob(d, before, false).map(|b| (before.residues[0], b))
    } else {
        None
    };
    let Some((old, b)) = end else { return };
    if let Some(k) = d.find(old, b) {
        d.remove_bond(k);
        d.link(new, b, 1);
    }
}

/// Puts each BLOB bonded to a residue of `c` (and to nothing else) beside
/// that residue again: past the chain end it is joined at, below a side
/// chain otherwise.
pub fn follow(d: &mut Doc, c: &Chain) {
    if c.residues.iter().any(|&r| r >= d.atoms.len()) {
        return;
    }
    let s = biopoly::step(d);
    let ends = [end_blob(d, c, false), end_blob(d, c, true)];
    for (k, &r) in c.residues.iter().enumerate() {
        let Some(b) = blob_on(d, r) else { continue };
        if d.bonds.iter().filter(|x| x.0 == b || x.1 == b).count() != 1 {
            continue;
        }
        let p = d.atoms[r].p;
        let along = |other: Option<usize>| match other {
            Some(o) if o < d.atoms.len() && (p - d.atoms[o].p).length() > 1e-3 => (p - d.atoms[o].p).normalized(),
            _ => vec2(1., 0.),
        };
        let dir = if ends[1] == Some(b) {
            along(k.checked_sub(1).map(|j| c.residues[j]))
        } else if ends[0] == Some(b) {
            along(c.residues.get(1).copied())
        } else {
            vec2(0., 1.)
        };
        // Past the end label however wide it is drawn (R17-2): the end
        // residue and its neighbours in the row.
        let near: Vec<usize> = c.residues[k.saturating_sub(2)..(k + 3).min(c.len())].to_vec();
        let t = crate::strand_layout::blob_distance(d, r, b, &near, dir, s * 1.6);
        d.atoms[b].p = p + dir * t;
    }
}
