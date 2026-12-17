//! Biopolymer editing (R12-H2): sequences drawn as contracted residues.
//!
//! A biopolymer in Bondpaper is a chain of labeled atoms, one per monomer
//! ("Cys", "Tyr", "dA"), joined by the bonds of the backbone and ending in
//! terminus labels ("H", "OH", "NH2"). That is how the reference program's
//! own peptide samples read in (Vasopressin Peptides, Pituitary Hormones),
//! so the same drawing is written back in its form: a `SequenceType`
//! fragment of `NodeType="Nickname"` nodes with `ExternalConnectionType`
//! and `ResidueID`, and the sequence display settings on the fragment.
//!
//! This module holds the chain model ([`Chain`]), the editing operations
//! (insert, delete, replace, cyclise, cross-link, expand, contract and
//! clean up), the display settings ([`BioDisplay`]) and the monomer tool's
//! state ([`BioState`]). Full-atom structures come from
//! `crate::sequence`/`crate::helm_build`; the monomer symbols come from
//! `crate::monomers`, so an installed monomer library is usable here too.
use crate::{
    files::Result,
    model::{Bond, Doc},
    monomers::{Library, PolymerType, Role},
};
use eframe::egui::{vec2, Vec2 as V};
use serde::{Deserialize, Serialize};

// --------------------------------------------------------------- settings

fn yes() -> bool {
    true
}
fn forty() -> u8 {
    40
}
fn ten() -> u8 {
    10
}

/// Sequence display settings, in the reference program's own vocabulary
/// (`ShowSequenceTermini`, `ShowSequenceBonds`, `ShowResidueID`,
/// `ResidueZigZag`, `ResidueWrapCount`, `ResidueBlocks`,
/// `ResidueBlockCount`, `NumberResidueBlocks`). `color_by_type` is
/// Bondpaper's own: it colours the residues by monomer class.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(default)]
pub struct BioDisplay {
    #[serde(default = "yes")]
    pub termini: bool,
    #[serde(default = "yes")]
    pub bonds: bool,
    #[serde(default)]
    pub ids: bool,
    #[serde(default = "yes")]
    pub zigzag: bool,
    #[serde(default = "forty")]
    pub wrap: u8,
    #[serde(default)]
    pub blocks: bool,
    #[serde(default = "ten")]
    pub block_count: u8,
    #[serde(default)]
    pub number_blocks: bool,
    #[serde(default)]
    pub color_by_type: bool,
}
impl Default for BioDisplay {
    fn default() -> Self {
        Self {
            termini: true,
            bonds: true,
            ids: false,
            zigzag: true,
            wrap: 40,
            blocks: false,
            block_count: 10,
            number_blocks: false,
            color_by_type: false,
        }
    }
}
impl BioDisplay {
    pub fn is_default(&self) -> bool {
        *self == Self::default()
    }
    pub fn valid(&self) -> bool {
        self.wrap >= 1 && self.block_count >= 1
    }
}

// ---------------------------------------------------------------- residues

/// The monomer class of a residue label, or `None` when the label is not a
/// residue of a kind Bondpaper draws as a monomer.
pub fn residue_kind(label: &str) -> Option<PolymerType> {
    use crate::residue_keys::Polymer;
    match crate::residue_keys::kind_of(label) {
        Some(Polymer::Aa1) => Some(PolymerType::Peptide),
        Some(Polymer::Dna) | Some(Polymer::Rna) => Some(PolymerType::Rna),
        None => {
            // Any other two-port residue of the nickname table (non-standard
            // amino acids: bAla, Hyp, Orn …).
            let s = crate::nicknames::nickname(label)?;
            (s.matches('*').count() == 2 && !label.is_empty() && label.len() <= 12)
                .then_some(PolymerType::Peptide)
        }
    }
}

/// True when atom `i` of `d` is drawn as one monomer.
pub fn is_residue(d: &Doc, i: usize) -> bool {
    d.atoms.get(i).and_then(|a| residue_kind(&a.e)).is_some()
}

/// Labels Bondpaper writes at the ends of a sequence; the first is the N
/// (or 5') end, the rest close the other end.
const TERMINI: &[&str] = &["H", "OH", "NH2", "OMe", "OEt", "NH-NH2"];

fn is_terminus(d: &Doc, i: usize) -> bool {
    TERMINI.contains(&d.atoms[i].e.as_str()) && degree(d, i) == 1
}

fn degree(d: &Doc, i: usize) -> usize {
    d.bonds.iter().filter(|b| b.0 == i || b.1 == i).count()
}

fn neighbors(d: &Doc, i: usize) -> Vec<usize> {
    d.bonds.iter().filter(|b| b.0 == i || b.1 == i).map(|b| b.0 + b.1 - i).collect()
}

/// One biopolymer chain of a drawing.
#[derive(Clone, Debug, PartialEq)]
pub struct Chain {
    /// Residue atoms from the N (or 5') end to the other end.
    pub residues: Vec<usize>,
    /// Terminus atoms, when drawn.
    pub n_term: Option<usize>,
    pub c_term: Option<usize>,
    /// The last residue is bonded back to the first.
    pub cyclic: bool,
    pub kind: PolymerType,
}
impl Chain {
    pub fn len(&self) -> usize {
        self.residues.len()
    }
    pub fn is_empty(&self) -> bool {
        self.residues.is_empty()
    }
    /// Every atom of the chain, termini included.
    pub fn atoms(&self) -> Vec<usize> {
        let mut v = self.residues.clone();
        v.extend(self.n_term);
        v.extend(self.c_term);
        v
    }
    /// Position of residue atom `i` in the chain.
    pub fn index_of(&self, i: usize) -> Option<usize> {
        self.residues.iter().position(|&r| r == i)
    }
}

/// The chain that residue atom `start` belongs to, walking the backbone
/// bonds. Side-chain cross-links (a disulfide between two residues that
/// are not neighbours in the chain) are not followed.
pub fn chain_at(d: &Doc, start: usize) -> Option<Chain> {
    let kind = residue_kind(&d.atoms.get(start)?.e)?;
    // Backbone neighbours: residues of the same kind, nearest first; a
    // residue with more than two residue neighbours keeps the two whose
    // bond is the chain (the cross-link is the extra one).
    let link = |i: usize| -> Vec<usize> {
        let mut v: Vec<usize> = d
            .bonds
            .iter()
            .enumerate()
            .filter(|(k, b)| (b.0 == i || b.1 == i) && !d.meta(*k).bridged)
            .map(|(_, b)| b.0 + b.1 - i)
            .filter(|&j| is_residue(d, j))
            .collect();
        v.sort_by(|&a, &b| {
            let da = (d.atoms[a].p - d.atoms[i].p).length();
            let db = (d.atoms[b].p - d.atoms[i].p).length();
            da.total_cmp(&db)
        });
        v.truncate(2);
        v
    };
    // Walk one way, then the other.
    let mut back = vec![start];
    let mut cyclic = false;
    loop {
        let cur = *back.last().unwrap();
        let prev = back.len().checked_sub(2).map(|k| back[k]);
        let Some(&next) = link(cur).iter().find(|&&j| Some(j) != prev && !back.contains(&j)) else {
            if link(cur).iter().any(|&j| Some(j) != prev && j == start && back.len() > 2) {
                cyclic = true
            }
            break;
        };
        back.push(next);
        if back.len() > 4096 {
            break;
        }
    }
    back.reverse();
    let mut res = back;
    if !cyclic {
        loop {
            let cur = *res.last().unwrap();
            let prev = res.len().checked_sub(2).map(|k| res[k]);
            let Some(&next) = link(cur).iter().find(|&&j| Some(j) != prev && !res.contains(&j)) else {
                if link(cur).iter().any(|&j| Some(j) != prev && j == res[0] && res.len() > 2) {
                    cyclic = true
                }
                break;
            };
            res.push(next);
            if res.len() > 4096 {
                break;
            }
        }
    }
    let end_term = |i: usize| neighbors(d, i).into_iter().find(|&j| is_terminus(d, j));
    // One direction, whatever residue the walk started at: the N (or 5')
    // end first. That end is the one with an "H" terminus; with no termini
    // the lower atom index leads, so the chain reads the same every time.
    if cyclic {
        let lowest = res.iter().enumerate().min_by_key(|(_, &i)| i).map(|(k, _)| k).unwrap_or(0);
        res.rotate_left(lowest);
        if res.len() > 2 && res[1] > res[res.len() - 1] {
            res[1..].reverse()
        }
    } else {
        let head = end_term(res[0]).map(|t| d.atoms[t].e.as_str() == "H");
        let tail = end_term(*res.last().unwrap()).map(|t| d.atoms[t].e.as_str() == "H");
        let flip = match (head, tail) {
            (Some(true), _) => false,
            (_, Some(true)) => true,
            (Some(false), None) => true,
            (None, Some(false)) => false,
            _ => res[0] > *res.last().unwrap(),
        };
        if flip {
            res.reverse()
        }
    }
    let (n_term, c_term) = if cyclic {
        (None, None)
    } else if res.len() == 1 {
        // Both termini hang off the one residue: the "H" is the N end.
        let ts: Vec<usize> = neighbors(d, res[0]).into_iter().filter(|&j| is_terminus(d, j)).collect();
        let n = ts.iter().copied().find(|&j| d.atoms[j].e == "H");
        let c = ts.iter().copied().find(|&j| Some(j) != n);
        (n, c)
    } else {
        (end_term(res[0]), end_term(*res.last().unwrap()))
    };
    Some(Chain {
        residues: res,
        n_term,
        c_term,
        cyclic,
        kind,
    })
}

/// Every biopolymer chain of `d`, in drawing order.
pub fn chains(d: &Doc) -> Vec<Chain> {
    let mut out: Vec<Chain> = vec![];
    for i in 0..d.atoms.len() {
        if !is_residue(d, i) || out.iter().any(|c| c.residues.contains(&i)) {
            continue;
        }
        if let Some(c) = chain_at(d, i) {
            out.push(c)
        }
    }
    out
}

/// The chain the selection or the only biopolymer of `d` names.
pub fn chain_of(d: &Doc, selection: &[usize]) -> Option<Chain> {
    if let Some(&i) = selection.iter().find(|&&i| is_residue(d, i)) {
        return chain_at(d, i);
    }
    let all = chains(d);
    (all.len() == 1).then(|| all.into_iter().next().unwrap())
}

// ----------------------------------------------------------------- layout

/// Residue spacing: the reference program's samples draw contracted
/// residues about half a bond length apart.
fn step(d: &Doc) -> f32 {
    (d.bond_length() * 0.52).max(12.)
}

/// Lays the residues of `chain` out as a row (zig-zag when the display
/// setting asks for it), wrapping after `wrap` residues, keeping the first
/// residue where it is. Termini follow the ends.
pub fn layout(d: &mut Doc, chain: &Chain) {
    let s = step(d);
    let disp = d.display.bio.clone();
    let wrap = disp.wrap.max(1) as usize;
    let rise = if disp.zigzag { s * 0.22 } else { 0. };
    let origin = d.atoms[chain.residues[0]].p;
    if chain.cyclic {
        // A ring of residues, so a head-to-tail link does not cross it.
        let n = chain.len().max(2) as f32;
        let r = (s * n / std::f32::consts::TAU).max(s);
        for (k, &i) in chain.residues.iter().enumerate() {
            let a = k as f32 / n * std::f32::consts::TAU - std::f32::consts::FRAC_PI_2;
            d.atoms[i].p = origin + vec2(a.cos(), a.sin()) * r - vec2(0., -r);
        }
        return;
    }
    for (k, &i) in chain.residues.iter().enumerate() {
        let row = k / wrap;
        let col = k % wrap;
        let up = if col.is_multiple_of(2) { -rise } else { rise };
        d.atoms[i].p = origin + vec2(col as f32 * s, row as f32 * s * 2.4 + up);
    }
    if let Some(t) = chain.n_term {
        d.atoms[t].p = d.atoms[chain.residues[0]].p - vec2(s, 0.);
    }
    if let Some(t) = chain.c_term {
        d.atoms[t].p = *[d.atoms[*chain.residues.last().unwrap()].p + vec2(s, 0.)].first().unwrap();
    }
}

/// Biopolymer Clean Up: lays every chain of the drawing out again and
/// re-applies the display settings.
pub fn clean_up(d: &mut Doc) -> Result<()> {
    let cs = chains(d);
    if cs.is_empty() {
        return Err("No biopolymer in the drawing".into());
    }
    for c in cs.iter().filter(|c| !c.is_empty()) {
        layout(d, c)
    }
    sync(d);
    Ok(())
}

/// Delete over a residue with the Monomer tool: the residue goes and its
/// neighbours are joined again.
pub fn delete_at(ed: &mut Editor, i: usize) -> bool {
    if ed.tool != Tool::Monomer || !is_residue(&ed.doc, i) {
        return false;
    }
    let mut d = ed.doc.clone();
    match delete(&mut d, i) {
        Ok(()) => {
            ed.bio.cursor.set(None);
            ed.cmds.action = Some("Delete Residue".into());
            ed.status = "Residue deleted".into();
            ed.change(d);
        }
        Err(e) => ed.error = Some(e),
    }
    true
}

// ------------------------------------------------------------- operations

/// The label of monomer `symbol` as Bondpaper draws it, or an error when
/// no structure is known for it.
pub fn residue_label(symbol: &str) -> Result<String> {
    if crate::nicknames::nickname(symbol).is_some() && residue_kind(symbol).is_some() {
        return Ok(symbol.to_string());
    }
    // One-letter codes of the standard sets.
    let mut cs = symbol.chars();
    if let (Some(c), None) = (cs.next(), cs.next()) {
        if let Some(t) = crate::sequence::three_letter(c.to_ascii_uppercase()) {
            return Ok(t.to_string());
        }
    }
    Err(format!("No residue structure for {symbol}"))
}

/// The residue label for one-letter code `c` of `kind`.
pub fn code_label(c: char, kind: crate::sequence::Kind) -> Result<String> {
    use crate::sequence::Kind;
    let c = c.to_ascii_uppercase();
    match kind {
        Kind::Peptide => crate::sequence::three_letter(c)
            .map(String::from)
            .ok_or_else(|| format!("{c} is not one of the 20 standard amino acids")),
        Kind::Dna => {
            if "ACGT".contains(c) {
                Ok(format!("d{c}"))
            } else {
                Err(format!("{c} is not a DNA base"))
            }
        }
        Kind::Rna => {
            if "ACGU".contains(c) {
                Ok(format!("r{c}"))
            } else {
                Err(format!("{c} is not an RNA base"))
            }
        }
    }
}

/// Terminus labels of a kind of chain.
fn default_termini(kind: PolymerType) -> (&'static str, &'static str) {
    match kind {
        PolymerType::Rna => ("H", "OH"),
        _ => ("H", "OH"),
    }
}

/// Builds a sequence of residue labels as a contracted chain whose first
/// residue sits at `at`.
pub fn build(labels: &[String], at: V, display: &BioDisplay) -> Result<Doc> {
    if labels.is_empty() {
        return Err("Enter a sequence".into());
    }
    if labels.len() > 2000 {
        return Err("At most 2000 residues".into());
    }
    let kind = residue_kind(&labels[0]).ok_or_else(|| format!("No residue structure for {}", labels[0]))?;
    let mut d = Doc::default();
    d.display.bio = display.clone();
    let mut ids = vec![];
    for l in labels {
        residue_kind(l).ok_or_else(|| format!("No residue structure for {l}"))?;
        let i = d.add(at, l);
        ids.push(i)
    }
    // Bonds in chain order, the N-side bond of each residue first (see
    // [`orient`]).
    let (n, c) = default_termini(kind);
    let head = display.termini.then(|| d.add(at, n));
    if let Some(h) = head {
        d.link(h, ids[0], 1)
    }
    for w in ids.windows(2) {
        d.link(w[0], w[1], 1)
    }
    if display.termini {
        let b = d.add(at, c);
        d.link(*ids.last().unwrap(), b, 1);
    }
    let chain = chain_at(&d, ids[0]).ok_or("Could not build the sequence")?;
    layout(&mut d, &chain);
    sync(&mut d);
    Ok(d)
}

/// Inserts a residue into `chain` before position `pos` (`pos == len`
/// appends). Returns the new atom index.
pub fn insert(d: &mut Doc, chain: &Chain, pos: usize, label: &str) -> Result<usize> {
    let label = residue_label(label)?;
    if pos > chain.len() {
        return Err("No such position in the sequence".into());
    }
    let at = d.atoms[chain.residues[pos.min(chain.len() - 1)]].p;
    let mut before = pos.checked_sub(1).map(|k| chain.residues[k]);
    let mut after = chain.residues.get(pos).copied();
    // A ring has no ends: before the first residue or after the last is
    // between the two, on the closing bond (review-12).
    if chain.cyclic && (before.is_none() || after.is_none()) {
        before = chain.residues.last().copied();
        after = chain.residues.first().copied();
    }
    // Those two joined by a cross-link: inserting between them would take
    // that bond away (review-12).
    if let (Some(a), Some(b)) = (before, after) {
        if d.find(a, b).is_some_and(|k| d.meta(k).bridged) {
            return Err("Those residues are cross-linked to each other; remove the cross-link first".into());
        }
    }
    let new = d.add(at, &label);
    match (before, after) {
        (Some(a), Some(b)) => {
            if let Some(k) = d.find(a, b) {
                d.remove_bond(k)
            }
            d.link(a, new, 1);
            d.link(new, b, 1);
        }
        (Some(a), None) => {
            // Appending: the C terminus moves to the new residue. The new
            // residue's N-side bond is made first (see [`orient`]).
            if let Some(t) = chain.c_term {
                if let Some(k) = d.find(a, t) {
                    d.remove_bond(k)
                }
                d.link(a, new, 1);
                d.link(new, t, 1);
            } else {
                d.link(a, new, 1);
            }
        }
        (None, Some(b)) => {
            if let Some(t) = chain.n_term {
                if let Some(k) = d.find(t, b) {
                    d.remove_bond(k)
                }
                d.link(t, new, 1);
            }
            d.link(new, b, 1);
        }
        (None, None) => return Err("Empty sequence".into()),
    }
    let c = chain_at(d, new).ok_or("Could not insert the residue")?;
    layout(d, &c);
    sync(d);
    Ok(new)
}

/// Deletes residue atom `i` and reconnects its neighbours.
pub fn delete(d: &mut Doc, i: usize) -> Result<()> {
    let chain = chain_at(d, i).ok_or("Not a residue of a sequence")?;
    let pos = chain.index_of(i).ok_or("Not a residue of a sequence")?;
    if chain.len() == 1 {
        let mut gone = chain.atoms();
        gone.sort_unstable();
        d.remove(gone);
        return Ok(());
    }
    // In a ring the first and last residues are neighbours too, so the
    // ring stays closed whichever residue goes (review-12).
    let n = chain.len();
    let before = match pos.checked_sub(1) {
        Some(k) => Some(chain.residues[k]),
        None if chain.cyclic => Some(chain.residues[n - 1]),
        None => chain.n_term,
    };
    let after = match chain.residues.get(pos + 1) {
        Some(&r) => Some(r),
        None if chain.cyclic => Some(chain.residues[0]),
        None => chain.c_term,
    };
    if let (Some(a), Some(b)) = (before, after) {
        // Joining two residues a cross-link already joins would replace
        // that bond, and the drawing would lose the disulfide (review-12).
        if d.find(a, b).is_some_and(|k| d.meta(k).bridged) {
            return Err("Those residues are cross-linked to each other; remove the cross-link first".into());
        }
        d.link(a, b, 1);
    }
    let keep = chain.residues.iter().copied().find(|&r| r != i);
    d.remove(vec![i]);
    if let Some(k) = keep {
        let k = k - usize::from(k > i);
        if let Some(c) = chain_at(d, k) {
            layout(d, &c)
        }
    }
    sync(d);
    Ok(())
}

/// Replace Current Monomer: gives residue atom `i` another monomer.
pub fn replace(d: &mut Doc, i: usize, label: &str) -> Result<()> {
    if !is_residue(d, i) {
        return Err("Not a residue of a sequence".into());
    }
    let label = residue_label(label)?;
    // A cross-link ends on the residue's thiol: a monomer without one
    // would leave the link on its backbone (review-12).
    let linked = (0..d.bonds.len()).any(|k| (d.bonds[k].0 == i || d.bonds[k].1 == i) && is_cross_link(d, k));
    if linked && thiol_atom(&label).is_none() {
        return Err(format!("{} is cross-linked; remove the cross-link before replacing it with {label}", d.atoms[i].e));
    }
    let before = degree(d, i);
    d.set_label(i, &label);
    if degree(d, i) != before {
        return Err("The new monomer has another number of connection points".into());
    }
    sync(d);
    Ok(())
}

/// Cyclise: drops the termini and bonds the last residue to the first
/// (head to tail).
pub fn cyclize(d: &mut Doc, chain: &Chain) -> Result<()> {
    if chain.cyclic {
        return Err("The sequence is already cyclic".into());
    }
    if chain.len() < 3 {
        return Err("A cyclic sequence needs at least three residues".into());
    }
    let (first, last) = (chain.residues[0], *chain.residues.last().unwrap());
    // A cross-link already joins the two ends: closing the ring would
    // replace that bond and the drawing would lose the disulfide
    // (review-12).
    if d.find(first, last).is_some() {
        return Err("The first and last residues are already linked; remove the cross-link first".into());
    }
    let mut gone: Vec<usize> = chain.n_term.into_iter().chain(chain.c_term).collect();
    gone.sort_unstable();
    d.remove(gone.clone());
    let shift = |i: usize| i - gone.iter().filter(|&&g| g < i).count();
    let (first, last) = (shift(first), shift(last));
    d.link(last, first, 1);
    let c = chain_at(d, first).ok_or("Could not close the ring")?;
    layout(d, &c);
    sync(d);
    Ok(())
}

/// Adds a cross-link (disulfide, lactam bridge) between two residues.
pub fn cross_link(d: &mut Doc, a: usize, b: usize) -> Result<()> {
    if a == b || !is_residue(d, a) || !is_residue(d, b) {
        return Err("Select two residues to link".into());
    }
    if d.find(a, b).is_some() {
        return Err("Those residues are already bonded".into());
    }
    // One thiol makes one disulfide: a second cross-link on the same
    // residue would end on the same sulfur (review-12).
    if let Some(&i) = [a, b].iter().find(|&&i| (0..d.bonds.len()).any(|k| (d.bonds[k].0 == i || d.bonds[k].1 == i) && is_cross_link(d, k))) {
        return Err(format!("{} already has a cross-link", d.atoms[i].e));
    }
    if thiol_atom(&d.atoms[a].e).is_none() || thiol_atom(&d.atoms[b].e).is_none() {
        return Err("Bondpaper links two thiol residues (a disulfide); draw another bridge with the bond tool after Expand Residues".into());
    }
    d.link(a, b, 1);
    let k = d.find(a, b).ok_or("Could not link the residues")?;
    // ChemDraw draws a cross-link between two residues of one sequence as
    // a bracket over the row (`Connectivity="Bridged"`, R8-V); Bondpaper
    // already draws and writes that.
    d.meta_mut(k).bridged = true;
    sync(d);
    Ok(())
}

/// The thiol sulfur of a residue label: the one S of its side chain that
/// carries a hydrogen, as the position in the nickname's SMILES. `None`
/// when the residue has no free thiol.
pub fn thiol_atom(label: &str) -> Option<()> {
    let s = crate::nicknames::nickname(label)?;
    // A side-chain thiol: an S that is not part of a thioether or an
    // attachment point.
    let bytes: Vec<char> = s.chars().collect();
    let mut i = 0;
    while i < bytes.len() {
        if bytes[i] == 'S' && bytes.get(i + 1).is_none_or(|c| !c.is_ascii_alphabetic()) {
            let before = i.checked_sub(1).map(|k| bytes[k]);
            let after = bytes.get(i + 1).copied();
            let open = |c: Option<char>| matches!(c, None | Some(')') | Some('*'));
            if before.is_some_and(|c| c == 'C' || c == ')' || c == '(') && open(after) {
                return Some(());
            }
        }
        i += 1
    }
    None
}

/// True when bond `k` is a cross-link between two residues (a disulfide or
/// a side-chain bridge) rather than a backbone bond.
pub fn is_cross_link(d: &Doc, k: usize) -> bool {
    let Bond(a, b, _) = d.bonds[k];
    is_residue(d, a) && is_residue(d, b) && d.meta(k).bridged
}

/// Which bond of each residue leads to the N (or 5') side.
///
/// Expanding a residue label keeps the first of its external bonds on the
/// nickname's first attachment point and moves the second one to the
/// second point (`crate::labels`, the convention of ChemDraw's own
/// nickname files, `crate::nickname_import`). So a residue expands into
/// the backbone only when its N-side bond comes first in the bond list.
/// A plan is made once from the drawing as it stands and then applied
/// residue by residue while the labels are expanded, so every junction of
/// a cyclic sequence is right too (no single bond order can satisfy a
/// ring). Bond ids stay stable because expanding a label never removes or
/// reorders a bond, and this plan's own swaps are tracked.
pub struct Plan {
    /// Residue atom → (bond id of its N side, bond id of its other side).
    sides: std::collections::HashMap<usize, (usize, usize)>,
    /// Residue atom → the bond id on its C (or 3') side, for a chain end
    /// with nothing drawn on its N side (review-12: with the termini
    /// hidden, that bond took the N attachment point and the chain came
    /// out as an N–N bond with one amide too few).
    tails: std::collections::HashMap<usize, usize>,
    /// Bond id → its index now.
    slot: Vec<usize>,
}
impl Plan {
    pub fn new(d: &Doc) -> Self {
        let mut sides = std::collections::HashMap::new();
        let mut tails = std::collections::HashMap::new();
        let bond_of = |a: usize, b: usize| d.bonds.iter().position(|x| (x.0 == a && x.1 == b) || (x.0 == b && x.1 == a));
        for c in chains(d) {
            for (pos, &i) in c.residues.iter().enumerate() {
                let n_side = if pos == 0 {
                    if c.cyclic { Some(*c.residues.last().unwrap()) } else { c.n_term }
                } else {
                    Some(c.residues[pos - 1])
                };
                let other = if pos + 1 < c.len() {
                    Some(c.residues[pos + 1])
                } else if c.cyclic {
                    Some(c.residues[0])
                } else {
                    c.c_term
                };
                match (n_side, other) {
                    (Some(p), Some(q)) => {
                        if let (Some(a), Some(b)) = (bond_of(i, p), bond_of(i, q)) {
                            if a != b {
                                sides.insert(i, (a, b));
                            }
                        }
                    }
                    (None, Some(q)) => {
                        if let Some(b) = bond_of(i, q) {
                            tails.insert(i, b);
                        }
                    }
                    _ => {}
                }
            }
        }
        Plan {
            sides,
            tails,
            slot: (0..d.bonds.len()).collect(),
        }
    }
    /// Makes residue `i`'s N-side bond its first bond and its other
    /// backbone bond its second, so a cross-link drawn before either of
    /// them (an insert or a ring closure made after the link) never takes
    /// a backbone attachment point (review-12).
    /// Returns true when residue `i` has one bond only and it belongs on
    /// the second attachment point, which no bond order can express: the
    /// caller moves it after the label is expanded.
    pub fn apply(&mut self, d: &mut Doc, i: usize) -> bool {
        if d.bond_meta.len() < d.bonds.len() {
            d.bond_meta.resize(d.bonds.len(), Default::default())
        }
        if let Some(&c) = self.tails.get(&i) {
            let mine: Vec<usize> = (0..d.bonds.len()).filter(|&k| d.bonds[k].0 == i || d.bonds[k].1 == i).collect();
            if mine.len() < 2 {
                return mine.len() == 1 && self.slot.get(c) == mine.first();
            }
            self.rank(d, i, 1, c);
            return false;
        }
        let Some(&(n, c)) = self.sides.get(&i) else { return false };
        self.rank2(d, i, n, c);
        false
    }
    fn rank2(&mut self, d: &mut Doc, i: usize, n: usize, c: usize) {
        for (rank, id) in [(0, n), (1, c)] {
            self.rank(d, i, rank, id)
        }
    }
    /// Makes bond `id` the `rank`-th of residue `i`'s bonds.
    fn rank(&mut self, d: &mut Doc, i: usize, rank: usize, id: usize) {
        {
            let mine: Vec<usize> = (0..d.bonds.len()).filter(|&k| d.bonds[k].0 == i || d.bonds[k].1 == i).collect();
            let (Some(&want), Some(&x)) = (mine.get(rank), self.slot.get(id)) else { return };
            if x == want || !mine.contains(&x) {
                return;
            }
            d.bonds.swap(x, want);
            d.bond_meta.swap(x, want);
            for s in &mut self.slot {
                if *s == x {
                    *s = want
                } else if *s == want {
                    *s = x
                }
            }
        }
    }
}

/// After every label of `doc` has been expanded into `d` (`origin` says
/// which atom of `doc` each atom of `d` came from), a disulfide drawn
/// between two contracted residues is moved from the residue's first atom
/// to the sulfur of each side chain, so the expanded molecule is the
/// disulfide and not an N-S bond (R12-H2). ChemDraw's own files keep such
/// a residue as a nickname with a third attachment point; Bondpaper's
/// nicknames have two, so the link is placed here instead.
pub fn reattach(d: &mut Doc, doc: &Doc, origin: &[usize]) {
    let bridges: Vec<(usize, usize)> = (0..doc.bonds.len())
        .filter(|&k| is_cross_link(doc, k))
        .map(|k| (doc.bonds[k].0, doc.bonds[k].1))
        .collect();
    if bridges.is_empty() {
        return;
    }
    // The sulfur each residue expanded into: an S with one heavy neighbour.
    let sulfur = |d: &Doc, res: usize| -> Option<usize> {
        (0..d.atoms.len()).find(|&i| {
            origin.get(i) == Some(&res)
                && d.atoms[i].e == "S"
                && d.bonds.iter().filter(|b| b.0 == i || b.1 == i).count() == 1
        })
    };
    for (a, b) in bridges {
        let (Some(sa), Some(sb)) = (sulfur(d, a), sulfur(d, b)) else { continue };
        let Some(k) = d
            .bonds
            .iter()
            .position(|x| (origin.get(x.0), origin.get(x.1)) == (Some(&a), Some(&b)) || (origin.get(x.0), origin.get(x.1)) == (Some(&b), Some(&a)))
        else {
            continue;
        };
        if d.bonds[k].0 == sa || d.bonds[k].1 == sa {
            continue;
        }
        d.bonds[k].0 = sa;
        d.bonds[k].1 = sb;
    }
}

/// Expand: replaces every residue of `chain` with its atoms, the same way
/// Expand Label does for one label.
pub fn expand(d: &mut Doc, chain: &Chain) -> Result<()> {
    let mut ids = chain.atoms();
    ids.sort_unstable();
    // One plan for the whole chain, and the cross-links moved onto the
    // sulfurs afterwards, as the export expansion does (review-12: each
    // residue planned on its own lost the backbone order of a ring or of a
    // residue next to a cross-link, and a disulfide stayed on the
    // residues' nitrogens).
    let before = d.clone();
    let mut plan = Plan::new(d);
    let mut origin: Vec<usize> = (0..d.atoms.len()).collect();
    for i in ids.into_iter().rev() {
        if crate::labels::is_label(d, i) {
            let added = d.expand_label_planned(i, &mut plan)?;
            for a in added {
                if origin.len() <= a {
                    origin.resize(a + 1, usize::MAX)
                }
                origin[a] = i
            }
        }
    }
    reattach(d, &before, &origin);
    Ok(())
}

/// Contract: recognises the residues of a full-atom biopolymer and draws
/// it as a contracted chain again. The drawing keeps its place.
pub fn contract(d: &mut Doc, ids: &[usize]) -> Result<()> {
    let ids: Vec<usize> = if ids.is_empty() { (0..d.atoms.len()).collect() } else { ids.to_vec() };
    if ids.is_empty() {
        return Err("Nothing to contract".into());
    }
    let sub = d.subset(&ids);
    // The monomers come from the HELM the drawing reads as (R12-H1), so
    // the monomer library decides what a residue is.
    let text = crate::helm_read::helm_of(&sub)?;
    let h = crate::helm::Helm::parse(&text)?;
    if h.polymers.is_empty() || h.polymers.iter().any(|p| p.kind != PolymerType::Peptide) {
        return Err("Contract Residues works on peptide chains".into());
    }
    let mut chains: Vec<Vec<String>> = vec![];
    for p in &h.polymers {
        let mut labels = vec![];
        for u in &p.units {
            let crate::helm::Unit::Plain(elems, repeat) = u else {
                return Err("Contract Residues cannot read a repeated group".into());
            };
            if repeat.is_some() {
                return Err("Contract Residues cannot read a repeat count".into());
            }
            for e in elems {
                labels.push(residue_label(&e.id)?)
            }
        }
        chains.push(labels)
    }
    // Every connection must be drawn again, or the contracted drawing
    // would be another molecule: head to tail closes a ring, side chain to
    // side chain is a cross-link (verify-12: a disulfide was dropped).
    let place = |id: &str, pos: &str| -> Result<(usize, usize)> {
        let k = h.polymers.iter().position(|p| p.id == id).ok_or("Contract Residues cannot read a connection")?;
        let n: usize = pos.parse().map_err(|_| "Contract Residues cannot read a connection position")?;
        (1..=chains[k].len()).contains(&n).then_some((k, n - 1)).ok_or_else(|| "Contract Residues cannot read a connection position".into())
    };
    let mut cyclic = vec![false; chains.len()];
    let mut links = vec![];
    for c in &h.connections {
        let (a, b) = (place(&c.from, &c.from_pos)?, place(&c.to, &c.to_pos)?);
        let ends = |x: (usize, usize), r: &str, y: (usize, usize), s: &str| {
            r == "R2" && s == "R1" && x.0 == y.0 && x.1 + 1 == chains[x.0].len() && y.1 == 0
        };
        if ends(a, &c.from_r, b, &c.to_r) || ends(b, &c.to_r, a, &c.from_r) {
            if std::mem::replace(&mut cyclic[a.0], true) {
                return Err("Contract Residues cannot read a connection".into());
            }
        } else if c.from_r == "R3" && c.to_r == "R3" {
            links.push((a, b))
        } else {
            return Err(format!(
                "Contract Residues cannot draw the {}:{} to {}:{} link; keep this structure expanded",
                c.from_pos, c.from_r, c.to_pos, c.to_r
            ));
        }
    }
    // The chains one below the other, the first where the drawing was.
    let at = sub.bounds().0;
    let mut built = Doc::default();
    let mut residues: Vec<Vec<usize>> = vec![];
    for (k, labels) in chains.iter().enumerate() {
        let y = if k == 0 { at.y + step(d) * 0.5 } else { built.bounds().1.y + step(d) * 2. };
        let mut one = build(labels, vec2(at.x, y), &d.display.bio)?;
        if cyclic[k] {
            let c = chain_at(&one, 0).ok_or("Could not read the ring")?;
            cyclize(&mut one, &c)?;
        }
        let c = chain_at(&one, 0).ok_or("Could not read the chain")?;
        if k == 0 {
            residues.push(c.residues);
            built = one;
            continue;
        }
        let offset = built.atoms.len();
        residues.push(c.residues.iter().map(|r| r + offset).collect());
        built.atoms.extend(one.atoms.iter().cloned());
        append_bonds(&mut built, &one, offset);
    }
    sync(&mut built);
    for ((ka, ia), (kb, ib)) in links {
        cross_link(&mut built, residues[ka][ia], residues[kb][ib])?
    }
    let mut gone = ids.clone();
    gone.sort_unstable();
    gone.dedup();
    d.remove(gone);
    let offset = d.atoms.len();
    for a in &built.atoms {
        d.atoms.push(a.clone())
    }
    append_bonds(d, &built, offset);
    sync(d);
    Ok(())
}

/// Adds the bonds of `from` to `d`, its atoms starting at `offset`, with
/// their bond settings (a cross-link stays drawn as one).
fn append_bonds(d: &mut Doc, from: &Doc, offset: usize) {
    for (k, b) in from.bonds.iter().enumerate() {
        d.link(b.0 + offset, b.1 + offset, b.2);
        if let Some(n) = d.find(b.0 + offset, b.1 + offset) {
            *d.meta_mut(n) = from.meta(k)
        }
    }
}

// -------------------------------------------------------------- display

/// Colour of a residue by its monomer class: Bondpaper's own scheme
/// (charged, polar, hydrophobic, special; bases by purine/pyrimidine).
pub fn type_color(label: &str) -> Option<[u8; 3]> {
    let one = crate::sequence::AMINO_ACIDS.iter().find(|a| a.1 == label).map(|a| a.0);
    if let Some(c) = one {
        return Some(match c {
            'D' | 'E' => [206, 52, 53],
            'K' | 'R' | 'H' => [26, 95, 205],
            'S' | 'T' | 'N' | 'Q' | 'Y' => [38, 140, 64],
            'C' | 'M' => [189, 140, 20],
            'G' | 'P' => [128, 62, 170],
            _ => [70, 78, 92],
        });
    }
    let base = label.chars().last()?;
    use crate::residue_keys::Polymer;
    match crate::residue_keys::kind_of(label) {
        Some(Polymer::Dna) | Some(Polymer::Rna) => Some(match base {
            'A' | 'G' => [26, 95, 205],
            _ => [38, 140, 64],
        }),
        _ => Some([70, 78, 92]),
    }
}

/// Applies the display settings to every chain: residue numbers, residue
/// colours and whether the termini are drawn.
pub fn sync(d: &mut Doc) {
    let disp = d.display.bio.clone();
    let cs = chains(d);
    // ChemDraw also marks each residue node with its number as an
    // annotation; Bondpaper's own chains carry the same one.
    let residues: Vec<usize> = cs.iter().flat_map(|c| c.residues.clone()).collect();
    d.annotations.retain(|a| match a.subject {
        crate::annotate::Subject::Atom(i) => !residues.contains(&i) || a.entries.iter().any(|(k, _)| k != "Residue"),
        _ => true,
    });
    for c in &cs {
        for (k, &i) in c.residues.iter().enumerate() {
            d.annotations.push(crate::annotate::Annotation {
                subject: crate::annotate::Subject::Atom(i),
                entries: vec![("Residue".into(), (k + 1).to_string())],
            })
        }
    }
    for c in &cs {
        for (k, &i) in c.residues.iter().enumerate() {
            if disp.ids {
                let n = k + 1;
                let show = !disp.blocks || n % disp.block_count.max(1) as usize == 0 || n == 1;
                if show {
                    d.atoms[i].number.set(n.to_string())
                } else {
                    d.atoms[i].number = Default::default()
                }
            } else if !d.atoms[i].number.empty() && d.atoms[i].number.text.parse::<usize>().is_ok() {
                d.atoms[i].number = Default::default()
            }
            if disp.color_by_type {
                d.atoms[i].color = type_color(&d.atoms[i].e)
            }
        }
    }
}

/// Show/hide the terminus labels of every chain.
pub fn set_termini(d: &mut Doc, on: bool) {
    d.display.bio.termini = on;
    let cs = chains(d);
    if on {
        for c in &cs {
            if c.cyclic {
                continue;
            }
            let (n, cterm) = default_termini(c.kind);
            let first = c.residues[0];
            let last = *c.residues.last().unwrap();
            if c.n_term.is_none() {
                let s = step(d);
                let p = d.atoms[first].p - vec2(s, 0.);
                let t = d.add(p, n);
                d.link(t, first, 1);
            }
            if c.c_term.is_none() {
                let s = step(d);
                let p = d.atoms[last].p + vec2(s, 0.);
                let t = d.add(p, cterm);
                d.link(last, t, 1);
            }
        }
    } else {
        let mut gone: Vec<usize> = cs.iter().flat_map(|c| c.n_term.into_iter().chain(c.c_term)).collect();
        gone.sort_unstable();
        gone.dedup();
        if !gone.is_empty() {
            d.remove(gone)
        }
    }
    sync(d);
}

// -------------------------------------------------------------- exchange

/// Sequence attributes of a fragment that is one biopolymer chain, in the
/// reference program's vocabulary. Written for Bondpaper's own documents
/// only: a document read from ChemDraw keeps the attributes it came with
/// (`crate::resave`).
pub fn fragment_attrs(d: &Doc, group: &[usize]) -> String {
    if d.source.is_some() {
        return String::new();
    }
    let residues: Vec<usize> = group.iter().copied().filter(|&i| is_residue(d, i)).collect();
    if residues.is_empty() {
        return String::new();
    }
    let Some(chain) = chain_at(d, residues[0]) else {
        return String::new();
    };
    if chain.len() < 2 {
        return String::new();
    }
    let b = &d.display.bio;
    let yn = |v: bool| if v { "yes" } else { "no" };
    format!(
        r#" SequenceType="Peptide3" AminoAcidTermini="HOH" ShowSequenceTermini="{}" ShowSequenceBonds="{}" ShowResidueID="{}" ResidueZigZag="{}" ResidueWrapCount="{}" ResidueBlocks="{}" ResidueBlockCount="{}""#,
        yn(b.termini),
        yn(b.bonds),
        yn(b.ids),
        yn(b.zigzag),
        b.wrap.max(1),
        yn(b.blocks),
        b.block_count.max(1)
    )
}

/// Node attributes of a residue or terminus of a Bondpaper biopolymer.
pub fn node_attrs(d: &Doc, i: usize) -> String {
    if d.source.is_some() {
        return String::new();
    }
    if is_terminus(d, i) && neighbors(d, i).iter().any(|&j| is_residue(d, j)) {
        return r#" ExternalConnectionType="Terminus""#.into();
    }
    if !is_residue(d, i) {
        return String::new();
    }
    let Some(chain) = chain_at(d, i) else {
        return String::new();
    };
    if chain.len() < 2 {
        return String::new();
    }
    let n = chain.index_of(i).map(|k| k + 1).unwrap_or(1);
    let ty = match chain.kind {
        PolymerType::Rna => "Nucleotide",
        _ => "Peptide",
    };
    format!(r#" ExternalConnectionType="{ty}" ResidueID="{n}""#)
}

/// `Connectivity` of a bond of a Bondpaper biopolymer.
pub fn bond_attrs(d: &Doc, k: usize) -> String {
    if d.source.is_some() {
        return String::new();
    }
    let Bond(a, b, _) = d.bonds[k];
    if !is_residue(d, a) || !is_residue(d, b) {
        return String::new();
    }
    if d.meta(k).bridged {
        // `Connectivity="Bridged"` is already written (`crate::visual_fix`).
        return String::new();
    }
    let Some(chain) = chain_at(d, a) else { return String::new() };
    match (chain.index_of(a), chain.index_of(b)) {
        (Some(x), Some(y)) if chain.cyclic && (x.abs_diff(y) + 1 == chain.len()) => r#" Connectivity="Cyclic""#.into(),
        (Some(x), Some(y)) if x.abs_diff(y) == 1 => r#" Connectivity="Staggered""#.into(),
        _ => String::new(),
    }
}

/// Reads the sequence display settings of a CDXML document.
pub fn read(root: roxmltree::Node, d: &mut Doc) {
    let yn = |n: roxmltree::Node, k: &str| n.attribute(k).map(|v| v == "yes");
    let num = |n: roxmltree::Node, k: &str| n.attribute(k).and_then(|v| v.parse::<u8>().ok()).filter(|&x| x >= 1);
    let Some(f) = root
        .descendants()
        .find(|n| n.has_tag_name("fragment") && n.attribute("SequenceType").is_some())
    else {
        return;
    };
    let b = &mut d.display.bio;
    if let Some(v) = yn(f, "ShowSequenceTermini") {
        b.termini = v
    }
    if let Some(v) = yn(f, "ShowSequenceBonds") {
        b.bonds = v
    }
    if let Some(v) = yn(f, "ShowResidueID") {
        b.ids = v
    }
    if let Some(v) = yn(f, "ResidueZigZag") {
        b.zigzag = v
    }
    if let Some(v) = yn(f, "ResidueBlocks") {
        b.blocks = v
    }
    if let Some(v) = yn(f, "NumberResidueBlocks") {
        b.number_blocks = v
    }
    if let Some(v) = num(f, "ResidueWrapCount") {
        b.wrap = v
    }
    if let Some(v) = num(f, "ResidueBlockCount") {
        b.block_count = v
    }
}

// ------------------------------------------------------------- HELM text

/// The HELM of the drawing's biopolymers, through the monomer library
/// (R12-H1); contracted residues are expanded first.
pub fn helm_of(d: &Doc) -> Result<String> {
    crate::helm_read::helm_of(d)
}

/// Monomers of `lib` that match the search text, for the monomer palette:
/// at most `limit` entries, symbol matches first.
pub fn search<'a>(lib: &'a Library, kind: PolymerType, text: &str, limit: usize) -> Vec<&'a crate::monomers::Monomer> {
    let q = text.trim().to_ascii_lowercase();
    let mut exact = vec![];
    let mut starts = vec![];
    let mut rest = vec![];
    for m in lib.monomers.iter().filter(|m| m.polymer == kind) {
        if q.is_empty() {
            rest.push(m);
        } else {
            let s = m.symbol.to_ascii_lowercase();
            let n = m.name.to_ascii_lowercase();
            if s == q {
                exact.push(m)
            } else if s.starts_with(&q) {
                starts.push(m)
            } else if s.contains(&q) || n.contains(&q) {
                rest.push(m)
            }
        }
    }
    exact.extend(starts);
    exact.extend(rest);
    exact.truncate(limit);
    exact
}

/// Monomer classes of the palette, with their one-letter input kind.
pub fn palette_kinds() -> [(PolymerType, crate::sequence::Kind, &'static str); 4] {
    use crate::sequence::Kind;
    [
        (PolymerType::Peptide, Kind::Peptide, "Peptide"),
        (PolymerType::Rna, Kind::Rna, "RNA"),
        (PolymerType::Rna, Kind::Dna, "DNA"),
        (PolymerType::Chem, Kind::Peptide, "Chem"),
    ]
}

/// True when the monomer can start or extend a drawn chain.
pub fn drawable(m: &crate::monomers::Monomer) -> bool {
    m.role != Role::Branch && residue_label(&m.symbol).is_ok()
}

// ------------------------------------------------------------ tool state

/// Monomer tool state (the palette's search and the insertion point).
#[derive(Clone, Debug, Default)]
pub struct BioState {
    pub open: bool,
    pub search: String,
    /// Index into [`palette_kinds`].
    pub set: usize,
    /// Symbol of the monomer the tool places.
    pub monomer: String,
    /// Residue the next typed monomer or placed monomer follows. A `Cell`
    /// because `Editor::gesture` takes `&self` (as `crate::tlc` does).
    pub cursor: std::cell::Cell<Option<usize>>,
}
impl BioState {
    pub fn kind(&self) -> crate::sequence::Kind {
        palette_kinds()[self.set.min(3)].1
    }
    pub fn polymer(&self) -> PolymerType {
        palette_kinds()[self.set.min(3)].0
    }
    /// The monomer the tool places, as a residue label.
    pub fn label(&self) -> Option<String> {
        residue_label(if self.monomer.is_empty() { "Gly" } else { &self.monomer }).ok()
    }
}

// ------------------------------------------------------------ the editor

use crate::editor::{Editor, Tool};

/// Monomer tool gesture: a click on empty space places the chosen monomer
/// (starting a chain, or extending the one at the insertion point), a
/// click on a residue moves the insertion point there, and Alt+click
/// replaces that residue with the chosen monomer.
pub fn gesture(ed: &Editor, d: &mut Doc, q: V) {
    let Some(label) = ed.bio.label() else { return };
    let cursor = ed.bio.cursor.get().filter(|&i| i < d.atoms.len() && is_residue(d, i));
    if let Some(i) = crate::bonds::pick_atom(d, q, ed.zoom).filter(|&i| is_residue(d, i)) {
        if ed.arrow_tool.alt {
            let _ = replace(d, i, &label);
        } else {
            ed.bio.cursor.set(Some(i))
        }
        return;
    }
    // Extend the chain at the insertion point, else start a new one.
    if let Some(c) = cursor.and_then(|i| chain_at(d, i)) {
        let pos = cursor.and_then(|i| c.index_of(i)).map(|k| k + 1).unwrap_or(c.len());
        if let Ok(j) = insert(d, &c, pos, &label) {
            ed.bio.cursor.set(Some(j))
        }
        return;
    }
    if let Ok(add) = build(&[label], q, &d.display.bio) {
        ed.bio.cursor.set(Some(append(d, &add)))
    }
}

/// Merges `add` into `d` and returns the index its first atom got.
pub fn append(d: &mut Doc, add: &Doc) -> usize {
    let offset = d.atoms.len();
    for a in &add.atoms {
        d.atoms.push(a.clone())
    }
    for b in &add.bonds {
        d.link(b.0 + offset, b.1 + offset, b.2)
    }
    offset
}

/// A typed character while the Monomer tool is active: the one-letter code
/// of the chosen monomer set extends the sequence at the insertion point.
pub fn typed(ed: &mut Editor, c: char) -> bool {
    if ed.tool != Tool::Monomer || !c.is_ascii_alphabetic() {
        return false;
    }
    let kind = ed.bio.kind();
    let label = match code_label(c, kind) {
        Ok(l) => l,
        Err(e) => {
            ed.error = Some(e);
            return true;
        }
    };
    let mut d = ed.doc.clone();
    let cursor = ed.bio.cursor.get().filter(|&i| i < d.atoms.len() && is_residue(&d, i));
    let at = cursor
        .map(|i| d.atoms[i].p + vec2(step(&d), 0.))
        .unwrap_or_else(|| ed.hotspot.unwrap_or(V::ZERO));
    let done = match cursor.and_then(|i| chain_at(&d, i)) {
        Some(c0) => {
            let pos = cursor.and_then(|i| c0.index_of(i)).map(|k| k + 1).unwrap_or(c0.len());
            insert(&mut d, &c0, pos, &label)
        }
        None => build(std::slice::from_ref(&label), at, &d.display.bio).map(|add| append(&mut d, &add)),
    };
    match done {
        Ok(j) => {
            ed.bio.cursor.set(Some(j));
            ed.cmds.action = Some("Add Residue".into());
            ed.status = format!("{label} added");
            ed.change(d)
        }
        Err(e) => ed.error = Some(e),
    }
    true
}

impl Editor {
    /// The chain the selection names, with an error message when there is
    /// none.
    fn bio_chain(&self) -> Result<Chain> {
        chain_of(&self.doc, &self.selection.atoms).ok_or_else(|| "Select a residue of the sequence".to_string())
    }
    /// Structure ▸ Biopolymer ▸ Cyclize.
    pub fn bio_cyclize(&mut self) {
        let Ok(c) = self.bio_chain().map_err(|e| self.error = Some(e)) else { return };
        let mut d = self.doc.clone();
        match cyclize(&mut d, &c) {
            Ok(()) => {
                self.cmds.action = Some("Cyclize Sequence".into());
                self.status = format!("Cyclic sequence of {} residues", c.len());
                self.change(d)
            }
            Err(e) => self.error = Some(e),
        }
    }
    /// Structure ▸ Biopolymer ▸ Add Cross-link: between the two selected
    /// residues.
    pub fn bio_cross_link(&mut self) {
        let res: Vec<usize> = self.selection.atoms.iter().copied().filter(|&i| is_residue(&self.doc, i)).collect();
        if res.len() != 2 {
            self.error = Some("Select exactly two residues to link".into());
            return;
        }
        let mut d = self.doc.clone();
        match cross_link(&mut d, res[0], res[1]) {
            Ok(()) => {
                self.cmds.action = Some("Add Cross-link".into());
                self.status = format!("Linked {} and {}", self.doc.atoms[res[0]].e, self.doc.atoms[res[1]].e);
                self.change(d)
            }
            Err(e) => self.error = Some(e),
        }
    }
    /// Structure ▸ Biopolymer ▸ Expand Residues.
    pub fn bio_expand(&mut self) {
        let Ok(c) = self.bio_chain().map_err(|e| self.error = Some(e)) else { return };
        let mut d = self.doc.clone();
        match expand(&mut d, &c) {
            Ok(()) => {
                self.cmds.action = Some("Expand Residues".into());
                self.status = format!("Expanded {} residues", c.len());
                self.selection = Default::default();
                self.change(d)
            }
            Err(e) => self.error = Some(e),
        }
    }
    /// Structure ▸ Biopolymer ▸ Contract Residues.
    pub fn bio_contract(&mut self) {
        let mut d = self.doc.clone();
        let ids: Vec<usize> = self.selection.atoms.clone();
        match contract(&mut d, &ids) {
            Ok(()) => {
                self.cmds.action = Some("Contract Residues".into());
                self.selection = Default::default();
                self.status = "Contracted to residues".into();
                self.change(d)
            }
            Err(e) => self.error = Some(e),
        }
    }
    /// Structure ▸ Biopolymer ▸ Biopolymer Clean Up.
    pub fn bio_clean_up(&mut self) {
        let mut d = self.doc.clone();
        match clean_up(&mut d) {
            Ok(()) => {
                self.cmds.action = Some("Biopolymer Clean Up".into());
                self.status = "Biopolymer cleaned up".into();
                self.change(d)
            }
            Err(e) => self.error = Some(e),
        }
    }
    /// Toggles one of the sequence display settings and re-applies them.
    pub fn bio_toggle(&mut self, what: Setting) {
        let mut d = self.doc.clone();
        match what {
            Setting::Ids => d.display.bio.ids = !d.display.bio.ids,
            Setting::Colors => {
                d.display.bio.color_by_type = !d.display.bio.color_by_type;
                if !d.display.bio.color_by_type {
                    for c in chains(&d) {
                        for i in c.residues {
                            d.atoms[i].color = None
                        }
                    }
                }
            }
            Setting::ZigZag => d.display.bio.zigzag = !d.display.bio.zigzag,
            Setting::Blocks => d.display.bio.blocks = !d.display.bio.blocks,
            Setting::Termini => {
                let on = !d.display.bio.termini;
                set_termini(&mut d, on);
            }
        }
        if what == Setting::ZigZag {
            for c in chains(&d) {
                layout(&mut d, &c)
            }
        }
        sync(&mut d);
        self.cmds.action = Some("Sequence Display".into());
        self.change(d)
    }
    /// The monomer palette window (Structure ▸ Biopolymer ▸ Monomers…).
    pub fn bio_ui(&mut self, ctx: &eframe::egui::Context) {
        use eframe::egui::*;
        if !self.bio.open {
            return;
        }
        let mut open = true;
        let lib = crate::monomers::global();
        let mut pick: Option<String> = None;
        let mut place = false;
        Window::new("Monomers")
            .open(&mut open)
            .default_width(320.)
            .resizable(true)
            .show(ctx, |ui| {
                ui.horizontal(|ui| {
                    for (k, (_, _, name)) in palette_kinds().iter().enumerate() {
                        if ui.selectable_label(self.bio.set == k, *name).clicked() {
                            self.bio.set = k;
                        }
                    }
                });
                ui.horizontal(|ui| {
                    ui.label("Search");
                    ui.add(TextEdit::singleline(&mut self.bio.search).desired_width(180.).hint_text("symbol or name"));
                });
                ui.small(match self.bio.kind() {
                    crate::sequence::Kind::Peptide => "Click a monomer, then click the drawing or type one-letter codes (A, C, D …).",
                    crate::sequence::Kind::Dna => "Click a monomer, then click the drawing or type A, C, G, T.",
                    crate::sequence::Kind::Rna => "Click a monomer, then click the drawing or type A, C, G, U.",
                });
                ui.separator();
                let found = search(lib, self.bio.polymer(), &self.bio.search, 400);
                ui.label(format!("{} monomers", found.len()));
                ScrollArea::vertical().max_height(260.).show(ui, |ui| {
                    for m in found {
                        let drawn = drawable(m);
                        let text = if m.name.is_empty() || m.name == m.symbol {
                            m.symbol.clone()
                        } else {
                            format!("{}  ·  {}", m.symbol, m.name)
                        };
                        let on = self.bio.monomer == m.symbol;
                        let r = ui.add_enabled(drawn, SelectableLabel::new(on, text));
                        if r.clicked() {
                            pick = Some(m.symbol.clone())
                        }
                        if !drawn {
                            r.on_hover_text("Bondpaper has no residue structure for this monomer yet; paste it as HELM instead");
                        }
                    }
                });
                ui.separator();
                ui.horizontal(|ui| {
                    ui.label("Monomer");
                    ui.strong(if self.bio.monomer.is_empty() { "—" } else { &self.bio.monomer });
                    if ui.button("Use the Monomer tool").clicked() {
                        place = true
                    }
                });
                let d = &self.doc;
                if let Some(c) = chain_of(d, &self.selection.atoms) {
                    ui.separator();
                    let seq: Vec<String> = c.residues.iter().map(|&i| d.atoms[i].e.clone()).collect();
                    ui.label(format!(
                        "{} residues{}: {}",
                        c.len(),
                        if c.cyclic { ", cyclic" } else { "" },
                        if seq.len() > 24 { format!("{} …", seq[..24].join("-")) } else { seq.join("-") }
                    ));
                    let sub = d.subset(&c.atoms());
                    let a = sub.analyze();
                    ui.label(format!("Formula {}   ·   {:.2} g/mol", a.formula(), a.mass));
                    let links = (0..sub.bonds.len()).filter(|&k| is_cross_link(&sub, k)).count();
                    if links > 0 {
                        ui.label(format!("{links} cross-link{}", if links == 1 { "" } else { "s" }));
                    }
                    if let Ok(h) = helm_of(&sub) {
                        ui.horizontal(|ui| {
                            ui.label("HELM");
                            ui.monospace(if h.chars().count() > 48 { format!("{}…", h.chars().take(45).collect::<String>()) } else { h.clone() });
                            if ui.small_button("Copy").clicked() {
                                ui.ctx().copy_text(h.clone())
                            }
                        });
                    }
                }
            });
        if let Some(s) = pick {
            self.bio.monomer = s;
            self.tool = Tool::Monomer;
        }
        if place {
            self.tool = Tool::Monomer
        }
        self.bio.open = open;
    }
}

/// A sequence display setting the menu toggles.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Setting {
    Termini,
    Ids,
    Colors,
    ZigZag,
    Blocks,
}
