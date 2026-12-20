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
    /// Show Unlinked Branches (`ShowSequenceUnlinkedBranches`): marks the
    /// attachment points of each residue that nothing is linked to, so the
    /// places a bridge can start are visible (R13-5).
    #[serde(default)]
    pub unlinked_branches: bool,
    #[serde(default)]
    pub color_by_type: bool,
    /// Standard residues shown in the one-letter code (Toggle Standard
    /// Amino Acid Style, R13-3; written as `SequenceType="Peptide1"`).
    #[serde(default)]
    pub one_letter: bool,
    /// Amino Acid Termini (`AminoAcidTermini`): the end groups of a peptide
    /// labelled H/OH or NH2/COOH (R13-4, `crate::bio_display`).
    #[serde(default, skip_serializing_if = "crate::bio_display::TerminiStyle::is_default")]
    pub termini_style: crate::bio_display::TerminiStyle,
    /// Linear Peptide (R13-4): the chain is laid out as one straight row,
    /// a ring opened out with its closing bond drawn under the row.
    #[serde(default, skip_serializing_if = "std::ops::Not::not")]
    pub linear: bool,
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
            unlinked_branches: false,
            color_by_type: false,
            one_letter: false,
            termini_style: Default::default(),
            linear: false,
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
    d.atoms.get(i).and_then(|a| residue_kind(&a.e)).is_some() || crate::helm_extra::is_unknown(d, i)
}

/// Labels Bondpaper writes at the ends of a sequence; the first is the N
/// (or 5') end, the rest close the other end.
const TERMINI: &[&str] = &["H", "OH", "NH2", "OMe", "OEt", "NH-NH2", "Ac"];

/// True for a terminus label that closes the N (or 5') end: the free amine's
/// H, or an N-acetyl cap ("Ac", HELM `[ac]`, R14-0).
pub(crate) fn n_end_label(e: &str) -> bool {
    e == "H" || e == "Ac"
}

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
    let kind = residue_kind(&d.atoms.get(start)?.e).or_else(|| crate::helm_extra::unknown_kind(d, start))?;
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
        // A ring runs the way its backbone bonds point: every bond the
        // editor makes goes from the N-side residue to the C-side one
        // (build, insert, delete, cyclize), and files keep that. Atom
        // order only breaks a tie (R13-3: a ring with an inserted residue
        // read backwards, which is the reverse peptide).
        let n = res.len();
        let vote: i32 = (0..n)
            .map(|k| {
                let (a, b) = (res[k], res[(k + 1) % n]);
                d.bonds.iter().find(|x| (x.0 == a && x.1 == b) || (x.0 == b && x.1 == a)).map_or(0, |x| if x.0 == a { 1 } else { -1 })
            })
            .sum();
        let flip = if vote != 0 { vote < 0 } else { res[1] > res[n - 1] };
        if n > 2 && flip {
            res[1..].reverse()
        }
    } else {
        let head = end_term(res[0]).map(|t| n_end_label(&d.atoms[t].e));
        let tail = end_term(*res.last().unwrap()).map(|t| n_end_label(&d.atoms[t].e));
        // A strand says its direction by its residue forms or by a
        // 5'-phosphate's OH cap (R13-0), not by the peptide rule below.
        let strand = (kind == PolymerType::Rna).then(|| crate::strand_forms::direction(d, &res, head, tail)).flatten();
        let flip = match (head, tail) {
            _ if strand.is_some() => strand.unwrap_or(false),
            // The same terminus at both ends says nothing about the
            // direction (a strand reads 5'-OH to 3'-OH): the lower atom
            // index leads, so the chain reads the same every time (R13-5).
            (Some(true), Some(true)) | (Some(false), Some(false)) => res[0] > *res.last().unwrap(),
            (Some(true), _) => false,
            (_, Some(true)) => true,
            (Some(false), None) => true,
            (None, Some(false)) => false,
            // No termini (hidden): the backbone bonds' direction when they
            // all agree (every bond the editor makes runs N-side to C-side,
            // so a residue prepended to such a chain, which has the highest
            // atom index, still reads first), else the lower atom index.
            _ => match unanimous(d, &res) {
                Some(forward) => !forward,
                None => res[0] > *res.last().unwrap(),
            },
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
        let n = ts.iter().copied().find(|&j| n_end_label(&d.atoms[j].e));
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

/// `Some(true)` when every backbone bond of the open chain `res` is stored
/// from the earlier residue to the later one, `Some(false)` when every one
/// runs the other way, `None` otherwise (or for one residue).
fn unanimous(d: &Doc, res: &[usize]) -> Option<bool> {
    let mut dirs = res.windows(2).map(|w| d.bonds.iter().find(|x| (x.0 == w[0] && x.1 == w[1]) || (x.0 == w[1] && x.1 == w[0])).map(|x| x.0 == w[0]));
    let first = dirs.next()??;
    dirs.all(|x| x == Some(first)).then_some(first)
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
pub(crate) fn step(d: &Doc) -> f32 {
    (d.bond_length() * 0.52).max(12.)
}

/// Lays the residues of `chain` out as a row (zig-zag when the display
/// setting asks for it), wrapping after `wrap` residues, keeping the first
/// residue where it is. Termini follow the ends.
pub fn layout(d: &mut Doc, chain: &Chain) {
    let s = step(d);
    // The chain's own settings (Object Settings, R13-4) or the document's.
    let disp = crate::bio_display::of_chain(d, chain);
    let origin = d.atoms[chain.residues[0]].p;
    if !chain.cyclic || disp.linear {
        // Rows, line breaks (Alt+Enter), blocks and Linear Peptide (R13-4).
        crate::bio_display::layout_rows(d, chain, &disp, s, origin);
        crate::blob_ends::follow(d, chain);
        return;
    }
    // A ring of residues, so a head-to-tail link does not cross it.
    let n = chain.len().max(2) as f32;
    let r = (s * n / std::f32::consts::TAU).max(s);
    for (k, &i) in chain.residues.iter().enumerate() {
        let a = k as f32 / n * std::f32::consts::TAU - std::f32::consts::FRAC_PI_2;
        d.atoms[i].p = origin + vec2(a.cos(), a.sin()) * r - vec2(0., -r);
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
    // Any peptide monomer of the library (R13-3).
    crate::residue_lib::peptide_label(symbol).ok_or_else(|| format!("No residue structure for {symbol}"))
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

/// Terminus labels for a chain of these residues: the cap of each end's own
/// attachment point, so a peptide reads H…OH and a strand 5'-OH…3'-OH
/// (R13-5; a residue that carries its 5'-phosphate is capped with OH).
pub(crate) fn chain_termini(labels: &[String]) -> (&'static str, &'static str) {
    let first = labels.first().map(|l| point_cap(l, 1)).unwrap_or("H");
    let last = labels.last().map(|l| point_cap(l, 2)).unwrap_or("OH");
    (first, last)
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
    // An unknown monomer (`?`, R14-3) is a residue with no structure; a
    // sequence needs at least one known residue to say its kind.
    let known = labels.iter().find(|l| !crate::helm_extra::is_unknown_label(l)).ok_or("A sequence needs at least one known residue")?;
    residue_kind(known).ok_or_else(|| format!("No residue structure for {known}"))?;
    let mut d = Doc::default();
    d.display.bio = display.clone();
    let mut ids = vec![];
    for l in labels {
        let i = d.add(at, l);
        if crate::helm_extra::is_unknown_label(l) {
            crate::helm_extra::mark_unknown(&mut d, i);
        } else {
            residue_kind(l).ok_or_else(|| format!("No residue structure for {l}"))?;
        }
        ids.push(i)
    }
    // Bonds in chain order, the N-side bond of each residue first (see
    // [`orient`]).
    let (n, c) = chain_termini(labels);
    let head = display.termini.then(|| d.add(at, n));
    if let Some(h) = head {
        d.link(h, ids[0], 1)
    }
    for w in ids.windows(2) {
        d.link(w[0], w[1], 1)
    }
    let tail = display.termini.then(|| d.add(at, c));
    if let Some(b) = tail {
        d.link(*ids.last().unwrap(), b, 1);
    }
    // A strand's later nucleotides carry their 5'-phosphate (R13-0).
    let kind = residue_kind(known).unwrap_or(PolymerType::Peptide);
    crate::strand_forms::normalize(&mut d, &Chain { residues: ids.clone(), n_term: head, c_term: tail, cyclic: false, kind });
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
        if d.find(a, b).is_some_and(|k| d.meta(k).bridged || d.meta(k).also.is_some()) {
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
    // A BLOB on the end the residue went past moves to it.
    crate::blob_ends::after_insert(d, chain, pos, new);
    // In the order the chain had, with the new residue at `pos` (R13-0).
    let mut ordered = chain.clone();
    ordered.residues.insert(pos, new);
    crate::strand_forms::normalize(d, &ordered);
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
        if d.find(a, b).is_some_and(|k| d.meta(k).bridged || d.meta(k).also.is_some()) {
            return Err("Those residues are cross-linked to each other; remove the cross-link first".into());
        }
        d.link(a, b, 1);
    }
    let keep = chain.residues.iter().copied().find(|&r| r != i);
    d.remove(vec![i]);
    // The rest of the chain in its own order, indices after the removal
    // (R13-0: a strand's new first nucleotide gets its 5'-OH back).
    let shift = |k: usize| k - usize::from(k > i);
    let rest = Chain {
        residues: chain.residues.iter().filter(|&&r| r != i).map(|&r| shift(r)).collect(),
        n_term: chain.n_term.map(shift),
        c_term: chain.c_term.map(shift),
        ..chain.clone()
    };
    crate::strand_forms::normalize(d, &rest);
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
    // A cross-link ends on one of the residue's attachment points: a
    // monomer without that point would leave the link on its backbone
    // (review-12, generalised in R13-5).
    let linked: Vec<u8> = (0..d.bonds.len())
        .filter(|&k| d.bonds[k].0 == i || d.bonds[k].1 == i)
        .filter_map(|k| bridge_points(d, k).map(|p| if d.bonds[k].0 == i { p.0 } else { p.1 }))
        .collect();
    let same = |r: u8| {
        let (old, new) = (site(&d.atoms[i].e, r), site(&label, r));
        match (old, new) {
            (Some(a), Some(b)) => a.elem == b.elem && a.leaves.is_some() == b.leaves.is_some(),
            _ => false,
        }
    };
    if let Some(&r) = linked.iter().find(|&&r| !same(r)) {
        return Err(format!("{} is cross-linked at R{r}; remove the cross-link before replacing it with {label}", d.atoms[i].e));
    }
    let before = degree(d, i);
    let chain = chain_at(d, i);
    d.set_label(i, &label);
    if degree(d, i) != before {
        return Err("The new monomer has another number of connection points".into());
    }
    if let Some(c) = chain {
        crate::strand_forms::normalize(d, &c)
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

/// Adds a cross-link between the side chains of two residues: a disulfide
/// between two thiols, a lactam between an amine and an acid, a thioether
/// or an ester (R13-5 generalised it; [`cross_link_at`] joins any pair of
/// attachment points).
pub fn cross_link(d: &mut Doc, a: usize, b: usize) -> Result<()> {
    cross_link_at(d, a, 3, b, 3)
}

/// The bridge a pair of attachment points makes, for the dialog and the
/// status line: Bondpaper names it from the two attachment atoms.
pub fn bridge_name(d: &Doc, a: usize, ra: u8, b: usize, rb: u8) -> String {
    let (Some(sa), Some(sb)) = (site(&d.atoms[a].e, ra), site(&d.atoms[b].e, rb)) else {
        return "bridge".into();
    };
    let mut pair = [(sa.elem.as_str(), sa.leaves.is_some()), (sb.elem.as_str(), sb.leaves.is_some())];
    pair.sort();
    match pair {
        [("S", false), ("S", false)] => "disulfide".into(),
        [("C", true), ("N", false)] => "lactam".into(),
        [("C", true), ("O", false)] => "ester".into(),
        [("C", true), ("S", false)] => "thioester".into(),
        [("C", false), ("S", false)] => "thioether".into(),
        // An amide between a side chain and a backbone point closes a
        // macrolactam, which is what a chemist calls it.
        [("C", false), ("N", false)] => "lactam".into(),
        [("C", true), ("C", true)] => "anhydride".into(),
        _ => "bridge".into(),
    }
}

/// Joins attachment point `ra` of residue `a` to point `rb` of residue `b`,
/// as the Attachments dialog asks (R13-5). A backbone point drops the
/// terminus label drawn on it; the two ends of one chain joined R2 to R1
/// close the ring (Cyclize).
pub fn cross_link_at(d: &mut Doc, a: usize, ra: u8, b: usize, rb: u8) -> Result<()> {
    if a == b || !is_residue(d, a) || !is_residue(d, b) {
        return Err("Select two residues to link".into());
    }
    if d.find(a, b).is_some() {
        return Err("Those residues are already bonded".into());
    }
    let offered = |d: &Doc, i: usize, r: u8| attachment_points(d, i).iter().any(|p| p.r == r);
    for (i, r) in [(a, ra), (b, rb)] {
        if offered(d, i, r) {
            continue;
        }
        // One point carries one link: a second one would end on the atom
        // the first uses (review-12).
        let taken = (0..d.bonds.len())
            .any(|k| (d.bonds[k].0 == i || d.bonds[k].1 == i) && bridge_points(d, k).is_some_and(|p| (if d.bonds[k].0 == i { p.0 } else { p.1 }) == r));
        if taken {
            return Err(format!("{} already has a cross-link at R{r}", d.atoms[i].e));
        }
        return Err(format!("{} has no free R{r} to link", d.atoms[i].e));
    }
    // The two points must make a bond a chemist would draw: a condensation
    // (an acid, an ester or a phosphate point against an amine, a hydroxyl
    // or a thiol) or a disulfide. Two amines joined to each other would be
    // an N–N bond, which is not a bridge (R13-5).
    let kind = |i: usize, r: u8| -> (bool, String) {
        let elec = point_cap(&d.atoms[i].e, r) == "OH";
        (elec, site(&d.atoms[i].e, r).map(|s| s.elem).unwrap_or_default())
    };
    let ((ea, xa), (eb, xb)) = (kind(a, ra), kind(b, rb));
    let disulfide = !ea && !eb && xa == "S" && xb == "S";
    if !disulfide && ea == eb {
        return Err(format!(
            "R{ra} of {} and R{rb} of {} cannot be joined: a bridge needs one acid or phosphate point and one amine, hydroxyl or thiol point (or two thiols)",
            d.atoms[a].e, d.atoms[b].e
        ));
    }
    // Head to tail within one chain is the ring closure, with the same
    // result as Cyclize.
    let chain = chain_at(d, a).ok_or("Not a residue of a sequence")?;
    let ends = |x: usize, rx: u8, y: usize, ry: u8| {
        (rx, ry) == (2, 1) && chain.residues.first() == Some(&y) && chain.residues.last() == Some(&x)
    };
    if ends(a, ra, b, rb) || ends(b, rb, a, ra) {
        return cyclize(d, &chain);
    }
    // The terminus label on a backbone point goes: the bridge takes its place.
    let mut gone: Vec<usize> = vec![];
    for (i, r) in [(a, ra), (b, rb)] {
        if let Some(p) = attachment_points(d, i).into_iter().find(|p| p.r == r) {
            gone.extend(p.drops)
        }
    }
    gone.sort_unstable();
    gone.dedup();
    d.remove(gone.clone());
    let shift = |i: usize| i - gone.iter().filter(|&&g| g < i).count();
    let (a, b) = (shift(a), shift(b));
    d.link(a, b, 1);
    let k = d.find(a, b).ok_or("Could not link the residues")?;
    // ChemDraw draws a cross-link between two residues of one sequence as
    // a bracket over the row (`Connectivity="Bridged"`, R8-V); Bondpaper
    // already draws and writes that.
    let points = if d.bonds[k].0 == a { (ra, rb) } else { (rb, ra) };
    let m = d.meta_mut(k);
    m.bridged = true;
    m.points = Some(points);
    sync(d);
    Ok(())
}

// ------------------------------------------------------- attachment points

/// Where one attachment point of a residue label sits in the atoms the label
/// expands into (R13-5).
///
/// `at` and `leaves` are places in the expansion as
/// `crate::labels::nickname_places` numbers them: 0 is the residue atom
/// itself and the rest are the atoms Expand Label appends, in order. R1 is
/// the point the N (or 5') side uses, R2 the other backbone point, and R3
/// the side chain: the thiol of a cysteine, the ε-amine of a lysine, the
/// side-chain acid of an aspartate or glutamate, or a side-chain hydroxyl.
/// Linking a point that carries a leaving group (the OH of a side-chain
/// acid) is a condensation, so `leaves` names the atom that goes.
#[derive(Clone, Debug, PartialEq)]
pub struct Site {
    pub r: u8,
    pub at: usize,
    pub leaves: Option<usize>,
    /// Element of the attachment atom.
    pub elem: String,
    /// What the point is, for the dialog.
    pub what: &'static str,
}

/// Neighbours of atom `i` of `d` with their bond kinds.
fn nb_kinds(d: &Doc, i: usize) -> Vec<(usize, u8)> {
    d.bonds.iter().filter(|b| b.0 == i || b.1 == i).map(|b| (b.0 + b.1 - i, b.2)).collect()
}

/// The attachment point `r` of residue label `label`, or `None` when the
/// residue has no such point.
pub fn site(label: &str, r: u8) -> Option<Site> {
    let (d, places) = crate::labels::nickname_places(label)?;
    let stars: Vec<usize> = (0..d.atoms.len()).filter(|&i| d.atoms[i].e == "*").collect();
    let point = |s: usize| nb_kinds(&d, s).first().map(|x| x.0);
    let make = |at: usize, leaves: Option<usize>, what: &'static str| {
        Some(Site {
            r,
            at: places[at]?,
            leaves: match leaves {
                Some(l) => Some(places[l]?),
                None => None,
            },
            elem: d.atoms[at].e.clone(),
            what,
        })
    };
    let carbonyl = |i: usize| nb_kinds(&d, i).iter().any(|&(j, k)| d.atoms[j].e == "O" && crate::model::bond_order(k) == 2.);
    match r {
        1 => make(point(*stars.first()?)?, None, "N-terminus"),
        2 => make(point(*stars.get(1)?)?, None, "C-terminus"),
        3 => {
            let backbone: Vec<usize> = stars.iter().filter_map(|&s| point(s)).collect();
            let free = |i: usize| !stars.contains(&i) && !backbone.contains(&i);
            let heavy: Vec<usize> = (0..d.atoms.len()).filter(|&i| free(i)).collect();
            let degree = |i: usize| nb_kinds(&d, i).iter().filter(|&&(j, _)| !stars.contains(&j)).count();
            // A side-chain thiol (cysteine): a disulfide or a thioether.
            if let Some(&s) = heavy.iter().find(|&&i| d.atoms[i].e == "S" && degree(i) == 1) {
                return make(s, None, "side-chain thiol");
            }
            // A side-chain amine (lysine, ornithine): a lactam bridge. The
            // nitrogen of a side-chain amide (asparagine) is not one.
            if let Some(&n) = heavy
                .iter()
                .find(|&&i| d.atoms[i].e == "N" && degree(i) == 1 && !nb_kinds(&d, i).iter().any(|&(j, _)| carbonyl(j)))
            {
                return make(n, None, "side-chain amine");
            }
            // A side-chain acid (aspartate, glutamate): its hydroxyl leaves.
            if let Some((c, o)) = heavy.iter().find_map(|&i| {
                (d.atoms[i].e == "C" && carbonyl(i))
                    .then(|| nb_kinds(&d, i).iter().find(|&&(j, k)| d.atoms[j].e == "O" && crate::model::bond_order(k) == 1. && degree(j) == 1).map(|&(j, _)| (i, j)))
                    .flatten()
            }) {
                return make(c, Some(o), "side-chain acid");
            }
            // A side-chain hydroxyl (serine, threonine, tyrosine): an ester
            // or an ether bridge.
            let oh = heavy
                .iter()
                .copied()
                .find(|&i| d.atoms[i].e == "O" && degree(i) == 1 && !nb_kinds(&d, i).iter().any(|&(j, _)| carbonyl(j)))?;
            make(oh, None, "side-chain hydroxyl")
        }
        _ => None,
    }
}

/// The terminus label that caps attachment point `r` of `label`: OH on an
/// acyl or phosphoryl point (a peptide's C terminus, a 5'-phosphate),
/// otherwise H.
pub(crate) fn point_cap(label: &str, r: u8) -> &'static str {
    // An unknown monomer ends a peptide like any residue (R14-3).
    if crate::helm_extra::is_unknown_label(label) {
        return if r == 2 { "OH" } else { "H" };
    }
    let Some(s) = site(label, r) else { return "H" };
    let acyl = match crate::labels::nickname_places(label) {
        Some((d, places)) => places
            .iter()
            .position(|p| *p == Some(s.at))
            .is_some_and(|i| d.atoms[i].e == "P" || nb_kinds(&d, i).iter().any(|&(j, k)| d.atoms[j].e == "O" && crate::model::bond_order(k) == 2.)),
        None => false,
    };
    if acyl { "OH" } else { "H" }
}

/// One attachment point the Attachments dialog offers for a residue.
#[derive(Clone, Debug, PartialEq)]
pub struct Point {
    pub r: u8,
    /// Dialog wording, e.g. "R3 — side-chain amine".
    pub text: String,
    /// The terminus label that is dropped when this point is used.
    pub drops: Option<usize>,
}

/// The attachment points residue atom `i` can still be linked at: the
/// backbone point of a chain end (whose terminus label is dropped) and a
/// free side chain (R13-5).
pub fn attachment_points(d: &Doc, i: usize) -> Vec<Point> {
    let Some(chain) = chain_at(d, i) else { return vec![] };
    let label = d.atoms[i].e.clone();
    let pos = chain.index_of(i);
    let mut out = vec![];
    let used = |r: u8| {
        (0..d.bonds.len()).any(|k| (d.bonds[k].0 == i || d.bonds[k].1 == i) && is_cross_link(d, k) && bridge_points(d, k).map(|p| if d.bonds[k].0 == i { p.0 } else { p.1 }) == Some(r))
            || crate::helm_extra::also_uses(d, i, r)
    };
    let mut add = |r: u8, drops: Option<usize>| {
        if let Some(s) = site(&label, r).filter(|_| !used(r)) {
            out.push(Point {
                r,
                text: format!("R{r} — {}", s.what),
                drops,
            })
        }
    };
    if !chain.cyclic {
        if pos == Some(0) {
            add(1, chain.n_term)
        }
        if pos == Some(chain.len() - 1) {
            add(2, chain.c_term)
        }
    }
    add(3, None);
    out
}

/// The attachment points the dialog proposes for a pair of residues: side
/// chain to side chain when both have one, else a side chain to the other's
/// free backbone point.
pub fn suggest_points(d: &Doc, a: usize, b: usize) -> Option<(u8, u8)> {
    let (pa, pb) = (attachment_points(d, a), attachment_points(d, b));
    let has = |v: &[Point], r: u8| v.iter().any(|p| p.r == r);
    for (x, y) in [(3, 3), (3, 2), (2, 3), (3, 1), (1, 3), (2, 1), (1, 2)] {
        if has(&pa, x) && has(&pb, y) {
            return Some((x, y));
        }
    }
    None
}

/// The attachment points bond `k` joins, as the Attachments dialog recorded
/// them: `(point at the bond's first atom, point at its second)`. A
/// cross-link drawn before this was recorded is a side-chain pair.
pub fn bridge_points(d: &Doc, k: usize) -> Option<(u8, u8)> {
    let m = d.meta(k);
    if !m.bridged {
        return None;
    }
    Some(m.points.unwrap_or((3, 3)))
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
    /// Residue atom → the bond id on its N side, for a chain end with
    /// nothing drawn on its C (or 3') side whose other bonds are side-chain
    /// bridges (verify-14: with the termini hidden, a C-terminal Cys in a
    /// disulfide was read with the bridge on its C point and lost its OH).
    open_c: std::collections::HashMap<usize, usize>,
    /// Bond id → its index now.
    slot: Vec<usize>,
}
impl Plan {
    pub fn new(d: &Doc) -> Self {
        let mut sides = std::collections::HashMap::new();
        let mut tails = std::collections::HashMap::new();
        let mut open_c = std::collections::HashMap::new();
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
                    // A chain end whose terminus a bridge replaced (side
                    // chain to tail, R13-5): the backbone bond keeps the
                    // N-side point and the bridge takes the other one.
                    (Some(p), None) => {
                        let bridge = (0..d.bonds.len()).find(|&k| (d.bonds[k].0 == i || d.bonds[k].1 == i) && is_cross_link(d, k) && bridge_points(d, k).is_some_and(|x| if d.bonds[k].0 == i { x.0 } else { x.1 } == 2));
                        match (bond_of(i, p), bridge) {
                            (Some(a), Some(b)) if a != b => {
                                sides.insert(i, (a, b));
                            }
                            // Only bridges besides the backbone: a BLOB or a
                            // drawn atom on the end takes its C point.
                            (Some(a), None) if (0..d.bonds.len()).all(|k| k == a || (d.bonds[k].0 != i && d.bonds[k].1 != i) || is_cross_link(d, k)) => {
                                open_c.insert(i, a);
                            }
                            _ => {}
                        }
                    }
                    _ => {}
                }
            }
        }
        Plan {
            sides,
            tails,
            open_c,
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
        if let Some(&n) = self.open_c.get(&i) {
            self.rank(d, i, 0, n);
            return false;
        }
        let Some(&(n, c)) = self.sides.get(&i) else { return false };
        self.rank2(d, i, n, c);
        false
    }
    /// True when residue `i` is a chain end with its C (or 3') point open
    /// and side-chain bridges besides its backbone bond: it is read as
    /// bonded once, so the open end keeps its OH, and the bridges move to
    /// their side-chain atoms afterwards (`reattach`).
    pub fn open_c_end(&self, i: usize) -> bool {
        self.open_c.contains_key(&i)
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
pub fn reattach(d: &mut Doc, doc: &Doc, origin: &mut Vec<usize>) {
    // A group drawn on a residue goes on its side chain (R18-1).
    crate::side_groups::to_side_chain(d, doc, origin);
    let bridges: Vec<(usize, usize, (u8, u8))> = (0..doc.bonds.len())
        .filter(|&k| is_cross_link(doc, k))
        .filter_map(|k| bridge_points(doc, k).map(|p| (doc.bonds[k].0, doc.bonds[k].1, p)))
        .collect();
    // A second link a backbone bond also stands for (R14-3): a new bond.
    let alsos: Vec<(usize, usize, (u8, u8))> = (0..doc.bonds.len())
        .filter_map(|k| doc.meta(k).also.map(|p| (doc.bonds[k].0, doc.bonds[k].1, p)))
        .filter(|&(a, b, _)| is_residue(doc, a) && is_residue(doc, b))
        .collect();
    if bridges.is_empty() && alsos.is_empty() {
        return;
    }
    // The atoms a residue expanded into, in the order Expand Label appends
    // them, so a place of `crate::labels::nickname_places` names one atom:
    // place 0 is the residue atom itself.
    let added = |d: &Doc, res: usize| -> Vec<usize> {
        (0..d.atoms.len()).filter(|&i| i != res && origin.get(i) == Some(&res)).collect()
    };
    let mut gone: Vec<usize> = vec![];
    for (a, b, (ra, rb)) in bridges {
        let (Some(sa), Some(sb)) = (site(&doc.atoms[a].e, ra), site(&doc.atoms[b].e, rb)) else { continue };
        let (xa, xb) = (added(d, a), added(d, b));
        let place = |res: usize, list: &[usize], p: usize| if p == 0 { Some(res) } else { list.get(p - 1).copied() };
        let (Some(pa), Some(pb)) = (place(a, &xa, sa.at), place(b, &xb, sb.at)) else { continue };
        let Some(k) = d
            .bonds
            .iter()
            .position(|x| (origin.get(x.0), origin.get(x.1)) == (Some(&a), Some(&b)) || (origin.get(x.0), origin.get(x.1)) == (Some(&b), Some(&a)))
        else {
            continue;
        };
        if d.bonds[k].0 != pa || d.bonds[k].1 != pb {
            d.bonds[k].0 = pa;
            d.bonds[k].1 = pb;
        }
        // The leaving group of a condensation (the OH of a side-chain acid).
        for (res, list, s) in [(a, &xa, &sa), (b, &xb, &sb)] {
            if let Some(l) = s.leaves.and_then(|p| place(res, list, p)) {
                gone.push(l)
            }
        }
    }
    for (a, b, (ra, rb)) in alsos {
        let (Some(sa), Some(sb)) = (site(&doc.atoms[a].e, ra), site(&doc.atoms[b].e, rb)) else { continue };
        let (xa, xb) = (added(d, a), added(d, b));
        let place = |res: usize, list: &[usize], p: usize| if p == 0 { Some(res) } else { list.get(p - 1).copied() };
        let (Some(pa), Some(pb)) = (place(a, &xa, sa.at), place(b, &xb, sb.at)) else { continue };
        if pa != pb && d.find(pa, pb).is_none() {
            d.link(pa, pb, 1);
        }
        // A free C-terminal point expanded as an acid: its hydroxyl leaves.
        for (res, r, p) in [(a, ra, pa), (b, rb, pb)] {
            if r != 2 {
                continue;
            }
            let oh = d.bonds.iter().find_map(|x| {
                let o = if x.0 == p { x.1 } else if x.1 == p { x.0 } else { return None };
                (x.2 == 1 && d.atoms[o].e == "O" && origin.get(o) == Some(&res) && degree(d, o) == 1).then_some(o)
            });
            gone.extend(oh)
        }
        for (res, list, s) in [(a, &xa, &sa), (b, &xb, &sb)] {
            if let Some(l) = s.leaves.and_then(|p| place(res, list, p)) {
                gone.push(l)
            }
        }
    }
    gone.retain(|&i| i < d.atoms.len());
    gone.sort_unstable();
    gone.dedup();
    if gone.is_empty() {
        return;
    }
    d.remove(gone.clone());
    for &i in gone.iter().rev() {
        if i < origin.len() {
            origin.remove(i);
        }
    }
}

/// Expand: replaces every residue of `chain` with its atoms, the same way
/// Expand Label does for one label.
pub fn expand(d: &mut Doc, chain: &Chain) -> Result<()> {
    let old: std::collections::HashSet<(u32, u32)> = d.atoms.iter().map(|a| (a.p.x.to_bits(), a.p.y.to_bits())).collect();
    let r = expand_residues(d, chain);
    // A second link of two residues (R14-3, `BondMeta::also`) is a bond of
    // its own once they are atoms; left on the backbone bond it was written
    // as a second, `Bridged` bond between the same two atoms (verify-19:
    // the expanded A-K-E-F with a K-E lactam did not load in ChemScript).
    for k in 0..d.bonds.len() {
        let Bond(a, b, _) = d.bonds[k];
        if d.meta(k).also.is_some() && !(is_residue(d, a) && is_residue(d, b)) {
            d.meta_mut(k).also = None
        }
    }
    if r.is_ok() {
        // Atoms the expansion placed (a drawn atom keeps its place).
        let new: Vec<bool> = d.atoms.iter().map(|a| !old.contains(&(a.p.x.to_bits(), a.p.y.to_bits()))).collect();
        crate::expansion_layout::tidy(d, &new);
    }
    r
}

fn expand_residues(d: &mut Doc, chain: &Chain) -> Result<()> {
    // An unknown monomer has no atoms to show (R14-3).
    if let Some(&u) = chain.residues.iter().find(|&&i| crate::helm_extra::is_unknown(d, i)) {
        return Err(format!("{} is an unknown monomer with no structure: replace it before expanding", d.atoms[u].e));
    }
    // Library residues are built from their monomers, stereo included
    // (R13-3); other residues are expanded label by label.
    // A group on a residue's nitrogen replaces the drawn H terminus there;
    // a residue left over full is refused (R19-P), as by every export.
    if let Some(c) = crate::residue_export::prepare_chain(d, chain)? {
        return expand(d, &c);
    }
    if let Some(r) = crate::residue_lib::expand_chain(d, chain) {
        return r;
    }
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
    reattach(d, &before, &mut origin);
    // Library residues keep their monomers' configuration (R17-3).
    crate::residue_expand::configure(d, &before, &origin, &chain.residues);
    Ok(())
}

/// Contract: recognises the residues of a full-atom biopolymer and draws
/// it as a contracted chain again. The drawing keeps its place.
pub fn contract(d: &mut Doc, ids: &[usize]) -> Result<()> {
    // The contracted drawing is the same molecule or nothing changes
    // (review-17: part of an expanded chain read as a HELM with inline
    // residues, and its bonds to the atoms left out were dropped).
    let before = d.clone();
    let formula = |d: &Doc| crate::labels::expanded_plain(d).analyze().formula();
    contract_selected(d, ids)?;
    if formula(d) != formula(&before) {
        *d = before;
        return Err("Contract Residues needs the whole chain: the selection is bonded to atoms left out of it".into());
    }
    Ok(())
}

fn contract_selected(d: &mut Doc, ids: &[usize]) -> Result<()> {
    let ids: Vec<usize> = if ids.is_empty() { (0..d.atoms.len()).collect() } else { ids.to_vec() };
    if ids.is_empty() {
        return Err("Nothing to contract".into());
    }
    if let Some(r) = contract_around_blobs(d, &ids) {
        return r;
    }
    let sub = d.subset(&ids);
    // The monomers come from the HELM the drawing reads as (R12-H1), so
    // the monomer library decides what a residue is.
    // The chains one below the other, the first where the drawing was.
    // Read once: the inline-residue fallback below takes the same text
    // (review-22: a protected 200-mer was read twice per right-click).
    let text = crate::helm_read::helm_of(&sub);
    let read = text.clone().and_then(|t| crate::helm::Helm::parse(&t));
    let built = match read.and_then(|h| contracted(&h, sub.bounds().0, &d.display.bio, step(d))) {
        Ok(b) => b,
        // Library residues with atoms drawn on them (R17-3).
        Err(e) => match crate::residue_expand::contracted_with_extras(&sub, sub.bounds().0, &d.display.bio, step(d), Some(text.as_deref().ok())) {
            Some(b) => b,
            // Inline-SMILES residues (no library monomer fits them): the
            // library residues contracted and the inline ones left as their
            // atoms, as Paste Special ▸ HELM draws them (verify-17:
            // "No residue structure for <SMILES>").
            None => text.ok().and_then(|t| inline_contracted(&sub, d, &t)).ok_or(e)?,
        },
    };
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

/// Contract Residues of an expanded chain with BLOBs bonded to its atoms
/// (verify-17: an expanded `PEPTIDE1{A.G.C}|BLOB1{Bead}` with the bead on
/// Cys could not be contracted, as a BLOB is read only on a residue). The
/// residue each BLOB is on is found by marking the atom it is bonded to with
/// an isotope (that residue alone then reads as an inline monomer); the rest
/// is contracted without the BLOBs, which are bonded to those residues
/// again. `None` when no selected BLOB is bonded to a drawn atom.
fn contract_around_blobs(d: &mut Doc, ids: &[usize]) -> Option<Result<()>> {
    let blobs: Vec<usize> = ids.iter().copied().filter(|&i| crate::blob::is_blob(d, i)).collect();
    if blobs.is_empty() {
        return None;
    }
    let links: Vec<(usize, usize, u8)> = d
        .bonds
        .iter()
        .filter_map(|b| match (blobs.contains(&b.0), blobs.contains(&b.1)) {
            (true, false) => Some((b.0, b.1, b.2)),
            (false, true) => Some((b.1, b.0, b.2)),
            _ => None,
        })
        .collect();
    if links.is_empty() || links.iter().any(|l| !ids.contains(&l.1)) || links.iter().all(|l| is_residue(d, l.1)) {
        return None;
    }
    let mut w = d.clone();
    let mut core: Vec<usize> = ids.iter().copied().filter(|i| !blobs.contains(i)).collect();
    // The point each BLOB took: R2 on a carbonyl carbon (its OH cap is drawn
    // back for the reading, else the residue reads as an aldehyde), R1 on a
    // nitrogen, a side chain's otherwise.
    let carbonyl = |c: usize| d.atoms[c].e == "C" && d.bonds.iter().any(|b| (b.0 == c || b.1 == c) && crate::model::bond_order(b.2) == 2. && d.atoms[b.0 + b.1 - c].e == "O");
    let mut points = vec![];
    for &(_, j, _) in &links {
        let point = if carbonyl(j) {
            let o = w.add(d.atoms[j].p + vec2(0., d.bond_length() * 0.5), "O");
            w.link(j, o, 1);
            core.push(o);
            2
        } else if d.atoms[j].e == "N" {
            1
        } else {
            3
        };
        points.push(point);
    }
    let sub = w.subset(&core);
    let h = crate::helm_read::helm_of(&sub).and_then(|t| crate::helm::Helm::parse(&t)).ok()?;
    let flat = |h: &crate::helm::Helm| -> Option<Vec<Vec<crate::helm::Elem>>> { h.polymers.iter().map(|p| p.expanded(crate::helm_build::MAX_MONOMERS).ok()).collect() };
    let plain = flat(&h)?;
    if plain.iter().flatten().any(|e| e.id.contains('*')) {
        return None;
    }
    // (BLOB, polymer, position, bond order, point).
    let mut on: Vec<(usize, usize, usize, u8, u8)> = vec![];
    for (&(b, j, order), &point) in links.iter().zip(&points) {
        let mut marked = sub.clone();
        let at = core.iter().position(|&x| x == j)?;
        let a = &mut marked.atoms[at];
        a.isotope = match a.e.as_str() {
            "C" => 13,
            "N" => 15,
            "O" => 18,
            "S" => 34,
            _ => return None,
        };
        let m = crate::helm_read::helm_of(&marked).and_then(|t| crate::helm::Helm::parse(&t)).ok()?;
        let f = flat(&m)?;
        if f.len() != plain.len() || f.iter().zip(&plain).any(|(x, y)| x.len() != y.len()) {
            return None;
        }
        let spots: Vec<(usize, usize)> = f.iter().enumerate().flat_map(|(k, ms)| ms.iter().enumerate().filter(|(_, e)| e.id.contains('*')).map(move |(n, _)| (k, n))).collect();
        let [(k, n)] = spots[..] else { return None };
        on.push((b, k, n, order, point));
    }
    let before = w.atoms.len();
    if let Err(e) = contract(&mut w, &core) {
        return Some(Err(e));
    }
    let offset = before - core.len();
    let mut cs: Vec<Chain> = chains(&w).into_iter().filter(|c| c.residues.iter().all(|&r| r >= offset)).collect();
    cs.sort_by_key(|c| c.residues.iter().min().copied());
    if cs.len() != h.polymers.len() {
        return None;
    }
    let mut gone = vec![];
    for (b, k, n, order, point) in on {
        let spot = polymer_labels(&h.polymers[k]).ok()?.1;
        let c = &cs[k];
        let r = *c.residues.get(*spot.get(n)?)?;
        let nb = b - core.iter().filter(|&&x| x < b).count();
        w.link(nb, r, order);
        // The BLOB takes the end's place: its terminus label goes.
        match point {
            2 if c.residues.last() == Some(&r) => gone.extend(c.c_term),
            1 if c.residues.first() == Some(&r) => gone.extend(c.n_term),
            _ => {}
        }
    }
    w.remove(gone);
    sync(&mut w);
    *d = w;
    Some(Ok(()))
}

/// Contract Residues of a full-atom peptide `sub` that reads as a HELM with
/// inline-SMILES residues: `crate::inline_chain::paste`'s drawing of that
/// HELM, its top left at `sub`'s. `None` when it has no inline residue or
/// is not drawn so. `text` is the HELM `sub` reads as.
fn inline_contracted(sub: &Doc, target: &Doc, text: &str) -> Option<Doc> {
    if !text.contains("[*:") {
        return None;
    }
    let h = crate::helm::Helm::parse(text).ok()?;
    let full = crate::helm_build::to_doc(&h, crate::monomers::global()).ok()?;
    let mut out = crate::inline_chain::paste(&h, target, &full, step(target))?;
    // A chain of inline residues only is drawn as its atoms: nothing to
    // contract (R22-1: such a chain now reads as HELM, and Contract
    // Residues of N-ethyl-Leu-D-allo-Ile redrew the same atoms).
    if out.analyze().formula() != sub.analyze().formula() || chains(&out).is_empty() {
        return None;
    }
    let shift = sub.bounds().0 - out.bounds().0;
    for a in &mut out.atoms {
        a.p += shift
    }
    Some(out)
}

/// The contracted drawing of a peptide, DNA or RNA HELM: one residue label per
/// monomer, the chains one below the other from `at`, with their ring
/// closures and cross-links (Contract Residues, and Paste Special ▸ HELM
/// since R13-3).
/// One polymer of a HELM as a contracted chain: the residue labels, the
/// residue of each HELM position (1-based, `usize::MAX` where the monomer
/// is no residue of its own: a cap drawn as a terminus, a base or phosphate
/// of the nucleotide before it), and whether the chain ends in a C-terminal
/// amide or starts with an N-acetyl cap.
pub fn polymer_labels(p: &crate::helm::Polymer) -> Result<(Vec<String>, Vec<usize>, bool, bool)> {
    // Repeats (`(A.G)'3'`) are written out, as HELM positions count
    // them (R14-3); a range (`'2-4'`) has no single structure.
    let mut flat: Vec<(String, bool)> = p
        .expanded(crate::helm_build::MAX_MONOMERS)
        .map_err(|e| format!("Contract Residues cannot read this polymer: {e}"))?
        .into_iter()
        .map(|e| (e.id, e.branch))
        .collect();
    if p.kind == PolymerType::Rna {
        let (labels, spot) = nucleotide_labels(&flat)?;
        return Ok((labels, spot, false, false));
    }
    if flat.iter().any(|(_, branch)| *branch) {
        return Err("Contract Residues cannot read a branch".into());
    }
    // A C-terminal amide cap (`[am]`) is the chain's "NH2" terminus
    // (review R13; it was refused, so an amide chain pasted and
    // Biomolecule-Editor-applied as atoms).
    let am = flat.len() > 1 && flat.last().is_some_and(|(id, _)| id == "am");
    if am {
        flat.pop();
    }
    // An N-terminal acetyl cap (`[ac]`) is the chain's "Ac"
    // terminus (R14-0; such a chain pasted as atoms). Its HELM
    // position 1 has no residue, so a connection to it is refused.
    let ac = flat.len() > 1 && flat.first().is_some_and(|(id, _)| id == "ac");
    if ac {
        flat.remove(0);
    }
    // The monomer library's residue first, so a peptide `dA` is
    // D-Ala and not the nucleotide label (R13-3).
    // `?` is an unknown monomer: a residue with no structure (R14-3).
    let labels = flat
        .iter()
        .map(|(id, _)| {
            if crate::helm_extra::is_unknown_label(id) {
                return Ok(id.clone());
            }
            crate::residue_lib::peptide_label(id).map_or_else(|| residue_label(id), Ok)
        })
        .collect::<Result<Vec<String>>>()?;
    let spot: Vec<usize> = if ac { std::iter::once(usize::MAX).chain(0..flat.len()).collect() } else { (0..flat.len()).collect() };
    Ok((labels, spot, am, ac))
}

pub fn contracted(h: &crate::helm::Helm, at: V, display: &BioDisplay, step: f32) -> Result<Doc> {
    if h.polymers.is_empty() || h.polymers.iter().any(|p| !matches!(p.kind, PolymerType::Peptide | PolymerType::Rna)) {
        return Err("Contract Residues works on peptide, DNA and RNA chains".into());
    }
    let mut chains: Vec<Vec<String>> = vec![];
    // HELM position (1-based) → residue of the contracted chain: a
    // nucleotide is one residue written as three HELM monomers (R13-5).
    let mut spots: Vec<Vec<usize>> = vec![];
    // Chains that end in a C-terminal amide, and chains that start with an
    // N-acetyl cap.
    let mut amides: Vec<usize> = vec![];
    let mut acetyls: Vec<usize> = vec![];
    for p in &h.polymers {
        // A cyclic strand closing through its last phosphate (R18-2).
        let (labels, spot, amide, acetyl) = match crate::ring_strand::labels(h, p) {
            Some(r) => r.map(|(l, s)| (l, s, false, false))?,
            None => polymer_labels(p)?,
        };
        if amide {
            amides.push(chains.len())
        }
        if acetyl {
            acetyls.push(chains.len())
        }
        chains.push(labels);
        spots.push(spot);
    }
    // Every connection must be drawn again, or the contracted drawing
    // would be another molecule: head to tail closes a ring, side chain to
    // side chain is a cross-link (verify-12: a disulfide was dropped).
    let place = |id: &str, pos: &str| -> Result<(usize, usize)> {
        let k = h.polymers.iter().position(|p| p.id == id).ok_or("Contract Residues cannot read a connection")?;
        let n: usize = pos.parse().map_err(|_| "Contract Residues cannot read a connection position")?;
        let r = spots[k].get(n.wrapping_sub(1)).copied().filter(|&r| r != usize::MAX).ok_or("Contract Residues cannot read a connection position")?;
        Ok((k, r))
    };
    let number = |r: &str| -> Result<u8> {
        r.strip_prefix('R')
            .and_then(|n| n.parse::<u8>().ok())
            .filter(|&n| (1..=3).contains(&n))
            .ok_or_else(|| format!("Contract Residues cannot read the attachment point {r}"))
    };
    let mut cyclic = vec![false; chains.len()];
    let mut links = vec![];
    for c in &h.connections {
        // The closure of a cyclic strand joins its last residue's 3' end to
        // the first residue's 5'-phosphate (R18-2).
        if let Some(k) = h.polymers.iter().position(|p| crate::ring_strand::is_closure(p, c)) {
            let last = chains[k].len() - 1;
            if last >= 2 {
                if std::mem::replace(&mut cyclic[k], true) {
                    return Err("Contract Residues cannot read a connection".into());
                }
            } else if last == 1 {
                links.push(((k, last), 2, (k, 0), 1));
            } else {
                return Err("Contract Residues cannot read a connection".into());
            }
            continue;
        }
        let (a, b) = (place(&c.from, &c.from_pos)?, place(&c.to, &c.to_pos)?);
        let (ra, rb) = (number(&c.from_r)?, number(&c.to_r)?);
        let ends = |x: (usize, usize), r: u8, y: (usize, usize), s: u8| {
            (r, s) == (2, 1) && x.0 == y.0 && x.1 + 1 == chains[x.0].len() && y.1 == 0
        };
        // A ring of two residues (a cyclic dipeptide) has no ring closure
        // of its own: its two residues are already bonded, so it is drawn
        // as a second link on that bond (R14-3).
        if (ends(a, ra, b, rb) || ends(b, rb, a, ra)) && chains[a.0].len() >= 3 {
            if std::mem::replace(&mut cyclic[a.0], true) {
                return Err("Contract Residues cannot read a connection".into());
            }
        } else {
            // Any other link is drawn as a bridge between the two residues
            // at those attachment points (R13-5: not disulfides only).
            links.push((a, ra, b, rb))
        }
    }
    let mut built = Doc::default();
    let mut residues: Vec<Vec<usize>> = vec![];
    for (k, labels) in chains.iter().enumerate() {
        let y = if k == 0 { at.y + step * 0.5 } else { built.bounds().1.y + step * 2. };
        let mut one = build(labels, vec2(at.x, y), display)?;
        if cyclic[k] {
            let c = chain_at(&one, 0).ok_or("Could not read the ring")?;
            cyclize(&mut one, &c)?;
        }
        let c = chain_at(&one, 0).ok_or("Could not read the chain")?;
        if amides.contains(&k) {
            // Hidden termini have no atom to carry the amide.
            let t = c.c_term.filter(|_| !cyclic[k]).ok_or("Contract Residues cannot draw this C-terminal amide")?;
            one.atoms[t].e = "NH2".into();
        }
        if acetyls.contains(&k) {
            if cyclic[k] {
                return Err("Contract Residues cannot draw an acetyl cap on a ring".into());
            }
            // The cap is chemistry: drawn even when the termini are hidden.
            let c = chain_at(&one, 0).ok_or("Could not read the chain")?;
            match c.n_term {
                Some(t) => one.atoms[t].e = "Ac".into(),
                None => {
                    let first = c.residues[0];
                    let t = one.add(one.atoms[first].p - vec2(step, 0.), "Ac");
                    one.link(t, first, 1);
                }
            }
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
    for ((ka, ia), ra, (kb, ib), rb) in links {
        let (a, b) = (residues[ka][ia], residues[kb][ib]);
        // A link at a backbone point drops that end's terminus label, so the
        // residues after it move up.
        let mut drops: Vec<usize> = [(a, ra), (b, rb)]
            .iter()
            .filter_map(|&(i, r)| attachment_points(&built, i).into_iter().find(|p| p.r == r).and_then(|p| p.drops))
            .collect();
        drops.sort_unstable();
        drops.dedup();
        match built.find(a, b) {
            // Already bonded (neighbours, or the two ends of a ring): the
            // bond carries this link too (R14-3).
            Some(_) => crate::helm_extra::add_also(&mut built, a, ra, b, rb, &drops)?,
            None => cross_link_at(&mut built, a, ra, b, rb)?,
        }
        for v in residues.iter_mut() {
            for x in v.iter_mut() {
                *x -= drops.iter().filter(|&&g| g < *x).count()
            }
        }
    }
    built.display.bio = display.clone();
    Ok(built)
}

/// Residue labels of an RNA or DNA polymer written as HELM monomers, with
/// the residue each HELM position belongs to (R13-5). A strand's phosphate
/// belongs to the nucleotide on its 3' side, which is how the reference
/// program's own nicknames are cut (`dA` is a nucleoside, `DNAA` the same
/// nucleoside with its 5'-phosphate). Since R15-3 any sugar, base and
/// phosphate of the monomer library makes a residue
/// (`crate::nucleotide_parts::residue_label`: the nickname table's label
/// where it has one, else `sP-LR(A)`), so modified strands (LNA, MOE,
/// 5-methylcytosine gapmers) paste contracted too.
pub(crate) fn nucleotide_labels(flat: &[(String, bool)]) -> Result<(Vec<String>, Vec<usize>)> {
    use crate::monomer_window::Part;
    let lib = crate::monomers::global();
    let part = |id: &str| lib.find(PolymerType::Rna, id).and_then(crate::monomer_window::part_of);
    // Per residue: its sugar and the phosphate on its 5' side.
    let mut sugars: Vec<(String, Option<String>)> = vec![];
    let mut spot: Vec<usize> = vec![usize::MAX; flat.len()];
    let mut bases: Vec<Option<String>> = vec![];
    let mut pending: Option<usize> = None;
    for (k, (id, branch)) in flat.iter().enumerate() {
        if *branch {
            let cur = bases.len().checked_sub(1).ok_or("Contract Residues cannot read this strand")?;
            if bases[cur].is_some() {
                return Err("Contract Residues cannot read a nucleotide with two bases".into());
            }
            if part(id) != Some(Part::Base) {
                return Err(format!("Contract Residues has no residue for the base {id}"));
            }
            bases[cur] = Some(id.clone());
            spot[k] = cur;
            continue;
        }
        match part(id) {
            Some(Part::Sugar) => {
                sugars.push((id.clone(), pending.map(|p| flat[p].0.clone())));
                bases.push(None);
                let cur = sugars.len() - 1;
                if let Some(p) = pending.take() {
                    spot[p] = cur
                }
                spot[k] = cur;
            }
            Some(Part::Phosphate) => {
                if pending.is_some() {
                    return Err("Contract Residues cannot read two phosphates in a row".into());
                }
                pending = Some(k);
            }
            _ => return Err(format!("Contract Residues has no residue for the monomer {id}")),
        }
    }
    if pending.is_some() {
        return Err("Contract Residues cannot draw a strand that ends in a phosphate; keep it expanded".into());
    }
    let mut out = vec![];
    for (k, (sugar, phosphate)) in sugars.iter().enumerate() {
        let base = bases[k].clone().ok_or("Contract Residues cannot read a sugar without a base")?;
        let label = crate::nucleotide_parts::residue_label(sugar, &base, phosphate.as_deref()).map_err(|e| format!("Contract Residues has no residue for {sugar}({base}): {e}"))?;
        residue_label(&label).map_err(|_| format!("Contract Residues has no residue for {label}"))?;
        out.push(label)
    }
    if out.is_empty() {
        return Err("Contract Residues cannot read this strand".into());
    }
    if spot.contains(&usize::MAX) {
        return Err("Contract Residues cannot read this strand".into());
    }
    Ok((out, spot))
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
    // A residue made from library parts ends in `(base)` (R15-3).
    let base = crate::nucleotide_parts::base_letter(label).or_else(|| label.chars().last())?;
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
    let cs = chains(d);
    // ChemDraw also marks each residue node with its number as an
    // annotation; Bondpaper's own chains carry the same one.
    let residues: Vec<usize> = cs.iter().flat_map(|c| c.residues.clone()).collect();
    d.annotations.retain(|a| match a.subject {
        crate::annotate::Subject::Atom(i) => !residues.contains(&i) || a.entries.iter().any(|(k, _)| k != "Residue"),
        _ => true,
    });
    for c in &cs {
        // (Counting an acetyl cap as ChemDraw does, R16-3.)
        let base = crate::residue_display::number_base(d, c);
        for (k, &i) in c.residues.iter().enumerate() {
            d.annotations.push(crate::annotate::Annotation {
                subject: crate::annotate::Subject::Atom(i),
                entries: vec![("Residue".into(), (k + 1 + base).to_string())],
            })
        }
    }
    for c in &cs {
        // Each chain by its own settings (Object Settings, R13-4).
        let disp = crate::bio_display::of_chain(d, c);
        // ChemDraw counts an acetyl cap as residue 1 (R16-3, fixture 41f).
        let base = crate::residue_display::number_base(d, c);
        for (k, &i) in c.residues.iter().enumerate() {
            // Show Block Number numbers the ends of each block, Show Residue
            // ID every residue (R13-4).
            let mut show = crate::bio_display::numbered(&disp, k + 1, c.len());
            // A residue's own Show Residue ID (R16-3).
            if let Some(own) = crate::residue_display::own_id(d, i) {
                show = Some(own)
            }
            if show.is_some() {
                let n = k + 1 + base;
                if show == Some(true) {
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

/// The terminus atoms of chain `c` that hiding the termini removes: those
/// the residues imply anyway (H and OH for a peptide; every terminus of a
/// strand). A peptide cap that is chemistry of its own (an N-acetyl "Ac",
/// a C-terminal amide "NH2") stays drawn, so hiding the termini does not
/// change the molecule (R14-0). Nor does a terminus on an end residue that
/// carries a BLOB on its side chain: without it the BLOB would read as
/// joined at that end (review 14: hiding the termini of `G.K` with a Bead on
/// the Lys side chain changed the formula and Copy As HELM's `R3` to `R2`).
pub fn hideable_termini(d: &Doc, c: &Chain) -> Vec<usize> {
    let blob_on = |r: usize| d.bonds.iter().any(|b| (b.0 == r || b.1 == r) && crate::blob::is_blob(d, b.0 + b.1 - r));
    let (Some(&first), Some(&last)) = (c.residues.first(), c.residues.last()) else { return vec![] };
    let n_term = c.n_term.filter(|_| !blob_on(first) && !group_on_end(d, c, first));
    let c_term = c.c_term.filter(|_| !blob_on(last) && !group_on_end(d, c, last));
    if c.kind != PolymerType::Peptide {
        return n_term.into_iter().chain(c_term).collect();
    }
    let labels: Vec<String> = c.residues.iter().map(|&i| d.atoms[i].e.clone()).collect();
    let (n, cterm) = chain_termini(&labels);
    let n_term = n_term.filter(|&t| d.atoms[t].e == n);
    let c_term = c_term.filter(|&t| d.atoms[t].e == cterm);
    n_term.into_iter().chain(c_term).collect()
}

/// Whether end residue `r` of chain `c` has a group drawn on it (a bond to
/// an atom that is no residue and not the chain's terminus label). Its
/// terminus label is then neither hidden nor drawn by Show Terminal Groups
/// (review-18: a group on a residue label takes the side-chain point when
/// both backbone points are taken, a drawn terminus included, so hiding
/// the H of H-Lys(Boc)-… moved the Boc from Nε to Nα, and hiding the OH of
/// …-Asp(OtBu)-OH made the tBu a ketone on the C terminus).
fn group_on_end(d: &Doc, c: &Chain, r: usize) -> bool {
    d.bonds.iter().any(|b| {
        if b.0 != r && b.1 != r {
            return false;
        }
        let g = b.0 + b.1 - r;
        !is_residue(d, g) && Some(g) != c.n_term && Some(g) != c.c_term && !crate::blob::is_blob(d, g)
    })
}

/// Draws the missing N (5') or C (3') terminus label of chain `c` (`last`
/// for the C end), as Show Terminal Groups draws it.
pub fn add_terminus(d: &mut Doc, c: &Chain, last: bool) {
    if c.cyclic || c.residues.is_empty() || (if last { c.c_term.is_some() } else { c.n_term.is_some() }) {
        return;
    }
    let labels: Vec<String> = c.residues.iter().map(|&i| d.atoms[i].e.clone()).collect();
    let (n, cterm) = chain_termini(&labels);
    let s = step(d);
    if last {
        let r = *c.residues.last().unwrap();
        let t = d.add(d.atoms[r].p + vec2(s, 0.), cterm);
        d.link(r, t, 1);
    } else {
        let r = c.residues[0];
        let t = d.add(d.atoms[r].p - vec2(s, 0.), n);
        d.link(t, r, 1);
    }
}

/// Show/hide the terminus labels of every chain.
pub fn set_termini(d: &mut Doc, on: bool) {
    d.display.bio.termini = on;
    // A chain with settings of its own keeps them (R13-4). Labels are
    // added first and removed together, so no index moves under the loop.
    let mut gone = vec![];
    for c in chains(d) {
        if crate::bio_display::of_chain(d, &c).termini {
            chain_termini_shown(d, &c, true)
        } else {
            gone.extend(hideable_termini(d, &c))
        }
    }
    gone.sort_unstable();
    gone.dedup();
    if !gone.is_empty() {
        d.remove(gone)
    }
    sync(d);
}

/// Shows or hides the terminus labels of one chain (R13-4: per chain, for
/// the residue context menu and Object Settings).
pub fn chain_termini_shown(d: &mut Doc, c: &Chain, on: bool) {
    let cs = [c.clone()];
    if on {
        for c in &cs {
            if c.cyclic {
                continue;
            }
            let labels: Vec<String> = c.residues.iter().map(|&i| d.atoms[i].e.clone()).collect();
            let (n, cterm) = chain_termini(&labels);
            let first = c.residues[0];
            let last = *c.residues.last().unwrap();
            // Not at an end a BLOB takes.
            if c.n_term.is_none() && crate::blob_ends::end_blob(d, c, false).is_none() && !group_on_end(d, c, first) {
                let s = step(d);
                let p = d.atoms[first].p - vec2(s, 0.);
                let t = d.add(p, n);
                d.link(t, first, 1);
            }
            if c.c_term.is_none() && crate::blob_ends::end_blob(d, c, true).is_none() && !group_on_end(d, c, last) {
                let s = step(d);
                let p = d.atoms[last].p + vec2(s, 0.);
                let t = d.add(p, cterm);
                d.link(last, t, 1);
            }
        }
    } else {
        let mut gone: Vec<usize> = cs.iter().flat_map(|c| hideable_termini(d, c)).collect();
        gone.sort_unstable();
        gone.dedup();
        if !gone.is_empty() {
            d.remove(gone)
        }
    }
}

// -------------------------------------------------------------- exchange

/// Sequence attributes of a fragment that is one biopolymer chain, in the
/// reference program's vocabulary. Written for Bondpaper's own documents
/// only: a document read from ChemDraw keeps the attributes it came with
/// (`crate::resave`).
pub fn fragment_attrs(d: &Doc, group: &[usize]) -> String {
    if d.source.is_some() {
        // Only the amino-acid style the user toggled (R13-3) and the
        // chain's own display settings that changed (R13-4).
        return crate::residue_lib::kept_style_attr(d, group) + &crate::bio_display::kept_attrs(d, group);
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
    // The chain's own settings (Object Settings, R13-4) or the document's.
    let b = &crate::bio_display::of_chain(d, &chain);
    let yn = |v: bool| if v { "yes" } else { "no" };
    format!(
        r#"{} ShowSequenceTermini="{}" ShowSequenceBonds="{}" ShowResidueID="{}" ResidueZigZag="{}" ResidueWrapCount="{}" ResidueBlocks="{}" ResidueBlockCount="{}" ShowSequenceUnlinkedBranches="{}"{}"#,
        sequence_type(d, &chain, b),
        yn(b.termini),
        yn(b.bonds),
        yn(b.ids),
        yn(b.zigzag),
        b.wrap.max(1),
        yn(b.blocks),
        b.block_count.max(1),
        yn(b.unlinked_branches),
        crate::bio_display::own_fragment_attrs(b)
    )
}

/// `SequenceType` of a chain (and `AminoAcidTermini` for a peptide): the
/// values of ChemDraw's own SequenceType table (CoreChemistryCommon.dll:
/// Unknown 0, Peptide 1, Peptide1 2, Peptide3 3, DNA 4, RNA 5,
/// Biopolymer 6). DNA and RNA strands are no longer written as peptides
/// (R13-2, bug X1).
fn sequence_type(d: &Doc, chain: &Chain, b: &BioDisplay) -> String {
    match chain.kind {
        PolymerType::Peptide => format!(
            r#" SequenceType="{}" AminoAcidTermini="{}""#,
            // The style most of its residues show (R16-3: per residue).
            if crate::residue_display::chain_one_letter(d, chain) { "Peptide1" } else { "Peptide3" },
            b.termini_style.name()
        ),
        PolymerType::Rna => {
            let dna = chain.residues.iter().any(|&i| crate::residue_keys::kind_of(&d.atoms[i].e) == Some(crate::residue_keys::Polymer::Dna));
            format!(r#" SequenceType="{}""#, if dna { "DNA" } else { "RNA" })
        }
        _ => String::new(),
    }
}

/// Node attributes of a residue or terminus of a Bondpaper biopolymer.
pub fn node_attrs(d: &Doc, i: usize) -> String {
    // A BLOB (R14-5), on any document.
    if crate::blob::is_blob(d, i) {
        return crate::blob::node_attr(d, i).into();
    }
    // A line break after a residue (Alt+Enter, R13-4) is kept in the
    // layout alone since R14-2 (`crate::bio_forms`).
    if d.source.is_some() {
        // A residue's own Show Residue ID set since (R16-3) wins over the
        // kept value; the rest is kept as ChemDraw wrote it.
        return if is_residue(d, i) { crate::residue_display::id_attr(d, i) } else { String::new() };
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
    // The residue's own Show Residue ID, as on ChemDraw's nodes (R16-3).
    format!(r#" ExternalConnectionType="{ty}" ResidueID="{n}"{}"#, crate::residue_display::id_attr(d, i))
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
        // The attachment points the bridge joins are written as the
        // reference program writes them, by the residue nodes' connection
        // points and `BondOrdering` (R14-2, `crate::bio_forms`); the
        // private `BondpaperBridgePoints` of older files is still read.
        return String::new();
    }
    let Some(chain) = chain_at(d, a) else { return String::new() };
    let conn = match (chain.index_of(a), chain.index_of(b)) {
        (Some(x), Some(y)) if chain.cyclic && (x.abs_diff(y) + 1 == chain.len()) => r#" Connectivity="Cyclic""#,
        (Some(x), Some(y)) if x.abs_diff(y) == 1 => r#" Connectivity="Staggered""#,
        _ => "",
    };
    // A second link on the bond (R14-3) is a second bond since R14-2
    // (`crate::bio_forms::second_link_xml`); older files' private
    // `BondpaperAlsoPoints` is still read.
    conn.to_string()
}

/// Reads the attachment points of a bridge from Bondpaper's own CDXML
/// (`crate::visual_fix::read_bond` calls this for each bond).
pub fn read_bond(n: roxmltree::Node, d: &mut Doc, k: usize) {
    crate::helm_extra::read_also(n, d, k);
    let Some(v) = n.attribute("BondpaperBridgePoints") else { return };
    let r: Vec<u8> = v.split(',').filter_map(|x| x.trim().parse().ok()).filter(|&x| (1..=3).contains(&x)).collect();
    if let [a, b] = r[..] {
        d.meta_mut(k).points = Some((a, b))
    }
}

/// Show Unlinked Branches: a short stub with a dot at each attachment point
/// of a residue that nothing is linked to, so the places where a bridge can
/// start are visible. The setting is the reference program's
/// (`ShowSequenceUnlinkedBranches`); how it draws them is not known yet, so
/// this is Bondpaper's own mark (R13-5).
pub fn unlinked_marks(d: &Doc) -> Vec<crate::render::Mark> {
    if !d.display.bio.unlinked_branches && !crate::bio_display::any_override(d) {
        return vec![];
    }
    let mut out = vec![];
    let s = step(d) * 0.5;
    for c in chains(d) {
        // Per chain since R13-4 (Object Settings, the residue menu).
        if !crate::bio_display::of_chain(d, &c).unlinked_branches {
            continue;
        }
        for &i in &c.residues {
            let free = attachment_points(d, i).into_iter().filter(|p| p.r == 3 && p.drops.is_none()).count();
            if free == 0 {
                continue;
            }
            let p = d.atoms[i].p;
            let down = vec2(0., s);
            let (a, b) = (p + down * 0.45, p + down);
            out.push(crate::render::Mark::Line(a, b));
            out.push(crate::render::Mark::Dot(b, (s * 0.1).max(1.), eframe::egui::Color32::from_rgb(70, 78, 92)));
        }
    }
    out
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
    // Toggle Standard Amino Acid Style (R13-3): one style per document in
    // Bondpaper, one-letter when any sequence was written so.
    b.one_letter = root.descendants().any(|n| n.has_tag_name("fragment") && n.attribute("SequenceType") == Some("Peptide1"));
    if let Some(v) = yn(f, "NumberResidueBlocks") {
        b.number_blocks = v
    }
    if let Some(v) = yn(f, "ShowSequenceUnlinkedBranches") {
        b.unlinked_branches = v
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
pub fn palette_kinds() -> [(PolymerType, crate::sequence::Kind, &'static str); 5] {
    use crate::sequence::Kind;
    [
        (PolymerType::Peptide, Kind::Peptide, "Peptide"),
        (PolymerType::Rna, Kind::Rna, "RNA"),
        (PolymerType::Rna, Kind::Dna, "DNA"),
        (PolymerType::Chem, Kind::Peptide, "Chem"),
        // R14-5.
        (PolymerType::Blob, Kind::Peptide, "BLOB"),
    ]
}

/// True when the monomer can start or extend a drawn chain.
pub fn drawable(m: &crate::monomers::Monomer) -> bool {
    if m.role == Role::Branch {
        return false;
    }
    match m.polymer {
        // Any library peptide with R1 and R2 (R13-3).
        PolymerType::Peptide => crate::residue_lib::peptide_label(&m.symbol).is_some(),
        // A BLOB is a labelled box; a nucleotide part is drawable when the
        // nucleotide it makes with the defaults has a residue (R14-5).
        PolymerType::Blob => crate::blob::valid_symbol(&m.symbol),
        PolymerType::Rna if crate::monomer_window::part_of(m).is_some() => crate::monomer_window::Defaults::default().rna.with(m).valid() || crate::monomer_window::Defaults::default().dna.with(m).valid(),
        kind => residue_kind(&m.symbol) == Some(kind),
    }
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
    /// The two residues the Attachments dialog is open for (R13-5); set by
    /// the bond tool as well, so it is a `Cell` too.
    pub attach: std::cell::Cell<Option<(usize, usize)>>,
    /// The attachment points chosen in that dialog.
    pub attach_points: std::cell::Cell<(u8, u8)>,
    /// The Peptide tab's L/D and backbone filters (R14-5).
    pub stereo_filter: crate::monomer_window::StereoFilter,
    pub backbone_filter: crate::monomer_window::BackboneFilter,
    /// The default nucleotide of the RNA and DNA tabs (R14-5).
    pub nucleotide: crate::monomer_window::Defaults,
}
impl BioState {
    pub fn kind(&self) -> crate::sequence::Kind {
        palette_kinds()[self.set.min(4)].1
    }
    pub fn polymer(&self) -> PolymerType {
        palette_kinds()[self.set.min(4)].0
    }
    /// The monomer the tool places, as a residue label.
    pub fn label(&self) -> Option<String> {
        self.label_for(true)
    }
    /// The residue label the tool places as the first residue of a chain
    /// (`first`) or after another one: a nucleotide is its nucleoside or its
    /// 5'-phosphate form (R14-5). `None` for a BLOB, which is no residue.
    pub fn label_for(&self, first: bool) -> Option<String> {
        match self.polymer() {
            PolymerType::Blob => return None,
            PolymerType::Rna => {
                let parts = self.nucleotide.of(self.kind());
                let lib = crate::monomers::global();
                let picked = lib.monomers.iter().find(|m| m.polymer == PolymerType::Rna && m.symbol == self.monomer && crate::monomer_window::part_of(m).is_some());
                if picked.is_some() || residue_kind(&self.monomer) != Some(PolymerType::Rna) {
                    return picked.map_or_else(|| parts.clone(), |m| parts.with(m)).label(first).ok();
                }
            }
            _ => {}
        }
        let m = if self.monomer.is_empty() { "Gly" } else { &self.monomer };
        // A peptide symbol is the library's residue (`dA` is D-Ala there).
        if self.polymer() == PolymerType::Peptide {
            if let Some(l) = crate::residue_lib::peptide_label(m) {
                return Some(l);
            }
        }
        residue_label(m).ok()
    }
}

// ------------------------------------------------------------ the editor

use crate::editor::{Editor, Tool};

/// Monomer tool gesture: a click on empty space places the chosen monomer
/// (starting a chain, or extending the one at the insertion point), a
/// click on a residue moves the insertion point there, and Alt+click
/// replaces that residue with the chosen monomer.
pub fn gesture(ed: &Editor, d: &mut Doc, q: V) {
    let cursor = ed.bio.cursor.get().filter(|&i| i < d.atoms.len() && is_residue(d, i));
    // A BLOB (R14-5): at the end of the chain at the insertion point, on
    // its free side chain, or alone.
    if ed.bio.polymer() == PolymerType::Blob {
        if let Some(i) = crate::bonds::pick_atom(d, q, ed.zoom).filter(|&i| is_residue(d, i)) {
            if !ed.arrow_tool.alt {
                ed.bio.cursor.set(Some(i))
            }
            return;
        }
        let placed = crate::blob::place(d, cursor, q, &ed.bio.monomer).or_else(|_| crate::blob::place(d, None, q, &ed.bio.monomer));
        if placed.is_ok() {
            ed.bio.cursor.set(None)
        }
        return;
    }
    let Some(label) = ed.bio.label() else { return };
    if let Some(i) = crate::bonds::pick_atom(d, q, ed.zoom).filter(|&i| is_residue(d, i)) {
        if ed.arrow_tool.alt {
            let first = chain_at(d, i).is_some_and(|c| c.index_of(i) == Some(0));
            let _ = replace(d, i, &ed.bio.label_for(first).unwrap_or(label));
        } else {
            ed.bio.cursor.set(Some(i))
        }
        return;
    }
    // Extend the chain at the insertion point, else start a new one.
    if let Some(c) = cursor.and_then(|i| chain_at(d, i)) {
        let pos = cursor.and_then(|i| c.index_of(i)).map(|k| k + 1).unwrap_or(c.len());
        let label = ed.bio.label_for(pos == 0).unwrap_or(label);
        if let Ok(j) = insert(d, &c, pos, &label) {
            ed.bio.cursor.set(Some(j))
        }
        return;
    }
    if let Ok(add) = build(&[label], q, &d.display.bio) {
        ed.bio.cursor.set(Some(append(d, &add)))
    }
}

/// The bond tool dropped on another residue: instead of an ordinary bond,
/// Bondpaper asks which attachment points to join (R13-5). Returns true
/// when the gesture is the dialog's and nothing should be drawn.
pub fn bond_between_residues(ed: &Editor, d: &Doc, i: usize, j: usize) -> bool {
    if i == j || i >= d.atoms.len() || j >= d.atoms.len() || !is_residue(d, i) || !is_residue(d, j) || d.find(i, j).is_some() {
        return false;
    }
    let Some(points) = suggest_points(d, i, j) else { return false };
    ed.bio.attach.set(Some((i, j)));
    ed.bio.attach_points.set(points);
    true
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
    if ed.bio.polymer() == PolymerType::Blob {
        ed.error = Some("Click the drawing to place a BLOB; it has no one-letter code".into());
        return true;
    }
    let kind = ed.bio.kind();
    let mut d = ed.doc.clone();
    let cursor = ed.bio.cursor.get().filter(|&i| i < d.atoms.len() && is_residue(&d, i));
    // The tab's default sugar and phosphate for a nucleotide (R14-5): the
    // nucleoside form starts a strand, the 5'-phosphate form extends one.
    let first = cursor.and_then(|i| chain_at(&d, i)).is_none();
    let label = match crate::monomer_window::typed_label(&ed.bio.nucleotide, c, kind, first) {
        Ok(l) => l,
        Err(e) => {
            ed.error = Some(e);
            return true;
        }
    };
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
    /// Structure ▸ Biopolymer ▸ Attachment Points…: asks which points of
    /// the two selected residues to join (R13-5).
    pub fn bio_attachments(&mut self) {
        let res: Vec<usize> = self.selection.atoms.iter().copied().filter(|&i| is_residue(&self.doc, i)).collect();
        if res.len() != 2 {
            self.error = Some("Select exactly two residues to link".into());
            return;
        }
        match suggest_points(&self.doc, res[0], res[1]) {
            Some(p) => {
                self.bio.attach.set(Some((res[0], res[1])));
                self.bio.attach_points.set(p);
            }
            None => self.error = Some("Those residues have no free attachment points to join".into()),
        }
    }
    /// The Attachments dialog itself.
    pub fn bio_attach_ui(&mut self, ctx: &eframe::egui::Context) {
        use eframe::egui::*;
        let Some((a, b)) = self.bio.attach.get() else { return };
        let ok = a < self.doc.atoms.len() && b < self.doc.atoms.len() && is_residue(&self.doc, a) && is_residue(&self.doc, b);
        if !ok {
            self.bio.attach.set(None);
            return;
        }
        let (pa, pb) = (attachment_points(&self.doc, a), attachment_points(&self.doc, b));
        let (mut ra, mut rb) = self.bio.attach_points.get();
        if !pa.iter().any(|p| p.r == ra) {
            ra = pa.first().map(|p| p.r).unwrap_or(3)
        }
        if !pb.iter().any(|p| p.r == rb) {
            rb = pb.first().map(|p| p.r).unwrap_or(3)
        }
        let mut open = true;
        let mut link = false;
        let mut cancel = false;
        Window::new("Attachment Points")
            .open(&mut open)
            .default_width(320.)
            .resizable(false)
            .show(ctx, |ui| {
                ui.label(format!("Join {} and {} at:", self.doc.atoms[a].e, self.doc.atoms[b].e));
                ui.separator();
                ui.columns(2, |col| {
                    for (k, (i, points, r)) in [(a, &pa, &mut ra), (b, &pb, &mut rb)].into_iter().enumerate() {
                        col[k].strong(&self.doc.atoms[i].e);
                        if points.is_empty() {
                            col[k].small("no free point");
                        }
                        for p in points {
                            col[k].radio_value(r, p.r, &p.text);
                            if p.drops.is_some() {
                                col[k].small("its terminal group is dropped");
                            }
                        }
                    }
                });
                ui.separator();
                ui.label(format!("Makes a {} bridge.", bridge_name(&self.doc, a, ra, b, rb)));
                ui.horizontal(|ui| {
                    let can = pa.iter().any(|p| p.r == ra) && pb.iter().any(|p| p.r == rb);
                    if ui.add_enabled(can, Button::new("Link")).clicked() {
                        link = true
                    }
                    if ui.button("Cancel").clicked() {
                        cancel = true
                    }
                });
            });
        self.bio.attach_points.set((ra, rb));
        if link {
            let name = bridge_name(&self.doc, a, ra, b, rb);
            let mut d = self.doc.clone();
            match cross_link_at(&mut d, a, ra, b, rb) {
                Ok(()) => {
                    self.cmds.action = Some("Add Attachment".into());
                    self.status = format!("{} bridge between {} and {}", name, self.doc.atoms[a].e, self.doc.atoms[b].e);
                    self.change(d)
                }
                Err(e) => self.error = Some(e),
            }
        }
        if link || cancel || !open {
            self.bio.attach.set(None)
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
            // Show Block Number (`NumberResidueBlocks`); the older private
            // `ResidueBlocks` switch folds into it (R13-4).
            Setting::Blocks => {
                let on = !(d.display.bio.blocks || d.display.bio.number_blocks);
                d.display.bio.number_blocks = on;
                d.display.bio.blocks = false;
            }
            Setting::Unlinked => d.display.bio.unlinked_branches = !d.display.bio.unlinked_branches,
            Setting::Termini => {
                let on = !d.display.bio.termini;
                set_termini(&mut d, on);
            }
        }
        if matches!(what, Setting::ZigZag | Setting::Blocks) {
            for c in chains(&d) {
                layout(&mut d, &c)
            }
        }
        sync(&mut d);
        self.cmds.action = Some("Sequence Display".into());
        // Showing or hiding terminal groups adds or removes atoms, so the
        // atom numbers of a selection no longer mean the same atoms.
        let renumbered = d.atoms.len() != self.doc.atoms.len();
        self.change(d);
        if renumbered {
            self.selection = Default::default()
        }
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
        // Shift+click on a nucleotide part: the new default (R14-5).
        let mut default_pick: Option<String> = None;
        let mut place = false;
        let mut swap = false;
        let mut manage = false;
        let can_swap = self.enabled(crate::commands::Cmd::BioReplaceMonomer);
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
                let polymer = self.bio.polymer();
                let kind = self.bio.kind();
                ui.small(match (polymer, kind) {
                    (PolymerType::Blob, _) => "Click a BLOB, then click the drawing: it goes at the end of the chain at the insertion point, or on its own.",
                    (_, crate::sequence::Kind::Peptide) => "Click a monomer, then click the drawing or type one-letter codes (A, C, D …).",
                    (_, crate::sequence::Kind::Dna) => "Click a monomer, then click the drawing or type A, C, G, T. Shift+click a sugar, base or phosphate to make it the default.",
                    (_, crate::sequence::Kind::Rna) => "Click a monomer, then click the drawing or type A, C, G, U. Shift+click a sugar, base or phosphate to make it the default.",
                });
                // The Peptide tab's filters and the nucleotide defaults (R14-5).
                if polymer == PolymerType::Peptide {
                    use crate::monomer_window::{BackboneFilter, StereoFilter};
                    ui.horizontal(|ui| {
                        ui.label("Stereo");
                        for f in StereoFilter::ALL {
                            ui.selectable_value(&mut self.bio.stereo_filter, f, f.name());
                        }
                        ui.separator();
                        ui.label("Backbone");
                        for f in BackboneFilter::ALL {
                            ui.selectable_value(&mut self.bio.backbone_filter, f, f.name());
                        }
                    });
                }
                if polymer == PolymerType::Rna {
                    let p = self.bio.nucleotide.of(kind);
                    ui.horizontal(|ui| {
                        ui.label("Default");
                        ui.strong(format!("sugar {}  ·  base {}  ·  phosphate {}", p.sugar, p.base, p.phosphate));
                    });
                }
                ui.separator();
                let found = crate::monomer_window::palette(lib, polymer, &self.bio.search, self.bio.stereo_filter, self.bio.backbone_filter, 400);
                ui.label(format!("{} monomers", found.len()));
                let shift = ui.input(|i| i.modifiers.shift);
                ScrollArea::vertical().max_height(260.).show(ui, |ui| {
                    for m in found {
                        let part = crate::monomer_window::part_of(m);
                        let drawn = match part {
                            Some(_) => self.bio.nucleotide.of(kind).with(m).valid(),
                            None => drawable(m),
                        };
                        let mut text = if m.name.is_empty() || m.name == m.symbol {
                            m.symbol.clone()
                        } else {
                            format!("{}  ·  {}", m.symbol, m.name)
                        };
                        if let Some(p) = part {
                            text += &format!("  ({})", p.name())
                        }
                        let on = self.bio.monomer == m.symbol;
                        let r = ui.add_enabled(drawn, SelectableLabel::new(on, text));
                        if r.clicked() {
                            if shift && part.is_some() {
                                default_pick = Some(m.symbol.clone())
                            } else {
                                pick = Some(m.symbol.clone())
                            }
                        }
                        if !drawn {
                            r.on_hover_text(if part.is_some() {
                                "Bondpaper has no residue for the nucleotide this makes with the defaults"
                            } else {
                                "Bondpaper has no residue structure for this monomer yet; paste it as HELM instead"
                            });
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
                    // R14-4: browse, make and edit monomers.
                    if ui.button("Manager…").on_hover_text("Monomer Manager: browse the libraries, make a monomer from a drawn structure").clicked() {
                        manage = true
                    }
                    // Replace Current Monomer (R13-3).
                    if ui
                        .add_enabled(can_swap, Button::new("Replace selected"))
                        .on_hover_text("Give the selected residues (or the one at the insertion point) this monomer")
                        .clicked()
                    {
                        swap = true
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
                    if let Some(note) = crate::blob::formula_note(d) {
                        ui.small(note);
                    }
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
        if let Some(s) = default_pick {
            let kind = self.bio.kind();
            let m = lib.monomers.iter().find(|m| m.polymer == PolymerType::Rna && m.symbol == s);
            match m.map(|m| self.bio.nucleotide.set(kind, m)) {
                Some(Ok(msg)) => self.status = msg,
                Some(Err(e)) => self.error = Some(e),
                None => {}
            }
        }
        if place {
            self.tool = Tool::Monomer
        }
        if swap {
            self.bio_replace()
        }
        if manage {
            self.monomer_manager_open()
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
    /// Show Unlinked Branches (R13-5).
    Unlinked,
}
