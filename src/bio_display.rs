//! Biopolymer context menu and display settings (R13-4).
//!
//! Right-clicking a residue gives a Biopolymer submenu (Clean Up, Linear
//! Peptide, Expand, the display switches, the amino-acid style and stereo,
//! Replace Current Monomer, Select Biopolymer Backbone, Merge Side Chains
//! With Residue, Insert Line Break). The display switches of that menu and
//! the Biopolymer tab of Object Settings act on the clicked sequence only:
//! its settings are kept on each of its residues ([`ResidueExtra`] in
//! `AtomExtra::bio`) and [`of_chain`] gives the settings a chain is drawn
//! with, its own or the document's. Document Settings has the same tab for
//! the document's settings.
//!
//! In files the settings use the reference program's own names: the
//! document's on the root element (`ShowResidueID`, `AminoAcidTermini`,
//! `ShowSequenceTermini`, `ShowSequenceBonds`, `ResidueWrapCount`,
//! `ResidueBlockCount`, `ResidueZigZag`, `NumberResidueBlocks`), a
//! sequence's own on its fragment, as the reference program's Human
//! Insulin sample keeps `NumberResidueBlocks` on one fragment. Linear
//! Peptide and line breaks have no name there: since R14-2 they are kept
//! as the layout itself, as the reference program keeps them
//! (`crate::bio_forms`); the private `BondpaperLinearPeptide` (fragment)
//! and `BondpaperLineBreak` (node) of older files are still read. Color by
//! Monomer Type has no name either and stays Bondpaper's private root
//! `BondpaperColorByType`.
use crate::biopoly::{self, BioDisplay, Chain};
use crate::editor::Editor;
use crate::files::Result;
use crate::menus::{Act, Item};
use crate::model::Doc;
use crate::monomers::PolymerType;
use crate::render::Mark;
use eframe::egui::{self, vec2, Vec2 as V};
use serde::{Deserialize, Serialize};
use std::collections::HashMap;

// ------------------------------------------------------------- settings

/// Amino Acid Termini: how the end groups of a peptide are labelled. The
/// chemistry is the same either way (the N end carries H, the C end OH);
/// NH2/COOH only changes the labels drawn.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq, Serialize, Deserialize)]
pub enum TerminiStyle {
    /// H … OH (the reference program's `HOH`, its default).
    #[default]
    HydrogenHydroxyl,
    /// NH2 … COOH (`NH2COOH`).
    AmineCarboxyl,
}
impl TerminiStyle {
    pub fn is_default(&self) -> bool {
        *self == Self::default()
    }
    /// The value written as `AminoAcidTermini` (the names `crate::cdx`
    /// encodes: HOH 1, NH2COOH 2).
    pub fn name(self) -> &'static str {
        match self {
            Self::HydrogenHydroxyl => "HOH",
            Self::AmineCarboxyl => "NH2COOH",
        }
    }
    /// Reads `AminoAcidTermini` (an older reference program wrote "H/OH").
    pub fn parse(s: &str) -> Option<Self> {
        match s.trim() {
            "HOH" | "H/OH" | "1" => Some(Self::HydrogenHydroxyl),
            "NH2COOH" | "NH2/COOH" | "2" => Some(Self::AmineCarboxyl),
            _ => None,
        }
    }
}

/// What a residue keeps of R13-4 (`AtomExtra::bio`).
#[derive(Clone, Debug, Default, PartialEq, Serialize, Deserialize)]
#[serde(default)]
pub struct ResidueExtra {
    /// The display settings of the sequence this residue belongs to, when
    /// they are its own (Object Settings, the residue menu); every residue
    /// of the sequence carries the same.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub display: Option<BioDisplay>,
    /// A line break follows this residue (Alt+Enter).
    #[serde(skip_serializing_if = "std::ops::Not::not")]
    pub line_break: bool,
    /// An unknown monomer (HELM `?`): a residue with no structure (R14-3,
    /// `crate::helm_extra`).
    #[serde(skip_serializing_if = "std::ops::Not::not")]
    pub unknown: bool,
    /// The residue's own amino-acid style (R16-3, Toggle Standard Amino
    /// Acid Style on this residue): one-letter (`Some(true)`) or
    /// three-letter; `None` follows the document's default
    /// (`crate::residue_display`).
    #[serde(default)]
    #[serde(skip_serializing_if = "Option::is_none")]
    pub one_letter: Option<bool>,
    /// The residue's own Show Residue ID (R16-3): shown or hidden whatever
    /// its sequence's numbering says; `None` follows the sequence.
    #[serde(default)]
    #[serde(skip_serializing_if = "Option::is_none")]
    pub show_id: Option<bool>,
}
impl ResidueExtra {
    fn is_default(&self) -> bool {
        *self == Self::default()
    }
}

/// The settings sequence `c` is drawn with: its own, else the document's.
pub fn of_chain(d: &Doc, c: &Chain) -> BioDisplay {
    own(d, c).unwrap_or_else(|| d.display.bio.clone())
}

/// The sequence's own settings, if it has any.
pub fn own(d: &Doc, c: &Chain) -> Option<BioDisplay> {
    c.residues.iter().find_map(|&i| d.atoms.get(i)?.extra.bio.as_ref()?.display.clone())
}

/// True when some sequence of `d` has settings of its own.
pub fn any_override(d: &Doc) -> bool {
    d.atoms.iter().any(|a| a.extra.bio.as_ref().is_some_and(|x| x.display.is_some()))
}

pub(crate) fn extra_mut(d: &mut Doc, i: usize) -> &mut ResidueExtra {
    d.atoms[i].extra.bio.get_or_insert_with(Default::default)
}
pub(crate) fn tidy(d: &mut Doc, i: usize) {
    if d.atoms[i].extra.bio.as_ref().is_some_and(|x| x.is_default()) {
        d.atoms[i].extra.bio = None
    }
}

/// Gives sequence `c` settings of its own (`None`, or the document's own
/// values: it follows the document again).
pub fn set_own(d: &mut Doc, c: &Chain, v: Option<BioDisplay>) {
    let v = v.filter(|v| *v != d.display.bio);
    for &i in &c.residues {
        if i >= d.atoms.len() {
            continue;
        }
        extra_mut(d, i).display = v.clone();
        tidy(d, i)
    }
}

/// Removes the settings of their own from the sequences of `atoms` (Apply
/// Object Settings from ▸ Current Document).
pub fn clear_own(d: &mut Doc, atoms: &[usize]) {
    for c in chains_of(d, atoms) {
        set_own(d, &c, None)
    }
}

/// The sequences the atoms `atoms` belong to.
pub fn chains_of(d: &Doc, atoms: &[usize]) -> Vec<Chain> {
    let mut out: Vec<Chain> = vec![];
    for &i in atoms {
        if i >= d.atoms.len() || !biopoly::is_residue(d, i) || out.iter().any(|c| c.residues.contains(&i)) {
            continue;
        }
        out.extend(biopoly::chain_at(d, i))
    }
    out
}

/// True when a line break follows residue `i`.
pub fn line_break(d: &Doc, i: usize) -> bool {
    d.atoms.get(i).and_then(|a| a.extra.bio.as_ref()).is_some_and(|x| x.line_break)
}

/// Sets or clears the line break after residue `i` (R14-2: read back
/// from the layout, `crate::bio_forms::infer_layout`).
pub fn set_line_break(d: &mut Doc, i: usize, on: bool) {
    if i < d.atoms.len() {
        extra_mut(d, i).line_break = on;
        tidy(d, i)
    }
}

/// Blocks are numbered (`NumberResidueBlocks`, or the older private
/// `ResidueBlocks` switch of Bondpaper's own files).
pub fn block_mode(b: &BioDisplay) -> bool {
    b.number_blocks || b.blocks
}

/// Whether residue number `n` (from 1) of a sequence of `len` shows its
/// number: `None` when numbering is off. Show Block Number numbers the
/// first and last residue of each block but not the end of the sequence
/// (1, 10, 11, 20, 21 for blocks of ten, as the reference program's Human
/// Insulin sample has them); Show Residue ID numbers every residue.
pub fn numbered(b: &BioDisplay, n: usize, len: usize) -> Option<bool> {
    if block_mode(b) {
        let k = b.block_count.max(1) as usize;
        return Some(k == 1 || n == 1 || n % k == 1 || (n.is_multiple_of(k) && n != len));
    }
    b.ids.then_some(true)
}

/// Lays a chain out in rows: zig-zag, `wrap` residues per row, a new row
/// after each line break, a residue's width between blocks when blocks are
/// numbered. Linear Peptide is one straight row (no zig-zag, no wrapping,
/// no line breaks), a ring included. Termini follow the ends.
pub fn layout_rows(d: &mut Doc, chain: &Chain, disp: &BioDisplay, s: f32, origin: V) {
    layout_rows_by(d, chain, disp, s, origin, true)
}

/// [`layout_rows`], spaced by label width (`by_width`, R17-2) or one
/// residue step apart whatever the labels (the layout before R17-2, which
/// `bio_forms::infer_layout` still recognises).
pub fn layout_rows_by(d: &mut Doc, chain: &Chain, disp: &BioDisplay, s: f32, origin: V, by_width: bool) {
    let linear = disp.linear;
    let wrap = if linear { usize::MAX } else { disp.wrap.max(1) as usize };
    let rise = if disp.zigzag && !linear { s * 0.22 } else { 0. };
    let blocks = block_mode(disp);
    let per = disp.block_count.max(1) as usize;
    let (mut row, mut col, mut row_start) = (0usize, 0usize, 0usize);
    let breaks: Vec<bool> = chain.residues.iter().map(|&i| !linear && line_break(d, i)).collect();
    let mut rows = Vec::with_capacity(chain.residues.len());
    for (k, &i) in chain.residues.iter().enumerate() {
        if k > 0 {
            col += 1;
            if col >= wrap || breaks[k - 1] {
                row += 1;
                col = 0;
                row_start = k;
            }
        }
        let gaps = if blocks { k / per - row_start / per } else { 0 };
        let up = if col.is_multiple_of(2) { -rise } else { rise };
        d.atoms[i].p = origin + vec2((col + gaps) as f32 * s, row as f32 * s * 2.4 + up);
        rows.push(row);
    }
    // Wide labels (generated nucleotides) push their row apart (R17-2).
    if by_width {
        crate::strand_layout::spread(d, chain, &rows);
    }
    if let Some(t) = chain.n_term {
        d.atoms[t].p = d.atoms[chain.residues[0]].p - vec2(s, 0.);
    }
    if let Some(t) = chain.c_term {
        d.atoms[t].p = d.atoms[*chain.residues.last().unwrap()].p + vec2(s, 0.);
    }
    if by_width {
        crate::strand_layout::clear_termini(d, chain);
    }
}

/// The layout changes when one of these does.
fn shape_of(b: &BioDisplay) -> (bool, u8, bool, u8, bool) {
    (b.zigzag, b.wrap, block_mode(b), b.block_count, b.linear)
}

/// Residues lose ChemDraw's written label text when the style changes.
fn restyled(d: &mut Doc) {
    for c in biopoly::chains(d) {
        for i in c.residues {
            d.atoms[i].written = None
        }
    }
}

/// Gives sequence `c` the settings `new` (its own) and redraws it: the
/// terminal groups shown or hidden, the rows laid out again when their
/// shape changed, numbers and colours applied. The amino-acid style is the
/// document's default (since R16-3 each residue may have its own,
/// `crate::residue_display`).
pub fn apply_to_chain(d: &mut Doc, c: &Chain, new: BioDisplay) {
    apply_to_chains(d, std::slice::from_ref(c), new);
}

/// [`apply_to_chain`] for several sequences (`chains` as they are in `d`
/// now). Returns the atoms removed (terminal groups hidden), by their
/// indices before the call, so a caller can renumber a selection.
pub fn apply_to_chains(d: &mut Doc, chains: &[Chain], mut new: BioDisplay) -> Vec<usize> {
    if new.one_letter != d.display.bio.one_letter {
        d.display.bio.one_letter = new.one_letter;
        restyled(d);
    }
    new.one_letter = d.display.bio.one_letter;
    let mut gone = vec![];
    let n = d.atoms.len();
    for c in chains.iter().filter(|c| !c.is_empty() && c.atoms().iter().all(|&i| i < n)) {
        let old = of_chain(d, c);
        set_own(d, c, Some(new.clone()));
        let mut chain = c.clone();
        if new.termini && !old.termini {
            // Added atoms go to the end: no index moves.
            biopoly::chain_termini_shown(d, &chain, true);
            chain = biopoly::chain_at(d, c.residues[0]).unwrap_or(chain);
        }
        if !new.color_by_type && old.color_by_type {
            for &i in &chain.residues {
                d.atoms[i].color = None
            }
        }
        if shape_of(&new) != shape_of(&old) {
            biopoly::layout(d, &chain)
        }
        if !new.termini && old.termini {
            gone.extend(biopoly::hideable_termini(d, &chain))
        }
    }
    // Last and together: removing atoms renumbers the rest.
    gone.sort_unstable();
    gone.dedup();
    if !gone.is_empty() {
        d.remove(gone.clone())
    }
    biopoly::sync(d);
    gone
}

/// Selected atom indices after the atoms `gone` (old indices) were removed.
pub fn renumbered(atoms: &[usize], gone: &[usize]) -> Vec<usize> {
    atoms.iter().filter(|i| !gone.contains(i)).map(|&i| i - gone.iter().filter(|&&g| g < i).count()).collect()
}

/// The document's settings changed from `old` (Document Settings): every
/// sequence that follows the document is redrawn.
pub fn doc_changed(d: &mut Doc, old: &BioDisplay) {
    let new = d.display.bio.clone();
    if new == *old {
        return;
    }
    if new.one_letter != old.one_letter {
        restyled(d)
    }
    for c in biopoly::chains(d) {
        if own(d, &c).is_some() {
            continue;
        }
        if !new.color_by_type && old.color_by_type {
            for &i in &c.residues {
                d.atoms[i].color = None
            }
        }
        if shape_of(&new) != shape_of(old) {
            biopoly::layout(d, &c)
        }
    }
    if new.termini != old.termini {
        // Also syncs.
        biopoly::set_termini(d, new.termini)
    } else {
        biopoly::sync(d)
    }
}

/// Every chain's own settings are valid (a hostile `.bond` file).
pub fn valid(d: &Doc) -> bool {
    d.atoms.iter().all(|a| a.extra.bio.as_ref().and_then(|x| x.display.as_ref()).is_none_or(|b| b.valid()))
}

// ------------------------------------------------------------ the drawing

/// Show Bonds off hides the backbone bonds of a sequence (between its
/// residues and to its terminal groups); Linear Peptide draws a ring's
/// closing bond as a bracket under the row instead of through it.
/// `per` is the drawing of each bond (`crate::objsettings::marks_per_bond`).
pub fn bond_marks(d: &Doc, mut per: Vec<Vec<Mark>>) -> Vec<Vec<Mark>> {
    if d.display.bio.bonds && !any_override(d) {
        return per;
    }
    for c in biopoly::chains(d) {
        let b = of_chain(d, &c);
        if b.bonds && !(b.linear && c.cyclic) {
            continue;
        }
        let n = c.residues.len();
        let mut pairs: Vec<(usize, usize, bool)> = c.residues.windows(2).map(|w| (w[0], w[1], false)).collect();
        if c.cyclic && n > 2 {
            pairs.push((c.residues[n - 1], c.residues[0], true));
        }
        pairs.extend(c.n_term.map(|t| (t, c.residues[0], false)));
        pairs.extend(c.c_term.map(|t| (c.residues[n - 1], t, false)));
        for (a, z, closing) in pairs {
            let Some(k) = d.find(a, z).filter(|&k| !d.meta(k).bridged) else { continue };
            let Some(slot) = per.get_mut(k) else { continue };
            if !b.bonds {
                slot.clear()
            } else if closing {
                if let Some(m) = under_bracket(d, a, z) {
                    *slot = m
                }
            }
        }
    }
    per
}

/// A ring's closing bond drawn as a bracket under the row: down from the
/// last residue, across, and up to the first.
fn under_bracket(d: &Doc, a: usize, b: usize) -> Option<Vec<Mark>> {
    let (pa, pb) = (d.atoms[a].p, d.atoms[b].p);
    if (pa.y - pb.y).abs() > 0.5 * biopoly::step(d) {
        return None;
    }
    let down = vec2(0., 1.);
    let nb = |j: usize| -> Vec<(usize, usize)> {
        d.bonds.iter().enumerate().filter(|(_, x)| x.0 == j || x.1 == j).map(|(k, x)| (x.0 + x.1 - j, k)).collect()
    };
    let clear = |j: usize| crate::labels::clip_nb(d, j, down, &nb(j));
    let (ca, cb) = (clear(a), clear(b));
    let low = pa.y.max(pb.y);
    let rise = (d.style.bond_length * 0.5).max(ca.max(cb) + 2.);
    let (a1, b1) = (vec2(pa.x, low + rise), vec2(pb.x, low + rise));
    Some(vec![Mark::Line(pa + down * ca, a1), Mark::Line(a1, b1), Mark::Line(b1, pb + down * cb)])
}

/// Terminus atoms drawn with another label (NH2/COOH termini): the atom and
/// its text. Empty for the usual H/OH, so the drawing loop costs nothing.
pub fn termini_texts(d: &Doc) -> Vec<(usize, &'static str)> {
    if d.display.bio.termini_style.is_default() && !any_override(d) {
        return vec![];
    }
    let mut out = vec![];
    for c in biopoly::chains(d) {
        if c.kind != PolymerType::Peptide || of_chain(d, &c).termini_style != TerminiStyle::AmineCarboxyl {
            continue;
        }
        if let Some(t) = c.n_term.filter(|&t| d.atoms[t].e == "H") {
            out.push((t, "NH2"))
        }
        if let Some(t) = c.c_term.filter(|&t| d.atoms[t].e == "OH") {
            out.push((t, "COOH"))
        }
    }
    out
}

/// The drawing of terminus atom `i` with its NH2/COOH label, laid out as a
/// label with the same neighbour would be.
pub fn terminus_marks(d: &Doc, i: usize, colored: bool, texts: &[(usize, &'static str)]) -> Option<Vec<Mark>> {
    let text = texts.iter().find(|x| x.0 == i)?.1;
    let a = &d.atoms[i];
    let j = d.bonds.iter().find(|b| b.0 == i || b.1 == i).map(|b| b.0 + b.1 - i)?;
    let mut mini = Doc { style: d.style, ..Default::default() };
    mini.add(a.p, text);
    mini.add(d.atoms[j].p, "C");
    mini.link(0, 1, 1);
    let marks = crate::labels::label_marks_nb(&mini, 0, colored, &[(1, 0)]);
    Some(match a.color {
        Some(rgb) => marks.into_iter().map(|m| crate::colors::tint(m, rgb, d.style.stroke)).collect(),
        None => marks,
    })
}

// ----------------------------------------------------------- operations

/// The residues of chain `c` with its terminal groups, and the bonds that
/// join them (Select Biopolymer Backbone): every side-chain cross-link and
/// any atom drawn on a residue stay out.
pub fn backbone(d: &Doc, c: &Chain) -> (Vec<usize>, Vec<usize>) {
    let atoms = c.atoms();
    let bonds = (0..d.bonds.len())
        .filter(|&k| {
            let crate::model::Bond(a, b, _) = d.bonds[k];
            atoms.contains(&a) && atoms.contains(&b) && !d.meta(k).bridged
        })
        .collect();
    (atoms, bonds)
}

/// Atoms drawn on residue `i` that belong to no residue: a side chain or a
/// modification drawn on the contracted residue. `Err` when those atoms
/// reach another residue or a terminal group (they are not one residue's).
pub fn side_atoms(d: &Doc, i: usize) -> Result<Vec<usize>> {
    let c = biopoly::chain_at(d, i).ok_or("Not a residue of a sequence")?;
    let mut ends: Vec<usize> = c.n_term.into_iter().chain(c.c_term).collect();
    // A BLOB that takes a chain end is that end, not a side chain.
    ends.extend([false, true].into_iter().filter_map(|last| crate::blob_ends::end_blob(d, &c, last)));
    let mut seen = vec![i];
    let mut todo: Vec<usize> = d
        .bonds
        .iter()
        .enumerate()
        .filter(|(k, b)| (b.0 == i || b.1 == i) && !d.meta(*k).bridged)
        .map(|(_, b)| b.0 + b.1 - i)
        .filter(|&j| !biopoly::is_residue(d, j) && !ends.contains(&j))
        .collect();
    if todo.len() > 1 {
        return Err("More than one bond joins atoms to that residue; a side chain is merged through one".into());
    }
    let mut out = vec![];
    while let Some(j) = todo.pop() {
        if seen.contains(&j) {
            continue;
        }
        if biopoly::is_residue(d, j) || ends.contains(&j) {
            return Err("That side chain is joined to another residue".into());
        }
        if crate::blob::is_blob(d, j) {
            return Err("A BLOB is joined there; it has no atoms to merge".into());
        }
        seen.push(j);
        out.push(j);
        for b in d.bonds.iter().filter(|b| b.0 == j || b.1 == j) {
            let k = b.0 + b.1 - j;
            if k != i && !seen.contains(&k) {
                todo.push(k)
            }
        }
    }
    out.sort_unstable();
    Ok(out)
}

/// Merge Side Chains With Residue: the atoms drawn on residue `i` become
/// part of it. The residue with the side chain attached at its side-chain
/// attachment point (R3: the thiol, the amine, the acid less its OH, the
/// hydroxyl) is looked up in the monomer library, and the residue takes
/// that monomer's label: an aspartate with NH2 on its side-chain acid
/// becomes asparagine. Returns the new label.
pub fn merge(d: &mut Doc, i: usize) -> Result<String> {
    let label = d.atoms.get(i).map(|a| a.e.clone()).ok_or("No such atom")?;
    let side = side_atoms(d, i)?;
    if side.is_empty() {
        return Err(format!("Nothing is drawn on {label} to merge"));
    }
    let site = biopoly::site(&label, 3).ok_or_else(|| format!("{label} has no side-chain attachment point"))?;
    let (nd, places) = crate::labels::nickname_places(&label).ok_or_else(|| format!("No structure for {label}"))?;
    let at = places.iter().position(|p| *p == Some(site.at)).ok_or("No side-chain attachment point")?;
    let leaves = site.leaves.and_then(|l| places.iter().position(|p| *p == Some(l)));
    // The free amino acid: R1 capped with H (implicit), R2 with OH.
    let mut m = nd.clone();
    let stars: Vec<usize> = (0..m.atoms.len()).filter(|&k| m.atoms[k].e == "*").collect();
    if let Some(&s2) = stars.get(1) {
        m.atoms[s2].e = "O".into();
    }
    // The side chain joins the attachment atom.
    let offset = m.atoms.len();
    for &j in &side {
        let mut a = d.atoms[j].clone();
        a.extra.bio = None;
        a.keep = 0;
        m.atoms.push(a)
    }
    let index = |j: usize| side.binary_search(&j).ok().map(|k| k + offset);
    for b in &d.bonds {
        match (index(b.0), index(b.1)) {
            (Some(x), Some(y)) => m.link(x, y, b.2),
            (Some(x), None) if b.1 == i => m.link(at, x, b.2),
            (None, Some(y)) if b.0 == i => m.link(at, y, b.2),
            _ => {}
        }
    }
    let mut gone: Vec<usize> = stars.first().copied().into_iter().chain(leaves).collect();
    gone.sort_unstable();
    m.remove(gone);
    let h = crate::helm_read::helm_of(&m).ok().and_then(|t| crate::helm::Helm::parse(&t).ok());
    let symbol = match h.as_ref().map(|h| (&h.polymers[..], h.connections.is_empty())) {
        Some(([p], true)) if p.kind == PolymerType::Peptide => match &p.units[..] {
            [crate::helm::Unit::Plain(e, None)] if e.len() == 1 => e[0].id.clone(),
            _ => String::new(),
        },
        _ => String::new(),
    };
    let new = if symbol.is_empty() {
        // No library monomer is that structure: a new document monomer
        // (R14 wave 2, `merge_monomer`).
        crate::merge_monomer::document_monomer(d, i, &side)?
    } else {
        biopoly::residue_label(&symbol).map_err(|_| format!("{symbol} cannot be drawn as a residue"))?
    };
    d.atoms[i].e = new.clone();
    d.atoms[i].written = None;
    d.remove(side);
    biopoly::sync(d);
    Ok(new)
}

/// The residue a residue command acts on: the first selected one, else the
/// Monomer tool's insertion point.
fn target(e: &Editor) -> Option<usize> {
    e.selection
        .atoms
        .iter()
        .copied()
        .find(|&i| biopoly::is_residue(&e.doc, i))
        .or_else(|| e.bio.cursor.get().filter(|&i| i < e.doc.atoms.len() && biopoly::is_residue(&e.doc, i)))
}

/// The chain a command acts on: the target residue's, else the only one.
fn target_chain(e: &Editor) -> Option<Chain> {
    match target(e) {
        Some(i) => biopoly::chain_at(&e.doc, i),
        None => biopoly::chain_of(&e.doc, &[]),
    }
}

/// True when the commands that need a residue can run.
pub fn has_target(e: &Editor) -> bool {
    target_chain(e).is_some()
}

/// Insert Line Break can run: a residue that is not the last of an open
/// sequence (or already ends a line).
pub fn can_break(e: &Editor) -> bool {
    let Some(i) = target(e) else { return false };
    biopoly::chain_at(&e.doc, i).is_some_and(|c| !c.cyclic && c.residues.last() != Some(&i))
}

/// Merge can run: the target residue has atoms drawn on it.
pub fn can_merge(e: &Editor) -> bool {
    target(e).is_some_and(|i| side_atoms(&e.doc, i).is_ok_and(|s| !s.is_empty()))
}

// ------------------------------------------------------------ the menus

/// A switch of the residue menu, for the clicked sequence.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Field {
    BlockNumbers,
    ResidueIds,
    Termini,
    Bonds,
    Unlinked,
    Linear,
}
impl Field {
    pub fn get(self, b: &BioDisplay) -> bool {
        match self {
            Self::BlockNumbers => block_mode(b),
            Self::ResidueIds => b.ids,
            Self::Termini => b.termini,
            Self::Bonds => b.bonds,
            Self::Unlinked => b.unlinked_branches,
            Self::Linear => b.linear,
        }
    }
    fn set(self, b: &mut BioDisplay, on: bool) {
        match self {
            Self::BlockNumbers => {
                b.number_blocks = on;
                b.blocks = false
            }
            Self::ResidueIds => b.ids = on,
            Self::Termini => b.termini = on,
            Self::Bonds => b.bonds = on,
            Self::Unlinked => b.unlinked_branches = on,
            Self::Linear => b.linear = on,
        }
    }
    pub fn title(self) -> &'static str {
        match self {
            Self::BlockNumbers => "Show Block Number",
            Self::ResidueIds => "Show Residue ID",
            Self::Termini => "Show Explicit Termini Labels",
            Self::Bonds => "Show Bonds",
            Self::Unlinked => "Show Unlinked Branches",
            Self::Linear => "Linear Peptide",
        }
    }
}

/// Actions of the residue menu (`menus::Act::Bio`); each names the residue
/// that was right-clicked.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum BioAct {
    /// Clean Up Biopolymer for this sequence.
    CleanUp(usize),
    /// One of the display switches, for this sequence.
    Toggle(usize, Field),
    SelectBackbone(usize),
    Merge(usize),
    /// Insert Line Break after this residue (Alt+Enter on the selection).
    LineBreak(usize),
    /// Object Settings ▸ Biopolymer Display for this sequence.
    Settings(usize),
    /// Contract Residues on the atoms around this one (the selection, or
    /// its structure; R14-3, `crate::helm_extra`).
    Contract(usize),
}

fn item(text: &str, act: BioAct, on: Option<bool>, enabled: bool) -> Item {
    Item::Act {
        text: text.into(),
        act: Act::Bio(act),
        on,
        enabled,
    }
}

/// The residue menu: a Biopolymer submenu first in the menu of a residue;
/// plain atoms get none.
pub fn context_extras(e: &Editor, t: crate::context_menu::Target, v: &mut Vec<Item>) {
    use crate::commands::Cmd;
    // An expanded biopolymer offers Contract Residues (R14-3).
    if let Some(c) = crate::helm_extra::contract_item(e, t) {
        v.insert(0, Item::Sep);
        v.insert(0, c);
        return;
    }
    let crate::context_menu::Target::Atom(i) = t else { return };
    if i >= e.doc.atoms.len() || !biopoly::is_residue(&e.doc, i) {
        return;
    }
    let Some(c) = biopoly::chain_at(&e.doc, i) else { return };
    let b = of_chain(&e.doc, &c);
    let peptide = c.kind == PolymerType::Peptide;
    let toggle = |f: Field, enabled: bool| item(f.title(), BioAct::Toggle(i, f), Some(f.get(&b)), enabled);
    let merge = side_atoms(&e.doc, i).is_ok_and(|s| !s.is_empty());
    // Show Residue ID is the clicked residue's own (R16-3, fixture 41f):
    // checked when it shows its number.
    let ids = crate::residue_display::id_targets(e, i);
    let ids_on = !ids.is_empty() && ids.iter().all(|&r| crate::residue_display::shows_id(&e.doc, r));
    let items = vec![
        item("Clean Up Biopolymer", BioAct::CleanUp(i), None, true),
        toggle(Field::Linear, peptide),
        Item::Cmd(Cmd::BioExpandResidues),
        Item::Sep,
        toggle(Field::BlockNumbers, true),
        item(Field::ResidueIds.title(), BioAct::Toggle(i, Field::ResidueIds), Some(ids_on), true),
        toggle(Field::Termini, !c.cyclic),
        toggle(Field::Bonds, true),
        toggle(Field::Unlinked, true),
        Item::Sep,
        Item::Cmd(Cmd::BioToggleStyle),
        Item::Cmd(Cmd::BioSwitchStereo),
        Item::Cmd(Cmd::BioReplaceMonomer),
        Item::Sep,
        item("Select Biopolymer Backbone", BioAct::SelectBackbone(i), None, true),
        item("Merge Side Chains With Residue", BioAct::Merge(i), None, merge),
        item("Insert Line Break", BioAct::LineBreak(i), Some(line_break(&e.doc, i)), !c.cyclic && c.residues.last() != Some(&i)),
        Item::Sep,
        // Annotate… on the residue, as the reference program's residue
        // menu has it (R16-3; the same dialog as the atom menu's).
        Item::Act {
            text: "Annotate…".into(),
            act: crate::menus::Act::Annot(crate::annotate::AnnotAct::Annotate(crate::annotate::Subject::Atom(i))),
            on: None,
            enabled: true,
        },
        item("Biopolymer Display…", BioAct::Settings(i), None, true),
    ];
    v.insert(0, Item::Sep);
    v.insert(0, Item::Sub("Biopolymer", items, true));
}

impl Editor {
    /// Runs an action of the residue menu.
    pub fn bio_act(&mut self, a: BioAct) {
        let i = match a {
            BioAct::Contract(i) => return self.bio_contract_at(i),
            // Per residue (R16-3).
            BioAct::Toggle(i, Field::ResidueIds) => return self.residue_ids_at(i),
            BioAct::CleanUp(i) | BioAct::Toggle(i, _) | BioAct::SelectBackbone(i) | BioAct::Merge(i) | BioAct::LineBreak(i) | BioAct::Settings(i) => i,
        };
        let Some(c) = (i < self.doc.atoms.len()).then(|| biopoly::chain_at(&self.doc, i)).flatten() else {
            self.error = Some("Right-click a residue of a sequence".into());
            return;
        };
        let mut d = self.doc.clone();
        match a {
            BioAct::CleanUp(_) => {
                biopoly::layout(&mut d, &c);
                biopoly::sync(&mut d);
                self.cmds.action = Some("Clean Up Biopolymer".into());
                self.status = format!("Sequence of {} residues cleaned up", c.len());
            }
            BioAct::Toggle(_, f) => {
                let mut b = of_chain(&d, &c);
                let on = !f.get(&b);
                f.set(&mut b, on);
                apply_to_chain(&mut d, &c, b);
                self.cmds.action = Some(f.title().into());
                self.status = format!("{} {}", f.title(), if on { "on" } else { "off" });
            }
            BioAct::SelectBackbone(_) => return self.select_backbone(&c),
            BioAct::Merge(_) => return self.bio_merge_at(i),
            BioAct::LineBreak(_) => return self.bio_line_break_at(i),
            BioAct::Settings(_) => {
                self.selection = crate::selection::Selection { atoms: vec![i], ..Default::default() };
                return self.open_object_settings_bio();
            }
            BioAct::Contract(_) => return,
        }
        self.change(d)
    }
    fn select_backbone(&mut self, c: &Chain) {
        let (atoms, bonds) = backbone(&self.doc, c);
        self.status = format!("Backbone of {} residues selected", c.len());
        self.selection = crate::selection::Selection { atoms, bonds, ..Default::default() };
    }
    fn bio_merge_at(&mut self, i: usize) {
        let mut d = self.doc.clone();
        let was = d.atoms[i].e.clone();
        match merge(&mut d, i) {
            Ok(l) => {
                self.cmds.action = Some("Merge Side Chains".into());
                self.status = if crate::merge_monomer::is_document(&l) {
                    format!("{was} with its side chain is {l}, a new monomer of this document")
                } else {
                    format!("{was} with its side chain is {l}")
                };
                self.selection = Default::default();
                self.change(d)
            }
            Err(e) => self.error = Some(e),
        }
    }
    /// Structure ▸ Biopolymer ▸ Show Bonds: the document's setting.
    pub fn bio_show_bonds(&mut self) {
        let mut d = self.doc.clone();
        let old = d.display.bio.clone();
        d.display.bio.bonds = !d.display.bio.bonds;
        doc_changed(&mut d, &old);
        self.cmds.action = Some("Show Bonds".into());
        self.change(d)
    }
    /// Structure ▸ Biopolymer ▸ Select Biopolymer Backbone.
    pub fn bio_select_backbone(&mut self) {
        match target_chain(self) {
            Some(c) => self.select_backbone(&c),
            None => self.error = Some("Select a residue of the sequence".into()),
        }
    }
    /// Structure ▸ Biopolymer ▸ Merge Side Chains With Residue.
    pub fn bio_merge(&mut self) {
        match target(self) {
            Some(i) => self.bio_merge_at(i),
            None => self.error = Some("Select the residue the side chain is drawn on".into()),
        }
    }
    /// Structure ▸ Biopolymer ▸ Linear Peptide: the selected sequence as
    /// one straight row, or back to its rows (or ring).
    pub fn bio_linear(&mut self) {
        let Some(c) = target_chain(self) else {
            self.error = Some("Select a residue of the sequence".into());
            return;
        };
        let mut d = self.doc.clone();
        let mut b = of_chain(&d, &c);
        b.linear = !b.linear;
        let on = b.linear;
        apply_to_chain(&mut d, &c, b);
        self.cmds.action = Some("Linear Peptide".into());
        self.status = if on { "Sequence drawn as one row" } else { "Sequence drawn in rows" }.into();
        self.change(d)
    }
    /// True when the selected sequence is drawn as Linear Peptide.
    pub fn bio_linear_on(&self) -> bool {
        target_chain(self).is_some_and(|c| of_chain(&self.doc, &c).linear)
    }
    /// Insert Line Break (Alt+Enter): the sequence continues on a new row
    /// after the selected residue (or the insertion point); again removes
    /// the break.
    pub fn bio_line_break(&mut self) {
        let Some(i) = target(self) else {
            self.error = Some("Select the residue the line breaks after".into());
            return;
        };
        self.bio_line_break_at(i)
    }
    fn bio_line_break_at(&mut self, i: usize) {
        let Some(c) = biopoly::chain_at(&self.doc, i).filter(|c| !c.cyclic) else {
            self.error = Some("A ring of residues has no line to break".into());
            return;
        };
        if c.residues.last() == Some(&i) {
            self.error = Some("A line break goes between two residues".into());
            return;
        }
        let mut d = self.doc.clone();
        let on = !line_break(&d, i);
        extra_mut(&mut d, i).line_break = on;
        tidy(&mut d, i);
        biopoly::layout(&mut d, &c);
        biopoly::sync(&mut d);
        self.cmds.action = Some("Line Break".into());
        self.status = if on { format!("Line break after {}", d.atoms[i].e) } else { "Line break removed".into() };
        self.change(d)
    }
}

// --------------------------------------------------------------- dialogs

/// The Biopolymer Display settings, for Document Settings (`object`
/// false) and Object Settings (`object` true: Linear Peptide too).
pub fn settings_ui(ui: &mut egui::Ui, b: &mut BioDisplay, object: bool) {
    egui::Grid::new(if object { "objset_bio" } else { "doc_settings_bio" }).num_columns(2).show(ui, |ui| {
        ui.label("Residues per line");
        ui.add(egui::DragValue::new(&mut b.wrap).range(1..=250));
        ui.end_row();
        ui.label("Residues per block");
        ui.add(egui::DragValue::new(&mut b.block_count).range(1..=250));
        ui.end_row();
        ui.label("Terminal groups");
        ui.horizontal(|ui| {
            ui.radio_value(&mut b.termini_style, TerminiStyle::HydrogenHydroxyl, "H / OH");
            ui.radio_value(&mut b.termini_style, TerminiStyle::AmineCarboxyl, "NH2 / COOH");
        });
        ui.end_row();
        ui.label("Amino acids");
        ui.horizontal(|ui| {
            ui.radio_value(&mut b.one_letter, false, "Three-letter code");
            ui.radio_value(&mut b.one_letter, true, "One-letter code");
        });
        ui.end_row();
        ui.label("Show");
        ui.vertical(|ui| {
            let mut blocks = block_mode(b);
            if ui.checkbox(&mut blocks, "Block numbers").changed() {
                b.number_blocks = blocks;
                b.blocks = false
            }
            ui.checkbox(&mut b.ids, "Residue IDs");
            ui.checkbox(&mut b.termini, "Terminal group labels");
            ui.checkbox(&mut b.bonds, "Bonds between residues");
            ui.checkbox(&mut b.unlinked_branches, "Unlinked branches");
        });
        ui.end_row();
        ui.label("Layout");
        ui.vertical(|ui| {
            ui.checkbox(&mut b.zigzag, "Zig-zag residues");
            if object {
                ui.checkbox(&mut b.linear, "Linear peptide (one row)");
            }
        });
        ui.end_row();
    });
    if object {
        ui.small("The amino-acid code is one setting for the whole document.");
    } else {
        ui.small("Sequences with settings of their own (Object Settings) keep them.");
    }
}

// -------------------------------------------------------------- exchange

fn yn(v: bool) -> String {
    if v { "yes" } else { "no" }.into()
}

/// The settings by their names in the reference program's files.
fn pairs(b: &BioDisplay) -> Vec<(&'static str, String)> {
    vec![
        ("ShowResidueID", yn(b.ids)),
        ("AminoAcidTermini", b.termini_style.name().into()),
        ("ShowSequenceTermini", yn(b.termini)),
        ("ShowSequenceBonds", yn(b.bonds)),
        ("ResidueWrapCount", b.wrap.max(1).to_string()),
        ("ResidueBlockCount", b.block_count.max(1).to_string()),
        ("ResidueZigZag", yn(b.zigzag)),
        ("NumberResidueBlocks", yn(block_mode(b))),
        ("ShowSequenceUnlinkedBranches", yn(b.unlinked_branches)),
    ]
}

/// The document's settings on the root element. A document read from the
/// reference program writes the names its root had (the writer keeps the
/// original values while the settings are unchanged, `crate::resave`) and
/// any other only when it differs from the default; Bondpaper's own
/// documents write them when they hold a sequence.
pub fn root_attrs(d: &Doc) -> String {
    let b = &d.display.bio;
    let default = pairs(&BioDisplay::default());
    let had = |k: &str| d.source.as_ref().is_some_and(|s| s.root.iter().any(|a| a.0 == k));
    let kinds: Vec<PolymerType> = d.atoms.iter().filter_map(|a| biopoly::residue_kind(&a.e)).collect();
    let own_doc = d.source.is_none() && (!b.is_default() || !kinds.is_empty());
    // A document of DNA or RNA only has no amino-acid termini to name.
    let peptides = kinds.contains(&PolymerType::Peptide);
    let mut s = String::new();
    for ((k, v), (_, v0)) in pairs(b).into_iter().zip(default) {
        let write = if d.source.is_some() {
            had(k) || v != v0
        } else {
            own_doc && ((k != "ShowSequenceUnlinkedBranches" && (k != "AminoAcidTermini" || peptides)) || v != v0)
        };
        if write {
            s += &format!(r#" {k}="{v}""#)
        }
    }
    // Color by Monomer Type has no name in the reference program's files:
    // Bondpaper's private root attribute, only while it is on (verify-13;
    // the setting was kept by `.bond` only, so a reopened CDXML or CDX had
    // coloured residues with the command unchecked).
    if b.color_by_type {
        s += r#" BondpaperColorByType="yes""#
    }
    s
}

/// Fragment attributes of a sequence of Bondpaper's own documents that the
/// shared list in `biopoly::fragment_attrs` does not write.
pub fn own_fragment_attrs(b: &BioDisplay) -> String {
    // Linear Peptide is the layout itself (R14-2, `crate::bio_forms`).
    format!(r#" NumberResidueBlocks="{}""#, yn(block_mode(b)))
}

/// Fragment attributes of a sequence of a document read from the reference
/// program: the settings the chain is drawn with where they differ from
/// what the file had there (or, where it had nothing, from the document's),
/// so an unchanged sequence gets nothing new.
pub fn kept_attrs(d: &Doc, group: &[usize]) -> String {
    let Some(src) = &d.source else { return String::new() };
    let Some(&r) = group.iter().find(|&&i| biopoly::is_residue(d, i)) else { return String::new() };
    let Some(c) = biopoly::chain_at(d, r).filter(|c| c.len() >= 2) else { return String::new() };
    // A sequence that follows the document again still writes over what
    // the file had on its fragment.
    let mine = of_chain(d, &c);
    let kept = group
        .iter()
        .map(|&j| crate::resave::fragment_handle(d, j))
        .find(|&h| h != 0)
        .and_then(|h| src.sets.get(&h));
    let doc = pairs(&d.display.bio);
    let mut s = String::new();
    for ((k, v), (_, v0)) in pairs(&mine).into_iter().zip(doc) {
        let base = kept.and_then(|set| set.iter().find(|a| a.0 == k)).map_or(v0, |a| a.1.clone());
        if base != v {
            s += &format!(r#" {k}="{v}""#)
        }
    }
    s
}

/// Applies the settings element `n` carries to `b`.
fn read_attrs(n: roxmltree::Node, b: &mut BioDisplay) {
    let yes = |k: &str| n.attribute(k).map(|v| v.trim() == "yes");
    let num = |k: &str| n.attribute(k).and_then(|v| v.trim().parse::<u8>().ok()).filter(|&x| x >= 1);
    if let Some(v) = yes("ShowResidueID") {
        b.ids = v
    }
    if let Some(v) = n.attribute("AminoAcidTermini").and_then(TerminiStyle::parse) {
        b.termini_style = v
    }
    if let Some(v) = yes("ShowSequenceTermini") {
        b.termini = v
    }
    if let Some(v) = yes("ShowSequenceBonds") {
        b.bonds = v
    }
    if let Some(v) = num("ResidueWrapCount") {
        b.wrap = v
    }
    if let Some(v) = num("ResidueBlockCount") {
        b.block_count = v
    }
    if let Some(v) = yes("ResidueZigZag") {
        b.zigzag = v
    }
    if let Some(v) = yes("NumberResidueBlocks") {
        b.number_blocks = v
    }
    if let Some(v) = yes("ResidueBlocks") {
        b.blocks = v
    }
    if let Some(v) = yes("ShowSequenceUnlinkedBranches") {
        b.unlinked_branches = v
    }
    if let Some(v) = yes("BondpaperLinearPeptide") {
        b.linear = v
    }
}

const ROOT_NAMES: &[&str] = &[
    "ShowResidueID",
    "AminoAcidTermini",
    "ShowSequenceTermini",
    "ShowSequenceBonds",
    "ResidueWrapCount",
    "ResidueBlockCount",
    "ResidueZigZag",
    "NumberResidueBlocks",
];

/// Reads the settings of a CDXML document after `biopoly::read`: the
/// document's from the root (when it has them; an older Bondpaper file
/// keeps the first sequence's, as before), each sequence's own from its
/// fragment, and the line breaks from the residue nodes.
pub fn read(root: roxmltree::Node, d: &mut Doc, map: &HashMap<&str, usize>) {
    if ROOT_NAMES.iter().any(|k| root.attribute(*k).is_some()) {
        let mut b = BioDisplay {
            one_letter: d.display.bio.one_letter,
            color_by_type: d.display.bio.color_by_type,
            ..Default::default()
        };
        read_attrs(root, &mut b);
        if b.valid() {
            d.display.bio = b
        }
    }
    if root.attribute("BondpaperColorByType") == Some("yes") {
        d.display.bio.color_by_type = true
    }
    let doc = d.display.bio.clone();
    for f in root.descendants().filter(|n| n.has_tag_name("fragment") && n.attribute("SequenceType").is_some()) {
        let residues: Vec<usize> = f
            .children()
            .filter(|n| n.has_tag_name("n"))
            .filter_map(|n| map.get(n.attribute("id")?).copied())
            .filter(|&i| i < d.atoms.len() && biopoly::is_residue(d, i))
            .collect();
        for n in f.children().filter(|n| n.has_tag_name("n") && n.attribute("BondpaperLineBreak") == Some("yes")) {
            if let Some(&i) = n.attribute("id").and_then(|id| map.get(id)).filter(|&&i| i < d.atoms.len()) {
                extra_mut(d, i).line_break = true
            }
        }
        read_fragment(f, d, &doc, &residues);
        // Each residue's own style and residue ID (R16-3).
        crate::residue_display::read_text_nodes(f, d, map);
    }
    // The numbers a sequence's own settings show are drawn now, not only
    // after the first edit (R16-3 fuzz).
    if any_override(d) || d.display.bio.ids || block_mode(&d.display.bio) {
        biopoly::sync(d)
    }
}

/// A sequence's own settings from its fragment `f`, for the chains of
/// `residues` (also `crate::monomer_form::read`, R16-1: a chain in the
/// monomer-node form gets its residues only after the nodes are read).
pub fn read_fragment(f: roxmltree::Node, d: &mut Doc, doc: &BioDisplay, residues: &[usize]) {
    let mut b = doc.clone();
    read_attrs(f, &mut b);
    if b == *doc || !b.valid() || residues.is_empty() {
        return;
    }
    for c in chains_of(d, residues) {
        set_own(d, &c, Some(b.clone()))
    }
}
