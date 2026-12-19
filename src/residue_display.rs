//! Per-residue biopolymer display (R16-3).
//!
//! ChemDraw 23 keeps the amino-acid style and the residue ID on each
//! monomer node (fixtures 41f and 41g): Toggle Standard Amino Acid Style
//! flips every targeted residue by its own state (a chain showing
//! `A-Gly-Leu-Phe` becomes `Ala-G-L-F`), and Show Residue ID on a
//! right-clicked residue numbers that residue alone. Bondpaper keeps both
//! on the residue (`bio_display::ResidueExtra::one_letter` / `show_id`):
//! `None` follows the document's default style (Document Settings) and the
//! sequence's numbering (Show Residue ID / Show Block Number of the
//! sequence or the document), `Some` is the residue's own value. Values
//! equal to what the residue would show anyway are not stored, so a
//! residue follows its document and sequence again once it agrees with
//! them.
//!
//! - Drawing: `residue_lib::shown` (the code a residue shows) and
//!   `biopoly::sync` (the residue's number) ask [`one_letter`] and
//!   [`own_id`].
//! - Commands: Toggle Standard Amino Acid Style ([`style_targets`],
//!   [`toggle_style`], [`toggle_style_everywhere`]); Show Residue ID from
//!   the residue menu and from Structure ▸ Biopolymer
//!   (`Editor::residue_ids_at`, `Editor::bio_residue_ids`). Each is one
//!   undo step.
//! - Files: the monomer-node form writes `ShowResidueID` and ChemDraw's
//!   `residueID` object tag on the node ([`residue_id_tag`],
//!   `crate::monomer_write`) and the node's text in the residue's style;
//!   the text-label form writes `ShowResidueID` on the residue node
//!   ([`id_attr`], `biopoly::node_attrs`), the node text in the residue's
//!   style and `SequenceType` by the style most residues show
//!   ([`chain_one_letter`]). Both are read back per node
//!   ([`read_monomer_nodes`], [`read_text_nodes`]).
//!
//! Toggling a residue's style also drops its own residue ID, as ChemDraw
//! did when the lead toggled fixture 41f's whole chain (41g: the ID of Ala
//! went away).
use crate::biopoly::{self, Chain};
use crate::editor::Editor;
use crate::model::Doc;
use crate::monomers::PolymerType;
use emath::Vec2 as V;
use std::collections::HashMap;

// ------------------------------------------------------------- style

/// The residue's own style, if it has one.
pub fn own_style(d: &Doc, i: usize) -> Option<bool> {
    d.atoms.get(i)?.extra.bio.as_ref()?.one_letter
}

/// Whether residue `i` shows the one-letter style: its own, else the
/// document's default.
pub fn one_letter(d: &Doc, i: usize) -> bool {
    own_style(d, i).unwrap_or(d.display.bio.one_letter)
}

/// True for a residue with a one-letter code (the style changes it).
pub fn has_code(d: &Doc, i: usize) -> bool {
    d.atoms.get(i).is_some_and(|a| crate::residue_lib::one_letter(&a.e).is_some()) && biopoly::is_residue(d, i)
}

/// Gives residue `i` the style `on`, kept as its own only where it differs
/// from the document's default.
fn store_style(d: &mut Doc, i: usize, on: bool) {
    if i >= d.atoms.len() {
        return;
    }
    let own = (on != d.display.bio.one_letter).then_some(on);
    if own_style(d, i) == own {
        return;
    }
    crate::bio_display::extra_mut(d, i).one_letter = own;
    crate::bio_display::tidy(d, i)
}

/// Sets residue `i`'s style; ChemDraw's kept label text no longer fits.
pub fn set_style(d: &mut Doc, i: usize, on: bool) {
    if i >= d.atoms.len() {
        return;
    }
    let was = one_letter(d, i);
    store_style(d, i, on);
    if was != on {
        d.atoms[i].written = None
    }
}

/// The style most of chain `c`'s standard residues show (ties and chains
/// without one go by the document): `SequenceType` of the text-label
/// form, which has one per fragment.
pub fn chain_one_letter(d: &Doc, c: &Chain) -> bool {
    let coded: Vec<usize> = c.residues.iter().copied().filter(|&i| has_code(d, i)).collect();
    let one = coded.iter().filter(|&&i| one_letter(d, i)).count();
    let n = coded.len();
    if n == 0 {
        return d.display.bio.one_letter;
    }
    2 * one > n || 2 * one == n && d.display.bio.one_letter
}

// ------------------------------------------------------- residue IDs

/// The residue's own Show Residue ID, if it has one.
pub fn own_id(d: &Doc, i: usize) -> Option<bool> {
    d.atoms.get(i)?.extra.bio.as_ref()?.show_id
}

/// What the numbers of chain `c` start after: 1 when an acetyl cap starts
/// a peptide (ChemDraw's `ac` monomer is residue 1 and the first amino
/// acid residue 2, fixture 41f; Bondpaper writes it so, `monomer_write`),
/// else 0.
pub fn number_base(d: &Doc, c: &Chain) -> usize {
    let ac = c.kind == PolymerType::Peptide && !c.cyclic && c.n_term.and_then(|t| d.atoms.get(t)).is_some_and(|a| a.e == "Ac");
    usize::from(ac)
}

/// Whether the sequence's numbering shows residue `i`'s number.
fn numbered_by_chain(d: &Doc, i: usize) -> bool {
    let Some(c) = biopoly::chain_at(d, i) else { return false };
    let Some(k) = c.index_of(i) else { return false };
    crate::bio_display::numbered(&crate::bio_display::of_chain(d, &c), k + 1, c.len()) == Some(true)
}

/// Whether residue `i` shows its number.
pub fn shows_id(d: &Doc, i: usize) -> bool {
    own_id(d, i).unwrap_or_else(|| numbered_by_chain(d, i))
}

/// Shows or hides residue `i`'s number, kept as its own only where the
/// sequence's numbering says otherwise. (Call `biopoly::sync` after.)
pub fn set_id(d: &mut Doc, i: usize, on: bool) {
    if i >= d.atoms.len() || !biopoly::is_residue(d, i) {
        return;
    }
    let own = (on != numbered_by_chain(d, i)).then_some(on);
    if own_id(d, i) == own {
        return;
    }
    crate::bio_display::extra_mut(d, i).show_id = own;
    crate::bio_display::tidy(d, i)
}

/// ` ShowResidueID="yes|no"` for a residue with its own value, else nothing.
pub fn id_attr(d: &Doc, i: usize) -> String {
    match own_id(d, i) {
        Some(v) => format!(r#" ShowResidueID="{}""#, if v { "yes" } else { "no" }),
        None => String::new(),
    }
}

/// The colour of a residue number in ChemDraw's files (fixture 41f).
const ID_GRAY: [u8; 3] = [136, 136, 136];

/// ChemDraw's `residueID` object tag of a monomer node whose number `n`
/// shows (fixture 41f): the number in small grey type above and right of
/// the node at `p`.
pub fn residue_id_tag(n: usize, p: V, pos: &dyn Fn(V) -> String, next: &mut usize) -> String {
    // Points per drawing unit of the file being written.
    let xy = |s: String| -> Option<V> {
        let mut it = s.split_whitespace().map(|t| t.parse::<f32>().ok());
        Some(V::new(it.next()??, it.next()??))
    };
    let k = match (xy(pos(p)), xy(pos(p + V::new(1., 0.)))) {
        (Some(a), Some(b)) if (b.x - a.x).abs() > 1e-6 => b.x - a.x,
        _ => 1.,
    };
    let offset = V::new(8., -16.75);
    let gray = crate::fidelity::rgb_value(ID_GRAY);
    let id = *next;
    *next += 1;
    format!(
        r#"<objecttag id="{id}" TagType="Unknown" PositioningType="offset" PositioningOffset="8 -16.75" Name="residueID"><t p="{}" color="{gray}" CaptionLineHeight="variable"><s font="3" size="7.5" color="{gray}">{n}</s></t></objecttag>"#,
        pos(p + offset / k)
    )
}

// ------------------------------------------------------------ targets

/// The residues Toggle Standard Amino Acid Style acts on: the selected
/// residues; else every residue of the sequences a selected terminus or
/// bond belongs to; else the Monomer tool's insertion point. `None` when
/// nothing is picked (the whole drawing).
pub fn style_targets(e: &Editor) -> Option<Vec<usize>> {
    let d = &e.doc;
    let s = &e.selection;
    let picked: Vec<usize> = s.atoms.iter().copied().filter(|&i| i < d.atoms.len() && biopoly::is_residue(d, i)).collect();
    if !picked.is_empty() {
        return Some(picked);
    }
    if !s.atoms.is_empty() || !s.bonds.is_empty() {
        // Atoms and bonds next to a residue name its sequence.
        let mut near: Vec<usize> = vec![];
        for &a in s.atoms.iter().filter(|&&a| a < d.atoms.len()) {
            near.extend(d.bonds.iter().filter(|b| b.0 == a || b.1 == a).map(|b| b.0 + b.1 - a));
        }
        for &k in s.bonds.iter().filter(|&&k| k < d.bonds.len()) {
            near.extend([d.bonds[k].0, d.bonds[k].1]);
        }
        let chains = crate::bio_display::chains_of(d, &near);
        return Some(chains.into_iter().flat_map(|c| c.residues).collect());
    }
    if let Some(i) = e.bio.cursor.get().filter(|&i| i < d.atoms.len() && biopoly::is_residue(d, i)) {
        return Some(vec![i]);
    }
    None
}

/// Every residue of every sequence.
fn all_residues(d: &Doc) -> Vec<usize> {
    biopoly::chains(d).into_iter().filter(|c| c.kind == PolymerType::Peptide).flat_map(|c| c.residues).collect()
}

/// Flips each of `targets` (those with a one-letter code) by its own
/// state, dropping its own residue ID; returns how many flipped.
pub fn toggle_style(d: &mut Doc, targets: &[usize]) -> usize {
    let mut t: Vec<usize> = targets.iter().copied().filter(|&i| has_code(d, i)).collect();
    t.sort_unstable();
    t.dedup();
    for &i in &t {
        let on = !one_letter(d, i);
        set_style(d, i, on);
        drop_id(d, i);
    }
    if !t.is_empty() {
        biopoly::sync(d)
    }
    t.len()
}

/// Nothing picked: every residue flips by its own state and the
/// document's default flips with them (so residues that follow it keep
/// following it).
pub fn toggle_style_everywhere(d: &mut Doc) -> usize {
    let t: Vec<usize> = all_residues(d).into_iter().filter(|&i| has_code(d, i)).collect();
    let want: Vec<(usize, bool)> = t.iter().map(|&i| (i, !one_letter(d, i))).collect();
    d.display.bio.one_letter = !d.display.bio.one_letter;
    for (i, on) in want {
        store_style(d, i, on);
        d.atoms[i].written = None;
        drop_id(d, i);
    }
    biopoly::sync(d);
    t.len()
}

fn drop_id(d: &mut Doc, i: usize) {
    if own_id(d, i).is_some() {
        crate::bio_display::extra_mut(d, i).show_id = None;
        crate::bio_display::tidy(d, i)
    }
}

/// The check mark of Toggle Standard Amino Acid Style: every targeted
/// standard residue shows the one-letter code.
pub fn style_checked(e: &Editor) -> bool {
    let d = &e.doc;
    let t = style_targets(e).unwrap_or_else(|| all_residues(d));
    let coded: Vec<usize> = t.into_iter().filter(|&i| has_code(d, i)).collect();
    if coded.is_empty() {
        return d.display.bio.one_letter;
    }
    coded.iter().all(|&i| one_letter(d, i))
}

/// The residues the residue menu's Show Residue ID acts on: the clicked
/// one, or the selected residues when it is one of them.
pub fn id_targets(e: &Editor, i: usize) -> Vec<usize> {
    let d = &e.doc;
    if i >= d.atoms.len() || !biopoly::is_residue(d, i) {
        return vec![];
    }
    if e.selection.atoms.contains(&i) {
        let v: Vec<usize> = e.selection.atoms.iter().copied().filter(|&j| j < d.atoms.len() && biopoly::is_residue(d, j)).collect();
        if v.len() > 1 {
            return v;
        }
    }
    vec![i]
}

/// The residues Structure ▸ Biopolymer ▸ Show Residue Numbers acts on:
/// the selected residues, else the Monomer tool's insertion point; empty
/// means the document's setting.
fn picked_residues(e: &Editor) -> Vec<usize> {
    let d = &e.doc;
    let v: Vec<usize> = e.selection.atoms.iter().copied().filter(|&j| j < d.atoms.len() && biopoly::is_residue(d, j)).collect();
    if !v.is_empty() {
        return v;
    }
    e.bio.cursor.get().filter(|&i| i < d.atoms.len() && biopoly::is_residue(d, i)).into_iter().collect()
}

/// The check mark of Show Residue Numbers.
pub fn ids_checked(e: &Editor) -> bool {
    let t = picked_residues(e);
    if t.is_empty() {
        return e.doc.display.bio.ids;
    }
    t.iter().all(|&i| shows_id(&e.doc, i))
}

impl Editor {
    /// Show Residue ID from the residue menu: the clicked residue (or the
    /// selected ones) shows or hides its number.
    pub fn residue_ids_at(&mut self, i: usize) {
        let t = id_targets(self, i);
        if t.is_empty() {
            self.error = Some("Right-click a residue of a sequence".into());
            return;
        }
        self.residue_ids_on(&t)
    }
    /// Structure ▸ Biopolymer ▸ Show Residue Numbers: the picked residues'
    /// own numbers, else the document's setting.
    pub fn bio_residue_ids(&mut self) {
        let t = picked_residues(self);
        if t.is_empty() {
            return self.bio_toggle(crate::biopoly::Setting::Ids);
        }
        self.residue_ids_on(&t)
    }
    fn residue_ids_on(&mut self, t: &[usize]) {
        let mut d = self.doc.clone();
        let on = !t.iter().all(|&i| shows_id(&d, i));
        for &i in t {
            set_id(&mut d, i, on)
        }
        biopoly::sync(&mut d);
        self.cmds.action = Some("Show Residue ID".into());
        self.status = format!("Residue ID {} on {} residue{}", if on { "shown" } else { "hidden" }, t.len(), if t.len() == 1 { "" } else { "s" });
        self.change(d)
    }
}

// ------------------------------------------------------------ reading

fn node_text(n: roxmltree::Node) -> String {
    n.children().filter(|c| c.has_tag_name("t")).flat_map(|t| t.descendants()).filter(|x| x.is_text()).map(|x| x.text().unwrap_or("")).collect::<String>().trim().to_string()
}

fn yes_no(n: roxmltree::Node) -> Option<bool> {
    match n.attribute("ShowResidueID")?.trim() {
        "yes" => Some(true),
        "no" => Some(false),
        _ => None,
    }
}

/// Reads one node's style and residue ID into residue `i`; true when a
/// residue ID was read.
fn read_node(n: roxmltree::Node, d: &mut Doc, i: usize) -> bool {
    if n.attribute("ExternalConnectionType") == Some("Peptide") && has_code(d, i) {
        let text = node_text(n);
        if !text.is_empty() {
            store_style(d, i, text.chars().count() == 1);
        }
    }
    match yes_no(n) {
        Some(v) => {
            let before = own_id(d, i);
            set_id(d, i, v);
            own_id(d, i) != before
        }
        None => false,
    }
}

/// The monomer nodes of ChemDraw-form fragment `f` (read as residues
/// `residues`, placed where the nodes are, at `scale`): each residue takes
/// its node's style and Show Residue ID.
pub fn read_monomer_nodes(f: roxmltree::Node, d: &mut Doc, residues: &[usize], scale: f32) {
    let mut taken: HashMap<usize, ()> = HashMap::new();
    let mut ids = false;
    let tol = (0.05 * crate::model::L).max(0.5);
    for n in f.children().filter(|n| crate::monomer_form::is_monomer_node(*n)) {
        let Some(p) = n.attribute("p").and_then(|v| {
            let mut it = v.split_whitespace().map(|t| t.parse::<f32>().ok());
            Some(V::new(it.next()??, it.next()??))
        }) else {
            continue;
        };
        let at = p * scale;
        let best = residues
            .iter()
            .copied()
            .filter(|&i| i < d.atoms.len() && !taken.contains_key(&i))
            .map(|i| (i, (d.atoms[i].p - at).length()))
            .filter(|x| x.1.is_finite() && x.1 <= tol)
            .min_by(|a, b| a.1.total_cmp(&b.1));
        let Some((i, _)) = best else { continue };
        taken.insert(i, ());
        ids |= read_node(n, d, i);
    }
    if ids {
        biopoly::sync(d)
    }
}

/// The residue nodes of text-label fragment `f` (`map`: node id → atom):
/// each residue takes its node's style (the code or the name its text
/// shows) and Show Residue ID.
pub fn read_text_nodes(f: roxmltree::Node, d: &mut Doc, map: &HashMap<&str, usize>) {
    let mut ids = false;
    for n in f.children().filter(|n| n.has_tag_name("n")) {
        let Some(&i) = n.attribute("id").and_then(|id| map.get(id)) else { continue };
        if i >= d.atoms.len() || !biopoly::is_residue(d, i) {
            continue;
        }
        ids |= read_node(n, d, i);
    }
    if ids {
        biopoly::sync(d)
    }
}
