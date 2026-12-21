//! HELM and editing leftovers (R14-3).
//!
//! - DNA and RNA HELM paste as contracted strands, like peptides
//!   ([`STRANDS_AS_RESIDUES`], the one switch for it; ChemDraw 23 does the
//!   same, fixtures 41a, 41b and 44: one monomer node per monomer).
//! - Unknown monomers (HELM `?`): a residue labelled `?` with no structure.
//!   It is a residue when the paste marked it (`ResidueExtra::unknown`) or
//!   when it is bonded to a known residue (a file read back). Analysis
//!   leaves it out of the formula with a warning; Copy As HELM writes `?`.
//! - A second link between two residues that are already bonded (the ring
//!   closure of a cyclic dipeptide, a side-chain bridge between neighbours or
//!   between the two ends of a ring): `BondMeta::also` on their bond. Label
//!   expansion adds the bond (`crate::biopoly::reattach`), Copy As HELM and
//!   Expand Residues write the connection (`crate::residue_lib`).
//! - Contract Residues on the context menu of an expanded biopolymer.
use crate::biopoly;
use crate::helm::{Helm, Unit};
use crate::model::{Atom, Doc};
use crate::monomers::PolymerType;
use std::collections::HashMap;

// ------------------------------------------------------------ the switch

/// DNA and RNA HELM paste as contracted strands (one residue per
/// nucleotide), as peptides do. ChemDraw 23 pastes strands as monomers,
/// not atoms (R15-2: fixtures 41a, 41b and 44, which settle backlog14 §5
/// A3); `false` pastes them atom by atom again.
pub const STRANDS_AS_RESIDUES: bool = true;

/// True when every polymer of `h` is one Paste Special ▸ HELM draws as
/// residues: peptides, and strands while [`STRANDS_AS_RESIDUES`] is on.
pub fn pastes_as_residues(h: &Helm) -> bool {
    !h.polymers.is_empty()
        && h.polymers.iter().all(|p| match p.kind {
            PolymerType::Peptide => true,
            PolymerType::Rna => STRANDS_AS_RESIDUES,
            _ => false,
        })
}

// -------------------------------------------------------- unknown monomers

/// The label of an unknown monomer.
pub const UNKNOWN: &str = "?";
/// The analysis warning on an unknown monomer.
pub const UNKNOWN_WARNING: &str = "Unknown monomer (?): no structure, left out of the formula";

pub fn is_unknown_label(label: &str) -> bool {
    label == UNKNOWN
}

/// True when `h` has an unknown monomer.
pub fn has_unknown(h: &Helm) -> bool {
    fn any(units: &[Unit]) -> bool {
        units.iter().any(|u| match u {
            Unit::Plain(e, _) => e.iter().any(|e| !e.bracket && is_unknown_label(&e.id)),
            Unit::Group(inner, _) => any(inner),
        })
    }
    h.polymers.iter().any(|p| any(&p.units))
}

fn flagged(a: &Atom) -> bool {
    a.extra.bio.as_ref().is_some_and(|b| b.unknown)
}

/// True when atom `i` is an unknown monomer of a sequence.
pub fn is_unknown(d: &Doc, i: usize) -> bool {
    let Some(a) = d.atoms.get(i) else { return false };
    if !is_unknown_label(&a.e) {
        return false;
    }
    flagged(a) || known_neighbour(d, i).is_some()
}

/// The kind of a known residue bonded to atom `i`, directly or through a
/// run of other `?` atoms (a file read back keeps no flag).
fn known_neighbour(d: &Doc, i: usize) -> Option<PolymerType> {
    // One pass over the bonds for the neighbours of the `?` atoms, then a
    // walk over those (review 14: scanning every bond for every step made a
    // run of 1600 `?` atoms take 3 s per `chains` call, 9 s per analysis).
    // The usual case first: a known residue (or no `?`) right next to it.
    let mut further = false;
    for b in d.bonds.iter().filter(|b| b.0 == i || b.1 == i) {
        let Some(a) = d.atoms.get(b.0 + b.1 - i) else { continue };
        if let Some(kind) = biopoly::residue_kind(&a.e) {
            return Some(kind);
        }
        further |= is_unknown_label(&a.e);
    }
    if !further {
        return None;
    }
    let walk = |m: &mut Memo| -> Option<PolymerType> {
        if let Some(&k) = m.known.get(&i) {
            return k;
        }
        // The whole run of `?` atoms from `i`, breadth first: the first
        // known residue met is `i`'s; when the run meets one kind only (or
        // none) every atom of the run has that answer.
        let mut seen: std::collections::HashSet<usize> = [i].into();
        let mut queue = vec![i];
        let mut kinds: Vec<PolymerType> = vec![];
        let mut k = 0;
        while k < queue.len() && queue.len() <= 4096 {
            let x = queue[k];
            for &j in m.adj.get(&x).map(|v| v.as_slice()).unwrap_or(&[]) {
                if is_unknown_label(&d.atoms[j].e) {
                    if seen.insert(j) {
                        queue.push(j)
                    }
                } else if let Some(kind) = biopoly::residue_kind(&d.atoms[j].e) {
                    if !kinds.contains(&kind) {
                        kinds.push(kind)
                    }
                }
            }
            k += 1
        }
        let first = kinds.first().copied();
        if k == queue.len() && kinds.len() <= 1 {
            m.known.extend(queue.into_iter().map(|q| (q, first)))
        }
        first
    };
    MEMO.with(|m| {
        let mut m = m.borrow_mut();
        if !m.as_ref().is_some_and(|m| m.fits(d)) {
            *m = Some(Memo::of(d))
        }
        walk(m.as_mut().unwrap())
    })
}

/// The neighbours of each `?` atom and the answers for runs of `?` atoms,
/// remembered for the last drawing asked about. They
/// depend on the bonds, on which atoms are `?`, on the labels next to those
/// and on the library, all compared on each call.
struct Memo {
    mask: Vec<bool>,
    bonds: Vec<(usize, usize)>,
    around: Vec<(usize, String)>,
    lib: usize,
    adj: HashMap<usize, Vec<usize>>,
    known: HashMap<usize, Option<PolymerType>>,
}
thread_local! {
    static MEMO: std::cell::RefCell<Option<Memo>> = const { std::cell::RefCell::new(None) };
}
impl Memo {
    fn of(d: &Doc) -> Memo {
        let mask: Vec<bool> = d.atoms.iter().map(|a| is_unknown_label(&a.e)).collect();
        let mut adj: HashMap<usize, Vec<usize>> = HashMap::new();
        let mut around: Vec<usize> = vec![];
        for b in &d.bonds {
            if b.0 >= d.atoms.len() || b.1 >= d.atoms.len() {
                continue;
            }
            for (x, y) in [(b.0, b.1), (b.1, b.0)] {
                if mask[x] {
                    adj.entry(x).or_default().push(y);
                    if !mask[y] {
                        around.push(y)
                    }
                }
            }
        }
        around.sort_unstable();
        around.dedup();
        Memo {
            bonds: d.bonds.iter().map(|b| (b.0, b.1)).collect(),
            around: around.into_iter().map(|j| (j, d.atoms[j].e.clone())).collect(),
            lib: crate::monomers::library_key(crate::monomers::global()),
            mask,
            adj,
            known: Default::default(),
        }
    }
    fn fits(&self, d: &Doc) -> bool {
        self.mask.len() == d.atoms.len()
            && self.bonds.len() == d.bonds.len()
            && self.lib == crate::monomers::library_key(crate::monomers::global())
            && self.mask.iter().zip(&d.atoms).all(|(&q, a)| q == is_unknown_label(&a.e))
            && self.bonds.iter().zip(&d.bonds).all(|(&(x, y), b)| x == b.0 && y == b.1)
            && self.around.iter().all(|(j, e)| d.atoms.get(*j).is_some_and(|a| a.e == *e))
    }
}

/// The polymer kind of a chain that starts at unknown monomer `i`.
pub fn unknown_kind(d: &Doc, i: usize) -> Option<PolymerType> {
    is_unknown(d, i).then(|| known_neighbour(d, i).unwrap_or(PolymerType::Peptide))
}

/// Marks atom `i` as an unknown monomer.
pub fn mark_unknown(d: &mut Doc, i: usize) {
    d.atoms[i].extra.bio.get_or_insert_with(Default::default).unknown = true;
}

/// The end groups an unknown monomer at a chain end stands for while its
/// terminus is hidden: `H` on the N (5') end, `O` (an OH by valence) on the
/// other, as the shown terminus labels count them (verify-14: hiding the
/// termini of `PEPTIDE1{?.A.G}` took an H out of the formula). None on a
/// ring or an end that a BLOB, a bridge or a drawn atom takes. `chains` are
/// the drawing's chains, found once by the caller (label expansion asks for
/// every `?` atom: review 14, a chain of 1600 `?` residues took 21 s to
/// analyse when each found its chain again).
pub fn hidden_end_caps_in(d: &Doc, i: usize, chains: &[biopoly::Chain]) -> Vec<&'static str> {
    match chains.iter().find(|c| c.residues.contains(&i)) {
        Some(c) => end_caps(d, i, c),
        None => vec![],
    }
}

fn end_caps(d: &Doc, i: usize, c: &biopoly::Chain) -> Vec<&'static str> {
    if c.cyclic || !c.residues.contains(&i) {
        return vec![];
    }
    // Only bonds to the chain's own residues.
    let alone = d.bonds.iter().filter(|b| b.0 == i || b.1 == i).all(|b| c.residues.contains(&(b.0 + b.1 - i)));
    if !alone {
        return vec![];
    }
    let mut out = vec![];
    if c.residues.first() == Some(&i) && c.n_term.is_none() {
        out.push("H")
    }
    if c.residues.last() == Some(&i) && c.c_term.is_none() {
        out.push("O")
    }
    out
}

/// An unknown monomer as analysis sees it (after label expansion it reads
/// `R`).
pub fn is_unknown_atom(a: &Atom) -> bool {
    flagged(a) && (a.e == "R" || is_unknown_label(&a.e))
}

/// The status-line note for a drawing with unknown monomers ("" without).
pub fn unknown_note(d: &Doc) -> String {
    let n = (0..d.atoms.len()).filter(|&i| is_unknown(d, i)).count();
    match n {
        0 => String::new(),
        1 => "; 1 unknown monomer (?) has no structure and is left out of the formula".into(),
        n => format!("; {n} unknown monomers (?) have no structure and are left out of the formula"),
    }
}

/// Copy As HELM of a drawing with unknown monomers: every part must be a
/// contracted chain (`crate::residue_lib::component_helm`); the parts'
/// polymers are numbered on. `None` when the drawing has no unknown
/// monomer or another part (the usual recognition reads it then).
pub fn unknown_helm(d: &Doc, natural: bool) -> Option<String> {
    if !(0..d.atoms.len()).any(|i| is_unknown(d, i)) {
        return None;
    }
    let mut out = Helm { polymers: vec![], connections: vec![], groups: String::new(), annotation: String::new(), v2: true };
    let mut counts: HashMap<PolymerType, usize> = HashMap::new();
    for g in d.groups() {
        let text = crate::residue_lib::component_helm(d, &g)?;
        let h = Helm::parse(&text).ok()?;
        let mut rename: HashMap<String, String> = HashMap::new();
        for mut p in h.polymers {
            let n = counts.entry(p.kind).or_default();
            *n += 1;
            let id = format!("{}{n}", p.kind.name());
            rename.insert(p.id.clone(), id.clone());
            p.id = id;
            out.polymers.push(p);
        }
        for mut c in h.connections {
            c.from = rename.get(&c.from)?.clone();
            c.to = rename.get(&c.to)?.clone();
            out.connections.push(c);
        }
    }
    if natural {
        crate::helm_read::to_natural(&mut out, crate::monomers::global());
    }
    Some(out.write())
}

// ---------------------------------------------------------- second links

/// True when a second link on a bond of residue `i` uses its point `r`.
pub fn also_uses(d: &Doc, i: usize, r: u8) -> bool {
    (0..d.bonds.len()).any(|k| {
        let b = &d.bonds[k];
        (b.0 == i || b.1 == i) && d.meta(k).also.is_some_and(|p| (if b.0 == i { p.0 } else { p.1 }) == r)
    })
}

/// Records a link from point `ra` of residue `a` to point `rb` of residue
/// `b` on the bond that already joins them, and removes the terminal
/// groups `drops` (the labels on backbone points the link uses).
pub fn add_also(d: &mut Doc, a: usize, ra: u8, b: usize, rb: u8, drops: &[usize]) -> crate::files::Result<()> {
    let k = d.find(a, b).ok_or("Those residues are not bonded")?;
    if d.meta(k).also.is_some() || d.meta(k).bridged {
        return Err("Contract Residues cannot draw three links between two residues".into());
    }
    for (i, r) in [(a, ra), (b, rb)] {
        if !biopoly::attachment_points(d, i).iter().any(|p| p.r == r) {
            return Err(format!("{} has no free R{r} to link", d.atoms[i].e));
        }
    }
    let points = if d.bonds[k].0 == a { (ra, rb) } else { (rb, ra) };
    d.meta_mut(k).also = Some(points);
    if !drops.is_empty() {
        let mut gone = drops.to_vec();
        gone.sort_unstable();
        gone.dedup();
        d.remove(gone);
    }
    biopoly::sync(d);
    Ok(())
}

/// Reads the private attribute that carried a second link in Bondpaper's
/// own CDXML before R14-2 (now a second bond, `crate::bio_forms`).
pub fn read_also(n: roxmltree::Node, d: &mut Doc, k: usize) {
    let Some(v) = n.attribute("BondpaperAlsoPoints") else { return };
    let r: Vec<u8> = v.split(',').filter_map(|x| x.trim().parse().ok()).filter(|&x| (1..=3).contains(&x)).collect();
    if let [a, b] = r[..] {
        if k < d.bonds.len() {
            d.meta_mut(k).also = Some((a, b))
        }
    }
}

// ------------------------------------------------- Contract on the menu

/// The connected structure around atom `start` (one pass over the bonds).
fn part(d: &Doc, start: usize) -> Vec<usize> {
    let mut adj = vec![vec![]; d.atoms.len()];
    for b in &d.bonds {
        if b.0 < adj.len() && b.1 < adj.len() {
            adj[b.0].push(b.1);
            adj[b.1].push(b.0);
        }
    }
    let mut seen = vec![false; d.atoms.len()];
    let mut out = vec![start];
    seen[start] = true;
    let mut k = 0;
    while k < out.len() {
        for &j in &adj[out[k]] {
            if !seen[j] {
                seen[j] = true;
                out.push(j)
            }
        }
        k += 1
    }
    out.sort_unstable();
    out
}

/// The atoms Contract Residues takes for a right-click on atom `i`: the
/// selection when it holds `i` and more, else `i`'s structure.
pub fn contract_atoms(d: &Doc, selection: &[usize], i: usize) -> Vec<usize> {
    if selection.len() > 1 && selection.contains(&i) {
        let mut v: Vec<usize> = selection.iter().copied().filter(|&j| j < d.atoms.len()).collect();
        v.sort_unstable();
        v.dedup();
        return v;
    }
    part(d, i)
}

/// A cheap first test: full atoms only, with at least one amide or
/// phosphate (the bonds that join monomers).
fn may_contract(d: &Doc, atoms: &[usize]) -> bool {
    if atoms.len() < 4 || atoms.len() > 5000 || atoms.iter().any(|&i| biopoly::is_residue(d, i) || crate::model::element(&d.atoms[i].e).is_none()) {
        return false;
    }
    atoms.iter().any(|&i| d.atoms[i].e == "P")
        || d.bonds.iter().any(|b| {
            let (x, y) = (&d.atoms[b.0].e, &d.atoms[b.1].e);
            (x == "C" && y == "N") || (x == "N" && y == "C")
        })
}

/// Whether Contract Residues succeeds on `atoms`, remembered per drawing
/// (the context menu is laid out every frame).
///
/// Review-24: the answer was remembered by the elements, charges, isotopes
/// and bonds of `atoms` only, so a drawing that differs in anything else
/// Contract Residues reads (an explicit H count, a radical, an atom moved
/// onto another, a bond from the selection to an atom left out of it, the
/// monomer library) got the answer of the drawing asked about before it:
/// the menu offered Contract Residues where it then failed, or hid it
/// where it works. The key is now the whole drawing (its `Debug` text,
/// streamed into the hasher), the atoms and the library.
pub fn contractable(d: &Doc, atoms: &[usize]) -> bool {
    use std::hash::{Hash, Hasher};
    if !may_contract(d, atoms) {
        return false;
    }
    let key = {
        use std::fmt::Write as _;
        struct Text(std::collections::hash_map::DefaultHasher);
        impl std::fmt::Write for Text {
            fn write_str(&mut self, s: &str) -> std::fmt::Result {
                self.0.write(s.as_bytes());
                Ok(())
            }
        }
        let mut t = Text(Default::default());
        let _ = write!(t, "{d:?}");
        atoms.hash(&mut t.0);
        crate::monomers::library_key(crate::monomers::global()).hash(&mut t.0);
        t.0.finish()
    };
    thread_local! {
        static SEEN: std::cell::RefCell<HashMap<u64, bool>> = Default::default();
    }
    if let Some(v) = SEEN.with(|s| s.borrow().get(&key).copied()) {
        return v;
    }
    let mut t = d.clone();
    let ok = biopoly::contract(&mut t, atoms).is_ok() && !biopoly::chains(&t).is_empty();
    SEEN.with(|s| {
        let mut s = s.borrow_mut();
        if s.len() > 256 {
            s.clear()
        }
        s.insert(key, ok)
    });
    ok
}

/// The anchor atom of a right-click target that is not a residue.
fn anchor(e: &crate::editor::Editor, t: crate::context_menu::Target) -> Option<usize> {
    use crate::context_menu::Target;
    let i = match t {
        Target::Atom(i) => i,
        Target::Bond(k) => e.doc.bonds.get(k)?.0,
        Target::Selection => *e.selection.atoms.first()?,
        _ => return None,
    };
    (i < e.doc.atoms.len() && !biopoly::is_residue(&e.doc, i)).then_some(i)
}

/// Contract Residues for the context menu of an expanded biopolymer.
pub fn contract_item(e: &crate::editor::Editor, t: crate::context_menu::Target) -> Option<crate::menus::Item> {
    let i = anchor(e, t)?;
    let atoms = contract_atoms(&e.doc, &e.selection.atoms, i);
    contractable(&e.doc, &atoms).then(|| crate::menus::Item::Act {
        text: "Contract Residues".into(),
        act: crate::menus::Act::Bio(crate::bio_display::BioAct::Contract(i)),
        on: None,
        enabled: true,
    })
}

impl crate::editor::Editor {
    /// Contract Residues from the context menu: the selection holding atom
    /// `i`, else `i`'s structure.
    pub fn bio_contract_at(&mut self, i: usize) {
        if i >= self.doc.atoms.len() {
            self.error = Some("Right-click the biopolymer to contract".into());
            return;
        }
        let atoms = contract_atoms(&self.doc, &self.selection.atoms, i);
        let mut d = self.doc.clone();
        match biopoly::contract(&mut d, &atoms) {
            Ok(()) => {
                let n = n_of(&d).saturating_sub(n_of(&self.doc));
                self.cmds.action = Some("Contract Residues".into());
                self.selection = Default::default();
                self.status = format!("Contracted to {n} residue{}", if n == 1 { "" } else { "s" });
                self.change(d)
            }
            Err(e) => self.error = Some(e),
        }
    }
}

fn n_of(d: &Doc) -> usize {
    biopoly::chains(d).iter().map(|c| c.len()).sum()
}
