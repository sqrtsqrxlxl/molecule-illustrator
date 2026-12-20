//! R16-1: Bondpaper's chains written in ChemDraw 23's monomer-node form.
//!
//! ChemDraw 23 makes every sequence (HELM toolbar, Paste Special ▸ HELM)
//! as one `NodeType="Monomer"` node per HELM monomer and reads the older
//! text-label form of its Samples as anonymous CHEM / inline-SMILES
//! monomers (window check X6). So a chain whose residues all resolve to
//! library or carried monomers is written here in the monomer form, in the
//! shape of the ChemDraw-authored fixtures 41a–41e, 43 and 44
//! (`crate::monomer_form` describes the form and reads it back):
//!
//! - a peptide residue is one monomer node; an `Ac` / `NH2` end is the
//!   library's `ac` / `am` cap monomer, an `H` / `OH` end a `Terminus` node;
//! - a nucleotide residue (`dA`, `DNAC`, `sP-LR(C)` …) is its sugar, base
//!   and (after the first) phosphate as three nodes;
//! - each node holds the monomer's structure with numbered connection
//!   points, `ConnectionOrder` / `BondOrdering`, and the definition tags
//!   (symbol, name, natural analog, type, polymer type, caps, formula with
//!   R points as ²⁰F, ²¹F …, each cap's small CDXML document);
//! - backbone bonds are `Staggered`, a ring closure `Cyclic`, a bridge
//!   `Bridged`, a terminus, base or unlinked-branch bond `Linear`; a free
//!   side-chain point gets an `UnlinkedBranch` node (fixture 43); BLOBs
//!   are `monomer_form::blob_node`.
//!
//! A chain with a residue that does not resolve (`?`, a hand-drawn
//! nickname, an end group that is no cap monomer) is written whole in the
//! text-label form, as is every chain of a document read from ChemDraw in
//! that form (its Samples resave unchanged). Whether ChemDraw accepts a
//! chain that mixes monomer nodes with nickname nodes is unchecked (window
//! A1), so a chain is never mixed. Before a fragment is used it is read
//! back (`monomer_form::helm_of`) and its HELM must build the molecule the
//! drawing expands to; otherwise the text-label form is written.
use crate::biopoly::{self, Chain};
use crate::model::Doc;
use crate::monomers::{Monomer, PolymerType};
use emath::{vec2, Vec2 as V};
use std::collections::{BTreeMap, HashMap, HashSet};

/// One node of the written fragment that is a monomer.
#[derive(Clone, Debug)]
pub(crate) struct Unit {
    /// `None` for a BLOB.
    pub(crate) m: Option<Monomer>,
    /// The drawing atom the node stands for (its id is the atom's).
    pub(crate) atom: Option<usize>,
    pub(crate) p: V,
    /// Residue number in its chain (residue-level monomers only).
    pub(crate) residue: Option<usize>,
    pub(crate) text: String,
    /// An inline-SMILES peptide residue (R17-1): its SMILES (`m` is `None`).
    pub(crate) smiles: Option<String>,
}

/// A chain end or free side-chain point: a `Terminus` or `UnlinkedBranch`
/// node with the cap of the point.
#[derive(Clone, Debug)]
pub(crate) struct End {
    pub(crate) unit: usize,
    pub(crate) r: u8,
    pub(crate) cap: String,
    pub(crate) p: V,
    pub(crate) atom: Option<usize>,
    pub(crate) terminus: bool,
}

/// A bond between two monomer nodes at points `ra` and `rb`.
#[derive(Clone, Debug)]
pub(crate) struct Link {
    pub(crate) a: usize,
    pub(crate) ra: u8,
    pub(crate) b: usize,
    pub(crate) rb: u8,
    pub(crate) conn: &'static str,
}

#[derive(Default, Debug)]
pub(crate) struct Plan {
    pub(crate) units: Vec<Unit>,
    pub(crate) ends: Vec<End>,
    pub(crate) links: Vec<Link>,
}

/// Where a residue's attachment points are among the units: R1 on the
/// first unit (a nucleotide's phosphate, else the residue's monomer), R2
/// and side-chain points on the main unit.
#[derive(Clone, Copy, Debug)]
struct Spots {
    r1: usize,
    main: usize,
    peptide: bool,
}

impl Spots {
    fn at(&self, r: u8) -> Option<(usize, u8)> {
        match r {
            1 => Some((self.r1, 1)),
            2 => Some((self.main, 2)),
            r if self.peptide && r >= 3 => Some((self.main, r)),
            _ => None,
        }
    }
}

/// The (5'-phosphate, sugar, base) monomers of nucleotide residue `label`.
fn nucleotide(label: &str) -> Option<(Option<Monomer>, Monomer, Monomer)> {
    let (p, s, b) = crate::nucleotide_parts::parts_of(label)?;
    let lib = crate::monomers::global();
    let find = |x: &str| lib.find(PolymerType::Rna, x).cloned();
    let phosphate = match p {
        Some(p) => Some(find(&p)?),
        None => None,
    };
    Some((phosphate, find(&s)?, find(&b)?))
}

/// True when the group's chains came from a ChemDraw document in the
/// text-label form (kept fragment attributes): they stay in that form.
pub(crate) fn from_text_labels(d: &Doc, group: &[usize]) -> bool {
    d.source.is_some() && group.iter().any(|&j| crate::resave::fragment_handle(d, j) != 0)
}

pub(crate) fn cap_label(cap: &str) -> String {
    crate::monomer_libs::cap_name(cap)
}

/// The plan of nodes for `group`, or `None` when it is not made only of
/// chains whose every residue and end resolves.
fn plan(d: &Doc, group: &[usize]) -> Option<Plan> {
    if group.is_empty() || group.len() > 4000 || from_text_labels(d, group) {
        return None;
    }
    let set: HashSet<usize> = group.iter().copied().collect();
    if !group.iter().any(|&j| biopoly::is_residue(d, j)) {
        return None;
    }
    let all = biopoly::chains(d);
    let chains: Vec<&Chain> = all.iter().filter(|c| c.residues.iter().any(|r| set.contains(r))).collect();
    let mut members: HashSet<usize> = HashSet::new();
    for c in &chains {
        // A cyclic strand closes from its last residue onto the first one's
        // 5'-phosphate (R18-2, `crate::ring_strand`).
        if !matches!(c.kind, PolymerType::Peptide | PolymerType::Rna) {
            return None;
        }
        for a in c.atoms() {
            if !set.contains(&a) {
                return None;
            }
            members.insert(a);
        }
    }
    if group.iter().any(|&j| !members.contains(&j) && !crate::blob::is_blob(d, j)) {
        return None;
    }
    let step = biopoly::step(d);
    let lib = crate::monomers::global();
    let carried: std::cell::OnceCell<Vec<crate::monomer_libs::Entry>> = Default::default();
    let mut plan = Plan::default();
    let mut spots: HashMap<usize, Spots> = HashMap::new();
    // Units of each chain, residue by residue.
    for c in &chains {
        let mut number = 0;
        let mut next_number = || {
            number += 1;
            Some(number)
        };
        let dir = |k: usize| -> V {
            let n = c.residues.len();
            if n < 2 {
                return vec2(1., 0.);
            }
            let (a, b) = if k + 1 < n { (c.residues[k], c.residues[k + 1]) } else { (c.residues[k - 1], c.residues[k]) };
            let v = d.atoms[b].p - d.atoms[a].p;
            if v.length() > 1e-3 { v.normalized() } else { vec2(1., 0.) }
        };
        // An N-terminal acetyl cap is the `ac` monomer.
        let ac_unit = match c.n_term.map(|t| (t, d.atoms[t].e.as_str())) {
            Some((t, "Ac")) if c.kind == PolymerType::Peptide => {
                let m = lib.find(PolymerType::Peptide, "ac").filter(|m| m.has_r(2) && !m.has_r(1))?.clone();
                plan.units.push(Unit { text: m.symbol.clone(), m: Some(m), atom: Some(t), p: d.atoms[t].p, residue: next_number(), smiles: None });
                Some(plan.units.len() - 1)
            }
            _ => None,
        };
        for (k, &j) in c.residues.iter().enumerate() {
            let label = d.atoms[j].e.as_str();
            let p = d.atoms[j].p;
            match c.kind {
                PolymerType::Peptide => {
                    if crate::helm_extra::is_unknown(d, j) {
                        return None;
                    }
                    let m = match crate::residue_lib::monomer_of(label).filter(|m| m.polymer == PolymerType::Peptide) {
                        Some(m) => m.clone(),
                        None => {
                            let carried = carried.get_or_init(|| crate::monomer_libs::carried(d));
                            crate::monomer_form::carried_residue(d, j, carried)?.1
                        }
                    };
                    if !m.has_r(1) || !m.has_r(2) || m.build().is_err() {
                        return None;
                    }
                    let text = crate::residue_lib::shown(d, j).unwrap_or_else(|| label.to_string());
                    plan.units.push(Unit { m: Some(m), atom: Some(j), p, residue: next_number(), text, smiles: None });
                    let u = plan.units.len() - 1;
                    spots.insert(j, Spots { r1: u, main: u, peptide: true });
                }
                _ => {
                    let (phosphate, sugar, base) = nucleotide(label)?;
                    if [phosphate.as_ref(), Some(&sugar), Some(&base)].into_iter().flatten().any(|m| m.build().is_err()) {
                        return None;
                    }
                    let first = match phosphate {
                        Some(m) => {
                            let before = if k > 0 { c.residues.get(k - 1) } else if c.cyclic { c.residues.last() } else { None };
                            let at = before.map_or(p - dir(k) * step, |&b| (d.atoms[b].p + p) * 0.5);
                            plan.units.push(Unit { text: m.symbol.clone(), m: Some(m), atom: None, p: at, residue: None, smiles: None });
                            Some(plan.units.len() - 1)
                        }
                        None => None,
                    };
                    plan.units.push(Unit { text: sugar.symbol.clone(), m: Some(sugar), atom: Some(j), p, residue: next_number(), smiles: None });
                    let s = plan.units.len() - 1;
                    plan.units.push(Unit { text: base.symbol.clone(), m: Some(base), atom: None, p: p + vec2(0., step), residue: None, smiles: None });
                    let b = plan.units.len() - 1;
                    if let Some(f) = first {
                        plan.links.push(Link { a: f, ra: 2, b: s, rb: 1, conn: "Staggered" });
                    }
                    plan.links.push(Link { a: s, ra: 3, b, rb: 1, conn: "Linear" });
                    spots.insert(j, Spots { r1: first.unwrap_or(s), main: s, peptide: false });
                }
            }
        }
        // The ends: a cap monomer, a terminus node, or (termini hidden) a
        // terminus node with the point's own cap.
        let first = spots[&c.residues[0]];
        let last = spots[c.residues.last()?];
        if let Some(u) = ac_unit {
            plan.links.push(Link { a: u, ra: 2, b: first.r1, rb: 1, conn: "Staggered" });
        } else if let Some(t) = c.n_term {
            let cap = plan.units[first.r1].m.as_ref()?.caps.iter().find(|x| x.0 == 1)?.1.clone();
            if cap_label(&cap) != d.atoms[t].e {
                return None;
            }
            plan.ends.push(End { unit: first.r1, r: 1, cap, p: d.atoms[t].p, atom: Some(t), terminus: true });
        }
        if let Some(t) = c.c_term {
            if d.atoms[t].e == "NH2" && c.kind == PolymerType::Peptide {
                let m = lib.find(PolymerType::Peptide, "am").filter(|m| m.has_r(1) && !m.has_r(2))?.clone();
                plan.units.push(Unit { text: m.symbol.clone(), m: Some(m), atom: Some(t), p: d.atoms[t].p, residue: next_number(), smiles: None });
                plan.links.push(Link { a: last.main, ra: 2, b: plan.units.len() - 1, rb: 1, conn: "Staggered" });
            } else {
                let cap = plan.units[last.main].m.as_ref()?.caps.iter().find(|x| x.0 == 2)?.1.clone();
                if cap_label(&cap) != d.atoms[t].e {
                    return None;
                }
                plan.ends.push(End { unit: last.main, r: 2, cap, p: d.atoms[t].p, atom: Some(t), terminus: true });
            }
        }
    }
    // Bonds of the drawing between residues, and to BLOBs.
    let ends_of: HashSet<usize> = chains.iter().flat_map(|c| c.n_term.into_iter().chain(c.c_term)).collect();
    let mut blob_unit: HashMap<usize, usize> = HashMap::new();
    for (k, b) in d.bonds.iter().enumerate() {
        let (x, y) = (b.0, b.1);
        if !set.contains(&x) && !set.contains(&y) {
            continue;
        }
        if !set.contains(&x) || !set.contains(&y) || b.2 != 1 {
            return None;
        }
        if ends_of.contains(&x) || ends_of.contains(&y) {
            continue;
        }
        let (bx, by) = (crate::blob::is_blob(d, x), crate::blob::is_blob(d, y));
        if bx && by {
            return None;
        }
        if bx || by {
            let (r, blob) = if bx { (y, x) } else { (x, y) };
            let c = chains.iter().find(|c| c.residues.contains(&r))?;
            let point = blob_point(d, c, r)?;
            let (u, rr) = spots.get(&r)?.at(point)?;
            let bu = *blob_unit.entry(blob).or_insert_with(|| {
                plan.units.push(Unit { m: None, atom: Some(blob), p: d.atoms[blob].p, residue: None, text: d.atoms[blob].e.clone(), smiles: None });
                plan.units.len() - 1
            });
            plan.links.push(Link { a: u, ra: rr, b: bu, rb: 1, conn: if point < 3 { "Staggered" } else { "Bridged" } });
            continue;
        }
        let ra = crate::bio_forms::point_of(d, &all, x, k)?;
        let rb = crate::bio_forms::point_of(d, &all, y, k)?;
        let (ua, pa) = spots.get(&x)?.at(ra)?;
        let (ub, pb) = spots.get(&y)?.at(rb)?;
        let conn = if biopoly::bridge_points(d, k).is_some() || ra >= 3 || rb >= 3 {
            "Bridged"
        } else if (ra, rb) == (1, 2) || (ra, rb) == (2, 1) {
            // Backbone: a ring closure joins the last residue to the first.
            let c = chains.iter().find(|c| c.residues.contains(&x))?;
            let (ix, iy) = (c.index_of(x)?, c.index_of(y)?);
            if c.cyclic && ix.abs_diff(iy) + 1 == c.len() && c.len() > 2 {
                "Cyclic"
            } else {
                "Staggered"
            }
        } else {
            "Bridged"
        };
        plan.links.push(Link { a: ua, ra: pa, b: ub, rb: pb, conn });
        // A second link on the same bond (R14-3) is a bond of its own.
        if let Some((sa, sb)) = d.meta(k).also {
            let (ua, pa) = spots.get(&x)?.at(sa)?;
            let (ub, pb) = spots.get(&y)?.at(sb)?;
            let conn = if sa == 3 || sb == 3 { "Bridged" } else { "Cyclic" };
            plan.links.push(Link { a: ua, ra: pa, b: ub, rb: pb, conn });
        }
    }
    // Every point at most once, and only points the monomer has.
    let mut used: HashSet<(usize, u8)> = HashSet::new();
    for l in &plan.links {
        for (u, r) in [(l.a, l.ra), (l.b, l.rb)] {
            match &plan.units[u].m {
                Some(m) if !m.has_r(r) => return None,
                Some(_) if !used.insert((u, r)) => return None,
                _ => {}
            }
        }
    }
    for e in &plan.ends {
        if !used.insert((e.unit, e.r)) {
            return None;
        }
    }
    // Free points: a hidden terminus at a chain end, else an unlinked
    // branch (fixture 43), each with the monomer's cap.
    let chain_ends: HashSet<(usize, u8)> = chains
        .iter()
        .filter(|c| !c.cyclic)
        .flat_map(|c| [spots.get(&c.residues[0]).map(|s| (s.r1, 1)), c.residues.last().and_then(|r| spots.get(r)).map(|s| (s.main, 2))])
        .flatten()
        .collect();
    let mut free = vec![];
    for (u, unit) in plan.units.iter().enumerate() {
        let Some(m) = &unit.m else { continue };
        for (r, cap) in &m.caps {
            if used.contains(&(u, *r)) {
                continue;
            }
            let terminus = chain_ends.contains(&(u, *r));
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
    Some(plan)
}

/// The attachment point a BLOB bonded to residue `r` of chain `c` uses (as
/// `crate::blob` reads it): a free C/3' end R2, a free N/5' end R1, else a
/// peptide side chain R3.
fn blob_point(d: &Doc, c: &Chain, r: usize) -> Option<u8> {
    let k = c.index_of(r)?;
    if !c.cyclic && k + 1 == c.len() && c.c_term.is_none() {
        return Some(2);
    }
    if !c.cyclic && k == 0 && c.n_term.is_none() {
        return Some(1);
    }
    (c.kind == PolymerType::Peptide && biopoly::site(&d.atoms[r].e, 3).is_some()).then_some(3)
}

// ---------------------------------------------------------------- writing

pub(crate) fn tags(longs: &[(&str, u32)], strings: &[(String, String)], next: &mut usize) -> String {
    let mut s = String::new();
    for (name, v) in longs {
        s += &format!(r#"<objecttag id="{}" TagType="Long" Visible="no" Name="{name}" Value="{v}"/>"#, *next);
        *next += 1
    }
    for (name, v) in strings {
        let value = if v.is_empty() { String::new() } else { format!(r#" Value="{}""#, crate::files::escape(v)) };
        s += &format!(r#"<objecttag id="{}" TagType="String" Visible="no" Name="{name}"{value}/>"#, *next);
        *next += 1
    }
    s
}

/// Atomic number of element `e` (1 for anything unknown).
fn atomic_number(e: &str) -> usize {
    crate::model::element(e).map(|k| crate::elements::ELEMENTS[k].1).unwrap_or(1)
}

/// Hydrogens a cap atom carries (OH, SH, NH2, CH3).
fn cap_hydrogens(cap: &str) -> u8 {
    match cap {
        "O" | "S" => 1,
        "N" => 2,
        "C" => 3,
        _ => 0,
    }
}

/// `monomerAttachments` text ("R1 H,R2 OH,").
pub fn attachments_text(caps: &[(u8, String)]) -> String {
    let mut caps = caps.to_vec();
    caps.sort();
    caps.iter().map(|(r, c)| format!("R{r} {},", cap_label(c))).collect()
}

/// `monomerFormula` of a monomer as ChemDraw writes it: Hill order, each
/// attachment point Rn as the fluorine isotope 19+n (`C3H5(20F)(21F)NO`,
/// `20F(21F)HO2P`), an isotope in parentheses unless it comes first.
pub fn monomer_formula(m: &Monomer) -> Option<String> {
    let b = m.build().ok()?;
    let x = &b.doc;
    let v = x.valences();
    let caps: HashMap<usize, u8> = b.attach.iter().map(|&(r, c, _)| (c, r)).collect();
    let mut counts: BTreeMap<(String, u32), i64> = BTreeMap::new();
    let mut h: i64 = 0;
    for (i, a) in x.atoms.iter().enumerate() {
        if let Some(r) = caps.get(&i) {
            *counts.entry(("F".into(), 19 + *r as u32)).or_default() += 1;
            continue;
        }
        if a.e == "H" && a.isotope == 0 {
            h += 1;
            continue;
        }
        crate::model::element(&a.e)?;
        *counts.entry((a.e.clone(), a.isotope as u32)).or_default() += 1;
        h += x.hydrogens(i, v[i]).max(0) as i64;
    }
    if h > 0 {
        *counts.entry(("H".into(), 0)).or_default() += h;
    }
    let mut keys: Vec<(String, u32)> = counts.keys().cloned().collect();
    if counts.contains_key(&("C".into(), 0)) {
        let rank = |k: &(String, u32)| match (k.0.as_str(), k.1) {
            ("C", 0) => 0,
            ("H", 0) => 1,
            _ => 2,
        };
        keys.sort_by(|a, b| rank(a).cmp(&rank(b)).then(a.cmp(b)));
    }
    let mut out = String::new();
    for (n, k) in keys.iter().enumerate() {
        let c = counts[k];
        let count = if c > 1 { c.to_string() } else { String::new() };
        if k.1 == 0 {
            out += &format!("{}{count}", k.0)
        } else if n == 0 {
            out += &format!("{}{}{count}", k.1, k.0)
        } else {
            out += &format!("({}{}){count}", k.1, k.0)
        }
    }
    Some(out)
}

/// The small CDXML document of a cap (`monomerAttachmentStructure_Rn`):
/// the connection point and the cap atom.
pub(crate) fn cap_structure(r: u8, cap: &str) -> String {
    format!(
        r#"<?xml version="1.0" encoding="UTF-8" ?><CDXML BondLength="30"><page id="2"><fragment id="3"><n id="4" p="60 30" NodeType="ExternalConnectionPoint" ExternalConnectionType="Diamond" ExternalConnectionNum="{r}"/><n id="5" p="30 30" Element="{}"/><b id="6" B="4" E="5"/></fragment></page></CDXML>"#,
        atomic_number(cap)
    )
}

/// The inner `<fragment>` of a monomer node for monomer `m` (R19-1: also
/// an inline residue's): its structure centred on `at`, with a numbered
/// `ExternalConnectionPoint` per attachment point. Returns the fragment's
/// id, its children and the node id of each R point; the fragment id comes
/// first from `next`, then the atoms, the points and the bonds.
pub(crate) fn node_structure(m: &Monomer, at: V, pos: &dyn Fn(V) -> String, next: &mut usize) -> Option<(usize, String, HashMap<u8, usize>)> {
    let built = m.build().ok()?;
    let x = &built.doc;
    let caps: Vec<usize> = built.attach.iter().map(|a| a.1).collect();
    let body: Vec<usize> = (0..x.atoms.len()).filter(|i| !caps.contains(i)).collect();
    if body.is_empty() || body.len() > 400 {
        return None;
    }
    let c = body.iter().map(|&i| x.atoms[i].p).fold(V::ZERO, |s, p| s + p) / body.len() as f32;
    let shift = at - c;
    let frag = *next;
    *next += 1;
    let mut ids: HashMap<usize, usize> = HashMap::new();
    let mut inner = String::new();
    for &i in &body {
        ids.insert(i, *next);
        inner += &format!(r#"<n id="{}" p="{}" {}/>"#, *next, pos(x.atoms[i].p + shift), crate::files::atom_attributes(&x.atoms[i]));
        *next += 1
    }
    let mut point_ids: HashMap<u8, usize> = HashMap::new();
    let mut attach = built.attach.clone();
    attach.sort();
    for &(r, cap, _) in &attach {
        ids.insert(cap, *next);
        point_ids.insert(r, *next);
        inner += &format!(
            r#"<n id="{}" p="{}" NodeType="ExternalConnectionPoint" ExternalConnectionType="Diamond" ExternalConnectionNum="{r}"/>"#,
            *next,
            pos(x.atoms[cap].p + shift)
        );
        *next += 1
    }
    for (bi, b) in x.bonds.iter().enumerate() {
        if let (Some(&p), Some(&q)) = (ids.get(&b.0), ids.get(&b.1)) {
            inner += &format!(r#"<b id="{}" B="{p}" E="{q}" {}/>"#, *next, crate::files::bond_attributes(x, bi, b.2));
            *next += 1
        }
    }
    Some((frag, inner, point_ids))
}

/// The monomer node of unit `u`: its structure centred on the node with a
/// numbered connection point per attachment point, `ports` (R, bond id) in
/// R order as `ConnectionOrder` / `BondOrdering`, the label and the tags.
fn monomer_node(u: &Unit, id: usize, ports: &[(u8, usize)], annotated: bool, show_id: Option<bool>, pos: &dyn Fn(V) -> String, next: &mut usize) -> Option<String> {
    let m = u.m.as_ref()?;
    let (frag, inner, point_ids) = node_structure(m, u.p, pos, next)?;
    let ect = if m.polymer == PolymerType::Rna { "RNA" } else { "Peptide" };
    let residue = u.residue.map(|n| format!(r#" ResidueID="{n}""#)).unwrap_or_default();
    let (mut co, mut bo) = (String::new(), String::new());
    if ports.len() > 1 {
        let order: Vec<String> = ports.iter().map(|(r, _)| point_ids.get(r).map_or("0".into(), |p| p.to_string())).collect();
        co = format!(r#" ConnectionOrder="{}""#, order.join(" "));
        bo = format!(r#" BondOrdering="{}""#, ports.iter().map(|p| p.1.to_string()).collect::<Vec<_>>().join(" "));
    }
    // The residue's own Show Residue ID (R16-3), where ChemDraw keeps it
    // (fixture 41f).
    let shows = match show_id {
        Some(v) => format!(r#" ShowResidueID="{}""#, if v { "yes" } else { "no" }),
        None => String::new(),
    };
    let mut s = format!(r#"<n id="{id}" p="{}"{shows} NodeType="Monomer" ExternalConnectionType="{ect}"{residue}{bo}>"#, pos(u.p));
    s += &format!(r#"<fragment id="{frag}"{co}>{inner}</fragment>"#);
    // A one-letter code is left-justified, a longer name centred, as
    // ChemDraw writes them (fixtures 41f, 41g).
    let peptide_code = u.m.as_ref().is_some_and(|m| m.polymer == PolymerType::Peptide) && u.text.chars().count() == 1;
    let justify = if peptide_code { "Left" } else { "Center" };
    s += &format!(r#"<t p="{}" LabelJustification="{justify}" LabelAlignment="Center"><s font="3" size="10">{}</s></t>"#, pos(u.p), crate::files::escape(&u.text));
    let mut strings: Vec<(String, String)> = vec![
        ("monomerSymbol".into(), m.symbol.clone()),
        ("monomerName".into(), m.name.clone()),
        ("monomerNaturalAnalog".into(), m.natural.clone()),
        ("monomerAttachments".into(), attachments_text(&m.caps)),
        ("monomerFormula".into(), monomer_formula(m).unwrap_or_default()),
        ("monomerCreatedDate".into(), String::new()),
    ];
    for (r, cap) in &m.caps {
        strings.push((format!("monomerAttachmentStructure_R{r}"), cap_structure(*r, cap)));
    }
    s += &tags(
        &[("monomerPolymerType", crate::monomer_form::polymer_code(m.polymer)), ("monomerType", crate::monomer_form::role_code(m.role)), ("monomerInline", 0)],
        &strings,
        next,
    );
    // The shown number itself, as ChemDraw draws it above the residue.
    if let (Some(true), Some(n)) = (show_id, u.residue) {
        s += &crate::residue_display::residue_id_tag(n, u.p, pos, next);
    }
    // The residue number as an annotation too (ChemDraw's form), unless
    // the drawing's own annotation of the atom is written there
    // (`crate::annotate::cdxml_patch`, `biopoly::sync`).
    if let Some(n) = u.residue.filter(|_| !annotated) {
        s += &format!(r#"<annotation Keyword="Residue" Content="{n}"/>"#);
    }
    Some(s + "</n>")
}

/// A `Terminus` or `UnlinkedBranch` node.
fn end_node(e: &End, id: usize, pos: &dyn Fn(V) -> String, next: &mut usize) -> String {
    let (frag, atom, point, bond) = (*next, *next + 1, *next + 2, *next + 3);
    *next += 4;
    let kind = if e.terminus { "Terminus" } else { "UnlinkedBranch" };
    let label = crate::files::escape(&cap_label(&e.cap));
    let (pa, pp) = (pos(e.p), pos(e.p));
    format!(
        r#"<n id="{id}" p="{pa}" NodeType="Fragment" ExternalConnectionType="{kind}"><fragment id="{frag}"><n id="{atom}" p="{pa}" Element="{}" NumHydrogens="{}"/><n id="{point}" p="{pp}" NodeType="ExternalConnectionPoint" ExternalConnectionType="Diamond" ExternalConnectionNum="{}"/><b id="{bond}" B="{point}" E="{atom}"/></fragment><t p="{pa}" LabelJustification="Left"><s font="3" size="10" face="96">{label}</s></t></n>"#,
        atomic_number(&e.cap),
        cap_hydrogens(&e.cap),
        e.r
    )
}

/// The fragment of `group` in ChemDraw 23's monomer-node form, with
/// fragment id `frag` and fresh ids from `next`, and the (polymer type,
/// symbol) of each monomer node written; `None` when the group is not made
/// only of chains that resolve, or when the fragment would not read back
/// as the drawing's molecule (the caller then writes the text-label form).
pub fn chain_xml(d: &Doc, group: &[usize], frag: usize, next: &mut usize, pos: &dyn Fn(V) -> String) -> Option<(String, Vec<(PolymerType, String)>)> {
    if text_labels_forced() {
        return None;
    }
    // Chains of library residues; else (R17-1) with inline-SMILES residues,
    // drawn atoms first as one residue per piece and then (verify-18) cut
    // at the peptide bonds between them; each first with `Ac` / `NH2`
    // labels on inline residues as cap nodes (R22-1), then as their atoms.
    let start = *next;
    let library = plan(d, group);
    let inline = library.is_none();
    // R23-1 (X9d): a group with no residue label is tried only when it
    // reads as a chain of inline residues only (read once for the four ways).
    let labelled = group.iter().any(|&j| biopoly::is_residue(d, j));
    let bare = inline && !labelled && crate::inline_chain::inline_only(d, group);
    let ways = [(false, true), (false, false), (true, true), (true, false)];
    let tries = library.into_iter().chain(ways.into_iter().filter(|_| inline && (labelled || bare)).filter_map(|(split, caps)| crate::inline_chain::plan_with(d, group, split, caps, bare)));
    for plan in tries {
        let mut n = start;
        let Some(made) = write(d, group, &plan, frag, &mut n, pos) else { continue };
        let ok = if inline { crate::inline_chain::reads_back(d, group, &made) } else { reads_back(d, group, &made) };
        if !ok {
            continue;
        }
        *next = n;
        let symbols = plan.units.iter().filter_map(|u| u.m.as_ref().map(|m| (m.polymer, m.symbol.clone()))).collect();
        return Some((made, symbols));
    }
    *next = start;
    None
}

fn write(d: &Doc, group: &[usize], plan: &Plan, frag: usize, next: &mut usize, pos: &dyn Fn(V) -> String) -> Option<String> {
    // Node ids: a node that stands for a drawing atom has its id.
    let mut fresh = || {
        let v = *next;
        *next += 1;
        v
    };
    let unit_ids: Vec<usize> = plan.units.iter().map(|u| u.atom.map(|j| j + 2).unwrap_or_else(&mut fresh)).collect();
    let end_ids: Vec<usize> = plan.ends.iter().map(|e| e.atom.map(|j| j + 2).unwrap_or_else(&mut fresh)).collect();
    let link_ids: Vec<usize> = plan.links.iter().map(|_| fresh()).collect();
    let end_bond_ids: Vec<usize> = plan.ends.iter().map(|_| fresh()).collect();
    // Each unit's ports in R order.
    let mut ports: Vec<Vec<(u8, usize)>> = vec![vec![]; plan.units.len()];
    for (l, &id) in plan.links.iter().zip(&link_ids) {
        ports[l.a].push((l.ra, id));
        ports[l.b].push((l.rb, id));
    }
    for (e, &id) in plan.ends.iter().zip(&end_bond_ids) {
        ports[e.unit].push((e.r, id));
    }
    for p in &mut ports {
        p.sort();
    }
    let attrs = crate::biopoly::fragment_attrs(d, group);
    let attrs = strip_attr(&attrs, "SequenceType");
    let mut s = format!(r#"<fragment id="{frag}" SequenceType="Biopolymer"{attrs}>"#);
    // R19-1: generated document-monomer symbols, one per SMILES.
    let mut generated: HashMap<&str, String> = HashMap::new();
    for (k, u) in plan.units.iter().enumerate() {
        if let Some(smiles) = &u.smiles {
            let annotated = u.atom.is_some_and(|j| d.annotations_of(crate::annotate::Subject::Atom(j)).iter().any(|(k, _)| k == "Residue"));
            let symbol = crate::inline_node::document_form().then(|| generated.entry(smiles.as_str()).or_insert_with(|| crate::inline_node::generated_symbol(d, unit_ids[k])).clone());
            s += &crate::inline_node::node(smiles, symbol.as_deref(), unit_ids[k], &ports[k], u.residue, annotated, u.p, pos, next)?;
            continue;
        }
        if u.m.is_none() {
            let j = u.atom?;
            let text = format!(r#"<t p="{}"><s font="3" size="10">{}</s></t>"#, pos(u.p), crate::files::escape(&u.text));
            s += &crate::monomer_form::blob_node(d, j, &text, pos, next)?;
            continue;
        }
        let annotated = u.atom.is_some_and(|j| d.annotations_of(crate::annotate::Subject::Atom(j)).iter().any(|(k, _)| k == "Residue"));
        let show_id = u.atom.and_then(|j| crate::residue_display::own_id(d, j));
        s += &monomer_node(u, unit_ids[k], &ports[k], annotated, show_id, pos, next)?;
    }
    for (k, e) in plan.ends.iter().enumerate() {
        s += &end_node(e, end_ids[k], pos, next);
    }
    for (l, &id) in plan.links.iter().zip(&link_ids) {
        s += &format!(r#"<b id="{id}" B="{}" E="{}" Connectivity="{}"/>"#, unit_ids[l.a], unit_ids[l.b], l.conn);
    }
    for (k, e) in plan.ends.iter().enumerate() {
        s += &format!(r#"<b id="{}" B="{}" E="{}" Connectivity="Linear"/>"#, end_bond_ids[k], unit_ids[e.unit], end_ids[k]);
    }
    Some(s + "</fragment>")
}

/// `attrs` (` Name="value"` pairs) without attribute `name`.
fn strip_attr(attrs: &str, name: &str) -> String {
    let key = format!(" {name}=\"");
    let Some(at) = attrs.find(&key) else { return attrs.to_string() };
    let rest = &attrs[at + key.len()..];
    let Some(end) = rest.find('"') else { return attrs.to_string() };
    format!("{}{}", &attrs[..at], &rest[end + 1..])
}

/// Whether fragment `xml` reads back (as `crate::monomer_form` reads it) as
/// HELM that builds the molecule `group` of `d` expands to.
fn reads_back(d: &Doc, group: &[usize], xml: &str) -> bool {
    let Ok(doc) = roxmltree::Document::parse(xml) else { return false };
    let f = doc.root_element();
    if !crate::monomer_form::is_form(f) {
        return false;
    }
    let Ok((helm, _)) = crate::monomer_form::helm_of(f) else { return false };
    let Ok(mut h) = crate::helm::Helm::parse(&helm) else { return false };
    let blobs: Vec<String> = h.polymers.iter().filter(|p| p.kind == PolymerType::Blob).map(|p| p.id.clone()).collect();
    h.polymers.retain(|p| p.kind != PolymerType::Blob);
    h.connections.retain(|c| !blobs.contains(&c.from) && !blobs.contains(&c.to));
    if h.polymers.is_empty() {
        return false;
    }
    let Ok(built) = crate::helm_build::structure(&h.write(), crate::monomers::global()) else { return false };
    let keep: Vec<usize> = group.iter().copied().filter(|&j| !crate::blob::is_blob(d, j)).collect();
    let drawn = crate::labels::expanded(&d.subset(&keep));
    if built.analyze().formula() != drawn.analyze().formula() {
        return false;
    }
    // And the reader draws the same residues and termini again (a chain
    // drawn without its termini where the document shows them would gain
    // them: such a chain keeps the text-label form).
    let shell = Doc { display: d.display.clone(), monomers: d.monomers.clone(), ..Default::default() };
    let Ok((pasted, _)) = crate::residue_lib::paste(&helm, &shell) else { return false };
    let mut want: Vec<&str> = group.iter().map(|&j| d.atoms[j].e.as_str()).collect();
    let mut got: Vec<&str> = pasted.atoms.iter().map(|a| a.e.as_str()).collect();
    want.sort_unstable();
    got.sort_unstable();
    want == got && pasted.bonds.len() == d.bonds.iter().filter(|b| group.contains(&b.0) && group.contains(&b.1)).count()
}

/// (Polymer type, symbol) of each monomer node of fragment `xml` (a
/// chain kept from ChemDraw's file).
pub fn node_symbols(xml: &str) -> Vec<(PolymerType, String)> {
    let opts = roxmltree::ParsingOptions { allow_dtd: true, nodes_limit: 4_000_000 };
    let Ok(doc) = roxmltree::Document::parse_with_options(xml, opts) else { return vec![] };
    let mut out = vec![];
    for n in doc.descendants().filter(|n| crate::monomer_form::is_monomer_node(*n)) {
        let Some(s) = crate::monomer_form::tag(n, "monomerSymbol") else { continue };
        let kind = match crate::monomer_form::tag(n, "monomerPolymerType").map(str::trim) {
            Some("8") => PolymerType::Rna,
            Some("16") => PolymerType::Chem,
            Some("32") => PolymerType::Blob,
            _ => PolymerType::Peptide,
        };
        out.push((kind, s.trim().to_string()))
    }
    out
}

#[cfg(test)]
thread_local! {
    static TEXT_LABELS: std::cell::Cell<bool> = const { std::cell::Cell::new(false) };
}

#[cfg(test)]
fn text_labels_forced() -> bool {
    TEXT_LABELS.with(|t| t.get())
}

#[cfg(not(test))]
fn text_labels_forced() -> bool {
    false
}

/// Runs `f` with chains written in the text-label form, as Bondpaper wrote
/// them before R16-1 (and still writes a chain the monomer form cannot
/// hold): the tests of the text-label reader and of older files use it.
#[cfg(test)]
pub fn text_label_form<T>(f: impl FnOnce() -> T) -> T {
    let was = TEXT_LABELS.with(|t| t.replace(true));
    let out = f();
    TEXT_LABELS.with(|t| t.set(was));
    out
}
