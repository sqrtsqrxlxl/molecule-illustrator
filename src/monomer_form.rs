//! ChemDraw 23's own biopolymer form (R15-2).
//!
//! What ChemDraw 23 writes for a sequence made with its HELM toolbar or
//! Paste Special ▸ HELM (fixtures 41a–41h, 41b_user_monomer, 43 and 44 in
//! `tests/fixtures/chemdraw_authored`, saved by ChemDraw itself) is not the
//! residue-nickname form of its older Samples. Each HELM monomer is a node
//! of its own, `NodeType="Monomer"` with `ExternalConnectionType` Peptide,
//! RNA or (a BLOB) Residue; a nucleotide is three such nodes (sugar, base,
//! phosphate). The node holds:
//!
//! - an inner `<fragment>` with the monomer's structure, its attachment
//!   points as `ExternalConnectionPoint`s whose `ExternalConnectionNum` is
//!   the R number, in the node's `BondOrdering` order (`ConnectionOrder`);
//! - object tags with the monomer's definition: `monomerSymbol`,
//!   `monomerName`, `monomerNaturalAnalog`, `monomerPolymerType` (4
//!   peptide, 8 RNA, 32 BLOB), `monomerType` (1 undefined, 2 backbone, 4
//!   branch), `monomerAttachments` (the caps, `R1 H,R2 OH,`),
//!   `monomerAttachmentStructure_R<n>` (each cap as a small CDXML
//!   document), `monomerFormula` (R points as the isotopes ²⁰F, ²¹F …),
//!   `monomerCreatedDate` and `monomerInline`.
//!
//! Chain ends are `NodeType="Fragment"` nodes with
//! `ExternalConnectionType="Terminus"` (H, OH), free side-chain points
//! `UnlinkedBranch` nodes; a disulfide or lactam is a bond with
//! `Connectivity="Bridged"`, the closure of a ring `Cyclic`, and a second
//! link between the same two residues is a second bond (fixture 41c).
//!
//! [`read`] turns each such fragment into Bondpaper's residue chain: the
//! fragment is read as HELM ([`helm_of`]), monomers the editor's library
//! does not have are defined from their nodes ([`definitions`], carried by
//! the document as its monomers), the HELM is pasted as residues and the
//! residues, termini and BLOBs are put where ChemDraw drew their nodes.
//! The fragment's text is kept; while the chain is unchanged (same atoms,
//! bonds, display and place), [`kept_xml`] writes it back as it was, so an
//! unchanged ChemDraw document resaves without a difference.
use crate::model::Doc;
use crate::monomers::PolymerType;
use emath::{vec2, Vec2 as V};
use roxmltree::Node;
use serde::{Deserialize, Serialize};
use std::collections::HashMap;

type N<'a> = Node<'a, 'a>;

/// A fragment kept for writing back (in `resave::Source`).
#[derive(Clone, Debug, Default, PartialEq, Serialize, Deserialize)]
#[serde(default)]
pub struct Kept {
    /// [`sig`] of the chain's atoms right after reading.
    pub sig: u64,
    /// The fragment's text as read.
    pub xml: String,
    /// Position (file units) of the node the chain's first atom stands for.
    pub at: [f32; 2],
}

/// `monomerPolymerType` of a polymer type (PEPTIDE 4, RNA 8, BLOB 32 seen
/// in ChemDraw's files; CHEM 16 is the next bit and not yet seen).
pub fn polymer_code(p: PolymerType) -> u32 {
    match p {
        PolymerType::Peptide => 4,
        PolymerType::Rna => 8,
        PolymerType::Chem => 16,
        PolymerType::Blob => 32,
    }
}

fn polymer_of_code(c: u32) -> Option<PolymerType> {
    Some(match c {
        4 => PolymerType::Peptide,
        8 => PolymerType::Rna,
        16 => PolymerType::Chem,
        32 => PolymerType::Blob,
        _ => return None,
    })
}

/// `monomerType` of a role (1 undefined, 2 backbone, 4 branch).
pub fn role_code(r: crate::monomers::Role) -> u32 {
    match r {
        crate::monomers::Role::Backbone => 2,
        crate::monomers::Role::Branch => 4,
        crate::monomers::Role::Unspecified => 1,
    }
}

/// The value of object tag `name` directly on `n`.
pub fn tag<'a>(n: N<'a>, name: &str) -> Option<&'a str> {
    n.children().find(|c| c.has_tag_name("objecttag") && c.attribute("Name") == Some(name)).and_then(|c| c.attribute("Value"))
}

pub fn is_monomer_node(n: N) -> bool {
    n.has_tag_name("n") && n.attribute("NodeType") == Some("Monomer")
}

fn is_end_node(n: N) -> bool {
    n.has_tag_name("n") && n.attribute("NodeType") == Some("Fragment") && matches!(n.attribute("ExternalConnectionType"), Some("Terminus" | "UnlinkedBranch"))
}

/// A fragment in ChemDraw's monomer form: monomer nodes, and the terminus
/// and unlinked-branch nodes of their ends, nothing else at its top level.
pub fn is_form(f: N) -> bool {
    if !f.has_tag_name("fragment") || f.ancestors().skip(1).any(|a| a.has_tag_name("n")) {
        return false;
    }
    let mut nodes = f.children().filter(|c| c.has_tag_name("n")).peekable();
    nodes.peek().is_some() && f.children().any(is_monomer_node) && nodes.all(|n| is_monomer_node(n) || is_end_node(n))
}

/// The fragments of `root` in ChemDraw's monomer form.
pub fn fragments<'a>(root: N<'a>) -> Vec<roxmltree::NodeId> {
    root.descendants().filter(|n| is_form(*n)).map(|n| n.id()).take(10_000).collect()
}

/// Whether `n` is inside (or is) one of `frags`.
pub fn inside(n: N, frags: &[roxmltree::NodeId]) -> bool {
    !frags.is_empty() && n.ancestors().any(|a| frags.contains(&a.id()))
}

// ---------------------------------------------------------------- reading

/// One monomer node.
#[derive(Clone, Debug)]
struct Unit<'a> {
    id: &'a str,
    symbol: String,
    kind: PolymerType,
    branch: bool,
    p: V,
    residue: Option<i64>,
    /// (bond id, R number) of each attachment point that has a bond.
    ports: Vec<(&'a str, u8)>,
}

fn point(s: &str) -> Option<V> {
    let v: Vec<f32> = s.split_whitespace().filter_map(|x| x.parse().ok()).collect();
    match v[..] {
        [x, y, ..] if x.is_finite() && y.is_finite() => Some(vec2(x, y)),
        _ => None,
    }
}

fn kind_of(n: N) -> Option<PolymerType> {
    if let Some(k) = tag(n, "monomerPolymerType").and_then(|v| v.trim().parse().ok()).and_then(polymer_of_code) {
        return Some(k);
    }
    match n.attribute("ExternalConnectionType") {
        Some("Peptide") => Some(PolymerType::Peptide),
        Some("RNA" | "DNA" | "Nucleotide") => Some(PolymerType::Rna),
        Some("Residue") => Some(PolymerType::Blob),
        _ => None,
    }
}

/// The node's label text.
pub(crate) fn label_text(n: N) -> String {
    n.children().filter(|c| c.has_tag_name("t")).flat_map(|t| t.descendants()).filter(|x| x.is_text()).map(|x| x.text().unwrap_or("")).collect::<String>()
}

fn inner(n: N) -> Option<N> {
    n.children().find(|c| c.has_tag_name("fragment"))
}

/// The attachment points of an inner fragment: (point id, R number).
fn points<'a>(f: N<'a>) -> Vec<(&'a str, u8)> {
    let mut out = vec![];
    for (k, c) in f.children().filter(|c| c.has_tag_name("n") && c.attribute("NodeType") == Some("ExternalConnectionPoint")).enumerate() {
        let r = c.attribute("ExternalConnectionNum").and_then(|v| v.trim().parse::<u8>().ok()).filter(|r| (1..=32).contains(r)).unwrap_or(k as u8 + 1);
        if let Some(id) = c.attribute("id") {
            out.push((id, r))
        }
    }
    out
}

/// The bonds of fragment `f` that touch node `id`, in file order.
fn bonds_of<'a>(f: N<'a>, id: &str) -> Vec<&'a str> {
    f.children()
        .filter(|b| b.has_tag_name("b") && (b.attribute("B") == Some(id) || b.attribute("E") == Some(id)))
        .filter_map(|b| b.attribute("id"))
        .collect()
}

fn unit<'a>(f: N<'a>, n: N<'a>) -> Option<Unit<'a>> {
    let id = n.attribute("id")?;
    let kind = kind_of(n)?;
    // An inline residue's SMILES (R19-1: from its inner fragment when that
    // holds another structure, or from the private tag of the
    // document-monomer form).
    let symbol = match crate::inline_node::read_symbol(n) {
        Some(s) => s,
        None => tag(n, "monomerSymbol").map(str::to_string).filter(|s| !s.trim().is_empty()).unwrap_or_else(|| label_text(n)),
    };
    if symbol.trim().is_empty() || symbol.len() > 400 {
        return None;
    }
    let branch = tag(n, "monomerType").map(str::trim) == Some("4");
    let p = point(n.attribute("p")?)?;
    let residue = n.attribute("ResidueID").and_then(|v| v.trim().parse().ok());
    let pts = inner(n).map(points).unwrap_or_default();
    let mut ports = vec![];
    let ordering: Vec<&str> = n.attribute("BondOrdering").map(|v| v.split_whitespace().collect()).unwrap_or_default();
    let order: Vec<&str> = inner(n).and_then(|f| f.attribute("ConnectionOrder")).map(|v| v.split_whitespace().collect()).unwrap_or_default();
    let touching = bonds_of(f, id);
    if !ordering.is_empty() && ordering.len() == order.len() {
        for (b, pt) in ordering.iter().zip(&order) {
            if *b == "0" {
                continue;
            }
            let r = pts.iter().find(|x| x.0 == *pt).map(|x| x.1)?;
            ports.push((*b, r))
        }
    } else {
        // No ordering: the points by R number, to the bonds in file order.
        let mut rs: Vec<u8> = pts.iter().map(|x| x.1).collect();
        rs.sort_unstable();
        // An inline-SMILES node has no structure inside (fixture 41h): its
        // points are its SMILES's `[*:n]`, and its `BondOrdering` lists its
        // bonds in that order (R17-1).
        let inline = rs.is_empty() && inner(n).is_none() && symbol.contains("[*:");
        if inline {
            rs = crate::inline_chain::marks(&symbol);
        }
        if rs.is_empty() {
            rs = (1..=touching.len().min(32) as u8).collect();
        }
        let listed: Vec<&str> = ordering.iter().copied().filter(|b| *b != "0").collect();
        let bonds: &[&str] = if inline && listed.len() == touching.len() && listed.iter().all(|b| touching.contains(b)) { &listed } else { &touching };
        for (b, r) in bonds.iter().zip(rs) {
            ports.push((*b, r))
        }
    }
    // Every bond of the node needs its point.
    if touching.iter().any(|b| !ports.iter().any(|p| p.0 == *b)) {
        return None;
    }
    Some(Unit { id, symbol, kind, branch, p, residue, ports })
}

/// A HELM monomer token: one letter bare, else in brackets.
fn token(s: &str) -> String {
    let s = s.trim();
    if s.chars().count() == 1 && s.chars().all(|c| c.is_ascii_alphabetic()) {
        s.to_string()
    } else {
        format!("[{s}]")
    }
}

/// Where each HELM polymer of a fragment was drawn.
#[derive(Clone, Debug, Default)]
pub struct Layout {
    /// Per non-BLOB polymer in HELM order: the position (file units) of
    /// each residue Bondpaper draws (peptide monomers without end caps,
    /// the sugar of each nucleotide), then of the N/5' and C/3' end.
    pub chains: Vec<(Vec<V>, Option<V>, Option<V>)>,
    /// BLOB positions in HELM order.
    pub blobs: Vec<V>,
    /// Position of the first unit read.
    pub first: Option<V>,
}

/// The HELM of a fragment in ChemDraw's monomer form, with where its
/// residues were drawn. Unknown monomers without a structure are `?`.
pub fn helm_of(f: N) -> crate::files::Result<(String, Layout)> {
    let lib = crate::monomers::global();
    let units: Vec<Unit> = f.children().filter(|n| is_monomer_node(*n)).map(|n| unit(f, n).ok_or("A monomer of this sequence cannot be read")).collect::<Result<_, _>>()?;
    if units.is_empty() || units.len() > crate::helm_build::MAX_MONOMERS {
        return Err("No monomers to read".into());
    }
    let index: HashMap<&str, usize> = units.iter().enumerate().map(|(k, u)| (u.id, k)).collect();
    // End nodes by the bond that joins them.
    let ends: HashMap<&str, (&str, V)> = f
        .children()
        .filter(|n| is_end_node(*n) && n.attribute("ExternalConnectionType") == Some("Terminus"))
        .filter_map(|n| Some((n.attribute("id")?, point(n.attribute("p")?)?)))
        .flat_map(|(id, p)| bonds_of(f, id).into_iter().map(move |b| (b, (id, p))))
        .collect();
    // Links between monomers: (unit, R, unit, R), one per bond.
    let mut links: Vec<(usize, u8, usize, u8)> = vec![];
    for b in f.children().filter(|b| b.has_tag_name("b")) {
        let (Some(id), Some(x), Some(y)) = (b.attribute("id"), b.attribute("B"), b.attribute("E")) else { continue };
        let (Some(&ux), Some(&uy)) = (index.get(x), index.get(y)) else { continue };
        let r = |u: usize| units[u].ports.iter().find(|p| p.0 == id).map(|p| p.1);
        let (Some(rx), Some(ry)) = (r(ux), r(uy)) else { return Err("A link of this sequence has no attachment point".into()) };
        links.push((ux, rx, uy, ry));
    }
    let end_at = |u: usize, r: u8| -> Option<V> { units[u].ports.iter().find(|p| p.1 == r).and_then(|p| ends.get(p.0)).map(|e| e.1) };
    // Backbone and branch links.
    let link_at = |u: usize, r: u8| -> Option<(usize, usize, u8)> {
        links.iter().enumerate().find_map(|(k, &(a, ra, b, rb))| {
            if a == u && ra == r {
                Some((k, b, rb))
            } else if b == u && rb == r {
                Some((k, a, ra))
            } else {
                None
            }
        })
    };
    let mut used = vec![false; links.len()];
    let mut done = vec![false; units.len()];
    // Polymers: (kind, HELM text, HELM position → unit).
    let mut polymers: Vec<(PolymerType, String, Vec<usize>)> = vec![];
    let mut layout = Layout { first: units.first().map(|u| u.p), ..Default::default() };
    let is_chain_kind = |k: PolymerType| matches!(k, PolymerType::Peptide | PolymerType::Rna);
    loop {
        // The next chain starts at a backbone monomer whose R1 is free (or a
        // terminus), else (a ring) at the lowest residue number.
        let free = |u: usize| link_at(u, 1).is_none_or(|(_, v, _)| units[v].kind != units[u].kind || units[v].branch);
        let start = (0..units.len())
            .filter(|&u| !done[u] && is_chain_kind(units[u].kind) && !units[u].branch)
            .min_by_key(|&u| (!free(u), units[u].residue.unwrap_or(i64::MAX), u));
        let Some(start) = start else { break };
        let kind = units[start].kind;
        let mut walk = vec![start];
        done[start] = true;
        let mut cur = start;
        while let Some((k, next, rn)) = link_at(cur, 2) {
            if rn != 1 || units[next].kind != kind || units[next].branch {
                break;
            }
            used[k] = true;
            if done[next] {
                break;
            }
            done[next] = true;
            walk.push(next);
            cur = next;
        }
        if walk.len() > 1 && link_at(walk[0], 1).is_some_and(|(_, v, r)| v == *walk.last().unwrap() && r == 2) {
            // A ring closure is a connection, as in HELM.
            if let Some((k, ..)) = link_at(walk[0], 1) {
                used[k] = false
            }
        }
        let mut text = String::new();
        let mut pos: Vec<usize> = vec![];
        let mut anchors: Vec<V> = vec![];
        let (mut first_end, mut last_end) = (end_at(walk[0], 1), end_at(*walk.last().unwrap(), 2));
        if kind == PolymerType::Rna {
            // Sugar(base)phosphate units.
            let mut open_unit = false;
            let mut has_phosphate = false;
            for &u in &walk {
                let base = link_at(u, 3).filter(|(_, v, _)| units[*v].branch && units[*v].kind == PolymerType::Rna);
                if let Some((k, b, _)) = base {
                    used[k] = true;
                    done[b] = true;
                    if !text.is_empty() {
                        text.push('.')
                    }
                    text += &format!("{}({})", token(&units[u].symbol), token(&units[b].symbol));
                    pos.push(u);
                    pos.push(b);
                    anchors.push(units[u].p);
                    open_unit = true;
                    has_phosphate = false;
                } else if open_unit && !has_phosphate {
                    text += &token(&units[u].symbol);
                    pos.push(u);
                    has_phosphate = true;
                } else {
                    if !text.is_empty() {
                        text.push('.')
                    }
                    text += &token(&units[u].symbol);
                    pos.push(u);
                    open_unit = false;
                    anchors.push(units[u].p);
                }
            }
        } else {
            let caps = |u: usize| matches!(units[u].symbol.as_str(), "ac" | "am");
            for (k, &u) in walk.iter().enumerate() {
                if k > 0 {
                    text.push('.')
                }
                text += &token(&units[u].symbol);
                pos.push(u);
                // End caps are drawn as the chain's termini.
                let end = (k == 0 && units[u].symbol == "ac") || (k + 1 == walk.len() && k > 0 && units[u].symbol == "am");
                if end && caps(u) {
                    if k == 0 {
                        first_end = Some(units[u].p)
                    } else {
                        last_end = Some(units[u].p)
                    }
                } else {
                    anchors.push(units[u].p)
                }
            }
        }
        layout.chains.push((anchors, first_end, last_end));
        polymers.push((kind, text, pos));
    }
    // Monomers outside any chain: BLOBs and CHEM monomers, each a polymer.
    for u in 0..units.len() {
        if done[u] {
            continue;
        }
        done[u] = true;
        let text = match units[u].kind {
            PolymerType::Blob => {
                layout.blobs.push(units[u].p);
                units[u].symbol.trim().to_string()
            }
            PolymerType::Chem => token(&units[u].symbol),
            _ => return Err("A base or branch of this sequence is not on a sugar".into()),
        };
        polymers.push((units[u].kind, text, vec![u]));
    }
    // Names in HELM order.
    let mut count: HashMap<&str, usize> = HashMap::new();
    let names: Vec<String> = polymers
        .iter()
        .map(|(k, ..)| {
            let c = count.entry(k.name()).or_default();
            *c += 1;
            format!("{}{c}", k.name())
        })
        .collect();
    let place = |u: usize| -> Option<(usize, usize)> { polymers.iter().enumerate().find_map(|(p, x)| x.2.iter().position(|&v| v == u).map(|i| (p, i + 1))) };
    let mut connections = vec![];
    for (k, &(a, ra, b, rb)) in links.iter().enumerate() {
        if used[k] {
            continue;
        }
        let (Some((pa, ia)), Some((pb, ib))) = (place(a), place(b)) else { continue };
        let side = |p: usize, i: usize, r: u8| if polymers[p].0 == PolymerType::Blob { "?:?".to_string() } else { format!("{i}:R{r}") };
        connections.push(format!("{},{},{}-{}", names[pa], names[pb], side(pa, ia, ra), side(pb, ib, rb)));
    }
    // A monomer with no structure here or in the library cannot be read.
    let mut list = vec![];
    for (k, (kind, text, pos)) in polymers.iter().enumerate() {
        if *kind != PolymerType::Blob {
            for &u in pos {
                let s = units[u].symbol.trim();
                if lib.find(units[u].kind, s).is_none() && !s.contains("[*:") {
                    return Err(format!("The monomer {s} has no structure"));
                }
            }
        }
        list.push(format!("{}{{{text}}}", names[k]));
    }
    // A cyclic chain is read with the ring closure as written.
    Ok((format!("{}${}$$$V2.0", list.join("|"), connections.join("|")), layout))
}

/// Library entries for the monomers of fragment `f` the editor's library
/// does not have, read from their nodes (inner structure, caps, name).
pub fn definitions(f: N) -> Vec<crate::monomer_libs::Entry> {
    let lib = crate::monomers::global();
    let mut out: Vec<crate::monomer_libs::Entry> = vec![];
    for n in f.children().filter(|n| is_monomer_node(*n)) {
        let Some(e) = definition(n) else { continue };
        let kind = e.kind().unwrap_or(PolymerType::Peptide);
        if lib.find(kind, &e.symbol).is_some() || out.iter().any(|x| x.symbol == e.symbol && x.polymer == e.polymer) {
            continue;
        }
        out.push(e)
    }
    out
}

/// The definition a monomer node carries (`None` without a structure, for
/// a BLOB, or when it cannot be read as a monomer).
pub fn definition(n: N) -> Option<crate::monomer_libs::Entry> {
    let kind = kind_of(n)?;
    if kind == PolymerType::Blob {
        return None;
    }
    let symbol = tag(n, "monomerSymbol")?.trim().to_string();
    // An inline residue's structure is no document monomer (R19-1).
    if crate::inline_node::declared(n).is_some() {
        return None;
    }
    let f = inner(n)?;
    let text = &f.document().input_text()[f.range()];
    if text.len() > 200_000 {
        return None;
    }
    let d = Doc::parse(&format!("<CDXML><page>{text}</page></CDXML>"), "cdxml").ok()?;
    let pts = points(f);
    let stars: Vec<usize> = (0..d.atoms.len()).filter(|&i| d.atoms[i].e == "*").collect();
    if stars.len() != pts.len() || stars.is_empty() || d.atoms.len() > 400 {
        return None;
    }
    let mut d = d;
    // Each point's cap: `monomerAttachments` ("R1 H,R2 OH,"), else OH on a
    // carbonyl carbon and H elsewhere.
    let mut caps: Vec<(u8, String, usize)> = vec![];
    for (&i, &(_, r)) in stars.iter().zip(&pts) {
        let nb: Vec<usize> = d.bonds.iter().filter(|b| b.0 == i || b.1 == i).map(|b| b.0 + b.1 - i).collect();
        let [a] = nb[..] else { return None };
        if stars.contains(&a) || caps.iter().any(|c| c.0 == r) {
            return None;
        }
        let carbonyl = d.atoms[a].e == "C" && d.bonds.iter().any(|b| (b.0 == a || b.1 == a) && b.2 == 2 && d.atoms[b.0 + b.1 - a].e == "O");
        caps.push((r, if carbonyl { "O".into() } else { "H".into() }, i));
    }
    if let Some(list) = tag(n, "monomerAttachments") {
        for item in list.split(',').map(str::trim).filter(|s| !s.is_empty()) {
            let mut it = item.split_whitespace();
            let (Some(r), Some(cap)) = (it.next(), it.next()) else { continue };
            let Some(r) = r.strip_prefix('R').and_then(|x| x.parse::<u8>().ok()) else { continue };
            let cap = match cap {
                "OH" => "O",
                "SH" => "S",
                "NH2" => "N",
                "CH3" => "C",
                x => x,
            };
            crate::model::element(cap)?;
            if let Some(c) = caps.iter_mut().find(|c| c.0 == r) {
                c.1 = cap.to_string()
            }
        }
    }
    // The caps in place of the points (a point's wedge stays: it gives the
    // attachment atom's configuration), written with `@`/`@@`.
    for (r, cap, i) in &caps {
        let a = &mut d.atoms[*i];
        a.relabel(cap);
        a.e = cap.clone();
        a.map = *r as u16;
        a.q = 0;
        a.fixed_h = None;
        a.isotope = 0;
    }
    let smiles = crate::monomer_manager::stereo_smiles(&crate::labels::expanded(&d)).ok()?;
    let caps: Vec<(u8, String)> = caps.into_iter().map(|(r, c, _)| (r, c)).collect();
    let role = match tag(n, "monomerType").map(str::trim) {
        Some("4") => crate::monomers::Role::Branch,
        Some("1") => crate::monomers::Role::Unspecified,
        _ => crate::monomers::Role::Backbone,
    };
    let natural = tag(n, "monomerNaturalAnalog").map(str::trim).filter(|s| s.chars().count() == 1 && s.chars().all(|c| c.is_ascii_alphabetic())).unwrap_or("X");
    let draft = crate::monomer_manager::Draft {
        symbol: symbol.clone(),
        name: tag(n, "monomerName").map(str::trim).filter(|s| !s.is_empty()).unwrap_or(&symbol).to_string(),
        natural: natural.to_string(),
        polymer: kind,
        role,
        smiles,
        caps,
        ..Default::default()
    };
    let mut e = draft.entry(None, 0).ok()?;
    e.id = serde_json::Value::Null;
    e.created = tag(n, "monomerCreatedDate").unwrap_or("").to_string();
    Some(e)
}

/// The nodes of fragment `f` as labelled atoms joined by single bonds (a
/// sequence that cannot be read as HELM: a monomer without a structure).
fn plain(f: N, scale: f32) -> Doc {
    let mut d = Doc::default();
    let mut ids: HashMap<&str, usize> = HashMap::new();
    for n in f.children().filter(|n| n.has_tag_name("n")).take(10_000) {
        let (Some(id), Some(p)) = (n.attribute("id"), n.attribute("p").and_then(point)) else { continue };
        let text = if is_monomer_node(n) { tag(n, "monomerSymbol").map(str::to_string).unwrap_or_else(|| label_text(n)) } else { label_text(n) };
        let text = if text.trim().is_empty() { "*".to_string() } else { text.trim().chars().take(64).collect() };
        ids.insert(id, d.add(p * scale, &text));
    }
    for b in f.children().filter(|b| b.has_tag_name("b")) {
        let (Some(x), Some(y)) = (b.attribute("B").and_then(|v| ids.get(v)), b.attribute("E").and_then(|v| ids.get(v))) else { continue };
        if x != y && d.find(*x, *y).is_none() {
            d.link(*x, *y, 1)
        }
    }
    d
}

/// Adds `add` to `d` with its bond settings; returns the first new index.
fn merge(d: &mut Doc, add: &Doc) -> usize {
    let offset = d.atoms.len();
    d.atoms.extend(add.atoms.iter().cloned());
    for (k, b) in add.bonds.iter().enumerate() {
        d.link(b.0 + offset, b.1 + offset, b.2);
        if let Some(n) = d.find(b.0 + offset, b.1 + offset) {
            *d.meta_mut(n) = add.meta(k)
        }
    }
    offset
}

/// Puts the residues, termini and BLOBs of `add` where ChemDraw drew them
/// (true when every atom found its node).
fn place(add: &mut Doc, layout: &Layout, scale: f32) -> bool {
    let chains = crate::biopoly::chains(add);
    let mut placed = vec![false; add.atoms.len()];
    if chains.len() == layout.chains.len() {
        for (c, (anchors, first, last)) in chains.iter().zip(&layout.chains) {
            if c.residues.len() != anchors.len() {
                continue;
            }
            for (&i, &p) in c.residues.iter().zip(anchors) {
                add.atoms[i].p = p * scale;
                placed[i] = true
            }
            if let (Some(t), Some(p)) = (c.n_term, first) {
                add.atoms[t].p = *p * scale;
                placed[t] = true
            }
            if let (Some(t), Some(p)) = (c.c_term, last) {
                add.atoms[t].p = *p * scale;
                placed[t] = true
            }
        }
    }
    let blobs = crate::blob::blobs(add);
    if blobs.len() == layout.blobs.len() {
        for (&i, &p) in blobs.iter().zip(&layout.blobs) {
            add.atoms[i].p = p * scale;
            placed[i] = true
        }
    }
    let all = placed.iter().all(|x| *x);
    if !all {
        // Whatever could not be matched keeps the pasted layout, moved so
        // the drawing starts where ChemDraw's did.
        if let (Some(first), Some(k)) = (layout.first, (0..add.atoms.len()).find(|&i| !placed[i])) {
            let shift = first * scale - add.atoms[k].p;
            for (i, a) in add.atoms.iter_mut().enumerate() {
                if !placed[i] {
                    a.p += shift
                }
            }
        }
    }
    all
}

/// Fingerprint of a chain's atoms and bonds (with the document's sequence
/// display): any edit, move or display change makes it differ.
pub fn sig(d: &Doc, atoms: &[usize]) -> u64 {
    let mut a = atoms.to_vec();
    a.sort_unstable();
    a.dedup();
    let rank: HashMap<usize, usize> = a.iter().enumerate().map(|(k, &i)| (i, k)).collect();
    let at: Vec<(String, Option<String>)> =
        a.iter().filter_map(|&i| Some((serde_json::to_string(d.atoms.get(i)?).ok()?, crate::residue_lib::shown(d, i)))).collect();
    let bonds: Vec<(usize, usize, u8, String)> = d
        .bonds
        .iter()
        .enumerate()
        .filter_map(|(k, b)| Some((*rank.get(&b.0)?, *rank.get(&b.1)?, b.2, serde_json::to_string(&d.meta(k)).unwrap_or_default())))
        .collect();
    let display = serde_json::to_string(&d.display.bio).unwrap_or_default();
    crate::resave::geo_hash(&(at, bonds, display))
}

/// Reads every ChemDraw monomer-form fragment of `root` (ids `frags`) into
/// `d` as residue chains, and keeps each fragment's text for writing back.
/// Returns the number of fragments that could not be read.
pub fn read(root: N, d: &mut Doc, frags: &[roxmltree::NodeId], scale: f32) -> usize {
    let doc = root.document();
    let mut failed = 0;
    // The amino-acid style the nodes show (R16-1): set before any chain is
    // pasted, so every chain is drawn, and fingerprinted, alike. The style
    // is each node's own (R16-3, fixtures 41f/41g): the document's default
    // is the one most nodes show, and the others are read per residue
    // below.
    let (one, three) = frags.iter().filter_map(|&id| doc.get_node(id)).map(style_counts).fold((0, 0), |a, b| (a.0 + b.0, a.1 + b.1));
    if one > three {
        d.display.bio.one_letter = true
    }
    // Bondpaper's own files (its root markers) carry their document
    // monomers on the nodes since R16-1: one whose symbol this session
    // already gives another structure is renamed, as the root attribute's
    // were (`monomer_libs::rename_conflicts`); ChemDraw's files keep the
    // library's monomer, as before.
    let own = crate::clean_attrs::ROOT_MARKERS.iter().any(|m| root.attribute(*m).is_some());
    let mut renames: Vec<(String, String)> = vec![];
    let before = d.atoms.len();
    let bio = d.display.bio.clone();
    for &id in frags {
        let Some(f) = doc.get_node(id) else { continue };
        // Monomers this machine lacks, from the nodes (carried from now on).
        let defs = if own { own_definitions(f) } else { definitions(f) };
        if !defs.is_empty() {
            let mut fresh: Vec<crate::monomer_libs::Entry> = defs
                .into_iter()
                .filter(|e| !d.monomers.iter().any(|m| m.symbol == e.symbol && m.polymer == e.polymer))
                .filter(|e| !renames.iter().any(|(old, _)| crate::monomer_libs::entry_label(e).as_deref() == Some(old.as_str())))
                .collect();
            if own {
                renames.extend(crate::monomer_libs::rename_conflicts(&mut fresh));
            }
            crate::monomer_libs::register(&fresh);
            d.monomers.append(&mut fresh);
        }
        // As residues; else (a monomer without a structure anywhere) each
        // node as a labelled atom, as before.
        let converted = helm_of(f).and_then(|(helm, layout)| Ok((crate::residue_lib::paste(&helm, d)?.0, layout)));
        let mut placed = false;
        let mut add = match converted {
            Ok((mut add, layout)) => {
                placed = place(&mut add, &layout, scale);
                add
            }
            Err(_) => {
                failed += 1;
                plain(f, scale)
            }
        };
        if add.atoms.is_empty() {
            continue;
        }
        add.atoms.truncate(100_000);
        crate::monomer_libs::relabel(&mut add, &renames);
        let first = merge(d, &add);
        let atoms: Vec<usize> = (first..d.atoms.len()).collect();
        // The sequence's own display settings, on its fragment.
        let residues: Vec<usize> = atoms.iter().copied().filter(|&i| crate::biopoly::is_residue(d, i)).collect();
        crate::bio_display::read_fragment(f, d, &bio, &residues);
        // Each residue's own style and residue ID, from its node (R16-3).
        if placed {
            crate::residue_display::read_monomer_nodes(f, d, &residues, scale);
        }
        // Numbers the sequence's own settings show (Show Block Number,
        // Show Residue ID on the fragment) are drawn before the chain is
        // fingerprinted (R16-3 fuzz: they were drawn only after an edit).
        if residues.iter().any(|&i| d.atoms[i].extra.bio.as_ref().is_some_and(|x| x.display.is_some())) {
            crate::biopoly::sync(d)
        }
        if !keepable(f) {
            continue;
        }
        let text = crate::fidelity::portable_text(&doc.input_text()[f.range()], &crate::captions::palette(root));
        // (The reader calls this last, right before `resave::seal`, so
        // the chain is as the writer will see it.)
        let p = d.atoms[first].p / scale.max(1e-6);
        let h = sig(d, &atoms);
        if let Some(s) = d.source.as_mut() {
            if s.monomer_forms.len() < 1000 {
                s.monomer_forms.push(Kept { sig: h, xml: text, at: [p.x, p.y] })
            }
        }
    }
    // Linear Peptide and line breaks from where the residues sit, as for
    // the text-label form (`bio_forms::read`).
    if d.atoms.len() > before {
        crate::bio_forms::infer_layout(d)
    }
    failed
}

/// The definitions on the monomer nodes of fragment `f` of a Bondpaper
/// file: each one the library lacks or has with another structure.
fn own_definitions(f: N) -> Vec<crate::monomer_libs::Entry> {
    let lib = crate::monomers::global();
    let mut out: Vec<crate::monomer_libs::Entry> = vec![];
    for n in f.children().filter(|n| is_monomer_node(*n)) {
        let Some(e) = definition(n) else { continue };
        let kind = e.kind().unwrap_or(PolymerType::Peptide);
        if lib.find(kind, &e.symbol).is_some_and(|m| e.same_chemistry(m)) || out.iter().any(|x| x.symbol == e.symbol && x.polymer == e.polymer) {
            continue;
        }
        out.push(e)
    }
    out
}

/// How many peptide residue nodes of fragment `f` show the one-letter
/// style and how many the three-letter one: a node's text of one letter is
/// the first, a text other than the monomer's symbol (`Ala` for `A`,
/// fixture 41f) the second; a symbol shown as itself (`Aib`) and the caps
/// count for neither. Bondpaper writes the shown code
/// (`crate::monomer_write`) and ChemDraw the symbol.
fn style_counts(f: N) -> (usize, usize) {
    let (mut one, mut three) = (0, 0);
    for n in f.children().filter(|n| is_monomer_node(*n) && n.attribute("ExternalConnectionType") == Some("Peptide")) {
        let symbol = tag(n, "monomerSymbol").unwrap_or("").trim();
        if matches!(symbol, "ac" | "am") {
            continue;
        }
        let text = label_text(n);
        let text = text.trim();
        if text.chars().count() == 1 {
            one += 1
        } else if text != symbol {
            three += 1
        }
    }
    (one, three)
}

/// Whether a fragment's text can be written back into another file as it
/// is: its label fonts are Arial (id 3), which means the same in every file
/// Bondpaper writes (colours are kept by value and indexed again).
fn keepable(f: N) -> bool {
    f.descendants().filter(|n| n.is_element()).all(|n| {
        n.attributes().all(|a| match a.name() {
            "font" => a.value() == "3",
            "LabelFont" | "CaptionFont" => false,
            _ => true,
        })
    })
}

/// The kept text of the ChemDraw fragment `group` was read from, when the
/// chain is unchanged and still drawn where it was: renumbered with the
/// fragment id `frag` and fresh ids from `next`. `pos` is the writer's
/// file position of a point.
pub fn kept_xml(d: &Doc, group: &[usize], frag: usize, next: &mut usize, pos: &dyn Fn(V) -> String) -> Option<String> {
    let s = d.source.as_ref()?;
    if s.monomer_forms.is_empty() {
        return None;
    }
    let h = sig(d, group);
    let k = s.monomer_forms.iter().find(|k| k.sig == h)?;
    let first = *group.iter().min()?;
    let at = point(&pos(d.atoms[first].p))?;
    if (at - vec2(k.at[0], k.at[1])).length() > 0.05 {
        return None;
    }
    renumber(&k.xml, frag, next)
}

/// `xml` (one fragment) with the fragment's id `frag` and fresh ids from
/// `next` for everything inside; id references follow.
fn renumber(xml: &str, frag: usize, next: &mut usize) -> Option<String> {
    let opts = roxmltree::ParsingOptions { allow_dtd: true, nodes_limit: 4_000_000 };
    let doc = roxmltree::Document::parse_with_options(xml, opts).ok()?;
    let root = doc.root_element();
    let mut ids: HashMap<&str, String> = HashMap::new();
    for n in root.descendants().filter(|n| n.is_element()) {
        if let Some(id) = n.attribute("id") {
            if n == root {
                ids.insert(id, frag.to_string());
            } else if !ids.contains_key(id) {
                ids.insert(id, next.to_string());
                *next += 1
            }
        }
    }
    // A reference to no object here still refers to nothing (a fresh id),
    // never to an object that got its number.
    for n in root.descendants().filter(|n| n.is_element()) {
        for a in n.attributes().filter(|a| a.name() == "B" || a.name() == "E" || REFS.contains(&a.name())) {
            for x in a.value().split_whitespace().filter(|x| *x != "0") {
                if !ids.contains_key(x) {
                    ids.insert(x, next.to_string());
                    *next += 1
                }
            }
        }
    }
    fn write(n: N, ids: &HashMap<&str, String>, out: &mut String, depth: usize) {
        if n.is_text() {
            *out += &crate::files::escape(n.text().unwrap_or(""));
            return;
        }
        if !n.is_element() {
            return;
        }
        let tag = n.tag_name().name();
        *out += &format!("<{tag}");
        for a in n.attributes() {
            let k = a.name();
            let v = if k == "id" || k == "B" || k == "E" || REFS.contains(&k) {
                a.value().split_whitespace().map(|x| if x == "0" { "0".to_string() } else { ids.get(x).cloned().unwrap_or_else(|| x.to_string()) }).collect::<Vec<_>>().join(" ")
            } else {
                a.value().to_string()
            };
            *out += &format!(r#" {k}="{}""#, crate::files::escape(&v));
            // The fragment and its nodes and bonds keep their place in the
            // drawing order (`resave::finish` reads the marker).
            if k == "Z" && (depth == 0 || (depth == 1 && matches!(tag, "n" | "b"))) {
                *out += &format!(r#" BondpaperZ="{}""#, crate::files::escape(&v))
            }
        }
        if n.children().next().is_none() {
            *out += "/>";
            return;
        }
        *out += ">";
        for c in n.children() {
            write(c, ids, out, depth + 1)
        }
        *out += &format!("</{tag}>");
    }
    let mut out = String::new();
    write(root, &ids, &mut out, 0);
    Some(out)
}

/// Attributes holding object ids.
const REFS: &[&str] = &["BondOrdering", "BondCircularOrdering", "CrossingBonds", "ConnectionOrder", "Attachments", "SupersededBy", "BasisObjects", "BondID", "InnerAtomID", "object"];

// ---------------------------------------------------------------- writing

/// `<objecttag>` children in ChemDraw's form: (name, Long value) or
/// (name, String value); an empty string is written without a value.
fn objecttags(longs: &[(&str, u32)], strings: &[(&str, &str)], next: &mut usize) -> String {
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

/// `monomerAttachments` of a monomer's caps ("R1 H,R2 OH,").
fn attachments_text(caps: &[(u8, String)]) -> String {
    let mut caps = caps.to_vec();
    caps.sort();
    caps.iter()
        .map(|(r, c)| {
            let c = match c.as_str() {
                "O" => "OH",
                "S" => "SH",
                "N" => "NH2",
                "C" => "CH3",
                x => x,
            };
            format!("R{r} {c},")
        })
        .collect()
}

/// The node of BLOB atom `j` in ChemDraw's form (fixture 43): a monomer
/// node of connection type `Residue` with the BLOB's tags, its label text
/// `text`, and no structure (ChemDraw's query-atom placeholder is not
/// needed to read it back). `None` when `j` is no BLOB.
pub fn blob_node(d: &Doc, j: usize, text: &str, pos: &dyn Fn(V) -> String, next: &mut usize) -> Option<String> {
    if !crate::blob::is_blob(d, j) {
        return None;
    }
    let a = &d.atoms[j];
    let tags = objecttags(
        &[("monomerPolymerType", polymer_code(PolymerType::Blob)), ("monomerType", 1), ("monomerInline", 1)],
        &[("monomerSymbol", &a.e), ("monomerName", &a.e), ("monomerNaturalAnalog", "")],
        next,
    );
    Some(format!(r#"<n id="{}" p="{}" NodeType="Monomer" ExternalConnectionType="Residue">{text}{tags}</n>"#, j + 2, pos(a.p)))
}

/// The carried peptide monomer residue atom `j` is drawn with: a document
/// monomer, or one of a library the person added (ChemDraw's own form, a
/// monomer node with the structure inside, carries it; fixture 41b_user).
pub fn carried_residue(d: &Doc, j: usize, carried: &[crate::monomer_libs::Entry]) -> Option<(crate::monomer_libs::Entry, crate::monomers::Monomer)> {
    if carried.is_empty() || !crate::biopoly::is_residue(d, j) {
        return None;
    }
    let label = &d.atoms[j].e;
    carried.iter().find_map(|e| {
        if e.kind() != Some(PolymerType::Peptide) || crate::monomer_libs::entry_label(e).as_deref() != Some(label.as_str()) {
            return None;
        }
        let m = e.monomer("?").ok()??;
        Some((e.clone(), m))
    })
}

/// Which drawing bond takes each attachment point of residue `j`: (R,
/// bond), a second link (R14-3) as its second point.
fn residue_points(d: &Doc, j: usize, chains: &[crate::biopoly::Chain]) -> Vec<(u8, usize)> {
    let mut out = vec![];
    for (k, b) in d.bonds.iter().enumerate() {
        if b.0 != j && b.1 != j {
            continue;
        }
        if let Some(r) = crate::bio_forms::point_of(d, chains, j, k) {
            out.push((r, k))
        }
        if let Some((ra, rb)) = d.meta(k).also {
            out.push((if b.0 == j { ra } else { rb }, k))
        }
    }
    out.sort();
    out
}

/// The node of residue `j` in ChemDraw's monomer form, for a carried
/// monomer `m` (entry `e`): its structure inside, each attachment point a
/// numbered connection point, the definition in ChemDraw's object tags.
/// Returns the node and the drawing bond at each listed connection point
/// (for `BondOrdering`, which pairs with the fragment's `ConnectionOrder`).
#[allow(clippy::too_many_arguments)]
pub fn residue_node(
    d: &Doc,
    j: usize,
    e: &crate::monomer_libs::Entry,
    m: &crate::monomers::Monomer,
    text: &str,
    pos: &dyn Fn(V) -> String,
    next: &mut usize,
    chains: &[crate::biopoly::Chain],
) -> Option<(String, Vec<Option<usize>>)> {
    let built = m.build().ok()?;
    let x = &built.doc;
    // (R number, cap atom, attachment atom) per point.
    let caps: Vec<usize> = built.attach.iter().map(|a| a.1).collect();
    let body: Vec<usize> = (0..x.atoms.len()).filter(|i| !caps.contains(i)).collect();
    if body.is_empty() || body.len() > 400 {
        return None;
    }
    // Centred on the node.
    let c = body.iter().map(|&i| x.atoms[i].p).fold(V::ZERO, |s, p| s + p) / body.len() as f32;
    let shift = d.atoms[j].p - c;
    let a = &d.atoms[j];
    let mut s = format!(r#"<n id="{}" p="{}" NodeType="Monomer" ExternalConnectionType="Peptide">"#, j + 2, pos(a.p));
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
    for &(r, cap, _) in &built.attach {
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
    let mut order = vec![];
    let mut bonds = vec![];
    for (r, k) in residue_points(d, j, chains) {
        if let Some(&p) = point_ids.get(&r) {
            order.push(p.to_string());
            bonds.push(Some(k));
        }
    }
    let connection = if order.is_empty() { String::new() } else { format!(r#" ConnectionOrder="{}""#, order.join(" ")) };
    s += &format!(r#"<fragment id="{frag}"{connection}>{inner}</fragment>{text}"#);
    let attachments = attachments_text(&m.caps);
    s += &objecttags(
        &[("monomerPolymerType", polymer_code(m.polymer)), ("monomerType", role_code(m.role)), ("monomerInline", 0)],
        &[
            ("monomerSymbol", &m.symbol),
            ("monomerName", &m.name),
            ("monomerNaturalAnalog", &m.natural),
            ("monomerAttachments", &attachments),
            ("monomerCreatedDate", &e.created),
        ],
        next,
    );
    Some((s + "</n>", bonds))
}

/// Registers the definitions on monomer nodes outside ChemDraw's
/// sequence fragments (Bondpaper's chains carry their document monomers
/// this way) before any node is read, so the residue labels resolve.
/// Returns the residue labels to rename (`monomer_libs::relabel`).
pub fn read_definitions(root: N, d: &mut Doc, frags: &[roxmltree::NodeId]) -> Vec<(String, String)> {
    let mut fresh: Vec<crate::monomer_libs::Entry> = vec![];
    for n in root.descendants().filter(|n| is_monomer_node(*n) && !inside(*n, frags)).take(10_000) {
        let Some(e) = definition(n) else { continue };
        if d.monomers.iter().chain(&fresh).any(|m| m.symbol == e.symbol && m.polymer == e.polymer) || d.monomers.len() + fresh.len() >= 1000 {
            continue;
        }
        fresh.push(e)
    }
    if fresh.is_empty() {
        return vec![];
    }
    let renames = crate::monomer_libs::rename_conflicts(&mut fresh);
    crate::monomer_libs::register(&fresh);
    d.monomers.append(&mut fresh);
    renames
}

/// Whether a residue node of `d` carries carried monomer `e` in ChemDraw's
/// form ([`residue_node`]), so the root attribute need not.
pub fn written_on_node(d: &Doc, e: &crate::monomer_libs::Entry) -> bool {
    let list = std::slice::from_ref(e);
    (0..d.atoms.len()).any(|j| carried_residue(d, j, list).is_some_and(|(_, m)| m.build().is_ok_and(|b| (1..=400).contains(&(b.doc.atoms.len() - b.attach.len())))))
}
