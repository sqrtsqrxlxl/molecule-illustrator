//! The reference program's own file form for biopolymer state (R14-2).
//!
//! Bondpaper used to keep three pieces of biopolymer state in private
//! CDXML attributes: the attachment points a bridge joins
//! (`BondpaperBridgePoints` on the bond), Linear Peptide
//! (`BondpaperLinearPeptide` on the sequence fragment) and Alt+Enter line
//! breaks (`BondpaperLineBreak` on the residue node). The reference
//! program reads none of them. What its files and program show instead:
//!
//! - Attachment points. A residue node (`NodeType="Fragment"` or
//!   `"Nickname"`) holds its structure in an inner fragment with one
//!   `ExternalConnectionPoint` per bond the residue makes, bonded to the
//!   atom that bond leaves from (a cysteine in a disulfide has three, the
//!   third on its sulfur), and the node's `BondOrdering` lists its outer
//!   bonds in the order of those points (the installed Human Insulin,
//!   Vasopressin Peptides and Cyclic Peptide samples; the program's own
//!   message "Specified bond not in bond ordering"). So which point a bond
//!   uses is the inner atom its connection point is bonded to. Bondpaper
//!   writes the points in R order (R1, R2, R3, as the samples have them),
//!   each on the atom of its point, with `BondOrdering`; it reads the
//!   points back by matching the inner fragment against the residue's own
//!   structure (`decode`), for its own files and the reference program's.
//! - Linear Peptide and line breaks. The program's CDXML attribute table
//!   (CoreChemistryCommon.dll) has no name for either; line breaks are an
//!   undoable layout change (`UndoLineBreaks`) and Linear Peptide warns
//!   that stereochemistry is lost in the linear display style, so both
//!   are layout, kept in the residue positions. Bondpaper writes only the
//!   positions and, reading a document, recognises the rows it lays out
//!   (`infer_layout`): a chain that sits exactly where Linear Peptide or a
//!   set of line breaks would put it gets that setting back. (The
//!   reference program's own rows are not Bondpaper's to the hundredth of
//!   a point, so its chains are left as they are.)
//!
//! The private names are still read (old files), and take precedence.
use crate::biopoly::{self, Chain};
use crate::model::*;
use std::collections::HashMap;

// ------------------------------------------------------------- writing

/// The attachment point (1, 2 or 3) that doc bond `k` uses at residue
/// `j`, or `None` when it cannot be told (a bond to something that is not
/// part of the chain).
pub fn point_of(d: &Doc, chains: &[Chain], j: usize, k: usize) -> Option<u8> {
    let Bond(a, b, _) = *d.bonds.get(k)?;
    if a != j && b != j {
        return None;
    }
    if let Some((pa, pb)) = biopoly::bridge_points(d, k) {
        return Some(if a == j { pa } else { pb });
    }
    let o = a + b - j;
    let c = chains.iter().find(|c| c.residues.contains(&j))?;
    let pos = c.index_of(j)?;
    let last = c.len() - 1;
    let prev = if pos > 0 { Some(c.residues[pos - 1]) } else if c.cyclic { Some(c.residues[last]) } else { c.n_term };
    let next = if pos < last { Some(c.residues[pos + 1]) } else if c.cyclic { Some(c.residues[0]) } else { c.c_term };
    if Some(o) == prev && Some(o) == next {
        // A two-residue ring: the bond's direction says which end it is.
        return Some(if a == j { 2 } else { 1 });
    }
    if Some(o) == prev {
        Some(1)
    } else if Some(o) == next {
        Some(2)
    } else {
        None
    }
}

/// One external connection point of a written residue node: the atom of
/// the expansion inside the node, the atom outside, and the doc bond.
pub struct Port {
    pub inside: usize,
    pub outside: usize,
    pub bond: Option<usize>,
}

/// The external connection points of label atom `j` in expansion `e`
/// (`origin` maps expansion atoms to the drawing's), in the order they are
/// written: the drawing's bond order, and for a residue of Bondpaper's own
/// document the R order (R1, R2, R3) the reference program uses.
pub fn ports(d: &Doc, e: &Doc, origin: &[usize], j: usize, members: &[usize], chains: &dyn Fn() -> Vec<Chain>) -> Vec<Port> {
    let inside = |x: usize| members.contains(&x);
    let mut out: Vec<Port> = vec![];
    for b in &e.bonds {
        let (i, o) = match (inside(b.0), inside(b.1)) {
            (true, false) => (b.0, b.1),
            (false, true) => (b.1, b.0),
            _ => continue,
        };
        let other = origin.get(o).copied().unwrap_or(o);
        let bond = d.bonds.iter().position(|x| (x.0 == j && x.1 == other) || (x.1 == j && x.0 == other));
        out.push(Port { inside: i, outside: o, bond })
    }
    if d.source.is_none() && biopoly::is_residue(d, j) && out.len() > 1 {
        let cs = chains();
        let mut seen: Vec<usize> = vec![];
        let mut keyed: Vec<(u8, usize, Port)> = out
            .into_iter()
            .enumerate()
            .map(|(n, p)| {
                // A second link on one bond (R14-3) comes after the first.
                let r = match p.bond {
                    Some(k) if !seen.contains(&k) => {
                        seen.push(k);
                        point_of(d, &cs, j, k).unwrap_or(9)
                    }
                    _ => 9,
                };
                (r, n, p)
            })
            .collect();
        keyed.sort_by_key(|x| (x.0, x.1));
        out = keyed.into_iter().map(|x| x.2).collect();
    }
    out
}

/// ` BondOrdering="…"`: the CDXML ids of the outer bonds of a residue node
/// in the order of its connection points. A drawing bond listed twice is a
/// second link between two residues (R14-3), written as a second bond
/// (`second_link_xml`, id from `second_of`); `0` for a point with no bond.
pub fn bond_ordering(bonds: &[Option<usize>], d: &Doc, id_of: &dyn Fn(usize, usize) -> Option<usize>, second_of: &dyn Fn(usize) -> Option<usize>) -> String {
    let mut listed: Vec<usize> = vec![];
    let ids: Vec<String> = bonds
        .iter()
        .map(|b| match b {
            Some(k) if !listed.contains(k) => {
                listed.push(*k);
                let Bond(a, c, _) = d.bonds[*k];
                id_of(a, c).map_or("0".into(), |x| x.to_string())
            }
            Some(k) => second_of(*k).map_or("0".into(), |x| x.to_string()),
            None => "0".into(),
        })
        .collect();
    if ids.iter().all(|x| x == "0") {
        return String::new();
    }
    format!(r#" BondOrdering="{}""#, ids.join(" "))
}

/// The second bond between two residues that a second link (R14-3:
/// `BondMeta::also`, a cyclic dipeptide or a side-chain bridge between
/// neighbours) is written as, with CDXML id `id`, in Bondpaper's own
/// documents: the reference program has no second link on one bond, so
/// each link is a bond of its own, and the residue nodes' `BondOrdering`
/// says which points each joins. `B`/`E` are the CDXML ids of the ends.
pub fn second_link_xml(d: &Doc, k: usize, id: usize, z: &str) -> Option<String> {
    // (Also in a resaved file since R15-2: a chain read from ChemDraw 23's
    // monomer form and then changed keeps its second links, fixture 41c.)
    let (ra, rb) = d.meta(k).also?;
    let Bond(a, b, _) = d.bonds[k];
    // Only between two residue nodes: between atoms it would be a second
    // bond of the same pair (verify-19).
    if !biopoly::is_residue(d, a) || !biopoly::is_residue(d, b) {
        return None;
    }
    let conn = if ra == 3 || rb == 3 { "Bridged" } else { "Cyclic" };
    Some(format!(r#"<b id="{id}" Z="{z}" B="{}" E="{}" Connectivity="{conn}"/>"#, a + 2, b + 2))
}

/// A bond read between two residues that are already bonded: the second
/// link of the pair (R14-3), whose points `read` takes from the residue
/// nodes. True when it was taken as one (the caller then skips the bond).
pub fn duplicate_bond(n: roxmltree::Node, d: &mut Doc, a: usize, b: usize) -> bool {
    let Some(k) = d.find(a, b) else { return false };
    if !biopoly::is_residue(d, a) || !biopoly::is_residue(d, b) || d.meta(k).bridged || d.meta(k).also.is_some() {
        return false;
    }
    // Points to be read from the nodes; the connectivity is the guess when
    // they cannot be (`read`).
    let bridged = n.attribute("Connectivity") == Some("Bridged");
    d.meta_mut(k).also = Some(if bridged { (0, 0) } else { (0, 1) });
    true
}

/// Inserts `attr` into the start tag of the node with CDXML id `id` in
/// `xml` (the first one; an outer node is written before its inner atoms).
pub fn insert_node_attr(xml: &mut String, id: usize, attr: &str) {
    if attr.is_empty() {
        return;
    }
    let key = format!(r#"<n id="{id}""#);
    let mut from = 0;
    while let Some(at) = xml[from..].find(&key).map(|x| x + from) {
        let end = at + key.len();
        if xml[end..].starts_with([' ', '>', '/']) {
            xml.insert_str(end, attr);
            return;
        }
        from = end
    }
}

// ------------------------------------------------------------- reading

/// Element symbol of a CDXML node (`Element`, carbon when absent).
fn element(n: roxmltree::Node) -> Option<&'static str> {
    let z: usize = n.attribute("Element").unwrap_or("6").trim().parse().ok()?;
    crate::elements::ELEMENTS.iter().find(|e| e.1 == z).map(|e| e.0)
}

/// The inner fragment of a residue node as a graph: heavy-atom elements,
/// bonds, and for each external connection point (in document order) the
/// inner atom it is bonded to.
struct Inner {
    elems: Vec<&'static str>,
    edges: Vec<(usize, usize)>,
    ports: Vec<Option<usize>>,
}

fn inner(n: roxmltree::Node) -> Option<Inner> {
    let f = n.children().find(|c| c.has_tag_name("fragment"))?;
    let mut idx: HashMap<&str, usize> = HashMap::new();
    let mut port_ids: Vec<&str> = vec![];
    let mut elems = vec![];
    for m in f.children().filter(|c| c.has_tag_name("n")) {
        let id = m.attribute("id")?;
        match m.attribute("NodeType").unwrap_or("Element") {
            "ExternalConnectionPoint" => port_ids.push(id),
            "Element" => {
                let e = element(m)?;
                if e != "H" {
                    idx.insert(id, elems.len());
                    elems.push(e)
                }
            }
            // A nested label or query node: not a residue this can read.
            _ => return None,
        }
    }
    if elems.len() > 80 || port_ids.is_empty() {
        return None;
    }
    let mut edges = vec![];
    let mut ports = vec![None; port_ids.len()];
    for b in f.children().filter(|c| c.has_tag_name("b")) {
        let (x, y) = (b.attribute("B")?, b.attribute("E")?);
        match (idx.get(x), idx.get(y)) {
            (Some(&p), Some(&q)) => edges.push((p, q)),
            (Some(&p), None) | (None, Some(&p)) => {
                let other = if idx.contains_key(x) { y } else { x };
                if let Some(k) = port_ids.iter().position(|&s| s == other) {
                    ports[k] = Some(p)
                }
            }
            _ => {}
        }
    }
    Some(Inner { elems, edges, ports })
}

/// The attachment point each connection point of `inner` sits on, for
/// residue `label`: the inner fragment is matched atom by atom into the
/// residue's own structure (a leaving group may be missing from it), and a
/// point is the R whose atom it is bonded to. `None` for a point that
/// matches no R or when the fragment is not that residue.
fn decode(label: &str, g: &Inner) -> Option<Vec<Option<u8>>> {
    let (nd, places) = crate::labels::nickname_places(label)?;
    let heavy: Vec<usize> = (0..nd.atoms.len()).filter(|&i| nd.atoms[i].e != "*" && nd.atoms[i].e != "H").collect();
    if g.elems.len() > heavy.len() {
        return None;
    }
    // The structure's atom of each attachment point.
    let mut site_atom: Vec<(u8, usize)> = vec![];
    for r in 1..=3u8 {
        if let Some(s) = biopoly::site(label, r) {
            if let Some(a) = places.iter().position(|p| *p == Some(s.at)) {
                site_atom.push((r, a))
            }
        }
    }
    // Neighbours (sorted) and degree of each structure atom, once (review
    // 14: scanning the bonds for every candidate at every step took 0.86 s
    // per node for an 80-atom inner fragment against a large document
    // monomer; a file of such nodes hung the reader).
    let mut big_nbr: Vec<Vec<usize>> = vec![vec![]; nd.atoms.len()];
    for x in &nd.bonds {
        if x.0 < nd.atoms.len() && x.1 < nd.atoms.len() && x.0 != x.1 {
            big_nbr[x.0].push(x.1);
            big_nbr[x.1].push(x.0);
        }
    }
    for v in &mut big_nbr {
        v.sort_unstable();
    }
    let is_heavy: Vec<bool> = (0..nd.atoms.len()).map(|i| nd.atoms[i].e != "*" && nd.atoms[i].e != "H").collect();
    let big_deg: Vec<usize> = (0..nd.atoms.len()).map(|a| nd.bonds.iter().filter(|x| (x.0 == a || x.1 == a) && nd.atoms[x.0 + x.1 - a].e != "*").count()).collect();
    let n = g.elems.len();
    let mut nbr: Vec<Vec<usize>> = vec![vec![]; n];
    for &(p, q) in &g.edges {
        if p != q {
            nbr[p].push(q);
            nbr[q].push(p);
        }
    }
    // Atoms in breadth-first order from the first, so each one after the
    // first has a placed neighbour (one connected fragment).
    let mut order = vec![0usize];
    let mut k = 0;
    while k < order.len() {
        for &m in &nbr[order[k]] {
            if !order.contains(&m) {
                order.push(m)
            }
        }
        k += 1
    }
    if order.len() != n {
        return None;
    }
    let port_atoms: Vec<usize> = g.ports.iter().flatten().copied().collect();
    let mut m = Matcher {
        order: &order,
        elems: &g.elems,
        nbr: &nbr,
        heavy: &heavy,
        is_heavy: &is_heavy,
        big: &nd,
        map: vec![usize::MAX; n],
        used: vec![false; nd.atoms.len()],
        budget: 200_000,
        // Every connection point must land on an attachment atom.
        ok: &|m: &[usize]| port_atoms.iter().all(|&p| site_atom.iter().any(|s| s.1 == m[p])),
        big_nbr: &big_nbr,
        deg: &big_deg,
    };
    if !m.go(0) {
        return None;
    }
    let map = m.map;
    Some(g.ports.iter().map(|p| p.and_then(|p| site_atom.iter().find(|s| s.1 == map[p]).map(|s| s.0))).collect())
}

/// Backtracking embedding of a small fragment's atoms into a residue's
/// structure (elements equal, bonds kept, at most `budget` steps).
struct Matcher<'a> {
    order: &'a [usize],
    elems: &'a [&'static str],
    nbr: &'a [Vec<usize>],
    heavy: &'a [usize],
    is_heavy: &'a [bool],
    big: &'a Doc,
    map: Vec<usize>,
    used: Vec<bool>,
    budget: usize,
    ok: &'a dyn Fn(&[usize]) -> bool,
    big_nbr: &'a [Vec<usize>],
    deg: &'a [usize],
}
impl Matcher<'_> {
    fn go(&mut self, t: usize) -> bool {
        if self.budget == 0 {
            return false;
        }
        self.budget -= 1;
        if t == self.order.len() {
            return (self.ok)(&self.map);
        }
        let a = self.order[t];
        // An atom with a placed neighbour can only go next to that
        // neighbour's image (in index order, as the full scan met them).
        let placed = self.nbr[a].iter().find(|&&m| self.map[m] != usize::MAX).map(|&m| self.map[m]);
        let candidates: Vec<usize> = match placed {
            Some(p) => self.big_nbr[p].iter().copied().filter(|&c| self.is_heavy[c]).collect(),
            None => self.heavy.to_vec(),
        };
        for c in candidates {
            if self.used[c] || self.big.atoms[c].e != self.elems[a] || self.deg[c] < self.nbr[a].len() {
                continue;
            }
            if !self.nbr[a].iter().all(|&m| self.map[m] == usize::MAX || self.big_nbr[self.map[m]].binary_search(&c).is_ok()) {
                continue;
            }
            self.map[a] = c;
            self.used[c] = true;
            if self.go(t + 1) {
                return true;
            }
            self.map[a] = usize::MAX;
            self.used[c] = false;
        }
        false
    }
}

/// Reads the attachment points of the bridges of a CDXML document from its
/// residue nodes (`BondOrdering` and the inner connection points), then
/// Linear Peptide and line breaks from the layout (`infer_layout`).
/// Called by `files.rs` after `crate::bio_display::read`.
pub fn read(root: roxmltree::Node, d: &mut Doc, map: &HashMap<&str, usize>) {
    let bonds: HashMap<&str, roxmltree::Node> = root.descendants().filter(|n| n.has_tag_name("b")).filter_map(|b| Some((b.attribute("id")?, b))).collect();
    let mut found: HashMap<usize, (Option<u8>, Option<u8>)> = HashMap::new();
    let mut second: HashMap<usize, (Option<u8>, Option<u8>)> = HashMap::new();
    let pending = |d: &Doc, k: usize| matches!(d.meta(k).also, Some((0, _)));
    for n in root.descendants().filter(|n| n.has_tag_name("n") && matches!(n.attribute("NodeType"), Some("Fragment" | "Nickname"))) {
        let Some(&i) = n.attribute("id").and_then(|id| map.get(id)) else { continue };
        if i >= d.atoms.len() || !biopoly::is_residue(d, i) {
            continue;
        }
        let Some(order) = n.attribute("BondOrdering") else { continue };
        // Only bridges need their points: skip the decode otherwise.
        let outer: Vec<Option<usize>> = order
            .split_whitespace()
            .map(|id| {
                let b = bonds.get(id)?;
                let (x, y) = (map.get(b.attribute("B")?)?, map.get(b.attribute("E")?)?);
                d.find(*x, *y)
            })
            .collect();
        if !outer.iter().flatten().any(|&k| (d.meta(k).bridged && d.meta(k).points.is_none()) || pending(d, k)) {
            continue;
        }
        let Some(g) = inner(n) else { continue };
        let Some(points) = decode(&d.atoms[i].e, &g) else { continue };
        for (slot, k) in outer.iter().enumerate() {
            let (Some(k), Some(Some(r))) = (*k, points.get(slot)) else { continue };
            // The second time a bond is listed it is its second link.
            if outer[..slot].contains(&Some(k)) {
                if pending(d, k) {
                    let e = second.entry(k).or_default();
                    if d.bonds[k].0 == i {
                        e.0 = Some(*r)
                    } else {
                        e.1 = Some(*r)
                    }
                }
                continue;
            }
            if !d.meta(k).bridged || d.meta(k).points.is_some() {
                continue;
            }
            let e = found.entry(k).or_default();
            if d.bonds[k].0 == i {
                e.0 = Some(*r)
            } else {
                e.1 = Some(*r)
            }
        }
    }
    for (k, (a, b)) in found {
        let p = (a.unwrap_or(3), b.unwrap_or(3));
        if p != (3, 3) {
            d.meta_mut(k).points = Some(p)
        }
    }
    // Second links: the points read, else a side-chain pair for a bridge
    // and the ring closure of two residues (R1 of the bond's first atom to
    // R2 of its second) otherwise.
    for k in 0..d.bonds.len() {
        if let Some((0, guess)) = d.meta(k).also {
            let (a, b) = second.get(&k).copied().unwrap_or_default();
            let fallback = if guess == 0 { (3, 3) } else { (1, 2) };
            d.meta_mut(k).also = Some((a.unwrap_or(fallback.0), b.unwrap_or(fallback.1)))
        }
    }
    infer_layout(d)
}

/// Residue positions relative to the first.
fn shape(d: &Doc, c: &Chain) -> Vec<emath::Vec2> {
    let p0 = d.atoms[c.residues[0]].p;
    c.residues.iter().map(|&i| d.atoms[i].p - p0).collect()
}

fn same(a: &[emath::Vec2], b: &[emath::Vec2], tol: f32) -> bool {
    a.len() == b.len() && a.iter().zip(b).all(|(x, y)| (*x - *y).length() <= tol)
}

/// The rows of `c` as `layout_rows` would lay them out with `disp`:
/// spaced by label width (R17-2), and one residue step apart as drawings
/// laid out before that (or whose labels changed since) have them.
fn laid(d: &Doc, c: &Chain, disp: &biopoly::BioDisplay) -> [Vec<emath::Vec2>; 2] {
    [true, false].map(|by_width| {
        let mut copy = d.clone();
        let origin = copy.atoms[c.residues[0]].p;
        crate::bio_display::layout_rows_by(&mut copy, c, disp, biopoly::step(d), origin, by_width);
        shape(&copy, c)
    })
}

/// `actual` is one of the layouts `laid` gives, or the rows spaced by
/// label widths that have grown since (a residue renamed in place keeps
/// its place): every residue on its row's line, each row starting where
/// it does, each step between the plain step and the step the labels now
/// ask for. Only for labels Bondpaper drew (`loose`): a chain whose
/// labels keep ChemDraw's written text was spaced by ChemDraw.
fn fits(laid: &[Vec<emath::Vec2>; 2], actual: &[emath::Vec2], tol: f32, s: f32, loose: bool) -> bool {
    if laid.iter().any(|l| same(l, actual, tol)) {
        return true;
    }
    let plain = &laid[1];
    loose
        && plain.len() == actual.len()
        && plain.iter().zip(actual).all(|(p, a)| (p.y - a.y).abs() <= tol)
        && (0..actual.len()).all(|k| {
            if k == 0 || (plain[k].y - plain[k - 1].y).abs() > s * 1.2 {
                return (plain[k].x - actual[k].x).abs() <= tol;
            }
            let lo = plain[k].x - plain[k - 1].x;
            let hi = laid[0][k].x - laid[0][k - 1].x;
            let got = actual[k].x - actual[k - 1].x;
            got >= lo - tol && got <= hi.max(lo) + tol
        })
}

/// Linear Peptide and line breaks of each chain, read from where its
/// residues sit: a chain laid out exactly as Linear
/// Peptide lays it out (and not as the plain rows would) is linear; a
/// chain whose rows end early, where exactly those breaks reproduce every
/// position, has its line breaks back. A chain moved residue by residue
/// keeps neither, as nothing then says it had them.
pub fn infer_layout(d: &mut Doc) {
    for c in biopoly::chains(d) {
        if c.len() < 2 || c.residues.iter().any(|&i| crate::bio_display::line_break(d, i)) {
            continue;
        }
        let disp = crate::bio_display::of_chain(d, &c);
        if disp.linear {
            continue;
        }
        let actual = shape(d, &c);
        let loose = c.residues.iter().all(|&i| d.atoms[i].written.is_none());
        let tol = biopoly::step(d) * 0.04;
        if !c.cyclic && fits(&laid(d, &c, &disp), &actual, tol, biopoly::step(d), loose) {
            continue;
        }
        let mut lin = disp.clone();
        lin.linear = true;
        if fits(&laid(d, &c, &lin), &actual, tol, biopoly::step(d), loose) {
            crate::bio_display::set_own(d, &c, Some(lin));
            continue;
        }
        if c.cyclic {
            continue;
        }
        // Breaks: where the next residue starts a new row before the row
        // is full.
        let s = biopoly::step(d);
        let wrap = disp.wrap.max(1) as usize;
        let mut col = 0usize;
        let mut breaks = vec![];
        for k in 0..c.len() - 1 {
            col += 1;
            let down = actual[k + 1].y - actual[k].y > s * 1.2;
            if down {
                if col < wrap {
                    breaks.push(c.residues[k])
                }
                col = 0
            }
        }
        if breaks.is_empty() {
            continue;
        }
        let mut copy = d.clone();
        for &i in &breaks {
            crate::bio_display::set_line_break(&mut copy, i, true)
        }
        if fits(&laid(&copy, &c, &disp), &actual, tol, biopoly::step(d), loose) {
            for &i in &breaks {
                crate::bio_display::set_line_break(d, i, true)
            }
        }
    }
}
