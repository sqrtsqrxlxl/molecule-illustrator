//! Multicenter and variable attachment (WP-H).
//!
//! An attachment is a pseudo-atom (`*`, the *node*) that stands for a set of
//! ring atoms: all of them at once for a multicenter (η, polyhapto) bond such
//! as the Cp rings of ferrocene, or any one of them for a variable
//! attachment (positional isomers). The node sits at the centroid of its
//! atoms and is recorded in `Doc::attachments`; bonds to it are ordinary
//! bonds. The node itself is not an atom of the formula, has no valence
//! warnings, is not moved by Clean Up, draws no label once it is bonded, and
//! joins its atoms to the bonded structure as one connected component.
//!
//! Exchange: CDXML `NodeType="MultiAttachment"`/`"VariableAttachment"` with
//! `AttachmentPointArray`, MOL V3000 `ENDPTS=(n a1 …) ATTACH=ALL|ANY`. MOL
//! V2000 has no such bonds: the nodes are left out and a note is shown.
use crate::{editor::Editor, files::Result, model::*};
use eframe::egui::Vec2 as V;
use serde::{Deserialize, Serialize};

#[derive(Clone, Copy, Debug, Default, PartialEq, Eq, Serialize, Deserialize)]
pub enum AttachKind {
    /// Bonded to all atoms at once (η-ligands).
    #[default]
    Multi,
    /// Bonded to any one of the atoms.
    Variable,
}
impl AttachKind {
    pub fn name(self) -> &'static str {
        match self {
            Self::Multi => "Multi-Center Attachment",
            Self::Variable => "Variable Attachment",
        }
    }
}

#[derive(Clone, Debug, PartialEq, Eq, Serialize, Deserialize)]
pub struct Attachment {
    /// The `*` pseudo-atom.
    pub node: usize,
    /// The atoms it stands for.
    pub atoms: Vec<usize>,
    #[serde(default)]
    pub kind: AttachKind,
}

/// Record of node `i`, if it is an attachment node.
pub fn of_node(d: &Doc, i: usize) -> Option<&Attachment> {
    d.attachments.iter().find(|a| a.node == i)
}
pub fn is_node(d: &Doc, i: usize) -> bool {
    !d.attachments.is_empty() && of_node(d, i).is_some()
}
/// Per-atom flags: attachment nodes.
pub fn nodes(d: &Doc) -> Vec<bool> {
    let mut v = vec![false; d.atoms.len()];
    for a in &d.attachments {
        if let Some(x) = v.get_mut(a.node) {
            *x = true
        }
    }
    v
}
/// True when the node is bonded, so it draws no `*` label.
pub fn hidden(d: &Doc, i: usize) -> bool {
    is_node(d, i) && d.bonds.iter().any(|b| b.0 == i || b.1 == i)
}
/// True when bond `b` has an attachment node at either end.
pub fn touches(d: &Doc, b: &Bond) -> bool {
    !d.attachments.is_empty() && (is_node(d, b.0) || is_node(d, b.1))
}
fn centroid_of(d: &Doc, atoms: &[usize]) -> Option<V> {
    let pts: Vec<V> = atoms.iter().filter_map(|&i| d.atoms.get(i).map(|a| a.p)).collect();
    (!pts.is_empty()).then(|| pts.iter().fold(V::ZERO, |s, &p| s + p) / pts.len() as f32)
}
/// Atoms linked to atom `i` through attachments (node <-> its atoms), for
/// connectivity: a ligand and its metal form one structure.
pub fn linked(d: &Doc, i: usize) -> Vec<usize> {
    let mut out = vec![];
    for a in &d.attachments {
        if a.node == i {
            out.extend(a.atoms.iter().copied())
        } else if a.atoms.contains(&i) {
            out.push(a.node)
        }
    }
    out
}
/// Node <-> atom edges of every attachment.
pub fn edges(d: &Doc) -> Vec<(usize, usize)> {
    let n = d.atoms.len();
    d.attachments
        .iter()
        .flat_map(|a| a.atoms.iter().map(move |&x| (a.node, x)))
        .filter(|&(a, b)| a < n && b < n)
        .collect()
}
/// Atoms Clean Up must leave in place: nodes, the atoms they stand for and
/// the atoms bonded to nodes (the metal of an eta-ligand).
pub fn frozen(d: &Doc) -> Vec<bool> {
    let mut v = nodes(d);
    for b in &d.bonds {
        if touches(d, b) {
            for x in [b.0, b.1] {
                if let Some(f) = v.get_mut(x) {
                    *f = true
                }
            }
        }
    }
    for a in &d.attachments {
        for &x in &a.atoms {
            if let Some(f) = v.get_mut(x) {
                *f = true
            }
        }
    }
    v
}

/// Ring hydrogens replaced by variable attachments: one per bond order on
/// each variable node ("attached to any one of these atoms" takes one of
/// their hydrogens). Multicenter bonds take none.
pub fn substituted_h(d: &Doc) -> usize {
    d.attachments
        .iter()
        .filter(|a| a.kind == AttachKind::Variable)
        .map(|a| {
            d.bonds
                .iter()
                .filter(|b| b.0 == a.node || b.1 == a.node)
                .map(|b| bond_order(b.2).round() as usize)
                .sum::<usize>()
        })
        .sum()
}
/// Adds an attachment node at the centroid of `atoms`. Returns the node,
/// or `None` when fewer than two usable atoms are given.
pub fn add(d: &mut Doc, atoms: &[usize], kind: AttachKind) -> Option<usize> {
    let mut ids: Vec<usize> = atoms
        .iter()
        .copied()
        .filter(|&i| i < d.atoms.len() && !is_node(d, i))
        .collect();
    ids.sort_unstable();
    ids.dedup();
    if ids.len() < 2 {
        return None;
    }
    let node = d.add(centroid_of(d, &ids)?, "*");
    d.attachments.push(Attachment { node, atoms: ids, kind });
    Some(node)
}
/// Turns existing atom `i` into the node of a new attachment over `atoms`.
pub fn make_node(d: &mut Doc, i: usize, atoms: Vec<usize>, kind: AttachKind) {
    let p = centroid_of(d, &atoms).unwrap_or(d.atoms[i].p);
    let mut t = Doc::default();
    t.add(p, "*");
    d.atoms[i] = t.atoms.pop().unwrap();
    d.symbols.retain(|s| s.atom != i);
    d.attachments.retain(|a| a.node != i);
    d.attachments.push(Attachment { node: i, atoms, kind });
}
/// Keeps every node at the centroid of its atoms.
pub fn sync(d: &mut Doc) {
    // A node relabeled to an element or label (hotkey, label editor) is an
    // ordinary atom again: forget its record, as loading a file would,
    // instead of pinning that atom to the centroid.
    let atoms = &d.atoms;
    d.attachments
        .retain(|a| atoms.get(a.node).is_some_and(|n| n.e == "*") && !a.atoms.is_empty());
    for k in 0..d.attachments.len() {
        let a = &d.attachments[k];
        if let Some(c) = centroid_of(d, &a.atoms) {
            if let Some(n) = d.atoms.get_mut(a.node) {
                n.p = c
            }
        }
    }
}
/// Before atoms `ids` are removed: also remove nodes whose atoms all go.
pub fn removal(d: &Doc, ids: &mut Vec<usize>) {
    for a in &d.attachments {
        if !a.atoms.is_empty() && a.atoms.iter().all(|x| ids.contains(x)) && !ids.contains(&a.node) {
            ids.push(a.node)
        }
    }
}
/// Renumber after atom `gone` was removed.
pub fn atom_removed(d: &mut Doc, gone: usize) {
    if d.attachments.is_empty() {
        return;
    }
    d.attachments.retain(|a| a.node != gone);
    for a in &mut d.attachments {
        a.atoms.retain(|&x| x != gone);
        for x in a.atoms.iter_mut() {
            *x -= usize::from(*x > gone)
        }
        a.node -= usize::from(a.node > gone)
    }
    d.attachments.retain(|a| !a.atoms.is_empty())
}
/// Copy the attachments of `src` whose node maps through `index` into `dst`
/// (atoms that do not map are left out; at least one must remain).
pub fn copy(src: &Doc, index: &[Option<usize>], dst: &mut Doc) {
    for a in &src.attachments {
        let Some(Some(node)) = index.get(a.node) else { continue };
        let atoms: Vec<usize> = a.atoms.iter().filter_map(|&x| index.get(x).copied().flatten()).collect();
        if !atoms.is_empty() {
            dst.attachments.push(Attachment { node: *node, atoms, kind: a.kind })
        }
    }
}
/// After pasting `clip` with its atoms appended at `offset`.
pub fn pasted(d: &mut Doc, clip: &Doc, offset: usize) {
    for a in &clip.attachments {
        d.attachments.push(Attachment {
            node: a.node + offset,
            atoms: a.atoms.iter().map(|x| x + offset).collect(),
            kind: a.kind,
        })
    }
}
/// Drop records that do not fit the drawing (loaded files).
pub fn sanitize(d: &mut Doc) {
    let n = d.atoms.len();
    let mut seen = vec![];
    d.attachments.retain_mut(|a| {
        a.atoms.sort_unstable();
        a.atoms.dedup();
        let ok = a.node < n
            && d.atoms[a.node].e == "*"
            && !a.atoms.is_empty()
            && a.atoms.iter().all(|&x| x < n && x != a.node)
            && !seen.contains(&a.node);
        seen.push(a.node);
        ok
    });
    let nodes = nodes(d);
    for a in &mut d.attachments {
        a.atoms.retain(|&x| !nodes[x])
    }
    d.attachments.retain(|a| !a.atoms.is_empty())
}

/// Where a bond to node `i` (coming from `from`) ends on screen: the live
/// centroid for a multicenter node; for a variable attachment just past the
/// ring edge it crosses, so it visibly cuts the ring bond rather than ending
/// on an atom (the centroid when it crosses none).
pub fn bond_end(d: &Doc, i: usize, from: V) -> Option<V> {
    if d.attachments.is_empty() {
        return None;
    }
    let a = of_node(d, i)?;
    let c = centroid_of(d, &a.atoms)?;
    if a.kind == AttachKind::Multi {
        return Some(c);
    }
    let mut best: Option<(f32, V)> = None;
    for (x, &p) in a.atoms.iter().enumerate() {
        for &q in &a.atoms[x + 1..] {
            if d.find(p, q).is_none() {
                continue;
            }
            let (s, e) = (d.atoms[p].p, d.atoms[q].p);
            let (r, w) = (c - from, e - s);
            let den = r.x * w.y - r.y * w.x;
            if den.abs() < 1e-6 {
                continue;
            }
            let t = ((s - from).x * w.y - (s - from).y * w.x) / den;
            let u = ((s - from).x * r.y - (s - from).y * r.x) / den;
            if (0. ..=1.).contains(&t) && (-0.001..=1.001).contains(&u) && best.is_none_or(|b| t < b.0) {
                best = Some((t, from + r * t))
            }
        }
    }
    Some(best.map_or(c, |b| b.1 + (c - b.1) * 0.3))
}

// ----- Exchange -----

/// CDXML attributes for node `i` (replacing the plain atom attributes).
/// Atom `j` has the CDXML id `j + 2`.
pub fn cdxml_attributes(d: &Doc, i: usize) -> Option<String> {
    let a = of_node(d, i)?;
    let ids: Vec<String> = a.atoms.iter().map(|x| (x + 2).to_string()).collect();
    Some(format!(
        r#"NodeType="{}" AttachmentPointArray="{}""#,
        match a.kind {
            AttachKind::Multi => "MultiAttachment",
            AttachKind::Variable => "VariableAttachment",
        },
        ids.join(" ")
    ))
}
/// A CDXML attachment node waiting for its ids to be resolved.
pub struct Pending {
    node: usize,
    ids: Vec<String>,
    kind: AttachKind,
}
/// Reads the attachment part of CDXML node `n` that became atom `i`.
pub fn cdxml_pending(n: roxmltree::Node, i: usize) -> Option<Pending> {
    let kind = match n.attribute("NodeType")? {
        "MultiAttachment" => AttachKind::Multi,
        "VariableAttachment" => AttachKind::Variable,
        _ => return None,
    };
    Some(Pending {
        node: i,
        ids: n
            .attribute("AttachmentPointArray")
            .unwrap_or("")
            .split_whitespace()
            .map(str::to_string)
            .collect(),
        kind,
    })
}
/// Resolves pending CDXML attachments once every node id is known.
pub fn resolve_cdxml(d: &mut Doc, pending: Vec<Pending>, map: &std::collections::HashMap<&str, usize>) -> Result<()> {
    for p in pending {
        let atoms = p
            .ids
            .iter()
            .map(|id| map.get(id.as_str()).copied().ok_or("Unknown attachment atom"))
            .collect::<std::result::Result<Vec<_>, _>>()?;
        if !atoms.is_empty() {
            d.attachments.push(Attachment { node: p.node, atoms, kind: p.kind })
        }
    }
    Ok(())
}

/// The drawing without attachment nodes (MOL V2000 cannot keep them).
pub fn without_nodes(d: &Doc) -> Doc {
    let mut out = d.clone();
    let ids: Vec<usize> = d.attachments.iter().map(|a| a.node).collect();
    out.remove(ids);
    out.attachments.clear();
    out
}
/// Status note for a V2000 export of `d`.
pub fn v2000_note(d: &Doc) -> Option<String> {
    let n = d.attachments.len();
    (n > 0).then(|| {
        format!(
            "{n} multicenter/variable attachment{} left out (MOL V2000 cannot hold them; use V3000)",
            if n == 1 { "" } else { "s" }
        )
    })
}
/// MOL V3000 text for `d`, keeping attachments. `plain` writes a drawing
/// without attachments; the nodes go in as placeholder atoms and are then
/// patched to `*` with `ENDPTS`/`ATTACH` on their bonds.
pub fn write_v3000(d: &Doc, plain: impl Fn(&Doc) -> Result<String>) -> Result<String> {
    if d.attachments.is_empty() {
        return plain(d);
    }
    let mut p = d.clone();
    p.attachments.clear();
    for a in &d.attachments {
        p.atoms[a.node] = {
            let mut t = Doc::default();
            t.add(d.atoms[a.node].p, "C");
            t.atoms.pop().unwrap()
        };
    }
    let text = plain(&p)?;
    let mut out = String::new();
    let mut section = "";
    for line in text.lines() {
        let body = line.strip_prefix("M  V30 ");
        match body {
            Some("BEGIN ATOM") => section = "ATOM",
            Some("BEGIN BOND") => section = "BOND",
            Some(b) if b.starts_with("END ") => section = "",
            _ => {}
        }
        let Some(b) = body.filter(|b| !b.starts_with("BEGIN ") && !b.starts_with("END ")) else {
            out += line;
            out.push('\n');
            continue;
        };
        let mut t: Vec<String> = b.split(' ').map(str::to_string).collect();
        let idx = |s: &str| s.parse::<usize>().ok().and_then(|x| x.checked_sub(1));
        match section {
            "ATOM" if t.len() > 1 && idx(&t[0]).is_some_and(|i| is_node(d, i)) => {
                t[1] = "*".into();
                out += &format!("M  V30 {}\n", t.join(" "))
            }
            "BOND" if t.len() > 3 => {
                let (x, y) = (idx(&t[2]), idx(&t[3]));
                let node = [x, y].into_iter().flatten().find(|&i| is_node(d, i));
                match node.and_then(|n| of_node(d, n)) {
                    Some(a) => {
                        if y == Some(a.node) {
                            t.swap(2, 3)
                        }
                        let pts: String = a.atoms.iter().map(|x| format!(" {}", x + 1)).collect();
                        t.push(format!("ENDPTS=({}{pts})", a.atoms.len()));
                        t.push(format!(
                            "ATTACH={}",
                            if a.kind == AttachKind::Multi { "ALL" } else { "ANY" }
                        ));
                        out += &wrap_v30(&t.join(" "))
                    }
                    None => {
                        out += line;
                        out.push('\n')
                    }
                }
            }
            _ => {
                out += line;
                out.push('\n')
            }
        }
    }
    Ok(out)
}
/// `M  V30` line(s) for `body`, continued with `-` to stay within 80
/// columns.
fn wrap_v30(body: &str) -> String {
    let mut out = String::new();
    let mut rest = body;
    while rest.len() > 72 {
        let cut = rest[..72].rfind(' ').filter(|&c| c > 0).unwrap_or(72);
        out += &format!("M  V30 {} -\n", &rest[..cut]);
        rest = rest[cut..].trim_start();
    }
    out + &format!("M  V30 {rest}\n")
}
/// Applies V3000 multicenter bonds `(a, b, endpoints, attach)` (1-based)
/// read from the file to the drawing.
pub fn from_v3000(d: &mut Doc, bonds: &[crate::v3000::EndpointBond]) -> Result<()> {
    let n = d.atoms.len();
    for (a, b, pts, attach) in bonds {
        let node = [*a, *b]
            .into_iter()
            .filter_map(|x| x.checked_sub(1))
            .find(|&x| x < n && d.atoms[x].e == "*")
            .ok_or("ENDPTS bond without a * atom")?;
        let atoms: Vec<usize> = pts.iter().filter_map(|x| x.checked_sub(1)).filter(|&x| x < n).collect();
        if atoms.len() != pts.len() || atoms.is_empty() {
            return Err("Bad ENDPTS list".into());
        }
        if is_node(d, node) {
            continue;
        }
        let kind = if attach.eq_ignore_ascii_case("ANY") {
            AttachKind::Variable
        } else {
            AttachKind::Multi
        };
        d.attachments.push(Attachment { node, atoms, kind })
    }
    sanitize(d);
    Ok(())
}

/// Subset of `ids` for Define Nickname: atoms flagged with an attachment
/// point symbol get a bonded `*` so the nickname knows where it attaches.
pub fn with_point_stars(d: &Doc, ids: &[usize]) -> Doc {
    let mut sub = d.subset(ids);
    for s in &d.symbols {
        if s.kind == crate::symbols::SymKind::Diamond {
            if let Some(k) = ids.iter().position(|&x| x == s.atom) {
                let j = sub.sprout(k, 1);
                sub.atoms[j].relabel("*")
            }
        }
    }
    sub
}

impl Editor {
    /// Structure ▸ Add Multi-Center / Variable Attachment for the selected
    /// atoms. The new node is selected, ready for a bond to be drawn from it.
    pub fn add_attachment(&mut self, kind: AttachKind) -> bool {
        let mut d = self.doc.clone();
        let atoms = self.selection.atom_set(&d);
        let Some(node) = add(&mut d, &atoms, kind) else {
            self.status = format!("{}: select at least two atoms", kind.name());
            return false;
        };
        self.cmds.action = Some(kind.name().into());
        self.change(d);
        self.selection = Default::default();
        self.selection.atoms = vec![node];
        self.status = format!("{} added; draw a bond from the * node", kind.name());
        true
    }
    /// Command availability: at least two selected atoms that are not nodes.
    pub fn can_attach(&self) -> bool {
        self.selection.atoms.iter().filter(|&&i| i < self.doc.atoms.len() && !is_node(&self.doc, i)).count() >= 2
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::hotkeys::{Hot, Table};
    use crate::sprout::{apply, Sprout};
    use eframe::egui::vec2;

    fn formula(d: &Doc) -> String {
        d.analyze().formula()
    }
    /// Fe with two Cp rings, each joined by a multicenter bond.
    fn ferrocene() -> Doc {
        let mut d = Doc::default();
        d.add(V::ZERO, "Fe");
        apply(&mut d, 0, Sprout::Cp).unwrap();
        apply(&mut d, 0, Sprout::Cp).unwrap();
        d
    }
    fn editor(d: Doc) -> Editor {
        let mut e = Editor {
            doc: d,
            ..Default::default()
        };
        e.keys.table = Table::builtin().clone();
        e
    }

    #[test]
    fn ferrocene_from_add_multicenter_command() {
        // Fe and two separately drawn Cp rings (aromatic bonds, one H each).
        let mut d = Doc::default();
        d.add(V::ZERO, "Fe");
        for dy in [-90., 90.] {
            let base = d.atoms.len();
            for k in 0..5 {
                d.add(vec2(0., dy) + V::angled(k as f32 * std::f32::consts::TAU / 5.) * 40., "C");
            }
            for k in 0..5 {
                d.link(base + k, base + (k + 1) % 5, 13)
            }
        }
        assert_eq!(d.groups().len(), 3);
        let mut e = editor(d);
        for ring in [1..6, 6..11] {
            e.selection = Default::default();
            e.selection.atoms = ring.collect();
            assert!(e.can_attach());
            assert!(e.add_attachment(AttachKind::Multi));
            let node = e.selection.atoms[0];
            assert_eq!(e.doc.atoms[node].e, "*");
            // The node sits at the ring centroid.
            let c = centroid_of(&e.doc, &of_node(&e.doc, node).unwrap().atoms).unwrap();
            assert!((e.doc.atoms[node].p - c).length() < 1e-3);
            let mut d = e.doc.clone();
            d.link(0, node, 1);
            e.change(d);
        }
        assert_eq!(e.doc.attachments.len(), 2);
        assert_eq!(formula(&e.doc), "C10H10Fe");
        assert_eq!(e.doc.groups().len(), 1, "one connected component");
        assert_eq!(e.doc.summary().0, "C10H10Fe");
        // A bond to a multicenter node is drawn to the centroid.
        let node = e.doc.attachments[0].node;
        let g = crate::bonds::Graph::new(&e.doc);
        let b = e.doc.find(0, node).unwrap();
        let marks = crate::bonds::bond_marks(&e.doc, &g, b, &|_| false);
        let reach = marks.iter().any(|m| matches!(m, crate::render::Mark::Line(p, q)
            if (*p - e.doc.atoms[node].p).length() < 1e-3 || (*q - e.doc.atoms[node].p).length() < 1e-3));
        assert!(reach);
        // Variable attachment needs two atoms that are not nodes.
        e.selection = Default::default();
        e.selection.atoms = vec![node, 1];
        assert!(!e.can_attach());
    }

    #[test]
    fn j_twice_on_iron_is_one_ferrocene() {
        let d = ferrocene();
        assert_eq!(d.attachments.len(), 2);
        assert_eq!(formula(&d), "C10H10Fe");
        assert_eq!(d.groups().len(), 1);
        for a in &d.attachments {
            assert_eq!(a.atoms.len(), 5);
            assert!(d.find(0, a.node).is_some(), "metal bonded to the node");
        }
        // One ring on each face; a third press does nothing.
        let ys: Vec<f32> = d.attachments.iter().map(|a| d.atoms[a.node].p.y).collect();
        assert!(ys[0] * ys[1] < 0.);
        let mut again = d.clone();
        assert!(apply(&mut again, 0, Sprout::Cp).is_none());
        // No warnings on the nodes or on the ring atoms the bonds pass.
        assert!(d.analyze().warnings.is_empty());
        let w = crate::warnings::check(&d);
        assert!(w.is_empty(), "{w:?}");
        // The arene ligand works the same way.
        let mut d = Doc::default();
        d.add(V::ZERO, "Cr");
        apply(&mut d, 0, Sprout::Arene).unwrap();
        apply(&mut d, 0, Sprout::Arene).unwrap();
        assert_eq!(formula(&d), "C12H12Cr");
        assert_eq!(d.groups().len(), 1);
    }

    #[test]
    fn j_on_terminal_carbon_makes_eta5_cp() {
        let mut e = editor(Doc::from_smiles("CC").unwrap());
        e.set_hot(Some(Hot::Atom(1)));
        assert!(e.hotkey_char('j'));
        let d = &e.doc;
        assert_eq!(d.attachments.len(), 1);
        let a = &d.attachments[0];
        assert_eq!(a.node, 1, "the atom became the node");
        assert_eq!(d.atoms[1].e, "*");
        assert_eq!(a.atoms.len(), 5);
        assert!(d.find(0, 1).is_some(), "still bonded to the parent");
        // CH3 on an eta-5 C5H5 ring: hydrogens follow the usual rules.
        assert_eq!(formula(d), "C6H8");
        assert_eq!(d.groups().len(), 1);
        // The ring is clear of the parent and the hotspot is on the node.
        assert!(a.atoms.iter().all(|&x| (d.atoms[x].p - d.atoms[0].p).length() > 0.7 * L));
        assert_eq!(e.hot(), Some(Hot::Atom(1)));
        // J: arene, hotspot at the far end of the bond too.
        let mut e = editor(Doc::from_smiles("CC").unwrap());
        e.set_hot(Some(Hot::Atom(1)));
        assert!(e.hotkey_char('J'));
        assert_eq!(formula(&e.doc), "C7H9");
        assert_eq!(e.hot(), Some(Hot::Atom(1)));
        assert_eq!(e.doc.attachments[0].atoms.len(), 6);
        // j on a node does nothing.
        let mut d = e.doc.clone();
        assert!(apply(&mut d, 1, Sprout::Cp).is_none());
    }

    #[test]
    fn cdxml_round_trip_keeps_attachments() {
        let mut d = ferrocene();
        d.attachments[1].kind = AttachKind::Variable;
        let text = d.cdxml();
        assert!(text.contains(r#"NodeType="MultiAttachment""#));
        assert!(text.contains(r#"NodeType="VariableAttachment""#));
        assert!(text.contains("AttachmentPointArray=\""));
        // One fragment holds metal, nodes and rings.
        assert_eq!(text.matches("<fragment").count(), 1);
        let back = Doc::parse(&text, "cdxml").unwrap();
        assert_eq!(back.attachments.len(), 2);
        assert_eq!(back.attachments[0].kind, AttachKind::Multi);
        assert_eq!(back.attachments[1].kind, AttachKind::Variable);
        // The variable ring gives up one hydrogen to its bond.
        assert_eq!(formula(&back), "C10H9Fe");
        assert_eq!(formula(&back), formula(&d));
        assert_eq!(back.groups().len(), 1);
        for a in &back.attachments {
            assert_eq!(back.atoms[a.node].e, "*");
            assert_eq!(a.atoms.len(), 5);
        }
    }

    #[test]
    fn mol_v3000_round_trip_and_v2000_degrade() {
        let d = ferrocene();
        let text = crate::v3000::write(&d).unwrap();
        assert_eq!(text.matches("ATTACH=ALL").count(), 2, "{text}");
        assert!(text.contains("ENDPTS=(5 "));
        assert!(text.lines().any(|l| l.starts_with("M  V30 ") && l.split(' ').nth(4) == Some("*")));
        assert!(text.lines().all(|l| l.len() <= 80));
        let back = Doc::parse(&text, "mol").unwrap();
        assert_eq!(back.attachments.len(), 2);
        assert_eq!(formula(&back), "C10H10Fe");
        assert_eq!(back.groups().len(), 1);
        // ATTACH=ANY reads as a variable attachment; long ENDPTS lists wrap.
        let mut v = Doc::from_smiles("c1ccccc1").unwrap();
        let ring: Vec<usize> = (0..6).collect();
        let node = add(&mut v, &ring, AttachKind::Variable).unwrap();
        let cl = v.add(v.atoms[node].p + vec2(120., 0.), "Cl");
        v.link(node, cl, 1);
        let text = crate::v3000::write(&v).unwrap();
        assert!(text.contains("ATTACH=ANY"));
        let back = Doc::parse(&text, "mol").unwrap();
        assert_eq!(back.attachments[0].kind, AttachKind::Variable);
        assert_eq!(formula(&back), formula(&v));
        assert_eq!(wrap_v30(&"x ".repeat(60)).lines().count(), 2);
        // V2000 leaves the nodes out and says so.
        let v2 = d.to_mol().unwrap();
        assert!(!v2.contains(" *  "));
        assert!(v2000_note(&d).is_some());
        assert!(v2000_note(&Doc::from_smiles("C").unwrap()).is_none());
        let plain = Doc::parse(&v2, "mol").unwrap();
        assert_eq!(formula(&plain), "C10H10Fe");
    }

    #[test]
    fn clean_up_leaves_attachments_alone() {
        let mut d = ferrocene();
        // A crooked substituent elsewhere is still cleaned.
        let a = d.add(vec2(300., 0.), "C");
        let b = d.add(vec2(310., 5.), "C");
        d.link(a, b, 1);
        let before = d.clone();
        d.cleanup(&[]).unwrap();
        for i in 0..before.atoms.len() - 2 {
            assert_eq!(d.atoms[i].p, before.atoms[i].p, "atom {i} moved");
        }
        assert!(((d.atoms[a].p - d.atoms[b].p).length() - d.bond_length()).abs() < 1.);
    }

    #[test]
    fn deleting_and_copying_keep_records_consistent() {
        let d = ferrocene();
        // Deleting a whole ring removes its node; indices shift.
        let mut x = d.clone();
        let ring = x.attachments[0].atoms.clone();
        x.remove(ring);
        assert_eq!(x.attachments.len(), 1);
        assert_eq!(x.atoms.len(), 7);
        assert_eq!(x.atoms[x.attachments[0].node].e, "*");
        assert!(x.attachments[0].atoms.iter().all(|&i| x.atoms[i].e == "C"));
        assert_eq!(formula(&x), "C5H5Fe");
        // Deleting one ring atom keeps the node over the rest.
        let mut y = d.clone();
        let one = y.attachments[1].atoms[0];
        y.remove(vec![one]);
        assert_eq!(y.attachments[1].atoms.len(), 4);
        // Copy and paste carry the attachments.
        let mut e = editor(d.clone());
        e.selection.atoms = (0..e.doc.atoms.len()).collect();
        e.copy();
        e.paste();
        assert_eq!(e.doc.attachments.len(), 4);
        assert_eq!(e.doc.groups().len(), 2);
        // Duplicate too.
        let s = crate::selection::Selection {
            atoms: (0..d.atoms.len()).collect(),
            ..Default::default()
        };
        let (dup, _) = crate::transform::duplicate(&d, &s, vec2(200., 0.));
        assert_eq!(dup.attachments.len(), 4);
        // Saved projects keep them; older files without the field load.
        let json = serde_json::to_string(&d).unwrap();
        let back = Doc::parse(&json, "bond").unwrap();
        assert_eq!(back.attachments, d.attachments);
        assert!(!serde_json::to_string(&Doc::from_smiles("C").unwrap()).unwrap().contains("attachments"));
        // Broken records are dropped on load.
        let mut bad = d.clone();
        bad.attachments.push(Attachment { node: 999, atoms: vec![1], kind: AttachKind::Multi });
        let back = Doc::parse(&serde_json::to_string(&bad).unwrap(), "bond").unwrap();
        assert_eq!(back.attachments.len(), 2);
    }

    #[test]
    fn moving_the_ring_moves_the_node() {
        let mut e = editor(ferrocene());
        let mut d = e.doc.clone();
        for &i in &d.attachments[0].atoms.clone() {
            d.atoms[i].p += vec2(30., 0.)
        }
        let node = d.attachments[0].node;
        let old = d.atoms[node].p;
        e.change(d);
        assert!((e.doc.atoms[node].p - old - vec2(30., 0.)).length() < 1e-3);
    }

    #[test]
    fn variable_attachment_bond_ends_on_the_ring_edge() {
        let mut d = Doc::from_smiles("c1ccccc1").unwrap();
        let ring: Vec<usize> = (0..6).collect();
        let node = add(&mut d, &ring, AttachKind::Variable).unwrap();
        let c = d.atoms[node].p;
        let me = d.add(c + vec2(150., 0.), "C");
        d.link(me, node, 1);
        let end = bond_end(&d, node, d.atoms[me].p).unwrap();
        let r = (end - c).length();
        let radius = (d.atoms[0].p - c).length();
        assert!(r > 0.5 * radius && r < 0.8 * radius, "{r} vs {radius}");
        // Formula: C6H5 + CH3 (the node adds nothing).
        assert_eq!(formula(&d), "C7H8");
        // Unbonded nodes show their * label, bonded ones do not.
        assert!(hidden(&d, node));
        let mut lone = Doc::from_smiles("c1ccccc1").unwrap();
        let n = add(&mut lone, &ring, AttachKind::Multi).unwrap();
        assert!(!hidden(&lone, n));
    }

    #[test]
    fn metallocene_templates_are_bonded() {
        let fc = crate::templates::palettes()
            .iter()
            .flat_map(|p| p.1.iter())
            .find(|x| x.0 == "Ferrocene")
            .unwrap()
            .1
            .clone();
        assert_eq!(fc.attachments.len(), 2);
        assert_eq!(formula(&fc), "C10H10Fe");
        assert_eq!(fc.groups().len(), 1);
    }

    #[test]
    fn point_flag_counts_as_star_for_nicknames() {
        let mut d = Doc::from_smiles("CCO").unwrap();
        crate::symbols::attach(&mut d, 0, crate::symbols::SymKind::Diamond, None);
        let sub = with_point_stars(&d, &[0, 1, 2]);
        assert_eq!(sub.atoms.iter().filter(|a| a.e == "*").count(), 1);
    }
}
