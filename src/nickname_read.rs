//! Labels defined by the file they are read from (R14-0).
//!
//! A ChemDraw (or Bondpaper) CDXML nickname node carries the structure of
//! its label inside it: an inner `<fragment>` whose
//! `ExternalConnectionPoint` nodes are the attachment points. When the
//! label is one this machine does not know (a residue of a monomer library
//! that is not installed here, a nickname defined on the writer's machine),
//! the reader used to keep the text only, and analysis read the atom as a
//! generic R: the document lost its formula and a residue no longer
//! counted as a residue of its chain.
//!
//! [`label_from_inner`] reads that inner structure as a two-point nickname
//! (the N side, or the side without the carbonyl, first) and registers it
//! for the rest of the session under the label, so the atom keeps its
//! label, its formula and its place in the chain, and is written back with
//! the same inner structure. The definitions are not the user's: they are
//! not listed with the user's nicknames and never saved to
//! `nicknames.json`. A `.bond` file written while a drawing uses one
//! carries the definition ([`bond_json`]) and registers it again when it
//! is opened ([`register_from_bond`]).
use crate::model::Doc;
use std::collections::{BTreeMap, HashMap};
use std::sync::{OnceLock, RwLock};

fn table() -> &'static RwLock<HashMap<String, &'static str>> {
    static T: OnceLock<RwLock<HashMap<String, &'static str>>> = OnceLock::new();
    T.get_or_init(Default::default)
}

/// The nickname SMILES a read document defined for `name`.
pub fn lookup(name: &str) -> Option<&'static str> {
    let t = table().read().unwrap();
    if t.is_empty() {
        return None;
    }
    t.get(name).copied()
}

/// Registers `smiles` as the structure of label `name`, unless the label
/// already has one (a built-in, user or library nickname, or an earlier
/// file's definition, which stays).
fn register(name: &str, smiles: &str) -> bool {
    if crate::nicknames::nickname(name).is_some() || crate::model::element(name).is_some() {
        return false;
    }
    {
        let mut t = table().write().unwrap();
        if t.len() >= 10_000 || t.contains_key(name) {
            return false;
        }
        t.insert(name.to_string(), Box::leak(smiles.to_string().into_boxed_str()));
    }
    crate::labels::forget_cache();
    true
}

/// The label of CDXML nickname/fragment node `n` when the label is unknown
/// here but the node holds its structure with two attachment points (a
/// residue joined on both sides): the structure is registered and the
/// label returned. `None` for anything else, which the reader handles as
/// before.
pub fn label_from_inner(n: roxmltree::Node) -> Option<String> {
    if !matches!(n.attribute("NodeType"), Some("Nickname" | "Fragment")) || crate::cdxml_compat::ports(n) != 2 {
        return None;
    }
    let label = crate::cdxml_compat::text_label(n)?;
    if label.chars().count() > 24 || crate::model::element(&label).is_some() || crate::labels::parse(&label).expansion.is_some() {
        return None;
    }
    let frag = n.children().find(|c| c.has_tag_name("fragment"))?;
    let smiles = inner_smiles(frag)?;
    if register(&label, &smiles) || lookup(&label).is_some() {
        Some(label)
    } else {
        None
    }
}

/// The two-point nickname SMILES of an inner fragment: plain element atoms
/// and two attachment points, each with one bond.
fn inner_smiles(frag: roxmltree::Node) -> Option<String> {
    let text = &frag.document().input_text()[frag.range()];
    let d = Doc::parse(&format!("<CDXML><page>{text}</page></CDXML>"), "cdxml").ok()?;
    let stars: Vec<usize> = (0..d.atoms.len()).filter(|&i| d.atoms[i].e == "*").collect();
    if stars.len() != 2 || d.atoms.len() < 3 || d.atoms.len() > 400 {
        return None;
    }
    if d.atoms.iter().any(|a| a.e != "*" && (crate::model::element(&a.e).is_none() || crate::model::special(&a.e))) {
        return None;
    }
    let neighbor = |s: usize| -> Option<usize> {
        let mut nb = d.bonds.iter().filter(|b| b.0 == s || b.1 == s).map(|b| b.0 + b.1 - s);
        let x = nb.next()?;
        nb.next().is_none().then_some(x)
    };
    let (a, b) = (neighbor(stars[0])?, neighbor(stars[1])?);
    // The first point is the residue's N side (peptides) or, failing that,
    // the side that is not an acyl carbon; else the order the file has.
    let acyl = |i: usize| {
        d.bonds
            .iter()
            .any(|x| (x.0 == i || x.1 == i) && d.atoms[x.0 + x.1 - i].e == "O" && crate::model::bond_order(x.2) == 2.)
    };
    let swap = match (d.atoms[a].e == "N", d.atoms[b].e == "N") {
        (false, true) => true,
        (true, false) => false,
        _ => acyl(a) && !acyl(b),
    };
    let (r1, r2) = if swap { (stars[1], stars[0]) } else { (stars[0], stars[1]) };
    let mut m = d.clone();
    // A nickname structure has no stereo (R19-P: Bondpaper's own label
    // fragments carry the residue's wedges now).
    for b in &mut m.bonds {
        if matches!(b.2, 4 | 5 | 15 | 16) {
            b.2 = 1
        }
    }
    m.atoms[r1].map = 1;
    m.atoms[r2].map = 2;
    // Written from the first point, so its `*` comes first in the text.
    let order: Vec<usize> = std::iter::once(r1).chain((0..m.atoms.len()).filter(|&i| i != r1)).collect();
    let s = crate::nicknames::write(&m.subset(&order)).ok()?;
    if s.find("[*:1]")? > s.find("[*:2]")? {
        return None;
    }
    let s = s.replace("[*:1]", "*").replace("[*:2]", "*");
    let back = crate::nicknames::parse(&s).ok()?;
    (back.atoms.iter().filter(|a| a.e == "*").count() == 2).then_some(s)
}

/// Key of the definitions in a `.bond` file.
const KEY: &str = "label_structures";

/// The `.bond` text of `d`: its JSON, with the structures of the labels it
/// uses that a read file defined.
pub fn bond_json(d: &Doc) -> Result<String, String> {
    let defs = defs(d);
    if defs.is_empty() {
        return serde_json::to_string_pretty(d).map_err(|e| e.to_string());
    }
    let mut v = serde_json::to_value(d).map_err(|e| e.to_string())?;
    if let Some(o) = v.as_object_mut() {
        o.insert(KEY.into(), serde_json::to_value(defs).map_err(|e| e.to_string())?);
    }
    serde_json::to_string_pretty(&v).map_err(|e| e.to_string())
}

/// Registers the label structures a `.bond` file carries (each checked as
/// a two-point nickname first).
pub fn register_from_bond(text: &str) {
    if !text.contains(KEY) {
        return;
    }
    #[derive(serde::Deserialize)]
    struct Defs {
        #[serde(default)]
        label_structures: BTreeMap<String, String>,
    }
    let Ok(defs) = serde_json::from_str::<Defs>(text) else { return };
    register_defs(&defs.label_structures);
}

/// The structures of the labels `d` uses that a read file defined (label →
/// two-star nickname SMILES).
pub fn defs(d: &Doc) -> BTreeMap<String, String> {
    d.atoms.iter().filter_map(|a| lookup(&a.e).map(|s| (a.e.clone(), s.to_string()))).collect()
}

/// Registers label structures (from a `.bond` file or a crash-recovery
/// snapshot), each checked as a two-point nickname first.
pub fn register_defs(defs: &BTreeMap<String, String>) {
    for (name, smiles) in defs.iter().take(10_000) {
        let ok = crate::labels::storable(name)
            && name.chars().count() <= 24
            && smiles.len() <= 4000
            && crate::nicknames::parse(smiles).is_ok_and(|d| d.atoms.iter().filter(|a| a.e == "*").count() == 2);
        if ok {
            register(name, smiles);
        }
    }
}
