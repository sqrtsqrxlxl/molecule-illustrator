//! What a ChemDraw `<chemicalproperty>` said about its caption (R11-L).
//!
//! A linked caption made in Bondpaper describes its whole molecule. One read
//! from ChemDraw can describe a part of it: a residue caption of a peptide
//! lists only that residue's atoms and bonds in `BasisObjects`, and carries
//! `Name="Residue"` and `ChemicalPropertyIsActive`. ChemDraw routes bonds
//! and places the caption by that basis, so writing the whole molecule back
//! changes the drawing ChemDraw shows (a ring-closure bond of a cyclic
//! peptide went through the ring instead of around the residues).
//!
//! [`Chem`] keeps the basis (atoms, bonds by their end atoms, and whether
//! the molecule's fragment was listed), the `Name`, `ChemicalPropertyType`
//! and `ChemicalPropertyIsActive` as read. The basis follows edits: members
//! that are deleted drop out, the rest stay ([`remap`]); a caption whose
//! listed atoms are all gone is deleted with them, and the basis is never
//! widened to the whole molecule. Captions made in Bondpaper have no `Chem`
//! and keep their whole-molecule basis.
use crate::{linked::Link, model::Doc};
use serde::{Deserialize, Serialize};
use std::collections::HashMap;

/// One object of a property's basis.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Serialize, Deserialize)]
pub enum Member {
    Atom(usize),
    /// A bond by its end atoms (lower index first).
    Bond(usize, usize),
    /// The fragment that holds the molecule.
    Fragment,
}

/// The `<chemicalproperty>` of a caption read from ChemDraw.
#[derive(Clone, Debug, Default, PartialEq, Serialize, Deserialize)]
#[serde(default)]
pub struct Chem {
    /// `BasisObjects` in the file's order.
    pub basis: Vec<Member>,
    /// `Name` (ChemDraw writes "Residue" on residue captions).
    #[serde(skip_serializing_if = "Option::is_none")]
    pub name: Option<String>,
    /// `ChemicalPropertyIsActive`; `None` when the file did not state it.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub active: Option<bool>,
    /// `ChemicalPropertyType` as read.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub kind: Option<u32>,
    /// `Link::auto` when read: while Auto-update is unchanged, the stated
    /// `ChemicalPropertyIsActive` is written back.
    pub auto: bool,
    /// The basis was the whole molecule (every atom and bond of it): it
    /// keeps following the molecule as it is edited, as a caption made in
    /// Bondpaper does; `basis` then only says whether the fragment was
    /// listed.
    #[serde(skip_serializing_if = "std::ops::Not::not")]
    pub whole: bool,
}

/// Most basis members kept per caption (a guard for hand-edited files).
const MAX_MEMBERS: usize = 20_000;

fn yes_no(v: Option<&str>) -> Option<bool> {
    match v?.trim() {
        "yes" | "true" | "1" => Some(true),
        "no" | "false" | "0" => Some(false),
        _ => None,
    }
}

/// Bonds and fragments of the page by id, for [`read`].
pub struct Ids<'a> {
    bonds: HashMap<&'a str, (&'a str, &'a str)>,
    fragments: std::collections::HashSet<&'a str>,
}
impl<'a> Ids<'a> {
    pub fn new(root: roxmltree::Node<'a, 'a>) -> Self {
        let mut bonds = HashMap::new();
        let mut fragments = std::collections::HashSet::new();
        for n in root.descendants().filter(|n| n.is_element()) {
            let Some(id) = n.attribute("id") else { continue };
            if n.has_tag_name("b") {
                if let (Some(b), Some(e)) = (n.attribute("B"), n.attribute("E")) {
                    bonds.entry(id).or_insert((b, e));
                }
            } else if n.has_tag_name("fragment") && !n.parent_element().is_some_and(|p| p.has_tag_name("n")) {
                fragments.insert(id);
            }
        }
        Self { bonds, fragments }
    }
}

/// The `Chem` of property element `c` (`None` for a property Bondpaper
/// wrote for a caption of its own), with the basis resolved through `map`
/// (node ids to atoms).
pub fn read(c: roxmltree::Node, d: &Doc, ids: &Ids, map: &HashMap<&str, usize>, auto: bool) -> Option<Chem> {
    if c.attribute("BondpaperProperty").is_some() && c.attribute("BondpaperBasis").is_none() {
        return None;
    }
    let mut basis = vec![];
    for id in c.attribute("BasisObjects").unwrap_or("").split_whitespace() {
        let m = if let Some(&a) = map.get(id) {
            Member::Atom(a)
        } else if let Some(&(b, e)) = ids.bonds.get(id) {
            let (Some(&x), Some(&y)) = (map.get(b), map.get(e)) else { continue };
            if x == y {
                continue;
            }
            Member::Bond(x.min(y), x.max(y))
        } else if ids.fragments.contains(id) {
            Member::Fragment
        } else {
            continue;
        };
        if !basis.contains(&m) && basis.len() < MAX_MEMBERS {
            basis.push(m)
        }
    }
    // A basis of the whole molecule follows the molecule.
    let whole = basis.iter().find_map(|m| match *m {
        Member::Atom(a) => Some(a),
        _ => None,
    });
    let whole = whole.is_some_and(|a| {
        let comp = d.component(a);
        comp.iter().all(|i| basis.contains(&Member::Atom(*i)))
            && d.bonds.iter().filter(|b| comp.contains(&b.0)).all(|b| basis.contains(&Member::Bond(b.0.min(b.1), b.0.max(b.1))))
    });
    if whole {
        basis.retain(|m| *m == Member::Fragment)
    }
    Some(Chem {
        whole,
        basis,
        name: c.attribute("Name").map(|s| s.chars().filter(|c| !c.is_control()).take(256).collect()),
        active: yes_no(c.attribute("ChemicalPropertyIsActive")),
        kind: c.attribute("ChemicalPropertyType").and_then(|v| v.trim().parse().ok()),
        auto,
    })
}

/// The atoms of `l`'s basis that exist in `d`, or its whole molecule when
/// the basis lists none (ChemDraw's reference box for `PositioningOffset`).
pub fn atoms(d: &Doc, l: &Link) -> Vec<usize> {
    let mut v: Vec<usize> = l
        .chem
        .iter()
        .flat_map(|c| &c.basis)
        .filter_map(|m| match *m {
            Member::Atom(i) if i < d.atoms.len() => Some(i),
            _ => None,
        })
        .collect();
    if v.is_empty() && l.anchor < d.atoms.len() {
        v = d.component(l.anchor)
    }
    v.sort_unstable();
    v.dedup();
    v
}

/// `BasisObjects` ids of a kept basis: atoms (`i + 2`), bonds by `bond_id`
/// and the fragment of the anchor (a whole-molecule basis: the molecule as
/// it is now); `None` without a kept basis or when nothing of it is left.
pub fn ids(d: &Doc, l: &Link, bond_id: &dyn Fn(usize, usize) -> Option<usize>, fragment: Option<usize>) -> Option<Vec<usize>> {
    let c = l.chem.as_ref()?;
    let mut v = vec![];
    let whole: Vec<Member> = if c.whole && l.anchor < d.atoms.len() {
        let mut comp = d.component(l.anchor);
        comp.sort_unstable();
        let bonds = d.bonds.iter().filter(|b| comp.binary_search(&b.0).is_ok()).map(|b| Member::Bond(b.0.min(b.1), b.0.max(b.1)));
        comp.iter().map(|&i| Member::Atom(i)).chain(bonds).collect()
    } else {
        vec![]
    };
    for m in c.basis.iter().filter(|m| **m == Member::Fragment && c.whole).chain(&whole).chain(c.basis.iter().filter(|_| !c.whole)) {
        let id = match *m {
            Member::Atom(i) if i < d.atoms.len() => Some(i + 2),
            Member::Bond(a, b) if a < d.atoms.len() && b < d.atoms.len() => bond_id(a, b),
            Member::Fragment => fragment.filter(|&f| f != 0),
            _ => None,
        };
        if let Some(id) = id.filter(|id| !v.contains(id)) {
            v.push(id)
        }
    }
    (!v.is_empty()).then_some(v)
}

/// Maps the basis of `l` through `f` (old atom to new atom); members whose
/// atoms do not map, and bonds that `bond` says are gone, drop out.
pub fn remap(l: &mut Link, f: &dyn Fn(usize) -> Option<usize>, bond: &dyn Fn(usize, usize) -> bool) {
    let Some(c) = l.chem.as_mut() else { return };
    c.basis = c
        .basis
        .iter()
        .filter_map(|m| match *m {
            Member::Atom(i) => f(i).map(Member::Atom),
            Member::Bond(a, b) => {
                let (x, y) = (f(a)?, f(b)?);
                (x != y && bond(x, y)).then_some(Member::Bond(x.min(y), x.max(y)))
            }
            Member::Fragment => Some(Member::Fragment),
        })
        .fold(vec![], |mut v, m| {
            if !v.contains(&m) {
                v.push(m)
            }
            v
        });
}

/// Whether the kept basis lists atoms.
pub fn has_atoms(l: &Link) -> bool {
    l.chem.as_ref().is_some_and(|c| c.basis.iter().any(|m| matches!(m, Member::Atom(_))))
}
/// Whether the kept basis has no atoms left.
pub fn emptied(l: &Link) -> bool {
    l.chem.is_some() && !has_atoms(l)
}

/// The first atom of the kept basis (the anchor a residue caption follows).
pub fn first_atom(l: &Link) -> Option<usize> {
    l.chem.as_ref()?.basis.iter().find_map(|m| match *m {
        Member::Atom(i) => Some(i),
        _ => None,
    })
}

/// Removes atoms `ids` from a document being read and keeps each linked
/// caption on its own atoms (`Doc::remove` leaves the links to
/// `linked::after_edit`, which needs the old indices; a reader has no old
/// document, so the anchors would point at whichever atom moved into their
/// place).
pub fn remove_atoms(d: &mut Doc, mut ids: Vec<usize>) {
    crate::attach::removal(d, &mut ids);
    ids.sort_unstable();
    ids.dedup();
    if ids.is_empty() {
        return;
    }
    let n = d.atoms.len();
    let f = |i: usize| -> Option<usize> { (i < n && ids.binary_search(&i).is_err()).then(|| i - ids.partition_point(|&x| x < i)) };
    let mut gone = vec![];
    for (k, note) in d.notes.iter_mut().enumerate() {
        let Some(l) = note.2.link.as_mut() else { continue };
        let had_atoms = has_atoms(l);
        // Bonds between kept atoms stay (only removed atoms take bonds away).
        remap(l, &f, &|_, _| true);
        match f(l.anchor).or_else(|| first_atom(l)) {
            Some(a) if !(had_atoms && emptied(l)) => l.anchor = a,
            _ => gone.push(k),
        }
    }
    for k in gone {
        d.notes[k].2.link = None
    }
    d.remove(ids)
}

/// Drops basis members that point outside `d` (file validation).
pub fn sanitize(d: &mut Doc) {
    let n = d.atoms.len();
    let bonds: std::collections::HashSet<(usize, usize)> = d.bonds.iter().map(|b| (b.0.min(b.1), b.0.max(b.1))).collect();
    for note in &mut d.notes {
        let Some(c) = note.2.link.as_mut().and_then(|l| l.chem.as_mut()) else { continue };
        c.basis.truncate(MAX_MEMBERS);
        c.basis.retain(|m| match *m {
            Member::Atom(i) => i < n,
            Member::Bond(a, b) => bonds.contains(&(a.min(b), a.max(b))),
            Member::Fragment => true,
        });
        if let Some(s) = c.name.as_mut() {
            *s = s.chars().filter(|c| !c.is_control()).take(256).collect()
        }
    }
}
