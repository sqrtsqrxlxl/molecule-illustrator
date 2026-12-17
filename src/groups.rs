//! Object groups (WP4). A group lists the objects it contains by index; a
//! nested group points at its enclosing group through `parent`. Clicking a
//! member of a plain group selects just that member, double-clicking selects
//! the whole (outermost) group, and members of an integral group always
//! select together.
use crate::{editor::Editor, model::Doc, selection::Selection};
use serde::{Deserialize, Serialize};

#[derive(Clone, Copy, PartialEq, Eq, Debug)]
pub enum Kind {
    Atom,
    Note,
    Figure,
    Arrow,
}
pub const KINDS: [Kind; 4] = [Kind::Atom, Kind::Note, Kind::Figure, Kind::Arrow];

#[derive(Clone, Default, PartialEq, Serialize, Deserialize, Debug)]
#[serde(default)]
pub struct Group {
    /// Every object of the group, including the members of nested groups.
    pub atoms: Vec<usize>,
    pub notes: Vec<usize>,
    pub figures: Vec<usize>,
    pub arrows: Vec<usize>,
    /// Index of the enclosing group.
    pub parent: Option<usize>,
    /// Integral groups select and move as one unit.
    pub integral: bool,
    /// Kept attributes, annotations and object tags of the ChemDraw group
    /// this was read as (`crate::resave`, R10-2).
    #[serde(default, skip_serializing_if = "crate::resave::no_keep")]
    pub keep: u64,
}
impl Group {
    pub fn list(&self, k: Kind) -> &Vec<usize> {
        match k {
            Kind::Atom => &self.atoms,
            Kind::Note => &self.notes,
            Kind::Figure => &self.figures,
            Kind::Arrow => &self.arrows,
        }
    }
    fn list_mut(&mut self, k: Kind) -> &mut Vec<usize> {
        match k {
            Kind::Atom => &mut self.atoms,
            Kind::Note => &mut self.notes,
            Kind::Figure => &mut self.figures,
            Kind::Arrow => &mut self.arrows,
        }
    }
    pub fn len(&self) -> usize {
        KINDS.iter().map(|&k| self.list(k).len()).sum()
    }
    pub fn has(&self, k: Kind, i: usize) -> bool {
        self.list(k).contains(&i)
    }
    /// True when every member of `other` is a member of `self`.
    fn covers(&self, other: &Group) -> bool {
        KINDS
            .iter()
            .all(|&k| other.list(k).iter().all(|i| self.has(k, *i)))
    }
    pub fn selection(&self) -> Selection {
        Selection {
            atoms: self.atoms.clone(),
            notes: self.notes.clone(),
            figures: self.figures.clone(),
            arrows: self.arrows.clone(),
            ..Default::default()
        }
    }
    fn from_selection(s: &Selection, integral: bool) -> Self {
        let sorted = |v: &Vec<usize>| {
            let mut v = v.clone();
            v.sort_unstable();
            v.dedup();
            v
        };
        Self {
            atoms: sorted(&s.atoms),
            notes: sorted(&s.notes),
            figures: sorted(&s.figures),
            arrows: sorted(&s.arrows),
            parent: None,
            integral,
            keep: 0,
        }
    }
}

/// Objects of each kind in `s`.
fn members(s: &Selection, k: Kind) -> &Vec<usize> {
    match k {
        Kind::Atom => &s.atoms,
        Kind::Note => &s.notes,
        Kind::Figure => &s.figures,
        Kind::Arrow => &s.arrows,
    }
}

/// Removes group `g`; its children move up to its parent.
fn drop_group(d: &mut Doc, g: usize) {
    let parent = d.groups[g].parent;
    d.groups.remove(g);
    for x in &mut d.groups {
        x.parent = match x.parent {
            Some(p) if p == g => parent,
            Some(p) if p > g => Some(p - 1),
            p => p,
        }
    }
}

/// Call before objects of kind `k` at the sorted indices `removed` are
/// deleted: members are dropped, later indices shift down, and groups left
/// empty disappear.
pub fn forget(d: &mut Doc, k: Kind, removed: &[usize]) {
    if k == Kind::Arrow {
        // Stoichiometry grids follow their arrow (R4-2).
        crate::stoich::arrows_removed(d, removed)
    }
    // Stored ChemDraw reaction steps follow their arrow and captions.
    crate::cdxml_compat::objects_removed(d, k, removed);
    crate::annotate::forget(d, k, removed);
    if d.groups.is_empty() || removed.is_empty() {
        return;
    }
    for g in &mut d.groups {
        let list = g.list_mut(k);
        list.retain(|i| removed.binary_search(i).is_err());
        for i in list.iter_mut() {
            *i -= removed.partition_point(|r| r < i)
        }
    }
    while let Some(g) = d.groups.iter().position(|g| g.len() == 0) {
        drop_group(d, g)
    }
}

/// Removes object `i` of kind `k` from the document, keeping groups valid.
pub fn remove_object(d: &mut Doc, k: Kind, i: usize) {
    forget(d, k, &[i]);
    match k {
        Kind::Atom => d.remove(vec![i]),
        Kind::Note => {
            d.notes.remove(i);
        }
        Kind::Figure => {
            d.figures.remove(i);
        }
        Kind::Arrow => {
            d.arrows.remove(i);
        }
    }
}

/// Objects of kind `k` were reordered: the object at old index `i` is now at
/// `new_of_old[i]`.
pub fn permute(d: &mut Doc, k: Kind, new_of_old: &[usize]) {
    if k == Kind::Arrow {
        crate::stoich::arrows_permuted(d, new_of_old)
    }
    crate::cdxml_compat::objects_permuted(d, k, new_of_old);
    crate::annotate::permuted(d, k, new_of_old);
    for g in &mut d.groups {
        for i in g.list_mut(k).iter_mut() {
            if let Some(&n) = new_of_old.get(*i) {
                *i = n
            }
        }
        g.list_mut(k).sort_unstable()
    }
}

/// Smallest group holding object `i` of kind `k`.
pub fn innermost(d: &Doc, k: Kind, i: usize) -> Option<usize> {
    (0..d.groups.len())
        .filter(|&g| d.groups[g].has(k, i))
        .min_by_key(|&g| d.groups[g].len())
}

/// Outermost group holding object `i` of kind `k`.
pub fn outermost(d: &Doc, k: Kind, i: usize) -> Option<usize> {
    let mut g = innermost(d, k, i)?;
    let mut guard = 0;
    while let Some(p) = d.groups[g].parent.filter(|&p| p < d.groups.len()) {
        g = p;
        guard += 1;
        if guard > d.groups.len() {
            break;
        }
    }
    Some(g)
}

/// The outermost integral group enclosing object `i`, if any.
fn integral_unit(d: &Doc, k: Kind, i: usize) -> Option<usize> {
    let mut g = innermost(d, k, i)?;
    let mut found = None;
    for _ in 0..=d.groups.len() {
        if d.groups[g].integral {
            found = Some(g)
        }
        match d.groups[g].parent.filter(|&p| p < d.groups.len()) {
            Some(p) => g = p,
            None => break,
        }
    }
    found
}

fn add_all(s: &mut Selection, g: &Group) {
    for k in KINDS {
        let list = match k {
            Kind::Atom => &mut s.atoms,
            Kind::Note => &mut s.notes,
            Kind::Figure => &mut s.figures,
            Kind::Arrow => &mut s.arrows,
        };
        for &i in g.list(k) {
            if !list.contains(&i) {
                list.push(i)
            }
        }
        list.sort_unstable()
    }
}

/// Grows `s` so that any member of an integral group brings the whole group.
pub fn expand(d: &Doc, s: &mut Selection) {
    if d.groups.is_empty() {
        return;
    }
    let mut extra = vec![];
    for k in KINDS {
        let mut ids = members(s, k).clone();
        if k == Kind::Atom {
            for &b in &s.bonds {
                if let Some(bond) = d.bonds.get(b) {
                    ids.extend([bond.0, bond.1])
                }
            }
        }
        for i in ids {
            if let Some(g) = integral_unit(d, k, i) {
                extra.push(g)
            }
        }
    }
    for g in extra {
        add_all(s, &d.groups[g])
    }
}

/// The whole outermost group containing any object of `s`, or None.
pub fn whole_group(d: &Doc, s: &Selection) -> Option<Selection> {
    let k = KINDS.into_iter().find(|&k| !members(s, k).is_empty())?;
    let g = outermost(d, k, members(s, k)[0])?;
    Some(d.groups[g].selection())
}

/// Carry the groups wholly inside selection `s` into its cropped copy
/// `out`, whose atoms are `atoms` (sorted) and whose notes, figures and
/// arrows are those of `s` in selection order.
pub fn crop(src: &Doc, s: &Selection, atoms: &[usize], out: &mut Doc) {
    if src.groups.is_empty() {
        return;
    }
    let index = |k: Kind, i: usize| match k {
        Kind::Atom => atoms.binary_search(&i).ok(),
        _ => members(s, k).iter().position(|&x| x == i),
    };
    let mut kept: Vec<Option<usize>> = vec![None; src.groups.len()];
    for (g, group) in src.groups.iter().enumerate() {
        let mut copy = Group {
            integral: group.integral,
            ..Default::default()
        };
        let whole = KINDS.iter().all(|&k| {
            group.list(k).iter().all(|&i| match index(k, i) {
                Some(n) => {
                    copy.list_mut(k).push(n);
                    true
                }
                None => false,
            })
        });
        if whole && copy.len() > 0 {
            for k in KINDS {
                copy.list_mut(k).sort_unstable()
            }
            kept[g] = Some(out.groups.len());
            out.groups.push(copy)
        }
    }
    // Parents: the nearest enclosing group that was copied too.
    for (g, group) in src.groups.iter().enumerate() {
        let Some(new) = kept[g] else { continue };
        let mut p = group.parent;
        let mut guard = 0;
        while let Some(x) = p.filter(|&x| x < src.groups.len()) {
            if kept[x].is_some() || guard > src.groups.len() {
                break;
            }
            p = src.groups[x].parent;
            guard += 1
        }
        out.groups[new].parent = p.and_then(|x| kept.get(x).copied().flatten())
    }
}

/// After pasting `clip` (its objects appended after `base`'s), add its
/// groups with shifted indices.
pub fn pasted(d: &mut Doc, clip: &Doc, base: &Doc) {
    let first = d.groups.len();
    for g in &clip.groups {
        let shift = |v: &Vec<usize>, by: usize| v.iter().map(|i| i + by).collect();
        d.groups.push(Group {
            atoms: shift(&g.atoms, base.atoms.len()),
            notes: shift(&g.notes, base.notes.len()),
            figures: shift(&g.figures, base.figures.len()),
            arrows: shift(&g.arrows, base.arrows.len()),
            parent: g.parent.map(|p| p + first),
            integral: g.integral,
            // A pasted copy is a new group (R10-2).
            keep: 0,
        })
    }
    sanitize(d)
}

/// Drop group members that do not exist, broken parents and empty groups
/// (files written by hand or by older versions).
pub fn sanitize(d: &mut Doc) {
    let counts = [d.atoms.len(), d.notes.len(), d.figures.len(), d.arrows.len()];
    let n = d.groups.len();
    for g in &mut d.groups {
        for (k, &count) in KINDS.iter().zip(&counts) {
            let list = g.list_mut(*k);
            list.retain(|&i| i < count);
            list.sort_unstable();
            list.dedup()
        }
        if g.parent.is_some_and(|p| p >= n) {
            g.parent = None
        }
    }
    // Break parent cycles.
    for g in 0..n {
        let mut seen = vec![false; n];
        let mut x = g;
        seen[x] = true;
        while let Some(p) = d.groups[x].parent {
            if seen[p] {
                d.groups[x].parent = None;
                break;
            }
            seen[p] = true;
            x = p
        }
    }
    while let Some(g) = d.groups.iter().position(|g| g.len() == 0) {
        drop_group(d, g)
    }
}

impl Doc {
    /// Groups the objects of `s` (whole structures). Groups fully inside the
    /// new one become its children; it becomes a child of the smallest
    /// existing group that contains it.
    pub fn make_group(&mut self, s: &Selection, integral: bool) -> Option<usize> {
        let mut all = s.normalized(self);
        let mut atoms = vec![];
        for &i in &all.atoms {
            for j in self.component(i) {
                if !atoms.contains(&j) {
                    atoms.push(j)
                }
            }
        }
        all.atoms = atoms;
        let new = Group::from_selection(&all, integral);
        if new.len() == 0 || self.groups.iter().any(|g| g.covers(&new) && new.covers(g)) {
            return None;
        }
        let idx = self.groups.len();
        let parent = (0..idx)
            .filter(|&g| self.groups[g].covers(&new))
            .min_by_key(|&g| self.groups[g].len());
        for g in 0..idx {
            if new.covers(&self.groups[g]) && self.groups[g].parent == parent {
                self.groups[g].parent = Some(idx)
            }
        }
        self.groups.push(Group { parent, ..new });
        Some(idx)
    }
    /// Removes the outermost groups touched by `s` (one level).
    pub fn ungroup(&mut self, s: &Selection) -> usize {
        let s = s.normalized(self);
        let touched: Vec<usize> = (0..self.groups.len())
            .filter(|&g| {
                KINDS
                    .iter()
                    .any(|&k| members(&s, k).iter().any(|&i| self.groups[g].has(k, i)))
            })
            .collect();
        let tops: Vec<usize> = touched
            .iter()
            .copied()
            .filter(|&g| !self.groups[g].parent.is_some_and(|p| touched.contains(&p)))
            .collect();
        for &g in tops.iter().rev() {
            drop_group(self, g)
        }
        tops.len()
    }
}

impl Editor {
    pub fn group_selection(&mut self, integral: bool) {
        let mut d = self.doc.clone();
        match d.make_group(&self.selection, integral) {
            Some(g) => {
                self.selection = d.groups[g].selection();
                self.change(d)
            }
            None => self.status = "These objects are already grouped".into(),
        }
    }
    pub fn ungroup_selection(&mut self) {
        let mut d = self.doc.clone();
        if d.ungroup(&self.selection) == 0 {
            self.status = "The selection is not grouped".into()
        } else {
            self.change(d)
        }
    }
    /// True when the selection touches a group.
    pub fn selection_grouped(&self) -> bool {
        let s = self.selection.normalized(&self.doc);
        KINDS.iter().any(|&k| {
            members(&s, k)
                .iter()
                .any(|&i| innermost(&self.doc, k, i).is_some())
        })
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{captions::Caption, editor::Editor};
    use emath::vec2;

    fn two_molecules() -> Editor {
        let mut e = Editor {
            doc: Doc::from_smiles("CCO.CN").unwrap(),
            ..Default::default()
        };
        e.doc
            .notes
            .push(Caption::plain(vec2(0., 200.), "label".into()));
        e
    }

    #[test]
    fn group_nest_ungroup_and_old_files() {
        let mut e = two_molecules();
        // Grouping one atom groups its whole structure plus the caption.
        e.selection = Selection {
            atoms: vec![0],
            notes: vec![0],
            ..Default::default()
        };
        e.group_selection(false);
        assert_eq!(e.doc.groups.len(), 1);
        assert_eq!(e.doc.groups[0].atoms, [0, 1, 2]);
        assert_eq!(e.doc.groups[0].notes, [0]);
        // Nest: group + the other molecule.
        e.selection = Selection::all(&e.doc);
        e.group_selection(false);
        assert_eq!(e.doc.groups.len(), 2);
        assert_eq!(e.doc.groups[0].parent, Some(1));
        assert_eq!(outermost(&e.doc, Kind::Atom, 0), Some(1));
        assert_eq!(innermost(&e.doc, Kind::Atom, 0), Some(0));
        // Ungroup removes one level.
        e.ungroup_selection();
        assert_eq!(e.doc.groups.len(), 1);
        assert_eq!(e.doc.groups[0].parent, None);
        assert_eq!(e.doc.groups[0].atoms, [0, 1, 2]);
        // Saved and reloaded.
        let json = serde_json::to_string(&e.doc).unwrap();
        let back: Doc = serde_json::from_str(&json).unwrap();
        assert_eq!(back.groups, e.doc.groups);
        // Documents without groups keep loading.
        let mut v: serde_json::Value = serde_json::from_str(&json).unwrap();
        v.as_object_mut().unwrap().remove("groups");
        let old: Doc = serde_json::from_value(v).unwrap();
        assert!(old.groups.is_empty());
    }

    #[test]
    fn deletion_keeps_group_indices_valid() {
        let mut e = two_molecules();
        e.selection = Selection {
            atoms: vec![3],
            ..Default::default()
        };
        e.group_selection(false);
        assert_eq!(e.doc.groups[0].atoms, [3, 4]);
        let mut d = e.doc.clone();
        d.remove(vec![0]);
        assert_eq!(d.groups[0].atoms, [2, 3]);
        d.remove(vec![2, 3]);
        assert!(d.groups.is_empty(), "an emptied group disappears");
    }

    #[test]
    fn integral_groups_select_as_a_unit() {
        let mut e = two_molecules();
        e.selection = Selection {
            atoms: vec![0],
            notes: vec![0],
            ..Default::default()
        };
        e.group_selection(true);
        e.selection = Default::default();
        // Clicking the caption selects the whole integral group.
        let at = e.doc.notes[0].layout(e.doc.style).0.center().to_vec2();
        let (_, s) = e.select_drag(at, at, false);
        assert_eq!(s.atoms, [0, 1, 2]);
        assert_eq!(s.notes, [0]);
        // A plain group: click selects the member only.
        let mut e = two_molecules();
        e.selection = Selection {
            atoms: vec![0],
            notes: vec![0],
            ..Default::default()
        };
        e.group_selection(false);
        let at = e.doc.notes[0].layout(e.doc.style).0.center().to_vec2();
        let (_, s) = e.select_drag(at, at, false);
        assert_eq!(s.notes, [0]);
        assert!(s.atoms.is_empty());
        // Double-click selects the whole group.
        let s = crate::transform::double_click(&e, at).unwrap();
        assert_eq!(s.atoms, [0, 1, 2]);
        assert_eq!(s.notes, [0]);
    }

    #[test]
    fn copy_paste_keeps_groups_and_bad_files_are_cleaned() {
        let mut e = two_molecules();
        e.selection = Selection {
            atoms: vec![0],
            notes: vec![0],
            ..Default::default()
        };
        e.group_selection(true);
        e.selection = Selection::all(&e.doc);
        e.group_selection(false);
        assert_eq!(e.doc.groups.len(), 2);
        // Copy everything and paste: the copy has its own nested groups.
        e.selection = Selection::all(&e.doc);
        e.copy();
        e.paste();
        let d = &e.doc;
        assert_eq!(d.groups.len(), 4);
        assert_eq!(d.groups[2].atoms, [5, 6, 7]);
        assert_eq!(d.groups[2].notes, [1]);
        assert!(d.groups[2].integral);
        assert_eq!(d.groups[2].parent, Some(3));
        assert_eq!(d.groups[3].atoms, [5, 6, 7, 8, 9]);
        // Copying only part of a group copies no group.
        e.selection = Selection {
            atoms: vec![8, 9],
            ..Default::default()
        };
        e.copy();
        assert!(e.clip.groups.is_empty());
        // Out-of-range members, bad parents and cycles from a file are dropped.
        let mut v = serde_json::to_value(&e.doc).unwrap();
        v["groups"][0]["atoms"] = serde_json::json!([0, 1, 999]);
        v["groups"][1]["parent"] = serde_json::json!(0);
        v["groups"][2]["atoms"] = serde_json::json!([999]);
        v["groups"][2]["notes"] = serde_json::json!([]);
        let d = Doc::parse(&v.to_string(), "bond").unwrap();
        assert_eq!(d.groups.len(), 3);
        assert_eq!(d.groups[0].atoms, [0, 1]);
        assert!(d.groups.iter().all(|g| g.parent.is_none_or(|p| p < 3)));
        let mut e = Editor {
            doc: d,
            ..Default::default()
        };
        e.selection.atoms = vec![0];
        let _ = whole_group(&e.doc, &e.selection);
        expand(&e.doc, &mut e.selection);
    }
}
