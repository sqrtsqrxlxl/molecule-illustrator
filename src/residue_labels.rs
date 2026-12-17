//! Label alignment inside contracted residue nicknames (R8-4).
//!
//! A ChemDraw peptide keeps each residue ("Cys", "Tyr") as a nickname node
//! whose inner fragment holds the residue's atoms, and those atoms carry
//! their own label `<t>`: Vasopressin Peptides has 36 backbone "NH" labels
//! stacked Below. Bondpaper keeps the residue as one labeled atom and
//! writes the inner fragment from its own expansion, so those `<t>`
//! attributes were lost. Here the aligned inner labels are kept per residue
//! atom (`DocDisplay::inner_labels`, matched by element and order within
//! the residue) and written back on the inner atoms.
use crate::{model::*, textfmt::LabelAlign};
use serde::{Deserialize, Serialize};
use std::collections::HashMap;

/// An aligned label inside the residue drawn at `atom`: the `nth` atom of
/// `element` in the residue's fragment, with its text and alignment.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct InnerLabel {
    pub atom: usize,
    pub element: String,
    pub nth: usize,
    pub text: String,
    pub align: LabelAlign,
}

fn element_of(n: roxmltree::Node) -> Option<&'static str> {
    if n.attribute("NodeType").is_some_and(|t| t != "Element") {
        return None;
    }
    let z: usize = n.attribute("Element").unwrap_or("6").trim().parse().ok()?;
    crate::elements::ELEMENTS.iter().find(|e| e.1 == z).map(|e| e.0)
}

fn align_of(t: roxmltree::Node) -> Option<LabelAlign> {
    Some(match t.attribute("LabelAlignment")? {
        "Left" => LabelAlign::Left,
        "Right" => LabelAlign::Right,
        "Center" => LabelAlign::Center,
        "Above" => LabelAlign::Above,
        "Below" => LabelAlign::Below,
        _ => return None,
    })
}

/// Reads the aligned inner labels of every residue node Bondpaper kept as
/// one labeled atom.
pub fn read(root: roxmltree::Node, d: &mut Doc, map: &HashMap<&str, usize>) {
    for n in root.descendants().filter(|n| n.has_tag_name("n")) {
        let Some(&i) = n.attribute("id").and_then(|id| map.get(id)) else { continue };
        if i >= d.atoms.len() || !crate::labels::is_label(d, i) {
            continue;
        }
        let Some(frag) = n.children().find(|c| c.has_tag_name("fragment")) else { continue };
        // Inner nodes mapped to drawing atoms mean the residue was expanded.
        if frag.children().any(|x| x.has_tag_name("n") && x.attribute("id").is_some_and(|id| map.contains_key(id))) {
            continue;
        }
        let mut seen: HashMap<&str, usize> = HashMap::new();
        for x in frag.children().filter(|x| x.has_tag_name("n")) {
            let Some(e) = element_of(x) else { continue };
            let nth = *seen.get(e).unwrap_or(&0);
            seen.insert(e, nth + 1);
            let Some(t) = x.children().find(|c| c.has_tag_name("t")) else { continue };
            let Some(align) = align_of(t) else { continue };
            let text: String = t.descendants().filter(|y| y.is_text()).filter_map(|y| y.text()).collect();
            let text = text.trim();
            if text.is_empty() || text.chars().count() > 16 {
                continue;
            }
            d.display.inner_labels.push(InnerLabel {
                atom: i,
                element: e.to_string(),
                nth,
                text: text.to_string(),
                align,
            })
        }
    }
    prune(d)
}

/// Drops entries Bondpaper's own expansion of the residue has no atom for
/// (an explicit hydrogen of ChemDraw's fragment), so what is kept is what
/// is written back.
fn prune(d: &mut Doc) {
    if d.display.inner_labels.is_empty() {
        return;
    }
    let Some((e, origin)) = crate::labels::expand_all(d) else {
        d.display.inner_labels.clear();
        return;
    };
    let n = d.atoms.len();
    let count = |j: usize, el: &str| {
        std::iter::once(j)
            .chain((n..e.atoms.len()).filter(|&x| origin[x] == j))
            .filter(|&x| e.atoms[x].e == el)
            .count()
    };
    d.display.inner_labels.retain(|l| l.nth < count(l.atom, &l.element));
}

/// Counts atoms of each element while a residue's inner fragment is
/// written, and gives the kept label `<t>` of each.
pub struct Writer<'a> {
    labels: Vec<&'a InnerLabel>,
    seen: HashMap<String, usize>,
}
impl<'a> Writer<'a> {
    pub fn new(d: &'a Doc, atom: usize) -> Self {
        Self {
            labels: d.display.inner_labels.iter().filter(|l| l.atom == atom).collect(),
            seen: HashMap::new(),
        }
    }
    /// The `<t>` child for the next inner atom (element `e`, at `p`).
    pub fn next(&mut self, e: &str, p: &str) -> String {
        let nth = self.seen.entry(e.to_string()).or_insert(0);
        let k = *nth;
        *nth += 1;
        match self.labels.iter().find(|l| l.element == e && l.nth == k) {
            Some(l) => {
                let mut tmp = Doc::default();
                let a = tmp.add(emath::Vec2::ZERO, e);
                tmp.atoms[a].label_fmt.align = l.align;
                format!(
                    r#"<t p="{p}"{}><s font="3" size="10" face="96">{}</s></t>"#,
                    crate::cdxml_attrs::label_t_attrs(&tmp.atoms[a]),
                    crate::files::escape(&l.text)
                )
            }
            None => String::new(),
        }
    }
}

/// Drops the inner labels of atom `i` when its label is replaced.
pub fn relabeled(d: &mut Doc, i: usize) {
    d.display.inner_labels.retain(|l| l.atom != i);
}

/// Drops the inner labels of atoms that no longer carry a residue or other
/// abbreviation label (an edit made them plain atoms), so what is kept is
/// what the writer can place.
pub fn sync(d: &mut Doc) {
    if d.display.inner_labels.is_empty() {
        return;
    }
    let atoms = &d.atoms;
    d.display.inner_labels.retain(|l| {
        atoms
            .get(l.atom)
            .is_some_and(|a| crate::labels::custom(&a.e) || crate::nicknames::nickname(&a.e).is_some())
    });
}

/// Keeps the inner labels on their residue after atom `i` is removed.
pub fn atom_removed(d: &mut Doc, i: usize) {
    d.display.inner_labels.retain(|l| l.atom != i);
    for l in &mut d.display.inner_labels {
        if l.atom > i {
            l.atom -= 1
        }
    }
}

/// The inner labels and kept residue tags (R7-1) of the atoms a subset
/// keeps (`index` maps old atoms to new), so a copied residue keeps them.
pub fn copy(src: &Doc, index: &[Option<usize>], dst: &mut Doc) {
    let at = |i: usize| index.get(i).copied().flatten();
    for l in &src.display.inner_labels {
        if let Some(atom) = at(l.atom) {
            dst.display.inner_labels.push(InnerLabel { atom, ..l.clone() })
        }
    }
    for t in &src.display.tags {
        if let Some(atom) = at(t.atom) {
            dst.display.tags.push(crate::cdxml_attrs::KeptTag { atom, ..t.clone() })
        }
    }
}

/// Adds the inner labels and residue tags of pasted `clip`, whose atoms
/// start at `offset` in `d`.
pub fn pasted(d: &mut Doc, clip: &Doc, offset: usize) {
    let n = clip.atoms.len();
    let labels: Vec<InnerLabel> = clip
        .display
        .inner_labels
        .iter()
        .filter(|l| l.atom < n)
        .map(|l| InnerLabel { atom: l.atom + offset, ..l.clone() })
        .collect();
    d.display.inner_labels.extend(labels);
    let tags: Vec<_> = clip
        .display
        .tags
        .iter()
        .filter(|t| t.atom < n)
        .map(|t| crate::cdxml_attrs::KeptTag { atom: t.atom + offset, ..t.clone() })
        .collect();
    d.display.tags.extend(tags);
    d.display.inner_labels.truncate(20000);
    d.display.tags.truncate(20000);
}

/// Drops entries that point nowhere (file validation).
pub fn sanitize(d: &mut Doc) {
    let n = d.atoms.len();
    d.display
        .inner_labels
        .retain(|l| l.atom < n && l.nth < 5000 && l.text.chars().count() <= 16 && l.element.len() <= 3);
    d.display.inner_labels.truncate(20000);
}

#[cfg(test)]
mod tests {
    use crate::model::*;

    const XML: &str = r#"<CDXML BondLength="30"><page><fragment>
<n id="10" p="0 0" NodeType="Fragment"><fragment id="11"><n id="12" p="0 0" Element="7"><t p="0 0" LabelJustification="Left" LabelAlignment="Below"><s font="3" size="10" face="96">NH</s></t></n><n id="13" p="10 0"/><n id="14" p="20 0"/><n id="15" p="25 -8" Element="8"/><n id="16" p="20 12" Element="16"/><n id="17" p="30 0" NodeType="ExternalConnectionPoint"/><n id="18" p="-10 0" NodeType="ExternalConnectionPoint"/><b B="12" E="13"/><b B="13" E="14"/><b B="14" E="15" Order="2"/><b B="13" E="16"/><b B="14" E="17"/><b B="12" E="18"/></fragment><t p="0 0"><s font="3" size="10" face="96">Cys</s></t></n>
<n id="20" p="30 0" NodeType="Fragment"><fragment id="21"><n id="22" p="30 0" Element="7"><t p="30 0" LabelAlignment="Below"><s>NH</s></t></n><n id="23" p="40 0"/><n id="24" p="50 0"/><n id="25" p="55 -8" Element="8"/><n id="26" p="40 12" Element="16"/><n id="27" p="0 0" NodeType="ExternalConnectionPoint"/><b B="22" E="23"/><b B="23" E="24"/><b B="24" E="25" Order="2"/><b B="23" E="26"/><b B="22" E="27"/></fragment><t p="30 0"><s font="3" size="10" face="96">Cys</s></t></n>
<b B="10" E="20"/></fragment></page></CDXML>"#;

    #[test]
    fn stacked_inner_labels_survive_cdxml_and_cdx() {
        let d = Doc::parse(XML, "cdxml").unwrap();
        assert_eq!(d.atoms.len(), 2, "residues kept as labels");
        assert_eq!(d.display.inner_labels.len(), 2);
        let xml = d.cdxml();
        assert_eq!(xml.matches(r#"LabelAlignment="Below""#).count(), 2, "{xml}");
        let back = Doc::parse(&xml, "cdxml").unwrap();
        assert_eq!(back.display.inner_labels, d.display.inner_labels);
        let cdx = Doc::from_cdx(&d.to_cdx().unwrap()).unwrap();
        assert_eq!(cdx.display.inner_labels, d.display.inner_labels);
        // The .bond file keeps them; removing a residue drops its entry.
        let json = serde_json::to_string(&d).unwrap();
        assert_eq!(Doc::parse(&json, "bond").unwrap().display.inner_labels, d.display.inner_labels);
        let mut e = d.clone();
        e.remove(vec![0]);
        assert_eq!(e.display.inner_labels.len(), 1);
        assert_eq!(e.display.inner_labels[0].atom, 0);
    }
}
