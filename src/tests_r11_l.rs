//! R11-L: linked captions and residues keep ChemDraw's `<chemicalproperty>`
//! exactly.
//!
//! [`compare_props`] pairs every `<chemicalproperty>` of an original with
//! the resave's by the caption it shows (`ChemicalPropertyDisplayID`
//! through the objects `tests_r9_r::compare_docs` paired) and compares
//! `Name`, `ChemicalPropertyType`, `ChemicalPropertyIsActive`,
//! `PositioningType`, `PositioningOffset` and `BasisObjects` as the set of
//! paired objects (atoms by position, bonds by their ends, fragments by
//! their atoms). The gated corpus test runs it over every CDXML ChemDraw
//! installs, through CDXML and through CDX (nothing is copied from those
//! files); the fixtures here are written by hand.
use crate::model::Doc;
use crate::tests_r9_r::{chemdraw_dir, compare_docs, parse, resaves, same, walk};
use std::collections::{BTreeMap, BTreeSet, HashMap};

/// The direct children `<n>` of a fragment.
fn frag_nodes<'a>(f: roxmltree::Node<'a, 'a>) -> Vec<roxmltree::Node<'a, 'a>> {
    f.children().filter(|c| c.has_tag_name("n")).collect()
}

/// The `<chemicalproperty>` elements of `d`.
fn props<'a>(d: &'a roxmltree::Document<'a>) -> Vec<roxmltree::Node<'a, 'a>> {
    d.descendants().filter(|n| n.has_tag_name("chemicalproperty")).collect()
}

/// Differences of the `<chemicalproperty>` elements of `out` from those of
/// `orig`, and how many `orig` has.
pub fn compare_props(orig: &str, out: &str) -> (usize, Vec<String>) {
    let (a, b) = (parse(orig), parse(out));
    let (_, m) = compare_docs(&a, &b);
    let ids = &m.ids;
    // Resave elements by id (drawn objects only: fonts and colours have ids too).
    let page_b = b.root_element().children().find(|n| n.has_tag_name("page"));
    let by_id_b: HashMap<&str, roxmltree::Node> = page_b
        .into_iter()
        .flat_map(|p| p.descendants())
        .filter(|n| matches!(n.tag_name().name(), "n" | "b" | "fragment" | "t" | "group" | "graphic"))
        .filter_map(|n| Some((n.attribute("id")?, n)))
        .collect();
    let page_a = a.root_element().children().find(|n| n.has_tag_name("page"));
    let by_id_a: HashMap<&str, roxmltree::Node> = page_a
        .into_iter()
        .flat_map(|p| p.descendants())
        .filter(|n| matches!(n.tag_name().name(), "n" | "b" | "fragment" | "t" | "group" | "graphic"))
        .filter_map(|n| Some((n.attribute("id")?, n)))
        .collect();
    // An original object as the resave's object it became.
    let mapped = |id: &str| -> String {
        if let Some(j) = ids.get(id) {
            return j.clone();
        }
        match by_id_a.get(id) {
            Some(f) if f.has_tag_name("fragment") => {
                let parents: BTreeSet<&str> = frag_nodes(*f)
                    .iter()
                    .filter_map(|n| ids.get(n.attribute("id")?))
                    .filter_map(|j| by_id_b.get(j.as_str()))
                    .filter_map(|n| n.parent_element().filter(|p| p.has_tag_name("fragment")))
                    .filter_map(|p| p.attribute("id"))
                    .collect();
                match parents.len() {
                    1 => parents.into_iter().next().unwrap_or_default().to_string(),
                    _ => format!("?fragment {id}"),
                }
            }
            Some(n) => format!("?{} {id}", n.tag_name().name()),
            None => format!("?missing {id}"),
        }
    };
    let (pa, pb) = (props(&a), props(&b));
    let mut diffs = vec![];
    let mut used = std::collections::HashSet::new();
    for p in &pa {
        let display = p.attribute("ChemicalPropertyDisplayID").unwrap_or("").trim();
        let Some(target) = ids.get(display) else {
            diffs.push("caption lost".into());
            continue;
        };
        let Some(q) = pb.iter().find(|q| q.attribute("ChemicalPropertyDisplayID").map(str::trim) == Some(target.as_str()) && !used.contains(&q.id())) else {
            diffs.push("property lost".into());
            continue;
        };
        used.insert(q.id());
        for k in ["Name", "ChemicalPropertyIsActive", "PositioningType"] {
            if p.attribute(k).map(str::trim) != q.attribute(k).map(str::trim) {
                diffs.push(format!("{k} {:?}->{:?}", p.attribute(k), q.attribute(k)))
            }
        }
        for k in ["ChemicalPropertyType", "PositioningOffset"] {
            let ok = match (p.attribute(k), q.attribute(k)) {
                (None, None) => true,
                (Some(x), y) => same(x.trim(), y.map(str::trim)),
                _ => false,
            };
            if !ok {
                diffs.push(format!("{k} {:?}->{:?}", p.attribute(k), q.attribute(k)))
            }
        }
        let want: BTreeSet<String> = p.attribute("BasisObjects").unwrap_or("").split_whitespace().map(mapped).collect();
        let got: BTreeSet<String> = q.attribute("BasisObjects").unwrap_or("").split_whitespace().map(String::from).collect();
        if want != got {
            if std::env::var_os("R11_L_DEBUG").is_some() {
                eprintln!("basis of {display}: missing {:?} extra {:?}", want.difference(&got).collect::<Vec<_>>(), got.difference(&want).collect::<Vec<_>>())
            }
            let missing = want.difference(&got).count();
            let extra = got.difference(&want).count();
            diffs.push(format!("BasisObjects -{missing} +{extra}"))
        }
    }
    if pb.len() > pa.len() {
        diffs.push(format!("properties {}->{}", pa.len(), pb.len()))
    }
    (pa.len(), diffs)
}

/// Every installed ChemDraw CDXML, resaved by Bondpaper as CDXML and as
/// CDX: every `<chemicalproperty>` comes back the same (skipped without
/// ChemDraw). With `R11_L_REPORT` set, the per-file differences are
/// written there.
#[test]
fn chemdraw_corpus_keeps_every_chemical_property() {
    let Some(dir) = chemdraw_dir() else { return };
    let mut files = vec![];
    walk(&dir, &mut files);
    files.sort();
    let (mut total, mut differing, mut with) = (0, 0, 0);
    let mut kinds: BTreeMap<String, usize> = BTreeMap::new();
    let mut report = String::new();
    for p in &files {
        let Ok(orig) = std::fs::read_to_string(p) else { continue };
        if !orig.contains("chemicalproperty") {
            continue;
        }
        with += 1;
        let (xml, back) = match resaves(&orig) {
            Ok(x) => x,
            Err(e) => {
                report += &format!("{}: error {e}\n", p.display());
                differing += 1;
                continue;
            }
        };
        for (path, out) in [("cdxml", &xml), ("cdx", &back)] {
            let (n, d) = compare_props(&orig, out);
            if path == "cdxml" {
                total += n
            }
            if !d.is_empty() {
                report += &format!("{} ({path}): {d:?}\n", p.strip_prefix(&dir).unwrap_or(p).display());
            }
            differing += d.len();
            for x in d {
                let key = x.split(' ').next().unwrap_or("").to_string();
                *kinds.entry(format!("{path}: {key}")).or_default() += 1
            }
        }
    }
    let summary = format!("{total} chemical properties in {with} of {} files; {differing} differences (CDXML and CDX) {kinds:?}\n", files.len());
    if let Some(out) = std::env::var_os("R11_L_REPORT") {
        std::fs::write(out, format!("{summary}{report}")).unwrap();
    }
    println!("{summary}{report}");
    assert_eq!(differing, 0, "{summary}{report}");
}

// ------------------------------------------------------------------ fixtures
//
// Written by hand in ChemDraw's CDXML vocabulary.

/// Three residues closed into a ring by a `Connectivity="Cyclic"` bond, each
/// with a residue caption whose basis is that residue's own atoms and bonds
/// (the shape of a cyclic peptide drawn in ChemDraw), plus a molecule-wide
/// name caption whose basis is the fragment and its atoms.
pub const PEPTIDE: &str = r#"<?xml version="1.0" encoding="UTF-8"?>
<CDXML BondLength="14.4" LabelFont="3" CaptionFont="3"><fonttable><font id="3" charset="iso-8859-1" name="Arial"/></fonttable><page id="1" BoundingBox="0 0 540 720">
<fragment id="10" Z="1">
<n id="11" p="100 100" Z="2"/>
<n id="12" p="112.47 107.2" Z="3"/>
<n id="13" p="124.94 100" Z="4" Element="8"><t p="121.47 103.6"><s font="3" size="10" face="96">O</s></t></n>
<n id="14" p="112.47 121.6" Z="5" Element="7" NumHydrogens="1"><t p="109 125.2"><s font="3" size="10" face="96">NH</s></t></n>
<n id="15" p="124.94 128.8" Z="6"/>
<n id="16" p="137.41 121.6" Z="7"/>
<n id="17" p="137.41 107.2" Z="8" Element="8"><t p="133.94 110.8"><s font="3" size="10" face="96">O</s></t></n>
<n id="18" p="149.88 128.8" Z="9" Element="7" NumHydrogens="1"><t p="146.4 132.4"><s font="3" size="10" face="96">NH</s></t></n>
<n id="19" p="149.88 143.2" Z="10"/>
<n id="20" p="137.41 150.4" Z="11"/>
<n id="21" p="162.35 150.4" Z="12"/>
<b id="31" Z="13" B="11" E="12"/>
<b id="32" Z="14" B="12" E="13" Order="2"/>
<b id="33" Z="15" B="12" E="14"/>
<b id="34" Z="16" B="14" E="15"/>
<b id="35" Z="17" B="15" E="16"/>
<b id="36" Z="18" B="16" E="17" Order="2"/>
<b id="37" Z="19" B="16" E="18"/>
<b id="38" Z="20" B="18" E="19"/>
<b id="39" Z="21" B="19" E="20"/>
<b id="40" Z="22" B="19" E="21"/>
<b id="41" Z="23" B="20" E="11" Connectivity="Cyclic"/>
</fragment>
<t id="50" p="112.47 180" Z="24" CaptionJustification="Center" Justification="Center"><s font="3" size="10" face="0">Gly</s></t>
<t id="51" p="131.2 190" Z="25" CaptionJustification="Center" Justification="Center"><s font="3" size="10" face="0">Ala</s></t>
<t id="52" p="149.88 200" Z="26" CaptionJustification="Center" Justification="Center"><s font="3" size="10" face="0">Val</s></t>
<t id="53" p="40 60" Z="27"><s font="3" size="10" face="0">cyclo-peptide</s></t>
<chemicalproperty id="60" ChemicalPropertyDisplayID="50" Name="Residue" ChemicalPropertyIsActive="yes" ChemicalPropertyType="0" PositioningType="offset" PositioningOffset="0 65.6" BasisObjects="11 12 13 31 32"/>
<chemicalproperty id="61" ChemicalPropertyDisplayID="51" Name="Residue" ChemicalPropertyIsActive="yes" ChemicalPropertyType="0" PositioningType="offset" PositioningOffset="-1.2 75.8" BasisObjects="14 15 16 17 34 35 36"/>
<chemicalproperty id="62" ChemicalPropertyDisplayID="52" Name="Residue" ChemicalPropertyIsActive="yes" ChemicalPropertyType="0" PositioningType="offset" PositioningOffset="0.03 61.9" BasisObjects="18 19 20 21 38 39 40"/>
<chemicalproperty ChemicalPropertyDisplayID="53" ChemicalPropertyType=" 1" PositioningType="absolute" PositioningOffset="40 60" BasisObjects="10 11 12 13 14 15 16 17 18 19 20 21"/>
</page></CDXML>"#;

fn editor(doc: Doc) -> crate::editor::Editor {
    crate::editor::Editor { doc, ..Default::default() }
}

fn both(xml: &str) -> (String, String) {
    let (out, back) = resaves(xml).unwrap();
    for x in [&out, &back] {
        let (n, d) = compare_props(xml, x);
        assert_eq!(n, 4);
        assert_eq!(d, Vec::<String>::new(), "{x}");
    }
    (out, back)
}

/// The property elements of `xml` by the text of the caption they show.
fn by_caption(xml: &str) -> BTreeMap<String, BTreeMap<String, String>> {
    let doc = parse(xml);
    let mut out = BTreeMap::new();
    for p in doc.descendants().filter(|n| n.has_tag_name("chemicalproperty")) {
        let id = p.attribute("ChemicalPropertyDisplayID").unwrap_or("");
        let Some(t) = doc.descendants().find(|n| n.has_tag_name("t") && n.attribute("id") == Some(id)) else { continue };
        let text: String = t.descendants().filter(|x| x.is_text()).filter_map(|x| x.text()).collect();
        out.insert(text, p.attributes().map(|a| (a.name().to_string(), a.value().to_string())).collect());
    }
    out
}

/// The atoms (by position) and bonds (by end positions) a property lists.
fn basis_places(xml: &str, caption: &str) -> BTreeSet<String> {
    let doc = parse(xml);
    let props = by_caption(xml);
    let pos = |id: &str| doc.descendants().find(|n| n.has_tag_name("n") && n.attribute("id") == Some(id)).and_then(|n| n.attribute("p")).map(|p| crate::tests_r9_r::nums(p).iter().map(|x| format!("{:.1}", x)).collect::<Vec<_>>().join(","));
    props[caption]["BasisObjects"]
        .split_whitespace()
        .map(|id| {
            let e = doc.descendants().find(|n| n.attribute("id") == Some(id) && matches!(n.tag_name().name(), "n" | "b" | "fragment")).unwrap();
            match e.tag_name().name() {
                "n" => format!("n {}", pos(id).unwrap()),
                "b" => {
                    let mut v = [pos(e.attribute("B").unwrap()).unwrap(), pos(e.attribute("E").unwrap()).unwrap()];
                    v.sort();
                    format!("b {}-{}", v[0], v[1])
                }
                t => t.to_string(),
            }
        })
        .collect()
}

#[test]
fn residue_properties_come_back_as_read() {
    let (out, back) = both(PEPTIDE);
    for x in [&out, &back] {
        let p = by_caption(x);
        assert!(p.contains_key("Gly"), "{p:?} {x}");
        assert_eq!(p["Gly"]["Name"], "Residue");
        assert_eq!(p["Gly"]["ChemicalPropertyIsActive"], "yes");
        assert_eq!(p["Gly"]["ChemicalPropertyType"], "0");
        assert_eq!(p["Gly"]["BasisObjects"].split_whitespace().count(), 5);
        assert_eq!(p["Ala"]["BasisObjects"].split_whitespace().count(), 7);
        // The name caption had no IsActive and lists its fragment.
        assert!(!p["cyclo-peptide"].contains_key("ChemicalPropertyIsActive"), "{x}");
        assert_eq!(p["cyclo-peptide"]["ChemicalPropertyType"], "1");
        assert!(basis_places(x, "cyclo-peptide").contains("fragment"));
    }
    // A Bondpaper file of the read document keeps the same.
    let d = Doc::parse(PEPTIDE, "cdxml").unwrap();
    let bond = serde_json::to_string(&d).unwrap();
    let again: Doc = serde_json::from_str(&bond).unwrap();
    assert_eq!(by_caption(&again.cdxml()), by_caption(&d.cdxml()));
}

#[test]
fn a_moved_peptide_keeps_its_residue_bases() {
    let mut d = Doc::parse(PEPTIDE, "cdxml").unwrap();
    let before = by_caption(&d.cdxml());
    let places = basis_places(&d.cdxml(), "Ala");
    let mut e = editor(d.clone());
    let mut moved = d.clone();
    for a in &mut moved.atoms {
        a.p += emath::vec2(30., -12.);
    }
    for n in &mut moved.notes {
        n.0 += emath::vec2(30., -12.);
    }
    e.change(moved);
    d = e.doc.clone();
    let xml = d.cdxml();
    let after = by_caption(&xml);
    for c in ["Gly", "Ala", "Val"] {
        assert_eq!(after[c]["Name"], "Residue");
        assert_eq!(after[c]["BasisObjects"].split_whitespace().count(), before[c]["BasisObjects"].split_whitespace().count(), "{c}");
        // Moved with the residue: the same offset from it.
        assert!(same(&before[c]["PositioningOffset"], Some(&after[c]["PositioningOffset"])), "{c}: {} -> {}", before[c]["PositioningOffset"], after[c]["PositioningOffset"]);
    }
    let shifted: BTreeSet<String> = basis_places(&xml, "Ala");
    assert_eq!(shifted.len(), places.len());
    assert_ne!(shifted, places);
}

#[test]
fn deleting_a_residue_atom_drops_only_that_atom_from_its_basis() {
    let d = Doc::parse(PEPTIDE, "cdxml").unwrap();
    let mut e = editor(d.clone());
    // The Ala carbonyl oxygen (node 17, the seventh atom read).
    let o = 6;
    assert_eq!(d.atoms[o].e, "O");
    let mut cut = d.clone();
    cut.remove(vec![o]);
    e.change(cut);
    let xml = e.doc.cdxml();
    let p = by_caption(&xml);
    // Ala lost the oxygen and its double bond; the others are unchanged.
    assert_eq!(p["Ala"]["BasisObjects"].split_whitespace().count(), 5, "{xml}");
    assert_eq!(p["Gly"]["BasisObjects"].split_whitespace().count(), 5);
    assert_eq!(p["Val"]["BasisObjects"].split_whitespace().count(), 7);
    for c in ["Gly", "Ala", "Val"] {
        assert_eq!(p[c]["Name"], "Residue");
        assert_eq!(p[c]["ChemicalPropertyIsActive"], "yes");
    }
    // Never widened to the whole molecule.
    let all = e.doc.atoms.len() + e.doc.bonds.len();
    assert!(p["Ala"]["BasisObjects"].split_whitespace().count() < all);
    // Through CDX too.
    let cdx = crate::savefmt::encode(&e.doc, "cdx", true, "").unwrap();
    let back = crate::cdx::to_cdxml(&cdx).unwrap();
    assert_eq!(by_caption(&back)["Ala"]["BasisObjects"].split_whitespace().count(), 5);
}

#[test]
fn copied_and_pasted_residues_keep_their_own_bases() {
    let d = Doc::parse(PEPTIDE, "cdxml").unwrap();
    let mut e = editor(d.clone());
    e.selection.atoms = (0..d.atoms.len()).collect();
    e.selection.notes = (0..d.notes.len()).collect();
    e.copy();
    e.paste();
    let xml = e.doc.cdxml();
    let doc = parse(&xml);
    let props: Vec<_> = doc.descendants().filter(|n| n.has_tag_name("chemicalproperty")).collect();
    assert_eq!(props.len(), 8, "{xml}");
    // Each pasted residue lists the pasted atoms, not the originals: the
    // two Ala properties name disjoint objects of the same size.
    let ala: Vec<BTreeSet<&str>> = props
        .iter()
        .filter(|p| {
            let id = p.attribute("ChemicalPropertyDisplayID").unwrap();
            doc.descendants().any(|t| t.has_tag_name("t") && t.attribute("id") == Some(id) && t.descendants().any(|x| x.text() == Some("Ala")))
        })
        .map(|p| p.attribute("BasisObjects").unwrap().split_whitespace().collect())
        .collect();
    assert_eq!(ala.len(), 2);
    assert_eq!(ala[0].len(), 7);
    assert_eq!(ala[1].len(), 7);
    assert!(ala[0].is_disjoint(&ala[1]));
    for p in &props {
        if p.attribute("Name") == Some("Residue") {
            assert!(p.attribute("BasisObjects").unwrap().split_whitespace().count() <= 7)
        }
    }
}

/// Linked captions made in Bondpaper are unchanged: the whole molecule,
/// no Name, active as Auto-update says.
#[test]
fn bondpaper_linked_captions_keep_todays_basis() {
    let mut d = Doc::default();
    let a = d.add(emath::vec2(0., 0.), "C");
    let b = d.add(emath::vec2(30., 0.), "C");
    let c = d.add(emath::vec2(45., 26.), "O");
    d.link(a, b, 1);
    d.link(b, c, 1);
    let mut e = editor(d);
    e.toggle_analysis(crate::linked::Prop::Formula);
    e.toggle_analysis(crate::linked::Prop::Name);
    let xml = e.doc.cdxml();
    let doc = parse(&xml);
    let props: Vec<_> = doc.descendants().filter(|n| n.has_tag_name("chemicalproperty")).collect();
    assert_eq!(props.len(), 2);
    for p in props {
        assert_eq!(p.attribute("BasisObjects").unwrap().split_whitespace().count(), 5);
        assert!(p.attribute("Name").is_none());
    }
    assert!(e.doc.notes.iter().all(|n| n.2.link.as_ref().is_some_and(|l| l.chem.is_none())));
}

/// A port that the reader removes (an expanded one-port group) comes before
/// the linked atoms: the caption still names its own atoms (round-10 note).
#[test]
fn removing_ports_on_reading_keeps_each_anchor_on_its_atom() {
    let xml = r#"<CDXML BondLength="14.4"><page id="1">
<fragment id="2" Z="1">
<n id="3" p="100 100" NodeType="Fragment"><fragment id="4"><n id="5" p="100 100" Element="8"/><n id="6" p="90 100" NodeType="ExternalConnectionPoint"/><b id="7" B="5" E="6"/></fragment><t p="97 103"><s font="3" size="10" face="96">OH</s></t></n>
<n id="8" p="112.47 107.2"/><n id="9" p="124.94 100"/><n id="10" p="137.41 107.2" Element="7"/>
<b id="11" B="3" E="8"/><b id="12" B="8" E="9"/><b id="13" B="9" E="10"/>
</fragment>
<t id="20" p="130 140"><s font="3" size="10" face="0">tail</s></t>
<chemicalproperty id="21" ChemicalPropertyDisplayID="20" Name="Residue" ChemicalPropertyIsActive="yes" ChemicalPropertyType="0" BasisObjects="9 10 13"/>
</page></CDXML>"#;
    let d = Doc::parse(xml, "cdxml").unwrap();
    let l = d.notes[0].2.link.as_ref().unwrap();
    // Node 9 is a carbon; the atom after it (node 10) is the nitrogen.
    assert_eq!(d.atoms[l.anchor].e, "C");
    let out = d.cdxml();
    let (_, diffs) = compare_props(xml, &out);
    assert_eq!(diffs, Vec::<String>::new(), "{out}");
}

/// Deleting every atom of one residue deletes its caption; the other
/// residues keep theirs, each with its own basis.
#[test]
fn a_deleted_residue_takes_its_caption_with_it() {
    let d = Doc::parse(PEPTIDE, "cdxml").unwrap();
    let mut e = editor(d.clone());
    // Gly: nodes 11, 12, 13 (the first three atoms read).
    let mut cut = d.clone();
    cut.remove(vec![0, 1, 2]);
    e.change(cut);
    let p = by_caption(&e.doc.cdxml());
    assert!(!p.contains_key("Gly"), "{p:?}");
    assert_eq!(p["Ala"]["BasisObjects"].split_whitespace().count(), 7);
    assert_eq!(p["Val"]["BasisObjects"].split_whitespace().count(), 7);
}

/// A ChemDraw caption whose basis is its whole molecule keeps describing
/// the whole molecule after an atom is added, as a Bondpaper caption does;
/// its Name, type and IsActive stay as read.
#[test]
fn a_whole_molecule_basis_follows_the_molecule() {
    let xml = r#"<CDXML BondLength="14.4"><page id="1">
<fragment id="2"><n id="3" p="100 100"/><n id="4" p="112.47 107.2"/><n id="5" p="124.94 100"/><b id="6" B="3" E="4"/><b id="7" B="4" E="5"/></fragment>
<t id="8" p="112.47 140"><s font="3" size="10" face="0">propane</s></t>
<chemicalproperty id="9" ChemicalPropertyDisplayID="8" Name="Label" ChemicalPropertyType="7" BasisObjects="2 3 4 5 6 7"/>
</page></CDXML>"#;
    let d = Doc::parse(xml, "cdxml").unwrap();
    assert!(d.notes[0].2.link.as_ref().unwrap().chem.as_ref().unwrap().whole);
    let (n, diffs) = compare_props(xml, &d.cdxml());
    assert_eq!((n, diffs), (1, vec![]));
    let mut e = editor(d.clone());
    let mut m = d.clone();
    let i = m.add(m.atoms[2].p + emath::vec2(15., 0.), "C");
    m.link(2, i, 1);
    e.change(m);
    let p = by_caption(&e.doc.cdxml());
    // Fragment, four atoms and three bonds.
    assert_eq!(p["propane"]["BasisObjects"].split_whitespace().count(), 8);
    assert_eq!(p["propane"]["Name"], "Label");
    assert_eq!(p["propane"]["ChemicalPropertyType"], "7");
    assert!(!p["propane"].contains_key("ChemicalPropertyIsActive"));
}

/// Every caption read from an installed ChemDraw file with a part of its
/// molecule as the basis is anchored on an atom of that part (the anchor
/// could land on another atom after reading Pituitary Hormones).
#[test]
fn chemdraw_corpus_anchors_stay_in_their_basis() {
    let Some(dir) = chemdraw_dir() else { return };
    let mut files = vec![];
    walk(&dir, &mut files);
    let mut checked = 0;
    for p in files {
        let Ok(orig) = std::fs::read_to_string(&p) else { continue };
        if !orig.contains("chemicalproperty") {
            continue;
        }
        let d = Doc::parse(&orig, "cdxml").unwrap();
        for n in &d.notes {
            let Some(l) = &n.2.link else { continue };
            if crate::link_basis::has_atoms(l) {
                assert!(crate::link_basis::atoms(&d, l).contains(&l.anchor), "{}", p.display());
                checked += 1
            }
        }
    }
    println!("{checked} residue captions anchored in their basis");
}
