//! R10-5: an object edited in Bondpaper keeps what the edit leaves valid.
//!
//! A ChemDraw document read into Bondpaper and saved again writes each
//! object as it was read; an edited one is written from the drawing. These
//! tests check that the edit changes only the edited object: an atom given
//! another label keeps its place in the drawing order and the attributes
//! that still hold (clean-up flag, geometry, bond order around it), and
//! loses the ones the new label makes wrong (stereo descriptor, warning);
//! a moved shape, arrow or caption keeps its `Z`. The fixture is written by
//! hand in ChemDraw's CDXML vocabulary.
use crate::model::Doc;
use crate::tests_r9_r::{parse, same};

/// A ChemDraw-style document: a four-atom chain whose centre atom carries
/// geometry, bond ordering and a stereo descriptor, a terminal OH with a
/// warning, a caption with a warning, a rectangle, an oval and an arrow,
/// all with ChemDraw's own `Z` values (not in writing order).
const DOC: &str = r#"<?xml version="1.0" encoding="UTF-8" ?>
<CDXML CreationProgram="Hand" BoundingBox="40 40 300 200" InterpretChemically="yes" ShowAtomStereo="no" ShowBondStereo="no" LabelFont="3" LabelSize="10" LabelFace="96" CaptionFont="3" CaptionSize="10" LineWidth="0.6" BoldWidth="2" BondLength="14.4" BondSpacing="18" HashSpacing="2.5" MarginWidth="1.6" ChainAngle="120" color="0" bgcolor="1"
><colortable><color r="1" g="1" b="1"/><color r="0" g="0" b="0"/></colortable
><fonttable><font id="3" charset="iso-8859-1" name="Arial"/></fonttable
><page id="1" BoundingBox="0 0 540 720" HeaderPosition="36" FooterPosition="36" HeightPages="1" WidthPages="1"
><graphic id="90" BoundingBox="40 40 90 70" Z="12" GraphicType="Rectangle" RectangleType="Plain"
/><graphic id="91" BoundingBox="250 40 290 70" Z="3" GraphicType="Oval" OvalType="Circle" Center3D="270 55 0" MajorAxisEnd3D="285 55 0" MinorAxisEnd3D="270 70 0"
/><fragment id="10" BoundingBox="100 100 160 130" Z="4"
><n id="11" p="100 120" Z="9" AS="N"
/><n id="12" p="112.47 112.8" Z="10" Geometry="Tetrahedral" BondOrdering="21 22 0 0" NeedsClean="yes" AS="N"
/><n id="13" p="124.94 120" Z="11" AS="N"
/><n id="14" p="137.41 112.8" Z="13" Element="8" NumHydrogens="1" NeedsClean="yes" IgnoreWarnings="yes" Warning="An atom has an unusual valence." AS="N"
><t p="133.94 116.4" LabelJustification="Left"><s font="3" size="10" face="96">OH</s></t></n
><b id="21" Z="5" B="11" E="12" BS="N"
/><b id="22" Z="6" B="13" E="12" BondLength="14.4" MarginWidth="1.6" BS="N"
/><b id="23" Z="7" B="13" E="14" BS="N"
/></fragment
><t id="30" p="100 160" BoundingBox="100 151 150 163" Z="2" IgnoreWarnings="yes" Warning="Chemical Interpretation is not possible for this label" InterpretChemically="no"
><s font="3" size="10" face="0">caption</s></t
><arrow id="40" BoundingBox="180 110 221.5 116" Z="1" FillType="None" ArrowheadHead="Full" ArrowheadType="Solid" HeadSize="1000" ArrowheadCenterSize="875" ArrowheadWidth="250" Head3D="221.5 113 0" Tail3D="180 113 0"
/></page></CDXML>"#;

/// Each start tag of the page (with its attributes), in document order.
fn tags(xml: &str) -> Vec<String> {
    let doc = parse(xml);
    doc.descendants()
        .filter(|n| n.is_element() && n.ancestors().any(|a| a.has_tag_name("page")))
        .map(|n| {
            let mut s = n.tag_name().name().to_string();
            for a in n.attributes() {
                s += &format!(" {}={:?}", a.name(), a.value())
            }
            s
        })
        .collect()
}

/// Start tags that differ between two writes (same document order).
fn diff(a: &str, b: &str) -> Vec<(String, String)> {
    let (x, y) = (tags(a), tags(b));
    assert_eq!(x.len(), y.len(), "element count\n{a}\n{b}");
    x.into_iter().zip(y).filter(|(p, q)| p != q).collect()
}

fn attr_of(xml: &str, tag: &str, at: &str, v: &str, name: &str) -> Option<String> {
    let doc = parse(xml);
    let n = doc.descendants().find(|n| n.has_tag_name(tag) && n.attribute(at).is_some_and(|x| same(v, Some(x)))).unwrap_or_else(|| panic!("{tag} {v}\n{xml}"));
    n.attribute(name).map(String::from)
}

fn centre_atom(d: &Doc) -> usize {
    // The second atom from the left (the reader may scale coordinates).
    let mut v: Vec<usize> = (0..d.atoms.len()).collect();
    v.sort_by(|&a, &b| d.atoms[a].p.x.total_cmp(&d.atoms[b].p.x));
    v[1]
}

#[test]
fn relabelled_atom_changes_only_its_own_node() {
    let d = Doc::parse(DOC, "cdxml").unwrap();
    let before = d.cdxml();
    let mut e = d.clone();
    let i = centre_atom(&e);
    e.set_label(i, "N");
    let after = e.cdxml();
    let changed = diff(&before, &after);
    assert_eq!(changed.len(), 1, "{changed:#?}");
    let (old, new) = &changed[0];
    assert!(old.starts_with("n ") && new.starts_with("n "), "{changed:#?}");
    // The new label, in the original's place in the drawing order.
    assert_eq!(attr_of(&after, "n", "p", "112.47 112.8", "Element").as_deref(), Some("7"));
    assert_eq!(attr_of(&after, "n", "p", "112.47 112.8", "Z").as_deref(), Some("10"));
    // Still valid: clean-up flag, geometry and bond order around it.
    assert_eq!(attr_of(&after, "n", "p", "112.47 112.8", "NeedsClean").as_deref(), Some("yes"));
    assert_eq!(attr_of(&after, "n", "p", "112.47 112.8", "Geometry").as_deref(), Some("Tetrahedral"));
    assert!(attr_of(&after, "n", "p", "112.47 112.8", "BondOrdering").is_some());
    // Made wrong by the edit: the stereo descriptor.
    assert_eq!(attr_of(&after, "n", "p", "112.47 112.8", "AS"), None);
    // The neighbours and their bonds are as before.
    for p in ["100 120", "124.94 120"] {
        assert_eq!(attr_of(&after, "n", "p", p, "AS").as_deref(), Some("N"));
    }
    // The same through CDX.
    let cdx = crate::savefmt::encode(&e, "cdx", true, "").unwrap();
    let back = crate::cdx::to_cdxml(&cdx).unwrap();
    assert_eq!(attr_of(&back, "n", "p", "112.47 112.8", "Z").as_deref(), Some("10"));
    assert_eq!(attr_of(&back, "n", "p", "112.47 112.8", "Geometry").as_deref(), Some("Tetrahedral"));
    assert_eq!(attr_of(&back, "n", "p", "112.47 112.8", "AS"), None);
    assert_eq!(attr_of(&back, "n", "p", "100 120", "AS").as_deref(), Some("N"));
}

#[test]
fn relabelled_atom_keeps_its_bonds_attributes_through_a_new_label() {
    // The OH becomes NH2: the warning about the old label goes, the switch
    // that hides warnings stays, and its bond is unchanged.
    let d = Doc::parse(DOC, "cdxml").unwrap();
    let before = d.cdxml();
    let mut e = d.clone();
    let i = (0..e.atoms.len()).max_by(|&a, &b| e.atoms[a].p.x.total_cmp(&e.atoms[b].p.x)).unwrap();
    e.set_label(i, "NH2");
    let after = e.cdxml();
    let changed = diff(&before, &after);
    assert!(changed.iter().all(|(o, _)| o.starts_with("n ") || o.starts_with("t ") || o.starts_with("s ")), "{changed:#?}");
    let at = "137.41 112.8";
    assert_eq!(attr_of(&after, "n", "p", at, "Warning"), None);
    assert_eq!(attr_of(&after, "n", "p", at, "IgnoreWarnings").as_deref(), Some("yes"));
    assert_eq!(attr_of(&after, "n", "p", at, "NeedsClean").as_deref(), Some("yes"));
    assert_eq!(attr_of(&after, "n", "p", at, "Z").as_deref(), Some("13"));
    assert_eq!(attr_of(&after, "n", "p", at, "Element").as_deref(), Some("7"));
}

#[test]
fn a_bond_reversed_by_the_reader_keeps_its_attributes_when_an_end_is_relabelled() {
    // Bond 22 runs from atom 13 to atom 12 in the file; relabelling atom 12
    // writes it as before, in the file's direction.
    let d = Doc::parse(DOC, "cdxml").unwrap();
    let before = d.cdxml();
    let mut e = d.clone();
    let i = centre_atom(&e);
    e.set_label(i, "Si");
    let after = e.cdxml();
    let bond = |xml: &str| tags(xml).into_iter().find(|t| t.starts_with("b ") && t.contains("BondLength")).unwrap();
    // Same attributes but the ids.
    let strip = |t: String| t.split(' ').filter(|a| !a.starts_with("id=") && !a.starts_with("B=") && !a.starts_with("E=")).collect::<Vec<_>>().join(" ");
    assert_eq!(strip(bond(&before)), strip(bond(&after)));
    let doc = parse(&after);
    let b = doc.descendants().find(|n| n.has_tag_name("b") && n.attribute("BondLength").is_some()).unwrap();
    let p = |id: &str| doc.descendants().find(|n| n.has_tag_name("n") && n.attribute("id") == Some(id)).unwrap().attribute("p").unwrap().to_string();
    assert!(same("124.94 120", Some(&p(b.attribute("B").unwrap()))), "{after}");
    assert!(same("112.47 112.8", Some(&p(b.attribute("E").unwrap()))), "{after}");
}

#[test]
fn an_atom_with_a_new_bond_drops_its_geometry_and_bond_ordering() {
    let d = Doc::parse(DOC, "cdxml").unwrap();
    let mut e = d.clone();
    let i = centre_atom(&e);
    let p = e.atoms[i].p + eframe::egui::vec2(0., -14.4);
    let j = e.add(p, "C");
    e.link(i, j, 1);
    let after = e.cdxml();
    let at = "112.47 112.8";
    assert_eq!(attr_of(&after, "n", "p", at, "Geometry"), None);
    assert_eq!(attr_of(&after, "n", "p", at, "BondOrdering"), None);
    assert_eq!(attr_of(&after, "n", "p", at, "NeedsClean").as_deref(), Some("yes"));
    assert_eq!(attr_of(&after, "n", "p", at, "Z").as_deref(), Some("10"));
}

fn z_of(xml: &str, tag: &str, at: &str, v: &str) -> i64 {
    attr_of(xml, tag, at, v, "Z").unwrap().parse().unwrap()
}

/// Page objects by `Z`, as (tag, Z).
fn order(xml: &str) -> Vec<(String, i64)> {
    let doc = parse(xml);
    let mut v: Vec<roxmltree::Node> = vec![];
    crate::tests_r9_r::drawn(doc.root_element().children().find(|n| n.has_tag_name("page")).unwrap(), &mut v);
    let mut o: Vec<(String, i64)> = v.iter().map(|n| (n.tag_name().name().to_string(), n.attribute("Z").unwrap().parse().unwrap())).collect();
    o.sort_by_key(|x| x.1);
    o
}

#[test]
fn moved_shapes_arrows_and_captions_keep_their_z() {
    let d = Doc::parse(DOC, "cdxml").unwrap();
    let before = d.cdxml();
    assert_eq!(z_of(&before, "graphic", "GraphicType", "Rectangle"), 12);
    let mut e = d.clone();
    let shift = eframe::egui::vec2(5., 7.);
    for f in &mut e.figures {
        f.center += shift
    }
    for a in &mut e.arrows {
        a.0 += shift;
        a.1 += shift;
    }
    for c in &mut e.notes {
        c.0 += shift;
        c.1 = "changed".into();
    }
    let after = e.cdxml();
    assert_eq!(z_of(&after, "graphic", "GraphicType", "Rectangle"), 12, "{after}");
    assert_eq!(z_of(&after, "graphic", "GraphicType", "Oval"), 3);
    assert_eq!(z_of(&after, "arrow", "ArrowheadHead", "Full"), 1);
    assert_eq!(z_of(&after, "t", "IgnoreWarnings", "yes"), 2);
    assert_eq!(order(&before), order(&after));
    // Moved: written from the drawing.
    assert_ne!(attr_of(&after, "arrow", "ArrowheadHead", "Full", "Head3D").as_deref(), Some("221.5 113 0"));
    // The caption's warning was about its old text; the switch stays.
    assert_eq!(attr_of(&after, "t", "IgnoreWarnings", "yes", "Warning"), None);
    assert_eq!(attr_of(&after, "t", "IgnoreWarnings", "yes", "IgnoreWarnings").as_deref(), Some("yes"));
    // Atoms and bonds are as before.
    let atoms = |xml: &str| tags(xml).into_iter().filter(|t| t.starts_with("n ") || t.starts_with("b ")).collect::<Vec<_>>();
    assert_eq!(atoms(&before), atoms(&after));
    // The same through CDX.
    let cdx = crate::savefmt::encode(&e, "cdx", true, "").unwrap();
    let back = crate::cdx::to_cdxml(&cdx).unwrap();
    assert_eq!(z_of(&back, "graphic", "GraphicType", "Rectangle"), 12, "{back}");
    assert_eq!(z_of(&back, "arrow", "ArrowheadHead", "Full"), 1);
    assert_eq!(order(&before), order(&back));
    // And once more after reading the CDX back as a document.
    let again = Doc::parse(&back, "cdxml").unwrap().cdxml();
    assert_eq!(z_of(&again, "graphic", "GraphicType", "Rectangle"), 12);
}

#[test]
fn a_shape_brought_to_front_or_pasted_does_not_keep_the_original_z() {
    let d = Doc::parse(DOC, "cdxml").unwrap();
    let oval = d.figures.iter().position(|f| f.kind == crate::figures::FigureKind::Ellipse).expect("oval");
    // Moved, then brought to front: on top of everything.
    let mut ed = crate::editor::Editor::default();
    let mut m = d.clone();
    m.figures[oval].center += eframe::egui::vec2(3., 3.);
    ed.doc = m;
    ed.selection.figures = vec![oval];
    crate::transform::restack(&mut ed, true);
    let xml = ed.doc.cdxml();
    // (Bondpaper's Bring to Front puts a shape over every other shape.)
    let oz = z_of(&xml, "graphic", "GraphicType", "Oval");
    assert!(oz > z_of(&xml, "graphic", "GraphicType", "Rectangle") && oz != 3, "{:?}", order(&xml));
    // A pasted copy of the rectangle goes above the original.
    let mut p = d.clone();
    let n = p.figures.len();
    let rect = p.figures.iter().position(|f| f.look.z == Some(12)).unwrap();
    let mut copy = p.figures[rect].clone();
    copy.center += eframe::egui::vec2(20., 20.);
    p.figures.push(copy);
    let (na, ns) = (p.arrows.len(), p.symbols.len());
    crate::visual_fix::pasted_z(&mut p, n, na, ns);
    let xml = p.cdxml();
    let doc = parse(&xml);
    let mut rz: Vec<i64> = doc.descendants().filter(|n| n.attribute("GraphicType") == Some("Rectangle")).map(|n| n.attribute("Z").unwrap().parse().unwrap()).collect();
    rz.sort();
    assert_eq!(rz.len(), 2);
    assert_eq!(rz[0], 12, "the original keeps its Z");
    // The copy goes over every shape, like a new one.
    assert!(rz[1] > 12, "{:?}", order(&xml));
}

/// Start tags of the page outside atom labels (an atom's own tag is in).
fn outer_tags(xml: &str) -> Vec<String> {
    let doc = parse(xml);
    doc.descendants()
        .filter(|n| n.is_element() && n.ancestors().any(|a| a.has_tag_name("page")) && !n.ancestors().skip(1).any(|a| a.has_tag_name("n")))
        .map(|n| {
            let mut s = n.tag_name().name().to_string();
            for a in n.attributes() {
                s += &format!(" {}={:?}", a.name(), a.value())
            }
            s
        })
        .collect()
}

/// Gated on ChemDraw's installed Samples (nothing is copied from them):
/// one carbon of Alcohol Metabolism relabelled as nitrogen changes that
/// atom's tag only, and it keeps its `Z`. The other sample atoms tried are
/// the first five such carbons.
#[test]
fn relabelling_one_atom_of_a_chemdraw_sample_changes_only_that_atom() {
    let Some(dir) = crate::tests_r9_r::chemdraw_dir() else { return };
    let path = dir.join("Samples").join("Alcohol Metabolism.cdxml");
    let Ok(text) = std::fs::read_to_string(&path) else { return };
    let d = Doc::parse(&text, "cdxml").unwrap();
    let before = d.cdxml();
    // (Single bonds only: a double bond at a relabelled atom also loses
    // its E/Z descriptor, which the new label can change.)
    let degree = |d: &Doc, i: usize| d.bonds.iter().filter(|b| (b.0 == i || b.1 == i) && !matches!(b.2, 2 | 11 | 18)).count();
    let total = |d: &Doc, i: usize| d.bonds.iter().filter(|b| b.0 == i || b.1 == i).count();
    let mut tried = 0;
    for i in (0..d.atoms.len()).filter(|&i| d.atoms[i].e == "C" && d.atoms[i].keep != 0 && degree(&d, i) == 2 && total(&d, i) == 2).take(5) {
        tried += 1;
        let mut e = d.clone();
        e.set_label(i, "N");
        let after = e.cdxml();
        let (x, y) = (outer_tags(&before), outer_tags(&after));
        assert_eq!(x.len(), y.len(), "atom {i}");
        let changed: Vec<_> = x.iter().zip(&y).filter(|(p, q)| p != q).collect();
        assert_eq!(changed.len(), 1, "atom {i}: {changed:#?}");
        let (old, new) = changed[0];
        assert!(old.starts_with("n ") && new.starts_with("n "), "{old}\n{new}");
        let z = |t: &str| t.split(' ').find(|a| a.starts_with("Z=")).map(String::from);
        assert_eq!(z(old), z(new));
        assert!(new.contains("Element=\"7\""), "{new}");
    }
    assert!(tried > 0);
}

/// Gated like the test above: every shape and arrow of Alcohol Metabolism
/// moved by the same offset keeps the sample's drawing order.
#[test]
fn moving_the_shapes_of_a_chemdraw_sample_keeps_its_drawing_order() {
    let Some(dir) = crate::tests_r9_r::chemdraw_dir() else { return };
    let Ok(text) = std::fs::read_to_string(dir.join("Samples").join("Alcohol Metabolism.cdxml")) else { return };
    let d = Doc::parse(&text, "cdxml").unwrap();
    let before = d.cdxml();
    let mut e = d.clone();
    let shift = eframe::egui::vec2(2., 3.);
    for f in &mut e.figures {
        f.center += shift
    }
    for a in &mut e.arrows {
        a.0 += shift;
        a.1 += shift;
    }
    let after = e.cdxml();
    // (A moved arrow ChemDraw wrote as a line or arc graphic is written as
    // Bondpaper's arrow: the same place in the order, another tag.)
    let kinds = |xml: &str| order(xml).into_iter().map(|x| if matches!(x.0.as_str(), "graphic" | "curve" | "arrow") { "shape".into() } else { x.0 }).collect::<Vec<_>>();
    assert_eq!(kinds(&before), kinds(&after));
}
