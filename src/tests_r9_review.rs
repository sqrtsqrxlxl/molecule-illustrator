//! Round-9 review: regression tests for what the adversarial review of the
//! R9 packages found (resave of ChemDraw documents after edits, page sizing
//! of new drawings). Every fixture is written by hand.
use crate::model::Doc;
use eframe::egui::{vec2, Context};

fn parse(s: &str) -> roxmltree::Document<'_> {
    roxmltree::Document::parse_with_options(s, roxmltree::ParsingOptions { allow_dtd: true, nodes_limit: 4_000_000 }).unwrap()
}
fn nums(s: &str) -> Vec<f64> {
    s.split_whitespace().filter_map(|x| x.parse().ok()).collect()
}
fn page_attr(xml: &str, k: &str) -> Option<String> {
    let doc = parse(xml);
    let page = doc.root_element().children().find(|n| n.has_tag_name("page"))?;
    page.attribute(k).map(String::from)
}
fn text_of(n: roxmltree::Node) -> String {
    n.descendants().filter(|x| x.is_text()).filter_map(|x| x.text()).collect()
}

/// A ChemDraw-style Letter page (540 x 720 printable, 36 pt margins) with a
/// small structure and two overlapping captions.
const LETTER: &str = r#"<?xml version="1.0" encoding="UTF-8" ?>
<CDXML CreationProgram="Hand" BoundingBox="100 100 160 140" PrintMargins="36 36 36 36" BondLength="14.4" LabelFont="3" LabelSize="10" CaptionFont="3" CaptionSize="12"
><fonttable><font id="3" charset="iso-8859-1" name="Arial"/></fonttable
><page id="50" BoundingBox="0 0 540 720" HeaderPosition="36" FooterPosition="36" PrintTrimMarks="yes" HeightPages="1" WidthPages="1"
><fragment id="10" Z="2"
><n id="11" p="100 130" Z="5"
/><n id="12" p="112.47 122.8" Z="6"
/><n id="13" p="124.94 130" Z="7" Element="7" NumHydrogens="2"
><t p="121.5 133.6" LabelJustification="Left"><s font="3" size="10" face="96">NH2</s></t></n
><b id="21" Z="3" B="11" E="12"
/><b id="22" Z="4" B="12" E="13"
/></fragment
><t id="30" p="100 100" Z="20" IgnoreWarnings="yes"><s font="3" size="12" face="0">first</s></t
><t id="31" p="100 104" Z="21"><s font="3" size="12" face="0">second</s></t
></page></CDXML>"#;

/// Review find: after Document Setup changed the paper, orientation or
/// margins of a document read from ChemDraw, the resave still wrote the
/// original page box (540 x 720), so ChemDraw showed the old page while the
/// root carried the new margins.
#[test]
fn document_setup_changes_the_page_of_a_chemdraw_document() {
    let d = Doc::parse(LETTER, "cdxml").unwrap();
    assert_eq!(page_attr(&d.cdxml(), "BoundingBox").as_deref(), Some("0 0 540 720"), "unchanged: as read");
    // Kept through a project file too.
    let json = serde_json::to_string(&d).unwrap();
    let again = Doc::parse(&json, "bond").unwrap();
    assert_eq!(page_attr(&again.cdxml(), "BoundingBox").as_deref(), Some("0 0 540 720"));
    let area = |d: &Doc| {
        let a = crate::print::layout(d).area;
        (a.x as f64, a.y as f64)
    };
    for change in 0..3 {
        let mut d = d.clone();
        match change {
            0 => d.style.landscape = !d.style.landscape,
            1 => d.style.margin = 72.,
            _ => d.style.paper = if d.style.paper == crate::style::Paper::Letter { crate::style::Paper::A4 } else { crate::style::Paper::Letter },
        }
        let xml = d.cdxml();
        let bb = nums(&page_attr(&xml, "BoundingBox").unwrap());
        let (w, h) = area(&d);
        assert!((bb[2] - w).abs() < 0.02 && (bb[3] - h).abs() < 0.02, "change {change}: page {bb:?} for the area {w} x {h}");
        assert_eq!(page_attr(&xml, "WidthPages").as_deref(), Some("1"));
        // The margins the root names add up with the page to the paper.
        if change == 1 {
            let doc = parse(&xml);
            assert_eq!(doc.root_element().attribute("PrintMargins"), Some("72 72 72 72"));
        }
        // Coordinates stay where they were.
        assert!(xml.contains("124.94"), "{xml}");
        // Saved as a project and opened again: still the new page.
        let json = serde_json::to_string(&d).unwrap();
        let again = Doc::parse(&json, "bond").unwrap();
        assert_eq!(page_attr(&again.cdxml(), "BoundingBox"), page_attr(&xml, "BoundingBox"));
    }
}

fn caption_z(xml: &str, text: &str) -> i64 {
    let doc = parse(xml);
    let t = doc.descendants().find(|n| n.has_tag_name("t") && n.attribute("Z").is_some() && text_of(*n) == text).unwrap();
    t.attribute("Z").unwrap().parse().unwrap()
}

/// Review find: Bring to Front and Send to Back on a caption read from
/// ChemDraw reordered it in Bondpaper only; the resave kept its original
/// `Z`, so ChemDraw drew it under (or over) the other caption again.
#[test]
fn a_caption_brought_to_front_is_written_over_the_others() {
    let ctx = Context::default();
    let mut e = crate::editor::Editor { doc: Doc::parse(LETTER, "cdxml").unwrap(), ..Default::default() };
    let xml = e.doc.cdxml();
    assert!(caption_z(&xml, "first") < caption_z(&xml, "second"));
    let pick = |e: &mut crate::editor::Editor, text: &str| {
        let i = e.doc.notes.iter().position(|c| c.1 == text).unwrap();
        e.selection = crate::selection::Selection { notes: vec![i], ..Default::default() };
    };
    pick(&mut e, "first");
    e.exec(crate::commands::Cmd::BringToFront, &ctx);
    let xml = e.doc.cdxml();
    assert!(caption_z(&xml, "first") > caption_z(&xml, "second"), "{xml}");
    // Its kept attributes stay.
    let doc = parse(&xml);
    assert!(doc.descendants().any(|n| n.has_tag_name("t") && text_of(n) == "first" && n.attribute("IgnoreWarnings") == Some("yes")));
    // The other one brought to front, then the first to front and back.
    pick(&mut e, "second");
    e.exec(crate::commands::Cmd::BringToFront, &ctx);
    let xml = e.doc.cdxml();
    assert!(caption_z(&xml, "first") < caption_z(&xml, "second"), "{xml}");
    pick(&mut e, "first");
    e.exec(crate::commands::Cmd::BringToFront, &ctx);
    pick(&mut e, "first");
    e.exec(crate::commands::Cmd::SendToBack, &ctx);
    let xml = e.doc.cdxml();
    assert!(caption_z(&xml, "first") < caption_z(&xml, "second"), "{xml}");
    // Undone, the original file again.
    while !e.undo.is_empty() {
        e.history(true);
    }
    assert_eq!(e.doc.cdxml(), Doc::parse(LETTER, "cdxml").unwrap().cdxml());
}

/// A multi-centre attachment to a benzene ring whose node ids are not the
/// ones Bondpaper writes.
const ATTACHMENT: &str = r#"<CDXML BondLength="14.4"><page id="1" BoundingBox="0 0 540 720"><fragment id="900" Z="1"
><n id="101" p="100 100" Z="2"/><n id="102" p="112.47 107.2" Z="3"/><n id="103" p="112.47 121.6" Z="4"/><n id="104" p="100 128.8" Z="5"/><n id="105" p="87.53 121.6" Z="6"/><n id="106" p="87.53 107.2" Z="7"
/><n id="107" p="100 114.4" Z="8" NodeType="MultiAttachment" AttachmentPointArray="106 101 102 103 104 105"/><n id="108" p="100 140" Z="9" Element="17"><t p="97 144"><s font="3" size="10" face="96">Cl</s></t></n
><b id="201" B="101" E="102" Z="10" Order="2"/><b id="202" B="102" E="103" Z="11"/><b id="203" B="103" E="104" Z="12" Order="2"/><b id="204" B="104" E="105" Z="13"/><b id="205" B="105" E="106" Z="14" Order="2"/><b id="206" B="106" E="101" Z="15"/><b id="207" B="107" E="108" Z="16"/></fragment></page></CDXML>"#;

/// Review find: the attachment node's `AttachmentPointArray` was written as
/// the original's text, naming node ids the resave no longer has.
#[test]
fn a_multi_centre_attachment_names_the_new_node_ids() {
    let d = Doc::parse(ATTACHMENT, "cdxml").unwrap();
    for (what, xml) in [("cdxml", d.cdxml()), ("cdx", crate::cdx::to_cdxml(&d.to_cdx().unwrap()).unwrap())] {
        let doc = parse(&xml);
        let ids: std::collections::HashSet<&str> = doc.descendants().filter(|n| n.has_tag_name("n")).filter_map(|n| n.attribute("id")).collect();
        let node = doc.descendants().find(|n| n.attribute("NodeType") == Some("MultiAttachment")).unwrap();
        let list: Vec<&str> = node.attribute("AttachmentPointArray").unwrap().split_whitespace().collect();
        assert_eq!(list.len(), 6, "{what}");
        assert!(list.iter().all(|id| ids.contains(id)), "{what}: {list:?} of {ids:?}");
        // The original's order: the node at 87.53 107.2 first.
        let first = doc.descendants().find(|n| n.has_tag_name("n") && n.attribute("id") == Some(list[0])).unwrap();
        assert_eq!(nums(first.attribute("p").unwrap()), vec![87.53, 107.2], "{what}");
        let back = Doc::parse(&xml, "cdxml").unwrap();
        assert_eq!(back.attachments.len(), 1, "{what}");
        assert_eq!(back.attachments[0].atoms.len(), 6, "{what}");
    }
}

/// A methoxy nickname with ChemDraw's own expanded structure.
const LABEL_DOC: &str = r#"<CDXML BondLength="14.4"><page id="1" BoundingBox="0 0 540 720"
><fragment id="2" Z="1"><n id="3" p="100 100" Z="2"/><n id="4" p="112.47 107.2" Z="3" NodeType="Nickname"
><fragment id="5"><n id="6" p="112.47 107.2" Element="8"/><n id="7" p="118.3 95.1"/><n id="8" p="100 100" NodeType="ExternalConnectionPoint"/><b id="9" B="6" E="7"/><b id="10" B="8" E="6"/></fragment
><t p="109 111"><s font="3" size="10" face="96">OMe</s></t></n><b id="11" Z="4" B="3" E="4"/></fragment></page></CDXML>"#;

fn inner_points(xml: &str) -> Vec<Vec<f64>> {
    let doc = parse(xml);
    let outer = doc.descendants().find(|n| n.attribute("NodeType") == Some("Nickname")).unwrap();
    outer.descendants().filter(|n| n.has_tag_name("n") && n.id() != outer.id()).map(|n| nums(n.attribute("p").unwrap())).collect()
}

/// Review find: a label moved in Bondpaper (with its structure) was written
/// with ChemDraw's expanded structure where the label used to be, so Expand
/// Label in ChemDraw drew it away from the label.
#[test]
fn a_moved_label_takes_chemdraws_expanded_structure_along() {
    let d = Doc::parse(LABEL_DOC, "cdxml").unwrap();
    let i = d.atoms.iter().position(|a| a.e == "OMe").unwrap();
    let k = 112.47 / d.atoms[i].p.x as f64;
    // Unmoved: ChemDraw's own, as read.
    let pts = inner_points(&d.cdxml());
    assert!(pts.iter().any(|p| p == &vec![118.3, 95.1]), "{pts:?}");
    // The whole structure moved: the inner atoms move as much.
    let mut moved = d.clone();
    for a in &mut moved.atoms {
        a.p += vec2(100., 50.);
    }
    let (dx, dy) = (100. * k, 50. * k);
    let pts = inner_points(&moved.cdxml());
    assert_eq!(pts.len(), 3, "{pts:?}");
    for (p, want) in pts.iter().zip([[112.47, 107.2], [118.3, 95.1], [100., 100.]]) {
        assert!((p[0] - want[0] - dx).abs() < 0.02 && (p[1] - want[1] - dy).abs() < 0.02, "{p:?} for {want:?} moved");
    }
    // Only the label moved (its neighbour stayed): Bondpaper's own
    // expansion, not ChemDraw's (which points at the old neighbour place).
    let mut alone = d.clone();
    alone.atoms[i].p += vec2(0., 40.);
    let pts = inner_points(&alone.cdxml());
    assert!(!pts.iter().any(|p| (p[0] - 118.3).abs() < 0.02), "{pts:?}");
}

/// Review find: a document whose root shows stereochemistry by default
/// (`ShowAtomStereo="yes"`, kept on resave) gave every atom drawn in
/// Bondpaper ChemDraw's stereo descriptors, which Bondpaper does not show.
#[test]
fn new_atoms_in_a_document_showing_stereo_are_written_with_it_off() {
    let xml = r#"<CDXML BondLength="14.4" ShowAtomStereo="yes" ShowBondStereo="yes"><page id="1" BoundingBox="0 0 540 720"><fragment id="2" Z="1"><n id="3" p="100 100" Z="2"/><n id="4" p="112.47 107.2" Z="3"/><b id="5" Z="4" B="3" E="4"/></fragment></page></CDXML>"#;
    let mut d = Doc::parse(xml, "cdxml").unwrap();
    assert!(d.atoms.iter().all(|a| a.stereo_shown == Some(true)));
    let j = d.add(vec2(300., 300.), "C");
    let k = d.add(vec2(330., 300.), "C");
    d.bonds.push(crate::model::Bond(j, k, 2));
    let out = d.cdxml();
    let doc = parse(&out);
    assert_eq!(doc.root_element().attribute("ShowAtomStereo"), Some("yes"));
    let back = Doc::parse(&out, "cdxml").unwrap();
    let shown = |b: &Doc| {
        let mut v: Vec<(i64, bool)> = b.atoms.iter().map(|a| ((a.p.x * 10.).round() as i64, a.stereo_shown == Some(true))).collect();
        v.sort_unstable();
        v
    };
    assert_eq!(shown(&back), shown(&d), "{out}");
    let new_bond = doc.descendants().filter(|n| n.has_tag_name("b")).find(|b| b.attribute("Order") == Some("2")).unwrap();
    assert_eq!(new_bond.attribute("ShowBondStereo"), Some("no"), "{out}");
    // The atoms read from the file still follow the document setting.
    let kept = doc.descendants().find(|n| n.has_tag_name("n") && n.attribute("p").is_some_and(|p| nums(p) == vec![100., 100.])).unwrap();
    assert_eq!(kept.attribute("ShowAtomStereo"), None, "{out}");
}

/// One ChemDraw fragment holding two ions.
const SALT: &str = r#"<CDXML BondLength="14.4"><page id="1" BoundingBox="0 0 540 720"><fragment id="2" Z="1"
><n id="3" p="100 100" Z="2" Element="11" Charge="1"/><n id="4" p="130 100" Z="3" Element="17" Charge="-1"/></fragment></page></CDXML>"#;

/// Review find: parts of one ChemDraw fragment were always written as one
/// fragment again, even when one part had been grouped apart (the group
/// was written empty, the part outside it) or was a pasted copy (the copy
/// joined the original's fragment).
#[test]
fn parts_of_a_chemdraw_fragment_in_different_groups_or_copies_stay_apart() {
    let d = Doc::parse(SALT, "cdxml").unwrap();
    assert_eq!(d.atoms.len(), 2);
    let fragments = |xml: &str| {
        let doc = parse(xml);
        let mut v: Vec<usize> = doc.descendants().filter(|n| n.has_tag_name("fragment")).map(|f| f.children().filter(|n| n.has_tag_name("n")).count()).collect();
        v.sort_unstable();
        v
    };
    assert_eq!(fragments(&d.cdxml()), vec![2], "as read: one fragment");
    // Sodium grouped on its own.
    let mut g = d.clone();
    g.groups.push(crate::groups::Group { atoms: vec![0], ..Default::default() });
    let xml = g.cdxml();
    let doc = parse(&xml);
    let group = doc.descendants().find(|n| n.has_tag_name("group")).unwrap();
    assert_eq!(group.descendants().filter(|n| n.has_tag_name("n")).count(), 1, "{xml}");
    assert!(group.attribute("Z").is_some());
    let back = Doc::parse(&xml, "cdxml").unwrap();
    assert_eq!(back.groups.len(), 1);
    assert_eq!(back.groups[0].atoms.len(), 1);
    // Copied and pasted: two fragments of two.
    let mut e = crate::editor::Editor { doc: d.clone(), ..Default::default() };
    e.selection = crate::selection::Selection::all(&e.doc);
    e.copy();
    e.paste();
    assert_eq!(e.doc.atoms.len(), 4);
    assert_eq!(fragments(&e.doc.cdxml()), vec![2, 2], "{}", e.doc.cdxml());
}

/// A ChemDraw table without a `Z` of its own, between two captions that
/// have one, with a border drawn as a line.
const TABLE: &str = r#"<CDXML BondLength="14.4"><colortable><color r="1" g="1" b="1"/><color r="0" g="0" b="0"/></colortable><page id="1" BoundingBox="0 0 540 720"
><t id="2" p="20 20" Z="1"><s font="3" size="12" face="0">over</s></t
><table id="10" BoundingBox="40 100 240 140"><page id="11" BoundingBox="40 100 140 140" BoundsInParent="40 100 140 140"
><t id="12" p="10 20" Z="1"><s font="3" size="10" face="0">Yield</s></t><border id="13" Side="top" LineWidth="1"/></page
><page id="14" BoundingBox="140 100 240 140" BoundsInParent="140 100 240 140"><t id="15" p="10 20" Z="1"><s font="3" size="10" face="0">92%</s></t></page></table
><t id="3" p="20 200" Z="2"><s font="3" size="12" face="0">under</s></t></page></CDXML>"#;

/// Review find: a ChemDraw table without a `Z` was written without one
/// (ChemDraw puts it under everything) or with a page object's `Z`; a group
/// whose objects were all cleared was written without a `Z`; a pasted copy
/// of a table's border line went into the table and was lost.
#[test]
fn tables_and_empty_groups_get_their_own_z_and_border_copies_stay() {
    let d = Doc::parse(TABLE, "cdxml").unwrap();
    let check = |xml: &str| {
        let doc = parse(xml);
        let page = doc.root_element().children().find(|n| n.has_tag_name("page")).unwrap();
        let mut zs = std::collections::HashSet::new();
        for c in page.children().filter(|c| c.is_element() && matches!(c.tag_name().name(), "t" | "table" | "group" | "graphic" | "fragment")) {
            let z = c.attribute("Z").unwrap_or_else(|| panic!("<{}> without Z: {xml}", c.tag_name().name()));
            assert!(zs.insert(z.to_string()), "Z {z} twice: {xml}");
        }
    };
    let xml = d.cdxml();
    check(&xml);
    assert!(parse(&xml).descendants().any(|n| n.has_tag_name("table")), "{xml}");
    // An empty group.
    let mut g = d.clone();
    g.groups.push(crate::groups::Group::default());
    check(&g.cdxml());
    // The border line copied and pasted beside itself.
    let mut e = crate::editor::Editor { doc: d.clone(), ..Default::default() };
    assert_eq!(e.doc.figures.len(), 1, "the border is read as a line");
    e.selection = crate::selection::Selection { figures: vec![0], ..Default::default() };
    e.copy();
    e.paste();
    assert_eq!(e.doc.figures.len(), 2);
    let xml = e.doc.cdxml();
    check(&xml);
    let back = Doc::parse(&xml, "cdxml").unwrap();
    assert_eq!(back.figures.len(), 2, "{xml}");
}

/// Review find: a new drawing was placed on the page by its atom centres
/// only, so a long label at the right end of a structure that just fitted
/// one page ran off it, and ChemDraw asked to enlarge the document.
#[test]
fn labels_at_the_edge_of_a_new_drawing_stay_on_the_page() {
    for n in 14..30usize {
        let mut d = Doc::default();
        let mut prev = None;
        for i in 0..n {
            let e = if i + 1 == n { "CH2CH2CH2CH2CH3" } else { "C" };
            let j = d.add(vec2(-500. + i as f32 * 26., (i % 2) as f32 * 15.), e);
            if let Some(p) = prev {
                d.bonds.push(crate::model::Bond(p, j, 1));
            }
            prev = Some(j);
        }
        let xml = d.cdxml();
        let doc = parse(&xml);
        let page = doc.root_element().children().find(|n| n.has_tag_name("page")).unwrap();
        let bb = nums(page.attribute("BoundingBox").unwrap());
        // The label's text, from its first character's position.
        let label = doc.descendants().find(|n| n.has_tag_name("n") && n.children().any(|t| t.has_tag_name("t") && text_of(t).starts_with("CH2"))).unwrap();
        let t = label.children().find(|c| c.has_tag_name("t")).unwrap();
        let p = nums(t.attribute("p").unwrap());
        let s = t.children().find(|c| c.has_tag_name("s")).unwrap();
        let size: f32 = s.attribute("size").unwrap().parse().unwrap();
        let w: f32 = crate::captions::advances(&text_of(t), 0, size, None).iter().sum();
        assert!(p[0] - 2. >= bb[0] && p[0] + w as f64 <= bb[2] + 0.5, "{n} atoms: label {}..{} on {bb:?}", p[0], p[0] + w as f64);
        for e in page.children().filter(|f| f.has_tag_name("fragment")).flat_map(|f| f.children().filter(|n| n.has_tag_name("n"))) {
            let v = nums(e.attribute("p").unwrap());
            assert!(v[0] >= bb[0] && v[0] <= bb[2] && v[1] >= bb[1] && v[1] <= bb[3], "{v:?} off {bb:?}");
        }
    }
    // One atom far off; pages chosen in Page Setup.
    let mut one = Doc::default();
    one.add(vec2(-3000., -2000.), "C");
    let xml = one.cdxml();
    assert_eq!((page_attr(&xml, "WidthPages").as_deref(), page_attr(&xml, "HeightPages").as_deref()), (Some("1"), Some("1")));
    let mut multi = one.clone();
    multi.print.across = 3;
    multi.print.down = 2;
    let back = Doc::parse(&multi.cdxml(), "cdxml").unwrap();
    assert_eq!((back.print.across, back.print.down), (3, 2));
}
