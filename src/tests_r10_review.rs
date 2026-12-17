//! Round-10 adversarial review: kept ChemDraw data (label inner fragments,
//! stereo descriptors and tags, schemes) after edits in Bondpaper.
//! Fixtures are written by hand.
use crate::commands::Cmd;
use crate::editor::Editor;
use crate::model::Doc;
use crate::tests_r9_r::parse;

fn doc(s: &str) -> Doc {
    Doc::parse(s, "cdxml").unwrap()
}

fn editor(d: Doc) -> Editor {
    let mut e = Editor { doc: d, ..Default::default() };
    e.selection = crate::selection::Selection::all(&e.doc);
    e
}

/// A residue nickname whose expanded structure has a wedge and an
/// ammonium with its label, bonded to one carbon straight above it.
pub(crate) const VERTICAL: &str = r#"<CDXML BondLength="14.4"><page id="1" BoundingBox="0 0 540 720"
><fragment id="2" Z="1"><n id="3" p="100 85.6" Z="2"/><n id="4" p="100 100" Z="3" NodeType="Nickname"
><fragment id="5"><n id="6" p="100 100"/><n id="7" p="112.47 107.2" Element="8" Charge="-1"/><n id="8" p="87.53 107.2" Element="7" NumHydrogens="3" Charge="1"
><t p="84 111"><s font="3" size="10" face="96">NH3</s></t></n><n id="10" p="100 85.6" NodeType="ExternalConnectionPoint"
/><b id="11" B="6" E="7"/><b id="12" B="6" E="8" Display="WedgeBegin"/><b id="14" B="10" E="6"/></fragment
><t p="97 104"><s font="3" size="10" face="96">Xaa</s></t></n><b id="15" Z="4" B="3" E="4"/></fragment></page></CDXML>"#;

fn label_inner(x: &str) -> (usize, bool) {
    let d = parse(x);
    let label = d.descendants().find(|n| n.has_tag_name("n") && n.attribute("NodeType") == Some("Nickname"));
    let Some(label) = label else { return (0, false) };
    let wedges = label.descendants().filter(|b| b.has_tag_name("b") && b.attribute("Display") == Some("WedgeBegin")).count();
    (wedges, label.descendants().any(|t| t.text() == Some("NH3")))
}

/// ChemDraw's expanded structure of a label survives a pure move and goes
/// with a relabel, a turn and a flip (a mirror image is the other
/// enantiomer, even when the label's one neighbour sits on the mirror
/// axis and so looks where it was).
#[test]
fn a_labels_kept_expansion_survives_moves_only() {
    let d = doc(VERTICAL);
    let out = d.cdxml();
    assert_eq!(label_inner(&out), (1, true), "{out}");
    let lab = d.atoms.iter().position(|a| a.e == "Xaa").expect("label");
    // A pure move keeps it.
    let mut m = d.clone();
    for a in &mut m.atoms {
        a.p += eframe::egui::vec2(30., 7.)
    }
    let x = m.cdxml();
    assert_eq!(label_inner(&x), (1, true), "move: {x}");
    // Relabelled: ChemDraw's structure goes.
    let mut r = d.clone();
    r.set_label(lab, "Gly");
    let x = r.cdxml();
    assert!(!label_inner(&x).1, "relabel: {x}");
    // Flipped (a mirror image: the enantiomer): ChemDraw's unflipped
    // expansion must not survive.
    let mut e = editor(d.clone());
    e.exec(Cmd::FlipH, &eframe::egui::Context::default());
    let x = e.doc.cdxml();
    assert_eq!(label_inner(&x), (0, false), "flip: {x}");
    // Rotated by 90 degrees.
    let mut e = editor(d.clone());
    e.rotate_selection(std::f32::consts::FRAC_PI_2);
    let x = e.doc.cdxml();
    assert_eq!(label_inner(&x), (0, false), "rotate: {x}");
}

/// A stereocentre with ChemDraw's descriptor and its shown tag, and a
/// double bond with its E indicator.
pub(crate) const STEREO: &str = r#"<CDXML BondLength="14.4" ShowAtomStereo="yes" ShowBondStereo="yes"><page id="1" BoundingBox="0 0 540 720"
><fragment id="12" Z="1"><n id="13" p="60 40" Z="2" Geometry="Tetrahedral" AS="R" BondOrdering="20 21 22"
><objecttag TagType="Unknown" Name="stereo"><t p="62 36" BoundingBox="62 30 70 37" CaptionLineHeight="variable"><s font="3" size="7.5" face="2">(R)</s></t></objecttag></n
><n id="14" p="72.47 47.2" Z="3" Element="8"/><n id="15" p="47.53 47.2" Z="4" Element="17"/><n id="16" p="60 25.6" Z="5" Element="9"/><b id="20" Z="6" B="13" E="14" Display="WedgeBegin"/><b id="21" Z="7" B="13" E="15"/><b id="22" Z="8" B="13" E="16"/></fragment
><fragment id="2" Z="20"><n id="3" p="200 100" Z="21"/><n id="4" p="212.47 107.2" Z="22"/><n id="5" p="224.94 100" Z="23"/><n id="6" p="237.41 107.2" Z="24"
/><b id="7" Z="25" B="3" E="4"/><b id="8" Z="26" B="4" E="5" Order="2" BS="E"><objecttag TagType="Unknown" Name="stereo"><t p="216 98" BoundingBox="216 92 226 100" CaptionLineHeight="variable"><s font="3" size="7.5" face="2">(E)</s></t></objecttag></b
><b id="9" Z="27" B="5" E="6"/></fragment></page></CDXML>"#;

fn attr_of(x: &str, tag: &str, k: &str) -> Vec<String> {
    parse(x).descendants().filter(|n| n.has_tag_name(tag)).filter_map(|n| n.attribute(k).map(String::from)).collect()
}

/// ChemDraw's stereo descriptors (AS, BS) and shown indicators hold only
/// while the neighbourhood they describe is unchanged: a flip (R becomes
/// S) or an alkene substituent dragged across (E becomes Z) drops them,
/// a pure move keeps them.
#[test]
fn stereo_descriptors_and_tags_go_with_a_flip_or_a_dragged_substituent() {
    let d = doc(STEREO);
    let out = d.cdxml();
    assert_eq!(attr_of(&out, "n", "AS"), vec!["R"], "{out}");
    assert_eq!(attr_of(&out, "b", "BS"), vec!["E"], "{out}");
    // Flipped: the stereocentre is now S; ChemDraw's R must not be written.
    let mut e = editor(d.clone());
    e.exec(Cmd::FlipH, &eframe::egui::Context::default());
    let x = e.doc.cdxml();
    assert!(attr_of(&x, "n", "AS").is_empty() && !x.contains("(R)"), "flip: {x}");
    // The alkene's end carbon dragged to the other side: now Z.
    let mut m = d.clone();
    let end = (0..m.atoms.len()).max_by(|&i, &j| m.atoms[i].p.x.total_cmp(&m.atoms[j].p.x)).unwrap();
    let k = m.atoms[end].p.y - m.atoms[end - 1].p.y;
    m.atoms[end].p.y -= 2. * k;
    let x = m.cdxml();
    assert!(attr_of(&x, "b", "BS").is_empty() && !x.contains("(E)"), "dragged: {x}");
    // A pure move keeps both.
    let mut m = d.clone();
    for a in &mut m.atoms {
        a.p += eframe::egui::vec2(10., 10.)
    }
    let x = m.cdxml();
    assert_eq!(attr_of(&x, "n", "AS"), vec!["R"], "{x}");
    assert_eq!(attr_of(&x, "b", "BS"), vec!["E"], "{x}");
    assert!(x.contains("(R)") && x.contains("(E)"), "{x}");
}

/// A label ChemDraw's expansion no longer fits (turned with its
/// molecule) keeps Bondpaper's own expansion rather than none at all.
#[test]
fn a_turned_label_keeps_bondpapers_own_expansion() {
    let d = doc(&VERTICAL.replace(">Xaa<", ">OMe<"));
    let mut e = editor(d);
    e.rotate_selection(std::f32::consts::FRAC_PI_2);
    let x = e.doc.cdxml();
    let doc = parse(&x);
    let label = doc.descendants().find(|n| n.has_tag_name("n") && n.descendants().any(|t| t.text() == Some("OMe"))).expect(&x);
    let inner = label.children().find(|c| c.has_tag_name("fragment")).expect(&x);
    assert!(inner.descendants().any(|n| n.attribute("Element") == Some("8")), "{x}");
    assert!(!x.contains("NH3") && !x.contains("WedgeBegin"), "{x}");
}

/// A plasmid map (written by hand) with a marker on its radius and one
/// moved off it.
pub(crate) const PLASMID: &str = r#"<?xml version="1.0" encoding="UTF-8"?>
<CDXML BondLength="14.4"><page id="1">
<plasmidmap id="2" NumberBasePairs="1000" RingRadius="6553600" p="300 300" Z="1">
<graphic BoundingBox="400 300 300 300" GraphicType="Oval" OvalType="Circle" Center3D="300 300 0" MajorAxisEnd3D="400 300 0" MinorAxisEnd3D="300 400 0"/>
<plasmidmarker id="3" MarkerOffset="3277" MarkerAngle="0" TagType="Long" Name="marker" Value="250"><t id="3" p="500 300" BoundingBox="500 290 530 302"><s font="3" size="10">A(250)</s></t><curve id="3" ArrowheadType="Solid" CurvePoints="400 300 400 300 400 300 500 300 500 300 500 300"/></plasmidmarker>
<plasmidmarker id="4" MarkerOffset="2621" MarkerAngle="400498" TagType="Long" Name="marker" Value="0"><t id="4" p="331.26 122.74" BoundingBox="331.26 112 360 124"><s font="3" size="10">B(0)</s></t><curve id="4" ArrowheadType="Solid" CurvePoints="300 200 300 200 300 200 331.26 124 331.26 124 331.26 124"/></plasmidmarker>
</plasmidmap></page></CDXML>"#;

/// For each marker of written `x`: where ChemDraw puts its label from
/// MarkerAngle/MarkerOffset, against where the `<t>` is (angle degrees,
/// distance points).
fn plasmid_check(x: &str) -> Vec<((f64, f64), (f64, f64))> {
    let doc = parse(x);
    let ring = doc.descendants().find(|n| n.attribute("GraphicType") == Some("Oval")).unwrap();
    let v = |s: &str| s.split_whitespace().filter_map(|t| t.parse::<f64>().ok()).collect::<Vec<_>>();
    let (c, maj) = (v(ring.attribute("Center3D").unwrap()), v(ring.attribute("MajorAxisEnd3D").unwrap()));
    let r = (maj[0] - c[0]).hypot(maj[1] - c[1]);
    let ang = |p: &[f64]| (p[0] - c[0]).atan2(-(p[1] - c[1])).to_degrees().rem_euclid(360.);
    doc.descendants()
        .filter(|n| n.has_tag_name("plasmidmarker"))
        .map(|m| {
            let t = v(m.children().find(|t| t.has_tag_name("t")).unwrap().attribute("p").unwrap());
            let lead = v(m.children().find(|t| t.has_tag_name("curve")).unwrap().attribute("CurvePoints").unwrap());
            let (ma, mo) = (m.attribute("MarkerAngle").unwrap().parse().unwrap(), m.attribute("MarkerOffset").unwrap().parse().unwrap());
            let want = crate::plasmid_marker::decode(ma, mo, ang(&lead[..2]), r);
            (want, (ang(&t), (t[0] - c[0]).hypot(t[1] - c[1])))
        })
        .collect()
}

#[test]
fn plasmid_marker_values_follow_a_turned_or_flipped_map() {
    let close = |list: Vec<((f64, f64), (f64, f64))>, what: &str, x: &str| {
        for ((a, d), (b, e)) in list {
            let turn = ((a - b + 180.).rem_euclid(360.) - 180.).abs();
            assert!(turn < 0.3 && (d - e).abs() < 0.3, "{what}: {a} {d} vs {b} {e}\n{x}");
        }
    };
    let d = doc(PLASMID);
    close(plasmid_check(&d.cdxml()), "as read", "");
    let ctx = eframe::egui::Context::default();
    for (what, op) in [("rotate", 0), ("flip", 1), ("flipv", 2), ("rotate180", 3)] {
        let mut e = editor(d.clone());
        match op {
            0 => e.rotate_selection(0.5),
            1 => {
                e.exec(Cmd::FlipH, &ctx);
            }
            2 => {
                e.exec(Cmd::FlipV, &ctx);
            }
            _ => {
                e.exec(Cmd::Rotate180H, &ctx);
            }
        }
        let x = e.doc.cdxml();
        close(plasmid_check(&x), what, &x);
        // And again after reading it back.
        let back = doc(&x).cdxml();
        close(plasmid_check(&back), what, &back);
    }
}

/// A gel with a ChemDraw band marker (written by hand).
pub(crate) const GEL: &str = r#"<?xml version="1.0" encoding="UTF-8"?>
<CDXML BondLength="30" CaptionSize="12"><fonttable><font id="3" charset="iso-8859-1" name="Arial"/></fonttable><page id="1">
<gepplate id="2" TopLeft="100 100" TopRight="200 100" BottomRight="200 400" BottomLeft="100 400" ShowBorders="yes" Z="3" UnitID="2" StartRange="5" EndRange="300" ShowScale="yes">
<geplane id="3"><gepband id="7" BandValue="100" ShowValue="yes" Width="1966080" Height="131072">
<marker id="8" TagType="Unknown" CaptionLineHeight="variable" Name="marker"><t id="8" p="160 200" BoundingBox="158 192.5 193.5 200.1" CaptionLineHeight="variable"><s font="3" size="9" color="0">100 kDa</s></t><arrow id="9" BoundingBox="158 198.4 159.1 199.5" FillType="None" ArrowheadType="Solid" Head3D="159 198.9 0" Tail3D="158.1 199 0"/></marker></gepband>
</geplane></gepplate></page></CDXML>"#;

/// A scheme over two molecules and an arrow, with a caption below it.
pub(crate) const SCHEME: &str = r#"<CDXML BondLength="14.4"><page id="1" BoundingBox="0 0 540 720"
><fragment id="2" Z="2"><n id="3" p="100 100" Z="3"/><n id="4" p="112.47 107.2" Z="4"/><b id="5" Z="5" B="3" E="4"/></fragment
><fragment id="7" Z="6"><n id="8" p="230 100" Z="7" Element="8"/></fragment
><t id="6" p="150 120" Z="8"><s font="3" size="10" face="0">heat</s></t
><arrow id="41" Z="12" FillType="None" ArrowheadHead="Full" ArrowheadType="Solid" HeadSize="1000" ArrowheadCenterSize="875" ArrowheadWidth="250" Head3D="180 100 0" Tail3D="140 100 0"
/><scheme id="60"><step id="61" ReactionStepReactants="2" ReactionStepProducts="7" ReactionStepArrows="41" ReactionStepObjectsBelowArrow="6"/></scheme></page></CDXML>"#;

/// Ids are unique, every drawn object on the page has its own Z, and the
/// file reads back.
pub(crate) fn sound(x: &str, what: &str) {
    let doc = parse(x);
    // (The CDX reader names an object without an id 0.)
    let ids: Vec<&str> = doc.descendants().filter(|n| !n.has_tag_name("font") && !n.has_tag_name("color")).filter_map(|n| n.attribute("id")).filter(|i| *i != "0").collect();
    let mut seen = std::collections::HashSet::new();
    let dup: Vec<&&str> = ids.iter().filter(|i| !seen.insert(**i)).collect();
    assert!(dup.is_empty(), "{what}: duplicate ids {dup:?}\n{x}");
    let page = doc.root_element().children().find(|n| n.has_tag_name("page")).unwrap();
    let mut zs: Vec<i64> = page
        .descendants()
        .filter(|n| n.is_element() && !n.ancestors().skip(1).any(|a| a.has_tag_name("table") || a.has_tag_name("marker") || a.has_tag_name("plasmidmap") || (a.has_tag_name("n") && a.id() != n.id())))
        .filter_map(|n| n.attribute("Z")?.parse().ok())
        .collect();
    let all = zs.len();
    zs.sort_unstable();
    zs.dedup();
    assert_eq!(zs.len(), all, "{what}: Z collision\n{x}");
    let back = Doc::parse(x, "cdxml").unwrap_or_else(|e| panic!("{what}: {e}\n{x}"));
    back.validate().unwrap_or_else(|e| panic!("{what}: {e}"));
}

/// Copy and paste, flip, turn and undo of every fixture give files with
/// unique ids and one Z per drawn object, and undo returns to the file as
/// read.
#[test]
fn copies_moves_flips_and_undo_give_sound_files() {
    let ctx = eframe::egui::Context::default();
    for (name, src) in [("vertical", VERTICAL), ("stereo", STEREO), ("plasmid", PLASMID), ("gel", GEL), ("scheme", SCHEME)] {
        let d = doc(src);
        sound(&d.cdxml(), name);
        // Copy and paste everything (twice), flip, rotate, delete, undo.
        let mut e = editor(d.clone());
        e.copy();
        e.paste();
        e.paste();
        let x = e.doc.cdxml();
        sound(&x, &format!("{name} pasted"));
        sound(&doc(&x).cdxml(), &format!("{name} pasted, read back"));
        e.selection = crate::selection::Selection::all(&e.doc);
        e.exec(Cmd::FlipH, &ctx);
        sound(&e.doc.cdxml(), &format!("{name} flipped"));
        e.rotate_selection(0.7);
        sound(&e.doc.cdxml(), &format!("{name} turned"));
        for _ in 0..4 {
            e.exec(Cmd::Undo, &ctx);
        }
        sound(&e.doc.cdxml(), &format!("{name} undone"));
        assert_eq!(e.doc.cdxml(), d.cdxml(), "{name}: undo back to the start");
    }
}


/// A chain with an offset Formula caption whose ChemDraw reference point
/// (as for a caption linked to part of a molecule) is 10 pt left of the
/// molecule's centre.
pub(crate) const LINKED: &str = r#"<?xml version="1.0" encoding="UTF-8"?>
<CDXML BondLength="14.4"><page id="1">
<fragment id="2"><n id="3" p="100 100"/><n id="4" p="112.47 107.2"/><n id="5" p="124.94 100" Element="8" NumHydrogens="1"><t p="121.47 103.6"><s font="3" size="10" face="96">OH</s></t></n>
<b id="6" B="3" E="4"/><b id="7" B="4" E="5"/></fragment>
<t id="8" p="112.47 140" Justification="Center"><s font="3" size="10" face="0">C3H8O</s></t>
<chemicalproperty id="9" ChemicalPropertyDisplayID="8" ChemicalPropertyIsActive="yes" ChemicalPropertyType="4" BasisObjects="3 4 5 6 7" PositioningType="offset" PositioningOffset="11.23 37.5"/>
</page></CDXML>"#;

fn positioning_offset(x: &str) -> Vec<f32> {
    let doc = parse(x);
    let p = doc.descendants().find_map(|n| n.attribute("PositioningOffset")).expect(x);
    p.split_whitespace().map(|v| v.parse().unwrap()).collect()
}

/// Turned half round (with its caption), the box has the same size but
/// ChemDraw's reference point turned with the molecule: the kept one no
/// longer holds, and the offset is computed from the basis Bondpaper
/// writes (the whole molecule), not ChemDraw's unturned point.
#[test]
fn a_linked_caption_turned_with_its_molecule_drops_chemdraws_reference() {
    let d = doc(LINKED);
    assert_eq!(positioning_offset(&d.cdxml()), vec![11.23, 37.5]);
    let mut e = editor(d.clone());
    e.rotate_selection(std::f32::consts::PI);
    let x = e.doc.cdxml();
    let v = positioning_offset(&x);
    let k = e.doc.style.bond_length / 14.4;
    let (lo, hi) = crate::positioning::basis_box(&e.doc, &e.doc.component(0)).unwrap();
    let want = (e.doc.notes[0].baseline_anchor(e.doc.style.caption) - (lo + hi) * 0.5) / k;
    assert!((v[0] - want.x).abs() < 0.02 && (v[1] - want.y).abs() < 0.02, "{v:?} {want:?}\n{x}");
    assert!((v[0] - 11.23).abs() > 5., "stale reference: {v:?}");
    // Moved as a whole, it keeps ChemDraw's value.
    let mut e = editor(d);
    let mut m = e.doc.clone();
    for a in &mut m.atoms {
        a.p += eframe::egui::vec2(40., 4.)
    }
    m.notes[0].0 += eframe::egui::vec2(40., 4.);
    e.doc = m;
    assert_eq!(positioning_offset(&e.doc.cdxml()), vec![11.23, 37.5]);
}


