//! Round 6, package 1: reading real ChemDraw documents.
//!
//! The fixtures in `tests/fixtures/chemdraw` are written by hand to mimic
//! what ChemDraw stores. When ChemDraw is installed, the corpus tests also
//! read every document it ships (nothing is copied from those files).
use crate::arrows::Kind as Arrow;
use crate::cdxml_compat::{self, StepRef};
use crate::clipboard::{self, Decoded, Incoming};
use crate::model::Doc;
use crate::reaction_view::{Part, Role};
use std::path::{Path, PathBuf};

const SCHEME: &str = include_str!("../tests/fixtures/chemdraw/reaction_scheme.cdxml");
const LEGACY: &str = include_str!("../tests/fixtures/chemdraw/legacy_and_pages.cdxml");

fn chemdraw_dir() -> Option<PathBuf> {
    let base = std::env::var_os("ProgramData").map(PathBuf::from).unwrap_or_else(|| PathBuf::from("C:/ProgramData"));
    let d = base.join("RevvitySignalsSoftware/ChemDrawApplications/ChemDraw");
    d.is_dir().then_some(d)
}
fn walk(dir: &Path, exts: &[&str], out: &mut Vec<PathBuf>) {
    for e in std::fs::read_dir(dir).into_iter().flatten().flatten() {
        let p = e.path();
        if p.is_dir() {
            walk(&p, exts, out)
        } else if p.extension().is_some_and(|x| exts.iter().any(|e| x.eq_ignore_ascii_case(e))) {
            out.push(p)
        }
    }
}
fn scratch(name: &str) -> PathBuf {
    let dir = std::env::temp_dir().join(format!("bondpaper-r61-{}", std::process::id()));
    std::fs::create_dir_all(&dir).unwrap();
    dir.join(name)
}

// ------------------------------------------------------------ fixtures

#[test]
fn superseded_arrow_scheme_and_picture_open_as_one_reaction() {
    let d = Doc::parse(SCHEME, "cdxml").unwrap();
    // The legacy graphic is dropped: exactly one arrow.
    assert_eq!(d.arrows.len(), 1);
    assert_eq!(d.arrows[0].2, Arrow::Forward);
    assert_eq!((d.atoms.len(), d.bonds.len(), d.notes.len()), (6, 4, 1));
    // The picture is a placeholder that keeps its data.
    let pictures: Vec<_> = d.figures.iter().filter(|f| f.embedded.is_some()).collect();
    assert_eq!(pictures.len(), 1);
    let e = pictures[0].embedded.as_ref().unwrap();
    assert_eq!(e.format(), "PNG");
    assert_eq!(e.pixels, Some((4, 3)));
    // The stored step: ethanol fragment → product, caption above.
    assert_eq!(d.schemes.len(), 1);
    let s = &d.schemes[0];
    assert_eq!(s.reactants, vec![StepRef::Atom(0)]);
    assert_eq!(s.products, vec![StepRef::Atom(3)]);
    assert!(matches!(&s.above[..], [StepRef::Note(0, t)] if t == "PCC"));
    let groups = d.groups();
    let steps = crate::reaction_view::steps(&d, &groups);
    assert_eq!(steps.len(), 1);
    let parts = &steps[0].parts;
    let molecule = |atom: usize| Part::Molecule(groups.iter().position(|g| g.contains(&atom)).unwrap());
    assert!(parts.contains(&(Role::Reactant, molecule(0))));
    assert!(parts.contains(&(Role::Product, molecule(3))));
    assert!(parts.contains(&(Role::Above, Part::Note(0))));
    // Nothing is reported as not read.
    assert_eq!(crate::savefmt::unread_cdxml(SCHEME), None);
}

#[test]
fn stored_roles_win_over_geometry_until_the_arrow_moves() {
    let mut d = Doc::parse(SCHEME, "cdxml").unwrap();
    // Declare the caption a below-arrow object: the stored role is used.
    let note = d.schemes[0].above.pop().unwrap();
    d.schemes[0].below.push(note);
    let groups = d.groups();
    let s = crate::reaction_view::steps(&d, &groups);
    assert!(s[0].parts.contains(&(Role::Below, Part::Note(0))));
    // Moving the arrow returns to the drawn interpretation.
    d.arrows[0].0.y += 40.;
    d.arrows[0].1.y += 40.;
    assert!(cdxml_compat::stored_step(&d, 0).is_none());
    // Removing an atom keeps the stored references on the same atoms.
    let mut d = Doc::parse(SCHEME, "cdxml").unwrap();
    d.remove(vec![1]);
    assert_eq!(d.schemes[0].reactants, vec![StepRef::Atom(0)]);
    assert_eq!(d.schemes[0].products, vec![StepRef::Atom(2)]);
}

#[test]
fn scheme_and_picture_are_written_back() {
    let d = Doc::parse(SCHEME, "cdxml").unwrap();
    let xml = d.cdxml();
    assert!(xml.contains("<scheme ") && xml.contains("ReactionStepReactants=") && xml.contains("ReactionStepObjectsAboveArrow="));
    assert!(xml.contains("<embeddedobject ") && xml.contains("PNG=\"iVBORw0KGgo"));
    for back in [Doc::parse(&xml, "cdxml").unwrap(), Doc::from_cdx(&d.to_cdx().unwrap()).unwrap()] {
        assert_eq!(back.arrows.len(), 1);
        assert_eq!(back.schemes.len(), 1);
        assert_eq!(back.schemes[0].reactants.len(), 1);
        assert_eq!(back.schemes[0].products.len(), 1);
        assert_eq!(back.schemes[0].above.len(), 1);
        assert_eq!(back.figures.iter().filter(|f| f.embedded.is_some()).count(), 1);
        assert_eq!(back.figures[0].embedded, d.figures[0].embedded);
    }
    // Saving as .bond keeps them too.
    let json = serde_json::to_string(&d).unwrap();
    let back: Doc = serde_json::from_str(&json).unwrap();
    assert_eq!(back.schemes, d.schemes);
}

#[test]
fn pasting_the_chemdraw_cdx_gives_the_same_drawing() {
    let from_file = Doc::parse(SCHEME, "cdxml").unwrap();
    // ChemDraw puts CDX on the clipboard: the same objects in binary form.
    let cdx = crate::cdx::from_cdxml(SCHEME).unwrap();
    let Decoded::Drawing(pasted) = clipboard::decode(&Incoming::Cdx(cdx.clone())).unwrap() else {
        panic!("not a drawing")
    };
    assert_eq!(pasted.atoms.len(), from_file.atoms.len());
    assert_eq!(pasted.bonds, from_file.bonds);
    assert_eq!(pasted.arrows.len(), 1);
    assert_eq!(pasted.notes.len(), 1);
    assert_eq!(pasted.schemes.len(), 1);
    assert_eq!(pasted.figures.len(), from_file.figures.len());
    for (a, b) in pasted.atoms.iter().zip(&from_file.atoms) {
        assert_eq!(a.e, b.e);
        assert!((a.p - b.p).length() < 0.01)
    }
    // The CDX header is ChemDraw's 28 bytes, document object right after.
    assert_eq!(&cdx[..8], b"VjCD0100");
    assert_eq!(&cdx[28..30], &[0x00, 0x80]);
    // Pasting into an editor reports what it did.
    let mut e = crate::editor::Editor::default();
    e.paste_incoming(Some(Incoming::Cdx(cdx))).unwrap();
    assert!(e.doc.arrows.len() == 1 || e.paste_settings.is_some(), "{}", e.status);
    // Pasted text CDXML with an unknown object names it.
    let mut e = crate::editor::Editor::default();
    e.paste_incoming(Some(Incoming::Text(LEGACY.to_string()))).unwrap();
    if e.paste_settings.is_none() {
        assert!(e.status.contains("not read") && e.status.contains("spectrum"), "{}", e.status);
    }
}

#[test]
fn cdx_headers_of_every_vintage_are_read() {
    let d = Doc::from_smiles("CCO").unwrap();
    let cdx = d.to_cdx().unwrap();
    assert_eq!(cdx.len() - crate::cdx::HEADER.len(), crate::cdx::from_cdxml(&d.cdxml()).unwrap().len() - 28);
    // The 22-byte header earlier Bondpaper versions wrote.
    let mut old = cdx[..22].to_vec();
    old.extend_from_slice(&cdx[28..]);
    assert_eq!(Doc::from_cdx(&old).unwrap().atoms.len(), 3);
    // A style sheet without the document object tag.
    let mut bare = cdx[..28].to_vec();
    bare.extend_from_slice(&cdx[34..]);
    assert_eq!(Doc::from_cdx(&bare).unwrap().atoms.len(), 3);
    assert!(Doc::from_cdx(b"VjCD0100").is_err());
}

#[test]
fn legacy_arrow_graphics_become_arrows() {
    let (d, skipped) = Doc::xml_report(LEGACY).unwrap();
    let kinds: Vec<Arrow> = d.arrows.iter().map(|a| a.2).collect();
    assert_eq!(kinds, [Arrow::Forward, Arrow::Equilibrium, Arrow::Resonance, Arrow::Hollow, Arrow::Retro]);
    // The head is the first point of the legacy bounding box.
    assert!(d.arrows[0].1.x > d.arrows[0].0.x);
    // The unknown graphic is counted, not fatal.
    assert!(skipped.0.iter().any(|(k, n)| k == "spiral graphic" && *n == 1), "{skipped:?}");
    let unread = crate::savefmt::unread_cdxml(LEGACY).unwrap();
    assert!(unread.contains("1 spectrum") && unread.contains("1 spiral graphic"), "{unread}");
    assert_eq!(
        cdxml_compat::open_status("legacy.cdxml", Some(&unread)),
        format!("Opened legacy.cdxml · 2 objects not read ({unread})")
    );
}

#[test]
fn table_cells_and_further_pages_are_placed_on_one_page() {
    let d = Doc::parse(LEGACY, "cdxml").unwrap();
    // R8-T: a caption's CDXML `p` is its first baseline; the model keeps
    // the line's centre, so compare the baseline point.
    let text = |s: &str| d.notes.iter().find(|n| n.1 == s).unwrap_or_else(|| panic!("{s}")).baseline_anchor(d.style.caption);
    let scale = crate::model::L / 14.4;
    // Cell text at the cell's place in the table.
    assert!((text("Yield") - emath::vec2(50., 520.) * scale).length() < 0.5);
    assert!((text("92%") - emath::vec2(150., 520.) * scale).length() < 0.5);
    // The second page goes below the first.
    assert!(text("Second page").y > 720. * scale);
    // Visible cell borders are lines (top of cell 1, bottom of cell 2).
    let lines = d.figures.iter().filter(|f| f.kind == crate::figures::FigureKind::Line).count();
    assert_eq!(lines, 2);
}

#[test]
fn colored_areas_are_ring_fills_and_highlights() {
    let d = Doc::parse(LEGACY, "cdxml").unwrap();
    assert_eq!(d.ring_fills.len(), 1);
    assert_eq!(d.ring_fills[0].atoms.len(), 6);
    assert_eq!(d.ring_fills[0].rgb, [153, 204, 255]);
    let lit: Vec<usize> = (0..d.atoms.len()).filter(|&i| d.atoms[i].highlight.is_some()).collect();
    assert_eq!(lit.len(), 2);
    assert_eq!(d.atoms[lit[0]].highlight, Some([255, 255, 0]));
    assert_eq!((0..d.bonds.len()).filter(|&k| d.meta(k).highlight.is_some()).count(), 1);
    // Written back to CDXML and CDX.
    let xml = d.cdxml();
    assert_eq!(xml.matches("<ColoredMolecularArea ").count(), 2);
    for back in [Doc::parse(&xml, "cdxml").unwrap(), Doc::from_cdx(&d.to_cdx().unwrap()).unwrap()] {
        assert_eq!(back.ring_fills.len(), 1);
        assert_eq!(back.ring_fills[0].rgb, d.ring_fills[0].rgb);
        assert_eq!(back.atoms.iter().filter(|a| a.highlight == Some([255, 255, 0])).count(), 2);
        assert_eq!((0..back.bonds.len()).filter(|&k| back.meta(k).highlight.is_some()).count(), 1);
    }
    // A highlighted ring stays a highlight, not a fill.
    let mut b = Doc::from_smiles("c1ccccc1").unwrap();
    for i in 0..6 {
        b.atoms[i].highlight = Some([10, 200, 10]);
        b.meta_mut(i).highlight = Some([10, 200, 10]);
    }
    let back = Doc::parse(&b.cdxml(), "cdxml").unwrap();
    assert!(back.ring_fills.is_empty());
    assert_eq!(back.atoms.iter().filter(|a| a.highlight.is_some()).count(), 6);
    // Formats without highlights say so before saving.
    let lost = crate::savefmt::losses(&b, "mol").unwrap().unwrap_or_default();
    assert!(lost.contains("12 highlights"), "{lost}");
    assert_eq!(crate::savefmt::losses(&b, "cdxml").unwrap(), None);
}

#[test]
fn one_bad_object_does_not_fail_the_document() {
    let xml = r#"<CDXML><page id="1">
        <fragment id="2"><n id="3" p="0 0"/><n id="4" p="14.4 0" NumHydrogens="20"/><n id="5" p="28.8 0" Element="250"/>
        <b id="6" B="3" E="4"/><b id="7" B="4" E="5"/><b id="8" B="4" E="99"/></fragment>
        <arrow id="9" Head3D="80 0 0" Tail3D="40 0 0" ArrowheadTail="Full" AngularSize="30"/>
        <arrow id="10" Head3D="80 20 0" Tail3D="40 20 0"/>
        <graphic id="11" GraphicType="Oval" Center3D="10 50 0" MajorAxisEnd3D="20 52 0" MinorAxisEnd3D="14 60 0" BoundingBox="0 40 20 60"/>
        <curve id="12" Closed="yes" CurvePoints="0 80 0 80 10 80 20 80 20 90 20 100"/>
        </page></CDXML>"#;
    let (d, skipped) = Doc::xml_report(xml).unwrap();
    let d = d.validate().unwrap();
    // The atom with an unknown element and the bonds to it are left out;
    // the impossible hydrogen count is dropped.
    assert_eq!(d.atoms.len(), 2);
    assert_eq!(d.bonds.len(), 1);
    assert_eq!(d.atoms[1].fixed_h, None);
    assert!(skipped.total() >= 3, "{skipped:?}");
    // A head at the tail end is the arrow drawn the other way.
    assert_eq!(d.arrows.len(), 1);
    assert!(d.arrows[0].1.x < d.arrows[0].0.x);
    // ChemDraw's +30 bends counter-clockwise from tail to head (below the
    // line here); reversed, the same curve is Bondpaper's +30.
    assert!((d.arrows[0].3 - 30.).abs() < 1e-3);
    let path = d.arrows[0].path();
    assert!(path[path.len() / 2].y > 0.1, "{path:?}");
    // An arrow without heads is a line; a skewed oval gets principal axes;
    // a three-point closed curve stays a closed curve.
    use crate::figures::FigureKind as F;
    let kinds: Vec<F> = d.figures.iter().map(|f| f.kind).collect();
    assert!(kinds.contains(&F::Line) && kinds.contains(&F::Ellipse) && kinds.contains(&F::Curve), "{kinds:?}");
    // A document with nothing readable opens empty.
    let empty = Doc::parse(r#"<CDXML><page id="1"><bioshape id="2"/></page></CDXML>"#, "cdxml").unwrap();
    assert!(empty.atoms.is_empty() && empty.figures.is_empty());
}

#[test]
fn expanded_residues_keep_their_label() {
    // A residue joined on two sides (two attachment points) is shown as
    // its label, as ChemDraw shows it.
    let xml = r#"<CDXML><page id="1"><fragment id="1">
        <n id="2" p="0 0"/>
        <n id="3" p="14.4 0" NodeType="Fragment"><fragment id="4" ConnectionOrder="7 8">
            <n id="5" p="100 100"/><n id="6" p="114 100" Element="7"/>
            <n id="7" p="90 100" NodeType="ExternalConnectionPoint"/><n id="8" p="124 100" NodeType="ExternalConnectionPoint"/>
            <b id="9" B="5" E="6"/><b id="10" B="7" E="5"/><b id="11" B="6" E="8"/></fragment>
            <t p="14.4 0"><s font="3" size="10">Xaa</s></t></n>
        <n id="12" p="28.8 0"/>
        <b id="13" B="2" E="3"/><b id="14" B="3" E="12"/></fragment></page></CDXML>"#;
    let d = Doc::parse(xml, "cdxml").unwrap();
    assert_eq!(d.atoms.len(), 3);
    assert_eq!(d.atoms[1].e, "Xaa");
    assert_eq!(d.bonds.len(), 2);
}

#[test]
fn template_documents_import_on_real_constructs() {
    // A toolbar resource is not a template document.
    assert!(crate::migrate::cdxml_text(b"CHMR\0\0-\0rest").unwrap_err().contains(".ctp"));
    assert!(crate::migrate::cdxml_text(b"VY\0\xb1\0\x03").is_err());
    let dir = scratch("items");
    std::fs::create_dir_all(&dir).unwrap();
    std::fs::write(dir.join("Rings.ctr"), b"CHMR\0\0-\0").unwrap();
    std::fs::write(dir.join("Rings.ctp"), LEGACY).unwrap();
    assert_eq!(crate::migrate::template_source(&dir.join("Rings.ctr")), dir.join("Rings.ctp"));
    let listed = crate::migrate::items_in(&dir);
    assert!(listed.iter().all(|p| p.extension().unwrap() != "ctr"), "{listed:?}");
    // Every page is read; unreadable objects are counted, drawing-only
    // groups and shapes become templates too.
    let (list, skipped) = crate::migrate::templates_report("Set", LEGACY.as_bytes()).unwrap();
    assert!(skipped >= 1, "{skipped}");
    assert!(list.iter().any(|(_, t)| !t.atoms.is_empty()));
    assert!(list.iter().any(|(_, t)| t.atoms.is_empty() && (!t.figures.is_empty() || !t.arrows.is_empty())));
    // A drawing template is stamped with its shapes.
    let (_, t) = list.iter().find(|(_, t)| t.atoms.is_empty() && !t.arrows.is_empty()).unwrap();
    let mut d = Doc::default();
    d.stamp(t, emath::vec2(10., 10.), emath::vec2(10., 10.));
    assert_eq!(d.arrows.len(), t.arrows.len());
}

#[test]
fn opening_a_chemdraw_file_reports_what_was_not_read() {
    let p = scratch("Legacy.cdxml");
    std::fs::write(&p, LEGACY).unwrap();
    let mut e = crate::editor::Editor::default();
    e.load(p.clone()).unwrap();
    assert!(e.status.starts_with("Opened Legacy.cdxml · 2 objects not read ("), "{}", e.status);
    // Saving over the file asks first, as for any unread object.
    assert!(e.save_flow.unread.is_some());
    let p = scratch("Scheme.cdxml");
    std::fs::write(&p, SCHEME).unwrap();
    let mut e = crate::editor::Editor::default();
    e.load(p).unwrap();
    assert_eq!(e.status, "Opened Scheme.cdxml");
    assert!(e.save_flow.unread.is_none());
}

// ------------------------------------------------------------ installed corpus

/// Atom and bond counts of one `<fragment>` taken straight from the XML:
/// every node is an atom, except that an expanded group (a fragment node
/// without a nickname) is replaced by its inner atoms, whose attachment
/// points and the bonds to them are not part of the drawing.
fn fragment_counts(f: roxmltree::Node, nested: bool) -> (usize, usize) {
    let is_port = |n: roxmltree::Node| n.attribute("NodeType") == Some("ExternalConnectionPoint");
    let ports: Vec<&str> = f.children().filter(|n| nested && is_port(*n)).filter_map(|n| n.attribute("id")).collect();
    let (mut atoms, mut bonds) = (0, 0);
    for n in f.children().filter(|n| n.has_tag_name("n")) {
        if nested && is_port(n) {
            continue;
        }
        let expanded = n.attribute("NodeType") == Some("Fragment")
            && crate::exchange_labels::node_label(n).is_none()
            // A group holding a generic R keeps its label (R8-V).
            && (cdxml_compat::ports(n) == 1 && !crate::visual_fix::generic_group(n) || cdxml_compat::text_label(n).is_none());
        if expanded {
            for inner in n.children().filter(|c| c.has_tag_name("fragment")) {
                let (a, b) = fragment_counts(inner, true);
                atoms += a;
                bonds += b;
            }
        } else {
            atoms += 1
        }
    }
    bonds += f
        .children()
        .filter(|b| b.has_tag_name("b"))
        .filter(|b| !ports.contains(&b.attribute("B").unwrap_or("")) && !ports.contains(&b.attribute("E").unwrap_or("")))
        .count();
    (atoms, bonds)
}
/// Atom, bond and caption counts taken straight from the XML.
fn xml_counts(text: &str) -> [usize; 3] {
    let x = roxmltree::Document::parse_with_options(text, roxmltree::ParsingOptions { allow_dtd: true, nodes_limit: 4_000_000 }).unwrap();
    let (mut atoms, mut bonds) = (0, 0);
    for f in x.descendants().filter(|n| n.has_tag_name("fragment") && !n.ancestors().skip(1).any(|a| a.has_tag_name("n"))) {
        let (a, b) = fragment_counts(f, false);
        atoms += a;
        bonds += b;
    }
    let captions = x
        .descendants()
        // Texts inside a plasmid map belong to the map (R6-5), and value
        // markers to their gel band (R10-3).
        .filter(|n| {
            n.has_tag_name("t")
                && !n.ancestors().any(|a| a.has_tag_name("n") || a.has_tag_name("objecttag") || a.has_tag_name("plasmidmap") || a.has_tag_name("gepband"))
        })
        .count();
    [atoms, bonds, captions]
}
fn counts(d: &Doc) -> Vec<usize> {
    vec![
        d.atoms.len(),
        d.bonds.len(),
        d.notes.len(),
        d.arrows.len(),
        d.figures.len(),
        d.schemes.len(),
        d.ring_fills.len(),
        d.atoms.iter().filter(|a| a.highlight.is_some()).count(),
    ]
}

#[test]
fn installed_samples_open_with_their_objects_and_save_back() {
    let Some(dir) = chemdraw_dir() else { return };
    let mut files = vec![];
    walk(&dir.join("Samples"), &["cdxml"], &mut files);
    assert_eq!(files.len(), 36);
    let mut schemes = 0;
    for p in &files {
        let name = p.file_name().unwrap().to_string_lossy();
        let text = std::fs::read_to_string(p).unwrap();
        let d = Doc::parse(&text, "cdxml").unwrap_or_else(|e| panic!("{name}: {e}"));
        let [atoms, bonds, captions] = xml_counts(&text);
        assert_eq!((d.atoms.len(), d.bonds.len(), d.notes.len()), (atoms, bonds, captions), "{name}");
        // Arrows: every `<arrow>` (and legacy arrow graphic) Bondpaper has an
        // arrow kind for; the others are drawn as lines and arcs.
        let (norm, _) = cdxml_compat::normalize(&text).unwrap();
        let x = roxmltree::Document::parse_with_options(&norm, roxmltree::ParsingOptions { allow_dtd: true, nodes_limit: 4_000_000 }).unwrap();
        let modelled = x
            .descendants()
            .filter(|n| n.has_tag_name("arrow") && !n.ancestors().any(|a| a.has_tag_name("gepband")))
            .filter(|n| crate::arrows::Shaft::from_xml(*n, emath::Vec2::ZERO, emath::vec2(10., 0.)).is_ok())
            .count();
        assert_eq!(d.arrows.len(), modelled, "{name}");
        schemes += d.schemes.len();
        // Save in place as CDXML and as CDX: everything read comes back.
        let back = Doc::parse(&d.cdxml(), "cdxml").unwrap();
        assert_eq!(counts(&back), counts(&d), "{name} CDXML");
        let cdx = Doc::from_cdx(&d.to_cdx().unwrap()).unwrap();
        assert_eq!(counts(&cdx), counts(&d), "{name} CDX");
        assert_eq!(crate::savefmt::losses(&d, "cdxml").unwrap(), None, "{name}");
    }
    // The interpreted reactions of the samples keep their roles.
    assert!(schemes >= 20, "{schemes}");
}

#[test]
fn every_installed_chemdraw_document_opens() {
    let Some(dir) = chemdraw_dir() else { return };
    let mut cdxml = vec![];
    walk(&dir, &["cdxml"], &mut cdxml);
    let mut failed = vec![];
    for p in &cdxml {
        let text = std::fs::read_to_string(p).unwrap();
        if let Err(e) = Doc::parse(&text, "cdxml") {
            failed.push(format!("{}: {e}", p.display()))
        }
    }
    assert!(failed.is_empty(), "{failed:#?}");
    let mut nicknames = vec![];
    walk(&dir.join("ChemDraw Items/Nicknames"), &["cdxml"], &mut nicknames);
    assert!(nicknames.len() >= 519, "{}", nicknames.len());
    // Template documents: every one imports with templates; the .ctr
    // beside each stands for it.
    let mut ctp = vec![];
    walk(&dir, &["ctp"], &mut ctp);
    assert_eq!(ctp.len(), 29);
    for p in &ctp {
        let (list, _) = crate::migrate::templates_report("x", &std::fs::read(p).unwrap())
            .unwrap_or_else(|e| panic!("{}: {e}", p.display()));
        assert!(!list.is_empty(), "{}", p.display());
        assert_eq!(crate::migrate::template_source(&p.with_extension("ctr")), *p);
    }
    let mut cds = vec![];
    walk(&dir, &["cds"], &mut cds);
    assert_eq!(cds.len(), 21);
    for p in &cds {
        crate::migrate::style_sheet("x", &std::fs::read(p).unwrap()).unwrap_or_else(|e| panic!("{}: {e}", p.display()));
    }
    let mut ctr = vec![];
    walk(&dir, &["ctr"], &mut ctr);
    for p in &ctr {
        assert!(crate::migrate::cdxml_text(&std::fs::read(p).unwrap()).is_err());
    }
}

/// Integration (round 6): Bondpaper's own CDXML reads back completely, also
/// for a drawing that spans most of the ±1e6 range and for a smallest TLC
/// plate drawn at a longer bond length (both found by the random sessions).
#[test]
fn own_cdxml_reads_back_at_the_limits() {
    use eframe::egui::vec2;
    let mut d = Doc::from_smiles("CC").unwrap();
    d.atoms[0].p = vec2(0., -990_000.);
    d.atoms[1].p = vec2(10., 990_000.);
    let (back, skipped) = Doc::xml_report(&d.cdxml()).unwrap();
    assert_eq!(skipped.list(), None);
    assert_eq!(back.atoms.len(), 2);
    assert!(back.atoms.iter().all(|a| a.p.abs().max_elem() < 1e6));

    let mut d = Doc::default();
    d.style.bond_length *= 1.5;
    let mut p = crate::tlc::Plate::new(vec2(0., 0.), 1);
    p.size = vec2(20., 40.);
    p.base = 6.;
    p.front = 6.;
    assert!(p.valid());
    d.plates.push(p);
    let (back, skipped) = Doc::xml_report(&d.cdxml()).unwrap();
    assert_eq!(skipped.list(), None);
    assert_eq!(back.plates.len(), 1);
}
