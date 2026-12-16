//! R5-6: TLC/gel lane modifiers, pKa estimate, and Insert placing every
//! object of the inserted drawing inside the coordinate limit.
use crate::{
    commands::Cmd,
    editor::{Editor, Tool},
    figures::{FigureKind, Figure, Pen},
    gel::Gel,
    model::Doc,
    tlc::Plate,
};
use eframe::egui::{vec2, Modifiers, Vec2};

fn plate_editor() -> Editor {
    let mut e = Editor::default();
    e.insert_plate(3);
    let mut d = e.doc.clone();
    d.plates[0].add_spot(0, 0.3);
    d.plates[0].add_spot(0, 0.7);
    d.plates[0].add_spot(1, 0.5);
    e.change(d);
    e
}
fn label_of(p: &Plate, l: usize) -> Vec2 {
    vec2(p.lane_x(l), p.p.y + p.size.y + 11.)
}

#[test]
fn ctrl_drag_of_a_lane_label_duplicates_the_lane() {
    // AC: Ctrl+drag of lane 1's label on a 3-lane plate gives 4 lanes, and
    // the copy has the same spots.
    for tool in [Tool::Select, Tool::Tlc] {
        let mut e = plate_editor();
        let plate = e.doc.plates[0].clone();
        e.tool = tool;
        e.frame.mods = Modifiers::CTRL;
        let from = label_of(&plate, 0);
        let to = label_of(&plate, 2) + vec2(30., 0.);
        let (d, _) = if tool == Tool::Select { e.select_drag(from, to, false) } else { e.gesture(tool, from, to, false) };
        e.change(d);
        let p = &e.doc.plates[0];
        assert_eq!(p.lanes.len(), 4, "{}", tool.name());
        let copies: Vec<_> = p.lanes.iter().filter(|l| l.label == "A").collect();
        assert_eq!(copies.len(), 2, "{}", tool.name());
        assert_eq!(copies[0].spots, copies[1].spots);
        assert_eq!(copies[1].spots, plate.lanes[0].spots);
        // The original keeps its slot; the copy lands where it was dropped.
        assert_eq!(p.lanes[0].label, "A");
        assert_eq!(p.lanes[3].label, "A");
        assert!(p.valid());
        // A plain drag of the label still reorders without copying.
        e.frame.mods = Modifiers::NONE;
        let (d, _) = e.select_drag(label_of(p, 1), label_of(p, 0), false);
        assert_eq!(d.plates[0].lanes.len(), 4);
        assert_eq!(d.plates[0].lanes[0].label, "B");
    }
}

#[test]
fn alt_drag_over_a_lane_shifts_it_and_survives_files() {
    let mut e = plate_editor();
    e.tool = Tool::Tlc;
    let plate = e.doc.plates[0].clone();
    let x0 = plate.lane_x(1);
    let p = vec2(x0, plate.y_for(0.15));
    e.frame.mods = Modifiers::ALT;
    let (d, _) = e.gesture(Tool::Tlc, p, p + vec2(9., 4.), true);
    e.change(d);
    let moved = &e.doc.plates[0];
    assert_eq!(moved.lanes.len(), 3, "no plate or spot was added");
    assert!((moved.lane_x(1) - (x0 + 9.)).abs() < 1e-3);
    assert_eq!(moved.lanes[1].spots, plate.lanes[1].spots, "spots move with the lane");
    // The spot is hit at its new place.
    let spot = moved.spot_pos(1, 0);
    assert!((spot.x - (x0 + 9.)).abs() < 1e-3);
    assert_eq!(moved.spot_at(spot), Some((1, 0)));
    assert_eq!(e.menu_text(Cmd::Undo), "Undo TLC Plate");
    // A big drag stops at the plate edge.
    let (d, _) = e.gesture(Tool::Tlc, spot, spot + vec2(1000., 0.), true);
    let pl = &d.plates[0];
    assert!(pl.lane_x(1) <= pl.p.x + pl.size.x - 1.99 && pl.valid());
    // .bond, CDXML and CDX keep the shift.
    for back in [
        Doc::parse(&serde_json::to_string(&e.doc).unwrap(), "bond").unwrap(),
        Doc::parse(&e.doc.cdxml(), "cdxml").unwrap(),
        Doc::from_cdx(&e.doc.to_cdx().unwrap()).unwrap(),
    ] {
        assert!((back.plates[0].lanes[1].offset - 9.).abs() < 0.01, "{}", back.plates[0].lanes[1].offset);
    }
    // Without Alt the TLC tool adds a spot instead.
    e.frame.mods = Modifiers::NONE;
    let q = vec2(e.doc.plates[0].lane_x(2), e.doc.plates[0].y_for(0.2));
    let (d, _) = e.gesture(Tool::Tlc, q, q, false);
    assert_eq!(d.plates[0].lanes[2].spots.len(), 1);
    // Old files without the field load with even lanes.
    let old: Plate = serde_json::from_str("{\"lanes\":[{\"label\":\"A\"},{\"label\":\"B\"}]}").unwrap();
    assert_eq!(old.lanes[1].offset, 0.);
}

#[test]
fn gel_marker_label_lane_shift_and_lane_copy() {
    let mut e = Editor::default();
    e.insert_gel(3);
    let g = e.doc.gels[0].clone();
    assert!(g.lanes[0].bands[2].show_size);
    let at = g.size_label_pos(0, 2);
    assert_eq!(g.size_label_at(at), Some((0, 2)));
    // Alt+drag on the marker label moves only the label.
    e.tool = Tool::Gel;
    let (d, _) = e.gesture(Tool::Gel, at, at + vec2(25., -6.), true);
    e.change(d);
    let moved = &e.doc.gels[0];
    assert_eq!(moved.lanes[0].bands[2].t, g.lanes[0].bands[2].t, "the band stays");
    assert_eq!(moved.lanes[0].bands[2].label_offset, vec2(25., -6.));
    assert_eq!(moved.lanes.len(), 3);
    assert_eq!(moved.size_label_at(at + vec2(25., -6.)), Some((0, 2)));
    let [_, hi] = moved.extent();
    assert!(hi.x >= at.x + 25.);
    for back in [
        Doc::parse(&serde_json::to_string(&e.doc).unwrap(), "bond").unwrap(),
        Doc::parse(&e.doc.cdxml(), "cdxml").unwrap(),
        Doc::from_cdx(&e.doc.to_cdx().unwrap()).unwrap(),
    ] {
        let b = &back.gels[0].lanes[0].bands[2];
        assert!((b.label_offset - vec2(25., -6.)).length() < 0.01);
    }
    // Alt+drag elsewhere in a lane shifts the lane.
    let p = vec2(moved.lane_x(2), moved.y_for(0.9));
    let x0 = moved.lane_x(2);
    let (d, _) = e.gesture(Tool::Gel, p, p - vec2(8., 0.), true);
    e.change(d);
    assert!((e.doc.gels[0].lane_x(2) - (x0 - 8.)).abs() < 1e-3);
    assert_eq!(e.doc.gels.len(), 1);
    // Alt+click still adds a band.
    let q = vec2(e.doc.gels[0].lane_x(1), e.doc.gels[0].y_for(0.4));
    let (d, _) = e.gesture(Tool::Gel, q, q, true);
    assert_eq!(d.gels[0].lanes[1].bands.len(), 1);
    // Ctrl+drag of a gel lane label duplicates the lane.
    let gel = e.doc.gels[0].clone();
    e.frame.mods = Modifiers::CTRL;
    let from = vec2(gel.lane_x(0), gel.p.y - 10.);
    let (d, _) = e.select_drag(from, from + vec2(4., 6.), false);
    assert_eq!(d.gels[0].lanes.len(), 4);
    assert_eq!(d.gels[0].lanes[0].bands.len(), d.gels[0].lanes[1].bands.len());
    assert!(d.gels.iter().all(Gel::valid));
}

fn mixed_drawing(at: Vec2) -> Doc {
    let mut d = Doc::default();
    let a = d.add(at, "C");
    let b = d.add(at + vec2(30., 0.), "O");
    d.link(a, b, 1);
    d.notes.push(crate::captions::Caption::plain(at + vec2(0., 40.), "label".into()));
    d.figures.push(Figure::new(FigureKind::Rectangle, at + vec2(-20., -20.), at + vec2(50., 20.), Pen::default()));
    d.plates.push(Plate::new(at + vec2(80., 0.), 2));
    d.gels.push(Gel::new(at + vec2(200., 0.), 2));
    d.tables.push(crate::table::Table::new(at + vec2(0., 300.), 2, 2));
    d
}

#[test]
fn insert_moves_every_object_together() {
    let mut e = Editor::default();
    let mut d = Doc::default();
    d.add(vec2(0., 0.), "C");
    d.add(vec2(30., 0.), "C");
    d.link(0, 1, 1);
    e.change(d);
    let before = e.doc.clone();
    let x = mixed_drawing(vec2(0., 0.));
    e.insert_doc(x.clone());
    let doc = &e.doc;
    assert_eq!((doc.plates.len(), doc.gels.len(), doc.tables.len()), (1, 1, 1));
    let delta = doc.atoms[2].p - x.atoms[0].p;
    assert!(delta.x > 30., "placed to the right of the drawing");
    let close = |a: Vec2, b: Vec2| (a - b).length() < 1e-3;
    assert!(close(doc.atoms[3].p, x.atoms[1].p + delta));
    assert!(close(doc.notes[0].0, x.notes[0].0 + delta));
    assert!(close(doc.figures[0].center, x.figures[0].center + delta));
    assert!(close(doc.plates[0].p, x.plates[0].p + delta));
    assert!(close(doc.gels[0].p, x.gels[0].p + delta));
    assert!(close(doc.tables[0].p, x.tables[0].p + delta));
    // Nothing of the insert overlaps the original drawing.
    let (_, hi) = before.drawing_bounds();
    assert!(doc.plates[0].p.x > hi.x && doc.notes[0].0.x > hi.x);
    // One undo step removes the whole insert.
    e.history(true);
    assert_eq!(e.doc, before);
}

#[test]
fn insert_stays_inside_the_coordinate_limit() {
    let mut e = Editor::default();
    // A drawing at the right edge of the coordinate range.
    e.change(mixed_drawing(vec2(998_000., 0.)));
    assert!(e.doc.clone().validate().is_ok());
    for _ in 0..30 {
        e.insert_doc(mixed_drawing(vec2(998_000., 0.)));
        assert!(e.doc.clone().validate().is_ok(), "the document still saves and loads");
    }
    let (lo, hi) = e.doc.bounds();
    assert!(lo.min_elem() > -crate::insert::COORD_LIMIT && hi.max_elem() < crate::insert::COORD_LIMIT);
    assert_eq!(e.doc.plates.len(), 31);
    // The .bond text reads back.
    let json = serde_json::to_string(&e.doc).unwrap();
    assert!(Doc::parse(&json, "bond").is_ok());
    // Into an empty document a drawing keeps its place when it fits.
    let mut f = Editor::default();
    f.insert_doc(mixed_drawing(vec2(100., 100.)));
    assert!((f.doc.atoms[0].p - vec2(132., 132.)).length() < 1e-3);
    // A pasted caption goes beside the drawing, not on top of it.
    let mut g = Editor::default();
    g.change(mixed_drawing(vec2(0., 0.)));
    let mut c = Doc::default();
    c.notes.push(crate::captions::Caption::plain(Vec2::ZERO, "x".into()));
    g.insert_doc(c);
    let (_, hi) = mixed_drawing(vec2(0., 0.)).drawing_bounds();
    assert!(g.doc.notes.last().unwrap().0.x > hi.x);
}

#[test]
fn chemical_properties_report_pka_estimates() {
    let p = |s: &str| crate::chemprops::chem_props(&Doc::from_smiles(s).unwrap()).unwrap();
    let row = |s: &str, k: &str| p(s).rows().into_iter().find(|r| r.0 == k).unwrap().1;
    let acid = "pKa, most acidic site";
    let base = "pKa, most basic site (conjugate acid)";
    assert_eq!(row("CC(=O)O", acid), "≈ 4.8 (carboxylic acid, estimate)");
    let v = p("CC(=O)O").pka_acid.unwrap().pka;
    assert!((4. ..=5.5).contains(&v));
    let v = p("Oc1ccccc1").pka_acid.unwrap().pka;
    assert!((9. ..=10.5).contains(&v));
    let v = p("C1=CC=[NH+]C=C1").pka_acid.unwrap().pka;
    assert!((4.5..=5.8).contains(&v));
    let v = p("CC[NH+](CC)CC").pka_acid.unwrap().pka;
    assert!((10. ..=11.5).contains(&v));
    assert!(row("c1ccncc1", base).contains("pyridine, estimate"));
    assert!(row("CCCC", acid).starts_with("none found"));
    // Henry's law and critical constants are estimated since R6-4.
    let rows = p("CCO").rows();
    assert!(rows.iter().any(|r| r.0.starts_with("Henry's law constant") && r.1.contains("estimate")));
}

/// Integration of round 7 (fuzz seed 37): a drawing almost 1e6 tall with
/// bonds shorter than L grows by L / BondLength when its CDXML is read, so
/// it must be written centred, or its far side is lost.
#[test]
fn short_bond_drawing_near_the_limit_reads_back_from_cdxml() {
    let mut d = Doc::default();
    d.style.bond_length = 32.;
    for y in [-495_000., 495_000.] {
        d.add(vec2(0., y), "C");
    }
    assert!(d.clone().validate().is_ok());
    let back = Doc::parse(&d.cdxml(), "cdxml").unwrap();
    assert_eq!(back.atoms.len(), 2);
}
