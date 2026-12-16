//! R4-7 acceptance tests: TLC spot gestures, styles, colours, side ticks,
//! transparency, Set Rf, lane reordering and the chromatography menus.
use crate::{
    chrom::{ChromAct, SpotImage, SpotStyle},
    context_menu::Target,
    editor::{Editor, Tool},
    menus::{context_layout, flat_acts, submenu, Act},
    model::Doc,
    tlc::Plate,
};
use eframe::egui::{vec2, Context, Modifiers, Vec2};

fn plate_editor() -> Editor {
    let mut e = Editor::default();
    let mut plate = Plate::new(Vec2::ZERO, 2);
    plate.add_spot(0, 0.3);
    e.doc.plates.push(plate);
    e
}

#[test]
fn ctrl_drag_duplicates_a_spot() {
    let mut e = plate_editor();
    let spot = e.doc.plates[0].spot_pos(0, 0);
    e.frame.mods = Modifiers::COMMAND;
    let (d, _) = e.select_drag(spot, spot + vec2(0., -40.), false);
    assert_eq!(d.plates[0].lanes[0].spots.len(), 2);
    assert!(d.plates[0].lanes[0].spots[1].rf > 0.3);
    // A Ctrl+click alone does not copy.
    let (d, _) = e.select_drag(spot, spot, false);
    assert_eq!(d.plates[0].lanes[0].spots.len(), 1);
    // The TLC tool does the same.
    let (d, _) = e.gesture(Tool::Tlc, spot, spot + vec2(0., -40.), false);
    assert_eq!(d.plates.len(), 1);
    assert_eq!(d.plates[0].lanes[0].spots.len(), 2);
}

#[test]
fn shift_drag_resizes_and_smears() {
    let mut e = plate_editor();
    let c = e.doc.plates[0].spot_pos(0, 0);
    e.frame.mods = Modifiers::SHIFT;
    // Lower half, dragged right and down: wider, with a tail.
    let (d, _) = e.select_drag(c + vec2(2., 2.), c + vec2(6., 22.), false);
    let s = &d.plates[0].lanes[0].spots[0];
    assert!((s.size - 10.).abs() < 1e-3, "{}", s.size);
    assert!(s.tail > 0.1 && s.rf == 0.3);
    // Upper half, dragged up: taller.
    let (d, _) = e.select_drag(c + vec2(-1., -2.), c + vec2(-1., -6.), false);
    let s = &d.plates[0].lanes[0].spots[0];
    assert!((s.ry() - (4.2 + 4.)).abs() < 1e-3, "{}", s.ry());
    assert!(d.plates[0].valid());
}

#[test]
fn styles_and_colours_survive_cdxml_and_cdx() {
    let ctx = Context::default();
    let mut e = plate_editor();
    let mut d = e.doc.clone();
    d.plates[0].add_spot(1, 0.6);
    d.plates[0].add_spot(1, 0.8);
    e.change(d);
    let spots: Vec<Vec2> = [(0, 0), (1, 0), (1, 1)].iter().map(|&(l, s)| e.doc.plates[0].spot_pos(l, s)).collect();
    e.act(Act::Chrom(spots[0], ChromAct::Style(SpotStyle::Hollow)), &ctx);
    e.act(Act::Chrom(spots[0], ChromAct::Color(Some([200, 30, 30]))), &ctx);
    e.act(Act::Chrom(spots[1], ChromAct::Style(SpotStyle::HollowDoubled)), &ctx);
    e.act(Act::Chrom(spots[1], ChromAct::Color(Some([20, 80, 200]))), &ctx);
    e.act(Act::Chrom(spots[2], ChromAct::Style(SpotStyle::Dashed)), &ctx);
    e.act(Act::Chrom(spots[2], ChromAct::PlateTicks), &ctx);
    e.act(Act::Chrom(spots[2], ChromAct::PlateTransparent), &ctx);
    let png = {
        let mut img = image::RgbaImage::new(40, 20);
        for (x, _, p) in img.enumerate_pixels_mut() {
            *p = image::Rgba([if x < 20 { 255 } else { 0 }, 0, 0, 255]);
        }
        let mut out = std::io::Cursor::new(vec![]);
        img.write_to(&mut out, image::ImageFormat::Png).unwrap();
        out.into_inner()
    };
    let img = SpotImage::from_bytes(&png).unwrap();
    assert_eq!((img.w, img.h), (24, 12));
    e.set_item_image(spots[2], Some(img.clone()));
    let pl = &e.doc.plates[0];
    assert!(pl.ticks && pl.transparent);
    assert_eq!(pl.lanes[0].spots[0].style, SpotStyle::Hollow);
    assert!(!pl.marks().is_empty());
    for back in [
        Doc::parse(&e.doc.cdxml(), "cdxml").unwrap(),
        Doc::from_cdx(&e.doc.to_cdx().unwrap()).unwrap(),
        Doc::parse(&serde_json::to_string(&e.doc).unwrap(), "bond").unwrap(),
    ] {
        let (a, b) = (&e.doc.plates[0], &back.plates[0]);
        assert!(b.ticks && b.transparent);
        for (la, lb) in a.lanes.iter().zip(&b.lanes) {
            assert_eq!(la.spots.len(), lb.spots.len());
            for (x, y) in la.spots.iter().zip(&lb.spots) {
                assert_eq!((x.style, x.color), (y.style, y.color));
                assert_eq!(x.image, y.image);
            }
        }
    }
    // Remove Custom Spot and per-plate style for every spot.
    e.act(Act::Chrom(spots[2], ChromAct::RemoveImage), &ctx);
    assert!(e.doc.plates[0].lanes[1].spots[1].image.is_none());
    e.act(Act::Chrom(spots[2], ChromAct::AllStyle(SpotStyle::Bold)), &ctx);
    assert!(e.doc.plates[0].lanes.iter().flat_map(|l| &l.spots).all(|s| s.style == SpotStyle::Bold));
}

#[test]
fn side_ticks_and_transparent_change_the_drawing() {
    let mut p = Plate::new(Vec2::ZERO, 2);
    let n = p.marks().len();
    p.ticks = true;
    assert_eq!(p.marks().len(), n + 4);
    p.transparent = true;
    assert!(matches!(&p.marks()[0], crate::render::Mark::Path(_, pen) if !pen.filled));
}

#[test]
fn set_rf_lane_reorder_and_erase_last_spot() {
    let ctx = Context::default();
    let mut e = plate_editor();
    let spot = e.doc.plates[0].spot_pos(0, 0);
    e.act(Act::Chrom(spot, ChromAct::SetRf), &ctx);
    assert!(matches!(e.tlc.dialog, Some(crate::chrom::Dialog::SetRf { value, .. }) if (value - 0.3).abs() < 1e-6));
    assert!(e.set_rf_at(spot, 0.72));
    assert!((e.doc.plates[0].lanes[0].spots[0].rf - 0.72).abs() < 1e-6);
    assert_eq!(e.menu_text(crate::commands::Cmd::Undo), "Undo Set Rf");
    // Dragging the label of lane A onto lane B swaps them.
    let pl = e.doc.plates[0].clone();
    let label = vec2(pl.lane_x(0), pl.p.y + pl.size.y + 11.);
    let (d, _) = e.select_drag(label, vec2(pl.lane_x(1), label.y), false);
    assert_eq!(d.plates[0].lanes[1].label, "A");
    assert_eq!(d.plates[0].lanes[1].spots.len(), 1);
    // Erasing the only spot of lane A deletes the lane.
    let spot = e.doc.plates[0].spot_pos(0, 0);
    let (d, _) = e.gesture(Tool::Erase, spot, spot, false);
    assert_eq!(d.plates[0].lanes.len(), 1);
    assert_eq!(d.plates[0].lanes[0].label, "B");
}

#[test]
fn context_menus_list_the_chromatography_entries() {
    let ctx = Context::default();
    let mut e = plate_editor();
    let spot = e.doc.plates[0].spot_pos(0, 0);
    assert_eq!(e.context_press(spot), Target::Plate);
    let items = context_layout(&e, Target::Plate, spot);
    let names: Vec<String> = flat_acts(&items).into_iter().map(|a| a.0).collect();
    for n in [
        "Show Rf", "Set Rf…", "Delete Spot", "Set Custom Spot…", "Remove Custom Spot", "Filled", "Hollow", "Dashed",
        "Bold", "Doubled", "Hollow Doubled", "Show Side Ticks", "Transparent", "Show Origin", "Show Solvent Front",
        "Show Borders", "Add Spot", "Add Lane", "Duplicate Lane", "Delete Lane",
    ] {
        assert!(names.iter().any(|x| x == n), "{n}");
    }
    assert!(submenu(&items, "Colors").is_some() && submenu(&items, "TLC Spots").is_some());
    // Gel and band menus.
    e.insert_gel(3);
    let g = e.doc.gels[0].clone();
    let band = g.band_pos(0, 2);
    assert_eq!(e.context_press(band), Target::Plate);
    let items = context_layout(&e, Target::Plate, band);
    let names: Vec<String> = flat_acts(&items).into_iter().map(|a| a.0).collect();
    for n in [
        "Show Size", "Set Size…", "Delete Band", "Set Custom Band…", "Remove Custom Band", "Show Borders",
        "Show Scale", "Show Lane Labels", "Set Range…", "Transparent", "Mass", "Log(Mass)", "Distance",
        "Add Bands…", "Add Lane", "Duplicate Lane", "Delete Lane", "Delete Gel",
    ] {
        assert!(names.iter().any(|x| x == n), "{n}");
    }
    for (_, a, enabled) in flat_acts(&items) {
        // Dialog and file-picker entries only open windows; run the rest.
        if enabled && !matches!(a, Act::Chrom(_, ChromAct::CustomImage)) {
            e.act(a, &ctx);
            assert!(e.doc.gels.iter().all(|g| g.valid()));
            if e.doc.gels.is_empty() {
                break;
            }
        }
    }
    e.history(true);
    // Set Size moves the band; the units switch changes the scale labels.
    let mut e2 = Editor::default();
    e2.insert_gel(2);
    let b = e2.doc.gels[0].band_pos(0, 1);
    e2.set_size_at(b, 300.).unwrap();
    let g = &e2.doc.gels[0];
    assert!((g.mass(g.lanes[0].bands[1].t) - 300.).abs() < 0.5);
    let bp = g.band_pos(0, 1);
    assert!(e2.set_size_at(b, 1e9).is_err());
    e2.act(Act::Chrom(bp, ChromAct::GelUnits(crate::gel::Units::LogMass)), &ctx);
    let labels: Vec<String> = e2.doc.gels[0].ticks().into_iter().map(|t| t.1).collect();
    assert_eq!(labels, ["1", "2", "3", "4", "5", "6"]);
}
