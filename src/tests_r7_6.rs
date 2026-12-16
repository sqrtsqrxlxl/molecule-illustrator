//! Round 7, package 6: plasmid region and marker editing, SPC import,
//! spectrum integrals and overlays, and Mass Spec Analysis.
//!
//! Every fixture is written here or by hand (`tests/fixtures`); SPC files
//! are built in memory by `crate::spc::write`.
use crate::bioshapes::{Bio, PT};
use crate::context_menu::Target;
use crate::editor::{Editor, Tool};
use crate::menus::{context_layout, Act, Item};
use crate::ms_analysis::Mode;
use crate::plasmid::PlasmidMap;
use crate::plasmid_edit::{self as pe, Fill, LineStyle, PAct, Part};
use crate::spc::write::{spc, Sub};
use crate::spectrum::{Class, Spectrum};
use crate::spectrum_ext::{self as sx, SAct};
use eframe::egui::{vec2, Context, Vec2};

fn map(e: &Editor, i: usize) -> &PlasmidMap {
    match e.doc.figures[i].bio.as_deref() {
        Some(Bio::Plasmid(p)) => p,
        _ => panic!("not a map"),
    }
}
fn maps(d: &crate::model::Doc) -> Vec<&PlasmidMap> {
    d.figures.iter().filter_map(|f| pe::map_of(f)).collect()
}
fn extra<'a>(x: &'a [(String, String)], k: &str) -> Option<&'a str> {
    x.iter().find(|e| e.0 == k).map(|e| e.1.as_str())
}
/// Runs a tool gesture from `p` to `q` and commits it.
fn drag(e: &mut Editor, tool: Tool, p: Vec2, q: Vec2) {
    e.tool = tool;
    let (d, ids) = e.gesture(tool, p, q, false);
    e.selection = ids;
    e.change(d);
}
fn texts(f: &crate::figures::Figure) -> Vec<String> {
    f.marks()
        .filter_map(|m| match m {
            crate::render::Mark::Text(_, t, _, _) => Some(t),
            _ => None,
        })
        .collect()
}
fn act(e: &mut Editor, a: Act) {
    e.act(a, &Context::default())
}
fn has_act(items: &[Item], text: &str) -> bool {
    items.iter().any(|i| match i {
        Item::Act { text: t, .. } => t == text,
        Item::Sub(_, v, _) => has_act(v, text),
        _ => false,
    })
}

// ------------------------------------------------------------ plasmid maps

/// A map placed with the tool, at the origin of a fresh editor.
fn new_map() -> (Editor, Vec2, f32) {
    let mut e = Editor::default();
    let c = vec2(400., 400.);
    drag(&mut e, Tool::Plasmid, c, c);
    let r = e.doc.figures[0].x.length();
    (e, c, r)
}
/// The world point at `deg` clockwise from the top, `r` from `c`.
fn at(c: Vec2, r: f32, deg: f32) -> Vec2 {
    let a = deg.to_radians();
    c + vec2(a.sin(), -a.cos()) * r
}

#[test]
fn plasmid_tool_places_maps_regions_and_markers() {
    let (mut e, c, r) = new_map();
    assert_eq!(e.doc.figures.len(), 1);
    assert!((r - pe::DEFAULT_RADIUS).abs() < 1e-3);
    let m = map(&e, 0);
    assert_eq!(m.base_pairs, Some(2000));
    assert_eq!(m.title.as_ref().unwrap().text, "2000 bp");
    assert!(m.ring);
    // A drag gives a map of that radius.
    let mut e2 = Editor::default();
    drag(&mut e2, Tool::Plasmid, vec2(0., 0.), vec2(90., 0.));
    assert!((e2.doc.figures[0].x.length() - 90.).abs() < 1e-3);

    // Drag along the ring from the top to the right: 0–500 bp, arrow at the end.
    drag(&mut e, Tool::Plasmid, at(c, r, 0.5), at(c, r, 90.));
    let m = map(&e, 0);
    assert_eq!(m.regions.len(), 1);
    let g = &m.regions[0];
    assert_eq!(pe::region_bp(m, g), (3., 500.));
    assert!(g.tail && !g.head && g.filled);
    assert_eq!(extra(&g.extra, "RegionStart"), Some("3"));
    assert_eq!(extra(&g.extra, "RegionEnd"), Some("500"));
    assert_eq!(extra(&g.extra, "ArrowheadTail"), Some("Full"));
    // Dragging the other way points the arrow back.
    drag(&mut e, Tool::Plasmid, at(c, r, 270.), at(c, r, 180.));
    let g = &map(&e, 0).regions[1];
    assert_eq!(pe::region_bp(map(&e, 0), g), (1000., 1500.));
    assert!(g.head && !g.tail);
    // A click on the ring is a marker labelled with its position.
    drag(&mut e, Tool::Plasmid, at(c, r, 315.), at(c, r, 315.));
    let m = map(&e, 0);
    assert_eq!(m.markers.len(), 1);
    assert_eq!(m.markers[0].label.as_ref().unwrap().text, "1750");
    assert_eq!(extra(&m.markers[0].extra, "Value"), Some("1750"));
    assert!(texts(&e.doc.figures[0]).contains(&"1750".to_string()));
    // A click inside a region selects the map and adds nothing.
    drag(&mut e, Tool::Plasmid, at(c, r, 225.), at(c, r, 225.));
    assert_eq!(map(&e, 0).markers.len(), 1);
    assert_eq!(e.selection.figures, vec![0]);
    // Each step is one undoable edit.
    let ctx = Context::default();
    e.exec(crate::commands::Cmd::Undo, &ctx);
    assert_eq!(map(&e, 0).markers.len(), 0);
    e.exec(crate::commands::Cmd::Redo, &ctx);
    assert_eq!(map(&e, 0).markers.len(), 1);
}

#[test]
fn regions_and_markers_move_and_resize_by_dragging() {
    let (mut e, c, r) = new_map();
    let f = &mut e.doc.figures[0];
    pe::add_region(f, 100., 400., 1.).unwrap();
    pe::add_marker(f, 1000., "EcoRI", 1.).unwrap();
    let a = |bp: f32| bp / 2000. * 360.;
    // Drag the end of the region from 400 to 600 bp.
    drag(&mut e, Tool::Plasmid, at(c, r, a(400.)), at(c, r, a(600.)));
    assert_eq!(pe::region_bp(map(&e, 0), &map(&e, 0).regions[0]), (100., 600.));
    // Drag the start from 100 to 50 bp.
    drag(&mut e, Tool::Plasmid, at(c, r, a(100.)), at(c, r, a(50.)));
    assert_eq!(pe::region_bp(map(&e, 0), &map(&e, 0).regions[0]), (50., 600.));
    // Drag the middle 200 bp on: the length stays.
    drag(&mut e, Tool::Plasmid, at(c, r, a(300.)), at(c, r, a(500.)));
    let m = map(&e, 0);
    assert_eq!(pe::region_bp(m, &m.regions[0]), (250., 800.));
    assert_eq!(extra(&m.regions[0].extra, "RegionStart"), Some("250"));
    // Drag the marker's leader from 1000 to 1100 bp; the label follows.
    let label_before = m.markers[0].label.as_ref().unwrap().at;
    let lead = at(c, r + 4. * PT, a(1000.));
    assert_eq!(pe::part_at(&e.doc.figures[0], m, lead, 3.), Some(Part::Marker(0)));
    drag(&mut e, Tool::Plasmid, lead, at(c, r, a(1100.)));
    let m = map(&e, 0);
    assert!((pe::bp_of(m, m.markers[0].angle) - 1100.).abs() < 1e-9);
    assert_eq!(extra(&m.markers[0].extra, "Value"), Some("1100"));
    assert!((m.markers[0].label.as_ref().unwrap().at - label_before).length() > 0.01);
    // Drag the label itself: it moves by the drag, the leader ends on it.
    let f = &e.doc.figures[0];
    let lab = crate::plasmid::world(f, m.markers[0].label.as_ref().unwrap().at);
    assert_eq!(pe::part_at(f, m, lab, 3.), Some(Part::MarkerLabel(0)));
    drag(&mut e, Tool::Plasmid, lab, lab + vec2(30., 12.));
    let f = &e.doc.figures[0];
    let m = map(&e, 0);
    let moved = crate::plasmid::world(f, m.markers[0].label.as_ref().unwrap().at);
    assert!((moved - lab - vec2(30., 12.)).length() < 1e-2);
    let (_, end) = m.markers[0].leader.unwrap();
    let end = crate::plasmid::world(f, end);
    let half = m.markers[0].label.as_ref().unwrap().half;
    assert!((end - moved).x.abs() <= half.x + 1e-2 && (end - moved).y.abs() <= half.y + 1e-2);
    // The map still moves and turns as one object.
    e.doc.figures[0].map(&|p| p + vec2(50., 0.));
    assert!((pe::region_bp(map(&e, 0), &map(&e, 0).regions[0]).0 - 250.).abs() < 1e-9);
}

#[test]
fn region_styles_names_and_base_pairs_write_back() {
    let (mut e, _, _) = new_map();
    let k = e.doc.style.scale;
    let f = &mut e.doc.figures[0];
    pe::add_region(f, 100., 700., k).unwrap();
    pe::add_region(f, 1200., 1500., k).unwrap();
    pe::add_marker(f, 900., "BamHI", k).unwrap();
    pe::set_line(f, 0, LineStyle::Dashed);
    pe::set_fill(f, 0, Fill::Shaded);
    pe::toggle_arrow(f, 0, true, k);
    pe::set_region_name(f, 0, "AmpR");
    pe::set_line(f, 1, LineStyle::Bold);
    pe::set_fill(f, 1, Fill::None);
    if let Some(Bio::Plasmid(m)) = f.bio.as_deref_mut() {
        m.regions[1].rgb = [10, 20, 200];
    }
    pe::set_marker_text(f, 0, "BamHI (900)");
    assert!(texts(f).contains(&"AmpR".to_string()));
    assert!(texts(f).contains(&"BamHI (900)".to_string()));
    // Dashed and bold outlines are drawn as such.
    let paths: Vec<crate::figures::Pen> = f
        .marks()
        .filter_map(|m| match m {
            crate::render::Mark::Path(_, p) if p.filled || p.rgb == [10, 20, 200] => Some(p),
            _ => None,
        })
        .collect();
    assert!(paths.iter().any(|p| p.dashed));
    assert!(paths.iter().any(|p| p.rgb == [10, 20, 200] && p.width > f.pen.width * 2.));

    let xml = e.doc.cdxml();
    for s in [r#"LineType="Dashed""#, r#"LineType="Bold""#, r#"BondpaperName="AmpR""#, r#"FillType="Shaded""#, r#"ArrowheadHead="Full""#, r#"RegionStart="100""#, r#"RegionEnd="1500""#, r#"Value="900""#] {
        assert!(xml.contains(s), "{s}: {xml}");
    }
    for back in [crate::model::Doc::parse(&xml, "cdxml").unwrap(), crate::model::Doc::from_cdx(&e.doc.to_cdx().unwrap()).unwrap()] {
        let m = maps(&back)[0];
        assert_eq!(m.regions.len(), 2);
        assert_eq!(pe::region_name(&m.regions[0]), "AmpR");
        assert_eq!(pe::line_style(&m.regions[0]), LineStyle::Dashed);
        assert_eq!(pe::line_style(&m.regions[1]), LineStyle::Bold);
        assert_eq!(Fill::of(&m.regions[0]), Fill::Shaded);
        assert_eq!(Fill::of(&m.regions[1]), Fill::None);
        assert!(m.regions[0].head && m.regions[0].tail);
        assert_eq!(m.regions[1].rgb, [10, 20, 200]);
        assert_eq!(pe::region_bp(m, &m.regions[0]), (100., 700.));
        assert_eq!(m.markers[0].label.as_ref().unwrap().text, "BamHI (900)");
        assert!((pe::bp_of(m, m.markers[0].angle) - 900.).abs() < 1e-9);
        assert!((m.regions[0].shaft - 8. * PT).abs() < 0.05, "{}", m.regions[0].shaft);
    }
    // Set Base Pairs keeps positions in base pairs and the title follows.
    let f = &mut e.doc.figures[0];
    pe::set_base_pairs(f, 4000, k);
    let m = pe::map_of(f).unwrap();
    assert_eq!(m.title.as_ref().unwrap().text, "4000 bp");
    assert_eq!(pe::region_bp(m, &m.regions[0]), (100., 700.));
    assert!((m.regions[0].start - 9.).abs() < 1e-3);
    assert!((pe::bp_of(m, m.markers[0].angle) - 900.).abs() < 1e-9);
    // Shrinking drops what starts past the end and cuts what runs over.
    pe::add_region(f, 800., 1100., k).unwrap();
    pe::set_base_pairs(f, 1000, k);
    let m = pe::map_of(f).unwrap();
    assert_eq!(m.regions.len(), 2, "1200–1500 is gone");
    assert_eq!(pe::region_bp(m, &m.regions[0]), (100., 700.));
    assert_eq!(pe::region_bp(m, &m.regions[1]), (800., 1000.));
    assert_eq!(m.markers.len(), 1);
    pe::show_base_pairs(f, false);
    assert!(pe::map_of(f).unwrap().title.is_none());
    pe::show_base_pairs(f, true);
    assert_eq!(pe::map_of(f).unwrap().title.as_ref().unwrap().text, "1000 bp");
}

#[test]
fn editing_a_chemdraw_map_keeps_its_attributes_in_step() {
    let d = crate::model::Doc::parse(include_str!("../tests/fixtures/chemdraw/plasmid_map.cdxml"), "cdxml").unwrap();
    let mut e = Editor { doc: d, ..Default::default() };
    let k = e.doc.style.scale;
    let i = e.doc.figures.iter().position(|f| pe::map_of(f).is_some()).unwrap();
    let f = &mut e.doc.figures[i];
    assert_eq!(pe::region_bp(pe::map_of(f).unwrap(), &pe::map_of(f).unwrap().regions[0]), (100., 400.));
    pe::set_region(f, 0, 200., 650., k);
    pe::rotate_region(f, 1, 36., k); // 200 bp on
    pe::delete_region(f, 2);
    pe::delete_marker(f, 1);
    pe::move_marker(f, 0, 180., k);
    let xml = e.doc.cdxml();
    assert!(xml.contains(r#"RegionStart="200""#) && xml.contains(r#"RegionEnd="650""#), "{xml}");
    assert!(xml.contains(r#"RegionStart="1200""#) && xml.contains(r#"RegionEnd="1500""#));
    assert!(xml.contains(r#"AngularSize="81""#), "the stored angular size follows");
    assert!(xml.contains(r#"Value="1000""#) && !xml.contains("BamHI"));
    let back = crate::model::Doc::parse(&xml, "cdxml").unwrap();
    let m = maps(&back)[0];
    assert_eq!(m.regions.len(), 2);
    assert_eq!(m.markers.len(), 1);
    assert_eq!(pe::region_bp(m, &m.regions[0]), (200., 650.));
    // The original arrow sizes are written back from the region.
    assert!(xml.contains(r#"ArrowShaftSpacing="800""#) && xml.contains(r#"HeadSize="1000""#), "{xml}");
    assert_eq!(crate::savefmt::losses(&e.doc, "cdxml").unwrap(), None);
}

#[test]
fn plasmid_context_menu_and_bar_actions() {
    let (mut e, c, r) = new_map();
    let k = e.doc.style.scale;
    pe::add_region(&mut e.doc.figures[0], 0., 500., k);
    pe::add_marker(&mut e.doc.figures[0], 1000., "X", k);
    let on_region = at(c, r, 45.);
    let items = context_layout(&e, Target::Figure(0), on_region);
    for t in ["Set Base Pairs…", "Show Base Pairs", "Regions…", "Markers…", "Delete Region", "Arrow at Start", "Arrow at End", "Dashed", "Shaded"] {
        assert!(has_act(&items, t), "{t}");
    }
    assert!(!has_act(&items, "Delete Marker"));
    act(&mut e, Act::Plasmid(PAct::RegionLine(0, 0, LineStyle::Bold)));
    assert_eq!(pe::line_style(&map(&e, 0).regions[0]), LineStyle::Bold);
    act(&mut e, Act::Plasmid(PAct::RegionArrow(0, 0, true)));
    assert!(map(&e, 0).regions[0].head);
    act(&mut e, Act::Plasmid(PAct::RegionFill(0, 0, Fill::Faded)));
    assert_eq!(Fill::of(&map(&e, 0).regions[0]), Fill::Faded);
    act(&mut e, Act::Plasmid(PAct::ShowBasePairs(0)));
    assert!(map(&e, 0).title.is_none());
    let on_marker = at(c, r + 4. * PT, 180.);
    assert!(has_act(&context_layout(&e, Target::Figure(0), on_marker), "Delete Marker"));
    act(&mut e, Act::Plasmid(PAct::DeleteMarker(0, 0)));
    assert!(map(&e, 0).markers.is_empty());
    act(&mut e, Act::Plasmid(PAct::DeleteRegion(0, 0)));
    assert!(map(&e, 0).regions.is_empty());
    // "Regions…" selects the map so its bar shows.
    e.selection = Default::default();
    act(&mut e, Act::Plasmid(PAct::Open(0, pe::Section::Regions)));
    assert_eq!(pe::selected(&e), Some(0));
    // Every new tool has help and a palette button.
    for t in [Tool::Plasmid, Tool::Integrate] {
        assert!(!crate::toolhelp::tool_help(t).is_empty());
        assert!(crate::palette::groups().iter().any(|g| g.choices.contains(&crate::palette::Choice::Tool(t))), "{}", t.name());
    }
}

// ------------------------------------------------------------ SPC

/// Gaussian lines (centre, height, width) sampled at `xs`.
fn lines(xs: impl Iterator<Item = f64>, peaks: &[(f64, f64, f64)]) -> Vec<f64> {
    xs.map(|x| peaks.iter().map(|&(c, h, w)| h * (-((x - c) / w).powi(2)).exp()).sum()).collect()
}
fn ir_spc(exp: Option<i8>, short: bool) -> Vec<u8> {
    // 4000 → 400 cm-1 every 4 cm-1, absorbance bands at 2960, 1715 and 1220.
    let n = 901;
    let xs = (0..n).map(|i| 4000. - 4. * i as f64);
    let ys = lines(xs, &[(2960., 0.4, 20.), (1716., 1.0, 12.), (1220., 0.6, 16.)]);
    spc(0, 4, 1, 2, 4000., 400., "Acetone IR (test)", exp, short, None, &[Sub { xs: None, ys }])
}

#[test]
fn spc_float_and_integer_files_import() {
    for (exp, short) in [(None, false), (Some(2), false), (Some(2), true)] {
        let s = crate::spc::parse(&ir_spc(exp, short)).unwrap();
        assert_eq!(s.class, Class::Infrared, "{exp:?}");
        assert_eq!(s.title, "Acetone IR (test)");
        assert_eq!((s.x_label.as_str(), s.x_type.as_str(), s.y_type.as_str()), ("cm-1", "Wavenumbers", "Absorbance"));
        assert_eq!(s.count(), 901);
        assert_eq!(s.view, [4000., 400.], "wavenumbers read right to left");
        assert!(!s.inverted);
        let xs: Vec<f64> = s.peaks.iter().map(|p| p.x).collect();
        assert_eq!(xs, vec![1220., 1716., 2960.], "{exp:?} {short}");
        let tol = if short { 1e-3 } else { 1e-6 };
        assert!((s.value_at(1716.) - 1.0).abs() < tol, "{}", s.value_at(1716.));
    }
}

#[test]
fn spc_xy_multifile_big_endian_and_old_files() {
    // A mass spectrum with its own x values per subfile (TXYXYS).
    let xs = vec![15f32, 28., 29., 31., 32.];
    let ys = vec![10., 6., 45., 100., 68.];
    let b = spc(0x40, 9, 9, 13, 0., 0., "Methanol (test)", None, false, None, &[Sub { xs: Some(xs.clone()), ys: ys.clone() }]);
    let s = crate::spc::parse(&b).unwrap();
    assert_eq!(s.class, Class::MassSpectrum);
    assert!(s.sticks);
    assert_eq!(s.points.len(), 5);
    assert_eq!(s.x_label, "m/z");
    assert!(crate::ms_analysis::applies(&s));
    // Shared x values (TXVALS).
    let b = spc(0, 0, 3, 2, 0., 0., "UV", None, false, Some(&[200., 250., 260., 300.]), &[Sub { xs: None, ys: vec![0.1, 0.9, 0.5, 0.2] }]);
    let s = crate::spc::parse(&b).unwrap();
    assert_eq!(s.class, Class::UVVis);
    assert_eq!(s.points, vec![[200., 0.1f32 as f64], [250., 0.9f32 as f64], [260., 0.5f32 as f64], [300., 0.2f32 as f64]]);
    // A multifile: three subfiles become the spectrum and two overlays.
    let sub = |k: f64| Sub { xs: None, ys: lines((0..101).map(f64::from), &[(50., k, 5.)]) };
    let b = spc(0, 0, 0, 0, 0., 100., "Kinetics", None, false, None, &[sub(1.), sub(2.), sub(3.)]);
    let s = crate::spc::parse(&b).unwrap();
    assert_eq!(s.overlays.len(), 2);
    assert_eq!(s.title, "Kinetics · 1");
    assert_eq!(s.overlays[1].title, "Kinetics · z = 20");
    assert!((s.overlays[1].xy().map(|p| p.1).fold(0., f64::max) - 3.).abs() < 1e-5);
    assert_ne!(s.overlays[0].rgb, s.overlays[1].rgb);
    // Big-endian new format: same file with every number reversed.
    let mut be = vec![0u8; 512];
    be[1] = 0x4C;
    be[2] = 10;
    be[3] = 0x80;
    be[4..8].copy_from_slice(&3u32.to_be_bytes());
    be[8..16].copy_from_slice(&10f64.to_be_bytes());
    be[16..24].copy_from_slice(&0f64.to_be_bytes());
    be[28] = 10;
    be.extend([0u8; 32]);
    for y in [1f32, 5., 2.] {
        be.extend(y.to_be_bytes())
    }
    let s = crate::spc::parse(&be).unwrap();
    assert_eq!(s.class, Class::Nmr);
    assert_eq!((s.x_first, s.x_step), (10., -5.));
    assert_eq!(s.ys, vec![1., 5., 2.]);
    assert_eq!(s.x_label, "ppm");
    // Old format: 32-bit integers with swapped words, exponent 2^(e−32).
    let mut old = vec![0u8; 256];
    old[1] = 0x4D;
    old[2..4].copy_from_slice(&16i16.to_le_bytes());
    old[4..8].copy_from_slice(&3f32.to_le_bytes());
    old[8..12].copy_from_slice(&100f32.to_le_bytes());
    old[12..16].copy_from_slice(&300f32.to_le_bytes());
    old[16] = 3;
    for v in [65536i32 * 3, 65536 * 7, 32768] {
        // value × 2^(16 − 32): 3, 7, 0.5
        let b = v.to_le_bytes();
        old.extend([b[2], b[3], b[0], b[1]]);
    }
    let s = crate::spc::parse(&old).unwrap();
    assert_eq!(s.ys, vec![3., 7., 0.5]);
    assert_eq!((s.x_first, s.x_step), (100., 100.));
    assert_eq!(s.x_label, "nm");
}

#[test]
fn spc_bad_files_are_errors_and_open_from_disk() {
    let good = ir_spc(None, false);
    assert!(crate::spc::parse(&good[..300]).is_err());
    assert!(crate::spc::parse(&good[..600]).is_err());
    assert!(crate::spc::parse(b"##TITLE= not spc").is_err());
    let mut bad = good.clone();
    bad[1] = 0x20;
    assert!(crate::spc::parse(&bad).is_err());
    // Mutations never panic.
    let mut seed = 7u64;
    for _ in 0..400 {
        let mut b = good.clone();
        for _ in 0..4 {
            seed = seed.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
            let i = (seed >> 33) as usize % 600;
            b[i] = (seed >> 13) as u8;
        }
        let cut = 256 + (seed >> 40) as usize % (b.len() - 256);
        let _ = crate::spc::parse(&b);
        let _ = crate::spc::parse(&b[..cut]);
    }
    assert!(crate::shell::OPENABLE.contains(&"spc"));
    assert!(crate::prefs::OPEN_FILTERS.iter().any(|f| f.0 == "spc"));
    let dir = std::env::temp_dir().join(format!("bondpaper-r76-{}", std::process::id()));
    std::fs::create_dir_all(&dir).unwrap();
    let p = dir.join("ir.spc");
    std::fs::write(&p, &good).unwrap();
    let d = crate::shell::read_doc(&p).unwrap();
    assert_eq!(d.figures.len(), 1);
    assert_eq!(crate::spectrum::summary(&d).unwrap(), "Spectrum: Acetone IR (test) · 901 points · 3 peaks");
    let mut e = Editor::default();
    e.insert_file(&p).unwrap();
    assert!(e.doc.figures[0].spectrum.is_some());
    // An SPC overlays a selected spectrum from the Spectrum bar's file.
    sx::overlay_file(&mut e, 0, &p);
    assert_eq!(e.doc.figures[0].spectrum.as_deref().unwrap().overlays.len(), 1);
    let _ = std::fs::remove_dir_all(&dir);
}

// ------------------------------------------------------------ integrals

/// An NMR-like spectrum: three lines with areas 3 : 2 : 1 on a raised
/// baseline.
fn nmr() -> Spectrum {
    let n = 2001;
    let xs = (0..n).map(|i| 10. - 0.005 * i as f64);
    let w = 0.03;
    let ys: Vec<f64> = lines(xs, &[(1.2, 3., w), (4.1, 2., w), (7.3, 1., w)]).into_iter().map(|y| y + 0.25).collect();
    let mut s = Spectrum { class: Class::Nmr, x_first: 10., x_step: -0.005, ys, x_label: "ppm".into(), ..Default::default() };
    s.finish(false);
    s
}

#[test]
fn integrals_measure_relative_areas() {
    let mut s = nmr();
    for (a, b) in [(1.0, 1.4), (3.9, 4.3), (7.1, 7.5)] {
        sx::add_integral(&mut s, b, a).unwrap();
    }
    let v = sx::values(&s);
    assert_eq!(v.len(), 3);
    for (got, want) in v.iter().zip([3., 2., 1.]) {
        assert!((got - want).abs() < 0.02, "{v:?}");
    }
    // Giving the 2 H line the value 4 doubles all of them.
    assert!(sx::set_value(&mut s, 1, 4.));
    let v = sx::values(&s);
    assert!((v[0] - 6.).abs() < 0.05 && (v[2] - 2.).abs() < 0.05, "{v:?}");
    // A region without a line has no area; it is still listed.
    sx::add_integral(&mut s, 5.5, 5.8).unwrap();
    assert!(sx::values(&s)[2].abs() < 1e-6);
    // Stick spectra add their sticks.
    let ms = crate::spectrum::doc_from_jcamp(include_str!("../tests/fixtures/spectra/methanol_ms.jdx")).unwrap();
    let mut m = ms.figures[0].spectrum.as_deref().unwrap().clone();
    sx::add_integral(&mut m, 28.5, 32.5).unwrap();
    assert!((sx::area(&m, &m.integrals[0]) - 213.).abs() < 1e-9);
}

#[test]
fn integrate_tool_draws_and_files_keep_integrals() {
    let mut e = Editor::default();
    e.doc.figures.push(crate::spectrum::figure(nmr(), vec2(0., 0.)));
    let f = &e.doc.figures[0];
    let l = crate::spectrum::layout(f, f.spectrum.as_deref().unwrap());
    let y = (l.top + l.bottom) * 0.5;
    let p = |x: f64| l.world(vec2(l.u(x), y));
    drag(&mut e, Tool::Integrate, p(1.45), p(0.95));
    drag(&mut e, Tool::Integrate, p(4.35), p(3.85));
    let s = e.doc.figures[0].spectrum.as_deref().unwrap();
    assert_eq!(s.integrals.len(), 2);
    assert!((s.integrals[0].lo() - 0.95).abs() < 0.01 && (s.integrals[0].hi() - 1.45).abs() < 0.01);
    let v = sx::values(s);
    assert!((v[0] / v[1] - 1.5).abs() < 0.02, "{v:?}");
    // Drawn: running curve, bracket and value.
    let t = texts(&e.doc.figures[0]);
    assert!(t.contains(&"1.00".to_string()) && t.contains(&"1.50".to_string()), "{t:?}");
    // Files keep them.
    {
        let s = e.doc.figures[0].spectrum.as_deref_mut().unwrap();
        s.integrals[1].label = "2H".into();
        sx::set_value(s, 0, 3.);
    }
    let before = e.doc.figures[0].spectrum.as_deref().unwrap().clone();
    let xml = e.doc.cdxml();
    for back in [
        crate::model::Doc::parse(&xml, "cdxml").unwrap(),
        crate::model::Doc::from_cdx(&e.doc.to_cdx().unwrap()).unwrap(),
        crate::model::Doc::parse(&serde_json::to_string(&e.doc).unwrap(), "bond").unwrap(),
    ] {
        let s = back.figures[0].spectrum.as_deref().unwrap();
        assert_eq!(s.integrals.len(), before.integrals.len());
        for (a, b) in s.integrals.iter().zip(&before.integrals) {
            assert!((a.from - b.from).abs() < 1e-12 && (a.to - b.to).abs() < 1e-12 && a.label == b.label);
        }
        assert!((s.integral_scale.unwrap() / before.integral_scale.unwrap() - 1.).abs() < 1e-12);
    }
    assert!(texts(&e.doc.figures[0]).contains(&"2H".to_string()));
    // A click on an integral removes it.
    drag(&mut e, Tool::Integrate, p(4.1), p(4.1));
    assert_eq!(e.doc.figures[0].spectrum.as_deref().unwrap().integrals.len(), 1);
    // Remove Integrals from the context menu.
    let items = context_layout(&e, Target::Figure(0), p(4.1));
    assert!(has_act(&items, "Remove Integrals"));
    act(&mut e, Act::Spectrum(SAct::ClearIntegrals(0)));
    assert!(e.doc.figures[0].spectrum.as_deref().unwrap().integrals.is_empty());
}

// ------------------------------------------------------------ overlays

#[test]
fn spectra_overlay_and_separate() {
    let mut e = Editor::default();
    let ir = crate::spc::parse(&ir_spc(None, false)).unwrap();
    let mut ir2 = ir.clone();
    ir2.title = "Second".into();
    for y in &mut ir2.ys {
        *y *= 10.
    }
    e.doc.figures.push(crate::spectrum::figure(ir.clone(), vec2(0., 0.)));
    e.doc.figures.push(crate::spectrum::figure(ir2, vec2(0., 400.)));
    e.selection.figures = vec![0, 1];
    let items = context_layout(&e, Target::Selection, vec2(10., 10.));
    assert!(has_act(&items, "Overlay Spectra"));
    act(&mut e, Act::Spectrum(SAct::Overlay));
    assert_eq!(e.doc.figures.len(), 1);
    let s = e.doc.figures[0].spectrum.as_deref().unwrap();
    assert_eq!(s.overlays.len(), 1);
    assert_eq!(s.overlays[0].title, "Second");
    // The legend names both traces and the y range takes in the overlay.
    let t = texts(&e.doc.figures[0]);
    assert!(t.contains(&"Acetone IR (test)".to_string()) && t.contains(&"Second".to_string()));
    let l = crate::spectrum::layout(&e.doc.figures[0], s);
    assert!(l.y1 >= 9.9);
    // Normalize scales it to the main trace.
    let mut s = s.clone();
    sx::normalize(&mut s, 0);
    assert!((s.overlays[0].scale - 0.1).abs() < 1e-6);
    sx::stack(&mut s);
    assert!(s.overlays[0].offset > 0.);
    // Through CDXML and CDX.
    e.doc.figures[0].spectrum = Some(Box::new(s.clone()));
    let xml = e.doc.cdxml();
    for back in [crate::model::Doc::parse(&xml, "cdxml").unwrap(), crate::model::Doc::from_cdx(&e.doc.to_cdx().unwrap()).unwrap()] {
        let b = back.figures[0].spectrum.as_deref().unwrap();
        assert_eq!(b.overlays.len(), 1);
        assert_eq!(b.overlays[0].ys.len(), 901);
        assert_eq!((b.overlays[0].scale, b.overlays[0].offset), (s.overlays[0].scale, s.overlays[0].offset));
    }
    // Separate Overlays gives two spectra again with the original data.
    act(&mut e, Act::Spectrum(SAct::Separate(0)));
    assert_eq!(e.doc.figures.len(), 2);
    let a = e.doc.figures[0].spectrum.as_deref().unwrap();
    let b = e.doc.figures[1].spectrum.as_deref().unwrap();
    assert!(a.overlays.is_empty());
    assert_eq!(b.title, "Second");
    assert_eq!(b.ys.len(), 901);
    assert!((b.value_at(1716.) - 10.).abs() < 1e-4);
    assert_eq!(b.peaks.len(), 3);
    assert!(e.doc.figures[1].center.y > e.doc.figures[0].center.y);
    assert_eq!(e.selection.figures, vec![0, 1]);
}

// ------------------------------------------------------------ Mass Spec Analysis

fn ms_editor(smiles: &str, jdx: &str) -> Editor {
    let mut e = Editor { doc: crate::model::Doc::from_smiles(smiles).unwrap(), ..Default::default() };
    let sp = crate::spectrum::doc_from_jcamp(jdx).unwrap();
    e.doc.figures.push(crate::spectrum::figure(sp.figures[0].spectrum.as_deref().unwrap().clone(), vec2(300., 0.)));
    e
}
fn label_of(s: &Spectrum, x: f64) -> String {
    s.peaks.iter().find(|p| (p.x - x).abs() < 1e-6).map(|p| p.label.clone()).unwrap_or_default()
}

#[test]
fn mass_spec_analysis_matches_acetophenone_fragments() {
    let mut e = ms_editor("CC(=O)c1ccccc1", include_str!("../tests/fixtures/spectra/acetophenone_ms.jdx"));
    let fi = e.doc.figures.len() - 1;
    let items = context_layout(&e, Target::Figure(fi), e.doc.figures[fi].center);
    for m in ["Combinatorial", "Sequential", "Simultaneous"] {
        assert!(has_act(&items, m), "{m}");
    }
    act(&mut e, Act::Spectrum(SAct::Analysis(fi, Mode::Simultaneous)));
    let s = e.doc.figures[fi].spectrum.as_deref().unwrap();
    assert_eq!(s.ms.structure, "C8H8O");
    assert_eq!(label_of(s, 120.), "C8H8O+•");
    assert_eq!(label_of(s, 105.), "C7H5O+");
    assert_eq!(label_of(s, 77.), "C6H5+");
    assert_eq!(label_of(s, 43.), "C2H3O+");
    assert!(label_of(s, 51.).starts_with("C4H3+"), "{}", label_of(s, 51.));
    assert!(e.status.contains("of 6 peaks"), "{}", e.status);
    assert!(s.ms.matches.len() >= 5);
    // The phenyl peak is linked to the six ring carbons.
    let p77 = s.peaks.iter().find(|p| p.x == 77.).unwrap();
    assert_eq!(p77.atoms.len(), 6);
    assert!(p77.atoms.iter().all(|&a| e.doc.atoms[a].e == "C"));
    let m105 = s.ms.matches.iter().find(|m| m.x == 105.).unwrap();
    assert!((m105.mz - 105.0335).abs() < 1e-3 && m105.cuts == 1 && m105.h_shift == 0);
    // The analysis is saved with the drawing.
    let back = crate::model::Doc::parse(&e.doc.cdxml(), "cdxml").unwrap();
    let b = back.figures.iter().find_map(|f| f.spectrum.as_deref()).unwrap();
    assert_eq!(b.ms, s.ms);
    // Labels and links come back (the reader may number ring atoms in
    // another order, so the links are compared by size).
    assert_eq!(b.peaks.iter().map(|p| (&p.label, p.atoms.len())).collect::<Vec<_>>(), s.peaks.iter().map(|p| (&p.label, p.atoms.len())).collect::<Vec<_>>());
    // The three modes differ in how many fragments they try.
    let atoms: Vec<usize> = (0..e.doc.atoms.len()).collect();
    let n = |m| crate::ms_analysis::fragments(&e.doc, &atoms, m).unwrap().len();
    let (sim, seq, comb) = (n(Mode::Simultaneous), n(Mode::Sequential), n(Mode::Combinatorial));
    assert!(sim < seq && sim < comb, "{sim} {seq} {comb}");
    // A user label survives a new run; analysis labels are replaced.
    {
        let s = e.doc.figures[fi].spectrum.as_deref_mut().unwrap();
        s.peaks.iter_mut().find(|p| p.x == 43.).unwrap().label = "acetyl".into();
    }
    act(&mut e, Act::Spectrum(SAct::Analysis(fi, Mode::Combinatorial)));
    let s = e.doc.figures[fi].spectrum.as_deref().unwrap();
    assert_eq!(label_of(s, 43.), "acetyl");
    assert_eq!(label_of(s, 77.), "C6H5+");
    assert_eq!(s.ms.mode, Some(Mode::Combinatorial));
    // Undo returns to the first analysis.
    e.exec(crate::commands::Cmd::Undo, &Context::default());
    assert_eq!(e.doc.figures[fi].spectrum.as_deref().unwrap().ms.mode, Some(Mode::Simultaneous));
}

#[test]
fn mass_spec_analysis_on_methanol_and_its_limits() {
    let mut e = ms_editor("CO", include_str!("../tests/fixtures/spectra/methanol_ms.jdx"));
    let fi = e.doc.figures.len() - 1;
    crate::ms_analysis::run(&mut e, fi, Mode::Sequential);
    let s = e.doc.figures[fi].spectrum.as_deref().unwrap();
    assert_eq!(label_of(s, 32.), "CH4O+•");
    assert_eq!(label_of(s, 31.), "CH3O+");
    assert_eq!(label_of(s, 15.), "CH3+");
    // m/z 28 and 29 need more than two hydrogens moved.
    assert_eq!(label_of(s, 28.), "");
    assert_eq!(s.ms.matches.len(), 3);
    // Selected atoms choose the structure.
    let mut e = ms_editor("CO.CCO", include_str!("../tests/fixtures/spectra/methanol_ms.jdx"));
    let fi = e.doc.figures.len() - 1;
    e.selection.atoms = vec![0];
    crate::ms_analysis::run(&mut e, fi, Mode::Simultaneous);
    assert_eq!(e.doc.figures[fi].spectrum.as_deref().unwrap().ms.structure, "CH4O");
    // Not offered for other spectra or without a structure.
    let mut e = Editor::default();
    e.doc.figures.push(crate::spectrum::figure(nmr(), vec2(0., 0.)));
    let items = context_layout(&e, Target::Figure(0), vec2(5., 5.));
    let ms = items.iter().find_map(|i| match i {
        Item::Sub("Mass Spec Analysis", _, on) => Some(*on),
        _ => None,
    });
    assert_eq!(ms, Some(false));
    crate::ms_analysis::run(&mut e, 0, Mode::Simultaneous);
    assert!(e.status.contains("structure"), "{}", e.status);
}
