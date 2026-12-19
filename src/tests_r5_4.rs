//! R5-4: z coordinates, Structure Perspective, Shift+Alt+Arrow, Flatten,
//! 3D exchange, depth shading and 3D Clean Up.
use crate::commands::{lookup, Cmd, Menu};
use crate::editor::{Editor, Tool};
use crate::model::*;
use crate::perspective::{self, rot_x, rot_y};
use eframe::egui::{self, Context, Event, Key, Modifiers, RawInput};
use emath::vec2;

fn editor(d: Doc) -> Editor {
    Editor {
        doc: d,
        ..Default::default()
    }
}
fn cyclohexane() -> Doc {
    let mut d = Doc::default();
    d.ring(emath::Vec2::ZERO, 6, false);
    d
}
fn coords(d: &Doc) -> Vec<[f32; 3]> {
    d.atoms.iter().map(|a| [a.p.x, a.p.y, a.z]).collect()
}
fn close(a: &[[f32; 3]], b: &[[f32; 3]], tol: f32) -> bool {
    a.len() == b.len()
        && a.iter()
            .zip(b)
            .all(|(p, q)| (0..3).all(|c| (p[c] - q[c]).abs() <= tol))
}
fn dist3(d: &Doc, i: usize, j: usize) -> f32 {
    let (p, q) = (&d.atoms[i], &d.atoms[j]);
    ((p.p - q.p).length_sq() + (p.z - q.z).powi(2)).sqrt()
}
fn press(e: &mut Editor, key: Key, mods: Modifiers) -> bool {
    let ctx = Context::default();
    let mut used = false;
    let _ = ctx.run(
        RawInput {
            events: vec![Event::Key {
                key,
                physical_key: None,
                pressed: true,
                repeat: false,
                modifiers: mods,
            }],
            modifiers: mods,
            ..Default::default()
        },
        |c| used = crate::hotkeys::pre_dispatch(e, c),
    );
    used
}
const SHIFT_ALT: Modifiers = Modifiers {
    alt: true,
    ctrl: false,
    shift: true,
    mac_cmd: false,
    command: false,
};

#[test]
fn cyclohexane_turned_90_about_x_and_back_is_restored() {
    let mut d = cyclohexane();
    let before = coords(&d);
    let ids: Vec<usize> = (0..6).collect();
    let c = perspective::centre(&d, &ids);
    perspective::rotate(&mut d, &ids, c, &rot_x(90.));
    // Edge-on: the ring collapses onto a line (all y equal to the centre's).
    assert!(d.atoms.iter().all(|a| (a.p.y - c[1]).abs() < 1e-3));
    assert!(perspective::has_depth(&d));
    perspective::rotate(&mut d, &ids, c, &rot_x(-90.));
    assert!(close(&before, &coords(&d), 1e-3), "{:?}", coords(&d));
}

#[test]
fn shift_alt_up_turns_exactly_12_degrees_about_x() {
    let mut e = editor(cyclohexane());
    e.select_all();
    let before = coords(&e.doc);
    let c = perspective::centre(&e.doc, &(0..6).collect::<Vec<_>>());
    assert!(press(&mut e, Key::ArrowUp, SHIFT_ALT));
    let after = coords(&e.doc);
    for (p, q) in before.iter().zip(&after) {
        // x unchanged; (y, z) turned by −12° about the centre.
        assert!((p[0] - q[0]).abs() < 1e-4);
        let (y0, z0) = (p[1] - c[1], p[2] - c[2]);
        let (y1, z1) = (q[1] - c[1], q[2] - c[2]);
        if y0.abs() > 1. {
            let a0 = z0.atan2(y0);
            let a1 = z1.atan2(y1);
            assert!(((a1 - a0).to_degrees() + 12.).abs() < 1e-3, "{}", (a1 - a0).to_degrees());
        }
    }
    // The near side tips up: an atom below the centre moves toward the viewer.
    let low = (0..6).max_by(|&i, &j| before[i][1].total_cmp(&before[j][1])).unwrap();
    assert!(after[low][2] < 0.);
    // Down undoes Up; Left then Right too.
    assert!(press(&mut e, Key::ArrowDown, SHIFT_ALT));
    assert!(close(&before, &coords(&e.doc), 1e-3));
    assert!(press(&mut e, Key::ArrowLeft, SHIFT_ALT));
    let left = coords(&e.doc);
    for (p, q) in before.iter().zip(&left) {
        assert!((p[1] - q[1]).abs() < 1e-4, "about Y keeps y");
    }
    assert!(press(&mut e, Key::ArrowRight, SHIFT_ALT));
    assert!(close(&before, &coords(&e.doc), 1e-3));
    assert_eq!(e.cmds.undo_names.last().map(String::as_str), Some("3D Rotate"));
}

#[test]
fn rot_helpers_match_the_documented_directions() {
    // Shift+Alt+Left (+12° about Y) turns the near side to the left.
    let m = rot_y(12.);
    let front = [0., 0., -10.];
    let x = m[0][0] * front[0] + m[0][1] * front[1] + m[0][2] * front[2];
    assert!(x < 0.);
}

#[test]
fn a_wedged_centre_keeps_its_configuration_through_a_half_turn() {
    // CHFClBr with F on a wedge.
    let mut d = Doc::default();
    let c = d.add(vec2(0., 0.), "C");
    let f = d.add(vec2(0., -48.), "F");
    let cl = d.add(vec2(-41.6, 24.), "Cl");
    let br = d.add(vec2(41.6, 24.), "Br");
    d.link(c, f, 4);
    d.link(c, cl, 1);
    d.link(c, br, 1);
    let before = d.stereo().centres.clone();
    assert!(before[0].1.is_some());
    let mut e = editor(d);
    e.select_all();
    for _ in 0..15 {
        // 15 × 12° = 180° about Y.
        press(&mut e, Key::ArrowLeft, SHIFT_ALT);
    }
    // The picture is mirrored, the wedge became a hashed wedge, the
    // configuration is the same.
    assert!(e.doc.atoms[cl].p.x > 0.);
    assert_eq!(e.doc.bonds[0].2, 5);
    assert_eq!(e.doc.stereo().centres, before);
    // Rotate 180° Horizontal flips the depth as well.
    let ctx = Context::default();
    let z = e.doc.atoms[f].z - e.doc.atoms[c].z;
    e.exec(Cmd::Rotate180H, &ctx);
    assert!(((e.doc.atoms[f].z - e.doc.atoms[c].z) + z).abs() < 1e-3);
    assert_eq!(e.doc.bonds[0].2, 4);
}

#[test]
fn perspective_tool_selects_then_turns_with_a_drag() {
    let mut e = editor(cyclohexane());
    e.tool = Tool::Perspective;
    let a0 = e.doc.atoms[0].p;
    // Click on an atom: the whole structure is selected.
    let (_, s) = e.gesture(Tool::Perspective, a0, a0, false);
    assert_eq!(s.atoms.len(), 6);
    e.selection = s;
    let before = coords(&e.doc);
    // A horizontal drag inside the selection turns about Y.
    let (d, s2) = e.gesture(Tool::Perspective, vec2(0., 0.), vec2(60., 0.), false);
    assert_eq!(s2, e.selection);
    assert!(perspective::has_depth(&d));
    for (k, a) in d.atoms.iter().enumerate() {
        assert!((a.p.y - before[k][1]).abs() < 1e-3);
    }
    // Bond lengths are kept in 3D.
    for b in &d.bonds {
        assert!((dist3(&d, b.0, b.1) - dist3(&e.doc, b.0, b.1)).abs() < 1e-2);
    }
    // Shift constrains a diagonal drag to the larger component (about Y here).
    e.frame.mods.shift = true;
    let (d2, _) = e.gesture(Tool::Perspective, vec2(0., 0.), vec2(60., 20.), false);
    assert!(close(&coords(&d), &coords(&d2), 1e-3));
    e.frame.mods.shift = false;
    // Without Shift the diagonal drag also turns about X.
    let (d3, _) = e.gesture(Tool::Perspective, vec2(0., 0.), vec2(60., 20.), false);
    assert!(!close(&coords(&d), &coords(&d3), 1e-2));
    // A click on empty canvas far away clears the selection.
    let far = vec2(500., 500.);
    assert!(perspective::lassoing(&e, far));
    assert!(!perspective::lassoing(&e, vec2(0., 0.)));
}

#[test]
fn a_selected_bond_is_an_axis_for_the_far_side() {
    // Pentane drawn as a zigzag; the bond between atoms 1 and 2 is the axis.
    // The smaller side (atoms 0 and 1) turns, the rest stays.
    let mut d = Doc::default();
    let p = [vec2(0., 0.), vec2(41.6, 24.), vec2(83.2, 0.), vec2(124.8, 24.), vec2(166.4, 0.)];
    let ids: Vec<usize> = p.iter().map(|&v| d.add(v, "C")).collect();
    for k in 0..4 {
        d.link(ids[k], ids[k + 1], 1);
    }
    let mut e = editor(d);
    e.tool = Tool::Perspective;
    // Select the middle-ish bond 1–2 (sides {0,1} and {2,3,4}).
    let mid = (e.doc.atoms[1].p + e.doc.atoms[2].p) * 0.5;
    let (_, s) = e.gesture(Tool::Perspective, mid, mid, false);
    assert_eq!(s.bonds, vec![1]);
    e.selection = s;
    let before = coords(&e.doc);
    let (d, _) = e.gesture(Tool::Perspective, vec2(150., 0.), vec2(150., 80.), false);
    let after = coords(&d);
    // Atoms 1, 2, 3, 4 stay (axis and the larger side); atom 0 moves.
    for k in 1..5 {
        assert!(close(&before[k..k + 1], &after[k..k + 1], 1e-3), "atom {k} moved");
    }
    assert!(!close(&before[0..1], &after[0..1], 1e-2));
    // The bond 0–1 keeps its length and its angle to the axis.
    assert!((dist3(&d, 0, 1) - dist3(&e.doc, 0, 1)).abs() < 1e-2);
    assert!((dist3(&d, 0, 2) - dist3(&e.doc, 0, 2)).abs() < 1e-2);
}

#[test]
fn ring_bond_axis_and_orbitals_are_refused_with_a_message() {
    let mut e = editor(cyclohexane());
    e.tool = Tool::Perspective;
    e.selection.bonds = vec![0];
    let before = e.doc.clone();
    let c = (e.doc.atoms[0].p + e.doc.atoms[1].p) * 0.5;
    let (d, _) = e.gesture(Tool::Perspective, c, c + vec2(40., 40.), false);
    assert_eq!(d, before);
    assert!(perspective::refusal(&e, c).unwrap().contains("ring"));
    // An orbital in the selection.
    let mut e = editor(cyclohexane());
    e.tool = Tool::Perspective;
    e.doc.figures.push(crate::figures::Figure::new(
        crate::figures::FigureKind::POrbital,
        vec2(-10., -10.),
        vec2(10., 10.),
        Default::default(),
    ));
    e.select_all();
    e.tool = Tool::Perspective;
    assert!(!e.selection.figures.is_empty());
    let (d, _) = e.gesture(Tool::Perspective, vec2(0., 0.), vec2(50., 0.), false);
    assert!(!perspective::has_depth(&d));
    assert!(perspective::refusal(&e, vec2(0., 0.)).unwrap().contains("Orbital"));
    assert!(press(&mut e, Key::ArrowUp, SHIFT_ALT));
    assert!(e.status.contains("Orbital"));
    assert!(!perspective::has_depth(&e.doc));
}

#[test]
fn flatten_sets_every_z_to_zero_without_moving_anything() {
    let mut e = editor(cyclohexane());
    e.select_all();
    press(&mut e, Key::ArrowUp, SHIFT_ALT);
    assert!(perspective::has_depth(&e.doc));
    let xy: Vec<_> = e.doc.atoms.iter().map(|a| a.p).collect();
    let ctx = Context::default();
    assert!(e.enabled(Cmd::Flatten));
    e.exec(Cmd::Flatten, &ctx);
    assert!(e.doc.atoms.iter().all(|a| a.z == 0.));
    assert_eq!(xy, e.doc.atoms.iter().map(|a| a.p).collect::<Vec<_>>());
    assert!(!e.enabled(Cmd::Flatten));
    // With nothing selected Flatten acts on everything.
    let mut d = cyclohexane();
    d.atoms[2].z = 5.;
    perspective::flatten(&mut d, &[]);
    assert!(!perspective::has_depth(&d));
}

#[test]
fn clean_up_structure_lays_out_in_2d() {
    let mut e = editor(cyclohexane());
    e.select_all();
    press(&mut e, Key::ArrowUp, SHIFT_ALT);
    press(&mut e, Key::ArrowUp, SHIFT_ALT);
    e.selection = Default::default();
    e.exec(Cmd::CleanUpStructure, &Context::default());
    assert!(!perspective::has_depth(&e.doc));
}

const ETHANOL_3D: &str = "ethanol
  test             3D

  3  2  0  0  0  0            999 V2000
   -0.8883    0.1670   -0.0273 C   0  0  0  0  0  0  0  0  0  0  0  0
    0.4658   -0.5116    0.0418 C   0  0  0  0  0  0  0  0  0  0  0  0
    1.4311    0.3229   -0.5513 O   0  0  0  0  0  0  0  0  0  0  0  0
  1  2  1  0
  2  3  1  0
M  END
";

fn z_column(mol: &str) -> Vec<String> {
    mol.lines()
        .skip(4)
        .take(3)
        .map(|l| l[20..30].trim().to_string())
        .collect()
}

#[test]
fn a_3d_mol_of_ethanol_reexports_the_same_z() {
    let d = Doc::parse(ETHANOL_3D, "mol").unwrap();
    assert!(perspective::has_depth(&d));
    let out = d.to_mol().unwrap();
    assert_eq!(z_column(&out), ["-0.0273", "0.0418", "-0.5513"]);
    assert!(out.lines().nth(1).unwrap().contains("3D"));
    // V3000 both ways.
    let v3 = crate::v3000::write(&d).unwrap();
    assert!(v3.contains("-0.5513"), "{v3}");
    let back = Doc::parse(&v3, "mol").unwrap();
    assert_eq!(z_column(&back.to_mol().unwrap()), ["-0.0273", "0.0418", "-0.5513"]);
    // A flat drawing still says 2D and writes zeros.
    let flat = Doc::from_smiles("CCO").unwrap().to_mol().unwrap();
    assert!(flat.lines().nth(1).unwrap().contains("2D"));
    assert!(z_column(&flat).iter().all(|z| z == "0.0000"));
    // Clean Up Structure on the imported file gives a 2D layout.
    let mut e = editor(d);
    e.exec(Cmd::CleanUpStructure, &Context::default());
    assert!(!perspective::has_depth(&e.doc));
}

#[test]
fn z_survives_cdxml_cdx_and_bond_files() {
    let mut d = cyclohexane();
    let ids: Vec<usize> = (0..6).collect();
    let c = perspective::centre(&d, &ids);
    perspective::rotate(&mut d, &ids, c, &rot_x(37.));
    // Files may list the atoms in another order: compare sorted depths.
    let sorted = |e: &Doc| {
        let mut v: Vec<f32> = e.atoms.iter().map(|a| a.z).collect();
        v.sort_by(f32::total_cmp);
        v
    };
    let zs = sorted(&d);
    let near = |e: &Doc| {
        e.atoms.len() == 6 && sorted(e).iter().zip(&zs).all(|(a, z)| (a - z).abs() < 0.01)
    };
    let xml = d.cdxml();
    assert!(xml.contains("xyz=\""), "{xml}");
    assert!(near(&Doc::parse(&xml, "cdxml").unwrap()));
    let cdx = d.to_cdx().unwrap();
    assert!(near(&Doc::from_cdx(&cdx).unwrap()));
    let json = serde_json::to_string(&d).unwrap();
    assert!(near(&Doc::parse(&json, "bond").unwrap()));
    // Flat drawings do not write z at all.
    let flat = cyclohexane();
    assert!(!serde_json::to_string(&flat).unwrap().contains("\"z\""));
    assert!(!flat.cdxml().contains("xyz="));
    // Old files without z load with z = 0.
    let old = serde_json::to_string(&flat).unwrap();
    assert!(!perspective::has_depth(&Doc::parse(&old, "bond").unwrap()));
}

#[test]
fn alt_d_toggles_structure_perspective_and_picks_the_tool() {
    assert_eq!(lookup(Modifiers::ALT, Key::D), Some(Cmd::StructurePerspective));
    assert_eq!(
        lookup(Modifiers::COMMAND | Modifiers::SHIFT, Key::D),
        Some(Cmd::CleanUp3D)
    );
    let mut e = editor(cyclohexane());
    let ctx = Context::default();
    e.exec(Cmd::StructurePerspective, &ctx);
    assert!(e.doc.depth_cue && e.tool == Tool::Perspective);
    assert_eq!(e.checked(Cmd::StructurePerspective), Some(true));
    e.exec(Cmd::StructurePerspective, &ctx);
    assert!(!e.doc.depth_cue);
    // Menus.
    // (R16-4: Structure ▸ 3D is now a submenu, so the menu fits a 1366 ×
    // 768 screen at 150 %; the commands are searched in submenus too.)
    let has = |m: Menu, c: Cmd| crate::menus::flat_cmds(&crate::menus::menu_layout(&e, m)).contains(&c);
    assert!(has(Menu::Object, Cmd::Flatten));
    assert!(has(Menu::Structure, Cmd::StructurePerspective));
    assert!(has(Menu::Structure, Cmd::CleanUp3D));
    // Palette and hotkeys.xml TOOLMODE.
    assert!(crate::palette::groups()
        .iter()
        .any(|g| g.choices.contains(&crate::palette::Choice::Tool(Tool::Perspective))));
    assert!(matches!(
        crate::hotkeys::tool_mode("3DTRACKBALL"),
        Some(crate::hotkeys::ToolMode::Tool(Tool::Perspective))
    ));
}

#[test]
fn depth_shading_lightens_rear_bonds_only_when_on() {
    let mut d = cyclohexane();
    let ids: Vec<usize> = (0..6).collect();
    let c = perspective::centre(&d, &ids);
    perspective::rotate(&mut d, &ids, c, &rot_x(60.));
    let tinted = |d: &Doc| {
        d.marks(false)
            .iter()
            .filter(|m| matches!(m, crate::render::Mark::Path(_, pen) if pen.rgb != d.style.ink))
            .count()
    };
    assert_eq!(tinted(&d), 0);
    d.depth_cue = true;
    assert!(tinted(&d) > 0);
}

#[test]
fn clean_up_3d_command_places_atoms_and_turns_on_perspective() {
    let mut e = editor(cyclohexane());
    let ctx = Context::default();
    assert!(e.enabled(Cmd::CleanUp3D));
    e.exec(Cmd::CleanUp3D, &ctx);
    assert!(perspective::has_depth(&e.doc), "{}", e.status);
    assert!(e.doc.depth_cue && e.tool == Tool::Perspective);
    // Undo brings the flat ring back.
    e.exec(Cmd::Undo, &ctx);
    assert!(!perspective::has_depth(&e.doc));
    let _ = egui::Key::D;
}
