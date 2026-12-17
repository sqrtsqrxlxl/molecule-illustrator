//! WP4 acceptance tests: selection, transforms and object operations.
use super::*;
use crate::{
    commands::Cmd,
    editor::Tool,
    model::{Bond, Doc, L},
};
use eframe::egui::{Event, RawInput};

fn editor(d: Doc) -> Editor {
    Editor {
        doc: d,
        tool: Tool::Select,
        ..Default::default()
    }
}
fn benzene() -> Doc {
    let mut d = Doc::default();
    d.ring(V::ZERO, 6, true);
    d
}
fn chain(n: usize) -> Doc {
    let mut d = Doc::default();
    let mut prev = None;
    for j in 0..n {
        let i = d.add(vec2(j as f32 * 41.57, (j % 2) as f32 * -24.), "C");
        if let Some(p) = prev {
            d.bonds.push(Bond(p, i, 1))
        }
        prev = Some(i)
    }
    d
}
fn lengths(d: &Doc) -> Vec<f32> {
    d.bonds
        .iter()
        .map(|b| (d.atoms[b.0].p - d.atoms[b.1].p).length())
        .collect()
}
fn press(e: &mut Editor, key: Key, mods: Modifiers) -> bool {
    let ctx = Context::default();
    let mut out = false;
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
        |c| out = keys(e, c),
    );
    out
}
fn angle_of(d: &Doc, a: usize, b: usize) -> f32 {
    (d.atoms[b].p - d.atoms[a].p).angle()
}

#[test]
fn bond_selection_delete_keeps_atoms() {
    let mut e = editor(benzene());
    let b = &e.doc.bonds[0];
    let mid = (e.doc.atoms[b.0].p + e.doc.atoms[b.1].p) * 0.5;
    let (_, s) = e.select_drag(mid, mid, false);
    assert_eq!(s.bonds, [0]);
    assert!(s.atoms.is_empty());
    e.selection = s;
    e.delete();
    assert_eq!(e.doc.atoms.len(), 6);
    assert_eq!(e.doc.bonds.len(), 5);
}

#[test]
fn bond_drag_moves_both_atoms_and_shift_click_toggles() {
    let mut e = editor(benzene());
    let b = e.doc.bonds[0].clone();
    let mid = (e.doc.atoms[b.0].p + e.doc.atoms[b.1].p) * 0.5;
    let (d, s) = e.select_drag(mid, mid + vec2(30., 0.), false);
    assert_eq!(s.bonds, [0]);
    assert_eq!(d.atoms[b.0].p, e.doc.atoms[b.0].p + vec2(30., 0.));
    assert_eq!(d.atoms[b.1].p, e.doc.atoms[b.1].p + vec2(30., 0.));
    // Shift+click adds, then removes.
    e.selection = s;
    let a = e.doc.atoms[3].p;
    let (_, s) = e.select_drag(a, a, true);
    assert_eq!((s.bonds.clone(), s.atoms.clone()), (vec![0], vec![3]));
    e.selection = s;
    let (_, s) = e.select_drag(a, a, true);
    assert!(s.atoms.is_empty());
    // A click on empty space deselects.
    let (_, s) = e.select_drag(vec2(500., 500.), vec2(500., 500.), false);
    assert_eq!(s.len(), 0);
}

#[test]
fn esc_clears_selection_and_keeps_tool() {
    let mut e = editor(benzene());
    e.tool = Tool::Lasso;
    e.select_all();
    e.tool = Tool::Lasso;
    assert!(press(&mut e, Key::Escape, Modifiers::NONE));
    assert_eq!(e.selection.len(), 0);
    assert!(e.tool == Tool::Lasso);
}

#[test]
fn double_click_selects_structure() {
    let mut d = benzene();
    d.add(vec2(300., 0.), "N");
    let e = editor(d);
    let b = &e.doc.bonds[2];
    let mid = (e.doc.atoms[b.0].p + e.doc.atoms[b.1].p) * 0.5;
    let mut s = double_click(&e, mid).unwrap();
    s.atoms.sort_unstable();
    assert_eq!(s.atoms, [0, 1, 2, 3, 4, 5]);
    assert!(double_click(&e, vec2(150., 150.)).is_none());
}

#[test]
fn marquee_uses_centers_lasso_needs_enclosure() {
    use crate::figures::{Figure, FigureKind, Pen};
    let mut d = Doc::default();
    d.figures.push(Figure::new(
        FigureKind::Rectangle,
        vec2(0., 0.),
        vec2(100., 60.),
        Pen::default(),
    ));
    let e = editor(d);
    // The marquee covers the rectangle's center but not all of it.
    let (_, s) = e.select_drag(vec2(-10., -10.), vec2(70., 45.), false);
    assert_eq!(s.figures, [0]);
    let path = [
        vec2(-10., -10.),
        vec2(70., -10.),
        vec2(70., 45.),
        vec2(-10., 45.),
    ];
    assert_eq!(e.selection.lassoed(&e.doc, &path, false).len(), 0);
    // Alt at the press swaps lasso and marquee.
    let mut e = e;
    assert!(!lasso_mode(&e));
    e.frame.press_alt = true;
    assert!(lasso_mode(&e));
    e.tool = Tool::Lasso;
    assert!(!lasso_mode(&e));
}

#[test]
fn rotate_handle_snaps_to_15_degrees() {
    let mut e = editor(chain(4));
    e.bond_tools.fixed_angles = true;
    e.select_all();
    let f = frame(&e).expect("frame");
    let p = f.pos(Handle::Rotate);
    assert_eq!(handle_at(&e, p), Some(Handle::Rotate));
    let q = f.center + Rot2::from_angle(40f32.to_radians()) * (p - f.center);
    let before = angle_of(&e.doc, 0, 3);
    let (d, s) = e.select_drag(p, q, false);
    assert_eq!(s, e.selection);
    let turned = wrap(angle_of(&d, 0, 3) - before).to_degrees();
    assert!((turned - 45.).abs() < 0.01, "{turned}");
    assert_eq!(drag_status(&e, p, q).unwrap(), "Rotate 45° clockwise");
    // Alt rotates freely; lengths never change.
    e.frame.mods.alt = true;
    let (d, _) = e.select_drag(p, q, false);
    let turned = wrap(angle_of(&d, 0, 3) - before).to_degrees();
    assert!((turned - 40.).abs() < 0.01, "{turned}");
    for (a, b) in lengths(&d).iter().zip(lengths(&e.doc)) {
        assert!((a - b).abs() < 1e-3)
    }
}

#[test]
fn corner_scales_side_distorts() {
    let mut e = editor(benzene());
    e.select_all();
    let f = frame(&e).unwrap();
    let grab = f.corner(2);
    let anchor = f.corner(0);
    let q = anchor + (grab - anchor) * 1.5;
    let (d, _) = e.select_drag(grab, q, false);
    for (a, b) in lengths(&d).iter().zip(lengths(&e.doc)) {
        assert!((a / b - 1.5).abs() < 1e-3, "{a} {b}")
    }
    assert_eq!(drag_status(&e, grab, q).unwrap(), "Scale 150%");
    // Right side: x only.
    let side = f.side(1);
    let (d, _) = e.select_drag(side, side + vec2(f.rect.width() * 0.5, 0.), false);
    let w = |d: &Doc| {
        let (lo, hi) = d.bounds();
        hi - lo
    };
    let (a, b) = (w(&d), w(&e.doc));
    assert!((a.y - b.y).abs() < 1e-3);
    assert!(a.x > b.x * 1.3);
    // Shift+corner distorts; Ctrl scales about the center.
    e.frame.mods.shift = true;
    let (d, _) = e.select_drag(grab, grab + vec2(f.rect.width(), 0.), true);
    assert!((w(&d).y - b.y).abs() < 1e-3);
    e.frame.mods = Modifiers::COMMAND;
    let (d, _) = e.select_drag(grab, q, false);
    let c = |d: &Doc| {
        let (lo, hi) = d.bounds();
        (lo + hi) * 0.5
    };
    assert!((c(&d) - c(&e.doc)).length() < 1e-3);
}

#[test]
fn alt_drag_moves_rotation_center_and_double_click_opens_dialogs() {
    let mut e = editor(chain(3));
    e.select_all();
    let f = frame(&e).unwrap();
    // Without Alt the "+" is not a handle.
    assert_ne!(handle_at(&e, f.center), Some(Handle::Center));
    e.frame.press_alt = true;
    let atom = e.doc.atoms[0].p;
    assert!(move_center(&mut e, f.center, atom + vec2(3., 2.)));
    assert_eq!(frame(&e).unwrap().center, atom, "snaps to the atom");
    e.frame.press_alt = false;
    e.rotate_selection(std::f32::consts::FRAC_PI_2);
    assert!((e.doc.atoms[0].p - atom).length() < 1e-3, "pivot stays put");
    let f = frame(&e).unwrap();
    assert!(handle_dialog(&mut e, f.pos(Handle::Rotate)));
    assert!(matches!(e.cmds.dialog, Some(Dialog::Rotate { .. })));
    assert!(handle_dialog(&mut e, f.corner(1)));
    assert!(matches!(e.cmds.dialog, Some(Dialog::Scale { .. })));
}

#[test]
fn ctrl_shift_drag_duplicates_with_constraint() {
    let mut e = editor(benzene());
    e.select_all();
    let p = e.doc.atoms[0].p;
    e.frame.mods = Modifiers::COMMAND | Modifiers::SHIFT;
    let (d, s) = e.select_drag(p, p + vec2(100., 3.), true);
    assert_eq!(d.atoms.len(), 12);
    assert_eq!(d.bonds.len(), 12);
    for i in 0..6 {
        assert_eq!(d.atoms[i].p, e.doc.atoms[i].p);
        assert!((d.atoms[i + 6].p - (e.doc.atoms[i].p + vec2(100., 0.))).length() < 1e-4);
    }
    assert_eq!(s.atoms, (6..12).collect::<Vec<_>>());
    assert_eq!(d.analyze().formula(), "C12H12");
    // Plain Ctrl+drag keeps the free offset.
    e.frame.mods = Modifiers::COMMAND;
    let (d, _) = e.select_drag(p, p + vec2(100., 3.), false);
    assert!((d.atoms[6].p - (e.doc.atoms[0].p + vec2(100., 3.))).length() < 1e-4);
}

#[test]
fn shift_drag_constrains_or_moves_one_atom() {
    let mut e = editor(benzene());
    e.select_all();
    let p = e.doc.atoms[0].p;
    let (d, _) = e.select_drag(p, p + vec2(40., 7.), true);
    for i in 0..6 {
        assert_eq!(d.atoms[i].p, e.doc.atoms[i].p + vec2(40., 0.));
    }
    // Unselected atom: only it moves.
    e.selection = Default::default();
    let (d, _) = e.select_drag(p, p + vec2(20., 30.), true);
    assert_eq!(d.atoms[0].p, p + vec2(20., 30.));
    assert_eq!(d.atoms[1].p, e.doc.atoms[1].p);
    // Bond tool + Shift moves just the atom too.
    e.tool = Tool::Draw(1);
    let (d, _) = bond_tool_move(&e, p, p + vec2(20., 30.), true).unwrap();
    assert_eq!(d.atoms[0].p, p + vec2(20., 30.));
    assert_eq!(d.atoms.len(), 6);
    assert!(bond_tool_move(&e, p, p + vec2(20., 30.), false).is_none());
}

#[test]
fn chain_end_dropped_on_other_end_closes_ring() {
    // Six carbons: the dragged end merges into the other end, so the ring
    // has five atoms (the AC's "pentane" counts the bonds of the ring).
    let mut e = editor(chain(6));
    let (from, to) = (e.doc.atoms[5].p, e.doc.atoms[0].p);
    let (d, _) = e.select_drag(from, to, false);
    assert_eq!(d.atoms.len(), 5);
    assert_eq!(d.bonds.len(), 5);
    assert_eq!(d.analyze().formula(), "C5H10");
    // Pentane closes to cyclobutane the same way.
    e.doc = chain(5);
    let (d, _) = e.select_drag(e.doc.atoms[4].p, e.doc.atoms[0].p, false);
    assert_eq!(d.analyze().formula(), "C4H8");
    // The target keeps its label.
    let mut d = chain(3);
    d.atoms[0].e = "N".into();
    let e = editor(d);
    let (d, _) = e.select_drag(e.doc.atoms[2].p, e.doc.atoms[0].p, false);
    assert_eq!(d.atoms.len(), 2);
    assert_eq!(d.atoms[0].e, "N");
}

#[test]
fn join_atoms_and_fuse_bonds() {
    let ctx = Context::default();
    // Two separate atoms of two chains.
    let mut d = chain(3);
    let mut other = chain(2);
    for a in &mut other.atoms {
        a.p += vec2(0., 200.)
    }
    d.atoms.extend(other.atoms);
    d.bonds.push(Bond(3, 4, 1));
    let mut e = editor(d);
    e.selection.atoms = vec![2, 3];
    assert!(e.exec(Cmd::Join, &ctx));
    assert_eq!(e.doc.atoms.len(), 4);
    assert_eq!(e.doc.analyze().formula(), "C4H10");
    // Two bonds of two cyclohexanes fuse into decalin.
    let mut d = Doc::default();
    d.ring(V::ZERO, 6, false);
    d.ring(vec2(300., 0.), 6, false);
    let mut e = editor(d);
    e.selection.bonds = vec![0, 6];
    assert!(e.enabled(Cmd::Join));
    assert!(e.exec(Cmd::Join, &ctx));
    assert_eq!(e.doc.atoms.len(), 10);
    assert_eq!(e.doc.bonds.len(), 11);
    assert_eq!(e.doc.analyze().formula(), "C10H18");
    // The fused ring lies on the far side: no two atoms coincide.
    for i in 0..10 {
        for j in i + 1..10 {
            assert!((e.doc.atoms[i].p - e.doc.atoms[j].p).length() > L * 0.5)
        }
    }
}

#[test]
fn keyboard_rotation_and_tab_cycling() {
    let mut e = editor(chain(3));
    e.select_all();
    let before = angle_of(&e.doc, 0, 2);
    assert!(press(&mut e, Key::ArrowUp, Modifiers::ALT));
    let turned = wrap(angle_of(&e.doc, 0, 2) - before).to_degrees();
    assert!((turned + 15.).abs() < 0.01, "{turned}");
    assert!(press(&mut e, Key::ArrowRight, Modifiers::ALT));
    let turned = wrap(angle_of(&e.doc, 0, 2) - before).to_degrees();
    assert!((turned + 14.).abs() < 0.01, "{turned}");
    // Tab: structures in document order.
    let mut d = chain(2);
    d.add(vec2(0., 300.), "O");
    let n = d.add(vec2(200., 300.), "N");
    let c = d.add(vec2(240., 300.), "C");
    d.bonds.push(Bond(n, c, 1));
    let mut e = editor(d);
    assert!(press(&mut e, Key::Tab, Modifiers::NONE));
    assert_eq!(e.selection.atoms, [0, 1]);
    assert!(press(&mut e, Key::Tab, Modifiers::NONE));
    assert_eq!(e.selection.atoms, [2]);
    assert!(press(&mut e, Key::Tab, Modifiers::SHIFT));
    assert_eq!(e.selection.atoms, [0, 1]);
    assert!(press(&mut e, Key::Tab, Modifiers::SHIFT));
    assert_eq!(e.selection.atoms, [3, 4]);
    // With nothing selected, the hotspot's structure comes first.
    e.selection = Default::default();
    e.hotspot = Some(vec2(200., 300.));
    assert!(press(&mut e, Key::Tab, Modifiers::NONE));
    assert_eq!(e.selection.atoms, [3, 4]);
    // Invert selection.
    let ctx = Context::default();
    e.exec(Cmd::InvertSelection, &ctx);
    assert_eq!(e.selection.atoms, [0, 1, 2]);
}

#[test]
fn rotate_then_repeat_and_scale_dialog_modes() {
    let ctx = Context::default();
    let mut e = editor(chain(4));
    e.select_all();
    let before = e.doc.atoms[3].p - e.doc.atoms[0].p;
    // Rotate… 90° clockwise, then Repeat.
    e.rotate_selection(90f32.to_radians());
    assert!(e.exec(Cmd::Repeat, &ctx));
    let after = e.doc.atoms[3].p - e.doc.atoms[0].p;
    assert!((after + before).length() < 1e-3, "{after:?} {before:?}");
    // Scale so the median bond equals the fixed length.
    e.frame.scale_mode = ScaleMode::MedianToFixed;
    let f = scale_factor(&e, 100.);
    e.scale_selection(f);
    for l in lengths(&e.doc) {
        assert!((l - e.doc.bond_length()).abs() < 1e-2, "{l}")
    }
    e.frame.scale_mode = ScaleMode::MedianTo;
    e.frame.scale_length = 30.;
    let f = scale_factor(&e, 100.);
    e.scale_selection(f);
    assert!((lengths(&e.doc)[0] - 30.).abs() < 1e-2);
    e.frame.scale_mode = ScaleMode::Percent;
    assert_eq!(scale_factor(&e, 50.), 0.5);
}

fn butan_2_ol() -> Doc {
    let at = |deg: f32| V::angled(deg.to_radians()) * L;
    let mut d = Doc::default();
    let c = d.add(V::ZERO, "C");
    let o = d.add(at(-90.), "O");
    let et = d.add(at(30.), "C");
    let et2 = d.add(at(30.) + at(-30.), "C");
    let me = d.add(at(150.), "C");
    d.bonds.push(Bond(c, o, 4));
    d.bonds.push(Bond(c, et, 1));
    d.bonds.push(Bond(et, et2, 1));
    d.bonds.push(Bond(c, me, 1));
    d
}

#[test]
fn rotate_180_keeps_stereo_flip_inverts() {
    let ctx = Context::default();
    for (cmd, keeps) in [
        (Cmd::Rotate180H, true),
        (Cmd::Rotate180V, true),
        (Cmd::FlipH, false),
        (Cmd::FlipV, false),
    ] {
        let mut e = editor(butan_2_ol());
        assert_eq!(e.doc.stereo().centres, vec![(0, Some('R'))]);
        e.select_all();
        assert!(e.exec(cmd, &ctx));
        let expect = if keeps { 'R' } else { 'S' };
        assert_eq!(e.doc.stereo().centres, vec![(0, Some(expect))], "{cmd:?}");
    }
}

#[test]
fn align_to_topmost_and_distribute_equal_gaps() {
    let ctx = Context::default();
    let mut d = Doc::default();
    // Three structures of different widths, the middle one off-center.
    for (x, y, n) in [(0., 50., 2), (150., 0., 4), (400., 90., 3)] {
        let base = d.atoms.len();
        for j in 0..n {
            d.add(vec2(x + j as f32 * 40., y), "C");
            if j > 0 {
                d.bonds.push(Bond(base + j - 1, base + j, 1))
            }
        }
    }
    d.atoms[4].p.x += 30.;
    let mut e = editor(d.clone());
    e.select_all();
    assert!(e.exec(Cmd::DistributeH, &ctx));
    let objs = objects(&e);
    let mut r: Vec<Rect> = objs.iter().map(|o| o.1).collect();
    r.sort_by(|a, b| a.min.x.total_cmp(&b.min.x));
    let gap1 = r[1].min.x - r[0].max.x;
    let gap2 = r[2].min.x - r[1].max.x;
    assert!((gap1 - gap2).abs() <= 0.5, "{gap1} {gap2}");
    assert_eq!(r[0].min.x, 0.);
    assert_eq!(r[2].max.x, 480.);
    // Align left edges to the topmost structure (y = 0, x = 150).
    let mut e = editor(d);
    e.select_all();
    assert!(e.exec(Cmd::AlignLeft, &ctx));
    for o in objects(&e) {
        assert!((o.1.min.x - 150.).abs() < 1e-3)
    }
    assert!(e.exec(Cmd::AlignBottom, &ctx));
    for o in objects(&e) {
        assert!(o.1.max.y.abs() < 1e-3)
    }
}

#[test]
fn partial_selection_aligns_whole_structure() {
    let mut d = chain(3);
    d.add(vec2(0., -200.), "O");
    let mut e = editor(d);
    e.selection.atoms = vec![2, 3];
    align(&mut e, Edge::Left);
    // The chain moved as a unit so its selected atom lines up.
    assert!((e.doc.atoms[2].p.x - 0.).abs() < 1e-3);
    assert!((e.doc.atoms[0].p.x + 2. * 41.57).abs() < 1e-3);
}

#[test]
fn bring_to_front_and_send_to_back_bonds() {
    let ctx = Context::default();
    let mut d = Doc::default();
    let a = d.add(vec2(-50., 0.), "C");
    let b = d.add(vec2(50., 0.), "C");
    let c = d.add(vec2(0., -50.), "C");
    let e2 = d.add(vec2(0., 50.), "C");
    d.bonds.push(Bond(a, b, 1));
    d.bonds.push(Bond(c, e2, 1));
    let mut e = editor(d);
    e.selection.bonds = vec![1];
    assert!(e.exec(Cmd::BringToFront, &ctx));
    assert!(e.doc.meta(1).front && !e.doc.meta(0).front);
    assert!(e.exec(Cmd::SendToBack, &ctx));
    assert!(!e.doc.meta(1).front && e.doc.meta(0).front);
}

#[test]
fn center_on_page_and_group_commands() {
    let ctx = Context::default();
    let mut e = editor(benzene());
    e.doc.add(vec2(400., 0.), "O");
    e.select_all();
    assert!(e.exec(Cmd::Group, &ctx));
    assert_eq!(e.doc.groups.len(), 1);
    assert!(e.enabled(Cmd::Ungroup));
    assert!(e.exec(Cmd::Ungroup, &ctx));
    assert!(e.doc.groups.is_empty());
    assert!(e.exec(Cmd::IntegralGroup, &ctx));
    assert!(e.doc.groups[0].integral);
    // Clicking one atom of the integral group selects all of it.
    let p = e.doc.atoms[6].p;
    let (_, s) = e.select_drag(p, p, false);
    assert_eq!(s.atoms.len(), 7);
    e.selection = Selection {
        atoms: vec![6],
        ..Default::default()
    };
    // The page outline is taken before the move.
    let page = crate::docstyle::page_rect(&e.doc).center().to_vec2();
    assert!(e.exec(Cmd::CenterOnPage, &ctx));
    assert!((e.doc.atoms[6].p - page).length() < 1e-2);
}

#[test]
fn paint_handles_runs_with_frame() {
    let mut e = editor(benzene());
    e.select_all();
    e.selection.bonds = vec![0];
    let ctx = Context::default();
    let _ = ctx.run(RawInput::default(), |c| {
        let painter = c.layer_painter(egui::LayerId::background());
        paint_handles(&e, &e.doc, &painter, Pos2::ZERO, 1.);
    });
    // A lone shape keeps its own handles.
    let mut e = editor(Doc::default());
    e.doc.figures.push(crate::figures::Figure::new(
        crate::figures::FigureKind::Rectangle,
        V::ZERO,
        vec2(50., 50.),
        Default::default(),
    ));
    e.selection.figures = vec![0];
    assert!(frame(&e).is_none());
}

/// Drives `Editor::canvas` with pointer events (screen origin at the
/// 800×600 canvas center, zoom 1).
fn pointer_drag(e: &mut Editor, points: &[V], mods: Modifiers) {
    use eframe::egui::{CentralPanel, PointerButton};
    let ctx = Context::default();
    let frame = |e: &mut Editor, events: Vec<Event>| {
        let _ = ctx.run(
            RawInput {
                screen_rect: Some(Rect::from_min_size(Pos2::ZERO, vec2(800., 600.))),
                events,
                modifiers: mods,
                ..Default::default()
            },
            |ctx| {
                CentralPanel::default().show(ctx, |ui| e.canvas(ui));
            },
        );
    };
    frame(e, vec![]);
    let o = frame_origin();
    for (i, &w) in points.iter().enumerate() {
        let pos = o + w;
        let mut events = vec![Event::PointerMoved(pos)];
        if i == 0 || i + 1 == points.len() {
            events.push(Event::PointerButton {
                pos,
                button: PointerButton::Primary,
                pressed: i == 0,
                modifiers: mods,
            });
        }
        frame(e, events)
    }
}
fn frame_origin() -> Pos2 {
    // The canvas fills the panel, so world (0, 0) sits at its center.
    emath::pos2(400., 300.)
}

#[test]
fn canvas_rotate_handle_and_ctrl_drag() {
    let mut e = editor(chain(4));
    e.bond_tools.fixed_angles = true;
    e.select_all();
    let f = frame(&e).unwrap();
    let p = f.pos(Handle::Rotate);
    let q = f.center + Rot2::from_angle(40f32.to_radians()) * (p - f.center);
    let before = angle_of(&e.doc, 0, 3);
    pointer_drag(&mut e, &[p, (p + q) * 0.5, q], Modifiers::NONE);
    let turned = wrap(angle_of(&e.doc, 0, 3) - before).to_degrees();
    assert!((turned - 45.).abs() < 0.5, "{turned}");
    assert_eq!(e.doc.atoms.len(), 4);
    // Ctrl+drag a selected atom: a copy appears and the original stays.
    let a = e.doc.atoms[1].p;
    let original = e.doc.atoms.clone();
    pointer_drag(
        &mut e,
        &[a, a + vec2(60., 40.), a + vec2(120., 80.)],
        Modifiers::COMMAND,
    );
    assert_eq!(e.doc.atoms.len(), 8);
    for (x, y) in e.doc.atoms[..4].iter().zip(&original) {
        assert_eq!(x.p, y.p)
    }
    assert_eq!(e.selection.atoms, [4, 5, 6, 7]);
}

#[test]
fn ctrl_drag_copy_keeps_ring_circles_and_symbols() {
    // Integration of WP4 duplicate with WP5 circles and WP8 symbols.
    let mut d = benzene();
    d.ring_circles.push((0..6).collect());
    d.symbols.push(crate::symbols::Symbol {
        atom: 2,
        kind: crate::symbols::SymKind::CirclePlus,
        offset: vec2(10., 0.),
        n: 0,
        z: None,
        ink: Default::default(),
    });
    let mut e = editor(d);
    e.select_all();
    let p = e.doc.atoms[0].p;
    e.frame.mods = Modifiers::COMMAND;
    let (d, _) = e.select_drag(p, p + vec2(100., 0.), false);
    assert_eq!(d.atoms.len(), 12);
    assert_eq!(d.ring_circles, vec![(0..6).collect::<Vec<_>>(), (6..12).collect()]);
    assert_eq!(d.symbols.len(), 2);
    assert_eq!(d.symbols[1].atom, 8);
    assert_eq!(d.symbols[1].offset, vec2(10., 0.));
}

#[test]
fn select_tool_picks_in_screen_pixels() {
    // 3 screen pixels from the middle of a bond selects it at any zoom.
    let mut d = Doc::default();
    let a = d.add(vec2(0., 0.), "C");
    let b = d.add(vec2(L, 0.), "C");
    d.link(a, b, 1);
    for zoom in [0.25, 1., 4.] {
        let mut e = editor(d.clone());
        e.zoom = zoom;
        let p = vec2(L / 2., 3. / zoom);
        let (_, s) = e.select_drag(p, p, false);
        assert_eq!(s.bonds, [0], "zoom {zoom}");
        // 8 pixels away is empty canvas at every zoom.
        let p = vec2(L / 2., 8. / zoom);
        let (_, s) = e.select_drag(p, p, false);
        assert_eq!(s.len(), 0, "zoom {zoom}");
    }
}
