//! WP-E acceptance tests: selection and transform gestures.
use super::*;
use crate::{
    arrows::{Anchor, Links, Shaft},
    groups::Group,
    hotkeys::Hot,
    model::{Doc, L},
    transform::{frame, handle_at},
};
use eframe::egui::{Event, Modifiers, Pos2, RawInput, Rect};
use emath::pos2;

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
/// Benzene with a methyl on atom 0; returns (doc, ring atom, methyl atom).
fn toluene() -> (Doc, usize, usize) {
    let mut d = benzene();
    let me = d.sprout(0, 1);
    (d, 0, me)
}
fn dist(d: &Doc, a: usize, b: usize) -> f32 {
    (d.atoms[a].p - d.atoms[b].p).length()
}
fn degree(d: &Doc, i: usize) -> usize {
    d.bonds.iter().filter(|b| b.0 == i || b.1 == i).count()
}

/// Drives `Editor::canvas` with pointer events (world origin at the center
/// of an 800×600 canvas, zoom 1).
fn pointer_drag(e: &mut Editor, points: &[V], mods: Modifiers) {
    use eframe::egui::{CentralPanel, PointerButton};
    let ctx = Context::default();
    let run = |e: &mut Editor, events: Vec<Event>| {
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
    run(e, vec![]);
    let o = pos2(400., 300.);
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
        run(e, events)
    }
}

// ------------------------------------------------------------ 1. Alt+drag clone

#[test]
fn alt_drag_of_selection_clones() {
    let mut e = editor(benzene());
    e.select_all();
    let p = e.doc.atoms[0].p;
    e.frame.mods.alt = true;
    e.frame.press_alt = true;
    let (d, s) = e.select_drag(p, p + vec2(100., 0.), false);
    assert_eq!(d.atoms.len(), 12, "two benzenes");
    assert_eq!(d.bonds.len(), 12);
    assert_eq!(s.atoms, (6..12).collect::<Vec<_>>(), "the copy is selected");
    for i in 0..6 {
        assert_eq!(d.atoms[i].p, e.doc.atoms[i].p, "original stays");
        assert!((d.atoms[i + 6].p - e.doc.atoms[i].p - vec2(100., 0.)).length() < 1e-3);
    }
    // Alt+drag of an unselected atom just moves it.
    e.selection = Default::default();
    let (d, _) = e.select_drag(p, p + vec2(30., 0.), false);
    assert_eq!(d.atoms.len(), 6);
}

#[test]
fn alt_drag_clone_through_the_canvas() {
    let mut e = editor(benzene());
    e.select_all();
    let a = e.doc.atoms[0].p;
    let alt = Modifiers {
        alt: true,
        ..Default::default()
    };
    pointer_drag(&mut e, &[a, a + vec2(50., 0.), a + vec2(100., 0.)], alt);
    assert_eq!(e.doc.atoms.len(), 12);
    assert_eq!(e.doc.bonds.len(), 12);
}

#[test]
fn alt_with_a_bond_tool_still_means_free_angle() {
    let mut e = editor(Doc::default());
    let (d, _) = e.gesture(Tool::Draw(1), V::ZERO, vec2(37., 11.), true);
    assert_eq!(d.atoms.len(), 2, "one bond drawn, nothing cloned");
    e.tool = Tool::Draw(1);
    let v = d.atoms[1].p - d.atoms[0].p;
    let want = vec2(37., 11.).angle();
    assert!((v.angle() - want).abs() < 0.02, "free angle {}", v.angle());
}

// ------------------------------------------------------------ 2. pendant rotation

#[test]
fn pendant_rotates_about_its_attachment() {
    let (doc, ring, me) = toluene();
    let mut e = editor(doc);
    e.selection.atoms = vec![me];
    assert_eq!(pendant_pivot(&e.doc, &e.selection), Some(ring));
    let f = frame(&e).expect("a lone pendant atom has a frame");
    assert_eq!(f.center, e.doc.atoms[ring].p);
    let p = f.pos(Handle::Rotate);
    assert_eq!(handle_at(&e, p), Some(Handle::Rotate));
    let q = f.center + Rot2::from_angle(60f32.to_radians()) * (p - f.center);
    let before = dist(&e.doc, ring, me);
    let (d, _) = e.select_drag(p, q, false);
    assert!((dist(&d, ring, me) - before).abs() < 1e-3, "C–C(ring) unchanged");
    let turned = ((d.atoms[me].p - d.atoms[ring].p).angle()
        - (e.doc.atoms[me].p - e.doc.atoms[ring].p).angle())
    .to_degrees()
    .rem_euclid(360.);
    assert!((turned - 60.).abs() < 0.1, "{turned}");
    // The ring itself did not move.
    for i in 0..6 {
        assert_eq!(d.atoms[i].p, e.doc.atoms[i].p)
    }
    // Two bonds to the rest (a ring atom): no pendant pivot.
    e.selection.atoms = vec![1];
    assert_eq!(pendant_pivot(&e.doc, &e.selection), None);
    // A whole structure: none either.
    e.select_all();
    assert_eq!(pendant_pivot(&e.doc, &e.selection), None);
}

#[test]
fn pendant_rotation_by_alt_arrow_keeps_the_bond() {
    let (doc, ring, me) = toluene();
    let mut e = editor(doc);
    e.selection.atoms = vec![me];
    let before = dist(&e.doc, ring, me);
    e.rotate_selection(15f32.to_radians());
    assert!((dist(&e.doc, ring, me) - before).abs() < 1e-3);
}

// ------------------------------------------------------------ 3. rotated labels

/// Anisole: benzene, O on atom 0, methyl on the O. Returns (doc, O, Me).
fn anisole() -> (Doc, usize, usize) {
    let mut d = benzene();
    let o = d.sprout(0, 1);
    d.atoms[o].relabel("O");
    let me = d.sprout(o, 1);
    (d, o, me)
}

#[test]
fn ctrl_rotate_turns_labels_plain_rotate_does_not() {
    let (doc, o, me) = anisole();
    let mut e = editor(doc);
    e.bond_tools.fixed_angles = true;
    e.selection.atoms = vec![o, me];
    let f = frame(&e).unwrap();
    let p = f.pos(Handle::Rotate);
    let q = f.center + Rot2::from_angle(90f32.to_radians()) * (p - f.center);
    let (d, _) = e.select_drag(p, q, false);
    assert_eq!(d.atoms[o].label_angle, 0., "plain rotate keeps labels upright");
    e.frame.mods = Modifiers::COMMAND;
    let (d, _) = e.select_drag(p, q, false);
    assert!((d.atoms[o].label_angle - 90.).abs() < 1e-3, "{}", d.atoms[o].label_angle);
    assert_eq!(d.atoms[me].label_angle, 0., "bare carbon has no label");
    // Four quarter turns come back upright.
    let mut d = d;
    let s = e.selection.clone();
    for _ in 0..3 {
        turn_labels(&mut d, &s, std::f32::consts::FRAC_PI_2)
    }
    assert_eq!(d.atoms[o].label_angle, 0.);
}

#[test]
fn rotated_label_renders_turned_and_round_trips() {
    let (mut d, o, _) = anisole();
    d.atoms[o].label_angle = 90.;
    let marks = d.base_marks(false);
    let span = marks
        .iter()
        .find_map(|m| match m {
            Mark::CaptionSpan(s) if s.text == "O" => Some(s.clone()),
            _ => None,
        })
        .expect("rotated O drawn as a span");
    assert!((span.angle - std::f32::consts::FRAC_PI_2).abs() < 1e-4);
    // Centred on the atom.
    let c = span.p + vec2(span.width() / 2., 0.);
    assert!((c - d.atoms[o].p).length() < 2., "{c:?}");
    let svg = d.svg(false);
    assert!(svg.contains("rotate(90"), "SVG text is rotated");
    // Saved and loaded; an upright label writes nothing.
    let json = serde_json::to_string(&d).unwrap();
    let back: Doc = serde_json::from_str(&json).unwrap();
    assert_eq!(back.atoms[o].label_angle, 90.);
    assert!(!serde_json::to_string(&benzene()).unwrap().contains("label_angle"));
}

#[test]
fn rotate_dialog_option_turns_labels() {
    let (doc, o, me) = anisole();
    let mut e = editor(doc);
    e.selection.atoms = vec![o, me];
    rotate_from_dialog(&mut e, 30f32.to_radians());
    assert_eq!(e.doc.atoms[o].label_angle, 0.);
    e.frame.rotate_labels = true;
    let undo = e.undo.len();
    rotate_from_dialog(&mut e, 30f32.to_radians());
    assert!((e.doc.atoms[o].label_angle - 30.).abs() < 1e-3);
    assert_eq!(e.undo.len(), undo + 1, "one undo step");
}

// ------------------------------------------------------------ 4. join ≥3

fn ethanes() -> Doc {
    let mut d = Doc::default();
    for k in 0..3 {
        let base = vec2(k as f32 * 150., k as f32 * 40.);
        let a = d.add(base, "C");
        let b = d.add(base + vec2(L, 0.), "C");
        d.link(a, b, 1);
    }
    d
}

#[test]
fn join_three_terminal_carbons() {
    let mut e = editor(ethanes());
    let first = e.doc.atoms[0].p;
    e.selection.atoms = vec![0, 2, 4];
    crate::transform::join(&mut e);
    let d = &e.doc;
    assert_eq!(d.atoms.len(), 4, "{:?}", e.status);
    assert_eq!(d.bonds.len(), 3);
    let hub = (0..4).find(|&i| degree(d, i) == 3).expect("one atom with 3 bonds");
    assert!((d.atoms[hub].p - first).length() < 1e-3, "at the first selected atom");
    // The other ends kept their bond length.
    for i in 0..4 {
        if i != hub {
            assert!((dist(d, i, hub) - L).abs() < 1e-3)
        }
    }
}

#[test]
fn join_many_keeps_the_front_label() {
    let mut d = ethanes();
    d.atoms[4].relabel("N");
    let mut e = editor(d);
    e.selection.atoms = vec![0, 2, 4];
    crate::transform::join(&mut e);
    assert_eq!(e.doc.atoms.len(), 4);
    let hub = (0..4).find(|&i| degree(&e.doc, i) == 3).unwrap();
    assert_eq!(e.doc.atoms[hub].e, "N");
    // Overlapping atoms still merge the old way; two apart still join.
    let mut d = Doc::default();
    let a = d.add(V::ZERO, "C");
    let b = d.add(vec2(3., 0.), "C");
    let c = d.add(vec2(200., 0.), "C");
    assert!(join_many(&mut d, &[a, b, c]).is_none(), "overlap: not this rule");
}

// ------------------------------------------------------------ 5. scale prompt

#[test]
fn corner_scale_prompt_yes_scales_settings_no_keeps_them() {
    let mut e = editor(benzene());
    e.select_all();
    let f = frame(&e).unwrap();
    let grab = f.corner(2);
    let anchor = f.corner(0);
    let q = anchor + (grab - anchor) * 1.5;
    let prompt = prompt_for(&e, grab, q).expect("corner scale asks");
    assert!((prompt.factor - 1.5).abs() < 1e-3);
    // Side handles distort and do not ask.
    assert!(prompt_for(&e, f.side(1), f.side(1) + vec2(30., 0.)).is_none());
    let (d, _) = e.select_drag(grab, q, false);
    let style = e.doc.style;
    e.change(d);
    e.frame.prompt = Some(prompt.clone());
    answer_prompt(&mut e, false);
    assert_eq!(e.doc.style, style, "No: coordinates only");
    assert!(e.frame.prompt.is_none());
    e.frame.prompt = Some(prompt);
    answer_prompt(&mut e, true);
    assert!((e.doc.style.bond_length - style.bond_length * 1.5).abs() < 1e-3);
    assert!((e.doc.style.label - style.label * 1.5).abs() < 1e-3);
    assert!((e.doc.style.stroke - style.stroke * 1.5).abs() < 1e-3);
}

#[test]
fn partial_scale_sizes_selected_labels_only() {
    let (doc, o, _) = anisole();
    let mut d = doc;
    let n = d.add(vec2(300., 0.), "N");
    let style = d.style;
    let s = Selection {
        atoms: vec![o],
        ..Default::default()
    };
    scale_settings(&mut d, &s, 2.);
    assert_eq!(d.style, style, "document settings untouched");
    assert_eq!(d.atoms[o].label_fmt.size, Some(style.label * 2.));
    assert_eq!(d.atoms[n].label_fmt.size, None);
}

#[test]
fn corner_scale_through_the_canvas_raises_the_prompt() {
    let mut e = editor(benzene());
    e.select_all();
    let f = frame(&e).unwrap();
    let grab = f.corner(2);
    let q = f.corner(0) + (grab - f.corner(0)) * 1.5;
    pointer_drag(&mut e, &[grab, (grab + q) * 0.5, q], Modifiers::NONE);
    let p = e.frame.prompt.clone().expect("prompt pending");
    assert!((p.factor - 1.5).abs() < 0.02, "{}", p.factor);
}

// ------------------------------------------------------------ 6. Shift+Alt+Arrow

#[test]
fn shift_alt_arrow_with_selection_turns_it_in_3d() {
    // R5-4: was a "not available" note; ChemDraw turns the selection 12°.
    let mut e = editor(benzene());
    e.select_all();
    let mods = Modifiers {
        alt: true,
        shift: true,
        ..Default::default()
    };
    let ctx = Context::default();
    let mut used = false;
    let _ = ctx.run(
        RawInput {
            events: vec![Event::Key {
                key: egui::Key::ArrowUp,
                physical_key: None,
                pressed: true,
                repeat: false,
                modifiers: mods,
            }],
            modifiers: mods,
            ..Default::default()
        },
        |c| used = crate::hotkeys::pre_dispatch(&mut e, c),
    );
    assert!(used);
    assert!(e.status.contains("12°"), "{}", e.status);
    assert!(e.doc.atoms.iter().any(|a| a.z != 0.));
}

// ------------------------------------------------------------ 7. chain reversal

#[test]
fn ctrl_alt_reverses_the_chain() {
    let mut e = editor(Doc::default());
    e.tool = Tool::Chain;
    e.bond_tools.fixed_angles = true;
    e.bond_tools.fixed_lengths = false;
    let q = vec2(150., 0.);
    let (d, _) = e.gesture(Tool::Chain, V::ZERO, q, false);
    assert!(d.atoms.len() > 2);
    assert!(d.atoms.iter().skip(1).all(|a| a.p.x > 0.), "normal: toward the pointer");
    e.ring_tools.ctrl = true;
    let (d, _) = e.gesture(Tool::Chain, V::ZERO, q, true);
    assert!(d.atoms.len() > 2);
    assert!(
        d.atoms.iter().skip(1).all(|a| a.p.x < 0.),
        "Ctrl+Alt: opposite side of the start atom"
    );
    // Fixed Lengths on: Ctrl+Alt is not the reversal chord.
    e.bond_tools.fixed_lengths = true;
    assert!(!chain_reversed(&e, true));
}

// ------------------------------------------------------------ 8. g selects the bond

#[test]
fn g_over_a_bond_then_delete_removes_only_the_bond() {
    let mut e = editor(benzene());
    e.tool = Tool::Draw(1);
    e.set_hot(Some(Hot::Bond(0)));
    assert!(e.hotkey_char('g'));
    assert_eq!(e.selection.bonds, vec![0]);
    assert!(e.selection.atoms.is_empty());
    e.delete();
    assert_eq!(e.doc.atoms.len(), 6);
    assert_eq!(e.doc.bonds.len(), 5);
}

// ------------------------------------------------------------ H-bond rule

#[test]
fn hydrogen_bond_starts_at_an_explicit_h() {
    let mut d = Doc::default();
    let o = d.add(V::ZERO, "O");
    let h = d.add(vec2(L, 0.), "H");
    d.link(o, h, 1);
    let mut e = editor(d);
    e.tool = Tool::Draw(17);
    let from_h = d_atoms(&e, h);
    let (d, _) = e.gesture(Tool::Draw(17), from_h, from_h + vec2(L, 0.), false);
    assert_eq!(d.bonds.len(), 2, "from H: drawn");
    assert_eq!(d.bonds[1].2, 17);
    let (d, _) = e.gesture(Tool::Draw(17), V::ZERO, vec2(0., L), false);
    assert_eq!(d, e.doc, "from O: refused");
    let (d, _) = e.gesture(Tool::Draw(17), vec2(0., 200.), vec2(L, 200.), false);
    assert_eq!(d, e.doc, "from empty space: refused");
    assert!(hbond_refusal(&e, V::ZERO).is_some());
    assert!(hbond_refusal(&e, from_h).is_none());
}
fn d_atoms(e: &Editor, i: usize) -> V {
    e.doc.atoms[i].p
}

// ------------------------------------------------------------ duplicate + links

fn with_arrow(mut d: Doc) -> Doc {
    let a = d.atoms[0].p;
    let (b0, b1) = (d.atoms[1].p, d.atoms[2].p);
    let mid = (b0 + b1) * 0.5;
    let mut s = Shaft::from((a + vec2(0., -10.), mid + vec2(0., -10.)));
    s.6 = Links {
        from: Some(Anchor {
            target: Target::Atom(0),
            offset: vec2(0., -10.),
        }),
        to: Some(Anchor {
            target: Target::Bond(1, 2),
            offset: vec2(0., -10.),
        }),
    };
    d.arrows.push(s);
    d
}

#[test]
fn ctrl_drag_copies_groups_and_relinks_arrows() {
    let mut d = with_arrow(benzene());
    d.groups.push(Group {
        atoms: (0..6).collect(),
        arrows: vec![0],
        ..Default::default()
    });
    let mut e = editor(d);
    e.select_all();
    e.frame.mods = Modifiers::COMMAND;
    let p = e.doc.atoms[3].p;
    let (d, _) = e.select_drag(p, p + vec2(200., 0.), false);
    assert_eq!(d.atoms.len(), 12);
    assert_eq!(d.arrows.len(), 2);
    let links = d.arrows[1].6;
    assert_eq!(links.from.unwrap().target, Target::Atom(6));
    assert_eq!(links.to.unwrap().target, Target::Bond(7, 8));
    assert_eq!(d.groups.len(), 2, "the group is copied");
    assert_eq!(d.groups[1].atoms, (6..12).collect::<Vec<_>>());
    assert_eq!(d.groups[1].arrows, vec![1]);
    // The original arrow still points at the original atoms.
    assert_eq!(d.arrows[0].6.from.unwrap().target, Target::Atom(0));
}

#[test]
fn ctrl_drag_drops_links_to_atoms_left_behind() {
    let d = with_arrow(benzene());
    let mut e = editor(d);
    e.selection.atoms = vec![0];
    e.selection.arrows = vec![0];
    e.frame.mods = Modifiers::COMMAND;
    let p = e.doc.atoms[0].p;
    let (d, _) = e.select_drag(p, p + vec2(200., 0.), false);
    let links = d.arrows[1].6;
    assert_eq!(links.from.unwrap().target, Target::Atom(6));
    assert!(links.to.is_none(), "bond 1–2 was not copied");
}

#[test]
fn linked_arrow_follows_a_rotation() {
    let mut e = editor(with_arrow(benzene()));
    e.selection.atoms = (0..6).collect();
    e.rotate_selection(std::f32::consts::FRAC_PI_2);
    let d = &e.doc;
    let s = &d.arrows[0];
    let from = s.6.from.unwrap();
    // The offset turned with the atoms: still the same side of the ring.
    assert!((from.offset - Rot2::from_angle(std::f32::consts::FRAC_PI_2) * vec2(0., -10.)).length() < 1e-3);
    assert!((s.0 - (d.atoms[0].p + from.offset)).length() < 1e-3);
    let to = s.6.to.unwrap();
    assert!((s.1 - (Target::Bond(1, 2).pos(d).unwrap() + to.offset)).length() < 1e-3);
}
