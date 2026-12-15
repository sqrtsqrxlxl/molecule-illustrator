//! WP-B acceptance tests: preferences, Text menu, caption tables, Interpret
//! Chemically, linked analysis captions, Analysis Paste, atom number
//! styles, Atom ID and the Character Map.
use crate::{
    captions::{Caption, Justify, LineSpacing},
    commands::Cmd,
    editor::Editor,
    linked::Prop,
    model::{Doc, L},
    prefs::{Prefs, TEST_PREFS},
    render::Mark,
    textfmt::LabelAlign,
};
use eframe::egui::{self, Context, Vec2 as V};

fn with_prefs<T>(f: impl FnOnce(&mut Prefs), body: impl FnOnce() -> T) -> T {
    let mut p = Prefs::default();
    f(&mut p);
    TEST_PREFS.with(|c| *c.borrow_mut() = Some(p));
    let out = body();
    TEST_PREFS.with(|c| *c.borrow_mut() = None);
    out
}
fn label_opts<T>(align: bool, rectify: bool, body: impl FnOnce() -> T) -> T {
    crate::prefs::LABEL_OPTIONS.with(|c| c.set(Some((align, rectify))));
    let out = body();
    crate::prefs::LABEL_OPTIONS.with(|c| c.set(None));
    out
}
fn texts(marks: &[Mark]) -> Vec<(String, V)> {
    marks
        .iter()
        .filter_map(|m| match m {
            Mark::Text(p, t, ..) => Some((t.clone(), *p)),
            Mark::CaptionSpan(s) => Some((s.text.clone(), s.p)),
            _ => None,
        })
        .collect()
}
/// O at the origin bonded to a carbon on its right: the bond comes from the
/// right, so automatic alignment reads HO.
fn hydroxyl_left() -> Doc {
    let mut d = Doc::default();
    let o = d.add(V::ZERO, "O");
    let c = d.add(V::new(L, 0.), "C");
    d.link(o, c, 1);
    d
}
fn h_x(d: &Doc) -> f32 {
    texts(&d.base_marks(false))
        .into_iter()
        .find(|t| t.0 == "H")
        .expect("hydrogen drawn")
        .1
        .x
}
fn editor(d: Doc) -> Editor {
    let mut e = Editor::default();
    e.change(d);
    e
}
fn benzene() -> Doc {
    let mut d = Doc::default();
    d.ring(V::new(100., 100.), 6, true);
    d
}

// ---- 1. Preferences -----------------------------------------------------

#[test]
fn auto_label_align_off_keeps_oh() {
    let d = hydroxyl_left();
    let on = label_opts(true, true, || h_x(&d));
    let off = label_opts(false, true, || h_x(&d));
    assert!(on < 0., "automatic alignment draws HO");
    assert!(off > 0., "OH drawn left stays OH with alignment off");
    // Multi-token labels follow the same preference.
    let mut d = Doc::default();
    let a = d.add(V::ZERO, "C");
    let c = d.add(V::new(L, 0.), "C");
    d.link(a, c, 1);
    d.set_label(a, "CO2H");
    let order = |d: &Doc| {
        let t = texts(&d.base_marks(false));
        let x = |s: &str| t.iter().find(|x| x.0 == s).unwrap().1.x;
        x("C") < x("H")
    };
    assert!(label_opts(false, true, || order(&d)));
    assert!(!label_opts(true, true, || order(&d)));
}

#[test]
fn rectify_h_controls_typed_hydrogens() {
    let typed = |label: &str| {
        let mut d = Doc::default();
        let c = d.add(V::ZERO, "C");
        let x = d.add(V::new(L, 0.), "C");
        d.link(c, x, 1);
        d.set_label(x, label);
        d
    };
    // Off: OH2 keeps H2.
    let d = label_opts(true, false, || typed("OH2"));
    assert_eq!(d.atoms[1].fixed_h, Some(2));
    assert_eq!(d.analyze().formula(), "CH5O");
    // Off: hydrogens stay fixed when another bond is added.
    let d = label_opts(true, false, || typed("NH2"));
    assert_eq!(d.atoms[1].fixed_h, Some(2));
    // On: the hydrogens follow the valence.
    let d = label_opts(true, true, || typed("OH2"));
    assert_eq!(d.atoms[1].fixed_h, None);
    assert_eq!(d.analyze().formula(), "CH4O");
}

fn key(key: egui::Key, modifiers: egui::Modifiers) -> egui::RawInput {
    egui::RawInput {
        events: vec![egui::Event::Key {
            key,
            physical_key: None,
            pressed: true,
            repeat: false,
            modifiers,
        }],
        ..Default::default()
    }
}
fn caption_frame(e: &mut Editor, ctx: &Context, input: egui::RawInput) {
    let _ = ctx.run(input, |ctx| e.caption_ui(ctx));
}

#[test]
fn alt_enter_newline_pref_switches_enter() {
    let ctx = Context::default();
    let start = |e: &mut Editor| {
        e.begin_caption(V::new(10., 10.), None);
        e.caption.as_mut().unwrap().caption.replace_text("abc".into());
    };
    // On: Enter applies the caption.
    let on = with_prefs(
        |p| p.alt_enter_newline = true,
        || {
            let mut e = Editor::default();
            start(&mut e);
            caption_frame(&mut e, &ctx, Default::default());
            caption_frame(&mut e, &ctx, key(egui::Key::Enter, egui::Modifiers::NONE));
            (e.caption.is_none(), e.doc.notes.len())
        },
    );
    assert_eq!(on, (true, 1));
    // Off: Enter is a line break, Ctrl+Enter applies.
    let ctx = Context::default();
    let off = with_prefs(
        |p| p.alt_enter_newline = false,
        || {
            let mut e = Editor::default();
            start(&mut e);
            caption_frame(&mut e, &ctx, Default::default());
            caption_frame(&mut e, &ctx, key(egui::Key::Enter, egui::Modifiers::NONE));
            let open = e.caption.is_some();
            caption_frame(&mut e, &ctx, key(egui::Key::Enter, egui::Modifiers::COMMAND));
            (open, e.caption.is_none(), e.doc.notes.len())
        },
    );
    assert_eq!(off, (true, true, 1));
}

#[test]
fn normalize_aromatic_draws_new_rings_with_circles() {
    let add_ring = || {
        let mut e = Editor::default();
        e.change(benzene());
        e.doc.ring_circles.len()
    };
    assert_eq!(with_prefs(|p| p.normalize_aromatic = true, add_ring), 1);
    assert_eq!(with_prefs(|p| p.normalize_aromatic = false, add_ring), 0);
    // Existing rings are left alone; only the new ring is converted.
    let n = with_prefs(
        |p| p.normalize_aromatic = true,
        || {
            let mut e = Editor::default();
            e.change(benzene());
            let mut d = e.doc.clone();
            d.ring(V::new(400., 100.), 6, true);
            e.change(d);
            e.doc.ring_circles.len()
        },
    );
    assert_eq!(n, 2);
}

// ---- 2. Text menu -------------------------------------------------------

#[test]
fn text_accelerators_justified_and_automatic() {
    let accel = |c: Cmd| {
        crate::commands::TABLE
            .iter()
            .find(|r| r.0 == c)
            .and_then(|r| r.3)
            .map(|(m, k)| (m.command, m.shift, m.alt, k))
    };
    assert_eq!(accel(Cmd::Justified), Some((true, true, false, egui::Key::J)));
    assert_eq!(accel(Cmd::Automatic), Some((true, true, false, egui::Key::M)));
}

#[test]
fn caption_font_exports_to_cdxml_and_back() {
    let mut d = Doc::default();
    let mut c = Caption::plain(V::new(10., 10.), "Label".into());
    c.2.font = Some("Times New Roman".into());
    d.notes.push(c);
    let xml = d.cdxml();
    assert!(xml.contains(r#"name="Times New Roman""#), "{xml}");
    let id = crate::fonts::cdxml_id(Some("Times New Roman"));
    assert!(xml.contains(&format!(r#"font="{id}""#)));
    let back = Doc::parse(&xml, "cdxml").unwrap();
    assert_eq!(back.notes[0].2.font.as_deref(), Some("Times New Roman"));
}

#[test]
fn text_menu_applies_to_captions_and_edited_label() {
    let ctx = Context::default();
    let mut d = hydroxyl_left();
    d.notes.push(Caption::plain(V::new(0., 80.), "one two three four".into()));
    let mut e = editor(d);
    // A label being edited takes the style and alignment.
    e.open_label_editor(0);
    assert!(e.enabled(Cmd::Bold));
    e.exec(Cmd::Bold, &ctx);
    e.exec(Cmd::StackedAbove, &ctx);
    assert_eq!(e.doc.atoms[0].label_fmt.flags & 1, 1);
    assert_eq!(e.doc.atoms[0].label_fmt.align, LabelAlign::Above);
    e.labels.edit = None;
    // Captions: Justified, font and fixed line spacing in one menu.
    e.selection = Default::default();
    e.selection.notes = vec![0];
    e.exec(Cmd::Justified, &ctx);
    assert_eq!(e.doc.notes[0].2.align, Justify::Justified);
    e.text_op(crate::textfmt::TextOp::Font(Some("Times New Roman".into())));
    e.text_op(crate::textfmt::TextOp::Spacing(LineSpacing::Fixed(30.)));
    e.text_op(crate::textfmt::TextOp::Size(16.));
    let c = &e.doc.notes[0];
    assert_eq!(c.2.font.as_deref(), Some("Times New Roman"));
    assert_eq!(c.2.spacing, LineSpacing::Fixed(30.));
    assert!(c.faces().iter().all(|f| f.size == Some(16.)));
    // Bold labels are drawn as styled spans.
    let styled = e
        .doc
        .base_marks(false)
        .iter()
        .any(|m| matches!(m, Mark::CaptionSpan(s) if s.text == "O" && s.flags & 1 == 1));
    assert!(styled);
}

#[test]
fn justified_and_line_spacing_layout() {
    let style = Doc::default().style;
    let mut c = Caption::plain(V::ZERO, "aa bb cc dd\nxx".into());
    c.2.align = Justify::Justified;
    let (_, spans) = c.layout(style);
    let line_y = spans[0].p.y;
    let first: Vec<_> = spans.iter().filter(|s| s.p.y == line_y).collect();
    let right = first.iter().map(|s| s.p.x + s.width()).fold(f32::MIN, f32::max);
    let (bounds, _) = c.layout(style);
    assert!((right - bounds.max.x).abs() < 1.5);
    // Fixed spacing sets the baseline distance.
    c.2.align = Justify::Left;
    c.2.spacing = LineSpacing::Fixed(40.);
    let (_, spans) = c.layout(style);
    let ys: Vec<f32> = spans.iter().map(|s| s.p.y).collect();
    let gap = ys.iter().cloned().fold(f32::MIN, f32::max) - ys.iter().cloned().fold(f32::MAX, f32::min);
    assert!((gap - 40.).abs() < 0.5, "{gap}");
    // CDXML keeps both.
    let mut d = Doc::default();
    c.2.align = Justify::Justified;
    d.notes.push(c);
    let back = Doc::parse(&d.cdxml(), "cdxml").unwrap();
    assert_eq!(back.notes[0].2.align, Justify::Justified);
    assert_eq!(back.notes[0].2.spacing, LineSpacing::Fixed(40.));
}

// ---- 3. Caption Tab tables ----------------------------------------------

#[test]
fn caption_tab_builds_tables() {
    let mut e = Editor::default();
    let style = e.doc.style;
    let typed = |e: &mut Editor, s: &str| {
        e.caption.as_mut().unwrap().caption.replace_text(s.into());
    };
    e.begin_caption(V::new(50., 50.), None);
    typed(&mut e, "a");
    e.caption_tab();
    typed(&mut e, "b");
    e.caption_tab();
    e.caption_tab();
    typed(&mut e, "c");
    e.apply_caption(false);
    assert_eq!(e.doc.notes.len(), 3);
    let (a, b, c) = (&e.doc.notes[0], &e.doc.notes[1], &e.doc.notes[2]);
    let ra = a.layout(style).0;
    assert!((b.0.x - (ra.max.x + 20.)).abs() < 0.01, "x(b) = x(a) + width(a) + 20");
    assert!((b.0.y - a.0.y).abs() < 0.01);
    assert!((c.0.x - a.0.x).abs() < 0.01, "x(c) = x(a)");
    assert!(c.0.y > ra.max.y + 19.);
}

// ---- 4. Interpret Chemically ---------------------------------------------

#[test]
fn interpret_off_label_adds_nothing() {
    let mut d = Doc::default();
    let c = d.add(V::ZERO, "C");
    let x = d.add(V::new(L, 0.), "C");
    d.link(c, x, 1);
    d.set_label(x, "Ph");
    assert_eq!(d.analyze().formula(), "C7H8");
    let mut e = editor(d);
    e.set_label_interpret(1, false);
    assert!(e.doc.atoms[1].label_fmt.plain);
    assert_eq!(e.doc.analyze().formula(), "CH3");
    assert!(e.doc.analyze().warnings.is_empty());
    assert!(crate::warnings::check(&e.doc).is_empty());
    // Unknown text: a warning while interpreted, none once plain.
    let mut d = e.doc.clone();
    d.atoms[1].label_fmt.plain = false;
    d.set_label(1, "Qzx");
    assert!(!crate::warnings::check(&d).is_empty());
    let mut e = editor(d);
    e.selection.atoms = vec![1];
    e.exec(Cmd::InterpretChemically, &Context::default());
    assert!(crate::warnings::check(&e.doc).is_empty());
    // Back on: the label is read again.
    e.set_label_interpret(1, true);
    assert!(!e.doc.atoms[1].label_fmt.plain);
    // A simple element label keeps its visible text when switched off.
    let mut e = editor(hydroxyl_left());
    e.set_label_interpret(0, false);
    assert_eq!(e.doc.atoms[0].e, "OH");
    assert_eq!(e.doc.analyze().formula(), "CH3");
}

#[test]
fn interpreted_caption_subscripts_formula() {
    let style = Doc::default().style;
    let mut c = Caption::plain(V::ZERO, "H2O".into());
    let plain_digit = c.layout(style).1.iter().any(|s| s.text.contains('2') && s.flags & 32 == 0);
    c.2.interpret = true;
    let (_, spans) = c.layout(style);
    assert!(plain_digit);
    assert!(spans.iter().any(|s| s.text == "2" && s.flags & 32 != 0));
}

// ---- 5. Linked analysis captions -----------------------------------------

#[test]
fn linked_formula_caption_updates_moves_and_deletes() {
    let mut e = editor(benzene());
    assert_eq!(e.toggle_analysis(Prop::Formula), 1);
    assert_eq!(e.doc.notes[0].1, "Chemical Formula: C6H6");
    // Add a methyl: the caption reads C7H8 without any command.
    let mut d = e.doc.clone();
    let p = d.atoms[0].p + V::new(0., -L);
    let m = d.add(p, "C");
    d.link(0, m, 1);
    e.change(d);
    assert_eq!(e.doc.notes[0].1, "Chemical Formula: C7H8");
    // Moving the molecule moves the caption.
    let before = e.doc.notes[0].0;
    let mut d = e.doc.clone();
    for a in &mut d.atoms {
        a.p += V::new(30., 5.)
    }
    e.change(d);
    assert_eq!(e.doc.notes[0].0, before + V::new(30., 5.));
    // Auto-update off freezes the text.
    e.set_auto_update(0, false);
    let mut d = e.doc.clone();
    let p = d.atoms[m].p + V::new(L, 0.);
    let x = d.add(p, "C");
    d.link(m, x, 1);
    e.change(d);
    assert_eq!(e.doc.notes[0].1, "Chemical Formula: C7H8");
    // Deleting the molecule deletes the linked caption.
    let mut d = e.doc.clone();
    d.remove((0..d.atoms.len()).collect());
    e.change(d);
    assert!(e.doc.notes.is_empty());
}

#[test]
fn linked_caption_survives_anchor_deletion_and_toggles() {
    let mut e = editor(benzene());
    e.toggle_analysis(Prop::MolWeight);
    assert!(e.doc.notes[0].1.starts_with("Molecular Weight: 78.11"));
    // Remove the anchor atom; the caption re-anchors on the rest.
    let mut d = e.doc.clone();
    d.remove(vec![0]);
    e.change(d);
    assert_eq!(e.doc.notes.len(), 1);
    assert!(e.doc.notes[0].2.link.is_some());
    // The menu item is a toggle.
    e.toggle_analysis(Prop::MolWeight);
    assert!(e.doc.notes.is_empty());
    // All lists every property.
    e.toggle_analysis(Prop::All);
    let t = &e.doc.notes[0].1;
    for p in ["Chemical Formula", "Exact Mass", "Molecular Weight", "m/z", "Elemental Analysis"] {
        assert!(t.contains(p), "{t}")
    }
}

#[test]
fn structure_to_name_caption_is_linked() {
    let mut d = Doc::default();
    let a = d.add(V::ZERO, "C");
    let b = d.add(V::new(L, 0.), "C");
    d.link(a, b, 1);
    let mut e = editor(d);
    e.exec(Cmd::StructureToName, &Context::default());
    assert_eq!(e.doc.notes[0].1, "ethane");
    assert!(e.doc.notes[0].2.link.is_some());
    let mut d = e.doc.clone();
    let c = d.add(V::new(2. * L, 0.), "C");
    d.link(b, c, 1);
    e.change(d);
    assert_eq!(e.doc.notes[0].1, "propane");
}

#[test]
fn linked_caption_saves_and_old_captions_load() {
    let mut e = editor(benzene());
    e.toggle_analysis(Prop::Formula);
    let json = serde_json::to_string(&e.doc).unwrap();
    let back: Doc = serde_json::from_str(&json).unwrap();
    assert_eq!(back.notes[0].2.link, e.doc.notes[0].2.link);
    // Old caption JSON without the new fields still loads.
    let old: Caption = serde_json::from_str(r#"[[1.0,2.0],"x",{"align":"Center","runs":[]}]"#).unwrap();
    assert!(old.2.link.is_none() && old.2.font.is_none() && !old.2.interpret);
}

// ---- 6. Analysis window Paste and Decimals ------------------------------

#[test]
fn analysis_paste_and_decimals() {
    let mut e = editor(benzene());
    e.text_tools.decimals = 3;
    e.paste_analysis();
    let (_, hi) = benzene().drawing_bounds();
    let c = e.doc.notes.last().unwrap();
    assert!(c.0.y > hi.y, "caption under the drawing");
    assert!(c.1.contains("Molecular Weight: 78.114"), "{}", c.1);
    assert!(c.1.contains("Chemical Formula: C6H6"));
    // Not linked: it is a snapshot of the shown values.
    assert!(c.2.link.is_none());
}

// ---- 7. Atom numbers and Atom ID ----------------------------------------

#[test]
fn greek_atom_numbers_and_atom_id() {
    let mut d = Doc::default();
    for k in 0..3 {
        let i = d.add(V::new(k as f32 * L, 0.), "C");
        if k > 0 {
            d.link(i - 1, i, 1)
        }
    }
    let n = crate::numbering::Numbering {
        series: crate::numbering::Series::Greek,
        ..Default::default()
    };
    n.assign(&mut d, &[0, 1, 2]);
    let t: Vec<_> = d.atoms.iter().map(|a| a.number.text.clone()).collect();
    assert_eq!(t, ["α", "β", "γ"]);
    let n26 = crate::numbering::Numbering {
        series: crate::numbering::Series::Greek,
        next: 25,
        ..Default::default()
    };
    assert_eq!(n26.label(25), "α′");
    let mut e = editor(d);
    e.selection.atoms = vec![1];
    e.exec(Cmd::ShowAtomId, &Context::default());
    let ids = crate::textfmt::id_marks(&e.doc);
    assert_eq!(ids.len(), 1);
    assert!(matches!(&ids[0], Mark::Text(_, t, ..) if t == "2"));
    assert!(texts(&e.doc.marks(false)).iter().any(|t| t.0 == "2"));
}

// ---- 8. Character Map ----------------------------------------------------

#[test]
fn character_map_inserts_and_keeps_recent() {
    let greek = crate::charmap::PAGES.iter().position(|p| p.1 == "Greek").unwrap();
    assert!(crate::charmap::characters(greek, None).contains(&'α'));
    let mut map = crate::charmap::CharMap::default();
    for c in "abcdefghij".chars() {
        map.used(c)
    }
    map.used('c');
    assert_eq!(map.recent.len(), 8);
    assert_eq!(map.recent[0], 'c');
    // Inactive with no editor open; inserts into the caption editor.
    let mut e = Editor::default();
    assert!(!e.insert_char('α'));
    e.begin_caption(V::ZERO, None);
    e.caption.as_mut().unwrap().caption.replace_text("ab".into());
    // The cursor sits where the user left it (here: the start).
    assert!(e.insert_char('α'));
    e.apply_caption(false);
    assert_eq!(e.doc.notes[0].1, "αab");
    // And into the atom label editor.
    let mut e = editor(hydroxyl_left());
    e.open_label_editor(1);
    assert!(e.insert_char('β'));
    assert!(e.labels.edit.as_ref().unwrap().text.ends_with('β'));
}
