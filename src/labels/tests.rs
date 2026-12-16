use super::*;
use crate::render::Mark;
use eframe::egui::{
    pos2, vec2, CentralPanel, Context, Event, Key, Modifiers, PointerButton, Pos2, RawInput, Rect,
};

/// A methyl carbon at the origin bonded to atom 1, which carries `label`.
fn on_methyl(label: &str) -> Doc {
    let mut d = Doc::default();
    let c = d.add(V::new(0., 0.), "C");
    let x = d.add(V::new(L, 0.), "C");
    d.link(c, x, 1);
    d.set_label(x, label);
    d
}
fn formula(d: &Doc) -> String {
    d.analyze().formula()
}
fn texts(marks: &[Mark]) -> Vec<(String, V)> {
    marks
        .iter()
        .filter_map(|m| match m {
            Mark::Text(p, t, ..) => Some((t.clone(), *p)),
            _ => None,
        })
        .collect()
}

#[test]
fn label_kinds() {
    assert_eq!(parse("Fe").kind, LabelKind::Element);
    assert_eq!(parse("Me").kind, LabelKind::Nickname);
    assert_eq!(parse("CO2Me").kind, LabelKind::Nickname);
    assert_eq!(parse("Boc").kind, LabelKind::Nickname);
    assert_eq!(parse("CH2OH").kind, LabelKind::Formula);
    assert_eq!(parse("OTBS").kind, LabelKind::Formula);
    assert_eq!(parse("CH2OTBS").kind, LabelKind::Formula);
    assert_eq!(parse("R1").kind, LabelKind::Generic);
    assert_eq!(parse("X").kind, LabelKind::Generic);
    assert_eq!(parse("hello").kind, LabelKind::Text);
    assert_eq!(parse("Qz9").kind, LabelKind::Text);
    // Element collisions resolve to the nickname only with exactly one bond.
    for name in ["Ac", "Pr", "Np", "Am", "Ts"] {
        assert_eq!(parse_ctx(name, 1, 1).kind, LabelKind::Nickname, "{name}");
        assert_eq!(parse_ctx(name, 0, 0).kind, LabelKind::Element, "{name}");
        assert_eq!(parse_ctx(name, 2, 2).kind, LabelKind::Element, "{name}");
    }
    let p = parse("CH2OH");
    assert_eq!(p.tokens, ["C", "H2", "O", "H"]);
    assert_eq!(p.attach, 0);
    let p = parse("HO2C");
    assert_eq!(p.tokens, ["H", "O2", "C"]);
    assert_eq!(p.attach, 2);
    let p = parse("NH3+");
    assert_eq!((p.charge, p.tokens.len()), (1, 2));
}

#[test]
fn formula_labels_analyze() {
    for (label, expected) in [
        ("CH2OH", "C2H6O"),
        ("CO2Me", "C3H6O2"),
        ("NHBoc", "C6H13NO2"),
        ("NH3+", "CH6N (+1)"),
        ("OTBS", "C7H18OSi"),
        ("CH2OTBS", "C8H20OSi"),
        ("Ph", "C7H8"),
        ("CF3", "C2H3F3"),
        ("CO2H", "C2H4O2"),
        ("HO2C", "C2H4O2"),
        ("COMe", "C3H6O"),
        ("C(O)CH3", "C3H6O"),
        ("CH(CH3)2", "C4H10"),
        ("C2H5", "C3H8"),
        ("CH2CH2OH", "C3H8O"),
        ("MeO", "C2H6O"),
        ("NMe2", "C3H9N"),
        ("SO2Me", "C2H6O2S"),
        ("SO2CH3", "C2H6O2S"),
        ("CO2-", "C2H3O2 (-1)"),
        ("CH2CN", "C3H5N"),
        ("CD3", "C2H3D3"),
        ("Ala", "C4H9NO2"),
    ] {
        let d = on_methyl(label);
        let a = d.analyze();
        assert!(a.warnings.is_empty(), "{label}: {:?}", a.warnings);
        let f = a.formula().replace("[2H]", "D");
        assert_eq!(f, expected, "{label}");
    }
    // Isotope prefix: one 13C plus one natural C.
    let a = on_methyl("13CH3").analyze();
    assert_eq!(a.counts.get("C"), Some(&1));
    assert_eq!(a.counts.get("[13C]"), Some(&1));
    assert_eq!(a.counts.get("H"), Some(&6));
    // A bare OAc group: C2H3O2.
    let mut d = Doc::default();
    d.add(V::ZERO, "C");
    d.set_label(0, "OAc");
    assert_eq!(formula(&d), "C2H3O2");
    // Ac on an O reads as acetate ester.
    let mut d = Doc::default();
    let o = d.add(V::ZERO, "O");
    let c = d.add(V::new(L, 0.), "C");
    d.link(o, c, 1);
    d.set_label(c, "Ac");
    assert_eq!(formula(&d), "C2H4O2");
    // Unparsable text renders as text and analysis warns.
    let d = on_methyl("Qz9");
    let a = d.analyze();
    assert!(a.warnings.iter().any(|w| w.0 == 1 && w.1.contains("Unrecognized")));
    assert!(warning(&d, 1).is_some());
    assert!(texts(&d.base_marks(false)).iter().any(|t| t.0.contains("Qz")));
}

#[test]
fn simple_labels_keep_automatic_hydrogens() {
    // O on a terminal carbon shows OH; on the end of a C=C it stays O.
    let mut d = Doc::default();
    let a = d.add(V::ZERO, "C");
    let b = d.add(V::new(L, 0.), "C");
    let c = d.add(V::new(2. * L, 0.), "C");
    d.link(a, b, 1);
    d.link(b, c, 2);
    d.set_label(a, "O");
    d.set_label(c, "O");
    let v = d.valences();
    assert_eq!(d.hydrogens(a, v[a]), 1);
    assert_eq!(d.hydrogens(c, v[c]), 0);
    // Typed OH and NH2 become the element with automatic hydrogens.
    let d = on_methyl("OH");
    assert_eq!((d.atoms[1].e.as_str(), d.atoms[1].fixed_h), ("O", None));
    let d = on_methyl("NH3+");
    assert_eq!((d.atoms[1].e.as_str(), d.atoms[1].q), ("N", 1));
    let d = on_methyl("13CH3");
    assert_eq!((d.atoms[1].e.as_str(), d.atoms[1].isotope), ("C", 13));
    let d = on_methyl("D");
    assert_eq!((d.atoms[1].e.as_str(), d.atoms[1].isotope), ("H", 2));
    // With "Automatically Rectify Hydrogens" on (the default) a typed
    // hydrogen count is rectified to the valence, as in ChemDraw; the
    // literal count is kept only with the preference off (tests_wpb).
    let d = on_methyl("NH");
    assert_eq!(d.atoms[1].fixed_h, None);
    // Empty label reverts to C.
    let mut d = on_methyl("OMe");
    d.set_label(1, "  ");
    assert_eq!(d.atoms[1].e, "C");
    // relabel accepts any label text.
    let mut a = d.atoms[1].clone();
    a.relabel("CH2OH");
    assert_eq!(a.e, "CH2OH");
}

#[test]
fn label_reversal_and_clipping() {
    // OH to the left of a carbon renders HO, the bond ends at the O glyph.
    let mut d = Doc::default();
    let o = d.add(V::ZERO, "C");
    let c = d.add(V::new(L, 0.), "C");
    d.link(o, c, 1);
    d.set_label(o, "OH");
    let marks = d.base_marks(false);
    let t = texts(&marks);
    let x = |s: &str| t.iter().find(|x| x.0 == s).unwrap().1.x;
    assert!(x("H") < x("O"));
    assert!((x("O") - 0.).abs() < 0.01);
    let start = marks
        .iter()
        .find_map(|m| match m {
            Mark::Line(a, b) => Some(a.x.min(b.x)),
            _ => None,
        })
        .unwrap();
    assert!(start > 4. && start < 14., "{start}");
    // CO2H on the left reads HO2C with the C still on the atom.
    let mut d = Doc::default();
    let l = d.add(V::ZERO, "C");
    let c = d.add(V::new(L, 0.), "C");
    d.link(l, c, 1);
    d.set_label(l, "CO2H");
    let t = texts(&d.base_marks(false));
    let x = |s: &str| t.iter().find(|x| x.0 == s).unwrap().1.x;
    assert!(x("H") < x("O") && x("O") < x("C"), "{t:?}");
    assert!(x("C").abs() < 0.01);
    assert!(t.iter().any(|x| x.0 == "2"));
    // The same label on the right reads CO2H.
    let mut d = Doc::default();
    let c = d.add(V::ZERO, "C");
    let r = d.add(V::new(L, 0.), "C");
    d.link(c, r, 1);
    d.set_label(r, "CO2H");
    let t = texts(&d.base_marks(false));
    let x = |s: &str| t.iter().find(|x| x.0 == s).unwrap().1.x;
    assert!(x("C") < x("O") && x("O") < x("H"));
    assert!((x("C") - L).abs() < 0.01);
    // Bond ends at the attachment glyph, not at the far end of the label.
    let line = d
        .base_marks(false)
        .into_iter()
        .find_map(|m| match m {
            Mark::Line(a, b) => Some(a.x.max(b.x)),
            _ => None,
        })
        .unwrap();
    assert!(line < L - 4. && line > L - 14., "{line}");
    // NHMe to the left reads MeHN.
    let mut d = Doc::default();
    let l = d.add(V::ZERO, "C");
    let c = d.add(V::new(L, 0.), "C");
    d.link(l, c, 1);
    d.set_label(l, "NHMe");
    let t = texts(&d.base_marks(false));
    let x = |s: &str| t.iter().find(|x| x.0 == s).unwrap().1.x;
    assert!(x("Me") < x("H") && x("H") < x("N"));
    // A typed reversed label attached at its last token stays put on the right.
    let mut d = Doc::default();
    let l = d.add(V::ZERO, "C");
    let c = d.add(V::new(L, 0.), "C");
    d.link(l, c, 1);
    d.set_label(l, "HO2C");
    let t = texts(&d.base_marks(false));
    let x = |s: &str| t.iter().find(|x| x.0 == s).unwrap().1.x;
    assert!(x("C").abs() < 0.01 && x("H") < x("C"));
}

#[test]
fn sprouting_from_multi_token_labels() {
    let d = on_methyl("CO2Me");
    let end = sprout(&d, 1).unwrap();
    assert!((end - V::new(2. * L, 0.)).length() < 0.01, "{end:?}");
    assert!(sprout(&d, 0).is_none());
}

#[test]
fn expand_and_contract() {
    let mut d = on_methyl("CO2Me");
    let before = formula(&d);
    d.expand_label(1).unwrap();
    assert_eq!(d.atoms.len(), 5);
    let heavy = (1..5).filter(|&i| d.atoms[i].e != "H").count();
    assert_eq!(heavy, 4);
    assert_eq!(formula(&d), before);
    assert!(d.analyze().warnings.is_empty());
    // New atoms sit at the bond length, away from the parent.
    let root = d.atoms[1].p;
    for b in &d.bonds {
        let len = (d.atoms[b.0].p - d.atoms[b.1].p).length();
        assert!((len - L).abs() < 1., "{len}");
    }
    assert!(d.atoms[2..].iter().all(|a| a.p.x > root.x - 1.));
    let i = d.contract(&[1, 2, 3, 4], "CO2Me").unwrap();
    assert_eq!(d.atoms.len(), 2);
    assert_eq!(d.atoms[i].e, "CO2Me");
    assert_eq!(formula(&d), before);
    // More than one external bond is refused.
    let mut d = Doc::default();
    for k in 0..3 {
        d.add(V::new(k as f32 * L, 0.), "C");
    }
    d.link(0, 1, 1);
    d.link(1, 2, 1);
    assert!(d.contract(&[1], "X").is_err());
    // Expanding a formula label and a ring nickname.
    for label in ["CH2OH", "Ph", "NHBoc", "CO2-"] {
        let mut d = on_methyl(label);
        let f = formula(&d);
        d.expand_label(1).unwrap();
        assert_eq!(formula(&d), f, "{label}");
        assert!(!has_custom(&d));
    }
    // Two-bond residue: the second bond moves to the C terminus.
    let mut d = Doc::default();
    let a = d.add(V::ZERO, "C");
    let b = d.add(V::new(L, 0.), "C");
    let c = d.add(V::new(2. * L, 0.), "C");
    d.link(a, b, 1);
    d.link(b, c, 1);
    d.set_label(b, "Gly");
    assert_eq!(formula(&d), "C4H9NO");
    d.expand_label(b).unwrap();
    assert_eq!(formula(&d), "C4H9NO");
}

#[test]
fn every_builtin_nickname_builds() {
    for (name, smiles) in crate::nicknames::BUILTIN.iter() {
        if !smiles.contains('*') {
            // Whole molecules (S8) expand only on an atom without bonds (R7-4).
            assert!(crate::nickname_whole::whole(name).is_some(), "{name}");
            assert!(parse_ctx(name, 0, 1).expansion.is_some(), "{name}");
            continue;
        }
        let f = fragment(name).unwrap_or_else(|| panic!("{name} {smiles}"));
        let d = frag_doc(&f, false).0;
        let a = d.analyze();
        // Xaa, Asx and Glx hold a generic atom, which analysis flags as a query.
        let generic = smiles.contains("[R]") || smiles.contains("[N,O]");
        assert!(
            generic || a.warnings.iter().all(|w| w.0 == 0),
            "{name}: {:?}",
            a.warnings
        );
        let p = parse_ctx(name, 1, 1);
        assert!(p.expansion.is_some(), "{name}");
    }
    let names = crate::nicknames::names();
    for n in ["Me", "Et", "Ac", "Ph", "CF3", "NO2", "OMe", "CO2Me", "MgBr", "N3", "Cbz", "Fmoc", "Boc"] {
        assert!(names.iter().any(|x| x == n), "{n}");
    }
}

#[test]
fn bond_files_keep_labels() {
    let mut d = on_methyl("CO2Me");
    d.atoms[0].show_c = Some(true);
    let text = serde_json::to_string(&d).unwrap();
    let back = Doc::parse(&text, "bond").unwrap();
    assert_eq!(back.atoms[1].e, "CO2Me");
    assert_eq!(back.atoms[0].show_c, Some(true));
    // Exchange formats see expanded atoms instead of panicking.
    assert!(d.cdxml().contains("Element=\"8\""));
    assert!(d.to_cdx().is_ok());
    assert_eq!(Doc::from_smiles(&d.smiles().unwrap()).unwrap().summary().0, "C3H6O2");
    assert!(d.svg(true).contains("Me"));
    // Old projects still load.
    for f in [
        include_str!("../../examples/arrows.bond"),
        include_str!("../../examples/captions.bond"),
        include_str!("../../examples/numbered.bond"),
    ] {
        Doc::parse(f, "bond").unwrap();
    }
}

#[test]
fn carbon_label_per_atom() {
    let mut d = Doc::default();
    let a = d.add(V::ZERO, "C");
    let b = d.add(V::new(L, 0.), "C");
    d.link(a, b, 1);
    assert!(texts(&d.base_marks(false)).is_empty());
    d.atoms[a].show_c = Some(true);
    let t = texts(&d.base_marks(false));
    assert!(t.iter().any(|x| x.0 == "C" && x.1 == V::ZERO));
    assert!(!t.iter().any(|x| x.1 == V::new(L, 0.)));
}

#[test]
fn nickname_chooser_and_multi_apply() {
    let names = crate::nicknames::names();
    let k = jump(&names, "b").unwrap();
    assert!(names[k].to_lowercase().starts_with('b'));
    let k = jump(&names, "Fm").unwrap();
    assert_eq!(names[k], "Fmoc");
    let mut ed = Editor::default();
    let mut d = Doc::default();
    for k in 0..3 {
        d.add(V::new(k as f32 * L, 0.), "C");
    }
    d.link(0, 1, 1);
    d.link(1, 2, 1);
    ed.doc = d;
    ed.selection.atoms = vec![0, 2];
    ed.choose_nickname(false);
    assert_eq!(ed.labels.chooser.as_ref().unwrap().targets, vec![0, 2]);
    ed.apply_label(&[0, 2], "Ph");
    assert_eq!(ed.undo.len(), 1);
    assert_eq!(ed.doc.summary().0, "C13H12");
    ed.history(true);
    assert_eq!(ed.doc.atoms[0].e, "C");
    // Expand Label on the whole drawing.
    ed.apply_label(&[0], "OMe");
    ed.selection = Default::default();
    ed.expand_labels();
    assert!(!has_custom(&ed.doc));
}

#[test]
fn define_nickname() {
    let dir = std::env::temp_dir().join(format!("bondpaper-nick-{}", std::process::id()));
    let path = dir.join("nicknames.json");
    let mut ed = Editor::default();
    let mut d = Doc::default();
    let s = d.add(V::ZERO, "*");
    let c = d.add(V::new(L, 0.), "C");
    let o = d.add(V::new(2. * L, 0.), "O");
    d.link(s, c, 1);
    d.link(c, o, 1);
    ed.doc = d;
    ed.selection.atoms = vec![1, 2];
    assert!(ed.define_nickname(&path, "Hm", false).is_err(), "needs a star");
    ed.selection.atoms = vec![0, 1, 2];
    let warn = ed.define_nickname(&path, "Co", false).unwrap();
    assert!(warn.unwrap().contains("element"));
    assert_eq!(ed.define_nickname(&path, "Hmx", false), Ok(None));
    let saved = crate::nicknames::load(&path).unwrap();
    assert!(saved.nicknames.contains_key("Hmx"));
    assert_eq!(parse("Hmx").kind, LabelKind::Nickname);
    assert_eq!(on_methyl("Hmx").summary().0, "C2H6O");
    let _ = std::fs::remove_dir_all(dir);
}

struct Harness {
    ctx: Context,
    app: Editor,
    time: f64,
}
impl Harness {
    fn new() -> Self {
        let mut h = Self {
            ctx: Context::default(),
            app: Editor::default(),
            time: 0.,
        };
        h.frame(vec![]);
        h
    }
    fn frame(&mut self, events: Vec<Event>) {
        self.time += 1. / 60.;
        let app = &mut self.app;
        let _ = self.ctx.run(
            RawInput {
                screen_rect: Some(Rect::from_min_size(Pos2::ZERO, vec2(800., 600.))),
                events,
                time: Some(self.time),
                ..Default::default()
            },
            |ctx| {
                CentralPanel::default().show(ctx, |ui| app.canvas(ui));
            },
        );
    }
    fn button(&mut self, pos: Pos2, pressed: bool) {
        self.frame(vec![
            Event::PointerMoved(pos),
            Event::PointerButton {
                pos,
                button: PointerButton::Primary,
                pressed,
                modifiers: Modifiers::NONE,
            },
        ])
    }
    fn click(&mut self, pos: Pos2) {
        self.button(pos, true);
        self.button(pos, false);
    }
    fn wait(&mut self) {
        self.time += 2.;
        self.frame(vec![]);
    }
    fn key(&mut self, key: Key) {
        for pressed in [true, false] {
            self.frame(vec![Event::Key {
                key,
                physical_key: None,
                pressed,
                repeat: false,
                modifiers: Modifiers::NONE,
            }])
        }
    }
    fn bond(&mut self, a: Pos2, b: Pos2) {
        self.button(a, true);
        self.button(b, false);
        self.wait();
    }
}

#[test]
fn inline_editor_frames() {
    let mut h = Harness::new();
    let a = pos2(300., 250.);
    let b = pos2(350., 250.);
    h.bond(a, b);
    assert_eq!((h.app.doc.atoms.len(), h.app.undo.len()), (2, 1));
    // Double-click opens the label editor without leaving extra bonds.
    h.click(a);
    h.click(a);
    assert!(h.app.labels.edit.is_some(), "editor should open");
    assert_eq!(h.app.doc.bonds.len(), 1);
    assert_eq!(h.app.undo.len(), 1);
    h.frame(vec![Event::Text("OMe".into())]);
    assert_eq!(h.app.labels.edit.as_ref().unwrap().text, "OMe");
    h.key(Key::Escape);
    assert!(h.app.labels.edit.is_none());
    assert_eq!(h.app.doc.atoms[0].e, "OMe");
    assert_eq!(h.app.undo.len(), 2, "one undo entry for the label");
    assert_eq!(h.app.doc.bonds.len(), 1);
    // Enter over the other atom opens the editor; Enter commits; empty reverts.
    h.wait();
    h.frame(vec![Event::PointerMoved(b)]);
    h.key(Key::Enter);
    assert_eq!(h.app.labels.edit.as_ref().map(|e| e.atom), Some(1));
    h.frame(vec![Event::Text("Boc".into())]);
    h.key(Key::Enter);
    assert_eq!(h.app.doc.atoms[1].e, "Boc");
    assert_eq!(h.app.labels.last, "Boc");
}

#[test]
fn repeat_label_clicks() {
    let mut h = Harness::new();
    let a = pos2(300., 250.);
    h.bond(a, pos2(350., 250.));
    h.bond(pos2(350., 250.), pos2(390., 274.));
    h.app.apply_label(&[0], "Boc");
    let undo = h.app.undo.len();
    // Triple-click with the bond tool repeats the last label.
    assert_eq!(h.app.doc.atoms.len(), 3);
    let o = a - h.app.doc.atoms[0].p;
    let (b, c) = (o + h.app.doc.atoms[1].p, o + h.app.doc.atoms[2].p);
    h.wait();
    h.click(c);
    h.click(c);
    h.click(c);
    assert!(h.app.labels.edit.is_none());
    assert_eq!(h.app.doc.atoms[2].e, "Boc");
    assert_eq!(h.app.doc.bonds.len(), 2);
    assert_eq!(h.app.undo.len(), undo + 1);
    // Text tool: click opens the editor, double-click repeats the label.
    h.wait();
    h.app.labels.last = "OMe".into();
    h.app.tool = Tool::Text;
    h.click(b);
    assert_eq!(h.app.labels.edit.as_ref().map(|e| e.atom), Some(1));
    h.click(b);
    assert!(h.app.labels.edit.is_none());
    assert_eq!(h.app.doc.atoms[1].e, "OMe");
    assert!(h.app.doc.notes.is_empty());
}

#[test]
fn subscript_and_superscript_keys() {
    assert_eq!(normalize("CH₂OH"), "CH2OH");
    assert_eq!(normalize("NH₃⁺"), "NH3+");
    assert!(parse("CO₂Me").expansion.is_some());
    let mut h = Harness::new();
    let a = pos2(300., 250.);
    h.bond(a, pos2(350., 250.));
    h.app.open_label_editor(0);
    h.frame(vec![]);
    h.frame(vec![Event::Text("CH".into())]);
    h.key(Key::F9);
    h.frame(vec![Event::Text("2".into())]);
    h.key(Key::F9);
    h.frame(vec![Event::Text("OH".into())]);
    assert_eq!(h.app.labels.edit.as_ref().unwrap().text, "CH₂OH");
    h.key(Key::Escape);
    assert_eq!(h.app.doc.atoms[0].e, "CH2OH");
    assert_eq!(h.app.doc.summary().0, "C2H6O");
}

/// Integration of WP3 label sprouting with WP1's bond-tool click rules: a
/// click on a multi-token label adds one bond along the label's free axis.
#[test]
fn bond_tool_click_on_label_sprouts_axis_aligned() {
    let e = crate::editor::Editor {
        doc: on_methyl("CO2Me"),
        ..Default::default()
    };
    let at = e.doc.atoms[1].p;
    let (d, _) = e.gesture(crate::editor::Tool::Draw(1), at, at, false);
    assert_eq!(d.bonds.len(), 2);
    let v = d.atoms[2].p - at;
    assert!(v.x.abs() < 1e-3 || v.y.abs() < 1e-3, "{v:?}");
    assert!((v.length() - d.bond_length()).abs() < 1e-3);
}

#[test]
fn expansion_uses_the_document_bond_length() {
    let mut d = Doc::default();
    d.style.bond_length = 30.;
    let c = d.add(V::new(0., 0.), "C");
    let x = d.add(V::new(30., 0.), "C");
    d.link(c, x, 1);
    d.set_label(x, "CO2Me");
    d.expand_label(x).unwrap();
    assert_eq!(d.atoms.len(), 5);
    for b in &d.bonds[1..] {
        let len = (d.atoms[b.0].p - d.atoms[b.1].p).length();
        assert!((len - 30.).abs() < 1., "{len}");
    }
}

#[test]
fn label_preferences_alignment_and_rectify() {
    let left_co2h = || {
        let mut d = Doc::default();
        let l = d.add(V::ZERO, "C");
        let c = d.add(V::new(L, 0.), "C");
        d.link(l, c, 1);
        d.set_label(l, "CO2H");
        d
    };
    let order = |d: &Doc| {
        let t = texts(&d.base_marks(false));
        let x = |s: &str| t.iter().find(|x| x.0 == s).unwrap().1.x;
        x("C") < x("O") && x("O") < x("H")
    };
    // Automatic label alignment off: no reversal to HO2C.
    crate::prefs::LABEL_OPTIONS.with(|c| c.set(Some((false, true))));
    let as_typed = order(&left_co2h());
    // Rectify hydrogens off: "O" on a terminal carbon stays O (no H).
    crate::prefs::LABEL_OPTIONS.with(|c| c.set(Some((true, false))));
    let mut d = on_methyl("O");
    let bare = formula(&d);
    crate::prefs::LABEL_OPTIONS.with(|c| c.set(None));
    assert!(as_typed);
    assert!(!order(&left_co2h()));
    assert_eq!(bare, "CH3O");
    d.set_label(1, "O");
    assert_eq!(formula(&d), "CH4O");
}
