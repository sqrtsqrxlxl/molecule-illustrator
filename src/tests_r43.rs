//! R4-3: warning categories, Object Settings, Property Labels and the
//! preference tabs, each checked through its consumer.
use crate::{
    editor::{Editor, Tool},
    model::*,
    objsettings::{self, ObjStyle, Patch, Source},
    prefs::{self, Prefs},
    warnings::{check, Spot},
};
use eframe::egui::{vec2, Context};
use std::collections::BTreeMap;

fn off(key: &str) -> Prefs {
    Prefs {
        warnings: BTreeMap::from([(key.to_string(), false)]),
        ..Default::default()
    }
}
fn of_key<'a>(list: &'a [crate::warnings::Warning], key: &str) -> Vec<&'a crate::warnings::Warning> {
    list.iter().filter(|w| w.key == key).collect()
}

// ---------------------------------------------------------------- warnings

fn hbond_doc(to: &str) -> Doc {
    let mut d = Doc::default();
    let o = d.add(vec2(0., 0.), "O");
    let h = d.add(vec2(48., 0.), "H");
    d.link(o, h, 1);
    let x = d.add(vec2(110., 0.), to);
    d.link(h, x, 17);
    d
}

#[test]
fn hydrogen_bond_warning() {
    let d = hbond_doc("C");
    let list = check(&d);
    assert_eq!(list.len(), 1, "{list:?}");
    assert_eq!((list[0].key, list[0].spot), ("hbond", Spot::Bond(1)));
    assert!(list[0].text.contains("acceptor"));
    // From H to O is fine; a bond starting at O is not.
    assert!(check(&hbond_doc("O")).is_empty());
    let mut rev = hbond_doc("N");
    rev.bonds[1] = Bond(2, 1, 17);
    assert_eq!(of_key(&check(&rev), "hbond").len(), 1);
    prefs::with_test(off("hbond"), || assert!(check(&d).is_empty()));
}

#[test]
fn linear_geometry_warning() {
    // C0–C1≡C2–C3 with C1 straight and C2 bent by about 30°.
    let mut d = Doc::default();
    let c1 = vec2(48., 0.);
    let c2 = vec2(90., 24.);
    let along = (c2 - c1).normalized();
    let a0 = d.add(c1 - along * 48., "C");
    let a1 = d.add(c1, "C");
    let a2 = d.add(c2, "C");
    let a3 = d.add(c2 + vec2(48., 0.), "C");
    d.link(a0, a1, 1);
    d.link(a1, a2, 3);
    d.link(a2, a3, 1);
    let list = check(&d);
    assert_eq!(list.len(), 1, "{list:?}");
    assert_eq!((list[0].key, list[0].spot), ("linear", Spot::Atom(a2)));
    assert!(list[0].text.contains("triple"));
    // Straightened, the warning goes; allene centres are checked too.
    let mut straight = d.clone();
    straight.atoms[a3].p = c2 + along * 48.;
    assert!(check(&straight).is_empty(), "{:?}", check(&straight));
    let mut allene = Doc::default();
    let x = allene.add(vec2(0., 0.), "C");
    let y = allene.add(vec2(48., 0.), "C");
    let z = allene.add(vec2(80., 36.), "C");
    allene.link(x, y, 2);
    allene.link(y, z, 2);
    assert_eq!(of_key(&check(&allene), "linear").len(), 1);
    prefs::with_test(off("linear"), || assert!(check(&d).is_empty()));
}

#[test]
fn unbalanced_parentheses_warning() {
    let mut d = Doc::default();
    let mut c = crate::captions::Caption::plain(vec2(0., 0.), "Ca(OH2".into());
    c.2.interpret = true;
    d.notes.push(c);
    let list = check(&d);
    assert_eq!(list.len(), 1, "{list:?}");
    assert_eq!((list[0].key, list[0].spot), ("parens", Spot::Caption(0)));
    // Without Interpret Chemically a caption is plain text.
    d.notes[0].2.interpret = false;
    assert!(check(&d).is_empty());
    d.notes[0].2.interpret = true;
    prefs::with_test(off("parens"), || assert!(check(&d).is_empty()));
    // An atom label: the parenthesis warning replaces "unrecognized label".
    let mut m = Doc::from_smiles("CC").unwrap();
    m.atoms[1].e = "CH(CH3".into();
    let list = check(&m);
    assert_eq!(of_key(&list, "parens").len(), 1, "{list:?}");
    assert!(of_key(&list, "label").is_empty(), "{list:?}");
    // Explain and Check Structure reach the caption.
    let mut e = Editor {
        doc: d,
        ..Default::default()
    };
    assert!(e.explain(Spot::Caption(0)).unwrap().contains("parentheses"));
    assert_eq!(e.check_structure(), 1);
    assert_eq!(e.selection.notes, vec![0]);
}

#[test]
fn invalid_isotope_warning() {
    let mut d = Doc::from_smiles("C").unwrap();
    d.atoms[0].isotope = 99;
    let list = check(&d);
    assert_eq!(list.len(), 1, "{list:?}");
    assert_eq!((list[0].key, list[0].spot), ("isotope", Spot::Atom(0)));
    assert!(list[0].text.contains("99C"));
    d.atoms[0].isotope = 13;
    assert!(check(&d).is_empty());
    d.atoms[0].isotope = 99;
    prefs::with_test(off("isotope"), || assert!(check(&d).is_empty()));
    // Every new category has a Preferences ▸ Warnings switch.
    for k in ["hbond", "linear", "parens", "isotope"] {
        assert!(prefs::WARNINGS.iter().any(|w| w.0 == k), "{k}");
    }
}

// ---------------------------------------------------------- object settings

/// Two separate ethanes; the first molecule is atoms 0, 1.
fn two_ethanes() -> Editor {
    let mut e = Editor::default();
    for x in [0., 300.] {
        let a = e.doc.add(vec2(x, 0.), "C");
        let b = e.doc.add(vec2(x + 48., 0.), "C");
        e.doc.link(a, b, 1);
    }
    e
}

#[test]
fn line_width_override_reaches_cdxml_of_one_molecule_only() {
    let mut e = two_ethanes();
    e.selection.atoms = vec![0, 1];
    let mut v = objsettings::values(&e.doc, &e.selection);
    e.open_object_settings();
    assert!(e.object_settings_open());
    v.style.stroke = 2.;
    e.object_settings_ok(&v);
    assert!(e.object_prompt_open());
    e.answer_object_prompt(Some(false));
    assert_eq!(e.doc.meta(0).obj_style.and_then(|o| o.stroke), Some(2.));
    assert!(e.doc.meta(1).obj_style.is_none());
    assert_eq!(e.doc.style.stroke, 1.8, "No: the document keeps its value");
    let xml = e.doc.cdxml();
    let bonds: Vec<&str> = xml.split("<b ").skip(1).collect();
    assert_eq!(bonds.len(), 2);
    assert!(bonds[0].contains(r#"LineWidth="2""#), "{xml}");
    assert!(!bonds[1].contains("LineWidth"), "{xml}");
    assert!(xml.contains(r#"<CDXML BondLength="48" LineWidth="1.8""#));
    // Round trip and rendering.
    let back = Doc::parse(&xml, "cdxml").unwrap();
    assert_eq!(back.meta(0).obj_style.and_then(|o| o.stroke), Some(2.));
    assert!(back.meta(1).obj_style.is_none());
    let svg = e.doc.svg(false);
    assert!(svg.contains(r#"stroke-width="2""#), "{svg}");
    assert!(svg.contains(r#"stroke-width="1.8""#));
    // Undo removes it in one step.
    assert_eq!(e.menu_text(crate::commands::Cmd::Undo), "Undo Object Settings");
    e.history(true);
    assert!(e.doc.meta(0).obj_style.is_none());
}

#[test]
fn yes_makes_settings_the_default_and_keeps_other_objects() {
    let mut e = two_ethanes();
    e.selection.atoms = vec![0, 1];
    let p = Patch {
        draw: ObjStyle {
            stroke: Some(2.5),
            ..Default::default()
        },
        label_size: Some(12.),
        ..Default::default()
    };
    e.object_settings(&p, true);
    assert_eq!(e.doc.style.stroke, 2.5);
    assert_eq!(e.doc.style.label, 12.);
    // The other molecule keeps the old document values.
    assert_eq!(objsettings::bond_style(&e.doc, 1).stroke, 1.8);
    assert_eq!(objsettings::bond_style(&e.doc, 0).stroke, 2.5);
    assert_eq!(e.doc.atoms[2].label_fmt.size, Some(18.));
    assert_eq!(e.doc.atoms[0].label_fmt.size, Some(12.));
    // A new bond follows the new document setting.
    let n = e.doc.add(vec2(600., 0.), "C");
    let m = e.doc.add(vec2(648., 0.), "C");
    e.doc.link(n, m, 1);
    assert_eq!(objsettings::bond_style(&e.doc, 2).stroke, 2.5);
}

#[test]
fn fixed_length_rescales_and_sets_new_bond_length() {
    let mut e = two_ethanes();
    e.selection.atoms = vec![0, 1];
    let p = Patch {
        draw: ObjStyle {
            bond_length: Some(72.),
            margin_width: Some(6.),
            ..Default::default()
        },
        ..Default::default()
    };
    e.object_settings(&p, false);
    assert!(((e.doc.atoms[1].p - e.doc.atoms[0].p).length() - 72.).abs() < 1e-3);
    assert!(((e.doc.atoms[3].p - e.doc.atoms[2].p).length() - 48.).abs() < 1e-3);
    assert_eq!(objsettings::length_at(&e.doc, e.doc.atoms[0].p), 72.);
    assert_eq!(objsettings::length_at(&e.doc, e.doc.atoms[2].p), 48.);
    // A bond dragged from the atom uses its fixed length.
    let a = e.doc.atoms[0].p;
    let end = e.bond_end(&e.doc, a, a + vec2(10., 0.), false);
    assert!(((end - a).length() - 72.).abs() < 1e-3);
    // The label margin of that atom is its own.
    assert_eq!(objsettings::atom_style(&e.doc, 0).margin_width, 6.);
    let xml = e.doc.cdxml();
    assert!(xml.contains(r#"BondLength="72" MarginWidth="6""#), "{xml}");
    // Apply Object Settings from ▸ Current Document undoes the override.
    let ctx = Context::default();
    e.act(
        crate::menus::Act::ApplyObjectSettings(crate::menus::Pick::Selection, Source::Document),
        &ctx,
    );
    assert!(e.object_prompt_open());
    e.answer_object_prompt(Some(false));
    assert!(e.doc.atoms[0].obj_style.is_none());
    assert!(((e.doc.atoms[1].p - e.doc.atoms[0].p).length() - 48.).abs() < 1e-3);
}

#[test]
fn text_and_colour_settings_and_style_sheet_source() {
    let mut e = two_ethanes();
    e.doc.atoms[0].e = "O".into();
    e.doc.notes.push(crate::captions::Caption::plain(vec2(0., 80.), "Note".into()));
    e.selection.atoms = vec![0, 1];
    e.selection.notes = vec![0];
    let p = Patch {
        label_font: Some(Some("Times New Roman".into())),
        label_bold: Some(true),
        caption_size: Some(24.),
        caption_italic: Some(true),
        color: Some([200, 0, 0]),
        ..Default::default()
    };
    e.object_settings(&p, false);
    let a = &e.doc.atoms[0];
    assert_eq!(a.label_fmt.font.as_deref(), Some("Times New Roman"));
    assert_eq!(a.label_fmt.flags & 1, 1);
    assert_eq!(a.color, Some([200, 0, 0]));
    assert_eq!(e.doc.meta(0).color, Some([200, 0, 0]));
    assert!(e.doc.notes[0].faces().iter().all(|f| f.size == Some(24.) && f.flags & 2 != 0 && f.color == Some([200, 0, 0])));
    assert!(e.doc.atoms[2].color.is_none());
    // A style sheet printing bonds at 14.4 pt: lengths in this document's units.
    let mut sheet = crate::style::DrawingStyle {
        scale: 0.3,
        stroke: 2.,
        ..Default::default()
    };
    sheet.label = 33.;
    let p = objsettings::patch_from(&e.doc, &sheet, &Default::default());
    assert!((p.draw.bond_length.unwrap() - 48. * 0.3).abs() < 1e-3);
    assert!((p.draw.stroke.unwrap() - 0.6).abs() < 1e-3);
    assert!((p.label_size.unwrap() - 9.9).abs() < 1e-3);
}

#[test]
fn object_settings_menu_entries() {
    let ctx = Context::default();
    let mut e = two_ethanes();
    use crate::menus::{context_layout, flat_acts, menu_layout, submenu, Act, Pick};
    let object = menu_layout(&e, crate::commands::Menu::Object);
    let acts = flat_acts(&object);
    let entry = acts.iter().find(|a| a.1 == Act::ObjectSettings(Pick::Selection)).unwrap();
    assert!(!entry.2, "disabled without a selection");
    assert!(submenu(&object, "Apply Object Settings from").is_some());
    // Right-click on a bond: Object Settings for that bond only.
    let items = context_layout(&e, crate::context_menu::Target::Bond(1), vec2(0., 0.));
    let acts = flat_acts(&items);
    assert!(acts.iter().any(|a| a.1 == Act::ObjectSettings(Pick::Bond(1)) && a.2));
    e.act(Act::ObjectSettings(Pick::Bond(1)), &ctx);
    assert!(e.object_settings_open());
    assert_eq!(e.selection.bonds, vec![1]);
    // Caption menu: Explain This Warning panel and Object Settings.
    e.doc.notes.push(crate::captions::Caption::plain(vec2(0., 80.), "x".into()));
    let items = context_layout(&e, crate::context_menu::Target::Caption(0), vec2(0., 0.));
    assert!(items.contains(&crate::menus::Item::Panel(crate::menus::Panel::Warnings(Spot::Caption(0)))));
    assert!(flat_acts(&items).iter().any(|a| a.1 == Act::ObjectSettings(Pick::Caption(0))));
}

// ---------------------------------------------------------- property labels

#[test]
fn renamed_property_label_updates_linked_captions() {
    let mut e = Editor {
        doc: Doc::from_smiles("CCO").unwrap(),
        ..Default::default()
    };
    e.toggle_analysis(crate::linked::Prop::ExactMass);
    e.toggle_analysis(crate::linked::Prop::Formula);
    assert!(e.doc.notes[0].1.starts_with("Exact Mass: 46.04"), "{}", e.doc.notes[0].1);
    let mut d = e.doc.clone();
    d.doc_settings.property_labels.insert("Exact Mass".into(), "HRMS calc.".into());
    d.doc_settings.property_labels.insert("Chemical Formula".into(), "Formula".into());
    e.change(d);
    assert!(e.doc.notes[0].1.starts_with("HRMS calc.: 46.04"), "{}", e.doc.notes[0].1);
    // The renamed formula line keeps its subscripts.
    let f = &e.doc.notes[1];
    assert_eq!(f.1, "Formula: C2H6O");
    let sub: Vec<bool> = f.faces().iter().map(|x| x.flags & 32 != 0).collect();
    assert!(sub[10] && sub[12] && !sub[9], "{sub:?}");
    // The setting is stored with the document.
    let json = serde_json::to_string(&e.doc).unwrap();
    let back = Doc::parse(&json, "bond").unwrap();
    assert_eq!(crate::docsettings::property_label(&back, crate::linked::Prop::ExactMass), "HRMS calc.");
}

// ------------------------------------------------------------- preferences

fn with(f: impl FnOnce(&mut Prefs)) -> Prefs {
    let mut p = Prefs::default();
    f(&mut p);
    p
}

#[test]
fn name_options() {
    let d = Prefs::default();
    prefs::with_test(d.clone(), || assert_eq!(prefs::style_name("(R)-butan-2-ol"), "(R)-butan-2-ol"));
    let p = with(|p| p.iupac_numbering = false);
    prefs::with_test(p, || {
        for (iupac, old) in [
            ("butan-2-ol", "2-butanol"),
            ("but-2-ene", "2-butene"),
            ("2-methylbutan-2-ol", "2-methyl-2-butanol"),
            ("ethane-1,2-diol", "1,2-ethanediol"),
            ("pentane-2,4-dione", "2,4-pentanedione"),
            ("(2R)-butan-2-ol", "(2R)-2-butanol"),
            ("benzene", "benzene"),
            ("4-methylbenzenesulfonamide", "4-methylbenzenesulfonamide"),
        ] {
            assert_eq!(prefs::style_name(iupac), old, "{iupac}");
        }
    });
    let p = with(|p| p.stereo_parens = false);
    prefs::with_test(p, || {
        assert_eq!(prefs::style_name("(2R,3S)-butane-2,3-diol"), "2R,3S-butane-2,3-diol");
        assert_eq!(prefs::style_name("(E)-but-2-ene"), "E-but-2-ene");
        assert_eq!(prefs::style_name("2-(propan-2-yl)phenol"), "2-(propan-2-yl)phenol");
    });
    // The Name linked caption uses the option.
    let p = with(|p| p.iupac_numbering = false);
    prefs::with_test(p, || {
        let d = Doc::from_smiles("CC(O)CC").unwrap();
        let ids: Vec<usize> = (0..d.atoms.len()).collect();
        let t = crate::linked::text(crate::linked::Prop::Name, &d, &ids, 2);
        assert_eq!(t, "2-butanol");
    });
}

#[test]
fn display_preferences_change_their_consumers() {
    // Atom-map numbers.
    let mut d = Doc::from_smiles("CO").unwrap();
    d.atoms[0].map = 1;
    let has_map = |d: &Doc| d.svg(false).contains(":1<");
    assert!(has_map(&d));
    prefs::with_test(with(|p| p.show_atom_map = false), || assert!(!has_map(&d)));
    // Alternative-group attachment ranks.
    let mut d = Doc::from_smiles("CCC").unwrap();
    crate::symbols::attach(&mut d, 0, crate::symbols::SymKind::Diamond, None);
    let rank = |d: &Doc| crate::symbols::marks(d).iter().any(|m| matches!(m, crate::render::Mark::Text(_, t, ..) if t == "1"));
    assert!(rank(&d));
    prefs::with_test(with(|p| p.hide_alt_rank = true), || assert!(!rank(&d)));
    // Show Chiral instead of Abs.
    let mut d = Doc::from_smiles("CC(O)CC").unwrap();
    d.bonds[1].2 = 4;
    d.stereo_flags.push(crate::enhanced::StereoFlag {
        kind: crate::enhanced::FlagKind::Absolute,
        atom: 1,
        offset: vec2(30., 30.),
    });
    assert!(d.svg(false).contains(">Absolute<"));
    prefs::with_test(with(|p| p.show_chiral = true), || {
        let svg = d.svg(false);
        assert!(svg.contains(">Chiral<") && !svg.contains(">Absolute<"))
    });
    // 35 mm slide guides: 7 × 10.5 in at the document scale.
    let r = objsettings::slide_guides(&d);
    let (w, h) = (r.width().min(r.height()), r.width().max(r.height()));
    assert!((w - 504. / d.style.scale).abs() < 1e-2 && (h - 756. / d.style.scale).abs() < 1e-2);
}

#[test]
fn automatic_reaction_mapping_switch() {
    let text = std::fs::read_to_string(concat!(env!("CARGO_MANIFEST_DIR"), "/examples/mapped.smi")).unwrap();
    let mut d = Doc::parse(text.trim(), "smi").unwrap();
    for a in &mut d.atoms {
        a.map = 0
    }
    let [l, r] = crate::reaction_map::sides(&d, 0).unwrap();
    let c = *l.iter().find(|&&i| d.atoms[i].e == "C").unwrap();
    let c2 = *r.iter().find(|&&i| d.atoms[i].e == "C").unwrap();
    let mapped = |d: &Doc| d.atoms.iter().filter(|a| a.map != 0).count();
    let mut on = d.clone();
    crate::reaction_map::drag(&mut on, c, Some(c2)).unwrap();
    assert!(mapped(&on) > 2, "the remaining atoms are suggested");
    prefs::with_test(with(|p| p.auto_reaction_map = false), || {
        let mut manual = d.clone();
        crate::reaction_map::drag(&mut manual, c, Some(c2)).unwrap();
        assert_eq!(mapped(&manual), 2, "only the dragged pair");
    });
}

#[test]
fn stereo_flag_options() {
    let mut d = Doc::from_smiles("CC(O)CC").unwrap();
    d.bonds[1].2 = 4;
    assert!(d.bonds.iter().any(|b| matches!(b.2, 4 | 5)), "wedge expected");
    d.stereo_flags.push(crate::enhanced::StereoFlag {
        kind: crate::enhanced::FlagKind::Absolute,
        atom: 1,
        offset: vec2(30., 30.),
    });
    let mol = prefs::molfile(&d).unwrap();
    assert!(mol.lines().nth(3).unwrap().contains("V2000"));
    assert_eq!(mol.lines().nth(3).unwrap()[12..15].trim(), "1", "chiral flag");
    // Show flags when opening MDL files.
    assert_eq!(Doc::parse(&mol, "mol").unwrap().stereo_flags.len(), 1);
    prefs::with_test(with(|p| p.mdl_show_flags = false), || {
        assert!(Doc::parse(&mol, "mol").unwrap().stereo_flags.is_empty())
    });
    // Ignore the top-level chiral flag: V3000 without it.
    prefs::with_test(with(|p| p.ignore_chiral_flag = true), || {
        let v3 = prefs::molfile(&d).unwrap();
        assert!(v3.contains("V3000"), "{v3}");
        let counts = v3.lines().find(|l| l.contains("COUNTS")).unwrap();
        assert!(counts.trim_end().ends_with(" 0"), "{counts}");
    });
    // Leave out the default Abs collection.
    let mut g = d.clone();
    g.stereo_flags.clear();
    g.atoms[1].stereo_group = Some(crate::enhanced::StereoGroup::Abs);
    g.atoms[1].stereo_shown = None;
    assert!(crate::v3000::write(&g).unwrap().contains("STEABS"));
    prefs::with_test(with(|p| p.mdl_suppress_abs = true), || {
        assert!(!crate::v3000::write(&g).unwrap().contains("STEABS"))
    });
}

#[test]
fn open_save_and_directory_preferences() {
    // Open dialog filter.
    assert_eq!(prefs::open_filters().len(), 1);
    prefs::with_test(with(|p| p.open_filter = "cdxml".into()), || {
        let f = prefs::open_filters();
        assert_eq!(f[0].1, vec!["cdxml"]);
        assert_eq!(f.len(), 2);
    });
    // Save format of a new document (automatic since R6-3: CDXML when it
    // holds the drawing, an empty one included since R6-1); a project stays .bond.
    let mut e = Editor::default();
    assert_eq!(prefs::save_ext(&e), "cdxml");
    prefs::with_test(with(|p| p.save_format = "cdxml".into()), || {
        assert_eq!(prefs::save_ext(&e), "cdxml");
        e.path = Some("x.bond".into());
        assert_eq!(prefs::save_ext(&e), "bond");
    });
    // Prompt for Comment opens the comment dialog instead of saving.
    let mut e = Editor::default();
    e.doc.comment = "first".into();
    prefs::with_test(with(|p| p.prompt_comment = true), || e.save_document(false));
    assert_eq!(e.objset.comment, Some(("first".into(), false)));
    // The comment travels in CDXML and .bond.
    let mut d = Doc::from_smiles("CO").unwrap();
    d.comment = "Batch 7 & \"dry\"".into();
    let back = Doc::parse(&d.cdxml(), "cdxml").unwrap();
    assert_eq!(back.comment, d.comment);
    let back = Doc::parse(&serde_json::to_string(&d).unwrap(), "bond").unwrap();
    assert_eq!(back.comment, d.comment);
    // Directories.
    let dir = std::env::temp_dir().join(format!("bondpaper-r43-{}", std::process::id()));
    std::fs::create_dir_all(&dir).unwrap();
    prefs::with_test(
        with(|p| {
            p.items_dir = Some(dir.clone());
            p.recovery_dir = Some(dir.join("rec"));
            p.documents_dir = Some(dir.clone());
        }),
        || {
            assert_eq!(crate::catalog::location().unwrap(), dir.join("templates.bondlib"));
            assert_eq!(crate::nicknames::user_file(), dir.join("nicknames.json"));
            assert_eq!(crate::stylesheets::dir().unwrap(), dir.join("styles"));
            assert_eq!(prefs::recovery_dir().unwrap(), dir.join("rec"));
            assert_eq!(prefs::documents_dir(), Some(dir.clone()));
        },
    );
    assert_ne!(crate::catalog::location().ok(), Some(dir.join("templates.bondlib")));
    let _ = std::fs::remove_dir_all(&dir);
}

#[test]
fn chemnmr_preferences() {
    let d = Doc::from_smiles("CCO").unwrap();
    let s = crate::nmr::predict_all(&d);
    assert!(crate::nmr::report_with_prefs(&s.proton, false).starts_with("1H NMR (300 MHz, CDCl3, predicted): δ"));
    prefs::with_test(
        with(|p| {
            p.nmr_mhz = 400;
            p.nmr_solvent = "DMSO-d6".into()
        }),
        || {
            assert!(crate::nmr::report_with_prefs(&s.proton, false).starts_with("1H NMR (400 MHz, DMSO-d6, predicted)"));
            assert!(crate::nmr::report_with_prefs(&s.carbon, true).starts_with("13C NMR (101 MHz, DMSO-d6, predicted)"));
        },
    );
}

#[test]
fn old_files_and_preferences_still_load() {
    // A prefs.json from before round 4 keeps the new defaults.
    let p: Prefs = serde_json::from_str(r#"{"undo_depth": 9}"#).unwrap();
    assert!(p.iupac_numbering && p.auto_reaction_map && p.show_atom_map && p.mdl_show_flags);
    // Without the key, new documents save automatically (CDXML when it
    // keeps everything, R6-3).
    assert_eq!((p.nmr_mhz, p.save_format.as_str()), (300, "auto"));
    // Example documents load without object styles.
    for f in ["examples/steps.bond", "examples/captions.bond"] {
        let text = std::fs::read_to_string(concat!(env!("CARGO_MANIFEST_DIR"), "/").to_string() + f).unwrap();
        let d = Doc::parse(&text, "bond").unwrap();
        assert!(d.atoms.iter().all(|a| a.obj_style.is_none()) && d.comment.is_empty());
        assert!(!serde_json::to_string(&d).unwrap().contains("obj_style"));
    }
    let _ = Tool::Select;
}
