use super::*;
use model::{Bond, L};
fn benzene() -> Doc {
    let mut d = Doc::default();
    d.ring(Vec2::ZERO, 6, true);
    d
}
#[test]
fn aromatic_formula() {
    let d = benzene();
    assert_eq!(d.summary(), ("C6H6".into(), "78.114 g/mol".into()));
    assert_eq!(d.component(3).len(), 6);
}
#[test]
fn fused_aromatic() {
    for i in 0..6 {
        let mut d = benzene();
        let Bond(a, b, _) = d.bonds[i];
        let midpoint = (d.atoms[a].p + d.atoms[b].p) * 0.5;
        d.ring(midpoint * 1.08, 6, true);
        assert_eq!(d.atoms.len(), 10);
        assert_eq!(d.bonds.len(), 11);
        assert_eq!(d.summary().0, "C10H8");
        assert_ne!(d.summary().1, "Check valence");
    }
}
#[test]
fn interchange() {
    let mut d = benzene();
    let i = d.add(vec2(0., -2. * L), "N");
    d.atoms[i].q = 1;
    d.link(0, i, 4);
    assert_eq!(d.summary().0, "C6H8N (+1)");
    let mol = d.to_mol().unwrap();
    let other = Doc::parse(&mol, "mol").unwrap();
    assert_eq!(other.bonds, d.bonds);
    assert_eq!(other.summary(), d.summary());
    d.notes
        .push(captions::Caption::plain(Vec2::ZERO, "A < B & C".into()));
    d.arrows.push((Vec2::ZERO, vec2(24., 0.)).into());
    assert!(d.to_mol().is_err());
    let other = Doc::parse(&d.cdxml(), "cdxml").unwrap();
    assert_eq!(other.summary(), d.summary());
    assert_eq!(other.notes[0].1, d.notes[0].1);
    assert_eq!(other.arrows.len(), 1);
    roxmltree::Document::parse(&d.svg(true)).unwrap();
    assert_eq!(
        Doc::parse(&serde_json::to_string(&d).unwrap(), "bond").unwrap(),
        d
    );
}
#[test]
fn interactions() {
    let mut app = Editor::default();
    let a = vec2(0., 0.);
    let b = vec2(51., 2.);
    let (d, _) = app.gesture(Draw(1), a, b, false);
    assert_eq!(d.atoms[1].p, vec2(L, 0.));
    app.change(d);
    let (d, _) = app.gesture(Atom(4), b, b, false);
    app.change(d);
    assert_eq!(app.doc.summary().0, "CH4O");
    let (d, _) = app.gesture(Draw(1), b / 2., b / 2., false);
    app.change(d);
    assert_eq!(app.doc.summary().0, "CH2O");
    app.history(true);
    assert_eq!(app.doc.summary().0, "CH4O");
    app.history(false);
    assert_eq!(app.doc.summary().0, "CH2O");
    app.copy();
    app.paste();
    assert_eq!(app.doc.summary().0, "C2H4O2");
    app.delete();
    assert_eq!(app.doc.summary().0, "CH2O");
}
#[test]
fn invalid_inputs() {
    let mut d = benzene();
    d.bonds[0].0 = 999;
    assert!(Doc::parse(&serde_json::to_string(&d).unwrap(), "bond").is_err());
    // R6-1: an impossible isotope is dropped and reported, not fatal.
    let (read, skipped) =
        Doc::xml_report("<CDXML><page><n id='1' p='1 2' Element='7' Isotope='999'/></page></CDXML>").unwrap();
    assert_eq!((read.atoms[0].e.as_str(), read.atoms[0].isotope), ("N", 0));
    assert!(skipped.total() >= 1);
    assert!(Doc::parse("bad", "mol").is_err());
}
#[test]
fn real_pointer_frames() {
    let mut app = Editor::default();
    let ctx = Context::default();
    let mut frame = |events| {
        let _ = ctx.run(
            RawInput {
                screen_rect: Some(Rect::from_min_size(Pos2::ZERO, vec2(800., 600.))),
                events,
                ..Default::default()
            },
            |ctx| {
                CentralPanel::default().show(ctx, |ui| app.canvas(ui));
            },
        );
    };
    frame(vec![]);
    let a = pos2(300., 250.);
    let b = pos2(350., 250.);
    for (pos, pressed) in [(a, true), (b, false)] {
        frame(vec![
            Event::PointerMoved(pos),
            Event::PointerButton {
                pos,
                button: PointerButton::Primary,
                pressed,
                modifiers: Modifiers::NONE,
            },
        ])
    }
    assert_eq!(app.doc.bonds.len(), 1);
}
#[test]
fn cdx_roundtrip() {
    let mut d = benzene();
    d.atoms[0].e = "N".into();
    d.atoms[0].q = 1;
    let bytes = d.to_cdx().unwrap();
    let d2 = Doc::from_cdx(&bytes).unwrap();
    assert_eq!(d.summary(), d2.summary());
    assert!(Doc::from_cdx(&bytes[..bytes.len() / 2]).is_err());
    for i in 0..bytes.len() {
        let _ = Doc::from_cdx(&bytes[..i]);
    }
}
#[test]
fn smiles_exchange() {
    for (s, f) in [
        ("CCO", "C2H6O"),
        ("c1ccccc1", "C6H6"),
        ("CC(=O)Oc1ccccc1C(=O)O", "C9H8O4"),
        ("N#CC(Cl)Br", "C2HBrClN"),
        ("c1cc[nH]c1", "C4H5N"),
        ("[Na+].[Cl-]", "ClNa"),
        ("C1CC2CCC1C2", "C7H12"),
    ] {
        let d = Doc::from_smiles(s).unwrap();
        assert_eq!(d.summary().0, f, "{s}");
        let result = d.smiles().unwrap();
        let other = Doc::from_smiles(&result).unwrap();
        assert_eq!(other.summary(), d.summary(), "{s} -> {result}");
        assert_eq!(d.bonds.len(), other.bonds.len());
    }
    // Stereo SMILES is read since R7-2: the wedge comes back as (R)/(S).
    let d = Doc::from_smiles("C[C@H](N)O").unwrap();
    assert_eq!(d.stereo().centres.iter().map(|c| c.1).collect::<Vec<_>>(), vec![Some('R')]);
    for s in ["C=", "C(", "C1CC", "C[C@@@H](N)O", "[13C]", "C.C.", "cc"] {
        assert!(Doc::from_smiles(s).is_err(), "{s}")
    }
}
#[test]
fn cleanup_anchors() {
    let mut d = Doc::default();
    d.add(Vec2::ZERO, "C");
    d.add(vec2(180., 0.), "O");
    d.link(0, 1, 1);
    d.cleanup(&[1]).unwrap();
    assert_eq!(d.atoms[0].p, Vec2::ZERO);
    assert!((d.atoms[1].p.length() - L).abs() < 0.01);
}
#[test]
fn hover_shortcuts() {
    let mut app = Editor::default();
    app.doc.add(Vec2::ZERO, "C");
    app.doc.add(vec2(L, 0.), "C");
    app.doc.link(0, 1, 1);
    app.hotspot = Some(Vec2::ZERO);
    assert!(app.hotkey(Key::C, true));
    assert_eq!(app.doc.atoms[0].e, "Cl");
    app.hotspot = Some(vec2(L / 2., 0.));
    for (key, shift, k) in [
        (Key::Num1, false, 1),
        (Key::Num2, false, 2),
        (Key::Num3, false, 3),
        (Key::W, false, 4),
        (Key::H, false, 5),
        (Key::D, false, 6),
        (Key::Y, false, 7),
        (Key::B, false, 8),
        (Key::H, true, 9),
    ] {
        assert!(app.hotkey(key, shift));
        assert_eq!(app.doc.bonds[0].2, k);
        assert_eq!(
            Doc::from_cdx(&app.doc.to_cdx().unwrap()).unwrap().bonds[0].2,
            k
        );
        assert_eq!(Doc::parse(&app.doc.cdxml(), "cdxml").unwrap().bonds[0].2, k);
    }
}
#[test]
fn component_analysis() {
    let doc = Doc::from_smiles("CC(=O)Oc1ccccc1C(=O)O.O").unwrap();
    let groups = doc.groups();
    assert_eq!(groups.len(), 2);
    let a = doc.subset(&groups[0]).analyze();
    assert_eq!(a.formula(), "C9H8O4");
    assert!((a.mass - 180.159).abs() < 0.001);
    assert!((a.percentages().iter().map(|e| e.1).sum::<f64>() - 100.).abs() < 0.0001);
    let sdf = doc.to_sdf().unwrap();
    let d = Doc::parse(&sdf, "sdf").unwrap();
    assert_eq!(d.groups().len(), 2);
    assert_eq!(doc.summary(), d.summary())
}
#[test]
fn fragments() {
    let mut d = benzene();
    for name in [
        "Me",
        "Et",
        "iPr",
        "tBu",
        "Ac",
        "Ph",
        "Bn",
        "OMe",
        "OEt",
        "CF3",
        "CO2Me",
        "CN",
        "NO2",
        "Pyridine",
        "Furan",
        "Thiophene",
        "Pyrrole",
        "Piperidine",
        "Morpholine",
        "Naphthalene",
    ] {
        let f = templates::Library::builtin(name).unwrap();
        assert!(
            f.analyze().warnings.iter().all(|w| f.atoms[w.0].e == "*"),
            "{name}"
        )
    }
    let p = d.atoms[0].p;
    let ids = d.stamp(&templates::Library::builtin("Me").unwrap(), p, p);
    assert_eq!(ids.len(), 1);
    assert_eq!(d.summary().0, "C7H8");
}
#[test]
fn png_export() {
    let d = Doc::from_smiles("CC(=O)Oc1ccccc1C(=O)O").unwrap();
    let b = d.raster(true, 3, false).unwrap();
    assert_eq!(&b.data()[..4], &[0; 4]);
    assert!(b
        .data()
        .chunks_exact(4)
        .any(|px| px[0] > 150 && px[1] < 90 && px[3] == 255));
    assert!(b.encode_png().unwrap().starts_with(b"\x89PNG"));
    let white = d.raster(false, 1, true).unwrap();
    assert_eq!(&white.data()[..4], &[255; 4]);
}
#[test]
fn reaction_accounting() {
    let mut d = Doc::default();
    d.arrows.push((vec2(0., 0.), vec2(100., 0.)).into());
    for (i, x) in [-180., -80., 170., 280.].into_iter().enumerate() {
        let s = ["CC(=O)O", "CCO", "CC(=O)OCC", "O"][i];
        let p = vec2(x, 0.);
        d.stamp(&Doc::from_smiles(s).unwrap(), p, p);
    }
    assert_eq!(d.reaction().unwrap().coefficients, [1, 1, 1, 1]);
    let mut d = Doc::default();
    d.arrows.push((vec2(0., 0.), vec2(100., 0.)).into());
    d.add(vec2(-80., 0.), "C");
    let i = d.add(vec2(-80., 80.), "O");
    let j = d.add(vec2(-80., 128.), "O");
    d.link(i, j, 2);
    let p = vec2(180., 0.);
    d.stamp(&Doc::from_smiles("O=C=O").unwrap(), p, p);
    d.add(vec2(200., 150.), "O");
    assert_eq!(
        d.reaction().unwrap().equation(),
        "CH4 + 2 O2 -> CO2 + 2 H2O"
    );
    d.atoms[0].q = 1;
    assert!(d.reaction().is_err());
}
#[test]
fn bundled_reaction() {
    let d = Doc::parse(include_str!("../examples/reaction.cdxml"), "cdxml").unwrap();
    assert_eq!(
        d.reaction().unwrap().equation(),
        "C2H4O2 + C2H6O -> C4H8O2 + H2O"
    );
    let copy = Doc::parse(&d.cdxml(), "cdxml").unwrap();
    assert_eq!(
        d.reaction().unwrap().equation(),
        copy.reaction().unwrap().equation()
    );
}
#[test]
fn generated_nested_fragment() {
    let s = r#"<CDXML><page><fragment><n id="1" p="0 0"/><n id="2" p="30 0" NodeType="Fragment"><fragment><n id="3" Element="8" p="30 0"/><n id="4" p="60 0"/><n id="5" NodeType="ExternalConnectionPoint" p="0 0"/><b B="3" E="4"/><b B="5" E="3"/></fragment></n><b B="1" E="2"/></fragment></page></CDXML>"#;
    let d = Doc::parse(s, "cdxml").unwrap();
    assert_eq!(d.atoms.len(), 3);
    assert_eq!(d.bonds.len(), 2);
    assert_eq!(d.summary().0, "C2H6O");
}
#[test]
fn synthetic_exchange_matrix() {
    for n in 3..=16 {
        let mut d = Doc::default();
        d.ring(vec2(0., 0.), n, false);
        d.atoms[0].e = "O".into();
        for copy in [
            Doc::from_cdx(&d.to_cdx().unwrap()).unwrap(),
            Doc::parse(&d.cdxml(), "cdxml").unwrap(),
            Doc::parse(&d.to_mol().unwrap(), "mol").unwrap(),
            Doc::parse(&d.to_sdf().unwrap(), "sdf").unwrap(),
        ] {
            assert_eq!(copy.summary(), d.summary());
            assert_eq!(copy.groups().len(), 1);
            assert_eq!(copy.bonds.len(), n);
        }
    }
}
#[test]
fn synthetic_collection() {
    let mut file = String::new();
    for n in 0..30 {
        let d = Doc::from_smiles(&"C".repeat(1 + n % 6)).unwrap();
        file += &d.to_sdf().unwrap()
    }
    let d = Doc::parse(&file, "sdf").unwrap();
    assert_eq!(d.groups().len(), 30);
    assert_eq!(d.atoms.len(), 105);
}
#[test]
fn styled_pdf() {
    let mut d = Doc::parse(include_str!("../examples/reaction.cdxml"), "cdxml").unwrap();
    d.style.landscape = true;
    d.style.ink = [33, 55, 99];
    d.style.stroke = 2.5;
    let svg = d.svg(false);
    assert!(svg.contains("#213763"));
    assert!(svg.contains("stroke-width=\"2.5\""));
    let project = serde_json::to_string(&d).unwrap();
    assert_eq!(Doc::parse(&project, "bond").unwrap().style, d.style);
    let bytes = d.pdf(true).unwrap();
    assert!(bytes.starts_with(b"%PDF-"));
    assert!(bytes.len() > 1000);
    if let Some(file) = std::env::var_os("BONDPAPER_TEST_PDF") {
        fs::write(file, bytes).unwrap()
    }
    d.style.stroke = -1.;
    assert!(Doc::parse(&serde_json::to_string(&d).unwrap(), "bond").is_err());
}
#[test]
fn select_move_and_copy_annotations() {
    let mut e = Editor::default();
    let p = vec2(35., 100.);
    let tail = vec2(80., 140.);
    let head = vec2(190., 140.);
    e.doc.add(Vec2::ZERO, "C");
    e.doc
        .notes
        .push(captions::Caption::plain(p, "sample".into()));
    e.doc.arrows.push((tail, head).into());
    let (_, ids) = e.select_drag(vec2(-12., -12.), vec2(200., 170.), false);
    assert_eq!(ids.len(), 3);
    e.selection = ids;
    let delta = vec2(24., 0.);
    let (moved, ids) = e.select_drag(p, p + delta, false);
    assert_eq!(ids.len(), 3);
    assert_eq!(moved.atoms[0].p, delta);
    assert_eq!(moved.arrows[0].1, head + delta);
    let (_, ids) = e.select_drag(p, p, true);
    e.selection = ids;
    assert!(e.selection.notes.is_empty());
    e.copy();
    assert_eq!(e.clip.arrows.len(), 1);
    e.select_all();
    e.copy();
    e.paste();
    assert_eq!(e.selection.len(), 3);
    assert_eq!(e.doc.notes.len(), 2);
    e.delete();
    assert_eq!(e.doc.notes.len(), 1);
    assert_eq!(e.doc.atoms.len(), 1);
    assert_eq!(e.doc.arrows.len(), 1);
    let (stretch, _) = e.select_drag(head, head + delta, false);
    assert_eq!(stretch.arrows[0], (tail, head + delta).into());
    e.history(true);
    assert_eq!(e.doc.arrows.len(), 2);
}
#[test]
fn isotopes_round_trip() {
    let d = Doc::from_smiles("[13CH3]C(=O)[18OH]").unwrap();
    let a = d.analyze();
    assert_eq!(a.formula(), "C[13C]H4O[18O]");
    assert!(
        (a.exact_mass().unwrap() - 63.0287292).abs() < 0.00001,
        "{:?}",
        a.exact_mass()
    );
    for copy in [
        Doc::from_cdx(&d.to_cdx().unwrap()).unwrap(),
        Doc::parse(&d.cdxml(), "cdxml").unwrap(),
        Doc::parse(&d.to_mol().unwrap(), "mol").unwrap(),
        Doc::from_smiles(&d.smiles().unwrap()).unwrap(),
        Doc::parse(&d.to_sdf().unwrap(), "sdf").unwrap(),
        Doc::parse(&serde_json::to_string(&d).unwrap(), "bond").unwrap(),
    ] {
        assert_eq!(copy.analyze().counts, a.counts);
        assert_eq!(copy.analyze().exact_mass(), a.exact_mass());
    }
    assert!(d.svg(false).contains(">13</text>"));
    assert!(Doc::from_smiles("[99CH4]").is_err());
}
#[test]
fn isotope_envelope() {
    let a = Doc::from_smiles("ClCl").unwrap().analyze();
    let peaks = a.peaks().unwrap();
    assert_eq!(peaks.len(), 3);
    assert!((peaks[1].fraction - 2. * 0.7576 * 0.2424).abs() < 1e-10);
    assert!((peaks[1].mass - 71.934755284).abs() < 1e-8);
    let heavy = Doc::from_smiles("[2H][18O][2H]").unwrap().analyze();
    assert_eq!(heavy.peaks().unwrap().len(), 1);
    assert!((heavy.mass - 22.02736317).abs() < 1e-7);
    let water = Doc::from_smiles("O").unwrap().analyze();
    assert!((water.exact_mass().unwrap() - 18.01056468403).abs() < 1e-9);
    for (e, _, _, _) in model::ELEMENTS {
        if model::special(e) || e == "*" {
            continue;
        }
        let sum = crate::isotopes::nuclides(e)
            .iter()
            .map(|x| x.2)
            .sum::<f64>();
        let expected = if crate::isotopes::weight(e) > 0. {
            1.
        } else {
            0.
        };
        assert!((sum - expected).abs() < 1e-8, "{e}");
    }
}
#[test]
fn isotope_selection() {
    let mut e = Editor {
        doc: benzene(),
        ..Default::default()
    };
    e.select_all();
    e.set_isotope(13);
    assert_eq!(e.doc.summary().0, "[13C]6H6");
    e.history(true);
    assert_eq!(e.doc.summary().0, "C6H6");
    e.history(false);
    let p = e.doc.atoms[0].p;
    let (d, _) = e.gesture(Atom(3), p, p, false);
    assert_eq!(d.atoms[0].isotope, 0);
    assert_eq!(d.atoms[1].isotope, 13);
}

#[test]
fn arrow_kinds_and_legacy() {
    use crate::arrows::*;
    let tail = vec2(10., 20.);
    let head = vec2(130., 20.);
    let legacy = serde_json::json!({"atoms":[],"bonds":[],"notes":[],"arrows":[[tail,head]]});
    let d = Doc::parse(&legacy.to_string(), "bond").unwrap();
    assert_eq!(d.arrows[0], Shaft::new(tail, head, Kind::Forward));
    let mut d = Doc::default();
    for (i, k) in Kind::ALL.into_iter().enumerate() {
        let offset = vec2(0., 85. * i as f32);
        let arrow = Shaft::new(tail + offset, head + offset, k);
        assert!(arrow.touches(arrow.middle()));
        assert!(!arrow.marks().is_empty());
        d.arrows.push(arrow)
    }
    let other = Doc::parse(&d.cdxml(), "cdxml").unwrap();
    assert_eq!(d.arrows.len(), other.arrows.len());
    for (a, b) in d.arrows.iter().zip(&other.arrows) {
        assert_eq!((a.2, a.3), (b.2, b.3));
        assert!(((a.1 - a.0) - (b.1 - b.0)).length() < 0.01)
    }
    assert_eq!(
        Doc::parse(&serde_json::to_string(&d).unwrap(), "bond").unwrap(),
        d
    );
    roxmltree::Document::parse(&d.svg(false)).unwrap();
}
#[test]
fn curve_editing() {
    use crate::arrows::*;
    let mut e = Editor {
        arrow_kind: Kind::Pair,
        ..Default::default()
    };
    let p = vec2(0., 0.);
    let q = vec2(120., 0.);
    let (d, _) = e.gesture(Arrow, p, q, true);
    e.change(d);
    let mid = e.doc.arrows[0].middle();
    assert!(mid.y < 0.);
    let target = vec2(60., 50.);
    let (d, ids) = e.select_drag(mid, target, false);
    e.selection = ids;
    e.change(d);
    let mut arrow = e.doc.arrows[0].clone();
    assert!((arrow.middle() - target).length() < 0.01);
    let path = arrow.path();
    assert!((path[path.len() / 2] - target).length() < 0.01);
    arrow.reverse();
    assert!((arrow.middle() - target).length() < 0.01);
    assert_eq!(arrow.0, q);
    e.copy();
    e.paste();
    assert_eq!(e.doc.arrows[0].3, e.doc.arrows[1].3);
    e.transform(0., true);
    assert_eq!(e.doc.arrows[0].3, -e.doc.arrows[1].3);
    e.history(true);
    assert_eq!(e.doc.arrows[0].3, e.doc.arrows[1].3);
}
#[test]
fn reaction_arrow_filter() {
    use crate::arrows::*;
    let mut d = Doc::parse(include_str!("../examples/reaction.cdxml"), "cdxml").unwrap();
    d.arrows[0].set_kind(Kind::Equilibrium);
    d.arrows
        .push(Shaft::new(Vec2::ZERO, vec2(50., 80.), Kind::Fishhook));
    assert!(d.reaction().unwrap().equation().contains("<=>"));
    d.arrows[0].set_kind(Kind::Resonance);
    assert!(d.reaction().is_err());
}
#[test]
fn arrow_sheet() {
    let d = Doc::parse(include_str!("../examples/arrows.bond"), "bond").unwrap();
    assert_eq!(d.arrows.len(), 9);
    assert_eq!(d.notes.len(), 9);
    let img = d.raster(false, 1, true).unwrap();
    assert!(img.width() > 600);
    if let Some(path) = std::env::var_os("BONDPAPER_ARROW_SHEET") {
        img.save_png(path).unwrap()
    }
}
#[test]
fn multi_step_balance() {
    let mut d = Doc::parse(include_str!("../examples/steps.bond"), "bond").unwrap();
    assert_eq!(d.step(0).unwrap().equation(), "C2H4 + H2O -> C2H6O");
    let r = d.step(1).unwrap();
    assert_eq!(r.equation(), "2 C2H6O <=> C4H10O + H2O");
    let scale = r.scale_for(0, 4., false);
    assert_eq!(scale, 2.);
    let by_mass = r.scale_for(0, 4. * r.molecules[0].analyze().mass, true);
    assert!((scale - by_mass).abs() < 1e-12);
    let table = r.table(scale, 75.);
    assert!(table.contains("Product\tC4H10O\t1\t1.500000\t"));
    assert!(table.contains("Reactant\tC2H6O\t2\t4.000000\t"));
    d.arrows[1].reverse();
    assert_eq!(d.step(1).unwrap().equation(), "C4H10O + H2O <=> 2 C2H6O");
    assert_eq!(d.step(0).unwrap().coefficients, [1, 1, 1]);
    d.arrows[1].1.y += 80.;
    assert!(d.step(0).is_err());
}
#[test]
fn separate_reaction_rows() {
    let mut e = Editor {
        doc: Doc::parse(include_str!("../examples/reaction.cdxml"), "cdxml").unwrap(),
        ..Default::default()
    };
    e.select_all();
    e.copy();
    e.paste();
    e.nudge(vec2(-32., 280.));
    for i in 0..2 {
        assert_eq!(e.doc.step(i).unwrap().coefficients, [1, 1, 1, 1])
    }
    e.doc.arrows[1].0 = e.doc.arrows[0].0;
    e.doc.arrows[1].1 = e.doc.arrows[0].1;
    assert!(e.doc.step(0).is_err())
}
#[test]
fn per_step_amounts() {
    let mut e = Editor {
        doc: Doc::parse(include_str!("../examples/steps.bond"), "bond").unwrap(),
        ..Default::default()
    };
    let mut d = e.doc.clone();
    d.arrows[1].4.extent = 3.5;
    d.arrows[1].4.yield_percent = 84.;
    d.arrows[1].4.basis_mass = true;
    e.change(d);
    let copy = Doc::parse(&serde_json::to_string(&e.doc).unwrap(), "bond").unwrap();
    assert_eq!(copy.arrows[0].4.extent, 1.);
    assert_eq!(copy.arrows[1].4, e.doc.arrows[1].4);
    e.history(true);
    assert_eq!(e.doc.arrows[1].4.yield_percent, 100.);
    let mut bad = copy;
    bad.arrows[0].4.extent = -1.;
    assert!(bad.validate().is_err());
}

#[test]
fn mapped_reaction_exchange() {
    let d = Doc::parse(include_str!("../examples/mapped.smi"), "smi").unwrap();
    let report = d.map_changes(0).unwrap();
    assert_eq!(report.len(), 2);
    assert!(report[1].contains(":2") && report[1].contains(":3"));
    assert!(d.step(0).is_err()); // deliberately missing hydrogen byproduct
    let rxn = d.to_rxn().unwrap();
    if let Ok(folder) = std::env::var("BONDPAPER_INTEROP") {
        let dir = std::path::Path::new(&folder);
        std::fs::write(dir.join("export.rxn"), &rxn).unwrap();
        std::fs::write(dir.join("export.smi"), d.smiles().unwrap()).unwrap();
        if let Ok(block) = std::fs::read_to_string(dir.join("external.rxn")) {
            assert_eq!(
                Doc::parse(&block, "rxn").unwrap().map_changes(0).unwrap(),
                report
            );
        }
    }
    assert_eq!(rxn.lines().nth(4), Some("  1  1"));
    assert_eq!(rxn.matches("$MOL").count(), 2);
    for copy in [
        Doc::parse(&rxn.replace('\n', "\r\n"), "rxn").unwrap(),
        Doc::from_smiles(&d.smiles().unwrap()).unwrap(),
        Doc::parse(&serde_json::to_string(&d).unwrap(), "bond").unwrap(),
    ] {
        assert_eq!(copy.map_changes(0).unwrap(), report);
        assert_eq!(copy.smiles().unwrap(), d.smiles().unwrap());
    }
    assert!(d.svg(false).contains(">:1</text>"));
    if let Ok(path) = std::env::var("BONDPAPER_MAP_SHEET") {
        d.raster(false, 3, true).unwrap().save_png(path).unwrap()
    }
    assert!(Doc::parse(&(rxn.clone() + "$MOL\n"), "rxn").is_err());
    assert!(Doc::parse(&rxn.replace("  1  1\n$MOL", "  1  1  1\n$MOL"), "rxn").is_err());
    for bad in [
        "CC>O>CO",
        "CC>>",
        "C>>>O",
        ">>C",
        "[CH4:0]",
        "[CH4:65536]",
        "[CH4:]",
    ] {
        assert!(Doc::from_smiles(bad).is_err(), "{bad}")
    }
}
#[test]
fn mapped_atom_fields() {
    let mut d = Doc::from_smiles("[13CH3:127][O-:999]").unwrap();
    let mol = d.to_mol().unwrap();
    assert_eq!(&mol.lines().nth(4).unwrap()[60..63], "127");
    assert_eq!(&mol.lines().nth(5).unwrap()[60..63], "999");
    for copy in [
        Doc::parse(&mol, "mol").unwrap(),
        Doc::parse(&d.to_sdf().unwrap(), "sdf").unwrap(),
    ] {
        assert_eq!(copy.smiles().unwrap(), "[13CH3:127][O-:999]");
    }
    // CDX keeps the maps since R7-1 (no reaction arrow: Bondpaper's own
    // node attribute carries them).
    let back = Doc::from_cdx(&d.to_cdx().unwrap()).unwrap();
    assert_eq!(back.atoms.iter().map(|a| a.map).collect::<Vec<_>>(), [127, 999]);
    d.atoms[0].map = 1000;
    assert!(d.to_mol().is_err());
}
#[test]
fn map_suggestions_and_manual_pairs() {
    let d = Doc::from_smiles("CCO>>CC=O").unwrap();
    assert!(d.assign_map(0, &[0, 1], 3).is_err());
    assert!(d.assign_map(0, &[0, 5], 3).is_err());
    let d = d.assign_map(0, &[2, 5], 7).unwrap();
    let (paired, count) = d.suggest_maps(0).unwrap();
    assert_eq!(count, 2);
    assert_eq!(paired.atoms[2].map, 7);
    assert_eq!(paired.atoms[0].map, paired.atoms[3].map);
    assert_eq!(paired.suggest_maps(0).unwrap().1, 0);
    let d = Doc::from_smiles("CC>>C=C").unwrap();
    assert_eq!(d.suggest_maps(0).unwrap().1, 0);
    let mut e = Editor {
        doc: d,
        ..Default::default()
    };
    e.change(e.doc.assign_map(0, &[0, 3], 42).unwrap());
    e.history(true);
    assert_eq!(e.doc.atoms[0].map, 0);
    e.history(false);
    assert_eq!(e.doc.atoms[3].map, 42);
    assert_eq!(e.doc.suggest_maps(0).unwrap().1, 1);
}
#[test]
fn mapped_bond_and_charge_changes() {
    let d = Doc::from_smiles("[CH3:1][Cl:2].[OH-:3]>>[CH3:1][OH:3].[Cl-:2]").unwrap();
    let lines = d.map_changes(0).unwrap();
    for category in ["Broken", "Formed", "Charge"] {
        assert!(lines.iter().any(|s| s.starts_with(category)))
    }
    assert_eq!(
        Doc::parse(&d.to_rxn().unwrap(), "rxn")
            .unwrap()
            .map_changes(0)
            .unwrap(),
        lines
    );
    assert!(Doc::from_smiles("[CH3:1][CH3:1]>>C")
        .unwrap()
        .map_changes(0)
        .is_err());
}

fn linked_doc() -> Doc {
    Doc::parse(include_str!("../examples/linked.bond"), "bond").unwrap()
}
#[test]
fn limiting_reagent_and_yield() {
    use crate::amounts::Unit;
    let mut d = linked_doc();
    let r = d.step(0).unwrap();
    let b = d.batch(0).unwrap();
    assert_eq!(b.limiting, [0]);
    assert!((b.excess(&r, 1) - 2.).abs() < 1e-9);
    assert_eq!(b.extent, 4.);
    assert_eq!(r.amounts(2, b.extent, b.yield_percent).0, 3.2);
    let b = d.batch(1).unwrap();
    assert_eq!(b.sources, [Some(0)]);
    assert_eq!(b.supplied, [3.2]);
    assert_eq!(b.extent, 1.6);
    assert!(b
        .table(&d.step(1).unwrap())
        .contains("1.60000000\t1.20000000"));
    let water = &mut d.arrows[0].4.inputs[1];
    water.unit = Unit::Solution;
    water.value = 8.;
    water.molarity = 0.5;
    assert_eq!(d.batch(0).unwrap().limiting, [0, 1]);
    d.arrows[0].4.inputs[1].purity = 50.;
    assert_eq!(d.batch(0).unwrap().limiting, [1]);
    assert_eq!(d.batch(1).unwrap().extent, 0.8);
    d.arrows[0].4.yield_percent = 0.;
    assert_eq!(d.batch(1).unwrap().extent, 0.);
}
#[test]
fn links_follow_components_and_survive_edits() {
    let mut d = linked_doc();
    d.arrows.swap(0, 1);
    assert_eq!(d.batch(0).unwrap().sources, [Some(1)]);
    assert_eq!(d.batch(0).unwrap().extent, 1.6);
    d.arrows[1].4.inputs.clear();
    d.arrows[1].4.extent = 10.;
    assert_eq!(d.batch(0).unwrap().extent, 4.);
    let mut e = Editor {
        doc: d.clone(),
        ..Default::default()
    };
    e.select_all();
    e.copy();
    e.paste();
    e.nudge(vec2(-32., 280.));
    e.doc.arrows[3].4.extent = 2.;
    assert_eq!(e.doc.batch(2).unwrap().sources, [Some(3)]);
    assert_eq!(e.doc.batch(2).unwrap().extent, 0.8);
    assert_eq!(e.doc.batch(0).unwrap().extent, 4.);
    let copy = Doc::parse(&serde_json::to_string(&e.doc).unwrap(), "bond").unwrap();
    assert_eq!(copy.batch(2).unwrap().extent, 0.8);
    d.arrows.remove(1);
    // Removing the upstream step must not silently switch a link to a fixed input.
    assert!(d.batch(0).is_err());
}
#[test]
fn batch_project_guards() {
    let mut d = linked_doc();
    d.arrows[0].4.inputs.swap(0, 1);
    assert!(d.batch(1).is_err());
    d.arrows[0].4.inputs[0].purity = 101.;
    assert!(d.validate().is_err());
    let mut d = linked_doc();
    d.arrows[0].4.inputs[0].molarity = 0.;
    assert!(d.validate().is_err());
    let mut d = linked_doc();
    d.arrows[0].reverse();
    assert!(d.arrows[0].4.inputs.is_empty());
    assert!(d.batch(1).is_err());
}
#[test]
fn linked_three_steps() {
    let mut d = Doc::default();
    for x in [0., 200., 400., 600.] {
        d.add(vec2(x, 0.), "O");
    }
    for x in [70., 270., 470.] {
        d.arrows.push((vec2(x, 0.), vec2(x + 60., 0.)).into())
    }
    d.arrows[0].4.extent = 8.;
    for i in 0..3 {
        d.arrows[i].4.yield_percent = 50.;
        if i > 0 {
            let mut v = d.step(i).unwrap().default_inputs(1.);
            v[0].unit = crate::amounts::Unit::Linked;
            d.arrows[i].4.inputs = v;
        }
    }
    assert_eq!(d.batch(2).unwrap().supplied, [2.]);
    d.arrows[0].4.extent = 6.;
    assert_eq!(d.batch(2).unwrap().supplied, [1.5]);
}

#[test]
fn pathway_export_and_basis_toggle() {
    let mut d = linked_doc();
    let t = d.pathway_table().unwrap();
    assert_eq!(t.lines().count(), 7);
    assert!(t.lines().all(|s| s.split('\t').count() == 12));
    assert!(t.contains("Limiting\tC2H6O\t2\t1\t3.20000000"));
    d.arrows[0].4.use_basis = true;
    let copy = Doc::parse(&serde_json::to_string(&d).unwrap(), "bond").unwrap();
    assert_eq!(copy.batch(1).unwrap().extent, 0.4);
    assert!(copy
        .pathway_table()
        .unwrap()
        .contains("Balanced input\tC2H4"));
    d.arrows[0].4.use_basis = false;
    assert_eq!(d.pathway_table().unwrap(), t);
}

#[test]
fn vector_gallery() {
    let d = Doc::parse(include_str!("../examples/illustrations.bond"), "bond").unwrap();
    assert_eq!(d.figures.len(), 10);
    for (f, k) in d.figures.iter().zip(figures::FigureKind::ALL) {
        assert_eq!(f.kind, k);
        assert!(f.touches(f.paths()[0][0]));
        assert!(f.paths().iter().flatten().all(|v| v.is_finite()));
    }
    assert_eq!(
        Doc::parse(&serde_json::to_string(&d).unwrap(), "bond").unwrap(),
        d
    );
    let svg = d.svg(false);
    assert!(svg.contains("stroke-dasharray") && svg.contains("#027b6e"));
    roxmltree::Document::parse(&svg).unwrap();
    let img = d.raster(false, 1, true).unwrap();
    if let Ok(path) = std::env::var("BONDPAPER_FIGURES") {
        img.save_png(path).unwrap()
    }
    assert!(d.pdf(false).unwrap().starts_with(b"%PDF"));
}
#[test]
fn resize_and_transform_shapes() {
    for k in figures::FigureKind::ALL {
        let mut e = Editor::default();
        let (d, _) = e.gesture(Figure(k), vec2(-40., -20.), vec2(40., 20.), false);
        e.change(d);
        e.select_all();
        e.transform(0.4, true);
        let f = e.doc.figures[0].clone();
        let p = f.corners()[0];
        let q = p + vec2(18., -14.);
        let (d, ids) = e.select_drag(p, q, false);
        assert_eq!(ids.figures, [0]);
        let g = d.figures[0].clone();
        assert!(g.valid());
        assert!((g.corners()[0] - q).length() < 0.001);
        assert!((g.corners()[2] - f.corners()[2]).length() < 0.001);
        e.change(d);
        e.copy();
        e.paste();
        assert_eq!(e.doc.figures.len(), 2);
        e.delete();
        assert_eq!(e.doc.figures.as_slice(), std::slice::from_ref(&g));
        e.history(true);
        assert_eq!(e.doc.figures.len(), 2);
        let edge = g.paths()[0][0];
        assert_eq!(e.gesture(Erase, edge, edge, false).0.figures.len(), 1);
    }
}
#[test]
fn enclose_and_lasso() {
    use figures::FigureKind::*;
    let mut e = Editor {
        doc: benzene(),
        ..Default::default()
    };
    e.select_all();
    e.enclose(Brackets);
    let (lo, hi) = e.doc.bounds();
    assert_eq!(e.selection.figures, [0]);
    assert!(
        e.doc.to_mol().is_err()
            && e.doc.smiles().is_err()
            && e.doc.to_sdf().is_err()
    );
    // CDX now carries graphics (WP-A): the brackets survive.
    assert_eq!(
        Doc::from_cdx(&e.doc.to_cdx().unwrap()).unwrap().figures.len(),
        e.doc.figures.len()
    );
    let s = e
        .select_drag(lo - Vec2::splat(15.), hi + Vec2::splat(15.), false)
        .1;
    assert_eq!(s, e.selection);
    let mut d = Doc::default();
    d.add(vec2(10., 10.), "C");
    d.add(vec2(80., 80.), "O");
    d.notes
        .push(captions::Caption::plain(vec2(10., 60.), "a".into()));
    d.arrows.push((vec2(30., 10.), vec2(80., 10.)).into());
    let path = [
        vec2(0., 0.),
        vec2(100., 0.),
        vec2(100., 30.),
        vec2(30., 30.),
        vec2(30., 100.),
        vec2(0., 100.),
    ];
    let ids = e.selection.lassoed(&d, &path, false);
    assert_eq!(ids.atoms, [0]);
    assert_eq!(ids.notes, [0]);
    assert_eq!(ids.arrows, [0]);
    assert_eq!(ids.lassoed(&d, &path, true).len(), 0);
}

#[test]
fn shape_and_lasso_pointer_frames() {
    let mut e = Editor {
        tool: Figure(figures::FigureKind::Ellipse),
        ..Default::default()
    };
    let ctx = Context::default();
    let frame = |e: &mut Editor, events, modifiers| {
        let _ = ctx.run(
            RawInput {
                screen_rect: Some(Rect::from_min_size(Pos2::ZERO, vec2(800., 600.))),
                events,
                modifiers,
                ..Default::default()
            },
            |ctx| {
                CentralPanel::default().show(ctx, |ui| e.canvas(ui));
            },
        );
    };
    frame(&mut e, vec![], Modifiers::NONE);
    let drag = |e: &mut Editor, points: &[Pos2], mods| {
        for (i, &pos) in points.iter().enumerate() {
            let mut events = vec![Event::PointerMoved(pos)];
            if i == 0 || i + 1 == points.len() {
                events.push(Event::PointerButton {
                    pos,
                    button: PointerButton::Primary,
                    pressed: i == 0,
                    modifiers: mods,
                });
            }
            frame(e, events, mods)
        }
    };
    drag(
        &mut e,
        &[pos2(350., 250.), pos2(390., 260.), pos2(450., 300.)],
        Modifiers::SHIFT,
    );
    let f = &e.doc.figures[0];
    assert_eq!(f.x.length(), f.y.length());
    e.tool = Lasso;
    let path = [
        pos2(290., 200.),
        pos2(500., 200.),
        pos2(520., 390.),
        pos2(310., 390.),
        pos2(290., 200.),
    ];
    drag(&mut e, &path, Modifiers::NONE);
    assert_eq!(e.selection.figures, [0]);
    drag(&mut e, &path, Modifiers::SHIFT);
    assert_eq!(e.selection.len(), 0);
    e.history(true);
    assert!(e.doc.figures.is_empty());
    e.tool = Figure(figures::FigureKind::Polygon);
    e.sides = 4;
    e.pen.filled = true;
    drag(
        &mut e,
        &[pos2(300., 200.), pos2(500., 400.)],
        Modifiers::NONE,
    );
    e.select_all();
    e.edit_points = true;
    drag(
        &mut e,
        &[pos2(400., 200.), pos2(390., 310.)],
        Modifiers::NONE,
    );
    let polygon = &mut e.doc.figures[0];
    assert!((polygon.world_vertices()[0] - vec2(-10., 10.)).length() < 0.1);
    polygon.regularize(5);
    let edges: Vec<_> = polygon.paths()[0]
        .windows(2)
        .map(|w| (w[0] - w[1]).length())
        .collect();
    assert_eq!(edges.len(), 5);
    assert!(edges.iter().all(|x| (x - edges[0]).abs() < 0.001));
}

#[test]
fn formatted_caption_exchange() {
    let d = Doc::parse(include_str!("../examples/captions.bond"), "bond").unwrap();
    let cdxml = d.cdxml();
    assert!(cdxml.contains("Justification=\"Center\""));
    for other in [
        Doc::parse(&cdxml, "cdxml").unwrap(),
        Doc::parse(&serde_json::to_string(&d).unwrap(), "bond").unwrap(),
    ] {
        assert_eq!(other.notes.len(), d.notes.len());
        for (a, b) in other.notes.iter().zip(&d.notes) {
            assert_eq!(a.1, b.1);
            assert_eq!(a.2, b.2);
        }
    }
    let svg = d.svg(true);
    assert!(
        svg.contains("font-weight=\"bold\"")
            && svg.contains("font-style=\"italic\"")
            && svg.contains("text-decoration=\"underline\"")
    );
    assert!(d.pdf(true).unwrap().starts_with(b"%PDF"));
    let pix = d.raster(true, 2, true).unwrap();
    if let Ok(path) = std::env::var("BONDPAPER_CAPTIONS") {
        pix.save_png(path).unwrap()
    }
    let text = &d.notes[2];
    let rect = text.layout(d.style).0;
    assert_eq!(rect.right(), text.0.x);
    assert!(rect.height() > 40.);
    assert!(matches!(
        editor::hit(&d, rect.center().to_vec2()),
        editor::Hit::Note(2)
    ));
}
#[test]
fn caption_edits_preserve_ranges() {
    let mut e = Editor::default();
    e.begin_caption(vec2(30., 10.), None);
    let c = &mut e.caption.as_mut().unwrap().caption;
    c.replace_text("H2O".into());
    let mut faces = c.faces();
    faces[1].flags = 32;
    c.set_faces(&faces);
    c.replace_text("α H2O".into());
    assert_eq!(c.faces()[3].flags, 32);
    c.replace_text("βH2O".into());
    assert_eq!(c.faces()[2].flags, 32);
    e.apply_caption(false);
    let original = e.doc.clone();
    e.begin_caption(Vec2::ZERO, Some(0));
    e.caption
        .as_mut()
        .unwrap()
        .caption
        .replace_text("βH2O\nsecond row".into());
    e.apply_caption(false);
    assert_eq!(e.doc.notes.len(), 1);
    e.history(true);
    assert_eq!(e.doc, original);
    e.select_all();
    e.copy();
    e.paste();
    assert_eq!(e.doc.notes[0].2, e.doc.notes[1].2);
    e.begin_caption(Vec2::ZERO, Some(1));
    e.apply_caption(true);
    assert_eq!(e.doc, original);
    e.doc.notes[0].2.runs[0].0 = usize::MAX;
    assert!(e.doc.validate().is_err());
}
#[test]
fn cdxml_formula_faces_and_legacy_notes() {
    let d=Doc::parse(r#"<CDXML><page><t p="32 50"><s face="96">Na+</s><s> &amp; </s><s face="97">H2O</s></t></page></CDXML>"#,"cdxml").unwrap();
    let text = &d.notes[0];
    assert_eq!(text.1, "Na+ & H2O");
    assert_eq!(text.faces()[2].flags, 64);
    assert_eq!(text.faces()[7].flags, 33);
    assert_eq!(Doc::parse(&d.cdxml(), "cdxml").unwrap().notes[0].1, text.1);
    let old = Doc::parse(include_str!("../examples/steps.bond"), "bond").unwrap();
    assert_eq!(old.notes[0].2, captions::Format::default());
}

#[test]
fn caption_typing_and_keyboard_commit() {
    let ctx = Context::default();
    captions::install(&ctx);
    let mut e = Editor::default();
    e.begin_caption(Vec2::ZERO, None);
    let frame = |e: &mut Editor, events, modifiers| {
        let _ = ctx.run(
            RawInput {
                events,
                modifiers,
                ..Default::default()
            },
            |ctx| e.caption_ui(ctx),
        );
    };
    frame(&mut e, vec![], Modifiers::NONE);
    frame(&mut e, vec![Event::Text("A ⇌ B".into())], Modifiers::NONE);
    frame(
        &mut e,
        vec![Event::Key {
            key: Key::Enter,
            physical_key: None,
            pressed: true,
            repeat: false,
            modifiers: Modifiers::COMMAND,
        }],
        Modifiers::COMMAND,
    );
    assert!(
        e.caption.is_none(),
        "{:?}",
        e.caption.as_ref().map(|d| &d.caption.1)
    );
    assert_eq!(e.doc.notes[0].1, "A ⇌ B");
}

#[test]
fn periodic_table_exchange() {
    let mut placed = std::collections::HashSet::new();
    let mut count = 0;
    for (i, &(s, z, _, weight)) in ELEMENTS.iter().enumerate() {
        if z == 0 {
            continue;
        }
        assert_eq!(model::element(s), Some(i));
        assert!(!elements::NAMES[z].is_empty());
        let (col, row) = periodic::cell(z);
        assert!((1..=18).contains(&col) && (1..=9).contains(&row));
        assert!(placed.insert((col, row)));
        let entries = isotopes::nuclides(s);
        assert!(!entries.is_empty());
        count += entries.len();
        assert!(entries.windows(2).all(|w| w[0].0 < w[1].0));
        let mut d = Doc::default();
        d.add(Vec2::ZERO, s);
        assert_eq!(d.analyze().exact_mass().is_some(), weight > 0., "{s}");
        if weight == 0. {
            assert!(d.summary().1.contains("isotope"));
            assert!(d.analyze().peaks().is_none());
        }
        let mass_no = isotopes::principal(s).map_or(entries[0].0, |m| m.0);
        d.atoms[0].isotope = mass_no;
        assert!(d.analyze().exact_mass().is_some(), "{s}");
        let smi = d.smiles().unwrap();
        for copy in [
            Doc::parse(&d.cdxml(), "cdxml").unwrap(),
            Doc::from_cdx(&d.to_cdx().unwrap()).unwrap(),
            Doc::parse(&d.to_mol().unwrap(), "mol").unwrap(),
            Doc::parse(&d.to_sdf().unwrap(), "sdf").unwrap(),
            Doc::from_smiles(&smi).unwrap(),
            Doc::parse(&serde_json::to_string(&d).unwrap(), "bond").unwrap(),
        ] {
            assert_eq!(copy.atoms[0].e, s);
            assert_eq!(copy.atoms[0].isotope, mass_no);
            assert_eq!(copy.summary(), d.summary(), "{s}");
        }
    }
    assert_eq!(placed.len(), 118);
    assert_eq!(count, 3352);
}
#[test]
fn periodic_picker() {
    let mut e = Editor {
        doc: benzene(),
        ..Default::default()
    };
    e.selection.atoms = vec![0, 2];
    e.open_table();
    for (query, expected) in [
        ("fe", "Fe"),
        ("6", "C"),
        ("Co", "Co"),
        ("aluminum", "Al"),
        ("gold", "Au"),
        ("118", "Og"),
        ("cop", "Cu"),
    ] {
        e.periodic.query = query.into();
        assert!(e.periodic.search());
        assert_eq!(ELEMENTS[e.periodic.chosen].0, expected)
    }
    e.periodic.query = "NotAnElement".into();
    assert!(!e.periodic.search());
    for query in ["65Cu", "Cu-65", "copper-65"] {
        e.periodic.query = query.into();
        assert!(e.periodic.search());
        assert_eq!(e.periodic.isotope, 65);
        assert_eq!(ELEMENTS[e.periodic.chosen].0, "Cu");
    }
    for query in ["999Cu", "Cu-0", "65", "銅"] {
        e.periodic.query = query.into();
        assert_eq!(e.periodic.search(), query == "65");
    }
    e.periodic.query = "65Cu".into();
    assert!(e.periodic.search());
    e.use_element(true);
    assert_eq!(e.doc.atoms[0].isotope, 65);
    assert_eq!(e.doc.atoms[1].e, "C");
    assert_eq!(e.doc.atoms[2].e, "Cu");
    e.open_table();
    assert_eq!(e.periodic.isotope, 65);
    e.use_element(false);
    let p = vec2(250., 100.);
    let (d, _) = e.gesture(e.tool, p, p, false);
    assert_eq!(d.atoms.last().unwrap().composition_key(), "[65Cu]");
    e.history(true);
    assert_eq!(e.doc, benzene());
}
#[test]
fn extended_isotopic_analysis() {
    let d = Doc::from_smiles("[Fe+2].[Cl-].[Cl-]").unwrap();
    assert_eq!(d.summary().0, "Cl2Fe");
    assert!((d.analyze().mass - 126.745).abs() < 1e-7);
    assert_eq!(d.analyze().charge, 0);
    assert!(d.smiles().unwrap().contains("[Fe+2]"));
    let copper = Doc::from_smiles("[Cu]").unwrap().analyze();
    let peaks = copper.peaks().unwrap();
    assert_eq!(peaks.len(), 2);
    assert!((peaks[0].fraction - 0.6915).abs() < 1e-8);
    assert_eq!(isotopes::principal("Cu").unwrap().0, 63);
    assert!(isotopes::estimated("Og", 294));
    assert!(Doc::from_smiles("[999Au]").is_err());
    assert!(Doc::from_smiles("[R]").is_err());
}

#[test]
fn element_example() {
    let d = Doc::parse(include_str!("../examples/elements.smi"), "smi").unwrap();
    assert_eq!(d.analyze().formula(), "[197Au]Cl2[65Cu]FeXe");
    assert!((d.analyze().mass - 519.92935849).abs() < 1e-8);
}

#[test]
fn atom_state_exchange() {
    use model::Radical::*;
    for (s, h, state, formula) in [
        ("[OH]", 1, Doublet, "HO"),
        ("[CH3]", 3, Doublet, "CH3"),
        ("[NH2]", 2, Doublet, "H2N"),
        ("[H]", 0, Doublet, "H"),
        ("[O]", 0, None, "O"),
        ("[2H]", 0, Doublet, "[2H]"),
        ("[FeH2]", 2, None, "FeH2"),
        ("[CH2]", 2, None, "CH2"),
        ("C[CH2]", 2, Doublet, "C2H5"),
    ] {
        let d = Doc::from_smiles(s).unwrap();
        let i = d.atoms.len() - 1;
        assert_eq!(d.summary().0, formula, "{s}");
        assert!(d.analyze().warnings.is_empty());
        let mol = d.to_mol().unwrap();
        if s == "[OH]" {
            assert_eq!(&mol.lines().nth(4).unwrap()[48..51], "  1")
        }
        if s == "[H]" {
            assert_eq!(&mol.lines().nth(4).unwrap()[48..51], " 15")
        }
        for copy in [
            Doc::parse(&serde_json::to_string(&d).unwrap(), "bond").unwrap(),
            Doc::parse(&d.cdxml(), "cdxml").unwrap(),
            Doc::from_cdx(&d.to_cdx().unwrap()).unwrap(),
            Doc::parse(&mol, "mol").unwrap(),
            Doc::parse(&d.to_sdf().unwrap(), "sdf").unwrap(),
            Doc::from_smiles(&d.smiles().unwrap()).unwrap(),
        ] {
            assert_eq!(copy.atoms[i].radical, state, "{s}");
            assert_eq!(copy.atoms[i].fixed_h, Some(h), "{s}");
            assert_eq!(copy.summary(), d.summary(), "{s}");
        }
    }
}
#[test]
fn radical_multiplicity() {
    use model::Radical;
    for state in [Radical::Singlet, Radical::Doublet, Radical::Triplet] {
        let mut d = Doc::default();
        d.add(Vec2::ZERO, "C");
        d.atoms[0].radical = state;
        assert_eq!(
            d.summary().0,
            if state == Radical::Doublet {
                "CH3"
            } else {
                "CH2"
            }
        );
        assert_eq!(d.smiles().is_ok(), state == Radical::Doublet);
        for copy in [
            Doc::parse(&d.cdxml(), "cdxml").unwrap(),
            Doc::from_cdx(&d.to_cdx().unwrap()).unwrap(),
            Doc::parse(&d.to_mol().unwrap(), "mol").unwrap(),
        ] {
            assert_eq!(copy.atoms[0].radical, state);
            assert_eq!(copy.summary(), d.summary());
        }
    }
    let mut legacy = Doc::default();
    legacy.add(Vec2::ZERO, "C•");
    let mut d = Doc::parse(&serde_json::to_string(&legacy).unwrap(), "bond").unwrap();
    assert_eq!(d.atoms[0].e, "C");
    assert_eq!(d.atoms[0].radical, Radical::Doublet);
    d.atoms[0].fixed_h = Some(4);
    assert!(!d.analyze().warnings.is_empty());
    d.atoms[0].relabel("N");
    assert!(d.atoms[0].radical.absent() && d.atoms[0].fixed_h.is_none());
}
#[test]
fn expand_and_collapse() {
    for s in [
        "CCO",
        "c1ccccc1",
        "C=C",
        "C#N",
        "[NH4+]",
        "[CH3]",
        "[FeH2]",
        "[2H]O[2H]",
    ] {
        let d = Doc::from_smiles(s).unwrap();
        let explicit = d.expand_h(&[]).unwrap();
        assert_eq!(explicit.summary(), d.summary(), "{s}");
        assert_eq!(explicit.expand_h(&[]).unwrap(), explicit);
        assert_eq!(explicit.collapse_h(&[]), d, "{s}");
        assert!(explicit.validate().is_ok())
    }
    let mut e = Editor {
        doc: Doc::from_smiles("CCO").unwrap(),
        ..Default::default()
    };
    e.selection.atoms = vec![2];
    e.hydrogen_action(true);
    assert_eq!(e.doc.atoms.len(), 4);
    assert_eq!(e.doc.bonds.last(), Some(&Bond(2, 3, 1)));
    e.history(true);
    assert_eq!(e.doc.atoms.len(), 3);
    e.history(false);
    let mut d = e.doc;
    d.atoms[3].map = 42;
    assert_eq!(d.collapse_h(&[]), d);
    d.atoms[3].map = 0;
    d.bonds[2].2 = 4;
    assert_eq!(d.collapse_h(&[]), d);
}
#[test]
fn radical_example() {
    let d = Doc::parse(include_str!("../examples/radicals.smi"), "smi").unwrap();
    assert_eq!(d.atoms.iter().filter(|a| !a.radical.absent()).count(), 3);
    let img = d.raster(false, 2, true).unwrap();
    if let Ok(folder) = std::env::var("BONDPAPER_ATOM_TEST") {
        let dir = std::path::Path::new(&folder);
        img.save_png(dir.join("radicals.png")).unwrap();
        std::fs::write(dir.join("radicals.sdf"), d.to_sdf().unwrap()).unwrap();
        let other = Doc::parse(
            &std::fs::read_to_string(dir.join("independent.sdf")).unwrap(),
            "sdf",
        )
        .unwrap();
        assert_eq!(d.summary(), other.summary());
        for (a, b) in d.atoms.iter().zip(&other.atoms) {
            assert_eq!(a.radical, b.radical)
        }
    }
}

#[test]
fn invalid_and_ambiguous_h_counts() {
    let mut d = Doc::from_smiles("C").unwrap();
    d.atoms[0].fixed_h = Some(3);
    assert!(d.smiles().is_err() && d.to_mol().is_err());
    d.atoms[0].fixed_h = Some(6);
    assert!(d.expand_h(&[]).is_err());
    let xml = "<CDXML><page><n id='2' p='0 0' NumHydrogens='20'/></page></CDXML>";
    // R6-1: like ChemDraw, one impossible count does not reject the whole
    // file; the count is dropped and reported.
    let (read, skipped) = Doc::xml_report(xml).unwrap();
    assert_eq!(read.atoms[0].fixed_h, None);
    assert!(skipped.total() >= 1);
    let mol = Doc::from_smiles("[OH]").unwrap().to_mol().unwrap();
    assert!(Doc::parse(
        &mol.replace("M  RAD  1   1   2", "M  RAD  1   1   8"),
        "mol"
    )
    .is_err());
    let d = Doc::from_smiles("[CH3:1].[CH3:2]>>[CH3:1][CH3:2]").unwrap();
    let report = d.map_changes(0).unwrap();
    assert_eq!(
        report.iter().filter(|s| s.starts_with("Radical")).count(),
        2
    );
    assert_eq!(d.svg(false).matches("<circle ").count(), 2);
}

#[test]
fn numbering_series_and_scope() {
    use numbering::{Numbering, Series};
    let mut n = Numbering {
        series: Series::Upper,
        ..Default::default()
    };
    assert_eq!(n.label(27), "AA");
    n.series = Series::Lower;
    assert_eq!(n.label(52), "az");
    n.series = Series::Roman;
    assert_eq!(n.label(944), "CMXLIV");
    let mut d = Doc::from_smiles("CO.CC").unwrap();
    d.atoms[1].map = 23;
    d.atoms[0].number.set("X-I'".into());
    n.prefix = "X-".into();
    n.suffix = "'".into();
    n.reverse = true;
    n.restart = true;
    assert_eq!(n.assign(&mut d, &[1, 2, 3]), 3);
    assert_eq!(
        d.atoms
            .iter()
            .map(|a| a.number.text.as_str())
            .collect::<Vec<_>>(),
        ["X-I'", "X-II'", "X-II'", "X-I'"]
    );
    assert_eq!(d.atoms[1].map, 23);
    let mut d = d.expand_h(&[1]).unwrap();
    n.assign(&mut d, &[4]);
    assert!(d.atoms[4].number.empty());
    n.skip_h = false;
    n.assign(&mut d, &[4]);
    assert_eq!(d.collapse_h(&[]), d);
}
#[test]
fn number_editing_and_history() {
    let mut e = Editor {
        doc: benzene(),
        ..Default::default()
    };
    let p = e.doc.atoms[0].p;
    e.start_numbering();
    e.click_number(p, false);
    e.click_number(e.doc.atoms[1].p, false);
    let c = e.doc.label_positions(&e.doc.base_marks(false))[0].1;
    let (d, s) = e.select_drag(c, p + vec2(60., 0.), false);
    e.change(d);
    e.selection = s;
    e.transform(std::f32::consts::FRAC_PI_2, false);
    assert!((e.doc.atoms[0].number.offset.unwrap() - vec2(0., 60.)).length() < 0.01);
    e.copy();
    e.paste();
    assert_eq!(e.doc.atoms[6].number, e.doc.atoms[0].number);
    e.history(true);
    e.click_number(p, true);
    assert!(e.doc.atoms[0].number.empty());
    e.history(true);
    assert_eq!(e.doc.atoms[0].number.text, "1");
    e.start_numbering();
    e.click_number(p, true);
    e.selection.delete(&mut e.doc);
    assert_eq!(e.doc.atoms[0].number.text, "2");
}
#[test]
fn number_exchange() {
    let mut d = Doc::from_smiles("CCO").unwrap();
    d.atoms[0].number.set("2a".into());
    d.atoms[1].number.set("4b".into());
    d.atoms[1].number.hidden = true;
    assert!(!d.svg(false).contains(">4b<"));
    for x in [
        Doc::parse(&d.cdxml(), "cdxml").unwrap(),
        Doc::from_cdx(&d.to_cdx().unwrap()).unwrap(),
    ] {
        for (a, b) in d.atoms.iter().zip(x.atoms) {
            assert_eq!(a.number, b.number)
        }
    }
    d.atoms[1].number.set("3\u{2032}<&\"".into());
    // CDX strings switch to UTF-8 when Windows-1252 cannot hold them (WP-A).
    assert_eq!(
        Doc::from_cdx(&d.to_cdx().unwrap()).unwrap().atoms[1].number,
        d.atoms[1].number
    );
    assert_eq!(
        Doc::parse(&d.cdxml(), "cdxml").unwrap().atoms[1].number,
        d.atoms[1].number
    );
    let xml="<CDXML ShowAtomNumber='yes'><page><n id='2' p='0 0' AtomNumber='4'/><n id='3' p='50 0' AtomNumber='6' ShowAtomNumber='no'/></page></CDXML>";
    let x = Doc::parse(xml, "cdxml").unwrap();
    assert!(x.atoms[0].number.visible() && x.atoms[1].number.hidden);
    d.atoms[1].number.offset = Some(vec2(-300., 500.));
    assert_eq!(
        Doc::parse(&serde_json::to_string(&d).unwrap(), "bond").unwrap(),
        d
    );
    d.atoms[1].number.text = "x".repeat(65);
    assert!(d.validate().is_err());
}
#[test]
fn numbered_example() {
    let d = Doc::parse(include_str!("../examples/numbered.bond"), "bond").unwrap();
    assert_eq!(d.summary().0, "C7H6O2");
    let positions = d.label_positions(&d.base_marks(false));
    assert_eq!(positions.len(), 9);
    for (i, c) in positions {
        assert_eq!(d.label_hit(c).unwrap().0, i);
    }
    assert!(d.svg(false).contains(">3a<"));
    if let Ok(path) = std::env::var("BONDPAPER_NUMBER_SHEET") {
        d.raster(false, 2, true).unwrap().save_png(path).unwrap()
    }
}

#[test]
fn illustrated_fills() {
    let d = Doc::parse(include_str!("../examples/fills.bond"), "bond").unwrap();
    assert_eq!(
        Doc::parse(&serde_json::to_string(&d).unwrap(), "bond").unwrap(),
        d
    );
    let svg = d.svg(false);
    assert_eq!(svg.matches("fill-opacity=").count(), 13);
    assert_eq!(svg.matches(r##"fill="#f79268""##).count(), 4);
    assert!(svg.contains(r#"stroke="none""#));
    assert!(d.pdf(false).unwrap().starts_with(b"%PDF"));
    let img = d.raster(false, 2, true).unwrap();
    if let Ok(path) = std::env::var("BONDPAPER_FILL_SHEET") {
        img.save_png(path).unwrap()
    }
    for figure in &d.figures {
        for line in figure.paths() {
            let mut points = line.iter().map(|v| v.to_pos2()).collect::<Vec<_>>();
            *points.last_mut().unwrap() = points[0];
            let mesh = figures::fill_mesh(&points, Color32::BLUE);
            let area = |a: Vec2, b: Vec2| (a.x * b.y - a.y * b.x) * 0.5;
            let polygon = points
                .windows(2)
                .map(|p| area(p[0].to_vec2(), p[1].to_vec2()))
                .sum::<f32>()
                .abs();
            let triangles = mesh
                .indices
                .chunks_exact(3)
                .map(|tri| {
                    let p = |i: usize| mesh.vertices[tri[i] as usize].pos;
                    area(p(1) - p(0), p(2) - p(0)).abs()
                })
                .sum::<f32>();
            assert!(
                (triangles - polygon).abs() < 0.15,
                "{triangles} vs {polygon}"
            )
        }
    }
}
#[test]
fn polygon_vertex_gestures() {
    let mut e = Editor {
        edit_points: true,
        sides: 5,
        ..Default::default()
    };
    let (d, _) = e.gesture(
        Figure(figures::FigureKind::Polygon),
        vec2(-60., -60.),
        vec2(60., 60.),
        false,
    );
    e.change(d);
    e.select_all();
    e.transform(0.57, true);
    let original = e.doc.figures[0].world_vertices();
    assert_eq!(original.len(), 5);
    let p = (original[0] + original[1]) * 0.5;
    let (d, _) = e.select_drag(p, p, false);
    assert_eq!(d.figures[0].vertices.len(), 6);
    e.change(d);
    let (d, _) = e.select_drag(p, Vec2::ZERO, false);
    assert!(d.figures[0].world_vertices()[1].length() < 0.001);
    e.change(d);
    let (d, _) = e.select_drag(Vec2::ZERO, Vec2::ZERO, true);
    for (a, b) in d.figures[0].world_vertices().iter().zip(original) {
        assert!((*a - b).length() < 0.001)
    }
    e.change(d);
    e.history(true);
    assert_eq!(e.doc.figures[0].vertices.len(), 6);
    let mut invalid = e.doc;
    invalid.figures[0].vertices = vec![vec2(-1., -1.), vec2(1., 1.), vec2(1., -1.), vec2(-1., 1.)];
    assert!(invalid.validate().is_err());
}
#[test]
fn fills_and_order() {
    use figures::{Figure as Graphic, FigureKind::*, Pen};
    let mut e = Editor::default();
    for rgb in [[255, 0, 0], [0, 255, 0], [0, 0, 255]] {
        e.doc.figures.push(Graphic::new(
            Rectangle,
            vec2(-40., -40.),
            vec2(40., 40.),
            Pen {
                fill: rgb,
                filled: true,
                opacity: 100,
                ..Default::default()
            },
        ));
    }
    let pixel = |d: &Doc| d.raster(false, 1, true).unwrap().pixel(100, 100).unwrap();
    assert_eq!(pixel(&e.doc).blue(), 255);
    e.selection.figures = vec![0, 1];
    e.stack_figures(true);
    assert_eq!(e.selection.figures, [1, 2]);
    assert_eq!(pixel(&e.doc).green(), 255);
    assert!(matches!(
        editor::hit(&e.doc, Vec2::ZERO),
        editor::Hit::Graphic(2)
    ));
    e.stack_figures(false);
    assert_eq!(pixel(&e.doc).blue(), 255);
    e.doc.add(vec2(-20., 0.), "C");
    e.doc.add(vec2(20., 0.), "C");
    e.doc.link(0, 1, 1);
    assert!(pixel(&e.doc).blue() < 110);
    let legacy = Doc::parse(include_str!("../examples/illustrations.bond"), "bond").unwrap();
    // Old shapes stay hollow. Orbitals are left out: open orbitals are
    // opaque white like ChemDraw's (R8-O).
    let mut shapes = legacy.clone();
    shapes.figures.retain(|f| !f.kind.orbital());
    assert!(!shapes.svg(false).contains("fill-opacity"));
    assert!(!legacy.figures[1].touches(legacy.figures[1].center))
}

#[test]
fn names_and_props() {
    for n in ["Caffeine", "benzoic  acid", "Aspirin"] {
        let smi = names::lookup(n).expect(n);
        assert!(Doc::from_smiles(smi).is_ok(), "{n}");
    }
    let d = Doc::from_smiles(names::lookup("aspirin").unwrap()).unwrap();
    let p = d.props();
    assert_eq!((p.heavy, p.rings, p.donors), (13, 1, 1));
    assert_eq!(p.rotatable, 3);
    assert!(names::lookup("nonsense").is_none());
}
#[test]
fn every_name_parses() {
    let bad: Vec<_> = names::all().iter().filter(|(_, s)| Doc::from_smiles(s).is_err()).collect();
    assert!(bad.is_empty(), "{bad:?}");
}

#[test]
fn structure_to_name() {
    // Different atom order and Kekulé form must still match.
    for (smi, name) in [
        ("OC(=O)c1ccccc1OC(C)=O", "aspirin"),
        ("C1=CC=CC=C1", "benzene"),
        ("OCC", "ethanol"),
        ("O=C(C)C", "acetone"),
        ("CCCCCCCCCCCC", "dodecane"),
        ("C1CCCCCCCC1", "cyclononane"),
        ("O=C1N(C)C(=O)C2=C(N=CN2C)N1C", "caffeine"),
    ] {
        let d = Doc::from_smiles(smi).unwrap();
        assert_eq!(names::name_of(&d).as_deref(), Some(name), "{smi}");
    }
    // Outside the dictionary the systematic name is used.
    let d = Doc::from_smiles("CCCC(C)CCO").unwrap();
    assert_eq!(names::name_of(&d).as_deref(), Some("3-methylhexan-1-ol"));
    // Bridged systems get von Baeyer names since R4-1.
    let d = Doc::from_smiles("C1CC2CCC1C2").unwrap();
    assert_eq!(names::name_of(&d).as_deref(), Some("bicyclo[2.2.1]heptane"));
}

#[test]
fn lone_pairs_draw_and_round_trip() {
    let mut d = Doc::from_smiles("CO").unwrap();
    let o = d.atoms.iter().position(|a| a.e == "O").unwrap();
    let before = d.marks(false).iter().filter(|m| matches!(m, Mark::Dot(..))).count();
    d.atoms[o].lone_pairs = 2;
    let dots = d.marks(false).iter().filter(|m| matches!(m, Mark::Dot(..))).count();
    assert_eq!(dots, before + 4);
    let text = serde_json::to_string(&d).unwrap();
    let back: Doc = serde_json::from_str(&text).unwrap();
    assert_eq!(back.atoms[o].lone_pairs, 2);
    // Old files without the field still load.
    assert!(!serde_json::to_string(&Doc::from_smiles("C").unwrap()).unwrap().contains("lone_pairs"));
}
// ---- docstyle tests ----
#[test]
fn docstyle_acs_preset_scales_drawing() {
    use docstyle::*;
    use style::DrawingStyle;
    // Aspirin drawn at twice the model bond length, plus a caption and arrow.
    let mut d = Doc::from_smiles("CC(=O)Oc1ccccc1C(=O)O").unwrap();
    for a in &mut d.atoms {
        a.p *= 2.
    }
    d.arrows.push((vec2(300., 0.), vec2(400., 0.)).into());
    let arrow = (d.arrows[0].1 - d.arrows[0].0).length();
    assert!((mean_bond_length(&d).unwrap() - 2. * L).abs() < 0.5);
    let acs = preset("ACS Document 1996").unwrap();
    apply_preset(&mut d, acs);
    // Mean bond length normalised to L units, printing at exactly 14.4 pt.
    assert!((mean_bond_length(&d).unwrap() - L).abs() < 1e-3);
    assert!((mean_bond_pt(&d).unwrap() - 14.4).abs() < 1e-3);
    // Whole drawing scaled uniformly.
    assert!(((d.arrows[0].1 - d.arrows[0].0).length() - arrow * 0.5).abs() < 0.5);
    let s = d.style;
    // Strokes, spacing and labels print at the preset's point sizes.
    assert!((s.stroke * s.scale - 0.6).abs() < 1e-4);
    assert!((s.bold * s.scale - 2.0).abs() < 1e-4);
    assert!((s.hash * s.scale - 2.5).abs() < 1e-4);
    assert!((s.label * s.scale - 10.).abs() < 1e-4);
    assert!((s.spacing / L - 0.18).abs() < 1e-5);
    assert!(s.valid());
    assert!(acs.matches(&s));
    assert!(!preset("New Document").unwrap().matches(&s));
    // Ink and output options survive, and every preset yields a loadable style.
    assert_eq!(s.ink, DrawingStyle::default().ink);
    for p in PRESETS {
        let mut e = Doc::from_smiles("c1ccccc1").unwrap();
        apply_preset(&mut e, p);
        assert!(e.style.valid(), "{}", p.name);
        assert!((mean_bond_pt(&e).unwrap() - p.bond_pt).abs() < 1e-2);
        let back: Doc = serde_json::from_str(&serde_json::to_string(&e).unwrap()).unwrap();
        assert_eq!(back.style, e.style);
    }
    // The default preset is the unchanged legacy style.
    assert_eq!(preset("Bondpaper default").unwrap().style(DrawingStyle::default()), DrawingStyle::default());
    // Old files without the new style fields still load with legacy values.
    let old: DrawingStyle = serde_json::from_str(r#"{"stroke":1.8,"label":18}"#).unwrap();
    assert_eq!((old.scale, old.bold, old.hash), (1., 5., 0.));
}
#[test]
fn docstyle_hash_spacing_and_pdf_page() {
    use docstyle::*;
    use style::DrawingStyle;
    let mut d = Doc::default();
    d.add(vec2(0., 0.), "C");
    d.add(vec2(L, 0.), "C");
    d.link(0, 1, 9);
    let legacy = d.marks(false).len();
    apply_preset(&mut d, preset("ACS Document 1996").unwrap());
    // 48 units at 2.5 pt * 48/14.4 spacing = 5.76 intervals -> 6 intervals, 7 lines.
    assert_eq!(hash_count(&d.style, L, 6), 6);
    assert_eq!(d.marks(false).len(), legacy);
    assert_eq!(hash_count(&DrawingStyle::default(), 100., 6), 6);
    // A4 portrait: the drawing prints at the preset scale, centred on the page.
    let (page, k, offset) = layout(&d);
    assert_eq!(page, vec2(595.28, 841.89));
    assert!((k - 0.3).abs() < 1e-6);
    let rect = page_rect(&d);
    assert!((rect.width() * k - 595.28).abs() < 1e-2);
    let (lo, hi) = d.drawing_bounds();
    let mid = (lo + hi) * 0.5;
    assert!((rect.center().to_vec2() - mid).length() < 1e-2);
    assert!(offset.x > 0. && offset.y > 0.);
    d.style.landscape = true;
    assert_eq!(layout(&d).0, vec2(841.89, 595.28));
    d.style.paper = style::Paper::Drawing;
    let (page, k, _) = layout(&d);
    assert!((page.x - (hi.x - lo.x + 120.) * 0.3).abs() < 1e-3 && (k - 0.3).abs() < 1e-6);
    assert!(d.pdf(false).unwrap().starts_with(b"%PDF"));
}
#[test]
fn docstyle_settings_round_trip() {
    use docstyle::*;
    use style::DrawingStyle;
    let s = Settings {
        grid: false,
        snap: true,
        colors: false,
        preset: "ACS Document 1996".into(),
        last_folder: Some(std::path::PathBuf::from("C:/Molecules")),
        rulers: true,
        show_page: true,
        unit: Unit::In,
        ..Settings::default()
    };
    let json = serde_json::to_string(&s).unwrap();
    assert_eq!(serde_json::from_str::<Settings>(&json).unwrap(), s);
    // Missing keys fall back to defaults.
    let partial: Settings = serde_json::from_str(r#"{"grid":false}"#).unwrap();
    assert_eq!(partial, Settings { grid: false, ..Settings::default() });
    // File round trip in a private folder, and a corrupt file loads defaults.
    let dir = std::env::temp_dir().join(format!("bondpaper-settings-{}", std::process::id()));
    let path = dir.join("nested/settings.json");
    s.save_to(&path).unwrap();
    assert_eq!(Settings::load_from(&path), s);
    std::fs::write(&path, "{not json").unwrap();
    assert_eq!(Settings::load_from(&path), Settings::default());
    std::fs::remove_dir_all(&dir).unwrap();
    assert!(location().unwrap().ends_with("Bondpaper/settings.json"));
    // A preferred preset styles new documents.
    assert!(preset(&s.preset).unwrap().matches(&s.new_style()));
    assert_eq!(Settings::default().new_style(), DrawingStyle::default());
    // Without init (tests), prefs are the defaults and never touch disk.
    assert_eq!(prefs(), Settings::default());
    assert_eq!(new_doc(), Doc::default());
}
#[test]
fn docstyle_ruler_ticks() {
    use docstyle::*;
    // Two inches at 1 px/pt: 72 px per inch, majors each inch with 8 minors.
    let t = ruler_ticks(0., 144., 1., Unit::In);
    let majors: Vec<_> = t.iter().filter(|t| t.major).collect();
    assert_eq!(majors.len(), 3);
    assert_eq!(
        majors.iter().map(|t| t.label.clone().unwrap()).collect::<Vec<_>>(),
        ["0", "1", "2"]
    );
    assert!((majors[2].pt - 144.).abs() < 1e-3);
    assert_eq!(t.len(), 17);
    assert!((t[1].pt - 9.).abs() < 1e-3);
    // -1.06..2.12 cm at 2 px/pt: 56.7 px per cm, millimetre minors.
    let t = ruler_ticks(-30., 60., 2., Unit::Cm);
    let majors: Vec<_> = t.iter().filter(|t| t.major).collect();
    assert_eq!(
        majors.iter().map(|t| t.label.clone().unwrap()).collect::<Vec<_>>(),
        ["-1", "0", "1", "2"]
    );
    assert!((majors[2].pt - 72. / 2.54).abs() < 1e-3);
    assert!((t[1].pt - t[0].pt - 72. / 25.4).abs() < 1e-3);
    // Points zoomed out: majors every 100 pt, still at least 50 px apart.
    let t = ruler_ticks(0., 1000., 0.6, Unit::Pt);
    let majors: Vec<_> = t.iter().filter(|t| t.major).collect();
    assert_eq!(majors[1].label.as_deref(), Some("100"));
    assert!((majors[1].pt - majors[0].pt) * 0.6 >= 50.);
    // Degenerate input produces nothing.
    assert!(ruler_ticks(10., 0., 1., Unit::Cm).is_empty());
    assert!(ruler_ticks(0., 10., 0., Unit::Cm).is_empty());
}

// ---- props tests ----
mod props_tests {
    use super::*;
    use crate::chemprops::{atom_types, chem_props};
    fn p(smi: &str) -> crate::chemprops::ChemProps {
        chem_props(&Doc::from_smiles(smi).unwrap()).unwrap()
    }
    fn near(a: f64, b: f64, tol: f64) -> bool {
        (a - b).abs() <= tol
    }
    #[test]
    fn tpsa_published_values() {
        for (smi, want) in [
            ("CC(=O)Oc1ccccc1C(=O)O", 63.6),
            ("CCO", 20.23),
            ("c1ccccc1", 0.0),
            ("c1ccncc1", 12.89),
            ("c1cc[nH]c1", 15.79),
            ("CC(=O)N", 43.09),
            ("c1ccccc1[N+](=O)[O-]", 43.14),
        ] {
            let t = p(smi).tpsa;
            assert!(near(t, want, 0.06), "{smi}: {t}");
        }
        // S and P contributions only in the extended variant.
        let s = p("CSC");
        assert!(near(s.tpsa, 0., 1e-9) && near(s.tpsa_sp, 25.30, 1e-6));
    }
    #[test]
    fn crippen_logp_published_values() {
        for (smi, want) in [
            ("c1ccccc1", 1.6866),
            ("C1=CC=CC=C1", 1.6866),
            ("CCO", -0.0014),
            ("CC(=O)Oc1ccccc1C(=O)O", 1.3101),
            ("CC(=O)O", 0.0909),
            ("c1ccncc1", 1.0816),
            ("Oc1ccccc1", 1.3922),
            ("c1ccc2ccccc2c1", 2.8398),
        ] {
            let l = p(smi).logp;
            assert!(near(l, want, 0.005), "{smi}: {l}");
        }
        assert!(near(p("c1ccccc1").mr, 26.442, 0.01));
        assert!(near(p("CCO").mr, 12.7598, 0.01));
    }
    #[test]
    fn crippen_atom_types() {
        let t = atom_types(&Doc::from_smiles("CC(=O)Oc1ccccc1C(=O)O").unwrap());
        let mut got: Vec<&str> = t.into_iter().map(Option::unwrap).collect();
        got.sort_unstable();
        let mut want = vec![
            "C1", "C5", "O9", "O4", "C23", "C18", "C18", "C18", "C18", "C21", "C5", "O10", "O2",
        ];
        want.sort_unstable();
        assert_eq!(got, want);
        let t = atom_types(&Doc::from_smiles("Cc1ccccc1CN").unwrap());
        assert!(t.contains(&Some("C8")) && t.contains(&Some("C10")) && t.contains(&Some("N1")));
        let t = atom_types(&Doc::from_smiles("C=CC#N").unwrap());
        assert_eq!(t, vec![Some("C6"), Some("C6"), Some("C7"), Some("N9")]);
        let t = atom_types(&Doc::from_smiles("FC(Cl)(Br)I").unwrap());
        assert!(t.contains(&Some("C4")) && t.contains(&Some("I")));
    }
    #[test]
    fn lipinski_and_counts() {
        let a = p("CC(=O)Oc1ccccc1C(=O)O");
        assert_eq!((a.hbd, a.hba, a.rotatable, a.heavy), (1, 4, 3, 13));
        assert_eq!((a.rings, a.aromatic_rings, a.violations), (1, 1, 0));
        assert!(near(a.fsp3.unwrap(), 1. / 9., 1e-9));
        assert!(near(a.exact.unwrap(), 180.04226, 1e-4));
        assert!(near(a.mw, 180.159, 0.01));
        // Amide C–N is not rotatable; N-methylacetamide has none.
        assert_eq!(p("CC(=O)NC").rotatable, 0);
        assert_eq!(p("CCCC").rotatable, 1);
        let n = p("c1ccc2ccccc2c1");
        assert_eq!((n.rings, n.aromatic_rings), (2, 2));
        let c = p("C1CCCCC1");
        assert_eq!((c.rings, c.aromatic_rings, c.fsp3), (1, 0, Some(1.)));
        let caffeine = p("O=C1N(C)C(=O)C2=C(N=CN2C)N1C");
        assert_eq!((caffeine.hbd, caffeine.hba, caffeine.aromatic_rings), (0, 6, 2));
        let long = p(&"C".repeat(40));
        assert_eq!(long.violations, 2);
        let table = a.table();
        assert!(table.starts_with("Property\tValue\n") && table.contains("tPSA (N, O)\t63.60"));
    }
    #[test]
    fn explicit_hydrogens_fold_into_counts() {
        let mut d = Doc::default();
        let c = d.add(Vec2::ZERO, "C");
        for k in 0..4 {
            let h = d.add(Vec2::angled(k as f32) * L, "H");
            d.link(c, h, 1);
        }
        let x = chem_props(&d).unwrap();
        let y = p("C");
        assert!(near(x.logp, y.logp, 1e-9) && near(x.logp, 0.6361, 1e-4));
        assert_eq!((x.heavy, x.rotatable), (1, 0));
        assert!(chem_props(&Doc::default()).is_err());
    }
}

// ---- nmr tests ----
fn nmr_of(smi: &str) -> nmr::Spectrum {
    nmr::predict_all(&Doc::from_smiles(smi).unwrap())
}
fn near_peak(peaks: &[nmr::Peak], shift: f64, tol: f64) -> &nmr::Peak {
    peaks
        .iter()
        .find(|p| (p.shift - shift).abs() <= tol)
        .unwrap_or_else(|| panic!("no peak near {shift} in {peaks:?}"))
}

#[test]
fn nmr_ethanol_proton() {
    let s = nmr_of("CCO");
    assert_eq!(s.proton.len(), 3);
    let ch3 = near_peak(&s.proton, 1.2, 0.15);
    assert_eq!((ch3.count, ch3.multiplicity.as_str()), (3, "t"));
    let ch2 = near_peak(&s.proton, 3.7, 0.15);
    assert_eq!((ch2.count, ch2.multiplicity.as_str()), (2, "q"));
    let oh = s.proton.iter().find(|p| p.multiplicity == "br s").unwrap();
    assert_eq!(oh.count, 1);
    // Two carbons: CH2O near 58, CH3 near 18.
    assert_eq!(s.carbon.len(), 2);
    near_peak(&s.carbon, 58., 5.);
    near_peak(&s.carbon, 18., 4.);
}

#[test]
fn nmr_benzene_and_symmetry() {
    let s = nmr_of("c1ccccc1");
    assert_eq!(s.carbon.len(), 1);
    assert_eq!(s.carbon[0].count, 6);
    assert!((s.carbon[0].shift - 128.5).abs() < 1.);
    assert_eq!(s.proton.len(), 1);
    assert_eq!((s.proton[0].count, s.proton[0].multiplicity.as_str()), (6, "s"));
    assert!((s.proton[0].shift - 7.3).abs() < 0.1);
    // Toluene: CH3, ipso, ortho, meta and para carbons.
    let t = nmr_of("Cc1ccccc1");
    assert_eq!(t.carbon.len(), 5);
    near_peak(&t.carbon, 21.4, 2.);
    near_peak(&t.carbon, 137.9, 2.);
    near_peak(&t.carbon, 125.4, 1.5);
    let methyl = near_peak(&t.proton, 2.35, 0.15);
    assert_eq!((methyl.count, methyl.multiplicity.as_str()), (3, "s"));
    assert_eq!(t.proton.iter().map(|p| p.count).sum::<usize>(), 8);
}

#[test]
fn nmr_carbonyls() {
    let a = nmr_of("CC(C)=O");
    assert_eq!(a.carbon.len(), 2);
    let co = near_peak(&a.carbon, 206., 4.);
    assert_eq!(co.multiplicity, "C");
    let me = near_peak(&a.carbon, 30., 3.);
    assert_eq!((me.count, me.multiplicity.as_str()), (2, "CH3"));
    let h = near_peak(&a.proton, 2.15, 0.15);
    assert_eq!((h.count, h.multiplicity.as_str()), (6, "s"));
    // Acetaldehyde CHO is a quartet near 9.8; benzaldehyde near 10.
    let ald = nmr_of("CC=O");
    let cho = near_peak(&ald.proton, 9.8, 0.2);
    assert_eq!(cho.multiplicity, "q");
    near_peak(&ald.carbon, 200., 4.);
    near_peak(&nmr_of("O=Cc1ccccc1").carbon, 192., 3.);
    // Acetic acid OH and C=O, ethyl acetate ester signals.
    let acid = nmr_of("CC(=O)O");
    near_peak(&acid.proton, 11.5, 1.);
    near_peak(&acid.carbon, 177., 4.);
    let ester = nmr_of("CCOC(C)=O");
    let och2 = near_peak(&ester.proton, 4.1, 0.15);
    assert_eq!((och2.count, och2.multiplicity.as_str()), (2, "q"));
    near_peak(&ester.carbon, 171., 3.);
    near_peak(&ester.carbon, 60.5, 5.);
}

#[test]
fn nmr_alkyl_alkene_and_splitting() {
    // Isopropyl pattern: septet 1H, doublet 6H.
    let s = nmr_of("CC(C)Br");
    let ch = s.proton.iter().find(|p| p.count == 1).unwrap();
    assert_eq!(ch.multiplicity, "sept");
    let me = s.proton.iter().find(|p| p.count == 6).unwrap();
    assert_eq!(me.multiplicity, "d");
    // Isobutane carbons via Grant–Paul increments.
    let b = nmr_of("CC(C)C");
    near_peak(&b.carbon, 25.0, 2.);
    near_peak(&b.carbon, 24.5, 2.);
    // Propene alkene carbons and ethylene proton.
    let p = nmr_of("C=CC");
    near_peak(&p.carbon, 133.9, 2.);
    near_peak(&p.carbon, 115.9, 2.);
    assert!((nmr_of("C=C").proton[0].shift - 5.25).abs() < 0.05);
    // Pyridine alpha protons are deshielded.
    let py = nmr_of("c1ccncc1");
    assert_eq!(py.carbon.len(), 3);
    near_peak(&py.proton, 8.6, 0.1);
    near_peak(&py.carbon, 150., 2.);
    // Peak list text.
    let line = nmr::report(&nmr_of("CCO").proton, false);
    assert!(line.starts_with("1H NMR (predicted): δ 3.70 (q, 2H)"), "{line}");
}

// ---- stereo tests ----
mod stereo_tests {
    use super::*;
    use crate::stereo::Sub;
    use model::{Bond, L};
    // Screen angle in degrees (y points down, so -90 is straight up).
    fn at(deg: f32) -> Vec2 {
        Vec2::angled(deg.to_radians()) * L
    }
    /// 2-butanol centre: O at the top (bond kind `k`), ethyl lower right,
    /// methyl lower left, implicit H.
    fn butan_2_ol(k: u8) -> Doc {
        let mut d = Doc::default();
        let c = d.add(Vec2::ZERO, "C");
        let o = d.add(at(-90.), "O");
        let et = d.add(at(30.), "C");
        let et2 = d.add(at(30.) + at(-30.), "C");
        let me = d.add(at(150.), "C");
        d.bonds.push(Bond(c, o, k));
        d.bonds.push(Bond(c, et, 1));
        d.bonds.push(Bond(et, et2, 1));
        d.bonds.push(Bond(c, me, 1));
        d
    }
    #[test]
    fn bold_and_hollow_wedges_define_stereo() {
        // Bold (16) and hollow (15) wedges point up like a plain wedge, so R/S
        // is perceived, no "unspecified" warning appears, and Rotate 180°
        // keeps the configuration.
        for k in [15, 16] {
            let d = butan_2_ol(k);
            assert_eq!(d.stereo().centres, vec![(0, Some('R'))], "kind {k}");
            assert!(!crate::warnings::check(&d).iter().any(|w| w.key == "unspecified"));
            let mut e = crate::editor::Editor {
                doc: d,
                ..Default::default()
            };
            e.selection = crate::selection::Selection::all(&e.doc);
            e.exec(crate::commands::Cmd::Rotate180H, &eframe::egui::Context::default());
            assert_eq!(e.doc.stereo().centres, vec![(0, Some('R'))], "kind {k} rotated");
        }
    }
    #[test]
    fn butanol_r_and_s_from_wedges() {
        assert_eq!(butan_2_ol(4).stereo().centres, vec![(0, Some('R'))]);
        assert_eq!(butan_2_ol(5).stereo().centres, vec![(0, Some('S'))]);
        // Undefined when drawn flat.
        assert_eq!(butan_2_ol(1).stereo().centres, vec![(0, None)]);
        // The narrow end of the wedge must be the stereocentre.
        let mut d = butan_2_ol(4);
        d.bonds[0] = Bond(1, 0, 4);
        assert_eq!(d.stereo().centres, vec![(0, None)]);
    }
    #[test]
    fn explicit_hydrogen_hashed_away() {
        let mut d = butan_2_ol(1);
        let h = d.add(at(-30.) * 0.7, "H");
        d.bonds.push(Bond(0, h, 5));
        assert_eq!(d.stereo().centres, vec![(0, Some('R'))]);
        d.bonds.last_mut().unwrap().2 = 4;
        assert_eq!(d.stereo().centres, vec![(0, Some('S'))]);
    }
    #[test]
    fn alanine_l_is_s() {
        // NH2 wedge up, COOH lower left, CH3 lower right: counterclockwise.
        let mut d = Doc::default();
        let c = d.add(Vec2::ZERO, "C");
        let n = d.add(at(-90.), "N");
        let acid = d.add(at(150.), "C");
        let o1 = d.add(at(150.) + at(90.), "O");
        let o2 = d.add(at(150.) + at(210.), "O");
        let me = d.add(at(30.), "C");
        d.bonds.push(Bond(c, n, 4));
        d.bonds.push(Bond(c, acid, 1));
        d.bonds.push(Bond(acid, o1, 2));
        d.bonds.push(Bond(acid, o2, 1));
        d.bonds.push(Bond(c, me, 1));
        assert_eq!(
            d.cip_rank(c),
            Some(vec![Sub::Atom(n), Sub::Atom(acid), Sub::Atom(me), Sub::H])
        );
        assert_eq!(d.stereo().centres, vec![(c, Some('S'))]);
        d.bonds[0].2 = 5;
        assert_eq!(d.stereo().centres, vec![(c, Some('R'))]);
    }
    #[test]
    fn cip_duplicate_atoms_textbook_order() {
        // OH > vinyl > isopropyl > H (vinyl wins through its duplicated carbon).
        let d = Doc::from_smiles("OC(C=C)C(C)C").unwrap();
        assert_eq!(
            d.cip_rank(1),
            Some(vec![Sub::Atom(0), Sub::Atom(2), Sub::Atom(4), Sub::H])
        );
        // phenyl > ethynyl > tert-butyl > H
        let d = Doc::from_smiles("C(C(C)(C)C)(C#C)C1=CC=CC=C1").unwrap();
        assert_eq!(
            d.cip_rank(0),
            Some(vec![Sub::Atom(7), Sub::Atom(5), Sub::Atom(1), Sub::H])
        );
        // -CHO (O,O,H) > -CH2OH (O,H,H)
        let d = Doc::from_smiles("C(C=O)(CO)N").unwrap();
        assert_eq!(
            d.cip_rank(0),
            Some(vec![Sub::Atom(5), Sub::Atom(1), Sub::Atom(3), Sub::H])
        );
    }
    #[test]
    fn cip_isotope_rule() {
        let mut d = Doc::from_smiles("OCC").unwrap();
        let h = d.add(d.atoms[1].p + Vec2::new(0., L), "H");
        d.atoms[h].isotope = 2;
        d.bonds.push(Bond(1, h, 1));
        assert_eq!(
            d.cip_rank(1),
            Some(vec![Sub::Atom(0), Sub::Atom(2), Sub::Atom(h), Sub::H])
        );
        assert_eq!(d.stereo().centres, vec![(1, None)]);
    }
    #[test]
    fn ring_stereocentres() {
        assert!(Doc::from_smiles("CC1CCCCC1").unwrap().stereo().centres.is_empty());
        assert!(Doc::from_smiles("CC1CCC(O)CC1").unwrap().stereo().centres.is_empty());
        let ids: Vec<_> = Doc::from_smiles("CC1CCCC(O)C1")
            .unwrap()
            .stereo()
            .centres
            .iter()
            .map(|c| c.0)
            .collect();
        assert_eq!(ids, vec![1, 5]);
    }
    fn butene(up: bool) -> Doc {
        let mut d = Doc::default();
        let c2 = d.add(Vec2::ZERO, "C");
        let c3 = d.add(Vec2::new(L, 0.), "C");
        let c1 = d.add(at(-120.), "C");
        let c4 = d.add(Vec2::new(L, 0.) + if up { at(-60.) } else { at(60.) }, "C");
        d.bonds.push(Bond(c2, c3, 2));
        d.bonds.push(Bond(c2, c1, 1));
        d.bonds.push(Bond(c3, c4, 1));
        d
    }
    #[test]
    fn butene_e_and_z() {
        assert_eq!(butene(true).stereo().bonds, vec![(0, 'Z')]);
        assert_eq!(butene(false).stereo().bonds, vec![(0, 'E')]);
        assert!(butene(true).stereo().centres.is_empty());
        // Terminal and gem-disubstituted alkenes are not stereogenic.
        assert!(Doc::from_smiles("C=CC").unwrap().stereo().bonds.is_empty());
        assert!(Doc::from_smiles("CC=C(C)C").unwrap().stereo().bonds.is_empty());
        // Small-ring double bonds are skipped.
        assert!(Doc::from_smiles("C1=CCCCC1").unwrap().stereo().bonds.is_empty());
        // Wavy bond marks unknown geometry.
        let mut d = butene(true);
        d.bonds[2].2 = 7;
        assert!(d.stereo().bonds.is_empty());
    }
    #[test]
    fn e_z_uses_cip_not_chain() {
        // 1-chloro-2-methylbut-1-ene: Cl (top, C1) and ethyl (top, C2) on the same side -> Z.
        let mut d = Doc::default();
        let c1 = d.add(Vec2::ZERO, "C");
        let c2 = d.add(Vec2::new(L, 0.), "C");
        let cl = d.add(at(-120.), "Cl");
        let et = d.add(Vec2::new(L, 0.) + at(-60.), "C");
        let et2 = d.add(Vec2::new(L, 0.) + at(-60.) + at(0.), "C");
        let me = d.add(Vec2::new(L, 0.) + at(60.), "C");
        d.bonds.push(Bond(c1, c2, 2));
        d.bonds.push(Bond(c1, cl, 1));
        d.bonds.push(Bond(c2, et, 1));
        d.bonds.push(Bond(et, et2, 1));
        d.bonds.push(Bond(c2, me, 1));
        assert_eq!(d.stereo().bonds, vec![(0, 'Z')]);
        d.atoms[et2].p = d.atoms[me].p + at(0.);
        d.atoms[me].p = Vec2::new(L, 0.) + at(-60.);
        d.atoms[et].p = Vec2::new(L, 0.) + at(60.);
        assert_eq!(d.stereo().bonds, vec![(0, 'E')]);
    }
    #[test]
    fn fused_rings_stay_fast() {
        // Steroid skeleton (perhydrocyclopenta[a]phenanthrene): six ring-fusion centres.
        let d = Doc::from_smiles("C1CCC2C(C1)CCC1C2CCC2CCCC21").unwrap();
        let t = std::time::Instant::now();
        let s = d.stereo();
        assert!(t.elapsed().as_secs_f32() < 2.);
        assert_eq!(s.centres.len(), 6);
    }
    #[test]
    fn stereo_overlay_marks_stay_out_of_exports() {
        let d = butan_2_ol(4);
        let marks = d.stereo_marks(&d.stereo());
        assert!(marks
            .iter()
            .any(|m| matches!(m, Mark::Text(_, t, ..) if t == "(R)")));
        assert!(!d.svg(false).contains("(R)"));
        let mut view = stereo::StereoView::default();
        assert_eq!(view.marks(&d).len(), 1);
        assert_eq!(view.marks(&butene(false)).len(), 1);
    }
}

// ---- query tests ----
mod query_tests {
    use super::*;
    use crate::query::*;
    fn hits(smiles: &str, smarts: &str) -> usize {
        search(&Doc::from_smiles(smiles).unwrap(), smarts).unwrap().len()
    }
    #[test]
    fn smarts_functional_groups() {
        assert_eq!(hits("CC(=O)C", "[CX3]=O"), 1);
        assert_eq!(hits("CCO", "[CX3]=O"), 0);
        assert_eq!(hits("CCO", "[OH]"), 1);
        assert_eq!(hits("CC(=O)C", "[OH]"), 0);
        assert_eq!(hits("CC(=O)O", "[OH]"), 1);
        assert_eq!(hits("CC(=O)O", "C(=O)[OX2H1]"), 1);
        assert_eq!(hits("CCO", "[#6]"), 2);
        assert_eq!(hits("CCN", "[NX3;H2]"), 1);
        assert_eq!(hits("ClCCBr", "[F,Cl,Br,I]"), 2);
        assert_eq!(hits("C[N+](C)(C)C", "[N+]"), 1);
        assert_eq!(hits("C[N+](C)(C)C", "[#7;+1;D4]"), 1);
        assert_eq!(hits("CC#N", "C#N"), 1);
        assert_eq!(hits("CC=C", "C=C"), 1);
        assert_eq!(hits("CCC", "[!#1]~[!#1]"), 2);
    }
    #[test]
    fn smarts_aromatic_perception() {
        assert_eq!(hits("Cc1ccccc1", "c1ccccc1"), 1);
        assert_eq!(hits("C1CCCCC1", "c1ccccc1"), 0);
        assert_eq!(hits("C1=CCCC=C1", "c"), 0);
        assert_eq!(hits("Cc1ccccc1", "c"), 6);
        assert_eq!(hits("Cc1ccccc1", "[CH3]c"), 1);
        assert_eq!(hits("c1ccc2ccccc2c1", "c"), 10);
        assert_eq!(hits("c1ccncc1", "n1ccccc1"), 1);
        assert_eq!(hits("c1ccncc1", "a1aaaaa1"), 1);
        assert_eq!(hits("c1cc[nH]c1", "[nH]"), 1);
        assert_eq!(hits("c1ccoc1", "o1cccc1"), 1);
        assert_eq!(hits("C1=CCC=C1", "c"), 0); // cyclopentadiene
        assert_eq!(hits("Cc1ccccc1", "c:c"), 6);
        assert_eq!(hits("Cc1ccccc1", "c-c"), 0);
        assert_eq!(hits("Cc1ccccc1", "cc"), 6);
        // A drawn Kekulé benzene is perceived as aromatic.
        assert_eq!(search(&benzene(), "c1ccccc1").unwrap().len(), 1);
    }
    #[test]
    fn smarts_rings_and_recursion() {
        assert_eq!(hits("OC1CCCCC1", "[R]"), 6);
        assert_eq!(hits("OC1CCCCC1", "[R0]"), 1);
        assert_eq!(hits("OC1CCCCC1", "[r6]"), 6);
        assert_eq!(hits("OC1CCCCC1", "[r5]"), 0);
        assert_eq!(hits("OC1CCCCC1", "[x3]"), 0);
        assert_eq!(hits("c1ccc2ccccc2c1", "[R2]"), 2);
        assert_eq!(hits("c1ccc2ccccc2c1", "[x3]"), 2);
        assert_eq!(hits("C1CCCCC1", "C@C"), 6);
        assert_eq!(hits("CCCCCC", "C@C"), 0);
        assert_eq!(hits("CCCCCC", "C!@C"), 5);
        assert_eq!(hits("CC1CC1", "C-;!@C"), 1);
        assert_eq!(hits("CC(=O)C", "[$(*=O)]"), 1);
        assert_eq!(hits("CC(=O)C", "[C;!$(C=O)]"), 2);
        assert_eq!(hits("CC(=O)OC", "[$([OX2](C)C)]"), 1);
        assert_eq!(hits("C1CC1C(C)C", "C1CC1"), 1);
        assert_eq!(hits("CCO.CCN", "O.N"), 1);
        assert_eq!(hits("CCO", "[13C]"), 0);
    }
    #[test]
    fn smarts_parse_errors() {
        for bad in ["", "C(", "C)", "[C", "C1CC", "C=", "Xx", "[$(C]", "CC>>C", "[#200]"] {
            assert!(parse_smarts(bad).is_err(), "{bad}");
        }
        let p = parse_smarts("[C,N;!H0]-,=[#8]").unwrap();
        assert_eq!(p.atoms.len(), 2);
        assert_eq!(p.bonds.len(), 1);
        assert!(matches!(p.atoms[0], AExpr::And(_)));
        assert!(matches!(p.bonds[0].2, BExpr::Or(_)));
        assert_eq!(parse_smarts("[Cl]").unwrap().atoms[0], AExpr::Elem(17, Some(false)));
        assert_eq!(parse_smarts("[H]").unwrap().atoms[0], AExpr::Elem(1, None));
        assert_eq!(parse_smarts("[se]").unwrap().atoms[0], AExpr::Elem(34, Some(true)));
        assert_eq!(parse_smarts("Br").unwrap().atoms[0], AExpr::Elem(35, Some(false)));
    }
    #[test]
    fn drawn_queries_export_and_match() {
        // Acetaldehyde-like query C=O where C has exactly three substituents.
        let mut q = Doc::from_smiles("C=O").unwrap();
        let c = q.atoms.iter().position(|a| a.e == "C").unwrap();
        q.atoms[c].query = Some(Box::new(AtomQuery {
            substituents: Some(Count::Exactly(3)),
            ..Default::default()
        }));
        let s = to_smarts(&q, &[]).unwrap();
        assert!(s.contains("[#6;D3]") && s.contains("=[#8]"), "{s}");
        assert_eq!(hits("CC(=O)C", &s), 1);
        assert_eq!(hits("CC=O", &s), 0);
        // Element list and NOT list.
        let mut q = Doc::from_smiles("CO").unwrap();
        let o = q.atoms.iter().position(|a| a.e == "O").unwrap();
        q.atoms[o].query = Some(Box::new(AtomQuery {
            list: vec!["N".into(), "O".into()],
            ..Default::default()
        }));
        let s = to_smarts(&q, &[]).unwrap();
        assert_eq!(hits("CCN", &s), 1);
        assert_eq!(hits("CCO", &s), 1);
        assert_eq!(hits("CCS", &s), 0);
        q.atoms[o].query.as_mut().unwrap().not = true;
        let s = to_smarts(&q, &[]).unwrap();
        assert_eq!(hits("NCS", &s), 1); // C bonded to a non-N/O atom
        assert_eq!(hits("NCN", &s), 0);
        // Halogen X and heteroatom Q.
        q.atoms[o].query = Some(Box::new(AtomQuery {
            generic: Generic::Halogen,
            ..Default::default()
        }));
        let s = to_smarts(&q, &[]).unwrap();
        assert_eq!(hits("CCCl", &s), 1);
        assert_eq!(hits("CCO", &s), 0);
        q.atoms[o].query.as_mut().unwrap().generic = Generic::Hetero;
        let s = to_smarts(&q, &[]).unwrap();
        assert_eq!(hits("CCO", &s), 1);
        assert_eq!(hits("CCC", &s), 0);
        // Unsaturated carbon in propene, ring-only and aromatic properties.
        let mut q = Doc::from_smiles("C").unwrap();
        q.atoms[0].query = Some(Box::new(AtomQuery {
            unsaturated: Some(true),
            ..Default::default()
        }));
        let s = to_smarts(&q, &[]).unwrap();
        assert_eq!(hits("C=CC", &s), 2);
        q.atoms[0].query.as_mut().unwrap().unsaturated = Some(false);
        assert_eq!(hits("C=CC", &to_smarts(&q, &[]).unwrap()), 1);
        q.atoms[0].query = Some(Box::new(AtomQuery {
            aromatic: Some(true),
            hydrogens: Some(1),
            ..Default::default()
        }));
        assert_eq!(hits("Cc1ccccc1", &to_smarts(&q, &[]).unwrap()), 5);
        q.atoms[0].query = Some(Box::new(AtomQuery {
            ring: Some(RingQ::Chain),
            ..Default::default()
        }));
        assert_eq!(hits("CC1CC1", &to_smarts(&q, &[]).unwrap()), 1);
        // Drawn Kekulé benzene exports as aromatic SMARTS.
        let s = to_smarts(&benzene(), &[]).unwrap();
        assert_eq!(s.matches('c').count(), 6, "{s}");
        assert_eq!(hits("Cc1ccccc1", &s), 1);
        assert_eq!(hits("C1CCCCC1", &s), 0);
    }
    #[test]
    fn query_bonds() {
        assert_eq!(decode(encode(4, 0)), (4, 0));
        assert_eq!(encode(1, 0), 2);
        assert_eq!(decode(encode(0, 2)), (0, 2));
        for t in 0..8 {
            for topo in 0..3 {
                let k = encode(t, topo);
                assert!((1..=3).contains(&k) || is_query_bond(k));
                assert_eq!(decode(k), (t, topo));
            }
        }
        let mut q = Doc::from_smiles("CC").unwrap();
        q.bonds[0].2 = encode(4, 0); // single or double
        let s = to_smarts(&q, &[]).unwrap();
        assert_eq!(s, "[#6]-,=[#6]");
        assert_eq!(hits("CC", &s), 1);
        assert_eq!(hits("C=C", &s), 1);
        assert_eq!(hits("C#C", &s), 0);
        q.bonds[0].2 = encode(3, 1); // any, ring
        let s = to_smarts(&q, &[]).unwrap();
        assert_eq!(hits("CC1CC1", &s), 3);
        q.bonds[0].2 = encode(0, 2); // single, chain
        assert_eq!(hits("CC1CC1", &to_smarts(&q, &[]).unwrap()), 1);
        // Valence and implicit H use the nominal order.
        q.bonds[0].2 = encode(1, 1);
        assert_eq!(q.valences(), vec![2, 2]);
    }
    #[test]
    fn query_display_and_files() {
        let mut d = Doc::from_smiles("CCO").unwrap();
        let o = d.atoms.iter().position(|a| a.e == "O").unwrap();
        d.atoms[o].query = Some(Box::new(AtomQuery {
            list: vec!["C".into(), "N".into(), "O".into()],
            ring: Some(RingQ::Ring),
            ..Default::default()
        }));
        d.bonds[0].2 = encode(4, 0);
        let texts: Vec<String> = d
            .marks(false)
            .into_iter()
            .filter_map(|m| if let Mark::Text(_, t, ..) = m { Some(t) } else { None })
            .collect();
        assert!(texts.contains(&"[C,N,O]".to_string()), "{texts:?}");
        assert!(texts.contains(&"S/D".to_string()), "{texts:?}");
        assert!(texts.contains(&"Rg".to_string()), "{texts:?}");
        // The list atom shows no implicit hydrogens.
        assert!(!texts.contains(&"H".to_string()), "{texts:?}");
        assert!(d.svg(false).contains("S/D"));
        // Project round trip keeps queries; plain atoms omit the field.
        let text = serde_json::to_string(&d).unwrap();
        let back = Doc::parse(&text, "bond").unwrap();
        assert_eq!(back, d);
        assert!(!serde_json::to_string(&Doc::from_smiles("C").unwrap()).unwrap().contains("query"));
        assert!(d.smiles().is_err());
        assert!(d.cdxml().contains("ElementList=\"6 7 8\""));
        assert!(d.cdxml().contains("Order=\"1 2\""));
        // Unknown elements in a list are rejected on load.
        let bad = text.replace("\"N\"", "\"Zz\"");
        assert!(Doc::parse(&bad, "bond").is_err());
        assert_eq!(parse_list("c, n o").unwrap(), vec!["C", "N", "O"]);
        assert!(parse_list("C,Qq").is_err());
    }
}

// ---- iupac tests ----
fn iupac_name(smi: &str) -> String {
    iupac::name(&Doc::from_smiles(smi).unwrap()).unwrap_or_else(|| panic!("no name for {smi}"))
}
#[test]
fn iupac_structure_to_name() {
    for (smi, name) in [
        ("CCC(C)C", "2-methylbutane"),
        ("CCCC(CC)C(C)C", "3-ethyl-2-methylhexane"),
        // A drawn double bond has a geometry; ChemDraw cites it (R4-1).
        ("CC=CC", "(Z)-but-2-ene"),
        ("CCCC#C", "pent-1-yne"),
        ("CC(C)O", "propan-2-ol"),
        ("CCC(C)=O", "butan-2-one"),
        ("CC(C)CC(=O)O", "3-methylbutanoic acid"),
        ("CCOC(C)=O", "ethyl ethanoate"),
        ("CC(C)Cl", "2-chloropropane"),
        ("OC1CCCCC1", "cyclohexanol"),
        ("Cc1ccccc1C", "1,2-dimethylbenzene"),
        ("Cc1ccc(Cl)cc1", "1-chloro-4-methylbenzene"),
        ("CCCCCCCCCCCC", "dodecane"),
        ("C", "methane"),
        ("CC(C)(C)C", "2,2-dimethylpropane"),
        ("CC(C)CC(C)(C)C", "2,2,4-trimethylpentane"),
        ("CCC(CC)CC(C)CC", "3-ethyl-5-methylheptane"),
        ("CCCCC(CCC)C(C)C", "4-isopropyloctane"),
        ("CCCCC(CCCC)C(C)(C)C", "5-(tert-butyl)nonane"),
        ("C=CC=C", "buta-1,3-diene"),
        ("C=CCC#C", "pent-1-en-4-yne"),
        ("C=C", "ethene"),
        ("CC=O", "ethanal"),
        ("CC(C)CC=O", "3-methylbutanal"),
        ("OCCO", "ethane-1,2-diol"),
        ("OCC(O)CO", "propane-1,2,3-triol"),
        ("CC(C)(C)O", "2-methylpropan-2-ol"),
        ("OCCCl", "2-chloroethan-1-ol"),
        ("ClCCl", "dichloromethane"),
        ("ClC(Cl)Cl", "trichloromethane"),
        ("BrC(Cl)F", "bromochlorofluoromethane"),
        ("ClC=CCl", "(Z)-1,2-dichloroethene"),
        ("CC(=O)CC(C)=O", "pentane-2,4-dione"),
        ("CC(=O)CCC(=O)O", "4-oxopentanoic acid"),
        ("OC(=O)CC(O)=O", "propanedioic acid"),
        ("NCC(=O)O", "2-aminoethanoic acid"),
        ("CC(O)C(=O)O", "2-hydroxypropanoic acid"),
        ("CC(N)C", "propan-2-amine"),
        ("CNC", "N-methylmethanamine"),
        ("CCN(CC)CC", "N,N-diethylethanamine"),
        ("CC#N", "ethanenitrile"),
        ("CC(N)=O", "ethanamide"),
        ("CNC(C)=O", "N-methylethanamide"),
        ("CCCC(=O)OC", "methyl butanoate"),
        ("COC(=O)CC(=O)OC", "dimethyl propanedioate"),
        ("CC(=O)OC(C)C", "isopropyl ethanoate"),
        ("CCOCC", "ethoxyethane"),
        ("COCCO", "2-methoxyethan-1-ol"),
        ("O=C(O)CCC#N", "3-cyanopropanoic acid"),
        ("OC(=O)CCC(=O)OC", "4-methoxy-4-oxobutanoic acid"),
        ("C[N+](=O)[O-]", "nitromethane"),
        ("C1CCCCC1", "cyclohexane"),
        ("CC1CCCCC1", "methylcyclohexane"),
        ("C1=CCCCC1", "cyclohexene"),
        ("CC1=CCCCC1", "1-methylcyclohex-1-ene"),
        ("CC1C=CCCC1", "3-methylcyclohex-1-ene"),
        ("O=C1CCCCC1", "cyclohexanone"),
        ("O=C1C=CCCC1", "cyclohex-2-en-1-one"),
        ("CC1CCCC(O)C1", "3-methylcyclohexan-1-ol"),
        ("OC(=O)C1CCCCC1", "cyclohexanecarboxylic acid"),
        ("CC1CCC(CC1)C(O)=O", "4-methylcyclohexane-1-carboxylic acid"),
        ("Oc1ccc(Cl)cc1", "4-chlorophenol"),
        ("Nc1ccc(Br)cc1", "4-bromoaniline"),
        ("CNc1ccccc1", "N-methylaniline"),
        ("OC(=O)c1ccc(cc1)[N+](=O)[O-]", "4-nitrobenzoic acid"),
        ("COC(=O)c1ccccc1", "methyl benzoate"),
        ("Oc1ccccc1O", "benzene-1,2-diol"),
        ("OC(=O)c1ccc(cc1)C(O)=O", "benzene-1,4-dicarboxylic acid"),
        ("CCCCCCc1ccccc1", "hexylbenzene"),
        ("OCC1CCCCC1", "cyclohexylmethanol"),
        ("OCCc1ccccc1", "2-phenylethan-1-ol"),
        ("CC(=O)c1ccccc1", "1-phenylethan-1-one"),
        ("CC(=O)Oc1ccccc1", "phenyl ethanoate"),
        ("Cc1ccc(cc1)C(C)C", "1-isopropyl-4-methylbenzene"),
        ("ClCCc1ccccc1", "(2-chloroethyl)benzene"),
        ("C=Cc1ccccc1", "ethenylbenzene"),
        ("C=CCO", "prop-2-en-1-ol"),
        ("CC(C)=O", "propan-2-one"),
        ("OC(=O)CCc1ccc(O)cc1", "3-(4-hydroxyphenyl)propanoic acid"),
        ("CN(C)CCO", "2-(dimethylamino)ethan-1-ol"),
        ("COC(=O)C1CCC(CC1)C(O)=O", "4-(methoxycarbonyl)cyclohexane-1-carboxylic acid"),
        ("CC(=O)C1CCCCC1", "1-cyclohexylethan-1-one"),
        ("O=Cc1ccc(C=O)cc1", "benzene-1,4-dicarbaldehyde"),
        ("N#Cc1ccc(C)cc1", "4-methylbenzonitrile"),
        ("C=C1CCCCC1", "methylidenecyclohexane"),
        ("OCc1ccccc1Cl", "(2-chlorophenyl)methanol"),
        ("CC(=O)NCCC(=O)O", "3-(acetylamino)propanoic acid"),
    ] {
        assert_eq!(iupac_name(smi), name, "{smi}");
    }
    // Atom order and Kekule form do not matter.
    assert_eq!(iupac_name("C1=CC(=CC=C1C)Cl"), "1-chloro-4-methylbenzene");
    assert_eq!(iupac_name("CCC(C)(C)CC"), "3,3-dimethylpentane");
    // Unsupported: no carbon. (Fused rings, heterocycles and phosphanes
    // are named since R4-1; anhydrides and lactams since R5-2, as the
    // reference program names them.)
    assert_eq!(iupac::name(&Doc::from_smiles("O").unwrap()), None);
    assert_eq!(iupac_name("CC(=O)OC(C)=O"), "ethanoic anhydride");
    assert_eq!(iupac_name("O=C1CCCN1"), "pyrrolidin-2-one");
}
#[test]
fn iupac_name_to_structure() {
    let same = |name: &str, smi: &str| {
        let got = iupac::parse(name).unwrap_or_else(|| panic!("cannot parse {name}"));
        let a = Doc::from_smiles(&got).unwrap();
        let b = Doc::from_smiles(smi).unwrap();
        assert_eq!(a.analyze().formula(), b.analyze().formula(), "{name}");
        assert_eq!(iupac::name(&a), iupac::name(&b), "{name} -> {got}");
    };
    same("2-methylbutane", "CCC(C)C");
    same("3-ethyl-2-methylhexane", "CCCC(CC)C(C)C");
    same("but-2-ene", "CC=CC");
    same("pent-1-yne", "CCCC#C");
    same("propan-2-ol", "CC(C)O");
    same("butan-2-one", "CCC(C)=O");
    same("3-methylbutanoic acid", "CC(C)CC(=O)O");
    same("ethyl ethanoate", "CCOC(C)=O");
    same("ethyl acetate", "CCOC(C)=O");
    same("2-chloropropane", "CC(C)Cl");
    same("cyclohexanol", "OC1CCCCC1");
    same("1,2-dimethylbenzene", "Cc1ccccc1C");
    same("chloroacetic acid", "OC(=O)CCl");
    same("2-methylpropan-2-ol", "CC(C)(C)O");
    same("4-tert-butylphenol", "CC(C)(C)c1ccc(O)cc1");
    same("2,6-di-tert-butylphenol", "CC(C)(C)c1cccc(c1O)C(C)(C)C");
    same("1-(propan-2-yl)-4-methylbenzene", "Cc1ccc(cc1)C(C)C");
    same("N,N-dimethylethanamine", "CCN(C)C");
    same("propene", "CC=C");
    same("2-[(2-chloroethyl)amino]ethanol", "ClCCNCCO");
    same("prop-2-en-1-yl ethanoate", "CC(=O)OCC=C");
    same("allyl acetate", "CC(=O)OCC=C");
    same("(2-Chlorophenyl)Methanol", "OCc1ccccc1Cl");
    same("2-ethylhexanoic acid", "CCCCC(CC)C(O)=O");
    // The Insert dialog resolves names through names::lookup.
    let smi = names::lookup("3-ethyl-2-methylhexane").unwrap();
    assert_eq!(iupac_name(smi), "3-ethyl-2-methylhexane");
    assert!(std::ptr::eq(smi, names::lookup("3-ethyl-2-methylhexane").unwrap()));
    for bad in ["nonsense", "2-methyl", "cyclo", "pentane-6-ol", "1,1,1,1,1-pentamethylmethane", "hexa-1,2,3,4,5,6-hexaene"] {
        assert_eq!(iupac::parse(bad), None, "{bad}");
    }
}
#[test]
fn iupac_round_trip() {
    for smi in [
        "CCC(C)C", "CCCC(CC)C(C)C", "CC=CC", "CCCC#C", "CC(C)O", "CCC(C)=O", "CC(C)CC(=O)O",
        "CCOC(C)=O", "CC(C)Cl", "OC1CCCCC1", "Cc1ccccc1C", "Cc1ccc(Cl)cc1", "CCCCC(CCC)C(C)C",
        "CCCCC(CCCC)C(C)(C)C", "C=CCC#C", "OCC(O)CO", "CC(=O)CCC(=O)O", "CCN(CC)CC",
        "CNC(C)=O", "COC(=O)CC(=O)OC", "CC(=O)OC(C)C", "COCCO", "O=C(O)CCC#N",
        "OC(=O)CCC(=O)OC", "C[N+](=O)[O-]", "CC1=CCCCC1", "O=C1C=CCCC1", "CC1CCC(CC1)C(O)=O",
        "Nc1ccc(Br)cc1", "CNc1ccccc1", "OC(=O)c1ccc(cc1)[N+](=O)[O-]", "COC(=O)c1ccccc1",
        "Oc1ccccc1O", "OCC1CCCCC1", "CC(=O)c1ccccc1", "CC(=O)Oc1ccccc1", "ClCCc1ccccc1",
        "C=Cc1ccccc1", "OC(=O)CCc1ccc(O)cc1", "CN(C)CCO", "COC(=O)C1CCC(CC1)C(O)=O",
        "O=Cc1ccc(C=O)cc1", "C=C1CCCCC1", "OCc1ccccc1Cl", "CC(=O)NCCC(=O)O",
        "CC(C)(C)c1ccc(OC)cc1", "CCC(C)c1ccccc1", "CC(C)Cc1ccc(cc1)C(C)C(O)=O",
        "NC(=O)c1ccccc1", "CC(C)OC(=O)C(C)Br", "ClC1CCC(Cl)CC1", "OCC#CCO", "CC(C)=CC",
        "C#CC(C)(C)O", "CCOc1ccccc1", "OC(=O)C(F)(F)F", "CCCCCCCCCCCCCCCCCCCCCC",
        "CC(=O)C1=CCCC1", "CCN(C)C(=O)C", "O=C(O)C1CC1", "CC1(C)CC(=O)CC(C)(C)C1",
    ] {
        let d = Doc::from_smiles(smi).unwrap();
        let name = iupac::name(&d).unwrap_or_else(|| panic!("no name for {smi}"));
        let back = iupac::parse(&name).unwrap_or_else(|| panic!("cannot parse {name} ({smi})"));
        let d2 = Doc::from_smiles(&back).unwrap();
        assert_eq!(d.analyze().formula(), d2.analyze().formula(), "{name}");
        assert_eq!(iupac::name(&d2).as_deref(), Some(name.as_str()), "{smi} -> {name} -> {back}");
    }
}
#[test]
fn iupac_dictionary_first() {
    // Common names win, the systematic name fills the gaps.
    let d = Doc::from_smiles("CCOC(C)=O").unwrap();
    assert_eq!(names::name_of(&d).as_deref(), Some("ethyl acetate"));
    let d = Doc::from_smiles("CC(C)CC(=O)O").unwrap();
    assert_eq!(names::name_of(&d).as_deref(), Some("3-methylbutanoic acid"));
    // Explicit hydrogens are counted like implicit ones.
    let mut d = Doc::from_smiles("CC(C)Cl").unwrap();
    let h = d.add(Vec2::new(0., 60.), "H");
    d.link(1, h, 1);
    assert_eq!(iupac::name(&d).as_deref(), Some("2-chloropropane"));
}

// ---- sequence tests ----
mod sequence_tests {
    use crate::sequence::{self, Kind};
    use crate::model::Doc;
    fn full_formula(text: &str, kind: Kind) -> String {
        let seq = sequence::parse(text, kind).unwrap();
        let d = sequence::structure(&seq, kind).unwrap();
        let a = d.analyze();
        assert!(a.warnings.is_empty(), "{text}: {:?}", a.warnings);
        let b = sequence::composition(&seq, kind).unwrap();
        let s = Doc::from_smiles(&sequence::smiles(&seq, kind)).unwrap().analyze();
        assert_eq!(a.formula(), s.formula(), "{text}: SMILES assembly");
        assert_eq!(a.formula(), b.formula(), "{text}: incremental composition");
        assert!((a.mass - b.mass).abs() < 1e-6);
        a.formula()
    }
    #[test]
    fn dipeptide_gly_ala() {
        assert_eq!(full_formula("GA", Kind::Peptide), "C5H10N2O3");
        assert_eq!(full_formula("Gly-Ala", Kind::Peptide), "C5H10N2O3");
        let seq = sequence::parse("GA", Kind::Peptide).unwrap();
        let a = sequence::composition(&seq, Kind::Peptide).unwrap();
        assert!((a.mass - 146.146).abs() < 0.01, "{}", a.mass);
        assert!((a.exact_mass().unwrap() - 146.0691).abs() < 0.001);
    }
    #[test]
    fn tripeptides_and_all_residues() {
        assert_eq!(full_formula("Ala-Gly-Ser", Kind::Peptide), "C8H15N3O5");
        assert_eq!(full_formula("GGG", Kind::Peptide), "C6H11N3O4");
        // Each free amino acid against textbook formulas.
        for (c, f) in [
            ('A', "C3H7NO2"), ('R', "C6H14N4O2"), ('N', "C4H8N2O3"), ('D', "C4H7NO4"),
            ('C', "C3H7NO2S"), ('E', "C5H9NO4"), ('Q', "C5H10N2O3"), ('G', "C2H5NO2"),
            ('H', "C6H9N3O2"), ('I', "C6H13NO2"), ('L', "C6H13NO2"), ('K', "C6H14N2O2"),
            ('M', "C5H11NO2S"), ('F', "C9H11NO2"), ('P', "C5H9NO2"), ('S', "C3H7NO3"),
            ('T', "C4H9NO3"), ('W', "C11H12N2O2"), ('Y', "C9H11NO3"), ('V', "C5H11NO2"),
        ] {
            assert_eq!(full_formula(&c.to_string(), Kind::Peptide), f, "{c}");
        }
        // Met-enkephalin YGGFM, C27H35N5O7S, 573.66 g/mol.
        assert_eq!(full_formula("YGGFM", Kind::Peptide), "C27H35N5O7S");
        let seq = sequence::parse("Tyr-Gly-Gly-Phe-Met", Kind::Peptide).unwrap();
        let m = sequence::composition(&seq, Kind::Peptide).unwrap().mass;
        assert!((m - 573.66).abs() < 0.05, "{m}");
    }
    #[test]
    fn nucleic_acids() {
        // Nucleosides: dA C10H13N5O3, dT C10H14N2O5, dG C10H13N5O4, uridine C9H12N2O6.
        assert_eq!(full_formula("A", Kind::Dna), "C10H13N5O3");
        assert_eq!(full_formula("T", Kind::Dna), "C10H14N2O5");
        assert_eq!(full_formula("G", Kind::Dna), "C10H13N5O4");
        assert_eq!(full_formula("C", Kind::Dna), "C9H13N3O4");
        assert_eq!(full_formula("U", Kind::Rna), "C9H12N2O6");
        assert_eq!(full_formula("A", Kind::Rna), "C10H13N5O4");
        // dApdTpdG with free 5'/3' hydroxyls: sum − 2 H2O + 2 H3PO4 − 2 H2O.
        assert_eq!(full_formula("ATG", Kind::Dna), "C30H38N12O16P2");
        assert_eq!(full_formula("aug", Kind::Rna), "C29H36N12O19P2");
    }
    #[test]
    fn three_letter_parsing() {
        let p = |s| sequence::parse(s, Kind::Peptide);
        assert_eq!(p("Ala-Gly-Ser").unwrap(), vec!['A', 'G', 'S']);
        assert_eq!(p("H-ala-GLY-Trp-OH").unwrap(), vec!['A', 'G', 'W']);
        assert_eq!(p("AlaGlySer").unwrap(), vec!['A', 'G', 'S']);
        assert_eq!(p("ags w").unwrap(), vec!['A', 'G', 'S', 'W']);
        assert_eq!(sequence::three_letter_string(&['A', 'G', 'S']), "Ala-Gly-Ser");
        assert!(p("Ala-Xyz").unwrap_err().contains("Xyz"));
        assert!(p("Ala--Gly").is_err());
    }
    #[test]
    fn invalid_letters_rejected() {
        assert!(sequence::parse("GABX", Kind::Peptide).unwrap_err().contains("position 3"));
        assert!(sequence::parse("GAZ", Kind::Peptide).is_err());
        assert!(sequence::parse("ATGU", Kind::Dna).is_err());
        assert!(sequence::parse("AUGT", Kind::Rna).is_err());
        assert!(sequence::parse("AT-G", Kind::Dna).is_err());
        assert!(sequence::parse("   ", Kind::Peptide).is_err());
    }
    #[test]
    fn helm_export() {
        let s = sequence::parse("Ala-Gly-Ser", Kind::Peptide).unwrap();
        assert_eq!(sequence::helm(&s, Kind::Peptide), "PEPTIDE1{A.G.S}$$$$");
        let s = sequence::parse("AU", Kind::Rna).unwrap();
        assert_eq!(sequence::helm(&s, Kind::Rna), "RNA1{R(A)P.R(U)}$$$$");
        let s = sequence::parse("AT", Kind::Dna).unwrap();
        assert_eq!(sequence::helm(&s, Kind::Dna), "RNA1{[dR](A)P.[dR](T)}$$$$");
    }
    #[test]
    fn beads_and_long_chains() {
        let text: String = "ACDEFGHIKLMNPQRSTVWY".repeat(5);
        let seq = sequence::parse(&text, Kind::Peptide).unwrap();
        // Too large for a full-atom drawing, but composition and beads still work.
        assert!(sequence::structure(&seq, Kind::Peptide).unwrap_err().contains("bead"));
        let a = sequence::composition(&seq, Kind::Peptide).unwrap();
        assert!(a.formula().starts_with("C535H"), "{}", a.formula());
        let d = sequence::beads(&seq, Kind::Peptide, 10);
        let circles = d.figures.iter().filter(|f| f.kind == crate::figures::FigureKind::Ellipse);
        assert_eq!(circles.count(), 100);
        assert_eq!(d.figures.len(), 199);
        assert!(d.figures.iter().all(|f| f.valid()));
        assert!(d.notes.iter().all(|n| n.valid()));
        // Serpentine: bead 10 sits under bead 9.
        assert_eq!(sequence::bead_center(10, 10).x, sequence::bead_center(9, 10).x);
        // Bead diagrams survive project round trips and export to SVG.
        let back: Doc = serde_json::from_str(&serde_json::to_string(&d).unwrap()).unwrap();
        assert_eq!(back, d);
        assert!(d.svg(false).contains(">W<"));
        // A 20-residue peptide still builds as atoms.
        let seq = sequence::parse(&text[..20], Kind::Peptide).unwrap();
        let full = sequence::structure(&seq, Kind::Peptide).unwrap();
        assert_eq!(full.groups().len(), 1);
    }
    #[test]
    fn insert_drawing_is_undoable() {
        let mut ed = crate::Editor {
            doc: Doc::from_smiles("CCO").unwrap(),
            ..Default::default()
        };
        let seq = sequence::parse("GA", Kind::Peptide).unwrap();
        ed.insert_drawing(sequence::structure(&seq, Kind::Peptide).unwrap());
        assert_eq!(ed.doc.groups().len(), 2);
        assert_eq!(ed.selection.atoms.len(), 10);
        ed.history(true);
        assert_eq!(ed.doc.atoms.len(), 3);
    }
    fn check_geometry(text: &str, kind: Kind) {
        let seq = sequence::parse(text, kind).unwrap();
        let d = sequence::structure(&seq, kind).unwrap();
        for b in &d.bonds {
            let l = (d.atoms[b.0].p - d.atoms[b.1].p).length();
            assert!((l - crate::model::L).abs() < 0.03 * crate::model::L, "{text}: bond {b:?} length {l}");
        }
        for i in 0..d.atoms.len() {
            for j in 0..i {
                if d.find(i, j).is_none() {
                    let l = (d.atoms[i].p - d.atoms[j].p).length();
                    assert!(l > 0.7 * crate::model::L, "{text}: atoms {i} {j} {} {} only {l} apart", d.atoms[i].e, d.atoms[j].e);
                }
            }
        }
    }
    #[test]
    fn full_structures_have_clean_geometry() {
        for c in "ACDEFGHIKLMNPQRSTVWY".chars() {
            check_geometry(&format!("G{c}G"), Kind::Peptide);
            check_geometry(&format!("{c}{c}{c}{c}"), Kind::Peptide);
        }
        for t in ["WYFHWPWRKY", "GPPGPPGPP", "PWPYPFPHPR", "YPWWPY", "PPPPPP", "WPRPYPW", "CRPWHPQGLAKS"] {
            check_geometry(t, Kind::Peptide);
        }
        check_geometry("ACGTTGCA", Kind::Dna);
        check_geometry("ACGUUGCA", Kind::Rna);
    }
}

// ---- tlc tests ----
#[test]
fn tlc_rf_coordinate_mapping() {
    use tlc::Plate;
    let plate = Plate::new(vec2(10., 20.), 3);
    // 200 tall, origin 24 above bottom (y = 196), front 20 below top (y = 40).
    assert_eq!(plate.origin_y(), 196.);
    assert_eq!(plate.front_y(), 40.);
    assert_eq!(plate.y_for(0.), 196.);
    assert_eq!(plate.y_for(1.), 40.);
    assert!((plate.y_for(0.5) - 118.).abs() < 1e-4);
    assert!((plate.y_for(0.25) - 157.).abs() < 1e-4);
    for rf in [0., 0.1, 0.33, 0.5, 0.72, 1.] {
        assert!((plate.rf_at(plate.y_for(rf)) - rf).abs() < 1e-5);
    }
    // Outside the developed region clamps.
    assert_eq!(plate.rf_at(500.), 0.);
    assert_eq!(plate.rf_at(-500.), 1.);
    // Lanes are evenly spaced across the plate width (3 * 40 + 16 = 136).
    assert!((plate.lane_x(0) - (10. + 136. / 6.)).abs() < 1e-4);
    assert!((plate.lane_x(2) - (10. + 136. * 5. / 6.)).abs() < 1e-4);
    // Rf = spot distance / solvent front distance.
    assert_eq!(tlc::rf(2.1, 6.0).map(|v| (v * 1000.).round()), Some(350.));
    assert_eq!(tlc::rf(7., 6.), None);
    assert_eq!(tlc::rf(1., 0.), None);
}
#[test]
fn tlc_serde_round_trip_and_old_docs() {
    let mut d = Doc::from_smiles("CCO").unwrap();
    let mut plate = tlc::Plate::new(vec2(100., -50.), 2);
    plate.add_spot(0, 0.42);
    plate.add_spot(1, 0.8);
    plate.lanes[1].spots[0].tail = 0.3;
    plate.solvent = "Hexane/EtOAc 3:1".into();
    d.plates.push(plate);
    let text = serde_json::to_string(&d).unwrap();
    let back = Doc::parse(&text, "bond").unwrap();
    assert_eq!(back, d);
    // Documents without plates neither write nor need the field.
    let plain = Doc::from_smiles("CCO").unwrap();
    let text = serde_json::to_string(&plain).unwrap();
    assert!(!text.contains("plates"));
    let old = r#"{"atoms":[{"p":[0.0,0.0],"e":"C","q":0}],"bonds":[],"notes":[],"arrows":[]}"#;
    let d = Doc::parse(old, "bond").unwrap();
    assert!(d.plates.is_empty());
    // Partial plate records fall back to defaults; corrupt ones are rejected.
    let partial = r#"{"atoms":[],"bonds":[],"notes":[],"arrows":[],"plates":[{"p":[0.0,0.0],"lanes":[{"spots":[{"rf":0.6}]}]}]}"#;
    let d = Doc::parse(partial, "bond").unwrap();
    assert_eq!(d.plates[0].lanes[0].spots[0].size, 6.);
    let bad = r#"{"atoms":[],"bonds":[],"notes":[],"arrows":[],"plates":[{"lanes":[{"spots":[{"rf":1.5}]}]}]}"#;
    assert!(Doc::parse(bad, "bond").is_err());
}
#[test]
fn tlc_marks_count_and_export() {
    let mut d = Doc::default();
    let mut plate = tlc::Plate::new(Vec2::ZERO, 2);
    plate.add_spot(0, 0.3);
    plate.add_spot(0, 0.7);
    plate.add_spot(1, 0.5);
    plate.lanes[1].spots[0].tail = 0.2;
    d.plates.push(plate.clone());
    // frame, origin, front, 2 origin ticks, 3 spots, 1 streak, 3 Rf labels, 2 lane labels.
    assert_eq!(plate.marks().len(), 3 + 2 + 3 + 1 + 3 + 2);
    assert_eq!(d.base_marks(false).len(), 14);
    plate.rf_labels = false;
    plate.origin_marks = false;
    plate.lane_labels = false;
    plate.solvent = "DCM".into();
    assert_eq!(plate.marks().len(), 3 + 3 + 1 + 1);
    let svg = d.svg(false);
    assert!(svg.contains(">0.30<") && svg.contains(">0.70<") && svg.contains(">0.50<"));
    assert!(svg.contains("stroke-dasharray"));
    // The plate is inside the exported bounds.
    let (lo, hi) = d.bounds();
    assert_eq!((lo, hi), (Vec2::ZERO, plate.size));
    assert!(d.raster(false, 1, true).is_ok());
}
#[test]
fn tlc_hit_drag_and_erase() {
    let mut e = Editor::default();
    e.insert_plate(2);
    assert_eq!(e.doc.plates.len(), 1);
    let mut d = e.doc.clone();
    d.plates[0].add_spot(0, 0.25);
    e.change(d);
    let plate = &e.doc.plates[0];
    let spot = plate.spot_pos(0, 0);
    assert_eq!(e.doc.plate_spot_at(spot), Some((0, 0, 0)));
    // Dragging the spot upward by half the developed distance adds 0.5 to Rf.
    let span = plate.origin_y() - plate.front_y();
    let (d, _) = e.select_drag(spot, spot + vec2(13., -span * 0.5), false);
    assert!((d.plates[0].lanes[0].spots[0].rf - 0.75).abs() < 1e-3);
    assert_eq!(d.plates[0].p, e.doc.plates[0].p);
    // Dragging the plate body moves the plate.
    let body = e.doc.plates[0].p + vec2(4., 6.);
    let (d, _) = e.select_drag(body, body + vec2(30., 10.), false);
    assert_eq!(d.plates[0].p, e.doc.plates[0].p + vec2(30., 10.));
    // Right-click erase removes the spot first, then the plate.
    let (d, _) = e.gesture(editor::Tool::Erase, spot, spot, false);
    assert!(d.plates[0].lanes[0].spots.is_empty());
    e.change(d);
    let (d, _) = e.gesture(editor::Tool::Erase, spot, spot, false);
    assert!(d.plates.is_empty());
    // Lanes widen and shrink the plate by one lane pitch.
    let mut p = tlc::Plate::new(Vec2::ZERO, 3);
    let w = p.size.x;
    p.add_lane();
    assert_eq!(p.lanes.len(), 4);
    assert!((p.size.x - w * 4. / 3.).abs() < 1e-3);
    p.remove_lane(0);
    assert_eq!(p.lanes.len(), 3);
    assert!((p.size.x - w).abs() < 1e-3);
}
// ---- review regression tests ----
mod review_tests {
    use super::*;
    use std::time::Instant;
    fn smi(s: &str) -> Doc {
        Doc::parse(s, "smi").unwrap()
    }
    /// Every feature module must cope with odd drawings without panicking.
    #[test]
    fn features_survive_odd_drawings() {
        let mut docs: Vec<Doc> = vec![];
        for s in [
            include_str!("../examples/arrows.bond"),
            include_str!("../examples/captions.bond"),
            include_str!("../examples/fills.bond"),
            include_str!("../examples/illustrations.bond"),
            include_str!("../examples/linked.bond"),
            include_str!("../examples/numbered.bond"),
            include_str!("../examples/steps.bond"),
        ] {
            docs.push(Doc::parse(s, "bond").unwrap());
        }
        docs.push(Doc::parse(include_str!("../examples/reaction.cdxml"), "cdxml").unwrap());
        for s in [
            "[Fe+2].[Cl-].[Cl-].[65Cu].[Xe].[197Au]", "[13CH3]C(Cl)(Br)[18OH]", "[CH3].[OH].[NH2].[FeH2]",
            "[H]", "[H][H]", "C=C=C", "[N-]=[N+]=[N-]", "FS(F)(F)(F)(F)F", "C12C3C4C1C5C2C3C45",
            "C1C2CC3CC1CC(C2)C3", "C1CCC2(CC1)CCCC2", "C1=CC=CC=CC=C1", "C[Mg]Br", "B(O)(O)O",
        ] {
            docs.push(smi(s));
        }
        let mut d = Doc::default();
        docs.push(d.clone());
        d.add(Vec2::ZERO, "C");
        d.add(Vec2::ZERO, "C");
        d.link(0, 1, 1);
        d.bonds.push(Bond(0, 0, 1));
        docs.push(d);
        let mut d = Doc::default();
        for k in 0..5 {
            d.add(vec2(k as f32 * L, 0.), ["C", "R", "*", "C•", "[N,O]"][k]);
        }
        for k in 0..4 {
            d.link(k, k + 1, [1, 4, 5, 7][k]);
        }
        docs.push(d);
        for d in &docs {
            let _ = d.stereo();
            let _ = nmr::predict_all(d);
            let _ = chemprops::chem_props(d);
            let _ = iupac::name(d);
            if let Ok(s) = query::to_smarts(d, &[]) {
                if let Ok(p) = query::parse_smarts(&s) {
                    let _ = query::find(&p, &query::Target::new(d), None, 10);
                }
            }
            let _ = d.svg(true);
            let _ = docstyle::layout(d);
        }
        for s in ["", "(((", "999-methyldecane", "propan--ol", "ééé-éthane", "18446744073709551617-chlorohexane"] {
            assert_eq!(iupac::parse(s), None, "{s}");
        }
    }
    /// The NMR window caches its prediction and finds rings without a
    /// whole-drawing search per bond.
    #[test]
    fn nmr_cached_and_linear_rings() {
        let d = smi("CC(=O)Oc1ccccc1C(=O)O");
        let ids: Vec<usize> = (0..d.atoms.len()).collect();
        let mut panel = nmr::NmrPanel::default();
        let first = panel.spectrum(&d, &ids);
        assert_eq!(first, nmr::predict(&d, &ids));
        assert_eq!(panel.spectrum(&d, &ids), first);
        let other = smi("CCO");
        let ids2: Vec<usize> = (0..other.atoms.len()).collect();
        assert_eq!(panel.spectrum(&other, &ids2), nmr::predict(&other, &ids2));
        // Rings are still perceived in fused systems.
        let naph = nmr::predict_all(&smi("c1ccc2ccccc2c1"));
        assert_eq!(naph.carbon.len(), 3);
    }
    /// Query drawings have no single structure: no name, properties or spectrum.
    #[test]
    fn query_drawings_not_estimated() {
        let mut d = smi("CCO");
        assert!(chemprops::chem_props(&d).is_ok());
        assert!(names::name_of(&d).is_some());
        d.atoms[2].query = Some(Box::new(query::AtomQuery {
            list: vec!["O".into(), "N".into()],
            ..Default::default()
        }));
        assert!(chemprops::chem_props(&d).is_err());
        assert_eq!(names::name_of(&d), None);
        assert_eq!(iupac::name(&d), None);
        assert!(nmr::predict_all(&d).proton.is_empty());
        let mut d = smi("CCC");
        d.bonds[0].2 = query::encode(4, 0);
        assert!(chemprops::chem_props(&d).is_err());
        assert_eq!(iupac::name(&d), None);
    }
    /// Recursive SMARTS share one step budget, so a failing `$()` on a large
    /// mesh cannot multiply the search time by the number of atoms.
    #[test]
    fn recursive_smarts_bounded() {
        let mut d = Doc::default();
        let n = 16;
        for y in 0..n {
            for x in 0..n {
                let i = d.add(vec2(x as f32 * L, y as f32 * L), "C");
                if x > 0 {
                    d.link(i - 1, i, 1);
                }
                if y > 0 {
                    d.link(i - n, i, 1);
                }
            }
        }
        let p = query::parse_smarts("[$(*~*~*~*~*~*~*~*~*~*~*~*~*~*~*~[Xe])]").unwrap();
        let t = Instant::now();
        let found = query::find(&p, &query::Target::new(&d), None, 10);
        assert!(found.is_empty());
        assert!(t.elapsed().as_secs() < 20, "{:?}", t.elapsed());
        // A fresh search gets a fresh budget.
        let p = query::parse_smarts("[$(C~C)]").unwrap();
        assert_eq!(query::find(&p, &query::Target::new(&d), None, 1000).len(), n * n);
    }
    /// Applying a document preset rescales TLC plates with the drawing.
    #[test]
    fn preset_scales_plates() {
        let mut d = smi("CCCC");
        let k = 2.;
        for a in &mut d.atoms {
            a.p *= k
        }
        d.plates.push(tlc::Plate::new(vec2(300., 0.), 2));
        let before = d.plates[0].clone();
        let (lo, hi) = d.bounds();
        let c = (lo + hi) * 0.5;
        docstyle::apply_preset(&mut d, docstyle::preset("ACS Document 1996").unwrap());
        let m = docstyle::mean_bond_length(&d).unwrap();
        assert!((m - L).abs() < 1e-3);
        let p = &d.plates[0];
        assert!(p.valid());
        assert!((p.size.x - before.size.x / k).abs() < 1e-3);
        assert!((p.p - (c + (before.p - c) / k)).length() < 1e-3);
    }
    /// Formats that cannot hold TLC plates refuse instead of dropping them.
    #[test]
    fn plates_not_silently_dropped() {
        let mut d = smi("CCO");
        assert!(files::check_plates(&d, "mol").is_ok());
        d.plates.push(tlc::Plate::new(vec2(300., 0.), 2));
        for ext in ["mol", "sdf", "smi", "rxn"] {
            assert!(files::check_plates(&d, ext).is_err(), "{ext}");
        }
        // CDXML and CDX write TLC plates (WP-A).
        for ext in ["bond", "svg", "png", "pdf", "cdx", "cdxml"] {
            assert!(files::check_plates(&d, ext).is_ok(), "{ext}");
        }
        assert!(d.to_sdf().is_err());
        // Labels are limited in characters, matching the panel's char_limit.
        let mut p = tlc::Plate::new(Vec2::ZERO, 1);
        p.lanes[0].label = "é".repeat(64);
        p.solvent = "ü".repeat(200);
        assert!(p.valid());
        p.lanes[0].label.push('é');
        assert!(!p.valid());
    }
    /// A sequence inserted into a drawing holding only a plate goes beside it.
    #[test]
    fn sequence_beside_plate() {
        let mut e = Editor::default();
        e.insert_plate(2);
        let plate = e.doc.plates[0].rect();
        let seq = sequence::parse("AG", sequence::Kind::Peptide).unwrap();
        e.insert_drawing(sequence::structure(&seq, sequence::Kind::Peptide).unwrap());
        assert!(e.doc.atoms.iter().all(|a| a.p.x > plate.max.x));
    }
}
