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
    assert!(Doc::parse(
        "<CDXML><page><n id='1' p='1 2' Element='7' Isotope='999'/></page></CDXML>",
        "cdxml"
    )
    .is_err());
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
    for s in ["C=", "C(", "C1CC", "C[C@H](N)O", "[13C]", "C.C.", "cc"] {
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
    assert!(d.to_cdx().is_err());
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
            && e.doc.to_cdx().is_err()
            && e.doc.smiles().is_err()
            && e.doc.to_sdf().is_err()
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
    assert!(Doc::parse(xml, "cdxml").is_err());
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
    assert!(d.to_cdx().is_err());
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
    assert!(!legacy.svg(false).contains("fill-opacity"));
    assert!(!legacy.figures[1].touches(legacy.figures[1].center))
}
