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
    d.notes.push((Vec2::ZERO, "A < B & C".into()));
    d.arrows.push((Vec2::ZERO, vec2(24., 0.)));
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
        "<CDXML><page><n id='1' p='1 2' Element='7' Isotope='15'/></page></CDXML>",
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
#[ignore = "Requires a local ChemDraw installation"]
fn installed_cdxml() {
    let path = std::env::var("CHEMDRAW_NICKNAMES").unwrap();
    for name in ["Ac", "Me", "Et", "Ph", "Bn", "1-Naph"] {
        let file =
            fs::read_to_string(std::path::Path::new(&path).join(format!("{name}.cdxml"))).unwrap();
        let d = Doc::parse(&file, "cdxml").unwrap_or_else(|e| panic!("{name}: {e}"));
        println!("{name}: {} atoms {} bonds", d.atoms.len(), d.bonds.len());
        assert_eq!(d.atoms.iter().filter(|a| a.e == "*").count(), 1);
        let other = Doc::parse(&d.cdxml(), "cdxml").unwrap();
        assert_eq!(other.bonds.len(), d.bonds.len());
        assert_eq!(other.atoms.len(), d.atoms.len())
    }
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
#[ignore = "Requires ChemScript examples"]
fn installed_cdx() {
    let dir = PathBuf::from(std::env::var("CHEMDRAW_NICKNAMES").unwrap())
        .join("../../../ChemScript/Examples/Demo");
    for (name, n, m) in [("demo", 6, 6), ("m", 15, 16), ("target", 9, 10)] {
        let file = fs::read(dir.join(format!("{name}.cdx"))).unwrap();
        let d = Doc::from_cdx(&file).unwrap();
        assert_eq!((d.atoms.len(), d.bonds.len()), (n, m));
        let copy = Doc::from_cdx(&d.to_cdx().unwrap()).unwrap();
        assert_eq!(copy.summary(), d.summary());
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
#[ignore = "Requires local ChemScript examples"]
fn installed_sdf() {
    let dir = PathBuf::from(std::env::var("CHEMDRAW_NICKNAMES").unwrap())
        .join("../../../ChemScript/Examples/Demo");
    let s = fs::read_to_string(dir.join("input.sdf")).unwrap();
    let d = Doc::parse(&s, "sdf").unwrap();
    assert!(d.groups().len() >= 30);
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
#[ignore = "Requires ChemDraw nickname folder"]
fn nickname_inventory() {
    let mut lib = templates::Library::default();
    lib.refresh();
    let mut count = 0;
    for p in &lib.files {
        if let Ok(s) = fs::read_to_string(p) {
            if let Ok(d) = Doc::parse(&s, "cdxml").inspect_err(|e| println!("Skipped {p:?}: {e}")) {
                if !d.atoms.is_empty() && d.notes.is_empty() && d.arrows.is_empty() {
                    count += 1;
                    let mut dest = benzene();
                    dest.stamp(&d, vec2(0., -L), vec2(0., -L));
                    dest.validate().unwrap();
                    let round = Doc::parse(&d.cdxml(), "cdxml").unwrap();
                    assert_eq!(round.atoms.len(), d.atoms.len());
                    assert_eq!(round.bonds.len(), d.bonds.len());
                    assert_eq!(round.analyze().counts, d.analyze().counts);
                }
            }
        }
    }
    println!("{count} of {} templates parsed and placed", lib.files.len());
    assert!(count > 0)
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
    d.arrows.push((vec2(0., 0.), vec2(100., 0.)));
    for (i, x) in [-180., -80., 170., 280.].into_iter().enumerate() {
        let s = ["CC(=O)O", "CCO", "CC(=O)OCC", "O"][i];
        let p = vec2(x, 0.);
        d.stamp(&Doc::from_smiles(s).unwrap(), p, p);
    }
    assert_eq!(d.reaction().unwrap().coefficients, [1, 1, 1, 1]);
    let mut d = Doc::default();
    d.arrows.push((vec2(0., 0.), vec2(100., 0.)));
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
