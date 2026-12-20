//! Round 8, package M: the minor exchange remainder (R8-4) and the InChI
//! edge cases (R8-5).
use crate::model::*;

// ---------------------------------------------------------------- R8-5 InChI

fn smiles(s: &str) -> Doc {
    Doc::from_smiles(s).unwrap()
}

fn round_trip(inchi: &str) -> String {
    let d = crate::inchi::parse(inchi).unwrap_or_else(|e| panic!("{inchi}: {e}"));
    crate::inchi::inchi(&d).unwrap_or_else(|e| panic!("{inchi}: {e}"))
}

#[test]
fn hydrogen_and_one_element_molecules_have_standard_inchis() {
    // Published standard InChIs and InChIKeys.
    for (smi, want, key) in [
        ("[H][H]", "InChI=1S/H2/h1H", "UFHFLCQGNIYNRP-UHFFFAOYSA-N"),
        ("[H+]", "InChI=1S/p+1", "GPRLSGONYQIRFK-UHFFFAOYSA-N"),
        ("[H-]", "InChI=1S/H/q-1", "KLGZELKXQMTEMM-UHFFFAOYSA-N"),
        ("O=O", "InChI=1S/O2/c1-2", "MYMOFIZGZYHOMD-UHFFFAOYSA-N"),
        ("N#N", "InChI=1S/N2/c1-2", "IJGRMHOSHXDMSA-UHFFFAOYSA-N"),
        ("ClCl", "InChI=1S/Cl2/c1-2", "KZBUYRJDOAKODT-UHFFFAOYSA-N"),
        ("[He]", "InChI=1S/He", "SWQJXJOGLNCZEY-UHFFFAOYSA-N"),
    ] {
        let got = crate::inchi::inchi(&smiles(smi)).unwrap_or_else(|e| panic!("{smi}: {e}"));
        assert_eq!(got, want, "{smi}");
        assert_eq!(crate::inchi::inchikey(&got).unwrap(), key, "{smi}");
        assert_eq!(round_trip(want), want, "{smi} read back");
    }
    // H2 reads back as two bonded hydrogen atoms.
    let d = crate::inchi::parse("InChI=1S/H2/h1H").unwrap();
    assert_eq!(d.atoms.len(), 2);
    assert!(d.atoms.iter().all(|a| a.e == "H"));
    assert_eq!(d.bonds.len(), 1);
    assert_eq!(d.analyze().formula(), "H2");
    // The proton reads back as H+.
    let d = crate::inchi::parse("InChI=1S/p+1").unwrap();
    assert_eq!((d.atoms.len(), d.atoms[0].e.as_str(), d.atoms[0].q), (1, "H", 1));
    // Labelled dihydrogen is still refused rather than written wrongly.
    assert!(crate::inchi::inchi(&smiles("[2H][2H]")).is_err());
}

#[test]
fn mobile_h_and_salt_inchis_read_back_to_the_same_inchi() {
    // The round-7 failures: each structure, written, read and written
    // again, gives the same InChI, and the second structure keeps the
    // tautomer group, the charges and the protons of the first.
    for name in [
        "guanine",
        "xanthine",
        "hypoxanthine",
        "uric acid",
        "allopurinol",
        "metformin",
        "zeatin",
        "kinetin",
        "MMPP",
        "Oxone",
        "ceric ammonium nitrate",
        "sodium ascorbate",
        "trimethylsulfoxonium iodide",
        "rhodamine B",
        "safranin O",
        "potassium phthalimide",
        "thiamine pyrophosphate",
        "acetylferrocene",
        "1,1'-ferrocenedicarboxylic acid",
        "Burgess reagent",
    ] {
        let d = crate::names::resolve(name).unwrap_or_else(|e| panic!("{name}: {e}"));
        let first = crate::inchi::inchi(&d).unwrap();
        let back = round_trip(&first);
        assert_eq!(back, first, "{name}");
        let again = crate::inchi::parse(&first).unwrap();
        assert_eq!(again.analyze().formula(), d.analyze().formula(), "{name}");
    }
    // Specific layers the old reader got wrong.
    let burgess = crate::inchi::parse(&crate::inchi::inchi(&crate::names::resolve("Burgess reagent").unwrap()).unwrap()).unwrap();
    // Charge-separated: N+ and N-, no C=N double bond (so no /b layer).
    let charges: Vec<i32> = burgess.atoms.iter().map(|a| a.q).filter(|&q| q != 0).collect();
    assert_eq!(charges.len(), 2, "{charges:?}");
    assert!(!crate::inchi::inchi(&burgess).unwrap().contains("/b"));
    // Sodium ascorbate: the anion is the enolate (an O- next to C=C), so
    // the sodium salt keeps /p-1.
    let asc = "InChI=1S/C6H8O6.Na/c7-1-2(8)5-3(9)4(10)6(11)12-5;/h2,5,7-10H,1H2;/q;+1/p-1/t2-,5+;/m0./s1";
    assert_eq!(round_trip(asc), asc);
    // Trimethylsulfoxonium iodide: sulfoxonium cation and iodide.
    let tmso = "InChI=1S/C3H9OS.HI/c1-5(2,3)4;/h1-3H3;1H/q+1;/p-1";
    let d = crate::inchi::parse(tmso).unwrap();
    assert!(d.atoms.iter().any(|a| a.e == "I" && a.q == -1));
    assert!(d.atoms.iter().any(|a| a.e == "S" && a.q == 1));
    assert_eq!(round_trip(tmso), tmso);
    // Guanine keeps its four-hydrogen tautomer group.
    let gua = crate::inchi::inchi(&crate::names::resolve("guanine").unwrap()).unwrap();
    assert!(round_trip(&gua).contains("(H4,6,7,8,9,10,11)"), "{gua}");
}

/// The dictionary report (`tests_r7_2::dict_report`) computed in memory:
/// no entry fails to give an InChI and every InChI except heme's reads
/// back to itself.
#[test]
fn dictionary_report_has_no_errors_and_round_trips() {
    let (mut ok, mut err, mut other) = (0, vec![], vec![]);
    for e in crate::names::entries() {
        let Ok(d) = Doc::from_smiles(e.smiles) else {
            err.push(format!("{}: SMILES", e.names[0]));
            continue;
        };
        match crate::inchi::inchi(&d) {
            Err(x) => err.push(format!("{}: {x}", e.names[0])),
            Ok(s) => match crate::inchi::parse(&s).and_then(|p| crate::inchi::inchi(&p)) {
                Ok(b) if b == s => ok += 1,
                r => other.push(format!("{}: {r:?}", e.names[0])),
            },
        }
    }
    assert!(err.is_empty(), "{err:?}");
    // Heme round-trips since R20-1 (see `tests_r7_2::NO_ROUND_TRIP`).
    assert!(other.is_empty(), "{other:#?}");
    assert!(ok >= 1_580, "{ok}");
}

// ---------------------------------------------------------------- R8-4 table position

/// Round 7 integration: a table far from the structure in a drawing with
/// bonds shorter than L came back moved past the coordinate limit with its
/// columns 1.55 times wider, because the reader scaled Bondpaper's own
/// drawing to bonds of L. Now the bond length is kept and nothing moves.
#[test]
fn far_off_table_keeps_its_place_and_widths_through_cdxml_and_cdx() {
    for (bl, y) in [(31f32, -765_631f32), (31., -990_000.), (14.4, -500_000.), (crate::model::L, -765_631.)] {
        let mut d = smiles("CCO");
        d.style.bond_length = bl;
        d.tables.push(crate::table::Table::new(eframe::egui::vec2(10., y), 2, 3));
        d.tables[0].cols = vec![40., 64., 90.];
        assert!(d.clone().validate().is_ok());
        let xml = d.cdxml();
        for back in [Doc::parse(&xml, "cdxml").unwrap(), Doc::from_cdx(&d.to_cdx().unwrap()).unwrap()] {
            assert!(back.clone().validate().is_ok(), "{bl} {y}");
            assert_eq!(back.style.bond_length, bl);
            let t = &back.tables[0];
            for (a, b) in t.cols.iter().zip(&d.tables[0].cols) {
                assert!((a - b).abs() < 0.01, "{bl}: {:?}", t.cols);
            }
            // Relative placement of table and structure is kept exactly.
            let gap = t.p - back.atoms[0].p;
            let want = d.tables[0].p - d.atoms[0].p;
            assert!((gap - want).length() < 0.5, "{bl} {y}: {gap:?} vs {want:?}");
            // The printed size is the same.
            assert!((back.style.scale * back.style.bond_length - d.style.scale * bl).abs() < 1e-3);
        }
    }
    // A ChemDraw file (no Bondpaper bond length) still maps its bond length
    // to L.
    let xml = r#"<CDXML BondLength="14.4"><page><fragment><n id="1" p="0 0"/><n id="2" p="14.4 0"/><b B="1" E="2"/></fragment></page></CDXML>"#;
    let d = Doc::parse(xml, "cdxml").unwrap();
    assert!(((d.atoms[1].p - d.atoms[0].p).length() - crate::model::L).abs() < 1e-3);
    assert_eq!(d.style.bond_length, crate::model::L);
}

// ---------------------------------------------------------------- R8-4 autonumber conditions

/// Reactant, a reagent over the arrow, product.
fn reaction_with_reagent() -> Doc {
    use eframe::egui::vec2;
    let mut d = Doc::default();
    let mol = |s: &str| {
        let mut m = smiles(s);
        let c = m.atoms.iter().fold(eframe::egui::Vec2::ZERO, |s, a| s + a.p) / m.atoms.len() as f32;
        for a in &mut m.atoms {
            a.p -= c
        }
        m
    };
    crate::reaction_builder::append(&mut d, &mol("CCO"), vec2(0., 0.));
    crate::reaction_builder::append(&mut d, &mol("OS(=O)(=O)O"), vec2(260., -70.));
    crate::reaction_builder::append(&mut d, &mol("C=C"), vec2(520., 0.));
    d.arrows.push(crate::arrows::Shaft::new(vec2(120., 0.), vec2(400., 0.), crate::arrows::Kind::Forward));
    d
}

#[test]
fn number_conditions_also_numbers_reagents_over_the_arrow() {
    let mut d = reaction_with_reagent();
    assert!(!d.display.rxn_conditions);
    assert_eq!(d.autonumber(&[], &[]).unwrap(), 2, "reactant and product only");
    d.clear_reaction_numbers(&[], &[]);
    d.display.rxn_conditions = true;
    d.display.rxn_format = Some("(#)".into());
    assert_eq!(d.autonumber(&[], &[]).unwrap(), 3);
    let mut texts: Vec<(f32, String)> = d.notes.iter().map(|c| (c.0.x, c.1.clone())).collect();
    texts.sort_by(|a, b| a.0.total_cmp(&b.0));
    // Reading order: the reagent is in the same row, between the two.
    let texts: Vec<&str> = texts.iter().map(|t| t.1.as_str()).collect();
    assert_eq!(texts, ["(1)", "(2)", "(3)"]);
    // The setting travels with the document through CDXML and CDX.
    let xml = d.cdxml();
    assert!(xml.contains(r#"RxnAutonumberConditions="yes""#));
    for back in [Doc::parse(&xml, "cdxml").unwrap(), Doc::from_cdx(&d.to_cdx().unwrap()).unwrap()] {
        assert!(back.display.rxn_conditions);
    }
}

// ---------------------------------------------------------------- R8-4 shaft spacing

#[test]
fn equilibrium_shaft_spacing_is_kept_and_drawn() {
    use eframe::egui::vec2;
    let xml = |sp: &str| {
        format!(
            r#"<CDXML BondLength="30" LineWidth="1"><page><arrow id="5" Head3D="100 50 0" Tail3D="20 50 0" ArrowheadHead="HalfLeft" ArrowheadTail="HalfLeft" ArrowheadType="Solid" ArrowShaftSpacing="{sp}"/><arrow id="6" Head3D="100 150 0" Tail3D="40 150 0" ArrowheadHead="Full" ArrowheadType="Hollow" FillType="None" ArrowShaftSpacing="{sp}"/></page></CDXML>"#
        )
    };
    let d300 = Doc::parse(&xml("300"), "cdxml").unwrap();
    let d400 = Doc::parse(&xml("400"), "cdxml").unwrap();
    assert_eq!(d300.arrows[0].2, crate::arrows::Kind::Equilibrium);
    assert_eq!(d300.arrows[1].2, crate::arrows::Kind::Hollow);
    // Kept exactly through CDXML and CDX.
    let out = d300.cdxml();
    assert_eq!(out.matches(r#"ArrowShaftSpacing="300""#).count(), 2, "{out}");
    let back = Doc::from_cdx(&d300.to_cdx().unwrap()).unwrap();
    assert_eq!(back.cdxml().matches(r#"ArrowShaftSpacing="300""#).count(), 2);
    // Bondpaper's own equilibrium value stays implicit; on a block arrow
    // (Bondpaper's own: 600) 400 is kept.
    assert_eq!(d400.arrows[0].5.spacing, None);
    assert!(d400.arrows[1].5.spacing.is_some());
    assert_eq!(d400.cdxml().matches(r#"ArrowShaftSpacing="400""#).count(), 2);
    // Drawn: the two shafts are 3 pt apart (3 x 1 pt line) at 30 pt bonds.
    let lines = |s: &crate::arrows::Shaft| -> Vec<f32> {
        s.marks()
            .into_iter()
            .filter_map(|m| match m {
                crate::Mark::Line(p, q) if (p.y - q.y).abs() < 1e-3 => Some(p.y),
                _ => None,
            })
            .collect()
    };
    let ys = lines(&d300.arrows[0]);
    assert_eq!(ys.len(), 2, "{ys:?}");
    let gap_pt = (ys[0] - ys[1]).abs() * 30. / crate::model::L;
    assert!((gap_pt - 3.).abs() < 0.01, "{gap_pt}");
    let d2800 = Doc::parse(&xml("2800"), "cdxml").unwrap();
    // A block arrow is as wide as its spacing (28 pt).
    let block: Vec<_> = d2800.arrows[1].marks();
    // With HeadSize (7608 hundredths of a 0.41 pt line, as in HIV
    // Infections) the head is about 31 pt long and as wide on each side.
    let hiv = Doc::parse(&xml("2800").replace(r#"FillType="None""#, r#"FillType="None" LineWidth="0.41" HeadSize="7608" ArrowheadCenterSize="7608" ArrowheadWidth="700""#), "cdxml").unwrap();
    let head: Vec<eframe::egui::Vec2> = hiv.arrows[1].marks().iter().filter_map(|m| match m { crate::Mark::Line(p, _) => Some(*p), _ => None }).collect();
    let span = head.iter().map(|p| p.y).fold(f32::MIN, f32::max) - head.iter().map(|p| p.y).fold(f32::MAX, f32::min);
    let pt = 30. / crate::model::L;
    assert!((span * pt - 2. * 31.19).abs() < 1., "{}", span * pt);
    let ys: Vec<f32> = block
        .iter()
        .filter_map(|m| match m {
            crate::Mark::Line(p, q) => Some([p.y, q.y]),
            _ => None,
        })
        .flatten()
        .collect();
    let axis = d2800.arrows[1].0.y;
    let shaft = ys.iter().map(|y| (y - axis).abs()).filter(|v| *v > 0.1).fold(f32::MAX, f32::min);
    assert!((shaft * 2. * 30. / crate::model::L - 28.).abs() < 0.05, "{shaft}");
    // Every exporter draws the spacing (they all draw `Shaft::marks`).
    assert_ne!(d300.svg(false), d400.svg(false));
    assert_ne!(d300.pdf(false).unwrap(), d400.pdf(false).unwrap());
    use crate::imgexport::{export, ImageFormat, ImageOptions};
    for f in [ImageFormat::Png, ImageFormat::Emf, ImageFormat::Eps, ImageFormat::Wmf] {
        let o = ImageOptions { dpi: 150, transparent: false };
        assert_ne!(export(&d300, f, false, o).unwrap(), export(&d400, f, false, o).unwrap(), "{f:?}");
    }
    // The .bond file keeps it too.
    let json = serde_json::to_string(&d300).unwrap();
    let again = Doc::parse(&json, "bond").unwrap();
    assert_eq!(again.arrows[0].5.spacing, d300.arrows[0].5.spacing);
    let _ = vec2(0., 0.);
}

// ---------------------------------------------------------------- R8-4 corpus

fn samples() -> Option<std::path::PathBuf> {
    let p = std::path::PathBuf::from("C:/ProgramData/RevvitySignalsSoftware/ChemDrawApplications/ChemDraw/Samples");
    p.is_dir().then_some(p)
}

fn read_sample(name: &str) -> Option<(String, Doc)> {
    let path = samples()?.join(name);
    let text = std::fs::read_to_string(path).ok()?;
    let d = Doc::parse(&text, "cdxml").ok()?;
    Some((text, d))
}

/// The installed Samples: highlightColor objects, attachment characters
/// and shaft spacings keep their counts through Bondpaper's CDXML and CDX.
#[test]
fn installed_samples_keep_highlights_attachments_and_spacings() {
    let Some(dir) = samples() else { return };
    let mut highlights = 0;
    for entry in std::fs::read_dir(dir).unwrap().flatten() {
        let name = entry.file_name().to_string_lossy().to_string();
        if !name.ends_with(".cdxml") {
            continue;
        }
        let Some((text, d)) = read_sample(&name) else { continue };
        let spacing = |s: &str| {
            s.split("ArrowShaftSpacing=\"").skip(1).filter_map(|x| x.split('"').next()).filter(|v| !matches!(*v, "400" | "600")).count()
        };
        let attach = |d: &Doc| d.bond_meta.iter().filter(|m| !crate::cdxml_attrs::no_attach(&m.attach)).count();
        let hl = crate::highlight_xml::count(&d);
        assert_eq!(hl, text.matches("highlightColor=").count(), "{name}");
        highlights += hl;
        let xml = d.cdxml();
        // Curved block arrows (HIV Infections has one) are read as arrows
        // too since R8-F, so every spacing is kept.
        assert_eq!(spacing(&xml), spacing(&text), "{name}");
        let back = Doc::parse(&xml, "cdxml").unwrap();
        let cdx = Doc::from_cdx(&d.to_cdx().unwrap()).unwrap();
        for (how, b, out) in [("cdxml", &back, xml.clone()), ("cdx", &cdx, cdx.cdxml())] {
            assert_eq!(crate::highlight_xml::count(b), hl, "{name} {how}");
            assert_eq!(attach(b), attach(&d), "{name} {how}");
            assert_eq!(spacing(&out), spacing(&xml), "{name} {how}");
        }
    }
    assert_eq!(highlights, 50, "25 in each Shortcuts Cheat Sheet");
}
/// Vasopressin Peptides: the 36 backbone NH labels stacked Below inside the
/// contracted residues survive Bondpaper's CDXML and CDX.
#[test]
fn vasopressin_keeps_its_stacked_inner_labels() {
    let Some((text, d)) = read_sample("Vasopressin Peptides.cdxml") else { return };
    let below = |s: &str| s.matches(r#"LabelAlignment="Below""#).count();
    assert_eq!(below(&text), 36);
    let kept = d.display.inner_labels.iter().filter(|l| l.align == crate::textfmt::LabelAlign::Below).count();
    assert_eq!(kept, 36);
    let xml = d.cdxml();
    assert_eq!(below(&xml), 36);
    let back = Doc::parse(&xml, "cdxml").unwrap();
    assert_eq!(below(&back.cdxml()), 36);
    let cdx = Doc::from_cdx(&d.to_cdx().unwrap()).unwrap();
    assert_eq!(below(&cdx.cdxml()), 36);
}

