//! WP-A acceptance tests: CDX/CDXML fidelity (document settings, symbols,
//! ring circles, groups, arrow links, TLC plates), Copy As HELM, Change
//! Settings on paste, FASTA / biopolymer Paste Special and InChI items.
use crate::{
    arrows::{Anchor, Kind as ArrowKind, Links, Shaft, Target},
    clipboard::Incoming,
    commands::{self, Cmd},
    editor::Editor,
    model::{Doc, L},
    symbols::SymKind,
};
use eframe::egui::{vec2, Key, Modifiers};

fn counts(d: &Doc) -> [usize; 9] {
    [
        d.atoms.len(),
        d.bonds.len(),
        d.notes.len(),
        d.arrows.len(),
        d.figures.len(),
        d.symbols.len(),
        d.groups.len(),
        d.plates.len(),
        d.ring_circles.len(),
    ]
}
fn both(d: &Doc) -> [Doc; 2] {
    [
        Doc::parse(&d.cdxml(), "cdxml").unwrap(),
        Doc::from_cdx(&d.to_cdx().unwrap()).unwrap(),
    ]
}

#[test]
fn example_drawings_round_trip_through_cdx() {
    for name in [
        "arrows",
        "captions",
        "illustrations",
        "fills",
        "linked",
        "numbered",
        "steps",
    ] {
        let path = format!("{}/examples/{name}.bond", env!("CARGO_MANIFEST_DIR"));
        let d = Doc::parse(&std::fs::read_to_string(path).unwrap(), "bond").unwrap();
        let cdx = d.to_cdx().unwrap_or_else(|e| panic!("{name}: {e}"));
        let back = Doc::from_cdx(&cdx).unwrap_or_else(|e| panic!("{name}: {e}"));
        assert_eq!(counts(&back), counts(&d), "{name}");
        for (a, b) in d.arrows.iter().zip(&back.arrows) {
            assert_eq!(a.2, b.2, "{name} arrow kind");
        }
        for (a, b) in d.notes.iter().zip(&back.notes) {
            assert_eq!(a.1, b.1, "{name} caption text");
        }
        for (a, b) in d.figures.iter().zip(&back.figures) {
            assert_eq!(a.kind, b.kind, "{name} figure kind");
        }
        if !d.atoms.is_empty() {
            assert_eq!(back.summary(), d.summary(), "{name}");
        }
    }
}

#[test]
fn cdxml_carries_document_settings() {
    let mut d = Doc::from_smiles("CC(=O)Oc1ccccc1C(=O)O").unwrap();
    crate::docstyle::apply_preset(&mut d, crate::docstyle::preset("ACS Document 1996").unwrap());
    let xml = d.cdxml();
    assert!(xml.contains(r#"BondLength="14.4""#), "{}", &xml[..300]);
    assert!(xml.contains(r#"LineWidth="0.6""#));
    assert!(xml.contains(r#"BoldWidth="2""#));
    assert!(xml.contains(r#"HashSpacing="2.5""#));
    assert!(xml.contains(r#"BondSpacing="18""#));
    assert!(xml.contains(r#"LabelSize="10""#) && xml.contains(r#"CaptionSize="10""#));
    assert!(xml.contains(r#"ChainAngle="120""#));
    for back in both(&d) {
        let (a, b) = (d.style, back.style);
        for (x, y) in [
            (a.scale, b.scale),
            (a.stroke, b.stroke),
            (a.bold, b.bold),
            (a.hash, b.hash),
            (a.spacing, b.spacing),
            (a.label, b.label),
            (a.caption, b.caption),
            (a.chain_angle, b.chain_angle),
        ] {
            assert!((x - y).abs() < 1e-3, "{x} vs {y}");
        }
        // Printed bond length is preserved.
        let pt = crate::exchange::median_bond(&back).unwrap() * back.style.scale;
        assert!((pt - 14.4).abs() < 0.05, "{pt}");
        assert_eq!(back.summary(), d.summary());
    }
    // A ChemDraw file without settings gets ChemDraw's defaults.
    let x = Doc::parse(
        r#"<CDXML><page><fragment><n id="1" p="0 0"/><n id="2" p="30 0"/><b B="1" E="2"/></fragment></page></CDXML>"#,
        "cdxml",
    )
    .unwrap();
    assert!((x.style.scale * L - 30.).abs() < 1e-3);
}

#[test]
fn symbols_ring_circles_and_numbers_round_trip() {
    // NH3 with a circled plus is NH4+.
    let mut d = Doc::from_smiles("N").unwrap();
    crate::symbols::attach(&mut d, 0, SymKind::CirclePlus, None);
    assert_eq!(d.atoms[0].q, 1);
    let formula = d.summary().0;
    let mut ring = Doc::from_smiles("c1ccccc1C").unwrap();
    let all: Vec<usize> = (0..6).collect();
    crate::aromatic::toggle(&mut ring, &all);
    assert_eq!(ring.ring_circles.len(), 1);
    for back in both(&d) {
        assert_eq!(back.summary().0, formula);
        assert_eq!(back.symbols.len(), 1);
        assert_eq!(back.symbols[0].kind, SymKind::CirclePlus);
        assert_eq!(back.symbols[0].atom, 0);
        assert!((back.symbols[0].offset - d.symbols[0].offset).length() < 0.01);
    }
    for back in both(&ring) {
        assert_eq!(back.ring_circles.len(), 1, "ring circle");
        assert!(back.figures.is_empty());
        assert_eq!(back.summary(), ring.summary());
    }
    // Bondpaper-only symbol kinds keep their identity and rank.
    let mut d = Doc::from_smiles("CO").unwrap();
    let j = crate::symbols::attach(&mut d, 1, SymKind::Diamond, None);
    d.symbols[j].n = 2;
    crate::symbols::attach(&mut d, 1, SymKind::LonePairBar, None);
    for back in both(&d) {
        assert_eq!(back.symbols.len(), 2);
        for (a, b) in d.symbols.iter().zip(&back.symbols) {
            assert_eq!((a.atom, a.kind, a.n), (b.atom, b.kind, b.n));
            assert!((a.offset - b.offset).length() < 0.01);
        }
    }
    // Atom numbers and colours.
    let mut d = Doc::from_smiles("CCO").unwrap();
    d.atoms[2].number.set("3a".into());
    d.atoms[2].color = Some([200, 30, 30]);
    d.meta_mut(0).color = Some([20, 30, 200]);
    for back in both(&d) {
        assert_eq!(back.atoms[2].number, d.atoms[2].number);
        assert_eq!(back.atoms[2].color, Some([200, 30, 30]));
        assert_eq!(back.meta(0).color, Some([20, 30, 200]));
    }
}

#[test]
fn groups_round_trip() {
    let mut e = Editor {
        doc: Doc::from_smiles("CCO.c1ccccc1").unwrap(),
        ..Default::default()
    };
    e.select_all();
    e.group_selection(true);
    assert_eq!(e.doc.groups.len(), 1);
    // A nested plain group around the ethanol only.
    let mut d = e.doc.clone();
    d.notes.push(crate::captions::Caption::plain(vec2(0., 200.), "free".into()));
    for back in both(&d) {
        assert_eq!(back.groups.len(), 1, "one group");
        let g = &back.groups[0];
        assert!(g.integral);
        assert_eq!(g.atoms.len(), 9);
        assert!(g.notes.is_empty());
        assert_eq!(back.groups().len(), 2);
    }
    let mut d = Doc::from_smiles("CC.CN.CO").unwrap();
    d.groups.push(crate::groups::Group {
        atoms: (0..6).collect(),
        ..Default::default()
    });
    d.groups.push(crate::groups::Group {
        atoms: (0..2).collect(),
        parent: Some(0),
        ..Default::default()
    });
    for back in both(&d) {
        assert_eq!(back.groups, d.groups);
    }
}

#[test]
fn arrow_links_and_tlc_plates_round_trip() {
    let mut d = Doc::from_smiles("C=CC").unwrap();
    let (a, b) = (d.atoms[0].p, d.atoms[1].p);
    let mut s = Shaft::new((a + b) * 0.5 + vec2(0., -10.), d.atoms[2].p + vec2(0., -10.), ArrowKind::Pair);
    s.6 = Links {
        from: Some(Anchor {
            target: Target::Bond(0, 1),
            offset: vec2(0., -10.),
        }),
        to: Some(Anchor {
            target: Target::Atom(2),
            offset: vec2(0., -10.),
        }),
    };
    d.arrows.push(s);
    let mut plate = crate::tlc::Plate::new(vec2(300., 0.), 3);
    plate.add_spot(0, 0.4);
    plate.add_spot(2, 0.75);
    plate.lanes[2].spots[0].tail = 0.2;
    plate.solvent = "Hexane/EtOAc 3:1".into();
    plate.lanes[1].label = "co".into();
    d.plates.push(plate);
    for back in both(&d) {
        let l = back.arrows[0].6;
        assert_eq!(l.from.unwrap().target, Target::Bond(0, 1));
        assert_eq!(l.to.unwrap().target, Target::Atom(2));
        assert!((l.to.unwrap().offset - vec2(0., -10.)).length() < 0.01);
        assert_eq!(back.plates.len(), 1);
        let (p, q) = (&d.plates[0], &back.plates[0]);
        assert!((p.p - q.p - (d.atoms[0].p - back.atoms[0].p)).length() < 0.01);
        assert!((p.size - q.size).length() < 0.01);
        assert!((p.base - q.base).abs() < 0.01 && (p.front - q.front).abs() < 0.01);
        assert_eq!(q.solvent, p.solvent);
        assert_eq!(q.lanes.len(), 3);
        assert_eq!(q.lanes[1].label, "co");
        for (x, y) in p.lanes.iter().zip(&q.lanes) {
            assert_eq!(x.spots.len(), y.spots.len());
            for (s, t) in x.spots.iter().zip(&y.spots) {
                assert!((s.rf - t.rf).abs() < 1e-3 && (s.tail - t.tail).abs() < 1e-3);
                assert!((s.size - t.size).abs() < 0.01);
            }
        }
    }
}

#[test]
fn copy_as_helm_with_ctrl_alt_e() {
    let mut e = Editor::default();
    e.insert_drawing(crate::sequence::structure(&['A', 'C', 'G'], crate::sequence::Kind::Peptide).unwrap());
    e.select_all();
    let ctrl_alt = Modifiers {
        ctrl: true,
        command: true,
        alt: true,
        ..Default::default()
    };
    assert_eq!(commands::lookup(ctrl_alt, Key::E), Some(Cmd::CopyHelm));
    assert!(e.enabled(Cmd::CopyHelm));
    assert_eq!(e.copy_as_text(Cmd::CopyHelm).unwrap(), "PEPTIDE1{A.C.G}$$$$V2.0");
    let ctx = eframe::egui::Context::default();
    assert!(e.exec(Cmd::CopyHelm, &ctx));
    assert_eq!(e.status, "Copied HELM");
    // Anything else: status, no error dialog.
    let mut e = Editor {
        doc: Doc::from_smiles("CCO").unwrap(),
        ..Default::default()
    };
    e.select_all();
    assert!(e.exec(Cmd::CopyHelm, &ctx));
    assert_eq!(e.status, "Not a biopolymer");
    assert!(e.error.is_none());
}

#[test]
fn change_settings_on_paste() {
    let mut src = Doc::from_smiles("CC(C)CC").unwrap();
    crate::docstyle::apply_preset(&mut src, crate::docstyle::preset("ACS Document 1996").unwrap());
    let pt = |e: &Editor| crate::exchange::median_bond(&e.doc).unwrap() * e.doc.style.scale;
    let fresh = || {
        let mut e = Editor::default();
        crate::docstyle::apply_preset(&mut e.doc, crate::docstyle::preset("New Document").unwrap());
        e
    };
    for incoming in [Incoming::Text(src.cdxml()), Incoming::Cdx(src.to_cdx().unwrap())] {
        // Yes: the source bond length and fonts.
        let mut e = fresh();
        e.paste_incoming(Some(incoming.clone())).unwrap();
        assert!(e.paste_settings.is_some() && e.doc.atoms.is_empty());
        e.resolve_paste_settings(true);
        assert!((pt(&e) - 14.4).abs() <= 0.1, "{}", pt(&e));
        assert!((e.doc.style.label * e.doc.style.scale - 10.).abs() < 0.01);
        assert!((e.doc.bond_length() * e.doc.style.scale - 14.4).abs() < 0.01);
        // One undo step restores the empty document with its settings.
        e.history(true);
        assert!(e.doc.atoms.is_empty());
        assert!((e.doc.style.scale * L - 30.).abs() < 1e-3);
        // No: the document bond length.
        let mut e = fresh();
        e.paste_incoming(Some(incoming)).unwrap();
        e.resolve_paste_settings(false);
        assert!((pt(&e) - 30.).abs() <= 0.1, "{}", pt(&e));
        assert!((e.doc.style.scale * L - 30.).abs() < 1e-3);
    }
    // Not asked when the document already has content or the settings match.
    let mut e = fresh();
    e.doc = Doc::from_smiles("C").unwrap();
    crate::docstyle::apply_preset(&mut e.doc, crate::docstyle::preset("New Document").unwrap());
    e.paste_incoming(Some(Incoming::Text(src.cdxml()))).unwrap();
    assert!(e.paste_settings.is_none());
    let mut same = src.clone();
    crate::docstyle::apply_preset(&mut same, crate::docstyle::preset("New Document").unwrap());
    let mut e = fresh();
    e.paste_incoming(Some(Incoming::Text(same.cdxml()))).unwrap();
    assert!(e.paste_settings.is_none() && !e.doc.atoms.is_empty());
}

#[test]
fn paste_special_fasta_biopolymer_and_inchi() {
    let mut e = Editor::default();
    e.paste_text(Cmd::PasteFastaDna, ">x\nACGT").unwrap();
    assert_eq!(
        crate::biopolymer::helm_text(&e.doc).unwrap(),
        "RNA1{[dR](A)P.[dR](C)P.[dR](G)P.[dR](T)}$$$$V2.0"
    );
    let mut e = Editor::default();
    e.paste_text(Cmd::PasteFastaPeptide, ">sp|P1|X\nMKT\n").unwrap();
    assert_eq!(crate::biopolymer::helm_text(&e.doc).unwrap(), "PEPTIDE1{M.K.T}$$$$V2.0");
    let mut e = Editor::default();
    e.paste_text(Cmd::PasteFastaRna, ">r\nAUG").unwrap();
    assert!(crate::biopolymer::helm_text(&e.doc).unwrap().starts_with("RNA1{R(A)P.R(U)"));
    let mut e = Editor::default();
    e.paste_text(Cmd::PasteBiopolymer, "H-Ala-Gly-NH2").unwrap();
    assert_eq!(e.doc.summary().0, "C5H11N3O2");
    assert!(e.paste_text(Cmd::PasteFastaDna, ">x\nACGU").is_err());
    // InChI items are listed but disabled with a reason.
    for c in [Cmd::CopyInchi, Cmd::CopyInchiKey, Cmd::PasteInchi] {
        assert!(!e.enabled(c));
        assert!(commands::unavailable(c).unwrap().contains("InChI"));
        assert!(crate::menus::COPY_AS.contains(&c) || crate::menus::PASTE_SPECIAL.contains(&c));
    }
    for c in [
        Cmd::PasteFastaPeptide,
        Cmd::PasteFastaDna,
        Cmd::PasteFastaRna,
        Cmd::PasteBiopolymer,
    ] {
        assert!(e.enabled(c) && crate::menus::PASTE_SPECIAL.contains(&c));
    }
}
