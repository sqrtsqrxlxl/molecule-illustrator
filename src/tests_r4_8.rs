//! Acceptance tests of the R4-8 exchange extras: CDX inside EMF/WMF for the
//! Office round trip, RDfile/RGfile, colour merge on paste and HELM
//! (Natural Analog).
use crate::{
    clipboard::{decode, payload, Decoded, Incoming},
    commands::{Cmd, Menu},
    editor::Editor,
    emf::embed,
    imgexport::{export, ImageFormat, ImageOptions},
    menus::{menu_layout, Item},
    model::Doc,
};

fn temp(name: &str, bytes: &[u8]) -> std::path::PathBuf {
    let dir = std::env::temp_dir().join(format!("bondpaper-r48-{}", std::process::id()));
    std::fs::create_dir_all(&dir).unwrap();
    let p = dir.join(name);
    std::fs::write(&p, bytes).unwrap();
    p
}

#[test]
fn copied_benzene_metafile_decodes_to_six_atoms() {
    let d = Doc::from_smiles("c1ccccc1").unwrap();
    let p = payload(&d, false, true);
    let emf = p.emf.expect("clipboard EMF");
    match decode(&Incoming::Metafile(emf.clone())).unwrap() {
        Decoded::Drawing(back) => {
            assert_eq!(back.atoms.len(), 6);
            assert_eq!(back.summary(), d.summary());
        }
        Decoded::Caption(t) => panic!("{t}"),
    }
    // Pasting the picture (as Word hands it back) restores the structure.
    let mut e = Editor {
        doc: Doc::from_smiles("CC").unwrap(),
        ..Default::default()
    };
    e.paste_incoming(Some(Incoming::Metafile(emf))).unwrap();
    assert_eq!(e.doc.atoms.len(), 8);
    assert_eq!(e.status, "Pasted from the clipboard");
}

#[test]
fn a_picture_without_structure_pastes_as_a_note() {
    let plain = Doc::from_smiles("CCO").unwrap().emf(false).unwrap();
    let mut e = Editor::default();
    e.paste_incoming(Some(Incoming::Metafile(plain))).unwrap();
    assert!(e.doc.atoms.is_empty());
    assert_eq!(e.doc.notes.len(), 1);
    assert_eq!(e.doc.notes[0].1, embed::NO_STRUCTURE);
    assert_eq!(e.status, "The pasted picture has no structure");
}

#[test]
fn exported_emf_and_wmf_files_open_as_structures() {
    let mut d = Doc::from_smiles("CC(=O)Oc1ccccc1C(=O)O").unwrap();
    d.atoms[0].color = Some([0, 120, 200]);
    d.palette = vec![[0, 120, 200]];
    let o = ImageOptions::default();
    for (f, name) in [(ImageFormat::Emf, "aspirin.emf"), (ImageFormat::Wmf, "aspirin.wmf")] {
        let bytes = export(&d, f, true, o).unwrap();
        let path = temp(name, &bytes);
        let back = crate::shell::read_doc(&path).unwrap();
        assert_eq!(back.summary(), d.summary(), "{name}");
        assert_eq!(back.atoms[0].color, Some([0, 120, 200]), "{name}");
        // Insert File brings it in beside the drawing, colours merged.
        let mut e = Editor {
            doc: Doc::from_smiles("N").unwrap(),
            ..Default::default()
        };
        e.insert_file(&path).unwrap();
        assert_eq!(e.doc.atoms.len(), 1 + d.atoms.len());
        assert_eq!(e.doc.palette, vec![[0, 120, 200]]);
    }
    assert_eq!(ImageFormat::from_ext("wmf"), Some(ImageFormat::Wmf));
    for ext in ["emf", "wmf", "rdf", "rgf"] {
        assert!(crate::shell::OPENABLE.contains(&ext), "{ext}");
        // The R4-3 Open-dialog filter preference offers the new types too.
        assert!(crate::prefs::OPEN_FILTERS.iter().any(|f| f.0 == ext), "{ext}");
    }
    for (ext, _) in crate::prefs::OPEN_FILTERS {
        assert!(ext.is_empty() || crate::shell::OPENABLE.contains(&ext), "{ext}");
    }
    // Copy As ▸ HELM (Natural Analog) appears once in the Edit menu and on
    // the atom menu's Molecule ▸ Copy As.
    assert!(crate::menus::COPY_AS.contains(&crate::commands::Cmd::CopyHelmNatural));
}

#[test]
fn three_reaction_rdfile_round_trips_through_a_file() {
    let mut text = String::from("$RDFILE 1\n$DATM    01/02/26 03:04\n");
    for (i, smi) in ["CCO>>CC=O", "C=C>>CCBr", "CC#N>>CCC(=O)O"].iter().enumerate() {
        text += "$RFMT\n";
        text += &Doc::from_smiles(smi).unwrap().to_rxn().unwrap();
        text += &format!("$DTYPE RXN:CONDITIONS\n$DATUM step {}, 25 C\n$DTYPE RXN:YIELD\n$DATUM {}\n", i + 1, 60 + i);
    }
    let d = crate::shell::read_doc(&temp("three.rdf", text.as_bytes())).unwrap();
    assert_eq!(d.arrows.len(), 3);
    assert_eq!(d.notes.len(), 6);
    let out = crate::rdf::write(&d).unwrap();
    assert_eq!(out.matches("$RFMT").count(), 3);
    for i in 0..3 {
        assert!(out.contains(&format!("$DTYPE RXN:CONDITIONS\n$DATUM step {}, 25 C\n$DTYPE RXN:YIELD\n$DATUM {}\n", i + 1, 60 + i)));
    }
    let back = Doc::parse(&out, "rdf").unwrap();
    for i in 0..3 {
        assert_eq!(back.sides(i), d.sides(i));
    }
    // Pasted RDfile text is recognised too.
    assert!(matches!(crate::clipboard::decode_text(&out).unwrap(), Decoded::Drawing(x) if x.arrows.len() == 3));
}

#[test]
fn rgfile_with_alternative_groups_reads_into_alt_groups() {
    // Build a drawing with an alternative group through the molfile writer,
    // then read it back from a .rgf file.
    let rg = "$MDL  REV  1\n$MOL\n$HDR\n\n  Bondpaper\n\n$END HDR\n$CTAB\n  2  1  0  0  0  0            999 V2000\n    0.0000    0.0000    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0\n    0.8250    0.0000    0.0000 R#  0  0  0  0  0  0  0  0  0  0  0  0\n  1  2  1  0  0  0  0\nM  RGP  1   2   1\nM  END\n$END CTAB\n$RGP\n   1\n$CTAB\n  1  0  0  0  0  0            999 V2000\n    0.0000    0.0000    0.0000 Cl  0  0  0  0  0  0  0  0  0  0  0  0\nM  APO  1   1   1\nM  END\n$END CTAB\n$CTAB\n  1  0  0  0  0  0            999 V2000\n    0.0000    0.0000    0.0000 Br  0  0  0  0  0  0  0  0  0  0  0  0\nM  APO  1   1   1\nM  END\n$END CTAB\n$END RGP\n$END MOL\n";
    let d = crate::shell::read_doc(&temp("alt.rgf", rg.as_bytes())).unwrap();
    assert!(d.figures.iter().any(|f| crate::brackets::alt_group(f).is_some()));
    let again = crate::rdf::rgfile(&d).unwrap();
    assert!(again.contains("$RGP"));
}

#[test]
fn pasted_colours_join_the_palette_up_to_twenty() {
    // A CDXML drawing with 24 coloured atoms pasted into a document.
    let mut table = String::new();
    let mut nodes = String::new();
    for k in 0..24u32 {
        table += &format!(r#"<color r="{}" g="{}" b="0.2"/>"#, (k as f32) / 24., 1. - (k as f32) / 24.);
        nodes += &format!(r#"<n id="{}" p="{} 0" color="{}"/>"#, k + 1, k * 30, k + 2);
    }
    let bonds: String = (1..24).map(|k| format!(r#"<b B="{k}" E="{}"/>"#, k + 1)).collect();
    let xml = format!(
        r#"<CDXML BondLength="30"><colortable>{table}</colortable><page><fragment>{nodes}{bonds}</fragment></page></CDXML>"#
    );
    let mut e = Editor {
        doc: Doc::from_smiles("CC").unwrap(),
        ..Default::default()
    };
    e.paste_incoming(Some(Incoming::Text(xml))).unwrap();
    assert_eq!(e.doc.atoms.len(), 26);
    assert_eq!(e.doc.palette.len(), crate::colors::MAX_PALETTE);
    // Every pasted colour is now a palette colour or the foreground.
    for a in &e.doc.atoms[2..] {
        if let Some(c) = a.color {
            assert!(e.doc.palette.contains(&c), "{c:?}");
        }
    }
    // Undo removes the paste and the palette entries together.
    e.history(true);
    assert!(e.doc.palette.is_empty());
}

#[test]
fn copy_as_helm_natural_analog_sits_after_helm() {
    let e = Editor {
        doc: Doc::from_smiles("CC(N)C(=O)N(C)CC(=O)NC(C)C(=O)O").unwrap(),
        ..Default::default()
    };
    assert!(e.enabled(Cmd::CopyHelmNatural));
    assert_eq!(e.copy_as_text(Cmd::CopyHelmNatural).unwrap(), "PEPTIDE1{A.X.A}$$$$V2.0");
    // Plain HELM writes the N-methyl glycine as an inline-SMILES residue
    // (verify-16; ChemDraw does the same for a residue it has no monomer for).
    assert!(e.copy_as_text(Cmd::CopyHelm).unwrap().contains("[*:1]"));
    let edit = menu_layout(&e, Menu::Edit);
    let copy_as = edit
        .iter()
        .find_map(|i| match i {
            Item::Sub("Copy As", items, _) => Some(items),
            _ => None,
        })
        .unwrap();
    let pos = |c: Cmd| copy_as.iter().position(|i| matches!(i, Item::Cmd(x) if *x == c));
    assert_eq!(pos(Cmd::CopyHelmNatural), pos(Cmd::CopyHelm).map(|k| k + 1));
    assert_eq!(crate::commands::label(Cmd::CopyHelmNatural), "HELM (Natural Analog)");
}
