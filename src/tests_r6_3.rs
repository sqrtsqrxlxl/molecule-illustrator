//! R6-3: the default save format for new documents.
use crate::{editor::Editor, model::Doc, prefs, savefmt};

fn prefs_with(f: impl FnOnce(&mut prefs::Prefs)) -> prefs::Prefs {
    let mut p = prefs::Prefs::default();
    f(&mut p);
    p
}

#[test]
fn fresh_benzene_drawing_saves_as_cdxml() {
    let e = Editor {
        doc: Doc::from_smiles("c1ccccc1").unwrap(),
        ..Default::default()
    };
    assert_eq!(prefs::Prefs::default().save_format, "auto");
    let (ext, why) = prefs::with_test(prefs::Prefs::default(), || prefs::save_choice(&e));
    assert_eq!((ext, why), ("cdxml", None));
    // Ctrl+S proposes Structure.cdxml.
    assert_eq!(savefmt::proposed_name(&e, ext), "Structure.cdxml");
}

#[test]
fn drawing_cdxml_cannot_hold_saves_as_bond_with_a_reason() {
    // CDXML keeps reaction atom maps since R7-1 (ReactionStepAtomMap), so
    // the test uses something CDXML still cannot hold: a structure far
    // outside the coordinate range its reader accepts.
    let mut e = Editor {
        doc: Doc::from_smiles("CCO").unwrap(),
        ..Default::default()
    };
    e.doc.atoms[0].map = 1;
    assert_eq!(savefmt::losses(&e.doc, "cdxml").unwrap(), None);
    e.doc.atoms[0].p.x = 5e6;
    let (ext, why) = prefs::with_test(prefs::Prefs::default(), || prefs::save_choice(&e));
    assert_eq!(ext, "bond");
    let why = why.expect("a reason for the status bar");
    assert!(why.starts_with("Saved as .bond because CDXML"), "{why}");
    assert_eq!(savefmt::proposed_name(&e, ext), "Structure.bond");
    // An empty drawing is a valid CDXML document since R6-1 (the tolerant
    // reader accepts a page with no objects), so it saves as CDXML.
    let empty = Editor::default();
    let (ext, why) = prefs::with_test(prefs::Prefs::default(), || prefs::save_choice(&empty));
    assert_eq!(ext, "cdxml");
    assert!(why.is_none());
}

#[test]
fn chosen_formats_and_existing_preferences_keep_their_value() {
    let e = Editor {
        doc: Doc::from_smiles("c1ccccc1").unwrap(),
        ..Default::default()
    };
    for (choice, want) in [("bond", "bond"), ("cdxml", "cdxml"), ("auto", "cdxml")] {
        let got = prefs::with_test(prefs_with(|p| p.save_format = choice.into()), || prefs::save_choice(&e));
        assert_eq!(got, (want, None), "{choice}");
    }
    // A preferences file written before R6-3 holds "bond" and keeps it; one
    // without the key gets the new default.
    let old: prefs::Prefs = serde_json::from_str(r#"{"save_format": "bond"}"#).unwrap();
    assert_eq!(old.save_format, "bond");
    let fresh: prefs::Prefs = serde_json::from_str("{}").unwrap();
    assert_eq!(fresh.save_format, "auto");
    // Every choice has a label in Preferences ▸ Open/Save.
    for choice in ["auto", "cdxml", "bond"] {
        assert!(prefs::SAVE_FORMATS.iter().any(|f| f.0 == choice));
    }
    // An opened file keeps its own format whatever the preference.
    let mut opened = e;
    opened.source = Some("x.mol".into());
    assert_eq!(prefs::with_test(prefs::Prefs::default(), || prefs::save_choice(&opened)), ("mol", None));
}

#[test]
fn retained_names_reach_structure_to_name() {
    // The caption made by Structure ▸ Convert Structure to Name and the
    // linked Name property use the retained style; the systematic
    // preference brings the old names back.
    let d = Doc::from_smiles("CCOC(C)=O").unwrap();
    let ids: Vec<usize> = (0..d.atoms.len()).collect();
    let shown = |sys: bool| {
        prefs::with_test(prefs_with(|p| p.systematic_names = sys), || {
            crate::linked::text(crate::linked::Prop::Name, &d, &ids, 2)
        })
    };
    assert!(shown(false).contains("ethyl acetate"), "{}", shown(false));
    assert!(shown(true).contains("ethyl ethanoate"), "{}", shown(true));
    // Old-style locants still apply on top of retained names.
    let d = Doc::from_smiles("NCC(=O)O").unwrap();
    let name = prefs::with_test(prefs_with(|p| p.iupac_numbering = false), || {
        crate::prefs::style_name(&crate::iupac::name(&d).unwrap())
    });
    assert_eq!(name, "2-aminoacetic acid");
}
