//! Round-5 adversarial review: regression tests for bugs found after the
//! R5-1…R5-6 integration.
use crate::commands::Cmd;
use crate::editor::Editor;
use crate::model::Doc;
use crate::savefmt;
use eframe::egui::Context;
use emath::vec2;
use std::path::{Path, PathBuf};

fn scratch(name: &str) -> PathBuf {
    let d = std::env::temp_dir().join(format!("bondpaper-r5rev-{name}-{}", std::process::id()));
    let _ = std::fs::remove_dir_all(&d);
    std::fs::create_dir_all(&d).unwrap();
    d
}
fn add_methyl(e: &mut Editor) {
    let mut d = e.doc.clone();
    let j = d.add(d.atoms[0].p + vec2(0., 40.), "C");
    d.link(0, j, 1);
    e.change(d);
}
/// CDXML for ethanol with a ChemDraw spectrum object on the page.
fn cdxml_with_spectrum() -> String {
    let text = Doc::from_smiles("CCO").unwrap().cdxml();
    let at = text.rfind("</page>").unwrap();
    format!(
        "{}<spectrum id=\"9001\" XSpacing=\"1\" Class=\"NMR\"/><border id=\"9002\" Side=\"top\"/>{}",
        &text[..at],
        &text[at..]
    )
}

#[test]
fn saving_over_a_cdxml_with_unread_objects_asks_and_keeps_the_file() {
    let dir = scratch("cdxml");
    let p = dir.join("x.cdxml");
    let original = cdxml_with_spectrum();
    std::fs::write(&p, &original).unwrap();
    // R6-6 reads spectra; this one has no bounds and no data, so the
    // reader skips it (and lists it after the unknown elements).
    assert_eq!(savefmt::unread_in(&p).as_deref(), Some("1 border, 1 spectrum"));
    let mut e = Editor::default();
    e.load(p.clone()).unwrap();
    add_methyl(&mut e);
    let ctx = Context::default();
    e.exec(Cmd::Save, &ctx);
    let q = e.save_flow.question.clone().expect("Save asks before deleting the spectrum");
    assert!(q.reason.contains("1 spectrum") && q.can_keep, "{}", q.reason);
    assert_eq!(std::fs::read_to_string(&p).unwrap(), original, "nothing written yet");
    // Cancel: the file stays as it was, and the next Save asks again.
    e.answer_save_question(None);
    assert_eq!(std::fs::read_to_string(&p).unwrap(), original);
    e.exec(Cmd::Save, &ctx);
    assert!(e.save_flow.question.is_some(), "asks every time");
    // Keep the format: the file is overwritten once, then Save is quiet.
    e.answer_save_question(Some(true));
    assert!(e.error.is_none() && e.doc == e.saved);
    assert!(e.save_flow.unread.is_none());
    assert!(savefmt::unread_in(&p).is_none());
    add_methyl(&mut e);
    e.exec(Cmd::Save, &ctx);
    assert!(e.save_flow.question.is_none() && e.doc == e.saved);
    let _ = std::fs::remove_dir_all(&dir);
}

#[test]
fn saving_over_a_cdx_with_unknown_objects_asks() {
    let dir = scratch("cdx");
    let p = dir.join("x.cdx");
    // A CDX object type Bondpaper has no name for (0x80f0; this was 0x8030
    // until R11-3 showed that to be ChemDraw's document properties), at
    // the end of the document object.
    let mut bytes = Doc::from_smiles("CCO").unwrap().to_cdx().unwrap();
    assert_eq!(&bytes[bytes.len() - 2..], &[0, 0]);
    let end = bytes.len() - 2;
    bytes.splice(end..end, [0xf0, 0x80, 1, 2, 3, 4, 0, 0]);
    assert_eq!(crate::cdx::unknown_objects(&bytes), 1);
    std::fs::write(&p, &bytes).unwrap();
    assert!(Doc::from_cdx(&bytes).is_ok(), "the drawing still opens");
    let mut e = Editor::default();
    e.load(p.clone()).unwrap();
    add_methyl(&mut e);
    e.exec(Cmd::Save, &Context::default());
    let q = e.save_flow.question.clone().expect("asks");
    assert!(q.reason.contains("unknown CDX objects"), "{}", q.reason);
    assert_eq!(std::fs::read(&p).unwrap(), bytes, "file untouched");
    // Save as .bond is the way out; the question does not come back for a
    // plain cdx without foreign objects.
    let plain = dir.join("y.cdx");
    std::fs::write(&plain, Doc::from_smiles("CCO").unwrap().to_cdx().unwrap()).unwrap();
    assert!(savefmt::unread_in(&plain).is_none());
    assert_eq!(crate::cdx::unknown_objects(b"garbage"), 0);
    let _ = std::fs::remove_dir_all(&dir);
}

/// Bondpaper's own files never trigger the unread-object question.
fn assert_own_cdxml_is_read(d: &Doc, what: &str) {
    let text = d.cdxml();
    assert_eq!(savefmt::unread_cdxml(&text), None, "{what}");
    if let Ok(bytes) = d.to_cdx() {
        assert_eq!(crate::cdx::unknown_objects(&bytes), 0, "{what}");
        assert_eq!(savefmt::unread_cdxml(&crate::cdx::to_cdxml(&bytes).unwrap()), None, "{what} (cdx)");
    }
}

#[test]
fn own_cdxml_and_cdx_hold_nothing_unread() {
    for entry in std::fs::read_dir("examples").unwrap() {
        let p = entry.unwrap().path();
        // Every shipped example (written by earlier versions) still opens.
        let d = crate::shell::read_doc(&p).unwrap_or_else(|e| panic!("{}: {e}", p.display()));
        assert_own_cdxml_is_read(&d, &p.display().to_string());
        if savefmt::ext_of(&p).as_deref() == Some("cdxml") {
            assert_eq!(savefmt::unread_in(&p), None, "{}", p.display());
        }
    }
    // Plates, gels, tables, properties, annotations and imported templates.
    let mut e = Editor { doc: Doc::from_smiles("CC(=O)Oc1ccccc1C(=O)O").unwrap(), ..Default::default() };
    e.insert_plate(3);
    e.insert_gel(2);
    e.insert_table(vec2(300., 300.), 2, 3);
    e.set_doc_properties(vec![crate::docprops::DocProperty::new(
        "Project",
        crate::docprops::PropType::String,
        "X",
        crate::docprops::PropRule::Required,
    )]);
    e.annotate(crate::annotate::Subject::Atom(0), vec![("Name".into(), "n".into())]);
    e.selection.atoms = (0..e.doc.atoms.len()).collect();
    e.exec(Cmd::Group, &Context::default());
    assert_own_cdxml_is_read(&e.doc, "rich drawing");
    assert_own_cdxml_is_read(&crate::tests_r5_5::template_doc(), "template doc");
}

#[test]
fn opening_a_bond_or_mol_records_nothing_unread() {
    let dir = scratch("other");
    let p = dir.join("a.mol");
    let mol = Doc::from_smiles("CCO").unwrap().to_mol().unwrap();
    std::fs::write(&p, &mol).unwrap();
    assert_eq!(savefmt::unread_in(&p), None);
    // A molfile from elsewhere: its name and comment lines are not kept,
    // so Save asks before writing over it.
    let named = format!("Ethanol\n  OtherProgram\nfrom a vendor\n{}", mol.splitn(4, '\n').nth(3).unwrap());
    std::fs::write(&p, &named).unwrap();
    assert_eq!(savefmt::unread_in(&p).as_deref(), Some("the molecule name, the comment line"));
    let mut e = Editor::default();
    e.load(p.clone()).unwrap();
    add_methyl(&mut e);
    e.exec(Cmd::Save, &Context::default());
    assert!(e.save_flow.question.as_ref().is_some_and(|q| q.reason.contains("molecule name")));
    assert_eq!(std::fs::read_to_string(&p).unwrap(), named);
    assert_eq!(savefmt::unread_in(Path::new("missing.cdxml")), None);
    assert_eq!(savefmt::unread_cdxml("<not xml"), None);
    let _ = std::fs::remove_dir_all(&dir);
}

/// A page of many structures used to run the quadratic force field on all
/// of them at once on the UI thread (3750 atoms: several seconds).
#[test]
fn clean_up_3d_refuses_a_page_too_large_to_run_quickly() {
    let one = Doc::from_smiles(&"C".repeat(150)).unwrap();
    let mut d = Doc::default();
    for k in 0..25 {
        let mut x = one.clone();
        crate::insert::translate(&mut x, vec2(0., 400. * k as f32));
        let off = d.atoms.len();
        d.atoms.extend(x.atoms);
        for b in x.bonds {
            d.link(b.0 + off, b.1 + off, b.2)
        }
    }
    let t = std::time::Instant::now();
    let before = d.clone();
    let r = crate::embed3d::clean_up(&mut d, &[]);
    assert!(r.as_ref().is_err_and(|m| m.contains("at most")), "{r:?}");
    assert!(t.elapsed().as_millis() < 500);
    assert!(d == before, "nothing changes");
    // One structure of the page still works.
    assert_eq!(crate::embed3d::clean_up(&mut d, &[0]), Ok(150));
}


/// A drag that carries objects past ±1e6 used to be kept, and the saved
/// .bond file then failed to open ("Unsupported … coordinate").
#[test]
fn edits_past_the_coordinate_limit_are_refused() {
    let mut e = Editor { doc: Doc::from_smiles("CCO").unwrap(), ..Default::default() };
    e.selection.atoms = vec![0, 1, 2];
    let before = e.doc.clone();
    let p = e.doc.atoms[1].p;
    let (d, ids) = e.select_drag(p, p + vec2(0., 1_200_000.), false);
    assert!(!d.in_range());
    e.selection = ids;
    e.change(d);
    assert!(e.doc == before && e.undo.is_empty(), "refused");
    assert!(e.status.contains("outside the drawing area"));
    assert!(e.selection.atoms.iter().all(|&i| i < e.doc.atoms.len()));
    // A refused paste leaves no selection of atoms that do not exist.
    let mut e = Editor { doc: Doc::from_smiles("CC").unwrap(), ..Default::default() };
    let mut far = Doc::from_smiles("N").unwrap();
    far.atoms[0].p = vec2(999_990., 0.);
    e.clip = far;
    e.paste();
    assert_eq!(e.doc.atoms.len(), 2);
    assert!(e.selection.atoms.is_empty());
    let json = serde_json::to_string(&e.doc).unwrap();
    assert!(Doc::parse(&json, "bond").is_ok());
    // Edits inside the range still work.
    let mut d = e.doc.clone();
    d.atoms[0].p = vec2(999_000., 0.);
    e.change(d);
    assert_eq!(e.doc.atoms[0].p.x, 999_000.);
}

/// Damaged ChemDraw files (style sheets, template palettes, documents) must
/// give errors, never panics, in every round-5 reader.
#[test]
fn damaged_chemdraw_items_do_not_panic() {
    let mut e = Editor { doc: Doc::from_smiles("CC(=O)Oc1ccccc1C(=O)O").unwrap(), ..Default::default() };
    e.insert_plate(2);
    e.annotate(crate::annotate::Subject::Atom(0), vec![("Name".into(), "n".into())]);
    let cdx = e.doc.to_cdx().unwrap();
    let cdxml = e.doc.cdxml().into_bytes();
    let mut seed = 0x2545_f491_4f6c_dd1du64;
    let mut next = move || {
        seed ^= seed << 13;
        seed ^= seed >> 7;
        seed ^= seed << 17;
        seed
    };
    for round in 0..1500 {
        let mut b = if round % 2 == 0 { cdx.clone() } else { cdxml.clone() };
        for _ in 0..1 + next() % 4 {
            let i = (next() as usize) % b.len();
            match next() % 3 {
                0 => b[i] = next() as u8,
                1 => b.truncate(i.max(1)),
                _ => b.insert(i, next() as u8),
            }
        }
        let _ = crate::migrate::style_sheet("x", &b);
        let _ = crate::migrate::templates("x", &b);
        let _ = crate::cdx::unknown_objects(&b);
        if let Ok(t) = crate::cdx::to_cdxml(&b) {
            let _ = savefmt::unread_cdxml(&t);
        }
        if let Ok(t) = std::str::from_utf8(&b) {
            let _ = savefmt::unread_cdxml(t);
            if let Ok(d) = Doc::parse(t, "cdxml") {
                let _ = savefmt::losses(&d, "cdxml");
            }
        }
        if let Ok(d) = Doc::from_cdx(&b) {
            let _ = savefmt::losses(&d, "cdx");
        }
    }
}

/// The welcome panel's Templates button opened the library without loading
/// the user's catalog, so saved templates were missing.
#[test]
fn welcome_templates_button_loads_the_users_catalog() {
    let dir = scratch("catalog");
    let catalog = crate::catalog::Catalog {
        fragments: vec![("mine".into(), Doc::from_smiles("CCO").unwrap())],
        ..Default::default()
    };
    std::fs::write(dir.join("templates.bondlib"), serde_json::to_string(&catalog).unwrap()).unwrap();
    let p = crate::prefs::Prefs { items_dir: Some(dir.clone()), ..Default::default() };
    let mut e = Editor::default();
    crate::prefs::with_test(p, || e.welcome_act(crate::welcome::WelcomeAct::Templates, &Context::default()));
    assert!(e.library.open);
    assert_eq!(e.library.catalog_len(), 1);
    let _ = std::fs::remove_dir_all(&dir);
}

/// Name to Structure on scrambled salt, ion, isotope, reagent and class
/// names (R5-2 vocabulary) never panics, and whatever it accepts names
/// back without panicking.
#[test]
fn scrambled_r5_2_names_do_not_panic() {
    let words = [
        "sodium", "potassium", "lithium", "benzyl", "azanium", "ammonium", "chloride", "bromide", " hydrochloride",
        " trifluoroacetate", " hydrate", " monohydrate", "di", "tri", "(2H3)", "deuterio", "methyl", "ethyl", "phenyl",
        "magnesium", "oate", "ate", "ide", "olate", "ium", "yl", "oyl chloride", "carbonyl chloride", " anhydride",
        "oxime", "hydrazone", "imine", "diazene", "azide", "isocyanate", "isothiocyanate", "peroxide", "carbamate",
        "urea", "guanidine", "acetic acid", "benzoate", "pinacol", "boronic", "ester", "acid", " ", "-", ",", "(", ")",
        "2", "3", "N", "N'", "13C", "1-", "4,4,5,5-tetramethyl-1,3,2-dioxaborolan-2-yl", "glycine", "betaine", "",
    ];
    let mut seed = 0x9E37_79B9_7F4A_7C15u64;
    let mut next = move || {
        seed ^= seed << 13;
        seed ^= seed >> 7;
        seed ^= seed << 17;
        seed
    };
    for _ in 0..4000 {
        let n = 1 + next() % 6;
        let name: String = (0..n).map(|_| words[(next() as usize) % words.len()]).collect();
        if let Some(d) = crate::iupac::parse_doc(&name) {
            let _ = crate::iupac::name_or_reason(&d);
            let _ = crate::inchi::inchi(&d);
            let _ = crate::chemprops::chem_props(&d);
        }
    }
}

/// Depth shading scans the drawing once per pass (it used to scan every
/// atom for every bond and label); the shading itself is unchanged.
#[test]
fn depth_shading_range_is_computed_once_and_shades_labels() {
    use eframe::egui::Color32;
    let mut d = Doc::from_smiles(&"CO".repeat(200)).unwrap();
    assert_eq!(crate::perspective::depth_range(&d), None);
    for (k, a) in d.atoms.iter_mut().enumerate() {
        a.z = k as f32;
    }
    assert_eq!(crate::perspective::depth_range(&d), None, "off unless Structure Perspective shading is on");
    d.depth_cue = true;
    let range = crate::perspective::depth_range(&d);
    assert_eq!(range, Some((0., 399.)));
    assert_eq!(crate::perspective::fade_label(range, 0., Color32::BLACK), Color32::BLACK);
    assert_ne!(crate::perspective::fade_label(range, 399., Color32::BLACK), Color32::BLACK);
    let t = std::time::Instant::now();
    let _ = d.marks(true);
    assert!(t.elapsed().as_secs_f32() < 2., "{:?}", t.elapsed());
}

/// Document properties (R5-5) do not travel in a molfile; Save in place
/// used to drop them without asking.
#[test]
fn save_in_place_asks_before_dropping_document_properties() {
    let mut d = Doc::from_smiles("CCO").unwrap();
    assert_eq!(savefmt::losses(&d, "mol"), Ok(None));
    d.properties.push(crate::docprops::DocProperty {
        name: "Notebook".into(),
        value: "NB-1".into(),
        ..Default::default()
    });
    assert_eq!(savefmt::losses(&d, "mol"), Ok(Some("1 document properties".into())));
    assert_eq!(savefmt::losses(&d, "cdxml"), Ok(None), "CDXML keeps them");
    assert_eq!(savefmt::losses(&d, "cdx"), Ok(None), "CDX keeps them");
    // Depth survives a molfile (R5-4).
    d.properties.clear();
    d.atoms[1].z = 20.;
    assert_eq!(savefmt::losses(&d, "mol"), Ok(None));
}
