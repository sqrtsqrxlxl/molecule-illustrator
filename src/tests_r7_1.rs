//! R7-1: ChemDraw display attributes (rotation, label alignment, shown
//! stereo, arrowheads, atom maps, page set-up, linked captions) read,
//! written back and reported by `savefmt::losses`.
//!
//! Fixtures here are written by hand; when ChemDraw is installed the corpus
//! test also reads every document it ships (nothing is copied from them).
use crate::cdxml_attrs::corpus_counts;
use crate::model::Doc;
use eframe::egui::Vec2 as V;
use std::path::{Path, PathBuf};

fn chemdraw_dir() -> Option<PathBuf> {
    let base = std::env::var_os("ProgramData").map(PathBuf::from).unwrap_or_else(|| PathBuf::from("C:/ProgramData"));
    let d = base.join("RevvitySignalsSoftware/ChemDrawApplications/ChemDraw");
    d.is_dir().then_some(d)
}
fn walk(dir: &Path, out: &mut Vec<PathBuf>) {
    for e in std::fs::read_dir(dir).into_iter().flatten().flatten() {
        let p = e.path();
        if p.is_dir() {
            walk(&p, out)
        } else if p.extension().is_some_and(|x| x.eq_ignore_ascii_case("cdxml")) {
            out.push(p)
        }
    }
}
fn sample(name: &str) -> Option<Doc> {
    let dir = chemdraw_dir()?;
    let mut files = vec![];
    walk(&dir, &mut files);
    let p = files.into_iter().find(|p| p.file_stem().is_some_and(|s| s.to_string_lossy() == name))?;
    Some(Doc::parse(&std::fs::read_to_string(p).unwrap(), "cdxml").unwrap())
}
fn via_cdxml(d: &Doc) -> Doc {
    Doc::parse(&d.cdxml(), "cdxml").unwrap()
}
fn via_cdx(d: &Doc) -> Doc {
    Doc::from_cdx(&d.to_cdx().unwrap()).unwrap()
}

#[test]
fn corpus_attribute_counts_survive_cdxml_and_cdx() {
    let Some(dir) = chemdraw_dir() else { return };
    let mut files = vec![];
    walk(&dir, &mut files);
    let mut total = [0usize; 6];
    let mut bad = vec![];
    for p in &files {
        let name = p.file_name().unwrap().to_string_lossy().to_string();
        let Ok(text) = std::fs::read_to_string(p) else { continue };
        let Ok(d) = Doc::parse(&text, "cdxml") else { continue };
        let c = corpus_counts(&d);
        for (t, v) in total.iter_mut().zip(c) {
            *t += v
        }
        let (x, y) = (corpus_counts(&via_cdxml(&d)), corpus_counts(&via_cdx(&d)));
        if x != c || y != c {
            bad.push(format!("{name}: {c:?} cdxml {x:?} cdx {y:?}"))
        }
    }
    assert!(bad.is_empty(), "{}", bad.join("\n"));
    println!("corpus totals {total:?} over {} files", files.len());
    assert!(total.iter().all(|&t| t > 0), "{total:?}");
}

#[test]
fn named_samples_open_with_their_attributes() {
    if let Some(d) = sample("Nucleophilic Substitution Sn2") {
        // 8 captions and 49 atom labels.
        let rotated = d.notes.iter().filter(|c| !crate::cdxml_attrs::upright(&c.2.angle)).count();
        assert_eq!((rotated, corpus_counts(&d)[0]), (8, 57));
    }
    if let Some(d) = sample("Cyclic Peptide") {
        assert_eq!(d.atoms.iter().filter(|a| a.stereo_shown == Some(true)).count(), 147);
    }
    let below = |d: &Doc| d.atoms.iter().filter(|a| a.label_fmt.align == crate::textfmt::LabelAlign::Below).count();
    // Vasopressin's 36 stacked-below NH labels sit inside its contracted
    // residue labels (Ile, Asn, Thr), which open as one labelled atom each;
    // the stacked-below labels drawn on the page itself open as such.
    for (name, n) in [("Pituitary Hormones", 8), ("Carbon Hybridization", 8), ("Grignard C-C", 3)] {
        if let Some(d) = sample(name) {
            assert_eq!(below(&d), n, "{name}");
            assert_eq!(below(&via_cdxml(&d)), n, "{name}");
            assert_eq!(below(&via_cdx(&d)), n, "{name}");
        }
    }
    if let Some(d) = sample("Alcohol Metabolism") {
        // Its 31 reaction arrows have 1.5× heads (HeadSize 1500); the
        // headless NAD+ arc is a curve, as ChemDraw draws it (R8-V).
        let heads = |d: &Doc| d.arrows.iter().filter_map(|a| a.5.exact).filter(|g| g.size == 1500).collect::<Vec<_>>();
        assert_eq!(heads(&d).len(), 31);
        assert_eq!(heads(&via_cdxml(&d)), heads(&d));
        assert_eq!(heads(&via_cdx(&d)), heads(&d));
        // Resaved, the unchanged arc is ChemDraw's headless arrow again,
        // with its own HeadSize (R9-R).
        assert_eq!(d.cdxml().matches(r#"HeadSize="1500""#).count(), 32);
    }
}

// ------------------------------------------------------------ fixtures

/// Hand-written CDXML with one of each display attribute.
pub(crate) const FIXTURE: &str = r#"<?xml version="1.0" encoding="UTF-8"?>
<CDXML BondLength="30" LineWidth="1" BoldWidth="4" ShowAtomStereo="no" ShowTerminalCarbonLabels="yes" HideImplicitHydrogens="yes" LabelJustification="Right" PrintMargins="36 72 36 72" RxnAutonumberStyle="Roman" RxnAutonumberStart="3" RxnAutonumberFormat="(#)" RxnAutonumberConditions="yes">
<page id="1" WidthPages="2" HeightPages="3">
<fragment id="2">
<n id="3" p="100 100"><objecttag TagType="Unknown" Name="residueID"><t p="95 90"><s font="3" size="7">12</s></t></objecttag></n>
<n id="4" p="126 115" Element="8" ShowAtomStereo="yes"><t p="122 119" LabelJustification="Left" LabelAlignment="Below" RotationAngle="1966080"><s font="3" size="10" face="96">OH</s></t></n>
<b id="5" B="3" E="4" BeginAttach="1" EndAttach="2"/>
</fragment>
<t id="6" p="100 160" RotationAngle="2949120"><s font="3" size="10">ethanol</s></t>
<arrow id="7" ArrowheadHead="Full" ArrowheadType="Solid" HeadSize="1500" ArrowheadCenterSize="1300" ArrowheadWidth="375" LineWidth="2" Head3D="260 200 0" Tail3D="180 200 0"/>
<graphic id="8" BoundingBox="300 300 200 250" GraphicType="Rectangle" RectangleType="RoundEdge" CornerRadius="600"/>
<chemicalproperty id="10" ChemicalPropertyDisplayID="6" ChemicalPropertyType="1" ChemicalPropertyIsActive="yes" BasisObjects="3 4 5"/>
</page>
</CDXML>"#;

fn check_fixture(d: &Doc, how: &str) {
    use crate::textfmt::LabelAlign;
    let x = &d.display;
    assert!(x.terminal_c && !x.nonterminal_c && x.hide_h, "{how}: {x:?}");
    assert_eq!(x.label_align, LabelAlign::Right, "{how}");
    assert_eq!(x.margins, Some([36., 72., 36., 72.]), "{how}");
    assert_eq!(d.style.margin, 36., "{how}");
    assert_eq!(x.rxn_format.as_deref(), Some("(#)"), "{how}");
    assert!(x.rxn_conditions, "{how}");
    assert_eq!(d.style.rxn_numbers.kind, crate::autonumber::NumberKind::Roman, "{how}");
    assert_eq!(d.style.rxn_numbers.start, 3, "{how}");
    assert_eq!((d.print.across, d.print.down), (2, 3), "{how}");
    // The residue ID tag stays with the first atom.
    assert_eq!(x.tags.len(), 1, "{how}");
    assert_eq!((x.tags[0].atom, x.tags[0].text.as_str(), x.tags[0].visible), (0, "12", true), "{how}");
    // Oxygen: shown stereo, stacked below, turned 30°.
    let o = &d.atoms[1];
    assert_eq!(o.stereo_shown, Some(true), "{how}");
    assert_eq!(o.label_fmt.align, LabelAlign::Below, "{how}");
    assert!((o.label_angle - 30.).abs() < 1e-3, "{how}: {}", o.label_angle);
    assert_eq!(d.meta(0).attach, [Some(1), Some(2)], "{how}");
    // The caption: turned 45° and linked to the molecule's name.
    let c = &d.notes[0];
    assert!((c.2.angle - 45.).abs() < 1e-3, "{how}: {}", c.2.angle);
    let l = c.2.link.as_ref().expect("linked caption");
    assert_eq!((l.prop, l.auto), (crate::linked::Prop::Name, true), "{how}");
    // Arrow: exact 1.5× head and its own 2 pt line.
    let a = &d.arrows[0];
    let g = a.5.exact.expect("exact head");
    assert_eq!((g.size, g.center, g.width), (1500, 1300, 375), "{how}");
    let k = 30. / crate::model::L;
    assert!((a.5.line_width.unwrap() * k - 2.).abs() < 1e-3, "{how}");
    // Rounded rectangle radius 6 pt.
    let r = d.figures[0].attrs.radius.expect("corner radius");
    assert!((r * k - 6.).abs() < 1e-3, "{how}: {r}");
}

#[test]
fn hand_written_attributes_open_and_survive_cdxml_cdx_and_bond() {
    let d = Doc::parse(FIXTURE, "cdxml").unwrap();
    check_fixture(&d, "opened");
    check_fixture(&via_cdxml(&d), "CDXML");
    check_fixture(&via_cdx(&d), "CDX");
    let bond: Doc = serde_json::from_str(&serde_json::to_string(&d).unwrap()).unwrap();
    check_fixture(&bond, ".bond");
    // Nothing is lost through CDXML or CDX; a molfile loses the display
    // attributes and says which.
    assert_eq!(crate::savefmt::losses(&d, "cdxml").unwrap(), None);
    assert_eq!(crate::savefmt::losses(&d, "cdx").unwrap(), None);
    let mut m = Doc::from_smiles("CCO").unwrap();
    m.atoms[2].label_fmt.align = crate::textfmt::LabelAlign::Below;
    m.atoms[2].label_angle = 15.;
    m.atoms[2].stereo_shown = Some(true);
    m.print.across = 2;
    let lost = crate::savefmt::losses(&m, "mol").unwrap().unwrap();
    for what in [
        "1 rotated atom labels",
        "1 aligned atom labels",
        "1 Show Stereochemistry settings",
        "1 page tiling",
    ] {
        assert!(lost.contains(what), "{what} in {lost}");
    }
    assert_eq!(crate::savefmt::losses(&m, "cdxml").unwrap(), None);
    // A rotated caption: MDL and CML files hold no captions at all (the
    // save prompt says the drawing cannot be saved so); CDXML and CDX keep
    // the angle.
    let mut c = Doc::from_smiles("CCO").unwrap();
    c.notes.push(crate::captions::Caption::plain(V::new(0., 60.), "turned".into()));
    c.notes[0].2.angle = 30.;
    assert!(crate::savefmt::losses(&c, "mol").is_err());
    assert_eq!(crate::savefmt::losses(&c, "cdxml").unwrap(), None);
    assert_eq!(crate::savefmt::losses(&c, "cdx").unwrap(), None);
}

#[test]
fn display_flags_change_the_drawing() {
    let d = Doc::parse(FIXTURE, "cdxml").unwrap();
    let texts: Vec<String> = d
        .base_marks(false)
        .into_iter()
        .filter_map(|m| match m {
            crate::render::Mark::Text(_, t, ..) => Some(t),
            crate::render::Mark::CaptionSpan(s) => Some(s.text),
            _ => None,
        })
        .collect();
    // The terminal carbon shows its label, hydrogens hidden; the residue
    // tag is drawn.
    assert!(texts.iter().any(|t| t == "C"), "{texts:?}");
    assert!(!texts.iter().any(|t| t == "H" || t == "H3"), "{texts:?}");
    assert!(d.marks(false).iter().any(|m| matches!(m, crate::render::Mark::Text(_, t, ..) if t == "12")));
}

#[test]
fn mapped_esterification_keeps_its_maps_in_cdxml_and_cdx() {
    let mut d = Doc::from_smiles(
        "[CH3:1][C:2](=[O:3])[OH:4].[OH:5][CH2:6][CH3:7]>>[CH3:1][C:2](=[O:3])[O:5][CH2:6][CH3:7].[OH2:4]",
    )
    .unwrap();
    assert_eq!(d.arrows.len(), 1);
    d.atoms[0].rxn.auto_map = true;
    let pairs = |d: &Doc| {
        let mut v: Vec<(String, u16)> = d.atoms.iter().filter(|a| a.map != 0).map(|a| (a.e.clone(), a.map)).collect();
        v.sort();
        v
    };
    let want = pairs(&d);
    assert_eq!(want.len(), 14);
    let xml = d.cdxml();
    assert!(xml.contains("ReactionStepAtomMap="), "{xml}");
    for back in [via_cdxml(&d), via_cdx(&d)] {
        assert_eq!(pairs(&back), want);
    }
    // Without Bondpaper's own node maps, ChemDraw's step maps alone pair
    // the same atoms (map numbers may be renumbered).
    let bare = xml.split(" BondpaperMap=\"").enumerate().map(|(i, s)| if i == 0 { s.to_string() } else { s.split_once('"').unwrap().1.to_string() }).collect::<String>();
    let back = Doc::parse(&bare, "cdxml").unwrap();
    assert_eq!(back.atoms.iter().filter(|a| a.map != 0).count(), 14);
    for (i, a) in back.atoms.iter().enumerate() {
        for (j, b) in back.atoms.iter().enumerate() {
            if i < j && a.map != 0 {
                assert_eq!(a.map == b.map, d.atoms[i].map == d.atoms[j].map, "{i} {j}");
            }
        }
    }
    // A fresh mapped drawing saves as CDXML now.
    let e = crate::editor::Editor { doc: d, ..Default::default() };
    let (ext, why) = crate::prefs::with_test(crate::prefs::Prefs::default(), || crate::prefs::save_choice(&e));
    assert_eq!((ext, why), ("cdxml", None));
}

#[test]
fn captions_turn_with_rotate_and_read_after_flip() {
    use crate::captions::Caption;
    let mut d = Doc::default();
    d.notes.push(Caption::plain(V::new(100., 100.), "label".into()));
    let s = crate::selection::Selection { notes: vec![0], ..Default::default() };
    crate::transform::rotate_doc(&mut d, &s, V::new(100., 100.), 30f32.to_radians());
    assert!((d.notes[0].2.angle - 30.).abs() < 1e-2, "{}", d.notes[0].2.angle);
    // Flip horizontal: the text mirrors its direction and stays readable.
    s.map(&mut d, |p| V::new(200. - p.x, p.y));
    assert!((d.notes[0].2.angle - 330.).abs() < 1e-2, "{}", d.notes[0].2.angle);
    // Rotated spans reach the screen, SVG and EMF.
    let spans: Vec<_> = d
        .marks(false)
        .into_iter()
        .filter_map(|m| match m {
            crate::render::Mark::CaptionSpan(s) => Some(s.angle),
            _ => None,
        })
        .collect();
    assert!(!spans.is_empty() && spans.iter().all(|a| (a.to_degrees() - 330.).abs() < 1e-2));
    assert!(d.svg(false).contains("rotate("));
    let emf = crate::emf::write(&d, false);
    let esc = crate::imgexport::escapement(330f32.to_radians());
    assert_eq!(esc, 300);
    assert!(emf.windows(8).any(|w| w == [esc.to_le_bytes(), esc.to_le_bytes()].concat()));
    // Through CDXML the angle comes back.
    assert!((via_cdxml(&d).notes[0].2.angle - 330.).abs() < 1e-2);
}

#[test]
fn stacked_below_command_puts_hydrogens_under_the_element() {
    use crate::commands::Cmd;
    let mut d = Doc::default();
    let o = d.add(V::ZERO, "O");
    let c = d.add(V::new(crate::model::L, 0.), "C");
    d.link(o, c, 1);
    let mut e = crate::editor::Editor::default();
    e.change(d);
    e.selection.atoms = vec![0];
    assert!(e.enabled(Cmd::StackedBelow));
    e.exec(Cmd::StackedBelow, &eframe::egui::Context::default());
    assert_eq!(e.doc.atoms[0].label_fmt.align, crate::textfmt::LabelAlign::Below);
    let h = e
        .doc
        .base_marks(false)
        .into_iter()
        .find_map(|m| match m {
            crate::render::Mark::Text(p, t, ..) if t == "H" => Some(p),
            _ => None,
        })
        .unwrap();
    assert!(h.y > 10. && h.x.abs() < 6., "{h:?}");
    assert!(crate::menus::TEXT_MENU.contains(&Cmd::StackedBelow));
    // It writes LabelAlignment="Below" and reads back.
    let xml = e.doc.cdxml();
    assert!(xml.contains(r#"LabelAlignment="Below""#), "{xml}");
    assert_eq!(via_cdx(&e.doc).atoms[0].label_fmt.align, crate::textfmt::LabelAlign::Below);
}

#[test]
fn old_documents_and_bondpaper_presets_are_unchanged() {
    // A preset head size written by Bondpaper stays a preset.
    let mut d = Doc::from_smiles("CC>>CO").unwrap();
    d.arrows[0].5.size = crate::arrows::Size::Small;
    let back = via_cdxml(&d);
    assert!(back.arrows[0].5.exact.is_none());
    assert_eq!(back.arrows[0].5.size, crate::arrows::Size::Small);
    // Serialized documents without the new fields load with defaults.
    let json = serde_json::to_string(&Doc::from_smiles("CCO").unwrap()).unwrap();
    assert!(!json.contains("display") && !json.contains("attach"));
}

#[test]
fn a_manual_atom_map_is_written_under_chemdraws_manual_cdx_tag() {
    // ChemDraw 23 reads CDX tag 0x0c08 as the automatic map and 0x0c09 as
    // the manual one (checked in ChemDraw on 2026-12-17).
    let d = Doc::from_smiles("[CH3:1][CH2:2][OH:3]>>[CH3:1][CH:2]=[O:3]").unwrap();
    let xml = d.cdxml();
    assert!(xml.contains("ReactionStepAtomMapManual="), "{xml}");
    assert!(!xml.contains("ReactionStepAtomMapAuto="), "{xml}");
    let cdx = d.to_cdx().unwrap();
    let has = |t: u16| cdx.windows(2).any(|w| w == t.to_le_bytes());
    assert!(has(0x0c09), "manual map tag missing");
    assert!(!has(0x0c08), "manual map written under the automatic tag");
    let back = via_cdx(&d);
    assert!(back.cdxml().contains("ReactionStepAtomMapManual="));
}
