//! R8-T: text and captions as ChemDraw lays them out — Symbol runs, the
//! invisible lone carbon, baseline anchoring and line pitch, formula
//! context, labels kept as written, D/T, and caption wrap widths.
//!
//! Fixtures are written by hand; the corpus test reads the installed
//! ChemDraw documents when they exist (nothing is copied from them).
use crate::captions::Caption;
use crate::imgexport::{export, ImageFormat, ImageOptions};
use crate::model::Doc;
use eframe::egui::{vec2, Vec2 as V};
use std::path::{Path, PathBuf};

/// BondLength 24 makes one CDXML point two drawing units.
const K: f32 = crate::model::L / 24.;

fn doc(body: &str) -> Doc {
    let text = format!(
        r#"<?xml version="1.0" encoding="UTF-8"?>
<CDXML BondLength="24" CaptionSize="10" LabelSize="10">
<fonttable><font id="3" charset="iso-8859-1" name="Arial"/><font id="7" charset="Unknown" name="Symbol"/><font id="9" charset="iso-8859-1" name="Arial Bold"/></fonttable>
<colortable><color r="1" g="1" b="1"/><color r="0" g="0" b="0"/><color r="1" g="0" b="0"/></colortable>
<page id="1">{body}</page>
</CDXML>"#
    );
    Doc::parse(&text, "cdxml").unwrap()
}
fn via_cdxml(d: &Doc) -> Doc {
    Doc::parse(&d.cdxml(), "cdxml").unwrap()
}
fn via_cdx(d: &Doc) -> Doc {
    Doc::from_cdx(&d.to_cdx().unwrap()).unwrap()
}
fn via_bond(d: &Doc) -> Doc {
    Doc::parse(&serde_json::to_string(d).unwrap(), "bond").unwrap()
}
fn spans(c: &Caption, d: &Doc) -> Vec<crate::captions::Span> {
    c.layout(d.style).1
}
fn near(a: V, b: V) -> bool {
    (a - b).length() < 0.05
}

// ------------------------------------------------------------ (1) Symbol

#[test]
fn only_symbol_runs_become_greek() {
    let d = doc(r#"<t id="2" p="100 100"><s font="7" size="10">a</s><s font="3" size="10">-D-Glucose (alpha)</s></t>"#);
    let c = &d.notes[0];
    assert_eq!(c.1, "α-D-Glucose (alpha)");
    // The caption keeps Arial: Symbol was only the first run's font.
    assert_eq!(c.2.font, None);
    for back in [via_cdxml(&d), via_cdx(&d), via_bond(&d)] {
        assert_eq!(back.notes[0].1, "α-D-Glucose (alpha)");
    }
    // "Arial Bold" is Arial with the bold face.
    let d = doc(r#"<t id="2" p="100 100"><s font="9" size="10">Bold</s></t>"#);
    assert_eq!(d.notes[0].2.font, None);
    assert!(d.notes[0].faces().iter().all(|f| f.flags & 1 == 1));
}

// --------------------------------------------------------- (2) lone carbon

#[test]
fn an_unlabeled_lone_carbon_is_invisible_as_in_chemdraw() {
    let d = doc(r#"<fragment id="2"><n id="3" p="100 100"/></fragment><t id="4" p="10 10"><s font="3" size="10">x</s></t>"#);
    assert_eq!(d.atoms[0].show_c, Some(false));
    let svg = d.svg(true);
    assert!(!svg.contains(">C<") && !svg.contains(">H<"), "{svg}");
    // It stays invisible through every format.
    for back in [via_cdxml(&d), via_cdx(&d), via_bond(&d)] {
        assert!(!back.svg(true).contains(">C<"));
    }
    // A methane drawn in Bondpaper is shown, and ChemDraw gets its text.
    let m = Doc::from_smiles("C").unwrap();
    assert!(m.svg(true).contains(">C<"));
    let x = m.cdxml();
    assert!(x.contains("<t "), "{x}");
    assert!(via_cdxml(&m).svg(true).contains(">C<"));
    // A carbon that has a text object in the file is shown.
    let d = doc(r#"<fragment id="2"><n id="3" p="100 100" NumHydrogens="4"><t p="96 104" BoundingBox="96 96 118 106"><s font="3" size="10" face="96">CH4</s></t></n></fragment>"#);
    assert_ne!(d.atoms[0].show_c, Some(false));
    assert!(d.svg(true).contains(">CH<"));
}

// ------------------------------------------------- (3) anchoring, metrics

#[test]
fn caption_p_is_the_first_baseline_for_every_justification() {
    for just in ["Left", "Center", "Right"] {
        let d = doc(&format!(r#"<t id="2" p="100 100" Justification="{just}"><s font="3" size="10">Text</s></t>"#));
        let c = &d.notes[0];
        assert!(near(c.baseline_anchor(d.style.caption), vec2(100., 100.) * K), "{just}");
        // The ink sits above the baseline, the descent below.
        let (r, _) = c.layout(d.style);
        assert!(r.min.y < 100. * K - 8. * K && r.max.y > 100. * K && r.max.y < 100. * K + 4. * K, "{just} {r:?}");
        let x = match just {
            "Left" => r.min.x,
            "Right" => r.max.x,
            _ => r.center().x,
        };
        assert!((x - 100. * K).abs() < 1., "{just} {r:?}");
        // Saving moves the drawing to the page margin; the baseline keeps
        // its place against the second caption's.
        let two = doc(&format!(
            r#"<t id="2" p="100 100" Justification="{just}"><s font="3" size="10">Text</s></t><t id="3" p="200 160"><s font="3" size="20">Big</s></t>"#
        ));
        let rel = |d: &Doc| d.notes[0].baseline_anchor(d.style.caption) - d.notes[1].baseline_anchor(d.style.caption);
        assert!(near(rel(&two), vec2(-100., -60.) * K), "{just}");
        for back in [via_cdxml(&two), via_cdx(&two), via_bond(&two)] {
            assert!(near(rel(&back), vec2(-100., -60.) * K), "{just} {:?}", rel(&back));
        }
    }
}

#[test]
fn a_rotated_caption_keeps_its_baseline_point() {
    let d = doc(r#"<t id="2" p="100 100" RotationAngle="5898240"><s font="3" size="10">Rotated</s></t>"#);
    let c = &d.notes[0];
    assert!((c.2.angle - 90.).abs() < 0.01 || (c.2.angle + 270.).abs() < 0.01 || (c.2.angle - 270.).abs() < 0.01, "{}", c.2.angle);
    assert!(near(c.baseline_anchor(d.style.caption), vec2(100., 100.) * K));
    // The line's centre lies left of the baseline point, a third of an em
    // towards the ascent turned by 90°.
    assert!((c.0.y - 100. * K).abs() < 0.05 && (c.0.x - 100. * K).abs() > 1., "{:?}", c.0);
    let off = |d: &Doc| d.notes[0].0 - d.notes[0].baseline_anchor(d.style.caption);
    for back in [via_cdxml(&d), via_cdx(&d)] {
        assert!(near(off(&back), off(&d)), "{:?} {:?}", off(&back), off(&d));
    }
}

#[test]
fn automatic_line_pitch_is_that_of_chemdraw() {
    let d = doc(r#"<t id="2" p="100 100"><s font="3" size="10">one
two
three</s></t>"#);
    let s = spans(&d.notes[0], &d);
    assert_eq!(s.len(), 3);
    let pitch = (s[1].p.y - s[0].p.y) / s[0].size;
    assert!((pitch - crate::chemtext::AUTO_PITCH).abs() < 0.01, "{pitch}");
    assert!(((s[2].p.y - s[1].p.y) / s[0].size - pitch).abs() < 0.01);
    // An explicit LineHeight in points is kept.
    let d = doc(r#"<t id="2" p="100 100" LineHeight="20"><s font="3" size="10">one
two</s></t>"#);
    let s = spans(&d.notes[0], &d);
    assert!(((s[1].p.y - s[0].p.y) - 20. * K).abs() < 0.1, "{:?}", s[1].p.y - s[0].p.y);
}

#[test]
fn mixed_sizes_share_one_baseline() {
    let d = doc(r#"<t id="2" p="100 100"><s font="3" size="20">Big</s><s font="3" size="10">small</s></t>"#);
    let s = spans(&d.notes[0], &d);
    assert_eq!(s.len(), 2);
    let base = |x: &crate::captions::Span| x.p.y + crate::chemtext::BASE * x.size;
    assert!((base(&s[0]) - base(&s[1])).abs() < 0.05, "{} {}", base(&s[0]), base(&s[1]));
    assert!((base(&s[0]) - 100. * K).abs() < 0.05);
    // The size is read in points.
    assert!((s[0].size - 20. * K).abs() < 0.01 && (s[1].size - 10. * K).abs() < 0.01);
    // The second run starts where the first one ends.
    assert!((s[1].p.x - (s[0].p.x + s[0].width())).abs() < 0.5, "{s:?}");
}

// ------------------------------------------------------ (4) script spacing

#[test]
fn scripts_and_the_formula_face_follow_their_context() {
    // "2. H2O2" in Formula face: the leading step number stays normal.
    let d = doc(r#"<t id="2" p="100 100"><s font="3" size="10" face="96">2. H2O2</s></t>"#);
    let f: Vec<u8> = d.notes[0].faces().iter().map(|f| f.flags & 96).collect();
    assert_eq!(f, [0, 0, 0, 0, 32, 0, 32]);
    // Runs are read together: the hyphen of "DMSO-H2O" is not raised.
    let d = doc(r#"<t id="2" p="100 100"><s font="3" size="10" face="96">DMSO</s><s font="7" size="10" face="96">-</s><s font="3" size="10" face="96">H2O</s></t>"#);
    let f: Vec<u8> = d.notes[0].faces().iter().map(|f| f.flags & 96).collect();
    assert_eq!(f, [0, 0, 0, 0, 0, 0, 32, 0]);
    // A charge after a formula is raised; the text after a subscript
    // continues right after it.
    let d = doc(r#"<t id="2" p="100 100"><s font="3" size="10" face="96">H3O+ x</s></t>"#);
    let c = &d.notes[0];
    assert_eq!(c.faces()[3].flags & 96, 64);
    let s = spans(c, &d);
    for w in s.windows(2) {
        assert!((w[1].p.x - (w[0].p.x + w[0].width())).abs() < 0.5, "{s:?}");
    }
}

// ---------------------------------------------------- (5, 6) written labels

const H2O: &str = r#"<fragment id="2"><n id="3" p="100 100" Element="8" NumHydrogens="2"><t p="96.4 103.9" BoundingBox="96.4 95 117 106" LabelJustification="Left"><s font="3" size="10" face="96">H2O</s></t></n></fragment>"#;

#[test]
fn labels_are_shown_as_chemdraw_wrote_them() {
    let d = doc(H2O);
    let svg = d.svg(true);
    let (h, o) = (svg.find(">H<").expect("H"), svg.find(">O<").expect("O"));
    assert!(h < o, "H2O, not OH2: {svg}");
    // Kept through CDXML, CDX and .bond.
    for (how, back) in [("cdxml", via_cdxml(&d)), ("cdx", via_cdx(&d)), ("bond", via_bond(&d))] {
        assert!(crate::labeltext::current(&back, 0).is_some(), "{how}");
        assert_eq!(crate::labeltext::current(&back, 0).unwrap().1, "H2O", "{how}");
    }
    assert_eq!(crate::savefmt::losses(&d, "cdxml").unwrap(), None);
    // Editing the atom drops the written text.
    let mut e = d.clone();
    e.atoms[0].e = "S".into();
    assert!(crate::labeltext::current(&e, 0).is_none());
    // Reagent text in a fragment node stays as written, at its size.
    let d = doc(r#"<fragment id="2"><n id="3" p="100 100" NodeType="Unspecified"><t p="96 104" BoundingBox="96 92 140 106"><s font="3" size="14" face="96">KMnO4</s></t></n></fragment>"#);
    let s = crate::labeltext::marks(&d, 0).expect("written");
    let text: String = s
        .iter()
        .filter_map(|m| match m {
            crate::render::Mark::CaptionSpan(s) => Some(s.text.clone()),
            _ => None,
        })
        .collect();
    assert_eq!(text, "KMnO4");
    assert!(s.iter().any(|m| matches!(m, crate::render::Mark::CaptionSpan(s) if (s.size - 14. * K).abs() < 0.01)));
}

#[test]
fn right_justified_formula_labels_read_towards_their_bond() {
    let mut c = Caption::plain(V::ZERO, "CO2H".into());
    c.2.align = crate::captions::Justify::Right;
    let mut faces = c.faces();
    faces[2].flags = 32;
    c.set_faces(&faces);
    let r = crate::labeltext::reversed(&c);
    assert_eq!(r.1, "HO2C");
    // The subscript moves with its digit.
    assert_eq!(r.faces().iter().map(|f| f.flags).collect::<Vec<_>>(), [0, 0, 32, 0]);
    c.1 = "COOH".into();
    assert_eq!(crate::labeltext::reversed(&c).1, "HOOC");
    c.1 = "CH3".into();
    assert_eq!(crate::labeltext::reversed(&c).1, "H3C");
    // Not a formula: kept as written.
    c.1 = "(R)-x".into();
    assert_eq!(crate::labeltext::reversed(&c).1, "(R)-x");
}

#[test]
fn written_labels_draw_without_gaps() {
    // "COOH" as one run: one span, advancing glyph by glyph.
    let d = doc(r#"<fragment id="2"><n id="3" p="100 100" NodeType="Fragment"><t p="96 104" BoundingBox="96 95 124 106"><s font="3" size="10" face="96">COOH</s></t></n></fragment>"#);
    let m = crate::labeltext::marks(&d, 0).expect("written");
    let spans: Vec<&crate::captions::Span> = m
        .iter()
        .filter_map(|m| match m {
            crate::render::Mark::CaptionSpan(s) => Some(s),
            _ => None,
        })
        .collect();
    assert_eq!(spans.len(), 1);
    let w: f32 = crate::captions::advances("COOH", 0, 10. * K, None).iter().sum();
    assert!((spans[0].width() - w).abs() < 0.01);
    // "CH2OH" with its subscript: each span starts where the last ends.
    let d = doc(r#"<fragment id="2"><n id="3" p="100 100" NodeType="Fragment"><t p="96 104" BoundingBox="96 95 130 106"><s font="3" size="10" face="96">CH2OH</s></t></n></fragment>"#);
    let m = crate::labeltext::marks(&d, 0).expect("written");
    let spans: Vec<&crate::captions::Span> = m
        .iter()
        .filter_map(|m| match m {
            crate::render::Mark::CaptionSpan(s) => Some(s),
            _ => None,
        })
        .collect();
    assert_eq!(spans.len(), 3);
    for w in spans.windows(2) {
        assert!((w[1].p.x - (w[0].p.x + w[0].width())).abs() < 0.5);
    }
}

#[test]
fn deuterium_and_tritium_show_as_d_and_t() {
    let mut d = Doc::from_smiles("[2H]C([3H])Cl").unwrap();
    let svg = d.svg(true);
    assert!(svg.contains(">D<") && svg.contains(">T<"), "{svg}");
    assert!(!svg.contains(">2<"));
    let i = d.atoms.iter().position(|a| a.isotope == 2).unwrap();
    assert_eq!(crate::textfmt::display_text(&d, i), "D");
    d.atoms[i].isotope = 13;
    d.atoms[i].e = "C".into();
    assert!(crate::textfmt::display_text(&d, i).starts_with("13"));
}

// ---------------------------------------------------------- (7) wrapping

const WRAPPED: &str = r#"<t id="2" p="100 100" WordWrapWidth="40.5"><s font="3" size="10">alpha beta gamma</s></t>"#;

#[test]
fn wrap_width_is_read_written_and_wraps_the_text() {
    let d = doc(WRAPPED);
    let c = &d.notes[0];
    assert!((c.2.wrap.unwrap() - 40.5 * K).abs() < 0.01);
    let s = spans(c, &d);
    assert_eq!(s.iter().map(|s| s.text.trim()).collect::<Vec<_>>(), ["alpha", "beta", "gamma"]);
    for (how, back) in [("cdxml", via_cdxml(&d)), ("cdx", via_cdx(&d)), ("bond", via_bond(&d))] {
        let w = back.notes[0].2.wrap.unwrap_or_default();
        assert!((w - 40.5 * K).abs() < 0.01, "{how}: {w}");
    }
    assert!(d.cdxml().contains(r#"WordWrapWidth="40.5""#));
    // CDX holds the native INT16 property 0x0703 too, which ChemDraw reads.
    let cdx = d.to_cdx().unwrap();
    assert!(cdx.windows(6).any(|w| w == [0x03, 0x07, 2, 0, 41, 0]), "native WordWrapWidth");
    // A whole-point width needs only the native property.
    let d = doc(r#"<t id="2" p="100 100" WordWrapWidth="40"><s font="3" size="10">alpha beta gamma</s></t>"#);
    assert!((via_cdx(&d).notes[0].2.wrap.unwrap() - 40. * K).abs() < 0.01);
    // Formats without wrap widths report the loss (RDfiles keep captions
    // as data fields).
    let mut r = Doc::from_smiles("CCO").unwrap();
    r.notes.push(d.notes[0].clone());
    assert_eq!(crate::savefmt::losses(&r, "rdf").unwrap().as_deref(), Some("1 caption wrap widths"));
    assert_eq!(crate::savefmt::losses(&d, "cdxml").unwrap(), None);
    assert_eq!(crate::savefmt::losses(&d, "cdx").unwrap(), None);
}

#[test]
fn every_exporter_draws_wrapped_lines_and_written_labels() {
    let d = doc(&format!("{WRAPPED}{H2O}"));
    let svg = d.svg(true);
    assert!(svg.contains(">alpha<") && svg.contains(">gamma<") && !svg.contains("alpha beta"), "{svg}");
    let eps = String::from_utf8_lossy(&crate::eps::write(&d, true)).to_string();
    assert!(eps.contains("(alpha) show") && eps.contains("(gamma) show") && eps.contains("(H) show"), "{eps}");
    let utf16 = |s: &str| s.encode_utf16().flat_map(|u| u.to_le_bytes()).collect::<Vec<u8>>();
    let has = |hay: &[u8], needle: &[u8]| hay.windows(needle.len()).any(|w| w == needle);
    let emf = export(&d, ImageFormat::Emf, true, ImageOptions::default()).unwrap();
    assert!(has(&emf, &utf16("alpha")) && has(&emf, &utf16("gamma")) && !has(&emf, &utf16("alpha beta")));
    // (Without the embedded CDX, which holds the caption's whole text.)
    let wmf = crate::emf::wmf::write(&d, true, None);
    assert!(has(&wmf, b"alpha") && has(&wmf, b"gamma") && !has(&wmf, b"alpha beta"));
    let pages = crate::print::page_svgs(&d, true, "x");
    assert!(pages[0].contains(">alpha<") && pages[0].contains(">gamma<"));
    assert!(crate::print::pdf(&d, true, "x").unwrap().starts_with(b"%PDF"));
    // PNG: the wrapped caption is three lines tall.
    let ink_rows = |d: &Doc| {
        let png = export(d, ImageFormat::Png, true, ImageOptions { dpi: 72, transparent: true }).unwrap();
        image::load_from_memory(&png).unwrap().to_rgba8().height()
    };
    let mut one = d.clone();
    one.atoms.clear();
    let mut flat = one.clone();
    flat.notes[0].2.wrap = None;
    assert!(ink_rows(&one) > ink_rows(&flat) + 10, "{} {}", ink_rows(&one), ink_rows(&flat));
}

// ------------------------------------------------------- installed corpus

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

#[test]
fn installed_wrap_widths_and_label_texts_survive_round_trips() {
    let Some(dir) = chemdraw_dir() else { return };
    let mut files = vec![];
    walk(&dir, &mut files);
    // Captions and label texts kept as written both carry wrap widths.
    let widths = |d: &Doc| -> Vec<i64> {
        let labels = (0..d.atoms.len()).filter_map(|i| crate::labeltext::current(d, i));
        let mut v: Vec<i64> = d.notes.iter().chain(labels).filter_map(|c| c.2.wrap).map(|w| (w * 100.).round() as i64).collect();
        v.sort();
        v
    };
    let written = |d: &Doc| (0..d.atoms.len()).filter(|&i| crate::labeltext::current(d, i).is_some()).count();
    let (mut wrapped, mut labels, mut opened) = (0, 0, 0);
    let mut bad = vec![];
    for p in &files {
        let name = p.file_name().unwrap().to_string_lossy().to_string();
        let Ok(text) = std::fs::read_to_string(p) else { continue };
        let Ok(d) = Doc::parse(&text, "cdxml") else { continue };
        opened += 1;
        // Every WordWrapWidth in the file is read.
        let in_file = text.matches(" WordWrapWidth=").count();
        let w = widths(&d);
        if w.len() != in_file {
            bad.push(format!("{name}: {} of {in_file} wrap widths read", w.len()))
        }
        wrapped += w.len();
        labels += written(&d);
        for (how, back) in [("cdxml", via_cdxml(&d)), ("cdx", via_cdx(&d))] {
            if widths(&back) != w {
                bad.push(format!("{name} via {how}: {:?} became {:?}", w, widths(&back)))
            }
            if written(&back) != written(&d) {
                bad.push(format!("{name} via {how}: {} label texts became {}", written(&d), written(&back)))
            }
        }
    }
    assert!(bad.is_empty(), "{}", bad.join("\n"));
    println!("{opened} documents, {wrapped} wrapped captions, {labels} label texts");
    assert!(wrapped > 0 && labels > 0);
}

#[test]
fn installed_cyclic_peptide_wraps_into_chemdraw_lines() {
    let Some(dir) = chemdraw_dir() else { return };
    let mut files = vec![];
    walk(&dir, &mut files);
    let Some(p) = files.iter().find(|p| p.file_stem().is_some_and(|s| s.to_string_lossy() == "Cyclic Peptide")) else { return };
    let d = Doc::parse(&std::fs::read_to_string(p).unwrap(), "cdxml").unwrap();
    // ChemDraw's LineStarts give 2 lines for the SMILES and 4 for the InChI.
    let mut rows: Vec<usize> = d
        .notes
        .iter()
        .filter(|c| c.2.wrap.is_some() && c.1.len() > 100)
        .map(|c| {
            let mut ys: Vec<i64> = spans(c, &d).iter().map(|s| (s.p.y * 10.).round() as i64).collect();
            ys.dedup();
            ys.len()
        })
        .collect();
    rows.sort();
    assert_eq!(rows, [2, 4]);
}

#[test]
fn label_runs_keep_their_own_colours() {
    // Colour 0 is black: "CH3" red and "MgBr" black in one label.
    let d = doc(r#"<fragment id="2"><n id="3" p="100 100" NodeType="Fragment" color="4"><t p="96 104" BoundingBox="96 92 150 106" color="4"><s font="3" size="10" color="4" face="97">CH3</s><s font="3" size="10" color="0" face="97">MgBr</s></t></n></fragment>"#);
    let c = crate::labeltext::current(&d, 0).expect("written");
    let colors: Vec<Option<[u8; 3]>> = c.faces().iter().map(|f| f.color).collect();
    assert_eq!(colors[0], Some([255, 0, 0]));
    // (Black is the foreground ink, as for atoms and shapes, and is
    // written back as colour 0, R11-4.)
    assert_eq!(colors[3], Some(crate::fidelity::INK_RGB));
    let back = via_cdxml(&d);
    let c = crate::labeltext::current(&back, 0).expect("written");
    assert_eq!(c.faces()[3].color, Some(crate::fidelity::INK_RGB));
    let x = d.cdxml();
    let run = x.split("<s ").find(|s| s.contains(">MgBr</s>")).unwrap_or("");
    assert!(run.contains(r#"color="0""#), "{x}");
}

/// A residue nickname whose name starts with a Symbol letter ("bAla"
/// shown as βAla) keeps its nickname through CDXML and CDX while its
/// written label text is kept (integration of R8-T with residue labels).
#[test]
fn a_symbol_nickname_keeps_its_name_through_round_trips() {
    let d = doc(
        r#"<fragment id="2"><n id="3" p="100 100" NodeType="Nickname"><fragment id="4"><n id="5" p="100 100" Element="7"/></fragment><t p="95 104" BoundingBox="90 96 115 106" LabelJustification="Center" Justification="Center"><s font="7" size="10">b</s><s font="3" size="10">Ala</s></t></n><n id="6" p="124 100"/><b id="7" B="3" E="6"/></fragment>"#,
    );
    let i = d.atoms.iter().position(|a| a.e == "bAla").expect("bAla read");
    assert!(crate::labeltext::current(&d, i).is_some_and(|c| c.1.contains('β')));
    for (how, back) in [("cdxml", via_cdxml(&d)), ("cdx", via_cdx(&d))] {
        assert!(back.atoms.iter().any(|a| a.e == "bAla"), "{how}: {:?}", back.atoms.iter().map(|a| &a.e).collect::<Vec<_>>());
    }
}
