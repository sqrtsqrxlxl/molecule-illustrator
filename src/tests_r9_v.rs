//! R9-V: the visual remainder of round 9 (backlog9 R9-2, V1–V9) and the
//! text-size check (reverse check R4). Fixtures are written by hand; the
//! installed ChemDraw files are only read, when present.
use crate::model::Doc;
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

/// Width in points of each one-line, unrotated caption of `xml` as Bondpaper
/// lays it out, paired with the width ChemDraw stored in its BoundingBox.
fn caption_widths(xml: &str) -> Vec<(String, f32, f32)> {
    let Ok(d) = Doc::parse(xml, "cdxml") else { return vec![] };
    let opts = roxmltree::ParsingOptions { allow_dtd: true, ..Default::default() };
    let Ok(tree) = roxmltree::Document::parse_with_options(xml, opts) else { return vec![] };
    let k = d.style.scale;
    let stored: Vec<(emath::Vec2, f32, String)> = tree
        .descendants()
        .filter(|n| n.has_tag_name("t") && n.parent().is_some_and(|p| p.has_tag_name("page") || p.has_tag_name("group")))
        .filter(|n| n.attribute("RotationAngle").is_none() && n.attribute("LineStarts").is_none())
        .filter_map(|n| {
            let p: Vec<f32> = n.attribute("p")?.split_whitespace().filter_map(|v| v.parse().ok()).collect();
            let b: Vec<f32> = n.attribute("BoundingBox")?.split_whitespace().filter_map(|v| v.parse().ok()).collect();
            let text: String = n.descendants().filter(|c| c.is_text()).filter_map(|c| c.text()).collect();
            (p.len() == 2 && b.len() == 4 && !text.contains(['\n', '\r'])).then(|| (emath::vec2(p[0], p[1]), b[2] - b[0], text))
        })
        .collect();
    let mut out = vec![];
    for note in &d.notes {
        if note.1.contains('\n') || note.2.angle != 0. || note.2.wrap.is_some() || note.1.trim_end() != note.1 || note.1.trim().is_empty() {
            continue;
        }
        if note.2.align != crate::captions::Justify::Left {
            continue;
        }
        let at = note.baseline_anchor(d.style.caption) * k;
        let Some((_, w, text)) = stored.iter().find(|(p, _, t)| (*p - at).length() < 0.6 && *t == note.1) else { continue };
        let (rect, _) = note.layout(d.style);
        out.push((text.clone(), rect.width() * k, *w));
    }
    out
}

/// R4: Bondpaper's captions are as wide as ChemDraw's. ChemDraw stores the
/// box each caption occupies; Bondpaper's layout width (which the canvas,
/// via `screen_text`, and every exporter draw) matches it within 3 % for
/// nearly every caption of the installed documents.
#[test]
fn caption_widths_match_chemdraws_stored_boxes() {
    let Some(dir) = chemdraw_dir() else { return };
    if !crate::captions::face_installed() {
        return;
    }
    let mut files = vec![];
    walk(&dir, &mut files);
    let mut ratios = vec![];
    let mut seven = vec![];
    for f in &files {
        let Ok(xml) = std::fs::read_to_string(f) else { continue };
        let name = f.file_stem().unwrap().to_string_lossy().to_string();
        let shot = [
            "Alcohol Metabolism",
            "Alkenes",
            "Carbon Hybridization",
            "Grignard C-C",
            "HIV Infections",
            "Nucleophilic Substitution Sn2",
            "Stereoisomerism",
        ]
        .contains(&name.as_str())
            && f.to_string_lossy().contains("Samples");
        for (_, ours, theirs) in caption_widths(&xml) {
            if theirs < 8. {
                continue; // one or two characters: rounding dominates
            }
            ratios.push(ours / theirs);
            if shot {
                seven.push(ours / theirs)
            }
        }
    }
    if ratios.len() < 50 {
        return;
    }
    ratios.sort_by(f32::total_cmp);
    let median = ratios[ratios.len() / 2];
    let within = ratios.iter().filter(|r| (**r - 1.).abs() <= 0.03).count() as f32 / ratios.len() as f32;
    println!("{} captions, median {median:.4}, {:.1} % within 3 %", ratios.len(), within * 100.);
    assert!((median - 1.).abs() < 0.01, "median ratio {median}");
    assert!(within > 0.97, "{within}");
    if !seven.is_empty() {
        seven.sort_by(f32::total_cmp);
        let m = seven[seven.len() / 2];
        let w = seven.iter().filter(|r| (**r - 1.).abs() <= 0.03).count() as f32 / seven.len() as f32;
        println!("7 screenshot samples: {} captions, median {m:.4}, {:.1} % within 3 %", seven.len(), w * 100.);
        assert!((m - 1.).abs() < 0.01 && w > 0.9, "{m} {w}");
    }
}

/// R4: a ChemDraw document that names a style face ("Arial Black", as the
/// mTor and Vasopressin Samples do) is measured, drawn and exported in that
/// face, not in plain Arial: the text is as wide as ChemDraw's.
#[test]
fn style_named_faces_are_measured_and_exported_in_their_own_weight() {
    let Some(black) = crate::fonts::metrics("Arial Black", false, false) else { return };
    assert!(black.weight().to_number() >= 800, "{:?}", black.weight());
    let wide: f32 = crate::captions::advances("Raptor", 0, 10., Some("Arial Black")).iter().sum();
    let plain: f32 = crate::captions::advances("Raptor", 0, 10., None).iter().sum();
    assert!(wide > plain * 1.15, "{wide} {plain}");
    // A hand-written caption in that face: its laid-out width is Arial
    // Black's, and the SVG asks for weight 900 with Arial as the family.
    let xml = r#"<CDXML BondLength="14.4"><fonttable><font id="3" charset="iso-8859-1" name="Arial"/><font id="9" charset="iso-8859-1" name="Arial Black"/></fonttable><page id="1">
        <t id="2" p="100 100"><s font="9" size="10">Raptor</s></t></page></CDXML>"#;
    let d = Doc::parse(xml, "cdxml").unwrap();
    let (rect, spans) = d.notes[0].layout(d.style);
    assert!((rect.width() * d.style.scale / wide - 1.).abs() < 0.01, "{} {wide}", rect.width() * d.style.scale);
    let svg = spans[0].svg();
    assert!(svg.contains(r#"font-family="Arial Black,Arial""#) && svg.contains(r#"font-weight="900""#), "{svg}");
    // Faces whose name is a family keep their name alone.
    assert_eq!(crate::fonts::svg_face("Times New Roman"), ("Times New Roman".to_string(), None, None));
    assert_eq!(crate::fonts::svg_face("Arial Narrow").2, Some("condensed"));
}


/// V7: a written label ChemDraw stacks ("N" over "H", LabelAlignment
/// Below) puts the H's baseline 0.83 em under the N's, where ChemDraw's
/// own box for it ends, and right under the N.
#[test]
fn a_stacked_written_label_keeps_chemdraws_line_pitch() {
    let xml = r#"<CDXML BondLength="14.4" LabelSize="10"><page id="1"><fragment id="1">
    <n id="2" p="40 30"/>
    <n id="3" p="28 37" Element="7" NumHydrogens="1"><t p="24.4 40.9" BoundingBox="24.4 32.56 31.62 49.25" LabelJustification="Left" LabelAlignment="Below"><s font="3" size="10" face="96">N</s><s font="3" size="10" face="96">H</s></t></n>
    <n id="4" p="14 37"/>
    <b id="5" B="2" E="3"/><b id="6" B="3" E="4"/></fragment></page></CDXML>"#;
    let d = Doc::parse(xml, "cdxml").unwrap();
    let k = d.style.scale;
    let marks = crate::labeltext::marks(&d, 1).expect("written label");
    let span = |t: &str| {
        marks.iter().find_map(|m| match m {
            crate::render::Mark::CaptionSpan(s) if s.text == t => Some((s.p * k, s.width() * k)),
            _ => None,
        })
    };
    let ((n, nw), (h, hw)) = (span("N").unwrap(), span("H").unwrap());
    let base = |centre: f32| centre + crate::chemtext::BASE * 10.;
    assert!((base(n.y) - 40.9).abs() < 0.3, "{n:?}");
    // ChemDraw's box ends at the H's baseline.
    assert!((base(h.y) - 49.25).abs() < 0.3, "{h:?}");
    assert!(((n.x + nw / 2.) - (h.x + hw / 2.)).abs() < 0.2, "{n:?} {h:?}");
    // A generated stacked H (no written text) uses the same pitch.
    let mut e = d.clone();
    e.atoms[1].written = None;
    let pitch: Vec<f32> = e
        .base_marks(false)
        .into_iter()
        .filter_map(|m| match m {
            crate::render::Mark::Text(p, t, _, _) if t == "N" || t == "H" => Some(p.y * k),
            _ => None,
        })
        .collect();
    if pitch.len() == 2 {
        assert!(((pitch[1] - pitch[0]).abs() - 8.3).abs() < 0.3, "{pitch:?}");
    }
}

/// V6: a micelle membrane is drawn as ChemDraw draws it: small heads,
/// close together, whose outer edge is where the object's box ends, so a
/// filled disc drawn over its tails leaves the heads whole.
#[test]
fn a_micelle_has_chemdraws_dense_small_heads() {
    // Centre (100, 100), tail circle radius 60, element size 4 pt.
    let xml = r#"<CDXML BondLength="14.4"><colortable><color r="1" g="1" b="1"/><color r="0" g="0" b="0"/><color r="1" g="0" b="0"/></colortable><page id="1"><group id="1"><bioshape id="2" xyz="100 100 0" BioShapeType="MembraneMicelle" MajorAxisEnd3D="40 100 0" MinorAxisEnd3D="100 100 0" MembraneElementSize="4" FillType="None" color="4" FadePercent="300"/></group></page></CDXML>"#;
    let d = Doc::parse(xml, "cdxml").unwrap();
    let k = d.style.scale;
    let c = emath::vec2(100., 100.);
    let heads: Vec<(emath::Vec2, f32)> = d.figures[0]
        .marks()
        .filter_map(|m| match m {
            crate::render::Mark::Path(p, _) if p.len() == 11 => {
                let centre = p[..10].iter().fold(emath::Vec2::ZERO, |s, v| s + *v) / 10. * k;
                Some((centre, (p[0] * k - centre).length()))
            }
            _ => None,
        })
        .collect();
    // About 2π·60 / (0.9 · 4) ≈ 105 heads of radius 0.4 · 4.
    assert!((100..=110).contains(&heads.len()), "{}", heads.len());
    for (h, r) in &heads {
        assert!((r - 1.6).abs() < 0.1, "{r}");
        let outer = (*h - c).length() + r;
        // The outer edge at 60 + 5.2 · 4 = 80.8 pt.
        assert!((outer - 80.8).abs() < 0.3, "{outer}");
    }
}

/// V9: a solid arrowhead with ChemDraw's exact geometry is outlined with
/// the arrow's line, as ChemDraw draws it (fuller than its bare polygon).
#[test]
fn a_chemdraw_solid_head_is_outlined_with_the_arrow_line() {
    let xml = r#"<CDXML BondLength="14.4" LineWidth="0.6"><page id="1">
    <arrow id="2" LineWidth="1.44" ArrowheadHead="Full" ArrowheadType="Solid" HeadSize="1290" ArrowheadCenterSize="1129" ArrowheadWidth="200" Tail3D="100 200 0" Head3D="100 100 0"/></page></CDXML>"#;
    let d = Doc::parse(xml, "cdxml").unwrap();
    let k = d.style.scale;
    let marks = crate::visual_fix::arrow_marks(&d, 0);
    let mut filled = 0;
    let mut outline = vec![];
    for m in &marks {
        if let crate::render::Mark::Path(p, pen) = m {
            if pen.filled && !pen.outline {
                filled += 1
            } else if p.len() == 2 && p.iter().all(|v| v.y * k < 120.) {
                outline.push(pen.width * k)
            }
        }
    }
    assert_eq!(filled, 2, "{}", marks.len());
    // Two wings, two edges each, at 1.44 pt.
    assert_eq!(outline.len(), 4, "{outline:?}");
    assert!(outline.iter().all(|w| (w - 1.44).abs() < 0.01), "{outline:?}");
    // Its drawn width: polygon 5.76 pt plus one line width.
    let xs: Vec<f32> = marks
        .iter()
        .filter_map(|m| match m {
            crate::render::Mark::Path(p, pen) => Some(p.iter().map(move |v| (v.x * k, pen.width * k * 0.5)).collect::<Vec<_>>()),
            _ => None,
        })
        .flatten()
        .flat_map(|(x, h)| [x - h, x + h])
        .collect();
    let w = xs.iter().cloned().fold(f32::MIN, f32::max) - xs.iter().cloned().fold(f32::MAX, f32::min);
    assert!((w - 7.2).abs() < 0.1, "{w}");
}
