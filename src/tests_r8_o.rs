//! R8-O: orbitals, arcs, single brackets, daggers, Newman projections and
//! embedded pictures, read from ChemDraw, drawn like ChemDraw on screen and
//! in every exporter, and written back as ChemDraw's own objects.
//!
//! Fixtures are written by hand; when ChemDraw is installed the corpus test
//! also reads every document it ships (nothing is copied from them).
use crate::figures::{Figure, FigureKind, Pen, Shade};
use crate::imgexport::{export, ImageFormat, ImageOptions};
use crate::model::Doc;
use crate::orbitals::{parse, Fill, TYPE_NAMES};
use crate::render::Mark;
use emath::vec2;
use std::collections::BTreeMap;
use std::path::{Path, PathBuf};

fn via_cdxml(d: &Doc) -> Doc {
    Doc::parse(&d.cdxml(), "cdxml").unwrap()
}
fn via_cdx(d: &Doc) -> Doc {
    Doc::from_cdx(&d.to_cdx().unwrap()).unwrap()
}
fn page(body: &str) -> String {
    format!(
        r#"<?xml version="1.0" encoding="UTF-8"?>
<CDXML BondLength="14.4" LineWidth="0.6">
<colortable><color r="1" g="1" b="1"/><color r="0" g="0" b="0"/><color r="0" g="0" b="1"/><color r="0.2" g="0.2" b="0.4"/></colortable>
<page id="1">{body}</page></CDXML>"#
    )
}
/// Every orbital of `d` by ChemDraw type.
fn types(d: &Doc) -> Vec<String> {
    d.figures.iter().filter_map(crate::orbitals::type_name).collect()
}

#[test]
fn every_orbital_type_reads_and_writes_back_exactly() {
    let mut body = String::new();
    for (i, t) in TYPE_NAMES.iter().enumerate() {
        let x = 30. + 40. * (i % 9) as f32;
        let y = 40. + 60. * (i / 9) as f32;
        // Lobes as ChemDraw writes them: only BoundingBox (major end, centre).
        body += &format!(r#"<graphic id="{}" Z="{}" color="4" GraphicType="Orbital" OrbitalType="{t}" BoundingBox="{x} {} {x} {y}"/>"#, i + 2, i + 2, y - 15.);
    }
    let d = Doc::parse(&page(&body), "cdxml").unwrap();
    assert_eq!(types(&d), TYPE_NAMES.map(String::from).to_vec());
    for (f, t) in d.figures.iter().zip(TYPE_NAMES) {
        let (kind, minus, fill) = parse(t).unwrap();
        assert_eq!((f.kind, f.minus), (kind, minus), "{t}");
        assert_eq!(f.pen.filled, fill != Fill::Open, "{t}");
        if fill == Fill::Shaded {
            assert_eq!(f.pen.shade, Shade::Shaded, "{t}")
        }
        if f.pen.filled {
            // ChemDraw fills with the object colour.
            assert_eq!(f.pen.fill, [0, 0, 255], "{t}")
        }
    }
    for e in [via_cdxml(&d), via_cdx(&d)] {
        assert_eq!(types(&e), TYPE_NAMES.map(String::from).to_vec());
    }
    let xml = d.cdxml();
    for t in TYPE_NAMES {
        assert!(xml.contains(&format!(r#"OrbitalType="{t}""#)), "{t}")
    }
    assert!(!xml.contains("FillType"), "orbitals keep their fill in the type");
    assert_eq!(crate::savefmt::losses(&d, "cdxml").unwrap(), None);
    assert_eq!(crate::savefmt::losses(&d, "cdx").unwrap(), None);
}

#[test]
fn chemdraw_orbital_geometry() {
    let xml = page(
        r#"<graphic id="2" color="4" GraphicType="Orbital" OrbitalType="lobeShaded" BoundingBox="100 70 100 100"/>
<graphic id="3" color="4" GraphicType="Orbital" OrbitalType="s" OvalType="Circle" FadePercent="300" BoundingBox="220 100 200 100" Center3D="200 100 0" MajorAxisEnd3D="220 100 0" MinorAxisEnd3D="200 120 0"/>
<graphic id="4" color="4" GraphicType="Orbital" OrbitalType="oval" BoundingBox="324 106 300 100" Center3D="300 100 0" MajorAxisEnd3D="324 106 0" MinorAxisEnd3D="326.7 75 0"/>"#,
    );
    let d = Doc::parse(&xml, "cdxml").unwrap();
    let k = crate::model::L / 14.4;
    let lobe = &d.figures[0];
    // The lobe runs from its base (the centre) to the tip, 30 pt long and
    // a third as wide on each side.
    assert_eq!(lobe.kind, FigureKind::SpLobe);
    assert!((lobe.x.length() - 30. * k).abs() < 1e-3 && lobe.x.y < 0.);
    assert!((lobe.y.length() - 0.33 * 30. * k).abs() < 1e-2);
    let s = &d.figures[1];
    assert_eq!(s.kind, FigureKind::SOrbital);
    assert!((s.x.length() - 20. * k).abs() < 1e-3 && (s.y.length() - 20. * k).abs() < 1e-3);
    assert_eq!(s.look.fade, Some(300));
    // An oval given by conjugate axes keeps its shape with principal axes.
    let ov = &d.figures[2];
    assert_eq!(ov.kind, FigureKind::Sigma);
    assert!(ov.valid() && ov.x.normalized().dot(ov.y.normalized()).abs() < 0.01);
    // Same area: π·|a×b| for conjugate semi-diameters.
    let (a, b) = (vec2(24., 6.), vec2(26.7, -25.));
    let area = (a.x * b.y - a.y * b.x).abs() * k * k;
    assert!((ov.x.length() * ov.y.length() - area).abs() / area < 0.01);
}

/// The colour at drawing point `p`, rendered at one pixel per unit on white.
fn pixel(d: &Doc, p: emath::Vec2) -> [u8; 3] {
    let px = d.raster(true, 1, true).unwrap();
    // The SVG view starts 60 units before the drawing's bounds.
    let lo = d.drawing_bounds().0 - emath::Vec2::splat(60.);
    let c = px.pixel((p.x - lo.x) as u32, (p.y - lo.y) as u32).unwrap();
    [c.red(), c.green(), c.blue()]
}

#[test]
fn orbitals_draw_like_chemdraw_in_png() {
    // A p orbital: the first lobe solid blue, the other open (white) and
    // opaque over a line drawn under it.
    let mut d = Doc::default();
    let pen = Pen { rgb: [0, 0, 255], ..Pen::default() };
    let mut line = Figure::new(FigureKind::Line, vec2(-100., 60.), vec2(100., 60.), Pen { rgb: [255, 0, 0], width: 4., ..Pen::default() });
    line.pen.filled = false;
    d.figures.push(line);
    let mut p = Figure::new(FigureKind::POrbital, vec2(-1., -1.), vec2(1., 1.), pen);
    p.center = vec2(0., 0.);
    p.x = vec2(0., -100.);
    p.y = vec2(33., 0.);
    crate::orbitals::set_fill(&mut p, Fill::Filled);
    d.figures.push(p);
    assert_eq!(pixel(&d, vec2(0., -66.)), [0, 0, 255], "filled phase");
    assert_eq!(pixel(&d, vec2(0., 75.)), [255, 255, 255], "open phase is white");
    assert_eq!(pixel(&d, vec2(0., 60.)), [255, 255, 255], "open phase hides the line");
    assert_eq!(pixel(&d, vec2(-95., 60.)), [255, 0, 0], "the line outside");
    // Swapping phases fills the other lobe.
    crate::orbitals::swap_phases(&mut d.figures[1]);
    assert_eq!(pixel(&d, vec2(0., 75.)), [0, 0, 255]);
    // A hollow orbital with FadePercent is filled with that tint.
    d.figures[1].pen.filled = false;
    d.figures[1].look.fade = Some(300);
    assert_eq!(pixel(&d, vec2(0., 75.)), crate::fills::faded([0, 0, 255], 300));
    // Shaded: light near the upper left of a lobe, the full colour at the rim.
    let mut s = Doc::default();
    let mut o = Figure::new(FigureKind::SOrbital, vec2(-60., -60.), vec2(60., 60.), pen);
    crate::orbitals::set_fill(&mut o, Fill::Shaded);
    s.figures.push(o);
    let light = pixel(&s, vec2(-15., -15.));
    let rim = pixel(&s, vec2(50., 20.));
    assert!(light[0] > 150 && rim[0] < 60 && rim[2] > 200, "{light:?} {rim:?}");
}

#[test]
fn every_exporter_draws_the_orbital_phases() {
    let mut d = Doc::default();
    let mut f = Figure::new(FigureKind::Hybrid, vec2(-1., -1.), vec2(1., 1.), Pen { rgb: [10, 20, 200], ..Pen::default() });
    f.center = vec2(0., 0.);
    f.x = vec2(80., 0.);
    f.y = vec2(0., 26.);
    crate::orbitals::set_fill(&mut f, Fill::Filled);
    d.figures.push(f);
    let o = ImageOptions { dpi: 72, ..Default::default() };
    for fmt in [ImageFormat::Png, ImageFormat::Emf, ImageFormat::Wmf, ImageFormat::Eps, ImageFormat::Jpg] {
        assert!(export(&d, fmt, true, o).unwrap().len() > 200, "{fmt:?}");
    }
    // SVG and EPS fill the large lobe in the colour and the small one white.
    let svg = d.svg(true);
    assert!(svg.contains("#0a14c8") || svg.contains("rgb(10,20,200)"), "colour fill in SVG");
    assert!(svg.to_lowercase().contains("#ffffff") || svg.contains("rgb(255,255,255)"), "white phase in SVG");
    let eps = String::from_utf8_lossy(&crate::eps::write(&d, true)).to_string();
    assert!(eps.contains("1 1 1") || eps.contains("1.000 1.000 1.000"), "white phase in EPS");
    let pdf = crate::print::pdf(&d, true, "orbitals").unwrap();
    assert!(pdf.starts_with(b"%PDF"));
    // The marks: one filled with the colour, one open.
    let marks: Vec<_> = d.figures[0].marks().collect();
    let fills: Vec<[u8; 3]> = marks
        .iter()
        .filter_map(|m| match m {
            Mark::Path(_, p) if p.filled => Some(p.fill),
            _ => None,
        })
        .collect();
    assert_eq!(fills, vec![[10, 20, 200], [255, 255, 255]]);
    // The minus phase fills the small lobe.
    d.figures[0].minus = true;
    let fills: Vec<[u8; 3]> = d.figures[0]
        .marks()
        .filter_map(|m| match m {
            Mark::Path(_, p) if p.filled => Some(p.fill),
            _ => None,
        })
        .collect();
    assert_eq!(fills, vec![[255, 255, 255], [10, 20, 200]]);
}

/// One drawing of every figure kind in plain, filled, shaded and shadowed
/// form.
fn all_kinds() -> Doc {
    let mut d = Doc::default();
    for (n, k) in FigureKind::ALL.into_iter().enumerate() {
        for (m, style) in ["plain", "filled", "shaded", "shadow"].into_iter().enumerate() {
            let p = vec2(120. * m as f32, 90. * n as f32);
            let mut f = Figure::new(k, p, p + vec2(70., 50.), Pen { rgb: [20, 40, 160], ..Pen::default() });
            if k.orbital() {
                f.center = p + vec2(35., 25.);
                f.x = vec2(30., 0.);
                f.y = vec2(0., 30. * crate::orbitals::default_minor(k));
            }
            match style {
                "filled" if k.closed() => {
                    f.pen.filled = true;
                    f.pen.opacity = 100;
                    f.pen.fill = f.pen.rgb;
                    f.pen.phases = false;
                }
                "shaded" if k.closed() => {
                    f.pen.filled = true;
                    f.pen.opacity = 100;
                    f.pen.fill = f.pen.rgb;
                    f.pen.shade = Shade::Shaded;
                    f.pen.phases = false;
                }
                "shadow" if k.closed() && !k.orbital() => f.shadow = true,
                "shadow" if matches!(k, FigureKind::Hybrid | FigureKind::Dz2) => f.minus = true,
                _ => {}
            }
            if k.paired() {
                f.label = "n".into()
            }
            assert!(f.valid(), "{k:?} {style}");
            d.figures.push(f);
        }
    }
    d
}

#[test]
fn every_kind_and_fill_round_trips_through_cdxml_and_cdx() {
    let d = all_kinds();
    for (how, e) in [("cdxml", via_cdxml(&d)), ("cdx", via_cdx(&d))] {
        assert_eq!(e.figures.len(), d.figures.len(), "{how}");
        let shift = e.figures[0].center - d.figures[0].center;
        for (a, b) in d.figures.iter().zip(&e.figures) {
            let what = format!("{how} {:?} filled={} shade={:?}", a.kind, a.pen.filled, a.pen.shade);
            assert_eq!(a.kind, b.kind, "{what}");
            assert_eq!(a.pen.filled, b.pen.filled, "{what}");
            if a.pen.filled {
                assert_eq!(a.pen.shade, b.pen.shade, "{what}")
            }
            assert_eq!(a.shadow, b.shadow, "{what}");
            assert_eq!(a.minus, b.minus, "{what}");
            assert!((a.center + shift - b.center).length() < 0.05, "{what}: {:?} {:?}", a.center + shift, b.center);
            if a.kind != FigureKind::Polygon && a.kind != FigureKind::Curve {
                assert!((a.x - b.x).length() < 0.05 || (a.x + b.x).length() < 0.05 && a.kind.single(), "{what}: {:?} {:?}", a.x, b.x);
                assert!((a.y.length() - b.y.length()).abs() < 0.1, "{what}: {:?} {:?}", a.y, b.y);
            }
        }
    }
    assert_eq!(crate::savefmt::losses(&d, "cdxml").unwrap(), None);
    assert_eq!(crate::savefmt::new_document_format(&d).0, "cdxml");
    // ChemDraw's own elements for the kinds it has.
    let xml = d.cdxml();
    for needle in [
        r#"GraphicType="Arc""#,
        r#"AngularSize="#,
        r#"BracketType="Square""#,
        r#"BracketType="Round""#,
        r#"BracketType="Curly""#,
        r#"SymbolType="Dagger""#,
        r#"SymbolType="DoubleDagger""#,
        r#"OrbitalType="s""#,
        r#"OrbitalType="ovalShaded""#,
        r#"OrbitalType="lobeFilled""#,
        r#"OrbitalType="hybridMinus""#,
        r#"OrbitalType="dz2Minus""#,
        r#"OrbitalType="dxyShaded""#,
    ] {
        assert!(xml.contains(needle), "{needle}")
    }
    assert!(!xml.contains(r#"BondpaperKind="Arc90" GraphicType="Orbital""#));
}

#[test]
fn losses_report_orbital_types_and_native_kinds() {
    let d = all_kinds();
    let c = crate::orbitals::counts(&d);
    let n = |name: &str| c.iter().find(|x| x.1 == name).map_or(0, |x| x.0);
    assert_eq!(n("pShaded"), 1);
    assert_eq!(n("hybridMinus"), 1);
    assert_eq!(n("Single bracket"), 4);
    assert_eq!(n("Arc 90°"), 4);
    // A format that changed an orbital's type would be reported.
    let mut other = d.clone();
    for f in &mut other.figures {
        f.minus = false
    }
    let lost: usize = c.iter().zip(crate::orbitals::counts(&other)).filter(|(a, b)| b.0 < a.0).count();
    assert!(lost >= 2);
}

#[test]
fn native_arcs_brackets_and_daggers_from_chemdraw() {
    let xml = page(
        r#"<graphic id="2" GraphicType="Arc" BoundingBox="190.13 249.76 229.13 288.75" AngularSize="-90"/>
<graphic id="3" GraphicType="Arc" ArrowType="FullHead" BoundingBox="164.62 339 153.37 261.75" AngularSize="90"/>
<graphic id="4" GraphicType="Bracket" BracketType="Curly" LipSize="60" BoundingBox="452 538.5 153 538.5"/>
<graphic id="5" GraphicType="Bracket" BracketType="Round" BoundingBox="40 40 40 100"/>
<graphic id="6" GraphicType="Symbol" SymbolType="Dagger" BoundingBox="300 300 306 312"/>
<graphic id="7" GraphicType="Symbol" SymbolType="DoubleDagger" BoundingBox="320 300 326 312"/>"#,
    );
    let d = Doc::parse(&xml, "cdxml").unwrap();
    let kinds: Vec<FigureKind> = d.figures.iter().map(|f| f.kind).collect();
    use FigureKind::*;
    for k in [Arc90, Brace, Paren, Dagger, DoubleDagger] {
        assert!(kinds.contains(&k), "{k:?} in {kinds:?}")
    }
    assert_eq!(kinds.iter().filter(|k| **k == Arc90).count(), 2);
    assert!(d.figures.iter().any(|f| f.kind == Arc90 && f.pen.end == crate::figures::Tip::Full));
    // The brace stays one brace (not a pair) with its lips above it.
    let b = d.figures.iter().find(|f| f.kind == Brace).unwrap();
    assert!(b.y.y < 0.);
    for e in [via_cdxml(&d), via_cdx(&d)] {
        let back: Vec<FigureKind> = e.figures.iter().map(|f| f.kind).collect();
        assert_eq!(back, kinds);
    }
    // Arcs, braces and daggers are the ChemDraw elements in the output.
    let out = d.cdxml();
    assert_eq!(out.matches(r#"GraphicType="Arc""#).count(), 2);
    assert!(out.contains(r#"BracketType="Curly" LipSize="60""#));
    assert!(out.contains(r#"SymbolType="DoubleDagger""#));
}

#[test]
fn polymer_brackets_drawn_as_two_singles_become_one_pair() {
    // A bracketed group whose sides are two single square brackets, as
    // ChemDraw writes them.
    let xml = page(
        r#"<fragment id="10"><n id="11" p="100 100"/><n id="12" p="114.4 100"/><b id="13" B="11" E="12"/></fragment>
<graphic id="20" GraphicType="Bracket" BracketType="Square" LipSize="60" BoundingBox="130 80 130 120"/>
<graphic id="21" GraphicType="Bracket" BracketType="Square" LipSize="60" BoundingBox="85 120 85 80"/>
<bracketedgroup id="30" BracketedObjectIDs="11 12" BracketUsage="MultipleGroup" RepeatCount="3"><bracketattachment id="31" GraphicID="20"/><bracketattachment id="32" GraphicID="21"/></bracketedgroup>"#,
    );
    let d = Doc::parse(&xml, "cdxml").unwrap();
    assert_eq!(d.figures.len(), 1, "{:?}", d.figures.iter().map(|f| f.kind).collect::<Vec<_>>());
    let f = &d.figures[0];
    assert_eq!(f.kind, FigureKind::Brackets);
    assert!(f.semantic.is_some());
    // Spines where ChemDraw drew them.
    let k = crate::model::L / 14.4;
    assert!((f.x.length() * 2. - 45. * k).abs() < 0.05);
    assert!((f.y.length() * 2. - 40. * k).abs() < 0.05);
}

#[test]
fn newman_projection_from_chemdraw() {
    // Back atom 3 with a bond down, an open s orbital, front atom 7 with a
    // bond up, both atoms at the same place (as ChemDraw's Newman template).
    let xml = page(
        r#"<fragment id="1"><n id="3" p="100 100" Z="1"/><n id="4" p="100 130" Z="2"/><b id="5" B="3" E="4" Z="3"/></fragment>
<graphic id="6" Z="4" GraphicType="Orbital" OrbitalType="s" OvalType="Circle" BoundingBox="100 113 100 100" Center3D="100 100 0" MajorAxisEnd3D="100 113 0" MinorAxisEnd3D="87 100 0"/>
<fragment id="2"><n id="7" p="100 100" Z="5"/><n id="8" p="100 70" Z="6"/><b id="9" B="7" E="8" Z="7"/></fragment>"#,
    );
    let d = Doc::parse(&xml, "cdxml").unwrap();
    assert_eq!(d.atoms.len(), 4);
    let k = crate::model::L / 14.4;
    let c = d.figures[0].center;
    let lines: Vec<(emath::Vec2, emath::Vec2)> = d
        .base_marks(false)
        .into_iter()
        .filter_map(|m| match m {
            Mark::Line(a, b) => Some((a, b)),
            _ => None,
        })
        .collect();
    // The back bond starts on the rim (13 pt below the centre).
    assert!(lines.iter().any(|(a, b)| ((a.y.min(b.y) - c.y) - 13. * k).abs() < 0.5), "{lines:?}");
    // The front bond reaches the centre.
    assert!(lines.iter().any(|(a, b)| (a.y.max(b.y) - c.y).abs() < 0.5), "{lines:?}");
    // The circle is opaque white inside.
    let fill = d.figures[0].marks().find_map(|m| match m {
        Mark::Path(_, p) if p.filled => Some((p.fill, p.opacity)),
        _ => None,
    });
    assert_eq!(fill, Some(([255, 255, 255], 100)));
}

fn png_hex(w: u32, h: u32, rgba: [u8; 4]) -> String {
    let img = image::RgbaImage::from_pixel(w, h, image::Rgba(rgba));
    let mut out = vec![];
    image::DynamicImage::ImageRgba8(img).write_to(&mut std::io::Cursor::new(&mut out), image::ImageFormat::Png).unwrap();
    out.iter().map(|b| format!("{b:02X}")).collect()
}

#[test]
fn embedded_pictures_are_drawn() {
    let xml = page(&format!(
        r#"<embeddedobject id="2" BoundingBox="50 50 90 80" PNG="{}"/>
<embeddedobject id="3" BoundingBox="150 50 190 80" EnhancedMetafile="0102"/>"#,
        png_hex(16, 12, [0, 160, 0, 255])
    ));
    let d = Doc::parse(&xml, "cdxml").unwrap();
    assert_eq!(d.figures.len(), 2);
    let pic = &d.figures[0];
    // The picture's pixels, not the placeholder text.
    let marks: Vec<Mark> = pic.marks().collect();
    assert!(!marks.iter().any(|m| matches!(m, Mark::Text(..))));
    assert!(marks.iter().any(|m| matches!(m, Mark::Path(_, p) if p.filled && p.fill[1] > 150 && p.fill[0] == 0)));
    // The metafile-only picture keeps its placeholder.
    assert!(d.figures[1].marks().any(|m| matches!(m, Mark::Text(..))));
    // The size shown on placeholders decodes the hexadecimal data.
    assert_eq!(pic.embedded.as_ref().unwrap().pixels, Some((16, 12)));
    // Every exporter draws it; the PNG has green where the picture is.
    let mut only = d.clone();
    only.figures.truncate(1);
    let mid = pixel(&only, pic.center);
    assert!(mid[1] > 140 && mid[0] < 30 && mid[2] < 30, "{mid:?}");
    let o = ImageOptions { dpi: 72, ..Default::default() };
    for fmt in [ImageFormat::Png, ImageFormat::Emf, ImageFormat::Wmf, ImageFormat::Eps, ImageFormat::Jpg] {
        assert!(export(&only, fmt, true, o).unwrap().len() > 100, "{fmt:?}");
    }
    assert!(crate::print::pdf(&only, true, "picture").unwrap().starts_with(b"%PDF"));
    // Saving writes the picture data back unchanged.
    let back = via_cdxml(&d);
    assert_eq!(back.figures[0].embedded, d.figures[0].embedded);
}

// ----------------------------------------------------------- the corpus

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

/// Counts by object type: every `OrbitalType` value, native arcs, single
/// brackets outside bracketed groups and dagger symbols.
fn raw_counts(text: &str) -> Option<BTreeMap<String, usize>> {
    let doc = roxmltree::Document::parse_with_options(text, roxmltree::ParsingOptions { allow_dtd: true, ..Default::default() }).ok()?;
    let grouped: Vec<&str> = doc.descendants().filter(|n| n.has_tag_name("bracketattachment")).filter_map(|n| n.attribute("GraphicID")).collect();
    let mut c = BTreeMap::new();
    for n in doc.descendants().filter(|n| n.has_tag_name("graphic") && n.attribute("SupersededBy").is_none()) {
        let key = match n.attribute("GraphicType") {
            Some("Orbital") => n.attribute("OrbitalType").unwrap_or("").to_string(),
            Some("Arc") => "arc".into(),
            Some("Bracket") if matches!(n.attribute("BracketType"), Some("Square" | "Round" | "Curly")) => {
                if n.attribute("id").is_some_and(|id| grouped.contains(&id)) {
                    "grouped single".into()
                } else {
                    format!("single {}", n.attribute("BracketType").unwrap_or(""))
                }
            }
            Some("Symbol") if matches!(n.attribute("SymbolType"), Some("Dagger" | "DoubleDagger")) => n.attribute("SymbolType").unwrap_or("").into(),
            _ => continue,
        };
        *c.entry(key).or_insert(0) += 1;
    }
    Some(c)
}
/// The same counts from a document; a paired bracket made from two grouped
/// singles counts as two.
fn doc_counts(d: &Doc, grouped: usize) -> BTreeMap<String, usize> {
    let mut c: BTreeMap<String, usize> = crate::orbitals::corpus_counts(d);
    use FigureKind::*;
    for f in &d.figures {
        let key = match f.kind {
            Arc90 | Arc120 | Arc180 | Arc270 => "arc",
            Bracket => "single Square",
            Paren => "single Round",
            Brace => "single Curly",
            Dagger => "Dagger",
            DoubleDagger => "DoubleDagger",
            _ => continue,
        };
        *c.entry(key.into()).or_insert(0) += 1;
    }
    if grouped > 0 {
        c.insert("grouped single".into(), grouped);
    }
    c
}

#[test]
fn corpus_orbital_arc_and_bracket_counts_match_the_files_and_survive_cdxml_and_cdx() {
    let Some(dir) = chemdraw_dir() else { return };
    let mut files = vec![];
    walk(&dir, &mut files);
    let mut total: BTreeMap<String, usize> = BTreeMap::new();
    let mut bad = vec![];
    for p in &files {
        let name = p.file_name().unwrap().to_string_lossy().to_string();
        let Ok(text) = std::fs::read_to_string(p) else { continue };
        let Some(raw) = raw_counts(&text) else { continue };
        if raw.is_empty() {
            continue;
        }
        let Ok(d) = Doc::parse(&text, "cdxml") else { continue };
        // Grouped singles become paired brackets: two singles per pair.
        let grouped = raw.get("grouped single").copied().unwrap_or(0);
        let pairs = d.figures.iter().filter(|f| f.kind.paired()).count();
        let g = if grouped > 0 && pairs * 2 >= grouped { grouped } else { 0 };
        let c = doc_counts(&d, g);
        for (k, v) in &c {
            *total.entry(k.clone()).or_insert(0) += v
        }
        let (x, y) = (doc_counts(&via_cdxml(&d), g), doc_counts(&via_cdx(&d), g));
        if c != raw || x != c || y != c {
            bad.push(format!("{name}: raw {raw:?}\n open {c:?}\n cdxml {x:?}\n cdx {y:?}"))
        }
    }
    assert!(bad.is_empty(), "{} files differ:\n{}", bad.len(), bad.join("\n"));
    println!("corpus orbital/arc/bracket totals {total:?} over {} files", files.len());
    let orbitals: usize = TYPE_NAMES.iter().filter_map(|t| total.get(*t)).sum();
    assert!(orbitals >= 600, "{total:?}");
}

#[test]
fn named_samples_open_like_chemdraw() {
    let Some(dir) = chemdraw_dir() else { return };
    let mut files = vec![];
    walk(&dir, &mut files);
    let open = |name: &str| {
        let p = files.iter().find(|p| p.file_stem().is_some_and(|s| s.to_string_lossy() == name))?;
        Some(Doc::parse(&std::fs::read_to_string(p).ok()?, "cdxml").unwrap())
    };
    let count = |d: &Doc, t: &str| types(d).iter().filter(|x| *x == t).count();
    if let Some(d) = open("Carbon Hybridization") {
        assert_eq!((count(&d, "lobe"), count(&d, "lobeFilled"), count(&d, "lobeShaded")), (14, 12, 167));
        // Lobes are slim teardrops, not tall loops: a third as wide as long.
        for f in d.figures.iter().filter(|f| f.kind == FigureKind::SpLobe) {
            assert!((f.y.length() / f.x.length() - 0.33).abs() < 0.01 || f.x.length() < 1.01);
        }
        // The footer pictures are drawn from their JPEG data.
        let pics: Vec<&Figure> = d.figures.iter().filter(|f| f.embedded.is_some()).collect();
        assert_eq!(pics.len(), 2);
        assert!(pics.iter().all(|f| crate::pictures::marks(f).is_some_and(|m| m.len() > 10)));
    }
    if let Some(d) = open("Alcohol Metabolism") {
        // "Fatty Acid Spiral" and "Lipogenesis" are shaded spheres.
        assert_eq!(count(&d, "sShaded"), 2);
        assert!(d.figures.iter().filter(|f| f.kind == FigureKind::SOrbital).all(|f| (f.x.length() / f.y.length() - 1.).abs() < 0.01));
    }
    if let Some(d) = open("Stereoisomerism") {
        // Seven Newman projections: each back atom's bonds start at the rim.
        let circles: Vec<&Figure> = d.figures.iter().filter(|f| f.kind == FigureKind::SOrbital).collect();
        assert_eq!(circles.len(), 7);
        for c in circles {
            let back = (0..d.atoms.len()).find(|&i| crate::newman::clip(&d, i, vec2(1., 0.)).is_some() && (d.atoms[i].p - c.center).length() < 0.05 * c.x.length());
            assert!(back.is_some(), "a back atom at {:?}", c.center);
        }
    }
    if let Some(d) = open("Grignard C-C") {
        // Grey-blue circles: hollow s orbitals filled with their 30 % tint.
        let s: Vec<&Figure> = d.figures.iter().filter(|f| f.kind == FigureKind::SOrbital).collect();
        assert_eq!(s.len(), 20);
        assert!(s.iter().all(|f| f.look.fade == Some(300) && !f.pen.filled));
    }
}
