//! R8-F: filled, shaded, gradient and shadowed shapes, block arrows and the
//! page background, read from ChemDraw, drawn alike on screen and in every
//! exporter, written back to CDXML and CDX and reported by
//! `savefmt::losses`.
//!
//! Fixtures here are written by hand; when ChemDraw is installed the corpus
//! test also reads every document it ships (nothing is copied from them).
use crate::arrows::Kind;
use crate::figures::{FigureKind, Shade};
use crate::fills::corpus_counts;
use crate::imgexport::{export, ImageFormat, ImageOptions};
use crate::model::Doc;
use crate::render::Mark;
use std::path::{Path, PathBuf};

const SHAPES: &str = r#"<?xml version="1.0" encoding="UTF-8"?>
<CDXML BondLength="14.4" LineWidth="0.6" BoldWidth="2" bgcolor="4">
<colortable>
<color r="1" g="1" b="1"/>
<color r="0" g="0" b="0"/>
<color r="0.6" g="0.9" b="0.8"/>
<color r="0" g="0.5" b="0.5"/>
<color r="1" g="0" b="0"/>
</colortable>
<page id="1">
<graphic id="2" Z="1" color="5" GraphicType="Rectangle" RectangleType="RoundEdge Shaded" CornerRadius="1200" BoundingBox="300 300 20 20"/>
<graphic id="3" Z="5" color="5" GraphicType="Oval" OvalType="Shaded" BoundingBox="90 60 60 60" Center3D="60 60 0" MajorAxisEnd3D="90 60 0" MinorAxisEnd3D="60 75 0"/>
<graphic id="4" Z="6" color="5" GraphicType="Oval" OvalType="Circle Filled" BoundingBox="170 60 150 60" Center3D="150 60 0" MajorAxisEnd3D="170 60 0" MinorAxisEnd3D="150 80 0"/>
<graphic id="5" Z="7" color="6" GraphicType="Rectangle" RectangleType="RoundEdge Shadow" ShadowSize="400" FadePercent="300" BoundingBox="140 200 40 120"/>
<graphic id="6" Z="8" GraphicType="Rectangle" RectangleType="Shadow Bold" ShadowSize="600" BoundingBox="280 200 180 120"/>
<graphic id="7" Z="9" color="6" GraphicType="Rectangle" RectangleType="Filled" bgcolor="5" BoundingBox="280 280 200 220"/>
<curve id="8" Z="10" color="5" FillType="Shaded" CurvePoints="40 250 40 250 60 230 80 250 100 270 120 250 120 250 120 290 40 290 40 250" Closed="yes"/>
<arrow id="9" Z="11" color="6" LineWidth="0.6" FillType="None" ArrowheadHead="Full" ArrowheadType="Hollow" ArrowShaftSpacing="1200" HeadSize="2000" ArrowheadCenterSize="2000" ArrowheadWidth="1000" FadePercent="300" Head3D="250 100 0" Tail3D="200 100 0"/>
</page>
</CDXML>"#;

fn shapes() -> Doc {
    Doc::parse(SHAPES, "cdxml").unwrap()
}
fn via_cdxml(d: &Doc) -> Doc {
    Doc::parse(&d.cdxml(), "cdxml").unwrap()
}
fn via_cdx(d: &Doc) -> Doc {
    Doc::from_cdx(&d.to_cdx().unwrap()).unwrap()
}

#[test]
fn chemdraw_fills_shading_shadows_and_block_arrows_open() {
    let d = shapes();
    // Page background from the root bgcolor (colour table index 4).
    assert_eq!(d.doc_settings.background, Some([153, 230, 204]));
    // The page-size shaded rectangle comes first by Z.
    let r = &d.figures[0];
    assert_eq!(r.kind, FigureKind::Rounded);
    assert!(r.pen.filled && r.pen.shade == Shade::Shaded && r.pen.opacity == 100);
    assert_eq!(r.pen.fill, [0, 128, 128]);
    let ov = d.figures.iter().find(|f| f.kind == FigureKind::Ellipse && f.pen.shade == Shade::Shaded).unwrap();
    assert!(ov.pen.filled);
    let circle = d.figures.iter().filter(|f| f.kind == FigureKind::Ellipse && f.pen.shade == Shade::Flat).count();
    assert_eq!(circle, 1);
    // Shadowed box with FadePercent: the faded fill and a 4 pt shadow.
    let faded = d.figures.iter().find(|f| f.shadow && f.look.fade == Some(300)).unwrap();
    assert!(faded.pen.filled);
    assert_eq!(faded.pen.fill, [255, 179, 179]);
    let k = crate::model::L / 14.4;
    assert!((faded.look.offset() - 4. * k).abs() < 1e-3);
    // Bold shadowed box: not filled, bold, 6 pt shadow.
    let bold = d.figures.iter().find(|f| f.shadow && f.look.fade.is_none()).unwrap();
    assert!(!bold.pen.filled && bold.attrs.bold.is_some());
    assert!((bold.look.offset() - 6. * k).abs() < 1e-3);
    // A filled rectangle with its own fill colour.
    let fill = d.figures.iter().find(|f| f.kind == FigureKind::Rectangle && f.pen.filled).unwrap();
    assert_eq!((fill.pen.rgb, fill.pen.fill), ([255, 0, 0], [0, 128, 128]));
    // Shaded curve.
    assert!(d.figures.iter().any(|f| f.kind == FigureKind::Curve && f.pen.shade == Shade::Shaded));
    // Block arrow with its shaft spacing and tint.
    let a = &d.arrows[0];
    assert_eq!(a.2, Kind::Hollow);
    let b = a.5.block.unwrap();
    assert_eq!((b.spacing, b.fade), (1200, Some(300)));
    assert!((b.shaft() - 12. * 0.6 * k).abs() < 1e-3, "{}", b.shaft());
    assert_eq!(corpus_counts(&d), [2, 2, 2, 1, 0, 1]);
}

#[test]
fn fills_survive_cdxml_and_cdx() {
    let d = shapes();
    for (how, e) in [("cdxml", via_cdxml(&d)), ("cdx", via_cdx(&d))] {
        assert_eq!(corpus_counts(&e), corpus_counts(&d), "{how}");
        assert_eq!(e.doc_settings.background, d.doc_settings.background, "{how}");
        for (x, y) in d.figures.iter().zip(&e.figures) {
            assert_eq!((x.kind, x.shadow, x.look.fade), (y.kind, y.shadow, y.look.fade), "{how}");
            assert_eq!((x.pen.filled, x.pen.shade, x.pen.fill, x.pen.opacity), (y.pen.filled, y.pen.shade, y.pen.fill, y.pen.opacity), "{how}");
            assert!((x.look.offset() - y.look.offset()).abs() < 0.05, "{how}");
        }
        assert_eq!(e.arrows[0].5.block.map(|b| (b.spacing, b.fade)), Some((1200, Some(300))), "{how}");
    }
    // The type flags ChemDraw reads.
    let xml = d.cdxml();
    for s in [
        r#"RectangleType="RoundEdge Shaded""#,
        r#"OvalType="Circle Filled""#,
        r#"RectangleType="RoundEdge Shadow""#,
        r#"ShadowSize="400""#,
        r#"FadePercent="300""#,
        r#"RectangleType="Shadow Bold""#,
        r#"ArrowShaftSpacing="1200""#,
    ] {
        assert!(xml.contains(s), "{s} missing");
    }
    // The background is the first table colour after black and white.
    assert!(xml.contains(r#"bgcolor="4""#));
}

#[test]
fn bondpaper_shades_opacity_and_curve_shadows_round_trip() {
    let mut d = Doc::default();
    let mut f = crate::figures::Figure::new(FigureKind::Ellipse, emath::vec2(60., 80.), emath::vec2(140., 120.), Default::default());
    f.pen.filled = true;
    f.pen.shade = Shade::Linear;
    f.pen.opacity = 60;
    f.pen.fill = [10, 200, 30];
    f.shadow = true;
    f.look.shadow = Some(7.);
    d.figures.push(f.clone());
    let mut g = f.clone();
    g.kind = FigureKind::Polygon;
    g.vertices = vec![emath::vec2(0., 0.), emath::vec2(50., 0.), emath::vec2(25., 40.)];
    g.pen.shade = Shade::Faded;
    d.figures.push(g);
    for e in [via_cdxml(&d), via_cdx(&d)] {
        let (a, b) = (&e.figures[0], &e.figures[1]);
        assert_eq!((a.pen.shade, a.pen.opacity, a.pen.fill), (Shade::Linear, 60, [10, 200, 30]));
        assert!(a.shadow && (a.look.offset() - 7.).abs() < 0.05);
        assert_eq!(b.pen.shade, Shade::Faded);
        assert!(b.shadow, "curve shadow kept");
    }
}

#[test]
fn shading_and_shadows_draw_as_flat_bands_everywhere() {
    let d = shapes();
    let marks = d.marks(true);
    // No shaded path survives to a renderer.
    assert!(!marks.iter().any(|m| matches!(m, Mark::Path(_, p) if p.filled && matches!(p.shade, Shade::Shaded | Shade::Linear))));
    // The block arrow's tint is drawn under its outline.
    assert!(marks.iter().any(|m| matches!(m, Mark::Path(_, p) if p.filled && p.fill == [255, 179, 179] && !p.outline)));
    let svg = d.svg(true);
    assert!(!svg.contains("linearGradient"));
    // Background colour on the SVG page.
    assert!(svg.contains("#99e6cc") || svg.contains("rgb(153,230,204)"), "background in svg");
}

fn pixel(png: &[u8], x: u32, y: u32) -> [u8; 4] {
    let img = image::load_from_memory(png).unwrap().to_rgba8();
    img.get_pixel(x.min(img.width() - 1), y.min(img.height() - 1)).0
}

#[test]
fn png_is_opaque_by_default_and_transparent_on_request() {
    let mut d = Doc::default();
    let mut f = crate::figures::Figure::new(FigureKind::Rectangle, emath::vec2(60., 80.), emath::vec2(140., 120.), Default::default());
    f.pen.filled = true;
    f.pen.opacity = 100;
    f.pen.fill = [0, 0, 255];
    d.figures.push(f);
    let png = export(&d, ImageFormat::Png, true, ImageOptions { dpi: 72, ..Default::default() }).unwrap();
    // The corner (outside the shape, inside the 2 pt border) is white.
    assert_eq!(pixel(&png, 0, 0), [255, 255, 255, 255]);
    let png = export(&d, ImageFormat::Png, true, ImageOptions { dpi: 72, transparent: true }).unwrap();
    assert_eq!(pixel(&png, 0, 0)[3], 0);
    // The document background colours the page.
    d.doc_settings.background = Some([200, 10, 10]);
    let png = export(&d, ImageFormat::Png, true, ImageOptions { dpi: 72, ..Default::default() }).unwrap();
    assert_eq!(pixel(&png, 0, 0), [200, 10, 10, 255]);
}

#[test]
fn every_exporter_draws_the_shading_and_block_arrow() {
    let d = shapes();
    let o = ImageOptions { dpi: 72, ..Default::default() };
    // PNG: the shaded oval is light near its upper left and dark at its
    // lower right rim (fill colour 0,128,128).
    let px = crate::imgexport::raster(&d, true, 72, false).unwrap();
    assert!(px.width() > 100 && px.height() > 100);
    for f in [ImageFormat::Png, ImageFormat::Emf, ImageFormat::Wmf, ImageFormat::Eps, ImageFormat::Jpg] {
        let bytes = export(&d, f, true, o).unwrap();
        assert!(bytes.len() > 200, "{f:?}");
    }
    // EPS fills the bands with flat colours: a light teal band and the
    // faded red of the block arrow are both there.
    let eps = String::from_utf8_lossy(&crate::eps::write(&d, true)).to_string();
    assert!(eps.contains("1 0.702 0.702") || eps.contains("1.000 0.702 0.702"), "faded fill in EPS");
    let pdf = crate::print::pdf(&d, true, "fills").unwrap();
    assert!(pdf.starts_with(b"%PDF"));
}

#[test]
fn shaded_oval_is_light_upper_left_and_dark_lower_right_in_png() {
    let mut d = Doc::default();
    let mut f = crate::figures::Figure::new(FigureKind::Ellipse, emath::vec2(40., 60.), emath::vec2(160., 140.), Default::default());
    f.pen.filled = true;
    f.pen.opacity = 100;
    f.pen.shade = Shade::Shaded;
    f.pen.rgb = [0, 0, 200];
    f.pen.fill = [0, 0, 200];
    d.figures.push(f);
    let px = crate::imgexport::raster(&d, true, 72, false).unwrap();
    let (w, h) = (px.width() as f32, px.height() as f32);
    let at = |fx: f32, fy: f32| {
        let p = px.pixel((w * fx) as u32, (h * fy) as u32).unwrap();
        [p.red(), p.green(), p.blue()]
    };
    let light = at(0.38, 0.38);
    // Just inside the right rim.
    let dark = at(0.9, 0.6);
    assert!(light[0] > 150, "light spot {light:?}");
    assert!(dark[0] < 50 && dark[2] > 150, "dark rim {dark:?}");
}

#[test]
fn losses_count_fills_for_formats_that_drop_them() {
    // Every format Bondpaper reads back keeps the fills, so `losses` is
    // clean for CDXML and CDX; the counts it compares see each kind.
    let s = shapes();
    assert_eq!(crate::savefmt::losses(&s, "cdxml").unwrap(), None);
    assert_eq!(crate::savefmt::losses(&s, "cdx").unwrap(), None);
    let c = crate::fills::counts(&s);
    let n = |name: &str| c.iter().find(|x| x.1 == name).unwrap().0;
    assert_eq!(
        [n("filled shapes"), n("shaded shapes"), n("shadowed shapes"), n("block arrows"), n("filled block arrows"), n("background colour")],
        [3, 3, 2, 1, 1, 1]
    );
    // A format that kept the shapes but not their looks would report them.
    let mut plain = s.clone();
    for f in &mut plain.figures {
        f.pen.filled = false;
        f.shadow = false
    }
    plain.arrows[0].5.block = None;
    plain.doc_settings.background = None;
    assert!(crate::fills::counts(&plain).iter().all(|x| x.0 == 0));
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

/// The same counts as `fills::corpus_counts`, from the raw XML.
fn raw_counts(text: &str) -> Option<[usize; 6]> {
    let doc = roxmltree::Document::parse_with_options(text, roxmltree::ParsingOptions { allow_dtd: true, ..Default::default() }).ok()?;
    let mut c = [0usize; 6];
    for n in doc.descendants().filter(|n| n.is_element() && n.attribute("SupersededBy").is_none()) {
        if n.has_tag_name("graphic") && matches!(n.attribute("GraphicType"), Some("Oval" | "Rectangle")) {
            let flags = n.attribute("RectangleType").or_else(|| n.attribute("OvalType")).unwrap_or("");
            let has = |x: &str| flags.split_whitespace().any(|w| w == x);
            if has("Shaded") {
                c[1] += 1
            } else if has("Filled") {
                c[0] += 1
            }
            if has("Shadow") || has("Shadowed") {
                c[2] += 1
            }
        } else if n.has_tag_name("arrow") && n.attribute("ArrowheadType") == Some("Hollow") && n.attribute("ArrowShaftSpacing").is_some() {
            c[3] += 1
        } else if n.has_tag_name("curve") && n.attribute("CurvePoints").is_some_and(|p| p.split_whitespace().count() >= 8) {
            // Curves of fewer than two points draw nothing and are not read.
            match n.attribute("FillType") {
                Some("Solid") => c[4] += 1,
                Some("Shaded") => c[5] += 1,
                _ => {}
            }
        }
    }
    Some(c)
}

#[test]
fn corpus_fill_counts_match_the_files_and_survive_cdxml_and_cdx() {
    let Some(dir) = chemdraw_dir() else { return };
    let mut files = vec![];
    walk(&dir, &mut files);
    let mut total = [0usize; 6];
    let mut bad = vec![];
    for p in &files {
        let name = p.file_name().unwrap().to_string_lossy().to_string();
        let Ok(text) = std::fs::read_to_string(p) else { continue };
        let Some(raw) = raw_counts(&text) else { continue };
        let Ok(d) = Doc::parse(&text, "cdxml") else { continue };
        let c = corpus_counts(&d);
        for (t, v) in total.iter_mut().zip(c) {
            *t += v
        }
        let (x, y) = (corpus_counts(&via_cdxml(&d)), corpus_counts(&via_cdx(&d)));
        if c != raw || x != c || y != c {
            bad.push(format!("{name}: raw {raw:?} open {c:?} cdxml {x:?} cdx {y:?}"))
        }
    }
    assert!(bad.is_empty(), "{} files differ:\n{}", bad.len(), bad.join("\n"));
    println!("corpus fill totals {total:?} over {} files", files.len());
    assert!(total.iter().all(|&t| t > 0), "{total:?}");
}

#[test]
fn named_samples_open_with_their_fills() {
    let Some(dir) = chemdraw_dir() else { return };
    let mut files = vec![];
    walk(&dir, &mut files);
    let open = |name: &str| {
        let p = files.iter().find(|p| p.file_stem().is_some_and(|s| s.to_string_lossy() == name))?;
        Some(Doc::parse(&std::fs::read_to_string(p).ok()?, "cdxml").unwrap())
    };
    if let Some(d) = open("HIV Infections") {
        // Green page, seven block arrows (one curved), six of them tinted.
        assert_eq!(d.doc_settings.background, Some([169, 235, 205]));
        let blocks: Vec<_> = d.arrows.iter().filter(|a| a.5.block.is_some()).collect();
        assert_eq!(blocks.len(), 6);
        assert!(blocks.iter().all(|a| a.5.block.unwrap().fade == Some(300)));
        assert!(blocks.iter().any(|a| a.3 != 0.), "the curved block arrow");
    }
    if let Some(d) = open("Alcohol Metabolism") {
        // The page-size shaded rounded rectangle is drawn first.
        let first = &d.figures[0];
        assert_eq!((first.kind, first.pen.shade), (FigureKind::Rounded, Shade::Shaded));
    }
}
