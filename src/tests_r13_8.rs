//! R13-8: spectra (baseline correction, trace editing, 2D spectra),
//! ChemDraw items (.cds drawing-size page, .ctp captions as template names)
//! and review nits (a lone residue with its termini hidden, nested groups
//! of a template, Select All with gels and TLC plates).
//!
//! Every spectrum here is computed in the test (peaks are Gaussians on a
//! known baseline), so the expected values are exact.
use crate::biopoly::{self, BioDisplay};
use crate::commands::Cmd;
use crate::editor::{Editor, Tool};
use crate::figures::Figure;
use crate::model::Doc;
use crate::spectrum::{Class, Spectrum};
use crate::spectrum2d::{self as s2, Matrix};
use crate::spectrum_edit::{self as se, Op};
use crate::spectrum_ext::SAct;
use crate::style::Paper;
use eframe::egui::{vec2, Context, Vec2 as V};

fn gauss(x: f64, at: f64, w: f64) -> f64 {
    (-(x - at) * (x - at) / (2. * w * w)).exp()
}
/// A 1D spectrum of 801 points over 0–800: peaks of height 10 at 200 and 6
/// at 520 on the baseline `base`.
fn spectrum_on(base: impl Fn(f64) -> f64) -> Spectrum {
    let ys: Vec<f64> = (0..=800).map(|i| i as f64).map(|x| base(x) + 10. * gauss(x, 200., 6.) + 6. * gauss(x, 520., 9.)).collect();
    let mut s = Spectrum {
        class: Class::UVVis,
        x_type: "Other".into(),
        y_type: "Absorbance".into(),
        x_label: "nm".into(),
        x_first: 0.,
        x_step: 1.,
        ys,
        ..Default::default()
    };
    s.full_view();
    s.find_peaks();
    s
}
fn curved(x: f64) -> f64 {
    0.5 + 0.004 * x - 6e-6 * x * x
}
fn editor_with(s: Spectrum) -> (Editor, usize) {
    let mut e = Editor::default();
    let mut d = e.doc.clone();
    d.figures.push(crate::spectrum::figure(s, V::ZERO));
    e.change(d);
    let i = e.doc.figures.len() - 1;
    e.selection = crate::selection::Selection { figures: vec![i], ..Default::default() };
    (e, i)
}
fn spec(e: &Editor, i: usize) -> &Spectrum {
    e.doc.figures[i].spectrum.as_deref().unwrap()
}
fn ctx() -> Context {
    Context::default()
}
/// The figure's local frame position of data `x` on the trace.
fn on_trace(e: &Editor, i: usize, x: f64) -> V {
    let f = &e.doc.figures[i];
    let s = f.spectrum.as_deref().unwrap();
    let l = crate::spectrum::layout(f, s);
    l.world(vec2(l.u(x), l.v(s.value_at(x))))
}
fn click(e: &mut Editor, tool: Tool, p: V, q: V) {
    e.tool = tool;
    let (d, ids) = e.gesture(tool, p, q, false);
    e.selection = ids;
    e.change(d);
}

// ------------------------------------------------------------ baseline

#[test]
fn polynomial_baseline_correction_flattens_a_curved_baseline_and_undoes() {
    let (mut e, i) = editor_with(spectrum_on(curved));
    let before = spec(&e, i).ys.clone();
    e.act(crate::menus::Act::Spectrum(SAct::Edit(i, Op::Polynomial(2))), &ctx());
    let s = spec(&e, i);
    assert_ne!(s.ys, before, "the trace changed");
    // Away from the peaks the trace lies at 0 (within 1 % of the tallest peak).
    for x in [20usize, 80, 350, 420, 700, 790] {
        assert!(s.ys[x].abs() < 0.1, "baseline at {x}: {}", s.ys[x]);
    }
    // The peaks keep their heights over the baseline.
    assert!((s.ys[200] - 10.).abs() < 0.2, "{}", s.ys[200]);
    assert!((s.ys[520] - 6.).abs() < 0.2, "{}", s.ys[520]);
    assert_eq!(e.menu_text(Cmd::Undo), "Undo Baseline Correction");
    e.exec(Cmd::Undo, &ctx());
    assert_eq!(spec(&e, i).ys, before, "one undo step brings the trace back");
}

#[test]
fn baseline_points_placed_with_the_tool_give_a_linear_correction() {
    // A baseline in two straight pieces: 1 at x = 0, 3 at 400, 2 at 800.
    let kinked = |x: f64| if x <= 400. { 1. + x / 200. } else { 3. - (x - 400.) / 400. };
    let (mut e, i) = editor_with(spectrum_on(kinked));
    let before = spec(&e, i).ys.clone();
    for x in [5., 100., 400., 700., 795.] {
        let p = on_trace(&e, i, x);
        click(&mut e, Tool::Baseline, p, p);
    }
    assert_eq!(spec(&e, i).baseline.len(), 5, "{:?}", spec(&e, i).baseline);
    // A second click on a point removes it.
    let p = on_trace(&e, i, 100.);
    click(&mut e, Tool::Baseline, p, p);
    assert_eq!(spec(&e, i).baseline.len(), 4);
    // The points are written to CDXML and read back.
    let back = Doc::parse(&e.doc.cdxml(), "cdxml").unwrap();
    let b = back.figures.iter().find_map(|f| f.spectrum.as_deref()).unwrap();
    assert_eq!(b.baseline.len(), 4);
    for (a, c) in b.baseline.iter().zip(&spec(&e, i).baseline) {
        assert!((a - c).abs() < 1e-9);
    }
    e.act(crate::menus::Act::Spectrum(SAct::Edit(i, Op::Points)), &ctx());
    let s = spec(&e, i);
    assert!(s.baseline.is_empty(), "the points are used up");
    for x in [30usize, 300, 400, 650, 780] {
        assert!(s.ys[x].abs() < 0.05, "at {x}: {}", s.ys[x]);
    }
    assert!((s.ys[200] - 10.).abs() < 0.1);
    e.exec(Cmd::Undo, &ctx());
    assert_eq!(spec(&e, i).ys, before);
    assert_eq!(spec(&e, i).baseline.len(), 4, "undo brings the points back too");
}

#[test]
fn downward_peaks_keep_their_baseline_level() {
    // Transmittance: 90 % less dips, on a sloping baseline.
    let mut s = spectrum_on(|_| 0.);
    for (k, y) in s.ys.iter_mut().enumerate() {
        *y = 90. - k as f64 * 0.01 - *y * 5.
    }
    s.inverted = true;
    s.y_type = "PercentTransmittance".into();
    assert!(se::correct_polynomial(&mut s, 1));
    let level = (90. + 82.) / 2.;
    for x in [20usize, 400, 780] {
        assert!((s.ys[x] - level).abs() < 0.2, "at {x}: {}", s.ys[x]);
    }
    assert!((s.ys[200] - (level - 50.)).abs() < 1., "{}", s.ys[200]);
}

#[test]
fn auto_points_find_the_baseline() {
    let s = spectrum_on(curved);
    let pts = se::auto_points(&s, 10);
    assert_eq!(pts.len(), 10);
    // None sits on a peak.
    assert!(pts.iter().all(|x| (x - 200.).abs() > 18. && (x - 520.).abs() > 27.), "{pts:?}");
    let mut t = s.clone();
    t.baseline = pts;
    assert!(se::correct_points(&mut t));
    assert!(t.ys[700].abs() < 0.1 && t.ys[50].abs() < 0.1);
}

// ------------------------------------------------------------ trace

#[test]
fn smoothing_reduces_noise_and_keeps_peaks() {
    let mut s = spectrum_on(|_| 0.);
    let clean = s.ys.clone();
    // Deterministic noise of ±0.3.
    let mut r = 12345u64;
    for y in &mut s.ys {
        r = r.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
        *y += ((r >> 33) as f64 / (1u64 << 31) as f64 - 0.5) * 0.6
    }
    let err = |a: &[f64]| (a.iter().zip(&clean).map(|(x, y)| (x - y).powi(2)).sum::<f64>() / a.len() as f64).sqrt();
    let noisy = err(&s.ys);
    let (mut e, i) = editor_with(s);
    e.act(crate::menus::Act::Spectrum(SAct::Edit(i, Op::Smooth)), &ctx());
    let smooth = err(&spec(&e, i).ys);
    assert!(smooth < noisy * 0.5, "{smooth} vs {noisy}");
    assert!((spec(&e, i).ys[200] - 10.).abs() < 0.6);
    assert_eq!(e.menu_text(Cmd::Undo), "Undo Smooth Spectrum");
    // Savitzky–Golay keeps a parabola exactly.
    let mut q = spectrum_on(|_| 0.);
    q.ys = (0..100).map(|i| (i * i) as f64 * 0.01 - i as f64).collect();
    let before = q.ys.clone();
    assert!(se::smooth(&mut q, 11));
    for (k, (a, b)) in q.ys.iter().zip(&before).enumerate().take(94).skip(6) {
        assert!((a - b).abs() < 1e-9, "{k}");
    }
}

#[test]
fn dragging_across_a_peak_flattens_it_and_crop_keeps_a_range() {
    let (mut e, i) = editor_with(spectrum_on(|x| 1. + x * 0.001));
    assert!(spec(&e, i).peaks.iter().any(|p| (p.x - 520.).abs() < 1.));
    let (p, q) = (on_trace(&e, i, 470.), on_trace(&e, i, 570.));
    click(&mut e, Tool::Baseline, p, q);
    let s = spec(&e, i);
    assert!(s.baseline.is_empty(), "a drag places no point");
    // The trace there is the straight line between its ends.
    for x in [480usize, 520, 560] {
        assert!((s.ys[x] - (1. + x as f64 * 0.001)).abs() < 0.02, "{x}: {}", s.ys[x]);
    }
    assert!(!s.peaks.iter().any(|p| (p.x - 520.).abs() < 1.), "the peak label went with the peak");
    assert!((s.ys[200] - 11.2).abs() < 0.05, "the other peak stays");
    let mut s = s.clone();
    assert!(se::crop(&mut s, 100., 300.));
    assert_eq!(s.count(), 201);
    assert_eq!((s.x_first, s.x_range()), (100., (100., 300.)));
    assert_eq!(s.view, [100., 300.]);
    assert!(s.valid());
}

#[test]
fn sticks_are_edited_point_by_point_and_not_baseline_corrected() {
    let mut s = Spectrum {
        class: Class::MassSpectrum,
        points: vec![[15., 20.], [31., 100.], [32., 60.]],
        sticks: true,
        ..Default::default()
    };
    s.full_view();
    assert!(!se::editable(&s));
    assert!(!se::correct_polynomial(&mut s, 2));
    assert!(se::set_point(&mut s, 31.2, 80.));
    assert_eq!(s.points[1], [31., 80.]);
    assert!(se::delete_point(&mut s, 15.4));
    assert_eq!(s.points, vec![[31., 80.], [32., 60.]]);
}

#[test]
fn an_edited_trace_goes_through_cdxml_cdx_and_jcamp_unchanged() {
    let (mut e, i) = editor_with(spectrum_on(curved));
    e.act(crate::menus::Act::Spectrum(SAct::Edit(i, Op::Polynomial(2))), &ctx());
    let want = spec(&e, i).ys.clone();
    let close = |got: &[f64]| got.len() == want.len() && got.iter().zip(&want).all(|(a, b)| (a - b).abs() < 1e-6 * b.abs().max(1.));
    let back = Doc::parse(&e.doc.cdxml(), "cdxml").unwrap();
    assert!(close(&back.figures.iter().find_map(|f| f.spectrum.as_deref()).unwrap().ys));
    let cdx = e.doc.to_cdx().unwrap();
    let back = Doc::parse(&crate::cdx::to_cdxml(&cdx).unwrap(), "cdxml").unwrap();
    assert!(close(&back.figures.iter().find_map(|f| f.spectrum.as_deref()).unwrap().ys));
    let j = crate::spectrum::to_jcamp(spec(&e, i));
    let d = crate::spectrum::doc_from_jcamp(&j).unwrap();
    let got = &d.figures[0].spectrum.as_deref().unwrap().ys;
    assert!(got.len() == want.len() && got.iter().zip(&want).all(|(a, b)| (a - b).abs() < 1e-3), "JCAMP-DX");
}

#[test]
fn the_baseline_tool_and_menus_are_wired() {
    assert!(crate::palette::groups().iter().any(|g| g.choices.iter().any(|c| matches!(c, crate::palette::Choice::Tool(Tool::Baseline)))));
    assert!(crate::toolhelp::tool_help(Tool::Baseline).contains("baseline point"));
    let (e, i) = editor_with(spectrum_on(curved));
    let mut v = vec![];
    crate::spectrum_ext::context_extras(&e, crate::context_menu::Target::Figure(i), &mut v);
    let text = format!("{v:?}");
    assert!(text.contains("Correct Baseline") && text.contains("Smooth Trace"), "{text}");
}

// ------------------------------------------------------------ 2D

/// A 2D JCAMP-DX file: `rows` × `cols` points, F1 and F2 from 4000 to 400 Hz
/// at 400 MHz (10 to 1 ppm); a positive peak at (F2 7, F1 7), a cross peak
/// at (F2 7, F1 3) and a negative one at (F2 3, F1 7).
pub fn jcamp_2d(rows: usize, cols: usize) -> String {
    let ppm = |k: usize, n: usize| 10. - 9. * k as f64 / (n - 1) as f64;
    let mut t = String::from("##TITLE= synthetic COSY\n##JCAMP-DX= 6.00\n##DATA TYPE= nD NMR SPECTRUM\n##NTUPLES= nD NMR SPECTRUM\n");
    t += "##VAR_NAME= FREQUENCY1, FREQUENCY2, SPECTRUM\n##SYMBOL= F1, F2, Y\n##.OBSERVE FREQUENCY= 400\n##.NUCLEUS= 1H, 1H\n";
    t += &format!("##VAR_DIM= {rows}, {cols}, {cols}\n##UNITS= HZ, HZ, ARBITRARY UNITS\n##FIRST= 4000, 4000, \n##LAST= 400, 400, \n##FACTOR= 1, 1, 0.5\n");
    for i in 0..rows {
        let f1 = ppm(i, rows);
        t += &format!("##PAGE= F1={}\n##DATA TABLE= (F2++(Y..Y)), PROFILE\n", f1 * 400.);
        let mut line = String::new();
        for j in 0..cols {
            let f2 = ppm(j, cols);
            let v = 2000. * gauss(f2, 7., 0.15) * gauss(f1, 7., 0.15) + 800. * gauss(f2, 7., 0.15) * gauss(f1, 3., 0.15)
                - 1000. * gauss(f2, 3., 0.15) * gauss(f1, 7., 0.15);
            if j % 8 == 0 {
                if !line.is_empty() {
                    t += &line;
                    t.push('\n');
                }
                line = format!("{}", f2 * 400.);
            }
            line += &format!(" {}", v.round() as i64);
        }
        t += &line;
        t.push('\n');
    }
    t + "##END NTUPLES= nD NMR SPECTRUM\n##END=\n"
}
fn matrix_of(d: &Doc) -> (&Figure, &Spectrum, &Matrix) {
    let f = d.figures.iter().find(|f| f.spectrum.as_deref().is_some_and(|s| s.matrix.is_some())).expect("a 2D spectrum");
    let s = f.spectrum.as_deref().unwrap();
    (f, s, s.matrix.as_deref().unwrap())
}

#[test]
fn a_2d_jcamp_file_opens_as_a_contour_plot_in_ppm() {
    let d = crate::spectrum::doc_from_jcamp(&jcamp_2d(64, 96)).unwrap();
    let (f, s, m) = matrix_of(&d);
    assert_eq!((m.rows, m.cols), (64, 96));
    assert!((m.f1[0] - 10.).abs() < 1e-9 && (m.f1[1] - 1.).abs() < 1e-9, "{:?}", m.f1);
    assert!((m.f2[0] - 10.).abs() < 1e-9 && (m.f2[1] - 1.).abs() < 1e-9, "{:?}", m.f2);
    assert_eq!((s.x_label.as_str(), m.f1_label.as_str()), ("ppm", "ppm"));
    assert_eq!(s.title, "synthetic COSY");
    // F2 runs from high to low ppm, F1 down the page from low to high.
    assert_eq!(s.view, [10., 1.]);
    assert_eq!(m.f1_view, [1., 10.]);
    // The largest value is the diagonal peak (2000 × FACTOR 0.5).
    assert!(m.top() > 900. && m.top() <= 1000.5, "{}", m.top());
    assert!(f.valid() && s.valid());
    // Contours: rings around each peak, negative ones around the negative.
    let c = s2::contours(m);
    let pos: usize = c.iter().filter(|c| !c.negative).map(|c| c.lines.len()).sum();
    let neg: Vec<&s2::Contour> = c.iter().filter(|c| c.negative).collect();
    assert!(pos >= 2 * m.heights().len() - 2, "{pos}");
    assert!(neg.iter().any(|c| !c.lines.is_empty()));
    // A negative contour lies around F2 3, F1 7.
    let around = |c: &s2::Contour, f2: f64, f1: f64| {
        c.lines.iter().any(|l| {
            let mid = l.iter().fold([0f64, 0.], |a, p| [a[0] + f64::from(p[0]), a[1] + f64::from(p[1])]);
            let n = l.len() as f64;
            (m.f2_at(mid[0] / n) - f2).abs() < 0.3 && (m.f1_at(mid[1] / n) - f1).abs() < 0.3
        })
    };
    assert!(neg.iter().any(|c| around(c, 3., 7.)));
    assert!(c.iter().filter(|c| !c.negative).any(|c| around(c, 7., 3.)), "the cross peak");
    // Drawn: contour paths and both axis labels.
    let marks = crate::spectrum::marks(f, s);
    let texts: Vec<String> = marks.iter().filter_map(|k| if let crate::render::Mark::Text(_, t, _, _) = k { Some(t.clone()) } else { None }).collect();
    assert_eq!(texts.iter().filter(|t| *t == "ppm").count(), 2, "{texts:?}");
    assert!(marks.iter().filter(|k| matches!(k, crate::render::Mark::Path(..))).count() > 20);
}

#[test]
fn a_large_matrix_is_reduced_and_keeps_its_peaks() {
    let d = crate::spectrum::doc_from_jcamp(&jcamp_2d(300, 600)).unwrap();
    let (_, _, m) = matrix_of(&d);
    assert!(m.rows <= s2::MAX_SIDE && m.cols <= s2::MAX_SIDE, "{} × {}", m.rows, m.cols);
    assert!(m.top() > 950. && m.top() <= 1000.5, "{}", m.top());
    assert!(m.valid());
}

#[test]
fn a_2d_spectrum_round_trips_through_jcamp_cdxml_cdx_and_bond() {
    let mut d = crate::spectrum::doc_from_jcamp(&jcamp_2d(40, 72)).unwrap();
    {
        let m = d.figures[0].spectrum.as_deref_mut().unwrap().matrix.as_deref_mut().unwrap();
        m.levels = 5;
        m.negative = false;
        m.f1_view = [2., 9.];
    }
    // A 1D spectrum beside it: the 2D frame keeps its place relative to it.
    d.figures.push(crate::spectrum::figure(spectrum_on(curved), vec2(500., 40.)));
    let offset = d.figures[1].center - d.figures[0].center;
    let (f, s, m) = matrix_of(&d);
    // JCAMP-DX export and import.
    let j = crate::spectrum::to_jcamp(s);
    assert!(j.contains("##NTUPLES=") && j.matches("##PAGE=").count() == 40);
    let back = crate::spectrum::doc_from_jcamp(&j).unwrap();
    let (_, _, bm) = matrix_of(&back);
    assert_eq!((bm.rows, bm.cols), (m.rows, m.cols));
    assert!(bm.q.iter().zip(&m.q).all(|(a, b)| (a - b).abs() <= 1), "values");
    assert!((bm.f1[1] - m.f1[1]).abs() < 1e-9 && (bm.f2[0] - m.f2[0]).abs() < 1e-9);
    // CDXML: a PNG picture for ChemDraw, the spectrum for Bondpaper.
    let xml = d.cdxml();
    let start = xml.find("<embeddedobject").expect("written as a picture");
    let el = &xml[start..start + xml[start..].find("/>").unwrap()];
    assert!(el.contains(" PNG=\"89504E47"), "PNG data");
    assert!(el.contains(s2::ATTR) && el.contains(s2::FRAME_ATTR));
    assert_eq!(xml.matches("<spectrum").count(), 1, "only the 1D spectrum is a ChemDraw spectrum");
    assert_eq!(crate::savefmt::unread_cdxml(&xml), None);
    let read = Doc::parse(&xml, "cdxml").unwrap();
    let (rf, rs, rm) = matrix_of(&read);
    assert_eq!(rm, m);
    assert_eq!(rs.view, s.view);
    assert!((rf.x.length() - f.x.length()).abs() < 0.05 && (rf.y.length() - f.y.length()).abs() < 0.05, "frame");
    let one = read.figures.iter().find(|g| g.spectrum.as_deref().is_some_and(|s| s.matrix.is_none())).unwrap();
    assert!((one.center - rf.center - offset).length() < 0.05, "placed as written");
    assert_eq!(rf.pen.rgb, f.pen.rgb);
    // The picture is the frame plus a border of a few points.
    let hex = el.split(" PNG=\"").nth(1).unwrap().split('"').next().unwrap();
    let png: Vec<u8> = (0..hex.len() / 2).map(|k| u8::from_str_radix(&hex[2 * k..2 * k + 2], 16).unwrap()).collect();
    let img = image::load_from_memory(&png).unwrap();
    let (w, h) = (img.width() as f32, img.height() as f32);
    let (fw, fh) = (f.x.length() * 2., f.y.length() * 2.);
    assert!(((w / h) - (fw + 5.) / (fh + 5.)).abs() < 0.03, "{w}×{h} for {fw}×{fh}");
    // CDX.
    let cdx = d.to_cdx().unwrap();
    let read = Doc::parse(&crate::cdx::to_cdxml(&cdx).unwrap(), "cdxml").unwrap();
    assert_eq!(matrix_of(&read).2, m);
    // .bond (JSON) keeps the matrix compact and exact.
    let json = serde_json::to_string(&d).unwrap();
    assert!(json.len() < 40 * 72 * 4 + 20_000, "{}", json.len());
    let back: Doc = serde_json::from_str(&json).unwrap();
    assert_eq!(matrix_of(&back).2, m);
}

#[test]
fn a_2d_spectrum_has_no_peaks_integrals_or_baseline_editing() {
    let d = crate::spectrum::doc_from_jcamp(&jcamp_2d(16, 24)).unwrap();
    let mut s = d.figures[0].spectrum.as_deref().unwrap().clone();
    assert!(s.peaks.is_empty());
    assert!(crate::spectrum_ext::add_integral(&mut s, 3., 5.).is_none());
    assert!(!se::editable(&s));
    assert!(!se::crop(&mut s, 3., 5.));
}

// ------------------------------------------------------------ .cds / .ctp

#[test]
fn a_style_sheet_without_paper_is_written_with_chemdraws_no_size_page() {
    let mut sheet = crate::item_export::builtin_sheets().into_iter().next().unwrap();
    sheet.style.paper = Paper::Drawing;
    sheet.chemdraw.clear();
    sheet.chemdraw_page.clear();
    let xml = crate::item_export::sheet_cdxml(&sheet);
    assert!(xml.contains(r#"<page id="1" BoundingBox="-2 -2 2 2" HeaderPosition="36" FooterPosition="36" PrintTrimMarks="yes" HeightPages="1" WidthPages="1">"#), "{xml}");
    let cds = crate::item_export::sheet_cds(&sheet).unwrap();
    let back = crate::migrate::style_sheet("x", &cds).unwrap();
    assert_eq!(back.style.paper, Paper::Drawing);
    // Read as ChemDraw's values alone (another program dropped Bondpaper's
    // copy), the page still means "no paper".
    let plain = xml.replace(&format!(r#" {}=""#, crate::item_export::SHEET_ATTR), r#" X=""#);
    let doc = roxmltree::Document::parse_with_options(&plain, roxmltree::ParsingOptions { allow_dtd: true, nodes_limit: 4_000_000 }).unwrap();
    assert_eq!(crate::item_export::chemdraw_sheet("x", doc.root_element()).unwrap().style.paper, Paper::Drawing);
    // A sheet with paper keeps writing its printable area.
    sheet.style.paper = Paper::A4;
    let a4 = crate::item_export::sheet_cdxml(&sheet);
    assert!(!a4.contains(r#"BoundingBox="-2 -2 2 2""#));
    assert_eq!(crate::migrate::style_sheet("x", &crate::item_export::sheet_cds(&sheet).unwrap()).unwrap().style.paper, Paper::A4);
}

fn chemdraw_items() -> Option<std::path::PathBuf> {
    let base = std::env::var_os("ProgramData").map(std::path::PathBuf::from).unwrap_or_else(|| "C:/ProgramData".into());
    let d = base.join("RevvitySignalsSoftware/ChemDrawApplications/ChemDraw/ChemDraw Items");
    d.is_dir().then_some(d)
}

#[test]
fn chemdraws_sheets_without_paper_read_as_drawing_size() {
    let Some(dir) = chemdraw_items() else { return };
    let read = |f: &str| crate::migrate::style_sheet("x", &std::fs::read(dir.join(f)).unwrap()).unwrap();
    for f in ["New Document.cds", "J. Chin. Chem. Soc. Document.cds"] {
        let s = read(f);
        assert_eq!(s.style.paper, Paper::Drawing, "{f}");
        // Written again, the page is ChemDraw's own.
        let xml = crate::item_export::sheet_cdxml(&s);
        let back = crate::migrate::style_sheet("x", &crate::item_export::sheet_cds(&s).unwrap()).unwrap();
        assert_eq!(back.style.paper, Paper::Drawing, "{f}: {}", &xml[xml.find("<page").unwrap()..]);
    }
    assert_eq!(read("New A4 Document.cds").style.paper, Paper::A4);
}

/// A template page as ChemDraw writes some: a structure, and a caption on
/// the page beside it (not in a group).
fn caption_page(caption: &str, grouped: bool) -> Vec<u8> {
    let mut d = Doc::from_smiles("c1ccccc1C").unwrap();
    d.notes.push(crate::captions::Caption(vec2(0., 60.), caption.to_string(), Default::default()));
    if grouped {
        d.groups.push(crate::groups::Group {
            atoms: (0..d.atoms.len()).collect(),
            notes: vec![],
            figures: vec![],
            arrows: vec![],
            parent: None,
            integral: false,
            keep: 0,
        });
    }
    d.cdxml().into_bytes()
}

#[test]
fn a_caption_on_a_template_page_names_its_template() {
    let t = crate::migrate::templates("Set", &caption_page("(5,5) Armchair", false)).unwrap();
    assert_eq!(t.len(), 1);
    assert_eq!(t[0].0, "(5,5) Armchair");
    // A grouped structure with the caption outside its group, a name broken
    // over lines with a hyphen.
    let t = crate::migrate::templates("Set", &caption_page("D-\nAllose", true)).unwrap();
    assert_eq!(t[0].0, "D-Allose");
    let t = crate::migrate::templates("Set", &caption_page("Chain\nForm", false)).unwrap();
    assert_eq!(t[0].0, "Chain Form");
    assert_eq!(crate::migrate::caption_name("  \n "), None);
}

#[test]
fn chemdraws_installed_templates_take_their_page_captions_as_names() {
    let Some(dir) = chemdraw_items() else { return };
    let names = |f: &str| -> Vec<String> {
        crate::migrate::templates(f, &std::fs::read(dir.join(f)).unwrap()).unwrap().into_iter().map(|t| t.0).collect()
    };
    let tubes = names("Nanotubes.ctp");
    assert!(tubes.iter().any(|n| n == "(5,5) Armchair"), "{tubes:?}");
    let dna = names("DNA Templates.ctp");
    assert!(dna.iter().any(|n| n == "Adenine") && dna.iter().any(|n| n == "Guanine"), "{dna:?}");
    // Captions in the template's own group still name it.
    let rings = names("Cycloalkanes.ctp");
    assert!(rings.iter().any(|n| n == "9"), "{rings:?}");
}

// ------------------------------------------------------------ nits

#[test]
fn a_template_keeps_its_nested_groups_through_export_and_import() {
    let mut t = Doc::from_smiles("C1CCCCC1.C1CCC1").unwrap();
    let ring6: Vec<usize> = (0..6).collect();
    // Two groups: the six-ring inside a group of everything.
    t.groups.push(crate::groups::Group { atoms: (0..t.atoms.len()).collect(), notes: vec![], figures: vec![], arrows: vec![], parent: None, integral: false, keep: 0 });
    t.groups.push(crate::groups::Group { atoms: ring6.clone(), notes: vec![], figures: vec![], arrows: vec![], parent: Some(0), integral: true, keep: 0 });
    let list = vec![("Pair".to_string(), t.clone())];
    let (ctp, n) = crate::item_export::set_ctp(&list).unwrap();
    assert_eq!(n, 1);
    let back = crate::migrate::templates("Set", &ctp).unwrap();
    assert_eq!(back.len(), 1);
    let (name, b) = &back[0];
    assert_eq!(name, "Pair");
    assert_eq!(b.atoms.len(), t.atoms.len());
    assert_eq!(b.groups.len(), 2, "{:?}", b.groups);
    let inner = b.groups.iter().find(|g| g.parent.is_some()).expect("the nested group");
    assert_eq!(inner.atoms.len(), 6);
    assert!(inner.integral);
    assert!(inner.atoms.iter().all(|&a| b.atoms[a].e == "C"));
    // The six atoms are one ring.
    let ring: std::collections::HashSet<usize> = inner.atoms.iter().copied().collect();
    assert_eq!(b.bonds.iter().filter(|x| ring.contains(&x.0) && ring.contains(&x.1)).count(), 6);
    let outer = &b.groups[inner.parent.unwrap()];
    assert_eq!(outer.atoms.len(), 10);
    crate::tests_review::assert_consistent(&{
        Editor { doc: b.clone(), ..Default::default() }
    }, "imported template");
}

#[test]
fn a_lone_residue_with_hidden_termini_is_the_free_amino_acid() {
    for code in ["Ala", "Gly", "Cys", "Trp"] {
        let shown = biopoly::build(&[code.to_string()], V::ZERO, &BioDisplay::default()).unwrap();
        let hidden = biopoly::build(&[code.to_string()], V::ZERO, &BioDisplay { termini: false, ..Default::default() }).unwrap();
        assert_eq!(hidden.atoms.len(), 1, "{code}: one residue, nothing else");
        let (a, b) = (shown.analyze(), hidden.analyze());
        assert_eq!(b.formula(), a.formula(), "{code}");
        assert!((a.mass - b.mass).abs() < 1e-6);
        let (x, _) = crate::labels::expand_all(&hidden).unwrap();
        let v = x.valences();
        assert!(x.atoms.iter().enumerate().all(|(i, at)| at.radical.absent() && at.inferred(v[i]) >= 0), "{code}: no radical");
    }
    assert_eq!(biopoly::build(&["Ala".into()], V::ZERO, &BioDisplay { termini: false, ..Default::default() }).unwrap().analyze().formula(), "C3H7NO2");
    // A chain end with its termini hidden is unchanged (review-12).
    let two: Vec<String> = ["Ala", "Gly"].map(String::from).to_vec();
    let a = biopoly::build(&two, V::ZERO, &BioDisplay::default()).unwrap().analyze().formula();
    let b = biopoly::build(&two, V::ZERO, &BioDisplay { termini: false, ..Default::default() }).unwrap().analyze().formula();
    assert_eq!(a, b);
}

fn chrom_doc() -> Doc {
    let mut d = Doc::from_smiles("CCO").unwrap();
    d.gels.push(crate::gel::Gel::new(vec2(200., 0.), 3));
    d.plates.push(crate::tlc::Plate::new(vec2(-200., 0.), 2));
    d
}

#[test]
fn select_all_takes_gels_and_tlc_plates_along() {
    let mut e = Editor::default();
    e.change(chrom_doc());
    e.exec(Cmd::SelectAll, &ctx());
    assert_eq!((e.selection.gels.clone(), e.selection.plates.clone()), (vec![0], vec![0]));
    assert_eq!(e.selection.len(), 3 + 2);
    let (g0, p0, a0) = (e.doc.gels[0].p, e.doc.plates[0].p, e.doc.atoms[0].p);
    e.nudge(vec2(10., -4.));
    assert_eq!(e.doc.gels[0].p, g0 + vec2(10., -4.));
    assert_eq!(e.doc.plates[0].p, p0 + vec2(10., -4.));
    assert_eq!(e.doc.atoms[0].p, a0 + vec2(10., -4.));
    e.exec(Cmd::Undo, &ctx());
    assert_eq!((e.doc.gels[0].p, e.doc.plates[0].p), (g0, p0));
    // Copied with the rest, and deleted with it.
    e.exec(Cmd::SelectAll, &ctx());
    let copy = e.selection.crop(&e.doc);
    assert_eq!((copy.gels.len(), copy.plates.len(), copy.atoms.len()), (1, 1, 3));
    let mut d = e.doc.clone();
    e.selection.delete(&mut d);
    assert!(d.gels.is_empty() && d.plates.is_empty() && d.atoms.is_empty());
    // Invert Selection of everything selects nothing, gels included.
    e.exec(Cmd::SelectAll, &ctx());
    e.exec(Cmd::InvertSelection, &ctx());
    assert_eq!(e.selection.len(), 0);
}
