//! Round 6, package 6: JCAMP-DX spectra as spectrum objects, CDXML/CDX
//! `<spectrum>`, peak assignment and CIF import. The splitter's tests are
//! in `splitter.rs`.
//!
//! The spectra in `tests/fixtures/spectra` are synthetic, written for these
//! tests (Lorentzian lines at chosen shifts, encoded by a small script).
use crate::editor::{Editor, Tool};
use crate::model::{Doc, L};
use crate::spectrum::{Class, Spectrum};
use eframe::egui::vec2;
use std::path::PathBuf;

fn fixture(name: &str) -> PathBuf {
    PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("tests/fixtures/spectra").join(name)
}
fn open(name: &str) -> Doc {
    crate::shell::read_doc(&fixture(name)).unwrap()
}
fn spec(d: &Doc) -> &Spectrum {
    d.figures.iter().find_map(|f| f.spectrum.as_deref()).expect("a spectrum")
}

/// Lines of the synthetic ethyl acetate spectrum (400 MHz, J = 7.1 Hz).
fn ethyl_acetate_lines() -> Vec<f64> {
    let j = 7.1 / 400.;
    let mut v = vec![-0.0, 1.26 - j, 1.26, 1.26 + j, 2.05];
    v.extend([-1.5, -0.5, 0.5, 1.5].map(|k| 4.12 + k * j));
    v.push(7.26);
    v.sort_by(f64::total_cmp);
    v
}

#[test]
fn proton_spectrum_imports_with_range_and_peaks() {
    let d = open("ethyl_acetate_1h.jdx");
    assert_eq!(d.figures.len(), 1);
    let s = spec(&d);
    assert_eq!(s.class, Class::Nmr);
    assert_eq!(s.count(), 5251);
    let (lo, hi) = s.x_range();
    assert!((lo + 0.5).abs() < 1e-9 && (hi - 10.).abs() < 1e-9, "{lo} {hi}");
    // ppm read right to left.
    assert_eq!(s.view, [10., -0.5]);
    assert_eq!(s.x_label, "ppm");
    assert_eq!(s.decimals, 2);
    let want = ethyl_acetate_lines();
    let got: Vec<f64> = s.peaks.iter().map(|p| p.x).collect();
    assert_eq!(got.len(), want.len(), "{got:?}");
    for (g, w) in got.iter().zip(&want) {
        assert!((g - w).abs() <= 0.0015, "{g} vs {w}");
    }
    assert_eq!(s.label(&s.peaks[want.len() - 1]), "7.26");
    // The open status names it.
    assert_eq!(
        crate::spectrum::summary(&d).unwrap(),
        "Spectrum: Ethyl acetate 1H NMR (synthetic test spectrum) · 5251 points · 10 peaks"
    );
    // Higher threshold: only the singlet and the strongest lines.
    let mut s2 = s.clone();
    s2.threshold = 0.5;
    s2.find_peaks();
    assert_eq!(s2.peaks.len(), 2, "{:?}", s2.peaks);
}

#[test]
fn ir_ms_and_uv_spectra_import() {
    let ir = open("acetone_ir.jdx");
    let s = spec(&ir);
    assert_eq!(s.class, Class::Infrared);
    assert!(s.inverted, "transmittance peaks point down");
    assert_eq!(s.view, [4000., 400.]);
    let xs: Vec<f64> = s.peaks.iter().map(|p| p.x).collect();
    assert_eq!(xs, vec![1220., 1364., 1716., 2964.], "nearest 4 cm-1 sample of each band");
    assert_eq!(s.label(&s.peaks[2]), "1716");

    let ms = open("methanol_ms.jdx");
    let s = spec(&ms);
    assert_eq!(s.class, Class::MassSpectrum);
    assert!(s.sticks);
    assert_eq!(s.count(), 6);
    assert!(s.view[0] < s.view[1]);
    // m/z 33 (1 %) is under the 5 % threshold.
    assert_eq!(s.peaks.iter().map(|p| s.label(p)).collect::<Vec<_>>(), ["15", "28", "29", "31", "32"]);
    assert!(s.show_y_axis);

    let uv = open("uvvis_sqz.jdx");
    let s = spec(&uv);
    assert_eq!(s.class, Class::UVVis);
    assert_eq!(s.count(), 201);
    assert_eq!(s.title, "UV-Vis absorption (synthetic test spectrum)");
    assert_eq!(s.peaks.iter().map(|p| p.x).collect::<Vec<_>>(), vec![254., 320.]);
    assert!((s.value_at(254.) - 1.2 - 0.4 / (1. + (66f64 / 15.).powi(2))).abs() < 0.002);
}

#[test]
fn spectrum_round_trips_through_cdxml_and_cdx() {
    let mut d = open("ethyl_acetate_1h.jdx");
    // Edited axes, range and labels survive.
    {
        let s = d.figures[0].spectrum.as_deref_mut().unwrap();
        s.view = [5., 0.5];
        s.y_view = Some([-0.1, 2.]);
        s.show_y_axis = true;
        s.x_label = "δ (ppm)".into();
        s.peaks[4].label = "CH3CO".into();
        s.peaks[0].hidden = true;
        s.decimals = 3;
    }
    let before = spec(&d).clone();
    let xml = d.cdxml();
    assert!(xml.contains("<spectrum id=") && xml.contains(r#"Class="NMR""#) && xml.contains(r#"XType="PartsPerMillion""#));
    let back = Doc::parse(&xml, "cdxml").unwrap();
    assert_eq!(back.figures.len(), 1);
    let s = spec(&back);
    assert_eq!(s.ys.len(), before.ys.len());
    assert!(s.ys.iter().zip(&before.ys).all(|(a, b)| a == b));
    assert_eq!((s.x_first, s.x_step), (before.x_first, before.x_step));
    assert_eq!(s.view, before.view);
    assert_eq!(s.y_view, before.y_view);
    assert_eq!(s.peaks, before.peaks);
    assert_eq!((s.x_label.as_str(), s.decimals, s.show_y_axis), ("δ (ppm)", 3, true));
    assert_eq!(s.title, before.title);
    let (f0, f1) = (&d.figures[0], &back.figures[0]);
    // Same size (the writer moves the drawing to the page corner).
    assert!((f0.x - f1.x).length() < 0.01 && (f0.y - f1.y).length() < 0.01);
    assert_eq!(crate::savefmt::losses(&d, "cdxml").unwrap(), None);
    // Binary CDX carries the same object (data as FLOAT64 points).
    let cdx = d.to_cdx().unwrap();
    let back = Doc::from_cdx(&cdx).unwrap();
    let s = spec(&back);
    assert_eq!(s.ys, before.ys);
    assert_eq!(s.peaks, before.peaks);
    assert_eq!(s.class, Class::Nmr);
    assert_eq!(crate::savefmt::losses(&d, "cdx").unwrap(), None);
    // Saving over a file with a spectrum no longer warns about it.
    assert_eq!(crate::savefmt::unread_cdxml(&xml), None);
    // Stick spectra round trip exactly as well.
    let ms = open("methanol_ms.jdx");
    let back = Doc::parse(&ms.cdxml(), "cdxml").unwrap();
    assert_eq!(spec(&back).points, spec(&ms).points);
    assert!(spec(&back).sticks);
    // .bond keeps it too.
    let json = serde_json::to_string(&d).unwrap();
    let bond = Doc::parse(&json, "bond").unwrap();
    let s = spec(&bond);
    assert_eq!((s.peaks.len(), s.view, s.count()), (before.peaks.len(), before.view, before.count()));
    assert!(s.ys.iter().zip(&before.ys).all(|(a, b)| (a - b).abs() <= 1e-12 * b.abs().max(1.)));
}

/// A `<spectrum>` as ChemDraw stores one: evenly spaced values as text,
/// scaled by YScale, no Bondpaper attributes (written by hand).
const CHEMDRAW_STYLE: &str = r#"<?xml version="1.0" encoding="UTF-8" ?>
<!DOCTYPE CDXML SYSTEM "http://www.cambridgesoft.com/xml/cdxml.dtd" >
<CDXML BondLength="14.40"><colortable><color r="1" g="1" b="1"/><color r="0" g="0" b="0"/><color r="0" g="0" b="1"/></colortable>
<page id="1" BoundingBox="0 0 540 720">
<spectrum id="5" BoundingBox="50 60 330 200" Z="3" color="4" XSpacing="-0.5" XLow="10" XType="PartsPerMillion" YType="ArbitraryUnits" XAxisLabel="ppm" Class="NMR" YLow="0" YScale="0.01">
0 0 1 3 100 3 1 0 0 0 0 0 2 6 250 6 2 0 0 0 0
</spectrum>
</page></CDXML>"#;

#[test]
fn chemdraw_style_spectrum_reads_and_cdx_values_match_chemdraws() {
    let (d, skipped) = Doc::xml_report(CHEMDRAW_STYLE).unwrap();
    assert!(skipped.list().is_none(), "{:?}", skipped.list());
    let s = spec(&d);
    assert_eq!(s.class, Class::Nmr);
    assert_eq!(s.count(), 21);
    assert_eq!((s.x_first, s.x_step), (10., -0.5));
    assert!((s.ys[4] - 1.).abs() < 1e-12 && (s.ys[14] - 2.5).abs() < 1e-12, "YScale applied");
    // Peaks are found for a spectrum that has none stored.
    assert_eq!(s.peaks.iter().map(|p| p.x).collect::<Vec<_>>(), vec![3., 8.]);
    assert_eq!(s.view, [10., 0.], "ppm reads right to left");
    assert_eq!(d.figures[0].pen.rgb, [0, 0, 255]);
    let f = &d.figures[0];
    let (lo, hi) = (f.corners()[0], f.corners()[2]);
    let k = L / 14.4;
    assert!((lo - vec2(50., 60.) * k).length() < 0.01 && (hi - vec2(330., 200.) * k).length() < 0.01);
    // CDX: the enumerations and the axis values use their binary codes.
    let cdx = crate::cdx::from_cdxml(CHEMDRAW_STYLE).unwrap();
    let find = |tag: u16| cdx.windows(2).position(|w| u16::from_le_bytes([w[0], w[1]]) == tag);
    assert!(find(0x8010).is_some(), "spectrum object");
    let at = find(0x1007).unwrap();
    assert_eq!(&cdx[at + 2..at + 6], &[2, 0, 6, 0], "Class NMR = 6");
    let at = find(0x1006).unwrap();
    assert_eq!(u16::from_le_bytes([cdx[at + 2], cdx[at + 3]]), 21 * 8, "21 FLOAT64 data points");
    let back = Doc::from_cdx(&cdx).unwrap();
    assert_eq!(spec(&back).ys, s.ys);
}

#[test]
fn spectrum_is_a_scalable_selectable_figure() {
    let d = open("ethyl_acetate_1h.jdx");
    let f = &d.figures[0];
    // Picked anywhere inside the frame.
    assert!(matches!(crate::editor::hit(&d, f.center), crate::editor::Hit::Graphic(0)));
    let marks: Vec<crate::render::Mark> = f.marks().collect();
    let texts: Vec<&str> = marks
        .iter()
        .filter_map(|m| match m {
            crate::render::Mark::Text(_, t, ..) => Some(t.as_str()),
            _ => None,
        })
        .collect();
    for t in ["ppm", "2.05", "7.26", "Ethyl acetate 1H NMR (synthetic test spectrum)", "0", "10"] {
        assert!(texts.contains(&t), "{t} in {texts:?}");
    }
    // Every mark stays inside the frame (the trace is thinned to the width).
    let paths: usize = marks
        .iter()
        .map(|m| match m {
            crate::render::Mark::Path(p, _) => p.len(),
            _ => 0,
        })
        .sum();
    assert!(paths < 4000, "{paths} points drawn");
    let (lo, hi) = (f.corners()[0], f.corners()[2]);
    for m in &marks {
        if let crate::render::Mark::Path(p, _) = m {
            for q in p {
                assert!(q.x >= lo.x - 0.5 && q.x <= hi.x + 0.5 && q.y >= lo.y - 0.5 && q.y <= hi.y + 0.5, "{q:?}");
            }
        }
    }
    // Labels do not overlap.
    let l = crate::spectrum::layout(f, f.spectrum.as_deref().unwrap());
    let mut row: Vec<(f32, f32)> = l.peaks.iter().map(|p| (p.2.x, p.3)).collect();
    row.sort_by(|a, b| a.0.total_cmp(&b.0));
    for w in row.windows(2) {
        assert!(w[1].0 - w[0].0 >= (w[0].1 + w[1].1) * 0.5 - 0.01);
    }
    // Scaling the figure scales the plot; the svg export draws it.
    let mut big = d.clone();
    big.figures[0].map(&|p| p * 2.);
    assert!(big.figures[0].valid());
    let svg = big.svg(false);
    assert!(svg.contains(">7.26<"), "peak label in the SVG");
}

#[test]
fn peak_assignment_links_follow_edits_and_files() {
    let mut e = Editor::default();
    let mut d = open("ethyl_acetate_1h.jdx");
    // Ethyl acetate below the spectrum: C1(H3)-C2(=O3)-O4-C5(H2)-C6(H3).
    let base = vec2(100., 420.);
    let pts = [(0., 0.), (1., 0.), (1., -1.), (2., 0.), (3., 0.), (4., 0.)];
    let els = ["C", "C", "O", "O", "C", "C"];
    for ((x, y), el) in pts.iter().zip(els) {
        d.add(base + vec2(*x, *y) * L, el);
    }
    for (a, b, k) in [(0, 1, 1), (1, 2, 2), (1, 3, 1), (3, 4, 1), (4, 5, 1)] {
        d.link(a, b, k)
    }
    e.doc = d;
    e.tool = Tool::PeakAssign;
    let f = &e.doc.figures[0];
    let s = f.spectrum.as_deref().unwrap();
    let singlet = s.peaks.iter().position(|p| (p.x - 2.05).abs() < 0.002).unwrap();
    let tip = crate::spectrum::tip(f, singlet).unwrap();
    // Click the peak, then the atom.
    assert!(crate::spectrum::release(&mut e, tip, tip));
    assert_eq!(e.assign.pending.get(), Some((0, singlet)));
    let c1 = e.doc.atoms[0].p;
    assert!(crate::spectrum::release(&mut e, c1, c1));
    assert_eq!(spec(&e.doc).peaks[singlet].atoms, vec![0]);
    assert_eq!(e.cmds.undo_names.last().map(String::as_str), Some("Assign Peak"));
    // Drag from an atom to a peak links too; the CH2 quartet to C5.
    let q = spec(&e.doc).peaks.iter().position(|p| (p.x - 4.111).abs() < 0.002).unwrap();
    let qtip = crate::spectrum::tip(&e.doc.figures[0], q).unwrap();
    let c5 = e.doc.atoms[4].p;
    assert!(crate::spectrum::release(&mut e, c5, qtip));
    assert_eq!(spec(&e.doc).peaks[q].atoms, vec![4]);
    // Doing it again unlinks; undo brings it back.
    assert!(crate::spectrum::release(&mut e, qtip, c5));
    assert!(spec(&e.doc).peaks[q].atoms.is_empty());
    e.history(true);
    assert_eq!(spec(&e.doc).peaks[q].atoms, vec![4]);
    // Deleting an earlier atom renumbers the links; deleting the atom drops it.
    let mut d = e.doc.clone();
    d.remove(vec![2]);
    assert_eq!(spec(&d).peaks[q].atoms, vec![3]);
    assert_eq!(spec(&d).peaks[singlet].atoms, vec![0]);
    d.remove(vec![0]);
    assert!(spec(&d).peaks[singlet].atoms.is_empty());
    // CDXML and CDX keep the links on the same atoms.
    for back in [Doc::parse(&e.doc.cdxml(), "cdxml").unwrap(), Doc::from_cdx(&e.doc.to_cdx().unwrap()).unwrap()] {
        let s = spec(&back);
        assert_eq!(s.peaks[singlet].atoms, vec![0]);
        assert_eq!(s.peaks[q].atoms, vec![4]);
        assert_eq!(back.atoms[4].e, "C");
        let rel = |d: &Doc| d.atoms[4].p - d.atoms[0].p;
        assert!((rel(&back) - rel(&e.doc)).length() < 0.01);
    }
    // Copying the whole drawing and pasting keeps the copy's links on the
    // copied atoms.
    e.tool = Tool::Select;
    e.selection = crate::selection::Selection {
        atoms: (0..6).collect(),
        figures: vec![0],
        ..Default::default()
    };
    let clip = e.selection.crop(&e.doc);
    assert_eq!(spec(&clip).peaks[q].atoms, vec![4]);
    e.clip = clip;
    e.paste();
    assert_eq!(e.doc.atoms.len(), 12);
    assert_eq!(e.doc.figures[1].spectrum.as_deref().unwrap().peaks[q].atoms, vec![10]);
    // A copy of the spectrum alone has no links.
    e.selection = crate::selection::Selection {
        figures: vec![0],
        ..Default::default()
    };
    assert!(spec(&e.selection.crop(&e.doc)).peaks.iter().all(|p| p.atoms.is_empty()));
}

#[test]
fn peaks_can_be_added_relabelled_and_refound() {
    let d = open("uvvis_sqz.jdx");
    let mut s = spec(&d).clone();
    s.peaks[0].label = "π→π*".into();
    s.peaks[0].atoms = vec![3];
    // Adding near a band snaps to its maximum.
    assert_eq!(s.add_peak(252.), None, "a peak is already there");
    let k = s.add_peak(318.5);
    assert_eq!(k, None);
    s.peaks.remove(1);
    assert_eq!(s.add_peak(318.), Some(1));
    assert_eq!(s.peaks[1].x, 320.);
    // Finding peaks again keeps the label and the atom of the same peak.
    s.find_peaks();
    assert_eq!(s.peaks[0].label, "π→π*");
    assert_eq!(s.peaks[0].atoms, vec![3]);
    s.full_view();
    assert_eq!(s.view, [200., 400.]);
    // JCAMP-DX export reads back the same data.
    let j = crate::jcamp::parse(&crate::spectrum::to_jcamp(&s)).unwrap();
    let back = Spectrum::from_jcamp(&j);
    assert_eq!(back.count(), s.count());
    assert!(back.ys.iter().zip(&s.ys).all(|(a, b)| (a - b).abs() < 1e-6));
    assert_eq!(back.class, Class::UVVis);
    let ms = open("methanol_ms.jdx");
    let j = crate::jcamp::parse(&crate::spectrum::to_jcamp(spec(&ms))).unwrap();
    assert_eq!(Spectrum::from_jcamp(&j).points, spec(&ms).points);
}

#[test]
fn spectrum_files_open_from_the_open_dialog_types() {
    for ext in ["jdx", "dx", "jcamp", "cif"] {
        assert!(crate::shell::OPENABLE.contains(&ext), "{ext}");
    }
    let mut e = Editor::default();
    e.insert_file(&fixture("methanol_ms.jdx")).unwrap();
    assert_eq!(e.doc.figures.len(), 1);
    assert!(e.doc.figures[0].spectrum.is_some());
    assert!(crate::shell::read_doc(&fixture("nope.jdx")).is_err());
    // A broken file is an error, not a panic.
    assert!(Doc::parse("##TITLE= x\n##XYDATA= (X++(Y..Y))\n1 A~\n##END=", "jdx").is_err());
}

#[test]
fn cif_opens_in_perspective() {
    let cif = "data_benzene_test\n_cell_length_a 7.0\n_cell_length_b 7.0\n_cell_length_c 7.0\n\
        _cell_angle_alpha 90\n_cell_angle_beta 90\n_cell_angle_gamma 90\nloop_\n_atom_site_label\n\
        _atom_site_fract_x\n_atom_site_fract_y\n_atom_site_fract_z\n";
    // A benzene ring (1.39 Å) tilted out of the cell's xy plane.
    let mut text = cif.to_string();
    for k in 0..6 {
        let t = std::f64::consts::TAU * k as f64 / 6.;
        let (x, y, z) = (1.39 * t.cos(), 1.39 * t.sin() * 0.8, 1.39 * t.sin() * 0.6);
        text += &format!("C{} {:.5} {:.5} {:.5}\n", k + 1, 0.5 + x / 7., 0.5 + y / 7., 0.5 + z / 7.);
    }
    let d = Doc::parse(&text, "cif").unwrap();
    assert_eq!(d.atoms.len(), 6);
    assert_eq!(d.bonds.len(), 6);
    assert!(d.depth_cue);
    // Turned flat into the drawing plane: little depth left, full-size bonds.
    assert!(d.atoms.iter().all(|a| a.z.abs() < 2.), "{:?}", d.atoms.iter().map(|a| a.z).collect::<Vec<_>>());
    for b in &d.bonds {
        assert!(((d.atoms[b.0].p - d.atoms[b.1].p).length() - L).abs() < 1.);
    }
}
