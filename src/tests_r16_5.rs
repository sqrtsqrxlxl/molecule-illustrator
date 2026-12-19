//! Round 16, wave-2 leftovers (R16-5 and the wave-1 partial items).
//!
//! - Repeat ranges (`'2-4'`) stay refused everywhere a HELM is typed or
//!   pasted (Paste Special, the Biomolecule Editor), and nothing changes.
//!   ChemDraw's own answer is a window check (backlog 16, step 2).
//! - `?` (an unknown monomer) stays `?` in Copy As HELM, which is valid
//!   HELM 2. A chain holding one cannot be written in ChemDraw 23's
//!   monomer form, so it keeps the text-label form while the other chains
//!   of the same document are written as monomer nodes.
//! - Fixture 36: ChemDraw saved 31 × 12 pages; Bondpaper reads, shows and
//!   writes 31 × 12 (it read at most 10 × 10 before).
//! - Export ▸ EMF and Export ▸ WMF (their own writers with TrueType text,
//!   not part of the E1 fix) put each atom label where the drawing has it:
//!   GDI plays them and the label ink around each atom is compared with
//!   resvg's rendering of the drawing.
use crate::commands::Cmd;
use crate::editor::Editor;
use crate::model::Doc;
use std::path::PathBuf;

fn authored(name: &str) -> PathBuf {
    PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("tests/fixtures/chemdraw_authored").join(name)
}
fn paste(h: &str) -> Doc {
    crate::residue_lib::paste(h, &Doc::default()).unwrap_or_else(|e| panic!("{h}: {e}")).0
}
fn helm(d: &Doc) -> String {
    crate::biopolymer::helm_text(d).unwrap_or_else(|e| panic!("{e}"))
}
fn formula(d: &Doc) -> String {
    crate::labels::expanded(d).analyze().formula()
}
fn round_trip(d: &Doc) -> Vec<(&'static str, Doc)> {
    vec![("cdxml", Doc::parse(&d.cdxml(), "cdxml").unwrap()), ("cdx", Doc::from_cdx(&d.to_cdx().unwrap()).unwrap())]
}

// ------------------------------------------------------- repeat ranges

/// A range typed into the Biomolecule Editor is refused with the same
/// message as Paste Special, and the draft stays what it was.
#[test]
fn a_repeat_range_is_refused_in_the_biomolecule_editor_too() {
    let mut ed = crate::bio_editor::BioEditor::default();
    ed.load("PEPTIDE1{A.G}$$$$V2.0").unwrap();
    let before = ed.ready().unwrap();
    ed.edit_helm("PEPTIDE1{(A.G)'2-4'}$$$$V2.0");
    let e = ed.ready().unwrap_err();
    assert!(e.contains("'2-4' is a range") && e.contains("'2'"), "{e}");
    // A count is taken.
    ed.edit_helm("PEPTIDE1{(A.G)'2'}$$$$V2.0");
    let now = ed.ready().unwrap();
    assert_ne!(now, before);
    assert_eq!(crate::helm::Helm::parse(&now).unwrap().polymers[0].expanded(100).unwrap().len(), 4);
}

/// Paste Special ▸ HELM of a range leaves the drawing and its undo
/// history alone.
#[test]
fn a_refused_range_leaves_the_drawing_alone() {
    let mut e = Editor::default();
    e.paste_text(Cmd::PasteHelm, "PEPTIDE1{C.D}$$$$V2.0").unwrap();
    let (atoms, undo) = (e.doc.atoms.len(), e.undo.len());
    let err = e.paste_text(Cmd::PasteHelm, "PEPTIDE1{(A.G)'2-4'}$$$$V2.0").unwrap_err();
    assert!(err.contains("is a range"), "{err}");
    assert_eq!((e.doc.atoms.len(), e.undo.len()), (atoms, undo));
}

// ------------------------------------------------------------ unknowns

/// `?` stays `?` (valid HELM 2) and its chain keeps the text-label form,
/// through CDXML and CDX, with the same formula (the unknown left out).
#[test]
fn an_unknown_monomer_keeps_its_chain_in_the_text_label_form() {
    let h = "PEPTIDE1{A.?.G}$$$$V2.0";
    let d = paste(h);
    assert_eq!(helm(&d), h);
    let xml = d.cdxml();
    assert!(!xml.contains(r#"NodeType="Monomer""#), "a chain with ? is not written as monomer nodes");
    assert!(xml.contains(r#"NodeType="Nickname""#));
    for (how, r) in round_trip(&d) {
        assert_eq!(helm(&r), h, "{how}");
        assert_eq!(formula(&r), formula(&d), "{how}");
        assert_eq!(formula(&r), formula(&paste("PEPTIDE1{A.G}$$$$V2.0")), "{how}: ? is left out of the formula");
    }
}

/// One document, two chains: the chain of library monomers is written as
/// monomer nodes, the chain with `?` in the text-label form. Both read
/// back as they were.
#[test]
fn forms_are_mixed_only_between_chains() {
    let mut e = Editor::default();
    e.paste_text(Cmd::PasteHelm, "PEPTIDE1{A.?.G}$$$$V2.0").unwrap();
    e.paste_text(Cmd::PasteHelm, "PEPTIDE1{C.[dA].F}$$$$V2.0").unwrap();
    let d = e.doc.clone();
    assert_eq!(crate::biopoly::chains(&d).len(), 2);
    let xml = d.cdxml();
    assert!(xml.contains(r#"NodeType="Monomer""#) && xml.contains(r#"NodeType="Nickname""#), "one chain in each form");
    let before = helm(&d);
    assert!(before.contains('?') && before.contains("[dA]"), "{before}");
    for (how, r) in round_trip(&d) {
        assert_eq!(helm(&r), before, "{how}");
        assert_eq!(formula(&r), formula(&d), "{how}");
        assert_eq!(crate::biopoly::chains(&r).len(), 2, "{how}");
    }
}

// --------------------------------------------------------- fixture 36

fn page_tag(xml: &str) -> String {
    let at = xml.find("<page").expect("a page");
    let end = xml[at..].find('>').expect("page end") + at;
    xml[at..end].to_string()
}

/// Fixture 36 has 31 × 12 pages: Bondpaper reads them (it read 10 × 10),
/// writes them back unchanged, and a Page Setup change keeps the count.
#[test]
fn fixture_36_keeps_its_31_by_12_pages() {
    for ext in ["cdxml", "cdx"] {
        let p = authored(&format!("36_page_definitions.{ext}"));
        if !p.exists() {
            continue;
        }
        let bytes = std::fs::read(&p).unwrap();
        let d = if ext == "cdx" { Doc::from_cdx(&bytes).unwrap() } else { Doc::parse(&String::from_utf8_lossy(&bytes), "cdxml").unwrap() };
        assert_eq!((d.print.across, d.print.down), (31, 12), "{ext}");
        assert!(d.print.valid());
        for xml in [d.cdxml(), crate::cdx::to_cdxml(&d.to_cdx().unwrap()).unwrap()] {
            let page = page_tag(&xml);
            assert!(page.contains(r#"WidthPages="31""#) && page.contains(r#"HeightPages="12""#), "{ext}: {page}");
            assert!(page.contains(r#"BoundingBox="0 0 16740 8637""#), "{ext}: {page}");
            assert!(!page.contains("Bondpaper"), "{ext}: {page}");
        }
        // .bond keeps it too.
        let bond = Doc::parse(&serde_json::to_string(&d).unwrap(), "bond").unwrap();
        assert_eq!((bond.print.across, bond.print.down), (31, 12));
        // The page view draws every page.
        assert_eq!(crate::print::tiles(&d).len(), 31 * 12);
        // A structure drawn on it, and a new margin from Page Setup (the
        // page is then written from the model, which held 10 × 10 before).
        let mut edited = d.clone();
        edited.atoms.extend(Doc::from_smiles("C").unwrap().atoms);
        edited.style.margin = 20.;
        for (how, r) in round_trip(&edited) {
            assert_eq!((r.print.across, r.print.down), (31, 12), "{ext} edited, {how}");
        }
        assert!(page_tag(&edited.cdxml()).contains(r#"WidthPages="31""#), "{ext}");
    }
}

/// Page counts above 10 are a setting like any other, up to
/// `print::MAX_PAGES`; larger values in a file are clamped.
#[test]
fn page_counts_up_to_the_maximum_round_trip() {
    let mut d = Doc::from_smiles("CCO").unwrap();
    d.print.across = 31;
    d.print.down = crate::print::MAX_PAGES;
    assert!(d.print.valid());
    for (how, r) in round_trip(&d) {
        assert_eq!((r.print.across, r.print.down), (31, crate::print::MAX_PAGES), "{how}");
    }
    d.print.across = crate::print::MAX_PAGES + 1;
    assert!(!d.print.valid());
    let xml = Doc::from_smiles("CCO").unwrap().cdxml();
    let big = xml.replacen(r#"WidthPages="1""#, r#"WidthPages="250""#, 1);
    assert_ne!(big, xml);
    let r = Doc::parse(&big, "cdxml").unwrap();
    assert_eq!(r.print.across, crate::print::MAX_PAGES);
}

// ------------------------------------------------------- check files

/// Writes the R16-5 files for the window check into `BONDPAPER_CHECK_DIR`
/// (next to the R16-1 files), with `r16_5_check.txt` saying what to look
/// at. Run with `BONDPAPER_CHECK_DIR=<dir> cargo test --release
/// tests_r16_5::write_r16_5_check_files -- --ignored`.
#[test]
#[ignore]
fn write_r16_5_check_files() {
    let out = std::env::var("BONDPAPER_CHECK_DIR").map(PathBuf::from).unwrap_or_else(|_| std::env::temp_dir().join("r16_check"));
    std::fs::create_dir_all(&out).unwrap();
    let mut txt = String::from("file\tformula\tCopy As HELM\tlook at\n");
    let mut write = |name: &str, d: &Doc, look: &str| {
        std::fs::write(out.join(format!("{name}.cdxml")), crate::savefmt::encode(d, "cdxml", true, "").unwrap()).unwrap();
        std::fs::write(out.join(format!("{name}.cdx")), crate::savefmt::encode(d, "cdx", true, "").unwrap()).unwrap();
        let h = crate::biopolymer::helm_text(d).unwrap_or_else(|_| "-".into());
        txt += &format!("{name}\t{}\t{h}\t{look}\n", formula(d));
    };
    write(
        "unknown_in_chain",
        &paste("PEPTIDE1{A.?.G}$$$$V2.0"),
        "text-label chain with ?; ChemDraw's Copy As HELM (B2 gave an empty inline monomer [ |$$|] for ?)",
    );
    let mut e = Editor::default();
    e.paste_text(Cmd::PasteHelm, "PEPTIDE1{A.?.G}$$$$V2.0").unwrap();
    e.paste_text(Cmd::PasteHelm, "PEPTIDE1{C.[dA].F}$$$$V2.0").unwrap();
    write(
        "mixed_forms",
        &e.doc,
        "one text-label chain (A-?-G) and one monomer-node chain (C-dA-F) in one document: both open, the second as HELM monomer graphics",
    );
    let p = authored("36_page_definitions.cdxml");
    if p.exists() {
        let mut d = Doc::parse(&std::fs::read_to_string(&p).unwrap(), "cdxml").unwrap();
        d.atoms.extend(Doc::from_smiles("CCO").unwrap().atoms.into_iter().take(1));
        write("page_definitions_31x12", &d, "fixture 36 with one carbon added: Document Settings > Layout still 31 pages wide x 12 tall");
    }
    // Export ▸ EMF / WMF (editable text) and the Office object picture of
    // the E1 drawing, to insert as pictures in Word.
    let d = Doc::from_smiles("NC(=O)c1ccc(Cl)nc1").unwrap();
    use crate::imgexport::{export, ImageFormat};
    std::fs::write(out.join("labels_export.emf"), export(&d, ImageFormat::Emf, false, Default::default()).unwrap()).unwrap();
    std::fs::write(out.join("labels_export.wmf"), export(&d, ImageFormat::Wmf, false, Default::default()).unwrap()).unwrap();
    std::fs::write(out.join("labels_object.emf"), d.emf(false).unwrap()).unwrap();
    txt += &format!(
        "labels_export.emf, labels_export.wmf, labels_object.emf\t{}\t-\tWord Insert > Pictures: O, Cl, ring N and NH2 on their atoms, none clipped, the three alike\n",
        formula(&d)
    );
    std::fs::write(out.join("r16_5_check.txt"), txt).unwrap();
}

// --------------------------------------------- Export ▸ EMF / WMF labels

#[cfg(windows)]
mod export_labels {
    use super::*;
    use crate::imgexport::Prim;
    use crate::render::Mark;
    use windows::Win32::Graphics::Gdi::*;

    /// White-background pixels (0x00RRGGBB) of a GDI drawing of `w` × `h`.
    fn canvas(w: i32, h: i32, draw: impl FnOnce(HDC)) -> Vec<u32> {
        // SAFETY: a memory DC with a DIB section that is selected, drawn,
        // copied and released here.
        unsafe {
            let dc = CreateCompatibleDC(None);
            let bmi = BITMAPINFO {
                bmiHeader: BITMAPINFOHEADER {
                    biSize: std::mem::size_of::<BITMAPINFOHEADER>() as u32,
                    biWidth: w,
                    biHeight: -h,
                    biPlanes: 1,
                    biBitCount: 32,
                    biCompression: BI_RGB.0,
                    ..Default::default()
                },
                ..Default::default()
            };
            let mut bits = std::ptr::null_mut();
            let bmp = CreateDIBSection(dc, &bmi, DIB_RGB_COLORS, &mut bits, None, 0).unwrap();
            let old = SelectObject(dc, bmp);
            let _ = PatBlt(dc, 0, 0, w, h, WHITENESS);
            draw(dc);
            let _ = GdiFlush();
            let px = std::slice::from_raw_parts(bits as *const u32, (w * h) as usize).to_vec();
            SelectObject(dc, old);
            let _ = DeleteObject(bmp);
            let _ = DeleteDC(dc);
            px.into_iter().map(|p| p & 0x00ff_ffff).collect()
        }
    }
    fn dark(p: u32) -> bool {
        let (r, g, b) = ((p >> 16) & 255, (p >> 8) & 255, p & 255);
        r * 3 + g * 6 + b < 128 * 10
    }
    /// Pixels per drawing unit of every rendering compared here.
    const PX: f32 = 2.;

    /// resvg's rendering of the drawing's SVG, and the pixel of drawing
    /// point (0, 0) in it.
    fn reference(d: &Doc) -> (Vec<u32>, i32, i32, emath::Vec2) {
        let tree = crate::style::parse_svg(&d.svg(false)).unwrap();
        let s = tree.size();
        let (w, h) = ((s.width() * PX).round() as i32, (s.height() * PX).round() as i32);
        let mut pm = resvg::tiny_skia::Pixmap::new(w as u32, h as u32).unwrap();
        pm.fill(resvg::tiny_skia::Color::WHITE);
        resvg::render(&tree, resvg::tiny_skia::Transform::from_scale(PX, PX), &mut pm.as_mut());
        let px = pm.data().chunks_exact(4).map(|c| (u32::from(c[0]) << 16) | (u32::from(c[1]) << 8) | u32::from(c[2])).collect();
        let (lo, _) = d.drawing_bounds();
        (px, w, h, -(lo - emath::Vec2::splat(60.)) * PX)
    }
    /// The drawing point that `imgexport::prims` puts at (0, 0) pt: found
    /// from the first line or path, which `prims` keeps in mark order.
    fn prims_origin(d: &Doc) -> emath::Vec2 {
        let marks = d.marks(false);
        let (list, _) = crate::imgexport::prims(d, false);
        let skip = list.len() - marks.len();
        let k = d.style.scale.max(1e-4);
        for (m, p) in marks.iter().zip(&list[skip..]) {
            let first = match m {
                Mark::Line(a, _) => *a,
                Mark::Path(pts, _) if !pts.is_empty() => pts[0],
                _ => continue,
            };
            if let Prim::Poly { pts, .. } = p {
                return first - pts[0] / k;
            }
        }
        panic!("no line in the drawing")
    }
    /// Centroid of the dark pixels within `r` of `at`, and how many.
    fn ink(px: &[u32], w: i32, h: i32, at: emath::Vec2, r: f32) -> (emath::Vec2, usize) {
        let (mut sum, mut n) = (emath::Vec2::ZERO, 0);
        for y in (at.y - r).floor() as i32..=(at.y + r).ceil() as i32 {
            for x in (at.x - r).floor() as i32..=(at.x + r).ceil() as i32 {
                if x >= 0 && y >= 0 && x < w && y < h && dark(px[(y * w + x) as usize]) {
                    sum += emath::vec2(x as f32, y as f32);
                    n += 1
                }
            }
        }
        (if n == 0 { at } else { sum / n as f32 }, n)
    }
    /// Each labelled atom's ink in `got` (pixel of drawing (0, 0) at `o`)
    /// sits where resvg's rendering of the drawing has it.
    fn same_labels(d: &Doc, got: &[u32], w: i32, h: i32, o: emath::Vec2, what: &str) -> usize {
        let (want, rw, rh, ro) = reference(d);
        let bond = crate::exchange::median_bond(d).unwrap() * PX;
        let mut checked = 0;
        for a in d.atoms.iter().filter(|a| a.e != "C") {
            let (c0, n0) = ink(&want, rw, rh, a.p * PX + ro, 0.45 * bond);
            let (c1, n1) = ink(got, w, h, a.p * PX + o, 0.45 * bond);
            assert!(n0 > 0 && n1 > 0, "{what}: no ink at {}", a.e);
            // Relative to the atom, the ink is in the same place.
            let off = (c1 - (a.p * PX + o)) - (c0 - (a.p * PX + ro));
            assert!(off.x.abs() <= 0.12 * bond && off.y.abs() <= 0.12 * bond, "{what}: {} label ink off by {off:?} (bond {bond} px)", a.e);
            // And about as much of it (a missing or doubled label fails).
            let ratio = n1 as f32 / n0 as f32;
            assert!((0.5..2.0).contains(&ratio), "{what}: {} ink {n1} vs {n0}", a.e);
            checked += 1
        }
        checked
    }

    fn drawings() -> Vec<(String, Doc)> {
        let mut out = vec![];
        for preset in [None, Some("ACS Document 1996"), Some("New Document")] {
            let mut d = Doc::from_smiles("NC(=O)c1ccc(Cl)nc1").unwrap();
            if let Some(p) = preset {
                crate::docstyle::apply_preset(&mut d, crate::docstyle::preset(p).unwrap());
            }
            out.push((format!("{preset:?}"), d))
        }
        let mut far = Doc::from_smiles("OCC(=O)N").unwrap();
        for a in &mut far.atoms {
            a.p += emath::vec2(900., -400.);
        }
        out.push(("moved".into(), far));
        out
    }

    /// Export ▸ EMF: GDI plays the file into its frame.
    #[test]
    fn exported_emf_labels_sit_on_their_atoms() {
        for (what, d) in drawings() {
            let emf = crate::imgexport::export(&d, crate::imgexport::ImageFormat::Emf, false, Default::default()).unwrap();
            let (_, size) = crate::imgexport::prims(&d, false);
            let k = d.style.scale.max(1e-4);
            // Points × PX / k pixels: the same pixels per drawing unit.
            let (w, h) = ((size.x * PX / k).round() as i32, (size.y * PX / k).round() as i32);
            // SAFETY: the metafile handle is deleted after playing.
            let got = canvas(w, h, |dc| unsafe {
                let m = SetEnhMetaFileBits(&emf);
                assert!(!m.is_invalid());
                let r = windows::Win32::Foundation::RECT { left: 0, top: 0, right: w, bottom: h };
                assert!(PlayEnhMetaFile(dc, m, &r).as_bool());
                let _ = DeleteEnhMetaFile(m);
            });
            let o = -prims_origin(&d) * PX;
            assert!(same_labels(&d, &got, w, h, o, &format!("EMF {what}")) >= 2);
        }
    }

    /// Export ▸ WMF: GDI plays the placeable metafile, its units mapped
    /// onto the frame.
    #[test]
    fn exported_wmf_labels_sit_on_their_atoms() {
        for (what, d) in drawings() {
            let wmf = crate::imgexport::export(&d, crate::imgexport::ImageFormat::Wmf, false, Default::default()).unwrap();
            let (_, size) = crate::imgexport::prims(&d, false);
            let k = d.style.scale.max(1e-4);
            let (w, h) = ((size.x * PX / k).round() as i32, (size.y * PX / k).round() as i32);
            let units = |i: usize| i16::from_le_bytes([wmf[i], wmf[i + 1]]) as i32;
            let (uw, uh) = (units(10) - units(6), units(12) - units(8));
            assert!(uw > 0 && uh > 0);
            // SAFETY: the metafile handle is deleted after playing.
            let got = canvas(w, h, |dc| unsafe {
                let m = SetMetaFileBitsEx(&wmf[22..]);
                assert!(!m.is_invalid());
                SetMapMode(dc, MM_ANISOTROPIC);
                let _ = SetWindowExtEx(dc, uw, uh, None);
                let _ = SetViewportExtEx(dc, w, h, None);
                assert!(PlayMetaFile(dc, m).as_bool());
                let _ = DeleteMetaFile(m);
            });
            let o = -prims_origin(&d) * PX;
            assert!(same_labels(&d, &got, w, h, o, &format!("WMF {what}")) >= 2);
        }
    }
}
