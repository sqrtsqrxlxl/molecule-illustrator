//! R16-2: Office embedding fixes found in the round-15 window session.
//!
//! - E1: the EMF picture (Office's cached presentation, the clipboard EMF and
//!   the metafile picture made from it) puts every atom label's glyph
//!   outlines on its atom. Checked by parsing the EMF records back and, on
//!   Windows, by letting GDI play the EMF and the metafile picture and
//!   comparing them with resvg's rendering of the same drawing.
//! - E2: a save the container starts itself (Word's Ctrl+S while the window
//!   has an unsent edit), Close and the user closing the window refresh the
//!   container's picture (fake advise sinks record OnDataChange and
//!   OnViewChange).
//! - E3: the short user type is the full name, as ChemDraw registers it.
//! - E4: the clipboard formats come in ChemDraw's order with no plain text
//!   unless "Copy CDXML as text" is on.
//! - E5: the window title of an embedded drawing names its container
//!   document on every open.
use crate::clipboard;
use crate::model::Doc;

// ------------------------------------------------------------------ E1

const EMR_HEADER: u32 = 1;
const EMR_POLYBEZIERTO: u32 = 5;
const EMR_MOVETOEX: u32 = 27;
const EMR_LINETO: u32 = 54;
const EMR_BEGINPATH: u32 = 59;
const EMR_FILLPATH: u32 = 62;
const EMR_STROKEANDFILLPATH: u32 = 63;
const EMR_STROKEPATH: u32 = 64;

/// One drawn path of an EMF: its drawing record and the bounding box of the
/// points that built it (logical units).
#[derive(Debug, Clone, Copy)]
struct Drawn {
    op: u32,
    lo: [f32; 2],
    hi: [f32; 2],
}

/// The header's bounds and every drawn path of an EMF, read from the
/// records (the path points, not the bounds a record claims).
fn read_emf(b: &[u8]) -> ([i32; 4], Vec<Drawn>) {
    let i32_at = |i: usize| i32::from_le_bytes(b[i..i + 4].try_into().unwrap());
    let u32_at = |i: usize| u32::from_le_bytes(b[i..i + 4].try_into().unwrap());
    assert_eq!(u32_at(0), EMR_HEADER);
    let bounds = [i32_at(8), i32_at(12), i32_at(16), i32_at(20)];
    let mut out = vec![];
    let mut pts: Vec<[f32; 2]> = vec![];
    let mut at = 0;
    while at + 8 <= b.len() {
        let ty = u32_at(at);
        let size = u32_at(at + 4) as usize;
        assert!(size >= 8 && at + size <= b.len());
        let p = |k: usize| [i32_at(at + 8 + 8 * k) as f32, i32_at(at + 12 + 8 * k) as f32];
        match ty {
            EMR_BEGINPATH => pts.clear(),
            EMR_MOVETOEX | EMR_LINETO => pts.push(p(0)),
            EMR_POLYBEZIERTO => {
                let n = u32_at(at + 24) as usize;
                for k in 0..n {
                    pts.push([i32_at(at + 28 + 8 * k) as f32, i32_at(at + 32 + 8 * k) as f32])
                }
            }
            EMR_FILLPATH | EMR_STROKEANDFILLPATH | EMR_STROKEPATH if !pts.is_empty() => {
                let mut lo = [f32::MAX; 2];
                let mut hi = [f32::MIN; 2];
                for q in &pts {
                    for i in 0..2 {
                        lo[i] = lo[i].min(q[i]);
                        hi[i] = hi[i].max(q[i]);
                    }
                }
                out.push(Drawn { op: ty, lo, hi });
                pts.clear()
            }
            _ => {}
        }
        at += size
    }
    assert_eq!(at, b.len());
    (bounds, out)
}

/// A drawing with O, Cl, ring-N and NH2 labels.
fn labelled() -> Doc {
    Doc::from_smiles("NC(=O)c1ccc(Cl)nc1").unwrap()
}

/// Where each labelled atom is in the EMF (logical units), its element,
/// the bond length in logical units, and the EMF's size.
fn label_atoms(d: &Doc) -> (Vec<(String, [f32; 2])>, f32) {
    let (lo, _) = d.drawing_bounds();
    let k = d.style.scale * 20.;
    let atoms = d
        .atoms
        .iter()
        .filter(|a| a.e != "C")
        .map(|a| (a.e.clone(), [(a.p.x - (lo.x - 60.)) * k, (a.p.y - (lo.y - 60.)) * k]))
        .collect();
    let bond = crate::exchange::median_bond(d).unwrap() * k;
    (atoms, bond)
}

/// E1 acceptance: every label's glyph outlines lie on its atom and inside
/// the frame. Returns how many labels were checked.
pub(crate) fn labels_sit_on_their_atoms(d: &Doc, emf: &[u8]) -> usize {
    let (bounds, drawn) = read_emf(emf);
    let (atoms, bond) = label_atoms(d);
    let fills: Vec<Drawn> = drawn.iter().copied().filter(|x| x.op == EMR_FILLPATH).collect();
    assert!(!fills.is_empty(), "labels are written as filled outlines");
    // Everything drawn is inside the frame.
    for x in &drawn {
        assert!(
            x.lo[0] >= bounds[0] as f32 - 1.
                && x.lo[1] >= bounds[1] as f32 - 1.
                && x.hi[0] <= bounds[2] as f32 + 1.
                && x.hi[1] <= bounds[3] as f32 + 1.,
            "{x:?} outside the frame {bounds:?}"
        );
    }
    // Glyph outlines side by side on one line (overlapping vertically, gap
    // under a third of a glyph's height) are one label, so a crowded
    // neighbour's subscript is never counted as part of this atom's label.
    let mut group: Vec<usize> = (0..fills.len()).collect();
    fn root(g: &mut [usize], mut i: usize) -> usize {
        while g[i] != i {
            g[i] = g[g[i]];
            i = g[i]
        }
        i
    }
    for i in 0..fills.len() {
        for j in i + 1..fills.len() {
            let (a, b) = (&fills[i], &fills[j]);
            let tall = (a.hi[1] - a.lo[1]).max(b.hi[1] - b.lo[1]);
            let gap = (b.lo[0] - a.hi[0]).max(a.lo[0] - b.hi[0]);
            if a.lo[1] < b.hi[1] && b.lo[1] < a.hi[1] && gap < tall / 3. {
                let (ri, rj) = (root(&mut group, i), root(&mut group, j));
                group[ri] = rj
            }
        }
    }
    let labels: Vec<Vec<&Drawn>> = {
        let mut by: std::collections::BTreeMap<usize, Vec<&Drawn>> = Default::default();
        for (i, f) in fills.iter().enumerate() {
            let r = root(&mut group, i);
            by.entry(r).or_default().push(f)
        }
        by.into_values().collect()
    };
    let mut checked = 0;
    for (e, at) in &atoms {
        // The label nearest this atom (within one bond length of its box).
        let away = |l: &Vec<&Drawn>| {
            let lo = [l.iter().map(|f| f.lo[0]).fold(f32::MAX, f32::min), l.iter().map(|f| f.lo[1]).fold(f32::MAX, f32::min)];
            let hi = [l.iter().map(|f| f.hi[0]).fold(f32::MIN, f32::max), l.iter().map(|f| f.hi[1]).fold(f32::MIN, f32::max)];
            let dx = (lo[0] - at[0]).max(at[0] - hi[0]).max(0.);
            let dy = (lo[1] - at[1]).max(at[1] - hi[1]).max(0.);
            (dx * dx + dy * dy).sqrt()
        };
        let near: Vec<&Drawn> = labels
            .iter()
            .filter(|l| away(l) < bond)
            .min_by(|a, b| away(a).total_cmp(&away(b)))
            .cloned()
            .unwrap_or_default();
        assert!(!near.is_empty(), "no label outline near {e} at {at:?}");
        let mut lo = [f32::MAX; 2];
        let mut hi = [f32::MIN; 2];
        for f in &near {
            for i in 0..2 {
                lo[i] = lo[i].min(f.lo[i]);
                hi[i] = hi[i].max(f.hi[i]);
            }
        }
        // The label is about one glyph tall and as wide as its text.
        let height = hi[1] - lo[1];
        assert!(height > 0.2 * bond && height < 0.9 * bond, "{e}: label height {height} for bond {bond}");
        // Vertically centred on the atom, horizontally the atom lies on the
        // label's first glyph (NH2 extends to the right, Cl is one span).
        let cy = (lo[1] + hi[1]) / 2.;
        assert!((cy - at[1]).abs() <= 0.15 * bond, "{e}: label centre {cy} vs atom {} (bond {bond})", at[1]);
        assert!(at[0] >= lo[0] - 0.15 * bond && at[0] <= hi[0] + 0.15 * bond, "{e}: atom x {} outside {lo:?}–{hi:?}", at[0]);
        let em = height;
        if e.len() == 1 && near.len() == 1 && (hi[0] - lo[0]) < 1.2 * em {
            // A one-letter label: its outline's centre is the atom.
            let c = [(lo[0] + hi[0]) / 2., cy];
            let dist = ((c[0] - at[0]).powi(2) + (c[1] - at[1]).powi(2)).sqrt();
            assert!(dist <= 0.15 * bond, "{e}: outline centre {c:?} is {dist} from the atom {at:?} (bond {bond})");
        } else {
            // NH2, H2N, OH, Cl: the atom sits on the element symbol, which
            // is at one end of the label but not past its edge.
            assert!(at[0] >= lo[0] + 0.15 * em && at[0] <= hi[0] - 0.15 * em, "{e}: atom x {} not on the label {lo:?}–{hi:?}", at[0]);
        }
        checked += 1
    }
    checked
}

#[test]
fn e1_emf_labels_sit_on_their_atoms() {
    for preset in [None, Some("ACS Document 1996"), Some("New Document")] {
        let mut d = labelled();
        if let Some(p) = preset {
            crate::docstyle::apply_preset(&mut d, crate::docstyle::preset(p).unwrap());
        }
        // The picture of an embedded object (Content) and of Office's cache.
        let emf = d.emf(true).unwrap();
        assert_eq!(labels_sit_on_their_atoms(&d, &emf), 4, "{preset:?}");
        let content = crate::ole::Content::new(d.clone());
        assert_eq!(labels_sit_on_their_atoms(&d, &content.emf), 4, "{preset:?} object picture");
        // The clipboard EMF (with the CDX in a comment).
        let p = clipboard::payload(&d, true, true);
        assert_eq!(labels_sit_on_their_atoms(&d, p.emf.as_ref().unwrap()), 4, "{preset:?} clipboard");
    }
    // A label on a moved drawing (far from the origin) still sits on its atom.
    let mut d = labelled();
    for a in &mut d.atoms {
        a.p += emath::vec2(900., -400.);
    }
    assert_eq!(labels_sit_on_their_atoms(&d, &d.emf(false).unwrap()), 4);
}

/// GDI renderings, compared with resvg's rendering of the same SVG.
#[cfg(windows)]
pub(crate) mod gdi {
    use super::*;
    use windows::Win32::{Foundation::*, Graphics::Gdi::*};

    /// White-background pixels (0x00RRGGBB) of a GDI drawing of `w` × `h`.
    pub(crate) fn canvas(w: i32, h: i32, draw: impl FnOnce(HDC)) -> Vec<u32> {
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
    pub(crate) fn dark(p: u32) -> bool {
        let (r, g, b) = ((p >> 16) & 255, (p >> 8) & 255, p & 255);
        r * 3 + g * 6 + b < 128 * 10
    }
    /// resvg's rendering of the drawing's SVG at `w` × `h`.
    pub(crate) fn reference(d: &Doc, w: i32, h: i32) -> Vec<u32> {
        let tree = crate::style::parse_svg(&d.svg(false)).unwrap();
        let mut pm = resvg::tiny_skia::Pixmap::new(w as u32, h as u32).unwrap();
        pm.fill(resvg::tiny_skia::Color::WHITE);
        let s = tree.size();
        let t = resvg::tiny_skia::Transform::from_scale(w as f32 / s.width(), h as f32 / s.height());
        resvg::render(&tree, t, &mut pm.as_mut());
        pm.data().chunks_exact(4).map(|c| (u32::from(c[0]) << 16) | (u32::from(c[1]) << 8) | u32::from(c[2])).collect()
    }
    /// Fraction of `a`'s dark pixels with a dark pixel of `b` within 2 px.
    pub(crate) fn covered(a: &[u32], b: &[u32], w: i32, h: i32) -> f32 {
        let (mut n, mut hit) = (0, 0);
        for y in 0..h {
            for x in 0..w {
                if !dark(a[(y * w + x) as usize]) {
                    continue;
                }
                n += 1;
                let near = (-2..=2).any(|dy| {
                    (-2..=2).any(|dx| {
                        let (xx, yy) = (x + dx, y + dy);
                        xx >= 0 && yy >= 0 && xx < w && yy < h && dark(b[(yy * w + xx) as usize])
                    })
                });
                if near {
                    hit += 1
                }
            }
        }
        if n == 0 {
            0.
        } else {
            hit as f32 / n as f32
        }
    }
    pub(crate) fn size(d: &Doc) -> (i32, i32) {
        let s = crate::style::parse_svg(&d.svg(false)).unwrap().size();
        ((s.width() * 2.).round() as i32, (s.height() * 2.).round() as i32)
    }

    #[test]
    fn e1_windows_draws_the_emf_and_metafile_picture_like_the_drawing() {
        let d = labelled();
        let (w, h) = size(&d);
        let want = reference(&d, w, h);
        let emf = d.emf(false).unwrap();
        // SAFETY: the metafile handle is deleted after playing.
        let got = canvas(w, h, |dc| unsafe {
            let m = SetEnhMetaFileBits(&emf);
            assert!(!m.is_invalid());
            let r = RECT { left: 0, top: 0, right: w, bottom: h };
            assert!(PlayEnhMetaFile(dc, m, &r).as_bool());
            let _ = DeleteEnhMetaFile(m);
        });
        let (a, b) = (covered(&want, &got, w, h), covered(&got, &want, w, h));
        assert!(a > 0.93 && b > 0.93, "EMF vs drawing: {a} {b}");
        // The metafile picture Office asks for (CF_METAFILEPICT), made by
        // GDI from the EMF.
        let mut m = crate::ole_com::medium_mfpict(&emf, crate::ole::emf_extent(&emf)).unwrap();
        // SAFETY: the METAFILEPICT global is read while the medium lives;
        // ReleaseStgMedium frees it and its metafile.
        let got = unsafe {
            let pict = crate::ole_com::global_bytes(HGLOBAL(m.u.hMetaFilePict));
            let hmf = HMETAFILE(isize::from_le_bytes(pict[16..24].try_into().unwrap()) as _);
            let px = canvas(w, h, |dc| {
                SetMapMode(dc, MM_ANISOTROPIC);
                let _ = SetViewportExtEx(dc, w, h, None);
                assert!(PlayMetaFile(dc, hmf).as_bool());
            });
            windows::Win32::System::Ole::ReleaseStgMedium(&mut m);
            px
        };
        let (a, b) = (covered(&want, &got, w, h), covered(&got, &want, w, h));
        assert!(a > 0.85 && b > 0.85, "metafile picture vs drawing: {a} {b}");
    }
}

// ------------------------------------------------------------------ E3

#[test]
fn e3_the_short_user_type_is_the_full_name_as_chemdraw_registers_it() {
    use crate::ole_reg::*;
    assert_eq!(SHORT_TYPE, USER_TYPE);
    let e = entries(std::path::Path::new(r"C:\Apps\Bondpaper\bondpaper.exe"));
    let get = |suffix: &str| {
        e.iter()
            .find(|x| x.key.ends_with(suffix) && x.name.is_none())
            .and_then(|x| x.value.clone())
    };
    assert_eq!(get(r"\AuxUserType\2").as_deref(), Some("Bondpaper Drawing"));
    assert_eq!(get(r"\AuxUserType\3").as_deref(), Some("Bondpaper"));
    assert_eq!(get(&format!(r"CLSID\{CLSID}")).as_deref(), Some("Bondpaper Drawing"));
    // The Object Descriptor names the full type as well.
    let od = crate::ole::object_descriptor((1000, 1000), APP_NAME);
    let at = u32::from_le_bytes(od[44..48].try_into().unwrap()) as usize;
    let name: Vec<u16> = od[at..].chunks_exact(2).map(|c| u16::from_le_bytes([c[0], c[1]])).take_while(|&u| u != 0).collect();
    assert_eq!(String::from_utf16(&name).unwrap(), USER_TYPE);
}

// ------------------------------------------------------------------ E4

#[test]
fn e4_copy_offers_chemdraws_formats_in_order_and_no_text_by_default() {
    let d = Doc::from_smiles("CC(=O)Oc1ccccc1C(=O)O").unwrap();
    let p = clipboard::payload(&d, true, true);
    assert!(!p.text, "Copy CDXML as text is off by default");
    assert_eq!(
        clipboard::formats(&p),
        [
            clipboard::CDX_FORMAT,
            clipboard::MOL_FORMAT,
            clipboard::EMF_FORMAT,
            clipboard::MFPICT_FORMAT,
            clipboard::DIB_FORMAT,
            clipboard::PNG_FORMAT
        ]
    );
    // While registered, a drag (and Copy) puts the embedded object first.
    let offered = crate::dragdrop::offered_formats(&p, true);
    assert_eq!(&offered[..4], &["Embed Source", "Object Descriptor", clipboard::CDX_FORMAT, clipboard::MOL_FORMAT]);
    assert!(!offered.contains(&clipboard::TEXT_FORMAT));
    // With the preference on, the CDXML comes last, after the pictures.
    let on = crate::prefs::Prefs { copy_cdxml_text: true, ..Default::default() };
    let p = crate::prefs::with_test(on, || clipboard::payload(&d, true, true));
    assert!(p.text);
    let f = clipboard::formats(&p);
    assert_eq!(f.last(), Some(&clipboard::TEXT_FORMAT));
    assert!(f.iter().position(|x| *x == clipboard::PNG_FORMAT) < f.iter().position(|x| *x == clipboard::TEXT_FORMAT));
    assert!(clipboard::describe(&p).contains("CDXML"));
    // The preference survives a prefs file round trip and defaults off for
    // an older file.
    let json = serde_json::to_string(&crate::prefs::Prefs { copy_cdxml_text: true, ..Default::default() }).unwrap();
    let back: crate::prefs::Prefs = serde_json::from_str(&json).unwrap();
    assert!(back.copy_cdxml_text);
    let old: crate::prefs::Prefs = serde_json::from_str("{}").unwrap();
    assert!(!old.copy_cdxml_text);
}

/// SMILES and other text copies (Edit ▸ Copy As) still give text.
#[test]
fn e4_copy_as_smiles_and_cdxml_still_give_text() {
    let e = crate::editor::Editor { doc: Doc::from_smiles("CCO").unwrap(), ..Default::default() };
    let t = e.copy_as_text(crate::commands::Cmd::CopySmiles).unwrap();
    assert_eq!(Doc::from_smiles(&t).unwrap().summary().0, "C2H6O");
    let t = e.copy_as_text(crate::commands::Cmd::CopyCdxml).unwrap();
    assert!(t.contains("<CDXML"));
}

/// Our own copy still pastes back without any text on the clipboard.
#[test]
fn e4_a_copy_without_text_pastes_back_from_cdx() {
    let d = Doc::from_smiles("c1ccncc1").unwrap();
    let p = clipboard::payload(&d, false, true);
    let mut e = crate::editor::Editor::default();
    e.paste_incoming(Some(clipboard::Incoming::Cdx(p.cdx.unwrap()))).unwrap();
    assert_eq!(e.doc.summary().0, "C5H5N");
    // So does Office's picture (the EMF carries the CDX).
    let mut e = crate::editor::Editor::default();
    e.paste_incoming(Some(clipboard::Incoming::Metafile(p.emf.unwrap()))).unwrap();
    assert_eq!(e.doc.summary().0, "C5H5N");
}

// ------------------------------------------------------------------ E5

mod title {
    use crate::editor::Editor;
    use crate::model::Doc;
    use crate::ole::{with, ToUi};
    use crate::workspace::Workspace;
    use eframe::egui::*;

    fn open(w: &mut Workspace, ctx: &Context, smiles: &str, object: &str) {
        w.ole_message(
            ToUi::Open { doc: Box::new(Doc::from_smiles(smiles).unwrap()), app: "Microsoft Word".into(), object: object.into() },
            ctx,
        );
    }
    /// The last window title the current tab sends in one frame.
    fn title_of(e: &mut Editor) -> Option<String> {
        let ctx = Context::default();
        let out = ctx.run(
            RawInput { screen_rect: Some(Rect::from_min_size(Pos2::ZERO, vec2(1200., 800.))), ..Default::default() },
            |ctx| e.draw_ui(ctx),
        );
        out.viewport_output
            .get(&ViewportId::ROOT)?
            .commands
            .iter()
            .filter_map(|c| match c {
                ViewportCommand::Title(t) => Some(t.clone()),
                _ => None,
            })
            .next_back()
    }

    #[test]
    fn e5_the_window_title_names_the_container_document_on_every_open() {
        let ctx = Context::default();
        with(|s| s.running = true);
        let mut w = Workspace::new();
        open(&mut w, &ctx, "CCO", "Report.docx");
        let cur = w.current;
        assert_eq!(crate::ole_ui::window_title(&w.tabs[cur]), "Drawing in Report.docx (Word)   —   Bondpaper");
        assert_eq!(title_of(&mut w.tabs[cur]).as_deref(), Some("Drawing in Report.docx (Word)   —   Bondpaper"));
        assert_eq!(crate::ole_ui::tab_name(&w.tabs[cur]), "Drawing in Report.docx (Word)");
        // The container closes the object; reopening it (the same window,
        // or a new one) names the document again, never "Untitled".
        w.ole_message(ToUi::Closed, &ctx);
        open(&mut w, &ctx, "CCN", "Report.docx");
        let cur = w.current;
        assert!(w.tabs[cur].embed.is_some());
        assert_eq!(title_of(&mut w.tabs[cur]).as_deref(), Some("Drawing in Report.docx (Word)   —   Bondpaper"));
        // A user tab opened meanwhile does not take the title from the
        // drawing being edited once Show brings it forward.
        w.insert(Editor { doc: Doc::from_smiles("N").unwrap(), ..Default::default() });
        w.ole_message(ToUi::Show, &ctx);
        let cur = w.current;
        assert!(w.tabs[cur].embed.is_some());
        // A rename after opening reaches the title, with the edit mark.
        w.ole_message(ToUi::Names { app: "Microsoft PowerPoint".into(), object: "Talk.pptx".into() }, &ctx);
        w.tabs[cur].doc.add(emath::vec2(80., 80.), "Cl");
        assert_eq!(title_of(&mut w.tabs[cur]).as_deref(), Some("Drawing in Talk.pptx (PowerPoint) *   —   Bondpaper"));
        // An ordinary tab keeps its file name.
        assert_eq!(crate::ole_ui::window_title(&Editor::default()), "Untitled   —   Bondpaper");
        let _ = crate::ole::poll();
        let _ = crate::ole::take_edits();
        let _ = crate::ole::take_requests();
    }
}

// ------------------------------------------------------------------ E2

#[cfg(windows)]
pub(crate) mod save_refresh {
    use crate::model::Doc;
    use crate::ole::{Content, ToUi};
    use crate::ole_com::*;
    use std::{cell::RefCell, rc::Rc};
    use windows::{
        core::*,
        Win32::{
            Foundation::*,
            Graphics::Gdi::*,
            System::{
                Com::{StructuredStorage::*, *},
                Ole::*,
            },
        },
    };
    use crate::ole_com::CF_ENHMETAFILE;

    pub(crate) struct Ole;
    impl Ole {
        pub(crate) fn init() -> Self {
            // SAFETY: balanced by Drop on the same thread.
            unsafe { OleInitialize(None).unwrap() };
            Ole
        }
    }
    impl Drop for Ole {
        fn drop(&mut self) {
            // SAFETY: matches `init`.
            unsafe { OleUninitialize() }
        }
    }

    #[derive(Default)]
    pub(crate) struct Window {
        pub(crate) ui: Vec<ToUi>,
        pub(crate) edits: Option<Doc>,
    }
    struct Host(Rc<RefCell<Window>>);
    impl crate::ole_com::Host for Host {
        fn to_ui(&self, m: ToUi) {
            self.0.borrow_mut().ui.push(m)
        }
        fn take_edits(&self) -> Option<Doc> {
            self.0.borrow_mut().edits.take()
        }
        fn has_edits(&self) -> bool {
            self.0.borrow().edits.is_some()
        }
        fn released(&self) {}
    }

    /// What the container's cache and client site saw.
    #[derive(Default)]
    pub(crate) struct Seen {
        pub(crate) pictures: Vec<Vec<u8>>,
        pub(crate) view_changes: u32,
        pub(crate) saves: u32,
    }
    #[implement(IAdviseSink)]
    struct Sink(Rc<RefCell<Seen>>);
    impl IAdviseSink_Impl for Sink_Impl {
        fn OnDataChange(&self, f: *const FORMATETC, m: *const STGMEDIUM) {
            // SAFETY: the holder passes valid pointers for the call.
            unsafe {
                if f.is_null() || m.is_null() || (*m).tymed != TYMED_ENHMF.0 as u32 {
                    return;
                }
                let h = (*m).u.hEnhMetaFile;
                let n = GetEnhMetaFileBits(h, None);
                let mut b = vec![0u8; n as usize];
                GetEnhMetaFileBits(h, Some(&mut b));
                self.0.borrow_mut().pictures.push(b)
            }
        }
        fn OnViewChange(&self, _: u32, _: i32) {
            self.0.borrow_mut().view_changes += 1
        }
        fn OnRename(&self, _: Option<&IMoniker>) {}
        fn OnSave(&self) {}
        fn OnClose(&self) {}
    }
    #[implement(IOleClientSite)]
    struct Site {
        seen: Rc<RefCell<Seen>>,
        object: IPersistStorage,
        stg: IStorage,
    }
    impl IOleClientSite_Impl for Site_Impl {
        fn SaveObject(&self) -> Result<()> {
            // SAFETY: COM calls on the test object.
            unsafe {
                self.object.Save(&self.stg, true)?;
                self.object.SaveCompleted(None)?;
            }
            self.seen.borrow_mut().saves += 1;
            Ok(())
        }
        fn GetMoniker(&self, _: &OLEGETMONIKER, _: &OLEWHICHMK) -> Result<IMoniker> {
            Err(E_NOTIMPL.into())
        }
        fn GetContainer(&self) -> Result<IOleContainer> {
            Err(E_NOINTERFACE.into())
        }
        fn ShowObject(&self) -> Result<()> {
            Ok(())
        }
        fn OnShowWindow(&self, _: BOOL) -> Result<()> {
            Ok(())
        }
        fn RequestNewObjectLayout(&self) -> Result<()> {
            Err(E_NOTIMPL.into())
        }
    }

    pub(crate) struct Embedded {
        pub(crate) obj: ComObject<Server>,
        pub(crate) window: Rc<RefCell<Window>>,
        pub(crate) seen: Rc<RefCell<Seen>>,
        pub(crate) stg: IStorage,
        pub(crate) ole: IOleObject,
        pub(crate) persist: IPersistStorage,
    }
    /// A drawing embedded in a document, loaded and opened by double-click.
    fn embedded(smiles: &str) -> Embedded {
        embedded_doc(&Doc::from_smiles(smiles).unwrap())
    }
    /// `embedded` for any drawing (verify-16: real drawings and biopolymers).
    pub(crate) fn embedded_doc(d: &Doc) -> Embedded {
        let (_lb, stg) = memory_storage().unwrap();
        write_storage(&stg, &d.to_cdx().unwrap()).unwrap();
        let window = Rc::new(RefCell::new(Window::default()));
        let obj = ComObject::new(Server::new(Box::new(Host(window.clone()))));
        let ole: IOleObject = obj.to_interface();
        let data: IDataObject = obj.to_interface();
        let persist: IPersistStorage = obj.to_interface();
        let seen = Rc::new(RefCell::new(Seen::default()));
        let site: IOleClientSite = Site { seen: seen.clone(), object: persist.clone(), stg: stg.clone() }.into();
        let sink: IAdviseSink = Sink(seen.clone()).into();
        let f = FORMATETC { cfFormat: CF_ENHMETAFILE, ptd: std::ptr::null_mut(), dwAspect: 1, lindex: -1, tymed: TYMED_ENHMF.0 as u32 };
        // SAFETY: COM calls on the test object.
        unsafe {
            persist.Load(&stg).unwrap();
            ole.SetClientSite(&site).unwrap();
            ole.SetHostNames(w!("Microsoft Word"), w!("Report.docx")).unwrap();
            ole.Advise(&sink).unwrap();
            data.DAdvise(&f, 0, &sink).unwrap();
            ole.DoVerb(OLEIVERB_PRIMARY.0, std::ptr::null(), None, 0, None, std::ptr::null()).unwrap();
        }
        Embedded { obj, window, seen, stg, ole, persist }
    }
    pub(crate) fn imp(e: &Embedded) -> &Server_Impl {
        // SAFETY: the object lives in `e.obj`.
        unsafe { <Server_Impl as IUnknownImpl>::from_inner_ref(e.obj.get()) }
    }
    pub(crate) fn picture_cdx(emf: &[u8]) -> Vec<u8> {
        match crate::emf::embed::extract(emf) {
            Some(crate::emf::embed::Embedded::Cdx(c)) => c,
            _ => panic!("the picture carries no drawing"),
        }
    }
    pub(crate) fn stored(e: &Embedded) -> Vec<u8> {
        read_storage(&e.stg).unwrap()
    }

    /// Word's Ctrl+S while the window has an unsent edit: the container
    /// saves the object itself, and the picture follows the saved data.
    #[test]
    fn e2_container_save_with_an_unsent_edit_refreshes_the_picture() {
        let _o = Ole::init();
        let e = embedded("CCO");
        assert!(e.seen.borrow().pictures.is_empty());
        e.window.borrow_mut().edits = Some(Doc::from_smiles("CC(C)O").unwrap());
        // SAFETY: COM calls on the test object.
        unsafe {
            assert_eq!(e.persist.IsDirty(), S_OK);
            e.persist.Save(&e.stg, true).unwrap();
            e.persist.SaveCompleted(None).unwrap();
        }
        let saved = stored(&e);
        assert_eq!(Content::from_bytes(&saved).unwrap().doc.atoms.len(), 4);
        {
            let seen = e.seen.borrow();
            assert_eq!(seen.pictures.len(), 1, "Save sent the new picture");
            assert_eq!(picture_cdx(&seen.pictures[0]), saved, "the picture shows the saved drawing");
            assert!(seen.view_changes >= 1, "the advise sinks heard of the view change");
            assert_eq!(seen.saves, 0, "the container saved on its own");
        }
        // A second save with nothing new sends nothing.
        // SAFETY: as above.
        unsafe {
            e.persist.Save(&e.stg, true).unwrap();
            e.persist.SaveCompleted(None).unwrap();
        }
        assert_eq!(e.seen.borrow().pictures.len(), 1);
        // Closing the window afterwards leaves the picture as saved.
        imp(&e).user_closed();
        let seen = e.seen.borrow();
        assert_eq!(picture_cdx(seen.pictures.last().unwrap()), stored(&e));
        drop(seen);
        assert!(e.window.borrow().ui.iter().any(|m| matches!(m, ToUi::Open { .. })));
    }

    /// Word closes the document (Save) while the window has an unsent edit:
    /// the stored drawing and the picture are both the edit.
    #[test]
    fn e2_container_close_with_an_unsent_edit_refreshes_the_picture() {
        let _o = Ole::init();
        let e = embedded("CCO");
        e.window.borrow_mut().edits = Some(Doc::from_smiles("CCCCO").unwrap());
        // SAFETY: COM call on the test object.
        unsafe { e.ole.Close(OLECLOSE_SAVEIFDIRTY).unwrap() };
        let saved = stored(&e);
        assert_eq!(Content::from_bytes(&saved).unwrap().doc.atoms.len(), 5);
        let seen = e.seen.borrow();
        assert!(!seen.pictures.is_empty());
        assert_eq!(picture_cdx(seen.pictures.last().unwrap()), saved);
        assert_eq!(seen.saves, 1);
    }

    /// The container saves first, the user closes the window later: the
    /// close does not leave the picture behind the saved data, and a save
    /// before any edit sends nothing.
    #[test]
    fn e2_save_then_close_never_leaves_a_stale_picture() {
        let _o = Ole::init();
        let e = embedded("c1ccccc1");
        // SAFETY: COM calls on the test object.
        unsafe {
            e.persist.Save(&e.stg, true).unwrap();
            e.persist.SaveCompleted(None).unwrap();
        }
        assert!(e.seen.borrow().pictures.is_empty(), "nothing changed, nothing sent");
        e.window.borrow_mut().edits = Some(Doc::from_smiles("c1ccncc1").unwrap());
        // SAFETY: as above.
        unsafe {
            e.persist.Save(&e.stg, true).unwrap();
            e.persist.SaveCompleted(None).unwrap();
        }
        e.window.borrow_mut().edits = Some(Doc::from_smiles("c1ccncc1Cl").unwrap());
        imp(&e).user_closed();
        let saved = stored(&e);
        assert_eq!(Content::from_bytes(&saved).unwrap().doc.atoms.len(), 7);
        let seen = e.seen.borrow();
        assert_eq!(picture_cdx(seen.pictures.last().unwrap()), saved);
    }

    /// Names the container sets after the drawing opened reach the window
    /// (E5).
    #[test]
    fn e5_late_host_names_reach_the_window() {
        let _o = Ole::init();
        let e = embedded("CCO");
        // SAFETY: COM calls on the test object.
        unsafe {
            e.ole.SetHostNames(w!("Microsoft Word"), w!("Report.docx")).unwrap();
            e.ole.SetHostNames(w!("Microsoft Word"), w!("Final report.docx")).unwrap();
        }
        let ui = &e.window.borrow().ui;
        let names: Vec<&ToUi> = ui.iter().filter(|m| matches!(m, ToUi::Names { .. })).collect();
        assert_eq!(names, [&ToUi::Names { app: "Microsoft Word".into(), object: "Final report.docx".into() }]);
        // SAFETY: COM call on the test object.
        let short = unsafe { e.ole.GetUserType(USERCLASSTYPE_SHORT).unwrap() };
        // SAFETY: the string came from CoTaskMemAlloc.
        unsafe {
            assert_eq!(short.to_string().unwrap(), "Bondpaper Drawing", "E3");
            windows::Win32::System::Com::CoTaskMemFree(Some(short.0 as *const _));
        }
    }
}
