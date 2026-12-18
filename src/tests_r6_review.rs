//! Round 6 adversarial review: installed-corpus counts, paste of CDX made
//! from real documents, save in place, mutation fuzz of the new readers,
//! and per-frame cost of the new objects. The ChemDraw corpus tests are
//! gated on the installed folder and copy nothing from it.
use crate::clipboard::{self, Decoded, Incoming};
use crate::model::Doc;
use std::panic::{catch_unwind, AssertUnwindSafe};
use std::path::{Path, PathBuf};
use std::time::{Duration, Instant};

fn chemdraw_dir() -> Option<PathBuf> {
    let base = std::env::var_os("ProgramData").map(PathBuf::from).unwrap_or_else(|| PathBuf::from("C:/ProgramData"));
    let d = base.join("RevvitySignalsSoftware/ChemDrawApplications/ChemDraw");
    d.is_dir().then_some(d)
}
fn walk(dir: &Path, exts: &[&str], out: &mut Vec<PathBuf>) {
    for e in std::fs::read_dir(dir).into_iter().flatten().flatten() {
        let p = e.path();
        if p.is_dir() {
            walk(&p, exts, out)
        } else if p.extension().is_some_and(|x| exts.iter().any(|e| x.eq_ignore_ascii_case(e))) {
            out.push(p)
        }
    }
    out.sort();
}
fn scratch(name: &str) -> PathBuf {
    let dir = std::env::temp_dir().join(format!("bondpaper-r6rev-{}", std::process::id()));
    std::fs::create_dir_all(&dir).unwrap();
    dir.join(name)
}
fn fixture(rel: &str) -> PathBuf {
    PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("tests/fixtures").join(rel)
}
fn counts(d: &Doc) -> Vec<usize> {
    vec![
        d.atoms.len(),
        d.bonds.len(),
        d.notes.len(),
        d.arrows.len(),
        d.figures.len(),
        d.schemes.len(),
        d.ring_fills.len(),
        d.atoms.iter().filter(|a| a.highlight.is_some()).count(),
        d.plates.len(),
        d.gels.len(),
        d.tables.len(),
    ]
}

struct Rng(u64);
impl Rng {
    fn next(&mut self) -> u64 {
        self.0 ^= self.0 << 13;
        self.0 ^= self.0 >> 7;
        self.0 ^= self.0 << 17;
        self.0
    }
    fn below(&mut self, n: usize) -> usize {
        (self.next() % n.max(1) as u64) as usize
    }
}

/// Byte-level mutations of a text or binary document.
fn mutate(r: &mut Rng, src: &[u8]) -> Vec<u8> {
    let mut v = src.to_vec();
    if v.is_empty() {
        return v;
    }
    for _ in 0..1 + r.below(4) {
        let n = v.len().max(1);
        match r.below(8) {
            0 => v.truncate(r.below(n)),
            1 => {
                let i = r.below(n);
                if i < v.len() {
                    v[i] = r.next() as u8
                }
            }
            2 => {
                let (a, b) = (r.below(n), r.below(n));
                let (a, b) = (a.min(b), a.max(b).min(a.min(b) + 400));
                v.drain(a..b.min(v.len()));
            }
            3 => {
                // Duplicate a slice (repeated elements, nested tags).
                let (a, len) = (r.below(n), 1 + r.below(300));
                let b = (a + len).min(v.len());
                let s = v[a.min(v.len())..b].to_vec();
                let at = r.below(v.len().max(1));
                v.splice(at..at, s);
            }
            4 => {
                // Numbers become extreme or not numbers.
                let words: &[&[u8]] = &[b"1e308", b"-1e308", b"NaN", b"inf", b"-0", b"99999999999", b"", b"\"", b"<", b"&amp;"];
                let i = r.below(n).min(v.len());
                let w = words[r.below(words.len())];
                v.splice(i..i, w.iter().copied());
            }
            5 => {
                // A digit run is replaced (ids, coordinates, counts).
                let i = r.below(n);
                if let Some(k) = v[i.min(v.len())..].iter().position(|c| c.is_ascii_digit()) {
                    let j = i + k;
                    let big: &[u8] = [b"0".as_slice(), b"4294967295", b"18446744073709551615", b"-7"][r.below(4)];
                    v.splice(j..j + 1, big.iter().copied());
                }
            }
            6 => {
                // Swap an attribute value for another one from elsewhere.
                let (a, b) = (r.below(n), r.below(n));
                if a < v.len() && b < v.len() {
                    v.swap(a, b)
                }
            }
            _ => v.truncate(v.len().saturating_sub(1 + r.below(64))),
        }
    }
    v
}

fn guard(what: &str, f: impl FnOnce()) -> Option<String> {
    catch_unwind(AssertUnwindSafe(f)).err().map(|e| {
        let msg = e.downcast_ref::<String>().cloned().or_else(|| e.downcast_ref::<&str>().map(|s| s.to_string())).unwrap_or_default();
        format!("{what}: {msg}")
    })
}

/// Everything a malformed document can reach on open, paste and save.
fn exercise_cdxml(text: &str) {
    if let Ok(d) = Doc::parse(text, "cdxml") {
        let _ = d.marks(true);
        let _ = d.svg(false);
        let _ = d.cdxml();
        let _ = d.to_cdx();
        let _ = crate::savefmt::losses(&d, "cdxml");
        let _ = crate::savefmt::losses(&d, "cdx");
        let mut e = crate::editor::Editor::default();
        e.change(d);
        crate::tests_review::assert_consistent(&e, "mutated cdxml");
    }
    let _ = crate::savefmt::unread_cdxml(text);
    let _ = crate::nickname_import::read_nickname(text);
    let _ = crate::migrate::templates_report("x", text.as_bytes());
    let _ = crate::migrate::style_sheet("x", text.as_bytes());
    if let Ok(cdx) = crate::cdx::from_cdxml(text) {
        let _ = clipboard::decode(&Incoming::Cdx(cdx));
    }
    let _ = clipboard::decode_text(text);
}
fn exercise_cdx(bytes: &[u8]) {
    let _ = crate::cdx::unknown_objects(bytes);
    let _ = crate::cdx::to_cdxml(bytes);
    if let Ok(Decoded::Drawing(d)) = clipboard::decode(&Incoming::Cdx(bytes.to_vec())) {
        let _ = d.marks(true);
        let _ = d.cdxml();
    }
    let _ = crate::migrate::templates_report("x", bytes);
    let _ = crate::migrate::style_sheet("x", bytes);
}
fn exercise_jcamp(text: &str) {
    let _ = crate::jcamp::parse(text);
    if let Ok(d) = Doc::parse(text, "jdx") {
        let _ = d.marks(true);
        let _ = crate::spectrum::summary(&d);
        let x = d.cdxml();
        if let Ok(b) = Doc::parse(&x, "cdxml") {
            let _ = b.marks(true);
        }
        if let Ok(c) = d.to_cdx() {
            let _ = Doc::from_cdx(&c);
        }
        for f in &d.figures {
            if let Some(s) = &f.spectrum {
                let _ = crate::spectrum::to_jcamp(s);
                let _ = s.detect();
            }
        }
    }
}
fn exercise_cif(text: &str) {
    if let Ok(d) = Doc::parse(text, "cif") {
        let _ = d.marks(true);
        let _ = d.cdxml();
    }
}

const CIF: &str = "data_test\n_cell_length_a 7.0\n_cell_length_b 8.0\n_cell_length_c 9.0\n\
_cell_angle_alpha 90\n_cell_angle_beta 100\n_cell_angle_gamma 90\n\
_symmetry_space_group_name_H-M 'P 21/c'\nloop_\n_symmetry_equiv_pos_as_xyz\n'x, y, z'\n'-x, y+1/2, -z+1/2'\n\
loop_\n_atom_site_label\n_atom_site_type_symbol\n_atom_site_fract_x\n_atom_site_fract_y\n_atom_site_fract_z\n\
C1 C 0.100 0.200 0.300\nC2 C 0.250(3) 0.210 0.310\nO1 O 0.320 0.330 0.300\nN1 N 0.050 0.120 0.280\n";

fn fuzz_rounds() -> usize {
    std::env::var("FUZZ").ok().and_then(|s| s.parse().ok()).unwrap_or(40)
}

#[test]
fn mutated_fixtures_never_panic() {
    let mut panics = vec![];
    let mut r = Rng(0x9e37_79b9_7f4a_7c15);
    let rounds = fuzz_rounds();
    let mut cdxml: Vec<(String, Vec<u8>)> = vec![];
    for dir in ["chemdraw"] {
        let mut v = vec![];
        walk(&fixture(dir), &["cdxml"], &mut v);
        for p in v {
            cdxml.push((p.display().to_string(), std::fs::read(&p).unwrap()));
        }
    }
    for (name, src) in &cdxml {
        let text = String::from_utf8_lossy(src).into_owned();
        let cdx = crate::cdx::from_cdxml(&text).unwrap_or_default();
        for k in 0..rounds {
            let m = mutate(&mut r, src);
            let t = String::from_utf8_lossy(&m).into_owned();
            if let Some(p) = guard(&format!("{name} cdxml #{k}"), || exercise_cdxml(&t)) {
                std::fs::write(scratch(&format!("panic-{k}.cdxml")), &m).unwrap();
                panics.push(p)
            }
            if !cdx.is_empty() {
                let m = mutate(&mut r, &cdx);
                if let Some(p) = guard(&format!("{name} cdx #{k}"), || exercise_cdx(&m)) {
                    std::fs::write(scratch(&format!("panic-{k}.cdx")), &m).unwrap();
                    panics.push(p)
                }
            }
        }
    }
    let mut jdx = vec![];
    walk(&fixture("spectra"), &["jdx", "dx"], &mut jdx);
    for p in &jdx {
        let src = std::fs::read(p).unwrap();
        for k in 0..rounds * 3 {
            let m = mutate(&mut r, &src);
            let t = String::from_utf8_lossy(&m).into_owned();
            if let Some(e) = guard(&format!("{} #{k}", p.display()), || exercise_jcamp(&t)) {
                std::fs::write(scratch(&format!("panic-{k}.jdx")), &m).unwrap();
                panics.push(e)
            }
        }
    }
    for k in 0..rounds * 5 {
        let m = mutate(&mut r, CIF.as_bytes());
        let t = String::from_utf8_lossy(&m).into_owned();
        if let Some(e) = guard(&format!("cif #{k}"), || exercise_cif(&t)) {
            std::fs::write(scratch(&format!("panic-{k}.cif")), &m).unwrap();
            panics.push(e)
        }
    }
    assert!(panics.is_empty(), "{} panics:\n{}", panics.len(), panics.join("\n"));
}

/// Gated: the same mutations over the installed documents (a sample of
/// them unless FUZZ is set).
#[test]
fn mutated_installed_documents_never_panic() {
    let Some(dir) = chemdraw_dir() else { return };
    let mut files = vec![];
    walk(&dir.join("Samples"), &["cdxml"], &mut files);
    walk(&dir.join("ChemDraw Items"), &["cds", "ctp", "cts"], &mut files);
    let mut r = Rng(0x2545_f491_4f6c_dd1d);
    let rounds = (fuzz_rounds() / 8).max(3);
    let mut panics = vec![];
    for p in &files {
        let src = std::fs::read(p).unwrap();
        let binary = src.starts_with(b"VjCD");
        for k in 0..rounds {
            let m = mutate(&mut r, &src);
            let res = if binary {
                guard(&format!("{} #{k}", p.display()), || exercise_cdx(&m))
            } else {
                let t = String::from_utf8_lossy(&m).into_owned();
                guard(&format!("{} #{k}", p.display()), || exercise_cdxml(&t))
            };
            if let Some(e) = res {
                std::fs::write(scratch(&format!("panic-installed-{k}.bin")), &m).unwrap();
                panics.push(e)
            }
        }
    }
    assert!(panics.is_empty(), "{} panics:\n{}", panics.len(), panics.join("\n"));
}

/// Gated: exact counts over the installed folder, paste of the CDX made
/// from each Sample, and Save in place of each Sample.
#[test]
fn installed_corpus_report() {
    let Some(dir) = chemdraw_dir() else { return };
    let mut cdxml = vec![];
    walk(&dir, &["cdxml"], &mut cdxml);
    let (mut ok, mut failed, mut slow) = (0, vec![], (Duration::ZERO, String::new()));
    let mut with_unread = 0;
    for p in &cdxml {
        let text = std::fs::read_to_string(p).unwrap();
        let t = Instant::now();
        match Doc::parse(&text, "cdxml") {
            Ok(_) => ok += 1,
            Err(e) => failed.push(format!("{}: {e}", p.display())),
        }
        let dt = t.elapsed();
        if dt > slow.0 {
            slow = (dt, p.file_name().unwrap().to_string_lossy().into_owned())
        }
        if crate::savefmt::unread_cdxml(&text).is_some() {
            with_unread += 1
        }
    }
    eprintln!("CDXML: {} files, {ok} open, {} fail, {with_unread} with objects not read; slowest {:?} {}", cdxml.len(), failed.len(), slow.0, slow.1);
    for f in &failed {
        eprintln!("  FAIL {f}")
    }
    // Template and style documents.
    let mut items = vec![];
    walk(&dir, &["ctp", "cts", "cds", "ctr"], &mut items);
    let mut report = std::collections::BTreeMap::<String, (usize, usize, usize)>::new();
    for p in &items {
        let ext = p.extension().unwrap().to_string_lossy().to_lowercase();
        let bytes = std::fs::read(p).unwrap();
        let res = match ext.as_str() {
            "cds" => crate::migrate::style_sheet("x", &bytes).map(|_| 0),
            "ctr" => crate::migrate::cdxml_text(&bytes).map(|_| 0),
            _ => crate::migrate::templates_report("x", &bytes).map(|(l, skipped)| {
                assert!(!l.is_empty(), "{}", p.display());
                skipped
            }),
        };
        let e = report.entry(ext.clone()).or_default();
        match res {
            Ok(s) => {
                e.0 += 1;
                e.2 += s
            }
            Err(err) => {
                e.1 += 1;
                if ext != "ctr" {
                    eprintln!("  FAIL {}: {err}", p.display())
                }
            }
        }
    }
    for (ext, (o, f, s)) in &report {
        eprintln!("{ext}: {o} read, {f} refused, {s} objects/pages skipped");
    }
    assert!(failed.is_empty());

    // Paste: ChemDraw puts CDX on the clipboard; Bondpaper's CDX converter
    // stands in for it on each Sample.
    let mut samples = vec![];
    walk(&dir.join("Samples"), &["cdxml"], &mut samples);
    let mut paste_diff = vec![];
    let mut save_diff = vec![];
    for p in &samples {
        let name = p.file_name().unwrap().to_string_lossy().into_owned();
        let text = std::fs::read_to_string(p).unwrap();
        let d = Doc::parse(&text, "cdxml").unwrap();
        match crate::cdx::from_cdxml(&text).map_err(|e| e.to_string()).and_then(|c| clipboard::decode(&Incoming::Cdx(c)).map_err(|e| e.to_string())) {
            Ok(Decoded::Drawing(pasted)) => {
                if counts(&pasted) != counts(&d) {
                    paste_diff.push(format!("{name}: file {:?} paste {:?}", counts(&d), counts(&pasted)))
                }
            }
            Ok(_) => paste_diff.push(format!("{name}: not a drawing")),
            Err(e) => paste_diff.push(format!("{name}: {e}")),
        }
        // Save in place through the editor, answering "keep the format".
        let copy = scratch(&name);
        std::fs::write(&copy, &text).unwrap();
        let mut e = crate::editor::Editor::default();
        e.load(copy.clone()).unwrap();
        let before = counts(&e.doc);
        if !e.save_native(false, None) {
            assert!(e.save_flow.question.is_some(), "{name}: {}", e.status);
            e.answer_save_question(Some(true));
        }
        let back = Doc::parse(&std::fs::read_to_string(&copy).unwrap(), "cdxml").unwrap();
        if counts(&back) != before {
            save_diff.push(format!("{name}: read {before:?} saved {:?}", counts(&back)))
        }
        // A second open of the saved file reports nothing unread.
        if let Some(u) = crate::savefmt::unread_in(&copy) {
            save_diff.push(format!("{name}: saved file has unread objects: {u}"))
        }
    }
    eprintln!("paste differences: {paste_diff:#?}");
    eprintln!("save differences: {save_diff:#?}");
    assert!(paste_diff.is_empty() && save_diff.is_empty());
}

/// A calibration frame: a fixed egui frame of plain painter work (lines,
/// circles and text in a page-sized grid, tessellated like a drawing),
/// independent of any Bondpaper object. Its time says how fast this
/// machine draws a frame at the moment; under a full parallel test run the
/// same frame takes about twice as long.
fn calibration_work() -> Duration {
    use eframe::egui::*;
    thread_local! {
        static CTX: Context = Context::default();
    }
    CTX.with(|ctx| {
        let run = || {
            let input = RawInput {
                screen_rect: Some(Rect::from_min_size(Pos2::ZERO, vec2(1200., 800.))),
                ..Default::default()
            };
            let out = ctx.run(input, |ctx| {
                CentralPanel::default().frame(Frame::NONE).show(ctx, |ui| {
                    let p = ui.painter();
                    for k in 0..1600 {
                        let (x, y) = ((k % 40) as f32 * 30. + 10., (k / 40) as f32 * 20. + 10.);
                        p.line_segment([pos2(x, y), pos2(x + 22., y + 9.)], Stroke::new(1.2, Color32::BLACK));
                        p.circle_stroke(pos2(x + 5., y + 5.), 4., Stroke::new(0.8, Color32::DARK_BLUE));
                        if k % 4 == 0 {
                            p.text(pos2(x, y), Align2::LEFT_TOP, format!("C{k}H"), FontId::proportional(11.), Color32::BLACK);
                        }
                    }
                });
            });
            std::hint::black_box(ctx.tessellate(out.shapes, 1.));
        };
        // The first frame lays out the font atlas.
        if ctx.cumulative_pass_nr() == 0 {
            run();
        }
        let t = Instant::now();
        run();
        t.elapsed()
    })
}

/// Time of [`calibration_work`] on the reference machine with nothing
/// else running (release build, the test run alone; R14-0: 2.4-3.5 ms
/// seen, with a split frame 6.5-9 times as long and the marks about twice).
const CALIBRATION_NOMINAL: Duration = Duration::from_micros(3000);

fn median(mut v: Vec<Duration>) -> Duration {
    v.sort_unstable();
    v[v.len() / 2]
}

/// Times `work` `runs` times, each between two calibration frames, and
/// returns the median of the times scaled to an unloaded reference
/// machine: each run is divided by how much slower the calibration frames
/// around it ran than [`CALIBRATION_NOMINAL`] (never by less than 1, so a
/// faster machine is held to the nominal budget). Also returns the median
/// load factor, for the report.
fn normalized(runs: usize, mut work: impl FnMut()) -> (Duration, Duration, f64) {
    let (mut raw, mut scaled, mut loads) = (vec![], vec![], vec![]);
    let mut before = calibration_work();
    for _ in 0..runs {
        let t = Instant::now();
        work();
        let took = t.elapsed();
        let after = calibration_work();
        let load = ((before + after).as_secs_f64() / 2. / CALIBRATION_NOMINAL.as_secs_f64()).max(1.);
        raw.push(took);
        scaled.push(took.div_f64(load));
        loads.push(load);
        before = after;
    }
    loads.sort_by(f64::total_cmp);
    (median(raw), median(scaled), loads[loads.len() / 2])
}

/// Per-frame cost of the new objects: marks of a drawing full of bio
/// shapes, a plasmid map and spectra, and a two-view frame.
///
/// Robust under a full parallel test run (R14-0: one run measured a 74.6 ms
/// split frame that takes ~22 ms alone): each frame is timed between two
/// calibration frames of fixed painter work, scaled by how much slower
/// those ran than on the reference machine alone, and the median of the
/// scaled times must meet the budget (16 ms for the marks, 50 ms for a
/// split frame, unchanged). An idle machine is held to the plain budget;
/// a frame that got slower by itself still fails.
#[test]
fn per_frame_cost_of_new_objects() {
    use eframe::egui::*;
    let mut d = Doc::parse(&std::fs::read_to_string(fixture("chemdraw/biodraw_cell.cdxml")).unwrap(), "cdxml").unwrap();
    let plasmid = Doc::parse(&std::fs::read_to_string(fixture("chemdraw/plasmid_map.cdxml")).unwrap(), "cdxml").unwrap();
    d.figures.extend(plasmid.figures.iter().cloned());
    for name in ["ethyl_acetate_1h.jdx", "acetone_ir.jdx", "uvvis_sqz.jdx"] {
        let s = crate::shell::read_doc(&fixture(&format!("spectra/{name}"))).unwrap();
        d.figures.extend(s.figures.iter().cloned());
    }
    let n = d.figures.len();
    // Replicate to a page full of objects.
    let base = d.figures.clone();
    for k in 1..8 {
        for f in &base {
            let mut f = f.clone();
            f.center += vec2(0., 400. * k as f32);
            d.figures.push(f)
        }
    }
    const RUNS: usize = 15;
    let _ = d.marks(true);
    let (raw, per, load) = normalized(RUNS, || {
        let _ = d.marks(true);
    });
    eprintln!("marks of {} figures ({n} kinds): {raw:?} per frame, {per:?} unloaded (medians of {RUNS}, load {load:.2})", d.figures.len());
    assert!(per < Duration::from_millis(16), "{per:?} unloaded ({raw:?} at load {load:.2})");

    let ctx = Context::default();
    let mut e = crate::editor::Editor::default();
    e.change(d);
    crate::splitter::toggle(&mut e);
    let frame = |e: &mut crate::editor::Editor| {
        let input = RawInput {
            screen_rect: Some(Rect::from_min_size(Pos2::ZERO, vec2(1200., 800.))),
            events: vec![Event::PointerMoved(pos2(600., 600.))],
            ..Default::default()
        };
        ctx.run(input, |ctx| {
            CentralPanel::default().frame(Frame::NONE).show(ctx, |ui| crate::splitter::show(e, ui));
        })
    };
    for _ in 0..3 {
        frame(&mut e);
    }
    let (raw, split, load) = normalized(RUNS, || {
        frame(&mut e);
    });
    crate::splitter::toggle(&mut e);
    let (single, _, _) = normalized(5, || {
        frame(&mut e);
    });
    eprintln!("frame: one view {single:?}, two views {raw:?}, {split:?} unloaded (medians, load {load:.2})");
    assert!(split < Duration::from_millis(50), "{split:?} unloaded ({raw:?} at load {load:.2})");
}

/// A read reaction step whose arrow is moved or deleted is not content a
/// save loses: no "keep the format?" question, no .bond fallback for a new
/// document, and deleting an earlier arrow keeps the step on its arrow.
#[test]
fn edited_reaction_arrow_does_not_count_as_lost_steps() {
    use crate::commands::Cmd;
    use eframe::egui::{vec2, Context};
    const SCHEME: &str = include_str!("../tests/fixtures/chemdraw/reaction_scheme.cdxml");
    let ctx = Context::default();
    let d = Doc::parse(SCHEME, "cdxml").unwrap();
    assert_eq!((d.arrows.len(), d.schemes.len()), (1, 1));
    // Moved arrow: the stored step no longer applies.
    let mut m = d.clone();
    m.arrows[0].0 += vec2(5., 0.);
    m.arrows[0].1 += vec2(5., 0.);
    assert_eq!(crate::savefmt::losses(&m, "cdxml").unwrap(), None);
    assert_eq!(crate::savefmt::new_document_format(&m).0, "cdxml");
    // Deleted arrow (and Clear All): the step goes with it.
    let mut e = crate::editor::Editor::default();
    e.change(d.clone());
    e.selection.arrows = vec![0];
    e.exec(Cmd::Clear, &ctx);
    assert!(e.doc.schemes.is_empty());
    assert_eq!(crate::savefmt::losses(&e.doc, "cdxml").unwrap(), None);
    e.exec(Cmd::Undo, &ctx);
    assert_eq!(e.doc.schemes.len(), 1);
    crate::tests_review::assert_consistent(&e, "undo");
    // An arrow before the step's arrow is deleted: the step follows its
    // arrow to the new index and is still written.
    let mut two = d.clone();
    let mut extra = two.arrows[0].clone();
    extra.0 += vec2(0., 300.);
    extra.1 += vec2(0., 300.);
    two.arrows.insert(0, extra);
    two.schemes[0].arrow = 1;
    let mut e = crate::editor::Editor::default();
    e.change(two);
    e.selection.arrows = vec![0];
    e.exec(Cmd::Clear, &ctx);
    assert_eq!(e.doc.arrows.len(), 1);
    assert_eq!(e.doc.schemes.len(), 1);
    assert_eq!(e.doc.schemes[0].arrow, 0);
    assert!(crate::cdxml_compat::stored_step(&e.doc, 0).is_some());
    assert_eq!(crate::savefmt::losses(&e.doc, "cdxml").unwrap(), None);
    assert_eq!(Doc::parse(&e.doc.cdxml(), "cdxml").unwrap().schemes.len(), 1);
}

/// Filling a closed outline is no longer quadratic in its points: the
/// sweep gives the same trapezoids as testing every edge against every
/// band, and a 2500-point outline (a ChemDraw BioDraw curve) fills fast.
#[test]
fn outline_fill_is_a_sweep() {
    use eframe::egui::{pos2, Color32, Pos2};
    fn reference(points: &[Pos2]) -> Vec<[f32; 3]> {
        let mut ys: Vec<_> = points.iter().map(|p| p.y).collect();
        ys.sort_unstable_by(f32::total_cmp);
        ys.dedup();
        let mut out = vec![];
        for pair in ys.windows(2) {
            let (top, bottom) = (pair[0], pair[1]);
            let mut edges = vec![];
            for w in points.windows(2) {
                let (a, b) = if w[0].y < w[1].y { (w[0], w[1]) } else { (w[1], w[0]) };
                if a.y <= top && b.y >= bottom {
                    let x = |y| a.x + (b.x - a.x) * ((y - a.y) / (b.y - a.y));
                    edges.push((x(top), x(bottom)));
                }
            }
            edges.sort_unstable_by(|a, b| (a.0 + a.1).total_cmp(&(b.0 + b.1)));
            for e in edges.chunks_exact(2) {
                out.push([top, e[0].0 + e[0].1, e[1].0 + e[1].1]);
            }
        }
        out
    }
    fn mine(points: &[Pos2]) -> Vec<[f32; 3]> {
        let m = crate::figures::fill_mesh(points, Color32::BLACK);
        m.vertices.chunks_exact(4).map(|v| [v[0].pos.y, v[0].pos.x + v[3].pos.x, v[1].pos.x + v[2].pos.x]).collect()
    }
    let mut r = Rng(12345);
    for n in [3usize, 4, 7, 20, 60] {
        for _ in 0..40 {
            // Random (often self-intersecting) closed polygons with shared heights.
            let mut pts: Vec<Pos2> = (0..n).map(|_| pos2(r.below(50) as f32, r.below(12) as f32 * 2.5)).collect();
            pts.push(pts[0]);
            let (mut a, mut b) = (reference(&pts), mine(&pts));
            let key = |v: &[f32; 3]| (v[0].to_bits(), v[1].to_bits(), v[2].to_bits());
            a.sort_by_key(key);
            b.sort_by_key(key);
            assert_eq!(a, b, "{pts:?}");
        }
    }
    let wavy: Vec<Pos2> = (0..=2500)
        .map(|k| {
            let t = std::f32::consts::TAU * k as f32 / 2500.;
            let r = 100. + 8. * (t * 37.).sin();
            pos2(r * t.cos(), r * t.sin())
        })
        .collect();
    let t = Instant::now();
    for _ in 0..20 {
        let _ = crate::figures::fill_mesh(&wavy, Color32::BLACK);
    }
    let per = t.elapsed() / 20;
    assert!(per < Duration::from_millis(2), "{per:?}");
}

/// Short curve segments are drawn with fewer points (a ChemDraw outline of
/// a hundred small segments), long ones still with 24.
#[test]
fn short_curve_segments_sample_fewer_points() {
    use eframe::egui::vec2;
    let small: Vec<V> = (0..=300).map(|k| vec2(k as f32, (k % 3) as f32)).collect();
    let pts = crate::curves::sample(&small, true);
    assert!(pts.len() < 101 * 8, "{}", pts.len());
    let big = [vec2(0., 0.), vec2(30., 40.), vec2(60., 40.), vec2(90., 0.)];
    assert_eq!(crate::curves::sample(&big, false).len(), 25);
}
type V = eframe::egui::Vec2;

/// ChemDraw stores a CDXPoint3D as x, y, z (every arrow and 3D atom
/// position in the installed .ctp files says so); Bondpaper read and wrote
/// z, y, x, so arrows pasted from ChemDraw collapsed and atom depths took
/// the x coordinate. CDX from Bondpaper before round 6 (22-byte header)
/// still reads.
#[test]
fn cdx_3d_points_are_x_y_z() {
    let text = r#"<CDXML BondLength="30"><page id="1"><fragment id="2"><n id="3" p="40 70" xyz="40 70 0"/><n id="4" p="66 85" xyz="66 85 0"/><b id="9" B="3" E="4"/></fragment><arrow id="5" BoundingBox="100 50 200 60" ArrowheadHead="Full" ArrowheadType="Solid" HeadSize="1000" Head3D="200 55 0" Tail3D="100 55 0"/></page></CDXML>"#;
    let from_xml = Doc::parse(text, "cdxml").unwrap();
    let bytes = crate::cdx::from_cdxml(text).unwrap();
    // Every Head3D/Tail3D/xyz property: x first, as ChemDraw writes it.
    let props = |b: &[u8]| -> Vec<(usize, [i32; 3])> {
        let mut v = vec![];
        for i in 0..b.len().saturating_sub(16) {
            let tag = u16::from_le_bytes([b[i], b[i + 1]]);
            if matches!(tag, 0x0201 | 0x0207 | 0x0208) && b[i + 2..i + 4] == [12, 0] {
                let int = |k: usize| i32::from_le_bytes(b[i + 4 + 4 * k..i + 8 + 4 * k].try_into().unwrap());
                v.push((i, [int(0), int(1), int(2)]))
            }
        }
        v
    };
    let found = props(&bytes);
    assert_eq!(found.len(), 4, "{found:?}");
    for (_, p) in &found {
        assert!(p[0] > 0 && p[2] == 0, "{p:?}");
    }
    let read = Doc::from_cdx(&bytes).unwrap();
    assert_eq!(read.arrows.len(), 1);
    assert!((read.arrows[0].1 - from_xml.arrows[0].1).length() < 0.01, "{:?}", read.arrows[0]);
    assert!((read.arrows[0].0 - from_xml.arrows[0].0).length() < 0.01);
    assert!(read.atoms.iter().all(|a| a.z == 0.), "{:?}", read.atoms.iter().map(|a| a.z).collect::<Vec<_>>());
    // The pasted ChemDraw reaction keeps its arrow.
    let Ok(Decoded::Drawing(pasted)) = clipboard::decode(&Incoming::Cdx(bytes.clone())) else { panic!() };
    assert!((pasted.arrows[0].1 - from_xml.arrows[0].1).length() < 0.01);
    // ChemDraw template files put the document object at byte 22 too.
    let mut short = bytes[..22].to_vec();
    short.extend_from_slice(&bytes[28..]);
    let read = Doc::from_cdx(&short).unwrap();
    assert!((read.arrows[0].1 - from_xml.arrows[0].1).length() < 0.01, "{:?}", read.arrows[0]);
    // Old Bondpaper CDX: no mark, 3D points z, y, x, old arrowhead numbers.
    let old = old_bondpaper(&short);
    let legacy = Doc::from_cdx(&old).unwrap();
    assert!((legacy.arrows[0].1 - from_xml.arrows[0].1).length() < 0.01, "{:?}", legacy.arrows[0]);
    assert!(legacy.atoms.iter().all(|a| a.z == 0.));
}

/// Gated: in every installed CDX template and style document, decoded 3D
/// atom positions agree with the 2D ones and arrow heads lie in their
/// bounding boxes (the CDXPoint3D order).
#[test]
fn installed_cdx_3d_points_agree_with_2d() {
    let Some(dir) = chemdraw_dir() else { return };
    let mut files = vec![];
    walk(&dir, &["ctp", "cds"], &mut files);
    let nums = |s: &str| s.split_whitespace().filter_map(|v| v.parse::<f32>().ok()).collect::<Vec<_>>();
    let (mut good, mut bad) = (0, vec![]);
    for f in &files {
        let Ok(x) = crate::migrate::cdxml_text(&std::fs::read(f).unwrap()) else { continue };
        let doc = roxmltree::Document::parse_with_options(&x, roxmltree::ParsingOptions { allow_dtd: true, nodes_limit: 4_000_000 }).unwrap();
        for n in doc.descendants() {
            if let (Some(p), Some(q)) = (n.attribute("p"), n.attribute("xyz")) {
                let (p, q) = (nums(p), nums(q));
                if (p[0] - q[0]).abs() < 0.1 && (p[1] - q[1]).abs() < 0.1 {
                    good += 1
                } else {
                    bad.push(format!("{} node {:?}", f.display(), n.attribute("id")))
                }
            }
            if let (true, Some(b), Some(h)) = (n.has_tag_name("arrow"), n.attribute("BoundingBox"), n.attribute("Head3D")) {
                let (b, h) = (nums(b), nums(h));
                // A few arcs carry a box of zero width (as stored).
                if b[0] == b[2] || b[1] == b[3] {
                    continue;
                }
                let inside = h[0] >= b[0].min(b[2]) - 1. && h[0] <= b[0].max(b[2]) + 1. && h[1] >= b[1].min(b[3]) - 1. && h[1] <= b[1].max(b[3]) + 1.;
                if inside {
                    good += 1
                } else {
                    bad.push(format!("{} arrow {:?}", f.display(), n.attribute("id")))
                }
            }
        }
    }
    eprintln!("3D points agreeing with 2D: {good}, not: {}", bad.len());
    assert!(good > 1000 && bad.is_empty(), "{:#?}", &bad[..bad.len().min(10)]);
}

/// Arrowheads use ChemDraw's CDX property numbers: 0x0a2f type, 0x0a30
/// centre size, 0x0a31 width, 0x0a35/0x0a36 head and tail, 0x0a37 fill.
/// A ChemDraw-numbered arrow reads with its head; Bondpaper's own CDX from
/// before round 6 (old numbers, no mark) still reads the same arrow.
#[test]
fn cdx_arrowheads_use_chemdraw_numbers() {
    let text = r#"<CDXML BondLength="30"><page id="1"><arrow id="5" BoundingBox="100 50 200 60" FillType="None" ArrowheadHead="HalfLeft" ArrowheadTail="Full" ArrowheadType="Hollow" HeadSize="1000" ArrowheadCenterSize="875" ArrowheadWidth="250" Head3D="200 55 0" Tail3D="100 55 0"/></page></CDXML>"#;
    let bytes = crate::cdx::from_cdxml(text).unwrap();
    let value = |b: &[u8], tag: u16| -> Option<u16> {
        (0..b.len().saturating_sub(6)).find_map(|i| {
            (u16::from_le_bytes([b[i], b[i + 1]]) == tag && b[i + 2..i + 4] == [2, 0]).then(|| u16::from_le_bytes([b[i + 4], b[i + 5]]))
        })
    };
    assert_eq!(value(&bytes, 0x0a2f), Some(2), "type Hollow");
    assert_eq!(value(&bytes, 0x0a30), Some(875), "centre size");
    assert_eq!(value(&bytes, 0x0a31), Some(250), "width");
    assert_eq!(value(&bytes, 0x0a35), Some(3), "head HalfLeft");
    assert_eq!(value(&bytes, 0x0a36), Some(2), "tail Full");
    assert_eq!(value(&bytes, 0x0a37), Some(1), "fill None");
    let x = crate::cdx::to_cdxml(&bytes).unwrap();
    for a in [r#"ArrowheadHead="HalfLeft""#, r#"ArrowheadTail="Full""#, r#"ArrowheadType="Hollow""#, r#"FillType="None""#, r#"ArrowheadCenterSize="875""#] {
        assert!(x.contains(a), "{a} in {x}");
    }
    let d = Doc::from_cdx(&bytes).unwrap();
    let from_xml = Doc::parse(text, "cdxml").unwrap();
    assert_eq!(d.arrows, from_xml.arrows);
    // The same arrow as an older Bondpaper wrote it.
    let old = old_bondpaper(&bytes);
    let legacy = Doc::from_cdx(&old).unwrap();
    assert_eq!(legacy.arrows.len(), 1);
    assert_eq!(legacy.arrows[0].2, from_xml.arrows[0].2, "{:?}", legacy.arrows[0]);
    assert_eq!(legacy.arrows[0].5.half, from_xml.arrows[0].5.half);
}

/// `bytes` (CDX from this Bondpaper) as Bondpaper wrote it before round 6:
/// no mark, 3D points z, y, x, arrowhead head/tail/type at 0x0a2f/0x0a30/
/// 0x0a37 and no centre size, width or fill.
fn old_bondpaper(bytes: &[u8]) -> Vec<u8> {
    let mark = b"#bondpaper-cdx\x002";
    let mut b = bytes.to_vec();
    let at = b.windows(mark.len()).position(|w| w == mark).expect("mark") - 4;
    b.drain(at..at + 4 + mark.len());
    // Walk the records (the test documents have short properties only).
    let start = if b.get(22..24) == Some(&[0, 0x80][..]) { 22 } else { 28 };
    let mut out = b[..start].to_vec();
    let mut i = start;
    while i + 2 <= b.len() {
        let t = u16::from_le_bytes([b[i], b[i + 1]]);
        if t == 0 {
            out.extend_from_slice(&b[i..i + 2]);
            i += 2;
            continue;
        }
        if t & 0x8000 != 0 {
            out.extend_from_slice(&b[i..i + 6]);
            i += 6;
            continue;
        }
        let len = u16::from_le_bytes([b[i + 2], b[i + 3]]) as usize;
        let mut v = b[i + 4..i + 4 + len].to_vec();
        i += 4 + len;
        let tag = match t {
            0x0a2f => 0x0a37,
            0x0a35 => 0x0a2f,
            0x0a36 => 0x0a30,
            0x0a30 | 0x0a31 | 0x0a37 => continue,
            0x0201 | 0x0207 | 0x0208 | 0x020d | 0x020e | 0x020f if len == 12 => {
                let (x, z) = (v[..4].to_vec(), v[8..].to_vec());
                v[..4].copy_from_slice(&z);
                v[8..].copy_from_slice(&x);
                t
            }
            t => t,
        };
        out.extend_from_slice(&tag.to_le_bytes());
        out.extend_from_slice(&(len as u16).to_le_bytes());
        out.extend_from_slice(&v);
    }
    out
}
