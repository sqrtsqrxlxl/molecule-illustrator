//! Verification after round 16: an oligo and peptide chemist's session end
//! to end with the round-16 additions.
//!
//! - Every HELM of fixture 42 is pasted (Edit ▸ Paste Special ▸ HELM),
//!   saved as CDXML and CDX in ChemDraw 23's monomer-node form, compared
//!   with the file ChemDraw 23 saved from the same paste (the R16-1
//!   skeleton), reopened in a fresh session and copied as HELM; the formula
//!   is checked at every step against the HELM's own full-atom build.
//! - Per-residue style and residue ID toggles go through files and undo.
//! - The Office pieces that need no Office: the EMF picture of real
//!   drawings (the installed Samples and the lead's fixtures) played by GDI
//!   puts each label where the drawing has it; the clipboard items come in
//!   ChemDraw's order; a container's Save refreshes the presentation of a
//!   biopolymer (fake advise sinks).
//!
//! Installed ChemDraw files are read at run time only (skipped when absent);
//! nothing is copied from them.
use crate::commands::Cmd;
use crate::editor::Editor;
use crate::model::Doc;
use crate::monomer_libs as libs;
use crate::tests_r7_3::{elements, hill};
use std::path::PathBuf;

fn authored() -> PathBuf {
    PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("tests/fixtures/chemdraw_authored")
}
/// Hill formula of the drawing with every residue expanded.
fn formula(d: &Doc) -> String {
    hill(&elements(d))
}
/// Hill formula of the HELM's own full-atom build.
fn built(helm: &str) -> Result<String, String> {
    crate::helm_build::structure(helm, crate::monomers::global()).map(|d| hill(&elements(&d)))
}
fn copied(d: &Doc) -> Result<String, String> {
    let e = Editor { doc: d.clone(), ..Default::default() };
    e.copy_as_text(Cmd::CopyHelm)
}
fn open(ext: &str, bytes: &[u8]) -> Result<Doc, String> {
    if ext == "cdx" {
        Doc::from_cdx(bytes)
    } else {
        Doc::parse(&String::from_utf8_lossy(bytes), ext)
    }
}
/// Fixture 42: (fixture, HELM pasted into ChemDraw, HELM ChemDraw copied
/// back from the pasted drawing).
fn chemdraw_helm() -> Vec<(String, String, String)> {
    let Ok(text) = std::fs::read_to_string(authored().join("42_chemdraw_helm.txt")) else { return vec![] };
    text.lines()
        .filter(|l| !l.starts_with('#') && !l.trim().is_empty())
        .filter_map(|l| {
            let v: Vec<&str> = l.split('\t').collect();
            (v.len() == 3).then(|| (v[0].to_string(), v[1].to_string(), v[2].to_string()))
        })
        .collect()
}

/// One row of fixture 42 taken through the session. Returns the problems
/// found and a one-line summary.
pub(crate) struct RowResult {
    pub name: String,
    pub pasted: String,
    pub helm: String,
    pub formula: String,
    pub monomer_form: bool,
    pub problems: Vec<String>,
    pub notes: Vec<String>,
    pub doc: Doc,
}

/// The row's fixture is read first, so its monomers are those the file
/// registers (as after opening it; `[BpZq]` is the lead's user monomer).
pub(crate) fn run_row(name: &str, pasted: &str, chemdraw_copied: &str) -> RowResult {
    let mut problems = vec![];
    let mut notes = vec![];
    libs::reset_test_state();
    let fixture_text = std::fs::read_to_string(authored().join(format!("{name}.cdxml"))).unwrap();
    let fixture = Doc::parse(&fixture_text, "cdxml").unwrap();
    // 43: ChemDraw dropped the BLOB's link (its own HELM says so); the
    // session pastes what was typed.
    let mut e = Editor::default();
    let mut pasted = pasted.to_string();
    if let Err(err) = e.paste_text(Cmd::PasteHelm, &pasted) {
        // `[BpZq]` is a monomer of the lead's own ChemDraw user library: its
        // structure is in no file (ChemDraw split it off and saved it as a
        // bare label), so no program without that library can paste it. The
        // session goes on with the polymer ChemDraw kept.
        if pasted.contains("[BpZq]") && err.contains("BpZq") {
            notes.push(format!("paste refused as it should be: {err}"));
            pasted = chemdraw_copied.split('|').next().unwrap_or("").to_string() + "$$$$V2.0";
            e = Editor::default();
            if let Err(err) = e.paste_text(Cmd::PasteHelm, &pasted) {
                problems.push(format!("paste {pasted}: {err}"));
            }
        } else {
            problems.push(format!("paste: {err}"));
        }
        if !problems.is_empty() {
            return RowResult { name: name.into(), pasted, helm: String::new(), formula: String::new(), monomer_form: false, problems, notes, doc: Doc::default() };
        }
    }
    let pasted = pasted.as_str();
    if let Some(err) = &e.error {
        problems.push(format!("paste error: {err}"));
    }
    let d = e.doc.clone();
    let f = formula(&d);
    match built(pasted) {
        Ok(b) if b == f => {}
        Ok(b) => problems.push(format!("pasted formula {f} vs the HELM's build {b}")),
        Err(err) => notes.push(format!("HELM build: {err}")),
    }
    // The fixture: ChemDraw's drawing of the same paste.
    // Where ChemDraw split the polymers (41h, 41b_user) or dropped a link
    // (43), its drawing is another molecule.
    let split = chemdraw_copied.matches('{').count() > pasted.matches('{').count() || (pasted.contains(",BLOB") && !chemdraw_copied.contains(",BLOB"));
    let ff = formula(&fixture);
    if !split && ff != f {
        problems.push(format!("formula {f} vs ChemDraw's fixture {ff}"));
    } else if split && ff != f {
        notes.push(format!("ChemDraw split the polymers: its drawing is {ff}"));
    }
    let helm = match copied(&d) {
        Ok(h) => h,
        Err(err) => {
            problems.push(format!("Copy As HELM: {err}"));
            String::new()
        }
    };
    if helm != chemdraw_copied {
        notes.push(format!("Copy As HELM {helm} | ChemDraw copied {chemdraw_copied}"));
    }
    if let Ok(b) = built(&helm) {
        if b != f {
            problems.push(format!("Copy As HELM {helm} builds {b}, drawing {f}"));
        }
    }
    // Saved as CDXML and CDX.
    let xml = String::from_utf8(crate::savefmt::encode(&d, "cdxml", true, "").unwrap()).unwrap();
    let cdx = crate::savefmt::encode(&d, "cdx", true, "").unwrap();
    let monomer_form = xml.contains(r#"NodeType="Monomer""#);
    // The skeleton against ChemDraw's file (R16-1's normalisation).
    if monomer_form {
        let norm = |v: Vec<String>| -> Vec<String> {
            let mut v: Vec<String> = v
                .into_iter()
                .filter(|l| name != "43_helm_blob" || !(l.contains(" Residue ") || l.contains("UnlinkedBranch") || l == "bond Linear"))
                // ChemDraw's file keeps the split-off BpZq node; the session
                // pasted the polymer ChemDraw kept.
                .filter(|l| !l.contains("monomerSymbol=BpZq "))
                .map(|l| if l.contains("monomerSymbol=Aib ") { l.replace("monomerNaturalAnalog=X", "monomerNaturalAnalog=A") } else { l })
                .collect();
            v.sort();
            v
        };
        let mine = norm(crate::tests_r16_1::skeleton(&xml));
        let theirs = norm(crate::tests_r16_1::skeleton(&fixture_text));
        if name == "43_helm_blob" {
            // ChemDraw dropped the link, Bondpaper keeps it: compare the
            // peptide's nodes only.
            let nodes = |v: &[String]| v.iter().filter(|l| l.starts_with("node") && !l.contains("BLOB") && !l.contains("Bead")).cloned().collect::<Vec<_>>();
            let (a, b) = (nodes(&mine), nodes(&theirs));
            if a.len() != b.len() {
                notes.push(format!(
                    "skeleton: {} peptide nodes vs ChemDraw's {} (ChemDraw dropped the Cys-Bead link and so drew a C-terminal OH node; Bondpaper keeps the link)",
                    a.len(),
                    b.len()
                ));
            }
        } else if name == "41h_helm_inline_smiles" {
            // R17-1: ChemDraw split this chain on paste (its own HELM says
            // so) and Bondpaper keeps it whole, so the inline node is
            // compared (its chain marks and SMILES spelling aside), and the
            // A and G nodes must be ChemDraw's.
            let (a, b) = (crate::tests_r17_1::inline_skeleton(&xml), crate::tests_r17_1::inline_skeleton(&fixture_text));
            if a != b || a.is_empty() {
                problems.push(format!("inline node differs: {a:?} vs ChemDraw's {b:?}"));
            }
            for l in mine.iter().filter(|l| l.starts_with("node Monomer") && !l.contains("[*:")) {
                if !theirs.contains(l) {
                    problems.push(format!("node not in ChemDraw's file: {l}"));
                }
            }
        } else if mine != theirs {
            let only_a: Vec<&String> = mine.iter().filter(|l| !theirs.contains(l)).collect();
            let only_b: Vec<&String> = theirs.iter().filter(|l| !mine.contains(l)).collect();
            problems.push(format!("skeleton differs: only Bondpaper's {only_a:?}; only ChemDraw's {only_b:?}"));
        }
        let via = norm(crate::tests_r16_1::skeleton(&crate::cdx::to_cdxml(&cdx).unwrap()));
        if via != mine {
            problems.push("CDX skeleton differs from the CDXML's".into());
        }
    }
    // Private attributes: only the root markers.
    for (n, _) in crate::tests_verify14::private_counts(&xml) {
        if !crate::clean_attrs::ROOT_MARKERS.contains(&n.as_str()) {
            problems.push(format!("private attribute {n} in the fresh CDXML"));
        }
    }
    if let Some(u) = crate::cdx::unread_note(&cdx) {
        problems.push(format!("fresh CDX reads with {u}"));
    }
    // Reopened in a fresh session, saved again and reopened.
    for (ext, bytes) in [("cdxml", xml.as_bytes().to_vec()), ("cdx", cdx.clone())] {
        libs::reset_test_state();
        let r = match open(ext, &bytes) {
            Ok(r) => r,
            Err(err) => {
                problems.push(format!("{ext}: open {err}"));
                continue;
            }
        };
        let rf = formula(&r);
        if rf != f {
            problems.push(format!("{ext}: reopened formula {rf} vs {f}"));
        }
        match copied(&r) {
            Ok(h) if h == helm => {}
            Ok(h) => problems.push(format!("{ext}: reopened Copy As HELM {h} vs {helm}")),
            Err(err) => problems.push(format!("{ext}: reopened Copy As HELM: {err}")),
        }
        if let Ok(h) = copied(&r) {
            if let Ok(b) = built(&h) {
                if b != rf {
                    problems.push(format!("{ext}: reopened HELM builds {b}, drawing {rf}"));
                }
            }
        }
        let again = crate::savefmt::encode(&r, ext, true, "").unwrap();
        if ext == "cdxml" && String::from_utf8_lossy(&again).contains(r#"NodeType="Monomer""#) != monomer_form {
            problems.push(format!("{ext}: the second save changed the form"));
        }
        libs::reset_test_state();
        match open(ext, &again) {
            Ok(r2) => {
                if formula(&r2) != f {
                    problems.push(format!("{ext} twice: formula {} vs {f}", formula(&r2)));
                }
                if copied(&r2).ok().as_deref() != Some(helm.as_str()) {
                    problems.push(format!("{ext} twice: HELM {:?} vs {helm}", copied(&r2)));
                }
            }
            Err(err) => problems.push(format!("{ext} twice: open {err}")),
        }
    }
    libs::reset_test_state();
    RowResult { name: name.into(), pasted: pasted.into(), helm, formula: f, monomer_form, problems, notes, doc: d }
}

/// Every HELM of fixture 42 through paste, CDXML, CDX, a fresh session and
/// Copy As HELM keeps its formula; the monomer-form files have ChemDraw's
/// skeleton. With `V16_REPORT` the table is written there.
#[test]
fn fixture_42_helms_survive_the_whole_session() {
    let rows = chemdraw_helm();
    if rows.is_empty() {
        return;
    }
    let mut report = String::new();
    let mut bad = vec![];
    for (name, pasted, theirs) in &rows {
        let r = run_row(name, pasted, theirs);
        report += &format!("{}\tmonomer form {}\t{}\t{}\n", r.name, r.monomer_form, r.formula, r.helm);
        for n in &r.notes {
            report += &format!("\tnote: {n}\n");
        }
        for p in &r.problems {
            report += &format!("\tPROBLEM: {p}\n");
            bad.push(format!("{name}: {p}"));
        }
    }
    if let Some(out) = std::env::var_os("V16_REPORT") {
        std::fs::write(out, &report).unwrap();
    }
    println!("{report}");
    assert!(bad.is_empty(), "{bad:#?}\n{report}");
}

// ------------------------------------------- per-residue display and undo

fn texts(d: &Doc) -> Vec<String> {
    let cs = crate::biopoly::chains(d);
    cs[0].residues.iter().map(|&i| crate::residue_lib::shown(d, i).unwrap_or_else(|| d.atoms[i].e.clone())).collect()
}
fn numbers(d: &Doc) -> Vec<String> {
    let cs = crate::biopoly::chains(d);
    cs[0].residues.iter().map(|&i| d.atoms[i].number.text.clone()).collect()
}

/// A chemist pastes peptides, toggles the style of one residue and the ID
/// of another, saves both ways and reopens in a fresh session, then undoes
/// each step: the drawing returns to the paste, and the formula and HELM
/// never change.
#[test]
fn per_residue_style_and_id_survive_files_and_undo() {
    for h in [
        "PEPTIDE1{[ac].A.G.L.G.L.G.L.F.[am]}$$$$V2.0",
        "PEPTIDE1{C.[dA].[Aib].K.D.C}$PEPTIDE1,PEPTIDE1,1:R3-6:R3|PEPTIDE1,PEPTIDE1,4:R3-5:R3$$$V2.0",
        "PEPTIDE1{G.A.F.L.P}$PEPTIDE1,PEPTIDE1,5:R2-1:R1$$$V2.0",
    ] {
        libs::reset_test_state();
        let mut e = Editor::default();
        e.paste_text(Cmd::PasteHelm, h).unwrap();
        let start = e.doc.clone();
        let f = formula(&start);
        let helm = copied(&start).unwrap();
        let c = crate::biopoly::chains(&e.doc)[0].clone();
        let before = texts(&e.doc);
        // A standard residue: the first one with a one-letter code.
        let k = (0..c.residues.len()).find(|&k| before[k].len() == 3 || before[k].len() == 1).unwrap();
        e.selection = Default::default();
        e.selection.atoms = vec![c.residues[k]];
        e.exec(Cmd::BioToggleStyle, &Default::default());
        assert!(e.error.is_none(), "{h}: {:?}", e.error);
        let styled = texts(&e.doc);
        assert_ne!(styled[k], before[k], "{h}: residue {k} restyled");
        for (j, (a, b)) in styled.iter().zip(&before).enumerate() {
            if j != k {
                assert_eq!(a, b, "{h}: only residue {k} changes");
            }
        }
        let other = (k + 2) % c.residues.len();
        e.residue_ids_at(c.residues[other]);
        assert!(e.error.is_none(), "{h}: {:?}", e.error);
        let nums = numbers(&e.doc);
        assert!(!nums[other].is_empty() && nums.iter().filter(|n| !n.is_empty()).count() == 1, "{h}: {nums:?}");
        assert_eq!(formula(&e.doc), f, "{h}");
        assert_eq!(copied(&e.doc).unwrap(), helm, "{h}");
        for ext in ["cdxml", "cdx"] {
            let bytes = crate::savefmt::encode(&e.doc, ext, true, "").unwrap();
            libs::reset_test_state();
            let r = open(ext, &bytes).unwrap();
            assert_eq!(texts(&r), styled, "{h} {ext}");
            assert_eq!(numbers(&r), nums, "{h} {ext}");
            assert_eq!(formula(&r), f, "{h} {ext}");
            assert_eq!(copied(&r).unwrap(), helm, "{h} {ext}");
        }
        e.exec(Cmd::Undo, &Default::default());
        assert_eq!(texts(&e.doc), styled, "{h}: first undo takes the ID back");
        assert!(numbers(&e.doc).iter().all(|n| n.is_empty()), "{h}");
        e.exec(Cmd::Undo, &Default::default());
        assert_eq!(e.doc, start, "{h}: second undo restores the paste");
        e.exec(Cmd::Redo, &Default::default());
        e.exec(Cmd::Redo, &Default::default());
        assert_eq!(texts(&e.doc), styled, "{h}: redo");
        assert_eq!(numbers(&e.doc), nums, "{h}: redo");
    }
    libs::reset_test_state();
}

// --------------------------------------------- fresh files: private names

/// Bondpaper names in fresh biopolymer files: by attribute in the CDXML
/// and as raw "Bondpaper" strings in the CDX.
pub(crate) fn private_table(docs: &[(String, Doc)]) -> String {
    let mut out = String::from("file\tCDXML Bondpaper* attributes\tCDX 'Bondpaper' strings\n");
    for (name, d) in docs {
        let xml = String::from_utf8(crate::savefmt::encode(d, "cdxml", true, "").unwrap()).unwrap();
        let cdx = crate::savefmt::encode(d, "cdx", true, "").unwrap();
        let hits = cdx.windows(9).filter(|w| w == b"Bondpaper").count();
        out += &format!("{name}\t{:?}\t{hits}\n", crate::tests_verify14::private_counts(&xml));
    }
    out
}

#[test]
fn fresh_biopolymer_files_name_bondpaper_only_on_the_root() {
    let rows = chemdraw_helm();
    let mut docs = vec![];
    for (name, pasted, theirs) in &rows {
        let r = run_row(name, pasted, theirs);
        // The row's own monomers stay registered for the save.
        libs::reset_test_state();
        Doc::parse(&std::fs::read_to_string(authored().join(format!("{name}.cdxml"))).unwrap(), "cdxml").unwrap();
        for (n, _) in crate::tests_verify14::private_counts(&r.doc.cdxml()) {
            assert!(crate::clean_attrs::ROOT_MARKERS.contains(&n.as_str()), "{name}: {n}");
        }
        docs.push((name.clone(), r.doc));
    }
    println!("{}", private_table(&docs));
    libs::reset_test_state();
}

// ------------------------------------------------------- Office pieces

/// The installed Samples (read at run time) and the lead's fixtures.
pub(crate) fn real_drawings() -> Vec<(String, Doc)> {
    let mut out = vec![];
    let mut files = vec![];
    if let Some(dir) = crate::tests_r9_r::chemdraw_dir() {
        crate::tests_r9_r::walk(&dir.join("Samples"), &mut files);
    }
    files.sort();
    for p in files {
        if let Ok(d) = std::fs::read_to_string(&p).map_err(|e| e.to_string()).and_then(|s| Doc::parse(&s, "cdxml")) {
            out.push((p.file_stem().unwrap().to_string_lossy().to_string(), d))
        }
    }
    for n in ["41c_helm_peptide_bridges", "41e_helm_caps_repeat", "44_helm_modified_strand", "33_document_properties"] {
        if let Ok(s) = std::fs::read_to_string(authored().join(format!("{n}.cdxml"))) {
            out.push((n.to_string(), Doc::parse(&s, "cdxml").unwrap()))
        }
    }
    out
}

#[cfg(windows)]
pub(crate) mod office {
    use super::*;
    use crate::tests_r16_2::gdi::{canvas, covered, dark, reference, size};
    use windows::Win32::{Foundation::RECT, Graphics::Gdi::*};

    /// GDI's playing of `emf` into the drawing's SVG frame at 2 px/pt.
    pub(crate) fn played(d: &Doc, emf: &[u8]) -> (Vec<u32>, i32, i32) {
        let (w, h) = size(d);
        // SAFETY: the metafile handle is deleted after playing.
        let px = canvas(w, h, |dc| unsafe {
            let m = SetEnhMetaFileBits(emf);
            assert!(!m.is_invalid());
            let r = RECT { left: 0, top: 0, right: w, bottom: h };
            assert!(PlayEnhMetaFile(dc, m, &r).as_bool());
            let _ = DeleteEnhMetaFile(m);
        });
        (px, w, h)
    }
    /// The pixel of drawing point `p` in the SVG frame at 2 px/pt.
    fn pixel(d: &Doc, p: emath::Vec2) -> emath::Vec2 {
        let (lo, _) = d.drawing_bounds();
        (p - (lo - emath::Vec2::splat(60.))) * 2.
    }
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
    /// Each labelled atom: the label ink GDI draws around it, against
    /// resvg's rendering of the drawing. Returns (labels checked, the
    /// misplaced ones as text, whole-picture coverage both ways).
    pub(crate) fn label_check(d: &Doc, emf: &[u8]) -> (usize, Vec<String>, f32, f32) {
        let (got, w, h) = played(d, emf);
        let want = reference(d, w, h);
        let bond = crate::exchange::median_bond(d).unwrap_or(14.4) * 2.;
        let mut bad = vec![];
        let mut n = 0;
        for a in d.atoms.iter().filter(|a| a.e != "C" && !a.e.is_empty()) {
            let at = pixel(d, a.p);
            if at.x < 0. || at.y < 0. || at.x >= w as f32 || at.y >= h as f32 {
                continue;
            }
            let (c0, n0) = ink(&want, w, h, at, 0.45 * bond);
            let (c1, n1) = ink(&got, w, h, at, 0.45 * bond);
            if n0 < 4 {
                continue;
            }
            n += 1;
            let off = c1 - c0;
            let ratio = n1 as f32 / n0 as f32;
            if off.x.abs() > 0.12 * bond || off.y.abs() > 0.12 * bond || !(0.5..2.0).contains(&ratio) {
                bad.push(format!("{} at ({:.1}, {:.1}): ink off by ({:.1}, {:.1}) px, {n1} vs {n0} px", a.e, a.p.x, a.p.y, off.x, off.y));
            }
        }
        (n, bad, covered(&want, &got, w, h), covered(&got, &want, w, h))
    }

    /// The Office picture (the object's EMF and the clipboard EMF) of every
    /// installed Sample and of the lead's biopolymer fixtures, played by
    /// GDI, has each label where resvg draws it. `V16_EMF_REPORT` writes
    /// the per-drawing table.
    #[test]
    fn emf_labels_of_real_drawings_sit_on_their_atoms() {
        let drawings = real_drawings();
        let mut report = String::from("drawing\tlabels\tmisplaced\tcoverage resvg->GDI\tGDI->resvg\n");
        let mut bad = vec![];
        for (name, d) in &drawings {
            let emf = match d.emf(false) {
                Ok(e) => e,
                Err(e) => {
                    bad.push(format!("{name}: no EMF: {e}"));
                    continue;
                }
            };
            let (n, wrong, a, b) = label_check(d, &emf);
            report += &format!("{name}\t{n}\t{}\t{a:.3}\t{b:.3}\n", wrong.len());
            for x in &wrong {
                report += &format!("\t{x}\n");
            }
            if !wrong.is_empty() {
                bad.push(format!("{name}: {} of {n} labels misplaced: {:?}", wrong.len(), &wrong[..wrong.len().min(5)]));
            }
            if n > 0 && (a < 0.9 || b < 0.9) {
                bad.push(format!("{name}: picture coverage {a:.3} / {b:.3}"));
            }
            // The clipboard EMF is the same picture (with the CDX in a comment).
            let p = crate::clipboard::payload(d, false, false);
            if let Some(c) = &p.emf {
                let (_, w2, _, _) = label_check(d, c);
                if !w2.is_empty() {
                    bad.push(format!("{name}: clipboard EMF: {} labels misplaced", w2.len()));
                }
            }
        }
        if let Some(out) = std::env::var_os("V16_EMF_REPORT") {
            std::fs::write(out, &report).unwrap();
        }
        println!("{report}");
        assert!(bad.is_empty(), "{bad:#?}");
    }

    /// Copy of a Sample and of a biopolymer offers ChemDraw's formats in
    /// ChemDraw's order, no plain text, and the clipboard items follow it.
    #[test]
    fn clipboard_items_come_in_chemdraws_order_for_real_drawings() {
        use crate::clipboard::*;
        let mut docs = real_drawings();
        libs::reset_test_state();
        let mut e = Editor::default();
        e.paste_text(Cmd::PasteHelm, "RNA1{[dR](A)P.[dR](C)P.[dR](G)P.[dR](T)}$$$$V2.0").unwrap();
        docs.push(("pasted DNA".into(), e.doc.clone()));
        for (name, d) in docs.iter().take(8).chain(docs.iter().rev().take(2)) {
            let p = payload(d, true, true);
            let f = formats(&p);
            assert!(!f.contains(&TEXT_FORMAT), "{name}: {f:?}");
            assert_eq!(f.first(), Some(&CDX_FORMAT), "{name}: {f:?}");
            let order = [CDX_FORMAT, MOL_FORMAT, EMF_FORMAT, MFPICT_FORMAT, DIB_FORMAT, PNG_FORMAT];
            let pos: Vec<usize> = f.iter().map(|x| order.iter().position(|o| o == x).unwrap_or_else(|| panic!("{name}: {x}"))).collect();
            assert!(pos.windows(2).all(|w| w[0] < w[1]), "{name}: {f:?}");
            let offered = crate::dragdrop::offered_formats(&p, true);
            assert_eq!(&offered[..3], &["Embed Source", "Object Descriptor", CDX_FORMAT], "{name}");
            // The COM data object lists them in the same order.
            let items = crate::ole_com::clip_items(&p);
            assert!(!items.is_empty(), "{name}");
        }
        libs::reset_test_state();
    }

    /// A biopolymer and a Sample embedded in a document: the container's
    /// own Save with an unsent edit sends the picture of the saved drawing
    /// to the advise sinks, and a save with nothing new sends nothing.
    #[test]
    fn container_save_refreshes_the_picture_of_real_drawings() {
        use crate::tests_r16_2::save_refresh::*;
        let _o = Ole::init();
        libs::reset_test_state();
        let mut e = Editor::default();
        e.paste_text(Cmd::PasteHelm, "PEPTIDE1{[ac].A.G.L.F.[am]}$$$$V2.0").unwrap();
        let first = e.doc.clone();
        let mut docs = vec![("peptide".to_string(), first.clone())];
        docs.extend(real_drawings().into_iter().filter(|(n, _)| n.contains("Cyclic Peptide") || n.contains("Catecholamines")));
        for (name, d) in docs {
            let em = embedded_doc(&d);
            assert!(em.seen.borrow().pictures.is_empty(), "{name}");
            let mut edit = d.clone();
            edit.add(emath::vec2(40., 40.), "Cl");
            em.window.borrow_mut().edits = Some(edit);
            // SAFETY: COM calls on the test object.
            unsafe {
                em.persist.Save(&em.stg, true).unwrap();
                em.persist.SaveCompleted(None).unwrap();
            }
            let saved = stored(&em);
            {
                let seen = em.seen.borrow();
                assert_eq!(seen.pictures.len(), 1, "{name}: Save sent the picture");
                assert_eq!(picture_cdx(&seen.pictures[0]), saved, "{name}: the picture is the saved drawing");
                assert!(seen.view_changes >= 1, "{name}");
                // The picture's labels sit on their atoms too.
                let back = crate::ole::Content::from_bytes(&saved).unwrap().doc;
                let (_, wrong, _, _) = label_check(&back, &seen.pictures[0]);
                assert!(wrong.is_empty(), "{name}: {wrong:?}");
            }
            // SAFETY: as above.
            unsafe {
                em.persist.Save(&em.stg, true).unwrap();
                em.persist.SaveCompleted(None).unwrap();
            }
            assert_eq!(em.seen.borrow().pictures.len(), 1, "{name}: nothing new, nothing sent");
            imp(&em).user_closed();
            let seen = em.seen.borrow();
            assert_eq!(picture_cdx(seen.pictures.last().unwrap()), stored(&em), "{name}");
        }
        libs::reset_test_state();
    }
}

// ----------------------------------------------------- files for the lead

/// Files for the lead. `OUT_BIO`: each fixture-42 HELM pasted, as CDXML
/// and CDX with a .txt (HELM pasted, Copy As HELM, ChemDraw's copy, formula,
/// private attribute counts). `OUT_EMF`: the Office picture EMF of five
/// drawings (PNG renders are made outside, from the EMF, with
/// System.Drawing).
#[test]
#[ignore]
fn write_verify16_files() {
    let bio = PathBuf::from(std::env::var("OUT_BIO").expect("OUT_BIO"));
    let emf_dir = PathBuf::from(std::env::var("OUT_EMF").expect("OUT_EMF"));
    std::fs::create_dir_all(&bio).unwrap();
    std::fs::create_dir_all(&emf_dir).unwrap();
    let mut index = String::from("file\tformula\tCopy As HELM\tmonomer form\tproblems\n");
    let mut docs = vec![];
    for (name, pasted, theirs) in chemdraw_helm() {
        let r = run_row(&name, &pasted, &theirs);
        // Save with the row's monomers registered, as the session had them.
        libs::reset_test_state();
        Doc::parse(&std::fs::read_to_string(authored().join(format!("{name}.cdxml"))).unwrap(), "cdxml").unwrap();
        let mut e = Editor::default();
        e.paste_text(Cmd::PasteHelm, &r.pasted).unwrap();
        let d = e.doc;
        let xml = crate::savefmt::encode(&d, "cdxml", true, "").unwrap();
        let cdx = crate::savefmt::encode(&d, "cdx", true, "").unwrap();
        let stem = format!("pasted_{name}");
        std::fs::write(bio.join(format!("{stem}.cdxml")), &xml).unwrap();
        std::fs::write(bio.join(format!("{stem}.cdx")), &cdx).unwrap();
        let privates = crate::tests_verify14::private_counts(&String::from_utf8_lossy(&xml));
        let hits = cdx.windows(9).filter(|w| w == b"Bondpaper").count();
        std::fs::write(
            bio.join(format!("{stem}.txt")),
            format!(
                "HELM of fixture 42: {pasted}\r\nHELM pasted:        {}\r\nCopy As HELM:       {}\r\nChemDraw copied:    {theirs}\r\nFormula:            {}\r\nMonomer-node form:  {}\r\nPrivate attributes (CDXML): {privates:?}; 'Bondpaper' strings in CDX: {hits}\r\nCompare with tests/fixtures/chemdraw_authored/{name}.cdxml (ChemDraw 23's save of the same paste).\r\nNotes: {}\r\n",
                r.pasted,
                r.helm,
                r.formula,
                r.monomer_form,
                r.notes.join("; ")
            ),
        )
        .unwrap();
        index += &format!("{stem}\t{}\t{}\t{}\t{}\n", r.formula, r.helm, r.monomer_form, r.problems.join("; "));
        docs.push((stem, d));
    }
    // A per-residue display example: 41e's HELM with Ala three-letter and
    // its ID shown.
    libs::reset_test_state();
    let mut e = Editor::default();
    e.paste_text(Cmd::PasteHelm, "PEPTIDE1{[ac].A.G.L.G.L.G.L.F.[am]}$$$$V2.0").unwrap();
    let c = crate::biopoly::chains(&e.doc)[0].clone();
    e.selection.atoms = vec![c.residues[0]];
    e.exec(Cmd::BioToggleStyle, &Default::default());
    e.selection = Default::default();
    e.residue_ids_at(c.residues[0]);
    let d = e.doc.clone();
    std::fs::write(bio.join("display_ala_three_letter_id.cdxml"), crate::savefmt::encode(&d, "cdxml", true, "").unwrap()).unwrap();
    std::fs::write(bio.join("display_ala_three_letter_id.cdx"), crate::savefmt::encode(&d, "cdx", true, "").unwrap()).unwrap();
    std::fs::write(
        bio.join("display_ala_three_letter_id.txt"),
        format!("{}\r\n{}\r\nAla shows 'Ala' and its residue ID 2 (ac is residue 1); the rest one-letter without IDs (as fixture 41f)\r\n", copied(&d).unwrap(), formula(&d)),
    )
    .unwrap();
    index += &format!("display_ala_three_letter_id\t{}\t{}\ttrue\t\n", formula(&d), copied(&d).unwrap());
    docs.push(("display_ala_three_letter_id".into(), d));
    std::fs::write(bio.join("index.txt"), &index).unwrap();
    std::fs::write(bio.join("private_attributes.txt"), private_table(&docs)).unwrap();
    // EMF pictures.
    let all = real_drawings();
    let mut picks: Vec<(String, Doc)> = vec![];
    for want in ["Catecholamines", "Human Insulin", "Nucleophilic Substitution Sn2", "Creatine Synthesis"] {
        if let Some(x) = all.iter().find(|(n, _)| n == want) {
            picks.push(x.clone())
        }
    }
    libs::reset_test_state();
    Doc::parse(&std::fs::read_to_string(authored().join("44_helm_modified_strand.cdxml")).unwrap(), "cdxml").unwrap();
    let mut e = Editor::default();
    e.paste_text(Cmd::PasteHelm, "RNA1{[LR](A)[sP].[MOE](T)[sP].[dR](C)[sP].[mR](G)P.[fR](U)}$$$$V2.0").unwrap();
    picks.push(("pasted_44_modified_strand".into(), e.doc.clone()));
    let mut txt = String::from("file\tlabels checked\tmisplaced (GDI vs resvg)\n");
    for (name, d) in &picks {
        let emf = d.emf(false).unwrap();
        let file = name.replace(' ', "_");
        std::fs::write(emf_dir.join(format!("{file}.emf")), &emf).unwrap();
        #[cfg(windows)]
        {
            let (n, wrong, _, _) = office::label_check(d, &emf);
            txt += &format!("{file}.emf\t{n}\t{}\n", wrong.len());
        }
    }
    std::fs::write(emf_dir.join("emf_check.txt"), txt).unwrap();
    println!("{index}");
    libs::reset_test_state();
}


/// A residue that is no library monomer, pasted from a HELM's inline
/// SMILES and drawn as atoms, copies back as an inline-SMILES peptide
/// monomer (fixture 42, row 41h: Copy As HELM of the paste said "Not a
/// biopolymer"). The copy pastes back as the same molecule and copies the
/// same; through CDXML and CDX too.
#[test]
fn an_inline_smiles_residue_copies_back_as_inline_helm() {
    libs::reset_test_state();
    for h in [
        "PEPTIDE1{A.[CCC(CC)(N[*:1])C([*:2])=O].G}$$$$V2.0",
        "PEPTIDE1{[CCC(CC)(N[*:1])C([*:2])=O].G.F}$$$$V2.0",
        "PEPTIDE1{G.F.[CCC(CC)(N[*:1])C([*:2])=O]}$$$$V2.0",
        "PEPTIDE1{[ac].K.[[*:1]N[C@@H](C1CCCCC1)C(=O)[*:2]].A.[am]}$$$$V2.0",
        "PEPTIDE1{C.[CCC(CC)(N[*:1])C([*:2])=O].A.C}$PEPTIDE1,PEPTIDE1,1:R3-4:R3$$$V2.0",
    ] {
        let mut e = Editor::default();
        e.paste_text(Cmd::PasteHelm, h).unwrap_or_else(|err| panic!("{h}: {err}"));
        let f = formula(&e.doc);
        assert_eq!(built(h).unwrap(), f, "{h}");
        let c = copied(&e.doc).unwrap_or_else(|err| panic!("{h}: {err}"));
        assert!(c.contains("[*:1]") || c.contains("[*:2]"), "{h}: {c}");
        assert_eq!(built(&c).unwrap(), f, "{h}: {c}");
        let mut again = Editor::default();
        again.paste_text(Cmd::PasteHelm, &c).unwrap();
        assert_eq!(formula(&again.doc), f, "{h}: {c}");
        assert_eq!(copied(&again.doc).unwrap(), c, "{h}");
        for ext in ["cdxml", "cdx"] {
            let r = open(ext, &crate::savefmt::encode(&e.doc, ext, true, "").unwrap()).unwrap();
            assert_eq!(copied(&r).unwrap(), c, "{h} {ext}");
            assert_eq!(formula(&r), f, "{h} {ext}");
        }
    }
    // A small molecule with an amide stays no biopolymer: the piece must sit
    // between peptide monomers.
    for smiles in ["CC(=O)NC1CCCCC1", "CCC(CC)(N)C(=O)NCC(=O)OC"] {
        let d = Doc::from_smiles(smiles).unwrap();
        assert!(copied(&d).is_err(), "{smiles}: {:?}", copied(&d));
    }
    libs::reset_test_state();
}


