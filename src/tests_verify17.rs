//! Verification after round 17: a peptide and oligo chemist's session end
//! to end, with the formula checked at every step.
//!
//! - N-methyl and other inline-SMILES residues (pasted from HELM), next to
//!   library, D and capped residues: paste → Copy As HELM → CDXML and CDX
//!   (monomer form) → a fresh session → Expand Residues (the configuration
//!   of every centre as the HELM's own full-atom build has it) → Contract
//!   Residues → files again.
//! - Residues with a drawn substituent (Boc on Lys, a methyl on Ile, a tBu
//!   on Ser), D residues among them: saved and reopened first, then
//!   expanded with every library centre defined, contracted back to the
//!   same labels and drawn atoms, and saved again.
//! - Long modified strands (fixture 44 and a 20-mer gapmer): no label over
//!   another after paste, Clean Up and a CDXML/CDX round trip; formula and
//!   HELM kept.
//! - Every HELM of fixture 42 expanded and contracted after its files.
//!
//! The monomers are Bondpaper's own (and the hand-written ones of
//! `tests_r15_3`); fixtures are the lead's ChemDraw files.
use crate::biopoly;
use crate::commands::Cmd;
use crate::editor::Editor;
use crate::model::Doc;
use crate::monomer_libs as libs;
use crate::tests_r7_3::{elements, hill};
use eframe::egui::vec2;
use std::path::PathBuf;

fn authored() -> PathBuf {
    PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("tests/fixtures/chemdraw_authored")
}
/// Hill formula with every residue expanded.
fn formula(d: &Doc) -> String {
    hill(&elements(d))
}
/// The HELM's own full-atom build.
fn built(helm: &str) -> Result<Doc, String> {
    crate::helm_build::structure(helm, crate::monomers::global())
}
fn copied(d: &Doc) -> Result<String, String> {
    let e = Editor { doc: d.clone(), ..Default::default() };
    e.copy_as_text(Cmd::CopyHelm)
}
/// CIP labels of the defined centres, sorted, and the count of undefined
/// ones.
fn cip(d: &Doc) -> (Vec<char>, usize) {
    let s = d.stereo();
    let mut v: Vec<char> = s.centres.iter().filter_map(|c| c.1).collect();
    v.sort_unstable();
    (v, s.centres.iter().filter(|c| c.1.is_none()).count())
}
fn monomer_form(d: &Doc) -> bool {
    String::from_utf8_lossy(&crate::savefmt::encode(d, "cdxml", true, "").unwrap()).contains(r#"NodeType="Monomer""#)
}
/// Saved as `ext` and reopened in a fresh session (the session's own
/// monomers are registered again by `session`).
fn through(d: &Doc, ext: &str, session: &dyn Fn()) -> Result<Doc, String> {
    let bytes = crate::savefmt::encode(d, ext, true, "")?;
    session();
    if ext == "cdx" {
        Doc::from_cdx(&bytes)
    } else {
        Doc::parse(&String::from_utf8_lossy(&bytes), ext)
    }
}
fn select_all(e: &mut Editor) {
    e.selection = Default::default();
    e.selection.atoms = (0..e.doc.atoms.len()).collect();
}
fn expand(d: &Doc) -> Result<Doc, String> {
    let mut e = Editor { doc: d.clone(), ..Default::default() };
    select_all(&mut e);
    e.bio_expand();
    match e.error {
        Some(err) => Err(err),
        None => Ok(e.doc),
    }
}
fn contract(d: &Doc) -> Result<Doc, String> {
    let mut e = Editor { doc: d.clone(), ..Default::default() };
    e.bio_contract();
    match e.error {
        Some(err) => Err(err),
        None => Ok(e.doc),
    }
}
fn plain() {
    libs::reset_test_state();
}
fn r15() {
    libs::reset_test_state();
    crate::tests_r15_3::install();
}

/// The whole session for one pasted HELM. Returns the problems and a log
/// line per step.
fn session_of(name: &str, helm: &str, session: &dyn Fn(), log: &mut String) -> Vec<String> {
    let mut p = vec![];
    session();
    let mut e = Editor::default();
    if let Err(err) = e.paste_text(Cmd::PasteHelm, helm) {
        return vec![format!("{name}: paste: {err}")];
    }
    let d = e.doc.clone();
    let full = match built(helm) {
        Ok(b) => Some(b),
        Err(err) => {
            *log += &format!("{name}\tbuild\t{err}\n");
            None
        }
    };
    let f = formula(&d);
    let want_cip = full.as_ref().map(cip);
    if let Some(b) = &full {
        if formula(b) != f {
            p.push(format!("{name}: pasted {f} vs the HELM's build {}", formula(b)));
        }
    }
    let h = match copied(&d) {
        Ok(h) => h,
        Err(err) => return vec![format!("{name}: Copy As HELM: {err}")],
    };
    *log += &format!("{name}\tpaste\t{f}\t{h}\tmonomer form {}\n", monomer_form(&d));
    if let Ok(b) = built(&h) {
        if formula(&b) != f {
            p.push(format!("{name}: Copy As HELM {h} builds {}", formula(&b)));
        }
        if let Some(w) = &want_cip {
            if cip(&b) != *w {
                p.push(format!("{name}: Copy As HELM {h} builds centres {:?} vs {w:?}", cip(&b)));
            }
        }
    }
    // Every chain but a head-to-tail ring with an inline residue (drawn
    // atom by atom: R17-1 leaves rings to R17-5) is written in the monomer
    // form.
    let ring_inline = helm.contains("[*:") && helm.contains(":R1-") && helm.contains(":R2$");
    if !helm.contains('?') && !ring_inline && !monomer_form(&d) {
        p.push(format!("{name}: not written in the monomer form"));
    }
    for ext in ["cdxml", "cdx"] {
        let r = match through(&d, ext, session) {
            Ok(r) => r,
            Err(err) => {
                p.push(format!("{name} {ext}: {err}"));
                continue;
            }
        };
        let rh = copied(&r).unwrap_or_else(|e| format!("ERR {e}"));
        *log += &format!("{name}\t{ext}\t{}\t{rh}\n", formula(&r));
        if formula(&r) != f {
            p.push(format!("{name} {ext}: formula {} vs {f}", formula(&r)));
        }
        if rh != h {
            p.push(format!("{name} {ext}: HELM {rh} vs {h}"));
        }
        // Expand Residues (a drawing of atoms only has none to expand).
        if biopoly::chains(&r).is_empty() {
            *log += &format!("{name}\t{ext}\tdrawn as atoms\t{:?}\n", cip(&r));
            if let Some(w) = &want_cip {
                if cip(&r) != *w {
                    p.push(format!("{name} {ext}: centres {:?} vs the build's {w:?}", cip(&r)));
                }
            }
            continue;
        }
        let x = match expand(&r) {
            Ok(x) => x,
            Err(err) => {
                p.push(format!("{name} {ext}: expand: {err}"));
                continue;
            }
        };
        let xc = cip(&x);
        *log += &format!("{name}\t{ext} expanded\t{}\t{xc:?}\n", formula(&x));
        if formula(&x) != f {
            p.push(format!("{name} {ext}: expanded {} vs {f}", formula(&x)));
        }
        if let Some(w) = &want_cip {
            if xc != *w {
                p.push(format!("{name} {ext}: expanded centres {xc:?} vs the build's {w:?}"));
            }
        }
        // Contract Residues.
        let c = match contract(&x) {
            Ok(c) => c,
            Err(err) => {
                p.push(format!("{name} {ext}: contract: {err}"));
                continue;
            }
        };
        let ch = copied(&c).unwrap_or_else(|e| format!("ERR {e}"));
        *log += &format!("{name}\t{ext} contracted\t{}\t{ch}\n", formula(&c));
        if formula(&c) != f {
            p.push(format!("{name} {ext}: contracted {} vs {f}", formula(&c)));
        }
        match built(&ch) {
            Ok(b) if formula(&b) == f => {
                if let Some(w) = &want_cip {
                    if cip(&b) != *w {
                        p.push(format!("{name} {ext}: contracted HELM {ch} builds centres {:?} vs {w:?}", cip(&b)));
                    }
                }
            }
            Ok(b) => p.push(format!("{name} {ext}: contracted HELM {ch} builds {}", formula(&b))),
            // A BLOB has no structure: the HELM must be the paste's own.
            Err(_) if ch == h => {}
            Err(err) => p.push(format!("{name} {ext}: contracted HELM {ch}: {err}")),
        }
        // And the contracted drawing through the other file again.
        for ext2 in ["cdxml", "cdx"] {
            match through(&c, ext2, session) {
                Ok(r2) => {
                    if formula(&r2) != f {
                        p.push(format!("{name} {ext}→{ext2}: formula {} vs {f}", formula(&r2)));
                    }
                    let h2 = copied(&r2).unwrap_or_else(|e| format!("ERR {e}"));
                    if h2 != ch {
                        p.push(format!("{name} {ext}→{ext2}: HELM {h2} vs {ch}"));
                    }
                }
                Err(err) => p.push(format!("{name} {ext}→{ext2}: {err}")),
            }
        }
    }
    p
}

/// N-methyl and other inline residues among library, D and capped residues.
pub(crate) const INLINE: &[(&str, &str)] = &[
    ("nme_ala", "PEPTIDE1{A.[C[C@H](N(C)[*:1])C([*:2])=O].G}$$$$V2.0"),
    ("nme_d_leu", "PEPTIDE1{F.[CC(C)C[C@@H](N(C)[*:1])C([*:2])=O].K.G}$$$$V2.0"),
    ("sar_n_term", "PEPTIDE1{[CN([*:1])CC([*:2])=O].A.L}$$$$V2.0"),
    ("nme_c_term", "PEPTIDE1{A.L.[C[C@H](N(C)[*:1])C([*:2])=O]}$$$$V2.0"),
    ("capped_nme", "PEPTIDE1{[ac].A.[CC(C)C[C@H](N(C)[*:1])C([*:2])=O].[dA].[Aib].F.[am]}$$$$V2.0"),
    ("two_nme_phe", "PEPTIDE1{G.[CN([*:1])[C@@H](Cc1ccccc1)C([*:2])=O].V.[CN([*:1])[C@@H](Cc1ccccc1)C([*:2])=O].G}$$$$V2.0"),
    ("nme_disulfide", "PEPTIDE1{C.[C[C@H](N(C)[*:1])C([*:2])=O].G.C}$PEPTIDE1,PEPTIDE1,1:R3-4:R3$$$V2.0"),
    ("41h_inline", "PEPTIDE1{A.[CCC(CC)(N[*:1])C([*:2])=O].G}$$$$V2.0"),
    ("hyp_inline", "PEPTIDE1{G.[O[C@H]1C[C@@H](C([*:2])=O)N([*:1])C1].A}$$$$V2.0"),
    ("cyclic_nme", "PEPTIDE1{G.A.[C[C@H](N(C)[*:1])C([*:2])=O].F.L}$PEPTIDE1,PEPTIDE1,1:R1-5:R2$$$V2.0"),
];

/// Library chains a peptide chemist types (D residues, caps, bridges).
pub(crate) const LIBRARY: &[(&str, &str)] = &[
    ("caps_d", "PEPTIDE1{[ac].[dF].P.R.[dK].[am]}$$$$V2.0"),
    ("lactam", "PEPTIDE1{A.K.L.L.D.G}$PEPTIDE1,PEPTIDE1,2:R3-5:R3$$$V2.0"),
    ("aib_rich", "PEPTIDE1{[Aib].[Aib].L.[Aib].K}$$$$V2.0"),
    ("two_chains", "PEPTIDE1{G.I.V.E.Q.C.C.T.S.I.C.S.L.Y.Q.L.E.N.Y.C.N}|PEPTIDE2{F.V.N.Q.H.L.C.G.S.H.L.V.E.A.L.Y.L.V.C.G.E.R.G.F.F.Y.T.P.K.T}$PEPTIDE1,PEPTIDE2,7:R3-7:R3|PEPTIDE1,PEPTIDE2,20:R3-19:R3|PEPTIDE1,PEPTIDE1,6:R3-11:R3$$$V2.0"),
];

#[test]
fn peptide_chemist_inline_and_library_chains_keep_formula_and_stereo() {
    let mut log = String::new();
    let mut problems = vec![];
    for (name, helm) in INLINE.iter().chain(LIBRARY.iter()) {
        problems.extend(session_of(name, helm, &plain, &mut log));
    }
    if let Some(out) = std::env::var_os("V17_REPORT") {
        std::fs::write(PathBuf::from(out).join("peptides.txt"), format!("{log}\nproblems:\n{}\n", problems.join("\n"))).unwrap();
    }
    plain();
    assert!(problems.is_empty(), "{}\n{log}", problems.join("\n"));
}

/// Long modified strands: fixture 44 and a 20-mer gapmer.
#[test]
fn long_modified_strands_keep_formula_layout_and_helm() {
    let mut log = String::new();
    let mut problems = vec![];
    // Fixture 44's monomers come with the lead's file; the gapmer's are the
    // hand-written ones of tests_r15_3.
    let s44 = || {
        libs::reset_test_state();
        Doc::parse(&std::fs::read_to_string(authored().join("44_helm_modified_strand.cdxml")).unwrap(), "cdxml").unwrap();
    };
    let strands: [(&str, String, &dyn Fn()); 2] = [("44", crate::tests_r17_2::FIXTURE_44.to_string(), &s44), ("gapmer20", crate::tests_r17_2::gapmer(), &r15)];
    for (name, helm, session) in strands {
        problems.extend(session_of(name, &helm, session, &mut log));
        session();
        let mut e = Editor::default();
        e.paste_text(Cmd::PasteHelm, &helm).unwrap();
        let o = crate::strand_layout::overlaps(&e.doc);
        if !o.is_empty() {
            problems.push(format!("{name}: {} overlapping labels after paste", o.len()));
        }
        e.bio_clean_up();
        if !crate::strand_layout::overlaps(&e.doc).is_empty() {
            problems.push(format!("{name}: overlapping labels after Clean Up"));
        }
        for ext in ["cdxml", "cdx"] {
            let r = through(&e.doc, ext, session).unwrap();
            if !crate::strand_layout::overlaps(&r).is_empty() {
                problems.push(format!("{name} {ext}: overlapping labels after reopening"));
            }
        }
    }
    if let Some(out) = std::env::var_os("V17_REPORT") {
        std::fs::write(PathBuf::from(out).join("strands.txt"), format!("{log}\nproblems:\n{}\n", problems.join("\n"))).unwrap();
    }
    plain();
    assert!(problems.is_empty(), "{}\n{log}", problems.join("\n"));
}

/// Every HELM of fixture 42, in its fixture's session, through paste,
/// files, Expand and Contract.
#[test]
fn fixture_42_helms_expand_and_contract_after_their_files() {
    let Ok(text) = std::fs::read_to_string(authored().join("42_chemdraw_helm.txt")) else { return };
    let mut log = String::new();
    let mut problems = vec![];
    for l in text.lines().filter(|l| !l.starts_with('#') && !l.trim().is_empty()) {
        let v: Vec<&str> = l.split('\t').collect();
        let (name, mut helm) = (v[0].to_string(), v[1].to_string());
        if helm.contains("[BpZq]") {
            // The lead's user monomer: no structure exists outside the
            // lead's ChemDraw library (tests_verify16::run_row).
            helm = v[2].split('|').next().unwrap().to_string() + "$$$$V2.0";
        }
        let fixture = authored().join(format!("{name}.cdxml"));
        let session = move || {
            libs::reset_test_state();
            Doc::parse(&std::fs::read_to_string(&fixture).unwrap(), "cdxml").unwrap();
        };
        problems.extend(session_of(&name, &helm, &session, &mut log));
    }
    if let Some(out) = std::env::var_os("V17_REPORT") {
        std::fs::write(PathBuf::from(out).join("fixture42.txt"), format!("{log}\nproblems:\n{}\n", problems.join("\n"))).unwrap();
    }
    plain();
    assert!(problems.is_empty(), "{}\n{log}", problems.join("\n"));
}

/// A chain typed with the Monomer tool, `d` residues switched to D, and
/// `group` drawn on residue `on`.
fn typed_with(text: &str, d_residues: &[usize], on: usize, group: &str) -> Doc {
    let mut e = Editor { tool: crate::editor::Tool::Monomer, ..Default::default() };
    e.bio.set = 0;
    for c in text.chars() {
        assert!(e.hotkey_char(c), "{c}");
    }
    if !d_residues.is_empty() {
        let c = biopoly::chains(&e.doc)[0].clone();
        e.selection.atoms = d_residues.iter().map(|&k| c.residues[k]).collect();
        e.bio_switch_stereo();
        e.selection = Default::default();
    }
    let r = biopoly::chains(&e.doc)[0].residues[on];
    let p = e.doc.atoms[r].p + vec2(0., 30.);
    let g = e.doc.add(p, group);
    e.doc.link(r, g, 1);
    e.doc
}
fn labels(d: &Doc) -> Vec<String> {
    biopoly::chains(d).into_iter().next().map(|c| c.residues.iter().map(|&i| d.atoms[i].e.clone()).collect()).unwrap_or_default()
}

/// Substituted residues (Boc-Lys, methyl-Ile, tBu-Ser) with D residues,
/// saved and reopened first, then expanded and contracted.
#[test]
fn substituted_residues_expand_and_contract_through_files_with_stereo() {
    let mut problems = vec![];
    let mut log = String::new();
    for (text, ds, on, group) in [("AIG", vec![], 1, "C"), ("AKA", vec![0, 2], 1, "Boc"), ("GSF", vec![2], 1, "tBu"), ("FKLKA", vec![1], 3, "Boc"), ("VIV", vec![0], 1, "C")] {
        let name = format!("{text}{ds:?}+{group}@{on}");
        plain();
        let d = typed_with(text, &ds, on, group);
        let f = formula(&d);
        let names = labels(&d);
        // The same chain with nothing drawn: its expansion's centres.
        let bare = {
            let mut x = d.clone();
            let g = x.atoms.len() - 1;
            x.remove(vec![g]);
            expand(&x).map(|x| cip(&x))
        };
        for ext in ["cdxml", "cdx"] {
            let r = match through(&d, ext, &plain) {
                Ok(r) => r,
                Err(err) => {
                    problems.push(format!("{name} {ext}: {err}"));
                    continue;
                }
            };
            // A residue with drawn atoms is written as ChemDraw's inline
            // monomer (R17-1) and so reopens as that residue's atoms.
            if formula(&r) != f {
                problems.push(format!("{name} {ext}: reopened {} {:?} vs {f} {names:?}", formula(&r), labels(&r)));
            }
            log += &format!("{name}\t{ext} reopened\t{:?}\t{}\n", labels(&r), copied(&r).unwrap_or_default());
            let x = match expand(&r) {
                Ok(x) => x,
                Err(err) => {
                    problems.push(format!("{name} {ext}: expand: {err}"));
                    continue;
                }
            };
            let xc = cip(&x);
            log += &format!("{name}\t{ext}\t{f}\texpanded {} {xc:?}\tbare {bare:?}\n", formula(&x));
            if formula(&x) != f {
                problems.push(format!("{name} {ext}: expanded {} vs {f}", formula(&x)));
            }
            if xc.1 != 0 {
                problems.push(format!("{name} {ext}: {} undefined centres", xc.1));
            }
            if let Ok(b) = &bare {
                if xc.0.len() != b.0.len() {
                    problems.push(format!("{name} {ext}: {} centres vs {} without the group", xc.0.len(), b.0.len()));
                }
            }
            // Expanded, saved and reopened, then contracted.
            for ext2 in ["cdxml", "cdx"] {
                let x2 = through(&x, ext2, &plain).unwrap();
                if formula(&x2) != f || cip(&x2) != xc {
                    problems.push(format!("{name} {ext}→{ext2}: expanded drawing reopened {} {:?}", formula(&x2), cip(&x2)));
                }
                match contract(&x2) {
                    Ok(c) => {
                        if formula(&c) != f || (labels(&c) != names && labels(&c) != labels(&r)) {
                            problems.push(format!("{name} {ext}→{ext2}: contracted {:?} {} vs {names:?} {f}", labels(&c), formula(&c)));
                        }
                    }
                    Err(err) => problems.push(format!("{name} {ext}→{ext2}: contract: {err}")),
                }
            }
        }
    }
    if let Some(out) = std::env::var_os("V17_REPORT") {
        std::fs::write(PathBuf::from(out).join("substituted.txt"), format!("{log}\nproblems:\n{}\n", problems.join("\n"))).unwrap();
    }
    plain();
    assert!(problems.is_empty(), "{}\n{log}", problems.join("\n"));
}


/// A methyl drawn on an L-Ile label copies as an inline residue with Ile's
/// two centres (it copied, saved and reopened with none), and the file
/// reopens with them; a capped chain with an inline residue is written in
/// the monomer form (it was drawn atom by atom).
#[test]
fn drawn_atoms_on_a_label_keep_the_residues_configuration() {
    plain();
    let d = crate::tests_r17_1::methyl_on_ile();
    let h = copied(&d).unwrap();
    let inline = h.split('.').find(|m| m.contains("[*:")).unwrap();
    assert!(inline.matches('@').count() >= 2, "{h}");
    let b = built(&h).unwrap();
    assert_eq!(cip(&b), (vec!['S', 'S', 'S'], 0), "{h}");
    for ext in ["cdxml", "cdx"] {
        let r = through(&d, ext, &plain).unwrap();
        assert_eq!(copied(&r).unwrap(), h, "{ext}");
        let x = expand(&r).unwrap();
        assert_eq!(cip(&x), (vec!['S', 'S', 'S'], 0), "{ext}");
    }
    let capped = "PEPTIDE1{[ac].A.[CC(C)C[C@H](N(C)[*:1])C([*:2])=O].[dA].[Aib].F.[am]}$$$$V2.0";
    let d = crate::residue_lib::paste(capped, &Doc::default()).unwrap().0;
    assert!(biopoly::chains(&d).len() >= 2, "drawn as residues");
    assert!(monomer_form(&d));
    assert_eq!(copied(&d).unwrap().matches("[*:").count(), 2);
    plain();
}

/// Writes `index.txt` for the window check folder `BONDPAPER_CHECK_DIR`:
/// every CDXML/CDX pair read back in a fresh session, with its formula,
/// Copy As HELM and whether the CDXML is in ChemDraw 23's monomer-node form
/// (and whether the CDX reads as the same formula and HELM); other files
/// are listed by name. Run after the round-16/17 writers with
/// `BONDPAPER_CHECK_DIR=<dir> cargo test --release
/// tests_verify17::write_r17_check_index -- --ignored`.
#[test]
#[ignore]
fn write_r17_check_index() {
    let dir = PathBuf::from(std::env::var("BONDPAPER_CHECK_DIR").expect("BONDPAPER_CHECK_DIR"));
    let mut files: Vec<PathBuf> = vec![];
    let mut stack = vec![dir.clone()];
    while let Some(d) = stack.pop() {
        for e in std::fs::read_dir(&d).unwrap().flatten() {
            let p = e.path();
            if p.is_dir() {
                stack.push(p)
            } else {
                files.push(p)
            }
        }
    }
    files.sort();
    let rel = |p: &PathBuf| p.strip_prefix(&dir).unwrap().to_string_lossy().replace('\\', "/");
    let mut out = String::from("file\tformula\tCopy As HELM\tmonomer form\tCDX twin\n");
    for p in &files {
        let ext = p.extension().and_then(|e| e.to_str()).unwrap_or("").to_ascii_lowercase();
        let name = rel(p);
        if name == "index.txt" {
            continue;
        }
        match ext.as_str() {
            "cdxml" => {
                plain();
                let text = std::fs::read_to_string(p).unwrap();
                let form = text.contains(r#"NodeType="Monomer""#);
                let d = Doc::parse(&text, "cdxml").unwrap_or_else(|e| panic!("{name}: {e}"));
                let (f, h) = (formula(&d), copied(&d).unwrap_or_else(|e| format!("- ({e})")));
                // Verify-20: a drawing every export refuses (R20-1, a group
                // on a Pro inside a chain) has no formula to check: its
                // refused residue is written as label text only.
                let shown = if crate::residue_export::prepared(&d).is_err() { "-".to_string() } else { f.clone() };
                let twin = p.with_extension("cdx");
                let cdx = if twin.exists() {
                    plain();
                    let x = Doc::from_cdx(&std::fs::read(&twin).unwrap()).unwrap_or_else(|e| panic!("{name} cdx: {e}"));
                    let xh = copied(&x).unwrap_or_else(|e| format!("- ({e})"));
                    if formula(&x) == f && xh == h {
                        "same".to_string()
                    } else {
                        format!("DIFFERS: {} {xh}", formula(&x))
                    }
                } else {
                    "-".into()
                };
                out += &format!("{name}\t{shown}\t{h}\t{form}\t{cdx}\n");
            }
            "cdx" if p.with_extension("cdxml").exists() => {}
            _ => out += &format!("{name}\t-\t-\t-\t-\n"),
        }
    }
    plain();
    std::fs::write(dir.join("index.txt"), out).unwrap();
}
