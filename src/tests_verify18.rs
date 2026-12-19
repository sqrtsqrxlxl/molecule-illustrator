//! Verification after round 18: a peptide chemist's session end to end,
//! with the formula and the configuration checked at every step.
//!
//! - Protected peptides pasted from HELM with inline-SMILES residues
//!   (Lys(Boc), Lys(Fmoc), Asp(OtBu), Glu(OBn), Cys(Trt), Boc-Ala and
//!   Ala-OtBu at the ends), next to D, N-methyl and library residues.
//! - The same groups drawn on typed residue labels (R18-1).
//! - Head-to-tail rings with inline residues (N-methyl, Lys(Boc), D
//!   residues) and cyclic RNA/DNA (R18-2).
//!
//! Each goes paste → Copy As HELM (its full-atom build has the pasted
//! formula and centres) → CDXML and CDX in a fresh session (monomer form,
//! same HELM and formula) → Expand Residues (every centre as the build has
//! it) → Undo (the labels and HELM again) → Redo → Contract Residues (same
//! formula; its HELM builds the same centres) → Undo → Redo → files again.
//! `V18_REPORT=<dir>` writes `session.txt`.
use crate::biopoly;
use crate::commands::Cmd;
use crate::editor::Editor;
use crate::model::Doc;
use crate::tests_r7_3::{elements, hill};
use std::path::PathBuf;

fn plain() {
    crate::monomer_libs::reset_test_state();
}
fn formula(d: &Doc) -> String {
    hill(&elements(d))
}
fn built(helm: &str) -> Result<Doc, String> {
    crate::helm_build::structure(helm, crate::monomers::global())
}
fn copied(d: &Doc) -> Result<String, String> {
    let e = Editor { doc: d.clone(), ..Default::default() };
    e.copy_as_text(Cmd::CopyHelm)
}
fn cip(d: &Doc) -> (Vec<char>, usize) {
    let s = d.stereo();
    let mut v: Vec<char> = s.centres.iter().filter_map(|c| c.1).collect();
    v.sort_unstable();
    (v, s.centres.iter().filter(|c| c.1.is_none()).count())
}
fn monomer_form(d: &Doc) -> bool {
    let x = String::from_utf8_lossy(&crate::savefmt::encode(d, "cdxml", true, "").unwrap()).to_string();
    x.contains(r#"NodeType="Monomer""#) && !x.contains(r#"NodeType="Nickname""#)
}
fn through(d: &Doc, ext: &str) -> Result<Doc, String> {
    let bytes = crate::savefmt::encode(d, ext, true, "")?;
    plain();
    if ext == "cdx" {
        Doc::from_cdx(&bytes)
    } else {
        Doc::parse(&String::from_utf8_lossy(&bytes), ext)
    }
}
fn undo(e: &mut Editor) {
    e.exec(Cmd::Undo, &eframe::egui::Context::default());
}
fn redo(e: &mut Editor) {
    e.exec(Cmd::Redo, &eframe::egui::Context::default());
}

pub const LYS_BOC: &str = "[CC(C)(C)OC(=O)NCCCC[C@H](N[*:1])C([*:2])=O]";
pub const LYS_FMOC: &str = "[O=C(OCC1c2ccccc2-c2ccccc12)NCCCC[C@H](N[*:1])C([*:2])=O]";
pub const ASP_OTBU: &str = "[CC(C)(C)OC(=O)C[C@H](N[*:1])C([*:2])=O]";
pub const GLU_OBN: &str = "[O=C(OCc1ccccc1)CC[C@H](N[*:1])C([*:2])=O]";
pub const CYS_TRT: &str = "[C(SC[C@H](N[*:1])C([*:2])=O)(c1ccccc1)(c1ccccc1)c1ccccc1]";
pub const NME_ALA: &str = "[C[C@H](N(C)[*:1])C([*:2])=O]";
pub const NME_LEU: &str = "[CC(C)C[C@H](N(C)[*:1])C([*:2])=O]";
pub const BOC_ALA: &str = "[CC(C)(C)OC(=O)N[C@@H](C)C([*:2])=O]";
pub const ALA_OTBU: &str = "[CC(C)(C)OC(=O)[C@H](C)N[*:1]]";

/// HELM pastes: (name, HELM).
pub fn pasted() -> Vec<(&'static str, String)> {
    vec![
        ("boc_lys_d_ends", format!("PEPTIDE1{{[dA].{LYS_BOC}.[dA]}}$$$$V2.0")),
        ("fmoc_lys_nme_ala", format!("PEPTIDE1{{{NME_ALA}.{LYS_FMOC}.F}}$$$$V2.0")),
        ("asp_otbu", format!("PEPTIDE1{{A.{ASP_OTBU}.[dF].G}}$$$$V2.0")),
        ("glu_obn", format!("PEPTIDE1{{G.{GLU_OBN}.L}}$$$$V2.0")),
        ("cys_trt", format!("PEPTIDE1{{A.{CYS_TRT}.[dV]}}$$$$V2.0")),
        ("boc_ala_n_term", format!("PEPTIDE1{{{BOC_ALA}.F.G}}$$$$V2.0")),
        ("ala_otbu_c_term", format!("PEPTIDE1{{G.F.{ALA_OTBU}}}$$$$V2.0")),
        ("fully_protected", format!("PEPTIDE1{{{BOC_ALA}.{LYS_BOC}.[dF].{NME_LEU}.{ASP_OTBU}.{CYS_TRT}.{ALA_OTBU}}}$$$$V2.0")),
        ("cyclic_nme_leu", format!("PEPTIDE1{{G.{NME_LEU}.A.F.L}}$PEPTIDE1,PEPTIDE1,1:R1-5:R2$$$V2.0")),
        ("cyclic_boc_d_nme", format!("PEPTIDE1{{G.{LYS_BOC}.[dF].{NME_ALA}.L}}$PEPTIDE1,PEPTIDE1,1:R1-5:R2$$$V2.0")),
        ("cyclic_two_inline_d", format!("PEPTIDE1{{{NME_ALA}.[dV].{ASP_OTBU}.L.[dA].G}}$PEPTIDE1,PEPTIDE1,1:R1-6:R2$$$V2.0")),
        ("cyclic_rna_2", "RNA1{R(A)P.R(C)P}$RNA1,RNA1,1:R1-6:R2$$$V2.0".into()),
        ("cyclic_rna_3", "RNA1{R(A)P.R(C)P.R(G)P}$RNA1,RNA1,1:R1-9:R2$$$V2.0".into()),
        ("cyclic_dna_4", "RNA1{[dR](A)P.[dR](C)P.[dR](G)P.[dR](T)P}$RNA1,RNA1,1:R1-12:R2$$$V2.0".into()),
    ]
}

/// Groups drawn on typed residue labels: (text, D residues, residue, group).
pub fn drawn() -> Vec<(&'static str, Vec<usize>, usize, &'static str)> {
    vec![
        ("AKA", vec![0, 2], 1, "Boc"),
        ("FKLKA", vec![1], 3, "Boc"),
        ("AKA", vec![], 1, "Fmoc"),
        ("ADA", vec![0], 1, "tBu"),
        ("AEA", vec![2], 1, "Bn"),
        ("ACA", vec![], 1, "Trt"),
        ("GKFDA", vec![2], 1, "Boc"),
    ]
}

/// The whole session for one drawing. Returns the problems.
fn session(name: &str, d: &Doc, log: &mut String) -> Vec<String> {
    let mut p = vec![];
    let f = formula(d);
    let h = match copied(d) {
        Ok(h) => h,
        Err(err) => return vec![format!("{name}: Copy As HELM: {err}")],
    };
    let b = match built(&h) {
        Ok(b) => b,
        Err(err) => return vec![format!("{name}: {h} builds nothing: {err}")],
    };
    let want = cip(&b);
    *log += &format!("{name}\tpaste\t{f}\t{h}\tmonomer form {}\tcentres {want:?}\n", monomer_form(d));
    if formula(&b) != f {
        p.push(format!("{name}: Copy As HELM {h} builds {} vs {f}", formula(&b)));
    }
    if want.1 != 0 {
        p.push(format!("{name}: {} undefined centres in the build of {h}", want.1));
    }
    if !monomer_form(d) {
        p.push(format!("{name}: not written in the monomer form"));
    }
    for ext in ["cdxml", "cdx"] {
        let r = match through(d, ext) {
            Ok(r) => r,
            Err(err) => {
                p.push(format!("{name} {ext}: {err}"));
                continue;
            }
        };
        let rh = copied(&r).unwrap_or_else(|e| format!("ERR {e}"));
        *log += &format!("{name}\t{ext}\t{}\t{rh}\tmonomer form {}\n", formula(&r), monomer_form(&r));
        if formula(&r) != f {
            p.push(format!("{name} {ext}: formula {} vs {f}", formula(&r)));
        }
        if rh != h {
            p.push(format!("{name} {ext}: HELM {rh} vs {h}"));
        }
        if !monomer_form(&r) {
            p.push(format!("{name} {ext}: the reopened drawing is not written in the monomer form"));
        }
        if biopoly::chains(&r).is_empty() {
            p.push(format!("{name} {ext}: reopened as atoms"));
            continue;
        }
        let mut e = Editor { doc: r.clone(), ..Default::default() };
        e.selection.atoms = (0..e.doc.atoms.len()).collect();
        e.bio_expand();
        if let Some(err) = e.error.take() {
            p.push(format!("{name} {ext}: expand: {err}"));
            continue;
        }
        let x = e.doc.clone();
        *log += &format!("{name}\t{ext} expanded\t{}\t{:?}\n", formula(&x), cip(&x));
        if formula(&x) != f {
            p.push(format!("{name} {ext}: expanded {} vs {f}", formula(&x)));
        }
        if cip(&x) != want {
            p.push(format!("{name} {ext}: expanded centres {:?} vs {want:?}", cip(&x)));
        }
        undo(&mut e);
        let uh = copied(&e.doc).unwrap_or_else(|e| format!("ERR {e}"));
        if formula(&e.doc) != f || uh != h {
            p.push(format!("{name} {ext}: undo expand gives {} {uh}", formula(&e.doc)));
        }
        redo(&mut e);
        if formula(&e.doc) != f || cip(&e.doc) != want || e.doc.atoms.len() != x.atoms.len() {
            p.push(format!("{name} {ext}: redo expand gives {} {:?}", formula(&e.doc), cip(&e.doc)));
        }
        e.selection = Default::default();
        e.bio_contract();
        if let Some(err) = e.error.take() {
            p.push(format!("{name} {ext}: contract: {err}"));
            continue;
        }
        let c = e.doc.clone();
        let ch = copied(&c).unwrap_or_else(|e| format!("ERR {e}"));
        *log += &format!("{name}\t{ext} contracted\t{}\t{ch}\tmonomer form {}\n", formula(&c), monomer_form(&c));
        if formula(&c) != f {
            p.push(format!("{name} {ext}: contracted {} vs {f}", formula(&c)));
        }
        match built(&ch) {
            Ok(cb) => {
                if formula(&cb) != f || cip(&cb) != want {
                    p.push(format!("{name} {ext}: contracted HELM {ch} builds {} {:?} vs {f} {want:?}", formula(&cb), cip(&cb)));
                }
            }
            Err(err) => p.push(format!("{name} {ext}: contracted HELM {ch}: {err}")),
        }
        if !monomer_form(&c) {
            p.push(format!("{name} {ext}: contracted drawing is not written in the monomer form"));
        }
        undo(&mut e);
        if formula(&e.doc) != f || cip(&e.doc) != want || e.doc.atoms.len() != x.atoms.len() {
            p.push(format!("{name} {ext}: undo contract gives {} {:?}", formula(&e.doc), cip(&e.doc)));
        }
        redo(&mut e);
        if copied(&e.doc).ok().as_deref() != Some(ch.as_str()) {
            p.push(format!("{name} {ext}: redo contract gives {:?}", copied(&e.doc)));
        }
        for ext2 in ["cdxml", "cdx"] {
            match through(&c, ext2) {
                Ok(r2) => {
                    let h2 = copied(&r2).unwrap_or_else(|e| format!("ERR {e}"));
                    if formula(&r2) != f || h2 != ch {
                        p.push(format!("{name} {ext}→{ext2}: {} {h2} vs {f} {ch}", formula(&r2)));
                    }
                }
                Err(err) => p.push(format!("{name} {ext}→{ext2}: {err}")),
            }
        }
    }
    p
}

#[test]
fn peptide_chemist_protected_cyclic_and_ring_strand_sessions() {
    let mut log = String::new();
    let mut problems = vec![];
    for (name, helm) in pasted() {
        plain();
        let mut e = Editor::default();
        if let Err(err) = e.paste_text(Cmd::PasteHelm, &helm) {
            problems.push(format!("{name}: paste: {err}"));
            continue;
        }
        if biopoly::chains(&e.doc).is_empty() {
            problems.push(format!("{name}: pasted as atoms"));
        }
        let full = built(&helm).unwrap();
        if formula(&e.doc) != formula(&full) {
            problems.push(format!("{name}: pasted {} vs the HELM's build {}", formula(&e.doc), formula(&full)));
        }
        if let Ok(h) = copied(&e.doc) {
            if let Ok(b) = built(&h) {
                if cip(&b) != cip(&full) {
                    problems.push(format!("{name}: Copy As HELM {h} builds centres {:?} vs the paste's {:?}", cip(&b), cip(&full)));
                }
            }
        }
        let d = e.doc.clone();
        problems.extend(session(name, &d, &mut log));
    }
    for (text, ds, on, group) in drawn() {
        plain();
        let name = format!("drawn_{text}{ds:?}+{group}@{on}");
        let d = crate::tests_r18_1::typed_with(text, &ds, on, group);
        problems.extend(session(&name, &d, &mut log));
    }
    plain();
    if let Some(out) = std::env::var_os("V18_REPORT") {
        std::fs::write(PathBuf::from(out).join("session.txt"), format!("{log}\nproblems:\n{}\n", problems.join("\n"))).unwrap();
    }
    assert!(problems.is_empty(), "{}", problems.join("\n"));
}

/// The round-18 check files the window session needs besides the R16-R18
/// writers: the 20-mer gapmer of `tests_r17_2`, an `AKA` chain with Boc on
/// Lys and D-Ala ends, a cyclic peptide with an inline N-methyl residue and
/// the protected HELM pastes above. Run with `BONDPAPER_CHECK_DIR=<dir>
/// cargo test --release tests_verify18::write_verify18_check_files --
/// --ignored`, then `tests_verify17::write_r17_check_index` for `index.txt`.
#[test]
#[ignore]
fn write_verify18_check_files() {
    let dir = PathBuf::from(std::env::var("BONDPAPER_CHECK_DIR").expect("BONDPAPER_CHECK_DIR"));
    std::fs::create_dir_all(&dir).unwrap();
    let save = |name: &str, d: &Doc| {
        for ext in ["cdxml", "cdx"] {
            std::fs::write(dir.join(format!("{name}.{ext}")), crate::savefmt::encode(d, ext, true, "").unwrap()).unwrap();
        }
    };
    plain();
    crate::tests_r15_3::install();
    let mut e = Editor::default();
    e.paste_text(Cmd::PasteHelm, &crate::tests_r17_2::gapmer()).unwrap();
    save("gapmer20", &e.doc);
    plain();
    save("aka_boc_d_ends", &crate::tests_r18_1::typed_with("AKA", &[0, 2], 1, "Boc"));
    for (name, helm) in pasted() {
        plain();
        let mut e = Editor::default();
        e.paste_text(Cmd::PasteHelm, &helm).unwrap();
        save(&format!("v18_{name}"), &e.doc);
    }
    plain();
}

/// Verify-18 fix: two inline-SMILES residues side by side (an N-methyl
/// residue before Lys(Fmoc), Boc-Ala before Lys(Boc), two N-methyl
/// residues) were drawn atom by atom on Paste Special ▸ HELM, and Copy As
/// HELM of that drawing said "Not a biopolymer" (`helm_read::inline_residue`
/// wanted a library residue on every side; `inline_chain::paste` grafted the
/// second residue onto the first one's placeholder). Now they paste as
/// residues, copy as the same monomers, and are written in the monomer form
/// with one inline node each. A chain of inline residues only (no residue
/// label to draw, so drawn as atoms) copies as HELM too: a piece with a
/// peptide bond between amino acids' backbones on both sides is a residue
/// whatever its neighbours are.
#[test]
fn adjacent_inline_residues_paste_copy_and_save() {
    let cases = [
        format!("PEPTIDE1{{{NME_ALA}.{LYS_FMOC}.F}}$$$$V2.0"),
        format!("PEPTIDE1{{G.{NME_ALA}.{LYS_FMOC}.F}}$$$$V2.0"),
        format!("PEPTIDE1{{G.{NME_ALA}.{NME_LEU}.F}}$$$$V2.0"),
        format!("PEPTIDE1{{{BOC_ALA}.{LYS_BOC}.F}}$$$$V2.0"),
        format!("PEPTIDE1{{A.{LYS_BOC}.{ASP_OTBU}.{GLU_OBN}.G}}$$$$V2.0"),
        format!("PEPTIDE1{{G.{NME_ALA}.{NME_LEU}.F.L}}$PEPTIDE1,PEPTIDE1,1:R1-5:R2$$$V2.0"),
        // Inline residues only (fuzz seed 287).
        format!("PEPTIDE1{{{NME_LEU}.{ASP_OTBU}.{ASP_OTBU}}}$$$$V2.0"),
    ];
    for h in cases {
        plain();
        let full = built(&h).unwrap();
        let d = crate::residue_lib::paste(&h, &Doc::default()).unwrap().0;
        let labels = crate::helm::Helm::parse(&h).unwrap().polymers[0].expanded(100).unwrap().iter().any(|e| !crate::inline_chain::is_inline_id(&e.id));
        assert_eq!(!biopoly::chains(&d).is_empty(), labels, "{h}: drawn as atoms");
        assert_eq!(formula(&d), formula(&full), "{h}");
        let c = copied(&d).unwrap_or_else(|e| panic!("{h}: {e}"));
        let units = |t: &str| -> Vec<bool> { crate::helm::Helm::parse(t).unwrap().polymers[0].expanded(100).unwrap().iter().map(|e| crate::inline_chain::is_inline_id(&e.id)).collect() };
        let (ours, theirs) = (units(&c), units(&h));
        assert_eq!(ours.len(), theirs.len(), "{h}: {c}");
        assert_eq!(ours.iter().filter(|x| **x).count(), theirs.iter().filter(|x| **x).count(), "{h}: {c}");
        let b = built(&c).unwrap();
        assert_eq!((formula(&b), cip(&b)), (formula(&full), cip(&full)), "{h}: {c}");
        if labels {
            let xml = String::from_utf8(crate::savefmt::encode(&d, "cdxml", true, "").unwrap()).unwrap();
            assert!(monomer_form(&d), "{h}: text-label form");
            assert_eq!(crate::tests_r17_1::inline_skeleton(&xml).len(), theirs.iter().filter(|x| **x).count(), "{h}");
        }
        for ext in ["cdxml", "cdx"] {
            let r = through(&d, ext).unwrap();
            assert_eq!(copied(&r).unwrap(), c, "{h} ({ext})");
            assert_eq!(formula(&r), formula(&full), "{h} ({ext})");
        }
    }
    plain();
}

/// Random chains of library, D and inline residues (protected and
/// N-methyl, side by side or not, open or head-to-tail): the paste is the
/// HELM's molecule, Copy As HELM builds the same formula and centres, and
/// CDXML and CDX read back as the same HELM (`FUZZ_V18` rounds, default 30).
#[test]
fn random_protected_chains_round_trip() {
    let rounds: u64 = std::env::var("FUZZ_V18").ok().and_then(|v| v.parse().ok()).unwrap_or(30);
    let pool: Vec<String> = ["A", "G", "F", "L", "K", "[dA]", "[dF]", "P", "S", "[Aib]", LYS_BOC, LYS_FMOC, ASP_OTBU, GLU_OBN, CYS_TRT, NME_ALA, NME_LEU].iter().map(|s| s.to_string()).collect();
    let mut seed = 0x9e37_79b9_7f4a_7c15u64;
    let mut next = |n: usize| {
        seed ^= seed << 13;
        seed ^= seed >> 7;
        seed ^= seed << 17;
        (seed % n as u64) as usize
    };
    let mut problems = vec![];
    for round in 0..rounds {
        let len = 3 + next(5);
        let units: Vec<String> = (0..len).map(|_| pool[next(pool.len())].clone()).collect();
        let ring = next(3) == 0;
        let h = if ring { format!("PEPTIDE1{{{}}}$PEPTIDE1,PEPTIDE1,1:R1-{len}:R2$$$V2.0", units.join(".")) } else { format!("PEPTIDE1{{{}}}$$$$V2.0", units.join(".")) };
        plain();
        let Ok(full) = built(&h) else { continue };
        let Ok((d, _)) = crate::residue_lib::paste(&h, &Doc::default()) else {
            problems.push(format!("{round}: {h}: paste refused"));
            continue;
        };
        if formula(&d) != formula(&full) {
            problems.push(format!("{round}: {h}: pasted {} vs {}", formula(&d), formula(&full)));
            continue;
        }
        let c = match copied(&d) {
            Ok(c) => c,
            Err(e) => {
                problems.push(format!("{round}: {h}: Copy As HELM {e}"));
                continue;
            }
        };
        match built(&c) {
            Ok(b) if formula(&b) == formula(&full) && cip(&b) == cip(&full) => {}
            Ok(b) => problems.push(format!("{round}: {h}: {c} builds {} {:?} vs {:?}", formula(&b), cip(&b), cip(&full))),
            Err(e) => problems.push(format!("{round}: {h}: {c}: {e}")),
        }
        for ext in ["cdxml", "cdx"] {
            match through(&d, ext) {
                Ok(r) => {
                    let rh = copied(&r).unwrap_or_else(|e| format!("ERR {e}"));
                    if rh != c || formula(&r) != formula(&full) {
                        problems.push(format!("{round}: {h} ({ext}): {} {rh} vs {c}", formula(&r)));
                    }
                }
                Err(e) => problems.push(format!("{round}: {h} ({ext}): {e}")),
            }
        }
    }
    plain();
    assert!(problems.is_empty(), "{}", problems.join("\n"));
}

/// Verify-18 fix (found by `FUZZ_R17_1=300`, round 125): a methyl drawn on
/// the only library residue between two inline residues makes every residue
/// inline. Such a chain was written as monomer nodes, read back as atoms
/// (no residue label is left to draw) and written as atoms the second
/// time; now it keeps the atoms from the first save, and both files read
/// back as the same HELM and formula.
#[test]
fn a_chain_of_inline_residues_only_keeps_one_form() {
    plain();
    let helm = "PEPTIDE1{[CCC(CC)(N[*:1])C([*:2])=O].Y.[CC(C)C[C@@H](N(C)[*:1])C([*:2])=O]}$$$$V2.0";
    let (mut d, _) = crate::residue_lib::paste(helm, &Doc::default()).unwrap();
    let y = d.atoms.iter().position(|a| a.e == "Tyr").unwrap();
    let p = d.atoms[y].p;
    let m = d.add(p + eframe::egui::vec2(0., -20.), "C");
    d.link(y, m, 1);
    let want = copied(&d).unwrap();
    assert_eq!(want.matches("[*:").count(), 4, "{want}");
    let xml = d.cdxml();
    for (ext, back) in [("cdxml", Doc::parse(&xml, "cdxml").unwrap()), ("cdx", Doc::from_cdx(&d.to_cdx().unwrap()).unwrap())] {
        assert_eq!(copied(&back).unwrap(), want, "{ext}");
        assert_eq!(formula(&back), formula(&d), "{ext}");
        assert_eq!(back.cdxml().contains(r#"NodeType="Monomer""#), xml.contains(r#"NodeType="Monomer""#), "{ext} saved again");
    }
    // One library residue left: monomer form as before.
    plain();
    let (d, _) = crate::residue_lib::paste(helm, &Doc::default()).unwrap();
    assert!(monomer_form(&d));
}
