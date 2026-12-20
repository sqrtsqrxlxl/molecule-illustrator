//! Verification after round 20: a medicinal and peptide chemist's session
//! with the configuration (InChI, stereo layers included) checked at every
//! step.
//!
//! Small molecules (ring cis/trans without R/S, inositols, sulfoxides,
//! deuterated drugs) go paste SMILES → Copy As SMILES / MOL V2000 / MOL
//! V3000 / InChI / CML → CDXML and CDX in a fresh session → Clean Up (all,
//! then part of the drawing) → Undo → both files again. Cyclic peptides and
//! a chain with an inline trans-4-hydroxycyclohexylalanine go paste HELM →
//! Copy As HELM → every export → CDXML and CDX in a fresh session → Expand
//! Residues → Clean Up → Undo → Contract Residues → Undo → Redo → both
//! files again. `V20_REPORT=<dir>` writes `session20.txt` and, for
//! ChemScript, `exports/` with `want.tsv` (as verify-19).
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
    Editor { doc: d.clone(), ..Default::default() }.copy_as_text(Cmd::CopyHelm)
}
fn inchi(d: &Doc) -> String {
    crate::inchi::inchi(d).unwrap_or_else(|e| format!("ERR {e}"))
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
fn ctx() -> eframe::egui::Context {
    eframe::egui::Context::default()
}

/// trans-4-hydroxycyclohexyl-L-alanine as an inline residue.
pub const HCHA: &str = "[[*:1]N[C@@H](C[C@H]1CC[C@H](O)CC1)C([*:2])=O]";

/// The small molecules of the session: (name, SMILES).
pub fn molecules() -> Vec<(&'static str, &'static str)> {
    vec![
        ("trans_14_dimethylcyclohexane", "C[C@H]1CC[C@H](C)CC1"),
        ("cis_14_dimethylcyclohexane", "C[C@H]1CC[C@@H](C)CC1"),
        ("cis_12_cyclohexanediol", "O[C@H]1CCCC[C@H]1O"),
        ("trans_4_tbu_cyclohexanol", "CC(C)(C)[C@H]1CC[C@H](O)CC1"),
        ("tranexamic_acid", "NC[C@H]1CC[C@@H](CC1)C(O)=O"),
        ("cis_13_dimethylcyclobutane", "C[C@H]1C[C@@H](C)C1"),
        ("myo_inositol", "O[C@H]1[C@H](O)[C@@H](O)[C@H](O)[C@@H](O)[C@@H]1O"),
        ("scyllo_inositol", "O[C@H]1[C@@H](O)[C@H](O)[C@@H](O)[C@H](O)[C@@H]1O"),
        ("inositol_3_phosphate", "O[C@H]1[C@H](O)[C@@H](O)[C@H](OP(O)(O)=O)[C@@H](O)[C@@H]1O"),
        ("omeprazole_enantiomer", "COc1ccc2[nH]c(nc2c1)[S@@](=O)Cc1ncc(C)c(OC)c1C"),
        ("modafinil_enantiomer", "NC(=O)C[S@@](=O)C(c1ccccc1)c1ccccc1"),
        ("methyl_p_tolyl_sulfoxide", "C[S@](=O)c1ccc(C)cc1"),
        ("ring_sulfoxide", "C[C@H]1CC[S@](=O)C1"),
        ("deutetrabenazine", "[2H]C([2H])([2H])Oc1cc2CCN3C[C@@H](CC(C)C)C(=O)C[C@@H]3c2cc1OC([2H])([2H])[2H]"),
        ("d3_methyl_amide", "O=C(NC([2H])([2H])[2H])c1ccc(cc1)[C@@H](C)N"),
        ("chd_centre", "[2H][C@@H](C)c1ccc(O)cc1"),
        ("d_ring_cis_trans", "C[C@H]1CC[C@@H]([2H])CC1"),
        ("tamoxifen_z", "CC/C(=C(\\c1ccccc1)c1ccc(OCCN(C)C)cc1)c1ccccc1"),
        ("ephedrine", "CN[C@@H](C)[C@H](O)c1ccccc1"),
    ]
}

/// The peptides of the session: (name, HELM).
pub fn peptides() -> Vec<(&'static str, String)> {
    vec![
        ("cyclic_decapeptide", "PEPTIDE1{V.K.L.[dF].P.V.K.L.[dF].P}$PEPTIDE1,PEPTIDE1,1:R1-10:R2$$$V2.0".into()),
        ("hcha_chain", format!("PEPTIDE1{{A.{HCHA}.L.[dF].K}}$$$$V2.0")),
        ("hcha_capped", format!("PEPTIDE1{{[ac].{HCHA}.G.[dA].[am]}}$$$$V2.0")),
        ("cyclic_hcha", format!("PEPTIDE1{{G.{HCHA}.[dL].F.P}}$PEPTIDE1,PEPTIDE1,1:R1-5:R2$$$V2.0")),
        ("disulfide_hcha", format!("PEPTIDE1{{C.{HCHA}.G.F.C}}$PEPTIDE1,PEPTIDE1,1:R3-5:R3$$$V2.0")),
    ]
}

/// Every export of `d` must read back as `want`.
fn exports_equal(name: &str, step: &str, d: &Doc, want: &str, p: &mut Vec<String>) {
    for (how, got) in crate::tests_r19_p::exports(d) {
        match got {
            Ok(g) if g == want => {}
            Ok(g) => p.push(format!("{name} {step}: {how} {g} vs {want}")),
            Err(e) => p.push(format!("{name} {step}: {how}: {e}")),
        }
    }
}

/// With `V20_REPORT`, the exports of `d` as files for ChemScript.
fn export_files(name: &str, step: &str, d: &Doc, want: &str) {
    let Some(out) = std::env::var_os("V20_REPORT") else { return };
    let dir = PathBuf::from(out).join("exports");
    std::fs::create_dir_all(&dir).unwrap();
    let base = format!("{name}.{step}").replace(['[', ']', ' ', ','], "_");
    let e = Editor { doc: d.clone(), ..Default::default() };
    let mut written = vec![];
    for (ext, text) in [("smi", e.copy_as_text(Cmd::CopySmiles)), ("mol", e.copy_as_text(Cmd::CopyMolfile)), ("v3k.mol", e.copy_as_text(Cmd::CopyMolV3000))] {
        if let Ok(t) = text {
            std::fs::write(dir.join(format!("{base}.{ext}")), t).unwrap();
            written.push(ext);
        }
    }
    for ext in ["cdxml", "cdx"] {
        if let Ok(b) = crate::savefmt::encode(d, ext, true, "") {
            std::fs::write(dir.join(format!("{base}.{ext}")), b).unwrap();
            written.push(ext);
        }
    }
    use std::io::Write;
    let mut f = std::fs::OpenOptions::new().create(true).append(true).open(dir.join("want.tsv")).unwrap();
    writeln!(f, "{base}\t{want}\t{}", written.join(",")).unwrap();
}

/// Clean Up on the whole drawing, then on every other atom, each undone:
/// the configuration never changes.
fn clean_ups(name: &str, step: &str, d: &Doc, want: &str, p: &mut Vec<String>) {
    let mut e = Editor { doc: d.clone(), ..Default::default() };
    for (how, sel) in [("all", vec![]), ("part", (0..d.atoms.len()).step_by(2).collect::<Vec<_>>())] {
        e.selection.atoms = sel;
        e.exec(Cmd::CleanUpStructure, &ctx());
        if let Some(err) = e.error.take() {
            p.push(format!("{name} {step}: Clean Up {how}: {err}"));
            continue;
        }
        if inchi(&e.doc) != want {
            p.push(format!("{name} {step}: Clean Up {how}: {} vs {want}", inchi(&e.doc)));
        }
        exports_equal(name, &format!("{step} clean up {how}"), &e.doc, want, p);
        for ext in ["cdxml", "cdx"] {
            match through(&e.doc, ext) {
                Ok(r) if inchi(&r) == want => {}
                Ok(r) => p.push(format!("{name} {step}: Clean Up {how} → {ext}: {}", inchi(&r))),
                Err(err) => p.push(format!("{name} {step}: Clean Up {how} → {ext}: {err}")),
            }
        }
        e.exec(Cmd::Undo, &ctx());
        if inchi(&e.doc) != want || e.doc.atoms.len() != d.atoms.len() {
            p.push(format!("{name} {step}: undo Clean Up {how}: {}", inchi(&e.doc)));
        }
    }
}

fn small_molecule(name: &str, smi: &str, log: &mut String) -> Vec<String> {
    let mut p = vec![];
    plain();
    let mut e = Editor::default();
    if let Err(err) = e.paste_text(Cmd::PasteSmiles, smi) {
        return vec![format!("{name}: paste: {err}")];
    }
    let want = inchi(&Doc::from_smiles(smi).unwrap());
    let d = e.doc.clone();
    *log += &format!("{name}\t{smi}\t{want}\n");
    if want.contains('?') || want.starts_with("ERR") {
        p.push(format!("{name}: {want}"));
    }
    if inchi(&d) != want {
        p.push(format!("{name}: pasted {} vs {want}", inchi(&d)));
    }
    exports_equal(name, "paste", &d, &want, &mut p);
    export_files(name, "paste", &d, &want);
    clean_ups(name, "paste", &d, &want, &mut p);
    for ext in ["cdxml", "cdx"] {
        let r = match through(&d, ext) {
            Ok(r) => r,
            Err(err) => {
                p.push(format!("{name} {ext}: {err}"));
                continue;
            }
        };
        if inchi(&r) != want {
            p.push(format!("{name} {ext}: {} vs {want}", inchi(&r)));
        }
        exports_equal(name, ext, &r, &want, &mut p);
        clean_ups(name, ext, &r, &want, &mut p);
        if ext == "cdx" {
            export_files(name, "reopened", &r, &want);
        }
    }
    p
}

fn peptide(name: &str, helm: &str, log: &mut String) -> Vec<String> {
    let mut p = vec![];
    plain();
    let mut e = Editor::default();
    if let Err(err) = e.paste_text(Cmd::PasteHelm, helm) {
        return vec![format!("{name}: paste: {err}")];
    }
    let d = e.doc.clone();
    if biopoly::chains(&d).is_empty() {
        p.push(format!("{name}: pasted as atoms"));
    }
    let full = match built(helm) {
        Ok(b) => b,
        Err(err) => return vec![format!("{name}: {err}")],
    };
    let want = inchi(&full);
    let f = formula(&full);
    let h = match copied(&d) {
        Ok(h) => h,
        Err(err) => return vec![format!("{name}: Copy As HELM: {err}")],
    };
    *log += &format!("{name}\tpaste\t{}\t{h}\t{want}\n", formula(&d));
    if want.contains('?') {
        p.push(format!("{name}: undefined centres in the build: {want}"));
    }
    if formula(&d) != f {
        p.push(format!("{name}: pasted {} vs {f}", formula(&d)));
    }
    match built(&h) {
        Ok(b) if inchi(&b) == want => {}
        Ok(b) => p.push(format!("{name}: Copy As HELM {h} builds {}", inchi(&b))),
        Err(err) => p.push(format!("{name}: Copy As HELM {h}: {err}")),
    }
    exports_equal(name, "paste", &d, &want, &mut p);
    export_files(name, "paste", &d, &want);
    for ext in ["cdxml", "cdx"] {
        let r = match through(&d, ext) {
            Ok(r) => r,
            Err(err) => {
                p.push(format!("{name} {ext}: {err}"));
                continue;
            }
        };
        let rh = copied(&r).unwrap_or_else(|e| format!("ERR {e}"));
        *log += &format!("{name}\t{ext}\t{}\t{rh}\n", formula(&r));
        if formula(&r) != f || rh != h {
            p.push(format!("{name} {ext}: {} {rh} vs {f} {h}", formula(&r)));
        }
        exports_equal(name, ext, &r, &want, &mut p);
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
        if inchi(&x) != want {
            p.push(format!("{name} {ext}: expanded {} vs {want}", inchi(&x)));
        }
        let (l, c) = (crate::tests_r20_1::longest(&x), crate::tests_r20_1::closest(&x));
        *log += &format!("{name}\t{ext} expanded\tlongest {l:.2} closest {c:.2}\n");
        if l > 1.6 || c < 0.5 {
            p.push(format!("{name} {ext}: expanded layout longest {l:.2} closest {c:.2}"));
        }
        exports_equal(name, &format!("{ext} expanded"), &x, &want, &mut p);
        if ext == "cdx" {
            export_files(name, "expanded", &x, &want);
        }
        clean_ups(name, &format!("{ext} expanded"), &x, &want, &mut p);
        e.selection = Default::default();
        e.bio_contract();
        if let Some(err) = e.error.take() {
            p.push(format!("{name} {ext}: contract: {err}"));
            continue;
        }
        let c = e.doc.clone();
        let ch = copied(&c).unwrap_or_else(|e| format!("ERR {e}"));
        *log += &format!("{name}\t{ext} contracted\t{}\t{ch}\n", formula(&c));
        match built(&ch) {
            Ok(cb) if inchi(&cb) == want => {}
            Ok(cb) => p.push(format!("{name} {ext}: contracted HELM {ch} builds {}", inchi(&cb))),
            Err(err) => p.push(format!("{name} {ext}: contracted HELM {ch}: {err}")),
        }
        exports_equal(name, &format!("{ext} contracted"), &c, &want, &mut p);
        e.exec(Cmd::Undo, &ctx());
        if inchi(&e.doc) != want || e.doc.atoms.len() != x.atoms.len() {
            p.push(format!("{name} {ext}: undo contract gives {}", inchi(&e.doc)));
        }
        e.exec(Cmd::Redo, &ctx());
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
                    exports_equal(name, &format!("{ext} contracted → {ext2}"), &r2, &want, &mut p);
                }
                Err(err) => p.push(format!("{name} {ext}→{ext2}: {err}")),
            }
        }
    }
    p
}

#[test]
fn medicinal_and_peptide_chemist_session() {
    let mut log = String::new();
    let mut problems = vec![];
    if let Some(out) = std::env::var_os("V20_REPORT") {
        let _ = std::fs::remove_dir_all(PathBuf::from(out).join("exports"));
    }
    for (name, smi) in molecules() {
        problems.extend(small_molecule(name, smi, &mut log));
    }
    for (name, helm) in peptides() {
        problems.extend(peptide(name, &helm, &mut log));
    }
    plain();
    if let Some(out) = std::env::var_os("V20_REPORT") {
        std::fs::write(PathBuf::from(out).join("session20.txt"), format!("{log}\nproblems:\n{}\n", problems.join("\n"))).unwrap();
    }
    assert!(problems.is_empty(), "{}", problems.join("\n"));
}

/// `d` with its atoms permuted by `perm` (new index i holds old atom
/// perm[i]); bonds renumbered, the same molecule.
fn permuted(d: &Doc, perm: &[usize]) -> Doc {
    let mut inv = vec![0; perm.len()];
    for (i, &o) in perm.iter().enumerate() {
        inv[o] = i;
    }
    let mut r = d.clone();
    r.atoms = perm.iter().map(|&o| d.atoms[o].clone()).collect();
    for b in &mut r.bonds {
        b.0 = inv[b.0];
        b.1 = inv[b.1];
    }
    r
}

/// Verify-20 fix (`helm_read::canonical_smiles`): Copy As HELM of an inline
/// residue whose symmetric ring atoms tie (trans-4-hydroxycyclohexylalanine)
/// is the same text whatever the atom order: before, the reopened
/// Ac-Hcha-G-dA-NH2 copied `[C@@H]…[C@@H]` where the pasted one copied
/// `[C@H]…[C@H]` (the same molecule written the other way round the ring).
#[test]
fn inline_ring_residue_copies_the_same_text_in_any_atom_order() {
    for helm in [format!("PEPTIDE1{{[ac].{HCHA}.G.[dA].[am]}}$$$$V2.0"), format!("PEPTIDE1{{A.{HCHA}.L}}$$$$V2.0")] {
        plain();
        let d = crate::residue_lib::paste(&helm, &Doc::default()).unwrap().0;
        let x = crate::tests_r19_p::expanded_by_command(&d).unwrap();
        let want = copied(&x).unwrap();
        let n = x.atoms.len();
        let mut seed = 0x5eed_u64;
        for round in 0..12 {
            let mut perm: Vec<usize> = (0..n).collect();
            match round {
                0 => perm.reverse(),
                1 => perm.rotate_left(n / 3),
                _ => {
                    for i in (1..n).rev() {
                        seed = seed.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
                        perm.swap(i, (seed >> 33) as usize % (i + 1));
                    }
                }
            }
            let p = permuted(&x, &perm);
            assert_eq!(inchi(&p), inchi(&x));
            assert_eq!(copied(&p).unwrap(), want, "{helm} round {round}");
        }
        // The pasted residues, saved and reopened, copy as the same text.
        let h = copied(&d).unwrap();
        for ext in ["cdxml", "cdx"] {
            assert_eq!(copied(&through(&d, ext).unwrap()).unwrap(), h, "{helm} {ext}");
        }
    }
    plain();
}

/// Verify-20 fix (`inline_chain::paste`): an `[ac]` or `[am]` next to an
/// inline residue stays the chain's Ac / NH2 terminus, so Ac-Hcha-G-dA-NH2
/// and Ac-NMeAla-F-NMeLeu paste as residues (they were drawn atom by atom),
/// copy back as the HELM and save in the monomer form. (An `[am]` right
/// after an inline residue still reads back as part of that residue, so
/// such a chain stays drawn as atoms; same molecule.)
#[test]
fn caps_beside_inline_residues_stay_termini() {
    let nme_ala = crate::tests_verify18::NME_ALA;
    let nme_leu = crate::tests_verify18::NME_LEU;
    for helm in [
        format!("PEPTIDE1{{[ac].{HCHA}.G.[dA].[am]}}$$$$V2.0"),
        format!("PEPTIDE1{{[ac].{nme_ala}.F.{nme_leu}}}$$$$V2.0"),
        format!("PEPTIDE1{{[ac].{nme_ala}.G}}$$$$V2.0"),
        format!("PEPTIDE1{{[ac].{HCHA}.{nme_leu}.[dA].[am]}}$$$$V2.0"),
    ] {
        plain();
        let d = crate::residue_lib::paste(&helm, &Doc::default()).unwrap().0;
        let full = built(&helm).unwrap();
        assert!(!biopoly::chains(&d).is_empty(), "{helm}: drawn as atoms");
        assert_eq!(formula(&d), formula(&full), "{helm}");
        let h = copied(&d).unwrap();
        assert_eq!(inchi(&built(&h).unwrap()), inchi(&full), "{helm}: {h}");
        assert!(h.contains("[ac]") == helm.contains("[ac]") && h.contains("[am]") == helm.contains("[am]"), "{helm}: {h}");
        let xml = d.cdxml();
        assert!(xml.contains(r#"NodeType="Monomer""#) || xml.contains("Ac") || xml.contains("NH2"), "{helm}");
        for ext in ["cdxml", "cdx"] {
            let r = through(&d, ext).unwrap();
            assert!(!biopoly::chains(&r).is_empty(), "{helm} {ext}: reopened as atoms");
            assert_eq!(copied(&r).unwrap(), h, "{helm} {ext}");
        }
    }
    plain();
}

/// Verify-20 fix (`Doc::smiles`): Copy As SMILES of a drawn E/Z double
/// bond with no wedge in the drawing writes `/` `\` marks. It wrote none
/// ((Z)-tamoxifen came out as `CCC(=C(…)…)…`): ChemScript read the exports
/// with no double-bond layer, while Bondpaper's own re-read took the E/Z of
/// its new layout and so hid the loss. The SMILES read back has the
/// drawing's InChI, `/b` layer included, whatever the drawing's layout.
#[test]
fn copy_as_smiles_keeps_drawn_double_bond_geometry() {
    for smi in [
        "CC/C(=C(\\c1ccccc1)c1ccc(OCCN(C)C)cc1)c1ccccc1",
        "CC/C(=C(/c1ccccc1)c1ccc(OCCN(C)C)cc1)c1ccccc1",
        "OC(=O)/C=C/c1ccccc1",
        "OC(=O)/C=C\\c1ccccc1",
        "C/C=C\\C",
        "C/C=C/C=C/C(=O)O",
        "CC(C)=CCC/C(C)=C/CO",
        "F/C(Cl)=C(/Br)I",
    ] {
        let d = Doc::from_smiles(smi).unwrap();
        let want = inchi(&d);
        assert!(want.contains("/b"), "{smi}: {want}");
        for (how, x) in [("drawn", d.clone()), ("reopened", through(&d, "cdxml").unwrap())] {
            let out = Editor { doc: x.clone(), ..Default::default() }.copy_as_text(Cmd::CopySmiles).unwrap_or_else(|e| panic!("{smi}: {e}"));
            assert!(out.contains('/') || out.contains('\\'), "{smi} {how}: {out}");
            // Read back with its atoms moved: the marks, not the layout, decide.
            let mut back = Doc::from_smiles(&out).unwrap();
            assert_eq!(inchi(&back), want, "{smi} {how}: {out}");
            let marks = out.matches(['/', '\\']).count();
            assert!(marks > want.split("/b").nth(1).map_or(0, |b| b.split('/').next().unwrap_or("").split(',').count()), "{smi} {how}: {out}");
            for a in back.atoms.iter_mut() {
                a.p.x = -a.p.x;
            }
            assert_eq!(inchi(&back), want, "{smi} {how}: mirrored");
        }
    }
}

/// Files for the ChemScript oracle and the lead's window check
/// (`BONDPAPER_CHECK_DIR`): each peptide of the session pasted
/// (`v20_<name>`) and expanded (`v20_<name>_expanded`) as CDXML and CDX,
/// with `v20_want.tsv` (file, the HELM build's InChI).
#[test]
#[ignore]
fn write_verify20_check_files() {
    let Ok(dir) = std::env::var("BONDPAPER_CHECK_DIR") else { return };
    let dir = PathBuf::from(dir);
    std::fs::create_dir_all(&dir).unwrap();
    let mut tsv = String::new();
    for (name, helm) in peptides() {
        plain();
        let mut e = Editor::default();
        e.paste_text(Cmd::PasteHelm, &helm).unwrap();
        let want = inchi(&built(&helm).unwrap());
        let x = crate::tests_r19_p::expanded_by_command(&e.doc).unwrap();
        for (file, d) in [(format!("v20_{name}"), &e.doc), (format!("v20_{name}_expanded"), &x)] {
            for ext in ["cdxml", "cdx"] {
                std::fs::write(dir.join(format!("{file}.{ext}")), crate::savefmt::encode(d, ext, true, "").unwrap()).unwrap();
                tsv += &format!("{file}.{ext}\t{want}\n");
            }
        }
    }
    std::fs::write(dir.join("v20_want.tsv"), tsv).unwrap();
    plain();
}

