//! Verification after round 19: a peptide/oligo chemist's session end to
//! end, with the formula and the full configuration checked at every step.
//!
//! Protected and N-methyl peptides, head-to-tail and disulfide rings with
//! inline residues, cyclic RNA/DNA and groups drawn on typed residue labels
//! go paste → Copy As HELM → Copy As SMILES / MOL V2000 / MOL V3000 / InChI /
//! CML (each read back: the InChI, stereo layers included, of the molecule
//! the HELM builds, with no undefined centre) → CDXML and CDX in a fresh
//! session (same HELM, same exports) → Expand Residues → Undo → Redo →
//! Contract Residues → Undo → Redo → both files again, exports compared at
//! every step. `V19_REPORT=<dir>` writes `session19.txt`.
use crate::biopoly;
use crate::commands::Cmd;
use crate::editor::Editor;
use crate::model::Doc;
use crate::tests_r7_3::{elements, hill};
use crate::tests_verify18::{ASP_OTBU, CYS_TRT, LYS_BOC, NME_ALA, NME_LEU};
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
fn undefined(d: &Doc) -> usize {
    d.stereo().centres.iter().filter(|c| c.1.is_none()).count()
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

/// Every export of `d` must read back as `want` (InChI with stereo layers).
fn exports_equal(name: &str, step: &str, d: &Doc, want: &str, p: &mut Vec<String>) {
    for (how, got) in crate::tests_r19_p::exports(d) {
        match got {
            Ok(g) if g == want => {}
            Ok(g) => p.push(format!("{name} {step}: {how} {g} vs {want}")),
            Err(e) => p.push(format!("{name} {step}: {how}: {e}")),
        }
    }
}

/// N-methyl peptides, rings with inline residues and cyclic strands beyond
/// the protected pastes of verify-18: (name, HELM).
pub fn more() -> Vec<(&'static str, String)> {
    vec![
        ("capped_nme", format!("PEPTIDE1{{[ac].A.{NME_ALA}.[dL].{NME_LEU}.G.[am]}}$$$$V2.0")),
        ("nme_d_and_aib", format!("PEPTIDE1{{{NME_LEU}.[dA].[Aib].{NME_ALA}.F}}$$$$V2.0")),
        ("disulfide_ring_nme", format!("PEPTIDE1{{C.{NME_ALA}.F.[dW].K.C}}$PEPTIDE1,PEPTIDE1,1:R3-6:R3$$$V2.0")),
        ("ring_asp_otbu_cys_trt", format!("PEPTIDE1{{{ASP_OTBU}.G.{CYS_TRT}.[dP].L}}$PEPTIDE1,PEPTIDE1,1:R1-5:R2$$$V2.0")),
        ("ring_lys_boc_nme", format!("PEPTIDE1{{{LYS_BOC}.{NME_LEU}.[dF].P}}$PEPTIDE1,PEPTIDE1,1:R1-4:R2$$$V2.0")),
        ("cyclic_rna_4", "RNA1{R(A)P.R(U)P.R(G)P.R(C)P}$RNA1,RNA1,1:R1-12:R2$$$V2.0".into()),
        ("cyclic_dna_2", "RNA1{[dR](T)P.[dR](G)P}$RNA1,RNA1,1:R1-6:R2$$$V2.0".into()),
        ("cyclo_dipeptide", "PEPTIDE1{G.[dA]}$PEPTIDE1,PEPTIDE1,1:R1-2:R2$$$V2.0".into()),
        ("adjacent_lactam_nme", format!("PEPTIDE1{{{NME_ALA}.K.E.[dF]}}$PEPTIDE1,PEPTIDE1,2:R3-3:R3$$$V2.0")),
    ]
}

/// With `V19_REPORT`, the exports of `d` as files for an outside reader
/// (ChemScript): `exports/<name>.<step>.{smi,mol,v3k.mol,cdxml,cdx}` and
/// the InChI they must have in `exports/want.tsv`.
fn export_files(name: &str, step: &str, d: &Doc, want: &str) {
    let Some(out) = std::env::var_os("V19_REPORT") else { return };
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
    let want = inchi(&b);
    *log += &format!("{name}\tpaste\t{f}\t{h}\t{want}\n");
    if formula(&b) != f {
        p.push(format!("{name}: Copy As HELM {h} builds {} vs {f}", formula(&b)));
    }
    if undefined(&b) != 0 || want.contains('?') {
        p.push(format!("{name}: undefined centres in the build of {h}: {want}"));
    }
    exports_equal(name, "paste", d, &want, &mut p);
    export_files(name, "paste", d, &want);
    for ext in ["cdxml", "cdx"] {
        let r = match through(d, ext) {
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
        if formula(&x) != f || inchi(&x) != want {
            p.push(format!("{name} {ext}: expanded {} {} vs {f} {want}", formula(&x), inchi(&x)));
        }
        exports_equal(name, &format!("{ext} expanded"), &x, &want, &mut p);
        if ext == "cdx" {
            export_files(name, "expanded", &x, &want);
        }
        undo(&mut e);
        let uh = copied(&e.doc).unwrap_or_else(|e| format!("ERR {e}"));
        if formula(&e.doc) != f || uh != h {
            p.push(format!("{name} {ext}: undo expand gives {} {uh}", formula(&e.doc)));
        }
        exports_equal(name, &format!("{ext} undo expand"), &e.doc, &want, &mut p);
        redo(&mut e);
        if inchi(&e.doc) != want || e.doc.atoms.len() != x.atoms.len() {
            p.push(format!("{name} {ext}: redo expand gives {}", inchi(&e.doc)));
        }
        e.selection = Default::default();
        e.bio_contract();
        if let Some(err) = e.error.take() {
            p.push(format!("{name} {ext}: contract: {err}"));
            continue;
        }
        let c = e.doc.clone();
        let ch = copied(&c).unwrap_or_else(|e| format!("ERR {e}"));
        *log += &format!("{name}\t{ext} contracted\t{}\t{ch}\n", formula(&c));
        if formula(&c) != f {
            p.push(format!("{name} {ext}: contracted {} vs {f}", formula(&c)));
        }
        match built(&ch) {
            Ok(cb) if inchi(&cb) == want => {}
            Ok(cb) => p.push(format!("{name} {ext}: contracted HELM {ch} builds {} vs {want}", inchi(&cb))),
            Err(err) => p.push(format!("{name} {ext}: contracted HELM {ch}: {err}")),
        }
        exports_equal(name, &format!("{ext} contracted"), &c, &want, &mut p);
        if ext == "cdx" {
            export_files(name, "contracted", &c, &want);
        }
        undo(&mut e);
        if inchi(&e.doc) != want || e.doc.atoms.len() != x.atoms.len() {
            p.push(format!("{name} {ext}: undo contract gives {}", inchi(&e.doc)));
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
                    exports_equal(name, &format!("{ext} contracted → {ext2}"), &r2, &want, &mut p);
                }
                Err(err) => p.push(format!("{name} {ext}→{ext2}: {err}")),
            }
        }
    }
    p
}

#[test]
fn peptide_oligo_chemist_exports_files_expand_contract() {
    let mut log = String::new();
    let mut problems = vec![];
    if let Some(out) = std::env::var_os("V19_REPORT") {
        let _ = std::fs::remove_dir_all(PathBuf::from(out).join("exports"));
    }
    let mut cases = crate::tests_verify18::pasted();
    cases.extend(more());
    for (name, helm) in cases {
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
            match built(&h) {
                Ok(b) if inchi(&b) == inchi(&full) => {}
                Ok(b) => problems.push(format!("{name}: Copy As HELM {h} builds {} vs the pasted HELM's {}", inchi(&b), inchi(&full))),
                Err(err) => problems.push(format!("{name}: Copy As HELM {h}: {err}")),
            }
        }
        let d = e.doc.clone();
        problems.extend(session(name, &d, &mut log));
    }
    for (text, ds, on, group) in crate::tests_verify18::drawn() {
        plain();
        let name = format!("drawn_{text}{ds:?}+{group}@{on}");
        let d = crate::tests_r18_1::typed_with(text, &ds, on, group);
        problems.extend(session(&name, &d, &mut log));
    }
    plain();
    if let Some(out) = std::env::var_os("V19_REPORT") {
        std::fs::write(PathBuf::from(out).join("session19.txt"), format!("{log}\nproblems:\n{}\n", problems.join("\n"))).unwrap();
    }
    assert!(problems.is_empty(), "{}", problems.join("\n"));
}

/// `d` with its atoms in reverse order (bonds renumbered), the same molecule.
fn reversed(d: &Doc) -> Doc {
    let n = d.atoms.len();
    let mut r = d.clone();
    r.atoms = d.atoms.iter().rev().cloned().collect();
    for b in &mut r.bonds {
        b.0 = n - 1 - b.0;
        b.1 = n - 1 - b.1;
    }
    r
}

/// Verify-19 fix (`inchi::terminal_twins`): a protected heptapeptide with
/// four tBu esters/carbamates, a Trt and an N-methyl-Leu has some 250 000
/// symmetries; the canonical search stopped after 4000 numberings, so the
/// methyls it had not swapped made the Leu isopropyl CH and one tBu carbon
/// look like undefined centres (`/t46?,…,68?`). Its InChI now lists the
/// seven real centres only, and the same with the atoms in another order.
#[test]
fn inchi_of_a_highly_symmetric_protected_peptide_has_no_false_centres() {
    plain();
    let helm = crate::tests_verify18::pasted().into_iter().find(|p| p.0 == "fully_protected").unwrap().1;
    let b = built(&helm).unwrap();
    let i = inchi(&b);
    let t = i.split('/').find(|l| l.starts_with('t')).unwrap_or("");
    assert!(!t.contains('?'), "{i}");
    assert_eq!(t.split(',').count(), 7, "{i}");
    assert_eq!(inchi(&reversed(&b)), i);
    // Small molecules keep their InChI: isobutane, tBu acetate, L-Leu,
    // L-Val and a pseudo-asymmetric-free 2,4-dimethylpentane.
    for (smi, want) in [
        ("CC(C)C", "InChI=1S/C4H10/c1-4(2)3/h4H,1-3H3"),
        ("CC(=O)OC(C)(C)C", "InChI=1S/C6H12O2/c1-5(7)8-6(2,3)4/h1-4H3"),
        ("CC(C)C[C@H](N)C(=O)O", "InChI=1S/C6H13NO2/c1-4(2)3-5(7)6(8)9/h4-5H,3,7H2,1-2H3,(H,8,9)/t5-/m0/s1"),
        ("CC(C)[C@H](N)C(=O)O", "InChI=1S/C5H11NO2/c1-3(2)4(6)5(7)8/h3-4H,6H2,1-2H3,(H,7,8)/t4-/m0/s1"),
        ("CC(C)CC(C)C", "InChI=1S/C7H16/c1-6(2)5-7(3)4/h6-7H,5H2,1-4H3"),
    ] {
        let d = Doc::from_smiles(smi).unwrap();
        assert_eq!(inchi(&d), want, "{smi}");
    }
}

/// Verify-19 fix (`Doc::smiles`): Copy As SMILES of a drawing with wedges
/// and no residue labels (any expanded peptide, a wedged alanine) said
/// "SMILES export supports up to 400 atoms without annotations or stereo
/// bonds". It now writes the centres as `@`/`@@`.
#[test]
fn copy_as_smiles_of_wedged_drawings() {
    plain();
    for helm in ["PEPTIDE1{A.[dK].F}$$$$V2.0", "RNA1{R(A)P.R(U)}$$$$V2.0"] {
        let mut e = Editor::default();
        e.paste_text(Cmd::PasteHelm, helm).unwrap();
        let x = crate::tests_r19_p::expanded_by_command(&e.doc).unwrap();
        assert!(x.bonds.iter().any(|b| matches!(b.2, 4 | 5 | 15 | 16)), "{helm}: no wedge");
        assert!(!crate::labels::has_custom(&x), "{helm}");
        let s = Editor { doc: x.clone(), ..Default::default() }.copy_as_text(Cmd::CopySmiles).unwrap_or_else(|e| panic!("{helm}: {e}"));
        assert!(s.contains('@'), "{s}");
        assert_eq!(inchi(&Doc::from_smiles(&s).unwrap()), inchi(&built(helm).unwrap()), "{helm}: {s}");
    }
    plain();
}

/// Verify-19 fix (`exchange_labels::mol_sgroups`): two residue labels joined
/// by two bonds (a cyclic dinucleotide, a cyclic dipeptide) were written as
/// two superatoms with two crossing bonds; ChemDraw's molfile reader
/// (ChemScript) keeps one of them and gives the ring two more hydrogens.
/// Such labels are written as atoms; other labels keep their superatoms.
#[test]
fn doubly_bonded_labels_are_not_superatoms_in_molfiles() {
    plain();
    for (helm, sups) in [
        ("RNA1{[dR](T)P.[dR](G)P}$RNA1,RNA1,1:R1-6:R2$$$V2.0", 0),
        ("PEPTIDE1{G.[dA]}$PEPTIDE1,PEPTIDE1,1:R1-2:R2$$$V2.0", 0),
        ("RNA1{R(A)P.R(C)P.R(G)P}$RNA1,RNA1,1:R1-9:R2$$$V2.0", 3),
        ("PEPTIDE1{G.A.F}$PEPTIDE1,PEPTIDE1,1:R1-3:R2$$$V2.0", 3),
    ] {
        let mut e = Editor::default();
        e.paste_text(Cmd::PasteHelm, helm).unwrap();
        let want = inchi(&built(helm).unwrap());
        for c in [Cmd::CopyMolfile, Cmd::CopyMolV3000] {
            let m = e.copy_as_text(c).unwrap();
            let n = m.lines().filter(|l| l.starts_with("M  STY") || l.contains(" SUP ")).count();
            assert_eq!(n, sups, "{helm} {c:?}:\n{m}");
            assert_eq!(inchi(&Doc::parse(&m, "mol").unwrap()), want, "{helm} {c:?}");
        }
    }
    plain();
}

fn longest_over_median(d: &Doc) -> f32 {
    let mut l: Vec<f32> = d.bonds.iter().map(|b| (d.atoms[b.0].p - d.atoms[b.1].p).length()).collect();
    l.sort_by(|a, b| a.total_cmp(b));
    l.last().unwrap() / l[l.len() / 2]
}

/// Verify-19 fix (`residue_export::tidy_small_rings`, now
/// `expansion_layout::tidy`): Expand Residues and
/// the export expansion drew a two-residue ring (cyclo(Gly-D-Ala)) as a
/// zig-zag closed by one long bond; ChemDraw's engine reads that
/// six-membered ring as a perspective drawing and its wedge as L-Ala.
/// The ring is now laid out as a ring, with the same configuration.
#[test]
fn a_two_residue_ring_expands_as_a_ring() {
    plain();
    let helm = "PEPTIDE1{G.[dA]}$PEPTIDE1,PEPTIDE1,1:R1-2:R2$$$V2.0";
    let mut e = Editor::default();
    e.paste_text(Cmd::PasteHelm, helm).unwrap();
    let want = inchi(&built(helm).unwrap());
    let x = crate::tests_r19_p::expanded_by_command(&e.doc).unwrap();
    assert!(longest_over_median(&x) < 1.3, "{}", longest_over_median(&x));
    assert_eq!(inchi(&x), want);
    let ex = crate::labels::expanded(&e.doc);
    assert!(longest_over_median(&ex) < 1.3, "{}", longest_over_median(&ex));
    assert_eq!(inchi(&ex), want);
    // A user's own stretched ring next to the chain is left as drawn.
    let mut d = e.doc.clone();
    let off = d.atoms.len();
    let s = Doc::from_smiles("C1CCCCC1").unwrap();
    for a in &s.atoms {
        let mut a = a.clone();
        a.p += eframe::egui::vec2(0., 400.);
        d.atoms.push(a);
    }
    for b in &s.bonds {
        d.bonds.push(crate::model::Bond(b.0 + off, b.1 + off, b.2));
    }
    d.atoms[off].p += eframe::egui::vec2(-80., 0.);
    let before: Vec<_> = (off..off + 6).map(|i| d.atoms[i].p).collect();
    let x2 = crate::tests_r19_p::expanded_by_command(&d).unwrap();
    for p in before {
        assert!(x2.atoms.iter().any(|a| a.p == p), "the drawn cyclohexane moved: {p:?}");
    }
    plain();
}

/// Verify-19 fix (`biopoly::expand`, `bio_forms::second_link_xml`): after
/// Expand Residues of A-K-E-F with a K-E lactam (a second link on the K-E
/// bond), the backbone bond kept its second link and the CDXML/CDX had two
/// bonds between the same two atoms; ChemScript loaded nothing.
#[test]
fn expanded_neighbour_lactam_has_one_bond_per_pair() {
    plain();
    let helm = format!("PEPTIDE1{{{NME_ALA}.K.E.[dF]}}$PEPTIDE1,PEPTIDE1,2:R3-3:R3$$$V2.0");
    let mut e = Editor::default();
    e.paste_text(Cmd::PasteHelm, &helm).unwrap();
    let x = crate::tests_r19_p::expanded_by_command(&e.doc).unwrap();
    assert!((0..x.bonds.len()).all(|k| x.meta(k).also.is_none()));
    let xml = String::from_utf8(crate::savefmt::encode(&x, "cdxml", true, "").unwrap()).unwrap();
    let mut pairs: Vec<(String, String)> = xml
        .split("<b ")
        .skip(1)
        .filter_map(|b| {
            let at = |k: &str| b.split(&format!(" {k}=\"")).nth(1).and_then(|r| r.split('"').next()).map(str::to_string);
            let (p, q) = (at("B")?, at("E")?);
            Some(if p < q { (p, q) } else { (q, p) })
        })
        .collect();
    let n = pairs.len();
    pairs.sort();
    pairs.dedup();
    assert_eq!(pairs.len(), n, "a pair of atoms with two bonds");
    assert_eq!(inchi(&through(&x, "cdxml").unwrap()), inchi(&built(&helm).unwrap()));
    plain();
}
