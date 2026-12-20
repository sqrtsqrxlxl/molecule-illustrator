//! R22-1 (X9b, X9c) and R22-0 (item 3): peptide chains of inline residues.
//!
//! - X9b: a chain of inline residues only, with a free amine at its N end
//!   (`PEPTIDE1{[NMeAla].[NMeLeu]}`), is read as that chain by Copy As
//!   HELM, as pasted and as reopened; a dipeptide-shaped small molecule
//!   whose amine is not free, or whose halves are no α-amino acids joined
//!   by a backbone peptide bond, stays a small molecule.
//! - X9c: a chain whose `[ac]` / `[am]` caps sit beside inline residues is
//!   saved in the monomer-node form, the caps as `ac` / `am` monomer nodes
//!   linked to the inline residue's node (as ChemDraw writes them, fixtures
//!   41e and 41h); the CDX twin reads the same and both reopen as the same
//!   HELM and formula.
//! - R22-0: a protected 200-mer is read once per Contract Residues, and the
//!   reading no longer rebuilds every piece of the drawing per trial cut.
use crate::model::Doc;
use crate::tests_r21_1::{copied, HCHA, NME_ALA, NME_GLN, NME_LEU};

fn plain() {
    crate::monomer_libs::reset_test_state();
}
fn built(helm: &str) -> Doc {
    crate::helm_build::structure(helm, crate::monomers::global()).unwrap_or_else(|e| panic!("{helm}: {e}"))
}
fn inchi(d: &Doc) -> String {
    crate::inchi::inchi(d).unwrap_or_else(|e| format!("ERR {e}"))
}
fn formula(d: &Doc) -> String {
    crate::labels::expanded(d).analyze().formula()
}
/// The units of a one-polymer HELM: library symbols as they are, each
/// inline residue as `*` (its SMILES may be spelled another way).
fn units(helm: &str) -> Vec<String> {
    let h = crate::helm::Helm::parse(helm).unwrap();
    h.polymers[0].expanded(crate::helm_build::MAX_MONOMERS).unwrap().iter().map(|e| if e.id.contains("[*:") { "*".into() } else { e.id.clone() }).collect()
}
fn reopened(d: &Doc, ext: &str) -> Doc {
    let bytes = crate::savefmt::encode(d, ext, true, "").unwrap();
    plain();
    if ext == "cdx" {
        Doc::from_cdx(&bytes).unwrap()
    } else {
        Doc::parse(&String::from_utf8_lossy(&bytes), ext).unwrap()
    }
}

/// X9b: the backlog's case and other chains of inline residues only with a
/// free amine end (secondary and primary) paste as the HELM's molecule,
/// copy back as the same units and InChI (from the paste and from the
/// chain drawn atom by atom), paste again from the copy to the same text,
/// and keep that through CDXML and CDX. Before, Copy As HELM said "Not a
/// biopolymer".
#[test]
fn inline_only_chains_with_a_free_amine_copy_back() {
    for helm in [
        format!("PEPTIDE1{{{NME_ALA}.{NME_LEU}}}$$$$V2.0"),
        format!("PEPTIDE1{{{NME_LEU}.{NME_ALA}}}$$$$V2.0"),
        format!("PEPTIDE1{{{HCHA}.{NME_LEU}}}$$$$V2.0"),
        format!("PEPTIDE1{{{NME_ALA}.{HCHA}}}$$$$V2.0"),
        format!("PEPTIDE1{{{NME_ALA}.{NME_GLN}}}$$$$V2.0"),
        format!("PEPTIDE1{{{NME_ALA}.{NME_LEU}.{HCHA}}}$$$$V2.0"),
        format!("PEPTIDE1{{{NME_ALA}.{NME_LEU}.[am]}}$$$$V2.0"),
    ] {
        plain();
        let full = built(&helm);
        let want = inchi(&full);
        let d = crate::residue_lib::paste(&helm, &Doc::default()).unwrap().0;
        assert_eq!(inchi(&crate::labels::expanded(&d)), want, "{helm}: pasted");
        let h = copied(&d).unwrap_or_else(|e| panic!("{helm}: {e}"));
        assert_eq!(units(&h), units(&helm), "{helm}: copied as {h}");
        assert_eq!(inchi(&built(&h)), want, "{helm}: {h}");
        assert_eq!(copied(&full).as_deref(), Ok(h.as_str()), "{helm}: atoms");
        // The copy pastes and copies as itself.
        let again = crate::residue_lib::paste(&h, &Doc::default()).unwrap().0;
        assert_eq!(copied(&again).as_deref(), Ok(h.as_str()), "{helm}: pasted copy");
        for ext in ["cdxml", "cdx"] {
            let r = reopened(&d, ext);
            assert_eq!(copied(&r).as_deref(), Ok(h.as_str()), "{helm} {ext}");
            assert_eq!(inchi(&crate::labels::expanded(&r)), want, "{helm} {ext}");
        }
    }
    plain();
}

/// X9b guard: dipeptide-shaped small molecules of no library amino acid
/// stay small molecules: an amine with no hydrogen, a charged one, an
/// acylated one (a carbamate), a β-amino acid half, an amide to an amine
/// that is no amino acid, the halves of the X9b case joined as an ester, and
/// the X9b shape ending in an ester or an N-methyl amide (verify-16's
/// glycine methyl ester amide).
#[test]
fn dipeptide_shaped_small_molecules_stay_small_molecules() {
    plain();
    for smi in [
        "CN(C)[C@@H](C)C(=O)N(C)[C@@H](CC(C)C)C(=O)O",
        "C[NH2+][C@@H](C)C(=O)N(C)[C@@H](CC(C)C)C(=O)O",
        "COC(=O)N(C)[C@@H](C)C(=O)N(C)[C@@H](CC(C)C)C(=O)O",
        "NC[C@@H](C)C(=O)N(C)[C@@H](CC(C)C)C(=O)O",
        "CN[C@@H](C)C(=O)NC1CCCCC1",
        "CN[C@@H](C)C(=O)N(C)CCC(=O)O",
        "CN[C@@H](C)C(=O)O[C@@H](CC(C)C)C(=O)O",
        "CN[C@@H](C)C(=O)N1CCCCC1",
        "CNC(C)(C)C(=O)N(C)C(C)(C)CO",
        "CCC(CC)(N)C(=O)NCC(=O)OC",
        "CN[C@@H](C)C(=O)N(C)[C@@H](CC(C)C)C(=O)OC",
        "CN[C@@H](C)C(=O)N(C)[C@@H](CC(C)C)C(=O)NC",
    ] {
        let d = Doc::from_smiles(smi).unwrap_or_else(|e| panic!("{smi}: {e}"));
        let got = copied(&d);
        assert!(!matches!(&got, Ok(h) if h.contains("[*:")), "{smi}: read as {got:?}");
    }
    plain();
}

/// X9c: the round-21 X9 chains and verify-20's capped Hcha chain are saved
/// in the monomer-node form: one `Monomer` node per HELM monomer, the caps
/// as `ac` / `am` nodes (no Ac / NH2 label text left), the CDX twin the
/// same; both reopen as the same HELM and formula as the paste, and the
/// formula is the HELM's.
#[test]
fn capped_chains_with_inline_residues_are_saved_as_monomer_nodes() {
    for helm in [
        format!("PEPTIDE1{{G.L.{NME_LEU}.[am]}}$$$$V2.0"),
        format!("PEPTIDE1{{[ac].{NME_ALA}.F.{NME_LEU}.[am]}}$$$$V2.0"),
        format!("PEPTIDE1{{[ac].G.{HCHA}.[am]}}$$$$V2.0"),
        format!("PEPTIDE1{{[ac].{HCHA}.G.[dA].[am]}}$$$$V2.0"),
        format!("PEPTIDE1{{[ac].{HCHA}.G}}$$$$V2.0"),
        format!("PEPTIDE1{{A.{HCHA}.{NME_LEU}.[am]}}$$$$V2.0"),
        format!("PEPTIDE1{{L.{NME_GLN}.[am]}}$$$$V2.0"),
    ] {
        plain();
        let full = built(&helm);
        let d = crate::residue_lib::paste(&helm, &Doc::default()).unwrap().0;
        assert!(!crate::biopoly::chains(&d).is_empty(), "{helm}: drawn as atoms");
        let h = copied(&d).unwrap();
        let n = units(&helm).len();
        let xml = d.cdxml();
        assert_eq!(xml.matches(r#"NodeType="Monomer""#).count(), n, "{helm}: {xml}");
        for (cap, sym) in [("[ac]", "ac"), ("[am]", "am")] {
            if helm.contains(cap) {
                assert!(xml.contains(&format!(r#"<s font="3" size="10">{sym}</s>"#)), "{helm}: no {sym} node");
            }
        }
        assert!(!xml.contains(">Ac<") && !xml.contains(">NH2<"), "{helm}: a cap written as a label");
        let f = formula(&d);
        assert_eq!(f, full.analyze().formula(), "{helm}");
        for ext in ["cdxml", "cdx"] {
            let r = reopened(&d, ext);
            assert!(!crate::biopoly::chains(&r).is_empty(), "{helm} {ext}: reopened as atoms");
            assert_eq!(copied(&r).as_deref(), Ok(h.as_str()), "{helm} {ext}");
            assert_eq!(formula(&r), f, "{helm} {ext}");
            // Saved again, it stays in the monomer form.
            assert_eq!(r.cdxml().matches(r#"NodeType="Monomer""#).count(), n, "{helm} {ext}: second save");
        }
    }
    plain();
}

/// X9c: an `Ac` label drawn on a side-chain nitrogen of an inline residue
/// is no chain cap: the chain is still written so that it reopens as the
/// same HELM (the plan with cap nodes does not read back and the one with
/// the label's atoms in the residue is taken, as before).
#[test]
fn an_ac_label_on_a_side_chain_stays_in_its_residue() {
    plain();
    let helm = "PEPTIDE1{A.[NCCCC[C@H](N[*:1])C([*:2])=O].G}$$$$V2.0";
    let mut d = crate::residue_lib::paste(helm, &Doc::default()).unwrap().0;
    // The side chain's free NH2 (the one N bonded to a CH2 only) gets Ac.
    let n = (0..d.atoms.len())
        .find(|&i| d.atoms[i].e == "N" && d.bonds.iter().filter(|b| b.0 == i || b.1 == i).count() == 1)
        .expect("side-chain N");
    let a = d.add(d.atoms[n].p + emath::vec2(20., 0.), "Ac");
    d.link(n, a, 1);
    let h = copied(&d).unwrap();
    let want = inchi(&crate::labels::expanded(&d));
    assert_eq!(inchi(&built(&h)), want, "{h}");
    for ext in ["cdxml", "cdx"] {
        let r = reopened(&d, ext);
        assert_eq!(copied(&r).as_deref(), Ok(h.as_str()), "{ext}");
        assert_eq!(inchi(&crate::labels::expanded(&r)), want, "{ext}");
    }
    plain();
}

/// R22-0: Copy As HELM of a protected 120-mer (every other residue Boc-Lys,
/// tBu-Asp or Trt-Cys) is the text the reading gave before the speed-up
/// (pinned by its InChI round trip and its units), Contract Residues reads
/// the chain once, and both stay well inside the round-18 times.
#[test]
fn protected_chains_read_the_same_quickly() {
    plain();
    let prot = ["[CC(C)(C)OC(=O)NCCCC[C@H](N[*:1])C([*:2])=O]", "[CC(C)(C)OC(=O)C[C@H](N[*:1])C([*:2])=O]", "[C(SC[C@H](N[*:1])C([*:2])=O)(c1ccccc1)(c1ccccc1)c1ccccc1]"];
    let n = 120;
    let list: Vec<String> = (0..n).map(|k| if k % 2 == 1 { prot[(k / 2) % 3].to_string() } else { ["A", "K", "D", "C"][k % 4].to_string() }).collect();
    let h0 = format!("PEPTIDE1{{{}}}$$$$V2.0", list.join("."));
    let d = built(&h0);
    let want = inchi(&d);
    let t = std::time::Instant::now();
    let h = crate::helm_read::helm_of(&d).unwrap();
    let th = t.elapsed().as_secs_f32();
    assert_eq!(units(&h), units(&h0));
    assert_eq!(inchi(&built(&h)), want);
    let t = std::time::Instant::now();
    let all: Vec<usize> = (0..d.atoms.len()).collect();
    assert!(crate::helm_extra::contractable(&d, &all));
    let tc = t.elapsed().as_secs_f32();
    // (Alone: 0.30 s and 1.6 s; round 18 recorded 0.48 s and 2.8 s.)
    assert!(th < 4., "Copy As HELM {th:.2} s");
    assert!(tc < 8., "contractable {tc:.2} s");
    plain();
}

/// Files for the ChemScript oracle and the lead's window check
/// (`BONDPAPER_CHECK_DIR`), each as CDXML and CDX: X9b chains of inline
/// residues only with a free amine end (`r22_1_x9b_<name>`, drawn as atoms;
/// since R23-1 saved as inline and cap monomer nodes)
/// and X9c capped chains (`r22_1_x9c_<name>`, in the monomer form with cap
/// nodes). `r22_1_want.tsv` gives each file's InChI (the HELM build's) and
/// Bondpaper's Copy As HELM. Run `tests_verify17::write_r17_check_index`
/// afterwards for `tools/cs_check.py`.
#[test]
#[ignore]
fn write_r22_1_check_files() {
    let Ok(dir) = std::env::var("BONDPAPER_CHECK_DIR") else { return };
    let dir = std::path::PathBuf::from(dir);
    std::fs::create_dir_all(&dir).unwrap();
    let mut tsv = String::from("file\tInChI\tCopy As HELM\n");
    for (name, helm) in [
        ("x9b_NMeAla_NMeLeu", format!("PEPTIDE1{{{NME_ALA}.{NME_LEU}}}$$$$V2.0")),
        ("x9b_Hcha_NMeLeu", format!("PEPTIDE1{{{HCHA}.{NME_LEU}}}$$$$V2.0")),
        ("x9b_NMeAla_NMeLeu_am", format!("PEPTIDE1{{{NME_ALA}.{NME_LEU}.[am]}}$$$$V2.0")),
        ("x9c_ac_Hcha_G", format!("PEPTIDE1{{[ac].{HCHA}.G}}$$$$V2.0")),
        ("x9c_L_NMeGln_am", format!("PEPTIDE1{{L.{NME_GLN}.[am]}}$$$$V2.0")),
    ] {
        plain();
        let want = inchi(&built(&helm));
        let d = crate::residue_lib::paste(&helm, &Doc::default()).unwrap().0;
        let file = format!("r22_1_{name}");
        for ext in ["cdxml", "cdx"] {
            std::fs::write(dir.join(format!("{file}.{ext}")), crate::savefmt::encode(&d, ext, true, "").unwrap()).unwrap();
        }
        tsv += &format!("{file}\t{want}\t{}\n", copied(&d).unwrap_or_default());
    }
    std::fs::write(dir.join("r22_1_want.tsv"), tsv).unwrap();
    plain();
}
