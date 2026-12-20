//! R23-1 (X9d): chains of inline residues only in ChemDraw's monomer form.
//!
//! - A chain whose every unit is an inline residue, with or without `[ac]` /
//!   `[am]` caps (`PEPTIDE1{[NMeAla].[NMeLeu]}`, Hcha + NMeLeu, three inline
//!   residues, `…[NMeLeu].[am]`), is saved to CDXML and CDX as one
//!   `Monomer` node per HELM unit (the caps as `ac` / `am` nodes), with no
//!   plain atom left, as ChemDraw keeps such a pasted chain; before, its
//!   atoms were written and ChemDraw opened it as a small molecule. Both
//!   files reopen as the same HELM, InChI and formula, and save again in
//!   the same form.
//! - One inline residue between the two caps (`[ac].[NMeGln].[am]`) pastes
//!   as a chain (an `Ac` and an `NH2` label beside the residue's atoms) and
//!   copies back as that HELM; before, it pasted as atoms and copied as "Not
//!   a biopolymer".
//! - Small molecules (the ACE inhibitors, hydantoin, tadalafil, N-acyl
//!   amino acids and amides that are no capped residue, the dictionary, the
//!   built-in nicknames and the InChI corpus) are never saved as monomers.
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
/// inline residue as `*`.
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
fn monomer_nodes(xml: &str) -> usize {
    xml.matches(r#"NodeType="Monomer""#).count()
}
/// The `NodeType` of every node right under each fragment of the page
/// (`""` for a plain atom).
pub(crate) fn top_nodes(xml: &str) -> Vec<String> {
    let opts = roxmltree::ParsingOptions { allow_dtd: true, nodes_limit: 4_000_000 };
    let doc = roxmltree::Document::parse_with_options(xml, opts).unwrap();
    doc.descendants()
        .filter(|n| n.has_tag_name("fragment") && n.parent().is_some_and(|p| p.has_tag_name("page")))
        .flat_map(|f| f.children().filter(|n| n.has_tag_name("n")).map(|n| n.attribute("NodeType").unwrap_or("").to_string()).collect::<Vec<_>>())
        .collect()
}

pub(crate) fn x9d_helms() -> Vec<(&'static str, String)> {
    vec![
        ("NMeAla_NMeLeu", format!("PEPTIDE1{{{NME_ALA}.{NME_LEU}}}$$$$V2.0")),
        ("Hcha_NMeLeu", format!("PEPTIDE1{{{HCHA}.{NME_LEU}}}$$$$V2.0")),
        ("NMeAla_NMeLeu_Hcha", format!("PEPTIDE1{{{NME_ALA}.{NME_LEU}.{HCHA}}}$$$$V2.0")),
        ("NMeAla_NMeLeu_am", format!("PEPTIDE1{{{NME_ALA}.{NME_LEU}.[am]}}$$$$V2.0")),
        ("ac_NMeAla_NMeLeu_am", format!("PEPTIDE1{{[ac].{NME_ALA}.{NME_LEU}.[am]}}$$$$V2.0")),
        ("NMeAla_NMeGln", format!("PEPTIDE1{{{NME_ALA}.{NME_GLN}}}$$$$V2.0")),
        ("ac_NMeGln_am", format!("PEPTIDE1{{[ac].{NME_GLN}.[am]}}$$$$V2.0")),
        ("ac_Hcha_am", format!("PEPTIDE1{{[ac].{HCHA}.[am]}}$$$$V2.0")),
        ("ac_NMeAla_am", format!("PEPTIDE1{{[ac].{NME_ALA}.[am]}}$$$$V2.0")),
    ]
}

/// X9d: each chain of inline residues only, pasted, is saved as one
/// `Monomer` node per HELM unit and nothing else (caps as `ac` / `am`
/// nodes, no `Ac` / `NH2` label text); the CDX twin the same. Both reopen
/// as the HELM, InChI and formula of the paste, and save again as the same
/// nodes.
#[test]
fn inline_only_chains_are_saved_as_monomer_nodes() {
    for (name, helm) in x9d_helms() {
        plain();
        let full = built(&helm);
        let want = inchi(&full);
        let d = crate::residue_lib::paste(&helm, &Doc::default()).unwrap().0;
        assert!(crate::biopoly::chains(&d).is_empty(), "{name}: drawn with residue labels");
        assert_eq!(inchi(&crate::labels::expanded(&d)), want, "{name}: pasted");
        let h = copied(&d).unwrap_or_else(|e| panic!("{name}: {e}"));
        assert_eq!(units(&h), units(&helm), "{name}: copied as {h}");
        let n = units(&helm).len();
        let xml = d.cdxml();
        let top = top_nodes(&xml);
        assert_eq!(top.len(), n, "{name}: {top:?}");
        assert!(top.iter().all(|t| t == "Monomer"), "{name}: {top:?}");
        for (cap, sym) in [("[ac]", "ac"), ("[am]", "am")] {
            if helm.contains(cap) {
                assert!(xml.contains(&format!(r#"<s font="3" size="10">{sym}</s>"#)), "{name}: no {sym} node");
            }
        }
        assert!(!xml.contains(">Ac<") && !xml.contains(">NH2<"), "{name}: a cap written as a label");
        let f = formula(&d);
        assert_eq!(f, full.analyze().formula(), "{name}");
        for ext in ["cdxml", "cdx"] {
            let r = reopened(&d, ext);
            assert_eq!(copied(&r).as_deref(), Ok(h.as_str()), "{name} {ext}");
            assert_eq!(inchi(&crate::labels::expanded(&r)), want, "{name} {ext}");
            assert_eq!(formula(&r), f, "{name} {ext}");
            assert_eq!(monomer_nodes(&r.cdxml()), n, "{name} {ext}: second save");
        }
    }
    plain();
}

/// X9d: the same chains drawn atom by atom (the HELM's full build) read as
/// the same HELM; those whose caps are labels when pasted are atoms here (a
/// drawn acetyl or NH2 is no cap label), and the uncapped ones are saved as
/// monomer nodes too, reopening as the same molecule.
#[test]
fn inline_only_chains_drawn_as_atoms_save_like_the_paste() {
    for (name, helm) in x9d_helms() {
        plain();
        let full = built(&helm);
        let want = inchi(&full);
        let h = copied(&full).unwrap_or_else(|e| panic!("{name}: {e}"));
        assert_eq!(units(&h), units(&helm), "{name}: {h}");
        if helm.contains("[ac]") || helm.contains("[am]") {
            continue;
        }
        assert_eq!(monomer_nodes(&full.cdxml()), units(&helm).len(), "{name}");
        for ext in ["cdxml", "cdx"] {
            let r = reopened(&full, ext);
            assert_eq!(copied(&r).as_deref(), Ok(h.as_str()), "{name} {ext}");
            assert_eq!(inchi(&crate::labels::expanded(&r)), want, "{name} {ext}");
        }
    }
    plain();
}

/// The known gap of R22-1: one inline residue between `[ac]` and `[am]`
/// pastes as a chain (`Ac`, the residue's atoms, `NH2`), copies back as the
/// same three units and InChI, and the copy pastes and copies as itself.
/// One cap alone (`[NMeGln].[am]`, `[ac].[NMeGln]`: an N-acetyl amino acid
/// or an amino amide) is still a small molecule, as before.
#[test]
fn one_inline_residue_between_caps_is_a_chain() {
    for helm in [
        format!("PEPTIDE1{{[ac].{NME_GLN}.[am]}}$$$$V2.0"),
        format!("PEPTIDE1{{[ac].{HCHA}.[am]}}$$$$V2.0"),
        format!("PEPTIDE1{{[ac].{NME_ALA}.[am]}}$$$$V2.0"),
        format!("PEPTIDE1{{[ac].{NME_LEU}.[am]}}$$$$V2.0"),
    ] {
        plain();
        let want = inchi(&built(&helm));
        let d = crate::residue_lib::paste(&helm, &Doc::default()).unwrap().0;
        let labels: Vec<&str> = d.atoms.iter().map(|a| a.e.as_str()).filter(|e| matches!(*e, "Ac" | "NH2")).collect();
        assert_eq!(labels.len(), 2, "{helm}: {labels:?}");
        let h = copied(&d).unwrap_or_else(|e| panic!("{helm}: {e}"));
        assert_eq!(units(&h), ["ac", "*", "am"], "{helm}: {h}");
        assert_eq!(inchi(&built(&h)), want, "{helm}: {h}");
        assert_eq!(inchi(&crate::labels::expanded(&d)), want, "{helm}: pasted");
        let again = crate::residue_lib::paste(&h, &Doc::default()).unwrap().0;
        assert_eq!(copied(&again).as_deref(), Ok(h.as_str()), "{helm}: pasted copy");
    }
    for helm in [format!("PEPTIDE1{{{NME_GLN}.[am]}}$$$$V2.0"), format!("PEPTIDE1{{[ac].{NME_GLN}}}$$$$V2.0")] {
        plain();
        let d = crate::residue_lib::paste(&helm, &Doc::default()).unwrap().0;
        assert!(copied(&d).is_err(), "{helm}");
        assert_eq!(monomer_nodes(&d.cdxml()), 0, "{helm}");
    }
    plain();
}

/// Guard: molecules that are no chain of inline residues are saved as
/// atoms: the review-22 ACE inhibitors and hydantoins, tadalafil (a
/// diketopiperazine Copy As HELM reads as a ring of two inline residues),
/// the X9b dipeptide shapes, N-acyl amino acids and amides whose acyl is no
/// `ac` cap, whose amide is no NH2 or whose amine sits on a β-carbon, and
/// drugs with amides (lacosamide, levetiracetam, aspartame's ester).
#[test]
fn small_molecules_are_never_saved_as_monomers() {
    plain();
    for smi in [
        "CCOC(=O)[C@H](CCc1ccccc1)N[C@@H](C)C(=O)N1[C@H]2CCC[C@H]2C[C@H]1C(O)=O",
        "CCC[C@H](N[C@@H](C)C(=O)N1[C@H]2CCCC[C@H]2C[C@H]1C(O)=O)C(=O)OCC",
        "CCOC(=O)[C@H](CCc1ccccc1)N[C@@H](C)C(=O)N1Cc2ccccc2C[C@H]1C(O)=O",
        "O=C1CNC(=O)N1",
        "CC1(C)NC(=O)NC1=O",
        "CN1CC(=O)N2[C@H](c3ccc4c(c3)OCO4)c3[nH]c4ccccc4c3C[C@@H]2C1=O",
        "CN(C)[C@@H](C)C(=O)N(C)[C@@H](CC(C)C)C(=O)O",
        "CN[C@@H](C)C(=O)N(C)[C@@H](CC(C)C)C(=O)OC",
        "CN[C@@H](C)C(=O)N(C)[C@@H](CC(C)C)C(=O)NC",
        "CC(=O)N(C)[C@@H](CCC(N)=O)C(=O)O",
        "CC(=O)N(C)[C@@H](CCC(N)=O)C(=O)NC",
        "CC(=O)NCCC(N)=O",
        "CC(=O)N(C)CC(C)C(N)=O",
        "CCC(=O)N(C)[C@@H](CC(C)C)C(N)=O",
        "CN[C@@H](CC(C)C)C(N)=O",
        "COC[C@@H](NC(C)=O)C(=O)NCc1ccccc1",
        "CC[C@H](C(N)=O)N1CCCC1=O",
        "COC(=O)[C@H](Cc1ccccc1)NC(=O)[C@@H](N)CC(=O)O",
    ] {
        let d = Doc::from_smiles(smi).unwrap_or_else(|e| panic!("{smi}: {e}"));
        assert_eq!(monomer_nodes(&d.cdxml()), 0, "{smi}: saved as monomers");
        // No chain of inline residues only either. (Tadalafil copies as a
        // cyclic one and aspartame as `D.[…]`, both older than R23; neither
        // is saved as monomers.)
        if !smi.contains("OCO4") {
            let got = copied(&d);
            assert!(!matches!(&got, Ok(h) if units(h).iter().all(|u| matches!(u.as_str(), "*" | "ac" | "am"))), "{smi}: {got:?}");
        }
    }
    // A single inline residue between caps drawn atom by atom is that chain
    // (as Ac-Ala-NH2 drawn so is `[ac].A.[am]`), its acetyl and NH2 atoms
    // no cap labels: it keeps its atoms in the file.
    let d = Doc::from_smiles("CC(=O)N(C)[C@@H](CCC(N)=O)C(N)=O").unwrap();
    assert!(copied(&d).is_ok_and(|h| units(&h) == ["ac", "*", "am"]));
    assert_eq!(monomer_nodes(&d.cdxml()), 0);
    plain();
}

/// Guard: no molecule of the dictionary, of the built-in nicknames (each
/// `*` drawn as a methyl) or of the InChI corpus is saved as monomers.
#[test]
fn corpus_molecules_are_never_saved_as_monomers() {
    plain();
    let mut bad = vec![];
    let all = corpus_docs();
    assert!(all.len() > 2500, "{}", all.len());
    for (name, d) in all {
        if monomer_nodes(&d.cdxml()) > 0 {
            bad.push(name);
        }
    }
    plain();
    assert!(bad.is_empty(), "{bad:?}");
}

/// Corpus molecules (dictionary, built-in nicknames with `*` as a methyl,
/// InChI corpus): (source name, drawing).
pub(crate) fn corpus_docs() -> Vec<(String, Doc)> {
    let mut out = vec![];
    let mut seen = std::collections::HashSet::new();
    for (name, smi) in crate::names::all() {
        if seen.insert(*smi) {
            if let Ok(d) = Doc::from_smiles(smi) {
                out.push((format!("dict {name}"), d));
            }
        }
    }
    for (name, smi) in crate::nicknames::BUILTIN.iter() {
        let s = smi.replace("[*]", "C").replace('*', "C").replace("[R]", "C").replace("[N,O]", "N");
        if let Ok(d) = Doc::from_smiles(&s) {
            out.push((format!("nick {name}"), d));
        }
    }
    for r in crate::tests_r5_3::corpus() {
        if let Ok(d) = crate::tests_r5_3::drawing(&r) {
            out.push((format!("inchi {}", r.name), d));
        }
    }
    out
}

/// Files for the ChemScript oracle and the lead's window check
/// (`BONDPAPER_CHECK_DIR`), each as CDXML and CDX: the X9d chains pasted
/// (`r23_1_x9d_<name>`, monomer nodes only). `r23_1_want.tsv` gives each
/// file's InChI (the HELM build's) and Bondpaper's Copy As HELM. The
/// round-22 `r22_1_x9b_*` files (`tests_r22_1_chains::write_r22_1_check_files`)
/// are written in this form too now. Run
/// `tests_verify17::write_r17_check_index` afterwards for `tools/cs_check.py`.
#[test]
#[ignore]
fn write_r23_1_check_files() {
    let Ok(dir) = std::env::var("BONDPAPER_CHECK_DIR") else { return };
    let dir = std::path::PathBuf::from(dir);
    std::fs::create_dir_all(&dir).unwrap();
    let mut tsv = String::from("file\tInChI\tCopy As HELM\n");
    for (name, helm) in x9d_helms() {
        plain();
        let want = inchi(&built(&helm));
        let d = crate::residue_lib::paste(&helm, &Doc::default()).unwrap().0;
        let file = format!("r23_1_x9d_{name}");
        for ext in ["cdxml", "cdx"] {
            std::fs::write(dir.join(format!("{file}.{ext}")), crate::savefmt::encode(&d, ext, true, "").unwrap()).unwrap();
        }
        tsv += &format!("{file}\t{want}\t{}\n", copied(&d).unwrap_or_default());
    }
    std::fs::write(dir.join("r23_1_want.tsv"), tsv).unwrap();
    plain();
}
