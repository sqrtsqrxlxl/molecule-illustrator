//! R21-1: small stereo and cap leftovers.
//!
//! - (a) X9: a C-terminal cap (`[am]`, and the other end caps of the
//!   library) right after an inline residue stays the chain's terminus,
//!   bonded to that residue, on paste and when a drawing is read back.
//! - (b) X10: (R)/(S) for centres with a lone pair or a formal double bond
//!   to O/S/N (sulfoxides, sulfinamides, sulfinates, sulfoximines,
//!   phosphines, P=O/P=S centres, sulfonium, onium and N-oxide centres),
//!   each equal to ChemScript's CIP label of the same SMILES.
use crate::commands::Cmd;
use crate::editor::Editor;
use crate::model::Doc;

pub(crate) const NME_ALA: &str = crate::tests_verify18::NME_ALA;
pub(crate) const NME_LEU: &str = crate::tests_verify18::NME_LEU;
pub(crate) const HCHA: &str = crate::tests_verify20::HCHA;
/// N-methylglutamine: a primary amide in the side chain, not at R2.
pub(crate) const NME_GLN: &str = "[CN([*:1])[C@@H](CCC(N)=O)C([*:2])=O]";

fn plain() {
    crate::monomer_libs::reset_test_state();
}
fn built(helm: &str) -> Doc {
    crate::helm_build::structure(helm, crate::monomers::global()).unwrap_or_else(|e| panic!("{helm}: {e}"))
}
pub(crate) fn copied(d: &Doc) -> Result<String, String> {
    Editor { doc: d.clone(), ..Default::default() }.copy_as_text(Cmd::CopyHelm)
}
fn inchi(d: &Doc) -> String {
    crate::inchi::inchi(d).unwrap_or_else(|e| format!("ERR {e}"))
}
fn through(d: &Doc, ext: &str) -> Doc {
    let bytes = crate::savefmt::encode(d, ext, true, "").unwrap();
    plain();
    if ext == "cdx" {
        Doc::from_cdx(&bytes).unwrap()
    } else {
        Doc::parse(&String::from_utf8_lossy(&bytes), ext).unwrap()
    }
}

/// The units of a one-polymer HELM: library symbols as they are, each
/// inline residue as `*` (its SMILES may be spelled another way).
fn units(helm: &str) -> Vec<String> {
    let h = crate::helm::Helm::parse(helm).unwrap();
    h.polymers[0].expanded(crate::helm_build::MAX_MONOMERS).unwrap().iter().map(|e| if e.id.contains("[*:") { "*".into() } else { e.id.clone() }).collect()
}

/// (a) Chains whose `[am]` follows an inline residue paste as residue
/// labels with the inline residue's atoms and an NH2 terminus bonded to its
/// carbonyl, copy back as the HELM they came from (the cap as `[am]`, not
/// a bigger inline residue), keep that through CDXML and CDX (written in
/// the monomer form), and are the same molecule. Before, `[am]` was read
/// as part of the residue (`[…C(N)=O]`), so the chain was drawn atom by atom.
#[test]
fn c_terminal_cap_after_an_inline_residue_stays_the_terminus() {
    for helm in [
        format!("PEPTIDE1{{G.L.{NME_LEU}.[am]}}$$$$V2.0"),
        format!("PEPTIDE1{{G.{HCHA}.[am]}}$$$$V2.0"),
        format!("PEPTIDE1{{[ac].{NME_ALA}.F.{NME_LEU}.[am]}}$$$$V2.0"),
        format!("PEPTIDE1{{A.{HCHA}.{NME_LEU}.[am]}}$$$$V2.0"),
        format!("PEPTIDE1{{[ac].G.{HCHA}.[am]}}$$$$V2.0"),
        format!("PEPTIDE1{{L.{NME_GLN}.[am]}}$$$$V2.0"),
    ] {
        plain();
        let full = built(&helm);
        let want = inchi(&full);
        let d = crate::residue_lib::paste(&helm, &Doc::default()).unwrap().0;
        assert!(!crate::biopoly::chains(&d).is_empty(), "{helm}: drawn as atoms");
        assert!(d.atoms.iter().any(|a| a.e == "NH2"), "{helm}: no NH2 terminus");
        assert_eq!(inchi(&crate::labels::expanded(&d)), want, "{helm}");
        let h = copied(&d).unwrap();
        assert_eq!(units(&h), units(&helm), "{helm}: copied as {h}");
        assert_eq!(inchi(&built(&h)), want, "{helm}: {h}");
        // R22-1 (X9c): saved in the monomer form, the cap as an `am` node.
        assert!(d.cdxml().contains(r#"<s font="3" size="10">am</s>"#), "{helm}");
        for ext in ["cdxml", "cdx"] {
            let r = through(&d, ext);
            assert!(!crate::biopoly::chains(&r).is_empty(), "{helm} {ext}: reopened as atoms");
            assert_eq!(copied(&r).unwrap(), h, "{helm} {ext}");
        }
        // Every atom drawn (the full structure): Copy As HELM reads the cap.
        let h2 = copied(&full).unwrap_or_else(|e| panic!("{helm}: atoms: {e}"));
        assert_eq!(units(&h2), units(&helm), "{helm}: atoms copied as {h2}");
        assert_eq!(inchi(&built(&h2)), want, "{helm}: {h2}");
    }
    plain();
}

/// (a) The cap is split off only at the backbone carbonyl: a primary amide
/// in an inline residue's side chain (N-methylglutamine) at the chain's
/// end stays in the residue, and a free acid stays a free acid.
#[test]
fn side_chain_amides_of_inline_residues_stay_whole() {
    for helm in [format!("PEPTIDE1{{L.{NME_GLN}}}$$$$V2.0"), format!("PEPTIDE1{{[ac].{NME_GLN}.G}}$$$$V2.0"), format!("PEPTIDE1{{G.{HCHA}}}$$$$V2.0")] {
        plain();
        let full = built(&helm);
        for d in [crate::residue_lib::paste(&helm, &Doc::default()).unwrap().0, full.clone()] {
            let h = copied(&d).unwrap_or_else(|e| panic!("{helm}: {e}"));
            assert!(!h.contains("[am]"), "{helm}: {h}");
            assert_eq!(inchi(&built(&h)), inchi(&full), "{helm}: {h}");
        }
    }
    plain();
}

/// (b) The named cases of the backlog: (R)-methyl p-tolyl sulfoxide, a
/// P-stereogenic phosphine oxide and a sulfonium ion show (R)/(S) (equal
/// to ChemScript's label and to the InChI's parity: the mirror image has
/// the other label and the other `/m`); achiral DMSO and a phosphinate
/// anion show none.
#[test]
fn lone_pair_and_phosphoryl_centres_are_labelled() {
    for (smi, at, want) in [
        ("C[S@@](=O)c1ccc(C)cc1", 1, 'R'),
        ("C[P@](=O)(c1ccccc1)c1ccccc1OC", 1, 'S'),
        ("C[S@@+](CC)CCC", 1, 'S'),
    ] {
        let d = Doc::from_smiles(smi).unwrap();
        let s = d.stereo();
        assert!(s.centres.contains(&(at, Some(want))), "{smi}: {:?}", s.centres);
        let mirror = Doc::from_smiles(&smi.replace("@@", "!").replace('@', "@@").replace('!', "@")).unwrap();
        let other = if want == 'R' { 'S' } else { 'R' };
        assert!(mirror.stereo().centres.contains(&(at, Some(other))), "{smi} mirrored");
        let (a, b) = (inchi(&d), inchi(&mirror));
        assert!(a.contains("/m") && b.contains("/m") && a != b, "{smi}: {a} / {b}");
        // The CIP ranking puts the lone pair last.
        if d.atoms[at].e == "S" && d.atoms[at].q == 0 {
            assert_eq!(d.cip_rank(at).unwrap().last(), Some(&crate::stereo::Sub::Lp), "{smi}");
        }
    }
    // (R22-1: a free acid, `C[P@@](=O)(O)CC`, is labelled now, as by
    // ChemScript; `tests_r22_1`.)
    for smi in ["CS(=O)C", "C[S@@](=O)C", "C[P@@](=O)([O-])CC", "CS(=O)(=O)CC", "C[N@@](CC)CCC", "C[N@@]1CC1C", "CP(C)C", "C[S+](C)CC", "CP(=O)(C)CC"] {
        let d = Doc::from_smiles(smi).unwrap();
        let s = d.stereo();
        assert!(s.centres.iter().all(|c| d.atoms[c.0].e == "C"), "{smi}: {:?}", s.centres);
    }
}

/// (b) Every ChemScript case: Bondpaper's labels of the drawing it makes
/// of the SMILES equal ChemScript's labels of that SMILES (R and S at
/// every centre, none where ChemScript gives none).
#[test]
fn cip_labels_match_chemscript() {
    assert!(CIP_CASES.len() >= 30);
    let mut bad = vec![];
    for &(smi, want) in CIP_CASES {
        let d = Doc::from_smiles(smi).unwrap_or_else(|e| panic!("{smi}: {e}"));
        let got = labels(&d);
        if got != want {
            bad.push(format!("{smi}: {got} want {want}"))
        }
    }
    assert!(bad.is_empty(), "{}", bad.join("\n"));
}

/// (b) A labelled lone-pair centre keeps its label through Clean Up, a
/// flip and the files, and changes it with a mirror flip of the wedge
/// (the label follows the drawing's configuration, like the InChI).
#[test]
fn lone_pair_labels_follow_the_drawing() {
    for smi in ["C[S@@](=O)c1ccc(C)cc1", "CO[P@@](=O)(OCC)C", "C[S@](=O)(=NC)c1ccccc1", "COc1ccccc1[P@](C)c1ccccc1", "C[S@@+](CC)CCC"] {
        let d = Doc::from_smiles(smi).unwrap();
        let want = labels(&d);
        assert!(!want.is_empty(), "{smi}");
        let w = inchi(&d);
        let kinds = |l: &str| {
            let mut v: Vec<String> = l.split(' ').map(|x| x.chars().filter(|c| !c.is_ascii_digit()).collect()).collect();
            v.sort();
            v
        };
        for ext in ["cdxml", "cdx", "mol"] {
            let r = through(&d, ext);
            // (A file may list the atoms in another order.)
            assert_eq!(kinds(&labels(&r)), kinds(&want), "{smi} {ext}");
            assert_eq!(inchi(&r), w, "{smi} {ext}");
        }
        let invert = |l: String| l.replace("=R", "=x").replace("=S", "=R").replace("=x", "=S");
        let ctx = eframe::egui::Context::default();
        let mut e = Editor { doc: d.clone(), ..Default::default() };
        e.selection.atoms = (0..d.atoms.len()).collect();
        e.exec(Cmd::CleanUpStructure, &ctx);
        assert_eq!(labels(&e.doc), want, "{smi}: Clean Up");
        assert_eq!(inchi(&e.doc), w, "{smi}: Clean Up");
        // A flip draws the mirror image: every label changes.
        e.selection.atoms = (0..d.atoms.len()).collect();
        e.exec(Cmd::FlipH, &ctx);
        assert_eq!(invert(labels(&e.doc)), want, "{smi}: flip");
        assert_ne!(inchi(&e.doc), w, "{smi}: flip");
        // So does inverting every wedge.
        let mut m = d.clone();
        for b in &mut m.bonds {
            b.2 = match b.2 {
                4 => 5,
                5 => 4,
                k => k,
            }
        }
        assert_eq!(invert(labels(&m)), want, "{smi}: mirrored wedges");
    }
}

/// (SMILES, (R)/(S) at each centre in atom order, as ChemScript 23's
/// `DetectAtomStereoCIP` gives them for the same SMILES and for the molfile
/// Bondpaper writes of it; checked with `R21_CIP=<dir>` and
/// `tools/cs_cip.py`, 53 cases, 0 differences). Free acids and
/// hydrogen-bearing lone-pair centres (R22-1) are in
/// `tests_r22_1::CIP_CASES_R22`.
pub(crate) const CIP_CASES: &[(&str, &str)] = &[
    ("C[S@@](=O)CC", "S2=R"),
    ("C[S@](=O)c1ccc(C)cc1", "S2=S"),
    ("C[S@@+]([O-])CC", "S2=R"),
    ("COc1ccc2[nH]c([S@@](=O)Cc3ncc(C)c(OC)c3C)nc2c1", "S9=S"),
    ("NC(=O)C[S@@](=O)C(c1ccccc1)c1ccccc1", "S5=R"),
    ("CC(C)(C)[S@@](N)=O", "S5=S"),
    ("CN[S@@](=O)CC", "S3=S"),
    ("CO[S@@](=O)CC", "S3=R"),
    ("CC[S@@](=O)OC", "S3=S"),
    ("Cc1ccc(cc1)[S@](=O)O[C@@H]1C[C@H](C)CC[C@H]1C(C)C", "S8=R C11=R C13=R C17=S"),
    ("C[S@@](=O)(=N)CC", "S2=S"),
    ("C[S@](=O)(=NC)c1ccccc1", "S2=R"),
    ("C[Se@@](=O)CC", "Se2=R"),
    ("C[S@@+](CC)CCC", "S2=S"),
    ("C[P@@](CC)CCC", "P2=S"),
    ("COc1ccccc1[P@](C)c1ccccc1", "P9=R"),
    ("COc1ccccc1[P@@](CC[P@](c1ccccc1)c1ccccc1OC)c1ccccc1", "P9=S P12=R"),
    ("C[P@@](=O)(CC)CCC", "P2=R"),
    ("C[P@](=O)(c1ccccc1)c1ccccc1OC", "P2=S"),
    ("C[P@@](=O)(OC)CC", "P2=R"),
    ("CO[P@@](=O)(OCC)C", "P3=R"),
    ("CO[P@@](=O)(OCC)OCCC", "P3=S"),
    ("C[P@@](=S)(OC)CC", "P2=S"),
    ("C[P@@](=NC)(CC)CCC", "P2=R"),
    ("C[As@@](CC)CCC", "As2=S"),
    ("C[P@@+](CC)(CCC)c1ccccc1", "P2=R"),
    ("C[N@@+](CC)(CCC)c1ccccc1", "N2=R"),
    ("C[N@@+]([O-])(CC)CCC", "N2=R"),
    ("C[C@H]1CC[S@](=O)C1", "C2=S S5=S"),
    ("C[S@](=O)c1ccc(cc1)[S@@](=O)C", "S2=S S10=S"),
    ("ClCCN(CCCl)[P@]1(=O)NCCCO1", "P8=S"),
    ("CC(C)OC(=O)[C@@H](C)N[P@](=O)(OC[C@@H]1O[C@@H](n2ccc(=O)[nH]c2=O)[C@](C)(F)[C@@H]1O)Oc1ccccc1", "C7=R P10=S C14=S C16=R C25=R C28=R"),
    ("N[C@@H](CC[S@@](C)=O)C(=O)O", "C2=S S5=R"),
    ("C[S@@](=O)CCCCN=C=S", "S2=R"),
    ("N[C@@H](C[S@@](=O)CC=C)C(=O)O", "C2=R S4=S"),
    ("CC[P@](=S)(OCC)Oc1ccccc1", "P3=S"),
    ("[2H]C([2H])([2H])[S@@](=O)C", "S5=S"),
    ("CS(=O)C", ""),
    ("C[P@@](=O)([O-])CC", ""),
    ("CS(=O)(=O)CC", ""),
    ("C[N@@](CC)CCC", ""),
    ("C[N@@]1CC1C", ""),
    ("CP(C)C", ""),
    ("C[S+](C)CC", ""),
    ("CP(=O)(C)CC", ""),
    ("COP(=O)(OC)OCC", ""),
    ("C[C@H](P(=O)(C)C)P(OC)OC", "C2=R"),
    ("C[C@H](S(=O)C)SC(C)(C)C", "C2=S"),
    ("C[C@H](S(=O)(=O)C)[S@@](=O)CC", "C2=S S7=S"),
    ("C[C@@H](P(=O)(OC)OC)P(=S)(C)C", "C2=S"),
    ("O[C@@H](C)S(=O)(=O)O", "C2=R"),
    ("N[C@@H](CS(=O)(=O)N)C(=O)O", "C2=R"),
    ("C[C@H](C(=S)C)S(C)", "C2=R"),
];

/// Labels of a drawing as `S2=R C5=S` (element and 1-based atom number).
pub(crate) fn labels(d: &Doc) -> String {
    d.stereo()
        .centres
        .iter()
        .filter_map(|&(i, c)| c.map(|c| format!("{}{}={c}", d.atoms[i].e, i + 1)))
        .collect::<Vec<_>>()
        .join(" ")
}

/// With `R21_CIP=<dir>`: writes each case's molfile (the drawing
/// Bondpaper made of the SMILES, wedges included) and `want.tsv` (name,
/// SMILES, Bondpaper's labels) for `tools/cs_cip.py`. With `R21_CIP_IN` a
/// file of `name<TAB>SMILES` lines replaces the built-in cases.
#[test]
fn dump_cip_cases() {
    let Ok(dir) = std::env::var("R21_CIP") else { return };
    let mut rows: Vec<(String, String)> = CIP_CASES.iter().enumerate().map(|(k, c)| (format!("cip{k:02}"), c.0.to_string())).collect();
    rows.extend(crate::tests_r22_1::CIP_CASES_R22.iter().enumerate().map(|(k, c)| (format!("x22_cip{k:02}"), c.0.to_string())));
    if let Ok(f) = std::env::var("R21_CIP_IN") {
        rows = std::fs::read_to_string(f)
            .unwrap()
            .lines()
            .filter_map(|l| l.split_once('\t').map(|(a, b)| (a.to_string(), b.to_string())))
            .collect();
    }
    let mut tsv = String::new();
    for (name, smi) in rows {
        let Ok(d) = Doc::from_smiles(&smi) else {
            tsv += &format!("{name}\t{smi}\tERR\n");
            continue;
        };
        std::fs::write(format!("{dir}/{name}.mol"), d.to_mol().unwrap()).unwrap();
        // (R22-1: and Bondpaper's own SMILES of the drawing, for inputs
        // ChemScript cannot read, such as `C[P@H]Ph`.)
        tsv += &format!("{name}\t{smi}\t{}\t{}\n", labels(&d), d.smiles().unwrap_or_default());
    }
    std::fs::write(format!("{dir}/want.tsv"), tsv).unwrap();
}

/// (c) Review-20's open InChI difference: the isotopic layer takes the
/// numbering that puts the isotope first among the equivalent numberings
/// of the connection table, not one the main layer's stereo picked, and
/// its stereo layer is read in that numbering (ChemScript 23's InChI of
/// the same SMILES).
#[test]
fn isotopic_layer_numbering_follows_the_isotope() {
    for (smi, want) in [
        (
            "[C@@H]1(CC)CC(C(=O)O)C([2H])(CC)CC1C(=O)O",
            "InChI=1S/C12H20O4/c1-3-7-5-10(12(15)16)8(4-2)6-9(7)11(13)14/h7-10H,3-6H2,1-2H3,(H,13,14)(H,15,16)/t7-,8?,9?,10?/m1/s1/i7D/t7?,8-,9?,10?",
        ),
        ("[2H]C[C@@H](C)O", "InChI=1S/C3H8O/c1-3(2)4/h3-4H,1-2H3/i1D/t3-/m0/s1"),
        ("C[C@H]1CC[C@@H]([2H])CC1", "InChI=1S/C7H14/c1-7-5-3-2-4-6-7/h7H,2-6H2,1H3/i2D/t2-,7+"),
        // Random symmetric rings with a CHD centre (147 checked, all equal).
        ("[C@@H]1(C)[C@H](CO)[C@@]([2H])(C)CC1", "InChI=1S/C8H16O/c1-6-3-4-7(2)8(6)5-9/h6-9H,3-5H2,1-2H3/t6-,7-/m0/s1/i6D/t6-,7-,8+"),
        ("[C@@H]1(CO)CC([2H])(CO)C1", "InChI=1S/C6H12O2/c7-3-5-1-6(2-5)4-8/h5-8H,1-4H2/t5-,6?/i5D/t5?,6-"),
        ("[C@]1([2H])(F)C(O)[C@H](O)[C@H](F)CC1", "InChI=1S/C6H10F2O2/c7-3-1-2-4(8)6(10)5(3)9/h3-6,9-10H,1-2H2/t3-,4+,5-,6?/m1/s1/i3D/t3-,4+,5?,6+/m0"),
        ("[C@@H]1(F)[C@H](CC)C([2H])(F)CC1", "InChI=1S/C7H12F2/c1-2-5-6(8)3-4-7(5)9/h5-7H,2-4H2,1H3/t5-,6-,7?/m0/s1/i6D/t5-,6?,7+/m1"),
        ("[C@H]1(F)CCC([2H])(F)CC1", "InChI=1S/C6H10F2/c7-5-1-2-6(8)4-3-5/h5-6H,1-4H2/t5-,6?/i5D/t5?,6-"),
        ("[C@@H]1(C(=O)O)[C@@H](CC)C([2H])(C(=O)O)CC1", "InChI=1S/C9H14O4/c1-2-5-6(8(10)11)3-4-7(5)9(12)13/h5-7H,2-4H2,1H3,(H,10,11)(H,12,13)/t5-,6+,7?/m1/s1/i6D/t5-,6?,7-/m0"),
        ("[C@H]1(O)C[C@]([2H])(O)[C@H]1(C(=O)O)", "InChI=1S/C5H8O4/c6-2-1-3(7)4(2)5(8)9/h2-4,6-7H,1H2,(H,8,9)/t2-,3-/m0/s1/i2D/t2-,3-,4+"),
        ("[C@H]1(O)[C@H](CO)C([2H])(O)C1(CO)", "InChI=1S/C6H12O4/c7-1-3-5(9)4(2-8)6(3)10/h3-10H,1-2H2/t3-,4?,5-,6?/m0/s1/i5D/t3-,4?,5?,6+/m1"),
        ("[C@]1([2H])(C)C[C@]([2H])(C)C[C@H]1(C)", "InChI=1S/C8H16/c1-6-4-7(2)8(3)5-6/h6-8H,4-5H2,1-3H3/t7-,8-/m1/s1/i6D,7D/t6-,7+,8+/m0"),
        ("C1(CO)C(C(=O)O)CC([2H])(CO)[C@H](C(=O)O)C1", "InChI=1S/C10H16O6/c11-3-5-1-7(9(13)14)6(4-12)2-8(5)10(15)16/h5-8,11-12H,1-4H2,(H,13,14)(H,15,16)/t5?,6?,7-,8?/m1/s1/i5D/t5?,6?,7?,8-"),
        ("[C@@H]1(C(=O)O)CC[C@]([2H])(C(=O)O)C(C)[C@@H]1(C)", "InChI=1S/C10H16O4/c1-5-6(2)8(10(13)14)4-3-7(5)9(11)12/h5-8H,3-4H2,1-2H3,(H,11,12)(H,13,14)/t5-,6?,7+,8-/m0/s1/i7D/t5?,6-,7-,8+"),
        ("C1([2H])(CC)CC[C@H](CC)CC1", "InChI=1S/C10H20/c1-3-9-5-7-10(4-2)8-6-9/h9-10H,3-8H2,1-2H3/t9-,10?/i9D/t9?,10-"),
    ] {
        let d = Doc::from_smiles(smi).unwrap();
        assert_eq!(inchi(&d), want, "{smi}");
    }
}

/// Files for the ChemScript oracle and the lead's window check
/// (`BONDPAPER_CHECK_DIR`), each as CDXML and CDX: the X9 chains pasted
/// from HELM (`r21_1_<name>`, `[am]` after an inline residue), each chiral
/// sulfoxide / phosphine oxide case alone (`r21_1_<name>`, also as a
/// molfile) and all of them on one sheet (`r21_1_stereo_sheet`).
/// `r21_1_want.tsv` gives each file's InChI (the HELM build's for the
/// chains) and Bondpaper's (R)/(S) labels.
#[test]
#[ignore]
fn write_r21_1_check_files() {
    let Ok(dir) = std::env::var("BONDPAPER_CHECK_DIR") else { return };
    let dir = std::path::PathBuf::from(dir);
    std::fs::create_dir_all(&dir).unwrap();
    let mut tsv = String::from("file\tInChI\tlabels\n");
    let save = |d: &Doc, file: &str, exts: &[&str]| {
        for ext in exts {
            let bytes = if *ext == "mol" { d.to_mol().unwrap().into_bytes() } else { crate::savefmt::encode(d, ext, true, "").unwrap() };
            std::fs::write(dir.join(format!("{file}.{ext}")), bytes).unwrap();
        }
    };
    for (name, helm) in [
        ("x9_GL_NMeLeu_am", format!("PEPTIDE1{{G.L.{NME_LEU}.[am]}}$$$$V2.0")),
        ("x9_ac_NMeAla_F_NMeLeu_am", format!("PEPTIDE1{{[ac].{NME_ALA}.F.{NME_LEU}.[am]}}$$$$V2.0")),
        ("x9_ac_G_Hcha_am", format!("PEPTIDE1{{[ac].G.{HCHA}.[am]}}$$$$V2.0")),
    ] {
        plain();
        let want = inchi(&built(&helm));
        let d = crate::residue_lib::paste(&helm, &Doc::default()).unwrap().0;
        let file = format!("r21_1_{name}");
        save(&d, &file, &["cdxml", "cdx"]);
        tsv += &format!("{file}\t{want}\t-\n");
    }
    plain();
    let sheet = [
        ("methyl_p_tolyl_sulfoxide_R", "C[S@@](=O)c1ccc(C)cc1"),
        ("esomeprazole", "COc1ccc2[nH]c([S@@](=O)Cc3ncc(C)c(OC)c3C)nc2c1"),
        ("armodafinil", "NC(=O)C[S@@](=O)C(c1ccccc1)c1ccccc1"),
        ("ellman_sulfinamide", "CC(C)(C)[S@@](N)=O"),
        ("andersen_ester", "Cc1ccc(cc1)[S@](=O)O[C@@H]1C[C@H](C)CC[C@H]1C(C)C"),
        ("sulfoximine", "C[S@](=O)(=NC)c1ccccc1"),
        ("pamp_oxide_S", "C[P@](=O)(c1ccccc1)c1ccccc1OC"),
        ("phosphinate_ester", "C[P@@](=O)(OC)CC"),
        ("phosphate_triester", "c1ccc(C)cc1O[P@@](=O)(OCC#N)OCCC"),
        ("cyclophosphamide", "ClCCN(CCCl)[P@]1(=O)NCCCO1"),
        ("sulfonium", "C[S@@+](CC)CCC"),
        ("dmso_no_label", "CS(=O)C"),
        ("phosphinic_acid", "C[P@@](=O)(O)CC"),
    ];
    for (name, smi) in sheet {
        let d = Doc::from_smiles(smi).unwrap_or_else(|e| panic!("{smi}: {e}"));
        let file = format!("r21_1_{name}");
        save(&d, &file, &["cdxml", "cdx", "mol"]);
        tsv += &format!("{file}\t{}\t{}\n", inchi(&d), labels(&d));
    }
    let all = sheet.iter().map(|s| s.1).collect::<Vec<_>>().join(".");
    let d = Doc::from_smiles(&all).unwrap();
    save(&d, "r21_1_stereo_sheet", &["cdxml", "cdx"]);
    tsv += &format!("r21_1_stereo_sheet\t{}\t{}\n", inchi(&d), labels(&d));
    std::fs::write(dir.join("r21_1_want.tsv"), tsv).unwrap();
    plain();
}
