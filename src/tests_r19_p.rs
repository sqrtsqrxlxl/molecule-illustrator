//! R19-P: exports of residue labels are the molecule Expand Residues and
//! Copy As HELM give (`residue_export`).
//!
//! (a) Copy As SMILES, MOL V2000/V3000, InChI and CML of a drawing with
//! residue labels, and the inner fragments of label nodes in CDXML/CDX,
//! keep each residue's L/D configuration (and a sugar's) and the wedges
//! drawn on groups: before, a typed A-dK-F exported three undefined
//! centres.
//! (b) A group drawn on a residue's nitrogen that has no hydrogen left
//! replaces the drawn H terminus there (Boc on H-Pro is Boc-Pro, as Copy As
//! HELM read it); with no drawn H to replace, every export, Expand Residues
//! and Copy As HELM refuse with the same message instead of writing an
//! over-full nitrogen.
use crate::commands::Cmd;
use crate::editor::{Editor, Tool};
use crate::model::Doc;
use eframe::egui::vec2;

fn plain() {
    crate::monomer_libs::reset_test_state();
}
fn copy(d: &Doc, c: Cmd) -> Result<String, String> {
    Editor { doc: d.clone(), ..Default::default() }.copy_as_text(c)
}
fn inchi(d: &Doc) -> String {
    crate::inchi::inchi(d).unwrap_or_else(|e| panic!("inchi: {e}"))
}
/// The stereo layers of an InChI (`/t…`), empty when it has none.
fn stereo_layer(i: &str) -> String {
    i.split('/').filter(|l| l.starts_with('t') || l.starts_with('m') || l.starts_with('s')).collect::<Vec<_>>().join("/")
}
/// Expand Residues on every chain, as the menu command does.
pub(crate) fn expanded_by_command(d: &Doc) -> Result<Doc, String> {
    let has = |d: &Doc| (0..d.atoms.len()).any(|i| crate::biopoly::is_residue(d, i));
    let mut e = Editor { doc: d.clone(), ..Default::default() };
    for _ in 0..20 {
        if !has(&e.doc) {
            break;
        }
        e.selection.atoms = (0..e.doc.atoms.len()).collect();
        e.bio_expand();
        if let Some(err) = e.error.take() {
            return Err(err);
        }
    }
    Ok(e.doc)
}
/// Without the superatom S-groups, so the reader sees the written atoms.
fn atoms_only(mol: &str) -> String {
    let mut out = vec![];
    let mut skip = false;
    for l in mol.lines() {
        if l.starts_with("M  V30 BEGIN SGROUP") {
            skip = true;
            continue;
        }
        if l.starts_with("M  V30 END SGROUP") {
            skip = false;
            continue;
        }
        if skip || ["M  STY", "M  SAL", "M  SBL", "M  SMT", "M  SDS", "M  SAP"].iter().any(|p| l.starts_with(p)) {
            continue;
        }
        out.push(l);
    }
    out.join("\n") + "\n"
}
/// InChI of every export of `d`, by format.
pub(crate) fn exports(d: &Doc) -> Vec<(&'static str, Result<String, String>)> {
    let reread = |text: Result<String, String>, ext: &str| -> Result<String, String> {
        let t = text?;
        let back = if ext == "smi" { Doc::from_smiles(&t)? } else { Doc::parse(&t, ext)? };
        assert!(!crate::labels::has_custom(&back), "{ext}: read back with labels");
        crate::inchi::inchi(&back)
    };
    vec![
        ("InChI", copy(d, Cmd::CopyInchi)),
        ("SMILES", reread(copy(d, Cmd::CopySmiles), "smi")),
        ("MOL V2000", reread(copy(d, Cmd::CopyMolfile).map(|m| atoms_only(&m)), "mol")),
        ("MOL V3000", reread(copy(d, Cmd::CopyMolV3000).map(|m| atoms_only(&m)), "mol")),
        ("CML", reread(crate::cml::write(d), "cml")),
    ]
}

/// `text` typed with the Monomer tool, residues `ds` switched to D.
fn typed(text: &str, ds: &[usize]) -> Doc {
    let mut e = Editor { tool: Tool::Monomer, ..Default::default() };
    e.bio.set = 0;
    for c in text.chars() {
        assert!(e.hotkey_char(c), "{c}");
    }
    if !ds.is_empty() {
        let c = crate::biopoly::chains(&e.doc)[0].clone();
        e.selection.atoms = ds.iter().map(|&k| c.residues[k]).collect();
        e.bio_switch_stereo();
        e.selection = Default::default();
    }
    e.doc
}
fn pasted(helm: &str) -> Doc {
    crate::residue_lib::paste(helm, &Doc::default()).unwrap().0
}
fn built(helm: &str) -> Doc {
    crate::helm_build::structure(helm, crate::monomers::global()).unwrap()
}
/// `d` with another `group` drawn on residue `k` of its first chain.
fn with_group(mut d: Doc, k: usize, group: &str) -> Doc {
    let r = crate::biopoly::chains(&d)[0].residues[k];
    let p = d.atoms[r].p + vec2(25., -30.);
    let g = d.add(p, group);
    d.link(r, g, 1);
    d
}

// ------------------------------------------- (a) configuration in exports

/// AC (a): every export of a residue drawing is the molecule Expand
/// Residues draws and Copy As HELM builds, stereo layers included.
#[test]
fn every_export_keeps_residue_configuration() {
    plain();
    let cases: Vec<(&str, Doc, Option<&str>)> = vec![
        ("typed A-dK-F", typed("AKF", &[1]), Some("PEPTIDE1{A.[dK].F}$$$$V2.0")),
        ("pasted A-dK-F", pasted("PEPTIDE1{A.[dK].F}$$$$V2.0"), Some("PEPTIDE1{A.[dK].F}$$$$V2.0")),
        ("typed dA-K-dA", typed("AKA", &[0, 2]), Some("PEPTIDE1{[dA].K.[dA]}$$$$V2.0")),
        ("typed C-T-I-dP", typed("CTIP", &[3]), Some("PEPTIDE1{C.T.I.[dP]}$$$$V2.0")),
        ("head-to-tail ring", pasted("PEPTIDE1{A.[dF].L.G}$PEPTIDE1,PEPTIDE1,1:R1-4:R2$$$V2.0"), Some("PEPTIDE1{A.[dF].L.G}$PEPTIDE1,PEPTIDE1,1:R1-4:R2$$$V2.0")),
        ("disulfide", pasted("PEPTIDE1{C.A.C}$PEPTIDE1,PEPTIDE1,1:R3-3:R3$$$V2.0"), Some("PEPTIDE1{C.A.C}$PEPTIDE1,PEPTIDE1,1:R3-3:R3$$$V2.0")),
        ("RNA strand", pasted("RNA1{R(A)P.R(U)P.R(G)}$$$$V2.0"), Some("RNA1{R(A)P.R(U)P.R(G)}$$$$V2.0")),
        ("DNA strand", pasted("RNA1{[dR](A)P.[dR](T)}$$$$V2.0"), Some("RNA1{[dR](A)P.[dR](T)}$$$$V2.0")),
        ("Lys(Boc), D ends", crate::tests_r18_1::typed_with("AKA", &[0, 2], 1, "Boc"), None),
        ("N-methyl Ile", crate::tests_r18_1::typed_with("AIG", &[], 1, "C"), None),
    ];
    for (name, d, helm) in cases {
        let want = inchi(&expanded_by_command(&d).unwrap_or_else(|e| panic!("{name}: expand: {e}")));
        assert!(!stereo_layer(&want).is_empty(), "{name}: {want}");
        if let Some(h) = helm {
            assert_eq!(inchi(&built(h)), want, "{name}: the HELM's own molecule");
        }
        let copied = copy(&d, Cmd::CopyHelm).unwrap_or_else(|e| panic!("{name}: Copy As HELM: {e}"));
        assert_eq!(inchi(&built(&copied)), want, "{name}: Copy As HELM {copied}");
        for (how, got) in exports(&d) {
            assert_eq!(got.unwrap_or_else(|e| panic!("{name}: {how}: {e}")), want, "{name}: {how}");
        }
        // The shared expansion is the export expansion.
        assert_eq!(inchi(&crate::labels::expanded(&d)), want, "{name}: labels::expanded");
    }
    plain();
}

/// AC (a): the SMILES written for a D residue carries `@`/`@@` marks and
/// reads back as R (D-Lys) and S (L-Ala, L-Phe).
#[test]
fn smiles_of_a_d_residue_has_its_marks() {
    plain();
    let s = copy(&typed("AKF", &[1]), Cmd::CopySmiles).unwrap();
    assert_eq!(s.matches('@').count() - s.matches("@@").count(), 3, "{s}");
    let back = Doc::from_smiles(&s).unwrap();
    let mut cip: Vec<char> = back.stereo().centres.iter().filter_map(|c| c.1).collect();
    cip.sort_unstable();
    assert_eq!(cip, vec!['R', 'S', 'S'], "{s}");
    plain();
}

/// AC (a): the MOL keeps its superatom S-groups (one per residue label,
/// numbered on the written atoms) and wedges the residues' centres.
#[test]
fn molfile_has_wedges_and_its_superatoms() {
    plain();
    let d = typed("AKF", &[1]);
    let mol = copy(&d, Cmd::CopyMolfile).unwrap();
    // Ala, OH, D-Lys, Phe (the H terminus is an atom).
    assert_eq!(mol.matches("M  STY").count(), 4, "{mol}");
    for l in ["M  SMT   1 Ala", "D-Lys", "Phe"] {
        assert!(mol.contains(l), "{l}");
    }
    // Bond lines with a wedge (1) or hash (6) stereo flag.
    let wedges = mol.lines().filter(|l| l.len() >= 12 && !l.starts_with('M') && l.split_whitespace().count() == 7 && matches!(l.split_whitespace().nth(3), Some("1" | "6"))).count();
    assert!(wedges >= 3, "{mol}");
    // Read back whole (with its S-groups) it is the same molecule.
    let back = Doc::parse(&mol, "mol").unwrap();
    assert_eq!(inchi(&back), inchi(&expanded_by_command(&d).unwrap()));
    plain();
}

/// AC (a): the inner fragment of a residue's label node (CDXML text-label
/// form, the CDX the same tree) carries the residue's wedges, and the file
/// reopens as the same molecule.
#[test]
fn cdxml_label_fragments_carry_the_configuration() {
    plain();
    let d = typed("AKF", &[1]);
    let want = inchi(&expanded_by_command(&d).unwrap());
    let labels = crate::exchange_labels::Labels::new(&d);
    let mut next = 1000;
    let r = crate::biopoly::chains(&d)[0].residues[1];
    let node = labels.node(r, &|p: eframe::egui::Vec2| format!("{} {}", p.x, p.y), &mut next, None).unwrap();
    assert!(node.contains("Display=\"Wedge") || node.contains("Display=\"Hash"), "{node}");
    for (how, back) in [("cdxml", Doc::parse(&d.cdxml(), "cdxml").unwrap()), ("cdx", Doc::from_cdx(&d.to_cdx().unwrap()).unwrap())] {
        assert_eq!(inchi(&back), want, "{how}");
    }
    plain();
}

/// AC (a): wedges drawn on a group's own atoms are kept next to the
/// residues' configuration.
#[test]
fn drawn_group_keeps_its_own_wedge() {
    plain();
    // (S)-2-methylbutanoyl drawn on Lys's side chain, its centre wedged.
    let mut d = typed("AKA", &[]);
    let r = crate::biopoly::chains(&d)[0].residues[1];
    let p = d.atoms[r].p;
    let c1 = d.add(p + vec2(0., 30.), "C");
    let o = d.add(p + vec2(-26., 45.), "O");
    let c2 = d.add(p + vec2(26., 45.), "C");
    let me = d.add(p + vec2(52., 30.), "C");
    let et = d.add(p + vec2(26., 75.), "C");
    let et2 = d.add(p + vec2(52., 90.), "C");
    d.link(r, c1, 1);
    d.link(c1, o, 2);
    d.link(c1, c2, 1);
    d.link(c2, me, 4);
    d.link(c2, et, 1);
    d.link(et, et2, 1);
    let x = crate::labels::expanded(&d);
    let st = x.stereo();
    let defined = st.centres.iter().filter(|c| c.1.is_some()).count();
    assert_eq!(defined, 4, "three residues and the drawn centre");
    let want = inchi(&expanded_by_command(&d).unwrap());
    for (how, got) in exports(&d) {
        assert_eq!(got.unwrap(), want, "{how}");
    }
    // Mirrored drawn wedge: a different molecule.
    let k = d.find(c2, me).unwrap();
    d.bonds[k].2 = 5;
    assert_ne!(inchi(&crate::labels::expanded(&d)), want);
    plain();
}

/// The 3D preview starts from the same expansion.
#[test]
fn preview_expansion_is_configured() {
    plain();
    let d = typed("AKF", &[1]);
    let x = crate::labels::expanded(&d);
    assert_eq!(x.stereo().centres.iter().filter(|c| c.1.is_some()).count(), 3);
    // The drawing's own atoms come first (preview3d relies on it).
    for i in 0..d.atoms.len() {
        if !crate::labels::is_label(&d, i) {
            assert_eq!(x.atoms[i].e, d.atoms[i].e);
        }
    }
    plain();
}

// --------------------------------------------- (b) over-full nitrogens

fn overfull(d: &Doc) -> bool {
    let x = crate::labels::expanded(d);
    let v = x.valences();
    x.atoms.iter().enumerate().any(|(i, a)| a.q == 0 && v[i] > match a.e.as_str() { "C" => 4, "N" => 3, "O" => 2, _ => 99 })
}

/// AC (b): Boc drawn on an N-terminal Pro whose H terminus is drawn is
/// Boc-Pro: the group replaces the H. Every export, Expand Residues, Copy
/// As HELM and Analysis agree.
#[test]
fn group_on_n_terminal_pro_replaces_the_drawn_h() {
    plain();
    let d = crate::tests_r18_1::typed_with("PAG", &[], 0, "Boc");
    assert!(d.atoms.iter().any(|a| a.e == "H"), "H terminus drawn");
    let want = inchi(&Doc::from_smiles("CC(C)(C)OC(=O)N1CCC[C@H]1C(=O)N[C@@H](C)C(=O)NCC(=O)O").unwrap());
    assert!(!overfull(&d));
    let ex = expanded_by_command(&d).unwrap();
    assert_eq!(inchi(&ex), want, "Expand Residues");
    assert!(!ex.atoms.iter().any(|a| a.e == "H"), "the H terminus is gone");
    let h = copy(&d, Cmd::CopyHelm).unwrap();
    assert_eq!(inchi(&built(&h)), want, "Copy As HELM {h}");
    for (how, got) in exports(&d) {
        assert_eq!(got.unwrap(), want, "{how}");
    }
    assert_eq!(d.analyze().formula(), "C15H25N3O6");
    plain();
}

/// AC (b): two groups on an N-terminal Ile with its H drawn: one replaces
/// the H, N,N-dimethyl-Ile; with three, the nitrogen has no room and all
/// refuse.
#[test]
fn two_groups_on_n_terminal_ile() {
    plain();
    let d = with_group(crate::tests_r18_1::typed_with("IAG", &[], 0, "C"), 0, "C");
    let want = inchi(&Doc::from_smiles("CN(C)[C@@H]([C@@H](C)CC)C(=O)N[C@@H](C)C(=O)NCC(=O)O").unwrap());
    assert!(!overfull(&d));
    assert_eq!(inchi(&expanded_by_command(&d).unwrap()), want, "Expand Residues");
    let h = copy(&d, Cmd::CopyHelm).unwrap();
    assert_eq!(inchi(&built(&h)), want, "Copy As HELM {h}");
    for (how, got) in exports(&d) {
        assert_eq!(got.unwrap(), want, "{how}");
    }
    let three = with_group(d, 0, "C");
    refused_everywhere(&three, "Ile");
    plain();
}

/// The message every path gives, and Expand Residues changes nothing.
fn refused_everywhere(d: &Doc, residue: &str) {
    refused_everywhere_with(d, residue, "nitrogen")
}
fn refused_everywhere_with(d: &Doc, residue: &str, atom: &str) {
    let msg = crate::residue_export::prepared(d).err().unwrap_or_else(|| panic!("not refused"));
    assert!(msg.starts_with(residue) && msg.contains(atom), "{msg}");
    for c in [Cmd::CopyHelm, Cmd::CopySmiles, Cmd::CopyInchi, Cmd::CopyInchiKey, Cmd::CopyMolfile, Cmd::CopyMolV3000] {
        assert_eq!(copy(d, c).err().as_deref(), Some(msg.as_str()), "{c:?}");
    }
    assert_eq!(crate::cml::write(d).err().as_deref(), Some(msg.as_str()), "CML");
    let mut e = Editor { doc: d.clone(), ..Default::default() };
    e.selection.atoms = (0..e.doc.atoms.len()).collect();
    e.bio_expand();
    assert_eq!(e.error.as_deref(), Some(msg.as_str()), "Expand Residues");
    assert_eq!(e.doc.atoms.len(), d.atoms.len());
}

/// AC (b): a group on a Pro inside a chain (its nitrogen already has three
/// bonds) and two groups on an Ile inside a chain: no H to replace, so
/// every export, Copy As HELM and Expand Residues refuse with one message.
#[test]
fn overfull_nitrogens_inside_a_chain_are_refused() {
    plain();
    refused_everywhere(&crate::tests_r18_1::typed_with("APG", &[], 1, "C"), "Pro");
    refused_everywhere(&crate::tests_r18_1::typed_with("APG", &[], 1, "Boc"), "Pro");
    refused_everywhere(&with_group(crate::tests_r18_1::typed_with("AIG", &[], 1, "C"), 1, "C"), "Ile");
    // A group on N-terminal Pro with three groups beside the H: refused.
    refused_everywhere(&with_group(crate::tests_r18_1::typed_with("PAG", &[], 0, "C"), 0, "C"), "Pro");
    plain();
}

/// The cases that were valid stay as they were: one group on N-terminal
/// Ile with its H drawn (N-methyl), a group on Pro with no H terminus
/// drawn, Lys(Boc).
#[test]
fn valid_groups_are_unchanged() {
    plain();
    let d = crate::tests_r18_1::typed_with("IAG", &[], 0, "C");
    assert!(crate::residue_export::replaced_termini(&d, None).unwrap().is_empty());
    let want = inchi(&Doc::from_smiles("CN[C@@H]([C@@H](C)CC)C(=O)N[C@@H](C)C(=O)NCC(=O)O").unwrap());
    for (how, got) in exports(&d) {
        assert_eq!(got.unwrap(), want, "{how}");
    }
    let d = crate::tests_r18_1::typed_with("AKA", &[], 1, "Boc");
    assert!(crate::residue_export::replaced_termini(&d, None).unwrap().is_empty());
    assert!(matches!(crate::residue_export::prepared(&d), Ok(std::borrow::Cow::Borrowed(_))));
    plain();
}

/// A group drawn on a nucleotide whose phosphate takes it (found by the
/// review-19 fuzz): its phosphorus would have six bonds, so every path
/// refuses, Expand Residues included (it drew a six-bonded P before).
#[test]
fn a_group_on_a_full_phosphate_is_refused() {
    plain();
    let mut d = pasted("RNA1{R(C)P.R(G)}$$$$V2.0");
    let r = crate::biopoly::chains(&d)[0].residues[1];
    let a = d.add(d.atoms[r].p + vec2(10., 20.), "Cbz");
    d.link(r, a, 1);
    refused_everywhere_with(&d, "RNAG", "phosphorus");
    plain();
}
