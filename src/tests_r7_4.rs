//! R7-4: nickname built-ins (ChemDraw's names) and the generic residues
//! Asx, Glx and Xaa.
use crate::model::{Doc, L};
use crate::nickname_import::{read_nickname, smiles_formula};
use crate::nicknames;
use eframe::egui::Vec2 as V;

fn on_methyl(label: &str) -> Doc {
    let mut d = Doc::default();
    let a = d.add(V::ZERO, "C");
    let b = d.add(V::new(L, 0.), "C");
    d.link(a, b, 1);
    d.set_label(b, label);
    d
}

fn formula(d: &Doc) -> String {
    d.analyze().formula()
}

/// Formulas worked out by hand (attachment points not counted).
const EXPECTED: &[(&str, &str, usize)] = &[
    ("3'", "H", 1),
    ("5'", "HO", 1),
    ("5Urd", "C9H12N2O8P", 1),
    ("AAla", "C3H3NO", 2),
    ("Aca", "C10H19NO", 2),
    ("Ape", "C5H9NO", 2),
    ("Bac", "C2H2BrO", 1),
    ("Beoc", "C3H4BrO2", 1),
    ("Bnps", "C6H3BrNO2S", 1),
    ("Cbs", "C6H4ClO2S", 1),
    ("Cdf", "C2ClF2O", 1),
    ("DMB", "C9H11", 1),
    ("Dmt", "C15H15O2", 1),
    ("Dsu", "C8H14N2O3", 2),
    ("Ggu", "C5H7NO3", 2),
    ("Ips", "C6H4IO2S", 1),
    ("Mhoc", "C8H13O2", 1),
    ("Mpt", "C2H6PS", 1),
    ("Mtos", "C9H11O5S", 1),
    ("Mur", "C9H15NO6", 2),
    ("Mz", "C15H13N2O3", 1),
    ("Neu", "C9H15NO7", 2),
    ("Ngu", "CH3N4O2", 1),
    ("Pbp", "C6Br5", 1),
    ("Pht", "C8H5O3", 1),
    ("Pipoc", "C6H10NO2", 1),
    ("Poc", "C6H9O2", 1),
    ("Sbz", "C7H5O4S", 1),
    ("Tec", "C10H11O4S", 1),
    ("Tfp", "C3HF4O", 1),
    ("Trs", "C19H15S", 1),
    ("Za", "C8H8NO2", 1),
    ("Zae", "C10H12NO2", 1),
    ("S8", "S8", 0),
];

#[test]
fn new_builtins_have_the_expected_formulas() {
    for (name, f, stars) in EXPECTED {
        let smiles = nicknames::builtin(name).unwrap_or_else(|| panic!("{name} is not built in"));
        assert_eq!(smiles_formula(smiles), Some((f.to_string(), *stars)), "{name}");
    }
    // Names from the R7-4 list share the structure of an existing alias.
    for (a, b) in [("Bly", "bLys"), ("Bas", "bAsp"), ("xAhx", "Ahx"), ("Tosa", "NHTs"), ("Za", "NHCbz"), ("Dmt", "Mbh")] {
        assert_eq!(nicknames::builtin(a), nicknames::builtin(b), "{a} {b}");
        assert!(nicknames::aliases(a).contains(&b));
    }
    assert!(nicknames::BUILTIN.len() >= 535, "{}", nicknames::BUILTIN.len());
}

#[test]
fn typed_protecting_groups_expand() {
    // Typing Pht or DMB gives the group, not plain text.
    assert_eq!(formula(&on_methyl("Pht")), "C9H8O3");
    assert_eq!(formula(&on_methyl("DMB")), "C10H14");
    assert_eq!(formula(&on_methyl("Pipoc")), "C7H13NO2");
    let mut d = on_methyl("Mz");
    d.expand_label(1).unwrap();
    assert_eq!(formula(&d), "C16H16N2O3");
    // Chain ends of a nucleotide strand.
    assert_eq!(formula(&on_methyl("5'")), "CH4O");
    assert_eq!(formula(&on_methyl("3'")), "CH4");
}

#[test]
fn generic_residues_parse_and_write() {
    for (name, generic) in [("Xaa", "R"), ("Asx", "[N,O]"), ("Glx", "[N,O]")] {
        let smiles = nicknames::builtin(name).unwrap();
        let d = nicknames::parse(smiles).unwrap();
        assert_eq!(d.atoms.iter().filter(|a| a.e == generic).count(), 1, "{name}");
        assert!(d.atoms.iter().all(|a| a.map == 0));
        let back = nicknames::write(&d).unwrap();
        assert_eq!(smiles_formula(&back), smiles_formula(smiles), "{name} {back}");
    }
    assert_eq!(smiles_formula("*NC([R])C(=O)*"), Some(("C2H2NOR".into(), 2)));
    assert_eq!(smiles_formula("*NC(CC(=O)[N,O])C(=O)*"), Some(("C4H4NO2[N,O]".into(), 2)));
    // Plain SMILES still refuses generic atoms.
    assert!(Doc::from_smiles("C[R]").is_err());
}

#[test]
fn generic_residue_label_expands_with_its_generic_atom() {
    let mut d = Doc::default();
    let a = d.add(V::ZERO, "C");
    let b = d.add(V::new(L, 0.), "C");
    let c = d.add(V::new(2. * L, 0.), "C");
    d.link(a, b, 1);
    d.link(b, c, 1);
    d.set_label(b, "Xaa");
    d.expand_label(b).unwrap();
    assert_eq!(d.atoms.iter().filter(|x| x.e == "R").count(), 1);
    assert!(d.atoms.iter().any(|x| x.e == "N"));
    let mut d = on_methyl("Asx");
    d.expand_label(1).unwrap();
    assert_eq!(d.atoms.iter().filter(|x| x.e == "[N,O]").count(), 1);
}

#[test]
fn s8_label_on_a_lone_atom_is_cyclooctasulfur() {
    let mut d = Doc::default();
    let a = d.add(V::ZERO, "C");
    d.set_label(a, "S8");
    assert_eq!(formula(&d), "S8");
    d.expand_label(a).unwrap();
    assert_eq!(d.atoms.len(), 8);
    assert_eq!(d.bonds.len(), 8);
    // Inside a longer label S8 is not a nickname.
    assert!(!nicknames::longest_first().iter().any(|n| n == "S8"));
}

/// Hand-written ChemDraw-style residue documents with a GenericNickname R
/// and an N,O element list.
const FIXTURE_XAA: &str = r#"<?xml version="1.0" encoding="UTF-8" ?>
<CDXML BondLength="30"><page id="1"><fragment id="2" ConnectionOrder="9 10">
<n id="3" p="100 100" Element="7" NumHydrogens="1"/>
<n id="4" p="126 85"/>
<n id="5" p="126 55" NodeType="GenericNickname" GenericNickname="R"/>
<n id="6" p="152 100"/>
<n id="7" p="152 130" Element="8" NumHydrogens="0"/>
<n id="9" p="74 85" NodeType="ExternalConnectionPoint"/>
<n id="10" p="178 85" NodeType="ExternalConnectionPoint"/>
<b B="3" E="4"/><b B="4" E="5"/><b B="4" E="6"/><b B="6" E="7" Order="2"/>
<b B="3" E="9"/><b B="6" E="10"/>
</fragment></page></CDXML>"#;

const FIXTURE_ASX: &str = r#"<?xml version="1.0" encoding="UTF-8" ?>
<CDXML BondLength="30"><page id="1"><fragment id="2" ConnectionOrder="20 21">
<n id="3" p="100 100" Element="7" NumHydrogens="1"/>
<n id="4" p="126 85"/>
<n id="5" p="126 55"/>
<n id="6" p="152 40"/>
<n id="7" p="178 55" Element="8" NumHydrogens="0"/>
<n id="8" p="152 10" NodeType="ElementList" ElementList="7 8"/>
<n id="11" p="152 100"/>
<n id="12" p="152 130" Element="8" NumHydrogens="0"/>
<n id="20" p="74 85" NodeType="ExternalConnectionPoint"/>
<n id="21" p="178 85" NodeType="ExternalConnectionPoint"/>
<b B="3" E="4"/><b B="4" E="5"/><b B="5" E="6"/><b B="6" E="7" Order="2"/><b B="6" E="8"/>
<b B="4" E="11"/><b B="11" E="12" Order="2"/><b B="3" E="20"/><b B="11" E="21"/>
</fragment></page></CDXML>"#;

#[test]
fn import_reads_generic_residues() {
    let xaa = read_nickname(FIXTURE_XAA).unwrap();
    assert!(xaa.contains("[R]"), "{xaa}");
    assert_eq!(smiles_formula(&xaa), Some(("C2H2NOR".into(), 2)));
    let asx = read_nickname(FIXTURE_ASX).unwrap();
    assert!(asx.contains("[N,O]"), "{asx}");
    assert_eq!(smiles_formula(&asx), Some(("C4H4NO2[N,O]".into(), 2)));
    // The first attachment is the N terminus.
    let d = nicknames::parse(&asx).unwrap();
    let first = d.bonds.iter().find(|b| b.0 == 0 || b.1 == 0).unwrap();
    assert_eq!(d.atoms[first.0 + first.1].e, "N");
    // Both equal the built-ins: an import counts them as already built in.
    let dir = std::env::temp_dir().join(format!("bondpaper-r74-{}", std::process::id()));
    let _ = std::fs::remove_dir_all(&dir);
    std::fs::create_dir_all(&dir).unwrap();
    std::fs::write(dir.join("Xaa.cdxml"), FIXTURE_XAA).unwrap();
    std::fs::write(dir.join("Asx.cdxml"), FIXTURE_ASX).unwrap();
    let (r, define) = crate::nickname_import::scan_dir(&dir).unwrap();
    assert_eq!((r.same, r.skipped.len(), define.len()), (2, 0, 0), "{r:?}");
    let _ = std::fs::remove_dir_all(dir);
}

#[test]
fn new_labels_survive_cdxml() {
    for label in ["Xaa", "Asx", "Pht", "Mur", "5'"] {
        let d = on_methyl(label);
        let f = formula(&d);
        let back = Doc::parse(&d.cdxml(), "cdxml").unwrap();
        assert_eq!(formula(&back), f, "{label}");
    }
    let mut d = Doc::default();
    let a = d.add(V::ZERO, "C");
    d.set_label(a, "S8");
    let back = Doc::parse(&d.cdxml(), "cdxml").unwrap();
    assert_eq!(formula(&back), "S8");
}
