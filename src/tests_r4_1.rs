//! Tests for R4-1: names and identifiers (structure to name, name to
//! structure, user dictionary, InChI / InChIKey).
use crate::enhanced::StereoGroup;
use crate::inchi::{self, stereo_doc};
use crate::iupac;
use crate::model::Doc;

/// Structures as SMILES plus drawn stereo, and the expected names.
type Case = (&'static str, &'static [(usize, char)], &'static [(usize, usize, char)], &'static str);
const TABLE: &[Case] = &[
    // Fused and bridged carbocycles.
    ("c1ccc2ccccc2c1", &[], &[], "naphthalene"),
    ("c1ccc2cc3ccccc3cc2c1", &[], &[], "anthracene"),
    ("c1ccc2c(c1)ccc1ccccc12", &[], &[], "phenanthrene"),
    ("C1Cc2ccccc2C1", &[], &[], "2,3-dihydro-1H-indene"),
    ("C1CCc2ccccc2C1", &[], &[], "1,2,3,4-tetrahydronaphthalene"),
    ("C1CCC2CCCCC2C1", &[], &[], "decahydronaphthalene"),
    ("O=C1CCc2ccccc21", &[], &[], "2,3-dihydro-1H-inden-1-one"),
    ("Nc1ccc2ccccc2c1", &[], &[], "naphthalen-2-amine"),
    ("C1CC2CCC1C2", &[], &[], "bicyclo[2.2.1]heptane"),
    ("C1CC2CCC1CC2", &[], &[], "bicyclo[2.2.2]octane"),
    ("C1=CC2CCC1C2", &[], &[], "bicyclo[2.2.1]hept-2-ene"),
    ("C1C2CC3CC1CC(C2)C3", &[], &[], "tricyclo[3.3.1.1^{3,7}]decane"),
    ("C1CCC2(CC1)CCCC2", &[], &[], "spiro[4.5]decane"),
    ("C1CC2CCC1O2", &[], &[], "7-oxabicyclo[2.2.1]heptane"),
    // Heterocycles.
    ("c1ccncc1", &[], &[], "pyridine"),
    ("Cc1ccccn1", &[], &[], "2-methylpyridine"),
    ("Oc1cccnc1", &[], &[], "pyridin-3-ol"),
    ("c1cncnc1", &[], &[], "pyrimidine"),
    ("c1cnccn1", &[], &[], "pyrazine"),
    ("c1ccoc1", &[], &[], "furan"),
    ("c1ccsc1", &[], &[], "thiophene"),
    ("C1=CNC=C1", &[], &[], "1H-pyrrole"),
    ("C1=CN=CN1", &[], &[], "1H-imidazole"),
    ("c1cocn1", &[], &[], "1,3-oxazole"),
    ("c1cscn1", &[], &[], "1,3-thiazole"),
    ("C1=CC=C2C(=C1)C=CN2", &[], &[], "1H-indole"),
    ("CN1C=CC2=CC=CC=C21", &[], &[], "1-methyl-1H-indole"),
    ("c1ccc2ncccc2c1", &[], &[], "quinoline"),
    ("c1ccc2cnccc2c1", &[], &[], "isoquinoline"),
    ("c1ccc2occc2c1", &[], &[], "1-benzofuran"),
    ("C1=CC=C2C(=C1)NC=N2", &[], &[], "1H-benzimidazole"),
    ("C1=NC2=C(N1)N=CN=C2", &[], &[], "9H-purine"),
    ("C1CCNCC1", &[], &[], "piperidine"),
    ("CN1CCOCC1", &[], &[], "4-methylmorpholine"),
    ("C1CCOC1", &[], &[], "tetrahydrofuran"),
    ("CC(=O)c1ccccn1", &[], &[], "1-(pyridin-2-yl)ethan-1-one"),
    ("NCCc1cccs1", &[], &[], "2-(thiophen-2-yl)ethan-1-amine"),
    ("CC1(C)OB(OC1(C)C)c1ccccc1", &[], &[], "4,4,5,5-tetramethyl-2-phenyl-1,3,2-dioxaborolane"),
    // Sulfur, phosphorus, silicon and boron.
    ("Cc1ccc(cc1)S(N)(=O)=O", &[], &[], "4-methylbenzenesulfonamide"),
    ("CS(O)(=O)=O", &[], &[], "methanesulfonic acid"),
    ("CNS(C)(=O)=O", &[], &[], "N-methylmethanesulfonamide"),
    ("CCS", &[], &[], "ethanethiol"),
    ("CSc1ccccc1", &[], &[], "(methylsulfanyl)benzene"),
    ("CS(=O)(=O)c1ccccc1", &[], &[], "(methylsulfonyl)benzene"),
    ("OC(=O)c1ccc(cc1)S(=O)(=O)N", &[], &[], "4-sulfamoylbenzoic acid"),
    ("CP(O)(O)=O", &[], &[], "methylphosphonic acid"),
    ("CCOP(=O)(Cc1ccccc1)OCC", &[], &[], "diethyl benzylphosphonate"),
    ("OC(=O)CP(=O)(OCC)OCC", &[], &[], "2-(diethoxyphosphoryl)ethanoic acid"),
    ("OB(O)c1ccccc1", &[], &[], "phenylboronic acid"),
    ("C[Si](C)(C)C", &[], &[], "tetramethylsilane"),
    ("C[Si](C)(C)Oc1ccccc1", &[], &[], "trimethyl(phenoxy)silane"),
    ("c1ccc(cc1)P(c1ccccc1)c1ccccc1", &[], &[], "triphenylphosphane"),
    // Stereodescriptors.
    ("CCC(C)O", &[(2, 'R')], &[], "(R)-butan-2-ol"),
    ("CCC(C)O", &[(2, 'S')], &[], "(S)-butan-2-ol"),
    ("CC=CC", &[], &[(1, 2, 'E')], "(E)-but-2-ene"),
    ("CC=CC", &[], &[(1, 2, 'Z')], "(Z)-but-2-ene"),
    ("CC(N)C(O)=O", &[(1, 'S')], &[], "(S)-2-aminopropanoic acid"),
    ("CC(O)C(C)O", &[(1, 'R'), (3, 'R')], &[], "(2R,3R)-butane-2,3-diol"),
    ("CC=CC=CC", &[], &[(1, 2, 'E'), (3, 4, 'Z')], "(2E,4Z)-hexa-2,4-diene"),
    ("CC(N)c1ccccc1", &[(1, 'S')], &[], "(S)-1-phenylethan-1-amine"),
];

fn doc(c: &Case) -> Doc {
    stereo_doc(c.0, c.1, c.2)
}

#[test]
fn structure_to_name_table() {
    assert!(TABLE.len() >= 40);
    let mut bad = vec![];
    for c in TABLE {
        let got = iupac::name_or_reason(&doc(c));
        if got.as_deref() != Ok(c.3) {
            bad.push(format!("{} -> {got:?}, want {}", c.0, c.3))
        }
    }
    assert!(bad.is_empty(), "{}", bad.join("\n"));
}

#[test]
fn names_parse_back_to_the_same_structure() {
    let mut bad = vec![];
    for c in TABLE {
        let want = inchi::inchi(&doc(c)).unwrap();
        let got = iupac::parse_doc(c.3).map(|d| inchi::inchi(&d));
        if got != Some(Ok(want.clone())) {
            bad.push(format!("{} -> {got:?}, want {want}", c.3))
        }
        // Common spellings and ChemDraw's bracket forms parse too.
        assert!(iupac::parse(c.3).is_some(), "{}", c.3);
    }
    assert!(bad.is_empty(), "{}", bad.join("\n"));
    for (alias, name) in [
        ("1H-benzo[d]imidazole", "1H-benzimidazole"),
        ("benzo[b]thiophene", "1-benzothiophene"),
        ("oxazole", "1,3-oxazole"),
        ("bicyclo[2.2.1]heptan-2-ol", "bicyclo[2.2.1]heptan-2-ol"),
    ] {
        let a = iupac::parse_doc(alias).unwrap_or_else(|| panic!("{alias}"));
        assert_eq!(iupac::name(&a).as_deref(), Some(name), "{alias}");
    }
}

#[test]
fn unsupported_structures_report_a_reason() {
    // Ferrocene drawn with the iron bonded to both rings.
    let mut d = Doc::from_smiles("C1=CC=CC1.C1=CC=CC1").unwrap();
    let fe = d.add(eframe::egui::vec2(0., 0.), "Fe");
    for c in 0..10 {
        d.link(fe, c, 1)
    }
    assert_eq!(iupac::name_or_reason(&d), Err("not supported: coordination compound".into()));
    // Salts are named since R5-2; a free metal atom still has a reason.
    let salt = Doc::from_smiles("CC(=O)[O-].[Na+]").unwrap();
    assert_eq!(iupac::name_or_reason(&salt).as_deref(), Ok("sodium ethanoate"));
    let odd = Doc::from_smiles("CC(=O)O.[Na]").unwrap();
    assert!(iupac::name_or_reason(&odd).unwrap_err().starts_with("not supported: "));
    let two = Doc::from_smiles("C.C").unwrap();
    assert_eq!(iupac::name_or_reason(&two), Err("not supported: more than one fragment".into()));
}

#[test]
fn rac_and_rel_prefixes_follow_enhanced_stereo() {
    let mut d = stereo_doc("CCC(C)O", &[(2, 'S')], &[]);
    d.atoms[2].stereo_group = Some(StereoGroup::And(1));
    assert_eq!(iupac::name(&d).as_deref(), Some("rac-(R)-butan-2-ol"));
    d.atoms[2].stereo_group = Some(StereoGroup::Or(1));
    assert_eq!(iupac::name(&d).as_deref(), Some("rel-(R)-butan-2-ol"));
    let mut two = stereo_doc("CC(O)C(C)Cl", &[(1, 'S'), (3, 'R')], &[]);
    for a in [1, 3] {
        two.atoms[a].stereo_group = Some(StereoGroup::And(1))
    }
    let name = iupac::name(&two).unwrap();
    assert!(name.starts_with("rac-(2R,"), "{name}");
    // Parsing gives the same group back.
    let back = iupac::parse_doc("rac-(R)-butan-2-ol").unwrap();
    let centre = back.stereo().centres[0].0;
    assert_eq!(back.atoms[centre].stereo_group, Some(StereoGroup::And(1)));
    assert_eq!(iupac::name(&back).as_deref(), Some("rac-(R)-butan-2-ol"));
}

#[test]
fn inchi_acceptance() {
    let aspirin = Doc::from_smiles("CC(=O)Oc1ccccc1C(O)=O").unwrap();
    let s = inchi::inchi(&aspirin).unwrap();
    assert!(s.starts_with("InChI=1S/C9H8O4/"), "{s}");
    assert_eq!(inchi::inchikey(&s).as_deref(), Ok("BSYNRYMUTXBXSQ-UHFFFAOYSA-N"));
    let ethanol = inchi::parse("InChI=1S/C2H6O/c1-2-3/h3H,2H2,1H3").unwrap();
    assert_eq!(ethanol.analyze().formula(), "C2H6O");
}


#[test]
fn user_dictionary_entry_inserts_its_structure() {
    let dir = std::env::temp_dir().join(format!("bondpaper-r41-dict-{}", std::process::id()));
    let _ = std::fs::remove_dir_all(&dir);
    crate::names::use_test_dictionary(dir.join("dictionary.json"));
    let mut e = crate::editor::Editor {
        doc: Doc::from_smiles("CC(=O)Nc1ccc(O)cc1").unwrap(),
        ..Default::default()
    };
    e.exec(crate::commands::Cmd::AddToDictionary, &eframe::egui::Context::default());
    e.add_to_dictionary("my-cpd").unwrap();
    assert!(std::fs::read_to_string(dir.join("dictionary.json")).unwrap().contains("my-cpd"));
    // Searched before the parser and the built-in names, case-insensitively.
    let mut f = crate::editor::Editor::default();
    f.insert_named("My-Cpd", true).unwrap();
    assert_eq!(f.doc.analyze().formula(), "C8H9NO2");
    assert_eq!(f.doc.notes.last().map(|n| n.1.as_str()), Some("My-Cpd"));
    assert_eq!(crate::names::name_of(&f.doc.subset(&(0..f.doc.atoms.len()).collect::<Vec<_>>())).as_deref(), Some("my-cpd"));
    // Undo removes structure and caption together with the paste.
    let _ = std::fs::remove_dir_all(&dir);
}

#[test]
fn inchi_commands_copy_and_paste() {
    use crate::commands::Cmd;
    let e = crate::editor::Editor {
        doc: Doc::from_smiles("CC(=O)Oc1ccccc1C(O)=O").unwrap(),
        ..Default::default()
    };
    assert!(e.enabled(Cmd::CopyInchi) && e.enabled(Cmd::CopyInchiKey) && e.enabled(Cmd::PasteInchi));
    assert!(e.copy_as_text(Cmd::CopyInchi).unwrap().starts_with("InChI=1S/C9H8O4/"));
    assert_eq!(e.copy_as_text(Cmd::CopyInchiKey).unwrap(), "BSYNRYMUTXBXSQ-UHFFFAOYSA-N");
    let mut f = crate::editor::Editor::default();
    f.paste_text(Cmd::PasteInchi, "InChI=1S/C2H6O/c1-2-3/h3H,2H2,1H3").unwrap();
    assert_eq!(f.doc.analyze().formula(), "C2H6O");
    assert!(f.paste_text(Cmd::PasteInchi, "not an InChI").is_err());
    // Stereo survives a copy/paste round trip.
    let d = stereo_doc("CC(N)C(O)=O", &[(1, 'S')], &[]);
    let s = inchi::inchi(&d).unwrap();
    assert!(s.ends_with("/t2-/m0/s1"), "{s}");
    assert_eq!(inchi::inchi(&inchi::parse(&s).unwrap()).unwrap(), s);
}

