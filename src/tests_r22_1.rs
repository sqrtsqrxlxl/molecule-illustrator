//! R22-1 acceptance tests (stereo leftovers X10a, X10b, X10c), each against
//! ChemScript 23 (the chemistry library installed with ChemDraw 23:
//! `DetectAtomStereoCIP` of the SMILES and of the molfile Bondpaper writes,
//! checked with `R21_CIP=<dir>` and `tools/cs_cip.py`):
//! (a) free phosphinic, phosphonic, sulfinic and seleninic acids and their
//! thio forms are labelled as ChemScript labels them, anions whose P=O and
//! P-O- are alike are not, and the InChI stays standard (no `/t`);
//! (b) a hydrogen-bearing lone-pair centre written `C[P@H]Ph` or `R[S@H]=O`
//! is drawn with its H as an atom and labelled, an achiral one (Ph2PH) is
//! not, and an implicit-H drawing has no configuration (as ChemScript reads
//! its molfile); (c) a sulfoximine whose layout puts its two single bonds
//! across from each other is drawn with stereo bonds ChemScript reads.
use crate::{model::*, tests_r21_1::labels};

/// (SMILES, labels as `tests_r21_1::labels` writes them) where the labels
/// are ChemScript 23's for the SMILES (for `[P@H]`-type input, ChemScript
/// crashes or drops the mark: its labels of the equivalent `[H][P@](..)`
/// SMILES, the equivalence as RDKit reads both), and for Bondpaper's
/// molfile: `tools/cs_cip.py` 0 differences.
pub(crate) const CIP_CASES_R22: &[(&str, &str)] = &[
    // X10a: free acids and thio acids.
    ("C[P@@](=O)(O)CC", "P2=R"),
    ("C[P@](=O)(O)c1ccccc1", "P2=S"),
    ("CO[P@@](=O)(O)c1ccccc1", "P3=S"),
    ("Cc1ccc(cc1)[S@](=O)O", "S8=R"),
    ("C[S@@](=O)O", "S2=S"),
    ("C[Se@@](=O)O", "Se2=S"),
    ("C[P@@](=S)(S)CC", "P2=R"),
    ("C[P@@](=O)([S-])S", "P2=R"),
    ("CC[P@](=S)([O-])O", "P3=S"),
    ("[2H]O[P@@](=O)(C)CC", "P3=S"),
    ("N[P@](=O)(O)C", "P2=R"),
    // Alike pairs: no centre.
    ("C[P@@](=O)([O-])CC", ""),
    ("C[P@@](=S)([S-])CC", ""),
    ("C[S@@](=O)[O-]", ""),
    ("CO[P@](=O)([O-])C", ""),
    ("CO[P@](=O)(O)O", ""),
    // X10b: hydrogen-bearing lone-pair centres.
    ("C[P@H]c1ccccc1", "P2=R"),
    ("C[P@@H]c1ccccc1", "P2=S"),
    ("[P@H](C)c1ccccc1", "P1=R"),
    ("CC[P@H]C", "P3=S"),
    ("C[P@@H]CC", "P2=S"),
    ("C[P@H]C(C)(C)C", "P2=R"),
    ("[P@@H]1CC[C@H](C)C1", "P1=R C4=S"),
    ("C[As@H]CC", "As2=R"),
    ("CC[S@H]=O", "S3=R"),
    ("c1ccccc1[S@H]=O", "S7=R"),
    ("C[S@H+]CC", "S2=R"),
    ("[H][P@](C)c1ccccc1", "P2=R"),
    ("C[P@]([H])c1ccccc1", "P2=S"),
    ("c1ccccc1[P@H]c1ccccc1", ""),
    ("c1ccccc1[PH]c1ccccc1", ""),
    ("CS(=O)C", ""),
    // X10c: sulfoximines laid out as a cross (round-21 fuzz fz218, fz475,
    // fz1014, whose molfiles ChemScript read as no configuration).
    ("CC(C)(C)[S@@](=O)(=NC([2H])([2H])[2H])c1ccccc1", "S5=S"),
    ("FC[S@@](=O)(=Nc1ccccc1)c1ccccc1", "S3=R"),
    ("FC[S@@](=O)(=NCc1ccccc1)CC", "S3=R"),
];

fn inchi(d: &Doc) -> String {
    crate::inchi::inchi(d).unwrap_or_else(|e| format!("ERR {e}"))
}

fn mirror(d: &Doc) -> Doc {
    let mut m = d.clone();
    for b in &mut m.bonds {
        b.2 = match b.2 {
            4 => 5,
            5 => 4,
            k => k,
        }
    }
    m
}

fn invert(l: &str) -> String {
    l.replace("=R", "=x").replace("=S", "=R").replace("=x", "=S")
}

/// Every case: Bondpaper's labels equal ChemScript's.
#[test]
fn r22_cip_cases_match_chemscript() {
    let mut bad = vec![];
    for &(smi, want) in CIP_CASES_R22 {
        let d = Doc::from_smiles(smi).unwrap_or_else(|e| panic!("{smi}: {e}"));
        let got = labels(&d);
        if got != want {
            bad.push(format!("{smi}: {got} want {want}"))
        }
    }
    assert!(bad.is_empty(), "{}", bad.join("\n"));
}

/// (a) A free acid's label follows the drawing (the mirror image has the
/// other one) and survives the molfile, CDXML and Bondpaper's own SMILES,
/// while its InChI stays the standard one: the same for both mirror images,
/// with no `/t` (the acid's mobile hydrogen makes its two oxygens one group).
#[test]
fn free_acids_are_labelled_and_keep_the_standard_inchi() {
    for smi in ["C[P@@](=O)(O)CC", "CO[P@@](=O)(O)c1ccccc1", "Cc1ccc(cc1)[S@](=O)O", "C[P@@](=S)(S)CC", "C[Se@@](=O)O", "[2H]O[P@@](=O)(C)CC"] {
        let d = Doc::from_smiles(smi).unwrap();
        let want = labels(&d);
        assert!(!want.is_empty(), "{smi}");
        assert_eq!(labels(&mirror(&d)), invert(&want), "{smi}: mirror");
        let (x, y) = (inchi(&d), inchi(&mirror(&d)));
        assert!(x.starts_with("InChI=1S/") && !x.contains("/t"), "{smi}: {x}");
        assert_eq!(x, y, "{smi}: the InChI does not depend on the acid's configuration");
        let back = Doc::parse(&d.to_mol().unwrap(), "mol").unwrap();
        assert_eq!(labels(&back), want, "{smi}: molfile");
        let back = Doc::parse(&crate::cdxml_doc::write(&d), "cdxml").unwrap();
        let kinds = |l: &str| l.chars().filter(|c| !c.is_ascii_digit()).collect::<String>();
        assert_eq!(kinds(&labels(&back)), kinds(&want), "{smi}: CDXML");
        let own = d.smiles().unwrap();
        assert_eq!(kinds(&labels(&Doc::from_smiles(&own).unwrap())), kinds(&want), "{smi}: {own}");
    }
    // Drawn without a stereo bond a free acid is not an undefined centre
    // (the InChI has none either): a phosphinic acid, a phosphodiester as
    // in a DNA strand, a sulfinic acid. A phosphinate ester still is.
    for (smi, centres) in [("CP(=O)(O)CC", 0), ("COP(=O)(O)OCC", 0), ("CS(=O)O", 0), ("CP(=O)(OC)CC", 1)] {
        let d = Doc::from_smiles(smi).unwrap();
        assert_eq!(d.stereo().centres.len(), centres, "{smi}: {:?}", d.stereo().centres);
    }
}

/// (b) `C[P@H]Ph`: the H is drawn as an atom carrying or beside the stereo
/// bond, the label is ChemScript's for the same configuration written with
/// `[H]`, and Copy As SMILES, the molfile and the mirror image agree. A
/// phosphine drawn with an implicit H and a wedge has no configuration
/// (ChemScript reads that molfile as none), and Ph2PH has no centre.
#[test]
fn hydrogen_bearing_lone_pair_centres_are_drawn_and_labelled() {
    for (smi, same) in [
        ("C[P@H]c1ccccc1", "[H][P@](C)c1ccccc1"),
        ("C[P@@H]c1ccccc1", "[H][P@@](C)c1ccccc1"),
        ("CC[S@H]=O", "[H][S@](CC)=O"),
        ("C[As@H]CC", "[H][As@](C)CC"),
        ("C[S@H+]CC", "[H][S@+](C)CC"),
    ] {
        let d = Doc::from_smiles(smi).unwrap();
        let centre = d.atoms.iter().position(|a| matches!(a.e.as_str(), "P" | "S" | "As")).unwrap();
        let h = d.bonds.iter().filter(|b| b.0 == centre || b.1 == centre).map(|b| b.0 + b.1 - centre).find(|&j| d.atoms[j].e == "H");
        assert!(h.is_some(), "{smi}: H drawn");
        assert!(d.bonds.iter().any(|b| b.0 == centre && matches!(b.2, 4 | 5)), "{smi}: stereo bond");
        let kinds = |l: &str| l.chars().filter(|c| !c.is_ascii_digit()).collect::<String>();
        let want = labels(&d);
        assert!(!want.is_empty(), "{smi}");
        assert_eq!(kinds(&want), kinds(&labels(&Doc::from_smiles(same).unwrap())), "{smi} vs {same}");
        assert_eq!(labels(&mirror(&d)), invert(&want), "{smi}: mirror");
        let back = Doc::parse(&d.to_mol().unwrap(), "mol").unwrap();
        assert_eq!(labels(&back), want, "{smi}: molfile");
        let own = d.smiles().unwrap();
        assert_eq!(kinds(&labels(&Doc::from_smiles(&own).unwrap())), kinds(&want), "{smi}: {own}");
    }
    // Implicit H with a wedge: no configuration, no label.
    let mut d = Doc::from_smiles("CPc1ccccc1").unwrap();
    let k = d.bonds.iter().position(|b| (b.0 == 1 || b.1 == 1) && b.0 + b.1 - 1 == 0).unwrap();
    d.bonds[k] = Bond(1, 0, 4);
    assert_eq!(labels(&d), "");
    // Achiral: two phenyls, two methyls on the sulfonium.
    for smi in ["c1ccccc1[P@H]c1ccccc1", "C[S@H+]C", "CS(=O)C"] {
        assert_eq!(labels(&Doc::from_smiles(smi).unwrap()), "", "{smi}");
    }
}

/// (c) The round-21 sulfoximines whose molfiles ChemScript read as no
/// configuration: two stereo bonds at the centre, on neighbouring bonds,
/// and the label kept through the molfile.
#[test]
fn crossed_sulfoximines_carry_a_readable_configuration() {
    for smi in ["CC(C)(C)[S@@](=O)(=NC([2H])([2H])[2H])c1ccccc1", "FC[S@@](=O)(=Nc1ccccc1)c1ccccc1", "FC[S@@](=O)(=NCc1ccccc1)CC", "C[S@](=O)(=NC)c1ccccc1"] {
        let d = Doc::from_smiles(smi).unwrap();
        let s = d.atoms.iter().position(|a| a.e == "S").unwrap();
        let angle = |j: usize| {
            let v = d.atoms[j].p - d.atoms[s].p;
            v.y.atan2(v.x).to_degrees()
        };
        let stereo: Vec<usize> = d.bonds.iter().filter(|b| b.0 == s && matches!(b.2, 4 | 5)).map(|b| b.1).collect();
        let around: Vec<usize> = d.bonds.iter().filter(|b| b.0 == s || b.1 == s).map(|b| b.0 + b.1 - s).collect();
        match stereo[..] {
            [x, y] => {
                let t = (angle(x) - angle(y)).rem_euclid(360.);
                assert!(t.min(360. - t) < 150., "{smi}: stereo bonds across the centre");
            }
            [w] => {
                let mut rest: Vec<f32> = around.iter().filter(|&&j| j != w).map(|&j| angle(j).rem_euclid(360.)).collect();
                rest.sort_by(f32::total_cmp);
                assert!((0..3).all(|i| (rest[(i + 1) % 3] - rest[i]).rem_euclid(360.) < 170.), "{smi}: lone wedge in a half circle");
            }
            _ => panic!("{smi}: {stereo:?}"),
        }
        let want = labels(&d);
        assert!(!want.is_empty(), "{smi}");
        assert_eq!(labels(&Doc::parse(&d.to_mol().unwrap(), "mol").unwrap()), want, "{smi}: molfile");
    }
}
