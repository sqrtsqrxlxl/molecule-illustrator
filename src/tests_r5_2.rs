//! R5-2: Structure to Name II — salts, acid addition salts, hydrates,
//! ions, zwitterions, new classes, isotopes, radicals, reagents, and CIP
//! rule 4.
use crate::inchi::stereo_doc;
use crate::iupac;
use crate::model::*;

/// Names `d`, checks the name, then parses it back and checks that the
/// structure it gives has the same name and formula.
fn round_trip(d: &Doc, want: &str) {
    let got = iupac::name_or_reason(d);
    assert_eq!(got.as_deref(), Ok(want), "{:?}", d.smiles());
    let smi = iupac::parse(want).unwrap_or_else(|| panic!("{want} does not parse"));
    let back = Doc::from_smiles(&smi).unwrap();
    assert_eq!(crate::iupac_ext::hill(&back), crate::iupac_ext::hill(d), "{want} -> {smi}");
    if !want.starts_with('(') {
        assert_eq!(iupac::name_or_reason(&back).as_deref(), Ok(want), "{want} -> {smi}");
    }
}

const TABLE: &[(&str, &str)] = &[
    // Salts and ions.
    ("[O-]C(=O)c1ccccc1.[Na+]", "sodium benzoate"),
    ("CC(=O)[O-].[Na+]", "sodium ethanoate"),
    ("CC(=O)O[Na]", "sodium ethanoate"),
    ("CC(=O)[O-].[Na+].O.O.O", "sodium ethanoate trihydrate"),
    ("CC(=O)[O-].CC(=O)[O-].[Ca+2]", "calcium diethanoate"),
    ("[O-]S(=O)(=O)[O-].[Na+].[Na+]", "disodium sulfate"),
    ("[O-]S(=O)(=O)[O-].[Cu+2].O.O.O.O.O", "copper sulfate pentahydrate"),
    ("[NH4+].[Cl-]", "ammonium chloride"),
    ("[OH-].[Na+]", "sodium hydroxide"),
    ("[Li+].[Cl-]", "lithium chloride"),
    ("[C-]#N.[K+]", "potassium cyanide"),
    ("CC[NH+](CC)CC.[Cl-]", "N,N-diethylethanaminium chloride"),
    ("C[N+](C)(C)C.[Br-]", "N,N,N-trimethylmethanaminium bromide"),
    ("CCCC[N+](CCCC)(CCCC)CCCC.F[B-](F)(F)F", "N,N,N-tributylbutan-1-aminium tetrafluoroborate"),
    ("[NH3+]Cc1ccccc1.[Cl-]", "phenylmethanaminium chloride"),
    ("CC[NH+](CC)CC.[O-]C(=O)C(F)(F)F", "N,N-diethylethanaminium 2,2,2-trifluoroethanoate"),
    ("CC[O-].[Na+]", "sodium ethanolate"),
    ("C[O-].[Na+]", "sodium methanolate"),
    ("CC(C)(C)[O-].[K+]", "potassium 2-methylpropan-2-olate"),
    ("[O-]c1ccccc1.[K+]", "potassium phenolate"),
    ("[O-]Cc1ccccc1.[Na+]", "sodium phenylmethanolate"),
    ("CS(=O)(=O)[O-].[Na+]", "sodium methanesulfonate"),
    // Acid addition salts, hydrates and mixtures.
    ("CCN(CC)CC.Cl", "N,N-diethylethanamine hydrochloride"),
    ("c1ccncc1.Cl", "pyridine hydrochloride"),
    ("Nc1ccccc1.Br", "aniline hydrobromide"),
    ("NCC(=O)O.Cl", "2-aminoethanoic acid hydrochloride"),
    ("OC(=O)C(F)(F)F.CCN(CC)CC", "2,2,2-trifluoroethanoic acid compound with N,N-diethylethanamine (1:1)"),
    ("C1CCOC1.[Li]CCCC", "butyllithium compound with tetrahydrofuran (1:1)"),
    // Zwitterions as drawn.
    ("[NH3+]CC(=O)[O-]", "2-azaniumylethanoate"),
    ("C[N+](C)(C)CC(=O)[O-]", "2-(trimethylazaniumyl)ethanoate"),
    // Acyl halides, anhydrides, carbamoyl halides.
    ("CC(=O)Cl", "ethanoyl chloride"),
    ("O=C(Cl)c1ccccc1", "benzoyl chloride"),
    ("ClC(=O)CCC(=O)Cl", "butanedioyl dichloride"),
    ("CN(C)C(=O)Cl", "dimethylcarbamoyl chloride"),
    ("CC(=O)OC(C)=O", "ethanoic anhydride"),
    ("CC(=O)OC(=O)c1ccccc1", "benzoic ethanoic anhydride"),
    ("O=C(OC(=O)c1ccccc1)c1ccccc1", "benzoic anhydride"),
    ("O=C1CCC(=O)O1", "dihydrofuran-2,5-dione"),
    ("O=C1C=CC(=O)O1", "furan-2,5-dione"),
    ("O=C1OC(=O)c2ccccc12", "isobenzofuran-1,3-dione"),
    // Ring ketones with added hydrogen.
    ("O=C1CCCO1", "dihydrofuran-2(3H)-one"),
    ("O=C1C=CC=CN1", "pyridin-2(1H)-one"),
    ("O=C1CCCc2ccccc12", "3,4-dihydronaphthalen-1(2H)-one"),
    ("O=C1C=CC(=O)c2ccccc12", "naphthalene-1,4-dione"),
    ("O=C1CCCN1", "pyrrolidin-2-one"),
    // Imines, oximes, hydrazones.
    ("CC(C)=NO", "propan-2-one oxime"),
    ("ON=C1CCCCC1", "cyclohexanone oxime"),
    ("CC(C)=NN", "propan-2-one hydrazone"),
    ("CC(C)=NNc1ccccc1", "propan-2-one phenylhydrazone"),
    ("CC(C)=NC", "N-methylpropan-2-imine"),
    // Azides, isocyanates, isothiocyanates, peroxides.
    ("O=C=Nc1ccccc1", "isocyanatobenzene"),
    ("CN=C=O", "isocyanatomethane"),
    ("S=C=Nc1ccccc1", "isothiocyanatobenzene"),
    ("[N-]=[N+]=Nc1ccccc1", "azidobenzene"),
    ("CC(C)(C)OOC(C)(C)C", "2-(tert-butylperoxy)-2-methylpropane"),
    ("CC(C)(C)OO", "2-hydroperoxy-2-methylpropane"),
    ("COOC", "(methylperoxy)methane"),
    // Carbamates, ureas, guanidines.
    ("NC(=O)OCC", "ethyl carbamate"),
    ("CC(C)(C)OC(=O)NCCN", "tert-butyl (2-aminoethyl)carbamate"),
    ("CC(C)(C)OC(=O)N1CCCCC1", "tert-butyl piperidine-1-carboxylate"),
    ("OC(=O)CNC(=O)OC(C)(C)C", "2-((tert-butoxycarbonyl)amino)ethanoic acid"),
    ("NC(N)=O", "urea"),
    ("CNC(=O)NC", "1,3-dimethylurea"),
    ("NC(=N)Nc1ccccc1", "1-phenylguanidine"),
    // Isotopes.
    ("[2H]C([2H])([2H])O[2H]", "(²H₃)methan(²H)ol"),
    ("[2H]C(Cl)(Cl)Cl", "(²H)trichloromethane"),
    ("[13CH4]", "(¹³C)methane"),
    ("[2H]C([2H])([2H])N(C)c1ccccc1", "N-((²H₃)methyl)-N-methylaniline"),
    // Radicals.
    ("[CH3]", "methyl"),
    ("C[C](C)C", "tert-butyl"),
    ("CC[O]", "ethoxyl"),
    // Reagents.
    ("c1ccccc1[Mg]Br", "phenylmagnesium bromide"),
    ("C[Mg]I", "methylmagnesium iodide"),
    ("C=C[Mg]Br", "ethenylmagnesium bromide"),
    ("CCCC[Li]", "butyllithium"),
    ("[Li]c1ccccc1", "phenyllithium"),
    ("CC1(C)OB(c2ccccc2)OC1(C)C", "4,4,5,5-tetramethyl-2-phenyl-1,3,2-dioxaborolane"),
];

#[test]
fn new_structures_are_named_and_parse_back() {
    assert!(TABLE.len() >= 50);
    for &(smi, want) in TABLE {
        round_trip(&Doc::from_smiles(smi).unwrap(), want);
    }
}

#[test]
fn double_bond_geometry_of_azo_and_oximes_is_named() {
    // Azobenzene and benzaldehyde oxime atoms: N1=N... and C6=N7.
    let azo = stereo_doc("c1ccc(cc1)N=Nc1ccccc1", &[], &[(6, 7, 'E')]);
    round_trip(&azo, "(E)-1,2-diphenyldiazene");
    let zazo = stereo_doc("c1ccc(cc1)N=Nc1ccccc1", &[], &[(6, 7, 'Z')]);
    assert_eq!(iupac::name_or_reason(&zazo).as_deref(), Ok("(Z)-1,2-diphenyldiazene"));
    let ox = stereo_doc("c1ccccc1C=NO", &[], &[(6, 7, 'E')]);
    round_trip(&ox, "(E)-benzaldehyde oxime");
    let back = iupac::parse_doc("(E)-benzaldehyde oxime").unwrap();
    assert_eq!(iupac::name_or_reason(&back).as_deref(), Ok("(E)-benzaldehyde oxime"));
    let back = iupac::parse_doc("(Z)-benzaldehyde oxime").unwrap();
    assert_eq!(iupac::name_or_reason(&back).as_deref(), Ok("(Z)-benzaldehyde oxime"));
}

#[test]
fn deuterated_methanol_round_trips_with_labels() {
    // CD3OD: every hydrogen is deuterium, on carbon and on oxygen.
    let d = Doc::from_smiles("[2H]C([2H])([2H])O[2H]").unwrap();
    let name = iupac::name_or_reason(&d).unwrap();
    let back = iupac::parse_doc(&name).unwrap();
    let count = |d: &Doc| d.atoms.iter().filter(|a| a.e == "H" && a.isotope == 2).count();
    assert_eq!(count(&back), 4);
    assert_eq!(iupac::name_or_reason(&back).as_deref(), Ok(name.as_str()));
}

#[test]
fn zwitterions_follow_the_preference() {
    let d = Doc::from_smiles("[NH3+]CC(=O)[O-]").unwrap();
    let on = crate::prefs::Prefs {
        zwitterion_neutral: true,
        ..Default::default()
    };
    let neutral = crate::prefs::with_test(on.clone(), || iupac::name_or_reason(&d));
    assert_eq!(neutral.as_deref(), Ok("2-aminoethanoic acid"));
    let drawn = crate::prefs::with_test(crate::prefs::Prefs::default(), || iupac::name_or_reason(&d));
    assert_eq!(drawn.as_deref(), Ok("2-azaniumylethanoate"));
    // A plain salt is not a zwitterion.
    let salt = Doc::from_smiles("CC(=O)[O-].[Na+]").unwrap();
    assert_eq!(crate::prefs::with_test(on, || iupac::name_or_reason(&salt)).as_deref(), Ok("sodium ethanoate"));
}

#[test]
fn what_is_not_named_says_why() {
    for smi in ["C.C", "[Na]", "CC(=O)O.[Na]", "[2H]O[2H]", "C[C]C", "[Pt](Cl)(Cl)(N)N"] {
        let d = Doc::from_smiles(smi).unwrap();
        let r = iupac::name_or_reason(&d);
        assert!(r.as_ref().is_err_and(|e| e.starts_with("not supported")), "{smi}: {r:?}");
    }
}

#[test]
fn odd_salt_names_do_not_parse() {
    for t in [
        "sodium", "sodium sodium", "chloride chloride", "hydrate", "dihydrochloride", "compound with methane (1:1)",
        "methane compound with (1:1)", "methane compound with ethane (0:1)", "methane compound with ethane (1:1:1)",
        "anhydride", "oxime", "methane oxime", "magnesium bromide", "methylmagnesium", "lithium", "furan-2(9H)-one",
        "dihydrofuran-2(3H)-dione", "pyridin-2(1H)", "benzene dioxime",
    ] {
        assert!(iupac::parse(t).is_none(), "{t}");
    }
}

#[test]
fn rule_4_ranks_like_before_unlike_and_keeps_r_s_for_mirror_branches() {
    use crate::stereo::rules_3_to_5;
    // 4b: like (R,R) precedes unlike (R,S); a real centre, uppercase.
    assert_eq!(rules_3_to_5(&[(1, 'R'), (2, 'R')], &[(1, 'R'), (2, 'S')]), Some((true, false)));
    assert_eq!(rules_3_to_5(&[(1, 'S'), (2, 'R')], &[(1, 'S'), (2, 'S')]), Some((false, false)));
    // 4a: a chirality centre precedes a pseudo-asymmetric one.
    assert_eq!(rules_3_to_5(&[(1, 'r')], &[(1, 'R')]), Some((false, false)));
    // 4c: r precedes s.
    assert_eq!(rules_3_to_5(&[(1, 's')], &[(1, 'r')]), Some((false, false)));
    // 5: enantiomorphic branches make a pseudo-asymmetric centre.
    assert_eq!(rules_3_to_5(&[(1, 'S')], &[(1, 'R')]), Some((false, true)));
    // 3: Z precedes E.
    assert_eq!(rules_3_to_5(&[(1, 'E')], &[(1, 'Z')]), Some((false, false)));
    // Identical branches: not a stereocentre.
    assert_eq!(rules_3_to_5(&[(1, 'R')], &[(1, 'R')]), None);
}

/// Wedges the bond from `at` to `to` and returns the centre's descriptor.
fn wedge(d: &mut Doc, at: usize, to: usize, kind: u8) -> Option<char> {
    let k = d.find(at, to).unwrap();
    d.bonds[k] = Bond(at, to, kind);
    d.stereo().centres.iter().find(|c| c.0 == at).and_then(|c| c.1)
}

#[test]
fn trihydroxyglutaric_acid_centre_3() {
    // HOOC-C2H(OH)-C3H(OH)-C4H(OH)-COOH: atoms 3, 5, 7; O on C3 is 6.
    let smi = "OC(=O)C(O)C(O)C(O)C(=O)O";
    // meso (2R,4S): C3 is pseudo-asymmetric, r or s by its own wedge.
    let mut d = stereo_doc(smi, &[(3, 'R'), (7, 'S')], &[]);
    let up = wedge(&mut d, 5, 6, 4).unwrap();
    let down = wedge(&mut d, 5, 6, 5).unwrap();
    assert!(up.is_ascii_lowercase() && down.is_ascii_lowercase() && up != down, "{up} {down}");
    let name = iupac::name_or_reason(&d).unwrap();
    assert!(name.starts_with(&format!("(2R,3{down},4S)-")), "{name}");
    // Swapping C2 and C4 mirrors C3: the same wedge reads the other way.
    let mut e = stereo_doc(smi, &[(3, 'S'), (7, 'R')], &[]);
    assert_eq!(wedge(&mut e, 5, 6, 5), Some(up));
    // (2R,4R): C3 lies on a twofold axis and is not stereogenic.
    let mut c = stereo_doc(smi, &[(3, 'R'), (7, 'R')], &[]);
    assert_eq!(wedge(&mut c, 5, 6, 4), None);
}

#[test]
fn rule_4b_makes_heptanepentol_centre_4_chiral() {
    // C2..C6 are atoms 1, 3, 5, 7, 9; the O on C4 is atom 6.
    let smi = "CC(O)C(O)C(O)C(O)C(O)C";
    // (2R,3R) branch like, (5R,6S) branch unlike: like ranks first.
    let mut a = stereo_doc(smi, &[(1, 'R'), (3, 'R'), (7, 'R'), (9, 'S')], &[]);
    let x = wedge(&mut a, 5, 6, 4).unwrap();
    assert!(x.is_ascii_uppercase(), "{x}");
    // Making the C2 side unlike and the C6 side like swaps the two
    // branches, so the same drawing at C4 reads the other way.
    let mut b = stereo_doc(smi, &[(1, 'S'), (3, 'R'), (7, 'R'), (9, 'R')], &[]);
    let y = wedge(&mut b, 5, 6, 4).unwrap();
    assert!(y.is_ascii_uppercase() && y != x, "{x} {y}");
}

#[test]
fn common_names_in_salt_and_class_names_parse() {
    for (t, want) in [
        ("sodium acetate", "sodium ethanoate"),
        ("acetyl chloride", "ethanoyl chloride"),
        ("acetic anhydride", "ethanoic anhydride"),
        ("acetone oxime", "propan-2-one oxime"),
        ("benzylammonium chloride", "phenylmethanaminium chloride"),
        ("sodium methoxide", "sodium methanolate"),
        ("potassium tert-butoxide", "potassium 2-methylpropan-2-olate"),
        ("(2H3)methane", "(²H₃)methane"),
        ("sodium benzoate monohydrate", "sodium benzoate hydrate"),
    ] {
        let d = Doc::from_smiles(&iupac::parse(t).unwrap_or_else(|| panic!("{t}"))).unwrap();
        assert_eq!(iupac::name_or_reason(&d).as_deref(), Ok(want), "{t}");
    }
    // Dictionary names with an acid or water: Convert Name to Structure.
    let d = crate::names::resolve("triethylamine hydrochloride").unwrap();
    assert_eq!(iupac::name_or_reason(&d).as_deref(), Ok("N,N-diethylethanamine hydrochloride"));
    let d = crate::names::resolve("glycine monohydrate").unwrap();
    assert_eq!(iupac::name_or_reason(&d).as_deref(), Ok("2-aminoethanoic acid hydrate"));
    assert!(crate::names::lookup("triethylamine hydrochloride").is_some());
}
