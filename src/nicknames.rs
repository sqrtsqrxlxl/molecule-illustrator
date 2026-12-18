//! Built-in nickname table and user-defined nicknames.
//!
//! Each nickname is SMILES where `*` marks the attachment point. Residues
//! (amino acids, nucleosides, nucleotides) and divalent groups (`C2H4`,
//! `p-C6H4`, `PEG3`) carry a second `*`. When the second end is unused it
//! becomes OH on an acyl or phosphoryl atom (the C terminus of a residue)
//! and H elsewhere.
//!
//! The table is grouped (R6-2) so that Choose Nickname can show it in
//! sections: alkyl, aryl, functional groups, protecting groups, amino acids,
//! nucleosides and nucleotides, and linkers. Several names are aliases of
//! one group (tBu / t-Bu / t-Butyl / t-C4H9; Bn / Benzyl / Bzl; Ts / Tos).
//! Every structure here was written from chemical knowledge.
use std::collections::{BTreeMap, HashMap};
use std::path::{Path, PathBuf};
use std::sync::atomic::{AtomicU64, Ordering};
use std::sync::{Arc, LazyLock, OnceLock, RwLock};

/// Section of the Choose Nickname list.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash, PartialOrd, Ord)]
pub enum Group {
    Alkyl,
    Aryl,
    Functional,
    Protecting,
    AminoAcid,
    Nucleotide,
    Linker,
    /// Defined with Define Nickname or imported from ChemDraw.
    User,
}

impl Group {
    pub const ALL: [Group; 8] = [
        Group::Alkyl,
        Group::Aryl,
        Group::Functional,
        Group::Protecting,
        Group::AminoAcid,
        Group::Nucleotide,
        Group::Linker,
        Group::User,
    ];
    pub fn title(self) -> &'static str {
        match self {
            Group::Alkyl => "Alkyl and cycloalkyl",
            Group::Aryl => "Aryl and heteroaryl",
            Group::Functional => "Functional groups",
            Group::Protecting => "Protecting groups",
            Group::AminoAcid => "Amino acids",
            Group::Nucleotide => "Nucleosides and nucleotides",
            Group::Linker => "Linkers and cofactors",
            Group::User => "My nicknames",
        }
    }
}

const ALKYL: &[(&str, &str)] = &[
    ("Me", "*C"),
    ("Et", "*CC"),
    ("C2H5", "*CC"),
    ("Pr", "*CCC"),
    ("nPr", "*CCC"),
    ("n-Pr", "*CCC"),
    ("n-C3H7", "*CCC"),
    ("C3H7", "*CCC"),
    ("iPr", "*C(C)C"),
    ("i-Pr", "*C(C)C"),
    ("i-C3H7", "*C(C)C"),
    ("Bu", "*CCCC"),
    ("nBu", "*CCCC"),
    ("n-Bu", "*CCCC"),
    ("n-C4H9", "*CCCC"),
    ("C4H9", "*CCCC"),
    ("iBu", "*CC(C)C"),
    ("i-Bu", "*CC(C)C"),
    ("i-C4H9", "*CC(C)C"),
    ("sBu", "*C(C)CC"),
    ("s-Bu", "*C(C)CC"),
    ("s-Butyl", "*C(C)CC"),
    ("s-C4H9", "*C(C)CC"),
    ("tBu", "*C(C)(C)C"),
    ("t-Bu", "*C(C)(C)C"),
    ("t-Butyl", "*C(C)(C)C"),
    ("t-C4H9", "*C(C)(C)C"),
    ("Am", "*CCCCC"),
    ("nAm", "*CCCCC"),
    ("n-Am", "*CCCCC"),
    ("n-C5H11", "*CCCCC"),
    ("C5H11", "*CCCCC"),
    ("iAm", "*CCC(C)C"),
    ("i-Am", "*CCC(C)C"),
    ("i-C5H11", "*CCC(C)C"),
    ("sAm", "*C(C)CCC"),
    ("s-Am", "*C(C)CCC"),
    ("s-C5H11", "*C(C)CCC"),
    ("tAm", "*C(C)(C)CC"),
    ("t-Am", "*C(C)(C)CC"),
    ("t-C5H11", "*C(C)(C)CC"),
    ("neo-Am", "*CC(C)(C)C"),
    ("neo-C5H11", "*CC(C)(C)C"),
    ("C6H13", "*CCCCCC"),
    ("Thexyl", "*C(C)(C)C(C)C"),
    ("C7H15", "*CCCCCCC"),
    ("C8H17", "*CCCCCCCC"),
    ("C9H19", "*CCCCCCCCC"),
    ("C10H21", "*CCCCCCCCCC"),
    ("C11H23", "*CCCCCCCCCCC"),
    ("C12H25", "*CCCCCCCCCCCC"),
    ("C13H27", "*CCCCCCCCCCCCC"),
    ("C14H29", "*CCCCCCCCCCCCCC"),
    ("C15H31", "*CCCCCCCCCCCCCCC"),
    ("C16H33", "*CCCCCCCCCCCCCCCC"),
    ("C17H35", "*CCCCCCCCCCCCCCCCC"),
    ("C18H37", "*CCCCCCCCCCCCCCCCCC"),
    ("C19H39", "*CCCCCCCCCCCCCCCCCCC"),
    ("C20H41", "*CCCCCCCCCCCCCCCCCCCC"),
    // Divalent chains -(CH2)n-
    ("C2H4", "*CC*"),
    ("C3H6", "*CCC*"),
    ("C4H8", "*CCCC*"),
    ("C5H10", "*CCCCC*"),
    ("C6H12", "*CCCCCC*"),
    ("C7H14", "*CCCCCCC*"),
    ("C8H16", "*CCCCCCCC*"),
    ("C9H18", "*CCCCCCCCC*"),
    ("C10H20", "*CCCCCCCCCC*"),
    ("C11H22", "*CCCCCCCCCCC*"),
    ("C12H24", "*CCCCCCCCCCCC*"),
    ("C13H26", "*CCCCCCCCCCCCC*"),
    ("C14H28", "*CCCCCCCCCCCCCC*"),
    ("C15H30", "*CCCCCCCCCCCCCCC*"),
    ("C16H32", "*CCCCCCCCCCCCCCCC*"),
    ("C17H34", "*CCCCCCCCCCCCCCCCC*"),
    ("C18H36", "*CCCCCCCCCCCCCCCCCC*"),
    ("C19H38", "*CCCCCCCCCCCCCCCCCCC*"),
    ("C20H40", "*CCCCCCCCCCCCCCCCCCCC*"),
    // Unsaturated
    ("Vi", "*C=C"),
    ("Allyl", "*CC=C"),
    ("All", "*CC=C"),
    ("trans-Cinnamyl", "*CC=Cc1ccccc1"),
    // Cycloalkyl
    ("cyclopropyl", "*C1CC1"),
    ("c-C3H5", "*C1CC1"),
    ("Cpm", "*CC1CC1"),
    ("cyclobutyl", "*C1CCC1"),
    ("c-C4H7", "*C1CCC1"),
    ("cyclopentyl", "*C1CCCC1"),
    ("c-C5H9", "*C1CCCC1"),
    ("Cy", "*C1CCCCC1"),
    ("cHx", "*C1CCCCC1"),
    ("c-Hx", "*C1CCCCC1"),
    ("c-C6H11", "*C1CCCCC1"),
    ("chair", "*C1CCCCC1"),
    ("cycloheptyl", "*C1CCCCCC1"),
    ("c-C7H13", "*C1CCCCCC1"),
    ("cyclooctyl", "*C1CCCCCCC1"),
    ("c-C8H15", "*C1CCCCCCC1"),
    ("Cp", "*C1C=CC=C1"),
    ("Ad", "*C12CC3CC(CC(C3)C1)C2"),
    // R7-4
    ("Cpe", "*C1CCCC1"),
    ("Chp", "*C1CCCCCC1"),
];

const ARYL: &[(&str, &str)] = &[
    ("Ph", "*c1ccccc1"),
    ("Phenyl", "*c1ccccc1"),
    ("C6H5", "*c1ccccc1"),
    ("Tol", "*c1ccc(C)cc1"),
    ("p-Tolyl", "*c1ccc(C)cc1"),
    ("m-Tolyl", "*c1cccc(C)c1"),
    ("o-Tolyl", "*c1ccccc1C"),
    ("Xyl", "*c1c(C)cccc1C"),
    ("Mes", "*c1c(C)cc(C)cc1C"),
    ("o-C6H4", "*c1ccccc1*"),
    ("o-Phenylene", "*c1ccccc1*"),
    ("m-C6H4", "*c1cccc(*)c1"),
    ("m-Phenylene", "*c1cccc(*)c1"),
    ("p-C6H4", "*c1ccc(*)cc1"),
    ("p-Phenylene", "*c1ccc(*)cc1"),
    ("1-Naph", "*c1cccc2ccccc12"),
    ("2-Naph", "*c1ccc2ccccc2c1"),
    ("2OHPh", "*c1ccccc1O"),
    ("Pfp", "*c1c(F)c(F)c(F)c(F)c1F"),
    ("Pcp", "*c1c(Cl)c(Cl)c(Cl)c(Cl)c1Cl"),
    ("Tcp", "*c1cc(Cl)c(Cl)cc1Cl"),
    ("DNP", "*c1ccc(cc1[N+](=O)[O-])[N+](=O)[O-]"),
    ("Np", "*c1ccc(cc1)[N+](=O)[O-]"),
    ("TNP", "*c1c(cc(cc1[N+](=O)[O-])[N+](=O)[O-])[N+](=O)[O-]"),
    ("Bn", "*Cc1ccccc1"),
    ("Benzyl", "*Cc1ccccc1"),
    ("Bzl", "*Cc1ccccc1"),
    ("Bzh", "*C(c1ccccc1)c1ccccc1"),
    ("Dpm", "*NC(CCCC(N)C(=O)O)C(=O)*"),
    ("Tr", "*C(c1ccccc1)(c1ccccc1)c1ccccc1"),
    ("Py", "*c1ccccn1"),
    ("3Py", "*c1cccnc1"),
    ("4Py", "*c1ccncc1"),
    ("Pic", "*Cc1ccccn1"),
    ("Quin", "*c1ccc2ccccc2n1"),
    ("Im", "*N1C=CN=C1"),
    ("Bt", "*N1N=NC2=CC=CC=C21"),
    ("Su", "*N1C(=O)CCC1=O"),
    ("Mal", "*C(=O)C=CC(=O)O"),
    ("THF", "*C1CCCO1"),
    ("2Pip", "*C1CCCCN1"),
    // R7-4
    ("Qu", "*c1ccc2ccccc2n1"),
    ("QC", "*c1ccnc2cc(Cl)ccc12"),
    ("Bza", "*c1nc2ccccc2[nH]1"),
    ("Pbp", "*c1c(Br)c(Br)c(Br)c(Br)c1Br"),
    ("Nm", "*c1cccc(c1)[N+](=O)[O-]"),
    ("Mtp", "*c1ccc(SC)cc1"),
    ("Msp", "*c1ccc(cc1)S(C)(=O)=O"),
];

const FUNCTIONAL: &[(&str, &str)] = &[
    ("CF3", "*C(F)(F)F"),
    ("CCl3", "*C(Cl)(Cl)Cl"),
    ("NO2", "*[N+](=O)[O-]"),
    ("N3", "*N=[N+]=[N-]"),
    ("CN", "*C#N"),
    ("CHO", "*C=O"),
    ("CO2H", "*C(=O)O"),
    ("COOH", "*C(=O)O"),
    ("CO2Me", "*C(=O)OC"),
    ("COOCH3", "*C(=O)OC"),
    ("CO2Et", "*C(=O)OCC"),
    ("CO2tBu", "*C(=O)OC(C)(C)C"),
    ("CONH2", "*C(N)=O"),
    ("OMe", "*OC"),
    ("OEt", "*OCC"),
    ("OPh", "*Oc1ccccc1"),
    ("OBn", "*OCc1ccccc1"),
    ("OAc", "*OC(C)=O"),
    ("AcO", "*OC(C)=O"),
    ("OTs", "*OS(=O)(=O)c1ccc(C)cc1"),
    ("OMs", "*OS(=O)(=O)C"),
    ("OTf", "*OS(=O)(=O)C(F)(F)F"),
    ("NHAc", "*NC(C)=O"),
    ("NHBoc", "*NC(=O)OC(C)(C)C"),
    ("NMe2", "*N(C)C"),
    ("NEt2", "*N(CC)CC"),
    ("SMe", "*SC"),
    ("SO2Me", "*S(=O)(=O)C"),
    ("SO3H", "*S(=O)(=O)O"),
    ("SO2Ph", "*S(=O)(=O)c1ccccc1"),
    ("NHCbz", "*NC(=O)OCc1ccccc1"),
    ("NHFmoc", "*NC(=O)OCC1c2ccccc2-c2ccccc12"),
    ("NHTs", "*NS(=O)(=O)c1ccc(C)cc1"),
    ("OPiv", "*OC(=O)C(C)(C)C"),
    ("OBz", "*OC(=O)c1ccccc1"),
    ("SPy", "*Sc1ccccn1"),
    ("MgBr", "*[Mg]Br"),
    ("MgCl", "*[Mg]Cl"),
    ("Bpin", "*B1OC(C)(C)C(C)(C)O1"),
    ("2OHEt", "*CCO"),
    ("Aet", "*CCN"),
    ("DEAE", "*CCN(CC)CC"),
    ("Tce", "*CC(Cl)(Cl)Cl"),
    ("Tfe", "*CC(F)(F)F"),
    ("Npe", "*CCc1ccc(cc1)[N+](=O)[O-]"),
    ("Cbm", "*C(N)=O"),
    ("PPi", "*P(=O)(O)OP(=O)(O)O"),
    // R7-4
    ("Tosa", "*NS(=O)(=O)c1ccc(C)cc1"),
    ("Za", "*NC(=O)OCc1ccccc1"),
    ("Zae", "*CCNC(=O)OCc1ccccc1"),
    ("Ngu", "*NC(=N)N[N+](=O)[O-]"),
    ("De", "*CCN(CC)CC"),
    ("MeOe", "*CC(=O)OC"),
    ("Msi", "*S(=O)C"),
    ("Trs", "*SC(c1ccccc1)(c1ccccc1)c1ccccc1"),
    ("Adc", "*OC12CC3CC(CC(C3)C1)C2"),
    // Cyclooctasulfur: a whole molecule, no attachment point.
    ("S8", "S1SSSSSSS1"),
];

const PROTECTING: &[(&str, &str)] = &[
    // Acyl
    ("Ac", "*C(C)=O"),
    ("For", "*C=O"),
    ("TFA", "*C(=O)C(F)(F)F"),
    ("Bz", "*C(=O)c1ccccc1"),
    ("Benzoyl", "*C(=O)c1ccccc1"),
    ("Piv", "*C(=O)C(C)(C)C"),
    ("Pv", "*C(=O)C(C)(C)C"),
    ("Myr", "*C(=O)CCCCCCCCCCCCC"),
    ("Pal", "*C(=O)CCCCCCCCCCCCCCC"),
    ("Ole", "*C(=O)CCCCCCCC=CCCCCCCCC"),
    ("Hex", "*C(=O)CCCCC"),
    ("Oct", "*C(=O)CCCCCCC"),
    ("Dec", "*C(=O)CCCCCCCCC"),
    ("Hiv", "*C(=O)C(O)C(C)C"),
    ("Lac", "*C(=O)C(C)O"),
    ("Lev", "*C(=O)CCC(C)=O"),
    ("Suc", "*C(=O)CCC(=O)O"),
    ("Glt", "*C(=O)CCCC(=O)O"),
    ("Hippuryl", "*C(=O)CNC(=O)c1ccccc1"),
    ("Mpa", "*C(=O)CCS"),
    ("Ptc", "*C(=S)Nc1ccccc1"),
    ("Qxc", "*C(=O)c1cnc2ccccc2n1"),
    // R7-4 acyl groups
    ("Aac", "*C(=O)CN"),
    ("Bac", "*C(=O)CBr"),
    ("Bua", "*C(=O)CCC"),
    ("Cac", "*C(=O)CC(=O)O"),
    ("Cdf", "*C(=O)C(F)(F)Cl"),
    ("Chc", "*C(=O)C1CCCCC1"),
    ("Chxa", "*C(=O)CC1CCCCC1"),
    ("Cpc", "*C(=O)C1CCCC1"),
    ("Glc", "*C(=O)CO"),
    ("Ipa", "*C(=O)CCCCCC(C)C"),
    ("Kpc", "*C(=O)C1CCCC(=O)N1"),
    ("Maa", "*C(=O)CS"),
    ("Mba", "*C(=O)CCCS"),
    ("Pht", "*C(=O)c1ccccc1C(=O)O"),
    ("Sbz", "*C(=O)c1ccc(cc1)S(=O)(=O)O"),
    ("TBZ", "*C(=S)c1ccccc1"),
    ("Tfp", "*C(=O)C(F)(F)C(F)F"),
    ("BTC", "*C(=O)SCc1ccccc1"),
    ("Eac", "*C(=O)NCC"),
    ("Tac", "*C(=O)NS(=O)(=O)c1ccc(C)cc1"),
    // Carbamates (alkoxycarbonyl)
    ("Boc", "*C(=O)OC(C)(C)C"),
    ("t-BOC", "*C(=O)OC(C)(C)C"),
    ("Cbz", "*C(=O)OCc1ccccc1"),
    ("Fmoc", "*C(=O)OCC1c2ccccc2-c2ccccc12"),
    ("Alloc", "*C(=O)OCC=C"),
    ("Troc", "*C(=O)OCC(Cl)(Cl)Cl"),
    ("Teoc", "*C(=O)OCC[Si](C)(C)C"),
    ("Tcboc", "*C(=O)OC(C)(C)C(Cl)(Cl)Cl"),
    ("Eoc", "*C(=O)OCC"),
    ("Aoc", "*C(=O)OC(C)(C)CC"),
    ("Amoc", "*C(=O)OCc1c2ccccc2cc2ccccc12"),
    ("Adoc", "*C(=O)OC12CC3CC(CC(C3)C1)C2"),
    ("Bpoc", "*C(=O)OC(C)(C)c1ccc(cc1)-c1ccccc1"),
    ("Ddz", "*C(=O)OC(C)(C)c1cc(OC)cc(OC)c1"),
    ("Azoc", "*C(=O)OC(C)(C)c1ccc(cc1)N=Nc1ccccc1"),
    ("Pz", "*C(=O)OCc1ccc(cc1)N=Nc1ccccc1"),
    ("Bhoc", "*C(=O)OC(c1ccccc1)c1ccccc1"),
    ("ZNO2", "*C(=O)OCc1ccc(cc1)[N+](=O)[O-]"),
    ("2CZ", "*C(=O)OCc1ccccc1Cl"),
    ("4CZ", "*C(=O)OCc1ccc(Cl)cc1"),
    ("2BZ", "*C(=O)OCc1ccccc1Br"),
    ("4BZ", "*C(=O)OCc1ccc(Br)cc1"),
    ("2-4DCZ", "*C(=O)OCc1ccc(Cl)cc1Cl"),
    ("2-6DCZ", "*C(=O)OCc1c(Cl)cccc1Cl"),
    ("Bic", "*C(=O)OCc1ccc2oncc2c1"),
    ("Msc", "*C(=O)OCCS(C)(=O)=O"),
    // R7-4 carbamates
    ("Beoc", "*C(=O)OCCBr"),
    ("Ceoc", "*C(=O)OCCCl"),
    ("Dbpoc", "*C(=O)OCC(Br)CBr"),
    ("Dip", "*C(=O)OC(C(C)C)C(C)C"),
    ("Dmoc", "*C(=O)ON(C)C"),
    ("Ioc", "*C(=O)OCC(C)C"),
    ("Mhoc", "*C(=O)OC1(C)CCCCC1"),
    ("Mz", "*C(=O)OCc1ccc(cc1)N=Nc1ccc(OC)cc1"),
    ("Pipoc", "*C(=O)ON1CCCCC1"),
    ("Poc", "*C(=O)OC1CCCC1"),
    ("Tec", "*C(=O)OCCS(=O)(=O)c1ccc(C)cc1"),
    // Sulfonyl and sulfenyl
    ("Ts", "*S(=O)(=O)c1ccc(C)cc1"),
    ("Tos", "*S(=O)(=O)c1ccc(C)cc1"),
    ("Ms", "*S(=O)(=O)C"),
    ("Tf", "*S(=O)(=O)C(F)(F)F"),
    ("Nf", "*S(=O)(=O)C(F)(F)C(F)(F)C(F)(F)C(F)(F)F"),
    ("Ns", "*S(=O)(=O)c1ccccc1[N+](=O)[O-]"),
    ("Bs", "*S(=O)(=O)c1ccc(Br)cc1"),
    ("Mbs", "*S(=O)(=O)c1ccc(OC)cc1"),
    ("MOS", "*S(=O)(=O)c1ccc(OC)cc1"),
    ("Mts", "*S(=O)(=O)c1c(C)cc(C)cc1C"),
    ("Pbf", "*S(=O)(=O)c1c(C)c(C)c2OC(C)(C)Cc2c1C"),
    ("Pmc", "*S(=O)(=O)c1c(C)c(C)c2OC(C)(C)CCc2c1C"),
    ("SES", "*S(=O)(=O)CC[Si](C)(C)C"),
    ("DNS", "*S(=O)(=O)c1cccc2c(N(C)C)cccc12"),
    ("Nps", "*Sc1ccccc1[N+](=O)[O-]"),
    ("DNPS", "*Sc1ccc(cc1[N+](=O)[O-])[N+](=O)[O-]"),
    ("Scm", "*SC(=O)OC"),
    // R7-4
    ("Bnps", "*Sc1ccc(Br)cc1[N+](=O)[O-]"),
    ("Cbs", "*S(=O)(=O)c1ccc(Cl)cc1"),
    ("Ips", "*S(=O)(=O)c1ccc(I)cc1"),
    ("Nis", "*S(=O)(=O)c1ccc(cc1)[N+](=O)[O-]"),
    ("Mtos", "*S(=O)(=O)c1c(OC)cc(OC)cc1OC"),
    ("Nabs", "*S(=O)(=O)c1ccc(cc1)N=Nc1ccc(O)c2ccccc12"),
    // Phosphinyl
    ("Dpp", "*P(=O)(Oc1ccccc1)Oc1ccccc1"),
    ("Ppt", "*P(=S)(c1ccccc1)c1ccccc1"),
    ("Mpt", "*P(=S)(C)C"),
    // Alkyl, benzyl and trityl ethers and amides
    ("PMB", "*Cc1ccc(OC)cc1"),
    ("MOB", "*Cc1ccc(OC)cc1"),
    ("MPM", "*Cc1ccc(OC)cc1"),
    ("DMPM", "*Cc1ccc(OC)c(OC)c1"),
    ("Tmb", "*Cc1c(C)cc(C)cc1C"),
    ("Tmob", "*Cc1c(OC)cc(OC)cc1OC"),
    ("DMB", "*Cc1ccc(C)cc1C"),
    ("PNB", "*C(=O)c1ccc(cc1)[N+](=O)[O-]"),
    ("2-6Clb", "*Cc1c(Cl)cccc1Cl"),
    ("Mbh", "*C(c1ccc(OC)cc1)c1ccc(OC)cc1"),
    ("Dmt", "*C(c1ccc(OC)cc1)c1ccc(OC)cc1"),
    ("Xan", "*C1c2ccccc2Oc2ccccc12"),
    ("Trt", "*C(c1ccccc1)(c1ccccc1)c1ccccc1"),
    ("Trit", "*C(c1ccccc1)(c1ccccc1)c1ccccc1"),
    ("MMTr", "*C(c1ccccc1)(c1ccccc1)c1ccc(OC)cc1"),
    ("Mmt", "*C(c1ccccc1)(c1ccccc1)c1ccc(OC)cc1"),
    ("DMTr", "*C(c1ccccc1)(c1ccc(OC)cc1)c1ccc(OC)cc1"),
    ("Mtt", "*C(c1ccccc1)(c1ccccc1)c1ccc(C)cc1"),
    ("Acm", "*CNC(C)=O"),
    ("Bam", "*CNC(=O)c1ccccc1"),
    ("Bocae", "*CCNC(=O)OC(C)(C)C"),
    ("Dan", "*S(=O)(=O)c1cccc2c(N(C)C)cccc12"),
    // Acetals
    ("MOM", "*COC"),
    ("MEM", "*COCCOC"),
    ("SEM", "*COCC[Si](C)(C)C"),
    ("BOM", "*COCc1ccccc1"),
    ("BzOM", "*COCc1ccccc1"),
    ("PMBM", "*COCc1ccc(OC)cc1"),
    ("MTM", "*CSC"),
    ("THP", "*C1CCCCO1"),
    // Silyl
    ("TMS", "*[Si](C)(C)C"),
    ("TES", "*[Si](CC)(CC)CC"),
    ("TBS", "*[Si](C)(C)C(C)(C)C"),
    ("TBDMS", "*[Si](C)(C)C(C)(C)C"),
    ("TIPS", "*[Si](C(C)C)(C(C)C)C(C)C"),
    ("TBDPS", "*[Si](c1ccccc1)(c1ccccc1)C(C)(C)C"),
    ("DPTBS", "*O[Si](c1ccccc1)(c1ccccc1)C(C)(C)C"),
    ("TDS", "*[Si](C)(C)C(C)(C)C(C)C"),
    ("DEIPS", "*[Si](CC)(CC)C(C)C"),
    ("DMIPS", "*[Si](C)(C)C(C)C"),
    ("MDIPS", "*[Si](C)(C(C)C)C(C)C"),
    ("DMPS", "*[Si](C)(C)c1ccccc1"),
    ("MDPS", "*[Si](C)(c1ccccc1)c1ccccc1"),
    ("DPIPS", "*O[Si](c1ccccc1)(c1ccccc1)C(C)C"),
    ("DTBMS", "*[Si](C)(C(C)(C)C)C(C)(C)C"),
    ("TBMPS", "*[Si](OC)(c1ccccc1)C(C)(C)C"),
    ("DTBS", "*[Si](*)(C(C)(C)C)C(C)(C)C"),
    ("TIPDS", "*[Si](C(C)C)(C(C)C)O[Si](*)(C(C)C)C(C)C"),
];

/// Residues: N-terminal `*` first, C-terminal `*` second.
const AMINO: &[(&str, &str)] = &[
    ("Gly", "*NCC(=O)*"),
    ("Ala", "*NC(C)C(=O)*"),
    ("Val", "*NC(C(C)C)C(=O)*"),
    ("Leu", "*NC(CC(C)C)C(=O)*"),
    ("Ile", "*NC(C(C)CC)C(=O)*"),
    ("aIle", "*NC(C(C)CC)C(=O)*"),
    ("aIso", "*NC(C(C)CC)C(=O)*"),
    ("Pro", "*N1CCCC1C(=O)*"),
    ("Phe", "*NC(Cc1ccccc1)C(=O)*"),
    ("Trp", "*NC(Cc1c[nH]c2ccccc12)C(=O)*"),
    ("Met", "*NC(CCSC)C(=O)*"),
    ("Ser", "*NC(CO)C(=O)*"),
    ("Thr", "*NC(C(C)O)C(=O)*"),
    ("Cys", "*NC(CS)C(=O)*"),
    ("Tyr", "*NC(Cc1ccc(O)cc1)C(=O)*"),
    ("Asn", "*NC(CC(N)=O)C(=O)*"),
    ("Gln", "*NC(CCC(N)=O)C(=O)*"),
    ("Asp", "*NC(CC(=O)O)C(=O)*"),
    ("Glu", "*NC(CCC(=O)O)C(=O)*"),
    ("Lys", "*NC(CCCCN)C(=O)*"),
    ("Arg", "*NC(CCCNC(=N)N)C(=O)*"),
    ("His", "*NC(Cc1c[nH]cn1)C(=O)*"),
    ("Sec", "*NC(C[SeH])C(=O)*"),
    ("Pyl", "*NC(CCCCNC(=O)C1N=CCC1C)C(=O)*"),
    // Non-proteinogenic
    ("Aad", "*NC(CCCC(=O)O)C(=O)*"),
    ("Abu", "*NC(CC)C(=O)*"),
    ("Aib", "*NC(C)(C)C(=O)*"),
    ("Iva", "*NC(C)(CC)C(=O)*"),
    ("Ahx", "*NCCCCCC(=O)*"),
    ("Apm", "*NC(CCCCC(=O)O)C(=O)*"),
    ("Asu", "*NC(CCCCCC(=O)O)C(=O)*"),
    ("Aze", "*N1CCC1C(=O)*"),
    ("Cha", "*NC(CC1CCCCC1)C(=O)*"),
    ("Cit", "*NC(CCCNC(N)=O)C(=O)*"),
    ("Cya", "*NC(CS(=O)(=O)O)C(=O)*"),
    ("Dab", "*NC(CCN)C(=O)*"),
    ("Dap", "*NC(CN)C(=O)*"),
    ("Dpr", "*NC(CN)C(=O)*"),
    ("Dha", "*NC(=C)C(=O)*"),
    ("Gla", "*NC(CC(C(=O)O)C(=O)O)C(=O)*"),
    ("Glp", "*N1C(CCC1=O)C(=O)*"),
    ("pGlu", "O=C1CCC(N1)C(=O)*"),
    ("Pyr", "O=C1CCC(N1)C(=O)*"),
    ("Har", "*NC(CCCCNC(=N)N)C(=O)*"),
    ("Hcy", "*NC(CCS)C(=O)*"),
    ("Hph", "*NC(CCc1ccccc1)C(=O)*"),
    ("Hse", "*NC(CCO)C(=O)*"),
    ("Hyl", "*NC(CCC(O)CN)C(=O)*"),
    ("Hyp", "*N1CC(O)CC1C(=O)*"),
    ("Igl", "*NC(C1Cc2ccccc2C1)C(=O)*"),
    ("Lan", "*NC(CSCC(N)C(=O)O)C(=O)*"),
    ("Nal", "*NC(Cc1ccc2ccccc2c1)C(=O)*"),
    ("Nle", "*NC(CCCC)C(=O)*"),
    ("Nva", "*NC(CCC)C(=O)*"),
    ("Nphe", "*N(Cc1ccccc1)CC(=O)*"),
    ("Oic", "*N1C2CCCCC2CC1C(=O)*"),
    ("Orn", "*NC(CCCN)C(=O)*"),
    ("Pen", "*NC(C(C)(C)S)C(=O)*"),
    ("Phg", "*NC(c1ccccc1)C(=O)*"),
    ("Pip", "*N1CCCCC1C(=O)*"),
    ("Sar", "*N(C)CC(=O)*"),
    ("Sta", "*NC(CC(C)C)C(O)CC(=O)*"),
    ("Thi", "*NC(Cc1cccs1)C(=O)*"),
    ("Thz", "*N1CSCC1C(=O)*"),
    ("Tic", "*C(=O)C1Cc2ccccc2CN1"),
    ("Tle", "*NC(C(C)(C)C)C(=O)*"),
    ("pSer", "*NC(COP(=O)(O)O)C(=O)*"),
    ("pThr", "*NC(C(C)OP(=O)(O)O)C(=O)*"),
    ("pTyr", "*NC(Cc1ccc(OP(=O)(O)O)cc1)C(=O)*"),
    ("Abz", "*C(=O)c1ccccc1N"),
    // R7-4
    ("AAla", "*NC(=C)C(=O)*"),
    ("Aca", "*NCCCCCCCCCC(=O)*"),
    ("Ape", "*NCCCCC(=O)*"),
    ("App", "*NC(Cc1ccccc1)C(O)CC(=O)*"),
    ("Dsu", "*NC(CCCCC(N)C(=O)O)C(=O)*"),
    ("Edc", "*NC(CSSCC)C(=O)*"),
    ("Ggu", "*NC(C(=O)O)CCC(=O)*"),
    ("Mhp", "*N1CC(C)C(O)C1C(=O)*"),
    ("xAhx", "*NCCCCCC(=O)*"),
    ("Mur", "*NC1C(O)OC(CO)C(O)C1OC(C)C(=O)*"),
    ("Neu", "*NC1C(O)CC(O)(C(=O)*)OC1C(O)C(O)CO"),
    // Ambiguous residues: Asx (Asp or Asn), Glx (Glu or Gln), Xaa (any).
    ("Asx", "*NC(CC(=O)[N,O])C(=O)*"),
    ("Glx", "*NC(CCC(=O)[N,O])C(=O)*"),
    ("Xaa", "*NC([R])C(=O)*"),
    ("2Abz", "*C(=O)c1ccccc1N"),
    ("4Abz", "*C(=O)c1ccc(N)cc1"),
    // beta-Amino acids (beta-homo residues)
    ("bAla", "*NCCC(=O)*"),
    ("Bal", "*NCCC(=O)*"),
    ("bAad", "*NC(CCC(=O)O)CC(=O)*"),
    ("bArg", "*NC(CCNC(=N)N)CC(=O)*"),
    ("bAsn", "*NC(C(N)=O)CC(=O)*"),
    ("bAsp", "*NC(C(=O)O)CC(=O)*"),
    ("Bas", "*NC(C(=O)O)CC(=O)*"),
    ("bCys", "*NCC(S)C(=O)*"),
    ("bGln", "*NC(CC(N)=O)CC(=O)*"),
    ("bGlu", "*NC(CC(=O)O)CC(=O)*"),
    ("bHis", "*NC(c1c[nH]cn1)CC(=O)*"),
    ("bIle", "*NC(C)(CC)CC(=O)*"),
    ("bLeu", "*NC(C(C)C)CC(=O)*"),
    ("bLys", "*NC(CCCN)CC(=O)*"),
    ("Bly", "*NC(CCCN)CC(=O)*"),
    ("bMet", "*NC(CSC)CC(=O)*"),
    ("bPhe", "*NC(c1ccccc1)CC(=O)*"),
    ("bPro", "*N1CCC(C1)C(=O)*"),
    ("bSer", "*NCC(O)C(=O)*"),
    ("bThr", "*NC(C)C(O)C(=O)*"),
    ("bTrp", "*NC(c1c[nH]c2ccccc12)CC(=O)*"),
    ("bTyr", "*NC(c1ccc(O)cc1)CC(=O)*"),
    ("bVal", "*NC(C)(C)CC(=O)*"),
];

/// Nucleosides (`dA`: 5'-O `*`, 3'-O `*`), nucleotide residues
/// (`DNAA`: 5'-phosphate `*`, 3'-O `*`) and the phosphate links between
/// nucleosides (`pO`, `pS`). Bases are written in Kekulé form.
const NUCLEOTIDE: &[(&str, &str)] = &[
    // Chain ends: 5'-OH and 3'-H caps (R7-4).
    ("5'", "*O"),
    ("3'", "*[H]"),
    ("5Urd", "*P(=O)(O)OCC1OC(N7C=CC(=O)NC7=O)C(O)C1O"),
    ("pO", "*P(=O)(O)*"),
    ("pS", "*P(=S)(O)*"),
    // 2'-Deoxynucleosides
    ("dA", "*OCC1OC(N7C=NC8=C7N=CN=C8N)CC1O*"),
    ("dC", "*OCC1OC(N7C=CC(N)=NC7=O)CC1O*"),
    ("dG", "*OCC1OC(N7C=NC8=C7N=C(N)NC8=O)CC1O*"),
    ("dT", "*OCC1OC(N7C=C(C)C(=O)NC7=O)CC1O*"),
    ("dU", "*OCC1OC(N7C=CC(=O)NC7=O)CC1O*"),
    // Ribonucleosides
    ("rA", "*OCC1OC(N7C=NC8=C7N=CN=C8N)C(O)C1O*"),
    ("rC", "*OCC1OC(N7C=CC(N)=NC7=O)C(O)C1O*"),
    ("rG", "*OCC1OC(N7C=NC8=C7N=C(N)NC8=O)C(O)C1O*"),
    ("rT", "*OCC1OC(N7C=C(C)C(=O)NC7=O)C(O)C1O*"),
    ("rU", "*OCC1OC(N7C=CC(=O)NC7=O)C(O)C1O*"),
    // 2'-O-Methyl nucleosides
    ("mA", "*OCC1OC(N7C=NC8=C7N=CN=C8N)C(OC)C1O*"),
    ("mC", "*OCC1OC(N7C=CC(N)=NC7=O)C(OC)C1O*"),
    ("mG", "*OCC1OC(N7C=NC8=C7N=C(N)NC8=O)C(OC)C1O*"),
    ("mT", "*OCC1OC(N7C=C(C)C(=O)NC7=O)C(OC)C1O*"),
    ("mU", "*OCC1OC(N7C=CC(=O)NC7=O)C(OC)C1O*"),
    // DNA residues
    ("DNAA", "*P(=O)(O)OCC1OC(N7C=NC8=C7N=CN=C8N)CC1O*"),
    ("DNAC", "*P(=O)(O)OCC1OC(N7C=CC(N)=NC7=O)CC1O*"),
    ("DNAG", "*P(=O)(O)OCC1OC(N7C=NC8=C7N=C(N)NC8=O)CC1O*"),
    ("DNAT", "*P(=O)(O)OCC1OC(N7C=C(C)C(=O)NC7=O)CC1O*"),
    // Phosphorothioate DNA residues
    ("sDNAA", "*P(=S)(O)OCC1OC(N7C=NC8=C7N=CN=C8N)CC1O*"),
    ("sDNAC", "*P(=S)(O)OCC1OC(N7C=CC(N)=NC7=O)CC1O*"),
    ("sDNAG", "*P(=S)(O)OCC1OC(N7C=NC8=C7N=C(N)NC8=O)CC1O*"),
    ("sDNAT", "*P(=S)(O)OCC1OC(N7C=C(C)C(=O)NC7=O)CC1O*"),
    // RNA residues
    ("RNAA", "*P(=O)(O)OCC1OC(N7C=NC8=C7N=CN=C8N)C(O)C1O*"),
    ("RNAC", "*P(=O)(O)OCC1OC(N7C=CC(N)=NC7=O)C(O)C1O*"),
    ("RNAG", "*P(=O)(O)OCC1OC(N7C=NC8=C7N=C(N)NC8=O)C(O)C1O*"),
    ("RNAT", "*P(=O)(O)OCC1OC(N7C=C(C)C(=O)NC7=O)C(O)C1O*"),
    ("RNAU", "*P(=O)(O)OCC1OC(N7C=CC(=O)NC7=O)C(O)C1O*"),
    ("sRNAA", "*P(=S)(O)OCC1OC(N7C=NC8=C7N=CN=C8N)C(O)C1O*"),
    ("sRNAC", "*P(=S)(O)OCC1OC(N7C=CC(N)=NC7=O)C(O)C1O*"),
    ("sRNAG", "*P(=S)(O)OCC1OC(N7C=NC8=C7N=C(N)NC8=O)C(O)C1O*"),
    ("sRNAT", "*P(=S)(O)OCC1OC(N7C=C(C)C(=O)NC7=O)C(O)C1O*"),
    ("sRNAU", "*P(=S)(O)OCC1OC(N7C=CC(=O)NC7=O)C(O)C1O*"),
    // 2'-Fluoro RNA residues
    ("FRNAA", "*P(=O)(O)OCC1OC(N7C=NC8=C7N=CN=C8N)C(F)C1O*"),
    ("FRNAC", "*P(=O)(O)OCC1OC(N7C=CC(N)=NC7=O)C(F)C1O*"),
    ("FRNAG", "*P(=O)(O)OCC1OC(N7C=NC8=C7N=C(N)NC8=O)C(F)C1O*"),
    ("FRNAU", "*P(=O)(O)OCC1OC(N7C=CC(=O)NC7=O)C(F)C1O*"),
    // 2'-O-Methyl RNA residues
    ("OMeRNAA", "*P(=O)(O)OCC1OC(N7C=NC8=C7N=CN=C8N)C(OC)C1O*"),
    ("OMeRNAC", "*P(=O)(O)OCC1OC(N7C=CC(N)=NC7=O)C(OC)C1O*"),
    ("OMeRNAG", "*P(=O)(O)OCC1OC(N7C=NC8=C7N=C(N)NC8=O)C(OC)C1O*"),
    ("OMeRNAT", "*P(=O)(O)OCC1OC(N7C=C(C)C(=O)NC7=O)C(OC)C1O*"),
    ("OMeRNAU", "*P(=O)(O)OCC1OC(N7C=CC(=O)NC7=O)C(OC)C1O*"),
    ("sOMeRNAA", "*P(=S)(O)OCC1OC(N7C=NC8=C7N=CN=C8N)C(OC)C1O*"),
    ("sOMeRNAC", "*P(=S)(O)OCC1OC(N7C=CC(N)=NC7=O)C(OC)C1O*"),
    ("sOMeRNAG", "*P(=S)(O)OCC1OC(N7C=NC8=C7N=C(N)NC8=O)C(OC)C1O*"),
    ("sOMeRNAT", "*P(=S)(O)OCC1OC(N7C=C(C)C(=O)NC7=O)C(OC)C1O*"),
    ("sOMeRNAU", "*P(=S)(O)OCC1OC(N7C=CC(=O)NC7=O)C(OC)C1O*"),
    // Morpholino residues (phosphorodiamidate)
    ("MNAA", "*OP(=O)(N(C)C)OCC1OC(N7C=NC8=C7N=CN=C8N)CN(*)C1"),
    ("MNAC", "*OP(=O)(N(C)C)OCC1OC(N7C=CC(N)=NC7=O)CN(*)C1"),
    ("MNAG", "*OP(=O)(N(C)C)OCC1OC(N7C=NC8=C7N=C(N)NC8=O)CN(*)C1"),
    ("MNAT", "*OP(=O)(N(C)C)OCC1OC(N7C=C(C)C(=O)NC7=O)CN(*)C1"),
    ("MNAU", "*OP(=O)(N(C)C)OCC1OC(N7C=CC(=O)NC7=O)CN(*)C1"),
    // Locked nucleic acid residues (2'-O,4'-C-methylene bridge)
    ("LNAA", "*P(=O)(O)OCC12COC(C1O*)C(N7C=NC8=C7N=CN=C8N)O2"),
    ("LNAC", "*P(=O)(O)OCC12COC(C1O*)C(N7C=CC(N)=NC7=O)O2"),
    ("LNAG", "*P(=O)(O)OCC12COC(C1O*)C(N7C=NC8=C7N=C(N)NC8=O)O2"),
    ("LNAT", "*P(=O)(O)OCC12COC(C1O*)C(N7C=C(C)C(=O)NC7=O)O2"),
    ("LNAU", "*P(=O)(O)OCC12COC(C1O*)C(N7C=CC(=O)NC7=O)O2"),
];

const LINKER: &[(&str, &str)] = &[
    ("PEG3", "*CCOCCOCCO*"),
    ("PEG4", "*CCOCCOCCOCCO*"),
    ("SPDP", "*C(=O)CCS*"),
    ("LCSPDP", "*C(=O)CCCCCNC(=O)CCS*"),
    ("SMPT", "*C(=O)c1ccc(cc1)C(C)S*"),
    ("LCSMPT", "*C(=O)CCCCCNC(=O)c1ccc(cc1)C(C)S*"),
    ("SMCC", "*C(=O)C1CCC(CC1)CN1C(=O)CC(*)C1=O"),
    ("CoA", "*CCNC(=O)CCNC(=O)C(O)C(C)(C)COP(=O)(O)OP(=O)(O)OCC1OC(N7C=NC8=C7N=CN=C8N)C(O)C1OP(=O)(O)O"),
];

/// The built-in sections in the order Choose Nickname shows them.
pub const SECTIONS: &[(Group, &[(&str, &str)])] = &[
    (Group::Alkyl, ALKYL),
    (Group::Aryl, ARYL),
    (Group::Functional, FUNCTIONAL),
    (Group::Protecting, PROTECTING),
    (Group::AminoAcid, AMINO),
    (Group::Nucleotide, NUCLEOTIDE),
    (Group::Linker, LINKER),
];

/// Every built-in nickname (name, SMILES), section by section.
pub static BUILTIN: LazyLock<Vec<(&'static str, &'static str)>> =
    LazyLock::new(|| SECTIONS.iter().flat_map(|s| s.1.iter().copied()).collect());

static BY_NAME: LazyLock<HashMap<&'static str, (&'static str, Group)>> = LazyLock::new(|| {
    let mut m = HashMap::new();
    for (g, list) in SECTIONS {
        for &(n, s) in *list {
            m.entry(n).or_insert((s, *g));
        }
    }
    m
});

/// The built-in SMILES of `name`, ignoring user definitions.
pub fn builtin(name: &str) -> Option<&'static str> {
    BY_NAME.get(name).map(|x| x.0)
}

/// Generic atoms a nickname may hold, as written in its SMILES, the
/// element name Bondpaper gives them, and the placeholder atom map of `*`
/// that carries them through the SMILES reader and writer (R7-4).
const GENERIC_ATOMS: [(&str, &str, u16); 2] = [("[R]", "R", 901), ("[N,O]", "[N,O]", 902)];

/// The structure of a nickname's SMILES. Besides plain SMILES it reads the
/// generic atoms `[R]` (any group) and `[N,O]` (N or O), which the
/// ambiguous residues Xaa, Asx and Glx use.
pub fn parse(smiles: &str) -> Result<crate::model::Doc, String> {
    let mut s = smiles.to_string();
    for (text, _, tag) in GENERIC_ATOMS {
        s = s.replace(text, &format!("[*:{tag}]"));
    }
    let mut d = crate::model::Doc::from_smiles(&s)?;
    for a in &mut d.atoms {
        if let Some(g) = GENERIC_ATOMS.iter().find(|g| a.e == "*" && a.map == g.2) {
            a.e = g.1.into();
            a.map = 0;
        }
    }
    Ok(d)
}

/// SMILES of a nickname structure, writing its generic atoms as `[R]` and
/// `[N,O]` (the inverse of [`parse`]).
pub fn write(d: &crate::model::Doc) -> Result<String, String> {
    let mut d = d.clone();
    for a in &mut d.atoms {
        if let Some(g) = GENERIC_ATOMS.iter().find(|g| a.e == g.1) {
            a.e = "*".into();
            a.map = g.2;
        }
    }
    let mut s = d.smiles()?;
    for (text, _, tag) in GENERIC_ATOMS {
        s = s.replace(&format!("[*:{tag}]"), text);
    }
    Ok(s)
}

/// Section of `name`: its built-in section, else [`Group::User`].
pub fn group(name: &str) -> Group {
    BY_NAME.get(name).map_or(Group::User, |x| x.1)
}

/// Names that mean the same group as `name` (same built-in SMILES), `name`
/// included.
pub fn aliases(name: &str) -> Vec<&'static str> {
    let Some(s) = builtin(name) else {
        return vec![];
    };
    BUILTIN.iter().filter(|x| x.1 == s).map(|x| x.0).collect()
}

#[derive(serde::Serialize, serde::Deserialize, Default, Clone, Debug, PartialEq)]
pub struct UserNicknames {
    #[serde(default)]
    pub nicknames: BTreeMap<String, String>,
}

fn user() -> &'static RwLock<BTreeMap<String, &'static str>> {
    static USER: OnceLock<RwLock<BTreeMap<String, &'static str>>> = OnceLock::new();
    USER.get_or_init(|| {
        let mut map = BTreeMap::new();
        if !cfg!(test) {
            if let Some(file) = load(&user_file()) {
                for (k, v) in file.nicknames {
                    map.insert(k, &*Box::leak(v.into_boxed_str()));
                }
            }
        }
        RwLock::new(map)
    })
}

type Sorted = (Arc<Vec<String>>, Arc<Vec<String>>);

/// Bumped whenever a user nickname changes.
static GENERATION: AtomicU64 = AtomicU64::new(0);

/// Sorted name lists with the generation they were built for.
fn sorted_cache() -> &'static RwLock<Option<(u64, Sorted)>> {
    static CACHE: OnceLock<RwLock<Option<(u64, Sorted)>>> = OnceLock::new();
    CACHE.get_or_init(Default::default)
}

/// `%LOCALAPPDATA%\Bondpaper\nicknames.json` (or the platform equivalent).
pub fn user_file() -> PathBuf {
    // Preferences ▸ Directories ▸ items folder (R4-3).
    if let Some(dir) = crate::prefs::items_dir() {
        return dir.join("nicknames.json");
    }
    std::env::var_os("LOCALAPPDATA")
        .or_else(|| std::env::var_os("XDG_DATA_HOME"))
        .map(PathBuf::from)
        .or_else(|| std::env::var_os("HOME").map(|h| PathBuf::from(h).join(".local/share")))
        .unwrap_or_else(std::env::temp_dir)
        .join("Bondpaper")
        .join("nicknames.json")
}

pub fn load(path: &Path) -> Option<UserNicknames> {
    serde_json::from_str(&std::fs::read_to_string(path).ok()?).ok()
}

/// Adds or replaces a user nickname in `path` and in the live table.
pub fn define(path: &Path, name: &str, smiles: &str) -> Result<(), String> {
    define_many(path, &[(name.to_string(), smiles.to_string())])
}

/// Adds or replaces several user nicknames with one write of `path`.
pub fn define_many(path: &Path, list: &[(String, String)]) -> Result<(), String> {
    let mut file = load(path).unwrap_or_default();
    for (name, smiles) in list {
        file.nicknames.insert(name.clone(), smiles.clone());
    }
    if let Some(dir) = path.parent() {
        std::fs::create_dir_all(dir).map_err(|e| e.to_string())?;
    }
    let text = serde_json::to_string_pretty(&file).map_err(|e| e.to_string())?;
    std::fs::write(path, text).map_err(|e| e.to_string())?;
    for (name, smiles) in list {
        register(name, smiles);
    }
    Ok(())
}

/// Adds a nickname to the live table without saving it.
pub fn register(name: &str, smiles: &str) {
    let leaked: &'static str = Box::leak(smiles.to_string().into_boxed_str());
    user().write().unwrap().insert(name.into(), leaked);
    GENERATION.fetch_add(1, Ordering::SeqCst);
    crate::labels::forget_cache();
}

/// SMILES (with `*`) for a nickname. User definitions override built-ins.
pub fn nickname(name: &str) -> Option<&'static str> {
    if let Some(s) = user().read().unwrap().get(name) {
        return Some(s);
    }
    // Residues of the monomer library (R13-3: D-Ala, library symbols).
    // Then labels a read document defined (R14-0).
    // R15-3: generated nucleotide labels (`sP-LR(A)`) before those.
    builtin(name)
        .or_else(|| crate::residue_lib::nickname(name))
        .or_else(|| crate::nucleotide_parts::nickname(name))
        .or_else(|| crate::nickname_read::lookup(name))
}

/// True for a user definition (Define Nickname or an import).
pub fn is_user(name: &str) -> bool {
    user().read().unwrap().contains_key(name)
}

fn sorted() -> Sorted {
    let generation = GENERATION.load(Ordering::SeqCst);
    let cached = sorted_cache().read().unwrap().clone();
    if let Some((g, x)) = cached {
        if g == generation {
            return x;
        }
    }
    let mut v: Vec<String> = BUILTIN.iter().map(|x| x.0.to_string()).collect();
    let user_names: Vec<String> = user().read().unwrap().keys().cloned().collect();
    for k in user_names {
        if builtin(&k).is_none() {
            v.push(k)
        }
    }
    v.sort_by_key(|s| (s.to_lowercase(), s.clone()));
    // Divalent names spelled like formulas (C2H4, C10H20) are not split out
    // of longer formula labels: "C2H4Cl" stays a formula.
    // Whole molecules (S8) only stand alone: "S8" inside a longer label
    // stays a formula.
    let mut lex: Vec<String> = v
        .iter()
        .filter(|n| !divalent_formula(n) && nickname(n).is_some_and(|s| s.contains('*')))
        .cloned()
        .collect();
    lex.sort_by_key(|s| std::cmp::Reverse(s.len()));
    let out = (Arc::new(v), Arc::new(lex));
    *sorted_cache().write().unwrap() = Some((generation, out.clone()));
    out
}

fn divalent_formula(name: &str) -> bool {
    name.chars().all(|c| "CHNOS0123456789".contains(c))
        && nickname(name).is_some_and(|s| s.matches('*').count() >= 2)
}

/// Every nickname name, sorted case-insensitively.
#[cfg_attr(not(test), allow(dead_code))]
pub fn names() -> Vec<String> {
    sorted().0.to_vec()
}

/// Nickname names ordered longest first, for tokenizing formula labels.
pub fn longest_first() -> Vec<String> {
    sorted().1.to_vec()
}

/// Choose Nickname order: section by section, alphabetical inside each.
/// User definitions of a built-in name stay in the built-in's section.
pub fn grouped() -> Vec<(Group, Vec<String>)> {
    let names = sorted().0;
    Group::ALL
        .iter()
        .map(|&g| (g, names.iter().filter(|n| group(n) == g).cloned().collect::<Vec<_>>()))
        .filter(|x| !x.1.is_empty())
        .collect()
}
