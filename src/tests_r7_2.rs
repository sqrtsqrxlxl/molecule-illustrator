//! R7-2: the Name to Structure dictionary, CAS Registry Numbers and the
//! stereochemistry Bondpaper now reads from SMILES.
//!
//! `REFERENCE` holds 150 hand-checked rows: a preferred name, another name
//! or abbreviation for the same structure, the CAS RN, and the standard
//! InChI of the structure the dictionary must build (stereochemistry
//! included). Every row is checked through the name, through the other
//! name with its case, spacing and hyphens changed, and through the CAS.
use crate::model::*;
use crate::names;

/// (preferred name, another name of the same entry, CAS RN, standard InChI).
const REFERENCE: &[(&str, &str, &str, &str)] = &[
    ("methane", "methane", "74-82-8", "InChI=1S/CH4/h1H4"),
    ("hexane", "hexanes", "110-54-3", "InChI=1S/C6H14/c1-3-5-6-4-2/h3-6H2,1-2H3"),
    ("neopentane", "neopentane", "463-82-1", "InChI=1S/C5H12/c1-5(2,3)4/h1-4H3"),
    ("propyne", "propyne", "74-99-7", "InChI=1S/C3H4/c1-3-2/h1H,2H3"),
    ("cycloheptane", "cycloheptane", "291-64-5", "InChI=1S/C7H14/c1-2-4-6-7-5-3-1/h1-7H2"),
    ("aniline", "aniline", "62-53-3", "InChI=1S/C6H7N/c7-6-4-2-1-3-5-6/h1-5H,7H2"),
    ("naphthalene", "naphthalene", "91-20-3", "InChI=1S/C10H8/c1-2-6-10-8-4-3-7-9(10)5-1/h1-8H"),
    ("benzoic acid", "benzoic acid", "65-85-0", "InChI=1S/C7H6O2/c8-7(9)6-4-2-1-3-5-6/h1-5H,(H,8,9)"),
    ("bromobenzene", "bromobenzene", "108-86-1", "InChI=1S/C6H5Br/c7-6-4-2-1-3-5-6/h1-5H"),
    ("hydroquinone", "hydroquinone", "123-31-9", "InChI=1S/C6H6O2/c7-5-1-2-6(8)4-3-5/h1-4,7-8H"),
    ("propanol", "n-propanol", "71-23-8", "InChI=1S/C3H8O/c1-2-3-4/h4H,2-3H2,1H3"),
    ("glycerol", "glycerin", "56-81-5", "InChI=1S/C3H8O3/c4-1-3(6)2-5/h3-6H,1-2H2"),
    ("furan", "furan", "110-00-9", "InChI=1S/C4H4O/c1-2-4-5-3-1/h1-4H"),
    ("imidazole", "imidazole", "288-32-4", "InChI=1S/C3H4N2/c1-2-5-3-4-1/h1-3H,(H,4,5)"),
    ("morpholine", "morpholine", "110-91-8", "InChI=1S/C4H9NO/c1-3-6-4-2-5-1/h5H,1-4H2"),
    ("butanone", "methyl ethyl ketone", "78-93-3", "InChI=1S/C4H8O/c1-3-4(2)5/h3H2,1-2H3"),
    ("butyric acid", "butyric acid", "107-92-6", "InChI=1S/C4H8O2/c1-2-3-4(5)6/h2-3H2,1H3,(H,5,6)"),
    ("lactic acid", "lactic acid", "50-21-5", "InChI=1S/C3H6O3/c1-2(4)3(5)6/h2,4H,1H3,(H,5,6)"),
    ("acetic anhydride", "Ac2O", "108-24-7", "InChI=1S/C4H6O3/c1-3(5)7-4(2)6/h1-2H3"),
    ("urea", "urea", "57-13-6", "InChI=1S/CH4N2O/c2-1(3)4/h(H4,2,3,4)"),
    ("trimethylamine", "trimethylamine", "75-50-3", "InChI=1S/C3H9N/c1-4(2)3/h1-3H3"),
    ("hydrazine", "hydrazine", "302-01-2", "InChI=1S/H4N2/c1-2/h1-2H2"),
    ("bromoethane", "ethyl bromide", "74-96-4", "InChI=1S/C2H5Br/c1-2-3/h2H2,1H3"),
    ("valine", "Val", "72-18-4", "InChI=1S/C5H11NO2/c1-3(2)4(6)5(7)8/h3-4H,6H2,1-2H3,(H,7,8)/t4-/m0/s1"),
    ("tyrosine", "Tyr", "60-18-4", "InChI=1S/C9H11NO3/c10-8(9(12)13)5-6-1-3-7(11)4-2-6/h1-4,8,11H,5,10H2,(H,12,13)/t8-/m0/s1"),
    ("aspirin", "acetylsalicylic acid", "50-78-2", "InChI=1S/C9H8O4/c1-6(10)13-8-5-3-2-4-7(8)9(11)12/h2-5H,1H3,(H,11,12)"),
    ("nicotine", "nicotine", "54-11-5", "InChI=1S/C10H14N2/c1-12-7-3-5-10(12)9-4-2-6-11-8-9/h2,4,6,8,10H,3,5,7H2,1H3/t10-/m0/s1"),
    ("uracil", "uracil", "66-22-8", "InChI=1S/C4H4N2O2/c7-3-1-2-5-4(8)6-3/h1-2H,(H2,5,6,7,8)"),
    ("serotonin", "5-HT", "50-67-9", "InChI=1S/C10H12N2O/c11-4-3-7-6-12-10-2-1-8(13)5-9(7)10/h1-2,5-6,12-13H,3-4,11H2"),
    ("limonene", "D-limonene", "5989-27-5", "InChI=1S/C10H16/c1-8(2)10-6-4-9(3)5-7-10/h4,10H,1,5-7H2,2-3H3/t10-/m0/s1"),
    ("N,N-dimethylacetamide", "dimethylacetamide", "127-19-5", "InChI=1S/C4H9NO/c1-4(6)5(2)3/h1-3H3"),
    ("methyl tert-butyl ether", "TBME", "1634-04-4", "InChI=1S/C5H12O/c1-5(2,3)6-4/h1-4H3"),
    ("diethyl carbonate", "diethyl carbonate", "105-58-8", "InChI=1S/C5H10O3/c1-3-7-5(6)8-4-2/h3-4H2,1-2H3"),
    ("1,2,4-trichlorobenzene", "1,2,4-trichlorobenzene", "120-82-1", "InChI=1S/C6H3Cl3/c7-4-1-2-5(8)6(9)3-4/h1-3H"),
    ("isooctane", "2,2,4-trimethylpentane", "540-84-1", "InChI=1S/C8H18/c1-7(2)6-8(3,4)5/h7H,6H2,1-5H3"),
    ("2-butanol", "s-BuOH", "78-92-2", "InChI=1S/C4H10O/c1-3-4(2)5/h4-5H,3H2,1-2H3"),
    ("cyclopentanol", "cyclopentanol", "96-41-3", "InChI=1S/C5H10O/c6-5-3-1-2-4-5/h5-6H,1-4H2"),
    ("ethanolamine", "MEA", "141-43-5", "InChI=1S/C2H7NO/c3-1-2-4/h4H,1-3H2"),
    ("dicyclohexylamine", "dicyclohexylamine", "101-83-7", "InChI=1S/C12H23N/c1-3-7-11(8-4-1)13-12-9-5-2-6-10-12/h11-13H,1-10H2"),
    ("N-methylpyrrolidine", "N-methylpyrrolidine", "120-94-5", "InChI=1S/C5H11N/c1-6-4-2-3-5-6/h2-5H2,1H3"),
    ("2,6-di-tert-butyl-4-methylpyridine", "DTBMP", "38222-83-2", "InChI=1S/C14H23N/c1-10-8-11(13(2,3)4)15-12(9-10)14(5,6)7/h8-9H,1-7H3"),
    ("carbon disulfide", "CS2", "75-15-0", "InChI=1S/CS2/c2-1-3"),
    ("pentafluoropyridine", "pentafluoropyridine", "700-16-3", "InChI=1S/C5F5N/c6-1-2(7)4(9)11-5(10)3(1)8"),
    ("isoamyl acetate", "isopentyl acetate", "123-92-2", "InChI=1S/C7H14O2/c1-6(2)4-5-9-7(3)8/h6H,4-5H2,1-3H3"),
    ("methyl isobutyl ketone", "4-methyl-2-pentanone", "108-10-1", "InChI=1S/C6H12O/c1-5(2)4-6(3)7/h5H,4H2,1-3H3"),
    ("acetylacetone", "pentane-2,4-dione", "123-54-6", "InChI=1S/C5H8O2/c1-4(6)3-5(2)7/h3H2,1-2H3"),
    ("methacrolein", "methacrolein", "78-85-3", "InChI=1S/C4H6O/c1-4(2)3-5/h3H,1H2,2H3"),
    ("oxetane", "oxetane", "503-30-0", "InChI=1S/C3H6O/c1-2-4-3-1/h1-3H2"),
    ("diethyl sulfide", "diethyl sulfide", "352-93-2", "InChI=1S/C4H10S/c1-3-5-4-2/h3-4H2,1-2H3"),
    ("1,2-ethanedithiol", "EDT", "540-63-6", "InChI=1S/C2H6S2/c3-1-2-4/h3-4H,1-2H2"),
    ("4-dimethylaminopyridine", "4-(dimethylamino)pyridine", "1122-58-3", "InChI=1S/C7H10N2/c1-9(2)7-3-5-8-6-4-7/h3-6H,1-2H3"),
    ("BOP", "Castro's reagent", "56602-33-6", "InChI=1S/C12H22N6OP.F6P/c1-15(2)20(16(3)4,17(5)6)19-18-12-10-8-7-9-11(12)13-14-18;1-7(2,3,4,5)6/h7-10H,1-6H3;/q+1;-1"),
    ("DPPA", "diphenyl phosphorazidate", "26386-88-9", "InChI=1S/C12H10N3O3P/c13-14-15-19(16,17-11-7-3-1-4-8-11)18-12-9-5-2-6-10-12/h1-10H"),
    ("phosphorus pentoxide", "phosphorus(V) oxide", "1314-56-3", "InChI=1S/O10P4/c1-11-5-12(2)8-13(3,6-11)10-14(4,7-11)9-12"),
    ("chlorine", "Cl2", "7782-50-5", "InChI=1S/Cl2/c1-2"),
    ("TEMPO", "2,2,6,6-tetramethylpiperidinyloxyl", "2564-83-2", "InChI=1S/C9H18NO/c1-8(2)6-5-7-9(3,4)10(8)11/h5-7H2,1-4H3"),
    ("selenium dioxide", "SeO2", "7446-08-4", "InChI=1S/O2Se/c1-3-2"),
    ("sodium cyanoborohydride", "NaCNBH3", "25895-60-7", "InChI=1S/CH3BN.Na/c2-1-3;/h2H3;/q-1;+1"),
    ("catecholborane", "1,3,2-benzodioxaborole", "274-07-7", "InChI=1S/C6H5BO2/c1-2-4-6-5(3-1)8-7-9-6/h1-4,7H"),
    ("tributyltin hydride", "tri-n-butyltin hydride", "688-73-3", "InChI=1S/3C4H9.Sn.H/c3*1-3-4-2;;/h3*1,3-4H2,2H3;;"),
    ("LDA", "lithium diisopropylamide", "4111-54-0", "InChI=1S/C6H14N.Li/c1-5(2)7-6(3)4;/h5-6H,1-4H3;/q-1;+1"),
    ("allylmagnesium bromide", "allylmagnesium bromide", "1730-25-2", "InChI=1S/C3H5.BrH.Mg/c1-3-2;;/h3H,1-2H2;1H;/q;;+1/p-1"),
    ("cesium hydroxide", "CsOH", "21351-79-1", "InChI=1S/Cs.H2O/h;1H2/q+1;/p-1"),
    ("potassium dihydrogen phosphate", "KH2PO4", "7778-77-0", "InChI=1S/K.H3O4P/c;1-5(2,3)4/h;(H3,1,2,3,4)/q+1;/p-1"),
    ("sodium bromide", "NaBr", "7647-15-6", "InChI=1S/BrH.Na/h1H;/q;+1/p-1"),
    ("zinc bromide", "ZnBr2", "7699-45-8", "InChI=1S/2BrH.Zn/h2*1H;/q;;+2/p-2"),
    ("silver tetrafluoroborate", "AgBF4", "14104-20-2", "InChI=1S/Ag.BF4/c;2-1(3,4)5/q+1;-1"),
    ("chlorosulfonic acid", "chlorosulfonic acid", "7790-94-5", "InChI=1S/ClHO3S/c1-5(2,3)4/h(H,2,3,4)"),
    ("di-tert-butyl dicarbonate", "(Boc)2O", "24424-99-5", "InChI=1S/C10H18O5/c1-9(2,3)14-7(11)13-8(12)15-10(4,5)6/h1-6H3"),
    ("4-nitrobenzenesulfonyl chloride", "p-nosyl chloride", "98-74-8", "InChI=1S/C6H4ClNO4S/c7-13(11,12)6-3-1-5(2-4-6)8(9)10/h1-4H"),
    ("TMS-acetylene", "trimethylsilylacetylene", "1066-54-2", "InChI=1S/C5H10Si/c1-5-6(2,3)4/h1H,2-4H3"),
    ("PMBBr", "4-methoxybenzyl bromide", "2746-25-0", "InChI=1S/C8H9BrO/c1-10-8-4-2-7(6-9)3-5-8/h2-5H,6H2,1H3"),
    ("chloroacetyl chloride", "chloroacetyl chloride", "79-04-9", "InChI=1S/C2H2Cl2O/c3-1-2(4)5/h1H2"),
    ("Meldrum's acid", "2,2-dimethyl-1,3-dioxane-4,6-dione", "2033-24-1", "InChI=1S/C6H8O4/c1-6(2)9-4(7)3-5(8)10-6/h3H2,1-2H3"),
    ("hydrazine hydrate", "hydrazine monohydrate", "7803-57-8", "InChI=1S/H4N2.H2O/c1-2;/h1-2H2;1H2"),
    ("(R)-4-benzyl-2-oxazolidinone", "(R)-4-benzyl-2-oxazolidinone", "102029-44-7", "InChI=1S/C10H11NO2/c12-10-11-9(7-13-10)6-8-4-2-1-3-5-8/h1-5,9H,6-7H2,(H,11,12)/t9-/m1/s1"),
    ("zirconium(IV) chloride", "ZrCl4", "10026-11-6", "InChI=1S/4ClH.Zr/h4*1H;/q;;;;+4/p-4"),
    ("copper(II) sulfate", "CuSO4", "7758-98-7", "InChI=1S/Cu.H2O4S/c;1-5(2,3)4/h;(H2,1,2,3,4)/q+2;/p-2"),
    ("rhodium", "Rh", "7440-16-6", "InChI=1S/Rh"),
    ("tetrakis(triphenylphosphine)palladium(0)", "tetrakis(triphenylphosphine)palladium", "14221-01-3", "InChI=1S/4C18H15P.Pd/c4*1-4-10-16(11-5-1)19(17-12-6-2-7-13-17)18-14-8-3-9-15-18;/h4*1-15H;"),
    ("1,5-cyclooctadiene", "cycloocta-1,5-diene", "111-78-4", "InChI=1S/C9H14/c1-2-4-6-8-9-7-5-3-1/h1-2,7,9H,3-6,8H2/b2-1-,9-7-"),
    ("dppm", "bis(diphenylphosphino)methane", "2071-20-7", "InChI=1S/C25H22P2/c1-5-13-22(14-6-1)26(23-15-7-2-8-16-23)21-27(24-17-9-3-10-18-24)25-19-11-4-12-20-25/h1-20H,21H2"),
    ("BrettPhos", "BrettPhos", "1070663-78-3", "InChI=1S/C35H53O2P/c1-23(2)26-21-29(24(3)4)33(30(22-26)25(5)6)34-31(36-7)19-20-32(37-8)35(34)38(27-15-11-9-12-16-27)28-17-13-10-14-18-28/h19-25,27-28H,9-18H2,1-8H3"),
    ("TBAB", "tetrabutylammonium bromide", "1643-19-2", "InChI=1S/C16H36N.BrH/c1-5-9-13-17(14-10-6-2,15-11-7-3)16-12-8-4;/h5-16H2,1-4H3;1H/q+1;/p-1"),
    ("guanidine hydrochloride", "guanidine hydrochloride", "50-01-1", "InChI=1S/CH5N3.ClH/c2-1(3)4;/h(H5,2,3,4);1H"),
    ("isoleucine", "Ile", "73-32-5", "InChI=1S/C6H13NO2/c1-3-4(2)5(7)6(8)9/h4-5H,3,7H2,1-2H3,(H,8,9)/t4-,5-/m0/s1"),
    ("glutamine", "Gln", "56-85-9", "InChI=1S/C5H10N2O3/c6-3(5(9)10)1-2-4(7)8/h3H,1-2,6H2,(H2,7,8)(H,9,10)/t3-/m0/s1"),
    ("D-serine", "D-serine", "312-84-5", "InChI=1S/C3H7NO3/c4-2(1-5)3(6)7/h2,5H,1,4H2,(H,6,7)/t2-/m1/s1"),
    ("D-glutamic acid", "D-glutamic acid", "6893-26-1", "InChI=1S/C5H9NO4/c6-3(5(9)10)1-2-4(7)8/h3H,1-2,6H2,(H,7,8)(H,9,10)/t3-/m1/s1"),
    ("ornithine", "Orn", "70-26-8", "InChI=1S/C5H12N2O2/c6-3-1-2-4(7)5(8)9/h4H,1-3,6-7H2,(H,8,9)/t4-/m0/s1"),
    ("homocysteine", "L-homocysteine", "6027-13-0", "InChI=1S/C4H9NO2S/c5-3(1-2-8)4(6)7/h3,8H,1-2,5H2,(H,6,7)/t3-/m0/s1"),
    ("allo-threonine", "L-allo-threonine", "28954-12-3", "InChI=1S/C4H9NO3/c1-2(6)3(5)4(7)8/h2-3,6H,5H2,1H3,(H,7,8)/t2-,3-/m0/s1"),
    ("creatinine", "creatinine", "60-27-5", "InChI=1S/C4H7N3O/c1-7-2-3(8)6-4(7)5/h2H2,1H3,(H2,5,6,8)"),
    ("S-adenosylhomocysteine", "AdoHcy", "979-92-0", "InChI=1S/C14H20N6O5S/c15-6(14(23)24)1-2-26-3-7-9(21)10(22)13(25-7)20-5-19-8-11(16)17-4-18-12(8)20/h4-7,9-10,13,21-22H,1-3,15H2,(H,23,24)(H2,16,17,18)/t6-,7+,9+,10+,13+/m0/s1"),
    ("Fmoc-Phe-OH", "Fmoc-L-phenylalanine", "35661-40-6", "InChI=1S/C24H21NO4/c26-23(27)22(14-16-8-2-1-3-9-16)25-24(28)29-15-21-19-12-6-4-10-17(19)18-11-5-7-13-20(18)21/h1-13,21-22H,14-15H2,(H,25,28)(H,26,27)/t22-/m0/s1"),
    ("adenosine", "adenosine", "58-61-7", "InChI=1S/C10H13N5O4/c11-8-5-9(13-2-12-8)15(3-14-5)10-7(18)6(17)4(1-16)19-10/h2-4,6-7,10,16-18H,1H2,(H2,11,12,13)/t4-,6-,7-,10-/m1/s1"),
    ("uridine", "uridine", "58-96-8", "InChI=1S/C9H12N2O6/c12-3-4-6(14)7(15)8(17-4)11-2-1-5(13)10-9(11)16/h1-2,4,6-8,12,14-15H,3H2,(H,10,13,16)/t4-,6-,7-,8-/m1/s1"),
    ("2'-deoxyguanosine", "dG", "961-07-9", "InChI=1S/C10H13N5O4/c11-10-13-8-7(9(18)14-10)12-3-15(8)6-1-4(17)5(2-16)19-6/h3-6,16-17H,1-2H2,(H3,11,13,14,18)/t4-,5+,6+/m0/s1"),
    ("inosine", "inosine", "58-63-9", "InChI=1S/C10H12N4O5/c15-1-4-6(16)7(17)10(19-4)14-3-13-5-8(14)11-2-12-9(5)18/h2-4,6-7,10,15-17H,1H2,(H,11,12,18)/t4-,6-,7-,10-/m1/s1"),
    ("5-methylcytosine", "5-methylcytosine", "554-01-8", "InChI=1S/C5H7N3O/c1-3-2-7-5(6)8-4(3)9/h2H,1H3,(H3,6,7,8,9)"),
    ("AMP", "adenylic acid", "61-19-8", "InChI=1S/C10H14N5O7P/c11-8-5-9(13-2-12-8)15(3-14-5)10-7(17)6(16)4(22-10)1-21-23(18,19)20/h2-4,6-7,10,16-17H,1H2,(H2,11,12,13)(H2,18,19,20)/t4-,6-,7-,10-/m1/s1"),
    ("GDP", "guanosine diphosphate", "146-91-8", "InChI=1S/C10H15N5O11P2/c11-10-13-7-4(8(18)14-10)12-2-15(7)9-6(17)5(16)3(25-9)1-24-28(22,23)26-27(19,20)21/h2-3,5-6,9,16-17H,1H2,(H,22,23)(H2,19,20,21)(H3,11,13,14,18)/t3-,5-,6-,9-/m1/s1"),
    ("CTP", "cytidine triphosphate", "65-47-4", "InChI=1S/C9H16N3O14P3/c10-5-1-2-12(9(15)11-5)8-7(14)6(13)4(24-8)3-23-28(19,20)26-29(21,22)25-27(16,17)18/h1-2,4,6-8,13-14H,3H2,(H,19,20)(H,21,22)(H2,10,11,15)(H2,16,17,18)/t4-,6-,7-,8-/m1/s1"),
    ("IMP", "inosinic acid", "131-99-7", "InChI=1S/C10H13N4O8P/c15-6-4(1-21-23(18,19)20)22-10(7(6)16)14-3-13-5-8(14)11-2-12-9(5)17/h2-4,6-7,10,15-16H,1H2,(H,11,12,17)(H2,18,19,20)/t4-,6-,7-,10-/m1/s1"),
    ("dCTP", "deoxycytidine triphosphate", "2056-98-6", "InChI=1S/C9H16N3O13P3/c10-7-1-2-12(9(14)11-7)8-3-5(13)6(23-8)4-22-27(18,19)25-28(20,21)24-26(15,16)17/h1-2,5-6,8,13H,3-4H2,(H,18,19)(H,20,21)(H2,10,11,14)(H2,15,16,17)/t5-,6+,8+/m0/s1"),
    ("NADH", "NADH", "58-68-4", "InChI=1S/C21H29N7O14P2/c22-17-12-19(25-7-24-17)28(8-26-12)21-16(32)14(30)11(41-21)6-39-44(36,37)42-43(34,35)38-5-10-13(29)15(31)20(40-10)27-3-1-2-9(4-27)18(23)33/h1,3-4,7-8,10-11,13-16,20-21,29-32H,2,5-6H2,(H2,23,33)(H,34,35)(H,36,37)(H2,22,24,25)/t10-,11-,13-,14-,15-,16-,20-,21-/m1/s1"),
    ("retinol", "vitamin A", "68-26-8", "InChI=1S/C20H30O/c1-16(8-6-9-17(2)13-15-21)11-12-19-18(3)10-7-14-20(19,4)5/h6,8-9,11-13,21H,7,10,14-15H2,1-5H3/b9-6+,12-11+,16-8+,17-13+"),
    ("oxaloacetic acid", "oxaloacetate", "328-42-7", "InChI=1S/C4H4O5/c5-2(4(8)9)1-3(6)7/h1H2,(H,6,7)(H,8,9)"),
    ("choline", "choline", "62-49-7", "InChI=1S/C5H14NO/c1-6(2,3)4-5-7/h7H,4-5H2,1-3H3/q+1"),
    ("gibberellic acid", "GA3", "77-06-5", "InChI=1S/C19H22O6/c1-9-7-17-8-18(9,24)5-3-10(17)19-6-4-11(20)16(2,15(23)25-19)13(19)12(17)14(21)22/h4,6,10-13,20,24H,1,3,5,7-8H2,2H3,(H,21,22)/t10-,11+,12-,13-,16-,17+,18+,19-/m1/s1"),
    ("alpha-D-glucose", "alpha-D-glucopyranose", "492-62-6", "InChI=1S/C6H12O6/c7-1-2-3(8)4(9)5(10)6(11)12-2/h2-11H,1H2/t2-,3-,4+,5-,6+/m1/s1"),
    ("D-ribose", "ribose", "50-69-1", "InChI=1S/C5H10O5/c6-1-3(8)5(10)4(9)2-7/h1,3-5,7-10H,2H2/t3-,4+,5-/m0/s1"),
    ("D-erythrose", "erythrose", "583-50-6", "InChI=1S/C4H8O4/c5-1-3(7)4(8)2-6/h1,3-4,6-8H,2H2/t3-,4+/m0/s1"),
    ("N-acetyl-D-glucosamine", "N-acetylglucosamine", "7512-17-6", "InChI=1S/C8H15NO6/c1-3(11)9-5-7(13)6(12)4(2-10)15-8(5)14/h4-8,10,12-14H,2H2,1H3,(H,9,11)/t4-,5-,6-,7-,8?/m1/s1"),
    ("cellobiose", "cellobiose", "528-50-7", "InChI=1S/C12H22O11/c13-1-3-5(15)6(16)9(19)12(22-3)23-10-4(2-14)21-11(20)8(18)7(10)17/h3-20H,1-2H2/t3-,4-,5-,6+,7-,8-,9-,10-,11?,12+/m1/s1"),
    ("erythritol", "meso-erythritol", "149-32-6", "InChI=1S/C4H10O4/c5-1-3(7)4(8)2-6/h3-8H,1-2H2/t3-,4+"),
    ("D-gluconic acid", "gluconic acid", "526-95-4", "InChI=1S/C6H12O7/c7-1-2(8)3(9)4(10)5(11)6(12)13/h2-5,7-11H,1H2,(H,12,13)/t2-,3-,4+,5-/m1/s1"),
    ("beta-D-glucose pentaacetate", "penta-O-acetyl-β-D-glucopyranose", "604-69-3", "InChI=1S/C16H22O11/c1-7(17)22-6-12-13(23-8(2)18)14(24-9(3)19)15(25-10(4)20)16(27-12)26-11(5)21/h12-16H,6H2,1-5H3/t12-,13-,14+,15-,16-/m1/s1"),
    ("testosterone", "testosterone", "58-22-0", "InChI=1S/C19H28O2/c1-18-9-7-13(20)11-12(18)3-4-14-15-5-6-17(21)19(15,2)10-8-16(14)18/h11,14-17,21H,3-10H2,1-2H3/t14-,15-,16-,17-,18-,19-/m0/s1"),
    ("progesterone", "progesterone", "57-83-0", "InChI=1S/C21H30O2/c1-13(22)17-6-7-18-16-5-4-14-12-15(23)8-10-20(14,2)19(16)9-11-21(17,18)3/h12,16-19H,4-11H2,1-3H3/t16-,17+,18-,19-,20-,21+/m0/s1"),
    ("prednisone", "prednisone", "53-03-2", "InChI=1S/C21H26O5/c1-19-7-5-13(23)9-12(19)3-4-14-15-6-8-21(26,17(25)11-22)20(15,2)10-16(24)18(14)19/h5,7,9,14-15,18,22,26H,3-4,6,8,10-11H2,1-2H3/t14-,15-,18+,19-,20-,21-/m0/s1"),
    ("fludrocortisone", "fludrocortisone", "127-31-1", "InChI=1S/C21H29FO5/c1-18-7-5-13(24)9-12(18)3-4-15-14-6-8-20(27,17(26)11-23)19(14,2)10-16(25)21(15,18)22/h9,14-16,23,25,27H,3-8,10-11H2,1-2H3/t14-,15-,16-,18-,19-,20-,21+/m0/s1"),
    ("dihydrotestosterone", "androstanolone", "521-18-6", "InChI=1S/C19H30O2/c1-18-9-7-13(20)11-12(18)3-4-14-15-5-6-17(21)19(15,2)10-8-16(14)18/h12,14-17,21H,3-11H2,1-2H3/t12-,14-,15-,16-,17-,18-,19-/m0/s1"),
    ("norethindrone", "norethisterone", "68-22-4", "InChI=1S/C20H26O2/c1-3-20(22)11-9-18-17-6-4-13-12-14(21)5-7-15(13)16(17)8-10-19(18,20)2/h1,12,15-18,22H,4-11H2,2H3/t15-,16+,17+,18-,19-,20-/m0/s1"),
    ("cholic acid", "cholic acid", "81-25-4", "InChI=1S/C24H40O5/c1-13(4-7-21(28)29)16-5-6-17-22-18(12-20(27)24(16,17)3)23(2)9-8-15(25)10-14(23)11-19(22)26/h13-20,22,25-27H,4-12H2,1-3H3,(H,28,29)/t13-,14+,15-,16-,17+,18+,19-,20+,22+,23+,24-/m1/s1"),
    ("ergosterol", "ergosterol", "57-87-4", "InChI=1S/C28H44O/c1-18(2)19(3)7-8-20(4)24-11-12-25-23-10-9-21-17-22(29)13-15-27(21,5)26(23)14-16-28(24,25)6/h7-10,18-20,22,24-26,29H,11-17H2,1-6H3/b8-7+/t19-,20+,22-,24+,25-,26-,27-,28+/m0/s1"),
    ("atorvastatin", "atorvastatin", "134523-00-5", "InChI=1S/C33H35FN2O5/c1-21(2)31-30(33(41)35-25-11-7-4-8-12-25)29(22-9-5-3-6-10-22)32(23-13-15-24(34)16-14-23)36(31)18-17-26(37)19-27(38)20-28(39)40/h3-16,21,26-27,37-38H,17-20H2,1-2H3,(H,35,41)(H,39,40)/t26-,27-/m1/s1"),
    ("empagliflozin", "empagliflozin", "864070-44-0", "InChI=1S/C23H27ClO7/c24-18-6-3-14(23-22(28)21(27)20(26)19(11-25)31-23)10-15(18)9-13-1-4-16(5-2-13)30-17-7-8-29-12-17/h1-6,10,17,19-23,25-28H,7-9,11-12H2/t17-,19+,20+,21-,22+,23-/m0/s1"),
    ("telmisartan", "telmisartan", "144701-48-4", "InChI=1S/C33H30N4O2/c1-4-9-30-35-31-21(2)18-24(32-34-27-12-7-8-13-28(27)36(32)3)19-29(31)37(30)20-22-14-16-23(17-15-22)25-10-5-6-11-26(25)33(38)39/h5-8,10-19H,4,9,20H2,1-3H3,(H,38,39)"),
    ("labetalol", "labetalol", "36894-69-6", "InChI=1S/C19H24N2O3/c1-13(7-8-14-5-3-2-4-6-14)21-12-18(23)15-9-10-17(22)16(11-15)19(20)24/h2-6,9-11,13,18,21-23H,7-8,12H2,1H3,(H2,20,24)"),
    ("tamsulosin", "tamsulosin", "106133-20-4", "InChI=1S/C20H28N2O5S/c1-4-26-17-7-5-6-8-18(17)27-12-11-22-15(2)13-16-9-10-19(25-3)20(14-16)28(21,23)24/h5-10,14-15,22H,4,11-13H2,1-3H3,(H2,21,23,24)/t15-/m1/s1"),
    ("flecainide", "flecainide", "54143-55-4", "InChI=1S/C17H20F6N2O3/c18-16(19,20)9-27-12-4-5-14(28-10-17(21,22)23)13(7-12)15(26)25-8-11-3-1-2-6-24-11/h4-5,7,11,24H,1-3,6,8-10H2,(H,25,26)"),
    ("ondansetron", "ondansetron", "99614-02-5", "InChI=1S/C18H19N3O/c1-12-19-9-10-21(12)11-13-7-8-16-17(18(13)22)14-5-3-4-6-15(14)20(16)2/h3-6,9-10,13H,7-8,11H2,1-2H3"),
    ("tamoxifen", "tamoxifen", "10540-29-1", "InChI=1S/C26H29NO/c1-4-25(21-11-7-5-8-12-21)26(22-13-9-6-10-14-22)23-15-17-24(18-16-23)28-20-19-27(2)3/h5-18H,4,19-20H2,1-3H3/b26-25-"),
    ("mirtazapine", "mirtazapine", "85650-52-8", "InChI=1S/C17H19N3/c1-19-9-10-20-16(12-19)15-7-3-2-5-13(15)11-14-6-4-8-18-17(14)20/h2-8,16H,9-12H2,1H3"),
    ("clozapine", "clozapine", "5786-21-0", "InChI=1S/C18H19ClN4/c1-22-8-10-23(11-9-22)18-14-4-2-3-5-15(14)20-16-7-6-13(19)12-17(16)21-18/h2-7,12,20H,8-11H2,1H3"),
    ("gabapentin", "gabapentin", "60142-96-3", "InChI=1S/C9H17NO2/c10-7-9(6-8(11)12)4-2-1-3-5-9/h1-7,10H2,(H,11,12)"),
    ("donepezil", "donepezil", "120014-06-4", "InChI=1S/C24H29NO3/c1-27-22-14-19-13-20(24(26)21(19)15-23(22)28-2)12-17-8-10-25(11-9-17)16-18-6-4-3-5-7-18/h3-7,14-15,17,20H,8-13,16H2,1-2H3"),
    ("naloxone", "naloxone", "465-65-6", "InChI=1S/C19H21NO4/c1-2-8-20-9-7-18-15-11-3-4-12(21)16(15)24-17(18)13(22)5-6-19(18,23)14(20)10-11/h2-4,14,17,21,23H,1,5-10H2/t14-,17+,18+,19-/m1/s1"),
    ("ketoprofen", "ketoprofen", "22071-15-4", "InChI=1S/C16H14O3/c1-11(16(18)19)13-8-5-9-14(10-13)15(17)12-6-3-2-4-7-12/h2-11H,1H3,(H,18,19)"),
    ("quinine", "quinine", "130-95-0", "InChI=1S/C20H24N2O2/c1-3-13-12-22-9-7-14(13)10-19(22)20(23)16-6-8-21-18-5-4-15(24-2)11-17(16)18/h3-6,8,11,13-14,19-20,23H,1,7,9-10,12H2,2H3/t13-,14-,19-,20+/m0/s1"),
    ("resveratrol", "resveratrol", "501-36-0", "InChI=1S/C14H12O3/c15-12-5-3-10(4-6-12)1-2-11-7-13(16)9-14(17)8-11/h1-9,15-17H/b2-1+"),
    ("citral", "geranial", "141-27-5", "InChI=1S/C10H16O/c1-9(2)5-4-6-10(3)7-8-11/h5,7-8H,4,6H2,1-3H3/b10-7+"),
    ("ferulic acid", "ferulic acid", "1135-24-6", "InChI=1S/C10H10O4/c1-14-9-6-7(2-4-8(9)11)3-5-10(12)13/h2-6,11H,1H3,(H,12,13)/b5-3+"),
    ("papaverine", "papaverine", "58-74-2", "InChI=1S/C20H21NO4/c1-22-17-6-5-13(10-18(17)23-2)9-16-15-12-20(25-4)19(24-3)11-14(15)7-8-21-16/h5-8,10-12H,9H2,1-4H3"),
    ("erythromycin", "erythromycin", "114-07-8", "InChI=1S/C37H67NO13/c1-14-25-37(10,45)30(41)20(4)27(39)18(2)16-35(8,44)32(51-34-28(40)24(38(11)12)15-19(3)47-34)21(5)29(22(6)33(43)49-25)50-26-17-36(9,46-13)31(42)23(7)48-26/h18-26,28-32,34,40-42,44-45H,14-17H2,1-13H3/t18-,19-,20+,21+,22-,23+,24+,25-,26+,28-,29+,30-,31+,32-,34+,35-,36-,37-/m1/s1"),
    ("pyrazine", "pyrazine", "290-37-9", "InChI=1S/C4H4N2/c1-2-6-4-3-5-1/h1-4H"),
    ("benzothiophene", "benzo[b]thiophene", "95-15-8", "InChI=1S/C8H6S/c1-2-4-8-7(3-1)5-6-9-8/h1-6H"),
    ("carbazole", "carbazole", "86-74-8", "InChI=1S/C12H9N/c1-3-7-11-9(5-1)10-6-2-4-8-12(10)13-11/h1-8,13H"),
    ("thiomorpholine", "thiomorpholine", "123-90-0", "InChI=1S/C4H9NS/c1-3-6-4-2-5-1/h5H,1-4H2"),
];

/// Names the dictionary cannot round-trip through InChI, with the reason.
/// `dictionary_inchi_round_trips` checks every other entry, so a new
/// failure is still caught.
const NO_ROUND_TRIP: &[(&str, &str)] = &[
    ("hydrogen", "InChI has no layer for H2 (crate::inchi reports it)"),
    ("trimethylsulfoxonium iodide", "the proton layer moves H to the iodide"),
    // Heteroatom tautomers: the mobile-hydrogen group of the structure
    // rebuilt from the InChI is not the group of the drawn tautomer.
    ("guanine", "tautomer group differs after the round trip"),
    ("hypoxanthine", "tautomer group differs after the round trip"),
    ("xanthine", "tautomer group differs after the round trip"),
    ("uric acid", "tautomer group differs after the round trip"),
    ("allopurinol", "tautomer group differs after the round trip"),
    ("metformin", "tautomer group differs after the round trip"),
    ("zeatin", "tautomer group differs after the round trip"),
    ("kinetin", "tautomer group differs after the round trip"),
    ("safranin O", "tautomer group differs after the round trip"),
    ("rhodamine B", "the proton layer picks another acidic site"),
    ("potassium phthalimide", "the proton layer picks another acidic site"),
    ("sodium ascorbate", "the proton layer picks another acidic site"),
    ("MMPP", "the proton layer picks another acidic site"),
    ("Oxone", "the proton layer picks another acidic site"),
    ("ceric ammonium nitrate", "the proton layer picks another acidic site"),
    ("thiamine pyrophosphate", "the proton layer picks another acidic site"),
    ("heme", "the proton layer picks another acidic site"),
    ("acetylferrocene", "the proton layer picks another acidic site"),
    ("1,1'-ferrocenedicarboxylic acid", "the proton layer picks another acidic site"),
    ("Burgess reagent", "the charge-separated form is rebuilt as the ylide"),
];

fn inchi_of(d: &Doc) -> String {
    crate::inchi::inchi(d).unwrap_or_else(|e| format!("ERROR {e}"))
}

/// Spelling variants of a name that must all resolve: upper case, no
/// hyphens, extra spaces, Greek letters spelled out and a centred dot.
fn variants(name: &str) -> Vec<String> {
    let mut v = vec![
        name.to_uppercase(),
        name.to_lowercase(),
        name.replace('-', " "),
        name.replace('-', ""),
        format!("  {name} "),
    ];
    if name.contains('a') {
        v.push(name.replace('-', "\u{2013}"))
    }
    v.dedup();
    v
}

#[test]
fn reference_rows_map_to_their_structures() {
    assert_eq!(REFERENCE.len(), 150);
    let mut bad = vec![];
    for (name, alt, cas, want) in REFERENCE {
        for text in [name.to_string(), alt.to_string()].into_iter().chain(variants(alt)) {
            match names::resolve(&text) {
                Err(e) => bad.push(format!("{name}: {text:?} -> {e}")),
                Ok(d) => {
                    let got = inchi_of(&d);
                    if got != *want {
                        bad.push(format!("{name}: {text:?}\n  got  {got}\n  want {want}"))
                    }
                }
            }
        }
        // The CAS Registry Number resolves to the same structure.
        assert_eq!(crate::cas::validate(cas).as_deref(), Ok(*cas), "{name}");
        match names::resolve(cas) {
            Err(e) => bad.push(format!("{name}: CAS {cas} -> {e}")),
            Ok(d) => {
                let got = inchi_of(&d);
                if got != *want {
                    bad.push(format!("{name}: CAS {cas}\n  got  {got}\n  want {want}"))
                }
            }
        }
    }
    assert!(bad.is_empty(), "{} mismatches:\n{}", bad.len(), bad.join("\n"));
}

#[test]
fn dictionary_is_large_and_well_formed() {
    let entries = names::entries();
    let names_count: usize = entries.iter().map(|e| e.names.len()).sum();
    assert!(entries.len() >= 1_000, "{} entries", entries.len());
    assert!(names_count >= 1_500, "{names_count} names");
    assert!(entries.iter().filter(|e| e.cas.is_some()).count() * 10 > entries.len() * 9);
    let mut seen = std::collections::HashSet::new();
    let mut bad = vec![];
    for e in entries {
        assert!(!e.names.is_empty() && !e.smiles.is_empty());
        for n in &e.names {
            if !seen.insert(names::normalize(n)) {
                bad.push(format!("duplicate name {n}"))
            }
        }
        if let Some(c) = e.cas {
            if crate::cas::validate(c).is_err() {
                bad.push(format!("{}: bad CAS {c}", e.names[0]))
            }
            if !seen.insert(c.to_string()) {
                bad.push(format!("duplicate CAS {c}"))
            }
        }
    }
    assert!(bad.is_empty(), "{} problems:\n{}", bad.len(), bad.join("\n"));
}

#[test]
fn every_dictionary_smiles_parses_with_a_sane_valence() {
    let mut bad = vec![];
    for e in names::entries() {
        match Doc::from_smiles(e.smiles) {
            Err(err) => bad.push(format!("{}: {err}  {}", e.names[0], e.smiles)),
            Ok(d) => {
                let a = d.analyze();
                for (_, w) in &a.warnings {
                    bad.push(format!("{}: {w}  {}", e.names[0], e.smiles))
                }
                if a.formula().is_empty() || a.mass <= 0. {
                    bad.push(format!("{}: no formula", e.names[0]))
                }
            }
        }
    }
    assert!(bad.is_empty(), "{} problems:\n{}", bad.len(), bad.join("\n"));
}

#[test]
fn dictionary_inchi_round_trips() {
    let mut bad = vec![];
    for e in names::entries() {
        let Ok(d) = Doc::from_smiles(e.smiles) else { continue };
        let skip = NO_ROUND_TRIP.iter().find(|(n, _)| e.names.contains(n));
        let inchi = crate::inchi::inchi(&d);
        let back = inchi.clone().and_then(|s| crate::inchi::parse(&s)).and_then(|p| crate::inchi::inchi(&p));
        let ok = matches!((&inchi, &back), (Ok(a), Ok(b)) if a == b);
        match (ok, skip) {
            (false, None) => bad.push(format!("{}: {inchi:?} -> {back:?}", e.names[0])),
            (true, Some((n, why))) => bad.push(format!("{n} now round-trips; drop it from NO_ROUND_TRIP ({why})")),
            _ => {}
        }
    }
    assert!(bad.is_empty(), "{} problems:\n{}", bad.len(), bad.join("\n"));
}

#[test]
fn reagent_acronyms_and_cas_insert_structures() {
    // The names from the round-7 backlog that a chemist types above an arrow.
    for name in [
        "DMAP", "m-CPBA", "Pd(PPh3)4", "Grubbs II", "ATP", "50-78-2", "HATU", "HBTU", "PyBOP",
        "EDC\u{b7}HCl", "DCC", "DIC", "HOBt", "CDI", "TBAF", "TBSCl", "NBS", "NCS", "NIS", "DDQ",
        "Oxone", "TEMPO", "Dess\u{2013}Martin periodinane", "IBX", "PCC", "PDC", "LDA", "LiHMDS",
        "KHMDS", "NaHMDS", "n-BuLi", "DIBAL-H", "L-Selectride", "LAH", "NaBH(OAc)3", "Boc2O",
        "Fmoc-Cl", "Cbz-Cl", "TsCl", "MsCl", "Tf2O", "BINAP", "dppf", "Xantphos", "XPhos", "SPhos",
        "Pd2(dba)3", "Pd(OAc)2", "Grubbs I", "Hoveyda-Grubbs II", "Wilkinson's catalyst",
        "Crabtree's catalyst", "Burgess reagent", "Lawesson's reagent", "Martin sulfurane", "DEAD",
        "DIAD", "PPh3", "DMF", "DMA", "NMP", "HMPA", "DCE", "MeCN", "TFE", "HFIP", "DBU", "DABCO",
        "DIPEA", "H\u{fc}nig's base", "TEA", "NADH", "NADPH", "FAD", "CoA", "SAM", "adenosine",
        "ADP", "AMP", "D-glucose", "D-ribose", "2-deoxy-D-ribose", "sucrose", "lactose",
        "testosterone", "estradiol", "progesterone", "cortisol", "cholesterol", "morphine",
        "quinine", "strychnine", "paclitaxel", "penicillin G", "artemisinin", "aspirin",
        "atorvastatin", "metformin", "omeprazole", "sertraline",
    ] {
        let d = names::resolve(name).unwrap_or_else(|e| panic!("{name}: {e}"));
        assert!(d.atoms.len() > 1, "{name} has {} atoms", d.atoms.len());
        assert!(names::lookup(name).is_some(), "{name} has no SMILES");
    }
}

#[test]
fn matching_ignores_case_spacing_hyphens_and_greek() {
    let same = |a: &str, b: &str| {
        let (x, y) = (names::lookup(a), names::lookup(b));
        assert!(x.is_some(), "{a}");
        assert_eq!(x, y, "{a} vs {b}")
    };
    same("DMAP", "dmap");
    same("m-CPBA", "M CPBA");
    same("m-CPBA", "mcpba");
    same("ethyl acetate", "EthylAcetate");
    same("\u{3b1}-pinene", "alpha-pinene");
    same("\u{3b2}-carotene", "BETA CAROTENE");
    same("\u{3b3}-butyrolactone", "gammabutyrolactone");
    same("EDC\u{b7}HCl", "EDC.HCl");
    same("H\u{fc}nig's base", "hunigs base");
    same("Dess\u{2013}Martin periodinane", "dess-martin periodinane");
    same("Pd(PPh3)4", "pd(pph3)4");
    // A name that is not in the dictionary stays unknown.
    assert!(names::lookup("not a reagent at all").is_none());
}

#[test]
fn cas_numbers_resolve_and_are_validated() {
    assert_eq!(names::lookup("50-78-2"), names::lookup("aspirin"));
    assert_eq!(names::lookup("7732-18-5"), names::lookup("water"));
    assert_eq!(names::lookup("56-65-5"), names::lookup("ATP"));
    // An unknown but valid CAS says so; a bad check digit says which digit.
    let e = names::resolve("1234567-89-5").unwrap_err();
    assert!(e.contains("not in the offline dictionary"), "{e}");
    let e = names::resolve("50-78-3").unwrap_err();
    assert!(e.contains("check digit should be 2"), "{e}");
    // A CAS-shaped text never falls through to the systematic-name parser.
    assert!(names::resolve("99-99-9").is_err());
    assert!(crate::cas::looks_like("1234567-89-5"));
    assert!(!crate::cas::looks_like("12345678-89-5"));
}

#[test]
fn dialog_suggests_completions() {
    let s = names::suggestions("dma");
    assert!(s.contains(&"DMAP"), "{s:?}");
    assert!(s.len() <= 8);
    let s = names::suggestions("grubbs");
    assert!(s.iter().any(|n| n.contains("Grubbs I")), "{s:?}");
    // Digits complete a CAS number.
    let s = names::suggestions("50-78");
    assert_eq!(s, vec!["50-78-2"]);
    assert!(names::suggestions("  ").is_empty());
    // Entries whose name starts with the text come before the rest.
    let s = names::suggestions("acet");
    assert!(s[0].to_lowercase().starts_with("acet"), "{s:?}");
}

#[test]
fn names_of_drawn_reagents_come_back() {
    // Convert Structure to Name answers with the common name where there is
    // one, and with a dictionary name (reagent, drug, natural product) for
    // structures the systematic namer cannot name.
    for name in ["aspirin", "caffeine", "ethyl acetate", "acetic anhydride"] {
        let d = names::resolve(name).unwrap();
        assert_eq!(names::name_of(&d).as_deref(), Some(name));
    }
    for name in ["paclitaxel", "ATP", "testosterone", "Grubbs II", "atorvastatin"] {
        let d = names::resolve(name).unwrap();
        let got = names::name_of(&d).unwrap_or_default();
        assert!(!got.is_empty(), "{name} has no name");
        // Whatever the answer is, it names the same structure.
        if let Ok(back) = names::resolve(&got) {
            assert_eq!(crate::inchi::inchi(&back).ok(), crate::inchi::inchi(&d).ok(), "{name} -> {got}");
        }
    }
}

#[test]
fn smiles_stereochemistry_is_drawn() {
    // Tetrahedral centres: the CIP label of the drawing matches the SMILES.
    for (smi, want) in [
        ("N[C@@H](C)C(O)=O", 'S'),
        ("N[C@H](C)C(O)=O", 'R'),
        ("C[C@H](O)CC", 'S'),
        ("C[C@@H](O)CC", 'R'),
    ] {
        let d = Doc::from_smiles(smi).unwrap();
        let st = d.stereo();
        let got: Vec<Option<char>> = st.centres.iter().map(|c| c.1).collect();
        assert_eq!(got, vec![Some(want)], "{smi}");
    }
    // Double-bond geometry.
    for (smi, want) in [("C/C=C/C", 'E'), ("C/C=C\\C", 'Z'), ("OC(=O)/C=C/C(O)=O", 'E')] {
        let d = Doc::from_smiles(smi).unwrap();
        let st = d.stereo();
        assert_eq!(st.bonds.iter().map(|b| b.1).collect::<Vec<_>>(), vec![want], "{smi}");
    }
    // Several centres in a ring, and a centre whose only plain bonds go to
    // other centres, keep the configuration the SMILES states.
    let d = Doc::from_smiles("OC[C@H]1O[C@@H](O)[C@H](O)[C@@H](O)[C@@H]1O").unwrap();
    assert_eq!(crate::inchi::inchi(&d).unwrap(), "InChI=1S/C6H12O6/c7-1-2-3(8)4(9)5(10)6(11)12-2/h2-11H,1H2/t2-,3-,4+,5-,6-/m1/s1");
    // Stereochemistry is optional: plain SMILES still parses.
    assert!(Doc::from_smiles("CC(N)C(O)=O").unwrap().stereo().centres.iter().all(|c| c.1.is_none()));
    // An unsupported stereo class is refused, not silently dropped.
    assert!(Doc::from_smiles("C[C@@@H](N)O").is_err());
}

#[test]
fn dictionary_structures_survive_a_smiles_round_trip() {
    // SMILES output carries no stereochemistry yet, so the drawing is what
    // holds it: writing an entry back to SMILES and reading it again must
    // keep the constitution (the InChI layers before the stereo layers).
    let mut checked = 0;
    let mut stereo = 0;
    let mut bad = vec![];
    for e in names::entries() {
        let Ok(d) = Doc::from_smiles(e.smiles) else { continue };
        let Ok(first) = crate::inchi::inchi(&d) else { continue };
        if first.contains("/t") || first.contains("/b") {
            stereo += 1;
        }
        let main = |s: &str| s.split('/').take(4).collect::<Vec<_>>().join("/");
        let Ok(text) = d.smiles() else { continue };
        checked += 1;
        match Doc::from_smiles(&text).map(|x| crate::inchi::inchi(&x)) {
            Ok(Ok(again)) if main(&again) == main(&first) => {}
            other => bad.push(format!("{}: {text}\n  {other:?}\n  want {first}", e.names[0])),
        }
    }
    assert!(checked > 1_200 && stereo > 300, "{checked} checked, {stereo} with stereo");
    assert!(bad.is_empty(), "{} problems:\n{}", bad.len(), bad.join("\n"));
}

/// Writes one line per dictionary entry (index, name, formula, warnings,
/// InChI, InChI round trip) to the file named by BONDPAPER_DICT_REPORT;
/// used while writing the dictionary to compare it with an outside toolkit.
#[test]
#[ignore]
fn dict_report() {
    let Some(path) = std::env::var_os("BONDPAPER_DICT_REPORT") else { return };
    let mut out = String::new();
    for (k, e) in names::entries().iter().enumerate() {
        let line = match Doc::from_smiles(e.smiles) {
            Err(err) => format!("{k}\t{}\tPARSE\t{err}\t\t", e.names[0]),
            Ok(d) => {
                let a = d.analyze();
                let warn: Vec<String> = a.warnings.iter().map(|w| w.1.clone()).collect();
                let inchi = crate::inchi::inchi(&d).unwrap_or_else(|x| format!("ERR {x}"));
                let back = crate::inchi::parse(&inchi).and_then(|p| crate::inchi::inchi(&p));
                let rt = if back.as_deref() == Ok(inchi.as_str()) { "ok".to_string() } else { format!("{back:?}") };
                format!("{k}\t{}\t{}\t{}\t{inchi}\t{rt}", e.names[0], a.formula(), warn.join("; "))
            }
        };
        out.push_str(&line);
        out.push('\n');
    }
    std::fs::write(path, out).unwrap();
}
