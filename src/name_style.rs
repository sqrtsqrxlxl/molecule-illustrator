//! Retained names in generated structure names (R6-3).
//!
//! The namer (`crate::iupac`) builds fully systematic names: "ethanoic
//! acid", "ethyl ethanoate", "N,N-dimethylmethanamide". Chemists, and the
//! reference program, write the retained names instead: "acetic acid",
//! "ethyl acetate", "N,N-dimethylformamide", "2-aminoacetic acid". [`retained`]
//! rewrites a systematic name into that style; it is applied to every name
//! shown to the user (`crate::prefs::style_name`) unless Preferences ▸
//! Building/Display ▸ "Fully systematic names" is on.
//!
//! The rewrite works on the parent words only, so it never changes what a
//! name means:
//! - acetic family: ethanoic → acetic, ethanoate → acetate, ethanoyl →
//!   acetyl, ethanamide → acetamide, ethanenitrile → acetonitrile, ethanal
//!   → acetaldehyde, with any substituents on C2 ("2-chloroacetic acid");
//! - formic family: methanoic → formic, methanoate → formate, methanoyl →
//!   formyl, methanamide → formamide, methanal → formaldehyde, only when the
//!   carbon itself is unsubstituted (N-substituents are fine:
//!   "N-methylformamide"; "cyanomethanoic acid" stays as it is);
//! - oxalic, malonic and succinic acids and their esters, salts and acyl
//!   halides ("diethyl 2-methylmalonate", "oxalyl dichloride");
//! - the prefixes acetyloxy → acetoxy and acetylamino → acetamido (and
//!   formylamino → formamido), which need no parentheses.
//!
//! [`WORD_ENDS`] and [`systematic_prefixes`] are the inverse, used by
//! `crate::iupac::parse` so every retained name reads back.

/// Parent words of the acetic and dicarboxylic families, longest first.
const ACETIC: [(&str, &str); 15] = [
    ("propanedioate", "malonate"),
    ("propanedioic", "malonic"),
    ("propanedioyl", "malonyl"),
    ("ethanedioate", "oxalate"),
    ("ethanedioic", "oxalic"),
    ("ethanedioyl", "oxalyl"),
    ("butanedioate", "succinate"),
    ("butanedioic", "succinic"),
    ("butanedioyl", "succinyl"),
    ("ethanenitrile", "acetonitrile"),
    ("ethanamide", "acetamide"),
    ("ethanoate", "acetate"),
    ("ethanoic", "acetic"),
    ("ethanoyl", "acetyl"),
    ("ethanal", "acetaldehyde"),
];
/// Parent words of the formic family.
const FORMIC: [(&str, &str); 5] = [
    ("methanamide", "formamide"),
    ("methanoate", "formate"),
    ("methanoic", "formic"),
    ("methanoyl", "formyl"),
    ("methanal", "formaldehyde"),
];
/// Simple prefixes that replace compound ones: (systematic, retained).
const PREFIXES: [(&str, &str); 3] = [("acetylamino", "acetamido"), ("formylamino", "formamido"), ("acetyloxy", "acetoxy")];
/// Multiplying prefixes for compound (bis) and simple (di) prefixes.
const MULTS: [(&str, &str); 3] = [("bis", "di"), ("tris", "tri"), ("tetrakis", "tetra")];

/// The name in the retained-name style: "ethyl ethanoate" → "ethyl acetate".
pub fn retained(name: &str) -> String {
    let mut s = name.to_string();
    for (sys, short) in PREFIXES {
        s = s.replace(sys, short);
        // A simple prefix needs no parentheses: "2-(acetamido)" → "2-acetamido",
        // "bis(acetamido)" → "diacetamido".
        for (bis, di) in MULTS {
            s = s.replace(&format!("{bis}({short})"), &format!("{di}{short}"));
        }
        s = s.replace(&format!("({short})"), short);
    }
    let s = rewrite(&s, &ACETIC, |before| {
        // "methanoic" holds "ethanoic"; "cyclopropanedioic" is no malonic acid.
        !before.ends_with('m') && !before.ends_with("cyclo")
    });
    let s = rewrite(&s, &FORMIC, |before| {
        // Only an unsubstituted carbon: the word may carry N-locant
        // substituents ("N,N-dimethyl") but nothing else.
        let word = before.rsplit(' ').next().unwrap_or("");
        word.is_empty() || word.starts_with("N-") || word.starts_with("N,") || word.starts_with("N'")
    });
    // The two acids of a mixed anhydride stay in alphabetical order:
    // "benzoic ethanoic anhydride" → "acetic benzoic anhydride".
    let words: Vec<&str> = s.split(' ').collect();
    if let [a, b, "anhydride"] = words[..] {
        let key = |w: &str| w.chars().filter(char::is_ascii_alphabetic).collect::<String>().to_lowercase();
        if key(b) < key(a) {
            return format!("{b} {a} anhydride");
        }
    }
    s
}

/// Replaces each table entry that ends a parent word (the next character is
/// not a letter) where `ok(text before it)` allows.
fn rewrite(s: &str, table: &[(&str, &str)], ok: impl Fn(&str) -> bool) -> String {
    let mut out = String::with_capacity(s.len());
    let mut i = 0;
    'scan: while i < s.len() {
        let rest = &s[i..];
        for (sys, short) in table {
            if let Some(after) = rest.strip_prefix(sys) {
                if !after.starts_with(|c: char| c.is_ascii_alphabetic()) && ok(&s[..i]) {
                    out += short;
                    i += sys.len();
                    continue 'scan;
                }
            }
        }
        let c = rest.chars().next().unwrap_or(' ');
        out.push(c);
        i += c.len_utf8();
    }
    out
}

/// Retained word endings read back to the systematic parent (lower case),
/// replaced at the end of a word by `crate::iupac::parse`.
pub const WORD_ENDS: [(&str, &str); 16] = [
    ("formamide", "methanamide"),
    ("formaldehyde", "methanal"),
    ("formyl", "methanoyl"),
    ("acetyl", "ethanoyl"),
    ("oxalic", "ethanedioic"),
    ("oxalate", "ethanedioate"),
    ("oxalyl", "ethanedioyl"),
    ("malonic", "propanedioic"),
    ("malonate", "propanedioate"),
    ("malonyl", "propanedioyl"),
    ("succinic", "butanedioic"),
    ("succinate", "butanedioate"),
    ("succinyl", "butanedioyl"),
    ("acetic anhydride", "ethanoic anhydride"),
    ("formic anhydride", "methanoic anhydride"),
    ("acetaldehyde", "ethanal"),
];
/// Simple retained prefixes back to the systematic compound prefixes the
/// parser reads (lower case): "2-acetamidoacetic" → "2-(acetylamino)acetic".
pub fn systematic_prefixes(s: &str) -> String {
    let mut s = s.to_string();
    for (sys, short) in PREFIXES {
        if sys == "acetyloxy" {
            s = s.replace(short, sys);
            continue;
        }
        for (bis, di) in MULTS {
            s = s.replace(&format!("{di}{short}"), &format!("{bis}({sys})"));
        }
        // Not inside "bis(acetylamino)" written just above.
        let mut out = String::new();
        let mut rest = s.as_str();
        while let Some(k) = rest.find(short) {
            out += &rest[..k];
            out += &format!("({sys})");
            rest = &rest[k + short.len()..];
        }
        out += rest;
        s = out;
    }
    s
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::model::Doc;

    /// (SMILES, name in the retained style).
    const TABLE: [(&str, &str); 44] = [
        ("CC(=O)O", "acetic acid"),
        ("OC=O", "formic acid"),
        ("CC(=O)[O-].[Na+]", "sodium acetate"),
        ("CC(=O)[O-].[K+]", "potassium acetate"),
        ("CC(=O)[O-].[NH4+]", "ammonium acetate"),
        ("O=C[O-].[Na+]", "sodium formate"),
        ("CC(=O)[O-]", "acetate"),
        ("CC(=O)Cl", "acetyl chloride"),
        ("CC(=O)Br", "acetyl bromide"),
        ("ClCC(=O)Cl", "2-chloroacetyl chloride"),
        ("CC(=O)OC(C)=O", "acetic anhydride"),
        ("CCOC(C)=O", "ethyl acetate"),
        ("CC(=O)OC", "methyl acetate"),
        ("CC(=O)OCc1ccccc1", "benzyl acetate"),
        ("CC(=O)OC=C", "ethenyl acetate"),
        ("COC=O", "methyl formate"),
        ("C(=O)OCC", "ethyl formate"),
        ("CC(N)=O", "acetamide"),
        ("CC(=O)NC", "N-methylacetamide"),
        ("CN(C)C(C)=O", "N,N-dimethylacetamide"),
        ("CC(=O)N(C)c1ccccc1", "N-methyl-N-phenylacetamide"),
        ("CC(=O)Nc1ccc(O)cc1", "N-(4-hydroxyphenyl)acetamide"),
        ("NC=O", "formamide"),
        ("CNC=O", "N-methylformamide"),
        ("CN(C)C=O", "N,N-dimethylformamide"),
        ("O=CNc1ccccc1", "N-phenylformamide"),
        ("CC#N", "acetonitrile"),
        ("N#CCc1ccccc1", "2-phenylacetonitrile"),
        ("NCC#N", "2-aminoacetonitrile"),
        ("CC=O", "acetaldehyde"),
        ("OCC=O", "2-hydroxyacetaldehyde"),
        ("C=O", "formaldehyde"),
        ("NCC(=O)O", "2-aminoacetic acid"),
        ("NCC(=O)O.Cl", "2-aminoacetic acid hydrochloride"),
        ("OC(=O)CCl", "2-chloroacetic acid"),
        ("OC(=O)C(F)(F)F", "2,2,2-trifluoroacetic acid"),
        ("OC(=O)Cc1ccccc1", "2-phenylacetic acid"),
        ("O=CC(=O)O", "2-oxoacetic acid"),
        ("O=C(O)C(=O)c1ccccc1", "2-oxo-2-phenylacetic acid"),
        ("CC(=O)Oc1ccccc1C(=O)O", "2-acetoxybenzoic acid"),
        ("CC(=O)NCC(=O)O", "2-acetamidoacetic acid"),
        ("OC(=O)C(=O)O", "oxalic acid"),
        ("CCOC(=O)CC(=O)OCC", "diethyl malonate"),
        ("COC(=O)CCC(=O)OC", "dimethyl succinate"),
    ];
    /// Names that keep their systematic form in the retained style.
    const UNCHANGED: [(&str, &str); 9] = [
        ("CC(=O)c1ccccc1", "1-phenylethan-1-one"),
        // Amides on a ring nitrogen are ketones with the ring as a
        // substituent (the ring used to be dropped from the name).
        ("CC(=O)N1CCCCC1", "1-(piperidin-1-yl)ethan-1-one"),
        ("O=C(c1ccccc1)N1CCCC1", "phenyl(pyrrolidin-1-yl)methanone"),
        ("CC(=O)N1CCCC1=O", "1-acetylpyrrolidin-2-one"),
        ("CC(C)=O", "propan-2-one"),
        ("OC(=O)c1ccccc1", "benzoic acid"),
        ("CCC(=O)O", "propanoic acid"),
        ("N#CC(=O)O", "cyanomethanoic acid"),
        ("CC(=O)c1ccc(C(=O)O)cc1", "4-acetylbenzoic acid"),
    ];
    fn shown(d: &Doc, systematic: bool) -> String {
        let p = crate::prefs::Prefs {
            systematic_names: systematic,
            ..Default::default()
        };
        crate::prefs::with_test(p, || crate::iupac::name_or_reason(d).map(|n| crate::prefs::style_name(&n)))
            .unwrap_or_else(|e| panic!("{e}"))
    }

    #[test]
    fn reference_table_uses_retained_names_and_reads_back() {
        for (smi, want) in TABLE.iter().chain(&UNCHANGED) {
            let d = Doc::from_smiles(smi).unwrap();
            let got = shown(&d, false);
            assert_eq!(&got, want, "{smi}");
            // The name reads back to the same structure.
            let back = crate::iupac::parse_doc(&got).unwrap_or_else(|| panic!("{got} does not parse"));
            assert!(crate::iupac::parse(&got).is_some(), "{got}");
            assert_eq!(crate::iupac::name_or_reason(&back), crate::iupac::name_or_reason(&d), "{got}");
        }
    }

    #[test]
    fn fully_systematic_preference_keeps_the_old_names() {
        let d = Doc::from_smiles("CCOC(C)=O").unwrap();
        assert_eq!(shown(&d, true), "ethyl ethanoate");
        assert_eq!(shown(&d, false), "ethyl acetate");
        let d = Doc::from_smiles("NCC(=O)O.Cl").unwrap();
        assert_eq!(shown(&d, true), "2-aminoethanoic acid hydrochloride");
        // Every reference row: the systematic form is a different string
        // for the same structure, and both read back alike.
        for (smi, want) in TABLE {
            let d = Doc::from_smiles(smi).unwrap();
            let sys = shown(&d, true);
            assert_ne!(sys, want, "{smi}");
            let back = |n: &str| crate::iupac::parse_doc(n).map(|d| crate::iupac::name_or_reason(&d));
            assert_eq!(back(&sys), back(want), "{sys} / {want}");
            assert!(back(want).is_some(), "{want}");
        }
    }

    #[test]
    fn rewrite_only_touches_parent_words() {
        // Look-alike words stay.
        for s in [
            "methanamine",
            "ethanamine",
            "ethane",
            "ethanol",
            "2-methylpropanoic acid",
            "cyanomethanoic acid",
            "chloromethanoyl chloride",
            "cyclopropanedioic acid",
            "ethanimidamide",
            "1-phenylethan-1-one",
            "2-(methylamino)ethanol",
        ] {
            assert_eq!(retained(s), s);
        }
        assert_eq!(retained("2,3-bis(acetylamino)propanoic acid"), "2,3-diacetamidopropanoic acid");
        assert_eq!(retained("2-((acetylamino)methyl)phenol"), "2-(acetamidomethyl)phenol");
        assert_eq!(retained("2,3-diacetyloxypropyl ethanoate"), "2,3-diacetoxypropyl acetate");
        assert_eq!(retained("ethane-1,2-diyl diethanoate"), "ethane-1,2-diyl diacetate");
        assert_eq!(retained("ethanedioyl dichloride"), "oxalyl dichloride");
        assert_eq!(retained("benzoic ethanoic anhydride"), "acetic benzoic anhydride");
        assert_eq!(retained("benzoic propanoic anhydride"), "benzoic propanoic anhydride");
        assert_eq!(retained("(R)-2-aminopropanoic acid"), "(R)-2-aminopropanoic acid");
        assert_eq!(retained("rac-(R)-2-hydroxy-2-phenylethanoic acid"), "rac-(R)-2-hydroxy-2-phenylacetic acid");
        // Prefix inverse.
        assert_eq!(systematic_prefixes("2,3-diacetamidopropanoic acid"), "2,3-bis(acetylamino)propanoic acid");
        assert_eq!(systematic_prefixes("2-acetoxybenzoic acid"), "2-acetyloxybenzoic acid");
        assert_eq!(systematic_prefixes("n-(4-formamidophenyl)acetamide"), "n-(4-(formylamino)phenyl)acetamide");
    }

    #[test]
    fn retained_names_parse_like_the_systematic_ones() {
        for (retained_name, systematic) in [
            ("acetic acid", "ethanoic acid"),
            ("formaldehyde", "methanal"),
            ("formyl chloride", "methanoyl chloride"),
            ("acetyl bromide", "ethanoyl bromide"),
            ("oxalyl dichloride", "ethanedioyl dichloride"),
            ("diethyl 2-methylmalonate", "diethyl 2-methylpropanedioate"),
            ("2-methylsuccinic acid", "2-methylbutanedioic acid"),
            ("disodium oxalate", "disodium ethanedioate"),
            ("2-acetoxybenzoic acid", "2-acetyloxybenzoic acid"),
            ("2-acetamidoacetic acid", "2-(acetylamino)ethanoic acid"),
            ("acetic benzoic anhydride", "benzoic ethanoic anhydride"),
        ] {
            // Same structure: the read-back structures name alike.
            let back = |n: &str| {
                let smi = crate::iupac::parse(n).unwrap_or_else(|| panic!("{n} does not parse"));
                crate::iupac::name_or_reason(&Doc::from_smiles(&smi).unwrap())
            };
            assert_eq!(back(retained_name), back(systematic), "{retained_name}");
        }
    }
}
