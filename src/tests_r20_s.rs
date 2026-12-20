//! R20-S: stereo gaps.
//!
//! - (a) `monomer_manager::stereo_smiles` writes `@`/`@@` for every centre
//!   the InChI records, R/S or not (ring cis/trans, inositols,
//!   pseudo-asymmetric r/s, sulfoxides, CHD centres), so Copy As SMILES no
//!   longer refuses them and Copy As HELM and the inline SMILES of a node
//!   keep them.
//! - (b) The InChI writes the lone-pair centres (phosphines, sulfoxides,
//!   sulfinates, sulfonium, P=O and P=S centres, aziridine N) and the
//!   isotopic stereo layer (`/i…/t…/m…/s1`) as ChemScript's InChI does.
//! - (c) A ring-free amino-acid inline residue at a chain end (a PEG-like
//!   spacer) copies as HELM.
use crate::{commands::Cmd, editor::Editor, model::Doc};

pub(crate) struct Rng(pub u64);
impl Rng {
    pub fn next(&mut self) -> u64 {
        self.0 ^= self.0 << 13;
        self.0 ^= self.0 >> 7;
        self.0 ^= self.0 << 17;
        self.0
    }
    pub fn below(&mut self, n: usize) -> usize {
        if n == 0 {
            0
        } else {
            (self.next() % n as u64) as usize
        }
    }
    pub fn pick<'a>(&mut self, v: &[&'a str]) -> &'a str {
        v[self.below(v.len())]
    }
}

/// A random ring with random substituents, some centres marked `@`/`@@`
/// (cis/trans pairs on 3- to 7-membered rings, geminal centres, a
/// hetero ring atom now and then).
pub(crate) fn random_ring(r: &mut Rng) -> String {
    ring_with(r, false)
}

/// [`random_ring`]; with `attached` its first atom keeps a free bond (for
/// a side chain `C<ring>`), carrying a mark but no substituent.
pub(crate) fn ring_with(r: &mut Rng, attached: bool) -> String {
    let n = 3 + r.below(5);
    let subs = ["C", "O", "N", "F", "Cl", "CC", "OC", "C(=O)O", "c1ccccc1", "C(C)C", "[2H]", "C#N"];
    let mut s = String::new();
    let hetero = if n > 4 && r.below(4) == 0 { Some(r.below(n)).filter(|&h| !(attached && h == 0)) } else { None };
    for i in 0..n {
        let sub = (r.below(3) == 0 || i == 0 || i == n / 2) && hetero != Some(i) && !(attached && i == 0);
        let gem = sub && r.below(6) == 0;
        let mark = r.pick(&["@", "@@", "@", "@@", ""]);
        if hetero == Some(i) {
            s += r.pick(&["O", "N(C)", "S"]);
        } else if attached && i == 0 && !mark.is_empty() {
            s += &format!("[C{mark}H]");
        } else if sub && !mark.is_empty() {
            s += &format!("[C{mark}{}]", if gem { "" } else { "H" });
        } else {
            s += "C";
        }
        if i == 0 {
            s += "2";
        }
        if sub && hetero != Some(i) {
            let x = r.pick(&subs);
            s += &format!("({x})");
            if gem {
                let mut y = r.pick(&subs);
                while y == x {
                    y = r.pick(&subs)
                }
                s += &format!("({y})");
            }
        }
        if i == n - 1 {
            s += "2";
        }
    }
    s
}

/// A random acyclic polyol, polyamine or hetero-centre chain with random
/// marks (pseudo-asymmetric middle centres, meso forms, sulfoxides,
/// phosphorus centres, CHD centres).
pub(crate) fn random_chain(r: &mut Rng) -> String {
    match r.below(4) {
        0 => {
            let ends = r.pick(&["CO", "C(O)=O", "C"]);
            let k = 2 + r.below(3);
            let mut s = format!("O{ends}");
            s = s.replace("OC(O)=O", "OC(=O)").replace("OCO", "OCC").replace("OC", "C");
            for _ in 0..k {
                let m = r.pick(&["@", "@@", ""]);
                let x = r.pick(&["O", "O", "N", "C"]);
                s += &if m.is_empty() { format!("C({x})") } else { format!("[C{m}H]({x})") };
            }
            s + ends
        }
        1 => {
            let a = r.pick(&["C", "CC", "c1ccccc1", "CCC", "C(C)C"]);
            let b = r.pick(&["C", "CC", "c1ccccc1", "OC", "N(C)C"]);
            let m = r.pick(&["@", "@@"]);
            match r.below(4) {
                0 => format!("{a}[S{m}](=O){b}"),
                1 => format!("{a}[P{m}](=O)(OC){b}"),
                2 => format!("{a}[P{m}]({b})c1ccccc1"),
                _ => format!("{a}[S{m}+]({b})C"),
            }
        }
        2 => {
            let a = r.pick(&["C", "CC", "c1ccccc1", "CO"]);
            let m = r.pick(&["@", "@@"]);
            format!("[2H][C{m}H]({a}){}", r.pick(&["O", "N", "C(=O)O", "Cl"]))
        }
        _ => {
            // Two centres, one only made stereogenic by the other side.
            let m1 = r.pick(&["@", "@@"]);
            let m2 = r.pick(&["@", "@@"]);
            format!("C[C{m1}H](O)[C{m2}H](O){}", r.pick(&["C", "[13CH3]", "CC", "C([2H])([2H])[2H]"]))
        }
    }
}

/// Copy As SMILES of a drawing read from `smi` and the InChI of that SMILES
/// read back, against the drawing's InChI. None when `smi` is not drawn
/// with a wedge.
fn smiles_round_trip(smi: &str) -> Option<Result<(), String>> {
    let d = Doc::from_smiles(smi).ok()?;
    if !d.bonds.iter().any(|b| matches!(b.2, 4 | 5 | 15 | 16)) {
        return None;
    }
    let want = crate::inchi::inchi(&d).ok()?;
    Some(match d.smiles() {
        Ok(out) => {
            let got = Doc::from_smiles(&out).map_err(|e| e.to_string()).and_then(|b| crate::inchi::inchi(&b));
            if got.as_deref() == Ok(want.as_str()) {
                Ok(())
            } else {
                Err(format!("{smi}: {out} -> {got:?} vs {want}"))
            }
        }
        Err(e) => Err(format!("{smi}: refused: {e}")),
    })
}

/// (a) Centres with no R/S are written and read back: ring cis/trans,
/// inositols, pseudo-asymmetric centres, lone-pair and CHD centres. Each
/// SMILES carries a mark for every defined centre the InChI lists.
#[test]
fn centres_without_cip_are_written() {
    let cases = [
        ("C[C@@H]1CC[C@H](C)CC1", 2),
        ("C[C@H]1CC[C@H](C)CC1", 2),
        ("O[C@H]1[C@H](O)[C@@H](O)[C@H](O)[C@@H](O)[C@@H]1O", 6),
        ("O[C@H]1[C@@H](O)[C@H](O)[C@@H](O)[C@H](O)[C@@H]1O", 6),
        ("CC(C)(C)[C@H]1CC[C@@H](O)CC1", 2),
        ("C[C@H]1C[C@@H](C)C1", 2),
        ("O[C@@H]1CC[C@H](N)CC1", 2),
        ("OC(=O)[C@H](O)[C@@H](O)[C@H](O)C(O)=O", 3),
        ("OC[C@@H](O)[C@H](O)[C@@H](O)CO", 3),
        ("C[C@H](O)[C@@H](C)[C@H](C)O", 2),
        ("C[C@H](O)[C@@H](C)[C@@H](C)O", 3),
        ("C[S@@](=O)c1ccccc1", 1),
        ("CC[P@](C)(=O)OC", 1),
        ("C[P@@](CC)c1ccccc1", 1),
        ("[2H][C@@H](C)O", 1),
        ("C[C@H]1CC[C@@H]([2H])CC1", 2),
        ("N[C@@H](C[C@H]1CC[C@@H](O)CC1)C(=O)O", 3),
    ];
    for (smi, marks) in cases {
        let d = Doc::from_smiles(smi).unwrap();
        let want = crate::inchi::inchi(&d).unwrap();
        assert!(!want.contains('?'), "{smi}: {want}");
        let out = d.smiles().unwrap_or_else(|e| panic!("{smi}: {e}"));
        assert_eq!(out.matches('@').count() - out.matches("@@").count(), marks, "{smi}: {out}");
        let back = crate::inchi::inchi(&Doc::from_smiles(&out).unwrap()).unwrap();
        assert_eq!(back, want, "{smi}: {out}");
        assert_eq!(crate::inchi::defined_centres(&d).len(), marks, "{smi}");
    }
}

/// (a) Copy As HELM and the inline SMILES of a residue keep ring cis/trans
/// (review-19: an inline 4-hydroxycyclohexylalanine read back with `?`).
#[test]
fn inline_ring_cis_trans_survives_helm() {
    for (side, other) in [("C[C@H]1CC[C@@H](O)CC1", "G"), ("C[C@@H]1CC[C@@H](O)CC1", "F"), ("[C@H]1C[C@@H](C)C1", "A")] {
        let s = format!("[*:1]N[C@@H]({side})C([*:2])=O");
        for h in [format!("PEPTIDE1{{A.[{s}].{other}}}$$$$V2.0"), format!("PEPTIDE1{{[{s}].{other}}}$$$$V2.0")] {
            crate::monomer_libs::reset_test_state();
            let (d, _) = crate::residue_lib::paste(&h, &Doc::default()).unwrap();
            let want = crate::inchi::inchi(&crate::labels::expanded(&d)).unwrap();
            assert!(!want.contains('?'), "{h}: {want}");
            let copied = crate::biopolymer::helm_text(&d).unwrap_or_else(|e| panic!("{h}: {e}"));
            let built = crate::helm_build::structure(&copied, crate::monomers::global()).unwrap();
            assert_eq!(crate::inchi::inchi(&built).unwrap(), want, "{h}: {copied}");
            // Copy As SMILES of the same drawing no longer refuses.
            let e = Editor { doc: d.clone(), ..Default::default() };
            let smi = e.copy_as_text(Cmd::CopySmiles).unwrap_or_else(|e| panic!("{h}: {e}"));
            assert_eq!(crate::inchi::inchi(&Doc::from_smiles(&smi).unwrap()).unwrap(), want, "{h}: {smi}");
        }
    }
    crate::monomer_libs::reset_test_state();
}

/// The rounds of an R20-S fuzz test: `FUZZ_R20S` when set, else `default`.
pub(crate) fn fuzz_rounds(default: usize) -> usize {
    std::env::var("FUZZ_R20S").ok().and_then(|v| v.parse().ok()).unwrap_or(default)
}

/// (a) Fuzz: 2000 (`FUZZ_R20S`) random ring-substituted molecules and
/// acyclic stereo chains: Copy As SMILES never refuses and reads back as the drawing's
/// InChI (stereo layers included).
#[test]
fn random_stereo_smiles_read_back() {
    let mut r = Rng(0x2020_5eed_0001);
    let (mut tried, mut problems) = (0, vec![]);
    let rounds = fuzz_rounds(2000);
    while tried < rounds {
        let s = if r.below(3) == 0 { random_chain(&mut r) } else { random_ring(&mut r) };
        let Some(res) = smiles_round_trip(&s) else { continue };
        tried += 1;
        if let Err(e) = res {
            problems.push(e)
        }
    }
    assert!(problems.is_empty(), "{} of {tried}:\n{}", problems.len(), problems.iter().take(20).cloned().collect::<Vec<_>>().join("\n"));
}

/// (a) Fuzz: 1000 (`FUZZ_R20S`) random residues with stereo ring side chains, inline
/// in a chain: Copy As HELM builds the drawing's InChI.
#[test]
fn random_inline_residues_keep_stereo() {
    let mut r = Rng(0x2020_5eed_0002);
    let (mut tried, mut problems) = (0, vec![]);
    let rounds = fuzz_rounds(1000);
    while tried < rounds {
        let side = ring_with(&mut r, true).replace("[2H]", "F");
        let m = r.pick(&["@", "@@"]);
        let s = format!("[*:1]N[C{m}H](C{side})C([*:2])=O");
        let h = match r.below(3) {
            0 => format!("PEPTIDE1{{A.[{s}].G}}$$$$V2.0"),
            1 => format!("PEPTIDE1{{[{s}].F}}$$$$V2.0"),
            _ => format!("PEPTIDE1{{L.[{s}]}}$$$$V2.0"),
        };
        crate::monomer_libs::reset_test_state();
        let Ok((d, _)) = crate::residue_lib::paste(&h, &Doc::default()) else { continue };
        let Ok(want) = crate::inchi::inchi(&crate::labels::expanded(&d)) else { continue };
        tried += 1;
        match crate::biopolymer::helm_text(&d) {
            Ok(copied) => match crate::helm_build::structure(&copied, crate::monomers::global()) {
                Ok(b) => {
                    let got = crate::inchi::inchi(&b).unwrap_or_default();
                    if got != want {
                        problems.push(format!("{h}: {copied}: {got} vs {want}"))
                    }
                }
                Err(e) => problems.push(format!("{h}: {copied}: {e}")),
            },
            Err(e) => problems.push(format!("{h}: {e}")),
        }
    }
    crate::monomer_libs::reset_test_state();
    assert!(problems.is_empty(), "{} of {tried}:\n{}", problems.len(), problems.iter().take(20).cloned().collect::<Vec<_>>().join("\n"));
}

/// (b) InChI of heteroatom and isotopic stereo, each equal to ChemScript's
/// InChI of the same SMILES (checked with ChemScript 23 when written; with
/// `R20S_INCHI=<dir>` the cases are written there as `want.tsv` for a
/// rerun of that check).
#[test]
fn heteroatom_and_isotopic_stereo_inchi() {
    let cases = [
        ("C[S@@](=O)CC", "InChI=1S/C3H8OS/c1-3-5(2)4/h3H2,1-2H3/t5-/m1/s1"),
        ("C[S@@+]([O-])CC", "InChI=1S/C3H8OS/c1-3-5(2)4/h3H2,1-2H3/t5-/m1/s1"),
        ("CO[S@@](=O)CC", "InChI=1S/C3H8O2S/c1-3-6(4)5-2/h3H2,1-2H3/t6-/m1/s1"),
        ("CN[S@@](=O)CC", "InChI=1S/C3H9NOS/c1-3-6(5)4-2/h4H,3H2,1-2H3/t6-/m0/s1"),
        ("C[S@@](=O)(=N)CC", "InChI=1S/C3H9NOS/c1-3-6(2,4)5/h4H,3H2,1-2H3/t6-/m0/s1"),
        ("C[S@@+](CC)CCC", "InChI=1S/C6H15S/c1-4-6-7(3)5-2/h4-6H2,1-3H3/q+1/t7-/m0/s1"),
        ("C[Se@@](=O)CC", "InChI=1S/C3H8OSe/c1-3-5(2)4/h3H2,1-2H3/t5-/m1/s1"),
        ("C[P@@](CC)CCC", "InChI=1S/C6H15P/c1-4-6-7(3)5-2/h4-6H2,1-3H3/t7-/m0/s1"),
        ("C[P@@](=O)(CC)CCC", "InChI=1S/C6H15OP/c1-4-6-8(3,7)5-2/h4-6H2,1-3H3/t8-/m1/s1"),
        ("C[P@@](=O)(OC)CC", "InChI=1S/C4H11O2P/c1-4-7(3,5)6-2/h4H2,1-3H3/t7-/m1/s1"),
        ("CO[P@@](=O)(OCC)C", "InChI=1S/C4H11O3P/c1-4-7-8(3,5)6-2/h4H2,1-3H3/t8-/m1/s1"),
        ("C[P@@](=O)(O)CC", "InChI=1S/C3H9O2P/c1-3-6(2,4)5/h3H2,1-2H3,(H,4,5)"),
        ("C[P@@](=O)([O-])CC", "InChI=1S/C3H9O2P/c1-3-6(2,4)5/h3H2,1-2H3,(H,4,5)/p-1"),
        ("C[P@@](=S)(OC)CC", "InChI=1S/C4H11OPS/c1-4-6(3,7)5-2/h4H2,1-3H3/t6-/m0/s1"),
        ("C[As@@](CC)CCC", "InChI=1S/C6H15As/c1-4-6-7(3)5-2/h4-6H2,1-3H3/t7-/m0/s1"),
        ("C[N@@](CC)CCC", "InChI=1S/C6H15N/c1-4-6-7(3)5-2/h4-6H2,1-3H3"),
        ("C[N@@+]([O-])(CC)CCC", "InChI=1S/C6H15NO/c1-4-6-7(3,8)5-2/h4-6H2,1-3H3/t7-/m1/s1"),
        ("C[N@@]1CC1C", "InChI=1S/C4H9N/c1-4-3-5(4)2/h4H,3H2,1-2H3/t4?,5-/m1/s1"),
        ("C[P@@+](CC)(CCC)c1ccccc1", "InChI=1S/C12H20P/c1-4-11-13(3,5-2)12-9-7-6-8-10-12/h6-10H,4-5,11H2,1-3H3/q+1/t13-/m1/s1"),
        ("[2H][C@@H](C)O", "InChI=1S/C2H6O/c1-2-3/h3H,2H2,1H3/i2D/t2-/m0/s1"),
        ("[2H][C@H](C)O", "InChI=1S/C2H6O/c1-2-3/h3H,2H2,1H3/i2D/t2-/m1/s1"),
        ("[3H][C@@H](C)O", "InChI=1S/C2H6O/c1-2-3/h3H,2H2,1H3/i2T/t2-/m0/s1"),
        ("[2H][C@]([3H])(C)O", "InChI=1S/C2H6O/c1-2-3/h3H,2H2,1H3/i2TD/t2-/m0/s1"),
        ("[2H][C@@]([3H])(C)O", "InChI=1S/C2H6O/c1-2-3/h3H,2H2,1H3/i2TD/t2-/m1/s1"),
        ("[2H][C@@H](C)[C@@H](O)C", "InChI=1S/C4H10O/c1-3-4(2)5/h4-5H,3H2,1-2H3/t4-/m0/s1/i3D/t3-,4-"),
        ("[2H][C@H](C)[C@@H](O)C", "InChI=1S/C4H10O/c1-3-4(2)5/h4-5H,3H2,1-2H3/t4-/m0/s1/i3D/t3-,4+/m1"),
        ("[2H][C@@H](C)[C@H](O)C", "InChI=1S/C4H10O/c1-3-4(2)5/h4-5H,3H2,1-2H3/t4-/m1/s1/i3D/t3-,4+/m0"),
        ("N[C@@H]([13CH3])C(=O)O", "InChI=1S/C3H7NO2/c1-2(4)3(5)6/h2H,4H2,1H3,(H,5,6)/t2-/m0/s1/i1+1"),
        ("C[C@@H](O)[C@@H](O)[13CH3]", "InChI=1S/C4H10O2/c1-3(5)4(2)6/h3-6H,1-2H3/t3-,4+/i1+1/m0/s1"),
        ("C[C@H]1CC[C@@H](C([2H])([2H])[2H])CC1", "InChI=1S/C8H16/c1-7-3-5-8(2)6-4-7/h7-8H,3-6H2,1-2H3/t7-,8+/i1D3"),
        ("[2H]C[C@@H](C)O", "InChI=1S/C3H8O/c1-3(2)4/h3-4H,1-2H3/i1D/t3-/m0/s1"),
        ("[2H][C@@H](O)[C@H](O)C", "InChI=1S/C3H8O2/c1-3(5)2-4/h3-5H,2H2,1H3/t3-/m1/s1/i2D/t2-,3-"),
        ("C[C@H]1CC[C@@H]([2H])CC1", "InChI=1S/C7H14/c1-7-5-3-2-4-6-7/h7H,2-6H2,1H3/i2D/t2-,7+"),
        ("[2H]/C=C/C", "InChI=1S/C3H6/c1-3-2/h3H,1H2,2H3/i1D/b3-1+"),
        ("C/C=C/[13CH3]", "InChI=1S/C4H8/c1-3-4-2/h3-4H,1-2H3/b4-3+/i1+1"),
        ("[2H][C@@H](C)O.C[C@H](O)CC", "InChI=1S/C4H10O.C2H6O/c1-3-4(2)5;1-2-3/h4-5H,3H2,1-2H3;3H,2H2,1H3/t4-;/m0./s1/i;2D/t;2-/m.0/s1"),
        ("[2H][C@@H](C)O.[2H][C@H](C)O", "InChI=1S/2C2H6O/c2*1-2-3/h2*3H,2H2,1H3/i2*2D/t2*2-/m10/s1"),
        ("C[C@H](O)CC.C[C@@H](O)CC", "InChI=1S/2C4H10O/c2*1-3-4(2)5/h2*4-5H,3H2,1-2H3/t2*4-/m10/s1"),
        ("C[S@](=O)c1ccc(cc1)[S@@](=O)C", "InChI=1S/C8H10O2S2/c1-11(9)7-3-5-8(6-4-7)12(2)10/h3-6H,1-2H3/t11-,12-/m0/s1"),
        ("C[C@H]1CC[S@](=O)C1", "InChI=1S/C5H10OS/c1-5-2-3-7(6)4-5/h5H,2-4H2,1H3/t5-,7-/m0/s1"),
    ];
    let dir = std::env::var("R20S_INCHI").ok();
    let mut tsv = String::new();
    let mut problems = vec![];
    for (smi, want) in cases {
        let d = Doc::from_smiles(smi).unwrap_or_else(|e| panic!("{smi}: {e}"));
        let got = crate::inchi::inchi(&d).unwrap_or_else(|e| panic!("{smi}: {e}"));
        if got != want {
            problems.push(format!("{smi}\n  got  {got}\n  want {want}"))
        }
        // No "not validated" note for these.
        let (_, notes) = crate::inchi::inchi_checked(&d).unwrap();
        assert!(notes.is_empty(), "{smi}: {notes:?}");
        tsv += &format!("{smi}\t{want}\n");
    }
    if let Some(dir) = dir {
        std::fs::write(format!("{dir}/want.tsv"), tsv).unwrap();
    }
    assert!(problems.is_empty(), "{}", problems.join("\n"));
}

/// (b) A sulfonium or phosphonium centre is full at three or four bonds:
/// no hydrogen, no radical, so its molfile keeps the centre.
#[test]
fn onium_centres_take_no_hydrogen() {
    for smi in ["C[S+](C)CC", "C[P+](C)(C)CC", "C[S@@+](CC)CCC"] {
        let d = Doc::from_smiles(smi).unwrap();
        let v = d.valences();
        for (i, a) in d.atoms.iter().enumerate() {
            assert!(a.radical.absent(), "{smi}: radical on {}", a.e);
            assert!(d.hydrogens(i, v[i]) >= 0);
            if a.q == 1 {
                assert_eq!(d.hydrogens(i, v[i]), 0, "{smi}");
            }
        }
        let back = Doc::parse(&d.to_mol().unwrap(), "mol").unwrap();
        assert_eq!(crate::inchi::inchi(&back).unwrap(), crate::inchi::inchi(&d).unwrap(), "{smi}");
    }
}

/// (c) A ring-free amino-acid inline residue at a chain end copies as HELM
/// with the same molecule (review-19: "Not a biopolymer"); acyl caps and
/// N-alkyl amides stay what they are.
#[test]
fn peg_like_end_residues_copy_as_helm() {
    let peg = "[*:1]NCCOCCOCC([*:2])=O";
    let ahx = "[*:1]NCCCCCC([*:2])=O";
    let mut copied = 0;
    for s in [peg, ahx] {
        for h in [
            format!("PEPTIDE1{{[{s}].F}}$$$$V2.0"),
            format!("PEPTIDE1{{F.[{s}]}}$$$$V2.0"),
            format!("PEPTIDE1{{[{s}].F.[{s}]}}$$$$V2.0"),
            format!("PEPTIDE1{{[{s}].A.G.[{s}]}}$$$$V2.0"),
        ] {
            crate::monomer_libs::reset_test_state();
            let (d, _) = crate::residue_lib::paste(&h, &Doc::default()).unwrap();
            let want = crate::inchi::inchi(&crate::labels::expanded(&d)).unwrap();
            let got = crate::biopolymer::helm_text(&d).unwrap_or_else(|e| panic!("{h}: {e}"));
            let b = crate::helm_build::structure(&got, crate::monomers::global()).unwrap();
            assert_eq!(crate::inchi::inchi(&b).unwrap(), want, "{h}: {got}");
            copied += 1;
        }
    }
    // Drawn as atoms: amine at the N end, acid at the C end.
    for smi in [
        "NCCOCCOCC(=O)N[C@@H](Cc1ccccc1)C(=O)O",
        "N[C@@H](Cc1ccccc1)C(=O)NCCOCCOCC(=O)O",
        "NCCCCCC(=O)N[C@@H](C)C(=O)NCC(=O)O",
        "NCCOCCOCC(=O)N[C@@H](C)C(=O)N[C@@H](C)C(=O)NCCOCCOCC(O)=O",
    ] {
        crate::monomer_libs::reset_test_state();
        let d = Doc::from_smiles(smi).unwrap();
        let want = crate::inchi::inchi(&d).unwrap();
        let got = crate::biopolymer::helm_text(&d).unwrap_or_else(|e| panic!("{smi}: {e}"));
        assert!(got.contains("[*:1]") || got.contains("[*:2]"), "{smi}: {got}");
        let b = crate::helm_build::structure(&got, crate::monomers::global()).unwrap();
        assert_eq!(crate::inchi::inchi(&b).unwrap(), want, "{smi}: {got}");
        copied += 1;
    }
    assert_eq!(copied, 12);
    // Caps and amides are not read as residues.
    for smi in ["CCOCCOCC(=O)N[C@@H](Cc1ccccc1)C(=O)O", "N[C@@H](Cc1ccccc1)C(=O)NCCOCCOC", "N[C@@H](C)C(=O)NC1CCC(CC1)C(=O)O"] {
        crate::monomer_libs::reset_test_state();
        let d = Doc::from_smiles(smi).unwrap();
        if let Ok(h) = crate::biopolymer::helm_text(&d) {
            assert!(!h.contains("OCCO") && !h.contains("C1CCC"), "{smi}: {h}");
        }
    }
    crate::monomer_libs::reset_test_state();
}

/// Prints `name<TAB>Bondpaper InChI` for each `name<TAB>SMILES` line of
/// the file named by `R20S_IN` (comparison with ChemScript); with
/// `R20S_MOL=<dir>` also writes each drawing's molfile there, and with
/// `R20S_OUT=<file>` each Copy As SMILES as `name<TAB>SMILES`.
#[test]
fn dump_inchis() {
    let Ok(path) = std::env::var("R20S_IN") else { return };
    let dir = std::env::var("R20S_MOL").ok();
    let mut smiles_out = String::new();
    for line in std::fs::read_to_string(path).unwrap().lines() {
        let Some((name, smi)) = line.split_once('\t') else { continue };
        let d = Doc::from_smiles(smi);
        if let (Some(dir), Ok(d)) = (&dir, &d) {
            if let Ok(m) = d.to_mol() {
                std::fs::write(format!("{dir}/{name}.mol"), m).unwrap();
            }
        }
        if let Ok(d) = &d {
            if let Ok(s) = d.smiles() {
                smiles_out += &format!("{name}\t{s}\n");
            }
        }
        let out = d.and_then(|d| crate::inchi::inchi(&d));
        println!("OUT\t{name}\t{}", out.unwrap_or_else(|e| format!("ERR {e}")));
    }
    if let Ok(f) = std::env::var("R20S_OUT") {
        std::fs::write(f, smiles_out).unwrap();
    }
}
