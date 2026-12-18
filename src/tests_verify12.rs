//! Verification after round 12: HELM end to end (build, edit, save as
//! CDXML and CDX, reopen, copy as HELM) and the files the lead opens in
//! ChemDraw.
use crate::biopoly;
use crate::commands::Cmd;
use crate::model::Doc;
use std::path::{Path, PathBuf};

fn cdxml_of(d: &Doc) -> String {
    String::from_utf8(crate::savefmt::encode(d, "cdxml", true, "").unwrap()).unwrap()
}
fn cdx_of(d: &Doc) -> Vec<u8> {
    crate::savefmt::encode(d, "cdx", true, "").unwrap()
}
/// The document saved as CDXML and as CDX, each opened again.
fn reopened(d: &Doc) -> (Doc, Doc) {
    (Doc::parse(&cdxml_of(d), "cdxml").unwrap(), Doc::from_cdx(&cdx_of(d)).unwrap())
}
fn formula(d: &Doc) -> String {
    d.analyze().formula()
}
fn pasted(helm: &str) -> Doc {
    let mut e = crate::editor::Editor::default();
    e.paste_text(Cmd::PasteHelm, helm).unwrap();
    e.doc
}
fn copied(d: &Doc) -> String {
    let e = crate::editor::Editor { doc: d.clone(), ..Default::default() };
    e.copy_as_text(Cmd::CopyHelm).unwrap()
}

const CYCLIC: &str = "PEPTIDE1{A.C.D.E.F.G}$PEPTIDE1,PEPTIDE1,1:R1-6:R2$$$V2.0";
const TWO_CHAINS: &str = "PEPTIDE1{C.Y.F.Q}|PEPTIDE2{G.C.N.K}$PEPTIDE1,PEPTIDE2,1:R3-2:R3$$$V2.0";

/// A cyclic peptide pasted as HELM, contracted to residues, edited
/// (one residue replaced), saved as CDXML and CDX and reopened: the
/// formula and the HELM follow the edit through both files.
#[test]
fn a_cyclic_peptide_from_helm_survives_editing_and_both_files() {
    let full = pasted(CYCLIC);
    assert_eq!(formula(&full), "C26H34N6O10S");
    assert_eq!(copied(&full), CYCLIC);
    let mut seq = full.clone();
    biopoly::contract(&mut seq, &[]).unwrap();
    let c = biopoly::chains(&seq)[0].clone();
    assert!(c.cyclic && c.len() == 6);
    assert_eq!(formula(&seq), "C26H34N6O10S");
    assert_eq!(copied(&seq), CYCLIC);
    // Ala → Ser adds one oxygen.
    biopoly::replace(&mut seq, c.residues[0], "Ser").unwrap();
    let want = "PEPTIDE1{S.C.D.E.F.G}$PEPTIDE1,PEPTIDE1,1:R1-6:R2$$$V2.0";
    assert_eq!(formula(&seq), "C26H34N6O11S");
    assert_eq!(copied(&seq), want);
    let (a, b) = reopened(&seq);
    for r in [&a, &b] {
        assert_eq!(formula(r), "C26H34N6O11S");
        assert_eq!(copied(r), want);
        let c = biopoly::chains(r);
        assert!(c.len() == 1 && c[0].cyclic && c[0].len() == 6);
    }
    // The full-atom form through both files too.
    let (a, b) = reopened(&full);
    for r in [&a, &b] {
        assert_eq!(formula(r), "C26H34N6O10S");
        assert_eq!(copied(r), CYCLIC);
    }
}

/// Two chains joined by a disulfide, pasted as HELM: formula and HELM
/// through both files, and after an edit of the full-atom drawing.
#[test]
fn a_two_chain_disulfide_from_helm_survives_editing_and_both_files() {
    let d = pasted(TWO_CHAINS);
    // CYFQ (C26H37N5O7S... as residues) + GCNK minus H2 for the bridge.
    let refs = |s: &str| {
        let seq: Vec<char> = s.chars().collect();
        crate::sequence::composition(&seq, crate::sequence::Kind::Peptide).unwrap().counts
    };
    let mut want = refs("CYFQ");
    for (e, n) in refs("GCNK") {
        *want.entry(e).or_default() += n
    }
    *want.get_mut("H").unwrap() -= 2;
    let got = d.analyze().counts;
    assert_eq!(got, want);
    assert_eq!(copied(&d), TWO_CHAINS);
    let (a, b) = reopened(&d);
    for r in [&a, &b] {
        assert_eq!(r.analyze().counts, want);
        assert_eq!(copied(r), TWO_CHAINS);
    }
    // The same molecule drawn as two residue chains and cross-linked.
    let mut two = two_residue_chains();
    assert_eq!(two.analyze().counts, want);
    assert_eq!(copied(&two), TWO_CHAINS);
    // Edit: Gln → Glu on chain 1 (one NH becomes O).
    let c = biopoly::chains(&two).into_iter().find(|c| two.atoms[c.residues[0]].e == "Cys").unwrap();
    biopoly::replace(&mut two, c.residues[3], "Glu").unwrap();
    let edited = "PEPTIDE1{C.Y.F.E}|PEPTIDE2{G.C.N.K}$PEPTIDE1,PEPTIDE2,1:R3-2:R3$$$V2.0";
    let f = formula(&two);
    assert_eq!(copied(&two), edited);
    let (a, b) = reopened(&two);
    for r in [&a, &b] {
        assert_eq!(formula(r), f);
        assert_eq!(copied(r), edited);
    }
}

fn two_residue_chains() -> Doc {
    let labels = |s: &str| -> Vec<String> { s.chars().map(|c| crate::sequence::three_letter(c).unwrap().to_string()).collect() };
    let mut d = biopoly::build(&labels("CYFQ"), eframe::egui::Vec2::ZERO, &Default::default()).unwrap();
    let other = biopoly::build(&labels("GCNK"), eframe::egui::vec2(0., 60.), &Default::default()).unwrap();
    let off = d.atoms.len();
    d.atoms.extend(other.atoms.iter().cloned());
    for b in &other.bonds {
        d.link(b.0 + off, b.1 + off, b.2)
    }
    biopoly::sync(&mut d);
    let cs = biopoly::chains(&d);
    assert_eq!(cs.len(), 2);
    let a = cs.iter().find(|c| d.atoms[c.residues[0]].e == "Cys").unwrap().residues[0];
    let b = cs.iter().find(|c| d.atoms[c.residues[0]].e == "Gly").unwrap().residues[1];
    biopoly::cross_link(&mut d, a, b).unwrap();
    d
}

fn stem_of(p: &Path) -> String {
    p.file_stem().unwrap().to_string_lossy().into_owned()
}

/// The files for the lead (OUT = folder): the samples (SAMPLES = folder
/// of ChemDraw CDXML) resaved as CDXML and as CDX, each CDX decoded back
/// to CDXML for the comparer, the ChemDraw-written CDX (CDX = folder)
/// read by Bondpaper (and as decoded, `fromcdx_raw`), and documents built
/// from HELM.
#[test]
#[ignore]
fn write_verify12_files() {
    let out = PathBuf::from(std::env::var("OUT").expect("OUT"));
    let dirs = ["resave", "resave_cdx", "resave_cdx_back", "fromcdx", "helm", "fromcdx_raw"].map(|s| out.join(s));
    for d in &dirs {
        std::fs::create_dir_all(d).unwrap();
    }
    if let Ok(samples) = std::env::var("SAMPLES") {
        for e in std::fs::read_dir(samples).unwrap().flatten() {
            let p = e.path();
            if p.extension().is_none_or(|x| x != "cdxml") {
                continue;
            }
            let d = Doc::parse(&std::fs::read_to_string(&p).unwrap(), "cdxml").unwrap();
            let s = stem_of(&p);
            std::fs::write(dirs[0].join(format!("{s}.cdxml")), cdxml_of(&d)).unwrap();
            let cdx = cdx_of(&d);
            std::fs::write(dirs[1].join(format!("{s}.cdx")), &cdx).unwrap();
            std::fs::write(dirs[2].join(format!("{s}.cdxml")), crate::cdx::to_cdxml(&cdx).unwrap()).unwrap();
        }
    }
    if let Ok(cdxs) = std::env::var("CDX") {
        for e in std::fs::read_dir(cdxs).unwrap().flatten() {
            let p = e.path();
            if p.extension().is_none_or(|x| x != "cdx") {
                continue;
            }
            let bytes = std::fs::read(&p).unwrap();
            let d = Doc::from_cdx(&bytes).unwrap();
            std::fs::write(dirs[3].join(format!("{}.cdxml", stem_of(&p))), cdxml_of(&d)).unwrap();
            std::fs::write(dirs[5].join(format!("{}.cdxml", stem_of(&p))), crate::cdx::to_cdxml(&bytes).unwrap()).unwrap();
        }
    }
    let mut docs: Vec<(&str, Doc)> = vec![];
    let ring = pasted(CYCLIC);
    docs.push(("cyclic_peptide_full_atom", ring.clone()));
    let mut seq = ring;
    biopoly::contract(&mut seq, &[]).unwrap();
    docs.push(("cyclic_peptide_residues", seq.clone()));
    let c = biopoly::chains(&seq)[0].clone();
    biopoly::replace(&mut seq, c.residues[0], "Ser").unwrap();
    docs.push(("cyclic_peptide_residues_edited", seq));
    docs.push(("two_chain_disulfide_full_atom", pasted(TWO_CHAINS)));
    let ins = "PEPTIDE1{G.I.V.E.Q.C.C.T.S.I.C.S.L.Y.Q.L.E.N.Y.C.N}|PEPTIDE2{F.V.N.Q.H.L.C.G.S.H.L.V.E.A.L.Y.L.V.C.G.E.R.G.F.F.Y.T.P.K.T}$PEPTIDE1,PEPTIDE1,6:R3-11:R3|PEPTIDE1,PEPTIDE2,7:R3-7:R3|PEPTIDE1,PEPTIDE2,20:R3-19:R3$$$V2.0";
    docs.push(("insulin_full_atom", pasted(ins)));
    let mut lin = pasted("PEPTIDE1{C.Y.F.Q.N.C.P.R.G}$PEPTIDE1,PEPTIDE1,1:R3-6:R3$$$V2.0");
    docs.push(("disulfide_loop_full_atom", lin.clone()));
    biopoly::contract(&mut lin, &[]).unwrap();
    docs.push(("disulfide_loop_residues", lin));
    let mut two = pasted(TWO_CHAINS);
    biopoly::contract(&mut two, &[]).unwrap();
    docs.push(("two_chain_disulfide_residues", two));
    docs.push(("two_chain_disulfide_residues_edited", {
        let mut t = two_residue_chains();
        let c = biopoly::chains(&t).into_iter().find(|c| t.atoms[c.residues[0]].e == "Cys").unwrap();
        biopoly::replace(&mut t, c.residues[3], "Glu").unwrap();
        t
    }));
    for (name, d) in docs {
        let helm = copied(&d);
        std::fs::write(dirs[4].join(format!("{name}.cdxml")), cdxml_of(&d)).unwrap();
        std::fs::write(dirs[4].join(format!("{name}.cdx")), cdx_of(&d)).unwrap();
        std::fs::write(dirs[4].join(format!("{name}.txt")), format!("{helm}\r\n{}\r\n", formula(&d))).unwrap();
        println!("{name}: {} {helm}", formula(&d));
    }
}

/// Contract Residues draws every connection of the structure again: a
/// disulfide inside one chain or between two chains, and a ring. A
/// connection it cannot draw is refused, never dropped (it used to drop
/// the disulfide, adding two hydrogens, and a lactam bridge, adding a
/// water).
#[test]
fn contract_residues_keeps_every_connection_or_refuses() {
    for helm in [
        "PEPTIDE1{C.Y.F.Q.N.C.P.R.G}$PEPTIDE1,PEPTIDE1,1:R3-6:R3$$$V2.0",
        TWO_CHAINS,
        CYCLIC,
        "PEPTIDE1{C.A.G.C.K}$PEPTIDE1,PEPTIDE1,1:R1-5:R2|PEPTIDE1,PEPTIDE1,1:R3-4:R3$$$V2.0",
        "PEPTIDE1{A.G}|PEPTIDE2{K.L}$$$$V2.0",
    ] {
        let full = pasted(helm);
        let mut seq = full.clone();
        biopoly::contract(&mut seq, &[]).unwrap_or_else(|e| panic!("{helm}: {e}"));
        assert_eq!(formula(&seq), formula(&full), "{helm}");
        assert_eq!(copied(&seq), helm);
        assert!((0..seq.atoms.len()).all(|i| biopoly::is_residue(&seq, i) || matches!(seq.atoms[i].e.as_str(), "H" | "OH")), "{helm}");
        let (a, b) = reopened(&seq);
        for r in [&a, &b] {
            assert_eq!(formula(r), formula(&full), "{helm}");
            assert_eq!(copied(r), helm);
        }
    }
    // A cross-link between chains is drawn as a bridge, like one inside a chain.
    let mut seq = pasted(TWO_CHAINS);
    biopoly::contract(&mut seq, &[]).unwrap();
    assert_eq!(biopoly::chains(&seq).len(), 2);
    assert_eq!((0..seq.bonds.len()).filter(|&k| biopoly::is_cross_link(&seq, k)).count(), 1);
    // A lactam bridge (K to E side chains) was refused in round 12, because
    // a cross-link could only join two thiols. R13-5 draws it, so it is
    // contracted like any other link now.
    let helm = "PEPTIDE1{K.A.A.E}$PEPTIDE1,PEPTIDE1,1:R3-4:R3$$$V2.0";
    let lactam = pasted(helm);
    let mut seq = lactam.clone();
    biopoly::contract(&mut seq, &[]).unwrap_or_else(|e| panic!("{e}"));
    assert_eq!(formula(&seq), formula(&lactam));
    assert_eq!(copied(&seq), helm);
    assert_eq!((0..seq.bonds.len()).filter(|&k| biopoly::is_cross_link(&seq, k)).count(), 1);
}
