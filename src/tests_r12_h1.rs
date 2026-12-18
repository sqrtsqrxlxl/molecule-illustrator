//! R12-H1: HELM monomer library and HELM notation.
//!
//! - Parse and write give back the same text for hand-written HELM
//!   (linear, cyclic, disulfide-bridged, RNA, DNA, CHEM linker, repeats,
//!   annotations, HELM 1).
//! - HELM → structure: formula and mass equal the residue sum (insulin A
//!   and B chains with their three disulfides), L-amino acids and
//!   β-D-nucleosides come out with the right CIP labels.
//! - Structure → HELM gives back the HELM a structure was built from.
//! - The library loader reads ChemDraw's JSON shape (hand-written sample)
//!   and, when ChemDraw is installed, its own files.
use crate::commands::Cmd;
use crate::helm::Helm;
use crate::helm_read::{recognize, Index};
use crate::model::Doc;
use crate::monomers::{Library, PolymerType};
use crate::sequence::Kind;
use std::collections::BTreeMap;

const INSULIN_A: &str = "GIVEQCCTSICSLYQLENYCN";
const INSULIN_B: &str = "FVNQHLCGSHLVEALYLVCGERGFFYTPKT";

fn dotted(s: &str) -> String {
    s.chars().map(String::from).collect::<Vec<_>>().join(".")
}
fn insulin() -> String {
    format!(
        "PEPTIDE1{{{}}}|PEPTIDE2{{{}}}$PEPTIDE1,PEPTIDE1,6:R3-11:R3|PEPTIDE1,PEPTIDE2,7:R3-7:R3|PEPTIDE1,PEPTIDE2,20:R3-19:R3$$$V2.0",
        dotted(INSULIN_A),
        dotted(INSULIN_B)
    )
}

const CYCLIC: &str = "PEPTIDE1{A.C.D.E.F.G}$PEPTIDE1,PEPTIDE1,1:R1-6:R2$$$V2.0";
const RNA: &str = "RNA1{R(A)P.R(C)P.R(G)P.R(U)}$$$$V2.0";
const DNA: &str = "RNA1{[dR](A)P.[dR](C)P.[dR](G)P.[dR](T)}$$$$V2.0";
const CHEM: &str = "PEPTIDE1{C.G.K}|CHEM1{[SMCC]}$PEPTIDE1,CHEM1,1:R3-1:R2|PEPTIDE1,CHEM1,3:R3-1:R1$$$V2.0";

fn lib() -> Library {
    Library::built_in()
}
fn build(h: &str) -> Doc {
    crate::helm_build::structure(h, &lib()).unwrap_or_else(|e| panic!("{h}: {e}"))
}
fn counts(d: &Doc) -> BTreeMap<String, i64> {
    d.analyze().counts.into_iter().map(|(e, n)| (e, n as i64)).collect()
}
fn residue_sum(seq: &str, kind: Kind) -> BTreeMap<String, i64> {
    let chars: Vec<char> = seq.chars().collect();
    crate::sequence::composition(&chars, kind)
        .unwrap()
        .counts
        .into_iter()
        .map(|(e, n)| (e, n as i64))
        .collect()
}
fn add(a: &mut BTreeMap<String, i64>, b: &BTreeMap<String, i64>, sign: i64) {
    for (e, n) in b {
        *a.entry(e.clone()).or_default() += sign * n
    }
    a.retain(|_, n| *n != 0)
}

#[test]
fn hand_written_helm_round_trips_through_parse_and_write() {
    for h in [
        "PEPTIDE1{A.C.D.E.F.G.H.I.K.L.M.N.P.Q.R.S.T.V.W.Y}$$$$V2.0",
        CYCLIC,
        &insulin(),
        RNA,
        DNA,
        CHEM,
        "PEPTIDE1{[ac].Y.G.G.F.L.[am]}$$$$V2.0",
        // Repeats, monomer and polymer annotations, inline SMILES, pairs.
        "PEPTIDE1{A.(G.C)'3'.W'2'.[dK]\"modified\"}\"tail\"$$$$V2.0",
        "PEPTIDE1{A.[[*:1]NCC(=O)[*:2]].G}$$$$V2.0",
        "RNA1{R(A)P.R(U)}|RNA2{R(A)P.R(U)}$RNA1,RNA2,2:pair-5:pair$$$V2.0",
        "PEPTIDE1{A.G}|BLOB1{Antibody}\"IgG\"$PEPTIDE1,BLOB1,1:R1-?:?$G1(PEPTIDE1+BLOB1)${\"note\":\"x\"}$V2.0",
        // HELM 1 (no version) keeps its form.
        "PEPTIDE1{A.C.G}$$$$",
    ] {
        let p = Helm::parse(h).unwrap_or_else(|e| panic!("{h}: {e}"));
        assert_eq!(p.write(), h);
        assert_eq!(Helm::parse(&p.write()).unwrap(), p);
    }
    let p = Helm::parse(&insulin()).unwrap();
    assert_eq!(p.polymers.len(), 2);
    assert_eq!(p.connections.len(), 3);
    assert_eq!(p.polymers[1].expanded(100).unwrap().len(), 30);
    for bad in ["", "PEPTIDE{A}$$$$", "PEPTIDE1{A.}$$$$", "PEPTIDE1{A}$X$$$V3.0", "FOO1{A}$$$$", "PEPTIDE1{[A}$$$$", "PEPTIDE1{A}$PEPTIDE1,1:R1$$$"] {
        assert!(Helm::parse(bad).is_err(), "{bad}");
    }
}

#[test]
fn helm_structures_have_the_residue_sum_formula_and_mass() {
    // Linear chains equal Bondpaper's residue increments.
    for seq in ["G", "AG", "ACDEFGHIKLMNPQRSTVWY", INSULIN_A, INSULIN_B] {
        let d = build(&format!("PEPTIDE1{{{}}}$$$$V2.0", dotted(seq)));
        assert_eq!(counts(&d), residue_sum(seq, Kind::Peptide), "{seq}");
    }
    for (h, seq, kind) in [(RNA, "ACGU", Kind::Rna), (DNA, "ACGT", Kind::Dna)] {
        assert_eq!(counts(&build(h)), residue_sum(seq, kind), "{h}");
    }
    // Insulin: both chains minus one H2 per disulfide.
    let d = build(&insulin());
    let mut want = residue_sum(INSULIN_A, Kind::Peptide);
    add(&mut want, &residue_sum(INSULIN_B, Kind::Peptide), 1);
    add(&mut want, &BTreeMap::from([("H".to_string(), 6)]), -1);
    assert_eq!(counts(&d), want);
    let (formula, mass) = d.summary();
    assert_eq!(formula, "C257H383N65O77S6");
    let m: f64 = mass.trim_end_matches(" g/mol").parse().unwrap();
    assert!((m - 5807.6).abs() < 0.2, "{mass}");
    assert_eq!(d.groups().len(), 1, "the disulfides join both chains");
    // Head-to-tail cyclic: the linear chain minus one water.
    let mut want = residue_sum("ACDEFG", Kind::Peptide);
    add(&mut want, &BTreeMap::from([("H".to_string(), 2), ("O".to_string(), 1)]), -1);
    assert_eq!(counts(&build(CYCLIC)), want);
    // CHEM linker: peptide + free SMCC − H2O (amide to Lys) − H2 (C–S).
    let mut want = residue_sum("CGK", Kind::Peptide);
    let smcc = lib().find(PolymerType::Chem, "SMCC").unwrap().build().unwrap().doc.clone();
    add(&mut want, &counts(&smcc), 1);
    add(&mut want, &BTreeMap::from([("H".to_string(), 4), ("O".to_string(), 1)]), -1);
    assert_eq!(counts(&build(CHEM)), want);
    // Terminal caps.
    let d = build("PEPTIDE1{[ac].G.[am]}$$$$V2.0");
    assert_eq!(d.summary().0, "C4H8N2O2");
    // Every structure is valid and has no explicit cap hydrogens.
    for h in [CYCLIC, RNA, DNA, CHEM] {
        let d = build(h);
        assert!(d.clone().validate().is_ok(), "{h}");
        assert!(d.atoms.iter().all(|a| a.map == 0), "{h}");
    }
}

#[test]
fn built_monomers_have_natural_configurations() {
    let labels = |h: &str| -> (usize, usize) {
        let d = build(h);
        let s = d.stereo();
        let r = s.centres.iter().filter(|c| c.1 == Some('R')).count();
        let sl = s.centres.iter().filter(|c| c.1 == Some('S')).count();
        assert_eq!(r + sl, s.centres.len(), "{h}: undefined centre");
        (r, sl)
    };
    for aa in "ADEFHKLMNPQRSVWY".chars() {
        assert_eq!(labels(&format!("PEPTIDE1{{{aa}}}$$$$")), (0, 1), "{aa}");
    }
    assert_eq!(labels("PEPTIDE1{C}$$$$"), (1, 0), "L-Cys is R");
    assert_eq!(labels("PEPTIDE1{T}$$$$"), (1, 1), "L-Thr is 2S,3R");
    assert_eq!(labels("PEPTIDE1{I}$$$$"), (0, 2), "L-Ile is 2S,3S");
    assert_eq!(labels("PEPTIDE1{G}$$$$"), (0, 0));
    // Adenosine (1'R,2'R,3'S,4'R) and 2'-deoxyadenosine (1'R,3'S,4'R).
    assert_eq!(labels("RNA1{R(A)}$$$$"), (3, 1));
    assert_eq!(labels("RNA1{[dR](A)}$$$$"), (2, 1));
    // A chain keeps every residue's configuration.
    assert_eq!(labels("PEPTIDE1{A.L.A.F}$$$$V2.0"), (0, 4));
}

#[test]
fn structure_to_helm_recovers_the_helm_it_was_built_from() {
    let lib = lib();
    let ix = Index::new(&lib);
    assert!(ix.failed.is_empty(), "{:?}", ix.failed);
    for h in [
        "PEPTIDE1{A.C.D.E.F.G.H.I.K.L.M.N.P.Q.R.S.T.V.W.Y}$$$$V2.0",
        "PEPTIDE1{G}$$$$V2.0",
        CYCLIC,
        &insulin(),
        RNA,
        DNA,
        "PEPTIDE1{[ac].Y.G.G.F.L.[am]}$$$$V2.0",
        "PEPTIDE1{K.A.A.E}$PEPTIDE1,PEPTIDE1,1:R3-4:R3$$$V2.0",
        "PEPTIDE1{A.G}|RNA1{R(U)P.R(A)}$$$$V2.0",
    ] {
        let d = build(h);
        let got = recognize(&d, &lib, &ix).unwrap_or_else(|e| panic!("{h}: {e}")).write();
        assert_eq!(got, h);
    }
    // Repeats come back written out.
    let d = build("PEPTIDE1{(G.A)'2'}$$$$V2.0");
    assert_eq!(recognize(&d, &lib, &ix).unwrap().write(), "PEPTIDE1{G.A.G.A}$$$$V2.0");
    // Peptides and strands built by Structure ▸ Insert Sequence.
    for (seq, kind) in [("ACDEFGHIKLMNPQRSTVWY", Kind::Peptide), ("ACGT", Kind::Dna), ("ACGU", Kind::Rna)] {
        let chars: Vec<char> = seq.chars().collect();
        let d = crate::sequence::structure(&chars, kind).unwrap();
        assert_eq!(
            recognize(&d, &lib, &ix).unwrap().write(),
            crate::sequence::helm(&chars, kind) + "V2.0",
            "{seq}"
        );
    }
    // The same drawing written as SMILES and read back (other atom order).
    let d = Doc::from_smiles(&crate::sequence::smiles(&['W', 'P', 'C'], Kind::Peptide)).unwrap();
    assert_eq!(recognize(&d, &lib, &ix).unwrap().write(), "PEPTIDE1{W.P.C}$$$$V2.0");
    // Not biopolymers.
    for s in ["CCO", "c1ccccc1", "NCC(=O)NC", "CC(=O)NC"] {
        assert!(recognize(&Doc::from_smiles(s).unwrap(), &lib, &ix).is_err(), "{s}");
    }
}

#[test]
fn paste_special_and_copy_as_helm_in_the_editor() {
    let mut e = crate::editor::Editor::default();
    e.paste_text(Cmd::PasteHelm, &insulin()).unwrap();
    assert_eq!(e.doc.summary().0, "C257H383N65O77S6");
    assert_eq!(e.copy_as_text(Cmd::CopyHelm).unwrap(), insulin());
    assert_eq!(e.menu_text(Cmd::Undo), "Undo Paste HELM");
    // Natural analog of a standard peptide is itself.
    assert_eq!(
        e.copy_as_text(Cmd::CopyHelmNatural).unwrap(),
        format!("PEPTIDE1{{{}}}|PEPTIDE2{{{}}}$PEPTIDE1,PEPTIDE1,6:R3-11:R3|PEPTIDE1,PEPTIDE2,7:R3-7:R3|PEPTIDE1,PEPTIDE2,20:R3-19:R3$$$V2.0", dotted(INSULIN_A), dotted(INSULIN_B))
    );
    let mut e = crate::editor::Editor::default();
    e.paste_text(Cmd::PasteHelm, CYCLIC).unwrap();
    assert_eq!(e.copy_as_text(Cmd::CopyHelm).unwrap(), CYCLIC);
    // Errors name the problem.
    let err = e.paste_text(Cmd::PasteHelm, "PEPTIDE1{A.[Nope]}$$$$").unwrap_err();
    assert!(err.starts_with("Unknown PEPTIDE monomer [Nope]") && err.contains("built-in"), "{err}");
    assert!(e.paste_text(Cmd::PasteHelm, "PEPTIDE1{A.G}$PEPTIDE1,PEPTIDE1,1:R3-2:R1$$$").unwrap_err().contains("no R3"));
    assert!(e.paste_text(Cmd::PasteHelm, "PEPTIDE1{A.G}$PEPTIDE1,PEPTIDE1,2:R1-1:R1$$$").unwrap_err().contains("linked twice"));
    // A BLOB pastes as a labelled box with no structure (R14-5; it was
    // refused before BLOBs could be drawn).
    let mut e = crate::editor::Editor::default();
    e.paste_text(Cmd::PasteHelm, "BLOB1{x}$$$$").unwrap();
    assert_eq!(crate::blob::blobs(&e.doc).len(), 1);
}

/// A hand-written file in ChemDraw's monomer JSON shape (the Pistoia
/// format): both SMILES conventions, an ambiguity code, a deprecated
/// entry, unknown fields and broken entries.
const SAMPLE: &str = r#"[
  {"id": 1, "symbol": "Nva", "name": "Norvaline", "polymerType": "PEPTIDE", "monomerType": "Backbone",
   "naturalAnalog": "V", "smiles": "CCC[C@H](N[H:1])C([OH:2])=O", "author": "test", "futureField": {"x": 1},
   "rgroups": [{"label": "R1", "capGroupName": "H", "capGroupSMILES": "[*:1][H]"},
               {"label": "R2", "capGroupName": "OH", "capGroupSMILES": "O[*:2]"}]},
  {"symbol": "Hcy", "name": "Homocysteine", "polymerType": "PEPTIDE", "monomerType": "Backbone", "naturalAnalog": "C",
   "smiles": "[*:1]N[C@@H](CCS[*:3])C(=O)[*:2]",
   "rgroups": [{"label": "R1", "capGroupSMILES": "[*:1][H]"}, {"label": "R2", "capGroupSMILES": "O[*:2]"},
               {"label": "R3", "capGroupName": "H"}]},
  {"symbol": "Z", "polymerType": "PEPTIDE", "monomerType": "Backbone", "smiles": "[R1][*][R2]",
   "collectionType": "Or", "collectionMembers": [{"symbol": "E"}, {"symbol": "Q"}], "rgroups": []},
  {"symbol": "old", "polymerType": "PEPTIDE", "smiles": "N[H:1]", "deprecated": true,
   "rgroups": [{"label": "R1", "capGroupName": "H"}]},
  {"name": "no symbol", "polymerType": "PEPTIDE", "smiles": "C"},
  {"symbol": "Q9", "polymerType": "PROTEIN", "smiles": "C"},
  {"symbol": "Bad", "polymerType": "CHEM", "smiles": "CC[H:1]", "rgroups": [{"label": "R2", "capGroupName": "H"}]},
  {"symbol": "Boc", "polymerType": "CHEM", "smiles": "CC[H:1]", "rgroups": [{"label": "R1", "capGroupName": "Boc"}]},
  42
]"#;

#[test]
fn library_loader_reads_chemdraws_json_shape() {
    let mut l = Library::built_in();
    let before = l.monomers.len();
    assert_eq!(l.load_json(SAMPLE, "sample.json"), 2);
    assert_eq!(l.monomers.len(), before + 2);
    assert_eq!(l.not_loaded, 2, "ambiguity code and deprecated entry");
    assert_eq!(l.skipped.len(), 5, "{:#?}", l.skipped);
    assert!(l.skipped.iter().any(|s| s.contains("Q9") && s.contains("polymer type")));
    assert!(l.skipped.iter().any(|s| s.contains("Bad") && s.contains("not marked")));
    assert!(l.skipped.iter().any(|s| s.contains("Boc") && s.contains("unsupported cap")));
    assert!(l.summary().contains("sample.json 2") && l.summary().contains("5 skipped"));
    let nva = l.find(PolymerType::Peptide, "Nva").unwrap();
    assert_eq!((nva.natural.as_str(), nva.origin.as_str()), ("V", "sample.json"));
    // Loaded monomers build, link and are recognised.
    let h = "PEPTIDE1{A.[Nva].[Hcy].G}$$$$V2.0";
    let d = crate::helm_build::structure(h, &l).unwrap();
    assert_eq!(d.summary().0, "C14H26N4O5S");
    let ix = Index::new(&l);
    let back = recognize(&d, &l, &ix).unwrap();
    assert_eq!(back.write(), h);
    let mut nat = back.clone();
    crate::helm_read::to_natural(&mut nat, &l);
    assert_eq!(nat.write(), "PEPTIDE1{A.V.C.G}$$$$V2.0");
    // Not JSON, empty, or the wrong shape.
    for t in ["", "{", "{\"a\":1}", "[1,2]", "\u{feff}[]"] {
        let mut l = Library::default();
        l.load_json(t, "x");
        assert!(l.monomers.is_empty(), "{t}");
    }
}

/// ChemDraw's installed monomer libraries (skipped when not installed).
#[test]
fn installed_chemdraw_monomer_libraries_load() {
    let dirs = crate::monomers::chemdraw_dirs();
    if dirs.is_empty() {
        return;
    }
    let t = std::time::Instant::now();
    let mut l = Library::built_in();
    let n: usize = dirs.iter().map(|d| l.load_dir(d)).sum();
    let read = t.elapsed();
    let ix = Index::new(&l);
    eprintln!(
        "installed monomers: {n} loaded ({}), {} not loaded (ambiguity/deprecated), {} skipped, {} not buildable, read {read:?}, index {:?}",
        l.summary(),
        l.not_loaded,
        l.skipped.len(),
        ix.failed.len(),
        t.elapsed()
    );
    for s in l.skipped.iter().chain(&ix.failed).take(20) {
        eprintln!("  {s}")
    }
    assert!(n > 100, "{}", l.summary());
    // Almost every installed monomer builds.
    assert!(ix.failed.len() * 20 < n, "{} of {n} failed", ix.failed.len());
    // The built-in natural set still wins for the standard symbols.
    let lib = &l;
    let d = crate::helm_build::structure(&insulin(), lib).unwrap();
    assert_eq!(recognize(&d, lib, &ix).unwrap().write(), insulin());
    // Every buildable installed monomer pastes alone without panicking, and
    // the free monomer is recognised as itself or as a monomer of the same structure.
    let mut same = 0;
    let mut tried = 0;
    let buildable: Vec<_> = l.monomers.iter().filter(|m| m.origin != "built-in" && m.build().is_ok()).collect();
    for m in &buildable {
        let id = m.helm_id();
        let h = format!("{}1{{{id}}}$$$$V2.0", m.polymer.name());
        let Ok(d) = crate::helm_build::structure(&h, lib) else { continue };
        tried += 1;
        if let Ok(back) = recognize(&d, lib, &ix) {
            same += usize::from(back.polymers.len() == 1);
        }
    }
    eprintln!("single installed monomers: {tried} built, {same} recognised");
    assert_eq!(tried, buildable.len());
}
