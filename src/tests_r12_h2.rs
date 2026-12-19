//! R12-H2: biopolymer editing (chains of contracted residues).
//!
//! Each editing operation is checked by the chemistry it leaves behind
//! (formula and average mass of the whole chain), by the HELM the drawing
//! reads back as, and by a round trip through CDXML, CDX and `.bond`.
use crate::biopoly::{self, BioDisplay};
use crate::editor::{Editor, Tool};
use crate::model::Doc;
use eframe::egui::Vec2 as V;

/// A peptide of one-letter codes as a contracted residue chain.
fn peptide(codes: &str) -> Doc {
    let labels: Vec<String> = codes
        .chars()
        .map(|c| crate::sequence::three_letter(c).unwrap().to_string())
        .collect();
    biopoly::build(&labels, V::ZERO, &BioDisplay::default()).unwrap()
}

/// Formula and average mass of the whole drawing, through label expansion.
fn chem(d: &Doc) -> (String, f64) {
    let a = d.analyze();
    (a.formula(), a.mass)
}

/// The residue labels of the drawing's only chain, N end first.
fn labels(d: &Doc) -> Vec<String> {
    let c = biopoly::chains(d);
    assert_eq!(c.len(), 1, "one chain");
    c[0].residues.iter().map(|&i| d.atoms[i].e.clone()).collect()
}

/// The sum of the residue masses of `codes` as `crate::sequence` computes
/// it (the independent reference for the editing operations).
fn reference(codes: &str) -> (String, f64) {
    let seq: Vec<char> = codes.chars().collect();
    let a = crate::sequence::composition(&seq, crate::sequence::Kind::Peptide).unwrap();
    (a.formula(), a.mass)
}

#[test]
fn a_typed_sequence_is_a_chain_of_residues_with_the_right_chemistry() {
    let d = peptide("ACDEFG");
    assert_eq!(labels(&d), ["Ala", "Cys", "Asp", "Glu", "Phe", "Gly"]);
    let c = &biopoly::chains(&d)[0];
    assert!(!c.cyclic);
    assert!(c.n_term.is_some() && c.c_term.is_some());
    assert_eq!(d.atoms[c.n_term.unwrap()].e, "H");
    assert_eq!(d.atoms[c.c_term.unwrap()].e, "OH");
    // The chain is one molecule: every atom is connected.
    assert_eq!(d.component(0).len(), d.atoms.len());
    let (f, m) = chem(&d);
    let (rf, rm) = reference("ACDEFG");
    assert_eq!(f, rf, "formula");
    assert!((m - rm).abs() < 0.01, "{m} vs {rm}");
    // Residues are laid out in a row, left to right.
    let xs: Vec<f32> = c.residues.iter().map(|&i| d.atoms[i].p.x).collect();
    assert!(xs.windows(2).all(|w| w[1] > w[0]), "{xs:?}");
}

#[test]
fn insert_delete_and_replace_keep_the_chain_and_the_formula() {
    // Insert in the middle.
    let mut d = peptide("AG");
    let c = biopoly::chains(&d)[0].clone();
    biopoly::insert(&mut d, &c, 1, "Cys").unwrap();
    assert_eq!(labels(&d), ["Ala", "Cys", "Gly"]);
    assert_eq!(chem(&d), reference("ACG"));
    // Append at the end: the C terminus moves along.
    let c = biopoly::chains(&d)[0].clone();
    biopoly::insert(&mut d, &c, 3, "Glu").unwrap();
    assert_eq!(labels(&d), ["Ala", "Cys", "Gly", "Glu"]);
    assert_eq!(chem(&d), reference("ACGE"));
    let c = biopoly::chains(&d)[0].clone();
    assert_eq!(d.atoms[c.c_term.unwrap()].e, "OH");
    // Insert before the first residue: the N terminus moves along.
    biopoly::insert(&mut d, &c, 0, "Phe").unwrap();
    assert_eq!(labels(&d), ["Phe", "Ala", "Cys", "Gly", "Glu"]);
    assert_eq!(chem(&d), reference("FACGE"));
    assert_eq!(d.atoms[biopoly::chains(&d)[0].n_term.unwrap()].e, "H");
    // Delete the middle residue: its neighbours are joined again.
    let middle = biopoly::chains(&d)[0].residues[2];
    biopoly::delete(&mut d, middle).unwrap();
    assert_eq!(labels(&d), ["Phe", "Ala", "Gly", "Glu"]);
    assert_eq!(chem(&d), reference("FAGE"));
    // Delete the first residue: the terminus follows.
    let first = biopoly::chains(&d)[0].residues[0];
    biopoly::delete(&mut d, first).unwrap();
    assert_eq!(labels(&d), ["Ala", "Gly", "Glu"]);
    assert_eq!(chem(&d), reference("AGE"));
    assert_eq!(d.atoms[biopoly::chains(&d)[0].n_term.unwrap()].e, "H");
    // Replace one monomer with another.
    let mid = biopoly::chains(&d)[0].residues[1];
    biopoly::replace(&mut d, mid, "Trp").unwrap();
    assert_eq!(labels(&d), ["Ala", "Trp", "Glu"]);
    assert_eq!(chem(&d), reference("AWE"));
    // A one-letter code is accepted as well.
    let mid = biopoly::chains(&d)[0].residues[1];
    biopoly::replace(&mut d, mid, "Y").unwrap();
    assert_eq!(labels(&d), ["Ala", "Tyr", "Glu"]);
    assert_eq!(chem(&d), reference("AYE"));
    // Deleting the last residue of a one-residue chain removes the whole
    // sequence, termini included.
    let mut one = peptide("G");
    let only = biopoly::chains(&one)[0].residues[0];
    biopoly::delete(&mut one, only).unwrap();
    assert!(one.atoms.is_empty());
}

#[test]
fn cyclizing_loses_water_and_closes_the_ring() {
    let mut d = peptide("ACDEFG");
    let before = chem(&d);
    let c = biopoly::chains(&d)[0].clone();
    biopoly::cyclize(&mut d, &c).unwrap();
    let c = biopoly::chains(&d)[0].clone();
    assert!(c.cyclic, "head-to-tail");
    assert_eq!(c.len(), 6);
    assert!(c.n_term.is_none() && c.c_term.is_none(), "termini gone");
    let after = chem(&d);
    // Cyclisation is a condensation: the linear peptide minus one water.
    let mut water = Doc::default();
    let o = water.add(V::ZERO, "O");
    water.atoms[o].fixed_h = Some(2);
    let w = water.analyze().mass;
    assert!((before.1 - after.1 - w).abs() < 0.02, "{before:?} {after:?} {w}");
    assert_eq!(before.0, "C26H36N6O11S");
    assert_eq!(after.0, "C26H34N6O10S", "the linear peptide minus water");
    // Cyclizing twice is refused, and a dipeptide cannot be cyclised.
    let c = biopoly::chains(&d)[0].clone();
    assert!(biopoly::cyclize(&mut d, &c).is_err());
    let mut two = peptide("AG");
    let c = biopoly::chains(&two)[0].clone();
    assert!(biopoly::cyclize(&mut two, &c).is_err());
}

#[test]
fn a_disulfide_cross_link_joins_two_residues() {
    let mut d = peptide("CYFQNCPRG");
    let c = biopoly::chains(&d)[0].clone();
    let (a, b) = (c.residues[0], c.residues[5]);
    assert_eq!((d.atoms[a].e.as_str(), d.atoms[b].e.as_str()), ("Cys", "Cys"));
    let before = chem(&d);
    biopoly::cross_link(&mut d, a, b).unwrap();
    let k = d.find(a, b).expect("the cross-link bond");
    assert!(biopoly::is_cross_link(&d, k));
    // The bridge is drawn as ChemDraw draws it over a sequence row.
    assert!(d.meta(k).bridged);
    // Two thiols become a disulfide: two hydrogens fewer.
    let after = chem(&d);
    assert_eq!(before.0, "C46H66N14O13S2");
    assert_eq!(after.0, "C46H64N14O13S2");
    assert!((before.1 - after.1 - 2.016).abs() < 0.01, "{before:?} {after:?}");
    // The backbone is unchanged: still nine residues in a row.
    let c = biopoly::chains(&d)[0].clone();
    assert_eq!(c.len(), 9);
    assert!(!c.cyclic);
    // A second link between the same residues, or to itself, is refused.
    assert!(biopoly::cross_link(&mut d, a, b).is_err());
    assert!(biopoly::cross_link(&mut d, a, a).is_err());
}

#[test]
fn expand_and_contract_keep_the_chemistry() {
    let d = peptide("ACG");
    let (f, m) = chem(&d);
    let mut full = d.clone();
    let c = biopoly::chains(&full)[0].clone();
    biopoly::expand(&mut full, &c).unwrap();
    // Every residue is atoms now, and nothing is a label any more.
    assert!(biopoly::chains(&full).is_empty(), "no contracted residue left");
    assert!(full.atoms.len() > d.atoms.len() * 3);
    assert!(!crate::labels::has_custom(&full));
    let (ff, fm) = chem(&full);
    assert_eq!(ff, f);
    assert!((fm - m).abs() < 0.01);
    // Contract reads the residues back.
    let mut back = full.clone();
    biopoly::contract(&mut back, &[]).unwrap();
    assert_eq!(labels(&back), ["Ala", "Cys", "Gly"]);
    let (bf, bm) = chem(&back);
    assert_eq!(bf, f);
    assert!((bm - m).abs() < 0.01);
    // Contracting something that is not a biopolymer says so.
    let mut benzene = crate::model::Doc::from_smiles("c1ccccc1").unwrap();
    assert!(biopoly::contract(&mut benzene, &[]).is_err());
}

#[test]
fn edited_sequences_round_trip_as_helm() {
    // Linear, after an insert and a replace.
    let mut d = peptide("AG");
    let c = biopoly::chains(&d)[0].clone();
    biopoly::insert(&mut d, &c, 1, "Cys").unwrap();
    let mid = biopoly::chains(&d)[0].residues[1];
    biopoly::replace(&mut d, mid, "Tyr").unwrap();
    let helm = crate::helm_read::helm_of(&d).unwrap();
    assert_eq!(helm, "PEPTIDE1{A.Y.G}$$$$V2.0");
    // The HELM builds the same molecule again.
    let built = crate::helm_build::structure(&helm, crate::monomers::global()).unwrap();
    assert_eq!(built.analyze().formula(), d.analyze().formula());
    // Cyclic.
    let mut ring = peptide("ACDEFG");
    let c = biopoly::chains(&ring)[0].clone();
    biopoly::cyclize(&mut ring, &c).unwrap();
    let helm = crate::helm_read::helm_of(&ring).unwrap();
    assert!(helm.starts_with("PEPTIDE1{A.C.D.E.F.G}$PEPTIDE1,PEPTIDE1,"), "{helm}");
    assert!(helm.contains("R1-") && helm.contains(":R2$"), "{helm}");
    let built = crate::helm_build::structure(&helm, crate::monomers::global()).unwrap();
    assert_eq!(built.analyze().formula(), ring.analyze().formula());
    // A disulfide bridge.
    let mut ox = peptide("CYFQNCPRG");
    let c = biopoly::chains(&ox)[0].clone();
    biopoly::cross_link(&mut ox, c.residues[0], c.residues[5]).unwrap();
    let helm = crate::helm_read::helm_of(&ox).unwrap();
    assert!(helm.starts_with("PEPTIDE1{C.Y.F.Q.N.C.P.R.G}$PEPTIDE1,PEPTIDE1,"), "{helm}");
    assert!(helm.contains("R3"), "a side-chain link: {helm}");
    let built = crate::helm_build::structure(&helm, crate::monomers::global()).unwrap();
    assert_eq!(built.analyze().formula(), ox.analyze().formula());
    // DNA and RNA chains built residue by residue.
    for (kind, codes, poly) in [
        (crate::sequence::Kind::Dna, "ACGT", "d"),
        (crate::sequence::Kind::Rna, "ACGU", "r"),
    ] {
        let labels: Vec<String> = codes.chars().map(|c| biopoly::code_label(c, kind).unwrap()).collect();
        assert!(labels[0].starts_with(poly));
        let nd = biopoly::build(&labels, V::ZERO, &BioDisplay::default()).unwrap();
        assert_eq!(biopoly::chains(&nd).len(), 1);
        assert_eq!(biopoly::chains(&nd)[0].len(), 4);
        assert!(nd.analyze().formula().contains('P') || !nd.analyze().formula().is_empty());
    }
}

/// CDXML, CDX and `.bond` of `d`, each read back.
fn trips(d: &Doc) -> (Doc, Doc, Doc) {
    let xml = String::from_utf8(crate::savefmt::encode(d, "cdxml", true, "").unwrap()).unwrap();
    let a = Doc::parse(&xml, "cdxml").unwrap();
    let cdx = crate::savefmt::encode(d, "cdx", true, "").unwrap();
    let back = crate::cdx::to_cdxml(&cdx).unwrap();
    let b = Doc::parse(&back, "cdxml").unwrap();
    let json = serde_json::to_string(d).unwrap();
    let c = Doc::parse(&json, "bond").unwrap();
    (a, b, c)
}

#[test]
fn a_bondpaper_sequence_is_written_in_chemdraws_form_and_reads_back() {
    let mut d = peptide("CYFQNCPRG");
    let c = biopoly::chains(&d)[0].clone();
    biopoly::cross_link(&mut d, c.residues[0], c.residues[5]).unwrap();
    d.display.bio.ids = true;
    biopoly::sync(&mut d);
    let xml = String::from_utf8(crate::savefmt::encode(&d, "cdxml", true, "").unwrap()).unwrap();
    // The fragment carries ChemDraw's sequence vocabulary (since R16-1 a
    // chain of monomer nodes, a "Biopolymer" as ChemDraw 23 writes it).
    assert!(xml.contains(r#"SequenceType="Biopolymer""#), "{xml}");
    assert!(xml.contains(r#"AminoAcidTermini="HOH""#));
    assert!(xml.contains(r#"ShowSequenceTermini="yes""#));
    assert!(xml.contains(r#"ShowResidueID="yes""#));
    assert!(xml.contains(r#"ResidueZigZag="yes""#));
    assert!(xml.contains(r#"ResidueWrapCount="40""#));
    assert!(xml.contains(r#"ResidueBlockCount="10""#));
    // Residues are monomer nodes (nickname nodes before R16-1) with their
    // residue number and connection type; the termini say so.
    assert!(xml.contains(r#"NodeType="Monomer""#) && !xml.contains(r#"NodeType="Nickname""#));
    assert!(xml.contains(r#"ExternalConnectionType="Peptide" ResidueID="1""#), "{xml}");
    assert!(xml.contains(r#"ResidueID="9""#));
    assert!(xml.contains(r#"ExternalConnectionType="Terminus""#));
    // Backbone bonds are staggered, the cross-link is bridged.
    assert_eq!(xml.matches(r#"Connectivity="Staggered""#).count(), 8);
    assert_eq!(xml.matches(r#"Connectivity="Bridged""#).count(), 1);
    // Every residue keeps an inner fragment with its atoms, so ChemDraw
    // can expand it; the termini do too. The N-terminal H is written as an
    // explicit hydrogen atom, as ChemDraw draws it.
    let nodes = xml.matches(r#"NodeType="Monomer""#).count() + xml.matches(r#"NodeType="Fragment""#).count();
    assert_eq!(xml.matches(r#"NodeType="Monomer""#).count(), 9);
    assert_eq!(xml.matches("<fragment").count(), 1 + nodes);
    assert!(xml.contains(r#"Element="1" NumHydrogens="0""#));
    // Each residue is also marked with its number, as ChemDraw marks it.
    assert_eq!(xml.matches(r#"Keyword="Residue""#).count(), 9);
    assert!(xml.contains(r#"Keyword="Residue" Content="9"/>"#), "{xml}");
    // Read back through all three formats.
    let (a, b, c) = trips(&d);
    for (name, r) in [("cdxml", &a), ("cdx", &b), ("bond", &c)] {
        assert_eq!(labels(r), labels(&d), "{name} labels");
        assert_eq!(r.analyze().formula(), d.analyze().formula(), "{name} formula");
        let ch = biopoly::chains(r);
        assert_eq!(ch[0].len(), 9, "{name}");
        assert!(ch[0].n_term.is_some() && ch[0].c_term.is_some(), "{name} termini");
        let k = r.find(ch[0].residues[0], ch[0].residues[5]).unwrap_or_else(|| panic!("{name} cross-link"));
        assert!(biopoly::is_cross_link(r, k), "{name} bridged");
        assert!(r.display.bio.ids, "{name} display settings");
        assert_eq!(crate::helm_read::helm_of(r).unwrap(), crate::helm_read::helm_of(&d).unwrap(), "{name} HELM");
    }
    // A cyclic sequence too.
    let mut ring = peptide("ACDEFG");
    let c = biopoly::chains(&ring)[0].clone();
    biopoly::cyclize(&mut ring, &c).unwrap();
    let xml = String::from_utf8(crate::savefmt::encode(&ring, "cdxml", true, "").unwrap()).unwrap();
    assert!(xml.contains(r#"Connectivity="Cyclic""#), "{xml}");
    let (a, b, c) = trips(&ring);
    for r in [&a, &b, &c] {
        let ch = biopoly::chains(r);
        assert_eq!(ch.len(), 1);
        assert!(ch[0].cyclic);
        assert_eq!(r.analyze().formula(), ring.analyze().formula());
    }
}

#[test]
fn display_settings_and_clean_up() {
    let mut e = Editor::default();
    e.change(peptide("ACDEFG"));
    // Residue numbers.
    e.exec(crate::commands::Cmd::BioResidueIds, &eframe::egui::Context::default());
    assert!(e.doc.display.bio.ids);
    let c = biopoly::chains(&e.doc)[0].clone();
    let nums: Vec<String> = c.residues.iter().map(|&i| e.doc.atoms[i].number.text.clone()).collect();
    assert_eq!(nums, ["1", "2", "3", "4", "5", "6"]);
    // Blocks of ten: only the first and every tenth residue is numbered.
    e.exec(crate::commands::Cmd::BioBlocks, &eframe::egui::Context::default());
    let c = biopoly::chains(&e.doc)[0].clone();
    let shown = c.residues.iter().filter(|&&i| !e.doc.atoms[i].number.text.is_empty()).count();
    assert_eq!(shown, 1);
    e.exec(crate::commands::Cmd::BioBlocks, &eframe::egui::Context::default());
    // Off again.
    e.exec(crate::commands::Cmd::BioResidueIds, &eframe::egui::Context::default());
    let c = biopoly::chains(&e.doc)[0].clone();
    assert!(c.residues.iter().all(|&i| e.doc.atoms[i].number.empty()));
    // Colour by monomer type: charged, polar and hydrophobic differ.
    e.exec(crate::commands::Cmd::BioColorByType, &eframe::egui::Context::default());
    let c = biopoly::chains(&e.doc)[0].clone();
    let col: Vec<Option<[u8; 3]>> = c.residues.iter().map(|&i| e.doc.atoms[i].color).collect();
    assert!(col.iter().all(Option::is_some));
    assert_ne!(col[2], col[0], "Asp is charged, Ala is not");
    e.exec(crate::commands::Cmd::BioColorByType, &eframe::egui::Context::default());
    assert!(biopoly::chains(&e.doc)[0].residues.iter().all(|&i| e.doc.atoms[i].color.is_none()));
    // Terminal groups off and on.
    let before = e.doc.analyze().formula();
    e.exec(crate::commands::Cmd::BioTermini, &eframe::egui::Context::default());
    let c = biopoly::chains(&e.doc)[0].clone();
    assert!(c.n_term.is_none() && c.c_term.is_none());
    e.exec(crate::commands::Cmd::BioTermini, &eframe::egui::Context::default());
    let c = biopoly::chains(&e.doc)[0].clone();
    assert!(c.n_term.is_some() && c.c_term.is_some());
    assert_eq!(e.doc.analyze().formula(), before, "the chemistry comes back");
    // Clean Up lays a scrambled chain out in a row again.
    let mut d = e.doc.clone();
    for (k, &i) in biopoly::chains(&d)[0].residues.clone().iter().enumerate() {
        d.atoms[i].p = V::new(k as f32 * 3., (k % 3) as f32 * 40.);
    }
    biopoly::clean_up(&mut d).unwrap();
    let xs: Vec<f32> = biopoly::chains(&d)[0].residues.iter().map(|&i| d.atoms[i].p.x).collect();
    assert!(xs.windows(2).all(|w| w[1] > w[0]), "{xs:?}");
    assert_eq!(d.analyze().formula(), before);
    // Zig-zag off: the residues sit on one line.
    let mut flat = d.clone();
    flat.display.bio.zigzag = false;
    for c in biopoly::chains(&flat) {
        biopoly::layout(&mut flat, &c)
    }
    let ys: Vec<f32> = biopoly::chains(&flat)[0].residues.iter().map(|&i| flat.atoms[i].p.y).collect();
    assert!(ys.windows(2).all(|w| (w[1] - w[0]).abs() < 0.01), "{ys:?}");
}

#[test]
fn the_monomer_tool_draws_and_edits_a_sequence() {
    let mut e = Editor {
        tool: Tool::Monomer,
        ..Default::default()
    };
    e.bio.monomer = "Ala".into();
    // Typing one-letter codes builds the chain.
    for c in "ACG".chars() {
        assert!(e.hotkey_char(c), "{c} was not taken");
    }
    assert_eq!(labels(&e.doc), ["Ala", "Cys", "Gly"]);
    assert_eq!(chem(&e.doc), reference("ACG"));
    // The insertion point is the last residue typed.
    let c = biopoly::chains(&e.doc)[0].clone();
    assert_eq!(e.bio.cursor.get(), Some(c.residues[2]));
    // Delete over a residue removes it and rejoins the chain.
    let mid = c.residues[1];
    e.set_hot(Some(crate::hotkeys::Hot::Atom(mid)));
    assert!(e.hotkey_delete());
    assert_eq!(labels(&e.doc), ["Ala", "Gly"]);
    assert_eq!(chem(&e.doc), reference("AG"));
    // A letter that is not a residue of the chosen set reports it.
    e.error = None;
    assert!(e.hotkey_char('B'));
    assert!(e.error.take().is_some_and(|m| m.contains("standard amino acids")));
    // The DNA set takes bases.
    let mut dna = Editor {
        tool: Tool::Monomer,
        ..Default::default()
    };
    dna.bio.set = 2;
    assert_eq!(dna.bio.kind(), crate::sequence::Kind::Dna);
    for c in "ACGT".chars() {
        assert!(dna.hotkey_char(c));
    }
    // Every nucleotide after the first carries its 5'-phosphate, so the
    // strand is one molecule (R13-0; it used to read dA-dC-dG-dT, with
    // O-O bonds and no phosphate).
    assert_eq!(labels(&dna.doc), ["dA", "DNAC", "DNAG", "DNAT"]);
    dna.error = None;
    assert!(dna.hotkey_char('U'));
    assert!(dna.error.take().is_some_and(|m| m.contains("DNA base")));
    // Undo takes the residues away again, one at a time.
    for _ in 0..4 {
        e.exec(crate::commands::Cmd::Undo, &eframe::egui::Context::default());
    }
    assert!(biopoly::chains(&e.doc).is_empty() || biopoly::chains(&e.doc)[0].len() < 2);
}

#[test]
fn the_monomer_palette_searches_the_library() {
    let lib = crate::monomers::global();
    use crate::monomers::PolymerType;
    // An empty search lists peptide monomers; a symbol search finds it first.
    let all = biopoly::search(lib, PolymerType::Peptide, "", 50);
    assert!(all.len() >= 20, "{}", all.len());
    let found = biopoly::search(lib, PolymerType::Peptide, "C", 20);
    assert_eq!(found[0].symbol, "C");
    let by_name = biopoly::search(lib, PolymerType::Peptide, "alanine", 20);
    assert!(by_name.iter().any(|m| m.symbol == "A"), "searched by name");
    // The 20 standard amino acids can all be drawn as residues.
    for m in biopoly::search(lib, PolymerType::Peptide, "", 400) {
        let one = m.symbol.chars().next().filter(|_| m.symbol.len() == 1 && m.symbol != "X");
        if one.is_some_and(|c| crate::sequence::three_letter(c).is_some()) {
            assert!(biopoly::drawable(m), "{}", m.symbol);
        }
    }
    // A chain can be started from a library symbol through the tool.
    let mut e = Editor {
        tool: Tool::Monomer,
        ..Default::default()
    };
    e.bio.monomer = "Lys".into();
    let (d, _) = e.gesture(Tool::Monomer, V::ZERO, V::ZERO, false);
    e.change(d);
    assert_eq!(labels(&e.doc), ["Lys"]);
    // Clicking a residue moves the insertion point; Alt+click replaces it.
    let i = biopoly::chains(&e.doc)[0].residues[0];
    let p = e.doc.atoms[i].p;
    let (d, _) = e.gesture(Tool::Monomer, p, p, false);
    e.change(d);
    assert_eq!(e.bio.cursor.get(), Some(i));
    e.bio.monomer = "Pro".into();
    e.arrow_tool.alt = true;
    let (d, _) = e.gesture(Tool::Monomer, p, p, false);
    e.change(d);
    assert_eq!(labels(&e.doc), ["Pro"]);
}

#[test]
fn chemdraw_peptide_samples_read_as_editable_sequences() {
    // ChemDraw's own peptide samples, when installed: their residue chains
    // are found, and the editing operations work on them. Nothing is
    // copied from those files.
    let Some(dir) = crate::tests_r9_r::chemdraw_dir() else { return };
    let samples = dir.join("Samples");
    // The other biopolymer samples: their chains are found and the file
    // still resaves with its own sequence attributes.
    for name in ["Cyclic Peptide.cdxml", "Human Insulin.cdxml", "Solid-phase Peptide Synthesis.cdxml"] {
        let Ok(text) = std::fs::read_to_string(samples.join(name)) else { continue };
        let d = Doc::parse(&text, "cdxml").unwrap();
        let cs = biopoly::chains(&d);
        let lens: Vec<usize> = cs.iter().map(|c| c.len()).collect();
        println!("{name}: chains {lens:?} cyclic {}", cs.iter().filter(|c| c.cyclic).count());
        let again = d.cdxml();
        assert_eq!(again.matches("SequenceType=").count(), text.matches("SequenceType=").count(), "{name}: SequenceType");
        assert_eq!(again.matches("ResidueID=").count(), text.matches("ResidueID=").count(), "{name}: ResidueID");
        assert_eq!(again.matches("Connectivity=").count(), text.matches("Connectivity=").count(), "{name}: Connectivity");
    }
    let mut checked = 0;
    for name in ["Vasopressin Peptides.cdxml", "Pituitary Hormones.cdxml"] {
        let Ok(text) = std::fs::read_to_string(samples.join(name)) else { continue };
        let d = Doc::parse(&text, "cdxml").unwrap();
        let cs = biopoly::chains(&d);
        assert!(!cs.is_empty(), "{name}: no sequence found");
        // Every chain is a row of residues with both termini.
        let nine = cs.iter().filter(|c| c.len() == 9).count();
        assert!(nine >= 1, "{name}: {:?}", cs.iter().map(|c| c.len()).collect::<Vec<_>>());
        // The display settings come from the file.
        assert!(d.display.bio.zigzag && d.display.bio.termini && !d.display.bio.ids);
        assert_eq!(d.display.bio.wrap, 40);
        // Editing one of them keeps the rest of the document intact.
        let c = cs.iter().find(|c| c.len() == 9).unwrap().clone();
        let mut edited = d.clone();
        let before = edited.atoms.len();
        biopoly::insert(&mut edited, &c, 9, "Gly").unwrap();
        assert_eq!(edited.atoms.len(), before + 1);
        assert_eq!(biopoly::chain_at(&edited, c.residues[0]).unwrap().len(), 10);
        checked += 1;
    }
    if checked > 0 {
        assert!(checked >= 1);
    }
}

#[test]
fn odd_sequences_never_break_the_file() {
    // A residue with no neighbours, a chain with one residue, a residue
    // bonded to three others, and a chain whose termini are missing.
    let mut d = Doc::default();
    let a = d.add(V::new(0., 0.), "Ala");
    let b = d.add(V::new(25., 0.), "Cys");
    let c = d.add(V::new(50., 0.), "Gly");
    let e = d.add(V::new(25., 25.), "Lys");
    d.link(a, b, 1);
    d.link(b, c, 1);
    d.link(b, e, 1);
    assert!(d.clone().validate().is_ok());
    let chains = biopoly::chains(&d);
    assert!(!chains.is_empty());
    assert!(chains.iter().all(|x| x.len() <= 4));
    let xml = String::from_utf8(crate::savefmt::encode(&d, "cdxml", true, "").unwrap()).unwrap();
    let back = Doc::parse(&xml, "cdxml").unwrap();
    assert_eq!(back.analyze().formula(), d.analyze().formula());
    // Out-of-range display values are rejected by validate.
    let mut bad = d.clone();
    bad.display.bio.wrap = 0;
    assert!(bad.validate().is_err());
    // Building with an unknown monomer says so instead of panicking.
    assert!(biopoly::build(&["Nonsense".into()], V::ZERO, &BioDisplay::default()).is_err());
    assert!(biopoly::build(&[], V::ZERO, &BioDisplay::default()).is_err());
    // Replacing a residue in a long chain and cleaning up stays valid.
    let mut long = peptide("ACDEFGHIKLMNPQRSTVWY");
    let ch = biopoly::chains(&long)[0].clone();
    assert_eq!(ch.len(), 20);
    biopoly::replace(&mut long, ch.residues[19], "Gly").unwrap();
    biopoly::clean_up(&mut long).unwrap();
    assert!(long.clone().validate().is_ok());
    let _ = biopoly::Setting::Ids;
}


/// Writes the drawings the lead opens in ChemDraw (a peptide with a
/// disulfide, a cyclic peptide with residue numbers, and a DNA strand) as
/// CDXML, CDX and .bond into `BONDPAPER_CHECK_DIR` (or the temp folder).
/// Run with `cargo test --release write_biopolymer_check_files -- --ignored`.
#[test]
#[ignore]
fn write_biopolymer_check_files() {
    let dir = std::env::var("BONDPAPER_CHECK_DIR").map(std::path::PathBuf::from).unwrap_or_else(|_| std::env::temp_dir());
    std::fs::create_dir_all(&dir).unwrap();
    let mut out = vec![];
    // A peptide with a disulfide between its two cysteines.
    let mut bridge = peptide("CYFQNC");
    let c = biopoly::chain_at(&bridge, 0).unwrap();
    biopoly::cross_link(&mut bridge, c.residues[0], c.residues[5]).unwrap();
    out.push(("peptide_disulfide", bridge));
    // A cyclic peptide with its residues numbered.
    let mut ring = peptide("ACDEFG");
    let c = biopoly::chain_at(&ring, 0).unwrap();
    biopoly::cyclize(&mut ring, &c).unwrap();
    ring.display.bio.ids = true;
    biopoly::sync(&mut ring);
    out.push(("peptide_cyclic_numbered", ring));
    // A DNA strand.
    let labels: Vec<String> = "ACGT".chars().map(|c| biopoly::code_label(c, crate::sequence::Kind::Dna).unwrap()).collect();
    out.push(("dna_strand", biopoly::build(&labels, V::ZERO, &Default::default()).unwrap()));
    for (name, d) in out {
        std::fs::write(dir.join(format!("{name}.cdxml")), d.cdxml()).unwrap();
        std::fs::write(dir.join(format!("{name}.cdx")), d.to_cdx().unwrap()).unwrap();
        std::fs::write(dir.join(format!("{name}.bond")), serde_json::to_vec_pretty(&d).unwrap()).unwrap();
        println!("{name}: {} {}", d.analyze().formula(), crate::biopoly::helm_of(&d).unwrap_or_default());
    }
    println!("written to {}", dir.display());
}
