//! R19-1: inline residues carry their structure (X6f).
//!
//! Every inline-SMILES monomer node Bondpaper writes holds the residue's
//! atoms in an inner fragment (as ChemDraw's library and document monomer
//! nodes do), so ChemDraw's engine, which reads a node's structure and
//! leaves a structureless node (fixture 41h) out, gets every atom. The
//! oracle is ChemScript (`tools/cs_check.py`); here a proxy of it,
//! [`engine_formula`], adds up what the file's nodes hold.
use crate::commands::Cmd;
use crate::editor::Editor;
use crate::model::Doc;
use crate::tests_r7_3::{elements, hill};
use crate::tests_verify18::{ALA_OTBU, ASP_OTBU, BOC_ALA, CYS_TRT, GLU_OBN, LYS_BOC, LYS_FMOC, NME_ALA, NME_LEU};
use std::collections::BTreeMap;
use std::path::PathBuf;

fn authored() -> PathBuf {
    PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("tests/fixtures/chemdraw_authored")
}

fn pasted(helm: &str) -> Doc {
    let mut e = Editor::default();
    e.paste_text(Cmd::PasteHelm, helm).unwrap_or_else(|x| panic!("{helm}: {x}"));
    e.doc
}

fn copy(d: &Doc) -> String {
    crate::biopolymer::helm_text(d).unwrap_or_else(|e| panic!("{e}"))
}

fn formula(d: &Doc) -> String {
    hill(&elements(&crate::labels::expanded(d)))
}

/// Chains with inline residues in every place: ends, middle, side by side,
/// protected side chains, a disulfide and head-to-tail rings.
pub fn cases() -> Vec<(&'static str, String)> {
    vec![
        ("nme_ala", format!("PEPTIDE1{{A.{NME_ALA}.G}}$$$$V2.0")),
        ("n_end", format!("PEPTIDE1{{{NME_ALA}.A.G.L}}$$$$V2.0")),
        ("c_end", format!("PEPTIDE1{{A.L.{NME_ALA}}}$$$$V2.0")),
        ("lys_boc", format!("PEPTIDE1{{[dA].{LYS_BOC}.[dA]}}$$$$V2.0")),
        ("fmoc_next_to_nme", format!("PEPTIDE1{{G.{NME_ALA}.{LYS_FMOC}.F}}$$$$V2.0")),
        ("asp_glu_cys", format!("PEPTIDE1{{A.{ASP_OTBU}.G.{GLU_OBN}.{CYS_TRT}.A}}$$$$V2.0")),
        ("boc_ala_n", format!("PEPTIDE1{{{BOC_ALA}.G.A}}$$$$V2.0")),
        ("ala_otbu_c", format!("PEPTIDE1{{G.A.{ALA_OTBU}}}$$$$V2.0")),
        ("disulfide", format!("PEPTIDE1{{C.{NME_ALA}.G.C}}$PEPTIDE1,PEPTIDE1,1:R3-4:R3$$$V2.0")),
        ("ring", format!("PEPTIDE1{{G.{NME_LEU}.A.F.L}}$PEPTIDE1,PEPTIDE1,1:R1-5:R2$$$V2.0")),
        ("ring_two", format!("PEPTIDE1{{{NME_ALA}.[dV].{ASP_OTBU}.L.[dA].G}}$PEPTIDE1,PEPTIDE1,1:R1-6:R2$$$V2.0")),
        ("same_twice", format!("PEPTIDE1{{A.{NME_ALA}.G.{NME_ALA}.F}}$$$$V2.0")),
    ]
}

/// The formula ChemDraw's engine can see in `xml`: the atoms inside every
/// node of each sequence fragment (a connection point is a bond, not an
/// atom; hydrogens as the atoms' valences leave them, or as written), the
/// termini and unlinked branches included. `None` when a monomer node has
/// no structure inside (ChemDraw's 41h node, Bondpaper's before R19-1).
pub fn engine_formula(xml: &str) -> Option<String> {
    let opts = roxmltree::ParsingOptions { allow_dtd: true, nodes_limit: 4_000_000 };
    let doc = roxmltree::Document::parse_with_options(xml, opts).ok()?;
    let mut counts: BTreeMap<String, usize> = BTreeMap::new();
    for f in doc.descendants().filter(|n| n.has_tag_name("fragment") && n.attribute("SequenceType").is_some()) {
        for n in f.children().filter(|n| n.has_tag_name("n")) {
            let inner = n.children().find(|c| c.has_tag_name("fragment"))?;
            let text = &xml[inner.range()];
            let d = Doc::parse(&format!("<CDXML><page>{text}</page></CDXML>"), "cdxml").ok()?;
            let v = d.valences();
            for (i, a) in d.atoms.iter().enumerate() {
                if a.e == "*" {
                    continue;
                }
                *counts.entry(a.e.clone()).or_default() += 1;
                let h = d.hydrogens(i, v[i]).max(0) as usize;
                if h > 0 {
                    *counts.entry("H".into()).or_default() += h;
                }
            }
        }
    }
    counts.retain(|_, c| *c > 0);
    Some(hill(&counts))
}

fn inline_nodes(xml: &str) -> usize {
    let doc = roxmltree::Document::parse(xml).unwrap();
    doc.descendants().filter(|n| crate::monomer_form::is_monomer_node(*n) && crate::inline_node::declared(*n).is_some()).count()
}

/// AC: every inline node of every case, in CDXML and in CDX, holds its
/// residue's structure with a point per `[*:n]`, a filled formula and
/// attachment list and no `Warning`; the atoms the file's nodes hold add up
/// to the drawing's formula (what ChemScript got wrong in 23 of 48 files);
/// and the file reads back, in a fresh session, as the same Copy As HELM
/// and formula.
#[test]
fn inline_nodes_hold_the_residue_and_round_trip() {
    for (name, helm) in cases() {
        crate::monomer_libs::reset_test_state();
        let d = pasted(&helm);
        let want = copy(&d);
        let f = formula(&d);
        let xml = String::from_utf8(crate::savefmt::encode(&d, "cdxml", true, "").unwrap()).unwrap();
        let cdx = crate::savefmt::encode(&d, "cdx", true, "").unwrap();
        let twin = crate::cdx::to_cdxml(&cdx).unwrap();
        for (ext, text) in [("cdxml", &xml), ("cdx", &twin)] {
            assert!(inline_nodes(text) > 0, "{name} {ext}: no inline node\n{text}");
            assert!(crate::tests_r17_1::inline_filled(text), "{name} {ext}\n{text}");
            assert_eq!(engine_formula(text).as_deref(), Some(f.as_str()), "{name} {ext}");
        }
        crate::monomer_libs::reset_test_state();
        for back in [Doc::parse(&xml, "cdxml").unwrap(), Doc::from_cdx(&cdx).unwrap()] {
            assert_eq!(copy(&back), want, "{name}");
            assert_eq!(formula(&back), f, "{name}");
            // Read as a chain with its inline residues, no monomer carried.
            assert!(back.monomers.is_empty(), "{name}: {:?}", back.monomers.iter().map(|m| &m.symbol).collect::<Vec<_>>());
            let again = back.cdxml();
            assert!(crate::tests_r17_1::inline_filled(&again), "{name} again");
        }
    }
}

/// AC: the node's definition tags are ChemDraw's for the residue
/// (N-methyl-alanine: `C4H7(20F)(21F)NO`, `R1 H,R2 OH,`, a cap structure per
/// point), `monomerSymbol` and label are the inline SMILES, and the
/// fragment's `ConnectionOrder` lists the R1 and R2 points in the order of
/// the node's `BondOrdering`.
#[test]
fn the_inline_node_has_chemdraws_definition_tags() {
    crate::monomer_libs::reset_test_state();
    let d = pasted(&format!("PEPTIDE1{{A.{NME_ALA}.G}}$$$$V2.0"));
    let xml = d.cdxml();
    let doc = roxmltree::Document::parse(&xml).unwrap();
    let n = doc.descendants().find(|n| crate::monomer_form::is_monomer_node(*n) && crate::inline_node::declared(*n).is_some()).unwrap();
    let tag = |k: &str| crate::monomer_form::tag(n, k).unwrap_or("").to_string();
    assert_eq!(tag("monomerFormula"), "C4H7(20F)(21F)NO");
    assert_eq!(tag("monomerAttachments"), "R1 H,R2 OH,");
    assert!(tag("monomerSymbol").contains("[*:1]") && tag("monomerSymbol").contains("[*:2]"));
    assert_eq!(crate::monomer_form::label_text(n), tag("monomerSymbol"));
    assert!(tag("monomerAttachmentStructure_R1").contains(r#"Element="1""#));
    assert!(tag("monomerAttachmentStructure_R2").contains(r#"Element="8""#));
    assert!(n.attribute("Warning").is_none());
    let inner = n.children().find(|c| c.has_tag_name("fragment")).unwrap();
    let order: Vec<&str> = inner.attribute("ConnectionOrder").unwrap().split_whitespace().collect();
    let bonds: Vec<&str> = n.attribute("BondOrdering").unwrap().split_whitespace().collect();
    assert_eq!(order.len(), 2);
    assert_eq!(bonds.len(), 2);
    for (k, id) in order.iter().enumerate() {
        let p = inner.children().find(|c| c.attribute("id") == Some(*id)).unwrap();
        assert_eq!(p.attribute("ExternalConnectionNum"), Some(["1", "2"][k]));
    }
    // R1's bond goes to Ala's node, R2's to Gly's.
    let label_of = |b: &str| {
        let b = doc.descendants().find(|x| x.has_tag_name("b") && x.attribute("id") == Some(b)).unwrap();
        let other = [b.attribute("B").unwrap(), b.attribute("E").unwrap()].into_iter().find(|x| Some(*x) != n.attribute("id")).unwrap();
        let o = doc.descendants().find(|x| x.has_tag_name("n") && x.attribute("id") == Some(other)).unwrap();
        crate::monomer_form::tag(o, "monomerSymbol").unwrap_or("").to_string()
    };
    assert_eq!(label_of(bonds[0]), "A");
    assert_eq!(label_of(bonds[1]), "G");
}

/// AC: reading prefers the fragment. A node whose `monomerSymbol` (and
/// label) says another structure than its fragment is read as the
/// fragment's residue; the same node without a fragment is read from its
/// SMILES, as ChemDraw's 41h node is.
#[test]
fn reading_prefers_the_fragment_over_the_smiles() {
    crate::monomer_libs::reset_test_state();
    let d = pasted(&format!("PEPTIDE1{{A.{NME_ALA}.G}}$$$$V2.0"));
    let want = copy(&d);
    let f = formula(&d);
    let xml = d.cdxml();
    let doc = roxmltree::Document::parse(&xml).unwrap();
    let n = doc.descendants().find(|n| crate::monomer_form::is_monomer_node(*n) && crate::inline_node::declared(*n).is_some()).unwrap();
    let smiles = crate::monomer_form::tag(n, "monomerSymbol").unwrap().to_string();
    // N-methyl-α-aminobutyric acid in the tags: one carbon more.
    let other = "CC[C@H](N(C)[*:1])C([*:2])=O";
    let edited = xml.replace(&crate::files::escape(&smiles), other);
    assert_ne!(edited, xml);
    crate::monomer_libs::reset_test_state();
    let back = Doc::parse(&edited, "cdxml").unwrap();
    assert_eq!(copy(&back), want);
    assert_eq!(formula(&back), f);
    // Without its fragment the node is read from the SMILES.
    let inner = n.children().find(|c| c.has_tag_name("fragment")).unwrap();
    let stripped = format!("{}{}", &edited[..inner.range().start], &edited[inner.range().end..]);
    let stripped = stripped.replace(&format!(r#" ConnectionOrder="{}""#, inner.attribute("ConnectionOrder").unwrap()), "");
    crate::monomer_libs::reset_test_state();
    let plain = Doc::parse(&stripped, "cdxml").unwrap();
    let mut counts = elements(&crate::labels::expanded(&d));
    *counts.get_mut("C").unwrap() += 1;
    *counts.get_mut("H").unwrap() += 2;
    assert_eq!(formula(&plain), hill(&counts));
    assert!(copy(&plain).contains("[*:1]"));
    assert_eq!(engine_formula(&stripped), None);
}

/// AC: ChemDraw's own structureless inline node (fixture 41h) reads as
/// before (C11H25N3O5 for every atom of the file; its copies against
/// fixture 42 are `tests_r15_2`'s and `tests_verify16`'s, unchanged).
#[test]
fn fixture_41h_reads_as_before() {
    crate::monomer_libs::reset_test_state();
    let text = std::fs::read_to_string(authored().join("41h_helm_inline_smiles.cdxml")).unwrap();
    assert!(text.contains("Warning="));
    assert_eq!(engine_formula(&text), None);
    let d = Doc::parse(&text, "cdxml").unwrap();
    assert_eq!(hill(&elements(&d)), "C11H25N3O5");
}

/// The document-monomer fallback ([`crate::inline_node::DOCUMENT_MONOMER`],
/// off): each inline residue is a document monomer `X<id>` with its
/// structure, as `user_monomer_chain`'s `Lys1`; the same SMILES twice is
/// one symbol. Bondpaper reads its own file back to the same inline
/// residues (the SMILES rides in a private tag); a reader without that tag
/// (ChemDraw) sees document monomers with the same formula.
#[test]
fn the_document_monomer_fallback_round_trips() {
    assert!(!crate::inline_node::document_form(), "the inline-SMILES form is the default (ChemScript reads both)");
    for (name, helm) in cases() {
        crate::monomer_libs::reset_test_state();
        let d = pasted(&helm);
        let want = copy(&d);
        let f = formula(&d);
        let (xml, cdx) = crate::inline_node::with_document_form(true, || (d.cdxml(), d.to_cdx().unwrap()));
        assert!(xml.contains(crate::inline_node::SMILES_TAG), "{name}: {xml}");
        assert_eq!(engine_formula(&xml).as_deref(), Some(f.as_str()), "{name}");
        let doc = roxmltree::Document::parse(&xml).unwrap();
        let symbols: Vec<String> = doc
            .descendants()
            .filter(|n| crate::monomer_form::is_monomer_node(*n) && crate::monomer_form::tag(*n, crate::inline_node::SMILES_TAG).is_some())
            .map(|n| crate::monomer_form::tag(n, "monomerSymbol").unwrap().to_string())
            .collect();
        assert!(!symbols.is_empty() && symbols.iter().all(|s| s.starts_with('X') && !s.contains("[*:")), "{name}: {symbols:?}");
        if name == "same_twice" {
            assert_eq!(symbols.len(), 2);
            assert_eq!(symbols[0], symbols[1]);
        }
        crate::monomer_libs::reset_test_state();
        for back in [Doc::parse(&xml, "cdxml").unwrap(), Doc::from_cdx(&cdx).unwrap()] {
            assert_eq!(copy(&back), want, "{name}");
            assert_eq!(formula(&back), f, "{name}");
            assert!(back.monomers.is_empty(), "{name}");
        }
        // Without the private tag: document monomers, same chemistry.
        let foreign = xml.replace(crate::inline_node::SMILES_TAG, "SomeoneElsesTag");
        crate::monomer_libs::reset_test_state();
        let back = Doc::parse(&foreign, "cdxml").unwrap();
        assert_eq!(formula(&back), f, "{name} (no private tag)");
        assert!(copy(&back).contains("[X"), "{name}: {}", copy(&back));
    }
    crate::monomer_libs::reset_test_state();
}

/// AC: Bondpaper's own check drawings keep their forms: the typed AKA with
/// a Boc on Lys (R18-1), the drawn methyl on Ile (R17-1) and the protected
/// pastes of verify-18 write inline nodes with structure, and a chain of
/// library residues only writes no inline node.
#[test]
fn check_drawings_write_inline_nodes_with_structure() {
    crate::monomer_libs::reset_test_state();
    let mut docs: Vec<(String, Doc)> = vec![
        ("aka_boc_d_ends".into(), crate::tests_r18_1::typed_with("AKA", &[0, 2], 1, "Boc")),
        ("methyl_on_ile".into(), crate::tests_r17_1::methyl_on_ile()),
    ];
    for (name, helm) in crate::tests_verify18::pasted() {
        crate::monomer_libs::reset_test_state();
        docs.push((name.to_string(), pasted(&helm)));
    }
    for (name, d) in &docs {
        let xml = d.cdxml();
        let f = formula(d);
        if inline_nodes(&xml) > 0 {
            assert!(crate::tests_r17_1::inline_filled(&xml), "{name}");
            assert_eq!(engine_formula(&xml).as_deref(), Some(f.as_str()), "{name}");
        }
    }
    let library = pasted("PEPTIDE1{A.G.L}$$$$V2.0");
    assert_eq!(inline_nodes(&library.cdxml()), 0);
}
