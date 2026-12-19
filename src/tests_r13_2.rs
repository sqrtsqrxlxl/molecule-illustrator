//! R13-2 (bug X1): DNA and RNA sequences were written as peptides
//! (`SequenceType="Peptide3" AminoAcidTermini="HOH"` on every chain).
//!
//! ChemDraw's own SequenceType table (name/value pairs in
//! CoreChemistryCommon.dll) is Unknown 0, Peptide 1, Peptide1 2, Peptide3
//! 3, DNA 4, RNA 5, Biopolymer 6. A peptide is written as Peptide3 with its
//! termini; a DNA strand as DNA and an RNA strand as RNA, without
//! `AminoAcidTermini`. Every value is read.
use crate::biopoly::{self, BioDisplay};
use crate::model::Doc;
use crate::sequence::Kind;
use eframe::egui::Vec2 as V;

fn strand(codes: &str, kind: Kind) -> Doc {
    let labels: Vec<String> = codes.chars().map(|c| biopoly::code_label(c, kind).unwrap()).collect();
    biopoly::build(&labels, V::ZERO, &BioDisplay::default()).unwrap()
}

/// The `<fragment …>` start tags of a CDXML text.
fn fragments(xml: &str) -> Vec<String> {
    xml.match_indices("<fragment").map(|(i, _)| xml[i..i + xml[i..].find('>').unwrap()].to_string()).collect()
}

/// The `dna_strand` of `tests_r12_h2::write_biopolymer_check_files`: four
/// nucleotides, no `Peptide3`, no amino-acid termini. Since R16-1 the
/// strand is ChemDraw 23's monomer form (fixture 41a): a "Biopolymer"
/// fragment of RNA-type sugar, base and phosphate nodes. The text-label
/// form, still written for a chain the monomer form cannot hold, says
/// `SequenceType="DNA"`.
#[test]
fn a_dna_strand_is_written_as_dna_not_as_a_peptide() {
    let dna = strand("ACGT", Kind::Dna);
    let xml = dna.cdxml();
    assert!(!xml.contains("Peptide3"), "{xml}");
    assert!(!xml.contains("AminoAcidTermini"));
    let f = fragments(&xml);
    assert_eq!(f.iter().filter(|t| t.contains(r#"SequenceType="Biopolymer""#)).count(), 1, "{f:?}");
    // Four deoxyribose sugars, four bases and three phosphates.
    assert_eq!(xml.matches(r#"NodeType="Monomer" ExternalConnectionType="RNA""#).count(), 11);
    assert!(!xml.contains(r#"ExternalConnectionType="Peptide""#));
    let labels = crate::monomer_write::text_label_form(|| dna.cdxml());
    let f = fragments(&labels);
    assert_eq!(f.iter().filter(|t| t.contains(r#"SequenceType="DNA""#)).count(), 1, "{f:?}");
    assert_eq!(labels.matches(r#"ExternalConnectionType="Nucleotide""#).count(), 4);
    assert!(!labels.contains("Peptide3") && !labels.contains("AminoAcidTermini"));
    // RNA likewise.
    let rna = strand("ACGU", Kind::Rna);
    let xml = rna.cdxml();
    assert!(!xml.contains("Peptide3") && !xml.contains("AminoAcidTermini"));
    assert_eq!(xml.matches(r#"NodeType="Monomer" ExternalConnectionType="RNA""#).count(), 11);
    assert!(crate::monomer_write::text_label_form(|| rna.cdxml()).contains(r#"SequenceType="RNA""#));
    // A peptide keeps ChemDraw's peptide form.
    let pep = strand("ACG", Kind::Peptide);
    let xml = pep.cdxml();
    assert_eq!(xml.matches(r#"NodeType="Monomer" ExternalConnectionType="Peptide""#).count(), 3, "{xml}");
    assert!(!xml.contains(r#"ExternalConnectionType="RNA""#));
    let labels = crate::monomer_write::text_label_form(|| pep.cdxml());
    assert!(labels.contains(r#"SequenceType="Peptide3" AminoAcidTermini="HOH""#), "{labels}");
    assert!(!labels.contains(r#"SequenceType="DNA""#));
}

/// The strands reopen from CDXML, CDX and `.bond` as editable chains of
/// the same kind, with the same residues and formula; the CDX carries the
/// DNA value (4) and gives it back. (Copy As HELM does not read a
/// contracted strand yet, before or after this change: R13-5.)
#[test]
fn dna_and_rna_strands_round_trip_through_every_format() {
    for (codes, kind, ty) in [("ACGT", Kind::Dna, "DNA"), ("ACGU", Kind::Rna, "RNA")] {
        let mut d = strand(codes, kind);
        d.display.bio.ids = true;
        biopoly::sync(&mut d);
        let labels: Vec<String> = biopoly::chains(&d)[0].residues.iter().map(|&i| d.atoms[i].e.clone()).collect();
        let formula = d.analyze().formula();
        let cdx = d.to_cdx().unwrap();
        // The CDX holds the monomer nodes (R16-1) and, in the text-label
        // form, SequenceType, which reads back as the same name.
        let back_xml = crate::cdx::to_cdxml(&cdx).unwrap();
        assert!(back_xml.contains(r#"SequenceType="Biopolymer""#) && back_xml.contains(r#"ExternalConnectionType="RNA""#), "{ty}");
        let labels_cdx = crate::monomer_write::text_label_form(|| d.to_cdx().unwrap());
        assert!(crate::cdx::to_cdxml(&labels_cdx).unwrap().contains(&format!(r#"SequenceType="{ty}""#)), "{ty}");
        let bond = serde_json::to_string(&d).unwrap();
        for (how, r) in [
            ("cdxml", Doc::parse(&d.cdxml(), "cdxml").unwrap()),
            ("cdx", Doc::from_cdx(&cdx).unwrap()),
            ("bond", Doc::parse(&bond, "bond").unwrap()),
        ] {
            let c = biopoly::chains(&r);
            assert_eq!(c.len(), 1, "{ty} {how}");
            assert_eq!(c[0].len(), 4, "{ty} {how}");
            assert_eq!(c[0].kind, crate::monomers::PolymerType::Rna, "{ty} {how}");
            assert_eq!(r.analyze().formula(), formula, "{ty} {how}");
            assert_eq!(c[0].residues.iter().map(|&i| r.atoms[i].e.clone()).collect::<Vec<_>>(), labels, "{ty} {how}");
            // The display settings came back with the strand.
            assert!(r.display.bio.ids, "{ty} {how}");
            // Written again, still not a peptide.
            assert!(!r.cdxml().contains("Peptide3"), "{ty} {how}");
        }
    }
}

/// Every SequenceType value of ChemDraw's table is read (CDXML and CDX),
/// and each one marks the fragment whose display settings are read.
#[test]
fn every_sequence_type_value_is_read() {
    let pep = strand("AG", Kind::Peptide);
    // The text-label form, whose fragment names the type (a chain of
    // monomer nodes is a "Biopolymer", as ChemDraw 23 writes it: R16-1).
    let xml = crate::monomer_write::text_label_form(|| pep.cdxml());
    for (name, value) in [("Unknown", 0u8), ("Peptide", 1), ("Peptide1", 2), ("Peptide3", 3), ("DNA", 4), ("RNA", 5), ("Biopolymer", 6)] {
        let text = xml
            .replace(r#"SequenceType="Peptide3""#, &format!(r#"SequenceType="{name}""#))
            .replace(r#"ShowResidueID="no""#, r#"ShowResidueID="yes""#);
        let d = Doc::parse(&text, "cdxml").unwrap_or_else(|e| panic!("{name}: {e}"));
        assert!(d.display.bio.ids, "{name}: display settings read");
        assert_eq!(biopoly::chains(&d).len(), 1, "{name}");
        // Through CDX: the property is written with ChemDraw's value and
        // decoded to the same name.
        let cdx = crate::cdx::from_cdxml(&text).unwrap();
        let tag = [0x06u8, 0x05, 1, 0, value];
        assert!(cdx.windows(5).any(|w| w == tag), "{name}: SequenceType {value} in the CDX");
        let back = crate::cdx::to_cdxml(&cdx).unwrap();
        assert!(back.contains(&format!(r#"SequenceType="{name}""#)), "{name}");
        let r = Doc::from_cdx(&cdx).unwrap();
        assert!(r.display.bio.ids, "{name}: CDX");
    }
}

/// The ignored writer of the check files still runs, and its DNA strand
/// is the one tested above (the files themselves go to
/// `BONDPAPER_CHECK_DIR`).
#[test]
fn the_check_files_dna_strand_is_not_a_peptide() {
    let labels: Vec<String> = "ACGT".chars().map(|c| biopoly::code_label(c, Kind::Dna).unwrap()).collect();
    let d = biopoly::build(&labels, V::ZERO, &Default::default()).unwrap();
    let cdx = crate::cdx::to_cdxml(&d.to_cdx().unwrap()).unwrap();
    for text in [d.cdxml(), cdx] {
        assert!(!text.contains("Peptide3") && !text.contains("AminoAcidTermini"));
        assert!(text.contains(r#"ExternalConnectionType="RNA""#) && !text.contains(r#"ExternalConnectionType="Peptide""#));
    }
}
