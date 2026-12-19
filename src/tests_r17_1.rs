//! R17-1: chains with inline-SMILES residues (pasted, or atoms drawn on a
//! residue) written in ChemDraw 23's monomer form, one inline node per such
//! residue in the shape of fixture 41h's (`crate::inline_chain`).
use crate::commands::Cmd;
use crate::editor::Editor;
use crate::model::Doc;
use crate::tests_r7_3::{elements, hill};
use std::path::PathBuf;

fn authored() -> PathBuf {
    PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("tests/fixtures/chemdraw_authored")
}

fn paste(helm: &str) -> Doc {
    crate::residue_lib::paste(helm, &Doc::default()).unwrap_or_else(|e| panic!("{helm}: {e}")).0
}

fn helm(d: &Doc) -> String {
    crate::biopolymer::helm_text(d).unwrap_or_else(|e| panic!("{e}"))
}

/// Fixture 42's 41h row, as typed into ChemDraw.
pub const H41H: &str = "PEPTIDE1{A.[CCC(CC)(N[*:1])C([*:2])=O].G}$$$$V2.0";
/// N-methyl-L-alanine between Ala and Gly.
pub const NME_ALA: &str = "PEPTIDE1{A.[C[C@H](N(C)[*:1])C([*:2])=O].G}$$$$V2.0";

/// H-Ala-Ile-Gly-OH with a methyl drawn on the Ile label.
pub fn methyl_on_ile() -> Doc {
    let mut d = paste("PEPTIDE1{A.I.G}$$$$V2.0");
    let i = d.atoms.iter().position(|a| a.e == "Ile").unwrap();
    let p = d.atoms[i].p;
    let m = d.add(p + emath::vec2(0., -20.), "C");
    d.link(i, m, 1);
    d
}

/// The skeleton lines (R16-1's) of the inline monomer nodes of `xml`, with
/// the SMILES in canonical text and without the chain's own marks (a
/// `BondOrdering` and a residue number: ChemDraw split its inline node off
/// the chain, so it has neither). R19-1: also without what Bondpaper's node
/// adds to fixture 41h's for ChemDraw's engine (the formula, the
/// attachments and their cap structures: ChemDraw flags 41h's empty node
/// "can't interpret" and ChemScript leaves it out of the formula, X6f);
/// [`inline_filled`] checks those.
pub fn inline_skeleton(xml: &str) -> Vec<String> {
    crate::tests_r16_1::skeleton(xml)
        .into_iter()
        .filter(|l| l.starts_with("node Monomer") && l.contains("[*:"))
        .map(|l| {
            let l = l.replace(" order=true", " order=false").replace(" residue=true", " residue=false");
            let blank = |l: &str, key: &str| -> String {
                let Some(i) = l.find(key) else { return l.to_string() };
                let rest = &l[i + key.len()..];
                let end = rest.find(" monomer").unwrap_or(rest.len());
                format!("{}{}", &l[..i + key.len()], &rest[end..])
            };
            let l = blank(&blank(&l, "monomerAttachments="), "monomerFormula=");
            l.split(' ')
                .filter(|w| !w.starts_with("monomerAttachmentStructure_"))
                .map(|w| match w.strip_prefix("monomerSymbol=") {
                    Some(s) => format!("monomerSymbol={}", crate::inline_chain::canonical(s).unwrap_or_else(|| s.to_string())),
                    None => w.to_string(),
                })
                .collect::<Vec<_>>()
                .join(" ")
        })
        .collect()
}

/// R19-1: every inline monomer node of `xml` holds the residue's
/// structure (an inner fragment with a connection point per `[*:n]`) and a
/// filled formula and attachment list, and no node carries `Warning`.
pub fn inline_filled(xml: &str) -> bool {
    let doc = roxmltree::Document::parse(xml).unwrap();
    let nodes: Vec<_> = doc.descendants().filter(|n| crate::monomer_form::is_monomer_node(*n) && crate::monomer_form::tag(*n, "monomerSymbol").is_some_and(|s| s.contains("[*:"))).collect();
    !nodes.is_empty()
        && !xml.contains("Warning=")
        && nodes.iter().all(|n| {
            let smiles = crate::monomer_form::tag(*n, "monomerSymbol").unwrap();
            let Some(f) = n.children().find(|c| c.has_tag_name("fragment")) else { return false };
            let points = f.children().filter(|c| c.attribute("NodeType") == Some("ExternalConnectionPoint")).count();
            points == crate::inline_chain::marks(smiles).len()
                && crate::monomer_form::tag(*n, "monomerFormula").is_some_and(|v| v.contains("(20F)") || v.contains("(21F)") || v.starts_with("20F") || v.starts_with("21F"))
                && crate::monomer_form::tag(*n, "monomerAttachments").is_some_and(|v| v.starts_with('R'))
        })
}

fn round_trip(d: &Doc) -> Vec<(&'static str, Doc)> {
    let xml = d.cdxml();
    let cdx = d.to_cdx().unwrap();
    vec![("cdxml", Doc::parse(&xml, "cdxml").unwrap()), ("cdx", Doc::from_cdx(&cdx).unwrap())]
}

/// Paste Special ▸ HELM of an inline residue draws Ala and Gly as residues
/// and the inline residue as its atoms between them; Copy As HELM gives it
/// back, with the same formula as every atom of the HELM.
#[test]
fn inline_helm_pastes_as_residues_and_atoms() {
    crate::monomer_libs::reset_test_state();
    for h in [H41H, NME_ALA, "PEPTIDE1{[C[C@H](N(C)[*:1])C([*:2])=O].A.G.L}$$$$V2.0", "PEPTIDE1{A.L.[C[C@H](N(C)[*:1])C([*:2])=O]}$$$$V2.0"] {
        let d = paste(h);
        let labels: Vec<&str> = d.atoms.iter().map(|a| a.e.as_str()).collect();
        assert!(labels.contains(&"Ala") || labels.contains(&"Leu"), "{h}: {labels:?}");
        let full = crate::helm_build::structure(h, crate::monomers::global()).unwrap();
        assert_eq!(d.analyze().formula(), full.analyze().formula(), "{h}");
        let back = helm(&d);
        assert!(back.contains("[*:"), "{h}: {back}");
        let built = crate::helm_build::structure(&back, crate::monomers::global()).unwrap();
        assert_eq!(built.analyze().formula(), full.analyze().formula(), "{h}: {back}");
    }
}

/// AC: the pasted 41h chain is written in the monomer form, and its inline
/// node has the skeleton of fixture 41h's inline node (ids, dates,
/// coordinates and the SMILES's spelling aside); CDX keeps it.
#[test]
fn pasted_41h_is_written_with_chemdraws_inline_node() {
    crate::monomer_libs::reset_test_state();
    let mut e = Editor::default();
    e.paste_text(Cmd::PasteHelm, H41H).unwrap();
    let xml = String::from_utf8(crate::savefmt::encode(&e.doc, "cdxml", true, "").unwrap()).unwrap();
    assert!(xml.contains(r#"NodeType="Monomer""#) && !xml.contains(r#"NodeType="Nickname""#), "{xml}");
    let fixture = std::fs::read_to_string(authored().join("41h_helm_inline_smiles.cdxml")).unwrap();
    let theirs = inline_skeleton(&fixture);
    assert_eq!(theirs.len(), 1, "{theirs:?}");
    assert_eq!(inline_skeleton(&xml), theirs);
    assert!(inline_filled(&xml), "{xml}");
    // The library monomers are ChemDraw's A and G nodes.
    let lines = crate::tests_r16_1::skeleton(&xml);
    for s in ["monomerSymbol=A ", "monomerSymbol=G "] {
        assert!(lines.iter().any(|l| l.contains(s)), "{s}: {lines:?}");
    }
    let fl = crate::tests_r16_1::skeleton(&fixture);
    for l in lines.iter().filter(|l| l.contains("monomerSymbol=A ") || l.contains("monomerSymbol=G ")) {
        assert!(fl.contains(l), "{l}\n{fl:?}");
    }
    let cdx = crate::cdx::to_cdxml(&crate::savefmt::encode(&e.doc, "cdx", true, "").unwrap()).unwrap();
    assert_eq!(inline_skeleton(&cdx), theirs);
    // ChemDraw's own file still reads as before.
    let f = Doc::parse(&fixture, "cdxml").unwrap();
    assert_eq!(hill(&elements(&f)), "C11H25N3O5");
}

/// AC: A-NMeAla-G and A-Ile(Me)-G round-trip write → read with the same
/// Copy As HELM (stereo included) and formula, through CDXML and CDX, in a
/// fresh session; and the reopened drawing saves in the monomer form again.
#[test]
fn inline_chains_round_trip_with_configuration() {
    let more = [
        ("N end", "PEPTIDE1{[C[C@H](N(C)[*:1])C([*:2])=O].A.G.L}$$$$V2.0"),
        ("C end", "PEPTIDE1{A.L.[C[C@H](N(C)[*:1])C([*:2])=O]}$$$$V2.0"),
        ("two", "PEPTIDE1{A.[C[C@H](N(C)[*:1])C([*:2])=O].F.[CC(C)C[C@H](N(C)[*:1])C([*:2])=O].G}$$$$V2.0"),
        ("disulfide", "PEPTIDE1{C.[C[C@H](N(C)[*:1])C([*:2])=O].G.C}$PEPTIDE1,PEPTIDE1,1:R3-4:R3$$$V2.0"),
    ];
    let mut cases = vec![("NMe-Ala", paste(NME_ALA)), ("Ile+Me", methyl_on_ile()), ("41h", paste(H41H))];
    cases.extend(more.iter().map(|(n, h)| (*n, paste(h))));
    for (name, d) in cases {
        crate::monomer_libs::reset_test_state();
        let want = helm(&d);
        let f = hill(&elements(&d));
        let xml = d.cdxml();
        assert!(xml.contains("monomerInline") && xml.contains("[*:"), "{name}: {xml}");
        assert!(!xml.contains(r#"NodeType="Nickname""#), "{name}");
        for (ext, back) in round_trip(&d) {
            assert_eq!(helm(&back), want, "{name} ({ext})");
            assert_eq!(hill(&elements(&back)), f, "{name} ({ext})");
            let again = back.cdxml();
            assert!(again.contains(r#"NodeType="Monomer""#) && again.contains("[*:"), "{name} ({ext}) again");
            assert_eq!(helm(&Doc::parse(&again, "cdxml").unwrap()), want, "{name} ({ext}) twice");
        }
        if name == "NMe-Ala" {
            assert!(want.contains('@'), "the configuration is in the HELM: {want}");
        }
    }
    crate::monomer_libs::reset_test_state();
}

/// The monomer form is never forced on a drawing that is no residue chain
/// (a dipeptide drawn as atoms) or on a chain with `?`.
#[test]
fn atoms_and_unknown_residues_keep_their_form() {
    crate::monomer_libs::reset_test_state();
    let d = crate::helm_build::structure("PEPTIDE1{A.G}$$$$V2.0", crate::monomers::global()).unwrap();
    assert!(!d.cdxml().contains(r#"NodeType="Monomer""#));
    let d = paste("PEPTIDE1{A.?.G}$$$$V2.0");
    assert!(!d.cdxml().contains(r#"NodeType="Monomer""#));
}

/// Writes the R17-1 check files (CDXML and CDX, `r17_1_check.txt` with the
/// formula and Copy As HELM). Run with `BONDPAPER_CHECK_DIR=<dir> cargo
/// test --release tests_r17_1::write_r17_1_check_files -- --ignored`.
#[test]
#[ignore]
fn write_r17_1_check_files() {
    let out = std::env::var("BONDPAPER_CHECK_DIR").map(PathBuf::from).unwrap_or_else(|_| std::env::temp_dir().join("r17_check"));
    std::fs::create_dir_all(&out).unwrap();
    let mut txt = String::from("file\tformula\tCopy As HELM\tmonomer form\n");
    crate::monomer_libs::reset_test_state();
    for (name, d) in [("pasted_41h_helm_inline_smiles", paste(H41H)), ("inline_nme_ala", paste(NME_ALA)), ("inline_methyl_on_ile", methyl_on_ile())] {
        let xml = crate::savefmt::encode(&d, "cdxml", true, "").unwrap();
        let form = String::from_utf8_lossy(&xml).contains(r#"NodeType="Monomer""#);
        std::fs::write(out.join(format!("{name}.cdxml")), &xml).unwrap();
        std::fs::write(out.join(format!("{name}.cdx")), crate::savefmt::encode(&d, "cdx", true, "").unwrap()).unwrap();
        txt += &format!("{name}\t{}\t{}\tmonomer form {form}\n", hill(&elements(&d)), helm(&d));
    }
    std::fs::write(out.join("r17_1_check.txt"), txt).unwrap();
}
