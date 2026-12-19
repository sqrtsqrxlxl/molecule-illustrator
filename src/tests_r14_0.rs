//! R14-0: the two round-13 review limits.
//!
//! - An N-terminal acetyl cap (HELM `[ac]`) is the chain's "Ac" terminus:
//!   Paste Special ▸ HELM contracts the chain, Copy As HELM writes `[ac]`
//!   again, Expand and Contract keep it, and hiding the termini keeps it
//!   (it is chemistry, not an implied H).
//! - A residue whose label is unknown on the reading machine is read from
//!   the structure inside its nickname node: the document keeps its
//!   formula and the residue stays in its chain (it read as R).
use crate::biopoly;
use crate::commands::Cmd;
use crate::editor::Editor;
use crate::model::Doc;
use eframe::egui::{Context, Vec2 as V};

fn labels(d: &Doc) -> Vec<Vec<String>> {
    biopoly::chains(d).iter().map(|c| c.residues.iter().map(|&i| d.atoms[i].e.clone()).collect()).collect()
}
fn n_term(d: &Doc) -> Option<String> {
    biopoly::chains(d).first()?.n_term.map(|t| d.atoms[t].e.clone())
}
fn formula_of_helm(helm: &str) -> String {
    crate::helm_build::structure(helm, crate::monomers::global()).unwrap().analyze().formula()
}

#[test]
fn an_acetyl_capped_chain_pastes_as_residues_and_copies_back() {
    for helm in [
        "PEPTIDE1{[ac].A.G}$$$$V2.0",
        "PEPTIDE1{[ac].[dA].[Aib].[Nle].[am]}$$$$V2.0",
        "PEPTIDE1{[ac].C.G.C}$PEPTIDE1,PEPTIDE1,2:R3-4:R3$$$V2.0",
        "PEPTIDE1{[ac].K.A}|PEPTIDE2{[ac].G.E}$PEPTIDE1,PEPTIDE2,2:R3-3:R3$$$V2.0",
    ] {
        let mut e = Editor::default();
        e.paste_text(Cmd::PasteHelm, helm).unwrap();
        let chains = biopoly::chains(&e.doc);
        assert!(!chains.is_empty(), "{helm}: residues, not atoms");
        assert_eq!(e.doc.atoms[chains[0].n_term.unwrap()].e, "Ac", "{helm}");
        assert_eq!(e.doc.analyze().formula(), formula_of_helm(helm), "{helm}");
        assert_eq!(e.copy_as_text(Cmd::CopyHelm).unwrap(), helm, "{helm}");
        // ChemDraw files: the chain and its cap survive CDXML and CDX.
        for back in [Doc::parse(&e.doc.cdxml(), "cdxml").unwrap(), Doc::from_cdx(&e.doc.to_cdx().unwrap()).unwrap()] {
            assert_eq!(labels(&back), labels(&e.doc), "{helm}");
            assert_eq!(biopoly::helm_of(&back).unwrap(), helm, "{helm}");
        }
    }
    // The chain reads from the capped end whatever residue it starts at.
    let mut e = Editor::default();
    e.paste_text(Cmd::PasteHelm, "PEPTIDE1{[ac].A.G.L}$$$$V2.0").unwrap();
    let c = biopoly::chains(&e.doc)[0].clone();
    let from_end = biopoly::chain_at(&e.doc, *c.residues.last().unwrap()).unwrap();
    assert_eq!(from_end, c);
    assert_eq!(labels(&e.doc), [["Ala", "Gly", "Leu"]]);
}

#[test]
fn an_acetyl_cap_survives_expand_contract_and_hidden_termini() {
    let ctx = Context::default();
    let want = "PEPTIDE1{[ac].[dA].G.[Nle]}$$$$V2.0";
    let f = formula_of_helm(want);
    let mut e = Editor::default();
    e.paste_text(Cmd::PasteHelm, want).unwrap();
    let c = biopoly::chains(&e.doc)[0].clone();
    // Expand: the monomers' atoms with the acetyl, the same HELM.
    e.selection.atoms = vec![c.residues[0]];
    e.exec(Cmd::BioExpandResidues, &ctx);
    assert!(e.error.is_none(), "{:?}", e.error);
    assert!(biopoly::chains(&e.doc).is_empty());
    assert_eq!(e.doc.analyze().formula(), f);
    assert_eq!(e.copy_as_text(Cmd::CopyHelm).unwrap(), want);
    // Contract: residues with the Ac terminus again.
    e.selection = Default::default();
    e.exec(Cmd::BioContractResidues, &ctx);
    assert!(e.error.is_none(), "{:?}", e.error);
    assert_eq!(labels(&e.doc), [["D-Ala", "Gly", "Nle"]]);
    assert_eq!(n_term(&e.doc).as_deref(), Some("Ac"));
    assert_eq!(e.copy_as_text(Cmd::CopyHelm).unwrap(), want);
    // Hide the terminal groups: the implied OH goes, the acetyl stays, the
    // molecule is the same; showing them again adds only the OH.
    e.exec(Cmd::BioTermini, &ctx);
    assert!(!e.doc.display.bio.termini);
    let c = biopoly::chains(&e.doc)[0].clone();
    assert_eq!(n_term(&e.doc).as_deref(), Some("Ac"));
    assert!(c.c_term.is_none(), "the implied OH is hidden");
    assert_eq!(crate::labels::expanded(&e.doc).analyze().formula(), f);
    assert_eq!(e.copy_as_text(Cmd::CopyHelm).unwrap(), want);
    e.exec(Cmd::BioTermini, &ctx);
    let c = biopoly::chains(&e.doc)[0].clone();
    assert_eq!(e.doc.atoms[c.c_term.unwrap()].e, "OH");
    assert_eq!(e.doc.atoms.iter().filter(|a| a.e == "Ac").count(), 1);
    assert_eq!(e.doc.analyze().formula(), f);
    // A chain contracted with hidden termini still draws the cap.
    let h = crate::helm::Helm::parse("PEPTIDE1{[ac].A.G}$$$$V2.0").unwrap();
    let hidden = biopoly::BioDisplay { termini: false, ..Default::default() };
    let d = biopoly::contracted(&h, V::ZERO, &hidden, 20.).unwrap();
    assert_eq!(n_term(&d).as_deref(), Some("Ac"));
    assert_eq!(crate::labels::expanded(&d).analyze().formula(), formula_of_helm("PEPTIDE1{[ac].A.G}$$$$V2.0"));
    // A link to the cap's own position has no residue to draw it on.
    let h = crate::helm::Helm::parse("PEPTIDE1{[ac].C.C}|PEPTIDE2{C}$PEPTIDE1,PEPTIDE2,1:R1-1:R3$$$V2.0").unwrap();
    assert!(biopoly::contracted(&h, V::ZERO, &Default::default(), 20.).is_err());
}

/// A CDXML of H-Ala-Nle-Gly-OH written by Bondpaper, with the Nle label
/// renamed to `name`, a label no library or nickname table knows: the
/// residue's node still holds its structure.
fn renamed_residue_cdxml(name: &str) -> (String, String) {
    let mut e = Editor::default();
    e.paste_text(Cmd::PasteHelm, "PEPTIDE1{A.[Nle].G}$$$$V2.0").unwrap();
    assert_eq!(labels(&e.doc), [["Ala", "Nle", "Gly"]]);
    // The text-label form (a chain in the monomer-node form names its
    // monomer in a tag, R16-1).
    let xml = crate::monomer_write::text_label_form(|| e.doc.cdxml());
    let n = xml.matches(">Nle</s>").count();
    assert_eq!(n, 1, "one Nle label text");
    (xml.replace(">Nle</s>", &format!(">{name}</s>")), e.doc.analyze().formula())
}

#[test]
fn an_unknown_residue_label_is_read_from_its_node_structure() {
    let (xml, formula) = renamed_residue_cdxml("Zqv");
    assert!(crate::nicknames::builtin("Zqv").is_none() && crate::residue_lib::monomer_of("Zqv").is_none());
    let d = Doc::parse(&xml, "cdxml").unwrap();
    assert_eq!(labels(&d), [["Ala", "Zqv", "Gly"]], "the residue stays in its chain");
    assert_eq!(d.analyze().formula(), formula, "the document keeps its formula");
    assert!(crate::labels::expanded(&d).atoms.iter().all(|a| a.e != "R"), "nothing reads as R");
    // Written back with the same structure: CDXML, CDX and .bond.
    let again = d.cdxml();
    assert!(again.contains(">Zqv</s>") && again.contains("ExternalConnectionPoint"));
    for back in [Doc::parse(&again, "cdxml").unwrap(), Doc::from_cdx(&d.to_cdx().unwrap()).unwrap()] {
        assert_eq!(labels(&back), labels(&d));
        assert_eq!(back.analyze().formula(), formula);
    }
    let bond = String::from_utf8(crate::savefmt::encode(&d, "bond", true, "").unwrap()).unwrap();
    assert!(bond.contains("label_structures"), "the .bond file carries the definition");
    // A .bond opened where the label was never read (a fresh label name
    // stands in for a fresh session) registers it from the file.
    let fresh = bond.replace("Zqv", "Zqx");
    assert!(crate::nicknames::nickname("Zqx").is_none());
    let b = Doc::parse(&fresh, "bond").unwrap();
    assert_eq!(labels(&b), [["Ala", "Zqx", "Gly"]]);
    assert_eq!(b.analyze().formula(), formula);
    // The definition is not one of the user's nicknames.
    assert!(!crate::nicknames::is_user("Zqv") && !crate::nicknames::names().iter().any(|n| n == "Zqv"));
}

#[test]
fn a_read_label_never_overrides_a_known_one() {
    // A file whose "Gly" node holds another structure: the label keeps the
    // structure this machine knows (and the file's text label stays).
    let (xml, formula) = renamed_residue_cdxml("Zqy");
    let swapped = xml.replace(">Zqy</s>", ">Ala</s>");
    let d = Doc::parse(&swapped, "cdxml").unwrap();
    assert_eq!(labels(&d), [["Ala", "Ala", "Gly"]]);
    assert_ne!(d.analyze().formula(), formula);
    assert!(crate::nickname_read::lookup("Ala").is_none());
    // Hostile .bond definitions are ignored, never a panic.
    for defs in [r#"{"Bad":"C(C"}"#, r#"{"One":"*CC"}"#, r#"{"C":"*CC*"}"#, r#"{"":"*CC*"}"#, r#"[1]"#, r#""x""#] {
        crate::nickname_read::register_from_bond(&format!(r#"{{"atoms":[],"bonds":[],"notes":[],"label_structures":{defs}}}"#));
    }
    for name in ["Bad", "One", ""] {
        assert!(crate::nickname_read::lookup(name).is_none(), "{name}");
    }
}
