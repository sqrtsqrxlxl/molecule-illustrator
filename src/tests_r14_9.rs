//! R14 wave 2: the small leftovers of the wave-1 packages.
//!
//! - A BLOB on a chain end follows the chain: an appended or prepended
//!   residue takes it over, Show Terminal Groups adds no terminus at the
//!   end it takes, layout and Biopolymer Clean Up put it beside its residue
//!   (`blob_ends`; R14-5 left it on the old end residue, so Copy As HELM
//!   failed and the formula changed).
//! - Replace Current Monomer keeps the RNA/DNA tab's phosphorothioate
//!   default in the middle of a strand, as Alt+click already did.
//! - Merge Side Chains With Residue makes a document monomer when no
//!   library monomer is the merged structure (`merge_monomer`; R14-3 could
//!   only refuse).
//! - The note about a document monomer that differs from the library's is
//!   shown when the document is opened or pasted, and crash-recovery
//!   snapshots carry document monomers and read label structures.
use crate::biopoly;
use crate::commands::Cmd;
use crate::editor::{Editor, Tool};
use crate::model::Doc;
use crate::monomer_window::Defaults;
use crate::monomers::PolymerType;
use crate::sequence::Kind;
use eframe::egui::vec2;

fn labels(d: &Doc) -> Vec<String> {
    let c = biopoly::chains(d).into_iter().next().expect("a chain");
    c.residues.iter().map(|&i| d.atoms[i].e.clone()).collect()
}
fn helm(d: &Doc) -> String {
    crate::biopolymer::helm_text(d).unwrap_or_else(|e| panic!("{e}"))
}
fn formula(d: &Doc) -> String {
    d.analyze().formula()
}
fn typed(set: usize, defaults: Option<Defaults>, text: &str) -> Editor {
    let mut e = Editor { tool: Tool::Monomer, ..Default::default() };
    e.bio.set = set;
    if let Some(d) = defaults {
        e.bio.nucleotide = d;
    }
    for c in text.chars() {
        assert!(e.hotkey_char(c), "{c}");
        assert!(e.error.is_none(), "{c}: {:?}", e.error);
    }
    e
}
/// G-A typed, then a Bead placed at the C end (R14-5's own fixture).
fn ga_bead() -> Editor {
    let mut e = typed(0, None, "GA");
    e.bio.set = 4;
    e.bio.monomer = "Bead".into();
    let mut d = e.doc.clone();
    biopoly::gesture(&e, &mut d, vec2(300., 300.));
    e.doc = d;
    e.bio.set = 0;
    e
}
/// The molecule Paste Special ▸ HELM draws for `h`.
fn pasted(h: &str) -> Doc {
    crate::residue_lib::paste(h, &Doc::default()).unwrap_or_else(|e| panic!("{h}: {e}")).0
}
fn near(d: &Doc, a: usize, b: usize) -> bool {
    (d.atoms[a].p - d.atoms[b].p).length() < biopoly::step(d) * 2.
}

// ------------------------------------------------------------- BLOB ends

#[test]
fn a_residue_appended_after_a_blob_end_takes_the_blob() {
    let mut e = ga_bead();
    assert_eq!(helm(&e.doc), "PEPTIDE1{G.A}|BLOB1{Bead}$PEPTIDE1,BLOB1,2:R2-?:?$$$V2.0");
    let ala = biopoly::chains(&e.doc)[0].residues[1];
    e.bio.cursor.set(Some(ala));
    assert!(e.hotkey_char('K'));
    assert!(e.error.is_none(), "{:?}", e.error);
    assert_eq!(labels(&e.doc), ["Gly", "Ala", "Lys"]);
    let want = "PEPTIDE1{G.A.K}|BLOB1{Bead}$PEPTIDE1,BLOB1,3:R2-?:?$$$V2.0";
    assert_eq!(helm(&e.doc), want);
    // The same molecule as that HELM pasted (before: C11H21N4O4, the Ala
    // without its OH and Lys with one).
    assert_eq!(formula(&e.doc), formula(&pasted(want)));
    assert_eq!(formula(&e.doc), "C11H21N4O3");
    let b = crate::blob::blobs(&e.doc)[0];
    let lys = biopoly::chains(&e.doc)[0].residues[2];
    assert!(e.doc.find(lys, b).is_some() && near(&e.doc, lys, b), "the box sits beside Lys");
    // Inserting in the middle leaves it where it is.
    let mut d = e.doc.clone();
    let c = biopoly::chains(&d)[0].clone();
    biopoly::insert(&mut d, &c, 1, "Ser").unwrap();
    assert_eq!(helm(&d), "PEPTIDE1{G.S.A.K}|BLOB1{Bead}$PEPTIDE1,BLOB1,4:R2-?:?$$$V2.0");
}

#[test]
fn a_residue_prepended_before_a_blob_end_takes_the_blob() {
    // A Resin on the N end of A-G-A with the terminal groups hidden.
    let mut e = typed(0, None, "AGA");
    e.exec(Cmd::BioTermini, &eframe::egui::Context::default());
    let c = biopoly::chains(&e.doc)[0].clone();
    // Without a BLOB first: a residue prepended to a chain with hidden
    // termini reads first (it read last, F.A.G.A became A.G.A.F: the new
    // atom has the highest index; the backbone bonds say the direction).
    let mut d = e.doc.clone();
    biopoly::insert(&mut d, &c, 0, "Phe").unwrap();
    assert_eq!(helm(&d), "PEPTIDE1{F.A.G.A}$$$$V2.0");
    assert_eq!(labels(&d), ["Phe", "Ala", "Gly", "Ala"]);
    let mut d = e.doc.clone();
    let b = crate::blob::add(&mut d, vec2(-50., 0.), "Resin");
    d.link(c.residues[0], b, 1);
    assert_eq!(helm(&d), "PEPTIDE1{A.G.A}|BLOB1{Resin}$PEPTIDE1,BLOB1,1:R1-?:?$$$V2.0");
    let c = biopoly::chains(&d)[0].clone();
    let new = biopoly::insert(&mut d, &c, 0, "Phe").unwrap();
    let want = "PEPTIDE1{F.A.G.A}|BLOB1{Resin}$PEPTIDE1,BLOB1,1:R1-?:?$$$V2.0";
    assert_eq!(helm(&d), want);
    let b = crate::blob::blobs(&d)[0];
    assert!(d.find(new, b).is_some() && near(&d, new, b));
    assert_eq!(formula(&d), formula(&pasted(want)));
}

#[test]
fn showing_terminal_groups_leaves_the_blob_end_alone() {
    let mut e = ga_bead();
    let (h, f) = (helm(&e.doc), formula(&e.doc));
    let ctx = eframe::egui::Context::default();
    e.exec(Cmd::BioTermini, &ctx);
    assert_eq!((helm(&e.doc), formula(&e.doc)), (h.clone(), f.clone()), "hidden");
    e.exec(Cmd::BioTermini, &ctx);
    // Before: an OH was added on Ala next to the Bead (C5H9N2O3, and Copy
    // As HELM could not tell the BLOB's point any more).
    assert_eq!((helm(&e.doc), formula(&e.doc)), (h, f), "shown again");
    assert!(!e.doc.atoms.iter().any(|a| a.e == "OH"));
    assert!(e.doc.atoms.iter().any(|a| a.e == "H"), "the N terminus is back");
    // A one-residue chain with a BLOB: the BLOB is the C end, H comes back.
    let mut d = biopoly::build(&["Ala".to_string()], vec2(0., 0.), &Default::default()).unwrap();
    let ala = biopoly::chains(&d)[0].residues[0];
    let t = biopoly::chains(&d)[0].c_term.unwrap();
    d.remove(vec![t]);
    let ala = if t < ala { ala - 1 } else { ala };
    let b = crate::blob::add(&mut d, vec2(30., 0.), "Bead");
    d.link(ala, b, 1);
    let h1 = helm(&d);
    biopoly::set_termini(&mut d, false);
    biopoly::set_termini(&mut d, true);
    assert_eq!(helm(&d), h1);
}

#[test]
fn clean_up_puts_the_blob_beside_its_residue() {
    let mut e = ga_bead();
    let b = crate::blob::blobs(&e.doc)[0];
    e.doc.atoms[b].p = vec2(900., -700.);
    e.selection.atoms = vec![biopoly::chains(&e.doc)[0].residues[0]];
    e.exec(Cmd::BioCleanUp, &eframe::egui::Context::default());
    assert!(e.error.is_none(), "{:?}", e.error);
    let ala = biopoly::chains(&e.doc)[0].residues[1];
    assert!(near(&e.doc, ala, b), "{:?} {:?}", e.doc.atoms[ala].p, e.doc.atoms[b].p);
    // A side-chain BLOB goes below its residue.
    let mut e = typed(0, None, "AKG");
    let lys = biopoly::chains(&e.doc)[0].residues[1];
    let mut d = e.doc.clone();
    let b = crate::blob::place(&mut d, Some(lys), vec2(0., 0.), "Antibody").unwrap();
    d.atoms[b].p = vec2(-500., 500.);
    e.doc = d;
    e.exec(Cmd::BioCleanUp, &eframe::egui::Context::default());
    assert!(near(&e.doc, lys, b) && e.doc.atoms[b].p.y > e.doc.atoms[lys].p.y);
}

// ------------------------------------------------ phosphorothioate default

#[test]
fn replace_current_monomer_keeps_the_phosphorothioate_default() {
    let mut defaults = Defaults::default();
    defaults.set(Kind::Rna, crate::monomers::global().find(PolymerType::Rna, "sP").unwrap()).unwrap();
    let mut e = typed(1, Some(defaults), "ACU");
    assert_eq!(labels(&e.doc), ["rA", "sRNAC", "sRNAU"]);
    e.bio.monomer = "G".into();
    e.selection.atoms = vec![biopoly::chains(&e.doc)[0].residues[1]];
    e.bio_replace();
    assert!(e.error.is_none(), "{:?}", e.error);
    // Before: RNAG, the plain phosphate.
    assert_eq!(labels(&e.doc), ["rA", "sRNAG", "sRNAU"]);
    assert_eq!(helm(&e.doc), "RNA1{R(A)[sP].R(G)[sP].R(U)}$$$$V2.0");
    // The first residue stays a nucleoside (its 5' end has no phosphate).
    e.selection.atoms = vec![biopoly::chains(&e.doc)[0].residues[0]];
    e.bio_replace();
    assert_eq!(labels(&e.doc), ["rG", "sRNAG", "sRNAU"]);
    assert_eq!(helm(&e.doc), "RNA1{R(G)[sP].R(G)[sP].R(U)}$$$$V2.0");
    // A peptide replace is unchanged.
    let mut e = typed(0, None, "AGA");
    e.bio.monomer = "W".into();
    e.selection.atoms = vec![biopoly::chains(&e.doc)[0].residues[1]];
    e.bio_replace();
    assert_eq!(labels(&e.doc), ["Ala", "Trp", "Ala"]);
}

// ----------------------------------------- merge into a document monomer

/// H-Ala-Lys-Gly-OH with a methyl drawn on the Lys side chain (Nε-methyl
/// lysine, which the built-in set does not have).
pub(crate) fn methyl_lysine() -> (Editor, usize) {
    let mut e = typed(0, None, "AKG");
    let lys = biopoly::chains(&e.doc)[0].residues[1];
    let p = e.doc.atoms[lys].p + vec2(0., 30.);
    let m = e.doc.add(p, "C");
    e.doc.link(lys, m, 1);
    (e, lys)
}

#[test]
fn merging_a_side_chain_no_library_has_makes_a_document_monomer() {
    crate::monomer_libs::reset_test_state();
    let (mut e, lys) = methyl_lysine();
    let f = formula(&e.doc);
    assert_eq!(f, "C12H24N4O4");
    e.selection.atoms = vec![lys];
    e.bio_merge();
    assert!(e.error.is_none(), "{:?}", e.error);
    assert_eq!(labels(&e.doc), ["Ala", "Lys1", "Gly"]);
    assert!(e.status.contains("Lys1, a new monomer of this document"), "{}", e.status);
    assert!(crate::merge_monomer::is_document("Lys1"));
    let m = crate::residue_lib::monomer_of("Lys1").expect("a library monomer");
    assert_eq!((m.natural.as_str(), m.polymer), ("K", PolymerType::Peptide));
    // The same molecule, one residue more compact.
    assert_eq!(formula(&e.doc), f);
    assert_eq!(e.doc.atoms.len(), 5, "three residues and two termini");
    let h = helm(&e.doc);
    assert_eq!(h, "PEPTIDE1{A.[Lys1].G}$$$$V2.0");
    assert_eq!(crate::helm_read::natural_analog_of(&e.doc).unwrap(), "PEPTIDE1{A.K.G}$$$$V2.0");
    // Expand Residues draws it; Contract gives the residue back.
    let mut x = e.doc.clone();
    let c = biopoly::chains(&x)[0].clone();
    biopoly::expand(&mut x, &c).unwrap();
    assert_eq!(formula(&x), f);
    biopoly::contract(&mut x, &[]).unwrap();
    assert_eq!(labels(&x), ["Ala", "Lys1", "Gly"]);
    // The document carries it: it reads back on a machine without it.
    let d = e.doc.clone();
    let cdxml = d.cdxml();
    // (R15-2: carried on the residue node in ChemDraw's monomer form.)
    assert!(!cdxml.contains("BondpaperMonomers") && cdxml.contains(r#"NodeType="Monomer""#) && cdxml.contains("Lys1"));
    let cdx = d.to_cdx().unwrap();
    let bond = String::from_utf8(crate::savefmt::encode(&d, "bond", true, "").unwrap()).unwrap();
    for (what, read) in [
        ("cdxml", Box::new(|| Doc::parse(&cdxml, "cdxml").unwrap()) as Box<dyn Fn() -> Doc>),
        ("cdx", Box::new(|| Doc::from_cdx(&cdx).unwrap())),
        ("bond", Box::new(|| Doc::parse(&bond, "bond").unwrap())),
    ] {
        crate::monomer_libs::reset_test_state();
        assert!(crate::residue_lib::monomer_of("Lys1").is_none());
        let back = read();
        assert_eq!(labels(&back), ["Ala", "Lys1", "Gly"], "{what}");
        assert_eq!(formula(&back), f, "{what}");
        assert_eq!(helm(&back), h, "{what}");
    }
    // A second merge of the same kind gets the next free symbol.
    let (mut e2, lys2) = methyl_lysine();
    let ethyl = e2.doc.atoms.len() - 1;
    let p = e2.doc.atoms[ethyl].p + vec2(26., 0.);
    let c2 = e2.doc.add(p, "C");
    e2.doc.link(ethyl, c2, 1);
    e2.selection.atoms = vec![lys2];
    e2.bio_merge();
    assert!(e2.error.is_none(), "{:?}", e2.error);
    assert_eq!(labels(&e2.doc), ["Ala", "Lys2", "Gly"]);
    // Asp + N is still the library's Asn.
    let mut e3 = typed(0, None, "ADG");
    let asp = biopoly::chains(&e3.doc)[0].residues[1];
    let p = e3.doc.atoms[asp].p + vec2(0., 30.);
    let n = e3.doc.add(p, "N");
    e3.doc.link(asp, n, 1);
    e3.selection.atoms = vec![asp];
    e3.bio_merge();
    assert_eq!(labels(&e3.doc), ["Ala", "Asn", "Gly"]);
    assert!(!e3.status.contains("new monomer"), "{}", e3.status);
    crate::monomer_libs::reset_test_state();
}

// ---------------------------------------------- open notes and recovery

fn scratch(name: &str) -> std::path::PathBuf {
    let dir = std::env::temp_dir().join(format!("bondpaper-r14-9-{}-{name}", std::process::id()));
    let _ = std::fs::remove_dir_all(&dir);
    std::fs::create_dir_all(&dir).unwrap();
    dir
}

#[test]
fn a_conflicting_document_monomer_is_reported_on_open_and_paste() {
    crate::monomer_libs::reset_test_state();
    // A document monomer named K whose structure is not the library's K.
    let (mut e, lys) = methyl_lysine();
    e.selection.atoms = vec![lys];
    e.bio_merge();
    let mut entry = crate::monomer_libs::documents().into_iter().next().expect("a document monomer");
    entry.symbol = "K".into();
    let json = serde_json::to_string(&vec![entry]).unwrap();
    let xml = format!(
        r#"<?xml version="1.0" encoding="UTF-8" ?><CDXML BondpaperMonomers="{}"><page id="1"><fragment id="2"><n id="3" p="10 10"/></fragment></page></CDXML>"#,
        crate::files::escape(&json)
    );
    let dir = scratch("note");
    let p = dir.join("Other K.cdxml");
    std::fs::write(&p, &xml).unwrap();
    let mut e = Editor::default();
    e.load(p).unwrap();
    assert!(e.status.starts_with("Opened Other K.cdxml · "), "{}", e.status);
    assert!(e.status.contains("monomer K differs"), "{}", e.status);
    // The library's K is kept.
    assert_eq!(crate::residue_lib::monomer_of("Lys").map(|m| m.symbol.as_str()), Some("K"));
    // Pasting the same text (into a drawing, so no settings question)
    // says so too, once.
    let mut e = Editor::default();
    e.doc.add(vec2(-100., 0.), "N");
    e.paste_incoming(Some(crate::clipboard::Incoming::Text(xml.clone()))).unwrap();
    assert!(e.status.starts_with("Pasted"), "{}", e.status);
    assert_eq!(e.status.matches("monomer K differs").count(), 1, "{}", e.status);
    // A document without monomers gets no note.
    let p = dir.join("Plain.cdxml");
    std::fs::write(&p, Doc::default().cdxml()).unwrap();
    let mut e = Editor::default();
    e.load(p).unwrap();
    assert_eq!(e.status, "Opened Plain.cdxml");
    let _ = std::fs::remove_dir_all(&dir);
    crate::monomer_libs::reset_test_state();
}

#[test]
fn recovery_snapshots_carry_document_monomers_and_label_structures() {
    crate::monomer_libs::reset_test_state();
    let (mut e, lys) = methyl_lysine();
    e.selection.atoms = vec![lys];
    e.bio_merge();
    let f = formula(&e.doc);
    let dir = scratch("recover");
    let dead = 4_000_000_091;
    crate::prefs::write_snapshot(&dir, dead, 1, &e).unwrap();
    let text = std::fs::read_to_string(dir.join(format!("{dead}-1.bondrec"))).unwrap();
    assert!(text.contains("Lys1") && text.contains("\"monomers\""));
    // A fresh session: the document library is empty.
    crate::monomer_libs::reset_test_state();
    assert!(crate::residue_lib::monomer_of("Lys1").is_none());
    let back = crate::prefs::recover_from(&dir, std::process::id());
    assert_eq!(back.len(), 1);
    assert_eq!(labels(&back[0].doc), ["Ala", "Lys1", "Gly"]);
    assert_eq!(formula(&back[0].doc), f);
    assert!(crate::residue_lib::monomer_of("Lys1").is_some());
    // A residue read from its node's structure (R14-0) keeps it too.
    let mut x = Editor::default();
    x.paste_text(Cmd::PasteHelm, "PEPTIDE1{A.[Nle].G}$$$$V2.0").unwrap();
    let xml = crate::monomer_write::text_label_form(|| x.doc.cdxml()).replace(">Nle</s>", ">Zqr</s>");
    let read = Doc::parse(&xml, "cdxml").unwrap();
    assert_eq!(labels(&read), ["Ala", "Zqr", "Gly"]);
    let x = Editor { doc: read, ..Default::default() };
    crate::prefs::write_snapshot(&dir, dead, 2, &x).unwrap();
    let text = std::fs::read_to_string(dir.join(format!("{dead}-2.bondrec"))).unwrap();
    assert!(text.contains("label_structures") && text.contains("Zqr"));
    let back = crate::prefs::recover_from(&dir, std::process::id());
    assert_eq!(back.len(), 1);
    assert_eq!(formula(&back[0].doc), formula(&x.doc));
    // An old snapshot without the new field still reads.
    let old = r#"{"path":null,"source":null,"doc":{}}"#;
    assert!(serde_json::from_str::<crate::prefs::Snapshot>(old).is_ok() || serde_json::from_str::<crate::prefs::Snapshot>(&old.replace("{}", &serde_json::to_string(&Doc::default()).unwrap())).is_ok());
    let _ = std::fs::remove_dir_all(&dir);
    crate::monomer_libs::reset_test_state();
}

/// The second link of a doubly joined pair (R14-3) survives Bondpaper's
/// own CDX as well as CDXML and .bond (wave 1 thought CDX dropped it).
#[test]
fn a_cyclic_dipeptide_survives_cdx() {
    let h = "PEPTIDE1{A.G}$PEPTIDE1,PEPTIDE1,1:R1-2:R2$$$V2.0";
    let d = pasted(h);
    let back = Doc::from_cdx(&d.to_cdx().unwrap()).unwrap();
    assert_eq!(formula(&back), "C5H8N2O2");
    assert_eq!(helm(&back), h);
}

/// Files for the lead's round-14 ChemDraw check (ignored): each drawing as
/// CDXML and CDX in `BONDPAPER_CHECK_DIR` (or the temp folder), plus
/// `r14_check.txt` with its formula and Copy As HELM text. The lead's
/// checklist is in docs/dev/chemdraw_check.md (round 14).
#[test]
#[ignore]
fn write_r14_check_files() {
    crate::monomer_libs::reset_test_state();
    let out = std::env::var("BONDPAPER_CHECK_DIR").map(std::path::PathBuf::from).unwrap_or_else(|_| std::env::temp_dir());
    std::fs::create_dir_all(&out).unwrap();
    let mut files: Vec<(&str, Doc, &str)> = vec![];
    for (name, h, what) in [
        ("r14_ac_peptide", "PEPTIDE1{[ac].A.G}$$$$V2.0", "N-acetyl cap as the Ac terminus (R14-0)"),
        ("r14_rna_contracted", "RNA1{R(A)P.R(C)P.R(G)}$$$$V2.0", "RNA HELM pasted as a contracted strand (R14-3)"),
        ("r14_repeat", "PEPTIDE1{(A.G)'3'}$$$$V2.0", "repeat written out (R14-3)"),
        ("r14_unknown_monomer", "PEPTIDE1{A.?.G}$$$$V2.0", "? as an unknown residue, left out of the formula (R14-3)"),
        ("r14_cyclic_dipeptide", "PEPTIDE1{A.G}$PEPTIDE1,PEPTIDE1,1:R1-2:R2$$$V2.0", "second link in private BondpaperAlsoPoints: ChemDraw is expected to see one bond (R14-3)"),
        ("r14_ke_bicycle", "PEPTIDE1{K.A.A.E}$PEPTIDE1,PEPTIDE1,1:R1-4:R2|PEPTIDE1,PEPTIDE1,1:R3-4:R3$$$V2.0", "bicyclic K-E peptide (R14-3)"),
        ("r14_ga_bead", "PEPTIDE1{G.A}|BLOB1{Bead}$PEPTIDE1,BLOB1,2:R2-?:?$$$V2.0", "BLOB at the C end, GenericNickname + private BondpaperBlob (R14-5)"),
    ] {
        files.push((name, pasted(h), what));
    }
    let thio = crate::model::Doc::from_smiles("NC1CSCSCSCC(NC(=O)CNC1=O)C(=O)O").unwrap();
    files.push(("r14_thioether_bridge", thio, "Cys-S-CH2-S-CH2-S-Cys drawn as atoms: Copy As HELM gives a CHEM linker (R14-3)"));
    let mut defaults = Defaults::default();
    defaults.set(Kind::Rna, crate::monomers::global().find(PolymerType::Rna, "mR").unwrap()).unwrap();
    files.push(("r14_ome_rna_typed", typed(1, Some(defaults), "ACG").doc, "ACG typed with the sugar default mR (R14-5)"));
    let mut defaults = Defaults::default();
    defaults.set(Kind::Rna, crate::monomers::global().find(PolymerType::Rna, "sP").unwrap()).unwrap();
    files.push(("r14_ps_rna_typed", typed(1, Some(defaults), "ACU").doc, "ACU typed with the phosphate default sP: rA, sRNAC, sRNAU (R14-5)"));
    let (mut e, lys) = methyl_lysine();
    e.selection.atoms = vec![lys];
    e.bio_merge();
    files.push(("r14_merged_document_monomer", e.doc.clone(), "Lys with an N-methyl merged into the document monomer Lys1, carried in private BondpaperMonomers (wave 2)"));
    let mut x = Editor::default();
    x.paste_text(Cmd::PasteHelm, "PEPTIDE1{A.[Nle].G}$$$$V2.0").unwrap();
    let read = Doc::parse(&x.doc.cdxml().replace(">Nle</s>", ">Zqv</s>"), "cdxml").unwrap();
    files.push(("r14_unknown_label_resave", read, "Bondpaper's resave of a file whose residue label Zqv it did not know (R14-0)"));
    let mut txt = String::from("file\tformula\tCopy As HELM\twhat to look at\n");
    for (name, d, what) in &files {
        std::fs::write(out.join(format!("{name}.cdxml")), crate::savefmt::encode(d, "cdxml", true, "").unwrap()).unwrap();
        std::fs::write(out.join(format!("{name}.cdx")), crate::savefmt::encode(d, "cdx", true, "").unwrap()).unwrap();
        let h = crate::biopolymer::helm_text(d).unwrap_or_else(|e| format!("({e})"));
        txt += &format!("{name}\t{}\t{h}\t{what}\n", formula(d));
    }
    std::fs::write(out.join("r14_check.txt"), &txt).unwrap();
    println!("{txt}");
    crate::monomer_libs::reset_test_state();
}
/// Found by the wave-2 fuzz: a BLOB at a chain end is not a side chain, so
/// Merge Side Chains works on that end residue (it said more than one bond
/// joined atoms to it), and an atom drawn on an end residue whose end a
/// BLOB takes no longer reads as the end's OH (Copy As HELM gave
/// `PEPTIDE1{A.K}|BLOB1{Resin}$…2:R2…`, one O short of the drawing).
#[test]
fn an_end_blob_is_no_side_chain() {
    crate::monomer_libs::reset_test_state();
    for (el, f) in [("C", "C10H20N3O2"), ("O", "C9H18N3O3")] {
        let mut e = typed(0, None, "AK");
        e.bio.set = 4;
        e.bio.monomer = "Resin".into();
        e.bio.cursor.set(Some(biopoly::chains(&e.doc)[0].residues[1]));
        let mut d = e.doc.clone();
        biopoly::gesture(&e, &mut d, vec2(50., 80.));
        e.doc = d;
        e.bio.set = 0;
        let lys = biopoly::chains(&e.doc)[0].residues[1];
        let p = e.doc.atoms[lys].p + vec2(0., 26.);
        let m = e.doc.add(p, el);
        e.doc.link(lys, m, 1);
        assert_eq!(formula(&e.doc), f);
        let err = crate::biopolymer::helm_text(&e.doc).unwrap_err();
        assert!(el == "C" || err.contains("a BLOB and drawn atoms"), "{err}");
        assert_eq!(crate::bio_display::side_atoms(&e.doc, lys).unwrap(), vec![m]);
        e.selection.atoms = vec![lys];
        e.bio_merge();
        assert!(e.error.is_none(), "{el}: {:?}", e.error);
        assert_eq!(formula(&e.doc), f, "{el}");
        let h = helm(&e.doc);
        assert!(h.ends_with("|BLOB1{Resin}$PEPTIDE1,BLOB1,2:R2-?:?$$$V2.0"), "{h}");
        assert_eq!(formula(&pasted(&h)), f, "{h}");
    }
    // A BLOB on a drawn side chain is not merged away.
    let mut e = typed(0, None, "AKG");
    let lys = biopoly::chains(&e.doc)[0].residues[1];
    let p = e.doc.atoms[lys].p + vec2(0., 26.);
    let m = e.doc.add(p, "C");
    e.doc.link(lys, m, 1);
    let b = crate::blob::add(&mut e.doc, p + vec2(0., 30.), "Bead");
    e.doc.link(m, b, 1);
    assert!(crate::bio_display::side_atoms(&e.doc, lys).unwrap_err().contains("BLOB"));
    crate::monomer_libs::reset_test_state();
}
