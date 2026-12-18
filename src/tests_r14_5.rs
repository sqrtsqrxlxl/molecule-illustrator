//! R14-5: Monomers window completeness.
//!
//! - The Peptide tab's L/D and α/β/γ filters.
//! - The RNA/DNA tabs' default sugar, base and phosphate (Shift+click),
//!   used by typed and placed nucleotides.
//! - BLOB monomers: the BLOB tab, a BLOB placed at a chain end, Copy As
//!   HELM `BLOB1{…}`, the formula leaves it out with a note, and it
//!   survives CDXML, CDX, .bond and Paste Special ▸ HELM.
use crate::biopoly;
use crate::commands::Cmd;
use crate::editor::{Editor, Tool};
use crate::model::Doc;
use crate::monomer_window::{palette, BackboneFilter, Defaults, StereoFilter};
use crate::monomers::{Library, PolymerType};
use crate::sequence::Kind;
use eframe::egui::vec2;

fn symbols(v: &[&crate::monomers::Monomer]) -> Vec<String> {
    v.iter().map(|m| m.symbol.clone()).collect()
}
fn labels(d: &Doc) -> Vec<String> {
    let c = biopoly::chains(d).into_iter().next().expect("a chain");
    c.residues.iter().map(|&i| d.atoms[i].e.clone()).collect()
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
fn helm(e: &Editor) -> String {
    e.copy_as_text(Cmd::CopyHelm).unwrap_or_else(|err| panic!("{err}"))
}
fn formula_of_helm(h: &str) -> String {
    crate::helm_build::structure(h, crate::monomers::global()).unwrap_or_else(|e| panic!("{h}: {e}")).analyze().formula()
}
fn mono(sym: &str, polymer: PolymerType) -> &'static crate::monomers::Monomer {
    crate::monomers::global().find(polymer, sym).unwrap_or_else(|| panic!("{sym}"))
}

// ------------------------------------------------------------------ filters

#[test]
fn peptide_filters_reduce_the_list() {
    let lib = crate::monomers::global();
    let all = palette(lib, PolymerType::Peptide, "", StereoFilter::All, BackboneFilter::All, usize::MAX);
    let l = palette(lib, PolymerType::Peptide, "", StereoFilter::L, BackboneFilter::All, usize::MAX);
    let d = palette(lib, PolymerType::Peptide, "", StereoFilter::D, BackboneFilter::All, usize::MAX);
    let alpha = palette(lib, PolymerType::Peptide, "", StereoFilter::All, BackboneFilter::Alpha, usize::MAX);
    let beta = palette(lib, PolymerType::Peptide, "", StereoFilter::All, BackboneFilter::Beta, usize::MAX);
    // The built-in set: 19 chiral natural L forms and Nle; their 19 D forms;
    // Gly, Aib and the two caps are neither.
    assert_eq!(l.len(), 20, "{:?}", symbols(&l));
    assert_eq!(d.len(), 19, "{:?}", symbols(&d));
    assert_eq!(all.len(), l.len() + d.len() + 4);
    assert!(symbols(&l).contains(&"A".to_string()) && !symbols(&l).contains(&"dA".to_string()));
    assert!(symbols(&d).contains(&"dA".to_string()) && !symbols(&d).contains(&"A".to_string()));
    assert!(!symbols(&l).contains(&"G".to_string()) && !symbols(&d).contains(&"G".to_string()));
    // Every amino acid is α; the caps are not; nothing built in is β.
    assert_eq!(alpha.len(), all.len() - 2);
    assert!(beta.is_empty());
    // The filters work with the search: "Ala" finds L-Ala only under L.
    let ala = palette(lib, PolymerType::Peptide, "ala", StereoFilter::L, BackboneFilter::Alpha, usize::MAX);
    assert!(symbols(&ala).contains(&"A".to_string()) && !symbols(&ala).contains(&"dA".to_string()));
    // Other tabs are not filtered.
    let rna = palette(lib, PolymerType::Rna, "", StereoFilter::D, BackboneFilter::Beta, usize::MAX);
    assert_eq!(rna.len(), palette(lib, PolymerType::Rna, "", StereoFilter::All, BackboneFilter::All, usize::MAX).len());
    assert!(rna.len() >= 9);
}

#[test]
fn filters_use_library_metadata_and_else_the_structure() {
    let mut lib = Library::built_in();
    // Hand-written entries: one with the library's own types, one without
    // (a β-amino acid: three bonds between its R1 and R2 atoms) and one
    // γ-amino acid without them.
    let json = r#"[
      {"symbol": "Xb", "polymerType": "PEPTIDE", "monomerType": "Backbone", "smiles": "[*:1]N[C@@H](C)CC(=O)[*:2]",
       "stereoType": "D", "topologyType": "beta",
       "rgroups": [{"label": "R1", "capGroupName": "H"}, {"label": "R2", "capGroupName": "OH"}]},
      {"symbol": "bAx", "polymerType": "PEPTIDE", "monomerType": "Backbone", "smiles": "[*:1]NCCC(=O)[*:2]",
       "rgroups": [{"label": "R1", "capGroupName": "H"}, {"label": "R2", "capGroupName": "OH"}]},
      {"symbol": "gAx", "polymerType": "PEPTIDE", "monomerType": "Backbone", "smiles": "[*:1]NCCCC(=O)[*:2]",
       "rgroups": [{"label": "R1", "capGroupName": "H"}, {"label": "R2", "capGroupName": "OH"}]},
      {"symbol": "Bead2", "polymerType": "BLOB", "monomerType": "Unspecified", "name": "Glass bead", "smiles": ""}
    ]"#;
    assert_eq!(lib.load_json(json, "test"), 4, "{:?}", lib.skipped);
    let beta = palette(&lib, PolymerType::Peptide, "", StereoFilter::All, BackboneFilter::Beta, usize::MAX);
    assert_eq!(symbols(&beta), ["Xb", "bAx"]);
    let gamma = palette(&lib, PolymerType::Peptide, "", StereoFilter::All, BackboneFilter::Gamma, usize::MAX);
    assert_eq!(symbols(&gamma), ["gAx"]);
    let d = palette(&lib, PolymerType::Peptide, "", StereoFilter::D, BackboneFilter::Beta, usize::MAX);
    assert_eq!(symbols(&d), ["Xb"]);
    // The BLOB is listed on the BLOB tab, with no structure.
    let blobs = palette(&lib, PolymerType::Blob, "", StereoFilter::All, BackboneFilter::All, usize::MAX);
    assert!(symbols(&blobs).contains(&"Bead2".to_string()));
    let b = lib.find(PolymerType::Blob, "Bead2").unwrap();
    assert_eq!(b.name, "Glass bead");
    assert!(b.build().is_err());
    // The recognition index skips BLOBs.
    assert!(crate::helm_read::Index::new(&lib).failed.is_empty());
}

/// ChemDraw's installed libraries (skipped when not installed): the L, D
/// and other monomers make up the whole list, and β exists.
#[test]
fn filters_on_the_installed_libraries() {
    let dirs = crate::monomers::chemdraw_dirs();
    if dirs.is_empty() {
        return;
    }
    let mut lib = Library::built_in();
    for d in &dirs {
        lib.load_dir(d);
    }
    let n = |s, b| palette(&lib, PolymerType::Peptide, "", s, b, usize::MAX).len();
    let all = n(StereoFilter::All, BackboneFilter::All);
    let (l, d) = (n(StereoFilter::L, BackboneFilter::All), n(StereoFilter::D, BackboneFilter::All));
    let undetermined = palette(&lib, PolymerType::Peptide, "", StereoFilter::All, BackboneFilter::All, usize::MAX)
        .iter()
        .filter(|m| crate::monomer_window::stereo_of(m) == "undetermined")
        .count();
    assert_eq!(l + d + undetermined, all);
    assert!(l > 100 && d > 100, "{l} L, {d} D of {all}");
    let beta = n(StereoFilter::All, BackboneFilter::Beta);
    assert!(beta > 10 && beta < all, "{beta} β of {all}");
    assert!(n(StereoFilter::D, BackboneFilter::Beta) <= beta);
    let blobs = palette(&lib, PolymerType::Blob, "", StereoFilter::All, BackboneFilter::All, usize::MAX);
    assert!(blobs.len() > crate::monomers::Library::built_in().monomers.iter().filter(|m| m.polymer == PolymerType::Blob).count());
}

// ---------------------------------------------------------- RNA defaults

#[test]
fn typed_rna_uses_the_default_sugar() {
    // The acceptance criterion: sugar mR, typed ACG.
    let mut defaults = Defaults::default();
    defaults.set(Kind::Rna, mono("mR", PolymerType::Rna)).unwrap();
    let e = typed(1, Some(defaults), "ACG");
    assert_eq!(labels(&e.doc), ["mA", "OMeRNAC", "OMeRNAG"]);
    let h = helm(&e);
    assert_eq!(h, "RNA1{[mR](A)P.[mR](C)P.[mR](G)}$$$$V2.0");
    // The same molecule as the HELM build.
    assert_eq!(crate::labels::expanded(&e.doc).analyze().formula(), formula_of_helm(&h));
    // Without a default the strand is plain RNA, as before.
    assert_eq!(helm(&typed(1, None, "ACG")), "RNA1{R(A)P.R(C)P.R(G)}$$$$V2.0");
    assert_eq!(helm(&typed(2, None, "ACG")), "RNA1{[dR](A)P.[dR](C)P.[dR](G)}$$$$V2.0");
}

#[test]
fn shift_click_sets_the_default_parts() {
    let mut d = Defaults::default();
    assert_eq!(d.rna, crate::monomer_window::Parts::new("R", "A", "P"));
    assert_eq!(d.dna, crate::monomer_window::Parts::new("dR", "A", "P"));
    // A phosphorothioate default.
    assert_eq!(d.set(Kind::Rna, mono("sP", PolymerType::Rna)).unwrap(), "Default phosphate: sP");
    let e = typed(1, Some(d.clone()), "ACU");
    assert_eq!(labels(&e.doc), ["rA", "sRNAC", "sRNAU"]);
    let h = helm(&e);
    assert_eq!(h, "RNA1{R(A)[sP].R(C)[sP].R(U)}$$$$V2.0");
    assert_eq!(crate::labels::expanded(&e.doc).analyze().formula(), formula_of_helm(&h));
    // A base default: the Monomer tool places it.
    assert_eq!(d.set(Kind::Rna, mono("G", PolymerType::Rna)).unwrap(), "Default base: G");
    // The DNA tab keeps its own defaults. R15-3: uracil can be the DNA
    // default too (ChemDraw offers every library part; the residue is made
    // from dR, U and P since the nickname table has no DNAU), so this no
    // longer fails; the tab's own default is untouched by the RNA one.
    assert_eq!(d.dna.base, "A");
    let mut dna = d.clone();
    assert!(dna.set(Kind::Dna, mono("U", PolymerType::Rna)).is_ok());
    assert_eq!(dna.dna.base, "U");
    assert!(d.set(Kind::Rna, mono("A", PolymerType::Peptide)).is_err());
    // Placing with the tool: a click on the empty drawing starts a strand
    // with the default nucleotide; the next click extends it.
    let mut e = Editor { tool: Tool::Monomer, ..Default::default() };
    e.bio.set = 1;
    e.bio.nucleotide = d;
    e.bio.monomer = "mR".into(); // a sugar clicked in the list
    for x in [0., 40.] {
        let mut doc = e.doc.clone();
        biopoly::gesture(&e, &mut doc, vec2(x, 0.));
        e.doc = doc;
    }
    assert_eq!(labels(&e.doc), ["mG", "sOMeRNAG"]);
    assert_eq!(helm(&e), "RNA1{[mR](G)[sP].[mR](G)}$$$$V2.0");
    // Shift+click from the window itself goes through the same `set`.
    assert!(e.bio.label_for(false).is_some_and(|l| l == "sOMeRNAG"));
}

#[test]
fn typed_letters_outside_the_set_are_refused() {
    let mut e = Editor { tool: Tool::Monomer, ..Default::default() };
    e.bio.set = 2;
    assert!(e.hotkey_char('U'));
    assert!(e.error.take().is_some_and(|m| m.contains("DNA base")));
    e.bio.set = 1;
    assert!(e.hotkey_char('T'));
    assert!(e.error.take().is_some_and(|m| m.contains("RNA base")));
    // The BLOB tab has no one-letter codes.
    e.bio.set = 4;
    assert_eq!(e.bio.polymer(), PolymerType::Blob);
    assert!(e.hotkey_char('A'));
    assert!(e.error.take().is_some_and(|m| m.contains("BLOB")));
    assert!(e.doc.atoms.is_empty());
}

// --------------------------------------------------------------------- BLOB

/// G-A typed on the Peptide tab, then a Bead placed with the BLOB tab at
/// the insertion point (the last residue).
fn ga_bead() -> Editor {
    let mut e = typed(0, None, "GA");
    e.bio.set = 4;
    e.bio.monomer = "Bead".into();
    assert!(e.bio.label().is_none());
    let mut d = e.doc.clone();
    biopoly::gesture(&e, &mut d, vec2(300., 300.));
    e.doc = d;
    e
}

#[test]
fn a_blob_at_the_chain_end_copies_as_blob_helm() {
    let e = ga_bead();
    let b = crate::blob::blobs(&e.doc);
    assert_eq!(b.len(), 1);
    assert_eq!(e.doc.atoms[b[0]].e, "Bead");
    assert!(e.doc.atoms[b[0]].label_fmt.plain);
    // It took the C-terminus label's place and is bonded to Ala.
    let c = biopoly::chains(&e.doc)[0].clone();
    assert!(c.c_term.is_none());
    assert!(e.doc.find(*c.residues.last().unwrap(), b[0]).is_some());
    let h = helm(&e);
    assert_eq!(h, "PEPTIDE1{G.A}|BLOB1{Bead}$PEPTIDE1,BLOB1,2:R2-?:?$$$V2.0");
    assert!(crate::helm::Helm::parse(&h).is_ok());
    // Natural analog keeps the BLOB.
    assert_eq!(e.copy_as_text(Cmd::CopyHelmNatural).unwrap(), h);
    // The formula leaves the BLOB out and says so: H-Gly-Ala- without the
    // C-terminal OH the BLOB replaces, the same as the expanded drawing.
    assert_eq!(e.doc.analyze().formula(), "C5H9N2O2");
    let mut x = ga_bead();
    x.selection.atoms = vec![biopoly::chains(&x.doc)[0].residues[0]];
    x.bio_expand();
    assert!(x.error.is_none() && biopoly::chains(&x.doc).is_empty());
    assert_eq!(crate::blob::blobs(&x.doc).len(), 1);
    assert_eq!(x.doc.analyze().formula(), "C5H9N2O2");
    assert_eq!(crate::blob::formula_note(&e.doc).as_deref(), Some("BLOB Bead not in the formula"));
    assert!(crate::blob::marks(&e.doc).len() == 1);
    // The insertion point is gone: the chain ends in the BLOB.
    assert!(e.bio.cursor.get().is_none());
}

#[test]
fn blobs_survive_cdxml_cdx_bond_and_paste() {
    let e = ga_bead();
    let want = helm(&e);
    let d = &e.doc;
    for (what, back) in [
        ("cdxml", Doc::parse(&d.cdxml(), "cdxml").unwrap()),
        ("cdx", Doc::from_cdx(&d.to_cdx().unwrap()).unwrap()),
        ("bond", Doc::parse(&serde_json::to_string(d).unwrap(), "bond").unwrap()),
    ] {
        assert_eq!(crate::blob::blobs(&back).len(), 1, "{what}");
        assert_eq!(crate::biopolymer::helm_text(&back).unwrap(), want, "{what}");
        assert_eq!(back.analyze().formula(), d.analyze().formula(), "{what}");
    }
    // (R15-2: ChemDraw's own form, fixture 43, in place of the private
    // `BondpaperBlob="yes"`, which is still read.)
    assert!(d.cdxml().contains(r#"NodeType="Monomer" ExternalConnectionType="Residue""#) && !d.cdxml().contains("BondpaperBlob"));
    let old = d.cdxml().replace(r#"NodeType="Monomer" ExternalConnectionType="Residue""#, r#"NodeType="GenericNickname" GenericNickname="Bead" BondpaperBlob="yes""#);
    assert_eq!(crate::blob::blobs(&Doc::parse(&old, "cdxml").unwrap()).len(), 1);
    // A plain-text label with a library BLOB's name, written without the
    // marker (as another program may resave it), still reads as a BLOB.
    let xml = d.cdxml().replace(r#"NodeType="Monomer" ExternalConnectionType="Residue""#, r#"NodeType="GenericNickname" GenericNickname="Bead""#);
    let back = Doc::parse(&xml, "cdxml").unwrap();
    assert_eq!(crate::blob::blobs(&back).len(), 1);
    // Paste Special ▸ HELM draws it again: the same HELM and formula.
    let (p, residues) = crate::residue_lib::paste(&want, &Doc::default()).unwrap();
    assert!(residues);
    assert_eq!(crate::blob::blobs(&p).len(), 1);
    assert_eq!(crate::biopolymer::helm_text(&p).unwrap(), want);
    assert_eq!(p.analyze().formula(), d.analyze().formula());
}

#[test]
fn blob_on_a_side_chain_at_the_n_end_and_alone() {
    // On the free side chain of Lys in the middle of a chain.
    let mut e = typed(0, None, "AKG");
    let c = biopoly::chains(&e.doc)[0].clone();
    let lys = c.residues[1];
    let mut d = e.doc.clone();
    let b = crate::blob::place(&mut d, Some(lys), vec2(0., 0.), "Antibody").unwrap();
    assert!(d.find(lys, b).is_some());
    e.doc = d;
    assert_eq!(helm(&e), "PEPTIDE1{A.K.G}|BLOB1{Antibody}$PEPTIDE1,BLOB1,2:R3-?:?$$$V2.0");
    // A second BLOB on the same residue is refused.
    let mut d = e.doc.clone();
    assert!(crate::blob::place(&mut d, Some(lys), vec2(0., 0.), "Bead").is_err());
    // Gly in the middle has no side chain: refused.
    let mut e = typed(0, None, "AGA");
    let g = biopoly::chains(&e.doc)[0].residues[1];
    let mut d = e.doc.clone();
    assert!(crate::blob::place(&mut d, Some(g), vec2(0., 0.), "Bead").is_err());
    // With the termini hidden, a BLOB bonded to the first residue is at R1.
    e.exec(Cmd::BioTermini, &eframe::egui::Context::default());
    let c = biopoly::chains(&e.doc)[0].clone();
    assert!(c.n_term.is_none());
    let mut d = e.doc.clone();
    let b = crate::blob::add(&mut d, vec2(-50., 0.), "Resin");
    d.link(c.residues[0], b, 1);
    e.doc = d;
    assert_eq!(helm(&e), "PEPTIDE1{A.G.A}|BLOB1{Resin}$PEPTIDE1,BLOB1,1:R1-?:?$$$V2.0");
    let (p, _) = crate::residue_lib::paste(&helm(&e), &Doc::default()).unwrap();
    assert_eq!(crate::biopolymer::helm_text(&p).unwrap(), helm(&e));
    // A BLOB on its own.
    let mut d = Doc::default();
    crate::blob::place(&mut d, None, vec2(0., 0.), "Surface").unwrap();
    assert_eq!(crate::biopolymer::helm_text(&d).unwrap(), "BLOB1{Surface}$$$$V2.0");
    let (p, _) = crate::residue_lib::paste("BLOB1{Surface}$$$$V2.0", &Doc::default()).unwrap();
    assert_eq!(crate::blob::blobs(&p).len(), 1);
    assert_eq!(p.analyze().formula(), "");
}

#[test]
fn blob_helm_errors_are_messages() {
    // Two BLOBs joined to each other.
    let mut d = Doc::default();
    let a = crate::blob::add(&mut d, vec2(0., 0.), "Bead");
    let b = crate::blob::add(&mut d, vec2(40., 0.), "Resin");
    d.link(a, b, 1);
    assert!(crate::biopolymer::helm_text(&d).is_err());
    // A BLOB on an ordinary atom.
    let mut d = Doc::default();
    let c = d.add(vec2(0., 0.), "C");
    let b = crate::blob::add(&mut d, vec2(40., 0.), "Bead");
    d.link(c, b, 1);
    assert!(crate::biopolymer::helm_text(&d).is_err());
    // A BLOB joined to a strand: strands paste as residues since R14-3,
    // so the BLOB is drawn on the strand and copies back.
    let helm = "RNA1{R(A)P.R(C)}|BLOB1{Bead}$RNA1,BLOB1,4:R2-?:?$$$V2.0";
    let r = crate::residue_lib::paste(helm, &Doc::default());
    let (d, residues) = r.unwrap();
    assert!(residues);
    assert_eq!(crate::biopolymer::helm_text(&d).unwrap(), helm);
    let full = crate::helm_build::structure("RNA1{R(A)P.R(C)}$$$$V2.0", crate::monomers::global()).unwrap().analyze().formula();
    assert_eq!(full, "C19H25N8O11P");
    // The BLOB takes the 3' hydroxyl's H, as on a peptide.
    assert_eq!(d.analyze().formula(), "C19H24N8O11P");
    assert!(crate::residue_lib::paste("PEPTIDE1{A}|BLOB1{Bead}|BLOB2{x}$BLOB1,BLOB2,?:?-?:?$$$V2.0", &Doc::default()).is_err());
}

#[test]
fn the_blob_tab_and_the_built_in_blobs() {
    let lib = crate::monomers::global();
    let blobs = biopoly::search(lib, PolymerType::Blob, "", 100);
    for s in ["Bead", "Resin", "Surface", "Particle", "Antibody", "Protein"] {
        assert!(blobs.iter().any(|m| m.symbol == s), "{s}");
    }
    assert!(blobs.iter().all(|m| biopoly::drawable(m)));
    assert_eq!(biopoly::palette_kinds()[4].2, "BLOB");
    // Old documents still load (`.bond` without the new fields).
    for f in std::fs::read_dir("examples").unwrap().flatten() {
        let p = f.path();
        if p.extension().is_some_and(|x| x == "bond") {
            let text = std::fs::read_to_string(&p).unwrap();
            assert!(Doc::parse(&text, "bond").is_ok(), "{p:?}");
        }
    }
}
