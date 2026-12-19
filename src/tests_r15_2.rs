//! R15-2: ChemDraw's own forms, from the files ChemDraw 23 itself saved
//! (`tests/fixtures/chemdraw_authored` 41a–41h, 41b_user_monomer, 42–44).
//!
//! ChemDraw 23 stores a HELM sequence as one monomer node per monomer
//! (`crate::monomer_form`): Bondpaper reads it as a chain of residues,
//! writes it back as it was while the chain is unchanged, and writes BLOBs
//! and carried monomers in that form too.
use crate::commands::Cmd;
use crate::editor::Editor;
use crate::model::Doc;
use crate::tests_r7_3::{elements, hill};
use std::collections::BTreeMap;
use std::path::PathBuf;

fn authored() -> PathBuf {
    PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("tests/fixtures/chemdraw_authored")
}

/// The fixtures in ChemDraw 23's monomer form.
const FIXTURES: &[&str] = &[
    "41a_helm_dna",
    "41b_helm_rna",
    "41b_user_monomer",
    "41c_helm_peptide_bridges",
    "41d_helm_cyclic",
    "41e_helm_caps_repeat",
    "41f_display_per_residue",
    "41g_display_toggle_all",
    "41h_helm_inline_smiles",
    "43_helm_blob",
    "44_helm_modified_strand",
];

fn read(name: &str, ext: &str) -> Doc {
    crate::monomer_libs::reset_test_state();
    let bytes = std::fs::read(authored().join(format!("{name}.{ext}"))).unwrap();
    if ext == "cdx" {
        Doc::from_cdx(&bytes).unwrap_or_else(|e| panic!("{name}.{ext}: {e}"))
    } else {
        Doc::parse(&String::from_utf8_lossy(&bytes), ext).unwrap_or_else(|e| panic!("{name}.{ext}: {e}"))
    }
}

/// Fixture 42: (HELM pasted into ChemDraw, HELM ChemDraw copied back).
fn chemdraw_helm() -> BTreeMap<String, (String, String)> {
    let text = std::fs::read_to_string(authored().join("42_chemdraw_helm.txt")).unwrap();
    text.lines()
        .filter(|l| !l.starts_with('#') && !l.trim().is_empty())
        .filter_map(|l| {
            let v: Vec<&str> = l.split('\t').collect();
            (v.len() == 3).then(|| (v[0].to_string(), (v[1].to_string(), v[2].to_string())))
        })
        .collect()
}

/// The polymers of a HELM string as (type, monomers), sorted: two HELM
/// strings that name the same polymers in another order compare equal.
fn polymers(helm: &str) -> Vec<(String, String)> {
    let first = helm.split('$').next().unwrap_or("");
    let mut v: Vec<(String, String)> = first
        .split('|')
        .filter_map(|p| {
            let (id, rest) = p.split_once('{')?;
            Some((id.trim_end_matches(|c: char| c.is_ascii_digit()).to_string(), rest.trim_end_matches('}').to_string()))
        })
        .collect();
    v.sort();
    v
}

/// HELM of each connected piece of `d` that Copy As ▸ HELM copies on its
/// own (a chain with its termini), sorted.
fn piece_helms(d: &Doc) -> Vec<String> {
    let mut out = vec![];
    let mut seen = vec![false; d.atoms.len()];
    for s in 0..d.atoms.len() {
        if seen[s] {
            continue;
        }
        let mut stack = vec![s];
        let mut piece = vec![];
        seen[s] = true;
        while let Some(i) = stack.pop() {
            piece.push(i);
            for b in &d.bonds {
                for (x, y) in [(b.0, b.1), (b.1, b.0)] {
                    if x == i && !seen[y] {
                        seen[y] = true;
                        stack.push(y)
                    }
                }
            }
        }
        let e = Editor { doc: d.clone(), selection: crate::selection::Selection { atoms: piece, ..Default::default() }, ..Default::default() };
        if let Ok(h) = e.copy_as_text(Cmd::CopyHelm) {
            out.push(h)
        }
    }
    out.sort();
    out
}

fn formula_of_helm(helm: &str) -> String {
    let built = crate::helm_build::structure(helm, crate::monomers::global()).unwrap_or_else(|e| panic!("{helm}: {e}"));
    hill(&elements(&built))
}

/// Every ChemDraw 23 sequence reads as Bondpaper residues, from CDXML and
/// from CDX alike, and copies as the HELM ChemDraw copies (fixture 42: the
/// same polymers, a ring or a cross-link written from either end), with
/// the formula of that HELM.
#[test]
fn chemdraw_23_sequences_read_as_chains_and_copy_as_its_helm() {
    let helms = chemdraw_helm();
    // Bondpaper's Copy As ▸ HELM of each whole drawing (ChemDraw's own copy
    // differs only in order: 41c names the K–D bridge from D, 41d starts
    // the ring at L, 43 names the BLOB first).
    let want: &[(&str, &str)] = &[
        ("41a_helm_dna", "RNA1{[dR](A)P.[dR](C)P.[dR](G)P.[dR](T)P.[dR](A)P.[dR](C)}$$$$V2.0"),
        ("41b_helm_rna", "RNA1{R(A)P.R(C)P.R(G)P.R(U)P.R(A)P.R(C)}$$$$V2.0"),
        ("41c_helm_peptide_bridges", "PEPTIDE1{C.[dA].[Aib].K.D.C}$PEPTIDE1,PEPTIDE1,1:R3-6:R3|PEPTIDE1,PEPTIDE1,4:R3-5:R3$$$V2.0"),
        ("41d_helm_cyclic", "PEPTIDE1{G.A.F.L.P}$PEPTIDE1,PEPTIDE1,1:R1-5:R2$$$V2.0"),
        ("41e_helm_caps_repeat", "PEPTIDE1{[ac].A.G.L.G.L.G.L.F.[am]}$$$$V2.0"),
        ("41f_display_per_residue", "PEPTIDE1{[ac].A.G.L.G.L.G.L.F.[am]}$$$$V2.0"),
        ("41g_display_toggle_all", "PEPTIDE1{[ac].A.G.L.G.L.G.L.F.[am]}$$$$V2.0"),
        ("43_helm_blob", "PEPTIDE1{A.G.C}|BLOB1{Bead}$$$$V2.0"),
        ("44_helm_modified_strand", "RNA1{[LR](A)[sP].[MOE](T)[sP].[dR](C)[sP].[mR](G)P.[fR](U)}$$$$V2.0"),
    ];
    for &(name, helm) in want {
        // 41f and 41g are 41e with display settings changed.
        let key = if name.starts_with("41f") || name.starts_with("41g") { "41e_helm_caps_repeat" } else { name };
        let (_, copied) = &helms[key];
        // (41d: ChemDraw copies the ring from L, Bondpaper from G as pasted.)
        let (pasted, _) = &helms[key];
        assert!(polymers(helm) == polymers(copied) || name.starts_with("41d") && polymers(helm) == polymers(pasted), "{name}");
        let no_blob = copied.split('$').next().unwrap().split('|').filter(|p| !p.starts_with("BLOB")).collect::<Vec<_>>().join("|") + "$$$$V2.0";
        for ext in ["cdxml", "cdx"] {
            let d = read(name, ext);
            // (After reading: 44's monomers are defined in the file only.)
            let f = formula_of_helm(if copied.contains("BLOB") { &no_blob } else { copied });
            assert_eq!(crate::biopolymer::helm_text(&d).unwrap_or_else(|e| panic!("{name}.{ext}: {e}")), helm, "{name}.{ext}");
            assert_eq!(hill(&elements(&d)), f, "{name}.{ext}");
            // Residues, not atoms: one per amino acid, one per nucleotide.
            assert!(d.atoms.len() <= 12, "{name}.{ext}: {} atoms", d.atoms.len());
        }
    }
    // ChemDraw split 41h into three sequences, and kept 41b_user's BpZq
    // (no structure anywhere) apart: the chains copy as ChemDraw's
    // polymers, the inline SMILES monomer is drawn as its structure and
    // BpZq stays its label.
    for ext in ["cdxml", "cdx"] {
        let d = read("41h_helm_inline_smiles", ext);
        assert_eq!(piece_helms(&d), ["PEPTIDE1{A}$$$$V2.0", "PEPTIDE1{G}$$$$V2.0"], "41h.{ext}");
        let (_, copied) = &helms["41h_helm_inline_smiles"];
        assert_eq!(hill(&elements(&d)), formula_of_helm(copied), "41h.{ext}");
        let d = read("41b_user_monomer", ext);
        assert_eq!(piece_helms(&d), ["PEPTIDE1{A.[MeAib].G}$$$$V2.0"], "41b_user.{ext}");
        assert!(d.atoms.iter().any(|a| a.e == "BpZq"), "41b_user.{ext}");
        // MeAib, stored in full in the file, is carried by the document.
        assert!(d.monomers.iter().any(|m| m.symbol == "MeAib" && !m.smiles.is_empty()), "41b_user.{ext}");
        assert!(crate::monomer_libs::carried(&d).iter().any(|m| m.symbol == "MeAib"), "41b_user.{ext}");
    }
    crate::monomer_libs::reset_test_state();
}

/// Names of the attributes starting with `Bondpaper` in `xml` (sorted, once
/// each): a root attribute by its name, another as `element/name`.
fn private_attributes(xml: &str) -> Vec<String> {
    let opts = roxmltree::ParsingOptions { allow_dtd: true, nodes_limit: 4_000_000 };
    let doc = roxmltree::Document::parse_with_options(xml, opts).unwrap();
    let mut out: Vec<String> = vec![];
    for n in doc.descendants().filter(|n| n.is_element()) {
        for a in n.attributes().filter(|a| a.name().starts_with("Bondpaper")) {
            let name = if n == doc.root_element() { a.name().to_string() } else { format!("{}/{}", n.tag_name().name(), a.name()) };
            if !out.contains(&name) {
                out.push(name)
            }
        }
    }
    out.sort();
    out
}

/// Every fixture resaves through CDXML and through CDX with no difference
/// the a4 differ does not allow (`tests_r11_a4`), and with no Bondpaper
/// attribute but the root's resave marker.
#[test]
fn chemdraw_23_sequences_resave_with_nothing_open() {
    let mut table = crate::tests_r11_a4::Table::default();
    let mut names: Vec<&str> = FIXTURES.to_vec();
    names.extend(["36_page_definitions", "36_page_definitions_user"]);
    for name in names {
        crate::monomer_libs::reset_test_state();
        let p = authored().join(format!("{name}.cdxml"));
        let Ok(orig) = std::fs::read_to_string(&p) else { continue };
        let (xml, back) = crate::tests_r9_r::resaves(&orig).unwrap_or_else(|e| panic!("{name}: {e}"));
        table.add(name, "", &crate::tests_r11_a4::diff(&orig, &xml));
        table.add(name, "cdx:", &crate::tests_r11_a4::diff(&orig, &back));
        if FIXTURES.contains(&name) {
            assert!(private_attributes(&xml).iter().all(|a| !a.contains('/')), "{name}: {:?}", private_attributes(&xml));
        }
    }
    let open = table.open();
    assert!(open.is_empty(), "{open:#?}\n{}", table.text());
    crate::monomer_libs::reset_test_state();
}

/// A chain read from ChemDraw's form and then changed is written from the
/// drawing, and reads back as the changed chain. Since R16-1 that is
/// ChemDraw 23's monomer form too (it was Bondpaper's nickname form, which
/// ChemDraw 23 does not write for a HELM chain: fixtures 41a-e).
#[test]
fn an_edited_chemdraw_chain_is_written_from_the_drawing() {
    let mut d = read("41c_helm_peptide_bridges", "cdxml");
    let unchanged = d.cdxml();
    assert!(unchanged.contains(r#"NodeType="Monomer""#) && !unchanged.contains(r#"NodeType="Nickname""#));
    let c = crate::biopoly::chains(&d)[0].clone();
    let moved = c.residues[2];
    d.atoms[moved].p.y += 20.;
    let xml = d.cdxml();
    assert!(xml != unchanged && xml.contains(r#"NodeType="Monomer""#) && !xml.contains(r#"NodeType="Nickname""#), "written from the drawing");
    crate::monomer_libs::reset_test_state();
    let back = Doc::parse(&xml, "cdxml").unwrap();
    assert_eq!(crate::biopolymer::helm_text(&back).unwrap(), crate::biopolymer::helm_text(&d).unwrap());
    assert_eq!(hill(&elements(&back)), hill(&elements(&d)));
    // Moved back where it was, the chain is ChemDraw's again.
    d.atoms[moved].p.y -= 20.;
    assert_eq!(d.cdxml(), unchanged);
    crate::monomer_libs::reset_test_state();
}

/// A BLOB is written as ChemDraw 23 writes one (fixture 43): a monomer node
/// of connection type `Residue` with its object tags; no private marker.
#[test]
fn a_blob_is_written_in_chemdraw_form() {
    crate::monomer_libs::reset_test_state();
    let helm = "PEPTIDE1{G.A}|BLOB1{Bead}$PEPTIDE1,BLOB1,2:R2-?:?$$$V2.0";
    let (d, residues) = crate::residue_lib::paste(helm, &Doc::default()).unwrap();
    assert!(residues);
    let xml = d.cdxml();
    assert!(xml.contains(r#"NodeType="Monomer" ExternalConnectionType="Residue""#), "{xml}");
    for tag in [r#"Name="monomerSymbol" Value="Bead""#, r#"Name="monomerPolymerType" Value="32""#, r#"Name="monomerInline" Value="1""#] {
        assert!(xml.contains(tag), "{tag}");
    }
    assert!(private_attributes(&xml).iter().all(|a| !a.contains('/')), "{:?}", private_attributes(&xml));
    for (what, back) in [("cdxml", Doc::parse(&xml, "cdxml").unwrap()), ("cdx", Doc::from_cdx(&d.to_cdx().unwrap()).unwrap())] {
        assert_eq!(crate::blob::blobs(&back).len(), 1, "{what}");
        assert_eq!(crate::biopolymer::helm_text(&back).unwrap(), helm, "{what}");
    }
}

/// A carried monomer (Merge Side Chains' Lys1) is carried on its residue
/// node in ChemDraw's form (fixture 41b_user_monomer): the structure
/// inside, with its configuration, and the definition in ChemDraw's object
/// tags, in place of the private root attribute. It reads back on a
/// machine without it, from CDXML and CDX.
#[test]
fn a_document_monomer_is_carried_on_its_residue_node() {
    crate::monomer_libs::reset_test_state();
    let (mut e, lys) = crate::tests_r14_9::methyl_lysine();
    e.selection.atoms = vec![lys];
    e.bio_merge();
    assert!(e.error.is_none(), "{:?}", e.error);
    let d = e.doc.clone();
    let helm = crate::biopolymer::helm_text(&d).unwrap();
    let f = hill(&elements(&d));
    let entry = crate::monomer_libs::carried(&d)[0].clone();
    let lys1 = entry.monomer("?").unwrap().unwrap();
    assert!(entry.smiles.contains('@'), "{}", entry.smiles);
    let xml = d.cdxml();
    assert!(!xml.contains("BondpaperMonomers"));
    for tag in [r#"NodeType="Monomer" ExternalConnectionType="Peptide""#, r#"Name="monomerSymbol" Value="Lys1""#, r#"Name="monomerAttachments" Value="R1 H,R2 OH,""#, r#"ExternalConnectionType="Diamond" ExternalConnectionNum="2""#, "ConnectionOrder="] {
        assert!(xml.contains(tag), "{tag}");
    }
    assert!(private_attributes(&xml).iter().all(|a| !a.contains('/')), "{:?}", private_attributes(&xml));
    let cdx = d.to_cdx().unwrap();
    for ext in ["cdxml", "cdx"] {
        crate::monomer_libs::reset_test_state();
        assert!(crate::residue_lib::monomer_of("Lys1").is_none());
        let back = if ext == "cdx" { Doc::from_cdx(&cdx).unwrap() } else { Doc::parse(&xml, "cdxml").unwrap() };
        assert_eq!(crate::biopolymer::helm_text(&back).unwrap(), helm, "{ext}");
        assert_eq!(hill(&elements(&back)), f, "{ext}");
        let m = crate::residue_lib::monomer_of("Lys1").expect("registered");
        assert!(crate::monomer_stereo::same_structure(m, &lys1), "{ext}: {} vs {}", m.smiles, lys1.smiles);
        // Saved again, still in ChemDraw's form.
        assert!(back.cdxml().contains(r#"Name="monomerSymbol" Value="Lys1""#), "{ext}");
    }
    crate::monomer_libs::reset_test_state();
}

/// Freshly written biopolymer CDXML has no Bondpaper attribute but the
/// root's: typed peptides and nucleotides, a ring, bridges, a BLOB and a
/// carried monomer.
#[test]
fn fresh_biopolymer_cdxml_has_only_root_markers() {
    crate::monomer_libs::reset_test_state();
    let mut docs: Vec<(&str, Doc)> = vec![];
    for helm in [
        "PEPTIDE1{A.C.D.E.F.G}$$$$V2.0",
        "PEPTIDE1{G.A.F.L.P}$PEPTIDE1,PEPTIDE1,5:R2-1:R1$$$V2.0",
        "PEPTIDE1{C.[dA].[Aib].K.D.C}$PEPTIDE1,PEPTIDE1,1:R3-6:R3|PEPTIDE1,PEPTIDE1,4:R3-5:R3$$$V2.0",
        "RNA1{R(A)P.R(C)P.R(G)}$$$$V2.0",
        "RNA1{[dR](A)P.[dR](T)}$$$$V2.0",
        "PEPTIDE1{A.G.C}|BLOB1{Bead}$PEPTIDE1,BLOB1,3:R2-?:?$$$V2.0",
    ] {
        docs.push((helm, crate::residue_lib::paste(helm, &Doc::default()).unwrap().0));
    }
    let (mut e, lys) = crate::tests_r14_9::methyl_lysine();
    e.selection.atoms = vec![lys];
    e.bio_merge();
    docs.push(("merged Lys1", e.doc.clone()));
    for (what, d) in &docs {
        let xml = d.cdxml();
        let private = private_attributes(&xml);
        assert!(private.iter().all(|a| a == "BondpaperRxnAutonumberStyle"), "{what}: {private:?}");
        let back = crate::cdx::to_cdxml(&d.to_cdx().unwrap()).unwrap();
        assert!(private_attributes(&back).iter().all(|a| !a.contains('/')), "{what}: {:?}", private_attributes(&back));
    }
    crate::monomer_libs::reset_test_state();
}

/// A CDX object tag's value has its tag type's layout: a String tag's
/// value is text (fixture 43's BLOB symbol read as a number before).
#[test]
fn cdx_object_tags_keep_their_text() {
    let bytes = std::fs::read(authored().join("43_helm_blob.cdx")).unwrap();
    let xml = crate::cdx::to_cdxml(&bytes).unwrap();
    assert!(xml.contains(r#"Name="monomerSymbol" Value="Bead""#));
    assert!(xml.contains(r#"Name="monomerPolymerType" Value="32""#));
    // CDXML → CDX → CDXML keeps it (and is stable from then on).
    let again = crate::cdx::to_cdxml(&crate::cdx::from_cdxml(&xml).unwrap()).unwrap();
    assert!(again.contains(r#"Name="monomerSymbol" Value="Bead""#) && again.contains(r#"Name="monomerPolymerType" Value="32""#));
    assert_eq!(crate::cdx::to_cdxml(&crate::cdx::from_cdxml(&again).unwrap()).unwrap(), again);
}

/// Files for the lead's ChemDraw window check (`BONDPAPER_CHECK_DIR`, else
/// the temp folder): Bondpaper's resaves of the ChemDraw 23 fixtures, an
/// edited one, a BLOB and a carried monomer in ChemDraw's form, and a
/// table of what each should show.
#[test]
#[ignore]
fn write_r15_2_check_files() {
    let out = std::env::var("BONDPAPER_CHECK_DIR").map(PathBuf::from).unwrap_or_else(|_| std::env::temp_dir());
    std::fs::create_dir_all(&out).unwrap();
    let mut txt = String::from("file\tformula\tCopy As HELM\twhat to look at\n");
    // Each file is written while the monomers its document defines are
    // registered (reading the next fixture forgets them).
    let mut write = |name: &str, d: &Doc, what: &str| {
        std::fs::write(out.join(format!("{name}.cdxml")), crate::savefmt::encode(d, "cdxml", true, "").unwrap()).unwrap();
        std::fs::write(out.join(format!("{name}.cdx")), crate::savefmt::encode(d, "cdx", true, "").unwrap()).unwrap();
        let h = piece_helms(d).join(" + ");
        txt += &format!("{name}\t{}\t{h}\t{what}\n", hill(&elements(d)));
    };
    for name in ["41c_helm_peptide_bridges", "43_helm_blob", "44_helm_modified_strand", "41b_user_monomer"] {
        let d = read(name, "cdxml");
        write(&format!("r15_2_resave_{name}"), &d, "unchanged resave of the ChemDraw fixture: should look and copy exactly as the original");
        if name.starts_with("41c") {
            let mut e = d;
            let c = crate::biopoly::chains(&e)[0].clone();
            e.atoms[c.residues[2]].p.y += 20.;
            write("r15_2_edited_41c", &e, "41c with Aib moved down: written in Bondpaper's nickname form; two cross-links (C-C disulfide, K-D lactam beside the peptide bond)");
        }
    }
    crate::monomer_libs::reset_test_state();
    let blob = crate::residue_lib::paste("PEPTIDE1{G.A}|BLOB1{Bead}$PEPTIDE1,BLOB1,2:R2-?:?$$$V2.0", &Doc::default()).unwrap().0;
    write("r15_2_blob", &blob, "G-A joined to a Bead BLOB in ChemDraw's BLOB form, inside a nickname chain");
    let (mut e, lys) = crate::tests_r14_9::methyl_lysine();
    e.selection.atoms = vec![lys];
    e.bio_merge();
    write("r15_2_document_monomer", &e.doc, "Ala-Lys1-Gly: Lys1 (N-methyl lysine) is a monomer node with its structure and tags, beside nickname residues");
    std::fs::write(out.join("r15_2_check.tsv"), txt).unwrap();
    crate::monomer_libs::reset_test_state();
}
