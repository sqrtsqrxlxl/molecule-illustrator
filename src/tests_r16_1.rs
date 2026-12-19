//! R16-1: chains written in ChemDraw 23's monomer-node form
//! (`crate::monomer_write`), checked against the files ChemDraw 23 itself
//! saved (`tests/fixtures/chemdraw_authored` 41a–41e, 43, 44 and the HELM
//! table 42).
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

/// HELMs a chemist meets (the LNA/MOE/5meC parts are
/// `tests_r15_3::install`'s hand-written ones): L and D peptides, bridges, a ring, caps, a cyclic
/// dipeptide, DNA, RNA, a modified gapmer, a BLOB on a side chain and at
/// the C end.
pub const CHAINS: &[&str] = &[
    "PEPTIDE1{A.C.D.E.F.G}$$$$V2.0",
    "PEPTIDE1{A.[dA].G.[dF]}$$$$V2.0",
    "PEPTIDE1{G.A.F.L.P}$PEPTIDE1,PEPTIDE1,5:R2-1:R1$$$V2.0",
    "PEPTIDE1{C.[dA].[Aib].K.D.C}$PEPTIDE1,PEPTIDE1,1:R3-6:R3|PEPTIDE1,PEPTIDE1,4:R3-5:R3$$$V2.0",
    "PEPTIDE1{[ac].A.G.L.F.[am]}$$$$V2.0",
    "PEPTIDE1{G.A}$PEPTIDE1,PEPTIDE1,2:R2-1:R1$$$V2.0",
    "PEPTIDE1{K.A.C.E}$$$$V2.0",
    "RNA1{[dR](A)P.[dR](C)P.[dR](G)P.[dR](T)}$$$$V2.0",
    "RNA1{R(A)P.R(C)P.R(G)P.R(U)}$$$$V2.0",
    "RNA1{[LR](A)[sP].[MOE](T)[sP].[dR]([5meC])[sP].[mR](G)P.[LR](U)}$$$$V2.0",
    "PEPTIDE1{A.G.C}|BLOB1{Bead}$PEPTIDE1,BLOB1,3:R3-?:?$$$V2.0",
    "PEPTIDE1{G.A}|BLOB1{Bead}$PEPTIDE1,BLOB1,2:R2-?:?$$$V2.0",
];

/// Writes `d` as CDXML and CDX and reads both back.
fn round_trip(d: &Doc) -> Vec<(&'static str, Doc)> {
    let xml = d.cdxml();
    let cdx = d.to_cdx().unwrap();
    vec![("cdxml", Doc::parse(&xml, "cdxml").unwrap()), ("cdx", Doc::from_cdx(&cdx).unwrap())]
}

/// Every chain of library monomers is written as monomer nodes, no
/// nickname node, and reads back to the same chain: the same HELM, the
/// same formula, the same residues where they were.
#[test]
fn library_chains_are_written_as_monomer_nodes_and_read_back() {
    crate::monomer_libs::reset_test_state();
    crate::tests_r15_3::install();
    for &h in CHAINS {
        let d = paste(h);
        let xml = d.cdxml();
        assert!(xml.contains(r#"NodeType="Monomer""#), "{h}: {xml}");
        assert!(!xml.contains(r#"NodeType="Nickname""#) && !xml.contains("BondpaperMonomers"), "{h}: {xml}");
        let want = helm(&d);
        for (ext, back) in round_trip(&d) {
            assert_eq!(helm(&back), want, "{h} ({ext})");
            assert_eq!(hill(&elements(&back)), hill(&elements(&d)), "{h} ({ext})");
            assert_eq!(back.atoms.len(), d.atoms.len(), "{h} ({ext})");
            let labels = |x: &Doc| x.atoms.iter().map(|a| a.e.clone()).collect::<Vec<_>>();
            assert_eq!(labels(&back), labels(&d), "{h} ({ext})");
            // Where they were (the file's origin is the page's).
            let shift = back.atoms[0].p - d.atoms[0].p;
            for (a, b) in back.atoms.iter().zip(&d.atoms) {
                assert!((a.p - b.p - shift).length() < 0.1, "{h} ({ext}): {} moved {:?} {:?}", a.e, a.p, b.p);
            }
            // Saved again, and read and saved once more: the same file
            // (the first save also writes the pasted chain's own residue
            // annotations, `biopoly::sync`).
            let xml = back.cdxml();
            let again = Doc::parse(&xml, "cdxml").unwrap().cdxml();
            let at = again.bytes().zip(xml.bytes()).position(|(a, b)| a != b).unwrap_or(again.len().min(xml.len()));
            assert!(again == xml, "{h} ({ext}): {}\n---\n{}", &again[at.saturating_sub(200)..(at + 300).min(again.len())], &xml[at.saturating_sub(200)..(at + 300).min(xml.len())]);
        }
    }
    crate::monomer_libs::reset_test_state();
}

/// Fixture 42: (fixture, HELM pasted into ChemDraw, HELM ChemDraw copied
/// back from the pasted drawing).
fn chemdraw_helm() -> Vec<(String, String, String)> {
    let text = std::fs::read_to_string(authored().join("42_chemdraw_helm.txt")).unwrap();
    text.lines()
        .filter(|l| !l.starts_with('#') && !l.trim().is_empty())
        .filter_map(|l| {
            let v: Vec<&str> = l.split('\t').collect();
            (v.len() == 3).then(|| (v[0].to_string(), v[1].to_string(), v[2].to_string()))
        })
        .collect()
}

/// The skeleton of the sequence fragments of a CDXML text: one line per
/// node of a sequence (node type, connection type, the monomer's object
/// tags by name and value, whether it has a `BondOrdering` and a residue
/// annotation; a terminus or branch node with its label) and one per bond
/// (its connectivity), sorted. Ids, dates, coordinates, the monomer's
/// name and its attachment-structure documents are left out.
pub fn skeleton(xml: &str) -> Vec<String> {
    let opts = roxmltree::ParsingOptions { allow_dtd: true, nodes_limit: 4_000_000 };
    let doc = roxmltree::Document::parse_with_options(xml, opts).unwrap();
    let mut out = vec![];
    for f in doc.descendants().filter(|n| n.has_tag_name("fragment") && n.attribute("SequenceType").is_some()) {
        for n in f.children().filter(|n| n.has_tag_name("n")) {
            let mut tags: Vec<String> = n
                .children()
                .filter(|c| c.has_tag_name("objecttag"))
                .filter_map(|c| {
                    let name = c.attribute("Name")?;
                    let value = c.attribute("Value").unwrap_or("").trim();
                    Some(match name {
                        "monomerName" | "monomerCreatedDate" => return None,
                        x if x.starts_with("monomerAttachmentStructure") => x.to_string(),
                        x => format!("{x}={value}"),
                    })
                })
                .collect();
            tags.sort();
            let text: String = n.children().filter(|c| c.has_tag_name("t")).flat_map(|t| t.descendants()).filter(|x| x.is_text()).map(|x| x.text().unwrap_or("")).collect();
            let end = n.attribute("NodeType") == Some("Fragment");
            out.push(format!(
                "node {} {} order={} residue={} {}{}",
                n.attribute("NodeType").unwrap_or("-"),
                n.attribute("ExternalConnectionType").unwrap_or("-"),
                n.attribute("BondOrdering").is_some(),
                n.children().any(|c| c.has_tag_name("annotation") && c.attribute("Keyword") == Some("Residue")),
                if end { format!("label={} ", text.trim()) } else { String::new() },
                tags.join(" ")
            ));
        }
        for b in f.children().filter(|n| n.has_tag_name("b")) {
            out.push(format!("bond {}", b.attribute("Connectivity").unwrap_or("-")));
        }
    }
    out.sort();
    out
}

/// The lines of `a` not in `b` and of `b` not in `a` (as multisets).
fn differences(a: &[String], b: &[String]) -> (Vec<String>, Vec<String>) {
    let mut only_b = b.to_vec();
    let mut only_a = vec![];
    for x in a {
        match only_b.iter().position(|y| y == x) {
            Some(k) => {
                only_b.remove(k);
            }
            None => only_a.push(x.clone()),
        }
    }
    (only_a, only_b)
}

/// The acceptance check of R16-1: each HELM of fixture 42, pasted and
/// saved as CDXML, has the skeleton of the file ChemDraw 23 saved from the
/// same paste (node types, connection types, object tags by name and
/// value, bond connectivity; not ids, dates or coordinates). The monomers
/// a fixture carries are those its file registers when read, as they
/// would be after opening it.
///
/// Known differences, each kept to the rows it concerns:
/// - 43: ChemDraw dropped the BLOB's link and wrote the BLOB as a separate
///   sequence (its own HELM says so); the peptide is compared, pasted as
///   ChemDraw copied it back.
/// - 41c: the natural analog of Aib is `A` in Bondpaper's hand-written
///   library and `X` in ChemDraw's.
/// - 41h (an inline SMILES monomer) and 41b_user (an unknown user monomer),
///   which ChemDraw split off: `skipped` (41h's inline node is compared by
///   `tests_r17_1`, as Bondpaper keeps the chain whole).
#[test]
fn pasted_helm_saves_with_chemdraws_skeleton() {
    let mut compared = 0;
    let mut skipped = vec![];
    for (name, pasted, copied) in chemdraw_helm() {
        let fixture = std::fs::read_to_string(authored().join(format!("{name}.cdxml"))).unwrap();
        crate::monomer_libs::reset_test_state();
        Doc::parse(&fixture, "cdxml").unwrap();
        if matches!(name.as_str(), "41h_helm_inline_smiles" | "41b_user_monomer") {
            skipped.push(name);
            continue;
        }
        let h = if name == "43_helm_blob" { &copied } else { &pasted };
        let d = paste(h);
        let xml = d.cdxml();
        let norm = |v: Vec<String>| -> Vec<String> {
            v.into_iter()
                .filter(|l| name != "43_helm_blob" || !(l.contains(" Residue ") || l.contains("UnlinkedBranch") || l == "bond Linear"))
                .map(|l| if l.contains("monomerSymbol=Aib ") { l.replace("monomerNaturalAnalog=X", "monomerNaturalAnalog=A") } else { l })
                .collect()
        };
        let mut mine = norm(skeleton(&xml));
        let mut theirs = norm(skeleton(&fixture));
        if name == "43_helm_blob" {
            // The peptide's own end bonds (two termini) stay compared.
            let ends = |v: &[String]| v.iter().filter(|l| l.contains("Terminus")).count();
            assert_eq!(ends(&mine), ends(&theirs), "{name}");
        }
        mine.sort();
        theirs.sort();
        let (a, b) = differences(&mine, &theirs);
        assert!(a.is_empty() && b.is_empty(), "{name} ({h}):\nonly Bondpaper's:\n{}\nonly ChemDraw's:\n{}", a.join("\n"), b.join("\n"));
        assert!(!mine.is_empty(), "{name}");
        // And CDX: the same skeleton after a CDX round trip.
        let cdx = crate::cdx::to_cdxml(&d.to_cdx().unwrap()).unwrap();
        let mut via = norm(skeleton(&cdx));
        via.sort();
        assert_eq!(via, mine, "{name}: cdx");
        compared += 1;
    }
    assert_eq!(compared, 7);
    assert_eq!(skipped, ["41h_helm_inline_smiles", "41b_user_monomer"]);
    crate::monomer_libs::reset_test_state();
}

/// Every `Bondpaper…` attribute of `xml`, with its element unless on the
/// root.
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
    out
}

/// A chain of user monomers: H-Ala-Lys1-Gly-OH, the lysine merged with an
/// Nε-methyl (`tests_r14_9::methyl_lysine`), a document monomer.
fn user_monomer_chain() -> Doc {
    let (mut e, lys) = crate::tests_r14_9::methyl_lysine();
    e.selection.atoms = vec![lys];
    e.bio_merge();
    assert!(e.error.is_none(), "{:?}", e.error);
    e.doc
}

/// Fresh biopolymer files name Bondpaper only in the root markers: no
/// `BondpaperMonomers` (the document monomers ride on their nodes), no
/// private attribute on any node; a user monomer reads back in a fresh
/// session from its node alone.
#[test]
fn fresh_biopolymer_files_have_only_root_markers() {
    crate::monomer_libs::reset_test_state();
    crate::tests_r15_3::install();
    for &h in CHAINS {
        let xml = paste(h).cdxml();
        for a in private_attributes(&xml) {
            assert!(crate::clean_attrs::ROOT_MARKERS.contains(&a.as_str()), "{h}: {a}");
        }
    }
    crate::monomer_libs::reset_test_state();
    let d = user_monomer_chain();
    let f = hill(&elements(&d));
    let want = helm(&d);
    let xml = d.cdxml();
    assert!(xml.contains(r#"NodeType="Monomer""#), "{xml}");
    for a in private_attributes(&xml) {
        assert!(crate::clean_attrs::ROOT_MARKERS.contains(&a.as_str()), "user monomer: {a}");
    }
    let cdx = d.to_cdx().unwrap();
    for how in ["cdxml", "cdx"] {
        // A fresh session: the document monomer comes from the node.
        crate::monomer_libs::reset_test_state();
        let back = if how == "cdx" { Doc::from_cdx(&cdx).unwrap() } else { Doc::parse(&xml, "cdxml").unwrap() };
        assert_eq!(hill(&elements(&back)), f, "{how}");
        assert_eq!(helm(&back), want, "{how}");
    }
    crate::monomer_libs::reset_test_state();
}

/// The modified strand of fixture 44, read (its sugars and phosphates are
/// the document's monomers) and changed, is written as monomer nodes
/// without `BondpaperMonomers`, and reads back in a fresh session.
#[test]
fn carried_nucleotide_monomers_ride_on_their_nodes() {
    crate::monomer_libs::reset_test_state();
    let text = std::fs::read_to_string(authored().join("44_helm_modified_strand.cdxml")).unwrap();
    let mut d = Doc::parse(&text, "cdxml").unwrap();
    assert!(!d.monomers.is_empty(), "the strand's own monomers");
    let c = crate::biopoly::chains(&d)[0].clone();
    d.atoms[c.residues[2]].p.y += 20.;
    let want = helm(&d);
    let f = hill(&elements(&d));
    for (how, bytes) in [("cdxml", d.cdxml().into_bytes()), ("cdx", d.to_cdx().unwrap())] {
        let xml = if how == "cdx" { crate::cdx::to_cdxml(&bytes).unwrap() } else { String::from_utf8(bytes.clone()).unwrap() };
        assert!(!xml.contains("BondpaperMonomers") && xml.contains(r#"NodeType="Monomer""#), "{how}");
        crate::monomer_libs::reset_test_state();
        let back = if how == "cdx" { Doc::from_cdx(&bytes).unwrap() } else { Doc::parse(&xml, "cdxml").unwrap() };
        assert_eq!(helm(&back), want, "{how}");
        assert_eq!(hill(&elements(&back)), f, "{how}");
    }
    crate::monomer_libs::reset_test_state();
}

/// A chain read from ChemDraw's text-label form (as its installed Samples
/// are) keeps that form when changed: the two forms are not mixed in one
/// chain, and the text labels are what ChemDraw itself wrote. (The file:
/// Bondpaper's text-label form without its root markers, as
/// `tests_r14_2::bond_ordering_decides_the_points` makes one.)
#[test]
fn a_text_label_chain_keeps_its_form() {
    let d = paste("PEPTIDE1{A.C.D.G}$$$$V2.0");
    let mut xml = crate::monomer_write::text_label_form(|| d.cdxml());
    for m in crate::clean_attrs::ROOT_MARKERS {
        while let Some(at) = xml.find(&format!(" {m}=\"")) {
            let end = xml[at + m.len() + 3..].find('"').unwrap() + at + m.len() + 4;
            xml.replace_range(at..end, "");
        }
    }
    assert!(xml.contains(r#"NodeType="Nickname""#) && !xml.contains(r#"NodeType="Monomer""#));
    let mut r = Doc::parse(&xml, "cdxml").unwrap();
    assert!(r.source.is_some(), "read as ChemDraw's document");
    let c = crate::biopoly::chains(&r)[0].clone();
    r.atoms[c.residues[1]].p.y += 10.;
    let out = r.cdxml();
    assert!(!out.contains(r#"NodeType="Monomer""#) && out.contains(r#"NodeType="Nickname""#), "{out}");
    assert_eq!(helm(&Doc::parse(&out, "cdxml").unwrap()), helm(&d));
}

/// Writes the R16-1 check files: each as CDXML and CDX, with
/// `r16_check.txt` (file, formula, Copy As HELM). Run with
/// `BONDPAPER_CHECK_DIR=<dir> cargo test --release tests_r16_1::write_r16_check_files -- --ignored`.
#[test]
#[ignore]
fn write_r16_check_files() {
    let out = std::env::var("BONDPAPER_CHECK_DIR").map(PathBuf::from).unwrap_or_else(|_| std::env::temp_dir().join("r16_check"));
    std::fs::create_dir_all(&out).unwrap();
    let mut txt = String::from("file\tformula\tCopy As HELM\n");
    let mut write = |name: &str, d: &Doc| {
        let xml = crate::savefmt::encode(d, "cdxml", true, "").unwrap();
        assert!(String::from_utf8_lossy(&xml).contains(r#"NodeType="Monomer""#), "{name}");
        std::fs::write(out.join(format!("{name}.cdxml")), xml).unwrap();
        std::fs::write(out.join(format!("{name}.cdx")), crate::savefmt::encode(d, "cdx", true, "").unwrap()).unwrap();
        txt += &format!("{name}\t{}\t{}\n", hill(&elements(d)), helm(d));
    };
    crate::monomer_libs::reset_test_state();
    crate::tests_r15_3::install();
    write("dna_strand", &paste("RNA1{[dR](A)P.[dR](C)P.[dR](G)P.[dR](T)}$$$$V2.0"));
    write("peptide_dala_bridge", &paste("PEPTIDE1{C.[dA].[Aib].K.D.C}$PEPTIDE1,PEPTIDE1,1:R3-6:R3|PEPTIDE1,PEPTIDE1,4:R3-5:R3$$$V2.0"));
    write("gapmer_lna_moe", &paste("RNA1{[LR](A)[sP].[MOE](T)[sP].[dR]([5meC])[sP].[mR](G)P.[LR](U)}$$$$V2.0"));
    write("blob_chain", &paste("PEPTIDE1{A.G.C}|BLOB1{Bead}$PEPTIDE1,BLOB1,3:R3-?:?$$$V2.0"));
    crate::monomer_libs::reset_test_state();
    write("user_monomer_chain", &user_monomer_chain());
    std::fs::write(out.join("r16_check.txt"), txt).unwrap();
    crate::monomer_libs::reset_test_state();
}
