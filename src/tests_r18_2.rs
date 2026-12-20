//! R18-2: the remaining text-label chain shapes (backlog18 X6d). Head-to-tail
//! peptide rings with inline-SMILES residues (`crate::inline_chain`) and
//! cyclic DNA/RNA strands (`crate::ring_strand`) paste as residues and are
//! written in ChemDraw 23's monomer form with one `Cyclic` bond, from the
//! last residue to the first as in fixture 41d. CHEM units wait for a
//! ChemDraw-authored fixture of a CHEM node (none in
//! `tests/fixtures/chemdraw_authored` yet).
use crate::commands::Cmd;
use crate::editor::Editor;
use crate::model::Doc;
use crate::tests_r7_3::{elements, hill};
use std::path::PathBuf;

/// N-methyl-L-leucine.
pub const NME_LEU: &str = "[CC(C)C[C@H](N(C)[*:1])C([*:2])=O]";
/// The AC ring: cyclo(Gly-NMeLeu-Ala-Phe-Leu).
pub fn cyclic_ac() -> String {
    format!("PEPTIDE1{{G.{NME_LEU}.A.F.L}}$PEPTIDE1,PEPTIDE1,1:R1-5:R2$$$V2.0")
}
/// The AC strand ring.
pub const CYCLIC_RNA: &str = "RNA1{R(A)P.R(C)P}$RNA1,RNA1,1:R1-6:R2$$$V2.0";

fn authored() -> PathBuf {
    PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("tests/fixtures/chemdraw_authored")
}

fn paste(helm: &str) -> Doc {
    crate::residue_lib::paste(helm, &Doc::default()).unwrap_or_else(|e| panic!("{helm}: {e}")).0
}

fn helm(d: &Doc) -> String {
    crate::biopolymer::helm_text(d).unwrap_or_else(|e| panic!("{e}"))
}

fn full_formula(h: &str) -> String {
    crate::helm_build::structure(h, crate::monomers::global()).unwrap().analyze().formula()
}

fn residues(d: &Doc) -> Vec<usize> {
    (0..d.atoms.len()).filter(|&i| crate::biopoly::is_residue(d, i)).collect()
}

/// The `Connectivity` of every bond of the monomer-form fragments of `xml`.
fn connectivities(xml: &str) -> Vec<String> {
    let opts = roxmltree::ParsingOptions { allow_dtd: true, nodes_limit: 4_000_000 };
    let doc = roxmltree::Document::parse_with_options(xml, opts).unwrap();
    doc.descendants().filter(|b| b.has_tag_name("b")).filter_map(|b| b.attribute("Connectivity").map(str::to_string)).collect()
}

/// The (B, E) node `ResidueID`s of the `Cyclic` bonds of `xml`.
fn cyclic_ends(xml: &str) -> Vec<(Option<String>, Option<String>)> {
    let opts = roxmltree::ParsingOptions { allow_dtd: true, nodes_limit: 4_000_000 };
    let doc = roxmltree::Document::parse_with_options(xml, opts).unwrap();
    let id = |v: &str| doc.descendants().find(|n| n.has_tag_name("n") && n.attribute("id") == Some(v)).and_then(|n| n.attribute("ResidueID").map(str::to_string));
    doc.descendants()
        .filter(|b| b.has_tag_name("b") && b.attribute("Connectivity") == Some("Cyclic"))
        .map(|b| (id(b.attribute("B").unwrap()), id(b.attribute("E").unwrap())))
        .collect()
}

fn round_trip(d: &Doc) -> Vec<(&'static str, Doc)> {
    let xml = d.cdxml();
    let cdx = d.to_cdx().unwrap();
    vec![("cdxml", Doc::parse(&xml, "cdxml").unwrap()), ("cdx", Doc::from_cdx(&cdx).unwrap())]
}

/// AC: the cyclic peptide with an inline N-methyl residue pastes as residue
/// labels and the residue's atoms (not every atom), copies back as the same
/// HELM, and is written in the monomer form with exactly one `Cyclic` bond,
/// from the last residue to the first (fixture 41d's direction).
#[test]
fn cyclic_peptide_with_inline_residue_pastes_and_writes_the_monomer_form() {
    crate::monomer_libs::reset_test_state();
    let h = cyclic_ac();
    let d = paste(&h);
    let labels: Vec<&str> = residues(&d).iter().map(|&i| d.atoms[i].e.as_str()).collect();
    assert_eq!(labels, ["Gly", "Ala", "Phe", "Leu"], "{h}");
    // The inline residue is its 9 heavy atoms; nothing else is drawn.
    assert_eq!(d.atoms.len(), 4 + 9, "{h}");
    assert_eq!(d.analyze().formula(), full_formula(&h));
    let chains = crate::biopoly::chains(&d);
    assert_eq!(chains.len(), 1);
    let back = helm(&d);
    // The inline residue is written in Bondpaper's canonical spelling (since
    // R20-S `C([C@H](N(C)[*:1])C([*:2])=O)C(C)C`), so the copy is compared
    // as the molecule it builds, stereo included.
    let inchi = |x: &str| crate::inchi::inchi(&crate::helm_build::structure(x, crate::monomers::global()).unwrap()).unwrap();
    assert!(crate::inline_chain::same_helm(&back, &h) || (back.starts_with("PEPTIDE1{G.[") && back.ends_with("].A.F.L}$PEPTIDE1,PEPTIDE1,1:R1-5:R2$$$V2.0") && inchi(&back) == inchi(&h)), "{back}");
    assert_eq!(full_formula(&back), full_formula(&h));
    let xml = d.cdxml();
    assert!(xml.contains(r#"NodeType="Monomer""#) && !xml.contains(r#"NodeType="Nickname""#), "monomer form: {xml}");
    let conns = connectivities(&xml);
    assert_eq!(conns.iter().filter(|c| *c == "Cyclic").count(), 1, "{conns:?}");
    assert_eq!(conns.iter().filter(|c| *c == "Staggered").count(), 4, "{conns:?}");
    assert_eq!(crate::tests_r17_1::inline_skeleton(&xml).len(), 1);
    assert_eq!(cyclic_ends(&xml), [(Some("5".to_string()), Some("1".to_string()))]);
    // Saved through Paste Special ▸ HELM and File ▸ Save As, CDXML and CDX.
    let mut e = Editor::default();
    e.paste_text(Cmd::PasteHelm, &h).unwrap();
    for ext in ["cdxml", "cdx"] {
        let bytes = crate::savefmt::encode(&e.doc, ext, true, "").unwrap();
        let text = if ext == "cdx" { crate::cdx::to_cdxml(&bytes).unwrap() } else { String::from_utf8(bytes).unwrap() };
        assert_eq!(connectivities(&text).iter().filter(|c| *c == "Cyclic").count(), 1, "{ext}");
        assert_eq!(crate::tests_r17_1::inline_skeleton(&text).len(), 1, "{ext}");
    }
}

/// The inline residue anywhere in the ring (first, middle, last, two of
/// them) and a methyl drawn on a residue label of a ring (the
/// cyclosporin-type N-methyl): written with one `Cyclic` bond, and read back
/// from CDXML and CDX as the same HELM and formula; the reopened drawing
/// saves in the monomer form again.
#[test]
fn cyclic_inline_chains_round_trip() {
    let nme_ala = "[C[C@H](N(C)[*:1])C([*:2])=O]";
    let mut cases: Vec<(String, Doc)> = [
        format!("PEPTIDE1{{{NME_LEU}.G.A.F.L}}$PEPTIDE1,PEPTIDE1,1:R1-5:R2$$$V2.0"),
        cyclic_ac(),
        format!("PEPTIDE1{{G.A.F.L.{NME_LEU}}}$PEPTIDE1,PEPTIDE1,1:R1-5:R2$$$V2.0"),
        format!("PEPTIDE1{{{nme_ala}.V.{NME_LEU}.L.A.G}}$PEPTIDE1,PEPTIDE1,1:R1-6:R2$$$V2.0"),
        format!("PEPTIDE1{{G.{nme_ala}.A}}$PEPTIDE1,PEPTIDE1,1:R1-3:R2$$$V2.0"),
    ]
    .into_iter()
    .map(|h| (h.clone(), paste(&h)))
    .collect();
    // cyclo(Gly-Ala-Phe-Leu-Pro) with a methyl drawn on the Ala label.
    let mut drawn = paste("PEPTIDE1{G.A.F.L.P}$PEPTIDE1,PEPTIDE1,1:R1-5:R2$$$V2.0");
    let ala = drawn.atoms.iter().position(|a| a.e == "Ala").unwrap();
    let p = drawn.atoms[ala].p;
    let m = drawn.add(p + emath::vec2(0., -20.), "C");
    drawn.link(ala, m, 1);
    cases.push(("methyl on Ala in a ring".into(), drawn));
    for (name, d) in cases {
        crate::monomer_libs::reset_test_state();
        assert!(!residues(&d).is_empty(), "{name}: pasted as atoms");
        let want = helm(&d);
        assert!(want.contains("[*:") && want.contains(":R1-") && want.contains(":R2"), "{name}: {want}");
        let f = hill(&elements(&d));
        let xml = d.cdxml();
        assert!(!xml.contains(r#"NodeType="Nickname""#), "{name}: text-label form");
        assert_eq!(connectivities(&xml).iter().filter(|c| *c == "Cyclic").count(), 1, "{name}");
        for (ext, back) in round_trip(&d) {
            assert!(crate::inline_chain::same_helm(&helm(&back), &want), "{name} ({ext}): {} vs {want}", helm(&back));
            assert_eq!(hill(&elements(&back)), f, "{name} ({ext})");
            let again = back.cdxml();
            assert_eq!(connectivities(&again).iter().filter(|c| *c == "Cyclic").count(), 1, "{name} ({ext}) again");
            assert!(crate::inline_chain::same_helm(&helm(&Doc::parse(&again, "cdxml").unwrap()), &want), "{name} ({ext}) twice");
        }
    }
}

/// The ring is laid out wide enough for the inline residue: no drawn atom of
/// it sits on a residue label, and the residues stay on one circle.
#[test]
fn inline_residue_has_room_in_the_ring() {
    crate::monomer_libs::reset_test_state();
    for h in [cyclic_ac(), format!("PEPTIDE1{{{NME_LEU}.G.A.F.L}}$PEPTIDE1,PEPTIDE1,1:R1-5:R2$$$V2.0")] {
        let d = paste(&h);
        let rs = residues(&d);
        let drawn: Vec<usize> = (0..d.atoms.len()).filter(|i| !rs.contains(i)).collect();
        let step = crate::biopoly::step(&d);
        let closest = rs.iter().flat_map(|&r| drawn.iter().map(move |&a| (r, a))).map(|(r, a)| (d.atoms[r].p - d.atoms[a].p).length()).fold(f32::MAX, f32::min);
        // The atoms bonded to a label are one bond away; none nearer than
        // half a step.
        assert!(closest > step * 0.5, "{h}: an atom {closest} from a label (step {step})");
        // Consecutive residues are at least a step apart.
        for w in rs.windows(2) {
            assert!((d.atoms[w[0]].p - d.atoms[w[1]].p).length() > step * 0.9, "{h}");
        }
    }
}

/// AC: the cyclic strand `RNA1{R(A)P.R(C)P}` pastes as two residues, copies
/// back as the same HELM, and is written in the monomer form (sugar, base
/// and phosphate nodes) with one `Cyclic` bond; it reads back as the same
/// HELM and formula through CDXML and CDX. Longer DNA and RNA rings too.
#[test]
fn cyclic_strands_close_with_cyclic() {
    let cases = [
        (CYCLIC_RNA, 2),
        ("RNA1{R(A)P.R(C)P.R(G)P}$RNA1,RNA1,1:R1-9:R2$$$V2.0", 3),
        ("RNA1{[dR](A)P.[dR](C)P.[dR](G)P.[dR](T)P}$RNA1,RNA1,1:R1-12:R2$$$V2.0", 4),
    ];
    for (h, n) in cases {
        crate::monomer_libs::reset_test_state();
        let d = paste(h);
        assert_eq!(residues(&d).len(), n, "{h}: {:?}", d.atoms.iter().map(|a| a.e.as_str()).collect::<Vec<_>>());
        assert_eq!(d.atoms.len(), n, "{h}: residues only");
        assert_eq!(d.analyze().formula(), full_formula(h), "{h}");
        assert_eq!(helm(&d), h);
        let xml = d.cdxml();
        assert!(xml.contains(r#"NodeType="Monomer""#) && !xml.contains(r#"NodeType="Nickname""#), "{h}");
        let conns = connectivities(&xml);
        assert_eq!(conns.iter().filter(|c| *c == "Cyclic").count(), 1, "{h}: {conns:?}");
        // Sugar → phosphate links, and a base on every sugar.
        assert_eq!(conns.iter().filter(|c| *c == "Staggered").count(), 2 * n - 1, "{h}: {conns:?}");
        assert_eq!(conns.iter().filter(|c| *c == "Linear").count(), n, "{h}: {conns:?}");
        assert!(!xml.contains("Terminus"), "{h}: a ring has no termini");
        for (ext, back) in round_trip(&d) {
            assert_eq!(helm(&back), h, "{h} ({ext})");
            assert_eq!(back.analyze().formula(), d.analyze().formula(), "{h} ({ext})");
            assert_eq!(connectivities(&back.cdxml()).iter().filter(|c| *c == "Cyclic").count(), 1, "{h} ({ext}) again");
        }
    }
    // An open strand is as before: no `Cyclic` bond.
    crate::monomer_libs::reset_test_state();
    let open = paste("RNA1{R(A)P.R(C)P.R(G)}$$$$V2.0");
    assert!(!connectivities(&open.cdxml()).iter().any(|c| c == "Cyclic"));
}

/// ChemDraw's own ring (fixture 41d) reads as before, and Bondpaper's ring
/// of library residues still writes the `Cyclic` bond from the last residue
/// to the first, as the fixture has it.
#[test]
fn fixture_41d_direction_is_kept() {
    crate::monomer_libs::reset_test_state();
    let fixture = std::fs::read_to_string(authored().join("41d_helm_cyclic.cdxml")).unwrap();
    let theirs = cyclic_ends(&fixture);
    assert_eq!(theirs, [(Some("5".to_string()), Some("1".to_string()))]);
    let d = paste("PEPTIDE1{G.A.F.L.P}$PEPTIDE1,PEPTIDE1,1:R1-5:R2$$$V2.0");
    assert_eq!(cyclic_ends(&d.cdxml()), theirs);
    let f = Doc::parse(&fixture, "cdxml").unwrap();
    assert_eq!(full_formula(&helm(&f)), full_formula("PEPTIDE1{G.A.F.L.P}$PEPTIDE1,PEPTIDE1,1:R1-5:R2$$$V2.0"));
}

/// R18-1 meets R18-2: a protecting group drawn on a residue label inside a
/// head-to-tail ring goes on the side chain (Boc on Lys, tBu on Asp, a methyl
/// on Lys, Asp or Tyr), copies as a ring with one inline residue, is written with one
/// `Cyclic` bond and reads back from CDXML and CDX as the same ring.
#[test]
fn protected_residue_in_a_ring_round_trips() {
    for (ring, on, group) in [
        ("PEPTIDE1{G.A.K.F.L}$PEPTIDE1,PEPTIDE1,1:R1-5:R2$$$V2.0", "Lys", "Boc"),
        ("PEPTIDE1{G.D.A.F.L}$PEPTIDE1,PEPTIDE1,1:R1-5:R2$$$V2.0", "Asp", "tBu"),
        ("PEPTIDE1{G.A.K.F.L}$PEPTIDE1,PEPTIDE1,1:R1-5:R2$$$V2.0", "Lys", "C"),
        ("PEPTIDE1{G.D.A.F.L}$PEPTIDE1,PEPTIDE1,1:R1-5:R2$$$V2.0", "Asp", "C"),
        ("PEPTIDE1{G.A.Y.F.L}$PEPTIDE1,PEPTIDE1,1:R1-5:R2$$$V2.0", "Tyr", "C"),
    ] {
        crate::monomer_libs::reset_test_state();
        let name = format!("{group} on {on} in {ring}");
        let mut d = paste(ring);
        let r = d.atoms.iter().position(|a| a.e == on).unwrap();
        let p = d.atoms[r].p;
        let g = d.add(p + emath::vec2(0., -30.), group);
        d.link(r, g, 1);
        let want = helm(&d);
        assert_eq!(want.matches("[*:").count(), 2, "{name}: {want}");
        assert!(want.contains(":R1-") && want.contains(":R2"), "{name}: {want}");
        assert_eq!(full_formula(&want), hill(&elements(&d)), "{name}: {want}");
        let xml = d.cdxml();
        assert!(!xml.contains(r#"NodeType="Nickname""#), "{name}: text-label form");
        assert_eq!(connectivities(&xml).iter().filter(|c| *c == "Cyclic").count(), 1, "{name}");
        assert_eq!(crate::tests_r17_1::inline_skeleton(&xml).len(), 1, "{name}");
        for (ext, back) in round_trip(&d) {
            assert!(crate::inline_chain::same_helm(&helm(&back), &want), "{name} ({ext}): {} vs {want}", helm(&back));
            assert_eq!(hill(&elements(&back)), hill(&elements(&d)), "{name} ({ext})");
        }
    }
}

/// CHEM units stay in the text-label form until a ChemDraw-authored fixture
/// of a CHEM node exists (backlog18 R18-2: "only after the fixture
/// exists"). This test fails as a reminder once such a fixture is added.
#[test]
fn chem_units_wait_for_a_chemdraw_fixture() {
    let dir = authored();
    let Ok(entries) = std::fs::read_dir(&dir) else { return };
    for e in entries.flatten() {
        let p = e.path();
        if p.extension().and_then(|x| x.to_str()) != Some("cdxml") {
            continue;
        }
        let text = std::fs::read_to_string(&p).unwrap_or_default();
        let chem = crate::monomer_write::node_symbols(&text).iter().any(|(k, _)| *k == crate::monomers::PolymerType::Chem);
        assert!(!chem, "{}: a ChemDraw CHEM node exists now; write CHEM units in the monomer form (R18-2)", p.display());
    }
}

/// Damaged ring connections and strands never panic and never claim a ring
/// they cannot draw.
#[test]
fn damaged_ring_helm_is_harmless() {
    crate::monomer_libs::reset_test_state();
    for h in [
        "RNA1{R(A)P}$RNA1,RNA1,1:R1-3:R2$$$V2.0",
        "RNA1{R(A)P.R(C)}$RNA1,RNA1,1:R1-5:R2$$$V2.0",
        "RNA1{R(A)P.R(C)P}$RNA1,RNA1,1:R1-6:R2|RNA1,RNA1,6:R2-1:R1$$$V2.0",
        "RNA1{R(A)P.R(C)P}$RNA1,RNA1,1:R2-6:R1$$$V2.0",
        "RNA1{R(A)P.R(C)P}$RNA1,RNA1,1:R1-99:R2$$$V2.0",
        "PEPTIDE1{G.[CC(C)C[C@H](N(C)[*:1])C([*:2])=O]}$PEPTIDE1,PEPTIDE1,1:R1-2:R2$$$V2.0",
        "PEPTIDE1{G.[CC(C)C[C@H](N(C)[*:1])C([*:2])=O].A}$PEPTIDE1,PEPTIDE1,2:R1-3:R2$$$V2.0",
        "PEPTIDE1{[C[*:1]].A.G}$PEPTIDE1,PEPTIDE1,1:R1-3:R2$$$V2.0",
    ] {
        if let Ok((d, _)) = crate::residue_lib::paste(h, &Doc::default()) {
            if let Ok(full) = crate::helm_build::structure(h, crate::monomers::global()) {
                assert_eq!(d.analyze().formula(), full.analyze().formula(), "{h}");
            }
            let xml = d.cdxml();
            let back = Doc::parse(&xml, "cdxml").unwrap();
            assert_eq!(hill(&elements(&back)), hill(&elements(&d)), "{h}");
        }
    }
}

/// Writes the R18-2 check files for the window (CDXML and CDX, and
/// `r18_2_check.txt` with formula, Copy As HELM and the number of `Cyclic`
/// bonds). Run with `BONDPAPER_CHECK_DIR=<dir> cargo test --release
/// tests_r18_2::write_r18_2_check_files -- --ignored`.
#[test]
#[ignore]
fn write_r18_2_check_files() {
    let out = std::env::var("BONDPAPER_CHECK_DIR").map(PathBuf::from).unwrap_or_else(|_| std::env::temp_dir().join("r18_check"));
    std::fs::create_dir_all(&out).unwrap();
    let mut txt = String::from("file\tformula\tCopy As HELM\tCyclic bonds\n");
    crate::monomer_libs::reset_test_state();
    let mut drawn = paste("PEPTIDE1{G.A.F.L.P}$PEPTIDE1,PEPTIDE1,1:R1-5:R2$$$V2.0");
    let ala = drawn.atoms.iter().position(|a| a.e == "Ala").unwrap();
    let p = drawn.atoms[ala].p;
    let m = drawn.add(p + emath::vec2(0., -20.), "C");
    drawn.link(ala, m, 1);
    for (name, d) in [
        ("cyclic_inline_nme_leu", paste(&cyclic_ac())),
        ("cyclic_methyl_on_ala", drawn),
        ("cyclic_rna_2", paste(CYCLIC_RNA)),
        ("cyclic_dna_4", paste("RNA1{[dR](A)P.[dR](C)P.[dR](G)P.[dR](T)P}$RNA1,RNA1,1:R1-12:R2$$$V2.0")),
    ] {
        let xml = crate::savefmt::encode(&d, "cdxml", true, "").unwrap();
        let cyclic = String::from_utf8_lossy(&xml).matches(r#"Connectivity="Cyclic""#).count();
        std::fs::write(out.join(format!("{name}.cdxml")), &xml).unwrap();
        std::fs::write(out.join(format!("{name}.cdx")), crate::savefmt::encode(&d, "cdx", true, "").unwrap()).unwrap();
        txt += &format!("{name}\t{}\t{}\t{cyclic}\n", hill(&elements(&d)), helm(&d));
    }
    std::fs::write(out.join("r18_2_check.txt"), txt).unwrap();
}
