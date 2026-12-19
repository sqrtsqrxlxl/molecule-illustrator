//! R14-2: biopolymer state in the reference program's own file form.
//!
//! - Bridge attachment points as connection points of the residue nodes
//!   with `BondOrdering`, not the private `BondpaperBridgePoints`.
//! - Linear Peptide and line breaks as the layout, not the private
//!   `BondpaperLinearPeptide` / `BondpaperLineBreak`.
//! - Older files with the private names still read.
use crate::bio_display;
use crate::biopoly;
use crate::editor::Editor;
use crate::model::Doc;

fn chain(labels: &[&str]) -> Doc {
    let v: Vec<String> = labels.iter().map(|s| (*s).to_string()).collect();
    biopoly::build(&v, Default::default(), &Default::default()).unwrap_or_else(|e| panic!("{e}"))
}
fn formula(d: &Doc) -> String {
    crate::labels::expanded(d).analyze().formula()
}
fn helm(d: &Doc) -> String {
    crate::helm_read::helm_of(d).unwrap_or_else(|e| panic!("{e}"))
}
fn reopened(d: &Doc) -> Vec<(&'static str, Doc)> {
    vec![
        ("cdxml", Doc::parse(&d.cdxml(), "cdxml").unwrap()),
        ("cdx", Doc::from_cdx(&d.to_cdx().unwrap()).unwrap()),
        ("bond", Doc::parse(&serde_json::to_string(d).unwrap(), "bond").unwrap()),
    ]
}
/// Every `Bondpaper…` attribute name in `xml`.
fn private_names(xml: &str) -> Vec<String> {
    let mut out: Vec<String> = vec![];
    let mut rest = xml;
    while let Some(at) = rest.find(" Bondpaper") {
        let name: String = rest[at + 1..].chars().take_while(|c| c.is_ascii_alphanumeric()).collect();
        if !out.contains(&name) {
            out.push(name)
        }
        rest = &rest[at + 1..];
    }
    out
}
/// The private names allowed in a fresh biopolymer CDXML: the root markers
/// that say who wrote the file (`crate::clean_attrs::ROOT_MARKERS`).
fn only_root_markers(xml: &str, what: &str) {
    for n in private_names(xml) {
        assert!(crate::clean_attrs::ROOT_MARKERS.contains(&n.as_str()), "{what}: private {n}");
        let root = &xml[..xml.find("<page").unwrap_or(xml.len())];
        assert!(root.contains(&format!(" {n}=")), "{what}: {n} off the root");
    }
}
fn bridge(d: &Doc) -> usize {
    (0..d.bonds.len()).find(|&k| biopoly::is_cross_link(d, k)).expect("a bridge")
}
/// Each node with a `BondOrdering` lists one bond per connection point of
/// its inner fragment, each a bond of that node.
fn check_ports(xml: &str, what: &str) {
    let doc = roxmltree::Document::parse(xml).unwrap();
    for n in doc.descendants().filter(|n| n.attribute("BondOrdering").is_some()) {
        let ids: Vec<&str> = n.attribute("BondOrdering").unwrap().split_whitespace().collect();
        let f = n.children().find(|c| c.has_tag_name("fragment")).unwrap();
        let ports = f.children().filter(|c| c.attribute("NodeType") == Some("ExternalConnectionPoint")).count();
        assert_eq!(ports, ids.len(), "{what}");
        let me = n.attribute("id").unwrap();
        for id in ids {
            let b = doc.descendants().find(|b| b.has_tag_name("b") && b.attribute("id") == Some(id)).unwrap_or_else(|| panic!("{what}: bond {id}"));
            assert!(b.attribute("B") == Some(me) || b.attribute("E") == Some(me), "{what}: {id}");
        }
    }
}
/// The residue nodes' `BondOrdering` values.
fn orderings(xml: &str) -> Vec<String> {
    let doc = roxmltree::Document::parse(xml).unwrap();
    doc.descendants().filter_map(|n| n.attribute("BondOrdering").map(String::from)).collect()
}

/// Each kind of bridge the Attachments dialog makes is written with the
/// reference program's connection points and `BondOrdering` and nothing
/// private; CDXML and CDX read the same points, HELM and formula back.
#[test]
fn bridges_are_written_in_the_reference_form() {
    type Case<'a> = (&'a [&'a str], usize, u8, usize, u8, &'a str);
    let cases: &[Case] = &[
        (&["Lys", "Gly", "Gly", "Ala"], 0, 3, 3, 2, "PEPTIDE1{K.G.G.A}$PEPTIDE1,PEPTIDE1,1:R3-4:R2$$$V2.0"),
        (&["Ala", "Lys", "Gly", "Asp"], 1, 3, 3, 3, "PEPTIDE1{A.K.G.D}$PEPTIDE1,PEPTIDE1,2:R3-4:R3$$$V2.0"),
        (&["Cys", "Gly", "Cys"], 0, 3, 2, 3, "PEPTIDE1{C.G.C}$PEPTIDE1,PEPTIDE1,1:R3-3:R3$$$V2.0"),
        (&["Gly", "Gly", "Asp", "Lys"], 0, 1, 2, 3, "PEPTIDE1{G.G.D.K}$PEPTIDE1,PEPTIDE1,1:R1-3:R3$$$V2.0"),
        (&["Lys", "Gly", "Asp"], 0, 3, 2, 2, "PEPTIDE1{K.G.D}$PEPTIDE1,PEPTIDE1,1:R3-3:R2$$$V2.0"),
    ];
    for &(labels, a, ra, b, rb, want) in cases {
        let mut d = chain(labels);
        let c = biopoly::chain_at(&d, 0).unwrap();
        biopoly::cross_link_at(&mut d, c.residues[a], ra, c.residues[b], rb).unwrap_or_else(|e| panic!("{labels:?}: {e}"));
        assert_eq!(helm(&d), want, "{labels:?}");
        let f = formula(&d);
        let xml = d.cdxml();
        only_root_markers(&xml, want);
        assert!(!xml.contains("BondpaperBridgePoints"), "{want}");
        // Every residue node lists its bonds, one per connection point.
        assert_eq!(orderings(&xml).len(), labels.len(), "{want}");
        check_ports(&xml, want);
        for (how, r) in reopened(&d) {
            let k = bridge(&r);
            let p = biopoly::bridge_points(&r, k).unwrap();
            let Some(want_p) = biopoly::bridge_points(&d, bridge(&d)) else { panic!() };
            // The bond may be read the other way round.
            let flipped = (want_p.1, want_p.0);
            let same_dir = r.atoms[r.bonds[k].0].e == d.atoms[d.bonds[bridge(&d)].0].e;
            assert!(p == want_p || (!same_dir && p == flipped) || (p == flipped && labels[a] == labels[b]), "{how} {want}: {p:?}");
            assert_eq!(helm(&r), want, "{how}");
            assert_eq!(formula(&r), f, "{how}");
        }
    }
}

/// The connection point a bond takes is the one `BondOrdering` pairs it
/// with: the same node with its ordering reversed reads other points.
/// A document without Bondpaper's root markers (as the reference program
/// writes it) is read the same way.
#[test]
fn bond_ordering_decides_the_points() {
    let mut d = chain(&["Lys", "Gly", "Gly", "Ala"]);
    let c = biopoly::chain_at(&d, 0).unwrap();
    biopoly::cross_link_at(&mut d, c.residues[0], 3, c.residues[3], 2).unwrap();
    // The text-label form, which ChemDraw's own Samples use (since R16-1
    // Bondpaper writes a library chain as monomer nodes: tests_r16_1).
    let xml = crate::monomer_write::text_label_form(|| d.cdxml());
    // As the reference program would write it: no Bondpaper root markers.
    let mut foreign = xml.clone();
    for m in crate::clean_attrs::ROOT_MARKERS {
        while let Some(at) = foreign.find(&format!(" {m}=\"")) {
            let end = foreign[at + m.len() + 3..].find('"').unwrap() + at + m.len() + 4;
            foreign.replace_range(at..end, "");
        }
    }
    let r = Doc::parse(&foreign, "cdxml").unwrap();
    assert!(r.source.is_some(), "read as the reference program's document");
    assert_eq!(biopoly::bridge_points(&r, bridge(&r)), Some((3, 2)));
    assert_eq!(helm(&r), helm(&d));
    // The lysine's ordering reversed: its bridge now takes the R1 point.
    let ords = orderings(&xml);
    let lys = ords.iter().find(|o| o.split_whitespace().count() == 3).unwrap().clone();
    let rev: Vec<&str> = lys.split_whitespace().rev().collect();
    let swapped = xml.replacen(&format!(r#"BondOrdering="{lys}""#), &format!(r#"BondOrdering="{}""#, rev.join(" ")), 1);
    assert_ne!(swapped, xml);
    let r = Doc::parse(&swapped, "cdxml").unwrap();
    assert_ne!(biopoly::bridge_points(&r, bridge(&r)), Some((3, 2)));
}

/// Files written before R14-2 keep their private names and are read as
/// before: bridge points, Linear Peptide and line breaks.
#[test]
fn old_private_names_still_read() {
    let mut d = chain(&["Lys", "Gly", "Asp"]);
    let c = biopoly::chain_at(&d, 0).unwrap();
    biopoly::cross_link_at(&mut d, c.residues[0], 3, c.residues[2], 2).unwrap();
    // Older files are in the text-label form.
    let xml = crate::monomer_write::text_label_form(|| d.cdxml());
    // The old form: no BondOrdering, the private attribute on the bridge.
    let mut old = xml.clone();
    while let Some(at) = old.find(" BondOrdering=\"") {
        let end = old[at + 15..].find('"').unwrap() + at + 16;
        old.replace_range(at..end, "");
    }
    let at = old.find(r#"Connectivity="Bridged""#).unwrap();
    old.insert_str(at, r#"BondpaperBridgePoints="3,2" "#);
    let r = Doc::parse(&old, "cdxml").unwrap();
    assert_eq!(biopoly::bridge_points(&r, bridge(&r)), Some((3, 2)));
    assert_eq!(helm(&r), helm(&d));
    // Without either form the bridge is a side-chain pair, as before.
    let bare = old.replace(r#"BondpaperBridgePoints="3,2" "#, "");
    let r = Doc::parse(&bare, "cdxml").unwrap();
    assert_eq!(biopoly::bridge_points(&r, bridge(&r)), Some((3, 3)));

    // Linear Peptide and a line break in the old private form, on a chain
    // whose positions say neither.
    let d = chain(&["Ala", "Gly", "Ser", "Thr", "Val"]);
    let xml = crate::monomer_write::text_label_form(|| d.cdxml());
    let lin = xml.replacen(r#"SequenceType="#, r#"BondpaperLinearPeptide="yes" SequenceType="#, 1);
    let r = Doc::parse(&lin, "cdxml").unwrap();
    let rc = biopoly::chains(&r)[0].clone();
    assert!(bio_display::of_chain(&r, &rc).linear);
    let second = biopoly::chains(&d)[0].residues[1];
    let node = format!(r#"<n id="{}" "#, second + 2);
    let brk = xml.replacen(&node, &format!(r#"<n id="{}" BondpaperLineBreak="yes" "#, second + 2), 1);
    assert_ne!(brk, xml);
    let r = Doc::parse(&brk, "cdxml").unwrap();
    let rc = biopoly::chains(&r)[0].clone();
    assert!(bio_display::line_break(&r, rc.residues[1]));
}

fn editor(d: Doc) -> Editor {
    Editor { doc: d, ..Default::default() }
}

/// Line breaks and Linear Peptide are kept in the layout: nothing private
/// is written, and Bondpaper's own documents get them back from where the
/// residues sit (CDXML and CDX; `.bond` keeps them anyway).
#[test]
fn linear_peptide_and_line_breaks_are_the_layout() {
    let ctx = eframe::egui::Context::default();
    let ten = ["Ala", "Gly", "Ser", "Thr", "Val", "Leu", "Ile", "Phe", "Tyr", "Trp"];
    // A line break after the third residue.
    let mut e = editor(chain(&ten));
    let c = biopoly::chains(&e.doc)[0].clone();
    e.selection.atoms = vec![c.residues[2]];
    e.exec(crate::commands::Cmd::BioLineBreak, &ctx);
    assert!(bio_display::line_break(&e.doc, c.residues[2]));
    let xml = e.doc.cdxml();
    only_root_markers(&xml, "line break");
    for (how, r) in reopened(&e.doc) {
        let rc = biopoly::chains(&r)[0].clone();
        let breaks: Vec<usize> = (0..rc.len()).filter(|&k| bio_display::line_break(&r, rc.residues[k])).collect();
        assert_eq!(breaks, [2], "{how}");
        assert!(!bio_display::of_chain(&r, &rc).linear, "{how}");
        // Clean Up lays it out the same way again.
        let before: Vec<_> = rc.residues.iter().map(|&i| r.atoms[i].p - r.atoms[rc.residues[0]].p).collect();
        let mut again = r.clone();
        biopoly::layout(&mut again, &rc);
        let after: Vec<_> = rc.residues.iter().map(|&i| again.atoms[i].p - again.atoms[rc.residues[0]].p).collect();
        assert!(before.iter().zip(&after).all(|(a, b)| (*a - *b).length() < 0.5), "{how}");
    }
    // Two breaks.
    e.selection.atoms = vec![c.residues[6]];
    e.exec(crate::commands::Cmd::BioLineBreak, &ctx);
    let r = Doc::parse(&e.doc.cdxml(), "cdxml").unwrap();
    let rc = biopoly::chains(&r)[0].clone();
    let breaks: Vec<usize> = (0..rc.len()).filter(|&k| bio_display::line_break(&r, rc.residues[k])).collect();
    assert_eq!(breaks, [2, 6]);

    // Linear Peptide on a chain longer than a row.
    let mut e = editor(chain(&ten));
    e.doc.display.bio.wrap = 4;
    let c = biopoly::chains(&e.doc)[0].clone();
    biopoly::layout(&mut e.doc, &c);
    e.selection.atoms = vec![c.residues[0]];
    assert!(!e.bio_linear_on());
    e.exec(crate::commands::Cmd::BioLinearPeptide, &ctx);
    assert!(e.bio_linear_on());
    let xml = e.doc.cdxml();
    only_root_markers(&xml, "linear");
    for (how, r) in reopened(&e.doc) {
        let rc = biopoly::chains(&r)[0].clone();
        assert!(bio_display::of_chain(&r, &rc).linear, "{how}");
        assert_eq!(r.display.bio.wrap, 4, "{how}");
    }
    // Off again: the rows come back and nothing is read as linear.
    e.exec(crate::commands::Cmd::BioLinearPeptide, &ctx);
    assert!(!e.bio_linear_on());
    for (how, r) in reopened(&e.doc) {
        let rc = biopoly::chains(&r)[0].clone();
        assert!(!bio_display::of_chain(&r, &rc).linear, "{how}");
        assert!(rc.residues.iter().all(|&i| !bio_display::line_break(&r, i)), "{how}");
    }
    // A plain chain reads as plain.
    let d = chain(&ten);
    for (how, r) in reopened(&d) {
        let rc = biopoly::chains(&r)[0].clone();
        assert!(!bio_display::of_chain(&r, &rc).linear, "{how}");
        assert!(rc.residues.iter().all(|&i| !bio_display::line_break(&r, i)), "{how}");
    }
}

/// Fresh biopolymer documents of every kind Bondpaper makes carry no
/// private attribute but the root markers, except the documented minimum
/// (a second link on one bond, Color by Monomer Type, document monomers,
/// BLOBs), which this set does not use.
#[test]
fn fresh_biopolymer_cdxml_has_only_root_markers() {
    let mut docs: Vec<(&str, Doc)> = vec![];
    let helms = [
        "PEPTIDE1{C.K.[dA].[Aib].D.C}$PEPTIDE1,PEPTIDE1,1:R3-6:R3|PEPTIDE1,PEPTIDE1,2:R3-5:R3$$$V2.0",
        "PEPTIDE1{A.G}$PEPTIDE1,PEPTIDE1,1:R1-2:R2$$$V2.0",
        "PEPTIDE1{K.A.A.E}$PEPTIDE1,PEPTIDE1,1:R1-4:R2|PEPTIDE1,PEPTIDE1,1:R3-4:R3$$$V2.0",
        "PEPTIDE1{A.K.E.G}$PEPTIDE1,PEPTIDE1,2:R3-3:R3$$$V2.0",
        "PEPTIDE1{A.G.S.T.V}$PEPTIDE1,PEPTIDE1,1:R1-5:R2$$$V2.0",
        "PEPTIDE1{[ac].A.G}$$$$V2.0",
        "RNA1{[dR](A)P.[dR](C)P.[dR](G)P.[dR](T)}$$$$V2.0",
        "RNA1{R(A)P.R(C)P.R(G)P.R(U)}$$$$V2.0",
        "PEPTIDE1{C.G.C}|PEPTIDE2{C.A.C}$PEPTIDE1,PEPTIDE2,1:R3-1:R3$$$V2.0",
    ];
    for h in helms {
        let (d, residues) = crate::residue_lib::paste(h, &Doc::default()).unwrap_or_else(|e| panic!("{h}: {e}"));
        assert!(residues, "{h}");
        docs.push((h, d));
    }
    let mut one = chain(&["Ala", "Cys", "Asp"]);
    one.display.bio.one_letter = true;
    docs.push(("one letter", one));
    for (what, d) in &docs {
        let xml = d.cdxml();
        only_root_markers(&xml, what);
        check_ports(&xml, what);
        for (how, r) in reopened(d) {
            assert_eq!(formula(&r), formula(d), "{what} {how}");
            assert_eq!(crate::helm_read::helm_of(&r).ok(), crate::helm_read::helm_of(d).ok(), "{what} {how}");
            assert_eq!(biopoly::chains(&r).len(), biopoly::chains(d).len(), "{what} {how}");
        }
    }
}

/// Bridges in the reference program's own samples read through the same
/// form: every bridge of Human Insulin and Vasopressin Peptides is a
/// side-chain pair (skipped when ChemDraw is not installed).
#[test]
fn installed_sample_bridges_read_as_side_chain_pairs() {
    let Some(base) = std::env::var_os("ProgramData") else { return };
    let dir = std::path::Path::new(&base).join("RevvitySignalsSoftware/ChemDrawApplications/ChemDraw/Samples");
    for name in ["Human Insulin.cdxml", "Vasopressin Peptides.cdxml"] {
        let Ok(text) = std::fs::read_to_string(dir.join(name)) else { continue };
        let d = Doc::parse(&text, "cdxml").unwrap();
        let bridges: Vec<usize> = (0..d.bonds.len()).filter(|&k| biopoly::is_cross_link(&d, k)).collect();
        assert!(!bridges.is_empty(), "{name}");
        for k in bridges {
            assert_eq!(biopoly::bridge_points(&d, k), Some((3, 3)), "{name}");
        }
    }
}

/// A second link between two residues that are already bonded (a cyclic
/// dipeptide, a bridge between neighbours) is written as a bond of its own
/// listed in both nodes' `BondOrdering`, read back onto the first bond
/// with its points; older files' `BondpaperAlsoPoints` still read.
#[test]
fn a_second_link_is_a_second_bond() {
    for (h, want) in [
        ("PEPTIDE1{A.G}$PEPTIDE1,PEPTIDE1,1:R1-2:R2$$$V2.0", "Cyclic"),
        ("PEPTIDE1{A.K.E.G}$PEPTIDE1,PEPTIDE1,2:R3-3:R3$$$V2.0", "Bridged"),
    ] {
        let (d, residues) = crate::residue_lib::paste(h, &Doc::default()).unwrap();
        assert!(residues, "{h}");
        let k = (0..d.bonds.len()).find(|&k| d.meta(k).also.is_some()).expect("a second link");
        let xml = d.cdxml();
        assert!(!xml.contains("BondpaperAlsoPoints"), "{h}");
        let doc = roxmltree::Document::parse(&xml).unwrap();
        let (a, b) = ((d.bonds[k].0 + 2).to_string(), (d.bonds[k].1 + 2).to_string());
        let pair: Vec<_> = doc.descendants().filter(|n| n.has_tag_name("b") && n.attribute("B") == Some(a.as_str()) && n.attribute("E") == Some(b.as_str())).collect();
        assert_eq!(pair.len(), 2, "{h}");
        assert_eq!(pair[1].attribute("Connectivity"), Some(want), "{h}");
        for (how, r) in reopened(&d) {
            let rk = (0..r.bonds.len()).find(|&k| r.meta(k).also.is_some()).unwrap_or_else(|| panic!("{h} {how}"));
            assert_eq!(r.meta(rk).also, d.meta(k).also, "{h} {how}");
            assert_eq!(helm(&r), helm(&d), "{h} {how}");
            assert_eq!(formula(&r), formula(&d), "{h} {how}");
        }
        // The old private form (older files are in the text-label form).
        let xml = crate::monomer_write::text_label_form(|| d.cdxml());
        let doc = roxmltree::Document::parse(&xml).unwrap();
        let pair: Vec<_> = doc.descendants().filter(|n| n.has_tag_name("b") && n.attribute("B") == Some(a.as_str()) && n.attribute("E") == Some(b.as_str())).collect();
        let id = pair[1].attribute("id").unwrap();
        let mut old = xml.replace(r#" BondOrdering="#, " Unused=");
        let second = old.find(&format!(r#"<b id="{id}""#)).unwrap();
        let end = old[second..].find("/>").unwrap() + second + 2;
        old.replace_range(second..end, "");
        let (x, y) = d.meta(k).also.unwrap();
        let first = old.find(&format!(r#"B="{a}" E="{b}""#)).unwrap();
        old.insert_str(first, &format!(r#"BondpaperAlsoPoints="{x},{y}" "#));
        let r = Doc::parse(&old, "cdxml").unwrap();
        assert_eq!(helm(&r), helm(&d), "{h} old");
    }
}

/// The reference program's own rows are not taken for Bondpaper's layout:
/// no chain of an installed sample reads as Linear Peptide or with line
/// breaks (skipped when ChemDraw is not installed).
#[test]
fn installed_samples_get_no_layout_switches() {
    let Some(base) = std::env::var_os("ProgramData") else { return };
    let dir = std::path::Path::new(&base).join("RevvitySignalsSoftware/ChemDrawApplications/ChemDraw/Samples");
    let Ok(entries) = std::fs::read_dir(&dir) else { return };
    let mut chains = 0;
    for e in entries.flatten() {
        let path = e.path();
        if path.extension().and_then(|x| x.to_str()) != Some("cdxml") {
            continue;
        }
        let Ok(text) = std::fs::read_to_string(&path) else { continue };
        let Ok(d) = Doc::parse(&text, "cdxml") else { continue };
        for c in biopoly::chains(&d) {
            chains += 1;
            assert!(!bio_display::of_chain(&d, &c).linear, "{path:?}");
            assert!(c.residues.iter().all(|&i| !bio_display::line_break(&d, i)), "{path:?}");
        }
    }
    assert!(chains > 10 || chains == 0, "{chains}");
}

/// Fixture 41 (`41_biopolymers.cdxml`, authored in ChemDraw by the lead)
/// and 42 (`42_chemdraw_helm.txt`, ChemDraw's Copy As HELM of each chain,
/// one per line): Bondpaper's resave has no open difference in the
/// attribute comparison of `tests_r11_a4`, every chain is found, and the
/// HELM Bondpaper copies from the fixture is one of ChemDraw's. Skipped
/// until the fixtures exist.
#[test]
fn chemdraw_fixture_41_resaves_cleanly_and_copies_chemdraws_helm() {
    let dir = std::path::PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("tests/fixtures/chemdraw_authored");
    let Ok(orig) = std::fs::read_to_string(dir.join("41_biopolymers.cdxml")) else { return };
    let (xml, back) = crate::tests_r9_r::resaves(&orig).unwrap();
    let mut table = crate::tests_r11_a4::Table::default();
    table.add("41", "", &crate::tests_r11_a4::diff(&orig, &xml));
    table.add("41", "cdx:", &crate::tests_r11_a4::diff(&orig, &back));
    let open = table.open();
    assert!(open.is_empty(), "{open:#?}\n{}", table.text());
    let d = Doc::parse(&orig, "cdxml").unwrap();
    let cs = biopoly::chains(&d);
    assert!(cs.len() >= 4, "DNA, RNA, the bridged peptide and the ring: {}", cs.len());
    let Ok(helm) = std::fs::read_to_string(dir.join("42_chemdraw_helm.txt")) else { return };
    let want: Vec<&str> = helm.lines().map(str::trim).filter(|l| !l.is_empty()).collect();
    for c in cs {
        let mut part = d.clone();
        let keep: Vec<usize> = c.atoms();
        let gone: Vec<usize> = (0..d.atoms.len()).filter(|i| !keep.contains(i)).collect();
        part.remove(gone);
        let h = crate::helm_read::helm_of(&part).unwrap_or_else(|e| panic!("{e}"));
        assert!(want.contains(&h.as_str()), "{h} not in fixture 42");
    }
}

/// Writes the files for the lead's check in ChemDraw:
/// `BONDPAPER_CHECK_DIR=<dir> <testbin> --ignored --exact tests_r14_2::write_r14_2_check_files`
/// (CDXML and CDX of each case, and `r14_2_check.txt` with HELM and formula).
#[test]
#[ignore]
fn write_r14_2_check_files() {
    let Some(dir) = std::env::var_os("BONDPAPER_CHECK_DIR") else { return };
    let dir = std::path::PathBuf::from(dir);
    std::fs::create_dir_all(&dir).unwrap();
    let ctx = eframe::egui::Context::default();
    let mut cases: Vec<(&str, Doc)> = vec![];
    let link = |labels: &[&str], a: usize, ra: u8, b: usize, rb: u8| {
        let mut d = chain(labels);
        let c = biopoly::chain_at(&d, 0).unwrap();
        biopoly::cross_link_at(&mut d, c.residues[a], ra, c.residues[b], rb).unwrap();
        d
    };
    cases.push(("r14_lactam_side_chain_to_tail", link(&["Lys", "Gly", "Gly", "Ala"], 0, 3, 3, 2)));
    cases.push(("r14_lactam_k_d", link(&["Ala", "Lys", "Gly", "Asp"], 1, 3, 3, 3)));
    cases.push(("r14_head_to_side_chain", link(&["Gly", "Gly", "Asp", "Lys"], 0, 1, 2, 3)));
    cases.push(("r14_disulfide", link(&["Cys", "Gly", "Cys"], 0, 3, 2, 3)));
    for (name, h) in [("r14_cyclic_dipeptide", "PEPTIDE1{A.G}$PEPTIDE1,PEPTIDE1,1:R1-2:R2$$$V2.0"), ("r14_adjacent_k_e", "PEPTIDE1{A.K.E.G}$PEPTIDE1,PEPTIDE1,2:R3-3:R3$$$V2.0")] {
        cases.push((name, crate::residue_lib::paste(h, &Doc::default()).unwrap().0));
    }
    let ten = ["Ala", "Gly", "Ser", "Thr", "Val", "Leu", "Ile", "Phe", "Tyr", "Trp"];
    let mut e = editor(chain(&ten));
    let c = biopoly::chains(&e.doc)[0].clone();
    e.selection.atoms = vec![c.residues[2]];
    e.exec(crate::commands::Cmd::BioLineBreak, &ctx);
    cases.push(("r14_line_break_after_3", e.doc.clone()));
    let mut e = editor(chain(&ten));
    e.doc.display.bio.wrap = 4;
    let c = biopoly::chains(&e.doc)[0].clone();
    biopoly::layout(&mut e.doc, &c);
    e.selection.atoms = vec![c.residues[0]];
    e.exec(crate::commands::Cmd::BioLinearPeptide, &ctx);
    cases.push(("r14_linear_peptide_wrap4", e.doc.clone()));
    let mut txt = String::new();
    for (name, d) in &cases {
        std::fs::write(dir.join(format!("{name}.cdxml")), d.cdxml()).unwrap();
        std::fs::write(dir.join(format!("{name}.cdx")), d.to_cdx().unwrap()).unwrap();
        txt += &format!("{name}\t{}\t{}\n", crate::helm_read::helm_of(d).unwrap_or_default(), formula(d));
    }
    std::fs::write(dir.join("r14_2_check.txt"), txt).unwrap();
}
