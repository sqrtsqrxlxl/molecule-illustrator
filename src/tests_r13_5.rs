//! R13-5: connections and recognition.
//!
//! - The attachment points a residue offers, the Attachments dialog's
//!   proposal for a pair, and the bridges it makes: lactam, side chain to
//!   tail, thioether, ester (not disulfides only).
//! - Contract Residues for DNA and RNA strands and for links other than a
//!   ring closure or a disulfide.
//! - Show Unlinked Branches, written and read in the reference program's
//!   vocabulary.
//! - Monomer recognition: how much of an installed library is recognised
//!   again, and the rest by reason.
use crate::biopoly;
use crate::model::Doc;
use crate::monomers::{Library, PolymerType};

fn lib() -> Library {
    Library::built_in()
}
fn chain(labels: &[&str]) -> Doc {
    let v: Vec<String> = labels.iter().map(|s| (*s).to_string()).collect();
    biopoly::build(&v, Default::default(), &Default::default()).unwrap_or_else(|e| panic!("{e}"))
}
fn labels(d: &Doc) -> Vec<String> {
    biopoly::chain_at(d, 0).map(|c| c.residues.iter().map(|&i| d.atoms[i].e.clone()).collect()).unwrap_or_default()
}
fn helm_of(d: &Doc) -> String {
    crate::helm_read::recognize(d, &lib(), crate::helm_read::global_index())
        .unwrap_or_else(|e| panic!("{e}"))
        .write()
}
fn formula(d: &Doc) -> String {
    crate::labels::expanded(d).analyze().formula()
}

/// Which attachment points each residue offers, and what the dialog
/// proposes for a pair.
#[test]
fn attachment_points_of_residues() {
    let d = chain(&["Cys", "Lys", "Asp"]);
    let c = biopoly::chain_at(&d, 0).unwrap();
    let points = |i: usize| biopoly::attachment_points(&d, i).into_iter().map(|p| p.r).collect::<Vec<u8>>();
    // The first residue offers its N-terminus and its side chain, the last
    // its C-terminus and its side chain, a middle residue only its side chain.
    assert_eq!(points(c.residues[0]), [1, 3]);
    assert_eq!(points(c.residues[1]), [3]);
    assert_eq!(points(c.residues[2]), [2, 3]);
    // Glycine has no side chain, so in the middle of a chain it offers none.
    let g = chain(&["Ala", "Gly", "Ala"]);
    let gc = biopoly::chain_at(&g, 0).unwrap();
    assert!(biopoly::attachment_points(&g, gc.residues[1]).is_empty());
    // Asparagine's side-chain amide is not an attachment point.
    assert_eq!(biopoly::site("Asn", 3), None);
    assert_eq!(biopoly::site("Cys", 3).unwrap().what, "side-chain thiol");
    assert_eq!(biopoly::site("Lys", 3).unwrap().what, "side-chain amine");
    assert_eq!(biopoly::site("Glu", 3).unwrap().what, "side-chain acid");
    assert!(biopoly::site("Glu", 3).unwrap().leaves.is_some());
    assert_eq!(biopoly::site("Ser", 3).unwrap().what, "side-chain hydroxyl");
    // Side chain to side chain first, then side chain to a free backbone point.
    assert_eq!(biopoly::suggest_points(&d, c.residues[1], c.residues[2]), Some((3, 3)));
    // A glycine in the middle has nothing to offer.
    assert_eq!(biopoly::suggest_points(&g, gc.residues[1], gc.residues[2]), None);
    // A lysine and the chain's last residue: side chain to tail.
    assert_eq!(biopoly::suggest_points(&d, c.residues[1], c.residues[2]), Some((3, 3)));
}

/// A lysine–aspartate lactam copies as HELM with an R3-R3 connection and
/// the HELM it gives is the same molecule.
#[test]
fn a_lactam_bridge_copies_as_helm_and_pastes_back() {
    let mut d = chain(&["Ala", "Lys", "Gly", "Asp"]);
    let c = biopoly::chain_at(&d, 0).unwrap();
    let (k, a) = (c.residues[1], c.residues[3]);
    assert_eq!(biopoly::bridge_name(&d, k, 3, a, 3), "lactam");
    biopoly::cross_link_at(&mut d, k, 3, a, 3).unwrap();
    let helm = helm_of(&d);
    assert_eq!(helm, "PEPTIDE1{A.K.G.D}$PEPTIDE1,PEPTIDE1,2:R3-4:R3$$$V2.0");
    let built = crate::helm_build::structure(&helm, &lib()).unwrap();
    assert_eq!(formula(&d), built.analyze().formula());
    // Contract Residues draws the lactam again, with the same formula.
    let mut back = built.clone();
    biopoly::contract(&mut back, &[]).unwrap();
    assert_eq!(labels(&back), ["Ala", "Lys", "Gly", "Asp"]);
    assert_eq!(formula(&back), built.analyze().formula());
    assert_eq!(helm_of(&back), helm);
}

/// A thioether (a cysteine thiol onto a side-chain methylene of another
/// monomer is not in the built-in set, so this checks the two bridges the
/// set can draw) and an ester between a serine and a glutamate.
#[test]
fn other_bridges_the_dialog_makes() {
    // Disulfide: unchanged from round 12.
    let mut ss = chain(&["Cys", "Gly", "Cys"]);
    let c = biopoly::chain_at(&ss, 0).unwrap();
    let (a, b) = (c.residues[0], c.residues[2]);
    assert_eq!(biopoly::bridge_name(&ss, a, 3, b, 3), "disulfide");
    biopoly::cross_link_at(&mut ss, a, 3, b, 3).unwrap();
    assert_eq!(helm_of(&ss), "PEPTIDE1{C.G.C}$PEPTIDE1,PEPTIDE1,1:R3-3:R3$$$V2.0");
    // Ester: a serine hydroxyl on a glutamate side chain.
    let mut es = chain(&["Ser", "Gly", "Glu"]);
    let c = biopoly::chain_at(&es, 0).unwrap();
    let (s, e) = (c.residues[0], c.residues[2]);
    assert_eq!(biopoly::bridge_name(&es, s, 3, e, 3), "ester");
    let before = formula(&es);
    biopoly::cross_link_at(&mut es, s, 3, e, 3).unwrap();
    // The condensation loses one water.
    let after = crate::labels::expanded(&es).analyze();
    assert_ne!(after.formula(), before);
    assert_eq!(after.counts.get("O"), Some(&6));
    // Side chain to tail: a lysine amine on the chain's own C terminus.
    let mut tail = chain(&["Lys", "Gly", "Gly", "Ala"]);
    let c = biopoly::chain_at(&tail, 0).unwrap();
    let (k, last) = (c.residues[0], c.residues[3]);
    assert_eq!(biopoly::bridge_name(&tail, k, 3, last, 2), "lactam");
    biopoly::cross_link_at(&mut tail, k, 3, last, 2).unwrap();
    // The C-terminal OH is gone and the drawing is the macrolactam.
    let c = biopoly::chain_at(&tail, 0).unwrap();
    assert_eq!(c.c_term, None);
    assert_eq!(helm_of(&tail), "PEPTIDE1{K.G.G.A}$PEPTIDE1,PEPTIDE1,1:R3-4:R2$$$V2.0");
    let built = crate::helm_build::structure(&helm_of(&tail), &lib()).unwrap();
    assert_eq!(formula(&tail), built.analyze().formula());
}

/// A cross-link only goes on a free point, and a residue without the point
/// cannot replace a linked one.
#[test]
fn a_point_takes_one_link_only() {
    let mut d = chain(&["Cys", "Gly", "Cys", "Gly", "Cys"]);
    let c = biopoly::chain_at(&d, 0).unwrap();
    let (a, b, e) = (c.residues[0], c.residues[2], c.residues[4]);
    biopoly::cross_link_at(&mut d, a, 3, b, 3).unwrap();
    let err = biopoly::cross_link_at(&mut d, a, 3, e, 3).unwrap_err();
    assert!(err.contains("already has a cross-link at R3"), "{err}");
    let err = biopoly::replace(&mut d.clone(), a, "Gly").unwrap_err();
    assert!(err.contains("cross-linked at R3"), "{err}");
}

/// A 6-mer DNA strand contracts to six residues and expands again with the
/// same formula; an RNA strand does too.
#[test]
fn dna_and_rna_strands_contract_and_expand() {
    for (helm, first, kind) in [
        ("RNA1{[dR](A)P.[dR](C)P.[dR](G)P.[dR](T)P.[dR](A)P.[dR](C)}$$$$V2.0", "dA", "DNA"),
        ("RNA1{R(A)P.R(C)P.R(G)P.R(U)}$$$$V2.0", "rA", "RNA"),
    ] {
        let built = crate::helm_build::structure(helm, &lib()).unwrap();
        let before = built.analyze().formula();
        let mut d = built.clone();
        biopoly::contract(&mut d, &[]).unwrap_or_else(|e| panic!("{kind}: {e}"));
        let c = biopoly::chain_at(&d, 0).unwrap_or_else(|| panic!("{kind}: no strand"));
        assert_eq!(c.kind, PolymerType::Rna);
        let seq = labels(&d);
        assert_eq!(seq.len(), helm.matches('(').count(), "{kind}: {seq:?}");
        assert_eq!(seq[0], first, "{kind}: {seq:?}");
        // Every residue after the first carries its own 5'-phosphate.
        assert!(seq[1..].iter().all(|l| l.starts_with(kind)), "{kind}: {seq:?}");
        assert_eq!(formula(&d), before, "{kind}: {seq:?}");
    }
    // A strand that ends in a phosphate says so instead of drawing the
    // wrong molecule.
    let odd = crate::helm_build::structure("RNA1{[dR](A)P.[dR](C)P}$$$$V2.0", &lib()).unwrap();
    let err = biopoly::contract(&mut odd.clone(), &[]).unwrap_err();
    assert!(err.contains("phosphate"), "{err}");
}

/// Show Unlinked Branches is kept in the document and written in the
/// reference program's vocabulary.
#[test]
fn show_unlinked_branches_round_trips() {
    let mut d = chain(&["Cys", "Gly", "Lys"]);
    assert!(biopoly::unlinked_marks(&d).is_empty());
    d.display.bio.unlinked_branches = true;
    // One mark pair for each residue with a free side chain (Cys and Lys).
    assert_eq!(biopoly::unlinked_marks(&d).len(), 4);
    let xml = String::from_utf8(crate::savefmt::encode(&d, "cdxml", true, "").unwrap()).unwrap();
    assert!(xml.contains(r#"ShowSequenceUnlinkedBranches="yes""#), "{xml}");
    let back = Doc::parse(&xml, "cdxml").unwrap();
    assert!(back.display.bio.unlinked_branches);
}

/// The attachment points of a bridge survive a save: a lactam is still a
/// lactam when the document is opened again.
#[test]
fn bridge_points_survive_cdxml_and_bond_files() {
    let mut d = chain(&["Lys", "Gly", "Asp"]);
    let c = biopoly::chain_at(&d, 0).unwrap();
    biopoly::cross_link_at(&mut d, c.residues[0], 3, c.residues[2], 2).unwrap();
    let before = formula(&d);
    for format in ["cdxml", "bond"] {
        let text = String::from_utf8(crate::savefmt::encode(&d, format, true, "").unwrap()).unwrap();
        let back = Doc::parse(&text, format).unwrap_or_else(|e| panic!("{format}: {e}"));
        let k = (0..back.bonds.len()).find(|&k| biopoly::is_cross_link(&back, k)).unwrap_or_else(|| panic!("{format}: no bridge"));
        assert_eq!(biopoly::bridge_points(&back, k), Some((3, 2)), "{format}");
        assert_eq!(formula(&back), before, "{format}");
    }
}

/// The bond tool between two residues opens the dialog instead of drawing a
/// bond, and the dialog's Link makes the bridge.
#[test]
fn the_bond_tool_asks_which_points_to_join() {
    let e = crate::editor::Editor {
        tool: crate::editor::Tool::Draw(1),
        doc: chain(&["Lys", "Gly", "Gly", "Asp"]),
        ..Default::default()
    };
    let c = biopoly::chain_at(&e.doc, 0).unwrap();
    let (a, b) = (c.residues[0], c.residues[3]);
    let bonds = e.doc.bonds.len();
    let (d, _) = e.gesture(e.tool, e.doc.atoms[a].p, e.doc.atoms[b].p, false);
    assert_eq!(d.bonds.len(), bonds, "no bond is drawn yet");
    assert_eq!(e.bio.attach.get(), Some((a, b)));
    assert_eq!(e.bio.attach_points.get(), (3, 3));
    // The command path asks the same question for two selected residues.
    let mut e2 = crate::editor::Editor {
        doc: e.doc.clone(),
        ..Default::default()
    };
    e2.selection.atoms = vec![a, b];
    e2.exec(crate::commands::Cmd::BioAttachments, &eframe::egui::Context::default());
    assert_eq!(e2.bio.attach.get(), Some((a, b)));
    // Two residues with nothing free to join report it.
    let mut e3 = crate::editor::Editor {
        doc: chain(&["Ala", "Gly", "Gly", "Ala"]),
        ..Default::default()
    };
    let c = biopoly::chain_at(&e3.doc, 0).unwrap();
    e3.selection.atoms = vec![c.residues[1], c.residues[2]];
    e3.exec(crate::commands::Cmd::BioAttachments, &eframe::egui::Context::default());
    assert!(e3.error.take().is_some_and(|m| m.contains("no free attachment points")));
}

/// Why each buildable installed monomer is or is not recognised again when
/// it is pasted alone (skipped when ChemDraw is not installed): the share
/// recognised, and the rest by reason.
#[test]
fn installed_monomer_recognition_by_reason() {
    let dirs = crate::monomers::chemdraw_dirs();
    if dirs.is_empty() {
        return;
    }
    let mut l = Library::built_in();
    for d in &dirs {
        l.load_dir(d);
    }
    let ix = crate::helm_read::Index::new(&l);
    let mut recognised = 0;
    let mut reasons: std::collections::BTreeMap<String, Vec<String>> = Default::default();
    let buildable: Vec<_> = l.monomers.iter().filter(|m| m.origin != "built-in" && m.build().is_ok()).collect();
    for m in &buildable {
        let h = format!("{}1{{{}}}$$$$V2.0", m.polymer.name(), m.helm_id());
        let Ok(d) = crate::helm_build::structure(&h, &l) else {
            reasons.entry("does not build from HELM".into()).or_default().push(m.symbol.clone());
            continue;
        };
        match crate::helm_read::recognize(&d, &l, &ix) {
            Ok(back) if back.polymers.len() == 1 => recognised += 1,
            Ok(back) => reasons
                .entry(format!("read as {} polymers", back.polymers.len()))
                .or_default()
                .push(format!("{} -> {}", m.symbol, back.write())),
            Err(e) => reasons.entry(e).or_default().push(m.symbol.clone()),
        }
    }
    let total = buildable.len();
    eprintln!("R13-5 recognition: {recognised} of {total} installed monomers recognised alone");
    for (why, who) in &reasons {
        let shown: Vec<&str> = who.iter().take(8).map(String::as_str).collect();
        eprintln!("  {} x {why}: {}{}", who.len(), shown.join(", "), if who.len() > 8 { " …" } else { "" });
    }
    eprintln!("  monomers that do not build: {:?}", ix.failed);
    assert!(recognised >= 1200, "{recognised} of {total}");
    assert!(ix.failed.is_empty(), "not buildable: {:?}", ix.failed);
    assert!(l.skipped.len() <= 1, "skipped: {:?}", l.skipped);
}

/// The monomer SMILES spellings R13-5 added: a `null` cap marker and a cap
/// written as a branch inside the brackets.
#[test]
fn monomer_smiles_spellings() {
    let mut l = Library::default();
    let n = l.load_json(
        r#"[{"symbol": "dK", "polymerType": "PEPTIDE", "monomerType": "Backbone", "smiles": "[null:1]N[C@H](CCCCN[null:3])C([null:2])=O",
             "rgroups": [{"label": "R1", "capGroupName": "H"}, {"label": "R2", "capGroupName": "OH"}, {"label": "R3", "capGroupName": "H"}]},
            {"symbol": "seC", "polymerType": "PEPTIDE", "monomerType": "Backbone", "smiles": "[Se([H:3])]C[C@H](N[H:1])C([OH:2])=O",
             "rgroups": [{"label": "R1", "capGroupName": "H"}, {"label": "R2", "capGroupName": "OH"}, {"label": "R3", "capGroupName": "H"}]},
            {"symbol": "Arg", "polymerType": "PEPTIDE", "monomerType": "Backbone", "smiles": "O=C([C@H](CCC/N=C(N)/N[H:3])N)[OH:2]",
             "rgroups": [{"label": "R1", "capGroupName": "H"}, {"label": "R2", "capGroupName": "OH"}, {"label": "R3", "capGroupName": "H"}]}]"#,
        "x",
    );
    assert_eq!(n, 3, "{:?}", l.skipped);
    for m in &l.monomers {
        let b = m.build().unwrap_or_else(|e| panic!("{e}"));
        assert_eq!(b.attach.len(), 3, "{}", m.symbol);
    }
    // The implicit R1 of the arginine sits on the α-amine, so the free
    // monomer is arginine.
    let arg = l.find(PolymerType::Peptide, "Arg").unwrap();
    assert_eq!(arg.build().unwrap().doc.summary().0, "C6H14N4O2");
    // An unmarked point that is not an α-amino acid's R1 is still refused.
    let mut bad = Library::default();
    bad.load_json(
        r#"[{"symbol": "x", "polymerType": "CHEM", "smiles": "CCO", "rgroups": [{"label": "R1", "capGroupName": "H"}]}]"#,
        "y",
    );
    assert!(bad.monomers.is_empty(), "{:?}", bad.skipped);
}

