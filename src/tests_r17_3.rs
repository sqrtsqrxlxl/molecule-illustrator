//! R17-3: Expand Residues on a chain with a hand-drawn substituent keeps
//! every library residue's configuration, and Contract Residues gives the
//! same residues and drawn atoms back (`residue_expand`).
use crate::biopoly;
use crate::editor::{Editor, Tool};
use crate::model::Doc;
use eframe::egui::vec2;

fn typed(text: &str) -> Editor {
    let mut e = Editor { tool: Tool::Monomer, ..Default::default() };
    e.bio.set = 0;
    for c in text.chars() {
        assert!(e.hotkey_char(c), "{c}");
        assert!(e.error.is_none(), "{c}: {:?}", e.error);
    }
    e
}
fn labels(d: &Doc) -> Vec<String> {
    let c = biopoly::chains(d).into_iter().next().expect("a chain");
    c.residues.iter().map(|&i| d.atoms[i].e.clone()).collect()
}
fn formula(d: &Doc) -> String {
    d.analyze().formula()
}
/// CIP labels of the defined centres, sorted.
fn cip(d: &Doc) -> Vec<char> {
    let mut v: Vec<char> = d.stereo().centres.iter().filter_map(|c| c.1).collect();
    v.sort_unstable();
    v
}
fn inchi(d: &Doc) -> String {
    crate::inchi::inchi(&crate::labels::expanded(d)).unwrap()
}
/// InChI without stereo layers, labels expanded.
fn bare(d: &Doc) -> String {
    crate::residue_expand::plain_inchi(&crate::labels::expanded(d)).unwrap()
}
fn neighbours(d: &Doc, i: usize) -> Vec<usize> {
    d.bonds.iter().filter(|b| b.0 == i || b.1 == i).map(|b| b.0 + b.1 - i).collect()
}
/// `text` typed with the Monomer tool, then each of `d_residues` switched
/// to its D form, then `group` drawn on residue `on`.
fn chain_with(text: &str, d_residues: &[usize], on: usize, group: &str) -> (Editor, usize) {
    let mut e = typed(text);
    if !d_residues.is_empty() {
        let c = biopoly::chains(&e.doc)[0].clone();
        e.selection.atoms = d_residues.iter().map(|&k| c.residues[k]).collect();
        e.bio_switch_stereo();
        assert!(e.error.is_none(), "{:?}", e.error);
        e.selection = Default::default();
    }
    let r = biopoly::chains(&e.doc)[0].residues[on];
    let p = e.doc.atoms[r].p + vec2(0., 30.);
    let g = e.doc.add(p, group);
    e.doc.link(r, g, 1);
    e.undo.clear();
    (e, g)
}
/// The same chain with nothing drawn on it, expanded (through its HELM).
fn plain_expanded(text: &str, d_residues: &[usize]) -> Doc {
    let (mut e, g) = chain_with(text, d_residues, 0, "C");
    e.doc.remove(vec![g]);
    e.bio_expand();
    assert!(e.error.is_none(), "{:?}", e.error);
    e.doc
}
/// CIP labels of the library monomers of `d`'s first chain, sorted.
fn library_cip(d: &Doc) -> Vec<char> {
    let mut v = vec![];
    for l in labels(d) {
        let m = crate::residue_lib::monomer_of(&l).unwrap_or_else(|| panic!("{l}"));
        v.extend(m.build().unwrap().doc.stereo().centres.iter().filter_map(|c| c.1));
    }
    v.sort_unstable();
    v
}
/// `d` without the atoms `group`.
fn without(d: &Doc, group: &[usize]) -> Doc {
    let mut x = d.clone();
    x.remove(group.to_vec());
    x
}

// ------------------------------------------------------- AC 1: A.I.G

#[test]
fn aig_with_a_methyl_on_ile_expands_with_the_library_stereo() {
    crate::monomer_libs::reset_test_state();
    let (mut e, me) = chain_with("AIG", &[], 1, "C");
    let before = e.doc.clone();
    let f = formula(&e.doc);
    assert_eq!(f, "C12H23N3O4");
    // The chain has no HELM of library monomers (that is the case).
    assert!(crate::residue_lib::component_helm(&e.doc, &e.doc.component(me)).is_none());
    e.bio_expand();
    assert!(e.error.is_none(), "{:?}", e.error);
    // One undo step.
    assert_eq!(e.undo.len(), 1);
    // The formula is unchanged.
    assert_eq!(formula(&e.doc), f);
    // Every library centre is defined, with the library's CIP label:
    // L-Ala (S), L-Ile (2S,3S).
    assert_eq!(library_cip(&before), ['S', 'S', 'S']);
    assert_eq!(cip(&e.doc), library_cip(&before));
    let plain = plain_expanded("AIG", &[]);
    assert_eq!(cip(&e.doc), cip(&plain));
    // Without the methyl it is exactly the chain built from the library
    // (stereo layers included).
    let methyl: Vec<usize> = (0..e.doc.atoms.len())
        .filter(|&i| e.doc.atoms[i].e == "C" && neighbours(&e.doc, i).len() == 1 && {
            let n = neighbours(&e.doc, i)[0];
            e.doc.atoms[n].e == "N" && neighbours(&e.doc, n).len() == 3
        })
        .collect();
    assert_eq!(methyl.len(), 1, "the N-methyl");
    assert_eq!(inchi(&without(&e.doc, &methyl)), inchi(&plain));
    let expanded = e.doc.clone();
    // Contract gives back the same labels and the methyl on Ile.
    e.bio_contract();
    assert!(e.error.is_none(), "{:?}", e.error);
    assert_eq!(labels(&e.doc), ["Ala", "Ile", "Gly"]);
    assert_eq!(formula(&e.doc), f);
    let c = biopoly::chains(&e.doc)[0].clone();
    let ile = c.residues[1];
    let drawn: Vec<usize> = neighbours(&e.doc, ile).into_iter().filter(|&j| !c.residues.contains(&j) && Some(j) != c.n_term && Some(j) != c.c_term).collect();
    assert_eq!(drawn.len(), 1);
    assert_eq!(e.doc.atoms[drawn[0]].e, "C");
    assert_eq!(neighbours(&e.doc, drawn[0]), [ile]);
    // The same drawing as before the expansion, atom for atom in kind.
    assert_eq!(inchi(&e.doc), inchi(&before));
    // Expanding again gives the same molecule, stereo and all.
    e.bio_expand();
    assert!(e.error.is_none(), "{:?}", e.error);
    assert_eq!(inchi(&e.doc), inchi(&expanded));
    // Undo goes back one step at a time.
    e.history(true);
    assert_eq!(labels(&e.doc), ["Ala", "Ile", "Gly"]);
    e.history(true);
    assert_eq!(e.doc, expanded);
    e.history(true);
    assert_eq!(e.doc, before);
    crate::monomer_libs::reset_test_state();
}

// --------------------------------------------- AC 2: D-Ala and Boc-Lys

#[test]
fn a_d_ala_chain_with_a_boc_on_lys_keeps_its_configuration() {
    crate::monomer_libs::reset_test_state();
    let (mut e, boc) = chain_with("AKA", &[0, 2], 1, "Boc");
    let before = e.doc.clone();
    let names = labels(&before);
    assert_ne!(names[0], "Ala", "switched to D");
    assert_eq!(names[1], "Lys");
    let f = formula(&e.doc);
    e.bio_expand();
    assert!(e.error.is_none(), "{:?}", e.error);
    assert_eq!(e.undo.len(), 1);
    assert_eq!(formula(&e.doc), f);
    // D-Ala (R) twice and L-Lys (S), as the library has them.
    assert_eq!(library_cip(&before), ['R', 'R', 'S']);
    assert_eq!(cip(&e.doc), ['R', 'R', 'S']);
    let plain = plain_expanded("AKA", &[0, 2]);
    assert_eq!(cip(&plain), cip(&e.doc));
    // The Boc stays a drawn label, on the ε-nitrogen.
    let b: Vec<usize> = (0..e.doc.atoms.len()).filter(|&i| e.doc.atoms[i].e == "Boc").collect();
    assert_eq!(b.len(), 1);
    let _ = boc;
    assert_eq!(inchi(&without(&e.doc, &b)), inchi(&plain));
    let expanded = e.doc.clone();
    e.bio_contract();
    assert!(e.error.is_none(), "{:?}", e.error);
    assert_eq!(labels(&e.doc), names);
    assert_eq!(formula(&e.doc), f);
    let c = biopoly::chains(&e.doc)[0].clone();
    let lys = c.residues[1];
    assert!(neighbours(&e.doc, lys).iter().any(|&j| e.doc.atoms[j].e == "Boc"), "the Boc is back on Lys");
    assert_eq!(inchi(&e.doc), inchi(&before));
    e.bio_expand();
    assert_eq!(inchi(&e.doc), inchi(&expanded));
    crate::monomer_libs::reset_test_state();
}

// --------------------------------------------------------- the edges

#[test]
fn every_residue_keeps_its_configuration_whichever_carries_the_group() {
    crate::monomer_libs::reset_test_state();
    for (text, ds) in [("AIG", vec![]), ("FKT", vec![1]), ("SAV", vec![0, 1, 2])] {
        let plain = plain_expanded(text, &ds);
        for on in 0..3 {
            let (mut e, _) = chain_with(text, &ds, on, "C");
            let f = formula(&e.doc);
            let before = e.doc.clone();
            e.bio_expand();
            assert!(e.error.is_none(), "{text} {on}: {:?}", e.error);
            assert_eq!(formula(&e.doc), f, "{text} {on}");
            // As many defined centres as the plain chain (a methyl may
            // change a label's priority, never the count).
            assert_eq!(cip(&e.doc).len(), cip(&plain).len(), "{text} {on}");
            assert_eq!(e.doc.stereo().centres.iter().filter(|c| c.1.is_none()).count(), 0, "{text} {on}: an undefined centre");
            e.bio_contract();
            // Contract gives the same residues and the methyl back.
            assert!(e.error.is_none(), "{text} {on}: {:?}", e.error);
            assert_eq!(labels(&e.doc), labels(&before), "{text} {on}");
            assert_eq!(bare(&e.doc), bare(&before), "{text} {on}");
            assert_eq!(formula(&e.doc), f, "{text} {on}");
        }
    }
    crate::monomer_libs::reset_test_state();
}

#[test]
fn contract_never_draws_another_molecule() {
    crate::monomer_libs::reset_test_state();
    // Nα-methyl lysine drawn from SMILES: Lys + methyl is kept only if
    // expanding it gives this molecule back.
    // Nε-methyl lysine likewise (only one of the two is where label
    // expansion puts a group drawn on Lys).
    let mut kept = 0;
    for smiles in ["C[C@H](N)C(=O)N(C)[C@@H](CCCCN)C(=O)NCC(=O)O", "C[C@H](N)C(=O)N[C@@H](CCCCNC)C(=O)NCC(=O)O"] {
        let mut d = Doc::from_smiles(smiles).unwrap();
        let before = d.clone();
        match biopoly::contract(&mut d, &[]) {
            Ok(()) => {
                assert_eq!(bare(&d), bare(&before), "{smiles}");
                assert_eq!(formula(&d), formula(&before), "{smiles}");
                kept += 1
            }
            Err(_) => assert_eq!(d, before, "{smiles}"),
        }
    }
    assert!(kept >= 1);
    // A molecule that is no peptide is still refused, quickly (the context
    // menu asks on right-click), with or without an amide.
    for smiles in ["CC(C)Cc1ccc(cc1)C(C)C(=O)O", "CC(C)c1c(C(=O)Nc2ccccc2)c(-c2ccccc2)c(-c2ccc(F)cc2)n1CC[C@@H](O)C[C@@H](O)CC(=O)O"] {
        let mut x = Doc::from_smiles(smiles).unwrap();
        let t = std::time::Instant::now();
        assert!(biopoly::contract(&mut x, &[]).is_err(), "{smiles}");
        assert!(t.elapsed().as_secs_f32() < 2., "{smiles}: {:?}", t.elapsed());
    }
    crate::monomer_libs::reset_test_state();
}

#[test]
fn a_chain_without_drawn_atoms_is_expanded_as_before() {
    crate::monomer_libs::reset_test_state();
    // (The HELM build, untouched by R17-3.)
    let plain = plain_expanded("AIG", &[]);
    assert_eq!(cip(&plain), ['S', 'S', 'S']);
    let mut x = plain.clone();
    biopoly::contract(&mut x, &[]).unwrap();
    assert_eq!(labels(&x), ["Ala", "Ile", "Gly"]);
    crate::monomer_libs::reset_test_state();
}
