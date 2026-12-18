//! Verification after round 14: a peptide and oligo chemist's session end
//! to end with the round-14 additions (HELM repeats, `?`, BLOBs, RNA/DNA
//! defaults, the Monomer Manager, Monomer Libraries settings, document
//! monomers reopened without the user library, bridges, display settings,
//! the Biomolecule Editor), each step checked through CDXML, CDX and `.bond`
//! and Copy As HELM against the formula of the HELM's own full-atom build.
use crate::biopoly;
use crate::commands::Cmd;
use crate::editor::{Editor, Tool};
use crate::model::Doc;
use crate::monomer_libs as libs;
use crate::monomers::PolymerType;
use std::collections::BTreeMap;
use std::path::PathBuf;

fn formula(d: &Doc) -> String {
    d.analyze().formula()
}
fn built_doc(helm: &str) -> Doc {
    crate::helm_build::structure(helm, crate::monomers::global()).unwrap_or_else(|e| panic!("{helm}: {e}"))
}
fn built(helm: &str) -> String {
    formula(&built_doc(helm))
}
/// `counts` written as a Hill formula the way `Analysis::formula` does.
fn hill(counts: &BTreeMap<String, usize>) -> String {
    let mut keys: Vec<&String> = counts.keys().filter(|k| counts[*k] > 0).collect();
    let c = counts.get("C").copied().unwrap_or(0) > 0;
    keys.sort_by_key(|k| (if c && k.as_str() == "C" { 0 } else if c && k.as_str() == "H" { 1 } else { 2 }, k.to_string()));
    keys.iter().map(|k| if counts[*k] == 1 { k.to_string() } else { format!("{k}{}", counts[*k]) }).collect()
}
fn copied(d: &Doc) -> String {
    let e = Editor { doc: d.clone(), ..Default::default() };
    e.copy_as_text(Cmd::CopyHelm).unwrap_or_else(|e| panic!("{e}"))
}
fn pasted(helm: &str) -> Editor {
    let mut e = Editor::default();
    e.paste_text(Cmd::PasteHelm, helm).unwrap_or_else(|e| panic!("{helm}: {e}"));
    assert!(e.error.is_none(), "{helm}: {:?}", e.error);
    e
}
fn files(d: &Doc) -> Vec<(&'static str, Vec<u8>)> {
    ["cdxml", "cdx", "bond"].iter().map(|&x| (x, crate::savefmt::encode(d, x, true, "").unwrap())).collect()
}
fn open(ext: &str, bytes: &[u8]) -> Doc {
    if ext == "cdx" {
        Doc::from_cdx(bytes).unwrap()
    } else {
        Doc::parse(&String::from_utf8_lossy(bytes), ext).unwrap()
    }
}
fn labels(d: &Doc) -> Vec<Vec<String>> {
    biopoly::chains(d).iter().map(|c| c.residues.iter().map(|&i| d.atoms[i].e.clone()).collect()).collect()
}
/// The drawing has formula `want` and copies as `helm`, here and after
/// each of CDXML, CDX and `.bond` (saved as the Save command saves), with
/// the same residues and display; with `expand`, Expand then Contract of
/// the reopened document gives the same again.
fn is_f(d: &Doc, helm: &str, want: &str, expand: bool, what: &str) {
    assert_eq!(formula(d), want, "{what}: formula");
    assert_eq!(copied(d), helm, "{what}: HELM");
    let chains = labels(d);
    let blobs = crate::blob::blobs(d).len();
    for (how, bytes) in files(d) {
        let r = open(how, &bytes);
        assert_eq!(formula(&r), want, "{what} via {how}: formula");
        assert_eq!(copied(&r), helm, "{what} via {how}: HELM");
        assert_eq!(labels(&r), chains, "{what} via {how}: residues");
        assert_eq!(crate::blob::blobs(&r).len(), blobs, "{what} via {how}: BLOBs");
        assert_eq!(r.display.bio, d.display.bio, "{what} via {how}: display");
        // Saved again from the reopened document: the same file.
        let again = crate::savefmt::encode(&r, how, true, "").unwrap();
        let r2 = open(how, &again);
        assert_eq!(formula(&r2), want, "{what} via {how} twice: formula");
        assert_eq!(copied(&r2), helm, "{what} via {how} twice: HELM");
        if expand && !chains.is_empty() {
            let mut e = Editor { doc: r.clone(), ..Default::default() };
            while let Some(c) = biopoly::chains(&e.doc).first().cloned() {
                e.selection = Default::default();
                e.selection.atoms = vec![c.residues[0]];
                e.bio_expand();
                assert!(e.error.is_none(), "{what} via {how}: expand {:?}", e.error);
                assert_eq!(formula(&e.doc), want, "{what} via {how}: expanded formula");
            }
            assert_eq!(copied(&e.doc), helm, "{what} via {how}: expanded HELM");
            e.selection = Default::default();
            e.bio_contract();
            assert!(e.error.is_none(), "{what} via {how}: contract {:?}", e.error);
            assert_eq!(formula(&e.doc), want, "{what} via {how}: contracted formula");
            assert_eq!(copied(&e.doc), helm, "{what} via {how}: contracted HELM");
        }
    }
}
fn is(d: &Doc, helm: &str, what: &str) {
    is_f(d, helm, &built(helm), true, what)
}
fn display(d: &mut Doc, f: impl FnOnce(&mut crate::biopoly::BioDisplay)) {
    let old = d.display.bio.clone();
    f(&mut d.display.bio);
    crate::bio_display::doc_changed(d, &old);
}
/// Every `Bondpaper…` attribute name in `xml` with its count.
pub(crate) fn private_counts(xml: &str) -> BTreeMap<String, usize> {
    let mut out = BTreeMap::new();
    let mut rest = xml;
    while let Some(at) = rest.find(" Bondpaper") {
        let name: String = rest[at + 1..].chars().take_while(|c| c.is_ascii_alphanumeric()).collect();
        *out.entry(name).or_insert(0) += 1;
        rest = &rest[at + 1..];
    }
    out
}

// ------------------------------------------------------------- peptides

/// A repeat with library and D monomers between an acetyl cap and an
/// amide: written out on paste, copied back without the repeat.
#[test]
fn repeats_with_library_and_d_monomers() {
    let h = "PEPTIDE1{[ac].(A.[dK])'2'.[Aib].[Nle].[am]}$$$$V2.0";
    let out = "PEPTIDE1{[ac].A.[dK].A.[dK].[Aib].[Nle].[am]}$$$$V2.0";
    let mut e = pasted(h);
    assert_eq!(built(h), built(out));
    is(&e.doc, out, "repeat");
    // Display settings: one-letter, residue IDs, termini hidden.
    display(&mut e.doc, |b| {
        b.one_letter = true;
        b.ids = true;
    });
    is(&e.doc, out, "repeat one-letter with IDs");
    // A repeat inside a bridged peptide (the bridge numbers count the
    // written-out residues).
    let h = "PEPTIDE1{C.(G.[dA])'2'.C}$PEPTIDE1,PEPTIDE1,1:R3-6:R3$$$V2.0";
    let out = "PEPTIDE1{C.G.[dA].G.[dA].C}$PEPTIDE1,PEPTIDE1,1:R3-6:R3$$$V2.0";
    let e = pasted(h);
    assert_eq!(formula(&e.doc), built(out));
    is(&e.doc, out, "repeat in a disulfide loop");
}

/// `?` in a bridged peptide of library and D monomers: a residue that adds
/// nothing to the formula (the formula of the HELM without it), through
/// every file, the display settings and the Biomolecule Editor.
#[test]
fn unknown_monomers_in_a_bridged_peptide() {
    let h = "PEPTIDE1{[dA].?.[Aib].C.G.C}$PEPTIDE1,PEPTIDE1,4:R3-6:R3$$$V2.0";
    let without = "PEPTIDE1{[dA].[Aib].C.G.C}$PEPTIDE1,PEPTIDE1,3:R3-5:R3$$$V2.0";
    let want = built(without);
    let mut e = pasted(h);
    assert_eq!(labels(&e.doc), [["D-Ala", "?", "Aib", "Cys", "Gly", "Cys"]]);
    assert!(e.status.contains("left out of the formula"), "{}", e.status);
    is_f(&e.doc, h, &want, false, "unknown");
    for set in 0..3 {
        display(&mut e.doc, |b| match set {
            0 => b.termini = false,
            1 => b.ids = true,
            _ => b.one_letter = true,
        });
        is_f(&e.doc, h, &want, false, &format!("unknown, setting {set}"));
    }
    display(&mut e.doc, |b| b.termini = true);
    // The Biomolecule Editor: the ? is kept, a residue added at the end.
    let c = biopoly::chains(&e.doc)[0].clone();
    e.selection = Default::default();
    e.selection.atoms = vec![c.residues[0]];
    e.bio_editor_open();
    assert_eq!(e.bio_editor.helm, h);
    let h2 = "PEPTIDE1{[dA].?.[Aib].C.G.C.[Nle]}$PEPTIDE1,PEPTIDE1,4:R3-6:R3$$$V2.0";
    e.bio_editor.edit_helm(h2);
    assert!(e.bio_editor.message.is_none(), "{:?}", e.bio_editor.message);
    e.bio_editor_apply();
    assert!(e.error.is_none(), "{:?}", e.error);
    is_f(&e.doc, h2, &built("PEPTIDE1{[dA].[Aib].C.G.C.[Nle]}$PEPTIDE1,PEPTIDE1,3:R3-5:R3$$$V2.0"), false, "unknown, edited");
}

// ----------------------------------------------------------------- BLOBs

/// BLOBs on a chain end, on a side chain of a bridged peptide and on a
/// strand: the formula leaves the BLOB out (the H or OH it replaces too).
#[test]
fn blobs_on_peptides_and_strands() {
    let minus = |h: &str, el: &[(&str, usize)]| {
        let mut c = built_doc(h).analyze().counts;
        for (e, n) in el {
            *c.get_mut(*e).unwrap() -= n;
        }
        hill(&c)
    };
    for (h, base, gone) in [
        ("PEPTIDE1{G.A}|BLOB1{Bead}$PEPTIDE1,BLOB1,2:R2-?:?$$$V2.0", "PEPTIDE1{G.A}$$$$V2.0", vec![("O", 1), ("H", 1)]),
        (
            "PEPTIDE1{C.[dK].G.C}|BLOB1{Antibody}$PEPTIDE1,PEPTIDE1,1:R3-4:R3|PEPTIDE1,BLOB1,2:R3-?:?$$$V2.0",
            "PEPTIDE1{C.[dK].G.C}$PEPTIDE1,PEPTIDE1,1:R3-4:R3$$$V2.0",
            vec![("H", 1)],
        ),
        ("PEPTIDE1{A.[Aib].G}|BLOB1{Resin}$PEPTIDE1,BLOB1,1:R1-?:?$$$V2.0", "PEPTIDE1{A.[Aib].G}$$$$V2.0", vec![("H", 1)]),
        ("RNA1{R(A)P.R(C)}|BLOB1{Bead}$RNA1,BLOB1,4:R2-?:?$$$V2.0", "RNA1{R(A)P.R(C)}$$$$V2.0", vec![("H", 1)]),
    ] {
        let mut e = pasted(h);
        assert_eq!(crate::blob::blobs(&e.doc).len(), 1, "{h}");
        let want = minus(base, &gone);
        is_f(&e.doc, h, &want, false, h);
        assert!(crate::blob::formula_note(&e.doc).is_some_and(|n| n.contains("not in the formula")), "{h}");
        if h.starts_with("PEPTIDE") {
            for set in 0..2 {
                display(&mut e.doc, |b| match set {
                    0 => b.ids = true,
                    _ => b.one_letter = true,
                });
                is_f(&e.doc, h, &want, false, &format!("{h} setting {set}"));
            }
        }
    }
    // A BLOB alone.
    is_f(&pasted("BLOB1{Surface}$$$$V2.0").doc, "BLOB1{Surface}$$$$V2.0", "", false, "BLOB alone");
}

// ------------------------------------------------------------ strands

/// RNA and DNA: pasted (with a phosphorothioate and 2'-OMe sugar), typed
/// with the default sugar and phosphate, edited in the Biomolecule Editor.
#[test]
fn rna_and_dna_with_defaults_and_modified_parts() {
    use crate::monomer_window::Defaults;
    use crate::sequence::Kind;
    for h in [
        "RNA1{R(A)P.R(C)[sP].[mR](G)P.R(U)}$$$$V2.0",
        "RNA1{[dR](A)P.[dR](C)P.[dR](G)P.[dR](T)}$$$$V2.0",
        "RNA1{[mR](A)[sP].[mR](C)[sP].[mR](G)}$$$$V2.0",
    ] {
        let e = pasted(h);
        assert_eq!(biopoly::chains(&e.doc).len(), 1, "{h}: a contracted strand");
        is(&e.doc, h, h);
    }
    let typed = |set: usize, d: Option<Defaults>, text: &str| {
        let mut e = Editor { tool: Tool::Monomer, ..Default::default() };
        e.bio.set = set;
        if let Some(d) = d {
            e.bio.nucleotide = d;
        }
        for c in text.chars() {
            assert!(e.hotkey_char(c), "{c}");
            assert!(e.error.is_none(), "{c}: {:?}", e.error);
        }
        e
    };
    let lib = crate::monomers::global();
    let mut d = Defaults::default();
    d.set(Kind::Rna, lib.find(PolymerType::Rna, "mR").unwrap()).unwrap();
    d.set(Kind::Rna, lib.find(PolymerType::Rna, "sP").unwrap()).unwrap();
    let e = typed(1, Some(d), "ACGU");
    let h = "RNA1{[mR](A)[sP].[mR](C)[sP].[mR](G)[sP].[mR](U)}$$$$V2.0";
    is(&e.doc, h, "typed with mR and sP");
    let e = typed(2, None, "GATC");
    is(&e.doc, "RNA1{[dR](G)P.[dR](A)P.[dR](T)P.[dR](C)}$$$$V2.0", "typed DNA");
    // The Biomolecule Editor on the modified RNA strand.
    let mut e = pasted("RNA1{R(A)P.R(C)[sP].[mR](G)P.R(U)}$$$$V2.0");
    let c = biopoly::chains(&e.doc)[0].clone();
    e.selection = Default::default();
    e.selection.atoms = vec![c.residues[0]];
    e.bio_editor_open();
    assert_eq!(e.bio_editor.helm, "RNA1{R(A)P.R(C)[sP].[mR](G)P.R(U)}$$$$V2.0");
    let h2 = "RNA1{R(A)P.R(C)[sP].[mR](G)P.R(U)P.R(G)}$$$$V2.0";
    e.bio_editor.edit_helm(h2);
    assert!(e.bio_editor.message.is_none(), "{:?}", e.bio_editor.message);
    e.bio_editor_apply();
    assert!(e.error.is_none(), "{:?}", e.error);
    is(&e.doc, h2, "RNA edited");
    // Display settings on the strand.
    for set in 0..3 {
        display(&mut e.doc, |b| match set {
            0 => b.termini = false,
            1 => b.ids = true,
            _ => b.color_by_type = true,
        });
        is(&e.doc, h2, &format!("RNA setting {set}"));
    }
}

// ------------------------------------------- Monomer Manager and libraries

fn scratch(name: &str) -> PathBuf {
    let d = std::env::temp_dir().join(format!("bondpaper_verify14_{name}_{}", std::process::id()));
    let _ = std::fs::remove_dir_all(&d);
    std::fs::create_dir_all(&d).unwrap();
    d
}
/// `smiles` drawn with each `[*:n]` as an `Rn` label.
fn drawn(smiles: &str) -> Doc {
    let mut d = Doc::from_smiles(smiles).unwrap();
    for a in &mut d.atoms {
        if a.e == "*" && a.map > 0 {
            a.e = format!("R{}", a.map);
            a.map = 0
        }
    }
    d
}
/// New monomer from a drawn structure through the Manager's form, saved
/// into the first user library.
fn manager_add(symbol: &str, natural: &str, smiles: &str) {
    let mut e = Editor { doc: drawn(smiles), ..Default::default() };
    e.selection.atoms = (0..e.doc.atoms.len()).collect();
    e.monomer_from_selection().unwrap();
    e.monomer_manager.draft.symbol = symbol.into();
    e.monomer_manager.draft.name = format!("{symbol} (verify 14)");
    e.monomer_manager.draft.natural = natural.into();
    let msg = e.monomer_manager_save().unwrap();
    assert!(msg.contains(symbol), "{msg}");
}
pub(crate) const DEG: &str = "[*:1]NC(CC)(CC)C(=O)[*:2]";
pub(crate) const HCY: &str = "[*:1]N[C@@H](CCS[*:3])C(=O)[*:2]";

/// Two monomers made with the Manager from drawn structures (one with a
/// side-chain R3), used in a chain with a disulfide to Cys, pasted as HELM,
/// edited, saved, then reopened with the user library gone: the document
/// carries them, and a resave of the reopened file still does.
fn user_peptide(name: &str) -> (PathBuf, Doc, &'static str) {
    libs::reset_test_state();
    let dir = scratch(name);
    let path = crate::monomer_manager::create_library_in(&dir, "Verify extras").unwrap();
    manager_add("BpDeg", "G", DEG);
    manager_add("BpHcy", "C", HCY);
    let lib = crate::monomers::global();
    assert_eq!(lib.find(PolymerType::Peptide, "BpDeg").unwrap().origin, "Verify extras");
    let helm = "PEPTIDE1{[dA].[BpDeg].[BpHcy].G.C.[Aib]}$PEPTIDE1,PEPTIDE1,3:R3-5:R3$$$V2.0";
    let e = pasted(helm);
    (path, e.doc, helm)
}

#[test]
fn manager_monomers_through_files_without_the_library() {
    let (path, d, helm) = user_peptide("files");
    let want = built(helm);
    // Deg = Gly + 2 Et; Hcy = Cys + CH2.
    let mut c = built_doc("PEPTIDE1{[dA].G.C.G.C.[Aib]}$PEPTIDE1,PEPTIDE1,3:R3-5:R3$$$V2.0").analyze().counts;
    *c.get_mut("C").unwrap() += 5;
    *c.get_mut("H").unwrap() += 10;
    assert_eq!(want, hill(&c));
    is(&d, helm, "user monomers");
    // Biomolecule Editor: another BpDeg at the end.
    let mut e = Editor { doc: d.clone(), ..Default::default() };
    let c = biopoly::chains(&e.doc)[0].clone();
    e.selection.atoms = vec![c.residues[0]];
    e.bio_editor_open();
    assert_eq!(e.bio_editor.helm, helm);
    let h2 = "PEPTIDE1{[dA].[BpDeg].[BpHcy].G.C.[Aib].[BpDeg]}$PEPTIDE1,PEPTIDE1,3:R3-5:R3$$$V2.0";
    e.bio_editor.edit_helm(h2);
    assert!(e.bio_editor.message.is_none(), "{:?}", e.bio_editor.message);
    e.bio_editor_apply();
    assert!(e.error.is_none(), "{:?}", e.error);
    let want2 = built(h2);
    is(&e.doc, h2, "user monomers edited");
    let saved = files(&e.doc);
    for (ext, bytes) in &saved {
        let text = String::from_utf8_lossy(bytes);
        assert!(*ext == "cdx" || text.contains("BpDeg"), "{ext}");
    }
    // The user library cleared (as on a machine without it).
    for (ext, bytes) in &saved {
        libs::reset_test_state();
        assert!(crate::residue_lib::monomer_of("BpDeg").is_none());
        let r = open(ext, bytes);
        assert_eq!(labels(&r), labels(&e.doc), "{ext}");
        assert_eq!(formula(&r), want2, "{ext}");
        assert_eq!(copied(&r), h2, "{ext}");
        assert_eq!(r.monomers.len(), 2, "{ext}");
        // Expand and contract while only the document knows them.
        let mut x = Editor { doc: r.clone(), ..Default::default() };
        x.selection.atoms = vec![biopoly::chains(&x.doc)[0].residues[1]];
        x.bio_expand();
        assert!(x.error.is_none(), "{ext}: {:?}", x.error);
        assert_eq!(formula(&x.doc), want2, "{ext} expanded");
        assert_eq!(copied(&x.doc), h2, "{ext} expanded");
        x.selection = Default::default();
        x.bio_contract();
        assert!(x.error.is_none(), "{ext}: {:?}", x.error);
        assert_eq!(copied(&x.doc), h2, "{ext} contracted");
        // Resaved in a fresh session, it still carries them.
        let again = crate::savefmt::encode(&r, ext, true, "").unwrap();
        libs::reset_test_state();
        let r2 = open(ext, &again);
        assert_eq!(formula(&r2), want2, "{ext} resaved");
        assert_eq!(copied(&r2), h2, "{ext} resaved");
        // And the resave of the expand/contract round as well.
        let again = crate::savefmt::encode(&x.doc, ext, true, "").unwrap();
        libs::reset_test_state();
        let r3 = open(ext, &again);
        assert_eq!(copied(&r3), h2, "{ext} contracted resaved");
    }
    // The library file reads back the same.
    let text = std::fs::read_to_string(&path).unwrap();
    assert_eq!(libs::file_text(&libs::read_file(&path).unwrap()).unwrap(), text);
    libs::reset_test_state();
}

/// Monomer Libraries settings: the user library switched off, then moved
/// after the document library; a document opened while it is off.
#[test]
fn library_settings_and_document_monomers() {
    let (path, d, helm) = user_peptide("settings");
    let want = built(helm);
    let saved = files(&d);
    let mut v = libs::settings();
    let user = v.iter().position(|s| matches!(&s.source, libs::Source::User(p) if *p == path)).unwrap();
    v[user].enabled = false;
    libs::save_settings(v.clone());
    assert!(crate::residue_lib::monomer_of("BpDeg").is_none());
    // The document still reads, from what it carries.
    for (ext, bytes) in &saved {
        let r = open(ext, bytes);
        assert_eq!(formula(&r), want, "{ext} with the library off");
        assert_eq!(copied(&r), helm, "{ext} with the library off");
    }
    // On again: the user library's definition, not a second copy.
    v[user].enabled = true;
    libs::save_settings(v);
    assert_eq!(crate::residue_lib::monomer_of("BpDeg").unwrap().origin, "Verify extras");
    libs::reset_test_state();
}

/// A drawing made with the user library, then saved after the library was
/// switched off in the same session (the drawing never came from a file):
/// the saved file must still carry the definitions it uses.
#[test]
fn a_drawing_saved_after_its_library_is_switched_off_keeps_its_monomers() {
    let (path, d, helm) = user_peptide("off");
    let want = built(helm);
    let mut v = libs::settings();
    let user = v.iter().position(|s| matches!(&s.source, libs::Source::User(p) if *p == path)).unwrap();
    v[user].enabled = false;
    // What Preferences does before it applies the new list.
    libs::keep_used(&d);
    libs::save_settings(v);
    // The open drawing keeps its meaning.
    assert_eq!(formula(&d), want);
    assert_eq!(copied(&d), helm);
    for (ext, bytes) in files(&d) {
        libs::reset_test_state();
        let r = open(ext, &bytes);
        assert_eq!(formula(&r), want, "{ext}");
        assert_eq!(copied(&r), helm, "{ext}");
    }
    libs::reset_test_state();
}

/// Files for the lead (`OUT` = folder, `MISC` = second folder).
#[test]
#[ignore]
fn write_verify14_files() {
    use crate::monomer_window::Defaults;
    use crate::sequence::Kind;
    let out = PathBuf::from(std::env::var("OUT").expect("OUT"));
    let misc = PathBuf::from(std::env::var("MISC").expect("MISC"));
    std::fs::create_dir_all(&out).unwrap();
    std::fs::create_dir_all(&misc).unwrap();
    libs::reset_test_state();
    let mut docs: Vec<(String, Doc, String)> = vec![];
    for (name, helm, note) in [
        ("repeat_ac_am", "PEPTIDE1{[ac].(A.[dK])'2'.[Aib].[Nle].[am]}$$$$V2.0", "repeat written out; Ac and NH2 termini; D-Lys"),
        ("repeat_in_disulfide_loop", "PEPTIDE1{C.(G.[dA])'2'.C}$PEPTIDE1,PEPTIDE1,1:R3-6:R3$$$V2.0", "repeat inside a disulfide ring"),
        ("unknown_in_bridged_peptide", "PEPTIDE1{[dA].?.[Aib].C.G.C}$PEPTIDE1,PEPTIDE1,4:R3-6:R3$$$V2.0", "? residue, left out of the formula"),
        ("blob_c_end", "PEPTIDE1{G.A}|BLOB1{Bead}$PEPTIDE1,BLOB1,2:R2-?:?$$$V2.0", "BLOB Bead on the C end"),
        ("blob_side_chain_bridged", "PEPTIDE1{C.[dK].G.C}|BLOB1{Antibody}$PEPTIDE1,PEPTIDE1,1:R3-4:R3|PEPTIDE1,BLOB1,2:R3-?:?$$$V2.0", "BLOB on D-Lys side chain, disulfide"),
        ("blob_n_end", "PEPTIDE1{A.[Aib].G}|BLOB1{Resin}$PEPTIDE1,BLOB1,1:R1-?:?$$$V2.0", "BLOB Resin on the N end"),
        ("rna_ps_ome", "RNA1{R(A)P.R(C)[sP].[mR](G)P.R(U)}$$$$V2.0", "RNA with a phosphorothioate and a 2'-OMe sugar"),
        ("dna_strand", "RNA1{[dR](A)P.[dR](C)P.[dR](G)P.[dR](T)}$$$$V2.0", "DNA strand"),
        ("rna_blob", "RNA1{R(A)P.R(C)}|BLOB1{Bead}$RNA1,BLOB1,4:R2-?:?$$$V2.0", "BLOB on the 3' end of RNA"),
    ] {
        docs.push((name.into(), pasted(helm).doc, note.into()));
    }
    let mut d = pasted("PEPTIDE1{[dA].?.[Aib].C.G.C}$PEPTIDE1,PEPTIDE1,4:R3-6:R3$$$V2.0").doc;
    display(&mut d, |b| {
        b.one_letter = true;
        b.ids = true;
        b.termini = false;
    });
    docs.push(("unknown_one_letter_ids_no_termini".into(), d, "display settings: one-letter, IDs, termini hidden".into()));
    let lib = crate::monomers::global();
    let typed = |d: Defaults, text: &str| {
        let mut e = Editor { tool: Tool::Monomer, ..Default::default() };
        e.bio.set = 1;
        e.bio.nucleotide = d;
        for c in text.chars() {
            assert!(e.hotkey_char(c));
        }
        e.doc
    };
    let mut dft = Defaults::default();
    dft.set(Kind::Rna, lib.find(PolymerType::Rna, "mR").unwrap()).unwrap();
    dft.set(Kind::Rna, lib.find(PolymerType::Rna, "sP").unwrap()).unwrap();
    let rna_default = typed(dft, "ACGU");
    let mut index = String::new();
    let mut privates = String::new();
    let mut write = |dir: &PathBuf, name: &str, d: &Doc, note: &str, index: &mut String| {
        let helm = crate::biopolymer::helm_text(d).unwrap_or_else(|e| format!("({e})"));
        let f = formula(d);
        let xml = String::from_utf8(crate::savefmt::encode(d, "cdxml", true, "").unwrap()).unwrap();
        let cdx = crate::savefmt::encode(d, "cdx", true, "").unwrap();
        std::fs::write(dir.join(format!("{name}.cdxml")), &xml).unwrap();
        std::fs::write(dir.join(format!("{name}.cdx")), &cdx).unwrap();
        std::fs::write(dir.join(format!("{name}.bond")), crate::savefmt::encode(d, "bond", true, "").unwrap()).unwrap();
        std::fs::write(dir.join(format!("{name}.txt")), format!("{helm}\r\n{f}\r\n{note}\r\n")).unwrap();
        *index += &format!("{name}\t{f}\t{helm}\t{note}\n");
        let cdx_hits = cdx.windows(9).filter(|w| w == b"Bondpaper").count();
        privates += &format!("{name}\tCDXML {:?}\tCDX 'Bondpaper' strings {cdx_hits}\n", private_counts(&xml));
    };
    for (name, d, note) in &docs {
        write(&out, name, d, note, &mut index);
    }
    std::fs::write(out.join("index.txt"), &index).unwrap();
    // Misc: the Manager's user library and a document using it; BLOB and
    // RNA-default examples.
    let mut mindex = String::new();
    let (path, d, helm) = user_peptide("write");
    std::fs::copy(&path, misc.join("verify14_user_monomers.json")).unwrap();
    write(&misc, "user_library_peptide", &d, &format!("needs verify14_user_monomers.json for ChemDraw; {helm}"), &mut mindex);
    libs::reset_test_state();
    write(&misc, "rna_default_mR_sP_typed", &rna_default, "ACGU typed with the defaults sugar mR and phosphate sP", &mut mindex);
    write(&misc, "blob_c_end", &pasted("PEPTIDE1{G.A}|BLOB1{Bead}$PEPTIDE1,BLOB1,2:R2-?:?$$$V2.0").doc, "BLOB Bead on the C end", &mut mindex);
    write(&misc, "blob_alone", &pasted("BLOB1{Surface}$$$$V2.0").doc, "a BLOB alone", &mut mindex);
    std::fs::write(misc.join("index.txt"), &mindex).unwrap();
    std::fs::write(out.join("private_attributes.txt"), &privates).unwrap();
    println!("{index}{mindex}{privates}");
}

/// `?` at a chain end: hiding the termini keeps the formula (the end group
/// the shown terminus counts), here and through the files.
#[test]
fn unknown_chain_ends_with_hidden_termini() {
    for (h, without) in [
        ("PEPTIDE1{?.A.G}$$$$V2.0", "PEPTIDE1{A.G}$$$$V2.0"),
        ("PEPTIDE1{A.G.?}$$$$V2.0", "PEPTIDE1{A.G}$$$$V2.0"),
        ("PEPTIDE1{?.[dA].?}$$$$V2.0", "PEPTIDE1{[dA]}$$$$V2.0"),
    ] {
        let want = built(without);
        let mut d = pasted(h).doc;
        is_f(&d, h, &want, false, h);
        display(&mut d, |b| b.termini = false);
        is_f(&d, h, &want, false, &format!("{h} termini hidden"));
    }
}

/// A monomer drawn with a wedge keeps its configuration: the Manager
/// writes `@`/`@@` and the built monomer has the drawn CIP label (the
/// SMILES writer refused wedge bonds, so such a monomer could not be made).
#[test]
fn a_wedged_monomer_keeps_its_configuration() {
    libs::reset_test_state();
    let dir = scratch("wedge");
    crate::monomer_manager::create_library_in(&dir, "Wedge test").unwrap();
    for (sym, smiles, cip) in [("BpLHcy", HCY, 'S'), ("BpDHcy", "[*:1]N[C@H](CCS[*:3])C(=O)[*:2]", 'R')] {
        let d = drawn(smiles);
        assert!(d.bonds.iter().any(|b| matches!(b.2, 4 | 5)), "drawn with a wedge");
        manager_add(sym, "C", smiles);
        let m = crate::monomers::global().find(PolymerType::Peptide, sym).unwrap();
        assert!(m.smiles.contains('@'), "{}", m.smiles);
        let b = m.build().unwrap();
        let st = b.doc.stereo();
        assert_eq!(st.centres.iter().filter_map(|c| c.1).collect::<Vec<_>>(), [cip], "{sym}: {}", m.smiles);
    }
    // Plain drawings still give plain SMILES.
    assert!(!crate::monomer_manager::stereo_smiles(&Doc::from_smiles("NC(C)C(=O)O").unwrap()).unwrap().contains('@'));
    libs::reset_test_state();
    let _ = std::fs::remove_dir_all(dir);
}

/// With the termini hidden, a chain end in a side-chain bridge keeps its
/// own end group: the C-terminal Cys of a disulfide keeps its OH.
#[test]
fn hidden_termini_on_bridged_chain_ends() {
    for h in [
        "PEPTIDE1{A.C.G.C}$PEPTIDE1,PEPTIDE1,2:R3-4:R3$$$V2.0",
        "PEPTIDE1{C.G.C.A}$PEPTIDE1,PEPTIDE1,1:R3-3:R3$$$V2.0",
        "PEPTIDE1{C.G.G.C}$PEPTIDE1,PEPTIDE1,1:R3-4:R3$$$V2.0",
        "PEPTIDE1{K.A.A.E}$PEPTIDE1,PEPTIDE1,1:R3-4:R3$$$V2.0",
        "PEPTIDE1{[dC].Y.F.Q}|PEPTIDE2{G.C.N.C}$PEPTIDE1,PEPTIDE2,1:R3-4:R3$$$V2.0",
    ] {
        let mut d = pasted(h).doc;
        display(&mut d, |b| b.termini = false);
        is(&d, h, &format!("{h} termini hidden"));
    }
}
