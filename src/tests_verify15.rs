//! Verification after round 15: an oligo and peptide chemist's session end
//! to end with the round-15 additions (modified strands typed and pasted,
//! Merge Side Chains keeping stereo, document-monomer clashes, BLOBs, the
//! data object a drag of a selection offers), each step checked through
//! CDXML, CDX and `.bond` and Copy As HELM against the formula of the HELM's
//! own full-atom build.
//!
//! The modified parts come from the installed ChemDraw libraries, read at
//! run time when they exist; otherwise from hand-written textbook
//! structures (LNA, MOE, 5-methylcytosine from `tests_r15_3`, 2'-fluoro
//! ribose here).
use crate::biopoly;
use crate::commands::Cmd;
use crate::editor::{Editor, Tool};
use crate::model::Doc;
use crate::monomer_libs as libs;
use crate::monomer_window::Defaults;
use crate::monomers::{Library, Monomer, PolymerType, Role};
use crate::selection::Selection;
use crate::sequence::Kind;
use crate::tests_verify14::private_counts;
use eframe::egui::vec2;
use std::path::PathBuf;

fn formula(d: &Doc) -> String {
    d.analyze().formula()
}
fn built(helm: &str) -> String {
    formula(&crate::helm_build::structure(helm, crate::monomers::global()).unwrap_or_else(|e| panic!("{helm}: {e}")))
}
fn copied(d: &Doc) -> String {
    let e = Editor { doc: d.clone(), ..Default::default() };
    e.copy_as_text(Cmd::CopyHelm).unwrap_or_else(|err| panic!("{err}: labels {:?}, {} atoms", labels(d), d.atoms.len()))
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
fn cip(d: &Doc) -> Vec<char> {
    d.stereo().centres.iter().filter_map(|c| c.1).collect()
}

/// The drawing has formula `want` and copies as `helm`, here and after each
/// of CDXML, CDX and `.bond` (twice), with the same residues and BLOBs; the
/// reopened drawing expanded and contracted again is the same molecule.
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
/// The formula of `helm` less the atoms a BLOB's link replaces.
fn minus(helm: &str, el: &[(&str, usize)]) -> String {
    let mut c = crate::helm_build::structure(helm, crate::monomers::global()).unwrap_or_else(|e| panic!("{helm}: {e}")).analyze().counts;
    for (e, n) in el {
        *c.get_mut(*e).unwrap_or_else(|| panic!("{helm}: no {e}")) -= n;
    }
    let mut keys: Vec<&String> = c.keys().filter(|k| c[*k] > 0).collect();
    let carbon = c.get("C").copied().unwrap_or(0) > 0;
    keys.sort_by_key(|k| (if carbon && k.as_str() == "C" { 0 } else if carbon && k.as_str() == "H" { 1 } else { 2 }, k.to_string()));
    keys.iter().map(|k| if c[*k] == 1 { k.to_string() } else { format!("{k}{}", c[*k]) }).collect()
}

// ------------------------------------------------------------ libraries

/// The installed ChemDraw libraries when present (read at run time), else
/// the built-in library with hand-written LR, MOE, 5meC and fR. Installed
/// for the calling thread; `true` when the installed libraries were used.
fn oligo_library() -> (&'static Library, bool) {
    let dirs = crate::monomers::chemdraw_dirs();
    let mut lib = Library::built_in();
    let installed = !dirs.is_empty();
    for d in &dirs {
        lib.load_dir(d);
    }
    let has = |l: &Library, s: &str| l.find(PolymerType::Rna, s).is_some();
    if !(has(&lib, "LR") && has(&lib, "MOE") && has(&lib, "5meC") && has(&lib, "fR")) {
        lib = crate::tests_r15_3::library_with_modified_parts();
        let sugar = [(1, "H"), (2, "H"), (3, "OH")];
        lib.monomers.push(Monomer::new("fR", "2'-Fluoro ribose", PolymerType::Rna, Role::Backbone, "R", "[*:1]OCC1OC([*:3])C(F)C1O[*:2]", &sugar));
        return (crate::monomers::install(lib), false);
    }
    (crate::monomers::install(lib), installed)
}
fn defaults(kind: Kind, parts: &[&str]) -> Defaults {
    let mut d = Defaults::default();
    for p in parts {
        let m = crate::monomers::global().find(PolymerType::Rna, p).unwrap_or_else(|| panic!("{p}"));
        d.set(kind, m).unwrap_or_else(|e| panic!("{p}: {e}"));
    }
    d
}
fn typed(set: usize, d: Defaults, text: &str) -> Editor {
    let mut e = Editor { tool: Tool::Monomer, ..Default::default() };
    e.bio.set = set;
    e.bio.nucleotide = d;
    for c in text.chars() {
        assert!(e.hotkey_char(c), "{c}");
        assert!(e.error.is_none(), "{c}: {:?}", e.error);
    }
    e
}

/// Strands and peptides on a BLOB: the HELM, the HELM of the same polymer
/// without the BLOB, and the atoms the BLOB's link replaces.
pub(crate) type BlobCase = (&'static str, &'static str, &'static str, &'static [(&'static str, usize)], &'static str);
pub(crate) const WITH_BLOBS: [BlobCase; 3] = [
    (
        "gapmer_blob_3p",
        "RNA1{[MOE](A)[sP].[fR](C)[sP].[LR](G)}|BLOB1{Bead}$RNA1,BLOB1,7:R2-?:?$$$V2.0",
        "RNA1{[MOE](A)[sP].[fR](C)[sP].[LR](G)}$$$$V2.0",
        &[("H", 1)],
        "short mixed strand on a Bead at its 3' end",
    ),
    (
        "peptide_blob_bridged",
        "PEPTIDE1{[ac].C.[dK].G.C.[am]}|BLOB1{Antibody}$PEPTIDE1,PEPTIDE1,2:R3-5:R3|PEPTIDE1,BLOB1,3:R3-?:?$$$V2.0",
        "PEPTIDE1{[ac].C.[dK].G.C.[am]}$PEPTIDE1,PEPTIDE1,2:R3-5:R3$$$V2.0",
        &[("H", 1)],
        "Ac/NH2 caps, disulfide, Antibody BLOB on the D-Lys side chain",
    ),
    (
        "peptide_blob_c_end",
        "PEPTIDE1{A.[Aib].G}|BLOB1{Resin}$PEPTIDE1,BLOB1,3:R2-?:?$$$V2.0",
        "PEPTIDE1{A.[Aib].G}$$$$V2.0",
        &[("O", 1), ("H", 1)],
        "Resin BLOB on the C end",
    ),
];

/// Modified strands of the kinds an oligo chemist orders.
pub(crate) const GAPMERS: [(&str, &str, &str); 4] = [
    ("gapmer_moe_ps", "RNA1{[MOE](A)[sP].[MOE]([5meC])[sP].[dR](G)[sP].[dR](T)[sP].[dR](A)[sP].[MOE](G)[sP].[MOE](T)}$$$$V2.0", "MOE-DNA-MOE gapmer, full phosphorothioate, 5-methyl-C"),
    ("gapmer_lna_ps", "RNA1{[LR](G)[sP].[LR]([5meC])[sP].[dR](A)[sP].[dR](T)[sP].[dR](G)[sP].[LR](A)[sP].[LR](T)}$$$$V2.0", "LNA-DNA-LNA gapmer, full phosphorothioate"),
    ("sirna_2f_ome", "RNA1{[fR](A)[sP].[mR](C)[sP].[fR](G)P.[mR](U)P.[fR](A)P.[mR](C)}$$$$V2.0", "siRNA-style alternating 2'-F / 2'-OMe, two PS at the 5' end"),
    ("fixture44_mixed", "RNA1{[LR](A)[sP].[MOE](T)[sP].[dR](C)[sP].[mR](G)P.[fR](U)}$$$$V2.0", "the HELM of the lead's fixture 44 (ChemDraw copied it back unchanged)"),
];

#[test]
fn modified_strands_pasted_keep_the_molecule_through_files() {
    let (_, installed) = oligo_library();
    eprintln!("verify15 oligo library: {}", if installed { "installed ChemDraw" } else { "hand-written" });
    for (name, h, _) in GAPMERS {
        let e = pasted(h);
        assert!(e.status.contains("Pasted"), "{name}: {}", e.status);
        // Contracted: one residue per nucleotide.
        let n = h.split('{').nth(1).unwrap().split('}').next().unwrap().matches('(').count();
        assert_eq!(labels(&e.doc).first().map(|c| c.len()), Some(n), "{name}: {:?}", labels(&e.doc));
        is(&e.doc, h, name);
    }
}

#[test]
fn modified_strands_typed_keep_the_molecule_through_files() {
    oligo_library();
    for (set, kind, parts, text, want) in [
        (1, Kind::Rna, &["LR", "sP"][..], "GCAU", "RNA1{[LR](G)[sP].[LR](C)[sP].[LR](A)[sP].[LR](U)}$$$$V2.0"),
        (1, Kind::Rna, &["MOE", "sP"][..], "ACGU", "RNA1{[MOE](A)[sP].[MOE](C)[sP].[MOE](G)[sP].[MOE](U)}$$$$V2.0"),
        (1, Kind::Rna, &["fR", "P"][..], "GAUC", "RNA1{[fR](G)P.[fR](A)P.[fR](U)P.[fR](C)}$$$$V2.0"),
        (2, Kind::Dna, &["dR", "sP"][..], "TTAG", "RNA1{[dR](T)[sP].[dR](T)[sP].[dR](A)[sP].[dR](G)}$$$$V2.0"),
    ] {
        let e = typed(set, defaults(kind, parts), text);
        assert_eq!(copied(&e.doc), want, "{parts:?}");
        is(&e.doc, want, &format!("typed {parts:?} {text}"));
    }
    // A typed LNA strand with one residue changed to a 2'-F by Replace and
    // one prepended: still the HELM's molecule through the files.
    let mut e = typed(1, defaults(Kind::Rna, &["LR", "sP"]), "ACG");
    let c = biopoly::chains(&e.doc)[0].clone();
    let fl = crate::nucleotide_parts::residue_label("fR", "C", Some("sP")).unwrap();
    biopoly::replace(&mut e.doc, c.residues[1], &fl).unwrap();
    let c = biopoly::chains(&e.doc)[0].clone();
    let first = crate::nucleotide_parts::residue_label("MOE", "T", None).unwrap();
    biopoly::insert(&mut e.doc, &c, 0, &first).unwrap();
    let h = copied(&e.doc);
    assert_eq!(h, "RNA1{[MOE](T)P.[LR](A)[sP].[fR](C)[sP].[LR](G)}$$$$V2.0");
    is(&e.doc, &h, "typed, replaced and prepended");
}

/// Fixture 44 (drawn by ChemDraw 23 from the same HELM) has the formula of
/// Bondpaper's paste and copies as ChemDraw copied it.
#[test]
fn fixture_44_is_the_pasted_molecule() {
    let (_, installed) = oligo_library();
    let p = PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("tests/fixtures/chemdraw_authored/44_helm_modified_strand.cdxml");
    if !installed || !p.is_file() {
        return;
    }
    let h = GAPMERS[3].1;
    let ours = pasted(h).doc;
    for ext in ["cdxml", "cdx"] {
        let bytes = std::fs::read(p.with_extension(ext)).unwrap();
        let theirs = open(ext, &bytes);
        assert_eq!(crate::labels::expanded(&theirs).analyze().formula(), formula(&ours), "{ext}");
        assert_eq!(copied(&theirs), h, "{ext}");
    }
}

// ------------------------------------------------------------- peptides

/// Ala-Lys-Gly with `extra` (SMILES-free: a chain of carbons) on the Lys
/// side chain, merged into a document monomer.
fn merged_lysine(carbons: usize) -> Editor {
    let mut e = Editor { tool: Tool::Monomer, ..Default::default() };
    for c in "AKG".chars() {
        assert!(e.hotkey_char(c));
    }
    let lys = biopoly::chains(&e.doc)[0].residues[1];
    let mut prev = lys;
    for k in 0..carbons {
        // Down from the residue, away from the neighbouring residues.
        let p = e.doc.atoms[lys].p + vec2(if k % 2 == 0 { 0. } else { 16. }, 30. + 14. * k as f32);
        let m = e.doc.add(p, "C");
        e.doc.link(prev, m, 1);
        prev = m;
    }
    e.selection.atoms = vec![lys];
    e.bio_merge();
    assert!(e.error.is_none(), "{:?}", e.error);
    e
}

/// Merge Side Chains: the document monomer keeps the L configuration
/// through CDXML, CDX and .bond reopened in a fresh session.
#[test]
fn merged_side_chain_stereo_survives_files_in_a_fresh_session() {
    libs::reset_test_state();
    let e = merged_lysine(1);
    assert_eq!(labels(&e.doc), [["Ala", "Lys1", "Gly"]]);
    let f = formula(&e.doc);
    assert_eq!(f, "C12H24N4O4");
    let h = copied(&e.doc);
    assert_eq!(h, "PEPTIDE1{A.[Lys1].G}$$$$V2.0");
    for (how, bytes) in files(&e.doc) {
        libs::reset_test_state();
        let r = open(how, &bytes);
        assert_eq!(labels(&r), [["Ala", "Lys1", "Gly"]], "{how}");
        assert_eq!(formula(&r), f, "{how}");
        assert_eq!(copied(&r), h, "{how}");
        let m = crate::residue_lib::monomer_of("Lys1").unwrap_or_else(|| panic!("{how}: Lys1 not registered"));
        assert_eq!(cip(&m.build().unwrap().doc), ['S'], "{how}: {}", m.smiles);
        let mut x = r.clone();
        let c = biopoly::chains(&x)[0].clone();
        biopoly::expand(&mut x, &c).unwrap();
        assert_eq!(cip(&x).iter().filter(|&&c| c == 'S').count(), 2, "{how}: Ala and Lys α-carbons {:?}", cip(&x));
        assert_eq!(formula(&x), f, "{how}");
    }
    libs::reset_test_state();
}

/// Two documents whose merged monomers are both `Lys1` but differ (methyl
/// and ethyl): opened in one session, the second is renamed and both keep
/// their molecule; the renamed one saves and reopens as itself.
#[test]
fn clashing_document_monomers_keep_both_molecules() {
    let dir = std::env::temp_dir().join(format!("bondpaper-verify15-{}", std::process::id()));
    let _ = std::fs::remove_dir_all(&dir);
    std::fs::create_dir_all(&dir).unwrap();
    libs::reset_test_state();
    let a = merged_lysine(1);
    let fa = formula(&a.doc);
    std::fs::write(dir.join("methyl.cdxml"), a.doc.cdxml()).unwrap();
    libs::reset_test_state();
    let b = merged_lysine(2);
    let fb = formula(&b.doc);
    assert_eq!(labels(&b.doc), [["Ala", "Lys1", "Gly"]]);
    // Nε-ethyl lysine: one CH2 more than the methyl one.
    assert_eq!((fa.as_str(), fb.as_str()), ("C12H24N4O4", "C13H26N4O4"));
    std::fs::write(dir.join("ethyl.cdx"), b.doc.to_cdx().unwrap()).unwrap();
    assert_ne!(fa, fb);
    libs::reset_test_state();
    let mut ea = Editor::default();
    ea.load(dir.join("methyl.cdxml")).unwrap();
    assert_eq!(formula(&ea.doc), fa);
    let mut eb = Editor::default();
    eb.load(dir.join("ethyl.cdx")).unwrap();
    assert_eq!(formula(&eb.doc), fb, "{}", eb.status);
    assert_eq!(labels(&eb.doc), [["Ala", "Lys2", "Gly"]], "{}", eb.status);
    assert!(eb.status.contains("Lys2"), "{}", eb.status);
    // The first document is unchanged by the second.
    assert_eq!(formula(&ea.doc), fa);
    assert_eq!(copied(&ea.doc), "PEPTIDE1{A.[Lys1].G}$$$$V2.0");
    assert_eq!(copied(&eb.doc), "PEPTIDE1{A.[Lys2].G}$$$$V2.0");
    // Pasting the ethyl chain into the methyl document: two molecules, each
    // its own.
    // (dropped as a drag from the other tab drops it)
    let mut ed = Editor { doc: ea.doc.clone(), ..Default::default() };
    ed.drop_doc(eb.doc.clone(), vec2(0., 120.), "Drop");
    let both = ed.doc.clone();
    let f_both = formula(&both);
    assert_eq!(labels(&both).len(), 2);
    for (how, bytes) in files(&both) {
        libs::reset_test_state();
        let r = open(how, &bytes);
        assert_eq!(formula(&r), f_both, "{how}");
        let mut l = labels(&r);
        l.sort();
        assert_eq!(l, [["Ala", "Lys1", "Gly"], ["Ala", "Lys2", "Gly"]], "{how}");
    }
    let _ = std::fs::remove_dir_all(&dir);
    libs::reset_test_state();
}

/// A BLOB on a peptide or a modified strand: the formula leaves the BLOB
/// out (and the H or OH its link replaces), through every file.
#[test]
fn blobs_on_peptides_and_modified_strands() {
    oligo_library();
    for (name, h, base, gone, _) in WITH_BLOBS {
        let e = pasted(h);
        assert_eq!(crate::blob::blobs(&e.doc).len(), 1, "{name}");
        is_f(&e.doc, h, &minus(base, gone), false, name);
        assert!(crate::blob::formula_note(&e.doc).is_some_and(|n| n.contains("not in the formula")), "{name}");
    }
    libs::reset_test_state();
}

// ---------------------------------------------------- drag-and-drop data

/// The data object a system drag of part of a strand offers: every format
/// of Copy; CDXML and CDX read back as the selected residues with the
/// formula of their HELM, the molfile as the same molecule in atoms.
#[test]
fn drag_data_of_a_selected_part_of_a_strand_is_that_part() {
    oligo_library();
    let h = GAPMERS[0].1;
    let d = pasted(h).doc;
    let c = biopoly::chains(&d)[0].clone();
    let set = Selection { atoms: c.residues[..3].to_vec(), ..Default::default() };
    let piece = set.crop(&d);
    let part = "RNA1{[MOE](A)[sP].[MOE]([5meC])[sP].[dR](G)}$$$$V2.0";
    assert_eq!(copied(&piece), part);
    let want = built(part);
    assert_eq!(formula(&piece), want);
    let p = crate::clipboard::payload(&piece, true, true);
    let offered = crate::dragdrop::offered_formats(&p, false);
    // R16-2: ChemDraw offers no plain text; the CDXML text is opt-in.
    for f in [crate::clipboard::CDX_FORMAT, crate::clipboard::MOL_FORMAT, crate::clipboard::PNG_FORMAT, crate::dragdrop::DRAG_FORMAT] {
        assert!(offered.contains(&f), "{f} missing from {offered:?}");
    }
    assert!(!offered.contains(&crate::clipboard::TEXT_FORMAT));
    let x = Doc::parse(&p.cdxml, "cdxml").unwrap();
    assert_eq!((formula(&x), copied(&x)), (want.clone(), part.into()), "CDXML");
    let x = Doc::from_cdx(p.cdx.as_ref().unwrap()).unwrap();
    assert_eq!((formula(&x), copied(&x)), (want.clone(), part.into()), "CDX");
    let mol = p.mol.as_ref().expect("a molfile");
    let x = Doc::parse(mol, "mol").unwrap();
    assert_eq!(formula(&x), want, "molfile");
    assert!(p.image.is_some(), "a picture");
}

/// The drag data of a residue drawn with a document monomer carries its
/// definition: read in another session it is the same molecule.
#[test]
fn drag_data_of_a_document_monomer_carries_its_definition() {
    libs::reset_test_state();
    let e = merged_lysine(1);
    let f = formula(&e.doc);
    let all = Selection { atoms: (0..e.doc.atoms.len()).collect(), ..Default::default() };
    let piece = all.crop(&e.doc);
    let p = crate::clipboard::payload(&piece, true, true);
    libs::reset_test_state();
    let x = Doc::parse(&p.cdxml, "cdxml").unwrap();
    assert_eq!(formula(&x), f, "CDXML");
    libs::reset_test_state();
    let x = Doc::from_cdx(p.cdx.as_ref().unwrap()).unwrap();
    assert_eq!(formula(&x), f, "CDX");
    let x = Doc::parse(p.mol.as_ref().unwrap(), "mol").unwrap();
    assert_eq!(formula(&x), f, "molfile");
    libs::reset_test_state();
}

// -------------------------------------------------- files for the lead

/// Files for the lead (`OUT` biopolymers, `MISC` the rest): CDXML, CDX and
/// .bond with a .txt of Copy As HELM and the formula, and the count of
/// private attributes in each fresh file.
#[test]
#[ignore]
fn write_verify15_files() {
    let out = PathBuf::from(std::env::var("OUT").expect("OUT"));
    let misc = PathBuf::from(std::env::var("MISC").expect("MISC"));
    std::fs::create_dir_all(&out).unwrap();
    std::fs::create_dir_all(&misc).unwrap();
    let mut index = String::new();
    let mut privates = String::new();
    let mut write = |dir: &PathBuf, name: &str, d: &Doc, note: &str| {
        let helm = crate::biopolymer::helm_text(d).unwrap_or_else(|e| format!("({e})"));
        let f = formula(d);
        let xml = String::from_utf8(crate::savefmt::encode(d, "cdxml", true, "").unwrap()).unwrap();
        let cdx = crate::savefmt::encode(d, "cdx", true, "").unwrap();
        std::fs::write(dir.join(format!("{name}.cdxml")), &xml).unwrap();
        std::fs::write(dir.join(format!("{name}.cdx")), &cdx).unwrap();
        std::fs::write(dir.join(format!("{name}.bond")), crate::savefmt::encode(d, "bond", true, "").unwrap()).unwrap();
        std::fs::write(dir.join(format!("{name}.txt")), format!("{helm}\r\n{f}\r\n{note}\r\n")).unwrap();
        index += &format!("{}\t{name}\t{f}\t{helm}\t{note}\n", dir.file_name().unwrap().to_string_lossy());
        let cdx_hits = cdx.windows(9).filter(|w| w == b"Bondpaper").count();
        privates += &format!("{name}\tCDXML {:?}\tCDX 'Bondpaper' strings {cdx_hits}\n", private_counts(&xml));
    };
    let (_, installed) = oligo_library();
    let lib_note = if installed { "installed ChemDraw monomers" } else { "hand-written LR/MOE/5meC/fR" };
    for (name, h, note) in GAPMERS {
        write(&out, name, &pasted(h).doc, &format!("pasted; {note}; {lib_note}"));
    }
    for (name, set, kind, parts, text) in [
        ("typed_lna_ps", 1, Kind::Rna, &["LR", "sP"][..], "GCAU"),
        ("typed_moe_ps", 1, Kind::Rna, &["MOE", "sP"][..], "ACGU"),
        ("typed_2f", 1, Kind::Rna, &["fR", "P"][..], "GAUC"),
    ] {
        write(&out, name, &typed(set, defaults(kind, parts), text).doc, &format!("typed {text} with defaults {parts:?}; {lib_note}"));
    }
    let d = pasted(GAPMERS[0].1).doc;
    let c = biopoly::chains(&d)[0].clone();
    let piece = Selection { atoms: c.residues[..3].to_vec(), ..Default::default() }.crop(&d);
    let p = crate::clipboard::payload(&piece, true, true);
    std::fs::write(misc.join("drag_first3_of_moe_gapmer.cdxml"), &p.cdxml).unwrap();
    std::fs::write(misc.join("drag_first3_of_moe_gapmer.cdx"), p.cdx.as_ref().unwrap()).unwrap();
    if let Some(m) = &p.mol {
        std::fs::write(misc.join("drag_first3_of_moe_gapmer.mol"), m).unwrap();
    }
    std::fs::write(
        misc.join("drag_first3_of_moe_gapmer.txt"),
        format!(
            "formats offered: {:?}\r\n{}\r\n{}\r\ndrag data (CDXML, CDX, molfile) of the first three residues of gapmer_moe_ps\r\n",
            crate::dragdrop::offered_formats(&p, false),
            copied(&piece),
            formula(&piece)
        ),
    )
    .unwrap();
    for (name, h, _, _, note) in WITH_BLOBS {
        write(&out, name, &pasted(h).doc, &format!("{note}; the BLOB is not in the formula"));
    }
    libs::reset_test_state();
    let e = merged_lysine(1);
    write(&out, "merged_methyl_lysine", &e.doc, "Merge Side Chains: Lys1 = Nε-methyl-L-lysine; expand it: the Lys α-carbon is (S)");
    // Each file is saved while its own monomer is registered (a reset
    // before the save would drop the definition the file carries).
    let dir = std::env::temp_dir().join(format!("bondpaper-verify15-files-{}", std::process::id()));
    let _ = std::fs::remove_dir_all(&dir);
    std::fs::create_dir_all(&dir).unwrap();
    std::fs::write(dir.join("methyl.cdxml"), e.doc.cdxml()).unwrap();
    libs::reset_test_state();
    let e2 = merged_lysine(2);
    std::fs::write(dir.join("ethyl.cdx"), e2.doc.to_cdx().unwrap()).unwrap();
    // The ethyl document opened (as the Open command opens it, so its
    // definitions are registered) in a session that knows the methyl one.
    libs::reset_test_state();
    let mut first = Editor::default();
    first.load(dir.join("methyl.cdxml")).unwrap();
    let mut second = Editor::default();
    second.load(dir.join("ethyl.cdx")).unwrap();
    let ethyl = second.doc.clone();
    let _ = std::fs::remove_dir_all(&dir);
    write(&misc, "clash_ethyl_lysine_renamed", &ethyl, &format!("Nε-ethyl lysine merged as Lys1 in another session, opened after the methyl one: renamed Lys2; status: {}", second.status));
    let mut ed = Editor { doc: first.doc.clone(), ..Default::default() };
    ed.drop_doc(ethyl.clone(), vec2(0., 120.), "Drop");
    let both = ed.doc.clone();
    write(&misc, "clash_both_in_one_document", &both, "Lys1 (methyl) and Lys2 (ethyl) in one document: two monomer definitions");
    std::fs::write(out.join("index.txt"), &index).unwrap();
    std::fs::write(misc.join("index.txt"), &index).unwrap();
    std::fs::write(out.join("private_attributes.txt"), &privates).unwrap();
    println!("{index}{privates}");
    libs::reset_test_state();
}

// ------------------------------------------- the lead's authored fixtures

/// Every ChemDraw-authored fixture resaves through CDXML and CDX with no
/// difference the round-11 attribute differ does not allow, and with no
/// difference of the round-9/10 object comparers; the CDX twins read as
/// their CDXML (formula and HELM).
#[test]
fn authored_fixtures_resave_like_chemdraw() {
    let dir = PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("tests/fixtures/chemdraw_authored");
    let Ok(rd) = std::fs::read_dir(&dir) else { return };
    let mut names: Vec<PathBuf> = rd.flatten().map(|e| e.path()).filter(|p| p.extension().is_some_and(|x| x == "cdxml")).collect();
    names.sort();
    let mut table = crate::tests_r11_a4::Table::default();
    let mut report = String::new();
    for p in &names {
        libs::reset_test_state();
        let name = p.file_name().unwrap().to_string_lossy().to_string();
        let orig = std::fs::read_to_string(p).unwrap();
        let (xml, back) = crate::tests_r9_r::resaves(&orig).unwrap_or_else(|e| panic!("{name}: {e}"));
        if let Some(out) = std::env::var_os("V15_FIXTURE_OUT") {
            let o = std::path::Path::new(&out);
            std::fs::create_dir_all(o).unwrap();
            std::fs::write(o.join(&name), &xml).unwrap();
            std::fs::write(o.join(name.replace(".cdxml", ".cdx.cdxml")), &back).unwrap();
        }
        table.add(&name, "", &crate::tests_r11_a4::diff(&orig, &xml));
        table.add(&name, "cdx:", &crate::tests_r11_a4::diff(&orig, &back));
        for (how, out) in [("cdxml", &xml), ("cdx", &back)] {
            for c in crate::tests_r10_2::compare(&orig, out) {
                report += &format!("{name}\t{how}\t{c}\n");
            }
        }
        let twin = p.with_extension("cdx");
        if twin.is_file() {
            let a = Doc::parse(&orig, "cdxml").unwrap();
            let b = Doc::from_cdx(&std::fs::read(&twin).unwrap()).unwrap();
            let fa = crate::labels::expanded(&a).analyze().formula();
            let fb = crate::labels::expanded(&b).analyze().formula();
            if fa != fb {
                report += &format!("{name}\ttwin\tformula {fa} vs {fb}\n");
            }
            let (ha, hb) = (crate::biopolymer::helm_text(&a).ok(), crate::biopolymer::helm_text(&b).ok());
            if ha != hb {
                report += &format!("{name}\ttwin\tHELM {ha:?} vs {hb:?}\n");
            }
        }
    }
    libs::reset_test_state();
    let text = format!("{} fixtures\n{}\n{report}", names.len(), table.text());
    if let Some(out) = std::env::var_os("V15_FIXTURE_REPORT") {
        std::fs::write(out, &text).unwrap();
    }
    let open = table.open();
    assert!(open.is_empty() && report.is_empty(), "{open:#?}\n{text}");
}


/// Bondpaper's own CDX of a biopolymer is read back whole: opening it says
/// nothing was left out (verify-15: a document monomer's object tag made
/// Save and Open report "1 unknown CDX properties", because a String tag's
/// value was counted by the global `Value` layout).
#[test]
fn fresh_biopolymer_cdx_is_read_back_whole() {
    libs::reset_test_state();
    let docs = {
        let e = merged_lysine(1);
        let mut v = vec![("merged document monomer".to_string(), e.doc.clone())];
        oligo_library();
        for (n, h, _) in GAPMERS {
            v.push((n.to_string(), pasted(h).doc));
        }
        for (n, h, _, _, _) in WITH_BLOBS {
            v.push((n.to_string(), pasted(h).doc));
        }
        v
    };
    for (name, d) in &docs {
        let cdx = crate::savefmt::encode(d, "cdx", true, "").unwrap();
        assert_eq!(crate::cdx::unread_note(&cdx), None, "{name}: {:?}", crate::cdx::unknown_tags(&cdx));
    }
    libs::reset_test_state();
}
