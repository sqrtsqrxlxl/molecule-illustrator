//! R15-3: nucleotide completeness.
//!
//! - Any sugar × base × phosphate of the monomer library is one residue
//!   (`crate::nucleotide_parts`), as the Monomers window's defaults, typed
//!   letters and Paste Special ▸ HELM make it.
//! - Modified strands (LNA, MOE, 5-methylcytosine gapmers) paste as
//!   contracted strands with the formula of the atom-by-atom paste.
//! - HELM repeat ranges (`'2-4'`) are refused with a message that says what
//!   to write instead.
//!
//! The LNA (`LR`), MOE (`MOE`) and 5-methylcytosine (`5meC`) monomers used
//! here are hand-written from textbook structures (no stereo), not taken
//! from an installed library; the last test reads the installed ChemDraw
//! libraries at run time when they exist.
use crate::biopoly;
use crate::commands::Cmd;
use crate::editor::{Editor, Tool};
use crate::model::Doc;
use crate::monomer_window::{Defaults, Parts};
use crate::monomers::{Library, Monomer, PolymerType, Role};
use crate::sequence::Kind;

/// The built-in library with three modified parts, hand-written.
pub(crate) fn library_with_modified_parts() -> Library {
    let mut lib = Library::built_in();
    let sugar = [(1, "H"), (2, "H"), (3, "OH")];
    lib.monomers.push(Monomer::new("LR", "Locked ribose (2'-O,4'-C-methylene)", PolymerType::Rna, Role::Backbone, "R", "[*:1]OCC12COC(C1O[*:2])C([*:3])O2", &sugar));
    lib.monomers.push(Monomer::new("MOE", "2'-O-(2-Methoxyethyl)ribose", PolymerType::Rna, Role::Backbone, "R", "[*:1]OCC1OC([*:3])C(OCCOC)C1O[*:2]", &sugar));
    lib.monomers.push(Monomer::new("5meC", "5-Methylcytosine", PolymerType::Rna, Role::Branch, "C", "[*:1]N1C(=O)N=C(N)C(C)=C1", &[(1, "H")]));
    lib
}

/// Installs [`library_with_modified_parts`] for the calling test thread.
pub(crate) fn install() -> &'static Library {
    crate::monomers::install(library_with_modified_parts())
}

fn mono(sym: &str) -> &'static Monomer {
    crate::monomers::global().find(PolymerType::Rna, sym).unwrap_or_else(|| panic!("{sym}"))
}
fn labels(d: &Doc) -> Vec<String> {
    let c = biopoly::chains(d).into_iter().next().expect("a chain");
    c.residues.iter().map(|&i| d.atoms[i].e.clone()).collect()
}
fn typed(set: usize, defaults: Defaults, text: &str) -> Editor {
    let mut e = Editor { tool: Tool::Monomer, ..Default::default() };
    e.bio.set = set;
    e.bio.nucleotide = defaults;
    for c in text.chars() {
        assert!(e.hotkey_char(c), "{c}");
        assert!(e.error.is_none(), "{c}: {:?}", e.error);
    }
    e
}
fn helm(e: &Editor) -> String {
    e.copy_as_text(Cmd::CopyHelm).unwrap_or_else(|err| panic!("{err}"))
}
fn helm_of(d: &Doc) -> String {
    crate::helm_read::helm_of(d).unwrap_or_else(|e| panic!("{e}"))
}
fn formula_of_helm(h: &str) -> String {
    crate::helm_build::structure(h, crate::monomers::global()).unwrap_or_else(|e| panic!("{h}: {e}")).analyze().formula()
}
fn formula(d: &Doc) -> String {
    crate::labels::expanded(d).analyze().formula()
}
fn defaults(kind: Kind, parts: &[&str]) -> Defaults {
    let mut d = Defaults::default();
    for p in parts {
        d.set(kind, mono(p)).unwrap_or_else(|e| panic!("{p}: {e}"));
    }
    d
}

// --------------------------------------------------------------- typing

/// The acceptance criterion: sugar LR and phosphate sP, typed ACG.
#[test]
fn typed_lna_phosphorothioate_strand() {
    install();
    let d = defaults(Kind::Rna, &["LR", "sP"]);
    assert_eq!(d.rna, Parts::new("LR", "A", "sP"));
    let e = typed(1, d, "ACG");
    assert_eq!(labels(&e.doc), ["LR(A)", "sP-LR(C)", "sP-LR(G)"]);
    assert_eq!(biopoly::chains(&e.doc)[0].len(), 3);
    let h = helm(&e);
    assert_eq!(h, "RNA1{[LR](A)[sP].[LR](C)[sP].[LR](G)}$$$$V2.0");
    // The library formula: the residues are the molecule the HELM builds.
    assert_eq!(formula(&e.doc), formula_of_helm(&h));
    assert_eq!(e.doc.analyze().formula(), formula_of_helm(&h));
    // The strand is RNA, not a peptide.
    assert_eq!(biopoly::chains(&e.doc)[0].kind, PolymerType::Rna);
    let xml = e.doc.cdxml();
    assert!(xml.contains(r#"NodeType="Monomer" ExternalConnectionType="RNA""#) && !xml.contains(r#"ExternalConnectionType="Peptide""#));
    assert!(crate::monomer_write::text_label_form(|| e.doc.cdxml()).contains(r#"SequenceType="RNA""#));
}

/// Every default sugar with every default phosphate, on both tabs: the
/// typed strand copies as the HELM of those parts and has its formula.
#[test]
fn any_default_sugar_and_phosphate_types_a_strand() {
    install();
    let mut n = 0;
    for (set, kind, letters) in [(1, Kind::Rna, "GAUC"), (2, Kind::Dna, "GATC")] {
        for sugar in ["R", "dR", "mR", "LR", "MOE"] {
            for link in ["P", "sP"] {
                let d = defaults(kind, &[sugar, link]);
                let e = typed(set, d, letters);
                assert_eq!(labels(&e.doc).len(), 4, "{sugar} {link}");
                let id = |s: &str| if s.chars().count() == 1 { s.to_string() } else { format!("[{s}]") };
                let body: Vec<String> = letters.chars().map(|c| format!("{}({c})", id(sugar))).collect();
                let want = format!("RNA1{{{}}}$$$$V2.0", body.join(&format!("{}.", id(link))));
                let h = helm(&e);
                assert_eq!(h, want, "{sugar} {link} {kind:?}");
                assert_eq!(formula(&e.doc), formula_of_helm(&h), "{h}");
                n += 1;
            }
        }
    }
    assert_eq!(n, 20);
}

/// The nickname table keeps its labels where it has the nucleotide; the
/// rest is made from the parts, the whole strand alike.
#[test]
fn table_labels_stay_and_the_rest_is_generated() {
    install();
    let p = |s: &str, b: &str, l: &str| Parts::new(s, b, l);
    assert_eq!(p("R", "A", "P").label(true).unwrap(), "rA");
    assert_eq!(p("R", "A", "P").label(false).unwrap(), "RNAA");
    assert_eq!(p("dR", "C", "sP").label(false).unwrap(), "sDNAC");
    assert_eq!(p("mR", "G", "sP").label(false).unwrap(), "sOMeRNAG");
    // No DNAU in the table: deoxyuridine is made from dR, U and P, both
    // forms (the first residue too, so the strand is spelled alike).
    assert_eq!(p("dR", "U", "P").label(true).unwrap(), "dR(U)");
    assert_eq!(p("dR", "U", "P").label(false).unwrap(), "P-dR(U)");
    assert_eq!(p("MOE", "5meC", "P").label(false).unwrap(), "P-MOE(5meC)");
    assert_eq!(p("R", "5meC", "sP").label(false).unwrap(), "sP-R(5meC)");
    // Parts the library lacks are refused with a message naming them.
    let e = p("XNA", "A", "P").label(true).unwrap_err();
    assert!(e.contains("no sugar XNA"), "{e}");
    assert!(p("R", "Q", "P").label(true).unwrap_err().contains("no base Q"));
    assert!(p("R", "A", "XP").label(false).unwrap_err().contains("no phosphate XP"));
    // A base or phosphate is not a sugar.
    assert!(p("A", "A", "P").label(true).is_err());
    assert!(p("R", "A", "R").label(false).is_err());
    // A DNA default may be any library base now (ChemDraw offers every
    // part of the library).
    let mut d = Defaults::default();
    assert_eq!(d.set(Kind::Dna, mono("U")).unwrap(), "Default base: U");
    assert_eq!(d.set(Kind::Rna, mono("5meC")).unwrap(), "Default base: 5meC");
}

/// The generated structure is the nickname table's where both exist.
#[test]
fn generated_structures_match_the_table() {
    install();
    for (generated, table) in [("P-dR(A)", "DNAA"), ("dR(G)", "dG"), ("sP-R(U)", "sRNAU"), ("sP-mR(C)", "sOMeRNAC"), ("R(T)", "rT")] {
        let g = crate::nucleotide_parts::nickname(generated).unwrap_or_else(|| panic!("{generated}"));
        let t = crate::nicknames::builtin(table).unwrap();
        let (g, t) = (crate::nicknames::parse(g).unwrap(), crate::nicknames::parse(t).unwrap());
        assert_eq!(g.summary().0, t.summary().0, "{generated} vs {table}");
        // Both points sit where the table's do: the first `*` on the
        // phosphorus (5'-phosphate) or the 5'-oxygen, the second on the
        // 3'-oxygen.
        for (k, d) in [(0, &g), (1, &t)] {
            let stars: Vec<usize> = (0..d.atoms.len()).filter(|&i| d.atoms[i].e == "*").collect();
            assert_eq!(stars.len(), 2, "{k}");
            let nb = |s: usize| d.bonds.iter().find(|b| b.0 == s || b.1 == s).map(|b| d.atoms[b.0 + b.1 - s].e.clone()).unwrap();
            let want_first = if table.contains("NA") { "P" } else { "O" };
            assert_eq!(nb(stars[0]), want_first, "{generated}/{table} {k}");
            assert_eq!(nb(stars[1]), "O", "{generated}/{table} {k}");
        }
    }
    // LNA: the bicyclic sugar keeps both rings.
    let l = crate::nicknames::parse(crate::nucleotide_parts::nickname("sP-LR(A)").unwrap()).unwrap();
    // Rings: furanose, methylene bridge, and adenine's two.
    assert_eq!(l.bonds.len() + 1 - l.atoms.len(), 4);
}

// ---------------------------------------------------------------- paste

fn pasted(text: &str) -> (Doc, bool) {
    crate::residue_lib::paste(text, &Doc::default()).unwrap_or_else(|e| panic!("{text}: {e}"))
}

/// The acceptance criterion: a gapmer pastes as four residues with the
/// formula of the atom-by-atom paste.
#[test]
fn gapmer_pastes_as_a_contracted_strand() {
    install();
    let h = "RNA1{[MOE](A)[sP].[dR](C)[sP].[dR](G)[sP].[MOE](T)}$$$$V2.0";
    let (d, residues) = pasted(h);
    assert!(residues, "contracted");
    assert_eq!(labels(&d), ["MOE(A)", "sDNAC", "sDNAG", "sP-MOE(T)"]);
    let atoms = crate::helm_build::to_doc(&crate::helm::Helm::parse(h).unwrap(), crate::monomers::global()).unwrap();
    assert_eq!(d.analyze().formula(), atoms.analyze().formula());
    assert_eq!(formula(&d), atoms.analyze().formula());
    // Copy As HELM gives the pasted text back.
    assert_eq!(helm_of(&d), h);
    // Through the editor: the status names the residues.
    let mut e = Editor::default();
    e.paste_text(Cmd::PasteHelm, h).unwrap();
    assert!(e.status.contains("Pasted 4 residues"), "{}", e.status);
    assert_eq!(biopoly::chains(&e.doc).len(), 1);
}

#[test]
fn modified_strands_paste_contracted() {
    install();
    for h in [
        "RNA1{[LR](A)[sP].[LR](C)[sP].[LR](G)}$$$$V2.0",
        "RNA1{[MOE]([5meC])P.[MOE](A)[sP].[dR]([5meC])[sP].[dR](T)}$$$$V2.0",
        "RNA1{[LR]([5meC])[sP].R(U)P.[mR](G)}$$$$V2.0",
        "RNA1{[dR](U)P.[dR](A)}$$$$V2.0",
        // Two strands and a LNA ring.
        "RNA1{[LR](A)P.[LR](C)}|RNA2{[MOE](G)[sP].[MOE](U)}$$$$V2.0",
    ] {
        let (d, residues) = pasted(h);
        assert!(residues, "{h}");
        let atoms = crate::helm_build::structure(h, crate::monomers::global()).unwrap();
        assert_eq!(formula(&d), atoms.analyze().formula(), "{h}");
        assert_eq!(helm_of(&d), h, "{h}");
    }
    // A strand of the plain parts still uses the table's labels.
    let (d, _) = pasted("RNA1{R(A)P.R(C)[sP].[mR](G)P.R(U)}$$$$V2.0");
    assert_eq!(labels(&d), ["rA", "RNAC", "sOMeRNAG", "RNAU"]);
    // A strand ending in a phosphate still pastes as atoms.
    let (_, residues) = pasted("RNA1{[LR](A)[sP]}$$$$V2.0");
    assert!(!residues);
}

/// Strands of generated residues survive CDXML, CDX and .bond, and the
/// usual strand edits keep the molecule.
#[test]
fn generated_strands_survive_files_and_edits() {
    install();
    let d = defaults(Kind::Rna, &["MOE", "sP", "5meC"]);
    // Typed letters take their own base; the default base is what a click
    // places.
    let mut e = typed(1, d, "ACG");
    assert_eq!(helm(&e), "RNA1{[MOE](A)[sP].[MOE](C)[sP].[MOE](G)}$$$$V2.0");
    assert_eq!(e.bio.label_for(false).as_deref(), Some("sP-MOE(5meC)"));
    let c = biopoly::chains(&e.doc)[0].clone();
    biopoly::replace(&mut e.doc, c.residues[1], "sP-MOE(5meC)").unwrap();
    let want = helm(&e);
    assert_eq!(want, "RNA1{[MOE](A)[sP].[MOE]([5meC])[sP].[MOE](G)}$$$$V2.0");
    for (what, back) in [
        ("cdxml", Doc::parse(&e.doc.cdxml(), "cdxml").unwrap()),
        ("cdx", Doc::from_cdx(&e.doc.to_cdx().unwrap()).unwrap()),
        ("bond", Doc::parse(&serde_json::to_string(&e.doc).unwrap(), "bond").unwrap()),
    ] {
        assert_eq!(labels(&back), labels(&e.doc), "{what}");
        assert_eq!(helm_of(&back), want, "{what}");
        assert_eq!(back.analyze().formula(), e.doc.analyze().formula(), "{what}");
    }
    // Prepending a nucleoside: the old first residue takes its
    // 5'-phosphate form, the strand stays one molecule.
    let mut d = e.doc.clone();
    let c = biopoly::chains(&d)[0].clone();
    biopoly::insert(&mut d, &c, 0, "LR(U)").unwrap();
    assert_eq!(labels(&d), ["LR(U)", "P-MOE(A)", "sP-MOE(5meC)", "sP-MOE(G)"]);
    let h = helm_of(&d);
    assert_eq!(h, "RNA1{[LR](U)P.[MOE](A)[sP].[MOE]([5meC])[sP].[MOE](G)}$$$$V2.0");
    assert_eq!(formula(&d), formula_of_helm(&h));
    // Deleting the first residue: the new first one becomes a nucleoside.
    let c = biopoly::chains(&d)[0].clone();
    biopoly::delete(&mut d, c.residues[0]).unwrap();
    assert_eq!(labels(&d)[0], "MOE(A)");
    assert_eq!(formula(&d), formula_of_helm(&helm_of(&d)));
    // Replacing a residue in the middle.
    let c = biopoly::chains(&d)[0].clone();
    biopoly::replace(&mut d, c.residues[1], "sP-LR(C)").unwrap();
    let h = helm_of(&d);
    assert_eq!(h, "RNA1{[MOE](A)[sP].[LR](C)[sP].[MOE](G)}$$$$V2.0");
    assert_eq!(formula(&d), formula_of_helm(&h));
    // Expand Residues gives the atoms of the same molecule.
    let mut x = d.clone();
    let c = biopoly::chains(&x)[0].clone();
    biopoly::expand(&mut x, &c).unwrap();
    assert!(x.atoms.iter().all(|a| crate::model::element(&a.e).is_some()));
    assert_eq!(x.analyze().formula(), formula_of_helm(&h));
}

/// Residue hotkeys, colours and the DNA/RNA kind of generated labels.
#[test]
fn generated_labels_are_nucleotide_residues() {
    install();
    use crate::residue_keys::{kind_of, relabel, Polymer};
    assert_eq!(kind_of("sP-LR(A)"), Some(Polymer::Rna));
    assert_eq!(kind_of("dR(U)"), Some(Polymer::Dna));
    assert_eq!(biopoly::residue_kind("P-MOE(5meC)"), Some(PolymerType::Rna));
    assert_eq!(relabel("sP-LR(A)", Polymer::Rna, 'G').as_deref(), Some("sP-LR(G)"));
    assert_eq!(relabel("sP-LR(A)", Polymer::Dna, 'G'), None);
    assert_eq!(crate::nucleotide_parts::base_letter("P-MOE(5meC)"), Some('C'));
    assert_eq!(biopoly::type_color("P-MOE(5meC)"), biopoly::type_color("RNAC"));
    assert_eq!(biopoly::type_color("LR(G)"), biopoly::type_color("rG"));
    // Text of that shape that is no library nucleotide is no residue
    // ("Lys(Boc)" is a protected lysine, not a sugar with a base).
    for t in ["Lys(Boc)", "LR(Q)", "XNA(A)", "P-R(A", "(A)", "sP-(A)", "LR()"] {
        assert!(!crate::nucleotide_parts::is_generated(t), "{t}");
        assert_ne!(biopoly::residue_kind(t), Some(PolymerType::Rna), "{t}");
    }
    // Without the parts in the library the label is not drawn as one.
    crate::monomers::install(Library::built_in());
    assert!(!crate::nucleotide_parts::is_generated("sP-LR(A)"));
    assert!(crate::nucleotide_parts::is_generated("P-dR(U)"));
}

// --------------------------------------------------------------- ranges

/// Repeat ranges are refused with a message that says what to write.
#[test]
fn repeat_ranges_are_refused_with_a_message() {
    for h in ["PEPTIDE1{(A.G)'2-4'}$$$$V2.0", "PEPTIDE1{A'2-4'.G}$$$$V2.0", "RNA1{R(A)P.(R(C)P)'1-3'.R(G)}$$$$V2.0"] {
        let e = crate::residue_lib::paste(h, &Doc::default()).unwrap_err();
        assert!(e.contains("is a range") && e.contains("write one count"), "{h}: {e}");
        let mut ed = Editor::default();
        assert!(ed.paste_text(Cmd::PasteHelm, h).is_err());
        assert!(ed.doc.atoms.is_empty());
    }
    let e = crate::residue_lib::paste("PEPTIDE1{(A.G)'2-4'}$$$$V2.0", &Doc::default()).unwrap_err();
    assert!(e.contains("'2-4' is a range (2 to 4 copies)") && e.contains("'2'"), "{e}");
    // One count still draws.
    let (d, residues) = pasted("PEPTIDE1{(A.G)'2'}$$$$V2.0");
    assert!(residues);
    assert_eq!(biopoly::chains(&d)[0].len(), 4);
}

// ------------------------------------------------------ installed libraries

/// With the installed ChemDraw libraries (read at run time, skipped when
/// ChemDraw is not installed): every library sugar with A and every
/// library phosphate makes a residue, and a gapmer of installed parts
/// pastes contracted with the atom-by-atom formula.
#[test]
fn installed_parts_make_residues() {
    let dirs = crate::monomers::chemdraw_dirs();
    if dirs.is_empty() {
        return;
    }
    let mut lib = Library::built_in();
    for d in &dirs {
        lib.load_dir(d);
    }
    let lib = crate::monomers::install(lib);
    use crate::monomer_window::{part_of, Part};
    let of = |p: Part| -> Vec<&Monomer> { lib.monomers.iter().filter(|m| part_of(m) == Some(p)).collect() };
    let (sugars, phosphates, bases) = (of(Part::Sugar), of(Part::Phosphate), of(Part::Base));
    let made = |s: &str, b: &str, p: &str| Parts::new(s, b, p).valid();
    let s_ok = sugars.iter().filter(|s| made(&s.symbol, "A", "P")).count();
    let p_ok = phosphates.iter().filter(|p| made("R", "A", &p.symbol)).count();
    let b_ok = bases.iter().filter(|b| made("R", &b.symbol, "P")).count();
    eprintln!("installed: sugars {s_ok}/{}, phosphates {p_ok}/{}, bases {b_ok}/{}", sugars.len(), phosphates.len(), bases.len());
    for p in phosphates.iter().filter(|p| !made("R", "A", &p.symbol)) {
        eprintln!("not a residue phosphate: {} {:?} {}", p.symbol, p.caps, p.smiles);
    }
    for p in sugars.iter().filter(|p| !made(&p.symbol, "A", "P")) {
        eprintln!("not a residue sugar: {} {:?} {}", p.symbol, p.caps, p.smiles);
    }
    // The parts refused are those whose strand-end caps differ from a drawn
    // end's (3'-methylene sugars capped OH, 5'-only dyes, fluoromethylene
    // links): 9 sugars and 9 phosphate-place links with ChemDraw 23.
    assert!(s_ok * 10 >= sugars.len() * 9 && p_ok * 10 >= phosphates.len() * 8 && b_ok == bases.len(), "{s_ok} {p_ok} {b_ok}");
    let has = |s: &str| lib.find(PolymerType::Rna, s).is_some();
    if has("LR") && has("MOE") && has("5meC") {
        for h in ["RNA1{[MOE](A)[sP].[dR](C)[sP].[dR](G)[sP].[MOE](T)}$$$$V2.0", "RNA1{[LR](A)[sP].[LR]([5meC])[sP].[LR](G)}$$$$V2.0"] {
            let (d, residues) = pasted(h);
            assert!(residues, "{h}");
            assert_eq!(labels(&d).len(), h.matches('(').count(), "{h}");
            let atoms = crate::helm_build::structure(h, lib).unwrap();
            assert_eq!(formula(&d), atoms.analyze().formula(), "{h}");
            assert_eq!(helm_of(&d), h, "{h}");
            eprintln!("installed gapmer pasted contracted: {h}");
        }
        // The typed acceptance case with the installed monomers.
        let e = typed(1, defaults(Kind::Rna, &["LR", "sP"]), "ACG");
        let h = helm(&e);
        assert_eq!(h, "RNA1{[LR](A)[sP].[LR](C)[sP].[LR](G)}$$$$V2.0");
        assert_eq!(formula(&e.doc), formula_of_helm(&h));
    }
}

// ------------------------------------------------------- files for the lead

/// Files for the lead's ChemDraw check (`BONDPAPER_CHECK_DIR`, else the
/// temporary folder): typed and pasted strands of generated residues, as
/// CDXML and CDX, with their formulas and HELM in `r15_3_check.txt`. Uses
/// the hand-written LR, MOE and 5meC, so ChemDraw's own library monomers of
/// those names should give the same formulas.
#[test]
#[ignore]
fn write_r15_3_check_files() {
    install();
    let out = std::env::var("BONDPAPER_CHECK_DIR").map(std::path::PathBuf::from).unwrap_or_else(|_| std::env::temp_dir());
    std::fs::create_dir_all(&out).unwrap();
    let mut files: Vec<(&str, Doc, &str)> = vec![
        ("r15_lna_ps_typed", typed(1, defaults(Kind::Rna, &["LR", "sP"]), "ACG").doc, "ACG typed with sugar LR and phosphate sP: LR(A), sP-LR(C), sP-LR(G)"),
    ];
    for (name, h, what) in [
        ("r15_gapmer_moe", "RNA1{[MOE](A)[sP].[dR](C)[sP].[dR](G)[sP].[MOE](T)}$$$$V2.0", "MOE gapmer pasted contracted: MOE(A), sDNAC, sDNAG, sP-MOE(T)"),
        ("r15_lna_5mec", "RNA1{[LR](A)[sP].[LR]([5meC])[sP].[LR](G)}$$$$V2.0", "LNA strand with 5-methylcytosine"),
        ("r15_deoxyuridine", "RNA1{[dR](U)P.[dR](A)}$$$$V2.0", "dU has no DNAU twin in the table: dR(U), then the table's DNAA"),
    ] {
        files.push((name, pasted(h).0, what));
    }
    let mut txt = String::from("file\tformula\tCopy As HELM\tlabels\twhat to look at\n");
    for (name, d, what) in &files {
        std::fs::write(out.join(format!("{name}.cdxml")), crate::savefmt::encode(d, "cdxml", true, "").unwrap()).unwrap();
        std::fs::write(out.join(format!("{name}.cdx")), crate::savefmt::encode(d, "cdx", true, "").unwrap()).unwrap();
        let h = crate::biopolymer::helm_text(d).unwrap_or_else(|e| format!("({e})"));
        txt += &format!("{name}\t{}\t{h}\t{}\t{what}\n", formula(d), labels(d).join(" "));
    }
    std::fs::write(out.join("r15_3_check.txt"), &txt).unwrap();
    println!("{txt}");
}
