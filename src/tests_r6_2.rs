//! R6-2: nickname library parity, aliases, grouped chooser and
//! Import ChemDraw Nicknames.
use crate::editor::Editor;
use crate::model::{Doc, L};
use crate::nickname_import::{core_formula, import_dir, read_nickname, smiles_formula};
use crate::nicknames::{self, Group};
use eframe::egui::Vec2 as V;
use std::path::PathBuf;

fn chemdraw_nicknames() -> Option<PathBuf> {
    let d = PathBuf::from(std::env::var_os("ProgramData")?)
        .join("RevvitySignalsSoftware/ChemDrawApplications/ChemDraw/ChemDraw Items/Nicknames");
    d.is_dir().then_some(d)
}

/// A labeled atom on a methyl: CH3–label.
fn on_methyl(label: &str) -> Doc {
    let mut d = Doc::default();
    let a = d.add(V::ZERO, "C");
    let b = d.add(V::new(L, 0.), "C");
    d.link(a, b, 1);
    d.set_label(b, label);
    d
}

fn formula(d: &Doc) -> String {
    d.analyze().formula()
}

fn temp(name: &str) -> PathBuf {
    let d = std::env::temp_dir().join(format!("bondpaper-r62-{name}-{}", std::process::id()));
    let _ = std::fs::remove_dir_all(&d);
    std::fs::create_dir_all(&d).unwrap();
    d
}

#[test]
fn builtins_are_unique_and_parse() {
    let mut seen = std::collections::HashSet::new();
    for (name, smiles) in nicknames::BUILTIN.iter() {
        assert!(seen.insert(*name), "duplicate {name}");
        let (_, stars) = smiles_formula(smiles).unwrap_or_else(|| panic!("{name}: {smiles}"));
        // Zero only for a whole molecule (S8, R7-4).
        assert!((1..=2).contains(&stars) || stars == 0 && crate::nickname_whole::whole(name).is_some(), "{name}");
    }
    assert!(nicknames::BUILTIN.len() >= 450, "{}", nicknames::BUILTIN.len());
}

#[test]
fn typed_protecting_groups_contract_with_the_right_formula() {
    // CH3–X with X typed on the atom.
    for (label, expected) in [
        ("Troc", "C4H5Cl3O2"),
        ("Trt", "C20H18"),
        ("Ns", "C7H7NO4S"),
        ("Teoc", "C7H16O2Si"),
        ("MEM", "C5H12O2"),
        ("TBDPS", "C17H22Si"),
        ("Pbf", "C14H20O3S"),
        ("DMTr", "C22H22O2"),
    ] {
        let d = on_methyl(label);
        assert_eq!(d.atoms[1].e, label);
        assert_eq!(crate::labels::parse(label).kind, crate::labels::LabelKind::Nickname, "{label}");
        assert_eq!(formula(&d), expected, "{label}");
    }
    // A divalent PEG3 between two methyls, a nucleoside capped as a free diol.
    let mut d = Doc::default();
    let a = d.add(V::ZERO, "C");
    let b = d.add(V::new(L, 0.), "C");
    let c = d.add(V::new(2. * L, 0.), "C");
    d.link(a, b, 1);
    d.link(b, c, 1);
    d.set_label(b, "PEG3");
    assert_eq!(formula(&d), "C8H18O3");
    // dA alone on a methyl: 5'-O-methyl-2'-deoxyadenosine.
    assert_eq!(formula(&on_methyl("dA")), "C11H15N5O3");
    // A one-bond residue keeps its C-terminal OH; a one-bond chain gets H.
    assert_eq!(formula(&on_methyl("Gly")), "C3H7NO2");
    assert_eq!(formula(&on_methyl("C2H4")), "C3H8");
}

#[test]
fn aliases_name_one_group() {
    for set in [
        &["tBu", "t-Bu", "t-Butyl", "t-C4H9"][..],
        &["TBS", "TBDMS"],
        &["Bn", "Benzyl", "Bzl"],
        &["Ts", "Tos"],
        &["Trt", "Trit", "Tr"],
    ] {
        let first = nicknames::builtin(set[0]).unwrap();
        for n in set {
            assert_eq!(nicknames::builtin(n), Some(first), "{n}");
            assert!(nicknames::aliases(set[0]).contains(n), "{n}");
        }
    }
    assert!(nicknames::aliases("Nope").is_empty());
}

#[test]
fn chooser_groups_the_list() {
    let groups = nicknames::grouped();
    let titles: Vec<Group> = groups.iter().map(|g| g.0).collect();
    for g in [Group::Alkyl, Group::Protecting, Group::AminoAcid, Group::Nucleotide] {
        assert!(titles.contains(&g), "{g:?}");
    }
    let find = |g: Group| &groups.iter().find(|x| x.0 == g).unwrap().1;
    assert!(find(Group::Alkyl).iter().any(|n| n == "tBu"));
    assert!(find(Group::Protecting).iter().any(|n| n == "Troc"));
    assert!(find(Group::AminoAcid).iter().any(|n| n == "Ala"));
    assert!(find(Group::Nucleotide).iter().any(|n| n == "dA"));
    // Every name appears exactly once (other tests may add user names).
    let order = crate::labels::chooser_order(None);
    let unique: std::collections::HashSet<&String> = order.iter().collect();
    assert_eq!(unique.len(), order.len());
    assert!(order.len() >= nicknames::BUILTIN.len());
    let only = crate::labels::chooser_order(Some(Group::AminoAcid));
    assert!(only.iter().all(|n| nicknames::group(n) == Group::AminoAcid));
    assert!(only.iter().any(|n| n == "Gly"));
}

#[test]
fn formula_labels_still_lex_around_divalent_names() {
    // C2H4 is a divalent nickname, but "C2H4Cl" is still a formula label.
    let p = crate::labels::parse("C2H4Cl");
    assert_eq!(p.kind, crate::labels::LabelKind::Formula);
    assert_eq!(formula(&on_methyl("CH2CO2Me")), "C4H8O2");
    assert_eq!(formula(&on_methyl("OAc")), "C3H6O2");
}

/// Hand-written nickname documents in the shape ChemDraw stores them: one
/// fragment, attachment points as ExternalConnectionPoint nodes, the order
/// in ConnectionOrder (deliberately the reverse of document order here).
const FIXTURE_RESIDUE: &str = r#"<?xml version="1.0" encoding="UTF-8" ?>
<CDXML BondLength="30"><page id="1"><fragment id="2" ConnectionOrder="9 8">
<n id="3" p="100 100"/>
<n id="4" p="126 115"/>
<n id="5" p="74 115" Element="7" NumHydrogens="1"><t p="70 119"><s>NH</s></t></n>
<n id="6" p="126 145" Element="8" NumHydrogens="0"><t p="122 149"><s>O</s></t></n>
<n id="7" p="100 70" Element="16" NumHydrogens="1"><t p="96 74"><s>SH</s></t></n>
<n id="8" p="152 100" NodeType="ExternalConnectionPoint"/>
<n id="9" p="48 100" NodeType="ExternalConnectionPoint"/>
<b id="10" B="3" E="4"/><b id="11" B="3" E="5"/><b id="12" B="4" E="6" Order="2"/>
<b id="13" B="3" E="7"/><b id="14" B="4" E="8"/><b id="15" B="5" E="9"/>
</fragment></page></CDXML>"#;

const FIXTURE_GROUP: &str = r#"<?xml version="1.0" encoding="UTF-8" ?>
<CDXML BondLength="30"><page id="1"><fragment id="2">
<n id="3" p="100 100"/>
<n id="4" p="126 115" Element="8" NumHydrogens="0"/>
<n id="5" p="152 100"/>
<n id="6" p="178 115" Element="17"/>
<n id="7" p="74 115" NodeType="ExternalConnectionPoint"/>
<b B="3" E="4"/><b B="4" E="5"/><b B="5" E="6"/><b B="3" E="7"/>
</fragment></page></CDXML>"#;

#[test]
fn reads_a_nickname_document_in_connection_order() {
    let smiles = read_nickname(FIXTURE_RESIDUE).unwrap();
    assert!(smiles.starts_with('*'), "{smiles}");
    assert_eq!(smiles_formula(&smiles), Some(("C2H3NOS".into(), 2)));
    // The first attachment is the N terminus: a one-bond use caps the
    // C terminus with OH (cysteine on a methyl = N-methylcysteine).
    let d = Doc::from_smiles(&smiles).unwrap();
    let first = d.bonds.iter().find(|b| b.0 == 0 || b.1 == 0).unwrap();
    assert_eq!(d.atoms[first.0 + first.1].e, "N");
    let one = read_nickname(FIXTURE_GROUP).unwrap();
    assert_eq!(smiles_formula(&one), Some(("C2H4ClO".into(), 1)));
    // A document without attachment point is a whole molecule (R7-4:
    // ChemDraw's S8); a document without structure is refused.
    assert_eq!(read_nickname("<CDXML><page><fragment><n id=\"1\" p=\"0 0\"/></fragment></page></CDXML>").as_deref(), Ok("C"));
    assert!(read_nickname("<CDXML><page></page></CDXML>").is_err());
}

#[test]
fn import_folder_into_the_user_store() {
    let dir = temp("import");
    std::fs::write(dir.join("Xcys.cdxml"), FIXTURE_RESIDUE).unwrap();
    std::fs::write(dir.join("Cme.cdxml"), FIXTURE_GROUP).unwrap();
    // Same structure as the built-in: counted, not stored again.
    let me = FIXTURE_GROUP.replace(
        r#"<n id="4" p="126 115" Element="8" NumHydrogens="0"/>
<n id="5" p="152 100"/>
<n id="6" p="178 115" Element="17"/>"#,
        "",
    )
    .replace(r#"<b B="3" E="4"/><b B="4" E="5"/><b B="5" E="6"/>"#, "");
    std::fs::write(dir.join("Me.cdxml"), me).unwrap();
    std::fs::write(dir.join("Broken.cdxml"), "<CDXML><page>").unwrap();
    std::fs::write(dir.join("notes.txt"), "not a nickname").unwrap();
    let store = dir.join("store/nicknames.json");
    let r = import_dir(&dir, &store).unwrap();
    assert_eq!(r.imported, vec!["Cme".to_string(), "Xcys".to_string()]);
    assert_eq!(r.same, 1);
    assert_eq!(r.skipped.len(), 1);
    assert_eq!(r.skipped[0].0, "Broken");
    assert!(r.status(&dir).contains("Imported 2 nicknames"), "{}", r.status(&dir));
    let saved = nicknames::load(&store).unwrap();
    assert!(saved.nicknames.contains_key("Xcys") && saved.nicknames.contains_key("Cme"));
    assert!(!saved.nicknames.contains_key("Me"));
    // Imported names work as labels and appear under My nicknames.
    assert_eq!(formula(&on_methyl("Cme")), "C3H7ClO");
    assert_eq!(nicknames::group("Cme"), Group::User);
    // The editor entry point reports through the status bar, and accepts
    // a ChemDraw Items folder with a Nicknames subfolder.
    let items = temp("items");
    std::fs::create_dir_all(items.join("Nicknames")).unwrap();
    std::fs::write(items.join("Nicknames/Cme2.cdxml"), FIXTURE_GROUP).unwrap();
    let mut ed = Editor::default();
    ed.import_chemdraw_nicknames(&items, &items.join("nicknames.json"));
    assert!(ed.status.contains("Imported 1 nicknames"), "{}", ed.status);
    assert!(ed.error.is_none());
    ed.import_chemdraw_nicknames(&dir.join("missing"), &items.join("nicknames.json"));
    assert!(ed.error.is_some());
    let _ = std::fs::remove_dir_all(dir);
    let _ = std::fs::remove_dir_all(items);
}

#[test]
fn user_definitions_win_over_builtins() {
    let dir = temp("override");
    let store = dir.join("nicknames.json");
    nicknames::define(&store, "Qzz", "*C(=O)CCl").unwrap();
    assert_eq!(nicknames::nickname("Qzz"), Some("*C(=O)CCl"));
    assert_eq!(nicknames::group("Qzz"), Group::User);
    let _ = std::fs::remove_dir_all(dir);
}

/// Gated on the installed ChemDraw: every built-in whose name has a
/// nickname file gives the same formula and attachment count as the
/// structure in that file.
#[test]
fn builtins_match_installed_chemdraw_nicknames() {
    let Some(dir) = chemdraw_nicknames() else {
        return;
    };
    let files = crate::nickname_import::nickname_files(&dir);
    let mut matched = 0;
    let mut unread = vec![];
    let mut missing = vec![];
    let mut wrong = vec![];
    for path in &files {
        let name = path.file_stem().unwrap().to_string_lossy().to_string();
        let Some(smiles) = nicknames::builtin(&name) else {
            missing.push(name);
            continue;
        };
        let text = crate::migrate::cdxml_text(&std::fs::read(path).unwrap()).unwrap();
        let mut doc = match Doc::parse(&text, "cdxml") {
            Ok(d) => d,
            Err(e) => {
                unread.push(format!("{name}: {e}"));
                continue;
            }
        };
        // Phosphates drawn as anions (CoA, PPi) compare as the neutral acid.
        for i in 0..doc.atoms.len() {
            let on_p = doc.bonds.iter().any(|b| (b.0 == i || b.1 == i) && doc.atoms[b.0 + b.1 - i].e == "P");
            let atom = &mut doc.atoms[i];
            if atom.e == "O" && atom.q < 0 && on_p {
                atom.q = 0;
                atom.fixed_h = None
            }
        }
        let theirs = core_formula(&doc);
        let mine = smiles_formula(smiles).unwrap();
        if theirs == mine {
            matched += 1
        } else {
            wrong.push(format!("{name} (file {} {}, built-in {} {})", theirs.0, theirs.1, mine.0, mine.1))
        }
    }
    eprintln!(
        "ChemDraw nicknames: {} files, {matched} built-ins match, {} not built in, {} unread",
        files.len(),
        missing.len(),
        unread.len()
    );
    eprintln!("not built in: {}", missing.join(" "));
    eprintln!("unread: {unread:?}");
    assert!(wrong.is_empty(), "formula differs from the installed file:\n{}", wrong.join("\n"));
    // R7-4: at least 500 of the 519 installed names are built in.
    assert!(matched >= 500, "{matched}");
}

/// Gated: the importer reads the installed files.
#[test]
fn import_installed_chemdraw_nicknames() {
    let Some(dir) = chemdraw_nicknames() else {
        return;
    };
    // Scan only: storing would change the live table other tests use.
    let (r, define) = crate::nickname_import::scan_dir(&dir).unwrap();
    assert_eq!(define.len(), r.imported.len());
    let files = crate::nickname_import::nickname_files(&dir).len();
    eprintln!(
        "import: {} files, {} imported, {} already built in, {} skipped {:?}",
        files,
        r.imported.len(),
        r.same,
        r.skipped.len(),
        r.skipped.iter().map(|x| format!("{}: {}", x.0, x.1)).collect::<Vec<_>>()
    );
    assert_eq!(r.imported.len() + r.same + r.skipped.len(), files);
    // R7-4: every file is read, the generic residues and S8 included.
    assert!(r.skipped.is_empty(), "{:?}", r.skipped);
    assert_eq!(r.imported.len() + r.same, files);
}

#[test]
fn chemdraw_items_menu_offers_the_nickname_import() {
    use crate::commands::Menu;
    use crate::menus::{flat_acts, menu_layout, submenu, Act};
    use crate::migrate::MAct;
    let file = menu_layout(&Editor::default(), Menu::File);
    let acts = flat_acts(submenu(&file, "ChemDraw Items").unwrap());
    assert!(acts
        .iter()
        .any(|a| a.0 == "Import ChemDraw Nicknames…" && a.1 == Act::Migrate(MAct::ImportNicknames) && a.2));
}
