//! R4-5 acceptance tests: Expand Generic Structure (+SDF), link nodes,
//! Atom Properties extras and indicators, generic labels, query palette.
use crate::{
    brackets,
    editor::{Editor, Tool},
    enumerate::{self, Expander, SdfJob},
    figures::{Figure, FigureKind, Pen},
    menus::{context_layout, submenu, Act, Item},
    model::*,
    query_ext::{self, Abundance, QAct, Translation},
};
use eframe::egui::{vec2, Context, Vec2 as V};

/// A single-atom member of the alt-group box starting at `top`.
fn member(d: &mut Doc, at: V, e: &str) -> usize {
    d.add(at, e)
}
/// Box for group number `n` at `p`, holding single atoms `elements`.
fn alt_box(d: &mut Doc, p: V, elements: &[&str]) -> usize {
    let h = 40. * elements.len() as f32 + 20.;
    let k = brackets::place_alt_group(d, p, p + vec2(80., h), false);
    for (j, e) in elements.iter().enumerate() {
        member(d, p + vec2(40., 30. + 40. * j as f32), e);
    }
    k
}

/// Benzene with a variable attachment over atoms 0 and 1, bonded to R1;
/// R1 = {Me, Cl}.
fn variable_core() -> Doc {
    let mut d = Doc::default();
    d.ring(V::ZERO, 6, true);
    let node = crate::attach::add(&mut d, &[0, 1], crate::attach::AttachKind::Variable).unwrap();
    let r = d.add(d.atoms[node].p + vec2(0., -120.), "R1");
    d.link(node, r, 1);
    alt_box(&mut d, vec2(300., -100.), &["Me", "Cl"]);
    d
}

#[test]
fn variable_attachment_times_alt_group_gives_four() {
    let d = variable_core();
    let mut ex = Expander::new(&d);
    assert!(ex.estimate() >= 4);
    let out: Vec<Doc> = ex.by_ref().collect();
    assert_eq!(out.len(), 4, "notes {:?}", ex.notes);
    assert!((ex.progress() - 1.).abs() < 1e-9);
    let mut seen = std::collections::HashSet::new();
    for s in &out {
        assert!(s.attachments.is_empty());
        assert!(s.atoms.iter().all(|a| a.e != "*" && brackets::r_number(&a.e).is_none()));
        assert!(s.figures.is_empty(), "alt group boxes are not copied");
        assert_eq!(s.atoms.len(), 7);
        let sub = s.atoms.iter().position(|a| a.e == "Me" || a.e == "Cl").unwrap();
        let ring = s.bonds.iter().find(|b| b.0 == sub || b.1 == sub).map(|b| b.0 + b.1 - sub).unwrap();
        assert!(ring < 2, "substituent on one of the attachment atoms");
        assert!((s.atoms[sub].p - s.atoms[ring].p).length() > 20., "substituent moved next to its ring atom");
        seen.insert((s.atoms[sub].e.clone(), ring));
    }
    assert_eq!(seen.len(), 4, "every combination once");
}

#[test]
fn expand_command_opens_a_new_document() {
    let mut e = Editor { doc: variable_core(), ..Default::default() };
    assert!(e.enabled(crate::commands::Cmd::ExpandGeneric));
    e.exec(crate::commands::Cmd::ExpandGeneric, &Context::default());
    let out = e.query_search.expand_spawn.take().expect("new document");
    assert_eq!(out.groups().len(), 4);
    assert!(e.status.contains("4 structures"), "{}", e.status);
    // The 500 limit: a 1000-structure generic stops at 500.
    let (docs, more, _) = enumerate::expand(&thousand(), enumerate::DOC_LIMIT);
    assert_eq!(docs.len(), 500);
    assert!(more);
}

/// C bonded to R1, R2, R3; each group has 10 single-atom members.
fn thousand() -> Doc {
    let mut d = Doc::default();
    let c = d.add(V::ZERO, "C");
    for (k, r) in ["R1", "R2", "R3"].iter().enumerate() {
        let a = d.add(V::angled(k as f32 * 2.1) * 48., r);
        d.link(c, a, 1);
    }
    let el = ["F", "Cl", "Br", "I", "C", "N", "O", "S", "P", "Si"];
    for k in 0..3 {
        alt_box(&mut d, vec2(300. + 200. * k as f32, -100.), &el);
    }
    d
}

#[test]
fn sdf_export_of_1000_can_be_cancelled_leaving_whole_records() {
    let d = thousand();
    assert_eq!(Expander::new(&d).count(), 1000);
    assert_eq!(Expander::new(&d).estimate(), 1000);
    let path = std::env::temp_dir().join(format!("bondpaper-r45-{}.sdf", std::process::id()));
    let mut job = SdfJob::start(&d, path.clone()).unwrap();
    assert!(job.step(300).unwrap(), "more to come");
    assert!(job.expander.progress() > 0.2 && job.expander.progress() < 0.5);
    // Cancel through the editor keeps the partial file.
    let mut e = Editor::default();
    e.query_search.expand.job = Some(job);
    e.cancel_sdf();
    assert!(e.query_search.expand.job.is_none());
    let text = std::fs::read_to_string(&path).unwrap();
    let _ = std::fs::remove_file(&path);
    let records: Vec<&str> = text.split("$$$$\n").filter(|r| !r.trim().is_empty()).collect();
    assert_eq!(records.len(), 300);
    assert!(text.ends_with("$$$$\n"));
    for r in &records {
        let m = Doc::parse(r, "mol").expect("every record is a valid molfile");
        assert_eq!(m.atoms.len(), 4);
    }
    // A full run writes all 1000.
    let path2 = path.with_extension("all.sdf");
    let mut job = SdfJob::start(&d, path2.clone()).unwrap();
    while job.step(97).unwrap() {}
    let text = std::fs::read_to_string(&path2).unwrap();
    let _ = std::fs::remove_file(&path2);
    assert_eq!(text.matches("$$$$").count(), 1000);
}

#[test]
fn rlogic_occurrence_and_rest_h() {
    // Two R1 sites, one member, rest H, occurrence exactly 1.
    let mut d = Doc::default();
    let a = d.add(V::ZERO, "C");
    let r1 = d.add(vec2(-40., 20.), "R1");
    let r2 = d.add(vec2(40., 20.), "R1");
    d.link(a, r1, 1);
    d.link(a, r2, 1);
    let k = alt_box(&mut d, vec2(300., 0.), &["Cl"]);
    if let Some(brackets::Semantic::AltGroup(g)) = d.figures[k].semantic.as_deref_mut() {
        g.rest_h = true;
        g.occurrence = "1".into();
    }
    let out: Vec<Doc> = Expander::new(&d).collect();
    assert_eq!(out.len(), 2);
    for s in &out {
        assert_eq!(s.atoms.iter().filter(|a| a.e == "Cl").count(), 1);
        assert_eq!(s.atoms.len(), 2);
    }
    assert!(enumerate::occurrence_ok(">0", 2));
    assert!(enumerate::occurrence_ok("1-3, 5", 5));
    assert!(!enumerate::occurrence_ok("<2", 2));
}

/// Propane-like chain C0–C1–O2.
fn chain() -> Doc {
    let mut d = Doc::default();
    d.add(vec2(0., 0.), "C");
    d.add(vec2(41.6, -24.), "C");
    d.add(vec2(83.2, 0.), "O");
    d.link(0, 1, 1);
    d.link(1, 2, 1);
    d
}

#[test]
fn repeat_bracket_expands_its_range() {
    let mut d = chain();
    let mut f = Figure::new(FigureKind::Brackets, vec2(25., -45.), vec2(58., 0.), Pen::default());
    f.label = "1-3".into();
    d.figures.push(f);
    assert_eq!(brackets::contents(&d, &d.figures[0]), vec![1]);
    let out: Vec<Doc> = Expander::new(&d).collect();
    let sizes: Vec<usize> = out.iter().map(|s| s.atoms.len()).collect();
    assert_eq!(sizes, vec![3, 4, 5]);
    for s in &out {
        assert!(s.figures.is_empty());
        assert_eq!(s.groups().len(), 1, "one connected chain");
        assert_eq!(s.bonds.len(), s.atoms.len() - 1);
    }
    // Label "n" is not enumerable and stays as drawn.
    d.figures[0].label = "n".into();
    let out: Vec<Doc> = Expander::new(&d).collect();
    assert_eq!(out.len(), 1);
    assert_eq!(out[0].figures.len(), 1);
}

#[test]
fn link_nodes_expand_render_and_round_trip() {
    let mut d = chain();
    d.atoms[1].link = Some((2, 4));
    let out: Vec<Doc> = Expander::new(&d).collect();
    let sizes: Vec<usize> = out.iter().map(|s| s.atoms.len()).collect();
    assert_eq!(sizes, vec![4, 5, 6]);
    for s in &out {
        assert_eq!(s.groups().len(), 1);
        assert!(s.atoms.iter().all(|a| a.link.is_none()));
        let o = s.atoms.iter().position(|a| a.e == "O").unwrap();
        assert_eq!(s.bonds.iter().filter(|b| b.0 == o || b.1 == o).count(), 1);
    }
    // Drawn with brackets and the range.
    let marks = query_ext::marks(&d);
    assert!(marks.iter().any(|m| matches!(m, crate::render::Mark::Text(_, t, ..) if t == "2-4")));
    assert!(marks.iter().filter(|m| matches!(m, crate::render::Mark::Line(..))).count() >= 6);
    // MOL V3000 LINKNODE.
    let v3 = crate::v3000::write(&d).unwrap();
    assert!(v3.contains("M  V30 LINKNODE 2 4 2 2 1 2 3"), "{v3}");
    let back = Doc::parse(&v3, "mol").unwrap();
    assert_eq!(back.atoms[1].link, Some((2, 4)));
    // V2000 M  LIN keeps the maximum.
    let v2 = d.to_mol().unwrap();
    assert!(v2.contains("M  LIN  1   2   4"), "{v2}");
    assert_eq!(Doc::parse(&v2, "mol").unwrap().atoms[1].link, Some((1, 4)));
    // CDXML.
    let x = d.cdxml();
    assert!(x.contains(r#"LinkCountLow="2" LinkCountHigh="4""#));
    assert_eq!(Doc::parse(&x, "cdxml").unwrap().atoms[1].link, Some((2, 4)));
    // .bond
    let json = serde_json::to_string(&d).unwrap();
    let back: Doc = serde_json::from_str(&json).unwrap();
    assert_eq!(back.atoms[1].link, Some((2, 4)));
}

#[test]
fn wavy_bonds_expand_to_wedge_and_hash() {
    let mut d = Doc::default();
    let c = d.add(V::ZERO, "C");
    for (k, e) in ["O", "N", "C"].iter().enumerate() {
        let a = d.add(V::angled(k as f32 * 2.1) * 48., e);
        d.link(c, a, 1);
    }
    let f = d.add(vec2(0., 60.), "F");
    d.link(c, f, 7);
    let kinds: Vec<u8> = Expander::new(&d).map(|s| s.bonds[3].2).collect();
    assert_eq!(kinds, vec![4, 5]);
    // At a double bond: both geometric isomers.
    let mut e = Doc::default();
    e.add(vec2(0., 0.), "C");
    e.add(vec2(48., 0.), "C");
    e.add(vec2(72., 40.), "C");
    e.add(vec2(-24., 40.), "Cl");
    e.link(0, 1, 2);
    e.link(1, 2, 1);
    e.link(0, 3, 7);
    let out: Vec<Doc> = Expander::new(&e).collect();
    assert_eq!(out.len(), 2);
    assert!(out.iter().all(|s| s.bonds[2].2 == 1));
    assert!(out[0].atoms[3].p.y > 0. && out[1].atoms[3].p.y < 0., "Cl flipped across the C=C axis");
}

fn editor_with_chain() -> Editor {
    Editor { doc: chain(), ..Default::default() }
}

#[test]
fn atom_properties_extras_store_show_and_exchange() {
    let ctx = Context::default();
    let mut e = editor_with_chain();
    let items = context_layout(&e, crate::context_menu::Target::Atom(1), V::ZERO);
    for name in ["Translation", "Isotopic Abundance", "Abnormal Valence", "Link Node"] {
        assert!(submenu(&items, name).is_some(), "{name}");
    }
    e.act(Act::Query(QAct::Translation(1, Some(Translation::Broad))), &ctx);
    e.act(Act::Query(QAct::Abundance(1, Some(Abundance::Enriched))), &ctx);
    e.act(Act::Query(QAct::AbnormalValence(1, Some(true))), &ctx);
    let q = e.doc.atoms[1].query.as_deref().unwrap().clone();
    assert_eq!((q.translation, q.abundance, q.abnormal_valence), (Some(Translation::Broad), Some(Abundance::Enriched), Some(true)));
    assert_eq!(e.undo.len(), 3);
    let note = crate::query::atom_note(&q);
    assert!(note.contains("Tb") && note.contains("enr") && note.contains("AbV"), "{note}");
    let has_note = |d: &Doc| crate::query::marks(d).iter().any(|m| matches!(m, crate::render::Mark::Text(_, t, ..) if t.contains("Tb")));
    assert!(has_note(&e.doc));
    // Show Query Indicator off hides it; the check mark follows.
    e.act(Act::Query(QAct::AtomIndicator(1)), &ctx);
    assert!(!has_note(&e.doc));
    let items = context_layout(&e, crate::context_menu::Target::Atom(1), V::ZERO);
    assert!(items.iter().any(|i| matches!(i, Item::Act { text, on: Some(false), .. } if text == "Show Query Indicator")));
    // CDXML round trip.
    let x = e.doc.cdxml();
    for attr in [r#"Translation="Broad""#, r#"IsotopicAbundance="Enriched""#, r#"AbnormalValence="yes""#, r#"ShowAtomQuery="no""#] {
        assert!(x.contains(attr), "{attr}");
    }
    let back = Doc::parse(&x, "cdxml").unwrap();
    assert_eq!(back.atoms[1].query.as_deref().unwrap().translation, Some(Translation::Broad));
    assert_eq!(back.atoms[1].query.as_deref().unwrap().abundance, Some(Abundance::Enriched));
    assert_eq!(back.atoms[1].query_shown, Some(false));
    // Link node from the context menu.
    e.act(Act::Query(QAct::LinkNode(1, Some((3, 7)))), &ctx);
    assert_eq!(e.doc.atoms[1].link, Some((3, 7)));
}

#[test]
fn bond_indicators_toggle_rendering() {
    let ctx = Context::default();
    let mut e = editor_with_chain();
    e.doc.bonds[0].2 = crate::query::encode(4, 0);
    e.doc.meta_mut(1).rxn = crate::reaction_flags::RxnCenter::Center;
    let texts = |d: &Doc| -> Vec<String> {
        crate::query::marks(d)
            .into_iter()
            .filter_map(|m| match m {
                crate::render::Mark::Text(_, t, ..) => Some(t),
                _ => None,
            })
            .collect()
    };
    assert!(texts(&e.doc).contains(&"S/D".to_string()));
    assert!(texts(&e.doc).contains(&"Rxn".to_string()));
    let items = context_layout(&e, crate::context_menu::Target::Bond(1), V::ZERO);
    assert!(items.iter().any(|i| matches!(i, Item::Act { text, enabled: true, .. } if text == "Show Reaction Indicator")));
    e.act(Act::Query(QAct::BondQueryIndicator(0)), &ctx);
    e.act(Act::Query(QAct::BondRxnIndicator(1)), &ctx);
    assert!(!texts(&e.doc).contains(&"S/D".to_string()));
    assert!(!texts(&e.doc).contains(&"Rxn".to_string()));
    let x = e.doc.cdxml();
    assert!(x.contains(r#"ShowBondQuery="no""#) && x.contains(r#"ShowBondRxn="no""#));
    let back = Doc::parse(&x, "cdxml").unwrap();
    assert_eq!(back.meta(0).query_shown, Some(false));
    assert_eq!(back.meta(1).rxn_shown, Some(false));
}

#[test]
fn generic_label_menu_has_the_reaxys_list_and_user_entries() {
    let ctx = Context::default();
    let mut e = editor_with_chain();
    let items = context_layout(&e, crate::context_menu::Target::Atom(0), V::ZERO);
    let menu = submenu(&items, "Insert Generic Label").unwrap();
    let mut codes = vec![];
    fn walk(items: &[Item], out: &mut Vec<&'static str>) {
        for i in items {
            match i {
                Item::Act { act: Act::Generic(_, c), .. } => out.push(c),
                Item::Sub(_, v, _) => walk(v, out),
                _ => {}
            }
        }
    }
    walk(menu, &mut codes);
    for code in [
        "A", "Q", "M", "X", "R", "AH", "MH", "QH", "XH", "G", "G*", "GH", "GH*", "ACY", "ACH", "ABC", "ABH", "AYL", "AYH", "ALK", "ALH", "AEL",
        "AEH", "AHC", "AHH", "AOX", "AOH", "CYC", "CYH", "CBC", "CBH", "ARY", "ARH", "CAL", "CAH", "CEL", "CEH", "CHC", "CHH", "HAR", "HAH",
        "CXX", "CXH",
    ] {
        assert!(codes.contains(&code), "{code}");
    }
    e.act(Act::Generic(0, "ARY"), &ctx);
    assert_eq!(crate::query::label(&e.doc.atoms[0]), "ARY");
    assert!(crate::query::relabeled(&e.doc.atoms[0]));
    // MOL V2000 and CDXML keep the code.
    let mol = e.doc.to_mol().unwrap();
    let back = Doc::parse(&mol, "mol").unwrap();
    assert_eq!(crate::query::label(&back.atoms[0]), "ARY");
    let back = Doc::parse(&e.doc.cdxml(), "cdxml").unwrap();
    assert_eq!(crate::query::label(&back.atoms[0]), "ARY");
    assert!(crate::query::to_smarts(&e.doc, &[0, 1, 2]).is_ok());
    // A/Q/X still map to the element-level generics and clear the name.
    e.act(Act::Generic(0, "Q"), &ctx);
    assert_eq!(crate::query::label(&e.doc.atoms[0]), "Q");
    // User file: hyphen submenus and ; superscripts.
    let user = query_ext::parse_user("R;'\tprimed R\n-Halides\nX;1;\nX;2;\n-\nZ9\n");
    assert_eq!(user.len(), 3);
    let item = query_ext::generic_label_menu_with(0, &user);
    let Item::Sub(_, v, _) = &item else { panic!() };
    assert!(submenu(v, "Halides").is_some_and(|s| s.len() == 2));
    let mut all = vec![];
    walk(v, &mut all);
    assert!(all.contains(&"R′") && all.contains(&"X¹") && all.contains(&"Z9"));
}

#[test]
fn palette_query_flyouts() {
    use crate::palette::{groups, Choice};
    use crate::enhanced::{FlagKind, QueryTool};
    let gs = groups();
    let q = gs.iter().find(|g| g.id == "query").unwrap();
    for t in [
        Tool::Query(QueryTool::FreeSite),
        Tool::Query(QueryTool::AltGroup),
        Tool::Query(QueryTool::Flag(FlagKind::Absolute)),
        Tool::Query(QueryTool::Flag(FlagKind::Racemic)),
        Tool::Query(QueryTool::Flag(FlagKind::Relative)),
        Tool::AtomMap,
    ] {
        assert!(q.choices.contains(&Choice::Tool(t)), "{}", t.name());
    }
    let m = gs.iter().find(|g| g.id == "multiple").unwrap();
    for t in 3..=6u8 {
        assert!(m.choices.contains(&Choice::Tool(Tool::Draw(crate::query::encode(t, 0)))));
    }
    // A click with the S/D tool on a bond sets its query code.
    let mut e = editor_with_chain();
    let mid = (e.doc.atoms[0].p + e.doc.atoms[1].p) * 0.5;
    let sd = crate::query::encode(4, 0);
    assert_eq!(Tool::Draw(sd).name(), "Single or double (query)");
    let (d, _) = e.gesture(Tool::Draw(sd), mid, mid, false);
    e.change(d);
    assert_eq!(e.doc.bonds[0].2, sd);
    assert_eq!(crate::query::bond_note(e.doc.bonds[0].2), "S/D");
}

#[test]
fn old_documents_still_load() {
    for f in std::fs::read_dir("examples").unwrap().flatten() {
        let p = f.path();
        if p.extension().is_some_and(|x| x == "bond") {
            let s = std::fs::read_to_string(&p).unwrap();
            Doc::parse(&s, "bond").unwrap_or_else(|e| panic!("{}: {e}", p.display()));
        }
    }
}

/// Found by the integrated random session: free sites on a multicenter
/// node made `M  SUB` point past the atom block, because V2000 drops the
/// node. The node is now left out before the query lines are numbered.
#[test]
fn free_sites_on_an_attachment_node_keep_v2000_readable() {
    let mut d = Doc::default();
    let a = d.add(V::ZERO, "C");
    let b = d.add(vec2(40., 0.), "C");
    d.link(a, b, 2);
    let node = crate::attach::add(&mut d, &[a, b], crate::attach::AttachKind::Multi).unwrap();
    d.atoms[node].free_sites = Some(0);
    d.atoms[a].free_sites = Some(0);
    let mol = d.to_mol().unwrap();
    let back = Doc::parse(&mol, "mol").unwrap_or_else(|e| panic!("{e}\n{mol}"));
    assert_eq!(back.atoms.len(), 2);
    assert_eq!(back.atoms[0].free_sites, Some(0), "{mol}");
}
