//! WP-I acceptance tests: free sites, stereo flags, enhanced stereo,
//! polymer and multiple-group brackets, alternative groups / R-Logic,
//! query export to MOL and CDXML, r/s descriptors and per-object Show
//! Stereochemistry.
use crate::{
    brackets::{self, Usage},
    editor::{Editor, Tool},
    enhanced::{self, EnhCmd, FlagKind, QueryTool, StereoGroup},
    figures::{Figure, FigureKind, Pen},
    hotkeys::{self, Action, Hot, Object},
    model::{Bond, Doc, L},
    query::{self, AtomQuery, Count, Generic},
    render::Mark,
};
use eframe::egui::{vec2, Vec2 as V};

fn texts(d: &Doc) -> Vec<String> {
    d.marks(false)
        .into_iter()
        .filter_map(|m| if let Mark::Text(_, t, ..) = m { Some(t) } else { None })
        .collect()
}
fn chain(n: usize) -> Doc {
    let mut d = Doc::default();
    for k in 0..n {
        d.add(vec2(k as f32 * 41.57, if k % 2 == 1 { -24. } else { 0. }), "C");
    }
    for k in 1..n {
        d.link(k - 1, k, 1)
    }
    d
}
/// Pentane-2,3,4-triol with wedges at C2, C3 and C4 (`c2`, `c4` kinds 4/5).
fn triol(c2: u8, c3: u8, c4: u8) -> Doc {
    let mut d = chain(5);
    let o2 = d.add(vec2(41.57, -72.), "O");
    let o3 = d.add(vec2(83.14, 48.), "O");
    let o4 = d.add(vec2(124.71, -72.), "O");
    d.bonds.push(Bond(1, o2, c2));
    d.bonds.push(Bond(2, o3, c3));
    d.bonds.push(Bond(3, o4, c4));
    d
}

// ---- 1. Free sites ----

#[test]
fn free_site_tool_click_and_alt_click() {
    let mut e = Editor {
        doc: chain(3),
        tool: Tool::Query(QueryTool::FreeSite),
        ..Default::default()
    };
    let p = e.doc.atoms[1].p;
    for want in [Some(0), Some(1), Some(2)] {
        let (d, _) = e.gesture(e.tool, p, p, false);
        e.change(d);
        assert_eq!(e.doc.atoms[1].free_sites, want);
    }
    // Alt+click lowers; below *0 the query goes.
    for want in [Some(1), Some(0), None] {
        let (d, _) = e.gesture(e.tool, p, p, true);
        e.change(d);
        assert_eq!(e.doc.atoms[1].free_sites, want);
    }
    // Capped at *9.
    let mut a = e.doc.atoms[0].clone();
    for _ in 0..15 {
        query::step_free_sites(&mut a, 1)
    }
    assert_eq!(a.free_sites, Some(9));
}

#[test]
fn free_site_hotkey_from_custom_xml() {
    let xml = r#"<?xml version="1.0"?>
<Objects>
<Object type="Atom"><Hotkeys>
<Hotkey key="*" command="FREE_SITE" value="+"/>
<Hotkey key="&lt;" command="FREE_SITE" value="-"/>
<Hotkey key="u" command="UPTO_SITE" value="+"/>
<Hotkey key="E" command="EXACT_SITE" value="3"/>
</Hotkeys></Object>
</Objects>"#;
    let parsed = hotkeys::parse_xml(xml).unwrap();
    assert!(parsed.warnings.is_empty(), "{:?}", parsed.warnings);
    assert!(matches!(parsed.table.get(Object::Atom, '*'), Some(Action::Site(_))));
    let (table, note) = hotkeys::Table::with_custom(xml);
    assert!(note.is_none(), "{note:?}");
    let mut e = Editor::default();
    e.keys.table = table;
    e.doc = chain(3);
    e.set_hot(Some(Hot::Atom(1)));
    assert!(e.hotkey_char('*'));
    assert_eq!(e.doc.atoms[1].free_sites, Some(0));
    assert!(e.hotkey_char('*'));
    assert_eq!(e.doc.atoms[1].free_sites, Some(1));
    assert!(e.hotkey_char('<'));
    assert_eq!(e.doc.atoms[1].free_sites, Some(0));
    // UPTO_SITE + starts at the drawn substituent count.
    assert!(e.hotkey_char('u'));
    assert_eq!(e.doc.atoms[1].query.as_ref().unwrap().substituents, Some(Count::UpTo(2)));
    assert!(e.hotkey_char('E'));
    assert_eq!(e.doc.atoms[1].query.as_ref().unwrap().substituents, Some(Count::Exactly(3)));
    // Bad values are reported, not accepted.
    let bad = xml.replace("value=\"3\"", "value=\"99\"");
    assert_eq!(hotkeys::parse_xml(&bad).unwrap().warnings.len(), 1);
}

#[test]
fn free_sites_render_and_export() {
    let mut d = chain(3);
    d.atoms[1].free_sites = Some(2);
    d.atoms[0].free_sites = Some(0);
    assert!(texts(&d).contains(&"*2".to_string()));
    assert!(texts(&d).contains(&"*0".to_string()));
    let mol = d.to_mol().unwrap();
    // *0 is "as drawn" (-2); *2 on a two-bond atom allows four substituents.
    assert!(mol.contains("M  SUB  2   1  -2   2   4"), "{mol}");
    let back = Doc::parse(&mol, "mol").unwrap();
    assert_eq!(back.atoms[0].free_sites, Some(0));
    assert_eq!(back.atoms[1].query.as_ref().unwrap().substituents, Some(Count::Exactly(4)));
    let xml = d.cdxml();
    assert!(xml.contains(r#"FreeSites="2""#));
    let back = Doc::parse(&xml, "cdxml").unwrap();
    assert_eq!(back.atoms[1].free_sites, Some(2));
    assert_eq!(back.atoms[0].free_sites, Some(0));
    // SMARTS: at most drawn + free substituents.
    let s = query::to_smarts(&d, &[]).unwrap();
    assert!(s.contains("D0,D1,D2,D3,D4"), "{s}");
}

// ---- 2. Stereo flags and enhanced stereo ----

#[test]
fn stereo_flag_tool_places_replaces_and_follows() {
    let mut e = Editor {
        doc: triol(4, 4, 4),
        ..Default::default()
    };
    let near = e.doc.atoms[4].p + vec2(30., 20.);
    e.tool = Tool::Query(QueryTool::Flag(FlagKind::Racemic));
    let (d, _) = e.gesture(e.tool, near, near, false);
    e.change(d);
    assert_eq!(e.doc.stereo_flags.len(), 1);
    assert!(texts(&e.doc).contains(&"Racemic".to_string()));
    // A second flag on the same structure replaces the first.
    e.tool = Tool::Query(QueryTool::Flag(FlagKind::Absolute));
    let (d, _) = e.gesture(e.tool, near, near, false);
    e.change(d);
    assert_eq!(e.doc.stereo_flags.len(), 1);
    assert_eq!(e.doc.stereo_flags[0].kind, FlagKind::Absolute);
    // Far from any structure: nothing.
    let far = vec2(900., 900.);
    let (d, _) = e.gesture(e.tool, far, far, false);
    assert_eq!(d.stereo_flags.len(), 1);
    // The flag stays put when its anchor atom is deleted.
    let at = e.doc.stereo_flags[0].pos(&e.doc);
    let anchor = e.doc.stereo_flags[0].atom;
    e.doc.remove(vec![anchor]);
    assert_eq!(e.doc.stereo_flags.len(), 1);
    assert!((e.doc.stereo_flags[0].pos(&e.doc) - at).length() < 1e-3);
    // The eraser removes it.
    e.tool = Tool::Erase;
    let (d, _) = e.gesture(Tool::Erase, at, at, false);
    assert!(d.stereo_flags.is_empty());
    // Project files keep flags; V2000 writes the chiral flag.
    let mut d = triol(4, 4, 4);
    assert!(enhanced::place_flag(&mut d, FlagKind::Absolute, near));
    let back = Doc::parse(&serde_json::to_string(&d).unwrap(), "bond").unwrap();
    assert_eq!(back.stereo_flags, d.stereo_flags);
    let mol = d.to_mol().unwrap();
    assert_eq!(mol.lines().nth(3).unwrap().get(12..15), Some("  1"));
    let back = Doc::parse(&mol, "mol").unwrap();
    assert_eq!(back.stereo_flags.len(), 1);
    assert_eq!(back.stereo_flags[0].kind, FlagKind::Absolute);
    // CDXML carries the flag as its text.
    let back = Doc::parse(&d.cdxml(), "cdxml").unwrap();
    assert_eq!(back.stereo_flags.len(), 1);
    assert!(back.notes.is_empty());
}

#[test]
fn enhanced_stereo_groups_number_and_round_trip_v3000() {
    let mut d = triol(4, 4, 4);
    let centres: Vec<usize> = d.stereo().centres.iter().map(|c| c.0).collect();
    assert!(centres.contains(&1) && centres.contains(&3), "{centres:?}");
    // Non-centres are ignored; groups are numbered automatically.
    let (n, g) = enhanced::apply(&mut d, &[0, 1, 3], EnhCmd::CreateOr);
    assert_eq!((n, g), (2, Some(StereoGroup::Or(1))));
    let (_, g) = enhanced::apply(&mut d, &[2], EnhCmd::CreateOr);
    assert_eq!(g, Some(StereoGroup::Or(2)));
    let (_, g) = enhanced::apply(&mut d, &[2], EnhCmd::CreateAnd);
    assert_eq!(g, Some(StereoGroup::And(1)));
    let (_, g) = enhanced::apply(&mut d, &[2], EnhCmd::MarkAbsolute);
    assert_eq!(g, Some(StereoGroup::Abs));
    let t = texts(&d);
    assert!(t.contains(&"or1".to_string()) && t.contains(&"abs".to_string()), "{t:?}");
    assert!(enhanced::warnings(&d).is_empty());
    // Two centres in or1 survive MOL V3000.
    let v3 = crate::v3000::write(&d).unwrap();
    assert!(v3.contains("MDLV30/STEREL1 ATOMS=(2 2 4)"), "{v3}");
    assert!(v3.contains("MDLV30/STEABS ATOMS=(1 3)"), "{v3}");
    let back = Doc::parse(&v3, "mol").unwrap();
    assert_eq!(back.atoms[1].stereo_group, Some(StereoGroup::Or(1)));
    assert_eq!(back.atoms[3].stereo_group, Some(StereoGroup::Or(1)));
    assert_eq!(back.atoms[2].stereo_group, Some(StereoGroup::Abs));
    assert_eq!(back.atoms[0].stereo_group, None);
    // CDXML too.
    let xml = d.cdxml();
    assert!(xml.contains(r#"EnhancedStereoType="Or" EnhancedStereoGroupNum="1""#));
    let back = Doc::parse(&xml, "cdxml").unwrap();
    assert_eq!(back.atoms[1].stereo_group, Some(StereoGroup::Or(1)));
    // A Racemic flag becomes an &n collection of the free centres.
    let mut r = triol(4, 4, 4);
    let at = r.atoms[4].p + vec2(20., 0.);
    enhanced::place_flag(&mut r, FlagKind::Racemic, at);
    let v3 = crate::v3000::write(&r).unwrap();
    assert!(v3.contains("MDLV30/STERAC1 ATOMS=(3 2 3 4)"), "{v3}");
    // Clear All.
    assert_eq!(enhanced::apply(&mut d, &[], EnhCmd::ClearAll).0, 3);
    assert!(d.atoms.iter().all(|a| a.stereo_group.is_none()));
    // Editor command and erasing a label.
    let mut e = Editor {
        doc: triol(4, 4, 4),
        ..Default::default()
    };
    e.selection.atoms = vec![1];
    e.enhanced_stereo(EnhCmd::CreateAnd);
    assert_eq!(e.doc.atoms[1].stereo_group, Some(StereoGroup::And(1)));
    let (_, at, ..) = enhanced::items(&e.doc)[0].clone();
    let (d, _) = e.gesture(Tool::Erase, at, at, false);
    assert_eq!(d.atoms[1].stereo_group, None);
}

// ---- 3. Brackets ----

fn bracket_around(d: &mut Doc, ids: &[usize], usage: Usage) -> usize {
    let mut lo = V::splat(f32::INFINITY);
    let mut hi = -lo;
    for &i in ids {
        lo = lo.min(d.atoms[i].p);
        hi = hi.max(d.atoms[i].p)
    }
    let mut f = Figure::new(FigureKind::Brackets, lo - vec2(14., 20.), hi + vec2(14., 20.), Pen::default());
    brackets::set_usage(&mut f, usage);
    d.figures.push(f);
    d.figures.len() - 1
}

#[test]
fn sru_bracket_exports_sgroup_and_round_trips() {
    let mut d = chain(4);
    let k = bracket_around(&mut d, &[1, 2], Usage::Sru);
    assert_eq!(d.figures[k].label, "n");
    assert_eq!(brackets::contents(&d, &d.figures[k]), vec![1, 2]);
    assert_eq!(brackets::crossing(&d, &[1, 2]), vec![0, 2]);
    let mol = d.to_mol().unwrap();
    assert!(mol.contains("M  STY  1   1 SRU"), "{mol}");
    assert!(mol.contains("M  SAL   1  2   2   3"), "{mol}");
    assert!(mol.contains("M  SBL   1  2   1   3"), "{mol}");
    assert!(mol.contains("M  SMT   1 n"), "{mol}");
    assert!(mol.contains("M  SCN  1   1 HT"), "{mol}");
    assert_eq!(mol.matches("M  SDI").count(), 2);
    let back = Doc::parse(&mol, "mol").unwrap();
    assert_eq!(back.figures.len(), 1);
    assert_eq!(brackets::bracket(&back.figures[0]).unwrap().usage, Usage::Sru);
    assert_eq!(back.figures[0].label, "n");
    assert_eq!(brackets::contents(&back, &back.figures[0]), vec![1, 2]);
    // V3000 and CDXML.
    let v3 = crate::v3000::write(&d).unwrap();
    assert!(v3.contains("SRU 0 ATOMS=(2 2 3) XBONDS=(2 1 3) CONNECT=HT LABEL=n"), "{v3}");
    let back = Doc::parse(&v3, "mol").unwrap();
    assert_eq!(brackets::bracket(&back.figures[0]).unwrap().usage, Usage::Sru);
    let xml = d.cdxml();
    assert!(xml.contains(r#"BracketUsage="SRU""#), "{xml}");
    let back = Doc::parse(&xml, "cdxml").unwrap();
    assert_eq!(back.figures.len(), 1);
    assert_eq!(brackets::bracket(&back.figures[0]).unwrap().usage, Usage::Sru);
    // Copolymer subtype and repeat pattern.
    let mut c = d.clone();
    let mut data = brackets::bracket(&c.figures[0]).cloned().unwrap();
    data.usage = Usage::Alternating;
    data.pattern = brackets::RepeatPattern::HeadToHead;
    brackets::set_data(&mut c.figures[0], data);
    assert_eq!(c.figures[0].label, "alt");
    let mol = c.to_mol().unwrap();
    assert!(mol.contains("M  STY  1   1 COP") && mol.contains("M  SST  1   1 ALT") && mol.contains(" HH"), "{mol}");
    let back = Doc::parse(&mol, "mol").unwrap();
    let b = brackets::bracket(&back.figures[0]).unwrap();
    assert_eq!((b.usage, b.pattern), (Usage::Alternating, brackets::RepeatPattern::HeadToHead));
    // Project files keep the semantics; old brackets without them still load.
    let back = Doc::parse(&serde_json::to_string(&c).unwrap(), "bond").unwrap();
    assert_eq!(back.figures, c.figures);
}

#[test]
fn multiple_group_and_average_mw() {
    let mut d = Doc::default();
    d.add(V::ZERO, "O");
    assert_eq!(d.analyze().formula(), "H2O");
    let k = bracket_around(&mut d, &[0], Usage::Multiple(3));
    assert_eq!(d.figures[k].label, "3");
    let a = d.analyze();
    assert_eq!(a.formula(), "H6O3");
    assert!((a.mass - 3. * 18.015).abs() < 0.05, "{}", a.mass);
    assert_eq!(d.summary().0, "H6O3");
    let mol = d.to_mol().unwrap();
    assert!(mol.contains("M  STY  1   1 MUL") && mol.contains("M  SMT   1 3") && mol.contains("M  SPA"), "{mol}");
    let back = Doc::parse(&mol, "mol").unwrap();
    assert_eq!(back.analyze().formula(), "H6O3");
    // Average MW of a polyethylene repeat unit: 2800 = 100 × C2H4.
    let mut p = chain(4);
    let k = bracket_around(&mut p, &[1, 2], Usage::Sru);
    let base = p.analyze();
    let mut data = brackets::bracket(&p.figures[k]).cloned().unwrap();
    let unit = 2. * crate::isotopes::weight("C") + 4. * crate::isotopes::weight("H");
    data.avg_mw = Some(unit * 100.);
    brackets::set_data(&mut p.figures[k], data);
    let a = p.analyze();
    assert!((a.mass - (base.mass - unit + unit * 100.)).abs() < 1e-6);
    assert_eq!(a.counts["C"], 2 + 2 * 100);
    // A non-integral repeat count keeps the formula and overrides the mass.
    let mut data = brackets::bracket(&p.figures[k]).cloned().unwrap();
    data.avg_mw = Some(1000.);
    brackets::set_data(&mut p.figures[k], data);
    let a = p.analyze();
    assert_eq!(a.counts["C"], 4);
    assert!((a.mass - (base.mass - unit + 1000.)).abs() < 1e-6);
    // CDXML keeps the MW and the count.
    let xml = d.cdxml();
    let back = Doc::parse(&xml, "cdxml").unwrap();
    assert_eq!(back.analyze().formula(), "H6O3");
}

#[test]
fn bracket_usage_menu_relabels() {
    let mut f = Figure::new(FigureKind::Parentheses, V::ZERO, vec2(60., 40.), Pen::default());
    f.label = "m".into();
    brackets::set_usage(&mut f, Usage::Sru);
    assert_eq!(f.label, "m", "a custom SRU subscript is kept");
    brackets::set_usage(&mut f, Usage::Mixture);
    assert_eq!(f.label, "mix");
    brackets::set_usage(&mut f, Usage::Multiple(4));
    assert_eq!(f.label, "4");
    brackets::set_usage(&mut f, Usage::Sru);
    assert_eq!(f.label, "n");
    assert!(f.valid());
    let mut e = Editor::default();
    e.doc.figures.push(f);
    e.set_bracket_usage(0, Usage::Graft);
    assert_eq!(e.doc.figures[0].label, "grf");
    e.history(true);
    assert_eq!(e.doc.figures[0].label, "n");
}

// ---- 4. Alternative groups and R-Logic ----

#[test]
fn alternative_groups_write_and_read_rgfile() {
    let mut e = Editor::default();
    let mut d = chain(3);
    d.set_label(2, "R1");
    // Box R1 with two fragments, each with a numbered attachment point.
    e.doc = d;
    e.tool = Tool::Query(QueryTool::AltGroup);
    let (d, ids) = e.gesture(e.tool, vec2(300., -60.), vec2(520., 80.), false);
    e.selection = ids;
    e.change(d);
    let k = e.selection.figures[0];
    assert_eq!(brackets::alt_group(&e.doc.figures[k]).unwrap().number, 1);
    assert!(texts(&e.doc).contains(&"R1".to_string()));
    let mut d = e.doc.clone();
    let cl = d.add(vec2(340., 0.), "Cl");
    crate::symbols::attach(&mut d, cl, crate::symbols::SymKind::Diamond, None);
    let o = d.add(vec2(420., 0.), "O");
    let me = d.add(vec2(460., -24.), "C");
    d.link(o, me, 1);
    crate::symbols::attach(&mut d, o, crate::symbols::SymKind::Diamond, None);
    for s in &mut d.symbols {
        s.n = 1
    }
    if let Some(brackets::Semantic::AltGroup(g)) = d.figures[k].semantic.as_deref_mut() {
        g.occurrence = "1-3".into();
        g.rest_h = true
    }
    assert_eq!(brackets::members(&d, &d.figures[k]).len(), 2);
    assert!(brackets::valid_occurrence("1-3") && brackets::valid_occurrence(">0") && !brackets::valid_occurrence("x"));
    let text = d.to_mol().unwrap();
    assert!(text.starts_with("$MDL  REV  1"), "{text}");
    assert!(text.contains("M  RGP  1   3   1"), "{text}");
    assert!(text.contains("M  LOG  1   1   0   1   1-3"), "{text}");
    assert_eq!(text.matches("$CTAB").count(), 3);
    assert_eq!(text.matches("M  APO").count(), 2);
    assert!(text.contains("R# "));
    let back = Doc::parse(&text, "mol").unwrap();
    assert_eq!(back.atoms[2].e, "R1");
    let g: Vec<_> = back.figures.iter().filter_map(brackets::alt_group).collect();
    assert_eq!(g.len(), 1);
    assert_eq!((g[0].number, g[0].occurrence.as_str(), g[0].rest_h), (1, "1-3", true));
    let f = back.figures.iter().find(|f| brackets::alt_group(f).is_some()).unwrap();
    assert_eq!(brackets::members(&back, f).len(), 2);
    assert_eq!(back.symbols.iter().filter(|s| s.kind == crate::symbols::SymKind::Diamond).count(), 2);
    // A second box takes the next free number.
    let k2 = brackets::place_alt_group(&mut d, vec2(0., 300.), vec2(0., 300.), true);
    assert_eq!(brackets::alt_group(&d.figures[k2]).unwrap().number, 2);
}

// ---- 5. Query export ----

#[test]
fn list_atom_and_sd_bond_survive_mol_and_cdxml() {
    let mut d = chain(3);
    d.atoms[2].query = Some(Box::new(AtomQuery {
        list: vec!["N".into(), "O".into()],
        ..Default::default()
    }));
    d.atoms[0].query = Some(Box::new(AtomQuery {
        generic: Generic::Hetero,
        unsaturated: Some(true),
        ring: Some(query::RingQ::Chain),
        hydrogens: Some(1),
        ..Default::default()
    }));
    d.bonds[1].2 = query::encode(4, 1); // S/D, ring
    let smarts = query::to_smarts(&d, &[]).unwrap();
    let mol = d.to_mol().unwrap();
    assert!(mol.contains("M  ALS   3  2 F N   O"), "{mol}");
    assert!(mol.contains("M  UNS  1   1   1") && mol.contains("M  RBC  1   1  -1"), "{mol}");
    let bond = mol.lines().nth(4 + 3 + 1).unwrap();
    assert_eq!((bond.get(6..9), bond.get(15..18)), (Some("  5"), Some("  1")), "{mol}");
    let a = mol.lines().nth(4).unwrap();
    assert_eq!(a.get(31..34), Some("Q  "));
    assert_eq!(a.get(42..45), Some("  2"));
    let back = Doc::parse(&mol, "mol").unwrap();
    assert_eq!(back.atoms[2].query.as_ref().unwrap().list, vec!["N", "O"]);
    assert_eq!(back.bonds[1].2, query::encode(4, 1));
    assert_eq!(query::to_smarts(&back, &[]).unwrap(), smarts);
    // V3000.
    let v3 = crate::v3000::write(&d).unwrap();
    assert!(v3.contains(" [N,O] ") && v3.contains("TOPO=1") && v3.contains("UNSAT=1"), "{v3}");
    let back = Doc::parse(&v3, "mol").unwrap();
    assert_eq!(query::to_smarts(&back, &[]).unwrap(), smarts);
    // CDXML.
    let xml = d.cdxml();
    let back = Doc::parse(&xml, "cdxml").unwrap();
    assert_eq!(query::label(&back.atoms[2]), "[N,O]");
    assert_eq!(back.bonds[1].2, query::encode(4, 1));
    assert_eq!(query::label(&back.atoms[0]), "Q");
    assert_eq!(back.atoms[0].query.as_ref().unwrap().unsaturated, Some(true));
    // The legacy [N,O] atom exports as a list too, and NOT lists keep NOT.
    let mut legacy = chain(2);
    legacy.atoms[1].e = "[N,O]".into();
    assert!(legacy.to_mol().unwrap().contains("M  ALS   2  2 F N   O"));
    let mut not = chain(2);
    not.atoms[1].query = Some(Box::new(AtomQuery { list: vec!["C".into(), "N".into(), "S".into()], not: true, ..Default::default() }));
    let mol = not.to_mol().unwrap();
    assert!(mol.contains("M  ALS   2  3 T C   N   S"), "{mol}");
    let back = Doc::parse(&mol, "mol").unwrap();
    assert!(back.atoms[1].query.as_ref().unwrap().not);
    let back = Doc::parse(&not.cdxml(), "cdxml").unwrap();
    let q = back.atoms[1].query.as_ref().unwrap();
    assert!(q.not && q.list == vec!["C", "N", "S"]);
}

#[test]
fn foreign_query_molfile_reads() {
    // ISIS-style query: list atom, any bond, substituent count.
    let text = "\n  test\n\n  3  2  0  0  0  0            999 V2000\n    0.0000    0.0000    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0\n    1.0000    0.0000    0.0000 L   0  0  0  0  0  0  0  0  0  0  0  0\n    2.0000    0.0000    0.0000 A   0  0  0  0  0  0  0  0  0  0  0  0\n  1  2  8  0  0  0  0\n  2  3  6  0  0  2  0\nM  ALS   2  3 F Cl  Br  I   \nM  SUB  1   1   3\nM  END\n";
    let d = Doc::parse(text, "mol").unwrap();
    assert_eq!(d.atoms[1].query.as_ref().unwrap().list, vec!["Cl", "Br", "I"]);
    assert_eq!(d.atoms[2].query.as_ref().unwrap().generic, Generic::Any);
    assert_eq!(query::decode(d.bonds[0].2), (3, 0));
    assert_eq!(query::decode(d.bonds[1].2), (5, 2));
    assert_eq!(d.atoms[0].query.as_ref().unwrap().substituents, Some(Count::Exactly(3)));
}

// ---- 6. Stereo descriptors ----

#[test]
fn pseudo_asymmetric_centre_is_r_or_s_and_mirror_invariant() {
    let d = triol(4, 4, 4);
    let s = d.stereo();
    let get = |s: &crate::stereo::Stereo, i: usize| s.centres.iter().find(|c| c.0 == i).and_then(|c| c.1);
    let (c2, c3, c4) = (get(&s, 1).unwrap(), get(&s, 2).unwrap(), get(&s, 3).unwrap());
    assert_ne!(c2, c4, "C2 and C4 are enantiomorphic");
    assert!(c3.is_ascii_lowercase(), "{c3}");
    // The mirror image swaps R/S at C2 and C4 but keeps r/s at C3.
    let m = triol(5, 5, 5);
    let s = m.stereo();
    assert_eq!(get(&s, 1).unwrap(), c4);
    assert_eq!(get(&s, 3).unwrap(), c2);
    assert_eq!(get(&s, 2).unwrap(), c3);
    // Inverting C3 alone flips r/s.
    let s = triol(4, 5, 4).stereo();
    assert_ne!(get(&s, 2).unwrap(), c3);
    assert!(get(&s, 2).unwrap().is_ascii_lowercase());
    // C2 and C4 alike: C3 is not a stereocentre.
    let s = triol(4, 4, 5).stereo();
    assert!(!s.centres.iter().any(|c| c.0 == 2), "{:?}", s.centres);
    assert!(texts(&{
        let mut d = d.clone();
        d.atoms[2].stereo_shown = Some(true);
        d
    })
    .contains(&format!("({c3})")));
}

#[test]
fn show_stereochemistry_on_selection_and_erase() {
    let mut e = Editor {
        doc: triol(4, 4, 4),
        ..Default::default()
    };
    assert!(!e.stereo.show);
    e.selection.atoms = vec![1];
    e.toggle_show_stereo();
    assert_eq!(e.doc.atoms[1].stereo_shown, Some(true));
    assert_eq!(e.doc.atoms[3].stereo_shown, None);
    assert!(!e.stereo.show, "the view toggle is untouched");
    // Only that centre's indicator is part of the drawing (and its SVG).
    let ind: Vec<String> = texts(&e.doc).into_iter().filter(|t| t.starts_with('(')).collect();
    assert_eq!(ind.len(), 1, "{ind:?}");
    assert!(e.doc.svg(false).contains(&ind[0]));
    // Toggling again hides it.
    e.toggle_show_stereo();
    assert_eq!(e.doc.atoms[1].stereo_shown, Some(false));
    // Nothing selected: the whole drawing follows the view toggle.
    e.selection = Default::default();
    e.toggle_show_stereo();
    assert!(e.stereo.show);
    assert!(e.doc.atoms.iter().all(|a| a.stereo_shown.is_none()));
    let overlay = e.stereo.marks(&e.doc).len();
    assert_eq!(overlay, 3);
    // Erase one indicator: hidden for that atom only.
    let s = e.doc.stereo();
    let (_, at, _) = e.doc.stereo_items(&s).into_iter().find(|x| x.0 == crate::stereo::Shown::Atom(3)).unwrap();
    let (d, _) = e.gesture(Tool::Erase, at, at, false);
    e.change(d);
    assert_eq!(e.doc.atoms[3].stereo_shown, Some(false));
    assert_eq!(e.doc.atoms.len(), 8, "no atom was erased");
    assert_eq!(e.stereo.marks(&e.doc).len(), 2);
}

// ---- 7. Files ----

#[test]
fn old_projects_still_load() {
    for entry in std::fs::read_dir(concat!(env!("CARGO_MANIFEST_DIR"), "/examples")).unwrap() {
        let p = entry.unwrap().path();
        if p.extension().is_some_and(|x| x == "bond") {
            let text = std::fs::read_to_string(&p).unwrap();
            let d = Doc::parse(&text, "bond").unwrap_or_else(|e| panic!("{}: {e}", p.display()));
            assert!(d.stereo_flags.is_empty());
            assert!(d.figures.iter().all(|f| f.semantic.is_none()));
        }
    }
    // Plain structures are written exactly as before.
    let d = Doc::from_smiles("CC(=O)O").unwrap();
    assert!(!crate::molquery::features(&d));
    assert!(!d.to_mol().unwrap().contains("M  S"));
    let _ = L;
}
