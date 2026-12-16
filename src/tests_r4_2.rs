//! R4-2 acceptance tests: stoichiometry grid, Synthesis / Retrosynthesis
//! cuts, reaction "+" symbols, CDXML and editor integration. The Mass
//! Fragmentation and property-estimate tests live in `fragment.rs` and
//! `chemprops/estimates.rs`.
use crate::{
    arrows::Kind,
    commands::Cmd,
    editor::{Editor, Tool},
    model::*,
    stoich::{self, Col},
    symbols::{SymKind, FREE},
};
use eframe::egui::{vec2, Context, Vec2 as V};

fn steps() -> Doc {
    let text = std::fs::read_to_string(concat!(env!("CARGO_MANIFEST_DIR"), "/examples/steps.bond")).unwrap();
    Doc::parse(&text, "bond").unwrap()
}

#[test]
fn grid_fills_every_row_from_the_limiting_mass() {
    let mut e = Editor {
        doc: steps(),
        ..Default::default()
    };
    assert!(e.enabled(Cmd::AnalyzeStoichiometry));
    e.selection.arrows = vec![0];
    e.exec(Cmd::AnalyzeStoichiometry, &Context::default());
    assert_eq!(e.doc.grids.len(), 1);
    // Running it again does not add a second grid.
    e.exec(Cmd::AnalyzeStoichiometry, &Context::default());
    assert_eq!(e.doc.grids.len(), 1);
    let mut d = e.doc.clone();
    // Ethene + water -> ethanol; ethene (row 0) is limiting by default.
    stoich::set_cell(&mut d, 0, 0, Col::Mass, Some(1.00)).unwrap();
    let rows = stoich::compute(&d, 0).unwrap();
    assert_eq!(rows.len(), 3);
    assert!(rows[0].limiting && rows[2].product);
    for r in &rows {
        assert!(r.mmol.is_some() && r.equiv.is_some(), "{r:?}");
    }
    assert!((rows[0].mmol.unwrap() - 1000. / rows[0].mw).abs() < 1e-9);
    assert!((rows[1].equiv.unwrap() - 1.).abs() < 1e-9);
    // The theoretical yield agrees with crate::amounts (the arrow's amounts
    // follow the limiting mass).
    let r = d.step(0).unwrap();
    let batch = d.batch(0).unwrap();
    let mg = r.amounts(2, batch.extent, 100.).1;
    let theo = rows[2].theo.unwrap();
    assert!((theo - mg / 1000.).abs() < 0.01, "{theo} vs {mg} mg");
    assert!((theo - 1.00 / rows[0].mw * rows[2].mw).abs() < 0.01);
    // A typed reactant mass gives its equivalents; volume from density.
    stoich::set_cell(&mut d, 0, 1, Col::Mass, Some(1.2843)).unwrap();
    stoich::set_cell(&mut d, 0, 1, Col::Density, Some(1.0)).unwrap();
    let rows = stoich::compute(&d, 0).unwrap();
    assert!((rows[1].equiv.unwrap() - 2.0).abs() < 0.01);
    assert!((rows[1].volume.unwrap() - 1.2843).abs() < 1e-9);
    // Bad values are refused.
    assert!(stoich::set_cell(&mut d, 0, 1, Col::Weight, Some(150.)).is_err());
    assert!(stoich::set_cell(&mut d, 0, 1, Col::Moles, Some(1.)).is_err());
    // Set Limiting only applies to reactants.
    assert!(stoich::set_limiting(&mut d, 0, 1));
    assert!(!stoich::set_limiting(&mut d, 0, 2));
    assert!(stoich::compute(&d, 0).unwrap()[1].limiting);
}

#[test]
fn hidden_columns_survive_save_and_reload_and_grid_follows_arrow() {
    let mut d = steps();
    stoich::add_grid(&mut d, 0).unwrap();
    d.grids[0].hidden_cols.push(Col::Density);
    d.grids[0].hidden_rows.push(1);
    let back = Doc::parse(&serde_json::to_string(&d).unwrap(), "bond").unwrap();
    assert_eq!(back.grids, d.grids);
    let l = stoich::layout(&back, 0).unwrap();
    assert!(!l.cols.contains(&Col::Density) && l.rows == vec![0, 2]);
    // Drawn below the reaction, in the bounds and the SVG.
    let r = l.rect();
    let (groups, _) = d.step_groups(0).unwrap();
    let bottom = groups
        .iter()
        .map(|g| crate::reaction_layout::molecule_box(&d, g).bottom())
        .fold(f32::MIN, f32::max);
    assert!(r.top() > bottom);
    assert!(d.svg(false).contains("Mass (g)"));
    // Moving the arrow moves the grid; deleting it removes the grid.
    let mut e = Editor {
        doc: d,
        ..Default::default()
    };
    e.selection.arrows = vec![0];
    e.nudge(vec2(10., 20.));
    let moved = stoich::layout(&e.doc, 0).unwrap().rect();
    assert!((moved.min - r.min - vec2(10., 20.)).length() < 1e-3);
    // Deleting the other arrow renumbers the grid's arrow.
    e.selection = Default::default();
    e.selection.arrows = vec![1];
    e.delete();
    assert_eq!(e.doc.grids[0].arrow, 0);
    e.selection.arrows = vec![0];
    e.delete();
    assert!(e.doc.grids.is_empty());
}

#[test]
fn grid_context_menu_and_double_click() {
    let mut e = Editor {
        doc: steps(),
        ..Default::default()
    };
    stoich::add_grid(&mut e.doc, 0).unwrap();
    let l = stoich::layout(&e.doc, 0).unwrap();
    // The Density cell of the water row.
    let k = l.cols.iter().position(|&c| c == Col::Density).unwrap() + 1;
    let at = vec2((l.xs[k] + l.xs[k + 1]) * 0.5, (l.ys[2] + l.ys[3]) * 0.5);
    assert_eq!(stoich::cell_at(&e.doc, at), Some((0, Some(1), Some(Col::Density))));
    let t = e.context_press(at);
    let items = crate::menus::context_layout(&e, t, at);
    let names: Vec<String> = items
        .iter()
        .filter_map(|i| match i {
            crate::menus::Item::Act { text, .. } => Some(text.clone()),
            _ => None,
        })
        .collect();
    for n in ["Hide Row", "Hide Column", "Show All", "Set Limiting", "Select Reaction Component", "Delete Grid"] {
        assert!(names.iter().any(|x| x == n), "{n} in {names:?}");
    }
    let ctx = Context::default();
    e.act(crate::menus::Act::Grid(stoich::GridAct::HideCol(0, Col::Density)), &ctx);
    assert_eq!(e.doc.grids[0].hidden_cols, vec![Col::Density]);
    e.act(crate::menus::Act::Grid(stoich::GridAct::ShowAll(0)), &ctx);
    assert!(e.doc.grids[0].hidden_cols.is_empty());
    e.act(crate::menus::Act::Grid(stoich::GridAct::SelectComponent(0, 2)), &ctx);
    assert_eq!(e.selection.atoms, vec![3, 4, 5]);
    // Double-click on the Limiting cell of water makes it limiting.
    let k = l.cols.iter().position(|&c| c == Col::Limiting).unwrap() + 1;
    let at = vec2((l.xs[k] + l.xs[k + 1]) * 0.5, (l.ys[2] + l.ys[3]) * 0.5);
    assert!(stoich::double_click(&mut e, &ctx, at));
    assert_eq!(e.doc.grids[0].limiting, 1);
    // The eraser removes the grid.
    let (d, _) = e.gesture(Tool::Erase, at, at, false);
    assert!(d.grids.is_empty());
}

#[test]
fn grid_round_trips_through_cdxml() {
    let mut d = steps();
    stoich::add_grid(&mut d, 1).unwrap();
    stoich::set_cell(&mut d, 0, 0, Col::Mass, Some(2.5)).unwrap();
    d.grids[0].hidden_cols.push(Col::Density);
    let xml = d.cdxml();
    assert!(xml.contains("<table") && xml.contains("BondpaperStoich"));
    let back = Doc::parse(&xml, "cdxml").unwrap();
    assert_eq!(back.grids.len(), 1);
    assert_eq!(back.grids[0].rows, d.grids[0].rows);
    assert_eq!(back.grids[0].hidden_cols, vec![Col::Density]);
    // Cell texts are not read back as captions.
    assert_eq!(back.notes.len(), d.notes.len());
    let _ = back.to_cdx();
}

#[test]
fn clean_up_reaction_emits_plus_symbols() {
    let mut d = steps();
    assert!(d.notes.iter().any(|c| c.1.trim() == "+"));
    d.cleanup_reaction(&[], &[]).unwrap();
    assert!(!d.notes.iter().any(|c| c.1.trim() == "+"));
    let plus: Vec<_> = d.symbols.iter().filter(|s| s.atom == FREE && s.kind == SymKind::Plus).collect();
    // Step 1: 2 reactants, 1 product; step 2: 1 reactant shared, 2 products.
    // Reading order: C2H4 + H2O -> EtOH <=> Et2O + H2O: two "+" signs.
    assert_eq!(plus.len(), 2);
    // The "+" sits between its molecules on the baseline.
    let y = d.arrows[0].0.y;
    assert!(plus.iter().all(|s| (s.offset.y - y).abs() < 0.5));
    // Atoms of the molecules are untouched by the symbols (no charges).
    assert!(d.atoms.iter().all(|a| a.q == 0));
    // Stable when run again.
    let once = d.clone();
    d.cleanup_reaction(&[], &[]).unwrap();
    assert_eq!(once.symbols, d.symbols);
    // CDXML writes a Plus graphic without a represented atom, and reads it
    // back as a free "+".
    let xml = d.cdxml();
    assert!(xml.contains(r#"GraphicType="Symbol" SymbolType="Plus"/>"#));
    let back = Doc::parse(&xml, "cdxml").unwrap();
    assert_eq!(back.symbols.iter().filter(|s| s.atom == FREE).count(), 2);
}

#[test]
fn n_minus_one_plus_per_side() {
    // Three reactants, two products.
    let mut d = Doc::default();
    for x in [0., 150., 300., 700., 900.] {
        let a = d.add(vec2(x, 0.), "C");
        let b = d.add(vec2(x + 48., 0.), "O");
        d.link(a, b, 1);
    }
    d.notes.push(crate::captions::Caption::plain(vec2(100., 0.), "+".into()));
    d.arrows.push(crate::arrows::Shaft::new(vec2(450., 0.), vec2(600., 0.), Kind::Forward));
    d.cleanup_reaction(&[], &[]).unwrap();
    assert!(d.notes.is_empty());
    let xs: Vec<f32> = d.symbols.iter().map(|s| s.offset.x).collect();
    let mid = d.arrows[0].0.x;
    assert_eq!(xs.iter().filter(|&&x| x < mid).count(), 2);
    assert_eq!(xs.iter().filter(|&&x| x > mid).count(), 1);
}

#[test]
fn free_plus_selects_moves_copies_and_deletes() {
    let mut e = Editor::default();
    e.doc.symbols.push(crate::symbols::free_plus(vec2(100., 50.)));
    // Click selects, drag moves.
    let (d, s) = e.gesture(Tool::Select, vec2(100., 50.), vec2(100., 50.), false);
    assert_eq!(s.symbols, vec![0]);
    e.selection = s;
    e.change(d);
    let (d, s) = e.select_drag(vec2(100., 50.), vec2(130., 60.), false);
    e.selection = s;
    e.change(d);
    assert_eq!(e.doc.symbols[0].offset, vec2(130., 60.));
    // It is part of the drawing bounds and the SVG.
    let (lo, hi) = e.doc.bounds();
    assert!(lo.x < 130. && hi.x > 130.);
    assert!(e.doc.svg(false).contains("path") || e.doc.svg(false).contains("line"));
    // Marquee and Select All include it; copy/paste duplicates it.
    let m = crate::selection::Selection::marquee(&e.doc, eframe::egui::Rect::from_min_max([120., 50.].into(), [140., 70.].into()));
    assert_eq!(m.symbols, vec![0]);
    e.select_all();
    e.copy();
    e.paste();
    assert_eq!(e.doc.symbols.len(), 2);
    assert_eq!(e.doc.symbols[1].offset, vec2(162., 92.));
    // Deleting an atom never renumbers a free symbol.
    e.doc.add(V::ZERO, "C");
    e.doc.remove(vec![0]);
    assert!(e.doc.symbols.iter().all(|s| s.atom == FREE));
    e.select_all();
    e.delete();
    assert!(e.doc.symbols.is_empty());
}

fn ethyl_acetate() -> (Doc, usize) {
    // CH3-C(=O)-O-CH2-CH3, drawn left to right.
    let mut d = Doc::default();
    let c1 = d.add(vec2(0., 0.), "C");
    let c2 = d.add(vec2(42., -24.), "C");
    let o1 = d.add(vec2(42., -72.), "O");
    let o2 = d.add(vec2(84., 0.), "O");
    let c3 = d.add(vec2(126., -24.), "C");
    let c4 = d.add(vec2(168., 0.), "C");
    d.link(c1, c2, 1);
    d.link(c2, o1, 2);
    d.link(c2, o2, 1);
    d.link(o2, c3, 1);
    d.link(c3, c4, 1);
    (d, 3)
}

#[test]
fn retrosynthesis_of_ethyl_acetate() {
    let (d, _) = ethyl_acetate();
    let mut e = Editor {
        doc: d,
        ..Default::default()
    };
    // Drag across the ester C(=O)-O bond.
    let (d, ids) = e.gesture(Tool::SynthCut(true), vec2(63., -40.), vec2(63., 10.), false);
    e.change(d);
    let d = &e.doc;
    assert_eq!(d.arrows.len(), 1);
    assert_eq!(d.arrows[0].2, Kind::Retro);
    assert_eq!(ids.atoms.len(), 7, "two fragments, the acyl one capped with OH");
    // Product unchanged in place, then acetic acid + ethanol.
    let (groups, left) = d.step_groups(0).unwrap();
    assert_eq!(left, 2, "precursors are the reactants of a retro step");
    let mut formulas: Vec<String> = groups[..left].iter().map(|g| d.subset(g).analyze().formula()).collect();
    formulas.sort();
    assert_eq!(formulas, ["C2H4O2", "C2H6O"]);
    assert_eq!(d.subset(&groups[left]).analyze().formula(), "C4H8O2");
    assert_eq!(groups[left], vec![0, 1, 2, 3, 4, 5]);
    assert_eq!(d.symbols.iter().filter(|s| s.atom == FREE).count(), 1);
    // The arrow points from the product to the fragments.
    let p = crate::reaction_layout::molecule_box(d, &groups[left]);
    assert!(d.arrows[0].0.x > p.right() && d.arrows[0].1.x > d.arrows[0].0.x);
    for g in &groups[..left] {
        assert!(crate::reaction_layout::molecule_box(d, g).left() > d.arrows[0].1.x);
    }
}

#[test]
fn synthesis_puts_fragments_before_the_product() {
    let (d, _) = ethyl_acetate();
    let mut e = Editor {
        doc: d,
        ..Default::default()
    };
    let (d, _) = e.gesture(Tool::SynthCut(false), vec2(63., -40.), vec2(63., 10.), false);
    e.change(d);
    let d = &e.doc;
    assert_eq!(d.arrows[0].2, Kind::Forward);
    // The sides are recognised (water is the missing by-product).
    assert!(d.step_groups(0).is_ok());
    let (groups, left) = d.step_groups(0).unwrap();
    assert_eq!(left, 2);
    assert_eq!(groups[left], vec![0, 1, 2, 3, 4, 5]);
    let product = crate::reaction_layout::molecule_box(d, &groups[left]);
    assert!(product.left() > d.arrows[0].1.x);
}

#[test]
fn mass_fragmentation_hotkey_and_palette() {
    let gs = crate::palette::groups();
    let g = gs.iter().find(|g| g.id == "fragment").unwrap();
    assert_eq!(g.choices.len(), 3);
    assert_eq!(Tool::MassFrag.hint(), "(K)");
    assert!(matches!(
        crate::hotkeys::tool_mode("MASSFRAGMENTATION"),
        Some(crate::hotkeys::ToolMode::Tool(Tool::MassFrag))
    ));
}

#[test]
fn chemical_properties_report_and_rows() {
    let mut e = Editor {
        doc: Doc::from_smiles("CCO").unwrap(),
        ..Default::default()
    };
    let p = crate::chemprops::chem_props(&e.doc).unwrap();
    let rows = p.rows();
    let get = |k: &str| rows.iter().find(|r| r.0 == k).map(|r| r.1.clone()).unwrap();
    assert!(get("Boiling point (Joback)").starts_with("337.3 K"));
    assert!(get("Melting point (Joback)").starts_with("173.1 K"));
    assert!(get("LogS (ESOL)").contains("mol/L"));
    // R5-6: pKa is now estimated by functional class (was "not available").
    assert_eq!(get("pKa, most acidic site"), "≈ 16.0 (alcohol, estimate)");
    e.properties_report(&p);
    let c = e.doc.notes.last().unwrap();
    assert!(c.1.contains("Formula: C2H6O") && c.1.contains("Boiling point (Joback): 337.3 K"));
    assert_eq!(c.1.lines().count(), rows.len());
}


#[test]
fn arrow_context_and_toolbar_offer_the_grid() {
    let mut e = Editor {
        doc: steps(),
        ..Default::default()
    };
    let at = (e.doc.arrows[0].0 + e.doc.arrows[0].1) * 0.5;
    let t = e.context_press(at);
    let names = |items: &[crate::menus::Item]| -> Vec<String> {
        items
            .iter()
            .map(|i| match i {
                crate::menus::Item::Cmd(c) => crate::commands::label(*c).to_string(),
                crate::menus::Item::Act { text, .. } => text.clone(),
                _ => String::new(),
            })
            .collect()
    };
    let items = crate::menus::context_layout(&e, t, at);
    assert!(names(&items).iter().any(|x| x == "Analyze Stoichiometry"));
    e.exec(Cmd::AnalyzeStoichiometry, &Context::default());
    assert_eq!(e.doc.grids.len(), 1);
    let items = crate::menus::context_layout(&e, t, at);
    assert!(names(&items).iter().any(|x| x == "Delete Stoichiometry Grid"));
    // Structure menu and toolbar.
    let menu = crate::menus::menu_layout(&e, crate::commands::Menu::Structure);
    assert!(names(&menu).iter().any(|x| x == "Analyze Stoichiometry"));
    assert!(crate::toolbars::Toolbar::Structure
        .buttons()
        .iter()
        .any(|b| b.0 == Cmd::AnalyzeStoichiometry));
}
