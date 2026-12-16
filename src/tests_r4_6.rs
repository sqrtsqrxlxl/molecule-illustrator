//! R4-6: tables, Attach Data, Annotate, Position… and document annotations.
use crate::{
    annotate::{AnnotAct, DataAttachment, Linked, Place, PosTarget, Subject},
    captions::Justify,
    context_menu::Target,
    editor::{Editor, Tool},
    menus::{flat_acts, Act},
    model::Doc,
    table::{Borders, Edge, Table, TableAct, PAD},
};
use eframe::egui::{vec2, Context, Vec2};

fn benzene() -> Editor {
    let mut e = Editor::default();
    let mut d = e.doc.clone();
    d.ring(vec2(0., 0.), 6, true);
    e.change(d);
    e
}
fn table_3x2(e: &mut Editor) {
    e.insert_table(vec2(200., 0.), 3, 2);
    let words = [["Entry", "Yield"], ["1a", "92 %"], ["1b (long name)", "7"]];
    let mut d = e.doc.clone();
    let t = d.tables.last_mut().unwrap();
    for (r, row) in words.iter().enumerate() {
        for (c, w) in row.iter().enumerate() {
            t.cell_mut(r, c).replace_text(w.to_string())
        }
    }
    e.change(d);
}

#[test]
fn table_tool_drag_click_and_cell_editing() {
    let mut e = Editor { tool: Tool::Table, ..Default::default() };
    let (p, q) = (vec2(10., 10.), vec2(170., 70.));
    let (d, _) = e.gesture(Tool::Table, p, q, false);
    e.change(d);
    assert_eq!(e.doc.tables.len(), 1);
    let t = &e.doc.tables[0];
    assert_eq!((t.nrows(), t.ncols()), (2, 2));
    assert_eq!(t.p, p);
    assert_eq!(t.size(), q - p);
    assert_eq!(e.menu_text(crate::commands::Cmd::Undo), "Undo Table");
    // A click is no gesture: on empty canvas it opens Insert Table, inside
    // a table it edits the clicked cell.
    let (d, _) = e.gesture(Tool::Table, vec2(400., 0.), vec2(400., 0.), false);
    assert_eq!(d, e.doc);
    assert!(crate::table::release(&mut e, vec2(400., 0.), vec2(400., 0.)));
    assert_eq!(e.tables_ui.insert, Some((vec2(400., 0.), 3, 3)));
    e.tables_ui.insert = None;
    e.insert_table(vec2(400., 0.), 4, 5);
    assert_eq!((e.doc.tables[1].nrows(), e.doc.tables[1].ncols()), (4, 5));
    let inside = p + vec2(120., 45.);
    assert!(crate::table::release(&mut e, inside, inside));
    let mut edit = e.tables_ui.cell.clone().unwrap();
    assert_eq!((edit.table, edit.r, edit.c), (0, 1, 1));
    edit.text = "CH₂Cl₂".into();
    edit.bold = true;
    edit.align = Justify::Right;
    e.commit_cell(&edit);
    let cell = e.doc.tables[0].cell(1, 1);
    assert_eq!(cell.1, "CH₂Cl₂");
    assert!(cell.faces().iter().all(|f| f.flags & 1 != 0));
    assert_eq!(cell.2.align, Justify::Right);
    // A drag never starts the release path.
    assert!(!crate::table::release(&mut e, p, q));
    // Double-click with the selection tool edits a cell too.
    e.tool = Tool::Select;
    e.tables_ui.cell = None;
    assert!(crate::table::double_click(&mut e, p + vec2(5., 5.)));
    assert_eq!(e.tables_ui.cell.as_ref().map(|c| (c.r, c.c)), Some((0, 0)));
}

#[test]
fn table_round_trips_through_cdxml_and_cdx() {
    let mut e = Editor::default();
    table_3x2(&mut e);
    let mut d = e.doc.clone();
    d.tables[0].borders = Borders::from_code("tblrh");
    d.tables[0].cell_mut(0, 1).2.align = Justify::Center;
    d.tables[0].cols[1] = 90.;
    let back = Doc::parse(&d.cdxml(), "cdxml").unwrap();
    assert_eq!(back.tables.len(), 1);
    assert!(back.notes.is_empty(), "cells are not loose captions");
    let (a, b) = (&d.tables[0], &back.tables[0]);
    assert_eq!((b.nrows(), b.ncols()), (3, 2));
    for r in 0..3 {
        for c in 0..2 {
            assert_eq!(a.text(r, c), b.text(r, c));
        }
    }
    assert_eq!(b.borders, a.borders);
    assert_eq!(b.cell(0, 1).2.align, Justify::Center);
    for (x, y) in a.cols.iter().zip(&b.cols).chain(a.rows.iter().zip(&b.rows)) {
        assert!((x - y).abs() < 0.01, "{x} {y}");
    }
    let cdx = Doc::from_cdx(&d.to_cdx().unwrap()).unwrap();
    assert_eq!(cdx.tables[0].text(2, 0), "1b (long name)");
    // Vector export and bounds include the table.
    let svg = d.svg(false);
    assert!(svg.contains("Yield") && svg.contains("92 %"));
    let (lo, hi) = d.bounds();
    assert!(lo.x <= 200. && hi.x >= 200. + a.size().x - 0.01);
    // .bond keeps it.
    let json = serde_json::to_string(&d).unwrap();
    assert_eq!(Doc::parse(&json, "bond").unwrap().tables, d.tables);
}

#[test]
fn size_to_fit_and_context_actions() {
    let mut e = Editor::default();
    table_3x2(&mut e);
    let at = |e: &Editor, r: usize, c: usize| e.doc.tables[0].cell_rect(r, c).center().to_vec2();
    let p = at(&e, 1, 0);
    e.table_act(p, TableAct::SizeToFit);
    let t = &e.doc.tables[0];
    let style = e.doc.style;
    for c in 0..t.ncols() {
        let widest = (0..t.nrows()).map(|r| t.content(r, c, style).x).fold(0., f32::max);
        assert!(t.cols[c] >= widest + 2., "column {c}: {} < {widest} + 2", t.cols[c]);
        assert!(t.cols[c] <= widest + 2. * PAD + 0.01);
    }
    assert_eq!(e.menu_text(crate::commands::Cmd::Undo), "Undo Size To Fit");
    // Every placed cell lies inside its cell.
    for r in 0..t.nrows() {
        for c in 0..t.ncols() {
            let b = t.placed(r, c, style).layout(style).0;
            assert!(t.cell_rect(r, c).expand(0.5).contains_rect(b), "cell {r},{c}");
        }
    }
    let p = at(&e, 1, 0);
    e.table_act(p, TableAct::AddRowAfter);
    assert_eq!(e.doc.tables[0].nrows(), 4);
    assert_eq!(e.doc.tables[0].text(2, 0), "");
    assert_eq!(e.doc.tables[0].text(3, 0), "1b (long name)");
    e.table_act(at(&e, 0, 0), TableAct::AddColBefore);
    assert_eq!(e.doc.tables[0].ncols(), 3);
    assert_eq!(e.doc.tables[0].text(0, 1), "Entry");
    e.table_act(at(&e, 0, 0), TableAct::DeleteCol);
    e.table_act(at(&e, 2, 0), TableAct::DeleteRow);
    assert_eq!((e.doc.tables[0].nrows(), e.doc.tables[0].ncols()), (3, 2));
    assert_eq!(e.doc.tables[0].text(2, 1), "7");
    e.table_act(at(&e, 0, 0), TableAct::Align(Justify::Right));
    assert!(e.doc.tables[0].cells.iter().all(|c| c.2.align == Justify::Right));
    e.table_act(at(&e, 0, 0), TableAct::Borders);
    assert_eq!(e.tables_ui.borders, Some((0, Borders::default())));
    e.set_table_borders(0, Borders::from_code("tb"));
    assert_eq!(e.doc.tables[0].borders.code(), "tb");
    let lines = e.doc.tables[0].marks(style).iter().filter(|m| matches!(m, crate::render::Mark::Path(..))).count();
    assert_eq!(lines, 2);
    e.table_act(at(&e, 0, 0), TableAct::Clear);
    assert!(e.doc.tables[0].cells.iter().all(|c| c.1.is_empty()));
    // The context menu offers the table actions and Annotate….
    let p = at(&e, 0, 0);
    assert_eq!(crate::context_menu::target_at(&e.doc, p, 1.), Target::Table);
    let items = crate::menus::context_layout(&e, Target::Table, p);
    let names: Vec<String> = flat_acts(&items).into_iter().map(|a| a.0).collect();
    for want in [
        "Borders…",
        "Add Row Before",
        "Add Row After",
        "Add Column Before",
        "Add Column After",
        "Delete Row",
        "Delete Column",
        "Clear Contents",
        "Size To Fit Contents",
        "Left",
        "Center",
        "Right",
        "Annotate…",
    ] {
        assert!(names.iter().any(|n| n == want), "{want} in {names:?}");
    }
    e.act(Act::Annot(AnnotAct::Table(p, TableAct::Delete)), &Context::default());
    assert!(e.doc.tables.is_empty());
}

#[test]
fn border_drags_resize_and_scale() {
    let mut t = Table::new(vec2(0., 0.), 2, 3);
    t.cols = vec![10., 20., 30.];
    // Inner line: the column before it changes, the table grows.
    assert_eq!(t.edge_at(vec2(30.5, 10.), 2.), Some(Edge::Col(2)));
    t.drag_edge(Edge::Col(2), vec2(6., 0.));
    assert_eq!(t.cols, vec![10., 26., 30.]);
    // Left border: all columns scale, the right edge stays.
    let right = t.rect().right();
    t.drag_edge(Edge::Col(0), vec2(20., 0.));
    assert!((t.rect().right() - right).abs() < 1e-3);
    assert!((t.cols[0] / t.cols[2] - 10. / 30.).abs() < 1e-3);
    assert!((t.size().x - 46.).abs() < 1e-3);
    // Top border scales rows.
    let bottom = t.rect().bottom();
    t.drag_edge(Edge::Row(0), vec2(0., -22.));
    assert!((t.rect().bottom() - bottom).abs() < 1e-3);
    assert!((t.rows[0] - t.rows[1]).abs() < 1e-3 && (t.size().y - 66.).abs() < 1e-3);
    // Selection-tool drags: border resize, inside move.
    let mut e = Editor::default();
    e.insert_table(vec2(0., 0.), 2, 2);
    let (d, _) = crate::annotate::drag(&e, vec2(64., 10.), vec2(84., 10.)).unwrap();
    assert_eq!(d.tables[0].cols, vec![84., 64.]);
    let (d, _) = crate::annotate::drag(&e, vec2(30., 10.), vec2(50., 30.)).unwrap();
    assert_eq!(d.tables[0].p, vec2(20., 20.));
    assert!(crate::annotate::drag(&e, vec2(500., 500.), vec2(510., 510.)).is_none());
    // The eraser removes a table.
    e.tool = Tool::Erase;
    let (d, _) = e.gesture(Tool::Erase, vec2(10., 10.), vec2(10., 10.), false);
    assert!(d.tables.is_empty());
}

fn mp(e: &mut Editor) -> usize {
    let atoms: Vec<usize> = (0..e.doc.atoms.len()).collect();
    e.attach_data(
        None,
        DataAttachment {
            atoms,
            field: "MP".into(),
            operator: "=".into(),
            value: "120 °C".into(),
            ..Default::default()
        },
    )
    .unwrap()
}

#[test]
fn attached_data_survives_mol_and_cdxml() {
    let mut e = benzene();
    let k = mp(&mut e);
    assert_eq!(e.doc.data_attachments[k].display(), "MP = 120 °C");
    let svg = e.doc.svg(false);
    assert!(svg.contains("MP = 120 °C"));
    let mol = e.doc.to_mol().unwrap();
    assert!(mol.contains("M  STY  1   1 DAT"), "{mol}");
    assert!(mol.contains("M  SED   1 120 °C"), "{mol}");
    assert!(mol.lines().any(|l| l.starts_with("M  SDT   1 MP ")));
    let back = Doc::parse(&mol, "mol").unwrap();
    assert_eq!(back.atoms.len(), 6);
    assert_eq!(back.data_attachments.len(), 1);
    let x = &back.data_attachments[0];
    assert_eq!((x.field.as_str(), x.operator.as_str(), x.value.as_str()), ("MP", "=", "120 °C"));
    assert_eq!(x.atoms, (0..6).collect::<Vec<_>>());
    assert_eq!(x.display(), "MP = 120 °C");
    // Positioned data, a tag and long values keep their parts.
    let mut d = e.doc.clone();
    d.data_attachments[0].place = Place::Offset(vec2(64., -32.));
    d.data_attachments[0].tag = "*".into();
    d.data_attachments.push(DataAttachment {
        atoms: vec![0],
        field: "Comment".into(),
        value: "x".repeat(150),
        place: Place::Absolute(vec2(320., 96.)),
        ..Default::default()
    });
    let back = Doc::parse(&d.to_mol().unwrap(), "mol").unwrap();
    assert_eq!(back.data_attachments[0].place, Place::Offset(vec2(64., -32.)));
    assert_eq!(back.data_attachments[0].tag, "*");
    assert_eq!(back.data_attachments[1].value.len(), 150);
    assert_eq!(back.data_attachments[1].place, Place::Absolute(vec2(320., 96.)));
    assert_eq!(back.data_attachments[1].operator, "");
    // CDXML object tags (and CDX).
    let x = Doc::parse(&d.cdxml(), "cdxml").unwrap();
    assert!(x.notes.is_empty(), "the display text is not a loose caption");
    assert_eq!(x.data_attachments.len(), 2);
    assert_eq!(x.data_attachments[0].display(), "*  MP = 120 °C");
    assert_eq!(x.data_attachments[0].atoms.len(), 6);
    assert!((x.data_attachments[0].place == Place::Offset(vec2(64., -32.))));
    let cdx = Doc::from_cdx(&d.to_cdx().unwrap()).unwrap();
    assert_eq!(cdx.data_attachments[1].value.len(), 150);
}

#[test]
fn attached_data_follows_atoms_and_menus() {
    let mut e = benzene();
    let k = mp(&mut e);
    let before = crate::annotate::data_caption(&e.doc, k).unwrap().0;
    // Moving the molecule moves the data.
    e.selection = crate::selection::Selection::all(&e.doc);
    e.nudge(vec2(10., 5.));
    let after = crate::annotate::data_caption(&e.doc, k).unwrap().0;
    assert!((after - before - vec2(10., 5.)).length() < 1e-3);
    // Right-click on the data caption.
    assert_eq!(crate::context_menu::target_at(&e.doc, after, 1.), Target::Data(k));
    let items = crate::menus::context_layout(&e, Target::Data(k), after);
    let acts = flat_acts(&items);
    for want in ["Edit Attached Data…", "Select Linked Objects", "Position…", "Delete Attached Data"] {
        assert!(acts.iter().any(|a| a.0 == want), "{want}");
    }
    e.selection = Default::default();
    e.act(Act::Annot(AnnotAct::SelectLinked(Linked::Data(k))), &Context::default());
    assert_eq!(e.selection.atoms, (0..6).collect::<Vec<_>>());
    e.annot_act(AnnotAct::EditData(k));
    assert_eq!(e.annot.data.as_ref().unwrap().index, Some(k));
    // Dragging the caption makes it an offset.
    let (d, _) = crate::annotate::drag(&e, after, after + vec2(0., 20.)).unwrap();
    let Place::Offset(v) = d.data_attachments[k].place else { panic!() };
    assert!((crate::annotate::data_caption(&d, k).unwrap().0 - after - vec2(0., 20.)).length() < 1e-3, "{v:?}");
    // Object ▸ Attach Data… needs selected atoms.
    let object = crate::menus::menu_layout(&e, crate::commands::Menu::Object);
    let attach = flat_acts(&object).into_iter().find(|a| a.0 == "Attach Data…").unwrap();
    assert!(attach.2);
    e.selection = Default::default();
    let object = crate::menus::menu_layout(&e, crate::commands::Menu::Object);
    assert!(!flat_acts(&object).into_iter().find(|a| a.0 == "Attach Data…").unwrap().2);
    // Deleting atoms renumbers; deleting all of them drops the data.
    let mut d = e.doc.clone();
    d.data_attachments.push(DataAttachment { atoms: vec![4, 5], field: "pKa".into(), value: "4.2".into(), ..Default::default() });
    e.change(d);
    let mut d = e.doc.clone();
    d.remove(vec![0]);
    e.change(d);
    assert_eq!(e.doc.data_attachments[1].atoms, vec![3, 4]);
    e.delete_data(0);
    assert_eq!(e.doc.data_attachments.len(), 1);
    let mut d = e.doc.clone();
    d.remove(vec![3, 4]);
    e.change(d);
    assert!(e.doc.data_attachments.is_empty());
}

#[test]
fn annotations_on_objects_and_document() {
    let mut e = benzene();
    let mut d = e.doc.clone();
    d.notes.push(crate::captions::Caption::plain(vec2(0., 80.), "Scheme 1".into()));
    e.change(d);
    e.open_annotate(Subject::Atom(2));
    let rows = &e.annot.annotate.as_ref().unwrap().rows;
    assert_eq!(rows.iter().map(|r| r.0.as_str()).collect::<Vec<_>>(), ["Name", "Description", "Type", "Other Info"]);
    e.annotate(Subject::Atom(2), vec![("Name".into(), "C3".into()), ("Description".into(), String::new()), ("Batch".into(), "B-7".into())]);
    assert_eq!(e.doc.annotations_of(Subject::Atom(2)), &[("Name".into(), "C3".into()), ("Batch".into(), "B-7".into())]);
    assert_eq!(e.menu_text(crate::commands::Cmd::Undo), "Undo Annotate");
    let b = &e.doc.bonds[0];
    let bond = Subject::Bond(b.0.min(b.1), b.0.max(b.1));
    e.annotate(bond, vec![("Type".into(), "aromatic".into())]);
    e.annotate(Subject::Note(0), vec![("Other Info".into(), "draft".into())]);
    e.annotate(Subject::Document, vec![("Name".into(), "Benzene sheet".into()), ("Description".into(), "Six-ring <test> & \"quotes\"".into())]);
    for d in [Doc::parse(&e.doc.cdxml(), "cdxml").unwrap(), Doc::from_cdx(&e.doc.to_cdx().unwrap()).unwrap()] {
        // The reader numbers atoms in file order: compare by kind.
        for s in [Subject::Note(0), Subject::Document] {
            assert_eq!(d.annotations_of(s), e.doc.annotations_of(s), "{s:?}");
        }
        let atom = d.annotations.iter().find(|a| matches!(a.subject, Subject::Atom(_))).unwrap();
        assert_eq!(atom.entries, e.doc.annotations_of(Subject::Atom(2)));
        let b = d.annotations.iter().find(|a| matches!(a.subject, Subject::Bond(..))).unwrap();
        assert_eq!(b.entries, e.doc.annotations_of(bond));
    }
    assert_eq!(crate::annotate::tooltip_of(&e.doc), Some("Six-ring <test> & \"quotes\""));
    // Deleting atoms and captions keeps the annotations on their objects.
    let mut d = e.doc.clone();
    crate::groups::remove_object(&mut d, crate::groups::Kind::Note, 0);
    d.remove(vec![0]);
    e.change(d);
    assert!(e.doc.annotations_of(Subject::Note(0)).is_empty());
    assert_eq!(e.doc.annotations_of(Subject::Atom(1))[0].1, "C3");
    // Menu entries.
    let file = crate::menus::menu_layout(&e, crate::commands::Menu::File);
    assert!(flat_acts(&file).iter().any(|a| a.0 == "Document Annotations…"));
    let canvas = crate::menus::context_layout(&e, Target::Canvas, Vec2::ZERO);
    assert!(flat_acts(&canvas).iter().any(|a| a.1 == Act::Annot(AnnotAct::Annotate(Subject::Document))));
    for t in [Target::Atom(0), Target::Bond(0)] {
        let items = crate::menus::context_layout(&e, t, Vec2::ZERO);
        let names: Vec<String> = flat_acts(&items).into_iter().map(|a| a.0).collect();
        assert!(names.contains(&"Annotate…".to_string()) && names.contains(&"Attach Data…".to_string()), "{t:?}");
    }
    e.selection = crate::selection::Selection { atoms: vec![1], ..Default::default() };
    let object = crate::menus::menu_layout(&e, crate::commands::Menu::Object);
    assert!(flat_acts(&object).into_iter().find(|a| a.0 == "Annotate…").unwrap().2);
    e.annot_act(AnnotAct::AnnotateSelection);
    assert_eq!(e.annot.annotate.as_ref().unwrap().subject, Subject::Atom(1));
    // Copy and paste carry atom annotations.
    e.selection = crate::selection::Selection::all(&e.doc);
    let n = e.doc.atoms.len();
    e.copy();
    e.paste();
    assert_eq!(e.doc.annotations_of(Subject::Atom(n + 1))[0].1, "C3");
}

#[test]
fn position_dialog_moves_data_captions_and_numbers() {
    let mut e = benzene();
    let k = mp(&mut e);
    let anchor = crate::annotate::data_anchor(&e.doc, k).unwrap();
    e.set_position(PosTarget::Data(k), Place::Angle { deg: 90., dist: 50. });
    let at = crate::annotate::data_caption(&e.doc, k).unwrap().0;
    assert!((at - (anchor + vec2(0., -50.))).length() < 1e-3);
    e.set_position(PosTarget::Data(k), Place::Absolute(vec2(300., 300.)));
    e.selection = crate::selection::Selection::all(&e.doc);
    e.nudge(vec2(10., 0.));
    assert_eq!(crate::annotate::data_caption(&e.doc, k).unwrap().0, vec2(300., 300.), "absolute stays");
    e.open_position(PosTarget::Data(k));
    assert_eq!(e.annot.position.as_ref().unwrap().mode, 3);
    // A linked caption: offset from its molecule; Select Linked Objects.
    e.selection = Default::default();
    e.toggle_analysis(crate::linked::Prop::Formula);
    let i = e.doc.notes.len() - 1;
    let center = crate::annotate::position_of(&e.doc, PosTarget::Caption(i)).unwrap().1.unwrap();
    e.set_position(PosTarget::Caption(i), Place::Offset(vec2(0., 70.)));
    assert!((e.doc.notes[i].0 - center - vec2(0., 70.)).length() < 1e-3);
    e.selection = crate::selection::Selection::all(&e.doc);
    e.nudge(vec2(0., 10.));
    assert!((e.doc.notes[i].0 - center - vec2(0., 80.)).length() < 1e-3, "keeps following");
    e.select_linked(Linked::Caption(i));
    assert_eq!(e.selection.atoms.len(), 6);
    assert_eq!(e.selection.notes, vec![i]);
    let items = crate::menus::context_layout(&e, Target::Caption(i), Vec2::ZERO);
    assert!(flat_acts(&items).iter().any(|a| a.0 == "Select Linked Objects" && a.2));
    // An atom number indicator.
    e.toggle_atom_number(0);
    e.set_position(PosTarget::AtomNumber(0), Place::Angle { deg: 0., dist: 20. });
    assert!((e.doc.atoms[0].number.offset.unwrap() - vec2(20., 0.)).length() < 1e-3);
    let items = crate::menus::context_layout(&e, Target::Atom(0), Vec2::ZERO);
    assert!(flat_acts(&items).iter().any(|a| a.1 == Act::Annot(AnnotAct::Position(PosTarget::AtomNumber(0)))));
}

#[test]
fn old_documents_and_palette() {
    let old: Doc = serde_json::from_str(r#"{"atoms":[],"bonds":[],"notes":[],"arrows":[]}"#).unwrap();
    assert!(old.tables.is_empty() && old.annotations.is_empty() && old.data_attachments.is_empty());
    let json = serde_json::to_string(&old).unwrap();
    assert!(!json.contains("tables") && !json.contains("annotations") && !json.contains("data_attachments"));
    let gs = crate::palette::groups();
    assert!(gs.iter().any(|g| g.choices.contains(&crate::palette::Choice::Tool(Tool::Table))));
    assert_eq!(crate::commands::tool_action(Tool::Table), "Table");
    // Invalid tables are refused on load.
    let bad = r#"{"atoms":[],"bonds":[],"notes":[],"arrows":[],"tables":[{"cols":[10.0],"rows":[10.0],"cells":[]}]}"#;
    assert!(Doc::parse(bad, "bond").is_err());
}

/// Round-4 integration: a table, a stoichiometry grid (R4-2) and a gel
/// (R4-7) are all `<table>`-like page objects; each must come back as its
/// own kind, once, through CDXML and CDX.
#[test]
fn tables_grids_and_gels_stay_apart_in_exchange() {
    let text = std::fs::read_to_string(concat!(env!("CARGO_MANIFEST_DIR"), "/examples/steps.bond")).unwrap();
    let mut e = Editor::default();
    e.change(Doc::parse(&text, "bond").unwrap());
    let mut d = e.doc.clone();
    crate::stoich::add_grid(&mut d, 1).unwrap();
    e.change(d);
    table_3x2(&mut e);
    e.insert_gel(2);
    let d = e.doc.clone();
    assert_eq!((d.grids.len(), d.tables.len(), d.gels.len()), (1, 1, 1));
    for back in [Doc::parse(&d.cdxml(), "cdxml").unwrap(), Doc::from_cdx(&d.to_cdx().unwrap()).unwrap()] {
        assert_eq!((back.grids.len(), back.tables.len(), back.gels.len()), (1, 1, 1));
        assert_eq!(back.notes.len(), d.notes.len(), "grid and table cells are not loose captions");
        assert_eq!(back.tables[0].text(0, 0), "Entry");
    }
}
