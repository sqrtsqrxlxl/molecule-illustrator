//! R15-4: drag and drop of selections.
//!
//! - A system drag offers the formats of Copy (embedded object when
//!   registered, CDXML, CDX, molfile, EMF, DIB, PNG) plus the private drag
//!   token; the data object really holds them.
//! - The drop target takes Bondpaper drags as moves (Ctrl: copy), other
//!   programs' CDX/CDXML as copies, files as files, and refuses pictures
//!   without a structure; the structure lands at the drop point.
//! - Between tabs: a selection dragged onto another tab moves there (Ctrl
//!   copies), with one undo step on each side; resting on the tab opens it
//!   and the selection drops where the button is released.
use crate::clipboard::{self, Incoming};
use crate::dragdrop::{self, DropContent, Dropped, Effect, Kinds, Offered};
use crate::editor::{Editor, Tool};
use crate::model::Doc;
use crate::selection::Selection;
use crate::workspace::Workspace;
use eframe::egui::*;
use emath::Vec2 as V;
use std::path::PathBuf;

fn aspirin() -> Doc {
    Doc::from_smiles("CC(=O)Oc1ccccc1C(=O)O").unwrap()
}
fn center(d: &Doc) -> V {
    let n = d.atoms.len() as f32;
    d.atoms.iter().fold(V::ZERO, |s, a| s + a.p) / n
}
/// An editor whose canvas is (0,0)-(800,600) with this pan and zoom.
fn viewed(pan: V, zoom: f32) -> Editor {
    let view = Some((Rect::from_min_size(Pos2::ZERO, vec2(800., 600.)), pan, zoom));
    Editor { dnd: dragdrop::DragState { view, leaving: None }, ..Default::default() }
}
fn bounds_mid(d: &Doc) -> V {
    let (lo, hi) = d.drawing_bounds();
    (lo + hi) * 0.5
}

#[test]
fn a_system_drag_offers_the_formats_of_copy_plus_the_drag_token() {
    let p = clipboard::payload(&aspirin(), true, true);
    let plain = dragdrop::offered_formats(&p, false);
    let mut want = clipboard::formats(&p);
    want.push(dragdrop::DRAG_FORMAT);
    assert_eq!(plain, want);
    // R16-2: no plain text by default (ChemDraw puts none on the clipboard).
    for f in [clipboard::CDX_FORMAT, clipboard::MOL_FORMAT, clipboard::EMF_FORMAT, clipboard::MFPICT_FORMAT, clipboard::PNG_FORMAT] {
        assert!(plain.contains(&f), "{f} missing from {plain:?}")
    }
    assert!(!plain.contains(&clipboard::TEXT_FORMAT));
    let embedded = dragdrop::offered_formats(&p, true);
    assert_eq!(&embedded[..2], &["Embed Source", "Object Descriptor"]);
    assert_eq!(&embedded[2..], &plain[..]);
    // A drawing with no picture (no EMF) cannot be an embedded object.
    let bare = clipboard::payload(&aspirin(), true, false);
    assert!(!dragdrop::offered_formats(&bare, true).contains(&"Embed Source"));
}

#[test]
fn drag_tokens_name_the_process_and_drag() {
    let t = dragdrop::token(42);
    assert_eq!(dragdrop::parse_token(&t), Some((std::process::id(), 42)));
    assert_eq!(dragdrop::parse_token(&format!("{t}\0\0")), Some((std::process::id(), 42)));
    for bad in ["", "Bondpaper Drag", "Bondpaper Drag 2 1 1", "Bondpaper Drag 1 x 1", "Bondpaper Drag 1 1 1 1", "Other 1 1 1"] {
        assert_eq!(dragdrop::parse_token(bad), None, "{bad}")
    }
}

#[test]
fn drop_content_is_chosen_in_order() {
    let d = aspirin();
    let cdx = d.to_cdx().unwrap();
    let files = Offered { files: vec![PathBuf::from("a.cdxml")], cdx: Some(cdx.clone()), ..Default::default() };
    assert_eq!(dragdrop::choose(&files), Some(DropContent::Files(vec![PathBuf::from("a.cdxml")])));
    // ChemDraw: CDX, copied, rescaled.
    let chemdraw = Offered { cdx: Some(cdx.clone()), text: Some(d.cdxml()), ..Default::default() };
    assert_eq!(
        dragdrop::choose(&chemdraw),
        Some(DropContent::Drawing { ours: None, bondpaper: false, data: Some(Incoming::Cdx(cdx.clone())) })
    );
    // A drag of this process names its drag; another process's only its data.
    let ours = Offered { token: Some(dragdrop::token(7)), cdx: Some(cdx.clone()), ..Default::default() };
    assert_eq!(
        dragdrop::choose(&ours),
        Some(DropContent::Drawing { ours: Some(7), bondpaper: true, data: Some(Incoming::Cdx(cdx.clone())) })
    );
    let other = Offered { token: Some(format!("{} 1 {} 7", dragdrop::DRAG_FORMAT, std::process::id().wrapping_add(1))), cdx: Some(cdx), ..Default::default() };
    assert!(matches!(dragdrop::choose(&other), Some(DropContent::Drawing { ours: None, bondpaper: true, .. })));
    // CDXML text, a molfile, nothing.
    let text = Offered { text: Some(d.cdxml()), ..Default::default() };
    assert!(matches!(dragdrop::choose(&text), Some(DropContent::Drawing { data: Some(Incoming::Text(t)), .. }) if t.contains("<CDXML")));
    let mol = Offered { mol: Some(clipboard::mdlct(&d.to_mol().unwrap())), ..Default::default() };
    assert!(matches!(dragdrop::choose(&mol), Some(DropContent::Drawing { data: Some(Incoming::Text(t)), .. }) if t.contains("M  END")));
    assert_eq!(dragdrop::choose(&Offered::default()), None);
    // A picture without a structure in it is not a drop.
    let picture = Offered { emf: Some(vec![1, 2, 3]), ..Default::default() };
    assert_eq!(dragdrop::choose(&picture), None);
}

#[test]
fn bondpaper_drags_move_unless_ctrl_and_everything_else_copies() {
    let ours = Kinds { token: true, structure: true, files: false };
    let chemdraw = Kinds { structure: true, ..Default::default() };
    let files = Kinds { files: true, ..Default::default() };
    assert_eq!(dragdrop::effect(ours, false, true, true), Effect::Move);
    assert_eq!(dragdrop::effect(ours, true, true, true), Effect::Copy);
    assert_eq!(dragdrop::effect(ours, false, true, false), Effect::Copy);
    assert_eq!(dragdrop::effect(chemdraw, false, true, true), Effect::Copy);
    assert_eq!(dragdrop::effect(chemdraw, false, false, true), Effect::Move);
    assert_eq!(dragdrop::effect(files, false, true, true), Effect::Copy);
    assert_eq!(dragdrop::effect(Kinds::default(), false, true, true), Effect::None);
    assert_eq!(dragdrop::effect(chemdraw, false, false, false), Effect::None);
}

#[test]
fn dropped_file_lists_are_read() {
    let mut wide = vec![20u8, 0, 0, 0];
    wide.extend([0u8; 12]);
    wide.extend(1u32.to_le_bytes());
    for name in ["C:\\a b\\x.cdxml", "D:\\y.cdx"] {
        wide.extend(name.encode_utf16().chain([0]).flat_map(|u| u.to_le_bytes()))
    }
    wide.extend([0, 0]);
    assert_eq!(dragdrop::hdrop_paths(&wide), vec![PathBuf::from("C:\\a b\\x.cdxml"), PathBuf::from("D:\\y.cdx")]);
    let mut ansi = vec![20u8, 0, 0, 0];
    ansi.extend([0u8; 16]);
    ansi.extend(b"C:\\z.mol\0\0");
    assert_eq!(dragdrop::hdrop_paths(&ansi), vec![PathBuf::from("C:\\z.mol")]);
    for bad in [&[][..], &[200, 0, 0, 0][..], &[255; 30][..]] {
        let _ = dragdrop::hdrop_paths(bad);
    }
}

#[test]
fn a_dropped_chemdraw_structure_lands_at_the_drop_point_in_one_undo_step() {
    // Canvas at (0,0)-(800,600), zoom 2, panned.
    let mut e = Editor { doc: Doc::from_smiles("CCO").unwrap(), ..viewed(vec2(10., -20.), 2.) };
    let before = e.doc.clone();
    let at = pos2(600., 150.);
    let point = dragdrop::to_doc(e.dnd.view.unwrap(), at);
    assert!((point - vec2((600. - 400.) / 2. - 10., (150. - 300.) / 2. + 20.)).length() < 1e-4);
    // A ChemDraw CDXML at a different bond length is rescaled and centered.
    let mut big = aspirin();
    for a in &mut big.atoms {
        a.p = a.p * 3. + vec2(500., 500.)
    }
    let what = DropContent::Drawing { ours: None, bondpaper: false, data: Some(Incoming::Text(big.cdxml())) };
    e.drop_content(what, Some(at)).unwrap();
    assert_eq!(e.undo.len(), 1);
    assert_eq!(e.cmds.undo_names.last().map(String::as_str), Some(dragdrop::DROP_ACTION));
    let added = Selection { atoms: (before.atoms.len()..e.doc.atoms.len()).collect(), ..Default::default() };
    let piece = added.crop(&e.doc);
    assert_eq!(piece.summary().0, aspirin().summary().0);
    assert!((bounds_mid(&piece) - point).length() < 1.0, "{:?} vs {point:?}", bounds_mid(&piece));
    assert!((piece.bond_length() - before.bond_length()).abs() < 0.5);
    assert_eq!(e.selection.atoms, added.atoms);
    e.history(true);
    assert_eq!(e.doc, before);
    // Off the canvas: the middle of the view.
    let mut e2 = Editor { doc: Doc::default(), ..viewed(vec2(10., -20.), 2.) };
    let what = DropContent::Drawing { ours: None, bondpaper: false, data: Some(Incoming::Cdx(aspirin().to_cdx().unwrap())) };
    e2.drop_content(what, Some(pos2(-5., 900.))).unwrap();
    assert!((bounds_mid(&e2.doc) - vec2(-10., 20.)).length() < 1.0);
    // Text that is not a structure becomes a caption at the point.
    let mut e3 = viewed(vec2(10., -20.), 2.);
    let what = DropContent::Drawing { ours: None, bondpaper: false, data: Some(Incoming::Text("Step 2".into())) };
    e3.drop_content(what, Some(at)).unwrap();
    assert_eq!(e3.doc.notes.len(), 1);
    assert!((e3.doc.notes[0].0 - point).length() < 1e-3);
    // Nothing usable: an error, no change.
    let mut e4 = Editor::default();
    let what = DropContent::Drawing { ours: Some(u64::MAX), bondpaper: true, data: None };
    assert!(e4.drop_content(what, None).is_err());
    assert!(e4.undo.is_empty());
}

#[test]
fn a_drag_from_this_process_keeps_the_grabbed_point_under_the_pointer() {
    let piece = aspirin();
    let grab = piece.atoms[3].p;
    let seq = dragdrop::remember(&piece, grab);
    assert_eq!(dragdrop::recall(seq).map(|r| r.1), Some(grab));
    let mut e = viewed(V::ZERO, 1.);
    let at = pos2(100., 100.);
    let what = DropContent::Drawing { ours: Some(seq), bondpaper: true, data: None };
    e.drop_content(what, Some(at)).unwrap();
    assert_eq!(e.doc.atoms.len(), piece.atoms.len());
    assert!((e.doc.atoms[3].p - vec2(-300., -200.)).length() < 1e-3);
    // Same shape, no rescaling.
    assert!((e.doc.bond_length() - piece.bond_length()).abs() < 1e-3);
}

fn two_tabs() -> Workspace {
    let mut ws = Workspace::new();
    ws.tabs[0].doc = aspirin();
    ws.tabs[0].tool = Tool::Select;
    ws.tabs[0].path = Some(PathBuf::from("first.cdxml"));
    let mut second = Editor { doc: Doc::from_smiles("CCO").unwrap(), ..Default::default() };
    second.tool = Tool::Select;
    second.path = Some(PathBuf::from("second.cdxml"));
    ws.insert(second);
    ws.activate(0);
    ws
}

#[test]
fn dragging_between_tabs_moves_with_one_undo_step_on_each_side_and_ctrl_copies() {
    let mut ws = two_tabs();
    let (a0, b0) = (ws.tabs[0].doc.clone(), ws.tabs[1].doc.clone());
    let set = Selection::all(&a0);
    let grab = a0.atoms[0].p;
    let q = vec2(400., 50.);
    assert!(ws.drag_to_tab(0, 1, &set, grab, Some(q), false));
    assert!(ws.tabs[0].doc.atoms.is_empty());
    assert_eq!(ws.tabs[1].doc.atoms.len(), b0.atoms.len() + a0.atoms.len());
    assert!((ws.tabs[1].doc.atoms[b0.atoms.len()].p - q).length() < 1e-3);
    assert_eq!((ws.tabs[0].undo.len(), ws.tabs[1].undo.len()), (1, 1));
    assert_eq!(ws.tabs[0].cmds.undo_names, vec![dragdrop::MOVE_OUT_ACTION.to_string()]);
    assert_eq!(ws.tabs[1].cmds.undo_names, vec![dragdrop::DROP_ACTION.to_string()]);
    assert!(ws.tabs[1].status.contains("first.cdxml"), "{}", ws.tabs[1].status);
    ws.tabs[0].history(true);
    ws.tabs[1].history(true);
    assert_eq!((&ws.tabs[0].doc, &ws.tabs[1].doc), (&a0, &b0));
    // Ctrl: a copy; the source keeps its drawing and history.
    let mut ws = two_tabs();
    assert!(ws.drag_to_tab(0, 1, &set, grab, None, true));
    assert_eq!(ws.tabs[0].doc, a0);
    assert!(ws.tabs[0].undo.is_empty());
    assert_eq!(ws.tabs[1].undo.len(), 1);
    // Onto its own tab, or nothing selected: nothing happens.
    assert!(!ws.drag_to_tab(0, 0, &set, grab, None, false));
    assert!(!ws.drag_to_tab(0, 1, &Selection::default(), grab, None, false));
    assert!(!ws.drag_to_tab(0, 9, &set, grab, None, false));
}

/// One frame of a tab strip (two tabs at the top) and the current canvas.
fn frame(ws: &mut Workspace, ctx: &Context, events: Vec<Event>, modifiers: Modifiers, time: f64) {
    let _ = ctx.run(
        RawInput {
            screen_rect: Some(Rect::from_min_size(Pos2::ZERO, vec2(800., 600.))),
            events,
            modifiers,
            time: Some(time),
            ..Default::default()
        },
        |ctx| {
            TopBottomPanel::top("tabs").exact_height(30.).show(ctx, |_| {});
            let cur = ws.current;
            CentralPanel::default().show(ctx, |ui| ws.tabs[cur].canvas(ui));
            ws.dnd.tab_rects = vec![
                Rect::from_min_size(pos2(0., 0.), vec2(100., 24.)),
                Rect::from_min_size(pos2(110., 0.), vec2(100., 24.)),
            ];
            ws.drag_frame(ctx, None);
        },
    );
}
fn button(pos: Pos2, pressed: bool, modifiers: Modifiers) -> Vec<Event> {
    vec![
        Event::PointerMoved(pos),
        Event::PointerButton { pos, button: PointerButton::Primary, pressed, modifiers },
    ]
}
/// Window position of atom `i` of the current tab.
fn screen_of(ws: &Workspace, i: usize) -> Pos2 {
    let e = &ws.tabs[ws.current];
    let (r, pan, z) = e.dnd.view.unwrap();
    r.center() + pan * z + e.doc.atoms[i].p * z
}

#[test]
fn a_selection_dragged_onto_another_tab_moves_there_and_ctrl_copies() {
    for ctrl in [false, true] {
        let mods = if ctrl { Modifiers::CTRL } else { Modifiers::NONE };
        let mut ws = two_tabs();
        let (a0, b0) = (ws.tabs[0].doc.clone(), ws.tabs[1].doc.clone());
        ws.tabs[0].selection = Selection::all(&a0);
        let ctx = Context::default();
        frame(&mut ws, &ctx, vec![], mods, 0.0);
        let start = screen_of(&ws, 0);
        frame(&mut ws, &ctx, button(start, true, mods), mods, 0.05);
        frame(&mut ws, &ctx, vec![Event::PointerMoved(start + vec2(20., 20.))], mods, 0.1);
        assert!(ws.tabs[0].start.is_some());
        let tab = pos2(160., 12.);
        frame(&mut ws, &ctx, vec![Event::PointerMoved(tab)], mods, 0.15);
        assert_eq!(ws.tabs[0].doc, a0, "nothing moves before the drop");
        frame(&mut ws, &ctx, button(tab, false, mods), mods, 0.2);
        assert_eq!(ws.current, 0);
        assert_eq!(ws.tabs[1].doc.atoms.len(), a0.atoms.len() + b0.atoms.len(), "ctrl {ctrl}");
        assert_eq!(ws.tabs[1].undo.len(), 1);
        if ctrl {
            assert_eq!(ws.tabs[0].doc, a0);
            assert!(ws.tabs[0].undo.is_empty());
        } else {
            assert!(ws.tabs[0].doc.atoms.is_empty());
            assert_eq!(ws.tabs[0].undo.len(), 1);
        }
        assert!(ws.tabs[0].start.is_none());
    }
}

#[test]
fn resting_on_a_tab_opens_it_and_the_selection_drops_where_released() {
    let mut ws = two_tabs();
    let (a0, b0) = (ws.tabs[0].doc.clone(), ws.tabs[1].doc.clone());
    ws.tabs[0].selection = Selection::all(&a0);
    let ctx = Context::default();
    let none = Modifiers::NONE;
    frame(&mut ws, &ctx, vec![], none, 0.0);
    let start = screen_of(&ws, 2);
    frame(&mut ws, &ctx, button(start, true, none), none, 0.05);
    frame(&mut ws, &ctx, vec![Event::PointerMoved(start + vec2(15., 0.))], none, 0.1);
    let tab = pos2(160., 12.);
    frame(&mut ws, &ctx, vec![Event::PointerMoved(tab)], none, 1.0);
    frame(&mut ws, &ctx, vec![Event::PointerMoved(tab + vec2(1., 0.))], none, 1.7);
    assert_eq!(ws.current, 1, "the tab opened");
    assert!(ws.dnd.carry.is_some());
    let target = pos2(500., 400.);
    frame(&mut ws, &ctx, vec![Event::PointerMoved(target)], none, 1.8);
    let view = ws.tabs[1].dnd.view.unwrap();
    frame(&mut ws, &ctx, button(target, false, none), none, 1.9);
    assert!(ws.dnd.carry.is_none());
    let q = dragdrop::to_doc(view, target);
    let n = b0.atoms.len();
    assert_eq!(ws.tabs[1].doc.atoms.len(), n + a0.atoms.len());
    assert!((ws.tabs[1].doc.atoms[n + 2].p - q).length() < 1e-3, "grabbed atom under the pointer");
    assert!(ws.tabs[0].doc.atoms.is_empty());
    assert_eq!((ws.tabs[0].undo.len(), ws.tabs[1].undo.len()), (1, 1));
    // The moved drawing keeps its shape.
    let moved = Selection { atoms: (n..n + a0.atoms.len()).collect(), ..Default::default() }.crop(&ws.tabs[1].doc);
    assert!(((center(&moved) - moved.atoms[2].p) - (center(&a0) - a0.atoms[2].p)).length() < 1e-3);
}

#[test]
fn a_drag_released_back_on_the_canvas_or_elsewhere_is_an_ordinary_move_or_nothing() {
    let mut ws = two_tabs();
    let a0 = ws.tabs[0].doc.clone();
    ws.tabs[0].selection = Selection::all(&a0);
    let ctx = Context::default();
    let none = Modifiers::NONE;
    frame(&mut ws, &ctx, vec![], none, 0.0);
    let start = screen_of(&ws, 0);
    frame(&mut ws, &ctx, button(start, true, none), none, 0.05);
    // Over the empty part of the tab strip: released there, nothing happens.
    frame(&mut ws, &ctx, vec![Event::PointerMoved(pos2(500., 10.))], none, 0.1);
    frame(&mut ws, &ctx, button(pos2(500., 10.), false, none), none, 0.15);
    assert_eq!(ws.tabs[0].doc, a0);
    assert!(ws.tabs[1].undo.is_empty());
    // Dragging the same selection inside the canvas still moves it.
    frame(&mut ws, &ctx, button(start, true, none), none, 0.2);
    frame(&mut ws, &ctx, vec![Event::PointerMoved(start + vec2(40., 0.))], none, 0.25);
    frame(&mut ws, &ctx, button(start + vec2(40., 0.), false, none), none, 0.3);
    assert_eq!(ws.tabs[0].doc.atoms.len(), a0.atoms.len());
    assert!((ws.tabs[0].doc.atoms[0].p - a0.atoms[0].p).length() > 10.);
}

#[cfg(windows)]
mod ole {
    use super::*;
    use crate::dragdrop_ole::{drag_items, fmt, DragData, DropTarget, Sink, CF_HDROP};
    use crate::ole_com::{cf, cf_cdx, global_bytes, medium_bytes, ClipData, ClipItem, CF_DIB, CF_ENHMETAFILE, CF_UNICODETEXT};
    use std::sync::atomic::Ordering;
    use std::sync::{Arc, Mutex};
    use windows::Win32::{
        Foundation::*,
        System::{Com::*, Ole::*, SystemServices::*},
    };

    fn cf_of(name: &str) -> u16 {
        match name {
            clipboard::TEXT_FORMAT => CF_UNICODETEXT,
            clipboard::EMF_FORMAT => CF_ENHMETAFILE,
            clipboard::MFPICT_FORMAT => crate::ole_com::CF_METAFILEPICT,
            clipboard::DIB_FORMAT => CF_DIB,
            n => cf(n),
        }
    }
    fn listed(data: &IDataObject) -> Vec<(u16, u32)> {
        let mut out = vec![];
        // SAFETY: enumeration of our own data object.
        unsafe {
            let e = data.EnumFormatEtc(DATADIR_GET.0 as u32).unwrap();
            let mut f = [FORMATETC::default()];
            let mut got = 0;
            while e.Next(&mut f, Some(&mut got)) == S_OK && got == 1 {
                out.push((f[0].cfFormat, f[0].tymed))
            }
        }
        out
    }
    fn bytes(data: &IDataObject, cf: u16) -> Vec<u8> {
        // SAFETY: the medium is released after copying.
        unsafe {
            let mut m = data.GetData(&fmt(cf, TYMED_HGLOBAL)).unwrap();
            let b = global_bytes(m.u.hGlobal);
            ReleaseStgMedium(&mut m);
            b
        }
    }

    #[test]
    fn the_drag_data_object_holds_every_offered_format() {
        let mut p = clipboard::payload(&aspirin(), true, true);
        // With "Copy CDXML as text" on, the text is offered too (R16-2).
        p.text = true;
        for embed in [false, true] {
            let (data, taken) = DragData::object(drag_items(&p, &dragdrop::token(5), embed));
            let names = dragdrop::offered_formats(&p, embed);
            let got: Vec<u16> = listed(&data).iter().map(|f| f.0).collect();
            assert_eq!(got, names.iter().map(|n| cf_of(n)).collect::<Vec<_>>(), "embed {embed}");
            if embed {
                assert_eq!(listed(&data)[0].1, TYMED_ISTORAGE.0 as u32);
            }
            let cdx = bytes(&data, cf_cdx());
            assert_eq!(&cdx[..p.cdx.as_ref().unwrap().len()], &p.cdx.as_ref().unwrap()[..]);
            assert_eq!(Doc::from_cdx(&cdx).unwrap().summary().0, aspirin().summary().0);
            let text = bytes(&data, CF_UNICODETEXT);
            let units: Vec<u16> = text.chunks_exact(2).map(|c| u16::from_le_bytes([c[0], c[1]])).take_while(|&u| u != 0).collect();
            assert_eq!(String::from_utf16_lossy(&units), p.cdxml);
            let token = String::from_utf8(bytes(&data, cf(dragdrop::DRAG_FORMAT))).unwrap();
            assert_eq!(dragdrop::parse_token(&token), Some((std::process::id(), 5)));
            // SAFETY: plain queries and SetData calls on our object.
            unsafe {
                assert_eq!(data.QueryGetData(&fmt(CF_ENHMETAFILE, TYMED_ENHMF)), S_OK);
                let mut m = data.GetData(&fmt(CF_ENHMETAFILE, TYMED_ENHMF)).unwrap();
                ReleaseStgMedium(&mut m);
                // Only the "taken" note may be set, and it is remembered.
                let m = medium_bytes(b"x").unwrap();
                assert!(data.SetData(&fmt(CF_UNICODETEXT, TYMED_HGLOBAL), &m, false).is_err());
                let mut m = m;
                ReleaseStgMedium(&mut m);
                assert!(!taken.load(Ordering::SeqCst));
                let m = medium_bytes(b"1").unwrap();
                data.SetData(&fmt(cf(dragdrop::TAKEN_FORMAT), TYMED_HGLOBAL), &m, true).unwrap();
                assert!(taken.load(Ordering::SeqCst));
            }
        }
    }

    fn target() -> (IDropTarget, Arc<Mutex<Vec<Dropped>>>) {
        let list = Arc::new(Mutex::new(vec![]));
        (DropTarget::new(HWND::default(), None, Sink::List(list.clone())).into(), list)
    }
    /// Runs enter, over and drop with `keys`; returns the effects of each.
    fn drag_onto(t: &IDropTarget, data: &IDataObject, keys: MODIFIERKEYS_FLAGS, at: (i32, i32)) -> [DROPEFFECT; 3] {
        let allowed = DROPEFFECT(DROPEFFECT_COPY.0 | DROPEFFECT_MOVE.0);
        let pt = POINTL { x: at.0, y: at.1 };
        let mut out = [allowed; 3];
        // SAFETY: in-process calls with valid arguments.
        unsafe {
            t.DragEnter(data, keys, pt, &mut out[0]).unwrap();
            t.DragOver(keys, pt, &mut out[1]).unwrap();
            t.Drop(data, keys, pt, &mut out[2]).unwrap();
        }
        out
    }

    #[test]
    fn the_drop_target_takes_bondpaper_drags_as_moves_and_ctrl_as_copies() {
        let piece = aspirin();
        let seq = dragdrop::remember(&piece, piece.atoms[0].p);
        let p = clipboard::payload(&piece, true, true);
        let (t, list) = target();
        let (data, taken) = DragData::object(drag_items(&p, &dragdrop::token(seq), false));
        let effects = drag_onto(&t, &data, MK_LBUTTON, (300, 200));
        assert_eq!(effects, [DROPEFFECT_MOVE; 3]);
        assert!(taken.load(Ordering::SeqCst), "the source is told to delete its copy");
        let dropped = list.lock().unwrap().pop().unwrap();
        assert_eq!(dropped.at, Some(pos2(300., 200.)));
        assert!(matches!(&dropped.what, DropContent::Drawing { ours: Some(s), bondpaper: true, data: Some(Incoming::Cdx(_)) } if *s == seq));
        // Applied to a document: at the drop point, grabbed atom under it.
        let mut e = viewed(V::ZERO, 1.);
        e.drop_content(dropped.what, dropped.at).unwrap();
        assert!((e.doc.atoms[0].p - vec2(-100., -100.)).length() < 1e-3);
        // Ctrl copies, and the source keeps its drawing.
        let (data, taken) = DragData::object(drag_items(&p, &dragdrop::token(seq), false));
        let effects = drag_onto(&t, &data, MODIFIERKEYS_FLAGS(MK_LBUTTON.0 | MK_CONTROL.0), (10, 10));
        assert_eq!(effects, [DROPEFFECT_COPY; 3]);
        assert!(!taken.load(Ordering::SeqCst));
        assert_eq!(list.lock().unwrap().len(), 1);
    }

    #[test]
    fn the_drop_target_copies_chemdraw_data_opens_files_and_refuses_bare_pictures() {
        let (t, list) = target();
        // What ChemDraw offers: its CDX (and CDXML text).
        let d = aspirin();
        let cdx = d.to_cdx().unwrap();
        let text: Vec<u8> = d.cdxml().encode_utf16().chain([0]).flat_map(|u| u.to_le_bytes()).collect();
        let chemdraw: IDataObject = ClipData { items: vec![(cf_cdx(), ClipItem::Bytes(cdx.clone())), (CF_UNICODETEXT, ClipItem::Bytes(text))] }.into();
        assert_eq!(drag_onto(&t, &chemdraw, MK_LBUTTON, (50, 60)), [DROPEFFECT_COPY; 3]);
        let dropped = list.lock().unwrap().pop().unwrap();
        let DropContent::Drawing { ours: None, bondpaper: false, data: Some(Incoming::Cdx(got)) } = &dropped.what else {
            panic!("{:?}", dropped.what)
        };
        assert_eq!(&got[..cdx.len()], &cdx[..]);
        let mut e = viewed(V::ZERO, 1.);
        e.drop_content(dropped.what, dropped.at).unwrap();
        assert_eq!(e.doc.summary().0, d.summary().0);
        assert!((bounds_mid(&e.doc) - vec2(-350., -240.)).length() < 1.0);
        assert_eq!(e.undo.len(), 1);
        // Files from Explorer.
        let mut hdrop = vec![20u8, 0, 0, 0];
        hdrop.extend([0u8; 12]);
        hdrop.extend(1u32.to_le_bytes());
        hdrop.extend("C:\\x.cdxml".encode_utf16().chain([0, 0]).flat_map(|u| u.to_le_bytes()));
        let files: IDataObject = ClipData { items: vec![(CF_HDROP, ClipItem::Bytes(hdrop))] }.into();
        assert_eq!(drag_onto(&t, &files, MK_LBUTTON, (0, 0)), [DROPEFFECT_COPY; 3]);
        assert_eq!(list.lock().unwrap().pop().unwrap().what, DropContent::Files(vec![PathBuf::from("C:\\x.cdxml")]));
        // A bitmap alone, or a picture without a structure: refused.
        let p = clipboard::payload(&d, true, true);
        let (w, h, rgba) = p.image.clone().unwrap();
        let bitmap: IDataObject = ClipData { items: vec![(CF_DIB, ClipItem::Bytes(clipboard::dib(w, h, &rgba)))] }.into();
        assert_eq!(drag_onto(&t, &bitmap, MK_LBUTTON, (0, 0)), [DROPEFFECT_NONE; 3]);
        let plain_emf = Doc::from_smiles("CCO").unwrap().emf_with_structure(true, None).unwrap();
        let picture: IDataObject = ClipData { items: vec![(CF_ENHMETAFILE, ClipItem::Emf(plain_emf))] }.into();
        let fx = drag_onto(&t, &picture, MK_LBUTTON, (0, 0));
        assert_eq!(fx[2], DROPEFFECT_NONE);
        assert!(list.lock().unwrap().is_empty());
        // An Office picture that carries the structure is a drop.
        let office: IDataObject = ClipData { items: vec![(CF_ENHMETAFILE, ClipItem::Emf(p.emf.clone().unwrap()))] }.into();
        assert_eq!(drag_onto(&t, &office, MK_LBUTTON, (0, 0))[2], DROPEFFECT_COPY);
        assert!(matches!(list.lock().unwrap().pop().unwrap().what, DropContent::Drawing { data: Some(Incoming::Metafile(_)), .. }));
    }

    #[test]
    fn the_drag_source_drops_on_release_and_cancels_on_escape() {
        use crate::dragdrop_ole::query_continue;
        assert_eq!(query_continue(false, MK_LBUTTON), S_OK);
        assert_eq!(query_continue(false, MODIFIERKEYS_FLAGS(0)), DRAGDROP_S_DROP);
        assert_eq!(query_continue(true, MK_LBUTTON), DRAGDROP_S_CANCEL);
    }
}
