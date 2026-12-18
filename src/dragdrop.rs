//! Drag and drop of selections (R15-4).
//!
//! - Inside Bondpaper: dragging a selection out of the canvas onto another
//!   document's tab moves it into that document (Ctrl copies), placed in the
//!   middle of that document's view. Holding it over the tab for
//!   [`SPRING`] seconds opens the tab, and the selection then drops where the
//!   pointer is released on its canvas. Each side gets one undo step.
//! - Past the window edge (Windows): the drag becomes a system drag
//!   (`crate::dragdrop_ole`) that offers the same formats as Copy, plus the
//!   private [`DRAG_FORMAT`] token. Other programs always get a copy; a
//!   Bondpaper window (this one or another process) takes a move unless Ctrl
//!   is held, and the source then deletes its selection.
//! - Drops onto the window: CDX, CDXML (and the other text formats Paste
//!   reads), Office pictures that carry a structure, and files (opened as
//!   before). A drawing lands centered at the drop point; a drag from this
//!   process keeps the point that was grabbed under the pointer.
//!
//! The format list and the drop parsing are plain functions so they can be
//! tested without a window.
use crate::clipboard::{self, Decoded, Incoming};
use crate::editor::{Editor, Hit, Tool, PASTE_SHIFT};
use crate::model::Doc;
use crate::selection::Selection;
use crate::workspace::Workspace;
use eframe::egui::*;
use emath::Vec2 as V;
use std::path::PathBuf;
use std::sync::Mutex;

/// Private format naming the drag source: "Bondpaper Drag 1 <pid> <seq>".
pub const DRAG_FORMAT: &str = "Bondpaper Drag";
/// Set on the data object by a Bondpaper drop target that took a move.
pub const TAKEN_FORMAT: &str = "Bondpaper Drop Taken";
/// Seconds a dragged selection rests on a tab before the tab opens.
pub const SPRING: f64 = 0.6;
/// Undo names of the two sides of a drag.
pub const DROP_ACTION: &str = "Drop";
pub const MOVE_OUT_ACTION: &str = "Drag Out";

/// Per-document drag state (`Editor::dnd`).
#[derive(Default, Clone)]
pub struct DragState {
    /// The active canvas view of the last frame: rectangle, pan and zoom.
    pub view: Option<(Rect, V, f32)>,
    /// A selection drag whose pointer is outside the canvas this frame.
    pub leaving: Option<Leaving>,
}

/// A selection drag that left the canvas.
#[derive(Clone, Debug)]
pub struct Leaving {
    pub set: Selection,
    /// Where the drag started, in document coordinates.
    pub grab: V,
    /// Pointer position in window points.
    pub pos: Pos2,
    pub outside_window: bool,
    pub released: bool,
    pub copy: bool,
}

/// Workspace drag state: the tab strip and a selection carried to another tab.
#[derive(Default)]
pub struct WsDrag {
    pub tab_rects: Vec<Rect>,
    hover: Option<(usize, f64)>,
    pub carry: Option<Carry>,
    #[cfg(windows)]
    registered: bool,
}

/// A selection carried into another tab (spring-loaded tabs).
#[derive(Clone)]
pub struct Carry {
    pub from: usize,
    pub set: Selection,
    pub grab: V,
    pub piece: Doc,
}

// ------------------------------------------------------------ formats

/// Format names a system drag of `p` offers, in order: the embedded object
/// (when Bondpaper Drawing is registered), every format of Copy, then the
/// private drag token.
#[cfg_attr(not(windows), allow(dead_code))]
pub fn offered_formats(p: &clipboard::Payload, embed: bool) -> Vec<&'static str> {
    let mut out = vec![];
    if embed && p.cdx.is_some() && p.emf.is_some() {
        out.extend(["Embed Source", "Object Descriptor"])
    }
    out.extend(clipboard::formats(p));
    out.push(DRAG_FORMAT);
    out
}

/// The private token of drag `seq` from this process.
#[cfg_attr(not(windows), allow(dead_code))]
pub fn token(seq: u64) -> String {
    format!("{DRAG_FORMAT} 1 {} {seq}", std::process::id())
}
/// Process id and sequence number of a drag token.
pub fn parse_token(s: &str) -> Option<(u32, u64)> {
    let rest = s.trim_end_matches('\0').trim().strip_prefix(DRAG_FORMAT)?;
    let mut w = rest.split_whitespace();
    if w.next()? != "1" {
        return None;
    }
    let pid = w.next()?.parse().ok()?;
    let seq = w.next()?.parse().ok()?;
    w.next().is_none().then_some((pid, seq))
}

/// The last drags this process started: sequence, piece and grab point.
static LAST: Mutex<Vec<(u64, Doc, V)>> = Mutex::new(vec![]);
const KEPT_DRAGS: usize = 8;
#[cfg_attr(not(windows), allow(dead_code))]
pub fn remember(piece: &Doc, grab: V) -> u64 {
    let mut last = LAST.lock().unwrap_or_else(|e| e.into_inner());
    let seq = last.last().map_or(1, |l| l.0 + 1);
    last.push((seq, piece.clone(), grab));
    if last.len() > KEPT_DRAGS {
        last.remove(0);
    }
    seq
}
pub fn recall(seq: u64) -> Option<(Doc, V)> {
    let last = LAST.lock().unwrap_or_else(|e| e.into_inner());
    last.iter().find(|l| l.0 == seq).map(|l| (l.1.clone(), l.2))
}

// ------------------------------------------------------------ drops

/// What a drop object carries, read format by format.
#[derive(Default, Clone, Debug, PartialEq)]
pub struct Offered {
    pub token: Option<String>,
    pub cdx: Option<Vec<u8>>,
    /// CF_UNICODETEXT.
    pub text: Option<String>,
    /// MDLCT bytes.
    pub mol: Option<Vec<u8>>,
    pub emf: Option<Vec<u8>>,
    pub files: Vec<PathBuf>,
}

/// What a drop does.
#[derive(Clone, Debug, PartialEq)]
pub enum DropContent {
    /// Files dropped from Explorer open as documents.
    Files(Vec<PathBuf>),
    Drawing {
        /// A drag of this process (`recall`).
        ours: Option<u64>,
        /// The data came from a Bondpaper window: no rescaling.
        bondpaper: bool,
        data: Option<Incoming>,
    },
}

/// Picks the content of a drop: files, then this process's own drag, then
/// CDX, an Office picture carrying a structure, text, and a molfile.
pub fn choose(o: &Offered) -> Option<DropContent> {
    if !o.files.is_empty() {
        return Some(DropContent::Files(o.files.clone()));
    }
    let token = o.token.as_deref().and_then(parse_token);
    let ours = token.filter(|t| t.0 == std::process::id()).map(|t| t.1);
    let data = if let Some(c) = o.cdx.as_ref().filter(|c| !c.is_empty()) {
        Some(if c.starts_with(b"VjCD") {
            Incoming::Cdx(c.clone())
        } else {
            Incoming::Text(String::from_utf8_lossy(c).trim_end_matches('\0').to_string())
        })
    } else if let Some(m) = o.emf.as_ref().filter(|m| crate::emf::embed::extract(m).is_some()) {
        Some(Incoming::Metafile(m.clone()))
    } else if let Some(t) = o.text.as_ref().filter(|t| !t.trim().is_empty()) {
        Some(Incoming::Text(t.clone()))
    } else {
        o.mol.as_deref().and_then(clipboard::from_mdlct).map(Incoming::Text)
    };
    if ours.is_none() && data.is_none() {
        return None;
    }
    Some(DropContent::Drawing { ours, bondpaper: token.is_some(), data })
}

/// The kinds of data a drag carries (from `QueryGetData`).
#[derive(Clone, Copy, Default, Debug, PartialEq)]
pub struct Kinds {
    pub files: bool,
    pub token: bool,
    pub structure: bool,
}
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum Effect {
    None,
    Copy,
    Move,
}
/// The effect a drop onto Bondpaper has: Bondpaper drags move unless Ctrl
/// is held, everything else is copied; `move_ok`/`copy_ok` are what the
/// source allows.
pub fn effect(k: Kinds, ctrl: bool, copy_ok: bool, move_ok: bool) -> Effect {
    let pick = |want_move: bool| match (want_move, copy_ok, move_ok) {
        (true, _, true) | (false, false, true) => Effect::Move,
        (_, true, _) => Effect::Copy,
        _ => Effect::None,
    };
    if k.files {
        return pick(false);
    }
    if !k.structure && !k.token {
        return Effect::None;
    }
    pick(k.token && !ctrl)
}

/// One drop waiting for the next frame.
#[derive(Clone, Debug, PartialEq)]
pub struct Dropped {
    /// Drop point in window points.
    pub at: Option<Pos2>,
    pub what: DropContent,
}
static DROPS: Mutex<Vec<Dropped>> = Mutex::new(vec![]);
pub fn queue(d: Dropped) {
    DROPS.lock().unwrap_or_else(|e| e.into_inner()).push(d)
}
fn take_drops() -> Vec<Dropped> {
    std::mem::take(&mut *DROPS.lock().unwrap_or_else(|e| e.into_inner()))
}

/// Paths in a CF_HDROP block (DROPFILES followed by a double-null list).
pub fn hdrop_paths(b: &[u8]) -> Vec<PathBuf> {
    let word = |i: usize| b.get(i..i + 4).map(|s| u32::from_le_bytes([s[0], s[1], s[2], s[3]]));
    let (Some(start), Some(wide)) = (word(0), word(16)) else {
        return vec![];
    };
    let Some(list) = b.get(start as usize..) else {
        return vec![];
    };
    let names: Vec<String> = if wide != 0 {
        let units: Vec<u16> = list.chunks_exact(2).map(|c| u16::from_le_bytes([c[0], c[1]])).collect();
        units.split(|&u| u == 0).take_while(|s| !s.is_empty()).map(String::from_utf16_lossy).collect()
    } else {
        list.split(|&u| u == 0).take_while(|s| !s.is_empty()).map(|s| String::from_utf8_lossy(s).into_owned()).collect()
    };
    names.into_iter().take(256).map(PathBuf::from).collect()
}

// ------------------------------------------------------------ geometry

/// Document point under window point `pos` in a canvas view.
pub fn to_doc(view: (Rect, V, f32), pos: Pos2) -> V {
    let (r, pan, z) = view;
    let o = r.center() + pan * z;
    (pos - o) / z
}
/// The middle of a document's view in document coordinates.
pub fn view_center(e: &Editor) -> V {
    e.dnd.view.map_or(-e.pan, |v| to_doc(v, v.0.center()))
}
/// Translation that centers `d` on `at`.
pub fn centered(d: &Doc, at: V) -> V {
    let (lo, hi) = d.drawing_bounds();
    let mid = (lo + hi) * 0.5;
    if mid.is_finite() {
        at - mid
    } else {
        at
    }
}

/// The objects a drag starting at `p` carries: the selection when the
/// pressed object belongs to it, otherwise that object (with its group).
/// `None` for marquees, handles and label-number drags.
pub fn drag_set(ed: &Editor, p: V) -> Option<Selection> {
    if !matches!(ed.tool, Tool::Select | Tool::Lasso) || ed.edit_points {
        return None;
    }
    if crate::transform::handle_at(ed, p).is_some() || ed.doc.label_hit(p).is_some() {
        return None;
    }
    let mut ids = Selection::default();
    match crate::editor::hit_zoom(&ed.doc, p, ed.zoom) {
        Hit::Node(i) => ids.atoms.push(i),
        Hit::Edge(i) => ids.bonds.push(i),
        Hit::Note(i) => ids.notes.push(i),
        Hit::Arr(i) => ids.arrows.push(i),
        Hit::Graphic(i) => ids.figures.push(i),
        Hit::Empty => return None,
    }
    crate::groups::expand(&ed.doc, &mut ids);
    Some(if ed.selection.covers(&ids, &ed.doc) {
        ed.selection.clone()
    } else {
        ids
    })
}

// ------------------------------------------------------------ editor side

/// Records the canvas view (`Editor::canvas`).
pub fn record_view(ed: &mut Editor, r: Rect) {
    if !ed.split.passive {
        ed.dnd.view = Some((r, ed.pan, ed.zoom))
    }
}
/// Notes a selection drag whose pointer left the canvas (`Editor::canvas`).
pub fn track(ed: &mut Editor, ctx: &Context, p: V, r: Rect, released: bool) {
    if ed.split.passive {
        return;
    }
    ed.dnd.leaving = None;
    let latest = ctx.input(|i| i.pointer.latest_pos());
    let Some(pos) = latest.or_else(|| ctx.input(|i| i.pointer.interact_pos())) else {
        return;
    };
    let in_window = latest.is_some_and(|l| ctx.screen_rect().contains(l));
    if in_window && r.contains(pos) {
        return;
    }
    let Some(set) = drag_set(ed, p) else {
        return;
    };
    let copy = ctx.input(|i| i.modifiers.command || i.modifiers.ctrl);
    ed.dnd.leaving = Some(Leaving {
        set,
        grab: p,
        pos,
        outside_window: !in_window,
        released,
        copy,
    });
}

impl Editor {
    /// Adds `d` moved by `delta` as one undo step named `action`, selected.
    pub fn drop_doc(&mut self, mut d: Doc, delta: V, action: &str) {
        crate::insert::translate(&mut d, delta - PASTE_SHIFT);
        let palette = crate::colormerge::merge(&self.doc, &mut d);
        let saved = std::mem::replace(&mut self.clip, d);
        let before = self.doc.clone();
        self.cmds.action = Some(action.into());
        self.paste();
        self.cmds.action = None;
        self.clip = saved;
        // Colours join this document's palette (as Paste does) when it changed.
        if self.doc != before {
            self.doc.palette = palette;
        }
    }
    /// Places dropped content at window point `at` (the view's middle when
    /// the point is not on this document's canvas).
    pub fn drop_content(&mut self, what: DropContent, at: Option<Pos2>) -> crate::files::Result<()> {
        let point = at
            .zip(self.dnd.view)
            .filter(|(p, v)| v.0.contains(*p))
            .map(|(p, v)| to_doc(v, p))
            .unwrap_or_else(|| view_center(self));
        let DropContent::Drawing { ours, bondpaper, data } = what else {
            return Ok(());
        };
        if let Some((piece, grab)) = ours.and_then(recall) {
            self.drop_doc(piece, point - grab, DROP_ACTION);
            self.status = "Dropped".into();
            return Ok(());
        }
        let Some(data) = data else {
            return Err("The dragged drawing is no longer available".into());
        };
        match clipboard::decode(&data)? {
            Decoded::Drawing(d) => {
                let mut d = *d;
                if !crate::insert::occupied(&d) {
                    return Err("The dropped picture has no structure".into());
                }
                if !bondpaper {
                    crate::exchange::autoscale(&mut d, self.doc.bond_length());
                }
                let delta = centered(&d, point);
                self.drop_doc(d, delta, DROP_ACTION);
                self.status = format!("Dropped ({})", crate::cdxml_compat::paste_status(&data));
            }
            Decoded::Caption(text) => {
                let mut d = Doc::default();
                d.notes.push(crate::captions::Caption::plain(point, text));
                if !d.notes[0].valid() {
                    return Err("The dropped text cannot be placed".into());
                }
                self.drop_doc(d, V::ZERO, DROP_ACTION);
                self.status = "Dropped text as a caption".into();
            }
        }
        Ok(())
    }
    /// Removes the dragged objects after a move, as one undo step.
    pub fn drag_out(&mut self, set: &Selection) {
        let mut d = self.doc.clone();
        set.delete(&mut d);
        self.selection = Default::default();
        self.start = None;
        self.cmds.action = Some(MOVE_OUT_ACTION.into());
        self.change(d);
        self.cmds.action = None;
    }
}

// ------------------------------------------------------------ workspace side

fn tab_at(rects: &[Rect], p: Pos2) -> Option<usize> {
    rects.iter().position(|r| r.contains(p))
}

impl Workspace {
    /// Moves (or with `copy` copies) `set` of tab `from` into tab `to`: at
    /// document point `at` keeping the grabbed point `grab` under it, or in
    /// the middle of `to`'s view. One undo step on each side.
    pub(crate) fn drag_to_tab(&mut self, from: usize, to: usize, set: &Selection, grab: V, at: Option<V>, copy: bool) -> bool {
        if from == to || from >= self.tabs.len() || to >= self.tabs.len() || set.len() == 0 {
            return false;
        }
        let piece = set.crop(&self.tabs[from].doc);
        if !crate::insert::occupied(&piece) {
            return false;
        }
        let delta = match at {
            Some(q) => q - grab,
            None => centered(&piece, view_center(&self.tabs[to])),
        };
        let before = self.tabs[to].doc.clone();
        self.tabs[to].drop_doc(piece, delta, DROP_ACTION);
        if self.tabs[to].doc == before {
            return false;
        }
        let source = self.tabs[from].filename();
        if !copy {
            self.tabs[from].drag_out(set);
            self.tabs[from].status = format!("Moved to {}", self.tabs[to].filename());
        }
        self.tabs[to].status = format!("{} from {source}", if copy { "Copied" } else { "Moved" });
        true
    }

    /// Applies drops queued by the system drop target.
    pub(crate) fn take_system_drops(&mut self) {
        for d in take_drops() {
            self.apply_drop(d)
        }
    }
    pub(crate) fn apply_drop(&mut self, d: Dropped) {
        match d.what {
            DropContent::Files(paths) => {
                for p in paths {
                    self.open(p);
                    if self.tabs[self.current].error.is_some() {
                        break;
                    }
                }
            }
            what => {
                let e = &mut self.tabs[self.current];
                if let Err(err) = e.drop_content(what, d.at) {
                    e.status = err
                }
            }
        }
    }

    /// After the current editor drew: tab targets, spring-loaded tabs, the
    /// carried selection and the system drag past the window edge.
    pub(crate) fn drag_frame(&mut self, ctx: &Context, frame: Option<&eframe::Frame>) {
        #[cfg(windows)]
        if !self.dnd.registered {
            if let Some(f) = frame {
                self.dnd.registered = true;
                crate::dragdrop_ole::register(f, ctx);
            }
        }
        #[cfg(not(windows))]
        let _ = frame;
        let cur = self.current;
        // A drag noted by a tab that is no longer current is over.
        for (i, t) in self.tabs.iter_mut().enumerate() {
            if i != cur {
                t.dnd.leaving = None
            }
        }
        let pointer = ctx.input(|i| i.pointer.latest_pos());
        let (released, down, copy, now) = ctx.input(|i| {
            (i.pointer.primary_released(), i.pointer.primary_down(), i.modifiers.command || i.modifiers.ctrl, i.time)
        });
        if let Some(c) = self.dnd.carry.take() {
            if c.from >= self.tabs.len() {
                return;
            }
            let in_window = pointer.is_some_and(|p| ctx.screen_rect().contains(p));
            if !in_window && down {
                self.system_drag(ctx, c.from, &c.set, c.grab);
                return;
            }
            let over_tab = pointer.and_then(|p| tab_at(&self.dnd.tab_rects, p));
            if released || !down {
                self.dnd.hover = None;
                let Some(p) = pointer else { return };
                if let Some(t) = over_tab {
                    self.drag_to_tab(c.from, t, &c.set, c.grab, None, copy);
                } else if let Some(v) = self.tabs[cur].dnd.view.filter(|v| v.0.contains(p)) {
                    self.drag_to_tab(c.from, cur, &c.set, c.grab, Some(to_doc(v, p)), copy);
                }
                return;
            }
            if let Some(t) = over_tab.filter(|&t| t != cur) {
                self.highlight_tab(ctx, t, copy);
                if self.spring(t, now) {
                    self.activate(t);
                }
            } else {
                self.dnd.hover = None;
            }
            if let (Some(p), Some(v)) = (pointer, self.tabs[self.current].dnd.view) {
                ghost(ctx, &c.piece, v, to_doc(v, p) - c.grab, self.tabs[self.current].colors);
            }
            ctx.set_cursor_icon(if copy { CursorIcon::Copy } else { CursorIcon::Grabbing });
            self.dnd.carry = Some(c);
            ctx.request_repaint();
            return;
        }
        let Some(l) = self.tabs[cur].dnd.leaving.take() else {
            self.dnd.hover = None;
            return;
        };
        if l.outside_window && !l.released {
            self.system_drag(ctx, cur, &l.set, l.grab);
            return;
        }
        let Some(t) = tab_at(&self.dnd.tab_rects, l.pos).filter(|&t| t != cur) else {
            self.dnd.hover = None;
            return;
        };
        if l.released {
            self.dnd.hover = None;
            self.drag_to_tab(cur, t, &l.set, l.grab, None, l.copy);
            return;
        }
        self.highlight_tab(ctx, t, l.copy);
        if self.spring(t, now) {
            let piece = l.set.crop(&self.tabs[cur].doc);
            self.tabs[cur].start = None;
            self.dnd.carry = Some(Carry { from: cur, set: l.set, grab: l.grab, piece });
            self.activate(t);
        }
        ctx.request_repaint();
    }
    /// True once the pointer rested on tab `t` for [`SPRING`] seconds.
    fn spring(&mut self, t: usize, now: f64) -> bool {
        match self.dnd.hover {
            Some((h, since)) if h == t => {
                if now - since >= SPRING {
                    self.dnd.hover = None;
                    return true;
                }
                false
            }
            _ => {
                self.dnd.hover = Some((t, now));
                false
            }
        }
    }
    fn highlight_tab(&self, ctx: &Context, t: usize, copy: bool) {
        let Some(r) = self.dnd.tab_rects.get(t) else { return };
        let painter = ctx.layer_painter(LayerId::new(Order::Foreground, Id::new("bondpaper_drag_tab")));
        painter.rect_stroke(r.expand(2.), 3., Stroke::new(2., crate::render::BLUE), StrokeKind::Outside);
        ctx.set_cursor_icon(if copy { CursorIcon::Copy } else { CursorIcon::Grabbing });
    }
    /// Hands the selection to a system drag (Windows); a move into a
    /// Bondpaper window deletes it here.
    fn system_drag(&mut self, ctx: &Context, from: usize, set: &Selection, grab: V) {
        self.dnd.carry = None;
        self.dnd.hover = None;
        let ed = &mut self.tabs[from];
        ed.start = None;
        ed.dnd.leaving = None;
        #[cfg(windows)]
        {
            let piece = set.crop(&ed.doc);
            if !crate::insert::occupied(&piece) {
                return;
            }
            let seq = remember(&piece, grab);
            let payload = clipboard::payload(&piece, ed.colors, true);
            let embed = crate::ole_reg::offer_embed();
            let outcome = crate::dragdrop_ole::run(&payload, &token(seq), embed);
            let embedded = offered_formats(&payload, embed).contains(&"Embed Source");
            let ed = &mut self.tabs[from];
            match outcome {
                Ok((Effect::Move, true)) => {
                    ed.drag_out(set);
                    ed.status = "Moved by dragging".into();
                }
                Ok((Effect::None, _)) => ed.status = "Drag cancelled".into(),
                Ok(_) => {
                    let extra = if embedded { ", embedded object" } else { "" };
                    ed.status = format!("Dragged a copy ({}{extra})", clipboard::describe(&payload))
                }
                Err(e) => ed.status = e,
            }
            ctx.request_repaint();
        }
        #[cfg(not(windows))]
        {
            let _ = (ctx, set, grab);
        }
    }
}

/// Paints the carried drawing at `delta` in a canvas view.
fn ghost(ctx: &Context, piece: &Doc, v: (Rect, V, f32), delta: V, colors: bool) {
    let (r, pan, z) = v;
    let painter = ctx
        .layer_painter(LayerId::new(Order::Foreground, Id::new("bondpaper_drag_ghost")))
        .with_clip_rect(r);
    let o = r.center() + pan * z + delta * z;
    for m in piece.marks(colors) {
        m.paint(&painter, o, z, piece.style.color().gamma_multiply(0.6), piece.style.stroke, true)
    }
}
