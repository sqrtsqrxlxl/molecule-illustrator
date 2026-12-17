//! Selection frame and object transforms (WP4): rotate, resize and distort
//! handles, a movable center of rotation, keyboard rotation, Tab cycling,
//! duplicate-on-drag, merge-on-drop, Join, Align, Distribute, z-order and the
//! Scale dialog options. `paint_handles` is the selection hook of contract C4.
use crate::{
    commands::Dialog,
    editor::{hit_zoom, Editor, Hit, Tool},
    groups,
    model::{Bond, Doc},
    render::BLUE,
    selection::Selection,
};
use eframe::egui::{self, Color32, Context, Key, Modifiers, Painter, Pos2, Stroke};
use emath::{vec2, Rect, Rot2, Vec2 as V};

/// Frame padding, grab tolerance and rotation-handle offset, in screen pixels.
const PAD: f32 = 8.;
const GRAB: f32 = 5.;
const STEM: f32 = 22.;
const STEP: f32 = std::f32::consts::PI / 12.;

#[derive(Clone, Copy, PartialEq, Eq, Default, Debug)]
pub enum ScaleMode {
    #[default]
    Percent,
    /// Median bond length becomes the document's fixed bond length.
    MedianToFixed,
    /// Median bond length becomes `FrameState::scale_length`.
    MedianTo,
}

/// Editor-side state of the selection frame (not saved with the document).
#[derive(Clone, Default, Debug)]
pub struct FrameState {
    /// Modifier keys of the current frame.
    pub mods: Modifiers,
    /// Alt was down when the pointer was pressed.
    pub press_alt: bool,
    /// Center of rotation moved by Alt+drag, for the given selection.
    pub center: Option<(Selection, V)>,
    pub scale_mode: ScaleMode,
    pub scale_length: f32,
    /// Rotate… dialog: "Rotate atom labels" (WP-E).
    pub rotate_labels: bool,
    /// Corner scale waiting for "scale settings too?" (WP-E).
    pub prompt: Option<crate::gestures::ScalePrompt>,
}

#[derive(Clone, Copy, PartialEq, Eq, Debug)]
pub enum Handle {
    Rotate,
    Center,
    /// 0 top-left, 1 top-right, 2 bottom-right, 3 bottom-left.
    Corner(u8),
    /// 0 top, 1 right, 2 bottom, 3 left.
    Side(u8),
}

#[derive(Clone, Copy, Debug)]
pub struct Frame {
    pub rect: Rect,
    pub center: V,
    zoom: f32,
}
impl Frame {
    pub fn corner(&self, c: u8) -> V {
        let r = self.rect;
        [
            r.left_top(),
            r.right_top(),
            r.right_bottom(),
            r.left_bottom(),
        ][c as usize % 4]
            .to_vec2()
    }
    pub fn side(&self, s: u8) -> V {
        let r = self.rect;
        [
            r.center_top(),
            r.right_center(),
            r.center_bottom(),
            r.left_center(),
        ][s as usize % 4]
            .to_vec2()
    }
    pub fn pos(&self, h: Handle) -> V {
        match h {
            Handle::Rotate => self.side(0) - vec2(0., STEM / self.zoom),
            Handle::Center => self.center,
            Handle::Corner(c) => self.corner(c),
            Handle::Side(s) => self.side(s),
        }
    }
}

fn valid(d: &Doc, s: &Selection) -> bool {
    s.atoms.iter().all(|&i| i < d.atoms.len())
        && s.bonds.iter().all(|&i| i < d.bonds.len())
        && s.notes.iter().all(|&i| i < d.notes.len())
        && s.figures.iter().all(|&i| i < d.figures.len())
        && s.arrows.iter().all(|&i| i < d.arrows.len())
}

/// Bounds and rotation center of the selection, whatever the tool.
fn bounds_frame(ed: &Editor) -> Option<Frame> {
    let s = &ed.selection;
    if s.len() == 0 || !valid(&ed.doc, s) {
        return None;
    }
    let (lo, hi) = s.crop(&ed.doc).bounds();
    let zoom = ed.zoom.max(1e-3);
    let mut rect = Rect::from_min_max(lo.to_pos2(), hi.to_pos2()).expand(PAD / zoom);
    // A pendant substituent turns about its attachment atom (WP-E); a lone
    // pendant atom still gets a frame big enough to grab apart from it.
    let pivot = crate::gestures::pendant_pivot(&ed.doc, s);
    if pivot.is_some() {
        let min = (PAD + 14.) / zoom;
        rect = rect.union(Rect::from_center_size(rect.center(), vec2(2. * min, 2. * min)))
    }
    let center = ed
        .frame
        .center
        .as_ref()
        .filter(|c| c.0 == *s)
        .map(|c| c.1)
        .or_else(|| pivot.map(|i| ed.doc.atoms[i].p))
        .unwrap_or(rect.center().to_vec2());
    Some(Frame { rect, center, zoom })
}

/// The visible selection frame. A lone shape, arrow or caption keeps its
/// own handles; a lone point has nothing to rotate or scale.
pub fn frame(ed: &Editor) -> Option<Frame> {
    if !matches!(ed.tool, Tool::Select | Tool::Lasso) {
        return None;
    }
    let s = &ed.selection;
    if s.atoms.is_empty() && s.bonds.is_empty() && s.len() == 1 {
        return None;
    }
    let f = bounds_frame(ed)?;
    let inner = f.rect.shrink(PAD / f.zoom);
    (inner.width() > 0.5 || inner.height() > 0.5).then_some(f)
}

/// Handle under world point `p`. The center "+" is only grabbed with Alt.
pub fn handle_at(ed: &Editor, p: V) -> Option<Handle> {
    let f = frame(ed)?;
    let alt = ed.frame.press_alt || ed.frame.mods.alt;
    let mut all = vec![Handle::Rotate];
    all.extend((0..4).map(Handle::Corner));
    all.extend((0..4).map(Handle::Side));
    if alt {
        all.insert(0, Handle::Center)
    }
    all.into_iter()
        .map(|h| (h, (f.pos(h) - p).length() * f.zoom))
        .filter(|x| x.1 <= GRAB)
        .min_by(|a, b| a.1.total_cmp(&b.1))
        .map(|x| x.0)
}

pub fn constrain(v: V) -> V {
    if v.x.abs() >= v.y.abs() {
        vec2(v.x, 0.)
    } else {
        vec2(0., v.y)
    }
}

fn wrap(a: f32) -> f32 {
    let tau = std::f32::consts::TAU;
    let a = a.rem_euclid(tau);
    if a > std::f32::consts::PI {
        a - tau
    } else {
        a
    }
}

/// Rotation (radians, positive = clockwise on screen) of a rotate-handle
/// drag; 15° steps with Fixed Angles unless Alt is held.
fn rotation_angle(ed: &Editor, f: &Frame, p: V, q: V) -> f32 {
    let a = wrap((q - f.center).angle() - (p - f.center).angle());
    if ed.bond_tools.fixed_angles && !ed.frame.mods.alt {
        (a / STEP).round() * STEP
    } else {
        a
    }
}

/// (sx, sy, anchor) of a resize-handle drag. Corner: proportional; side or
/// Shift+corner: distort; Ctrl: about the frame center.
pub(crate) fn scale_factors(ed: &Editor, f: &Frame, h: Handle, p: V, q: V) -> (f32, f32, V) {
    let m = ed.frame.mods;
    let anchor = if m.command || m.ctrl {
        f.rect.center().to_vec2()
    } else {
        match h {
            Handle::Corner(c) => f.corner(c + 2),
            Handle::Side(s) => f.side(s + 2),
            _ => f.center,
        }
    };
    let span = f.pos(h) - anchor;
    let moved = span + (q - p);
    let ratio = |a: f32, b: f32| {
        if b.abs() < 1e-3 {
            1.
        } else {
            (a / b).max(0.02)
        }
    };
    match h {
        Handle::Corner(_) if !m.shift => {
            let k = (moved.dot(span) / span.length_sq().max(1e-6)).max(0.02);
            (k, k, anchor)
        }
        Handle::Corner(_) => (ratio(moved.x, span.x), ratio(moved.y, span.y), anchor),
        Handle::Side(0 | 2) => (1., ratio(moved.y, span.y), anchor),
        Handle::Side(_) => (ratio(moved.x, span.x), 1., anchor),
        _ => (1., 1., anchor),
    }
}

pub fn rotate_doc(d: &mut Doc, s: &Selection, c: V, angle: f32) {
    let r = Rot2::from_angle(angle);
    s.map(d, |p| c + r * (p - c))
}

pub fn scale_doc(d: &mut Doc, s: &Selection, anchor: V, sx: f32, sy: f32) {
    s.map(d, |p| {
        let v = p - anchor;
        anchor + vec2(v.x * sx, v.y * sy)
    });
    for &i in &s.arrows {
        d.arrows[i].3 *= (sx * sy).sqrt()
    }
    let atoms = s.atom_set(d);
    crate::perspective::scale_z(d, &atoms, (sx * sy).abs().sqrt());
}

/// Result of dragging handle `h` from `p` to `q`.
pub fn drag_handle(ed: &Editor, h: Handle, p: V, q: V) -> (Doc, Selection) {
    let mut d = ed.doc.clone();
    let s = ed.selection.clone();
    if let Some(f) = frame(ed) {
        match h {
            Handle::Rotate => {
                let angle = rotation_angle(ed, &f, p, q);
                rotate_doc(&mut d, &s, f.center, angle);
                // Ctrl+drag of the rotation handle turns the labels too.
                if ed.frame.mods.command || ed.frame.mods.ctrl {
                    crate::gestures::turn_labels(&mut d, &s, angle)
                }
            }
            Handle::Corner(_) | Handle::Side(_) => {
                let (sx, sy, anchor) = scale_factors(ed, &f, h, p, q);
                scale_doc(&mut d, &s, anchor, sx, sy)
            }
            Handle::Center => {}
        }
    }
    (d, s)
}

/// Status-bar text while a handle is dragged.
pub fn drag_status(ed: &Editor, p: V, q: V) -> Option<String> {
    let h = handle_at(ed, p)?;
    let f = frame(ed)?;
    Some(match h {
        Handle::Rotate => {
            let deg = rotation_angle(ed, &f, p, q).to_degrees();
            let dir = if deg > 0.05 {
                " clockwise"
            } else if deg < -0.05 {
                " counterclockwise"
            } else {
                ""
            };
            format!("Rotate {:.0}°{dir}", deg.abs())
        }
        Handle::Center => "Move center of rotation".into(),
        _ => {
            let (sx, sy, _) = scale_factors(ed, &f, h, p, q);
            if (sx - sy).abs() < 1e-4 {
                format!("Scale {:.0}%", sx * 100.)
            } else {
                format!("Scale {:.0}% × {:.0}%", sx * 100., sy * 100.)
            }
        }
    })
}

/// Alt+drag of the center "+": moves the center of rotation (snapping to
/// atoms). Returns true when the press started on the center.
pub fn move_center(ed: &mut Editor, p: V, q: V) -> bool {
    if !ed.frame.press_alt || handle_at(ed, p) != Some(Handle::Center) {
        return false;
    }
    let snap = ed
        .doc
        .atoms
        .iter()
        .map(|a| a.p)
        .filter(|a| (*a - q).length() * ed.zoom < 10.)
        .min_by(|a, b| (*a - q).length().total_cmp(&(*b - q).length()))
        .unwrap_or(q);
    ed.frame.center = Some((ed.selection.clone(), snap));
    true
}

/// Double-click on a handle opens the Rotate or Scale dialog.
pub fn handle_dialog(ed: &mut Editor, p: V) -> bool {
    match handle_at(ed, p) {
        Some(Handle::Rotate) => {
            ed.cmds.dialog = Some(Dialog::Rotate {
                degrees: 15.,
                clockwise: false,
            })
        }
        Some(Handle::Corner(_) | Handle::Side(_)) => {
            ed.cmds.dialog = Some(Dialog::Scale { percent: 100. })
        }
        _ => return false,
    }
    true
}

/// Lasso tool, or the Select tool with Alt held at the press, draws a lasso.
pub fn lasso_mode(ed: &Editor) -> bool {
    crate::hotkeys::lasso_active(ed.tool, ed.frame.press_alt)
}

/// Copy of the objects in `ids` moved by `delta`; the copy is selected.
pub fn duplicate(d: &Doc, ids: &Selection, delta: V) -> (Doc, Selection) {
    let mut out = d.clone();
    let atoms = ids.atom_set(d);
    let base = out.atoms.len();
    let mut index = vec![None; d.atoms.len()];
    for (n, &i) in atoms.iter().enumerate() {
        index[i] = Some(base + n);
        out.atoms.push(d.atoms[i].clone())
    }
    for (e, b) in d.bonds.iter().enumerate() {
        if let (Some(i), Some(j)) = (index[b.0], index[b.1]) {
            out.bonds.push(Bond(i, j, b.2));
            let m = d.meta(e);
            if m != Default::default() {
                *out.meta_mut(out.bonds.len() - 1) = m
            }
        }
    }
    // Delocalized ring circles (WP5) and chemical symbols (WP8) follow
    // their atoms into the copy.
    for r in &d.ring_circles {
        if let Some(m) = r.iter().map(|&i| index[i]).collect::<Option<Vec<_>>>() {
            out.ring_circles.push(m)
        }
    }
    let mut fills = Doc::default();
    crate::colors::copy_fills(d, &index, &mut fills);
    out.ring_fills.extend(fills.ring_fills);
    for s in &d.symbols {
        if let Some(Some(a)) = index.get(s.atom) {
            out.symbols.push(crate::symbols::Symbol { atom: *a, ..*s })
        }
    }
    crate::attach::copy(d, &index, &mut out);
    let mut copy = Selection {
        atoms: (base..out.atoms.len()).collect(),
        ..Default::default()
    };
    let first_note = out.notes.len();
    for &i in &ids.notes {
        copy.notes.push(out.notes.len());
        out.notes.push(d.notes[i].clone())
    }
    let first_figure = out.figures.len();
    for &i in &ids.figures {
        copy.figures.push(out.figures.len());
        out.figures.push(d.figures[i].clone())
    }
    // A duplicated spectrum links to the duplicated atoms, or keeps its
    // links to atoms that were not copied (R6-6).
    crate::spectrum::remap(&mut out.figures[first_figure..], |a| Some(index.get(a).copied().flatten().unwrap_or(a)));
    let first_arrow = out.arrows.len();
    for &i in &ids.arrows {
        copy.arrows.push(out.arrows.len());
        out.arrows.push(d.arrows[i].clone())
    }
    crate::gestures::finish_duplicate(d, ids, &index, &mut out, first_arrow);
    crate::linked::copy_flags(d, &mut out, |a| index.get(a).copied().flatten());
    copy.map(&mut out, |p| p + delta);
    // Duplicated linked captions describe the copies (WP-B).
    crate::linked::remap(&mut out.notes[first_note..], |a| index.get(a).copied().flatten());
    (out, copy)
}

/// Merges each `(keep, gone)` pair: bonds of `gone` move to `keep`, a bond
/// between them disappears, duplicates are dropped and `gone` is removed
/// (keep's label wins). Returns the new index of every old atom.
pub fn merge_atoms(d: &mut Doc, pairs: &[(usize, usize)]) -> Vec<usize> {
    let n = d.atoms.len();
    let mut to: Vec<usize> = (0..n).collect();
    for &(keep, gone) in pairs {
        to[gone] = keep
    }
    for b in &mut d.bonds {
        b.0 = to[b.0];
        b.1 = to[b.1]
    }
    let mut seen = std::collections::HashSet::new();
    let mut drop = vec![];
    for (e, b) in d.bonds.iter().enumerate() {
        if b.0 == b.1 || !seen.insert((b.0.min(b.1), b.0.max(b.1))) {
            drop.push(e)
        }
    }
    for e in drop.into_iter().rev() {
        d.remove_bond(e)
    }
    // Attachment records follow their merged atoms instead of losing them.
    for a in &mut d.attachments {
        for x in a.atoms.iter_mut() {
            *x = to[*x]
        }
        a.atoms.sort_unstable();
        a.atoms.dedup();
        a.atoms.retain(|&x| x != a.node)
    }
    let mut gone: Vec<usize> = pairs.iter().map(|p| p.1).collect();
    // `Doc::remove` also takes attachment nodes left without atoms: count
    // them so the returned indices stay right.
    crate::attach::removal(d, &mut gone);
    gone.sort_unstable();
    gone.dedup();
    d.remove(gone.clone());
    let map: Vec<usize> = (0..n)
        .map(|i| to[i] - gone.partition_point(|&g| g < to[i]))
        .collect();
    // Linked captions follow their atoms through the merge (review R11).
    let hint = (0..n).map(|i| gone.binary_search(&to[i]).is_err().then_some(map[i])).collect();
    crate::linked::note_merge(n, hint, d);
    map
}

/// After a move: atoms of `ids` dropped onto other atoms merge into them.
pub fn merge_dropped(d: &mut Doc, ids: &mut Selection, zoom: f32) {
    let moved = ids.atom_set(d);
    if moved.is_empty() {
        return;
    }
    let mut pairs: Vec<(usize, usize)> = vec![];
    for &m in &moved {
        let p = d.atoms[m].p;
        let target = (0..d.atoms.len())
            .filter(|j| moved.binary_search(j).is_err() && !pairs.iter().any(|x| x.0 == *j))
            .map(|j| (j, (d.atoms[j].p - p).length()))
            .filter(|&(j, dist)| dist < crate::bonds::atom_radius(d, j, zoom))
            .min_by(|a, b| a.1.total_cmp(&b.1));
        if let Some((j, _)) = target {
            pairs.push((j, m))
        }
    }
    if pairs.is_empty() {
        return;
    }
    let gone: Vec<usize> = pairs.iter().map(|x| x.1).collect();
    let mut s = ids.normalized(d);
    let map = merge_atoms(d, &pairs);
    s.atoms = moved
        .iter()
        .filter(|i| !gone.contains(i))
        .map(|&i| map[i])
        .filter(|&j| j < d.atoms.len())
        .collect();
    *ids = s
}

/// Shift+drag on an atom with a bond tool moves just that atom (and merges
/// it into an atom it is dropped on).
pub fn bond_tool_move(ed: &Editor, p: V, q: V, shift: bool) -> Option<(Doc, Selection)> {
    if !shift || !matches!(ed.tool, Tool::Draw(_)) {
        return None;
    }
    let Hit::Node(i) = hit_zoom(&ed.doc, p, ed.zoom) else {
        return None;
    };
    let mut d = ed.doc.clone();
    let mut ids = Selection {
        atoms: vec![i],
        ..Default::default()
    };
    ids.map(&mut d, |a| a + (q - p));
    if (q - p).length() >= 5. {
        merge_dropped(&mut d, &mut ids, ed.zoom)
    }
    Some((d, Selection::default()))
}

/// What a double-click selects: the whole structure, or the outermost group.
pub fn double_click(ed: &Editor, q: V) -> Option<Selection> {
    let d = &ed.doc;
    let mut one = Selection::default();
    let mut s = Selection::default();
    match hit_zoom(d, q, ed.zoom) {
        Hit::Node(i) => {
            one.atoms = vec![i];
            s.atoms = d.component(i)
        }
        Hit::Edge(i) => {
            one.atoms = vec![d.bonds[i].0];
            s.atoms = d.component(d.bonds[i].0)
        }
        Hit::Note(i) => one.notes = vec![i],
        Hit::Arr(i) => one.arrows = vec![i],
        Hit::Graphic(i) => one.figures = vec![i],
        Hit::Empty => return None,
    }
    if let Some(g) = groups::whole_group(d, &one) {
        return Some(g);
    }
    if s.atoms.is_empty() {
        s = one
    }
    s.atoms.sort_unstable();
    Some(s)
}

/// Connected structures, each sorted, in document order.
pub fn structures(d: &Doc) -> Vec<Vec<usize>> {
    let mut seen = vec![false; d.atoms.len()];
    let mut out = vec![];
    for i in 0..d.atoms.len() {
        if !seen[i] {
            let mut c = d.component(i);
            c.sort_unstable();
            for &j in &c {
                seen[j] = true
            }
            out.push(c)
        }
    }
    out
}

/// Tab / Shift+Tab: select the next or previous structure. With nothing
/// selected it starts at the structure under the hotspot, else the first.
pub fn cycle(ed: &mut Editor, forward: bool) {
    let comps = structures(&ed.doc);
    if comps.is_empty() {
        return;
    }
    let n = comps.len();
    let current = ed
        .selection
        .atom_set(&ed.doc)
        .first()
        .and_then(|a| comps.iter().position(|c| c.contains(a)));
    let pick = match current {
        Some(k) if forward => (k + 1) % n,
        Some(k) => (k + n - 1) % n,
        None => {
            let hot = ed
                .hotspot
                .and_then(|h| match hit_zoom(&ed.doc, h, ed.zoom) {
                    Hit::Node(i) => Some(i),
                    Hit::Edge(e) => Some(ed.doc.bonds[e].0),
                    _ => None,
                });
            match hot.and_then(|a| comps.iter().position(|c| c.contains(&a))) {
                Some(k) => k,
                None if forward => 0,
                None => n - 1,
            }
        }
    };
    ed.selection = Selection {
        atoms: comps[pick].clone(),
        ..Default::default()
    };
    ed.status = format!("Structure {} of {n}", pick + 1)
}

/// Rotates the selection about its center of rotation.
pub fn rotate_now(ed: &mut Editor, angle: f32) {
    let Some(f) = bounds_frame(ed) else { return };
    let mut d = ed.doc.clone();
    rotate_doc(&mut d, &ed.selection.clone(), f.center, angle);
    ed.change(d)
}

/// Alt+Up/Down rotates 15° counterclockwise/clockwise, Alt+Left/Right 1°;
/// Tab and Shift+Tab cycle through structures with a selection tool.
pub fn keys(ed: &mut Editor, c: &Context) -> bool {
    let m = c.input(|i| i.modifiers);
    let ctrl = m.command || m.ctrl;
    if m.alt && !m.shift && !ctrl && ed.selection.len() > 0 {
        for (k, deg) in [
            (Key::ArrowUp, -15.),
            (Key::ArrowDown, 15.),
            (Key::ArrowLeft, -1.),
            (Key::ArrowRight, 1.),
        ] {
            if c.input(|i| i.key_pressed(k)) {
                ed.rotate_selection(f32::to_radians(deg));
                return true;
            }
        }
    }
    if !m.alt
        && !ctrl
        && matches!(ed.tool, Tool::Select | Tool::Lasso)
        && c.input(|i| i.key_pressed(Key::Tab))
    {
        cycle(ed, !m.shift);
        return true;
    }
    // Esc deselects everything and keeps the current tool.
    if !m.alt && !ctrl && c.input(|i| i.key_pressed(Key::Escape)) {
        ed.selection = Default::default();
        ed.start = None;
        ed.lasso.clear();
        return true;
    }
    false
}

/// Similarity transform taking `u0` to `v0` and `u1` to `v1`.
fn similarity(u0: V, u1: V, v0: V, v1: V) -> impl Fn(V) -> V {
    let (du, dv) = (u1 - u0, v1 - v0);
    let k = dv.length() / du.length().max(1e-6);
    let r = Rot2::from_angle(dv.angle() - du.angle());
    move |z| v0 + r * (z - u0) * k
}

fn centroid(d: &Doc, ids: &[usize]) -> V {
    ids.iter()
        .map(|&i| d.atoms[i].p)
        .fold(V::ZERO, |a, b| a + b)
        / ids.len().max(1) as f32
}

/// Ctrl+J. Two atoms: the second structure moves onto the first and the
/// atoms merge. Two bonds: the second structure is laid over the first bond
/// (on the far side) and both atom pairs merge. Otherwise overlapping
/// selected atoms merge; three or more apart join at the first selected
/// (`crate::gestures::join_many`).
pub fn join(ed: &mut Editor) {
    let mut d = ed.doc.clone();
    let s = &ed.selection;
    let mut ids = s.atoms.clone();
    ids.sort_unstable();
    let mut pairs = vec![];
    if s.bonds.len() == 2 && s.atoms.is_empty() {
        let (b1, b2) = (d.bonds[s.bonds[0]].clone(), d.bonds[s.bonds[1]].clone());
        let comp = d.component(b2.0);
        if comp.contains(&b1.0) {
            ed.status = "Join: the bonds must belong to different structures".into();
            return;
        }
        let keep = d.component(b1.0);
        let (a1, a2) = (d.atoms[b1.0].p, d.atoms[b1.1].p);
        let side = |p: V| (a2 - a1).x * (p - a1).y - (a2 - a1).y * (p - a1).x;
        let keep_side = side(centroid(&d, &keep));
        let (c1, c2) = (d.atoms[b2.0].p, d.atoms[b2.1].p);
        let mut best = None;
        for (flip, (u0, u1)) in [(false, (c1, c2)), (true, (c2, c1))] {
            let t = similarity(u0, u1, a1, a2);
            let moved = comp
                .iter()
                .map(|&j| t(d.atoms[j].p))
                .fold(V::ZERO, |a, b| a + b)
                / comp.len() as f32;
            let score = side(moved) * keep_side;
            if best.is_none_or(|(s, _)| score < s) {
                best = Some((score, flip))
            }
        }
        let flip = best.is_some_and(|b| b.1);
        let (u0, u1) = if flip { (c2, c1) } else { (c1, c2) };
        let t = similarity(u0, u1, a1, a2);
        for &j in &comp {
            d.atoms[j].p = t(d.atoms[j].p)
        }
        if flip {
            pairs = vec![(b1.0, b2.1), (b1.1, b2.0)]
        } else {
            pairs = vec![(b1.0, b2.0), (b1.1, b2.1)]
        }
    } else if ids.len() == 2 {
        let (keep, gone) = (ids[0], ids[1]);
        let comp = d.component(gone);
        if !comp.contains(&keep) {
            let delta = d.atoms[keep].p - d.atoms[gone].p;
            for j in comp {
                d.atoms[j].p += delta
            }
        }
        pairs.push((keep, gone))
    } else if let Some(p) = crate::gestures::join_many(&mut d, &s.atoms) {
        pairs = p
    } else {
        for (x, &i) in ids.iter().enumerate() {
            for &j in &ids[x + 1..] {
                if (d.atoms[i].p - d.atoms[j].p).length() < 11.
                    && !pairs
                        .iter()
                        .any(|&(a, b)| b == i || b == j || a == j || a == i)
                {
                    pairs.push((i, j))
                }
            }
        }
    }
    if pairs.is_empty() {
        ed.status = "Nothing to join: select two or more atoms, two bonds or overlapping atoms".into();
        return;
    }
    merge_atoms(&mut d, &pairs);
    ed.selection = Default::default();
    ed.change(d)
}

/// Selected objects as units for Align and Distribute: (what moves, the
/// reference rectangle). A partly selected structure moves whole but only
/// its selected part counts as reference; grouped objects move together.
pub fn objects(ed: &Editor) -> Vec<(Selection, Rect)> {
    let d = &ed.doc;
    if !valid(d, &ed.selection) {
        return vec![];
    }
    let s = ed.selection.normalized(d);
    let bounds = |pts: &mut dyn Iterator<Item = V>| {
        let mut r = Rect::NOTHING;
        for p in pts {
            r.extend_with(p.to_pos2())
        }
        r
    };
    let mut units: Vec<(Selection, Rect, Option<usize>)> = vec![];
    let mut seen = vec![false; d.atoms.len()];
    for &i in &s.atoms {
        if seen[i] {
            continue;
        }
        let mut comp = d.component(i);
        comp.sort_unstable();
        for &j in &comp {
            seen[j] = true
        }
        let part: Vec<usize> = comp
            .iter()
            .copied()
            .filter(|j| s.atoms.contains(j))
            .collect();
        let r = bounds(&mut part.iter().map(|&j| d.atoms[j].p));
        let g = groups::outermost(d, groups::Kind::Atom, i);
        units.push((
            Selection {
                atoms: comp,
                ..Default::default()
            },
            r,
            g,
        ))
    }
    for &i in &s.notes {
        let r = d.notes[i].layout(d.style).0;
        let g = groups::outermost(d, groups::Kind::Note, i);
        let sel = Selection {
            notes: vec![i],
            ..Default::default()
        };
        units.push((sel, r, g))
    }
    for &i in &s.figures {
        let r = bounds(&mut d.figures[i].paths().into_iter().flatten());
        let g = groups::outermost(d, groups::Kind::Figure, i);
        let sel = Selection {
            figures: vec![i],
            ..Default::default()
        };
        units.push((sel, r, g))
    }
    for &i in &s.arrows {
        let r = bounds(&mut d.arrows[i].path().into_iter());
        let g = groups::outermost(d, groups::Kind::Arrow, i);
        let sel = Selection {
            arrows: vec![i],
            ..Default::default()
        };
        units.push((sel, r, g))
    }
    let mut out: Vec<(Selection, Rect, Option<usize>)> = vec![];
    for (sel, r, g) in units {
        match out.iter_mut().find(|u| g.is_some() && u.2 == g) {
            Some(u) => {
                u.0.atoms.extend(sel.atoms);
                u.0.notes.extend(sel.notes);
                u.0.figures.extend(sel.figures);
                u.0.arrows.extend(sel.arrows);
                u.1 = u.1.union(r)
            }
            None => out.push((sel, r, g)),
        }
    }
    out.into_iter().map(|u| (u.0, u.1)).collect()
}

#[derive(Clone, Copy, PartialEq, Eq, Debug)]
pub enum Edge {
    Left,
    HCenter,
    Right,
    Top,
    VCenter,
    Bottom,
}

/// Aligns every unit to the selected object highest on the page.
pub fn align(ed: &mut Editor, edge: Edge) {
    let objs = objects(ed);
    let Some(reference) = objs
        .iter()
        .min_by(|a, b| a.1.min.y.total_cmp(&b.1.min.y))
        .map(|o| o.1)
    else {
        return;
    };
    let mut d = ed.doc.clone();
    for (sel, r) in objs {
        let delta = match edge {
            Edge::Left => vec2(reference.min.x - r.min.x, 0.),
            Edge::HCenter => vec2(reference.center().x - r.center().x, 0.),
            Edge::Right => vec2(reference.max.x - r.max.x, 0.),
            Edge::Top => vec2(0., reference.min.y - r.min.y),
            Edge::VCenter => vec2(0., reference.center().y - r.center().y),
            Edge::Bottom => vec2(0., reference.max.y - r.max.y),
        };
        sel.map(&mut d, |p| p + delta)
    }
    ed.change(d)
}

/// Equal gaps between three or more units; the outermost ones stay.
pub fn distribute(ed: &mut Editor, horizontal: bool) {
    let axis = |r: &Rect| {
        if horizontal {
            (r.min.x, r.max.x)
        } else {
            (r.min.y, r.max.y)
        }
    };
    let mut objs = objects(ed);
    if objs.len() < 3 {
        return;
    }
    objs.sort_by(|a, b| {
        let (x, y) = (axis(&a.1), axis(&b.1));
        (x.0 + x.1).total_cmp(&(y.0 + y.1))
    });
    let n = objs.len();
    let (first, last) = (axis(&objs[0].1), axis(&objs[n - 1].1));
    let widths: f32 = objs.iter().map(|o| axis(&o.1).1 - axis(&o.1).0).sum();
    let gap = ((last.1 - first.0) - widths) / (n - 1) as f32;
    let mut d = ed.doc.clone();
    let mut cursor = first.1 + gap;
    for (sel, r) in &objs[1..n - 1] {
        let (lo, hi) = axis(r);
        let shift = cursor - lo;
        let delta = if horizontal {
            vec2(shift, 0.)
        } else {
            vec2(0., shift)
        };
        sel.map(&mut d, |p| p + delta);
        cursor += hi - lo + gap
    }
    ed.change(d)
}

fn reorder<T: Clone>(v: &mut [T], selected: &mut Vec<usize>, front: bool) -> Vec<usize> {
    let mut order: Vec<usize> = (0..v.len()).collect();
    order.sort_by_key(|i| selected.contains(i) == front);
    let old = v.to_vec();
    let mut new_of_old = vec![0; v.len()];
    let mut picked = vec![];
    for (to, &from) in order.iter().enumerate() {
        new_of_old[from] = to;
        if selected.contains(&from) {
            picked.push(to)
        }
        v[to] = old[from].clone()
    }
    *selected = picked;
    new_of_old
}

/// Bring to Front / Send to Back for every selected object; selected bonds
/// (or bonds inside selected structures) change their crossing order.
pub fn restack(ed: &mut Editor, front: bool) {
    let mut d = ed.doc.clone();
    let mut s = ed.selection.clone();
    restack_z(&mut d, &s, front);
    let map = reorder(&mut d.figures, &mut s.figures, front);
    groups::permute(&mut d, groups::Kind::Figure, &map);
    // A caption read from ChemDraw leaves its original place in the
    // drawing order (R9 review).
    for &i in &s.notes {
        if let Some(h) = d.notes.get(i).map(|c| c.2.keep) {
            let h = crate::resave::restacked(&mut d, h);
            d.notes[i].2.keep = h
        }
    }
    let map = reorder(&mut d.notes, &mut s.notes, front);
    groups::permute(&mut d, groups::Kind::Note, &map);
    let map = reorder(&mut d.arrows, &mut s.arrows, front);
    groups::permute(&mut d, groups::Kind::Arrow, &map);
    for e in 0..d.bonds.len() {
        let b = &d.bonds[e];
        if s.bonds.contains(&e) || (s.atoms.contains(&b.0) && s.atoms.contains(&b.1)) {
            if front {
                d.bring_front(e)
            } else {
                d.send_back(e)
            }
        }
    }
    ed.selection = s;
    ed.change(d)
}

/// The ChemDraw drawing order kept from a file (R8-V `Z`) follows Bring to
/// Front and Send to Back: a selected arrow or symbol goes over every
/// shape (no `Z`, drawn on top) or under all of them, and a selected shape
/// takes a `Z` past every other object's, so arrows and symbols read from
/// the file are drawn under or over it accordingly.
fn restack_z(d: &mut Doc, s: &crate::selection::Selection, front: bool) {
    let zs = d
        .figures
        .iter()
        .map(|f| f.look.z)
        .chain(d.arrows.iter().map(|a| a.5.z))
        .chain(d.symbols.iter().map(|y| y.z))
        .flatten();
    let (lo, hi) = zs.fold((i64::MAX, i64::MIN), |(lo, hi), z| (lo.min(z), hi.max(z)));
    if lo > hi {
        // Nothing has a drawing order: Bondpaper's own stacking applies.
        return;
    }
    let edge = if front { None } else { Some(lo.saturating_sub(1)) };
    for &i in &s.arrows {
        if let Some(a) = d.arrows.get_mut(i) {
            a.5.z = edge
        }
    }
    for &i in &s.symbols {
        if let Some(y) = d.symbols.get_mut(i) {
            y.z = edge
        }
    }
    let shape = Some(if front { hi.saturating_add(1) } else { lo.saturating_sub(1) });
    for &i in &s.figures {
        if let Some(f) = d.figures.get_mut(i) {
            f.look.z = shape
        }
    }
}

/// Bond lengths inside the selection, median.
fn median_bond(ed: &Editor) -> Option<f32> {
    let d = &ed.doc;
    let atoms = ed.selection.atom_set(d);
    let mut v: Vec<f32> = d
        .bonds
        .iter()
        .filter(|b| atoms.binary_search(&b.0).is_ok() && atoms.binary_search(&b.1).is_ok())
        .map(|b| (d.atoms[b.0].p - d.atoms[b.1].p).length())
        .filter(|l| *l > 1e-3)
        .collect();
    v.sort_by(f32::total_cmp);
    (!v.is_empty()).then(|| v[v.len() / 2])
}

/// Scale factor chosen in the Scale dialog.
pub fn scale_factor(ed: &Editor, percent: f32) -> f32 {
    let target = match ed.frame.scale_mode {
        ScaleMode::Percent => return percent / 100.,
        ScaleMode::MedianToFixed => ed.doc.bond_length(),
        ScaleMode::MedianTo => ed.frame.scale_length,
    };
    match median_bond(ed) {
        Some(m) if target > 0. => target / m,
        _ => 1.,
    }
}

/// Extra controls of the Scale dialog.
pub fn scale_options(ui: &mut egui::Ui, st: &mut FrameState, fixed: f32) {
    if st.scale_length <= 0. {
        st.scale_length = fixed
    }
    ui.radio_value(&mut st.scale_mode, ScaleMode::Percent, "By percentage");
    ui.radio_value(
        &mut st.scale_mode,
        ScaleMode::MedianToFixed,
        format!("Median bond to the fixed length ({fixed:.0})"),
    );
    ui.horizontal(|ui| {
        ui.radio_value(&mut st.scale_mode, ScaleMode::MedianTo, "Median bond to");
        ui.add(egui::DragValue::new(&mut st.scale_length).range(1.0..=1000.));
    });
}

/// Selection painting (contract C4): atom and bond highlights and the frame.
pub fn paint_handles(ed: &Editor, d: &Doc, painter: &Painter, o: Pos2, z: f32) {
    let to = |v: V| o + v * z;
    for &i in &ed.selection.atoms {
        if let Some(a) = d.atoms.get(i) {
            painter.circle_filled(to(a.p), 12. * z, Color32::from_rgb(191, 220, 255));
        }
    }
    for &e in &ed.selection.bonds {
        if let Some(b) = d.bonds.get(e) {
            if let (Some(a), Some(c)) = (d.atoms.get(b.0), d.atoms.get(b.1)) {
                painter.line_segment(
                    [to(a.p), to(c.p)],
                    Stroke::new(14. * z, Color32::from_rgb(191, 220, 255)),
                );
            }
        }
    }
    if ed.start.is_some() {
        return;
    }
    let Some(f) = frame(ed) else { return };
    let rect = Rect::from_min_max(to(f.rect.min.to_vec2()), to(f.rect.max.to_vec2()));
    let thin = Stroke::new(1., BLUE.gamma_multiply(0.7));
    painter.rect_stroke(rect, 0., thin, egui::StrokeKind::Middle);
    let top = to(f.side(0));
    let knob = to(f.pos(Handle::Rotate));
    painter.line_segment([top, knob], thin);
    painter.circle(knob, 4.5, Color32::WHITE, Stroke::new(1.3, BLUE));
    for c in 0..4 {
        let p = to(f.corner(c));
        painter.rect(
            Rect::from_center_size(p, vec2(7., 7.)),
            0.,
            Color32::WHITE,
            Stroke::new(1.3, BLUE),
            egui::StrokeKind::Middle,
        );
    }
    for s in 0..4 {
        let p = to(f.side(s));
        painter.rect_filled(Rect::from_center_size(p, vec2(5., 5.)), 0., BLUE);
    }
    let c = to(f.center);
    let plus = Stroke::new(1.3, BLUE);
    painter.line_segment([c - vec2(5., 0.), c + vec2(5., 0.)], plus);
    painter.line_segment([c - vec2(0., 5.), c + vec2(0., 5.)], plus);
}

#[cfg(test)]
mod tests;
