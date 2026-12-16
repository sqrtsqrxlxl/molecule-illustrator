//! Placing a drawing that comes from outside the document (Edit ▸ Insert
//! File, Paste of another program's drawing, Convert Name to Structure,
//! pasted text) beside the current drawing (R5-6).
//!
//! Every part of the incoming drawing moves together: structures, captions,
//! shapes, arrows, free symbols, TLC plates, gels, tables and data captions
//! at absolute positions. The place is chosen so that no coordinate leaves
//! the ±1e6 range that `.bond` files accept (`Doc::validate`): right of the
//! drawing first, then below, left, above, and as a last resort centred on
//! the origin.
use crate::model::Doc;
use eframe::egui::{vec2, Vec2 as V};

/// Largest absolute coordinate a saved drawing may hold (`Doc::validate`).
pub const COORD_LIMIT: f32 = 1e6;
/// Room kept inside the limit for labels, paste offsets and later nudges.
const MARGIN: f32 = 1000.;
/// Gap between the drawing and the inserted one.
const GAP: f32 = 60.;

/// True when the drawing has anything that takes space on the canvas.
pub fn occupied(d: &Doc) -> bool {
    !(d.atoms.is_empty()
        && d.notes.is_empty()
        && d.figures.is_empty()
        && d.arrows.is_empty()
        && d.plates.is_empty()
        && d.gels.is_empty()
        && d.tables.is_empty()
        && crate::symbols::free_ids(d).is_empty())
}

/// Translation for `incoming` so that, after Paste adds `shift`, it sits
/// beside the drawing in `doc` and inside the coordinate limit.
pub fn placement(doc: &Doc, incoming: &Doc, shift: V) -> V {
    if !occupied(incoming) {
        return V::ZERO;
    }
    let (lo_in, hi_in) = incoming.drawing_bounds();
    let bound = COORD_LIMIT - MARGIN;
    let fits = |delta: V| {
        let (lo, hi) = (lo_in + delta + shift, hi_in + delta + shift);
        lo.is_finite() && hi.is_finite() && lo.min_elem() > -bound && hi.max_elem() < bound
    };
    let centred = -(lo_in + hi_in) * 0.5 - shift;
    if !occupied(doc) {
        return if fits(V::ZERO) { V::ZERO } else { centred };
    }
    let (lo, hi) = doc.drawing_bounds();
    [
        vec2(hi.x - lo_in.x + GAP, 0.),
        vec2(lo.x - lo_in.x, hi.y - lo_in.y + GAP),
        vec2(lo.x - hi_in.x - GAP, 0.),
        vec2(lo.x - lo_in.x, lo.y - hi_in.y - GAP),
    ]
    .into_iter()
    .find(|&delta| fits(delta))
    .unwrap_or(centred)
}

/// Moves every positioned object of `d` by `delta`.
pub fn translate(d: &mut Doc, delta: V) {
    if delta == V::ZERO || !delta.is_finite() {
        return;
    }
    crate::selection::Selection::all(d).map(d, |v: V| v + delta);
    for p in &mut d.plates {
        p.translate(delta)
    }
    for g in &mut d.gels {
        g.translate(delta)
    }
    for t in &mut d.tables {
        t.p += delta
    }
    for da in &mut d.data_attachments {
        if let crate::annotate::Place::Absolute(v) = da.place {
            da.place = crate::annotate::Place::Absolute(v + delta)
        }
    }
}

/// Paste of the objects `Editor::paste` does not copy itself: TLC plates,
/// gels, tables and stoichiometry grids (whose arrows start at
/// `first_arrow` in `d`). They move by `delta` like the rest of the paste.
pub fn paste_extras(d: &mut Doc, clip: &mut Doc, delta: V, first_arrow: usize) {
    for p in &mut clip.plates {
        p.translate(delta);
        d.plates.push(p.clone())
    }
    for g in &mut clip.gels {
        g.translate(delta);
        d.gels.push(g.clone())
    }
    for t in &mut clip.tables {
        t.p += delta;
        d.tables.push(t.clone())
    }
    let arrows = clip.arrows.len();
    for g in clip.grids.iter().filter(|g| g.arrow < arrows) {
        let mut g = g.clone();
        g.arrow += first_arrow;
        d.grids.push(g)
    }
}
