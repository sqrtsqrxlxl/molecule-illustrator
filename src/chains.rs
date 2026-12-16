//! Acyclic chain and snaking chain tools.
//!
//! Acyclic chain: dragging draws a zig-zag along the drag direction with a
//! live atom count at the pointer; clicking opens the Add Chain dialog;
//! Alt+click repeats the last length; dragging back over the start flips the
//! zig-zag phase; holding Ctrl while dragging keeps the length and only turns
//! the chain. Snaking chain: atoms follow the pointer path, one per bond
//! length travelled.
use crate::{
    editor::{Editor, Tool},
    model::*,
    rings::{target, Target},
};
use eframe::egui::{emath::Rot2, vec2, Align2, Context, FontId, Key, Painter, Pos2, Vec2 as V};
use std::f32::consts::PI;

#[derive(Default)]
pub struct ChainState {
    /// Atom count of the last chain added from the dialog (0 = none yet).
    pub last: usize,
    origin: Option<V>,
    away: bool,
    /// Zig-zag phase flipped by dragging back over the start.
    pub flip: bool,
    /// Bond count held while Ctrl is down.
    pub lock: Option<usize>,
    /// Pointer path of the current snaking-chain drag.
    pub path: Vec<V>,
    pub dialog: Option<Dialog>,
}
pub struct Dialog {
    pub at: V,
    pub text: String,
    focus: bool,
}
fn is_chain(t: Tool) -> bool {
    matches!(t, Tool::Chain | Tool::Snake)
}
/// Angle between successive bond directions of a zig-zag (60° for the
/// default 120° chain angle).
fn turn_angle(d: &Doc) -> f32 {
    PI - d.style.chain_angle.clamp(90., 180.).to_radians()
}
/// Zig-zag positions after `start`: `bonds` bonds of length `len`, the first
/// along `first`, each next one turned by `turn` alternately.
pub fn zigzag(start: V, first: V, turn: f32, bonds: usize, len: f32) -> Vec<V> {
    let second = Rot2::from_angle(turn) * first;
    let mut p = start;
    (0..bonds)
        .map(|k| {
            p += if k % 2 == 0 { first } else { second } * len;
            p
        })
        .collect()
}
/// Link a chain from `start` (an existing atom, or a new atom at a point)
/// through `points`; returns the chain atoms.
fn build(d: &mut Doc, start: Result<usize, V>, points: &[V]) -> Vec<usize> {
    let mut prev = start.unwrap_or_else(|p| d.vertex(p));
    let mut ids = vec![prev];
    for &pt in points {
        let b = d.vertex(pt);
        if b != prev {
            d.link(prev, b, 1);
            ids.push(b);
            prev = b
        }
    }
    ids
}
/// Add a chain of `n` new carbon atoms: from atom-free point `p` the chain
/// runs to the right; from an atom it continues the zig-zag.
pub fn add_chain(d: &mut Doc, t: Target, p: V, n: usize) -> Vec<usize> {
    let len = d.bond_length();
    let dev = turn_angle(d);
    match t {
        Target::Atom(i) => {
            let a = d.atoms[i].p;
            let first = d.sprout_dir(i).normalized();
            let g = crate::bonds::Graph::new(d);
            let turn = match g.adj[i].as_slice() {
                [(nb, _)] => {
                    let back = (a - d.atoms[*nb].p).normalized();
                    if (Rot2::from_angle(dev) * first).dot(back)
                        >= (Rot2::from_angle(-dev) * first).dot(back)
                    {
                        dev
                    } else {
                        -dev
                    }
                }
                _ => dev,
            };
            let pts = zigzag(a, first, turn, n, len);
            build(d, Ok(i), &pts)
        }
        _ => {
            let first = Rot2::from_angle(-dev / 2.) * vec2(1., 0.);
            let pts = zigzag(p, first, dev, n.saturating_sub(1), len);
            build(d, Err(p), &pts)
        }
    }
}
/// Start (atom or point) and the zig-zag points of a chain dragged from `p`
/// to `q`.
fn drag_plan(e: &Editor, d: &Doc, p: V, q: V, free: bool) -> (Result<usize, V>, Vec<V>) {
    let len = d.bond_length();
    let (start, a) = match target(d, p, e.zoom) {
        Target::Atom(i) => (Ok(i), d.atoms[i].p),
        _ => (Err(p), p),
    };
    let v = q - a;
    if e.tool == Tool::Snake {
        return (start, snake_points(a, &snake_path(e, p, q), len));
    }
    // Ctrl+Alt (Fixed Lengths off, Fixed Angles on) reverses the chain.
    let reverse = crate::gestures::chain_reversed(e, free);
    let v = if reverse { -v } else { v };
    let axis = if !reverse && (free || !e.bond_tools.fixed_angles) {
        v.normalized()
    } else {
        let step = PI / 12.;
        V::angled((v.angle() / step).round() * step)
    };
    let dev = turn_angle(d);
    let step = len * (dev / 2.).cos();
    let bonds = e
        .ring_tools
        .chain
        .lock
        .unwrap_or_else(|| (v.length() / step).round().clamp(1., 200.) as usize);
    let s = if e.ring_tools.chain.flip { -1. } else { 1. };
    let first = Rot2::from_angle(-s * dev / 2.) * axis;
    (start, zigzag(a, first, s * dev, bonds, len))
}
fn snake_path(e: &Editor, p: V, q: V) -> Vec<V> {
    let s = &e.ring_tools.chain;
    let mut path = if s.origin == Some(p) && !s.path.is_empty() {
        s.path.clone()
    } else {
        vec![p]
    };
    path.push(q);
    path
}
/// Atoms along `path`, one each time the path has advanced a bond length
/// from the previous atom.
pub fn snake_points(start: V, path: &[V], len: f32) -> Vec<V> {
    let mut last = start;
    let mut out = vec![];
    for &pt in path {
        while (pt - last).length() >= len && out.len() < 400 {
            last += (pt - last).normalized() * len;
            out.push(last)
        }
    }
    out
}
/// Chain-tool part of `Editor::gesture`.
pub fn gesture(e: &Editor, d: &mut Doc, p: V, q: V, free: bool) {
    if (q - p).length() < 5. {
        let last = e.ring_tools.chain.last;
        if free && last > 0 {
            add_chain(d, target(d, p, e.zoom), p, last);
        }
        // A plain click opens the Add Chain dialog on release.
        return;
    }
    let (start, pts) = drag_plan(e, d, p, q, free);
    build(d, start, &pts);
}
/// Per-frame drag tracking: phase flip, Ctrl length lock, snake path.
pub fn track(e: &mut Editor, q: V) {
    let tool = e.tool;
    let len = e.doc.bond_length();
    let start = e.start;
    let ctrl = e.ring_tools.ctrl && !crate::gestures::chain_reversed(e, e.frame.mods.alt);
    let anchor = start.map(|p| match target(&e.doc, p, e.zoom) {
        Target::Atom(i) => e.doc.atoms[i].p,
        _ => p,
    });
    let count = match (start, is_chain(tool)) {
        (Some(p), true) if ctrl && e.ring_tools.chain.lock.is_none() => {
            Some(drag_plan(e, &e.doc, p, q, false).1.len())
        }
        _ => None,
    };
    let s = &mut e.ring_tools.chain;
    let (Some(p), true) = (start, is_chain(tool)) else {
        s.origin = None;
        s.away = false;
        s.flip = false;
        s.lock = None;
        s.path.clear();
        return;
    };
    if s.origin != Some(p) {
        s.origin = Some(p);
        s.away = false;
        s.flip = false;
        s.lock = None;
        s.path = vec![p];
    }
    let dist = (q - anchor.unwrap_or(p)).length();
    if dist > 0.6 * len {
        s.away = true
    } else if s.away && dist < 0.3 * len {
        s.flip ^= true;
        s.away = false
    }
    if !ctrl {
        s.lock = None
    } else if s.lock.is_none() {
        s.lock = count.filter(|n| *n > 0)
    }
    if tool == Tool::Snake
        && s.path.len() < 4096
        && s.path.last().is_none_or(|l| (q - *l).length() > 1.)
    {
        s.path.push(q)
    }
}
/// Mouse release: a plain click with a chain tool opens the Add Chain
/// dialog. Returns true when the release was handled here.
pub fn release(e: &mut Editor, p: V, q: V, free: bool) -> bool {
    if !is_chain(e.tool) || (q - p).length() >= 5. || (free && e.ring_tools.chain.last > 0) {
        return false;
    }
    let last = e.ring_tools.chain.last;
    e.ring_tools.chain.dialog = Some(Dialog {
        at: p,
        text: if last > 0 {
            last.to_string()
        } else {
            "6".into()
        },
        focus: true,
    });
    true
}
/// Live atom count next to the pointer while dragging a chain.
pub fn overlay(e: &Editor, painter: &Painter, o: Pos2, z: f32, q: V, free: bool) {
    let Some(p) = e.start else { return };
    if !is_chain(e.tool) || (q - p).length() < 5. {
        return;
    }
    let (start, pts) = drag_plan(e, &e.doc, p, q, free);
    let n = pts.len() + usize::from(start.is_err());
    let at = pts.last().copied().unwrap_or(q);
    painter.text(
        o + (at + vec2(14., -14.)) * z,
        Align2::LEFT_BOTTOM,
        n.to_string(),
        FontId::proportional(13.),
        crate::render::BLUE,
    );
}
impl Editor {
    /// Add a chain of `n` carbons at `at` (from the atom there, if any).
    pub fn add_chain(&mut self, at: V, n: usize) {
        let n = n.clamp(1, 200);
        self.ring_tools.chain.last = n;
        let mut d = self.doc.clone();
        let t = target(&d, at, self.zoom);
        add_chain(&mut d, t, at, n);
        self.change(d)
    }
    /// The Add Chain dialog opened by clicking with a chain tool.
    pub fn chain_dialog_ui(&mut self, ctx: &Context) {
        let Some(dialog) = self.ring_tools.chain.dialog.as_mut() else {
            return;
        };
        let mut apply = None;
        let mut close = false;
        eframe::egui::Modal::new(eframe::egui::Id::new("add_chain")).show(ctx, |ui| {
            ui.heading("Add chain");
            ui.label("Number of carbon atoms");
            let r = ui.add(
                eframe::egui::TextEdit::singleline(&mut dialog.text)
                    .desired_width(80.)
                    .char_limit(3),
            );
            if dialog.focus {
                r.request_focus();
                dialog.focus = false
            }
            let n = dialog
                .text
                .trim()
                .parse::<usize>()
                .ok()
                .filter(|n| (1..=200).contains(n));
            if n.is_none() {
                ui.small("Enter a whole number from 1 to 200");
            }
            ui.horizontal(|ui| {
                if ui
                    .add_enabled(n.is_some(), eframe::egui::Button::new("Add"))
                    .clicked()
                    || ui.input(|i| i.key_pressed(Key::Enter)) && n.is_some()
                {
                    apply = n
                }
                if ui.button("Cancel").clicked() || ui.input(|i| i.key_pressed(Key::Escape)) {
                    close = true
                }
            });
        });
        let at = dialog.at;
        if let Some(n) = apply {
            self.ring_tools.chain.dialog = None;
            self.add_chain(at, n)
        } else if close {
            self.ring_tools.chain.dialog = None
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    fn fresh() -> Editor {
        Editor {
            doc: Doc::default(),
            tool: Tool::Chain,
            ..Default::default()
        }
    }
    #[test]
    fn dialog_then_alt_click_repeats() {
        let mut e = fresh();
        assert!(release(&mut e, vec2(0., 0.), vec2(0., 0.), false));
        assert!(e.ring_tools.chain.dialog.is_some());
        e.ring_tools.chain.dialog = None;
        e.add_chain(vec2(0., 0.), 7);
        assert_eq!(e.doc.summary().0, "C7H16");
        assert_eq!(e.doc.atoms.len(), 7);
        // Alt+click elsewhere adds another heptane; no dialog.
        assert!(!release(&mut e, vec2(0., 300.), vec2(0., 300.), true));
        let (d, _) = e.gesture(Tool::Chain, vec2(0., 300.), vec2(0., 300.), true);
        assert_eq!(d.atoms.len(), 14);
        assert_eq!(d.bonds.len(), 12);
        // Alt+click on the chain end extends it by seven carbons.
        let end = e.doc.atoms[6].p;
        let (d, _) = e.gesture(Tool::Chain, end, end, true);
        assert_eq!(d.summary().0, "C14H30");
        // A plain click changes nothing until the dialog is confirmed.
        let (d, _) = e.gesture(Tool::Chain, vec2(0., 300.), vec2(0., 300.), false);
        assert_eq!(d, e.doc);
    }
    #[test]
    fn zigzag_uses_chain_angle() {
        let mut e = fresh();
        e.add_chain(vec2(0., 0.), 4);
        let p: Vec<V> = e.doc.atoms.iter().map(|a| a.p).collect();
        let ang = (p[0] - p[1]).angle() - (p[2] - p[1]).angle();
        let deg = ang.to_degrees().rem_euclid(360.);
        assert!(
            (deg - 120.).abs() < 0.5 || (deg - 240.).abs() < 0.5,
            "{deg}"
        );
        assert!(p[1].y < p[0].y, "first bond goes up");
        e.doc = Doc::default();
        e.doc.style.chain_angle = 150.;
        e.add_chain(vec2(0., 0.), 3);
        let p: Vec<V> = e.doc.atoms.iter().map(|a| a.p).collect();
        let deg = ((p[0] - p[1]).angle() - (p[2] - p[1]).angle())
            .to_degrees()
            .rem_euclid(360.);
        assert!(
            (deg - 150.).abs() < 0.5 || (deg - 210.).abs() < 0.5,
            "{deg}"
        );
    }
    #[test]
    fn drag_counts_and_flips() {
        let mut e = fresh();
        let len = e.doc.bond_length();
        let step = len * (PI / 6.).cos();
        let q = vec2(step * 5., 0.);
        let (d, _) = e.gesture(Tool::Chain, V::ZERO, q, false);
        assert_eq!(d.atoms.len(), 6);
        assert!(d.atoms[1].p.y < 0.);
        // Drag out, back over the start, and out again: the phase flips.
        e.start = Some(V::ZERO);
        track(&mut e, vec2(len * 2., 0.));
        track(&mut e, vec2(2., 0.));
        track(&mut e, q);
        assert!(e.ring_tools.chain.flip);
        let (d, _) = e.gesture(Tool::Chain, V::ZERO, q, false);
        assert!(d.atoms[1].p.y > 0.);
        // Ctrl keeps the length while the direction changes.
        e.ring_tools.ctrl = true;
        track(&mut e, q);
        assert_eq!(e.ring_tools.chain.lock, Some(5));
        let (d, _) = e.gesture(Tool::Chain, V::ZERO, vec2(0., step * 12.), false);
        assert_eq!(d.atoms.len(), 6);
        assert!(d.atoms[5].p.y > 100.);
        e.start = None;
        track(&mut e, q);
        assert!(!e.ring_tools.chain.flip && e.ring_tools.chain.lock.is_none());
    }
    #[test]
    fn chain_starts_from_atom() {
        let mut e = fresh();
        e.doc.add(vec2(0., 0.), "O");
        let (d, _) = e.gesture(Tool::Chain, V::ZERO, vec2(150., 0.), false);
        assert_eq!(d.atoms[0].e, "O");
        assert_eq!(d.summary().0, "C4H10O");
    }
    #[test]
    fn snake_follows_path() {
        let mut e = fresh();
        e.tool = Tool::Snake;
        let len = e.doc.bond_length();
        e.start = Some(V::ZERO);
        track(&mut e, V::ZERO);
        for k in 1..=40 {
            let t = k as f32 / 40.;
            track(&mut e, vec2(t * 3. * len, (t * PI).sin() * 2. * len));
        }
        let end = vec2(3. * len, 0.);
        let (d, _) = e.gesture(Tool::Snake, V::ZERO, end, false);
        assert!(d.atoms.len() >= 4);
        for b in &d.bonds {
            let l = (d.atoms[b.0].p - d.atoms[b.1].p).length();
            assert!((l - len).abs() < 0.01);
        }
        // The path bulges: some atoms are well off the straight line.
        assert!(d.atoms.iter().any(|a| a.p.y.abs() > len));
        assert!(snake_points(V::ZERO, &[vec2(len * 0.5, 0.)], len).is_empty());
    }
}
