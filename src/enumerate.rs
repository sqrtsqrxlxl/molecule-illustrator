//! Expand Generic Structure (R4-5).
//!
//! A generic (Markush) drawing is enumerated into concrete structures:
//!
//! - alternative groups: every `Rn` atom of the core takes each member of
//!   the `Rn` box in turn (members attach at their attachment points, or
//!   their first atom); R-Logic occurrence, "rest H" and if-then rules
//!   filter the results;
//! - variable attachments: the substituent moves to each ring atom that
//!   still has a hydrogen to give;
//! - repeat brackets: a multiple group `n`, or a bracket labelled `k` or
//!   `a-b` (SRU or parameterized), repeats its contents that many times;
//! - link nodes: an atom with a repeat range is repeated in its chain;
//! - wavy bonds: at an sp3 atom they become a wedge and a hash; at a double
//!   bond they give both geometric isomers.
//!
//! Enumeration is a lazy depth-first walk ([`Expander`]): each step expands
//! one site of the first structure on the stack, so memory stays small and
//! SDF export can stream an unlimited number of structures, with a progress
//! fraction from the share of the tree already walked.
use crate::{
    brackets::{self, Usage},
    editor::Editor,
    model::*,
};
use eframe::egui;
use emath::{vec2, Vec2 as V};
use std::collections::BTreeMap;
use std::io::Write;

/// Structures placed in a new document by Expand Generic Structure.
pub const DOC_LIMIT: usize = 500;
const MAX_DEPTH: usize = 64;
const MAX_REPEAT: u16 = 50;
/// Branches cut at `MAX_DEPTH` before the whole walk stops: a drawing with
/// more than `MAX_DEPTH` sites (say 70 link nodes) reaches the limit on every
/// one of its 2^64 branches, and walking them all never ends.
const MAX_CUT: usize = 64;

#[derive(Clone, Debug)]
struct Member {
    frag: Doc,
    points: [usize; 2],
}
#[derive(Clone, Debug)]
struct RGroup {
    logic: brackets::AltGroup,
    members: Vec<Member>,
}

/// Occurrence counts of one alternative group along a branch.
#[derive(Clone, Copy, Debug, Default)]
struct Tally {
    sites: u16,
    filled: u16,
}
#[derive(Clone, Debug)]
struct Node {
    doc: Doc,
    weight: f64,
    depth: usize,
    tally: BTreeMap<u16, Tally>,
}

/// Lazy enumerator of the structures a generic drawing stands for.
pub struct Expander {
    groups: BTreeMap<u16, RGroup>,
    stack: Vec<Node>,
    done: f64,
    pub produced: usize,
    /// Branches cut at the depth limit.
    cut: usize,
    /// Sites left as drawn, reported once each.
    pub notes: Vec<String>,
}

fn note(notes: &mut Vec<String>, s: String) {
    if !notes.contains(&s) {
        notes.push(s)
    }
}
fn bond_len(d: &Doc) -> f32 {
    if d.bond_length() > 1. {
        d.bond_length()
    } else {
        L
    }
}
fn incident(d: &Doc, i: usize) -> Vec<usize> {
    (0..d.bonds.len()).filter(|&k| d.bonds[k].0 == i || d.bonds[k].1 == i).collect()
}
/// Atoms reachable from `start` without passing through `block` atoms or
/// over `skip` bonds.
fn reach(d: &Doc, start: usize, block: &[usize], skip: &[usize]) -> Vec<usize> {
    let mut out = vec![start];
    let mut k = 0;
    while k < out.len() {
        let i = out[k];
        for (bi, b) in d.bonds.iter().enumerate() {
            if skip.contains(&bi) || (b.0 != i && b.1 != i) {
                continue;
            }
            let j = b.0 + b.1 - i;
            if !block.contains(&j) && !out.contains(&j) {
                out.push(j)
            }
        }
        k += 1
    }
    out
}
fn rotate(v: V, angle: f32) -> V {
    let (s, c) = angle.sin_cos();
    vec2(v.x * c - v.y * s, v.x * s + v.y * c)
}

/// Appends `part` (atoms, bonds, symbols, attachments, ring circles and
/// figures) to `d`, moved by `delta`; returns the atom offset.
pub fn append(d: &mut Doc, part: &Doc, delta: V) -> usize {
    let offset = d.atoms.len();
    for a in &part.atoms {
        let mut a = a.clone();
        a.p += delta;
        d.atoms.push(a)
    }
    for (k, &Bond(a, b, kind)) in part.bonds.iter().enumerate() {
        d.bonds.push(Bond(a + offset, b + offset, kind));
        if part.meta(k) != BondMeta::default() {
            let n = d.bonds.len() - 1;
            *d.meta_mut(n) = part.meta(k)
        }
    }
    for s in &part.symbols {
        let mut s = *s;
        s.atom += offset;
        d.symbols.push(s)
    }
    crate::attach::pasted(d, part, offset);
    for r in &part.ring_circles {
        d.ring_circles.push(r.iter().map(|i| i + offset).collect())
    }
    for f in &part.figures {
        let mut f = f.clone();
        f.center += delta;
        d.figures.push(f)
    }
    offset
}

/// Repeat range of a bracket: a multiple group, or a label `k` / `a-b`.
pub fn repeat_range(f: &crate::figures::Figure) -> Option<(u16, u16)> {
    let usage = brackets::bracket(f).map(|b| b.usage);
    if let Some(Usage::Multiple(n)) = usage {
        return Some((n, n));
    }
    if !matches!(usage, None | Some(Usage::Unspecified | Usage::Sru | Usage::Generic)) {
        return None;
    }
    let t = f.label.trim();
    let (lo, hi) = match t.split_once(['-', '–']) {
        Some((a, b)) => (a.trim().parse::<u16>().ok()?, b.trim().parse::<u16>().ok()?),
        None => {
            let n = t.parse::<u16>().ok()?;
            (n, n)
        }
    };
    (lo <= hi && hi <= MAX_REPEAT).then_some((lo, hi))
}

/// Parses an R-Logic occurrence ("1", "1-3", ">0", "<2", comma lists) and
/// tests `n` against it; an empty text means ">0".
pub fn occurrence_ok(text: &str, n: u16) -> bool {
    let t = text.trim();
    if t.is_empty() {
        return n > 0;
    }
    t.split(',').map(str::trim).filter(|p| !p.is_empty()).any(|p| {
        if let Some(r) = p.strip_prefix('>') {
            r.trim().parse::<u16>().is_ok_and(|v| n > v)
        } else if let Some(r) = p.strip_prefix('<') {
            r.trim().parse::<u16>().is_ok_and(|v| n < v)
        } else if let Some((a, b)) = p.split_once('-') {
            matches!((a.trim().parse::<u16>(), b.trim().parse::<u16>()), (Ok(a), Ok(b)) if (a..=b).contains(&n))
        } else {
            p.parse::<u16>().is_ok_and(|v| v == n)
        }
    })
}

impl Expander {
    /// Prepares the drawing: alternative-group boxes and their members leave
    /// the core and become the substitution table.
    pub fn new(d: &Doc) -> Self {
        let mut core = d.clone();
        core.notes.clear();
        core.arrows.clear();
        core.plates.clear();
        core.groups.clear();
        // Objects that are no part of the structure (round 4): grids hang
        // from the cleared arrows, and annotations of cleared notes,
        // arrows or removed boxes would point at other objects.
        core.gels.clear();
        core.tables.clear();
        core.grids.clear();
        // Stored reaction steps name the cleared arrows (R7-1: mapped
        // reactions now come back from CDXML with their steps).
        core.schemes.clear();
        core.annotations.retain(|a| {
            use crate::annotate::Subject;
            matches!(a.subject, Subject::Document | Subject::Atom(_) | Subject::Bond(..))
        });
        let mut groups = BTreeMap::new();
        let mut gone = vec![];
        let mut boxes = vec![];
        for (k, f) in d.figures.iter().enumerate() {
            let Some(g) = brackets::alt_group(f) else { continue };
            boxes.push(k);
            let mut members = vec![];
            for ids in brackets::members(d, f) {
                gone.extend(ids.iter().copied());
                let rank = |i: usize| {
                    d.symbols
                        .iter()
                        .filter(|s| s.atom == i && s.kind == crate::symbols::SymKind::Diamond)
                        .map(|s| s.n.max(1))
                        .min()
                };
                let p1 = ids.iter().position(|&i| rank(i) == Some(1)).unwrap_or(0);
                let p2 = ids.iter().position(|&i| rank(i) == Some(2)).unwrap_or(p1);
                members.push(Member { frag: d.subset(&ids), points: [p1, p2] });
            }
            groups.insert(g.number, RGroup { logic: g.clone(), members });
        }
        for k in boxes.into_iter().rev() {
            core.figures.remove(k);
        }
        if !gone.is_empty() {
            core.remove(gone)
        }
        Self {
            groups,
            stack: vec![Node { doc: core, weight: 1., depth: 0, tally: BTreeMap::new() }],
            done: 0.,
            produced: 0,
            cut: 0,
            notes: vec![],
        }
    }
    /// Share of the enumeration walked so far (0–1).
    pub fn progress(&self) -> f64 {
        self.done.clamp(0., 1.)
    }
    /// Lower estimate of the number of structures: the product of the
    /// choices at the top level (nested groups can add more).
    pub fn estimate(&self) -> u64 {
        let Some(n) = self.stack.first() else { return 0 };
        let d = &n.doc;
        let mut total: u64 = 1;
        let mut mul = |x: usize| total = total.saturating_mul(x.max(1) as u64);
        for a in d.attachments.iter().filter(|a| a.kind == crate::attach::AttachKind::Variable) {
            mul(a.atoms.len())
        }
        for (k, _) in brackets::enclosing(d) {
            if let Some((lo, hi)) = repeat_range(&d.figures[k]) {
                mul((hi - lo + 1) as usize)
            }
        }
        for a in &d.atoms {
            if let Some((lo, hi)) = a.link {
                mul((hi.max(lo) - lo + 1) as usize)
            }
            if let Some(g) = brackets::r_number(&a.e).and_then(|n| self.groups.get(&n)) {
                mul(g.members.len() + usize::from(g.logic.rest_h))
            }
        }
        for b in &d.bonds {
            if b.2 == 7 {
                mul(2)
            }
        }
        total
    }
    /// R-Logic check for a finished branch.
    fn logic_ok(&self, tally: &BTreeMap<u16, Tally>) -> bool {
        tally.iter().all(|(n, t)| {
            let Some(g) = self.groups.get(n) else { return true };
            let occ = if g.logic.rest_h { occurrence_ok(&g.logic.occurrence, t.filled) } else { true };
            let then = g.logic.if_then;
            let if_then = then == 0 || t.filled == 0 || tally.get(&then).is_none_or(|u| u.filled > 0);
            occ && if_then
        })
    }
    /// Variants for the first expandable site of `n`, or None for a leaf.
    fn expand(&mut self, n: &Node) -> Option<Vec<Node>> {
        let d = &n.doc;
        let child = |doc: Doc, tally: &BTreeMap<u16, Tally>| Node {
            doc,
            weight: 0.,
            depth: n.depth + 1,
            tally: tally.clone(),
        };
        // 1. Variable attachments.
        for k in 0..d.attachments.len() {
            if d.attachments[k].kind != crate::attach::AttachKind::Variable {
                continue;
            }
            if let Some(v) = variable(d, k) {
                return Some(v.into_iter().map(|x| child(x, &n.tally)).collect());
            }
        }
        // 2. Repeat brackets.
        for (fk, unit) in brackets::enclosing(d) {
            let Some((lo, hi)) = repeat_range(&d.figures[fk]) else { continue };
            let v: Option<Vec<Doc>> = (lo..=hi).map(|c| repeat(d, fk, &unit, c)).collect();
            match v {
                Some(v) => return Some(v.into_iter().map(|x| child(x, &n.tally)).collect()),
                None => note(&mut self.notes, "A repeat bracket must cut 0 or 2 bonds; left as drawn".into()),
            }
        }
        // 3. Link nodes.
        if let Some(i) = d.atoms.iter().position(|a| a.link.is_some()) {
            let (lo, hi) = d.atoms[i].link.unwrap();
            let (lo, hi) = (lo.max(1), hi.max(lo.max(1)));
            return Some((lo..=hi).map(|c| child(link(d, i, c), &n.tally)).collect());
        }
        // 4. Alternative groups, one R atom at a time.
        if let Some((s, num)) = d
            .atoms
            .iter()
            .enumerate()
            .find_map(|(i, a)| brackets::r_number(&a.e).filter(|n| self.groups.contains_key(n)).map(|n| (i, n)))
        {
            let g = &self.groups[&num];
            let mut out = vec![];
            for m in &g.members {
                let mut t = n.tally.clone();
                let e = t.entry(num).or_default();
                e.sites += 1;
                e.filled += 1;
                out.push(child(substitute(d, s, Some(m)), &t))
            }
            if g.logic.rest_h || g.members.is_empty() {
                let mut t = n.tally.clone();
                t.entry(num).or_default().sites += 1;
                out.push(child(substitute(d, s, None), &t))
            }
            return Some(out);
        }
        for a in &d.atoms {
            if let Some(r) = brackets::r_number(&a.e) {
                note(&mut self.notes, format!("R{r} has no alternative group; left as drawn"))
            }
        }
        // 5. Wavy bonds.
        if let Some(b) = d.bonds.iter().position(|b| b.2 == 7) {
            return Some(wavy(d, b).into_iter().map(|x| child(x, &n.tally)).collect());
        }
        None
    }
}
impl Iterator for Expander {
    type Item = Doc;
    fn next(&mut self) -> Option<Doc> {
        while let Some(n) = self.stack.pop() {
            if n.depth >= MAX_DEPTH {
                note(&mut self.notes, "Alternative groups nest too deeply; stopped".into());
                self.done += n.weight;
                self.cut += 1;
                if self.cut >= MAX_CUT {
                    note(&mut self.notes, format!("More than {MAX_DEPTH} sites to expand; stopped"));
                    self.stack.clear();
                    self.done = 1.;
                }
                continue;
            }
            match self.expand(&n) {
                None => {
                    self.done += n.weight;
                    if self.logic_ok(&n.tally) {
                        self.produced += 1;
                        return Some(n.doc);
                    }
                }
                Some(v) if v.is_empty() => self.done += n.weight,
                Some(v) => {
                    let w = n.weight / v.len() as f64;
                    for mut c in v.into_iter().rev() {
                        c.weight = w;
                        self.stack.push(c)
                    }
                }
            }
        }
        None
    }
}

/// Variable attachment `k`: the substituent on each ring atom with an H.
fn variable(d: &Doc, k: usize) -> Option<Vec<Doc>> {
    let a = d.attachments[k].clone();
    let node = a.node;
    let bonds = incident(d, node);
    if bonds.is_empty() {
        return None;
    }
    let need: i32 = bonds.iter().map(|&b| int_order(d.bonds[b].2) as i32).sum();
    let vals = d.valences();
    let c = a.atoms.iter().fold(V::ZERO, |s, &i| s + d.atoms[i].p) / a.atoms.len().max(1) as f32;
    let len = bond_len(d);
    let mut out = vec![];
    for &r in &a.atoms {
        if d.hydrogens(r, vals[r]) < need {
            continue;
        }
        let mut nd = d.clone();
        let mut dir = d.atoms[r].p - c;
        if dir.length() < 1e-3 {
            dir = vec2(0., -1.)
        }
        let dir = dir.normalized();
        for (n, &b) in bonds.iter().enumerate() {
            let Bond(p, q, kind) = d.bonds[b];
            let x = p + q - node;
            if n == 0 {
                let side = reach(d, x, &[node], &[]);
                if !side.iter().any(|s| a.atoms.contains(s)) {
                    let delta = d.atoms[r].p + dir * len - d.atoms[x].p;
                    for &s in &side {
                        nd.atoms[s].p += delta
                    }
                }
            }
            nd.bonds.push(if p == node { Bond(r, x, kind) } else { Bond(x, r, kind) });
        }
        nd.attachments.remove(k);
        nd.remove(vec![node]);
        out.push(nd)
    }
    Some(out)
}

/// The bracket `fk` with its `unit` atoms repeated `count` times.
fn repeat(d: &Doc, fk: usize, unit: &[usize], count: u16) -> Option<Doc> {
    let xb = brackets::crossing(d, unit);
    let mut nd = d.clone();
    nd.figures.remove(fk);
    let len = bond_len(d);
    let inside = |b: usize| -> (usize, usize) {
        let Bond(p, q, _) = d.bonds[b];
        if unit.contains(&p) {
            (p, q)
        } else {
            (q, p)
        }
    };
    let copy_unit = |nd: &mut Doc, delta: V| -> Vec<usize> {
        let base = nd.atoms.len();
        let map: Vec<usize> = (0..unit.len()).map(|k| base + k).collect();
        for &i in unit {
            let mut a = d.atoms[i].clone();
            a.p += delta;
            a.map = 0;
            nd.atoms.push(a)
        }
        for (k, b) in d.bonds.iter().enumerate() {
            if let (Some(x), Some(y)) = (unit.iter().position(|&u| u == b.0), unit.iter().position(|&u| u == b.1)) {
                nd.bonds.push(Bond(map[x], map[y], b.2));
                if d.meta(k) != BondMeta::default() {
                    let n = nd.bonds.len() - 1;
                    *nd.meta_mut(n) = d.meta(k)
                }
            }
        }
        map
    };
    match xb.len() {
        0 => {
            let (mut lo, mut hi) = (V::splat(f32::INFINITY), V::splat(f32::NEG_INFINITY));
            for &i in unit {
                lo = lo.min(d.atoms[i].p);
                hi = hi.max(d.atoms[i].p)
            }
            let step = vec2(hi.x - lo.x + len, 0.);
            for j in 1..count.max(1) {
                copy_unit(&mut nd, step * j as f32);
            }
            if count == 0 {
                nd.remove(unit.to_vec())
            }
        }
        2 => {
            let (hb, tb) = (xb[0], xb[1]);
            let (h_in, h_out) = inside(hb);
            let (t_in, t_out) = inside(tb);
            let kind_h = d.bonds[hb].2;
            let tail = d.bonds[tb].clone();
            let s = d.atoms[t_out].p - d.atoms[h_in].p;
            let mut block: Vec<usize> = unit.to_vec();
            block.push(h_out);
            let far = reach(d, t_out, unit, &[tb]);
            let movable = !far.contains(&h_out) && !far.iter().any(|f| unit.contains(f));
            let shift = |nd: &mut Doc, by: V| {
                if movable {
                    for &f in &far {
                        nd.atoms[f].p += by
                    }
                }
            };
            if count == 0 {
                shift(&mut nd, -s);
                if h_out != t_out && d.find(h_out, t_out).is_none() {
                    nd.bonds.push(Bond(h_out, t_out, kind_h))
                }
                nd.remove(unit.to_vec());
            } else {
                let pos = |x: usize| unit.iter().position(|&u| u == x).unwrap();
                let mut prev_tail = t_in;
                for j in 1..count {
                    let map = copy_unit(&mut nd, s * j as f32);
                    nd.bonds.push(Bond(prev_tail, map[pos(h_in)], tail.2));
                    prev_tail = map[pos(t_in)];
                }
                nd.bonds[tb] = if tail.0 == t_in { Bond(prev_tail, t_out, tail.2) } else { Bond(t_out, prev_tail, tail.2) };
                shift(&mut nd, s * (count - 1) as f32);
            }
        }
        _ => return None,
    }
    Some(nd)
}

/// Link node `i` repeated `count` times.
fn link(d: &Doc, i: usize, count: u8) -> Doc {
    let mut nd = d.clone();
    nd.atoms[i].link = None;
    if count <= 1 {
        return nd;
    }
    let len = bond_len(d);
    let bonds = incident(d, i);
    let p = d.atoms[i].p;
    let (end, tail) = match bonds.get(1) {
        Some(&b) => {
            let Bond(x, y, k) = d.bonds[b];
            (Some((x + y - i, b, k, x == i)), d.atoms[x + y - i].p)
        }
        None => {
            let dir = match bonds.first() {
                Some(&b) => (p - d.atoms[d.bonds[b].0 + d.bonds[b].1 - i].p).normalized(),
                None => vec2(1., 0.),
            };
            (None, p + dir * len * count as f32)
        }
    };
    let axis = tail - p;
    let perp = axis.normalized().rot90() * (0.3 * len);
    let mut prev = i;
    let mut added = vec![];
    for j in 1..count {
        let t = j as f32 / if end.is_some() { count as f32 } else { (count - 1) as f32 };
        let mut a = d.atoms[i].clone();
        a.link = None;
        a.map = 0;
        a.p = p + axis * t + if j % 2 == 1 { perp } else { V::ZERO };
        nd.atoms.push(a);
        let n = nd.atoms.len() - 1;
        nd.bonds.push(Bond(prev, n, 1));
        added.push(n);
        prev = n
    }
    if let Some((y, b, k, forward)) = end {
        nd.bonds[b] = if forward { Bond(prev, y, k) } else { Bond(y, prev, k) };
    }
    let comp = nd.component(i);
    let _ = nd.cleanup(&comp);
    nd
}

/// R atom `s` replaced by member `m`, or by hydrogen (`None`).
fn substitute(d: &Doc, s: usize, m: Option<&Member>) -> Doc {
    let mut nd = d.clone();
    let Some(m) = m else {
        nd.remove(vec![s]);
        return nd;
    };
    let bonds = incident(d, s);
    let f = &m.frag;
    let anchor = f.atoms[m.points[0]].p;
    let mut part = f.clone();
    if let Some(&b) = bonds.first() {
        let y = d.bonds[b].0 + d.bonds[b].1 - s;
        let want = d.atoms[s].p - d.atoms[y].p;
        let c = f.atoms.iter().fold(V::ZERO, |a, x| a + x.p) / f.atoms.len().max(1) as f32;
        let have = c - anchor;
        if want.length() > 1e-3 && have.length() > 1e-3 {
            let angle = want.y.atan2(want.x) - have.y.atan2(have.x);
            for a in &mut part.atoms {
                a.p = anchor + rotate(a.p - anchor, angle)
            }
        }
    }
    let offset = append(&mut nd, &part, d.atoms[s].p - anchor);
    for (n, &b) in bonds.iter().enumerate() {
        let Bond(p, q, kind) = d.bonds[b];
        let target = offset + m.points[usize::from(n > 0)];
        nd.bonds.push(if p == s { Bond(target, q, kind) } else { Bond(p, target, kind) });
    }
    nd.remove(vec![s]);
    nd
}

/// Wavy bond `b`: wedge and hash at an sp3 atom; both geometric isomers
/// (plain single bonds) at a double bond.
fn wavy(d: &Doc, b: usize) -> Vec<Doc> {
    let Bond(a, x, _) = d.bonds[b];
    let double_at = |p: usize| {
        (0..d.bonds.len()).find(|&k| k != b && (d.bonds[k].0 == p || d.bonds[k].1 == p) && int_order(d.bonds[k].2) == 2)
    };
    let pivot = double_at(a).map(|k| (a, k)).or_else(|| double_at(x).map(|k| (x, k)));
    let Some((p, k)) = pivot else {
        return [4u8, 5]
            .into_iter()
            .map(|kind| {
                let mut nd = d.clone();
                nd.bonds[b].2 = kind;
                nd
            })
            .collect();
    };
    let c = d.bonds[k].0 + d.bonds[k].1 - p;
    let mut plain = d.clone();
    plain.bonds[b].2 = 1;
    let side = reach(d, p, &[], &[k]);
    if side.contains(&c) {
        return vec![plain];
    }
    let mut flipped = plain.clone();
    let (o, u) = (d.atoms[p].p, (d.atoms[c].p - d.atoms[p].p).normalized());
    for &s in side.iter().filter(|&&s| s != p) {
        let r = d.atoms[s].p - o;
        flipped.atoms[s].p = o + u * (2. * r.dot(u)) - r;
    }
    vec![plain, flipped]
}

/// Lays out structures in a grid in one document.
pub fn grid(docs: &[Doc]) -> Doc {
    let mut out = Doc::default();
    if docs.is_empty() {
        return out;
    }
    let columns = (docs.len() as f32).sqrt().ceil() as usize;
    let mut size = V::ZERO;
    for d in docs {
        let (a, b) = d.bounds();
        size = size.max(b - a + V::splat(90.))
    }
    for (i, d) in docs.iter().enumerate() {
        let (a, b) = d.bounds();
        let delta = vec2((i % columns) as f32, (i / columns) as f32) * size - (a + b) * 0.5;
        append(&mut out, d, delta);
    }
    out
}

/// Expand Generic Structure: up to `limit` structures and whether more exist.
pub fn expand(d: &Doc, limit: usize) -> (Vec<Doc>, bool, Vec<String>) {
    let mut ex = Expander::new(d);
    let docs: Vec<Doc> = ex.by_ref().take(limit).collect();
    let more = ex.next().is_some();
    (docs, more, ex.notes)
}

/// One structure as an SDF record.
pub fn sdf_record(d: &Doc, n: usize) -> crate::files::Result<String> {
    let mut s = d.to_mol()?;
    if let Some(end) = s.find('\n') {
        s.replace_range(..end, &format!("Expanded structure {n}"));
    }
    Ok(s + "$$$$\n")
}

/// A running Expand Generic Structure to SDF export.
pub struct SdfJob {
    pub expander: Expander,
    out: std::io::BufWriter<std::fs::File>,
    pub path: std::path::PathBuf,
    pub written: usize,
    pub errors: usize,
}
impl SdfJob {
    pub fn start(d: &Doc, path: std::path::PathBuf) -> crate::files::Result<Self> {
        let f = std::fs::File::create(&path).map_err(|e| format!("{}: {e}", path.display()))?;
        Ok(Self { expander: Expander::new(d), out: std::io::BufWriter::new(f), path, written: 0, errors: 0 })
    }
    /// Writes up to `n` more structures; false when the enumeration is over.
    pub fn step(&mut self, n: usize) -> crate::files::Result<bool> {
        for _ in 0..n {
            let Some(d) = self.expander.next() else {
                self.finish()?;
                return Ok(false);
            };
            match sdf_record(&d, self.written + 1) {
                Ok(rec) => {
                    self.out.write_all(rec.as_bytes()).map_err(|e| e.to_string())?;
                    self.written += 1
                }
                Err(_) => self.errors += 1,
            }
        }
        Ok(true)
    }
    /// Flushes what was written; the file then holds whole records only.
    pub fn finish(&mut self) -> crate::files::Result<()> {
        self.out.flush().map_err(|e| e.to_string())
    }
}

/// Dialog and job state.
#[derive(Default)]
pub struct ExpandState {
    /// Confirmation before a large export: estimate and target path.
    pub confirm: Option<(u64, std::path::PathBuf)>,
    pub job: Option<SdfJob>,
}
/// Structures above which the SDF export asks first.
pub const WARN_AT: u64 = 10_000;

impl Editor {
    /// The drawing to expand: the selected structures, or everything.
    fn generic_source(&self) -> Doc {
        if self.selection.atoms.is_empty() {
            self.doc.clone()
        } else {
            let mut ids: Vec<usize> = vec![];
            for &i in &self.selection.atoms {
                if i < self.doc.atoms.len() {
                    for j in self.doc.component(i) {
                        if !ids.contains(&j) {
                            ids.push(j)
                        }
                    }
                }
            }
            // Alternative-group boxes travel with the core.
            let mut d = self.doc.clone();
            let keep: Vec<usize> = (0..d.atoms.len())
                .filter(|i| {
                    ids.contains(i)
                        || d.figures.iter().any(|f| {
                            brackets::alt_group(f).is_some() && brackets::contents(&self.doc, f).contains(i)
                        })
                })
                .collect();
            let gone: Vec<usize> = (0..d.atoms.len()).filter(|i| !keep.contains(i)).collect();
            if !gone.is_empty() {
                d.remove(gone)
            }
            d
        }
    }
    /// Structure ▸ Expand Generic Structure: a new document.
    pub fn expand_generic(&mut self) {
        let (docs, more, notes) = expand(&self.generic_source(), DOC_LIMIT);
        if docs.is_empty() {
            self.status = "Nothing to expand".into();
            return;
        }
        let n = docs.len();
        let mut out = grid(&docs);
        out.style = self.doc.style;
        out.doc_settings = self.doc.doc_settings.clone();
        self.query_search.expand_spawn = Some(out);
        self.status = if more {
            format!("Expanded the first {n} structures; use Expand Generic Structure to SDF… for all")
        } else {
            format!("Expanded {n} structure{}", if n == 1 { "" } else { "s" })
        };
        if let Some(first) = notes.first() {
            self.status += &format!(" ({first})")
        }
    }
    /// Structure ▸ Expand Generic Structure to SDF…
    pub fn expand_generic_sdf(&mut self) {
        let Some(path) = crate::docstyle::dialog().add_filter("SDF", &["sdf"]).set_file_name("expanded.sdf").save_file()
        else {
            return;
        };
        self.begin_sdf(path)
    }
    /// Starts the export, asking first when it is large.
    pub fn begin_sdf(&mut self, path: std::path::PathBuf) {
        let est = Expander::new(&self.generic_source()).estimate();
        if est > WARN_AT {
            self.query_search.expand.confirm = Some((est, path));
            return;
        }
        self.start_sdf(path)
    }
    pub fn start_sdf(&mut self, path: std::path::PathBuf) {
        match SdfJob::start(&self.generic_source(), path) {
            Ok(j) => self.query_search.expand.job = Some(j),
            Err(e) => self.error = Some(e),
        }
    }
    /// Cancel: keeps the records written so far.
    pub fn cancel_sdf(&mut self) {
        if let Some(mut j) = self.query_search.expand.job.take() {
            let _ = j.finish();
            self.status = format!("Export cancelled: {} structures kept in {}", j.written, j.path.display());
        }
    }
}

/// Confirmation and progress windows; runs the job for about 30 ms a frame.
pub fn ui(ed: &mut Editor, ctx: &egui::Context) {
    if let Some((est, path)) = ed.query_search.expand.confirm.clone() {
        let mut go = None;
        egui::Window::new("Expand Generic Structure to SDF")
            .collapsible(false)
            .resizable(false)
            .show(ctx, |ui| {
                ui.label(format!("This makes at least {est} structures and may take a long time."));
                ui.horizontal(|ui| {
                    if ui.button("Continue").clicked() {
                        go = Some(true)
                    }
                    if ui.button("Cancel").clicked() {
                        go = Some(false)
                    }
                });
            });
        match go {
            Some(true) => {
                ed.query_search.expand.confirm = None;
                ed.start_sdf(path)
            }
            Some(false) => ed.query_search.expand.confirm = None,
            None => {}
        }
    }
    let Some(job) = ed.query_search.expand.job.as_mut() else { return };
    let start = std::time::Instant::now();
    let mut running = true;
    let mut failure = None;
    while running && start.elapsed().as_millis() < 30 {
        match job.step(20) {
            Ok(more) => running = more,
            Err(e) => {
                failure = Some(e);
                running = false
            }
        }
    }
    let mut cancel = false;
    egui::Window::new("Expanding to SDF")
        .collapsible(false)
        .resizable(false)
        .show(ctx, |ui| {
            ui.label(format!("{} structures written to {}", job.written, job.path.display()));
            ui.add(egui::ProgressBar::new(job.expander.progress() as f32).show_percentage());
            cancel = ui.button("Cancel").clicked();
        });
    if let Some(e) = failure {
        ed.query_search.expand.job = None;
        ed.error = Some(e);
    } else if cancel {
        ed.cancel_sdf()
    } else if !running {
        let j = ed.query_search.expand.job.take().unwrap();
        ed.status = format!(
            "Wrote {} structures to {}{}",
            j.written,
            j.path.display(),
            if j.errors > 0 { format!(" ({} could not be written)", j.errors) } else { String::new() }
        );
    } else {
        ctx.request_repaint()
    }
}
