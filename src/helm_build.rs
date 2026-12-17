//! HELM to structure (R12-H1): Edit ▸ Paste Special ▸ HELM.
//!
//! Every monomer is built from its library SMILES (`crate::monomers`), and
//! each link removes the two caps of the attachment points it joins and
//! bonds the two attachment atoms, so the result is the condensed molecule
//! with the right formula. Free attachment points keep their caps (H is
//! left implicit, OH stays). Inline SMILES monomers (`[[*:1]CC[*:2]]`)
//! get H caps.
//!
//! Layout: each monomer keeps the 2D shape of its own SMILES. The first
//! monomer of a chain starts a row; every next monomer is turned so that
//! its linking bond continues the direction of the previous monomer's cap
//! (where the next atom belongs) and mirrored to whichever side is freer,
//! so a peptide reads left to right with side chains up and down. Branches
//! (nucleobases) hang off their sugar the same way. Chains go one under
//! another; cross-links (disulfides, ring closures) are drawn as long bonds.
use crate::files::Result;
use crate::helm::{Elem, Helm};
use crate::model::{Bond, Doc, L};
use crate::monomers::{Built, Library, Monomer, PolymerType, Role};
use emath::{vec2, Vec2};
use std::collections::HashMap;

/// Largest number of monomers a HELM string may build.
pub const MAX_MONOMERS: usize = 2000;
/// Largest number of atoms of the built structure.
pub const MAX_ATOMS: usize = 20_000;

/// One monomer of the expanded HELM.
struct Inst<'a> {
    built: &'a Built,
}

/// A monomer reference resolved against the library (or inline SMILES).
fn resolve(lib: &Library, kind: PolymerType, e: &Elem, inline: &mut HashMap<String, Monomer>) -> Result<Monomer> {
    if let Some(m) = lib.find(kind, &e.id) {
        return Ok(m.clone());
    }
    if e.bracket && e.id.contains("[*") {
        if let Some(m) = inline.get(&e.id) {
            return Ok(m.clone());
        }
        let caps: Vec<(u8, &str)> = marks(&e.id).into_iter().map(|r| (r, "H")).collect();
        if caps.is_empty() {
            return Err(format!("Inline monomer [{}] has no [*:n] attachment points", e.id));
        }
        let m = Monomer::new(&e.id, "inline", kind, Role::Backbone, "", &e.id, &caps);
        inline.insert(e.id.clone(), m.clone());
        return Ok(m);
    }
    let mut msg = format!("Unknown {} monomer {}", kind.name(), e.write().trim_matches(['(', ')']));
    if let Some(o) = lib.monomers.iter().find(|m| m.symbol == e.id) {
        msg += &format!(" ({} has {}: {}, {})", o.polymer.name(), o.helm_id(), o.name, o.origin)
    }
    Err(format!("{msg} · {}", lib.summary()))
}

fn marks(smiles: &str) -> Vec<u8> {
    let mut out = vec![];
    let mut rest = smiles;
    while let Some(s) = rest.find("[*:") {
        let digits: String = rest[s + 3..].chars().take_while(char::is_ascii_digit).collect();
        if let Ok(n) = digits.parse::<u8>() {
            if !out.contains(&n) {
                out.push(n)
            }
        }
        rest = &rest[s + 3..];
    }
    out.sort_unstable();
    out
}

fn r_number(s: &str) -> Result<u8> {
    s.strip_prefix('R')
        .and_then(|d| d.parse::<u8>().ok())
        .filter(|n| *n > 0)
        .ok_or_else(|| format!("Unsupported HELM attachment {s}"))
}

/// The structure of a HELM string.
pub fn structure(text: &str, lib: &Library) -> Result<Doc> {
    to_doc(&Helm::parse(text)?, lib)
}

pub fn to_doc(h: &Helm, lib: &Library) -> Result<Doc> {
    if h.polymers.is_empty() {
        return Err("Empty HELM".into());
    }
    let mut inline = HashMap::new();
    let mut monomers: Vec<Monomer> = vec![];
    // Instances in order; instance k is `monomers[k]`.
    let mut insts: Vec<usize> = vec![];
    // First instance of each polymer.
    let mut first = vec![];
    // Links: (instance, R, instance, R).
    let mut links: Vec<(usize, u8, usize, u8)> = vec![];
    for p in &h.polymers {
        if p.kind == PolymerType::Blob {
            return Err(format!("{} is a BLOB and has no structure", p.id));
        }
        first.push(insts.len());
        let mut last_backbone: Option<usize> = None;
        for e in p.expanded(MAX_MONOMERS)? {
            if insts.len() >= MAX_MONOMERS {
                return Err(format!("HELM with more than {MAX_MONOMERS} monomers"));
            }
            let m = resolve(lib, p.kind, &e, &mut inline)?;
            let k = insts.len();
            monomers.push(m);
            insts.push(k);
            if e.branch {
                let b = last_backbone.ok_or("A HELM branch needs a monomer before it")?;
                links.push((b, 3, k, 1));
            } else {
                if let Some(prev) = last_backbone {
                    links.push((prev, 2, k, 1));
                }
                last_backbone = Some(k);
            }
        }
    }
    first.push(insts.len());
    let chain = links.len();
    for c in &h.connections {
        if c.from_r == "pair" || c.to_r == "pair" {
            continue; // base pairs are hydrogen bonds
        }
        let at = |id: &str, pos: &str| -> Result<usize> {
            let p = h.polymer(id).ok_or_else(|| format!("HELM connection to unknown polymer {id}"))?;
            let n: usize = pos.parse().map_err(|_| format!("HELM position {pos} has no single structure"))?;
            if n == 0 || first[p] + n > first[p + 1] {
                return Err(format!("{id} has no monomer {n}"));
            }
            Ok(first[p] + n - 1)
        };
        links.push((at(&c.from, &c.from_pos)?, r_number(&c.from_r)?, at(&c.to, &c.to_pos)?, r_number(&c.to_r)?));
    }
    // Each attachment point links once, and must exist.
    let mut used: HashMap<(usize, u8), ()> = HashMap::new();
    for &(a, ra, b, rb) in &links {
        for (i, r) in [(a, ra), (b, rb)] {
            if !monomers[i].has_r(r) {
                return Err(format!("Monomer {} has no R{r}", monomers[i].helm_id()));
            }
            if used.insert((i, r), ()).is_some() {
                return Err(format!("R{r} of monomer {} is linked twice", monomers[i].helm_id()));
            }
        }
        if a == b {
            return Err(format!("Monomer {} is linked to itself", monomers[a].helm_id()));
        }
    }
    let built: Vec<&Built> = monomers.iter().map(Monomer::build).collect::<Result<_>>()?;
    let total: usize = built.iter().map(|b| b.doc.atoms.len()).sum();
    if total > MAX_ATOMS {
        return Err(format!("The structure would have more than {MAX_ATOMS} atoms"));
    }
    let insts: Vec<Inst> = insts.iter().map(|&m| Inst { built: built[m] }).collect();
    let d = assemble(&insts, &links, chain);
    // A drawing holds at most 5000 atoms (`Doc::validate`): a larger one
    // could be saved but never opened again (review-12).
    if d.atoms.len() > DOC_ATOMS {
        return Err(format!("The structure would have {} atoms; a drawing holds at most {DOC_ATOMS}", d.atoms.len()));
    }
    Ok(d)
}

/// Most atoms a drawing may hold (`Doc::validate`).
const DOC_ATOMS: usize = 5000;

fn rotate(v: Vec2, angle: f32) -> Vec2 {
    let (s, c) = angle.sin_cos();
    vec2(v.x * c - v.y * s, v.x * s + v.y * c)
}

/// Places every monomer and joins them.
fn assemble(insts: &[Inst], links: &[(usize, u8, usize, u8)], chain: usize) -> Doc {
    let n = insts.len();
    // Global atom offset of each instance.
    let mut offset = vec![0; n + 1];
    for i in 0..n {
        offset[i + 1] = offset[i] + insts[i].built.doc.atoms.len()
    }
    let mut out = Doc::default();
    let mut placed = vec![false; n];
    // Where an instance's attachment atom and cap sit once placed.
    let at = |i: usize, r: u8| insts[i].built.attach.iter().find(|x| x.0 == r).map(|x| (x.1, x.2));
    // Caps that leave: linked ones and every H cap. Free OH caps stay and
    // count as occupied space.
    let is_cap = |i: usize, k: usize| {
        insts[i].built.attach.iter().any(|x| {
            x.1 == k
                && (insts[i].built.doc.atoms[k].e == "H"
                    || links.iter().any(|l| (l.0, l.1) == (i, x.0) || (l.2, l.3) == (i, x.0)))
        })
    };
    // Placement of instance `i`: rotation, mirror, translation.
    let mut pose: Vec<(f32, bool, Vec2)> = vec![(0., false, Vec2::ZERO); n];
    let local = |i: usize, k: usize, (angle, mirror, shift): (f32, bool, Vec2)| {
        let mut p = insts[i].built.doc.atoms[k].p;
        if mirror {
            p.y = -p.y
        }
        rotate(p, angle) + shift
    };
    let mut row_top: Option<f32> = None;
    let mut zig = vec![false; n];
    for start in 0..n {
        if placed[start] {
            continue;
        }
        // A new chain: lay its first monomer with R1 → R2 pointing right.
        // Each chain is laid out on its own, then moved under the last.
        let mut atoms_placed = Grid::default();
        let mut members = vec![start];
        let b = insts[start].built;
        let axis = match (at(start, 1), at(start, 2)) {
            (Some((_, a1)), Some((_, a2))) => b.doc.atoms[a2].p - b.doc.atoms[a1].p,
            _ => vec2(1., 0.),
        };
        let angle = -axis.y.atan2(axis.x);
        let mut pose0 = (angle, false, Vec2::ZERO);
        let (lo, _) = bounds((0..b.doc.atoms.len()).map(|k| local(start, k, pose0)));
        pose0.2 = vec2(-lo.x, -lo.y);
        pose[start] = pose0;
        placed[start] = true;
        for k in 0..b.doc.atoms.len() {
            if !is_cap(start, k) {
                atoms_placed.push(local(start, k, pose0))
            }
        }
        // Breadth-first over chain links (R2 → R1 and branch R3 → R1).
        let mut queue = std::collections::VecDeque::from([start]);
        while let Some(i) = queue.pop_front() {
            let mut next: Vec<(usize, u8, u8)> = links[..chain]
                .iter()
                .filter(|l| l.0 == i && !placed[l.2])
                .map(|l| (l.2, l.1, l.3))
                .collect();
            // The branch (R3) first, so the chain goes around it.
            next.sort_by_key(|x| std::cmp::Reverse(x.1));
            for (j, ri, rj) in next {
                if placed[j] {
                    continue;
                }
                let (Some((cap_i, at_i)), Some((cap_j, at_j))) = (at(i, ri), at(j, rj)) else {
                    continue;
                };
                let pa = local(i, at_i, pose[i]);
                let pc = local(i, cap_i, pose[i]);
                let bj = insts[j].built;
                // A chain monomer with distinct R1 and R2 atoms lies with
                // R1 → R2 pointing right, joined at ±30° in turn, so long
                // chains stay straight.
                let spans = |m: usize| match (at(m, 1), at(m, 2)) {
                    (Some((_, a1)), Some((_, a2))) => {
                        let d = &insts[m].built.doc;
                        (d.atoms[a2].p - d.atoms[a1].p).length() > 0.5 * L
                    }
                    _ => false,
                };
                // Both monomers span R1 → R2 (amino acids, sugars); a
                // one-atom linker such as a phosphate is joined along its cap.
                let straight = (ri, rj) == (2, 1) && spans(j);
                // Bond directions to try: ±30° first for a straight chain
                // (alternating on a tie), steeper ones when those are crowded.
                let cap_dir = (pc - pa).normalized();
                let dirs: Vec<(Vec2, f32, bool)> = if straight {
                    let up = !zig[i];
                    // After a one-atom linker its own cap direction is best.
                    let linker = if spans(i) { 0. } else { 0.3 };
                    [(30f32, linker), (60., 0.6 + linker), (90., 1.2 + linker)]
                        .iter()
                        .flat_map(|&(deg, cost)| {
                            [(up, cost), (!up, cost + 0.05)].map(|(u, c)| {
                                (Vec2::angled(if u { deg } else { -deg }.to_radians()), c, u)
                            })
                        })
                        .chain((!spans(i)).then_some((cap_dir, 0., cap_dir.y < 0.)))
                        .collect()
                } else {
                    vec![(cap_dir, 0., zig[i])]
                };
                let mut best: Option<(f32, (f32, bool, Vec2), bool)> = None;
                for &(dir, cost, up) in &dirs {
                    let target = pa + dir * L;
                    for mirror in [false, true] {
                        let mut p0 = (0., mirror, Vec2::ZERO);
                        let a = local(j, at_j, p0);
                        if straight {
                            let a2 = at(j, 2).map_or(at_j, |x| x.1);
                            p0.0 = -(local(j, a2, p0) - a).angle();
                        } else {
                            // Turn so the cap points back at `i`'s attachment atom.
                            let c = local(j, cap_j, p0);
                            p0.0 = (-dir).angle() - (c - a).angle();
                        }
                        let a = local(j, at_j, p0);
                        p0.2 = target - a;
                        // Free space around the monomer, crowding weighted heavily.
                        let score = (0..bj.doc.atoms.len())
                            .filter(|&k| !is_cap(j, k))
                            .map(|k| {
                                let d = atoms_placed.nearest(local(j, k, p0), 3. * L);
                                d - 8. * (L - d).max(0.)
                            })
                            .sum::<f32>()
                            - cost * L;
                        if best.as_ref().is_none_or(|b| score > b.0 + 0.5) {
                            best = Some((score, p0, up))
                        }
                    }
                }
                zig[j] = best.as_ref().is_some_and(|b| b.2);
                let best = best.map(|b| (b.0, b.1));
                let p0 = best.map(|b| b.1).unwrap_or_default();
                pose[j] = p0;
                placed[j] = true;
                members.push(j);
                for k in 0..bj.doc.atoms.len() {
                    if !is_cap(j, k) {
                        atoms_placed.push(local(j, k, p0))
                    }
                }
                queue.push_back(j)
            }
        }
        let (lo, hi) = bounds(
            members
                .iter()
                .flat_map(|&m| (0..insts[m].built.doc.atoms.len()).filter(move |&k| !is_cap(m, k)).map(move |k| (m, k)))
                .map(|(m, k)| local(m, k, pose[m])),
        );
        let dy = row_top.map_or(0., |t| t + 2.5 * L - lo.y);
        for &m in &members {
            pose[m].2.y += dy
        }
        row_top = Some(hi.y + dy);
    }
    // Copy atoms and bonds.
    for (i, inst) in insts.iter().enumerate() {
        let d = &inst.built.doc;
        for (k, a) in d.atoms.iter().enumerate() {
            let mut a = a.clone();
            a.p = local(i, k, pose[i]);
            out.atoms.push(a)
        }
        for (bk, &Bond(x, y, mut kind)) in d.bonds.iter().enumerate() {
            if pose[i].1 {
                // A mirrored monomer keeps its configuration with swapped wedges.
                kind = match kind {
                    4 => 5,
                    5 => 4,
                    k => k,
                }
            }
            out.bonds.push(Bond(x + offset[i], y + offset[i], kind));
            let m = d.meta(bk);
            if m != Default::default() {
                *out.meta_mut(out.bonds.len() - 1) = m
            }
        }
    }
    // Join linked attachment atoms and drop their caps.
    let mut remove = vec![];
    for &(a, ra, b, rb) in links {
        let (Some((ca, xa)), Some((cb, xb))) = (at(a, ra), at(b, rb)) else { continue };
        let (xa, xb, ca, cb) = (xa + offset[a], xb + offset[b], ca + offset[a], cb + offset[b]);
        // A wedge on a cap bond moves to the new bond, which points the
        // same way (the partner sits where the cap was).
        let wedge = |x: usize, c: usize| {
            out.bonds
                .iter()
                .find(|bd| bd.0 == x && bd.1 == c && matches!(bd.2, 4 | 5))
                .map(|bd| bd.2)
        };
        out.bonds.push(match (wedge(xa, ca), wedge(xb, cb)) {
            (Some(k), _) => Bond(xa, xb, k),
            (None, Some(k)) => Bond(xb, xa, k),
            _ => Bond(xa, xb, 1),
        });
        remove.push(ca);
        remove.push(cb);
    }
    // Free H caps become implicit hydrogens.
    for (i, inst) in insts.iter().enumerate() {
        for &(_, cap, _) in &inst.built.attach {
            if inst.built.doc.atoms[cap].e == "H" {
                remove.push(cap + offset[i])
            }
        }
    }
    remove_atoms(&mut out, remove);
    out
}

/// Placed atom positions in cells of one bond length, for the free-side test.
#[derive(Default)]
struct Grid {
    cells: HashMap<(i32, i32), Vec<Vec2>>,
}
impl Grid {
    fn cell(p: Vec2) -> (i32, i32) {
        ((p.x / L).floor() as i32, (p.y / L).floor() as i32)
    }
    fn push(&mut self, p: Vec2) {
        self.cells.entry(Self::cell(p)).or_default().push(p)
    }
    /// Distance to the nearest placed atom, at most `max`.
    fn nearest(&self, p: Vec2, max: f32) -> f32 {
        let (cx, cy) = Self::cell(p);
        let r = (max / L).ceil() as i32;
        let mut best = max;
        for x in cx - r..=cx + r {
            for y in cy - r..=cy + r {
                for q in self.cells.get(&(x, y)).map(Vec::as_slice).unwrap_or(&[]) {
                    best = best.min((*q - p).length())
                }
            }
        }
        best
    }
}

fn bounds(points: impl Iterator<Item = Vec2>) -> (Vec2, Vec2) {
    points.fold((Vec2::splat(f32::MAX), Vec2::splat(f32::MIN)), |(lo, hi), p| (lo.min(p), hi.max(p)))
}

/// Removes atoms and their bonds in one pass (the structure is new, so
/// none of `Doc::remove`'s bookkeeping applies and large chains stay fast).
fn remove_atoms(d: &mut Doc, mut ids: Vec<usize>) {
    ids.sort_unstable();
    ids.dedup();
    let mut gone = vec![false; d.atoms.len()];
    for &i in &ids {
        gone[i] = true
    }
    let mut index = vec![usize::MAX; d.atoms.len()];
    let mut atoms = vec![];
    for (i, a) in std::mem::take(&mut d.atoms).into_iter().enumerate() {
        if !gone[i] {
            index[i] = atoms.len();
            atoms.push(a)
        }
    }
    d.atoms = atoms;
    let meta = std::mem::take(&mut d.bond_meta);
    let bonds = std::mem::take(&mut d.bonds);
    for (k, Bond(a, b, kind)) in bonds.into_iter().enumerate() {
        if gone[a] || gone[b] {
            continue;
        }
        d.bonds.push(Bond(index[a], index[b], kind));
        if let Some(m) = meta.get(k) {
            if *m != Default::default() {
                *d.meta_mut(d.bonds.len() - 1) = *m
            }
        }
    }
}
