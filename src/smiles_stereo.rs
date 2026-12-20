//! Stereochemistry in SMILES input (R7-2): tetrahedral `@`/`@@` and
//! double-bond `/` `\` marks, drawn as wedges and 2D geometry after the
//! structure is laid out, so the perceived configuration (CIP labels,
//! InChI) is the one the SMILES states.
//!
//! `Doc::from_smiles` reports what it reads to a [`Recorder`]: each atom's
//! neighbours in SMILES order (with the implicit hydrogen or lone pair in
//! its place), the chirality marks and the directional single bonds.
use crate::model::*;
use std::collections::HashMap;

/// One entry of an atom's neighbour list in SMILES order.
#[derive(Clone, Copy, PartialEq, Debug)]
enum Nb {
    Atom(usize),
    /// The implicit hydrogen of a bracket atom such as `[C@H]`.
    Hydrogen,
    /// A ring bond whose partner has not been read yet.
    Ring(u32),
}

#[derive(Default)]
pub struct Recorder {
    order: Vec<Vec<Nb>>,
    /// Atom → true for `@@` (clockwise), false for `@`.
    chiral: HashMap<usize, bool>,
    /// Directional single bonds as written: (from, to, '/' or '\').
    dirs: Vec<(usize, usize, char)>,
    /// Ring bond opened with a direction mark: key → (opener, mark).
    ring_dirs: HashMap<u32, (usize, char)>,
}

impl Recorder {
    /// A new atom `j`, bonded to `prev`, with chirality `chiral` (0 none,
    /// 1 `@`, 2 `@@`) and `h` hydrogens written in its bracket.
    pub fn atom(&mut self, j: usize, prev: Option<usize>, chiral: u8, h: i32, dir: Option<char>) {
        if self.order.len() <= j {
            self.order.resize(j + 1, vec![]);
        }
        if let Some(i) = prev {
            self.order[j].push(Nb::Atom(i));
            self.order[i].push(Nb::Atom(j));
            if let Some(c) = dir {
                self.dirs.push((i, j, c))
            }
        }
        if chiral > 0 {
            self.chiral.insert(j, chiral == 2);
            if h > 0 {
                self.order[j].push(Nb::Hydrogen)
            }
        }
    }
    /// A ring-bond digit `key` on atom `i` that opens a ring bond.
    pub fn ring_open(&mut self, i: usize, key: u32, dir: Option<char>) {
        self.order[i].push(Nb::Ring(key));
        if let Some(c) = dir {
            self.ring_dirs.insert(key, (i, c));
        }
    }
    /// The digit `key` on atom `i` closes the ring bond opened at `j`.
    pub fn ring_close(&mut self, i: usize, j: usize, key: u32, dir: Option<char>) {
        self.order[i].push(Nb::Atom(j));
        if let Some(slot) = self.order[j].iter_mut().find(|n| **n == Nb::Ring(key)) {
            *slot = Nb::Atom(i)
        }
        let opened = self.ring_dirs.remove(&key);
        if let Some(c) = dir {
            self.dirs.push((i, j, c))
        } else if let Some((o, c)) = opened {
            self.dirs.push((o, i, c))
        }
    }
    pub fn is_empty(&self) -> bool {
        self.chiral.is_empty() && self.dirs.is_empty()
    }
    /// Draws the recorded stereochemistry into the laid-out structure:
    /// double-bond geometry first (it mirrors parts of the drawing), then
    /// one wedge or hash per stereocentre.
    pub fn apply(&self, d: &mut Doc) {
        if self.is_empty() {
            return;
        }
        self.apply_double_bonds(d);
        self.apply_centres(d);
    }
    /// Whether neighbour `x` of `a` is "up" from `a` by the marks written.
    fn up(&self, a: usize, x: usize) -> Option<bool> {
        self.dirs.iter().find_map(|&(f, t, c)| {
            let slash = c == '/';
            if f == a && t == x {
                Some(slash)
            } else if f == x && t == a {
                Some(!slash)
            } else {
                None
            }
        })
    }
    fn apply_double_bonds(&self, d: &mut Doc) {
        for k in 0..d.bonds.len() {
            let Bond(a, b, o) = d.bonds[k];
            if o != 2 {
                continue;
            }
            let side = |e: usize, other: usize| -> Option<(usize, bool)> {
                d.bonds
                    .iter()
                    .filter(|x| (x.0 == e || x.1 == e) && x.0 + x.1 - e != other)
                    .map(|x| x.0 + x.1 - e)
                    .find_map(|n| self.up(e, n).map(|u| (n, u)))
            };
            let (Some((x, ux)), Some((y, uy))) = (side(a, b), side(b, a)) else {
                continue;
            };
            let want_trans = ux != uy;
            let axis = d.atoms[b].p - d.atoms[a].p;
            let cross = |e: usize, t: usize| {
                let v = d.atoms[t].p - d.atoms[e].p;
                axis.x * v.y - axis.y * v.x
            };
            let is_trans = cross(a, x) * cross(b, y) < 0.;
            if is_trans != want_trans {
                crate::inchi::reflect_side(d, a, b);
            }
        }
    }
    fn apply_centres(&self, d: &mut Doc) {
        let mut centres: Vec<(usize, bool)> = self.chiral.iter().map(|(&a, &c)| (a, c)).collect();
        centres.sort();
        let is_centre = |j: usize| self.chiral.contains_key(&j);
        for (a, clockwise) in centres {
            let mut order: Vec<Option<usize>> = self.order[a]
                .iter()
                .filter_map(|n| match n {
                    Nb::Atom(j) => Some(Some(*j)),
                    Nb::Hydrogen => Some(None),
                    Nb::Ring(_) => None,
                })
                .collect();
            if order.len() == 3 && !order.contains(&None) {
                // A lone pair (or an unwritten hydrogen) takes the place of
                // the implicit hydrogen: right after the preceding atom.
                let first_is_prev = a > 0 && matches!(self.order[a].first(), Some(Nb::Atom(j)) if *j < a);
                order.insert(usize::from(first_is_prev), None);
            } else if order.len() == 3 && hydrogen_and_lone_pair(d, a) {
                // R22-1 (X10b): a secondary phosphine `C[P@H]Ph` or an
                // `R[S@H]=O`: the hydrogen becomes a drawn atom (an implicit
                // H beside the lone pair leaves the drawing without a
                // configuration, for Bondpaper and for ChemScript), and the
                // lone pair follows it in the neighbour order (as RDKit
                // reads the SMILES: `C[P@H]Ph` is `[H][P@](C)Ph`).
                let Some(slot) = order.iter().position(Option::is_none) else { continue };
                let p = d.extend(d.atoms[a].p);
                let h = d.add(p, "H");
                d.bonds.push(Bond(a, h, 1));
                if let Some(n) = d.atoms[a].fixed_h {
                    d.atoms[a].fixed_h = Some(n.saturating_sub(1))
                }
                order[slot] = Some(h);
                order.insert(slot + 1, None);
            }
            if order.len() != 4 {
                continue;
            }
            self.untangle_cross(d, a);
            // Candidate bonds for the wedge: plain single bonds from the
            // centre, best first (not to another centre, not in a ring,
            // to a terminal atom).
            let degree = |j: usize| d.bonds.iter().filter(|b| b.0 == j || b.1 == j).count();
            // R21-1: with one wedge, ChemDraw reads no configuration when
            // the three plain neighbours lie within about a half circle (a
            // T or a cross, as a P=O or S=N centre is often laid out: its
            // double bond cannot take the wedge). Such a wedge is tried last
            // and, if it is all there is, gets a hashed bond beside it.
            let half_circle = |o: usize| {
                let mut angles: Vec<f32> = d
                    .bonds
                    .iter()
                    .filter(|b| (b.0 == a || b.1 == a) && b.0 + b.1 - a != o)
                    .map(|b| {
                        let v = d.atoms[b.0 + b.1 - a].p - d.atoms[a].p;
                        v.y.atan2(v.x).to_degrees().rem_euclid(360.)
                    })
                    .collect();
                angles.sort_by(f32::total_cmp);
                angles.len() == 3 && (0..3).any(|i| (angles[(i + 1) % 3] - angles[i]).rem_euclid(360.) >= 170.)
            };
            let mut cands: Vec<(u8, usize)> = d
                .bonds
                .iter()
                .enumerate()
                .filter(|(_, b)| (b.0 == a || b.1 == a) && b.2 == 1)
                .map(|(k, b)| {
                    let o = b.0 + b.1 - a;
                    let score = u8::from(half_circle(o)) * 8 + u8::from(is_centre(o)) * 4 + u8::from(ring_bond(d, k)) * 2 + u8::from(degree(o) > 1);
                    (score, k)
                })
                .collect();
            cands.sort();
            let mut done = false;
            // (Not to another centre, whose own wedges these are not.)
            let plain: Vec<usize> = cands.iter().filter(|c| c.0 & 4 == 0).map(|c| c.1).collect();
            for (score, k) in cands {
                let o = d.bonds[k].0 + d.bonds[k].1 - a;
                let keep = d.bonds[k].clone();
                d.bonds[k] = Bond(a, o, 4);
                match crate::inchi::handedness(d, a, &order) {
                    Some(r) => {
                        if r != clockwise {
                            d.bonds[k].2 = 5
                        }
                        if score >= 8 {
                            self.hash_beside(d, a, k, &plain, &order, clockwise);
                        }
                        done = true;
                        break;
                    }
                    None => d.bonds[k] = keep,
                }
            }
            if !done {
                self.wedge_hydrogen(d, a, &order, clockwise);
            }
        }
    }
    /// Review-21: a centre drawn as a cross whose only two single bonds lie
    /// opposite (a sulfoximine `CS(=O)(=NR)Ar` laid out C, =N, C, =O) can
    /// carry no stereo bond ChemDraw reads: one wedge in a cross is
    /// ambiguous, and so is a wedge with a hash across from it. A
    /// double-bonded neighbour beside the other single bond then trades
    /// places with one single-bonded branch (each branch turned about the
    /// centre as a whole, the smallest pair first, neither in a ring), so the
    /// two single bonds are neighbours and take a wedge and a hash. R22-1
    /// (X10c): the double-bonded side may be a whole branch (the =NR of a
    /// sulfonediimine `RS(=NR)(=NR)R`, which has no terminal =O). Not when a
    /// turned branch would crowd another atom.
    fn untangle_cross(&self, d: &mut Doc, a: usize) {
        let nbrs: Vec<(usize, u8)> = d.bonds.iter().filter(|b| b.0 == a || b.1 == a).map(|b| (b.0 + b.1 - a, b.2)).collect();
        if nbrs.len() != 4 {
            return;
        }
        let singles: Vec<usize> = nbrs.iter().filter(|n| n.1 == 1).map(|n| n.0).collect();
        let angle = |d: &Doc, j: usize| {
            let v = d.atoms[j].p - d.atoms[a].p;
            v.y.atan2(v.x)
        };
        let gap = |d: &Doc, x: usize, y: usize| {
            let t = (angle(d, x) - angle(d, y)).abs() % std::f32::consts::TAU;
            t.min(std::f32::consts::TAU - t).to_degrees()
        };
        if singles.len() != 2 || gap(d, singles[0], singles[1]) < 150. {
            return;
        }
        // The atoms on s's side of the bond a–s.
        let branch = |s: usize| {
            let mut seen = vec![false; d.atoms.len()];
            seen[a] = true;
            seen[s] = true;
            let mut stack = vec![s];
            let mut out = vec![s];
            while let Some(x) = stack.pop() {
                for b in &d.bonds {
                    let y = if b.0 == x { b.1 } else if b.1 == x { b.0 } else { continue };
                    if !seen[y] {
                        seen[y] = true;
                        out.push(y);
                        stack.push(y);
                    }
                }
            }
            out
        };
        let in_ring = |j: usize| d.bonds.iter().position(|b| b.0 == a && b.1 == j || b.0 == j && b.1 == a).is_none_or(|k| ring_bond(d, k));
        let mut tries: Vec<(usize, Vec<usize>, usize, Vec<usize>)> = vec![];
        for (s, other) in [(singles[0], singles[1]), (singles[1], singles[0])] {
            if in_ring(s) {
                continue;
            }
            for t in nbrs.iter().filter(|n| n.1 == 2 && gap(d, n.0, other) < 150.).map(|n| n.0) {
                if !in_ring(t) {
                    tries.push((s, branch(s), t, branch(t)));
                }
            }
        }
        tries.sort_by_key(|x| x.1.len() + x.3.len());
        for (s, side_s, t, side_t) in tries {
            let o = d.atoms[a].p;
            let mut moved = d.clone();
            for (side, turn) in [(&side_s, angle(d, t) - angle(d, s)), (&side_t, angle(d, s) - angle(d, t))] {
                let (c, sn) = (turn.cos(), turn.sin());
                for &x in side.iter() {
                    let v = d.atoms[x].p - o;
                    moved.atoms[x].p = o + eframe::egui::vec2(v.x * c - v.y * sn, v.x * sn + v.y * c);
                }
            }
            // No turned atom closer than half a bond to one that stayed or
            // to one of the other turned branch.
            let bond = (d.atoms[s].p - o).length();
            let close = |x: usize, y: usize| (moved.atoms[x].p - moved.atoms[y].p).length() < 0.5 * bond;
            let stayed = |y: usize| y != a && !side_s.contains(&y) && !side_t.contains(&y);
            let crowded = side_s.iter().chain(&side_t).any(|&x| (0..d.atoms.len()).any(|y| stayed(y) && close(x, y)))
                || side_s.iter().any(|&x| side_t.iter().any(|&y| close(x, y)));
            if !crowded {
                *d = moved;
                return;
            }
        }
        // R22-1: when every trade crowds (bulky groups on all four sides), a
        // double-bonded branch leans 45° toward one single bond instead. A
        // lone wedge on that bond then has its three plain neighbours spread
        // over more than a half circle (the others at 45°, 180°, 270°), which
        // ChemScript reads; bending a single bond would not help (the
        // wedge and hash would still have a double bond between them). The
        // lean that keeps its atoms farthest from the others is taken, even
        // if some come close: a readable configuration matters more than a
        // clean layout (Clean Up tidies it).
        let mut best: Option<(f32, Doc)> = None;
        for &(t, _) in nbrs.iter().filter(|n| n.1 == 2) {
            if in_ring(t) {
                continue;
            }
            let side = branch(t);
            for &s in &singles {
                let toward = angle(d, s) - angle(d, t);
                let toward = toward.sin().atan2(toward.cos());
                let turn = 45f32.to_radians().copysign(toward);
                let (c, sn) = (turn.cos(), turn.sin());
                let o = d.atoms[a].p;
                let mut moved = d.clone();
                for &x in &side {
                    let v = d.atoms[x].p - o;
                    moved.atoms[x].p = o + eframe::egui::vec2(v.x * c - v.y * sn, v.x * sn + v.y * c);
                }
                let room = side
                    .iter()
                    .flat_map(|&x| (0..d.atoms.len()).filter(|&y| y != a && !side.contains(&y)).map(move |y| (x, y)))
                    .map(|(x, y)| (moved.atoms[x].p - moved.atoms[y].p).length())
                    .fold(f32::INFINITY, f32::min);
                if best.as_ref().is_none_or(|b| room > b.0 + 0.01) {
                    best = Some((room, moved))
                }
            }
        }
        if let Some((_, moved)) = best {
            *d = moved
        }
    }
    /// R21-1: adds the opposite stereo bond (a hash beside a wedge, a wedge
    /// beside a hash) on the plain single bond of centre `a` nearest in
    /// angle to stereo bond `k`, when the pair gives the same configuration:
    /// a cross or T drawn with one wedge is ambiguous to ChemDraw, a wedge
    /// and a hash on neighbouring bonds are not.
    fn hash_beside(&self, d: &mut Doc, a: usize, k: usize, plain: &[usize], order: &[Option<usize>], clockwise: bool) {
        let angle = |m: usize| {
            let v = d.atoms[d.bonds[m].0 + d.bonds[m].1 - a].p - d.atoms[a].p;
            v.y.atan2(v.x)
        };
        let wedge = angle(k);
        let gap = |m: usize| {
            let t = (angle(m) - wedge).abs() % std::f32::consts::TAU;
            t.min(std::f32::consts::TAU - t)
        };
        // (A bond across from the wedge would not help: ChemDraw reads a
        // wedge and a hash in one line as ambiguous too.)
        let near = plain.iter().copied().filter(|&m| m != k && gap(m) < 150f32.to_radians()).min_by(|&x, &y| gap(x).total_cmp(&gap(y)));
        let Some(m) = near else { return };
        let keep = d.bonds[m].clone();
        let o = keep.0 + keep.1 - a;
        d.bonds[m] = Bond(a, o, if d.bonds[k].2 == 4 { 5 } else { 4 });
        if crate::inchi::handedness(d, a, order) != Some(clockwise) {
            d.bonds[m] = keep
        }
    }
    /// Last resort when no bond of the centre can carry a wedge: draws its
    /// implicit hydrogen as an explicit, wedged H atom.
    fn wedge_hydrogen(&self, d: &mut Doc, a: usize, order: &[Option<usize>], clockwise: bool) {
        let Some(slot) = order.iter().position(Option::is_none) else { return };
        let p = d.extend(d.atoms[a].p);
        let h = d.add(p, "H");
        d.bonds.push(Bond(a, h, 4));
        let mut order = order.to_vec();
        order[slot] = Some(h);
        match crate::inchi::handedness(d, a, &order) {
            Some(r) if r != clockwise => {
                if let Some(b) = d.bonds.last_mut() {
                    b.2 = 5
                }
            }
            Some(_) => {}
            None => {
                d.bonds.pop();
                d.atoms.pop();
            }
        }
    }
}

/// A marked atom with one implicit hydrogen, two neighbours and a lone pair
/// as its fourth ligand (the shapes `stereo::lone_pair_centre` takes once
/// the H is drawn): a neutral P or As with single bonds, a neutral S, Se or
/// Te with one double bond, an S+, Se+ or Te+ with single bonds.
fn hydrogen_and_lone_pair(d: &Doc, a: usize) -> bool {
    let at = &d.atoms[a];
    if !at.radical.absent() {
        return false;
    }
    let orders: Vec<u8> = d.bonds.iter().filter(|b| b.0 == a || b.1 == a).map(|b| b.2).collect();
    if orders.len() != 2 || orders.iter().any(|&o| !matches!(o, 1 | 2)) {
        return false;
    }
    let v = d.valences();
    if d.hydrogens(a, v[a]) != 1 {
        return false;
    }
    let doubles = orders.iter().filter(|&&o| o == 2).count();
    match (at.e.as_str(), at.q) {
        ("P" | "As", 0) => doubles == 0,
        ("S" | "Se" | "Te", 0) => doubles == 1,
        ("S" | "Se" | "Te", 1) => doubles == 0,
        _ => false,
    }
}

/// Whether bond `k` lies in a ring (its ends stay connected without it).
fn ring_bond(d: &Doc, k: usize) -> bool {
    let (s, t) = (d.bonds[k].0, d.bonds[k].1);
    let mut seen = vec![false; d.atoms.len()];
    let mut stack = vec![s];
    seen[s] = true;
    while let Some(x) = stack.pop() {
        for (m, e) in d.bonds.iter().enumerate() {
            if m == k || (e.0 != x && e.1 != x) {
                continue;
            }
            let y = e.0 + e.1 - x;
            if !seen[y] {
                seen[y] = true;
                stack.push(y)
            }
        }
    }
    seen[t]
}

/// Whether `v` bonds are one of the expanded-octet valences of a heavier
/// main-group atom with charge `q`: the valences of the element it is
/// isoelectronic with (P− like S: 2, 4, 6; S+ like P: 3, 5; I: 1, 3, 5, 7).
pub fn hypervalent(e: &str, q: i32, v: i32) -> bool {
    let group = match e {
        "Al" | "Ga" | "In" => 13,
        "Si" | "Ge" | "Sn" => 14,
        "P" | "As" | "Sb" => 15,
        "S" | "Se" | "Te" => 16,
        "Cl" | "Br" | "I" => 17,
        "Xe" => 18,
        _ => return false,
    };
    let allowed: &[i32] = match group - q {
        14 => &[4],
        15 => &[3, 5],
        16 => &[2, 4, 6],
        17 => &[1, 3, 5, 7],
        18 => &[2, 4, 6],
        _ => &[],
    };
    allowed.contains(&v)
}
