//! R20-1 (X8): Expand Residues and the export expansion of residue labels
//! (`residue_export::configured`) lay out every molecule they leave with a
//! stretched or squeezed bond as a molecule: a head-to-tail ring of any size
//! becomes a regular ring (a macrocycle polygon with its side chains
//! outside, rings fused to it as polygons), a disulfide or lactam bridge
//! closes without a long bond, and a chain whose inline residues were
//! expanded joins up without one.
//!
//! - Only molecules with an atom the expansion placed count, and only bonds
//!   with an end it placed, or on a ring through one, trigger the layout: a
//!   stretched ring the user drew (a perspective drawing) never does.
//! - The layout is Clean Up's (`Doc::cleanup`, which keeps every
//!   configuration). A ring system of drawn atoms only inside such a
//!   molecule keeps its drawn shape, moved as one piece onto its new place.
//! - The configuration of the result (R/S and E/Z) must equal the
//!   expansion's; otherwise the expansion is left as it was placed.
use crate::model::{Bond, Doc};
use emath::{Rot2, Vec2 as V};
use std::f32::consts::TAU;

/// A bond longer than this many median bonds is stretched.
const LONG: f32 = 1.3;
/// A bond shorter than this many median bonds is squeezed.
const SHORT: f32 = 0.6;
/// Two unbonded atoms nearer than this many median bonds overlap.
const CLOSE: f32 = 0.3;

fn len(d: &Doc, a: usize, b: usize) -> f32 {
    (d.atoms[a].p - d.atoms[b].p).length()
}

/// A layout made: input fingerprint, atom positions, bond kinds.
type Made = (u64, Vec<V>, Vec<u8>);

/// How many layouts [`LAST`] keeps.
const KEEP: usize = 4;

thread_local! {
    /// The last layouts made, by a fingerprint of their input, newest
    /// first: every export of one drawing (CDXML, then CDX from it, the
    /// label nodes, SMILES) expands it again, and the layout is the same
    /// each time. CDXML alone expands two inputs (the label nodes and the
    /// prepared chain), so one entry would be replaced at every call.
    static LAST: std::cell::RefCell<Vec<Made>> = const { std::cell::RefCell::new(Vec::new()) };
}

#[cfg(test)]
thread_local! {
    /// [`flip_branches`] as before R23-0: grid, branches and the scan for
    /// a clash made again every round (`with_reference`).
    static REFERENCE: std::cell::Cell<bool> = const { std::cell::Cell::new(false) };
}

/// Runs `f` with no layout kept from before and, with `on`,
/// [`flip_branches`] rebuilding everything every round as it did before
/// R23-0, to check that the kept parts change nothing.
#[cfg(test)]
pub fn with_reference<T>(on: bool, f: impl FnOnce() -> T) -> T {
    LAST.with(|c| c.borrow_mut().clear());
    let was = REFERENCE.with(|r| r.replace(on));
    let out = f();
    REFERENCE.with(|r| r.set(was));
    LAST.with(|c| c.borrow_mut().clear());
    out
}

fn fingerprint(d: &Doc, new: &[bool]) -> u64 {
    use std::hash::{Hash, Hasher};
    let mut h = std::collections::hash_map::DefaultHasher::new();
    for a in &d.atoms {
        a.e.hash(&mut h);
        a.p.x.to_bits().hash(&mut h);
        a.p.y.to_bits().hash(&mut h);
        a.q.hash(&mut h);
        a.isotope.hash(&mut h);
    }
    for b in &d.bonds {
        (b.0, b.1, b.2).hash(&mut h);
    }
    new.hash(&mut h);
    d.bond_length().to_bits().hash(&mut h);
    h.finish()
}

/// See the module notes. `new[i]` marks the atoms the expansion placed.
pub fn tidy(d: &mut Doc, new: &[bool]) {
    let key = fingerprint(d, new);
    let hit = LAST.with(|c| {
        let mut c = c.borrow_mut();
        let k = c.iter().position(|x| x.0 == key && x.1.len() == d.atoms.len() && x.2.len() == d.bonds.len())?;
        let x = c.remove(k);
        let out = (x.1.clone(), x.2.clone());
        c.insert(0, x);
        Some(out)
    });
    if let Some((pos, kinds)) = hit {
        for (a, p) in d.atoms.iter_mut().zip(pos) {
            a.p = p;
        }
        for (b, k) in d.bonds.iter_mut().zip(kinds) {
            b.2 = k;
        }
        return;
    }
    tidy_uncached(d, new);
    let pos = d.atoms.iter().map(|a| a.p).collect();
    let kinds = d.bonds.iter().map(|b| b.2).collect();
    LAST.with(|c| {
        let mut c = c.borrow_mut();
        c.insert(0, (key, pos, kinds));
        c.truncate(KEEP);
    });
}

/// Whether f32 still tells apart points a bond of `median` apart near `p`
/// (one f32 step there is under a bond; R23-0, review-23).
pub(crate) fn resolvable(p: V, median: f32) -> bool {
    p.x.abs().max(p.y.abs()) * f32::EPSILON < median
}

fn tidy_uncached(d: &mut Doc, new: &[bool]) {
    let n = d.atoms.len();
    let is_new = |i: usize| new.get(i) == Some(&true);
    if !(0..n).any(is_new) {
        return;
    }
    let bonds: Vec<(usize, usize)> = d.bonds.iter().filter(|b| b.0 < n && b.1 < n && b.0 != b.1).map(|b| (b.0, b.1)).collect();
    let mut lens: Vec<f32> = bonds.iter().map(|&(a, b)| len(d, a, b)).collect();
    if lens.is_empty() {
        return;
    }
    lens.sort_by(|a, b| a.total_cmp(b));
    let median = lens[lens.len() / 2].max(1.);
    let mut adj = vec![vec![]; n];
    for &(a, b) in &bonds {
        adj[a].push(b);
        adj[b].push(a);
    }
    // Molecules.
    let mut part = vec![usize::MAX; n];
    let mut parts: Vec<Vec<usize>> = vec![];
    for s in 0..n {
        if part[s] != usize::MAX {
            continue;
        }
        let id = parts.len();
        part[s] = id;
        let mut list = vec![s];
        let mut k = 0;
        while k < list.len() {
            for &y in &adj[list[k]] {
                if part[y] == usize::MAX {
                    part[y] = id;
                    list.push(y);
                }
            }
            k += 1;
        }
        parts.push(list);
    }
    let mut bad = vec![false; parts.len()];
    for &(a, b) in &bonds {
        let l = len(d, a, b);
        if (l > LONG * median || l < SHORT * median) && (is_new(a) || is_new(b) || ring_path(&adj, a, b).is_some_and(|p| p.iter().any(|&x| is_new(x)))) {
            bad[part[a]] = true;
        }
    }
    // New atoms lying on other atoms.
    let grid = crate::layout::Grid::new((0..n).map(|i| (i, d.atoms[i].p)), median);
    for i in (0..n).filter(|&i| is_new(i)) {
        if bad[part[i]] {
            continue;
        }
        let p = d.atoms[i].p;
        if grid.around(p).any(|j| j != i && part[j] == part[i] && (d.atoms[j].p - p).length() < CLOSE * median && !adj[i].contains(&j)) {
            bad[part[i]] = true;
        }
    }
    // A molecule so far out that f32 no longer tells its atoms apart (a
    // strand spread by labels of size 1e30) cannot be laid out: its atoms
    // would all land on one point, and the springs then cost n² per step
    // for a result the configuration check throws away (R23-0). Only
    // where one f32 step is about a bond (review-23: a bound of 1 % of a
    // bond skipped strands at label size 1e5–1e7 and drawings moved 1e7
    // out, whose layout was kept before).
    let resolved = |k: usize| parts[k].iter().all(|&i| resolvable(d.atoms[i].p, median));
    let todo: Vec<usize> = (0..parts.len()).filter(|&k| bad[k] && parts[k].iter().any(|&i| is_new(i)) && resolved(k)).collect();
    if todo.is_empty() {
        return;
    }
    let before = d.clone();
    let want = Config::of(d);
    for &k in &todo {
        let atoms = &parts[k];
        let kept = drawn_ring_systems(d, &adj, atoms, &is_new);
        let _ = d.cleanup_layout(atoms);
        // Clean Up's turn-over, by the geometry: a wedged centre the
        // polygon layout inverted gets its wedges swapped.
        let now = Config::of(d);
        for (&(c, p), &(c2, q)) in want.centres.iter().zip(&now.centres) {
            if c == c2 && p * q < 0 && atoms.contains(&c) {
                for b in d.bonds.iter_mut().filter(|b| b.0 == c) {
                    b.2 = match b.2 {
                        4 | 15 | 16 => 5,
                        5 => 4,
                        k => k,
                    }
                }
            }
        }
        declash(d, atoms, &|i| is_new(i));
        for sys in kept {
            let from: Vec<V> = sys.iter().map(|&i| before.atoms[i].p).collect();
            let to: Vec<V> = sys.iter().map(|&i| d.atoms[i].p).collect();
            for (i, p) in sys.iter().zip(fit(&from, &to)) {
                d.atoms[*i].p = p;
            }
        }
    }
    if !Config::of(d).keeps(&want) {
        *d = before;
    }
}

/// The configuration a drawing's geometry gives, without CIP ranks (which
/// cost seconds on a 100-mer strand): for each wedged centre the sign of
/// the volume of its neighbours (by index, an implicit H opposite them),
/// for each double bond the side of each substituent.
struct Config {
    centres: Vec<(usize, i8)>,
    sides: Vec<(usize, usize, usize, i8)>,
}
impl Config {
    fn of(d: &Doc) -> Self {
        let n = d.atoms.len();
        let mut adj: Vec<Vec<usize>> = vec![vec![]; n];
        for b in &d.bonds {
            if b.0 != b.1 && b.0 < n && b.1 < n {
                adj[b.0].push(b.1);
                adj[b.1].push(b.0);
            }
        }
        for l in adj.iter_mut() {
            l.sort_unstable();
            l.dedup();
        }
        let mut centres: Vec<usize> = d.bonds.iter().filter(|b| matches!(b.2, 4 | 5 | 15 | 16) && b.0 < n && b.0 != b.1).map(|b| b.0).collect();
        centres.sort_unstable();
        centres.dedup();
        let dir = |c: usize, j: usize| -> [f32; 3] {
            let v = (d.atoms[j].p - d.atoms[c].p).normalized();
            let z = d.bonds.iter().find(|b| b.0 == c && b.1 == j).map_or(0., |b| match b.2 {
                4 | 15 | 16 => 1.,
                5 => -1.,
                _ => 0.,
            });
            let k = (1f32 + z * z).sqrt();
            [v.x / k, -v.y / k, z / k]
        };
        let centres = centres
            .into_iter()
            .filter(|&c| matches!(adj[c].len(), 3 | 4))
            .map(|c| {
                let mut v: Vec<[f32; 3]> = adj[c].iter().map(|&j| dir(c, j)).collect();
                if v.len() == 3 {
                    let s = [v[0][0] + v[1][0] + v[2][0], v[0][1] + v[1][1] + v[2][1], v[0][2] + v[1][2] + v[2][2]];
                    let l = (s[0] * s[0] + s[1] * s[1] + s[2] * s[2]).sqrt().max(1e-6);
                    v.push([-s[0] / l, -s[1] / l, -s[2] / l]);
                }
                let r = |k: usize| [v[k][0] - v[3][0], v[k][1] - v[3][1], v[k][2] - v[3][2]];
                let (a, b, e) = (r(0), r(1), r(2));
                let vol = a[0] * (b[1] * e[2] - b[2] * e[1]) - a[1] * (b[0] * e[2] - b[2] * e[0]) + a[2] * (b[0] * e[1] - b[1] * e[0]);
                (c, if vol.abs() < 1e-3 { 0 } else if vol > 0. { 1 } else { -1 })
            })
            .collect();
        // Cis (1) or trans (-1) of each pair of substituents across a
        // double bond, 0 when one lies on the axis.
        let mut sides = vec![];
        for (k, b) in d.bonds.iter().enumerate() {
            if b.2 != 2 || b.0 == b.1 || b.0 >= n || b.1 >= n {
                continue;
            }
            let axis = d.atoms[b.1].p - d.atoms[b.0].p;
            if axis.length() < 1e-3 {
                continue;
            }
            let axis = axis.normalized();
            let side = |end: usize, j: usize| -> i8 {
                let v = d.atoms[j].p - d.atoms[end].p;
                let s = if v.length() < 1e-3 { 0. } else { axis.x * v.normalized().y - axis.y * v.normalized().x };
                if s.abs() < 0.1 {
                    0
                } else if s > 0. {
                    1
                } else {
                    -1
                }
            };
            for &j in adj[b.0].iter().filter(|&&j| j != b.1) {
                for &m in adj[b.1].iter().filter(|&&m| m != b.0) {
                    sides.push((k, j, m, side(b.0, j) * side(b.1, m)));
                }
            }
        }
        Self { centres, sides }
    }
    /// Every centre and double bond the drawing `before` defines is
    /// defined the same way here.
    fn keeps(&self, before: &Self) -> bool {
        before.centres.len() == self.centres.len()
            && before.sides.len() == self.sides.len()
            && before.centres.iter().zip(&self.centres).all(|(&(c, p), &(c2, q))| c == c2 && (p == 0 || p == q))
            && before.sides.iter().zip(&self.sides).all(|(x, y)| (x.0, x.1, x.2) == (y.0, y.1, y.2) && (x.3 == 0 || x.3 == y.3))
    }
}

/// Shortest path from a to b without the bond a-b, if any.
fn ring_path(adj: &[Vec<usize>], a: usize, b: usize) -> Option<Vec<usize>> {
    let n = adj.len();
    let mut prev = vec![usize::MAX; n];
    let mut seen = vec![false; n];
    seen[a] = true;
    let mut q = std::collections::VecDeque::from([a]);
    while let Some(x) = q.pop_front() {
        for &y in &adj[x] {
            if (x == a && y == b) || seen[y] {
                continue;
            }
            seen[y] = true;
            prev[y] = x;
            if y == b {
                let mut path = vec![b];
                while *path.last()? != a {
                    path.push(prev[*path.last()?]);
                }
                return Some(path);
            }
            q.push_back(y);
        }
    }
    None
}

/// Ring systems of `atoms` made of drawn atoms only (bonds between drawn
/// atoms that close a ring of drawn atoms), each as its atoms.
fn drawn_ring_systems(d: &Doc, adj: &[Vec<usize>], atoms: &[usize], is_new: &dyn Fn(usize) -> bool) -> Vec<Vec<usize>> {
    let drawn: Vec<usize> = atoms.iter().copied().filter(|&i| !is_new(i)).collect();
    if drawn.len() < 3 {
        return vec![];
    }
    let n = d.atoms.len();
    // Adjacency restricted to drawn atoms.
    let only: Vec<Vec<usize>> = (0..n).map(|i| if is_new(i) { vec![] } else { adj[i].iter().copied().filter(|&j| !is_new(j)).collect() }).collect();
    let mut sys = vec![usize::MAX; n];
    let mut out: Vec<Vec<usize>> = vec![];
    for &Bond(a, b, _) in &d.bonds {
        if a >= n || b >= n || a == b || is_new(a) || is_new(b) || !drawn.contains(&a) {
            continue;
        }
        let Some(path) = ring_path(&only, a, b) else { continue };
        // Merge the ring's atoms into one system.
        let mut ids: Vec<usize> = path.iter().filter_map(|&x| (sys[x] != usize::MAX).then_some(sys[x])).collect();
        ids.sort_unstable();
        ids.dedup();
        let target = match ids.first() {
            Some(&t) => t,
            None => {
                out.push(vec![]);
                out.len() - 1
            }
        };
        for &o in ids.iter().skip(1) {
            let moved = std::mem::take(&mut out[o]);
            for &x in &moved {
                sys[x] = target;
            }
            out[target].extend(moved);
        }
        for x in path {
            if sys[x] != target {
                sys[x] = target;
                out[target].push(x);
            }
        }
    }
    out.retain(|s| s.len() >= 3);
    out
}

/// `from` moved as one piece (rotation and translation, never a mirror
/// image) to best fit `to`.
fn fit(from: &[V], to: &[V]) -> Vec<V> {
    let k = from.len() as f32;
    let cf = from.iter().fold(V::ZERO, |a, p| a + *p) / k;
    let ct = to.iter().fold(V::ZERO, |a, p| a + *p) / k;
    let (mut s, mut c) = (0f32, 0f32);
    for (p, q) in from.iter().zip(to) {
        let (p, q) = (*p - cf, *q - ct);
        s += p.x * q.y - p.y * q.x;
        c += p.dot(q);
    }
    let theta = if s.abs() + c.abs() < 1e-6 { 0. } else { s.atan2(c) };
    let rot = Rot2::from_angle(theta);
    from.iter().map(|p| ct + rot * (*p - cf)).collect()
}

/// The layout of the largest set of `rings` that `layout` lays out as
/// fused polygons, taken largest ring first (`crate::layout`'s fallback for
/// a bridged ring system with no template).
pub fn fused_subset<T>(rings: &[Vec<usize>], layout: &dyn Fn(&[Vec<usize>]) -> Option<T>) -> Option<T> {
    let mut order: Vec<usize> = (0..rings.len()).collect();
    order.sort_by_key(|&r| (std::cmp::Reverse(rings[r].len()), r));
    let mut keep: Vec<Vec<usize>> = vec![];
    let mut best = None;
    for r in order {
        keep.push(rings[r].clone());
        match layout(&keep) {
            Some(l) => best = Some(l),
            None => {
                keep.pop();
            }
        }
    }
    best
}

/// Unbonded atoms nearer than this many bonds clash.
const CLASH: f32 = 0.75;
/// Largest branch turned over (a side chain or a protecting group, never
/// half of a long chain).
const BRANCH: usize = 80;

/// Bonds among `atoms`: adjacency (sorted), the median bond length.
struct Mol {
    adj: Vec<Vec<usize>>,
    l: f32,
}
impl Mol {
    fn new(d: &Doc, atoms: &[usize]) -> Option<Self> {
        let n = d.atoms.len();
        let mut inside = vec![false; n];
        for &i in atoms {
            inside[i] = true;
        }
        let mut adj: Vec<Vec<usize>> = vec![vec![]; n];
        let mut lens = vec![];
        for b in &d.bonds {
            if b.0 != b.1 && b.0 < n && b.1 < n && inside[b.0] && inside[b.1] {
                adj[b.0].push(b.1);
                adj[b.1].push(b.0);
                lens.push(len(d, b.0, b.1));
            }
        }
        if lens.is_empty() {
            return None;
        }
        for l in adj.iter_mut() {
            l.sort_unstable();
            l.dedup();
        }
        lens.sort_by(|a, b| a.total_cmp(b));
        Some(Self { adj, l: lens[lens.len() / 2].max(1.) })
    }
    fn bonded(&self, i: usize, j: usize) -> bool {
        self.adj[i].binary_search(&j).is_ok()
    }
    fn penalty(&self, r: f32) -> f32 {
        (CLASH * self.l - r).max(0.).powi(2)
    }
    /// Nearest two unbonded atoms (in bonds) and the longest bond over the
    /// median.
    fn worst(&self, d: &Doc, atoms: &[usize]) -> (f32, f32) {
        let grid = crate::layout::Grid::new(atoms.iter().map(|&i| (i, d.atoms[i].p)), self.l);
        let mut m = f32::MAX;
        let mut long = 0f32;
        for &i in atoms {
            for j in grid.around(d.atoms[i].p) {
                if j < i && !self.bonded(i, j) {
                    m = m.min((d.atoms[i].p - d.atoms[j].p).length() / self.l);
                }
            }
            for &j in &self.adj[i] {
                long = long.max(len(d, i, j) / self.l);
            }
        }
        (m, long)
    }
}

/// Clears clashes of a laid-out molecule (`atoms`): branches turned over
/// first ([`flip_branches`]); when atoms still lie on one another, the
/// molecule is relaxed with springs that keep its stereo arrangement and
/// the result kept if it is clearer with no stretched bond.
fn declash(d: &mut Doc, atoms: &[usize], is_new: &dyn Fn(usize) -> bool) {
    let Some(mol) = Mol::new(d, atoms) else { return };
    flip_branches(d, atoms, &mol, is_new);
    let (before, _) = mol.worst(d, atoms);
    if before >= 0.6 {
        return;
    }
    let mut x = d.clone();
    x.relax_molecule(atoms, 80);
    flip_branches(&mut x, atoms, &mol, is_new);
    let (after, stretch) = mol.worst(&x, atoms);
    if after > before + 0.05 && stretch < 1.2 {
        *d = x;
    }
}

/// Clears clashes of a laid-out molecule (`atoms`) by turning branches
/// over: the part of the molecule beyond a single, non-ring bond is
/// reflected across that bond and its wedges and hashes are swapped, which
/// is a half turn in space, so every configuration is kept. Only branches
/// of at most [`BRANCH`] atoms, all placed by the expansion, are turned (a
/// side chain next to a carbonyl O on a small macrocycle, a Leu or Val
/// branch). Each turn is scored by the clashes of the moved atoms only.
fn flip_branches(d: &mut Doc, atoms: &[usize], mol: &Mol, is_new: &dyn Fn(usize) -> bool) {
    use std::collections::HashSet;
    let adj = &mol.adj;
    let l = mol.l;
    let reflect = |p: V, pa: V, dir: V| {
        let v = p - pa;
        pa + dir * (2. * v.dot(dir)) - v
    };
    // The atoms beyond bond a→u (u's side), when that is a small branch.
    let branch = |a: usize, u: usize| -> Option<Vec<usize>> {
        let mut seen = HashSet::from([u]);
        let mut list = vec![u];
        let mut k = 0;
        while k < list.len() {
            for &y in &adj[list[k]] {
                if list[k] == u && y == a {
                    continue;
                }
                if y == a {
                    // A ring through a-u: not a branch.
                    return None;
                }
                if seen.insert(y) {
                    list.push(y);
                }
            }
            k += 1;
            if list.len() > BRANCH || list.len() * 2 > atoms.len() {
                return None;
            }
        }
        Some(list)
    };
    let singles: HashSet<(usize, usize)> = d.bonds.iter().filter(|b| crate::model::bond_order(b.2) == 1.).map(|b| (b.0.min(b.1), b.0.max(b.1))).collect();
    let mut tried: HashSet<(usize, usize)> = HashSet::new();
    // R23-0: what depends on the bonds alone (each branch, the atoms near
    // each atom) is made once, and while nothing turns the grid and the
    // scan for the next clash go on from where they were (every clash
    // before it was tried, at the same positions): the same turns as
    // before, without rebuilding them hundreds of times on a 100-mer.
    let mut branches: std::collections::HashMap<(usize, usize), Option<std::rc::Rc<Vec<usize>>>> = std::collections::HashMap::new();
    let mut near_of: std::collections::HashMap<usize, Vec<usize>> = std::collections::HashMap::new();
    let mut cached: Option<crate::layout::Grid> = None;
    let mut from = 0;
    for _ in 0..4 * atoms.len().min(100) {
        #[cfg(test)]
        if REFERENCE.with(|r| r.get()) {
            (cached, from) = (None, 0);
            branches.clear();
            near_of.clear();
        }
        let grid = cached.get_or_insert_with(|| crate::layout::Grid::new(atoms.iter().map(|&i| (i, d.atoms[i].p)), l));
        // The first clash not tried yet.
        let mut clash = None;
        'find: for (at, &i) in atoms.iter().enumerate().skip(from) {
            for j in grid.around(d.atoms[i].p) {
                if j < i && !mol.bonded(i, j) && (d.atoms[i].p - d.atoms[j].p).length() < CLASH * l && !tried.contains(&(i, j)) {
                    clash = Some((i, j));
                    from = at;
                    break 'find;
                }
            }
        }
        let Some((i, j)) = clash else { return };
        tried.insert((i, j));
        // Bonds within a few bonds of the clash.
        let mut near: HashSet<usize> = HashSet::new();
        for s in [i, j] {
            let list = near_of.entry(s).or_insert_with(|| {
                let mut out = vec![];
                let mut dist = std::collections::HashMap::from([(s, 0usize)]);
                let mut q = std::collections::VecDeque::from([s]);
                while let Some(x) = q.pop_front() {
                    out.push(x);
                    let dx = dist[&x];
                    if dx >= 4 {
                        continue;
                    }
                    for &y in &adj[x] {
                        if let std::collections::hash_map::Entry::Vacant(e) = dist.entry(y) {
                            e.insert(dx + 1);
                            q.push_back(y);
                        }
                    }
                }
                out
            });
            near.extend(list.iter().copied());
        }
        let mut best: Option<(f32, std::rc::Rc<Vec<usize>>, usize, usize)> = None;
        let mut pairs: Vec<(usize, usize)> = vec![];
        for &x in &near {
            for &y in &adj[x] {
                if x < y && near.contains(&y) {
                    pairs.push((x, y));
                }
            }
        }
        pairs.sort_unstable();
        for (p, q) in pairs {
            if !singles.contains(&(p, q)) {
                continue;
            }
            for (a, u) in [(p, q), (q, p)] {
                let Some(part) = branches.entry((a, u)).or_insert_with(|| branch(a, u).map(std::rc::Rc::new)).clone() else { continue };
                if part.contains(&i) == part.contains(&j) || !part.iter().all(|&x| is_new(x)) {
                    continue;
                }
                let (pa, pu) = (d.atoms[a].p, d.atoms[u].p);
                if (pu - pa).length() < 1e-3 {
                    continue;
                }
                let dir = (pu - pa).normalized();
                let moved: HashSet<usize> = part.iter().copied().collect();
                // Change of the clashes between the branch and the rest.
                let mut delta = 0.;
                for &x in part.iter() {
                    let now = d.atoms[x].p;
                    let then = reflect(now, pa, dir);
                    for y in grid.around(now) {
                        if !moved.contains(&y) && !mol.bonded(x, y) {
                            delta -= mol.penalty((d.atoms[y].p - now).length());
                        }
                    }
                    for y in grid.around(then) {
                        if !moved.contains(&y) && !mol.bonded(x, y) {
                            delta += mol.penalty((d.atoms[y].p - then).length());
                        }
                    }
                }
                if delta < -1e-3 * l * l && best.as_ref().is_none_or(|b| delta < b.0) {
                    best = Some((delta, part, a, u));
                }
            }
        }
        if let Some((_, part, a, u)) = best {
            let (pa, pu) = (d.atoms[a].p, d.atoms[u].p);
            let dir = (pu - pa).normalized();
            for &x in part.iter() {
                d.atoms[x].p = reflect(d.atoms[x].p, pa, dir);
            }
            let moved: HashSet<usize> = part.iter().copied().collect();
            for b in d.bonds.iter_mut().filter(|b| moved.contains(&b.0)) {
                b.2 = match b.2 {
                    4 | 15 | 16 => 5,
                    5 => 4,
                    k => k,
                }
            }
            tried.clear();
            cached = None;
            from = 0;
        }
    }
}

/// Positions for every atom of `ring` (a cycle) whose atoms marked in
/// `placed` form one contiguous arc already at `pos`: the other atoms on a
/// circular arc of bonds `len` long between the arc's two ends, on the
/// side of the arc placed. `None` when the ends are too far apart.
pub fn outer_arc(ring: &[usize], placed: &[bool], pos: &std::collections::HashMap<usize, V>, len: f32) -> Option<Vec<V>> {
    let s = ring.len();
    // The last placed atom before the new ones, and the first after.
    let k = (0..s).find(|&k| placed[k] && !placed[(k + 1) % s])?;
    let mut new = vec![];
    let mut e = (k + 1) % s;
    while !placed[e] {
        new.push(e);
        e = (e + 1) % s;
    }
    let (a, b) = (pos[&ring[k]], pos[&ring[e]]);
    let m = new.len();
    let steps = (m + 1) as f32;
    let dist = (b - a).length();
    if m == 0 || dist >= steps * len * 0.999 || dist < 1e-3 {
        return None;
    }
    // Sweep φ of the arc: the chord of m+1 equal bonds on a circle.
    let chord = |phi: f32| len * (phi / 2.).sin() / (phi / (2. * steps)).sin();
    let (mut lo, mut hi) = (1e-4f32, TAU - 1e-4);
    for _ in 0..60 {
        let mid = 0.5 * (lo + hi);
        if chord(mid) > dist {
            lo = mid
        } else {
            hi = mid
        }
    }
    let phi = 0.5 * (lo + hi);
    let r = len / (2. * (phi / (2. * steps)).sin());
    // Bulge to the side of the shared path, which (the rings taken
    // largest first) is the shorter arc of the ring placed: the new arc
    // goes around it, or between it and the chord when it is shorter.
    let placed_pts: Vec<V> = (0..s).filter(|&x| placed[x]).map(|x| pos[&ring[x]]).collect();
    let centroid = placed_pts.iter().fold(V::ZERO, |acc, p| acc + *p) / placed_pts.len() as f32;
    let mid = (a + b) * 0.5;
    let mut normal = (b - a).normalized().rot90();
    if normal.dot(centroid - mid) < 0. {
        normal = -normal
    }
    let center = mid - normal * r * (phi / 2.).cos();
    let start = (a - center).angle();
    let step = phi / steps;
    // Turn the way that passes the bulge.
    let apex = center + normal * r;
    let dir = if (center + V::angled(start + phi / 2.) * r - apex).length() < (center + V::angled(start - phi / 2.) * r - apex).length() { 1. } else { -1. };
    let mut out: Vec<V> = (0..s).map(|x| pos.get(&ring[x]).copied().unwrap_or(V::ZERO)).collect();
    for (j, &x) in new.iter().enumerate() {
        out[x] = center + V::angled(start + dir * step * (j + 1) as f32) * r;
    }
    Some(out)
}
