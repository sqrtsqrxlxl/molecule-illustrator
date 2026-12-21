//! Structure to HELM (R12-H1): Edit ▸ Copy As ▸ HELM.
//!
//! The drawing is cut at the bonds that join monomers (amide C(=O)–N,
//! phosphoester P–O–C, the glycosidic C–N of a nucleoside and S–S), never
//! inside a ring of up to eight atoms (seven for S–S, and a ring through
//! S–S does not count for other bonds, so a disulfide between neighbouring
//! residues is cut with their amide; R12-0). Each piece is compared with every
//! library monomer in each combination of linked and capped attachment
//! points: a linked point counts as one hydrogen on its attachment atom,
//! a capped one keeps its cap. Comparison is a graph isomorphism over
//! element, charge, isotope, hydrogen count and connectivity (bond orders
//! are ignored, so the Kekulé form does not matter). A piece that matches
//! nothing is split at a primary amide or merged with a neighbour until
//! every piece is a monomer.
//!
//! The cut bonds then say which attachment points are linked. R2–R1 links
//! between backbone monomers of one polymer type are the chain, R3–R1 from
//! an RNA backbone monomer to a branch monomer is a base, and every other
//! link (disulfides, side-chain bridges, ring closures) is a connection.
//! A chain with no free end is cyclic: it starts at its first-drawn monomer
//! and the closing link is a connection. Polymers are numbered per type in
//! drawing order.
use crate::files::Result;
use crate::helm::{Connection, Elem, Helm, Polymer, Unit};
use crate::model::Doc;
use crate::monomers::{Library, Monomer, PolymerType, Role};
use std::collections::{BTreeMap, HashMap};
use std::hash::{Hash, Hasher};
use std::sync::OnceLock;

/// A heavy-atom graph with hydrogen counts and open attachment counts.
#[derive(Clone, Debug, Default)]
struct Graph {
    elem: Vec<String>,
    q: Vec<i32>,
    iso: Vec<u16>,
    h: Vec<i32>,
    open: Vec<u8>,
    adj: Vec<Vec<usize>>,
}

fn hash<T: Hash>(t: T) -> u64 {
    let mut s = std::collections::hash_map::DefaultHasher::new();
    t.hash(&mut s);
    s.finish()
}

impl Graph {
    /// Refined atom colours (Weisfeiler-Lehman).
    fn colors(&self) -> Vec<u64> {
        let n = self.elem.len();
        let mut c: Vec<u64> = (0..n)
            .map(|i| hash((&self.elem[i], self.q[i], self.iso[i], self.h[i], self.open[i], self.adj[i].len())))
            .collect();
        let mut classes = 0;
        for _ in 0..n.max(1) {
            let next: Vec<u64> = (0..n)
                .map(|i| {
                    let mut nb: Vec<u64> = self.adj[i].iter().map(|&j| c[j]).collect();
                    nb.sort_unstable();
                    hash((c[i], nb))
                })
                .collect();
            let mut distinct = next.clone();
            distinct.sort_unstable();
            distinct.dedup();
            c = next;
            if distinct.len() == classes {
                break;
            }
            classes = distinct.len()
        }
        c
    }
}

fn graph_hash(colors: &[u64]) -> u64 {
    let mut v = colors.to_vec();
    v.sort_unstable();
    hash(v)
}

/// An isomorphism `a` → `b` that respects the colours.
fn isomorphism(a: &Graph, ca: &[u64], b: &Graph, cb: &[u64]) -> Option<Vec<usize>> {
    let n = a.elem.len();
    if n != b.elem.len() {
        return None;
    }
    if n == 0 {
        return Some(vec![]);
    }
    // Visit `a` breadth-first from its rarest colour.
    let mut freq: HashMap<u64, usize> = HashMap::new();
    for c in ca {
        *freq.entry(*c).or_default() += 1
    }
    let mut order = vec![];
    let mut seen = vec![false; n];
    while order.len() < n {
        let s = (0..n).filter(|&i| !seen[i]).min_by_key(|&i| (freq[&ca[i]], i))?;
        seen[s] = true;
        let mut k = order.len();
        order.push(s);
        while k < order.len() {
            for &j in &a.adj[order[k]] {
                if !seen[j] {
                    seen[j] = true;
                    order.push(j)
                }
            }
            k += 1
        }
    }
    let mut map = vec![usize::MAX; n];
    let mut used = vec![false; n];
    let mut budget = 200_000usize;
    #[allow(clippy::too_many_arguments)] // the search state, passed down the recursion
    fn step(
        k: usize,
        order: &[usize],
        a: &Graph,
        ca: &[u64],
        b: &Graph,
        cb: &[u64],
        map: &mut [usize],
        used: &mut [bool],
        budget: &mut usize,
    ) -> bool {
        if k == order.len() {
            return true;
        }
        if *budget == 0 {
            return false;
        }
        *budget -= 1;
        let u = order[k];
        let anchor = a.adj[u].iter().find(|&&w| map[w] != usize::MAX).copied();
        let candidates: Vec<usize> = match anchor {
            Some(w) => b.adj[map[w]].clone(),
            None => (0..b.elem.len()).collect(),
        };
        let mapped_u = a.adj[u].iter().filter(|&&w| map[w] != usize::MAX).count();
        for v in candidates {
            if used[v] || cb[v] != ca[u] {
                continue;
            }
            if !a.adj[u].iter().all(|&w| map[w] == usize::MAX || b.adj[v].contains(&map[w])) {
                continue;
            }
            if b.adj[v].iter().filter(|&&x| used[x]).count() != mapped_u {
                continue;
            }
            map[u] = v;
            used[v] = true;
            if step(k + 1, order, a, ca, b, cb, map, used, budget) {
                return true;
            }
            map[u] = usize::MAX;
            used[v] = false;
        }
        false
    }
    step(0, &order, a, ca, b, cb, &mut map, &mut used, &mut budget).then_some(map)
}

/// The heavy-atom graph of a drawing: (graph, heavy index → doc atom).
fn doc_graph(d: &Doc) -> (Graph, Vec<usize>) {
    let vals = d.valences();
    let heavy: Vec<usize> = (0..d.atoms.len()).filter(|&i| d.atoms[i].e != "H").collect();
    let mut index = vec![usize::MAX; d.atoms.len()];
    for (k, &i) in heavy.iter().enumerate() {
        index[i] = k
    }
    let mut g = Graph::default();
    for &i in &heavy {
        let a = &d.atoms[i];
        g.elem.push(a.e.clone());
        g.q.push(a.q);
        g.iso.push(a.isotope);
        g.h.push(d.hydrogens(i, vals[i]).max(0));
        g.open.push(0);
        g.adj.push(vec![]);
    }
    for b in &d.bonds {
        if b.2 == 17 {
            continue;
        }
        let (x, y) = (index[b.0], index[b.1]);
        match (x != usize::MAX, y != usize::MAX) {
            (true, true) => {
                g.adj[x].push(y);
                g.adj[y].push(x)
            }
            (true, false) => g.h[x] += 1,
            (false, true) => g.h[y] += 1,
            _ => {}
        }
    }
    (g, heavy)
}

/// A library monomer with some attachment points linked.
struct Variant {
    monomer: usize,
    graph: Graph,
    colors: Vec<u64>,
    /// Linked R numbers per graph atom.
    open: Vec<Vec<u8>>,
    /// CIP label per graph atom (None when not a defined stereocentre).
    cip: Vec<Option<char>>,
    /// The monomer's built structure, shared by its variants, with each
    /// graph atom's place in it ([`Matcher::same_configuration`]).
    built: std::sync::Arc<Doc>,
    doc_atom: Vec<usize>,
    /// Per graph atom and linked R number, the cap atom of that point in
    /// `built` (the atom the link replaces).
    caps: Vec<Vec<(u8, usize)>>,
}

/// Library monomers by graph hash.
pub struct Index {
    variants: Vec<Variant>,
    by_hash: HashMap<u64, Vec<usize>>,
    /// Monomers that could not be built (symbol: reason).
    pub failed: Vec<String>,
    /// Heavy atoms of the largest variant: a bigger piece matches nothing.
    largest: usize,
}

fn subsets(k: usize) -> Vec<u32> {
    if k <= 4 {
        return (0..1u32 << k).collect();
    }
    let all = (1u32 << k) - 1;
    let mut v = vec![0, all];
    for i in 0..k {
        v.push(1 << i);
        for j in i + 1..k {
            v.push(1 << i | 1 << j)
        }
    }
    v
}

impl Index {
    pub fn new(lib: &Library) -> Self {
        let mut ix = Index { variants: vec![], by_hash: HashMap::new(), failed: vec![], largest: 0 };
        for (mi, m) in lib.monomers.iter().enumerate() {
            // A BLOB has no structure to find (R14-5).
            if m.polymer == crate::monomers::PolymerType::Blob {
                continue;
            }
            let built = match m.build() {
                Ok(b) => b,
                Err(e) => {
                    ix.failed.push(e);
                    continue;
                }
            };
            let (full, heavy) = doc_graph(&built.doc);
            let mut pos = vec![usize::MAX; built.doc.atoms.len()];
            for (k, &i) in heavy.iter().enumerate() {
                pos[i] = k
            }
            let stereo = built.doc.stereo();
            let mut cip_full = vec![None; full.elem.len()];
            for (i, c) in &stereo.centres {
                if pos[*i] != usize::MAX {
                    cip_full[pos[*i]] = *c
                }
            }
            let shared = std::sync::Arc::new(built.doc.clone());
            for mask in subsets(built.attach.len()) {
                let mut g = full.clone();
                let mut open = vec![vec![]; g.elem.len()];
                let mut drop = vec![false; g.elem.len()];
                let mut caps: Vec<Vec<(u8, usize)>> = vec![vec![]; g.elem.len()];
                let mut ok = true;
                for (bit, &(r, cap, at)) in built.attach.iter().enumerate() {
                    if mask & (1 << bit) == 0 {
                        continue;
                    }
                    let a = pos[at];
                    if a == usize::MAX {
                        ok = false;
                        break;
                    }
                    if pos[cap] != usize::MAX {
                        // A heavy cap leaves; its place becomes one hydrogen.
                        drop[pos[cap]] = true;
                        g.h[a] += 1;
                    }
                    g.open[a] += 1;
                    open[a].push(r);
                    caps[a].push((r, cap));
                }
                if !ok {
                    continue;
                }
                let keep: Vec<usize> = (0..g.elem.len()).filter(|&i| !drop[i]).collect();
                let doc_atom: Vec<usize> = keep.iter().map(|&i| heavy[i]).collect();
                let caps: Vec<Vec<(u8, usize)>> = keep.iter().map(|&i| caps[i].clone()).collect();
                let (sub, open, cip) = induced(&g, &keep, open, &cip_full);
                let colors = sub.colors();
                let key = graph_hash(&colors);
                ix.by_hash.entry(key).or_default().push(ix.variants.len());
                ix.largest = ix.largest.max(sub.elem.len());
                ix.variants.push(Variant { monomer: mi, graph: sub, colors, open, cip, built: shared.clone(), doc_atom, caps });
            }
        }
        ix
    }
}

fn induced(g: &Graph, keep: &[usize], open: Vec<Vec<u8>>, cip: &[Option<char>]) -> (Graph, Vec<Vec<u8>>, Vec<Option<char>>) {
    let mut index = vec![usize::MAX; g.elem.len()];
    for (k, &i) in keep.iter().enumerate() {
        index[i] = k
    }
    let mut s = Graph::default();
    let mut o = vec![];
    let mut c = vec![];
    for &i in keep {
        s.elem.push(g.elem[i].clone());
        s.q.push(g.q[i]);
        s.iso.push(g.iso[i]);
        s.h.push(g.h[i]);
        s.open.push(g.open[i]);
        s.adj.push(g.adj[i].iter().filter(|&&j| index[j] != usize::MAX).map(|&j| index[j]).collect());
        o.push(open[i].clone());
        c.push(cip[i]);
    }
    (s, o, c)
}

/// The index of the editor's library, built on first use.
#[cfg(test)]
pub fn global_index() -> &'static Index {
    index_for(crate::monomers::global())
}

/// The index of `lib`, built once per library (R14-4: the editor's library
/// can be replaced; an index holds positions in its own library only).
pub fn index_for(lib: &'static Library) -> &'static Index {
    type Cache = std::sync::RwLock<HashMap<usize, &'static Index>>;
    static IX: OnceLock<Cache> = OnceLock::new();
    let key = crate::monomers::library_key(lib);
    let ix = IX.get_or_init(Default::default);
    if let Some(i) = ix.read().unwrap_or_else(|e| e.into_inner()).get(&key) {
        return i;
    }
    let made: &'static Index = Box::leak(Box::new(Index::new(lib)));
    ix.write().unwrap_or_else(|e| e.into_inner()).entry(key).or_insert(made)
}

/// The HELM of every biopolymer in `d` with the editor's library.
pub fn helm_of(d: &Doc) -> Result<String> {
    // BLOBs are written as BLOB polymers around the rest (R14-5).
    if let Some(h) = crate::blob::helm(d, helm_of) {
        return h;
    }
    // Residues with unknown monomers (`?`) are read from their labels: they
    // have no structure to recognise (R14-3).
    if let Some(t) = crate::helm_extra::unknown_helm(d, false) {
        return Ok(t);
    }
    let lib = crate::monomers::global();
    Ok(recognize(d, lib, index_for(lib))?.write())
}

/// Copy As HELM (Natural Analog) with the library: every recognised
/// monomer is written as its natural analog (X for peptides and N for
/// bases without one; sugars R, linkers P).
pub fn natural_analog_of(d: &Doc) -> Result<String> {
    natural_analog_read(d).map(|x| x.0)
}

/// `natural_analog_of`, and whether the reading took an inline-SMILES
/// residue (written X), where the skeleton matcher may know better (a
/// charged lysine is K there).
pub fn natural_analog_read(d: &Doc) -> Result<(String, bool)> {
    if let Some(t) = crate::helm_extra::unknown_helm(d, true) {
        return Ok((t, false));
    }
    if let Some(h) = crate::blob::helm(d, natural_analog_of) {
        return h.map(|h| (h, false));
    }
    let lib = crate::monomers::global();
    let mut h = recognize(d, lib, index_for(lib))?;
    let inline = h.write().contains("[*:");
    to_natural(&mut h, lib);
    Ok((h.write(), inline))
}

pub fn to_natural(h: &mut Helm, lib: &Library) {
    fn walk(units: &mut [Unit], kind: PolymerType, lib: &Library) {
        for u in units {
            match u {
                Unit::Plain(elems, _) => {
                    for e in elems.iter_mut() {
                        // An inline-SMILES residue (verify-16) has no analog.
                        if kind == PolymerType::Peptide && e.id.contains("[*:") && lib.find(kind, &e.id).is_none() {
                            e.id = "X".into();
                            e.bracket = false;
                            continue;
                        }
                        let Some(m) = lib.find(kind, &e.id) else { continue };
                        let nat = if m.natural.chars().count() == 1 && m.natural != "X" {
                            m.natural.clone()
                        } else {
                            match (kind, m.role) {
                                (PolymerType::Peptide, _) => "X".into(),
                                (PolymerType::Rna, Role::Branch) => "N".into(),
                                (PolymerType::Rna, _) if m.has_r(3) => "R".into(),
                                (PolymerType::Rna, _) => "P".into(),
                                _ => continue,
                            }
                        };
                        e.bracket = nat.chars().count() != 1;
                        e.id = nat;
                    }
                }
                Unit::Group(inner, _) => walk(inner, kind, lib),
            }
        }
    }
    for p in &mut h.polymers {
        walk(&mut p.units, p.kind, lib)
    }
}

/// Bonds of the heavy graph: (heavy a, heavy b, doc bond kind).
fn heavy_bonds(d: &Doc, heavy: &[usize]) -> Vec<(usize, usize, u8)> {
    let mut index = vec![usize::MAX; d.atoms.len()];
    for (k, &i) in heavy.iter().enumerate() {
        index[i] = k
    }
    d.bonds
        .iter()
        .filter(|b| b.2 != 17 && index[b.0] != usize::MAX && index[b.1] != usize::MAX)
        .map(|b| (index[b.0], index[b.1], b.2))
        .collect()
}

/// Whether bond a–b lies in a ring of at most `max` atoms.
fn in_small_ring(g: &Graph, a: usize, b: usize, max: usize) -> bool {
    in_ring_without(g, a, b, max, &|_, _| false)
}

/// Whether bond a–b lies in a ring of at most `max` atoms that uses no bond
/// `skip` names.
fn in_ring_without(g: &Graph, a: usize, b: usize, max: usize, skip: &dyn Fn(usize, usize) -> bool) -> bool {
    let mut dist = HashMap::from([(a, 0usize)]);
    let mut queue = std::collections::VecDeque::from([a]);
    while let Some(x) = queue.pop_front() {
        let d = dist[&x];
        if d + 1 >= max {
            continue;
        }
        for &y in &g.adj[x] {
            if x == a && y == b || skip(x, y) {
                continue;
            }
            if y == b {
                return true;
            }
            if let std::collections::hash_map::Entry::Vacant(e) = dist.entry(y) {
                e.insert(d + 1);
                queue.push_back(y)
            }
        }
    }
    false
}

/// Cut candidates: (primary, secondary) bond indices into `bonds`.
/// `relaxed` (the second reading, R14-3) also cuts an amide in a small ring
/// that another amide not touching it closes: the ring of a cyclic
/// dipeptide (diketopiperazine) is two peptide bonds, not one monomer.
fn cut_bonds(g: &Graph, bonds: &[(usize, usize, u8)], relaxed: bool) -> (Vec<usize>, Vec<usize>) {
    let double_o = |c: usize| bonds.iter().any(|&(x, y, k)| (x == c || y == c) && crate::model::bond_order(k) == 2. && g.elem[x + y - c] == "O");
    let heavy_deg = |i: usize| g.adj[i].len();
    let (mut primary, mut secondary) = (vec![], vec![]);
    for (k, &(x, y, kind)) in bonds.iter().enumerate() {
        if crate::model::bond_order(kind) != 1. || kind == 14 {
            continue;
        }
        let pair = |p: &str, q: &str| {
            if g.elem[x] == p && g.elem[y] == q {
                Some((x, y))
            } else if g.elem[y] == p && g.elem[x] == q {
                Some((y, x))
            } else {
                None
            }
        };
        let mut class = 0; // 1 primary, 2 secondary
        if let Some((c, n)) = pair("C", "N") {
            if double_o(c) {
                class = if heavy_deg(n) >= 2 { 1 } else { 2 };
            } else if g.adj[c].iter().any(|&o| g.elem[o] == "O" && in_small_ring(g, c, o, 8)) && g.adj[n].len() == 3 && g.adj[n].iter().filter(|&&m| m != c && in_small_ring(g, n, m, 8)).count() == 2 {
                class = 1; // glycosidic bond
            }
        } else if let Some((_, o)) = pair("P", "O") {
            if g.adj[o].len() == 2 && g.adj[o].iter().any(|&c| g.elem[c] == "C") {
                class = 1
            }
        } else if pair("S", "S").is_some() {
            class = 1
        }
        // A disulfide between neighbouring residues closes an 8-ring
        // through their amide (R12-0): S–S is kept whole only in rings of up
        // to seven atoms, and a ring that runs through S–S does not keep
        // another bond whole.
        let ss = |p: usize, q: usize| g.elem[p] == "S" && g.elem[q] == "S";
        let other_amide = |p: usize, q: usize| {
            relaxed && class == 1 && ![p, q].iter().any(|e| *e == x || *e == y) && {
                let pair = if g.elem[p] == "C" && g.elem[q] == "N" { Some(p) } else if g.elem[q] == "C" && g.elem[p] == "N" { Some(q) } else { None };
                pair.is_some_and(double_o)
            }
        };
        let small = if ss(x, y) { in_ring_without(g, x, y, 7, &|_, _| false) } else { in_ring_without(g, x, y, 8, &|p, q| ss(p, q) || other_amide(p, q)) };
        if class == 0 || small {
            continue;
        }
        if class == 1 {
            primary.push(k)
        } else {
            secondary.push(k)
        }
    }
    (primary, secondary)
}

/// The bonds at each of `n` atoms, by index in `bonds` (ascending).
fn incidence(n: usize, bonds: &[(usize, usize, u8)]) -> Vec<Vec<usize>> {
    let mut v = vec![vec![]; n];
    for (k, &(x, y, _)) in bonds.iter().enumerate() {
        v[x].push(k);
        if y != x {
            v[y].push(k)
        }
    }
    v
}

/// Whether carbon (or any atom) `c` has a double bond to an oxygen.
fn double_o(g: &Graph, bonds: &[(usize, usize, u8)], inc: &[Vec<usize>], c: usize) -> bool {
    inc[c].iter().any(|&k| {
        let (x, y, kind) = bonds[k];
        crate::model::bond_order(kind) == 2. && g.elem[x + y - c] == "O"
    })
}

/// Connected pieces of `g` without the `cut` bonds.
fn pieces(n: usize, bonds: &[(usize, usize, u8)], cut: &[bool]) -> Vec<Vec<usize>> {
    let mut parent: Vec<usize> = (0..n).collect();
    fn root(p: &mut [usize], mut i: usize) -> usize {
        while p[i] != i {
            p[i] = p[p[i]];
            i = p[i]
        }
        i
    }
    for (k, &(x, y, _)) in bonds.iter().enumerate() {
        if !cut[k] {
            let (a, b) = (root(&mut parent, x), root(&mut parent, y));
            parent[a] = b
        }
    }
    let mut groups: BTreeMap<usize, Vec<usize>> = BTreeMap::new();
    for i in 0..n {
        let r = root(&mut parent, i);
        groups.entry(r).or_default().push(i)
    }
    let mut v: Vec<Vec<usize>> = groups.into_values().collect();
    v.sort_by_key(|p| p[0]);
    v
}

/// A matched piece: variant and piece atom → variant atom.
#[derive(Clone)]
struct Match {
    variant: usize,
    map: Vec<usize>,
}

struct Matcher<'a> {
    g: &'a Graph,
    bonds: &'a [(usize, usize, u8)],
    ix: &'a Index,
    cip: OnceLock<Vec<Option<char>>>,
    doc: &'a Doc,
    /// The stereocentres of `doc` (shared by both readings of `recognize`).
    centres: &'a OnceLock<Vec<(usize, Option<char>)>>,
    heavy: &'a [usize],
    cache: HashMap<(Vec<usize>, Vec<u8>), Option<Match>>,
    /// The bonds at each atom (review-18: a piece's graph was built from
    /// every bond of the drawing, for every piece in every round, and a
    /// 120-mer with 60 protected side chains took seconds to read).
    inc: &'a [Vec<usize>],
}

impl<'a> Matcher<'a> {
    fn cip(&self) -> &[Option<char>] {
        self.cip.get_or_init(|| {
            let mut v = vec![None; self.g.elem.len()];
            let mut pos = vec![usize::MAX; self.doc.atoms.len()];
            for (k, &i) in self.heavy.iter().enumerate() {
                pos[i] = k
            }
            for &(i, c) in self.centres.get_or_init(|| self.doc.stereo().centres) {
                if pos.get(i).is_some_and(|&p| p != usize::MAX) {
                    v[pos[i]] = c
                }
            }
            v
        })
    }
    /// The bonds at each atom, by index.
    fn incident(&self) -> &'a [Vec<usize>] {
        self.inc
    }
    /// The piece holding atom `a` without the `cut` bonds, sorted: the entry
    /// of [`pieces`] that holds `a`, found from `a` alone (review-22: each
    /// trial cut of a long chain re-read the whole drawing).
    fn component(&self, a: usize, cut: &[bool]) -> Vec<usize> {
        let inc = self.incident();
        let mut seen = std::collections::HashSet::from([a]);
        let mut stack = vec![a];
        while let Some(x) = stack.pop() {
            for &k in &inc[x] {
                if cut[k] {
                    continue;
                }
                let (p, q, _) = self.bonds[k];
                let y = p + q - x;
                if seen.insert(y) {
                    stack.push(y)
                }
            }
        }
        let mut v: Vec<usize> = seen.into_iter().collect();
        v.sort_unstable();
        v
    }
    /// The pieces holding the ends of bond `k` (one when they are joined).
    fn components_at(&self, k: usize, cut: &[bool]) -> Vec<Vec<usize>> {
        let (x, y, _) = self.bonds[k];
        let a = self.component(x, cut);
        if a.binary_search(&y).is_ok() {
            return vec![a];
        }
        let b = self.component(y, cut);
        // In drawing order, as `pieces` lists them.
        if a[0] < b[0] {
            vec![a, b]
        } else {
            vec![b, a]
        }
    }
    /// The piece's graph with cut bonds as open points.
    fn piece_graph(&self, atoms: &[usize], cut: &[bool]) -> Graph {
        let mut local = HashMap::new();
        for (k, &i) in atoms.iter().enumerate() {
            local.insert(i, k);
        }
        let mut s = Graph::default();
        for &i in atoms {
            s.elem.push(self.g.elem[i].clone());
            s.q.push(self.g.q[i]);
            s.iso.push(self.g.iso[i]);
            s.h.push(self.g.h[i]);
            s.open.push(0);
            s.adj.push(vec![]);
        }
        // The bonds at the piece's atoms, in the drawing's order.
        let inc = self.incident();
        let mut ks: Vec<usize> = atoms.iter().flat_map(|&i| inc[i].iter().copied()).collect();
        ks.sort_unstable();
        ks.dedup();
        for k in ks {
            let (x, y, _) = self.bonds[k];
            match (local.get(&x), local.get(&y)) {
                (Some(&a), Some(&b)) if !cut[k] => {
                    s.adj[a].push(b);
                    s.adj[b].push(a)
                }
                (Some(&a), Some(&b)) => {
                    // A cut inside one piece (a ring closure): both ends open.
                    for e in [a, b] {
                        s.h[e] += 1;
                        s.open[e] += 1
                    }
                }
                (Some(&a), None) | (None, Some(&a)) => {
                    s.h[a] += 1;
                    s.open[a] += 1
                }
                _ => {}
            }
        }
        s
    }
    /// The cut bonds at piece atom `a` (graph index): the atom at the other
    /// end and the bond's index.
    fn cut_at(&self, a: usize, cut: &[bool], piece: &[usize]) -> Vec<(usize, usize)> {
        let mut out = vec![];
        for &k in &self.incident()[a] {
            let (x, y, _) = self.bonds[k];
            if !cut[k] {
                continue;
            }
            let other = if x == a { y } else if y == a { x } else { continue };
            // A cut inside the piece (a ring closure) is not a link.
            if piece.binary_search(&other).is_err() {
                out.push((other, k))
            }
        }
        out
    }
    /// True when every stereocentre the piece and the variant share has the
    /// same configuration, read from the two drawings themselves rather than
    /// from their CIP labels (verify-15). A CIP label depends on what the
    /// points carry — an LNA sugar's C3' is (R) inside a strand and (S) as
    /// the free monomer — so a strand of two LNA residues matched no
    /// monomer at all. `None` when the pieces cannot be compared this way
    /// (an atom with two links, no geometry): the caller then keeps to the
    /// CIP labels.
    fn same_configuration(&self, atoms: &[usize], m: &Match, v: &Variant, cut: &[bool]) -> Option<bool> {
        // Piece atom of each variant atom.
        let mut back = vec![usize::MAX; v.graph.elem.len()];
        for (k, &a) in m.map.iter().enumerate() {
            back[a] = k
        }
        let mut compared = 0;
        for (k, &a) in atoms.iter().enumerate() {
            let va = m.map[k];
            if v.cip[va].is_none() && self.cip()[a].is_none() {
                continue;
            }
            let (di, vi) = (self.heavy[a], v.doc_atom[va]);
            // The ligands of the centre, in the variant's order: its
            // neighbours in the piece, then the atoms its links replace.
            let mut drawn: Vec<Option<usize>> = vec![];
            let mut model: Vec<Option<usize>> = vec![];
            for &vn in &v.graph.adj[va] {
                let kn = back[vn];
                if kn == usize::MAX {
                    return None;
                }
                drawn.push(Some(self.heavy[atoms[kn]]));
                model.push(Some(v.doc_atom[vn]));
            }
            let links = self.cut_at(a, cut, atoms);
            let caps = &v.caps[va];
            if links.len() != caps.len() || links.len() > 1 {
                // Two links on one atom: which cap each stands for is not
                // decided here.
                return None;
            }
            for (&(other, _), &(_, cap)) in links.iter().zip(caps) {
                drawn.push(Some(self.heavy[other]));
                model.push(Some(cap));
            }
            // The implicit hydrogen, when the centre has one.
            while drawn.len() < 4 {
                drawn.push(None);
                model.push(None);
            }
            if drawn.len() != 4 {
                return None;
            }
            let (x, y) = (crate::inchi::handedness(self.doc, di, &drawn), crate::inchi::handedness(&v.built, vi, &model));
            match (x, y) {
                (Some(x), Some(y)) if x != y => return Some(false),
                (Some(_), Some(_)) => compared += 1,
                _ => return None,
            }
        }
        (compared > 0).then_some(true)
    }
    /// The open points per piece atom, as [`Matcher::piece_graph`] counts
    /// them: a cut bond, or a bond leaving `atoms`.
    fn open_points(&self, atoms: &[usize], cut: &[bool]) -> Vec<u8> {
        let inc = self.incident();
        let sorted = atoms.windows(2).all(|w| w[0] < w[1]);
        let inside = |a: usize| if sorted { atoms.binary_search(&a).is_ok() } else { atoms.contains(&a) };
        atoms
            .iter()
            .map(|&i| {
                inc[i]
                    .iter()
                    .map(|&k| {
                        let (x, y, _) = self.bonds[k];
                        // A bond from an atom to itself is listed once and
                        // counted once on each end, as the graph does.
                        let ends = if x == y { 2 } else { 1 };
                        if cut[k] || !inside(x + y - i) {
                            ends
                        } else {
                            0
                        }
                    })
                    .sum()
            })
            .collect()
    }
    fn find(&mut self, atoms: &[usize], cut: &[bool]) -> Option<Match> {
        // Review-22 (R22-0): the reading looks up every piece in every round;
        // the key is found without building the piece's graph (a protected
        // 200-mer built 54 000 of them per reading).
        // A piece larger than every monomer matches none (the whole chain).
        if atoms.len() > self.ix.largest {
            return None;
        }
        let key = (atoms.to_vec(), self.open_points(atoms, cut));
        if let Some(m) = self.cache.get(&key) {
            return m.clone();
        }
        let s = self.piece_graph(atoms, cut);
        debug_assert_eq!(s.open, key.1);
        let colors = s.colors();
        let mut found: Vec<Match> = vec![];
        for &vi in self.ix.by_hash.get(&graph_hash(&colors)).map(Vec::as_slice).unwrap_or(&[]) {
            let v = &self.ix.variants[vi];
            if found.iter().any(|f| self.ix.variants[f.variant].monomer == v.monomer) {
                continue;
            }
            if let Some(map) = isomorphism(&s, &colors, &v.graph, &v.colors) {
                found.push(Match { variant: vi, map });
                // Enough for every stereoisomer an installed library holds
                // of one skeleton (threonine: T, dT, aThr, daThr and their
                // copies in each library); six cut allo-threonine off (R13-0).
                if found.len() >= 48 {
                    break;
                }
            }
        }
        // Several monomers may share the skeleton (L and D forms): take the
        // one whose stereocentres agree with the drawing. One that
        // disagrees is never taken, even when it is the only one, or a
        // drawn D-amino acid would be written as its L form (review-12).
        let best = if found.is_empty() {
            None
        } else {
            let cip = self.cip().to_vec();
            let agrees = |m: &Match| {
                let v = &self.ix.variants[m.variant];
                let by_label = atoms.iter().enumerate().all(|(k, &i)| match (cip[i], v.cip[m.map[k]]) {
                    (Some(a), Some(b)) => a == b,
                    _ => true,
                });
                // CIP labels differ with the context the points sit in, so
                // a disagreement is checked against the drawings themselves
                // (verify-15).
                by_label || self.same_configuration(atoms, m, v, cut).unwrap_or(false)
            };
            // Among agreeing stereoisomers of a stereo-free residue
            // (generated nucleotide labels carry no stereo), the part the
            // label names (`fR`, not its arabino form `aFR`).
            let named = |m: &Match| {
                let monomer = self.ix.variants[m.variant].monomer;
                HINTS.with(|h| {
                    let h = h.borrow();
                    atoms.iter().any(|&a| self.heavy.get(a).and_then(|&i| h.get(i)).is_some_and(|v| v.contains(&monomer)))
                })
            };
            found.iter().find(|m| agrees(m) && named(m)).or_else(|| found.iter().find(|m| agrees(m))).cloned()
        };
        self.cache.insert(key, best.clone());
        best
    }
}

thread_local! {
    /// Per atom of the expanded drawing being read: the library monomers
    /// (indices) that the generated nucleotide label it came from names
    /// (round 15, fixtures 42 and 44).
    static HINTS: std::cell::RefCell<Vec<Vec<usize>>> = const { std::cell::RefCell::new(Vec::new()) };
}
/// Sets [`HINTS`] for one reading and restores the previous set after it.
struct Hints(Vec<Vec<usize>>);
impl Hints {
    /// `d` the drawing with labels, `origin` the label atom of each atom of
    /// its expansion (`crate::labels::expand_all`).
    fn of(d: &Doc, origin: &[usize], lib: &Library) -> Self {
        let mut by_label: HashMap<usize, Vec<usize>> = HashMap::new();
        for (i, a) in d.atoms.iter().enumerate() {
            let Some(g) = crate::nucleotide_parts::resolve(&a.e) else { continue };
            let mut named = vec![];
            for sym in [Some(&g.sugar), Some(&g.base), g.phosphate.as_ref()].into_iter().flatten() {
                named.extend(lib.monomers.iter().enumerate().filter(|(_, m)| m.polymer == PolymerType::Rna && &m.symbol == sym).map(|(k, _)| k));
            }
            by_label.insert(i, named);
        }
        let per_atom: Vec<Vec<usize>> = if by_label.is_empty() { vec![] } else { origin.iter().map(|o| by_label.get(o).cloned().unwrap_or_default()).collect() };
        Hints(HINTS.with(|h| std::mem::replace(&mut *h.borrow_mut(), per_atom)))
    }
}
impl Drop for Hints {
    fn drop(&mut self) {
        let before = std::mem::take(&mut self.0);
        HINTS.with(|h| *h.borrow_mut() = before);
    }
}

/// One recognised monomer.
struct Res<'a> {
    monomer: &'a Monomer,
    /// Smallest drawing atom index (drawing order).
    first: usize,
}

/// Recognises the biopolymers of `d`.
pub fn recognize(d: &Doc, lib: &Library, ix: &Index) -> Result<Helm> {
    // The stereocentres of the drawing read, found once for both readings
    // (review-18: perception is the dearest step on a long protected chain).
    let centres = OnceLock::new();
    let first = recognize_with(d, lib, ix, false, &centres);
    if first.is_ok() {
        return first;
    }
    // A second reading (R14-3): the ring of a cyclic dipeptide is cut, and
    // a thioether bridge between residues is cut out as a CHEM linker.
    recognize_with(d, lib, ix, true, &centres).or(first)
}

fn recognize_with(d: &Doc, lib: &Library, ix: &Index, relaxed: bool, centres: &OnceLock<Vec<(usize, Option<char>)>>) -> Result<Helm> {
    let not = || "Not a biopolymer".to_string();
    // Contracted library residues are built from their monomers, so their
    // stereo (D-Ala) is read back (R13-3).
    let d = crate::residue_lib::for_helm(d);
    let (d, _hints) = if crate::labels::has_custom(&d) {
        match crate::labels::expand_all(&d) {
            Some((mut x, origin)) => {
                // Library residues expanded through their labels (a residue
                // with atoms drawn on it, or next to an inline residue) keep
                // their monomer's configuration (verify-17: a methyl on Ile
                // copied, saved and reopened as N-methyl-isoleucine with no
                // stereo, and an L residue beside inline atoms read as its
                // label, whatever its form).
                let residues: Vec<usize> = (0..d.atoms.len()).filter(|&i| crate::biopoly::is_residue(&d, i)).collect();
                crate::residue_expand::configure(&mut x, &d, &origin, &residues);
                let hints = Hints::of(&d, &origin, lib);
                (std::borrow::Cow::Owned(x), Some(hints))
            }
            None => (d, None),
        }
    } else {
        (d, None)
    };
    if d.atoms.is_empty() || d.atoms.iter().any(|a| crate::model::element(&a.e).is_none() || a.query.is_some()) {
        return Err(not());
    }
    let (g, heavy) = doc_graph(&d);
    let bonds = heavy_bonds(&d, &heavy);
    let (primary, secondary) = cut_bonds(&g, &bonds, relaxed);
    let mut cut = vec![false; bonds.len()];
    for &k in &primary {
        cut[k] = true
    }
    let inc = incidence(g.elem.len(), &bonds);
    let mut m = Matcher { g: &g, bonds: &bonds, ix, cip: OnceLock::new(), doc: &d, heavy: &heavy, cache: HashMap::new(), inc: &inc, centres };
    // The drawing may already be library monomers, each whole: a monomer
    // whose own structure holds one of the bonds that join monomers (the
    // urea of citrulline, the amide of a CHEM linker) must not be cut into
    // pieces, so the uncut reading is taken first (R13-5). Such a drawing is
    // the one case where a HELM of CHEM monomers alone is still a reading of
    // it: elsewhere a molecule that is no biopolymer stays one.
    let uncut = vec![false; bonds.len()];
    let whole_parts = pieces(g.elem.len(), &bonds, &uncut);
    let whole: Option<Vec<Match>> = whole_parts.iter().map(|p| m.find(p, &uncut)).collect();
    if let Some(matches) = whole.filter(|_| !relaxed) {
        let res: Vec<Res> = whole_parts
            .iter()
            .zip(&matches)
            .map(|(atoms, mt)| Res {
                monomer: &lib.monomers[ix.variants[mt.variant].monomer],
                first: atoms.iter().map(|&a| heavy[a]).min().unwrap_or(0),
            })
            .collect();
        return assemble_helm(&res, &[], true);
    }
    let mut rounds = 0;
    // Thioether bonds cut out of a bridge (R14-3): a piece joined only by
    // them that matches no monomer is a CHEM linker.
    let mut thio = vec![false; bonds.len()];
    // Pieces read as inline-SMILES peptide monomers (verify-16).
    let mut inline: Vec<Vec<usize>> = vec![];
    let (parts, matches) = loop {
        rounds += 1;
        if rounds > 4 * bonds.len() + 10 {
            return Err(not());
        }
        let parts = pieces(g.elem.len(), &bonds, &cut);
        let matches: Vec<Option<Match>> = parts.iter().map(|p| m.find(p, &cut)).collect();
        let bads: Vec<usize> = (0..parts.len()).filter(|&i| matches[i].is_none() && !is_linker(&parts[i], &bonds, &cut, &thio, m.incident()) && !inline.contains(&parts[i])).collect();
        if bads.is_empty() {
            break (parts, matches);
        }
        // The first piece that can be mended is mended (split, merge, a
        // thioether cut); a piece that sits in a peptide backbone and can
        // not is then read as an inline-SMILES peptide monomer, once its
        // neighbours are monomers (verify-16; before, the first piece that
        // could not be mended ended the reading).
        let mut fixed = bads.iter().any(|&bad| mend(&g, &bonds, &secondary, &parts[bad], &mut cut, &mut thio, &mut m, lib, ix, relaxed));
        // (Second reading only, after the thioether cuts had their chance.)
        if !fixed && relaxed {
            if let Some(&bad) = bads.iter().find(|&&bad| inline_residue(&g, &bonds, &inc, &cut, &parts[bad], &parts, &matches, &inline, lib, ix).is_some()) {
                let piece = c_cap_split(&g, &bonds, &secondary, &parts[bad], &mut cut, &inline, &mut m, lib, ix);
                inline.push(piece.unwrap_or_else(|| parts[bad].clone()));
                fixed = true;
            }
        }
        // R23-1: a piece joined only to an N-terminal cap, whose backbone
        // carbonyl ends in a primary amide (`[ac].[NMeGln].[am]`): the
        // amide's NH2 is the C-terminal cap when the rest then reads as one
        // inline residue between the two caps (`c_cap_split`).
        if !fixed && relaxed {
            if let Some(piece) = bads.iter().find_map(|&bad| {
                n_capped_only(&g, &bonds, &inc, &cut, &parts[bad], &parts, &matches, lib, ix).then_some(())?;
                c_cap_split(&g, &bonds, &secondary, &parts[bad], &mut cut, &inline, &mut m, lib, ix)
            }) {
                inline.push(piece);
                fixed = true;
            }
        }
        // A protecting group on a side chain (R18-1: the carbamate of a Boc
        // or Fmoc on Lys, a trityl thioether on Cys) is cut off like a
        // peptide bond; it joins its residue again when that makes one
        // inline-SMILES residue.
        if !fixed && relaxed {
            if let Some(piece) = bads.iter().find_map(|&bad| side_chain_merge(&g, &bonds, &mut cut, &mut thio, bad, &parts, &matches, &inline, &mut m, lib, ix)) {
                let split = c_cap_split(&g, &bonds, &secondary, &piece, &mut cut, &inline, &mut m, lib, ix);
                inline.push(split.unwrap_or(piece));
                fixed = true;
            }
        }
        if !fixed {
            return Err(not());
        }
    };
    // Each linker piece is an inline CHEM monomer, its cut atoms R1, R2…
    let linkers: Vec<Option<(Monomer, Vec<Vec<u8>>)>> = parts
        .iter()
        .zip(&matches)
        .map(|(atoms, mt)| {
            if mt.is_some() {
                None
            } else if inline.contains(atoms) {
                inline_residue(&g, &bonds, &inc, &cut, atoms, &parts, &matches, &inline, lib, ix).map(|ends| inline_monomer(&d, &heavy, &bonds, &cut, atoms, &ends))
            } else {
                Some(linker_monomer(&d, &heavy, &bonds, &cut, atoms))
            }
        })
        .collect();
    if linkers.iter().flatten().any(|(m, _)| m.smiles.is_empty()) || matches.iter().zip(&linkers).any(|(mt, lk)| mt.is_none() && lk.is_none()) {
        return Err(not());
    }
    // Piece of each heavy atom.
    let mut piece_of = vec![0; g.elem.len()];
    for (p, atoms) in parts.iter().enumerate() {
        for &a in atoms {
            piece_of[a] = p
        }
    }
    let local = |p: usize, a: usize| parts[p].binary_search(&a).unwrap();
    // Remaining linked R numbers per piece atom.
    let mut pool: Vec<Vec<Vec<u8>>> = parts
        .iter()
        .zip(&matches)
        .zip(&linkers)
        .map(|((atoms, mt), lk)| match (mt, lk) {
            (Some(mt), _) => {
                let v = &ix.variants[mt.variant];
                (0..atoms.len()).map(|k| v.open[mt.map[k]].clone()).collect()
            }
            (None, Some((_, open))) => open.clone(),
            (None, None) => vec![vec![]; atoms.len()],
        })
        .collect();
    let mut pending: Vec<usize> = (0..bonds.len()).filter(|&k| cut[k]).collect();
    let mut links: Vec<(usize, u8, usize, u8)> = vec![];
    let prefer = |ra: u8, rb: u8| match (ra, rb) {
        (2, 1) | (1, 2) => 0,
        (3, 3) => 1,
        (3, 1) | (1, 3) => 2,
        _ => 3,
    };
    while !pending.is_empty() {
        // Most constrained bond first.
        let (pi, k) = pending
            .iter()
            .enumerate()
            .min_by_key(|(_, &k)| {
                let (x, y, _) = bonds[k];
                let (px, py) = (piece_of[x], piece_of[y]);
                pool[px][local(px, x)].len() * pool[py][local(py, y)].len()
            })
            .map(|(i, &k)| (i, k))
            .unwrap();
        pending.swap_remove(pi);
        let (x, y, _) = bonds[k];
        let (px, py) = (piece_of[x], piece_of[y]);
        let (lx, ly) = (local(px, x), local(py, y));
        let (ca, cb) = (pool[px][lx].clone(), pool[py][ly].clone());
        let best = ca
            .iter()
            .flat_map(|&a| cb.iter().map(move |&b| (a, b)))
            .filter(|&(a, b)| px != py || lx != ly || a != b)
            .min_by_key(|&(a, b)| (prefer(a, b), a, b))
            .ok_or_else(not)?;
        let rm = |v: &mut Vec<u8>, r: u8| {
            if let Some(i) = v.iter().position(|&x| x == r) {
                v.remove(i);
            }
        };
        rm(&mut pool[px][lx], best.0);
        rm(&mut pool[py][ly], best.1);
        links.push((px, best.0, py, best.1));
    }
    let res: Vec<Res> = parts
        .iter()
        .zip(&matches)
        .zip(&linkers)
        .map(|((atoms, mt), lk)| Res {
            monomer: match (mt, lk) {
                (Some(mt), _) => &lib.monomers[ix.variants[mt.variant].monomer],
                (None, Some((m, _))) => m,
                (None, None) => unreachable!("every piece is a monomer or a linker"),
            },
            first: atoms.iter().map(|&a| heavy[a]).min().unwrap_or(0),
        })
        .collect();
    assemble_helm(&res, &links, false)
}

/// The bonds at the atoms of `piece`, by index (`inc`: the bonds at each
/// atom), in the drawing's order: what a scan of every bond for those that
/// touch the piece finds, without the scan (review-22).
fn touching(piece: &[usize], inc: &[Vec<usize>]) -> Vec<usize> {
    let mut ks: Vec<usize> = piece.iter().flat_map(|&a| inc[a].iter().copied()).collect();
    ks.sort_unstable();
    ks.dedup();
    ks
}

/// True for a piece that is joined to the rest only by cut-out thioether
/// bonds, at least two of them (a bridge, not a cap).
fn is_linker(piece: &[usize], bonds: &[(usize, usize, u8)], cut: &[bool], thio: &[bool], inc: &[Vec<usize>]) -> bool {
    let mut n = 0;
    for k in touching(piece, inc) {
        let (x, y, _) = bonds[k];
        let (a, b) = (piece.binary_search(&x).is_ok(), piece.binary_search(&y).is_ok());
        if cut[k] && (a || b) {
            if !thio[k] || (a && b) {
                return false;
            }
            n += 1
        }
    }
    n >= 2
}

/// Cuts thioether bonds C–S inside `piece` where one side then matches a
/// peptide monomer by itself (the cysteine whose sulfur carries a bridge):
/// first cuts that leave the sulfur with that monomer, then any. True when
/// a cut was kept.
#[allow(clippy::too_many_arguments)] // the recogniser's state
fn thioether_cuts(g: &Graph, bonds: &[(usize, usize, u8)], piece: &[usize], cut: &mut [bool], thio: &mut [bool], m: &mut Matcher, lib: &Library, ix: &Index) -> bool {
    let inside = |k: usize| piece.binary_search(&bonds[k].0).is_ok() && piece.binary_search(&bonds[k].1).is_ok();
    let candidates: Vec<usize> = touching(piece, m.incident())
        .into_iter()
        .filter(|&k| {
            let (x, y, kind) = bonds[k];
            let s = if g.elem[x] == "S" { x } else { y };
            !cut[k]
                && inside(k)
                && kind == 1
                && g.elem[x + y - s] == "C"
                && g.elem[s] == "S"
                && g.q[s] == 0
                && g.adj[s].len() == 2
                && g.adj[s].iter().all(|&c| g.elem[c] == "C")
                && !in_small_ring(g, x, y, 8)
        })
        .collect();
    let mut kept = false;
    for keep_sulfur in [true, false] {
        for &k in &candidates {
            if cut[k] {
                continue;
            }
            let (x, y, _) = bonds[k];
            let s = if g.elem[x] == "S" { x } else { y };
            cut[k] = true;
            let parts = m.components_at(k, cut);
            let peptide = |p: &[usize], m: &mut Matcher| m.find(p, cut).is_some_and(|mt| lib.monomers[ix.variants[mt.variant].monomer].polymer == PolymerType::Peptide);
            let ok = parts.iter().any(|p| (!keep_sulfur || p.binary_search(&s).is_ok()) && peptide(p, m));
            if ok {
                thio[k] = true;
                kept = true;
            } else {
                cut[k] = false
            }
        }
        if kept {
            break;
        }
    }
    kept
}

/// Tries to make `piece` (which matches no monomer) into monomers: a cut
/// at a secondary amide inside it, a merge with a neighbour across a cut,
/// or (relaxed reading) thioether cuts. True when a change was kept.
#[allow(clippy::too_many_arguments)] // the recogniser's state
fn mend(g: &Graph, bonds: &[(usize, usize, u8)], secondary: &[usize], piece: &[usize], cut: &mut [bool], thio: &mut [bool], m: &mut Matcher, lib: &Library, ix: &Index, relaxed: bool) -> bool {
    let inside = |k: usize| piece.binary_search(&bonds[k].0).is_ok() && piece.binary_search(&bonds[k].1).is_ok();
    // Split at a primary amide (a C-terminal amide, an N-acyl group).
    let inner: Vec<usize> = secondary.iter().copied().filter(|&k| !cut[k] && inside(k)).collect();
    for k in inner {
        cut[k] = true;
        let ok = m.components_at(k, cut).iter().all(|p| m.find(p, cut).is_some());
        if ok {
            return true;
        }
        cut[k] = false
    }
    // Merge with a neighbour across a cut.
    let at_piece: Vec<usize> = touching(piece, m.incident())
        .into_iter()
        .filter(|&k| cut[k] && !thio[k] && (piece.binary_search(&bonds[k].0).is_ok() != piece.binary_search(&bonds[k].1).is_ok() || inside(k)))
        .collect();
    for &k in &at_piece {
        cut[k] = false;
        let p = m.component(bonds[k].0, cut);
        if m.find(&p, cut).is_some() {
            return true;
        }
        cut[k] = true
    }
    relaxed && thioether_cuts(g, bonds, piece, cut, thio, m, lib, ix)
}

/// R18-1: whether cut bond `k` joins two residues' backbones: an amide
/// C(=O)–N whose nitrogen is an α-nitrogen (N–Cα–C=O in its piece) and
/// whose carbonyl carbon is a backbone carbonyl (O=C–Cα–N in its piece). A
/// carbamate (Boc, Fmoc, Cbz, Alloc on a Lys), an ester, an acyl group on a
/// side chain or a thioether is none.
fn backbone_cut(g: &Graph, bonds: &[(usize, usize, u8)], inc: &[Vec<usize>], cut: &[bool], k: usize) -> bool {
    let double_o = |c: usize| double_o(g, bonds, inc, c);
    // Neighbours of `a` across bonds that are not cut.
    let joined = |a: usize| -> Vec<usize> { inc[a].iter().filter(|&&j| !cut[j]).map(|&j| bonds[j].0 + bonds[j].1 - a).collect() };
    let (x, y, kind) = bonds[k];
    if crate::model::bond_order(kind) != 1. {
        return false;
    }
    let (c, n) = match (g.elem[x].as_str(), g.elem[y].as_str()) {
        ("C", "N") => (x, y),
        ("N", "C") => (y, x),
        _ => return false,
    };
    if !double_o(c) {
        return false;
    }
    let alpha_n = joined(n).into_iter().any(|ca| g.elem[ca] == "C" && joined(ca).into_iter().any(|z| z != n && g.elem[z] == "C" && double_o(z)));
    let backbone_c = joined(c).into_iter().any(|ca| g.elem[ca] == "C" && joined(ca).into_iter().any(|z| z != c && g.elem[z] == "N"));
    alpha_n && backbone_c
}

/// R18-1: joins piece `bad` of `parts` (no monomer, no inline residue by
/// itself) with the pieces it is cut from by bonds that are no backbone
/// amide (`backbone_cut`), one at a time and then all together, and keeps
/// the first join whose piece reads as one inline-SMILES residue
/// (`inline_residue`) next to the pieces as they are. Returns that piece;
/// `cut` and `thio` are unchanged when there is none. Two residues joined
/// through their side chains (an isopeptide) never qualify: the joined
/// piece would have two α-nitrogens' cuts.
#[allow(clippy::too_many_arguments)] // the recogniser's state
fn side_chain_merge(g: &Graph, bonds: &[(usize, usize, u8)], cut: &mut [bool], thio: &mut [bool], bad: usize, parts: &[Vec<usize>], matches: &[Option<Match>], inline: &[Vec<usize>], m: &mut Matcher, lib: &Library, ix: &Index) -> Option<Vec<usize>> {
    let piece = &parts[bad];
    let inc = m.incident();
    let inside = |a: usize| piece.binary_search(&a).is_ok();
    let leaving: Vec<usize> = touching(piece, inc).into_iter().filter(|&k| cut[k] && inside(bonds[k].0) != inside(bonds[k].1) && !backbone_cut(g, bonds, inc, cut, k)).collect();
    if leaving.is_empty() {
        return None;
    }
    let part_of = |a: usize| parts.iter().position(|p| p.binary_search(&a).is_ok());
    let mut tries: Vec<Vec<usize>> = leaving.iter().map(|&k| vec![k]).collect();
    if leaving.len() > 1 {
        tries.push(leaving.clone());
    }
    for joined in tries {
        // The pieces joined to `bad`.
        let mut with: Vec<usize> = joined.iter().filter_map(|&k| part_of(if inside(bonds[k].0) { bonds[k].1 } else { bonds[k].0 })).collect();
        with.push(bad);
        with.sort_unstable();
        with.dedup();
        let mut union: Vec<usize> = with.iter().flat_map(|&p| parts[p].iter().copied()).collect();
        union.sort_unstable();
        // Every cut between the joined pieces is undone (a group bonded
        // twice to its residue is one piece with it).
        let undo: Vec<usize> = touching(&union, inc).into_iter().filter(|&k| cut[k] && union.binary_search(&bonds[k].0).is_ok() && union.binary_search(&bonds[k].1).is_ok()).collect();
        if undo.iter().any(|&k| backbone_cut(g, bonds, inc, cut, k)) {
            continue;
        }
        let saved: Vec<(usize, bool)> = undo.iter().map(|&k| (k, thio[k])).collect();
        for &k in &undo {
            cut[k] = false;
            thio[k] = false;
        }
        let mut new_parts: Vec<Vec<usize>> = vec![];
        let mut new_matches: Vec<Option<Match>> = vec![];
        for (p, atoms) in parts.iter().enumerate() {
            if with.binary_search(&p).is_err() {
                new_parts.push(atoms.clone());
                new_matches.push(matches[p].clone());
            }
        }
        new_parts.push(union.clone());
        new_matches.push(None);
        // The joined piece itself must not be a library monomer (the merge
        // of `mend` had that chance) and must read inline.
        if inline_residue(g, bonds, inc, cut, &union, &new_parts, &new_matches, inline, lib, ix).is_some() && m.find(&union, cut).is_none() {
            return Some(union);
        }
        for (k, t) in saved {
            cut[k] = true;
            thio[k] = t;
        }
    }
    None
}

/// A piece that is no library monomer but sits in a peptide backbone, read
/// as an inline-SMILES peptide monomer (verify-16: Paste Special ▸ HELM of
/// `PEPTIDE1{A.[CCC(CC)(N[*:1])C([*:2])=O].G}`, fixture 42's 41h row, draws
/// that residue as atoms, and Copy As HELM of the paste said "Not a
/// biopolymer"). Every cut bond leaving the piece must be a backbone amide
/// to a matched peptide monomer: at most one from the piece's nitrogen to a
/// neighbour's carbonyl carbon (the piece's R1) and at most one from the
/// piece's carbonyl carbon to a neighbour's nitrogen (R2), and at least one
/// neighbour must be a residue, not a cap. Returns, per cut bond index, the
/// R number of the piece's end.
#[allow(clippy::too_many_arguments)] // the recogniser's state
fn inline_residue(g: &Graph, bonds: &[(usize, usize, u8)], inc: &[Vec<usize>], cut: &[bool], piece: &[usize], parts: &[Vec<usize>], matches: &[Option<Match>], inline: &[Vec<usize>], lib: &Library, ix: &Index) -> Option<Vec<(usize, u8)>> {
    let double_o = |c: usize| double_o(g, bonds, inc, c);
    // The neighbour's monomer when it is a peptide backbone monomer, and
    // whether it is a residue (R1 and R2), not a cap. Verify-18: a
    // neighbour already read as an inline residue is a residue, and one not
    // read yet counts (as no residue) when the cut joins two amino acids'
    // backbones (`backbone_cut`), so two inline residues side by side
    // (Boc-Ala-Lys(Boc)-…, NMeAla-Lys(Fmoc)-…) read one after the other.
    let peptide_at = |a: usize, k: usize| {
        let p = parts.iter().position(|p| p.binary_search(&a).is_ok())?;
        let Some(mt) = matches[p].as_ref() else {
            if inline.contains(&parts[p]) {
                return Some(true);
            }
            return backbone_cut(g, bonds, inc, cut, k).then_some(false);
        };
        let mono = &lib.monomers[ix.variants[mt.variant].monomer];
        (mono.polymer == PolymerType::Peptide && mono.role == Role::Backbone).then_some(mono.has_r(1) && mono.has_r(2))
    };
    // R21-1: the neighbour is a matched terminal cap (`[ac]`, `[am]`: a
    // peptide monomer with only one of R1 and R2).
    let cap_at = |a: usize| {
        parts.iter().position(|p| p.binary_search(&a).is_ok()).and_then(|p| matches[p].as_ref()).is_some_and(|mt| {
            let mono = &lib.monomers[ix.variants[mt.variant].monomer];
            mono.polymer == PolymerType::Peptide && mono.has_r(1) != mono.has_r(2)
        })
    };
    let mut residue_next = false;
    let mut ends: Vec<(usize, u8)> = vec![];
    for k in touching(piece, inc) {
        let (x, y, _) = bonds[k];
        let (a, b) = (piece.binary_search(&x).is_ok(), piece.binary_search(&y).is_ok());
        if !cut[k] || a == b {
            continue;
        }
        let (inside, outside) = if a { (x, y) } else { (y, x) };
        let r = match (g.elem[inside].as_str(), g.elem[outside].as_str()) {
            ("N", "C") if double_o(outside) => 1,
            ("C", "N") if double_o(inside) => 2,
            _ => return None,
        };
        residue_next |= peptide_at(outside, k)?;
        if ends.iter().any(|e| e.1 == r) {
            return None;
        }
        ends.push((k, r));
    }
    // Next to at least one residue: a cap and an amine alone
    // (N-cyclohexylacetamide) stay a small molecule. A piece joined on both
    // sides by peptide bonds between amino acids' backbones
    // (`backbone_cut`) sits in a peptide whatever its neighbours are
    // (verify-18: a chain of inline residues only, NMeLeu-Asp(OtBu)-Asp(OtBu)).
    // R21-1: so does a piece between a terminal cap and a backbone peptide
    // bond (Ac-NMeAla-Hcha-NH2, a chain of inline residues with both caps).
    let capped = |k: usize| {
        let (x, y, _) = bonds[k];
        cap_at(if piece.binary_search(&x).is_ok() { y } else { x })
    };
    // Review-22: an amine end bonded straight to the carbonyl end is a
    // carbamoyl group, no amino acid (hydantoin was read as a cyclic
    // PEPTIDE1{G.[[*:1]NC([*:2])=O]}).
    let end_atom = |k: usize| if piece.binary_search(&bonds[k].0).is_ok() { bonds[k].0 } else { bonds[k].1 };
    if let [(k1, _), (k2, _)] = ends[..] {
        if g.adj[end_atom(k1)].contains(&end_atom(k2)) {
            return None;
        }
    }
    let in_backbone = ends.len() == 2 && ends.iter().any(|&(k, _)| backbone_cut(g, bonds, inc, cut, k)) && ends.iter().all(|&(k, _)| backbone_cut(g, bonds, inc, cut, k) || capped(k));
    // R23-1: one α-amino acid between two terminal caps (`[ac].[NMeGln].[am]`:
    // its nitrogen and its carbonyl carbon on one α-carbon), as Paste
    // Special ▸ HELM draws such a chain (an `Ac` and an `NH2` beside the
    // residue's atoms). Before, it was read as a small molecule.
    let between_caps = ends.len() == 2
        && ends.iter().all(|&(k, _)| capped(k))
        && match ends[..] {
            [(k1, r1), (k2, _)] => {
                let (n, c) = if r1 == 1 { (end_atom(k1), end_atom(k2)) } else { (end_atom(k2), end_atom(k1)) };
                g.adj[n].iter().any(|&ca| ca != c && g.elem[ca] == "C" && piece.binary_search(&ca).is_ok() && g.adj[ca].contains(&c))
            }
            _ => false,
        };
    if !(residue_next || in_backbone || between_caps || ends.len() == 1 && free_amine_start(g, bonds, inc, cut, piece, ends[0], parts, matches, inline, lib, ix)) || ends.is_empty() {
        return None;
    }
    // A piece at a chain end must itself be an amino acid there (its end
    // atom N–Cα–C=O, or C(=O)–Cα–N): an N-methyl amide or an acyl cap stays
    // what it is.
    if ends.len() == 1 {
        let (k, r) = ends[0];
        let (x, y, _) = bonds[k];
        let end = if piece.binary_search(&x).is_ok() { x } else { y };
        let inside = |a: usize| piece.binary_search(&a).is_ok();
        let alpha = g.adj[end].iter().any(|&ca| {
            inside(ca)
                && g.elem[ca] == "C"
                && g.adj[ca].iter().any(|&z| {
                    z != end
                        && inside(z)
                        && match r {
                            1 => g.elem[z] == "C" && double_o(z),
                            _ => g.elem[z] == "N",
                        }
                })
        });
        if !alpha && !omega_end(g, bonds, inc, cut, piece, r) {
            return None;
        }
    }
    Some(ends)
}

/// R23-1: `piece` is joined to the rest by one cut only, its nitrogen's
/// amide bond to a matched N-terminal cap (a peptide monomer with R2 and no
/// R1, `[ac]`).
#[allow(clippy::too_many_arguments)] // the recogniser's state
fn n_capped_only(g: &Graph, bonds: &[(usize, usize, u8)], inc: &[Vec<usize>], cut: &[bool], piece: &[usize], parts: &[Vec<usize>], matches: &[Option<Match>], lib: &Library, ix: &Index) -> bool {
    let inside = |a: usize| piece.binary_search(&a).is_ok();
    let leaving: Vec<usize> = touching(piece, inc).into_iter().filter(|&k| cut[k] && inside(bonds[k].0) != inside(bonds[k].1)).collect();
    let [k] = leaving[..] else { return false };
    let (x, y, _) = bonds[k];
    let (n, c) = if inside(x) { (x, y) } else { (y, x) };
    if g.elem[n] != "N" || g.elem[c] != "C" || !double_o(g, bonds, inc, c) {
        return false;
    }
    parts.iter().position(|p| p.binary_search(&c).is_ok()).and_then(|p| matches[p].as_ref()).is_some_and(|mt| {
        let mono = &lib.monomers[ix.variants[mt.variant].monomer];
        mono.polymer == PolymerType::Peptide && mono.has_r(2) && !mono.has_r(1)
    })
}

/// R22-1 (X9b): `piece` starts a chain of inline residues only: its one
/// cut `end` is its backbone carbonyl's peptide bond to an amino acid's
/// α-nitrogen (`backbone_cut`), its α-nitrogen is a free amine (neutral,
/// with a hydrogen, single bonds to atoms of the piece only, on no
/// carbonyl), and the piece across the bond is no library monomer and reads
/// as an inline residue once this one does; when that piece ends the chain
/// (no other cut), its own backbone carbonyl must end free as well: an acid,
/// a carboxylate, an aldehyde (a pasted inline monomer's free R2) or a
/// primary amide (`[am]`, split off by `c_cap_split`).
/// `PEPTIDE1{[NMeAla].[NMeLeu]}` was read as a small molecule (neither half
/// has a residue beside it, and neither sits between two peptide bonds). A
/// dipeptide-shaped molecule whose amine is acylated, alkylated twice, on a
/// β-carbon or charged, whose other half reads as no amino acid, or which
/// ends in an ester or an N-alkyl amide (verify-16's
/// `CCC(CC)(N)C(=O)NCC(=O)OC`), stays a small molecule.
#[allow(clippy::too_many_arguments)] // the recogniser's state
fn free_amine_start(g: &Graph, bonds: &[(usize, usize, u8)], inc: &[Vec<usize>], cut: &[bool], piece: &[usize], end: (usize, u8), parts: &[Vec<usize>], matches: &[Option<Match>], inline: &[Vec<usize>], lib: &Library, ix: &Index) -> bool {
    let (k, r) = end;
    if r != 2 || !backbone_cut(g, bonds, inc, cut, k) {
        return false;
    }
    let inside = |a: usize| piece.binary_search(&a).is_ok();
    let (x, y, _) = bonds[k];
    let (c, outside) = if inside(x) { (x, y) } else { (y, x) };
    let Some(p) = parts.iter().position(|q| q.binary_search(&outside).is_ok()) else { return false };
    if matches[p].is_some() || inline.contains(&parts[p]) {
        return false;
    }
    let single = |a: usize, b: usize| inc[a].iter().any(|&j| !cut[j] && bonds[j].0 + bonds[j].1 - a == b && crate::model::bond_order(bonds[j].2) == 1.);
    let carbonyl = |z: usize| g.elem[z] == "C" && double_o(g, bonds, inc, z);
    let free_amine = |n: usize| g.elem[n] == "N" && g.q[n] == 0 && g.h[n] > 0 && g.adj[n].iter().all(|&z| inside(z) && single(n, z) && !carbonyl(z));
    // Review-22: the amine's other substituent is a small alkyl group (an
    // N-methyl or N-ethyl amino acid) or a ring through the α-carbon (a
    // proline-like residue). Ramipril, perindopril, quinapril and the other
    // ACE inhibitors (an N-(1-carboxyalkyl) amine, the second half a
    // bicyclic amino acid of no library monomer) were read as dipeptides.
    let alkyl = |n: usize, ca: usize| {
        g.adj[n].iter().filter(|&&z| z != ca).all(|&z| {
            // The atoms reached from `z` without passing the nitrogen.
            let mut seen = vec![n, z];
            let mut stack = vec![z];
            while let Some(x) = stack.pop() {
                for &y in &g.adj[x] {
                    if inside(y) && !seen.contains(&y) {
                        seen.push(y);
                        stack.push(y);
                    }
                }
            }
            if seen.contains(&ca) {
                // Back to the α-carbon: a ring, as in proline.
                return true;
            }
            let group = &seen[1..];
            group.len() <= 4 && group.iter().all(|&x| g.elem[x] == "C" && g.q[x] == 0 && g.adj[x].iter().all(|&y| y == n || single(x, y)))
        })
    };
    let alpha = g.adj[c].iter().any(|&ca| inside(ca) && g.elem[ca] == "C" && g.adj[ca].iter().any(|&n| n != c && inside(n) && free_amine(n) && alkyl(n, ca)));
    if !alpha {
        return false;
    }
    // The piece across, when it ends the chain, ends free.
    let other = &parts[p];
    let within = |a: usize| other.binary_search(&a).is_ok();
    let leaves = touching(other, inc).into_iter().filter(|&j| cut[j] && within(bonds[j].0) != within(bonds[j].1)).count();
    let free_end = |z: usize| {
        carbonyl(z)
            && (g.h[z] == 1
                || g.adj[z].iter().any(|&t| {
                    within(t) && single(z, t) && g.adj[t].len() == 1 && match g.elem[t].as_str() {
                        "O" => g.h[t] == 1 || g.q[t] == -1,
                        "N" => g.h[t] == 2 && g.q[t] == 0,
                        _ => false,
                    }
                }))
    };
    if leaves == 1 && !g.adj[outside].iter().any(|&ca| ca != c && within(ca) && g.elem[ca] == "C" && g.adj[ca].iter().any(|&z| z != outside && within(z) && free_end(z))) {
        return false;
    }
    let mut with = inline.to_vec();
    with.push(piece.to_vec());
    inline_residue(g, bonds, inc, cut, &parts[p], parts, matches, &with, lib, ix).is_some()
}

/// R21-1 (X9): an inline-residue piece whose backbone carbonyl ends in a
/// primary amide C(=O)–NH2 is the residue with a C-terminal cap monomer
/// after it (`[am]`, or a library peptide monomer with R1 and no R2 that
/// the NH2 matches), as `[ac]` before an inline residue is: the amide bond is
/// cut, the NH2 must match that cap and the rest must still read as an
/// inline residue, now with an R2 end. Returns the residue's piece (`cut`
/// keeps the new cut), or None with `cut` unchanged. Before, the NH2 was read
/// as part of the residue (`[…C(N)=O]`), so Paste Special ▸ HELM of
/// `G.L.[NMeLeu].[am]` drew every atom.
#[allow(clippy::too_many_arguments)] // the recogniser's state
fn c_cap_split(g: &Graph, bonds: &[(usize, usize, u8)], secondary: &[usize], piece: &[usize], cut: &mut [bool], inline: &[Vec<usize>], m: &mut Matcher, lib: &Library, ix: &Index) -> Option<Vec<usize>> {
    let inside = |a: usize| piece.binary_search(&a).is_ok();
    let inc = m.incident();
    // The piece's nitrogen end (R1), when it has one.
    let leaving = |a: usize| inc[a].iter().any(|&k| cut[k] && !inside(bonds[k].0 + bonds[k].1 - a));
    let n_end: Option<usize> = piece.iter().copied().find(|&a| g.elem[a] == "N" && leaving(a));
    // A carbonyl carbon of the piece already joined to the next residue: it
    // has its R2.
    if piece.iter().any(|&a| g.elem[a] == "C" && leaving(a) && g.adj[a].iter().any(|&z| !inside(z) && g.elem[z] == "N")) {
        return None;
    }
    let double_o = |c: usize| double_o(g, bonds, inc, c);
    for &k in secondary {
        let (x, y, _) = bonds[k];
        if cut[k] || !inside(x) || !inside(y) {
            continue;
        }
        let (c, n) = if g.elem[x] == "C" { (x, y) } else { (y, x) };
        // The backbone carbonyl: its α-carbon carries the residue's
        // nitrogen (the R1 end when there is one) and no other carbonyl.
        let alpha = g.adj[c].iter().copied().find(|&ca| {
            inside(ca)
                && g.elem[ca] == "C"
                && g.adj[ca].iter().any(|&z| z != c && inside(z) && g.elem[z] == "N" && n_end.is_none_or(|e| e == z))
                && !g.adj[ca].iter().any(|&z| z != c && inside(z) && g.elem[z] == "C" && double_o(z))
        });
        if g.elem[c] != "C" || g.elem[n] != "N" || g.adj[n].len() != 1 || !double_o(c) || alpha.is_none() {
            continue;
        }
        cut[k] = true;
        let parts = pieces(g.elem.len(), bonds, cut);
        let cap = parts.iter().find(|p| p.binary_search(&n).is_ok()).cloned();
        let rest = parts.iter().find(|p| p.binary_search(&c).is_ok()).cloned();
        if let (Some(cap), Some(rest)) = (cap, rest) {
            let cap_ok = m.find(&cap, cut).is_some_and(|mt| {
                let mono = &lib.monomers[ix.variants[mt.variant].monomer];
                mono.polymer == PolymerType::Peptide && mono.has_r(1) && !mono.has_r(2)
            });
            if cap_ok && m.find(&rest, cut).is_none() {
                let matches: Vec<Option<Match>> = parts.iter().map(|p| m.find(p, cut)).collect();
                let ends = inline_residue(g, bonds, inc, cut, &rest, &parts, &matches, inline, lib, ix);
                if ends.is_some_and(|e| e.iter().any(|x| x.1 == 2 && x.0 == k)) {
                    return Some(rest);
                }
            }
        }
        cut[k] = false;
    }
    None
}

/// R20-S: a ring-free piece at a chain end that is an amino acid with its
/// amine and acid apart (a PEG-like spacer, `NCCOCCOCC(=O)`, 6-aminohexanoic
/// acid) is an inline residue there as in the middle of a chain (review-19:
/// "Not a biopolymer"). Joined by its carbonyl (`r` = 2), it must carry a
/// free amine (an N with a hydrogen, single bonds only, on no carbonyl);
/// joined by its nitrogen (`r` = 1), a free carboxylic acid, carboxylate
/// or aldehyde.
/// An acyl cap or an N-alkyl amide has neither and stays what it is.
fn omega_end(g: &Graph, bonds: &[(usize, usize, u8)], inc: &[Vec<usize>], cut: &[bool], piece: &[usize], r: u8) -> bool {
    let inside = |a: usize| piece.binary_search(&a).is_ok();
    let order = |a: usize, b: usize| {
        inc[a].iter().map(|&k| (k, bonds[k])).find(|&(k, (x, y, _))| !cut[k] && (x == a && y == b || x == b && y == a)).map_or(0., |(_, (_, _, k))| crate::model::bond_order(k))
    };
    let internal = touching(piece, inc).into_iter().filter(|&k| !cut[k] && inside(bonds[k].0) && inside(bonds[k].1)).count();
    if internal + 1 != piece.len() {
        return false;
    }
    let carbonyl = |c: usize| g.elem[c] == "C" && g.adj[c].iter().any(|&o| inside(o) && g.elem[o] == "O" && order(c, o) == 2.);
    piece.iter().any(|&a| match r {
        2 => g.elem[a] == "N" && g.q[a] == 0 && g.h[a] > 0 && g.adj[a].iter().all(|&z| inside(z) && order(a, z) == 1. && !carbonyl(z)),
        // An aldehyde is that acid with its R2 capped by H, as an inline
        // monomer's free point is (Paste Special ▸ HELM draws it so).
        _ => {
            carbonyl(a)
                && (g.h[a] == 1 || g.adj[a].iter().any(|&o| inside(o) && g.elem[o] == "O" && order(a, o) == 1. && g.adj[o].len() == 1 && (g.h[o] == 1 || g.q[o] == -1)))
        }
    })
}

/// The inline peptide monomer of an `inline_residue` piece: its SMILES with
/// `[*:1]` at the nitrogen's cut and `[*:2]` at the carbonyl's, and the R
/// numbers per piece atom.
fn inline_monomer(d: &Doc, heavy: &[usize], bonds: &[(usize, usize, u8)], cut: &[bool], atoms: &[usize], ends: &[(usize, u8)]) -> (Monomer, Vec<Vec<u8>>) {
    let mut open = vec![vec![]; atoms.len()];
    let mut doc = d.subset(&atoms.iter().map(|&a| heavy[a]).collect::<Vec<_>>());
    let mut sorted = ends.to_vec();
    sorted.sort_by_key(|e| e.1);
    for &(k, r) in &sorted {
        let (x, y, _) = bonds[k];
        debug_assert!(cut[k]);
        let Ok(at) = atoms.binary_search(&x).or_else(|_| atoms.binary_search(&y)) else { continue };
        open[at].push(r);
        let star = doc.add(doc.atoms[at].p, "*");
        doc.atoms[star].map = r as u16;
        doc.link(at, star, 1);
    }
    for a in &mut doc.atoms {
        a.fixed_h = None
    }
    let smiles = canonical_smiles(&doc).unwrap_or_default();
    let caps: Vec<(u8, &str)> = sorted.iter().map(|e| (e.1, "H")).collect();
    (Monomer::new(&smiles, "inline", PolymerType::Peptide, Role::Backbone, "X", &smiles, &caps), open)
}

/// The inline SMILES of atoms `atoms` of `d` with point `[*:r]` on each
/// listed (atom, r): the text [`inline_monomer`] writes for the same piece
/// (R17-1: `crate::monomer_write` writes it on the residue's node).
pub(crate) fn inline_smiles(d: &Doc, atoms: &[usize], ends: &[(usize, u8)]) -> Option<String> {
    let mut doc = d.subset(atoms);
    let mut sorted = ends.to_vec();
    sorted.sort_by_key(|e| e.1);
    for &(a, r) in &sorted {
        let at = atoms.iter().position(|&x| x == a)?;
        let star = doc.add(doc.atoms[at].p, "*");
        doc.atoms[star].map = r as u16;
        doc.link(at, star, 1);
    }
    for a in &mut doc.atoms {
        a.fixed_h = None
    }
    canonical_smiles(&doc).ok().filter(|s| !s.is_empty())
}

/// The SMILES of `d` written from [`canonical_variants`] with its stereo
/// marks, the same text whatever the drawing order. Verify-20: where
/// symmetric atoms are tied (the two ring CH2 beside a cyclohexyl CH), the
/// atom picked to break the tie decides which way round a ring is written
/// and so flips both marks of a trans-4-hydroxycyclohexyl; the same residue
/// copied before and after a resave gave `[C@@H]…[C@@H]` and `[C@H]…[C@H]`.
/// Every pick is tried (up to 16 orders) and the smallest text is kept.
pub(crate) fn canonical_smiles(d: &Doc) -> Result<String> {
    // R24-0: the same residue is written again by every reading of a
    // drawing (Contract Residues reads a protected chain several times, and
    // its residues repeat), so the text of a drawing of plain atoms is kept
    // by its exact contents: a hash of its whole `Debug` text (positions to
    // the bit, -0.0 apart from 0.0, every field), streamed into the hasher
    // (a large text allocated per reading was slow when the heap is busy),
    // and the drawing itself, which must be equal (`==`) too.
    if crate::stereo::reference() || !d.atoms.iter().all(|a| a.e == "*" || crate::model::element(&a.e).is_some()) {
        return canonical_smiles_of(d);
    }
    let key = {
        use std::fmt::Write as _;
        struct Text(std::collections::hash_map::DefaultHasher);
        impl std::fmt::Write for Text {
            fn write_str(&mut self, s: &str) -> std::fmt::Result {
                self.0.write(s.as_bytes());
                Ok(())
            }
        }
        let mut t = Text(Default::default());
        let _ = write!(t, "{d:?}");
        t.0.finish()
    };
    let seen = SEEN.with(|s| s.borrow().get(&key).and_then(|v| v.iter().find(|x| x.0 == *d).map(|x| x.1.clone())));
    if let Some(r) = seen {
        return r;
    }
    let r = canonical_smiles_of(d);
    SEEN.with(|s| {
        let mut s = s.borrow_mut();
        if s.len() >= 1024 {
            s.clear()
        }
        // Review-24: a drawing that is not `==` to itself (a NaN
        // coordinate) is never found, so each reading added another copy
        // under its key, past the 1024 keys: the list of a key is bounded.
        let v = s.entry(key).or_default();
        if v.len() >= 4 {
            v.clear()
        }
        v.push((d.clone(), r.clone()))
    });
    r
}

/// The number of drawings [`canonical_smiles`] remembers on this thread
/// (tests).
#[cfg(test)]
pub(crate) fn smiles_remembered() -> usize {
    SEEN.with(|s| s.borrow().values().map(Vec::len).sum())
}

/// Drawings and their [`canonical_smiles`] by the hash of their `Debug`
/// text.
type Written = HashMap<u64, Vec<(Doc, Result<String>)>>;

thread_local! {
    /// [`canonical_smiles`] by the exact contents of the drawing (R24-0).
    static SEEN: std::cell::RefCell<Written> = Default::default();
}

/// Forgets the texts [`canonical_smiles`] remembered (tests).
#[cfg(test)]
pub(crate) fn forget_smiles() {
    SEEN.with(|s| s.borrow_mut().clear())
}

/// [`canonical_smiles`] without the memo.
fn canonical_smiles_of(d: &Doc) -> Result<String> {
    let mut best: Option<String> = None;
    let mut err = None;
    // Only marks can differ between the orders: a drawing with no wedge and
    // no double bond that could be E/Z needs one.
    let degree = |i: usize| d.bonds.iter().filter(|b| b.0 == i || b.1 == i).count();
    let marks = d.bonds.iter().any(|b| matches!(b.2, 4 | 5 | 15 | 16) || (b.2 == 2 && degree(b.0) > 1 && degree(b.1) > 1));
    for c in canonical_variants(d, if marks { 16 } else { 1 }) {
        match crate::monomer_manager::stereo_smiles(&c) {
            Ok(s) => {
                if best.as_ref().is_none_or(|b| s < *b) {
                    best = Some(s)
                }
            }
            Err(e) => err = Some(e),
        }
    }
    best.ok_or_else(|| err.unwrap_or_default())
}

/// `d` with its atoms ordered by refined atom invariants (element, charge,
/// isotope, map number, neighbours) and its bonds by their atoms, so the
/// SMILES written of it does not depend on drawing order (was
/// `in_canonical_order`), for each way of breaking ties between symmetric
/// atoms, at most `budget`.
fn canonical_variants(d: &Doc, budget: usize) -> Vec<Doc> {
    let n = d.atoms.len();
    let mut adj: Vec<Vec<(usize, u8)>> = vec![vec![]; n];
    for &crate::model::Bond(a, b, k) in &d.bonds {
        // Wedges count as single bonds: where a centre is wedged is drawing.
        let k = if matches!(k, 4 | 5 | 15 | 16) { 1 } else { k };
        adj[a].push((b, k));
        adj[b].push((a, k));
    }
    let classes = |r: &[u64]| r.iter().collect::<std::collections::HashSet<_>>().len();
    let refine = |mut rank: Vec<u64>| {
        loop {
            let next: Vec<u64> = (0..n)
                .map(|i| {
                    let mut v: Vec<(u64, u8)> = adj[i].iter().map(|&(j, k)| (rank[j], k)).collect();
                    v.sort_unstable();
                    hash((rank[i], v))
                })
                .collect();
            let done = classes(&next) == classes(&rank);
            rank = next;
            if done {
                return rank;
            }
        }
    };
    let start = refine(d.atoms.iter().enumerate().map(|(i, a)| hash((&a.e, a.q, a.isotope, a.map, adj[i].len()))).collect());
    // Ties (symmetric atoms) are broken one at a time, smallest class
    // first, and refined again. Atoms of one orbit give the same SMILES
    // without stereo whichever is picked; with stereo marks the pick can
    // turn the text over, so each pick is explored (terminal atoms on one
    // neighbour are interchangeable and explored once).
    let mut finals: Vec<Vec<u64>> = vec![];
    let mut stack = vec![start];
    while let Some(rank) = stack.pop() {
        // Refined when taken, so picks never explored cost nothing.
        let rank = refine(rank);
        if classes(&rank) == n {
            finals.push(rank);
            if finals.len() >= budget {
                break;
            }
            continue;
        }
        let mut count: HashMap<u64, usize> = HashMap::new();
        for r in &rank {
            *count.entry(*r).or_default() += 1
        }
        let tied = *rank.iter().filter(|r| count[*r] > 1).min().unwrap();
        let members: Vec<usize> = (0..n).filter(|&i| rank[i] == tied).collect();
        let same_parent = members.iter().all(|&i| adj[i].len() == 1 && adj[i][0].0 == adj[members[0]][0].0);
        let picks = if same_parent { 1 } else { members.len().min(budget) };
        // Depth first, the first pick explored first.
        for &pick in members[..picks].iter().rev() {
            let mut r = rank.clone();
            r[pick] = hash((tied, 1u8));
            stack.push(r);
        }
    }
    let mut seen = std::collections::HashSet::new();
    let mut out = vec![];
    for rank in finals {
        let mut order: Vec<usize> = (0..n).collect();
        order.sort_by_key(|&i| (rank[i], i));
        if seen.insert(order.clone()) {
            out.push(ordered(d, &order));
        }
    }
    out
}

/// `d` with atoms in `order`, bonds sorted by their atoms.
fn ordered(d: &Doc, order: &[usize]) -> Doc {
    let c = d.subset(order);
    let mut idx: Vec<usize> = (0..c.bonds.len()).collect();
    idx.sort_by_key(|&k| {
        let crate::model::Bond(a, b, _) = c.bonds[k];
        (a.min(b), a.max(b))
    });
    let mut out = Doc { atoms: c.atoms.clone(), ..Default::default() };
    for k in idx {
        let mut b = c.bonds[k].clone();
        // A plain bond is written from its lower atom (the writer places
        // ring closures by direction); a wedge keeps its narrow end.
        if !matches!(b.2, 4 | 5 | 15 | 16) && b.0 > b.1 {
            std::mem::swap(&mut b.0, &mut b.1)
        }
        out.bonds.push(b);
        if c.meta(k) != Default::default() {
            *out.meta_mut(out.bonds.len() - 1) = c.meta(k)
        }
    }
    out
}

/// The inline CHEM monomer of a linker piece: its SMILES with `[*:n]` at
/// each cut-out bond (numbered in bond order), and the R numbers per piece
/// atom.
fn linker_monomer(d: &Doc, heavy: &[usize], bonds: &[(usize, usize, u8)], cut: &[bool], atoms: &[usize]) -> (Monomer, Vec<Vec<u8>>) {
    let mut open = vec![vec![]; atoms.len()];
    let mut doc = d.subset(&atoms.iter().map(|&a| heavy[a]).collect::<Vec<_>>());
    let mut r = 0u8;
    for (k, &(x, y, _)) in bonds.iter().enumerate() {
        if !cut[k] {
            continue;
        }
        let at = match (atoms.binary_search(&x), atoms.binary_search(&y)) {
            (Ok(a), Err(_)) | (Err(_), Ok(a)) => a,
            _ => continue,
        };
        r += 1;
        open[at].push(r);
        let star = doc.add(doc.atoms[at].p, "*");
        doc.atoms[star].map = r as u16;
        doc.link(at, star, 1);
    }
    // Hydrogens drawn on the piece stay implicit in the SMILES.
    for a in &mut doc.atoms {
        a.fixed_h = None
    }
    let smiles = doc.smiles().unwrap_or_default();
    let caps: Vec<(u8, &str)> = (1..=r).map(|n| (n, "H")).collect();
    (Monomer::new(&smiles, "inline", PolymerType::Chem, Role::Backbone, "", &smiles, &caps), open)
}

fn chain_type(m: &Monomer) -> bool {
    matches!(m.polymer, PolymerType::Peptide | PolymerType::Rna) && m.role != Role::Branch
}

/// Builds the HELM text model from recognised monomers and their links.
fn assemble_helm(res: &[Res], links: &[(usize, u8, usize, u8)], chem_ok: bool) -> Result<Helm> {
    let n = res.len();
    let mut next = vec![None; n];
    let mut prev = vec![None; n];
    let mut branch = vec![None; n];
    let mut parent = vec![None; n];
    let mut extra = vec![];
    for (li, &(a, ra, b, rb)) in links.iter().enumerate() {
        let (a, ra, b, rb) = if (ra, rb) == (1, 2) || (ra, rb) == (1, 3) { (b, rb, a, ra) } else { (a, ra, b, rb) };
        let (ma, mb) = (res[a].monomer, res[b].monomer);
        if (ra, rb) == (2, 1) && chain_type(ma) && chain_type(mb) && ma.polymer == mb.polymer && next[a].is_none() && prev[b].is_none() {
            next[a] = Some((b, li));
            prev[b] = Some(a);
        } else if (ra, rb) == (3, 1)
            && ma.polymer == PolymerType::Rna
            && chain_type(ma)
            && mb.role == Role::Branch
            && branch[a].is_none()
            && parent[b].is_none()
        {
            branch[a] = Some(b);
            parent[b] = Some(a);
        } else {
            extra.push(li)
        }
    }
    // Chains: from each start, or around a ring from its first-drawn monomer.
    let mut chains: Vec<Vec<usize>> = vec![];
    let mut done = vec![false; n];
    let mut order: Vec<usize> = (0..n).collect();
    order.sort_by_key(|&i| res[i].first);
    let walk = |s: usize, done: &mut Vec<bool>, extra: &mut Vec<usize>| {
        let mut c = vec![];
        let mut i = s;
        loop {
            done[i] = true;
            c.push(i);
            match next[i] {
                Some((j, _)) if !done[j] => i = j,
                Some((_, li)) => {
                    extra.push(li); // ring closure
                    break;
                }
                None => break,
            }
        }
        c
    };
    for &s in &order {
        if !done[s] && parent[s].is_none() && prev[s].is_none() {
            chains.push(walk(s, &mut done, &mut extra))
        }
    }
    for &s in &order {
        if !done[s] && parent[s].is_none() {
            // A strand ring starts at a sugar, so its closing phosphate is
            // written last, as HELM writes a cyclic strand (R18-2).
            let rna = |i: usize| res[i].monomer.polymer == PolymerType::Rna;
            let s = match next[s] {
                Some((j, _)) if rna(s) && !res[s].monomer.has_r(3) && rna(j) && res[j].monomer.has_r(3) && !done[j] => j,
                _ => s,
            };
            chains.push(walk(s, &mut done, &mut extra))
        }
    }
    chains.sort_by_key(|c| res[c[0]].first);
    if !chem_ok && !chains.iter().flatten().any(|&i| matches!(res[i].monomer.polymer, PolymerType::Peptide | PolymerType::Rna)) {
        return Err("Not a biopolymer".into());
    }
    // Polymers with positions.
    let mut counts: BTreeMap<PolymerType, usize> = BTreeMap::new();
    let mut polymers = vec![];
    let mut place: HashMap<usize, (usize, usize)> = HashMap::new();
    for c in &chains {
        let kind = res[c[0]].monomer.polymer;
        let num = counts.entry(kind).or_default();
        *num += 1;
        let id = format!("{}{}", kind.name(), num);
        let pidx = polymers.len();
        let mut units: Vec<Unit> = vec![];
        let mut pos = 0;
        let mut cur: Vec<Elem> = vec![];
        let mut cur_sugar = false;
        let elem = |m: &Monomer, branch: bool| Elem { id: m.symbol.clone(), bracket: m.symbol.chars().count() != 1, branch, note: None };
        for &i in c {
            let m = res[i].monomer;
            let sugar = m.has_r(3);
            if kind == PolymerType::Rna && sugar && cur_sugar && !cur.is_empty() {
                units.push(Unit::Plain(std::mem::take(&mut cur), None));
                cur_sugar = false;
            }
            pos += 1;
            place.insert(i, (pidx, pos));
            cur.push(elem(m, false));
            if let Some(b) = branch[i] {
                pos += 1;
                place.insert(b, (pidx, pos));
                cur.push(elem(res[b].monomer, true));
            }
            cur_sugar |= sugar;
            if kind != PolymerType::Rna || !sugar {
                units.push(Unit::Plain(std::mem::take(&mut cur), None));
                cur_sugar = false;
            }
        }
        if !cur.is_empty() {
            units.push(Unit::Plain(cur, None))
        }
        polymers.push(Polymer { kind, id, units, blob: String::new(), note: None });
    }
    // Connections, each written from its earlier end.
    // (polymer, position, R) of each end.
    type End = (usize, usize, u8);
    let mut ends: Vec<(End, End)> = vec![];
    for li in extra {
        let (a, ra, b, rb) = links[li];
        let (Some(&(pa, qa)), Some(&(pb, qb))) = (place.get(&a), place.get(&b)) else {
            return Err("Not a biopolymer".into());
        };
        let (x, y) = ((pa, qa, ra), (pb, qb, rb));
        ends.push(if (pa, qa) <= (pb, qb) { (x, y) } else { (y, x) });
    }
    ends.sort();
    ends.dedup();
    let connections = ends
        .into_iter()
        .map(|((pa, qa, ra), (pb, qb, rb))| Connection {
            from: polymers[pa].id.clone(),
            to: polymers[pb].id.clone(),
            from_pos: qa.to_string(),
            from_r: format!("R{ra}"),
            to_pos: qb.to_string(),
            to_r: format!("R{rb}"),
            note: None,
        })
        .collect();
    Ok(Helm { polymers, connections, groups: String::new(), annotation: String::new(), v2: true })
}

#[cfg(test)]
mod debug_tests {
    #[test]
    #[ignore]
    fn render_helm_pngs() {
        let out = std::env::var("OUT").unwrap();
        let lib = crate::monomers::Library::built_in();
        for (name, h) in [
            ("peptide", "PEPTIDE1{A.C.D.E.F.G.H.I.K.L.M.N}$$$$V2.0"),
            ("cyclic", "PEPTIDE1{A.C.D.E.F.G}$PEPTIDE1,PEPTIDE1,1:R1-6:R2$$$V2.0"),
            ("rna", "RNA1{R(A)P.R(C)P.R(G)P.R(U)}$$$$V2.0"),
            ("insulin", "PEPTIDE1{G.I.V.E.Q.C.C.T.S.I.C.S.L.Y.Q.L.E.N.Y.C.N}|PEPTIDE2{F.V.N.Q.H.L.C.G.S.H.L.V.E.A.L.Y.L.V.C.G.E.R.G.F.F.Y.T.P.K.T}$PEPTIDE1,PEPTIDE1,6:R3-11:R3|PEPTIDE1,PEPTIDE2,7:R3-7:R3|PEPTIDE1,PEPTIDE2,20:R3-19:R3$$$V2.0"),
        ] {
            let d = crate::helm_build::structure(h, &lib).unwrap();
            let Ok(png) = crate::imgexport::export(&d, crate::imgexport::ImageFormat::Png, true, crate::imgexport::ImageOptions { dpi: 40, transparent: false }) else { continue };
            std::fs::write(format!("{out}/{name}.png"), png).unwrap();
        }
    }
}
