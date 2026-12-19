//! Stereochemistry of monomers made in Bondpaper (R15-5).
//!
//! - [`configure_like`] gives a residue's nickname structure (drawn without
//!   stereo) the configuration of the library monomer it stands for, as
//!   wedges, so Merge Side Chains With Residue keeps an L-lysine L when it
//!   makes a document monomer (`merge_monomer`).
//! - [`double_bond_marks`] adds `/` and `\` to a monomer SMILES so the drawn
//!   E/Z geometry of its double bonds is written (`monomer_manager::
//!   stereo_smiles`, which writes the `@`/`@@` of wedged centres).
//! - [`same_structure`] compares two monomers by structure (InChI with each
//!   cap told apart), not by SMILES text, so the same monomer written by
//!   another program is not taken for a different one (`monomer_libs`).
use crate::model::{Bond, Doc};
use crate::monomers::Monomer;

fn neighbours(d: &Doc, i: usize) -> Vec<usize> {
    d.bonds.iter().filter(|b| (b.0 == i || b.1 == i) && b.2 != 17).map(|b| b.0 + b.1 - i).collect()
}

/// Maps every non-`*` atom of `pat` onto an atom of `target` with the same
/// element, keeping bonds (orders ignored: aromatic rings may be written in
/// either Kekulé form). `target` may have more atoms (explicit caps).
pub(crate) fn embed(pat: &Doc, target: &Doc) -> Option<Vec<Option<usize>>> {
    let n = pat.atoms.len();
    if n > 200 || target.atoms.len() > 400 {
        return None;
    }
    let real: Vec<usize> = (0..n).filter(|&i| pat.atoms[i].e != "*").collect();
    // Search order: breadth first from the first real atom, so each atom
    // after the first has a mapped neighbour.
    let mut order: Vec<usize> = vec![];
    for &s in &real {
        if order.contains(&s) {
            continue;
        }
        order.push(s);
        let mut k = order.len() - 1;
        while k < order.len() {
            for j in neighbours(pat, order[k]) {
                if pat.atoms[j].e != "*" && !order.contains(&j) {
                    order.push(j)
                }
            }
            k += 1
        }
    }
    struct Search<'a> {
        order: Vec<usize>,
        pat: &'a Doc,
        target: &'a Doc,
        pn: Vec<Vec<usize>>,
        tn: Vec<Vec<usize>>,
        map: Vec<Option<usize>>,
        used: Vec<bool>,
        steps: usize,
    }
    impl Search<'_> {
        fn go(&mut self, k: usize) -> bool {
            if k == self.order.len() {
                return true;
            }
            self.steps += 1;
            if self.steps > 200_000 {
                return false;
            }
            let i = self.order[k];
            for t in 0..self.target.atoms.len() {
                if self.used[t] || self.target.atoms[t].e != self.pat.atoms[i].e || self.tn[t].len() < self.pn[i].len() {
                    continue;
                }
                if self.pn[i].iter().any(|&j| self.map[j].is_some_and(|mj| !self.tn[t].contains(&mj))) {
                    continue;
                }
                self.map[i] = Some(t);
                self.used[t] = true;
                if self.go(k + 1) {
                    return true;
                }
                self.map[i] = None;
                self.used[t] = false;
            }
            false
        }
    }
    let mut s = Search {
        tn: (0..target.atoms.len()).map(|i| neighbours(target, i)).collect(),
        pn: (0..n).map(|i| neighbours(pat, i).into_iter().filter(|&j| pat.atoms[j].e != "*").collect()).collect(),
        map: vec![None; n],
        used: vec![false; target.atoms.len()],
        steps: 0,
        order,
        pat,
        target,
    };
    s.go(0).then_some(s.map)
}

/// Wedges on `nd` (a residue's nickname structure, `*` for its attachment
/// points) giving each stereocentre the configuration it has in `lib` (the
/// built structure of the library monomer the residue stands for). Bonds to
/// `*` atoms and to the atoms of `avoid` (a leaving atom) are not wedged.
/// Returns the number of centres set.
pub fn configure_like(nd: &mut Doc, lib: &Doc, avoid: &[usize]) -> usize {
    let Some(map) = embed(nd, lib) else { return 0 };
    let back = |t: usize| map.iter().position(|m| *m == Some(t));
    let mut done = 0;
    for (c_lib, label) in lib.stereo().centres {
        if label.is_none() {
            continue;
        }
        let Some(c) = back(c_lib) else { continue };
        let lib_nb = neighbours(lib, c_lib);
        let mut free_stars: Vec<usize> = neighbours(nd, c).into_iter().filter(|&j| nd.atoms[j].e == "*").collect();
        let mut order_lib: Vec<Option<usize>> = vec![];
        let mut order_nd: Vec<Option<usize>> = vec![];
        let mut ok = true;
        for j in lib_nb {
            match back(j) {
                Some(x) => order_nd.push(Some(x)),
                None if !free_stars.is_empty() => order_nd.push(Some(free_stars.remove(0))),
                None if lib.atoms[j].e == "H" => order_nd.push(None),
                None => ok = false,
            }
            order_lib.push(Some(j));
        }
        if !ok || order_lib.len() < 3 || order_lib.len() > 4 {
            continue;
        }
        if order_lib.len() == 3 {
            order_lib.push(None);
            order_nd.push(None);
        }
        if order_nd.iter().filter(|o| o.is_none()).count() > 1 || neighbours(nd, c).len() + order_nd.iter().filter(|o| o.is_none()).count() != 4 {
            continue;
        }
        let Some(want) = crate::inchi::handedness(lib, c_lib, &order_lib) else { continue };
        // Candidate bonds, best first: not to another centre or a ring atom
        // with more neighbours, to a terminal atom.
        let centre = |j: usize| lib.stereo().centres.iter().any(|x| back(x.0) == Some(j));
        let mut cands: Vec<(u8, usize)> = nd
            .bonds
            .iter()
            .enumerate()
            .filter(|(_, b)| (b.0 == c || b.1 == c) && b.2 == 1)
            .filter(|(_, b)| {
                let o = b.0 + b.1 - c;
                nd.atoms[o].e != "*" && !avoid.contains(&o)
            })
            .map(|(k, b)| {
                let o = b.0 + b.1 - c;
                (u8::from(centre(o)) * 2 + u8::from(neighbours(nd, o).len() > 1), k)
            })
            .collect();
        cands.sort();
        for (_, k) in cands {
            let o = nd.bonds[k].0 + nd.bonds[k].1 - c;
            let keep = nd.bonds[k].clone();
            nd.bonds[k] = Bond(c, o, 4);
            match crate::inchi::handedness(nd, c, &order_nd) {
                Some(r) => {
                    if r != want {
                        nd.bonds[k].2 = 5
                    }
                    done += 1;
                    break;
                }
                None => nd.bonds[k] = keep,
            }
        }
    }
    done
}

// ------------------------------------------------- E/Z in SMILES

/// Index of the `[` of the bracket atom tagged `:id]` in `s`.
fn bracket(s: &str, id: u16) -> Option<usize> {
    let end = s.find(&format!(":{id}]"))?;
    s[..end].rfind('[')
}

/// `s` with mark `m` on the bond written just before position `p` (a `[`).
fn mark(s: &str, p: usize, m: char) -> Option<String> {
    if p == 0 {
        return None;
    }
    let prev = s.as_bytes()[p - 1] as char;
    match prev {
        '/' | '\\' => (prev == m).then(|| s.to_string()),
        '-' => Some(format!("{}{m}{}", &s[..p - 1], &s[p..])),
        '=' | '#' | '$' | ':' | '.' => None,
        _ => Some(format!("{}{m}{}", &s[..p], &s[p..])),
    }
}

/// Whether SMILES `t` reads as `n` atoms with each tagged centre and each
/// tagged double bond in the configuration asked for.
fn holds(t: &str, n: usize, centres: &[(u16, char)], doubles: &[(u16, u16, char)]) -> bool {
    let Ok(p) = Doc::from_smiles(t) else { return false };
    if p.atoms.len() != n {
        return false;
    }
    let st = p.stereo();
    let at = |id: u16| p.atoms.iter().position(|a| a.map == id);
    centres.iter().all(|&(id, want)| at(id).is_some_and(|j| st.centres.iter().any(|&(i, c)| i == j && c == Some(want))))
        && doubles.iter().all(|&(x, y, want)| {
            let (Some(a), Some(b)) = (at(x), at(y)) else { return false };
            st.bonds.iter().any(|&(k, c)| c == want && p.bonds.get(k).is_some_and(|bd| (bd.0 == a && bd.1 == b) || (bd.0 == b && bd.1 == a)))
        })
}

/// Adds `/` `\` marks to `s`, the SMILES of `flat` whose atoms carry the
/// ids `id` as atom maps (0: not tagged), so each double bond of `doubles`
/// (bond index of `flat`, 'E' or 'Z') reads with that geometry; `centres`
/// (id, CIP label) must keep theirs. A double bond no mark arrangement
/// gives (one in a ring, one whose neighbours are all ring closures) is
/// left unmarked.
pub fn double_bond_marks(mut s: String, flat: &Doc, id: &[u16], centres: &[(u16, char)], doubles: &[(usize, char)]) -> String {
    let n = flat.atoms.len();
    // Only the centres the SMILES already gives are kept.
    let centres: Vec<(u16, char)> = centres.iter().copied().filter(|c| holds(&s, n, std::slice::from_ref(c), &[])).collect();
    let centres = &centres[..];
    let mut kept: Vec<(u16, u16, char)> = vec![];
    for &(k, want) in doubles.iter().take(64) {
        let Some(&Bond(a, b, _)) = flat.bonds.get(k) else { continue };
        if id[a] == 0 || id[b] == 0 {
            continue;
        }
        let side = |e: usize, other: usize| -> Vec<usize> {
            flat.bonds
                .iter()
                .filter(|x| (x.0 == e || x.1 == e) && x.0 + x.1 - e != other && matches!(x.2, 1 | 12 | 13))
                .map(|x| x.0 + x.1 - e)
                .filter(|&o| id[o] != 0)
                .collect()
        };
        let mut want_all = kept.clone();
        want_all.push((id[a], id[b], want));
        let mut found = None;
        'search: for x in side(a, b) {
            for y in side(b, a) {
                let (Some(pa), Some(px), Some(pb), Some(py)) = (bracket(&s, id[a]), bracket(&s, id[x]), bracket(&s, id[b]), bracket(&s, id[y])) else {
                    continue;
                };
                for p in [pa, px] {
                    for q in [pb, py] {
                        for m1 in ['/', '\\'] {
                            for m2 in ['/', '\\'] {
                                // The later position first, so the earlier stays valid.
                                let (first, second) = if p > q { ((p, m1), (q, m2)) } else { ((q, m2), (p, m1)) };
                                let Some(t) = mark(&s, first.0, first.1).and_then(|t| {
                                    // A replaced `-` keeps the length; an insert shifts nothing before it.
                                    mark(&t, second.0, second.1)
                                }) else {
                                    continue;
                                };
                                if holds(&t, n, centres, &want_all) {
                                    found = Some(t);
                                    break 'search;
                                }
                            }
                        }
                    }
                }
            }
        }
        if let Some(t) = found {
            s = t;
            kept = want_all;
        }
    }
    s
}

// ------------------------------------------------- comparing monomers

/// InChI of a monomer's built structure with each cap atom given a mass of
/// its own (so R1 and R2 on swapped atoms differ), or None.
fn key(m: &Monomer) -> Option<String> {
    let b = m.build().ok()?;
    let mut d = b.doc.clone();
    for &(r, cap, _) in &b.attach {
        d.atoms.get_mut(cap)?.isotope = 200 + u16::from(r);
    }
    crate::inchi::inchi(&d).ok()
}

/// True when `a` and `b` are the same monomer: same symbol, polymer type
/// and caps, and the same structure (stereo included) however the SMILES
/// is written.
pub fn same_structure(a: &Monomer, b: &Monomer) -> bool {
    if a.polymer != b.polymer || a.symbol != b.symbol || a.caps != b.caps {
        return false;
    }
    if a.smiles == b.smiles {
        return true;
    }
    match (key(a), key(b)) {
        (Some(x), Some(y)) => x == y,
        _ => false,
    }
}
