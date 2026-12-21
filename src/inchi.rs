//! Standard InChI and InChIKey, written in Rust (R4-1).
//!
//! The IUPAC reference library is C and this build has no C toolchain, so
//! the identifier is generated here from the published layer rules:
//!
//! - Main layer: Hill formula, connection table (`/c`) and hydrogens (`/h`),
//!   with mobile-hydrogen groups for heteroatom tautomerism (an H can move
//!   between two heteroatoms when the structure with the H moved still has
//!   a valid bond-order assignment: acids, amides, ureas, amidines, azoles,
//!   pyridones, purines).
//! - Charge layer: adjacent `+`/`-` pairs are neutralized, acid anions are
//!   protonated and onium cations deprotonated (`/p`), other charges go to
//!   `/q`.
//! - Stereo layer: double bonds (`/b`), tetrahedral centres (`/t`), the
//!   inversion flag `/m` and `/s1`, taken from wedges and 2D geometry.
//!
//! Canonical numbering: atoms are ordered by Hill element order and number
//! of connections, refined by the ranks of their neighbours; ties are broken
//! by the hydrogen counts (fewer first) and then by the numbering that gives
//! the smallest connection table. The InChIKey is the SHA-256 based 27
//! character hash. [`parse`] turns an InChI back into a structure (Paste
//! Special ▸ InChI).
//!
//! - Isotopic layer: `/i` for labelled atoms and `/hD` / `/hT` counts for
//!   isotopic hydrogen.
//! - Metal disconnection: bonds from metals to non-metals are broken, with
//!   the charges standard InChI assigns (see `disconnect_metals`).
//! - A doublet radical is the atom with one hydrogen fewer; standard InChI
//!   has no radical layer.
//!
//! Outside the validated scope, and reported by [`unvalidated`] in the
//! status bar: singlet and triplet radicals, enhanced stereo groups and the
//! other cases `inchi_checked` notes. Not produced: the non-standard
//! fixed-H (`/f`) and reconnected-metal (`/r`) layers and keto-enol
//! tautomerism, none of which belong to standard InChI.
use crate::model::*;
use std::collections::BTreeMap;

type Res<T> = Result<T, String>;

// ---------------------------------------------------------------- SHA-256

pub fn sha256(data: &[u8]) -> [u8; 32] {
    const K: [u32; 64] = [
        0x428a2f98, 0x71374491, 0xb5c0fbcf, 0xe9b5dba5, 0x3956c25b, 0x59f111f1, 0x923f82a4,
        0xab1c5ed5, 0xd807aa98, 0x12835b01, 0x243185be, 0x550c7dc3, 0x72be5d74, 0x80deb1fe,
        0x9bdc06a7, 0xc19bf174, 0xe49b69c1, 0xefbe4786, 0x0fc19dc6, 0x240ca1cc, 0x2de92c6f,
        0x4a7484aa, 0x5cb0a9dc, 0x76f988da, 0x983e5152, 0xa831c66d, 0xb00327c8, 0xbf597fc7,
        0xc6e00bf3, 0xd5a79147, 0x06ca6351, 0x14292967, 0x27b70a85, 0x2e1b2138, 0x4d2c6dfc,
        0x53380d13, 0x650a7354, 0x766a0abb, 0x81c2c92e, 0x92722c85, 0xa2bfe8a1, 0xa81a664b,
        0xc24b8b70, 0xc76c51a3, 0xd192e819, 0xd6990624, 0xf40e3585, 0x106aa070, 0x19a4c116,
        0x1e376c08, 0x2748774c, 0x34b0bcb5, 0x391c0cb3, 0x4ed8aa4a, 0x5b9cca4f, 0x682e6ff3,
        0x748f82ee, 0x78a5636f, 0x84c87814, 0x8cc70208, 0x90befffa, 0xa4506ceb, 0xbef9a3f7,
        0xc67178f2,
    ];
    let mut h: [u32; 8] = [
        0x6a09e667, 0xbb67ae85, 0x3c6ef372, 0xa54ff53a, 0x510e527f, 0x9b05688c, 0x1f83d9ab,
        0x5be0cd19,
    ];
    let mut msg = data.to_vec();
    let bits = (data.len() as u64).wrapping_mul(8);
    msg.push(0x80);
    while msg.len() % 64 != 56 {
        msg.push(0)
    }
    msg.extend_from_slice(&bits.to_be_bytes());
    for chunk in msg.chunks(64) {
        let mut w = [0u32; 64];
        for i in 0..16 {
            w[i] = u32::from_be_bytes([chunk[4 * i], chunk[4 * i + 1], chunk[4 * i + 2], chunk[4 * i + 3]]);
        }
        for i in 16..64 {
            let s0 = w[i - 15].rotate_right(7) ^ w[i - 15].rotate_right(18) ^ (w[i - 15] >> 3);
            let s1 = w[i - 2].rotate_right(17) ^ w[i - 2].rotate_right(19) ^ (w[i - 2] >> 10);
            w[i] = w[i - 16]
                .wrapping_add(s0)
                .wrapping_add(w[i - 7])
                .wrapping_add(s1);
        }
        let mut v = h;
        for i in 0..64 {
            let s1 = v[4].rotate_right(6) ^ v[4].rotate_right(11) ^ v[4].rotate_right(25);
            let ch = (v[4] & v[5]) ^ (!v[4] & v[6]);
            let t1 = v[7]
                .wrapping_add(s1)
                .wrapping_add(ch)
                .wrapping_add(K[i])
                .wrapping_add(w[i]);
            let s0 = v[0].rotate_right(2) ^ v[0].rotate_right(13) ^ v[0].rotate_right(22);
            let maj = (v[0] & v[1]) ^ (v[0] & v[2]) ^ (v[1] & v[2]);
            let t2 = s0.wrapping_add(maj);
            v = [
                t1.wrapping_add(t2),
                v[0],
                v[1],
                v[2],
                v[3].wrapping_add(t1),
                v[4],
                v[5],
                v[6],
            ];
        }
        for i in 0..8 {
            h[i] = h[i].wrapping_add(v[i])
        }
    }
    let mut out = [0u8; 32];
    for i in 0..8 {
        out[4 * i..4 * i + 4].copy_from_slice(&h[i].to_be_bytes())
    }
    out
}

// ---------------------------------------------------------------- InChIKey

/// Letter triplet `i` (0..16384) of the base-26 code: every triplet in
/// alphabetical order except those starting with E, and the first 516
/// starting with T.
fn triplet(i: u32) -> [u8; 3] {
    let mut k = i;
    // First letters A-D (4×676), then F-S (14×676), then T from TTW.
    let first = if k < 4 * 676 {
        b'A' + (k / 676) as u8
    } else if k < 18 * 676 {
        b'F' + ((k - 4 * 676) / 676) as u8
    } else if k < 18 * 676 + 160 {
        k += 516;
        b'T'
    } else {
        b'U' + ((k - 18 * 676 - 160) / 676) as u8
    };
    let rest = match first {
        b'A'..=b'D' => k % 676,
        b'T' => (k - 18 * 676) % 676,
        b'U'..=b'Z' => (k - 18 * 676 - 160) % 676,
        _ => (k - 4 * 676) % 676,
    };
    [first, b'A' + (rest / 26) as u8, b'A' + (rest % 26) as u8]
}
fn base26(hash: &[u8; 32], triplets: usize) -> String {
    let mut v = 0u128;
    for (i, b) in hash.iter().take(16).enumerate() {
        v |= (*b as u128) << (8 * i)
    }
    let mut out = String::new();
    for i in 0..triplets {
        let t = triplet(((v >> (14 * i)) & 0x3fff) as u32);
        out.push_str(std::str::from_utf8(&t).unwrap());
    }
    let d = ((v >> (14 * triplets)) & 0x1ff) as u32;
    out.push(char::from(b'A' + (d / 26) as u8));
    out.push(char::from(b'A' + (d % 26) as u8));
    out
}
/// The InChIKey of an InChI string.
pub fn inchikey(inchi: &str) -> Res<String> {
    let body = inchi
        .trim()
        .strip_prefix("InChI=1S/")
        .ok_or("Expected a standard InChI (InChI=1S/…)")?;
    let mut layers = body.split('/');
    let mut major = layers.next().unwrap_or("").to_string();
    let mut minor = String::new();
    let mut proton = 0i32;
    let mut in_major = true;
    for l in layers {
        let tag = l.chars().next().unwrap_or(' ');
        match tag {
            'c' | 'h' | 'q' if in_major => {
                major.push('/');
                major.push_str(l)
            }
            'p' => {
                proton = l[1..]
                    .split(';')
                    .filter_map(|x| x.parse::<i32>().ok())
                    .sum()
            }
            _ => {
                in_major = false;
                minor.push('/');
                minor.push_str(l)
            }
        }
    }
    if !minor.is_empty() && minor.len() < 256 {
        minor = minor.repeat(2)
    }
    let a = base26(&sha256(major.as_bytes()), 4);
    let b = base26(&sha256(minor.as_bytes()), 2);
    let p = match proton {
        0 => 'N',
        p if (-12..0).contains(&p) => (b'N' - (-p) as u8) as char,
        p if (1..=12).contains(&p) => (b'N' + p as u8) as char,
        _ => 'A',
    };
    Ok(format!("{a}-{b}SA-{p}"))
}

// ---------------------------------------------------------------- molecule graph

#[derive(Clone, Debug)]
struct Mol {
    el: Vec<String>,
    q: Vec<i32>,
    h: Vec<i32>,
    /// Neighbours with bond order.
    nb: Vec<Vec<(usize, u8)>>,
    /// Index of the atom in the drawing (`usize::MAX` for a hydrogen split
    /// off a metal).
    src: Vec<usize>,
    /// Mass number of the atom (0 = natural abundance).
    iso: Vec<u16>,
    /// Deuterium and tritium among the hydrogens `h`.
    hiso: Vec<[i32; 2]>,
}
impl Mol {
    fn bare(el: Vec<String>, q: Vec<i32>, h: Vec<i32>, nb: Vec<Vec<(usize, u8)>>, src: Vec<usize>) -> Mol {
        let n = el.len();
        Mol {
            el,
            q,
            h,
            nb,
            src,
            iso: vec![0; n],
            hiso: vec![[0; 2]; n],
        }
    }
    fn n(&self) -> usize {
        self.el.len()
    }
    fn pi(&self, i: usize) -> i32 {
        self.nb[i].iter().map(|e| e.1 as i32 - 1).sum()
    }
    fn bump(&mut self, a: usize, b: usize, d: i32) {
        for (x, y) in [(a, b), (b, a)] {
            if let Some(e) = self.nb[x].iter_mut().find(|e| e.0 == y) {
                e.1 = (e.1 as i32 + d).clamp(1, 3) as u8
            }
        }
    }
    fn order(&self, a: usize, b: usize) -> u8 {
        self.nb[a].iter().find(|e| e.0 == b).map_or(0, |e| e.1)
    }
}

fn hill_rank(e: &str) -> (u8, String) {
    (u8::from(e != "C"), e.to_string())
}

/// Elements that standard InChI disconnects from non-metals: everything
/// except the non-metals and the metalloids B, Si, Ge, As and Te.
pub(crate) fn is_metal(e: &str) -> bool {
    const NON_METALS: &[&str] = &[
        "H", "He", "B", "C", "N", "O", "F", "Ne", "Si", "P", "S", "Cl", "Ar", "Ge", "As", "Se", "Br", "Kr", "Te", "I",
        "Xe", "At", "Rn",
    ];
    element(e).is_some() && !special(e) && e != "*" && !NON_METALS.contains(&e)
}

/// The drawing with nicknames expanded and whole bond orders.
fn prepared(d: &Doc) -> Res<Doc> {
    let expanded;
    let d = if crate::labels::has_custom(d) {
        // A residue left over full is no molecule (R19-P).
        expanded = crate::labels::expanded(&*crate::residue_export::prepared(d)?);
        &expanded
    } else {
        d
    };
    Ok(crate::aromatic::whole_orders(d).into_owned())
}

/// Heavy-atom graphs of the connected components of a drawing whose labels
/// are expanded and whose aromatic bonds have whole orders ([`prepared`]),
/// after metal disconnection. `Mol::src` indexes that drawing. Returns the
/// components and the protons of free H⁺ ions.
fn components(d: &Doc, notes: &mut Vec<String>) -> Res<(Vec<Mol>, i32)> {
    if d.atoms.is_empty() {
        return Err("Nothing to convert".into());
    }
    if !d.arrows.is_empty() {
        return Err("InChI describes structures; select one side of the reaction".into());
    }
    if crate::query::has_query(d) {
        return Err("Query structures have no InChI".into());
    }
    let vals = d.valences();
    let n = d.atoms.len();
    let bonds: Vec<&Bond> = d.bonds.iter().filter(|b| b.2 != 17 && b.0 != b.1).collect();
    let mut deg = vec![0usize; n];
    for b in &bonds {
        deg[b.0] += 1;
        deg[b.1] += 1;
    }
    // Hydrogen atoms with one single bond to a non-metal fold into it.
    let mut fold = vec![usize::MAX; n];
    for (i, a) in d.atoms.iter().enumerate() {
        if special(&a.e) || a.e == "*" || element(&a.e).is_none() {
            return Err(format!("{} has no InChI", a.e));
        }
        if a.e == "H" && a.q == 0 && deg[i] == 1 {
            let b = bonds.iter().find(|b| b.0 == i || b.1 == i).unwrap();
            let j = b.0 + b.1 - i;
            if d.atoms[j].e != "H" && !is_metal(&d.atoms[j].e) && int_order(b.2) == 1 {
                fold[i] = j
            }
            // H2 (R8-5): the second atom of an unlabelled H-H molecule is
            // a hydrogen of the first, as standard InChI writes it ("/h1H").
            let plain = |k: usize| d.atoms[k].isotope == 0 && d.atoms[k].q == 0;
            if d.atoms[j].e == "H" && deg[j] == 1 && i > j && plain(i) && plain(j) && int_order(b.2) == 1 {
                fold[i] = j
            }
        }
    }
    let mut idx = vec![usize::MAX; n];
    let mut m = Mol::bare(vec![], vec![], vec![], vec![], vec![]);
    let mut protons = 0;
    for (i, a) in d.atoms.iter().enumerate() {
        if fold[i] != usize::MAX {
            continue;
        }
        if a.e == "H" && a.q == 1 && deg[i] == 0 && a.isotope == 0 {
            protons += 1;
            continue;
        }
        idx[i] = m.n();
        m.el.push(a.e.clone());
        m.q.push(a.q);
        m.h.push(if a.e == "H" { 0 } else { d.hydrogens(i, vals[i]).max(0) });
        m.nb.push(vec![]);
        m.src.push(i);
        m.iso.push(a.isotope);
        m.hiso.push([0; 2]);
        if !a.radical.absent() && a.radical != Radical::Doublet {
            notes.push("singlet or triplet radicals".into())
        }
    }
    for (i, &j) in fold.iter().enumerate() {
        if j == usize::MAX {
            continue;
        }
        let k = idx[j];
        m.h[k] += 1;
        match d.atoms[i].isotope {
            0 => {}
            2 => m.hiso[k][0] += 1,
            3 => m.hiso[k][1] += 1,
            _ => notes.push("protium labels".into()),
        }
    }
    for b in &bonds {
        let (x, y) = (idx[b.0], idx[b.1]);
        if x == usize::MAX || y == usize::MAX {
            continue;
        }
        if b.2 == 14 {
            notes.push("dative bonds".into())
        }
        let o = int_order(b.2).min(3);
        if x != y && !m.nb[x].iter().any(|e| e.0 == y) {
            m.nb[x].push((y, o));
            m.nb[y].push((x, o));
        }
    }
    if (0..m.n()).any(|a| m.el[a] == "H" && m.nb[a].iter().any(|e| m.el[e.0] == "H")) {
        return Err("H2 is not supported".into());
    }
    disconnect_metals(&mut m, notes);
    if m.n() == 0 {
        // A bare proton is "InChI=1S/p+1".
        if protons > 0 {
            return Ok((vec![], protons));
        }
        return Err("Nothing to convert".into());
    }
    // Split into connected components.
    let mut comp = vec![usize::MAX; m.n()];
    let mut out = vec![];
    for s in 0..m.n() {
        if comp[s] != usize::MAX {
            continue;
        }
        let mut list = vec![s];
        comp[s] = out.len();
        let mut k = 0;
        while k < list.len() {
            for &(y, _) in &m.nb[list[k]].clone() {
                if comp[y] == usize::MAX {
                    comp[y] = out.len();
                    list.push(y)
                }
            }
            k += 1
        }
        list.sort_unstable();
        let pos: BTreeMap<usize, usize> = list.iter().enumerate().map(|(k, &a)| (a, k)).collect();
        out.push(Mol {
            el: list.iter().map(|&a| m.el[a].clone()).collect(),
            q: list.iter().map(|&a| m.q[a]).collect(),
            h: list.iter().map(|&a| m.h[a]).collect(),
            nb: list
                .iter()
                .map(|&a| m.nb[a].iter().map(|&(y, o)| (pos[&y], o)).collect())
                .collect(),
            src: list.iter().map(|&a| m.src[a]).collect(),
            iso: list.iter().map(|&a| m.iso[a]).collect(),
            hiso: list.iter().map(|&a| m.hiso[a]).collect(),
        });
    }
    Ok((out, protons))
}

/// Standard InChI metal disconnection: bonds between a metal and a
/// non-metal (and between metals) are broken. A heteroatom or halogen that
/// had one single bond to the metal and is left with the lowest valence of
/// its anion becomes that anion, and the metal takes the positive charge;
/// carbon, hydrogen and the metalloids leave the bond uncharged. Hydrogens
/// on a metal become separate H atoms.
fn disconnect_metals(m: &mut Mol, notes: &mut Vec<String>) {
    let n = m.n();
    let metal: Vec<bool> = m.el.iter().map(|e| is_metal(e)).collect();
    if !metal.iter().any(|&x| x) {
        return;
    }
    for a in 0..n {
        if metal[a] {
            let before = m.nb[a].len();
            m.nb[a].retain(|e| !metal[e.0]);
            if m.nb[a].len() != before {
                notes.push("metal-metal bonds".into())
            }
        }
    }
    for x in 0..n {
        if metal[x] {
            continue;
        }
        let mb: Vec<(usize, u8)> = m.nb[x].iter().filter(|e| metal[e.0]).copied().collect();
        if mb.is_empty() {
            continue;
        }
        m.nb[x].retain(|e| !metal[e.0]);
        for &(y, o) in &mb {
            m.nb[y].retain(|e| e.0 != x);
            if o > 1 {
                notes.push("multiple bonds to metals".into())
            }
        }
        if mb.len() > 1 {
            notes.push("bridging ligands".into())
        }
        let low = match m.el[x].as_str() {
            "N" | "P" | "As" => 2,
            "O" | "S" | "Se" | "Te" => 1,
            "F" | "Cl" | "Br" | "I" => 0,
            _ => continue,
        };
        let left: i32 = m.nb[x].iter().map(|e| e.1 as i32).sum::<i32>() + m.h[x];
        if mb.len() == 1 && mb[0].1 == 1 && m.q[x] == 0 && left == low {
            m.q[x] -= 1;
            m.q[mb[0].0] += 1
        }
    }
    for (a, _) in metal.iter().enumerate().filter(|x| *x.1) {
        if m.h[a] > 0 {
            for _ in 0..m.h[a] {
                m.el.push("H".into());
                m.q.push(0);
                m.h.push(0);
                m.nb.push(vec![]);
                m.src.push(usize::MAX);
                m.iso.push(0);
                m.hiso.push([0; 2]);
            }
            m.h[a] = 0
        }
    }
}

fn hetero(e: &str) -> bool {
    matches!(e, "N" | "O" | "S" | "Se" | "Te")
}

/// Charge normalization: neutralize adjacent opposite charges and
/// zwitterions, protonate acid anions (O⁻ on a π atom other than nitrogen,
/// hydroxide, S⁻, halide) and deprotonate onium cations. Returns the
/// protons the drawn structure has beyond the normalized one (InChI `/p`).
fn normalize_charges(m: &mut Mol) -> i32 {
    for a in 0..m.n() {
        if m.q[a] <= 0 {
            continue;
        }
        let nbs: Vec<usize> = m.nb[a].iter().map(|e| e.0).collect();
        for b in nbs {
            if m.q[a] > 0 && m.q[b] < 0 {
                m.q[a] -= 1;
                m.q[b] += 1;
                m.bump(a, b, 1)
            }
        }
    }
    // Cations without hydrogen cancel anions of the same structure.
    for a in 0..m.n() {
        while m.q[a] > 0 && m.h[a] == 0 && !is_metal(&m.el[a]) {
            let Some(b) = (0..m.n()).find(|&b| m.q[b] < 0) else { break };
            m.q[a] -= 1;
            m.q[b] += 1;
        }
    }
    let mut p = 0;
    for a in 0..m.n() {
        let e = m.el[a].as_str();
        if m.q[a] == -1 {
            let acid = match e {
                "O" => match m.nb[a][..] {
                    [(z, 1)] => m.pi(z) > 0 && m.el[z] != "N",
                    [] => m.h[a] == 1,
                    _ => false,
                },
                "S" | "Se" | "Te" => m.nb[a].len() + m.h[a] as usize == 1,
                "F" | "Cl" | "Br" | "I" => m.nb[a].is_empty() && m.h[a] == 0,
                _ => false,
            };
            if acid {
                m.q[a] = 0;
                m.h[a] += 1;
                p -= 1
            }
        } else if m.q[a] == 1 && matches!(e, "N" | "P" | "O" | "S") && m.h[a] > 0 {
            m.q[a] = 0;
            m.h[a] -= 1;
            p += 1
        }
    }
    p
}

/// Whether the extra bond orders `need` can be placed on the bonds of `m`
/// (each atom gets exactly its need; a bond gets at most two extra).
fn assignable(m: &Mol, need: &mut [i32], budget: &mut u32) -> bool {
    let mut best: Option<(usize, usize)> = None;
    for i in 0..m.n() {
        if need[i] < 0 {
            return false;
        }
        if need[i] > 0 {
            let opts = m.nb[i].iter().filter(|e| need[e.0] > 0).count();
            if opts == 0 {
                return false;
            }
            if best.is_none_or(|b| opts < b.1) {
                best = Some((i, opts))
            }
        }
    }
    let Some((i, _)) = best else { return true };
    if *budget == 0 {
        return false;
    }
    *budget -= 1;
    for &(j, _) in &m.nb[i] {
        if need[j] > 0 {
            need[i] -= 1;
            need[j] -= 1;
            if assignable(m, need, budget) {
                need[i] += 1;
                need[j] += 1;
                return true;
            }
            need[i] += 1;
            need[j] += 1;
        }
    }
    false
}

fn in_ring(m: &Mol) -> Vec<bool> {
    // An atom is in a ring when one of its bonds is not a bridge.
    let n = m.n();
    let mut ring = vec![false; n];
    for a in 0..n {
        for &(b, _) in &m.nb[a] {
            if b < a || ring[a] && ring[b] {
                continue;
            }
            if ring_size(m, a, b, n).is_some() {
                ring[a] = true;
                ring[b] = true
            }
        }
    }
    ring
}

/// Size of the smallest ring through bond a–b (at most `limit` atoms).
fn ring_size(m: &Mol, a: usize, b: usize, limit: usize) -> Option<usize> {
    let n = m.n();
    let mut dist = vec![usize::MAX; n];
    dist[a] = 0;
    let mut queue = std::collections::VecDeque::from([a]);
    while let Some(x) = queue.pop_front() {
        if dist[x] + 1 >= limit {
            continue;
        }
        for &(y, _) in &m.nb[x] {
            if x == a && y == b || dist[y] != usize::MAX {
                continue;
            }
            dist[y] = dist[x] + 1;
            if y == b {
                return Some(dist[y] + 1);
            }
            queue.push_back(y)
        }
    }
    None
}

/// Simple cycles of five or six atoms.
fn small_rings(m: &Mol) -> Vec<Vec<usize>> {
    let mut out: Vec<Vec<usize>> = vec![];
    fn walk(m: &Mol, path: &mut Vec<usize>, out: &mut Vec<Vec<usize>>) {
        let s = path[0];
        let last = *path.last().unwrap();
        for &(y, _) in &m.nb[last] {
            if y == s && (path.len() == 5 || path.len() == 6) {
                // Each cycle once: the second atom below the last.
                if path[1] < last {
                    out.push(path.clone())
                }
            } else if y > s && !path.contains(&y) && path.len() < 6 {
                path.push(y);
                walk(m, path, out);
                path.pop();
            }
        }
    }
    for s in 0..m.n() {
        walk(m, &mut vec![s], &mut out)
    }
    out
}

/// Mobile-hydrogen groups: sets of heteroatom endpoints that can exchange
/// a hydrogen. A hydrogen moves X(H)–Z=Y over one centre Z (endpoints on
/// S, P or N centres must be terminal), and further along a five- or
/// six-membered ring whose other atoms are all unsaturated (pyrazoles,
/// triazoles, 4-pyridones, purines) when the ring system still has valid
/// bond orders after the move. Endpoints that can receive a hydrogen from
/// a group in one of its tautomers join it (amidines, biguanides).
fn tautomer_groups(m: &Mol) -> Vec<Vec<usize>> {
    let n = m.n();
    let need: Vec<i32> = (0..n).map(|i| m.pi(i)).collect();
    let terminal_ok = |x: usize| !matches!(m.el[x].as_str(), "O" | "S" | "Se" | "Te") || m.nb[x].len() == 1;
    let donor = |x: usize| {
        hetero(&m.el[x]) && m.q[x] == 0 && m.h[x] > 0 && need[x] == 0 && terminal_ok(x)
    };
    let acceptor = |y: usize| hetero(&m.el[y]) && m.q[y] == 0 && need[y] == 1 && terminal_ok(y);
    let ring = in_ring(m);
    let mut rings = small_rings(m);
    // The perimeter of two fused rings (purines, pteridines) carries the
    // hydrogen from one ring to the other.
    let small = rings.len();
    for i in 0..small {
        for j in i + 1..small {
            let shared: Vec<usize> = rings[i].iter().copied().filter(|a| rings[j].contains(a)).collect();
            if shared.len() == 2 && m.order(shared[0], shared[1]) > 0 {
                let mut p: Vec<usize> = rings[i].iter().chain(&rings[j]).copied().collect();
                p.sort_unstable();
                p.dedup();
                rings.push(p)
            }
        }
    }
    let mut parent: Vec<usize> = (0..n).collect();
    fn find(p: &mut [usize], x: usize) -> usize {
        let mut r = x;
        while p[r] != r {
            r = p[r]
        }
        p[x] = r;
        r
    }
    let direct = |x: usize, y: usize| {
        m.nb[x].iter().any(|&(z, o)| {
            o == 1
                && m.order(z, y) == 2
                && match m.el[z].as_str() {
                    "C" => true,
                    // Phosphoryl: the oxygen end must be terminal.
                    "P" => m.nb[y].len() == 1,
                    _ => m.nb[x].len() == 1 && m.nb[y].len() == 1,
                }
        })
    };
    // A ring through which the hydrogen can travel from x to y.
    let via_ring = |x: usize, y: usize| {
        rings.iter().any(|r| {
            let inside = |a: usize| r.contains(&a);
            let attached = |a: usize| inside(a) || m.nb[a].iter().filter(|e| inside(e.0)).count() == 1;
            if !attached(x) || !attached(y) {
                return false;
            }
            if !(inside(x) || inside(y)) {
                return false;
            }
            // Over a sulfur or phosphorus centre only the direct 1,3 shift
            // applies.
            let att = |a: usize| m.nb[a].iter().map(|e| e.0).find(|&z| inside(z) && m.el[z] != "C");
            if !inside(x) && att(x).is_some_and(|z| m.order(z, y) > 0)
                || !inside(y) && att(y).is_some_and(|z| m.order(z, x) > 0)
            {
                return false;
            }
            // Every other ring atom is unsaturated or another mobile site.
            r.iter().all(|&a| {
                a == x || a == y || need[a] > 0 || hetero(&m.el[a]) && m.h[a] > 0 && m.q[a] == 0
            })
        })
    };
    let ringed = |x: usize, y: usize| {
        if !via_ring(x, y) {
            return false;
        }
        let keep = |i: usize| ring[i] || i == x || i == y;
        let mut nd: Vec<i32> = (0..n)
            .map(|i| {
                if !keep(i) {
                    return 0;
                }
                need[i] - m.nb[i].iter().filter(|e| !keep(e.0)).map(|e| e.1 as i32 - 1).sum::<i32>()
            })
            .collect();
        nd[x] += 1;
        nd[y] -= 1;
        let sub = Mol::bare(
            m.el.clone(),
            m.q.clone(),
            m.h.clone(),
            (0..n)
                .map(|i| {
                    if keep(i) {
                        m.nb[i].iter().filter(|e| keep(e.0)).copied().collect()
                    } else {
                        vec![]
                    }
                })
                .collect(),
            m.src.clone(),
        );
        let mut budget = 20_000;
        assignable(&sub, &mut nd, &mut budget)
    };
    let mut member = vec![false; n];
    for x in (0..n).filter(|&x| donor(x)) {
        for y in (0..n).filter(|&y| y != x && acceptor(y)) {
            if direct(x, y) || ringed(x, y) {
                member[x] = true;
                member[y] = true;
                let (a, b) = (find(&mut parent, x), find(&mut parent, y));
                parent[a] = b;
            }
        }
    }
    // A group member can hold the group's hydrogen in some tautomer, so it
    // is a donor for the 1,3 shift as well.
    loop {
        let mut joins = vec![];
        for x in (0..n).filter(|&x| member[x] && hetero(&m.el[x]) && m.q[x] == 0) {
            for y in (0..n).filter(|&y| y != x && !member[y] && acceptor(y)) {
                if direct(x, y) {
                    joins.push((x, y))
                }
            }
        }
        if joins.is_empty() {
            break;
        }
        for (x, y) in joins {
            member[y] = true;
            let (a, b) = (find(&mut parent, x), find(&mut parent, y));
            parent[a] = b;
        }
    }
    let mut groups: BTreeMap<usize, Vec<usize>> = BTreeMap::new();
    for (i, &is) in member.iter().enumerate() {
        if is {
            let r = find(&mut parent, i);
            groups.entry(r).or_default().push(i)
        }
    }
    groups.into_values().collect()
}

// ---------------------------------------------------------------- canonical numbering

struct Canon {
    /// order[k] = atom with canonical number k+1.
    order: Vec<usize>,
    /// Other numberings with the same connection table and hydrogen layer.
    equivalent: Vec<Vec<usize>>,
    /// False when the search stopped before it saw every equivalent numbering.
    complete: bool,
    /// Terminal twins: for each atom, the smallest atom it can swap with
    /// (itself when none). Numberings that differ only by such swaps are
    /// not listed in `equivalent` (verify-19).
    twin: Vec<usize>,
}

/// Terminal twins: atoms with one neighbour, outside every mobile-H group,
/// bonded to the same atom by the same order and alike in element, charge,
/// hydrogens and isotopes (the methyls of a tBu or an isopropyl). Swapping
/// two of them is a symmetry that changes nothing but the order of their
/// common neighbour's ligands, so the canonical search tries one of each
/// set (verify-19: a protected peptide with four tBu groups, a Trt and a
/// Leu has some 250 000 symmetries, the search stopped after 4000 and the
/// methyls it had not swapped made the tBu and isopropyl carbons look like
/// undefined stereocentres, `/t46?,…,68?`).
fn terminal_twins(m: &Mol, groups: &[Vec<usize>]) -> Vec<usize> {
    let n = m.n();
    let mut twin: Vec<usize> = (0..n).collect();
    let key = |i: usize| (m.nb[i][0], &m.el[i], m.q[i], m.h[i], m.iso[i], m.hiso[i]);
    let leaf: Vec<bool> = (0..n).map(|i| m.nb[i].len() == 1 && !groups.iter().any(|g| g.contains(&i))).collect();
    for i in 0..n {
        if !leaf[i] {
            continue;
        }
        if let Some(j) = (0..i).find(|&j| leaf[j] && key(j) == key(i)) {
            twin[i] = twin[j]
        }
    }
    twin
}

/// Simultaneous refinement: new rank from (old rank, sorted neighbour ranks).
fn refine(nb: &[Vec<usize>], rank: &mut [u32]) {
    let n = rank.len();
    loop {
        let keys: Vec<(u32, Vec<u32>)> = (0..n)
            .map(|i| {
                let mut v: Vec<u32> = nb[i].iter().map(|&j| rank[j]).collect();
                v.sort_unstable();
                (rank[i], v)
            })
            .collect();
        let new = ranks_of(&keys);
        if new == rank {
            return;
        }
        rank.copy_from_slice(&new)
    }
}
/// Ranks (1-based, tied atoms share the highest position) of sortable keys.
fn ranks_of<K: Ord>(keys: &[K]) -> Vec<u32> {
    let n = keys.len();
    let mut idx: Vec<usize> = (0..n).collect();
    idx.sort_by(|&a, &b| keys[a].cmp(&keys[b]));
    let mut rank = vec![0u32; n];
    let mut k = 0;
    while k < n {
        let mut e = k;
        while e + 1 < n && keys[idx[e + 1]] == keys[idx[k]] {
            e += 1
        }
        for &i in &idx[k..=e] {
            rank[i] = e as u32 + 1
        }
        k = e + 1
    }
    rank
}

fn canonicalize(m: &Mol, groups: &[Vec<usize>]) -> Canon {
    let n = m.n();
    let nb: Vec<Vec<usize>> = (0..n).map(|i| m.nb[i].iter().map(|e| e.0).collect()).collect();
    let mut rank = ranks_of(
        &(0..n)
            .map(|i| (hill_rank(&m.el[i]), nb[i].len()))
            .collect::<Vec<_>>(),
    );
    refine(&nb, &mut rank);
    // Hydrogen stage: fixed H (fewer first), then mobile-group membership,
    // then charge. Mobile groups join as extra vertices.
    let endpoint_group = |i: usize| groups.iter().position(|g| g.contains(&i));
    // Hydrogens decide between numberings with the same connection table:
    // fewer first, an atom without hydrogen after any count.
    let fixed_h = |i: usize| match (endpoint_group(i), m.h[i]) {
        (Some(_), _) => 0,
        (None, 0) => i32::MAX,
        (None, h) => h,
    };
    let gn = groups.len();
    let mut nb2 = nb.clone();
    for (g, list) in groups.iter().enumerate() {
        nb2.push(list.clone());
        for &a in list {
            nb2[a].push(n + g)
        }
    }
    let group_h: Vec<i32> = groups.iter().map(|g| g.iter().map(|&a| m.h[a]).sum()).collect();
    let keys: Vec<(u32, i32, i32, i32)> = (0..n + gn)
        .map(|i| {
            if i < n {
                (rank[i], 0, m.q[i], 0)
            } else {
                (n as u32 + 1, 0, 0, group_h[i - n])
            }
        })
        .collect();
    let mut r2 = ranks_of(&keys);
    refine(&nb2, &mut r2);
    // Search over tie breaks; keep the numbering with the smallest key.
    type Key = (Vec<u32>, Vec<i32>, Vec<i32>, Vec<Vec<u32>>);
    let key_of = |order: &[usize]| -> Key {
        let mut num = vec![0u32; n];
        for (k, &a) in order.iter().enumerate() {
            num[a] = k as u32 + 1
        }
        let mut ct = vec![];
        for (k, &a) in order.iter().enumerate() {
            ct.push(k as u32 + 1);
            let mut lower: Vec<u32> = nb[a].iter().map(|&j| num[j]).filter(|&x| x < k as u32 + 1).collect();
            lower.sort_unstable();
            ct.extend(lower)
        }
        let hv = order.iter().map(|&a| fixed_h(a)).collect();
        let qv = order.iter().map(|&a| m.q[a]).collect();
        let mut gk: Vec<Vec<u32>> = groups
            .iter()
            .map(|g| {
                let mut v: Vec<u32> = g.iter().map(|&a| num[a]).collect();
                v.sort_unstable();
                v
            })
            .collect();
        gk.sort();
        (ct, hv, qv, gk)
    };
    let mut best: Option<(Key, Vec<Vec<usize>>)> = None;
    let mut budget = 4000u32;
    let twin = terminal_twins(m, groups);
    #[allow(clippy::too_many_arguments)]
    fn search(
        r: Vec<u32>,
        n: usize,
        nb2: &[Vec<usize>],
        key_of: &dyn Fn(&[usize]) -> Key,
        best: &mut Option<(Key, Vec<Vec<usize>>)>,
        budget: &mut u32,
        twin: &[usize],
    ) {
        if *budget == 0 {
            return;
        }
        // First tied cell among the real atoms (lowest rank).
        let mut cell: Option<u32> = None;
        for i in 0..n {
            let c = r[i];
            if (0..n).filter(|&j| r[j] == c).count() > 1 && cell.is_none_or(|x| c < x) {
                cell = Some(c)
            }
        }
        let Some(c) = cell else {
            *budget -= 1;
            let mut order: Vec<usize> = (0..n).collect();
            order.sort_by_key(|&i| r[i]);
            let k = key_of(&order);
            match best {
                Some((bk, list)) if *bk == k => list.push(order),
                Some((bk, _)) if *bk < k => {}
                _ => *best = Some((k, vec![order])),
            }
            return;
        };
        let members: Vec<usize> = (0..n).filter(|&j| r[j] == c).collect();
        let size = members.len() as u32;
        let mut tried: Vec<usize> = vec![];
        for &a in &members {
            // A twin of a member already tried gives the same numberings
            // with the two swapped.
            if tried.contains(&twin[a]) {
                continue;
            }
            tried.push(twin[a]);
            let mut r2 = r.clone();
            for &b in &members {
                if b != a {
                    r2[b] = c
                } else {
                    r2[b] = c - size + 1
                }
            }
            // Re-rank so that tied atoms share the highest position again.
            let keys: Vec<u32> = r2.clone();
            let mut r3 = ranks_of(&keys);
            refine(nb2, &mut r3);
            search(r3, n, nb2, key_of, best, budget, twin);
        }
    }
    search(r2, n, &nb2, &key_of, &mut best, &mut budget, &twin);
    let (_, mut list) = best.expect("at least one numbering");
    let order = list.remove(0);
    Canon {
        order,
        equivalent: list,
        complete: budget > 0,
        twin,
    }
}

/// Orbit of every atom under the symmetries found by [`canonicalize`],
/// terminal twins included.
fn orbits(n: usize, all: &[Vec<usize>], twin: &[usize]) -> Vec<usize> {
    let mut parent: Vec<usize> = (0..n).collect();
    fn find(p: &mut [usize], x: usize) -> usize {
        let mut r = x;
        while p[r] != r {
            r = p[r]
        }
        p[x] = r;
        r
    }
    for (i, &t) in twin.iter().enumerate() {
        let (a, b) = (find(&mut parent, i), find(&mut parent, t));
        if a != b {
            parent[a] = b
        }
    }
    for o in &all[1..] {
        // The atom numbered k by `o` plays the role of the atom numbered k
        // by the first numbering.
        for k in 0..n {
            let (a, b) = (find(&mut parent, all[0][k]), find(&mut parent, o[k]));
            if a != b {
                parent[a] = b
            }
        }
    }
    (0..n).map(|i| find(&mut parent, i)).collect()
}

// ---------------------------------------------------------------- layer strings

fn ranges(v: &[u32]) -> String {
    let mut out = vec![];
    let mut k = 0;
    while k < v.len() {
        let mut e = k;
        while e + 1 < v.len() && v[e + 1] == v[e] + 1 {
            e += 1
        }
        out.push(if e > k {
            format!("{}-{}", v[k], v[e])
        } else {
            v[k].to_string()
        });
        k = e + 1
    }
    out.join(",")
}

/// Element counts in Hill order (hydrogen excluded) and the hydrogen count.
type FormulaKey = (Vec<((u8, String), i32)>, i32);

fn formula_key(m: &Mol) -> FormulaKey {
    let mut counts: BTreeMap<(u8, String), i32> = BTreeMap::new();
    let mut h = 0;
    for i in 0..m.n() {
        if m.el[i] == "H" {
            h += 1
        } else {
            *counts.entry(hill_rank(&m.el[i])).or_default() += 1;
        }
        h += m.h[i]
    }
    (counts.into_iter().collect(), h)
}

fn formula(m: &Mol) -> String {
    let (heavy, h) = formula_key(m);
    let carbon = heavy.first().is_some_and(|x| x.0 .1 == "C");
    let mut items: Vec<(String, i32)> = heavy.into_iter().map(|((_, e), c)| (e, c)).collect();
    if h > 0 {
        if carbon {
            items.insert(1, ("H".into(), h))
        } else {
            items.push(("H".into(), h));
            items.sort_by(|a, b| a.0.cmp(&b.0))
        }
    }
    let mut out = String::new();
    for (e, c) in items {
        out += &e;
        if c > 1 {
            out += &c.to_string()
        }
    }
    out
}

/// Component order of standard InChI: element by element in Hill order
/// (an element present first, then the larger count), then more hydrogens.
fn cmp_formula(a: &FormulaKey, b: &FormulaKey) -> std::cmp::Ordering {
    use std::cmp::Ordering::*;
    for k in 0.. {
        match (a.0.get(k), b.0.get(k)) {
            (Some(x), Some(y)) => {
                let o = x.0.cmp(&y.0).then(y.1.cmp(&x.1));
                if o != Equal {
                    return o;
                }
            }
            (Some(_), None) => return Less,
            (None, Some(_)) => return Greater,
            (None, None) => break,
        }
    }
    b.1.cmp(&a.1)
}

/// Connection table string (without the `c` tag) in canonical numbers.
fn connections(m: &Mol, num: &[u32]) -> String {
    let n = m.n();
    if n < 2 {
        return String::new();
    }
    let by_num = {
        let mut v = vec![0; n];
        for i in 0..n {
            v[num[i] as usize - 1] = i
        }
        v
    };
    let start = (0..n)
        .map(|k| by_num[k])
        .min_by_key(|&i| (m.nb[i].len(), num[i]))
        .unwrap();
    let mut seen = vec![false; n];
    /// Returns the branch text and its atom count. Ring closures come
    /// first, then branches from the smallest; the largest continues the chain.
    fn visit(m: &Mol, num: &[u32], a: usize, parent: Option<usize>, seen: &mut [bool]) -> (String, usize) {
        seen[a] = true;
        let mut s = num[a].to_string();
        let mut nbs: Vec<usize> = m.nb[a].iter().map(|e| e.0).filter(|&j| Some(j) != parent).collect();
        nbs.sort_by_key(|&j| num[j]);
        // Sort key: (numbers printed, closure before branch, number).
        let mut items: Vec<(usize, u8, u32, String)> = nbs
            .iter()
            .filter(|&&j| seen[j])
            .map(|&j| (1, 0, num[j], num[j].to_string()))
            .collect();
        let mut size = 1 + items.len();
        for j in nbs {
            if !seen[j] {
                let (t, k) = visit(m, num, j, Some(a), seen);
                size += k;
                items.push((k, 1, num[j], t))
            }
        }
        items.sort();
        if let Some(last) = items.pop() {
            if items.is_empty() {
                s.push('-')
            } else {
                let inner: Vec<String> = items.into_iter().map(|x| x.3).collect();
                s += &format!("({})", inner.join(","))
            }
            s += &last.3
        }
        (s, size)
    }
    // Disconnected atoms (a lone metal) have no connections.
    let mut parts = vec![];
    let mut first = Some(start);
    while let Some(s) = first {
        parts.push(visit(m, num, s, None, &mut seen).0);
        first = (0..n).map(|k| by_num[k]).find(|&i| !seen[i] && !m.nb[i].is_empty());
    }
    parts.join(",")
}

/// The linear connection table used to order components: each atom's
/// canonical number followed by its lower-numbered neighbours.
fn linear_ct(m: &Mol, num: &[u32]) -> Vec<u32> {
    let mut order: Vec<usize> = (0..m.n()).collect();
    order.sort_by_key(|&a| num[a]);
    let mut ct = vec![];
    for &a in &order {
        ct.push(num[a]);
        let mut lower: Vec<u32> = m.nb[a].iter().map(|e| num[e.0]).filter(|&x| x < num[a]).collect();
        lower.sort_unstable();
        ct.extend(lower)
    }
    ct
}

/// Mobile groups in InChI order: fewer endpoints first, then by atom
/// numbers.
fn sorted_groups(m: &Mol, num: &[u32], groups: &[Vec<usize>]) -> Vec<(Vec<u32>, i32)> {
    let mut gs: Vec<(Vec<u32>, i32)> = groups
        .iter()
        .map(|g| {
            let mut v: Vec<u32> = g.iter().map(|&a| num[a]).collect();
            v.sort_unstable();
            (v, g.iter().map(|&a| m.h[a]).sum())
        })
        .collect();
    gs.sort_by(|a, b| a.0.len().cmp(&b.0.len()).then(a.0.cmp(&b.0)));
    gs
}

fn hydrogens(m: &Mol, num: &[u32], groups: &[Vec<usize>]) -> String {
    let in_group = |i: usize| groups.iter().any(|g| g.contains(&i));
    let mut by_count: BTreeMap<i32, Vec<u32>> = BTreeMap::new();
    for (i, &n) in num.iter().enumerate().take(m.n()) {
        if m.h[i] > 0 && !in_group(i) {
            by_count.entry(m.h[i]).or_default().push(n)
        }
    }
    let mut parts = vec![];
    for (c, mut v) in by_count {
        v.sort_unstable();
        parts.push(format!(
            "{}H{}",
            ranges(&v),
            if c > 1 { c.to_string() } else { String::new() }
        ))
    }
    let mut out = parts.join(",");
    let gs = sorted_groups(m, num, groups);
    if !gs.is_empty() && !out.is_empty() {
        out.push(',')
    }
    for (v, h) in gs {
        out += &format!(
            "(H{},{})",
            if h > 1 { h.to_string() } else { String::new() },
            v.iter().map(u32::to_string).collect::<Vec<_>>().join(",")
        )
    }
    out
}

// ---------------------------------------------------------------- isotopes

/// Mass number of the most common isotope as InChI counts it: the atomic
/// weight rounded to an integer.
fn nominal_mass(e: &str) -> i32 {
    element(e).map_or(0, |i| ELEMENTS[i].3.round() as i32)
}

/// Whether an isotopic hydrogen on atom `a` is exchangeable (InChI writes
/// those as a count in `/i/h` rather than on the atom): H on nitrogen
/// (except next to O, Si or B), on S, Se and Te, on halogens, and on
/// oxygen bound to an unsaturated atom, a chalcogen or nothing.
fn exchangeable(m: &Mol, a: usize) -> bool {
    match m.el[a].as_str() {
        "N" => !m.nb[a].iter().any(|e| matches!(m.el[e.0].as_str(), "O" | "Si" | "B")),
        "S" | "Se" | "Te" | "F" | "Cl" | "Br" | "I" => true,
        "O" => m.nb[a].iter().all(|&(z, _)| {
            matches!(m.el[z].as_str(), "O" | "S" | "Se" | "Te")
                || m.pi(z) > 0 && matches!(m.el[z].as_str(), "C" | "N" | "P" | "S")
        }),
        _ => false,
    }
}

/// Isotopic layer items of one numbering: (number, mass shift, T, D) for
/// atoms with a mass number or non-exchangeable isotopic hydrogens.
fn isotope_items(m: &Mol, num: &[u32]) -> Vec<(u32, Option<i32>, i32, i32)> {
    let mut v: Vec<(u32, Option<i32>, i32, i32)> = (0..m.n())
        .filter_map(|a| {
            let (d, t) = if exchangeable(m, a) { (0, 0) } else { (m.hiso[a][0], m.hiso[a][1]) };
            let shift = (m.iso[a] != 0).then(|| m.iso[a] as i32 - nominal_mass(&m.el[a]));
            (shift.is_some() || d > 0 || t > 0).then_some((num[a], shift, t, d))
        })
        .collect();
    v.sort_unstable();
    v
}

fn isotope_text(m: &Mol, items: &[(u32, Option<i32>, i32, i32)]) -> String {
    let count = |c: &str, k: i32| match k {
        0 => String::new(),
        1 => c.to_string(),
        k => format!("{c}{k}"),
    };
    let mut s = items
        .iter()
        .map(|&(n, shift, t, d)| {
            format!(
                "{n}{}{}{}",
                shift.map_or(String::new(), |x| format!("{x:+}")),
                count("T", t),
                count("D", d)
            )
        })
        .collect::<Vec<_>>()
        .join(",");
    let (mut xd, mut xt) = (0, 0);
    for a in 0..m.n() {
        if exchangeable(m, a) {
            xd += m.hiso[a][0];
            xt += m.hiso[a][1];
        }
    }
    if xd + xt > 0 {
        s += &format!("/h{}{}", count("T", xt), count("D", xd))
    }
    s
}

// ---------------------------------------------------------------- stereo

fn det(a: [f32; 3], b: [f32; 3], c: [f32; 3]) -> f32 {
    a[0] * (b[1] * c[2] - b[2] * c[1]) - a[1] * (b[0] * c[2] - b[2] * c[0])
        + a[2] * (b[0] * c[1] - b[1] * c[0])
}
/// Unit 3D direction from atom i to j (x right, y up, z toward the viewer).
fn direction(d: &Doc, i: usize, j: usize, lift: Option<usize>) -> [f32; 3] {
    let v = (d.atoms[j].p - d.atoms[i].p).normalized();
    let z = d
        .bonds
        .iter()
        .find(|b| b.0 == i && b.1 == j)
        .map_or(0f32, |b| match b.2 {
            4 | 15 | 16 => 1.,
            5 => -1.,
            _ => 0.,
        });
    let z = if lift == Some(j) { 1. } else { z };
    let n = (1. + z * z).sqrt();
    [v.x / n, -v.y / n, z / n]
}
/// 'R'-like (+) or 'S'-like (-) handedness of centre `i` with neighbours in
/// decreasing priority (`None` = implicit hydrogen, always last).
pub(crate) fn handedness(d: &Doc, i: usize, order: &[Option<usize>]) -> Option<bool> {
    lifted_handedness(d, i, order, None)
}
/// [`handedness`] with the bond to `lift` treated as a wedge.
fn lifted_handedness(d: &Doc, i: usize, order: &[Option<usize>], lift: Option<usize>) -> Option<bool> {
    let explicit: Vec<[f32; 3]> = order.iter().flatten().map(|&j| direction(d, i, j, lift)).collect();
    let sum = explicit
        .iter()
        .fold([0.; 3], |s, v| [s[0] + v[0], s[1] + v[1], s[2] + v[2]]);
    let len = (sum[0] * sum[0] + sum[1] * sum[1] + sum[2] * sum[2]).sqrt().max(1e-6);
    let hydrogen = [-sum[0] / len, -sum[1] / len, -sum[2] / len];
    let v: Vec<[f32; 3]> = order
        .iter()
        .map(|s| s.map_or(hydrogen, |j| direction(d, i, j, lift)))
        .collect();
    if v.len() != 4 {
        return None;
    }
    let rel = |k: usize| [v[k][0] - v[3][0], v[k][1] - v[3][1], v[k][2] - v[3][2]];
    let vol = det(rel(0), rel(1), rel(2));
    (vol.abs() >= 1e-3).then_some(vol < 0.)
}

/// Stereo elements of a component (atom indices of the component) and
/// whether the drawing defines their configuration. Centres are
/// [`DEFINED`], undefined, or [`TRIAL`]: undefined centres with two
/// equivalent ligands, given a trial configuration to test whether the
/// other centres make them stereogenic.
#[derive(Clone, Default)]
struct StereoSet {
    centres: Vec<(usize, u8)>,
    bonds: Vec<(usize, usize, bool)>,
    /// The isotopic layer's elements (R20-S): hydrogen isotopes are
    /// ligands of their own (see [`centre_handedness`]).
    iso: bool,
    /// Defined centres whose ligands are constitutionally equivalent
    /// (ring cis/trans centres, pseudo-asymmetric candidates), see
    /// [`prune_stereo`].
    tied: Vec<usize>,
}

/// Parity 3 means undefined ('?').
const UNDEFINED: u8 = 3;
const DEFINED: u8 = 1;
const TRIAL: u8 = 2;

/// Stereo parities of one numbering: (double bonds, centres), each as
/// (sort key, parity 1 = '-', 2 = '+', 3 = '?').
type Parities = (Vec<(u32, u32, u8)>, Vec<(u32, u8)>);
fn parities(d: &Doc, m: &Mol, num: &[u32], st: &StereoSet, invert: bool) -> Parities {
    let mut centres = vec![];
    for &(k, state) in &st.centres {
        let parity = match state {
            DEFINED => centre_handedness(d, m, k, num, None, st.iso),
            TRIAL => {
                let lift = m.nb[k].iter().map(|e| m.src[e.0]).max();
                centre_handedness(d, m, k, num, lift, st.iso)
            }
            _ => None,
        };
        centres.push((
            num[k],
            match parity {
                Some(r) if !r ^ invert => 1,
                Some(_) => 2,
                None => UNDEFINED,
            },
        ));
    }
    let mut bonds = vec![];
    for &(x, y, defined) in &st.bonds {
        let (hi, lo) = if num[x] > num[y] { (num[x], num[y]) } else { (num[y], num[x]) };
        let p = if defined { bond_trans(d, m, x, y, num, st.iso) } else { None };
        bonds.push((hi, lo, p.map_or(UNDEFINED, |t| if t { 2 } else { 1 })))
    }
    bonds.sort_unstable();
    centres.sort_unstable();
    (bonds, centres)
}

/// Handedness of centre k with its neighbours in decreasing canonical
/// number, a hydrogen (drawn or implicit) or lone pair last. In the
/// isotopic layer (`iso`) the hydrogens of a centre are told apart by mass
/// and come last, heaviest first (T, D, H; R20-S).
fn centre_handedness(d: &Doc, m: &Mol, k: usize, num: &[u32], lift: Option<usize>, iso: bool) -> Option<bool> {
    let a = m.src[k];
    let mut nbs: Vec<usize> = m.nb[k].iter().map(|e| e.0).collect();
    nbs.sort_by_key(|&j| std::cmp::Reverse(num[j]));
    let mut order: Vec<Option<usize>> = nbs.iter().map(|&j| Some(m.src[j])).collect();
    // Explicit hydrogen atoms in the drawing count as the implicit one.
    let drawn_h: Vec<usize> = d
        .bonds
        .iter()
        .filter(|b| (b.0 == a || b.1 == a) && d.atoms[b.0 + b.1 - a].e == "H")
        .map(|b| b.0 + b.1 - a)
        .collect();
    if iso && m.hiso[k] != [0, 0] {
        let [dn, tn] = m.hiso[k];
        let plain = m.h[k] - dn - tn;
        for (mass, count) in [(3u16, tn), (2, dn), (0, plain)] {
            if count == 1 {
                let drawn = drawn_h.iter().copied().find(|&h| d.atoms[h].isotope == mass || mass == 0 && d.atoms[h].isotope == 1);
                order.push(drawn)
            }
        }
        if order.iter().filter(|o| o.is_none()).count() > 1 {
            return None;
        }
    } else if order.len() == 3 {
        order.push(drawn_h.first().copied())
    }
    lifted_handedness(d, a, &order, lift)
}

/// Whether the highest-numbered neighbours of double bond x=y are trans.
/// In the isotopic layer an end with no other heavy neighbour uses its
/// heavier drawn hydrogen isotope.
fn bond_trans(d: &Doc, m: &Mol, x: usize, y: usize, num: &[u32], iso: bool) -> Option<bool> {
    let top = |e: usize, other: usize| -> Option<usize> {
        let heavy = m.nb[e].iter().map(|n| n.0).filter(|&j| j != other).max_by_key(|&j| num[j]).map(|j| m.src[j]);
        if heavy.is_some() || !iso {
            return heavy;
        }
        let s = m.src[e];
        d.bonds
            .iter()
            .filter(|b| b.0 == s || b.1 == s)
            .map(|b| b.0 + b.1 - s)
            .filter(|&h| d.atoms[h].e == "H" && d.atoms[h].isotope >= 2)
            .max_by_key(|&h| d.atoms[h].isotope)
    };
    let (tx, ty) = (top(x, y)?, top(y, x)?);
    let p = |i: usize| d.atoms[m.src[i]].p;
    let axis = (p(y) - p(x)).normalized();
    let side = |e: usize, t: usize| {
        let v = (d.atoms[t].p - p(e)).normalized();
        axis.x * v.y - axis.y * v.x
    };
    let (sx, sy) = (side(x, tx), side(y, ty));
    if sx.abs() < 0.05 || sy.abs() < 0.05 {
        return None;
    }
    Some(sx * sy < 0.)
}
fn parity_key(p: &Parities) -> Vec<u8> {
    p.0.iter().map(|b| b.2).chain(p.1.iter().map(|c| c.1)).collect()
}

/// Candidate stereo elements of a component: tetrahedral atoms with
/// constitutionally different neighbours (or with a wedge, to be checked
/// for pseudo-asymmetry), and double bonds outside rings of fewer than
/// eight atoms whose ends carry different substituents.
fn stereo_elements(d: &Doc, m: &Mol, groups: &[Vec<usize>], orbit: &[usize], twin: &[usize], notes: &mut Vec<String>, iso: bool) -> StereoSet {
    let n = m.n();
    let mut st = StereoSet { iso, ..Default::default() };
    // Hydrogens of atom k as ligands: (plain H, D, T). Outside the
    // isotopic layer every hydrogen is plain.
    let hs = |k: usize| -> (i32, i32, i32) {
        if iso {
            let [dn, tn] = m.hiso[k];
            (m.h[k] - dn - tn, dn, tn)
        } else {
            (m.h[k], 0, 0)
        }
    };
    let group_of = |a: usize| groups.iter().position(|g| g.contains(&a));
    let kind_at = |a: usize, b: usize| {
        let (x, y) = (m.src[a], m.src[b]);
        d.bonds.iter().find(|k| k.0 == x && k.1 == y || k.0 == y && k.1 == x).map(|k| k.2)
    };
    let wavy = |a: usize| {
        let s = m.src[a];
        d.bonds.iter().any(|b| b.2 == 7 && (b.0 == s || b.1 == s))
    };
    let in_group = |a: usize| groups.iter().any(|g| g.contains(&a));
    for k in 0..n {
        let subs = m.nb[k].len() as i32 + m.h[k];
        let (plain, dn, tn) = hs(k);
        let singles = m.nb[k].iter().all(|e| e.1 == 1);
        let doubles = m.nb[k].iter().filter(|e| e.1 == 2).count();
        let triples = m.nb[k].iter().any(|e| e.1 > 2);
        let heavy = m.nb[k].len();
        // Standard InChI's centres (R20-S adds the lone-pair centres:
        // phosphines and arsines, sulfoxides, sulfinates, selenoxides,
        // sulfonium, aziridine nitrogens, and the P=X, S=X, N-oxide forms
        // with four neighbours, as ChemScript's InChI writes them).
        let tetra = plain <= 1
            && dn <= 1
            && tn <= 1
            && !triples
            && match (m.el[k].as_str(), m.q[k]) {
                ("C" | "Si" | "Ge" | "Sn", 0) => subs == 4 && singles,
                ("N" | "P" | "As", 1) | ("B", -1) => subs == 4 && singles && m.h[k] == 0,
                ("P" | "As", 0) => m.h[k] == 0 && (heavy == 3 && singles || heavy == 4 && doubles == 1),
                ("S" | "Se", 0) => m.h[k] == 0 && (heavy == 3 && doubles == 1 || heavy == 4 && doubles == 2),
                // (Review-21: and the oxosulfonium S+=O, four neighbours.)
                ("S" | "Se", 1) => m.h[k] == 0 && (heavy == 3 && singles || heavy == 4 && doubles == 1),
                ("N", 0) => m.h[k] == 0 && (heavy == 4 && doubles == 1 || heavy == 3 && singles && m.nb[k].iter().any(|e| ring_size(m, k, e.0, 3).is_some())),
                _ => false,
            };
        let s = m.src[k];
        if !tetra {
            let wedged = d.bonds.iter().any(|b| b.0 == s && matches!(b.2, 4 | 5 | 15 | 16));
            if wedged && !iso && m.nb[k].iter().any(|e| e.1 == 2) {
                notes.push("allene or other axial stereo".into())
            }
            continue;
        }
        // Two ligands in one mobile-H group (the oxygens of a phosphinic
        // acid) are the same ligand; an O and an S of one group are not
        // (a phosphorothioate P(=S)O- keeps its /t; review-21, ChemScript).
        let mut gs: Vec<(usize, &str)> = m.nb[k].iter().filter_map(|e| group_of(e.0).map(|g| (g, m.el[e.0].as_str()))).collect();
        gs.sort_unstable();
        if gs.windows(2).any(|w| w[0] == w[1]) {
            continue;
        }
        let wedged = d.bonds.iter().any(|b| b.0 == s && matches!(b.2, 4 | 5 | 15 | 16));
        // Two terminal twins: swapping them inverts this centre and nothing
        // else, so it is never stereogenic (the numberings that would show
        // it are not listed, see `terminal_twins`).
        let mut tw: Vec<usize> = m.nb[k].iter().map(|e| twin[e.0]).collect();
        tw.sort_unstable();
        if tw.windows(2).any(|w| w[0] == w[1]) {
            continue;
        }
        let mut seen: Vec<usize> = m.nb[k].iter().map(|e| orbit[e.0]).collect();
        seen.sort_unstable();
        seen.dedup();
        let distinct = seen.len() == m.nb[k].len();
        if wedged && !wavy(k) {
            if !matches!(m.el[k].as_str(), "C" | "N" | "P" | "S" | "Se" | "As" | "Si") {
                notes.push(format!("{} stereocentres", m.el[k]))
            }
            st.centres.push((k, DEFINED));
            if !distinct {
                st.tied.push(k)
            }
        } else if distinct {
            st.centres.push((k, 0))
        } else if !wavy(k) {
            st.centres.push((k, TRIAL))
        }
    }
    for x in 0..n {
        for &(y, o) in &m.nb[x] {
            if y < x || o != 2 || in_group(x) || in_group(y) {
                continue;
            }
            let end_ok = |e: usize, other: usize| {
                let others: Vec<usize> = m.nb[e].iter().map(|z| z.0).filter(|&z| z != other).collect();
                let cumulated = m.nb[e].iter().any(|z| z.0 != other && z.1 >= 2);
                let count = others.len() as i32 + m.h[e];
                let shape = match (m.el[e].as_str(), m.q[e]) {
                    ("C" | "Si", 0) => count == 2,
                    ("N", 0) => count == 1,
                    ("N", 1) => count == 2,
                    _ => false,
                };
                let (plain, dn, tn) = hs(e);
                let distinct = match others[..] {
                    [_] => true,
                    [a, b] => orbit[a] != orbit[b],
                    // Isotopic layer: two different hydrogens (H and D).
                    [] => plain <= 1 && dn <= 1 && tn <= 1 && m.h[e] == 2,
                    _ => false,
                };
                shape && !cumulated && distinct
            };
            if !end_ok(x, y) || !end_ok(y, x) || ring_size(m, x, y, 7).is_some() {
                continue;
            }
            let defined = kind_at(x, y) != Some(18) && !wavy(x) && !wavy(y);
            st.bonds.push((x, y, defined))
        }
    }
    st
}

/// Removes defined elements that are not stereogenic: inverting one gives
/// the same structure as a symmetry of the drawing (two equivalent
/// ligands, or a meso partner swap).
fn prune_stereo(d: &Doc, m: &Mol, nums: &[Vec<u32>], st: &mut StereoSet) {
    loop {
        let all: Vec<Parities> = nums.iter().map(|num| parities(d, m, num, st, false)).collect();
        let base = &all[0];
        let flip = |p: u8| match p {
            1 => 2,
            2 => 1,
            x => x,
        };
        let num0 = &nums[0];
        // Inverting centre k in every numbering's parities gives one of them.
        let same = |all: &[Parities], k: usize| {
            let mut inv = all[0].clone();
            for c in inv.1.iter_mut() {
                if c.0 == num0[k] {
                    c.1 = flip(c.1)
                }
            }
            inv == all[0] || all.contains(&inv)
        };
        // `all` with centre j inverted.
        let with_inverted = |j: usize| -> Vec<Parities> {
            all.iter()
                .zip(nums)
                .map(|(p, num)| {
                    let mut p = p.clone();
                    for c in p.1.iter_mut() {
                        if c.0 == num[j] {
                            c.1 = flip(c.1)
                        }
                    }
                    p
                })
                .collect()
        };
        let mut drop_c = vec![];
        for (i, &(k, state)) in st.centres.iter().enumerate() {
            if state == 0 || !same(&all, k) {
                continue;
            }
            // Review-20: a centre with equivalent ligands whose inversion
            // is a symmetry only for this arrangement of the other such
            // centres stays (standard InChI keeps all three centres of
            // cis,trans-1,3,5-trimethylcyclohexane or -cyclohexanetriol,
            // where inverting C1 gives the same isomer but the three
            // together are its relative configuration; the whole /t layer
            // was dropped). Each other tied centre is inverted in turn.
            if st.tied.contains(&k) && st.tied.iter().any(|&j| j != k && st.centres.iter().any(|c| c.0 == j && c.1 == DEFINED) && !same(&with_inverted(j), k)) {
                continue;
            }
            drop_c.push(i)
        }
        let mut drop_b = vec![];
        for (i, &(x, y, defined)) in st.bonds.iter().enumerate() {
            if !defined {
                continue;
            }
            let (hi, lo) = if num0[x] > num0[y] { (num0[x], num0[y]) } else { (num0[y], num0[x]) };
            let mut inv = base.clone();
            for b in inv.0.iter_mut() {
                if b.0 == hi && b.1 == lo {
                    b.2 = flip(b.2)
                }
            }
            if inv == *base || all.contains(&inv) {
                drop_b.push(i)
            }
        }
        if drop_c.is_empty() && drop_b.is_empty() {
            return;
        }
        for i in drop_c.into_iter().rev() {
            st.centres.remove(i);
        }
        for i in drop_b.into_iter().rev() {
            st.bonds.remove(i);
        }
    }
}

// ---------------------------------------------------------------- InChI

struct Part {
    formula: String,
    fkey: FormulaKey,
    nbonds: usize,
    ct: Vec<u32>,
    hv: Vec<i32>,
    c: String,
    h: String,
    q: i32,
    b: String,
    t: String,
    /// `/m` flag: Some(0|1) for a chiral component.
    m: Option<u8>,
    i: String,
    /// Isotopic layer stereo (`/b`, `/t`, `/m`), written where it differs
    /// from the main layer's.
    ib: String,
    it: String,
    im: Option<u8>,
    /// Drawing atoms of the defined centres of both layers.
    defined: Vec<usize>,
}

/// What a component's layers and its defined centres are read from: the
/// component with its charges normalised, its tautomer groups, canonical
/// numbering and the numberings equivalent to it, and its stereo elements
/// (main layer, settled).
struct Core {
    groups: Vec<Vec<usize>>,
    canon: Canon,
    all: Vec<Vec<usize>>,
    nums: Vec<Vec<u32>>,
    st: StereoSet,
}

fn core(d: &Doc, m: &mut Mol, protons: &mut i32, notes: &mut Vec<String>) -> Core {
    *protons += normalize_charges(m);
    let groups = tautomer_groups(m);
    let canon = canonicalize(m, &groups);
    let n = m.n();
    let numbering = |order: &[usize]| {
        let mut num = vec![0u32; n];
        for (k, &a) in order.iter().enumerate() {
            num[a] = k as u32 + 1
        }
        num
    };
    let mut all = vec![canon.order.clone()];
    all.extend(canon.equivalent.iter().cloned());
    let nums: Vec<Vec<u32>> = all.iter().map(|o| numbering(o)).collect();
    let orbit = orbits(n, &all, &canon.twin);
    let mut st = stereo_elements(d, m, &groups, &orbit, &canon.twin, notes, false);
    settle(d, m, &nums, &mut st);
    Core { groups, canon, all, nums, st }
}

/// The isotopic layer's stereo elements (settled) and the numberings they
/// are read in, for a component with isotopes: the numberings that keep
/// the smallest isotopic layer `iso`. None without isotopes or numberings.
fn iso_core(d: &Doc, m: &Mol, c: &Core, iso: &[(u32, Option<i32>, i32, i32)], notes: &mut Vec<String>) -> Option<(Vec<Vec<u32>>, StereoSet)> {
    if !(m.iso.iter().any(|&x| x != 0) || m.hiso.iter().any(|h| *h != [0, 0])) {
        return None;
    }
    let keep: Vec<usize> = (0..c.nums.len()).filter(|&k| isotope_items(m, &c.nums[k]) == iso).collect();
    let iso_all: Vec<Vec<usize>> = keep.iter().map(|&k| c.all[k].clone()).collect();
    let iso_nums: Vec<Vec<u32>> = keep.iter().map(|&k| c.nums[k].clone()).collect();
    if iso_all.is_empty() {
        return None;
    }
    let iso_orbit = orbits(m.n(), &iso_all, &c.canon.twin);
    let mut ist = stereo_elements(d, m, &c.groups, &iso_orbit, &c.canon.twin, notes, true);
    settle(d, m, &iso_nums, &mut ist);
    Some((iso_nums, ist))
}

/// The drawing atoms of a component's defined centres, both layers: what
/// [`part`] lists as `defined`, without writing its layers (R24-0: the
/// parities over every equivalent numbering were most of the time
/// `defined_centres` took on a trityl group, 48 numberings).
fn part_defined(d: &Doc, mut m: Mol, protons: &mut i32, notes: &mut Vec<String>) -> Vec<usize> {
    let c = core(d, &mut m, protons, notes);
    let iso = c.nums.iter().map(|num| isotope_items(&m, num)).min().unwrap_or_else(|| isotope_items(&m, &c.nums[0]));
    let mut defined: Vec<usize> = c.st.centres.iter().filter(|x| x.1 == DEFINED).map(|x| m.src[x.0]).collect();
    if let Some((_, ist)) = iso_core(d, &m, &c, &iso, notes) {
        for x in &ist.centres {
            if x.1 == DEFINED && !defined.contains(&m.src[x.0]) {
                defined.push(m.src[x.0])
            }
        }
    }
    defined
}

fn part(d: &Doc, mut m: Mol, protons: &mut i32, notes: &mut Vec<String>) -> Part {
    let c = core(d, &mut m, protons, notes);
    let Core { groups, canon, nums, st, .. } = &c;
    let n = m.n();
    let num = nums[0].clone();
    let plain = st.centres.is_empty() && st.bonds.is_empty() && m.iso.iter().all(|&x| x == 0);
    if !canon.complete && !plain {
        notes.push("highly symmetric stereo or isotope structures".into())
    }
    // Stereo: the smallest parity string over equivalent numberings, for
    // the structure and its mirror image.
    let pick = |invert: bool| {
        nums.iter()
            .map(|num| parities(d, &m, num, st, invert))
            .min_by_key(parity_key)
            .unwrap()
    };
    let (actual, mirror) = (pick(false), pick(true));
    let chiral_centres = actual.1.iter().any(|c| c.1 != UNDEFINED);
    let (shown, flag) = if !chiral_centres || parity_key(&actual) == parity_key(&mirror) {
        (actual, None)
    } else if parity_key(&actual) < parity_key(&mirror) {
        (actual, Some(0))
    } else {
        (mirror, Some(1))
    };
    // Isotopes break the remaining ties between equivalent numberings of
    // the connection table, whatever the main layer's stereo picked (R21-1,
    // review-20: a CHD centre whose D sits on one of two symmetric atoms
    // got the number of the other, `/i8D` with no isotopic /t, where
    // standard InChI writes `/i7D/t7?,8-,…`); the isotopic stereo layer
    // below is then read in that numbering.
    let iso = nums.iter().map(|num| isotope_items(&m, num)).min().unwrap_or_else(|| isotope_items(&m, &num));
    let sign = |p: u8| match p {
        1 => '-',
        2 => '+',
        _ => '?',
    };
    let b_text = |p: &Parities| p.0.iter().map(|&(a, b, x)| format!("{a}-{b}{}", sign(x))).collect::<Vec<_>>().join(",");
    let t_text = |p: &Parities| p.1.iter().map(|&(a, x)| format!("{a}{}", sign(x))).collect::<Vec<_>>().join(",");
    let mut defined: Vec<usize> = st.centres.iter().filter(|c| c.1 == DEFINED).map(|c| m.src[c.0]).collect();
    // Isotopic stereo layer (R20-S): the elements and parities again with
    // isotopes telling ligands apart (a CHD centre, a CH3 against a CD3
    // or 13CH3), over the numberings that keep the isotopic layer.
    let mut iso_layer = (String::new(), String::new(), None);
    if let Some((iso_nums, ist)) = iso_core(d, &m, &c, &iso, notes) {
        let ipick = |invert: bool| iso_nums.iter().map(|num| parities(d, &m, num, &ist, invert)).min_by_key(parity_key).unwrap();
        let (actual, mirror) = (ipick(false), ipick(true));
        let chiral = actual.1.iter().any(|c| c.1 != UNDEFINED);
        let (ishown, iflag) = if !chiral || parity_key(&actual) == parity_key(&mirror) {
            (actual, None)
        } else if parity_key(&actual) < parity_key(&mirror) {
            (actual, Some(0))
        } else {
            (mirror, Some(1))
        };
        for c in &ist.centres {
            if c.1 == DEFINED && !defined.contains(&m.src[c.0]) {
                defined.push(m.src[c.0])
            }
        }
        iso_layer = (b_text(&ishown), t_text(&ishown), iflag);
    }
    let mut hv = vec![0; n];
    for a in 0..n {
        hv[num[a] as usize - 1] = m.h[a]
    }
    Part {
        formula: formula(&m),
        fkey: formula_key(&m),
        nbonds: m.nb.iter().map(Vec::len).sum::<usize>() / 2,
        ct: linear_ct(&m, &num),
        hv,
        c: connections(&m, &num),
        h: hydrogens(&m, &num, groups),
        q: m.q.iter().sum(),
        b: b_text(&shown),
        t: t_text(&shown),
        m: flag,
        i: isotope_text(&m, &iso),
        ib: iso_layer.0,
        it: iso_layer.1,
        im: iso_layer.2,
        defined,
    }
}

/// Drops the elements that are not stereogenic ([`prune_stereo`]) and the
/// undefined ones with no defined element in their layer.
fn settle(d: &Doc, m: &Mol, nums: &[Vec<u32>], st: &mut StereoSet) {
    prune_stereo(d, m, nums, st);
    for c in st.centres.iter_mut() {
        if c.1 == TRIAL {
            c.1 = 0
        }
    }
    // Undefined elements are shown only next to a defined one of the same layer.
    if !st.centres.iter().any(|c| c.1 == DEFINED) {
        st.centres.clear()
    }
    if !st.bonds.iter().any(|b| b.2) {
        st.bonds.clear()
    }
}

/// Atoms of `d` (indices of the drawing) whose configuration the InChI
/// records: the defined stereocentres of the main and isotopic layers,
/// with or without a CIP descriptor (ring cis/trans, pseudo-asymmetric
/// and lone-pair centres included). Empty when the InChI cannot be made
/// or the drawing's labels expand to other atoms (R20-S, used by
/// `monomer_manager::stereo_smiles`).
pub(crate) fn defined_centres(d: &Doc) -> Vec<usize> {
    // Attachment points (`[*:1]` of a monomer) stand in as iodine atoms of
    // masses of their own, so each is a ligand unlike any other.
    let starred;
    let d = if d.atoms.iter().any(|a| a.e == "*") {
        let mut c = d.clone();
        for a in c.atoms.iter_mut().filter(|a| a.e == "*") {
            a.e = "I".into();
            a.isotope = 300 + a.map.min(99);
            a.q = 0;
        }
        starred = c;
        &starred
    } else {
        d
    };
    let Ok(p) = prepared(d) else { return vec![] };
    if p.atoms.len() != d.atoms.len() {
        return vec![];
    }
    let mut notes = vec![];
    let Ok((comps, mut protons)) = components(&p, &mut notes) else { return vec![] };
    let mut out: Vec<usize> = if crate::stereo::reference() {
        comps.into_iter().flat_map(|m| part(&p, m, &mut protons, &mut notes).defined).collect()
    } else {
        comps.into_iter().flat_map(|m| part_defined(&p, m, &mut protons, &mut notes)).collect()
    };
    out.sort_unstable();
    out
}

/// Per-component layer text: consecutive equal non-empty entries are
/// written once with a count ("2*1H3").
fn join_layer(items: &[String]) -> String {
    let mut out: Vec<String> = vec![];
    let mut k = 0;
    while k < items.len() {
        let mut e = k;
        while !items[k].is_empty() && e + 1 < items.len() && items[e + 1] == items[k] {
            e += 1
        }
        out.push(if e > k {
            format!("{}*{}", e - k + 1, items[k])
        } else {
            items[k].clone()
        });
        k = e + 1
    }
    out.join(";")
}

/// Status text for a drawing whose InChI uses features outside the
/// validated scope: "InChI: <feature> not validated". For an InChIKey the
/// text also says the key is not fit for registry or database lookup.
pub fn unvalidated(d: &Doc, key: bool) -> Option<String> {
    let (_, notes) = inchi_checked(d).ok()?;
    if notes.is_empty() {
        return None;
    }
    let mut s = format!("InChI: {} not validated", notes.join(", "));
    if key {
        s += "; do not use this InChIKey for registry lookup"
    }
    Some(s)
}

/// Standard InChI of every structure in the drawing.
pub fn inchi(d: &Doc) -> Res<String> {
    inchi_checked(d).map(|r| r.0)
}

/// Standard InChI and the features of the drawing outside the validated
/// scope (empty when the InChI is covered by the reference corpus tests).
pub fn inchi_checked(d: &Doc) -> Res<(String, Vec<String>)> {
    let mut notes = vec![];
    if d.atoms.iter().any(|a| matches!(a.stereo_group, Some(crate::enhanced::StereoGroup::Or(_) | crate::enhanced::StereoGroup::And(_)))) {
        notes.push("relative or racemic stereo groups".into())
    }
    // Components, stereo and coordinates all come from the same expanded
    // drawing: a nickname ("OMe", "Ph") adds atoms, so indices into the
    // drawn structure would be out of step.
    let d = &prepared(d)?;
    let (comps, free_protons) = components(d, &mut notes)?;
    let mut protons = free_protons;
    if free_protons > 0 {
        notes.push("free H+ ions".into())
    }
    let mut parts: Vec<Part> = comps.into_iter().map(|m| part(d, m, &mut protons, &mut notes)).collect();
    parts.sort_by(|a, b| {
        cmp_formula(&a.fkey, &b.fkey)
            .then_with(|| b.nbonds.cmp(&a.nbonds))
            .then_with(|| b.ct.cmp(&a.ct))
            .then_with(|| b.hv.cmp(&a.hv))
            .then_with(|| a.h.cmp(&b.h))
            .then_with(|| a.q.cmp(&b.q))
            .then_with(|| a.t.cmp(&b.t))
            // A component drawn inverted (/m1) before its mirror image, as
            // ChemScript's InChI writes a racemate drawn as two molecules.
            .then_with(|| b.m.cmp(&a.m))
            .then_with(|| a.it.cmp(&b.it))
            .then_with(|| b.im.cmp(&a.im))
    });
    let layer = |f: &dyn Fn(&Part) -> String| join_layer(&parts.iter().map(f).collect::<Vec<_>>());
    let mut formulas: Vec<String> = vec![];
    let mut k = 0;
    while k < parts.len() {
        let mut e = k;
        while e + 1 < parts.len() && parts[e + 1].formula == parts[k].formula {
            e += 1
        }
        formulas.push(if e > k {
            format!("{}{}", e - k + 1, parts[k].formula)
        } else {
            parts[k].formula.clone()
        });
        k = e + 1
    }
    let mut out = if formulas.is_empty() { "InChI=1S".to_string() } else { format!("InChI=1S/{}", formulas.join(".")) };
    let present = |s: &str| s.chars().any(|ch| ch != ';');
    let c = layer(&|p| p.c.clone());
    if present(&c) {
        out += &format!("/c{c}")
    }
    let h = layer(&|p| p.h.clone());
    if present(&h) {
        out += &format!("/h{h}")
    }
    let q = layer(&|p| match p.q {
        0 => String::new(),
        x if x > 0 => format!("+{x}"),
        x => x.to_string(),
    });
    if present(&q) {
        out += &format!("/q{q}")
    }
    if protons != 0 {
        out += &format!("/p{}{}", if protons > 0 { "+" } else { "" }, protons)
    }
    let b = layer(&|p| p.b.clone());
    if present(&b) {
        out += &format!("/b{b}")
    }
    let t = layer(&|p| p.t.clone());
    if present(&t) {
        out += &format!("/t{t}");
        // /m and /s1 only for chiral structures (not meso forms).
        if parts.iter().any(|p| p.m.is_some()) {
            let flags: String = parts.iter().map(|p| p.m.map_or('.', |x| char::from(b'0' + x))).collect();
            out += &format!("/m{flags}/s1")
        }
    }
    let i = layer(&|p| p.i.clone());
    if present(&i) {
        out += &format!("/i{i}");
        // Isotopic stereo: each of /b, /t and /m only where it differs
        // from the main layer's; /s1 when a component is chiral only
        // with its isotopes (R20-S, as ChemScript's InChI).
        let ib = layer(&|p| if p.ib != p.b { p.ib.clone() } else { String::new() });
        if present(&ib) {
            out += &format!("/b{ib}")
        }
        let it = layer(&|p| if p.it != p.t { p.it.clone() } else { String::new() });
        if present(&it) {
            out += &format!("/t{it}")
        }
        if parts.iter().any(|p| p.im.is_some() && p.im != p.m) {
            let flags: String = parts.iter().map(|p| if p.im != p.m { p.im.map_or('.', |x| char::from(b'0' + x)) } else { '.' }).collect();
            out += &format!("/m{flags}");
            if parts.iter().any(|p| p.im.is_some() && p.m.is_none()) {
                out += "/s1"
            }
        }
    }
    notes.sort();
    notes.dedup();
    Ok((out, notes))
}

// ---------------------------------------------------------------- InChI to structure

#[path = "inchi_check.rs"]
mod check;

#[derive(Clone)]
struct Parsed {
    el: Vec<String>,
    h: Vec<i32>,
    q: Vec<i32>,
    bonds: Vec<(usize, usize)>,
    groups: Vec<(i32, Vec<usize>)>,
}

/// Largest structure Paste InChI builds (the `.bond` atom limit).
const MAX_ATOMS: usize = 5000;

fn parse_formula(f: &str) -> Res<(usize, Vec<String>)> {
    // Leading multiplier.
    let digits: String = f.chars().take_while(char::is_ascii_digit).collect();
    let k = if digits.is_empty() { 1 } else { digits.parse().map_err(|_| "Bad multiplier")? };
    let rest = &f[digits.len()..];
    let mut atoms = vec![];
    let mut chars = rest.chars().peekable();
    while let Some(c) = chars.next() {
        if !c.is_ascii_uppercase() {
            return Err(format!("Unexpected '{c}' in the formula"));
        }
        let mut e = c.to_string();
        while let Some(l) = chars.next_if(char::is_ascii_lowercase) {
            e.push(l)
        }
        let num: String = std::iter::from_fn(|| chars.next_if(char::is_ascii_digit)).collect();
        let count: usize = if num.is_empty() { 1 } else { num.parse().map_err(|_| "Bad count")? };
        if element(&e).is_none() {
            return Err(format!("Unknown element {e}"));
        }
        if e != "H" {
            // A drawing holds at most 5000 atoms (`Doc::validate`): refuse
            // huge counts before allocating them.
            if count > MAX_ATOMS || atoms.len() + count > MAX_ATOMS {
                return Err("Too many atoms in the formula".into());
            }
            for _ in 0..count {
                atoms.push(e.clone())
            }
        }
    }
    // A lone hydrogen component ("Na.H" for NaH, "4H" in LiAlH4) is one
    // H atom (R7-2).
    if atoms.is_empty() && rest.starts_with('H') {
        atoms.push("H".to_string())
    }
    // InChI numbers carbon first, then the other elements alphabetically.
    atoms.sort_by_key(|e| hill_rank(e));
    Ok((k, atoms))
}

fn parse_connections(s: &str, bonds: &mut Vec<(usize, usize)>) -> Res<()> {
    let b = s.as_bytes();
    let mut pos = 0;
    fn num(b: &[u8], pos: &mut usize) -> Res<usize> {
        let st = *pos;
        while *pos < b.len() && b[*pos].is_ascii_digit() {
            *pos += 1
        }
        std::str::from_utf8(&b[st..*pos])
            .ok()
            .and_then(|x| x.parse::<usize>().ok())
            .filter(|&x| x > 0)
            .map(|x| x - 1)
            .ok_or_else(|| "Expected an atom number in the connection layer".into())
    }
    fn chain(b: &[u8], pos: &mut usize, from: Option<usize>, bonds: &mut Vec<(usize, usize)>) -> Res<()> {
        let mut prev = from;
        loop {
            let a = num(b, pos)?;
            if let Some(p) = prev {
                bonds.push((p, a))
            }
            // Branches: "(x,y-z)".
            while *pos < b.len() && b[*pos] == b'(' {
                *pos += 1;
                loop {
                    chain(b, pos, Some(a), bonds)?;
                    match b.get(*pos) {
                        Some(b',') => *pos += 1,
                        Some(b')') => {
                            *pos += 1;
                            break;
                        }
                        _ => return Err("Unbalanced parentheses in the connection layer".into()),
                    }
                }
            }
            prev = Some(a);
            match b.get(*pos) {
                Some(b'-') => *pos += 1,
                Some(c) if c.is_ascii_digit() => {}
                _ => return Ok(()),
            }
        }
    }
    while pos < b.len() {
        chain(b, &mut pos, None, bonds)?;
        if pos < b.len() {
            if b[pos] == b',' || b[pos] == b';' {
                pos += 1
            } else {
                return Err("Unexpected character in the connection layer".into());
            }
        }
    }
    Ok(())
}

fn parse_hydrogens(s: &str, p: &mut Parsed) -> Res<()> {
    let mut rest = s;
    while !rest.is_empty() {
        if let Some(r) = rest.strip_prefix('(') {
            let close = r.find(')').ok_or("Unbalanced mobile-H group")?;
            let inner = &r[..close];
            rest = r[close + 1..].trim_start_matches(',');
            let mut items = inner.split(',');
            let hs = items.next().unwrap_or("");
            let hs = hs.strip_prefix('H').ok_or("Mobile-H group must start with H")?;
            let hs = hs.split('-').next().unwrap_or("");
            let count: i32 = if hs.is_empty() { 1 } else { hs.parse().map_err(|_| "Bad H count")? };
            let atoms: Vec<usize> = items
                .map(|x| x.parse::<usize>().map(|v| v.saturating_sub(1)))
                .collect::<Result<_, _>>()
                .map_err(|_| "Bad atom number")?;
            if atoms.iter().any(|&a| a >= p.el.len()) {
                return Err("Mobile-H atom out of range".into());
            }
            p.groups.push((count, atoms));
            continue;
        }
        // "1-3,5H2"
        let end = rest.find('H').ok_or("Expected H in the hydrogen layer")?;
        let list = &rest[..end];
        let after = &rest[end + 1..];
        let digits: String = after.chars().take_while(char::is_ascii_digit).collect();
        let count: i32 = if digits.is_empty() { 1 } else { digits.parse().map_err(|_| "Bad H count")? };
        rest = after[digits.len()..].trim_start_matches(',');
        for item in list.split(',').filter(|x| !x.is_empty()) {
            let (a, b) = match item.split_once('-') {
                Some((a, b)) => (a, b),
                None => (item, item),
            };
            let (a, b): (usize, usize) = (
                a.parse().map_err(|_| "Bad atom number")?,
                b.parse().map_err(|_| "Bad atom number")?,
            );
            for i in a..=b {
                *p.h.get_mut(i.wrapping_sub(1)).ok_or("H atom out of range")? += count
            }
        }
    }
    Ok(())
}

/// Default valences tried for an element, lowest first.
fn valences(e: &str, q: i32) -> &'static [i32] {
    match (e, q) {
        ("C", 0) | ("Ge", 0) | ("N", 1) | ("P", 1) => &[4],
        ("C", -1) | ("C", 1) => &[3],
        ("N", 0) | ("B", 0) | ("As", 0) => &[3, 5],
        ("P", 0) => &[3, 5],
        ("O", 0) | ("N", -1) => &[2],
        ("O", 1) => &[3],
        ("S", 0) => &[2, 4, 6],
        ("O", -1) | ("S", -1) | ("F", 0) | ("Cl", 0) | ("Br", 0) | ("I", 0) => &[1, 3, 5, 7],
        ("B", -1) | ("Al", -1) | ("Si", 0) => &[4],
        ("Se", 0) | ("Te", 0) => &[2, 4, 6],
        ("S", 1) => &[3, 5],
        ("Si", -1) => &[5],
        ("P", -1) | ("As", -1) | ("Sb", -1) | ("Si", -2) => &[6],
        ("B", 1) => &[2],
        _ => &[0],
    }
}

/// Bond orders for a parsed connection table with known H counts. With
/// `relaxed`, valences that cannot be filled exactly are left open instead
/// of failing (carbon monoxide, an isocyanide carbon, a metal-free carbene
/// or a charge-separated N-nitro group drawn from its InChI).
///
/// Calls `visit` with each assignment, up to `limit` of them (other Kekulé
/// structures), until it returns true (then returns true).
fn bond_orders_each(p: &Parsed, relaxed: bool, limit: usize, visit: &mut dyn FnMut(Vec<u8>) -> bool) -> bool {
    let fallback = |need: &[i32], visit: &mut dyn FnMut(Vec<u8>) -> bool| relaxed && visit(relaxed_orders(&p.bonds, need));
    let n = p.el.len();
    let mut m = Mol::bare(p.el.clone(), p.q.clone(), p.h.clone(), vec![vec![]; n], (0..n).collect());
    for &(a, b) in &p.bonds {
        m.nb[a].push((b, 1));
        m.nb[b].push((a, 1));
    }
    let base: Vec<i32> = (0..n).map(|i| m.nb[i].len() as i32 + m.h[i]).collect();
    // Choose the lowest valence that fits, raising hypervalent atoms as needed.
    let mut need = vec![0; n];
    for i in 0..n {
        let vs = valences(&m.el[i], m.q[i]);
        let Some(v) = vs.iter().copied().find(|&v| v >= base[i]) else { return false };
        need[i] = v - base[i];
    }
    // An atom that needs a multiple bond but has no neighbour that could
    // take one was bonded to a metal before standard InChI disconnected it
    // (n-BuLi, a Grignard carbon, TEMPO's oxygen): its valence stays open.
    let open: Vec<bool> = (0..n)
        .map(|i| {
            need[i] > 0
                && !m.nb[i].iter().any(|e| {
                    let j = e.0;
                    // Nitrogen only expands for nitro-like pairs of oxygens.
                    let raisable = match m.el[j].as_str() {
                        "C" | "O" | "B" => false,
                        "N" => m.nb[j].iter().filter(|f| need[f.0] > 0).count() >= 2,
                        _ => true,
                    };
                    need[j] > 0 || raisable && valences(&m.el[j], m.q[j]).iter().any(|&v| v > base[j] + need[j])
                })
        })
        .collect();
    for i in 0..n {
        if open[i] {
            need[i] = 0
        }
    }
    // An odd total need cannot be paired: one atom keeps an open valence
    // (phenyllithium's ipso carbon, NO). Try each atom, largest need first.
    if need.iter().sum::<i32>() % 2 == 1 {
        let mut order: Vec<usize> = (0..n).filter(|&i| need[i] > 0).collect();
        order.sort_by_key(|&i| std::cmp::Reverse(need[i]));
        let mut budget = 200_000;
        for i in order {
            need[i] -= 1;
            if assignable(&m, &mut need.clone(), &mut budget) {
                break;
            }
            need[i] += 1;
        }
    }
    let mut budget = 200_000;
    let mut tries = 0;
    loop {
        let mut nd = need.clone();
        if assignable(&m, &mut nd, &mut budget) {
            break;
        }
        // Raise one hypervalent-capable atom next to a terminal heteroatom
        // that still needs a double bond (nitro, sulfonyl, phosphoryl).
        tries += 1;
        if tries > 8 {
            return fallback(&need, visit);
        }
        let Some(raise) = (0..n).find(|&i| {
            let vs = valences(&m.el[i], m.q[i]);
            let cur = base[i] + need[i];
            vs.iter().any(|&v| v > cur)
                && m.nb[i].iter().any(|e| hetero(&m.el[e.0]) && m.nb[e.0].len() == 1 && need[e.0] > 0)
                && m.nb[i].iter().filter(|e| need[e.0] > 0).count() as i32 > need[i]
        }) else {
            return fallback(&need, visit);
        };
        let vs = valences(&m.el[raise], m.q[raise]);
        let cur = base[raise] + need[raise];
        let Some(v) = vs.iter().copied().find(|&v| v > cur) else {
            return fallback(&need, visit);
        };
        need[raise] = v - base[raise];
    }
    // Recover the orders by assigning greedily with backtracking. `f` gets
    // each complete assignment and returns true to stop.
    type Found<'a> = &'a mut dyn FnMut(&[u8]) -> bool;
    fn solve(edges: &[(usize, usize)], k: usize, need: &mut [i32], ord: &mut [u8], f: Found) -> bool {
        if k == edges.len() {
            return need.iter().all(|&x| x == 0) && f(ord);
        }
        let (a, b) = edges[k];
        for extra in (0..=2u8).rev() {
            let e = extra as i32;
            if need[a] >= e && need[b] >= e {
                need[a] -= e;
                need[b] -= e;
                // Prune: an atom whose remaining edges cannot cover its need.
                let ok = [a, b].iter().all(|&x| {
                    let left: i32 = edges[k + 1..]
                        .iter()
                        .filter(|&&(u, v)| u == x || v == x)
                        .count() as i32
                        * 2;
                    need[x] <= left
                });
                if ok {
                    ord[k] = 1 + extra;
                    if solve(edges, k + 1, need, ord, f) {
                        return true;
                    }
                }
                need[a] += e;
                need[b] += e;
            }
        }
        false
    }
    let mut ord = vec![1u8; p.bonds.len()];
    let mut nd = need.clone();
    // Single bonds first is how `solve` tries extra 2..0; restrict triple
    // bonds to atoms needing two.
    let mut seen = 0;
    let mut stopped = false;
    let any = solve(&p.bonds, 0, &mut nd, &mut ord, &mut |o: &[u8]| {
        seen += 1;
        stopped = visit(o.to_vec());
        stopped || seen >= limit
    });
    if any || seen > 0 {
        stopped
    } else {
        fallback(&need, visit)
    }
}

/// Greedy bond orders when no exact assignment exists: each bond takes as
/// much as both ends still want, strongest demand first.
fn relaxed_orders(edges: &[(usize, usize)], need: &[i32]) -> Vec<u8> {
    let mut left = need.to_vec();
    let mut ord = vec![1u8; edges.len()];
    let mut order: Vec<usize> = (0..edges.len()).collect();
    order.sort_by_key(|&k| std::cmp::Reverse(left[edges[k].0].min(left[edges[k].1])));
    for k in order {
        let (a, b) = edges[k];
        let extra = left[a].min(left[b]).clamp(0, 2);
        left[a] -= extra;
        left[b] -= extra;
        ord[k] = 1 + extra as u8;
    }
    ord
}

/// Builds a laid-out drawing from elements, charges, hydrogens and bonds.
pub(crate) fn build_doc(el: &[String], q: &[i32], bonds: &[(usize, usize, u8)]) -> Doc {
    let n = el.len();
    let mut d = Doc::default();
    let mut placed = vec![false; n];
    let mut adj = vec![vec![]; n];
    for &(a, b, _) in bonds {
        adj[a].push(b);
        adj[b].push(a);
    }
    let mut pos = vec![eframe::egui::Vec2::ZERO; n];
    let mut x0 = 0.;
    // Breadth-first placement, then Clean Up for the final geometry.
    let mut tmp = Doc::default();
    for s in 0..n {
        if placed[s] {
            continue;
        }
        placed[s] = true;
        pos[s] = eframe::egui::vec2(x0, 0.);
        tmp.add(pos[s], "C");
        let mut queue = vec![s];
        let mut qi = 0;
        while qi < queue.len() {
            let a = queue[qi];
            qi += 1;
            for &b in &adj[a] {
                if !placed[b] {
                    placed[b] = true;
                    let p = tmp.extend(pos[a]);
                    pos[b] = p;
                    tmp.add(p, "C");
                    queue.push(b)
                }
            }
        }
        x0 = tmp.bounds().1.x + 3. * L;
    }
    for i in 0..n {
        let k = d.add(pos[i], &el[i]);
        d.atoms[k].q = q[i];
    }
    for &(a, b, o) in bonds {
        d.link(a, b, o)
    }
    let _ = d.cleanup(&[]);
    d
}

/// Structure from a standard InChI (Edit ▸ Paste Special ▸ InChI).
pub fn parse(text: &str) -> Res<Doc> {
    let t = text.trim();
    let body = t
        .strip_prefix("InChI=1S/")
        .or_else(|| t.strip_prefix("InChI=1/"))
        .ok_or("Expected text starting with InChI=1S/")?;
    // Bare protons: "InChI=1S/p+1" (R8-5).
    if let Some(n) = body.strip_prefix("p+").and_then(|x| x.parse::<usize>().ok()) {
        if !(1..=8).contains(&n) {
            return Err("Bad protonation layer".into());
        }
        let mut d = Doc::default();
        for k in 0..n {
            let a = d.add(eframe::egui::vec2(k as f32 * 2. * L, 0.), "H");
            d.atoms[a].q = 1
        }
        return Ok(d);
    }
    let mut layers = body.split('/');
    let formula = layers.next().filter(|f| !f.is_empty()).ok_or("Missing formula")?;
    let mut comps = vec![];
    // Per-component target layers, checked when the structure is rebuilt.
    let mut target = check::Targets::default();
    let mut total = 0usize;
    for f in formula.split('.') {
        let (k, atoms) = parse_formula(f)?;
        let bare = f.trim_start_matches(|c: char| c.is_ascii_digit());
        for _ in 0..k.min(MAX_ATOMS) {
            target.formula.push(bare.to_string())
        }
        total = k.saturating_mul(atoms.len().max(1)).saturating_add(total);
        if total > MAX_ATOMS {
            return Err("Too many atoms in the InChI".into());
        }
        for _ in 0..k {
            comps.push(atoms.clone())
        }
    }
    let mut parsed: Vec<Parsed> = comps
        .into_iter()
        .map(|el| Parsed {
            h: vec![0; el.len()],
            q: vec![0; el.len()],
            el,
            bonds: vec![],
            groups: vec![],
        })
        .collect();
    // Expand "2*" multipliers in per-component layers.
    let split = |s: &str| -> Vec<String> {
        let mut out = vec![];
        for item in s.split(';') {
            match item.split_once('*') {
                Some((k, rest)) if k.chars().all(|c| c.is_ascii_digit()) && !k.is_empty() => {
                    // No layer lists more components than atoms exist.
                    for _ in 0..k.parse::<usize>().unwrap_or(1).min(MAX_ATOMS) {
                        out.push(rest.to_string())
                    }
                }
                _ => out.push(item.to_string()),
            }
        }
        out
    };
    let mut protons = 0;
    let mut charges: Vec<(usize, i32)> = vec![];
    let mut tet: Vec<String> = vec![];
    let mut dbl: Vec<String> = vec![];
    let mut mflags: Vec<String> = vec![];
    // Isotopic layer (R7-2): per-component items, then exchangeable D/T.
    let mut iso: Option<Vec<String>> = None;
    let mut iso_h = String::new();
    for l in layers {
        let (tag, rest) = l.split_at(1.min(l.len()));
        if iso.is_some() && tag == "h" {
            iso_h = rest.to_string();
            continue;
        }
        match tag {
            "c" => {
                target.c = split(rest);
                for (k, s) in split(rest).iter().enumerate() {
                    let p = parsed.get_mut(k).ok_or("More connection tables than components")?;
                    parse_connections(s, &mut p.bonds)?;
                    if p.bonds.iter().any(|&(a, b)| a >= p.el.len() || b >= p.el.len() || a == b) {
                        return Err("Connection layer does not match the formula".into());
                    }
                }
            }
            "h" => {
                target.h = split(rest);
                for (k, s) in split(rest).iter().enumerate() {
                    let p = parsed.get_mut(k).ok_or("More hydrogen layers than components")?;
                    parse_hydrogens(s, p)?;
                }
            }
            "q" => {
                target.q = split(rest);
                for (k, s) in split(rest).iter().enumerate() {
                    if s.is_empty() {
                        continue;
                    }
                    let v: i32 = s.parse().map_err(|_| "Bad charge")?;
                    if !(-8..=8).contains(&v) {
                        return Err("Charge out of range".into());
                    }
                    charges.push((k, v));
                }
            }
            "p" => protons = rest.parse::<i32>().map_err(|_| "Bad protonation layer")?,
            "b" => {
                dbl = split(rest);
                target.b = dbl.clone()
            }
            "t" => tet = split(rest),
            "m" => mflags = rest.split('.').map(str::to_string).collect(),
            "i" => iso = Some(split(rest)),
            "s" | "f" | "r" => {}
            _ => return Err(format!("Unknown InChI layer /{tag}")),
        }
    }
    // Mobile hydrogens go to endpoints where the bond orders work out.
    // First choice (R8-5): per component, the tautomer, charge sites and
    // removed or added protons whose own InChI layers are the ones given,
    // so the structure reads back to the same InChI. When no such choice
    // is found, the first bond-order solution and the generic proton rule.
    let charge_of = |k: usize| charges.iter().filter(|c| c.0 == k).map(|c| c.1).sum::<i32>();
    let verified = check::choose(&mut parsed, &charge_of, &target, protons);
    let mut el = vec![];
    let mut q = vec![];
    let mut bonds = vec![];
    let mut offsets = vec![];
    let mut ords = vec![];
    let was_verified = verified.is_some();
    match verified {
        Some(found) => ords = found,
        None => {
            for (k, p) in parsed.iter_mut().enumerate() {
                ords.push(solve_component(p, charge_of(k))?)
            }
        }
    }
    for (p, ord) in parsed.iter().zip(&ords) {
        let off = el.len();
        offsets.push(off);
        el.extend(p.el.iter().cloned());
        q.extend(p.q.iter().copied());
        for (k, &(a, b)) in p.bonds.iter().enumerate() {
            bonds.push((a + off, b + off, ord[k]))
        }
    }
    if !was_verified {
        apply_protons(&mut parsed, &mut q, &offsets, protons);
    }
    // Pentavalent nitrogen (nitro, N-oxide) is drawn charge-separated.
    for a in 0..el.len() {
        if el[a] != "N" || q[a] != 0 {
            continue;
        }
        let total: i32 = bonds.iter().filter(|b| b.0 == a || b.1 == a).map(|b| b.2 as i32).sum();
        let pc = offsets.iter().rposition(|&o| o <= a).unwrap_or(0);
        if total + parsed[pc].h[a - offsets[pc]] != 5 {
            continue;
        }
        if let Some(b) = bonds.iter_mut().find(|b| {
            b.2 == 2 && (b.0 == a || b.1 == a) && el[b.0 + b.1 - a] == "O"
        }) {
            let o = b.0 + b.1 - a;
            b.2 = 1;
            q[a] = 1;
            q[o] = -1;
        }
    }
    let mut d = build_doc(&el, &q, &bonds);
    // Hydrogen counts that the valence rules would not infer.
    for (pi, p) in parsed.iter().enumerate() {
        for i in 0..p.el.len() {
            let a = offsets[pi] + i;
            // A hydrogen atom with hydrogens (H2) gets them as atoms.
            if p.el[i] == "H" && p.h[i] > 0 {
                for k in 0..p.h[i].min(1) {
                    let at = d.atoms[a].p + eframe::egui::vec2((k + 1) as f32 * L, 0.);
                    let b = d.add(at, "H");
                    d.link(a, b, 1)
                }
                continue;
            }
            let v = d.valences()[a];
            if d.hydrogens(a, v) != p.h[i] {
                d.atoms[a].fixed_h = Some(p.h[i].max(0) as u8)
            }
        }
    }
    if let Some(items) = &iso {
        apply_isotopes(&mut d, &offsets, items, &iso_h);
    }
    apply_stereo(&mut d, &offsets, &dbl, &tet, &mflags)?;
    Ok(d)
}

/// Applies the `/i` layer: mass shifts ("1+1") and isotopic hydrogens
/// ("1D", "2T2"), drawn as explicit 2H/3H atoms, then exchangeable
/// deuterium or tritium ("/i/hD2") on heteroatoms that carry hydrogens.
fn apply_isotopes(d: &mut Doc, offsets: &[usize], items: &[String], exchangeable: &str) {
    let heavy = d.atoms.len();
    let add_h = |d: &mut Doc, a: usize, mass: u16, k: usize| {
        for _ in 0..k {
            let v = d.valences()[a];
            let h = d.hydrogens(a, v);
            if h <= 0 {
                return;
            }
            let p = d.extend(d.atoms[a].p);
            let j = d.add(p, "H");
            d.atoms[j].isotope = mass;
            d.bonds.push(Bond(a, j, 1));
            d.atoms[a].fixed_h = Some((h - 1) as u8);
        }
    };
    let count = |s: &str| -> usize { if s.is_empty() { 1 } else { s.parse().unwrap_or(0) } };
    for (k, layer) in items.iter().enumerate() {
        let Some(&off) = offsets.get(k) else { break };
        for item in layer.split(',').filter(|x| !x.is_empty()) {
            let digits: String = item.chars().take_while(char::is_ascii_digit).collect();
            let Ok(n) = digits.parse::<usize>() else { continue };
            let a = off + n - 1;
            if n == 0 || a >= heavy {
                continue;
            }
            let mut rest = &item[digits.len()..];
            if rest.starts_with(['+', '-']) {
                let end = rest[1..].find(|c: char| !c.is_ascii_digit()).map_or(rest.len(), |e| e + 1);
                if let Ok(shift) = rest[..end].parse::<i32>() {
                    d.atoms[a].isotope = (nominal_mass(&d.atoms[a].e) + shift).max(1) as u16;
                }
                rest = &rest[end..];
            }
            for (tag, mass) in [('T', 3u16), ('D', 2u16)] {
                if let Some(pos) = rest.find(tag) {
                    let num: String = rest[pos + 1..].chars().take_while(char::is_ascii_digit).collect();
                    add_h(d, a, mass, count(&num));
                }
            }
        }
    }
    for (tag, mass) in [('T', 3u16), ('D', 2u16)] {
        let Some(pos) = exchangeable.find(tag) else { continue };
        let num: String = exchangeable[pos + 1..].chars().take_while(char::is_ascii_digit).collect();
        let mut left = count(&num);
        for a in 0..heavy {
            while left > 0 && matches!(d.atoms[a].e.as_str(), "O" | "N" | "S") {
                let v = d.valences()[a];
                if d.hydrogens(a, v) <= 0 {
                    break;
                }
                add_h(d, a, mass, 1);
                left -= 1;
            }
        }
    }
}

/// Atoms that can carry a charge of sign `v`, most likely first.
fn charge_sites(p: &Parsed, v: i32) -> Vec<usize> {
    let deg = |i: usize| p.bonds.iter().filter(|b| b.0 == i || b.1 == i).count() as i32;
    let mut c: Vec<(u8, usize)> = vec![];
    for i in 0..p.el.len() {
        let total = deg(i) + p.h[i];
        let e = p.el[i].as_str();
        let rank = if v > 0 {
            match (e, total) {
                ("N" | "P", 4) => 0,
                ("N", 3) => 1,
                ("O" | "S", 3) => 2,
                // Sulfoxonium (R8-5).
                ("S" | "Se", 4) => 2,
                ("O" | "S", 2) => 3,
                ("Li" | "Na" | "K" | "Rb" | "Cs" | "Ag" | "Mg" | "Ca" | "Zn" | "Fe" | "Cu", 0) => 0,
                ("C", 3) => 5,
                _ => continue,
            }
        } else {
            match (e, total) {
                ("O" | "S", 1) => 0,
                ("F" | "Cl" | "Br" | "I", 0) => 0,
                ("N", 2) => 1,
                ("C", 3) => 3,
                ("B" | "Al", 4) => 1,
                ("P" | "As" | "Sb", 6) | ("Si", 5) => 1,
                ("C" | "N", 1) => 2,
                _ => continue,
            }
        };
        c.push((rank, i))
    }
    c.sort();
    c.into_iter().map(|x| x.1).collect()
}

/// Charges, mobile hydrogens and bond orders of one component.
fn solve_component(p: &mut Parsed, charge: i32) -> Res<Vec<u8>> {
    if p.el.len() == 1 && p.bonds.is_empty() {
        p.q[0] = charge;
        return Ok(vec![]);
    }
    let sites = if charge == 0 { vec![] } else { charge_sites(p, charge) };
    let mut relaxed = false;
    let unit = charge.signum();
    let count = charge.unsigned_abs() as usize;
    // Charge placements: the first `count` sites, then each site alone.
    let mut options: Vec<Vec<usize>> = vec![];
    if count == 0 {
        options.push(vec![])
    } else if sites.len() >= count {
        options.push(sites[..count].to_vec());
        if count == 1 {
            for &s in &sites[1..] {
                options.push(vec![s])
            }
        }
    }
    let groups = std::mem::take(&mut p.groups);
    // Exact valences first; a second pass leaves valences open where no
    // exact assignment exists.
    loop {
        for opt in &options {
            for &a in opt {
                p.q[a] += unit
            }
            let mut budget = 3000;
            if let Some(ord) = place_mobile(p, &groups, 0, &mut budget, relaxed) {
                return Ok(ord);
            }
            for &a in opt {
                p.q[a] -= unit
            }
        }
        if relaxed {
            break;
        }
        relaxed = true;
    }
    Err(if groups.is_empty() {
        "Could not assign bond orders for this InChI".into()
    } else {
        "Could not place the mobile hydrogens of this InChI".into()
    })
}

/// Distributes the hydrogens of mobile groups `k..` (amine and ring N
/// first, O and S last) until the bond orders work out.
fn place_mobile(
    p: &mut Parsed,
    groups: &[(i32, Vec<usize>)],
    k: usize,
    budget: &mut u32,
    relaxed: bool,
) -> Option<Vec<u8>> {
    let mut out = None;
    place_mobile_each(p, groups, k, budget, relaxed, 1, &mut |_, o| {
        out = Some(o);
        true
    });
    out
}

/// Every placement of the mobile hydrogens of groups `k..` that has bond
/// orders, in the order [`place_mobile`] tries them, until `visit` returns
/// true (then this returns true).
fn place_mobile_each(
    p: &mut Parsed,
    groups: &[(i32, Vec<usize>)],
    k: usize,
    budget: &mut u32,
    relaxed: bool,
    alts: usize,
    visit: &mut dyn FnMut(&Parsed, Vec<u8>) -> bool,
) -> bool {
    if k == groups.len() {
        if *budget == 0 {
            return false;
        }
        *budget -= 1;
        let q: &Parsed = p;
        return bond_orders_each(q, relaxed, alts, &mut |o| visit(q, o));
    }
    let (count, atoms) = &groups[k];
    let n = atoms.len();
    let mut ways: Vec<Vec<i32>> = vec![vec![]];
    for _ in 0..n {
        let mut next = vec![];
        for w in &ways {
            let used: i32 = w.iter().sum();
            for x in 0..=2.min(count - used) {
                let mut v = w.clone();
                v.push(x);
                next.push(v)
            }
        }
        ways = next;
        if ways.len() > 20_000 {
            return false;
        }
    }
    let deg = |i: usize| p.bonds.iter().filter(|b| b.0 == i || b.1 == i).count();
    let cost = |w: &Vec<i32>| -> i32 {
        w.iter()
            .zip(atoms)
            .map(|(&x, &a)| {
                if x == 0 || p.el[a] == "N" && deg(a) == 1 {
                    0
                } else if p.el[a] == "N" {
                    x
                } else {
                    3 * x
                }
            })
            .sum()
    };
    let mut ways: Vec<Vec<i32>> = ways.into_iter().filter(|w| w.iter().sum::<i32>() == *count).collect();
    ways.sort_by_key(|w| cost(w));
    for w in ways {
        for (j, &a) in atoms.iter().enumerate() {
            p.h[a] += w[j]
        }
        let stop = place_mobile_each(p, groups, k + 1, budget, relaxed, alts, visit);
        for (j, &a) in atoms.iter().enumerate() {
            p.h[a] -= w[j]
        }
        if stop {
            return true;
        }
        if *budget == 0 {
            return false;
        }
    }
    false
}

fn apply_protons(parsed: &mut [Parsed], q: &mut [i32], offsets: &[usize], protons: i32) {
    let mut left = protons;
    // Acids first (OH on a carbon or sulfur with a double bond), then any
    // heteroatom or halide hydrogen; protons go to amine nitrogen.
    for pass in 0..2 {
        for (pi, p) in parsed.iter_mut().enumerate() {
            for i in 0..p.el.len() {
                let deg = p.bonds.iter().filter(|b| b.0 == i || b.1 == i).count();
                let halide = matches!(p.el[i].as_str(), "F" | "Cl" | "Br" | "I") && deg == 0;
                if left < 0 && (hetero(&p.el[i]) || halide) && p.h[i] > 0 && p.q[i] == 0 && deg <= 1 {
                    let acid = pass == 1 || halide || p.groups.is_empty() && p.el[i] != "N";
                    if acid {
                        p.h[i] -= 1;
                        p.q[i] = -1;
                        q[offsets[pi] + i] = -1;
                        left += 1
                    }
                } else if left > 0 && pass == 1 && p.el[i] == "N" && p.q[i] == 0 {
                    p.h[i] += 1;
                    p.q[i] = 1;
                    q[offsets[pi] + i] = 1;
                    left -= 1
                }
            }
        }
    }
}

fn apply_stereo(d: &mut Doc, offsets: &[usize], dbl: &[String], tet: &[String], mflags: &[String]) -> Res<()> {
    let parse_item = |s: &str| -> Option<(Vec<usize>, char)> {
        let sign = s.chars().last()?;
        let nums = &s[..s.len() - 1];
        let v: Option<Vec<usize>> = nums.split('-').map(|x| x.parse::<usize>().ok().map(|v| v - 1)).collect();
        Some((v?, sign))
    };
    // Canonical numbers of the parsed structure are the atom order.
    let comp_of = |k: usize| offsets.get(k).copied();
    for (k, s) in dbl.iter().enumerate() {
        let Some(off) = comp_of(k) else { continue };
        for item in s.split(',').filter(|x| !x.is_empty()) {
            let Some((v, sign)) = parse_item(item) else { continue };
            if v.len() != 2 {
                continue;
            }
            set_double(d, off + v[0], off + v[1], sign == '+');
        }
    }
    for (k, s) in tet.iter().enumerate() {
        let Some(off) = comp_of(k) else { continue };
        let inverted = mflags.get(k).is_some_and(|m| m == "1") || mflags.len() == 1 && mflags[0] == "1" && k > 0;
        for item in s.split(',').filter(|x| !x.is_empty()) {
            let Some((v, sign)) = parse_item(item) else { continue };
            if v.len() != 1 || !matches!(sign, '+' | '-') {
                continue;
            }
            let want_minus = (sign == '-') ^ inverted;
            set_centre(d, off + v[0], want_minus);
        }
    }
    Ok(())
}

/// Wedges a bond at centre `a` so that its InChI parity is as requested.
fn set_centre(d: &mut Doc, a: usize, want_minus: bool) {
    let nbs: Vec<usize> = d.bonds.iter().filter(|b| b.0 == a || b.1 == a).map(|b| b.0 + b.1 - a).collect();
    // Numbering inside the component equals atom order.
    let mut order: Vec<Option<usize>> = {
        let mut v = nbs.clone();
        v.sort_by_key(|&j| std::cmp::Reverse(j));
        v.into_iter().map(Some).collect()
    };
    if order.len() == 3 {
        order.push(None)
    }
    // Prefer a bond to a non-ring, non-stereo neighbour.
    let Some(k) = d
        .bonds
        .iter()
        .position(|b| (b.0 == a || b.1 == a) && b.2 == 1)
    else {
        return;
    };
    let other = d.bonds[k].0 + d.bonds[k].1 - a;
    d.bonds[k] = Bond(a, other, 4);
    if let Some(r) = handedness(d, a, &order) {
        let minus = !r;
        if minus != want_minus {
            d.bonds[k].2 = 5
        }
    }
}

/// Reflects one side of a double bond when its cis/trans arrangement
/// (by highest-numbered neighbours) is not the requested one.
fn set_double(d: &mut Doc, x: usize, y: usize, trans: bool) {
    let nb = |e: usize, other: usize| -> Option<usize> {
        d.bonds
            .iter()
            .filter(|b| (b.0 == e || b.1 == e) && b.0 + b.1 - e != other)
            .map(|b| b.0 + b.1 - e)
            .max()
    };
    let (Some(tx), Some(ty)) = (nb(x, y), nb(y, x)) else { return };
    let axis = d.atoms[y].p - d.atoms[x].p;
    let side = |e: usize, t: usize| {
        let v = d.atoms[t].p - d.atoms[e].p;
        axis.x * v.y - axis.y * v.x
    };
    let is_trans = side(x, tx) * side(y, ty) < 0.;
    if is_trans != trans {
        reflect_side(d, x, y);
    }
}

/// Mirrors the atoms on the `y` side of bond x–y across the bond axis
/// (inverting the double bond geometry). False when x–y is in a ring.
pub(crate) fn reflect_side(d: &mut Doc, x: usize, y: usize) -> bool {
    let mut side_atoms = vec![y];
    let mut k = 0;
    while k < side_atoms.len() {
        let a = side_atoms[k];
        for b in &d.bonds {
            if b.0 != a && b.1 != a {
                continue;
            }
            let j = b.0 + b.1 - a;
            if j == x && a == y {
                continue;
            }
            if j == x {
                return false;
            }
            if !side_atoms.contains(&j) {
                side_atoms.push(j)
            }
        }
        k += 1
    }
    let p0 = d.atoms[x].p;
    let u = (d.atoms[y].p - p0).normalized();
    for &a in &side_atoms {
        let v = d.atoms[a].p - p0;
        let along = u * v.dot(u);
        d.atoms[a].p = p0 + along * 2. - v;
    }
    true
}

/// A structure from SMILES with the given CIP descriptors drawn in.
#[cfg(test)]
pub(crate) fn stereo_doc(smi: &str, centres: &[(usize, char)], bonds: &[(usize, usize, char)]) -> Doc {
    let mut d = Doc::from_smiles(smi).unwrap();
    for &(a, want) in centres {
        let k = d
            .bonds
            .iter()
            .position(|b| (b.0 == a || b.1 == a) && b.2 == 1 && !centres.iter().any(|c| c.0 == b.0 + b.1 - a))
            .or_else(|| d.bonds.iter().position(|b| (b.0 == a || b.1 == a) && b.2 == 1))
            .unwrap();
        let other = d.bonds[k].0 + d.bonds[k].1 - a;
        d.bonds[k] = Bond(a, other, 4);
        let got = |d: &Doc| d.stereo().centres.iter().find(|c| c.0 == a).and_then(|c| c.1);
        if got(&d) != Some(want) {
            d.bonds[k].2 = 5
        }
        assert_eq!(got(&d), Some(want), "{smi} atom {a}");
    }
    for &(x, y, want) in bonds {
        let k = d.find(x, y).unwrap();
        let got = |d: &Doc| d.stereo().bonds.iter().find(|b| b.0 == k).map(|b| b.1);
        if got(&d) != Some(want) {
            reflect_side(&mut d, x, y);
        }
        assert_eq!(got(&d), Some(want), "{smi} bond {x}-{y}");
    }
    d
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn sha256_vectors() {
        let hex = |b: [u8; 32]| b.iter().map(|x| format!("{x:02x}")).collect::<String>();
        assert_eq!(
            hex(sha256(b"")),
            "e3b0c44298fc1c149afbf4c8996fb92427ae41e4649b934ca495991b7852b855"
        );
        assert_eq!(
            hex(sha256(b"abc")),
            "ba7816bf8f01cfea414140de5dae2223b00361a396177a9cb410ff61f20015ad"
        );
    }

    #[test]
    fn keys_of_known_inchis() {
        for (i, k) in [
            ("InChI=1S/C2H6O/c1-2-3/h3H,2H2,1H3", "LFQSCWFLJHTTHZ-UHFFFAOYSA-N"),
            (
                "InChI=1S/C9H8O4/c1-6(10)13-8-5-3-2-4-7(8)9(11)12/h2-5H,1H3,(H,11,12)",
                "BSYNRYMUTXBXSQ-UHFFFAOYSA-N",
            ),
            ("InChI=1S/CH4/h1H4", "VNWKTOKETHGBQD-UHFFFAOYSA-N"),
            ("InChI=1S/C8H18/c1-3-5-7-8-6-4-2/h3-8H2,1-2H3", "TVMXDCGIABBOFY-UHFFFAOYSA-N"),
            (
                "InChI=1S/C3H7NO2/c1-2(4)3(5)6/h2H,4H2,1H3,(H,5,6)/t2-/m0/s1",
                "QNAYBMKLOCPYGJ-REOHCLBHSA-N",
            ),
            ("InChI=1S/C4H8/c1-3-4-2/h3-4H,1-2H3/b4-3+", "IAQRGUVFOMOMEM-ONEGZZNKSA-N"),
            ("InChI=1S/H3N/h1H3/p+1", "QGZKDVFQNNGYKY-UHFFFAOYSA-O"),
        ] {
            assert_eq!(inchikey(i).unwrap(), k, "{i}");
        }
    }

    /// Reference InChIs (generated with the IUPAC library) for structures
    /// covering acids, amides, azoles, purines, salts and ring systems.
    const REFERENCE: &[(&str, &str)] = &[
        ("CCO", "InChI=1S/C2H6O/c1-2-3/h3H,2H2,1H3"),
        ("CC(=O)Oc1ccccc1C(O)=O", "InChI=1S/C9H8O4/c1-6(10)13-8-5-3-2-4-7(8)9(11)12/h2-5H,1H3,(H,11,12)"),
        ("c1ccccc1", "InChI=1S/C6H6/c1-2-4-6-5-3-1/h1-6H"),
        ("CC(O)=O", "InChI=1S/C2H4O2/c1-2(3)4/h1H3,(H,3,4)"),
        ("CN1C=NC2=C1C(=O)N(C)C(=O)N2C", "InChI=1S/C8H10N4O2/c1-10-4-9-6-5(10)7(13)12(3)8(14)11(6)2/h4H,1-3H3"),
        ("Cc1ccccc1", "InChI=1S/C7H8/c1-7-5-3-2-4-6-7/h2-6H,1H3"),
        ("c1ccncc1", "InChI=1S/C5H5N/c1-2-4-6-5-3-1/h1-5H"),
        ("C1CCCCC1", "InChI=1S/C6H12/c1-2-4-6-5-3-1/h1-6H2"),
        ("CC(C)=O", "InChI=1S/C3H6O/c1-3(2)4/h1-2H3"),
        ("c1ccc2ccccc2c1", "InChI=1S/C10H8/c1-2-6-10-8-4-3-7-9(10)5-1/h1-8H"),
        ("NCC(O)=O", "InChI=1S/C2H5NO2/c3-1-2(4)5/h1,3H2,(H,4,5)"),
        ("NC(N)=O", "InChI=1S/CH4N2O/c2-1(3)4/h(H4,2,3,4)"),
        ("CC(=O)Nc1ccc(O)cc1", "InChI=1S/C8H9NO2/c1-6(10)9-7-2-4-8(11)5-3-7/h2-5,11H,1H3,(H,9,10)"),
        ("CC(C)Cc1ccc(cc1)C(C)C(O)=O", "InChI=1S/C13H18O2/c1-9(2)8-11-4-6-12(7-5-11)10(3)13(14)15/h4-7,9-10H,8H2,1-3H3,(H,14,15)"),
        ("Oc1ccccc1", "InChI=1S/C6H6O/c7-6-4-2-1-3-5-6/h1-5,7H"),
        ("CCC(C)O", "InChI=1S/C4H10O/c1-3-4(2)5/h4-5H,3H2,1-2H3"),
        ("CC(N)C(O)=O", "InChI=1S/C3H7NO2/c1-2(4)3(5)6/h2H,4H2,1H3,(H,5,6)"),
        ("C=C(C)CC", "InChI=1S/C5H10/c1-4-5(2)3/h2,4H2,1,3H3"),
        ("C=CC", "InChI=1S/C3H6/c1-3-2/h3H,1H2,2H3"),
        ("C=CCC", "InChI=1S/C4H8/c1-3-4-2/h3H,1,4H2,2H3"),
        ("CCOC(C)=O", "InChI=1S/C4H8O2/c1-3-6-4(2)5/h3H2,1-2H3"),
        ("CC(N)=O", "InChI=1S/C2H5NO/c1-2(3)4/h1H3,(H2,3,4)"),
        ("CNC(C)=O", "InChI=1S/C3H7NO/c1-3(5)4-2/h1-2H3,(H,4,5)"),
        ("Oc1ccccn1", "InChI=1S/C5H5NO/c7-5-3-1-2-4-6-5/h1-4H,(H,6,7)"),
        ("CS(O)(=O)=O", "InChI=1S/CH4O3S/c1-5(2,3)4/h1H3,(H,2,3,4)"),
        ("CP(O)(O)=O", "InChI=1S/CH5O3P/c1-5(2,3)4/h1H3,(H2,2,3,4)"),
        ("C[Si](C)(C)C", "InChI=1S/C4H12Si/c1-5(2,3)4/h1-4H3"),
        ("OB(O)c1ccccc1", "InChI=1S/C6H7BO2/c8-7(9)6-4-2-1-3-5-6/h1-5,8-9H"),
        ("Cc1ccc(cc1)S(N)(=O)=O", "InChI=1S/C7H9NO2S/c1-6-2-4-7(5-3-6)11(8,9)10/h2-5H,1H3,(H2,8,9,10)"),
        ("CCS", "InChI=1S/C2H6S/c1-2-3/h3H,2H2,1H3"),
        ("CSC", "InChI=1S/C2H6S/c1-3-2/h1-2H3"),
        ("CS(C)=O", "InChI=1S/C2H6OS/c1-4(2)3/h1-2H3"),
        ("c1ccc2ncccc2c1", "InChI=1S/C9H7N/c1-2-6-9-8(4-1)5-3-7-10-9/h1-7H"),
        ("C1CC2CCC1C2", "InChI=1S/C7H12/c1-2-7-4-3-6(1)5-7/h6-7H,1-5H2"),
        ("C1CCC2(CC1)CCCC2", "InChI=1S/C10H18/c1-2-6-10(7-3-1)8-4-5-9-10/h1-9H2"),
        ("CC(C)(C)c1ccc(O)cc1", "InChI=1S/C10H14O/c1-10(2,3)8-4-6-9(11)7-5-8/h4-7,11H,1-3H3"),
        ("ClC(Cl)Cl", "InChI=1S/CHCl3/c2-1(3)4/h1H"),
        ("OC(=O)c1ccccc1", "InChI=1S/C7H6O2/c8-7(9)6-4-2-1-3-5-6/h1-5H,(H,8,9)"),
        ("O=Cc1ccccc1", "InChI=1S/C7H6O/c8-6-7-4-2-1-3-5-7/h1-6H"),
        ("N#Cc1ccccc1", "InChI=1S/C7H5N/c8-6-7-4-2-1-3-5-7/h1-5H"),
        ("[O-][N+](=O)c1ccccc1", "InChI=1S/C6H5NO2/c8-7(9)6-4-2-1-3-5-6/h1-5H"),
        ("CCN(CC)CC", "InChI=1S/C6H15N/c1-4-7(5-2)6-3/h4-6H2,1-3H3"),
        ("C1COCCN1", "InChI=1S/C4H9NO/c1-3-6-4-2-5-1/h5H,1-4H2"),
        ("C1CCNCC1", "InChI=1S/C5H11N/c1-2-4-6-5-3-1/h6H,1-5H2"),
        ("NC(=N)N", "InChI=1S/CH5N3/c2-1(3)4/h(H5,2,3,4)"),
        ("CC(=O)C", "InChI=1S/C3H6O/c1-3(2)4/h1-2H3"),
        ("OCC(O)CO", "InChI=1S/C3H8O3/c4-1-3(6)2-5/h3-6H,1-2H2"),
        ("CC(C)(C)O", "InChI=1S/C4H10O/c1-4(2,3)5/h5H,1-3H3"),
        ("C1=CC=CC=C1C(=O)C2=CC=CC=C2", "InChI=1S/C13H10O/c14-13(11-7-3-1-4-8-11)12-9-5-2-6-10-12/h1-10H"),
        ("c1ccc2c(c1)ccc1ccccc12", "InChI=1S/C14H10/c1-3-7-13-11(5-1)9-10-12-6-2-4-8-14(12)13/h1-10H"),
        ("c1ccc2cc3ccccc3cc2c1", "InChI=1S/C14H10/c1-2-6-12-10-14-8-4-3-7-13(14)9-11(12)5-1/h1-10H"),
        ("CCCCCCCC", "InChI=1S/C8H18/c1-3-5-7-8-6-4-2/h3-8H2,1-2H3"),
        ("OC1CCCCC1", "InChI=1S/C6H12O/c7-6-4-2-1-3-5-6/h6-7H,1-5H2"),
        ("CC1=CC(=O)CC(C)(C)C1", "InChI=1S/C9H14O/c1-7-4-8(10)6-9(2,3)5-7/h4H,5-6H2,1-3H3"),
        ("COc1ccc(C=O)cc1O", "InChI=1S/C8H8O3/c1-11-8-3-2-6(5-9)4-7(8)10/h2-5,10H,1H3"),
        ("NCCc1ccc(O)c(O)c1", "InChI=1S/C8H11NO2/c9-4-3-6-1-2-7(10)8(11)5-6/h1-2,5,10-11H,3-4,9H2"),
        ("CC(C)NCC(O)COc1cccc2ccccc12", "InChI=1S/C16H21NO2/c1-12(2)17-10-14(18)11-19-16-9-5-7-13-6-3-4-8-15(13)16/h3-9,12,14,17-18H,10-11H2,1-2H3"),
        ("O=C1NC(=O)c2ccccc12", "InChI=1S/C8H5NO2/c10-7-5-3-1-2-4-6(5)8(11)9-7/h1-4H,(H,9,10,11)"),
        ("CC(=O)[O-].[Na+]", "InChI=1S/C2H4O2.Na/c1-2(3)4;/h1H3,(H,3,4);/q;+1/p-1"),
        ("C[N+](C)(C)C", "InChI=1S/C4H12N/c1-5(2,3)4/h1-4H3/q+1"),
        ("[NH4+]", "InChI=1S/H3N/h1H3/p+1"),
        ("c1ccc(cc1)-c1ccccc1", "InChI=1S/C12H10/c1-3-7-11(8-4-1)12-9-5-2-6-10-12/h1-10H"),
        ("O=C(O)CC(O)(CC(=O)O)C(=O)O", "InChI=1S/C6H8O7/c7-3(8)1-6(13,5(11)12)2-4(9)10/h13H,1-2H2,(H,7,8)(H,9,10)(H,11,12)"),
        ("CCN", "InChI=1S/C2H7N/c1-2-3/h2-3H2,1H3"),
        ("OCCO", "InChI=1S/C2H6O2/c3-1-2-4/h3-4H,1-2H2"),
        ("c1ccoc1", "InChI=1S/C4H4O/c1-2-4-5-3-1/h1-4H"),
        ("c1ccsc1", "InChI=1S/C4H4S/c1-2-4-5-3-1/h1-4H"),
        ("FC(F)(F)C(=O)O", "InChI=1S/C2HF3O2/c3-2(4,5)1(6)7/h(H,6,7)"),
        ("C#C", "InChI=1S/C2H2/c1-2/h1-2H"),
        ("CC#N", "InChI=1S/C2H3N/c1-2-3/h1H3"),
        ("C1CC1", "InChI=1S/C3H6/c1-2-3-1/h1-3H2"),
        ("C1=CNC=C1", "InChI=1S/C4H5N/c1-2-4-5-3-1/h1-5H"),
        ("C1=CN=CN1", "InChI=1S/C3H4N2/c1-2-5-3-4-1/h1-3H,(H,4,5)"),
        ("C1=CNN=C1", "InChI=1S/C3H4N2/c1-2-4-5-3-1/h1-3H,(H,4,5)"),
        ("O=C1C=CC=CN1", "InChI=1S/C5H5NO/c7-5-3-1-2-4-6-5/h1-4H,(H,6,7)"),
        ("C1=CC=C2C(=C1)C=CN2", "InChI=1S/C8H7N/c1-2-4-8-7(3-1)5-6-9-8/h1-6,9H"),
        ("C1=NC=C2NC=NC2=N1", "InChI=1S/C5H4N4/c1-4-5(8-2-6-1)9-3-7-4/h1-3H,(H,6,7,8,9)"),
        ("C1=NC=C2N=CNC2=N1", "InChI=1S/C5H4N4/c1-4-5(8-2-6-1)9-3-7-4/h1-3H,(H,6,7,8,9)"),
        ("Nc1ccccn1", "InChI=1S/C5H6N2/c6-5-3-1-2-4-7-5/h1-4H,(H2,6,7)"),
        ("O=C1C=CNC=C1", "InChI=1S/C5H5NO/c7-5-1-3-6-4-2-5/h1-4H,(H,6,7)"),
        ("CC(C)C", "InChI=1S/C4H10/c1-4(2)3/h4H,1-3H3"),
        ("CC(C)(C)C", "InChI=1S/C5H12/c1-5(2,3)4/h1-4H3"),
        ("C1CCC(CC1)C1CCCCC1", "InChI=1S/C12H22/c1-3-7-11(8-4-1)12-9-5-2-6-10-12/h11-12H,1-10H2"),
        ("C12C3C4C1C5C2C3C45", "InChI=1S/C8H8/c1-2-5-3(1)7-4(1)6(2)8(5)7/h1-8H"),
        ("C1C2CC3CC1CC(C2)C3", "InChI=1S/C10H16/c1-7-2-9-4-8(1)5-10(3-7)6-9/h7-10H,1-6H2"),
        ("CN(C)C(=O)c1ccccc1", "InChI=1S/C9H11NO/c1-10(2)9(11)8-6-4-3-5-7-8/h3-7H,1-2H3"),
        ("O=C(Nc1ccccc1)c1ccccc1", "InChI=1S/C13H11NO/c15-13(11-7-3-1-4-8-11)14-12-9-5-2-6-10-12/h1-10H,(H,14,15)"),
        ("CC(C)(C)OC(=O)NCC(=O)O", "InChI=1S/C7H13NO4/c1-7(2,3)12-6(11)8-4-5(9)10/h4H2,1-3H3,(H,8,11)(H,9,10)"),
        ("COC(=O)C1=C(C)NC(C)=C(C1c1ccccc1[N+](=O)[O-])C(=O)OC", "InChI=1S/C17H18N2O6/c1-9-13(16(20)24-3)15(14(10(2)18-9)17(21)25-4)11-7-5-6-8-12(11)19(22)23/h5-8,15,18H,1-4H3"),
        ("CN1CCC[CH]1c1cccnc1", "InChI=1S/C10H14N2/c1-12-7-3-5-10(12)9-4-2-6-11-8-9/h2,4,6,8,10H,3,5,7H2,1H3"),
        ("CC(=O)OCC[N+](C)(C)C", "InChI=1S/C7H16NO2/c1-7(9)10-6-5-8(2,3)4/h5-6H2,1-4H3/q+1"),
        ("OC(=O)CCCCC(=O)O", "InChI=1S/C6H10O4/c7-5(8)3-1-2-4-6(9)10/h1-4H2,(H,7,8)(H,9,10)"),
        ("NC(=O)c1cccnc1", "InChI=1S/C6H6N2O/c7-6(9)5-2-1-3-8-4-5/h1-4H,(H2,7,9)"),
        ("O=C1C=CC(=O)C=C1", "InChI=1S/C6H4O2/c7-5-1-2-6(8)4-3-5/h1-4H"),
        ("OC1=CC=C(O)C=C1", "InChI=1S/C6H6O2/c7-5-1-2-6(8)4-3-5/h1-4,7-8H"),
        ("CCOP(=O)(OCC)OCC", "InChI=1S/C6H15O4P/c1-4-8-11(7,9-5-2)10-6-3/h4-6H2,1-3H3"),
        ("CCOP(=O)(CC(=O)OCC)OCC", "InChI=1S/C8H17O5P/c1-4-11-8(9)7-14(10,12-5-2)13-6-3/h4-7H2,1-3H3"),
        ("O=S(=O)(Cl)c1ccccc1", "InChI=1S/C6H5ClO2S/c7-10(8,9)6-4-2-1-3-5-6/h1-5H"),
        ("CS(=O)(=O)Nc1ccccc1", "InChI=1S/C7H9NO2S/c1-11(9,10)8-7-5-3-2-4-6-7/h2-6,8H,1H3"),
        ("FC(F)(F)c1ccc(cc1)C#N", "InChI=1S/C8H4F3N/c9-8(10,11)7-3-1-6(5-12)2-4-7/h1-4H"),
        ("Clc1ccc(Cl)cc1", "InChI=1S/C6H4Cl2/c7-5-1-2-6(8)4-3-5/h1-4H"),
        ("Brc1ccccc1I", "InChI=1S/C6H4BrI/c7-5-3-1-2-4-6(5)8/h1-4H"),
        ("OC(=O)c1ccc(cc1)B(O)O", "InChI=1S/C7H7BO4/c9-7(10)5-1-3-6(4-2-5)8(11)12/h1-4,11-12H,(H,9,10)"),
        ("C[Si](C)(C)OCCO", "InChI=1S/C5H14O2Si/c1-8(2,3)7-5-4-6/h6H,4-5H2,1-3H3"),
        ("CC(C)(C)[Si](C)(C)Cl", "InChI=1S/C6H15ClSi/c1-6(2,3)8(4,5)7/h1-5H3"),
        ("c1ccc(cc1)P(c1ccccc1)c1ccccc1", "InChI=1S/C18H15P/c1-4-10-16(11-5-1)19(17-12-6-2-7-13-17)18-14-8-3-9-15-18/h1-15H"),
        ("O=P(c1ccccc1)(c1ccccc1)c1ccccc1", "InChI=1S/C18H15OP/c19-20(16-10-4-1-5-11-16,17-12-6-2-7-13-17)18-14-8-3-9-15-18/h1-15H"),
        ("CSSC", "InChI=1S/C2H6S2/c1-3-4-2/h1-2H3"),
        ("CCSCC", "InChI=1S/C4H10S/c1-3-5-4-2/h3-4H2,1-2H3"),
        ("CC(=S)N", "InChI=1S/C2H5NS/c1-2(3)4/h1H3,(H2,3,4)"),
        ("NC(=S)N", "InChI=1S/CH4N2S/c2-1(3)4/h(H4,2,3,4)"),
        ("CC(=O)NO", "InChI=1S/C2H5NO2/c1-2(4)3-5/h5H,1H3,(H,3,4)"),
        ("C1=CC=NN=C1", "InChI=1S/C4H4N2/c1-2-4-6-5-3-1/h1-4H"),
        ("c1cnc2ccccc2n1", "InChI=1S/C8H6N2/c1-2-4-8-7(3-1)9-5-6-10-8/h1-6H"),
        ("c1ccc2ncncc2c1", "InChI=1S/C8H6N2/c1-2-4-8-7(3-1)5-9-6-10-8/h1-6H"),
        ("c1ccc2occc2c1", "InChI=1S/C8H6O/c1-2-4-8-7(3-1)5-6-9-8/h1-6H"),
        ("c1ccc2sccc2c1", "InChI=1S/C8H6S/c1-2-4-8-7(3-1)5-6-9-8/h1-6H"),
        ("c1ccc2ocnc2c1", "InChI=1S/C7H5NO/c1-2-4-7-6(3-1)8-5-9-7/h1-5H"),
        ("c1ccc2scnc2c1", "InChI=1S/C7H5NS/c1-2-4-7-6(3-1)8-5-9-7/h1-5H"),
        ("c1cocn1", "InChI=1S/C3H3NO/c1-2-5-3-4-1/h1-3H"),
        ("c1cscn1", "InChI=1S/C3H3NS/c1-2-5-3-4-1/h1-3H"),
        ("c1conc1", "InChI=1S/C3H3NO/c1-2-4-5-3-1/h1-3H"),
        ("C1CCOC1", "InChI=1S/C4H8O/c1-2-4-5-3-1/h1-4H2"),
        ("C1CCSC1", "InChI=1S/C4H8S/c1-2-4-5-3-1/h1-4H2"),
        ("C1COCCO1", "InChI=1S/C4H8O2/c1-2-6-4-3-5-1/h1-4H2"),
        ("C1COCO1", "InChI=1S/C3H6O2/c1-2-5-3-4-1/h1-3H2"),
        ("C1CCNC1", "InChI=1S/C4H9N/c1-2-4-5-3-1/h5H,1-4H2"),
        ("C1CNCCN1", "InChI=1S/C4H10N2/c1-2-6-4-3-5-1/h5-6H,1-4H2"),
        ("C1CC2CCC1CC2", "InChI=1S/C8H14/c1-2-8-5-3-7(1)4-6-8/h7-8H,1-6H2"),
        ("C1CCC2CCCCC2C1", "InChI=1S/C10H18/c1-2-6-10-8-4-3-7-9(10)5-1/h9-10H,1-8H2"),
        ("C1CCc2ccccc2C1", "InChI=1S/C10H12/c1-2-6-10-8-4-3-7-9(10)5-1/h1-2,5-6H,3-4,7-8H2"),
        ("C1Cc2ccccc2C1", "InChI=1S/C9H10/c1-2-5-9-7-3-6-8(9)4-1/h1-2,4-5H,3,6-7H2"),
        ("OC(=O)C1CCCN1", "InChI=1S/C5H9NO2/c7-5(8)4-2-1-3-6-4/h4,6H,1-3H2,(H,7,8)"),
        ("CC(C)CC(N)C(=O)O", "InChI=1S/C6H13NO2/c1-4(2)3-5(7)6(8)9/h4-5H,3,7H2,1-2H3,(H,8,9)"),
        ("OCC1OC(O)C(O)C(O)C1O", "InChI=1S/C6H12O6/c7-1-2-3(8)4(9)5(10)6(11)12-2/h2-11H,1H2"),
        ("CN1C(=O)CN=C(c2ccccc2)c2cc(Cl)ccc21", "InChI=1S/C16H13ClN2O/c1-19-14-8-7-12(17)9-13(14)16(18-10-15(19)20)11-5-3-2-4-6-11/h2-9H,10H2,1H3"),
        ("CC(C)(C)NCC(O)c1ccc(O)c(CO)c1", "InChI=1S/C13H21NO3/c1-13(2,3)14-7-12(17)9-4-5-11(16)10(6-9)8-15/h4-6,12,14-17H,7-8H2,1-3H3"),
        ("COc1cc2c(cc1OC)C(Cc1ccc(OC)c(OC)c1)=NCC2", "InChI=1S/C20H23NO4/c1-22-17-6-5-13(10-18(17)23-2)9-16-15-12-20(25-4)19(24-3)11-14(15)7-8-21-16/h5-6,10-12H,7-9H2,1-4H3"),
        ("C1=CC=C2C=C3C=CC=CC3=CC2=C1", "InChI=1S/C14H10/c1-2-6-12-10-14-8-4-3-7-13(14)9-11(12)5-1/h1-10H"),
        ("C(=O)O", "InChI=1S/CH2O2/c2-1-3/h1H,(H,2,3)"),
        ("O", "InChI=1S/H2O/h1H2"),
        ("N", "InChI=1S/H3N/h1H3"),
        ("OO", "InChI=1S/H2O2/c1-2/h1-2H"),
        ("C=O", "InChI=1S/CH2O/c1-2/h1H2"),
        ("ClCl", "InChI=1S/Cl2/c1-2"),
        ("[Cl-].[Na+]", "InChI=1S/ClH.Na/h1H;/q;+1/p-1"),
        ("C[N+]1=CC=CC=C1", "InChI=1S/C6H8N/c1-7-5-3-2-4-6-7/h2-6H,1H3/q+1"),
        ("[O-]c1ccccc1", "InChI=1S/C6H6O/c7-6-4-2-1-3-5-6/h1-5,7H/p-1"),
        ("C[O-].[Na+]", "InChI=1S/CH3O.Na/c1-2;/h1H3;/q-1;+1"),
        ("OC(=O)C(=O)O", "InChI=1S/C2H2O4/c3-1(4)2(5)6/h(H,3,4)(H,5,6)"),
        ("C1=CC=C2C(=C1)NC1=CC=CC=C12", "InChI=1S/C12H9N/c1-3-7-11-9(5-1)10-6-2-4-8-12(10)13-11/h1-8,13H"),
        ("NC1=NC=NC2=C1N=CN2", "InChI=1S/C5H5N5/c6-4-3-5(9-1-7-3)10-2-8-4/h1-2H,(H3,6,7,8,9,10)"),
        ("C1=CC=C2C(=C1)C=NN2", "InChI=1S/C7H6N2/c1-2-4-7-6(3-1)5-8-9-7/h1-5H,(H,8,9)"),
        ("C1=CC=C2C(=C1)N=CN2", "InChI=1S/C7H6N2/c1-2-4-7-6(3-1)8-5-9-7/h1-5H,(H,8,9)"),
    ];

    #[test]
    fn matches_reference_inchis() {
        let mut bad = vec![];
        for (smi, want) in REFERENCE {
            let got = inchi(&Doc::from_smiles(smi).unwrap()).unwrap_or_else(|e| e);
            if got != *want {
                bad.push(format!("{smi}\n  got  {got}\n  want {want}"))
            }
        }
        assert!(bad.is_empty(), "{} mismatches:\n{}", bad.len(), bad.join("\n"));
    }

    #[test]
    fn stereo_layers_match_reference() {
        type Case<'a> = (&'a str, &'a [(usize, char)], &'a [(usize, usize, char)], &'a str);
        let cases: &[Case] = &[
            ("CC(N)C(O)=O", &[(1, 'S')], &[], "InChI=1S/C3H7NO2/c1-2(4)3(5)6/h2H,4H2,1H3,(H,5,6)/t2-/m0/s1"),
            ("CCC(C)O", &[(2, 'R')], &[], "InChI=1S/C4H10O/c1-3-4(2)5/h4-5H,3H2,1-2H3/t4-/m1/s1"),
            ("CCC(C)O", &[(2, 'S')], &[], "InChI=1S/C4H10O/c1-3-4(2)5/h4-5H,3H2,1-2H3/t4-/m0/s1"),
            ("OC(C(O)C(O)=O)C(O)=O", &[(1, 'S'), (2, 'S')], &[], "InChI=1S/C4H6O6/c5-1(3(7)8)2(6)4(9)10/h1-2,5-6H,(H,7,8)(H,9,10)/t1-,2-/m0/s1"),
            ("OC(C(O)C(O)=O)C(O)=O", &[(1, 'R'), (2, 'S')], &[], "InChI=1S/C4H6O6/c5-1(3(7)8)2(6)4(9)10/h1-2,5-6H,(H,7,8)(H,9,10)/t1-,2+"),
            ("CCC(C)(N)C(O)=O", &[(2, 'S')], &[], "InChI=1S/C5H11NO2/c1-3-5(2,6)4(7)8/h3,6H2,1-2H3,(H,7,8)/t5-/m0/s1"),
            ("CCC(C)(N)C(O)=O", &[(2, 'R')], &[], "InChI=1S/C5H11NO2/c1-3-5(2,6)4(7)8/h3,6H2,1-2H3,(H,7,8)/t5-/m1/s1"),
            ("CC=CC", &[], &[(1, 2, 'E')], "InChI=1S/C4H8/c1-3-4-2/h3-4H,1-2H3/b4-3+"),
            ("CC=CC", &[], &[(1, 2, 'Z')], "InChI=1S/C4H8/c1-3-4-2/h3-4H,1-2H3/b4-3-"),
            ("CC=C(C)C(O)=O", &[], &[(1, 2, 'E')], "InChI=1S/C5H8O2/c1-3-4(2)5(6)7/h3H,1-2H3,(H,6,7)/b4-3+"),
            ("CC=C(C)C(O)=O", &[], &[(1, 2, 'Z')], "InChI=1S/C5H8O2/c1-3-4(2)5(6)7/h3H,1-2H3,(H,6,7)/b4-3-"),
            ("CC1CCCCC1C", &[(1, 'S'), (6, 'S')], &[], "InChI=1S/C8H16/c1-7-5-3-4-6-8(7)2/h7-8H,3-6H2,1-2H3/t7-,8-/m0/s1"),
            ("CC1CCCCC1C", &[(1, 'R'), (6, 'S')], &[], "InChI=1S/C8H16/c1-7-5-3-4-6-8(7)2/h7-8H,3-6H2,1-2H3/t7-,8+"),
            ("OC(=O)C1CCCN1", &[(3, 'S')], &[], "InChI=1S/C5H9NO2/c7-5(8)4-2-1-3-6-4/h4,6H,1-3H2,(H,7,8)/t4-/m0/s1"),
            ("CC(C)C1CCC(C)CC1O", &[(3, 'S'), (6, 'R'), (9, 'R')], &[], "InChI=1S/C10H20O/c1-7(2)9-5-4-8(3)6-10(9)11/h7-11H,4-6H2,1-3H3/t8-,9+,10-/m1/s1"),
            ("CNC(C)C(O)c1ccccc1", &[(2, 'S'), (4, 'R')], &[], "InChI=1S/C10H15NO/c1-8(11-2)10(12)9-6-4-3-5-7-9/h3-8,10-12H,1-2H3/t8-,10-/m0/s1"),
            ("C(=Cc1ccccc1)c1ccccc1", &[], &[(0, 1, 'E')], "InChI=1S/C14H12/c1-3-7-13(8-4-1)11-12-14-9-5-2-6-10-14/h1-12H/b12-11+"),
            ("ClC=CBr", &[], &[(1, 2, 'Z')], "InChI=1S/C2H2BrCl/c3-1-2-4/h1-2H/b2-1-"),
            ("CC=CC(=O)O", &[], &[(1, 2, 'E')], "InChI=1S/C4H6O2/c1-2-3-4(5)6/h2-3H,1H3,(H,5,6)/b3-2+"),
            ("CCC(C)C(N)C(O)=O", &[(2, 'S'), (4, 'S')], &[], "InChI=1S/C6H13NO2/c1-3-4(2)5(7)6(8)9/h4-5H,3,7H2,1-2H3,(H,8,9)/t4-,5-/m0/s1"),
        ];
        let mut bad = vec![];
        for (smi, c, b, want) in cases {
            let d = stereo_doc(smi, c, b);
            let got = inchi(&d).unwrap();
            if got != *want {
                bad.push(format!("{smi} {c:?} {b:?}\n  got  {got}\n  want {want}"))
            }
        }
        assert!(bad.is_empty(), "{} mismatches:\n{}", bad.len(), bad.join("\n"));
    }

    #[test]
    fn parse_round_trips() {
        let d = parse("InChI=1S/C2H6O/c1-2-3/h3H,2H2,1H3").unwrap();
        assert_eq!(d.analyze().formula(), "C2H6O");
        let mut bad = vec![];
        let stereo = [
            "InChI=1S/C3H7NO2/c1-2(4)3(5)6/h2H,4H2,1H3,(H,5,6)/t2-/m0/s1",
            "InChI=1S/C4H10O/c1-3-4(2)5/h4-5H,3H2,1-2H3/t4-/m1/s1",
            "InChI=1S/C4H6O6/c5-1(3(7)8)2(6)4(9)10/h1-2,5-6H,(H,7,8)(H,9,10)/t1-,2+",
            "InChI=1S/C5H11NO2/c1-3-5(2,6)4(7)8/h3,6H2,1-2H3,(H,7,8)/t5-/m1/s1",
            "InChI=1S/C4H8/c1-3-4-2/h3-4H,1-2H3/b4-3-",
            "InChI=1S/C5H8O2/c1-3-4(2)5(6)7/h3H,1-2H3,(H,6,7)/b4-3+",
            "InChI=1S/C10H20O/c1-7(2)9-5-4-8(3)6-10(9)11/h7-11H,4-6H2,1-3H3/t8-,9+,10-/m1/s1",
        ];
        for want in REFERENCE.iter().map(|r| r.1).chain(stereo) {
            let got = parse(want).and_then(|d| inchi(&d));
            if got.as_deref() != Ok(want) {
                bad.push(format!("{want}\n  got {got:?}"))
            }
        }
        assert!(bad.is_empty(), "{} mismatches:\n{}", bad.len(), bad.join("\n"));
        assert!(parse("InChI=1S/C2H6O/c1-2-9").is_err());
        assert!(parse("not an inchi").is_err());
    }
}
