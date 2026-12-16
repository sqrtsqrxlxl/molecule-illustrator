//! Query structures: atom and bond query attributes stored on the drawing,
//! their on-canvas annotations, SMARTS export, a SMARTS-subset parser and a
//! substructure search that highlights matches in the drawing.
use crate::{
    editor::{Editor, Tool},
    files::Result,
    model::*,
    render::Mark,
};
use eframe::egui::*;
use emath::Vec2 as V;
use serde::{Deserialize, Serialize};
use std::collections::{HashMap, HashSet};

// ---------------------------------------------------------------------------
// Stored query attributes
// ---------------------------------------------------------------------------

/// Generic atom types (A, Q, X) that replace the element of a query atom.
#[derive(Clone, Copy, Default, PartialEq, Eq, Serialize, Deserialize, Debug)]
pub enum Generic {
    #[default]
    Element,
    /// A: any atom except hydrogen.
    Any,
    /// Q: any heteroatom (not C, not H).
    Hetero,
    /// X: any halogen.
    Halogen,
}
#[derive(Clone, Copy, PartialEq, Eq, Serialize, Deserialize, Debug)]
pub enum Count {
    Exactly(u8),
    UpTo(u8),
}
#[derive(Clone, Copy, PartialEq, Eq, Serialize, Deserialize, Debug)]
pub enum RingQ {
    /// Not in any ring.
    Chain,
    /// In at least one ring.
    Ring,
    /// Exactly this many ring bonds.
    Bonds(u8),
}
#[derive(Clone, Default, PartialEq, Eq, Serialize, Deserialize, Debug)]
#[serde(default)]
pub struct AtomQuery {
    pub generic: Generic,
    /// Element list such as [C,N,O]; empty means the atom's own element.
    pub list: Vec<String>,
    /// Interpret `list` as a NOT list.
    pub not: bool,
    pub substituents: Option<Count>,
    pub ring: Option<RingQ>,
    pub ring_size: Option<u8>,
    pub unsaturated: Option<bool>,
    pub hydrogens: Option<u8>,
    pub aromatic: Option<bool>,
    /// Translation (R4-5, `crate::query_ext`).
    #[serde(skip_serializing_if = "Option::is_none")]
    pub translation: Option<crate::query_ext::Translation>,
    /// Isotopic abundance (R4-5).
    #[serde(skip_serializing_if = "Option::is_none")]
    pub abundance: Option<crate::query_ext::Abundance>,
    /// Abnormal valence allowed / not allowed (R4-5).
    #[serde(skip_serializing_if = "Option::is_none")]
    pub abnormal_valence: Option<bool>,
    /// Named generic (Reaxys AH, ARY, G*…) replacing the element (R4-5).
    #[serde(skip_serializing_if = "String::is_empty")]
    pub name: String,
}
impl AtomQuery {
    pub fn is_empty(&self) -> bool {
        *self == Self::default()
    }
    pub fn valid(&self) -> bool {
        self.list.len() <= 16
            && self.list.iter().all(|s| atomic_number(s).is_some())
            && !matches!(self.substituents, Some(Count::Exactly(n) | Count::UpTo(n)) if n > 12)
            && !matches!(self.ring, Some(RingQ::Bonds(n)) if n > 12)
            && self.ring_size.is_none_or(|n| (3..=40).contains(&n))
            && self.hydrogens.is_none_or(|n| n <= 9)
            && self.name.chars().count() <= 24
    }
    /// Copy every attribute that differs between `old` and `new` onto `self`,
    /// so a menu edit on a mixed selection only changes the edited attribute.
    pub fn apply_diff(&mut self, old: &Self, new: &Self) {
        if old.generic != new.generic || old.list != new.list || old.not != new.not || old.name != new.name {
            self.generic = new.generic;
            self.list = new.list.clone();
            self.not = new.not;
            self.name = new.name.clone();
        }
        if old.translation != new.translation {
            self.translation = new.translation
        }
        if old.abundance != new.abundance {
            self.abundance = new.abundance
        }
        if old.abnormal_valence != new.abnormal_valence {
            self.abnormal_valence = new.abnormal_valence
        }
        if old.substituents != new.substituents {
            self.substituents = new.substituents
        }
        if old.ring != new.ring {
            self.ring = new.ring
        }
        if old.ring_size != new.ring_size {
            self.ring_size = new.ring_size
        }
        if old.unsaturated != new.unsaturated {
            self.unsaturated = new.unsaturated
        }
        if old.hydrogens != new.hydrogens {
            self.hydrogens = new.hydrogens
        }
        if old.aromatic != new.aromatic {
            self.aromatic = new.aromatic
        }
    }
}
pub fn atomic_number(sym: &str) -> Option<u8> {
    ELEMENTS
        .iter()
        .find(|e| e.0 == sym && e.1 > 0)
        .map(|e| e.1 as u8)
}
/// Parse a user-typed element list such as "C, N o" into canonical symbols.
pub fn parse_list(text: &str) -> Result<Vec<String>> {
    let mut out: Vec<String> = vec![];
    for raw in text
        .split(|c: char| c == ',' || c.is_whitespace())
        .filter(|s| !s.is_empty())
    {
        let mut s: String = raw.chars().take(1).flat_map(char::to_uppercase).collect();
        s.extend(raw.chars().skip(1).flat_map(char::to_lowercase));
        if atomic_number(&s).is_none() {
            return Err(format!("Unknown element {raw}"));
        }
        if !out.contains(&s) {
            out.push(s)
        }
    }
    if out.is_empty() || out.len() > 12 {
        return Err("Enter 1–12 element symbols, e.g. C,N,O".into());
    }
    Ok(out)
}

// Query bond kinds are encoded in the bond kind byte as 20 + 4·type + topology.
pub const BOND_TYPES: [&str; 8] = [
    "Single", "Double", "Triple", "Any", "S/D", "S/A", "D/A", "Aromatic",
];
pub const TOPOLOGY: [&str; 3] = ["Any", "Ring", "Chain"];
/// True when the drawing carries atom or bond query features, which name,
/// property and spectrum estimates cannot interpret.
pub fn has_query(d: &Doc) -> bool {
    d.atoms.iter().any(|a| a.query.is_some() || a.free_sites.is_some())
        || d.bonds.iter().any(|b| is_query_bond(b.2))
}

// ---------------------------------------------------------------------------
// Free sites and substituent counts (Free Site tool, FREE_SITE / UPTO_SITE /
// EXACT_SITE hotkey commands) (WP-I)
// ---------------------------------------------------------------------------

/// Free Site tool step: a click raises `*0`…`*9`, Alt+click lowers it and
/// below `*0` removes the query.
pub fn step_free_sites(a: &mut Atom, delta: i32) {
    a.free_sites = match (a.free_sites, delta > 0) {
        (None, true) => Some(0),
        (Some(n), true) => Some((n + 1).min(9)),
        (None | Some(0), false) => None,
        (Some(n), false) => Some(n - 1),
    }
}
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum SiteKind {
    Free,
    UpTo,
    Exact,
}
/// A free-site / substituent hotkey command: a step (`+`, `-`) or a value.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct SiteCmd {
    pub kind: SiteKind,
    pub step: i8,
    pub value: Option<u8>,
}
impl SiteCmd {
    /// FREE_SITE / UPTO_SITE / EXACT_SITE with value `+`, `-`, empty (`+`) or
    /// a count (0–9 free sites, 0–12 substituents).
    pub fn parse(command: &str, value: &str) -> Option<Self> {
        let kind = match command {
            "FREE_SITE" => SiteKind::Free,
            "UPTO_SITE" => SiteKind::UpTo,
            "EXACT_SITE" => SiteKind::Exact,
            _ => return None,
        };
        let max = if kind == SiteKind::Free { 9 } else { 12 };
        let (step, value) = match value.trim() {
            "+" | "" => (1, None),
            "-" => (-1, None),
            v => (0, Some(v.parse::<u8>().ok().filter(|n| *n <= max)?)),
        };
        Some(Self { kind, step, value })
    }
    pub fn describe(&self) -> String {
        let what = match self.kind {
            SiteKind::Free => "free sites",
            SiteKind::UpTo => "substituents (up to)",
            SiteKind::Exact => "substituents (exactly)",
        };
        match (self.value, self.step) {
            (Some(n), _) => format!("Set {what} to {n}"),
            (None, s) if s < 0 => format!("Lower {what}"),
            _ => format!("Raise {what}"),
        }
    }
}
/// Applies a site command to atom `i`.
pub fn apply_site(d: &mut Doc, i: usize, cmd: SiteCmd) {
    let degree = d.bonds.iter().filter(|b| b.0 == i || b.1 == i).count() as u8;
    let a = &mut d.atoms[i];
    if cmd.kind == SiteKind::Free {
        match cmd.value {
            Some(n) => a.free_sites = Some(n.min(9)),
            None => step_free_sites(a, cmd.step as i32),
        }
        return;
    }
    let mut q = a.query.as_deref().cloned().unwrap_or_default();
    let cur = match q.substituents {
        Some(Count::Exactly(n) | Count::UpTo(n)) => Some(n),
        None => None,
    };
    let new = match (cmd.value, cmd.step) {
        (Some(n), _) => Some(n),
        (None, s) if s > 0 => Some(cur.map_or(degree, |n| n + 1).min(12)),
        (None, _) => cur.and_then(|n| n.checked_sub(1)),
    };
    q.substituents = new.map(|n| {
        if cmd.kind == SiteKind::Exact {
            Count::Exactly(n)
        } else {
            Count::UpTo(n)
        }
    });
    a.query = (!q.is_empty()).then(|| Box::new(q));
}
pub fn is_query_bond(k: u8) -> bool {
    (20..=50).contains(&k) && (k - 20) % 4 != 3
}
/// (type index into BOND_TYPES, topology index into TOPOLOGY)
pub fn decode(k: u8) -> (u8, u8) {
    if is_query_bond(k) {
        ((k - 20) / 4, (k - 20) % 4)
    } else if (1..=3).contains(&k) {
        (k - 1, 0)
    } else {
        (0, 0)
    }
}
pub fn encode(t: u8, topo: u8) -> u8 {
    if topo == 0 && t < 3 {
        t + 1
    } else {
        20 + 4 * t.min(7) + topo.min(2)
    }
}
/// Bond order used for valence and implicit hydrogens.
pub fn nominal(k: u8) -> i32 {
    match decode(k).0 {
        1 | 6 => 2,
        2 => 3,
        _ => 1,
    }
}

// ---------------------------------------------------------------------------
// Display
// ---------------------------------------------------------------------------

const TEAL: Color32 = Color32::from_rgb(0, 117, 115);
/// True when the atom label is replaced by a list or a generic symbol.
pub fn relabeled(a: &Atom) -> bool {
    a.query
        .as_ref()
        .is_some_and(|q| !q.list.is_empty() || q.generic != Generic::Element || !q.name.is_empty())
}
pub fn label(a: &Atom) -> String {
    match a.query.as_deref() {
        Some(q) if !q.list.is_empty() => {
            format!("{}[{}]", if q.not { "NOT " } else { "" }, q.list.join(","))
        }
        Some(q) if !q.name.is_empty() => q.name.clone(),
        Some(q) if q.generic != Generic::Element => match q.generic {
            Generic::Any => "A",
            Generic::Hetero => "Q",
            _ => "X",
        }
        .into(),
        _ => a.e.clone(),
    }
}
/// Fraction of the label size to trim from bonds that meet this atom.
pub fn trim(a: &Atom) -> f32 {
    if relabeled(a) {
        let n = label(a).chars().count();
        if n <= 1 {
            0.55
        } else {
            (0.78 + 0.1 * (n as f32 - 2.)).min(1.2)
        }
    } else if a.e.len() > 1 {
        0.78
    } else {
        0.55
    }
}
pub fn bond_lines(a: V, b: V, k: u8, spacing: f32) -> Vec<Mark> {
    let n = (b - a).normalized().rot90();
    let line = |o: f32| Mark::Line(a + n * o, b + n * o);
    match decode(k).0 {
        1 => vec![line(-spacing / 2.), line(spacing / 2.)],
        2 => vec![line(-spacing), line(0.), line(spacing)],
        7 => {
            let mut v = vec![line(-spacing / 2.)];
            let d = b - a;
            for i in 0..6 {
                let x = a + d * (i as f32 / 6. + 1. / 24.) + n * (spacing / 2.);
                v.push(Mark::Line(x, x + d / 12.))
            }
            v
        }
        _ => vec![line(0.)],
    }
}
pub fn bond_note(k: u8) -> String {
    let (t, topo) = decode(k);
    let mut s = String::new();
    if (3..=6).contains(&t) {
        s += BOND_TYPES[t as usize]
    }
    if topo > 0 {
        if !s.is_empty() {
            s += " "
        }
        s += ["", "Rg", "Ch"][topo as usize]
    }
    s
}
pub fn atom_note(q: &AtomQuery) -> String {
    let mut v = vec![];
    match q.substituents {
        Some(Count::Exactly(n)) => v.push(format!("s{n}")),
        Some(Count::UpTo(n)) => v.push(format!("s≤{n}")),
        None => {}
    }
    match q.ring {
        Some(RingQ::Chain) => v.push("Ch".into()),
        Some(RingQ::Ring) => v.push("Rg".into()),
        Some(RingQ::Bonds(n)) => v.push(format!("rb{n}")),
        None => {}
    }
    if let Some(n) = q.ring_size {
        v.push(format!("r{n}"))
    }
    match q.unsaturated {
        Some(true) => v.push("u".into()),
        Some(false) => v.push("sat".into()),
        None => {}
    }
    if let Some(n) = q.hydrogens {
        v.push(format!("H{n}"))
    }
    match q.aromatic {
        Some(true) => v.push("ar".into()),
        Some(false) => v.push("al".into()),
        None => {}
    }
    v.extend(crate::query_ext::atom_note(q));
    v.join(" ")
}
/// Annotation marks for query bonds and query atom properties.
pub fn marks(d: &Doc) -> Vec<Mark> {
    let mut out = vec![];
    let scale = d.style.label / 18.;
    for (bi, &Bond(i, j, k)) in d.bonds.iter().enumerate() {
        let note = bond_note(k);
        // Show Query Indicator off for this bond (R4-5).
        if note.is_empty() || d.meta(bi).query_shown == Some(false) {
            continue;
        }
        let (a, b) = (d.atoms[i].p, d.atoms[j].p);
        let mut n = (b - a).normalized().rot90();
        if n.y > 0. || (n.y == 0. && n.x < 0.) {
            n = -n
        }
        out.push(Mark::Text((a + b) * 0.5 + n * 12., note, 10., TEAL))
    }
    for a in &d.atoms {
        if (a.query.is_some() || a.free_sites.is_some()) && a.query_shown != Some(false) {
            let mut note = a.query.as_deref().map(atom_note).unwrap_or_default();
            if let Some(n) = a.free_sites {
                if !note.is_empty() {
                    note += " "
                }
                note += &format!("*{n}")
            }
            if !note.is_empty() {
                out.push(Mark::Text(
                    a.p + vec2(0., 20. * scale),
                    note,
                    10. * scale,
                    TEAL,
                ))
            }
        }
    }
    // WP-I: enhanced stereo labels, stereo flags, alternative group titles
    // and Show Stereochemistry indicators kept with the drawing.
    out.extend(crate::enhanced::marks(d));
    out.extend(crate::brackets::marks(d));
    out.extend(crate::stereo::doc_marks(d));
    // R4-5: link nodes and reaction-centre indicators.
    out.extend(crate::query_ext::marks(d));
    out
}

// ---------------------------------------------------------------------------
// Target perception: rings, aromaticity, hydrogens
// ---------------------------------------------------------------------------

pub struct Target {
    pub z: Vec<u8>,
    pub q: Vec<i32>,
    pub iso: Vec<u16>,
    pub adj: Vec<Vec<(usize, usize)>>,
    pub order: Vec<u8>,
    pub arom_bond: Vec<bool>,
    pub ring_bond: Vec<bool>,
    pub arom: Vec<bool>,
    pub implicit_h: Vec<u32>,
    pub total_h: Vec<u32>,
    pub valence: Vec<u32>,
    pub ring_count: Vec<u32>,
    pub ring_sizes: Vec<Vec<u32>>,
    pub rings: Vec<Vec<usize>>,
}
impl Target {
    pub fn new(d: &Doc) -> Self {
        let n = d.atoms.len();
        let vals = d.valences();
        let mut adj = vec![vec![]; n];
        let mut order = vec![];
        for (k, &Bond(a, b, kind)) in d.bonds.iter().enumerate() {
            adj[a].push((b, k));
            adj[b].push((a, k));
            order.push(match kind {
                1..=3 => kind,
                k if is_query_bond(k) => nominal(k) as u8,
                _ => 1,
            });
        }
        let z: Vec<u8> = d
            .atoms
            .iter()
            .map(|a| element(&a.e).map_or(0, |i| ELEMENTS[i].1 as u8))
            .collect();
        let implicit_h: Vec<u32> = (0..n)
            .map(|i| {
                if z[i] == 0 || relabeled(&d.atoms[i]) {
                    0
                } else {
                    d.hydrogens(i, vals[i]).max(0) as u32
                }
            })
            .collect();
        let total_h = (0..n)
            .map(|i| implicit_h[i] + adj[i].iter().filter(|(j, _)| z[*j] == 1).count() as u32)
            .collect();
        let valence = (0..n)
            .map(|i| implicit_h[i] + adj[i].iter().map(|&(_, k)| order[k] as u32).sum::<u32>())
            .collect();
        // Smallest cycle through each ring bond; the union approximates the SSSR.
        let mut ring_bond = vec![false; d.bonds.len()];
        let mut rings: Vec<Vec<usize>> = vec![];
        let mut keys = HashSet::new();
        for (k, b) in d.bonds.iter().enumerate() {
            let (s, t) = (b.0, b.1);
            let mut prev = vec![usize::MAX; n];
            prev[s] = s;
            let mut queue = std::collections::VecDeque::from([s]);
            while let Some(x) = queue.pop_front() {
                if x == t {
                    break;
                }
                for &(y, e) in &adj[x] {
                    if e != k && prev[y] == usize::MAX {
                        prev[y] = x;
                        queue.push_back(y)
                    }
                }
            }
            if prev[t] == usize::MAX {
                continue;
            }
            ring_bond[k] = true;
            let mut cycle = vec![t];
            let mut x = t;
            while x != s {
                x = prev[x];
                cycle.push(x)
            }
            let mut key = cycle.clone();
            key.sort_unstable();
            if keys.insert(key) {
                rings.push(cycle)
            }
        }
        let mut ring_count = vec![0; n];
        let mut ring_sizes = vec![vec![]; n];
        for r in &rings {
            for &i in r {
                ring_count[i] += 1;
                if !ring_sizes[i].contains(&(r.len() as u32)) {
                    ring_sizes[i].push(r.len() as u32)
                }
            }
        }
        let mut t = Target {
            z,
            q: d.atoms.iter().map(|a| a.q).collect(),
            iso: d.atoms.iter().map(|a| a.isotope).collect(),
            adj,
            order,
            arom_bond: vec![false; d.bonds.len()],
            ring_bond,
            arom: vec![false; n],
            implicit_h,
            total_h,
            valence,
            ring_count,
            ring_sizes,
            rings,
        };
        t.perceive_aromaticity();
        t
    }
    pub fn bond(&self, a: usize, b: usize) -> Option<usize> {
        self.adj[a].iter().find(|x| x.0 == b).map(|x| x.1)
    }
    /// Hückel 4n+2 rule on each 5–7 membered ring of a Kekulé structure.
    fn perceive_aromaticity(&mut self) {
        let mut aromatic_rings = vec![];
        for r in &self.rings {
            let m = r.len();
            if !(5..=7).contains(&m) {
                continue;
            }
            let ring_bonds: Vec<usize> = (0..m)
                .filter_map(|k| self.bond(r[k], r[(k + 1) % m]))
                .collect();
            if ring_bonds.len() != m {
                continue;
            }
            let mut electrons = 0;
            let mut ok = true;
            for k in 0..m {
                let x = r[k];
                let inside = [ring_bonds[(k + m - 1) % m], ring_bonds[k]];
                if self.adj[x].iter().any(|&(_, e)| self.order[e] == 3) {
                    ok = false;
                    break;
                }
                if inside.iter().any(|&e| self.order[e] == 2) {
                    electrons += 1;
                    continue;
                }
                if let Some(&(y, e)) = self.adj[x]
                    .iter()
                    .find(|&&(_, e)| self.order[e] == 2 && !inside.contains(&e))
                {
                    if self.ring_bond[e] {
                        electrons += 1 // shared with a fused ring
                    } else if !matches!(self.z[y], 7 | 8 | 16) {
                        ok = false;
                        break;
                    }
                    continue;
                }
                let conn = self.adj[x].len() as u32 + self.implicit_h[x];
                electrons += match (self.z[x], self.q[x], conn) {
                    (7 | 15, 0, 3) | (8 | 16 | 34, 0, 2) | (6, -1, _) => 2,
                    (6, 1, _) | (5, 0, 3) => 0,
                    _ => {
                        ok = false;
                        break;
                    }
                };
            }
            if ok && electrons % 4 == 2 {
                aromatic_rings.push((r.clone(), ring_bonds))
            }
        }
        for (atoms, bonds) in aromatic_rings {
            for i in atoms {
                self.arom[i] = true
            }
            for e in bonds {
                self.arom_bond[e] = true
            }
        }
    }
}

// ---------------------------------------------------------------------------
// SMARTS expressions and parser
// ---------------------------------------------------------------------------

#[derive(Clone, Debug, PartialEq)]
pub enum AExpr {
    True,
    Elem(u8, Option<bool>),
    Arom(bool),
    Degree(u32),
    Conn(u32),
    TotalH(u32),
    ImplicitH(u32),
    Valence(u32),
    Charge(i32),
    Isotope(u16),
    RingCount(Option<u32>),
    RingSize(Option<u32>),
    RingConn(Option<u32>),
    Recursive(Box<Pattern>),
    Not(Box<AExpr>),
    And(Vec<AExpr>),
    Or(Vec<AExpr>),
}
#[derive(Clone, Debug, PartialEq)]
pub enum BExpr {
    /// No bond symbol: single or aromatic.
    Implicit,
    Single,
    Double,
    Triple,
    Aromatic,
    Any,
    Ring,
    Not(Box<BExpr>),
    And(Vec<BExpr>),
    Or(Vec<BExpr>),
}
#[derive(Clone, Debug, PartialEq, Default)]
pub struct Pattern {
    pub atoms: Vec<AExpr>,
    pub bonds: Vec<(usize, usize, BExpr)>,
}
trait Logic: Sized {
    fn not(x: Self) -> Self;
    fn and(v: Vec<Self>) -> Self;
    fn or(v: Vec<Self>) -> Self;
}
impl Logic for AExpr {
    fn not(x: Self) -> Self {
        Self::Not(Box::new(x))
    }
    fn and(v: Vec<Self>) -> Self {
        Self::And(v)
    }
    fn or(v: Vec<Self>) -> Self {
        Self::Or(v)
    }
}
impl Logic for BExpr {
    fn not(x: Self) -> Self {
        Self::Not(Box::new(x))
    }
    fn and(v: Vec<Self>) -> Self {
        Self::And(v)
    }
    fn or(v: Vec<Self>) -> Self {
        Self::Or(v)
    }
}
struct Cur {
    s: Vec<char>,
    i: usize,
}
impl Cur {
    fn new(s: &[char]) -> Self {
        Self {
            s: s.to_vec(),
            i: 0,
        }
    }
    fn peek(&self) -> Option<char> {
        self.s.get(self.i).copied()
    }
    fn bump(&mut self) -> Option<char> {
        let c = self.peek();
        self.i += usize::from(c.is_some());
        c
    }
    fn eat(&mut self, c: char) -> bool {
        let hit = self.peek() == Some(c);
        self.i += usize::from(hit);
        hit
    }
    fn num(&mut self) -> Option<u32> {
        let start = self.i;
        while self.i - start < 4 && self.peek().is_some_and(|c| c.is_ascii_digit()) {
            self.i += 1
        }
        (self.i > start).then(|| {
            self.s[start..self.i]
                .iter()
                .collect::<String>()
                .parse()
                .unwrap()
        })
    }
}
type Prim<'a, T> = &'a dyn Fn(&mut Cur) -> Result<T>;
fn fold<T>(mut v: Vec<T>, f: fn(Vec<T>) -> T) -> T {
    if v.len() == 1 {
        v.pop().unwrap()
    } else {
        f(v)
    }
}
fn low<T: Logic>(c: &mut Cur, p: Prim<T>) -> Result<T> {
    let mut v = vec![mid(c, p)?];
    while c.eat(';') {
        v.push(mid(c, p)?)
    }
    Ok(fold(v, T::and))
}
fn mid<T: Logic>(c: &mut Cur, p: Prim<T>) -> Result<T> {
    let mut v = vec![high(c, p)?];
    while c.eat(',') {
        v.push(high(c, p)?)
    }
    Ok(fold(v, T::or))
}
fn high<T: Logic>(c: &mut Cur, p: Prim<T>) -> Result<T> {
    let mut v = vec![unary(c, p)?];
    loop {
        if c.eat('&') || c.peek().is_some_and(|ch| ch != ',' && ch != ';') {
            v.push(unary(c, p)?)
        } else {
            break;
        }
    }
    Ok(fold(v, T::and))
}
fn unary<T: Logic>(c: &mut Cur, p: Prim<T>) -> Result<T> {
    if c.eat('!') {
        Ok(T::not(unary(c, p)?))
    } else {
        p(c)
    }
}
fn bond_prim(c: &mut Cur) -> Result<BExpr> {
    Ok(match c.bump() {
        Some('-' | '/' | '\\') => BExpr::Single,
        Some('=') => BExpr::Double,
        Some('#') => BExpr::Triple,
        Some(':') => BExpr::Aromatic,
        Some('~') => BExpr::Any,
        Some('@') => BExpr::Ring,
        Some(ch) => return Err(format!("Unexpected bond symbol {ch}")),
        None => return Err("Incomplete bond expression".into()),
    })
}
/// Element symbol starting at the cursor: a two-letter symbol wins when valid.
fn element_at(c: &mut Cur, first: char) -> Option<AExpr> {
    if first.is_ascii_uppercase() {
        if let Some(second) = c.peek().filter(char::is_ascii_lowercase) {
            if let Some(z) = atomic_number(&format!("{first}{second}")) {
                c.i += 1;
                return Some(AExpr::Elem(z, Some(false)));
            }
        }
        atomic_number(&first.to_string()).map(|z| AExpr::Elem(z, Some(false)))
    } else {
        if matches!((first, c.peek()), ('s', Some('e')) | ('a', Some('s'))) {
            let second = c.bump().unwrap();
            let sym = format!("{}{second}", first.to_ascii_uppercase());
            return atomic_number(&sym).map(|z| AExpr::Elem(z, Some(true)));
        }
        matches!(first, 'b' | 'c' | 'n' | 'o' | 'p' | 's')
            .then(|| atomic_number(&first.to_ascii_uppercase().to_string()))
            .flatten()
            .map(|z| AExpr::Elem(z, Some(true)))
    }
}
fn atom_prim(c: &mut Cur, depth: usize) -> Result<AExpr> {
    use AExpr::*;
    let ch = c.bump().ok_or("Empty atom expression")?;
    // Two-letter elements take precedence over one-letter primitives (e.g. Hg, Rb).
    if ch.is_ascii_uppercase() && c.peek().is_some_and(|x| x.is_ascii_lowercase()) {
        let save = c.i;
        if let Some(e @ Elem(..)) = element_at(c, ch) {
            if c.i > save {
                return Ok(e);
            }
        }
        c.i = save
    }
    Ok(match ch {
        '*' => True,
        '$' => {
            if !c.eat('(') {
                return Err("Expected ( after $".into());
            }
            let start = c.i;
            let mut level = 1;
            while level > 0 {
                match c.bump() {
                    Some('(') => level += 1,
                    Some(')') => level -= 1,
                    Some(_) => {}
                    None => return Err("Unclosed recursive SMARTS".into()),
                }
            }
            let inner: String = c.s[start..c.i - 1].iter().collect();
            Recursive(Box::new(parse_at(&inner, depth + 1)?))
        }
        '#' => {
            let z = c.num().ok_or("Expected atomic number after #")?;
            if !(1..=118).contains(&z) {
                return Err("Atomic number outside 1–118".into());
            }
            Elem(z as u8, None)
        }
        '0'..='9' => {
            c.i -= 1;
            let m = c.num().unwrap();
            Isotope(u16::try_from(m).map_err(|_| "Invalid isotope")?)
        }
        '+' | '-' => {
            let sign = if ch == '+' { 1 } else { -1 };
            let amount = match c.num() {
                Some(n) => n as i32,
                None => {
                    let mut n = 1;
                    while c.eat(ch) {
                        n += 1
                    }
                    n
                }
            };
            if amount > 8 {
                return Err("Charge outside ±8".into());
            }
            Charge(sign * amount)
        }
        '@' => {
            c.eat('@');
            True
        }
        ':' => {
            c.num().ok_or("Expected atom map number")?;
            True
        }
        'D' => Degree(c.num().unwrap_or(1)),
        'X' => Conn(c.num().unwrap_or(1)),
        'H' => TotalH(c.num().unwrap_or(1)),
        'h' => ImplicitH(c.num().unwrap_or(1)),
        'v' => Valence(c.num().unwrap_or(1)),
        'R' => RingCount(c.num()),
        'r' => RingSize(c.num()),
        'x' => RingConn(c.num()),
        'a' if c.peek() != Some('s') => Arom(true),
        'A' => Arom(false),
        _ => element_at(c, ch).ok_or_else(|| format!("Unsupported SMARTS primitive {ch}"))?,
    })
}
fn bracket(content: &str, depth: usize) -> Result<AExpr> {
    // [H], [2H], [H+] denote a hydrogen atom rather than an H count.
    let digits = content.chars().take_while(char::is_ascii_digit).count();
    let rest = &content[digits..];
    let content = if rest == "H"
        || rest.starts_with("H+")
        || rest.starts_with("H-")
        || rest.starts_with("H:")
    {
        format!("{}#1{}", &content[..digits], &rest[1..])
    } else {
        content.to_string()
    };
    let chars: Vec<char> = content.chars().collect();
    let mut c = Cur::new(&chars);
    let e = low(&mut c, &|c: &mut Cur| atom_prim(c, depth))?;
    if c.peek().is_some() {
        return Err("Unexpected character in bracket atom".into());
    }
    Ok(e)
}
pub fn parse_smarts(s: &str) -> Result<Pattern> {
    parse_at(s, 0)
}
fn parse_at(s: &str, depth: usize) -> Result<Pattern> {
    let s = s.trim();
    if depth > 4 {
        return Err("Recursive SMARTS nested too deeply".into());
    }
    if s.is_empty() || !s.is_ascii() || s.len() > 2048 {
        return Err("Enter a short ASCII SMARTS pattern".into());
    }
    if s.contains('>') {
        return Err("Reaction SMARTS is not supported".into());
    }
    let c: Vec<char> = s.chars().collect();
    let mut p = Pattern::default();
    let mut cur: Option<usize> = None;
    let mut stack = vec![];
    let mut rings: HashMap<u32, (usize, Option<BExpr>)> = HashMap::new();
    let mut pending: Option<BExpr> = None;
    let mut i = 0;
    while i < c.len() {
        let ch = c[i];
        let mut atom = None;
        match ch {
            '(' => {
                if pending.is_some() {
                    return Err("Bond before branch".into());
                }
                stack.push(cur.ok_or("Branch before atom")?);
                i += 1
            }
            ')' => {
                if pending.is_some() {
                    return Err("Dangling bond in branch".into());
                }
                cur = Some(stack.pop().ok_or("Unexpected )")?);
                i += 1
            }
            '.' => {
                if pending.is_some() || cur.is_none() || !stack.is_empty() {
                    return Err("Misplaced .".into());
                }
                cur = None;
                i += 1
            }
            '-' | '=' | '#' | ':' | '~' | '@' | '!' | '/' | '\\' => {
                if cur.is_none() || pending.is_some() {
                    return Err(format!("Misplaced bond {ch}"));
                }
                let start = i;
                while i < c.len() && "-=#:~@!/\\&,;".contains(c[i]) {
                    i += 1
                }
                let mut bc = Cur::new(&c[start..i]);
                let e = low(&mut bc, &bond_prim)?;
                if bc.peek().is_some() {
                    return Err("Invalid bond expression".into());
                }
                pending = Some(e)
            }
            '0'..='9' | '%' => {
                let at = cur.ok_or("Ring closure before atom")?;
                let key = if ch == '%' {
                    let d: String = c.iter().skip(i + 1).take(2).collect();
                    if d.len() != 2 || !d.chars().all(|x| x.is_ascii_digit()) {
                        return Err("Expected two digits after %".into());
                    }
                    i += 3;
                    d.parse().unwrap()
                } else {
                    i += 1;
                    ch.to_digit(10).unwrap()
                };
                if let Some((j, b)) = rings.remove(&key) {
                    if j == at
                        || p.bonds
                            .iter()
                            .any(|x| (x.0 == j && x.1 == at) || (x.0 == at && x.1 == j))
                    {
                        return Err("Invalid ring closure".into());
                    }
                    let e = pending.take().or(b).unwrap_or(BExpr::Implicit);
                    p.bonds.push((j, at, e))
                } else {
                    rings.insert(key, (at, pending.take()));
                }
            }
            '[' => {
                let start = i + 1;
                let mut level = 0;
                loop {
                    match c.get(i) {
                        Some('[') => level += 1,
                        Some(']') => {
                            level -= 1;
                            if level == 0 {
                                break;
                            }
                        }
                        Some(_) => {}
                        None => return Err("Unclosed [".into()),
                    }
                    i += 1
                }
                let content: String = c[start..i].iter().collect();
                i += 1;
                atom = Some(bracket(&content, depth)?)
            }
            _ => {
                i += 1;
                let two = |a: char| c.get(i) == Some(&a);
                atom = Some(match ch {
                    '*' => AExpr::True,
                    'A' => AExpr::Arom(false),
                    'a' => AExpr::Arom(true),
                    'C' if two('l') => {
                        i += 1;
                        AExpr::Elem(17, Some(false))
                    }
                    'B' if two('r') => {
                        i += 1;
                        AExpr::Elem(35, Some(false))
                    }
                    'B' | 'C' | 'N' | 'O' | 'P' | 'S' | 'F' | 'I' => {
                        AExpr::Elem(atomic_number(&ch.to_string()).unwrap(), Some(false))
                    }
                    'b' | 'c' | 'n' | 'o' | 'p' | 's' => AExpr::Elem(
                        atomic_number(&ch.to_ascii_uppercase().to_string()).unwrap(),
                        Some(true),
                    ),
                    _ => return Err(format!("Unexpected or unsupported SMARTS character {ch}")),
                })
            }
        }
        if let Some(e) = atom {
            let j = p.atoms.len();
            if j >= 256 {
                return Err("SMARTS search supports 256 query atoms".into());
            }
            p.atoms.push(e);
            if let Some(prev) = cur {
                p.bonds
                    .push((prev, j, pending.take().unwrap_or(BExpr::Implicit)))
            }
            cur = Some(j)
        }
    }
    if !stack.is_empty() || !rings.is_empty() || pending.is_some() || p.atoms.is_empty() {
        return Err("Incomplete SMARTS".into());
    }
    Ok(p)
}

// ---------------------------------------------------------------------------
// Matching
// ---------------------------------------------------------------------------

fn eval_atom(e: &AExpr, t: &Target, i: usize) -> bool {
    use AExpr::*;
    match e {
        True => true,
        Elem(z, ar) => t.z[i] == *z && ar.is_none_or(|a| t.arom[i] == a),
        Arom(a) => t.arom[i] == *a,
        Degree(n) => t.adj[i].len() as u32 == *n,
        Conn(n) => t.adj[i].len() as u32 + t.implicit_h[i] == *n,
        TotalH(n) => t.total_h[i] == *n,
        ImplicitH(n) => t.implicit_h[i] == *n,
        Valence(n) => t.valence[i] == *n,
        Charge(q) => t.q[i] == *q,
        Isotope(m) => t.iso[i] == *m,
        RingCount(None) | RingSize(None) => t.ring_count[i] > 0,
        RingCount(Some(n)) => t.ring_count[i] == *n,
        RingSize(Some(n)) => t.ring_sizes[i].contains(n),
        RingConn(n) => {
            let k = t.adj[i].iter().filter(|x| t.ring_bond[x.1]).count() as u32;
            n.map_or(k > 0, |n| k == n)
        }
        Recursive(p) => {
            let mut m = Matcher::new(p, t, None, 1);
            m.anchor = Some(i);
            m.run();
            !m.out.is_empty()
        }
        Not(x) => !eval_atom(x, t, i),
        And(v) => v.iter().all(|x| eval_atom(x, t, i)),
        Or(v) => v.iter().any(|x| eval_atom(x, t, i)),
    }
}
fn eval_bond(e: &BExpr, t: &Target, b: usize) -> bool {
    use BExpr::*;
    let (o, ar) = (t.order[b], t.arom_bond[b]);
    match e {
        Implicit => ar || o == 1,
        Single => o == 1 && !ar,
        Double => o == 2 && !ar,
        Triple => o == 3,
        Aromatic => ar,
        Any => true,
        Ring => t.ring_bond[b],
        Not(x) => !eval_bond(x, t, b),
        And(v) => v.iter().all(|x| eval_bond(x, t, b)),
        Or(v) => v.iter().any(|x| eval_bond(x, t, b)),
    }
}
struct Matcher<'a> {
    p: &'a Pattern,
    t: &'a Target,
    allowed: Option<&'a [bool]>,
    order: Vec<usize>,
    parent: Vec<Option<usize>>,
    qadj: Vec<Vec<(usize, usize)>>,
    map: Vec<usize>,
    used: Vec<bool>,
    anchor: Option<usize>,
    limit: usize,
    seen: HashSet<Vec<usize>>,
    out: Vec<Vec<usize>>,
}
const MAX_STEPS: usize = 2_000_000;
thread_local! {
    /// Steps taken by the current search, shared with the nested matchers of
    /// recursive SMARTS so `$()` cannot multiply the budget.
    static STEPS: std::cell::Cell<usize> = const { std::cell::Cell::new(0) };
}
impl<'a> Matcher<'a> {
    fn new(p: &'a Pattern, t: &'a Target, allowed: Option<&'a [bool]>, limit: usize) -> Self {
        let n = p.atoms.len();
        let mut qadj = vec![vec![]; n];
        for (k, b) in p.bonds.iter().enumerate() {
            qadj[b.0].push((b.1, k));
            qadj[b.1].push((b.0, k));
        }
        // Breadth-first order so every atom after a component root has a mapped parent.
        let mut order = vec![];
        let mut parent = vec![None; n];
        let mut seen = vec![false; n];
        for r in 0..n {
            if seen[r] {
                continue;
            }
            seen[r] = true;
            order.push(r);
            let mut k = order.len() - 1;
            while k < order.len() {
                let x = order[k];
                for &(y, _) in &qadj[x] {
                    if !seen[y] {
                        seen[y] = true;
                        parent[y] = Some(x);
                        order.push(y)
                    }
                }
                k += 1
            }
        }
        Self {
            p,
            t,
            allowed,
            order,
            parent,
            qadj,
            map: vec![usize::MAX; n],
            used: vec![false; t.z.len()],
            anchor: None,
            limit,
            seen: HashSet::new(),
            out: vec![],
        }
    }
    fn run(&mut self) {
        if self.p.atoms.len() <= self.t.z.len() {
            self.extend(0);
        }
    }
    /// Returns true when the search should stop.
    fn extend(&mut self, depth: usize) -> bool {
        if depth == self.order.len() {
            let mut key = self.map.clone();
            key.sort_unstable();
            if self.seen.insert(key) {
                self.out.push(self.map.clone())
            }
            return self.out.len() >= self.limit;
        }
        let qa = self.order[depth];
        let candidates: Vec<usize> = match (self.parent[qa], self.anchor) {
            (Some(par), _) => self.t.adj[self.map[par]].iter().map(|x| x.0).collect(),
            (None, Some(a)) if depth == 0 => vec![a],
            _ => (0..self.t.z.len()).collect(),
        };
        for c in candidates {
            let total = STEPS.with(|s| {
                s.set(s.get() + 1);
                s.get()
            });
            if total > MAX_STEPS {
                return true;
            }
            if self.used[c]
                || self.allowed.is_some_and(|m| !m[c])
                || !eval_atom(&self.p.atoms[qa], self.t, c)
            {
                continue;
            }
            let bonds_ok = self.qadj[qa].iter().all(|&(qb, k)| {
                let tb = self.map[qb];
                tb == usize::MAX
                    || self
                        .t
                        .bond(c, tb)
                        .is_some_and(|b| eval_bond(&self.p.bonds[k].2, self.t, b))
            });
            if !bonds_ok {
                continue;
            }
            self.map[qa] = c;
            self.used[c] = true;
            let stop = self.extend(depth + 1);
            self.map[qa] = usize::MAX;
            self.used[c] = false;
            if stop {
                return true;
            }
        }
        false
    }
}
/// Unique matches (by atom set). Each match lists target atoms in query atom order.
pub fn find(p: &Pattern, t: &Target, allowed: Option<&[bool]>, limit: usize) -> Vec<Vec<usize>> {
    STEPS.with(|s| s.set(0));
    let mut m = Matcher::new(p, t, allowed, limit);
    m.run();
    m.out
}
#[cfg(test)]
pub fn search(d: &Doc, smarts: &str) -> Result<Vec<Vec<usize>>> {
    let p = parse_smarts(smarts)?;
    Ok(find(&p, &Target::new(d), None, 1000))
}

// ---------------------------------------------------------------------------
// SMARTS export
// ---------------------------------------------------------------------------

const UNSATURATED: &str = "$(*=,#,:*)";
fn atom_token(d: &Doc, t: &Target, i: usize) -> String {
    let a = &d.atoms[i];
    let q = a.query.as_deref().cloned().unwrap_or_default();
    let z = t.z[i];
    let primary = if !q.list.is_empty() {
        let zs = q.list.iter().filter_map(|s| atomic_number(s));
        if q.not {
            zs.map(|z| format!("!#{z}")).collect::<Vec<_>>().join("&")
        } else {
            zs.map(|z| format!("#{z}")).collect::<Vec<_>>().join(",")
        }
    } else if !q.name.is_empty() {
        crate::query_ext::smarts(&q.name)
    } else {
        match q.generic {
            Generic::Any => "!#1".into(),
            Generic::Hetero => "!#6&!#1".into(),
            Generic::Halogen => "#9,#17,#35,#53".into(),
            Generic::Element => match a.e.as_str() {
                "[N,O]" => "#7,#8".into(),
                _ if z == 0 => "*".into(),
                e if q.aromatic.is_none()
                    && t.arom[i]
                    && matches!(e, "B" | "C" | "N" | "O" | "P" | "S" | "Se" | "As") =>
                {
                    e.to_lowercase()
                }
                _ => format!("#{z}"),
            },
        }
    };
    let mut mods: Vec<String> = vec![];
    if a.isotope != 0 {
        mods.push(a.isotope.to_string())
    }
    if a.q != 0 {
        mods.push(format!("{:+}", a.q))
    }
    if let Some(h) = q.hydrogens.or(if relabeled(a) { None } else { a.fixed_h }) {
        mods.push(format!("H{h}"))
    }
    if let (Some(k), None) = (a.free_sites, q.substituents) {
        let degree = t.adj[i].len() as u8;
        mods.push(
            (0..=degree + k)
                .map(|n| format!("D{n}"))
                .collect::<Vec<_>>()
                .join(","),
        )
    }
    match q.substituents {
        Some(Count::Exactly(n)) => mods.push(format!("D{n}")),
        Some(Count::UpTo(n)) => mods.push(
            (0..=n)
                .map(|k| format!("D{k}"))
                .collect::<Vec<_>>()
                .join(","),
        ),
        None => {}
    }
    match q.ring {
        Some(RingQ::Chain) => mods.push("R0".into()),
        Some(RingQ::Ring) => mods.push("R".into()),
        Some(RingQ::Bonds(n)) => mods.push(format!("x{n}")),
        None => {}
    }
    if let Some(n) = q.ring_size {
        mods.push(format!("r{n}"))
    }
    match q.unsaturated {
        Some(true) => mods.push(UNSATURATED.into()),
        Some(false) => mods.push(format!("!{UNSATURATED}")),
        None => {}
    }
    match q.aromatic {
        Some(true) => mods.push("a".into()),
        Some(false) => mods.push("A".into()),
        None => {}
    }
    if mods.is_empty() && matches!(primary.as_str(), "*" | "b" | "c" | "n" | "o" | "p" | "s") {
        primary
    } else {
        let mut s = format!("[{primary}");
        for m in mods {
            s += ";";
            s += &m
        }
        s + "]"
    }
}
fn bond_token(d: &Doc, t: &Target, k: usize) -> String {
    let kind = d.bonds[k].2;
    if is_query_bond(kind) {
        let (ty, topo) = decode(kind);
        let base = ["-", "=", "#", "~", "-,=", "-,:", "=,:", ":"][ty as usize];
        match topo {
            1 => format!("{base};@"),
            2 => format!("{base};!@"),
            _ => base.into(),
        }
    } else if t.arom_bond[k] {
        ":".into()
    } else {
        match kind {
            2 => "=",
            3 => "#",
            _ => "-",
        }
        .into()
    }
}
/// SMARTS for the given atoms (all atoms when `ids` is empty), including query
/// atom and bond attributes. Kekulé rings that satisfy 4n+2 are written aromatic.
pub fn to_smarts(d: &Doc, ids: &[usize]) -> Result<String> {
    let n = d.atoms.len();
    let mut keep = vec![ids.is_empty(); n];
    for &i in ids {
        if i < n {
            keep[i] = true
        }
    }
    let count = keep.iter().filter(|x| **x).count();
    if count == 0 {
        return Err("Draw or select a structure first".into());
    }
    if count > 400 {
        return Err("SMARTS export supports up to 400 atoms".into());
    }
    let t = Target::new(d);
    let mut adj = vec![vec![]; n];
    for (k, b) in d.bonds.iter().enumerate() {
        if keep[b.0] && keep[b.1] {
            adj[b.0].push((b.1, k));
            adj[b.1].push((b.0, k));
        }
    }
    let mut disc = vec![usize::MAX; n];
    let mut tree = vec![false; d.bonds.len()];
    let mut children = vec![vec![]; n];
    let mut roots = vec![];
    let mut time = 0;
    for r in 0..n {
        if !keep[r] || disc[r] != usize::MAX {
            continue;
        }
        roots.push(r);
        disc[r] = time;
        time += 1;
        let mut st = vec![(r, 0usize)];
        while let Some(top) = st.last_mut() {
            let (v, idx) = *top;
            if idx < adj[v].len() {
                top.1 += 1;
                let (w, k) = adj[v][idx];
                if disc[w] == usize::MAX {
                    disc[w] = time;
                    time += 1;
                    tree[k] = true;
                    children[v].push((w, k));
                    st.push((w, 0))
                }
            } else {
                st.pop();
            }
        }
    }
    let mut ring_tags = vec![String::new(); n];
    let mut label = 0;
    for (k, b) in d.bonds.iter().enumerate() {
        if !keep[b.0] || !keep[b.1] || tree[k] {
            continue;
        }
        label += 1;
        if label > 99 {
            return Err("Too many ring closures".into());
        }
        let text = if label < 10 {
            label.to_string()
        } else {
            format!("%{label}")
        };
        let (open, close) = if disc[b.0] < disc[b.1] {
            (b.0, b.1)
        } else {
            (b.1, b.0)
        };
        ring_tags[open] += &(bond_token(d, &t, k) + &text);
        ring_tags[close] += &text
    }
    fn walk(
        v: usize,
        d: &Doc,
        t: &Target,
        children: &[Vec<(usize, usize)>],
        tags: &[String],
    ) -> String {
        let mut s = atom_token(d, t, v) + &tags[v];
        let kids = &children[v];
        for (j, &(w, k)) in kids.iter().enumerate() {
            let body = bond_token(d, t, k) + &walk(w, d, t, children, tags);
            if j + 1 < kids.len() {
                s += &format!("({body})")
            } else {
                s += &body
            }
        }
        s
    }
    Ok(roots
        .into_iter()
        .map(|r| walk(r, d, &t, &children, &ring_tags))
        .collect::<Vec<_>>()
        .join("."))
}

// CDXML hints for query features (best effort).
pub fn cdxml_bond(k: u8) -> String {
    let (t, topo) = decode(k);
    let order = ["1", "2", "3", "1 2 3 1.5", "1 2", "1 1.5", "2 1.5", "1.5"][t as usize];
    let mut s = format!("Order=\"{order}\"");
    if topo > 0 {
        s += &format!(" Topology=\"{}\"", TOPOLOGY[topo as usize])
    }
    s
}
pub fn cdxml_atom(a: &Atom) -> Option<String> {
    let q = a.query.as_deref()?;
    if !q.list.is_empty() {
        let zs: Vec<String> = q
            .list
            .iter()
            .filter_map(|s| atomic_number(s).map(|z| z.to_string()))
            .collect();
        Some(format!(
            "NodeType=\"ElementList\" ElementList=\"{}{}\"",
            if q.not { "NOT " } else { "" },
            zs.join(" ")
        ))
    } else if !q.name.is_empty() {
        Some(format!(
            "NodeType=\"GenericNickname\" GenericNickname=\"{}\"",
            crate::files::escape(&q.name)
        ))
    } else {
        let g = match q.generic {
            Generic::Any => "A",
            Generic::Hetero => "Q",
            Generic::Halogen => "X",
            Generic::Element => return None,
        };
        Some(format!(
            "NodeType=\"GenericNickname\" GenericNickname=\"{g}\""
        ))
    }
}

/// CDXML attributes for free sites, substituent counts, ring bond count,
/// unsaturation and enhanced stereochemistry (appended to the node) (WP-I).
pub fn cdxml_atom_extra(a: &Atom) -> String {
    let mut s = String::new();
    if let Some(n) = a.free_sites {
        s += &format!(r#" FreeSites="{n}""#)
    }
    if let Some(q) = a.query.as_deref() {
        match q.substituents {
            Some(Count::UpTo(n)) => s += &format!(r#" SubstituentsUpTo="{n}""#),
            Some(Count::Exactly(n)) => s += &format!(r#" SubstituentsExactly="{n}""#),
            None => {}
        }
        let rbc = match q.ring {
            Some(RingQ::Chain | RingQ::Bonds(0)) => Some("NoRingBonds"),
            Some(RingQ::Bonds(2)) => Some("SimpleRing"),
            Some(RingQ::Bonds(3)) => Some("Fusion"),
            Some(RingQ::Bonds(4..)) => Some("SpiroOrHigher"),
            _ => None,
        };
        if let Some(v) = rbc {
            s += &format!(r#" RingBondCount="{v}""#)
        }
        match q.unsaturated {
            Some(true) => s += r#" UnsaturatedBonds="MustBePresent""#,
            Some(false) => s += r#" UnsaturatedBonds="MustBeAbsent""#,
            None => {}
        }
    }
    match a.stereo_group {
        Some(crate::enhanced::StereoGroup::Abs) => s += r#" EnhancedStereoType="Absolute""#,
        Some(crate::enhanced::StereoGroup::Or(n)) => {
            s += &format!(r#" EnhancedStereoType="Or" EnhancedStereoGroupNum="{n}""#)
        }
        Some(crate::enhanced::StereoGroup::And(n)) => {
            s += &format!(r#" EnhancedStereoType="And" EnhancedStereoGroupNum="{n}""#)
        }
        None => {}
    }
    s + &crate::query_ext::cdxml_atom(a)
}
/// Element symbol for a CDXML query node (an element list other than the
/// legacy `[N,O]`, or a generic A / Q / X node).
pub fn cdxml_node_element(n: roxmltree::Node) -> Option<&'static str> {
    match n.attribute("NodeType")? {
        "ElementList" => {
            let list = n.attribute("ElementList")?;
            let first: usize = list.trim_start_matches("NOT").split_whitespace().next()?.parse().ok()?;
            ELEMENTS.iter().find(|e| e.1 == first && first > 0).map(|e| e.0)
        }
        "GenericNickname" => {
            let g = n.attribute("GenericNickname")?;
            (matches!(g, "A" | "Q" | "X") || crate::query_ext::is_named(g)).then_some("C")
        }
        _ => None,
    }
}
/// Reads the query and enhanced-stereo attributes of a CDXML node.
pub fn read_cdxml_atom(n: roxmltree::Node, a: &mut Atom) {
    let mut q = a.query.as_deref().cloned().unwrap_or_default();
    match n.attribute("NodeType") {
        Some("ElementList") if a.e != "[N,O]" => {
            let raw = n.attribute("ElementList").unwrap_or("");
            q.not = raw.trim_start().starts_with("NOT");
            q.list = raw
                .trim_start_matches(|c: char| c.is_whitespace())
                .trim_start_matches("NOT")
                .split_whitespace()
                .filter_map(|z| z.parse::<usize>().ok())
                .filter_map(|z| ELEMENTS.iter().find(|e| e.1 == z && z > 0).map(|e| e.0.to_string()))
                .take(16)
                .collect();
        }
        Some("GenericNickname") => {
            q.generic = match n.attribute("GenericNickname") {
                Some("A") => Generic::Any,
                Some("Q") => Generic::Hetero,
                Some("X") => Generic::Halogen,
                Some(g) if crate::query_ext::is_named(g) => {
                    q.name = g.to_string();
                    Generic::Element
                }
                _ => q.generic,
            }
        }
        _ => {}
    }
    let num = |k: &str| n.attribute(k).and_then(|v| v.trim().parse::<u8>().ok());
    if let Some(v) = num("FreeSites") {
        a.free_sites = Some(v.min(9))
    }
    if let Some(v) = num("SubstituentsUpTo") {
        q.substituents = Some(Count::UpTo(v.min(12)))
    }
    if let Some(v) = num("SubstituentsExactly") {
        q.substituents = Some(Count::Exactly(v.min(12)))
    }
    q.ring = match n.attribute("RingBondCount") {
        Some("NoRingBonds") => Some(RingQ::Chain),
        Some("SimpleRing") => Some(RingQ::Bonds(2)),
        Some("Fusion") => Some(RingQ::Bonds(3)),
        Some("SpiroOrHigher") => Some(RingQ::Bonds(4)),
        _ => q.ring,
    };
    q.unsaturated = match n.attribute("UnsaturatedBonds") {
        Some("MustBePresent") => Some(true),
        Some("MustBeAbsent") => Some(false),
        _ => q.unsaturated,
    };
    crate::query_ext::read_cdxml_atom(n, a, &mut q);
    a.query = (!q.is_empty()).then(|| Box::new(q));
    let group = num("EnhancedStereoGroupNum").unwrap_or(1).clamp(1, 99);
    a.stereo_group = match n.attribute("EnhancedStereoType") {
        Some("Absolute") => Some(crate::enhanced::StereoGroup::Abs),
        Some("Or") => Some(crate::enhanced::StereoGroup::Or(group)),
        Some("And") => Some(crate::enhanced::StereoGroup::And(group)),
        _ => a.stereo_group,
    };
}
/// Query bond kind of a CDXML bond whose `Order` lists several orders or
/// that carries a `Topology` (None for plain bonds).
pub fn cdxml_bond_kind(n: roxmltree::Node) -> Option<u8> {
    let order = n.attribute("Order").unwrap_or("1").trim();
    let topo = match n.attribute("Topology") {
        Some("Ring") => 1,
        Some("Chain") => 2,
        _ => 0,
    };
    if !order.contains(' ') && topo == 0 {
        return None;
    }
    let mut parts: Vec<&str> = order.split_whitespace().collect();
    parts.sort_unstable();
    let t = match parts[..] {
        ["1"] => 0,
        ["2"] => 1,
        ["3"] => 2,
        ["1", "2"] => 4,
        ["1", "1.5"] => 5,
        ["1.5", "2"] => 6,
        ["1.5"] => 7,
        _ => 3,
    };
    Some(encode(t, topo))
}

// ---------------------------------------------------------------------------
// Editor UI
// ---------------------------------------------------------------------------

#[derive(Default)]
pub struct SearchState {
    /// Bracket Properties, Average MW and R-Logic dialogs (WP-I).
    pub dialogs: crate::brackets::Dialogs,
    pub open: bool,
    pub smarts: String,
    pub exclude: Vec<usize>,
    pub skip_query: bool,
    pub results: Vec<Vec<usize>>,
    pub message: String,
    pub list_text: String,
    pub list_not: bool,
    /// Expand Generic Structure to SDF job (R4-5).
    pub expand: crate::enumerate::ExpandState,
    /// Expanded structures waiting to open in a new document (R4-5).
    pub expand_spawn: Option<Doc>,
}
impl Editor {
    fn selected_bonds(&self) -> Vec<usize> {
        let s = &self.selection.atoms;
        (0..self.doc.bonds.len())
            .filter(|&k| {
                let b = &self.doc.bonds[k];
                s.contains(&b.0) && s.contains(&b.1)
            })
            .collect()
    }
    pub fn query_menu(&mut self, ui: &mut Ui) {
        let ids: Vec<usize> = self
            .selection
            .atoms
            .iter()
            .copied()
            .filter(|&i| i < self.doc.atoms.len())
            .collect();
        // WP-I: Query Tools group (Free Site, Alternative Group, flags).
        ui.strong("Query tools");
        ui.horizontal_wrapped(|ui| {
            for t in crate::enhanced::QueryTool::ALL {
                if ui.selectable_label(self.tool == Tool::Query(t), t.name()).clicked() {
                    self.start = None;
                    self.tool = Tool::Query(t);
                    self.selection = Default::default();
                    ui.close_menu()
                }
            }
        });
        ui.separator();
        ui.strong("Atom query");
        if ids.is_empty() {
            ui.small("Select atoms to edit query properties.");
        } else {
            let first = self.doc.atoms[ids[0]]
                .query
                .as_deref()
                .cloned()
                .unwrap_or_default();
            let mut q = first.clone();
            ui.horizontal(|ui| {
                for (g, name, tip) in [
                    (Generic::Element, "Element", "Use the drawn element"),
                    (Generic::Any, "A", "Any atom except hydrogen"),
                    (Generic::Hetero, "Q", "Any heteroatom (not C or H)"),
                    (Generic::Halogen, "X", "Any halogen"),
                ] {
                    if ui
                        .selectable_label(q.list.is_empty() && q.name.is_empty() && q.generic == g, name)
                        .on_hover_text(tip)
                        .clicked()
                    {
                        q.generic = g;
                        q.list.clear();
                        q.name.clear();
                        q.not = false
                    }
                }
            });
            let state = &mut self.query_search;
            let mut list_error = None;
            ui.horizontal(|ui| {
                ui.label("List");
                ui.add(
                    TextEdit::singleline(&mut state.list_text)
                        .hint_text("C,N,O")
                        .desired_width(90.),
                );
                ui.checkbox(&mut state.list_not, "NOT");
                if ui.button("Set").clicked() {
                    match parse_list(&state.list_text) {
                        Ok(v) => {
                            q.list = v;
                            q.not = state.list_not;
                            q.generic = Generic::Element;
                            q.name.clear()
                        }
                        Err(e) => list_error = Some(e),
                    }
                }
            });
            if let Some(e) = list_error {
                self.status = e
            }
            ui.horizontal(|ui| {
                ui.label("Substituents");
                let (mut mode, mut n) = match q.substituents {
                    None => (0, 2),
                    Some(Count::Exactly(n)) => (1, n),
                    Some(Count::UpTo(n)) => (2, n),
                };
                for (m, name) in [(0, "Any"), (1, "Exactly"), (2, "Up to")] {
                    if ui.selectable_label(mode == m, name).clicked() {
                        mode = m
                    }
                }
                ui.add_enabled(mode > 0, DragValue::new(&mut n).range(0..=6));
                q.substituents = match mode {
                    1 => Some(Count::Exactly(n)),
                    2 => Some(Count::UpTo(n)),
                    _ => None,
                };
            });
            ui.horizontal(|ui| {
                ui.label("Ring");
                let mut n = match q.ring {
                    Some(RingQ::Bonds(n)) => n,
                    _ => 2,
                };
                for (r, name) in [
                    (None, "Any"),
                    (Some(RingQ::Ring), "In ring"),
                    (Some(RingQ::Chain), "Chain"),
                    (Some(RingQ::Bonds(n)), "Ring bonds"),
                ] {
                    let on = match (q.ring, r) {
                        (Some(RingQ::Bonds(_)), Some(RingQ::Bonds(_))) => true,
                        (a, b) => a == b,
                    };
                    if ui.selectable_label(on, name).clicked() {
                        q.ring = r
                    }
                }
                let bonds = matches!(q.ring, Some(RingQ::Bonds(_)));
                if ui
                    .add_enabled(bonds, DragValue::new(&mut n).range(0..=4))
                    .changed()
                {
                    q.ring = Some(RingQ::Bonds(n))
                }
            });
            ui.horizontal(|ui| {
                ui.label("Ring size");
                let mut on = q.ring_size.is_some();
                let mut n = q.ring_size.unwrap_or(6);
                ui.checkbox(&mut on, "");
                ui.add_enabled(on, DragValue::new(&mut n).range(3..=12));
                q.ring_size = on.then_some(n);
            });
            ui.horizontal(|ui| {
                ui.label("Unsaturation");
                for (v, name) in [
                    (None, "Any"),
                    (Some(false), "Saturated"),
                    (Some(true), "Unsaturated"),
                ] {
                    if ui.selectable_label(q.unsaturated == v, name).clicked() {
                        q.unsaturated = v
                    }
                }
            });
            ui.horizontal(|ui| {
                ui.label("Total H");
                let mut on = q.hydrogens.is_some();
                let mut n = q.hydrogens.unwrap_or(1);
                ui.checkbox(&mut on, "");
                ui.add_enabled(on, DragValue::new(&mut n).range(0..=4));
                q.hydrogens = on.then_some(n);
            });
            ui.horizontal(|ui| {
                ui.label("Aromaticity");
                for (v, name) in [
                    (None, "Any"),
                    (Some(true), "Aromatic"),
                    (Some(false), "Aliphatic"),
                ] {
                    if ui.selectable_label(q.aromatic == v, name).clicked() {
                        q.aromatic = v
                    }
                }
            });
            let clear = ui.button("Clear atom queries").clicked();
            if q != first || clear {
                let mut d = self.doc.clone();
                for &i in &ids {
                    let a = &mut d.atoms[i];
                    let mut cur = a.query.as_deref().cloned().unwrap_or_default();
                    if clear {
                        cur = AtomQuery::default()
                    } else {
                        cur.apply_diff(&first, &q)
                    }
                    a.query = (!cur.is_empty()).then(|| Box::new(cur));
                }
                self.change(d)
            }
        }
        // R4-5: Translation, Isotopic Abundance, Abnormal Valence, link node.
        crate::query_ext::atom_properties_ui(self, ui);
        ui.separator();
        ui.strong("Bond query");
        let bonds = self.selected_bonds();
        if bonds.is_empty() {
            ui.small("Select both atoms of a bond to edit its query type.");
        } else {
            let (t0, topo0) = decode(self.doc.bonds[bonds[0]].2);
            let (mut t, mut topo) = (None, None);
            ui.horizontal_wrapped(|ui| {
                for (k, name) in BOND_TYPES.iter().enumerate() {
                    if ui.selectable_label(t0 == k as u8, *name).clicked() {
                        t = Some(k as u8)
                    }
                }
            });
            ui.horizontal(|ui| {
                ui.label("Topology");
                for (k, name) in TOPOLOGY.iter().enumerate() {
                    if ui.selectable_label(topo0 == k as u8, *name).clicked() {
                        topo = Some(k as u8)
                    }
                }
            });
            if t.is_some() || topo.is_some() {
                let mut d = self.doc.clone();
                for &k in &bonds {
                    let b = &mut d.bonds[k];
                    let (bt, btopo) = decode(b.2);
                    let (nt, ntopo) = (t.unwrap_or(bt), topo.unwrap_or(btopo));
                    if (nt, ntopo) != (bt, btopo) {
                        b.2 = encode(nt, ntopo)
                    }
                }
                self.change(d)
            }
        }
        ui.separator();
        if ui.button("Copy as SMARTS").clicked() {
            match to_smarts(&self.doc, &ids) {
                Ok(s) => {
                    self.status = format!("Copied SMARTS {s}");
                    ui.ctx().copy_text(s)
                }
                Err(e) => self.error = Some(e),
            }
            ui.close_menu()
        }
        if ui.button("Find substructure…").clicked() {
            let st = &mut self.query_search;
            st.open = true;
            if !ids.is_empty() {
                if let Ok(s) = to_smarts(&self.doc, &ids) {
                    st.smarts = s;
                    st.exclude = ids.clone();
                    st.skip_query = true
                }
            }
            ui.close_menu()
        }
        ui.separator();
        ui.menu_button("Enhanced Stereochemistry", |ui| self.enhanced_menu(ui));
        if ui
            .button("Show Stereochemistry")
            .on_hover_text("Toggle CIP indicators for the selection (or the whole drawing)")
            .clicked()
        {
            self.toggle_show_stereo();
            ui.close_menu()
        }
        if ui.button("R-Logic…").clicked() {
            self.query_search.dialogs.rlogic = true;
            ui.close_menu()
        }
        if let Some(k) = self.selected_bracket() {
            ui.menu_button("Bracket", |ui| self.bracket_context_menu(ui, k));
        }
        ui.small("Query settings apply to the selected atoms and bonds.");
    }
    fn run_search(&mut self) {
        let st = &mut self.query_search;
        st.results.clear();
        let p = match parse_smarts(&st.smarts) {
            Ok(p) => p,
            Err(e) => {
                st.message = e;
                return;
            }
        };
        let n = self.doc.atoms.len();
        let mut mask = vec![true; n];
        if st.skip_query {
            for &i in &st.exclude {
                if i < n {
                    mask[i] = false
                }
            }
        }
        let t = Target::new(&self.doc);
        st.results = find(&p, &t, Some(&mask), 500);
        let mut all: Vec<usize> = st.results.concat();
        all.sort_unstable();
        all.dedup();
        st.message = match st.results.len() {
            0 => "No matches".into(),
            1 => "1 match".into(),
            k => format!("{k} matches"),
        };
        if STEPS.with(|s| s.get()) > MAX_STEPS {
            st.message += " (search stopped early; pattern too broad)"
        }
        self.status = format!("Substructure search: {}", st.message);
        self.tool = Tool::Select;
        self.selection = Default::default();
        self.selection.atoms = all
    }
    pub fn query_ui(&mut self, ctx: &Context) {
        self.bracket_dialogs(ctx);
        crate::enumerate::ui(self, ctx);
        if !self.query_search.open {
            return;
        }
        let mut open = true;
        let mut go = false;
        let mut pick = None;
        let mut use_selection = false;
        Window::new("Find substructure")
            .open(&mut open)
            .collapsible(false)
            .resizable(false)
            .show(ctx, |ui| {
                let st = &mut self.query_search;
                ui.label("SMARTS pattern");
                let r = ui.add(
                    TextEdit::singleline(&mut st.smarts)
                        .desired_width(340.)
                        .hint_text("[CX3]=O   [OH]   c1ccccc1"),
                );
                go = r.lost_focus() && ui.input(|i| i.key_pressed(Key::Enter));
                ui.horizontal(|ui| {
                    if ui
                        .button("From selection")
                        .on_hover_text("Build SMARTS from the selected atoms and their queries")
                        .clicked()
                    {
                        use_selection = true
                    }
                    if !st.exclude.is_empty() {
                        ui.checkbox(&mut st.skip_query, "Skip the query atoms");
                    }
                });
                ui.small("Supported: atoms, [lists], !, &, ;, #n, H, D, X, v, R, r, x, charges, a/A, $( ), bonds - = # : ~ @, branches, ring closures");
                if ui.button("Find").clicked() {
                    go = true
                }
                if !st.message.is_empty() {
                    ui.strong(&st.message);
                }
                ScrollArea::vertical().max_height(180.).show(ui, |ui| {
                    for (k, m) in st.results.iter().enumerate().take(100) {
                        let atoms: Vec<String> = m.iter().map(|i| (i + 1).to_string()).collect();
                        if ui
                            .small_button(format!("Match {}   atoms {}", k + 1, atoms.join(" ")))
                            .clicked()
                        {
                            pick = Some(m.clone())
                        }
                    }
                });
            });
        if use_selection {
            let ids = self.selection.atoms.clone();
            match to_smarts(&self.doc, &ids) {
                Ok(s) if !ids.is_empty() => {
                    self.query_search.smarts = s;
                    self.query_search.exclude = ids;
                    self.query_search.skip_query = true
                }
                Ok(_) => self.query_search.message = "Select the query atoms first".into(),
                Err(e) => self.query_search.message = e,
            }
        }
        if go {
            self.run_search()
        }
        if let Some(m) = pick {
            // Results may predate later edits; never select atoms that no longer exist.
            let n = self.doc.atoms.len();
            self.tool = Tool::Select;
            self.selection = Default::default();
            self.selection.atoms = m.into_iter().filter(|&i| i < n).collect()
        }
        if !open {
            self.query_search.open = false
        }
    }
}
