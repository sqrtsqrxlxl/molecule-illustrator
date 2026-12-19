//! Atom label text model (contract C2).
//!
//! `Atom.e` holds either an element symbol, one of the legacy specials, or any
//! label text: a nickname (`Ph`, `Boc`), a formula label (`CH2OH`, `CO2Me`,
//! `NHBoc`, `13CH3`, `NH3+`), a generic label (`R1`, `X`) or free text.
//! `parse` turns label text into tokens plus an expanded fragment so that
//! analysis, export and Expand Label can treat it as real atoms.
use crate::{
    editor::{Editor, Tool},
    model::*,
    render::{color, Mark, INK},
};
use eframe::egui::*;
use emath::Vec2 as V;
use std::collections::HashMap;
use std::sync::{Mutex, OnceLock};

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum LabelKind {
    Element,
    Nickname,
    Formula,
    Generic,
    Text,
}

#[derive(Clone, Debug, PartialEq)]
pub struct Parsed {
    pub kind: LabelKind,
    /// Display tokens in typed order, e.g. `["C", "O2", "Me"]`. The charge is kept apart.
    pub tokens: Vec<String>,
    /// Index into `tokens` of the token that carries the external bond.
    pub attach: usize,
    /// Fragment for nickname and formula labels. Atom 0 is the attachment atom,
    /// at the origin, and the external bond arrives from the -x direction.
    pub expansion: Option<Doc>,
    /// Second attachment atom in `expansion` (amino-acid residues with two bonds).
    pub second: Option<usize>,
    pub charge: i32,
    pub charge_text: String,
}

// ---------------------------------------------------------------------------
// Classification
// ---------------------------------------------------------------------------

/// True for label text that is not an element symbol or a legacy special.
pub fn custom(e: &str) -> bool {
    element(e).is_none()
}
/// Labels that a .bond file may store.
pub fn storable(e: &str) -> bool {
    !e.trim().is_empty() && e.chars().count() <= 64 && !e.chars().any(|c| c.is_control() && c != '\n')
}
fn plain_element(s: &str) -> bool {
    element(s).is_some() && !special(s) && s != "*"
}
fn generic(s: &str) -> bool {
    if special(s) || s == "*" {
        return true;
    }
    let mut c = s.chars();
    let Some(first) = c.next() else { return false };
    let rest: String = c.collect();
    matches!(first, 'R' | 'X' | 'A' | 'Q' | 'M' | 'G' | 'Z' | 'L')
        && (rest.is_empty()
            || rest.chars().all(|c| c.is_ascii_digit())
            || rest.chars().all(|c| c == '\'' || c == '"' || c == '′'))
        && !plain_element(s)
}

/// Maps sub/superscript characters and typographic signs to ASCII and removes spaces.
pub fn normalize(s: &str) -> String {
    s.chars()
        .filter(|c| !c.is_whitespace())
        .map(|c| match c {
            '₀'..='₉' => char::from(b'0' + (c as u32 - '₀' as u32) as u8),
            '⁰' => '0',
            '¹' => '1',
            '²' => '2',
            '³' => '3',
            '⁴'..='⁹' => char::from(b'4' + (c as u32 - '⁴' as u32) as u8),
            '⁺' | '₊' => '+',
            '⁻' | '₋' | '−' => '-',
            _ => c,
        })
        .collect()
}

// ---------------------------------------------------------------------------
// Lexer
// ---------------------------------------------------------------------------

#[derive(Clone, Debug)]
enum Unit {
    Elem(String, u16, u32),
    H(u16, u32),
    Nick(String, u32),
    Group(Vec<Unit>, u32),
}

fn read_number(c: &[char], pos: &mut usize) -> Option<u32> {
    let start = *pos;
    while *pos < c.len() && c[*pos].is_ascii_digit() {
        *pos += 1
    }
    if *pos == start {
        None
    } else {
        c[start..*pos].iter().collect::<String>().parse().ok()
    }
}

fn lex(c: &[char], pos: &mut usize, depth: usize, nicks: &[String]) -> Option<Vec<(Unit, String)>> {
    let mut out = vec![];
    while *pos < c.len() {
        let start = *pos;
        if c[*pos] == ')' {
            return (depth > 0).then_some(out);
        }
        if c[*pos] == '(' {
            *pos += 1;
            let inner = lex(c, pos, depth + 1, nicks)?;
            if *pos >= c.len() || c[*pos] != ')' || inner.is_empty() {
                return None;
            }
            *pos += 1;
            let n = read_number(c, pos).unwrap_or(1);
            if n == 0 || n > 12 {
                return None;
            }
            out.push((
                Unit::Group(inner.into_iter().map(|x| x.0).collect(), n),
                c[start..*pos].iter().collect(),
            ));
            continue;
        }
        let iso = if c[*pos].is_ascii_digit() {
            let n = read_number(c, pos)?;
            if *pos >= c.len() || !c[*pos].is_ascii_uppercase() || n == 0 || n > 999 {
                return None;
            }
            n as u16
        } else {
            0
        };
        let rest: String = c[*pos..].iter().collect();
        let nick = (iso == 0)
            .then(|| {
                nicks.iter().find(|n| {
                    rest.starts_with(n.as_str())
                        && !rest[n.len()..].starts_with(|ch: char| ch.is_ascii_lowercase())
                })
            })
            .flatten();
        let unit = if let Some(n) = nick {
            *pos += n.chars().count();
            Unit::Nick(n.clone(), 0)
        } else {
            if !c[*pos].is_ascii_uppercase() {
                return None;
            }
            let two: String = c[*pos..(*pos + 2).min(c.len())].iter().collect();
            let sym = if two.len() == 2
                && two.chars().nth(1).is_some_and(|x| x.is_ascii_lowercase())
                && plain_element(&two)
            {
                two
            } else {
                c[*pos].to_string()
            };
            *pos += sym.len();
            match sym.as_str() {
                "H" => Unit::H(iso, 0),
                "D" => Unit::H(2, 0),
                "T" => Unit::H(3, 0),
                s if plain_element(s) => Unit::Elem(sym, iso, 0),
                _ => return None,
            }
        };
        let n = read_number(c, pos).unwrap_or(1);
        if n == 0 || n > 20 {
            return None;
        }
        let unit = match unit {
            Unit::Nick(s, _) => Unit::Nick(s, n),
            Unit::H(i, _) => Unit::H(i, n),
            Unit::Elem(s, i, _) => Unit::Elem(s, i, n),
            g => g,
        };
        out.push((unit, c[start..*pos].iter().collect()));
    }
    (depth == 0).then_some(out)
}

/// Splits a trailing charge (`+`, `-`, `2+`, `3-`, `++`) from the label.
fn split_charge(s: &str) -> (String, i32, String) {
    let c: Vec<char> = s.chars().collect();
    let mut end = c.len();
    while end > 0 && matches!(c[end - 1], '+' | '-') {
        end -= 1
    }
    let signs = &c[end..];
    if signs.is_empty() || end == 0 || signs.iter().any(|x| *x != signs[0]) {
        return (s.into(), 0, String::new());
    }
    let sign = if signs[0] == '+' { 1 } else { -1 };
    let mut amount = signs.len() as i32;
    let mut cut = end;
    // A digit right before the sign is a charge magnitude when it cannot be a
    // count: after another digit, or after an element that takes no hydrogens.
    if signs.len() == 1 && end >= 2 && c[end - 1].is_ascii_digit() {
        let before = c[end - 2];
        let symbol: String = {
            let mut k = end - 1;
            while k > 0 && c[k - 1].is_ascii_alphabetic() {
                k -= 1
            }
            c[k..end - 1].iter().collect()
        };
        let metal = element(&symbol).is_some_and(|i| ELEMENTS[i].2 == 0) && plain_element(&symbol);
        if before.is_ascii_digit() || metal {
            amount = c[end - 1].to_digit(10).unwrap() as i32;
            cut = end - 1;
        }
    }
    let text: String = c[cut..].iter().collect();
    (c[..cut].iter().collect(), sign * amount, text)
}

// ---------------------------------------------------------------------------
// Nickname fragments
// ---------------------------------------------------------------------------

#[derive(Clone)]
struct Frag {
    doc: Doc,
    /// Second attachment atom and the position of its unused attachment.
    second: Option<(usize, V)>,
}

fn rotate(v: V, angle: f32, mirror: bool) -> V {
    let v = if mirror { V::new(v.x, -v.y) } else { v };
    emath::Rot2::from_angle(angle) * v
}

fn fragment(name: &str) -> Option<Frag> {
    static CACHE: OnceLock<Mutex<HashMap<String, Option<Frag>>>> = OnceLock::new();
    let cache = CACHE.get_or_init(Default::default);
    let smiles = crate::nicknames::nickname(name)?;
    let key = format!("{name}\u{0}{smiles}");
    if let Some(f) = cache.lock().unwrap().get(&key) {
        return f.clone();
    }
    let built = build_fragment(smiles);
    cache.lock().unwrap().insert(key, built.clone());
    built
}

/// A nickname's own structure and, for each of its atoms, the place that
/// atom takes in the fragment Expand Label grafts: 0 is the labeled atom
/// itself and the rest are the atoms the expansion appends, in order
/// (`graft_label`). An attachment marker has no place. Used to find the
/// atom an attachment point sits on after a residue is expanded
/// (`crate::biopoly::site`, R13-5).
pub fn nickname_places(label: &str) -> Option<(Doc, Vec<Option<usize>>)> {
    let d = crate::nicknames::parse(crate::nicknames::nickname(label)?).ok()?;
    let (order, _) = fragment_order(&d)?;
    let mut places = vec![None; d.atoms.len()];
    for (k, &i) in order.iter().enumerate() {
        places[i] = Some(k)
    }
    Some((d, places))
}

/// The atom order of a nickname's fragment (the attachment atom first, then
/// the other atoms in the structure's own order) and its attachment markers.
fn fragment_order(d: &Doc) -> Option<(Vec<usize>, Vec<usize>)> {
    let stars: Vec<usize> = (0..d.atoms.len()).filter(|&i| d.atoms[i].e == "*").collect();
    let star = *stars.first()?;
    let root = d.bonds.iter().find(|b| b.0 == star || b.1 == star).map(|b| b.0 + b.1 - star)?;
    let mut order = vec![root];
    order.extend((0..d.atoms.len()).filter(|&i| i != root && !stars.contains(&i)));
    Some((order, stars))
}

fn build_fragment(smiles: &str) -> Option<Frag> {
    let d = crate::nicknames::parse(smiles).ok()?;
    let (order, stars) = fragment_order(&d)?;
    let neighbor = |s: usize| {
        d.bonds
            .iter()
            .find(|b| b.0 == s || b.1 == s)
            .map(|b| b.0 + b.1 - s)
    };
    let star = *stars.first()?;
    let root = order[0];
    let v = d.atoms[star].p - d.atoms[root].p;
    let scale = L / v.length().max(0.01);
    let angle = std::f32::consts::PI - v.angle();
    let place = |p: V| rotate((p - d.atoms[root].p) * scale, angle, false);
    let mut index = vec![usize::MAX; d.atoms.len()];
    let mut out = Doc::default();
    for &i in &order {
        index[i] = out.atoms.len();
        let mut a = d.atoms[i].clone();
        a.p = place(a.p);
        out.atoms.push(a)
    }
    for b in &d.bonds {
        if index[b.0] != usize::MAX && index[b.1] != usize::MAX {
            out.bonds.push(Bond(index[b.0], index[b.1], b.2))
        }
    }
    let second = stars
        .get(1)
        .and_then(|&s| Some((index[neighbor(s)?], place(d.atoms[s].p))));
    Some(Frag { doc: out, second })
}

/// Fragment with the second attachment either kept open or capped: OH on an
/// acyl or phosphoryl atom (a residue's C terminus), H elsewhere (R6-2).
fn frag_doc(f: &Frag, keep_second: bool) -> (Doc, Option<usize>) {
    let mut d = f.doc.clone();
    match f.second {
        Some((s, _)) if keep_second => (d, Some(s)),
        Some((s, p)) => {
            if crate::nickname_import::acyl_end(&d, s) {
                let o = d.add(p, "O");
                d.link(s, o, 1);
            }
            (d, None)
        }
        None => (d, None),
    }
}

// ---------------------------------------------------------------------------
// Formula builder
// ---------------------------------------------------------------------------

fn allowed(sym: &str, q: i32) -> Vec<i32> {
    let base: Vec<i32> = match sym {
        "C" | "Si" | "Ge" | "Sn" | "Pb" => vec![4],
        "N" => vec![3],
        "P" | "As" => vec![3, 5],
        "O" => vec![2],
        "S" | "Se" | "Te" => vec![2, 4, 6],
        "B" | "Al" => vec![3],
        "H" | "F" | "Cl" | "Br" | "I" => vec![1],
        s => match element(s) {
            Some(i) if ELEMENTS[i].2 > 0 => vec![ELEMENTS[i].2],
            _ => vec![],
        },
    };
    let shift = match sym {
        "C" | "Si" | "H" => -q.abs(),
        "B" | "Al" => -q,
        _ => q,
    };
    base.into_iter().map(|v| v + shift).filter(|v| *v >= 0).collect()
}

struct Build<'a> {
    d: Doc,
    ext: i32,
    formula: Vec<bool>,
    fixed_bond: Vec<bool>,
    choices: &'a [usize],
    next: usize,
    penalty: f32,
}

impl Build<'_> {
    fn used(&self, i: usize) -> i32 {
        let bonds: i32 = self
            .d
            .bonds
            .iter()
            .filter(|b| b.0 == i || b.1 == i)
            .map(|b| i32::from(b.2.min(3)))
            .sum();
        bonds + if i == 0 { self.ext } else { 0 } + i32::from(self.d.atoms[i].fixed_h.unwrap_or(0))
    }
    fn free(&self, i: usize) -> i32 {
        let a = &self.d.atoms[i];
        let levels = allowed(&a.e, a.q);
        if levels.is_empty() {
            return 0;
        }
        let used = self.used(i);
        match levels.iter().find(|&&v| v >= used) {
            Some(v) => v - used,
            None => levels.last().unwrap() - used,
        }
    }
    fn can_raise(&self, i: usize) -> bool {
        let a = &self.d.atoms[i];
        allowed(&a.e, a.q).last().is_some_and(|&m| self.used(i) < m)
    }
    fn dir(&self, parent: usize) -> V {
        let center = self.d.atoms[parent].p;
        let mut dirs: Vec<V> = self
            .d
            .bonds
            .iter()
            .filter(|b| b.0 == parent || b.1 == parent)
            .map(|b| (self.d.atoms[b.0 + b.1 - parent].p - center).normalized())
            .collect();
        if parent == 0 && self.ext > 0 {
            dirs.push(V::new(-1., 0.))
        }
        let clearance = |v: V| {
            let p = center + v * L;
            self.d
                .atoms
                .iter()
                .map(|a| (a.p - p).length())
                .fold(f32::MAX, f32::min)
        };
        match dirs.len() {
            0 => V::new(1., 0.),
            1 => {
                let t = dirs[0].angle();
                let a = V::angled(t + 2. * std::f32::consts::FRAC_PI_3);
                let b = V::angled(t - 2. * std::f32::consts::FRAC_PI_3);
                if clearance(b) > clearance(a) + 0.5 {
                    b
                } else {
                    a
                }
            }
            _ => {
                let mut angles: Vec<f32> = dirs.iter().map(|v| v.angle()).collect();
                angles.sort_by(f32::total_cmp);
                angles.push(angles[0] + std::f32::consts::TAU);
                let w = angles
                    .windows(2)
                    .max_by(|x, y| (x[1] - x[0]).total_cmp(&(y[1] - y[0])))
                    .unwrap();
                V::angled((w[0] + w[1]) * 0.5)
            }
        }
    }
    fn atom(&mut self, sym: &str, parent: Option<usize>) -> usize {
        let p = parent.map_or(V::ZERO, |t| self.d.atoms[t].p + self.dir(t) * L);
        let i = self.d.add(p, sym);
        self.d.atoms[i].fixed_h = Some(0);
        self.formula.push(true);
        if let Some(t) = parent {
            self.d.bonds.push(Bond(t, i, 1));
            self.fixed_bond.push(false)
        }
        i
    }
    fn graft(&mut self, f: &Frag, parent: Option<usize>) -> usize {
        let (frag, _) = frag_doc(f, false);
        let (origin, angle) = match parent {
            Some(t) => {
                let dir = self.dir(t);
                (self.d.atoms[t].p + dir * L, dir.angle())
            }
            None => (V::ZERO, 0.),
        };
        let overlap = |mirror: bool| {
            frag.atoms
                .iter()
                .map(|a| {
                    let p = origin + rotate(a.p, angle, mirror);
                    self.d.atoms.iter().filter(|b| (b.p - p).length() < 0.7 * L).count()
                })
                .sum::<usize>()
        };
        let mirror = overlap(true) < overlap(false);
        let base = self.d.atoms.len();
        for a in &frag.atoms {
            let mut a = a.clone();
            a.p = origin + rotate(a.p, angle, mirror);
            self.d.atoms.push(a);
            self.formula.push(false)
        }
        for b in &frag.bonds {
            self.d.bonds.push(Bond(b.0 + base, b.1 + base, b.2));
            self.fixed_bond.push(true)
        }
        if let Some(t) = parent {
            self.d.bonds.push(Bond(t, base, 1));
            self.fixed_bond.push(true)
        }
        base
    }
    fn give_h(&mut self, group: &[usize], n: u32) {
        let mut left = n as i32;
        for &i in group.iter().rev() {
            let cap = self.free(i).max(0).min(left);
            let a = &mut self.d.atoms[i];
            a.fixed_h = Some(a.fixed_h.unwrap_or(0) + cap as u8);
            left -= cap
        }
        if left > 0 {
            if let Some(&i) = group.last() {
                let a = &mut self.d.atoms[i];
                a.fixed_h = Some(a.fixed_h.unwrap_or(0) + left as u8)
            }
        }
    }
    fn target(&mut self, backbone: &mut Vec<usize>) -> Option<Option<usize>> {
        if backbone.is_empty() {
            return Some(None);
        }
        let c = self.choices.get(self.next).copied().unwrap_or(0);
        self.next += 1;
        if c >= backbone.len() {
            return None;
        }
        if c > 0 {
            self.penalty += 0.3 * c as f32;
            backbone.truncate(backbone.len() - c)
        }
        Some(backbone.last().copied())
    }
    fn run(&mut self, units: &[Unit], backbone: &mut Vec<usize>, pending: &mut u32) -> Option<()> {
        let mut last: Vec<usize> = vec![];
        for u in units {
            match u {
                Unit::H(iso, n) if *iso != 0 => {
                    let t = *backbone.last()?;
                    for _ in 0..*n {
                        let h = self.atom("H", Some(t));
                        self.d.atoms[h].isotope = *iso;
                        self.d.atoms[h].fixed_h = None;
                        self.formula[h] = false;
                    }
                }
                Unit::H(_, n) => {
                    if last.is_empty() {
                        *pending += n
                    } else {
                        let group = last.clone();
                        self.give_h(&group, *n)
                    }
                }
                Unit::Elem(sym, iso, n) => {
                    let t = self.target(backbone)?;
                    let mut group = vec![];
                    match t {
                        None => {
                            let mut prev = None;
                            for _ in 0..*n {
                                let i = self.atom(sym, prev);
                                group.push(i);
                                prev = Some(i)
                            }
                            backbone.extend(&group);
                        }
                        Some(t) => {
                            for _ in 0..*n {
                                group.push(self.atom(sym, Some(t)))
                            }
                            if allowed(sym, 0).last().is_none_or(|&v| v > 1) {
                                backbone.push(*group.last().unwrap());
                                if *n > 1 {
                                    // `XO2R`: R goes on X unless the valences say otherwise.
                                    backbone.push(t)
                                }
                            }
                        }
                    }
                    self.d.atoms[group[0]].isotope = *iso;
                    if *pending > 0 {
                        self.give_h(&group, std::mem::take(pending))
                    }
                    last = group
                }
                Unit::Nick(name, n) => {
                    let f = fragment(name)?;
                    let t = self.target(backbone)?;
                    let mut group = vec![];
                    for _ in 0..*n {
                        group.push(self.graft(&f, t))
                    }
                    if t.is_none() {
                        backbone.push(group[0])
                    }
                    last = group
                }
                Unit::Group(inner, n) => {
                    let t = self.target(backbone)??;
                    for _ in 0..*n {
                        let mut sub = vec![t];
                        let mut p = 0;
                        self.run(inner, &mut sub, &mut p)?;
                        if p > 0 {
                            return None;
                        }
                    }
                    last = vec![]
                }
            }
        }
        Some(())
    }
    fn saturate(&mut self) {
        let skip = |b: &Build, k: usize| {
            let Bond(a, c, o) = b.d.bonds[k];
            b.fixed_bond[k] || o >= 3 || !b.formula[a] || !b.formula[c]
        };
        for _ in 0..64 {
            let mut changed = false;
            for k in 0..self.d.bonds.len() {
                let Bond(a, c, _) = self.d.bonds[k];
                if !skip(self, k) && self.free(a) > 0 && self.free(c) > 0 {
                    self.d.bonds[k].2 += 1;
                    changed = true;
                    break;
                }
            }
            if !changed {
                for k in 0..self.d.bonds.len() {
                    let Bond(a, c, _) = self.d.bonds[k];
                    if skip(self, k) {
                        continue;
                    }
                    let up = |x: usize, y: usize| self.free(y) > 0 && self.free(x) == 0 && self.can_raise(x);
                    if up(a, c) || up(c, a) {
                        self.d.bonds[k].2 += 1;
                        changed = true;
                        break;
                    }
                }
            }
            if !changed {
                break;
            }
        }
    }
    fn score(&self) -> f32 {
        let mut s = self.penalty;
        for i in 0..self.d.atoms.len() {
            if self.formula[i] {
                s += self.free(i).abs() as f32
            } else if let Some(&m) = allowed(&self.d.atoms[i].e, self.d.atoms[i].q).last() {
                s += (self.used(i) - m).max(0) as f32
            }
        }
        s
    }
}

fn decisions(units: &[Unit]) -> usize {
    units.iter().filter(|u| !matches!(u, Unit::H(..))).count().saturating_sub(1)
}

fn build(units: &[Unit], ext: i32, charge: i32) -> Option<(Doc, f32)> {
    let n = decisions(units).min(6);
    let mut best: Option<(Doc, f32)> = None;
    let total = 3usize.pow(n as u32);
    for code in 0..total {
        let mut choices = vec![0usize; n + 1];
        let mut c = code;
        for x in choices.iter_mut().skip(1).take(n) {
            *x = c % 3;
            c /= 3
        }
        let mut b = Build {
            d: Doc::default(),
            ext,
            formula: vec![],
            fixed_bond: vec![],
            choices: &choices,
            next: 0,
            penalty: 0.,
        };
        let mut backbone = vec![];
        let mut pending = 0;
        if b.run(units, &mut backbone, &mut pending).is_none() || pending > 0 || b.d.atoms.is_empty() {
            continue;
        }
        b.saturate();
        if charge != 0 {
            let candidates = (0..b.d.atoms.len()).filter(|&i| b.formula[i]);
            let pick = if charge > 0 {
                candidates.min_by_key(|&i| b.free(i))
            } else {
                candidates.max_by_key(|&i| b.free(i))
            };
            let i = pick.unwrap_or(0);
            b.d.atoms[i].q = charge;
        }
        let s = b.score();
        if best.as_ref().is_none_or(|x| s < x.1 - 1e-4) {
            best = Some((b.d, s))
        }
        if s == 0. {
            break;
        }
    }
    best
}

// ---------------------------------------------------------------------------
// Parsing
// ---------------------------------------------------------------------------

/// Keyed by the monomer library in use as well as the label: a residue
/// label means what the library says (document and user monomers), and
/// under `cfg(test)` each test thread has its own library (verify-14: a
/// parse cached under another thread's document monomer of the same name
/// gave the fuzz the wrong formula).
type ParseCache = Mutex<HashMap<(String, usize, i32, usize), Parsed>>;
fn cache() -> &'static ParseCache {
    static CACHE: OnceLock<ParseCache> = OnceLock::new();
    CACHE.get_or_init(Default::default)
}
/// Drops cached parses after the nickname table changes.
pub fn forget_cache() {
    cache().lock().unwrap().clear()
}

/// Parses label text assuming one attached bond.
pub fn parse(label: &str) -> Parsed {
    parse_ctx(label, 1, 1)
}

/// Parses label text for an atom with `bonds` bonds whose orders sum to `ext`.
pub fn parse_ctx(label: &str, bonds: usize, ext: i32) -> Parsed {
    let key = (label.to_string(), bonds, ext, crate::monomers::library_key(crate::monomers::global()));
    if let Some(p) = cache().lock().unwrap().get(&key) {
        return p.clone();
    }
    let p = parse_uncached(label, bonds, ext);
    let mut c = cache().lock().unwrap();
    if c.len() > 4096 {
        c.clear()
    }
    c.insert(key, p.clone());
    p
}

fn simple_parsed(kind: LabelKind, text: &str) -> Parsed {
    Parsed {
        kind,
        tokens: vec![text.into()],
        attach: 0,
        expansion: None,
        second: None,
        charge: 0,
        charge_text: String::new(),
    }
}

fn parse_uncached(label: &str, bonds: usize, ext: i32) -> Parsed {
    let s = normalize(label);
    if s.is_empty() || label.contains('\n') {
        return simple_parsed(LabelKind::Text, label);
    }
    let nick = crate::nicknames::nickname(&s).is_some();
    if plain_element(&s) && (!nick || bonds != 1) {
        return simple_parsed(LabelKind::Element, &s);
    }
    if nick {
        if let Some(f) = fragment(&s) {
            let (mut doc, second) = frag_doc(&f, bonds >= 2);
            // A lone residue (a sequence of one with its termini hidden) is
            // the free amino acid or nucleotide, not a radical (review-12).
            if bonds == 0 && !crate::residue_lib::is_residue_label(&s) {
                // An unused attachment stays open: the label means the group itself.
                let v = doc.valences()[0];
                let root = &mut doc.atoms[0];
                root.fixed_h = Some(root.inferred(v + 1).clamp(0, 9) as u8)
            }
            return Parsed {
                tokens: spelled(&s, &doc, ext).unwrap_or_else(|| vec![s.clone()]),
                expansion: Some(doc),
                second,
                ..simple_parsed(LabelKind::Nickname, &s)
            };
        }
    }
    if nick && bonds == 0 {
        // A nickname without attachment point (S8) is a whole molecule (R7-4).
        if let Some(doc) = crate::nickname_whole::whole(&s) {
            return Parsed {
                expansion: Some(doc),
                ..simple_parsed(LabelKind::Nickname, &s)
            };
        }
    }
    if generic(&s) {
        return simple_parsed(LabelKind::Generic, &s);
    }
    let (body, charge, charge_text) = split_charge(&s);
    let chars: Vec<char> = body.chars().collect();
    let nicks = crate::nicknames::longest_first();
    let Some(lexed) = lex(&chars, &mut 0, 0, &nicks).filter(|x| !x.is_empty()) else {
        return simple_parsed(LabelKind::Text, label);
    };
    let tokens: Vec<String> = lexed.iter().map(|x| x.1.clone()).collect();
    let units: Vec<Unit> = lexed.into_iter().map(|x| x.0).collect();
    let first_heavy = |u: &[Unit]| u.iter().position(|x| !matches!(x, Unit::H(..)));
    let forward = build(&units, ext, charge);
    let mut reversed_units = units.clone();
    reversed_units.reverse();
    let backward = if units.len() > 1 {
        build(&reversed_units, ext, charge).map(|(d, s)| (d, s + 0.05))
    } else {
        None
    };
    let (doc, attach) = match (forward, backward) {
        (Some(f), Some(b)) if b.1 < f.1 => (b.0, units.len() - 1 - first_heavy(&reversed_units).unwrap_or(0)),
        (Some(f), _) => (f.0, first_heavy(&units).unwrap_or(0)),
        (None, Some(b)) => (b.0, units.len() - 1 - first_heavy(&reversed_units).unwrap_or(0)),
        (None, None) => return simple_parsed(LabelKind::Text, label),
    };
    Parsed {
        kind: LabelKind::Formula,
        tokens,
        attach,
        expansion: Some(doc),
        second: None,
        charge,
        charge_text,
    }
}

fn capped_formula(frag: &Doc) -> String {
    let mut d = frag.clone();
    let star = d.add(V::new(-L, 0.), "*");
    d.link(0, star, 1);
    d.analyze().formula()
}

/// Display tokens for a nickname that is also a formula spelling (`CO2Me`,
/// `NHBoc`, `CF3`), so that it can be reversed like a formula label.
fn spelled(name: &str, frag: &Doc, ext: i32) -> Option<Vec<String>> {
    let nicks: Vec<String> = crate::nicknames::longest_first()
        .into_iter()
        .filter(|n| n != name)
        .collect();
    let chars: Vec<char> = name.chars().collect();
    let lexed = lex(&chars, &mut 0, 0, &nicks)?;
    if lexed.len() < 2 || matches!(lexed[0].0, Unit::H(..)) {
        return None;
    }
    let units: Vec<Unit> = lexed.iter().map(|x| x.0.clone()).collect();
    let (built, _) = build(&units, ext.max(1), 0)?;
    (capped_formula(&built) == capped_formula(frag)).then(|| lexed.into_iter().map(|x| x.1).collect())
}

/// A label that is a single heavy atom with hydrogens (`OH`, `NH2`, `13CH3`,
/// `NH3+`) or a hydrogen isotope (`D`, `T`). Such labels are stored as the
/// element so that hydrogens stay automatic.
#[derive(Clone, Debug, PartialEq)]
pub struct Simple {
    pub e: String,
    pub isotope: u16,
    pub q: i32,
    pub h: Option<u32>,
}
pub fn simple(label: &str) -> Option<Simple> {
    let s = normalize(label);
    match s.as_str() {
        "D" => {
            return Some(Simple { e: "H".into(), isotope: 2, q: 0, h: None })
        }
        "T" => {
            return Some(Simple { e: "H".into(), isotope: 3, q: 0, h: None })
        }
        _ => {}
    }
    if plain_element(&s) || crate::nicknames::nickname(&s).is_some() || generic(&s) {
        return None;
    }
    let (body, q, _) = split_charge(&s);
    let chars: Vec<char> = body.chars().collect();
    let units = lex(&chars, &mut 0, 0, &[])?;
    let mut heavy = None;
    let mut h = 0;
    for (u, _) in units {
        match u {
            Unit::Elem(e, iso, 1) if heavy.is_none() => heavy = Some((e, iso)),
            Unit::H(0, n) => h += n,
            _ => return None,
        }
    }
    let (e, isotope) = heavy?;
    if isotope != 0 && crate::isotopes::isotope_mass(&e, isotope).is_none() {
        return None;
    }
    Some(Simple { e, isotope, q, h: (h > 0).then_some(h) })
}

// ---------------------------------------------------------------------------
// Expansion
// ---------------------------------------------------------------------------

fn away(d: &Doc, i: usize) -> V {
    let sum: V = d
        .bonds
        .iter()
        .filter(|b| b.0 == i || b.1 == i)
        .map(|b| (d.atoms[b.0 + b.1 - i].p - d.atoms[i].p).normalized())
        .fold(V::ZERO, |a, b| a + b);
    if sum.length() < 0.1 {
        if d.bonds.iter().any(|b| b.0 == i || b.1 == i) {
            let b = d.bonds.iter().find(|b| b.0 == i || b.1 == i).unwrap();
            return (d.atoms[b.0 + b.1 - i].p - d.atoms[i].p).normalized().rot90();
        }
        return V::new(1., 0.);
    }
    -sum.normalized()
}

/// Replaces atom `i` with the root of `frag` and appends the rest. Returns the
/// indices of the appended atoms.
fn graft_label(d: &mut Doc, i: usize, frag: &Doc, second: Option<usize>) -> Vec<usize> {
    let dir = away(d, i);
    let angle = dir.angle();
    let center = d.atoms[i].p;
    // Fragments are built at the default length; place them at the
    // document's fixed bond length.
    let k = d.bond_length() / L;
    let overlap = |mirror: bool| {
        frag.atoms
            .iter()
            .skip(1)
            .map(|a| {
                let p = center + rotate(a.p * k, angle, mirror);
                d.atoms.iter().filter(|b| (b.p - p).length() < 0.7 * L * k).count()
            })
            .sum::<usize>()
    };
    let mirror = overlap(true) < overlap(false);
    let base = d.atoms.len();
    let mut index = vec![i];
    for a in frag.atoms.iter().skip(1) {
        index.push(d.atoms.len());
        let mut a = a.clone();
        a.p = center + rotate(a.p * k, angle, mirror);
        d.atoms.push(a)
    }
    let root = &frag.atoms[0];
    let atom = &mut d.atoms[i];
    atom.e = root.e.clone();
    atom.isotope = root.isotope;
    atom.q += root.q;
    atom.fixed_h = root.fixed_h;
    atom.radical = root.radical;
    if let Some(s) = second {
        let mut external = d
            .bonds
            .iter()
            .enumerate()
            .filter(|(_, b)| b.0 == i || b.1 == i)
            .map(|(k, _)| k);
        if let (Some(_), Some(k)) = (external.next(), external.next()) {
            let b = &mut d.bonds[k];
            if b.0 == i {
                b.0 = index[s]
            } else {
                b.1 = index[s]
            }
        }
    }
    for b in &frag.bonds {
        d.bonds.push(Bond(index[b.0], index[b.1], b.2))
    }
    (base..d.atoms.len()).collect()
}

fn degree(d: &Doc, i: usize) -> usize {
    d.bonds.iter().filter(|b| b.0 == i || b.1 == i).count()
}
/// `Doc::valences()[i]` for one atom, without computing every atom's valence
/// (labels are laid out on every frame).
fn valence(d: &Doc, i: usize) -> i32 {
    d.bonds
        .iter()
        .filter(|b| b.0 == i || b.1 == i)
        .map(|b| (crate::model::bond_order(b.2) * 2.).round() as i32)
        .sum::<i32>()
        / 2
}

/// Expands every nickname and formula label. Returns the expanded drawing and,
/// for each of its atoms, the index of the atom it came from. Labels that do
/// not parse become `R` so that analysis reports them. `None` when nothing
/// needs expanding.
pub fn expand_all(doc: &Doc) -> Option<(Doc, Vec<usize>)> {
    let ids: Vec<usize> = (0..doc.atoms.len()).filter(|&i| is_label(doc, i)).collect();
    if ids.is_empty() {
        return None;
    }
    let vals = doc.valences();
    let mut d = doc.clone();
    let mut origin: Vec<usize> = (0..doc.atoms.len()).collect();
    // A biopolymer residue is expanded through its backbone (R12-H2).
    let mut plan = crate::biopoly::Plan::new(doc);
    let mut chains: Option<Vec<crate::biopoly::Chain>> = None;
    for i in ids {
        // A chain end with no terminus drawn has one bond, which belongs on
        // the label's second attachment point (review-12).
        let to_second = plan.apply(&mut d, i);
        let ext = to_second.then(|| d.bonds.iter().position(|b| b.0 == i || b.1 == i)).flatten();
        // Read with both attachment points open: the free one becomes the
        // residue's own NH2 (or 5'-OH) through its valence.
        // A lone residue with its termini hidden is the free monomer (R13-8):
        // read as bonded once, its open end takes H through its valence and
        // the other end keeps the label's own cap, not a radical.
        let bonds = match (ext, degree(doc, i)) {
            (Some(_), _) => 2,
            (None, 0) if crate::biopoly::is_residue(doc, i) => 1,
            (None, n) if n >= 2 && plan.open_c_end(i) => 1,
            (None, n) => n,
        };
        let p = parse_ctx(&doc.atoms[i].e, bonds, vals[i]);
        match p.expansion {
            Some(frag) => {
                let added = graft_label(&mut d, i, &frag, p.second);
                if let (Some(k), Some(s)) = (ext, p.second.filter(|&s| s > 0)) {
                    if let Some(&target) = added.get(s - 1) {
                        let b = &mut d.bonds[k];
                        if b.0 == i {
                            b.0 = target
                        } else {
                            b.1 = target
                        }
                    }
                }
                origin.extend(added.iter().map(|_| i))
            }
            None => {
                // An unknown monomer (`?`) stays out of the formula (R14-3).
                if crate::helm_extra::is_unknown(doc, i) {
                    crate::helm_extra::mark_unknown(&mut d, i);
                    let p = d.atoms[i].p;
                    let chains = chains.get_or_insert_with(|| crate::biopoly::chains(doc));
                    for cap in crate::helm_extra::hidden_end_caps_in(doc, i, chains) {
                        let a = d.add(p, cap);
                        d.link(i, a, 1);
                        origin.push(i);
                    }
                }
                d.atoms[i].e = "R".into()
            }
        }
    }
    // A disulfide drawn between two residues ends on their sulfurs (R12-H2).
    crate::biopoly::reattach(&mut d, doc, &mut origin);
    Some((d, origin))
}

pub fn has_custom(doc: &Doc) -> bool {
    (0..doc.atoms.len()).any(|i| is_label(doc, i))
}
/// True when atom `i` carries a nickname, formula, generic or text label in
/// its context. Element symbols that are also nicknames (`Ac`, `Pr`, `Ts`)
/// count as labels only with exactly one bond.
pub fn is_label(doc: &Doc, i: usize) -> bool {
    let e = &doc.atoms[i].e;
    custom(e) || plain_element(e) && crate::nicknames::nickname(e).is_some() && degree(doc, i) == 1
}

/// Drawing with all labels expanded, for exchange formats that need atoms:
/// residues keep their monomers' configuration and a group replaces the
/// drawn H terminus on its nitrogen (R19-P, `residue_export`).
pub fn expanded(doc: &Doc) -> Doc {
    crate::residue_export::expanded(doc)
}

/// [`expanded`] without the residues' configuration: for formula and
/// skeleton comparisons.
pub fn expanded_plain(doc: &Doc) -> Doc {
    expand_all(doc).map_or_else(|| doc.clone(), |x| x.0)
}

/// Human-readable warning for a label that cannot be interpreted.
pub fn warning(doc: &Doc, i: usize) -> Option<String> {
    let a = &doc.atoms[i];
    if !custom(&a.e) {
        return None;
    }
    let p = parse_ctx(&a.e, degree(doc, i), valence(doc, i));
    match p.kind {
        LabelKind::Text => Some(format!("Unrecognized label {}", a.e)),
        LabelKind::Generic => Some(format!("Generic label {} — verify manually", a.e)),
        _ => None,
    }
}

impl Doc {
    /// Sets atom `i` from typed label text, with valence-aware hydrogens.
    pub fn set_label(&mut self, i: usize, text: &str) {
        let text = text.trim();
        // A residue given another label no longer holds the aligned inner
        // labels kept from its ChemDraw fragment (R8-4).
        if self.atoms[i].e != text {
            crate::residue_labels::relabeled(self, i)
        }
        if text.is_empty() {
            let a = &mut self.atoms[i];
            a.relabel("C");
            a.q = 0;
            return;
        }
        let v = self.valences()[i];
        let a = &mut self.atoms[i];
        if let Some(x) = simple(text) {
            a.relabel(text);
            // "Automatically Rectify Hydrogens" on: the hydrogens follow the
            // valence whatever was typed (OH2 on a terminal carbon reads OH).
            // Off: the label keeps exactly the hydrogens typed ("O" stays O,
            // "OH2" keeps H2) and later bond changes do not adjust them.
            if !crate::prefs::label_options().1 {
                let h = x.h.unwrap_or(0);
                if a.inferred(v) != h as i32 || h > 0 {
                    a.fixed_h = Some(h.min(9) as u8)
                }
            }
            return;
        }
        let stored = normalize_display(text);
        a.relabel(&stored);
        if custom(&stored) {
            a.q = 0
        } else if plain_element(&stored) {
            // A typed element label gets automatic hydrogens again (none at
            // all with "Rectify hydrogens" off).
            a.fixed_h = None;
            if !crate::prefs::label_options().1 && a.inferred(v) != 0 {
                a.fixed_h = Some(0)
            }
        }
    }
    /// Expand Label: replaces a nickname or formula label with atoms and bonds.
    pub fn expand_label(&mut self, i: usize) -> crate::files::Result<()> {
        // A biopolymer residue is expanded through its backbone (R12-H2).
        let mut plan = crate::biopoly::Plan::new(self);
        self.expand_label_planned(i, &mut plan).map(|_| ())
    }
    /// `expand_label` with a backbone plan made once for several labels
    /// (Expand Residues: a plan made again after each residue no longer
    /// sees the residues already expanded, review-12). Returns the atoms
    /// added.
    pub fn expand_label_planned(&mut self, i: usize, plan: &mut crate::biopoly::Plan) -> crate::files::Result<Vec<usize>> {
        let a = self.atoms.get(i).ok_or("No such atom")?;
        if !is_label(self, i) {
            return Err("Not a nickname or formula label".into());
        }
        let (label, color, highlight) = (a.e.clone(), a.color, a.highlight);
        // A chain end with no terminus drawn has one bond, which belongs on
        // the label's second attachment point (review-12).
        let to_second = plan.apply(self, i);
        let ext = to_second.then(|| self.bonds.iter().position(|b| b.0 == i || b.1 == i)).flatten();
        let p = parse_ctx(&label, if ext.is_some() { 2 } else { degree(self, i) }, valence(self, i));
        let frag = p.expansion.ok_or_else(|| format!("Cannot expand label {label}"))?;
        let new = graft_label(self, i, &frag, p.second);
        if let (Some(k), Some(s)) = (ext, p.second.filter(|&s| s > 0)) {
            if let Some(&target) = new.get(s - 1) {
                let b = &mut self.bonds[k];
                if b.0 == i {
                    b.0 = target
                } else {
                    b.1 = target
                }
            }
        }
        let mut added = new.clone();
        added.push(i);
        // Highlight and bond colour carry over to the expanded atoms (WP-C).
        crate::colors::propagate(self, color, highlight, &added);
        let vals = self.valences();
        for j in added {
            let a = &mut self.atoms[j];
            if a.fixed_h.is_some_and(|h| i32::from(h) == a.inferred(vals[j])) {
                a.fixed_h = None
            }
        }
        Ok(new)
    }
    /// Contract Label: collapses `ids` (exactly one external bond) into one labeled atom.
    pub fn contract(&mut self, ids: &[usize], label: &str) -> crate::files::Result<usize> {
        let label = label.trim();
        if label.is_empty() || !storable(label) {
            return Err("Enter a label".into());
        }
        let inside = |k: usize| ids.contains(&k);
        let external: Vec<usize> = self
            .bonds
            .iter()
            .filter_map(|b| match (inside(b.0), inside(b.1)) {
                (true, false) => Some(b.0),
                (false, true) => Some(b.1),
                _ => None,
            })
            .collect();
        if external.len() != 1 {
            return Err("The selection must have exactly one bond to the rest of the structure".into());
        }
        let keep = external[0];
        let mut remove: Vec<usize> = ids.iter().copied().filter(|&k| k != keep).collect();
        // Removing atoms also removes attachment nodes left without atoms
        // (WP-H); count those too so the kept atom's new index is right.
        crate::attach::removal(self, &mut remove);
        remove.sort_unstable();
        remove.dedup();
        if remove.contains(&keep) {
            return Err("The selection must keep the attachment atom".into());
        }
        let a = &mut self.atoms[keep];
        a.relabel(label);
        a.q = 0;
        a.fixed_h = None;
        let shift = remove.iter().filter(|&&k| k < keep).count();
        self.remove(remove);
        Ok(keep - shift)
    }
}

/// Converts sub/superscript digits typed with F9/F10 back to plain text where the
/// meaning is unambiguous, keeping the label readable in files.
fn normalize_display(s: &str) -> String {
    let n = normalize(s);
    if parse(&n).kind == LabelKind::Formula || crate::nicknames::nickname(&n).is_some() {
        n
    } else {
        s.to_string()
    }
}

// ---------------------------------------------------------------------------
// Rendering
// ---------------------------------------------------------------------------

#[derive(Clone, Copy, PartialEq, Debug)]
enum Script {
    Normal,
    Sub,
    Sup,
}

fn pieces(token: &str) -> Vec<(String, Script)> {
    let mut out: Vec<(String, Script)> = vec![];
    let mut seen_letter = false;
    for c in token.chars() {
        let (ch, script) = match c {
            '₀'..='₉' | '₊' | '₋' => (normalize(&c.to_string()).chars().next().unwrap(), Script::Sub),
            '⁰'..='⁹' | '¹' | '²' | '³' | '⁺' | '⁻' => {
                (normalize(&c.to_string()).chars().next().unwrap(), Script::Sup)
            }
            '0'..='9' if seen_letter => (c, Script::Sub),
            '0'..='9' => (c, Script::Sup),
            '+' | '-' => (if c == '-' { '−' } else { '+' }, Script::Sup),
            ')' => {
                seen_letter = true;
                (c, Script::Normal)
            }
            _ => {
                seen_letter |= c.is_alphabetic();
                (c, Script::Normal)
            }
        };
        match out.last_mut() {
            Some(last) if last.1 == script => last.0.push(ch),
            _ => out.push((ch.to_string(), script)),
        }
    }
    out
}

fn char_width(c: char) -> f32 {
    match c {
        'A'..='Z' => if matches!(c, 'I') { 0.32 } else if matches!(c, 'M' | 'W') { 0.85 } else { 0.68 },
        'i' | 'l' | 'j' | 't' | 'f' | 'r' => 0.32,
        'm' | 'w' => 0.82,
        'a'..='z' => 0.54,
        '0'..='9' => 0.56,
        '(' | ')' => 0.36,
        _ => 0.6,
    }
}

fn piece_width(s: &str, size: f32) -> f32 {
    s.chars().map(char_width).sum::<f32>() * size
}

fn size_of(script: Script) -> f32 {
    if script == Script::Normal {
        18.
    } else {
        12.
    }
}

struct Layout {
    /// (center offset, text, font size, color) at label size 18, relative to the atom.
    glyphs: Vec<(V, String, f32, Color32)>,
    /// Horizontal extent of the attachment token and of the whole label.
    attach: (f32, f32),
    full: (f32, f32),
    lines: usize,
    /// Extra lines above the atom (Stacked Above).
    up: usize,
}

fn token_color(token: &str, colored: bool, ink: Color32) -> Color32 {
    let letters: String = token
        .chars()
        .skip_while(|c| !c.is_ascii_uppercase())
        .enumerate()
        .take_while(|(k, c)| *k == 0 || c.is_ascii_lowercase())
        .map(|x| x.1)
        .collect();
    let c = color(&letters);
    if colored && c != INK {
        c
    } else {
        ink
    }
}

/// Bonds at atom `i` as (neighbor, bond index), like `bonds::Graph::adj`.
fn neighbors(doc: &Doc, i: usize) -> Vec<(usize, usize)> {
    doc.bonds
        .iter()
        .enumerate()
        .filter(|(_, b)| b.0 == i || b.1 == i)
        .map(|(k, b)| (b.0 + b.1 - i, k))
        .collect()
}
fn layout(doc: &Doc, i: usize, colored: bool) -> Layout {
    layout_nb(doc, i, colored, &neighbors(doc, i))
}
/// Label layout given the bonds at the atom (`nb`), so that drawing every
/// label costs no scan over all bonds per label.
fn layout_nb(doc: &Doc, i: usize, colored: bool, nb: &[(usize, usize)]) -> Layout {
    let a = &doc.atoms[i];
    let ink = doc.style.color();
    if a.e.contains('\n') {
        let lines: Vec<&str> = a.e.lines().collect();
        let mut glyphs = vec![];
        let mut width: f32 = 0.;
        for (k, line) in lines.iter().enumerate() {
            let w = piece_width(line, 18.);
            width = width.max(w);
            glyphs.push((V::new(0., k as f32 * 20.), line.to_string(), 18., token_color(line, colored, ink)));
        }
        return Layout { glyphs, attach: (-width / 2., width / 2.), full: (-width / 2., width / 2.), lines: lines.len(), up: 0 };
    }
    let valence = nb
        .iter()
        .map(|&(_, k)| (crate::model::bond_order(doc.bonds[k].2) * 2.).round() as i32)
        .sum::<i32>()
        / 2;
    let align = crate::cdxml_attrs::align_of(doc, a);
    // Interpret Chemically off: the label is plain text, drawn as typed.
    // A standard residue in the one-letter style shows its code (R13-3).
    let p = if let Some(t) = crate::residue_lib::shown(doc, i) {
        simple_parsed(LabelKind::Text, &t)
    } else if crate::textfmt::plain(a) {
        simple_parsed(LabelKind::Text, &a.e)
    } else {
        parse_ctx(&a.e, nb.len(), valence)
    };
    let n = p.tokens.len();
    let mut order: Vec<usize> = (0..n).collect();
    let at_end = p.attach == 0 || p.attach + 1 == n;
    if n > 1 && p.attach + 1 == n {
        order.reverse()
    }
    let right: f32 = nb.iter().map(|&(j, _)| (doc.atoms[j].p - a.p).normalized().x).sum();
    let bonds = nb.len();
    let auto_align = crate::prefs::label_options().0;
    use crate::textfmt::LabelAlign;
    let reverse = match align {
        // Flush Right: the attachment token ends the label.
        LabelAlign::Right => true,
        LabelAlign::Auto => auto_align && bonds > 0 && right / bonds as f32 > 0.25,
        _ => false,
    };
    if n > 1 && at_end && reverse {
        order.reverse()
    }
    if matches!(align, LabelAlign::Above | LabelAlign::Below) && n > 1 {
        // Stacked Below (R7-1) puts the lines under the attachment token.
        let step = if align == LabelAlign::Below { 20. } else { -20. };
        // Stacked Above: the attachment token on the atom, the others in
        // lines above it, each centred.
        let ink = doc.style.color();
        let mut glyphs = vec![];
        let mut widest: f32 = 0.;
        for (line, &k) in order.iter().enumerate() {
            let mut x = 0.;
            let mut line_glyphs = vec![];
            for (t, s) in pieces(&p.tokens[k]) {
                let size = size_of(s);
                let w = piece_width(&t, size);
                let y = match s {
                    Script::Normal => 0.,
                    Script::Sub => 5.,
                    Script::Sup => -7.,
                } + step * line as f32;
                line_glyphs.push((V::new(x + w / 2., y), t, size, token_color(&p.tokens[k], colored, ink)));
                x += w
            }
            widest = widest.max(x);
            for g in &mut line_glyphs {
                g.0.x -= x / 2.
            }
            glyphs.extend(line_glyphs)
        }
        let first = order.first().map_or(0., |&k| {
            pieces(&p.tokens[k]).iter().map(|(t, s)| piece_width(t, size_of(*s))).sum::<f32>()
        });
        return Layout {
            glyphs,
            attach: (-first / 2., first / 2.),
            full: (-widest / 2., widest / 2.),
            lines: if align == LabelAlign::Below { n } else { 1 },
            up: if align == LabelAlign::Below { 0 } else { n - 1 },
        };
    }
    type Run = (usize, Vec<(String, Script)>, Color32);
    let mut runs: Vec<Run> = order
        .iter()
        .map(|&k| (k, pieces(&p.tokens[k]), token_color(&p.tokens[k], colored, ink)))
        .collect();
    let mut charge = p.charge_text.clone();
    let q = a.q;
    if q != 0 {
        charge = format!("{}{}", if q.abs() > 1 { q.abs().to_string() } else { String::new() }, if q > 0 { "+" } else { "-" });
    }
    if !charge.is_empty() {
        let c = runs.last().map_or(ink, |r| r.2);
        let text: String = charge.chars().map(|c| if c == '-' { '−' } else { c }).collect();
        runs.push((usize::MAX, vec![(text, Script::Sup)], c));
    }
    let mut x = 0.;
    let mut glyphs = vec![];
    let mut attach = None;
    for (k, ps, c) in &runs {
        let start = x;
        for (t, s) in ps {
            let size = size_of(*s);
            let w = piece_width(t, size);
            let y = match s {
                Script::Normal => 0.,
                Script::Sub => 5.,
                Script::Sup => -7.,
            };
            glyphs.push((V::new(x + w / 2., y), t.clone(), size, *c));
            x += w
        }
        if *k == p.attach {
            attach = Some((start, x))
        }
    }
    let (a0, a1) = attach.unwrap_or((0., x));
    // Centered: the whole label is centred on the atom.
    let shift = if align == crate::textfmt::LabelAlign::Center {
        -x / 2.
    } else {
        -(a0 + a1) / 2.
    };
    for g in &mut glyphs {
        g.0.x += shift
    }
    Layout { glyphs, attach: (a0 + shift, a1 + shift), full: (shift, x + shift), lines: 1, up: 0 }
}

/// Text marks for a nickname, formula, generic or free-text label, given
/// the bonds at the atom (see `layout_nb`).
pub fn label_marks_nb(doc: &Doc, i: usize, colored: bool, nb: &[(usize, usize)]) -> Vec<Mark> {
    let a = &doc.atoms[i];
    let s = doc.style.label / 18.;
    let mut marks: Vec<Mark> = layout_nb(doc, i, colored, nb)
        .glyphs
        .into_iter()
        .map(|(v, t, size, c)| Mark::Text(a.p + v * s, t, size * s, c))
        .collect();
    crate::textfmt::style_marks(a, doc.style.label, &mut marks);
    marks
}

/// Distance from atom `i` along unit direction `d` at which a bond should stop.
/// Takes the bonds at the atom (`nb`, see `layout_nb`).
pub fn clip_nb(doc: &Doc, i: usize, d: V, nb: &[(usize, usize)]) -> f32 {
    // A label kept as ChemDraw wrote it clips by its characters (R8-T).
    if let Some(t) = crate::labeltext::clip(doc, i, d) {
        return t;
    }
    let a = &doc.atoms[i];
    // Document Settings ▸ Margin Width widens (or narrows) the clearance
    // along the bond (WP-G).
    // Object Settings may override it per atom (R4-3).
    let extra = crate::objsettings::atom_style(doc, i).margin_width - crate::style::MARGIN_WIDTH;
    if !custom(&a.e) && !crate::textfmt::plain(a) || crate::query::relabeled(a) {
        return (doc.style.label * crate::query::trim(a) + extra).max(0.);
    }
    let s = doc.style.label / 18.;
    // A rotated label (WP-E) clips in its own frame.
    let d = crate::gestures::unturn(a, d);
    let l = layout_nb(doc, i, false, nb);
    let (mut x0, mut x1) = l.attach;
    if d.x > 0.5 && l.full.1 > x1 + 1. {
        x1 = l.full.1
    }
    if d.x < -0.5 && l.full.0 < x0 - 1. {
        x0 = l.full.0
    }
    let hx = if d.x >= 0. { x1 } else { -x0 } + 2.;
    let hy = if d.y > 0. {
        10. + 20. * (l.lines - 1) as f32
    } else {
        10. + 20. * l.up as f32
    };
    let t = (hx / d.x.abs().max(1e-4)).min(hy / d.y.abs().max(1e-4));
    (t * s + extra).max(0.)
}

/// Centre (offset from the atom) and half size of character `k` of the
/// drawn label of atom `i`, counted in reading order as ChemDraw's
/// `BeginAttach`/`EndAttach` count it (R8-4). None for a one-character or
/// rotated label, or an index past the end.
pub fn char_box(doc: &Doc, i: usize, k: usize, nb: &[(usize, usize)]) -> Option<(V, V)> {
    let a = doc.atoms.get(i)?;
    if !custom(&a.e) && !crate::textfmt::plain(a) || crate::query::relabeled(a) || !crate::gestures::is_upright(&a.label_angle) {
        return None;
    }
    let s = doc.style.label / 18.;
    let l = layout_nb(doc, i, false, nb);
    let mut glyphs = l.glyphs;
    // Reading order: line by line, left to right.
    glyphs.sort_by(|p, q| (p.0.y / 10.).round().total_cmp(&(q.0.y / 10.).round()).then(p.0.x.total_cmp(&q.0.x)));
    let count: usize = glyphs.iter().map(|g| g.1.chars().count()).sum();
    if count < 2 {
        return None;
    }
    let mut seen = 0;
    for (c, text, size, _) in glyphs {
        let n = text.chars().count();
        if k < seen + n {
            let mut x = c.x - piece_width(&text, size) / 2.;
            for ch in text.chars().take(k - seen) {
                x += char_width(ch) * size
            }
            let w = text.chars().nth(k - seen).map_or(0.6, char_width) * size;
            return Some((V::new(x + w / 2., c.y) * s, V::new(w / 2. + 2., 10.) * s));
        }
        seen += n
    }
    None
}

/// Direction for a new bond drawn from a multi-token label: horizontal from the
/// end of the label, then vertical from the middle. `None` keeps the default.
pub fn sprout(doc: &Doc, i: usize) -> Option<V> {
    let a = doc.atoms.get(i)?;
    if !custom(&a.e) || degree(doc, i) == 0 {
        return None;
    }
    let l = layout(doc, i, false);
    let dirs: Vec<V> = doc
        .bonds
        .iter()
        .filter(|b| b.0 == i || b.1 == i)
        .map(|b| (doc.atoms[b.0 + b.1 - i].p - a.p).normalized())
        .collect();
    let taken = |v: V| dirs.iter().any(|d| d.dot(v) > 0.8);
    let end = if l.full.1 > l.attach.1 + 1. {
        V::new(1., 0.)
    } else if l.full.0 < l.attach.0 - 1. {
        V::new(-1., 0.)
    } else {
        return None;
    };
    [end, V::new(0., -1.), V::new(0., 1.)]
        .into_iter()
        .find(|v| !taken(*v))
        .map(|v| a.p + v * doc.bond_len())
}

impl Doc {
    fn bond_len(&self) -> f32 {
        self.bond_length()
    }
}

// ---------------------------------------------------------------------------
// Editor state and UI
// ---------------------------------------------------------------------------

#[derive(Default)]
pub struct LabelState {
    pub edit: Option<InlineEdit>,
    /// Last label typed in the label editor (for repeat-label clicks).
    pub last: String,
    snap: Option<Snap>,
    pub chooser: Option<Chooser>,
    pub contract: Option<String>,
    pub define: Option<(String, Option<String>)>,
}
impl LabelState {
    pub fn modal_open(&self) -> bool {
        self.chooser.is_some() || self.contract.is_some() || self.define.is_some()
    }
}
pub struct InlineEdit {
    pub atom: usize,
    pub text: String,
    original: String,
    focus: bool,
    sub: bool,
    sup: bool,
}
struct Snap {
    atom: usize,
    doc: Doc,
    undo: usize,
    time: f64,
}
pub struct Chooser {
    pub query: String,
    pub picked: usize,
    pub targets: Vec<usize>,
    pub read_only: bool,
    focus: bool,
    /// Section shown (R6-2); `None` lists every section.
    pub group: Option<crate::nicknames::Group>,
}

/// Choose Nickname order: section by section (alkyl, aryl, functional,
/// protecting groups, amino acids, nucleotides, linkers, my nicknames),
/// alphabetical inside each, optionally one section only.
pub fn chooser_order(group: Option<crate::nicknames::Group>) -> Vec<String> {
    crate::nicknames::grouped()
        .into_iter()
        .filter(|g| group.is_none_or(|x| x == g.0))
        .flat_map(|g| g.1)
        .collect()
}

/// Index of the first name that starts with `typed` (case-insensitive), else
/// the first that contains it.
pub fn jump(names: &[String], typed: &str) -> Option<usize> {
    let t = typed.to_lowercase();
    if t.is_empty() {
        return (!names.is_empty()).then_some(0);
    }
    names
        .iter()
        .position(|n| n.to_lowercase().starts_with(&t))
        .or_else(|| names.iter().position(|n| n.to_lowercase().contains(&t)))
}

fn sub_char(c: char) -> char {
    match c {
        '0'..='9' => char::from_u32('₀' as u32 + (c as u32 - '0' as u32)).unwrap(),
        '+' => '₊',
        '-' => '₋',
        c => c,
    }
}
fn sup_char(c: char) -> char {
    match c {
        '0' => '⁰',
        '1' => '¹',
        '2' => '²',
        '3' => '³',
        '4'..='9' => char::from_u32('⁴' as u32 + (c as u32 - '4' as u32)).unwrap(),
        '+' => '⁺',
        '-' => '⁻',
        c => c,
    }
}

const EDITOR_ID: &str = "bondpaper-inline-label";

impl Editor {
    fn label_targets(&self) -> Vec<usize> {
        if !self.selection.atoms.is_empty() {
            return self.selection.atoms.clone();
        }
        self.hotspot
            .and_then(|p| self.doc.near(p, 12.))
            .into_iter()
            .collect()
    }
    /// Applies label text to atoms as one undo step.
    pub fn apply_label(&mut self, ids: &[usize], text: &str) {
        let mut d = self.doc.clone();
        for &i in ids {
            if i < d.atoms.len() {
                d.set_label(i, text)
            }
        }
        self.change(d);
        if !text.trim().is_empty() {
            self.labels.last = text.trim().to_string()
        }
    }
    pub fn open_label_editor(&mut self, i: usize) {
        if i >= self.doc.atoms.len() {
            return;
        }
        let e = &self.doc.atoms[i].e;
        let text = if e == "C" { String::new() } else { e.clone() };
        self.labels.edit = Some(InlineEdit {
            atom: i,
            original: text.clone(),
            text,
            focus: true,
            sub: false,
            sup: false,
        });
    }
    pub fn commit_label(&mut self) {
        if let Some(edit) = self.labels.edit.take() {
            if edit.atom >= self.doc.atoms.len() {
                return;
            }
            let current = &self.doc.atoms[edit.atom].e;
            let unchanged = edit.text.trim() == current || edit.text.trim().is_empty() && current == "C";
            if !unchanged {
                self.apply_label(&[edit.atom], &edit.text)
            }
        }
    }
    fn restore(&mut self, snap: Snap) {
        if self.undo.len() >= snap.undo {
            self.undo.truncate(snap.undo);
            self.doc = snap.doc;
            self.redo.clear();
        }
    }
    pub fn repeat_label(&mut self, i: usize) {
        if self.labels.last.is_empty() {
            self.status = "No label typed yet".into();
            return;
        }
        let last = self.labels.last.clone();
        self.apply_label(&[i], &last)
    }
    pub fn choose_nickname(&mut self, read_only: bool) {
        let targets = self.label_targets();
        self.labels.chooser = Some(Chooser {
            query: String::new(),
            picked: 0,
            targets,
            read_only,
            focus: true,
            group: None,
        })
    }
    pub fn expand_labels(&mut self) {
        let mut ids = self.label_targets();
        if ids.is_empty() {
            ids = (0..self.doc.atoms.len()).collect()
        }
        let mut d = self.doc.clone();
        let mut count = 0;
        let mut ids: Vec<usize> = ids.into_iter().filter(|&i| is_label(&d, i)).collect();
        ids.sort_unstable();
        for i in ids {
            match d.expand_label(i) {
                Ok(()) => count += 1,
                Err(e) => self.status = e,
            }
        }
        if count > 0 {
            self.status = format!("Expanded {count} label{}", if count == 1 { "" } else { "s" });
            self.selection = Default::default();
            self.change(d)
        } else if self.status.is_empty() || !self.status.starts_with("Cannot") {
            self.status = "Select a nickname or formula label".into()
        }
    }
    pub fn contract_selection(&mut self, label: &str) -> bool {
        let ids = self.selection.atoms.clone();
        if ids.is_empty() {
            self.status = "Select the atoms to contract".into();
            return false;
        }
        let before = self.doc.subset(&ids).analyze().formula();
        let mut d = self.doc.clone();
        match d.contract(&ids, label) {
            Ok(i) => {
                let ok = !d.analyze().warnings.iter().any(|w| w.0 == i);
                self.status = if ok {
                    format!("Contracted to {label}")
                } else {
                    format!("Contracted to {label} · check the label ({before})")
                };
                self.selection = Default::default();
                self.selection.atoms = vec![i];
                self.change(d);
                true
            }
            Err(e) => {
                self.status = e;
                false
            }
        }
    }
    /// Define Nickname from the selection. Returns a warning that needs
    /// confirmation (`confirmed` = false) or an error.
    pub fn define_nickname(
        &mut self,
        path: &std::path::Path,
        name: &str,
        confirmed: bool,
    ) -> Result<Option<String>, String> {
        let name = name.trim();
        if name.is_empty() || !name.starts_with(|c: char| c.is_alphabetic()) || name.contains(char::is_whitespace) {
            return Err("Nickname names start with a letter and have no spaces".into());
        }
        let ids = self.selection.atoms.clone();
        // Atoms flagged with `.` (attachment point) count as `*` atoms.
        let sub = crate::attach::with_point_stars(&self.doc, &ids);
        let stars = sub.atoms.iter().filter(|a| a.e == "*").count();
        if stars == 0 {
            return Err("Mark at least one attachment point (* atom) in the selection".into());
        }
        if sub.atoms.len() <= stars {
            return Err("Select the atoms of the nickname".into());
        }
        if !confirmed && plain_element(name) {
            return Ok(Some(format!(
                "{name} is an element symbol. The nickname will only apply to atoms with one bond."
            )));
        }
        let smiles = expanded(&sub).smiles()?;
        crate::nicknames::define(path, name, &smiles)?;
        self.status = format!("Defined nickname {name}");
        Ok(None)
    }
    /// Inserts a character at the end of the label being edited (Character Map).
    pub fn label_insert(&mut self, c: char) -> bool {
        match self.labels.edit.as_mut() {
            Some(edit) => {
                edit.text.push(c);
                edit.focus = true;
                true
            }
            None => false,
        }
    }
    pub fn toggle_carbon_label(&mut self) {
        let ids = self.label_targets();
        if ids.is_empty() {
            self.status = "Select carbon atoms first".into();
            return;
        }
        let mut d = self.doc.clone();
        let show = !ids.iter().all(|&i| d.atoms[i].show_c == Some(true));
        for &i in &ids {
            d.atoms[i].show_c = if show { Some(true) } else { None }
        }
        self.change(d)
    }
    pub fn label_menu(&mut self, ui: &mut Ui) {
        if ui.button("Edit label…   Enter").clicked() {
            if let Some(&i) = self.label_targets().first() {
                self.open_label_editor(i)
            } else {
                self.status = "Point at or select an atom".into()
            }
            ui.close_menu()
        }
        if ui.button("Choose nickname…   =").clicked() {
            self.choose_nickname(false);
            ui.close_menu()
        }
        if ui.button("Expand label").clicked() {
            self.expand_labels();
            ui.close_menu()
        }
        if ui.button("Contract to label…").clicked() {
            self.labels.contract = Some(String::new());
            ui.close_menu()
        }
        if ui.button("Define nickname…").clicked() {
            self.labels.define = Some((String::new(), None));
            ui.close_menu()
        }
        if ui.button("List nicknames").clicked() {
            self.choose_nickname(true);
            ui.close_menu()
        }
        ui.separator();
        if ui.button("Show/hide carbon label").clicked() {
            self.toggle_carbon_label();
            ui.close_menu()
        }
        ui.separator();
        // WP-B: Interpret Chemically, Atom ID, label font/alignment, Analysis.
        let target = self.label_targets().first().copied();
        ui.add_enabled_ui(target.is_some(), |ui| {
            if let Some(i) = target {
                self.atom_text_context(ui, i)
            }
        });
        if let Some(&n) = self.selection.notes.first() {
            ui.menu_button("Selected caption", |ui| self.caption_text_context(ui, n));
        }
        ui.small("Double-click an atom with a bond tool to type a label.\nTriple-click repeats the last label.");
    }
    /// Nickname chooser, nickname list, Contract and Define dialogs.
    pub fn labels_ui(&mut self, ctx: &Context) {
        if let Some(mut ch) = self.labels.chooser.take() {
            let names = chooser_order(ch.group);
            let mut keep = true;
            let mut apply = None;
            let title = if ch.read_only { "Nicknames" } else { "Choose nickname" };
            Window::new(title)
                .collapsible(false)
                .resizable(false)
                .default_width(340.)
                .show(ctx, |ui| {
                    // Section filter (R6-2).
                    ui.horizontal_wrapped(|ui| {
                        let mut pick = |ui: &mut Ui, g: Option<crate::nicknames::Group>, text: &str| {
                            if ui.selectable_label(ch.group == g, text).clicked() && ch.group != g {
                                ch.group = g;
                                ch.picked = 0;
                                ch.query.clear();
                            }
                        };
                        pick(ui, None, "All");
                        for (g, _) in crate::nicknames::grouped() {
                            pick(ui, Some(g), g.title());
                        }
                    });
                    let r = ui.add(TextEdit::singleline(&mut ch.query).hint_text("Type to jump"));
                    if ch.focus {
                        r.request_focus();
                        ch.focus = false
                    }
                    if r.changed() {
                        ch.picked = jump(&names, &ch.query).unwrap_or(ch.picked)
                    }
                    let (up, down, enter, esc) = ui.input(|i| {
                        (
                            i.key_pressed(Key::ArrowUp),
                            i.key_pressed(Key::ArrowDown),
                            i.key_pressed(Key::Enter),
                            i.key_pressed(Key::Escape),
                        )
                    });
                    if up {
                        ch.picked = ch.picked.saturating_sub(1)
                    }
                    if down {
                        ch.picked = (ch.picked + 1).min(names.len().saturating_sub(1))
                    }
                    ScrollArea::vertical().max_height(300.).show(ui, |ui| {
                        let mut section = None;
                        for (k, n) in names.iter().enumerate() {
                            let g = crate::nicknames::group(n);
                            if section != Some(g) {
                                section = Some(g);
                                ui.add_space(2.);
                                ui.strong(g.title());
                            }
                            let formula = parse_ctx(n, 0, 0)
                                .expansion
                                .or_else(|| parse(n).expansion)
                                .map(|d| d.analyze().formula())
                                .unwrap_or_default();
                            let mut r = ui.selectable_label(k == ch.picked, format!("{n}    {formula}"));
                            if r.hovered() {
                                let same: Vec<&str> =
                                    crate::nicknames::aliases(n).into_iter().filter(|x| x != n).collect();
                                if !same.is_empty() {
                                    r = r.on_hover_text(format!("Same group: {}", same.join(", ")));
                                }
                            }
                            if k == ch.picked && (up || down || r.changed() || !ch.query.is_empty()) {
                                r.scroll_to_me(Some(Align::Center))
                            }
                            if r.clicked() {
                                ch.picked = k;
                                if !ch.read_only {
                                    apply = Some(n.clone())
                                }
                            }
                        }
                    });
                    if !ch.read_only {
                        if ch.targets.is_empty() {
                            ui.small("Point at or select atoms before pressing =.");
                        }
                        ui.horizontal(|ui| {
                            if ui.button("Apply").clicked() || enter {
                                apply = names.get(ch.picked).cloned()
                            }
                            if ui.button("Cancel").clicked() || esc {
                                keep = false
                            }
                        });
                    } else if ui.button("Close").clicked() || esc {
                        keep = false
                    }
                });
            if let Some(n) = apply {
                if ch.targets.is_empty() {
                    self.status = "No atom to label".into()
                } else {
                    let targets = ch.targets.clone();
                    self.apply_label(&targets, &n)
                }
                keep = false
            }
            if keep {
                self.labels.chooser = Some(ch)
            }
        }
        if let Some(mut text) = self.labels.contract.take() {
            let mut keep = true;
            Modal::new(Id::new("contract-label")).show(ctx, |ui| {
                ui.heading("Contract to label");
                ui.label("Label for the selected atoms (one bond to the rest):");
                ui.text_edit_singleline(&mut text);
                ui.horizontal(|ui| {
                    if ui.button("Contract").clicked() && self.contract_selection(&text.clone()) {
                        keep = false
                    }
                    if ui.button("Cancel").clicked() {
                        keep = false
                    }
                });
                ui.small(&self.status);
            });
            if keep {
                self.labels.contract = Some(text)
            }
        }
        if let Some((mut name, warning)) = self.labels.define.take() {
            let mut keep = true;
            let mut next_warning = warning.clone();
            Modal::new(Id::new("define-nickname")).show(ctx, |ui| {
                ui.heading("Define nickname");
                ui.label("Select the group including its * attachment point.");
                if ui.text_edit_singleline(&mut name).changed() {
                    next_warning = None
                }
                if let Some(w) = &warning {
                    ui.colored_label(Color32::from_rgb(175, 87, 14), w);
                }
                ui.horizontal(|ui| {
                    let label = if warning.is_some() { "Define anyway" } else { "Define" };
                    if ui.button(label).clicked() {
                        match self.define_nickname(&crate::nicknames::user_file(), &name, warning.is_some()) {
                            Ok(None) => keep = false,
                            Ok(Some(w)) => next_warning = Some(w),
                            Err(e) => self.error = Some(e),
                        }
                    }
                    if ui.button("Cancel").clicked() {
                        keep = false
                    }
                });
            });
            if keep {
                self.labels.define = Some((name, next_warning))
            }
        }
    }
}

/// Canvas hook (C4): label editor, Enter to edit, double-click to edit,
/// triple-click and Text-tool double-click to repeat the last label.
pub fn inline_editor(ed: &mut Editor, ui: &mut Ui, response: &Response, o: Pos2, z: f32) {
    let (pressed, time, pointer, enter, alt, esc, f9, f10) = ui.input(|i| {
        (
            i.pointer.primary_pressed(),
            i.time,
            i.pointer.interact_pos(),
            i.key_pressed(Key::Enter),
            i.modifiers.alt,
            i.key_pressed(Key::Escape),
            i.key_pressed(Key::F9),
            i.key_pressed(Key::F10),
        )
    });
    let world = pointer.map(|p| (p - o) / z);
    let over = world.and_then(|q| ed.doc.near(q, 12.));
    let drawing = matches!(
        ed.tool,
        Tool::Draw(_) | Tool::Ring(..) | Tool::Chain | Tool::Snake | Tool::Cyclopentadiene | Tool::Chair(_)
    );
    // Snapshot before a click on an atom so a double-click can undo the bonds
    // added by its single clicks.
    if pressed && response.hovered() {
        if let Some(i) = over.filter(|_| drawing || ed.tool == Tool::Text) {
            let fresh = ed.labels.snap.as_ref().is_none_or(|s| {
                s.atom != i
                    || time - s.time > 0.8
                    || ed.undo.len() < s.undo
                    || ed.undo.len() - s.undo > 3
            });
            if fresh {
                ed.labels.snap = Some(Snap {
                    atom: i,
                    doc: ed.doc.clone(),
                    undo: ed.undo.len(),
                    time,
                })
            }
        }
        if let Some(edit) = &ed.labels.edit {
            if over == Some(edit.atom) {
                // A further click on the edited atom may be a triple-click.
                ed.start = None
            } else {
                ed.commit_label();
                ed.start = None
            }
        }
    }
    let snap_for = |ed: &mut Editor, i: usize| {
        ed.labels
            .snap
            .take_if(|s| s.atom == i && s.undo <= ed.undo.len())
    };
    // Count clicks from raw input: the editor opened by a double-click covers
    // the atom, so a third click may land on it rather than on the canvas.
    let (raw2, raw3) = ui.input(|i| {
        (
            i.pointer.button_double_clicked(PointerButton::Primary),
            i.pointer.button_triple_clicked(PointerButton::Primary),
        )
    });
    let in_canvas = pointer.is_some_and(|p| response.rect.contains(p))
        && (response.hovered() || ed.labels.edit.is_some());
    let fresh_edit = ed
        .labels
        .edit
        .as_ref()
        .is_none_or(|e| e.text == e.original);
    if in_canvas && fresh_edit && raw3 {
        if let Some(i) = over {
            if drawing {
                ed.labels.edit = None;
                if let Some(s) = snap_for(ed, i) {
                    ed.restore(s)
                }
                ed.repeat_label(i);
                return;
            }
        }
    } else if in_canvas && fresh_edit && raw2 {
        if let Some(i) = over {
            if drawing {
                if let Some(s) = snap_for(ed, i) {
                    let undo = s.undo;
                    let doc = s.doc.clone();
                    ed.restore(s);
                    // Keep the snapshot so a third click can still repeat the label.
                    ed.labels.snap = Some(Snap { atom: i, doc, undo, time });
                }
                ed.open_label_editor(i);
            } else if ed.tool == Tool::Text {
                ed.labels.edit = None;
                if let Some(s) = snap_for(ed, i) {
                    ed.restore(s)
                }
                ed.repeat_label(i);
                return;
            }
        }
    }
    let Some(edit) = ed.labels.edit.as_mut() else {
        if enter && !alt && !ui.ctx().wants_keyboard_input() && response.hovered() {
            if let Some(i) = over {
                ed.open_label_editor(i)
            }
        }
        return;
    };
    if edit.atom >= ed.doc.atoms.len() {
        ed.labels.edit = None;
        return;
    }
    if esc || (enter && !alt) {
        ed.commit_label();
        return;
    }
    if f9 {
        edit.sub = !edit.sub;
        edit.sup = false
    }
    if f10 {
        edit.sup = !edit.sup;
        edit.sub = false
    }
    if edit.sub || edit.sup {
        let map: fn(char) -> char = if edit.sub { sub_char } else { sup_char };
        ui.input_mut(|i| {
            for e in &mut i.events {
                if let Event::Text(t) = e {
                    *t = t.chars().map(map).collect()
                }
            }
        });
    }
    let at = o + ed.doc.atoms[edit.atom].p * z;
    let width = (piece_width(&edit.text, 16.) + 24.).max(48.);
    let mut focus = std::mem::take(&mut edit.focus);
    let text = &mut edit.text;
    let mode = if edit.sub { "sub" } else if edit.sup { "sup" } else { "" };
    Area::new(Id::new(EDITOR_ID))
        .order(Order::Foreground)
        .fixed_pos(at - vec2(width / 2., 14.))
        .show(ui.ctx(), |ui| {
            Frame::popup(ui.style()).inner_margin(2.).show(ui, |ui| {
                let r = ui.add(
                    TextEdit::multiline(text)
                        .id(Id::new(EDITOR_ID).with("text"))
                        .desired_rows(1)
                        .desired_width(width)
                        .font(FontId::proportional(16.))
                        .return_key(KeyboardShortcut::new(Modifiers::ALT, Key::Enter)),
                );
                if focus {
                    r.request_focus();
                    focus = false
                }
                if !mode.is_empty() {
                    ui.small(mode);
                }
            });
        });
    if let Some(edit) = ed.labels.edit.as_mut() {
        edit.focus = focus
    }
}

#[cfg(test)]
mod tests;
