//! Name-to-structure lookup for common compounds, and simple topological properties.
use crate::model::*;
/// The built-in Name to Structure dictionary (R7-2): one row per
/// structure with its names, SMILES (with stereochemistry), CAS Registry
/// Number and category. Written from chemical knowledge; see the file
/// header for the format.
const DICT_TSV: &str = include_str!("names_dict.tsv");

/// One structure of the built-in dictionary.
pub struct Entry {
    /// Names and abbreviations, the preferred name first.
    pub names: Vec<&'static str>,
    pub smiles: &'static str,
    /// CAS Registry Number, when known.
    pub cas: Option<&'static str>,
    pub category: &'static str,
}

struct Dict {
    entries: Vec<Entry>,
    /// Normalized name → entry.
    by_name: std::collections::HashMap<String, usize>,
    /// Normalized name without apostrophes or primes → entry, for names
    /// typed without them ("Hunigs base"); only keys that stay unique.
    loose: std::collections::HashMap<String, Option<usize>>,
    by_cas: std::collections::HashMap<&'static str, usize>,
}

fn dict() -> &'static Dict {
    static D: std::sync::OnceLock<Dict> = std::sync::OnceLock::new();
    D.get_or_init(|| {
        let mut d = Dict {
            entries: vec![],
            by_name: Default::default(),
            loose: Default::default(),
            by_cas: Default::default(),
        };
        let mut category = "";
        for line in DICT_TSV.lines() {
            if let Some(c) = line.strip_prefix("## ") {
                category = c.trim();
                continue;
            }
            if line.trim().is_empty() || line.starts_with('#') {
                continue;
            }
            let mut cols = line.split('\t');
            let (Some(names), Some(smiles)) = (cols.next(), cols.next()) else { continue };
            let cas = cols.next().map(str::trim).filter(|c| !c.is_empty());
            let k = d.entries.len();
            let names: Vec<&str> = names.split('|').map(str::trim).filter(|n| !n.is_empty()).collect();
            for n in &names {
                d.by_name.entry(normalize(n)).or_insert(k);
                d.loose
                    .entry(loosen(&normalize(n)))
                    .and_modify(|v| {
                        if *v != Some(k) {
                            *v = None
                        }
                    })
                    .or_insert(Some(k));
            }
            if let Some(c) = cas {
                d.by_cas.entry(c).or_insert(k);
            }
            d.entries.push(Entry { names, smiles: smiles.trim(), cas, category });
        }
        d
    })
}

/// The key names are matched by: lower case, Greek letters spelled out
/// (α → alpha), accents dropped, subscript digits as digits, the centred
/// dot as ".", and spaces, hyphens and dashes removed.
pub fn normalize(name: &str) -> String {
    let mut out = String::with_capacity(name.len());
    for ch in name.trim().chars() {
        let greek = match ch {
            'α' | 'Α' => "alpha",
            'β' | 'Β' | 'ß' => "beta",
            'γ' | 'Γ' => "gamma",
            'δ' | 'Δ' => "delta",
            'ε' | 'Ε' => "epsilon",
            'ζ' => "zeta",
            'η' => "eta",
            'θ' => "theta",
            'κ' => "kappa",
            'λ' => "lambda",
            'μ' | 'µ' => "mu",
            'π' => "pi",
            'σ' => "sigma",
            'τ' => "tau",
            'φ' => "phi",
            'χ' => "chi",
            'ψ' => "psi",
            'ω' | 'Ω' => "omega",
            _ => "",
        };
        if !greek.is_empty() {
            out.push_str(greek);
            continue;
        }
        let c = match ch {
            ' ' | '\t' | '-' | '\u{2010}' | '\u{2011}' | '\u{2012}' | '\u{2013}' | '\u{2014}' | '\u{2212}' | '_' | '\u{a0}' => continue,
            '·' | '•' | '∙' | '⋅' => '.',
            '’' | '‘' | '′' | '`' | '´' => '\'',
            '″' => {
                out.push_str("''");
                continue;
            }
            'á' | 'à' | 'â' | 'ä' | 'å' | 'Ä' | 'Å' => 'a',
            'é' | 'è' | 'ê' | 'ë' | 'É' => 'e',
            'í' | 'ì' | 'î' | 'ï' => 'i',
            'ó' | 'ò' | 'ô' | 'ö' | 'Ö' => 'o',
            'ú' | 'ù' | 'û' | 'ü' | 'Ü' => 'u',
            'ñ' => 'n',
            'ç' => 'c',
            '₀'..='₉' => char::from(b'0' + (ch as u32 - '₀' as u32) as u8),
            '⁺' => '+',
            '⁻' => '-',
            _ => ch,
        };
        out.extend(c.to_lowercase());
    }
    out
}
fn loosen(key: &str) -> String {
    key.replace('\'', "")
}

/// The dictionary entry for a name, an abbreviation or a CAS RN.
pub fn entry(text: &str) -> Option<&'static Entry> {
    let d = dict();
    let t = text.trim();
    if crate::cas::looks_like(t) {
        return d.by_cas.get(t).map(|&k| &d.entries[k]);
    }
    let key = normalize(t);
    if key.is_empty() {
        return None;
    }
    d.by_name
        .get(&key)
        .or_else(|| d.loose.get(&loosen(&key)).and_then(Option::as_ref))
        .map(|&k| &d.entries[k])
}

/// Every dictionary entry, in file order.
pub fn entries() -> &'static [Entry] {
    &dict().entries
}

/// Every (name, SMILES) pair of the dictionary.
#[cfg(test)]
pub fn all() -> &'static [(&'static str, &'static str)] {
    static ALL: std::sync::OnceLock<Vec<(&'static str, &'static str)>> = std::sync::OnceLock::new();
    ALL.get_or_init(|| entries().iter().flat_map(|e| e.names.iter().map(move |n| (*n, e.smiles))).collect())
}
/// Returns a SMILES string for a known name, abbreviation or CAS RN
/// (ignoring case, spacing, hyphens and Greek-letter spelling), else for a
/// supported systematic name.
pub fn lookup(name: &str) -> Option<&'static str> {
    if let Some(s) = user_lookup(name) {
        return Some(intern(s));
    }
    let key = name.trim().to_lowercase();
    entry(name)
        .map(|e| e.smiles)
        .or_else(|| crate::iupac::parse(name).map(intern))
        .or_else(|| salt_of_common(&key).map(intern))
}
/// Acid addition salts and hydrates of dictionary names: "triethylamine
/// hydrochloride", "glycine monohydrate" (R5-2).
fn salt_of_common(key: &str) -> Option<String> {
    let (head, word) = key.rsplit_once(' ')?;
    let extra = match word {
        "hydrochloride" => "Cl",
        "dihydrochloride" => "Cl.Cl",
        "hydrobromide" => "Br",
        "hydroiodide" => "I",
        "hydrate" | "monohydrate" => "O",
        "dihydrate" => "O.O",
        "trihydrate" => "O.O.O",
        _ => return None,
    };
    let base = user_lookup(head).or_else(|| entry(head).map(|e| e.smiles.to_string()))?;
    Some(format!("{base}.{extra}"))
}
/// Keeps SMILES generated from systematic names alive for the `&'static str` API.
fn intern(s: String) -> &'static str {
    use std::collections::HashSet;
    use std::sync::{Mutex, OnceLock};
    static POOL: OnceLock<Mutex<HashSet<&'static str>>> = OnceLock::new();
    let mut pool = POOL
        .get_or_init(Default::default)
        .lock()
        .unwrap_or_else(|e| e.into_inner());
    if let Some(&p) = pool.get(s.as_str()) {
        return p;
    }
    let p: &'static str = Box::leak(s.into_boxed_str());
    pool.insert(p);
    p
}
/// Dictionary completions for a partly typed name or CAS RN: names that
/// start with the text first, then names containing it, shorter first.
pub fn suggestions(q: &str) -> Vec<&'static str> {
    let key = normalize(q);
    if key.is_empty() {
        return vec![];
    }
    let d = dict();
    let digits = q.trim().bytes().all(|c| c.is_ascii_digit() || c == b'-');
    let mut v: Vec<(u8, usize, &'static str)> = vec![];
    for e in &d.entries {
        if digits {
            if let Some(c) = e.cas.filter(|c| c.starts_with(q.trim())) {
                v.push((0, c.len(), c));
            }
            continue;
        }
        for n in &e.names {
            let k = normalize(n);
            let rank = if k.starts_with(&key) {
                0
            } else if k.contains(&key) {
                1
            } else {
                continue;
            };
            v.push((rank, n.chars().count(), n));
        }
    }
    v.sort();
    let mut out: Vec<&'static str> = vec![];
    for (_, _, n) in v {
        if !out.iter().any(|o| o.eq_ignore_ascii_case(n)) {
            out.push(n)
        }
        if out.len() == 8 {
            break;
        }
    }
    out
}
pub struct Props {
    pub heavy: usize,
    pub rings: usize,
    pub rotatable: usize,
    pub donors: i32,
    pub acceptors: usize,
}
impl Doc {
    /// Simple topological counts. Rotatable bonds are single, non-ring bonds between
    /// atoms that each have another heavy neighbor.
    pub fn props(&self) -> Props {
        let n = self.atoms.len();
        let mut deg = vec![0usize; n];
        for b in &self.bonds {
            deg[b.0] += 1;
            deg[b.1] += 1;
        }
        let comps = self.groups().len();
        let rings = (self.bonds.len() + comps).saturating_sub(n);
        let ring_bond = |k: usize| {
            // A bond is in a ring when its ends stay connected without it.
            let (s, t) = (self.bonds[k].0, self.bonds[k].1);
            let mut seen = vec![false; n];
            let mut stack = vec![s];
            seen[s] = true;
            while let Some(x) = stack.pop() {
                for (m, e) in self.bonds.iter().enumerate() {
                    if m == k {
                        continue;
                    }
                    let y = if e.0 == x {
                        e.1
                    } else if e.1 == x {
                        e.0
                    } else {
                        continue;
                    };
                    if !seen[y] {
                        seen[y] = true;
                        stack.push(y)
                    }
                }
            }
            seen[t]
        };
        let rotatable = (0..self.bonds.len())
            .filter(|&k| {
                let b = &self.bonds[k];
                b.2 == 1 && deg[b.0] > 1 && deg[b.1] > 1 && !ring_bond(k)
            })
            .count();
        let vals = self.valences();
        let mut donors = 0;
        let mut acceptors = 0;
        for (i, a) in self.atoms.iter().enumerate() {
            if matches!(a.e.as_str(), "N" | "O") {
                acceptors += 1;
                if self.hydrogens(i, vals[i]) > 0 {
                    donors += 1
                }
            }
        }
        Props {
            heavy: self.atoms.iter().filter(|a| a.e != "H").count(),
            rings,
            rotatable,
            donors,
            acceptors,
        }
    }
}
/// Atom invariants used for matching: element, hydrogens, charge, bond-order sum.
/// Bond orders themselves are ignored so alternate Kekulé forms still match.
type Graph = (Vec<(String, i32, i32, i32)>, Vec<Vec<usize>>);
fn graph(d: &Doc) -> Graph {
    let vals = d.valences();
    let mut adj = vec![vec![]; d.atoms.len()];
    let mut sum = vec![0; d.atoms.len()];
    for b in &d.bonds {
        adj[b.0].push(b.1);
        adj[b.1].push(b.0);
        let o = crate::model::int_order(b.2) as i32;
        sum[b.0] += o;
        sum[b.1] += o;
    }
    let labels = d
        .atoms
        .iter()
        .enumerate()
        .map(|(i, a)| (a.e.clone(), d.hydrogens(i, vals[i]), a.q, sum[i]))
        .collect();
    (labels, adj)
}
fn isomorphic(a: &Graph, b: &Graph) -> bool {
    let n = a.0.len();
    if n != b.0.len() || n == 0 {
        return false;
    }
    let key = |g: &Graph| {
        let mut v: Vec<_> = (0..g.0.len()).map(|i| (g.0[i].clone(), g.1[i].len())).collect();
        v.sort();
        v
    };
    if key(a) != key(b) {
        return false;
    }
    // Visit atoms of `a` in BFS order so each new atom has a mapped neighbor.
    let mut order = vec![];
    let mut seen = vec![false; n];
    for s in 0..n {
        if seen[s] {
            continue;
        }
        seen[s] = true;
        order.push(s);
        let mut k = order.len() - 1;
        while k < order.len() {
            for &j in &a.1[order[k]] {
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
    fn go(
        k: usize,
        order: &[usize],
        a: &Graph,
        b: &Graph,
        map: &mut [usize],
        used: &mut [bool],
        budget: &mut u32,
    ) -> bool {
        if k == order.len() {
            return true;
        }
        if *budget == 0 {
            return false;
        }
        *budget -= 1;
        let x = order[k];
        for y in 0..b.0.len() {
            if used[y] || a.0[x] != b.0[y] || a.1[x].len() != b.1[y].len() {
                continue;
            }
            let ok = a.1[x].iter().all(|&nx| {
                map[nx] == usize::MAX || b.1[y].contains(&map[nx])
            });
            if !ok {
                continue;
            }
            map[x] = y;
            used[y] = true;
            if go(k + 1, order, a, b, map, used, budget) {
                return true;
            }
            map[x] = usize::MAX;
            used[y] = false;
        }
        false
    }
    let mut budget = 200_000;
    go(0, &order, a, b, &mut map, &mut used, &mut budget)
}
/// Structure graphs of the dictionary entries in the "common" category
/// (`common` = true) or of all the others, with each entry's preferred name.
fn library(common: bool) -> &'static Vec<(&'static str, Graph)> {
    type Lib = std::sync::OnceLock<Vec<(&'static str, Graph)>>;
    static COMMON: Lib = Lib::new();
    static REST: Lib = Lib::new();
    (if common { &COMMON } else { &REST }).get_or_init(|| {
        entries()
            .iter()
            .filter(|e| (e.category == "common") == common)
            .filter_map(|e| Doc::from_smiles(e.smiles).ok().map(|d| (e.names[0], graph(&d))))
            .collect()
    })
}
/// Name of a drawn structure: the user dictionary, the common names of the
/// built-in dictionary, the systematic IUPAC name, then any other
/// dictionary name (reagents, natural products, drugs).
pub fn name_of(d: &Doc) -> Option<String> {
    if d.atoms.is_empty() || d.atoms.len() > 400 || crate::query::has_query(d) {
        return None;
    }
    let g = graph(d);
    let find = |common: bool| library(common).iter().find(|(_, h)| isomorphic(&g, h)).map(|(n, _)| n.to_string());
    user_name(&g)
        .or_else(|| (d.atoms.len() <= 60).then(|| find(true)).flatten())
        .or_else(|| (d.atoms.len() <= 60).then(|| crate::iupac::name(d)).flatten())
        .or_else(|| find(false))
}

// ---------------------------------------------------------------- user dictionary (R4-1)

/// User dictionary entries (name → SMILES) from
/// `%APPDATA%\Bondpaper\dictionary.json`, searched before the built-in
/// names and the systematic-name parser.
struct UserDict {
    path: Option<std::path::PathBuf>,
    entries: std::collections::BTreeMap<String, String>,
    graphs: Vec<(String, Graph)>,
}
fn dict_path() -> Option<std::path::PathBuf> {
    #[cfg(test)]
    if let Some(p) = TEST_DICT.with(|t| t.borrow().clone()) {
        return Some(p);
    }
    let base = std::env::var_os("APPDATA")
        .or_else(|| std::env::var_os("XDG_CONFIG_HOME"))
        .map(std::path::PathBuf::from)
        .or_else(|| std::env::var_os("HOME").map(|h| std::path::PathBuf::from(h).join(".config")))?;
    Some(base.join("Bondpaper").join("dictionary.json"))
}
#[cfg(test)]
thread_local! {
    static TEST_DICT: std::cell::RefCell<Option<std::path::PathBuf>> = const { std::cell::RefCell::new(None) };
}
/// Points the user dictionary of this test thread at `path`.
#[cfg(test)]
pub fn use_test_dictionary(path: std::path::PathBuf) {
    TEST_DICT.with(|t| *t.borrow_mut() = Some(path))
}
fn with_dict<T>(f: impl FnOnce(&mut UserDict) -> T) -> T {
    use std::sync::{Mutex, OnceLock};
    static DICT: OnceLock<Mutex<UserDict>> = OnceLock::new();
    let mut g = DICT
        .get_or_init(|| {
            Mutex::new(UserDict {
                path: None,
                entries: Default::default(),
                graphs: vec![],
            })
        })
        .lock()
        .unwrap_or_else(|e| e.into_inner());
    let path = dict_path();
    if g.path != path || g.path.is_none() && g.entries.is_empty() && g.graphs.is_empty() {
        let entries: std::collections::BTreeMap<String, String> = path
            .as_ref()
            .and_then(|p| std::fs::read_to_string(p).ok())
            .and_then(|t| serde_json::from_str(&t).ok())
            .unwrap_or_default();
        g.graphs = graphs_of(&entries);
        g.entries = entries;
        g.path = path;
    }
    f(&mut g)
}
fn graphs_of(entries: &std::collections::BTreeMap<String, String>) -> Vec<(String, Graph)> {
    entries
        .iter()
        .filter_map(|(n, s)| Doc::from_smiles(s).ok().map(|d| (n.clone(), graph(&d))))
        .collect()
}
/// SMILES stored in the user dictionary for `name` (case and spacing ignored).
pub fn user_lookup(name: &str) -> Option<String> {
    let key = name.trim().to_lowercase();
    if key.is_empty() {
        return None;
    }
    with_dict(|d| {
        d.entries
            .iter()
            .find(|(n, _)| n.to_lowercase() == key)
            .map(|(_, s)| s.clone())
    })
}
fn user_name(g: &Graph) -> Option<String> {
    with_dict(|d| d.graphs.iter().find(|(_, h)| isomorphic(g, h)).map(|(n, _)| n.clone()))
}
/// Names in the user dictionary, for suggestions.
pub fn user_names() -> Vec<String> {
    with_dict(|d| d.entries.keys().cloned().collect())
}
/// Structure ▸ Add Structure to Dictionary…: stores `name` → SMILES of `d`
/// (replacing an entry with the same name) and saves the file.
pub fn add_to_dictionary(name: &str, d: &Doc) -> Result<(), String> {
    let name = name.trim();
    if name.is_empty() {
        return Err("Enter a name".into());
    }
    if d.atoms.is_empty() {
        return Err("Draw or select a structure first".into());
    }
    let smiles = d.smiles()?;
    with_dict(|dict| {
        let path = dict.path.clone().ok_or("No settings folder")?;
        let mut entries = dict.entries.clone();
        entries.retain(|n, _| n.to_lowercase() != name.to_lowercase());
        entries.insert(name.to_string(), smiles);
        if let Some(dir) = path.parent() {
            std::fs::create_dir_all(dir).map_err(|e| e.to_string())?;
        }
        let text = serde_json::to_string_pretty(&entries).map_err(|e| e.to_string())?;
        std::fs::write(&path, text).map_err(|e| e.to_string())?;
        dict.graphs = graphs_of(&entries);
        dict.entries = entries;
        Ok(())
    })
}
/// Structure for a typed name: user dictionary, built-in names and CAS
/// numbers, systematic names (with stereodescriptors), then SMILES.
pub fn resolve(text: &str) -> Result<Doc, String> {
    let t = text.trim();
    if let Some(s) = user_lookup(t) {
        return Doc::from_smiles(&s);
    }
    let key = t.to_lowercase();
    if let Some(e) = entry(t) {
        return Doc::from_smiles(e.smiles);
    }
    if crate::cas::looks_like(t) {
        return Err(crate::cas::not_found_message(t));
    }
    if let Some(d) = crate::iupac::parse_doc(t) {
        return Ok(d);
    }
    if let Some(s) = salt_of_common(&key) {
        return Doc::from_smiles(&s);
    }
    Doc::from_smiles(t).map_err(|_| format!("\"{t}\" is not a known name, a supported systematic name or SMILES"))
}
