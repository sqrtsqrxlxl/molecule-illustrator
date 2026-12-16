//! Name-to-structure lookup for common compounds, and simple topological properties.
use crate::model::*;
const NAMES: &[(&str, &str)] = &[
    ("methane", "C"), ("ethane", "CC"), ("propane", "CCC"), ("butane", "CCCC"),
    ("pentane", "CCCCC"), ("hexane", "CCCCCC"), ("heptane", "CCCCCCC"), ("octane", "CCCCCCCC"),
    ("isobutane", "CC(C)C"), ("isopentane", "CCC(C)C"), ("neopentane", "CC(C)(C)C"),
    ("ethene", "C=C"), ("ethylene", "C=C"), ("propene", "CC=C"), ("propylene", "CC=C"),
    ("1,3-butadiene", "C=CC=C"), ("ethyne", "C#C"), ("acetylene", "C#C"), ("propyne", "CC#C"),
    ("cyclopropane", "C1CC1"), ("cyclobutane", "C1CCC1"), ("cyclopentane", "C1CCCC1"),
    ("cyclohexane", "C1CCCCC1"), ("cycloheptane", "C1CCCCCC1"), ("cyclohexene", "C1=CCCCC1"),
    ("benzene", "c1ccccc1"), ("toluene", "Cc1ccccc1"), ("phenol", "Oc1ccccc1"),
    ("aniline", "Nc1ccccc1"), ("styrene", "C=Cc1ccccc1"), ("xylene", "Cc1ccccc1C"),
    ("o-xylene", "Cc1ccccc1C"), ("m-xylene", "Cc1cccc(C)c1"), ("p-xylene", "Cc1ccc(C)cc1"),
    ("naphthalene", "c1ccc2ccccc2c1"), ("anthracene", "c1ccc2cc3ccccc3cc2c1"),
    ("phenanthrene", "c1ccc2c(c1)ccc1ccccc12"), ("biphenyl", "c1ccc(cc1)-c1ccccc1"),
    ("benzaldehyde", "O=Cc1ccccc1"), ("benzoic acid", "OC(=O)c1ccccc1"),
    ("acetophenone", "CC(=O)c1ccccc1"), ("benzonitrile", "N#Cc1ccccc1"),
    ("nitrobenzene", "[O-][N+](=O)c1ccccc1"), ("chlorobenzene", "Clc1ccccc1"),
    ("bromobenzene", "Brc1ccccc1"), ("fluorobenzene", "Fc1ccccc1"), ("anisole", "COc1ccccc1"),
    ("benzyl alcohol", "OCc1ccccc1"), ("catechol", "Oc1ccccc1O"), ("hydroquinone", "Oc1ccc(O)cc1"),
    ("resorcinol", "Oc1cccc(O)c1"), ("salicylic acid", "OC(=O)c1ccccc1O"),
    ("methanol", "CO"), ("ethanol", "CCO"), ("propanol", "CCCO"), ("1-propanol", "CCCO"),
    ("isopropanol", "CC(C)O"), ("2-propanol", "CC(C)O"), ("butanol", "CCCCO"),
    ("1-butanol", "CCCCO"), ("tert-butanol", "CC(C)(C)O"), ("ethylene glycol", "OCCO"),
    ("glycerol", "OCC(O)CO"), ("diethyl ether", "CCOCC"), ("dimethyl ether", "COC"),
    ("tetrahydrofuran", "C1CCOC1"), ("thf", "C1CCOC1"), ("1,4-dioxane", "C1COCCO1"),
    ("dioxane", "C1COCCO1"), ("furan", "c1ccoc1"), ("thiophene", "c1ccsc1"),
    ("pyrrole", "c1cc[nH]c1"), ("pyridine", "c1ccncc1"), ("pyrimidine", "c1cncnc1"),
    ("imidazole", "c1c[nH]cn1"), ("indole", "c1ccc2[nH]ccc2c1"), ("quinoline", "c1ccc2ncccc2c1"),
    ("piperidine", "C1CCNCC1"), ("pyrrolidine", "C1CCNC1"), ("morpholine", "C1COCCN1"),
    ("piperazine", "C1CNCCN1"), ("formaldehyde", "C=O"), ("acetaldehyde", "CC=O"),
    ("acetone", "CC(C)=O"), ("butanone", "CCC(C)=O"), ("cyclohexanone", "O=C1CCCCC1"),
    ("formic acid", "OC=O"), ("acetic acid", "CC(O)=O"), ("propionic acid", "CCC(O)=O"),
    ("butyric acid", "CCCC(O)=O"), ("oxalic acid", "OC(=O)C(O)=O"), ("malonic acid", "OC(=O)CC(O)=O"),
    ("succinic acid", "OC(=O)CCC(O)=O"), ("citric acid", "OC(=O)CC(O)(CC(O)=O)C(O)=O"),
    ("lactic acid", "CC(O)C(O)=O"), ("pyruvic acid", "CC(=O)C(O)=O"),
    ("acrylic acid", "C=CC(O)=O"), ("methyl acetate", "COC(C)=O"), ("ethyl acetate", "CCOC(C)=O"),
    ("acetic anhydride", "CC(=O)OC(C)=O"), ("acetyl chloride", "CC(Cl)=O"),
    ("acetamide", "CC(N)=O"), ("formamide", "NC=O"), ("dmf", "CN(C)C=O"),
    ("dimethylformamide", "CN(C)C=O"), ("urea", "NC(N)=O"), ("acetonitrile", "CC#N"),
    ("dmso", "CS(C)=O"), ("dimethyl sulfoxide", "CS(C)=O"), ("methylamine", "CN"),
    ("dimethylamine", "CNC"), ("trimethylamine", "CN(C)C"), ("ethylamine", "CCN"),
    ("triethylamine", "CCN(CC)CC"), ("ammonia", "N"), ("water", "O"), ("hydrazine", "NN"),
    ("chloromethane", "CCl"), ("dichloromethane", "ClCCl"), ("chloroform", "ClC(Cl)Cl"),
    ("carbon tetrachloride", "ClC(Cl)(Cl)Cl"), ("bromoethane", "CCBr"), ("iodomethane", "CI"),
    ("methyl iodide", "CI"), ("trifluoroacetic acid", "OC(=O)C(F)(F)F"), ("tfa", "OC(=O)C(F)(F)F"),
    ("glycine", "NCC(O)=O"), ("alanine", "CC(N)C(O)=O"), ("valine", "CC(C)C(N)C(O)=O"), ("leucine", "CC(C)CC(N)C(O)=O"), ("serine", "NC(CO)C(O)=O"),
    ("cysteine", "NC(CS)C(O)=O"), ("phenylalanine", "NC(Cc1ccccc1)C(O)=O"),
    ("tyrosine", "NC(Cc1ccc(O)cc1)C(O)=O"), ("tryptophan", "NC(Cc1c[nH]c2ccccc12)C(O)=O"),
    ("glucose", "OCC1OC(O)C(O)C(O)C1O"), ("fructose", "OCC1(O)OCC(O)C(O)C1O"), ("sucrose", "OCC1OC(OC2(CO)OC(CO)C(O)C2O)C(O)C(O)C1O"),
    ("aspirin", "CC(=O)Oc1ccccc1C(O)=O"), ("acetylsalicylic acid", "CC(=O)Oc1ccccc1C(O)=O"),
    ("paracetamol", "CC(=O)Nc1ccc(O)cc1"), ("acetaminophen", "CC(=O)Nc1ccc(O)cc1"),
    ("ibuprofen", "CC(C)Cc1ccc(cc1)C(C)C(O)=O"), ("naproxen", "COc1ccc2cc(ccc2c1)C(C)C(O)=O"),
    ("caffeine", "CN1C=NC2=C1C(=O)N(C)C(=O)N2C"), ("nicotine", "CN1CCCC1c1cccnc1"),
    ("theobromine", "CN1C=NC2=C1C(=O)NC(=O)N2C"), ("adenine", "Nc1ncnc2[nH]cnc12"),
    ("guanine", "NC1=NC2=C(N=CN2)C(=O)N1"), ("cytosine", "NC1=NC(=O)NC=C1"),
    ("thymine", "CC1=CNC(=O)NC1=O"), ("uracil", "O=C1C=CNC(=O)N1"),
    ("penicillin g", "CC1(C)SC2C(NC(=O)Cc3ccccc3)C(=O)N2C1C(O)=O"),
    ("morphine", "CN1CCC23C4C1CC5=C2C(=C(C=C5)O)OC3C(C=C4)O"),
    ("cholesterol", "CC(C)CCCC(C)C1CCC2C1(CCC3C2CC=C4C3(CCC(C4)O)C)C"),
    ("dopamine", "NCCc1ccc(O)c(O)c1"), ("serotonin", "NCCc1c[nH]c2ccc(O)cc12"),
    ("adrenaline", "CNCC(O)c1ccc(O)c(O)c1"), ("epinephrine", "CNCC(O)c1ccc(O)c(O)c1"),
    ("menthol", "CC(C)C1CCC(C)CC1O"), ("camphor", "CC1(C)C2CCC1(C)C(=O)C2"),
    ("vanillin", "COc1cc(C=O)ccc1O"), ("limonene", "CC1=CCC(CC1)C(C)=C"),
    ("ethyl benzoate", "CCOC(=O)c1ccccc1"), ("benzophenone", "O=C(c1ccccc1)c1ccccc1"),
    ("hexamethyldisilazane", "C[Si](C)(C)N[Si](C)(C)C"), ("tms", "C[Si](C)(C)C"),
    ("sodium chloride", "[Na+].[Cl-]"), ("hydrochloric acid", "Cl"), ("sulfuric acid", "OS(O)(=O)=O"),
    ("nitric acid", "O[N+]([O-])=O"), ("hydrogen peroxide", "OO"), ("carbon dioxide", "O=C=O"),
    ("sodium hydroxide", "[Na+].[OH-]"), ("potassium hydroxide", "[K+].[OH-]"),
];
#[cfg(test)]
pub fn all() -> &'static [(&'static str, &'static str)] {
    NAMES
}
/// Returns a SMILES string for a known common name, ignoring case and spacing.
pub fn lookup(name: &str) -> Option<&'static str> {
    if let Some(s) = user_lookup(name) {
        return Some(intern(s));
    }
    let key = name.trim().to_lowercase();
    let norm = |s: &str| s.replace(['-', ' '], "");
    NAMES
        .iter()
        .find(|(n, _)| *n == key)
        .or_else(|| NAMES.iter().find(|(n, _)| norm(n) == norm(&key)))
        .map(|(_, s)| *s)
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
    let base = user_lookup(head).or_else(|| NAMES.iter().find(|(n, _)| *n == head).map(|(_, s)| s.to_string()))?;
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
/// Closest names starting with or containing the query.
pub fn suggestions(q: &str) -> Vec<&'static str> {
    let q = q.trim().to_lowercase();
    if q.is_empty() {
        return vec![];
    }
    let mut v: Vec<_> = NAMES.iter().map(|n| n.0).filter(|n| n.contains(&q)).collect();
    v.sort_by_key(|n| (!n.starts_with(&q), n.len()));
    v.dedup();
    v.truncate(8);
    v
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
fn library() -> &'static Vec<(&'static str, Graph)> {
    static LIB: std::sync::OnceLock<Vec<(&'static str, Graph)>> = std::sync::OnceLock::new();
    LIB.get_or_init(|| {
        let mut seen: Vec<&str> = vec![];
        NAMES
            .iter()
            .filter(|(_, s)| {
                // Keep the first (preferred) name for each structure string.
                let fresh = !seen.contains(s);
                seen.push(s);
                fresh
            })
            .filter_map(|(n, s)| Doc::from_smiles(s).ok().map(|d| (*n, graph(&d))))
            .collect()
    })
}
/// Common name of a drawn structure from the built-in dictionary, otherwise its
/// systematic IUPAC name for acyclic and monocyclic compounds.
pub fn name_of(d: &Doc) -> Option<String> {
    if d.atoms.is_empty() || d.atoms.len() > 60 || crate::query::has_query(d) {
        return None;
    }
    let g = graph(d);
    user_name(&g)
        .or_else(|| library().iter().find(|(_, h)| isomorphic(&g, h)).map(|(n, _)| n.to_string()))
        .or_else(|| crate::iupac::name(d))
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
/// Structure for a typed name: user dictionary, built-in names, systematic
/// names (with stereodescriptors), then SMILES.
pub fn resolve(text: &str) -> Result<Doc, String> {
    let t = text.trim();
    if let Some(s) = user_lookup(t) {
        return Doc::from_smiles(&s);
    }
    let key = t.to_lowercase();
    let norm = |s: &str| s.replace(['-', ' '], "");
    if let Some((_, s)) = NAMES
        .iter()
        .find(|(n, _)| *n == key)
        .or_else(|| NAMES.iter().find(|(n, _)| norm(n) == norm(&key)))
    {
        return Doc::from_smiles(s);
    }
    if let Some(d) = crate::iupac::parse_doc(t) {
        return Ok(d);
    }
    if let Some(s) = salt_of_common(&key) {
        return Doc::from_smiles(&s);
    }
    Doc::from_smiles(t).map_err(|_| format!("\"{t}\" is not a known name, a supported systematic name or SMILES"))
}
