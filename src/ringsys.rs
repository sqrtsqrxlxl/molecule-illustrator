//! Ring systems for systematic names (R4-1): retained and heterocyclic
//! parents with fixed numbering (naphthalene, indole, pyridine, purine,
//! piperidine …) including hydro prefixes and indicated hydrogen, von Baeyer
//! names for bridged systems (bicyclo[2.2.1]heptane,
//! tricyclo[3.3.1.1^{3,7}]decane) and monospiro names (spiro[4.5]decane),
//! with replacement prefixes (oxa, aza, thia …) for heteroatoms.
//!
//! [`numberings`] lists every numbering of a drawn ring system that the
//! nomenclature rules allow up to the point where suffixes and substituents
//! decide; `crate::iupac` picks among them. [`build`] goes the other way and
//! returns the skeleton of a named parent for name-to-structure.

/// Kind of parent and what its name needs.
#[derive(Clone, Debug, PartialEq)]
pub enum Kind {
    /// Fixed-numbering parent: complete hydride name (hydro prefixes and
    /// indicated hydrogen included), e.g. "2,3-dihydro-1H-indene".
    Named {
        hyd: String,
        /// Locant index (1-based position in `labels`) of indicated hydrogen.
        ih: i32,
        /// Positions with hydro prefixes.
        hydro: Vec<i32>,
        /// Ring ketone position and its added hydrogen ("pyridin-2(1H)-one",
        /// "dihydrofuran-2(3H)-one"; R5-2), as locant indices.
        added: Option<(i32, i32)>,
        /// Positions whose exocyclic double bond replaces a ring double
        /// bond; the name is valid only when these are the suffix sites.
        exo: Vec<i32>,
    },
    /// Von Baeyer or spiro: name is `repl` + hydride(stem, enes, ynes).
    Bridged { stem: String, repl: String },
}

#[derive(Clone, Debug)]
pub struct Numbering {
    /// Drawn atoms in locant order.
    pub atoms: Vec<usize>,
    pub labels: Vec<String>,
    pub kind: Kind,
}

struct Tpl {
    core: &'static str,
    ih: &'static str,
    atoms: &'static str,
    bonds: &'static str,
    aliases: &'static [&'static str],
}

const CHAIN6: &str = "1-2 2-3 3-4 4-5 5-6 6-1";
const CHAIN5: &str = "1-2 2-3 3-4 4-5 5-1";
const NAPH: &str = "1-2 2-3 3-4 4-4a 4a-5 5-6 6-7 7-8 8-8a 8a-1 4a-8a";
const INDENE: &str = "1-2 2-3 3-3a 3a-4 4-5 5-6 6-7 7-7a 7a-1 3a-7a";
const FLUORENE: &str = "1-2 2-3 3-4 4-4a 4a-4b 4b-5 5-6 6-7 7-8 8-8a 8a-9 9-9a 9a-1 4a-9a 4b-8a";
const ANTHRA: &str = "1-2 2-3 3-4 4-4a 4a-10 10-10a 10a-5 5-6 6-7 7-8 8-8a 8a-9 9-9a 9a-1 4a-9a 8a-10a";

/// Parents with fixed numbering. Atoms are listed in locant order as
/// element + locant; `*` marks atoms without a double bond in the parent
/// (indicated hydrogen, furan-type O/S, pyrrole-type N, saturated rings).
const TEMPLATES: &[Tpl] = &[
    // Carbocycles.
    Tpl { core: "naphthalene", ih: "", atoms: "C1 C2 C3 C4 C4a C5 C6 C7 C8 C8a", bonds: NAPH, aliases: &[] },
    Tpl { core: "anthracene", ih: "", atoms: "C1 C2 C3 C4 C4a C5 C6 C7 C8 C8a C9 C9a C10 C10a", bonds: ANTHRA, aliases: &[] },
    Tpl {
        core: "phenanthrene",
        ih: "",
        atoms: "C1 C2 C3 C4 C4a C4b C5 C6 C7 C8 C8a C9 C10 C10a",
        bonds: "1-2 2-3 3-4 4-4a 4a-4b 4b-5 5-6 6-7 7-8 8-8a 8a-9 9-10 10-10a 10a-1 4a-10a 4b-8a",
        aliases: &[],
    },
    Tpl { core: "indene", ih: "1H", atoms: "C1* C2 C3 C3a C4 C5 C6 C7 C7a", bonds: INDENE, aliases: &[] },
    Tpl {
        core: "azulene",
        ih: "",
        atoms: "C1 C2 C3 C3a C4 C5 C6 C7 C8 C8a",
        bonds: "1-2 2-3 3-3a 3a-4 4-5 5-6 6-7 7-8 8-8a 8a-1 3a-8a",
        aliases: &[],
    },
    Tpl { core: "fluorene", ih: "9H", atoms: "C1 C2 C3 C4 C4a C4b C5 C6 C7 C8 C8a C9* C9a", bonds: FLUORENE, aliases: &[] },
    // Monocyclic heteroaromatics.
    Tpl { core: "pyridine", ih: "", atoms: "N1 C2 C3 C4 C5 C6", bonds: CHAIN6, aliases: &[] },
    Tpl { core: "pyrimidine", ih: "", atoms: "N1 C2 N3 C4 C5 C6", bonds: CHAIN6, aliases: &[] },
    Tpl { core: "pyrazine", ih: "", atoms: "N1 C2 C3 N4 C5 C6", bonds: CHAIN6, aliases: &[] },
    Tpl { core: "pyridazine", ih: "", atoms: "N1 N2 C3 C4 C5 C6", bonds: CHAIN6, aliases: &[] },
    Tpl { core: "1,3,5-triazine", ih: "", atoms: "N1 C2 N3 C4 N5 C6", bonds: CHAIN6, aliases: &["s-triazine"] },
    Tpl { core: "furan", ih: "", atoms: "O1* C2 C3 C4 C5", bonds: CHAIN5, aliases: &[] },
    Tpl { core: "thiophene", ih: "", atoms: "S1* C2 C3 C4 C5", bonds: CHAIN5, aliases: &[] },
    Tpl { core: "pyrrole", ih: "1H", atoms: "N1* C2 C3 C4 C5", bonds: CHAIN5, aliases: &[] },
    Tpl { core: "imidazole", ih: "1H", atoms: "N1* C2 N3 C4 C5", bonds: CHAIN5, aliases: &[] },
    Tpl { core: "pyrazole", ih: "1H", atoms: "N1* N2 C3 C4 C5", bonds: CHAIN5, aliases: &[] },
    Tpl { core: "1,3-oxazole", ih: "", atoms: "O1* C2 N3 C4 C5", bonds: CHAIN5, aliases: &["oxazole"] },
    Tpl { core: "1,2-oxazole", ih: "", atoms: "O1* N2 C3 C4 C5", bonds: CHAIN5, aliases: &["isoxazole"] },
    Tpl { core: "1,3-thiazole", ih: "", atoms: "S1* C2 N3 C4 C5", bonds: CHAIN5, aliases: &["thiazole"] },
    Tpl { core: "1,2-thiazole", ih: "", atoms: "S1* N2 C3 C4 C5", bonds: CHAIN5, aliases: &["isothiazole"] },
    Tpl { core: "1,2,4-triazole", ih: "1H", atoms: "N1* N2 C3 N4 C5", bonds: CHAIN5, aliases: &[] },
    Tpl { core: "1,2,3-triazole", ih: "1H", atoms: "N1* N2 N3 C4 C5", bonds: CHAIN5, aliases: &[] },
    Tpl { core: "tetrazole", ih: "1H", atoms: "N1* N2 N3 N4 C5", bonds: CHAIN5, aliases: &[] },
    Tpl { core: "pyran", ih: "2H", atoms: "O1* C2* C3 C4 C5 C6", bonds: CHAIN6, aliases: &[] },
    Tpl { core: "pyran", ih: "4H", atoms: "O1* C2 C3 C4* C5 C6", bonds: CHAIN6, aliases: &[] },
    Tpl { core: "thiopyran", ih: "2H", atoms: "S1* C2* C3 C4 C5 C6", bonds: CHAIN6, aliases: &[] },
    Tpl { core: "thiopyran", ih: "4H", atoms: "S1* C2 C3 C4* C5 C6", bonds: CHAIN6, aliases: &[] },
    // Fused heteroaromatics.
    Tpl { core: "indole", ih: "1H", atoms: "N1* C2 C3 C3a C4 C5 C6 C7 C7a", bonds: INDENE, aliases: &[] },
    Tpl { core: "1-benzofuran", ih: "", atoms: "O1* C2 C3 C3a C4 C5 C6 C7 C7a", bonds: INDENE, aliases: &["benzofuran"] },
    Tpl { core: "isobenzofuran", ih: "", atoms: "C1 O2* C3 C3a C4 C5 C6 C7 C7a", bonds: INDENE, aliases: &["2-benzofuran"] },
    Tpl { core: "isoindole", ih: "2H", atoms: "C1 N2* C3 C3a C4 C5 C6 C7 C7a", bonds: INDENE, aliases: &[] },
    Tpl {
        core: "1-benzothiophene",
        ih: "",
        atoms: "S1* C2 C3 C3a C4 C5 C6 C7 C7a",
        bonds: INDENE,
        aliases: &["benzothiophene", "benzo(b)thiophene"],
    },
    Tpl {
        core: "benzimidazole",
        ih: "1H",
        atoms: "N1* C2 N3 C3a C4 C5 C6 C7 C7a",
        bonds: INDENE,
        aliases: &["benzo(d)imidazole"],
    },
    Tpl {
        core: "1,3-benzoxazole",
        ih: "",
        atoms: "O1* C2 N3 C3a C4 C5 C6 C7 C7a",
        bonds: INDENE,
        aliases: &["benzoxazole", "benzo(d)oxazole"],
    },
    Tpl {
        core: "1,3-benzothiazole",
        ih: "",
        atoms: "S1* C2 N3 C3a C4 C5 C6 C7 C7a",
        bonds: INDENE,
        aliases: &["benzothiazole", "benzo(d)thiazole"],
    },
    Tpl { core: "indazole", ih: "1H", atoms: "N1* N2 C3 C3a C4 C5 C6 C7 C7a", bonds: INDENE, aliases: &[] },
    Tpl {
        core: "1,3-benzodioxole",
        ih: "2H",
        atoms: "O1* C2* O3* C3a C4 C5 C6 C7 C7a",
        bonds: INDENE,
        aliases: &["benzo(d)(1,3)dioxole"],
    },
    Tpl { core: "quinoline", ih: "", atoms: "N1 C2 C3 C4 C4a C5 C6 C7 C8 C8a", bonds: NAPH, aliases: &[] },
    Tpl { core: "isoquinoline", ih: "", atoms: "C1 N2 C3 C4 C4a C5 C6 C7 C8 C8a", bonds: NAPH, aliases: &[] },
    Tpl { core: "quinoxaline", ih: "", atoms: "N1 C2 C3 N4 C4a C5 C6 C7 C8 C8a", bonds: NAPH, aliases: &[] },
    Tpl { core: "quinazoline", ih: "", atoms: "N1 C2 N3 C4 C4a C5 C6 C7 C8 C8a", bonds: NAPH, aliases: &[] },
    Tpl { core: "cinnoline", ih: "", atoms: "N1 N2 C3 C4 C4a C5 C6 C7 C8 C8a", bonds: NAPH, aliases: &[] },
    Tpl { core: "phthalazine", ih: "", atoms: "C1 N2 N3 C4 C4a C5 C6 C7 C8 C8a", bonds: NAPH, aliases: &[] },
    Tpl {
        core: "purine",
        ih: "9H",
        atoms: "N1 C2 N3 C4 C5 C6 N7 C8 N9*",
        bonds: "1-2 2-3 3-4 4-5 5-6 6-1 5-7 7-8 8-9 9-4",
        aliases: &[],
    },
    Tpl {
        core: "purine",
        ih: "7H",
        atoms: "N1 C2 N3 C4 C5 C6 N7* C8 N9",
        bonds: "1-2 2-3 3-4 4-5 5-6 6-1 5-7 7-8 8-9 9-4",
        aliases: &[],
    },
    Tpl { core: "carbazole", ih: "9H", atoms: "C1 C2 C3 C4 C4a C4b C5 C6 C7 C8 C8a N9* C9a", bonds: FLUORENE, aliases: &[] },
    Tpl { core: "acridine", ih: "", atoms: "C1 C2 C3 C4 C4a C5 C6 C7 C8 C8a C9 C9a N10 C10a", bonds: ANTHRA, aliases: &[] },
    // Saturated rings with retained or replacement names.
    Tpl { core: "piperidine", ih: "", atoms: "N1* C2* C3* C4* C5* C6*", bonds: CHAIN6, aliases: &[] },
    Tpl { core: "piperazine", ih: "", atoms: "N1* C2* C3* N4* C5* C6*", bonds: CHAIN6, aliases: &[] },
    Tpl { core: "morpholine", ih: "", atoms: "O1* C2* C3* N4* C5* C6*", bonds: CHAIN6, aliases: &[] },
    Tpl { core: "thiomorpholine", ih: "", atoms: "S1* C2* C3* N4* C5* C6*", bonds: CHAIN6, aliases: &[] },
    Tpl { core: "1,4-dioxane", ih: "", atoms: "O1* C2* C3* O4* C5* C6*", bonds: CHAIN6, aliases: &["dioxane"] },
    Tpl { core: "1,3-dioxane", ih: "", atoms: "O1* C2* O3* C4* C5* C6*", bonds: CHAIN6, aliases: &[] },
    Tpl { core: "pyrrolidine", ih: "", atoms: "N1* C2* C3* C4* C5*", bonds: CHAIN5, aliases: &[] },
    Tpl { core: "imidazolidine", ih: "", atoms: "N1* C2* N3* C4* C5*", bonds: CHAIN5, aliases: &[] },
    Tpl { core: "pyrazolidine", ih: "", atoms: "N1* N2* C3* C4* C5*", bonds: CHAIN5, aliases: &[] },
    Tpl { core: "1,3-dioxolane", ih: "", atoms: "O1* C2* O3* C4* C5*", bonds: CHAIN5, aliases: &["dioxolane"] },
    Tpl { core: "1,3-oxazolidine", ih: "", atoms: "O1* C2* N3* C4* C5*", bonds: CHAIN5, aliases: &["oxazolidine"] },
    Tpl { core: "1,3-thiazolidine", ih: "", atoms: "S1* C2* N3* C4* C5*", bonds: CHAIN5, aliases: &["thiazolidine"] },
    Tpl { core: "1,3,2-dioxaborolane", ih: "", atoms: "O1* B2* O3* C4* C5*", bonds: CHAIN5, aliases: &[] },
    Tpl { core: "oxirane", ih: "", atoms: "O1* C2* C3*", bonds: "1-2 2-3 3-1", aliases: &["epoxide"] },
    Tpl { core: "aziridine", ih: "", atoms: "N1* C2* C3*", bonds: "1-2 2-3 3-1", aliases: &[] },
    Tpl { core: "thiirane", ih: "", atoms: "S1* C2* C3*", bonds: "1-2 2-3 3-1", aliases: &[] },
    Tpl { core: "oxetane", ih: "", atoms: "O1* C2* C3* C4*", bonds: "1-2 2-3 3-4 4-1", aliases: &[] },
    Tpl { core: "azetidine", ih: "", atoms: "N1* C2* C3* C4*", bonds: "1-2 2-3 3-4 4-1", aliases: &[] },
    Tpl { core: "thietane", ih: "", atoms: "S1* C2* C3* C4*", bonds: "1-2 2-3 3-4 4-1", aliases: &[] },
    Tpl { core: "azepane", ih: "", atoms: "N1* C2* C3* C4* C5* C6* C7*", bonds: "1-2 2-3 3-4 4-5 5-6 6-7 7-1", aliases: &[] },
    Tpl { core: "oxepane", ih: "", atoms: "O1* C2* C3* C4* C5* C6* C7*", bonds: "1-2 2-3 3-4 4-5 5-6 6-7 7-1", aliases: &[] },
];

struct Parsed {
    el: Vec<String>,
    labels: Vec<String>,
    star: Vec<bool>,
    bonds: Vec<(usize, usize)>,
}
fn parse_tpl(t: &Tpl) -> Parsed {
    let mut p = Parsed { el: vec![], labels: vec![], star: vec![], bonds: vec![] };
    for tok in t.atoms.split_whitespace() {
        let star = tok.ends_with('*');
        let tok = tok.trim_end_matches('*');
        let k = tok.find(|c: char| c.is_ascii_digit()).unwrap_or(tok.len());
        p.el.push(tok[..k].to_string());
        p.labels.push(tok[k..].to_string());
        p.star.push(star);
    }
    for b in t.bonds.split_whitespace() {
        let (x, y) = b.split_once('-').unwrap();
        let ix = p.labels.iter().position(|l| l == x).unwrap();
        let iy = p.labels.iter().position(|l| l == y).unwrap();
        p.bonds.push((ix, iy));
    }
    p
}

const MULT: [&str; 21] = [
    "", "", "di", "tri", "tetra", "penta", "hexa", "hepta", "octa", "nona", "deca", "undeca", "dodeca",
    "trideca", "tetradeca", "pentadeca", "hexadeca", "heptadeca", "octadeca", "nonadeca", "icosa",
];
const STEMS: [&str; 31] = [
    "", "meth", "eth", "prop", "but", "pent", "hex", "hept", "oct", "non", "dec", "undec", "dodec",
    "tridec", "tetradec", "pentadec", "hexadec", "heptadec", "octadec", "nonadec", "icos", "henicos",
    "docos", "tricos", "tetracos", "pentacos", "hexacos", "heptacos", "octacos", "nonacos", "triacont",
];

/// Drawn ring system: atoms, elements, ring bonds with orders, and the
/// number of exocyclic double bonds per atom.
pub struct System<'a> {
    pub atoms: &'a [usize],
    pub el: &'a [String],
    /// (a, b, order) for bonds between atoms of the system.
    pub bonds: &'a [(usize, usize, u8)],
    pub exo_double: &'a dyn Fn(usize) -> bool,
}

fn hydro_prefix(hydro: &[i32], labels: &[String], all: bool) -> String {
    if hydro.is_empty() {
        return String::new();
    }
    let m = MULT[hydro.len().min(20)];
    if all {
        format!("{m}hydro")
    } else {
        let l: Vec<&str> = hydro.iter().map(|&k| labels[k as usize - 1].as_str()).collect();
        format!("{}-{m}hydro", l.join(","))
    }
}

/// Every numbering of a drawn ring system allowed by the ring rules, or
/// None when the system is outside the supported parents.
pub fn numberings(s: &System) -> Option<Vec<Numbering>> {
    let n = s.atoms.len();
    let pos = |a: usize| s.atoms.iter().position(|&x| x == a);
    let mut adj = vec![vec![]; n];
    let mut dbl = vec![0u8; n];
    for &(a, b, o) in s.bonds {
        let (i, j) = (pos(a)?, pos(b)?);
        if o > 2 {
            return None;
        }
        adj[i].push(j);
        adj[j].push(i);
        if o == 2 {
            dbl[i] += 1;
            dbl[j] += 1;
        }
    }
    let mut out = vec![];
    for t in TEMPLATES {
        let p = parse_tpl(t);
        if p.el.len() != n || p.bonds.len() != s.bonds.len() {
            continue;
        }
        let mut tadj = vec![vec![]; n];
        for &(x, y) in &p.bonds {
            tadj[x].push(y);
            tadj[y].push(x);
        }
        for map in isomorphisms(&p, &tadj, s, &adj) {
            // map[template atom] = system index
            let mut hydro = vec![];
            let mut exo = vec![];
            let mut ok = true;
            for (i, &a) in map.iter().enumerate() {
                let want = u8::from(!p.star[i]);
                if dbl[a] > want || dbl[a] > 1 {
                    ok = false;
                    break;
                }
                if dbl[a] < want {
                    // An exocyclic double bond (ring ketone) takes the place
                    // of a ring double bond: "furan-2,5-dione".
                    if (s.exo_double)(s.atoms[a]) {
                        exo.push(i as i32 + 1)
                    } else {
                        hydro.push(i as i32 + 1)
                    }
                }
            }
            if !ok || (hydro.len() + exo.len()) % 2 == 1 {
                continue;
            }
            // An odd number of them needs added hydrogen at the lowest
            // saturated position: "pyridin-2(1H)-one".
            let added = if exo.len() % 2 == 1 {
                if hydro.is_empty() {
                    continue;
                }
                Some((exo[0], hydro.remove(0)))
            } else {
                None
            };
            let hydrogenatable = p.star.iter().filter(|x| !**x).count();
            let all = hydro.len() + exo.len() + usize::from(added.is_some()) == hydrogenatable;
            let hp = hydro_prefix(&hydro, &p.labels, all && !hydro.is_empty());
            let ih = if t.ih.is_empty() {
                0
            } else {
                let l = t.ih.trim_end_matches('H');
                p.labels.iter().position(|x| x == l).map_or(0, |k| k as i32 + 1)
            };
            let hyd = match (hp.is_empty(), t.ih.is_empty()) {
                (true, true) => t.core.to_string(),
                (true, false) => format!("{}-{}", t.ih, t.core),
                (false, true) => format!("{hp}{}", t.core),
                (false, false) => format!("{hp}-{}-{}", t.ih, t.core),
            };
            out.push(Numbering {
                atoms: (0..n).map(|i| s.atoms[map[i]]).collect(),
                labels: p.labels.clone(),
                kind: Kind::Named { hyd, ih, hydro, added, exo },
            })
        }
    }
    if !out.is_empty() {
        // Parents needing the fewest hydro prefixes (piperidine, not
        // hexahydropyridine).
        let fewest = out.iter().map(|x| match &x.kind {
            Kind::Named { hydro, added, .. } => (added.is_some(), hydro.len()),
            Kind::Bridged { .. } => (false, 0),
        });
        let min = fewest.clone().min().unwrap_or((false, 0));
        let keep: Vec<bool> = fewest.map(|h| h == min).collect();
        let mut k = 0;
        out.retain(|_| {
            k += 1;
            keep[k - 1]
        });
        return Some(out);
    }
    // Von Baeyer and spiro systems: no fixed numbering.
    let rings = s.bonds.len() + 1 - n;
    if rings < 2 || n > 24 {
        return None;
    }
    let deg: Vec<usize> = adj.iter().map(Vec::len).collect();
    let orders: Vec<Vec<usize>> = if rings == 2 && deg.iter().filter(|&&d| d == 4).count() == 1 && deg.iter().all(|&d| d == 2 || d == 4) {
        spiro(&adj)?
    } else if deg.iter().all(|&d| d <= 3) {
        von_baeyer(&adj)?.into_iter().map(|x| x.0).collect()
    } else {
        return None;
    };
    // Descriptor from the first numbering (all share it).
    let desc = if rings == 2 && deg.contains(&4) {
        let small = orders[0].iter().position(|&a| deg[a] == 4).unwrap();
        format!("spiro[{}.{}]", small, n - 1 - small)
    } else {
        von_baeyer(&adj)?[0].1.clone()
    };
    let stem = format!("{desc}{}", STEMS.get(n)?);
    // Heteroatoms: lowest locants together, then in O, S, Se, Te, N, P, Si, B order.
    const ORDER: [&str; 9] = ["O", "S", "Se", "Te", "N", "P", "As", "Si", "B"];
    let key = |o: &Vec<usize>| -> Option<(Vec<usize>, Vec<usize>)> {
        let mut all = vec![];
        let mut by = vec![];
        for e in ORDER {
            for (k, &a) in o.iter().enumerate() {
                if s.el[s.atoms[a]] == e {
                    all.push(k + 1);
                    by.push(k + 1)
                }
            }
        }
        if o.iter().any(|&a| s.el[s.atoms[a]] != "C" && !ORDER.contains(&s.el[s.atoms[a]].as_str())) {
            return None;
        }
        all.sort_unstable();
        Some((all, by))
    };
    let keys: Vec<(Vec<usize>, Vec<usize>)> = orders.iter().map(key).collect::<Option<_>>()?;
    let best = keys.iter().min()?.clone();
    for (o, k) in orders.iter().zip(&keys) {
        if *k != best {
            continue;
        }
        let mut repl = vec![];
        for e in ORDER {
            let locs: Vec<String> = o
                .iter()
                .enumerate()
                .filter(|(_, &a)| s.el[s.atoms[a]] == e)
                .map(|(k, _)| (k + 1).to_string())
                .collect();
            if locs.is_empty() {
                continue;
            }
            let word = match e {
                "O" => "oxa",
                "S" => "thia",
                "Se" => "selena",
                "Te" => "tellura",
                "N" => "aza",
                "P" => "phospha",
                "As" => "arsa",
                "Si" => "sila",
                _ => "bora",
            };
            repl.push(format!("{}-{}{word}", locs.join(","), MULT[locs.len().min(20)]));
        }
        out.push(Numbering {
            atoms: o.iter().map(|&a| s.atoms[a]).collect(),
            labels: (1..=n).map(|k| k.to_string()).collect(),
            kind: Kind::Bridged {
                stem: stem.clone(),
                repl: repl.join("-"),
            },
        })
    }
    Some(out)
}

/// All bijections template → system preserving elements and ring bonds.
fn isomorphisms(p: &Parsed, tadj: &[Vec<usize>], s: &System, adj: &[Vec<usize>]) -> Vec<Vec<usize>> {
    let n = p.el.len();
    // Template atoms in BFS order so each has a mapped neighbour.
    let mut order = vec![0];
    let mut seen = vec![false; n];
    seen[0] = true;
    let mut k = 0;
    while k < order.len() {
        for &j in &tadj[order[k]] {
            if !seen[j] {
                seen[j] = true;
                order.push(j)
            }
        }
        k += 1
    }
    if order.len() != n {
        return vec![];
    }
    let mut out = vec![];
    let mut map = vec![usize::MAX; n];
    let mut used = vec![false; n];
    #[allow(clippy::too_many_arguments)]
    fn go(
        k: usize,
        order: &[usize],
        p: &Parsed,
        tadj: &[Vec<usize>],
        s: &System,
        adj: &[Vec<usize>],
        map: &mut Vec<usize>,
        used: &mut Vec<bool>,
        out: &mut Vec<Vec<usize>>,
    ) {
        if out.len() > 64 {
            return;
        }
        if k == order.len() {
            out.push(map.clone());
            return;
        }
        let t = order[k];
        for c in 0..adj.len() {
            if used[c] || s.el[s.atoms[c]] != p.el[t] || adj[c].len() != tadj[t].len() {
                continue;
            }
            let ok = tadj[t]
                .iter()
                .all(|&u| map[u] == usize::MAX || adj[c].contains(&map[u]));
            if !ok {
                continue;
            }
            map[t] = c;
            used[c] = true;
            go(k + 1, order, p, tadj, s, adj, map, used, out);
            map[t] = usize::MAX;
            used[c] = false;
        }
    }
    go(0, &order, p, tadj, s, adj, &mut map, &mut used, &mut out);
    out
}

/// Monospiro numberings: start next to the spiro atom in the smaller ring.
fn spiro(adj: &[Vec<usize>]) -> Option<Vec<Vec<usize>>> {
    let sp = (0..adj.len()).find(|&a| adj[a].len() == 4)?;
    // Walk each ring from the spiro atom.
    let mut rings: Vec<Vec<usize>> = vec![];
    let mut done = vec![];
    for &start in &adj[sp] {
        if done.contains(&start) {
            continue;
        }
        let mut path = vec![start];
        let mut prev = sp;
        let mut cur = start;
        loop {
            let next = *adj[cur].iter().find(|&&x| x != prev)?;
            if next == sp {
                break;
            }
            path.push(next);
            prev = cur;
            cur = next;
            if path.len() > adj.len() {
                return None;
            }
        }
        done.push(start);
        done.push(cur);
        rings.push(path);
    }
    if rings.len() != 2 {
        return None;
    }
    rings.sort_by_key(Vec::len);
    let mut out = vec![];
    let firsts: Vec<(usize, usize)> = if rings[0].len() == rings[1].len() { vec![(0, 1), (1, 0)] } else { vec![(0, 1)] };
    for (a, b) in firsts {
        for ra in [rings[a].clone(), rings[a].iter().rev().copied().collect()] {
            for rb in [rings[b].clone(), rings[b].iter().rev().copied().collect::<Vec<_>>()] {
                let mut o = ra.clone();
                o.push(sp);
                o.extend(rb);
                out.push(o)
            }
        }
    }
    Some(out)
}

/// Von Baeyer numberings with their descriptor, e.g. "bicyclo[2.2.1]".
fn von_baeyer(adj: &[Vec<usize>]) -> Option<Vec<(Vec<usize>, String)>> {
    let n = adj.len();
    if n > 20 {
        return None;
    }
    let edges: Vec<(usize, usize)> = (0..n).flat_map(|a| adj[a].iter().filter(move |&&b| b > a).map(move |&b| (a, b))).collect();
    let rings = edges.len() + 1 - n;
    // Largest cycles (main ring candidates).
    let mut cycles: Vec<Vec<usize>> = vec![];
    let mut budget = 200_000u32;
    fn dfs(adj: &[Vec<usize>], start: usize, path: &mut Vec<usize>, out: &mut Vec<Vec<usize>>, budget: &mut u32) {
        if *budget == 0 {
            return;
        }
        *budget -= 1;
        let cur = *path.last().unwrap();
        for &x in &adj[cur] {
            if x == start && path.len() > 2 {
                out.push(path.clone())
            } else if x > start && !path.contains(&x) {
                path.push(x);
                dfs(adj, start, path, out, budget);
                path.pop();
            }
        }
    }
    for s in 0..n {
        dfs(adj, s, &mut vec![s], &mut cycles, &mut budget);
    }
    let max = cycles.iter().map(Vec::len).max()?;
    let mains: Vec<Vec<usize>> = cycles.into_iter().filter(|c| c.len() == max).collect();
    let has = |a: usize, b: usize| adj[a].contains(&b);
    let key = |a: usize, b: usize| (a.min(b), a.max(b));
    // (numbering, main bridge size, asymmetry, secondary descriptor parts)
    type Cand = (Vec<usize>, Vec<(usize, usize, usize)>, (usize, usize, usize));
    let mut cands: Vec<(usize, usize, Cand)> = vec![];
    for m in &mains {
        let in_m: Vec<bool> = (0..n).map(|a| m.contains(&a)).collect();
        // Bridges between two main-ring atoms through atoms outside it.
        let mut bridges: Vec<Vec<usize>> = vec![];
        for (i, &u) in m.iter().enumerate() {
            for &v in m.iter().skip(i + 1) {
                // Direct bond not in the main ring.
                let pu = m.iter().position(|&x| x == u).unwrap();
                let pv = m.iter().position(|&x| x == v).unwrap();
                let consecutive = (pu + 1) % m.len() == pv || (pv + 1) % m.len() == pu;
                if has(u, v) && !consecutive {
                    bridges.push(vec![u, v])
                }
            }
            // Paths through outside atoms.
            let mut stack = vec![vec![u]];
            while let Some(path) = stack.pop() {
                let cur = *path.last().unwrap();
                for &x in &adj[cur] {
                    if path.contains(&x) {
                        continue;
                    }
                    if in_m[x] {
                        if path.len() > 1 && x > u {
                            let mut p = path.clone();
                            p.push(x);
                            bridges.push(p)
                        }
                    } else if path.len() < n {
                        let mut p = path.clone();
                        p.push(x);
                        stack.push(p)
                    }
                }
            }
        }
        let best = bridges.iter().map(|b| b.len() - 2).max()?;
        for b in bridges.iter().filter(|b| b.len() - 2 == best) {
            let (u, v) = (b[0], *b.last().unwrap());
            let pu = m.iter().position(|&x| x == u).unwrap();
            let pv = m.iter().position(|&x| x == v).unwrap();
            let l = m.len();
            let seg1 = (pv + l - pu) % l - 1;
            let seg2 = l - 2 - seg1;
            let asym = seg1.abs_diff(seg2);
            // Start at either bridgehead, go round the longer segment first.
            for (start, end, inner) in [(u, v, b.clone()), (v, u, b.iter().rev().copied().collect::<Vec<_>>())] {
                let ps = m.iter().position(|&x| x == start).unwrap();
                for dir in [1, l - 1] {
                    let ring_order: Vec<usize> = (0..l).map(|k| m[(ps + dir * k) % l]).collect();
                    let pe = ring_order.iter().position(|&x| x == end).unwrap();
                    if pe - 1 < l - pe - 1 {
                        continue; // shorter segment first
                    }
                    let mut num = ring_order.clone();
                    // Main bridge from the end nearer atom 1.
                    num.extend(inner[1..inner.len() - 1].iter().copied());
                    let mut used: Vec<(usize, usize)> = (0..l).map(|k| key(ring_order[k], ring_order[(k + 1) % l])).collect();
                    used.extend(inner.windows(2).map(|w| key(w[0], w[1])));
                    // Secondary bridges.
                    let Some(sec) = secondary(adj, &mut num, used) else { continue };
                    cands.push((best, asym, (num, sec, (pe - 1, l - pe - 1, best))));
                }
            }
        }
    }
    let top_b = cands.iter().map(|c| c.0).max()?;
    let min_asym = cands.iter().filter(|c| c.0 == top_b).map(|c| c.1).min()?;
    let mut list: Vec<Cand> = cands
        .into_iter()
        .filter(|c| c.0 == top_b && c.1 == min_asym)
        .map(|c| c.2)
        .collect();
    // Superscripts as low as possible.
    let sup = |c: &Cand| -> Vec<usize> { c.1.iter().flat_map(|s| [s.1, s.2]).collect() };
    let best_sup = list.iter().map(sup).min()?;
    list.retain(|c| sup(c) == best_sup);
    let mut out = vec![];
    for (num, sec, (seg1, seg2, main_bridge)) in list {
        if num.len() != n {
            continue;
        }
        let mut desc = format!("{seg1}.{seg2}.{main_bridge}");
        for (size, x, y) in &sec {
            desc += &format!(".{size}^{{{x},{y}}}");
        }
        let prefix = if rings == 2 { "bi".to_string() } else { MULT[rings.min(20)].to_string() };
        out.push((num, format!("{prefix}cyclo[{desc}]")));
    }
    if out.is_empty() {
        None
    } else {
        Some(out)
    }
}

/// Numbers secondary bridges (largest first, atoms from the end nearer
/// the higher-numbered bridgehead). Returns (size, lower, higher locant).
fn secondary(adj: &[Vec<usize>], num: &mut Vec<usize>, mut used: Vec<(usize, usize)>) -> Option<Vec<(usize, usize, usize)>> {
    let n = adj.len();
    let key = |a: usize, b: usize| (a.min(b), a.max(b));
    let total = (0..n).map(|a| adj[a].len()).sum::<usize>() / 2;
    let mut out = vec![];
    loop {
        used.sort_unstable();
        used.dedup();
        if num.len() == n && used.len() == total {
            return Some(out);
        }
        let numbered: Vec<bool> = (0..n).map(|a| num.contains(&a)).collect();
        let loc = |a: usize| num.iter().position(|&y| y == a).unwrap() + 1;
        // Candidate bridges: paths from a numbered atom through unnumbered
        // atoms to another numbered atom, or unused direct bonds.
        let mut best: Option<(usize, usize, usize, Vec<usize>)> = None;
        for a in (0..n).filter(|&a| numbered[a]) {
            let mut stack = vec![vec![a]];
            while let Some(path) = stack.pop() {
                let cur = *path.last().unwrap();
                for &x in &adj[cur] {
                    if path.contains(&x) {
                        continue;
                    }
                    if numbered[x] {
                        if path.len() == 1 && (used.contains(&key(a, x)) || a > x) {
                            continue;
                        }
                        let inner = path.len() - 1;
                        let (lo, hi) = (loc(a).min(loc(x)), loc(a).max(loc(x)));
                        let better = match &best {
                            None => true,
                            Some(b) => (std::cmp::Reverse(inner), lo, hi) < (std::cmp::Reverse(b.0), b.1, b.2),
                        };
                        if better {
                            let mut p = path.clone();
                            p.push(x);
                            best = Some((inner, lo, hi, p))
                        }
                    } else {
                        let mut p = path.clone();
                        p.push(x);
                        stack.push(p)
                    }
                }
            }
        }
        let (inner, lo, hi, path) = best?;
        used.extend(path.windows(2).map(|w| key(w[0], w[1])));
        // Inner atoms from the end nearer the higher-numbered bridgehead.
        let mid = &path[1..path.len() - 1];
        if loc(path[0]) == hi {
            num.extend(mid.iter().copied())
        } else {
            num.extend(mid.iter().rev().copied())
        }
        out.push((inner, lo, hi));
        if out.len() > 8 {
            return None;
        }
    }
}

// ---------------------------------------------------------------- name to skeleton

/// Skeleton of a named ring parent: elements, bonds (with Kekulé orders)
/// and labels in locant order.
#[derive(Clone, Debug)]
pub struct Skeleton {
    pub el: Vec<String>,
    pub bonds: Vec<(usize, usize, u8)>,
    pub labels: Vec<String>,
}

/// Parses a fixed-numbering parent with optional hydro prefixes and
/// indicated hydrogen: "2,3-dihydro-1H-indene", "pyridine", "tetrahydrofuran".
#[cfg(test)]
pub fn build_named(name: &str) -> Option<Skeleton> {
    build_named_sat(name, &[])
}

/// As [`build_named`], with ring ketone and added-hydrogen positions `sat`
/// (labels) that carry no ring double bond: "dihydrofuran-2(3H)-one" is
/// "dihydrofuran" with 2 and 3 saturated.
pub fn build_named_sat(name: &str, sat: &[String]) -> Option<Skeleton> {
    // Split off hydro prefix: "<locs>-<mult>hydro" or "<mult>hydro".
    let (hydro, rest) = split_hydro(name);
    let (ih, core) = match rest.split_once('-') {
        Some((h, c)) if h.ends_with(['h', 'H']) && h[..h.len() - 1].chars().all(|c| c.is_ascii_alphanumeric()) && !h.is_empty() && h.as_bytes()[0].is_ascii_digit() => {
            (Some(h[..h.len() - 1].to_string()), c)
        }
        _ => (None, rest),
    };
    for t in TEMPLATES {
        let names: Vec<&str> = std::iter::once(t.core).chain(t.aliases.iter().copied()).collect();
        if !names.contains(&core) {
            continue;
        }
        let want_ih = t.ih.trim_end_matches('H');
        match &ih {
            Some(h) if h.as_str() != want_ih => continue,
            None if !t.ih.is_empty() && t.ih != "1H" && t.ih != "2H" && t.ih != "9H" => {}
            _ => {}
        }
        let p = parse_tpl(t);
        let n = p.el.len();
        // Positions that get hydrogens.
        let mut satd = vec![];
        for l in sat {
            satd.push(p.labels.iter().position(|x| x == l)?)
        }
        let hydrogenatable: Vec<usize> = (0..n).filter(|&i| !p.star[i] && !satd.contains(&i)).collect();
        let hyd: Vec<usize> = match &hydro {
            None => vec![],
            Some((None, k)) => {
                if *k != hydrogenatable.len() {
                    continue;
                }
                hydrogenatable.clone()
            }
            Some((Some(locs), k)) => {
                if locs.len() != *k {
                    continue;
                }
                let mut v = vec![];
                for l in locs {
                    v.push(p.labels.iter().position(|x| x == l)?)
                }
                v
            }
        };
        let need: Vec<bool> = (0..n).map(|i| !p.star[i] && !hyd.contains(&i) && !satd.contains(&i)).collect();
        let dbl = kekule(n, &p.bonds, &need)?;
        let bonds = p
            .bonds
            .iter()
            .zip(&dbl)
            .map(|(&(a, b), &d)| (a, b, if d { 2 } else { 1 }))
            .collect();
        return Some(Skeleton {
            el: p.el,
            bonds,
            labels: p.labels,
        });
    }
    None
}

/// Hydro prefix: optional locants and the number of added hydrogens.
type Hydro = Option<(Option<Vec<String>>, usize)>;
fn split_hydro(name: &str) -> (Hydro, &str) {
    for k in (2..=20).rev() {
        let word = format!("{}hydro", MULT[k]);
        if let Some(rest) = name.strip_prefix(&word) {
            let rest = rest.strip_prefix('-').unwrap_or(rest);
            return (Some((None, k)), rest);
        }
        if let Some(i) = name.find(&format!("-{word}")) {
            let locs: Vec<String> = name[..i].split(',').map(str::to_string).collect();
            if locs.iter().all(|l| !l.is_empty() && l.as_bytes()[0].is_ascii_digit()) {
                let rest = &name[i + 1 + word.len()..];
                let rest = rest.strip_prefix('-').unwrap_or(rest);
                return (Some((Some(locs), k)), rest);
            }
        }
    }
    (None, name)
}

/// Double bonds so that each atom with `need` gets exactly one.
fn kekule(n: usize, bonds: &[(usize, usize)], need: &[bool]) -> Option<Vec<bool>> {
    let mut dbl = vec![false; bonds.len()];
    let mut left: Vec<bool> = need.to_vec();
    fn go(k: usize, bonds: &[(usize, usize)], left: &mut Vec<bool>, dbl: &mut Vec<bool>, n: usize, budget: &mut u32) -> bool {
        let Some(i) = (0..n).find(|&i| left[i]) else { return true };
        if *budget == 0 {
            return false;
        }
        *budget -= 1;
        let _ = k;
        for (e, &(a, b)) in bonds.iter().enumerate() {
            if dbl[e] || (a != i && b != i) {
                continue;
            }
            let j = a + b - i;
            if !left[j] {
                continue;
            }
            dbl[e] = true;
            left[i] = false;
            left[j] = false;
            if go(k + 1, bonds, left, dbl, n, budget) {
                return true;
            }
            dbl[e] = false;
            left[i] = true;
            left[j] = true;
        }
        false
    }
    let mut budget = 100_000;
    go(0, bonds, &mut left, &mut dbl, n, &mut budget).then_some(dbl)
}

/// Skeleton of "bicyclo[2.2.1]heptane"-style and "spiro[4.5]decane"-style
/// descriptors (without the alkane ending): numbered atoms and bonds.
pub fn build_bridged(desc: &str, n: usize) -> Option<Vec<(usize, usize)>> {
    if !(3..=40).contains(&n) {
        return None;
    }
    if let Some(r) = desc.strip_prefix("spiro[").or_else(|| desc.strip_prefix("spiro(")) {
        let inner = r.strip_suffix([']', ')'])?;
        let (a, b) = inner.split_once('.')?;
        let (x, y): (usize, usize) = (a.parse().ok()?, b.parse().ok()?);
        if x == 0 || y == 0 || x > y || x + y + 1 != n {
            return None;
        }
        let sp = x; // 0-based index of the spiro atom
        let mut bonds = vec![];
        for k in 0..x {
            bonds.push((k, k + 1))
        }
        bonds.push((sp, 0));
        let mut prev = sp;
        for k in x + 1..n {
            bonds.push((prev, k));
            prev = k
        }
        bonds.push((prev, sp));
        return Some(bonds);
    }
    let open = desc.find(['[', '('])?;
    let prefix = &desc[..open];
    let rings = if prefix == "bicyclo" {
        2
    } else {
        (3..=20).find(|&k| prefix == format!("{}cyclo", MULT[k]))?
    };
    let inner = desc[open + 1..].strip_suffix([']', ')'])?;
    let parts: Vec<&str> = inner.split('.').collect();
    if parts.len() != rings + 1 {
        return None;
    }
    let num = |s: &str| s.parse::<usize>().ok();
    let (a, b, c) = (num(parts[0])?, num(parts[1])?, num(parts[2])?);
    if a < b || b < c {
        return None;
    }
    let mut bonds = vec![];
    let l = a + b + 2;
    for k in 0..l {
        bonds.push((k, (k + 1) % l))
    }
    // Main bridge between atoms 1 and a+2 (0-based 0 and a+1).
    let mut next = l;
    let mut prev = 0;
    for _ in 0..c {
        bonds.push((prev, next));
        prev = next;
        next += 1
    }
    bonds.push((prev, a + 1));
    // Secondary bridges "k^{x,y}".
    for s in &parts[3..] {
        let (k, sup) = s.split_once('^')?;
        let k = num(k)?;
        let sup = sup.trim_start_matches(['{', '(']).trim_end_matches(['}', ')']);
        let (x, y) = sup.split_once(',')?;
        let (x, y) = (num(x)?.checked_sub(1)?, num(y)?.checked_sub(1)?);
        let (lo, hi) = (x.min(y), x.max(y));
        if hi >= next {
            return None;
        }
        // Atoms numbered from the end nearer the higher bridgehead.
        let mut prev = hi;
        for _ in 0..k {
            bonds.push((prev, next));
            prev = next;
            next += 1
        }
        bonds.push((prev, lo));
    }
    (next == n).then_some(bonds)
}

/// Template names for the parser, longest first.
pub fn parent_names() -> Vec<&'static str> {
    let mut v: Vec<&'static str> = TEMPLATES
        .iter()
        .flat_map(|t| std::iter::once(t.core).chain(t.aliases.iter().copied()))
        .collect();
    v.sort_by_key(|s| std::cmp::Reverse(s.len()));
    v.dedup();
    v
}

#[cfg(test)]
mod tests {
    use super::*;

    fn system(smi: &str) -> Vec<Numbering> {
        let d = crate::model::Doc::from_smiles(smi).unwrap();
        let d = crate::aromatic::whole_orders(&d).into_owned();
        let el: Vec<String> = d.atoms.iter().map(|a| a.e.clone()).collect();
        let atoms: Vec<usize> = (0..el.len()).collect();
        let bonds: Vec<(usize, usize, u8)> = d.bonds.iter().map(|b| (b.0, b.1, crate::model::int_order(b.2))).collect();
        numberings(&System { atoms: &atoms, el: &el, bonds: &bonds, exo_double: &|_| false }).unwrap()
    }

    #[test]
    fn von_baeyer_descriptors() {
        for (smi, stem) in [
            ("C1CC2CCC1C2", "bicyclo[2.2.1]hept"),
            ("C1CC2CCC1CC2", "bicyclo[2.2.2]oct"),
            ("C1CC2CC2C1", "bicyclo[3.1.0]hex"),
            ("C1C2CC3CC1CC(C2)C3", "tricyclo[3.3.1.1^{3,7}]dec"),
            ("C1CCC2(CC1)CCCC2", "spiro[4.5]dec"),
            ("C1CC12CC2", "spiro[2.2]pent"),
        ] {
            let v = system(smi);
            match &v[0].kind {
                Kind::Bridged { stem: s, .. } => assert_eq!(s, stem, "{smi}"),
                k => panic!("{smi}: {k:?}"),
            }
        }
    }

    #[test]
    fn named_parents_and_hydro() {
        let hyd = |smi: &str| match &system(smi)[0].kind {
            Kind::Named { hyd, .. } => hyd.clone(),
            k => panic!("{k:?}"),
        };
        assert_eq!(hyd("c1ccc2ccccc2c1"), "naphthalene");
        assert_eq!(hyd("C1CCc2ccccc2C1"), "1,2,3,4-tetrahydronaphthalene");
        assert_eq!(hyd("C1Cc2ccccc2C1"), "2,3-dihydro-1H-indene");
        assert_eq!(hyd("C1CCOC1"), "tetrahydrofuran");
        assert_eq!(hyd("C1=CC=C2C(=C1)C=CN2"), "1H-indole");
        for name in ["2,3-dihydro-1H-indene", "pyridine", "tetrahydrofuran", "9H-purine", "decahydronaphthalene", "1H-indole"] {
            assert!(build_named(name).is_some(), "{name}");
        }
        assert_eq!(build_bridged("bicyclo[2.2.1]", 7).unwrap().len(), 8);
        assert_eq!(build_bridged("tricyclo[3.3.1.1^{3,7}]", 10).unwrap().len(), 12);
        assert_eq!(build_bridged("spiro[4.5]", 10).unwrap().len(), 11);
    }
}
