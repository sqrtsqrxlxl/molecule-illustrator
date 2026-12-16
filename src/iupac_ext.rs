//! Structure to Name and Name to Structure beyond one neutral organic
//! molecule (R5-2): salts ("sodium benzoate", "N,N-diethylethanaminium
//! chloride"), acid addition salts ("… hydrochloride"), hydrates, mixtures
//! ("A compound with B (1:1)"), inorganic ions, acyclic anhydrides
//! ("ethanoic anhydride"), oximes and hydrazones as functional-class names
//! ("propan-2-one oxime"), Grignard and organolithium reagents
//! ("phenylmagnesium bromide", "butyllithium"), radicals ("methyl",
//! "ethoxyl") and zwitterions named as drawn or, by preference, as the
//! neutral compound. One organic component is named by `crate::iupac`.
use crate::iupac::{self, Mg, MULT, MULTX};
use crate::model::*;

/// Metal cations named by their element.
const METALS: [(&str, &str, i32); 13] = [
    ("Li", "lithium", 1),
    ("Na", "sodium", 1),
    ("K", "potassium", 1),
    ("Rb", "rubidium", 1),
    ("Cs", "cesium", 1),
    ("Mg", "magnesium", 2),
    ("Ca", "calcium", 2),
    ("Sr", "strontium", 2),
    ("Ba", "barium", 2),
    ("Zn", "zinc", 2),
    ("Ag", "silver", 1),
    ("Al", "aluminum", 3),
    ("Cu", "copper", 2),
];

/// Inorganic ions: name, Hill formula, charge, and atoms (element, charge)
/// with bonds for Name to Structure. Atom 0 is the central atom.
type Ion = (&'static str, &'static str, i32, &'static [(&'static str, i32)], &'static [(usize, usize, u8)]);
const IONS: [Ion; 18] = [
    ("fluoride", "F", -1, &[("F", -1)], &[]),
    ("chloride", "Cl", -1, &[("Cl", -1)], &[]),
    ("bromide", "Br", -1, &[("Br", -1)], &[]),
    ("iodide", "I", -1, &[("I", -1)], &[]),
    ("hydroxide", "HO", -1, &[("O", -1)], &[]),
    ("cyanide", "CN", -1, &[("C", -1), ("N", 0)], &[(0, 1, 3)]),
    ("nitrate", "NO3", -1, &[("N", 1), ("O", 0), ("O", -1), ("O", -1)], &[(0, 1, 2), (0, 2, 1), (0, 3, 1)]),
    ("sulfate", "O4S", -2, &[("S", 0), ("O", 0), ("O", 0), ("O", -1), ("O", -1)], &[(0, 1, 2), (0, 2, 2), (0, 3, 1), (0, 4, 1)]),
    ("hydrogen sulfate", "HO4S", -1, &[("S", 0), ("O", 0), ("O", 0), ("O", 0), ("O", -1)], &[(0, 1, 2), (0, 2, 2), (0, 3, 1), (0, 4, 1)]),
    ("perchlorate", "ClO4", -1, &[("Cl", 0), ("O", 0), ("O", 0), ("O", 0), ("O", -1)], &[(0, 1, 2), (0, 2, 2), (0, 3, 2), (0, 4, 1)]),
    ("tetrafluoroborate", "BF4", -1, &[("B", -1), ("F", 0), ("F", 0), ("F", 0), ("F", 0)], &[(0, 1, 1), (0, 2, 1), (0, 3, 1), (0, 4, 1)]),
    (
        "hexafluorophosphate",
        "F6P",
        -1,
        &[("P", -1), ("F", 0), ("F", 0), ("F", 0), ("F", 0), ("F", 0), ("F", 0)],
        &[(0, 1, 1), (0, 2, 1), (0, 3, 1), (0, 4, 1), (0, 5, 1), (0, 6, 1)],
    ),
    ("carbonate", "CO3", -2, &[("C", 0), ("O", 0), ("O", -1), ("O", -1)], &[(0, 1, 2), (0, 2, 1), (0, 3, 1)]),
    ("hydrogen carbonate", "CHO3", -1, &[("C", 0), ("O", 0), ("O", 0), ("O", -1)], &[(0, 1, 2), (0, 2, 1), (0, 3, 1)]),
    ("phosphate", "O4P", -3, &[("P", 0), ("O", 0), ("O", -1), ("O", -1), ("O", -1)], &[(0, 1, 2), (0, 2, 1), (0, 3, 1), (0, 4, 1)]),
    ("dihydrogen phosphate", "H2O4P", -1, &[("P", 0), ("O", 0), ("O", 0), ("O", 0), ("O", -1)], &[(0, 1, 2), (0, 2, 1), (0, 3, 1), (0, 4, 1)]),
    ("ammonium", "H4N", 1, &[("N", 1)], &[]),
    ("hydride", "H", -1, &[("H", -1)], &[]),
];
/// Hydrogen halides cited as acid addition salts.
const HX: [(&str, &str); 4] = [("ClH", "hydrochloride"), ("BrH", "hydrobromide"), ("HI", "hydroiodide"), ("FH", "hydrofluoride")];

fn metal(e: &str) -> Option<(&'static str, i32)> {
    METALS.iter().find(|m| m.0 == e).map(|m| (m.1, m.2))
}

/// Hill formula of a structure with implicit and explicit hydrogens.
pub(crate) fn hill(d: &Doc) -> String {
    let v = d.valences();
    let mut counts: std::collections::BTreeMap<String, i32> = Default::default();
    for (i, a) in d.atoms.iter().enumerate() {
        *counts.entry(a.e.clone()).or_default() += 1;
        if a.e != "H" {
            *counts.entry("H".into()).or_default() += d.hydrogens(i, v[i]).max(0);
        }
    }
    counts.retain(|_, n| *n > 0);
    let mut keys: Vec<&String> = counts.keys().collect();
    let carbon = counts.contains_key("C");
    keys.sort_by_key(|k| match (carbon, k.as_str()) {
        (true, "C") => (0, String::new()),
        (true, "H") => (1, String::new()),
        _ => (2, (*k).clone()),
    });
    keys.iter()
        .map(|k| match counts[*k] {
            1 => (*k).clone(),
            n => format!("{k}{n}"),
        })
        .collect()
}

/// Lowercase letters only, for alphanumerical ordering of name parts.
fn alpha(s: &str) -> String {
    s.chars().filter(char::is_ascii_lowercase).collect()
}

/// "disodium", "dichloride", "bis(2-chloroethanoate)".
fn times(name: &str, m: usize) -> Option<String> {
    if m == 1 {
        return Some(name.to_string());
    }
    let m = (m <= 10).then_some(m)?;
    Some(if name.contains(|c: char| c.is_ascii_digit() || matches!(c, ',' | '(' | ' ' | '-')) {
        format!("{}({name})", MULTX[m])
    } else {
        format!("{}{name}", MULT[m])
    })
}

/// A component of a drawing, classified for a salt or mixture name.
#[derive(Clone, Debug, PartialEq)]
enum Part {
    Cation(String),
    Anion(String),
    Water,
    /// Hydrogen halide: "hydrochloride".
    AcidHx(&'static str),
    Neutral(String, usize),
}

fn classify(c: &Doc) -> Result<Part, String> {
    let q: i32 = c.atoms.iter().map(|a| a.q).sum();
    if let [a] = &c.atoms[..] {
        if let Some((name, _)) = metal(&a.e) {
            return if a.q > 0 { Ok(Part::Cation(name.into())) } else { Err("not supported: metal".into()) };
        }
    }
    let f = hill(c);
    if let Some(ion) = IONS.iter().find(|i| i.1 == f && i.2 == q) {
        return Ok(if q > 0 { Part::Cation(ion.0.into()) } else { Part::Anion(ion.0.into()) });
    }
    if q == 0 && f == "H2O" {
        return Ok(Part::Water);
    }
    if q == 0 {
        if let Some(h) = HX.iter().find(|h| h.0 == f) {
            return Ok(Part::AcidHx(h.1));
        }
    }
    let name = single(c)?;
    let heavy = c.atoms.iter().filter(|a| a.e != "H").count();
    Ok(match q {
        0 => Part::Neutral(name, heavy),
        q if q > 0 => Part::Cation(name),
        _ => Part::Anion(name),
    })
}

/// Name of a whole drawing: one molecule, or a salt, hydrate or mixture.
pub fn compute(d: &Doc) -> Result<String, String> {
    let mut seen = vec![false; d.atoms.len()];
    let mut comps: Vec<Vec<usize>> = vec![];
    for i in 0..d.atoms.len() {
        if !seen[i] {
            let c = d.component(i);
            for &k in &c {
                seen[k] = true
            }
            let mut c = c;
            c.sort_unstable();
            comps.push(c)
        }
    }
    if comps.len() == 1 {
        return single(d);
    }
    if comps.len() > 12 {
        return Err("not supported: more than one fragment".into());
    }
    // Identical components are counted once (by name).
    let mut parts: Vec<(Part, usize)> = vec![];
    for c in &comps {
        let p = classify(&d.subset(c))?;
        match parts.iter_mut().find(|x| x.0 == p) {
            Some(x) => x.1 += 1,
            None => parts.push((p, 1)),
        }
    }
    combine(&parts)
}

fn combine(parts: &[(Part, usize)]) -> Result<String, String> {
    let mut cations = vec![];
    let mut anions = vec![];
    let mut neutral: Vec<(&str, usize, usize)> = vec![];
    let (mut water, mut hx) = (0, None);
    for (p, m) in parts {
        match p {
            Part::Cation(n) => cations.push((n.as_str(), *m)),
            Part::Anion(n) => anions.push((n.as_str(), *m)),
            Part::Water => water += m,
            Part::AcidHx(w) => {
                if hx.is_some() {
                    return Err("not supported: mixture of acids".into());
                }
                hx = Some((*w, *m))
            }
            Part::Neutral(n, size) => neutral.push((n.as_str(), *m, *size)),
        }
    }
    let many = || Err("not supported: more than one fragment".to_string());
    let mut name = if !cations.is_empty() || !anions.is_empty() {
        if !neutral.is_empty() || hx.is_some() {
            return Err("not supported: salt mixed with neutral compounds".into());
        }
        let mut words = vec![];
        for side in [&mut cations, &mut anions] {
            side.sort_by_key(|x| (alpha(x.0), x.0.to_string()));
            for &(n, m) in side.iter() {
                words.push(times(n, m).ok_or("not supported: too many ions")?)
            }
        }
        words.join(" ")
    } else {
        neutral.sort_by_key(|x| (std::cmp::Reverse(x.2), x.0.to_string()));
        match neutral.as_slice() {
            [] => {
                // Water or a hydrogen halide alone.
                return many();
            }
            [(n, 1, _)] => n.to_string(),
            [(_, _, _)] => return many(),
            _ => {
                if hx.is_some() {
                    return many();
                }
                let names: Vec<&str> = neutral.iter().map(|x| x.0).collect();
                let ratio: Vec<String> = neutral.iter().map(|x| x.1.to_string()).collect();
                format!("{} compound with {} ({})", names[0], names[1..].join(" and "), ratio.join(":"))
            }
        }
    };
    if let Some((w, m)) = hx {
        if m > 10 {
            return many();
        }
        name += &format!(" {}{w}", MULT[m]);
    }
    if water > 0 {
        if water > 10 {
            return many();
        }
        name += &format!(" {}hydrate", MULT[water]);
    }
    Ok(name)
}

/// Name of one connected component.
fn single(d: &Doc) -> Result<String, String> {
    if d.atoms.iter().any(|a| metal(&a.e).is_some()) {
        return metal_compound(d);
    }
    let radicals: Vec<usize> = (0..d.atoms.len()).filter(|&i| !d.atoms[i].radical.absent()).collect();
    if !radicals.is_empty() {
        return radical(d, &radicals);
    }
    if let Some(r) = anhydride(d) {
        return r;
    }
    if let Some(r) = oxime(d) {
        return Ok(r);
    }
    if crate::prefs::lookup(|p| p.zwitterion_neutral) {
        if let Some(n) = neutralized(d) {
            return iupac::compute(&n);
        }
    }
    iupac::compute(d)
}

/// The group rooted at `root` once the atoms `drop` are removed, named as a
/// substituent ("phenyl", "4-methoxyphenyl").
fn group_of(d: &Doc, root: usize, drop: &[usize]) -> Option<(String, bool)> {
    let keep: Vec<usize> = (0..d.atoms.len()).filter(|i| !drop.contains(i)).collect();
    let mut s = d.subset(&keep);
    let r = keep.iter().position(|&k| k == root)?;
    s.atoms[r].radical = Default::default();
    s.atoms[r].fixed_h = None;
    let p = s.atoms[r].p + eframe::egui::vec2(L, 0.);
    let dummy = s.add(p, "C");
    s.link(r, dummy, 1);
    iupac::group_name(&s, r, dummy)
}
fn plain(name: &(String, bool)) -> String {
    name.0.clone()
}
fn glued(name: &(String, bool)) -> String {
    if name.1 || name.0.contains(|c: char| c.is_ascii_digit() || matches!(c, ',' | '(' | ' ')) {
        format!("({})", name.0)
    } else {
        name.0.clone()
    }
}

/// Grignard and organolithium reagents; metals bonded only to O, S or
/// halogens are treated as salts (sodium ethanoate drawn with an O–Na bond).
fn metal_compound(d: &Doc) -> Result<String, String> {
    let nbrs = |i: usize| -> Vec<(usize, u8)> {
        d.bonds
            .iter()
            .filter(|b| b.0 == i || b.1 == i)
            .map(|b| (b.0 + b.1 - i, b.2))
            .collect()
    };
    let metals: Vec<usize> = (0..d.atoms.len()).filter(|&i| metal(&d.atoms[i].e).is_some()).collect();
    let coord = || Err("not supported: coordination compound".to_string());
    // Reagents: one metal with one carbon.
    if let [x] = metals[..] {
        let nb = nbrs(x);
        let carbon: Vec<usize> = nb.iter().filter(|e| d.atoms[e.0].e == "C").map(|e| e.0).collect();
        if let [c] = carbon[..] {
            if d.atoms[x].q != 0 || nb.iter().any(|e| e.1 != 1) {
                return coord();
            }
            let halo: Vec<usize> = nb.iter().map(|e| e.0).filter(|&y| y != c).collect();
            let name = match (d.atoms[x].e.as_str(), halo.as_slice()) {
                ("Li", []) => group_of(d, c, &[x]).map(|g| format!("{}lithium", glued(&g))),
                ("Mg", [h]) if matches!(d.atoms[*h].e.as_str(), "Cl" | "Br" | "I") && nbrs(*h).len() == 1 => {
                    let word = match d.atoms[*h].e.as_str() {
                        "Cl" => "chloride",
                        "Br" => "bromide",
                        _ => "iodide",
                    };
                    group_of(d, c, &[x, *h]).map(|g| format!("{}magnesium {word}", glued(&g)))
                }
                _ => return coord(),
            };
            return name.ok_or_else(|| "not supported: organometallic group".into());
        }
    }
    // Ionic bonds: break them and name the salt.
    let mut s = d.clone();
    for &x in &metals {
        let nb = nbrs(x);
        if nb.is_empty() {
            continue;
        }
        if nb.iter().any(|e| e.1 != 1 || !matches!(d.atoms[e.0].e.as_str(), "O" | "S" | "F" | "Cl" | "Br" | "I")) {
            return coord();
        }
        for (y, _) in nb {
            s.atoms[y].q -= 1;
            s.atoms[y].fixed_h = None;
            s.atoms[x].q += 1;
        }
    }
    if metals.iter().all(|&x| nbrs(x).is_empty()) {
        return Err("not supported: salt or inorganic compound".into());
    }
    s.bonds.retain(|b| !metals.contains(&b.0) && !metals.contains(&b.1));
    s.bond_meta.clear();
    compute(&s)
}

/// Radicals named as the substituent group: "methyl", "ethoxyl".
fn radical(d: &Doc, at: &[usize]) -> Result<String, String> {
    let bad = || Err("not supported: radical".to_string());
    let [r] = at[..] else { return bad() };
    if d.atoms[r].radical != crate::atoms::Radical::Doublet || d.atoms.iter().any(|a| a.q != 0) {
        return bad();
    }
    let g = group_of(d, r, &[]).ok_or("not supported: radical")?;
    match d.atoms[r].e.as_str() {
        "C" => Ok(plain(&g)),
        "O" if g.0.ends_with("oxy") => Ok(g.0 + "l"),
        _ => bad(),
    }
}

/// Acyclic carboxylic anhydrides: "ethanoic anhydride", "benzoic ethanoic anhydride".
fn anhydride(d: &Doc) -> Option<Result<String, String>> {
    let nb = |i: usize| -> Vec<(usize, u8)> {
        d.bonds
            .iter()
            .filter(|b| b.0 == i || b.1 == i)
            .map(|b| (b.0 + b.1 - i, crate::model::int_order(b.2)))
            .collect()
    };
    let acyl = |c: usize| {
        d.atoms[c].e == "C" && nb(c).iter().any(|&(o, k)| k == 2 && d.atoms[o].e == "O" && nb(o).len() == 1)
    };
    let bridges: Vec<(usize, usize, usize)> = (0..d.atoms.len())
        .filter(|&o| d.atoms[o].e == "O" && d.atoms[o].q == 0)
        .filter_map(|o| match nb(o)[..] {
            [(a, 1), (b, 1)] if acyl(a) && acyl(b) => Some((o, a, b)),
            _ => None,
        })
        .collect();
    let [(o, a, b)] = bridges[..] else {
        return (!bridges.is_empty()).then(|| Err("not supported: polyanhydride".into()));
    };
    // Split into the two acids.
    let mut s = d.clone();
    s.bond_meta.clear();
    s.bonds.retain(|x| !(x.0 == o && x.1 == b || x.0 == b && x.1 == o));
    let p = s.atoms[b].p + eframe::egui::vec2(0., L);
    let oh = s.add(p, "O");
    s.link(b, oh, 1);
    let left = s.component(a);
    if left.contains(&b) {
        return None; // cyclic anhydride: a ring ketone name
    }
    let right = s.component(b);
    let acid = |ids: &Vec<usize>| -> Option<String> {
        let n = iupac::compute(&s.subset(ids)).ok()?;
        n.strip_suffix(" acid").filter(|w| w.ends_with("ic") && !w.contains("dioic") && !w.contains("dicarboxylic")).map(String::from)
    };
    let (Some(x), Some(y)) = (acid(&left), acid(&right)) else {
        return Some(Err("not supported: anhydride".into()));
    };
    Some(Ok(if x == y {
        format!("{x} anhydride")
    } else {
        let mut v = [x, y];
        v.sort_by_key(|w| alpha(w));
        format!("{} {} anhydride", v[0], v[1])
    }))
}

/// Oximes and hydrazones of ketones and aldehydes as functional-class
/// names: "propan-2-one oxime", "(E)-benzaldehyde oxime",
/// "propan-2-one phenylhydrazone".
fn oxime(d: &Doc) -> Option<String> {
    let heavy = |i: usize| -> Vec<(usize, u8)> {
        d.bonds
            .iter()
            .filter(|b| (b.0 == i || b.1 == i) && d.atoms[b.0 + b.1 - i].e != "H")
            .map(|b| (b.0 + b.1 - i, crate::model::int_order(b.2)))
            .collect()
    };
    let mut groups: Vec<(usize, usize, usize, String, Vec<usize>)> = vec![];
    for (k, b) in d.bonds.iter().enumerate() {
        if crate::model::int_order(b.2) != 2 {
            continue;
        }
        let (c, n) = match (d.atoms[b.0].e.as_str(), d.atoms[b.1].e.as_str()) {
            ("C", "N") => (b.0, b.1),
            ("N", "C") => (b.1, b.0),
            _ => continue,
        };
        let rest: Vec<(usize, u8)> = heavy(n).into_iter().filter(|e| e.0 != c).collect();
        let [(y, 1)] = rest[..] else { continue };
        if d.atoms[n].q != 0 || d.atoms[y].q != 0 {
            return None;
        }
        let ynb: Vec<(usize, u8)> = heavy(y).into_iter().filter(|e| e.0 != n).collect();
        let (word, drop) = match d.atoms[y].e.as_str() {
            "O" if ynb.is_empty() => ("oxime".to_string(), vec![y]),
            "N" if ynb.iter().all(|e| e.1 == 1) && ynb.len() <= 1 => {
                // Everything on the far side of the N–N bond goes.
                let mut side = vec![y];
                let mut i = 0;
                while i < side.len() {
                    for b in &d.bonds {
                        if b.0 == side[i] || b.1 == side[i] {
                            let z = b.0 + b.1 - side[i];
                            if z != n && !side.contains(&z) {
                                side.push(z)
                            }
                        }
                    }
                    i += 1;
                }
                if side.contains(&c) {
                    return None;
                }
                let word = match ynb[..] {
                    [] => "hydrazone".to_string(),
                    [(r, _)] => format!("{}hydrazone", glued(&iupac::group_name(d, r, y)?)),
                    _ => return None,
                };
                (word, side)
            }
            _ => return None,
        };
        // Explicit hydrogens on the dropped atoms go too.
        let mut drop = drop;
        for b in &d.bonds {
            for (p, q) in [(b.0, b.1), (b.1, b.0)] {
                if drop.contains(&p) && d.atoms[q].e == "H" && !drop.contains(&q) {
                    drop.push(q)
                }
            }
        }
        groups.push((k, c, n, word, drop));
    }
    let first = groups.first()?;
    if groups.iter().any(|g| g.3 != first.3) || groups.len() > 4 {
        return None;
    }
    let word = first.3.clone();
    let mut s = d.clone();
    for g in &groups {
        s.atoms[g.2].e = "O".into();
        s.atoms[g.2].fixed_h = None;
    }
    let drop: Vec<usize> = groups.iter().flat_map(|g| g.4.clone()).collect();
    let keep: Vec<usize> = (0..d.atoms.len()).filter(|i| !drop.contains(i)).collect();
    let s = s.subset(&keep);
    let carbons: Vec<usize> = groups.iter().map(|g| keep.iter().position(|&k| k == g.1)).collect::<Option<_>>()?;
    let mut sites = iupac::carbonyl_sites(&s)?;
    sites.sort_unstable();
    let mut want = carbons.clone();
    want.sort_unstable();
    if sites != want {
        return None;
    }
    let name = iupac::compute(&s).ok()?;
    // C=N geometry is the only stereo element the carbonyl name cannot show.
    let st = d.stereo();
    let ez: Vec<char> = st.bonds.iter().filter(|b| groups.iter().any(|g| g.0 == b.0)).map(|b| b.1).collect();
    let prefix = match ez[..] {
        [] => String::new(),
        [c] if st.bonds.len() == 1 && st.centres.iter().all(|x| x.1.is_none()) => format!("({c})-"),
        _ => return None,
    };
    Some(format!("{prefix}{name} {}{word}", MULT[groups.len()]))
}

/// Zwitterion as its neutral form: ammonium N–H⁺ and O⁻ pairs neutralized.
fn neutralized(d: &Doc) -> Option<Doc> {
    let v = d.valences();
    let plus: Vec<usize> = (0..d.atoms.len()).filter(|&i| d.atoms[i].e == "N" && d.atoms[i].q == 1 && d.hydrogens(i, v[i]) >= 1).collect();
    let minus: Vec<usize> = (0..d.atoms.len()).filter(|&i| d.atoms[i].e == "O" && d.atoms[i].q == -1).collect();
    if plus.is_empty() || plus.len() != minus.len() || d.atoms.iter().filter(|a| a.q != 0).count() != plus.len() * 2 {
        return None;
    }
    let mut n = d.clone();
    for &i in plus.iter().chain(&minus) {
        n.atoms[i].q = 0;
        n.atoms[i].fixed_h = None;
    }
    // Explicit hydrogens on the nitrogen stay only if the count allows.
    Some(n)
}

// ---------------------------------------------------------------- name to structure

/// Names outside the single-molecule grammar (see the module comment).
pub fn build(s: &str) -> Option<Mg> {
    let words: Vec<&str> = s.split(' ').collect();
    if words.len() > 30 {
        return None;
    }
    mixture(&words).or_else(|| compound(&words))
}

/// One compound: anion, cation, reagent, anhydride, oxime, radical, or a
/// salt made of ions.
fn compound(words: &[&str]) -> Option<Mg> {
    let joined = words.join(" ");
    if let Some(mg) = iupac::build_with(&joined, false) {
        return Some(mg);
    }
    match words {
        [w] => {
            // A lone metal name is the element, not its cation.
            if let Some(mg) = ion(w).filter(|_| !METALS.iter().any(|m| m.1 == *w)) {
                return Some(mg);
            }
            if let Some(r) = w.strip_suffix("lithium").filter(|r| !r.is_empty()) {
                let (mut mg, root) = iupac::parser().group_tree(r)?;
                let li = mg.add("Li");
                mg.bond(root, li, 1);
                return Some(mg);
            }
            if let Some(mg) = iupac::build_with(w, true).filter(|m| m.q.iter().any(|&q| q < 0)) {
                return Some(mg);
            }
            // Radicals: "methyl", "ethoxyl".
            let (body, oxyl) = match w.strip_suffix("oxyl") {
                Some(b) => (format!("{b}oxy"), true),
                None => (w.to_string(), false),
            };
            let (mut mg, root) = iupac::parser().group_tree(&body)?;
            if mg.el[root] != if oxyl { "O" } else { "C" } {
                return None;
            }
            mg.rad[root] = true;
            mg.smiles()?;
            return Some(mg);
        }
        [w, h] if w.ends_with("magnesium") => {
            let (1, x) = iupac::halide_word(h)? else { return None };
            let (mut mg, root) = iupac::parser().group_tree(w.strip_suffix("magnesium")?)?;
            let m = mg.add("Mg");
            mg.bond(root, m, 1);
            let hx = mg.add(x);
            mg.bond(m, hx, 1);
            return Some(mg);
        }
        _ => {}
    }
    let last = *words.last()?;
    if last == "anhydride" && (2..=3).contains(&words.len()) {
        return anhydride_from(&words[..words.len() - 1]);
    }
    for (word, kind) in [("oxime", 0), ("hydrazone", 1)] {
        for m in (1..=4).rev() {
            let Some(head) = last.strip_prefix(MULT[m]).and_then(|r| r.strip_suffix(word)) else { continue };
            if words.len() < 2 {
                continue;
            }
            if let Some(mg) = carbonyl_derivative(&words[..words.len() - 1], m, kind, head) {
                return Some(mg);
            }
        }
    }
    salt(words)
}

/// Inorganic ions and metal cations by name.
fn ion(w: &str) -> Option<Mg> {
    if let Some(m) = METALS.iter().find(|m| m.1 == w || w == "caesium" && m.0 == "Cs" || w == "aluminium" && m.0 == "Al") {
        let mut mg = Mg::default();
        let a = mg.add(iupac::sym(m.0)?);
        mg.q[a] = m.2;
        return Some(mg);
    }
    let ion = IONS.iter().find(|i| i.0 == w)?;
    let mut mg = Mg::default();
    for &(e, q) in ion.3 {
        let a = mg.add(iupac::sym(e)?);
        mg.q[a] = q;
    }
    for &(a, b, o) in ion.4 {
        mg.bond(a, b, o)
    }
    Some(mg)
}

/// An ion with an optional multiplier: "disodium", "bis(ethanoate)".
fn counted(words: &[&str]) -> Vec<(usize, Mg, usize)> {
    // Returns (count, graph, words used) for the ion at the start of `words`.
    let mut out = vec![];
    for used in [2, 1] {
        if words.len() < used {
            continue;
        }
        let w = words[..used].join(" ");
        let mut tries = vec![(1, w.clone())];
        for m in 2..=6 {
            if let Some(r) = w.strip_prefix(MULTX[m]).and_then(|r| r.strip_prefix('(')).and_then(|r| r.strip_suffix(')')) {
                tries.push((m, r.to_string()))
            }
            if let Some(r) = w.strip_prefix(MULT[m]) {
                tries.push((m, r.to_string()))
            }
        }
        for (m, t) in tries {
            let mg = ion(&t)
                .or_else(|| (used == 1).then(|| iupac::build_with(&t, false)).flatten().filter(|g| g.q.iter().sum::<i32>() > 0))
                .or_else(|| (used == 1).then(|| iupac::build_with(&t, true)).flatten().filter(|g| g.q.iter().sum::<i32>() < 0));
            if let Some(mg) = mg {
                out.push((m, mg, used));
            }
        }
    }
    out
}

/// "sodium ethanoate", "disodium sulfate", "N,N-diethylethanaminium chloride".
fn salt(words: &[&str]) -> Option<Mg> {
    fn go(words: &[&str], acc: &mut Mg, budget: &mut u32) -> bool {
        if words.is_empty() {
            return acc.q.iter().sum::<i32>() == 0 && !acc.el.is_empty();
        }
        if *budget == 0 {
            return false;
        }
        *budget -= 1;
        for (m, g, used) in counted(words) {
            let mut next = acc.clone();
            for _ in 0..m {
                next.merge(&g);
            }
            if go(&words[used..], &mut next, budget) {
                *acc = next;
                return true;
            }
        }
        false
    }
    if words.len() < 2 {
        return None;
    }
    let mut acc = Mg::default();
    let mut budget = 200;
    // Cations come first, so at least one charged part of each sign.
    let ok = go(words, &mut acc, &mut budget);
    (ok && acc.q.iter().any(|&q| q > 0) && acc.q.iter().any(|&q| q < 0)).then_some(acc)
}

/// Hydrates, acid addition salts and "compound with" mixtures.
fn mixture(words: &[&str]) -> Option<Mg> {
    let (&last, head) = words.split_last()?;
    if head.is_empty() {
        return None;
    }
    // "… hydrate", "… dihydrate", "… monohydrate".
    let hydrate = (1..=10).rev().find_map(|m| (last.strip_prefix(MULT[m])? == "hydrate").then_some(m)).or((last == "monohydrate").then_some(1));
    if let Some(m) = hydrate {
        let mut mg = full(head)?;
        for _ in 0..m {
            mg.add("O");
        }
        return Some(mg);
    }
    let hx = HX.iter().find_map(|h| (1..=4).rev().find_map(|m| (last.strip_prefix(MULT[m])? == h.1).then_some((m, h.0))));
    if let Some((m, f)) = hx {
        let mut mg = full(head)?;
        if mg.q.iter().any(|&q| q != 0) {
            return None;
        }
        let e = f.trim_end_matches('H').trim_start_matches('H');
        for _ in 0..m {
            mg.add(iupac::sym(e)?);
        }
        return Some(mg);
    }
    // "A compound with B and C (1:1:1)".
    let text = words.join(" ");
    let (body, ratio) = text.rsplit_once(" (")?;
    let ratio: Vec<usize> = ratio.strip_suffix(')')?.split(':').map(|x| x.parse().ok()).collect::<Option<_>>()?;
    let (a, rest) = body.split_once(" compound with ")?;
    let mut names = vec![a];
    names.extend(rest.split(" and "));
    if names.len() != ratio.len() || ratio.iter().any(|&r| r == 0 || r > 10) {
        return None;
    }
    let mut mg = Mg::default();
    for (n, &r) in names.iter().zip(&ratio) {
        let w: Vec<&str> = n.split(' ').collect();
        let g = full(&w)?;
        for _ in 0..r {
            mg.merge(&g);
        }
    }
    Some(mg)
}

fn full(words: &[&str]) -> Option<Mg> {
    mixture(words).or_else(|| compound(words))
}

/// Acid with the hydroxy oxygen and carbonyl carbon of its acid group.
fn acid(word: &str) -> Option<(Mg, usize, usize)> {
    let mg = iupac::build_with(&format!("{word} acid"), false)?;
    for c in 0..mg.el.len() {
        if mg.el[c] != "C" {
            continue;
        }
        let nb = mg.neighbours(c);
        let oxo = nb.iter().any(|&(o, k)| k == 2 && mg.el[o] == "O" && mg.neighbours(o).len() == 1);
        let oh: Vec<usize> = nb.iter().filter(|&&(o, k)| k == 1 && mg.el[o] == "O" && mg.neighbours(o).len() == 1).map(|e| e.0).collect();
        if oxo && oh.len() == 1 {
            return Some((mg, oh[0], c));
        }
    }
    None
}

fn anhydride_from(words: &[&str]) -> Option<Mg> {
    let (a, b) = match words {
        [x] => (*x, *x),
        [x, y] => (*x, *y),
        _ => return None,
    };
    let (mut mg, oa, _) = acid(a)?;
    let (other, ob, cb) = acid(b)?;
    let other = other.without(ob);
    let cb = if cb > ob { cb - 1 } else { cb };
    let k = mg.merge(&other);
    mg.bond(oa, cb + k, 1);
    Some(mg)
}

/// "propan-2-one oxime", "benzaldehyde phenylhydrazone".
fn carbonyl_derivative(words: &[&str], m: usize, kind: u8, sub: &str) -> Option<Mg> {
    if kind == 0 && !sub.is_empty() {
        return None;
    }
    let mut mg = iupac::build_with(&words.join(" "), false)?;
    let carbonyls: Vec<usize> = (0..mg.el.len())
        .filter(|&o| {
            mg.el[o] == "O"
                && matches!(mg.neighbours(o)[..], [(c, 2)] if mg.el[c] == "C" && mg.neighbours(c).iter().all(|&(x, _)| x == o || mg.el[x] == "C"))
        })
        .collect();
    if carbonyls.len() != m {
        return None;
    }
    for o in carbonyls {
        mg.el[o] = "N";
        if kind == 0 {
            mg.hang(o, "O", 1);
        } else {
            let n = mg.hang(o, "N", 1);
            if !sub.is_empty() {
                let (g, root) = iupac::parser().group_tree(sub)?;
                let k = mg.merge(&g);
                mg.bond(n, root + k, 1);
            }
        }
    }
    Some(mg)
}
