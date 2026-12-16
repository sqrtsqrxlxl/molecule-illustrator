//! R5-3: InChI conformance against the reference corpus `inchi_corpus.tsv`
//! (generated with the IUPAC InChI library, see `tools/inchi_corpus.py`).
use crate::inchi;
use crate::model::*;

/// One corpus row.
pub(crate) struct Row {
    pub name: &'static str,
    pub smiles: &'static str,
    pub stereo: &'static str,
    pub inchi: &'static str,
    pub key: &'static str,
}

pub(crate) fn corpus() -> Vec<Row> {
    include_str!("inchi_corpus.tsv")
        .lines()
        .filter(|l| !l.starts_with('#') && !l.trim().is_empty())
        .map(|l| {
            let f: Vec<&str> = l.split('\t').collect();
            assert_eq!(f.len(), 5, "bad corpus line {l}");
            Row {
                name: f[0],
                smiles: f[1],
                stereo: f[2],
                inchi: f[3],
                key: f[4],
            }
        })
        .collect()
}

/// The drawing of a corpus row: the SMILES with wedges and double-bond
/// geometry that realise the stereo column.
pub(crate) fn drawing(r: &Row) -> Result<Doc, String> {
    let mut d = Doc::from_smiles(r.smiles).map_err(|e| format!("SMILES: {e}"))?;
    // The SMILES reader takes [S+] and [P+] with a full set of bonds for
    // radicals; the corpus has no charged radicals.
    for a in d.atoms.iter_mut().filter(|a| a.q != 0) {
        a.radical = Radical::None
    }
    if r.stereo == "-" {
        return Ok(d);
    }
    let items: Vec<&str> = r.stereo.split_whitespace().collect();
    let centres: Vec<(usize, bool)> = items
        .iter()
        .filter_map(|s| s.strip_prefix('t'))
        .map(|s| (s[..s.len() - 1].parse().unwrap(), s.ends_with('+')))
        .collect();
    // Double bonds first: reflecting a side moves atoms.
    for it in items.iter().filter_map(|s| s.strip_prefix('b')) {
        let cis = it.ends_with('c');
        let (a, b) = it[..it.len() - 1].split_once('-').unwrap();
        let (a, b): (usize, usize) = (a.parse().unwrap(), b.parse().unwrap());
        let top = |e: usize, o: usize| {
            d.bonds
                .iter()
                .filter(|x| x.0 == e || x.1 == e)
                .map(|x| x.0 + x.1 - e)
                .filter(|&j| j != o)
                .max()
                .unwrap()
        };
        let (ta, tb) = (top(a, b), top(b, a));
        let axis = d.atoms[b].p - d.atoms[a].p;
        let side = |e: usize, t: usize| {
            let v = d.atoms[t].p - d.atoms[e].p;
            axis.x * v.y - axis.y * v.x
        };
        let is_cis = side(a, ta) * side(b, tb) > 0.;
        if is_cis != cis && !inchi::reflect_side(&mut d, a, b) && !inchi::reflect_side(&mut d, b, a) {
            return Err(format!("cannot draw double bond {a}-{b}"));
        }
    }
    let mut used = vec![false; d.bonds.len()];
    for &(c, plus) in &centres {
        let mut nbs: Vec<usize> = d
            .bonds
            .iter()
            .filter(|x| x.0 == c || x.1 == c)
            .map(|x| x.0 + x.1 - c)
            .collect();
        nbs.sort_unstable();
        let mut order: Vec<Option<usize>> = nbs.iter().map(|&j| Some(j)).collect();
        if order.len() == 3 {
            order.push(None)
        }
        let is_centre = |j: usize| centres.iter().any(|x| x.0 == j);
        let ring = |k: usize| {
            let Bond(x, y, _) = d.bonds[k];
            let mut seen = vec![false; d.atoms.len()];
            let mut stack = vec![x];
            seen[x] = true;
            while let Some(a) = stack.pop() {
                for (m, b) in d.bonds.iter().enumerate() {
                    if m != k && (b.0 == a || b.1 == a) && !seen[b.0 + b.1 - a] {
                        seen[b.0 + b.1 - a] = true;
                        stack.push(b.0 + b.1 - a)
                    }
                }
            }
            seen[y]
        };
        let cands: Vec<usize> = (0..d.bonds.len())
            .filter(|&k| !used[k] && (d.bonds[k].0 == c || d.bonds[k].1 == c) && d.bonds[k].2 == 1)
            .collect();
        let pick = cands
            .iter()
            .copied()
            .min_by_key(|&k| {
                let j = d.bonds[k].0 + d.bonds[k].1 - c;
                (is_centre(j), d.atoms[j].e == "H", ring(k), j)
            })
            .ok_or(format!("no bond to wedge at {c}"))?;
        used[pick] = true;
        let j = d.bonds[pick].0 + d.bonds[pick].1 - c;
        d.bonds[pick] = Bond(c, j, 4);
        // `handedness` is Some(true) for a negative signed volume.
        if inchi::handedness(&d, c, &order) != Some(!plus) {
            d.bonds[pick].2 = 5
        }
        if inchi::handedness(&d, c, &order) != Some(!plus) {
            return Err(format!("cannot wedge centre {c}"));
        }
    }
    Ok(d)
}

/// The layers of an InChI: (tag, text), the formula with tag 'f'.
pub(crate) fn layers(s: &str) -> Vec<(char, String)> {
    let body = s.strip_prefix("InChI=1S/").unwrap_or(s);
    let mut out = vec![];
    let mut iso = false;
    for (k, l) in body.split('/').enumerate() {
        if k == 0 {
            out.push(('f', l.to_string()));
            continue;
        }
        let tag = l.chars().next().unwrap_or(' ');
        if tag == 'i' {
            iso = true
        }
        // Isotopic sublayers are reported with upper-case tags.
        let t = if iso && tag != 'i' { tag.to_ascii_uppercase() } else { tag };
        out.push((t, l[tag.len_utf8()..].to_string()));
    }
    out
}

/// The first differing layer, as "tag: got | want".
pub(crate) fn layer_diff(got: &str, want: &str) -> String {
    let (g, w) = (layers(got), layers(want));
    let tags = "fchqpbtmsiHBTMS";
    for t in tags.chars() {
        let a = g.iter().find(|x| x.0 == t).map(|x| x.1.as_str());
        let b = w.iter().find(|x| x.0 == t).map(|x| x.1.as_str());
        if a != b {
            return format!("/{t}: got {a:?} want {b:?}");
        }
    }
    "layer order".into()
}

#[test]
fn corpus_is_large_and_varied() {
    let rows = corpus();
    assert!(rows.len() >= 300, "{} rows", rows.len());
    let count = |f: &dyn Fn(&Row) -> bool| rows.iter().filter(|r| f(r)).count();
    assert!(count(&|r| r.inchi.contains("/t")) >= 60, "stereocentres");
    assert!(count(&|r| r.inchi.contains("/b")) >= 20, "double-bond stereo");
    assert!(count(&|r| r.inchi.contains("/i")) >= 20, "isotopes");
    assert!(count(&|r| r.inchi.contains("(H")) >= 40, "mobile H");
    assert!(count(&|r| r.inchi.contains("/q") || r.inchi.contains("/p")) >= 40, "charges");
    assert!(count(&|r| r.inchi.split('/').nth(1).is_some_and(|f| f.contains('.'))) >= 40, "mixtures");
}

#[test]
fn corpus_matches_reference_layer_for_layer() {
    let mut bad = vec![];
    let rows = corpus();
    for r in &rows {
        let got = drawing(r).and_then(|d| inchi::inchi(&d));
        match got {
            Ok(g) if g == r.inchi => {
                let k = inchi::inchikey(&g).unwrap();
                if k != r.key {
                    bad.push(format!("{}: key {k} want {}", r.name, r.key))
                }
            }
            Ok(g) => bad.push(format!("{} [{}] {}\n  got  {g}\n  want {}", r.name, r.smiles, layer_diff(&g, r.inchi), r.inchi)),
            Err(e) => bad.push(format!("{} [{}]: {e}\n  want {}", r.name, r.smiles, r.inchi)),
        }
    }
    assert!(bad.is_empty(), "{} of {} mismatches:\n{}", bad.len(), rows.len(), bad.join("\n"));
}

#[test]
fn published_keys() {
    let key = |smi: &str| inchi::inchikey(&inchi::inchi(&Doc::from_smiles(smi).unwrap()).unwrap()).unwrap();
    assert_eq!(key("CC(=O)Oc1ccccc1C(=O)O"), "BSYNRYMUTXBXSQ-UHFFFAOYSA-N");
    assert_eq!(key("CCO"), "LFQSCWFLJHTTHZ-UHFFFAOYSA-N");
    let ala = corpus().into_iter().find(|r| r.name == "L-alanine").unwrap();
    let d = drawing(&ala).unwrap();
    assert_eq!(inchi::inchikey(&inchi::inchi(&d).unwrap()).unwrap(), "QNAYBMKLOCPYGJ-REOHCLBHSA-N");
    assert_eq!(
        inchi::inchi(&Doc::from_smiles("CC(=O)[O-].[Na+]").unwrap()).unwrap(),
        "InChI=1S/C2H4O2.Na/c1-2(3)4;/h1H3,(H,3,4);/q;+1/p-1"
    );
}

#[test]
fn missing_layers() {
    let get = |smi: &str| {
        let mut d = Doc::from_smiles(smi).unwrap();
        for a in d.atoms.iter_mut().filter(|a| a.q != 0) {
            a.radical = Radical::None
        }
        inchi::inchi(&d).unwrap()
    };
    // Isotopes, isotopic hydrogen and exchangeable isotopic hydrogen.
    assert_eq!(get("[2H]C([2H])([2H])O"), "InChI=1S/CH4O/c1-2/h2H,1H3/i1D3");
    assert_eq!(get("[13CH3]C"), "InChI=1S/C2H6/c1-2/h1-2H3/i1+1");
    assert_eq!(get("[2H]O[2H]"), "InChI=1S/H2O/h1H2/i/hD2");
    // Radicals: hydrogen counts only.
    assert_eq!(get("[CH3]"), "InChI=1S/CH3/h1H3");
    // Metal disconnection and salt component order.
    assert_eq!(get("C[Mg]Br"), "InChI=1S/CH3.BrH.Mg/h1H3;1H;/q;;+1/p-1");
    assert_eq!(get("CC(=O)O[Na]"), "InChI=1S/C2H4O2.Na/c1-2(3)4;/h1H3,(H,3,4);/q;+1/p-1");
    assert_eq!(get("[Cl-].[Na+]"), "InChI=1S/ClH.Na/h1H;/q;+1/p-1");
}

#[test]
fn unvalidated_features_are_reported() {
    let ethanol = Doc::from_smiles("CCO").unwrap();
    assert_eq!(inchi::unvalidated(&ethanol, false), None);
    // A racemic stereo group: the InChI is copied, the status warns.
    let ala = corpus().into_iter().find(|r| r.name == "L-alanine").unwrap();
    let mut d = drawing(&ala).unwrap();
    for a in d.atoms.iter_mut().filter(|a| a.e == "C") {
        a.stereo_group = Some(crate::enhanced::StereoGroup::And(1))
    }
    assert!(inchi::inchi(&d).is_ok());
    let note = inchi::unvalidated(&d, false).unwrap();
    assert!(note.starts_with("InChI: ") && note.ends_with(" not validated"), "{note}");
    let key_note = inchi::unvalidated(&d, true).unwrap();
    assert!(key_note.contains("registry"), "{key_note}");
    // A dative bond to a metal.
    let mut d = Doc::from_smiles("N[Pt](N)(Cl)Cl").unwrap();
    for b in d.bonds.iter_mut().filter(|b| d.atoms[b.0].e == "N" || d.atoms[b.1].e == "N") {
        b.2 = 14
    }
    assert!(inchi::unvalidated(&d, false).unwrap().contains("dative"));
}
