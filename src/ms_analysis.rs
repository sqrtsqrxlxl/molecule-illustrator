//! Mass Spec Analysis on a spectrum (R7-6): the peaks of a mass spectrum
//! are matched with fragment ions of a structure in the drawing.
//!
//! Fragments come from breaking bonds homolytically: each piece keeps the
//! hydrogens its atoms had in the whole molecule (as the Mass Fragmentation
//! tool shows them). Three ways of breaking are offered:
//!
//! - Simultaneous: one cleavage event, that is one bond outside rings, or
//!   two bonds of a ring system at once (a ring only falls apart when it is
//!   cut twice).
//! - Sequential: cleavage events repeated on the pieces, up to three steps
//!   (fragments of fragments).
//! - Combinatorial: every combination of up to three bonds broken at once,
//!   in rings or not (fewer when the structure is large).
//!
//! A piece is ionised by losing an electron (a piece that already carries a
//! positive charge is taken as it is), and up to two hydrogens may move to
//! or from it. Each peak gets the match that needs the fewest moved
//! hydrogens, then the fewest broken bonds, then the closest mass. Matched
//! peaks are labelled with the ion formula and linked to the fragment's
//! atoms (hovering the peak rings them, as with Peak Assignment).
use crate::{editor::Editor, model::Doc, spectrum::Spectrum};
use eframe::egui::*;
use serde::{Deserialize, Serialize};
use std::collections::{BTreeMap, HashSet};

/// Mass of an electron (u).
pub const ELECTRON: f64 = 0.000_548_579_9;
/// Mass of ¹H (u).
pub const HYDROGEN: f64 = 1.007_825_032;
/// Most hydrogens moved to or from a fragment.
pub const MAX_H_SHIFT: i32 = 2;
/// Most fragments kept.
pub const MAX_FRAGMENTS: usize = 20_000;

#[derive(Clone, Copy, Debug, Default, PartialEq, Eq, Hash, Serialize, Deserialize)]
pub enum Mode {
    #[default]
    Combinatorial,
    Sequential,
    Simultaneous,
}
impl Mode {
    pub const ALL: [Mode; 3] = [Mode::Combinatorial, Mode::Sequential, Mode::Simultaneous];
    pub fn name(self) -> &'static str {
        match self {
            Mode::Combinatorial => "Combinatorial",
            Mode::Sequential => "Sequential",
            Mode::Simultaneous => "Simultaneous",
        }
    }
    pub fn help(self) -> &'static str {
        match self {
            Mode::Combinatorial => "Every combination of up to three broken bonds",
            Mode::Sequential => "Pieces broken again, up to three cleavage steps",
            Mode::Simultaneous => "One cleavage: a bond outside rings or two ring bonds",
        }
    }
}

/// One matched peak.
#[derive(Clone, Debug, Default, PartialEq, Serialize, Deserialize)]
#[serde(default)]
pub struct MsMatch {
    /// Peak position (m/z).
    pub x: f64,
    /// Ion formula with its charge ("C6H5+", "C8H8O+•").
    pub formula: String,
    /// Calculated m/z of the ion.
    pub mz: f64,
    /// Hydrogens moved to (+) or from (−) the fragment.
    pub h_shift: i32,
    /// Bonds broken to free the fragment.
    pub cuts: u32,
}
/// The result of the last analysis of a spectrum.
#[derive(Clone, Debug, Default, PartialEq, Serialize, Deserialize)]
#[serde(default)]
pub struct MsResult {
    pub mode: Option<Mode>,
    /// Match tolerance in m/z; 0 picks it from the label decimals.
    pub tolerance: f64,
    /// Formula of the analysed structure.
    pub structure: String,
    /// Peaks analysed and fragments generated.
    pub peaks: usize,
    pub fragments: usize,
    pub matches: Vec<MsMatch>,
}
pub fn valid(m: &MsResult) -> bool {
    m.tolerance.is_finite()
        && (0.0..=5.).contains(&m.tolerance)
        && m.matches.len() <= crate::spectrum::MAX_PEAKS
        && m.structure.chars().count() <= 200
        && m.matches.iter().all(|x| x.x.is_finite() && x.mz.is_finite() && x.formula.chars().count() <= 200 && x.h_shift.abs() <= 8)
}
/// True for spectra Mass Spec Analysis works on.
pub fn applies(s: &Spectrum) -> bool {
    s.class == crate::spectrum::Class::MassSpectrum || s.x_type == "MassUnits"
}

/// A fragment of the structure.
#[derive(Clone, Debug, Default, PartialEq)]
pub struct Fragment {
    /// Atoms of the document given to [`fragments`].
    pub atoms: Vec<usize>,
    pub counts: BTreeMap<String, i64>,
    /// Neutral monoisotopic mass with the hydrogens of the whole molecule.
    pub mass: f64,
    pub charge: i32,
    /// Bonds between the fragment and the rest of its molecule.
    pub cuts: u32,
    /// Unpaired electrons left by the broken bonds.
    pub open: i32,
}

/// The structure as atoms with their composition and bonds with orders.
struct Graph {
    comp: Vec<Vec<(String, i64)>>,
    mono: Vec<f64>,
    charge: Vec<i32>,
    bonds: Vec<(usize, usize, f32)>,
    /// Atom of the document for each graph atom (labels expand to several).
    origin: Vec<usize>,
}
fn mono_mass(key: &str) -> Option<f64> {
    let (s, n) = crate::isotopes::split_key(key);
    if n == 0 {
        crate::isotopes::principal(s).map(|p| p.1)
    } else {
        crate::isotopes::isotope_mass(s, n)
    }
}
fn graph(d: &Doc, atoms: &[usize]) -> Result<Graph, String> {
    let sub = d.subset(atoms);
    let (x, origin) = match crate::labels::expand_all(&sub) {
        Some((x, o)) => (x, o),
        None => {
            let n = sub.atoms.len();
            (sub, (0..n).collect())
        }
    };
    let vals = x.valences();
    let nodes = crate::attach::nodes(&x);
    let mut g = Graph { comp: vec![], mono: vec![], charge: vec![], bonds: vec![], origin: vec![] };
    let mut index = vec![None; x.atoms.len()];
    for (i, a) in x.atoms.iter().enumerate() {
        if nodes[i] {
            continue;
        }
        if crate::model::special(&a.e) || a.e == "*" {
            return Err(format!("Mass Spec Analysis needs real atoms; {} is a query or attachment atom", a.e));
        }
        let h = x.hydrogens(i, vals[i]);
        if h < 0 {
            return Err(format!("{} exceeds its valence; fix the structure first", a.e));
        }
        let key = a.composition_key();
        let mut m = mono_mass(&key).ok_or_else(|| format!("{} has no exact mass", a.e))?;
        let mut c = vec![(key, 1)];
        if h > 0 {
            c.push(("H".into(), i64::from(h)));
            m += HYDROGEN * f64::from(h);
        }
        index[i] = Some(g.comp.len());
        g.comp.push(c);
        g.mono.push(m);
        g.charge.push(a.q);
        g.origin.push(atoms.get(*origin.get(i).unwrap_or(&0)).copied().unwrap_or(0));
    }
    for b in &x.bonds {
        if let (Some(i), Some(j)) = (index[b.0], index[b.1]) {
            g.bonds.push((i, j, crate::model::bond_order(b.2)));
        }
    }
    if g.comp.is_empty() {
        return Err("Select a structure to analyse".into());
    }
    Ok(g)
}

/// Union-find over the atoms in `inside`, without the bonds in `cut`.
fn components(g: &Graph, inside: &[bool], cut: &[usize]) -> Vec<Vec<usize>> {
    let n = g.comp.len();
    let mut parent: Vec<usize> = (0..n).collect();
    fn find(p: &mut [usize], mut i: usize) -> usize {
        while p[i] != i {
            p[i] = p[p[i]];
            i = p[i]
        }
        i
    }
    for (k, &(a, b, _)) in g.bonds.iter().enumerate() {
        if !inside[a] || !inside[b] || cut.contains(&k) {
            continue;
        }
        let (x, y) = (find(&mut parent, a), find(&mut parent, b));
        if x != y {
            parent[x] = y
        }
    }
    let mut groups: BTreeMap<usize, Vec<usize>> = BTreeMap::new();
    for i in (0..n).filter(|&i| inside[i]) {
        let r = find(&mut parent, i);
        groups.entry(r).or_default().push(i)
    }
    groups.into_values().collect()
}
fn mask(n: usize, atoms: &[usize]) -> Vec<bool> {
    let mut m = vec![false; n];
    for &i in atoms {
        m[i] = true
    }
    m
}
/// Bonds with both ends in `inside`.
fn bonds_in(g: &Graph, inside: &[bool]) -> Vec<usize> {
    (0..g.bonds.len()).filter(|&k| inside[g.bonds[k].0] && inside[g.bonds[k].1]).collect()
}
/// Pieces of the fragment `f` after one cleavage event (see [`Mode`]).
fn single_events(g: &Graph, f: &[usize]) -> Vec<Vec<usize>> {
    let inside = mask(g.comp.len(), f);
    let own = bonds_in(g, &inside);
    let whole = components(g, &inside, &[]).len();
    let mut out = vec![];
    let mut ring = vec![];
    for &k in &own {
        let parts = components(g, &inside, &[k]);
        if parts.len() > whole {
            out.extend(parts)
        } else {
            ring.push(k)
        }
    }
    for (a, &k1) in ring.iter().enumerate() {
        for &k2 in &ring[a + 1..] {
            let parts = components(g, &inside, &[k1, k2]);
            if parts.len() > whole {
                out.extend(parts)
            }
        }
    }
    out
}
/// Every fragment of the atoms `atoms` of `d` for `mode`, the molecular
/// ions first.
pub fn fragments(d: &Doc, atoms: &[usize], mode: Mode) -> Result<Vec<Fragment>, String> {
    let g = graph(d, atoms)?;
    let n = g.comp.len();
    let all = vec![true; n];
    let mut seen: HashSet<Vec<usize>> = HashSet::new();
    let mut list: Vec<Vec<usize>> = vec![];
    let add = |p: Vec<usize>, seen: &mut HashSet<Vec<usize>>, list: &mut Vec<Vec<usize>>| -> bool {
        if list.len() < MAX_FRAGMENTS && seen.insert(p.clone()) {
            list.push(p);
            true
        } else {
            false
        }
    };
    for c in components(&g, &all, &[]) {
        add(c, &mut seen, &mut list);
    }
    match mode {
        Mode::Simultaneous | Mode::Sequential => {
            let steps = if mode == Mode::Simultaneous { 1 } else { 3 };
            let mut level: Vec<Vec<usize>> = list.clone();
            for _ in 0..steps {
                let mut next = vec![];
                for f in &level {
                    for p in single_events(&g, f) {
                        if add(p.clone(), &mut seen, &mut list) {
                            next.push(p)
                        }
                    }
                }
                if next.is_empty() || list.len() >= MAX_FRAGMENTS {
                    break;
                }
                level = next;
            }
        }
        Mode::Combinatorial => {
            let b = g.bonds.len();
            let choose = |k: usize| -> f64 { (0..k).map(|i| (b - i.min(b)) as f64 / (i + 1) as f64).product() };
            let mut depth = 3.min(b);
            while depth > 1 && choose(depth) > 60_000. {
                depth -= 1
            }
            let mut cut: Vec<usize> = vec![];
            fn rec(bonds: usize, start: usize, depth: usize, cut: &mut Vec<usize>, f: &mut dyn FnMut(&[usize]) -> bool) -> bool {
                for k in start..bonds {
                    cut.push(k);
                    if !f(cut) {
                        return false;
                    }
                    if cut.len() < depth && !rec(bonds, k + 1, depth, cut, f) {
                        return false;
                    }
                    cut.pop();
                }
                true
            }
            let mut visit = |c: &[usize]| -> bool {
                let touched: Vec<usize> = c.iter().flat_map(|&k| [g.bonds[k].0, g.bonds[k].1]).collect();
                for p in components(&g, &all, c) {
                    if p.iter().any(|i| touched.contains(i)) {
                        add(p, &mut seen, &mut list);
                    }
                }
                list.len() < MAX_FRAGMENTS
            };
            rec(g.bonds.len(), 0, depth, &mut cut, &mut visit);
        }
    }
    Ok(list.into_iter().map(|p| describe(&g, p)).collect())
}
fn describe(g: &Graph, p: Vec<usize>) -> Fragment {
    let inside = mask(g.comp.len(), &p);
    let mut counts: BTreeMap<String, i64> = BTreeMap::new();
    let mut mass = 0.;
    let mut charge = 0;
    for &i in &p {
        for (k, n) in &g.comp[i] {
            *counts.entry(k.clone()).or_default() += n
        }
        mass += g.mono[i];
        charge += g.charge[i];
    }
    let (mut cuts, mut open) = (0, 0.);
    for &(a, b, o) in &g.bonds {
        if inside[a] != inside[b] {
            cuts += 1;
            open += o
        }
    }
    let mut atoms: Vec<usize> = p.iter().map(|&i| g.origin[i]).collect();
    atoms.sort_unstable();
    atoms.dedup();
    Fragment { atoms, counts, mass, charge, cuts, open: open.round() as i32 }
}
/// Hill formula of `counts` with `h` hydrogens more.
pub fn formula(counts: &BTreeMap<String, i64>, h: i64) -> String {
    let mut a = crate::analysis::Analysis::default();
    for (k, &n) in counts {
        let n = if k == "H" { n + h } else { n };
        if n > 0 {
            a.counts.insert(k.clone(), n as usize);
        }
    }
    if h > 0 && !counts.contains_key("H") {
        a.counts.insert("H".into(), h as usize);
    }
    a.formula()
}
/// The ion of fragment `f` with `h` moved hydrogens: (m/z, formula).
pub fn ion(f: &Fragment, h: i32) -> Option<(f64, String)> {
    let z = if f.charge <= 0 { 1 } else { f.charge };
    if f.charge < 0 || z > 1 {
        return None;
    }
    if h < 0 && f.counts.get("H").copied().unwrap_or(0) < i64::from(-h) {
        return None;
    }
    let mz = f.mass + HYDROGEN * f64::from(h) - ELECTRON * f64::from(z);
    // Ionising a neutral piece removes one electron; an odd number of
    // unpaired electrons then leaves an even-electron ion.
    let radical = f.charge == 0 && (f.open + h.abs()) % 2 == 0;
    Some((mz, formula(&f.counts, i64::from(h)) + if radical { "+•" } else { "+" }))
}
/// Tolerance used for `s`.
pub fn tolerance(s: &Spectrum) -> f64 {
    if s.ms.tolerance > 0. {
        return s.ms.tolerance;
    }
    match s.decimals {
        0 => 0.5,
        1 => 0.2,
        _ => 0.02,
    }
}
/// Best match for a peak at `x`: (fragment index, ion m/z, formula, h).
/// A candidate: (fragment index, ion m/z, formula, moved hydrogens).
type Candidate = (usize, f64, String, i32);
fn best(frags: &[Fragment], x: f64, tol: f64) -> Option<Candidate> {
    let mut found: Option<((i32, u32, f64), Candidate)> = None;
    for (k, f) in frags.iter().enumerate() {
        // Cheap filter before building formulas.
        if (f.mass - x).abs() > tol + HYDROGEN * f64::from(MAX_H_SHIFT) + 0.01 {
            continue;
        }
        for h in -MAX_H_SHIFT..=MAX_H_SHIFT {
            let Some((mz, text)) = ion(f, h) else { continue };
            let dev = (mz - x).abs();
            if dev > tol {
                continue;
            }
            let score = (h.abs(), f.cuts, dev);
            if found.as_ref().is_none_or(|(s, _)| score.0 < s.0 || (score.0 == s.0 && (score.1 < s.1 || (score.1 == s.1 && score.2 < s.2)))) {
                found = Some((score, (k, mz, text, h)))
            }
        }
    }
    found.map(|f| f.1)
}
/// Analyses spectrum `s` against the fragments of `atoms` in `d`: peaks are
/// labelled and linked, and the result is stored in `s.ms`.
pub fn analyze(d: &Doc, s: &mut Spectrum, atoms: &[usize], mode: Mode) -> Result<(), String> {
    let frags = fragments(d, atoms, mode)?;
    if s.peaks.is_empty() {
        s.find_peaks()
    }
    let tol = tolerance(s);
    let old: HashSet<String> = s.ms.matches.iter().map(|m| m.formula.clone()).collect();
    let mut matches = vec![];
    for p in &mut s.peaks {
        let from_analysis = old.contains(&p.label);
        match best(&frags, p.x, tol) {
            Some((k, mz, text, h)) => {
                if p.label.is_empty() || from_analysis {
                    p.label = if text.chars().count() <= 40 { text.clone() } else { String::new() };
                }
                p.atoms = frags[k].atoms.clone();
                matches.push(MsMatch { x: p.x, formula: text, mz, h_shift: h, cuts: frags[k].cuts });
            }
            None if from_analysis => {
                p.label.clear();
                p.atoms.clear();
            }
            None => {}
        }
    }
    let whole = frags.first().map(|f| formula(&f.counts, 0)).unwrap_or_default();
    s.ms = MsResult {
        mode: Some(mode),
        tolerance: s.ms.tolerance,
        structure: whole,
        peaks: s.peaks.len(),
        fragments: frags.len(),
        matches,
    };
    Ok(())
}
/// Atoms analysed: the molecules of the selected atoms, or else the
/// largest molecule in the drawing.
pub fn structure_atoms(e: &Editor) -> Vec<usize> {
    let d = &e.doc;
    let mut v: Vec<usize> = if e.selection.atoms.is_empty() {
        d.groups().into_iter().max_by_key(|g| g.len()).unwrap_or_default()
    } else {
        let mut v = vec![];
        for &i in &e.selection.atoms {
            if i < d.atoms.len() && !v.contains(&i) {
                v.extend(d.component(i))
            }
        }
        v
    };
    v.sort_unstable();
    v.dedup();
    v
}
/// Mass Spec Analysis of spectrum figure `fig` from the editor.
pub fn run(e: &mut Editor, fig: usize, mode: Mode) {
    let atoms = structure_atoms(e);
    if atoms.is_empty() {
        e.status = "Mass Spec Analysis: draw or select the structure first".into();
        return;
    }
    let mut d = e.doc.clone();
    let Some(s) = d.figures.get_mut(fig).and_then(|f| f.spectrum.as_deref_mut()) else { return };
    if !applies(s) {
        e.status = "Mass Spec Analysis works on mass spectra".into();
        return;
    }
    let base = e.doc.clone();
    match analyze(&base, s, &atoms, mode) {
        Ok(()) => {
            let msg = format!(
                "Mass Spec Analysis ({}): {} of {} peaks match fragments of {} ({} fragments)",
                mode.name(),
                s.ms.matches.len(),
                s.ms.peaks,
                s.ms.structure,
                s.ms.fragments
            );
            e.cmds.action = Some("Mass Spec Analysis".into());
            e.change(d);
            e.selection = crate::selection::Selection { figures: vec![fig], ..Default::default() };
            e.status = msg;
        }
        Err(m) => e.status = m,
    }
}
/// The result table in the Spectrum bar.
pub fn results_ui(ui: &mut Ui, s: &mut Spectrum) {
    if s.ms.mode.is_none() {
        return;
    }
    let mode = s.ms.mode.unwrap_or_default();
    let title = format!(
        "Mass Spec Analysis: {} · {} of {} peaks matched",
        mode.name(),
        s.ms.matches.len(),
        s.ms.peaks
    );
    let mut clear = false;
    CollapsingHeader::new(title).id_salt("spectrum_ms").show(ui, |ui| {
        ui.label(format!("{} · {} fragments · ± {}", s.ms.structure, s.ms.fragments, crate::spectrum::fmt(tolerance(s), 3)));
        Grid::new("spectrum_ms_grid").num_columns(5).spacing([12., 2.]).striped(true).show(ui, |ui| {
            for h in ["Peak", "Ion", "Calc. m/z", "Δ", "Bonds broken"] {
                ui.strong(h);
            }
            ui.end_row();
            for m in &s.ms.matches {
                ui.label(crate::spectrum::fmt(m.x, s.decimals as usize));
                ui.label(&m.formula);
                ui.label(format!("{:.4}", m.mz));
                ui.label(format!("{:+.4}", m.mz - m.x));
                ui.label(match m.h_shift {
                    0 => m.cuts.to_string(),
                    h => format!("{} ({h:+} H)", m.cuts),
                });
                ui.end_row();
            }
        });
        if ui.button("Clear analysis").clicked() {
            clear = true
        }
    });
    if clear {
        let old: HashSet<String> = s.ms.matches.iter().map(|m| m.formula.clone()).collect();
        for p in &mut s.peaks {
            if old.contains(&p.label) {
                p.label.clear();
                p.atoms.clear();
            }
        }
        let tol = s.ms.tolerance;
        s.ms = MsResult { tolerance: tol, ..Default::default() };
    }
}
