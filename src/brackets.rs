//! Semantic data for paired brackets (polymer and parameterized brackets:
//! Bracket Usage, Repeat Pattern, Flip Type, Define Average Molecular
//! Weight) and for alternative group boxes with their R-Logic (WP-I).
//!
//! Both live on `Figure::semantic`, so the existing figure machinery moves,
//! copies, erases and undoes them. A bracket's contents are the atoms inside
//! its frame; its crossing bonds are the bonds leaving it.
use crate::{
    analysis::Analysis,
    editor::Editor,
    figures::{Figure, FigureKind, Pen},
    model::*,
    render::Mark,
};
use eframe::egui::{self, vec2, Vec2 as V};
use serde::{Deserialize, Serialize};

#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub enum Semantic {
    Bracket(BracketData),
    AltGroup(AltGroup),
}
impl Semantic {
    pub fn valid(&self) -> bool {
        match self {
            Semantic::Bracket(b) => {
                b.avg_mw.is_none_or(|m| m.is_finite() && (0. ..1e9).contains(&m))
                    && !matches!(b.usage, Usage::Multiple(n) if !(1..=999).contains(&n))
            }
            Semantic::AltGroup(g) => {
                (1..=32).contains(&g.number)
                    && g.if_then <= 32
                    && g.occurrence.chars().count() <= 32
                    && g.occurrence.is_ascii()
            }
        }
    }
}

/// Bracket Usage (polymer S-group types and the multiple group).
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq, Serialize, Deserialize)]
pub enum Usage {
    #[default]
    Unspecified,
    /// Structural repeat unit, `n`.
    Sru,
    /// Copolymer (unspecified), `co`.
    Copolymer,
    /// Alternating copolymer, `alt`.
    Alternating,
    /// Block copolymer, `blk`.
    Block,
    /// Random copolymer, `ran`.
    Random,
    CrossLink,
    Generic,
    Graft,
    Mer,
    Mixture,
    Modification,
    Monomer,
    AnyPolymer,
    Component,
    Formulation,
    /// Multiple group: the contents occur this many times.
    Multiple(u16),
}
impl Usage {
    pub const MENU: [Usage; 17] = [
        Usage::Unspecified,
        Usage::Sru,
        Usage::Copolymer,
        Usage::Alternating,
        Usage::Block,
        Usage::Random,
        Usage::CrossLink,
        Usage::Generic,
        Usage::Graft,
        Usage::Mer,
        Usage::Mixture,
        Usage::Modification,
        Usage::Monomer,
        Usage::AnyPolymer,
        Usage::Component,
        Usage::Formulation,
        Usage::Multiple(2),
    ];
    pub fn name(self) -> &'static str {
        match self {
            Usage::Unspecified => "Unspecified",
            Usage::Sru => "SRU (n)",
            Usage::Copolymer => "Copolymer (co)",
            Usage::Alternating => "Alternating copolymer (alt)",
            Usage::Block => "Block copolymer (blk)",
            Usage::Random => "Random copolymer (ran)",
            Usage::CrossLink => "Cross-link (xl)",
            Usage::Generic => "Generic (gen)",
            Usage::Graft => "Graft (grf)",
            Usage::Mer => "Mer (mer)",
            Usage::Mixture => "Mixture (mix)",
            Usage::Modification => "Modification (mod)",
            Usage::Monomer => "Monomer (mon)",
            Usage::AnyPolymer => "Any polymer (anyp)",
            Usage::Component => "Component (c)",
            Usage::Formulation => "Formulation (f)",
            Usage::Multiple(_) => "Multiple group (#)",
        }
    }
    /// Text shown at the lower right of the bracket.
    pub fn abbreviation(self) -> String {
        match self {
            Usage::Unspecified => String::new(),
            Usage::Sru => "n".into(),
            Usage::Copolymer => "co".into(),
            Usage::Alternating => "alt".into(),
            Usage::Block => "blk".into(),
            Usage::Random => "ran".into(),
            Usage::CrossLink => "xl".into(),
            Usage::Generic => "gen".into(),
            Usage::Graft => "grf".into(),
            Usage::Mer => "mer".into(),
            Usage::Mixture => "mix".into(),
            Usage::Modification => "mod".into(),
            Usage::Monomer => "mon".into(),
            Usage::AnyPolymer => "anyp".into(),
            Usage::Component => "c".into(),
            Usage::Formulation => "f".into(),
            Usage::Multiple(n) => n.to_string(),
        }
    }
    /// MDL S-group type and copolymer subtype.
    pub fn mdl(self) -> (&'static str, Option<&'static str>) {
        match self {
            Usage::Unspecified | Usage::Generic => ("GEN", None),
            Usage::Sru => ("SRU", None),
            Usage::Copolymer => ("COP", None),
            Usage::Alternating => ("COP", Some("ALT")),
            Usage::Block => ("COP", Some("BLO")),
            Usage::Random => ("COP", Some("RAN")),
            Usage::CrossLink => ("CRO", None),
            Usage::Graft => ("GRA", None),
            Usage::Mer => ("MER", None),
            Usage::Mixture => ("MIX", None),
            Usage::Modification => ("MOD", None),
            Usage::Monomer => ("MON", None),
            Usage::AnyPolymer => ("ANY", None),
            Usage::Component => ("COM", None),
            Usage::Formulation => ("FOR", None),
            Usage::Multiple(_) => ("MUL", None),
        }
    }
    pub fn from_mdl(ty: &str, subtype: Option<&str>, mult: Option<u16>) -> Option<Self> {
        Some(match (ty, subtype) {
            ("GEN", _) => Usage::Generic,
            ("SRU", _) => Usage::Sru,
            ("COP", Some("ALT")) => Usage::Alternating,
            ("COP", Some("BLO")) => Usage::Block,
            ("COP", Some("RAN")) => Usage::Random,
            ("COP", _) => Usage::Copolymer,
            ("CRO", _) => Usage::CrossLink,
            ("GRA", _) => Usage::Graft,
            ("MER", _) => Usage::Mer,
            ("MIX", _) => Usage::Mixture,
            ("MOD", _) => Usage::Modification,
            ("MON", _) => Usage::Monomer,
            ("ANY", _) => Usage::AnyPolymer,
            ("COM", _) => Usage::Component,
            ("FOR", _) => Usage::Formulation,
            ("MUL", _) => Usage::Multiple(mult.unwrap_or(2).clamp(1, 999)),
            _ => return None,
        })
    }
    /// CDXML `BracketUsage` value.
    pub fn cdxml(self) -> &'static str {
        match self {
            Usage::Unspecified => "Unspecified",
            Usage::Sru => "SRU",
            Usage::Copolymer => "Copolymer",
            Usage::Alternating => "CopolymerAlternating",
            Usage::Block => "CopolymerBlock",
            Usage::Random => "CopolymerRandom",
            Usage::CrossLink => "Crosslink",
            Usage::Generic => "Generic",
            Usage::Graft => "Graft",
            Usage::Mer => "Mer",
            Usage::Mixture => "Mixture",
            Usage::Modification => "Modification",
            Usage::Monomer => "Monomer",
            Usage::AnyPolymer => "Anypolymer",
            Usage::Component => "Component",
            Usage::Formulation => "Formulation",
            Usage::Multiple(_) => "MultipleGroup",
        }
    }
    pub fn from_cdxml(s: &str, count: Option<u16>) -> Option<Self> {
        if s == "MultipleGroup" || s == "Multiple" {
            return Some(Usage::Multiple(count.unwrap_or(2).clamp(1, 999)));
        }
        Self::MENU.into_iter().find(|u| u.cdxml() == s)
    }
    fn polymer(self) -> bool {
        matches!(self, Usage::Sru | Usage::Copolymer | Usage::Alternating | Usage::Block | Usage::Random)
    }
}

/// Repeat Pattern of a polymer bracket.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq, Serialize, Deserialize)]
pub enum RepeatPattern {
    #[default]
    HeadToTail,
    HeadToHead,
    EitherUnknown,
}
impl RepeatPattern {
    pub const ALL: [RepeatPattern; 3] = [Self::HeadToTail, Self::HeadToHead, Self::EitherUnknown];
    pub fn name(self) -> &'static str {
        match self {
            Self::HeadToTail => "Head-to-Tail",
            Self::HeadToHead => "Head-to-Head",
            Self::EitherUnknown => "Either/Unknown",
        }
    }
    pub fn mdl(self) -> &'static str {
        match self {
            Self::HeadToTail => "HT",
            Self::HeadToHead => "HH",
            Self::EitherUnknown => "EU",
        }
    }
    pub fn from_mdl(s: &str) -> Self {
        match s.trim() {
            "HH" => Self::HeadToHead,
            "EU" => Self::EitherUnknown,
            _ => Self::HeadToTail,
        }
    }
    pub fn cdxml(self) -> &'static str {
        match self {
            Self::HeadToTail => "HeadToTail",
            Self::HeadToHead => "HeadToHead",
            Self::EitherUnknown => "EitherUnknown",
        }
    }
}
/// Flip Type of a polymer bracket.
#[allow(clippy::enum_variant_names)] // ChemDraw's names
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq, Serialize, Deserialize)]
pub enum Flip {
    #[default]
    Unspecified,
    NoFlip,
    Flip,
}
impl Flip {
    pub const ALL: [Flip; 3] = [Flip::Unspecified, Flip::NoFlip, Flip::Flip];
    pub fn name(self) -> &'static str {
        match self {
            Flip::Unspecified => "Unspecified",
            Flip::NoFlip => "No Flip",
            Flip::Flip => "Flip",
        }
    }
    pub fn cdxml(self) -> &'static str {
        match self {
            Flip::Unspecified => "Unspecified",
            Flip::NoFlip => "NoFlip",
            Flip::Flip => "Flip",
        }
    }
}

#[derive(Clone, Debug, Default, PartialEq, Serialize, Deserialize)]
#[serde(default)]
pub struct BracketData {
    pub usage: Usage,
    pub pattern: RepeatPattern,
    pub flip: Flip,
    /// Define Average Molecular Weight: replaces the mass of the contents.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub avg_mw: Option<f64>,
    /// A ChemDraw group read without a `BracketUsage` (R11-0): written
    /// without one while its usage stays Unspecified.
    #[serde(default, skip_serializing_if = "std::ops::Not::not")]
    pub no_usage: bool,
    /// `RepeatCount` read on a group whose usage is not Multiple Group
    /// (R11-0): written back while the usage stays Unspecified.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub kept_count: Option<u16>,
}

/// Alternative group box: title R`number` and its R-Logic.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(default)]
pub struct AltGroup {
    pub number: u16,
    /// Occurrence range such as `>0`, `1`, `1-3`, `>=2`.
    pub occurrence: String,
    /// If this R-group occurs, R`if_then` must occur too (0: none).
    pub if_then: u16,
    /// Rest H: unsubstituted R positions carry hydrogen.
    pub rest_h: bool,
}
impl Default for AltGroup {
    fn default() -> Self {
        Self {
            number: 1,
            occurrence: ">0".into(),
            if_then: 0,
            rest_h: false,
        }
    }
}

pub fn bracket(f: &Figure) -> Option<&BracketData> {
    match f.semantic.as_deref() {
        Some(Semantic::Bracket(b)) => Some(b),
        _ => None,
    }
}
pub fn alt_group(f: &Figure) -> Option<&AltGroup> {
    match f.semantic.as_deref() {
        Some(Semantic::AltGroup(g)) => Some(g),
        _ => None,
    }
}
/// True when `p` lies inside the frame of figure `f`.
pub fn inside(f: &Figure, p: V) -> bool {
    let r = p - f.center;
    let u = r.dot(f.x) / f.x.length_sq().max(1e-6);
    let v = r.dot(f.y) / f.y.length_sq().max(1e-6);
    u.abs() <= 1.0001 && v.abs() <= 1.0001
}
/// Atoms enclosed by figure `f` (attachment pseudo-atoms excluded).
pub fn contents(d: &Doc, f: &Figure) -> Vec<usize> {
    let nodes = crate::attach::nodes(d);
    (0..d.atoms.len())
        .filter(|&i| !nodes[i] && inside(f, d.atoms[i].p))
        .collect()
}
/// Bonds with exactly one end among `atoms`.
pub fn crossing(d: &Doc, atoms: &[usize]) -> Vec<usize> {
    d.bonds
        .iter()
        .enumerate()
        .filter(|(_, b)| atoms.contains(&b.0) != atoms.contains(&b.1))
        .map(|(k, _)| k)
        .collect()
}
/// Paired brackets that enclose at least one atom, with their contents.
pub fn enclosing(d: &Doc) -> Vec<(usize, Vec<usize>)> {
    d.figures
        .iter()
        .enumerate()
        .filter(|(_, f)| f.kind.paired())
        .map(|(k, f)| (k, contents(d, f)))
        .filter(|(_, a)| !a.is_empty())
        .collect()
}

/// Sets the usage of bracket figure `f`, updating the label it shows.
pub fn set_usage(f: &mut Figure, usage: Usage) {
    let old = bracket(f).map(|b| b.usage).unwrap_or_default();
    let mut data = bracket(f).cloned().unwrap_or_default();
    data.usage = usage;
    let abbreviations: Vec<String> = Usage::MENU.iter().map(|u| u.abbreviation()).collect();
    let stale = f.label.is_empty()
        || abbreviations.contains(&f.label)
        || matches!(old, Usage::Multiple(_))
        || f.label.parse::<u32>().is_ok();
    match usage {
        // An SRU keeps a custom subscript such as `m` or `3-7`.
        Usage::Sru if !stale && old == Usage::Unspecified => {}
        Usage::Unspecified => {}
        u => f.label = u.abbreviation(),
    }
    f.semantic = Some(Box::new(Semantic::Bracket(data)));
}
pub fn set_data(f: &mut Figure, data: BracketData) {
    let usage = data.usage;
    let old = bracket(f).map(|b| b.usage);
    f.semantic = Some(Box::new(Semantic::Bracket(BracketData {
        usage: old.unwrap_or_default(),
        ..data
    })));
    if old != Some(usage) {
        set_usage(f, usage)
    }
}

/// Element counts (with implicit H), mass and charge of the atoms `ids`
/// as they are bonded in `d`.
fn part(d: &Doc, ids: &[usize]) -> (std::collections::BTreeMap<String, usize>, f64, i32) {
    let vals = d.valences();
    let mut counts = std::collections::BTreeMap::new();
    let mut charge = 0;
    for &i in ids {
        let a = &d.atoms[i];
        *counts.entry(a.composition_key()).or_default() += 1;
        let h = d.hydrogens(i, vals[i]);
        if h > 0 {
            *counts.entry("H".to_string()).or_default() += h as usize
        }
        charge += a.q
    }
    let mass = counts
        .iter()
        .map(|(e, n)| crate::isotopes::weight(e) * *n as f64)
        .sum();
    (counts, mass, charge)
}
/// Applies Multiple Group counts and Define Average Molecular Weight to a
/// finished analysis of `d`: a multiple group multiplies the formula, mass
/// and charge of its contents; an average MW replaces their mass, and when
/// it implies a whole repeat count the formula and charge scale too.
pub fn adjust(d: &Doc, a: &mut Analysis) {
    if !d.figures.iter().any(|f| bracket(f).is_some()) {
        return;
    }
    for (k, ids) in enclosing(d) {
        let Some(data) = bracket(&d.figures[k]) else { continue };
        let (counts, mass, charge) = part(d, &ids);
        let times = match data.usage {
            Usage::Multiple(n) => n.max(1) as usize,
            _ => 1,
        };
        let mut extra = times - 1;
        let mut new_mass = a.mass + mass * extra as f64;
        if let Some(mw) = data.avg_mw {
            new_mass = a.mass - mass + mw;
            extra = 0;
            if mass > 0. {
                let r = mw / mass;
                if r >= 1. && (r - r.round()).abs() < 1e-3 {
                    extra = r.round() as usize - 1
                }
            }
        }
        for (e, n) in &counts {
            *a.counts.entry(e.clone()).or_default() += n * extra
        }
        a.charge += charge * extra as i32;
        a.mass = new_mass
    }
}

/// Places an alternative group box for a press at `p` and release at `q`
/// (a click gives a default box); returns its figure index.
pub fn place_alt_group(d: &mut Doc, p: V, q: V, click: bool) -> usize {
    let end = if click { p + vec2(150., 110.) } else { q };
    let mut f = Figure::new(FigureKind::Rectangle, p, end, Pen::default());
    let number = (1..=32)
        .find(|n| !d.figures.iter().any(|f| alt_group(f).is_some_and(|g| g.number == *n)))
        .unwrap_or(32);
    f.semantic = Some(Box::new(Semantic::AltGroup(AltGroup {
        number,
        ..Default::default()
    })));
    d.figures.push(f);
    d.figures.len() - 1
}
/// Fragments (connected components) lying wholly inside alternative group
/// box `f`.
pub fn members(d: &Doc, f: &Figure) -> Vec<Vec<usize>> {
    let inner = contents(d, f);
    d.groups()
        .into_iter()
        .filter(|g| g.iter().all(|i| inner.contains(i)))
        .collect()
}
/// R-group number of an `R1`…`R32` label.
pub fn r_number(label: &str) -> Option<u16> {
    let n: u16 = label.strip_prefix('R')?.parse().ok()?;
    (1..=32).contains(&n).then_some(n)
}

/// Titles of alternative group boxes.
pub fn marks(d: &Doc) -> Vec<Mark> {
    let scale = d.style.label / 18.;
    let mut out = vec![];
    for f in &d.figures {
        if let Some(g) = alt_group(f) {
            let c = f.corners();
            let top_left = c.iter().copied().fold(c[0], |m, p| if p.x + p.y < m.x + m.y { p } else { m });
            out.push(Mark::Text(
                top_left + vec2(14., 10.) * scale,
                format!("R{}", g.number),
                12. * scale,
                d.style.color(),
            ))
        }
    }
    out
}

/// The `<bracketattachment>` children of a bracketed group: one per bracket
/// side, as ChemDraw writes them, each naming the bracket graphic and the
/// bonds that cross that side (R7-3: without them ChemDraw's engine reads no
/// structure from a file with a Multiple Group bracket).
fn attachments(d: &Doc, f: &Figure, atoms: &[usize], graphic: usize, bond_id: &dyn Fn(usize) -> Option<usize>, next: &mut usize) -> String {
    let mut sides = [String::new(), String::new()];
    let axis = if f.x.length() > 0. { f.x } else { vec2(1., 0.) };
    for b in crossing(d, atoms) {
        let Some(id) = bond_id(b) else { continue };
        let bond = &d.bonds[b];
        let inner = if atoms.contains(&bond.0) { bond.0 } else { bond.1 };
        let mid = (d.atoms[bond.0].p + d.atoms[bond.1].p) / 2.;
        let side = usize::from((mid - f.center).dot(axis) > 0.);
        sides[side] += &format!(r#"<crossingbond id="{next}" BondID="{id}" InnerAtomID="{}"/>"#, inner + 2);
        *next += 1
    }
    let mut s = String::new();
    for inner in sides {
        s += &format!(r#"<bracketattachment id="{next}" GraphicID="{graphic}">{inner}</bracketattachment>"#);
        *next += 1
    }
    s
}

/// CDXML for the bracketed groups and stereo flags of `d` (atom ids are
/// `index + 2`, as written by `Doc::cdxml`; `figure_ids` holds the graphic
/// id of each figure and `bond_id` the id of a bond index).
pub fn cdxml_extras(
    d: &Doc,
    pos: &dyn Fn(V) -> String,
    next: &mut usize,
    figure_ids: &[usize],
    bond_id: &dyn Fn(usize) -> Option<usize>,
) -> String {
    let mut s = String::new();
    for (k, ids) in enclosing(d) {
        let f = &d.figures[k];
        let Some(b) = bracket(f) else { continue };
        let atoms: Vec<String> = ids.iter().map(|i| (i + 2).to_string()).collect();
        let mut attr = format!(r#" BracketedObjectIDs="{}""#, atoms.join(" "));
        // (A ChemDraw group without a usage stays without one, R11-0.)
        let unspecified = b.usage == Usage::Unspecified;
        if !(unspecified && b.no_usage) {
            attr += &format!(r#" BracketUsage="{}""#, b.usage.cdxml())
        }
        if let Usage::Multiple(n) = b.usage {
            attr += &format!(r#" RepeatCount="{n}""#)
        } else if let Some(n) = b.kept_count.filter(|_| unspecified) {
            attr += &format!(r#" RepeatCount="{n}""#)
        }
        if b.usage.polymer() {
            attr += &format!(
                r#" PolymerRepeatPattern="{}" PolymerFlipType="{}""#,
                b.pattern.cdxml(),
                b.flip.cdxml()
            );
        }
        if b.usage == Usage::Sru && !f.label.is_empty() {
            attr += &format!(r#" SRULabel="{}""#, crate::files::escape(&f.label))
        }
        if let Some(mw) = b.avg_mw {
            attr += &format!(r#" MolecularWeight="{mw}""#)
        }
        let id = *next;
        *next += 1;
        let inner = match figure_ids.get(k).copied().filter(|&g| g > 0) {
            Some(g) => attachments(d, f, &ids, g, bond_id, next),
            None => String::new(),
        };
        s += &format!(r#"<bracketedgroup id="{id}"{attr}>{inner}</bracketedgroup>"#);
    }
    for f in &d.stereo_flags {
        s += &format!(
            r#"<t id="{next}" p="{}"><s font="3" size="10" face="0">{}</s></t>"#,
            pos(f.pos(d)),
            f.kind.name()
        );
        *next += 1
    }
    s
}
/// Applies CDXML `bracketedgroup` elements once all objects are read: each
/// goes to the paired bracket enclosing the same atoms (one is drawn when
/// the file has none).
pub fn resolve_cdxml(
    d: &mut Doc,
    groups: &[roxmltree::Node],
    ids: &std::collections::HashMap<&str, usize>,
) -> crate::files::Result<()> {
    for n in groups {
        let mut atoms: Vec<usize> = n
            .attribute("BracketedObjectIDs")
            .unwrap_or("")
            .split_whitespace()
            .filter_map(|id| ids.get(id).copied())
            .collect();
        atoms.sort_unstable();
        atoms.dedup();
        if atoms.is_empty() {
            continue;
        }
        let count = n.attribute("RepeatCount").and_then(|v| v.parse::<f32>().ok()).map(|v| v as u16);
        let usage = Usage::from_cdxml(n.attribute("BracketUsage").unwrap_or("Unspecified"), count)
            .unwrap_or_default();
        let pattern = match n.attribute("PolymerRepeatPattern") {
            Some("HeadToHead") => RepeatPattern::HeadToHead,
            Some("EitherUnknown") => RepeatPattern::EitherUnknown,
            _ => RepeatPattern::HeadToTail,
        };
        let flip = match n.attribute("PolymerFlipType") {
            Some("NoFlip") => Flip::NoFlip,
            Some("Flip") => Flip::Flip,
            _ => Flip::Unspecified,
        };
        let avg_mw = n
            .attribute("MolecularWeight")
            .and_then(|v| v.parse::<f64>().ok())
            .filter(|m| m.is_finite() && *m >= 0.);
        let k = bracket_for(d, &atoms);
        let f = &mut d.figures[k];
        // (What ChemDraw wrote that Bondpaper's usage does not hold, R11-0.)
        let no_usage = n.attribute("BracketUsage").is_none();
        let kept_count = count.filter(|c| (1..=9999).contains(c) && !matches!(usage, Usage::Multiple(_)));
        set_data(f, BracketData { usage, pattern, flip, avg_mw, no_usage, kept_count });
        if let Some(label) = n.attribute("SRULabel").filter(|_| usage == Usage::Sru) {
            f.label = label.chars().take(64).collect()
        }
    }
    Ok(())
}
/// Index of the bracket figure without semantics that encloses exactly
/// `atoms`, adding a bracket pair around them when there is none.
pub fn bracket_for(d: &mut Doc, atoms: &[usize]) -> usize {
    if let Some(k) = (0..d.figures.len()).find(|&k| {
        let f = &d.figures[k];
        f.kind.paired() && f.semantic.is_none() && contents(d, f) == atoms
    }) {
        return k;
    }
    let mut lo = V::splat(f32::INFINITY);
    let mut hi = -lo;
    for &i in atoms {
        lo = lo.min(d.atoms[i].p);
        hi = hi.max(d.atoms[i].p)
    }
    let pad = vec2(18., 22.);
    d.figures.push(Figure::new(FigureKind::Brackets, lo - pad, hi + pad, Pen::default()));
    d.figures.len() - 1
}

// ---------------------------------------------------------------------------
// Editor UI
// ---------------------------------------------------------------------------

/// Bracket Properties, Define Average Molecular Weight and R-Logic dialogs.
#[derive(Default)]
pub struct Dialogs {
    /// Figure index of the bracket whose properties are open.
    pub bracket: Option<usize>,
    /// Figure index of the bracket whose average MW is being defined, and
    /// the text being typed.
    pub mw: Option<(usize, String)>,
    pub rlogic: bool,
}

impl Editor {
    /// The single selected paired bracket, if any.
    pub fn selected_bracket(&self) -> Option<usize> {
        match self.selection.figures[..] {
            [k] if self.doc.figures.get(k).is_some_and(|f| f.kind.paired()) => Some(k),
            _ => None,
        }
    }
    fn edit_figure(&mut self, k: usize, name: &str, f: impl FnOnce(&mut Figure)) {
        if k >= self.doc.figures.len() {
            return;
        }
        let mut d = self.doc.clone();
        f(&mut d.figures[k]);
        if d != self.doc {
            self.cmds.action = Some(name.into());
            self.change(d)
        }
    }
    pub fn set_bracket_usage(&mut self, k: usize, usage: Usage) {
        self.edit_figure(k, "Bracket Usage", |f| set_usage(f, usage))
    }
    /// Bracket context menu (WP-D wires it to a right-click on a bracket).
    pub fn bracket_context_menu(&mut self, ui: &mut egui::Ui, k: usize) {
        if !self.doc.figures.get(k).is_some_and(|f| f.kind.paired()) {
            return;
        }
        let f = self.doc.figures[k].clone();
        let data = bracket(&f).cloned().unwrap_or_default();
        for kind in [FigureKind::Brackets, FigureKind::Parentheses, FigureKind::Braces] {
            if ui.radio(f.kind == kind, kind.name()).clicked() {
                self.edit_figure(k, "Bracket Shape", |f| f.kind = kind);
                ui.close_menu()
            }
        }
        ui.separator();
        if ui.button("Define Average Molecular Weight…").clicked() {
            let text = data.avg_mw.map(|m| m.to_string()).unwrap_or_default();
            self.query_search.dialogs.mw = Some((k, text));
            ui.close_menu()
        }
        ui.menu_button("Bracket Usage", |ui| {
            for u in Usage::MENU {
                let on = std::mem::discriminant(&u) == std::mem::discriminant(&data.usage);
                if ui.radio(on, u.name()).clicked() {
                    let u = match (u, data.usage) {
                        (Usage::Multiple(_), Usage::Multiple(n)) => Usage::Multiple(n),
                        _ => u,
                    };
                    self.set_bracket_usage(k, u);
                    ui.close_menu()
                }
            }
        });
        ui.menu_button("Repeat Pattern", |ui| {
            for p in RepeatPattern::ALL {
                if ui.radio(data.pattern == p, p.name()).clicked() {
                    self.edit_figure(k, "Repeat Pattern", |f| {
                        let mut b = bracket(f).cloned().unwrap_or_default();
                        b.pattern = p;
                        set_data(f, b)
                    });
                    ui.close_menu()
                }
            }
        });
        ui.menu_button("Flip Type", |ui| {
            for x in Flip::ALL {
                if ui.radio(data.flip == x, x.name()).clicked() {
                    self.edit_figure(k, "Flip Type", |f| {
                        let mut b = bracket(f).cloned().unwrap_or_default();
                        b.flip = x;
                        set_data(f, b)
                    });
                    ui.close_menu()
                }
            }
        });
        if ui.button("Bracket Properties…").clicked() {
            self.query_search.dialogs.bracket = Some(k);
            ui.close_menu()
        }
    }
    /// Bracket Properties, Average MW and R-Logic windows (every frame).
    pub fn bracket_dialogs(&mut self, ctx: &egui::Context) {
        self.bracket_window(ctx);
        self.mw_window(ctx);
        self.rlogic_window(ctx);
    }
    fn bracket_window(&mut self, ctx: &egui::Context) {
        let Some(k) = self.query_search.dialogs.bracket else { return };
        let Some(f) = self.doc.figures.get(k).filter(|f| f.kind.paired()).cloned() else {
            self.query_search.dialogs.bracket = None;
            return;
        };
        let mut data = bracket(&f).cloned().unwrap_or_default();
        let mut label = f.label.clone();
        let mut open = true;
        egui::Window::new("Bracket Properties")
            .open(&mut open)
            .collapsible(false)
            .resizable(false)
            .show(ctx, |ui| {
                ui.strong("Bracket usage");
                egui::ComboBox::from_id_salt("bp-usage")
                    .selected_text(data.usage.name())
                    .width(220.)
                    .show_ui(ui, |ui| {
                        for u in Usage::MENU {
                            let on = std::mem::discriminant(&u) == std::mem::discriminant(&data.usage);
                            if ui.selectable_label(on, u.name()).clicked() && !on {
                                data.usage = u
                            }
                        }
                    });
                if let Usage::Multiple(n) = &mut data.usage {
                    ui.horizontal(|ui| {
                        ui.label("Repeat count");
                        ui.add(egui::DragValue::new(n).range(1..=999));
                    });
                } else {
                    ui.horizontal(|ui| {
                        ui.label("Label");
                        ui.add(egui::TextEdit::singleline(&mut label).desired_width(80.).char_limit(64));
                    });
                }
                ui.add_enabled_ui(data.usage.polymer(), |ui| {
                    ui.strong("Repeat pattern");
                    ui.horizontal(|ui| {
                        for p in RepeatPattern::ALL {
                            ui.radio_value(&mut data.pattern, p, p.name());
                        }
                    });
                    ui.strong("Flip type");
                    ui.horizontal(|ui| {
                        for x in Flip::ALL {
                            ui.radio_value(&mut data.flip, x, x.name());
                        }
                    });
                });
                ui.strong("Average molecular weight");
                ui.horizontal(|ui| {
                    let mut on = data.avg_mw.is_some();
                    let mut mw = data.avg_mw.unwrap_or(1000.);
                    ui.checkbox(&mut on, "Override");
                    ui.add_enabled(on, egui::DragValue::new(&mut mw).range(0.0..=1e8).speed(1.).suffix(" g/mol"));
                    data.avg_mw = on.then_some(mw);
                });
                let n = contents(&self.doc, &f).len();
                ui.small(format!("{n} atom{} inside the brackets", if n == 1 { "" } else { "s" }));
            });
        let old = bracket(&f).cloned().unwrap_or_default();
        if data != old || label != f.label {
            self.edit_figure(k, "Bracket Properties", |f| {
                set_data(f, data.clone());
                if !matches!(data.usage, Usage::Multiple(_)) && old.usage == data.usage {
                    f.label = label
                }
            });
        }
        if !open {
            self.query_search.dialogs.bracket = None
        }
    }
    fn mw_window(&mut self, ctx: &egui::Context) {
        let Some((k, mut text)) = self.query_search.dialogs.mw.clone() else { return };
        if !self.doc.figures.get(k).is_some_and(|f| f.kind.paired()) {
            self.query_search.dialogs.mw = None;
            return;
        }
        let mut open = true;
        let mut done = None;
        egui::Window::new("Define Average Molecular Weight")
            .open(&mut open)
            .collapsible(false)
            .resizable(false)
            .show(ctx, |ui| {
                ui.label("Average molecular weight of the bracketed contents (g/mol)");
                let r = ui.add(egui::TextEdit::singleline(&mut text).desired_width(120.));
                let enter = r.lost_focus() && ui.input(|i| i.key_pressed(egui::Key::Enter));
                ui.horizontal(|ui| {
                    if ui.button("OK").clicked() || enter {
                        done = Some(true)
                    }
                    if ui.button("Remove").clicked() {
                        done = Some(false)
                    }
                });
            });
        match done {
            Some(true) => match text.trim().parse::<f64>() {
                Ok(m) if m.is_finite() && (0. ..1e9).contains(&m) => {
                    self.edit_figure(k, "Average Molecular Weight", |f| {
                        let mut b = bracket(f).cloned().unwrap_or_default();
                        b.avg_mw = Some(m);
                        set_data(f, b)
                    });
                    self.query_search.dialogs.mw = None
                }
                _ => self.status = "Enter a molecular weight of zero or more".into(),
            },
            Some(false) => {
                self.edit_figure(k, "Average Molecular Weight", |f| {
                    let mut b = bracket(f).cloned().unwrap_or_default();
                    b.avg_mw = None;
                    set_data(f, b)
                });
                self.query_search.dialogs.mw = None
            }
            None if open => self.query_search.dialogs.mw = Some((k, text)),
            None => self.query_search.dialogs.mw = None,
        }
    }
    fn rlogic_window(&mut self, ctx: &egui::Context) {
        if !self.query_search.dialogs.rlogic {
            return;
        }
        let mut open = true;
        let mut d = self.doc.clone();
        let numbers: Vec<u16> = d.figures.iter().filter_map(|f| alt_group(f).map(|g| g.number)).collect();
        egui::Window::new("R-Logic")
            .open(&mut open)
            .collapsible(false)
            .resizable(false)
            .show(ctx, |ui| {
                if numbers.is_empty() {
                    ui.label("Draw an alternative group box (R1, R2…) first.");
                    return;
                }
                egui::Grid::new("rlogic").striped(true).show(ui, |ui| {
                    ui.strong("R-group");
                    ui.strong("Occurrence");
                    ui.strong("If present, then");
                    ui.strong("Rest H");
                    ui.end_row();
                    for f in d.figures.iter_mut() {
                        let Some(Semantic::AltGroup(g)) = f.semantic.as_deref_mut() else { continue };
                        ui.label(format!("R{}", g.number));
                        ui.add(egui::TextEdit::singleline(&mut g.occurrence).desired_width(60.).char_limit(32));
                        egui::ComboBox::from_id_salt(("rl-if", g.number))
                            .selected_text(if g.if_then == 0 { "—".to_string() } else { format!("R{}", g.if_then) })
                            .show_ui(ui, |ui| {
                                ui.selectable_value(&mut g.if_then, 0, "—");
                                for &n in numbers.iter().filter(|&&n| n != g.number) {
                                    ui.selectable_value(&mut g.if_then, n, format!("R{n}"));
                                }
                            });
                        ui.checkbox(&mut g.rest_h, "");
                        ui.end_row();
                    }
                });
                ui.small("Occurrence: a count or range such as >0, 1, 1-3 or 2,4.");
            });
        let ok = d.figures.iter().all(|f| alt_group(f).is_none_or(|g| valid_occurrence(&g.occurrence)));
        if d != self.doc && ok {
            self.cmds.action = Some("R-Logic".into());
            self.change(d)
        }
        if !open {
            self.query_search.dialogs.rlogic = false
        }
    }
}
/// Occurrence syntax of R-Logic: comma-separated `n`, `n-m`, `>n`, `<n`, `>=n`.
pub fn valid_occurrence(s: &str) -> bool {
    let s = s.trim();
    !s.is_empty()
        && s.split(',').all(|part| {
            let p = part.trim();
            let p = p.strip_prefix(">=").or_else(|| p.strip_prefix("<=")).or_else(|| p.strip_prefix('>')).or_else(|| p.strip_prefix('<')).unwrap_or(p);
            let mut it = p.splitn(2, '-');
            it.all(|x| x.trim().parse::<u16>().is_ok())
        })
}
