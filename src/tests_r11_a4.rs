//! R11-4: attribute-level resave differ.
//!
//! `diff` pairs every element of a ChemDraw document with the element of
//! Bondpaper's resave that stands for it, then compares every attribute by
//! meaning, not spelling:
//!
//! - Pairing: drawn objects by kind and geometry (nodes, captions, shapes,
//!   curves, arrows, pictures; inside a label node only that node's own
//!   expanded structure), bonds by their paired ends, containers
//!   (fragments, groups, pages, schemes, steps, brackets, properties) by
//!   the paired objects inside them or referred to by id, and the rest
//!   (object tags, annotations, `represent`, table cells, plasmid and gel
//!   parts) by kind, key attribute and order inside their paired parent.
//! - Values: numbers within 0.01; colour indices through the colour table
//!   (0 black, 1 white, 2.. the table); font ids through the font table;
//!   id lists through the pairing (ordered where order means something);
//!   a missing attribute takes the value an ancestor gives it, the
//!   document's caption or label default, or ChemDraw's documented
//!   default ([`DEFAULTS`]); `Z` by drawing order, not by number; a bond
//!   paired with swapped ends swaps Begin/End values.
//! - Text: the runs of a `<t>` are compared as its text (`#text`) and as
//!   per-character style runs (`#runs`: font name, size, face, colour), so
//!   split or merged runs are not differences.
//!
//! The gated corpus test runs it over every CDXML ChemDraw installs,
//! through Bondpaper's CDXML and through its CDX, and fails on any
//! difference outside [`ALLOWED`] (proved pure encoding) and [`OTHERS`]
//! (areas owned by other round-11 packages). `R11A4_REPORT=<file>` writes
//! the per-(element, attribute) table; nothing is copied from the
//! installed files.
use crate::tests_r9_r::{chemdraw_dir, nums, parse, walk};
use roxmltree::{Document, Node, NodeId};
use std::collections::{BTreeMap, BTreeSet, HashMap, HashSet};

type N<'a> = Node<'a, 'a>;
/// A grid cell of the geometry pairing: kind and rounded position.
type Cell = (String, i64, i64);
/// A row of the table: files, objects and examples.
type Row = (BTreeSet<String>, usize, Vec<String>);

/// Elements paired by kind and geometry.
fn geometry(n: N) -> Option<Vec<f64>> {
    let v = match n.tag_name().name() {
        "n" | "t" | "plasmidmap" => nums(n.attribute("p")?),
        "arrow" => [nums(n.attribute("Tail3D")?), nums(n.attribute("Head3D")?)].concat(),
        "curve" => nums(n.attribute("CurvePoints")?),
        "graphic" | "bioshape" | "embeddedobject" | "table" | "gepplate" | "tlcplate" | "spectrum" => nums(n.attribute("BoundingBox")?),
        _ => return None,
    };
    (v.len() >= 2).then_some(v)
}

/// Elements never compared on their own: tables resolved through the
/// references, and text runs (compared as their `<t>`'s `#text`/`#runs`).
fn skipped(tag: &str) -> bool {
    matches!(tag, "colortable" | "fonttable" | "color" | "font" | "s")
}

/// Attributes naming other objects by id; `true` when their order means
/// something.
fn id_list(name: &str) -> Option<bool> {
    match name {
        "BondOrdering" | "BondCircularOrdering" | "ConnectionOrder" | "Attachments" | "ReactionStepAtomMap" | "ReactionStepAtomMapManual" | "ReactionStepAtomMapAuto" => Some(true),
        "B" | "E" | "CrossingBonds" | "SupersededBy" | "ArrowSource" | "ArrowTarget" | "BasisObjects" | "BracketedObjectIDs" | "GraphicID" | "BondID" | "InnerAtomID" | "object" | "ChemicalPropertyDisplayID"
        | "ReactionStepArrows" | "ReactionStepReactants" | "ReactionStepProducts" | "ReactionStepPlusses" | "ReactionStepObjectsAboveArrow" | "ReactionStepObjectsBelowArrow" | "ReactionStepObjectsBetweenArrowheads"
        | "ExternalConnectionNum" => Some(false),
        _ => None,
    }
}
fn is_colour(name: &str) -> bool {
    matches!(name, "color" | "bgcolor" | "highlightColor" | "FillColor")
}
fn is_font(name: &str) -> bool {
    matches!(name, "font" | "LabelFont" | "CaptionFont")
}
/// Attributes that describe an object, not a style its children inherit.
fn own_only(name: &str) -> bool {
    matches!(name, "id" | "Z" | "p" | "xyz" | "BoundingBox" | "Name" | "Warning" | "IgnoreWarnings" | "Visible" | "BoundsInParent" | "Integral" | "SupersededBy" | "NeedsClean")
        || id_list(name).is_some()
}

/// ChemDraw's value of an attribute that is absent and not inherited
/// (CDXML reference defaults).
pub(crate) const DEFAULTS: &[(&str, &str, &str)] = &[
    ("n", "NodeType", "Element"),
    ("n", "Element", "6"),
    ("n", "Charge", "0"),
    ("n", "Isotope", "0"),
    ("n", "Radical", "None"),
    ("b", "Order", "1"),
    ("b", "Display", "Solid"),
    ("b", "Display2", "Solid"),
    ("*", "ArrowheadHead", "None"),
    ("*", "ArrowheadTail", "None"),
    ("*", "CaptionFace", "0"),
    ("*", "CaptionLineHeight", "auto"),
    ("*", "LabelLineHeight", "auto"),
    ("*", "IgnoreWarnings", "no"),
    ("*", "color", "0"),
    ("*", "bgcolor", "1"),
];

/// Differences proved to be pure encoding (same display, same chemistry),
/// as (kind, attribute, reason). A kind matches its last path parts
/// (`group` matches `page/group`); `cdx:` limits it to the CDX path.
pub(crate) const ALLOWED: &[(&str, &str, &str)] = &[
    // R12-4: the only private attribute a resave of an unchanged ChemDraw
    // document still adds. ChemDraw's own CDX stores the wrap width in
    // whole points (its CDX of Condensation has 107 for the CDXML's
    // 106.70), so the exact width cannot be said in ChemDraw's vocabulary.
    ("cdx:t", "BondpaperWordWrapWidth", "a caption's fractional wrap width, which CDX's whole-point WordWrapWidth cannot hold (R12-4)"),
    ("graphic", "#lost-superseded", "a legacy graphic kept for readers older than the arrow or bracket that supersedes it: ChemDraw draws the superseding object, which is kept"),
    ("fragment", "BoundingBox", "a container's bounds: derived from its members, recomputed by ChemDraw"),
    ("group", "BoundingBox", "a container's bounds: derived from its members, recomputed by ChemDraw"),
    ("n/t", "BoundingBox", "a label's text bounds: derived from its text and font, recomputed by ChemDraw"),
    ("cdx:t", "WordWrapWidth", "CDX stores the wrap width as a whole number of points (INT16); the CDXML path keeps the decimals"),
];

/// Areas other round-11 packages own: reported, not failed here. (Review
/// R11: with every package merged, caption/label runs and text and the
/// chemical properties are gated here too, colours of runs included, which
/// R11-2's own comparator does not check.)
pub(crate) const OTHERS: &[(&str, &str, &str)] = &[
    ("DocumentProperties", "*", "R11-3: document properties"),
    ("Property", "*", "R11-3: document properties"),
];

/// Open differences not fixed in R11-4, each with the most objects it may
/// show (summed over both paths): the test fails when one grows or a new
/// one appears.
pub(crate) const KNOWN: &[(&str, &str, usize, &str)] = &[
    // (R12-3 emptied it: plasmid regions and gel plates keep ChemDraw's
    // derived bounds and axes while unchanged, `crate::kept_geometry`.)
];

struct Side<'a> {
    colours: Vec<[u8; 3]>,
    fonts: HashMap<&'a str, String>,
    by_id: HashMap<&'a str, N<'a>>,
}
impl<'a> Side<'a> {
    fn new(d: &'a Document<'a>) -> Self {
        let root = d.root_element();
        let fonts = root
            .descendants()
            .filter(|n| n.has_tag_name("font"))
            .filter_map(|n| Some((n.attribute("id")?, n.attribute("name")?.to_ascii_lowercase())))
            .collect();
        let mut by_id = HashMap::new();
        for n in root.descendants().filter(|n| n.is_element() && !skipped(n.tag_name().name())) {
            if let Some(i) = n.attribute("id") {
                by_id.entry(i).or_insert(n);
            }
        }
        Self { colours: crate::captions::palette(root), fonts, by_id }
    }
    fn colour(&self, v: &str) -> String {
        match v.trim().parse::<usize>() {
            Ok(0) => "000000".into(),
            Ok(1) => "ffffff".into(),
            Ok(i) => self.colours.get(i - 2).map_or(format!("?{i}"), |c| format!("{:02x}{:02x}{:02x}", c[0], c[1], c[2])),
            Err(_) => v.to_string(),
        }
    }
    fn font(&self, v: &str) -> String {
        self.fonts.get(v.trim()).cloned().unwrap_or_else(|| format!("?{v}"))
    }
    /// The object that supersedes `n` (a legacy graphic ChemDraw keeps
    /// beside the arrow or bracket that replaced it), else `n`.
    fn superseding(&self, n: N<'a>) -> N<'a> {
        n.attribute("SupersededBy").and_then(|i| self.by_id.get(i)).copied().unwrap_or(n)
    }
    /// The value `name` has on `n`: its own, an ancestor's, the
    /// document's caption/label default, or ChemDraw's default.
    fn value(&self, n: N<'a>, name: &str) -> Option<String> {
        if let Some(v) = n.attribute(name) {
            return Some(v.to_string());
        }
        // A node's 3D position without z is its 2D position.
        if name == "xyz" {
            return n.attribute("p").map(|p| format!("{p} 0"));
        }
        let tag = n.tag_name().name();
        // A shape filled without a bgcolor is filled with its own colour
        // (`figure_xml::pen_from`, R8-V).
        if name == "bgcolor" && matches!(tag, "graphic" | "curve" | "arrow" | "bioshape") {
            return self.value(n, "color");
        }
        let label = n.parent_element().is_some_and(|p| p.has_tag_name("n"));
        if !own_only(name) {
            for a in n.ancestors().skip(1).filter(|a| a.is_element()) {
                if let Some(v) = a.attribute(name) {
                    return Some(v.to_string());
                }
                if tag == "t" {
                    let alias = match (name, label) {
                        ("LineHeight", false) => "CaptionLineHeight",
                        ("LineHeight", true) => "LabelLineHeight",
                        ("Justification", false) => "CaptionJustification",
                        ("Justification", true) => "LabelJustification",
                        _ => "",
                    };
                    if let Some(v) = a.attribute(alias).filter(|_| !alias.is_empty()) {
                        return Some(v.to_string());
                    }
                }
            }
        }
        if tag == "t" && name == "LineHeight" {
            return Some("auto".into());
        }
        DEFAULTS.iter().find(|d| (d.0 == tag || d.0 == "*") && d.1 == name).map(|d| d.2.to_string())
    }
    /// How a caption or label is justified: its own `Justification` (for
    /// a label `LabelJustification`), else the style it inherits.
    fn justification(&self, t: N<'a>) -> String {
        let own = if label(t) { ["LabelJustification", "Justification"] } else { ["Justification", "CaptionJustification"] };
        let inherited = if label(t) { "LabelJustification" } else { "CaptionJustification" };
        own.iter()
            .find_map(|k| t.attribute(*k))
            .map(str::to_string)
            .or_else(|| t.ancestors().skip(1).find_map(|a| a.attribute(inherited)).map(str::to_string))
            .unwrap_or_else(|| if label(t) { "Auto" } else { "Left" }.into())
    }
    /// Text and per-character style runs of a caption or label.
    fn runs(&self, t: N<'a>) -> (String, String) {
        let label = t.parent_element().is_some_and(|p| p.has_tag_name("n"));
        let (fk, sk) = if label { ("LabelFont", "LabelSize") } else { ("CaptionFont", "CaptionSize") };
        let mut text = String::new();
        let mut runs: Vec<(String, usize)> = vec![];
        for s in t.children().filter(|s| s.has_tag_name("s")) {
            let txt: String = s.children().filter_map(|c| c.text()).collect();
            let font = s.attribute("font").map(|v| self.font(v)).or_else(|| self.value(t, fk).map(|v| self.font(&v))).unwrap_or_default();
            let size = s.attribute("size").map(str::to_string).or_else(|| self.value(t, sk)).unwrap_or_default();
            let size = size.parse::<f64>().map_or(size, |x| format!("{:.2}", x));
            // A run without a face is plain: ChemDraw writes face="96" on
            // every interpreted label run even where LabelFace is 96, and
            // leaves it out on the plain runs of labels it cannot interpret
            // ("2. NaOH"), so `face` is not inherited (as R11-2 compares).
            let face = s.attribute("face").map(str::to_string).unwrap_or_else(|| "0".into());
            let colour = self.colour(&s.attribute("color").map(str::to_string).or_else(|| self.value(t, "color")).unwrap_or_else(|| "0".into()));
            let sig = format!("{font}/{size}/{face}/{colour}");
            let k = txt.chars().count();
            text += &txt;
            if k == 0 {
                continue;
            }
            match runs.last_mut() {
                Some(r) if r.0 == sig => r.1 += k,
                _ => runs.push((sig, k)),
            }
        }
        (text, runs.iter().map(|(s, k)| format!("{k}:{s}")).collect::<Vec<_>>().join(" "))
    }
}

/// Pairs of elements, original to resave.
#[derive(Default)]
struct Pairing {
    ab: HashMap<NodeId, NodeId>,
    used: HashSet<NodeId>,
    swapped: HashSet<NodeId>,
}
impl Pairing {
    fn pair(&mut self, a: N, b: N) -> bool {
        if self.ab.contains_key(&a.id()) || self.used.contains(&b.id()) {
            return false;
        }
        self.ab.insert(a.id(), b.id());
        self.used.insert(b.id());
        true
    }
}

/// A node's label (not a caption).
fn label(t: N) -> bool {
    t.has_tag_name("t") && t.parent_element().is_some_and(|p| p.has_tag_name("n"))
}

/// The nearest strict `n` ancestor: the label node whose expanded
/// structure holds this element.
fn scope(n: N) -> Option<NodeId> {
    n.ancestors().skip(1).find(|a| a.has_tag_name("n")).map(|a| a.id())
}

fn in_scope<'a>(d: &'a Document<'a>, s: Option<NodeId>) -> Vec<N<'a>> {
    let top: N<'a> = match s {
        Some(id) => d.get_node(id).unwrap(),
        None => d.root_element(),
    };
    top.descendants().skip(1).filter(|n| n.is_element() && scope(*n) == s).collect()
}

fn pair_geometry<'a>(pairs: &mut Pairing, a: &[N<'a>], b: &[N<'a>]) {
    let mut grid: HashMap<Cell, Vec<(Vec<f64>, N<'a>)>> = HashMap::new();
    for n in b {
        if let Some(g) = geometry(*n) {
            grid.entry((n.tag_name().name().to_string(), g[0].round() as i64, g[1].round() as i64)).or_default().push((g, *n))
        }
    }
    let mut left = vec![];
    for n in a {
        let Some(g) = geometry(*n) else { continue };
        let tag = n.tag_name().name().to_string();
        let (x, y) = (g[0].round() as i64, g[1].round() as i64);
        // Among objects in the same place, the one most alike.
        let mut found: Option<(usize, N<'a>)> = None;
        for dx in -1..=1 {
            for dy in -1..=1 {
                for (h, m) in grid.get(&(tag.clone(), x + dx, y + dy)).into_iter().flatten() {
                    if h.len() == g.len() && h.iter().zip(&g).all(|(p, q)| (p - q).abs() <= 0.011) && !pairs.used.contains(&m.id()) {
                        let alike = n.attributes().filter(|a| !matches!(a.name(), "id" | "Z") && m.attribute(a.name()) == Some(a.value())).count();
                        if found.is_none_or(|f| alike > f.0) {
                            found = Some((alike, *m))
                        }
                    }
                }
            }
        }
        let found = found.map(|f| f.1);
        match found {
            Some(m) => {
                pairs.pair(*n, m);
            }
            None => left.push((*n, g)),
        }
    }
    // Moved objects: the nearest unpaired one of the same kind within 3 pt.
    for (n, g) in left {
        let mut best: Option<(f64, N<'a>)> = None;
        for m in b.iter().filter(|m| m.tag_name() == n.tag_name() && !pairs.used.contains(&m.id())) {
            let Some(h) = geometry(*m) else { continue };
            let d = (h[0] - g[0]).hypot(h[1] - g[1]);
            if d < 3. && best.is_none_or(|b| d < b.0) {
                best = Some((d, *m))
            }
        }
        if let Some((_, m)) = best {
            pairs.pair(n, m);
        }
    }
}

fn pair_bonds<'a>(pairs: &mut Pairing, sa: &Side<'a>, sb: &Side<'a>, a: &[N<'a>], b: &[N<'a>]) {
    // (R15-2: two bonds between the same two nodes, a second link between
    // residues, pair in file order.)
    let mut ends: HashMap<(NodeId, NodeId), Vec<N<'a>>> = HashMap::new();
    for m in b.iter().filter(|m| m.has_tag_name("b")) {
        if let (Some(x), Some(y)) = (m.attribute("B").and_then(|v| sb.by_id.get(v)), m.attribute("E").and_then(|v| sb.by_id.get(v))) {
            ends.entry((x.id(), y.id())).or_default().push(*m);
        }
    }
    for n in a.iter().filter(|m| m.has_tag_name("b")) {
        let (Some(x), Some(y)) = (n.attribute("B").and_then(|v| sa.by_id.get(v)), n.attribute("E").and_then(|v| sa.by_id.get(v))) else { continue };
        let (Some(px), Some(py)) = (pairs.ab.get(&x.id()).copied(), pairs.ab.get(&y.id()).copied()) else { continue };
        let same = ends.get(&(px, py)).into_iter().flatten().map(|m| (*m, false));
        let swapped = ends.get(&(py, px)).into_iter().flatten().map(|m| (*m, true));
        for (m, swap) in same.chain(swapped).collect::<Vec<_>>() {
            if pairs.pair(*n, m) {
                if swap {
                    pairs.swapped.insert(n.id());
                }
                break;
            }
        }
    }
}

fn refs<'a>(s: &Side<'a>, n: N<'a>) -> Vec<N<'a>> {
    n.attributes().filter(|a| id_list(a.name()).is_some() && !matches!(a.name(), "B" | "E")).flat_map(|a| a.value().split_whitespace().filter_map(|i| s.by_id.get(i).copied())).collect()
}

/// Containers by the paired objects inside them or named by them,
/// deepest first.
fn pair_containers<'a>(pairs: &mut Pairing, da: &'a Document<'a>, db: &'a Document<'a>, sa: &Side<'a>, sb: &Side<'a>) {
    let mut todo: Vec<N<'a>> =
        da.root_element().descendants().filter(|n| n.is_element() && !skipped(n.tag_name().name()) && n.parent_element().is_some() && !pairs.ab.contains_key(&n.id())).collect();
    todo.sort_by_key(|n| std::cmp::Reverse(n.ancestors().count()));
    // B elements naming a target, by target.
    let mut named: HashMap<NodeId, Vec<N<'a>>> = HashMap::new();
    for m in db.root_element().descendants().filter(|n| n.is_element()) {
        for r in refs(sb, m) {
            named.entry(r.id()).or_default().push(m)
        }
    }
    for n in todo {
        let tag = n.tag_name().name();
        let mut score: HashMap<NodeId, usize> = HashMap::new();
        let members = n.descendants().skip(1).filter(|c| c.is_element()).chain(refs(sa, n));
        for m in members {
            let Some(pb) = pairs.ab.get(&m.id()).copied() else { continue };
            let pb = db.get_node(pb).unwrap();
            for anc in pb.ancestors().skip(1).filter(|x| x.tag_name().name() == tag) {
                *score.entry(anc.id()).or_default() += 1
            }
            for x in named.get(&pb.id()).into_iter().flatten().filter(|x| x.tag_name().name() == tag) {
                *score.entry(x.id()).or_default() += 1
            }
        }
        // Most shared members; among equals the smallest (an inner fragment
        // before the fragment around its label node).
        let size = |k: NodeId| db.get_node(k).unwrap().descendants().count();
        let best = score.into_iter().filter(|(k, _)| !pairs.used.contains(k)).max_by_key(|(k, v)| (*v, std::cmp::Reverse(size(*k)), std::cmp::Reverse(db.get_node(*k).unwrap().range().start)));
        if let Some((k, _)) = best {
            pairs.pair(n, db.get_node(k).unwrap());
        }
    }
}

/// The attribute that tells same-kind siblings apart.
fn sibling_key(n: N) -> String {
    let k = match n.tag_name().name() {
        "objecttag" => n.attribute("Name"),
        "annotation" => n.attribute("Keyword"),
        "represent" => n.attribute("attribute"),
        "border" => n.attribute("Side"),
        "chemicalproperty" => n.attribute("ChemicalPropertyType"),
        _ => None,
    };
    format!("{}:{}", n.tag_name().name(), k.unwrap_or(""))
}

fn pair_children<'a>(pairs: &mut Pairing, da: &'a Document<'a>, db: &'a Document<'a>) {
    for a in da.root_element().descendants().filter(|n| n.is_element()) {
        let Some(b) = pairs.ab.get(&a.id()).copied() else { continue };
        let b = db.get_node(b).unwrap();
        let mut avail: Vec<N<'a>> = b.children().filter(|c| c.is_element() && !pairs.used.contains(&c.id())).collect();
        let kids: Vec<N<'a>> = a.children().filter(|c| c.is_element() && !skipped(c.tag_name().name()) && !pairs.ab.contains_key(&c.id())).collect();
        for c in kids {
            let k = sibling_key(c);
            if let Some(i) = avail.iter().position(|x| sibling_key(*x) == k) {
                let m = avail.remove(i);
                pairs.pair(c, m);
            }
        }
    }
}

fn pair_all<'a>(da: &'a Document<'a>, db: &'a Document<'a>, sa: &Side<'a>, sb: &Side<'a>) -> Pairing {
    let mut pairs = Pairing::default();
    pairs.pair(da.root_element(), db.root_element());
    let mut scopes: Vec<(Option<NodeId>, Option<NodeId>)> = vec![(None, None)];
    while let Some((x, y)) = scopes.pop() {
        let (a, b) = (in_scope(da, x), in_scope(db, y));
        pair_geometry(&mut pairs, &a, &b);
        pair_bonds(&mut pairs, sa, sb, &a, &b);
        for n in a.iter().filter(|n| n.has_tag_name("n") && n.descendants().skip(1).any(|c| c.has_tag_name("n"))) {
            if let Some(m) = pairs.ab.get(&n.id()) {
                scopes.push((Some(n.id()), Some(*m)))
            }
        }
    }
    pair_containers(&mut pairs, da, db, sa, sb);
    pair_children(&mut pairs, da, db);
    pairs
}

/// An element's id, or its byte offset.
fn whereis(n: N) -> String {
    n.attribute("id").map_or_else(|| format!("@{}", n.range().start), str::to_string)
}

/// Kind of an element for the report: parent/tag, `inner:` inside a
/// label's expanded structure.
fn kind(n: N) -> String {
    let p = n.parent_element().map_or("", |p| p.tag_name().name());
    let inner = n.ancestors().skip(1).any(|a| a.has_tag_name("fragment") && a.parent_element().is_some_and(|p| p.has_tag_name("n")));
    format!("{}{p}/{}", if inner { "inner:" } else { "" }, n.tag_name().name())
}

fn same_number_lists(a: &str, b: &str) -> bool {
    let (x, y) = (nums(a), nums(b));
    !x.is_empty()
        && x.len() == a.split_whitespace().count()
        && x.len() == y.len()
        && y.len() == b.split_whitespace().count()
        && x.iter().zip(&y).all(|(p, q)| (p - q).abs() <= 0.011 + 1e-6 * p.abs().max(q.abs()))
}

/// One difference: kind, attribute, original value, resave value.
#[derive(Debug, Clone)]
pub(crate) struct Diff {
    pub kind: String,
    pub attr: String,
    pub a: String,
    pub b: String,
    /// Where: original id (or byte offset) -> resave id.
    pub at: String,
}

fn swap_ends(v: &str) -> String {
    if let Some(x) = v.strip_suffix("Begin") {
        format!("{x}End")
    } else if let Some(x) = v.strip_suffix("End") {
        format!("{x}Begin")
    } else {
        v.to_string()
    }
}

fn compare_pair<'a>(out: &mut Vec<Diff>, pairs: &Pairing, ida: &HashMap<NodeId, String>, sa: &Side<'a>, sb: &Side<'a>, a: N<'a>, b: N<'a>) {
    let k = kind(a);
    let at = format!("{}->{}", whereis(a), whereis(b));
    let swapped = pairs.swapped.contains(&a.id());
    let rename = |n: &str| -> String {
        if !swapped {
            return n.to_string();
        }
        match n {
            "BeginAttach" => "EndAttach".into(),
            "EndAttach" => "BeginAttach".into(),
            "B" => "E".into(),
            "E" => "B".into(),
            _ => n.to_string(),
        }
    };
    let mut names: BTreeSet<String> = a.attributes().map(|x| x.name().to_string()).collect();
    names.extend(b.attributes().map(|x| rename(x.name())));
    for name in names {
        if matches!(name.as_str(), "id" | "Z") || a.has_tag_name("t") && matches!(name.as_str(), "Justification" | "CaptionJustification") || label(a) && name == "LabelJustification" {
            continue;
        }
        let va = sa.value(a, &name);
        let bname = rename(&name);
        let vb = sb.value(b, &bname);
        let mut va2 = va.clone();
        if swapped && matches!(name.as_str(), "Display" | "Display2") {
            va2 = va2.map(|v| swap_ends(&v))
        }
        let equal = match (&va2, &vb) {
            (None, None) => true,
            (Some(x), Some(y)) if x == y => true,
            (Some(x), Some(y)) => {
                if is_colour(&name) {
                    sa.colour(x) == sb.colour(y)
                } else if is_font(&name) {
                    sa.font(x) == sb.font(y)
                } else if let Some(ordered) = id_list(&name) {
                    let map = |s: &str| -> Vec<String> {
                        s.split_whitespace()
                            .map(|i| match sa.by_id.get(i).map(|n| sa.superseding(*n)) {
                                _ if i == "0" => "0".to_string(),
                                Some(n) => pairs.ab.get(&n.id()).and_then(|m| ida.get(m)).cloned().unwrap_or_else(|| "?".into()),
                                None => format!("?{i}"),
                            })
                            .collect()
                    };
                    let mut p = map(x);
                    let mut q: Vec<String> = y.split_whitespace().map(str::to_string).collect();
                    if !ordered {
                        p.sort();
                        q.sort();
                    }
                    p == q
                } else if name == "OvalType" {
                    // No flags is a plain oval.
                    let plain = |v: &str| if v.trim().is_empty() { "Plain".to_string() } else { v.to_string() };
                    plain(x) == plain(y)
                } else {
                    x.eq_ignore_ascii_case(y) || same_number_lists(x, y)
                }
            }
            _ => false,
        };
        if !equal {
            let show = |v: Option<String>, s: &Side<'a>| match v {
                Some(v) if is_colour(&name) => format!("{v}={}", s.colour(&v)),
                Some(v) if is_font(&name) => format!("{v}={}", s.font(&v)),
                Some(v) => v,
                None => "-".into(),
            };
            out.push(Diff { kind: k.clone(), a: show(va, sa), b: show(vb, sb), attr: name, at: at.clone() })
        }
    }
    if a.has_tag_name("t") {
        let (x, y) = (sa.justification(a), sb.justification(b));
        if x != y {
            out.push(Diff { kind: k.clone(), attr: "#justification".into(), a: x, b: y, at: at.clone() })
        }
        let (ta, ra) = sa.runs(a);
        let (tb, rb) = sb.runs(b);
        if ta != tb {
            out.push(Diff { kind: k.clone(), attr: "#text".into(), a: ta, b: tb, at: at.clone() })
        } else if ra != rb {
            out.push(Diff { kind: k.clone(), attr: "#runs".into(), a: ra, b: rb, at })
        }
    }
}

/// Elements whose drawing order is out of step with the original's: the
/// paired objects with `Z` on both sides, sorted by the original's `Z`,
/// outside the longest run the resave keeps in order.
fn z_order<'a>(pairs: &Pairing, da: &'a Document<'a>, db: &'a Document<'a>) -> Vec<N<'a>> {
    // Z counts within a page: a table cell's page has its own.
    let mut pages: HashMap<NodeId, Vec<(f64, f64, N<'a>)>> = HashMap::new();
    // Only what is drawn: a label's expanded structure is hidden, and a
    // group or fragment draws nothing of its own (its members have their
    // own Z).
    for a in da.root_element().descendants().filter(|n| n.is_element() && scope(*n).is_none() && !matches!(n.tag_name().name(), "group" | "fragment")) {
        let Some(b) = pairs.ab.get(&a.id()).map(|b| db.get_node(*b).unwrap()) else { continue };
        if let (Some(x), Some(y)) = (a.attribute("Z").and_then(|z| z.parse().ok()), b.attribute("Z").and_then(|z| z.parse().ok())) {
            let page = a.ancestors().find(|p| p.has_tag_name("page")).map_or(da.root().id(), |p| p.id());
            pages.entry(page).or_default().push((x, y, a))
        }
    }
    let mut out = vec![];
    for (_, v) in pages {
        out.extend(out_of_order(v))
    }
    out.sort_by_key(|n| n.range().start);
    out
}

/// The objects of `v` (Z in the original, Z in the resave, object) not on
/// a longest run whose resave order follows the original's.
fn out_of_order(mut v: Vec<(f64, f64, N)>) -> Vec<N> {
    v.sort_by(|p, q| p.0.total_cmp(&q.0));
    // Longest strictly increasing subsequence of the resave's Z.
    let n = v.len();
    let mut tails: Vec<usize> = vec![];
    let mut prev = vec![usize::MAX; n];
    for i in 0..n {
        let pos = tails.partition_point(|&j| v[j].1 < v[i].1);
        if pos > 0 {
            prev[i] = tails[pos - 1]
        }
        if pos == tails.len() {
            tails.push(i)
        } else {
            tails[pos] = i
        }
    }
    let mut keep = vec![false; n];
    let mut i = tails.last().copied().unwrap_or(usize::MAX);
    while i != usize::MAX {
        keep[i] = true;
        i = prev[i];
    }
    v.into_iter().zip(keep).filter(|(_, k)| !k).map(|(x, _)| x.2).collect()
}

/// Every difference of `out` (Bondpaper's resave) from `orig`.
pub(crate) fn diff(orig: &str, out: &str) -> Vec<Diff> {
    let (da, db) = (parse(orig), parse(out));
    let (sa, sb) = (Side::new(&da), Side::new(&db));
    let pairs = pair_all(&da, &db, &sa, &sb);
    let ida: HashMap<NodeId, String> = db.root_element().descendants().filter_map(|n| Some((n.id(), n.attribute("id")?.to_string()))).collect();
    let mut v = vec![];
    for a in da.root_element().descendants().filter(|n| n.is_element() && !skipped(n.tag_name().name())) {
        match pairs.ab.get(&a.id()) {
            Some(b) => compare_pair(&mut v, &pairs, &ida, &sa, &sb, a, db.get_node(*b).unwrap()),
            // (A legacy graphic kept beside the arrow or bracket that
            // supersedes it, for readers older than that object.)
            None if a.attribute("SupersededBy").is_some() => v.push(Diff { kind: kind(a), attr: "#lost-superseded".into(), a: String::new(), b: "-".into(), at: whereis(a) }),
            None => v.push(Diff { kind: kind(a), attr: "#lost".into(), a: String::new(), b: "-".into(), at: whereis(a) }),
        }
    }
    for b in db.root_element().descendants().filter(|n| n.is_element() && !skipped(n.tag_name().name()) && !pairs.used.contains(&n.id())) {
        v.push(Diff { kind: kind(b), attr: "#extra".into(), a: "-".into(), b: String::new(), at: whereis(b) })
    }
    for a in z_order(&pairs, &da, &db) {
        v.push(Diff { kind: kind(a), attr: "#Z-order".into(), a: a.attribute("Z").unwrap_or("").into(), b: String::new(), at: whereis(a) })
    }
    v
}

fn listed(list: &[(&str, &str, &str)], d: &Diff) -> bool {
    list.iter().any(|(kind, attr, _)| matches(kind, attr, d))
}

/// Whether `d` is of kind `kind` (its last path parts; `cdx:` only on the
/// CDX path) and attribute `attr` (`prefix*` for a prefix).
fn matches(kind: &str, attr: &str, d: &Diff) -> bool {
    let k = d.kind.trim_start_matches("cdx:").trim_start_matches("inner:");
    let kind = match kind.strip_prefix("cdx:") {
        Some(rest) if d.kind.starts_with("cdx:") => rest,
        Some(_) => return false,
        None => kind,
    };
    (kind == "*" || k == kind || k.ends_with(&format!("/{kind}"))) && (attr == "*" || d.attr == attr || attr.strip_suffix('*').is_some_and(|p| d.attr.starts_with(p)))
}

/// The entry of [`KNOWN`] that covers `d`.
fn known(d: &Diff) -> Option<usize> {
    KNOWN.iter().position(|(kind, attr, _, _)| matches(kind, attr, d))
}

/// Per (kind, attribute): files and objects that differ, and examples.
#[derive(Default)]
pub(crate) struct Table {
    pub rows: BTreeMap<(String, String), Row>,
}
impl Table {
    pub fn add(&mut self, file: &str, prefix: &str, diffs: &[Diff]) {
        for d in diffs {
            let r = self.rows.entry((format!("{prefix}{}", d.kind), d.attr.clone())).or_default();
            r.0.insert(file.to_string());
            r.1 += 1;
            if r.2.len() < 3 {
                let cut = |s: &str| s.chars().take(120).collect::<String>();
                r.2.push(format!("{file} [{}]: {} | {}", d.at, cut(&d.a), cut(&d.b)))
            }
        }
    }
    pub fn text(&self) -> String {
        let mut v: Vec<_> = self.rows.iter().collect();
        v.sort_by(|x, y| y.1 .0.len().cmp(&x.1 .0.len()).then(y.1 .1.cmp(&x.1 .1)).then(x.0.cmp(y.0)));
        let mut s = String::from("files\tobjects\tkind\tattribute\tclass\n");
        for ((k, a), (f, n, ex)) in v {
            let d = Diff { kind: k.clone(), attr: a.clone(), a: String::new(), b: String::new(), at: String::new() };
            let class = if listed(ALLOWED, &d) {
                "allowed"
            } else if listed(OTHERS, &d) {
                "other package"
            } else if known(&d).is_some() {
                "known"
            } else {
                "open"
            };
            s += &format!("{}\t{n}\t{k}\t{a}\t{class}\n", f.len());
            for e in ex {
                s += &format!("\t\t\t{e}\n");
            }
        }
        s
    }
    /// Rows neither allowed, owned by another package nor known, and
    /// known entries over their ceiling.
    pub fn open(&self) -> Vec<String> {
        let mut seen = vec![0; KNOWN.len()];
        let mut out = vec![];
        for ((k, a), (_, n, _)) in &self.rows {
            let d = Diff { kind: k.clone(), attr: a.clone(), a: String::new(), b: String::new(), at: String::new() };
            if listed(ALLOWED, &d) || listed(OTHERS, &d) {
                continue;
            }
            match known(&d) {
                Some(i) => seen[i] += n,
                None => out.push(format!("{k} {a}: {n}")),
            }
        }
        for (i, (k, a, most, _)) in KNOWN.iter().enumerate() {
            if seen[i] > *most {
                out.push(format!("{k} {a}: {} > {most}", seen[i]))
            }
        }
        out
    }
}

/// Every installed ChemDraw CDXML resaved through CDXML and through CDX,
/// diffed element by element and attribute by attribute (skipped without
/// ChemDraw). `R11A4_REPORT` writes the table; `R11A4_ONLY` limits the
/// files to names containing it.
#[test]
fn chemdraw_corpus_keeps_every_attribute() {
    let Some(dir) = chemdraw_dir() else { return };
    let mut files = vec![];
    walk(&dir, &mut files);
    files.sort();
    let only = std::env::var("R11A4_ONLY").ok();
    let mut table = Table::default();
    let mut n = 0;
    let mut dump = String::new();
    let mut add = |table: &mut Table, name: &str, prefix: &str, v: &[Diff]| {
        if std::env::var_os("R11A4_DUMP").is_some() {
            for d in v {
                dump += &format!("{name}\t{prefix}{}\t{}\t{}\t{}\t{}\n", d.kind, d.attr, d.at, d.a, d.b);
            }
        }
        table.add(name, prefix, v)
    };
    for p in &files {
        let name = p.strip_prefix(&dir).unwrap_or(p).to_string_lossy().replace('\\', "/");
        if only.as_ref().is_some_and(|o| !name.contains(o.as_str())) {
            continue;
        }
        let Ok(orig) = std::fs::read_to_string(p) else { continue };
        n += 1;
        match crate::tests_r9_r::resaves(&orig) {
            Ok((xml, back)) => {
                if let Some(out) = std::env::var_os("R11A4_OUT") {
                    let f = name.replace(['/', ' '], "_");
                    std::fs::write(std::path::Path::new(&out).join(&f), &xml).unwrap();
                    std::fs::write(std::path::Path::new(&out).join(f.replace(".cdxml", ".cdx.cdxml")), &back).unwrap();
                }
                add(&mut table, &name, "", &diff(&orig, &xml));
                add(&mut table, &name, "cdx:", &diff(&orig, &back));
            }
            Err(e) => table.add(&name, "", &[Diff { kind: "file".into(), attr: "#error".into(), a: e, b: String::new(), at: String::new() }]),
        }
    }
    if let Some(f) = std::env::var_os("R11A4_DUMP") {
        std::fs::write(f, &dump).unwrap();
    }
    let text = format!("{n} files\n{}", table.text());
    if let Some(out) = std::env::var_os("R11A4_REPORT") {
        std::fs::write(out, &text).unwrap();
    }
    let open = table.open();
    assert!(open.is_empty(), "{open:#?}\n{}", text.lines().take(80).collect::<Vec<_>>().join("\n"));
}

/// The allowlist stays short and every entry says why.
#[test]
fn allowlist_stays_small() {
    assert!(ALLOWED.len() <= 8, "{}", ALLOWED.len());
    assert!(KNOWN.is_empty(), "{}", KNOWN.len());
    for (k, a, why) in ALLOWED.iter().chain(OTHERS) {
        assert!(!k.is_empty() && !a.is_empty() && why.len() > 20, "{k} {a}");
    }
    // No entry hides chemistry or colour wholesale, nor Bondpaper's
    // private attributes (R12-4: each one is listed with its proof).
    for (k, a, _) in ALLOWED {
        assert!(*k != "*" && !a.ends_with('*'), "{k} {a}");
        assert!(!matches!(*a, "*" | "color" | "bgcolor" | "Element" | "Charge" | "Order" | "#text" | "#runs" | "#lost" | "#Z-order"), "{k} {a}");
    }
}

// ------------------------------------------------------------ fixtures
// Hand-written documents, one per fix: each resaves through CDXML and CDX
// with no difference the differ does not allow.

/// A ChemDraw-style document around `body` (its colour table, as
/// ChemDraw writes it, starts with white and black: colours 2 and 3; red,
/// blue and grey are 4, 5 and 6).
fn fixture(body: &str) -> String {
    format!(
        r#"<?xml version="1.0" encoding="UTF-8"?>
<CDXML BondLength="14.40" LabelFont="3" LabelSize="10" LabelFace="96" CaptionFont="3" CaptionSize="10">
<colortable><color r="1" g="1" b="1"/><color r="0" g="0" b="0"/><color r="1" g="0" b="0"/><color r="0" g="0" b="1"/><color r="0.53" g="0.53" b="0.53"/></colortable>
<fonttable><font id="3" charset="iso-8859-1" name="Arial"/></fonttable>
<page id="1" BoundingBox="0 0 540 720">{body}</page></CDXML>"#
    )
}

/// Differences of the resaves of `orig` (CDXML, then CDX) the differ
/// does not allow, as "path kind attribute: original | resave". (The
/// document and page settings a real ChemDraw file states and these
/// fixtures leave out are not compared.)
fn open_diffs(orig: &str) -> Vec<String> {
    let (xml, back) = crate::tests_r9_r::resaves(orig).unwrap();
    let mut out = vec![];
    for (path, text) in [("", &xml), ("cdx:", &back)] {
        for d in diff(orig, text) {
            if !listed(ALLOWED, &d) && !listed(OTHERS, &d) && d.kind != "/CDXML" && d.kind != "CDXML/page" {
                out.push(format!("{path}{} {}: {} | {}", d.kind, d.attr, d.a, d.b))
            }
        }
    }
    out
}

fn saved(orig: &str) -> String {
    crate::tests_r9_r::resaves(orig).unwrap().0
}

#[test]
fn black_objects_stay_black_and_white_ones_white() {
    // Black (0) and white (1) shapes, a black arrow and a black curve.
    let orig = fixture(
        r#"<graphic id="2" Z="1" BoundingBox="10 10 60 40" GraphicType="Rectangle" color="0"/><graphic id="3" Z="2" BoundingBox="70 10 120 40" GraphicType="Oval" OvalType="Plain" Center3D="95 25 0" MajorAxisEnd3D="120 25 0" MinorAxisEnd3D="95 40 0" color="1"/><arrow id="4" Z="3" BoundingBox="10 60 100 62" ArrowheadHead="Full" ArrowheadType="Solid" Head3D="100 61 0" Tail3D="10 61 0"/><curve id="5" Z="4" CurvePoints="10 100 20 90 40 90 50 100" color="0"/>"#,
    );
    assert_eq!(open_diffs(&orig), Vec::<String>::new());
    let x = saved(&orig);
    // No dark blue entry for Bondpaper's ink.
    assert!(!x.contains(r#"r="0.09"#), "{x}");
    let d = crate::model::Doc::parse(&orig, "cdxml").unwrap();
    assert!(d.figures.iter().any(|f| f.pen.rgb == [255, 255, 255]));
}

#[test]
fn an_unchanged_caption_keeps_chemdraws_text_settings_and_colour() {
    let orig = fixture(
        r#"<t id="2" Z="1" p="20 40" BoundingBox="20 31 80 42" color="4" InterpretChemically="no" LabelAlignment="Left" LabelJustification="Right" CaptionJustification="Left"><s font="3" size="10" color="4">Note</s></t>"#,
    );
    assert_eq!(open_diffs(&orig), Vec::<String>::new());
    let x = saved(&orig);
    assert!(x.contains(r#"InterpretChemically="no""#), "{x}");
}

#[test]
fn an_unchanged_label_keeps_its_layout_and_colour() {
    // A red "CH3" node label with ChemDraw's own justification.
    let orig = fixture(
        r#"<fragment id="2" Z="1"><n id="3" Z="2" p="50 50" NodeType="Fragment" color="4"><fragment id="4"><n id="5" p="50 50" Element="6" NumHydrogens="3"/><n id="6" p="40 50" NodeType="ExternalConnectionPoint"/><b id="7" B="6" E="5"/></fragment><t p="46.4 53.9" BoundingBox="46.4 46 66 56" LabelJustification="Left" LabelAlignment="Left" LineStarts="4"><s font="3" size="10" face="96" color="4">CH3</s></t></n><n id="8" Z="3" p="35.6 50"/><b id="9" Z="4" B="8" E="3"/></fragment>"#,
    );
    let open: Vec<String> = open_diffs(&orig).into_iter().filter(|d| !d.contains("#runs")).collect();
    assert_eq!(open, Vec::<String>::new());
    let x = saved(&orig);
    assert!(x.contains(r#"LabelAlignment="Left""#) && x.contains(r#"LineStarts="4""#), "{x}");
    // The label node's own colour.
    assert!(x.contains(r#"NodeType="Fragment" color="#) || x.split("<n ").any(|n| n.contains(r#"NodeType="Fragment""#) && n.split('>').next().is_some_and(|s| s.contains(" color="))), "{x}");
}

#[test]
fn curves_that_draw_nothing_are_kept() {
    // One anchor with its handles, and a curve without points, on the
    // page and in a group; and a DNA shape's own curves.
    let orig = fixture(
        r#"<curve id="2" Z="1" CurvePoints="10 10 10 10 10 10" color="4"/><group id="3" Z="2"><graphic id="4" Z="3" BoundingBox="10 50 60 80" GraphicType="Rectangle"/><curve id="5" Z="4" CurvePoints="30 60 30 60 30 60" ArrowheadType="Solid"/></group><bioshape id="6" Z="5" xyz="300 100 0" BioShapeType="DNA" MajorAxisEnd3D="340 100 0" MinorAxisEnd3D="300 100 0" DNAWaveHeight="8" DNAWaveLength="10" DNAWaveWidth="3" DNAWaveOffset="2" FillType="None" color="5"><curve id="7" color="4" ArrowheadType="Solid"/><curve id="8" ArrowheadType="Solid"/></bioshape>"#,
    );
    assert_eq!(open_diffs(&orig), Vec::<String>::new());
    let x = saved(&orig);
    assert_eq!(x.matches("<curve").count(), 4, "{x}");
    // Not reported as unread.
    assert!(crate::savefmt::unread_cdxml(&orig).is_none_or(|u| !u.contains("curve")));
}

#[test]
fn residue_tags_and_label_structures_keep_their_colours() {
    // A grey residue number and a blue expanded label.
    let orig = fixture(
        r#"<fragment id="2" Z="1"><n id="3" Z="2" p="50 50" NodeType="Fragment" color="5"><objecttag TagType="Unknown" Name="residueID"><t p="45 40" color="6"><s font="3" size="10" color="6">1</s></t></objecttag><fragment id="4"><n id="5" p="50 50" Element="8"><t p="46 54"><s font="3" size="10" face="96">O</s></t></n><n id="6" p="40 50" NodeType="ExternalConnectionPoint"/><b id="7" B="6" E="5"/></fragment><t p="46.4 53.9" BoundingBox="46.4 46 62 56" LabelJustification="Left"><s font="3" size="10" face="96" color="5">OH</s></t></n><n id="8" Z="3" p="35.6 50"/><b id="9" Z="4" B="8" E="3"/></fragment>"#,
    );
    let open: Vec<String> = open_diffs(&orig).into_iter().filter(|d| !d.contains("n/t #runs") || d.contains("inner:")).collect();
    assert_eq!(open, Vec::<String>::new());
}

#[test]
fn a_cdx_run_without_a_colour_takes_its_objects() {
    let xml = fixture(r#"<t id="2" Z="1" p="20 40" color="4"><s font="3" size="10">red</s></t>"#);
    let back = crate::cdx::to_cdxml(&crate::cdx::from_cdxml(&xml).unwrap()).unwrap();
    assert!(back.contains(r#"color="4">red"#), "{back}");
}

#[test]
fn reaction_numbering_left_to_chemdraw_is_not_set() {
    let orig = fixture(r#"<graphic id="2" Z="1" BoundingBox="10 10 60 40" GraphicType="Rectangle"/>"#);
    let x = saved(&orig);
    assert!(!x.contains(" RxnAutonumberStyle="), "{x}");
    // A file that sets it keeps it.
    let set = orig.replace("<CDXML ", r#"<CDXML RxnAutonumberStyle="Roman" RxnAutonumberFormat="(#)" "#);
    let x = saved(&set);
    assert!(x.contains(r#" RxnAutonumberStyle="Roman""#) && x.contains(r#"RxnAutonumberFormat="(#)""#), "{x}");
}

/// The differ itself: meaning, not spelling.
#[test]
fn the_differ_compares_by_meaning() {
    let a = r#"<CDXML LabelFont="3" CaptionFont="3"><colortable><color r="1" g="1" b="1"/><color r="0" g="0" b="0"/><color r="1" g="0" b="0"/></colortable><fonttable><font id="3" name="Arial"/></fonttable><page id="1"><t id="2" Z="1" p="20 40" color="4"><s font="3" size="10" color="4">ab</s></t><graphic id="3" Z="2" BoundingBox="1 2 3 4" GraphicType="Rectangle"/></page></CDXML>"#;
    // Other ids, a reordered colour table, split runs, inherited colour,
    // numbers within 0.01: no difference.
    let b = r#"<CDXML LabelFont="3" CaptionFont="3"><colortable><color r="1" g="1" b="1"/><color r="0" g="0" b="0"/><color r="0" g="0" b="1"/><color r="1" g="0" b="0"/></colortable><fonttable><font id="9" name="Arial"/></fonttable><page id="7"><t id="20" Z="5" p="20.004 40" color="5"><s font="9" size="10">a</s><s font="9" size="10" color="5">b</s></t><graphic id="30" Z="9" BoundingBox="1 2 3 4" GraphicType="Rectangle"/></page></CDXML>"#;
    assert_eq!(diff(a, b).iter().map(|d| format!("{} {}", d.kind, d.attr)).collect::<Vec<_>>(), Vec::<String>::new());
    // A colour, a lost object and the drawing order are.
    let c = b.replace(r#"p="20.004 40" color="5""#, r#"p="20.004 40" color="4""#).replace(r#"Z="5""#, r#"Z="10""#);
    let found: Vec<String> = diff(a, &c).iter().map(|d| format!("{} {}", d.kind, d.attr)).collect();
    // (The text's colour shows in its runs: the first one inherits it.)
    assert!(found.contains(&"page/t #runs".to_string()) && found.iter().any(|f| f.ends_with("#Z-order")), "{found:?}");
    let lost = b.replace(r#"<graphic id="30" Z="9" BoundingBox="1 2 3 4" GraphicType="Rectangle"/>"#, "");
    assert!(diff(a, &lost).iter().any(|d| d.attr == "#lost"));
}
