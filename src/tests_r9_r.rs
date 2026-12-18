//! R9-R: Bondpaper's CDXML and CDX of a ChemDraw document open in ChemDraw
//! like the original.
//!
//! `compare` checks a resave against the original object by object: every
//! drawn object has `Z`; root and page attributes are the original's; nodes,
//! captions, shapes and arrows are where they were (0.01 pt); node and bond
//! attributes are the original's (ids renumbered). The gated corpus test runs
//! it over every CDXML ChemDraw installs (nothing is copied from those
//! files); the fixtures here are written by hand.
use crate::model::Doc;
use std::collections::{BTreeMap, HashMap};
use std::path::{Path, PathBuf};

pub(crate) fn chemdraw_dir() -> Option<PathBuf> {
    let base = std::env::var_os("ProgramData").map(PathBuf::from).unwrap_or_else(|| PathBuf::from("C:/ProgramData"));
    let d = base.join("RevvitySignalsSoftware/ChemDrawApplications/ChemDraw");
    d.is_dir().then_some(d)
}
pub(crate) fn walk(dir: &Path, out: &mut Vec<PathBuf>) {
    for e in std::fs::read_dir(dir).into_iter().flatten().flatten() {
        let p = e.path();
        if p.is_dir() {
            walk(&p, out)
        } else if p.extension().is_some_and(|x| x.eq_ignore_ascii_case("cdxml")) {
            out.push(p)
        }
    }
}

pub(crate) fn parse(s: &str) -> roxmltree::Document<'_> {
    roxmltree::Document::parse_with_options(s, roxmltree::ParsingOptions { allow_dtd: true, nodes_limit: 4_000_000 }).unwrap()
}

/// Elements ChemDraw orders by `Z`.
pub(crate) fn drawn<'a>(page: roxmltree::Node<'a, 'a>, out: &mut Vec<roxmltree::Node<'a, 'a>>) {
    for c in page.children().filter(|c| c.is_element()) {
        match c.tag_name().name() {
            "group" => {
                out.push(c);
                drawn(c, out)
            }
            // Shapes and captions inside a fragment (ChemDraw keeps charge
            // symbols, ring circles and free text there; Bondpaper writes them
            // beside it) are drawn by their own Z either way, so they count
            // as page objects.
            "fragment" => {
                out.push(c);
                out.extend(c.children().filter(|x| matches!(x.tag_name().name(), "n" | "b" | "graphic" | "curve" | "arrow" | "t")))
            }
            // Band markers of a gel plate are written inside their band as
            // ChemDraw writes them, without Z (R10-3); `tests_r10_3`
            // compares them.
            "gepplate" | "tlcplate" => out.push(c),
            // A table's cells are pages in cell coordinates.
            "table" => {
                out.push(c);
                for cell in c.children().filter(|x| x.has_tag_name("page")) {
                    drawn(cell, out)
                }
            }
            "t" | "graphic" | "arrow" | "curve" | "bioshape" | "embeddedobject" | "plasmidmap" | "spectrum" => out.push(c),
            _ => {}
        }
    }
}

/// A curve without points, with all of them in one place, or with one
/// anchor and its two handles: it draws nothing, and Bondpaper does not
/// keep it.
pub(crate) fn point_curve(n: &roxmltree::Node) -> bool {
    if !n.has_tag_name("curve") {
        return false;
    }
    let v = nums(n.attribute("CurvePoints").unwrap_or(""));
    v.len() < 4 || v.len() == 6 || v.chunks_exact(2).all(|c| (c[0] - v[0]).abs() < 1e-6 && (c[1] - v[1]).abs() < 1e-6)
}

pub(crate) fn nums(s: &str) -> Vec<f64> {
    s.split_whitespace().filter_map(|x| x.parse().ok()).collect()
}
pub(crate) fn near(a: &[f64], b: &[f64]) -> bool {
    a.len() == b.len() && a.iter().zip(b).all(|(x, y)| (x - y).abs() <= 0.01)
}
/// Grid cell of a coordinate list (its first four numbers).
fn key(v: &[f64]) -> Vec<i64> {
    v.iter().take(4).map(|x| (x * 20.).round() as i64).collect()
}
/// Index by rounded coordinates; finds within 0.01 of the query.
struct Grid<'a> {
    map: HashMap<Vec<i64>, Vec<(Vec<f64>, roxmltree::Node<'a, 'a>)>>,
}
impl<'a> Grid<'a> {
    fn new(items: impl Iterator<Item = (Vec<f64>, roxmltree::Node<'a, 'a>)>) -> Self {
        let mut map: HashMap<Vec<i64>, Vec<_>> = HashMap::new();
        for (v, n) in items {
            map.entry(key(&v)).or_default().push((v, n))
        }
        Self { map }
    }
    fn find(&self, v: &[f64], used: &mut std::collections::HashSet<roxmltree::NodeId>) -> Option<roxmltree::Node<'a, 'a>> {
        let k = key(v);
        let mut probes = vec![k.clone()];
        for i in 0..k.len() {
            let n = probes.len();
            for j in 0..n {
                for d in [-1, 1] {
                    let mut q = probes[j].clone();
                    q[i] += d;
                    probes.push(q)
                }
            }
        }
        for q in probes {
            if let Some(list) = self.map.get(&q) {
                for (w, n) in list {
                    if near(v, w) && used.insert(n.id()) {
                        return Some(*n);
                    }
                }
            }
        }
        None
    }
}

fn tagged<'a>(v: &[roxmltree::Node<'a, 'a>], f: impl Fn(&str) -> bool) -> Vec<roxmltree::Node<'a, 'a>> {
    v.iter().filter(|n| f(n.tag_name().name())).copied().collect()
}

/// Attributes compared on nodes and bonds besides positions and ids.
fn compared(tag: &str, name: &str) -> bool {
    !(matches!(name, "id" | "Z" | "p" | "xyz" | "B" | "E" | "BoundingBox" | "color" | "highlightColor" | "LabelFont" | "CaptionFont")
        || name.starts_with("Bondpaper")
        || tag == "n" && name == "Warning")
}

/// Equal values: the same text, or the same numbers within 0.01.
pub(crate) fn same(a: &str, b: Option<&str>) -> bool {
    let Some(b) = b else { return false };
    if a == b {
        return true;
    }
    let (x, y) = (nums(a), nums(b));
    !x.is_empty() && x.len() == a.split_whitespace().count() && y.len() == b.split_whitespace().count() && near(&x, &y)
}

/// Font name of font id `id` in the document's font table.
fn font_name<'a>(root: roxmltree::Node<'a, 'a>, id: &str) -> Option<String> {
    root.descendants().find(|n| n.has_tag_name("font") && n.attribute("id") == Some(id)).and_then(|n| n.attribute("name")).map(|s| s.to_ascii_lowercase())
}

/// Differences of `out` (Bondpaper's resave) from `orig`, as short labels.
pub fn compare(orig: &str, out: &str) -> Vec<String> {
    let (a, b) = (parse(orig), parse(out));
    compare_docs(&a, &b).0
}

/// The objects [`compare_docs`] paired: original id to resave id (nodes,
/// bonds, captions, shapes, arrows and tables), and the node pairs.
#[derive(Default)]
pub(crate) struct Matched<'a> {
    pub ids: HashMap<String, String>,
    pub nodes: Vec<(roxmltree::Node<'a, 'a>, roxmltree::Node<'a, 'a>)>,
    pub bonds: Vec<(roxmltree::Node<'a, 'a>, roxmltree::Node<'a, 'a>, bool)>,
    pub others: Vec<(roxmltree::Node<'a, 'a>, roxmltree::Node<'a, 'a>)>,
}

/// [`compare`] on parsed documents, with the pairs it found.
pub(crate) fn compare_docs<'a>(a: &'a roxmltree::Document<'a>, b: &'a roxmltree::Document<'a>) -> (Vec<String>, Matched<'a>) {
    let (ra, rb) = (a.root_element(), b.root_element());
    let mut matched = Matched::default();
    let mut diffs = vec![];
    for at in ra.attributes() {
        if matches!(at.name(), "color" | "bgcolor") && !matches!(at.value(), "0" | "1") {
            continue;
        }
        let ok = if matches!(at.name(), "LabelFont" | "CaptionFont") {
            rb.attribute(at.name()).and_then(|v| font_name(rb, v)) == font_name(ra, at.value())
        } else {
            same(at.value(), rb.attribute(at.name()))
        };
        if !ok {
            diffs.push(format!("root {}", at.name()))
        }
    }
    let (Some(pa), Some(pb)) = (ra.children().find(|n| n.has_tag_name("page")), rb.children().find(|n| n.has_tag_name("page"))) else {
        diffs.push("page missing".into());
        return (diffs, matched);
    };
    for at in pa.attributes().filter(|a| a.name() != "id") {
        if !same(at.value(), pb.attribute(at.name())) {
            diffs.push(format!("page {}", at.name()))
        }
    }
    let (mut da, mut db) = (vec![], vec![]);
    drawn(pa, &mut da);
    drawn(pb, &mut db);
    for n in &db {
        if n.attribute("Z").is_none() {
            diffs.push(format!("no Z on {}", n.tag_name().name()))
        }
    }
    // Object counts (superseded legacy graphics are dropped on purpose:
    // ChemDraw draws the arrow that supersedes them).
    let count = |v: &[roxmltree::Node]| {
        let mut m: BTreeMap<String, usize> = BTreeMap::new();
        for n in v {
            // Superseded legacy graphics, and empty fragments (they draw
            // nothing), are not written back.
            if n.attribute("SupersededBy").is_some() || n.has_tag_name("fragment") && !n.children().any(|c| c.has_tag_name("n")) || point_curve(n) {
                continue;
            }
            *m.entry(n.tag_name().name().to_string()).or_default() += 1
        }
        m
    };
    let (ca, cb) = (count(&da), count(&db));
    for (k, v) in &ca {
        let w = cb.get(k).copied().unwrap_or(0);
        if w != *v {
            diffs.push(format!("count {k} {v}->{w}"))
        }
    }
    // Nodes by position.
    let (na, nb) = (tagged(&da, |t| t == "n"), tagged(&db, |t| t == "n"));
    let grid = Grid::new(nb.iter().filter_map(|n| Some((nums(n.attribute("p")?), *n))));
    let mut used = std::collections::HashSet::new();
    let mut id_map: HashMap<&str, &str> = HashMap::new();
    let mut pairs = vec![];
    for n in &na {
        let Some(p) = n.attribute("p") else { continue };
        match grid.find(&nums(p), &mut used) {
            Some(m) => {
                if let (Some(x), Some(y)) = (n.attribute("id"), m.attribute("id")) {
                    id_map.insert(x, y);
                }
                pairs.push((*n, m))
            }
            None => diffs.push("node moved or lost".into()),
        }
    }
    // Repeated bonds between the same two nodes (a peptide bond and the
    // bridge drawn over it) are paired in document order, as
    // `tests_r11_a4::pair_bonds` does: by ends alone the two would share
    // one partner (verify-15: fixture 41c's bridges).
    let mut by_ends: HashMap<(&str, &str), std::collections::VecDeque<roxmltree::Node>> = HashMap::new();
    for b in tagged(&db, |t| t == "b") {
        if let (Some(s), Some(e)) = (b.attribute("B"), b.attribute("E")) {
            by_ends.entry((s, e)).or_default().push_back(b)
        }
    }
    let mut bond_pairs = vec![];
    for x in tagged(&da, |t| t == "b") {
        let (Some(s), Some(e)) = (x.attribute("B").and_then(|v| id_map.get(v)), x.attribute("E").and_then(|v| id_map.get(v))) else {
            diffs.push("bond end lost".into());
            continue;
        };
        if let Some(y) = by_ends.get_mut(&(*s, *e)).and_then(|q| q.pop_front()) {
            bond_pairs.push((x, y, false))
        } else if let Some(y) = by_ends.get_mut(&(*e, *s)).and_then(|q| q.pop_front()) {
            bond_pairs.push((x, y, true))
        } else {
            diffs.push("bond lost".into())
        }
    }
    for (x, y, _) in &bond_pairs {
        if let (Some(i), Some(j)) = (x.attribute("id"), y.attribute("id")) {
            id_map.insert(i, j);
        }
    }
    let same_ids = |v: &str, w: Option<&str>| {
        let mapped: Vec<String> = v.split_whitespace().map(|x| if x == "0" { "0".into() } else { id_map.get(x).map_or("?".into(), |s| s.to_string()) }).collect();
        Some(mapped.join(" ").as_str()) == w
    };
    for (x, y) in &pairs {
        for at in x.attributes().filter(|a| compared("n", a.name())) {
            let ok = if crate::resave::is_id_ref(at.name()) { same_ids(at.value(), y.attribute(at.name())) } else { same(at.value(), y.attribute(at.name())) };
            if !ok {
                diffs.push(format!("n {}={}", at.name(), at.value()))
            }
        }
        for at in y.attributes().filter(|a| compared("n", a.name())) {
            if x.attribute(at.name()).is_none() {
                diffs.push(format!("n +{}", at.name()))
            }
        }
    }
    // The expanded structure of a label node (every alternative of an
    // alternative group): the same atoms at the same places.
    let inner = |n: &roxmltree::Node| -> Vec<String> {
        let mut v: Vec<String> = n
            .children()
            .filter(|c| c.has_tag_name("fragment"))
            .flat_map(|f| f.children().filter(|c| c.has_tag_name("n")))
            .map(|c| {
                let p: Vec<i64> = nums(c.attribute("p").unwrap_or("")).iter().map(|x| (x * 10.).round() as i64).collect();
                format!("{p:?} {} {}", c.attribute("NodeType").unwrap_or(""), c.attribute("Element").unwrap_or("6"))
            })
            .collect();
        v.sort();
        v
    };
    for (x, y) in &pairs {
        if inner(x) != inner(y) {
            diffs.push("inner fragment".into())
        }
    }
    for (x, y, swapped) in &bond_pairs {
        for at in x.attributes().filter(|a| compared("b", a.name())) {
            let mut v = at.value().to_string();
            let mut name = at.name().to_string();
            if *swapped {
                if v.ends_with("Begin") {
                    v = v.replace("Begin", "End")
                } else if v.ends_with("End") {
                    v = v.replace("End", "Begin")
                }
                name = match name.as_str() {
                    "BeginAttach" => "EndAttach".into(),
                    "EndAttach" => "BeginAttach".into(),
                    _ => name,
                };
            }
            let ok = if crate::resave::is_id_ref(&name) { same_ids(&v, y.attribute(name.as_str())) } else { same(&v, y.attribute(name.as_str())) };
            if !ok {
                diffs.push(format!("b {}={}", at.name(), at.value()))
            }
        }
        for at in y.attributes().filter(|a| compared("b", a.name())) {
            if x.attribute(at.name()).is_none() {
                diffs.push(format!("b +{}", at.name()))
            }
        }
    }
    // Captions, shapes and arrows by position.
    let geometry = |n: &roxmltree::Node| -> Option<Vec<f64>> {
        match n.tag_name().name() {
            "t" => Some(nums(n.attribute("p")?)),
            "arrow" => Some([nums(n.attribute("Tail3D")?), nums(n.attribute("Head3D")?)].concat()),
            "curve" => Some(nums(n.attribute("CurvePoints")?)),
            "graphic" | "bioshape" | "embeddedobject" | "plasmidmap" | "table" => Some(nums(n.attribute("BoundingBox")?)),
            _ => None,
        }
    };
    let others = |t: &str| !matches!(t, "n" | "b" | "fragment" | "group");
    let grid = Grid::new(tagged(&db, others).into_iter().filter_map(|n| Some((geometry(&n)?, n))));
    let mut used = std::collections::HashSet::new();
    for n in tagged(&da, others) {
        if n.attribute("SupersededBy").is_some() || point_curve(&n) {
            continue;
        }
        let Some(g) = geometry(&n) else { continue };
        match grid.find(&g, &mut used) {
            Some(m) if m.tag_name() == n.tag_name() => {
                if let (Some(i), Some(j)) = (n.attribute("id"), m.attribute("id")) {
                    matched.ids.insert(i.to_string(), j.to_string());
                }
                matched.others.push((n, m));
                for k in ["IgnoreWarnings"] {
                    if n.attribute(k) != m.attribute(k) {
                        diffs.push(format!("{} {k}", n.tag_name().name()))
                    }
                }
                // A table: the same cells with the same borders.
                let cells = |t: &roxmltree::Node| -> Vec<String> {
                    t.children()
                        .filter(|c| c.has_tag_name("page"))
                        .map(|c| {
                            let mut b: Vec<String> =
                                c.children().filter(|x| x.has_tag_name("border")).map(|x| format!("{}:{}", x.attribute("Side").unwrap_or(""), x.attribute("LineWidth").unwrap_or(""))).collect();
                            b.sort();
                            format!("{:?} {b:?}", nums(c.attribute("BoundsInParent").unwrap_or("")).iter().map(|x| (x * 100.).round() as i64).collect::<Vec<_>>())
                        })
                        .collect()
                };
                if n.has_tag_name("table") && cells(&n) != cells(&m) {
                    diffs.push("table cells".into())
                }
            }
            _ => diffs.push(format!("{} moved or lost", n.tag_name().name())),
        }
    }
    for (k, v) in &id_map {
        matched.ids.insert(k.to_string(), v.to_string());
    }
    matched.nodes = pairs;
    matched.bonds = bond_pairs;
    (diffs, matched)
}

/// Bondpaper's CDXML of `orig`, and that CDXML through CDX and back.
pub(crate) fn resaves(orig: &str) -> Result<(String, String), String> {
    let d = Doc::parse(orig, "cdxml")?;
    let xml = String::from_utf8(crate::savefmt::encode(&d, "cdxml", true, "")?).map_err(|e| e.to_string())?;
    let cdx = crate::savefmt::encode(&d, "cdx", true, "")?;
    let back = crate::cdx::to_cdxml(&cdx)?;
    Ok((xml, back))
}

/// Every installed ChemDraw CDXML, resaved by Bondpaper as CDXML and as
/// CDX, compared with the original (skipped without ChemDraw). With
/// `R9R_REPORT` set, the per-file differences are written there.
#[test]
fn chemdraw_corpus_resaves_like_the_original() {
    let Some(dir) = chemdraw_dir() else { return };
    let mut files = vec![];
    walk(&dir, &mut files);
    files.sort();
    let mut report = String::new();
    let mut totals: BTreeMap<String, usize> = BTreeMap::new();
    let mut differing = 0;
    for p in &files {
        let Ok(orig) = std::fs::read_to_string(p) else { continue };
        if std::env::var_os("R9R_TRACE").is_some() {
            eprintln!("{}", p.display())
        }
        let mut all: BTreeMap<String, usize> = BTreeMap::new();
        match resaves(&orig) {
            Ok((xml, back)) => {
                if let Some(out) = std::env::var_os("R9R_OUT") {
                    let name = p.strip_prefix(&dir).unwrap_or(p).to_string_lossy().replace(['\\', '/', ' '], "_");
                    std::fs::write(PathBuf::from(out).join(name), &xml).unwrap();
                }
                for d in compare(&orig, &xml) {
                    *all.entry(d).or_default() += 1
                }
                for d in compare(&orig, &back) {
                    *all.entry(format!("cdx: {d}")).or_default() += 1
                }
            }
            Err(e) => {
                all.insert(format!("error {e}"), 1);
            }
        }
        if !all.is_empty() {
            differing += 1;
            report += &format!("## {}\n", p.strip_prefix(&dir).unwrap_or(p).display());
            for (k, v) in &all {
                report += &format!("{v}\t{k}\n");
                *totals.entry(k.clone()).or_default() += 1
            }
        }
    }
    let mut summary = format!("{differing} of {} files differ\n", files.len());
    let mut t: Vec<_> = totals.into_iter().collect();
    t.sort_by(|a, b| b.1.cmp(&a.1));
    for (k, v) in t {
        summary += &format!("{v}\t{k}\n")
    }
    if let Some(out) = std::env::var_os("R9R_REPORT") {
        std::fs::write(out, format!("{summary}\n{report}")).unwrap();
    }
    println!("{summary}");
    assert_eq!(differing, 0, "{summary}");
}

/// Lists the attribute names Bondpaper's writer puts on each element (for
/// `resave::owned`), from the corpus and the feature drawings.
#[test]
#[ignore]
fn list_written_attributes() {
    let mut names: BTreeMap<String, std::collections::BTreeSet<String>> = BTreeMap::new();
    let mut docs: Vec<Doc> = crate::tests_r7_3::features().into_iter().map(|f| f.1).collect();
    if let Some(dir) = chemdraw_dir() {
        let mut files = vec![];
        walk(&dir, &mut files);
        for p in files {
            if let Ok(d) = std::fs::read_to_string(&p).map_err(|e| e.to_string()).and_then(|s| Doc::parse(&s, "cdxml")) {
                docs.push(d)
            }
        }
    }
    for mut d in docs {
        d.source = None;
        let xml = d.cdxml();
        let doc = parse(&xml);
        for n in doc.descendants().filter(|n| n.is_element()) {
            for a in n.attributes() {
                names.entry(n.tag_name().name().to_string()).or_default().insert(a.name().to_string());
            }
        }
    }
    let mut out = String::new();
    for (k, v) in names {
        out += &format!("{k}: {}\n", v.into_iter().collect::<Vec<_>>().join(" "));
    }
    std::fs::write(std::env::var("R9R_NAMES").unwrap(), out).unwrap();
}

// ------------------------------------------------------------------ fixtures
//
// Written by hand in ChemDraw's CDXML vocabulary.

/// A small ChemDraw-style document: page set-up, a fragment with an
/// ethanol-like chain whose bonds and nodes carry Z, warnings and display
/// attributes, an unspecified label node, a caption, a rectangle and an
/// arrow drawn with its head at the tail end.
const CHEMDRAW_DOC: &str = r#"<?xml version="1.0" encoding="UTF-8" ?>
<CDXML CreationProgram="Hand" BoundingBox="100 100 230 160" WindowPosition="0 0" FractionalWidths="yes" InterpretChemically="yes" ShowAtomStereo="yes" ShowBondStereo="no" LabelFont="3" LabelSize="10" LabelFace="96" CaptionFont="4" CaptionSize="12" HashSpacing="2.5" MarginWidth="1.6" LineWidth="0.6" BoldWidth="2" BondLength="14.4" BondSpacing="18" ChainAngle="120" LabelJustification="Auto" CaptionJustification="Left" color="0" bgcolor="1"
><colortable><color r="1" g="1" b="1"/><color r="0" g="0" b="0"/><color r="1" g="0" b="0"/></colortable
><fonttable><font id="3" charset="iso-8859-1" name="Arial"/><font id="4" charset="iso-8859-1" name="Times New Roman"/></fonttable
><page id="50" BoundingBox="0 0 540 720" HeaderPosition="36" FooterPosition="36" PrintTrimMarks="yes" HeightPages="1" WidthPages="1"
><graphic id="60" BoundingBox="230 160 100 100" Z="1" GraphicType="Rectangle" RectangleType="Plain" IgnoreWarnings="yes"
/><fragment id="10" BoundingBox="120 120 160 130" Z="2"
><n id="11" p="120.5 130.25" Z="7" IgnoreWarnings="yes" Warning="An atom has an unusual valence." AS="N"
/><n id="12" p="132.97 123.05" Z="8" AS="N"
/><n id="13" p="145.44 130.25" Z="9" Element="8" NumHydrogens="1" NeedsClean="yes" AS="N"
><t p="141.97 133.85" LabelJustification="Left"><s font="3" size="10" face="96">OH</s></t></n
><n id="14" p="160.2 124.4" Z="10" NodeType="Unspecified" IgnoreWarnings="yes" Warning="ChemDraw can't interpret this label." AS="N"
><t p="157 128" LabelJustification="Left"><s font="3" size="10" face="96">Xyz</s></t></n
><b id="21" Z="3" B="11" E="12" BS="N"
/><b id="22" Z="4" B="12" E="13" Display="WedgeBegin" BS="N"
/></fragment
><t id="30" p="110.75 150.5" BoundingBox="110.75 141.5 160.3 153.25" Z="20" IgnoreWarnings="yes" Warning="Chemical Interpretation is not possible for this label" InterpretChemically="no"
><s font="4" size="12" face="0">caption</s></t
><arrow id="40" BoundingBox="180 110 221.5 116" Z="30" FillType="None" ArrowheadTail="Full" ArrowheadType="Solid" HeadSize="1000" ArrowheadCenterSize="875" ArrowheadWidth="250" Head3D="180 113 0" Tail3D="221.5 113 0"
/></page></CDXML>"#;

/// A drawing Bondpaper wrote (it carries Bondpaper's own root marker): a
/// chain of `n` carbons `step` points apart.
fn bondpaper_chain(n: usize, step: f32) -> String {
    let mut s = String::from(r#"<CDXML BondLength="14.4" BondpaperRxnAutonumberStyle="Arabic"><page id="1"><fragment id="2">"#);
    for i in 0..n {
        s += &format!(r#"<n id="{}" p="{} {}"/>"#, 10 + i, 50. + i as f32 * step, 60. + (i % 2) as f32 * 7.2);
    }
    for i in 1..n {
        s += &format!(r#"<b id="{}" B="{}" E="{}"/>"#, 100 + i, 9 + i, 10 + i);
    }
    s += r#"</fragment><t id="3" p="40 40"><s font="3" size="10" face="0">note</s></t><graphic id="4" BoundingBox="30 30 70 50" GraphicType="Rectangle"/><arrow id="5" Head3D="80 40 0" Tail3D="60 40 0" ArrowheadHead="Full" ArrowheadType="Solid"/></page></CDXML>"#;
    s
}

fn page_of<'a>(doc: &'a roxmltree::Document<'a>) -> roxmltree::Node<'a, 'a> {
    doc.root_element().children().find(|n| n.has_tag_name("page")).unwrap()
}

#[test]
fn chemdraw_document_resaves_like_the_original() {
    let (xml, back) = resaves(CHEMDRAW_DOC).unwrap();
    assert_eq!(compare(CHEMDRAW_DOC, &xml), Vec::<String>::new(), "{xml}");
    assert_eq!(compare(CHEMDRAW_DOC, &back), Vec::<String>::new(), "{back}");
    let doc = parse(&xml);
    let root = doc.root_element();
    // Page and document set-up verbatim, coordinates unshifted.
    let page = page_of(&doc);
    for (k, v) in [("BoundingBox", "0 0 540 720"), ("HeaderPosition", "36"), ("FooterPosition", "36"), ("PrintTrimMarks", "yes"), ("WidthPages", "1"), ("HeightPages", "1")] {
        assert_eq!(page.attribute(k), Some(v), "page {k}");
    }
    assert_eq!(root.attribute("BoundingBox"), Some("100 100 230 160"));
    assert_eq!(root.attribute("ShowAtomStereo"), Some("yes"));
    assert_eq!(root.attribute("CreationProgram"), Some("Hand"));
    assert_eq!(font_name(root, root.attribute("CaptionFont").unwrap()).as_deref(), Some("times new roman"));
    // The original Z values, and the warnings ChemDraw was told to ignore.
    let z = |tag: &str, at: &str, v: &str| {
        let n = doc.descendants().find(|n| n.has_tag_name(tag) && n.attribute(at).is_some_and(|x| same(v, Some(x)))).unwrap_or_else(|| panic!("{tag} {v}"));
        n.attribute("Z").unwrap().to_string()
    };
    assert_eq!(z("n", "p", "120.5 130.25"), "7");
    assert_eq!(z("t", "p", "110.75 150.5"), "20");
    assert_eq!(z("arrow", "Head3D", "180 113 0"), "30");
    assert_eq!(z("graphic", "BoundingBox", "230 160 100 100"), "1");
    let arrow = doc.descendants().find(|n| n.has_tag_name("arrow")).unwrap();
    assert_eq!(arrow.attribute("ArrowheadTail"), Some("Full"));
    assert_eq!(arrow.attribute("Tail3D"), Some("221.5 113 0"));
    let unspecified = doc.descendants().find(|n| n.attribute("NodeType") == Some("Unspecified")).unwrap();
    assert_eq!(unspecified.attribute("IgnoreWarnings"), Some("yes"));
    assert!(unspecified.attribute("GenericNickname").is_none());
    let caption = doc.descendants().find(|n| n.has_tag_name("t") && n.attribute("Z") == Some("20")).unwrap();
    assert_eq!(caption.attribute("IgnoreWarnings"), Some("yes"));
    // No private marker reaches the file.
    for m in ["BondpaperKeep", "BondpaperLayer", "BondpaperZ", "BondpaperGeo", "BondpaperSig"] {
        assert!(!xml.contains(m) && !back.contains(m), "{m}")
    }
}

#[test]
fn edited_objects_are_written_from_the_drawing() {
    let mut d = Doc::parse(CHEMDRAW_DOC, "cdxml").unwrap();
    // Move the arrow and turn the unspecified label into nitrogen.
    for a in &mut d.arrows {
        a.0 += eframe::egui::vec2(0., 20.);
        a.1 += eframe::egui::vec2(0., 20.);
    }
    let i = d.atoms.iter().position(|a| a.e != "C" && a.e != "O").unwrap();
    d.atoms[i].e = "N".into();
    let xml = d.cdxml();
    let doc = parse(&xml);
    let arrow = doc.descendants().find(|n| n.has_tag_name("arrow")).unwrap();
    assert!(!same("180 113 0", arrow.attribute("Head3D")) && !same("180 113 0", arrow.attribute("Tail3D")), "{xml}");
    assert!(arrow.attribute("Z").is_some());
    let n = doc.descendants().find(|n| n.has_tag_name("n") && n.attribute("Element") == Some("7")).expect("nitrogen");
    assert_ne!(n.attribute("NodeType"), Some("Unspecified"));
    // Untouched objects keep theirs.
    assert!(doc.descendants().any(|n| n.has_tag_name("n") && n.attribute("Z") == Some("7")));
}

#[test]
fn every_drawn_object_of_a_new_drawing_has_a_z_in_display_order() {
    let d = Doc::parse(&bondpaper_chain(4, 12.5), "cdxml").unwrap();
    assert!(d.source.is_none(), "Bondpaper's own file is not a ChemDraw source");
    let xml = d.cdxml();
    let doc = parse(&xml);
    let mut v = vec![];
    drawn(page_of(&doc), &mut v);
    let mut zs: Vec<i64> = vec![];
    for n in &v {
        let z = n.attribute("Z").unwrap_or_else(|| panic!("no Z on {}", n.tag_name().name()));
        zs.push(z.parse().unwrap());
    }
    let distinct: std::collections::HashSet<_> = zs.iter().collect();
    assert_eq!(distinct.len(), zs.len(), "Z values are distinct");
    let z_of = |tag: &str| v.iter().filter(|n| n.has_tag_name(tag)).map(|n| n.attribute("Z").unwrap().parse::<i64>().unwrap()).collect::<Vec<_>>();
    // Shapes under bonds, bonds under atoms, captions on top.
    let (g, b, n, t) = (z_of("graphic"), z_of("b"), z_of("n"), z_of("t"));
    assert!(g.iter().max() < b.iter().min() && b.iter().max() < n.iter().min() && n.iter().max() < t.iter().min(), "{zs:?}");
    // Bondpaper's own file reads back to the same text.
    assert_eq!(Doc::parse(&xml, "cdxml").unwrap().cdxml(), xml);
}

#[test]
fn a_new_drawing_too_large_for_one_page_is_given_enough_pages() {
    for (n, step) in [(3, 12.5), (90, 12.5)] {
        let d = Doc::parse(&bondpaper_chain(n, step), "cdxml").unwrap();
        let xml = d.cdxml();
        let doc = parse(&xml);
        let page = page_of(&doc);
        let bb = nums(page.attribute("BoundingBox").unwrap());
        let across: f64 = page.attribute("WidthPages").unwrap().parse().unwrap();
        let down: f64 = page.attribute("HeightPages").unwrap().parse().unwrap();
        assert!(across >= 1. && down >= 1.);
        // Every coordinate lies on the page.
        for e in doc.descendants() {
            for k in ["p", "Head3D", "Tail3D"] {
                if let Some(v) = e.attribute(k) {
                    let v = nums(v);
                    assert!(v[0] >= bb[0] && v[0] <= bb[2] && v[1] >= bb[1] && v[1] <= bb[3], "{k} {v:?} outside {bb:?}");
                }
            }
        }
        // The page is whole tiles of the printable area.
        let tile = (bb[2] - bb[0]) / across;
        assert!(tile > 100. && tile < 1000., "{tile}");
        if n == 90 {
            assert!(across >= 2., "{} pages across for a {} pt chain", across, n as f32 * step)
        }
    }
}

#[test]
fn warnings_and_stereo_flags_survive_cdx() {
    let d = Doc::parse(CHEMDRAW_DOC, "cdxml").unwrap();
    let cdx = crate::savefmt::encode(&d, "cdx", true, "").unwrap();
    let back = crate::cdx::to_cdxml(&cdx).unwrap();
    let doc = parse(&back);
    assert!(doc.descendants().any(|n| n.has_tag_name("n") && n.attribute("IgnoreWarnings") == Some("yes") && n.attribute("Warning").is_some()));
    assert!(doc.descendants().any(|n| n.has_tag_name("n") && n.attribute("AS") == Some("N")));
    assert!(doc.descendants().any(|n| n.has_tag_name("b") && n.attribute("BS") == Some("N")));
    let page = page_of(&doc);
    assert_eq!(page.attribute("HeaderPosition"), Some("36"));
    assert_eq!(page.attribute("PrintTrimMarks"), Some("yes"));
    // A CDX read back as a document resaves the same way.
    let again = Doc::parse(&back, "cdxml").unwrap().cdxml();
    assert_eq!(compare(CHEMDRAW_DOC, &again), Vec::<String>::new());
}

#[test]
fn bond_ordering_follows_the_new_bond_ids() {
    // A stereocentre listing its bonds in drawing order.
    let xml = r#"<CDXML BondLength="14.4"><page id="1"><fragment id="2" Z="1"><n id="3" p="100 100" Z="2" Geometry="Tetrahedral" BondOrdering="9 8 7"/><n id="4" p="112 107" Z="3"/><n id="5" p="88 107" Z="4"/><n id="6" p="100 86" Z="5"/><b id="7" B="3" E="4" Z="6"/><b id="8" B="3" E="5" Z="7"/><b id="9" B="3" E="6" Z="8"/></fragment></page></CDXML>"#;
    let out = Doc::parse(xml, "cdxml").unwrap().cdxml();
    assert_eq!(compare(xml, &out), Vec::<String>::new(), "{out}");
    let doc = parse(&out);
    let centre = doc.descendants().find(|n| n.attribute("Geometry") == Some("Tetrahedral")).unwrap();
    let ids: Vec<&str> = centre.attribute("BondOrdering").unwrap().split_whitespace().collect();
    let far_end = |id: &str| {
        let b = doc.descendants().find(|b| b.has_tag_name("b") && b.attribute("id") == Some(id)).unwrap();
        let other = [b.attribute("B"), b.attribute("E")].into_iter().flatten().find(|e| Some(*e) != centre.attribute("id")).unwrap();
        doc.descendants().find(|n| n.has_tag_name("n") && n.attribute("id") == Some(other)).unwrap().attribute("p").unwrap().to_string()
    };
    let ends: Vec<String> = ids.iter().map(|i| far_end(i)).collect();
    assert!(same("100 86", Some(&ends[0])) && same("88 107", Some(&ends[1])) && same("112 107", Some(&ends[2])), "{ends:?}");
}

/// A ChemDraw table of two cells (contents in cell coordinates, borders,
/// an annotation) between two captions.
const TABLE_DOC: &str = r#"<?xml version="1.0" encoding="UTF-8" ?>
<CDXML BondLength="14.4" LabelFont="3" LabelSize="10" CaptionFont="3" CaptionSize="12"><colortable><color r="1" g="1" b="1"/><color r="0" g="0" b="0"/><color r="0.2" g="0.4" b="0.6"/></colortable><fonttable><font id="3" charset="iso-8859-1" name="Arial"/></fonttable
><page id="1" BoundingBox="0 0 540 720" HeaderPosition="36" FooterPosition="36" PrintTrimMarks="yes" HeightPages="1" WidthPages="1"
><t id="2" p="20 20" Z="1"><s font="3" size="12" face="0">title</s></t
><table id="10" BoundingBox="10 40 210 80" Z="2" color="4"
><page id="11" BoundingBox="10 40 110 80" BoundsInParent="10 40 110 80"
><fragment id="12" Z="1"><n id="13" p="20 20" Z="2"/><n id="14" p="32.47 12.8" Z="3"/><b id="15" Z="4" B="13" E="14"/></fragment
><border id="16" LineWidth="1" Side="left"/><border id="17" LineWidth="1" Side="top"/></page
><page id="20" BoundingBox="110 40 210 80" BoundsInParent="110 40 210 80"
><t id="21" p="10 20" Z="1"><s font="3" size="10" face="0">Ethane</s></t
><arrow id="22" Z="2" FillType="None" ArrowheadHead="Full" ArrowheadType="Solid" Head3D="80 30 0" Tail3D="40 30 0"
/><border id="23" LineWidth="1" color="4" Side="right"/><border id="24" LineWidth="0" Side="left"/><annotation Keyword="Note" Content="cell"/></page
></table
><t id="3" p="20 100" Z="3"><s font="3" size="12" face="0">footer</s></t
></page></CDXML>"#;

#[test]
fn a_chemdraw_table_is_written_back_as_a_table() {
    let (xml, back) = resaves(TABLE_DOC).unwrap();
    assert_eq!(compare(TABLE_DOC, &xml), Vec::<String>::new(), "{xml}");
    assert_eq!(compare(TABLE_DOC, &back), Vec::<String>::new(), "{back}");
    assert!(!xml.contains(crate::resave_table::MARK), "{xml}");
    let doc = parse(&xml);
    let page = page_of(&doc);
    let tables: Vec<_> = page.children().filter(|n| n.has_tag_name("table")).collect();
    assert_eq!(tables.len(), 1, "{xml}");
    let cells: Vec<_> = tables[0].children().filter(|n| n.has_tag_name("page")).collect();
    assert_eq!(cells.len(), 2);
    assert_eq!(cells[1].attribute("BoundsInParent"), Some("110 40 210 80"));
    // Contents in cell coordinates, in their cell.
    let n = cells[0].descendants().find(|n| n.has_tag_name("n")).unwrap();
    assert!(same("20 20", n.attribute("p")), "{xml}");
    let arrow = cells[1].descendants().find(|n| n.has_tag_name("arrow")).unwrap();
    assert!(same("80 30 0", arrow.attribute("Head3D")) && same("40 30 0", arrow.attribute("Tail3D")), "{xml}");
    assert!(cells[1].children().any(|n| n.has_tag_name("t")));
    // Borders and the annotation as written; no border lines on the page.
    assert_eq!(cells[0].children().filter(|n| n.has_tag_name("border")).count(), 2);
    assert_eq!(cells[1].children().filter(|n| n.has_tag_name("border")).count(), 2);
    assert!(cells[1].children().any(|n| n.has_tag_name("annotation") && n.attribute("Content") == Some("cell")));
    assert!(!page.children().any(|n| n.has_tag_name("graphic")), "{xml}");
    // Colours name this file's colour table.
    let table_colors: Vec<[u8; 3]> = doc
        .root_element()
        .children()
        .find(|n| n.has_tag_name("colortable"))
        .unwrap()
        .children()
        .filter(|n| n.has_tag_name("color"))
        .map(|n| ["r", "g", "b"].map(|k| (n.attribute(k).unwrap().parse::<f32>().unwrap() * 255.).round() as u8))
        .collect();
    let rgb = |n: roxmltree::Node| table_colors[n.attribute("color").unwrap().parse::<usize>().unwrap() - 2];
    assert_eq!(rgb(tables[0]), [51, 102, 153], "{xml}");
    let border = cells[1].children().find(|n| n.has_tag_name("border")).unwrap();
    assert_eq!(rgb(border), [51, 102, 153], "{xml}");
    // The table between the captions it was between; ids unique.
    let z = |n: roxmltree::Node| n.attribute("Z").unwrap().parse::<i64>().unwrap();
    let caption = |s: &str| page.children().find(|n| n.has_tag_name("t") && n.descendants().any(|x| x.text() == Some(s))).unwrap();
    assert!(z(caption("title")) < z(tables[0]) && z(tables[0]) < z(caption("footer")), "{xml}");
    let ids: Vec<&str> = doc.descendants().filter(|n| !n.has_tag_name("font")).filter_map(|n| n.attribute("id")).collect();
    let distinct: std::collections::HashSet<_> = ids.iter().collect();
    assert_eq!(distinct.len(), ids.len(), "{xml}");
    // Read back, it is the same table again.
    let again = Doc::parse(&xml, "cdxml").unwrap().cdxml();
    assert_eq!(compare(TABLE_DOC, &again), Vec::<String>::new(), "{again}");
}

/// A methoxy nickname whose expanded structure ChemDraw drew its own way,
/// and an alternative group with two alternatives.
const LABEL_DOC: &str = r#"<CDXML BondLength="14.4"><page id="1" BoundingBox="0 0 540 720"
><fragment id="2" Z="1"><n id="3" p="100 100" Z="2"/><n id="4" p="112.47 107.2" Z="3" NodeType="Nickname"
><fragment id="5"><n id="6" p="112.47 107.2" Element="8"/><n id="7" p="118.3 95.1"/><n id="8" p="100 100" NodeType="ExternalConnectionPoint"/><b id="9" B="6" E="7"/><b id="10" B="8" E="6"/></fragment
><t p="109 111"><s font="3" size="10" face="96">OMe</s></t></n><b id="11" Z="4" B="3" E="4"/></fragment
><fragment id="20" Z="5"><n id="21" p="200 100" Z="6" NodeType="AnonymousAlternativeGroup" GenericNickname="X2, CCl4"
><fragment id="22"><n id="23" p="200 100" NodeType="GenericNickname" GenericNickname="X2"/></fragment
><fragment id="24"><n id="25" p="201 100"/><n id="26" p="215.35 100" Element="17"/><n id="27" p="201 85.65" Element="17"/><b id="28" B="25" E="26"/><b id="29" B="25" E="27"/></fragment
><t p="198 104"><s font="3" size="10" face="96">X2, CCl4</s></t></n></fragment></page></CDXML>"#;

#[test]
fn unchanged_labels_keep_chemdraws_expanded_structure() {
    let (xml, back) = resaves(LABEL_DOC).unwrap();
    assert_eq!(compare(LABEL_DOC, &xml), Vec::<String>::new(), "{xml}");
    assert_eq!(compare(LABEL_DOC, &back), Vec::<String>::new(), "{back}");
    let doc = parse(&xml);
    let methyl = doc.descendants().find(|n| n.has_tag_name("n") && n.attribute("NodeType") == Some("Nickname")).unwrap();
    assert!(methyl.descendants().any(|n| n.has_tag_name("n") && same("118.3 95.1", n.attribute("p"))), "{xml}");
    let alt = doc.descendants().find(|n| n.attribute("NodeType") == Some("AnonymousAlternativeGroup")).unwrap();
    assert_eq!(alt.children().filter(|n| n.has_tag_name("fragment")).count(), 2, "{xml}");
    // Inner bonds name inner nodes of the new file.
    for b in alt.descendants().filter(|n| n.has_tag_name("b")) {
        for k in ["B", "E"] {
            let id = b.attribute(k).unwrap();
            assert!(alt.descendants().any(|n| n.has_tag_name("n") && n.attribute("id") == Some(id)), "{k}={id}")
        }
    }
    // An edited label is Bondpaper's again.
    let mut d = Doc::parse(LABEL_DOC, "cdxml").unwrap();
    let i = d.atoms.iter().position(|a| a.e == "OMe").expect("OMe label");
    d.atoms[i].e = "OEt".into();
    let edited = d.cdxml();
    assert!(!edited.contains("118.3 95.1"), "{edited}");
}

#[test]
fn a_gel_plate_keeps_its_place_in_the_drawing_order() {
    let xml = r#"<CDXML BondLength="14.4"><page id="1" BoundingBox="0 0 540 720"
><graphic id="2" BoundingBox="40 190 260 410" Z="1" GraphicType="Rectangle" RectangleType="Filled"
/><gepplate id="3" Z="7" TopLeft="50 200" TopRight="250 200" BottomRight="250 400" BottomLeft="50 400" ShowBorders="yes" Transparent="no"
/><t id="4" p="60 420" Z="9"><s font="3" size="12" face="0">gel</s></t></page></CDXML>"#;
    let (out, back) = resaves(xml).unwrap();
    for out in [out, back] {
        let doc = parse(&out);
        let z = |tag: &str| doc.descendants().find(|n| n.has_tag_name(tag)).and_then(|n| n.attribute("Z")).unwrap().parse::<i64>().unwrap();
        assert!(z("graphic") < z("gepplate") && z("gepplate") < z("t"), "{out}");
    }
}
