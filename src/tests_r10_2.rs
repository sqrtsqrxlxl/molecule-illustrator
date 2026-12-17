//! R10-2: resave fidelity II. A Bondpaper save of a ChemDraw document keeps
//! the chemistry inside label nodes (the expanded structures of nicknames
//! and residues), the reaction schemes, the object tags and annotations and
//! the tables.
//!
//! [`compare`] extends `tests_r9_r::compare` with those checks; the gated
//! corpus test runs it over every CDXML ChemDraw installs, through CDXML and
//! through CDX (nothing is copied from those files). The fixtures here are
//! written by hand.
use crate::model::Doc;
use crate::tests_r9_r::{chemdraw_dir, compare_docs, nums, parse, resaves, same, walk};
use roxmltree::Node;
use std::collections::{BTreeMap, HashMap};
use std::path::PathBuf;

/// A position as text, to a tenth of a point.
fn at(v: &str) -> String {
    nums(v).iter().take(2).map(|x| format!("{}", (x * 10.).round() as i64)).collect::<Vec<_>>().join(",")
}

/// The text of the `<t>` children of `n`.
fn label_text(n: Node) -> String {
    n.children().filter(|c| c.has_tag_name("t")).flat_map(|t| t.descendants().filter_map(|x| x.text())).collect()
}

/// An object tag: its attributes but the id, and its texts with their
/// positions.
fn tag_sig(o: Node) -> String {
    let mut s: Vec<String> = o.attributes().filter(|a| a.name() != "id").map(|a| format!("{}={}", a.name(), a.value())).collect();
    s.sort();
    for t in o.children().filter(|c| c.has_tag_name("t")) {
        s.push(format!("t@{}:{}", at(t.attribute("p").unwrap_or("")), t.descendants().filter_map(|x| x.text()).collect::<String>()))
    }
    s.join(" ")
}

/// Object tags and annotations directly on `n`, sorted.
fn tags_of(n: Node) -> Vec<String> {
    let mut v: Vec<String> = n
        .children()
        .filter(|c| c.has_tag_name("objecttag") || c.has_tag_name("annotation"))
        .map(|c| if c.has_tag_name("objecttag") { tag_sig(c) } else { format!("annotation {}={}", c.attribute("Keyword").unwrap_or(""), c.attribute("Content").unwrap_or("")) })
        .collect();
    v.sort();
    v
}

/// Node attributes compared inside expanded structures.
const INNER_N: &[&str] = &["NodeType", "Element", "Charge", "NumHydrogens", "Isotope", "Radical", "GenericNickname", "ElementList"];
/// Bond attributes compared inside expanded structures.
const INNER_B: &[&str] = &["Order", "Display", "Display2", "BS"];

/// The chemistry of one expanded structure (fragment inside a label node):
/// nodes by position with their attributes, label text, tags and own
/// expanded structures; bonds by the positions of their ends (the same
/// whichever way round they are written) with their attributes.
fn frag_sig(f: Node) -> Vec<String> {
    let pos: HashMap<&str, String> = f.children().filter(|c| c.has_tag_name("n")).filter_map(|c| Some((c.attribute("id")?, at(c.attribute("p").unwrap_or(""))))).collect();
    let mut v = vec![];
    for c in f.children().filter(|c| c.is_element()) {
        match c.tag_name().name() {
            "n" => {
                let attrs: Vec<String> = INNER_N.iter().filter_map(|k| Some(format!("{k}={}", c.attribute(*k)?))).collect();
                v.push(format!("n {} {} t={:?} {:?} {:?}", pos[c.attribute("id").unwrap_or("")], attrs.join(" "), label_text(c), tags_of(c), inner_sig(c)))
            }
            "b" => {
                let end = |k: &str| c.attribute(k).and_then(|id| pos.get(id)).cloned().unwrap_or_else(|| "?".into());
                let (mut s, mut e) = (end("B"), end("E"));
                let mut attrs: Vec<(String, String)> = INNER_B.iter().filter_map(|k| Some((k.to_string(), c.attribute(*k)?.to_string()))).collect();
                if s > e {
                    std::mem::swap(&mut s, &mut e);
                    for a in attrs.iter_mut() {
                        a.1 = if a.1.ends_with("Begin") {
                            a.1.replace("Begin", "End")
                        } else if a.1.ends_with("End") {
                            a.1.replace("End", "Begin")
                        } else {
                            a.1.clone()
                        }
                    }
                }
                let attrs: Vec<String> = attrs.iter().map(|(k, x)| format!("{k}={x}")).collect();
                v.push(format!("b {s}-{e} {} {:?}", attrs.join(" "), tags_of(c)))
            }
            other => v.push(other.to_string()),
        }
    }
    v.sort();
    v
}

/// Every expanded structure of label node `n` (one per alternative).
fn inner_sig(n: Node) -> Vec<Vec<String>> {
    let mut v: Vec<Vec<String>> = n.children().filter(|c| c.has_tag_name("fragment")).map(frag_sig).collect();
    v.sort();
    v
}

/// The first difference of two expanded-structure lists, as a short label.
fn inner_diff(a: &[Vec<String>], b: &[Vec<String>]) -> Option<String> {
    if a == b {
        return None;
    }
    if a.len() != b.len() {
        return Some(format!("inner fragments {}->{}", a.len(), b.len()));
    }
    for (x, y) in a.iter().zip(b) {
        if x == y {
            continue;
        }
        if x.len() != y.len() {
            return Some("inner objects count".into());
        }
        for (p, q) in x.iter().zip(y) {
            if p != q {
                let kind = p.split(' ').next().unwrap_or("");
                // Name the first attribute that differs.
                let words = |s: &str| s.split(' ').map(String::from).collect::<Vec<_>>();
                let (wp, wq) = (words(p), words(q));
                let what = wp.iter().find(|w| !wq.contains(w)).or_else(|| wq.iter().find(|w| !wp.contains(w))).map_or("", |w| w.split('=').next().unwrap_or(""));
                let what = if wp.get(1) != wq.get(1) {
                    "place"
                } else if what.starts_with('[') || what.starts_with('"') || what.starts_with("t=") {
                    "label/tags"
                } else {
                    what
                };
                return Some(format!("inner {kind} {what}"));
            }
        }
    }
    Some("inner order".into())
}

/// How many groups `n` is in.
fn depth(n: Node) -> usize {
    n.ancestors().skip(1).filter(|a| a.has_tag_name("group")).count()
}

/// A fragment with atoms of its own.
fn atoms_in(g: Node) -> bool {
    g.has_tag_name("fragment") && g.children().any(|c| c.has_tag_name("n"))
}

/// Ids of the fragments and groups of `doc` with the drawn objects in them.
fn containers<'a>(doc: &'a roxmltree::Document<'a>) -> Vec<(Node<'a, 'a>, Vec<String>, Vec<String>)> {
    doc.descendants()
        .filter(|n| (n.has_tag_name("fragment") && !n.parent_element().is_some_and(|p| p.has_tag_name("n"))) || n.has_tag_name("group"))
        .map(|g| {
            let members: Vec<Node> = g
                .descendants()
                // (A fragment by its atoms: Bondpaper writes the captions and
                // shapes ChemDraw keeps in a fragment beside it. A fragment
                // of shapes only: by its shapes.)
                .filter(|x| if atoms_in(g) { x.has_tag_name("n") } else { matches!(x.tag_name().name(), "n" | "t" | "graphic" | "arrow" | "curve" | "bioshape") })
                .filter(|x| !x.ancestors().skip(1).any(|a| a.has_tag_name("n") || a.has_tag_name("objecttag")))
                .filter(|x| x.attribute("SupersededBy").is_none() && !crate::tests_r9_r::point_curve(x))
                .collect();
            let mut ids: Vec<String> = members.iter().filter_map(|x| x.attribute("id").map(String::from)).collect();
            ids.sort();
            let mut sigs: Vec<String> = members.iter().map(|x| member_sig(*x)).collect();
            sigs.sort();
            (g, ids, sigs)
        })
        .collect()
}

/// A drawn object by its kind and place.
fn member_sig(x: Node) -> String {
    let g = |k: &str| x.attribute(k).unwrap_or("");
    let v = match x.tag_name().name() {
        "n" | "t" => g("p").to_string(),
        "arrow" => format!("{} {}", g("Tail3D"), g("Head3D")),
        "curve" => g("CurvePoints").to_string(),
        _ => g("BoundingBox").to_string(),
    };
    let v: Vec<String> = nums(&v).iter().take(6).map(|x| ((x * 10.).round() as i64).to_string()).collect();
    format!("{} {}", x.tag_name().name(), v.join(","))
}

/// A chemical symbol: first point of its box, type, and its `<represent>`
/// links (attribute, object id).
type Symbol = (String, String, Vec<(String, String)>);

/// Extended comparison: `tests_r9_r::compare`, then expanded structures,
/// reaction schemes, object tags, annotations and table borders.
pub fn compare(orig: &str, out: &str) -> Vec<String> {
    let (a, b) = (parse(orig), parse(out));
    let (mut diffs, m) = compare_docs(&a, &b);
    let mut ids = m.ids.clone();
    // Expanded structures of paired label nodes.
    for (x, y) in &m.nodes {
        if let Some(d) = inner_diff(&inner_sig(*x), &inner_sig(*y)) {
            diffs.push(d)
        }
    }
    // Superseded legacy graphics stand for the arrow that supersedes them.
    for g in a.descendants().filter(|n| n.attribute("SupersededBy").is_some()) {
        if let (Some(id), Some(s)) = (g.attribute("id"), g.attribute("SupersededBy").and_then(|s| ids.get(s)).cloned()) {
            ids.entry(id.to_string()).or_insert(s);
        }
    }
    // Fragments and groups: the one holding the same objects (by place,
    // as deep; else by the ids paired so far).
    let (ca, cb) = (containers(&a), containers(&b));
    let mut taken = std::collections::HashSet::new();
    for (g, members, sigs) in &ca {
        let same = |h: &Node, own: &Vec<String>| h.tag_name() == g.tag_name() && !own.is_empty() && own == sigs && !taken.contains(&h.id());
        let by_place = cb.iter().filter(|(h, _, own)| same(h, own)).min_by_key(|(h, _, _)| depth(*h).abs_diff(depth(*g)));
        let best = by_place.or_else(|| {
            let mapped: Vec<&String> = members.iter().filter_map(|i| ids.get(i)).collect();
            if mapped.is_empty() {
                return None;
            }
            cb.iter()
                .filter(|(h, own, _)| h.tag_name() == g.tag_name() && mapped.iter().all(|i| own.contains(i)))
                .min_by_key(|(h, own, _)| (own.len(), depth(*h).abs_diff(depth(*g))))
        });
        if let (Some(id), Some((h, _, _))) = (g.attribute("id"), best) {
            taken.insert(h.id());
            if let Some(j) = h.attribute("id") {
                ids.entry(id.to_string()).or_insert(j.to_string());
            }
        }
    }
    // Object tags and annotations of fragments and groups.
    for (g, members, _) in &ca {
        let own = tags_of(*g);
        if own.is_empty() && members.is_empty() {
            continue;
        }
        let other = g.attribute("id").and_then(|i| ids.get(i)).and_then(|j| cb.iter().find(|(h, _, _)| h.attribute("id") == Some(j.as_str())));
        match other {
            Some((h, _, _)) => {
                if tags_of(*h) != own {
                    if std::env::var_os("R10_2_DEBUG").is_some() {
                        eprintln!("{:?} {own:?}\n -> {:?} {:?}", g.attribute("id"), h.attribute("id"), tags_of(*h))
                    }
                    diffs.push(format!("tags on {}", g.tag_name().name()))
                }
            }
            None if !own.is_empty() => diffs.push(format!("tags on lost {}", g.tag_name().name())),
            None => {}
        }
    }
    // Object tags and annotations of paired objects.
    for (x, y) in m.nodes.iter().chain(m.others.iter()).copied().chain(m.bonds.iter().map(|(x, y, _)| (*x, *y))) {
        let (p, q) = (tags_of(x), tags_of(y));
        if p != q {
            let lost = p.iter().find(|t| !q.contains(t)).or_else(|| q.iter().find(|t| !p.contains(t))).cloned().unwrap_or_default();
            let name = lost.split(' ').find(|w| w.starts_with("Name=") || w.starts_with("annotation")).unwrap_or("").to_string();
            diffs.push(format!("tags on {} {name}", x.tag_name().name()))
        }
    }
    // Every object tag and annotation of the document, by its parent's kind.
    let all = |doc: &roxmltree::Document| -> BTreeMap<String, usize> {
        let mut c = BTreeMap::new();
        for o in doc.descendants().filter(|o| o.has_tag_name("objecttag") || o.has_tag_name("annotation")) {
            let parent = o.parent_element().map_or("", |p| p.tag_name().name());
            let name = o.attribute("Name").or(o.attribute("Keyword")).unwrap_or("");
            *c.entry(format!("{} {name} on {parent}", o.tag_name().name())).or_default() += 1
        }
        c
    };
    let (ta, tb) = (all(&a), all(&b));
    for (k, v) in &ta {
        let w = tb.get(k).copied().unwrap_or(0);
        if w != *v {
            diffs.push(format!("count {k} {v}->{w}"))
        }
    }
    for k in tb.keys().filter(|k| !ta.contains_key(*k)) {
        diffs.push(format!("count +{k}"))
    }
    // Reaction schemes: the same steps with the same objects.
    let step_sig = |s: Node, map: Option<&HashMap<String, String>>| -> String {
        [
            "ReactionStepReactants",
            "ReactionStepProducts",
            "ReactionStepPlusses",
            "ReactionStepArrows",
            "ReactionStepObjectsAboveArrow",
            "ReactionStepObjectsBelowArrow",
        ]
        .iter()
        .map(|k| {
            let mut v: Vec<String> = s
                .attribute(*k)
                .unwrap_or("")
                .split_whitespace()
                .map(|i| match map {
                    Some(m) => m.get(i).cloned().unwrap_or_else(|| "?".into()),
                    None => i.to_string(),
                })
                .collect();
            v.sort();
            v.join(",")
        })
        .collect::<Vec<_>>()
        .join(";")
    };
    let schemes = |doc: &roxmltree::Document, map: Option<&HashMap<String, String>>| -> Vec<Vec<String>> {
        let mut v: Vec<Vec<String>> = doc
            .descendants()
            .filter(|n| n.has_tag_name("scheme"))
            .map(|s| {
                let mut st: Vec<String> = s.children().filter(|c| c.has_tag_name("step")).map(|c| step_sig(c, map)).collect();
                st.sort();
                st
            })
            .collect();
        v.sort();
        v
    };
    let (sa, sb) = (schemes(&a, Some(&ids)), schemes(&b, None));
    if sa != sb {
        if std::env::var_os("R10_2_DEBUG").is_some() {
            eprintln!("orig {sa:#?}\nout {sb:#?}")
        }
        if sa.len() != sb.len() {
            diffs.push(format!("schemes {}->{}", sa.len(), sb.len()))
        } else {
            diffs.push("scheme steps".into())
        }
    }
    // A label node keeps a label text of its own (R10 verification).
    for (x, y) in &m.nodes {
        if x.children().any(|c| c.has_tag_name("t")) && !y.children().any(|c| c.has_tag_name("t")) {
            diffs.push("label text lost".into())
        }
    }
    // Chemical symbols link what they linked (R10 verification): by the
    // first point of their box, each `<represent>` with its object paired.
    let symbols = |doc: &'_ roxmltree::Document<'_>| -> Vec<Symbol> {
        doc.descendants()
            .filter(|g| g.has_tag_name("graphic") && g.attribute("GraphicType") == Some("Symbol") && g.attribute("SupersededBy").is_none())
            .map(|g| {
                let mut reps: Vec<(String, String)> =
                    g.children().filter(|r| r.has_tag_name("represent")).map(|r| (r.attribute("attribute").unwrap_or("").to_string(), r.attribute("object").unwrap_or("").to_string())).collect();
                reps.sort();
                (at(g.attribute("BoundingBox").unwrap_or("")), g.attribute("SymbolType").unwrap_or("").to_string(), reps)
            })
            .collect()
    };
    let mut sy_b = symbols(&b);
    for (p, ty, reps) in symbols(&a) {
        let Some(k) = sy_b.iter().position(|(q, t, _)| *q == p && *t == ty) else { continue };
        let (_, _, theirs) = sy_b.remove(k);
        let mut mapped: Vec<(String, String)> = reps.iter().map(|(at, o)| (at.clone(), ids.get(o).cloned().unwrap_or_else(|| "?".into()))).collect();
        mapped.sort();
        if mapped != theirs {
            diffs.push(format!("symbol {ty} links"))
        }
    }
    // Table borders (cells are compared by `compare_docs`).
    let borders = |doc: &roxmltree::Document| doc.descendants().filter(|n| n.has_tag_name("border")).count();
    if borders(&a) != borders(&b) {
        diffs.push(format!("borders {}->{}", borders(&a), borders(&b)))
    }
    // Fragments of shapes only (`tests_r9_r` counts those with atoms).
    let shape_fragments = |doc: &roxmltree::Document| {
        doc.descendants()
            .filter(|f| f.has_tag_name("fragment") && !f.parent_element().is_some_and(|p| p.has_tag_name("n")))
            .filter(|f| !f.children().any(|c| c.has_tag_name("n")) && f.children().any(|c| c.is_element()))
            .count()
    };
    if shape_fragments(&a) != shape_fragments(&b) {
        diffs.push(format!("shape fragments {}->{}", shape_fragments(&a), shape_fragments(&b)))
    }
    diffs
}

/// Every installed ChemDraw CDXML, resaved by Bondpaper as CDXML and as
/// CDX, compared with the extended comparator (skipped without ChemDraw).
/// With `R10_2_REPORT` set, the per-file differences are written there.
#[test]
fn chemdraw_corpus_keeps_inner_chemistry_schemes_and_tags() {
    let Some(dir) = chemdraw_dir() else { return };
    let mut files = vec![];
    walk(&dir, &mut files);
    files.sort();
    let mut report = String::new();
    let mut totals: BTreeMap<String, usize> = BTreeMap::new();
    let mut differing = 0;
    let only = std::env::var("R10_2_ONLY").ok();
    for p in &files {
        if only.as_ref().is_some_and(|o| !p.to_string_lossy().contains(o.as_str())) {
            continue;
        }
        let Ok(orig) = std::fs::read_to_string(p) else { continue };
        let mut all: BTreeMap<String, usize> = BTreeMap::new();
        match resaves(&orig) {
            Ok((xml, back)) => {
                if let Some(out) = std::env::var_os("R10_2_OUT") {
                    let name = p.strip_prefix(&dir).unwrap_or(p).to_string_lossy().replace(['\\', '/', ' '], "_");
                    std::fs::write(PathBuf::from(&out).join(&name), &xml).unwrap();
                    std::fs::write(PathBuf::from(&out).join(name.clone() + ".cdx.cdxml"), &back).unwrap();
                    if std::env::var_os("R10_2_ORIG").is_some() {
                        std::fs::write(PathBuf::from(&out).join(name + ".orig"), &orig).unwrap();
                    }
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
    if let Some(out) = std::env::var_os("R10_2_REPORT") {
        std::fs::write(out, format!("{summary}\n{report}")).unwrap();
    }
    println!("{summary}");
    assert_eq!(differing, 0, "{summary}");
}

/// Compares each original in `R10_2_ORIGS` with the resave of the same
/// name in `R10_2_RESAVES` (for checking older resaves by hand).
#[test]
#[ignore]
fn compare_resave_folder() {
    let (Ok(origs), Ok(saves)) = (std::env::var("R10_2_ORIGS"), std::env::var("R10_2_RESAVES")) else { return };
    let mut totals: BTreeMap<String, usize> = BTreeMap::new();
    for e in std::fs::read_dir(&origs).unwrap().flatten() {
        let Ok(out) = std::fs::read_to_string(PathBuf::from(&saves).join(e.file_name())) else { continue };
        let orig = std::fs::read_to_string(e.path()).unwrap();
        let d = compare(&orig, &out);
        if !d.is_empty() {
            println!("{}: {d:?}", e.file_name().to_string_lossy());
        }
        for x in d {
            *totals.entry(x).or_default() += 1
        }
    }
    println!("{totals:#?}");
}

// ------------------------------------------------------------------ fixtures
//
// Written by hand in ChemDraw's CDXML vocabulary.

/// Both resaves of `xml` (CDXML, and CDXML through CDX) compare equal.
fn resaves_like(xml: &str) -> (String, String) {
    let (out, back) = resaves(xml).unwrap();
    assert_eq!(compare(xml, &out), Vec::<String>::new(), "{out}");
    assert_eq!(compare(xml, &back), Vec::<String>::new(), "{back}");
    (out, back)
}

/// A residue nickname whose expanded structure has a wedge, a hashed
/// wedge, an anion, an ammonium with its label and a carbon-13.
const RESIDUE_DOC: &str = r#"<CDXML BondLength="14.4"><page id="1" BoundingBox="0 0 540 720"
><fragment id="2" Z="1"><n id="3" p="100 100" Z="2"/><n id="4" p="112.47 107.2" Z="3" NodeType="Nickname"
><fragment id="5"><n id="6" p="112.47 107.2"/><n id="7" p="124.94 100" Element="8" Charge="-1"/><n id="8" p="112.47 121.6" Element="7" NumHydrogens="3" Charge="1"
><t p="109 125"><s font="3" size="10" face="96">NH3</s></t></n><n id="9" p="100 114.4" Isotope="13"/><n id="10" p="100 100" NodeType="ExternalConnectionPoint"
/><b id="11" B="6" E="7"/><b id="12" B="6" E="8" Display="WedgeBegin"/><b id="13" B="9" E="6" Display="WedgedHashEnd"/><b id="14" B="10" E="6"/></fragment
><t p="109 111"><s font="3" size="10" face="96">Xaa</s></t></n><b id="15" Z="4" B="3" E="4"/></fragment></page></CDXML>"#;

#[test]
fn a_label_keeps_the_stereo_charges_and_labels_inside_it() {
    let (out, back) = resaves_like(RESIDUE_DOC);
    for x in [&out, &back] {
        let doc = parse(x);
        let label = doc.descendants().find(|n| n.has_tag_name("n") && n.attribute("NodeType") == Some("Nickname")).expect(x);
        let inner: Vec<_> = label.descendants().filter(|n| n.has_tag_name("b") || n.has_tag_name("n")).collect();
        let has = |k: &str, v: &str| inner.iter().filter(|n| n.attribute(k) == Some(v)).count();
        assert_eq!(has("Display", "WedgeBegin"), 1, "{x}");
        assert_eq!(has("Display", "WedgedHashEnd"), 1, "{x}");
        assert_eq!((has("Charge", "-1"), has("Charge", "1"), has("Isotope", "13"), has("NumHydrogens", "3")), (1, 1, 1, 1), "{x}");
        assert!(label.descendants().any(|t| t.text() == Some("NH3")), "{x}");
    }
    // The comparator sees each loss.
    for (from, to, what) in [
        (r#" Display="WedgeBegin""#, "", "inner b"),
        (r#" Charge="-1""#, "", "inner n"),
        (r#" Isotope="13""#, r#" Isotope="14""#, "inner n"),
        (">NH3<", ">NH2<", "inner n"),
    ] {
        let lost = out.replacen(from, to, 1);
        assert_ne!(lost, out, "{from}");
        let d = compare(RESIDUE_DOC, &lost);
        assert!(d.iter().any(|x| x.starts_with(what)), "{from}: {d:?}");
    }
}

/// Two reaction schemes: a group of two molecules to a fragment of one
/// shape over a legacy line graphic that an arrow supersedes, with a
/// caption below it; and a product-only step on a second arrow.
const SCHEME_DOC: &str = r#"<CDXML BondLength="14.4"><page id="1" BoundingBox="0 0 540 720"
><group id="20" Z="1"><fragment id="2" Z="2"><n id="3" p="100 100" Z="3"/><n id="4" p="112.47 107.2" Z="4"/><b id="5" Z="5" B="3" E="4"/></fragment
><fragment id="7" Z="6"><n id="8" p="100 130" Z="7" Element="8"/></fragment></group
><t id="6" p="150 120" Z="8"><s font="3" size="10" face="0">heat</s></t
><fragment id="30" Z="9"><graphic id="31" Z="10" BoundingBox="230 100 200 100" GraphicType="Oval" OvalType="Circle" Center3D="200 100 0" MajorAxisEnd3D="230 100 0" MinorAxisEnd3D="200 130 0"/></fragment
><graphic id="40" SupersededBy="41" Z="11" BoundingBox="180 100 140 100" GraphicType="Line" ArrowType="FullHead" HeadSize="1000"
/><arrow id="41" Z="12" FillType="None" ArrowheadHead="Full" ArrowheadType="Solid" HeadSize="1000" ArrowheadCenterSize="875" ArrowheadWidth="250" Head3D="180 100 0" Tail3D="140 100 0"
/><arrow id="50" Z="13" FillType="None" ArrowheadHead="Full" ArrowheadType="Solid" HeadSize="1000" ArrowheadCenterSize="875" ArrowheadWidth="250" Head3D="260 160 0" Tail3D="200 160 0"
/><scheme id="60"><step id="61" ReactionStepReactants="20" ReactionStepProducts="30" ReactionStepArrows="40" ReactionStepObjectsBelowArrow="6"/></scheme
><scheme id="62"><step id="63" ReactionStepProducts="30" ReactionStepArrows="50"/></scheme></page></CDXML>"#;

#[test]
fn reaction_schemes_survive_with_legacy_arrows_groups_and_shape_fragments() {
    let (out, back) = resaves_like(SCHEME_DOC);
    for x in [&out, &back] {
        let doc = parse(x);
        let by_id = |id: &str| doc.descendants().find(|n| n.attribute("id") == Some(id) && !n.has_tag_name("font"));
        let steps: Vec<_> = doc.descendants().filter(|n| n.has_tag_name("step")).collect();
        assert_eq!(steps.len(), 2, "{x}");
        assert_eq!(doc.descendants().filter(|n| n.has_tag_name("scheme")).count(), 2, "{x}");
        let first = steps.iter().find(|s| s.attribute("ReactionStepReactants").is_some()).expect(x);
        // The group of both molecules, the shape's own fragment, the arrow
        // that superseded the line, the caption.
        let group = by_id(first.attribute("ReactionStepReactants").unwrap()).unwrap();
        assert!(group.has_tag_name("group") && group.descendants().filter(|n| n.has_tag_name("n")).count() == 3, "{x}");
        let product = by_id(first.attribute("ReactionStepProducts").unwrap()).unwrap();
        assert!(product.has_tag_name("fragment") && product.children().any(|c| c.has_tag_name("graphic") && c.attribute("GraphicType") == Some("Oval")), "{x}");
        assert!(product.attribute("Z").is_some(), "{x}");
        let arrow = by_id(first.attribute("ReactionStepArrows").unwrap()).unwrap();
        assert!(arrow.has_tag_name("arrow") && same("180 100 0", arrow.attribute("Head3D")), "{x}");
        let below = by_id(first.attribute("ReactionStepObjectsBelowArrow").unwrap()).unwrap();
        assert!(below.has_tag_name("t") && below.descendants().any(|t| t.text() == Some("heat")), "{x}");
        let second = steps.iter().find(|s| s.attribute("ReactionStepReactants").is_none()).unwrap();
        assert_eq!(second.attribute("ReactionStepProducts"), first.attribute("ReactionStepProducts"), "{x}");
        for m in ["BondpaperKeep", "BondpaperWrap", "BondpaperGeo", "BondpaperLayer", "BondpaperZ", "BondpaperSig"] {
            assert!(!x.contains(m), "{m}: {x}")
        }
    }
    // An arrow moved in Bondpaper: its scheme is Bondpaper's again (not
    // ChemDraw's as well), the other stays ChemDraw's.
    let mut d = doc(SCHEME_DOC);
    let far = (0..d.arrows.len()).max_by(|&i, &j| d.arrows[i].1.y.total_cmp(&d.arrows[j].1.y)).unwrap();
    d.arrows[far].0 += eframe::egui::vec2(0., 30.);
    d.arrows[far].1 += eframe::egui::vec2(0., 30.);
    let moved = d.cdxml();
    let doc = parse(&moved);
    let mut arrows: Vec<&str> = doc.descendants().filter(|n| n.has_tag_name("step")).filter_map(|s| s.attribute("ReactionStepArrows")).collect();
    let n = arrows.len();
    arrows.sort_unstable();
    arrows.dedup();
    assert_eq!(arrows.len(), n, "one step per arrow: {moved}");
    assert!(doc.descendants().any(|s| s.has_tag_name("step") && s.attribute("ReactionStepReactants").is_some()), "{moved}");
    for a in arrows {
        assert!(doc.descendants().any(|n| n.has_tag_name("arrow") && n.attribute("id") == Some(a)), "{a}: {moved}")
    }
    // The comparator sees a lost scheme.
    let lost = out.replacen("<scheme", "<schemx", 1).replacen("</scheme>", "</schemx>", 1);
    assert!(compare(SCHEME_DOC, &lost).iter().any(|x| x.starts_with("schemes 2->1")), "{lost}");
}

/// An E/Z indicator on a double bond, Annotate entries on a shape and on
/// a group (with the group's GUID), and a document annotation on the page.
const TAG_DOC: &str = r#"<CDXML BondLength="14.4" ShowBondStereo="yes"><page id="1" BoundingBox="0 0 540 720"
><group id="70" Z="1"><objecttag TagType="Unknown" Visible="no" Name="Other Info"/><annotation Keyword="GUID" Content="0a1b2c3d"/><fragment id="2" Z="2"
><n id="3" p="100 100" Z="3"/><n id="4" p="112.47 107.2" Z="4"/><n id="5" p="124.94 100" Z="5"/><n id="6" p="137.41 107.2" Z="6"
/><b id="7" Z="7" B="3" E="4"/><b id="8" Z="8" B="4" E="5" Order="2"><objecttag TagType="Unknown" Name="stereo"><t p="116 98" BoundingBox="116 92 126 100" CaptionLineHeight="variable"><s font="3" size="7.5" face="2">(E)</s></t></objecttag></b
><b id="9" Z="9" B="5" E="6"/></fragment></group
><graphic id="80" Z="10" BoundingBox="300 300 200 250" GraphicType="Rectangle"><objecttag TagType="Unknown" Visible="no" Name="Name"/><objecttag id="81" TagType="Unknown" Visible="no" Name="Description"/></graphic
><annotation Keyword="Name" Content="Butene"/></page></CDXML>"#;

/// The `<t>` position of the "(E)" tag of the written double bond.
fn tag_at(x: &str) -> Option<Vec<f64>> {
    let doc = parse(x);
    let b = doc.descendants().find(|n| n.has_tag_name("b") && n.attribute("Order") == Some("2"))?;
    let t = b.children().find(|c| c.has_tag_name("objecttag"))?.descendants().find(|c| c.has_tag_name("t"))?;
    (t.descendants().any(|s| s.text() == Some("(E)"))).then(|| nums(t.attribute("p").unwrap_or("")))
}

#[test]
fn object_tags_and_annotations_of_bonds_shapes_groups_and_page_survive() {
    let (out, back) = resaves_like(TAG_DOC);
    for x in [&out, &back] {
        assert_eq!(tag_at(x), Some(vec![116., 98.]), "{x}");
        let doc = parse(x);
        let group = doc.descendants().find(|n| n.has_tag_name("group")).unwrap();
        assert!(group.children().any(|c| c.has_tag_name("annotation") && c.attribute("Content") == Some("0a1b2c3d")), "{x}");
        assert!(group.children().any(|c| c.has_tag_name("objecttag") && c.attribute("Name") == Some("Other Info")), "{x}");
        let rect = doc.descendants().find(|n| n.attribute("GraphicType") == Some("Rectangle")).unwrap();
        assert_eq!(rect.children().filter(|c| c.has_tag_name("objecttag")).count(), 2, "{x}");
        let page = doc.root_element().children().find(|n| n.has_tag_name("page")).unwrap();
        assert!(page.children().any(|c| c.has_tag_name("annotation") && c.attribute("Content") == Some("Butene")), "{x}");
        assert!(!doc.root_element().children().any(|c| c.has_tag_name("annotation")), "{x}");
        // (The CDX reader names an object without an id 0.)
        let ids: Vec<&str> = doc.descendants().filter(|n| !n.has_tag_name("font")).filter_map(|n| n.attribute("id")).filter(|i| *i != "0").collect();
        assert_eq!(ids.iter().collect::<std::collections::HashSet<_>>().len(), ids.len(), "unique ids: {x}");
    }
    // The molecule moved as a whole: the indicator moves with its bond.
    let first_node = |x: &str| parse(x).descendants().find(|n| n.has_tag_name("n")).and_then(|n| n.attribute("p").map(nums)).unwrap();
    let mut d = doc(TAG_DOC);
    let before = first_node(&out);
    for a in &mut d.atoms {
        a.p += eframe::egui::vec2(10., 5.)
    }
    let moved = d.cdxml();
    let after = first_node(&moved);
    let at = tag_at(&moved).expect(&moved);
    assert!((at[0] - 116. - (after[0] - before[0])).abs() < 0.02 && (at[1] - 98. - (after[1] - before[1])).abs() < 0.02, "{at:?} {moved}");
    // The rectangle moved: its Annotate entries stay.
    let mut d = doc(TAG_DOC);
    for f in &mut d.figures {
        f.center += eframe::egui::vec2(20., 0.)
    }
    let moved = d.cdxml();
    let doc2 = parse(&moved);
    let rect = doc2.descendants().find(|n| n.attribute("GraphicType") == Some("Rectangle")).unwrap();
    assert_eq!(rect.children().filter(|c| c.has_tag_name("objecttag")).count(), 2, "{moved}");
    // The double bond made single: ChemDraw's indicator is not written.
    let mut d = doc(TAG_DOC);
    let k = d.bonds.iter().position(|b| b.2 == 2).unwrap();
    d.bonds[k].2 = 1;
    let edited = d.cdxml();
    assert!(!edited.contains("(E)"), "{edited}");
    // Ungrouped: the group's entries go with it.
    let mut d = doc(TAG_DOC);
    d.groups.clear();
    let ungrouped = d.cdxml();
    assert!(!ungrouped.contains("0a1b2c3d") && !ungrouped.contains("Other Info"), "{ungrouped}");
}

/// A ChemDraw table whose cell holds a stereocentre with its shown
/// descriptor.
const CELL_DOC: &str = r#"<CDXML BondLength="14.4" ShowAtomStereo="yes"><page id="1" BoundingBox="0 0 540 720"
><table id="10" BoundingBox="10 40 210 120" Z="1"><page id="11" BoundingBox="10 40 210 120" BoundsInParent="10 40 210 120"
><fragment id="12" Z="1"><n id="13" p="60 40" Z="2" Geometry="Tetrahedral" AS="R" BondOrdering="20 21 22"
><objecttag TagType="Unknown" Name="stereo"><t p="62 36" BoundingBox="62 30 70 37" CaptionLineHeight="variable"><s font="3" size="7.5" face="2">(R)</s></t></objecttag></n
><n id="14" p="72.47 47.2" Z="3" Element="8"/><n id="15" p="47.53 47.2" Z="4" Element="17"/><n id="16" p="60 25.6" Z="5" Element="9"/><b id="20" Z="6" B="13" E="14" Display="WedgeBegin"/><b id="21" Z="7" B="13" E="15"/><b id="22" Z="8" B="13" E="16"/></fragment
><border id="30" LineWidth="1" Side="left"/><border id="31" LineWidth="1" Side="top"/></page></table></page></CDXML>"#;

#[test]
fn table_cells_keep_their_nodes_stereo_tags() {
    let (out, back) = resaves_like(CELL_DOC);
    for x in [&out, &back] {
        let doc = parse(x);
        let cell = doc.descendants().find(|n| n.has_tag_name("page") && n.parent_element().is_some_and(|p| p.has_tag_name("table"))).expect(x);
        let tags: Vec<_> = cell.descendants().filter(|n| n.has_tag_name("objecttag") && n.attribute("Name") == Some("stereo")).collect();
        assert_eq!(tags.len(), 1, "{x}");
        assert!(tags[0].descendants().any(|t| t.text() == Some("(R)")), "{x}");
        assert_eq!(cell.children().filter(|n| n.has_tag_name("border")).count(), 2, "{x}");
    }
}

/// Kept schemes, object tags, group children, shape fragments and bond
/// ends of a `.bond` file set to hostile values still give a sound file
/// without private markers.
#[test]
fn hostile_kept_schemes_and_tags_in_a_bond_file_are_harmless() {
    const HOSTILE: &[&str] = &[
        "",
        "nan",
        "1e39",
        "0",
        "18446744073709551615",
        "nan nan nan nan",
        "1 2 3 4",
        "<",
        "&amp;",
        "</b><x>",
        "<w>",
        "<fragment><fragment/></fragment>",
        "<objecttag Name=\"stereo\"><t p=\"nan inf\"/></objecttag>",
        "<objecttag id=\"5\" B=\"5 5\"><t p=\"1e38 1e38\" BoundingBox=\"1 2\"/></objecttag><annotation Keyword=\"&lt;\"/>",
        "<scheme><step ReactionStepArrows=\"1 1 1\" ReactionStepReactants=\"&lt; 0\"/></scheme>",
        "<scheme><step/><step ReactionStepArrows=\"\"/></scheme>",
        "<scheme></step></scheme>",
    ];
    for base in [SCHEME_DOC, TAG_DOC, CELL_DOC, RESIDUE_DOC] {
        let json: serde_json::Value = serde_json::to_value(doc(base)).unwrap();
        // The kept values R10-2 added.
        let mut spots: Vec<Vec<String>> = vec![];
        if let Some(list) = json["source"]["schemes"].as_array() {
            spots.extend((0..list.len()).map(|i| vec!["schemes".into(), i.to_string()]))
        }
        if let Some(sets) = json["source"]["sets"].as_object() {
            for (h, set) in sets {
                for (i, e) in set.as_array().into_iter().flatten().enumerate() {
                    if matches!(e[0].as_str(), Some("@tags" | "@children" | "@wrap" | "@ends" | "@id")) {
                        spots.push(vec!["sets".into(), h.clone(), i.to_string(), "1".into()])
                    }
                }
            }
        }
        assert!(!spots.is_empty());
        for path in &spots {
            for bad in HOSTILE {
                let mut v = json.clone();
                let mut at = &mut v["source"];
                for k in path {
                    at = match at {
                        serde_json::Value::Array(a) => &mut a[k.parse::<usize>().unwrap()],
                        x => &mut x[k.as_str()],
                    };
                }
                *at = serde_json::Value::String((*bad).into());
                let what = format!("{path:?} = {bad:?}");
                let Ok(d) = Doc::parse(&v.to_string(), "bond") else { continue };
                let xml = d.cdxml();
                let back = Doc::parse(&xml, "cdxml").unwrap_or_else(|e| panic!("{what}: {e}\n{xml}"));
                back.validate().unwrap_or_else(|e| panic!("{what}: {e}"));
                for m in ["BondpaperKeep", "BondpaperLayer", "BondpaperZ", "BondpaperGeo", "BondpaperSig", "BondpaperWrap"] {
                    assert!(!xml.contains(m), "{what}: {m}");
                }
                let _ = d.to_cdx();
            }
        }
    }
}

fn doc(s: &str) -> Doc {
    Doc::parse(s, "cdxml").unwrap()
}
