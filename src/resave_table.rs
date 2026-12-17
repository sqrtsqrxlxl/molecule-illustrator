//! ChemDraw tables written back as tables (R9-R).
//!
//! A ChemDraw `<table>` is a grid of cells, each a nested `<page>` with its
//! own contents (structures, captions, shapes) in cell coordinates and its
//! borders. Bondpaper reads the contents as free objects at their place on
//! the page and the borders as lines (`cdxml_compat::normalize`).
//!
//! On reading, [`read`] keeps each table's attributes and, per cell, its
//! attributes, its offset on the page, the ids of everything in it and the
//! children Bondpaper does not draw (borders, annotations), verbatim. On
//! writing, `resave::finish` marks every page object whose kept parts all
//! come from one cell ([`members`]), and [`rebuild`] moves those objects back
//! into their cell, in cell coordinates, and writes the table at the place
//! of its first object. The border lines are dropped for the cell's own
//! borders. A table none of whose objects is left is not written.
use crate::files::escape;
use serde::{Deserialize, Serialize};
use std::collections::{HashMap, HashSet};

/// What a ChemDraw table keeps for writing it back.
#[derive(Clone, Debug, Default, PartialEq, Serialize, Deserialize)]
#[serde(default)]
pub struct KeptTable {
    /// Attributes of the `<table>` (without its id).
    pub attrs: Vec<(String, String)>,
    pub cells: Vec<KeptCell>,
}

/// One cell (`<page>` inside the table).
#[derive(Clone, Debug, Default, PartialEq, Serialize, Deserialize)]
#[serde(default)]
pub struct KeptCell {
    /// Attributes of the cell page (without its id).
    pub attrs: Vec<(String, String)>,
    /// Where the cell's coordinates start on the page.
    pub off: (f64, f64),
    /// Ids of every element in the cell.
    pub ids: Vec<String>,
    /// Children Bondpaper does not draw, as written (annotations).
    pub extra: Vec<String>,
    /// The cell's borders (read as lines): id and attributes.
    pub borders: Vec<(String, Vec<(String, String)>)>,
}

/// Prefix of a colour attribute kept as its colour ("@rgb:r g b"), since
/// colour indexes name the colour table of the file they are in.
const RGB: &str = "@rgb:";

fn is_colour(name: &str) -> bool {
    matches!(name, "color" | "bgcolor")
}

/// The colour table of a CDXML document (index 2 onwards).
fn palette(doc: &roxmltree::Document) -> Vec<[u8; 3]> {
    let Some(t) = doc.root_element().children().find(|n| n.has_tag_name("colortable")) else { return vec![] };
    let c = |n: roxmltree::Node, k: &str| (n.attribute(k).and_then(|v| v.parse::<f32>().ok()).unwrap_or(0.).clamp(0., 1.) * 255.).round() as u8;
    t.children().filter(|n| n.has_tag_name("color")).map(|n| [c(n, "r"), c(n, "g"), c(n, "b")]).collect()
}

/// Element `n`'s attributes without its id, colours as colours.
fn attrs_of(n: roxmltree::Node, colors: &[[u8; 3]]) -> Vec<(String, String)> {
    n.attributes()
        .filter(|a| a.name() != "id")
        .filter_map(|a| {
            let v = if is_colour(a.name()) {
                let rgb = match a.value().trim().parse::<usize>().ok()? {
                    0 => [0, 0, 0],
                    1 => [255, 255, 255],
                    k => *colors.get(k - 2)?,
                };
                format!("{RGB}{} {} {}", rgb[0], rgb[1], rgb[2])
            } else {
                a.value().to_string()
            };
            Some((a.name().to_string(), v))
        })
        .collect()
}

/// Elements a cell holds that Bondpaper reads as objects.
const CONTENT: &[&str] = &["fragment", "t", "group", "graphic", "arrow", "curve", "bioshape", "embeddedobject", "plasmidmap", "spectrum", "tlcplate", "gepplate", "altgroup", "bracketedgroup"];

/// Most tables (a guard for hand-edited `.bond` files).
const MAX_TABLES: usize = 64;

/// The tables on the top page of the file as written (`original`).
pub fn read(original: &roxmltree::Document) -> Vec<KeptTable> {
    let Some(page) = original.root_element().children().find(|n| n.has_tag_name("page")) else { return vec![] };
    let colors = palette(original);
    let mut out = vec![];
    for t in page.children().filter(|n| n.has_tag_name("table") && n.children().any(|c| c.has_tag_name("page"))).take(MAX_TABLES) {
        let mut table = KeptTable {
            attrs: attrs_of(t, &colors),
            cells: vec![],
        };
        for c in t.children().filter(|c| c.has_tag_name("page")) {
            let b: Vec<f64> = c.attribute("BoundsInParent").unwrap_or("").split_whitespace().filter_map(|x| x.parse().ok()).collect();
            let off = if b.len() == 4 && b.iter().all(|x| x.is_finite()) { (b[0], b[1]) } else { (0., 0.) };
            let mut cell = KeptCell {
                attrs: attrs_of(c, &colors),
                off,
                ..Default::default()
            };
            let text = original.input_text();
            for x in c.children().filter(|x| x.is_element()) {
                let tag = x.tag_name().name();
                if tag == "border" {
                    if let Some(id) = x.attribute("id") {
                        cell.borders.push((id.to_string(), attrs_of(x, &colors)))
                    }
                } else if CONTENT.contains(&tag) {
                    cell.ids.extend(x.descendants().filter_map(|e| e.attribute("id")).map(String::from))
                } else {
                    cell.extra.push(text[x.range()].to_string())
                }
            }
            table.cells.push(cell)
        }
        out.push(table)
    }
    out
}

/// Marker value for page object `node` of the file being written: the
/// cell `"t c"` its kept parts come from, `"t c b<i>"` for the line of
/// border `i` of that cell, or none. `ids` gives the original id of each
/// element written from a kept object.
/// `moved` lists objects changed since they were read: a border line moved
/// or restyled (or a second copy of one) stays a line of its own.
pub fn members<'a>(
    page: roxmltree::Node<'a, 'a>,
    tables: &[KeptTable],
    ids: &HashMap<roxmltree::NodeId, String>,
    moved: &HashSet<roxmltree::NodeId>,
) -> HashMap<roxmltree::NodeId, String> {
    let mut out = HashMap::new();
    if tables.is_empty() {
        return out;
    }
    let mut cell_of: HashMap<&str, (usize, usize)> = HashMap::new();
    let mut border_of: HashMap<&str, (usize, usize, usize)> = HashMap::new();
    for (ti, t) in tables.iter().enumerate() {
        for (ci, c) in t.cells.iter().enumerate() {
            for id in &c.ids {
                cell_of.insert(id, (ti, ci));
            }
            for (bi, (id, _)) in c.borders.iter().enumerate() {
                border_of.insert(id, (ti, ci, bi));
            }
        }
    }
    let mut used: HashSet<(usize, usize, usize)> = HashSet::new();
    for child in page.children().filter(|c| c.is_element()) {
        let own = ids.get(&child.id());
        if let Some(&(t, c, b)) = own.and_then(|id| border_of.get(id.as_str())) {
            if child.has_tag_name("graphic") && !moved.contains(&child.id()) && used.insert((t, c, b)) {
                out.insert(child.id(), format!("{t} {c} b{b}"));
            }
            continue;
        }
        let hits: HashSet<(usize, usize)> = child.descendants().filter_map(|x| ids.get(&x.id())).filter_map(|id| cell_of.get(id.as_str()).copied()).collect();
        let outside = child.descendants().any(|x| ids.get(&x.id()).is_some_and(|id| !cell_of.contains_key(id.as_str())));
        if hits.len() == 1 && !outside {
            let (t, c) = hits.into_iter().next().unwrap();
            out.insert(child.id(), format!("{t} {c}"));
        }
    }
    out
}

/// Marker attribute naming an object's cell in the text `finish` writes.
pub const MARK: &str = "BondpaperTableCell";

/// Moves the marked page objects of `xml` back into their tables (see the
/// module notes). `zs` gives each table's `Z`.
pub fn rebuild(xml: String, tables: &[KeptTable], zs: &[i64]) -> String {
    if tables.is_empty() || !xml.contains(MARK) {
        return xml;
    }
    let opts = roxmltree::ParsingOptions { allow_dtd: true, nodes_limit: 4_000_000 };
    let Ok(doc) = roxmltree::Document::parse_with_options(&xml, opts) else { return xml };
    let Some(page) = doc.root_element().children().find(|n| n.has_tag_name("page")) else { return xml };
    // Contents per cell, borders found, and where each table goes.
    let mut cells: Vec<Vec<Vec<String>>> = tables.iter().map(|t| vec![vec![]; t.cells.len()]).collect();
    let mut found: HashSet<(usize, usize, usize)> = HashSet::new();
    let mut at: Vec<Option<usize>> = vec![None; tables.len()];
    let mut cut: Vec<(usize, usize)> = vec![];
    let mut next_id = doc.descendants().filter_map(|n| n.attribute("id")?.parse::<u64>().ok()).max().unwrap_or(0) + 1;
    for child in page.children().filter(|c| c.is_element()) {
        let Some(m) = child.attribute(MARK) else { continue };
        let v: Vec<&str> = m.split_whitespace().collect();
        let (Some(t), Some(c)) = (v.first().and_then(|x| x.parse::<usize>().ok()), v.get(1).and_then(|x| x.parse::<usize>().ok())) else { continue };
        if t >= tables.len() || c >= tables[t].cells.len() {
            continue;
        }
        cut.push((child.range().start, child.range().end));
        at[t] = Some(at[t].map_or(child.range().start, |a: usize| a.min(child.range().start)));
        match v.get(2).and_then(|b| b.strip_prefix('b')).and_then(|b| b.parse::<usize>().ok()) {
            Some(b) => {
                found.insert((t, c, b));
            }
            None => {
                let off = tables[t].cells[c].off;
                let mut s = String::new();
                write_shifted(child, (-off.0, -off.1), &mut s);
                cells[t][c].push(s)
            }
        }
    }
    // Bondpaper reads a cell's annotations as the document's: each is
    // written back in its cell instead (while the document still has it).
    // (After the page, or on it when the document had its own there.)
    let mut doc_notes: Vec<(String, String, (usize, usize))> = doc
        .root_element()
        .children()
        .chain(page.children())
        .filter(|n| n.has_tag_name("annotation"))
        .map(|n| (n.attribute("Keyword").unwrap_or("").to_string(), n.attribute("Content").unwrap_or("").to_string(), (n.range().start, n.range().end)))
        .collect();
    let mut take_note = |x: &str| -> bool {
        let opts = roxmltree::ParsingOptions { allow_dtd: true, nodes_limit: 100_000 };
        let Ok(d) = roxmltree::Document::parse_with_options(x, opts) else { return true };
        let n = d.root_element();
        if !n.has_tag_name("annotation") {
            return true;
        }
        let key = (n.attribute("Keyword").unwrap_or(""), n.attribute("Content").unwrap_or(""));
        match doc_notes.iter().position(|a| (a.0.as_str(), a.1.as_str()) == key) {
            Some(k) => {
                cut.push(doc_notes.remove(k).2);
                true
            }
            None => false,
        }
    };
    // Colours: indexes into this file's colour table, new ones added.
    let mut colors = palette(&doc);
    let known = colors.len();
    let mut index = |v: &str| -> String {
        let Some(rgb) = v.strip_prefix(RGB) else { return v.to_string() };
        let c: Vec<u8> = rgb.split_whitespace().filter_map(|x| x.parse().ok()).collect();
        let c = [c.first().copied().unwrap_or(0), c.get(1).copied().unwrap_or(0), c.get(2).copied().unwrap_or(0)];
        let k = colors.iter().position(|x| *x == c).unwrap_or_else(|| {
            colors.push(c);
            colors.len() - 1
        });
        (k + 2).to_string()
    };
    let mut tag = |name: &str, id: u64, attrs: &[(String, String)], z: Option<i64>| -> String {
        let mut s = format!(r#"<{name} id="{id}""#);
        // A table read without a Z gets one (R9 review).
        if let (Some(z), false) = (z, attrs.iter().any(|a| a.0 == "Z")) {
            s += &format!(r#" Z="{z}""#);
        }
        for (k, v) in attrs {
            let v = match (k.as_str(), z) {
                ("Z", Some(z)) => z.to_string(),
                _ => index(v),
            };
            s += &format!(r#" {k}="{}""#, escape(&v));
        }
        s
    };
    let mut inserts: Vec<(usize, String)> = vec![];
    for (ti, t) in tables.iter().enumerate() {
        let Some(pos) = at[ti] else { continue };
        let mut s = tag("table", next_id, &t.attrs, zs.get(ti).copied()) + ">";
        next_id += 1;
        for (ci, c) in t.cells.iter().enumerate() {
            s += &(tag("page", next_id, &c.attrs, None) + ">");
            next_id += 1;
            for x in &cells[ti][ci] {
                s += x;
            }
            for (bi, (_, b)) in c.borders.iter().enumerate() {
                // A border drawn as a line is written while the line is
                // there; one that draws nothing always.
                if found.contains(&(ti, ci, bi)) || !drawn_border(b) {
                    s += &(tag("border", next_id, b, None) + "/>");
                    next_id += 1;
                }
            }
            for x in &c.extra {
                if take_note(x) {
                    s += &renumber(x, &mut next_id);
                }
            }
            s += "</page>";
        }
        s += "</table>";
        inserts.push((pos, s));
    }
    // Apply: drop the moved objects, insert each table where its first
    // object was, and the new colours.
    let mut edits: Vec<(usize, usize, String)> = cut.into_iter().map(|(a, b)| (a, b, String::new())).collect();
    if colors.len() > known {
        let added: String = colors[known..]
            .iter()
            .map(|c| format!(r#"<color r="{}" g="{}" b="{}"/>"#, c[0] as f32 / 255., c[1] as f32 / 255., c[2] as f32 / 255.))
            .collect();
        match doc.root_element().children().find(|n| n.has_tag_name("colortable")) {
            Some(t) if xml[..t.range().end].ends_with("</colortable>") => {
                let at = t.range().end - "</colortable>".len();
                edits.push((at, at, added))
            }
            Some(t) => edits.push((t.range().start, t.range().end, format!("<colortable>{added}</colortable>"))),
            None => {
                // Right after the root's start tag.
                let r = doc.root_element();
                let first = r.first_child().map_or(r.range().end, |c| c.range().start);
                edits.push((first, first, format!("<colortable>{added}</colortable>")))
            }
        }
    }
    for (p, s) in inserts {
        edits.push((p, p, s));
    }
    edits.sort_by_key(|e| (e.0, e.1));
    let mut out = String::with_capacity(xml.len());
    let mut i = 0;
    for (a, b, s) in edits {
        if a < i {
            continue;
        }
        out += &xml[i..a];
        out += &s;
        i = b;
    }
    out += &xml[i..];
    out
}

/// Whether the reader draws border `attrs` as a line
/// (`cdxml_compat::normalize`).
fn drawn_border(attrs: &[(String, String)]) -> bool {
    let get = |k: &str| attrs.iter().find(|a| a.0 == k).map(|a| a.1.as_str());
    let width = get("LineWidth").and_then(|v| v.parse::<f64>().ok()).unwrap_or(1.);
    width > 0. && matches!(get("Side"), Some("top" | "bottom" | "left" | "right"))
}

/// An element written as kept (borders, annotations) with a fresh id.
fn renumber(x: &str, next: &mut u64) -> String {
    let head = x.find('>').unwrap_or(x.len());
    let Some(s) = x[..head].match_indices("id=\"").map(|m| m.0).find(|&i| i > 0 && x.as_bytes()[i - 1].is_ascii_whitespace()) else { return x.to_string() };
    let Some(e) = x[s + 4..].find('"') else { return x.to_string() };
    let out = format!("{}id=\"{}\"{}", &x[..s], *next, &x[s + 4 + e + 1..]);
    *next += 1;
    out
}

/// Element `n` with its coordinates (and its descendants') moved by `off`,
/// without the cell marker.
fn write_shifted(n: roxmltree::Node, off: (f64, f64), out: &mut String) {
    if n.is_text() {
        *out += &escape(n.text().unwrap_or(""));
        return;
    }
    if !n.is_element() {
        return;
    }
    let tag = n.tag_name().name();
    *out += &format!("<{tag}");
    for a in n.attributes().filter(|a| a.name() != MARK) {
        let v = crate::cdxml_compat::shifted(a.name(), a.value(), off).unwrap_or_else(|| a.value().to_string());
        *out += &format!(r#" {}="{}""#, a.name(), escape(&v));
    }
    if n.children().next().is_none() {
        *out += "/>";
        return;
    }
    *out += ">";
    for c in n.children() {
        write_shifted(c, off, out)
    }
    *out += &format!("</{tag}>");
}
