//! Writing ChemDraw items (R12-W): style sheets (`.cds`) and template
//! documents (`.ctp`), the reverse of the import in `crate::migrate`.
//!
//! A ChemDraw style sheet is a CDX document without a drawing. Its document
//! object carries the drawing settings (bond length, line and bold widths,
//! hash and bond spacing, margin width, chain angle, label and caption
//! styles), the display flags, the print margins and the foreground and
//! background colour indices; then come the font and colour tables and one
//! empty page whose bounding box is the printable area of the paper.
//! Bondpaper writes the same, plus its whole style sheet in one private
//! property (`BondpaperStyleSheet`) that other programs ignore. The reader
//! uses that copy only while the ChemDraw values in the file still say the
//! same, so a sheet changed elsewhere is read from its ChemDraw values. An
//! imported ChemDraw sheet keeps the attributes Bondpaper has no setting
//! for (`StyleSheet::chemdraw`) and writes them back.
//!
//! A ChemDraw template document has one template per page, each page's
//! objects in one group, and after the pages a template grid giving the
//! rows and columns of panes in which ChemDraw shows the pages. Bondpaper
//! writes one page per template (its name as the private group attribute
//! `BondpaperName`), fills the last row with empty pages as ChemDraw's own
//! documents have exactly rows × columns pages, and writes the grid.
use crate::{
    files::{escape, Result},
    model::{Doc, L},
    style::{DrawingStyle, Paper},
    stylesheets::StyleSheet,
};
use emath::{vec2, Vec2 as V};
use std::collections::BTreeMap;
use std::path::Path;

/// Private root attribute: the whole Bondpaper style sheet as JSON.
pub const SHEET_ATTR: &str = "BondpaperStyleSheet";
/// Private group attribute: the name of the template on that page.
pub const NAME_ATTR: &str = "BondpaperName";
/// Most kept ChemDraw attributes per map, and longest value.
const MAX_KEPT: usize = 64;
const MAX_VALUE: usize = 4096;
/// Most templates in a template document (the reader's limit).
pub const MAX_TEMPLATES: usize = 1000;

/// Root attributes the reader turns into settings; never kept.
const MAPPED: &[&str] = &[
    "id",
    "BoundingBox",
    "BondLength",
    "LineWidth",
    "BoldWidth",
    "HashSpacing",
    "MarginWidth",
    "BondSpacing",
    "ChainAngle",
    "LabelFont",
    "LabelSize",
    "CaptionFont",
    "CaptionSize",
    "ShowTerminalCarbonLabels",
    "color",
    "bgcolor",
    "BondpaperBondLength",
    SHEET_ATTR,
];
/// Display flags of a new ChemDraw document, in ChemDraw's order, for a
/// sheet that did not come from ChemDraw.
const DISPLAY: &[(&str, &str)] = &[
    ("FractionalWidths", "yes"),
    ("InterpretChemically", "yes"),
    ("ShowAtomQuery", "yes"),
    ("ShowAtomStereo", "no"),
    ("ShowAtomEnhancedStereo", "yes"),
    ("ShowAtomNumber", "no"),
    ("ShowBondQuery", "yes"),
    ("ShowBondRxn", "yes"),
    ("ShowBondStereo", "no"),
];
/// Largest page box, in points a side, read as a page without paper (the
/// drawing's size): ChemDraw's sheets write 0 × 0 or 4 × 4.
pub const DRAWING_PAGE: f32 = 4.5;
/// Header and footer position of ChemDraw's pages, in points.
const HEADER_POS: f32 = 36.;
/// Pane size of the template grid (ChemDraw's usual value).
const PANE: f32 = 2.75;

fn num(v: f32) -> String {
    crate::cdxml_doc::num(v)
}
fn yes(b: bool) -> &'static str {
    if b {
        "yes"
    } else {
        "no"
    }
}
fn is_name(k: &str) -> bool {
    let mut c = k.chars();
    c.next().is_some_and(|f| f.is_ascii_alphabetic()) && c.all(|x| x.is_ascii_alphanumeric() || x == '_' || x == '-')
}
/// Kept attributes Bondpaper can write back safely (`root`: of the
/// document, where the mapped ones are Bondpaper's to write).
pub fn kept_valid(m: &BTreeMap<String, String>, root: bool) -> bool {
    m.len() <= MAX_KEPT
        && m.iter().all(|(k, v)| {
            is_name(k)
                && !(if root { MAPPED.contains(&k.as_str()) } else { k == "id" })
                && v.chars().count() <= MAX_VALUE
                && !v.chars().any(char::is_control)
        })
}
fn numbers(v: &str) -> Vec<f32> {
    v.split_whitespace().filter_map(|x| x.parse::<f32>().ok()).filter(|x| x.is_finite()).collect()
}
/// ChemDraw's four print margins as Bondpaper's one (the smallest).
fn margin_of(m: &[f32; 4]) -> f32 {
    m.iter().copied().fold(f32::INFINITY, f32::min).clamp(0., 100.)
}
fn margins_of(v: &str) -> Option<[f32; 4]> {
    match numbers(v)[..] {
        [a, b, c, d] if [a, b, c, d].iter().all(|x| (0.0..=1000.).contains(x)) => Some([a, b, c, d]),
        _ => None,
    }
}

// ------------------------------------------------------------ style sheets

/// The paper and orientation a ChemDraw page stands for: its bounding box
/// plus the print margins (left + right, top + bottom), matched against the
/// standard sheets, or a custom size. `None` for posters and multi-page
/// layouts, whose paper the page does not tell.
pub fn page_paper(page: &BTreeMap<String, String>, margins: &[f32; 4]) -> Option<(Paper, bool)> {
    if page.get("DrawingSpace").is_some_and(|v| v == "poster") || page.contains_key("Width") || page.contains_key("Height") {
        return None;
    }
    let one = |k: &str| page.get(k).is_none_or(|v| v.trim() == "1");
    if !one("WidthPages") || !one("HeightPages") {
        return None;
    }
    let [x0, y0, x1, y1] = numbers(page.get("BoundingBox")?)[..] else { return None };
    // A page of (nearly) no size is a sheet without paper: the page is the
    // drawing's size (ChemDraw's New Document and J. Chin. Chem. Soc.
    // sheets, R13-8).
    if (x1 - x0).abs() <= DRAWING_PAGE && (y1 - y0).abs() <= DRAWING_PAGE {
        return Some((Paper::Drawing, false));
    }
    let w = x1 - x0 + margins[0] + margins[2];
    let h = y1 - y0 + margins[1] + margins[3];
    if !(w > 0. && h > 0.) {
        return None;
    }
    let near = |a: f32, b: f32| (a - b).abs() < 2.;
    for p in Paper::STANDARD {
        let s = p.size()?;
        if near(w, s.x) && near(h, s.y) {
            return Some((p, false));
        }
        if near(w, s.y) && near(h, s.x) {
            return Some((p, true));
        }
    }
    let custom = Paper::Custom(w.min(h), w.max(h));
    custom.valid().then_some((custom, w > h))
}

/// A ChemDraw style sheet document's settings as a Bondpaper style sheet
/// called `name` (the file's ChemDraw values only).
pub fn chemdraw_sheet(name: &str, root: roxmltree::Node) -> Result<StyleSheet> {
    let mut style = crate::cdxml_doc::style_from(root);
    let s = style.scale;
    if let Some(m) = root
        .attribute("MarginWidth")
        .and_then(|v| v.trim().parse::<f32>().ok())
        .filter(|v| v.is_finite() && *v >= 0.)
    {
        style.margin_width = (m / s).clamp(0., 24.)
    }
    let font = |k: &str| {
        let id = root.attribute(k)?;
        root.children()
            .filter(|n| n.has_tag_name("fonttable"))
            .flat_map(|t| t.children())
            .find(|f| f.has_tag_name("font") && f.attribute("id") == Some(id))
            .and_then(|f| f.attribute("name"))
            .map(|n| n.trim().chars().take(64).collect::<String>())
            .filter(|n| !n.is_empty() && !n.chars().any(char::is_control))
    };
    let face = root.attribute("LabelFace").and_then(|v| v.trim().parse::<u16>().ok()).unwrap_or(0);
    let mut settings = crate::docsettings::DocSettings {
        label_font: font("LabelFont"),
        caption_font: font("CaptionFont"),
        // CDX face bits: 1 bold, 2 italic (formula and script bits are per run).
        label_bold: face & 1 != 0,
        label_italic: face & 2 != 0,
        ..Default::default()
    };
    // Colours: entry 0 is black and 1 white; the table starts at 2.
    let colors = crate::captions::palette(root);
    let index = |k: &str| root.attribute(k).and_then(|v| v.trim().parse::<usize>().ok());
    let entry = |i: usize| match i {
        0 => Some([0, 0, 0]),
        1 => Some([255, 255, 255]),
        i => colors.get(i - 2).copied(),
    };
    let (fg, bg) = (index("color"), index("bgcolor"));
    if let Some(c) = fg.and_then(entry).filter(|c| *c != [0, 0, 0]) {
        style.ink = c
    }
    settings.background = bg.and_then(entry).filter(|c| *c != [255, 255, 255]);
    style.show_c = root.attribute("ShowTerminalCarbonLabels") == Some("yes");
    let margins = root.attribute("PrintMargins").and_then(margins_of);
    if let Some(m) = margins {
        style.margin = margin_of(&m)
    }
    let mut palette: Vec<[u8; 3]> = vec![];
    for (i, c) in colors.iter().enumerate() {
        let used = fg == Some(i + 2) || bg == Some(i + 2);
        if !used && *c != [0, 0, 0] && *c != [255, 255, 255] && !palette.contains(c) && palette.len() < 20 {
            palette.push(*c)
        }
    }
    let keep = |n: roxmltree::Node, skip: &[&str]| -> BTreeMap<String, String> {
        n.attributes()
            .filter(|a| a.namespace().is_none() && !skip.contains(&a.name()) && is_name(a.name()))
            .filter(|a| a.value().chars().count() <= MAX_VALUE && !a.value().chars().any(char::is_control))
            .take(MAX_KEPT)
            .map(|a| (a.name().to_string(), a.value().to_string()))
            .collect()
    };
    let chemdraw = keep(root, MAPPED);
    let chemdraw_page = root.children().find(|n| n.has_tag_name("page")).map(|p| keep(p, &["id"])).unwrap_or_default();
    if let Some((paper, landscape)) = page_paper(&chemdraw_page, &margins.unwrap_or([style.margin; 4])) {
        style.paper = paper;
        style.landscape = landscape
    }
    let sheet = StyleSheet {
        name: name.trim().chars().take(64).collect(),
        style,
        settings,
        palette,
        chemdraw,
        chemdraw_page,
    };
    if !sheet.valid() {
        return Err("The style sheet has values Bondpaper cannot use".into());
    }
    Ok(sheet)
}

/// Reads a style sheet document: Bondpaper's own copy when the file has one
/// and its ChemDraw values still agree with it, else the ChemDraw values.
pub fn read_sheet(name: &str, root: roxmltree::Node) -> Result<StyleSheet> {
    let mapped = chemdraw_sheet(name, root)?;
    Ok(own_sheet(root, &mapped).unwrap_or(mapped))
}
fn own_sheet(root: roxmltree::Node, mapped: &StyleSheet) -> Option<StyleSheet> {
    let json = root.attribute(SHEET_ATTR)?;
    let mut own: StyleSheet = serde_json::from_str(json).ok()?;
    own.name = mapped.name.clone();
    if !own.valid() {
        return None;
    }
    let text = sheet_cdxml(&own);
    let doc = roxmltree::Document::parse(&text).ok()?;
    let check = chemdraw_sheet(&mapped.name, doc.root_element()).ok()?;
    agrees(&check, mapped).then_some(own)
}
/// True when two sheets read from ChemDraw values say the same (numbers
/// to 1 %, kept attributes not compared: a CDX file leaves flags that
/// are off out).
pub fn agrees(a: &StyleSheet, b: &StyleSheet) -> bool {
    fn same(a: &serde_json::Value, b: &serde_json::Value) -> bool {
        use serde_json::Value::*;
        match (a, b) {
            (Number(x), Number(y)) => {
                let (x, y) = (x.as_f64().unwrap_or(f64::NAN), y.as_f64().unwrap_or(f64::NAN));
                // (CDX stores the bond spacing in tenths of a per cent.)
                (x - y).abs() <= 1e-2 * x.abs().max(y.abs()).max(1.)
            }
            (Array(x), Array(y)) => x.len() == y.len() && x.iter().zip(y).all(|(p, q)| same(p, q)),
            (Object(x), Object(y)) => {
                x.len() == y.len() && x.iter().all(|(k, v)| y.get(k).is_some_and(|w| same(v, w)))
            }
            _ => a == b,
        }
    }
    let strip = |s: &StyleSheet| {
        let mut s = s.clone();
        s.chemdraw.clear();
        s.chemdraw_page.clear();
        serde_json::to_value(s).unwrap_or_default()
    };
    // (CDX stores font sizes in twentieths of a point: a small size at a
    // small scale is further off than 1 %.)
    let mut b = b.clone();
    let near = |x: f32, y: f32| (x - y).abs() * b.style.scale.max(1e-3) <= 0.03;
    if near(a.style.label, b.style.label) {
        b.style.label = a.style.label
    }
    if near(a.style.caption, b.style.caption) {
        b.style.caption = a.style.caption
    }
    same(&strip(a), &strip(&b))
}

/// The style sheet as a ChemDraw style sheet document (CDXML).
pub fn sheet_cdxml(sheet: &StyleSheet) -> String {
    let st: &DrawingStyle = &sheet.style;
    let k = st.scale;
    let kept = &sheet.chemdraw;
    let fresh = kept.is_empty() && sheet.chemdraw_page.is_empty();
    let mut attrs: Vec<(String, String)> = vec![];
    fn put(attrs: &mut Vec<(String, String)>, key: &str, v: String) {
        attrs.push((key.to_string(), v))
    }
    // Display flags: a ChemDraw sheet's own, ChemDraw's defaults otherwise.
    for (key, default) in DISPLAY {
        match kept.get(*key) {
            Some(v) => put(&mut attrs, key, v.clone()),
            None if fresh => put(&mut attrs, key, default.to_string()),
            None => {}
        }
    }
    put(&mut attrs, "ShowTerminalCarbonLabels", yes(st.show_c).into());
    // Bondpaper's carbon labels are all of them; a ChemDraw sheet keeps its own.
    let nonterminal = kept.get("ShowNonTerminalCarbonLabels").cloned().unwrap_or_else(|| yes(st.show_c).into());
    put(&mut attrs, "ShowNonTerminalCarbonLabels", nonterminal);
    if let Some(v) = kept.get("HideImplicitHydrogens").cloned().or(fresh.then(|| "no".into())) {
        put(&mut attrs, "HideImplicitHydrogens", v)
    }
    // Fonts: the label face is id 3, a different caption face id 4.
    let label_font = sheet.settings.label_font.clone().unwrap_or_else(|| "Arial".into());
    let caption_font = sheet.settings.caption_font.clone().unwrap_or_else(|| "Arial".into());
    let caption_id = if caption_font.eq_ignore_ascii_case(&label_font) { 3 } else { 4 };
    let base = kept.get("LabelFace").and_then(|v| v.trim().parse::<u16>().ok()).unwrap_or(96);
    let face = (base & !3) | u16::from(sheet.settings.label_bold) | (u16::from(sheet.settings.label_italic) << 1);
    put(&mut attrs, "LabelFont", "3".into());
    put(&mut attrs, "LabelFace", face.to_string());
    put(&mut attrs, "LabelSize", num(st.label * k));
    put(&mut attrs, "CaptionFont", caption_id.to_string());
    put(&mut attrs, "CaptionFace", kept.get("CaptionFace").cloned().unwrap_or_else(|| "0".into()));
    put(&mut attrs, "CaptionSize", num(st.caption * k));
    if st.hash > 0. {
        put(&mut attrs, "HashSpacing", num(st.hash * k))
    }
    put(&mut attrs, "MarginWidth", num(st.margin_width * k));
    put(&mut attrs, "LineWidth", num(st.stroke * k));
    put(&mut attrs, "BoldWidth", num(st.bold * k));
    put(&mut attrs, "BondLength", num(st.bond_length * k));
    put(&mut attrs, "BondSpacing", num(st.spacing / L * 100.));
    put(&mut attrs, "ChainAngle", num(st.chain_angle));
    // The four margins of a ChemDraw sheet while they still give the margin.
    let margins = kept
        .get("PrintMargins")
        .and_then(|v| margins_of(v))
        .filter(|m| (margin_of(m) - st.margin).abs() < 0.01)
        .unwrap_or([st.margin; 4]);
    put(&mut attrs, "PrintMargins", margins.map(num).join(" "));
    // Colour table: white, black, background, foreground, palette.
    let mut colors: Vec<[u8; 3]> = vec![[255, 255, 255], [0, 0, 0]];
    let mut at = |c: [u8; 3]| match colors.iter().position(|x| *x == c) {
        Some(i) => i + 2,
        None => {
            colors.push(c);
            colors.len() + 1
        }
    };
    let bg = sheet.settings.background.map(&mut at);
    let fg = (st.ink != DrawingStyle::default().ink).then(|| at(st.ink));
    for c in &sheet.palette {
        at(*c);
    }
    if let Some(i) = fg {
        put(&mut attrs, "color", i.to_string())
    }
    if let Some(i) = bg {
        put(&mut attrs, "bgcolor", i.to_string())
    }
    // The page: a ChemDraw sheet's own while it is still the sheet's paper.
    let default = DrawingStyle::default();
    let verbatim = !fresh
        && page_paper(&sheet.chemdraw_page, &margins).map_or((st.paper, st.landscape) == (default.paper, default.landscape), |p| {
            p == (st.paper, st.landscape)
        });
    for (key, v) in kept {
        let print_record = key.ends_with("PrintInfo");
        if !attrs.iter().any(|w| w.0 == *key) && (verbatim || !print_record) {
            put(&mut attrs, key, v.clone())
        }
    }
    if st.bond_length != L {
        put(&mut attrs, "BondpaperBondLength", num(st.bond_length))
    }
    put(&mut attrs, SHEET_ATTR, serde_json::to_string(sheet).unwrap_or_default());
    let mut s = String::from(r#"<?xml version="1.0" encoding="UTF-8"?><CDXML"#);
    for (key, v) in &attrs {
        s += &format!(r#" {key}="{}""#, escape(v))
    }
    s += ">";
    let mut fonts = vec![(3, label_font)];
    if caption_id == 4 {
        fonts.push((4, caption_font))
    }
    s += "<fonttable>";
    for (id, name) in fonts {
        let charset = if name.eq_ignore_ascii_case("symbol") { "Unknown" } else { "iso-8859-1" };
        s += &format!(r#"<font id="{id}" charset="{charset}" name="{}"/>"#, escape(&name))
    }
    s += "</fonttable>";
    s += &crate::captions::color_table(&colors);
    s += r#"<page id="1""#;
    if verbatim {
        for (key, v) in &sheet.chemdraw_page {
            s += &format!(r#" {key}="{}""#, escape(v))
        }
    } else if st.paper == Paper::Drawing {
        // No paper: the page of ChemDraw's own New Document sheet, a box of
        // no size, so the page is as large as the drawing (R13-8; before,
        // Bondpaper wrote A4).
        s += &format!(
            r#" BoundingBox="-2 -2 2 2" HeaderPosition="{p}" FooterPosition="{p}" PrintTrimMarks="yes" HeightPages="1" WidthPages="1""#,
            p = num(HEADER_POS)
        );
    } else {
        let size = crate::pagesize::page_size(st);
        let (w, h) = ((size.x - margins[0] - margins[2]).max(1.), (size.y - margins[1] - margins[3]).max(1.));
        s += &format!(
            r#" BoundingBox="0 0 {} {}" HeaderPosition="{p}" FooterPosition="{p}" PrintTrimMarks="yes" HeightPages="1" WidthPages="1""#,
            num(w),
            num(h),
            p = num(HEADER_POS)
        );
    }
    s += "></page></CDXML>";
    s
}

/// The style sheet as a ChemDraw style sheet file (`.cds`, CDX).
pub fn sheet_cds(sheet: &StyleSheet) -> Result<Vec<u8>> {
    if !sheet.valid() {
        return Err("The style sheet has values out of range".into());
    }
    crate::cdx::from_cdxml(&sheet_cdxml(sheet))
}

/// Bondpaper's built-in document styles as style sheets, by preset name.
#[cfg(test)]
pub fn builtin_sheets() -> Vec<StyleSheet> {
    crate::docstyle::PRESETS
        .iter()
        .map(|p| {
            let mut d = Doc::default();
            crate::docstyle::apply_preset(&mut d, p);
            StyleSheet::from_doc(p.name, &d)
        })
        .collect()
}

// ------------------------------------------------------------ templates

/// Rows and columns of the pane grid for `n` templates: about square, at
/// most 9 columns, as ChemDraw's own template documents are laid out.
pub fn grid(n: usize) -> (usize, usize) {
    let cols = ((n.max(1) as f32).sqrt().ceil() as usize).clamp(1, 9);
    (n.max(1).div_ceil(cols), cols)
}
/// Appends template `t` to `d`, moved by `delta`, as one top-level group.
fn append(d: &mut Doc, t: &Doc, delta: V) {
    let (atoms0, notes0, figures0, arrows0) = (d.atoms.len(), d.notes.len(), d.figures.len(), d.arrows.len());
    for a in &t.atoms {
        let mut a = a.clone();
        a.p += delta;
        d.atoms.push(a)
    }
    for (k, b) in t.bonds.iter().enumerate() {
        d.bonds.push(crate::model::Bond(b.0 + atoms0, b.1 + atoms0, b.2));
        if t.meta(k) != Default::default() {
            let n = d.bonds.len() - 1;
            *d.meta_mut(n) = t.meta(k)
        }
    }
    let index: Vec<Option<usize>> = (0..t.atoms.len()).map(|i| Some(atoms0 + i)).collect();
    crate::aromatic::copy_circles(t, &index, d);
    crate::residue_labels::copy(t, &index, d);
    crate::attach::pasted(d, t, atoms0);
    for n in &t.notes {
        let mut n = n.clone();
        n.0 += delta;
        d.notes.push(n)
    }
    for f in &t.figures {
        let mut f = f.clone();
        f.map(&|v| v + delta);
        d.figures.push(f)
    }
    for a in &t.arrows {
        let mut a = a.clone();
        a.0 += delta;
        a.1 += delta;
        d.arrows.push(a)
    }
    crate::symbols::pasted(d, t, atoms0, arrows0);
    // Enhanced stereo flags belong to the template's atoms (review-12:
    // they were left out; `copy_circles` above carries the ring fills).
    crate::linked::copy_flags(t, d, |a| Some(a + atoms0));
    let top = d.groups.len();
    d.groups.push(crate::groups::Group {
        atoms: (atoms0..d.atoms.len()).collect(),
        notes: (notes0..d.notes.len()).collect(),
        figures: (figures0..d.figures.len()).collect(),
        arrows: (arrows0..d.arrows.len()).collect(),
        parent: None,
        integral: false,
        keep: 0,
    });
    // The template's own groups stay, inside its top-level group.
    let shift = |v: &[usize], by: usize| v.iter().map(|i| i + by).collect();
    for g in &t.groups {
        d.groups.push(crate::groups::Group {
            atoms: shift(&g.atoms, atoms0),
            notes: shift(&g.notes, notes0),
            figures: shift(&g.figures, figures0),
            arrows: shift(&g.arrows, arrows0),
            parent: Some(g.parent.map_or(top, |p| p + top + 1)),
            integral: g.integral,
            keep: 0,
        })
    }
}
fn empty(t: &Doc) -> bool {
    t.atoms.is_empty() && t.figures.is_empty() && t.arrows.is_empty() && t.notes.is_empty() && !unwritable(t)
}
/// True when a template holds objects a template page does not carry (a
/// TLC plate, a gel, a table or a stoichiometry grid): they would be left
/// out without a word (review-12), so the export refuses them instead.
fn unwritable(t: &Doc) -> bool {
    !(t.plates.is_empty() && t.gels.is_empty() && t.tables.is_empty() && t.grids.is_empty())
}
/// True when a template has text runs kept from ChemDraw.
fn kept_runs(t: &Doc) -> bool {
    fn any(v: &serde_json::Value) -> bool {
        match v {
            serde_json::Value::Object(m) => m.iter().any(|(k, x)| k == "kept_runs" && !x.is_null() || any(x)),
            serde_json::Value::Array(a) => a.iter().any(any),
            _ => false,
        }
    }
    serde_json::to_value(t).is_ok_and(|v| any(&v))
}
/// x, y points of an element's geometry (positions, boxes, 3D ends and
/// curve points), in the page's points.
fn points(n: roxmltree::Node, out: &mut Vec<V>) {
    for a in n.attributes() {
        let v = numbers(a.value());
        match a.name() {
            "p" | "BoundingBox" | "CurvePoints" => out.extend(v.chunks_exact(2).map(|c| vec2(c[0], c[1]))),
            "Head3D" | "Tail3D" | "Center3D" | "MajorAxisEnd3D" | "MinorAxisEnd3D" => {
                out.extend(v.chunks_exact(3).map(|c| vec2(c[0], c[1])))
            }
            _ => {}
        }
    }
    for c in n.children().filter(|c| c.is_element()) {
        points(c, out)
    }
}

/// Templates `list` as a ChemDraw template document (CDXML) drawn with
/// `style`: one page per template in a grid of panes. Templates with
/// nothing in them are left out; returns the text and the number written.
pub fn set_cdxml(list: &[(String, Doc)], style: &DrawingStyle) -> Result<(String, usize)> {
    if let Some((name, _)) = list.iter().find(|t| unwritable(&t.1)) {
        return Err(format!(
            "The template {name} holds a TLC plate, gel, table or stoichiometry grid, which a ChemDraw template document from Bondpaper cannot hold yet"
        ));
    }
    let list: Vec<&(String, Doc)> = list.iter().filter(|t| !empty(&t.1)).collect();
    if list.is_empty() {
        return Err("The template set has no templates".into());
    }
    if list.len() > MAX_TEMPLATES {
        return Err(format!("A template document can hold up to {MAX_TEMPLATES} templates"));
    }
    let (rows, cols) = grid(list.len());
    // Each template in its own cell, far enough from the others that no
    // two pages share an object.
    let mut cell = V::splat(4. * L);
    for (_, t) in &list {
        let (lo, hi) = t.bounds();
        if lo.x.is_finite() && hi.x >= lo.x {
            cell = cell.max(hi - lo + V::splat(4. * L))
        }
    }
    let mut d = Doc {
        style: *style,
        ..Doc::default()
    };
    let mut centers = vec![];
    for (i, (_, t)) in list.iter().enumerate() {
        let c = vec2((i % cols) as f32, (i / cols) as f32) * cell;
        let (lo, hi) = t.bounds();
        let mid = if lo.x.is_finite() && hi.x >= lo.x { (lo + hi) * 0.5 } else { V::ZERO };
        append(&mut d, t, c - mid);
        centers.push(c)
    }
    let k = d.style.scale;
    let place = crate::resave::place(&d, k);
    let centers: Vec<V> = centers.iter().map(|c| (*c - place.origin) * k + place.offset).collect();
    let xml = d.cdxml();
    let doc = roxmltree::Document::parse_with_options(
        &xml,
        roxmltree::ParsingOptions {
            allow_dtd: true,
            nodes_limit: 4_000_000,
        },
    )
    .map_err(|e| e.to_string())?;
    let root = doc.root_element();
    let page = root.children().find(|n| n.has_tag_name("page")).ok_or("No page written")?;
    // Each top-level group goes to the template whose cell it is in.
    let mut slots: Vec<Option<(String, [f32; 4])>> = vec![None; list.len()];
    for g in page.children().filter(|n| n.has_tag_name("group")) {
        let mut pts = vec![];
        points(g, &mut pts);
        if pts.is_empty() {
            continue;
        }
        let (lo, hi) = pts.iter().fold((V::splat(f32::INFINITY), V::splat(f32::NEG_INFINITY)), |(a, b), p| (a.min(*p), b.max(*p)));
        let mid = (lo + hi) * 0.5;
        let Some(i) = (0..centers.len()).min_by(|&a, &b| (centers[a] - mid).length().total_cmp(&(centers[b] - mid).length())) else {
            continue;
        };
        let text = &xml[g.range()];
        let named = text.replacen("<group", &format!(r#"<group {NAME_ATTR}="{}""#, escape(&list[i].0)), 1);
        let pad = 3.;
        slots[i] = Some((named, [(lo.x - pad).floor(), (lo.y - pad).floor(), (hi.x + pad).ceil(), (hi.y + pad).ceil()]));
    }
    // Objects written beside the groups (stereo flags are captions of their
    // own, `crate::brackets`) go to the template whose cell they are in;
    // without this they were dropped (review-12).
    for n in page.children().filter(|n| n.is_element() && !n.has_tag_name("group")) {
        let mut pts = vec![];
        points(n, &mut pts);
        if pts.is_empty() {
            continue;
        }
        let (lo, hi) = pts.iter().fold((V::splat(f32::INFINITY), V::splat(f32::NEG_INFINITY)), |(a, b), p| (a.min(*p), b.max(*p)));
        let mid = (lo + hi) * 0.5;
        let Some(i) = (0..centers.len()).min_by(|&a, &b| (centers[a] - mid).length().total_cmp(&(centers[b] - mid).length())) else {
            continue;
        };
        if let Some(slot) = slots.get_mut(i).and_then(Option::as_mut) {
            slot.0 += &xml[n.range()];
            let pad = 3.;
            slot.1 = [
                slot.1[0].min((lo.x - pad).floor()),
                slot.1[1].min((lo.y - pad).floor()),
                slot.1[2].max((hi.x + pad).ceil()),
                slot.1[3].max((hi.y + pad).ceil()),
            ];
        }
    }
    let written = slots.iter().filter(|s| s.is_some()).count();
    let mut next = xml
        .match_indices(" id=\"")
        .filter_map(|(i, m)| xml[i + m.len()..].split('"').next()?.parse::<u64>().ok())
        .max()
        .unwrap_or(0)
        + 1;
    let mut s = String::from(r#"<?xml version="1.0" encoding="UTF-8"?><CDXML"#);
    for a in root.attributes().filter(|a| a.name() != "BoundingBox") {
        s += &format!(r#" {}="{}""#, a.name(), escape(a.value()))
    }
    // Text runs as ChemDraw wrote them stay ChemDraw's when read again
    // (`crate::kept_runs`).
    if root.attribute("BondpaperSource").is_none() && list.iter().any(|t| kept_runs(&t.1)) {
        s += r#" BondpaperSource="yes""#
    }
    s += ">";
    for c in root.children().filter(|c| c.has_tag_name("fonttable") || c.has_tag_name("colortable")) {
        s += &xml[c.range()];
    }
    let tail = format!(
        r#" HeaderPosition="{p}" FooterPosition="{p}" PrintTrimMarks="yes" HeightPages="1" WidthPages="1""#,
        p = num(HEADER_POS)
    );
    for i in 0..rows * cols {
        let (inner, bb) = match slots.get(i).cloned().flatten() {
            Some((g, b)) => (g, b),
            None => (String::new(), [0., 0., 540., 720.]),
        };
        s += &format!(r#"<page id="{next}" BoundingBox="{}"{tail}>{inner}</page>"#, bb.map(num).join(" "));
        next += 1;
    }
    let pane = (rows as f32 * PANE).clamp(8.75, 25.25);
    s += &format!(
        r#"<templategrid id="0" PaneHeight="{}" NumRows="{rows}" NumColumns="{cols}" Extent="{} {}"></templategrid></CDXML>"#,
        num(pane),
        num(PANE),
        num(PANE)
    );
    Ok((s, written))
}

/// The style a template document is written with: ChemDraw's New Document
/// settings (30 pt bonds), at the scale of the ChemDraw document the
/// templates came from when their text runs tell it (so their text keeps
/// its point sizes), with the bold width of their bold shapes.
pub fn set_style(list: &[(String, Doc)]) -> DrawingStyle {
    let mut d = Doc::default();
    if let Some(p) = crate::docstyle::preset("New Document") {
        crate::docstyle::apply_preset(&mut d, p)
    }
    if let Some(k) = list.iter().find_map(|t| kept_scale(&t.1)) {
        d.style.scale = k
    }
    // Bold shapes take the document's bold width: the most common one.
    let mut widths: Vec<(f32, usize)> = vec![];
    for w in list.iter().flat_map(|t| t.1.figures.iter()).filter_map(|f| f.attrs.bold) {
        match widths.iter_mut().find(|x| (x.0 - w).abs() < 1e-4) {
            Some(x) => x.1 += 1,
            None => widths.push((w, 1)),
        }
    }
    if let Some((w, _)) = widths.iter().max_by_key(|x| x.1) {
        d.style.bold = w.clamp(1., 16.)
    }
    d.style
}
/// Points per drawing unit of the document a template's kept text runs
/// were read from (a run's size as written over its size in units).
fn kept_scale(t: &Doc) -> Option<f32> {
    fn find(v: &serde_json::Value) -> Option<f32> {
        match v {
            serde_json::Value::Object(m) => {
                let raw = m.get("size").and_then(|x| x.as_str()).and_then(|x| x.trim().parse::<f32>().ok());
                let units = m.get("size_units").and_then(|x| x.as_f64()).map(|x| x as f32);
                match (raw, units) {
                    (Some(r), Some(u)) if u > 0. => Some(r / u).filter(|k| (0.05..=4.).contains(k)),
                    _ => m.values().find_map(find),
                }
            }
            serde_json::Value::Array(a) => a.iter().find_map(find),
            _ => None,
        }
    }
    find(&serde_json::to_value(t).ok()?)
}
/// Templates `list` as a ChemDraw template document file (`.ctp`, CDX).
pub fn set_ctp(list: &[(String, Doc)]) -> Result<(Vec<u8>, usize)> {
    set_ctp_styled(list, &set_style(list))
}
/// Templates `list` as a `.ctp` written with the document settings `style`
/// (those of the ChemDraw document they were read from, say).
pub fn set_ctp_styled(list: &[(String, Doc)], style: &DrawingStyle) -> Result<(Vec<u8>, usize)> {
    let (xml, n) = set_cdxml(list, style)?;
    Ok((crate::cdx::from_cdxml(&xml)?, n))
}
/// The name a page's template has in a Bondpaper template document.
pub fn page_name(page: roxmltree::Node) -> Option<String> {
    let mut names = page.children().filter(|g| g.has_tag_name("group")).filter_map(|g| g.attribute(NAME_ATTR));
    let name = names.next()?;
    if names.next().is_some() {
        return None;
    }
    let name: String = name.chars().filter(|c| !c.is_control()).take(64).collect();
    let name = name.trim();
    (!name.is_empty()).then(|| name.to_string())
}

/// Templates of the set `name`: a built-in palette, else an imported set.
pub fn set_entries(name: &str) -> Option<Vec<(String, Doc)>> {
    if let Some(p) = crate::templates::palettes().iter().find(|p| p.0 == name) {
        return Some(p.1.clone());
    }
    crate::migrate::sets().iter().find(|s| s.0 == name).map(|s| s.1.clone())
}

/// Writes `bytes` to `path`, replacing a file there.
fn write(path: &Path, bytes: &[u8]) -> Result<()> {
    std::fs::write(path, bytes).map_err(|e| e.to_string())
}
/// Exports `sheet` as a ChemDraw style sheet at `path`.
pub fn export_sheet(path: &Path, sheet: &StyleSheet) -> Result<()> {
    write(path, &sheet_cds(sheet)?)
}
/// Exports template set `name` as a ChemDraw template document at `path`;
/// returns the number of templates written.
pub fn export_set(path: &Path, list: &[(String, Doc)]) -> Result<usize> {
    let (bytes, n) = set_ctp(list)?;
    write(path, &bytes)?;
    Ok(n)
}
/// A file name for `name`.
fn file_name(name: &str, ext: &str) -> String {
    let stem: String = name
        .chars()
        .map(|c| if c.is_alphanumeric() || " -_.(),".contains(c) { c } else { '_' })
        .collect();
    let stem = stem.trim().trim_matches('.');
    format!("{}.{ext}", if stem.is_empty() { "Untitled" } else { stem })
}

impl crate::editor::Editor {
    /// File ▸ Style Sheets ▸ Export as ChemDraw Style Sheet…: the
    /// document's settings as a `.cds`, named after the file.
    pub fn export_style_sheet_dialog(&mut self) {
        let proposed = crate::docstyle::current_preset(&self.doc.style).map_or("Style Sheet", |p| p.name);
        let Some(path) = crate::docstyle::dialog()
            .add_filter("ChemDraw style sheet", &["cds"])
            .set_file_name(file_name(proposed, "cds"))
            .save_file()
        else {
            return;
        };
        let sheet = StyleSheet::from_doc(&crate::migrate::item_name(&path), &self.doc);
        match export_sheet(&path, &sheet) {
            Ok(()) => self.status = format!("Exported the document settings as the ChemDraw style sheet {}", sheet.name),
            Err(e) => self.error = Some(format!("{}: {e}", path.display())),
        }
    }
    /// File ▸ ChemDraw Items ▸ Export Template Set as ChemDraw Templates ▸
    /// <set>…: the set as a `.ctp`.
    pub fn export_set_dialog(&mut self, name: &str) {
        let Some(list) = set_entries(name) else {
            self.error = Some(format!("There is no template set {name}"));
            return;
        };
        let Some(path) = crate::docstyle::dialog()
            .add_filter("ChemDraw templates", &["ctp"])
            .set_file_name(file_name(name, "ctp"))
            .save_file()
        else {
            return;
        };
        match export_set(&path, &list) {
            Ok(n) => self.status = format!("Exported {n} templates of {name} as ChemDraw templates"),
            Err(e) => self.error = Some(format!("{}: {e}", path.display())),
        }
    }
}
