//! Reading real ChemDraw documents (R6-1).
//!
//! ChemDraw writes constructs that Bondpaper's own writer never produces.
//! This module makes the CDXML reader (`Doc::xml` in `files.rs`) accept
//! them instead of failing the whole file:
//!
//! - `normalize` rewrites the document text before reading: legacy arrow
//!   graphics that a newer `<arrow>` supersedes are dropped, legacy arrows
//!   without one become `<arrow>`s, graphic types Bondpaper has no figure
//!   for are skipped and counted, every `<page>` (also the cell pages of a
//!   ChemDraw table) is merged into one page at its offset, and table cell
//!   borders become lines.
//! - `<embeddedobject>` (pictures) is read as a placeholder rectangle that
//!   keeps the picture data verbatim and writes it back (`Embedded`).
//! - `<scheme>/<step>` is read into `Doc::schemes`: the reaction roles
//!   ChemDraw stored, used by the reaction interpretation and written back.
//! - `<ColoredMolecularArea>` is read as a ring fill (a closed ring of
//!   bonds) or as atom and bond highlights, and written back from both.
//! - `Skipped` collects what could not be read, for the open status.
use crate::{
    files::{escape, Result},
    model::{Bond, Doc},
};
use emath::{vec2, Vec2 as V};
use serde::{Deserialize, Serialize};
use std::borrow::Cow;
use std::collections::{HashMap, HashSet};

// ------------------------------------------------------------ skipped objects

/// Objects a reader skipped, by kind, in the order first met.
#[derive(Clone, Debug, Default, PartialEq)]
pub struct Skipped(pub Vec<(String, usize)>);
impl Skipped {
    pub fn add(&mut self, what: &str) {
        self.add_n(what, 1)
    }
    pub fn add_n(&mut self, what: &str, n: usize) {
        if n == 0 {
            return;
        }
        match self.0.iter_mut().find(|x| x.0 == what) {
            Some(x) => x.1 += n,
            None => self.0.push((what.to_string(), n)),
        }
    }
    pub fn merge(&mut self, other: &Skipped) {
        for (k, n) in &other.0 {
            self.add_n(k, *n)
        }
    }
    pub fn total(&self) -> usize {
        self.0.iter().map(|x| x.1).sum()
    }
    /// "2 embedded pictures, 1 spectrum".
    pub fn list(&self) -> Option<String> {
        (!self.0.is_empty()).then(|| {
            self.0
                .iter()
                .map(|(k, n)| format!("{n} {}", plural(k, *n)))
                .collect::<Vec<_>>()
                .join(", ")
        })
    }
}
fn plural(k: &str, n: usize) -> String {
    if n == 1 || k.ends_with('s') {
        k.to_string()
    } else if let Some(stem) = k.strip_suffix('y').filter(|s| !s.ends_with(['a', 'e', 'o', 'u'])) {
        format!("{stem}ies")
    } else {
        format!("{k}s")
    }
}
/// The status line after opening `name`: "Opened x.cdxml · 3 objects not
/// read (2 embedded pictures, 1 spectrum)". `unread` is `savefmt::unread_in`.
pub fn open_status(name: &str, unread: Option<&str>) -> String {
    match unread {
        Some(list) => {
            let n: usize = list
                .split(", ")
                .filter_map(|p| p.split_whitespace().next()?.parse::<usize>().ok())
                .sum();
            let objects = if n == 1 { "object" } else { "objects" };
            format!("Opened {name} · {n} {objects} not read ({list})")
        }
        None => format!("Opened {name}"),
    }
}

// ------------------------------------------------------------ normalizing

/// Figure graphic types the reader turns into objects.
const GRAPHICS: [&str; 6] = ["Line", "Rectangle", "Oval", "Bracket", "Orbital", "Symbol"];
/// Coordinate attributes and the number of values per point.
fn point_stride(name: &str) -> Option<usize> {
    Some(match name {
        "p" | "BoundingBox" | "TopLeft" | "TopRight" | "BottomRight" | "BottomLeft" | "CurvePoints" => 2,
        "xyz" | "Head3D" | "Tail3D" | "Center3D" | "MajorAxisEnd3D" | "MinorAxisEnd3D" | "CurvePoints3D" => 3,
        _ => return None,
    })
}
fn floats(s: &str) -> Option<Vec<f64>> {
    s.split_whitespace().map(|v| v.parse::<f64>().ok().filter(|x| x.is_finite())).collect()
}
fn fmt(v: f64) -> String {
    let s = format!("{v:.3}");
    let s = s.trim_end_matches('0').trim_end_matches('.');
    if s == "-0" {
        "0".into()
    } else {
        s.to_string()
    }
}
pub(crate) fn shifted(name: &str, value: &str, off: (f64, f64)) -> Option<String> {
    let stride = point_stride(name)?;
    let mut v = floats(value)?;
    for c in v.chunks_mut(stride) {
        if c.len() >= 2 {
            c[0] += off.0;
            c[1] += off.1
        }
    }
    Some(v.into_iter().map(fmt).collect::<Vec<_>>().join(" "))
}

/// What a legacy arrow graphic (`ArrowType`) becomes as an `<arrow>`.
fn legacy_arrow_attrs(kind: &str) -> Option<&'static str> {
    Some(match kind {
        "FullHead" => r#" ArrowheadHead="Full" ArrowheadType="Solid""#,
        "HalfHead" => r#" ArrowheadHead="HalfLeft" ArrowheadType="Solid""#,
        "Resonance" => r#" ArrowheadHead="Full" ArrowheadTail="Full" ArrowheadType="Solid""#,
        "Equilibrium" => r#" ArrowheadHead="HalfLeft" ArrowheadTail="HalfLeft" ArrowheadType="Solid" ArrowShaftSpacing="400""#,
        "Hollow" => r#" ArrowheadHead="Full" ArrowheadType="Hollow" ArrowShaftSpacing="400""#,
        "RetroSynthetic" => r#" ArrowheadHead="Full" ArrowheadType="Angle" ArrowShaftSpacing="400" ArrowType="RetroSynthetic""#,
        _ => return None,
    })
}

/// A ChemDraw `<arrow>` with an arrowhead at its tail only.
fn tail_only(n: roxmltree::Node) -> bool {
    n.attribute("ArrowheadHead").or_else(|| n.attribute("ArrowHeadHead")).is_none()
        && n.attribute("ArrowheadTail").is_some_and(|t| t != "None")
}
/// A ChemDraw `<arrow>` without arrowheads (a plain line or arc).
fn headless(n: roxmltree::Node) -> bool {
    n.attribute("ArrowheadHead").or_else(|| n.attribute("ArrowHeadHead")).is_none()
        && n.attribute("ArrowheadTail").is_none_or(|t| t == "None")
}
enum Graphic {
    Keep,
    /// A superseded or duplicate legacy graphic: dropped silently.
    Drop,
    /// A legacy arrow graphic rewritten as `<arrow>`.
    Arrow,
    /// A legacy line graphic whose `ArrowType` has no arrowhead.
    PlainLine,
    Skip(String),
}

struct Normalizer<'a> {
    src: &'a str,
    out: String,
    skipped: Skipped,
    /// Head/tail of every `<arrow>` in the file (CDXML points).
    arrows: Vec<Ends>,
    /// Superseded graphic id → the id of the object that replaces it.
    superseded: HashMap<String, String>,
    dirty: HashSet<roxmltree::NodeId>,
    /// The colour of the table whose cells are being written out: shapes
    /// without their own take it, as ChemDraw draws them (verify-11).
    ink: Option<String>,
}

/// The two ends of an arrow.
type Ends = ((f64, f64), (f64, f64));
fn graphic_kind(n: roxmltree::Node, arrows: &[Ends]) -> Graphic {
    if n.attribute("SupersededBy").is_some() {
        return Graphic::Drop;
    }
    let ty = n.attribute("GraphicType").unwrap_or("");
    // An arc that is not superseded is a figure of its own (R8-O), unless
    // its twin arrow is in the file (CDX may lose SupersededBy).
    if ty == "Arc" {
        let start = n.attribute("BoundingBox").and_then(floats).filter(|v| v.len() == 4).map(|bb| (bb[0], bb[1]));
        let twin = matches!(n.attribute("ArrowType"), Some(k) if k != "NoHead")
            && start.is_some_and(|s| arrows.iter().any(|&(h, _)| (h.0 - s.0).abs() < 0.6 && (h.1 - s.1).abs() < 0.6));
        return if twin { Graphic::Drop } else { Graphic::Keep };
    }
    if let Some(kind) = n.attribute("ArrowType") {
        if ty != "Line" {
            return Graphic::Skip("legacy curved arrow".into());
        }
        if matches!(kind, "NoHead" | "") {
            return Graphic::PlainLine;
        }
        if legacy_arrow_attrs(kind).is_none() {
            return Graphic::Skip("legacy arrow".into());
        }
        let Some(bb) = n.attribute("BoundingBox").and_then(floats).filter(|v| v.len() == 4) else {
            return Graphic::Skip("legacy arrow".into());
        };
        let (head, tail) = ((bb[0], bb[1]), (bb[2], bb[3]));
        let near = |a: (f64, f64), b: (f64, f64)| (a.0 - b.0).abs() < 0.6 && (a.1 - b.1).abs() < 0.6;
        // CDX from ChemDraw may lose SupersededBy; the twin arrow decides.
        if arrows.iter().any(|&(h, t)| near(h, head) && near(t, tail)) {
            return Graphic::Drop;
        }
        return Graphic::Arrow;
    }
    if GRAPHICS.contains(&ty) {
        Graphic::Keep
    } else if ty.is_empty() {
        Graphic::Skip("graphic".into())
    } else {
        Graphic::Skip(format!("{} graphic", ty.to_lowercase()))
    }
}

impl<'a> Normalizer<'a> {
    fn start_tag(&mut self, n: roxmltree::Node, off: (f64, f64), skip_attr: &[&str]) {
        self.out += "<";
        self.out += n.tag_name().name();
        for a in n.attributes() {
            if skip_attr.contains(&a.name()) {
                continue;
            }
            let v = if off != (0., 0.) {
                shifted(a.name(), a.value(), off).unwrap_or_else(|| a.value().to_string())
            } else {
                a.value().to_string()
            };
            self.out += &format!(r#" {}="{}""#, a.name(), escape(&v));
        }
        let own = |n: roxmltree::Node| n.ancestors().take_while(|a| !a.has_tag_name("table")).any(|a| a.has_attribute("color"));
        if let Some(c) = self.ink.as_ref().filter(|_| matches!(n.tag_name().name(), "graphic" | "curve") && !own(n)) {
            self.out += &format!(r#" color="{}""#, escape(c));
        }
        self.out += ">";
    }
    fn children(&mut self, n: roxmltree::Node, off: (f64, f64)) {
        for c in n.children() {
            if c.is_element() {
                self.element(c, off)
            } else if c.is_text() {
                self.out += &self.src[c.range()]
            }
        }
    }
    fn element(&mut self, n: roxmltree::Node, off: (f64, f64)) {
        let name = n.tag_name().name();
        match name {
            "graphic" => match graphic_kind(n, &self.arrows) {
                Graphic::Drop => return,
                Graphic::Skip(what) => {
                    self.skipped.add(&what);
                    return;
                }
                Graphic::Arrow => {
                    let bb = n.attribute("BoundingBox").and_then(floats).unwrap_or_default();
                    let p = |x: f64, y: f64| format!("{} {} 0", fmt(x + off.0), fmt(y + off.1));
                    self.out += &format!(
                        r#"<arrow id="{}" Head3D="{}" Tail3D="{}""#,
                        escape(n.attribute("id").unwrap_or("0")),
                        p(bb[0], bb[1]),
                        p(bb[2], bb[3])
                    );
                    for k in ["Z", "color", "LineWidth", "HeadSize", "LineType"] {
                        if let Some(v) = n.attribute(k) {
                            self.out += &format!(r#" {k}="{}""#, escape(v))
                        }
                    }
                    self.out += legacy_arrow_attrs(n.attribute("ArrowType").unwrap_or("")).unwrap_or("");
                    self.out += "/>";
                    return;
                }
                Graphic::PlainLine => {
                    self.start_tag(n, off, &["ArrowType", "HeadSize"]);
                    self.children(n, off);
                    self.out += "</graphic>";
                    return;
                }
                Graphic::Keep => {}
            },
            "page" if n.parent_element().is_some_and(|p| !p.has_tag_name("CDXML")) => {
                // A table cell (or other nested page): its contents at its
                // place in the parent.
                let bounds = n
                    .attribute("BoundsInParent")
                    .and_then(floats)
                    .filter(|v| v.len() == 4)
                    .unwrap_or_else(|| vec![0.; 4]);
                let inner = (off.0 + bounds[0], off.1 + bounds[1]);
                for c in n.children().filter(|c| c.is_element()) {
                    if c.has_tag_name("border") {
                        self.border(c, &bounds, off)
                    } else {
                        self.element(c, inner)
                    }
                }
                return;
            }
            "table" if n.children().any(|c| c.has_tag_name("page")) => {
                let outer = self.ink.clone();
                if let Some(c) = n.attribute("color") {
                    self.ink = Some(c.to_string())
                }
                for c in n.children().filter(|c| c.is_element()) {
                    self.element(c, off)
                }
                self.ink = outer;
                return;
            }
            "arrow" if tail_only(n) => {
                // An arrow with its head at the tail end is the same arrow
                // drawn the other way.
                self.out += "<arrow";
                for a in n.attributes() {
                    let (k, v) = match a.name() {
                        "Head3D" => ("Tail3D", a.value().to_string()),
                        "Tail3D" => ("Head3D", a.value().to_string()),
                        "ArrowheadTail" => ("ArrowheadHead", a.value().to_string()),
                        "AngularSize" => (
                            "AngularSize",
                            a.value().trim().parse::<f64>().map_or(a.value().to_string(), |x| fmt(-x)),
                        ),
                        k => (k, a.value().to_string()),
                    };
                    let v = if off != (0., 0.) { shifted(k, &v, off).unwrap_or(v) } else { v };
                    self.out += &format!(r#" {k}="{}""#, escape(&v));
                }
                self.out += ">";
                self.children(n, off);
                self.out += "</arrow>";
                return;
            }
            "arrow" if headless(n) => {
                // Said explicitly, so the reader does not assume a head.
                self.start_tag(n, off, &[]);
                self.out.pop();
                self.out += r#" ArrowheadHead="None">"#;
                self.children(n, off);
                self.out += "</arrow>";
                return;
            }
            "step" if !self.superseded.is_empty() => {
                self.out += "<step";
                for a in n.attributes() {
                    let v = if a.name().starts_with("ReactionStep") {
                        a.value()
                            .split_whitespace()
                            .map(|id| self.superseded.get(id).map_or(id, |s| s.as_str()))
                            .collect::<Vec<_>>()
                            .join(" ")
                    } else {
                        a.value().to_string()
                    };
                    self.out += &format!(r#" {}="{}""#, a.name(), escape(&v));
                }
                self.out += ">";
                self.children(n, off);
                self.out += "</step>";
                return;
            }
            _ => {}
        }
        if off == (0., 0.) && !self.dirty.contains(&n.id()) && self.ink.is_none() {
            self.out += &self.src[n.range()];
            return;
        }
        self.start_tag(n, off, &[]);
        self.children(n, off);
        self.out += &format!("</{name}>");
    }
    /// A table cell border with a visible width as a line.
    fn border(&mut self, b: roxmltree::Node, cell: &[f64], off: (f64, f64)) {
        let width = b.attribute("LineWidth").and_then(|v| v.parse::<f64>().ok()).unwrap_or(1.);
        if width <= 0. {
            return;
        }
        let (x0, y0, x1, y1) = (cell[0] + off.0, cell[1] + off.1, cell[2] + off.0, cell[3] + off.1);
        let (a, c) = match b.attribute("Side") {
            Some("top") => ((x0, y0), (x1, y0)),
            Some("bottom") => ((x0, y1), (x1, y1)),
            Some("left") => ((x0, y0), (x0, y1)),
            Some("right") => ((x1, y0), (x1, y1)),
            _ => return,
        };
        self.out += &format!(
            r#"<graphic id="{}" GraphicType="Line" LineWidth="{}" BoundingBox="{} {} {} {}""#,
            escape(b.attribute("id").unwrap_or("0")),
            fmt(width),
            fmt(a.0),
            fmt(a.1),
            fmt(c.0),
            fmt(c.1)
        );
        if let Some(c) = b.attribute("color") {
            self.out += &format!(r#" color="{}""#, escape(c))
        }
        self.out += "/>";
    }
}

/// The CDXML text the reader understands, plus what was skipped on the
/// way. Text that needs no change is returned as is.
pub fn normalize(xml: &str) -> Result<(Cow<'_, str>, Skipped)> {
    let doc = roxmltree::Document::parse_with_options(
        xml,
        roxmltree::ParsingOptions {
            allow_dtd: true,
            nodes_limit: 4_000_000,
        },
    )
    .map_err(|e| e.to_string())?;
    let root = doc.root_element();
    if !root.has_tag_name("CDXML") {
        return Ok((Cow::Borrowed(xml), Skipped::default()));
    }
    let arrows: Vec<_> = root
        .descendants()
        .filter(|n| n.has_tag_name("arrow"))
        .filter_map(|n| {
            let h = floats(n.attribute("Head3D")?)?;
            let t = floats(n.attribute("Tail3D")?)?;
            (h.len() >= 2 && t.len() >= 2).then(|| ((h[0], h[1]), (t[0], t[1])))
        })
        .collect();
    let superseded: HashMap<String, String> = root
        .descendants()
        .filter(|n| n.has_tag_name("graphic"))
        .filter_map(|n| Some((n.attribute("id")?.to_string(), n.attribute("SupersededBy")?.to_string())))
        .collect();
    let mut dirty = HashSet::new();
    let mut mark = |n: roxmltree::Node| {
        for a in n.ancestors() {
            if !dirty.insert(a.id()) {
                break;
            }
        }
    };
    for n in root.descendants().filter(|n| n.is_element()) {
        let hit = match n.tag_name().name() {
            "graphic" => !matches!(graphic_kind(n, &arrows), Graphic::Keep),
            "page" => n.parent_element() != Some(root),
            "step" => !superseded.is_empty(),
            "arrow" => tail_only(n) || headless(n),
            _ => false,
        };
        if hit {
            mark(n)
        }
    }
    let pages: Vec<roxmltree::Node> = root.children().filter(|c| c.has_tag_name("page")).collect();
    if dirty.is_empty() && pages.len() == 1 {
        return Ok((Cow::Borrowed(xml), Skipped::default()));
    }
    let mut w = Normalizer {
        src: xml,
        out: String::with_capacity(xml.len()),
        skipped: Skipped::default(),
        arrows,
        superseded,
        dirty,
        ink: None,
    };
    w.start_tag(root, (0., 0.), &[]);
    let mut page_open = false;
    let mut dy = 0.;
    for c in root.children() {
        if !c.is_element() {
            continue;
        }
        if c.has_tag_name("page") {
            if !page_open {
                w.start_tag(c, (0., 0.), &[]);
                page_open = true;
            }
            // Further pages go below the previous ones.
            w.children_at(c, (0., dy));
            let bb = c.attribute("BoundingBox").and_then(floats).filter(|v| v.len() == 4);
            dy += bb.map_or(720., |b| (b[3] - b[1]).abs().max(1.)) + 36.;
        } else {
            w.element(c, (0., 0.));
        }
    }
    if page_open {
        w.out += "</page>";
    }
    w.out += "</CDXML>";
    Ok((Cow::Owned(w.out), w.skipped))
}
impl Normalizer<'_> {
    fn children_at(&mut self, page: roxmltree::Node, off: (f64, f64)) {
        for c in page.children() {
            if c.is_element() {
                self.element(c, off)
            }
        }
    }
}

// ------------------------------------------------------------ embedded pictures

/// Picture data of a ChemDraw `<embeddedobject>`, kept verbatim so saving
/// writes it back. Attributes other than `id`, `BoundingBox` and `Z`.
#[derive(Clone, Debug, Default, PartialEq, Serialize, Deserialize)]
pub struct Embedded {
    pub attrs: Vec<(String, String)>,
    /// Pixel size of the JPEG or PNG data, found once on reading.
    #[serde(default)]
    pub pixels: Option<(u32, u32)>,
}
impl Embedded {
    /// The picture format for the placeholder ("JPEG", "PNG", "EMF", …).
    pub fn format(&self) -> &str {
        for (k, name) in [
            ("JPEG", "JPEG"),
            ("PNG", "PNG"),
            ("GIF", "GIF"),
            ("TIFF", "TIFF"),
            ("BMP", "BMP"),
            ("EnhancedMetafile", "EMF"),
            ("CompressedEnhancedMetafile", "EMF"),
            ("WindowsMetafile", "WMF"),
            ("MacPICT", "PICT"),
            ("OLEObject", "OLE"),
        ] {
            if self.attrs.iter().any(|a| a.0 == k) {
                return name;
            }
        }
        "picture"
    }
    /// Pixel size of the picture when its JPEG or PNG data decodes.
    pub fn decode_size(&self) -> Option<(u32, u32)> {
        let data = self.attrs.iter().find(|a| a.0 == "PNG" || a.0 == "JPEG")?;
        let bytes = crate::pictures::bytes(&data.1)?;
        let r = image::ImageReader::new(std::io::Cursor::new(bytes)).with_guessed_format().ok()?;
        r.into_dimensions().ok()
    }
}
/// Decodes base64 text (whitespace ignored).
pub fn base64(s: &str) -> Option<Vec<u8>> {
    let mut out = Vec::with_capacity(s.len() * 3 / 4);
    let (mut acc, mut bits) = (0u32, 0);
    for c in s.bytes() {
        let v = match c {
            b'A'..=b'Z' => c - b'A',
            b'a'..=b'z' => c - b'a' + 26,
            b'0'..=b'9' => c - b'0' + 52,
            b'+' | b'-' => 62,
            b'/' | b'_' => 63,
            b'=' => break,
            c if c.is_ascii_whitespace() => continue,
            _ => return None,
        };
        acc = (acc << 6) | u32::from(v);
        bits += 6;
        if bits >= 8 {
            bits -= 8;
            out.push((acc >> bits) as u8);
            acc &= (1 << bits) - 1;
        }
    }
    Some(out)
}
/// The placeholder figure of an `<embeddedobject>`: a dashed rectangle over
/// the picture's bounds that keeps the picture data.
pub fn picture(n: roxmltree::Node, scale: f32) -> Option<crate::figures::Figure> {
    let bb = floats(n.attribute("BoundingBox")?)?;
    if bb.len() != 4 {
        return None;
    }
    let (a, b) = (
        vec2(bb[0].min(bb[2]) as f32, bb[1].min(bb[3]) as f32) * scale,
        vec2(bb[0].max(bb[2]) as f32, bb[1].max(bb[3]) as f32) * scale,
    );
    let b = b.max(a + V::splat(2.));
    let pen = crate::figures::Pen {
        dashed: true,
        width: 0.8,
        rgb: [120, 128, 140],
        ..Default::default()
    };
    let mut f = crate::figures::Figure::new(crate::figures::FigureKind::Rectangle, a, b, pen);
    let attrs = n
        .attributes()
        .filter(|a| !matches!(a.name(), "id" | "BoundingBox" | "Z" | "BondpaperPageDefinition"))
        .take(64)
        .map(|a| (a.name().to_string(), a.value().to_string()))
        .collect();
    let mut e = Embedded { attrs, pixels: None };
    e.pixels = e.decode_size();
    f.embedded = Some(Box::new(e));
    f.valid().then_some(f)
}
/// The `<embeddedobject>` element of a picture placeholder.
pub fn embedded_xml(e: &Embedded, id: usize, lo: V, hi: V) -> String {
    let mut s = format!(
        r#"<embeddedobject id="{id}" BoundingBox="{:.4} {:.4} {:.4} {:.4}""#,
        lo.x, lo.y, hi.x, hi.y
    );
    for (k, v) in &e.attrs {
        if xml_name(k) {
            s += &format!(r#" {k}="{}""#, escape(v))
        }
    }
    s + "/>"
}
fn xml_name(s: &str) -> bool {
    let mut c = s.chars();
    c.next().is_some_and(|f| f.is_ascii_alphabetic()) && c.all(|x| x.is_ascii_alphanumeric() || x == '_' || x == '-')
}
/// Extra marks of a picture placeholder: its diagonals and the format.
pub fn placeholder_marks(f: &crate::figures::Figure) -> Vec<crate::render::Mark> {
    let Some(e) = &f.embedded else { return vec![] };
    let c = f.corners();
    let mut out = vec![];
    if c.len() == 4 {
        out.push(crate::render::Mark::Path(
            vec![c[0], c[2]],
            crate::figures::Pen { width: 0.5, rgb: [190, 196, 204], ..Default::default() },
        ));
        out.push(crate::render::Mark::Path(
            vec![c[1], c[3]],
            crate::figures::Pen { width: 0.5, rgb: [190, 196, 204], ..Default::default() },
        ));
    }
    let size = (f.x.length().min(f.y.length()) * 0.25).clamp(5., 11.);
    let label = match e.pixels {
        Some((w, h)) => format!("Picture ({}, {w}×{h})", e.format()),
        None => format!("Picture ({})", e.format()),
    };
    out.push(crate::render::Mark::Text(
        f.center,
        label,
        size,
        eframe::egui::Color32::from_rgb(110, 118, 130),
    ));
    out
}

// ------------------------------------------------------------ reaction schemes

/// An object of a stored reaction step: a molecule (any of its atoms) or a
/// caption (its index and text, which must still match).
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub enum StepRef {
    Atom(usize),
    Note(usize, String),
}
/// One `<step>` of a ChemDraw reaction scheme, as read.
#[derive(Clone, Debug, Default, PartialEq, Serialize, Deserialize)]
pub struct SchemeStep {
    /// Scheme this step belongs to (steps of one scheme share it).
    #[serde(default)]
    pub scheme: u32,
    /// Index into `Doc::arrows` and the arrow's ends when read: the stored
    /// roles apply while that arrow is unchanged.
    pub arrow: usize,
    pub tail: V,
    pub head: V,
    #[serde(default)]
    pub reactants: Vec<StepRef>,
    #[serde(default)]
    pub products: Vec<StepRef>,
    #[serde(default)]
    pub above: Vec<StepRef>,
    #[serde(default)]
    pub below: Vec<StepRef>,
}
impl SchemeStep {
    fn refs_mut(&mut self) -> impl Iterator<Item = &mut Vec<StepRef>> {
        [&mut self.reactants, &mut self.products, &mut self.above, &mut self.below].into_iter()
    }
}

/// Reads the `<scheme>` elements. `ids` maps a CDXML id to what it became.
pub fn read_schemes(root: roxmltree::Node, d: &mut Doc, ids: &HashMap<String, StepRef>, arrow_ids: &HashMap<String, usize>) {
    for (k, scheme) in root.descendants().filter(|n| n.has_tag_name("scheme")).enumerate() {
        // Steps Bondpaper worked out from the drawing (to carry atom maps)
        // are not stored roles: the drawing gives them again.
        for step in scheme.children().filter(|n| n.has_tag_name("step") && n.attribute("BondpaperComputed") != Some("yes")) {
            let list = |key: &str| -> Vec<StepRef> {
                let mut v: Vec<StepRef> = vec![];
                for id in step.attribute(key).unwrap_or("").split_whitespace() {
                    if let Some(r) = ids.get(id) {
                        if !v.contains(r) {
                            v.push(r.clone())
                        }
                    }
                }
                v
            };
            let Some(&arrow) = step
                .attribute("ReactionStepArrows")
                .unwrap_or("")
                .split_whitespace()
                .find_map(|id| arrow_ids.get(id))
            else {
                continue;
            };
            let Some(a) = d.arrows.get(arrow) else { continue };
            d.schemes.push(SchemeStep {
                scheme: k as u32,
                arrow,
                tail: a.0,
                head: a.1,
                reactants: list("ReactionStepReactants"),
                products: list("ReactionStepProducts"),
                above: list("ReactionStepObjectsAboveArrow"),
                below: list("ReactionStepObjectsBelowArrow"),
            })
        }
    }
}
/// The CDXML id map for `read_schemes`: fragments and groups map to their
/// first atom, captions to their note.
pub fn step_ids(
    root: roxmltree::Node,
    d: &Doc,
    map: &HashMap<&str, usize>,
    objects: &[(roxmltree::NodeId, crate::groups::Kind, usize)],
) -> (HashMap<String, StepRef>, HashMap<String, usize>) {
    let mut ids = HashMap::new();
    let mut arrows = HashMap::new();
    let doc = root.document();
    for &(node, kind, i) in objects {
        let Some(id) = doc.get_node(node).and_then(|n| n.attribute("id")) else { continue };
        match kind {
            crate::groups::Kind::Note => {
                if let Some(c) = d.notes.get(i) {
                    ids.insert(id.to_string(), StepRef::Note(i, c.1.clone()));
                }
            }
            crate::groups::Kind::Arrow => {
                arrows.insert(id.to_string(), i);
            }
            _ => {}
        }
    }
    for n in root.descendants().filter(|n| n.has_tag_name("fragment") || n.has_tag_name("group")) {
        let Some(id) = n.attribute("id") else { continue };
        if let Some(&atom) = n
            .descendants()
            .filter(|x| x.has_tag_name("n"))
            .find_map(|x| map.get(x.attribute("id")?))
        {
            ids.entry(id.to_string()).or_insert(StepRef::Atom(atom));
        }
    }
    (ids, arrows)
}
/// Keeps stored steps pointing at the same atoms after atom `i` is removed.
pub fn atom_removed(d: &mut Doc, i: usize) {
    for s in &mut d.schemes {
        for list in s.refs_mut() {
            list.retain(|r| *r != StepRef::Atom(i));
            for r in list.iter_mut() {
                if let StepRef::Atom(a) = r {
                    *a -= usize::from(*a > i)
                }
            }
        }
    }
}
/// Arrows or captions at the sorted indices `removed` are about to be
/// deleted (`groups::forget`): steps of a removed arrow go, later arrow and
/// caption indices shift down (round-6 review).
pub fn objects_removed(d: &mut Doc, k: crate::groups::Kind, removed: &[usize]) {
    use crate::groups::Kind;
    if d.schemes.is_empty() || removed.is_empty() {
        return;
    }
    let shift = |i: usize| i - removed.partition_point(|r| *r < i);
    match k {
        Kind::Arrow => {
            d.schemes.retain(|s| removed.binary_search(&s.arrow).is_err());
            for s in &mut d.schemes {
                s.arrow = shift(s.arrow)
            }
        }
        Kind::Note => {
            for s in &mut d.schemes {
                for list in s.refs_mut() {
                    list.retain(|r| !matches!(r, StepRef::Note(n, _) if removed.binary_search(n).is_ok()));
                    for r in list.iter_mut() {
                        if let StepRef::Note(n, _) = r {
                            *n = shift(*n)
                        }
                    }
                }
            }
        }
        _ => {}
    }
}
/// Arrows or captions were reordered (`groups::permute`).
pub fn objects_permuted(d: &mut Doc, k: crate::groups::Kind, new_of_old: &[usize]) {
    use crate::groups::Kind;
    for s in &mut d.schemes {
        match k {
            Kind::Arrow => {
                if let Some(&n) = new_of_old.get(s.arrow) {
                    s.arrow = n
                }
            }
            Kind::Note => {
                for list in s.refs_mut() {
                    for r in list.iter_mut() {
                        if let StepRef::Note(n, _) = r {
                            if let Some(&m) = new_of_old.get(*n) {
                                *n = m
                            }
                        }
                    }
                }
            }
            _ => {}
        }
    }
}
/// Stored steps that still apply (their arrow is where it was read): the
/// ones a save writes back. A step whose arrow was moved or deleted is not
/// content a save can lose (round-6 review).
pub fn live_steps(d: &Doc) -> usize {
    d.schemes.iter().filter(|s| unchanged(d, s)).count()
}
fn unchanged(d: &Doc, s: &SchemeStep) -> bool {
    d.arrows.get(s.arrow).is_some_and(|a| (s.tail - a.0).length() < 0.5 && (s.head - a.1).length() < 0.5)
}
/// Drops references that point nowhere (on load).
pub fn sanitize(d: &mut Doc) {
    let (atoms, notes, arrows) = (d.atoms.len(), d.notes.len(), d.arrows.len());
    d.schemes.retain(|s| s.arrow < arrows && s.tail.is_finite() && s.head.is_finite());
    d.schemes.truncate(4096);
    for s in &mut d.schemes {
        for list in s.refs_mut() {
            list.retain(|r| match r {
                StepRef::Atom(a) => *a < atoms,
                StepRef::Note(n, _) => *n < notes,
            });
            list.truncate(256)
        }
    }
}
/// The stored step of arrow `k`, while that arrow is where it was read.
pub fn stored_step(d: &Doc, k: usize) -> Option<&SchemeStep> {
    let a = d.arrows.get(k)?;
    d.schemes
        .iter()
        .find(|s| s.arrow == k && (s.tail - a.0).length() < 0.5 && (s.head - a.1).length() < 0.5)
}
/// The parts of a stored step (`reaction_view::Step::parts`), resolving
/// atoms to their molecule in `groups`.
pub fn stored_parts(d: &Doc, groups: &[Vec<usize>], s: &SchemeStep) -> Vec<(crate::reaction_view::Role, crate::reaction_view::Part)> {
    use crate::reaction_view::{Part, Role};
    let mut out: Vec<(Role, Part)> = vec![];
    for (role, list) in [
        (Role::Reactant, &s.reactants),
        (Role::Product, &s.products),
        (Role::Above, &s.above),
        (Role::Below, &s.below),
    ] {
        for r in list {
            let part = match r {
                StepRef::Atom(a) => match groups.iter().position(|g| g.binary_search(a).is_ok()) {
                    Some(m) => Part::Molecule(m),
                    None => continue,
                },
                StepRef::Note(n, text) => match d.notes.get(*n) {
                    Some(c) if &c.1 == text => Part::Note(*n),
                    _ => continue,
                },
            };
            if !out.iter().any(|x| x.1 == part) {
                out.push((role, part))
            }
        }
    }
    out
}
/// `<scheme>` elements for the stored steps whose arrow is unchanged. `fragment[i]` is
/// the CDXML id of the fragment holding atom `i`; `notes` and `arrows` the
/// ids of captions and arrows.
pub fn schemes_xml(d: &Doc, fragment: &[usize], notes: &[usize], arrows: &[usize], plusses: &[usize], next: &mut usize) -> String {
    if d.schemes.is_empty() {
        return String::new();
    }
    use crate::reaction_view::{Part, Role};
    let groups = d.groups();
    let mut by_scheme: Vec<(u32, Vec<String>)> = vec![];
    for s in &d.schemes {
        if !unchanged(d, s) {
            continue;
        }
        let Some(&arrow) = arrows.get(s.arrow) else { continue };
        let parts = stored_parts(d, &groups, s);
        let ids = |role: Role| -> String {
            let mut v: Vec<usize> = vec![];
            for &(r, p) in &parts {
                if r != role {
                    continue;
                }
                let id = match p {
                    Part::Molecule(m) => groups.get(m).and_then(|g| g.first()).and_then(|&a| fragment.get(a)).copied(),
                    Part::Note(n) => notes.get(n).copied(),
                };
                if let Some(id) = id.filter(|id| !v.contains(id)) {
                    v.push(id)
                }
            }
            v.iter().map(|x| x.to_string()).collect::<Vec<_>>().join(" ")
        };
        let mut x = format!(r#"<step id="{next}""#);
        *next += 1;
        for (name, role) in [
            ("ReactionStepReactants", Role::Reactant),
            ("ReactionStepProducts", Role::Product),
        ] {
            let v = ids(role);
            if !v.is_empty() {
                x += &format!(r#" {name}="{v}""#)
            }
        }
        x += &format!(r#" ReactionStepArrows="{arrow}""#);
        for (name, role) in [
            ("ReactionStepObjectsAboveArrow", Role::Above),
            ("ReactionStepObjectsBelowArrow", Role::Below),
        ] {
            let v = ids(role);
            if !v.is_empty() {
                x += &format!(r#" {name}="{v}""#)
            }
        }
        // Atom maps and plus signs (R7-1).
        x += &crate::cdxml_attrs::step_extras(d, &parts, &groups, plusses);
        x += "/>";
        match by_scheme.iter_mut().find(|e| e.0 == s.scheme) {
            Some(e) => e.1.push(x),
            None => by_scheme.push((s.scheme, vec![x])),
        }
    }
    let mut out = String::new();
    for (_, list) in by_scheme {
        out += &format!(r#"<scheme id="{next}">"#);
        *next += 1;
        out += &list.concat();
        out += "</scheme>";
    }
    out
}

// ------------------------------------------------------------ coloured areas

/// Atoms of `bonds` in ring order when they form one simple cycle.
fn cycle(bonds: &[(usize, usize)]) -> Option<Vec<usize>> {
    if bonds.len() < 3 {
        return None;
    }
    let mut deg: HashMap<usize, Vec<usize>> = HashMap::new();
    for &(a, b) in bonds {
        deg.entry(a).or_default().push(b);
        deg.entry(b).or_default().push(a);
    }
    if deg.values().any(|v| v.len() != 2) || deg.len() != bonds.len() {
        return None;
    }
    let start = bonds[0].0;
    let mut ring = vec![start];
    let mut prev = usize::MAX;
    let mut at = start;
    loop {
        let next = *deg[&at].iter().find(|&&x| x != prev)?;
        if next == start {
            break;
        }
        if ring.contains(&next) {
            return None;
        }
        ring.push(next);
        prev = at;
        at = next;
    }
    (ring.len() == bonds.len()).then_some(ring)
}
/// Reads `<ColoredMolecularArea>`: a closed ring of bonds is a ring fill,
/// anything else highlights its atoms and bonds. `bond_ids` maps a bond's
/// CDXML id to its atoms.
pub fn read_colored_areas(
    root: roxmltree::Node,
    d: &mut Doc,
    map: &HashMap<&str, usize>,
    colors: &[[u8; 3]],
    skipped: &mut Skipped,
) {
    let mut bond_ids: HashMap<&str, (usize, usize)> = HashMap::new();
    for b in root.descendants().filter(|n| n.has_tag_name("b")) {
        if let (Some(id), Some(x), Some(y)) = (
            b.attribute("id"),
            b.attribute("B").and_then(|v| map.get(v)),
            b.attribute("E").and_then(|v| map.get(v)),
        ) {
            bond_ids.insert(id, (*x, *y));
        }
    }
    for n in root.descendants().filter(|n| n.has_tag_name("ColoredMolecularArea")) {
        let rgb = n
            .attribute("bgcolor")
            .and_then(|v| v.parse::<usize>().ok())
            .and_then(|k| match k {
                0 => Some([0, 0, 0]),
                1 => Some([255, 255, 255]),
                k => colors.get(k - 2).copied(),
            });
        let Some(rgb) = rgb else {
            skipped.add("coloured area");
            continue;
        };
        let mut atoms = vec![];
        let mut bonds = vec![];
        for id in n.attribute("BasisObjects").unwrap_or("").split_whitespace() {
            if let Some(&i) = map.get(id) {
                atoms.push(i)
            } else if let Some(&(a, b)) = bond_ids.get(id) {
                bonds.push((a, b))
            }
        }
        if atoms.is_empty() && bonds.is_empty() {
            skipped.add("coloured area");
            continue;
        }
        let highlight = n.attribute("BondpaperHighlight") == Some("yes");
        match cycle(&bonds).filter(|_| atoms.is_empty() && !highlight) {
            Some(ring) => d.ring_fills.push(crate::colors::RingFill { atoms: ring, rgb }),
            None => {
                for &i in &atoms {
                    d.atoms[i].highlight = Some(rgb)
                }
                for (a, b) in bonds {
                    if let Some(k) = d.bonds.iter().position(|&Bond(x, y, _)| (x, y) == (a, b) || (x, y) == (b, a)) {
                        d.meta_mut(k).highlight = Some(rgb)
                    }
                }
            }
        }
    }
}
/// `<ColoredMolecularArea>` elements for the ring fills and highlights of
/// the structure `group`. `bond_id` gives a bond's CDXML id; `color` the
/// colour table index of an RGB value.
pub fn colored_areas_xml(
    d: &Doc,
    group: &[usize],
    bond_id: &dyn Fn(usize, usize) -> Option<usize>,
    color: &mut dyn FnMut([u8; 3]) -> usize,
    next: &mut usize,
) -> String {
    let mut s = String::new();
    for f in d.ring_fills.iter().filter(|f| f.atoms.first().is_some_and(|a| group.contains(a))) {
        let n = f.atoms.len();
        let ids: Option<Vec<usize>> = (0..n).map(|k| bond_id(f.atoms[k], f.atoms[(k + 1) % n])).collect();
        let Some(ids) = ids else { continue };
        s += &format!(
            r#"<ColoredMolecularArea id="{next}" bgcolor="{}" BasisObjects="{}"/>"#,
            color(f.rgb),
            ids.iter().map(|x| x.to_string()).collect::<Vec<_>>().join(" ")
        );
        *next += 1
    }
    let mut by_color: Vec<([u8; 3], Vec<usize>)> = vec![];
    let mut add = |rgb: [u8; 3], id: usize| match by_color.iter_mut().find(|x| x.0 == rgb) {
        Some(x) => x.1.push(id),
        None => by_color.push((rgb, vec![id])),
    };
    // Highlights read from ChemDraw's per-object highlightColor are written
    // back as that attribute (`crate::highlight_xml`).
    for &i in group {
        if let (Some(rgb), false) = (d.atoms[i].highlight, d.atoms[i].highlight_own) {
            add(rgb, i + 2)
        }
    }
    for (k, &Bond(a, b, _)) in d.bonds.iter().enumerate() {
        if let (Some(rgb), true, false) = (d.meta(k).highlight, group.contains(&a), d.meta(k).highlight_own) {
            if let Some(id) = bond_id(a, b) {
                add(rgb, id)
            }
        }
    }
    for (rgb, ids) in by_color {
        s += &format!(
            r#"<ColoredMolecularArea id="{next}" bgcolor="{}" BondpaperHighlight="yes" BasisObjects="{}"/>"#,
            color(rgb),
            ids.iter().map(|x| x.to_string()).collect::<Vec<_>>().join(" ")
        );
        *next += 1
    }
    s
}

// ------------------------------------------------------------ repairs

/// Values one bad object would make `Doc::validate` refuse for the whole
/// document: such objects are fixed or dropped and counted instead.
pub fn repair(d: &mut Doc, skipped: &mut Skipped) {
    let valid = |p: V| p.is_finite() && p.abs().max_elem() < 1e6;
    let mut drop = vec![];
    for (i, a) in d.atoms.iter_mut().enumerate() {
        if !valid(a.p)
            || crate::model::element(&a.e).is_none() && !crate::labels::storable(&a.e)
            || a.query.as_ref().is_some_and(|q| !q.valid())
        {
            drop.push(i);
            continue;
        }
        if !a.number.valid() {
            a.number = Default::default();
        }
        if a.fixed_h.is_some_and(|n| n > 9) {
            a.fixed_h = None;
            skipped.add("hydrogen count")
        }
        if a.isotope != 0 && crate::isotopes::isotope_mass(&a.e, a.isotope).is_none() {
            a.isotope = 0;
            skipped.add("isotope")
        }
        if !(-8..=8).contains(&a.q) {
            a.q = a.q.clamp(-8, 8);
            skipped.add("charge")
        }
    }
    skipped.add_n("atom", drop.len());
    if !drop.is_empty() {
        crate::link_basis::remove_atoms(d, drop)
    }
    if d.atoms.len() > 5000 {
        // The structures beyond the atom limit are left out.
        let extra: Vec<usize> = (5000..d.atoms.len()).collect();
        skipped.add_n("atom", extra.len());
        crate::link_basis::remove_atoms(d, extra);
    }
    // Objects are removed through `groups::remove_object`, so groups,
    // annotations, grids and reaction steps keep pointing at the same
    // objects (round-6 review).
    use crate::groups::{remove_object, Kind};
    let bad: Vec<usize> = (0..d.figures.len()).filter(|&i| !d.figures[i].valid() || i >= 2048).collect();
    skipped.add_n("graphic", bad.len());
    for &i in bad.iter().rev() {
        remove_object(d, Kind::Figure, i)
    }
    let bad: Vec<usize> = (0..d.notes.len()).filter(|&i| !(valid(d.notes[i].0) && d.notes[i].valid())).collect();
    skipped.add_n("caption", bad.len());
    for &i in bad.iter().rev() {
        remove_object(d, Kind::Note, i)
    }
    let bad: Vec<usize> = (0..d.arrows.len())
        .filter(|&i| {
            let a = &d.arrows[i];
            !(a.valid() && valid(a.0) && valid(a.1))
        })
        .collect();
    skipped.add_n("arrow", bad.len());
    for &i in bad.iter().rev() {
        remove_object(d, Kind::Arrow, i)
    }
    let before = d.plates.len() + d.gels.len();
    d.plates.retain(|p| p.valid());
    d.gels.retain(|g| g.valid());
    skipped.add_n("plate", before - d.plates.len() - d.gels.len());
    // Bonds between missing or identical atoms, and repeats.
    let mut pairs = HashSet::new();
    let n = d.atoms.len();
    let mut k = 0;
    let mut dropped = 0;
    while k < d.bonds.len() {
        let Bond(a, b, kind) = d.bonds[k];
        if a == b
            || a.max(b) >= n
            || !(1..=crate::model::MAX_BOND_KIND).contains(&kind) && !crate::query::is_query_bond(kind)
            || !pairs.insert((a.min(b), a.max(b)))
        {
            d.remove_bond(k);
            dropped += 1;
        } else {
            k += 1
        }
    }
    skipped.add_n("bond", dropped);
    sanitize(d);
}

// ------------------------------------------------------------ reader helpers

/// Number of attachment points of an expanded-group node.
pub fn ports(n: roxmltree::Node) -> usize {
    n.children()
        .filter(|c| c.has_tag_name("fragment"))
        .flat_map(|f| f.children())
        .filter(|c| c.attribute("NodeType") == Some("ExternalConnectionPoint"))
        .count()
}
/// The label text of a node, as shown (any run fonts joined).
pub fn text_label(n: roxmltree::Node) -> Option<String> {
    let t = n.children().find(|c| c.has_tag_name("t"))?;
    let s: String = t.descendants().filter(|x| x.is_text()).filter_map(|x| x.text()).collect();
    let s = s.trim().to_string();
    crate::labels::storable(&s).then_some(s)
}
/// An `<arrow>` whose arrowhead combination has no Bondpaper arrow kind, as
/// a line figure with the same arrowheads.
pub fn arrow_line(n: roxmltree::Node, tail: V, head: V, scale: f32, colors: &[[u8; 3]]) -> Option<crate::figures::Figure> {
    use crate::figures::{Figure, FigureKind, Pen, Tip};
    let tip = |k: &str| match n.attribute(k).unwrap_or("None") {
        "Full" => Tip::Full,
        "HalfLeft" => Tip::Left,
        "HalfRight" => Tip::Right,
        _ => Tip::None,
    };
    let mut pen = Pen { start: tip("ArrowheadTail"), end: tip("ArrowheadHead"), ..Default::default() };
    if let Some(w) = n.attribute("LineWidth").and_then(|v| v.parse::<f32>().ok()).filter(|w| w.is_finite()) {
        pen.width = (w * scale).clamp(0.25, 16.)
    }
    if let Some(c) = n.attribute("color").and_then(|v| crate::fidelity::table_color(v, colors)) {
        pen.rgb = c
    }
    pen.dashed = n.attribute("LineType").is_some_and(|t| t.contains("Dash"));
    // A bold line is drawn at the bold width (R8-V).
    if n.attribute("LineType").is_some_and(|t| t.contains("Bold")) {
        let root = n.document().root_element();
        let bold = ["BoldWidth"].iter().find_map(|k| n.attribute(*k).or_else(|| root.attribute(*k))).and_then(|v| v.trim().parse::<f32>().ok());
        pen.width = (bold.filter(|w| w.is_finite() && *w > 0.).unwrap_or(2.) * scale).clamp(0.25, 16.)
    }
    if (head - tail).length() < 0.01 {
        return None;
    }
    let mut f = match arc_points(n, tail, head, scale) {
        Some(ctrl) => crate::curves::new_curve(&ctrl, pen),
        None => Figure::new(FigureKind::Line, tail, head, pen),
    };
    if !f.valid() {
        regularize(&mut f)
    }
    f.valid().then_some(f)
}
/// Bezier control points (anchor, out, in, anchor…) of a curved ChemDraw
/// arrow: an arc of `AngularSize` degrees about `Center3D` from the tail.
fn arc_points(n: roxmltree::Node, tail: V, head: V, scale: f32) -> Option<Vec<V>> {
    let sweep = n.attribute("AngularSize")?.trim().parse::<f32>().ok().filter(|a| a.is_finite() && a.abs() >= 0.1)?;
    let c = floats(n.attribute("Center3D")?)?;
    let c = vec2(*c.first()? as f32, *c.get(1)? as f32) * scale;
    let r = (tail - c).length();
    if !(1e-3..1e6).contains(&r) {
        return None;
    }
    let a0 = (tail - c).y.atan2((tail - c).x);
    let at = |a: f32| c + vec2(a.cos(), a.sin()) * r;
    let s = sweep.to_radians().clamp(-std::f32::consts::TAU, std::f32::consts::TAU);
    // The sign that ends the arc at the head.
    let s = if (at(a0 + s) - head).length() <= (at(a0 - s) - head).length() { s } else { -s };
    let k = (s.abs() / std::f32::consts::FRAC_PI_2).ceil().max(1.) as usize;
    let phi = s / k as f32;
    let h = 4. / 3. * (phi / 4.).tan() * r;
    let tangent = |a: f32| vec2(-a.sin(), a.cos());
    let mut out = vec![at(a0)];
    for i in 0..k {
        let (a, b) = (a0 + phi * i as f32, a0 + phi * (i + 1) as f32);
        out.extend([at(a) + tangent(a) * h, at(b) - tangent(b) * h, at(b)]);
    }
    crate::curves::valid_points_len(out.len()).then_some(out)
}
/// The status after pasting `incoming`: ChemDraw content lists what was
/// not read, as opening a file does.
pub fn paste_status(incoming: &crate::clipboard::Incoming) -> String {
    let unread = match incoming {
        crate::clipboard::Incoming::Cdx(b) => {
            // (R12-2: CDX properties the reader has no decoding for count too.)
            let list: Vec<String> = crate::cdx::to_cdxml(b).ok().and_then(|t| crate::savefmt::unread_cdxml(&t)).into_iter().chain(crate::cdx::unread_note(b)).collect();
            (!list.is_empty()).then(|| list.join(", "))
        }
        crate::clipboard::Incoming::Text(t) if t.contains("<CDXML") => crate::savefmt::unread_cdxml(t),
        _ => None,
    };
    match unread {
        Some(list) => open_status("from the clipboard", Some(&list)).replacen("Opened", "Pasted", 1),
        None => "Pasted from the clipboard".into(),
    }
}

/// Makes a ChemDraw shape Bondpaper's figure model can hold: an ellipse or
/// box given by two non-perpendicular (conjugate) axes gets its principal
/// axes, and a shape smaller than one unit grows to one unit (R6-1).
pub fn regularize(f: &mut crate::figures::Figure) {
    use crate::figures::FigureKind;
    if f.kind.linear() || matches!(f.kind, FigureKind::Curve | FigureKind::Polygon) {
        if f.x.length() < 1. {
            f.x = if f.x.length() > 1e-6 { f.x.normalized() * 1.001 } else { vec2(1.001, 0.) }
        }
        return;
    }
    let (u, v) = (f.x, f.y);
    if u.length() > 1e-6 && v.length() > 1e-6 && u.normalized().dot(v.normalized()).abs() >= 0.005 {
        // Principal axes from the eigenvectors of u uT + v vT.
        let (a, b, c) = (u.x * u.x + v.x * v.x, u.x * u.y + v.x * v.y, u.y * u.y + v.y * v.y);
        let mid = (a + c) * 0.5;
        let r = ((a - c) * (a - c) * 0.25 + b * b).sqrt();
        let (l1, l2) = (mid + r, (mid - r).max(0.));
        let e1 = if b.abs() > 1e-9 {
            vec2(l1 - c, b).normalized()
        } else if a >= c {
            vec2(1., 0.)
        } else {
            vec2(0., 1.)
        };
        let side = if u.x * v.y - u.y * v.x >= 0. { 1. } else { -1. };
        f.x = e1 * l1.sqrt();
        f.y = vec2(-e1.y, e1.x) * side * l2.sqrt();
    }
    // Exactly perpendicular, each axis at least one unit.
    let ex = if f.x.length() > 1e-6 { f.x.normalized() } else { vec2(1., 0.) };
    let side = if ex.x * f.y.y - ex.y * f.y.x >= 0. { 1. } else { -1. };
    // A hair over one unit, so rounding keeps it valid.
    let (lx, ly) = (f.x.length().max(1.001), f.y.length().max(1.001));
    f.x = ex * lx;
    f.y = vec2(-ex.y, ex.x) * side * ly;
}
