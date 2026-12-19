//! Bondpaper-written CDXML and CDX that ChemDraw opens like the original
//! (R9-R).
//!
//! Three things decide how ChemDraw shows a file Bondpaper wrote:
//!
//! - **Drawing order.** ChemDraw draws every node, bond, text, shape and
//!   arrow in the order of its `Z`, one sequence for the whole page, and an
//!   object without `Z` goes to the bottom. [`finish`] gives every drawn
//!   object a `Z`: objects read from a ChemDraw file keep their own value
//!   (moved up only when a new object has to fit in between), and new
//!   objects follow Bondpaper's drawing order (`Doc::base_marks`: plates,
//!   shapes, bonds, ring circles, labels, arrows, symbols, captions).
//! - **Page and coordinates.** A document read from ChemDraw keeps its page
//!   (`Source::page`: BoundingBox, header and footer positions, pages across
//!   and down, trim marks, poster settings) and is written at its own
//!   coordinates. A new drawing is placed on as many pages as it needs, so
//!   ChemDraw never asks to enlarge the document ([`place`]).
//! - **Attributes Bondpaper has no model for.** Each node, bond, fragment,
//!   caption, shape and arrow read from ChemDraw keeps the attributes that
//!   Bondpaper does not write itself (warnings and their switch, stereo
//!   descriptors, bond ordering of a Newman centre, clean-up flags …) in
//!   `Source::sets`, addressed by a handle on the object, and [`finish`]
//!   writes them back. Attributes that hold object ids are renumbered to the
//!   ids of the new file, and dropped when an object they name is gone.
//!   Attributes that Bondpaper writes from its own model ([`owned`]) are
//!   never kept, so an edit always wins.
//!
//! The writer marks elements with private attributes (`BondpaperKeep`,
//! `BondpaperLayer`, `BondpaperZ`); [`finish`] reads and removes them.
//! Files that Bondpaper wrote from its own drawings (no `BondpaperSource`
//! on the root) are read without a `Source`, so their round trip is
//! unchanged.
use crate::{files::escape, model::Doc};
use emath::{vec2, Vec2 as V};
use serde::{Deserialize, Serialize};
use std::collections::{BTreeMap, HashMap};

/// What a document read from ChemDraw keeps for writing it back.
#[derive(Clone, Debug, Default, PartialEq, Serialize, Deserialize)]
#[serde(default)]
pub struct Source {
    /// Attributes of the `<CDXML>` root as read.
    pub root: Vec<(String, String)>,
    /// Attributes of the first `<page>` as read (without its id).
    pub page: Vec<(String, String)>,
    /// `Doc::bounds` right after reading: while the drawing still spans
    /// them, the page and the document bounding box are written as read.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub bounds: Option<[f32; 4]>,
    /// Kept attribute sets by handle (see [`intern`]).
    pub sets: BTreeMap<u64, Vec<(String, String)>>,
    /// Names of the document's label and caption fonts (the root's
    /// `LabelFont` and `CaptionFont` name entries of the font table).
    #[serde(skip_serializing_if = "Option::is_none")]
    pub label_font: Option<String>,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub caption_font: Option<String>,
    /// Chemical symbols by their centre in hundredths of a point, with
    /// their kept set: a symbol still there is written as it was.
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub symbols: Vec<(i64, i64, u64)>,
    /// The ChemDraw group each symbol was in, by the same centre: the
    /// group's kept set, 0 on the page (verify-11). A symbol follows its
    /// atom's group otherwise.
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub symbol_homes: Vec<(i64, i64, u64)>,
    /// Sequences read from ChemDraw 23's monomer form, written back as
    /// they were while unchanged (R15-2, `crate::monomer_form`).
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub monomer_forms: Vec<crate::monomer_form::Kept>,
    /// Fingerprint of the document settings as read ([`settings`]).
    #[serde(default)]
    pub settings: u64,
    /// TLC and gel plates by tag and top-left corner (hundredths of a
    /// point), with their `Z`: a plate still there keeps its place in the
    /// drawing order.
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub plates: Vec<(String, i64, i64, i64)>,
    /// ChemDraw tables, written back around their cells' objects
    /// (`crate::resave_table`).
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub tables: Vec<crate::resave_table::KeptTable>,
    /// Paper width, height and margin (points) when the document was read:
    /// once Document Setup changes them, the page is written from the new
    /// paper ([`place`]).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub paper: Option<[f32; 3]>,
    /// The document's `<scheme>` elements as ChemDraw wrote them (arrows
    /// that a legacy graphic stood for named by the arrow that supersedes
    /// it), written back with this file's ids while every object they name
    /// is still there (R10-2).
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub schemes: Vec<String>,
    /// The document's annotations were on its page (ChemDraw) rather than
    /// after it.
    #[serde(default, skip_serializing_if = "std::ops::Not::not")]
    pub page_annotations: bool,
    /// Curves that draw nothing (no points, or one anchor) as ChemDraw
    /// wrote them (`fidelity::portable`), with the kept set of the group
    /// they were in (0: the page) and their own kept set, for their `Z`
    /// (R11-4).
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub curves: Vec<(String, u64, u64)>,
}

/// Whether the document annotations are written on the page (R10-2).
pub fn annotations_on_page(d: &Doc) -> bool {
    d.source.as_ref().is_some_and(|s| s.page_annotations)
}

/// Paper width, height and margin of `d` (see `Source::paper`).
fn paper_of(d: &Doc) -> [f32; 3] {
    let p = crate::pagesize::page_size(&d.style);
    [p.x, p.y, d.style.margin]
}

/// Top-left corner of a plate element in hundredths of a point.
fn plate_corner(n: roxmltree::Node) -> Option<(i64, i64)> {
    let v: Vec<f64> = n.attribute("TopLeft")?.split_whitespace().filter_map(|x| x.parse().ok()).collect();
    (v.len() >= 2 && v[0].is_finite() && v[1].is_finite()).then(|| ((v[0] * 100.).round() as i64, (v[1] * 100.).round() as i64))
}

/// Most sets a document keeps (a guard for hand-edited `.bond` files).
const MAX_SETS: usize = 400_000;

/// Attributes that hold one object id or a list of them.
const ID_REFS: &[&str] = &[
    "BondOrdering",
    "BondCircularOrdering",
    "CrossingBonds",
    "ConnectionOrder",
    "Attachments",
    "SupersededBy",
    "ArrowSource",
    "ArrowTarget",
    "BasisObjects",
    "BracketedObjectIDs",
    "GraphicID",
    "BondID",
    "InnerAtomID",
];

/// Geometry Bondpaper always writes from its own model (and that would be
/// wrong after a move).
const GEOMETRY: &[&str] = &[
    "p",
    "xyz",
    "BoundingBox",
    "Center3D",
    "MajorAxisEnd3D",
    "MinorAxisEnd3D",
    "Head3D",
    "Tail3D",
    "CurvePoints",
    "CurvePoints3D",
    "TopLeft",
    "TopRight",
    "BottomRight",
    "BottomLeft",
    "BoundsInParent",
    "LineStarts",
];

/// Attributes Bondpaper writes from its model on element `tag`: they are
/// never kept, so the model is the only source of their value.
pub fn owned(tag: &str, name: &str) -> bool {
    if name.starts_with("Bondpaper") || matches!(name, "id" | "color" | "bgcolor" | "highlightColor" | "LabelFont" | "CaptionFont" | "font") {
        return true;
    }
    let list: &[&str] = match tag {
        "n" => OWNED_N,
        "b" => OWNED_B,
        "t" => OWNED_T,
        "graphic" | "curve" => OWNED_GRAPHIC,
        "arrow" => OWNED_ARROW,
        "fragment" => &["Z"],
        "group" => &["Integral", "Z"],
        // Bondpaper writes a bioshape's fill; `ArrowheadType` on one is the
        // fill as Bondpaper's CDX reader names it.
        "bioshape" => &["FillType", "ArrowheadType"],
        _ => &[],
    };
    list.contains(&name)
}
const OWNED_N: &[&str] = &[
    "NodeType",
    "Element",
    "ElementList",
    "GenericNickname",
    "AtomNumber",
    "ShowAtomNumber",
    "NumHydrogens",
    "Radical",
    "Isotope",
    "Charge",
    "IgnoreWarnings",
    "ShowAtomStereo",
    "AttachmentPointArray",
    "EnhancedStereoType",
    "EnhancedStereoGroupNum",
    "FreeSites",
    "RingBondCount",
    "SubstituentsExactly",
    "SubstituentsUpTo",
    "UnsaturatedBonds",
    "AbnormalValence",
    "IsotopicAbundance",
    "LinkCountHigh",
    "LinkCountLow",
    "ShowAtomQuery",
    "Translation",
    "RxnChange",
    "RxnStereo",
    "MarginWidth",
    "LabelDisplay",
    "ShowPerspective",
    "Z",
];
const OWNED_B: &[&str] = &[
    "Order",
    "Display",
    "Display2",
    "DoublePosition",
    "BeginAttach",
    "EndAttach",
    "ShowBondStereo",
    "ShowBondQuery",
    "ShowBondRxn",
    "Topology",
    "RxnParticipation",
    "RxnChange",
    "Connectivity",
    "LineWidth",
    "BoldWidth",
    "BondLength",
    "BondSpacing",
    "HashSpacing",
    "MarginWidth",
    "ShowPerspective",
    "Z",
];
const OWNED_T: &[&str] = &[
    "Justification",
    "CaptionJustification",
    "LabelJustification",
    "LabelAlignment",
    "LineHeight",
    "WordWrapWidth",
    "RotationAngle",
    "InterpretChemically",
    "Z",
];
const OWNED_GRAPHIC: &[&str] = &[
    "GraphicType",
    "LineType",
    "LineWidth",
    "RectangleType",
    "OvalType",
    "OrbitalType",
    "BracketType",
    "SymbolType",
    "ArrowType",
    "HeadSize",
    "AngularSize",
    "Closed",
    "FillType",
    "FadePercent",
    "ShadowSize",
    "CornerRadius",
    "ArrowheadType",
    "ArrowheadHead",
    "ArrowheadTail",
    "ArrowheadCenterSize",
    "ArrowheadWidth",
    "ArrowShaftSpacing",
    "LipSize",
    "Z",
];
const OWNED_ARROW: &[&str] = &[
    "ArrowheadType",
    "ArrowheadHead",
    "ArrowheadTail",
    "ArrowheadCenterSize",
    "ArrowheadWidth",
    "ArrowShaftSpacing",
    "HeadSize",
    "AngularSize",
    "ArrowType",
    "LineType",
    "LineWidth",
    "FillType",
    "FadePercent",
    "NoGo",
    "Dipole",
    "EquilibriumRatio",
    "Z",
];

fn hash(set: &[(String, String)]) -> u64 {
    // FNV-1a over names and values; 0 means "no set".
    let mut h: u64 = 0xcbf2_9ce4_8422_2325;
    for (k, v) in set {
        for b in k.bytes().chain([0]).chain(v.bytes()).chain([1]) {
            h ^= u64::from(b);
            h = h.wrapping_mul(0x0100_0000_01b3)
        }
    }
    h.max(1)
}

/// Stores `set` and returns its handle (0 for an empty set).
pub fn intern(src: &mut Source, set: Vec<(String, String)>) -> u64 {
    if set.is_empty() || src.sets.len() >= MAX_SETS {
        return 0;
    }
    let h = hash(&set);
    src.sets.entry(h).or_insert(set);
    h
}

/// The kept part of element `n`'s attributes: its own id (as `@id`, for
/// renumbering references), its `Z`, and everything Bondpaper does not write
/// itself.
fn kept(n: roxmltree::Node) -> Vec<(String, String)> {
    let tag = n.tag_name().name();
    let mut set = vec![("@tag".to_string(), tag.to_string())];
    // Shapes, arrows and captions also keep their geometry as written,
    // used while the object is unchanged ([`seal`]).
    // Shapes keep every attribute but their id, Z and colours (which
    // index the colour table of the file they are in).
    // (Not when a number in it is out of range, beyond 16 bits for a
    // size or angle, or below ChemDraw's two decimals: Bondpaper read a
    // repaired object, and writes that.)
    // Ids and Z are any size; coordinates stay within ±1e6.
    let sane = n.attributes().filter(|a| !matches!(a.name(), "id" | "Z") && !ID_REFS.contains(&a.name())).all(|a| {
        let limit = if GEOMETRY.contains(&a.name()) { 1e6 } else { 32767. };
        a.value().split_whitespace().all(|x| x.parse::<f64>().map_or(true, |v| v.is_finite() && v.abs() <= limit && (v == 0. || v.abs() >= 0.01)))
    });
    if SHAPES.contains(&tag) && sane {
        // A bioshape's `ArrowheadType` is the fill under its CDX number;
        // Bondpaper writes the fill itself.
        let fill = |k: &str| tag == "bioshape" && k == "ArrowheadType";
        for a in n.attributes().filter(|a| !matches!(a.name(), "id" | "Z") && !is_colour(a.name()) && !fill(a.name()) && xml_name(a.name())) {
            set.push((format!("@geo:{}", a.name()), a.value().to_string()))
        }
    } else if tag == "t" {
        // (With the text settings Bondpaper writes from its own model:
        // an unchanged caption keeps ChemDraw's, e.g. Interpret Chemically
        // off and a label justification, R11-4.)
        for a in n.attributes().filter(|a| GEOMETRY.contains(&a.name()) || a.name() != "Z" && OWNED_T.contains(&a.name())) {
            set.push((format!("@geo:{}", a.name()), a.value().to_string()))
        }
        // The caption's own colour (its runs carry theirs), R11-4.
        if let Some(c) = n.attribute("color").filter(|c| c.trim() != "0") {
            let palette = crate::captions::palette(n.document().root_element());
            set.push(("@geo:color".into(), crate::fidelity::portable_colour(c, &palette)))
        }
        // Its own caption and label fonts, by name (R11-0).
        if n.has_attribute("CaptionFont") || n.has_attribute("LabelFont") {
            let fonts = crate::kept_fonts::table(n.document());
            for k in ["CaptionFont", "LabelFont"] {
                if let Some(v) = n.attribute(k).and_then(|id| crate::kept_fonts::portable_id(id, &fonts)) {
                    set.push((format!("@geo:{k}"), v))
                }
            }
        }
    }
    if let Some(id) = n.attribute("id") {
        set.push(("@id".to_string(), id.to_string()))
    }
    if let Some(z) = n.attribute("Z") {
        set.push(("Z".to_string(), z.to_string()))
    }
    // A chemical symbol's `<represent>` links as ChemDraw wrote them
    // (`attribute=object` …, empty for none): a lone pair names its atom, a
    // free charge names nothing, and some name a caption.
    if tag == "graphic" && n.attribute("GraphicType") == Some("Symbol") {
        let reps: Vec<String> = n
            .children()
            .filter(|c| c.has_tag_name("represent"))
            .filter_map(|r| {
                let (a, o) = (r.attribute("attribute")?, r.attribute("object")?);
                (xml_name(a) && o.parse::<u64>().is_ok()).then(|| format!("{a}={o}"))
            })
            .collect();
        set.push(("@rep".to_string(), reps.join(" ")))
    }
    for a in n.attributes() {
        let k = a.name();
        if k == "Z" || owned(tag, k) || GEOMETRY.contains(&k) || !xml_name(k) {
            continue;
        }
        set.push((k.to_string(), a.value().to_string()))
    }
    set
}

/// Chemistry attributes of nodes and bonds written as the original had
/// them while the atom or bond is unchanged ([`chem_sig`]).
const OVERRIDE_N: &[&str] = &[
    "NodeType",
    "Element",
    "ElementList",
    "GenericNickname",
    "GenericList",
    "NumHydrogens",
    "Charge",
    "Radical",
    "Isotope",
    "AtomNumber",
    "ShowAtomNumber",
    "ShowAtomStereo",
    "AttachmentPointArray",
    "MarginWidth",
];
const OVERRIDE_B: &[&str] = &[
    "Order",
    "Display",
    "Display2",
    "DoublePosition",
    "BeginAttach",
    "EndAttach",
    "Connectivity",
    "ShowBondStereo",
    "LineWidth",
    "BoldWidth",
    "BondSpacing",
    "HashSpacing",
    "MarginWidth",
    "BondLength",
];

/// `@o:NAME` entries: the original values of the `names` element `n` has,
/// and `@ovr` naming the element's override list.
fn originals(n: roxmltree::Node, names: &[&str]) -> Vec<(String, String)> {
    let mut v: Vec<(String, String)> = names.iter().filter_map(|k| Some((format!("@o:{k}"), n.attribute(*k)?.to_string()))).collect();
    v.push(("@ovr".into(), String::new()));
    v
}

/// What an atom's chemistry attributes depend on: element or label,
/// charge, isotope, hydrogens, radical, number, query, shown stereo and
/// bond count.
pub fn atom_sig(d: &Doc, i: usize) -> u64 {
    let a = &d.atoms[i];
    let degree = d.bonds.iter().filter(|b| b.0 == i || b.1 == i).count();
    geo_hash(&(&a.e, a.q, a.isotope, a.fixed_h, a.radical, &a.number, &a.query, a.stereo_shown, degree, &a.obj_style))
}
/// What a bond's attributes depend on: its kind, display data and the
/// elements at its ends.
pub fn bond_sig(d: &Doc, i: usize) -> u64 {
    let crate::model::Bond(a, b, k) = d.bonds[i];
    let mut m = d.meta(i);
    m.keep = 0;
    geo_hash(&(k, m, &d.atoms[a].e, &d.atoms[b].e))
}
/// What a bond's own attributes depend on: its kind and display data. A
/// bond whose end atom was relabelled keeps its original order, display
/// and widths while this is unchanged (R10-5).
pub fn bond_own_sig(d: &Doc, i: usize) -> u64 {
    let crate::model::Bond(_, _, k) = d.bonds[i];
    let mut m = d.meta(i);
    m.keep = 0;
    geo_hash(&(k, m))
}

/// Centre of a `BoundingBox` in hundredths of a point.
fn box_centre(b: &str) -> Option<(i64, i64)> {
    let v: Vec<f64> = b.split_whitespace().filter_map(|x| x.parse().ok()).collect();
    (v.len() == 4).then(|| (((v[0] + v[2]) * 50.).round() as i64, ((v[1] + v[3]) * 50.).round() as i64))
}

/// Where Bondpaper places an original symbol (`symbol_ink::position`, in
/// hundredths of a point): the box's first point, or for a lone pair the
/// middle of its two dots. The writer puts each symbol's (degenerate) box
/// there, so `finish` finds the original by that box's centre.
fn symbol_point(g: roxmltree::Node) -> Option<(i64, i64)> {
    let b = g.attribute("BoundingBox").unwrap_or("");
    if g.attribute("SymbolType") == Some("LonePair") {
        return box_centre(b);
    }
    let v: Vec<f64> = b.split_whitespace().filter_map(|x| x.parse().ok()).collect();
    (v.len() == 4).then(|| ((v[0] * 100.).round() as i64, (v[1] * 100.).round() as i64))
}

/// Where a symbol written at `x`, `y` (points of the written file) goes
/// when ChemDraw had it in another group than its atom's: `Some(None)` on
/// the page, `Some(Some(g))` in group `g`; `None` to follow the atom.
pub fn symbol_home(d: &Doc, x: f32, y: f32, atom_group: Option<usize>) -> Option<Option<usize>> {
    let src = d.source.as_ref()?;
    let (x, y) = ((x * 100.).round() as i64, (y * 100.).round() as i64);
    let &(_, _, h) = src.symbol_homes.iter().find(|e| (e.0 - x).abs() <= 1 && (e.1 - y).abs() <= 1)?;
    let home = if h == 0 {
        // (Only while the atom is still in a group read from ChemDraw.)
        atom_group.filter(|&g| d.groups[g].keep != 0)?;
        None
    } else {
        Some(d.groups.iter().position(|g| g.keep == h)?)
    };
    (home != atom_group).then_some(home)
}

/// Shapes written back whole while unchanged.
const SHAPES: &[&str] = &["graphic", "curve", "arrow", "bioshape"];

/// Whether an attribute holds a colour-table index.
fn is_colour(name: &str) -> bool {
    name.contains("olor")
}

fn xml_name(s: &str) -> bool {
    let mut c = s.chars();
    c.next().is_some_and(|f| f.is_ascii_alphabetic() || f == '_') && c.all(|x| x.is_ascii_alphanumeric() || matches!(x, '_' | '-' | '.'))
}

/// Records what the document read from `root` keeps (after
/// `cdxml_doc::finish`): page and root attributes, and the kept attribute
/// sets of nodes, bonds (`bonds[i]` is the element of `d.bonds[i]`),
/// fragments, captions, arrows and shapes (`objects`). Files Bondpaper wrote
/// from its own drawings keep nothing.
pub fn read(
    root: roxmltree::Node,
    d: &mut Doc,
    map: &HashMap<&str, usize>,
    objects: &[(roxmltree::NodeId, crate::groups::Kind, usize)],
    bonds: &[(roxmltree::NodeId, bool)],
    scale: f32,
    original: &str,
) {
    if root.attribute("BondpaperRxnAutonumberStyle").is_some() && root.attribute("BondpaperSource").is_none() {
        // Display Warnings off is Bondpaper's own setting too (R12-W: it
        // was lost on reading Bondpaper's own files).
        for n in root.descendants().filter(|n| n.has_tag_name("n") && n.attribute("IgnoreWarnings") == Some("yes")) {
            if let Some(a) = n.attribute("id").and_then(|id| map.get(id)).and_then(|&i| d.atoms.get_mut(i)) {
                a.warn_off = true
            }
        }
        return;
    }
    let mut src = Source {
        root: root
            .attributes()
            .filter(|a| !a.name().starts_with("Bondpaper") && xml_name(a.name()))
            .map(|a| (a.name().to_string(), a.value().to_string()))
            .collect(),
        ..Default::default()
    };
    let fonts = crate::fonts::read_table(root.document());
    let font = |k: &str| root.attribute(k).and_then(|id| fonts.get(id)).filter(|f| !f.is_empty() && f.len() < 64 && !f.chars().any(char::is_control)).cloned();
    src.label_font = font("LabelFont");
    src.caption_font = font("CaptionFont");
    if let Some(page) = root.children().find(|n| n.has_tag_name("page")) {
        src.page = page
            .attributes()
            .filter(|a| a.name() != "id" && !a.name().starts_with("Bondpaper") && xml_name(a.name()))
            .map(|a| (a.name().to_string(), a.value().to_string()))
            .collect();
    }
    let doc = root.document();
    for p in root.descendants().filter(|n| n.has_tag_name("tlcplate") || n.has_tag_name("gepplate")) {
        if let (Some((x, y)), Some(z)) = (plate_corner(p), p.attribute("Z").and_then(|z| z.trim().parse::<i64>().ok())) {
            src.plates.push((p.tag_name().name().to_string(), x, y, z))
        }
    }
    for g in root.descendants().filter(|n| n.has_tag_name("graphic") && n.attribute("GraphicType") == Some("Symbol")) {
        if let Some(c) = symbol_point(g) {
            let h = intern(&mut src, kept(g));
            src.symbols.push((c.0, c.1, h))
        }
    }
    // Fragments on the page or in groups: their set is named by each atom.
    let mut frag_of: HashMap<roxmltree::NodeId, u64> = HashMap::new();
    for f in root.descendants().filter(|n| n.has_tag_name("fragment")) {
        if !f.parent_element().is_some_and(|p| p.has_tag_name("page") || p.has_tag_name("group")) {
            continue;
        }
        let h = intern(&mut src, kept(f));
        for n in f.children().filter(|n| n.has_tag_name("n")) {
            frag_of.insert(n.id(), h);
        }
    }
    for n in root.descendants().filter(|n| n.has_tag_name("n")) {
        let Some(&i) = n.attribute("id").and_then(|id| map.get(id)) else { continue };
        let Some(p) = n.attribute("p").and_then(point) else { continue };
        let Some(a) = d.atoms.get(i) else { continue };
        // Expanded groups name the atom beside their port by their own id.
        if a.keep != 0 || (a.p - p * scale).length() > 1e-3 * scale.max(1.) {
            continue;
        }
        let mut set = kept(n);
        set.extend(originals(n, OVERRIDE_N));
        // The expanded structure of a contracted label, for writing it back
        // while the label is unchanged.
        // (Every fragment: an alternative group has one per alternative.)
        // (Only a sound one: ids unique, every bond between two nodes of
        // its fragment, every point two numbers; review.)
        let frags: Vec<roxmltree::Node> = n.children().filter(|c| c.has_tag_name("fragment")).collect();
        let inner: String = if frags.iter().all(|f| sound_inner(*f)) && unique_ids(&frags) { frags.iter().map(|f| &doc.input_text()[f.range()]).collect() } else { String::new() };
        // Object tags (shown stereo, residue ids …) as ChemDraw wrote them.
        let tags = children_text(n, &["objecttag"]);
        // (The structure with its colours, R11-4.)
        let palette = crate::captions::palette(doc.root_element());
        // (And its fonts by name, R11-0.)
        let fonts = crate::kept_fonts::table(doc);
        let inner = crate::kept_fonts::portable_text(&crate::fidelity::portable_text(&inner, &palette), &fonts);
        if !inner.is_empty() {
            set.push(("@inner".into(), inner));
            // The label's own text (a terminus "H" over a hydrogen atom
            // that Bondpaper reads in its place), for when the writer has
            // none for it.
            if let Some(t) = n.children().find(|c| c.has_tag_name("t")) {
                set.push(("@label".into(), crate::kept_fonts::portable_text(&crate::fidelity::portable_text(&doc.input_text()[t.range()], &palette), &fonts)));
            }
        }
        if !tags.is_empty() {
            set.push(("@tags".into(), tags));
        }
        // (And where a stereocentre's neighbours were: ChemDraw's
        // descriptor holds while they are still there, review.)
        if set.iter().any(|a| a.0 == "@inner" || a.0 == "@tags") || n.attribute("AS").is_some() {
            // Where the label was: the expanded structure moves with it.
            set.push(("@at".into(), n.attribute("p").unwrap_or("").to_string()));
            set.push(("@near".into(), near_text(n, p, &|id| id.to_string())))
        }
        if let Some(&h) = frag_of.get(&n.id()) {
            set.push(("@frag".into(), h.to_string()))
        }
        // How many bonds the atom had: its geometry and bond ordering hold
        // while it has as many (R10-5).
        set.push(("@deg".into(), degree_of(n).to_string()));
        let warn_off = n.attribute("IgnoreWarnings") == Some("yes");
        let h = intern(&mut src, set);
        let a = &mut d.atoms[i];
        a.keep = h;
        if warn_off {
            a.warn_off = true
        }
    }
    for (i, &(node, reverse)) in bonds.iter().enumerate() {
        let Some(n) = doc.get_node(node) else { continue };
        if i < d.bonds.len() {
            let mut set = kept(n);
            set.extend(originals(n, OVERRIDE_B));
            // Object tags (the shown E/Z indicator), with where the bond's
            // ends were.
            let tags = children_text(n, &["objecttag"]);
            if !tags.is_empty() {
                let end = |k: &str| n.attribute(k).and_then(|id| n.parent()?.children().find(|c| c.has_tag_name("n") && c.attribute("id") == Some(id))).and_then(|c| c.attribute("p"));
                if let (Some(b), Some(e)) = (end("B"), end("E")) {
                    set.push(("@tags".into(), tags));
                    set.push(("@ends".into(), format!("{b} {e}")));
                }
            }
            // Where the bond's ends and their neighbours were: ChemDraw's
            // E/Z descriptor and indicator hold while they are still there
            // (review).
            if n.attribute("BS").is_some() || set.iter().any(|a| a.0 == "@tags") {
                if let Some(env) = env_text(n, &|id| id.to_string()) {
                    set.push(("@env".into(), env))
                }
            }
            if reverse {
                set.push(("@rev".into(), "1".into()))
            }
            let h = intern(&mut src, set);
            d.meta_mut(i).keep = h
        }
    }
    use crate::groups::Kind;
    // Shapes as the file had them, before Bondpaper's reader normalized
    // them (`cdxml_compat::normalize`), by id.
    let opts = roxmltree::ParsingOptions { allow_dtd: true, nodes_limit: 4_000_000 };
    let first = (original != doc.input_text()).then(|| roxmltree::Document::parse_with_options(original, opts).ok()).flatten();
    if let Some(f) = &first {
        src.tables = crate::resave_table::read(f);
    }
    let by_id: HashMap<&str, roxmltree::Node> = first
        .as_ref()
        .map(|f| {
            f.descendants()
                .filter(|n| SHAPES.contains(&n.tag_name().name()))
                // A shape in a table cell is in cell coordinates there;
                // the page has it where the reader placed it.
                .filter(|n| !n.ancestors().any(|a| a.has_tag_name("table")))
                .filter_map(|n| Some((n.attribute("id")?, n)))
                .collect()
        })
        .unwrap_or_default();
    for &(node, kind, i) in objects {
        let Some(n) = doc.get_node(node) else { continue };
        let mut set = kept(n);
        // Object tags (Annotate's Name, Description …).
        let tags = children_text(n, &["objecttag"]);
        if !tags.is_empty() {
            set.push(("@tags".into(), tags));
        }
        let original = n.attribute("id").and_then(|id| by_id.get(id)).filter(|o| o.tag_name().name() == n.tag_name().name());
        if let Some(o) = original {
            set.retain(|a| !a.0.starts_with("@geo:") && a.0 != "@tag");
            set.extend(kept(*o).into_iter().filter(|a| a.0.starts_with("@geo:") || a.0 == "@tag"));
        }
        // A shape ChemDraw keeps in a fragment of its own (no atoms; a
        // reaction step may name that fragment): written in it again.
        if let Some(f) = original.copied().unwrap_or(n).parent_element().filter(|f| {
            f.has_tag_name("fragment") && !f.children().any(|c| c.has_tag_name("n")) && f.parent_element().is_some_and(|p| p.has_tag_name("page") || p.has_tag_name("group"))
        }) {
            let w = intern(&mut src, kept(f));
            if w != 0 {
                set.push(("@wrap".into(), w.to_string()))
            }
        }
        // The curves inside a bioshape, as ChemDraw wrote them (R11-4).
        let shape = original.copied().unwrap_or(n);
        if shape.has_tag_name("bioshape") {
            let palette = crate::captions::palette(shape.document().root_element());
            let kids: String = shape.children().filter(|c| c.has_tag_name("curve")).map(|c| crate::fidelity::portable(c, &palette)).collect();
            if !kids.is_empty() {
                set.push(("@kids".into(), kids))
            }
        }
        let h = intern(&mut src, set);
        match kind {
            Kind::Note => {
                if let Some(c) = d.notes.get_mut(i) {
                    c.2.keep = h
                }
            }
            Kind::Arrow => {
                if let Some(a) = d.arrows.get_mut(i) {
                    a.5.keep = h
                }
            }
            Kind::Figure => {
                if let Some(f) = d.figures.get_mut(i) {
                    f.look.keep = h
                }
            }
            Kind::Atom => {}
        }
    }
    // Groups (`d.groups` is in document order): their attributes,
    // annotations and object tags.
    for (i, g) in root.descendants().filter(|n| n.has_tag_name("group")).enumerate() {
        if i >= d.groups.len() {
            break;
        }
        let mut set = kept(g);
        let children = children_text(g, &["objecttag", "annotation"]);
        if !children.is_empty() {
            set.push(("@children".into(), children));
        }
        d.groups[i].keep = intern(&mut src, set);
    }
    // The group each symbol is in (its innermost; 0: the page).
    let group_list: Vec<roxmltree::NodeId> = root.descendants().filter(|n| n.has_tag_name("group")).map(|n| n.id()).collect();
    for g in root.descendants().filter(|n| n.has_tag_name("graphic") && n.attribute("GraphicType") == Some("Symbol")) {
        let Some(c) = symbol_point(g) else { continue };
        let home = match g.ancestors().skip(1).find(|a| a.has_tag_name("group") || a.has_tag_name("page")) {
            Some(a) if a.has_tag_name("group") => match group_list.iter().position(|&x| x == a.id()).and_then(|i| d.groups.get(i)) {
                Some(grp) if grp.keep != 0 => grp.keep,
                _ => continue,
            },
            Some(a) if a.parent_element() == Some(root) => 0,
            _ => continue,
        };
        src.symbol_homes.push((c.0, c.1, home))
    }
    // Curves that draw nothing, on the page or in a group (R11-4).
    let read_objects: std::collections::HashSet<roxmltree::NodeId> = objects.iter().map(|o| o.0).collect();
    let group_nodes: Vec<roxmltree::NodeId> = root.descendants().filter(|n| n.has_tag_name("group")).map(|n| n.id()).collect();
    let palette = crate::captions::palette(root);
    for c in root.descendants().filter(|n| crate::fidelity::degenerate_curve(*n) && !read_objects.contains(&n.id())) {
        let Some(mut parent) = c.parent_element() else { continue };
        // (One in a fragment goes beside it, as Bondpaper writes shapes.)
        if parent.has_tag_name("fragment") {
            match parent.parent_element() {
                Some(p) => parent = p,
                None => continue,
            }
        }
        let group = if parent.has_tag_name("group") {
            match group_nodes.iter().position(|&g| g == parent.id()).and_then(|i| d.groups.get(i)) {
                Some(g) => g.keep,
                None => continue,
            }
        } else if parent.has_tag_name("page") && parent.parent_element() == Some(root) {
            0
        } else {
            continue;
        };
        let h = intern(&mut src, kept(c));
        src.curves.push((crate::fidelity::portable(c, &palette), group, h));
    }
    src.schemes = kept_schemes(root, first.as_ref().map(|f| f.root_element()));
    // (As the file has it: the reader may move a table cell's contents to
    // the page.)
    let as_read = first.as_ref().map_or(root, |f| f.root_element());
    src.page_annotations = as_read.children().find(|n| n.has_tag_name("page")).is_some_and(|p| p.children().any(|c| c.has_tag_name("annotation")));
    d.source = Some(Box::new(src));
}

/// Whether ChemDraw's expanded structure `f` can be written back as it
/// is: each bond names two nodes of its own fragment, and each point is two
/// finite numbers (nested fragments too).
fn sound_inner(f: roxmltree::Node) -> bool {
    let nodes: std::collections::HashSet<&str> = f.children().filter(|c| c.has_tag_name("n")).filter_map(|c| c.attribute("id")).collect();
    let bonds_ok = f.children().filter(|c| c.has_tag_name("b")).all(|b| {
        let (x, y) = (b.attribute("B"), b.attribute("E"));
        x.is_some_and(|x| nodes.contains(x)) && y.is_some_and(|y| nodes.contains(y))
    });
    let points_ok = f.descendants().filter_map(|e| e.attribute("p")).all(|p| {
        let v: Vec<f64> = p.split_whitespace().filter_map(|x| x.parse::<f64>().ok()).filter(|x| x.is_finite()).collect();
        v.len() == 2 && p.split_whitespace().count() == 2
    });
    bonds_ok && points_ok && f.children().filter(|c| c.has_tag_name("n")).flat_map(|n| n.children().filter(|c| c.has_tag_name("fragment"))).all(sound_inner)
}

/// No id twice in the elements under `roots` (0, the CDX reader's id of
/// an object without one, aside).
fn unique_ids(roots: &[roxmltree::Node]) -> bool {
    let mut seen = std::collections::HashSet::new();
    roots.iter().flat_map(|r| r.descendants()).filter_map(|e| e.attribute("id")).filter(|id| *id != "0").all(|id| seen.insert(id))
}

/// The raw text of `n`'s child elements named in `tags`.
fn children_text(n: roxmltree::Node, tags: &[&str]) -> String {
    let text = n.document().input_text();
    let kept: String = n.children().filter(|c| c.is_element() && tags.contains(&c.tag_name().name())).map(|c| &text[c.range()]).collect();
    // (With their colours, R11-4, and fonts by name, R11-0.)
    let kept = if kept.contains("olor=") { crate::fidelity::portable_text(&kept, &crate::captions::palette(n.document().root_element())) } else { kept };
    if kept.contains("Font=\"") || kept.contains(" font=\"") {
        crate::kept_fonts::portable_text(&kept, &crate::kept_fonts::table(n.document()))
    } else {
        kept
    }
}

/// The `<scheme>` elements of the document as text, each step's arrows
/// named by the arrow that supersedes a legacy graphic (ChemDraw draws, and
/// Bondpaper keeps, that arrow).
fn kept_schemes(root: roxmltree::Node, first: Option<roxmltree::Node>) -> Vec<String> {
    let mut sup: HashMap<&str, &str> = HashMap::new();
    for r in [Some(root), first].into_iter().flatten() {
        for g in r.descendants() {
            if let (Some(id), Some(by)) = (g.attribute("id"), g.attribute("SupersededBy")) {
                sup.entry(id).or_insert(by);
            }
        }
    }
    let mut out = vec![];
    for s in root.descendants().filter(|n| n.has_tag_name("scheme")) {
        let mut text = String::from("<scheme>");
        for st in s.children().filter(|c| c.has_tag_name("step")) {
            text += "<step";
            for a in st.attributes().filter(|a| a.name() != "id" && xml_name(a.name())) {
                let v = if a.name() == "ReactionStepArrows" {
                    a.value().split_whitespace().map(|x| *sup.get(x).unwrap_or(&x)).collect::<Vec<_>>().join(" ")
                } else {
                    a.value().to_string()
                };
                text += &format!(r#" {}="{}""#, a.name(), escape(&v))
            }
            text += "/>"
        }
        text += "</scheme>";
        out.push(text)
    }
    out
}

/// Called once a ChemDraw document is completely read: remembers the
/// drawing's extent, so that an unchanged drawing keeps its page.
pub fn seal(d: &mut Doc) {
    let (lo, hi) = d.bounds();
    // With the source in place, as the writer will see it (root attributes
    // that depend on it, R13-4).
    let fingerprint = settings(d);
    let Some(mut s) = d.source.take() else { return };
    s.bounds = (lo.x.is_finite() && hi.x.is_finite()).then_some([lo.x, lo.y, hi.x, hi.y]);
    s.settings = fingerprint;
    s.paper = Some(paper_of(d));
    // The state each shape, arrow and caption was read in. An original
    // object Bondpaper split into several is not written back whole.
    let mut uses: HashMap<u64, usize> = HashMap::new();
    for h in d.figures.iter().map(|f| f.look.keep).chain(d.arrows.iter().map(|a| a.5.keep)).chain(d.notes.iter().map(|c| c.2.keep)) {
        *uses.entry(h).or_default() += 1
    }
    // (With the drawing order it was read in: an object moved or restyled
    // later keeps its `Z` while that is unchanged, R10-5.)
    let mut stamp = |h: u64, g: u64, z: Option<i64>| {
        if uses.get(&h).copied().unwrap_or(0) > 1 {
            return;
        }
        if let Some(set) = s.sets.get_mut(&h) {
            if set.iter().any(|a| a.0.starts_with("@geo:")) {
                set.retain(|a| a.0 != "@geo" && a.0 != "@stack");
                set.push(("@geo".into(), g.to_string()));
                set.push(("@stack".into(), stack_value(z)))
            }
        }
    };
    for f in &d.figures {
        stamp(f.look.keep, geo_hash(f), f.look.z)
    }
    for a in &d.arrows {
        stamp(a.5.keep, geo_hash(a), a.5.z)
    }
    for c in &d.notes {
        stamp(c.2.keep, geo_hash(c), None)
    }
    // The state each atom and bond was read in.
    let mut sign = |h: u64, g: u64| {
        if let Some(set) = s.sets.get_mut(&h) {
            if set.iter().any(|a| a.0 == "@ovr") {
                set.retain(|a| a.0 != "@sig");
                set.push(("@sig".into(), g.to_string()))
            }
        }
    };
    for i in 0..d.atoms.len() {
        sign(d.atoms[i].keep, atom_sig(d, i))
    }
    for i in 0..d.bonds.len() {
        sign(d.meta(i).keep, bond_sig(d, i))
    }
    // A bond's own state, without its ends' labels (R10-5).
    for i in 0..d.bonds.len() {
        if let Some(set) = s.sets.get_mut(&d.meta(i).keep).filter(|set| set.iter().any(|a| a.0 == "@ovr")) {
            set.retain(|a| a.0 != "@own");
            set.push(("@own".into(), bond_own_sig(d, i).to_string()))
        }
    }
    d.source = Some(s);
}

/// The `@stack` value of a drawing order.
fn stack_value(z: Option<i64>) -> String {
    z.map_or_else(|| "-".to_string(), |z| z.to_string())
}

/// Fingerprint of the document settings Bondpaper writes on the root.
fn settings(d: &Doc) -> u64 {
    geo_hash(&crate::cdxml_attrs::root_attrs(d))
}

/// Root attributes Bondpaper writes as fixed values; a ChemDraw document
/// keeps its own.
const FIXED_ROOT: &[&str] = &["ShowAtomStereo", "ShowBondStereo", "LabelFace"];

/// Root attributes of the original written back: the fixed ones, and all
/// document settings while they are unchanged.
fn root_edit(xml: &str, root: roxmltree::Node, d: &Doc, edits: &mut Vec<(usize, usize, String)>) {
    let Some(src) = &d.source else { return };
    let unchanged = src.settings != 0 && src.settings == settings(d);
    let ours = crate::cdxml_attrs::root_attrs(d);
    let mut attrs: Vec<(String, String)> = root.attributes().map(|a| (a.name().to_string(), a.value().to_string())).collect();
    let mut changed = false;
    for a in attrs.iter_mut() {
        let settable = FIXED_ROOT.contains(&a.0.as_str()) || (unchanged && ours.contains(&format!(" {}=\"", a.0)) && !a.0.starts_with("Bondpaper"));
        if !settable {
            continue;
        }
        if let Some(v) = attr(&src.root, &a.0) {
            if v != a.1 {
                a.1 = v.to_string();
                changed = true
            }
        }
    }
    // Reaction numbering a ChemDraw file left to ChemDraw's defaults
    // (Roman, "(#)") is not set to Bondpaper's (Arabic, "#") while the
    // settings are unchanged (R11-4).
    if unchanged && !src.root.is_empty() {
        let before = attrs.len();
        attrs.retain(|a| !(a.0.starts_with("RxnAutonumber") && attr(&src.root, &a.0).is_none()));
        changed |= attrs.len() != before
    }
    // R12-4: no Bondpaper markers on a ChemDraw document that reads back
    // the same without them.
    if crate::clean_attrs::drop_root_markers(d, &attrs) {
        attrs.retain(|a| !crate::clean_attrs::ROOT_MARKERS.contains(&a.0.as_str()));
        changed = true
    }
    if changed {
        let start = root.range().start;
        let (gt, _) = tag_end(xml, root);
        let mut text = format!("<{}", root.tag_name().name());
        for (k, v) in &attrs {
            text += &format!(r#" {k}="{}""#, escape(v))
        }
        edits.push((start, gt + 1, text + ">"))
    }
}

/// Fingerprint of an object's whole state.
pub fn geo_hash<T: Serialize>(x: &T) -> u64 {
    let text = serde_json::to_string(x).unwrap_or_default();
    let mut h: u64 = 0xcbf2_9ce4_8422_2325;
    for b in text.bytes() {
        h ^= u64::from(b);
        h = h.wrapping_mul(0x0100_0000_01b3)
    }
    h
}

/// Keep marker of a shape, arrow or caption: with its current fingerprint
/// when its geometry was kept, so an unchanged object is written with the
/// original coordinates.
pub fn object_marker<T: Serialize>(d: &Doc, h: u64, x: &T) -> String {
    let m = keep_marker(d, h);
    if m.is_empty() {
        return m;
    }
    let kept_geo = d.source.as_ref().and_then(|s| s.sets.get(&h)).is_some_and(|set| set.iter().any(|a| a.0 == "@geo"));
    if kept_geo {
        m + &format!(r#" BondpaperGeo="{}""#, geo_hash(x))
    } else {
        m
    }
}

/// [`object_marker`] of a shape or arrow with its drawing order `z`: moved
/// or restyled, it keeps its original `Z` while `z` is the one it was read
/// with (not brought to front, sent to back or pasted) (R10-5).
pub fn stacked_marker<T: Serialize>(d: &Doc, h: u64, x: &T, z: Option<i64>) -> String {
    let m = object_marker(d, h, x);
    if m.contains(" BondpaperGeo=") {
        m + &format!(r#" BondpaperStack="{}""#, stack_value(z))
    } else {
        m
    }
}

/// The kept set `h` of a caption brought to front or sent to back: the
/// same attributes, but marked as moved in the drawing order, so that
/// [`finish`] places it by Bondpaper's order instead of its original `Z`
/// (captions have no drawing order of their own to change).
pub fn restacked(d: &mut Doc, h: u64) -> u64 {
    let Some(src) = d.source.as_mut() else { return h };
    let Some(mut set) = src.sets.get(&h).cloned() else { return h };
    if attr(&set, "Z").is_none() || attr(&set, "@geo").is_none() {
        return h;
    }
    set.retain(|a| a.0 != "@geo");
    set.push(("@geo".into(), "restacked".into()));
    match intern(src, set) {
        0 => h,
        n => n,
    }
}

/// Drops kept data a hand-edited `.bond` file could carry that would make
/// the written XML invalid, and caps its size.
pub fn sanitize(d: &mut Doc) {
    let Some(s) = d.source.as_mut() else { return };
    let ok = |v: &(String, String)| (xml_name(&v.0) || v.0.starts_with('@')) && v.0.len() < 64 && v.1.len() < 1 << 20;
    s.root.retain(|v| xml_name(&v.0) && ok(v));
    s.page.retain(|v| xml_name(&v.0) && ok(v));
    while s.sets.len() > MAX_SETS {
        s.sets.pop_last();
    }
    for set in s.sets.values_mut() {
        set.retain(ok)
    }
    // Kept reaction schemes (R10-2): at most as many as a document holds.
    s.schemes.retain(|x| x.len() < 1 << 20);
    s.schemes.truncate(4096);
    if s.bounds.is_some_and(|b| b.iter().any(|v| !v.is_finite())) {
        s.bounds = None
    }
}

fn point(s: &str) -> Option<V> {
    let v: Vec<f32> = s.split_whitespace().filter_map(|x| x.parse().ok()).collect();
    (v.len() >= 2).then(|| vec2(v[0], v[1]))
}

fn attr<'a>(list: &'a [(String, String)], k: &str) -> Option<&'a str> {
    list.iter().find(|a| a.0 == k).map(|a| a.1.as_str())
}

// ------------------------------------------------------------------ page

/// Where the drawing goes on ChemDraw's page.
pub struct Placement {
    /// Model point written at `offset`.
    pub origin: V,
    /// Page position (points) of `origin`.
    pub offset: V,
    /// Attributes of `<page>` after its id.
    pub page: String,
    /// The `<CDXML>` BoundingBox value.
    pub bounds: String,
}

/// Room ChemDraw's page keeps around a new drawing, at most.
const PAD: f32 = 45.;
/// Least room around a new drawing (labels reach past the atom centres).
const MIN_PAD: f32 = 12.;

/// Pages needed for `extent` points on tiles of `tile` points.
fn pages_for(extent: f32, tile: f32) -> u32 {
    if tile.is_nan() || tile <= 0. || !extent.is_finite() {
        return 1;
    }
    ((extent / tile) - 1e-3).ceil().max(1.) as u32
}

/// `Doc::bounds` widened by everything drawn as text (atom labels, atom
/// numbers, flags, symbols), which reaches past the atom centres: a label at
/// the edge of a new drawing must still be on ChemDraw's page (R9 review).
fn ink_bounds(d: &Doc) -> (V, V) {
    let (mut lo, mut hi) = d.bounds();
    if d.atoms.is_empty() && d.notes.is_empty() {
        return (lo, hi);
    }
    let mut grow = |a: V, b: V| {
        if a.is_finite() && b.is_finite() {
            lo = lo.min(a);
            hi = hi.max(b)
        }
    };
    use crate::render::Mark;
    for m in d.marks(false) {
        match m {
            Mark::CaptionSpan(s) => {
                let half = vec2(s.width(), s.size * 1.2) * 0.5;
                let c = s.p + vec2(s.width() * 0.5, 0.);
                // A turned span: its box turned about the centre.
                let r = half.length();
                let half = if s.angle != 0. { V::splat(r) } else { half };
                grow(c - half, c + half)
            }
            Mark::Text(p, t, size, _) => {
                let w: f32 = crate::captions::advances(&t, 0, size, None).iter().sum();
                let half = vec2(w, size * 1.2) * 0.5;
                grow(p - half, p + half)
            }
            Mark::Dot(p, r, _) => grow(p - V::splat(r), p + V::splat(r)),
            _ => {}
        }
    }
    (lo, hi)
}

/// Placement of `d` on the page (`k` points per model unit).
pub fn place(d: &Doc, k: f32) -> Placement {
    let (lo, hi) = d.bounds();
    let empty = !(lo.x.is_finite() && hi.x >= lo.x);
    let (lo, hi) = if empty { (V::ZERO, V::ZERO) } else { (lo, hi) };
    let across = u32::from(d.print.across.max(1));
    let down = u32::from(d.print.down.max(1));
    let num = crate::cdxml_doc::num;
    if let Some(src) = &d.source {
        // A ChemDraw document is written at its own coordinates.
        let read = src.bounds.is_some_and(|b| {
            (b[0] - lo.x).abs() < 0.01 && (b[1] - lo.y).abs() < 0.01 && (b[2] - hi.x).abs() < 0.01 && (b[3] - hi.y).abs() < 0.01
        });
        let bb: Vec<f32> = attr(&src.page, "BoundingBox")
            .map(|v| v.split_whitespace().filter_map(|x| x.parse().ok()).collect())
            .unwrap_or_default();
        let int = |k: &str| attr(&src.page, k).and_then(|v| v.trim().parse::<u32>().ok()).filter(|v| *v > 0);
        let (w0, h0) = (int("WidthPages").unwrap_or(1), int("HeightPages").unwrap_or(1));
        let max_pages = u32::from(crate::print::MAX_PAGES);
        let area = crate::print::layout(d).area;
        // Paper, orientation or margins changed in Document Setup: the
        // page is the new paper's printable area (R9 review).
        let now = paper_of(d);
        let paper = src.paper.is_some_and(|p| p.iter().zip(now).any(|(a, b)| (a - b).abs() > 0.01));
        let tile = match bb[..] {
            [x0, y0, x1, y1] if x1 > x0 && y1 > y0 && !paper => vec2((x1 - x0) / w0 as f32, (y1 - y0) / h0 as f32),
            _ => area,
        };
        let page_setup = paper || (across, down) != (w0.min(max_pages), h0.min(max_pages));
        let (w, h) = if read && !page_setup {
            (w0, h0)
        } else {
            let need = ink_bounds(d).1 * k + V::splat(MIN_PAD);
            (
                (if page_setup { across } else { w0 }).max(pages_for(need.x, tile.x)),
                (if page_setup { down } else { h0 }).max(pages_for(need.y, tile.y)),
            )
        };
        let mut page = String::new();
        let mut written = vec![];
        // Page settings changed in Bondpaper replace the kept ones (R9-X).
        let kept = crate::page_exchange::merge(&src.page, d);
        if (w, h) == (w0, h0) && bb.len() == 4 && !paper {
            for (key, v) in &kept {
                page += &format!(r#" {key}="{}""#, escape(v));
                written.push(key.as_str())
            }
        } else {
            page += &format!(r#" BoundingBox="0 0 {} {}""#, num(tile.x * w as f32), num(tile.y * h as f32));
            written.push("BoundingBox");
            for (key, v) in &kept {
                match key.as_str() {
                    "BoundingBox" => {}
                    // A poster's size follows its pages.
                    "WidthPages" | "HeightPages" | "Width" | "Height" => {}
                    _ => {
                        page += &format!(r#" {key}="{}""#, escape(v));
                        written.push(key.as_str())
                    }
                }
            }
            page += &format!(r#" WidthPages="{w}" HeightPages="{h}""#);
            page += &own_pages(across, down, w, h);
            written.extend(["WidthPages", "HeightPages"]);
        }
        page += &missing(&crate::cdxml_attrs::page_attrs(d), &written);
        let bounds = match attr(&src.root, "BoundingBox") {
            // (Escaped: a project file's kept value is not trusted, R9 review.)
            Some(v) if read => escape(v),
            _ => format!("{} {} {} {}", num(lo.x * k), num(lo.y * k), num(hi.x * k), num(hi.y * k)),
        };
        return Placement { origin: V::ZERO, offset: V::ZERO, page, bounds };
    }
    // A new drawing: on as few pages as hold it with some room around it.
    let (lo, hi) = if empty { (lo, hi) } else { ink_bounds(d) };
    let size = (hi - lo) * k;
    let tile = crate::print::layout(d).area.max(V::splat(36.));
    let w = across.max(pages_for(size.x + 2. * MIN_PAD, tile.x));
    let h = down.max(pages_for(size.y + 2. * MIN_PAD, tile.y));
    let total = vec2(tile.x * w as f32, tile.y * h as f32);
    let pad = ((total - size) * 0.5).min(V::splat(PAD)).max(V::ZERO);
    // A drawing that reaches across most of the ±1e6 range is written
    // centred on the origin, so it reads back inside the limit (no page
    // holds it anyway).
    let (origin, offset) = if (hi - lo).max_elem() + 2000. >= crate::insert::COORD_LIMIT {
        ((lo + hi) * 0.5, V::ZERO)
    } else {
        (lo, pad)
    };
    let page = format!(r#" BoundingBox="0 0 {} {}""#, num(total.x), num(total.y))
        + &missing(&crate::cdxml_attrs::page_attrs(d), &[])
            .replace(&format!(r#" WidthPages="{across}""#), "")
            .replace(&format!(r#" HeightPages="{down}""#), "")
        + &format!(r#" WidthPages="{w}" HeightPages="{h}""#)
        + &own_pages(across, down, w, h);
    let a = offset;
    let b = offset + size;
    Placement { origin, offset, page, bounds: format!("{} {} {} {}", num(a.x), num(a.y), num(b.x), num(b.y)) }
}

/// Bondpaper's own page tiling, when the page was enlarged to hold the
/// drawing (read back by `cdxml_attrs::read`).
fn own_pages(across: u32, down: u32, w: u32, h: u32) -> String {
    if (across, down) == (w, h) {
        String::new()
    } else {
        format!(r#" BondpaperPages="{across} {down}""#)
    }
}

/// The attributes of `attrs` (` name="value"` text) whose names are not in
/// `written`.
fn missing(attrs: &str, written: &[&str]) -> String {
    let mut out = String::new();
    let mut rest = attrs;
    while let Some(eq) = rest.find("=\"") {
        let name = rest[..eq].trim();
        let after = &rest[eq + 2..];
        let Some(end) = after.find('"') else { break };
        if !written.contains(&name) {
            out += &format!(r#" {name}="{}""#, &after[..end])
        }
        rest = &after[end + 1..];
    }
    out
}

/// Root attributes kept from the original that Bondpaper did not write
/// (`written` is Bondpaper's own root attribute text).
pub fn root_attrs(d: &Doc, written: &str, bounds: &str) -> String {
    let mut out = String::new();
    if d.source.is_some() {
        out += r#" BondpaperSource="yes""#
    }
    if !written.contains(" BoundingBox=\"") {
        out += &format!(r#" BoundingBox="{bounds}""#)
    }
    let Some(src) = &d.source else { return out };
    for (k, v) in &src.root {
        if k == "BoundingBox" || written.contains(&format!(" {k}=\"")) {
            continue;
        }
        // Colour indices name entries of the original colour table.
        if matches!(k.as_str(), "color" | "bgcolor") && !matches!(v.as_str(), "0" | "1") {
            continue;
        }
        out += &format!(r#" {k}="{}""#, escape(v))
    }
    out
}

// ------------------------------------------------------------------ markers

/// Inserts ` attrs` at the end of the first start tag of `xml`.
pub fn insert_attrs(xml: &mut String, attrs: &str) {
    if attrs.is_empty() {
        return;
    }
    // An attribute the element already carries (kept from the file it was
    // read from) gives way to the new value: a repeated attribute makes
    // the file unreadable.
    for name in attrs.split('"').step_by(2).filter_map(|x| x.trim().strip_suffix('=')) {
        remove_attr(xml, name)
    }
    let bytes = xml.as_bytes();
    let Some(start) = xml.find('<') else { return };
    let mut quote = false;
    for i in start..bytes.len() {
        match bytes[i] {
            b'"' => quote = !quote,
            b'>' if !quote => {
                let at = if i > 0 && bytes[i - 1] == b'/' { i - 1 } else { i };
                xml.insert_str(at, attrs);
                return;
            }
            _ => {}
        }
    }
}

/// Removes attribute `name` from the first start tag of `xml`.
fn remove_attr(xml: &mut String, name: &str) {
    let Some(start) = xml.find('<') else { return };
    let bytes = xml.as_bytes();
    let mut quote = false;
    let mut end = bytes.len();
    for (i, &c) in bytes.iter().enumerate().skip(start) {
        match c {
            b'"' => quote = !quote,
            b'>' if !quote => {
                end = i;
                break;
            }
            _ => {}
        }
    }
    let pat = format!(r#" {name}=""#);
    let Some(at) = xml[start..end].find(&pat).map(|x| x + start) else { return };
    let value = at + pat.len();
    let Some(close) = xml[value..end].find('"') else { return };
    xml.replace_range(at..value + close + 1, "");
}

/// The keep marker for handle `h` (empty when there is no set).
pub fn keep_marker(d: &Doc, h: u64) -> String {
    match &d.source {
        Some(s) if h != 0 && s.sets.contains_key(&h) => format!(r#" BondpaperKeep="{h}""#),
        _ => String::new(),
    }
}

/// Atoms `atoms` were mirrored (Flip, which makes the other enantiomer):
/// the kept data that describes their handedness (a label's expanded
/// structure, a stereo descriptor and its tag) no longer holds, even where
/// their neighbourhood looks the same (review).
pub fn mirrored(d: &mut Doc, atoms: &[usize]) {
    let Some(src) = d.source.as_mut() else { return };
    for &i in atoms {
        let Some(a) = d.atoms.get_mut(i) else { continue };
        let Some(set) = src.sets.get(&a.keep) else { continue };
        if set.iter().any(|x| x.0 == "@mirrored") || !set.iter().any(|x| matches!(x.0.as_str(), "@inner" | "@tags" | "AS")) {
            continue;
        }
        let mut set = set.clone();
        set.push(("@mirrored".into(), "1".into()));
        let h = intern(src, set);
        if h != 0 {
            a.keep = h
        }
    }
}

/// The fragment set named by atom `i`'s kept set.
pub fn fragment_handle(d: &Doc, i: usize) -> u64 {
    let Some(s) = &d.source else { return 0 };
    let Some(set) = d.atoms.get(i).and_then(|a| s.sets.get(&a.keep)) else { return 0 };
    attr(set, "@frag").and_then(|v| v.parse().ok()).filter(|h| s.sets.contains_key(h)).unwrap_or(0)
}

// ------------------------------------------------------------------ finish

/// Layer classes of Bondpaper's drawing order.
const L_UNDER: u8 = 0;
const L_FIGURE: u8 = 10;
const L_FRAGMENT: u8 = 20;
const L_BOND: u8 = 30;
const L_RING: u8 = 35;
const L_NODE: u8 = 40;
const L_ARROW: u8 = 50;
const L_SYMBOL: u8 = 60;
const L_CAPTION: u8 = 70;
const L_TOP: u8 = 80;

/// Kept attribute sets by handle (`Source::sets`).
type Sets = BTreeMap<u64, Vec<(String, String)>>;

struct El {
    node: roxmltree::NodeId,
    /// Drawing-order key in Bondpaper.
    rank: (u8, i64, i64, usize),
    /// Kept set handle.
    keep: u64,
    /// Kept `Z` (or none: from a file, without Z; new: not kept).
    kz: Option<i64>,
    kept: bool,
    drawn: bool,
}

/// Turns the writer's markers into the final file: kept attributes merged
/// (ids renumbered), and a `Z` on every drawn object.
pub fn finish(xml: String, d: &Doc) -> String {
    let opts = roxmltree::ParsingOptions { allow_dtd: true, nodes_limit: 4_000_000 };
    let Ok(doc) = roxmltree::Document::parse_with_options(&xml, opts) else {
        return strip_markers(&xml);
    };
    let root = doc.root_element();
    let Some(page) = root.children().find(|n| n.has_tag_name("page")) else {
        return strip_markers(&xml);
    };
    let empty = BTreeMap::new();
    let sets = d.source.as_ref().map_or(&empty, |s| &s.sets);
    // Drawn objects in document order.
    let mut els: Vec<El> = vec![];
    let mut groups: Vec<roxmltree::NodeId> = vec![];
    let mut figure_at: HashMap<&str, usize> = HashMap::new();
    let mut marked: Vec<roxmltree::NodeId> = vec![];
    fn visit<'a>(
        n: roxmltree::Node<'a, 'a>,
        in_fragment: bool,
        els: &mut Vec<El>,
        groups: &mut Vec<roxmltree::NodeId>,
        figure_at: &mut HashMap<&'a str, usize>,
        // Kept sets, and how many elements carry each (R10-5).
        (sets, copies): (&Sets, &HashMap<u64, usize>),
        symbols: &mut HashMap<(i64, i64), Vec<u64>>,
    ) {
        for c in n.children().filter(|c| c.is_element()) {
            let tag = c.tag_name().name();
            let order = els.len();
            let wz = c.attribute("Z").and_then(|v| v.parse::<i64>().ok());
            let layer = c.attribute("BondpaperLayer");
            let class = if in_fragment {
                match tag {
                    "b" => Some((L_BOND, wz.unwrap_or(0), order as i64)),
                    "n" => Some((L_NODE, order as i64, 0)),
                    _ => None,
                }
            } else {
                match (tag, layer) {
                    (_, Some("ring")) => Some((L_RING, order as i64, 0)),
                    (_, Some("symbol")) => Some((L_SYMBOL, order as i64, 0)),
                    (_, Some("top")) => Some((L_TOP, order as i64, 0)),
                    ("fragment", _) => Some((L_FRAGMENT, order as i64, 0)),
                    ("t", _) => Some((L_CAPTION, order as i64, 0)),
                    ("arrow", _) => match wz {
                        // An arrow drawn under a shape carries that shape's id.
                        Some(z) => Some((L_FIGURE, z, -1)),
                        None => Some((L_ARROW, order as i64, 0)),
                    },
                    ("graphic" | "curve" | "bioshape" | "embeddedobject" | "plasmidmap" | "spectrum", _) => {
                        if let Some(id) = c.attribute("id") {
                            figure_at.insert(id, order);
                        }
                        Some((L_FIGURE, -1, order as i64))
                    }
                    ("tlcplate" | "gepplate" | "table", _) => Some((L_UNDER, order as i64, 0)),
                    _ => None,
                }
            };
            let geo = c.attribute("BondpaperGeo").is_some();
            let mut keep = c.attribute("BondpaperKeep").and_then(|v| v.parse::<u64>().ok()).filter(|h| sets.contains_key(h)).unwrap_or(0);
            // A chemical symbol where the original had the same one.
            if keep == 0 && layer == Some("symbol") {
                if let Some((x, y)) = box_centre(c.attribute("BoundingBox").unwrap_or("")) {
                    // Each original symbol once; centres within 0.01 pt.
                    'find: for dx in [0, -1, 1] {
                        for dy in [0, -1, 1] {
                            let Some(list) = symbols.get_mut(&(x + dx, y + dy)) else { continue };
                            if let Some(k) = list.iter().position(|h| sets.get(h).and_then(|s| attr(s, "@geo:SymbolType")) == c.attribute("SymbolType")) {
                                keep = list.remove(k);
                                break 'find;
                            }
                        }
                    }
                }
            }
            let marker_z = c.attribute("BondpaperZ").and_then(|v| v.parse::<i64>().ok());
            let mut set = sets.get(&keep);
            // A shape, arrow or caption changed since it was read (moved,
            // restyled) is written from the drawing, in its original place
            // in the drawing order while that is unchanged (R10-5); one
            // brought to front, sent to back or pasted is placed like a new
            // object.
            let changed = set.and_then(|s| attr(s, "@geo")).is_some_and(|g| c.attribute("BondpaperGeo") != Some(g)) && layer != Some("symbol");
            let moved_z = set
                .filter(|s| changed && attr(s, "@geo") != Some("restacked") && attr(s, "@stack") == Some(c.attribute("BondpaperStack").unwrap_or("-")))
                .filter(|_| copies.get(&keep).copied().unwrap_or(0) == 1)
                .and_then(|s| attr(s, "Z"))
                .and_then(|v| v.trim().parse::<i64>().ok());
            if changed {
                set = None
            }
            let kz = set.and_then(|s| attr(s, "Z")).and_then(|v| v.trim().parse::<i64>().ok()).or(moved_z).or(marker_z);
            if let Some((cl, a, b)) = class {
                els.push(El { node: c.id(), rank: (cl, a, b, order), keep, kz, kept: set.is_some() || moved_z.is_some() || marker_z.is_some(), drawn: true })
            } else if keep != 0 || layer.is_some() || marker_z.is_some() || geo {
                els.push(El { node: c.id(), rank: (0, 0, 0, order), keep, kz: None, kept: false, drawn: false })
            }
            match tag {
                "group" => {
                    groups.push(c.id());
                    visit(c, false, els, groups, figure_at, (sets, copies), symbols)
                }
                "fragment" if !in_fragment => visit(c, true, els, groups, figure_at, (sets, copies), symbols),
                _ => {}
            }
        }
    }
    let mut symbols: HashMap<(i64, i64), Vec<u64>> = HashMap::new();
    for &(x, y, h) in d.source.as_ref().map_or(&[][..], |s| &s.symbols[..]) {
        symbols.entry((x, y)).or_default().push(h)
    }
    // How many elements were written for each kept set (an original and
    // its pasted copies share one).
    let mut copies: HashMap<u64, usize> = HashMap::new();
    for h in doc.descendants().filter_map(|n| n.attribute("BondpaperKeep")?.parse::<u64>().ok()) {
        *copies.entry(h).or_default() += 1
    }
    visit(page, false, &mut els, &mut groups, &mut figure_at, (sets, &copies), &mut symbols);
    // A plate where the original had the same one keeps its Z (each
    // original plate once).
    let mut plates: Vec<(String, i64, i64, i64)> = d.source.as_ref().map_or(vec![], |s| s.plates.clone());
    for e in els.iter_mut().filter(|e| e.drawn && !e.kept) {
        let Some(n) = doc.get_node(e.node) else { continue };
        let Some((x, y)) = plate_corner(n) else { continue };
        let tag = n.tag_name().name();
        if let Some(k) = plates.iter().position(|p| p.0 == tag && (p.1 - x).abs() <= 1 && (p.2 - y).abs() <= 1) {
            e.kz = Some(plates.remove(k).3);
            e.kept = true
        }
    }
    // Shapes are ordered as written; an arrow under a shape sits just before it.
    for e in els.iter_mut() {
        if e.rank.0 == L_FIGURE {
            if e.rank.2 == -1 {
                let at = figure_at.get(e.rank.1.to_string().as_str()).copied();
                match at {
                    Some(i) => e.rank = (L_FIGURE, i as i64, 0, e.rank.3),
                    None => e.rank = (L_ARROW, e.rank.3 as i64, 0, e.rank.3),
                }
            } else {
                e.rank = (L_FIGURE, e.rank.2, 1, e.rank.3)
            }
        }
    }
    // Objects of ChemDraw table cells go back into their cell
    // (`crate::resave_table`); each cell has its own drawing order.
    let tables: &[crate::resave_table::KeptTable] = d.source.as_ref().map_or(&[], |s| &s.tables);
    let cell_marks = {
        let ids: HashMap<roxmltree::NodeId, String> =
            els.iter().filter_map(|e| Some((e.node, attr(sets.get(&e.keep)?, "@id")?.to_string()))).collect();
        let moved: std::collections::HashSet<roxmltree::NodeId> = els
            .iter()
            .filter(|e| {
                let geo = sets.get(&e.keep).and_then(|s| attr(s, "@geo"));
                let now = doc.get_node(e.node).and_then(|n| n.attribute("BondpaperGeo"));
                geo.is_some() && now != geo
            })
            .map(|e| e.node)
            .collect();
        crate::resave_table::members(page, tables, &ids, &moved)
    };
    let part_of = |node: roxmltree::NodeId| -> Option<&str> {
        let n = doc.get_node(node)?;
        let top = n.ancestors().find(|a| a.parent_element().is_some_and(|p| p.id() == page.id()))?;
        // (Each border line on its own: it is not written.)
        cell_marks.get(&top.id()).map(|m| m.as_str())
    };
    let mut parts: BTreeMap<Option<&str>, Vec<usize>> = BTreeMap::new();
    for i in (0..els.len()).filter(|&i| els[i].drawn) {
        parts.entry(part_of(els[i].node)).or_default().push(i)
    }
    parts.entry(None).or_default();
    let mut z_of: HashMap<roxmltree::NodeId, i64> = HashMap::new();
    for (part, drawn) in &parts {
        // Drawing order: kept objects by their own Z (those without one at
        // the bottom), each new object right after the kept object before
        // it in Bondpaper's order.
        let mut by_rank = drawn.clone();
        by_rank.sort_by_key(|&i| els[i].rank);
        let mut followers: HashMap<usize, Vec<usize>> = HashMap::new();
        let mut bottom_new = vec![];
        let mut last_kept: Option<usize> = None;
        for &i in &by_rank {
            if els[i].kept {
                last_kept = Some(i)
            } else {
                match last_kept {
                    Some(k) => followers.entry(k).or_default().push(i),
                    None => bottom_new.push(i),
                }
            }
        }
        let mut no_z: Vec<usize> = by_rank.iter().copied().filter(|&i| els[i].kept && els[i].kz.is_none()).collect();
        let mut with_z: Vec<usize> = by_rank.iter().copied().filter(|&i| els[i].kept && els[i].kz.is_some()).collect();
        with_z.sort_by_key(|&i| (els[i].kz, els[i].rank));
        let mut order: Vec<usize> = bottom_new;
        for i in no_z.drain(..).chain(with_z) {
            order.push(i);
            if let Some(f) = followers.get(&i) {
                order.extend(f)
            }
        }
        // Groups go just before their first member.
        let doc_ref = &doc;
        let pos_of: HashMap<roxmltree::NodeId, usize> = order.iter().enumerate().map(|(p, &i)| (els[i].node, p)).collect();
        let mut group_at: Vec<(usize, roxmltree::NodeId)> = groups
            .iter()
            .filter(|&&g| part_of(g) == *part)
            .filter_map(|&g| {
                let gn = doc_ref.get_node(g)?;
                let first = gn.descendants().filter_map(|x| pos_of.get(&x.id()).copied()).min()?;
                Some((first, g))
            })
            .collect();
        group_at.sort_by_key(|g| g.0);
        let mut prev = 0i64;
        let mut gi = 0;
        for (p, &i) in order.iter().enumerate() {
            while gi < group_at.len() && group_at[gi].0 == p {
                prev += 1;
                z_of.insert(group_at[gi].1, prev);
                gi += 1
            }
            let z = match els[i].kz {
                Some(k) if els[i].kept && k > prev => k,
                _ => prev + 1,
            };
            prev = z;
            z_of.insert(els[i].node, z);
        }
    }
    // A group with nothing drawn in it (its objects were cleared) still
    // gets a Z, on top (R9 review).
    let mut top = z_of.values().copied().max().unwrap_or(0);
    for &g in &groups {
        if let std::collections::hash_map::Entry::Vacant(v) = z_of.entry(g) {
            top += 1;
            v.insert(top);
        }
    }
    // Each table between the page objects it was between.
    let mut table_z: Vec<i64> = tables
        .iter()
        .map(|t| {
            let own = attr(&t.attrs, "Z").and_then(|z| z.trim().parse::<i64>().ok()).unwrap_or(0);
            let page_kept = parts[&None].iter().filter(|&&i| els[i].kept).filter_map(|&i| Some((els[i].kz?, *z_of.get(&els[i].node)?)));
            let (mut lo, mut hi) = (0i64, i64::MAX);
            for (kz, z) in page_kept {
                if kz < own {
                    lo = lo.max(z)
                } else {
                    hi = hi.min(z)
                }
            }
            if own > lo && own < hi {
                own
            } else {
                lo + 1
            }
        })
        .collect();
    // A table's Z is its own: page objects from it up move one higher
    // (R9 review).
    let page_level: Vec<roxmltree::NodeId> = parts[&None].iter().map(|&i| els[i].node).chain(groups.iter().copied().filter(|&g| part_of(g).is_none())).collect();
    for t in 0..table_z.len() {
        let tz = table_z[t];
        if page_level.iter().any(|n| z_of.get(n) == Some(&tz)) || table_z[..t].contains(&tz) {
            for n in &page_level {
                if let Some(z) = z_of.get_mut(n).filter(|z| **z >= tz) {
                    *z += 1
                }
            }
            for u in table_z[..t].iter_mut().filter(|u| **u >= tz) {
                *u += 1
            }
        }
    }
    // Ids: original id (kept `@id`) to the id written now.
    let mut next_id = doc.descendants().filter_map(|n| n.attribute("id")?.parse::<u64>().ok()).max().unwrap_or(0) + 1;
    let mut renumber: HashMap<String, Option<String>> = HashMap::new();
    let note = |renumber: &mut HashMap<String, Option<String>>, old: &str, new: &str| {
        renumber
            .entry(old.to_string())
            .and_modify(|v| {
                if v.as_deref() != Some(new) {
                    *v = None
                }
            })
            .or_insert(Some(new.to_string()));
    };
    // The reverse: the original id of each element written now.
    let mut orig_of: HashMap<String, String> = HashMap::new();
    for e in &els {
        let Some(set) = sets.get(&e.keep) else { continue };
        let (Some(old), Some(new)) = (attr(set, "@id"), doc.get_node(e.node).and_then(|n| n.attribute("id"))) else { continue };
        note(&mut renumber, old, new);
        orig_of.insert(new.to_string(), old.to_string());
        marked.push(e.node);
    }
    let name_of = |id: &str| orig_of.get(id).cloned().unwrap_or_else(|| "new".into());
    // Groups read from ChemDraw (R10-2).
    let group_set = |n: roxmltree::Node| n.attribute("BondpaperKeep").and_then(|v| v.parse::<u64>().ok()).and_then(|h| sets.get(&h));
    for &g in &groups {
        let Some(n) = doc.get_node(g) else { continue };
        if let (Some(old), Some(new)) = (group_set(n).and_then(|s| attr(s, "@id")), n.attribute("id")) {
            note(&mut renumber, old, new)
        }
    }
    // Shapes ChemDraw kept in a fragment of their own, by that fragment:
    // the fragment is written again around them when they are still
    // side by side ([`wrap_fragments`]).
    let mut wrap_of: HashMap<roxmltree::NodeId, String> = HashMap::new();
    let mut wrappers: HashMap<String, Vec<(String, String)>> = HashMap::new();
    {
        let mut by_wrap: BTreeMap<u64, Vec<roxmltree::NodeId>> = BTreeMap::new();
        for e in &els {
            if let Some(w) = sets.get(&e.keep).and_then(|s| attr(s, "@wrap")).and_then(|v| v.parse::<u64>().ok()).filter(|w| sets.contains_key(w)) {
                by_wrap.entry(w).or_default().push(e.node)
            }
        }
        for (w, members) in by_wrap {
            let parents: std::collections::HashSet<_> = members.iter().filter_map(|&m| doc.get_node(m)?.parent_element().map(|p| p.id())).collect();
            if parents.len() != 1 || members.iter().any(|m| cell_marks.contains_key(m)) {
                continue;
            }
            let id = next_id.to_string();
            next_id += 1;
            let set = &sets[&w];
            if let Some(old) = attr(set, "@id") {
                note(&mut renumber, old, &id)
            }
            for m in members {
                wrap_of.insert(m, id.clone());
            }
            wrappers.insert(id, set.iter().filter(|a| !a.0.starts_with('@') && a.0 != "Z" && !ID_REFS.contains(&a.0.as_str())).cloned().collect());
        }
    }
    // Where each node is written, for object tags that follow their bond.
    let node_at: HashMap<&str, V> = doc.descendants().filter(|n| n.has_tag_name("n")).filter_map(|n| Some((n.attribute("id")?, n.attribute("p").and_then(point)?))).collect();
    // Original ids of shapes and arrows changed since they were read: a
    // reaction scheme naming one is Bondpaper's again.
    let mut changed_ids: std::collections::HashSet<&str> = std::collections::HashSet::new();
    for e in &els {
        let Some(set) = sets.get(&e.keep) else { continue };
        let now = doc.get_node(e.node).and_then(|n| n.attribute("BondpaperGeo"));
        if attr(set, "@geo").is_some_and(|g| now != Some(g)) {
            changed_ids.extend(attr(set, "@id"))
        }
    }
    // Edits: (start, end, replacement) on the text.
    let mut edits: Vec<(usize, usize, String)> = vec![];
    for e in &els {
        let Some(n) = doc.get_node(e.node) else { continue };
        // (Groups are written below.)
        if n.has_tag_name("group") {
            continue;
        }
        let set = sets.get(&e.keep);
        let mut attrs: Vec<(String, String)> = n.attributes().map(|a| (a.name().to_string(), a.value().to_string())).collect();
        // New attributes go at the end; a new Z right after the id, where
        // ChemDraw has it.
        let set_attr = |attrs: &mut Vec<(String, String)>, k: &str, v: String| match attrs.iter_mut().find(|a| a.0 == k) {
            Some(a) => a.1 = v,
            None if k == "Z" => {
                let at = attrs.iter().position(|a| a.0 == "id").map_or(0, |i| i + 1);
                attrs.insert(at, (k.to_string(), v))
            }
            None => attrs.push((k.to_string(), v)),
        };
        let mut name = n.tag_name().name().to_string();
        let mut inner: Option<String> = None;
        // Children added to the element (kept object tags, R10-2).
        let mut extra = String::new();
        if let Some(set) = set {
            // An unchanged shape, arrow or caption gets its original geometry.
            let symbol = n.attribute("BondpaperLayer") == Some("symbol");
            let same_geo = symbol || attr(set, "@geo").is_some_and(|g| n.attribute("BondpaperGeo") == Some(g));
            // Object tags of a shape, arrow or caption: those without text
            // of their own (Annotate's entries) always, shown ones while the
            // object is unchanged.
            if !matches!(name.as_str(), "n" | "b") {
                if let Some(t) = attr(set, "@tags").filter(|t| same_geo || !t.contains("<t")) {
                    extra += &renumber_inner(t, &mut next_id)
                }
            }
            // A symbol where the original had the same one links what the
            // original linked (its atom or caption in this file's ids, or
            // nothing), not the atom Bondpaper attached it to.
            if let Some(rep) = attr(set, "@rep").filter(|_| symbol) {
                for c in n.children().filter(|c| c.has_tag_name("represent")) {
                    edits.push((c.range().start, c.range().end, String::new()))
                }
                for (a, o) in rep.split_whitespace().filter_map(|r| r.split_once('=')) {
                    if let Some(new) = renumber.get(o).cloned().flatten() {
                        extra += &format!(r#"<represent attribute="{}" object="{new}"/>"#, escape(a))
                    }
                }
            }
            if same_geo {
                let tag = attr(set, "@tag").unwrap_or("");
                // A bioshape's own curves (R11-4).
                if tag == "bioshape" && name == "bioshape" {
                    extra += attr(set, "@kids").unwrap_or("")
                }
                if SHAPES.contains(&tag) && SHAPES.contains(&name.as_str()) {
                    // A shape as ChemDraw wrote it: its tag and attributes,
                    // with this file's id and colours.
                    name = tag.to_string();
                    let fill = attrs.iter().find(|a| a.0 == "FillType").cloned().filter(|_| tag == "bioshape" && attr(set, "@geo:FillType").is_none());
                    attrs.retain(|a| a.0 == "id" || is_colour(&a.0));
                    attrs.extend(fill);
                    for (k, v) in set {
                        let Some(g) = k.strip_prefix("@geo:") else { continue };
                        let v = if ID_REFS.contains(&g) {
                            match renumber_list(v, &renumber) {
                                Some(v) => v,
                                None => continue,
                            }
                        } else {
                            v.clone()
                        };
                        attrs.push((g.to_string(), v))
                    }
                    // The second bracket of a pair, after the first.
                    if let Some(other) = attr(set, "@pair").and_then(|h| h.parse::<u64>().ok()).and_then(|h| sets.get(&h)) {
                        let mut text = format!(r#"<{tag} id="{next_id}""#);
                        // The group's second attachment names the second bracket.
                        let id = n.attribute("id").unwrap_or("");
                        if let Some(b) = doc.descendants().filter(|b| b.has_tag_name("bracketattachment") && b.attribute("GraphicID") == Some(id)).nth(1) {
                            let battrs: Vec<(String, String)> = b
                                .attributes()
                                .map(|a| (a.name().to_string(), if a.name() == "GraphicID" { next_id.to_string() } else { a.value().to_string() }))
                                .collect();
                            rewrite_tag(&xml, b, "bracketattachment", &battrs, None, &mut edits);
                        }
                        next_id += 1;
                        for (k, v) in attrs.iter().filter(|a| is_colour(&a.0)) {
                            text += &format!(r#" {k}="{}""#, escape(v))
                        }
                        for (k, v) in other {
                            if let Some(g) = k.strip_prefix("@geo:").filter(|g| !ID_REFS.contains(g)) {
                                text += &format!(r#" {g}="{}""#, escape(v))
                            }
                        }
                        if let Some(z) = attr(other, "Z") {
                            text += &format!(r#" Z="{}""#, escape(z))
                        }
                        edits.push((n.range().end, n.range().end, text + "/>"))
                    }
                } else {
                    for (k, v) in set {
                        if let Some(g) = k.strip_prefix("@geo:") {
                            set_attr(&mut attrs, g, v.clone())
                        }
                    }
                }
            }
            // An unchanged atom or bond gets its original chemistry.
            let unchanged = attr(set, "@sig").is_some_and(|g| n.attribute("BondpaperSig") == Some(g));
            // A bond changed only by a relabelled end atom keeps its own
            // order, display and widths (R10-5).
            let own = !unchanged && name == "b" && attr(set, "@own").is_some_and(|g| n.attribute("BondpaperOwn") == Some(g));
            if !unchanged && !own && els_in_fragment(n) {
                stereo_off(&mut attrs, &name, d);
            }
            if own {
                for k in OVERRIDE_B.iter().filter(|k| !matches!(**k, "BeginAttach" | "EndAttach")) {
                    match attr(set, &format!("@o:{k}")) {
                        Some(v) => set_attr(&mut attrs, k, v.to_string()),
                        None => attrs.retain(|a| a.0 != *k),
                    }
                }
                if attr(set, "@rev").is_some() {
                    // Written in the original's direction; Bondpaper's
                    // label attachments follow their atoms.
                    for (x, y) in [("B", "E"), ("BeginAttach", "EndAttach")] {
                        let (vx, vy) = (attr(&attrs, x).map(String::from), attr(&attrs, y).map(String::from));
                        attrs.retain(|a| (a.0 != x || vy.is_some()) && (a.0 != y || vx.is_some()));
                        if let Some(v) = vy {
                            set_attr(&mut attrs, x, v)
                        }
                        if let Some(v) = vx {
                            set_attr(&mut attrs, y, v)
                        }
                    }
                }
            }
            // Whether the neighbourhood the kept stereo data describes is
            // still there: the same neighbours at the same places around
            // the atom or bond, and not mirrored (review).
            let still = attr(set, "@mirrored").is_none()
                && match name.as_str() {
                    "n" => attr(set, "@near").is_none_or(|v| n.attribute("p").and_then(point).is_some_and(|now| same_near(v, &near_text(n, now, &name_of)))),
                    "b" => attr(set, "@env").is_none_or(|v| env_text(n, &name_of).is_some_and(|now| same_near(v, &now))),
                    _ => true,
                };
            if unchanged {
                // The object tags ChemDraw wrote (its shown stereo, residue
                // ids …) where the atom or bond is still in its place;
                // otherwise Bondpaper's own.
                let tags = attr(set, "@tags").unwrap_or("");
                let placed = if tags.is_empty() {
                    Some(String::new())
                } else if !still {
                    None
                } else if name == "n" {
                    inner_at(tags, attr(set, "@at"), n)
                } else {
                    bond_shift(set, n, &node_at).and_then(|v| shift_xml(tags, v))
                };
                if let Some(t) = placed {
                    for c in n.children().filter(|c| c.has_tag_name("objecttag")) {
                        edits.push((c.range().start, c.range().end, String::new()))
                    }
                    extra += &renumber_inner(&t, &mut next_id)
                }
                let list = if name == "b" { OVERRIDE_B } else { OVERRIDE_N };
                for k in list {
                    match attr(set, &format!("@o:{k}")) {
                        // Node ids: the original's order of the same atoms,
                        // in this file's ids (R9 review).
                        Some(v) if *k == "AttachmentPointArray" => {
                            let ours = attrs.iter().find(|a| a.0 == *k).map(|a| a.1.clone()).unwrap_or_default();
                            let sorted = |x: &str| {
                                let mut v: Vec<&str> = x.split_whitespace().collect();
                                v.sort_unstable();
                                v.join(" ")
                            };
                            if let Some(v) = renumber_list(v, &renumber).filter(|v| sorted(v) == sorted(&ours)) {
                                set_attr(&mut attrs, k, v)
                            }
                        }
                        Some(v) => set_attr(&mut attrs, k, v.to_string()),
                        None => attrs.retain(|a| a.0 != *k),
                    }
                }
                if attr(set, "@rev").is_some() {
                    let (b0, e0) = (n.attribute("B").map(String::from), n.attribute("E").map(String::from));
                    if let (Some(b0), Some(e0)) = (b0, e0) {
                        set_attr(&mut attrs, "B", e0);
                        set_attr(&mut attrs, "E", b0);
                    }
                }
                if name == "n" {
                    let frags: Vec<roxmltree::Node> = n.children().filter(|c| c.has_tag_name("fragment")).collect();
                    let written = frags.first().zip(frags.last()).map(|(a, b)| a.range().start..b.range().end);
                    // ChemDraw's expanded structure follows a label that was
                    // moved with its neighbours; otherwise Bondpaper's own
                    // expansion is written (R9 review).
                    let x = attr(set, "@inner").filter(|_| still).and_then(|x| inner_at(x, attr(set, "@at"), n));
                    // The label's own text where Bondpaper wrote none.
                    let label = x
                        .as_ref()
                        .filter(|_| !n.children().any(|c| c.has_tag_name("t")))
                        .and_then(|_| attr(set, "@label"))
                        .and_then(|t| inner_at(t, attr(set, "@at"), n))
                        .unwrap_or_default();
                    match (x.as_deref(), written) {
                        (Some(x), None) => inner = Some(renumber_inner(x, &mut next_id) + &renumber_inner(&label, &mut next_id)),
                        // (The original had none: neither has the label now.
                        // ChemDraw's no longer fits it: Bondpaper's own.)
                        (None, Some(r)) if attr(set, "@inner").is_none() => edits.push((r.start, r.end, String::new())),
                        // The label is unchanged: ChemDraw's own expanded
                        // structure, not Bondpaper's expansion of the label.
                        (Some(x), Some(r)) => {
                            let kept = renumber_inner(x, &mut next_id);
                            if !kept.is_empty() {
                                edits.push((r.start, r.end, kept + &renumber_inner(&label, &mut next_id)))
                            }
                        }
                        _ => {}
                    }
                }
            }
            // What an edit makes wrong is not written back (R10-5).
            let edited = match name.as_str() {
                "n" | "b" => !unchanged,
                _ => attr(set, "@geo").is_some_and(|g| n.attribute("BondpaperGeo") != Some(g)) && n.attribute("BondpaperLayer") != Some("symbol"),
            };
            for (k, v) in set {
                if k.starts_with('@') || k == "Z" || attrs.iter().any(|a| a.0 == *k) {
                    continue;
                }
                if edited && invalidated(&name, k, set, n, &attrs, own) {
                    continue;
                }
                // A stereo descriptor whose neighbourhood changed (review).
                if !still && matches!((name.as_str(), k.as_str()), ("n", "AS") | ("b", "BS")) {
                    continue;
                }
                let v = if ID_REFS.contains(&k.as_str()) {
                    match renumber_list(v, &renumber) {
                        Some(v) => v,
                        None => continue,
                    }
                } else {
                    v.clone()
                };
                attrs.push((k.clone(), v))
            }
        }
        if set.is_none() && els_in_fragment(n) {
            stereo_off(&mut attrs, &name, d);
        }
        attrs.retain(|a| !matches!(a.0.as_str(), "BondpaperKeep" | "BondpaperLayer" | "BondpaperZ" | "BondpaperGeo" | "BondpaperSig" | "BondpaperStack" | "BondpaperOwn"));
        if let Some(z) = z_of.get(&e.node) {
            set_attr(&mut attrs, "Z", z.to_string())
        }
        if let Some(m) = cell_marks.get(&e.node) {
            attrs.push((crate::resave_table::MARK.into(), m.clone()))
        }
        if let Some(w) = wrap_of.get(&e.node) {
            attrs.push((WRAP.into(), w.clone()))
        }
        if !extra.is_empty() {
            inner = Some(inner.unwrap_or_default() + &extra)
        }
        rewrite_tag(&xml, n, &name, &attrs, inner.as_deref(), &mut edits);
    }
    for &g in &groups {
        if let (Some(n), Some(z)) = (doc.get_node(g), z_of.get(&g)) {
            let mut attrs: Vec<(String, String)> = n.attributes().filter(|a| a.name() != "Z" && a.name() != "BondpaperKeep").map(|a| (a.name().to_string(), a.value().to_string())).collect();
            let at = attrs.iter().position(|a| a.0 == "id").map_or(0, |i| i + 1);
            attrs.insert(at, ("Z".into(), z.to_string()));
            // A group read from ChemDraw keeps its other attributes, its
            // annotations and its object tags (R10-2).
            let mut children = None;
            if let Some(set) = group_set(n) {
                for (k, v) in set {
                    if k.starts_with('@') || k == "Z" || attrs.iter().any(|a| a.0 == *k) {
                        continue;
                    }
                    let v = if ID_REFS.contains(&k.as_str()) {
                        match renumber_list(v, &renumber) {
                            Some(v) => v,
                            None => continue,
                        }
                    } else {
                        v.clone()
                    };
                    attrs.push((k.clone(), v))
                }
                children = attr(set, "@children").map(|x| renumber_inner(x, &mut next_id));
            }
            if let Some(m) = cell_marks.get(&g) {
                attrs.push((crate::resave_table::MARK.into(), m.clone()))
            }
            rewrite_tag(&xml, n, n.tag_name().name(), &attrs, children.as_deref(), &mut edits);
        }
    }
    // ChemDraw's reaction schemes, while every object they name is
    // written and their arrows are unchanged; they replace Bondpaper's
    // steps for those arrows (R10-2).
    if let Some(src) = &d.source {
        let mut covered: std::collections::HashSet<String> = std::collections::HashSet::new();
        let mut text = String::new();
        for x in &src.schemes {
            if let Some((t, arrows)) = scheme_text(x, &renumber, &changed_ids, &mut next_id) {
                text += &t;
                covered.extend(arrows)
            }
        }
        if !text.is_empty() {
            for sc in page.children().filter(|c| c.has_tag_name("scheme")) {
                let steps: Vec<roxmltree::Node> = sc.children().filter(|c| c.has_tag_name("step")).collect();
                let gone: Vec<&roxmltree::Node> = steps.iter().filter(|st| st.attribute("ReactionStepArrows").unwrap_or("").split_whitespace().any(|a| covered.contains(a))).collect();
                if gone.len() == steps.len() {
                    edits.push((sc.range().start, sc.range().end, String::new()))
                } else {
                    for st in gone {
                        edits.push((st.range().start, st.range().end, String::new()))
                    }
                }
            }
            let end = page.range().end - "</page>".len();
            if xml[..page.range().end].ends_with("</page>") {
                edits.push((end, end, text))
            }
        }
    }
    root_edit(&xml, root, d, &mut edits);
    edits.sort_by_key(|e| e.0);
    let mut out = String::with_capacity(xml.len() + edits.len() * 16);
    let mut at = 0;
    for (s, e, r) in edits {
        if s < at {
            continue;
        }
        out += &xml[at..s];
        out += &r;
        at = e
    }
    out += &xml[at..];
    let out = crate::resave_table::rebuild(out, tables, &table_z);
    wrap_fragments(out, &wrappers)
}

/// Private marker of a shape written inside a kept fragment (see
/// [`wrap_fragments`]); its value is the fragment's new id.
const WRAP: &str = "BondpaperWrap";

/// Writes the fragments ChemDraw kept shapes in around those shapes
/// (marked [`WRAP`] by [`finish`]): at the first one's place, with the
/// fragment's kept attributes and the lowest `Z` of its shapes.
fn wrap_fragments(xml: String, wrappers: &HashMap<String, Vec<(String, String)>>) -> String {
    if wrappers.is_empty() {
        return xml;
    }
    let opts = roxmltree::ParsingOptions { allow_dtd: true, nodes_limit: 4_000_000 };
    let Ok(doc) = roxmltree::Document::parse_with_options(&xml, opts) else { return strip_attr(&xml, WRAP) };
    let mut members: BTreeMap<&str, Vec<roxmltree::Node>> = BTreeMap::new();
    for n in doc.descendants().filter(|n| n.attribute(WRAP).is_some()) {
        members.entry(n.attribute(WRAP).unwrap_or("")).or_default().push(n)
    }
    let mut edits: Vec<(usize, usize, String)> = vec![];
    for (id, list) in members {
        let one_parent = list.iter().all(|n| n.parent_element().map(|p| p.id()) == list[0].parent_element().map(|p| p.id()));
        let text = |n: &roxmltree::Node| strip_attr(&xml[n.range()], WRAP);
        let Some(attrs) = wrappers.get(id).filter(|_| one_parent) else {
            for n in &list {
                edits.push((n.range().start, n.range().end, text(n)))
            }
            continue;
        };
        let z = list.iter().filter_map(|n| n.attribute("Z")?.parse::<i64>().ok()).min();
        let mut open = format!(r#"<fragment id="{id}""#);
        if let Some(z) = z {
            open += &format!(r#" Z="{z}""#)
        }
        for (k, v) in attrs {
            open += &format!(r#" {k}="{}""#, escape(v))
        }
        open += ">";
        let body: String = list.iter().map(text).collect();
        edits.push((list[0].range().start, list[0].range().end, format!("{open}{body}</fragment>")));
        for n in &list[1..] {
            edits.push((n.range().start, n.range().end, String::new()))
        }
    }
    edits.sort_by_key(|e| e.0);
    let mut out = String::with_capacity(xml.len() + 256);
    let mut at = 0;
    for (s, e, r) in edits {
        if s < at {
            continue;
        }
        out += &xml[at..s];
        out += &r;
        at = e
    }
    out += &xml[at..];
    out
}

/// `xml` without attribute `name` (every occurrence).
fn strip_attr(xml: &str, name: &str) -> String {
    let mut out = xml.to_string();
    let pat = format!(" {name}=\"");
    while let Some(s) = out.find(&pat) {
        let Some(e) = out[s + pat.len()..].find('"') else { break };
        out.replace_range(s..s + pat.len() + e + 1, "");
    }
    out
}

/// Whether element `n` is a node or bond of a page fragment.
fn els_in_fragment(n: roxmltree::Node) -> bool {
    matches!(n.tag_name().name(), "n" | "b") && n.parent_element().is_some_and(|f| f.has_tag_name("fragment"))
}

/// A node or bond drawn or changed in Bondpaper whose stereo display
/// follows Bondpaper's view (no flag of its own) is written with the flag
/// off when the original document shows stereochemistry by default (the
/// root's `ShowAtomStereo`/`ShowBondStereo`, which the resave keeps):
/// otherwise ChemDraw would show descriptors Bondpaper does not (R9 review).
fn stereo_off(attrs: &mut Vec<(String, String)>, name: &str, d: &Doc) {
    let key = match name {
        "n" => "ShowAtomStereo",
        "b" => "ShowBondStereo",
        _ => return,
    };
    let on = d.source.as_ref().and_then(|s| attr(&s.root, key)).is_some_and(|v| v == "yes");
    if on && !attrs.iter().any(|a| a.0 == key) {
        attrs.push((key.into(), "no".into()))
    }
}

/// Bonds of the fragment that name node `n` as an end.
fn degree_of(n: roxmltree::Node) -> usize {
    let Some(id) = n.attribute("id") else { return 0 };
    n.parent().map_or(0, |f| f.children().filter(|b| b.has_tag_name("b") && (b.attribute("B") == Some(id) || b.attribute("E") == Some(id))).count())
}

/// Whether kept attribute `k` of an edited element `n` (tag `name`, kept
/// set `set`, attributes written so far `attrs`) no longer holds (R10-5):
///
/// - ChemDraw's warnings, and the stereo descriptors of an edited atom or
///   bond (of a double bond also when only an end atom was relabelled);
/// - an atom's geometry and bond ordering once it has a bond more or less;
/// - an atom's external connection, attachments and generic list once its
///   node type is another.
///
/// Everything else (clean-up flags, residue ids, label sizes …) stays.
fn invalidated(name: &str, k: &str, set: &[(String, String)], n: roxmltree::Node, attrs: &[(String, String)], own: bool) -> bool {
    match (name, k) {
        (_, "Warning") => true,
        ("n", "AS") => true,
        ("n", "Geometry" | "BondOrdering") => attr(set, "@deg") != Some(degree_of(n).to_string().as_str()),
        ("n", "ExternalConnectionType" | "ExternalConnectionNum" | "Attachments" | "GenericList") => {
            let ty = |v: Option<&str>| v.filter(|t| *t != "Element").map(String::from);
            ty(attr(set, "@o:NodeType")) != ty(attr(attrs, "NodeType"))
        }
        ("b", "BS") => !own || attr(attrs, "Order").is_some_and(|o| o.trim() == "2"),
        _ => false,
    }
}

/// End of element `n`'s start tag: the index of its `>` and whether it
/// closes the element (`/>`).
fn tag_end(xml: &str, n: roxmltree::Node) -> (usize, bool) {
    let bytes = xml.as_bytes();
    let mut i = n.attributes().map(|a| a.range().end).max().unwrap_or(n.range().start);
    let mut quote = false;
    while i < bytes.len() {
        match bytes[i] {
            b'"' => quote = !quote,
            b'>' if !quote => break,
            _ => {}
        }
        i += 1
    }
    (i, i > 0 && bytes[i - 1] == b'/')
}

/// Replaces element `n`'s start tag by `<name attrs>`, inserting `inner`
/// as its first child, and renames its end tag.
fn rewrite_tag(xml: &str, n: roxmltree::Node, name: &str, attrs: &[(String, String)], inner: Option<&str>, edits: &mut Vec<(usize, usize, String)>) {
    let start = n.range().start;
    let (gt, closed) = tag_end(xml, n);
    let mut text = format!("<{name}");
    for (k, v) in attrs {
        text += &format!(r#" {k}="{}""#, escape(v))
    }
    match (closed, inner) {
        (true, Some(x)) => text += &format!(">{x}</{name}>"),
        (true, None) => text += "/>",
        (false, x) => {
            text += ">";
            text += x.unwrap_or("");
            let old = n.tag_name().name();
            if old != name {
                let end = n.range().end;
                let close = format!("</{old}>");
                if xml[..end].ends_with(&close) {
                    edits.push((end - close.len(), end, format!("</{name}>")))
                }
            }
        }
    }
    edits.push((start, gt + 1, text))
}

/// Positions of the bonded neighbours of node `n` (in its fragment)
/// relative to `at`, sorted, as text (hundredths of a point).
/// (Each named by `name` of its id: the original's id, so that a mirror
/// image, which puts other neighbours where these were, does not pass for
/// the same, review.)
fn near_text(n: roxmltree::Node, at: V, name: &dyn Fn(&str) -> String) -> String {
    let id = n.attribute("id").unwrap_or("");
    let Some(frag) = n.parent_element() else { return String::new() };
    let near: Vec<&str> = frag
        .children()
        .filter(|b| b.has_tag_name("b"))
        .filter_map(|b| match (b.attribute("B"), b.attribute("E")) {
            (Some(a), Some(e)) if a == id => Some(e),
            (Some(a), Some(e)) if e == id => Some(a),
            _ => None,
        })
        .collect();
    places(frag, &near, at, name)
}

/// Positions of the nodes `ids` of fragment `frag` relative to `at`, with
/// their names, sorted, as text (hundredths of a point).
fn places(frag: roxmltree::Node, ids: &[&str], at: V, name: &dyn Fn(&str) -> String) -> String {
    let mut near: Vec<(i64, i64, String)> = ids
        .iter()
        .filter_map(|&o| frag.children().find(|c| c.has_tag_name("n") && c.attribute("id") == Some(o))?.attribute("p").and_then(point).map(|q| (o, q)))
        .map(|(o, q)| (((q.x - at.x) * 100.).round() as i64, ((q.y - at.y) * 100.).round() as i64, name(o)))
        .collect();
    near.sort_unstable();
    near.iter().map(|(x, y, o)| format!("{x},{y},{o}")).collect::<Vec<_>>().join(" ")
}

/// Where bond `b`'s ends and their other neighbours are, relative to the
/// bond's middle (see [`places`]).
fn env_text(b: roxmltree::Node, name: &dyn Fn(&str) -> String) -> Option<String> {
    let (s, e) = (b.attribute("B")?, b.attribute("E")?);
    let frag = b.parent_element()?;
    let at = |id: &str| frag.children().find(|c| c.has_tag_name("n") && c.attribute("id") == Some(id))?.attribute("p").and_then(point);
    let mid = (at(s)? + at(e)?) * 0.5;
    let mut ids = vec![s, e];
    for o in frag.children().filter(|o| o.has_tag_name("b") && o != &b) {
        if let (Some(x), Some(y)) = (o.attribute("B"), o.attribute("E")) {
            for (p, q) in [(x, y), (y, x)] {
                if (p == s || p == e) && !ids.contains(&q) {
                    ids.push(q)
                }
            }
        }
    }
    Some(places(frag, &ids, mid, name))
}

/// Two [`places`] lists that agree within 0.05 pt, with the same names
/// where both have them.
fn same_near(a: &str, b: &str) -> bool {
    let list = |s: &str| -> Vec<(i64, i64, Option<String>)> {
        s.split_whitespace()
            .filter_map(|p| {
                let mut f = p.split(',');
                Some((f.next()?.parse().ok()?, f.next()?.parse().ok()?, f.next().map(String::from)))
            })
            .collect()
    };
    let (mut a, mut b) = (list(a), list(b));
    a.sort_by_key(|p| (p.0, p.1));
    b.sort_by_key(|p| (p.0, p.1));
    a.len() == b.len() && a.iter().zip(&b).all(|(p, q)| (p.0 - q.0).abs() <= 5 && (p.1 - q.1).abs() <= 5 && (p.2.is_none() || q.2.is_none() || p.2 == q.2))
}

/// The kept expanded structure `x` of label node `n` (written now at its
/// `p`), moved by as much as the label moved since it was read from `at`.
/// (`finish` uses it only while its bonded neighbours are still where they
/// were around it, `@near`, and it was not mirrored: otherwise ChemDraw's
/// expansion would point the wrong way or be the other enantiomer.)
/// `None` when it cannot be read.
fn inner_at(x: &str, at: Option<&str>, n: roxmltree::Node) -> Option<String> {
    let (Some(was), Some(now)) = (at.and_then(point), n.attribute("p").and_then(point)) else {
        // Kept before positions were recorded, or without one: as kept.
        return Some(x.to_string());
    };
    shift_xml(x, now - was)
}

/// Kept XML `x` with every position in it moved by `shift`.
fn shift_xml(x: &str, shift: V) -> Option<String> {
    let moved = shift.length() > 0.005;
    let opts = roxmltree::ParsingOptions { allow_dtd: true, nodes_limit: 1_000_000 };
    let wrapped = format!("<w>{x}</w>");
    let doc = roxmltree::Document::parse_with_options(&wrapped, opts).ok()?;
    if !moved {
        return Some(x.to_string());
    }
    let num = crate::cdxml_doc::num;
    let shifted = |v: &str, pairs: bool| -> Option<String> {
        let xs: Vec<f32> = v.split_whitespace().map(|t| t.parse().ok()).collect::<Option<_>>()?;
        Some(
            xs.iter()
                .enumerate()
                .map(|(i, &c)| {
                    let k = if pairs { i % 2 } else { i };
                    num(c + if k == 0 { shift.x } else if k == 1 { shift.y } else { 0. })
                })
                .collect::<Vec<_>>()
                .join(" "),
        )
    };
    // Every position in the structure, moved.
    let mut edits: Vec<(std::ops::Range<usize>, String)> = vec![];
    for e in doc.descendants().filter(|e| e.is_element()) {
        for a in e.attributes() {
            let v = match a.name() {
                "p" | "xyz" | "Center3D" | "MajorAxisEnd3D" | "MinorAxisEnd3D" | "Head3D" | "Tail3D" => shifted(a.value(), false),
                "BoundingBox" | "CurvePoints" => shifted(a.value(), true),
                _ => continue,
            };
            edits.push((a.range_value(), escape(&v?)))
        }
    }
    edits.sort_by_key(|e| e.0.start);
    let mut out = String::new();
    let mut at = 0;
    for (r, v) in edits {
        out += &wrapped[at..r.start];
        out += &v;
        at = r.end
    }
    out += &wrapped[at..];
    Some(out["<w>".len()..out.len() - "</w>".len()].to_string())
}

/// How far bond `n` moved as a whole since it was read (its kept `@ends`
/// against where its nodes are written now, `at`); `None` when it was
/// turned or stretched.
fn bond_shift(set: &[(String, String)], n: roxmltree::Node, at: &HashMap<&str, V>) -> Option<V> {
    let v: Vec<f32> = attr(set, "@ends")?.split_whitespace().filter_map(|x| x.parse().ok()).collect();
    let [bx, by, ex, ey] = v[..] else { return None };
    let (b, e) = (vec2(bx, by), vec2(ex, ey));
    let (p, q) = (*at.get(n.attribute("B")?)?, *at.get(n.attribute("E")?)?);
    // Either way round (a wedge's bond may be written reversed).
    for (x, y) in [(p, q), (q, p)] {
        let (s, t) = (x - b, y - e);
        if (s - t).length() < 0.01 {
            return Some(s);
        }
    }
    None
}

/// A kept `<scheme>` (see `Source::schemes`) with this file's ids, and the
/// ids of the arrows its steps name; `None` when an object it names is not
/// written or one of its arrows changed.
fn scheme_text(x: &str, renumber: &HashMap<String, Option<String>>, changed: &std::collections::HashSet<&str>, next: &mut u64) -> Option<(String, Vec<String>)> {
    let opts = roxmltree::ParsingOptions { allow_dtd: true, nodes_limit: 1_000_000 };
    let doc = roxmltree::Document::parse_with_options(x, opts).ok()?;
    let mut out = format!(r#"<scheme id="{next}">"#);
    *next += 1;
    let mut arrows = vec![];
    for st in doc.root_element().children().filter(|c| c.has_tag_name("step")) {
        let mut text = format!(r#"<step id="{next}""#);
        *next += 1;
        for a in st.attributes() {
            let ids = a.value().split_whitespace().collect::<Vec<_>>();
            if ids.is_empty() {
                continue;
            }
            if a.name() == "ReactionStepArrows" && ids.iter().any(|i| changed.contains(i)) {
                return None;
            }
            let v = renumber_list(a.value(), renumber)?;
            if a.name() == "ReactionStepArrows" {
                arrows.extend(v.split_whitespace().map(String::from))
            }
            text += &format!(r#" {}="{}""#, a.name(), escape(&v))
        }
        out += &text;
        out += "/>"
    }
    out += "</scheme>";
    Some((out, arrows))
}

/// The expanded structure of a label as ChemDraw wrote it, with fresh ids
/// from `next` (references inside it follow), label fonts and colours set
/// to the defaults of the new file.
fn renumber_inner(x: &str, next: &mut u64) -> String {
    let opts = roxmltree::ParsingOptions { allow_dtd: true, nodes_limit: 1_000_000 };
    // One or more fragments, under a wrapper.
    let wrapped = format!("<w>{x}</w>");
    let Ok(doc) = roxmltree::Document::parse_with_options(&wrapped, opts) else { return String::new() };
    let mut ids: HashMap<String, String> = HashMap::new();
    for n in doc.descendants().filter(|n| n.is_element()) {
        if let Some(id) = n.attribute("id") {
            ids.insert(id.to_string(), next.to_string());
            *next += 1
        }
    }
    fn write(n: roxmltree::Node, ids: &HashMap<String, String>, out: &mut String) {
        if n.is_text() {
            *out += &escape(n.text().unwrap_or(""));
            return;
        }
        if !n.is_element() {
            return;
        }
        let tag = n.tag_name().name();
        *out += &format!("<{tag}");
        for a in n.attributes() {
            let k = a.name();
            let v = if k == "id" || k == "B" || k == "E" || k == "object" || ID_REFS.contains(&k) {
                let mapped: Option<Vec<String>> = a.value().split_whitespace().map(|x| if x == "0" { Some("0".into()) } else { ids.get(x).cloned() }).collect();
                match mapped {
                    Some(m) => m.join(" "),
                    None => continue,
                }
            } else if tag == "s" && k == "font" {
                // A font kept by name (R11-0); otherwise Arial.
                if crate::kept_fonts::writable(a.value()) { a.value().to_string() } else { "3".into() }
            } else if (k == "LabelFont" || k == "CaptionFont") && crate::kept_fonts::writable(a.value()) {
                a.value().to_string()
            } else if (k == "color" || k == "bgcolor" || k == "highlightColor") && crate::fidelity::writable_colour(a.value()) {
                // (Kept as RGB, indexed when the file is finished, R11-4.)
                a.value().to_string()
            } else if k == "color" || k == "bgcolor" || k == "highlightColor" || k == "LabelFont" || k == "CaptionFont" {
                continue;
            } else {
                a.value().to_string()
            };
            *out += &format!(r#" {k}="{}""#, escape(&v))
        }
        *out += ">";
        for c in n.children() {
            write(c, ids, out)
        }
        *out += &format!("</{tag}>");
    }
    let mut out = String::new();
    for c in doc.root_element().children() {
        write(c, &ids, &mut out)
    }
    out
}

/// The text without the writer's private markers (when it cannot be parsed).
fn strip_markers(xml: &str) -> String {
    let mut out = xml.to_string();
    for name in [" BondpaperKeep=\"", " BondpaperLayer=\"", " BondpaperZ=\"", " BondpaperGeo=\"", " BondpaperSig=\"", " BondpaperStack=\"", " BondpaperOwn=\""] {
        while let Some(s) = out.find(name) {
            let Some(e) = out[s + name.len()..].find('"') else { break };
            out.replace_range(s..s + name.len() + e + 1, "");
        }
    }
    out
}

/// Serde helper: no kept set.
pub fn no_keep(h: &u64) -> bool {
    *h == 0
}

/// Extra attributes of atom `j`'s `<n>`: Display Warnings off (ChemDraw
/// `IgnoreWarnings`) and the keep marker.
pub fn node_extra(d: &Doc, j: usize) -> String {
    let a = &d.atoms[j];
    let mut s = String::new();
    if a.warn_off {
        s += r#" IgnoreWarnings="yes""#
    }
    s + &keep_marker(d, a.keep) + &sig_marker(d, a.keep, || atom_sig(d, j))
}

/// ` BondpaperSig` with the current state of an atom or bond whose set
/// holds the state it was read in.
fn sig_marker(d: &Doc, h: u64, sig: impl Fn() -> u64) -> String {
    let signed = d.source.as_ref().and_then(|s| s.sets.get(&h)).is_some_and(|set| set.iter().any(|a| a.0 == "@sig"));
    if signed {
        format!(r#" BondpaperSig="{}""#, sig())
    } else {
        String::new()
    }
}

/// Extra attributes of bond `i`'s `<b>`: the keep marker, or for a bond
/// without kept attributes between two atoms with warnings off, ChemDraw's
/// switch for the bond's own warnings.
pub fn bond_extra(d: &Doc, i: usize) -> String {
    let m = keep_marker(d, d.meta(i).keep);
    if !m.is_empty() {
        let own = d.source.as_ref().and_then(|s| s.sets.get(&d.meta(i).keep)).is_some_and(|set| set.iter().any(|a| a.0 == "@own"));
        let own = if own { format!(r#" BondpaperOwn="{}""#, bond_own_sig(d, i)) } else { String::new() };
        return m + &sig_marker(d, d.meta(i).keep, || bond_sig(d, i)) + &own;
    }
    let crate::model::Bond(a, b, _) = d.bonds[i];
    if d.atoms[a].warn_off && d.atoms[b].warn_off {
        r#" IgnoreWarnings="yes""#.into()
    } else {
        String::new()
    }
}

/// The document's label and caption font names kept from ChemDraw.
pub fn doc_fonts(d: &Doc) -> (Option<String>, Option<String>) {
    match &d.source {
        Some(s) => (s.label_font.clone(), s.caption_font.clone()),
        None => (None, None),
    }
}

/// A list of original ids in this file's ids; `None` when one is gone.
fn renumber_list(v: &str, renumber: &HashMap<String, Option<String>>) -> Option<String> {
    let ids: Option<Vec<String>> = v.split_whitespace().map(|x| if x == "0" { Some("0".to_string()) } else { renumber.get(x).cloned().flatten() }).collect();
    ids.filter(|i| !i.is_empty()).map(|i| i.join(" "))
}

/// Atoms of the fragment written for atom `i`: its connected part, and the
/// other unwritten parts that were one fragment in the ChemDraw file.
pub fn fragment_atoms(d: &Doc, i: usize, seen: &[bool]) -> Vec<usize> {
    let mut group = d.component(i);
    let h = fragment_handle(d, i);
    if h == 0 {
        return group;
    }
    let mut taken: std::collections::HashSet<usize> = group.iter().copied().collect();
    // Only parts in the same groups (a fragment cannot straddle a group),
    // and not a pasted copy of a part already taken (the same original
    // atoms twice) (R9 review).
    let groups_of = |x: usize| -> Vec<bool> { d.groups.iter().map(|g| g.has(crate::groups::Kind::Atom, x)).collect() };
    let mine = groups_of(i);
    let mut originals: std::collections::HashSet<u64> = group.iter().map(|&k| d.atoms[k].keep).filter(|&h| h != 0).collect();
    for (j, &done) in seen.iter().enumerate().skip(i + 1) {
        if !done && !taken.contains(&j) && fragment_handle(d, j) == h {
            let part = d.component(j);
            if part.iter().any(|&k| taken.contains(&k) || groups_of(k) != mine || d.atoms[k].keep != 0 && originals.contains(&d.atoms[k].keep)) {
                continue;
            }
            for k in part {
                originals.insert(d.atoms[k].keep);
                taken.insert(k);
                group.push(k)
            }
        }
    }
    group
}

/// The kept set of two original shapes Bondpaper reads as one (a bracket
/// pair): the first's, naming the second as `@pair`.
pub fn pair(d: &mut Doc, first: u64, second: u64) -> u64 {
    let Some(src) = d.source.as_mut() else { return 0 };
    let (Some(a), true) = (src.sets.get(&first).cloned(), src.sets.contains_key(&second)) else { return 0 };
    let mut set = a;
    set.push(("@pair".into(), second.to_string()));
    intern(src, set)
}

/// True for attributes that hold object ids.
#[cfg(test)]
pub fn is_id_ref(name: &str) -> bool {
    ID_REFS.contains(&name)
}
