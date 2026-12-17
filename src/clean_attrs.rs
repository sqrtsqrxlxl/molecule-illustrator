//! No Bondpaper-only attributes on ChemDraw objects that do not need them
//! (R12-4).
//!
//! Bondpaper writes a private attribute (`Bondpaper…`) for a value that
//! ChemDraw's vocabulary cannot carry, so its own files read back exactly.
//! ChemDraw ignores such attributes and drops them when it saves. A
//! document that came from ChemDraw and was not edited there should not
//! gain them, so each one is written only when a reader would not work the
//! same value out from ChemDraw's own attributes:
//!
//! - Gel plates ([`gel_need`]): the plate is first written without any
//!   private attribute and read back; each value that reads back the same
//!   (lane labels shown, units, range, wells, bottom, lane names, a band's
//!   run place, size label and style) needs no private attribute.
//! - Linked captions read from ChemDraw ([`property_attrs`]): the
//!   property kind, Auto-update and decimals follow from
//!   `ChemicalPropertyType` and `ChemicalPropertyIsActive` unless they were
//!   changed.
//! - The document root ([`drop_root_markers`]): Bondpaper's own files are
//!   told apart by `BondpaperRxnAutonumberStyle`, and a resaved ChemDraw
//!   document by `BondpaperSource` beside it. A ChemDraw document whose
//!   reaction numbering and bond colouring read back the same without them
//!   is written without them, and reads back as the ChemDraw document it is.
//!
//! Necessary ones stay: a caption's fractional wrap width in CDX (ChemDraw's
//! CDX stores whole points: its own CDX of Condensation has 107 for the
//! CDXML's 106.70), and every private attribute of an object made or
//! changed in Bondpaper whose value ChemDraw cannot state.
use crate::gel::Gel;
use emath::Vec2 as V;

/// Which private attributes of a band are needed.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub struct BandNeed {
    pub t: bool,
    pub show_size: bool,
    pub style: bool,
}

/// Which private attributes of a gel plate are needed.
#[derive(Clone, Debug, Default, PartialEq, Eq)]
pub struct GelNeed {
    pub lane_labels: bool,
    pub units: bool,
    pub mass_range: bool,
    pub dist_range: bool,
    pub well: bool,
    pub bottom: bool,
    /// Per lane: its name.
    pub labels: Vec<bool>,
    /// Per lane and band.
    pub bands: Vec<Vec<BandNeed>>,
    /// Every private attribute (a gel the check could not read back).
    pub all: bool,
}
impl GelNeed {
    pub fn all() -> Self {
        Self { all: true, lane_labels: true, units: true, mass_range: true, dist_range: true, well: true, bottom: true, ..Default::default() }
    }
    pub fn label(&self, l: usize) -> bool {
        // (Missing entries: the first pass, which writes none.)
        self.all || self.labels.get(l).copied().unwrap_or(false)
    }
    pub fn band(&self, l: usize, b: usize) -> BandNeed {
        if self.all {
            return BandNeed { t: true, show_size: true, style: true };
        }
        self.bands.get(l).and_then(|v| v.get(b)).copied().unwrap_or_default()
    }
}

/// Lengths that read back within this share are the same (the reader's
/// scale comes from the file's bond length, rounded as written).
fn close(a: f32, b: f32) -> bool {
    (a - b).abs() <= 1e-4 * a.abs().max(b.abs()).max(1.)
}

/// The private attributes gel `g` needs: written without any and read
/// back, the values that differ.
pub fn gel_need(g: &Gel, k: f32, at: &dyn Fn(V) -> V, colors: &[[u8; 3]], style: crate::style::DrawingStyle) -> GelNeed {
    if !(k.is_finite() && k > 0.) {
        return GelNeed::all();
    }
    let (mut id, mut palette) = (1, colors.to_vec());
    let lean = g.write_xml(&mut id, k, at, &mut palette, style, &GelNeed::default());
    let Ok(doc) = roxmltree::Document::parse(&lean) else { return GelNeed::all() };
    let Ok(r) = Gel::from_cdxml(doc.root_element(), 1. / k, &palette) else { return GelNeed::all() };
    if r.lanes.len() != g.lanes.len() || r.lanes.iter().zip(&g.lanes).any(|(x, y)| x.bands.len() != y.bands.len()) {
        return GelNeed::all();
    }
    GelNeed {
        lane_labels: r.lane_labels != g.lane_labels,
        units: r.units != g.units,
        mass_range: r.mass_range != g.mass_range,
        dist_range: r.dist_range != g.dist_range,
        well: !close(r.well, g.well),
        bottom: !close(r.bottom, g.bottom),
        labels: r.lanes.iter().zip(&g.lanes).map(|(x, y)| x.label != y.label).collect(),
        bands: r
            .lanes
            .iter()
            .zip(&g.lanes)
            .map(|(x, y)| {
                x.bands
                    .iter()
                    .zip(&y.bands)
                    .map(|(p, q)| BandNeed { t: p.t != q.t, show_size: p.show_size != q.show_size || p.marked != q.marked, style: p.style != q.style })
                    .collect()
            })
            .collect(),
        all: false,
    }
}

// ------------------------------------------------------------ linked captions

/// How a reader takes a property without Bondpaper's attributes:
/// `ChemicalPropertyType` 1 is the name; other types keep their text.
fn derived_prop(kind: u32) -> crate::linked::Prop {
    if kind == 1 {
        crate::linked::Prop::Name
    } else {
        crate::linked::Prop::Kept
    }
}

/// Bondpaper's attributes of the `<chemicalproperty>` of link `l`, whose
/// `ChemicalPropertyType` is written as `kind` and `ChemicalPropertyIsActive`
/// as `active`; `chemdraw` when ChemDraw's basis is written for it. A
/// caption made in Bondpaper states them all; one read from ChemDraw only
/// those its ChemDraw attributes do not say.
pub fn property_attrs(l: &crate::linked::Link, chemdraw: bool, kind: u32, active: Option<bool>) -> String {
    let auto_text = if l.auto { "yes" } else { "no" };
    if !chemdraw {
        return format!(r#" BondpaperProperty="{:?}" BondpaperActive="{auto_text}" BondpaperDecimals="{}""#, l.prop, l.decimals);
    }
    let mut s = String::new();
    if l.prop != derived_prop(kind) {
        // (With it, the basis marks the caption as ChemDraw's.)
        s += &format!(r#" BondpaperProperty="{:?}" BondpaperBasis="yes""#, l.prop)
    }
    // As `cdxml_attrs` reads it: stated active, and not a kept text (the
    // property read back is `l.prop` either way).
    if l.auto != (active == Some(true) && l.prop != crate::linked::Prop::Kept) {
        s += &format!(r#" BondpaperActive="{auto_text}""#)
    }
    if l.decimals != 2 {
        s += &format!(r#" BondpaperDecimals="{}""#, l.decimals)
    }
    s
}

// ------------------------------------------------------------ document root

/// The root markers Bondpaper writes on every document.
pub const ROOT_MARKERS: [&str; 3] = ["BondpaperSource", "BondpaperRxnAutonumberStyle", "BondpaperPlainBonds"];

/// True when a resaved ChemDraw document (`attrs`, the root's final
/// attributes) reads back the same without [`ROOT_MARKERS`]: bonds drawn
/// in ChemDraw's plain colours and a reaction numbering style ChemDraw's
/// `RxnAutonumberStyle` states (or the default where it is left out).
pub fn drop_root_markers(d: &crate::model::Doc, attrs: &[(String, String)]) -> bool {
    use crate::autonumber::NumberKind;
    if d.source.is_none() || !d.display.plain_bonds {
        return false;
    }
    let get = |k: &str| attrs.iter().find(|a| a.0 == k).map(|a| a.1.as_str());
    if get("BondpaperRxnAutonumberStyle").is_none() {
        return false;
    }
    let read = match get("RxnAutonumberStyle") {
        Some("Roman") => NumberKind::Roman,
        Some("Arabic") => NumberKind::Arabic,
        Some("Alphabetic" | "Alpha") => NumberKind::Alpha,
        Some(_) => return false,
        None => crate::autonumber::NumberStyle::default().kind,
    };
    read == d.style.rxn_numbers.kind
}
