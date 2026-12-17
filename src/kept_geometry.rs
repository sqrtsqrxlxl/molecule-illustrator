//! ChemDraw's derived geometry kept while an object is unchanged (R12-3,
//! N3).
//!
//! Some attributes ChemDraw writes are worked out from the rest of the
//! object: a gel plate's `BoundingBox` (which takes in its scale labels),
//! a plasmid region's `BoundingBox` (with ChemDraw's allowance for the
//! arrowhead) and the region's own `MajorAxisEnd3D`/`MinorAxisEnd3D`.
//! Bondpaper's own values for them are close but not ChemDraw's. So the
//! values as read are kept, relative to the object's anchor (the gel's
//! corner, the map's centre), with a fingerprint of the object at that
//! time: while the fingerprint is the same the object has only been moved,
//! and the kept values are written back moved with it. Any other edit
//! changes the fingerprint, and Bondpaper's own values are written (or, for
//! the gel plate, none: ChemDraw works its bounds out).
use emath::Vec2 as V;
use serde::{Deserialize, Serialize};

/// A `BoundingBox` as read: its corners relative to the anchor (drawing
/// units) and the fingerprint of the object when read.
#[derive(Clone, Copy, Debug, Default, PartialEq, Serialize, Deserialize)]
#[serde(default)]
pub struct KeptBox {
    pub sig: u64,
    pub lo: V,
    pub hi: V,
}

/// A plasmid region's geometry as read, relative to the map's centre.
#[derive(Clone, Copy, Debug, Default, PartialEq, Serialize, Deserialize)]
#[serde(default)]
pub struct RegionGeo {
    pub sig: u64,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub bbox: Option<[V; 2]>,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub major: Option<V>,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub minor: Option<V>,
}

/// Values beyond this are not kept (hand-edited files).
const LIMIT: f32 = 1e6;

fn ok(v: V) -> bool {
    v.is_finite() && v.abs().max_elem() < LIMIT
}

impl KeptBox {
    pub fn valid(&self) -> bool {
        ok(self.lo) && ok(self.hi)
    }
}
impl RegionGeo {
    pub fn valid(&self) -> bool {
        self.bbox.is_none_or(|b| ok(b[0]) && ok(b[1])) && self.major.is_none_or(ok) && self.minor.is_none_or(ok)
    }
}

fn numbers(n: roxmltree::Node, k: &str) -> Option<Vec<f32>> {
    let v: Vec<f32> = n.attribute(k)?.split_whitespace().map(|x| x.parse().ok()).collect::<Option<_>>()?;
    v.iter().all(|x| x.is_finite()).then_some(v)
}

/// A `BoundingBox` of `n` in drawing units relative to `anchor`.
pub fn read_box(n: roxmltree::Node, scale: f32, anchor: V) -> Option<[V; 2]> {
    let b = numbers(n, "BoundingBox").filter(|b| b.len() == 4)?;
    let (a, c) = (V::new(b[0], b[1]) * scale - anchor, V::new(b[2], b[3]) * scale - anchor);
    (ok(a) && ok(c)).then_some([a, c])
}

/// A 3D point attribute (`x y z`) of `n` in drawing units relative to
/// `anchor` (its z must be 0: the map is flat).
pub fn read_point(n: roxmltree::Node, k: &str, scale: f32, anchor: V) -> Option<V> {
    let v = numbers(n, k).filter(|v| v.len() == 3 && v[2] == 0.)?;
    let p = V::new(v[0], v[1]) * scale - anchor;
    ok(p).then_some(p)
}

/// `"x0 y0 x1 y1"` of a kept box placed at `anchor`, through `at`.
pub fn box_text(b: [V; 2], anchor: V, at: &dyn Fn(V) -> V) -> String {
    let (p, q) = (at(anchor + b[0]), at(anchor + b[1]));
    let num = crate::cdxml_doc::num;
    format!("{} {} {} {}", num(p.x.min(q.x)), num(p.y.min(q.y)), num(p.x.max(q.x)), num(p.y.max(q.y)))
}

/// `"x y 0"` of a kept point placed at `anchor`, through `at`.
pub fn point_text(v: V, anchor: V, at: &dyn Fn(V) -> V) -> String {
    let p = at(anchor + v);
    format!("{} {} 0", crate::cdxml_doc::num(p.x), crate::cdxml_doc::num(p.y))
}

// ------------------------------------------------------------ gel plates

/// Fingerprint of a gel up to where it is: everything but its corner, the
/// kept box and its colours (the plate's band colour, each band's own
/// colour and plate transparency change no bounds; R12-0).
pub fn gel_sig(g: &crate::gel::Gel) -> u64 {
    let mut c = g.clone();
    c.p = V::ZERO;
    c.chemdraw_bounds = None;
    c.band_color = [0; 3];
    c.transparent = false;
    for b in c.lanes.iter_mut().flat_map(|l| l.bands.iter_mut()) {
        b.color = None
    }
    crate::resave::geo_hash(&c)
}

/// Keeps the plate's `BoundingBox` of `n` for the gel just read from it.
pub fn read_gel(n: roxmltree::Node, scale: f32, g: &mut crate::gel::Gel) {
    g.chemdraw_bounds = None;
    if let Some([lo, hi]) = read_box(n, scale, g.p) {
        g.chemdraw_bounds = Some(KeptBox { sig: gel_sig(g), lo, hi })
    }
}

/// ` BoundingBox=".."` of an unchanged gel read from ChemDraw, else empty.
pub fn gel_attr(g: &crate::gel::Gel, at: &dyn Fn(V) -> V) -> String {
    match g.chemdraw_bounds {
        Some(b) if b.sig == gel_sig(g) => format!(r#" BoundingBox="{}""#, box_text([b.lo, b.hi], g.p, at)),
        _ => String::new(),
    }
}

// ------------------------------------------------------------ plasmid regions

/// Fingerprint of a region's shape in its map's frame: its angles,
/// arrowheads and sizes, and the ring's radius vectors (not its colour or
/// fill, which do not move its bounds).
pub fn region_sig(f: &crate::figures::Figure, r: &crate::plasmid::Region) -> u64 {
    let shape = (r.start, r.sweep, r.head, r.tail, r.shaft, r.head_len, r.head_width, r.offset, r.width);
    // (The radius vectors to a thousandth of a unit: moving the map
    // recomputes them with rounding noise.)
    let q = |v: V| ((v.x * 1000.).round() as i64, (v.y * 1000.).round() as i64);
    crate::resave::geo_hash(&(shape, q(f.x), q(f.y)))
}

/// Keeps the derived geometry of region element `g` for region `r` of the
/// map figure `f` just read.
pub fn read_region(g: roxmltree::Node, scale: f32, f: &crate::figures::Figure, r: &mut crate::plasmid::Region) {
    r.chemdraw_geo = None;
    let geo = RegionGeo {
        sig: 0,
        bbox: read_box(g, scale, f.center),
        major: read_point(g, "MajorAxisEnd3D", scale, f.center),
        minor: read_point(g, "MinorAxisEnd3D", scale, f.center),
    };
    if geo.bbox.is_some() || geo.major.is_some() || geo.minor.is_some() {
        r.chemdraw_geo = Some(RegionGeo { sig: region_sig(f, r), ..geo })
    }
}

/// The kept geometry of region `r` while it is unchanged.
pub fn region_geo(f: &crate::figures::Figure, r: &crate::plasmid::Region) -> Option<RegionGeo> {
    r.chemdraw_geo.filter(|g| g.sig == region_sig(f, r))
}
