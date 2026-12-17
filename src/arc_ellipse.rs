//! Elliptical arc arrows (R9-V, backlog9 V2).
//!
//! ChemDraw stores a curved arrow as a sweep (`AngularSize`) about
//! `Center3D` on the ellipse whose semi-axes end at `MajorAxisEnd3D` and
//! `MinorAxisEnd3D`; the sweep is the ellipse's parametric angle. Bondpaper
//! derives a curved arrow from its two ends and the sweep, which gives a
//! circle. An arrow read with unequal axes keeps their ratio and direction
//! here ([`Ellipse`] on `arrows::Style`): the arc is the circular arc of the
//! same sweep in the frame where the ellipse is a circle, mapped back. It
//! follows the ends when they move and is drawn the same way on screen and
//! in every exporter, because they all draw `Shaft::path`.
use crate::arrows::Shaft;
use emath::{vec2, Rot2, Vec2 as V};
use serde::{Deserialize, Serialize};

/// Shape of an elliptical arc: the second semi-axis as a fraction of the
/// first, and the first axis's direction in radians (y down).
#[derive(Clone, Copy, Debug, PartialEq, Serialize, Deserialize)]
pub struct Ellipse {
    pub ratio: f32,
    pub angle: f32,
}
impl Ellipse {
    pub fn valid(&self) -> bool {
        self.ratio.is_finite() && (0.01..=100.).contains(&self.ratio) && self.angle.is_finite() && self.angle.abs() <= 7.
    }
    /// From the ellipse frame (where the arc is circular) to the page.
    fn to_page(self, origin: V, q: V) -> V {
        origin + Rot2::from_angle(self.angle) * vec2(q.x, q.y * self.ratio)
    }
    fn to_circle(self, origin: V, p: V) -> V {
        let r = Rot2::from_angle(-self.angle) * (p - origin);
        vec2(r.x, r.y / self.ratio)
    }
}

fn point(n: roxmltree::Node, k: &str) -> Option<V> {
    let mut it = n.attribute(k)?.split_whitespace().map(|v| v.parse::<f32>().ok());
    let p = vec2(it.next()??, it.next()??);
    (p.x.is_finite() && p.y.is_finite()).then_some(p)
}

/// The ellipse of a ChemDraw arc arrow, when its two semi-axes differ by
/// more than 1 %. Lengths and directions are unit-free, so the file's
/// points need no scaling.
pub fn read(n: roxmltree::Node) -> Option<Ellipse> {
    let c = point(n, "Center3D")?;
    let major = point(n, "MajorAxisEnd3D")? - c;
    let minor = point(n, "MinorAxisEnd3D")? - c;
    let (a, b) = (major.length(), minor.length());
    if !(a > 1e-3 && b > 1e-3) || (b / a - 1.).abs() < 0.01 {
        return None;
    }
    let e = Ellipse { ratio: b / a, angle: major.y.atan2(major.x) };
    e.valid().then_some(e)
}

/// The arrow with its ends in the ellipse frame and no ellipse: a circular
/// arc there.
fn in_circle(s: &Shaft, e: Ellipse) -> Shaft {
    let mut c = s.clone();
    c.0 = e.to_circle(s.0, s.0);
    c.1 = e.to_circle(s.0, s.1);
    c.5.ellipse = None;
    c
}

/// Points of an elliptical arc arrow's path, from the tail to the head.
pub fn path(s: &Shaft, e: Ellipse) -> Vec<V> {
    let mut pts: Vec<V> = in_circle(s, e).path().into_iter().map(|q| e.to_page(s.0, q)).collect();
    // Exact ends, free of rounding.
    if let Some(first) = pts.first_mut() {
        *first = s.0
    }
    if let Some(last) = pts.last_mut() {
        *last = s.1
    }
    pts
}

/// `Center3D`, `MajorAxisEnd3D` and `MinorAxisEnd3D` of an elliptical arc,
/// in drawing units.
pub fn axes(s: &Shaft, e: Ellipse) -> (V, V, V) {
    let c = in_circle(s, e);
    let centre = c.arc_center();
    let radius = (c.0 - centre).length();
    (
        e.to_page(s.0, centre),
        e.to_page(s.0, centre + vec2(radius, 0.)),
        e.to_page(s.0, centre + vec2(0., radius)),
    )
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::model::Doc;

    /// A hand-made arc on an ellipse twice as wide as tall, centre (300, 100),
    /// semi-axes 200 and 100, from parametric 150° to 210° (y down): the
    /// tail is below the left end, the head above it.
    fn ellipse_xml() -> String {
        let c = vec2(300., 100.);
        let at = |deg: f32| c + vec2(200. * deg.to_radians().cos(), 100. * deg.to_radians().sin());
        let (t, h) = (at(150.), at(210.));
        format!(
            r#"<CDXML BondLength="14.4"><page id="1"><arrow id="2" ArrowheadHead="Full" ArrowheadType="Solid" AngularSize="-60" Tail3D="{} {} 0" Head3D="{} {} 0" Center3D="300 100 0" MajorAxisEnd3D="500 100 0" MinorAxisEnd3D="300 200 0"/></page></CDXML>"#,
            t.x, t.y, h.x, h.y
        )
    }

    #[test]
    fn an_elliptical_arc_follows_its_ellipse() {
        let d = Doc::parse(&ellipse_xml(), "cdxml").unwrap();
        let a = &d.arrows[0];
        let e = a.5.ellipse.expect("ellipse kept");
        assert!((e.ratio - 0.5).abs() < 1e-4 && e.angle.abs() < 1e-4, "{e:?}");
        let k = d.style.scale;
        let c = vec2(300., 100.) / k;
        // Every point of the drawn path lies on the ellipse ...
        let path = a.path();
        for p in &path {
            let q = *p - c;
            let v = (q.x / (200. / k)).powi(2) + (q.y / (100. / k)).powi(2);
            assert!((v - 1.).abs() < 0.01, "{p:?} {v}");
        }
        // ... and it bulges to the left end of the ellipse (x = 100), much
        // further out than the circular arc through the same ends would.
        let leftmost = path.iter().map(|p| p.x * k).fold(f32::INFINITY, f32::min);
        assert!((leftmost - 100.).abs() < 1., "{leftmost}");
        let mut circle = a.clone();
        circle.5.ellipse = None;
        let circ_left = circle.path().iter().map(|p| p.x * k).fold(f32::INFINITY, f32::min);
        assert!(circ_left > leftmost + 10., "{circ_left} vs {leftmost}");
        // The exporters draw the same path: the marks reach the ellipse's
        // left end.
        let marks = d.base_marks(false);
        let reach = marks
            .iter()
            .filter_map(|m| match m {
                crate::render::Mark::Line(a, b) => Some(a.x.min(b.x) * k),
                _ => None,
            })
            .fold(f32::INFINITY, f32::min);
        assert!((reach - 100.).abs() < 2., "{reach}");
    }

    #[test]
    fn an_elliptical_arc_survives_cdxml_and_bond_round_trips() {
        let d = Doc::parse(&ellipse_xml(), "cdxml").unwrap();
        let out = d.cdxml();
        let tree = roxmltree::Document::parse(&out).unwrap();
        let n = tree.descendants().find(|n| n.has_tag_name("arrow")).unwrap();
        // The writer may move the whole drawing: compare with the centre.
        let c = point(n, "Center3D").unwrap();
        let tail = point(n, "Tail3D").unwrap();
        let t0 = vec2(300. + 200. * 150f32.to_radians().cos(), 100. + 100. * 150f32.to_radians().sin());
        for (k, want) in [("MajorAxisEnd3D", vec2(200., 0.)), ("MinorAxisEnd3D", vec2(0., 100.))] {
            let got = point(n, k).unwrap() - c;
            assert!((got - want).length() < 0.05, "{k} {got:?}");
        }
        assert!(((tail - c) - (t0 - vec2(300., 100.))).length() < 0.05, "{tail:?} {c:?}");
        let again = Doc::parse(&out, "cdxml").unwrap();
        let (p, q) = (d.arrows[0].path(), again.arrows[0].path());
        assert_eq!(p.len(), q.len());
        for (a, b) in p.iter().zip(&q) {
            assert!(((*a - p[0]) - (*b - q[0])).length() < 0.05, "{a:?} {b:?}");
        }
        let cdx = crate::cdx::to_cdxml(&d.to_cdx().unwrap()).unwrap();
        let from_cdx = Doc::parse(&cdx, "cdxml").unwrap();
        let e = from_cdx.arrows[0].5.ellipse.expect("CDX keeps the ellipse");
        assert!((e.ratio - 0.5).abs() < 1e-3, "{e:?}");
        let json = serde_json::to_string(&d).unwrap();
        let back: Doc = serde_json::from_str(&json).unwrap();
        assert_eq!(back.arrows[0].5.ellipse, d.arrows[0].5.ellipse);
    }

    #[test]
    fn a_circular_arc_has_no_ellipse() {
        let xml = r#"<CDXML BondLength="14.4"><page id="1"><arrow id="2" ArrowheadHead="Full" ArrowheadType="Solid" AngularSize="-90" Tail3D="100 150 0" Head3D="50 100 0" Center3D="100 100 0" MajorAxisEnd3D="150 100 0" MinorAxisEnd3D="100 150 0"/></page></CDXML>"#;
        let d = Doc::parse(xml, "cdxml").unwrap();
        assert_eq!(d.arrows[0].5.ellipse, None);
        assert!(!Ellipse { ratio: f32::NAN, angle: 0. }.valid());
    }
}
