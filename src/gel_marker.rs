//! Gel band value markers as ChemDraw writes them (R10-3): a `<marker>`
//! inside the `<gepband>`, holding the value caption (`<t>`) and a short
//! leader arrow (`<arrow>`).
//!
//! Measured on the installed Human Insulin sample (11 markers):
//!
//! ```text
//! <gepband BandValue="10" ShowValue="yes" …>
//!   <marker TagType="Unknown" color="…" CaptionLineHeight="variable" Name="marker">
//!     <t p="…" BoundingBox="…" color="…" CaptionLineHeight="variable"><s …>10 kDa</s></t>
//!     <arrow BoundingBox="…" FillType="None" ArrowheadType="Solid" Head3D="…" Tail3D="…" …/>
//!   </marker>
//! </gepband>
//! ```
//!
//! The marker's children carry no `Z`; they are drawn with the plate.
//!
//! A marker read from ChemDraw belongs to its band ([`BandMarker`]): its
//! caption and arrow are kept relative to the band's centre, so they move
//! with the band and the gel, and are written back inside the band with
//! the attributes ChemDraw gave them. A band moved to a new value shows the
//! new number in its caption (the unit text after it is kept).
//!
//! A band whose size Bondpaper prints (Show Size, `Band::show_size`) is
//! written with a marker of its own in the same form, so ChemDraw shows the
//! value where Bondpaper drew it. Bondpaper reads that marker back as its
//! own label (private `BondpaperOwn` on the marker), not as a second
//! caption. A band with both keeps both.
//!
//! ChemDraw 23's CDX of Human Insulin (R12-2) also has markers on the
//! plate, before the lanes (`<gepplate><marker>…</marker><geplane>…`): 22
//! besides the 11 in the bands, copies of band markers' captions and arrows
//! with nothing tying them to a band. Bondpaper keeps them relative to the
//! plate (`Gel::plate_markers`) and writes them back there, but does not draw
//! them, since the bands' own markers already show the values.
use crate::captions::Caption;
use crate::gel::{fmt_value, Band, Gel};
use crate::render::Mark;
use emath::{vec2, Vec2 as V};
use serde::{Deserialize, Serialize};

/// Arrow points ChemDraw writes (`x y z`), kept relative to the band.
const POINTS: [&str; 5] = ["Head3D", "Tail3D", "Center3D", "MajorAxisEnd3D", "MinorAxisEnd3D"];
/// Bondpaper's own value labels: font size (drawing units) as drawn by
/// `Gel::marks`.
const OWN_SIZE: f32 = 8.;

/// A ChemDraw value marker of a band. Positions are relative to the band's
/// centre, in drawing units.
#[derive(Clone, Debug, Default, PartialEq, Serialize, Deserialize)]
#[serde(default)]
pub struct BandMarker {
    /// The value caption, `.0` relative to the band's centre.
    pub caption: Option<Caption>,
    /// The caption's `BoundingBox` as read, relative to the band's centre.
    pub bbox: Option<[V; 2]>,
    /// `<t>` attributes the caption writer does not write.
    pub t_attrs: Vec<(String, String)>,
    pub t_rgb: Option<[u8; 3]>,
    /// The band's value when read (`BandValue`).
    pub value: f32,
    /// `<marker>` attributes other than `id` and `color`.
    pub attrs: Vec<(String, String)>,
    pub rgb: Option<[u8; 3]>,
    pub arrow: Option<MarkerArrow>,
}

/// The marker's leader arrow.
#[derive(Clone, Debug, Default, PartialEq, Serialize, Deserialize)]
#[serde(default)]
pub struct MarkerArrow {
    /// `Head3D`, `Tail3D` … relative to the band's centre, with their `z`.
    pub points: Vec<(String, V, String)>,
    pub bbox: Option<[V; 2]>,
    pub attrs: Vec<(String, String)>,
    pub rgb: Option<[u8; 3]>,
}
impl MarkerArrow {
    fn point(&self, k: &str) -> Option<V> {
        self.points.iter().find(|p| p.0 == k).map(|p| p.1)
    }
}

/// True for elements inside a band's marker (read with the gel).
pub fn inside(n: roxmltree::Node) -> bool {
    n.ancestors().skip(1).any(|a| a.has_tag_name("marker") && a.parent_element().is_some_and(|p| p.has_tag_name("gepband") || p.has_tag_name("gepplate")))
}

fn floats(s: &str) -> Vec<f32> {
    s.split_whitespace().filter_map(|x| x.parse::<f32>().ok()).filter(|v| v.is_finite()).collect()
}
fn bbox_of(n: roxmltree::Node, scale: f32, c: V) -> Option<[V; 2]> {
    let v = floats(n.attribute("BoundingBox")?);
    (v.len() == 4).then(|| [vec2(v[0].min(v[2]), v[1].min(v[3])) * scale - c, vec2(v[0].max(v[2]), v[1].max(v[3])) * scale - c])
}
fn keep(n: roxmltree::Node, skip: &[&str]) -> Vec<(String, String)> {
    n.attributes()
        .filter(|a| !skip.contains(&a.name()) && !a.name().starts_with("Bondpaper") && crate::bioshapes::xml_name(a.name()))
        .take(64)
        .map(|a| (a.name().to_string(), a.value().to_string()))
        .collect()
}

/// The marker of band node `b`, whose centre is `c` (drawing units).
pub fn read(b: roxmltree::Node, c: V, scale: f32, colors: &[[u8; 3]]) -> Option<BandMarker> {
    read_marker(b.children().find(|x| x.has_tag_name("marker"))?, b, c, scale, colors)
}

fn band_value(b: roxmltree::Node) -> Option<f32> {
    b.attribute("BandValue").and_then(|v| v.trim().parse::<f32>().ok()).filter(|v| v.is_finite())
}

/// Marker `m` read for band node `b`, whose centre is `c`.
fn read_marker(m: roxmltree::Node, b: roxmltree::Node, c: V, scale: f32, colors: &[[u8; 3]]) -> Option<BandMarker> {
    // Bondpaper's own value label written as a marker.
    if m.attribute("BondpaperOwn") == Some("yes") {
        return None;
    }
    let mut out = BandMarker {
        // (Finite: a .bond file cannot hold another, review.)
        value: band_value(b).unwrap_or(0.),
        attrs: keep(m, &["id", "color", "Z"]),
        rgb: crate::chrom::read_color(m, colors),
        ..Default::default()
    };
    if let Some(t) = m.children().find(|x| x.has_tag_name("t")) {
        let p = floats(t.attribute("p").unwrap_or(""));
        if p.len() == 2 {
            if let Ok(mut cap) = Caption::from_xml(t, vec2(p[0], p[1]) * scale, scale, colors) {
                cap.0 -= c;
                out.caption = Some(cap);
                out.bbox = bbox_of(t, scale, c);
                out.t_rgb = crate::chrom::read_color(t, colors);
                out.t_attrs = keep(t, &["id", "p", "BoundingBox", "Z", "color", "Justification", "LineHeight", "InterpretChemically", "RotationAngle", "WordWrapWidth"]);
            }
        }
    }
    if let Some(a) = m.children().find(|x| x.has_tag_name("arrow")) {
        let points: Vec<(String, V, String)> = POINTS
            .iter()
            .filter_map(|&k| {
                let v = floats(a.attribute(k)?);
                (v.len() >= 2).then(|| (k.to_string(), vec2(v[0], v[1]) * scale - c, v.get(2).map_or("0".into(), |z| crate::cdxml_doc::num(*z))))
            })
            .collect();
        if points.iter().any(|p| p.0 == "Head3D") && points.iter().any(|p| p.0 == "Tail3D") {
            let mut skip = vec!["id", "BoundingBox", "Z", "color"];
            skip.extend(POINTS);
            out.arrow = Some(MarkerArrow { points, bbox: bbox_of(a, scale, c), attrs: keep(a, &skip), rgb: crate::chrom::read_color(a, colors) });
        }
    }
    (out.caption.is_some() || out.arrow.is_some()).then_some(out)
}

/// The caption of marker `m` on band `band` at `c`, with the band's
/// current value.
fn caption_at(g: &Gel, band: Option<&Band>, m: &BandMarker, c: V) -> Option<Caption> {
    let mut cap = m.caption.clone()?;
    cap.0 += c;
    let Some(band) = band else { return Some(cap) };
    let now = g.mass(band.t);
    if m.value > 0. && ((now - m.value) / m.value).abs() > 1e-3 {
        let text = cap.1.clone();
        let lead: String = text.chars().take_while(|ch| ch.is_ascii_digit() || *ch == '.').collect();
        if lead.parse::<f32>().is_ok_and(|v| ((v - m.value) / m.value).abs() < 1e-3) {
            cap.replace_text(format!("{}{}", fmt_value(now), &text[lead.len()..]));
        }
    }
    Some(cap)
}
fn text_changed(m: &BandMarker, cap: &Caption) -> bool {
    m.caption.as_ref().is_none_or(|c| c.1 != cap.1)
}

/// Drawing of every band marker of `d`'s gels.
pub fn marks(d: &crate::model::Doc) -> Vec<Mark> {
    let mut out = vec![];
    for g in &d.gels {
        for (l, lane) in g.lanes.iter().enumerate() {
            for (b, band) in lane.bands.iter().enumerate() {
                let Some(m) = &band.marker else { continue };
                let c = g.band_pos(l, b);
                if let Some(a) = &m.arrow {
                    if let (Some(tail), Some(head)) = (a.point("Tail3D"), a.point("Head3D")) {
                        let rgb = a.rgb.or(m.rgb).unwrap_or([0, 0, 0]);
                        let (t, h) = (c + tail, c + head);
                        out.push(Mark::Path(vec![t, h], crate::chrom::pen(rgb, 0.5)));
                        let dir = (h - t).normalized();
                        if dir.is_finite() && (h - t).length() > 0.3 {
                            let side = vec2(-dir.y, dir.x) * 1.2;
                            out.push(Mark::Path(vec![h - dir * 3. + side, h, h - dir * 3. - side], crate::chrom::pen(rgb, 0.5)));
                        }
                    }
                }
                if let Some(cap) = caption_at(g, Some(band), m, c) {
                    out.extend(cap.layout(d.style).1.into_iter().map(Mark::CaptionSpan))
                }
            }
        }
    }
    out
}

/// Corners of every marker of the gel (for its extent).
pub fn extent(g: &Gel) -> Vec<V> {
    let mut out = vec![];
    for (l, lane) in g.lanes.iter().enumerate() {
        for (b, band) in lane.bands.iter().enumerate() {
            let Some(m) = &band.marker else { continue };
            let c = g.band_pos(l, b);
            for bb in [m.bbox, m.arrow.as_ref().and_then(|a| a.bbox)].into_iter().flatten() {
                out.extend([c + bb[0], c + bb[1]])
            }
        }
    }
    out
}

/// Scales a marker's offsets by `k` (document presets).
pub fn rescale(m: &mut BandMarker, k: f32) {
    if let Some(c) = &mut m.caption {
        c.0 *= k
    }
    for bb in [m.bbox.as_mut(), m.arrow.as_mut().and_then(|a| a.bbox.as_mut())].into_iter().flatten() {
        bb[0] *= k;
        bb[1] *= k;
    }
    if let Some(a) = &mut m.arrow {
        for p in &mut a.points {
            p.1 *= k
        }
    }
}

/// Font names of the marker captions (for the font table).
pub fn fonts(d: &crate::model::Doc) -> impl Iterator<Item = Option<&str>> {
    d.gels
        .iter()
        .flat_map(|g| g.lanes.iter().flat_map(|l| &l.bands))
        .filter_map(|b| b.marker.as_ref()?.caption.as_ref())
        .map(|c| c.2.font.as_deref())
}

fn attrs(v: &[(String, String)]) -> String {
    v.iter().map(|(k, x)| format!(r#" {k}="{}""#, crate::files::escape(x))).collect()
}
fn pt(v: V) -> String {
    format!("{} {}", crate::cdxml_doc::num(v.x), crate::cdxml_doc::num(v.y))
}
fn rect(a: V, b: V) -> String {
    format!("{} {}", pt(a.min(b)), pt(a.max(b)))
}

/// The `<marker>` of band `b` in lane `l` (empty when it has none): the
/// band's ChemDraw marker, or Bondpaper's value label in ChemDraw's form.
pub fn xml(g: &Gel, l: usize, b: usize, id: &mut usize, at: &dyn Fn(V) -> V, colors: &mut Vec<[u8; 3]>, style: crate::style::DrawingStyle) -> String {
    let band = &g.lanes[l].bands[b];
    let c = g.band_pos(l, b);
    if let Some(m) = &band.marker {
        return marker_xml(g, Some(band), m, c, id, at, colors, style);
    }
    if !band.show_size {
        return String::new();
    }
    own_xml(g, l, b, id, at, colors)
}

/// The markers ChemDraw 23 keeps on the plate (`Gel::plate_markers`).
pub fn plate_xml(g: &Gel, id: &mut usize, at: &dyn Fn(V) -> V, colors: &mut Vec<[u8; 3]>, style: crate::style::DrawingStyle) -> String {
    g.plate_markers.iter().map(|m| marker_xml(g, None, m, g.p, id, at, colors, style)).collect()
}

/// ChemDraw's marker `m` of `band` (none on the plate), relative to `c`.
#[allow(clippy::too_many_arguments)]
fn marker_xml(g: &Gel, band: Option<&Band>, m: &BandMarker, c: V, id: &mut usize, at: &dyn Fn(V) -> V, colors: &mut Vec<[u8; 3]>, style: crate::style::DrawingStyle) -> String {
    let mid = *id;
    *id += 1;
    let mut s = format!(r#"<marker id="{mid}"{}{}>"#, crate::files::color_attribute(m.rgb, colors), attrs(&m.attrs));
    if let Some(cap) = caption_at(g, band, m, c) {
        let tid = *id;
        *id += 1;
        let p = at(cap.baseline_anchor(style.caption));
        let t = cap.xml(&pt(p), tid, style, colors);
        let bbox = match m.bbox {
            Some(bb) if !text_changed(m, &cap) => rect(at(c + bb[0]), at(c + bb[1])),
            _ => {
                let r = cap.layout(style).0;
                rect(at(r.min.to_vec2()), at(r.max.to_vec2()))
            }
        };
        let head = format!(r#" BoundingBox="{bbox}"{}{}"#, crate::files::color_attribute(m.t_rgb, colors), attrs(&m.t_attrs));
        s += &t.replacen('>', &format!("{head}>"), 1);
    }
    if let Some(a) = &m.arrow {
        let aid = *id;
        *id += 1;
        let bb = a.bbox.map_or(String::new(), |bb| format!(r#" BoundingBox="{}""#, rect(at(c + bb[0]), at(c + bb[1]))));
        let pts: String = a.points.iter().map(|(name, v, z)| format!(r#" {name}="{} {z}""#, pt(at(c + *v)))).collect();
        s += &format!(r#"<arrow id="{aid}"{bb}{}{}{pts}/>"#, crate::files::color_attribute(a.rgb, colors), attrs(&a.attrs));
    }
    s + "</marker>"
}

/// Bondpaper's value label of band `b` in lane `l`, in ChemDraw's form.
fn own_xml(g: &Gel, l: usize, b: usize, id: &mut usize, at: &dyn Fn(V) -> V, colors: &mut Vec<[u8; 3]>) -> String {
    let band = &g.lanes[l].bands[b];
    let c = g.band_pos(l, b);
    let k = (at(vec2(1., 0.)) - at(V::ZERO)).x;
    // Bondpaper's value label, centred where `Gel::marks` draws it.
    let centre = g.size_label_pos(l, b);
    let text = fmt_value(g.value_of(band.t));
    let size = OWN_SIZE * k;
    let w = crate::captions::Span::new(V::ZERO, text.clone(), 0, OWN_SIZE, [0, 0, 0], None).width();
    let (lo, hi) = (centre - vec2(w * 0.5, OWN_SIZE * 0.5), centre + vec2(w * 0.5, OWN_SIZE * 0.5));
    let p = vec2(centre.x, centre.y + OWN_SIZE * crate::chemtext::BASE);
    let edge = vec2(c.x + band.width * g.pitch() * 0.5, c.y);
    let tip = vec2(lo.x - 1., centre.y);
    let rgb = [70, 78, 90];
    let (mid, tid, aid) = (*id, *id + 1, *id + 2);
    *id += 3;
    let color = crate::files::color_attribute(Some(rgb), colors);
    let index = color.trim().trim_start_matches("color=\"").trim_end_matches('"').to_string();
    let arrow = if tip.x - edge.x > 1. {
        format!(
            r#"<arrow id="{aid}" BoundingBox="{}"{color} FillType="None" ArrowheadType="Solid" Head3D="{} 0" Tail3D="{} 0"/>"#,
            rect(at(edge - vec2(0., 1.)), at(tip + vec2(0., 1.))),
            pt(at(tip)),
            pt(at(edge))
        )
    } else {
        String::new()
    };
    format!(
        r#"<marker id="{mid}" TagType="Unknown"{color} CaptionLineHeight="variable" Name="marker" BondpaperOwn="yes"><t id="{tid}" p="{}" BoundingBox="{}" Justification="Center"{color} CaptionLineHeight="variable"><s font="3" size="{}" face="0" color="{index}">{}</s></t>{arrow}</marker>"#,
        pt(at(p)),
        rect(at(lo), at(hi)),
        crate::cdxml_doc::num(size),
        crate::files::escape(&text)
    )
}

/// Builds the band's marker from band node `b` after the gel is laid out.
pub fn read_all(n: roxmltree::Node, g: &mut Gel, scale: f32, colors: &[[u8; 3]]) {
    let lanes: Vec<roxmltree::Node> = n.children().filter(|l| l.has_tag_name("geplane")).take(64).collect();
    for (l, lane) in lanes.into_iter().enumerate() {
        let bands: Vec<roxmltree::Node> = lane.children().filter(|b| b.has_tag_name("gepband")).take(64).collect();
        for (b, node) in bands.into_iter().enumerate() {
            if l < g.lanes.len() && b < g.lanes[l].bands.len() {
                let c = g.band_pos(l, b);
                g.lanes[l].bands[b].marker = read(node, c, scale, colors).map(Box::new)
            }
        }
    }
    // ChemDraw 23: markers on the plate as well, kept relative to it.
    g.plate_markers = n
        .children()
        .filter(|m| m.has_tag_name("marker"))
        .take(256)
        .filter_map(|m| read_marker(m, m, g.p, scale, colors))
        .collect();
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::model::Doc;

    /// A plate in ChemDraw's shape with two marked bands (one coloured),
    /// written by hand.
    const XML: &str = r#"<?xml version="1.0" encoding="UTF-8"?>
<CDXML BondLength="30" CaptionSize="12"><colortable><color r="1" g="1" b="1"/><color r="0" g="0" b="0"/><color r="0" g="0" b="1"/></colortable>
<fonttable><font id="3" charset="iso-8859-1" name="Arial"/></fonttable><page id="1">
<gepplate id="2" TopLeft="100 100" TopRight="200 100" BottomRight="200 400" BottomLeft="100 400" ShowBorders="yes" Z="3" UnitID="2" StartRange="5" EndRange="300" ShowScale="yes">
<geplane id="3"><gepband id="4" BandValue="10" ShowValue="yes" Width="1966080" Height="131072" color="4">
<marker id="5" TagType="Unknown" color="4" CaptionLineHeight="variable" Name="marker"><t id="5" p="160 300" BoundingBox="158 292.5 188.5 300.1" color="4" CaptionLineHeight="variable"><s font="3" size="9" color="4">10 kDa</s></t><arrow id="6" BoundingBox="158 298.4 159.1 299.5" color="4" FillType="None" ArrowheadType="Solid" Head3D="159 298.9 0" Tail3D="158.1 299 0" Center3D="237.2 448.5 0" MajorAxisEnd3D="238.1 448.5 0" MinorAxisEnd3D="237.2 449.4 0"/></marker></gepband>
<gepband id="7" BandValue="100" ShowValue="yes" Width="1966080" Height="131072">
<marker id="8" TagType="Unknown" CaptionLineHeight="variable" Name="marker"><t id="8" p="160 200" BoundingBox="158 192.5 193.5 200.1" CaptionLineHeight="variable"><s font="3" size="9" color="0">100 kDa</s></t><arrow id="9" BoundingBox="158 198.4 159.1 199.5" FillType="None" ArrowheadType="Solid" Head3D="159 198.9 0" Tail3D="158.1 199 0"/></marker></gepband>
</geplane></gepplate></page></CDXML>"#;

    fn parse(xml: &str) -> roxmltree::Document<'_> {
        roxmltree::Document::parse_with_options(xml, roxmltree::ParsingOptions { allow_dtd: true, nodes_limit: 1_000_000 }).unwrap()
    }
    /// (band value, marker text, t p, arrow head) of every band marker.
    fn markers(xml: &str) -> Vec<(String, String, String, String)> {
        let x = parse(xml);
        x.descendants()
            .filter(|n| n.has_tag_name("marker") && n.parent_element().is_some_and(|p| p.has_tag_name("gepband")))
            .map(|m| {
                let t = m.children().find(|c| c.has_tag_name("t"));
                let a = m.children().find(|c| c.has_tag_name("arrow"));
                (
                    m.parent_element().unwrap().attribute("BandValue").unwrap_or("").to_string(),
                    t.map(|t| t.descendants().filter(|c| c.is_text()).filter_map(|c| c.text()).collect()).unwrap_or_default(),
                    t.and_then(|t| t.attribute("p")).unwrap_or("").to_string(),
                    a.and_then(|a| a.attribute("Head3D")).unwrap_or("").to_string(),
                )
            })
            .collect()
    }

    #[test]
    fn chemdraw_markers_belong_to_their_bands_and_are_written_back_inside_them() {
        let d = Doc::parse(XML, "cdxml").unwrap();
        // Read with the bands, not as free captions and arrows.
        assert!(d.notes.is_empty() && d.arrows.is_empty(), "{:?}", d.notes);
        let bands = &d.gels[0].lanes[0].bands;
        assert!(bands.iter().all(|b| b.marker.is_some() && b.marked && !b.show_size));
        let want = vec![
            ("10".to_string(), "10 kDa".to_string(), "160 300".to_string(), "159 298.9 0".to_string()),
            ("100".to_string(), "100 kDa".to_string(), "160 200".to_string(), "159 198.9 0".to_string()),
        ];
        let out = d.cdxml();
        assert_eq!(markers(&out), want, "{out}");
        // Attributes and colours as read; no Z on the marker's children.
        let x = parse(&out);
        let m = x.descendants().find(|n| n.has_tag_name("marker")).unwrap();
        assert_eq!((m.attribute("TagType"), m.attribute("Name"), m.attribute("CaptionLineHeight")), (Some("Unknown"), Some("marker"), Some("variable")));
        let t = m.children().find(|c| c.has_tag_name("t")).unwrap();
        assert_eq!(t.attribute("BoundingBox"), Some("158 292.5 188.5 300.1"));
        assert!(t.attribute("Z").is_none() && t.attribute("CaptionLineHeight") == Some("variable"));
        let a = m.children().find(|c| c.has_tag_name("arrow")).unwrap();
        assert_eq!((a.attribute("Center3D"), a.attribute("ArrowheadType")), (Some("237.2 448.5 0"), Some("Solid")));
        let blue = |n: roxmltree::Node| {
            let k: usize = n.attribute("color").unwrap().parse().unwrap();
            x.descendants().filter(|c| c.has_tag_name("color")).nth(k - 2).map(|c| (c.attribute("b"), c.attribute("r")))
        };
        assert_eq!(blue(m), Some((Some("1"), Some("0"))));
        // CDXML and CDX round trips keep them.
        for back in [Doc::parse(&out, "cdxml").unwrap(), Doc::from_cdx(&d.to_cdx().unwrap()).unwrap()] {
            assert!(back.notes.is_empty() && back.arrows.is_empty());
            assert_eq!(markers(&back.cdxml()), want)
        }
        // And the .bond file.
        let bond: Doc = serde_json::from_str(&serde_json::to_string(&d).unwrap()).unwrap();
        assert_eq!(markers(&bond.cdxml()), want);
    }

    #[test]
    fn a_marker_moves_with_its_gel_and_band() {
        let mut d = Doc::parse(XML, "cdxml").unwrap();
        let k = d.style.bond_length / 30.;
        d.gels[0].translate(vec2(10., 20.) * k);
        let m = markers(&d.cdxml());
        assert_eq!((m[0].2.as_str(), m[0].3.as_str()), ("170 320", "169 318.9 0"));
        // Moving the 10 band to 20 moves its marker and renumbers its caption.
        let g = &mut d.gels[0];
        let t = g.t_of_mass(20.).unwrap();
        let dy = g.y_for(t) - g.y_for(g.lanes[0].bands[0].t);
        g.lanes[0].bands[0].t = t;
        let m = markers(&d.cdxml());
        assert_eq!(m[0].1, "20 kDa");
        let y: f32 = m[0].2.split(' ').nth(1).unwrap().parse().unwrap();
        assert!((y - (320. + dy / k)).abs() < 0.02, "{y} {dy}");
        // The marks draw the caption and the arrow.
        let marks = marks(&d);
        assert!(marks.iter().any(|m| matches!(m, Mark::CaptionSpan(s) if s.text.contains("20"))));
        assert!(marks.iter().filter(|m| matches!(m, Mark::Path(..))).count() >= 2);
        // The gel's extent covers the captions.
        let e = d.gels[0].extent();
        assert!(e[1].x >= 193.5 * k);
    }

    #[test]
    fn bondpaper_value_labels_are_written_as_markers_and_read_back_as_labels() {
        let mut d = Doc::default();
        d.gels.push(Gel::new(vec2(50., 50.), 2));
        let g = &mut d.gels[0];
        g.lanes[0].bands = vec![Band { t: 0.4, show_size: true, ..Default::default() }, Band { t: 0.7, ..Default::default() }];
        let value = fmt_value(g.value_of(0.4));
        let out = d.cdxml();
        let m = markers(&out);
        assert_eq!(m.len(), 1, "{out}");
        assert_eq!(m[0].1, value);
        assert!(out.contains(r#"ShowValue="yes""#));
        for back in [Doc::parse(&out, "cdxml").unwrap(), Doc::from_cdx(&d.to_cdx().unwrap()).unwrap()] {
            let b = &back.gels[0].lanes[0].bands;
            assert!(b[0].show_size && b[0].marker.is_none() && back.notes.is_empty() && back.arrows.is_empty());
            assert_eq!(markers(&back.cdxml()).len(), 1);
        }
        // Show Size turned on for a band with a ChemDraw marker: both stay.
        let mut c = Doc::parse(XML, "cdxml").unwrap();
        c.gels[0].lanes[0].bands[0].show_size = true;
        let back = Doc::parse(&c.cdxml(), "cdxml").unwrap();
        let b = &back.gels[0].lanes[0].bands[0];
        assert!(b.show_size && b.marker.is_some());
    }
}
