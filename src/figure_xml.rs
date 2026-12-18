//! CDXML exchange for figures: lines, rectangles, ovals, brackets, orbitals
//! (`<graphic>`) and polygons (closed `<curve>`).
use crate::{
    figures::{Figure, FigureKind, Pen},
    files::Result,
};
use emath::{vec2, Vec2};

fn color_index(palette: &mut Vec<[u8; 3]>, rgb: [u8; 3]) -> usize {
    crate::fidelity::color_index(palette, rgb)
}
fn tip_name(t: crate::figures::Tip) -> Option<&'static str> {
    use crate::figures::Tip;
    match t {
        Tip::None => None,
        Tip::Full => Some("Full"),
        Tip::Left => Some("HalfLeft"),
        Tip::Right => Some("HalfRight"),
    }
}
fn tip_from(s: Option<&str>) -> crate::figures::Tip {
    use crate::figures::Tip;
    match s {
        Some("Full") => Tip::Full,
        Some("HalfLeft") => Tip::Left,
        Some("HalfRight") => Tip::Right,
        _ => Tip::None,
    }
}
fn xy(s: &str) -> Vec<f32> {
    s.split_whitespace()
        .filter_map(|v| v.parse().ok())
        .collect()
}

/// One figure as a CDXML element. `pos` maps drawing units to CDXML points
/// and `k` is points per drawing unit.
pub fn to_xml(
    f: &Figure,
    id: usize,
    pos: &dyn Fn(Vec2) -> Vec2,
    k: f32,
    palette: &mut Vec<[u8; 3]>,
) -> String {
    use FigureKind::*;
    if let Some(s) = &f.spectrum {
        // A spectrum figure is ChemDraw's <spectrum> (R6-6).
        let c = f.corners();
        let (mut lo, mut hi) = (pos(c[0]), pos(c[0]));
        for &q in &c[1..] {
            lo = lo.min(pos(q));
            hi = hi.max(pos(q));
        }
        // A 2D spectrum is a picture of its contour plot (R13-8).
        if s.matrix.is_some() {
            return crate::spectrum2d::to_cdxml(f, s, id, lo, hi, k);
        }
        return crate::spectrum::to_cdxml(s, id, lo, hi, color_index(palette, f.pen.rgb), f.pen.width * k);
    }
    if let Some(e) = &f.embedded {
        // A ChemDraw picture placeholder writes the picture back (R6-1).
        let c = f.corners();
        let (mut lo, mut hi) = (pos(c[0]), pos(c[0]));
        for &q in &c[1..] {
            lo = lo.min(pos(q));
            hi = hi.max(pos(q));
        }
        return crate::cdxml_compat::embedded_xml(e, id, lo, hi);
    }
    let p = |v: Vec2| {
        let q = pos(v);
        format!("{:.4} {:.4}", q.x, q.y)
    };
    let pen = &f.pen;
    // Z keeps the drawing order when the file is read back (R8-F).
    let mut style = format!(
        r#" Z="{id}" color="{}" LineWidth="{:.4}""#,
        color_index(palette, pen.rgb),
        pen.width * k
    );
    if pen.dashed {
        // A dashed bold line is both (R12-W: ChemDraw's templates have them).
        style += if crate::cdxml_attrs::still_bold(f) { r#" LineType="Dashed Bold""# } else { r#" LineType="Dashed""# }
    } else if pen.doubled {
        style += r#" LineType="Double""#
    } else if crate::cdxml_attrs::still_bold(f) {
        style += r#" LineType="Bold""#
    }
    style += &crate::cdxml_attrs::figure_attrs(f, k);
    // Rectangles and ovals keep their fill in the type flags (R8-F); other
    // closed shapes in FillType, which ChemDraw knows as Solid or Shaded.
    let flags = crate::fills::type_attr(f);
    // Orbitals keep their fill in the orbital type (R8-O).
    if pen.filled && crate::fills::fillable(f) && flags.is_none() && !f.kind.orbital() {
        style += &format!(
            r#" FillType="{}" bgcolor="{}""#,
            crate::fills::fill_type(pen),
            color_index(palette, pen.fill)
        )
    }
    style += &crate::fills::attrs(f, k, &mut |c| color_index(palette, c));
    // Both ends share one `ArrowheadType` (written once: a repeated
    // attribute makes the file unreadable).
    let mut tips = false;
    for (name, tip) in [("ArrowheadHead", pen.end), ("ArrowheadTail", pen.start)] {
        if let Some(t) = tip_name(tip) {
            style += &format!(r#" {name}="{t}""#);
            tips = true
        }
    }
    if tips {
        style += r#" ArrowheadType="Solid""#
    }
    if pen.closed && !f.kind.closed() && f.kind != Curve {
        style += r#" BondpaperClosed="yes""#
    }
    // Orbitals, arcs, single brackets and daggers as ChemDraw's own
    // objects (R8-O).
    if f.kind.orbital() {
        if let Some(x) = crate::orbitals::to_xml(f, id, pos, &style, &mut |c| color_index(palette, c)) {
            return x;
        }
    }
    if let Some(x) = crate::figure_native::to_xml(f, id, pos, k, &style) {
        return x;
    }
    if f.kind == Curve {
        // ChemDraw order: in-handle, anchor, out-handle for every anchor.
        let w = f.world_vertices();
        let mut pts = vec![w[0]];
        pts.extend(w.iter().copied());
        pts.push(w[w.len() - 1]);
        let list: Vec<String> = pts.into_iter().map(p).collect();
        let closed = if pen.closed { r#" Closed="yes""# } else { "" };
        return format!(
            r#"<curve id="{id}" CurvePoints="{}"{closed} BondpaperKind="Curve"{style}/>"#,
            list.join(" ")
        );
    }
    if f.kind == Polygon {
        let v = f.world_vertices();
        let mut pts = vec![v[0]];
        for i in 1..=v.len() {
            let (a, b) = (v[i - 1], v[i % v.len()]);
            pts.extend([a, b, b]);
        }
        let list: Vec<String> = pts.into_iter().map(p).collect();
        return format!(
            r#"<curve id="{id}" CurvePoints="{}" Closed="yes"{style}/>"#,
            list.join(" ")
        );
    }
    // Kinds without a CDXML graphic type (WP8 additions) are written as
    // their nearest graphic and keep their identity in a private attribute.
    let original = matches!(
        f.kind,
        Line | Rectangle
            | Rounded
            | Ellipse
            | Brackets
            | Parentheses
            | Braces
            | POrbital
            | DOrbital
            | Hybrid
    );
    if !original {
        style += &format!(r#" BondpaperKind="{:?}""#, f.kind)
    }
    if f.kind.linear() {
        return format!(
            r#"<graphic id="{id}" GraphicType="Line" BoundingBox="{} {}"{style}/>"#,
            p(f.center + f.x),
            p(f.center - f.x)
        );
    }
    let (ty, sub) = match f.kind {
        Rectangle | Rounded => ("Rectangle", flags.unwrap_or_default()),
        Ellipse => ("Oval", flags.unwrap_or_default()),
        Brackets => ("Bracket", r#" BracketType="SquarePair""#.into()),
        Parentheses => ("Bracket", r#" BracketType="RoundPair""#.into()),
        Braces => ("Bracket", r#" BracketType="CurlyPair""#.into()),
        Bracket | Paren | Brace | Dagger | DoubleDagger => ("Rectangle", String::new()),
        POrbital => ("Orbital", r#" OrbitalType="p""#.into()),
        DOrbital | Dxy => ("Orbital", r#" OrbitalType="dxy""#.into()),
        _ => ("Orbital", r#" OrbitalType="hybridPlus""#.into()),
    };
    let c = f.corners();
    let (mut lo, mut hi) = (pos(c[0]), pos(c[0]));
    for &q in &c[1..] {
        lo = lo.min(pos(q));
        hi = hi.max(pos(q));
    }
    format!(
        r#"<graphic id="{id}" GraphicType="{ty}"{sub} BoundingBox="{:.4} {:.4} {:.4} {:.4}" Center3D="{} 0" MajorAxisEnd3D="{} 0" MinorAxisEnd3D="{} 0"{style}/>"#,
        lo.x,
        lo.y,
        hi.x,
        hi.y,
        p(f.center),
        p(f.center + f.x),
        p(f.center + f.y)
    )
}

fn pen_from(n: roxmltree::Node, scale: f32, palette: &[[u8; 3]]) -> Pen {
    let mut pen = Pen::default();
    // (Colour 1 is white: a white shape or a white fill, R11-4.)
    let color = |attr: &str| n.attribute(attr).and_then(|v| crate::fidelity::table_color(v, palette));
    // A shape without a colour of its own takes that of the object it is
    // in (a curve in a blue table draws blue; verify-11), not the
    // document's.
    let inherited = || {
        n.ancestors()
            .skip(1)
            .filter(|a| a.is_element() && a.parent_element().is_some())
            .find_map(|a| a.attribute("color"))
            .and_then(|v| crate::fidelity::table_color(v, palette))
    };
    if let Some(c) = color("color").or_else(inherited) {
        pen.rgb = c
    }
    if let Some(w) = n.attribute("LineWidth").and_then(|v| v.parse::<f32>().ok()) {
        pen.width = (w * scale).clamp(0.25, 16.)
    }
    pen.dashed = n.attribute("LineType").is_some_and(|t| t.contains("Dash"));
    pen.doubled = n.attribute("LineType").is_some_and(|t| t.contains("Double"));
    pen.end = tip_from(n.attribute("ArrowheadHead"));
    pen.start = tip_from(n.attribute("ArrowheadTail"));
    pen.closed = n.attribute("BondpaperClosed") == Some("yes");
    pen.shade = match n.attribute("FillType") {
        Some(t) if t.contains("Shad") || t.contains("Gradient") => crate::figures::Shade::Shaded,
        Some(t) if t.contains("Fade") => crate::figures::Shade::Faded,
        _ => crate::figures::Shade::Flat,
    };
    if n.attribute("FillType").is_some_and(|t| t != "None") {
        pen.filled = true;
        // Without a bgcolor ChemDraw fills with the object's own colour
        // (the RNA strands of HIV Infections, R8-V).
        pen.fill = color("bgcolor").unwrap_or(pen.rgb)
    }
    pen
}

/// A figure from a CDXML `<graphic>` or closed `<curve>`; `None` for graphic
/// types that are not figures (arrows, symbols), which the caller handles.
pub fn from_xml(n: roxmltree::Node, scale: f32, palette: &[[u8; 3]]) -> Result<Option<Figure>> {
    use FigureKind::*;
    let pen = pen_from(n, scale, palette);
    if n.has_tag_name("curve") {
        let pts = xy(n.attribute("CurvePoints").unwrap_or(""));
        let pts: Vec<Vec2> = pts
            .chunks_exact(2)
            .map(|c| vec2(c[0], c[1]) * scale)
            .collect();
        // A closed outline with curved handles, or too few points for a
        // polygon, is a closed curve (R6-1: ChemDraw's BioDraw shapes).
        let smooth = pts.len().is_multiple_of(3)
            && pts.chunks_exact(3).any(|c| (c[0] - c[1]).length() > 1e-3 || (c[2] - c[1]).length() > 1e-3);
        let curve = n.attribute("BondpaperKind") == Some("Curve")
            || n.attribute("Closed") != Some("yes")
            || smooth
            || pts.len() < 10;
        if curve {
            // In-handle, anchor, out-handle per anchor (3n points); Bondpaper
            // keeps anchor, out, in, anchor… (3n - 2).
            // A closed ChemDraw outline also curves from its last anchor
            // back to the first (R6-1).
            let looped: Vec<Vec2>;
            let ctrl: &[Vec2] = if n.attribute("Closed") == Some("yes")
                && n.attribute("BondpaperKind").is_none()
                && pts.len().is_multiple_of(3)
                && pts.len() >= 6
            {
                looped = pts[1..].iter().copied().chain([pts[0], pts[1]]).collect();
                &looped
            } else if pts.len().is_multiple_of(3) && pts.len() >= 6 {
                &pts[1..pts.len() - 1]
            } else if pts.len() % 3 == 2 && pts.len() >= 5 {
                // A leading in-handle without a trailing out-handle.
                &pts[1..]
            } else {
                &pts[..]
            };
            if !crate::curves::valid_points_len(ctrl.len()) {
                return Ok(None);
            }
            let mut pen = pen;
            pen.closed = n.attribute("Closed") == Some("yes");
            let mut f = crate::curves::new_curve(ctrl, pen);
            crate::cdxml_attrs::read_figure(n, &mut f, scale);
            crate::fills::read(n, &mut f, scale, palette);
            return if f.valid() {
                Ok(Some(f))
            } else {
                Err("Invalid CDXML curve".into())
            };
        }
        if n.attribute("Closed") != Some("yes") || pts.len() < 10 {
            return Ok(None);
        }
        let mut v: Vec<Vec2> = pts.iter().step_by(3).copied().collect();
        if v.len() > 1 && (v[0] - v[v.len() - 1]).length() < 1e-3 {
            v.pop();
        }
        let (mut lo, mut hi) = (v[0], v[0]);
        for &q in &v {
            lo = lo.min(q);
            hi = hi.max(q)
        }
        let r = ((hi - lo) * 0.5).max(Vec2::splat(1.));
        let c = (lo + hi) * 0.5;
        let mut f = Figure {
            kind: Polygon,
            center: c,
            x: vec2(r.x, 0.),
            y: vec2(0., r.y),
            pen,
            vertices: v.iter().map(|&q| (q - c) / r).collect(),
            shadow: false,
            label: String::new(),
            semantic: None,
            embedded: None,
            bio: None,
            spectrum: None,
            attrs: Default::default(),
            look: Default::default(),
            minus: false,
        };
        crate::fills::read(n, &mut f, scale, palette);
        if f.valid() {
            return Ok(Some(f));
        }
        // A self-crossing outline (ChemDraw allows it) stays a closed
        // curve through the same points (R6-1).
        let ctrl: &[Vec2] = if pts.len().is_multiple_of(3) { &pts[1..pts.len() - 1] } else { &pts[..] };
        if crate::curves::valid_points_len(ctrl.len()) {
            let mut pen = f.pen;
            pen.closed = true;
            let mut c = crate::curves::new_curve(ctrl, pen);
            c.shadow = f.shadow;
            c.look = f.look;
            if c.valid() {
                return Ok(Some(c));
            }
        }
        return Err("Invalid CDXML polygon".into());
    }
    // Daggers are ChemDraw symbols; arcs, single brackets and orbitals
    // have readers of their own (R8-O).
    if let Some(k) = n.attribute("SymbolType").and_then(crate::figure_native::dagger_kind) {
        let f = crate::figure_native::dagger_from_xml(n, scale, pen, k);
        return finish_native(n, f, scale, palette);
    }
    match (n.attribute("GraphicType"), n.attribute("BracketType").and_then(crate::figure_native::single_kind)) {
        (Some("Arc"), _) => {
            let f = crate::figure_native::arc_from_xml(n, scale, native_pen(n, pen, scale));
            return finish_native(n, f, scale, palette);
        }
        (Some("Bracket"), Some(k)) => {
            let f = crate::figure_native::bracket_from_xml(n, scale, native_pen(n, pen, scale), k);
            return finish_native(n, f, scale, palette);
        }
        // Older Bondpaper files wrote arcs and other kinds as orbitals with
        // their kind in BondpaperKind; those take the generic path.
        (Some("Orbital"), _)
            if n
                .attribute("BondpaperKind")
                .is_none_or(|k| FigureKind::ALL.into_iter().any(|f| f.orbital() && format!("{f:?}") == k)) =>
        {
            let f = crate::orbitals::from_xml(n, scale, palette, native_pen(n, pen, scale));
            return finish_native(n, f, scale, palette);
        }
        _ => {}
    }
    if n.attribute("ArrowType").is_some() || n.attribute("SymbolType").is_some() {
        return Ok(None);
    }
    let kind = match (
        n.attribute("GraphicType").unwrap_or(""),
        n.attribute("RectangleType").unwrap_or(""),
        n.attribute("BracketType").unwrap_or(""),
        n.attribute("OrbitalType").unwrap_or(""),
    ) {
        ("Line", ..) => Line,
        ("Rectangle", r, ..) if r.contains("Round") => Rounded,
        ("Rectangle", ..) => Rectangle,
        ("Oval", ..) => Ellipse,
        ("Bracket", _, "RoundPair", _) => Parentheses,
        ("Bracket", _, "CurlyPair", _) => Braces,
        ("Bracket", ..) => Brackets,
        // An older Bondpaper kind written as an orbital (BondpaperKind).
        ("Orbital", ..) => Hybrid,
        _ => return Ok(None),
    };
    let kind = n
        .attribute("BondpaperKind")
        .and_then(|k| FigureKind::ALL.into_iter().find(|f| format!("{f:?}") == k))
        .unwrap_or(kind);
    let bb = xy(n.attribute("BoundingBox").unwrap_or(""));
    if bb.len() != 4 {
        return Err("Graphic without a bounding box".into());
    }
    let (a, b) = (vec2(bb[0], bb[1]) * scale, vec2(bb[2], bb[3]) * scale);
    let point = |k: &str| {
        let v = xy(n.attribute(k)?);
        (v.len() >= 2).then(|| vec2(v[0], v[1]) * scale)
    };
    let mut f = if kind.linear() {
        let c = (a + b) * 0.5;
        Figure {
            kind,
            center: c,
            x: a - c,
            y: Vec2::ZERO,
            pen,
            vertices: vec![],
            shadow: false,
            label: String::new(),
            semantic: None,
            embedded: None,
            bio: None,
            spectrum: None,
            attrs: Default::default(),
            look: Default::default(),
            minus: false,
        }
    } else if let (Some(c), Some(x), Some(y)) = (
        point("Center3D"),
        point("MajorAxisEnd3D"),
        point("MinorAxisEnd3D"),
    ) {
        Figure {
            kind,
            center: c,
            x: x - c,
            y: y - c,
            pen,
            vertices: vec![],
            shadow: false,
            label: String::new(),
            semantic: None,
            embedded: None,
            bio: None,
            spectrum: None,
            attrs: Default::default(),
            look: Default::default(),
            minus: false,
        }
    } else {
        Figure::new(kind, a, b, pen)
    };
    f.pen.width = f.pen.width.clamp(0.25, 16.);
    crate::cdxml_attrs::read_figure(n, &mut f, scale);
    crate::fills::read(n, &mut f, scale, palette);
    if !f.valid() {
        crate::cdxml_compat::regularize(&mut f)
    }
    if f.valid() {
        Ok(Some(f))
    } else {
        Err("Invalid CDXML graphic".into())
    }
}

/// ChemDraw draws a figure without `LineWidth` at the document's line
/// width (R8-O: orbitals, arcs and brackets).
fn native_pen(n: roxmltree::Node, mut pen: Pen, scale: f32) -> Pen {
    if n.attribute("LineWidth").is_none() {
        if let Some(w) = n.document().root_element().attribute("LineWidth").and_then(|v| v.trim().parse::<f32>().ok()).filter(|w| w.is_finite() && *w > 0.) {
            pen.width = (w * scale).clamp(0.25, 16.)
        }
    }
    pen
}
/// The common attributes of a figure read by a reader of its own.
fn finish_native(n: roxmltree::Node, f: Option<Figure>, scale: f32, palette: &[[u8; 3]]) -> Result<Option<Figure>> {
    let Some(mut f) = f else {
        return Err("Invalid CDXML graphic".into());
    };
    f.pen.width = f.pen.width.clamp(0.25, 16.);
    crate::cdxml_attrs::read_figure(n, &mut f, scale);
    crate::fills::read(n, &mut f, scale, palette);
    if !f.valid() {
        crate::cdxml_compat::regularize(&mut f)
    }
    if f.valid() {
        Ok(Some(f))
    } else {
        Err("Invalid CDXML graphic".into())
    }
}

#[cfg(test)]
mod tests {
    use crate::figures::{Figure, FigureKind, Pen};
    use crate::model::Doc;
    use emath::vec2;

    #[test]
    fn figures_round_trip_through_cdxml() {
        let mut d = Doc::from_smiles("CCO").unwrap();
        let pen = Pen {
            dashed: true,
            filled: true,
            rgb: [200, 10, 10],
            ..Default::default()
        };
        for (i, kind) in FigureKind::ALL.into_iter().enumerate() {
            let p = vec2(i as f32 * 80., 200.);
            let mut f = Figure::new(kind, p, p + vec2(50., 30.), pen);
            if kind == FigureKind::Line {
                f.pen.filled = false
            }
            d.figures.push(f);
        }
        let xml = d.cdxml();
        assert!(xml.contains("GraphicType=\"Oval\"") && xml.contains("BracketType=\"CurlyPair\""));
        let back = Doc::parse(&xml, "cdxml").unwrap();
        assert_eq!(back.figures.len(), d.figures.len());
        let shift = back.atoms[0].p - d.atoms[0].p;
        for (a, b) in d.figures.iter().zip(&back.figures) {
            assert_eq!(a.kind, b.kind);
            assert!(
                (a.center + shift - b.center).length() < 0.01,
                "{:?}",
                a.kind
            );
            let wa = a.world_vertices();
            let wb = b.world_vertices();
            for (u, v) in wa.iter().zip(&wb) {
                assert!((*u + shift - *v).length() < 0.01)
            }
            assert!((a.x.length() - b.x.length()).abs() < 0.01 || a.kind == FigureKind::Polygon);
            assert_eq!(a.pen.dashed, b.pen.dashed);
            assert_eq!(a.pen.rgb, b.pen.rgb);
            assert!((a.pen.width - b.pen.width).abs() < 0.01);
        }
    }
}
