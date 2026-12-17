//! Arcs, single brackets and daggers exchanged as ChemDraw's own objects
//! (R8-O), and ChemDraw polymer brackets drawn as two single brackets.
//!
//! - An arc is `<graphic GraphicType="Arc">`: `BoundingBox` holds the start
//!   point of the arc and its centre, and `AngularSize` turns the start
//!   point about the centre (degrees, clockwise on the page for positive
//!   values) to the other end. A legacy `ArrowType` puts its head at the
//!   start point.
//! - A single bracket is `<graphic GraphicType="Bracket">` with
//!   `BracketType` `Square`, `Round` or `Curly`: `BoundingBox` runs along
//!   the spine and the lips point to the left of that direction (into the
//!   bracketed part). `LipSize` is in tenths of a point.
//! - Daggers are ChemDraw's chemical symbols (`SymbolType="Dagger"` and
//!   `"DoubleDagger"`).
use crate::figures::{Figure, FigureKind, Pen, Tip};
use emath::{vec2, Vec2 as V};
use std::f32::consts::{PI, TAU};
use FigureKind::*;

/// Lip length when a file gives none (points).
const LIP_PT: f32 = 6.;

fn xy(s: &str) -> Vec<f32> {
    s.split_whitespace().filter_map(|v| v.parse::<f32>().ok()).filter(|v| v.is_finite()).collect()
}
fn point(n: roxmltree::Node, k: &str, scale: f32) -> Option<V> {
    let v = xy(n.attribute(k)?);
    (v.len() >= 2).then(|| vec2(v[0], v[1]) * scale)
}
fn own_kind(n: roxmltree::Node) -> Option<FigureKind> {
    let k = n.attribute("BondpaperKind")?;
    FigureKind::ALL.into_iter().find(|f| format!("{f:?}") == k)
}
/// A frame written by Bondpaper (`Center3D`, `MajorAxisEnd3D`,
/// `MinorAxisEnd3D`).
fn frame(n: roxmltree::Node, scale: f32) -> Option<(V, V, V)> {
    let c = point(n, "Center3D", scale)?;
    Some((c, point(n, "MajorAxisEnd3D", scale)? - c, point(n, "MinorAxisEnd3D", scale)? - c))
}
fn with_frame(kind: FigureKind, c: V, x: V, y: V, pen: Pen) -> Figure {
    let mut f = Figure::new(kind, c - vec2(1., 1.), c + vec2(1., 1.), pen);
    f.center = c;
    f.x = x;
    f.y = y;
    f
}
fn wrap(a: f32) -> f32 {
    (a + PI).rem_euclid(TAU) - PI
}
fn unit(a: f32) -> V {
    vec2(a.cos(), a.sin())
}

// -------------------------------------------------------------------- arcs

/// The arc kind of a sweep in degrees, when it is one of Bondpaper's.
fn arc_kind(sweep: f32) -> Option<FigureKind> {
    [Arc90, Arc120, Arc180, Arc270].into_iter().find(|k| k.sweep().is_some_and(|s| (s - sweep.abs()).abs() < 0.5))
}

/// A figure from `<graphic GraphicType="Arc">`. Sweeps other than 90°,
/// 120°, 180° and 270° become a curve through the same arc.
pub fn arc_from_xml(n: roxmltree::Node, scale: f32, mut pen: Pen) -> Option<Figure> {
    let sweep = n.attribute("AngularSize")?.trim().parse::<f32>().ok().filter(|a| a.is_finite() && a.abs() >= 0.1)?;
    let sweep = sweep.clamp(-360., 360.);
    // Legacy arrowheads sit at the start point, which is the end of
    // Bondpaper's path.
    match n.attribute("ArrowType") {
        Some("FullHead") => pen.end = Tip::Full,
        Some("HalfHead") => pen.end = Tip::Left,
        Some("Resonance") => {
            pen.end = Tip::Full;
            pen.start = Tip::Full
        }
        _ => {}
    }
    if n.attribute("ArrowheadHead").is_some() || n.attribute("ArrowheadTail").is_some() {
        pen.end = tip(n.attribute("ArrowheadHead"));
        pen.start = tip(n.attribute("ArrowheadTail"));
    }
    if let (Some(k), Some((c, x, y))) = (own_kind(n).filter(|k| k.sweep().is_some()), frame(n, scale)) {
        return Some(with_frame(k, c, x, y, pen));
    }
    let bb = xy(n.attribute("BoundingBox")?);
    if bb.len() != 4 {
        return None;
    }
    let (p1, c) = (vec2(bb[0], bb[1]) * scale, vec2(bb[2], bb[3]) * scale);
    let r = (p1 - c).length();
    if !(1e-3..1e6).contains(&r) {
        return None;
    }
    let t1 = (p1 - c).y.atan2((p1 - c).x);
    let s = sweep.to_radians();
    match arc_kind(sweep) {
        Some(kind) => {
            let mid = t1 + s * 0.5;
            let y = -unit(mid) * r;
            let x = unit(mid - s.signum() * PI * 0.5) * r;
            Some(with_frame(kind, c, x, y, pen))
        }
        None => {
            // Bézier segments of at most 90° from the far end to the start
            // point, so the head stays at the start point.
            let a0 = t1 + s;
            let k = (s.abs() / (PI * 0.5)).ceil().max(1.) as usize;
            let phi = -s / k as f32;
            let h = 4. / 3. * (phi / 4.).tan() * r;
            let at = |a: f32| c + unit(a) * r;
            let tangent = |a: f32| vec2(-a.sin(), a.cos());
            let mut ctrl = vec![at(a0)];
            for i in 0..k {
                let (a, b) = (a0 + phi * i as f32, a0 + phi * (i + 1) as f32);
                ctrl.extend([at(a) + tangent(a) * h, at(b) - tangent(b) * h, at(b)]);
            }
            crate::curves::valid_points_len(ctrl.len()).then(|| crate::curves::new_curve(&ctrl, pen))
        }
    }
}
fn tip(s: Option<&str>) -> Tip {
    match s {
        Some("Full") => Tip::Full,
        Some("HalfLeft") => Tip::Left,
        Some("HalfRight") => Tip::Right,
        _ => Tip::None,
    }
}

/// `<graphic GraphicType="Arc">` for an arc figure. `pos` maps drawing
/// units to CDXML points; `style` holds the common attributes.
fn arc_xml(f: &Figure, id: usize, pos: &dyn Fn(V) -> V, style: &str) -> Option<String> {
    let s = f.kind.sweep()?.to_radians();
    let at = |a: f32| pos(f.center + f.x * a.sin() - f.y * a.cos());
    let (c, p1, m) = (pos(f.center), at(s * 0.5), at(0.));
    let angle = |p: V| (p - c).y.atan2((p - c).x);
    let d = wrap(angle(m) - angle(p1));
    let signed = if wrap(d - s * 0.5).abs() <= wrap(d + s * 0.5).abs() { s } else { -s };
    let arrow = match (f.pen.end, f.pen.start) {
        (Tip::Full, Tip::Full) => "Resonance",
        (Tip::Full, Tip::None) => "FullHead",
        (Tip::Left | Tip::Right, Tip::None) => "HalfHead",
        _ => "NoHead",
    };
    let (mj, mn) = (pos(f.center + f.x), pos(f.center + f.y));
    Some(format!(
        r#"<graphic id="{id}" GraphicType="Arc" BoundingBox="{:.4} {:.4} {:.4} {:.4}" AngularSize="{:.2}" ArrowType="{arrow}" Center3D="{:.4} {:.4} 0" MajorAxisEnd3D="{:.4} {:.4} 0" MinorAxisEnd3D="{:.4} {:.4} 0" BondpaperKind="{:?}"{style}/>"#,
        p1.x,
        p1.y,
        c.x,
        c.y,
        signed.to_degrees(),
        c.x,
        c.y,
        mj.x,
        mj.y,
        mn.x,
        mn.y,
        f.kind
    ))
}

// -------------------------------------------------------- single brackets

/// The single bracket kind of a ChemDraw `BracketType`.
pub fn single_kind(t: &str) -> Option<FigureKind> {
    Some(match t {
        "Square" => Bracket,
        "Round" => Paren,
        "Curly" => Brace,
        _ => return None,
    })
}
fn single_name(k: FigureKind) -> Option<&'static str> {
    Some(match k {
        Bracket => "Square",
        Paren => "Round",
        Brace => "Curly",
        _ => return None,
    })
}
/// The paired kind of a single bracket kind.
pub fn paired(k: FigureKind) -> Option<FigureKind> {
    Some(match k {
        Bracket => Brackets,
        Paren => Parentheses,
        Brace => Braces,
        _ => return None,
    })
}

/// A single bracket from its spine (`BoundingBox`) and `LipSize`.
pub fn bracket_from_xml(n: roxmltree::Node, scale: f32, pen: Pen, kind: FigureKind) -> Option<Figure> {
    let bb = xy(n.attribute("BoundingBox")?);
    if bb.len() != 4 {
        return None;
    }
    let (p1, p2) = (vec2(bb[0], bb[1]) * scale, vec2(bb[2], bb[3]) * scale);
    let lip = n
        .attribute("LipSize")
        .and_then(|v| v.trim().parse::<f32>().ok())
        .filter(|v| v.is_finite() && *v > 0.)
        .map_or(LIP_PT, |v| v / 10.)
        * scale;
    let mut x = (p2 - p1) * 0.5;
    if x.length() < 1e-6 {
        x = vec2(0., 1.)
    }
    let y = vec2(-x.y, x.x).normalized() * lip.clamp(1.001, 1e5);
    Some(with_frame(kind, (p1 + p2) * 0.5, x, y, pen))
}

/// `<graphic GraphicType="Bracket">` for a single bracket: the spine runs
/// so that ChemDraw's lips point the way Bondpaper's do.
fn bracket_xml(f: &Figure, id: usize, pos: &dyn Fn(V) -> V, k: f32, style: &str) -> Option<String> {
    let name = single_name(f.kind)?;
    let (mut p1, mut p2) = (f.center - f.x, f.center + f.x);
    if vec2(-f.x.y, f.x.x).dot(f.y) < 0. {
        std::mem::swap(&mut p1, &mut p2)
    }
    let (a, b) = (pos(p1), pos(p2));
    Some(format!(
        r#"<graphic id="{id}" GraphicType="Bracket" BracketType="{name}" LipSize="{}" BoundingBox="{:.4} {:.4} {:.4} {:.4}"{style}/>"#,
        (f.y.length() * k * 10.).round().max(1.) as i64,
        a.x,
        a.y,
        b.x,
        b.y
    ))
}

// ----------------------------------------------------------------- daggers

/// The dagger kind of a ChemDraw `SymbolType`.
pub fn dagger_kind(t: &str) -> Option<FigureKind> {
    Some(match t {
        "Dagger" => Dagger,
        "DoubleDagger" => DoubleDagger,
        _ => return None,
    })
}
/// A dagger from a ChemDraw symbol (its box) or from Bondpaper's frame.
pub fn dagger_from_xml(n: roxmltree::Node, scale: f32, pen: Pen, kind: FigureKind) -> Option<Figure> {
    if let (Some(_), Some((c, x, y))) = (own_kind(n), frame(n, scale)) {
        return Some(with_frame(kind, c, x, y, pen));
    }
    let bb = xy(n.attribute("BoundingBox")?);
    if bb.len() != 4 {
        return None;
    }
    let (a, b) = (vec2(bb[0].min(bb[2]), bb[1].min(bb[3])) * scale, vec2(bb[0].max(bb[2]), bb[1].max(bb[3])) * scale);
    let b = b.max(a + V::splat(2.01));
    Some(Figure::new(kind, a, b, pen))
}
fn dagger_xml(f: &Figure, id: usize, pos: &dyn Fn(V) -> V, style: &str) -> Option<String> {
    let name = match f.kind {
        Dagger => "Dagger",
        DoubleDagger => "DoubleDagger",
        _ => return None,
    };
    let c = f.corners().map(pos);
    let (lo, hi) = c.iter().fold((c[0], c[0]), |(lo, hi), &p| (lo.min(p), hi.max(p)));
    let (m, mj, mn) = (pos(f.center), pos(f.center + f.x), pos(f.center + f.y));
    Some(format!(
        r#"<graphic id="{id}" GraphicType="Symbol" SymbolType="{name}" BoundingBox="{:.4} {:.4} {:.4} {:.4}" Center3D="{:.4} {:.4} 0" MajorAxisEnd3D="{:.4} {:.4} 0" MinorAxisEnd3D="{:.4} {:.4} 0" BondpaperKind="{:?}"{style}/>"#,
        lo.x, lo.y, hi.x, hi.y, m.x, m.y, mj.x, mj.y, mn.x, mn.y, f.kind
    ))
}

/// The CDXML element of an arc, single bracket or dagger; `None` for other
/// kinds.
pub fn to_xml(f: &Figure, id: usize, pos: &dyn Fn(V) -> V, k: f32, style: &str) -> Option<String> {
    match f.kind {
        Arc90 | Arc120 | Arc180 | Arc270 => arc_xml(f, id, pos, style),
        Bracket | Paren | Brace => bracket_xml(f, id, pos, k, style),
        Dagger | DoubleDagger => dagger_xml(f, id, pos, style),
        _ => None,
    }
}

// --------------------------------------------- polymer brackets as singles

/// ChemDraw draws the brackets of a bracketed group as two single
/// brackets named by the group's `<bracketattachment GraphicID>`. Each such
/// pair becomes one paired bracket (the first single's figure turns into
/// it), so the group's usage and repeat count attach to it; returns the
/// figures to remove once every reader that uses figure indices is done.
pub fn pair_group_brackets(
    root: roxmltree::Node,
    d: &mut crate::model::Doc,
    groups: &[roxmltree::Node],
    objects: &[(roxmltree::NodeId, crate::groups::Kind, usize)],
) -> Vec<usize> {
    let mut by_id = std::collections::HashMap::new();
    for &(node, kind, i) in objects {
        if kind != crate::groups::Kind::Figure {
            continue;
        }
        if let Some(id) = root.document().get_node(node).and_then(|n| n.attribute("id")) {
            by_id.insert(id, i);
        }
    }
    let mut removed = vec![];
    for g in groups {
        let ks: Vec<usize> = g
            .children()
            .filter(|c| c.has_tag_name("bracketattachment"))
            .filter_map(|c| by_id.get(c.attribute("GraphicID")?).copied())
            .collect();
        let [a, b] = ks[..] else { continue };
        if a == b || a >= d.figures.len() || b >= d.figures.len() || removed.contains(&a) || removed.contains(&b) {
            continue;
        }
        let (fa, fb) = (&d.figures[a], &d.figures[b]);
        let Some(kind) = paired(fa.kind).filter(|_| fa.kind == fb.kind) else { continue };
        // The pair's x axis runs from one spine to the other, its y axis
        // along the spines.
        let (ca, cb) = (fa.center, fb.center);
        let along = if fa.x.length() > 1e-6 { fa.x.normalized() } else { vec2(0., 1.) };
        let across = cb - ca;
        let across = across - along * across.dot(along);
        if across.length() < 2. {
            continue;
        }
        let half = fa.x.length().max(fb.x.length()).max(1.001);
        let mid = (ca + cb) * 0.5;
        let mut f = Figure::new(kind, mid - vec2(1., 1.), mid + vec2(1., 1.), fa.pen);
        f.center = mid;
        f.x = across * 0.5;
        f.y = vec2(-f.x.y, f.x.x).normalized() * half;
        if !f.valid() {
            continue;
        }
        // A ChemDraw pair is written back as its two brackets while
        // unchanged (R9-R).
        f.look.keep = crate::resave::pair(d, d.figures[a].look.keep, d.figures[b].look.keep);
        d.figures[a] = f;
        removed.push(b);
    }
    removed.sort_unstable();
    removed
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn arc_angles_follow_chemdraw() {
        // From a ChemDraw arc: start (190.13, 249.76), centre (229.13,
        // 288.75), -90° ends at (190.14, 327.75).
        let xml = r#"<graphic GraphicType="Arc" BoundingBox="190.13 249.76 229.13 288.75" AngularSize="-90" ArrowType="FullHead"/>"#;
        let doc = roxmltree::Document::parse(xml).unwrap();
        let f = arc_from_xml(doc.root_element(), 1., Pen::default()).unwrap();
        assert_eq!(f.kind, Arc90);
        let path = &f.paths()[0];
        assert!((path[path.len() - 1] - vec2(190.13, 249.76)).length() < 0.05, "{:?}", path.last());
        assert!((path[0] - vec2(190.14, 327.75)).length() < 0.1, "{:?}", path[0]);
        assert_eq!(f.pen.end, Tip::Full);
        // Written back with the same start, centre and sweep.
        let back = arc_xml(&f, 5, &|v| v, "").unwrap();
        let d2 = roxmltree::Document::parse(&back).unwrap();
        let n = d2.root_element();
        let bb = xy(n.attribute("BoundingBox").unwrap());
        assert!((vec2(bb[0], bb[1]) - vec2(190.13, 249.76)).length() < 0.05);
        assert!((vec2(bb[2], bb[3]) - vec2(229.13, 288.75)).length() < 0.05);
        assert_eq!(n.attribute("AngularSize"), Some("-90.00"));
        assert_eq!(n.attribute("ArrowType"), Some("FullHead"));
        // An odd sweep becomes a curve through the same ends.
        let odd = r#"<graphic GraphicType="Arc" BoundingBox="190.13 249.76 229.13 288.75" AngularSize="-60"/>"#;
        let doc = roxmltree::Document::parse(odd).unwrap();
        let c = arc_from_xml(doc.root_element(), 1., Pen::default()).unwrap();
        assert_eq!(c.kind, Curve);
        let w = c.world_vertices();
        assert!((w[w.len() - 1] - vec2(190.13, 249.76)).length() < 0.05);
    }

    #[test]
    fn single_bracket_lips_point_inside() {
        // ChemDraw's closing bracket at the right of a group, drawn down.
        let xml = r#"<graphic GraphicType="Bracket" BracketType="Square" LipSize="60" BoundingBox="535 212.92 535 402"/>"#;
        let doc = roxmltree::Document::parse(xml).unwrap();
        let f = bracket_from_xml(doc.root_element(), 1., Pen::default(), Bracket).unwrap();
        assert!(f.valid());
        let spine = &f.paths()[0];
        // Lips end left of the spine, 6 pt long.
        assert!((spine[0].x - 529.).abs() < 0.01 && (spine[3].x - 529.).abs() < 0.01, "{spine:?}");
        let out = bracket_xml(&f, 1, &|v| v, 1., "").unwrap();
        assert!(out.contains(r#"BracketType="Square" LipSize="60" BoundingBox="535.0000 212.9200 535.0000 402.0000""#), "{out}");
    }
}
