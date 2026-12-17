//! R8-V: visual fidelity against ChemDraw's own drawing of its Samples.
//! Every fixture here is written by hand from the geometry ChemDraw uses;
//! nothing is copied from the installed files.
use crate::model::Doc;

fn parse(xml: &str) -> Doc {
    Doc::parse(xml, "cdxml").unwrap()
}

/// The middle point of an arrow's drawn path.
fn bulge(d: &Doc, i: usize) -> emath::Vec2 {
    let p = d.arrows[i].path();
    p[p.len() / 2]
}

#[test]
fn curved_arrows_bend_the_way_chemdraw_draws_them() {
    // A quarter circle about (100, 100) from the bottom to the left: ChemDraw
    // stores the clockwise sweep (on the page) as a negative AngularSize and
    // draws the arc on the far side from the centre.
    let xml = r#"<CDXML BondLength="48"><page id="1">
        <arrow id="2" ArrowheadHead="Full" ArrowheadType="Solid" AngularSize="-90" Tail3D="100 150 0" Head3D="50 100 0" Center3D="100 100 0" MajorAxisEnd3D="150 100 0" MinorAxisEnd3D="100 150 0"/>
        <arrow id="3" ArrowheadHead="Full" ArrowheadType="Solid" AngularSize="90" Tail3D="200 100 0" Head3D="250 150 0" Center3D="250 100 0" MajorAxisEnd3D="300 100 0" MinorAxisEnd3D="250 150 0"/>
        </page></CDXML>"#;
    let d = parse(xml);
    let m = bulge(&d, 0);
    // The arc runs through the lower left, away from the centre.
    assert!(m.x < 70. && m.y > 120., "{m:?}");
    let m = bulge(&d, 1);
    // Counter-clockwise from the left of its centre to the bottom: lower left.
    assert!(m.x < 225. && m.y > 120., "{m:?}");
    // Written back, ChemDraw's sign and centre come out again.
    let out = d.cdxml();
    assert!(out.contains(r#"AngularSize="-90""#) && out.contains(r#"AngularSize="90""#), "{out}");
    let again = parse(&out);
    for i in 0..2 {
        let rel = |d: &Doc| (bulge(d, i) - d.arrows[i].0) / (d.arrows[i].1 - d.arrows[i].0).length();
        assert!((rel(&again) - rel(&d)).length() < 0.01, "{:?} {:?}", rel(&again), rel(&d));
    }
}

#[test]
fn arcs_written_before_the_sign_fix_still_bend_towards_their_side() {
    // Older Bondpaper files wrote Bondpaper's own sign with a matching
    // centre; the centre decides, so they read as they were drawn.
    let xml = r#"<CDXML BondLength="48"><page id="1">
        <arrow id="2" ArrowheadHead="Full" ArrowheadType="Solid" AngularSize="90" Tail3D="100 150 0" Head3D="50 100 0" Center3D="100 100 0"/>
        </page></CDXML>"#;
    let m = bulge(&parse(xml), 0);
    assert!(m.x < 70. && m.y > 120., "{m:?}");
}

#[test]
fn a_solid_curve_without_bgcolor_fills_with_its_colour() {
    let xml = r#"<CDXML BondLength="48"><colortable><color r="1" g="1" b="1"/><color r="0" g="0" b="0"/><color r="0.5" g="0" b="0"/></colortable><page id="1">
        <curve id="2" color="4" FillType="Solid" Closed="yes" CurvePoints="0 0 10 0 20 0 30 10 30 20 30 30 20 30 10 30 0 30 0 20 0 10 0 0"/>
        </page></CDXML>"#;
    let d = parse(xml);
    let f = &d.figures[0];
    assert!(f.pen.filled);
    assert_eq!(f.pen.fill, [128, 0, 0]);
    assert_eq!(f.pen.fill, f.pen.rgb);
    // Written back with an explicit bgcolor, it reads the same.
    let again = parse(&d.cdxml());
    assert_eq!(again.figures[0].pen.fill, [128, 0, 0]);
}

#[test]
fn an_arc_without_arrowheads_is_a_curve() {
    // ChemDraw stores a plain arc (a membrane, a connector) as an arrow
    // with no heads; it is drawn without any.
    let xml = r#"<CDXML BondLength="48" BoldWidth="3"><page id="1">
        <arrow id="2" LineType="Dashed Bold" ArrowheadType="Solid" AngularSize="-90" Tail3D="100 150 0" Head3D="50 100 0" Center3D="100 100 0"/>
        </page></CDXML>"#;
    let d = parse(xml);
    assert!(d.arrows.is_empty());
    assert_eq!(d.figures.len(), 1);
    let f = &d.figures[0];
    assert!(f.pen.dashed && (f.pen.width - 3.).abs() < 0.01, "{:?}", f.pen);
    assert_eq!((f.pen.start, f.pen.end), (crate::figures::Tip::None, crate::figures::Tip::None));
}

/// A filled box at Z 10 with one arrow under it (Z 5) and one over it (Z 20).
const LAYERED: &str = r#"<CDXML BondLength="48"><page id="1">
    <graphic id="2" Z="10" GraphicType="Rectangle" RectangleType="Filled" BoundingBox="0 0 100 100"/>
    <arrow id="3" Z="5" ArrowheadHead="Full" ArrowheadType="Solid" Tail3D="-50 50 0" Head3D="50 50 0"/>
    <arrow id="4" Z="20" ArrowheadHead="Full" ArrowheadType="Solid" Tail3D="-50 70 0" Head3D="50 70 0"/>
    <graphic id="5" Z="7" GraphicType="Symbol" SymbolType="CirclePlus" BoundingBox="40 20 46 20"/>
    <fragment id="6"><n id="7" p="43 30"/></fragment>
    </page></CDXML>"#;

#[test]
fn arrows_and_symbols_below_a_shape_are_drawn_under_it() {
    use crate::visual_fix::Layers;
    let d = parse(LAYERED);
    assert_eq!((d.arrows.len(), d.figures.len(), d.symbols.len()), (2, 1, 1));
    let l = Layers::new(&d);
    assert!(l.arrow_drawn(0) && !l.arrow_drawn(1));
    // The lower arrow's shaft comes before the box's fill in the marks.
    let marks = d.base_marks(true);
    let fill = marks.iter().position(|m| matches!(m, crate::render::Mark::Path(p, pen) if pen.filled && p.len() >= 4)).unwrap();
    let shaft = |y: f32| {
        marks.iter().position(|m| match m {
            crate::render::Mark::Line(a, b) => (a.y - y).abs() < 0.5 && (b.y - y).abs() < 0.5,
            crate::render::Mark::Path(p, _) => p.len() == 2 && p.iter().all(|v| (v.y - y).abs() < 0.5),
            _ => false,
        })
    };
    let (low, high) = (shaft(d.arrows[0].0.y).unwrap(), shaft(d.arrows[1].0.y).unwrap());
    assert!(low < fill && fill < high, "{low} {fill} {high}");
    // Written back, the lower arrow takes the box's Z and stays under it.
    let again = parse(&d.cdxml());
    let l = Layers::new(&again);
    assert!(l.arrow_drawn(0) && !l.arrow_drawn(1));
    // An arrow drawn in Bondpaper has no Z and stays on top.
    let mut e = d.clone();
    e.arrows.push(crate::arrows::Shaft::new(emath::vec2(0., 0.), emath::vec2(40., 0.), crate::arrows::Kind::Forward));
    assert!(!Layers::new(&e).arrow_drawn(2));
}

#[test]
fn stacked_written_labels_put_the_hydrogen_below_or_above() {
    let label = |align: &str| {
        format!(
            r#"<CDXML BondLength="48"><page id="1"><fragment id="2">
            <n id="3" p="0 0"/><n id="4" p="48 0" Element="7" NumHydrogens="1"><t p="44.4 4" BoundingBox="44.4 -4 52 14" LabelJustification="Left" LabelAlignment="{align}"><s font="3" size="10" face="96">N</s><s font="3" size="10" face="96">H</s></t></n><n id="5" p="72 -40"/>
            <b id="6" B="3" E="4"/><b id="7" B="4" E="5"/></fragment></page></CDXML>"#
        )
    };
    for (align, sign) in [("Below", 1.), ("Above", -1.)] {
        let d = parse(&label(align));
        let marks = crate::labeltext::marks(&d, 1).expect("written label");
        let span = |t: &str| {
            marks.iter().find_map(|m| match m {
                crate::render::Mark::CaptionSpan(s) if s.text.contains(t) => Some(s.p),
                _ => None,
            })
        };
        let (n, h) = (span("N").unwrap(), span("H").unwrap());
        // One stacked-label line apart (0.83 em in ChemDraw's files, R9-V),
        // and the H sits over or under the N.
        assert!(((h.y - n.y) * sign - 8.3).abs() < 0.5, "{align}: {n:?} {h:?}");
        assert!((h.x - n.x).abs() < 2., "{align}: {n:?} {h:?}");
        // The N stays where ChemDraw wrote it.
        assert!((n.x - 44.4).abs() < 0.5 && (n.y - 4.).abs() < 4., "{align}: {n:?}");
    }
}

#[test]
fn a_group_with_a_generic_r_keeps_its_label() {
    let xml = r#"<CDXML BondLength="48"><page id="1"><fragment id="2">
        <n id="3" p="0 0"/>
        <n id="4" p="48 0" NodeType="Fragment"><fragment id="5"><n id="6" p="48 0" Element="8"/><n id="7" p="72 0" NodeType="GenericNickname" GenericNickname="R"/><n id="8" p="24 0" NodeType="ExternalConnectionPoint"/><b id="9" B="6" E="7"/><b id="10" B="8" E="6"/></fragment><t p="44 4"><s font="3" size="10" face="96">OR</s></t></n>
        <b id="11" B="3" E="4"/></fragment></page></CDXML>"#;
    let d = parse(xml);
    assert_eq!(d.atoms.len(), 2, "{:?}", d.atoms.iter().map(|a| &a.e).collect::<Vec<_>>());
    assert_eq!(d.atoms[1].e, "OR");
}

#[test]
fn bonds_next_to_a_coloured_carbon_keep_chemdraws_colour() {
    let xml = r#"<CDXML BondLength="48"><colortable><color r="1" g="1" b="1"/><color r="0" g="0" b="0"/><color r="1" g="0" b="0"/></colortable><page id="1"><fragment id="2">
        <n id="3" p="0 0"/><n id="4" p="40 20" color="4"/><n id="5" p="80 0"/>
        <b id="6" B="3" E="4"/><b id="7" B="4" E="5"/></fragment></page></CDXML>"#;
    let red = |d: &Doc| {
        d.base_marks(true).iter().any(|m| match m {
            crate::render::Mark::Path(_, pen) => pen.rgb == [255, 0, 0],
            crate::render::Mark::Line(..) => false,
            _ => false,
        })
    };
    let d = parse(xml);
    assert!(d.display.plain_bonds);
    assert!(!red(&d), "ChemDraw draws these bonds black");
    // Saved and read again, the drawing keeps ChemDraw's look.
    let again = parse(&d.cdxml());
    assert!(again.display.plain_bonds && !red(&again));
    // A drawing made in Bondpaper keeps its half-coloured bonds.
    let mut own = d.clone();
    own.display.plain_bonds = false;
    assert!(red(&own));
    assert!(!parse(&own.cdxml()).display.plain_bonds);
}

#[test]
fn an_outer_plasmid_region_sits_at_its_offset() {
    // Ring radius 60 pt; the region is drawn 57 pt further out (offset
    // 3112 in ChemDraw's units), as its own frame says.
    let xml = r#"<CDXML BondLength="48"><page id="1"><plasmidmap id="2" p="200 200" RingRadius="3932160" NumberBasePairs="100">
        <t p="200 200" Visible="no"><s font="3" size="12">100bp</s></t>
        <plasmidregion id="3" RegionStart="1" RegionEnd="25" RegionOffset="3112" LineWidth="2" ArrowShaftSpacing="1000" Center3D="200 200 0" MajorAxisEnd3D="317 200 0"/>
        </plasmidmap></page></CDXML>"#;
    let d = parse(xml);
    let f = &d.figures[0];
    let Some(crate::bioshapes::Bio::Plasmid(m)) = f.bio.as_deref() else { panic!("no map") };
    let ring = f.x.length();
    assert!((ring + m.regions[0].offset - 117.).abs() < 0.5, "{ring} {}", m.regions[0].offset);
    // Its hidden title is kept but not drawn.
    assert!(!d.base_marks(true).iter().any(|m| matches!(m, crate::render::Mark::Text(_, t, ..) if t == "100bp")));
    assert!(d.cdxml().contains("100bp"));
    // The offset is written back in the same units.
    assert!(d.cdxml().contains(r#"RegionOffset="3112""#), "{}", d.cdxml());
}

/// Two rows of labelled residues: C1–C4 bridged on the lower row, C2 bridged
/// to the upper row.
const BRIDGES: &str = r#"<CDXML BondLength="30"><page id="1"><fragment id="2">
    <n id="3" p="0 100" Element="16"/><n id="4" p="30 100" Element="16"/><n id="5" p="60 100" Element="8"/><n id="6" p="90 100" Element="16"/>
    <n id="7" p="30 40" Element="16"/>
    <b id="8" B="3" E="4"/><b id="9" B="4" E="5"/><b id="10" B="5" E="6"/>
    <b id="11" B="3" E="6" Connectivity="Bridged" HashSpacing="15"/>
    <b id="12" B="4" E="7" Connectivity="Bridged" HashSpacing="15"/>
    </fragment></page></CDXML>"#;

#[test]
fn a_bridge_along_a_row_is_drawn_as_a_bracket() {
    let d = parse(BRIDGES);
    assert!(d.meta(3).bridged && d.meta(4).bridged && !d.meta(0).bridged);
    let g = crate::bonds::Graph::new(&d);
    let marks = crate::bonds::bond_marks(&d, &g, 3, &|_| true);
    let pts: Vec<_> = marks
        .iter()
        .flat_map(|m| match m {
            crate::render::Mark::Line(a, b) => vec![*a, *b],
            _ => vec![],
        })
        .collect();
    assert_eq!(pts.len(), 6);
    let row = d.atoms[0].p.y;
    // Three strokes, none on the row itself; the bridge goes under the
    // row, away from the bond that leaves it upwards.
    assert!(pts.iter().all(|p| p.y > row + 1.), "{pts:?}");
    // As far out as the hash spacing says (15 of 30 = half a bond).
    let far = pts.iter().map(|p| p.y - row).fold(0., f32::max);
    let half = (d.atoms[1].p.x - d.atoms[0].p.x) * 0.5;
    assert!((far - half).abs() < 0.5, "{far} {half}");
    // The bond to the other row stays a straight line.
    let other = crate::bonds::bond_marks(&d, &g, 4, &|_| true);
    assert_eq!(other.len(), 1);
    // Written back as ChemDraw wrote it.
    let again = parse(&d.cdxml());
    assert!(again.meta(3).bridged && again.meta(4).bridged && !again.meta(0).bridged);
}

#[test]
fn a_lone_bridge_goes_over_its_row() {
    let xml = BRIDGES.replace(r#"<b id="12" B="4" E="7" Connectivity="Bridged" HashSpacing="15"/>"#, "");
    let d = parse(&xml);
    let g = crate::bonds::Graph::new(&d);
    let marks = crate::bonds::bond_marks(&d, &g, 3, &|_| true);
    let row = d.atoms[0].p.y;
    assert!(marks.iter().all(|m| match m {
        crate::render::Mark::Line(a, b) => a.y < row - 1. && b.y < row - 1.,
        _ => false,
    }));
}
