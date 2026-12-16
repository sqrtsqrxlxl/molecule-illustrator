//! R4-4 acceptance tests: template colours, orbital variants and presets.
//! (Clean Up of cages: `crate::cage`; paper sizes and scaling:
//! `crate::pagesize`; palettes and notes: `crate::template_sets`,
//! `crate::catalog`.)
use crate::{
    editor::{Editor, Tool},
    figures::FigureKind,
    model::*,
};
use eframe::egui::vec2;

fn red_template() -> Doc {
    let mut t = Doc::from_smiles("C1CCCCC1").unwrap();
    t.atoms[0].color = Some([255, 0, 0]);
    *t.meta_mut(1) = BondMeta {
        color: Some([255, 0, 0]),
        ..Default::default()
    };
    t
}

#[test]
fn stamping_a_red_template_adds_red_to_the_palette_once() {
    let mut e = Editor::default();
    e.library.active = red_template();
    for x in [0., 300.] {
        let (d, _) = e.gesture(Tool::Template, vec2(x, 0.), vec2(x, 0.), false);
        e.change(d);
    }
    assert_eq!(e.doc.palette, vec![[255, 0, 0]]);
    // The colour travels with the template.
    assert_eq!(e.doc.atoms.iter().filter(|a| a.color == Some([255, 0, 0])).count(), 2);
    assert_eq!((0..e.doc.bonds.len()).filter(|&i| e.doc.meta(i).color.is_some()).count(), 2);
    // Fusing onto a bond keeps the colours too.
    let mut f = Editor::default();
    f.doc.ring(vec2(0., 0.), 6, false);
    f.library.active = red_template();
    let (a, b) = (f.doc.atoms[0].p, f.doc.atoms[1].p);
    let mid = (a + b) * 0.5;
    let out = mid + mid.normalized() * 4.;
    let (d, _) = f.gesture(Tool::Template, out, out, false);
    assert_eq!(d.palette, vec![[255, 0, 0]]);
    // A full palette drops its oldest colour and stays at 20.
    let mut g = Editor::default();
    for k in 0..20u8 {
        crate::colors::add_to_palette(&mut g.doc, [k, k, k]);
    }
    g.library.active = red_template();
    let (d, _) = g.gesture(Tool::Template, vec2(0., 0.), vec2(0., 0.), false);
    assert_eq!(d.palette.len(), 20);
    assert_eq!(d.palette.last(), Some(&[255, 0, 0]));
    assert_eq!(d.palette[0], [1, 1, 1]);
    // Uncoloured templates leave the palette alone.
    let mut h = Editor::default();
    h.library.active = Doc::from_smiles("CCO").unwrap();
    let (d, _) = h.gesture(Tool::Template, vec2(0., 0.), vec2(0., 0.), false);
    assert!(d.palette.is_empty());
}

#[test]
fn template_colours_include_highlights_and_fills() {
    let mut t = red_template();
    t.atoms[2].highlight = Some([0, 200, 0]);
    t.ring_fills.push(crate::colors::RingFill {
        atoms: (0..6).collect(),
        rgb: [0, 0, 200],
    });
    assert_eq!(
        crate::templates::template_colors(&t),
        vec![[255, 0, 0], [0, 200, 0], [0, 0, 200]]
    );
    let mut d = Doc::default();
    d.stamp(&t, vec2(0., 0.), vec2(0., 0.));
    assert_eq!(d.ring_fills.len(), 1);
    assert_eq!(d.atoms[2].highlight, Some([0, 200, 0]));
}

#[test]
fn orbital_variants_are_distinct_and_in_the_palette() {
    let group = crate::palette::groups()
        .into_iter()
        .find(|g| g.id == "orbital")
        .unwrap();
    for k in [FigureKind::Dxy, FigureKind::Dz2Ring, FigureKind::Hybrid2] {
        assert!(k.orbital() && k.closed());
        assert!(group.choices.iter().any(|c| matches!(c, crate::palette::Choice::Tool(Tool::Figure(x)) if *x == k)), "{k:?}");
        // Placed on an atom, like the other orbitals.
        let e = Editor {
            doc: Doc::from_smiles("C").unwrap(),
            ..Default::default()
        };
        let p = e.doc.atoms[0].p;
        let (d, _) = e.gesture(Tool::Figure(k), p, p + vec2(0., -40.), false);
        let f = d.figures.last().unwrap();
        assert_eq!(f.kind, k);
        assert!((f.center - p).length() < 1e-3);
        assert!(f.paths().iter().flatten().all(|v| v.is_finite()));
    }
    let lobes = |k: FigureKind| {
        crate::figures::Figure::new(k, vec2(0., 0.), vec2(40., 40.), Default::default())
            .paths()
            .len()
    };
    assert_eq!(lobes(FigureKind::Dxy), 4);
    assert_eq!(lobes(FigureKind::Dz2Ring), 4);
    assert_eq!(lobes(FigureKind::Hybrid2), 1);
    // dxy lobes sit between the axes of the axis-aligned d orbital.
    let tip = |k: FigureKind| {
        let f = crate::figures::Figure::new(k, vec2(-40., -40.), vec2(40., 40.), Default::default());
        let c = f.center;
        let path = &f.paths()[0];
        let far = path
            .iter()
            .max_by(|a, b| (**a - c).length().total_cmp(&(**b - c).length()))
            .copied()
            .unwrap();
        (far - c).angle().to_degrees().rem_euclid(90.)
    };
    assert!((tip(FigureKind::Dxy) - 45.).abs() < 5., "{}", tip(FigureKind::Dxy));
    assert!(tip(FigureKind::DOrbital) < 5. || tip(FigureKind::DOrbital) > 85.);
    // Shaded / Solid apply to the new kinds (the orbital fill buttons).
    let mut d = Doc::default();
    d.figures.push(crate::figures::Figure::new(
        FigureKind::Dz2Ring,
        vec2(0., 0.),
        vec2(40., 40.),
        crate::figures::Pen {
            filled: true,
            opacity: 35,
            ..Default::default()
        },
    ));
    assert!(d.svg(false).contains("fill"));
    // They survive CDXML; dxy is written as the dxy orbital type (with
    // ChemDraw's fill suffix since R8-O: this one is filled).
    let xml = d.cdxml();
    assert!(Doc::parse(&xml, "cdxml").unwrap().figures[0].kind == FigureKind::Dz2Ring);
    d.figures[0].kind = FigureKind::Dxy;
    let xml = d.cdxml();
    assert!(xml.contains(r#"OrbitalType="dxyFilled""#));
    assert_eq!(Doc::parse(&xml, "cdxml").unwrap().figures[0].kind, FigureKind::Dxy);
}

#[test]
fn new_presets_carry_their_values() {
    use crate::docstyle::*;
    for name in [
        "Nature Research",
        "Adv. Synth. Catal.",
        "J. Het. Chem.",
        "Science of Synthesis",
        "New A4 Document",
        "Phytomedicine",
        "Show Terminal Carbon Labels",
    ] {
        let p = preset(name).unwrap_or_else(|| panic!("{name}"));
        let mut d = Doc::from_smiles("CCC(=O)O").unwrap();
        apply_preset(&mut d, p);
        assert!(d.style.valid(), "{name}");
        assert!((mean_bond_pt(&d).unwrap() - p.bond_pt).abs() < 1e-2, "{name}");
        assert_eq!(current_preset(&d.style).map(|q| q.name), Some(name), "{name}");
    }
    let phyto = preset("Phytomedicine").unwrap().style(Default::default());
    assert!((L * phyto.scale - 20.).abs() < 1e-4);
    assert!((phyto.bold * phyto.scale - 1.33).abs() < 1e-3);
    let a4 = preset("New A4 Document").unwrap();
    assert_eq!(a4.paper, Some(crate::style::Paper::A4));
    let s = a4.style(Default::default());
    assert!((s.bold * s.scale - 2.).abs() < 1e-3 && (s.spacing / L - 0.12).abs() < 1e-4);
    // Show Terminal Carbon Labels turns carbon labels on; leaving it for a
    // plain preset turns them off again.
    let mut d = Doc::from_smiles("CCC").unwrap();
    apply_preset(&mut d, preset("Show Terminal Carbon Labels").unwrap());
    assert!(d.style.show_c);
    apply_preset(&mut d, preset("ACS Document 1996").unwrap());
    assert!(!d.style.show_c);
    assert_eq!(current_preset(&d.style).map(|q| q.name), Some("ACS Document 1996"));
}
