//! Round-7 adversarial review: regression tests for bugs found after the
//! R7-1…R7-6 integration.
use crate::model::Doc;
use eframe::egui::Vec2 as V;

/// Dictionary entries that had a wrong structure: the 10-methyl of four
/// androstanes pointed down (C-10 epimers), strychnine had an inverted
/// centre, gibberellic acid lacked its 13-OH (that is GA7) and "glucuronic
/// acid" was a pentose with two hemiacetal carbons. References are
/// standard InChIs of the natural compounds.
#[test]
fn dictionary_steroids_and_natural_products_have_their_natural_configuration() {
    for (name, want) in [
        ("testosterone", "InChI=1S/C19H28O2/c1-18-9-7-13(20)11-12(18)3-4-14-15-5-6-17(21)19(15,2)10-8-16(14)18/h11,14-17,21H,3-10H2,1-2H3/t14-,15-,16-,17-,18-,19-/m0/s1"),
        ("dihydrotestosterone", "InChI=1S/C19H30O2/c1-18-9-7-13(20)11-12(18)3-4-14-15-5-6-17(21)19(15,2)10-8-16(14)18/h12,14-17,21H,3-11H2,1-2H3/t12-,14-,15-,16-,17-,18-,19-/m0/s1"),
        ("androstenedione", "InChI=1S/C19H26O2/c1-18-9-7-13(20)11-12(18)3-4-14-15-5-6-17(21)19(15,2)10-8-16(14)18/h11,14-16H,3-10H2,1-2H3/t14-,15-,16-,18-,19-/m0/s1"),
        ("DHEA", "InChI=1S/C19H28O2/c1-18-9-7-13(20)11-12(18)3-4-14-15-5-6-17(21)19(15,2)10-8-16(14)18/h3,13-16,20H,4-11H2,1-2H3/t13-,14-,15-,16-,18-,19-/m0/s1"),
        ("strychnine", "InChI=1S/C21H22N2O2/c24-18-10-16-19-13-9-17-21(6-7-22(17)11-12(13)5-8-25-16)14-3-1-2-4-15(14)23(18)20(19)21/h1-5,13,16-17,19-20H,6-11H2/t13-,16-,17-,19-,20-,21+/m0/s1"),
        ("gibberellic acid", "InChI=1S/C19H22O6/c1-9-7-17-8-18(9,24)5-3-10(17)19-6-4-11(20)16(2,15(23)25-19)13(19)12(17)14(21)22/h4,6,10-13,20,24H,1,3,5,7-8H2,2H3,(H,21,22)/t10-,11+,12-,13-,16-,17+,18+,19-/m1/s1"),
        ("D-glucuronic acid", "InChI=1S/C6H10O7/c7-1-2(8)4(5(10)11)13-6(12)3(1)9/h1-4,6-9,12H,(H,10,11)/t1-,2-,3+,4-,6?/m0/s1"),
    ] {
        let d = crate::names::resolve(name).unwrap();
        assert_eq!(crate::inchi::inchi(&d).unwrap(), want, "{name}");
    }
}

/// Fuzz seed 70: a Structure Perspective turn of a selection spanning most
/// of the coordinate range gave atoms a depth past 1e6 (beyond what files
/// keep). Such a turn is now refused.
#[test]
fn perspective_turn_of_a_huge_selection_stays_in_range() {
    let mut d = Doc::default();
    let a = d.add(V::new(990_000., 0.), "C");
    let b = d.add(V::new(-990_000., 0.), "C");
    let c = d.add(V::new(-990_000., 40.), "C");
    let f = d.add(V::new(-989_960., 0.), "C");
    d.link(b, c, 1);
    d.link(b, f, 1);
    let mut e = crate::editor::Editor::default();
    e.change(d);
    e.selection.atoms = vec![a, b, c, f];
    e.tool = crate::editor::Tool::Perspective;
    let p = V::new(0., 20.);
    assert!(crate::perspective::inside(&e, p));
    let (out, _) = crate::perspective::gesture(&e, p, p + V::new(180., 0.));
    assert!(out.atoms.iter().all(|a| a.z.abs() < 1e6 && a.p.abs().max_elem() < 1e6));
    // A small selection still turns.
    e.selection.atoms = vec![b, c, f];
    let p = V::new(-990_000., 20.);
    let (out, _) = crate::perspective::gesture(&e, p, p + V::new(60., 0.));
    assert!(out.atoms.iter().any(|a| a.z != 0.));
}

struct Rng(u64);
impl Rng {
    fn next(&mut self) -> u64 {
        self.0 ^= self.0 << 13;
        self.0 ^= self.0 >> 7;
        self.0 ^= self.0 << 17;
        self.0
    }
    fn below(&mut self, n: usize) -> usize {
        (self.next() % n.max(1) as u64) as usize
    }
}

/// Everything a document read from a damaged file passes through.
fn exercise(d: &Doc) {
    let _ = d.marks(true);
    let _ = d.svg(false);
    let _ = crate::imgexport::prims(d, false);
    let _ = crate::eps::write(d, false);
    let _ = crate::emf::write(d, false);
    let _ = crate::savefmt::losses(d, "mol");
    let _ = crate::warnings::check(d);
    if let Ok(b) = Doc::parse(&d.cdxml(), "cdxml") {
        let _ = b.marks(true);
    }
    if let Ok(b) = d.to_cdx() {
        let _ = Doc::from_cdx(&b);
    }
}

/// SPC files with flipped, cut or replaced bytes never panic, and what
/// they open as draws and saves.
#[test]
fn damaged_spc_files_never_panic() {
    use crate::spc::write::{spc, Sub};
    let ys: Vec<f64> = (0..300).map(|i| ((i as f64) * 0.05).sin().abs()).collect();
    let xs: Vec<f32> = (0..40).map(|i| 10. + i as f32).collect();
    let seeds = [
        spc(0, 4, 1, 2, 4000., 400., "IR", None, false, None, &[Sub { xs: None, ys: ys.clone() }]),
        spc(0, 4, 1, 128, 4000., 400., "IR int", Some(15), false, None, &[Sub { xs: None, ys: ys.clone() }]),
        spc(0, 4, 1, 2, 4000., 400., "IR short", Some(3), true, None, &[Sub { xs: None, ys: ys.clone() }]),
        spc(0x40, 9, 9, 13, 0., 0., "MS", None, false, None, &[Sub { xs: Some(xs.clone()), ys: ys[..40].to_vec() }, Sub { xs: Some(xs.clone()), ys: ys[1..41].to_vec() }]),
        spc(0, 7, 3, 2, 0., 0., "UV", None, false, Some(&xs), &[Sub { xs: None, ys: ys[..40].to_vec() }, Sub { xs: None, ys: ys[2..42].to_vec() }]),
    ];
    let mut r = Rng(0x5EED_5EED_1234_5677);
    let mut opened = 0;
    for round in 0..3000 {
        let mut b = seeds[round % seeds.len()].clone();
        for _ in 0..1 + r.below(6) {
            if b.is_empty() {
                break;
            }
            let k = if r.below(3) == 0 { r.below(32.min(b.len())) } else { r.below(b.len()) };
            match r.below(5) {
                0 => b[k] = r.next() as u8,
                1 => b[k] ^= 1 << r.below(8),
                2 => b.truncate(k),
                3 => b[k] = [0, 0xFF, 0x7F, 0x80][r.below(4)],
                _ => {
                    // A NaN, infinity or huge value in a float field.
                    let v: [u8; 4] = [f32::NAN, f32::INFINITY, 1e38, -0.0][r.below(4)].to_le_bytes();
                    let k = k.min(b.len().saturating_sub(4));
                    if b.len() >= 4 {
                        b[k..k + 4].copy_from_slice(&v)
                    }
                }
            }
        }
        if let Ok(d) = crate::spc::doc_from_spc(&b) {
            opened += 1;
            exercise(&d);
        }
    }
    assert!(opened > 100, "{opened}");
}

/// Hand-written CDXML holding every round-7 attribute and object (R7-1
/// display attributes, R7-6 spectrum integrals and overlays, plasmid map),
/// with attribute values replaced by hostile ones, never panics.
#[test]
fn hostile_round_7_attribute_values_never_panic() {
    let mut base = Doc::parse(crate::tests_r7_1::FIXTURE, "cdxml").unwrap();
    let spec = crate::spectrum::doc_from_jcamp(include_str!("../tests/fixtures/spectra/acetophenone_ms.jdx")).unwrap();
    let mut e = crate::editor::Editor::default();
    e.change(base.clone());
    e.insert_doc(spec);
    let i = e.doc.figures.iter().position(|f| f.spectrum.is_some()).unwrap();
    {
        let mut d = e.doc.clone();
        let s = d.figures[i].spectrum.as_deref_mut().unwrap();
        let (lo, hi) = (s.x_first, s.x_first + s.x_step * 20.);
        crate::spectrum_ext::add_integral(s, lo, hi);
        let other = s.clone();
        crate::spectrum_ext::add_overlays(s, &[other]);
        e.change(d);
    }
    let (d, _) = e.gesture(crate::editor::Tool::Plasmid, V::new(500., 500.), V::new(560., 500.), false);
    e.change(d);
    base = e.doc.clone();
    let xml = base.cdxml();
    // Every attribute value in the file.
    let mut spots = vec![];
    let bytes = xml.as_bytes();
    let mut k = 0;
    while let Some(off) = xml[k..].find("=\"") {
        let start = k + off + 2;
        let Some(len) = xml[start..].find('"') else { break };
        spots.push((start, start + len));
        k = start + len;
    }
    assert!(spots.len() > 100);
    let hostile = ["nan", "inf", "-1", "1e39", "", "0", "65535", "4294967296", "-2147483648", "1 2", "Below", "yes", "x", "999999999999", "3 4 5 6 7 8 9", "1e-45"];
    let mut r = Rng(0x0BAD_F00D_DEAD_BEEF);
    for _ in 0..4000 {
        let mut s = String::with_capacity(xml.len());
        let mut at = 0;
        for _ in 0..1 + r.below(3) {
            let (a, b) = spots[r.below(spots.len())];
            if a < at {
                continue;
            }
            s.push_str(std::str::from_utf8(&bytes[at..a]).unwrap());
            s.push_str(hostile[r.below(hostile.len())]);
            at = b;
        }
        s.push_str(&xml[at..]);
        if let Ok(d) = Doc::parse(&s, "cdxml") {
            exercise(&d);
        }
    }
}

/// Text the round-7 writers put in CDXML (autonumber format, residue tags,
/// SPC titles and overlay names, plasmid markers) is escaped: the file
/// stays well-formed for ChemDraw/ChemScript and reads back the same.
#[test]
fn round_7_text_with_markup_characters_writes_well_formed_cdxml() {
    let nasty = "a\"<b>&'c\u{1}\u{7f}é";
    let mut d = Doc::parse(crate::tests_r7_1::FIXTURE, "cdxml").unwrap();
    d.display.rxn_format = Some(format!("{nasty}#"));
    d.display.tags[0].text = nasty.into();
    d.display.tags[0].name = nasty.into();
    let mut memo = b"Title \"<&>'".to_vec();
    memo.push(1);
    let memo = String::from_utf8_lossy(&memo).to_string();
    let ys: Vec<f64> = (0..50).map(|i| f64::from(i % 7)).collect();
    let b = crate::spc::write::spc(0, 4, 1, 2, 4000., 400., &memo, None, false, None, &[crate::spc::write::Sub { xs: None, ys: ys.clone() }, crate::spc::write::Sub { xs: None, ys }]);
    let spec = crate::spc::doc_from_spc(&b).unwrap();
    let mut e = crate::editor::Editor::default();
    e.change(d);
    e.insert_doc(spec);
    let (d, _) = e.gesture(crate::editor::Tool::Plasmid, V::new(500., 500.), V::new(560., 500.), false);
    e.change(d);
    if let Some(i) = e.doc.figures.iter().position(|f| crate::plasmid_edit::map_of(f).is_some()) {
        let mut d = e.doc.clone();
        let f = &mut d.figures[i];
        if crate::plasmid_edit::map_of(f).is_some_and(|m| !m.markers.is_empty()) {
            crate::plasmid_edit::set_marker_text(f, 0, nasty);
        }
        e.change(d);
    }
    let xml = e.doc.cdxml();
    roxmltree::Document::parse(&xml).unwrap_or_else(|err| panic!("{err}"));
    let back = Doc::parse(&xml, "cdxml").unwrap();
    assert_eq!(back.display.tags.len(), 1);
    assert_eq!(back.figures.len(), e.doc.figures.len());
    let cdx = e.doc.to_cdx().unwrap();
    let back = Doc::from_cdx(&cdx).unwrap();
    assert_eq!(back.figures.len(), e.doc.figures.len());
}

/// Fuzz seed 300: the reaction step Bondpaper writes to carry atom maps
/// came back from CDXML/CDX as a stored ChemDraw step, freezing the
/// reaction roles of Bondpaper's own file (a molecule moved onto the other
/// side of the arrow afterwards kept its old role in the next save).
#[test]
fn computed_map_steps_do_not_come_back_as_stored_steps() {
    let d = Doc::from_smiles("[CH3:1][C:2](=[O:3])[OH:4].[OH:5][CH2:6][CH3:7]>>[CH3:1][C:2](=[O:3])[O:5][CH2:6][CH3:7].[OH2:4]").unwrap();
    assert!(d.schemes.is_empty());
    let xml = d.cdxml();
    assert!(xml.contains("ReactionStepAtomMap="));
    for back in [Doc::parse(&xml, "cdxml").unwrap(), Doc::from_cdx(&d.to_cdx().unwrap()).unwrap()] {
        assert!(back.schemes.is_empty(), "{:?}", back.schemes);
        assert_eq!(back.atoms.iter().filter(|a| a.map != 0).count(), 14);
    }
    // A ChemDraw step without the mark is still stored.
    let chemdraw = xml.replace(r#" BondpaperComputed="yes""#, "");
    assert_eq!(Doc::parse(&chemdraw, "cdxml").unwrap().schemes.len(), 1);
}

/// Show Terminal/Non-Terminal Carbon Labels counted each carbon's bonds by
/// scanning every bond, per atom and per frame (quadratic: 87 ms a frame
/// for 5,000 atoms against 7 ms without the flags). Degrees are now
/// counted once per pass; terminal and inner carbons still differ.
#[test]
fn carbon_label_flags_cost_linear_time() {
    let mut d = Doc::from_smiles("CC(C)C").unwrap();
    d.display.terminal_c = true;
    let deg = crate::cdxml_attrs::carbon_degrees(&d);
    assert_eq!(deg, vec![1, 3, 1, 1]);
    assert!(crate::cdxml_attrs::carbon_shown(&d, 0, &deg) && !crate::cdxml_attrs::carbon_shown(&d, 1, &deg));
    d.display.terminal_c = false;
    assert!(crate::cdxml_attrs::carbon_degrees(&d).is_empty());
    // 4,000 carbons in chains: the flags cost a small multiple of a plain
    // frame (the labels themselves), not a quadratic scan.
    let mut big = Doc::default();
    for k in 0..40 {
        let chain = Doc::from_smiles(&format!("C{}", "CC(C)".repeat(33))).unwrap();
        let off = big.atoms.len();
        for mut a in chain.atoms {
            a.p.y += 200. * k as f32;
            big.atoms.push(a)
        }
        for b in chain.bonds {
            big.bonds.push(crate::model::Bond(b.0 + off, b.1 + off, b.2))
        }
    }
    let best = |d: &Doc| {
        (0..4)
            .map(|_| {
                let t = std::time::Instant::now();
                let _ = d.base_marks(false);
                t.elapsed().as_secs_f64()
            })
            .fold(f64::INFINITY, f64::min)
    };
    let plain = best(&big);
    big.display.terminal_c = true;
    big.display.nonterminal_c = true;
    let flags = best(&big);
    assert!(flags < plain * 8. + 0.01, "{plain} s plain, {flags} s with carbon labels");
}

/// Fuzz seed 368: a gel of the smallest width in a drawing whose bond
/// length is longer than L shrank below the minimum when read back
/// (scaled by L / BondLength) and was dropped from Bondpaper's own CDXML.
#[test]
fn smallest_gel_survives_cdxml_with_long_bonds() {
    let mut d = Doc::default();
    d.style.bond_length = 60.;
    let mut g = crate::gel::Gel::new(V::new(10., 10.), 1);
    g.size = V::new(20., 80.);
    assert!(g.valid());
    d.gels.push(g);
    let xml = d.cdxml();
    assert_eq!(crate::savefmt::unread_cdxml(&xml), None);
    assert_eq!(Doc::parse(&xml, "cdxml").unwrap().gels.len(), 1);
    assert_eq!(Doc::from_cdx(&d.to_cdx().unwrap()).unwrap().gels.len(), 1);
}

/// Fuzz seed 505: Link Node 1–2 on a 70-atom selection gave a drawing with
/// more sites than the enumeration depth limit. Every branch was cut at the
/// limit and Expand Generic Structure walked all 2^64 of them (the editor
/// hung). The walk now stops after a bounded number of cut branches.
#[test]
fn expanding_more_link_nodes_than_the_depth_limit_stops() {
    let mut d = Doc::from_smiles(&"C".repeat(70)).unwrap();
    for a in &mut d.atoms {
        a.link = Some((1, 2))
    }
    let t = std::time::Instant::now();
    let (docs, _, notes) = crate::enumerate::expand(&d, 20);
    assert!(t.elapsed().as_secs_f64() < 10., "{:?}", t.elapsed());
    assert!(docs.is_empty());
    assert!(notes.iter().any(|n| n.contains("stopped")), "{notes:?}");
    // SDF export runs the same walk and reaches the end.
    let mut ex = crate::enumerate::Expander::new(&d);
    assert!(ex.next().is_none());
    assert_eq!(ex.progress(), 1.);
}
