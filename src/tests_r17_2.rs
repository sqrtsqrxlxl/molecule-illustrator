//! R17-2: strand rows spaced by label width.
//!
//! - Paste Special ▸ HELM of fixture 44's HELM and of a 20-mer LNA / MOE /
//!   phosphorothioate gapmer draws no label over another (the letters of
//!   `Doc::base_marks`, measured by `strand_layout::ink`), and Clean Up
//!   Biopolymer keeps them apart and where they are.
//! - Short labels (fixtures 41a/41b, the peptide rows) keep their residue
//!   positions within 0.01 bond length.
//! - A BLOB at a chain end sits past the widened end label.
//! - `bio_forms::infer_layout` still reads Linear Peptide and line breaks
//!   back from a strand of wide labels.
//!
//! The LNA, MOE and 5-methylcytosine monomers are the hand-written ones of
//! `tests_r15_3`; fixture 44 is the lead's own ChemDraw file.
use crate::biopoly;
use crate::commands::Cmd;
use crate::editor::Editor;
use crate::model::Doc;
use crate::render::Mark;
use eframe::egui::{vec2, Rect, Vec2 as V};

fn authored() -> std::path::PathBuf {
    std::path::PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("tests/fixtures/chemdraw_authored")
}

pub(crate) const FIXTURE_44: &str = "RNA1{[LR](A)[sP].[MOE](T)[sP].[dR](C)[sP].[mR](G)P.[fR](U)}$$$$V2.0";

/// A 5-10-5 gapmer: MOE (and LNA) wings with 5-methylcytosine, a
/// phosphorothioate DNA gap, a phosphodiester in the 3' wing.
pub(crate) fn gapmer() -> String {
    let wing5 = ["[MOE]([5meC])[sP]", "[MOE](T)[sP]", "[LR](A)[sP]", "[MOE](G)[sP]", "[LR]([5meC])[sP]"];
    let gap = ["[dR](T)[sP]", "[dR](G)[sP]", "[dR](C)[sP]", "[dR](A)[sP]", "[dR](T)[sP]", "[dR](T)[sP]", "[dR](G)[sP]", "[dR](A)[sP]", "[dR](C)[sP]", "[dR](G)[sP]"];
    let wing3 = ["[MOE](A)P", "[LR](G)[sP]", "[MOE]([5meC])[sP]", "[MOE](T)[sP]", "[MOE](A)"];
    let body: Vec<&str> = wing5.iter().chain(gap.iter()).chain(wing3.iter()).copied().collect();
    format!("RNA1{{{}}}$$$$V2.0", body.join("."))
}

fn session() {
    crate::monomer_libs::reset_test_state();
    crate::tests_r15_3::install();
}

/// Fixture 44's own session: its monomers come with the file.
fn session44() {
    crate::monomer_libs::reset_test_state();
    Doc::parse(&std::fs::read_to_string(authored().join("44_helm_modified_strand.cdxml")).unwrap(), "cdxml").unwrap();
}

fn paste(helm: &str) -> Doc {
    let mut e = Editor::default();
    e.paste_text(Cmd::PasteHelm, helm).unwrap_or_else(|err| panic!("{helm}: {err}"));
    assert!(e.error.is_none(), "{helm}: {:?}", e.error);
    e.doc
}

/// Residue positions relative to the first residue (Clean Up and a file
/// may move the whole strand).
fn residues(d: &Doc) -> Vec<V> {
    let c = biopoly::chains(d).into_iter().next().expect("a chain");
    let p0 = d.atoms[c.residues[0]].p;
    c.residues.iter().map(|&i| d.atoms[i].p - p0).collect()
}

/// Each label's letters as `Doc::base_marks` paints them, owned by the
/// chain atom whose label they are. Fails when the layout measured a mark
/// the drawing does not paint at that place.
fn painted_inks(d: &Doc) -> Vec<(usize, Vec<Rect>)> {
    let marks = d.base_marks(false);
    let texts: Vec<(V, String, f32)> = marks
        .iter()
        .filter_map(|m| match m {
            Mark::Text(p, t, s, _) => Some((*p, t.clone(), *s)),
            Mark::CaptionSpan(s) => Some((s.p, s.text.clone(), s.size)),
            _ => None,
        })
        .collect();
    let termini = crate::bio_display::termini_texts(d);
    let mut out = vec![];
    for c in biopoly::chains(d) {
        for i in c.atoms() {
            let ink = crate::strand_layout::ink(d, i, &termini);
            assert!(!ink.is_empty(), "atom {i} ({}) has no letters", d.atoms[i].e);
            // Every letter box lies inside a text mark painted for the
            // drawing (same text run, so the same place).
            for r in &ink {
                let r = r.translate(d.atoms[i].p);
                let inside = texts.iter().any(|(p, t, s)| {
                    let w: f32 = crate::captions::advances(t, 0, *s, None).iter().sum();
                    let x0 = if marks.iter().any(|m| matches!(m, Mark::CaptionSpan(c) if c.p == *p && &c.text == t)) { p.x } else { p.x - w / 2. };
                    r.min.x >= x0 - 0.01 && r.max.x <= x0 + w + 0.01 && (r.center().y - p.y).abs() <= s * 0.6
                });
                assert!(inside, "a letter box of {} at {r:?} is not painted", d.atoms[i].e);
            }
            out.push((i, ink.iter().map(|r| r.translate(d.atoms[i].p)).collect()));
        }
    }
    out
}

/// Pairs of chain labels whose letters overlap.
fn overlapping(d: &Doc) -> Vec<(String, String)> {
    let inks = painted_inks(d);
    let mut out = vec![];
    for x in 0..inks.len() {
        for y in x + 1..inks.len() {
            let hit = inks[x].1.iter().any(|a| inks[y].1.iter().any(|b| a.intersects(*b) && a.intersect(*b).area() > 1e-3));
            if hit {
                out.push((d.atoms[inks[x].0].e.clone(), d.atoms[inks[y].0].e.clone()))
            }
        }
    }
    assert_eq!(out.is_empty(), crate::strand_layout::overlaps(d).is_empty());
    out
}

/// Horizontal advance boxes of two labels clear each other: no letter of
/// one is drawn over the other's text run (the plain, not the ink, test),
/// for two neighbours whose labels hold brackets.
fn runs_apart(d: &Doc, a: usize, b: usize) -> bool {
    let termini = crate::bio_display::termini_texts(d);
    let span = |i: usize| {
        let ink = crate::strand_layout::ink(d, i, &termini);
        let r = ink.iter().fold(Rect::NOTHING, |acc, r| acc.union(*r)).translate(d.atoms[i].p);
        (r.min.x, r.max.x)
    };
    let (x, y) = (span(a), span(b));
    x.1 <= y.0 || y.1 <= x.0
}

#[test]
fn fixture_44_paste_draws_no_label_over_another() {
    session44();
    let d = paste(FIXTURE_44);
    let labels: Vec<String> = biopoly::chains(&d)[0].residues.iter().map(|&i| d.atoms[i].e.clone()).collect();
    assert!(labels.iter().any(|l| l.contains("MOE(T)")), "{labels:?}");
    assert_eq!(overlapping(&d), Vec::<(String, String)>::new());
    // Neighbours with bracketed labels are side by side, not interleaved.
    let c = &biopoly::chains(&d)[0];
    for w in c.residues.windows(2) {
        if d.atoms[w[0]].e.contains('(') && d.atoms[w[1]].e.contains('(') {
            assert!(runs_apart(&d, w[0], w[1]), "{} / {}", d.atoms[w[0]].e, d.atoms[w[1]].e);
        }
    }
    // Clean Up Biopolymer keeps them apart and where they are.
    let before = residues(&d);
    let mut e2 = d.clone();
    biopoly::clean_up(&mut e2).unwrap();
    assert_eq!(overlapping(&e2), Vec::<(String, String)>::new());
    for (a, b) in before.iter().zip(residues(&e2)) {
        assert!((*a - b).length() < 0.01 * d.bond_length(), "clean up moved a residue {a:?} -> {b:?}");
    }
    crate::monomer_libs::reset_test_state();
}

#[test]
fn twenty_mer_gapmer_paste_and_clean_up_draw_no_label_over_another() {
    session();
    let h = gapmer();
    let d = paste(&h);
    let c = biopoly::chains(&d).into_iter().next().unwrap();
    assert_eq!(c.len(), 20, "{h}");
    let labels: Vec<&str> = c.residues.iter().map(|&i| d.atoms[i].e.as_str()).collect();
    assert!(labels.iter().any(|l| l.contains("MOE(5meC)")), "{labels:?}");
    assert_eq!(overlapping(&d), Vec::<(String, String)>::new(), "{labels:?}");
    // One row, left to right, every residue at least a residue step on.
    let s = biopoly::step(&d);
    let ps = residues(&d);
    for w in ps.windows(2) {
        assert!(w[1].x - w[0].x >= s - 1e-3, "{ps:?}");
    }
    // The row is wider than the plain one: the labels needed the room.
    assert!(ps[19].x - ps[0].x > 19. * s + 1., "{ps:?}");
    // Clean Up Biopolymer after the user moved residues about.
    let mut moved = d.clone();
    for (k, &i) in c.residues.iter().enumerate() {
        moved.atoms[i].p += vec2((k % 3) as f32 * -9., (k % 2) as f32 * 7.)
    }
    assert!(!overlapping(&moved).is_empty(), "the shuffle should make labels collide");
    biopoly::clean_up(&mut moved).unwrap();
    assert_eq!(overlapping(&moved), Vec::<(String, String)>::new());
    for (a, b) in ps.iter().zip(residues(&moved)) {
        assert!((*a - b).length() < 0.01 * d.bond_length(), "clean up: {a:?} -> {b:?}");
    }
    // Copy As HELM is untouched by the layout.
    let e = Editor { doc: d.clone(), ..Default::default() };
    assert_eq!(e.copy_as_text(Cmd::CopyHelm).unwrap(), h);
    crate::monomer_libs::reset_test_state();
}

/// The rows as `layout_rows` put them before R17-2, relative to the first
/// residue: one residue step apart, zig-zag ±0.22 step.
fn plain_rows(d: &Doc, n: usize) -> Vec<V> {
    let s = biopoly::step(d);
    let disp = crate::bio_display::of_chain(d, &biopoly::chains(d)[0]);
    assert!(!disp.linear && n <= disp.wrap as usize);
    let rise = if disp.zigzag { s * 0.22 } else { 0. };
    let up = |k: usize| if k.is_multiple_of(2) { -rise } else { rise };
    (0..n).map(|k| vec2(k as f32 * s, up(k) - up(0))).collect()
}

#[test]
fn short_labels_keep_their_places() {
    session();
    let rows = [
        ("41a_helm_dna", "RNA1{[dR](A)P.[dR](C)P.[dR](G)P.[dR](T)P.[dR](A)P.[dR](C)}$$$$V2.0"),
        ("41b_helm_rna", "RNA1{R(A)P.R(C)P.R(G)P.R(U)P.R(A)P.R(C)}$$$$V2.0"),
        ("peptide", "PEPTIDE1{A.G.C.K.D.L.F.Y.W.S.T.N.Q.E.R.H.M.I.V.P}$$$$V2.0"),
        ("41c", "PEPTIDE1{C.[dA].[Aib].K.D.C}$$$$V2.0"),
    ];
    for (name, helm) in rows {
        let d = paste(helm);
        let ps = residues(&d);
        let want = plain_rows(&d, ps.len());
        for (k, (p, w)) in ps.iter().zip(&want).enumerate() {
            let got = *p;
            assert!((got - *w).length() <= 0.01 * d.bond_length(), "{name}: residue {k} at {got:?}, was {w:?}");
        }
        // The termini (the 3' H sat on the last label) clear them too.
        assert_eq!(overlapping(&d), Vec::<(String, String)>::new(), "{name}");
        let ch = biopoly::chains(&d).into_iter().next().unwrap();
        if let Some(t) = ch.c_term {
            let last = d.atoms[*ch.residues.last().unwrap()].p;
            let out = d.atoms[t].p.x - last.x - biopoly::step(&d);
            assert!((-1e-3..0.3 * d.bond_length()).contains(&out), "{name}: {out}");
        }
        // Clean Up leaves them there too.
        let mut c = d.clone();
        biopoly::clean_up(&mut c).unwrap();
        for (a, b) in ps.iter().zip(residues(&c)) {
            assert!((*a - b).length() <= 0.01 * d.bond_length(), "{name}: clean up {a:?} -> {b:?}");
        }
    }
    crate::monomer_libs::reset_test_state();
}

#[test]
fn termini_clear_the_end_labels() {
    session44();
    // Fixture 44: the 5' H used to sit on `LR(A)` and the 3' H on `fR(U)`.
    let d = paste(FIXTURE_44);
    let c = biopoly::chains(&d).into_iter().next().unwrap();
    assert!(c.n_term.is_some() && c.c_term.is_some());
    assert_eq!(overlapping(&d), Vec::<(String, String)>::new());
    let s = biopoly::step(&d);
    let first = d.atoms[c.residues[0]].p;
    let last = d.atoms[*c.residues.last().unwrap()].p;
    // Still beside their ends, at least a residue step out.
    let (n, t) = (d.atoms[c.n_term.unwrap()].p, d.atoms[c.c_term.unwrap()].p);
    assert!(first.x - n.x >= s - 1e-3 && (n.y - first.y).abs() < 1e-3, "{n:?} {first:?}");
    assert!(t.x - last.x >= s - 1e-3 && (t.y - last.y).abs() < 1e-3, "{t:?} {last:?}");
    crate::monomer_libs::reset_test_state();
}

#[test]
fn end_blob_follows_the_widened_end() {
    session();
    for helm in [
        "RNA1{[MOE](A)[sP].[LR](T)[sP].[MOE]([5meC])}|BLOB1{Bead}$RNA1,BLOB1,7:R2-?:?$$$V2.0",
        "PEPTIDE1{A.G.C}|BLOB1{Bead}$PEPTIDE1,BLOB1,3:R2-?:?$$$V2.0",
    ] {
        let d = paste(helm);
        let c = biopoly::chains(&d).into_iter().next().unwrap();
        let b = crate::blob_ends::end_blob(&d, &c, true).unwrap_or_else(|| panic!("{helm}: no end BLOB"));
        let check = |d: &Doc, what: &str| {
            let termini = crate::bio_display::termini_texts(d);
            let frame = (d.style.label * 0.15).max(1.);
            let blob = crate::strand_layout::ink(d, b, &termini)
                .iter()
                .fold(Rect::NOTHING, |acc, r| acc.union(*r))
                .expand(frame)
                .translate(d.atoms[b].p);
            for &r in &c.residues {
                for x in crate::strand_layout::ink(d, r, &termini) {
                    let x = x.translate(d.atoms[r].p);
                    assert!(!(x.intersects(blob) && x.intersect(blob).area() > 1e-3), "{helm} {what}: the BLOB box is on {}", d.atoms[r].e);
                }
            }
            let last = d.atoms[*c.residues.last().unwrap()].p;
            let out = d.atoms[b].p - last;
            assert!(out.x > 0. && out.length() >= biopoly::step(d) * 1.6 - 1e-3, "{helm} {what}: the BLOB is past the end");
        };
        let mut d = d;
        biopoly::clean_up(&mut d).unwrap();
        check(&d, "clean up");
        // Moved away and cleaned up: back past the end.
        d.atoms[b].p = d.atoms[c.residues[0]].p;
        biopoly::clean_up(&mut d).unwrap();
        check(&d, "moved and cleaned up");
        assert_eq!(overlapping(&d), Vec::<(String, String)>::new(), "{helm}");
    }
    crate::monomer_libs::reset_test_state();
}

#[test]
fn infer_layout_reads_linear_and_line_breaks_of_wide_strands() {
    session();
    let d0 = paste(&gapmer());
    let c = biopoly::chains(&d0).into_iter().next().unwrap();
    // Linear Peptide.
    let mut d = d0.clone();
    let mut lin = crate::bio_display::of_chain(&d, &c);
    lin.linear = true;
    crate::bio_display::apply_to_chain(&mut d, &c, lin);
    let c = biopoly::chains(&d).into_iter().next().unwrap();
    assert_eq!(overlapping(&d), Vec::<(String, String)>::new());
    crate::bio_display::set_own(&mut d, &c, None);
    assert!(!crate::bio_display::of_chain(&d, &c).linear);
    crate::bio_forms::infer_layout(&mut d);
    assert!(crate::bio_display::of_chain(&d, &c).linear, "Linear Peptide read back");
    // Line breaks after residues 6 and 13.
    let mut d = d0.clone();
    let c = biopoly::chains(&d).into_iter().next().unwrap();
    for k in [6, 13] {
        crate::bio_display::set_line_break(&mut d, c.residues[k], true)
    }
    biopoly::layout(&mut d, &c);
    assert_eq!(overlapping(&d), Vec::<(String, String)>::new());
    let ys: Vec<f32> = residues(&d).iter().map(|p| p.y).collect();
    assert!(ys[7] > ys[6] + biopoly::step(&d) && ys[14] > ys[13] + biopoly::step(&d), "{ys:?}");
    for k in [6, 13] {
        crate::bio_display::set_line_break(&mut d, c.residues[k], false)
    }
    crate::bio_forms::infer_layout(&mut d);
    let back: Vec<usize> = (0..c.len()).filter(|&k| crate::bio_display::line_break(&d, c.residues[k])).collect();
    assert_eq!(back, vec![6, 13]);
    // A plain wide strand reads as neither.
    let mut plain = d0.clone();
    crate::bio_forms::infer_layout(&mut plain);
    let c = biopoly::chains(&plain).into_iter().next().unwrap();
    assert!(!crate::bio_display::of_chain(&plain, &c).linear);
    assert!(c.residues.iter().all(|&i| !crate::bio_display::line_break(&plain, i)));
    crate::monomer_libs::reset_test_state();
}

#[test]
fn saved_and_reopened_wide_strand_keeps_its_places() {
    session();
    let d = paste(&gapmer());
    let before = residues(&d);
    for back in [Doc::parse(&d.cdxml(), "cdxml").unwrap(), Doc::from_cdx(&d.to_cdx().unwrap()).unwrap()] {
        let after = residues(&back);
        assert_eq!(after.len(), before.len());
        for (a, b) in before.iter().zip(&after) {
            assert!((*a - *b).length() < 0.01 * d.bond_length(), "{a:?} -> {b:?}");
        }
        assert_eq!(overlapping(&back), Vec::<(String, String)>::new());
    }
    crate::monomer_libs::reset_test_state();
}

#[test]
fn first_clear_steps_past_every_box() {
    let unit = |x0: f32, x1: f32| Rect::from_min_max(emath::pos2(x0, -1.), emath::pos2(x1, 1.));
    let a = [unit(0., 10.)];
    let b = [unit(12., 20.)];
    let fixed: Vec<(V, &[Rect])> = vec![(V::ZERO, &a[..]), (V::ZERO, &b[..])];
    // A box 4 wide starting at 0 must pass both (the gap is too narrow).
    let t = crate::strand_layout::first_clear(&fixed, &[unit(-2., 2.)], vec2(0., 0.), vec2(1., 0.), 0.);
    assert!((t - 22.).abs() < 1e-4, "{t}");
    // One that fits the gap stops there.
    let t = crate::strand_layout::first_clear(&fixed, &[unit(-0.9, 0.9)], vec2(0., 0.), vec2(1., 0.), 0.);
    assert!((t - 10.9).abs() < 1e-4, "{t}");
    // Another level does not block.
    let t = crate::strand_layout::first_clear(&fixed, &[unit(-2., 2.)], vec2(0., 5.), vec2(1., 0.), 3.);
    assert_eq!(t, 3.);
}

#[test]
fn a_residue_renamed_in_place_keeps_linear_and_line_breaks_through_a_file() {
    crate::monomer_libs::reset_test_state();
    let labels: Vec<String> = ["Gly", "Cys", "D-Ala", "Gly", "Ala", "Lys", "Trp"].iter().map(|s| s.to_string()).collect();
    for linear in [true, false] {
        let mut d = biopoly::build(&labels, vec2(0., 0.), &Default::default()).unwrap();
        let c = biopoly::chains(&d)[0].clone();
        let mut disp = crate::bio_display::of_chain(&d, &c);
        disp.linear = linear;
        // Straight rows, so the labels meet their neighbours on one line
        // (Linear Peptide is straight anyway; its zig-zag setting is what
        // tells it from the plain rows).
        disp.zigzag = linear;
        crate::bio_display::apply_to_chain(&mut d, &c, disp);
        let c = biopoly::chains(&d)[0].clone();
        if !linear {
            crate::bio_display::set_line_break(&mut d, c.residues[4], true);
            biopoly::layout(&mut d, &c);
        }
        // The label grows where it stands (as Merge Side Chains names a
        // residue): nothing lays the chain out again.
        let at = c.residues[1];
        let laid_x: Vec<f32> = c.residues.iter().map(|&i| d.atoms[i].p.x).collect();
        assert!(laid_x[2] - laid_x[1] > biopoly::step(&d) + 1., "D-Ala spreads its row: {laid_x:?}");
        d.atoms[at].e = "D-Cys".into();
        let mut again = d.clone();
        biopoly::layout(&mut again, &c);
        assert!(again.atoms[c.residues[2]].p.x - again.atoms[at].p.x > laid_x[2] - laid_x[1] + 1., "D-Cys asks for more room");
        for back in [Doc::parse(&d.cdxml(), "cdxml").unwrap(), Doc::from_cdx(&d.to_cdx().unwrap()).unwrap()] {
            let c = biopoly::chains(&back)[0].clone();
            assert_eq!(crate::bio_display::of_chain(&back, &c).linear, linear);
            let breaks: Vec<usize> = (0..c.len()).filter(|&k| crate::bio_display::line_break(&back, c.residues[k])).collect();
            assert_eq!(breaks, if linear { vec![] } else { vec![4] });
        }
    }
}
