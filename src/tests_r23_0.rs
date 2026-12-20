//! R23-0 acceptance tests: Clean Up and CDXML of a long strand are quick
//! and write what they wrote before.
//!
//! The 100-mer gapmer of `review17_strand_layout_at_extreme_sizes_and_lengths`
//! took 1.5–4 s per CDXML (0.4 s at label sizes 0.01 and 1) and more than
//! 20 s under the parallel suite. Nearly all of it was the expansion's
//! layout (`expansion_layout::tidy`, whose result the configuration check
//! then throws away for this strand), made twice: once for the label nodes
//! (`exchange_labels::Labels`, never used when the strand is written in the
//! monomer form, now made only when a node needs it) and once to check that
//! the monomer form reads back. Inside it, `flip_branches` rebuilt its grid,
//! every branch and the scan for the next clash up to 400 times (now kept
//! while nothing turns), the springs took three `hypot` per spring (now
//! one, the same values), and at label size 1e30 the springs pushed 2221
//! atoms that f32 had put on one point against each other (n² per step; a
//! molecule f32 cannot resolve is now left as placed). Unloaded the CDXML
//! now takes 0.2–0.6 s at every size.
use crate::{editor::Editor, model::*};

/// The 100-mer gapmer of `review17_strand_layout_at_extreme_sizes_and_lengths`.
pub(crate) fn gapmer_100() -> String {
    let long: String = (0..100).map(|k| ["[LR](A)[sP]", "[MOE]([5meC])P", "R(U)[sP]", "[dR](T)P"][k % 4]).collect::<Vec<_>>().join(".");
    format!("RNA1{{{}.R(A)}}$$$$V2.0", long)
}

/// The sizes the review test pastes the strand at.
pub(crate) const SIZES: [f32; 8] = [0.0, 0.01, 1., 10., 72., 400., f32::NAN, 1e30];

/// `helm` pasted at label size `size`, or None when the paste is refused.
pub(crate) fn pasted(helm: &str, size: f32) -> Option<Doc> {
    let mut e = Editor::default();
    e.doc.style.label = size;
    let r = e.paste_text(crate::commands::Cmd::PasteHelm, helm);
    (r.is_ok() && e.error.is_none()).then_some(e.doc)
}

/// Positions (bits) and bond kinds of `d`, to compare layouts exactly.
pub(crate) fn exact(d: &Doc) -> (Vec<(u32, u32)>, Vec<u8>) {
    (d.atoms.iter().map(|a| (a.p.x.to_bits(), a.p.y.to_bits())).collect(), d.bonds.iter().map(|b| b.2).collect())
}

/// Clean Up and CDXML of the gapmer at every size: the time of each step
/// is printed; with `R23_0_DUMP=<dir>` the positions after Clean Up and the
/// CDXML are written per size, to compare two builds byte for byte (the
/// R22 build and this one write the same 16 files). Each step stays under
/// 10 s even under the parallel suite (unloaded: under 1 s).
#[test]
fn r23_0_gapmer_clean_up_and_cdxml_are_quick() {
    crate::monomer_libs::reset_test_state();
    crate::tests_r15_3::install();
    let dump = std::env::var("R23_0_DUMP").ok();
    let helm = gapmer_100();
    for size in SIZES {
        let t = std::time::Instant::now();
        let Some(mut d) = pasted(&helm, size) else {
            eprintln!("size {size}: paste refused");
            continue;
        };
        let paste = t.elapsed();
        let t = std::time::Instant::now();
        crate::biopoly::clean_up(&mut d).unwrap();
        let clean = t.elapsed();
        let t = std::time::Instant::now();
        let xml = d.cdxml();
        let cdxml = t.elapsed();
        eprintln!("size {size}: paste {paste:?} clean up {clean:?} cdxml {cdxml:?}");
        assert!((clean + cdxml).as_secs() < 10, "size {size}: clean up {clean:?} cdxml {cdxml:?}");
        assert!(xml.contains("SequenceType=\"Biopolymer\""), "size {size}: monomer form");
        if let Some(dir) = &dump {
            let pos: String = d.atoms.iter().map(|a| format!("{:08x} {:08x}\n", a.p.x.to_bits(), a.p.y.to_bits())).collect();
            std::fs::write(format!("{dir}/pos_{size}.txt"), pos).unwrap();
            std::fs::write(format!("{dir}/cdxml_{size}.xml"), xml).unwrap();
        }
    }
    crate::monomer_libs::reset_test_state();
}

/// The expansion's layout of the gapmer (2221 atoms, a stretched LNA
/// bridge in every fourth unit) is the same, bit for bit, with
/// `flip_branches` rebuilding everything every round as before R23-0; so is
/// the CDXML. At size 1e30 the expansion is left as placed, which is what
/// the configuration check made of it before.
#[test]
fn r23_0_kept_grid_and_branches_change_no_layout() {
    crate::monomer_libs::reset_test_state();
    crate::tests_r15_3::install();
    let helm = gapmer_100();
    for size in [0.0f32, 10., 1e30] {
        let Some(mut d) = pasted(&helm, size) else { continue };
        crate::biopoly::clean_up(&mut d).unwrap();
        let fast = crate::expansion_layout::with_reference(false, || crate::residue_export::configured(&d).map(|x| exact(&x.0)));
        let slow = crate::expansion_layout::with_reference(true, || crate::residue_export::configured(&d).map(|x| exact(&x.0)));
        assert!(fast.is_some(), "size {size}: no expansion");
        assert_eq!(fast, slow, "size {size}: expansion layout");
        let t = std::time::Instant::now();
        let a = crate::expansion_layout::with_reference(false, || d.cdxml());
        let quick = t.elapsed();
        let b = crate::expansion_layout::with_reference(true, || d.cdxml());
        assert!(a == b, "size {size}: CDXML");
        eprintln!("size {size}: cdxml {quick:?}");
    }
    crate::monomer_libs::reset_test_state();
}

/// A short strand far out (label size 1e30 spreads its residues 1e30
/// apart, where f32 puts every atom of a residue on one point) expands
/// quickly with its atoms where the expansion placed them, as before.
#[test]
fn r23_0_unresolvable_strand_is_left_as_placed() {
    crate::monomer_libs::reset_test_state();
    crate::tests_r15_3::install();
    let helm = "RNA1{[LR](A)[sP].[LR](G)[sP].[MOE](T)[sP].[LR](C)}$$$$V2.0";
    let mut d = pasted(helm, 1e30).expect("paste");
    crate::biopoly::clean_up(&mut d).unwrap();
    assert!(d.atoms.iter().any(|a| a.p.x.abs() > 1e20), "spread far out");
    let t = std::time::Instant::now();
    let (e, origin) = crate::expansion_layout::with_reference(false, || crate::residue_export::configured(&d)).expect("expansion");
    assert!(t.elapsed().as_secs() < 5, "{:?}", t.elapsed());
    // Every residue's atoms sit at their residue, as `expand_all` put them.
    for (x, a) in e.atoms.iter().enumerate().skip(d.atoms.len()) {
        let r = d.atoms[origin[x]].p;
        assert!((a.p.x - r.x).abs() <= r.x.abs() * 1e-5 + 1e3, "atom {x} at {:?}, residue at {r:?}", a.p);
    }
    let xml = d.cdxml();
    assert!(xml.contains("SequenceType=\"Biopolymer\""));
    crate::monomer_libs::reset_test_state();
}
