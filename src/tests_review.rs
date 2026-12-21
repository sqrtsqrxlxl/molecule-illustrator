//! Cross-package regression tests from the post-integration review: random
//! editing sessions must keep every parallel array (bond metadata, groups,
//! symbols, aromatic circles, arrow links, selection) consistent with the
//! atoms and bonds, and the document must stay savable and reloadable.
use crate::{
    commands::Cmd,
    stoich::Col,
    editor::{Editor, Tool},
    hotkeys::Hot,
    model::*,
};
use eframe::egui::{vec2, Context, Vec2 as V};

struct Rng(u64);
impl Rng {
    fn next(&mut self) -> u64 {
        self.0 ^= self.0 << 13;
        self.0 ^= self.0 >> 7;
        self.0 ^= self.0 << 17;
        self.0
    }
    fn below(&mut self, n: usize) -> usize {
        if n == 0 {
            0
        } else {
            (self.next() % n as u64) as usize
        }
    }
    fn f(&mut self, lo: f32, hi: f32) -> f32 {
        lo + (self.next() % 10_000) as f32 / 10_000. * (hi - lo)
    }
}

fn s_ok(e: &Editor) -> bool {
    e.selection.symbols.iter().all(|&j| j < e.doc.symbols.len())
}
/// Panics with `what` when the document or selection is inconsistent.
pub fn assert_consistent(e: &Editor, what: &str) {
    let d = &e.doc;
    let n = d.atoms.len();
    let mut pairs = std::collections::HashSet::new();
    for (k, b) in d.bonds.iter().enumerate() {
        assert!(b.0 < n && b.1 < n && b.0 != b.1, "{what}: bond {k} {b:?} with {n} atoms");
        assert!(pairs.insert((b.0.min(b.1), b.0.max(b.1))), "{what}: duplicate bond {b:?}");
    }
    assert!(d.bond_meta.len() <= d.bonds.len(), "{what}: bond_meta longer than bonds");
    // The document palette holds at most 20 distinct colours (R4-4 adds
    // template colours to it).
    assert!(d.palette.len() <= crate::colors::MAX_PALETTE, "{what}: palette too long");
    let distinct: std::collections::HashSet<_> = d.palette.iter().collect();
    assert_eq!(distinct.len(), d.palette.len(), "{what}: duplicate palette colour");
    for (gi, g) in d.groups.iter().enumerate() {
        assert!(g.atoms.iter().all(|&i| i < n), "{what}: group {gi} atoms {:?}", g.atoms);
        assert!(g.notes.iter().all(|&i| i < d.notes.len()), "{what}: group notes");
        assert!(g.figures.iter().all(|&i| i < d.figures.len()), "{what}: group figures");
        assert!(g.arrows.iter().all(|&i| i < d.arrows.len()), "{what}: group arrows");
        assert!(g.parent.is_none_or(|p| p < d.groups.len() && p != gi), "{what}: group parent");
        assert!(g.len() > 0, "{what}: empty group");
    }
    for r in &d.ring_circles {
        assert!(r.iter().all(|&i| i < n), "{what}: ring circle {r:?}");
    }
    for s in &d.symbols {
        assert!(s.atom < n || s.atom == crate::symbols::FREE, "{what}: symbol on atom {} of {n}", s.atom);
    }
    // Stoichiometry grids hang from reaction arrows (R4-2).
    for g in &d.grids {
        assert!(g.arrow < d.arrows.len(), "{what}: grid arrow {} of {}", g.arrow, d.arrows.len());
    }
    assert!(s_ok(e), "{what}: selected symbols");
    for (k, a) in d.attachments.iter().enumerate() {
        assert!(a.node < n && a.atoms.iter().all(|&i| i < n && i != a.node), "{what}: attachment {k} {a:?}");
    }
    for f in &d.ring_fills {
        assert!(f.atoms.iter().all(|&i| i < n), "{what}: ring fill {:?}", f.atoms);
    }
    for f in &d.stereo_flags {
        assert!(f.atom < n, "{what}: stereo flag on atom {} of {n}", f.atom);
    }
    // Peak assignments point at atoms (R6-6).
    for f in &d.figures {
        assert!(f.valid(), "{what}: invalid figure");
        for p in f.spectrum.iter().flat_map(|s| &s.peaks) {
            assert!(p.atoms.iter().all(|&a| a < n), "{what}: peak linked to {:?} of {n}", p.atoms);
        }
    }
    // Stored ChemDraw reaction steps (R6-1, round-6 review).
    for s in &d.schemes {
        assert!(s.arrow < d.arrows.len(), "{what}: reaction step on arrow {} of {}", s.arrow, d.arrows.len());
        for r in s.reactants.iter().chain(&s.products).chain(&s.above).chain(&s.below) {
            let ok = match r {
                crate::cdxml_compat::StepRef::Atom(a) => *a < n,
                crate::cdxml_compat::StepRef::Note(i, _) => *i < d.notes.len(),
            };
            assert!(ok, "{what}: reaction step part {r:?}");
        }
    }
    for (k, c) in d.notes.iter().enumerate() {
        if let Some(l) = &c.2.link {
            assert!(l.anchor < n, "{what}: linked caption {k} anchor {} of {n}", l.anchor);
        }
        // Caption angles (R7-1) stay in [0, 360).
        assert!(c.2.angle.is_finite() && (0.0..360.).contains(&c.2.angle), "{what}: caption {k} angle {}", c.2.angle);
    }
    // Kept ChemDraw residue tags (R7-1) stay on existing atoms.
    for t in &d.display.tags {
        assert!(t.atom < n, "{what}: residue tag on atom {} of {n}", t.atom);
    }
    // Residue inner labels (R8-4) too; R8 looks stay in their ranges.
    for l in &d.display.inner_labels {
        assert!(l.atom < n, "{what}: inner label on atom {} of {n}", l.atom);
    }
    for c in &d.notes {
        assert!(c.2.wrap.is_none_or(|w| w.is_finite() && w >= 1.), "{what}: wrap width {:?}", c.2.wrap);
    }
    for a in &d.arrows {
        assert!(a.5.block.is_none_or(|b| b.valid()) && a.5.spacing.is_none_or(|s| s.valid()), "{what}: arrow shaft {:?}", a.5);
    }
    assert!(d.atoms.iter().all(|a| a.label_angle.is_finite()), "{what}: atom label angle");
    for a in &d.arrows {
        for t in [a.6.from, a.6.to].into_iter().flatten() {
            assert!(t.target.pos(d).is_some(), "{what}: arrow link {t:?}");
        }
    }
    // Tables, annotations and attached data (R4-6).
    assert!(d.tables.iter().all(|t| t.valid()), "{what}: invalid table");
    for x in &d.data_attachments {
        assert!(!x.atoms.is_empty() && x.atoms.iter().all(|&i| i < n), "{what}: data on {:?} of {n}", x.atoms);
    }
    for a in &d.annotations {
        let ok = match a.subject {
            crate::annotate::Subject::Document => true,
            crate::annotate::Subject::Atom(i) => i < n,
            crate::annotate::Subject::Bond(x, y) => d.find(x, y).is_some(),
            crate::annotate::Subject::Note(i) => i < d.notes.len(),
            crate::annotate::Subject::Figure(i) => i < d.figures.len(),
            crate::annotate::Subject::Arrow(i) => i < d.arrows.len(),
            crate::annotate::Subject::Table(i) => i < d.tables.len(),
        };
        assert!(ok, "{what}: annotation on {:?}", a.subject);
    }
    let s = &e.selection;
    assert!(s.atoms.iter().all(|&i| i < n), "{what}: selected atoms {:?} of {n}", s.atoms);
    assert!(s.bonds.iter().all(|&i| i < d.bonds.len()), "{what}: selected bonds");
    assert!(s.notes.iter().all(|&i| i < d.notes.len()), "{what}: selected notes");
    assert!(s.figures.iter().all(|&i| i < d.figures.len()), "{what}: selected figures");
    assert!(s.arrows.iter().all(|&i| i < d.arrows.len()), "{what}: selected arrows");
    // Everything that runs on every frame or on save must cope.
    assert!(d.plates.iter().all(|p| p.valid()), "{what}: invalid TLC plate");
    assert!(d.gels.iter().all(|g| g.valid()), "{what}: invalid gel");
    // Depth from 3D turns and 3D Clean Up stays finite and inside the range
    // `.bond` files keep (R5-4).
    assert!(d.atoms.iter().all(|a| a.z.is_finite() && a.z.abs() < 1e6), "{what}: atom depth");
    // Inserted drawings never leave the coordinate range of .bond files (R5-6).
    if let Err(err) = d.clone().validate() {
        panic!("{what}: document no longer validates: {err}")
    }
    let _ = d.marks(true);
    let _ = d.svg(false);
    let _ = d.summary();
    let _ = crate::warnings::check(d);
    let json = serde_json::to_string(d).unwrap();
    let back = Doc::parse(&json, "bond").unwrap_or_else(|err| panic!("{what}: reload failed: {err}"));
    assert_eq!(back.atoms.len(), n, "{what}: reload atoms");
    assert_eq!(back.bonds.len(), d.bonds.len(), "{what}: reload bonds");
    if std::env::var("FUZZ_EXCHANGE").is_ok() {
        // Exchange writers and readers must not panic on any drawing.
        if let Ok(b) = Doc::parse(&d.cdxml(), "cdxml") {
            let _ = b.marks(true);
        }
        if let Ok(bytes) = d.to_cdx() {
            if let Ok(b) = Doc::from_cdx(&bytes) {
                let _ = b.marks(true);
            }
        }
        for t in [d.to_mol(), crate::v3000::write(d)].into_iter().flatten() {
            let _ = Doc::parse(&t, "mol");
        }
        let _ = crate::emf::write(d, true);
    }
}

const TOOLS: &[Tool] = &[
    Tool::Draw(1),
    Tool::Draw(2),
    Tool::Draw(4),
    Tool::Draw(6),
    Tool::Draw(7),
    Tool::Draw(8),
    Tool::Draw(13),
    Tool::Draw(14),
    Tool::Erase,
    Tool::Ring(6, true),
    Tool::Ring(5, false),
    Tool::Cyclopentadiene,
    Tool::Chair(1),
    Tool::Atom(7),
    Tool::Charge(1),
    Tool::Arrow,
    Tool::Chain,
    Tool::Select,
    Tool::Symbol(crate::symbols::SymKind::CirclePlus),
    Tool::Symbol(crate::symbols::SymKind::Radical),
    Tool::Figure(crate::figures::FigureKind::Brackets),
    // Round 3 tools.
    Tool::Tlc,
    Tool::Pen(false),
    Tool::Pen(true),
    Tool::AtomMap,
    Tool::Query(crate::enhanced::QueryTool::FreeSite),
    Tool::Query(crate::enhanced::QueryTool::AltGroup),
    Tool::Query(crate::enhanced::QueryTool::Flag(crate::enhanced::FlagKind::Absolute)),
    Tool::Query(crate::enhanced::QueryTool::Flag(crate::enhanced::FlagKind::Relative)),
    // Round 4 (R4-4): orbital variants and coloured templates.
    Tool::Figure(crate::figures::FigureKind::Dxy),
    Tool::Figure(crate::figures::FigureKind::Dz2Ring),
    Tool::Figure(crate::figures::FigureKind::Hybrid2),
    Tool::Template,
    // Round 4 (R4-2): fragmentation and synthesis cuts.
    Tool::MassFrag,
    Tool::SynthCut(false),
    Tool::SynthCut(true),
    // R4-5: query bonds from the Multiple-bonds flyout.
    Tool::Draw(36),
    Tool::Draw(32),
    // Round 4 (R4-6): tables.
    Tool::Table,
    // Round 4 (R4-7): gel electrophoresis plates.
    Tool::Gel,
    // Round 5 (R5-4): Structure Perspective (select, trackball, bond axis).
    Tool::Perspective,
    // Round 6 (R6-5): BioDraw shapes.
    Tool::Bio(crate::bioshapes::BioKind::MembraneArc),
    Tool::Bio(crate::bioshapes::BioKind::Receptor),
    Tool::Bio(crate::bioshapes::BioKind::Dna),
    // Round-6 review: the thin, closed and many-part shapes too.
    Tool::Bio(crate::bioshapes::BioKind::MembraneLine),
    Tool::Bio(crate::bioshapes::BioKind::MembraneMicelle),
    Tool::Bio(crate::bioshapes::BioKind::Golgi),
    Tool::Bio(crate::bioshapes::BioKind::TRna),
    Tool::Bio(crate::bioshapes::BioKind::Cloud),
    // Round 6 (R6-6): peak assignment (links are made on release).
    Tool::PeakAssign,
    // Round 7 (R7-6): plasmid maps and spectrum integrals.
    Tool::Plasmid,
    Tool::Integrate,
];
const CMDS: &[Cmd] = &[
    // R4-1 commands (the dictionary command only opens its dialog).
    Cmd::StructureToName,
    Cmd::AddToDictionary,
    Cmd::Undo,
    Cmd::Redo,
    Cmd::Repeat,
    Cmd::Clear,
    Cmd::SelectAll,
    Cmd::InvertSelection,
    Cmd::Join,
    Cmd::BringToFront,
    Cmd::SendToBack,
    Cmd::Rotate180H,
    Cmd::FlipV,
    Cmd::AlignLeft,
    Cmd::DistributeH,
    Cmd::CleanUpStructure,
    Cmd::ToggleAromatic,
    Cmd::ExpandHydrogens,
    Cmd::CollapseHydrogens,
    Cmd::ToggleHydrogens,
    Cmd::Group,
    Cmd::IntegralGroup,
    Cmd::Ungroup,
    Cmd::ReverseArrow,
    // Round 3 commands.
    Cmd::AddMultiCenterAttachment,
    Cmd::AddVariableAttachment,
    Cmd::CurveDoubled,
    Cmd::CurveClosed,
    Cmd::CurveShaded,
    Cmd::CurveFaded,
    Cmd::ArrowStartFull,
    Cmd::HalfEndLeft,
    Cmd::ColorForeground,
    Cmd::ColorRed,
    Cmd::ColorByElement,
    Cmd::Justified,
    Cmd::StackedAbove,
    Cmd::Automatic,
    Cmd::InterpretChemically,
    Cmd::ShowAtomId,
    Cmd::AutonumberReaction,
    Cmd::ClearReactionNumbers,
    Cmd::MapReactionAtoms,
    Cmd::ClearReactionMap,
    Cmd::ShowStereo,
    Cmd::CleanUpReaction,
    Cmd::ExpandLabel,
    Cmd::Bold,
    Cmd::CenterOnPage,
    // R4-2.
    Cmd::AnalyzeStoichiometry,
    // R4-5 (the SDF variant opens a file dialog and is tested directly).
    Cmd::ExpandGeneric,
    // R5-4: 2.5D.
    Cmd::Flatten,
    Cmd::StructurePerspective,
    Cmd::CleanUp3D,
    // R5-5: Curves toolbar, Document Properties and the welcome panel
    // (the import commands open file dialogs and are tested directly).
    Cmd::ToolbarCurves,
    Cmd::DocumentProperties,
    Cmd::Welcome,
    // R6-6: the second view.
    Cmd::Splitter,
    // R7-1: Stacked Below.
    Cmd::StackedBelow,
];
const KEYS: &str = "chnwoqspfClbBidrxLSmeAPFNOEMZHQy!10237a456789zvuKkjJ>+-.'gDWHylrcf";

fn point(r: &mut Rng, e: &Editor) -> V {
    let d = &e.doc;
    match r.below(4) {
        0 if !d.atoms.is_empty() => d.atoms[r.below(d.atoms.len())].p,
        1 if !d.bonds.is_empty() => {
            let b = &d.bonds[r.below(d.bonds.len())];
            (d.atoms[b.0].p + d.atoms[b.1].p) * 0.5
        }
        _ => vec2(r.f(-150., 250.), r.f(-150., 250.)),
    }
}

fn chrom_step(r: &mut Rng, e: &mut Editor) {
    use crate::chrom::{ChromAct as C, SpotStyle};
    let ctx = Context::default();
    if e.doc.plates.is_empty() && e.doc.gels.is_empty() || r.below(8) == 0 {
        if r.below(2) == 0 {
            e.insert_plate(1 + r.below(4))
        } else {
            e.insert_gel(1 + r.below(4))
        }
    }
    // A point on a spot, band, label or plate body.
    let d = &e.doc;
    let p = if !d.gels.is_empty() && r.below(2) == 0 {
        let g = &d.gels[r.below(d.gels.len())];
        let l = r.below(g.lanes.len());
        match r.below(3) {
            0 if !g.lanes[l].bands.is_empty() => g.band_pos(l, r.below(g.lanes[l].bands.len())),
            1 => vec2(g.lane_x(l), g.p.y - 10.),
            _ => vec2(g.lane_x(l), g.y_for(r.f(0., 1.))),
        }
    } else if !d.plates.is_empty() {
        let pl = &d.plates[r.below(d.plates.len())];
        let l = r.below(pl.lanes.len());
        match r.below(3) {
            0 if !pl.lanes[l].spots.is_empty() => pl.spot_pos(l, r.below(pl.lanes[l].spots.len())),
            1 => vec2(pl.lane_x(l), pl.p.y + pl.size.y + 11.),
            _ => vec2(pl.lane_x(l), pl.y_for(r.f(0., 1.))),
        }
    } else {
        return;
    };
    let style = SpotStyle::ALL[r.below(6)];
    match r.below(9) {
        0 => {
            let a = [
                C::Style(style),
                C::AllStyle(style),
                C::Color(Some([200, 30, 30])),
                C::Color(None),
                C::RemoveImage,
                C::DeleteItem,
                C::PlateTicks,
                C::PlateTransparent,
                C::GelFlag(crate::gel::GelFlag::Scale),
                C::GelUnits(crate::gel::Units::ALL[r.below(3)]),
                C::GelAddLane,
                C::GelDuplicateLane,
                C::GelDeleteLane,
                C::BandShowSize,
                C::DeleteGel,
            ][r.below(15)];
            e.act(crate::menus::Act::Chrom(p, a), &ctx)
        }
        1 => {
            let _ = e.add_bands_at(p, ["10 50 100", "1000", "abc", "5e5 2e4"][r.below(4)]);
        }
        2 => {
            let _ = e.set_range_at(p, r.f(-2., 50.), r.f(-2., 1e5));
        }
        3 => {
            let _ = e.set_size_at(p, r.f(0., 1e5));
            e.set_rf_at(p, r.f(-0.5, 1.5));
        }
        4 => {
            let img = crate::chrom::SpotImage { w: 1, h: 1, rgba: "ff0000ff".into() };
            e.set_item_image(p, Some(img))
        }
        _ => {
            e.frame.mods.shift = r.below(3) == 0;
            e.frame.mods.ctrl = r.below(3) == 0;
            let q = p + vec2(r.f(-60., 60.), r.f(-60., 60.));
            let tool = [Tool::Select, Tool::Tlc, Tool::Gel][r.below(3)];
            let (d, ids) = if tool == Tool::Select {
                e.select_drag(p, q, false)
            } else {
                e.gesture(tool, p, q, r.below(2) == 0)
            };
            // As the canvas does: the gesture's selection replaces the old
            // one (a drag may merge selected atoms away).
            e.selection = ids;
            e.change(d);
            e.frame.mods = Default::default();
        }
    }
}

fn random_selection(r: &mut Rng, e: &mut Editor) {
    let d = &e.doc;
    let mut s = crate::selection::Selection::default();
    for i in 0..d.atoms.len() {
        if r.below(3) == 0 {
            s.atoms.push(i)
        }
    }
    for i in 0..d.bonds.len() {
        if r.below(5) == 0 {
            s.bonds.push(i)
        }
    }
    for i in 0..d.arrows.len() {
        if r.below(2) == 0 {
            s.arrows.push(i)
        }
    }
    for i in 0..d.figures.len() {
        if r.below(2) == 0 {
            s.figures.push(i)
        }
    }
    // Shift-click order is not sorted.
    if r.below(2) == 0 {
        s.atoms.reverse()
    }
    e.selection = s;
}

/// Round-3 editor operations that are not plain commands.
fn feature_step(r: &mut Rng, e: &mut Editor) -> String {
    use crate::{attach::AttachKind, enhanced::EnhCmd, linked::Prop, reaction_flags::*};
    random_selection(r, e);
    let sel = format!("{:?}", e.selection);
    let n = e.doc.atoms.len();
    let what = match r.below(40) {
        // R13-8: baseline points with the Baseline tool, baseline
        // correction, smoothing, flattening, cropping and point edits of a
        // spectrum, a 2D spectrum's levels, and Select All with gels and
        // plates; the drawing reads back from CDXML with the same spectra.
        39 => {
            use crate::spectrum_edit as se;
            if !e.doc.figures.iter().any(|f| f.spectrum.as_deref().is_some_and(se::editable)) || r.below(4) == 0 {
                let d = crate::spectrum::doc_from_jcamp(include_str!("../tests/fixtures/spectra/acetone_ir.jdx")).unwrap();
                e.insert_doc(d);
            }
            let two_d = r.below(8) == 0;
            if two_d {
                e.insert_doc(crate::spectrum::doc_from_jcamp(&crate::tests_r13_8::jcamp_2d(12 + r.below(20), 12 + r.below(30))).unwrap());
            }
            let spectra: Vec<usize> = (0..e.doc.figures.len()).filter(|&i| e.doc.figures[i].spectrum.is_some()).collect();
            if let Some(&fi) = spectra.get(r.below(spectra.len().max(1))) {
                let f = &e.doc.figures[fi];
                let s = f.spectrum.as_deref().unwrap();
                if s.matrix.is_none() {
                    let l = crate::spectrum::layout(f, s);
                    let y = r.f(l.top, l.bottom);
                    let p = l.world(vec2(r.f(l.left - 20., l.right + 20.), y));
                    let q = if r.below(2) == 0 { p } else { l.world(vec2(r.f(l.left, l.right), y)) };
                    let (d, ids) = e.gesture(Tool::Baseline, p, q, false);
                    e.selection = ids;
                    e.change(d);
                }
                let mut d = e.doc.clone();
                if let Some(s) = d.figures.get_mut(fi).and_then(|f| f.spectrum.as_deref_mut()) {
                    let (lo, hi) = s.x_range();
                    let x = lo + (hi - lo) * f64::from(r.f(-0.1, 1.1));
                    let x2 = lo + (hi - lo) * f64::from(r.f(-0.1, 1.1));
                    match r.below(8) {
                        0 => {
                            let _ = se::correct_polynomial(s, r.below(8));
                        }
                        1 => {
                            let _ = se::correct_points(s);
                        }
                        2 => {
                            let _ = se::smooth(s, r.below(60));
                        }
                        3 => {
                            let _ = se::flatten(s, x, x2);
                        }
                        4 => {
                            let _ = se::crop(s, x, x2);
                        }
                        5 => {
                            let _ = se::set_point(s, x, f64::from(r.f(-5., 5.)));
                        }
                        6 => {
                            let _ = se::delete_point(s, x);
                        }
                        _ => {
                            s.baseline = se::auto_points(s, r.below(70));
                            if let Some(m) = s.matrix.as_deref_mut() {
                                m.levels = 1 + r.below(40) as u8;
                                m.base = r.f(0., 1.2);
                                m.factor = r.f(0.5, 12.);
                                m.negative = r.below(2) == 0;
                                m.f1_view = [f64::from(r.f(-2., 12.)), f64::from(r.f(-2., 12.))];
                            }
                        }
                    }
                }
                if d.figures[fi].valid() {
                    e.change(d);
                }
            }
            if r.below(3) == 0 {
                let mut d = e.doc.clone();
                if r.below(2) == 0 {
                    d.gels.push(crate::gel::Gel::new(point(r, e), 1 + r.below(4)));
                } else {
                    d.plates.push(crate::tlc::Plate::new(point(r, e), 1 + r.below(4)));
                }
                e.change(d);
                e.select_all();
                e.nudge(vec2(r.f(-9., 9.), r.f(-9., 9.)));
            }
            let back = Doc::parse(&e.doc.cdxml(), "cdxml").unwrap();
            let count = |d: &Doc, two: bool| d.figures.iter().filter(|f| f.spectrum.as_deref().is_some_and(|s| s.matrix.is_some() == two)).count();
            assert_eq!(count(&back, false), count(&e.doc, false), "1D spectra read back");
            assert_eq!(count(&back, true), count(&e.doc, true), "2D spectra read back");
            // A 2D spectrum leaves again (its picture makes every CDXML
            // write slower for the steps after this one).
            if two_d {
                let mut d = e.doc.clone();
                let gone: Vec<usize> = (0..d.figures.len()).filter(|&i| d.figures[i].spectrum.as_deref().is_some_and(|s| s.matrix.is_some())).collect();
                crate::groups::forget(&mut d, crate::groups::Kind::Figure, &gone);
                for i in gone.into_iter().rev() {
                    d.figures.remove(i);
                }
                e.selection = Default::default();
                e.change(d);
            }
            "R13-8 spectrum editing, 2D spectra, Select All with gels"
        }
        // R9-5: Individual Definition of the selection, User Defined
        // document definition; printing stays possible and the drawing
        // reads back from CDXML with the same definitions.
        38 => {
            use crate::pagedef::PageDef;
            let defs = crate::pagedef_user::INDIVIDUAL;
            let def = if r.below(4) == 0 { None } else { Some(defs[r.below(defs.len())]) };
            e.page_def_act(crate::pagedef_user::PdAct::Individual(def));
            if r.below(3) == 0 {
                let mut d = e.doc.clone();
                crate::pagedef::apply(&mut d, if r.below(2) == 0 { PageDef::UserDefined } else { PageDef::Center });
                d.print.user.max_width = [0., 144., 400.][r.below(3)];
                d.print.user.indent = [0., 36.][r.below(2)];
                e.change(d);
            }
            let pages = crate::print::page_svgs(&e.doc, false, "x");
            assert!(!pages.is_empty());
            let back = Doc::parse(&e.doc.cdxml(), "cdxml").expect("own CDXML reads back");
            assert_eq!(back.print.page_def, e.doc.print.page_def);
            "individual definition"
        }
        // Round-7 review, R7-2/R7-4: dictionary names, CAS numbers and
        // whole-molecule nicknames insert structures that stay consistent.
        37 => {
            let all = crate::names::all();
            let text = match r.below(3) {
                0 => all[r.below(all.len())].0.to_string(),
                1 => ["50-78-2", "58-22-0", "DMAP", "m-CPBA", "Pd(PPh3)4", "Grubbs II", "ATP", "50-78-3"][r.below(8)].to_string(),
                _ => {
                    // A misspelt name must fail cleanly.
                    let mut s: Vec<char> = all[r.below(all.len())].0.chars().collect();
                    if !s.is_empty() {
                        let k = r.below(s.len());
                        s[k] = ['(', '9', 'x', ' ', '\u{3b1}', '-'][r.below(6)];
                    }
                    s.into_iter().collect()
                }
            };
            if let Ok(d) = crate::names::resolve(&text) {
                assert!(d.clone().validate().is_ok(), "{text} validates");
                if e.doc.atoms.len() < 200 {
                    e.insert_doc(d)
                }
            }
            if n > 0 && r.below(2) == 0 {
                let i = r.below(n);
                if e.doc.bonds.iter().all(|b| b.0 != i && b.1 != i) {
                    e.apply_label(&[i], ["S8", "Pht", "DMB", "Moz", "Dmt", "Asx", "Glx", "Xaa"][r.below(8)]);
                }
            }
            "R7-2/R7-4 names, CAS numbers and nicknames"
        }
        // Round-7 review, R7-1: ChemDraw display attributes (rotated
        // captions and labels, stacked labels, shown stereo, exact
        // arrowheads, residue tags, linked captions, page tiling) under
        // editing, then through CDXML and CDX with nothing lost.
        36 => {
            let d = Doc::parse(crate::tests_r7_1::FIXTURE, "cdxml").unwrap();
            match r.below(4) {
                0 if e.doc.atoms.len() < 40 => {
                    e.selection = Default::default();
                    e.change(d)
                }
                1 => e.insert_doc(d),
                _ => {}
            }
            let n = e.doc.atoms.len();
            random_selection(r, e);
            let mut d = e.doc.clone();
            match r.below(6) {
                0 => {
                    let c = vec2(r.f(-100., 300.), r.f(-100., 300.));
                    crate::transform::rotate_doc(&mut d, &e.selection, c, r.f(-7., 7.));
                }
                1 => {
                    let x = r.f(-100., 300.);
                    e.selection.map(&mut d, |p| vec2(2. * x - p.x, p.y));
                }
                2 if !d.notes.is_empty() => {
                    let k = r.below(d.notes.len());
                    d.notes[k].2.angle = [0., 30., 90., 180., 359.99, 270.5][r.below(6)];
                }
                3 if n > 0 => {
                    let i = r.below(n);
                    d.atoms[i].label_fmt.align = crate::textfmt::LabelAlign::Below;
                    d.atoms[i].label_angle = [0., 15., 200.][r.below(3)];
                    d.atoms[i].stereo_shown = [None, Some(true), Some(false)][r.below(3)];
                }
                4 if !d.arrows.is_empty() => {
                    let k = r.below(d.arrows.len());
                    d.arrows[k].5.exact = None;
                    d.arrows[k].5.line_width = [None, Some(3.)][r.below(2)];
                    // R8-4 (no extra random draws, so later sessions are
                    // unchanged): an exact shaft spacing on equilibrium and
                    // block arrows, Number Conditions, a highlightColor
                    // atom and a bond attached to a label character.
                    if matches!(d.arrows[k].2, crate::arrows::Kind::Equilibrium | crate::arrows::Kind::Hollow) {
                        d.arrows[k].5.spacing = Some(crate::arrow_spacing::Spacing { value: 300, lw: 1.5 });
                        // A block arrow's shaft lives in its R8-F block
                        // too, as when read from a file.
                        if d.arrows[k].2 == crate::arrows::Kind::Hollow {
                            let fade = d.arrows[k].5.block.and_then(|b| b.fade);
                            d.arrows[k].5.block = Some(crate::fills::Block { spacing: 300, lw: 1.5, fade })
                        }
                    }
                    d.display.rxn_conditions = !d.display.rxn_conditions;
                    if let Some(a) = d.atoms.first_mut() {
                        a.highlight = Some([255, 200, 0]);
                        a.highlight_own = true
                    }
                    if !d.bonds.is_empty() {
                        d.meta_mut(0).attach = [Some(1), None]
                    }
                }
                _ => {}
            }
            if d.clone().validate().is_ok() {
                e.change(d);
            }
            // Drawings that reach across most of the coordinate range can
            // leave it when read back (the reader scales by L / BondLength);
            // the attribute check covers the ones that read back whole.
            let whole = |b: &Doc| b.atoms.len() == e.doc.atoms.len() && b.notes.len() == e.doc.notes.len() && b.arrows.len() == e.doc.arrows.len();
            if Doc::parse(&e.doc.cdxml(), "cdxml").is_ok_and(|b| whole(&b)) {
                // A ChemDraw document showing stereochemistry by default
                // writes new atoms and bonds with their flag off, so they
                // read back with a flag of their own (R9 review).
                let source = e.doc.source.is_some();
                let counts = |d: &Doc| {
                    let mut v = crate::cdxml_attrs::counts(d);
                    v.retain(|c| !source || c.1 != "Show Stereochemistry settings");
                    v
                };
                let want = counts(&e.doc);
                let back = Doc::parse(&e.doc.cdxml(), "cdxml").unwrap();
                assert_eq!(counts(&back), want, "R7-1 attributes through CDXML");
                if let Some(back) = e.doc.to_cdx().ok().and_then(|b| Doc::from_cdx(&b).ok()).filter(|b| whole(b)) {
                    assert_eq!(counts(&back), want, "R7-1 attributes through CDX");
                }
            }
            "R7-1 display attributes"
        }
        // R7-6: plasmid maps are drawn and edited with the tool and the
        // context actions; spectra get integrals, overlays and a Mass Spec
        // Analysis; everything goes through CDXML.
        35 => {
            use crate::plasmid_edit as pe;
            let k = e.doc.style.scale;
            if !e.doc.figures.iter().any(|f| pe::map_of(f).is_some()) || r.below(4) == 0 {
                let p = vec2(r.f(-200., 400.), r.f(-200., 400.));
                let (d, ids) = e.gesture(Tool::Plasmid, p, p + vec2(r.f(0., 60.), 0.), false);
                e.selection = ids;
                e.change(d);
            }
            let maps: Vec<usize> = (0..e.doc.figures.len()).filter(|&i| pe::map_of(&e.doc.figures[i]).is_some()).collect();
            if let Some(&i) = maps.get(r.below(maps.len().max(1))) {
                let f = &e.doc.figures[i];
                let (c, rad) = (f.center, f.x.length());
                let pt = |deg: f32, off: f32| {
                    let a = deg.to_radians();
                    c + vec2(a.sin(), -a.cos()) * (rad + off)
                };
                let (a, b) = (r.f(0., 360.), r.f(0., 360.));
                let (p, q) = match r.below(3) {
                    0 => (pt(a, 0.), pt(b, 0.)),
                    1 => (pt(a, 0.), pt(a, 0.)),
                    _ => (pt(a, r.f(0., 30.)), pt(b, r.f(0., 30.))),
                };
                let (d, ids) = e.gesture(Tool::Plasmid, p, q, false);
                e.selection = ids;
                e.change(d);
                let mut d = e.doc.clone();
                let f = &mut d.figures[i];
                let nr = pe::map_of(f).map_or(0, |m| m.regions.len());
                let nm = pe::map_of(f).map_or(0, |m| m.markers.len());
                match r.below(6) {
                    0 if nr > 0 => pe::set_line(f, r.below(nr), pe::LineStyle::ALL[r.below(3)]),
                    1 if nr > 0 => pe::toggle_arrow(f, r.below(nr), r.below(2) == 0, k),
                    2 if nr > 0 => pe::delete_region(f, r.below(nr)),
                    3 if nm > 0 => pe::set_marker_text(f, r.below(nm), ["", "EcoRI", "ori"][r.below(3)]),
                    4 => pe::set_base_pairs(f, [500, 2000, 9000][r.below(3)], k),
                    _ => pe::show_base_pairs(f, r.below(2) == 0),
                }
                if d.figures[i].valid() {
                    e.change(d);
                }
            }
            if !e.doc.figures.iter().any(|f| f.spectrum.is_some()) || r.below(4) == 0 {
                let d = crate::spectrum::doc_from_jcamp(include_str!("../tests/fixtures/spectra/acetophenone_ms.jdx")).unwrap();
                e.insert_doc(d);
            }
            let spectra: Vec<usize> = (0..e.doc.figures.len()).filter(|&i| e.doc.figures[i].spectrum.is_some()).collect();
            if let Some(&fi) = spectra.get(r.below(spectra.len().max(1))) {
                let f = &e.doc.figures[fi];
                let l = crate::spectrum::layout(f, f.spectrum.as_deref().unwrap());
                let y = r.f(l.top, l.bottom);
                let (p, q) = (l.world(vec2(r.f(l.left, l.right), y)), l.world(vec2(r.f(l.left, l.right), y)));
                let (d, ids) = e.gesture(Tool::Integrate, p, q, false);
                e.selection = ids;
                e.change(d);
                match r.below(3) {
                    0 if e.doc.atoms.len() < 60 => crate::ms_analysis::run(e, fi, crate::ms_analysis::Mode::ALL[r.below(3)]),
                    1 if spectra.len() >= 2 => {
                        e.selection = crate::selection::Selection { figures: spectra.clone(), ..Default::default() };
                        e.act(crate::menus::Act::Spectrum(crate::spectrum_ext::SAct::Overlay), &eframe::egui::Context::default());
                    }
                    _ => {
                        let mut d = e.doc.clone();
                        crate::spectrum_ext::separate(&mut d, fi);
                        e.change(d);
                    }
                }
            }
            let back = Doc::parse(&e.doc.cdxml(), "cdxml").unwrap();
            assert_eq!(back.figures.len(), e.doc.figures.len(), "R7-6 figures through CDXML");
            assert_eq!(crate::savefmt::unread_cdxml(&e.doc.cdxml()), None, "own CDXML reads completely");
            "R7-6 plasmid editing, integrals, overlays, MS analysis"
        }
        // Round-6 review: ChemDraw-read content in the session. A reaction
        // scheme with stored roles, legacy arrows, a picture, ring fills,
        // BioDraw shapes and a plasmid map are opened or inserted; ChemDraw
        // nicknames and one-letter residue keys relabel atoms; the drawing
        // then saves without phantom losses and reads back.
        34 => {
            const FILES: [&str; 4] = [
                include_str!("../tests/fixtures/chemdraw/reaction_scheme.cdxml"),
                include_str!("../tests/fixtures/chemdraw/legacy_and_pages.cdxml"),
                include_str!("../tests/fixtures/chemdraw/biodraw_cell.cdxml"),
                include_str!("../tests/fixtures/chemdraw/plasmid_map.cdxml"),
            ];
            let d = Doc::parse(FILES[r.below(4)], "cdxml").unwrap();
            match r.below(3) {
                // "Open": the stored reaction steps come along.
                0 if e.doc.atoms.len() < 40 => {
                    e.selection = Default::default();
                    e.change(d)
                }
                1 => e.insert_doc(d),
                _ => {}
            }
            let n = e.doc.atoms.len();
            if n > 0 {
                let i = r.below(n);
                let label = ["Troc", "Trt", "Ns", "Teoc", "PEG3", "dA", "Ala", "Gly", "rU", "TBDPS", "MEM"][r.below(11)];
                let mut d = e.doc.clone();
                if d.bonds.iter().filter(|b| b.0 == i || b.1 == i).count() <= 1 {
                    d.atoms[i].e = label.into();
                    e.change(d);
                }
                // A one-letter residue key on a residue label.
                let label = e.doc.atoms[i].e.clone();
                if let Some(p) = crate::residue_keys::kind_of(&label) {
                    let letter = ['A', 'C', 'G', 'T', 'U', 'K', 'W'][r.below(7)];
                    if let Some(next) = crate::residue_keys::relabel(&label, p, letter) {
                        let mut d = e.doc.clone();
                        d.atoms[i].e = next;
                        e.change(d);
                    }
                }
            }
            if let Some(k) = (!e.doc.arrows.is_empty()).then(|| r.below(e.doc.arrows.len())) {
                let mut d = e.doc.clone();
                d.arrows[k].1 += vec2(r.f(-20., 20.), r.f(-20., 20.));
                if d.arrows[k].valid() {
                    e.change(d)
                }
            }
            // Stored steps always point at existing arrows; the ones a save
            // writes back are the ones the CDXML holds again.
            assert!(e.doc.schemes.iter().all(|s| s.arrow < e.doc.arrows.len()), "scheme arrow");
            let back = Doc::parse(&e.doc.cdxml(), "cdxml").unwrap();
            assert_eq!(back.schemes.len(), crate::cdxml_compat::live_steps(&e.doc), "live reaction steps");
            assert_eq!(crate::savefmt::unread_cdxml(&e.doc.cdxml()), None, "own CDXML reads completely");
            "R6 ChemDraw content, nicknames and residues"
        }
        // R6-6: a spectrum joins the drawing; a peak is linked to an atom
        // (click-click or drag), the view and threshold change, and the
        // drawing goes through CDXML.
        33 => {
            if !e.doc.figures.iter().any(|f| f.spectrum.is_some()) || r.below(4) == 0 {
                let d = crate::spectrum::doc_from_jcamp(include_str!("../tests/fixtures/spectra/methanol_ms.jdx")).unwrap();
                e.insert_doc(d);
            }
            let spectra: Vec<usize> = (0..e.doc.figures.len()).filter(|&i| e.doc.figures[i].spectrum.is_some()).collect();
            if let Some(&fi) = spectra.get(r.below(spectra.len().max(1))) {
                let f = &e.doc.figures[fi];
                let peaks = f.spectrum.as_deref().map_or(0, |s| s.peaks.len());
                if peaks > 0 && n > 0 {
                    let tip = crate::spectrum::tip(f, r.below(peaks)).unwrap();
                    let atom = e.doc.atoms[r.below(n)].p;
                    e.tool = Tool::PeakAssign;
                    if r.below(2) == 0 {
                        crate::spectrum::release(e, tip, tip);
                        crate::spectrum::release(e, atom, atom);
                    } else {
                        crate::spectrum::release(e, atom, tip);
                    }
                    e.tool = Tool::Select;
                }
                if r.below(2) == 0 {
                    let mut d = e.doc.clone();
                    if let Some(s) = d.figures[fi].spectrum.as_deref_mut() {
                        s.threshold = r.f(0., 0.6);
                        s.find_peaks();
                        s.view = [r.f(0., 20.) as f64, r.f(25., 60.) as f64];
                        s.show_y_axis = r.below(2) == 0;
                    }
                    e.change(d);
                }
            }
            let back = Doc::parse(&e.doc.cdxml(), "cdxml").unwrap();
            assert_eq!(
                back.figures.iter().filter(|f| f.spectrum.is_some()).count(),
                e.doc.figures.iter().filter(|f| f.spectrum.is_some()).count()
            );
            "R6-6 spectrum and peak assignment"
        }
        // R5 review: Save-in-place checks, status-bar help, identifiers
        // warnings, pKa, 3D turns about a bond axis and Flatten on whatever
        // is drawn. Bondpaper's own CDXML never holds unread objects.
        32 => {
            let d = if e.selection.len() == 0 { e.doc.clone() } else { e.selection.crop(&e.doc) };
            for ext in crate::savefmt::IN_PLACE {
                let _ = crate::savefmt::losses(&e.doc, ext);
            }
            assert_eq!(crate::savefmt::unread_cdxml(&e.doc.cdxml()), None, "own CDXML reads completely");
            let _ = crate::inchi::unvalidated(&d, r.below(2) == 0);
            if let Ok(p) = crate::chemprops::chem_props(&d) {
                let _ = p.rows();
            }
            let _ = crate::toolhelp::empty_canvas(e);
            let _ = e.status_line();
            if !e.doc.bonds.is_empty() {
                // A single selected bond is a rotation axis.
                e.selection = Default::default();
                e.selection.bonds = vec![r.below(e.doc.bonds.len())];
                e.tool = Tool::Perspective;
                let b = &e.doc.bonds[e.selection.bonds[0]];
                let p = (e.doc.atoms[b.0].p + e.doc.atoms[b.1].p) * 0.5;
                let (d, ids) = e.gesture(Tool::Perspective, p, p + vec2(r.f(-90., 90.), r.f(-90., 90.)), false);
                e.change(d);
                e.selection = ids;
            }
            if r.below(3) == 0 {
                e.flatten_selection()
            }
            "R5 save checks, help and 3D axis"
        }
        // R5-5: typed document properties, and a template from an
        // imported ChemDraw template set placed with the Template tool.
        30 => {
            use crate::docprops::{DocProperty, PropRule, PropType};
            // R10-4: ChemDraw's types and rules; values sometimes empty or
            // of the wrong type, and the dialog's column sort.
            let kind = PropType::ALL[r.below(3)];
            let value = match (r.below(5), kind) {
                (0, _) => String::new(),
                (1, _) => "x1".into(),
                (_, PropType::WholeNumber) => format!("{}", r.below(500)),
                (_, PropType::Decimal) => format!("{}.{}", r.below(500), r.below(10)),
                _ => format!("t{}", r.below(9)),
            };
            let rule = PropRule::ALL[r.below(3)];
            let mut rows = vec![
                DocProperty::new(&format!("P{}", r.below(3)), kind, &value, rule),
                DocProperty::new("Q", PropType::ALL[r.below(3)], &format!("{}", r.below(9)), PropRule::ALL[r.below(3)]),
            ];
            crate::docprops::sort_rows(&mut rows, crate::docprops::Column::ALL[r.below(5)]);
            e.set_doc_properties(rows);
            let set = crate::migrate::split(&crate::tests_r5_5::template_doc());
            let (name, t) = set[r.below(set.len())].clone();
            e.choose_template(name.unwrap_or_default(), t);
            let p = point(r, e);
            let (d, ids) = e.gesture(Tool::Template, p, p, false);
            e.selection = ids;
            e.change(d);
            "R5-5 properties and imported template"
        }
        // R5-6: TLC/gel lane modifiers (Alt+drag a lane or a marker label,
        // Ctrl+drag a lane label) and Insert of a drawing with plates, gels,
        // tables and captions next to a drawing near the coordinate limit.
        31 => {
            if r.below(3) == 0 {
                e.insert_plate(1 + r.below(4))
            }
            if r.below(3) == 0 {
                e.insert_gel(2 + r.below(3))
            }
            let mut d = e.doc.clone();
            if !d.plates.is_empty() {
                let k = r.below(d.plates.len());
                let pl = d.plates[k].clone();
                let l = r.below(pl.lanes.len());
                let p = vec2(pl.lane_x(l), pl.y_for(0.5));
                crate::tlc::alt_drag(&mut d, p, p + vec2(r.f(-80., 80.), 3.));
                let label = vec2(pl.lane_x(l), pl.p.y + pl.size.y + 11.);
                let m = eframe::egui::Modifiers { ctrl: r.below(2) == 0, ..Default::default() };
                crate::tlc::edit_item(&mut d, m, label, label + vec2(r.f(-90., 90.), 0.));
            }
            if !d.gels.is_empty() {
                let g = r.below(d.gels.len());
                let gel = d.gels[g].clone();
                let l = r.below(gel.lanes.len());
                let p = vec2(gel.lane_x(l), gel.y_for(0.5));
                crate::gel::alt_drag(&mut d, p, p + vec2(r.f(-80., 80.), 0.));
                if let Some(b) = gel.lanes[l].bands.first().filter(|b| b.show_size).map(|_| 0) {
                    let at = gel.size_label_pos(l, b);
                    crate::gel::alt_drag(&mut d, at, at + vec2(r.f(-900., 900.), r.f(-900., 900.)));
                }
                let label = vec2(gel.lane_x(l), gel.p.y - 10.);
                let m = eframe::egui::Modifiers { ctrl: r.below(2) == 0, ..Default::default() };
                crate::gel::edit_item(&mut d, m, label, label + vec2(r.f(-90., 90.), 0.));
            }
            e.change(d);
            if r.below(3) == 0 {
                let mut x = e.doc.clone();
                if r.below(2) == 0 {
                    crate::insert::translate(&mut x, vec2(990_000., -990_000.))
                }
                if x.clone().validate().is_ok() {
                    e.insert_doc(x)
                }
            }
            "chromatography modifiers and insert"
        }
        // R5-4: Shift+Alt+Arrow 3D rotation of the selection.
        29 => {
            let v = [vec2(0., -1.), vec2(0., 1.), vec2(-1., 0.), vec2(1., 0.)][r.below(4)];
            crate::perspective::rotate_step(e, v);
            "3D rotate step"
        }
        // R4-6: attach data, annotate, position, table actions.
        21 => {
            e.open_attach_data();
            if let Some(ed) = e.annot.data.take() {
                let mut x = ed.data;
                x.field = "MP".into();
                x.value = format!("{} °C", r.below(300));
                x.place = [
                    crate::annotate::Place::Auto,
                    crate::annotate::Place::Offset(vec2(r.f(-80., 80.), r.f(-80., 80.))),
                    crate::annotate::Place::Absolute(vec2(r.f(-150., 250.), r.f(-150., 250.))),
                ][r.below(3)];
                e.attach_data(None, x);
            }
            if !e.doc.data_attachments.is_empty() {
                let k = r.below(e.doc.data_attachments.len());
                match r.below(3) {
                    0 => e.set_position(crate::annotate::PosTarget::Data(k), crate::annotate::Place::Angle { deg: r.f(-180., 180.), dist: r.f(0., 90.) }),
                    1 => e.delete_data(k),
                    _ => e.select_linked(crate::annotate::Linked::Data(k)),
                }
            }
            "attach data"
        }
        22 => {
            use crate::annotate::Subject;
            let s = match r.below(5) {
                0 => Subject::Document,
                1 if n > 0 => Subject::Atom(r.below(n)),
                2 if !e.doc.bonds.is_empty() => {
                    let b = &e.doc.bonds[r.below(e.doc.bonds.len())];
                    Subject::Bond(b.0.min(b.1), b.0.max(b.1))
                }
                3 if !e.doc.notes.is_empty() => Subject::Note(r.below(e.doc.notes.len())),
                _ if !e.doc.tables.is_empty() => Subject::Table(r.below(e.doc.tables.len())),
                _ => Subject::Document,
            };
            e.annotate(s, vec![("Name".into(), format!("n{}", r.below(9))), ("Custom".into(), "x".into())]);
            if !e.doc.notes.is_empty() && r.below(2) == 0 {
                let i = r.below(e.doc.notes.len());
                e.set_position(crate::annotate::PosTarget::Caption(i), crate::annotate::Place::Absolute(vec2(r.f(-100., 100.), r.f(-100., 100.))));
            }
            "annotate"
        }
        23 => {
            use crate::table::TableAct as T;
            if e.doc.tables.is_empty() || r.below(4) == 0 {
                e.insert_table(vec2(r.f(-150., 250.), r.f(-150., 250.)), 1 + r.below(4), 1 + r.below(4));
            }
            let k = r.below(e.doc.tables.len());
            let rect = e.doc.tables[k].rect();
            let p = vec2(r.f(rect.left(), rect.right()), r.f(rect.top(), rect.bottom()));
            let acts = [T::AddRowBefore, T::AddRowAfter, T::AddColBefore, T::AddColAfter, T::DeleteRow, T::DeleteCol, T::Clear, T::SizeToFit, T::Align(crate::captions::Justify::Center), T::Delete];
            let (row, col) = e.doc.tables[k].slot(p);
            e.edit_cell(k, row, col);
            if let Some(mut c) = e.tables_ui.cell.take() {
                c.text = "Yield".into();
                e.commit_cell(&c);
            }
            e.table_act(p, acts[r.below(acts.len())]);
            "table"
        }
        // Chromatography (R4-7): a plate or gel, then a random context
        // action, Shift/Ctrl drag or dialog value on one of its items.
        24 => {
            chrom_step(r, e);
            "chromatography"
        }
        // Object Settings (R4-3): drawing values, label size, colour;
        // Yes or No; or Apply Object Settings from ▸ Current Document.
        14 => {
            let p = crate::objsettings::Patch {
                draw: crate::objsettings::ObjStyle {
                    stroke: (r.below(2) == 0).then(|| r.f(0.5, 4.)),
                    bond_length: (r.below(3) == 0).then(|| r.f(20., 90.)),
                    spacing: (r.below(3) == 0).then(|| r.f(3., 12.)),
                    margin_width: (r.below(3) == 0).then(|| r.f(0., 10.)),
                    ..Default::default()
                },
                label_size: (r.below(3) == 0).then(|| r.f(8., 30.)),
                caption_bold: (r.below(3) == 0).then_some(true),
                color: (r.below(4) == 0).then_some([0, 90, 200]),
                ..Default::default()
            };
            e.object_settings(&p, r.below(2) == 0);
            "object settings"
        }
        15 => {
            e.apply_object_settings_from(crate::objsettings::Source::Document);
            e.answer_object_prompt(Some(r.below(2) == 0));
            "object settings from document"
        }
        0 => {
            e.apply_color(if r.below(3) == 0 { None } else { Some([200, 0, 0]) });
            "color"
        }
        1 => {
            e.apply_highlight(if r.below(3) == 0 { None } else { Some([255, 241, 118]) });
            "highlight"
        }
        2 => {
            e.apply_ring_fill(if r.below(3) == 0 { None } else { Some([0, 200, 200]) });
            "ring fill"
        }
        3 => {
            e.add_attachment(if r.below(2) == 0 { AttachKind::Multi } else { AttachKind::Variable });
            "attachment"
        }
        4 => {
            let c = [EnhCmd::MarkAbsolute, EnhCmd::CreateOr, EnhCmd::CreateAnd, EnhCmd::Clear, EnhCmd::ClearAll][r.below(5)];
            e.enhanced_stereo(c);
            "enhanced stereo"
        }
        5 => {
            let p = Prop::ALL[r.below(Prop::ALL.len())];
            e.toggle_analysis(p);
            "analysis caption"
        }
        6 => {
            let at = (r.below(2) == 0 && !e.doc.bonds.is_empty()).then(|| r.below(e.doc.bonds.len()));
            e.set_reaction_center(at, RxnCenter::ALL[r.below(RxnCenter::ALL.len())]);
            "reaction centre"
        }
        7 => {
            let at = (r.below(2) == 0 && n > 0).then(|| r.below(n));
            e.set_reaction_stereo(at, RxnStereo::ALL[r.below(3)]);
            "reaction stereo"
        }
        8 => {
            if !e.doc.figures.is_empty() {
                let k = r.below(e.doc.figures.len());
                e.set_bracket_usage(k, crate::brackets::Usage::Sru);
            }
            "bracket usage"
        }
        9 => {
            e.add_frame(crate::figures::FigureKind::Rectangle, r.below(2) == 0);
            "frame"
        }
        10 => {
            if n > 0 {
                e.set_label_interpret(r.below(n), r.below(2) == 0);
            }
            "interpret"
        }
        11 => {
            e.toggle_atom_id();
            "atom id"
        }
        12 => {
            e.color_by_element();
            "by element"
        }
        13 => {
            // R4-1: Convert Name to Structure, with the name pasted below.
            let names = ["2-methylpyridine", "(R)-butan-2-ol", "bicyclo[2.2.1]heptane", "1H-indole"];
            let _ = e.insert_named(names[r.below(names.len())], r.below(2) == 0);
            "name to structure"
        }
        16 => {
            // Office round trip (R4-8): the EMF picture pastes back.
            let d = if e.selection.len() == 0 { e.doc.clone() } else { e.selection.crop(&e.doc) };
            if let Ok(cdx) = d.to_cdx() {
                let emf = d.emf_with_structure(true, Some(&cdx)).unwrap();
                let _ = e.paste_incoming(Some(crate::clipboard::Incoming::Metafile(emf)));
                if e.paste_settings.is_some() {
                    e.resolve_paste_settings(r.below(2) == 0)
                }
            }
            "metafile paste"
        }
        17 => {
            // RDfile export reads back and inserts with colour merge (R4-8).
            if let Ok(text) = crate::rdf::write(&e.doc) {
                let d = Doc::parse(&text, "rdf").expect("own RDfile reads back");
                e.insert_external(d);
            }
            let _ = crate::biopolymer::helm_natural_analog(&e.doc);
            "rdf insert"
        }
        18 => {
            // Stoichiometry grid (R4-2): place one, type into a cell, hide
            // a row or column, or move the limiting reagent.
            e.analyze_stoichiometry();
            if !e.doc.grids.is_empty() {
                let gi = r.below(e.doc.grids.len());
                let mut d = e.doc.clone();
                let row = r.below(4);
                let col = [Col::Mass, Col::Equiv, Col::Weight, Col::Molarity, Col::Density][r.below(5)];
                let _ = crate::stoich::set_cell(&mut d, gi, row, col, (r.below(3) > 0).then(|| r.f(0., 10.) as f64));
                let _ = crate::stoich::set_limiting(&mut d, gi, row);
                if r.below(2) == 0 {
                    d.grids[gi].hidden_cols.push(col);
                    d.grids[gi].hidden_rows.push(row)
                }
                e.change(d);
                let _ = crate::stoich::compute(&e.doc, gi);
            }
            "stoichiometry grid"
        }
        19 => {
            // Chemical Properties report caption (R4-2).
            if let Ok(p) = crate::chemprops::chem_props(&e.doc) {
                e.properties_report(&p)
            }
            "property report"
        }
        20 => {
            // R4-5: query properties, indicators, link nodes, generic labels,
            // and enumeration of the current drawing.
            use crate::query_ext::{Abundance, QAct, Translation};
            let ctx = Context::default();
            if n > 0 {
                let i = r.below(n);
                let a = match r.below(6) {
                    0 => crate::menus::Act::Query(QAct::Translation(i, Some(Translation::ALL[r.below(4)]))),
                    1 => crate::menus::Act::Query(QAct::Abundance(i, Some(Abundance::ALL[r.below(5)]))),
                    2 => crate::menus::Act::Query(QAct::LinkNode(i, Some((1, 1 + r.below(3) as u8)))),
                    3 => crate::menus::Act::Query(QAct::AtomIndicator(i)),
                    4 => crate::menus::Act::Generic(i, ["ARY", "G*", "Q", "AH"][r.below(4)]),
                    _ => crate::menus::Act::Query(QAct::AbnormalValence(i, Some(true))),
                };
                e.act(a, &ctx);
            }
            if !e.doc.bonds.is_empty() {
                let k = r.below(e.doc.bonds.len());
                e.act(crate::menus::Act::Query(QAct::BondRxnIndicator(k)), &ctx);
            }
            let _ = crate::enumerate::expand(&e.doc, 20);
            "query extras"
        }
        25 => {
            // R4-1 identifiers on whatever is drawn: InChI and its key read
            // back, the systematic name parses, and Paste InChI inserts.
            let d = if e.selection.len() == 0 { e.doc.clone() } else { e.selection.crop(&e.doc) };
            if let Ok(s) = crate::inchi::inchi(&d) {
                let _ = crate::inchi::inchikey(&s);
                if let Ok(back) = crate::inchi::parse(&s) {
                    let _ = back.marks(true);
                }
                if r.below(3) == 0 {
                    let _ = e.paste_text(Cmd::PasteInchi, &s);
                }
            }
            if let Ok(name) = crate::iupac::name_or_reason(&d) {
                let _ = crate::iupac::parse_doc(&name);
            }
            // R5-2: zwitterions named as the neutral compound.
            if r.below(4) == 0 {
                let p = crate::prefs::Prefs {
                    zwitterion_neutral: true,
                    ..Default::default()
                };
                if let Ok(name) = crate::prefs::with_test(p, || crate::iupac::name_or_reason(&d)) {
                    let _ = crate::iupac::parse_doc(&name);
                }
            }
            let _ = e.copy_as_text(Cmd::CopyHelmNatural);
            if r.below(3) == 0 {
                e.toggle_analysis(crate::linked::Prop::Name);
            }
            "identifiers"
        }
        26 => {
            // R4-8 exchange of the current drawing: WMF and RGfile write and
            // read back; the metafile also pastes.
            let d = e.doc.clone();
            let cdx = d.to_cdx().ok();
            let wmf = crate::emf::wmf::write(&d, r.below(2) == 0, cdx.as_deref());
            if let Ok(b) = crate::emf::embed::read_metafile(&wmf) {
                let _ = b.marks(true);
            }
            if r.below(2) == 0 {
                let _ = e.paste_incoming(Some(crate::clipboard::Incoming::Metafile(wmf)));
                if e.paste_settings.is_some() {
                    e.resolve_paste_settings(r.below(2) == 0)
                }
            }
            if let Ok(t) = crate::rdf::rgfile(&d) {
                let _ = Doc::parse(&t, "rgf").expect("own RGfile reads back");
            }
            "wmf and rgfile"
        }
        27 => {
            // R4-2 cuts and R4-5 expansion: every expanded drawing is a
            // consistent document of its own.
            let p = point(r, e);
            let q = point(r, e);
            let mut d = e.doc.clone();
            let mut ids = Default::default();
            match r.below(3) {
                0 => crate::fragment::gesture(&mut d, &mut ids, p, q, r.below(2) == 0),
                _ => crate::fragment::synth_gesture(&mut d, &mut ids, p, q, r.below(2) == 0),
            }
            e.change(d);
            e.selection = ids;
            let (docs, _, _) = crate::enumerate::expand(&e.doc, 8);
            for x in &docs {
                assert_consistent(&editor(x.clone()), "expanded structure");
            }
            "cut and expand"
        }
        _ => {
            e.toggle_show_stereo();
            "show stereo"
        }
    };
    format!("{what} on {sel}")
}

fn step(r: &mut Rng, e: &mut Editor, ctx: &Context) -> String {
    if r.below(5) == 0 {
        return feature_step(r, e);
    }
    match r.below(12) {
        0..=3 => {
            let tool = TOOLS[r.below(TOOLS.len())];
            let p = point(r, e);
            let q = if r.below(2) == 0 { p } else { point(r, e) };
            let free = r.below(4) == 0;
            e.tool = tool;
            // Ctrl+drag duplicates with the selection tools.
            e.frame.mods.ctrl = r.below(4) == 0;
            if tool == Tool::Select && r.below(2) == 0 {
                random_selection(r, e);
            }
            let (d, ids) = if tool == Tool::Select {
                e.select_drag(p, q, r.below(3) == 0)
            } else {
                e.gesture(tool, p, q, free)
            };
            e.selection = ids;
            e.change(d);
            e.frame.mods.ctrl = false;
            format!("gesture {} {p:?}->{q:?} alt={free}", tool.name())
        }
        4 => {
            random_selection(r, e);
            let cmd = CMDS[r.below(CMDS.len())];
            e.exec(cmd, ctx);
            format!("cmd {cmd:?} on {:?}", e.selection)
        }
        5 => {
            let cmd = CMDS[r.below(CMDS.len())];
            e.exec(cmd, ctx);
            format!("cmd {cmd:?}")
        }
        6 => {
            random_selection(r, e);
            let sel = format!("{:?}", e.selection);
            e.copy();
            e.paste();
            format!("copy+paste {sel}")
        }
        7 => {
            random_selection(r, e);
            let sel = format!("{:?}", e.selection);
            e.delete();
            format!("delete {sel}")
        }
        8 => {
            e.history(r.below(3) != 0);
            "undo/redo".into()
        }
        9 | 10 => {
            let d = &e.doc;
            let hot = if !d.bonds.is_empty() && r.below(2) == 0 {
                Some(Hot::Bond(r.below(d.bonds.len())))
            } else if !d.atoms.is_empty() {
                Some(Hot::Atom(r.below(d.atoms.len())))
            } else {
                None
            };
            e.selection = Default::default();
            e.set_hot(hot);
            let keys: Vec<char> = KEYS.chars().collect();
            let c = keys[r.below(keys.len())];
            if r.below(6) == 0 {
                e.hotkey_delete();
                format!("delete key on {hot:?}")
            } else {
                // Typed keys go through the status-bar miss report (R5-1).
                e.typed_key(c);
                assert!(!matches!(e.status_line(), crate::toolhelp::Line::Help("")));
                format!("key {c:?} on {hot:?}")
            }
        }
        _ => {
            let d = &e.doc;
            if d.atoms.is_empty() {
                return "noop".into();
            }
            let i = r.below(d.atoms.len());
            match r.below(6) {
                4 | 5 => {
                    // Overlapping atoms (bonded or not), as old or imported files have.
                    let mut d = e.doc.clone();
                    let p = d.atoms[i].p + if r.below(2) == 0 { V::ZERO } else { vec2(0.3, 0.) };
                    let j = d.add(p, "C");
                    if r.below(2) == 0 {
                        d.link(i, j, 1 + r.below(2) as u8)
                    }
                    e.change(d);
                    format!("overlap atom {j} on {i}")
                }
                0 => {
                    // R6-2: divalent, residue and nucleotide nicknames too.
                    let labels = ["OMe", "CO2Me", "Ph", "NHBoc", "OH", "Xyz", "Troc", "PEG3", "dA", "C2H4", "TIPDS", "DNAG"];
                    e.apply_label(&[i], labels[r.below(labels.len())]);
                    format!("label {i}")
                }
                1 => {
                    e.selection = Default::default();
                    e.selection.atoms = vec![i];
                    e.expand_labels();
                    format!("expand {i}")
                }
                2 => {
                    random_selection(r, e);
                    let sel = format!("{:?}", e.selection);
                    e.contract_selection("R1");
                    format!("contract {sel}")
                }
                _ => {
                    e.context_press(d.atoms[i].p);
                    e.toggle_atom_number(i);
                    format!("number {i}")
                }
            }
        }
    }
}

/// R7-5: Update hands the drawing to the server bridge and leaves the tab
/// up to date; the object content built from it (CDX for the container's
/// storage, an EMF picture carrying the same CDX) reads back.
fn ole_update_check(e: &mut Editor) {
    let keep = e.saved.clone();
    e.embed = Some(crate::ole_ui::Embed {
        app: "Microsoft Word".into(),
        ..Default::default()
    });
    e.act(crate::menus::Act::Ole(crate::ole_ui::OAct::Update), &Context::default());
    assert_eq!(crate::ole::take_edits().as_ref(), Some(&e.doc), "Update sends the drawing");
    assert_eq!(crate::ole::take_requests(), vec![crate::ole::ToCom::Update]);
    assert_eq!(e.saved, e.doc);
    if e.doc.atoms.len() < 60 {
        let c = crate::ole::Content::new(e.doc.clone());
        // Far-off drawings can leave the coordinate range when ChemDraw
        // files are read back (CDXML too); embedding must not do worse.
        if Doc::parse(&e.doc.cdxml(), "cdxml").is_ok() {
            assert!(Doc::from_cdx(&c.cdx).is_ok(), "embedded CDX reads back");
        }
        assert!(matches!(
            crate::emf::embed::extract(&c.emf),
            Some(crate::emf::embed::Embedded::Cdx(x)) if x == c.cdx
        ));
        let (w, h) = c.extent();
        assert!(w > 0 && h > 0);
    }
    e.embed = None;
    e.saved = keep;
}

/// R9-6: the 3D preview of the session's drawing (or of the structures
/// holding the selection) builds or says why not, its model is sound, and
/// the document is left exactly as it was.
fn preview3d_check(e: &Editor, step_no: usize) {
    if e.doc.atoms.len() > 30 {
        return;
    }
    let before = e.doc.clone();
    if let Ok(m) = crate::preview3d::model_of(&e.doc, &e.selection.atoms) {
        assert!(!m.atoms.is_empty(), "step {step_no}: empty model");
        assert_eq!(m.source.len(), m.atoms.len());
        assert!(m.atoms.iter().all(|a| a.0.iter().all(|c| c.is_finite())), "step {step_no}: model not finite");
        assert!(m.bonds.iter().all(|b| b.0 < m.atoms.len() && b.1 < m.atoms.len()));
        assert!(m.source.iter().flatten().all(|&i| i < e.doc.atoms.len()));
    }
    assert!(e.doc == before, "step {step_no}: the 3D preview changed the document");
}

#[test]
fn random_sessions_stay_consistent() {
    let ctx = Context::default();
    // FUZZ_FROM replays one failing seed quickly.
    let from = std::env::var("FUZZ_FROM").ok().and_then(|s| s.parse().ok()).unwrap_or(1u64);
    for seed in from..=std::env::var("FUZZ").ok().and_then(|s| s.parse().ok()).unwrap_or(60u64) {
        let mut r = Rng(seed.wrapping_mul(0x9E37_79B9_7F4A_7C15) | 1);
        let mut e = Editor::default();
        // The Template tool stamps a bridged template with a coloured atom
        // (R4-4: colours join the palette, Clean Up uses the cage layout).
        let mut t = crate::template_sets::cage_doc("bicyclo[2.2.1]heptane").unwrap();
        t.atoms[6].color = Some([200, 0, 0]);
        e.library.active = t;
        let mut log = vec![];
        let mut max = 0;
        for step_no in 0..80 {
            // R7-5, without random draws so every seed's session is
            // unchanged: File ▸ Update of a drawing embedded in Office.
            if step_no % 16 == 15 {
                ole_update_check(&mut e)
            }
            // R8-F, also without random draws: the session's shapes filled,
            // shaded and shadowed in turn keep their looks through CDXML
            // and CDX and draw without panicking.
            if step_no % 16 == 7 {
                fills_check(&e, step_no)
            }
            // R8-T, also without random draws: drag and double-click the
            // wrap handle of the first caption.
            if step_no % 16 == 7 {
                wrap_handle_check(&mut e)
            }
            // R9-6, also without random draws: View ▸ 3D Preview.
            if step_no % 16 == 11 {
                preview3d_check(&e, step_no)
            }
            // R8 review, without random draws and in every fourth session
            // only: the round-8 page (shapes, orbitals, pictures, wrapped
            // captions, block arrows, drawing order, residues) is inserted,
            // so the later random edits work on it.
            if step_no == 40 && seed % 4 == 0 {
                e.insert_doc(Doc::parse(&r8_fixture(), "cdxml").unwrap());
                assert_consistent(&e, &format!("seed {seed}: R8 page inserted"));
                r8_exchange(&e.doc, &format!("seed {seed}: R8 page inserted"));
            }
            if std::env::var("FUZZLOG").is_ok_and(|v| v == seed.to_string()) {
                eprintln!("before: sel {:?}, notes {}", e.selection, e.doc.notes.len());
            }
            let what = step(&mut r, &mut e, &ctx);
            if std::env::var("FUZZLOG").is_ok_and(|v| v == seed.to_string()) {
                eprintln!("step: {what}");
            }
            log.push(what);
            if e.doc.atoms.len() > 400 {
                e.doc = Doc::default();
                e.selection = Default::default();
            }
            let tail = log[log.len().saturating_sub(6)..].join("\n  ");
            assert_consistent(&e, &format!("seed {seed}, after\n  {tail}"));
            max = max.max(e.doc.atoms.len());
        }
        if std::env::var("FUZZ").is_ok() {
            eprintln!(
                "seed {seed}: max {max} atoms, {} groups, {} symbols, {} circles, {} arrows",
                e.doc.groups.len(),
                e.doc.symbols.len(),
                e.doc.ring_circles.len(),
                e.doc.arrows.len()
            );
        }
    }
}

fn fills_check(e: &Editor, step_no: usize) {
    use crate::figures::Shade;
    let mut d = e.doc.clone();
    let shades = [Shade::Flat, Shade::Shaded, Shade::Linear, Shade::Faded];
    for (i, f) in d.figures.iter_mut().enumerate() {
        if f.is_closed() && !f.kind.orbital() && f.bio.is_none() && f.spectrum.is_none() && f.embedded.is_none() {
            f.pen.filled = !(i + step_no).is_multiple_of(3);
            f.pen.shade = shades[(i + step_no) % 4];
            f.shadow = (i + step_no).is_multiple_of(2);
        }
    }
    for a in &mut d.arrows {
        if a.2 == crate::arrows::Kind::Hollow {
            a.5.block = Some(crate::fills::Block { spacing: 900, lw: 1., fade: Some(300) })
        }
    }
    let _ = d.marks(true);
    let before = crate::fills::counts(&d);
    let back = Doc::parse(&d.cdxml(), "cdxml").unwrap();
    assert_eq!(crate::fills::counts(&back), before, "fills through CDXML at step {step_no}");
    let back = Doc::from_cdx(&d.to_cdx().unwrap()).unwrap();
    assert_eq!(crate::fills::counts(&back), before, "fills through CDX at step {step_no}");
}

/// Drags the first caption's wrap handle through Select (one undo step),
/// then double-clicks it to clear the width (R8-T).
fn wrap_handle_check(e: &mut Editor) {
    if e.doc.notes.is_empty() {
        return;
    }
    let (tool, sel) = (e.tool, e.selection.clone());
    e.tool = crate::editor::Tool::Select;
    e.selection = crate::selection::Selection { notes: vec![0], ..Default::default() };
    let h = crate::capwrap::handle_pos(&e.doc, &e.doc.notes[0]);
    let (d, s) = e.select_drag(h, h - vec2(25., 0.), false);
    let steps = e.undo.len();
    let changed = d != e.doc;
    if changed {
        e.change(d);
        e.selection = s;
    }
    assert_eq!(e.undo.len(), steps + usize::from(changed));
    assert_consistent(e, "wrap handle drag");
    if let Some(w) = e.doc.notes.first().and_then(|c| c.2.wrap) {
        assert!(w >= 1. && w.is_finite(), "{w}");
        let h = crate::capwrap::handle_pos(&e.doc, &e.doc.notes[0]);
        // A turned caption shows no wrap handle, so the double-click is not
        // taken and the width stays (a turned wrapped caption only turns up
        // in some random streams).
        if !crate::cdxml_attrs::upright(&e.doc.notes[0].2.angle) {
            assert!(!crate::capwrap::double_click(e, h));
            assert_eq!(e.doc.notes[0].2.wrap, Some(w));
            e.tool = tool;
            e.selection = sel;
            return;
        }
        assert!(crate::capwrap::double_click(e, h));
        assert_eq!(e.doc.notes[0].2.wrap, None);
        assert_consistent(e, "wrap handle double-click");
    }
    e.tool = tool;
    e.selection = sel;
}

fn editor(d: Doc) -> Editor {
    Editor {
        doc: d,
        ..Default::default()
    }
}


#[test]
fn empty_document_is_harmless() {
    let ctx = Context::default();
    // Empty document: every safe command and key is harmless.
    let mut e = Editor::default();
    for &c in CMDS {
        e.exec(c, &ctx);
        assert_consistent(&e, &format!("empty {c:?}"));
    }
    for c in KEYS.chars() {
        e.hotkey_char(c);
        assert_consistent(&e, &format!("empty key {c}"));
    }
    e.hotkey_delete();
    e.hotkey_enter();
    e.walk(vec2(1., 0.));
    e.jump(vec2(1., 0.));
    e.jump_fragment(vec2(1., 0.));
    e.copy();
    e.paste();
    e.expand_labels();
    e.contract_selection("Me");
    assert_consistent(&e, "empty misc");
}

#[test]
fn nickname_label_survives_mol_and_cdxml() {
    let mut d = Doc::from_smiles("CC").unwrap();
    d.set_label(1, "OMe");
    let f = d.analyze().formula();
    let mol = d.to_mol().unwrap();
    let back = Doc::parse(&mol, "mol").unwrap();
    assert_eq!(back.analyze().formula(), f);
    let cdxml = d.cdxml();
    let back = Doc::parse(&cdxml, "cdxml").unwrap();
    assert_eq!(back.analyze().formula(), f);
}

#[test]
fn example_files_load_and_survive_editing() {
    let ctx = Context::default();
    for (name, text, ext) in [
        ("arrows", include_str!("../examples/arrows.bond"), "bond"),
        ("captions", include_str!("../examples/captions.bond"), "bond"),
        ("fills", include_str!("../examples/fills.bond"), "bond"),
        ("illustrations", include_str!("../examples/illustrations.bond"), "bond"),
        ("linked", include_str!("../examples/linked.bond"), "bond"),
        ("numbered", include_str!("../examples/numbered.bond"), "bond"),
        ("steps", include_str!("../examples/steps.bond"), "bond"),
        ("reaction", include_str!("../examples/reaction.cdxml"), "cdxml"),
        ("aspirin", include_str!("../examples/aspirin.smi"), "smi"),
        ("elements", include_str!("../examples/elements.smi"), "smi"),
        ("isotopes", include_str!("../examples/isotopes.smi"), "smi"),
        ("mapped", include_str!("../examples/mapped.smi"), "smi"),
        ("radicals", include_str!("../examples/radicals.smi"), "smi"),
    ] {
        let d = Doc::parse(text, ext).unwrap_or_else(|e| panic!("{name}: {e}"));
        let mut e = editor(d);
        assert_consistent(&e, name);
        for cmd in [
            Cmd::SelectAll,
            Cmd::Group,
            Cmd::FlipH,
            Cmd::Rotate180V,
            Cmd::CleanUpStructure,
            Cmd::CleanUpReaction,
            Cmd::ToggleAromatic,
            Cmd::CheckStructure,
            Cmd::ToggleHydrogens,
            Cmd::Undo,
            Cmd::Redo,
        ] {
            e.exec(cmd, &ctx);
            assert_consistent(&e, &format!("{name} {cmd:?}"));
        }
        e.selection = crate::selection::Selection::all(&e.doc);
        e.copy();
        e.paste();
        assert_consistent(&e, &format!("{name} paste"));
        e.selection = crate::selection::Selection::all(&e.doc);
        e.delete();
        assert_consistent(&e, &format!("{name} delete"));
        e.history(true);
        e.history(true);
        assert_consistent(&e, &format!("{name} undo"));
        // Exchange formats keep the structure.
        if !e.doc.atoms.is_empty() {
            let back = Doc::parse(&e.doc.cdxml(), "cdxml").unwrap_or_else(|x| panic!("{name} cdxml: {x}"));
            assert_eq!(back.atoms.len(), e.doc.atoms.len(), "{name} cdxml atoms");
        }
    }
}



fn run_keys(e: &mut Editor, ctx: &Context, m: eframe::egui::Modifiers, events: Vec<eframe::egui::Event>) {
    let input = eframe::egui::RawInput {
        events,
        modifiers: m,
        ..Default::default()
    };
    let _ = ctx.run(input, |c| e.keys(c));
}
fn key(k: eframe::egui::Key, m: eframe::egui::Modifiers) -> eframe::egui::Event {
    eframe::egui::Event::Key {
        key: k,
        physical_key: None,
        pressed: true,
        repeat: false,
        modifiers: m,
    }
}

#[test]
fn keyboard_equals_plus_and_accelerators_end_to_end() {
    use eframe::egui::{Event, Key, Modifiers};
    let ctx = Context::default();
    let mut e = editor(Doc::from_smiles("CCN").unwrap());
    let n = e.doc.atoms.iter().position(|a| a.e == "N").unwrap();
    e.set_hot(Some(Hot::Atom(n)));
    // Shift+= types "+": Charge+ on the hotspot atom, not Choose Nickname.
    run_keys(&mut e, &ctx, Modifiers::SHIFT, vec![key(Key::Equals, Modifiers::SHIFT), Event::Text("+".into())]);
    assert_eq!(e.doc.atoms[n].q, 1);
    assert!(e.labels.chooser.is_none());
    // "=" opens Choose Nickname.
    run_keys(&mut e, &ctx, Modifiers::NONE, vec![key(Key::Equals, Modifiers::NONE), Event::Text("=".into())]);
    assert!(e.labels.chooser.is_some());
    e.labels.chooser = None;
    // Ctrl+E / Ctrl+L toggle Fixed Angles / Fixed Lengths once each.
    let (a, l) = (e.bond_tools.fixed_angles, e.bond_tools.fixed_lengths);
    let ctrl = Modifiers::COMMAND;
    run_keys(&mut e, &ctx, ctrl, vec![key(Key::E, ctrl)]);
    run_keys(&mut e, &ctx, ctrl, vec![key(Key::L, ctrl)]);
    assert_eq!((e.bond_tools.fixed_angles, e.bond_tools.fixed_lengths), (!a, !l));
    // Ctrl+Z undoes the charge exactly once.
    run_keys(&mut e, &ctx, ctrl, vec![key(Key::Z, ctrl)]);
    assert_eq!(e.doc.atoms[n].q, 0);
}

// ---------------------------------------------------------------------------
// Round-3 review regressions.
// ---------------------------------------------------------------------------

/// Fe–* with the `*` node first, a 6-ring (atoms 2..=7) with a methyl on
/// atom 7, and a multicenter attachment over ring atoms 2..=6.
fn node_before_ring() -> Doc {
    use crate::attach::{AttachKind, Attachment};
    let mut d = Doc::default();
    let node = d.add(vec2(0., 0.), "*");
    let fe = d.add(vec2(0., -30.), "Fe");
    d.link(node, fe, 1);
    let ring: Vec<usize> = (0..6)
        .map(|k| {
            let t = k as f32 * std::f32::consts::TAU / 6.;
            d.add(vec2(30. * t.cos(), 30. * t.sin()), "C")
        })
        .collect();
    for k in 0..6 {
        d.link(ring[k], ring[(k + 1) % 6], 1)
    }
    let me = d.add(vec2(60., 0.), "C");
    d.link(ring[5], me, 1);
    d.attachments.push(Attachment {
        node,
        atoms: ring[..5].to_vec(),
        kind: AttachKind::Multi,
    });
    d
}

#[test]
fn contract_counts_attachment_nodes_removed_with_their_atoms() {
    // Contracting the ring removes atoms 2..=6, which also removes the `*`
    // node (index 0) of the attachment over them. The returned index must
    // still be the relabeled atom, not its neighbour.
    let mut e = editor(node_before_ring());
    e.selection.atoms = (2..=7).collect();
    assert!(e.contract_selection("Ph"), "{}", e.status);
    let i = e.selection.atoms[0];
    assert!(i < e.doc.atoms.len());
    assert_eq!(e.doc.atoms[i].e, "Ph", "selection points at {:?}", e.doc.atoms[i].e);
    assert_consistent(&e, "contract with attachment");
}

#[test]
fn merging_attachment_atoms_keeps_the_attachment_and_indices() {
    let mut d = node_before_ring();
    // Two loose atoms exactly on ring atoms 2 and 3; merge the ring atoms
    // into them.
    let a = d.add(d.atoms[2].p, "C");
    let b = d.add(d.atoms[3].p, "C");
    let before: Vec<V> = d.atoms.iter().map(|x| x.p).collect();
    let map = crate::transform::merge_atoms(&mut d, &[(a, 2), (b, 3)]);
    assert_eq!(d.attachments.len(), 1, "the attachment survives the merge");
    let att = &d.attachments[0];
    assert_eq!(att.atoms.len(), 5, "merged atoms stay in the attachment: {att:?}");
    assert!(att.atoms.contains(&map[a]) && att.atoms.contains(&map[b]));
    for (i, p) in before.iter().enumerate() {
        if i != 2 && i != 3 {
            assert_eq!(d.atoms[map[i]].p, *p, "atom {i} maps to {}", map[i]);
        }
    }
    let e = editor(d);
    assert_consistent(&e, "merge with attachment");
}

#[test]
fn text_menu_ignores_a_label_editor_whose_atom_is_gone() {
    let ctx = Context::default();
    let mut e = editor(Doc::from_smiles("CCO").unwrap());
    e.open_label_editor(2);
    let mut d = e.doc.clone();
    d.remove(vec![1, 2]);
    e.change(d);
    for c in [Cmd::Justified, Cmd::StackedAbove, Cmd::Automatic, Cmd::Bold, Cmd::InterpretChemically] {
        e.exec(c, &ctx);
    }
    assert_consistent(&e, "stale label editor");
}

#[test]
fn pasted_linked_caption_describes_the_pasted_molecule() {
    use crate::linked::Prop;
    let mut e = editor(Doc::from_smiles("c1ccccc1").unwrap());
    e.toggle_analysis(Prop::Formula);
    assert_eq!(e.doc.notes.len(), 1);
    let n = e.doc.atoms.len();
    e.selection = crate::selection::Selection::all(&e.doc);
    e.copy();
    e.paste();
    assert_eq!(e.doc.notes.len(), 2);
    let anchor = e.doc.notes[1].2.link.as_ref().expect("pasted caption stays linked").anchor;
    assert!(anchor >= n, "pasted caption anchored to the original molecule (atom {anchor})");
    // Add a methyl to the copy: only its caption changes.
    let mut d = e.doc.clone();
    let m = d.add(d.atoms[n].p + vec2(30., 0.), "C");
    d.link(n, m, 1);
    e.change(d);
    assert!(e.doc.notes[0].1.contains("C6H6"), "{}", e.doc.notes[0].1);
    assert!(e.doc.notes[1].1.contains("C7H8"), "{}", e.doc.notes[1].1);
    // Deleting the original deletes only its caption.
    e.selection = Default::default();
    e.selection.atoms = (0..n).collect();
    e.delete();
    assert_eq!(e.doc.notes.len(), 1);
    assert!(e.doc.notes[0].1.contains("C7H8"));
}

#[test]
fn duplicated_linked_caption_and_stereo_flag_follow_the_copy() {
    use crate::linked::Prop;
    let mut e = editor(Doc::from_smiles("CC(O)CC").unwrap());
    e.toggle_analysis(Prop::Formula);
    e.doc.stereo_flags.push(crate::enhanced::StereoFlag {
        kind: crate::enhanced::FlagKind::Absolute,
        atom: 1,
        offset: vec2(20., 20.),
    });
    let n = e.doc.atoms.len();
    let mut all = crate::selection::Selection::all(&e.doc);
    all.atoms.sort_unstable();
    let (d, _) = crate::transform::duplicate(&e.doc, &all, vec2(200., 0.));
    assert_eq!(d.notes.len(), 2);
    assert_eq!(d.notes[1].2.link.as_ref().unwrap().anchor, n, "copy's caption anchors the copy");
    assert_eq!(d.stereo_flags.len(), 2);
    assert_eq!(d.stereo_flags[1].atom, n + 1);
    // Copy and paste keeps the flag too.
    e.selection = all;
    e.copy();
    e.paste();
    assert_eq!(e.doc.stereo_flags.len(), 2);
    assert_eq!(e.doc.stereo_flags[1].atom, n + 1);
    assert_consistent(&e, "flags after paste");
}

#[test]
fn hostile_round3_references_in_a_bond_file_are_harmless() {
    // Indices past the end in every round-3 array, odd label angles and
    // free-site counts: loading must succeed or fail cleanly, and every
    // per-frame and save path must cope.
    let mut e = editor(Doc::from_smiles("CCO").unwrap());
    e.toggle_analysis(crate::linked::Prop::Formula);
    let mut v = serde_json::to_value(&e.doc).unwrap();
    v["notes"][0][2]["link"]["anchor"] = 99.into();
    v["stereo_flags"] = serde_json::json!([{ "kind": "Absolute", "atom": 42, "offset": { "x": 1, "y": 1 } }]);
    v["ring_fills"] = serde_json::json!([{ "atoms": [0, 1, 77], "rgb": [1, 2, 3] }]);
    v["attachments"] = serde_json::json!([{ "node": 1, "atoms": [0, 55], "kind": "Multi" }]);
    v["atoms"][0]["label_angle"] = 1e30.into();
    v["atoms"][1]["free_sites"] = 250.into();
    let text = v.to_string();
    let d = Doc::parse(&text, "bond").expect("loads with the bad references dropped");
    assert!(d.stereo_flags.is_empty() && d.notes[0].2.link.is_none());
    assert_eq!((d.atoms[0].label_angle.is_finite(), d.atoms[1].free_sites), (true, Some(9)));
    let ctx = Context::default();
    let mut e = editor(d);
    let _ = e.doc.cdxml();
    let _ = e.doc.to_mol();
    let _ = crate::v3000::write(&e.doc);
    for c in [
        Cmd::SelectAll,
        Cmd::AutonumberReaction,
        Cmd::ClearReactionNumbers,
        Cmd::ShowStereo,
        Cmd::CleanUpStructure,
        Cmd::FlipH,
        Cmd::Undo,
    ] {
        e.exec(c, &ctx);
        let _ = e.doc.marks(true);
        let _ = e.doc.svg(false);
    }
    e.selection = crate::selection::Selection::all(&e.doc);
    e.copy();
    e.paste();
    e.delete();
    assert_consistent(&e, "hostile file");
}

#[test]
fn relabeling_an_attachment_node_makes_it_an_ordinary_atom() {
    let mut e = editor(node_before_ring());
    e.set_hot(Some(Hot::Atom(0)));
    e.hotkey_char('o');
    assert_eq!(e.doc.atoms[0].e, "O");
    assert!(e.doc.attachments.is_empty(), "stale record {:?}", e.doc.attachments);
    // The atom is no longer pinned to the ring centroid.
    let mut d = e.doc.clone();
    d.atoms[0].p = vec2(500., 500.);
    e.change(d);
    assert_eq!(e.doc.atoms[0].p, vec2(500., 500.));
    let back = Doc::parse(&e.doc.cdxml(), "cdxml").unwrap();
    assert_eq!(back.attachments.len(), e.doc.attachments.len());
}

#[test]
fn every_safe_command_keeps_example_drawings_consistent() {
    // Every TABLE command except those that touch files, the system
    // clipboard, the window or the browser, on each example drawing with a
    // random selection, followed by undo.
    use Cmd::*;
    let skip = [
        New, Open, Close, Save, SaveAs, Print, Exit, Cut, Copy, CopyCdxml, CopySmiles, CopyMolV3000,
        CopyMolfile, CopyHelm, CopyHelmNatural, CopyImage, Paste, PasteSmiles, PasteMol, PasteHelm, CopyInchi,
        CopyInchiKey, PasteInchi, PasteFastaPeptide, PasteFastaDna, PasteFastaRna, PasteBiopolymer,
        Revert, InsertFile, HelpContents, Minimize, Repeat, ExpandGenericSdf,
        // R5-5: file dialogs and the browser.
        ImportStyleSheet, ImportTemplates, GettingStarted,
    ];
    let ctx = Context::default();
    let mut r = Rng(0x5eed);
    for (name, text, ext) in [
        ("arrows", include_str!("../examples/arrows.bond"), "bond"),
        ("captions", include_str!("../examples/captions.bond"), "bond"),
        ("illustrations", include_str!("../examples/illustrations.bond"), "bond"),
        ("steps", include_str!("../examples/steps.bond"), "bond"),
        ("reaction", include_str!("../examples/reaction.cdxml"), "cdxml"),
        ("mapped", include_str!("../examples/mapped.smi"), "smi"),
    ] {
        for row in crate::commands::TABLE {
            let cmd = row.0;
            if skip.contains(&cmd) {
                continue;
            }
            let mut e = editor(Doc::parse(text, ext).unwrap());
            for _ in 0..3 {
                random_selection(&mut r, &mut e);
                if r.below(2) == 0 {
                    e.selection.notes = (0..e.doc.notes.len()).filter(|_| r.below(2) == 0).collect();
                }
                e.exec(cmd, &ctx);
                assert_consistent(&e, &format!("{name} {cmd:?}"));
            }
            e.history(true);
            assert_consistent(&e, &format!("{name} {cmd:?} undo"));
        }
    }
}

// ---------------------------------------------------------------------------
// Round-4 review regressions.
// ---------------------------------------------------------------------------

#[test]
fn restack_keeps_annotations_on_their_objects() {
    use crate::annotate::Subject;
    let ctx = Context::default();
    let mut e = editor(Doc::default());
    for k in 0..3 {
        e.doc.notes.push(crate::captions::Caption::plain(vec2(0., 30. * k as f32), format!("c{k}")));
    }
    e.annotate(Subject::Note(0), vec![("Name".into(), "first".into())]);
    e.selection = Default::default();
    e.selection.notes = vec![0];
    e.exec(Cmd::SendToBack, &ctx);
    e.selection.notes = vec![0];
    e.exec(Cmd::BringToFront, &ctx);
    let k = e.doc.notes.iter().position(|n| n.1 == "c0").unwrap();
    assert_eq!(e.doc.annotations_of(Subject::Note(k)).len(), 1, "annotation left caption c0 ({:?})", e.doc.annotations);
}

#[test]
fn paste_inchi_refuses_huge_counts_quickly() {
    for t in ["InChI=1S/C999999999999", "InChI=1S/99999999999CH4", "InChI=1S/C2000000000H6O", "InChI=1S/", "InChI=1S/C2H6O/c1-2-3/h3H,2H2,1H3/q+99999999999", "InChI=1S/CH4/h99999999999*1H4", "InChI=1S/CH4/c99999999999*", "InChI=1S/C2H6O/c1-2-3/h3H,2H2,1H3/q+999999/p-99999", "InChI=1S/2000C/c1-2"] {
        let t0 = std::time::Instant::now();
        let _ = crate::inchi::parse(t);
        assert!(t0.elapsed().as_secs_f32() < 2., "{t} took {:?}", t0.elapsed());
        assert!(crate::inchi::parse(t).is_err(), "{t}");
    }
}

#[test]
fn name_to_structure_copes_with_odd_names() {
    for t in [
        "", "(", ")", "-", "[", "bicyclo[]heptane", "bicyclo[99999.99999.99999]heptane", "bicyclo[2.2.1]",
        "spiro[0.0]propane", "spiro[999.999]undecane", "tricyclo[2.2.1.0]heptane", "tricyclo[2.2.1.0^{9,9}]heptane",
        "1,1,1,1,1,1,1,1,1,1,1-undecamethylbutane", "hectane", "pentacontane", "99-methylpropane", "0-methylpropane",
        "(R)-", "(R,S,R,S,R)-methane", "rac-(Z)-ethene", "2-methyl-2-methyl-2-methylpropane", "polyethylene",
        "naphthalen-99-ol", "1H-indol-0-yl", "4-methylbenzenesulfonamide-", "N,N,N,N-tetramethylamine",
        "cyclo", "cyclopropane-1,1,1,1-tetrol", "benzene-1,2,3,4,5,6,7-heptol", "ethan-1-ol-2-ol", "methyl", "yl",
        "tricyclo[3.3.1.1^{3,7}]decane", "tricyclo[3.3.1.13,7]decane", "dodecahydro", "hexadecahydrophenanthrene",
        "sodium sodium sodium", "decasodium", "undecahydrate", "methane undecahydrochloride", "compound with",
        "a compound with b and c (1:1:1)", "methane compound with methane (99:1)", " anhydride", "anhydride anhydride",
        "methane oxime oxime", "furan-2(3H", "furan-2()-one", "furan-(3H)-one", "naphthalen-1(99H)-one", "magnesium",
        "(²H₉₉)methane", "(¹³C₉)methane", "methyl(2H)", "oxyl", "lithiumlithium", "bis(chloride) sodium",
        // R7-2: dictionary names, abbreviations and CAS-shaped text.
        "DMAP", "dmap", "  m-CPBA ", "mCPBA", "Pd(PPh3)4", "Grubbs II", "grubbs iii", "EDC·HCl",
        "50-78-2", "50-78-3", "0-00-0", "1234567-89-5", "12345678-90-1", "-", "--", "1--1", "7732-18-5",
        "α-pinene", "alpha", "γ-", "·", "ATP ATP", "ATP hydrochloride", "DMAP dihydrate",
    ] {
        let _ = crate::iupac::parse_doc(t);
        let _ = crate::iupac::parse(t);
        let _ = crate::names::resolve(t);
    }
    let long = "methyl".repeat(5000) + "propane";
    let _ = crate::iupac::parse(&long);
    let long = format!("{}propane", "2-".repeat(3000));
    let _ = crate::iupac::parse(&long);
}

#[test]
fn rdfile_reader_copes_with_broken_records() {
    for t in [
        "", "$RDFILE 1\n", "$RDFILE 1\n$DATM 01/01/01 00:00\n$RFMT\n", "$RDFILE 1\n$RFMT\n$RXN\n",
        "$RDFILE 1\n$MFMT\n", "$RDFILE 1\n$MFMT\n$DTYPE X\n", "$RDFILE 1\n$MFMT\n$DATUM y\n",
        "$RDFILE 1\n$RFMT $RIREG 9\n$RXN\n\n\n\n  1  1\n$MOL\n", "$DTYPE\n$DATUM\n",
        "$RDFILE 1\n$MFMT $MIREG 1\n\n\n\n  0  0  0  0  0  0            999 V2000\nM  END\n$DTYPE A\n$DATUM ",
    ] {
        let _ = crate::rdf::read(t);
        let _ = Doc::parse(t, "rdf");
        let _ = Doc::parse(t, "rgf");
    }
}

#[test]
fn damaged_metafiles_paste_without_panicking() {
    let mut r = Rng(7);
    let d = Doc::from_smiles("c1ccccc1").unwrap();
    let cdx = d.to_cdx().unwrap();
    let emf = d.emf_with_structure(true, Some(&cdx)).unwrap();
    let wmf = crate::emf::wmf::write(&d, true, Some(&cdx));
    for base in [emf, wmf] {
        for _ in 0..3000 {
            let mut b = base.clone();
            match r.below(3) {
                0 => b.truncate(r.below(b.len() + 1)),
                1 => {
                    for _ in 0..1 + r.below(8) {
                        let i = r.below(b.len());
                        b[i] = r.next() as u8
                    }
                }
                _ => {
                    let i = r.below(b.len());
                    let v = (r.next() as u32).to_le_bytes();
                    for (k, x) in v.iter().enumerate() {
                        if i + k < b.len() {
                            b[i + k] = *x
                        }
                    }
                }
            }
            let _ = crate::emf::embed::read_metafile(&b);
            let _ = crate::clipboard::decode(&crate::clipboard::Incoming::Metafile(b));
        }
    }
}

/// R12-2: ChemDraw 23-shaped CDX (UTF-8 runs, 2-byte ids, 3D curve points,
/// local properties), damaged, never panics the reader, the unknown-tag
/// count or the status note, and what reads resaves.
#[test]
fn damaged_chemdraw_23_cdx_never_panics() {
    let mut r = Rng(1212);
    let base = crate::tests_r12_c1::cdx_of(&crate::tests_r12_c1::chemdraw23());
    for _ in 0..4000 {
        let mut b = base.clone();
        match r.below(4) {
            0 => b.truncate(28 + r.below(b.len() - 27)),
            1 => {
                for _ in 0..1 + r.below(8) {
                    let i = 28 + r.below(b.len() - 28);
                    b[i] = r.next() as u8
                }
            }
            2 => {
                // A length field made huge or zero.
                let i = 28 + r.below(b.len() - 30);
                let v = [0u16, 1, 0xfffe, 0xffff][r.below(4)].to_le_bytes();
                b[i] = v[0];
                b[i + 1] = v[1];
            }
            _ => {
                let i = 28 + r.below(b.len() - 28);
                let v = (r.next() as u32).to_le_bytes();
                for (k, x) in v.iter().enumerate() {
                    if i + k < b.len() {
                        b[i + k] = *x
                    }
                }
            }
        }
        let _ = crate::cdx::unknown_tags(&b);
        let _ = crate::cdx::unread_note(&b);
        let _ = crate::cdx::to_cdxml(&b);
        if let Ok(d) = Doc::from_cdx(&b) {
            let _ = Doc::parse(&d.cdxml(), "cdxml").expect("a CDX that reads resaves as CDXML");
        }
    }
}

#[test]
fn hostile_round4_values_in_a_bond_file_are_clamped() {
    let mut e = editor(Doc::from_smiles("CC(O)CC").unwrap());
    let mut v = serde_json::to_value(&e.doc).unwrap();
    v["atoms"][0]["obj_style"] = serde_json::json!({"hash": 0.000001, "stroke": 1e9, "bold": -5.0, "spacing": 1e-9, "bond_length": 1e30, "margin_width": -1.0});
    v["atoms"][1]["link"] = serde_json::json!([200, 3]);
    v["bond_meta"] = serde_json::json!([{"obj_style": {"hash": 0.000001, "stroke": 1e9, "bold": 1e9, "spacing": 1e-9}}, {}, {}, {}]);
    let text = v.to_string();
    {
        let d = Doc::parse(&text, "bond").expect("loads with the values clamped");
        assert_eq!(d.atoms[1].link, Some((20, 20)));
        e = editor(d);
        let t0 = std::time::Instant::now();
        let _ = e.doc.marks(true);
        let _ = e.doc.svg(false);
        assert!(t0.elapsed().as_secs_f32() < 2., "slow render {:?}", t0.elapsed());
        let s = crate::objsettings::bond_style(&e.doc, 0);
        assert!(s.valid(), "{s:?}");
        let s = crate::objsettings::atom_style(&e.doc, 0);
        assert!(s.valid(), "{s:?}");
        let _ = crate::enumerate::expand(&e.doc, 50);
        assert_consistent(&e, "hostile r4");
    }
}


#[test]
fn removing_a_caption_keeps_later_annotations_and_groups() {
    use crate::annotate::Subject;
    let mut e = editor(Doc::from_smiles("CC").unwrap());
    for k in 0..3 {
        e.doc.notes.push(crate::captions::Caption::plain(vec2(0., 30. * k as f32), format!("c{k}")));
    }
    e.annotate(Subject::Note(2), vec![("Name".into(), "last".into())]);
    e.selection = Default::default();
    e.selection.notes = vec![1, 2];
    e.exec(Cmd::Group, &Context::default());
    // Clearing caption 0 in the caption editor removes it.
    e.begin_caption(V::ZERO, Some(0));
    e.apply_caption(true);
    let k = e.doc.notes.iter().position(|n| n.1 == "c2").unwrap();
    assert_eq!(e.doc.annotations_of(Subject::Note(k)).len(), 1, "{:?}", e.doc.annotations);
    assert!(e.doc.groups.iter().all(|g| g.notes.iter().all(|&i| i < e.doc.notes.len())));
    assert_consistent(&e, "caption removed");
}

#[test]
fn expanded_structures_drop_objects_of_the_source_drawing() {
    use crate::annotate::Subject;
    // A generic structure next to a reaction with a grid, a table, a gel and
    // annotations on a caption and an arrow.
    let mut d = Doc::parse(include_str!("../examples/steps.bond"), "bond").unwrap();
    let mut e = editor(d.clone());
    e.analyze_stoichiometry();
    e.insert_table(vec2(400., 400.), 2, 2);
    e.insert_gel(2);
    d = e.doc.clone();
    d.notes.push(crate::captions::Caption::plain(vec2(0., -90.), "note".into()));
    d.set_annotations(Subject::Note(d.notes.len() - 1), vec![("Name".into(), "n".into())]);
    d.set_annotations(Subject::Arrow(0), vec![("Name".into(), "a".into())]);
    d.set_annotations(Subject::Atom(0), vec![("Name".into(), "atom".into())]);
    let (docs, _, _) = crate::enumerate::expand(&d, 4);
    assert!(!docs.is_empty());
    for x in &docs {
        assert!(x.grids.is_empty() && x.tables.is_empty() && x.gels.is_empty());
        assert_eq!(x.annotations.len(), 1, "{:?}", x.annotations);
        assert_consistent(&editor(x.clone()), "expanded");
    }
}

#[test]
fn inchi_of_a_nickname_next_to_stereo_uses_the_expanded_drawing() {
    // Fuzz find: (E)-CH3–CH=CH–OMe drawn with an "OMe" label. The label
    // expands to extra atoms, which the stereo layer indexed in the drawn
    // structure (index out of bounds).
    for (b, want) in [('E', "/b3-4+"), ('Z', "/b3-4-")] {
        let mut d = crate::inchi::stereo_doc("CC=CC", &[], &[(1, 2, b)]);
        d.set_label(3, "OMe");
        let s = crate::inchi::inchi(&d).unwrap();
        assert!(s.starts_with("InChI=1S/C4H8O/"), "{s}");
        let plain = crate::inchi::stereo_doc("CC=COC", &[], &[(1, 2, b)]);
        assert_eq!(s, crate::inchi::inchi(&plain).unwrap(), "{want}");
    }
}

#[test]
fn every_enabled_context_action_has_an_effect_and_keeps_the_drawing_consistent() {
    // Atom, bond, grid, table, gel, TLC and data-caption context menus of a
    // drawing with every round-4 object; items that open a file dialog are
    // skipped.
    let ctx = Context::default();
    let mut e = editor(Doc::parse(include_str!("../examples/steps.bond"), "bond").unwrap());
    e.analyze_stoichiometry();
    e.insert_table(vec2(600., 600.), 2, 2);
    e.insert_gel(2);
    e.insert_plate(2);
    let _ = e.add_bands_at(vec2(e.doc.gels[0].lane_x(0), e.doc.gels[0].y_for(0.5)), "10 50");
    e.selection = Default::default();
    e.selection.atoms = vec![0, 1];
    e.open_attach_data();
    if let Some(ed) = e.annot.data.take() {
        let mut x = ed.data;
        x.field = "MP".into();
        x.value = "1".into();
        e.attach_data(None, x);
    }
    let d = &e.doc;
    let mut pts: Vec<V> = d.atoms.iter().map(|a| a.p).collect();
    pts.extend(d.bonds.iter().map(|b| (d.atoms[b.0].p + d.atoms[b.1].p) * 0.5));
    pts.push(d.tables[0].rect().center().to_vec2());
    let g = &d.gels[0];
    pts.push(g.band_pos(0, 0));
    pts.push(vec2(g.lane_x(1), g.y_for(0.3)));
    let pl = &d.plates[0];
    pts.push(vec2(pl.lane_x(0), pl.y_for(0.4)));
    pts.extend(crate::stoich::corners(d).into_iter().take(1).map(|c| c + vec2(30., 20.)));
    if let Some(c) = crate::annotate::data_caption(d, 0) { pts.push(c.0) }
    pts.push(vec2(-500., -500.));
    let mut dead = std::collections::BTreeSet::new();
    let mut seen = std::collections::BTreeSet::new();
    for p in pts {
        let mut base = editor(e.doc.clone());
        let t = base.context_press(p);
        for (text, act, enabled) in crate::menus::flat_acts(&crate::menus::context_layout(&base, t, p)) {
            if !enabled || ["Image", "PNG", "SDF", "File", "Picture", "Other…", "Custom"].iter().any(|w| text.contains(w)) { continue }
            let key = format!("{t:?}: {text}");
            let mut x = editor(base.doc.clone());
            x.selection = base.selection.clone();
            x.act(act, &ctx);
            seen.insert(key.clone());
            let changed = x.doc != base.doc || format!("{:?}", x.selection) != format!("{:?}", base.selection) || !x.status.is_empty();
            if !changed { dead.insert(key); }
            assert_consistent(&x, &format!("{t:?} {text}"));
        }
    }
    assert!(seen.len() > 100 && seen.iter().any(|k| k.starts_with("Table")) && seen.iter().any(|k| k.starts_with("Plate")), "{seen:?}");
    assert!(dead.is_empty(), "no visible effect: {dead:?}");
}

#[test]
fn pasting_a_large_drawing_with_a_tiny_bond_stays_loadable() {
    // Fuzz find (seed 1356): a metafile of a drawing 20 000 pt wide whose
    // only bond joins two overlapping atoms autoscaled by ~160 and put atoms
    // past the 1e6 limit, so the saved file no longer opened.
    let mut d = Doc::default();
    let a = d.add(vec2(0., 0.), "C");
    let b = d.add(vec2(0.3, 0.), "C");
    d.link(a, b, 1);
    d.add(vec2(20_000., 5_000.), "F");
    let mut e = editor(Doc::from_smiles("CCO").unwrap());
    let cdx = d.to_cdx().unwrap();
    let wmf = crate::emf::wmf::write(&d, true, Some(&cdx));
    e.paste_incoming(Some(crate::clipboard::Incoming::Metafile(wmf))).unwrap();
    if e.paste_settings.is_some() {
        e.resolve_paste_settings(true)
    }
    assert_eq!(e.doc.atoms.len(), 6);
    assert_consistent(&e, "large paste");
}

// ------------------------------------------------------------------ R8 review

/// Hex PNG of `w` × `h` pixels from `f`.
fn png_hex(w: u32, h: u32, f: impl Fn(u32, u32) -> [u8; 4]) -> String {
    let img = image::RgbaImage::from_fn(w, h, |x, y| image::Rgba(f(x, y)));
    let mut out = vec![];
    image::DynamicImage::ImageRgba8(img).write_to(&mut std::io::Cursor::new(&mut out), image::ImageFormat::Png).unwrap();
    out.iter().map(|b| format!("{b:02X}")).collect()
}

/// A hand-written ChemDraw-style page with every round-8 look: filled,
/// shaded and shadowed shapes, orbitals of several types and fills, an arc
/// and a single bracket, filled curves, block, curved block, equilibrium
/// and arc arrows with drawing order, a picture, wrapped captions, a
/// highlighted atom and bond, an attachment character, an order-1.5 chain
/// bond, a bridged bond, residues with stacked inner labels and a plasmid
/// region at an offset.
fn r8_fixture() -> String {
    let png = png_hex(12, 9, |x, y| if (x + y) % 3 == 0 { [200, 20, 20, 255] } else { [20, 20, 200, if x > 8 { 0 } else { 255 }] });
    format!(
        r#"<?xml version="1.0" encoding="UTF-8"?>
<CDXML BondLength="14.4" LineWidth="0.6" BoldWidth="2" bgcolor="4">
<colortable><color r="1" g="1" b="1"/><color r="0" g="0" b="0"/><color r="0.6" g="0.9" b="0.8"/><color r="0" g="0.5" b="0.5"/><color r="1" g="0" b="0"/></colortable>
<fonttable><font id="3" charset="iso-8859-1" name="Arial"/><font id="4" charset="Symbol" name="Symbol"/></fonttable>
<page id="1">
<graphic id="2" Z="1" color="5" GraphicType="Rectangle" RectangleType="RoundEdge Shaded Shadow" ShadowSize="300" CornerRadius="1200" BoundingBox="300 300 20 20"/>
<graphic id="3" Z="5" color="5" GraphicType="Oval" OvalType="Shaded Bold" BoundingBox="90 60 30 60" Center3D="60 60 0" MajorAxisEnd3D="90 60 0" MinorAxisEnd3D="60 75 0"/>
<graphic id="4" Z="6" color="6" bgcolor="5" GraphicType="Oval" OvalType="Circle Filled" BoundingBox="170 60 150 60" Center3D="150 60 0" MajorAxisEnd3D="170 60 0" MinorAxisEnd3D="150 80 0"/>
<graphic id="5" Z="7" color="6" GraphicType="Rectangle" RectangleType="Shadow" ShadowSize="400" FadePercent="300" BoundingBox="140 200 40 120"/>
<graphic id="6" Z="8" GraphicType="Rectangle" RectangleType="Filled Dashed" BoundingBox="280 280 200 220"/>
<graphic id="7" Z="9" color="5" GraphicType="Orbital" OrbitalType="sShaded" OvalType="Circle Shaded" BoundingBox="420 100 400 100" Center3D="400 100 0" MajorAxisEnd3D="420 100 0" MinorAxisEnd3D="400 120 0"/>
<graphic id="8" Z="10" color="5" GraphicType="Orbital" OrbitalType="lobeFilled" BoundingBox="450 70 450 100"/>
<graphic id="9" Z="11" color="5" GraphicType="Orbital" OrbitalType="hybridMinusShaded" BoundingBox="500 70 500 100"/>
<graphic id="10" Z="12" color="5" GraphicType="Orbital" OrbitalType="dz2PlusFilled" FadePercent="200" BoundingBox="550 70 550 100"/>
<graphic id="11" Z="13" color="6" GraphicType="Orbital" OrbitalType="ovalFilled" OvalType="Filled" Center3D="600 100 0" MajorAxisEnd3D="624 106 0" MinorAxisEnd3D="597 75 0" BoundingBox="624 106 600 100"/>
<graphic id="12" Z="14" GraphicType="Orbital" OrbitalType="dxy" BondpaperKind="Dxy" BoundingBox="650 70 650 100"/>
<graphic id="13" Z="15" GraphicType="Orbital" OrbitalType="pFilled" BoundingBox="700 70 700 100"/>
<graphic id="14" Z="16" GraphicType="Arc" BoundingBox="190 250 229 289" AngularSize="-90"/>
<graphic id="15" Z="17" GraphicType="Bracket" BracketType="Curly" LipSize="60" BoundingBox="452 538 153 538"/>
<curve id="16" Z="18" color="5" FillType="Shaded" CurvePoints="40 250 40 250 60 230 80 250 100 270 120 250 120 250 120 290 40 290 40 250" Closed="yes"/>
<curve id="17" Z="19" color="6" FillType="Solid" CurvePoints="40 320 40 320 60 300 80 320 100 340 120 320 120 320"/>
<arrow id="18" Z="2" color="6" LineWidth="0.6" FillType="None" ArrowheadHead="Full" ArrowheadType="Hollow" ArrowShaftSpacing="1200" HeadSize="2000" ArrowheadCenterSize="2000" ArrowheadWidth="1000" FadePercent="300" Head3D="250 100 0" Tail3D="200 100 0"/>
<arrow id="19" Z="20" ArrowheadHead="Full" ArrowheadType="Hollow" HeadSize="2000" ArrowheadCenterSize="2000" ArrowheadWidth="500" AngularSize="-60" ArrowShaftSpacing="2000" Tail3D="100 400 0" Head3D="150 486.6 0" Center3D="0 486.6 0"/>
<arrow id="20" Z="21" ArrowheadHead="HalfLeft" ArrowheadTail="HalfLeft" ArrowShaftSpacing="300" ArrowheadType="Solid" Head3D="400 400 0" Tail3D="300 400 0"/>
<arrow id="21" Z="22" ArrowheadHead="Full" ArrowheadType="Solid" HeadSize="1000" AngularSize="90" Center3D="500 400 0" MajorAxisEnd3D="520 400 0" Tail3D="520 400 0" Head3D="500 420 0"/>
<arrow id="22" Z="23" ArrowheadType="Solid" AngularSize="120" Center3D="500 500 0" MajorAxisEnd3D="520 500 0" Tail3D="520 500 0" Head3D="490 517.3 0"/>
<embeddedobject id="23" Z="24" BoundingBox="50 50 90 80" PNG="{png}"/>
<t id="24" Z="25" p="100 600" WordWrapWidth="40.5" LineStarts="6 11"><s font="3" size="10">alpha beta gamma delta</s></t>
<t id="25" Z="26" p="200 600" CaptionJustification="Center" Justification="Center" WordWrapWidth="30"><s font="4" size="10">a</s><s font="3" size="10">-D-Glucose x</s></t>
<fragment id="30" Z="27">
<n id="31" p="300 650" highlightColor="6"/><n id="32" p="314 650" Element="8" NumHydrogens="1"><t p="310 654" LabelJustification="Left" LabelAlignment="Below"><s font="3" size="10" face="96">OH</s></t></n>
<n id="33" p="328 650"/><n id="34" p="342 650" Element="7" NumHydrogens="2"/>
<b id="35" B="31" E="32" highlightColor="5" EndAttach="1"/><b id="36" B="33" E="34" Order="1.5"/><b id="37" B="31" E="33"/>
</fragment>
<fragment id="38" Z="28"><n id="39" p="300 700" Element="16"/><n id="40" p="330 700" Element="16"/><n id="41" p="360 700" Element="8"/><n id="42" p="390 700" Element="16"/>
<b id="43" B="39" E="40"/><b id="44" B="40" E="41"/><b id="45" B="41" E="42"/><b id="46" B="39" E="42" Connectivity="Bridged" HashSpacing="15"/></fragment>
<fragment id="109" Z="29">
<n id="110" p="0 0" NodeType="Fragment"><fragment id="111"><n id="112" p="0 0" Element="7"><t p="0 0" LabelJustification="Left" LabelAlignment="Below"><s font="3" size="10" face="96">NH</s></t></n><n id="113" p="10 0"/><n id="114" p="20 0"/><n id="115" p="25 -8" Element="8"/><n id="116" p="20 12" Element="16"/><n id="117" p="30 0" NodeType="ExternalConnectionPoint"/><n id="118" p="-10 0" NodeType="ExternalConnectionPoint"/><b B="112" E="113"/><b B="113" E="114"/><b B="114" E="115" Order="2"/><b B="113" E="116"/><b B="114" E="117"/><b B="112" E="118"/></fragment><t p="0 0"><s font="3" size="10" face="96">Cys</s></t></n>
<n id="120" p="30 0" NodeType="Fragment"><fragment id="121"><n id="122" p="30 0" Element="7"><t p="30 0" LabelAlignment="Below"><s>NH</s></t></n><n id="123" p="40 0"/><n id="124" p="50 0"/><n id="125" p="55 -8" Element="8"/><n id="126" p="40 12" Element="16"/><n id="127" p="0 0" NodeType="ExternalConnectionPoint"/><b B="122" E="123"/><b B="123" E="124"/><b B="124" E="125" Order="2"/><b B="123" E="126"/><b B="122" E="127"/></fragment><t p="30 0"><s font="3" size="10" face="96">Cys</s></t></n>
<b B="110" E="120"/></fragment>
<plasmidmap id="60" Z="30" p="200 800" RingRadius="3932160" NumberBasePairs="100"><t p="200 800" Visible="no"><s font="3" size="12">100bp</s></t><plasmidregion id="61" RegionStart="1" RegionEnd="25" RegionOffset="3112" LineWidth="2" ArrowShaftSpacing="1000" Center3D="200 800 0" MajorAxisEnd3D="317 800 0"/></plasmidmap>
</page></CDXML>"#
    )
}

/// The round-8 looks of a drawing, compared across saves.
fn r8_sig(d: &Doc) -> String {
    let n = d.bonds.len();
    let mut s = format!("{:?}\n{:?}\n", crate::fills::counts(d), crate::orbitals::counts(d));
    s += &format!("wraps {:?}\n", d.notes.iter().map(|c| c.2.wrap.map(|w| (w * 4.).round() as i64)).collect::<Vec<_>>());
    s += &format!(
        "arrows {:?}\n",
        d.arrows
            .iter()
            .map(|a| (a.2, a.5.block.map(|b| ((b.shaft() * 4.).round() as i64, b.fade)), a.5.spacing.map(|p| (p.length() * 4.).round() as i64)))
            .collect::<Vec<_>>()
    );
    s += &format!(
        "highlights {} {} one-line {} bridged {} inner {} pictures {} background {:?}",
        d.atoms.iter().filter(|a| a.highlight_own).count(),
        (0..n).filter(|&k| d.meta(k).highlight_own).count(),
        (0..n).filter(|&k| d.meta(k).one_line.is_some()).count(),
        (0..n).filter(|&k| d.meta(k).bridged).count(),
        d.display.inner_labels.len(),
        d.figures.iter().filter(|f| f.embedded.is_some()).count(),
        d.doc_settings.background,
    );
    s
}

/// Draws and exports `d` everywhere, then checks that what Bondpaper saves
/// reopens and keeps the round-8 looks from its first save on.
fn r8_exchange(d: &Doc, what: &str) {
    let _ = d.marks(true);
    let _ = d.svg(true);
    let _ = crate::imgexport::prims(d, true);
    let _ = crate::eps::write(d, true);
    let _ = crate::emf::write(d, true);
    let _ = crate::emf::wmf::write(d, true, None);
    let _ = crate::savefmt::losses(d, "cdxml");
    let json = serde_json::to_string(d).unwrap();
    let b = Doc::parse(&json, "bond").unwrap_or_else(|e| panic!("{what}: .bond does not reopen: {e}"));
    assert_eq!(r8_sig(&b), r8_sig(d), "{what}: .bond");
    let a = Doc::parse(&d.cdxml(), "cdxml").unwrap_or_else(|e| panic!("{what}: own CDXML does not reopen: {e}"));
    let again = Doc::parse(&a.cdxml(), "cdxml").unwrap_or_else(|e| panic!("{what}: second CDXML does not reopen: {e}"));
    assert_eq!(r8_sig(&again), r8_sig(&a), "{what}: second CDXML save");
    let c = Doc::from_cdx(&a.to_cdx().unwrap()).unwrap_or_else(|e| panic!("{what}: own CDX does not reopen: {e}"));
    assert_eq!(r8_sig(&c), r8_sig(&a), "{what}: CDX");
}

#[test]
fn r8_fixture_keeps_its_looks_through_every_format() {
    let d = Doc::parse(&r8_fixture(), "cdxml").unwrap();
    let sig = r8_sig(&d);
    assert!(d.figures.iter().any(|f| f.shadow) && d.figures.iter().any(|f| f.pen.filled), "{sig}");
    assert_eq!(d.arrows.iter().filter(|a| a.5.block.is_some()).count(), 2, "{sig}");
    assert_eq!(d.display.inner_labels.len(), 2, "{sig}");
    assert!(d.notes.iter().filter(|c| c.2.wrap.is_some()).count() >= 2, "{sig}");
    assert!(crate::pictures::marks(d.figures.iter().find(|f| f.embedded.is_some()).unwrap()).is_some());
    r8_exchange(&d, "fixture");
    // The first save keeps everything already.
    let a = Doc::parse(&d.cdxml(), "cdxml").unwrap();
    assert_eq!(r8_sig(&a), sig);
    assert_consistent(&editor(d), "R8 fixture");
}

/// Mutation fuzz of the round-8 readers: hostile and in-domain values for
/// fill flags, orbital types, shadow, fade and shaft sizes, wrap widths,
/// highlight colours, bond orders, drawing order and picture data never
/// panic, and whatever opens saves and reopens with the same looks.
#[test]
fn r8_mutated_files_never_panic_and_resave_stably() {
    const NAMES: &[&str] = &[
        "RectangleType", "OvalType", "OrbitalType", "ShadowSize", "FadePercent", "bgcolor", "color", "FillType", "ArrowShaftSpacing",
        "AngularSize", "Center3D", "MajorAxisEnd3D", "MinorAxisEnd3D", "BoundingBox", "WordWrapWidth", "LineStarts", "highlightColor",
        "Order", "Connectivity", "HashSpacing", "Z", "LabelAlignment", "BondpaperKind", "BracketType", "LipSize", "RegionOffset",
        "Visible", "PNG", "CornerRadius", "LineWidth", "HeadSize", "EndAttach", "BeginAttach", "font", "ArrowheadType", "Closed",
        "CurvePoints", "BondLength", "NumHydrogens", "Justification",
    ];
    const HOSTILE: &[&str] = &[
        "nan", "inf", "-inf", "-1", "1e39", "", "0", "65535", "-32768", "1e-45", "x", "Filled", "Shaded", "Shadow", "Shadowed",
        "Circle Filled Shaded Shadow Bold Dashed", "RoundEdge Shadow Shaded", "sFilled", "pShaded", "hybridMinusFilled",
        "dz2MinusShaded", "dxyFilled", "lobeShadedFilled", "Filled Filled", "Hollow", "Bridged", "1.5", "Below", "-1e30", "3 4",
        "1 2 3", "0 0 0 0", "99999999", "20001", "1 1 1 1", "Dxy", "Arc270", "Hybrid2", "Square", "Round", "no", "yes", "2", "7",
        "100000", "0.001", "1e6 1e6 0", "-5 3",
    ];
    let xml = r8_fixture();
    let mut spots = vec![];
    let mut k = 0;
    while let Some(off) = xml[k..].find("=\"") {
        let start = k + off + 2;
        let name_start = xml[..k + off].rfind(|c: char| c.is_whitespace()).map_or(0, |i| i + 1);
        let name = &xml[name_start..k + off];
        let Some(len) = xml[start..].find('"') else { break };
        if NAMES.contains(&name) {
            spots.push((name.to_string(), start, start + len));
        }
        k = start + len;
    }
    assert!(spots.len() > 150, "{}", spots.len());
    let png = spots.iter().find(|s| s.0 == "PNG").map(|s| xml[s.1..s.2].to_string()).unwrap();
    // A PNG header claiming a huge picture, with no pixel data.
    let huge = {
        let mut b = image::codecs::png::PngEncoder::new(Vec::new());
        let _ = &mut b;
        let bytes = crate::pictures::bytes(&png).unwrap();
        let mut v = bytes[..33].to_vec();
        v[16..20].copy_from_slice(&30000u32.to_be_bytes());
        v[20..24].copy_from_slice(&30000u32.to_be_bytes());
        v.iter().map(|b| format!("{b:02X}")).collect::<String>()
    };
    let mut r = Rng(0x0008_F00D_5EED_1357);
    let rounds = std::env::var("FUZZ_R8").ok().and_then(|v| v.parse().ok()).unwrap_or(1500);
    let mut opened = 0;
    for round in 0..rounds {
        let mut s = String::with_capacity(xml.len());
        let mut at = 0;
        let mut picks: Vec<usize> = (0..1 + r.below(3)).map(|_| r.below(spots.len())).collect();
        picks.sort_unstable();
        picks.dedup();
        let mut log = vec![];
        for i in picks {
            let (name, a, b) = &spots[i];
            s.push_str(&xml[at..*a]);
            let v = if name == "PNG" {
                match r.below(5) {
                    0 => png[..png.len() / 2].to_string(),
                    1 => png[..png.len() - 1].to_string(),
                    2 => huge.clone(),
                    3 => png.replacen("49444154", "49444155", 1),
                    _ => "iVBORw0KGgo=".to_string(),
                }
            } else {
                HOSTILE[r.below(HOSTILE.len())].to_string()
            };
            log.push(format!("{name}={v:.40}"));
            s.push_str(&v);
            at = *b;
        }
        s.push_str(&xml[at..]);
        if let Ok(d) = Doc::parse(&s, "cdxml") {
            opened += 1;
            r8_exchange(&d, &format!("round {round}: {}", log.join(", ")));
        }
    }
    assert!(opened > rounds / 2, "{opened} of {rounds} opened");
}

/// Undo, redo, copy and paste keep every round-8 look: the pasted copy has
/// the same fills, shadows, orbital phases, wraps, block shafts, picture,
/// highlights, bond kinds and residue inner labels as the original.
#[test]
fn r8_looks_survive_undo_redo_copy_and_paste() {
    let ctx = Context::default();
    let d = Doc::parse(&r8_fixture(), "cdxml").unwrap();
    let mut e = editor(d.clone());
    let one = r8_sig(&d);
    e.selection = crate::selection::Selection::all(&e.doc);
    e.copy();
    e.paste();
    assert_consistent(&e, "R8 paste");
    let (nf, nn, na) = (d.figures.len(), d.notes.len(), d.arrows.len());
    assert_eq!(e.doc.figures.len(), 2 * nf);
    for i in 0..nf {
        let (a, b) = (&e.doc.figures[i], &e.doc.figures[nf + i]);
        assert_eq!(
            (a.kind, a.pen, a.shadow, crate::fills::Look { z: None, ..a.look }, a.minus, &a.embedded, a.x, a.y),
            (b.kind, b.pen, b.shadow, crate::fills::Look { z: None, ..b.look }, b.minus, &b.embedded, b.x, b.y),
            "figure {i}"
        );
    }
    for i in 0..nn {
        assert_eq!(e.doc.notes[i].2, e.doc.notes[nn + i].2, "caption {i}");
    }
    for i in 0..na {
        let (a, b) = (e.doc.arrows[i].5, e.doc.arrows[na + i].5);
        assert_eq!(crate::arrows::Style { z: None, ..a }, crate::arrows::Style { z: None, ..b }, "arrow {i}");
    }
    let two = r8_sig(&e.doc);
    let count = |s: &str, key: &str| s.split(key).nth(1).and_then(|t| t.split_whitespace().next()).and_then(|v| v.parse::<usize>().ok());
    for key in ["highlights ", "one-line ", "bridged ", "inner ", "pictures "] {
        assert_eq!(count(&two, key), count(&one, key).map(|v| 2 * v), "{key} after paste:\n{one}\n{two}");
    }
    // The pasted copy saves its looks too.
    r8_exchange(&e.doc, "pasted");
    let back = Doc::parse(&e.doc.cdxml(), "cdxml").unwrap();
    assert_eq!(back.display.inner_labels.len(), 2 * d.display.inner_labels.len(), "inner labels of the pasted residues are written");
    // Edits and undo come back to the same document.
    let pasted = e.doc.clone();
    for cmd in [Cmd::FlipH, Cmd::Rotate180V, Cmd::BringToFront, Cmd::SendToBack, Cmd::Group, Cmd::Ungroup] {
        e.selection = crate::selection::Selection::all(&e.doc);
        e.exec(cmd, &ctx);
        assert_consistent(&e, &format!("R8 {cmd:?}"));
    }
    e.selection = crate::selection::Selection::all(&e.doc);
    e.delete();
    assert!(e.doc.figures.is_empty() && e.doc.display.inner_labels.is_empty());
    while e.doc != pasted && !e.undo.is_empty() {
        e.history(true);
    }
    assert_eq!(e.doc, pasted, "undo returns to the pasted drawing");
    e.history(true);
    assert_eq!(r8_sig(&e.doc), one, "undo of the paste");
    e.history(false);
    assert_eq!(e.doc, pasted, "redo");
    // Copying only the residues keeps their inner labels.
    let residues: Vec<usize> = (0..d.atoms.len()).filter(|&i| d.display.inner_labels.iter().any(|l| l.atom == i)).collect();
    let mut e = editor(d.clone());
    e.selection = crate::selection::Selection { atoms: residues.clone(), ..Default::default() };
    e.copy();
    assert_eq!(e.clip.display.inner_labels.len(), d.display.inner_labels.len());
    e.paste();
    assert_eq!(e.doc.display.inner_labels.len(), 2 * d.display.inner_labels.len());
    assert_consistent(&e, "residue paste");
}

/// Review find: a curved arrow whose `AngularSize` is not a number or is
/// huge made opening the file abort (the block-arrow reader traced the arc
/// before the arrow was checked).
#[test]
fn curved_arrow_with_a_wild_sweep_opens_without_panicking() {
    for v in ["1e39", "inf", "-inf", "nan", "4e9"] {
        for head in ["Hollow\" ArrowShaftSpacing=\"1200", "Solid"] {
            let xml = format!(
                r#"<CDXML BondLength="14.4"><page id="1"><arrow id="2" ArrowheadHead="Full" ArrowheadType="{head}" AngularSize="{v}" Center3D="0 0 0" Tail3D="10 0 0" Head3D="0 10 0"/></page></CDXML>"#
            );
            if let Ok(d) = Doc::parse(&xml, "cdxml") {
                r8_exchange(&d, v)
            }
        }
    }
}

/// Review find: ChemDraw measures `ArrowShaftSpacing` in hundredths of the
/// arrow's written line width, but a block or equilibrium arrow made at
/// another line width (or read from a Bondpaper file with its own bond
/// length) came back with a wider or narrower shaft.
#[test]
fn block_and_equilibrium_shafts_keep_their_size_through_cdxml_and_cdx() {
    use crate::arrows::{Kind, Shaft};
    for (stroke, lw, bond) in [(1.0f32, 1.0f32, None), (2.0, 1.0, None), (1.0, 1.0, Some(30.0f32)), (1.5, 0.7, Some(80.0))] {
        let mut d = Doc::default();
        d.style.stroke = stroke;
        if let Some(b) = bond {
            d.style.bond_length = b;
        }
        let mut a = Shaft::new(vec2(0., 0.), vec2(200., 0.), Kind::Hollow);
        a.5.block = Some(crate::fills::Block { spacing: 900, lw, fade: Some(300) });
        d.arrows.push(a);
        let mut q = Shaft::new(vec2(0., 50.), vec2(200., 50.), Kind::Equilibrium);
        q.5.spacing = Some(crate::arrow_spacing::Spacing { value: 300, lw });
        d.arrows.push(q);
        let sizes = |d: &Doc| (d.arrows[0].5.block.unwrap().shaft(), d.arrows[1].5.spacing.unwrap().length());
        let want = sizes(&d);
        for (fmt, back) in [
            ("cdxml", Doc::parse(&d.cdxml(), "cdxml").unwrap()),
            ("cdx", Doc::from_cdx(&d.to_cdx().unwrap()).unwrap()),
        ] {
            let got = sizes(&back);
            assert!(
                (got.0 - want.0).abs() < 0.05 && (got.1 - want.1).abs() < 0.05,
                "stroke {stroke}, lw {lw}, bond {bond:?}, {fmt}: {got:?} for {want:?}"
            );
        }
    }
}

/// Review find: EPS and WMF have no transparency, and the shadow ChemDraw
/// draws as a light tint (and any see-through fill) came out in the full
/// colour, as a dark copy of the shape beside it.
#[test]
fn eps_and_wmf_draw_shadows_as_a_light_tint() {
    let xml = r#"<CDXML BondLength="14.4"><colortable><color r="1" g="1" b="1"/><color r="0" g="0" b="0"/><color r="0" g="0" b="0.6"/></colortable><page id="1">
<graphic id="2" color="4" GraphicType="Rectangle" RectangleType="Shadow" ShadowSize="600" BoundingBox="100 100 20 20"/></page></CDXML>"#;
    let d = Doc::parse(xml, "cdxml").unwrap();
    assert!(d.figures[0].shadow);
    let blue = d.figures[0].pen.rgb;
    let fills: Vec<[u8; 3]> = crate::imgexport::prims(&d, true)
        .0
        .iter()
        .filter_map(|p| match p {
            crate::imgexport::Prim::Poly { fill: Some(c), .. } => Some(*c),
            _ => None,
        })
        .collect();
    assert!(!fills.is_empty());
    assert!(fills.iter().all(|&c| c != blue), "shadow drawn in the full colour: {fills:?}");
    let tint = crate::figures::blend([255, 255, 255], blue, 0.3);
    assert!(fills.contains(&tint), "{fills:?} {tint:?}");
    let eps = String::from_utf8(crate::eps::write(&d, true)).unwrap();
    let full = format!("{:.3} {:.3} {:.3} setrgbcolor", 0., 0., blue[2] as f32 / 255.);
    assert!(!eps.lines().any(|l| l.contains(&full) && l.contains(" fill")), "EPS fills with the full colour");
}

/// Review find: the picture cache emptied itself past 64 pictures, so a
/// document with more decoded every picture again on every frame.
#[test]
fn many_pictures_are_decoded_once() {
    let figs: Vec<_> = (0..80u32)
        .map(|i| {
            let xml = format!(
                r#"<CDXML BondLength="14.4"><page id="1"><embeddedobject id="2" BoundingBox="0 0 30 20" PNG="{}"/></page></CDXML>"#,
                png_hex(4 + i % 7, 3 + i / 7, |x, y| [(x * 40) as u8, (y * 30) as u8, i as u8, 255])
            );
            Doc::parse(&xml, "cdxml").unwrap().figures.remove(0)
        })
        .collect();
    for _ in 0..2 {
        for f in &figs {
            assert!(crate::pictures::marks(f).is_some());
        }
    }
    assert!(figs.iter().all(|f| crate::pictures::cached(f.embedded.as_ref().unwrap())));
}

/// Review find: arrows and symbols kept under a shape by their ChemDraw
/// drawing order (R8-V) ignored Bring to Front and Send to Back, so an
/// arrow behind a reagent circle could not be brought over it, and a shape
/// sent to the back still covered them.
#[test]
fn bring_to_front_and_send_to_back_follow_the_chemdraw_drawing_order() {
    use crate::visual_fix::Layers;
    let ctx = Context::default();
    let xml = r#"<CDXML BondLength="48"><page id="1">
    <graphic id="2" Z="10" GraphicType="Rectangle" RectangleType="Filled" BoundingBox="0 0 100 100"/>
    <arrow id="3" Z="5" ArrowheadHead="Full" ArrowheadType="Solid" Tail3D="-50 50 0" Head3D="50 50 0"/>
    <arrow id="4" Z="20" ArrowheadHead="Full" ArrowheadType="Solid" Tail3D="-50 70 0" Head3D="50 70 0"/>
    </page></CDXML>"#;
    let mut e = editor(Doc::parse(xml, "cdxml").unwrap());
    assert!(Layers::new(&e.doc).arrow_drawn(0) && !Layers::new(&e.doc).arrow_drawn(1));
    // The lower arrow brought to front is drawn over the box, and stays so
    // in the saved file.
    e.selection = crate::selection::Selection { arrows: vec![0], ..Default::default() };
    e.exec(Cmd::BringToFront, &ctx);
    let upper = |d: &Doc| if d.arrows[0].0.y < d.arrows[1].0.y { 0 } else { 1 };
    let i = upper(&e.doc);
    assert!(!Layers::new(&e.doc).arrow_drawn(i), "brought to front");
    let back = Doc::parse(&e.doc.cdxml(), "cdxml").unwrap();
    assert!((0..back.arrows.len()).all(|k| !Layers::new(&back).arrow_drawn(k)), "saved over the box");
    // The upper arrow sent to back goes under the box.
    let j = 1 - i;
    e.selection = crate::selection::Selection { arrows: vec![j], ..Default::default() };
    e.exec(Cmd::SendToBack, &ctx);
    let j = 1 - upper(&e.doc);
    assert!(Layers::new(&e.doc).arrow_drawn(j), "sent to back");
    // The box brought to front covers the arrow drawn over it before.
    let mut e = editor(Doc::parse(xml, "cdxml").unwrap());
    e.selection = crate::selection::Selection { figures: vec![0], ..Default::default() };
    e.exec(Cmd::BringToFront, &ctx);
    assert!((0..2).all(|k| Layers::new(&e.doc).arrow_drawn(k)), "box over both arrows");
    // Sent to back, it is under both.
    e.exec(Cmd::SendToBack, &ctx);
    assert!((0..2).all(|k| !Layers::new(&e.doc).arrow_drawn(k)), "box under both arrows");
    assert_consistent(&e, "restack");
}

/// Review find: a shadowed box from ChemDraw with a fade tint, its fill
/// turned off, was saved with its `FadePercent`, which ChemDraw (and
/// Bondpaper reading it back) takes as a tinted fill: the box came back
/// filled.
#[test]
fn an_unfilled_shadowed_box_stays_unfilled_through_cdxml_and_cdx() {
    let xml = r#"<CDXML BondLength="14.4"><page id="1"><graphic id="2" GraphicType="Rectangle" RectangleType="Shadow" ShadowSize="400" FadePercent="300" BoundingBox="140 200 40 120"/></page></CDXML>"#;
    let mut d = Doc::parse(xml, "cdxml").unwrap();
    assert!(d.figures[0].pen.filled && d.figures[0].shadow, "ChemDraw fills it with the tint");
    d.figures[0].pen.filled = false;
    for back in [Doc::parse(&d.cdxml(), "cdxml").unwrap(), Doc::from_cdx(&d.to_cdx().unwrap()).unwrap()] {
        assert!(back.figures[0].shadow && !back.figures[0].pen.filled);
    }
    // Filled again, it keeps its tint.
    d.figures[0].pen.filled = true;
    let back = Doc::parse(&d.cdxml(), "cdxml").unwrap();
    assert!(back.figures[0].pen.filled && back.figures[0].pen.fill == d.figures[0].pen.fill);
}

/// Review find: a pasted arrow that ChemDraw drew under a shape went under
/// the original shape (the first with its drawing order) and so over its
/// own pasted shape.
#[test]
fn pasted_arrows_stay_under_their_pasted_shape() {
    let xml = r#"<CDXML BondLength="48"><page id="1">
    <graphic id="2" Z="10" GraphicType="Rectangle" RectangleType="Filled" BoundingBox="0 0 100 100"/>
    <arrow id="3" Z="5" ArrowheadHead="Full" ArrowheadType="Solid" Tail3D="-50 50 0" Head3D="50 50 0"/>
    <arrow id="4" Z="20" ArrowheadHead="Full" ArrowheadType="Solid" Tail3D="-50 70 0" Head3D="50 70 0"/>
    </page></CDXML>"#;
    let mut e = editor(Doc::parse(xml, "cdxml").unwrap());
    e.selection = crate::selection::Selection::all(&e.doc);
    e.copy();
    e.paste();
    assert_eq!((e.doc.figures.len(), e.doc.arrows.len()), (2, 4));
    let under = |i: usize| crate::visual_fix::arrow_figure(&e.doc, i);
    assert_eq!(under(0), Some(0), "original arrow under the original box");
    assert_eq!(under(2), Some(1), "pasted arrow under the pasted box");
    assert_eq!(under(3), None, "pasted upper arrow on top");
    // Saved and read back, the same.
    let back = Doc::parse(&e.doc.cdxml(), "cdxml").unwrap();
    let low: Vec<usize> = (0..4).filter(|&i| crate::visual_fix::arrow_figure(&back, i).is_some()).collect();
    assert!(low.len() >= 2, "{low:?}");
    assert_consistent(&e, "pasted layers");
}

// ------------------------------------------------------------------ R9 review

/// A hand-written ChemDraw-style document for the resave sessions: a page
/// set-up, structures with Z, warnings and a stereo flag, a labelled atom
/// with ChemDraw's own expanded structure, a multi-centre attachment, a
/// charge symbol, a grouped caption and shape, captions with Z, an arrow
/// and a gel plate.
fn r9_source() -> String {
    r#"<?xml version="1.0" encoding="UTF-8" ?>
<CDXML CreationProgram="Hand" BoundingBox="40 40 330 300" PrintMargins="36 36 36 36" BondLength="14.4" LabelFont="3" LabelSize="10" CaptionFont="3" CaptionSize="12" ShowAtomStereo="yes"
><colortable><color r="1" g="1" b="1"/><color r="0" g="0" b="0"/><color r="0.8" g="0.1" b="0.1"/></colortable
><fonttable><font id="3" charset="iso-8859-1" name="Arial"/></fonttable
><page id="1" BoundingBox="0 0 540 720" HeaderPosition="36" FooterPosition="36" PrintTrimMarks="yes" HeightPages="1" WidthPages="1"
><graphic id="2" Z="1" color="4" GraphicType="Rectangle" RectangleType="Filled" BoundingBox="40 40 200 140"
/><fragment id="10" Z="2"
><n id="11" p="60 100" Z="10" IgnoreWarnings="yes" Warning="An atom has an unusual valence."/><n id="12" p="72.47 92.8" Z="11" Geometry="Tetrahedral" BondOrdering="21 22 23"/><n id="13" p="84.94 100" Z="12" Element="7" NumHydrogens="2"><t p="81.5 103.6" LabelJustification="Left"><s font="3" size="10" face="96">NH2</s></t></n
><n id="14" p="72.47 78.4" Z="13" NodeType="Nickname" NeedsClean="yes"><fragment id="15"><n id="16" p="72.47 78.4" Element="8"/><n id="17" p="78.3 66.1"/><n id="18" p="72.47 92.8" NodeType="ExternalConnectionPoint"/><b id="19" B="16" E="17"/><b id="20" B="18" E="16"/></fragment><t p="69 82"><s font="3" size="10" face="96">OMe</s></t></n
><b id="21" Z="3" B="11" E="12"/><b id="22" Z="4" B="12" E="13" Display="WedgeBegin"/><b id="23" Z="5" B="12" E="14"/></fragment
><fragment id="40" Z="20"
><n id="41" p="200 200" Z="21"/><n id="42" p="212.47 207.2" Z="22"/><n id="43" p="212.47 221.6" Z="23"/><n id="44" p="200 228.8" Z="24"/><n id="45" p="187.53 221.6" Z="25"/><n id="46" p="187.53 207.2" Z="26"
/><n id="47" p="200 214.4" Z="27" NodeType="MultiAttachment" AttachmentPointArray="41 42 43 44 45 46"/><n id="48" p="200 240" Z="28" Element="17" Charge="-1"><t p="197 244"><s font="3" size="10" face="96">Cl</s></t></n
><b id="51" B="41" E="42" Z="30" Order="2"/><b id="52" B="42" E="43" Z="31"/><b id="53" B="43" E="44" Z="32" Order="2"/><b id="54" B="44" E="45" Z="33"/><b id="55" B="45" E="46" Z="34" Order="2"/><b id="56" B="46" E="41" Z="35"/><b id="57" B="47" E="48" Z="36"/></fragment
><graphic id="58" Z="37" color="4" GraphicType="Symbol" SymbolType="CircleMinus" BoundingBox="206 236 210 240"
/><group id="60" Z="40"><t id="61" p="250 60" Z="41" IgnoreWarnings="yes"><s font="3" size="12" face="0">grouped</s></t><graphic id="62" Z="42" GraphicType="Oval" OvalType="Circle" Center3D="270 90 0" MajorAxisEnd3D="285 90 0" MinorAxisEnd3D="270 105 0" BoundingBox="285 90 270 90"/></group
><t id="70" p="60 160" Z="50"><s font="3" size="12" face="0">first</s></t
><t id="71" p="62 164" Z="51"><s font="3" size="12" face="0">second</s></t
><arrow id="80" Z="60" FillType="None" ArrowheadHead="Full" ArrowheadType="Solid" HeadSize="1000" Head3D="160 260 0" Tail3D="100 260 0"
/><gepplate id="90" Z="70" TopLeft="240 120" TopRight="320 120" BottomRight="320 200" BottomLeft="240 200" ShowBorders="yes" Transparent="no"
/></page></CDXML>"#
        .to_string()
}

/// Elements ChemDraw orders by `Z` (page and group children, and the nodes
/// and bonds of page fragments).
fn r9_drawn<'a>(n: roxmltree::Node<'a, 'a>, out: &mut Vec<roxmltree::Node<'a, 'a>>) {
    for c in n.children().filter(|c| c.is_element()) {
        match c.tag_name().name() {
            "group" => {
                out.push(c);
                r9_drawn(c, out)
            }
            "fragment" => {
                out.push(c);
                out.extend(c.children().filter(|x| matches!(x.tag_name().name(), "n" | "b")))
            }
            "t" | "graphic" | "arrow" | "curve" | "bioshape" | "embeddedobject" | "plasmidmap" | "spectrum" | "tlcplate" | "gepplate" | "table" => out.push(c),
            _ => {}
        }
    }
}

/// What a resave of a ChemDraw document must always be: readable, free of
/// private markers, every drawn object with a distinct `Z`, every id
/// reference naming an object of the file, and the same chemistry and
/// drawing when read back.
fn resave_check(d: &Doc, what: &str) {
    let xml = d.cdxml();
    let opts = roxmltree::ParsingOptions { allow_dtd: true, nodes_limit: 4_000_000 };
    let doc = roxmltree::Document::parse_with_options(&xml, opts).unwrap_or_else(|err| panic!("{what}: written CDXML does not parse: {err}"));
    for m in ["BondpaperKeep", "BondpaperLayer", "BondpaperZ", "BondpaperGeo", "BondpaperSig", crate::resave_table::MARK] {
        assert!(!xml.contains(m), "{what}: private marker {m} written");
    }
    let page = doc.root_element().children().find(|n| n.has_tag_name("page")).unwrap();
    let mut drawn = vec![];
    r9_drawn(page, &mut drawn);
    let mut zs = std::collections::HashSet::new();
    for n in &drawn {
        let z = n.attribute("Z").unwrap_or_else(|| panic!("{what}: <{}> without Z\n{:.600}", n.tag_name().name(), &xml[n.range()]));
        assert!(zs.insert(z), "{what}: Z {z} twice");
    }
    let ids: std::collections::HashSet<&str> = doc.descendants().filter(|n| !n.has_tag_name("font") && !n.has_tag_name("color")).filter_map(|n| n.attribute("id")).collect();
    for n in doc.descendants().filter(|n| n.is_element()) {
        for a in n.attributes() {
            let refs = matches!(a.name(), "B" | "E") && n.has_tag_name("b") || crate::resave::is_id_ref(a.name()) || a.name() == "AttachmentPointArray";
            if refs {
                for id in a.value().split_whitespace().filter(|x| *x != "0") {
                    assert!(ids.contains(id), "{what}: <{} {}=\"{}\"> names no object", n.tag_name().name(), a.name(), a.value());
                }
            }
        }
    }
    let back = Doc::parse(&xml, "cdxml").unwrap_or_else(|err| panic!("{what}: resave does not reopen: {err}"));
    // Read back like the same drawing written as Bondpaper's own file
    // (the kept ChemDraw data changes nothing the reader sees).
    let mut own = d.clone();
    own.source = None;
    let plain = Doc::parse(&own.cdxml(), "cdxml").unwrap_or_else(|err| panic!("{what}: own CDXML does not reopen: {err}"));
    // (A stereo flag is a caption the reader adopts by distance, so the
    // two are counted together.)
    let shape = |x: &Doc| (x.atoms.len(), x.bonds.len(), x.summary().0, x.attachments.len(), x.notes.len() + x.stereo_flags.len(), x.figures.len(), x.arrows.len(), x.symbols.len(), x.groups.len());
    assert_eq!(shape(&back), shape(&plain), "{what}: resave read back differs from the drawing's own file");
    // Stereo descriptors shown where Bondpaper shows them, and nowhere else
    // (atoms matched by position: the file orders them by fragment).
    if back.atoms.len() == d.atoms.len() {
        let shown = |x: &Doc| {
            let mut v: Vec<(i64, i64, bool)> = x.atoms.iter().map(|a| ((a.p.x * 10.).round() as i64, (a.p.y * 10.).round() as i64, a.stereo_shown == Some(true))).collect();
            v.sort_unstable();
            v
        };
        let (a, b) = (shown(d), shown(&back));
        let pos = |v: &[(i64, i64, bool)]| v.iter().map(|x| (x.0, x.1)).collect::<Vec<_>>();
        if pos(&a) == pos(&b) {
            assert_eq!(a, b, "{what}: stereo descriptors shown");
        }
    }
}

/// R9 review: random editing sessions on a document read from ChemDraw
/// (moves, label and bond edits, paste, undo, group and ungroup, Bring to
/// Front, Send to Back …) always resave to a clean file, and undoing every
/// step resaves exactly as before.
#[test]
fn random_edits_of_a_chemdraw_document_resave_cleanly() {
    let ctx = Context::default();
    let src = Doc::parse(&r9_source(), "cdxml").unwrap();
    assert!(src.source.is_some());
    resave_check(&src, "as read");
    let first = src.cdxml();
    let seeds = std::env::var("FUZZ_R9").ok().and_then(|v| v.parse().ok()).unwrap_or(24u64);
    let from = std::env::var("FUZZ_R9_FROM").ok().and_then(|v| v.parse().ok()).unwrap_or(1u64);
    for seed in from..=seeds {
        let mut r = Rng(seed.wrapping_mul(0xD1B5_4A32_D192_ED03) | 1);
        let mut e = editor(src.clone());
        let mut log = vec![];
        for step_no in 0..40 {
            let what = match r.below(6) {
                0 => {
                    e.selection = crate::selection::Selection::all(&e.doc);
                    for _ in 0..r.below(3) {
                        random_selection(&mut r, &mut e);
                    }
                    let cmd = [Cmd::BringToFront, Cmd::SendToBack, Cmd::Group, Cmd::Ungroup, Cmd::FlipH, Cmd::Clear, Cmd::CleanUpStructure][r.below(7)];
                    e.exec(cmd, &ctx);
                    format!("{cmd:?}")
                }
                1 => {
                    random_selection(&mut r, &mut e);
                    e.copy();
                    e.paste();
                    "copy/paste".to_string()
                }
                2 if !e.undo.is_empty() => {
                    e.history(true);
                    "undo".to_string()
                }
                _ => step(&mut r, &mut e, &ctx),
            };
            log.push(what);
            // (Copying everything and pasting doubles the drawing.)
            if e.doc.atoms.len() > 200 || e.doc.gels.len() + e.doc.plates.len() > 64 || e.doc.figures.len() + e.doc.notes.len() + e.doc.arrows.len() > 400 {
                break;
            }
            let tail = log[log.len().saturating_sub(6)..].join("\n  ");
            let what = format!("seed {seed} step {step_no}, after\n  {tail}");
            assert_consistent(&e, &what);
            if e.doc.source.is_some() {
                resave_check(&e.doc, &what);
            }
        }
        while !e.undo.is_empty() {
            e.history(true);
        }
        if e.doc == src {
            assert_eq!(e.doc.cdxml(), first, "seed {seed}: undo all resaves as read");
        }
    }
}

/// R9 review: a project file whose kept ChemDraw attributes were tampered
/// with (ChemDraw's expanded label structures, recorded positions, Z,
/// fingerprints, the recorded paper) opens and saves without a panic, and
/// the CDXML it writes is well-formed and opens again.
#[test]
fn hostile_kept_chemdraw_attributes_in_a_bond_file_are_harmless() {
    const HOSTILE: &[&str] = &[
        "", "nan", "inf", "-1e39", "1e39", "x", "0", "-1", "18446744073709551615", "1 2", "nan nan", "1e30 -1e30", "<", "\"", "&amp;",
        "<fragment><n id=\"1\" p=\"nan inf\"/></fragment>", "<fragment><n id=\"1\" p=\"1e38 1e38\" B=\"1 1 1\"/><b B=\"9\" E=\"1\"/></fragment>",
        "<fragment><fragment><fragment/></fragment></fragment>", "<n id=\"1\" id2=\"&lt;\"/>", "<w>", "</w><x>", "5,5;6,7", "0,0", "restacked",
    ];
    let src = Doc::parse(&r9_source(), "cdxml").unwrap();
    let mut moved = src.clone();
    for a in &mut moved.atoms {
        a.p += vec2(7., 3.)
    }
    let seeds = std::env::var("FUZZ_R9").ok().and_then(|v| v.parse().ok()).unwrap_or(40u64);
    for (which, base) in [src, moved].into_iter().enumerate() {
        let json: serde_json::Value = serde_json::to_value(&base).unwrap();
        // Every string and number under `source`.
        fn spots(v: &serde_json::Value, path: &mut Vec<String>, out: &mut Vec<Vec<String>>) {
            match v {
                serde_json::Value::Object(m) => {
                    for (k, x) in m {
                        path.push(k.clone());
                        spots(x, path, out);
                        path.pop();
                    }
                }
                serde_json::Value::Array(a) => {
                    for (i, x) in a.iter().enumerate() {
                        path.push(i.to_string());
                        spots(x, path, out);
                        path.pop();
                    }
                }
                _ => out.push(path.clone()),
            }
        }
        let mut all = vec![];
        spots(&json["source"], &mut vec![], &mut all);
        assert!(all.len() > 100, "{}", all.len());
        for seed in 1..=seeds {
            let mut r = Rng(seed.wrapping_mul(0x9E37_79B9_7F4A_7C15) | 1);
            let mut v = json.clone();
            let mut changed = vec![];
            for _ in 0..1 + r.below(6) {
                let path = &all[r.below(all.len())];
                let mut at = &mut v["source"];
                for k in path {
                    at = match at {
                        serde_json::Value::Array(a) => &mut a[k.parse::<usize>().unwrap()],
                        x => &mut x[k.as_str()],
                    };
                }
                *at = match (at.is_number(), r.below(3)) {
                    (true, 0) => serde_json::json!(f64::MAX),
                    (true, 1) => serde_json::json!(-1),
                    (true, _) => serde_json::json!(0),
                    _ => serde_json::Value::String(HOSTILE[r.below(HOSTILE.len())].into()),
                };
                changed.push(format!("{} = {}", path.join("/"), at));
            }
            let text = v.to_string();
            let what = format!("{which} seed {seed}: {changed:?}");
            let Ok(d) = Doc::parse(&text, "bond") else { continue };
            let xml = d.cdxml();
            let back = Doc::parse(&xml, "cdxml").unwrap_or_else(|e| panic!("{what}: {e}\n{xml}"));
            // (Kept attributes are written as kept, so a tampered one can
            // change what the file holds: only its soundness is checked.)
            back.validate().unwrap_or_else(|e| panic!("{what}: {e}"));
            for m in ["BondpaperKeep", "BondpaperLayer", "BondpaperZ", "BondpaperGeo", "BondpaperSig"] {
                assert!(!xml.contains(m), "{what}: {m}");
            }
            let _ = d.to_cdx();
        }
    }
}


/// Mutation fuzz of the round-10 readers and of what a resave keeps:
/// label inner fragments, stereo descriptors and tags, reaction schemes,
/// gel band markers, plasmid MarkerAngle/MarkerOffset, linked-caption
/// PositioningOffset and document properties, set to hostile and
/// in-domain values. Nothing panics, and whatever opens is written (as is
/// and after a flip, a turn, a move, a relabel, a deletion and a paste) as
/// a sound file: unique ids, one Z per drawn object, no private markers,
/// and it reads back and validates.
#[test]
fn r10_mutated_files_never_panic_and_resave_soundly() {
    use crate::tests_r10_review as f;
    const NAMES: &[&str] = &[
        "p", "BoundingBox", "Z", "id", "B", "E", "NodeType", "Element", "Charge", "NumHydrogens", "Display", "Order", "AS", "BS",
        "Geometry", "BondOrdering", "MarkerAngle", "MarkerOffset", "RingRadius", "NumberBasePairs", "Center3D", "MajorAxisEnd3D",
        "CurvePoints", "BandValue", "ShowValue", "Width", "Height", "StartRange", "EndRange", "UnitID", "TopLeft", "Head3D", "Tail3D",
        "ReactionStepReactants", "ReactionStepProducts", "ReactionStepArrows", "ReactionStepObjectsBelowArrow", "PositioningType",
        "PositioningOffset", "BasisObjects", "ChemicalPropertyDisplayID", "ChemicalPropertyType", "Name", "Type", "Value", "Rule",
        "Required", "Isotope", "size",
    ];
    const HOSTILE: &[&str] = &[
        "nan", "inf", "-inf", "-1", "1e39", "", "0", "1", "2", "3", "65535", "-32768", "x", "yes", "no", "R", "S", "E", "Z",
        "Nickname", "ExternalConnectionPoint", "Fragment", "WedgeBegin", "WedgedHashEnd", "1e6 1e6", "0 0", "1 2 3", "3 4 5 6",
        "2 7 41", "41 41", "9223372036854775807", "-9223372036854775808", "18446744073709551615", "Whole Number", "Decimal",
        "String", "Required", "Recommended", "Optional", "absolute", "offset", "1.5", "-0", "100 kDa", "&lt;t&gt;", "99999999",
    ];
    let props = r#"<CDXML BondLength="14.4"><page id="1"><fragment id="2"><n id="3" p="100 100"/></fragment><property id="4" Name="Batch" Type="Whole Number" Value="12" Rule="Required" Required="yes"/><property id="5" Name="Yield" Type="Decimal" Value="0.5" Rule="Recommended" Required="no"/><property id="6" Name="Notes" Type="Text" Value="" Required="yes"/></page></CDXML>"#;
    let sources = [f::VERTICAL, f::STEREO, f::PLASMID, f::GEL, f::SCHEME, f::LINKED, props];
    let mut r = Rng(0x0010_F00D_5EED_2468);
    let rounds = std::env::var("FUZZ_R10").ok().and_then(|v| v.parse().ok()).unwrap_or(1200);
    let ctx = Context::default();
    let mut opened = 0;
    for round in 0..rounds {
        let xml = sources[round % sources.len()];
        let mut spots = vec![];
        let mut k = 0;
        while let Some(off) = xml[k..].find("=\"") {
            let start = k + off + 2;
            let name_start = xml[..k + off].rfind(|c: char| c.is_whitespace()).map_or(0, |i| i + 1);
            let name = &xml[name_start..k + off];
            let Some(len) = xml[start..].find('"') else { break };
            if NAMES.contains(&name) {
                spots.push((name.to_string(), start, start + len));
            }
            k = start + len;
        }
        let mut s = String::with_capacity(xml.len());
        let mut at = 0;
        let mut picks: Vec<usize> = (0..1 + r.below(3)).map(|_| r.below(spots.len())).collect();
        picks.sort_unstable();
        picks.dedup();
        let mut log = vec![];
        for i in picks {
            let (name, a, b) = &spots[i];
            s.push_str(&xml[at..*a]);
            // Hostile values, or another value of the same file.
            let v = if r.below(4) == 0 {
                let o = &spots[r.below(spots.len())];
                xml[o.1..o.2].to_string()
            } else {
                HOSTILE[r.below(HOSTILE.len())].to_string()
            };
            log.push(format!("{name}={v:.40}"));
            s.push_str(&v);
            at = *b;
        }
        s.push_str(&xml[at..]);
        let what = format!("round {round}: {}\nsource: {s}\n", log.join(", "));
        let Ok(d) = Doc::parse(&s, "cdxml") else { continue };
        opened += 1;
        let check = |d: &Doc, step: &str| {
            let x = d.cdxml();
            for m in ["BondpaperKeep", "BondpaperLayer", "BondpaperZ", "BondpaperGeo", "BondpaperSig", "BondpaperStack", "BondpaperWrap"] {
                assert!(!x.contains(m), "{what} {step}: {m}\n{x}");
            }
            f::sound(&x, &format!("{what} {step}"));
            if let Ok(cdx) = d.to_cdx() {
                let back = Doc::from_cdx(&cdx).unwrap_or_else(|e| panic!("{what} {step}: CDX: {e}"));
                f::sound(&back.cdxml(), &format!("{what} {step} via CDX"));
            }
            let json = serde_json::to_string(d).unwrap();
            let again = Doc::parse(&json, "bond").unwrap_or_else(|e| panic!("{what} {step}: .bond: {e}"));
            assert_eq!(again.cdxml(), x, "{what} {step}: .bond round trip");
        };
        check(&d, "as read");
        let mut e = editor(d.clone());
        e.selection = crate::selection::Selection::all(&e.doc);
        match r.below(6) {
            0 => {
                e.exec(Cmd::FlipH, &ctx);
            }
            1 => e.rotate_selection(r.f(-3.2, 3.2)),
            2 => {
                let mut m = e.doc.clone();
                let dv = vec2(r.f(-50., 50.), r.f(-50., 50.));
                for a in &mut m.atoms {
                    a.p += dv
                }
                e.change(m)
            }
            3 if !e.doc.atoms.is_empty() => {
                let mut m = e.doc.clone();
                let i = r.below(m.atoms.len());
                m.set_label(i, ["Gly", "OMe", "N", "", "CO2-"][r.below(5)]);
                e.change(m)
            }
            4 if !e.doc.atoms.is_empty() => {
                e.selection = crate::selection::Selection::default();
                e.selection.atoms.push(r.below(e.doc.atoms.len()));
                e.exec(Cmd::Clear, &ctx);
            }
            _ => {
                e.copy();
                e.paste();
            }
        }
        check(&e.doc, "edited");
        e.exec(Cmd::Undo, &ctx);
        check(&e.doc, "undone");
    }
    assert!(opened > rounds / 2, "{opened} of {rounds} opened");
}

/// R11-L: mutation fuzz of ChemDraw's linked-caption properties (basis,
/// Name, type, IsActive, display id, the bonds and ids they name) and of
/// the kept basis in a `.bond` file. Nothing panics; whatever opens is
/// written (as read, after a move, a deletion, a paste and undo) as a sound
/// file; every kept basis member points into the drawing; and a residue
/// basis that is written never names more objects than it kept.
#[test]
fn r11_linked_properties_never_panic_and_keep_their_basis() {
    use crate::link_basis::Member;
    const NAMES: &[&str] = &[
        "BasisObjects", "Name", "ChemicalPropertyIsActive", "ChemicalPropertyType", "ChemicalPropertyDisplayID", "PositioningType",
        "PositioningOffset", "B", "E", "id", "Connectivity", "NodeType", "p",
    ];
    const HOSTILE: &[&str] = &[
        "", "0", "1", "-1", "yes", "no", "nan", "inf", "Residue", "x\u{1}y", "&lt;&gt;", "11 11 11", "10", "41", "99999", "18446744073709551615",
        "11 12 13 31 32 41 10 60", "Cyclic", "Fragment", "absolute", "offset", "1e39 1e39", " 1", "53", "50", "31 32 33 34 35 36 37 38 39 40 41",
    ];
    let xml = crate::tests_r11_l::PEPTIDE;
    let mut spots = vec![];
    let mut k = 0;
    while let Some(off) = xml[k..].find("=\"") {
        let start = k + off + 2;
        let name_start = xml[..k + off].rfind(|c: char| c.is_whitespace()).map_or(0, |i| i + 1);
        let name = &xml[name_start..k + off];
        let Some(len) = xml[start..].find('"') else { break };
        if NAMES.contains(&name) {
            spots.push((name.to_string(), start, start + len));
        }
        k = start + len;
    }
    let mut r = Rng(0x0011_1EAF_BA51_5000);
    let rounds = std::env::var("FUZZ_R11L").ok().and_then(|v| v.parse().ok()).unwrap_or(600);
    let ctx = Context::default();
    let mut opened = 0;
    let in_range = |d: &Doc, what: &str| {
        for n in &d.notes {
            let Some(l) = &n.2.link else { continue };
            assert!(l.anchor < d.atoms.len(), "{what}: anchor");
            for m in l.chem.iter().flat_map(|c| &c.basis) {
                match *m {
                    Member::Atom(i) => assert!(i < d.atoms.len(), "{what}: atom {i}"),
                    Member::Bond(a, b) => assert!(d.find(a, b).is_some(), "{what}: bond {a}-{b}"),
                    Member::Fragment => {}
                }
            }
        }
        // A kept basis is written with at most its own members.
        let x = d.cdxml();
        let doc = crate::tests_r9_r::parse(&x);
        for p in doc.descendants().filter(|p| p.has_tag_name("chemicalproperty") && p.attribute("BondpaperBasis").is_some()) {
            let n = p.attribute("BasisObjects").unwrap_or("").split_whitespace().count();
            let most = d.notes.iter().filter_map(|n| n.2.link.as_ref()?.chem.as_ref()).map(|c| c.basis.len()).max().unwrap_or(0);
            assert!(n <= most.max(d.atoms.len() + d.bonds.len() + 1), "{what}: basis of {n}");
        }
    };
    for round in 0..rounds {
        let mut s = String::with_capacity(xml.len());
        let mut at = 0;
        let mut picks: Vec<usize> = (0..1 + r.below(3)).map(|_| r.below(spots.len())).collect();
        picks.sort_unstable();
        picks.dedup();
        let mut log = vec![];
        for i in picks {
            let (name, a, b) = &spots[i];
            s.push_str(&xml[at..*a]);
            let v = if r.below(4) == 0 {
                let o = &spots[r.below(spots.len())];
                xml[o.1..o.2].to_string()
            } else {
                HOSTILE[r.below(HOSTILE.len())].to_string()
            };
            log.push(format!("{name}={v:.40}"));
            s.push_str(&v);
            at = *b;
        }
        s.push_str(&xml[at..]);
        let what = format!("round {round}: {}\n", log.join(", "));
        let Ok(mut d) = Doc::parse(&s, "cdxml") else { continue };
        opened += 1;
        // Hostile kept bases in a .bond file.
        if r.below(3) == 0 {
            for n in &mut d.notes {
                if let Some(c) = n.2.link.as_mut().and_then(|l| l.chem.as_mut()) {
                    c.basis.push([Member::Atom(r.below(1000)), Member::Bond(r.below(40), r.below(40)), Member::Fragment][r.below(3)]);
                    c.name = Some(["", "\u{0}", "a\"b<c>&", "Residue"][r.below(4)].into());
                }
            }
            let json = serde_json::to_string(&d).unwrap();
            d = Doc::parse(&json, "bond").unwrap_or_else(|e| panic!("{what}: .bond: {e}"));
        }
        let check = |d: &Doc, step: &str| {
            in_range(d, &format!("{what} {step}"));
            let x = d.cdxml();
            crate::tests_r10_review::sound(&x, &format!("{what} {step}"));
            if let Ok(cdx) = d.to_cdx() {
                let back = Doc::from_cdx(&cdx).unwrap_or_else(|e| panic!("{what} {step}: CDX: {e}"));
                crate::tests_r10_review::sound(&back.cdxml(), &format!("{what} {step} via CDX"));
            }
            let json = serde_json::to_string(d).unwrap();
            let again = Doc::parse(&json, "bond").unwrap_or_else(|e| panic!("{what} {step}: .bond: {e}"));
            assert_eq!(again.cdxml(), x, "{what} {step}: .bond round trip");
        };
        check(&d, "as read");
        let mut e = editor(d.clone());
        match r.below(4) {
            0 => {
                let mut m = e.doc.clone();
                let dv = vec2(r.f(-50., 50.), r.f(-50., 50.));
                for a in &mut m.atoms {
                    a.p += dv
                }
                e.change(m)
            }
            1 | 2 if !e.doc.atoms.is_empty() => {
                for _ in 0..1 + r.below(4) {
                    if e.doc.atoms.is_empty() {
                        break;
                    }
                    e.selection = crate::selection::Selection::default();
                    e.selection.atoms.push(r.below(e.doc.atoms.len()));
                    e.exec(Cmd::Clear, &ctx);
                }
            }
            _ => {
                e.selection = crate::selection::Selection::all(&e.doc);
                e.copy();
                e.paste();
            }
        }
        check(&e.doc, "edited");
        e.exec(Cmd::Undo, &ctx);
        check(&e.doc, "undone");
    }
    assert!(opened > rounds / 2, "{opened} of {rounds} opened");
}

/// Mutation fuzz of the R11-2 run reader and writer: the runs, fonts and
/// colours of a document with Symbol-font Greek, set to hostile and
/// in-domain values, then edited (text retyped, faces changed, moved,
/// pasted, deleted, undone). Nothing panics; every file written is sound,
/// names only fonts of its table, survives CDX and a .bond file.
#[test]
fn r11_mutated_runs_never_panic_and_resave_soundly() {
    use crate::tests_r10_review as f;
    const NAMES: &[&str] = &["font", "size", "face", "color", "charset", "name", "id", "r", "g", "b", "p", "BoundingBox", "NodeType", "LabelFont", "CaptionFont"];
    const HOSTILE: &[&str] = &[
        "nan", "inf", "-1", "1e39", "", "0", "1", "2", "3", "4", "7", "9", "96", "255", "256", "65535", "99999", "x", "Symbol", "symbol", "Unknown",
        "Arial Bold Italic", "&lt;s&gt;", "&#1;", "  ", "0.001", "1e-30", "18446744073709551615",
    ];
    let xml = crate::tests_r11_a2::SYMBOL_DOC;
    let mut spots = vec![];
    let mut k = 0;
    while let Some(off) = xml[k..].find("=\"") {
        let start = k + off + 2;
        let name_start = xml[..k + off].rfind(|c: char| c.is_whitespace()).map_or(0, |i| i + 1);
        let name = &xml[name_start..k + off];
        let Some(len) = xml[start..].find('"') else { break };
        if NAMES.contains(&name) {
            spots.push((name.to_string(), start, start + len));
        }
        k = start + len;
    }
    let mut r = Rng(0x0011_2222_5EED_77AA);
    let rounds = std::env::var("FUZZ_R11").ok().and_then(|v| v.parse().ok()).unwrap_or(600);
    let ctx = Context::default();
    let mut opened = 0;
    for round in 0..rounds {
        let mut s = String::with_capacity(xml.len());
        let mut at = 0;
        let mut picks: Vec<usize> = (0..1 + r.below(4)).map(|_| r.below(spots.len())).collect();
        picks.sort_unstable();
        picks.dedup();
        let mut log = vec![];
        for i in picks {
            let (name, a, b) = &spots[i];
            s.push_str(&xml[at..*a]);
            let v = if r.below(4) == 0 {
                let o = &spots[r.below(spots.len())];
                xml[o.1..o.2].to_string()
            } else {
                HOSTILE[r.below(HOSTILE.len())].to_string()
            };
            log.push(format!("{name}={v:.40}"));
            s.push_str(&v);
            at = *b;
        }
        s.push_str(&xml[at..]);
        let what = format!("round {round}: {}\n", log.join(", "));
        let Ok(d) = Doc::parse(&s, "cdxml") else { continue };
        opened += 1;
        let check = |d: &Doc, step: &str| {
            let x = d.cdxml();
            for m in ["BondpaperKeep", "BondpaperLayer", "BondpaperZ", "BondpaperGeo", "BondpaperSig", "BondpaperStack", "BondpaperWrap"] {
                assert!(!x.contains(m), "{what} {step}: {m}\n{x}");
            }
            f::sound(&x, &format!("{what} {step}"));
            // Every run names a font of the table.
            let doc = roxmltree::Document::parse(&x).unwrap();
            let ids: Vec<&str> = doc.descendants().filter(|n| n.has_tag_name("font")).filter_map(|n| n.attribute("id")).collect();
            for run in doc.descendants().filter(|n| n.has_tag_name("s")) {
                let id = run.attribute("font").unwrap_or("3");
                assert!(ids.contains(&id), "{what} {step}: font {id}\n{x}");
            }
            if let Ok(cdx) = d.to_cdx() {
                let back = Doc::from_cdx(&cdx).unwrap_or_else(|e| panic!("{what} {step}: CDX: {e}"));
                f::sound(&back.cdxml(), &format!("{what} {step} via CDX"));
            }
            let json = serde_json::to_string(d).unwrap();
            let again = Doc::parse(&json, "bond").unwrap_or_else(|e| panic!("{what} {step}: .bond: {e}"));
            assert_eq!(again.cdxml(), x, "{what} {step}: .bond round trip");
        };
        check(&d, "as read");
        let mut e = editor(d.clone());
        e.selection = crate::selection::Selection::all(&e.doc);
        match r.below(6) {
            0 if !e.doc.notes.is_empty() => {
                let mut m = e.doc.clone();
                let i = r.below(m.notes.len());
                let mut t = m.notes[i].1.clone();
                t.insert_str(r.below(2) * t.len(), ["α", "x", "−", "Δ2", ""][r.below(5)]);
                m.notes[i].replace_text(t);
                e.change(m)
            }
            1 if !e.doc.notes.is_empty() => {
                let mut m = e.doc.clone();
                let i = r.below(m.notes.len());
                let mut faces = m.notes[i].faces();
                for x in &mut faces {
                    x.flags ^= 2
                }
                m.notes[i].set_faces(&faces);
                e.change(m)
            }
            2 => {
                let mut m = e.doc.clone();
                let dv = vec2(r.f(-50., 50.), r.f(-50., 50.));
                for a in &mut m.atoms {
                    a.p += dv
                }
                for n in &mut m.notes {
                    n.0 += dv
                }
                e.change(m)
            }
            3 if !e.doc.atoms.is_empty() => {
                e.selection = crate::selection::Selection::default();
                e.selection.atoms.push(r.below(e.doc.atoms.len()));
                e.exec(Cmd::Clear, &ctx);
            }
            4 => {
                e.exec(Cmd::FlipH, &ctx);
            }
            _ => {
                e.copy();
                e.paste();
            }
        }
        check(&e.doc, "edited");
        e.exec(Cmd::Undo, &ctx);
        check(&e.doc, "undone");
    }
    assert!(opened > rounds / 2, "{opened} of {rounds} opened");
}

/// Kept runs in a .bond file set to hostile values are written soundly
/// (or not at all): nothing panics, every run names a font of the table.
#[test]
fn hostile_kept_runs_in_a_bond_file_are_harmless() {
    const HOSTILE: &[&str] = &["", "nan", "-1", "1e39", "x", "300", "\u{1}", "a\u{0}b", "<", "&amp;", "\"", "Symbol", "Arial Bold", "</s>"];
    let d = Doc::parse(crate::tests_r11_a2::SYMBOL_DOC, "cdxml").unwrap();
    let json: serde_json::Value = serde_json::to_value(&d).unwrap();
    let mut all = vec![];
    for (i, n) in json["notes"].as_array().unwrap().iter().enumerate() {
        for (j, run) in n[2]["kept_runs"]["runs"].as_array().unwrap().iter().enumerate() {
            for key in run.as_object().unwrap().keys() {
                all.push((i, j, key.clone()));
            }
        }
    }
    assert!(all.len() > 20, "{}", all.len());
    let seeds = std::env::var("FUZZ_R11").ok().and_then(|v| v.parse().ok()).unwrap_or(200u64);
    for seed in 1..=seeds {
        let mut r = Rng(seed.wrapping_mul(0x9E37_79B9_7F4A_7C15) | 1);
        let mut v = json.clone();
        let mut changed = vec![];
        for _ in 0..1 + r.below(4) {
            let (i, j, key) = &all[r.below(all.len())];
            let at = &mut v["notes"][*i][2]["kept_runs"]["runs"][*j][key.as_str()];
            *at = match (at.is_number() || at.is_array(), r.below(3)) {
                (true, 0) => serde_json::json!(f64::MAX),
                (true, 1) => serde_json::json!(-1),
                (true, _) => serde_json::json!(0),
                _ => serde_json::Value::String(HOSTILE[r.below(HOSTILE.len())].into()),
            };
            changed.push(format!("{i}/{j}/{key} = {at}"));
        }
        if r.below(3) == 0 {
            v["notes"][0][2]["kept_runs"]["sig"] = serde_json::json!(r.next());
        }
        let what = format!("seed {seed}: {changed:?}");
        let Ok(d) = Doc::parse(&v.to_string(), "bond") else { continue };
        let xml = d.cdxml();
        let back = Doc::parse(&xml, "cdxml").unwrap_or_else(|e| panic!("{what}: {e}\n{xml}"));
        back.validate().unwrap_or_else(|e| panic!("{what}: {e}"));
        let doc = roxmltree::Document::parse(&xml).unwrap();
        let ids: Vec<&str> = doc.descendants().filter(|n| n.has_tag_name("font")).filter_map(|n| n.attribute("id")).collect();
        for run in doc.descendants().filter(|n| n.has_tag_name("s")) {
            assert!(ids.contains(&run.attribute("font").unwrap_or("3")), "{what}\n{xml}");
        }
        let _ = d.to_cdx();
    }
}

/// R11-3: ChemDraw's `<DocumentProperties>` (CDXML) and objects
/// 0x8030/0x8031 (CDX) with hostile names, rules, types and values, and
/// the CDX of fixture 33 with bytes changed. Nothing panics; whatever
/// opens keeps a clean property list that survives CDXML and CDX.
#[test]
fn r11_document_properties_never_panic_and_round_trip() {
    use crate::docprops::{problems, DocProperty};
    const PARTS: &[&str] = &[
        "", "x", "Project", "  pad  ", "&amp;", "&lt;b&gt;", "&#9;", "é化", "String", "Integer", "Float", "Text", "Whole Number",
        "Decimal", "Required", "Recommended", "Optional", "required", "-1", "1e309", "NaN", "9223372036854775808", "0.5", "42",
    ];
    let mut r = Rng(0x0011_3D0C_9A0B_7777);
    let rounds = std::env::var("FUZZ_R11_3").ok().and_then(|v| v.parse().ok()).unwrap_or(600);
    let clean = |list: &[DocProperty], what: &str| {
        assert!(list.len() <= crate::docprops::MAX, "{what}");
        let mut names: Vec<String> = list.iter().map(|p| p.name.to_lowercase()).collect();
        let n = names.len();
        names.sort();
        names.dedup();
        assert_eq!(names.len(), n, "{what}: duplicate names");
        assert!(list.iter().all(|p| !p.name.is_empty() && p.rule.is_some()), "{what}");
        assert!(list.iter().all(|p| !p.value.chars().any(char::is_control)), "{what}");
    };
    let round_trip = |d: &Doc, what: &str| {
        clean(&d.properties, what);
        let x = Doc::parse(&d.cdxml(), "cdxml").unwrap_or_else(|e| panic!("{what}: CDXML: {e}"));
        assert_eq!(x.properties, d.properties, "{what}: CDXML");
        let c = Doc::from_cdx(&d.to_cdx().unwrap()).unwrap_or_else(|e| panic!("{what}: CDX: {e}"));
        assert_eq!(c.properties, d.properties, "{what}: CDX");
        let _ = problems(&d.properties);
    };
    for round in 0..rounds {
        let mut s = String::from(r#"<CDXML BondLength="14.4"><page id="1"><fragment id="2"><n id="3" p="100 100"/></fragment></page><DocumentProperties>"#);
        for i in 0..r.below(6) {
            let mut pick = || PARTS[r.below(PARTS.len())].to_string() + PARTS[r.below(PARTS.len())];
            let (name, rule, ty, value) = (pick(), pick(), pick(), pick());
            s += &format!(r#"<Property id="{}" Name="{name}" Rule="{rule}" Type="{ty}">{value}</Property>"#, 10 + i);
        }
        s += "</DocumentProperties></CDXML>";
        let what = format!("round {round}: {s}");
        let Ok(d) = Doc::parse(&s, "cdxml") else { continue };
        round_trip(&d, &what);
    }
    let fixture = std::path::PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("tests/fixtures/chemdraw_authored/33_document_properties.cdx");
    let mut d = Doc::from_smiles("CCO").unwrap();
    d.properties = vec![
        DocProperty::new("A", crate::docprops::PropType::Decimal, "1.5", crate::docprops::PropRule::Recommended),
        DocProperty::new("B", crate::docprops::PropType::String, "x", crate::docprops::PropRule::Required),
    ];
    let mut sources = vec![d.to_cdx().unwrap()];
    sources.extend(std::fs::read(fixture));
    for round in 0..rounds {
        let mut bytes = sources[round % sources.len()].clone();
        // Bytes changed near the end, where the properties are.
        for _ in 0..1 + r.below(3) {
            let i = bytes.len() - 1 - r.below(bytes.len().min(160));
            bytes[i] = r.next() as u8;
        }
        if r.below(4) == 0 {
            bytes.truncate(bytes.len() - r.below(40));
        }
        let Ok(d) = Doc::from_cdx(&bytes) else { continue };
        round_trip(&d, &format!("CDX round {round}"));
    }
}

/// R11-0: hostile font ids, font names, kept `@font:` values and bracket
/// attributes in ChemDraw documents never panic, never leave a kept font
/// name or a font id the table lacks in the output, and resave the same
/// through a .bond file (`FUZZ_R11_0` rounds, default 600).
#[test]
fn r11_kept_fonts_never_panic() {
    use crate::tests_r10_review as f;
    const NAMES: &[&str] = &["font", "LabelFont", "CaptionFont", "name", "id", "BracketUsage", "RepeatCount", "BracketedObjectIDs", "GraphicID", "NodeType"];
    const HOSTILE: &[&str] = &[
        "", "0", "1", "3", "4", "5", "99999", "-1", "nan", "1e39", "x", "@font:", "@font:Times New Roman", "@font:a&amp;b", "@font:&quot;", "@font:@font:x",
        "&lt;s&gt;", "&#1;", "Symbol", "Unknown", "MultipleGroup", "SRU", "Unspecified", "65536", "18446744073709551615", "11 12", "11 11 99",
    ];
    let docs = [crate::tests_r11_0::FONTS, crate::tests_r11_0::BRACKET];
    let mut r = Rng(0x0011_0F0F_5EED_0B0B);
    let rounds = std::env::var("FUZZ_R11_0").ok().and_then(|v| v.parse().ok()).unwrap_or(600);
    let mut opened = 0;
    for round in 0..rounds {
        let xml = docs[round % docs.len()];
        let mut spots = vec![];
        let mut k = 0;
        while let Some(off) = xml[k..].find("=\"") {
            let start = k + off + 2;
            let name_start = xml[..k + off].rfind(|c: char| c.is_whitespace()).map_or(0, |i| i + 1);
            let Some(len) = xml[start..].find('"') else { break };
            if NAMES.contains(&&xml[name_start..k + off]) {
                spots.push((xml[name_start..k + off].to_string(), start, start + len));
            }
            k = start + len;
        }
        let mut picks: Vec<usize> = (0..1 + r.below(4)).map(|_| r.below(spots.len())).collect();
        picks.sort_unstable();
        picks.dedup();
        let (mut s, mut at, mut log) = (String::new(), 0, vec![]);
        for i in picks {
            let (name, a, b) = &spots[i];
            s.push_str(&xml[at..*a]);
            let v = HOSTILE[r.below(HOSTILE.len())];
            log.push(format!("{name}={v}"));
            s.push_str(v);
            at = *b;
        }
        s.push_str(&xml[at..]);
        let what = format!("round {round}: {}", log.join(", "));
        let Ok(d) = Doc::parse(&s, "cdxml") else { continue };
        opened += 1;
        let x = d.cdxml();
        f::sound(&x, &what);
        let doc = roxmltree::Document::parse(&x).unwrap();
        let ids: Vec<&str> = doc.descendants().filter(|n| n.has_tag_name("font")).filter_map(|n| n.attribute("id")).collect();
        // (So no kept font name is left unresolved either.)
        for n in doc.descendants().filter(|n| n.is_element() && !n.has_tag_name("font")) {
            for k in ["font", "CaptionFont", "LabelFont"] {
                if let Some(id) = n.attribute(k) {
                    assert!(ids.contains(&id), "{what}: {k}={id} not in the font table\n{x}");
                }
            }
        }
        if let Ok(cdx) = d.to_cdx() {
            let back = Doc::from_cdx(&cdx).unwrap_or_else(|e| panic!("{what}: CDX: {e}"));
            f::sound(&back.cdxml(), &format!("{what} via CDX"));
        }
        let json = serde_json::to_string(&d).unwrap();
        let again = Doc::parse(&json, "bond").unwrap_or_else(|e| panic!("{what}: .bond: {e}"));
        assert_eq!(again.cdxml(), x, "{what}: .bond round trip");
    }
    assert!(opened * 2 > rounds, "only {opened} of {rounds} opened");
}

// ------------------------------------------------- round-11 adversarial review

/// Residue captions of `xml` by their text: basis size and Name.
fn r11_residues(xml: &str) -> std::collections::BTreeMap<String, (usize, String)> {
    let doc = roxmltree::Document::parse(xml).unwrap();
    let mut out = std::collections::BTreeMap::new();
    for p in doc.descendants().filter(|n| n.has_tag_name("chemicalproperty")) {
        let id = p.attribute("ChemicalPropertyDisplayID").unwrap_or("");
        let Some(t) = doc.descendants().find(|n| n.has_tag_name("t") && n.attribute("id") == Some(id)) else { continue };
        let text: String = t.descendants().filter(|x| x.is_text()).filter_map(|x| x.text()).collect();
        out.insert(text, (p.attribute("BasisObjects").unwrap_or("").split_whitespace().count(), p.attribute("Name").unwrap_or("").to_string()));
    }
    out
}

/// A peptide with residue captions, plus a separate two-atom molecule.
fn r11_peptide_and_ethane() -> Doc {
    let mut d = Doc::parse(crate::tests_r11_l::PEPTIDE, "cdxml").unwrap();
    let a = d.add(vec2(300., 300.), "C");
    let b = d.add(vec2(314.4, 300.), "C");
    d.link(a, b, 1);
    d
}

/// Dragging the whole peptide (atoms and captions) so that one of its
/// atoms drops onto another molecule merges the two molecules in one edit:
/// every atom of the peptide moves and one is removed. The residue
/// captions stay, each on its own residue.
#[test]
fn r11_review_dragging_a_peptide_onto_a_molecule_keeps_its_residues() {
    let d = r11_peptide_and_ethane();
    let before = r11_residues(&d.cdxml());
    assert_eq!(before["Ala"].0, 7);
    let mut e = Editor { doc: d.clone(), ..Default::default() };
    let n = crate::tests_r11_l::PEPTIDE.matches("<n ").count();
    let mut ids = crate::selection::Selection { atoms: (0..n).collect(), notes: (0..d.notes.len()).collect(), ..Default::default() };
    let mut m = d.clone();
    // Atom 0 (Gly) lands on the first ethane carbon.
    let delta = m.atoms[n].p - m.atoms[0].p;
    ids.map(&mut m, |a| a + delta);
    crate::transform::merge_dropped(&mut m, &mut ids, 1.);
    assert_eq!(m.atoms.len(), d.atoms.len() - 1, "the dropped atom merged");
    e.change(m);
    let after = r11_residues(&e.doc.cdxml());
    for c in ["Ala", "Val"] {
        assert_eq!(after.get(c), before.get(c), "{c}: {after:?}");
    }
    assert!(after.contains_key("Gly"), "{after:?}");
    assert!(after.contains_key("cyclo-peptide"), "{after:?}");
}

/// Cut, paste and undo keep residue bases.
#[test]
fn r11_review_cut_paste_and_undo_keep_residue_bases() {
    let d = r11_peptide_and_ethane();
    let before = r11_residues(&d.cdxml());
    let mut e = Editor { doc: d.clone(), ..Default::default() };
    let n = crate::tests_r11_l::PEPTIDE.matches("<n ").count();
    e.selection = crate::selection::Selection { atoms: (0..n).collect(), notes: (0..d.notes.len()).collect(), ..Default::default() };
    e.copy();
    e.delete();
    assert!(r11_residues(&e.doc.cdxml()).is_empty());
    e.paste();
    let pasted = r11_residues(&e.doc.cdxml());
    assert_eq!(pasted, before, "pasted");
    e.history(true);
    e.history(true);
    assert_eq!(r11_residues(&e.doc.cdxml()), before, "undone");
    // Delete one Ala atom, then undo.
    let mut cut = e.doc.clone();
    cut.remove(vec![6]);
    e.change(cut);
    assert_eq!(r11_residues(&e.doc.cdxml())["Ala"].0, 5);
    e.history(true);
    assert_eq!(r11_residues(&e.doc.cdxml()), before, "undone delete");
}

/// Joining (Ctrl+J) the ethane onto a peptide atom and Clean Up Structure
/// keep every residue basis.
#[test]
fn r11_review_join_and_clean_up_keep_residue_bases() {
    let d = r11_peptide_and_ethane();
    let before = r11_residues(&d.cdxml());
    let n = crate::tests_r11_l::PEPTIDE.matches("<n ").count();
    let mut e = Editor { doc: d.clone(), ..Default::default() };
    // Val's last carbon and the ethane.
    e.selection = crate::selection::Selection { atoms: vec![n - 1, n], ..Default::default() };
    crate::transform::join(&mut e);
    assert_eq!(e.doc.atoms.len(), d.atoms.len() - 1);
    assert_eq!(r11_residues(&e.doc.cdxml()), before, "joined");
    e.selection = Default::default();
    e.exec(Cmd::CleanUpStructure, &Context::default());
    let after = r11_residues(&e.doc.cdxml());
    assert_eq!(after, before, "cleaned");
}

/// Document Properties in odd places and with hostile values: read once,
/// written once (one collection, last in the document), values as read.
#[test]
fn r11_review_document_properties_are_written_once() {
    let f = std::path::PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("tests/fixtures/chemdraw_authored/33_document_properties.cdxml");
    let orig = std::fs::read_to_string(f).unwrap();
    let (xml, back) = crate::tests_r9_r::resaves(&orig).unwrap();
    for x in [&xml, &back] {
        assert_eq!(x.matches("<DocumentProperties").count(), 1, "{x}");
        assert_eq!(x.matches("<Property ").count(), 4, "{x}");
    }
    // A collection inside the page (hand-edited) and the old form beside it.
    let odd = r#"<CDXML BondLength="14.4"><page id="1"><fragment id="2"><n id="3" p="100 100"/></fragment><DocumentProperties><Property id="9" Name="Inner" Rule="Required" Type="Integer">7</Property></DocumentProperties><property id="11" Name="Old" Type="Text" Value="v" Rule="Optional" Required="no"/></page><DocumentProperties><Property id="10" Name="Big" Rule="Recommended" Type="Integer">99999999999999999999999</Property><Property id="12" Name="Nan" Rule="Optional" Type="Float">NaN</Property><Property id="13" Name="Odd" Rule="Mandatory" Type="Boolean">yes</Property><Property id="14" Name="Esc" Rule="Optional" Type="String">a &amp; &lt;b&gt; "q" é°</Property></DocumentProperties></CDXML>"#;
    let d = Doc::parse(odd, "cdxml").unwrap();
    let names: Vec<&str> = d.properties.iter().map(|p| p.name.as_str()).collect();
    assert_eq!(names, ["Inner", "Old", "Big", "Nan", "Odd", "Esc"]);
    let (xml, back) = crate::tests_r9_r::resaves(odd).unwrap();
    for x in [&xml, &back] {
        assert_eq!(x.matches("<DocumentProperties").count(), 1, "{x}");
        let again = Doc::parse(x, "cdxml").unwrap();
        assert_eq!(again.properties, d.properties, "{x}");
        assert!(x.trim_end().ends_with("</DocumentProperties></CDXML>"), "{x}");
    }
    // Values as read, whatever their type says.
    assert_eq!(d.properties[2].value, "99999999999999999999999");
    assert_eq!(d.properties[5].value, "a & <b> \"q\" é°");
}

/// Text that looks like Bondpaper's internal colour and font placeholders
/// (`@rgb:`, `font="@font:…"`) is written as typed: only colour and font
/// attributes are resolved.
#[test]
fn r11_review_placeholder_lookalike_text_is_written_as_typed() {
    let mut d = Doc::from_smiles("CCO").unwrap();
    d.notes.push(crate::captions::Caption::plain(vec2(10., 10.), "@rgb:ff0000 is red".into()));
    d.properties = vec![crate::docprops::DocProperty::new("Colour", crate::docprops::PropType::String, "@rgb:00ff00", crate::docprops::PropRule::Optional)];
    let x = d.cdxml();
    assert!(x.contains("@rgb:ff0000 is red"), "{x}");
    assert!(x.contains(">@rgb:00ff00</Property>"), "{x}");
    let back = Doc::parse(&x, "cdxml").unwrap();
    assert_eq!(back.notes.last().unwrap().1, "@rgb:ff0000 is red");
    assert_eq!(back.properties[0].value, "@rgb:00ff00");
    // Raw ChemDraw text kept as written (an expanded label's inner runs)
    // that reads like a font attribute keeps its text.
    let xml = r#"<CDXML BondLength="14.4"><fonttable><font id="3" charset="iso-8859-1" name="Arial"/><font id="4" charset="iso-8859-1" name="Times New Roman"/></fonttable><page id="1"><fragment id="2"><n id="3" p="100 100" NodeType="Fragment"><fragment id="4"><n id="5" p="100 100" Element="8"/><n id="6" p="90 100" NodeType="ExternalConnectionPoint"/><b id="7" B="5" E="6"/></fragment><t p="97 103"><s font="4" size="10" face="96">OH</s></t></n><n id="8" p="85 100"/><b id="9" B="8" E="3"/></fragment><t id="20" p="10 40"><s font="4" size="10" color="0">a font="4" b color="5"</s></t></page></CDXML>"#;
    let (out, back) = crate::tests_r9_r::resaves(xml).unwrap();
    for x in [&out, &back] {
        assert!(x.contains(r#"a font="4" b color="5""#) || x.contains("a font=&quot;4&quot; b color=&quot;5&quot;"), "{x}");
    }
}

/// Review R11 fuzz: random edits of a peptide with residue captions (drags
/// that drop it onto another molecule, joins, deletions, cut and paste,
/// Clean Up, undo). Every residue caption that is left stays anchored in
/// its own basis, never lists more objects than it was read with, and the
/// document resaves soundly. Captions and document properties typed with
/// text that reads like Bondpaper's internal placeholders come back as
/// typed (`FUZZ_R11_REVIEW` rounds, default 150).
#[test]
fn r11_review_random_residue_edits_and_placeholder_text() {
    let rounds = std::env::var("FUZZ_R11_REVIEW").ok().and_then(|v| v.parse().ok()).unwrap_or(150);
    let mut r = Rng(0x5EED_0011_0BAD_CAFE);
    let ctx = Context::default();
    let start = r11_peptide_and_ethane();
    let most: std::collections::BTreeMap<String, usize> = r11_residues(&start.cdxml()).into_iter().map(|(k, v)| (k, v.0)).collect();
    for round in 0..rounds {
        let mut e = Editor { doc: start.clone(), ..Default::default() };
        for step in 0..1 + r.below(6) {
            let n = e.doc.atoms.len();
            if n == 0 {
                break;
            }
            match r.below(7) {
                0 => {
                    // Drag a random set of atoms (and every caption) onto an atom.
                    let k = 1 + r.below(n);
                    let mut ids = crate::selection::Selection { atoms: (0..k).map(|_| r.below(n)).collect(), notes: (0..e.doc.notes.len()).collect(), ..Default::default() };
                    ids.atoms.sort_unstable();
                    ids.atoms.dedup();
                    let target = r.below(n);
                    let mut m = e.doc.clone();
                    let delta = m.atoms[target].p - m.atoms[ids.atoms[0]].p + if r.below(2) == 0 { V::ZERO } else { vec2(r.f(-1., 1.), r.f(-1., 1.)) };
                    ids.map(&mut m, |a| a + delta);
                    crate::transform::merge_dropped(&mut m, &mut ids, 1.);
                    e.change(m);
                }
                1 => {
                    e.selection = crate::selection::Selection { atoms: vec![r.below(n), r.below(n)], ..Default::default() };
                    crate::transform::join(&mut e);
                }
                2 => {
                    let mut m = e.doc.clone();
                    m.remove((0..1 + r.below(3)).map(|_| r.below(n)).collect());
                    e.change(m);
                }
                3 => {
                    e.selection = crate::selection::Selection { atoms: (0..n).filter(|_| r.below(2) == 0).collect(), notes: (0..e.doc.notes.len()).filter(|_| r.below(2) == 0).collect(), ..Default::default() };
                    e.copy();
                    if r.below(2) == 0 {
                        e.delete();
                    }
                    e.paste();
                }
                4 => {
                    e.selection = Default::default();
                    e.exec(Cmd::CleanUpStructure, &ctx);
                }
                5 => e.history(true),
                _ => {
                    let mut m = e.doc.clone();
                    let i = r.below(n);
                    m.atoms[i].p += vec2(r.f(-20., 20.), r.f(-20., 20.));
                    e.change(m);
                }
            }
            let d = &e.doc;
            let what = format!("round {round} step {step}");
            for c in &d.notes {
                let Some(l) = &c.2.link else { continue };
                assert!(l.anchor < d.atoms.len(), "{what}");
                if crate::link_basis::has_atoms(l) {
                    assert!(crate::link_basis::atoms(d, l).contains(&l.anchor) || crate::link_basis::first_atom(l).is_some_and(|a| a < d.atoms.len()), "{what}");
                }
            }
            let x = d.cdxml();
            let back = Doc::parse(&x, "cdxml").unwrap_or_else(|err| panic!("{what}: {err}\n{x}"));
            for (k, (n, name)) in r11_residues(&x) {
                // A residue (or a pasted copy of it) never lists more than it was read with.
                if let Some(&m) = most.get(&k).filter(|_| name == "Residue") {
                    assert!(n <= m, "{what}: {k} {n} > {m}");
                }
            }
            assert_eq!(back.notes.len(), d.notes.len(), "{what}");
        }
    }
    // Placeholder look-alikes in typed text.
    const BITS: &[&str] = &["@rgb:", "ff0000", "@font:", "Arial", " color=\"", " font=\"", "\"", "=", "<", ">", "&", " ", "x", "@geo:", "@label"];
    for round in 0..rounds {
        let text: String = (0..1 + r.below(8)).map(|_| BITS[r.below(BITS.len())]).collect();
        let mut d = Doc::from_smiles("CC").unwrap();
        d.notes.push(crate::captions::Caption::plain(vec2(10., 10.), text.clone()));
        d.properties = vec![crate::docprops::DocProperty::new("P", crate::docprops::PropType::String, &text, crate::docprops::PropRule::Optional)];
        let x = d.cdxml();
        let back = Doc::parse(&x, "cdxml").unwrap_or_else(|err| panic!("round {round}: {err}\n{x}"));
        assert_eq!(back.notes.last().unwrap().1, text, "round {round}: {x}");
        assert_eq!(back.properties[0].value, text.trim_end_matches(char::is_control), "round {round}: {x}");
        let c = Doc::from_cdx(&d.to_cdx().unwrap()).unwrap();
        assert_eq!(c.notes.last().unwrap().1, text, "round {round}: CDX");
    }
}

/// R12-3/R12-4: hostile values in ChemDraw's gel and plasmid attributes
/// (and Bondpaper's private ones) never panic, the written file reads, and
/// a gel written with only the private attributes it needs reads back as
/// the gel that was written.
#[test]
fn r12_clean_objects_never_panic() {
    const NAMES: &[&str] = &[
        "BoundingBox", "MajorAxisEnd3D", "MinorAxisEnd3D", "StartRange", "EndRange", "BandValue", "ShowValue", "Width", "Height", "TopLeft", "BottomRight",
        "RegionStart", "RegionEnd", "RegionOffset", "RingRadius", "UnitID",
    ];
    const HOSTILE: &[&str] = &["", "0", "-1", "nan", "inf", "1e39", "1e-39", "x", "1 2", "1 2 3", "1 2 3 4", "5 5 5 5 5", "300", "0.0001", "12.345678", "yes", "no", "4294967296"];
    const EXTRA: &[&str] = &[
        r#" BondpaperWell="3""#, r#" BondpaperT="0.5""#, r#" BondpaperLabel="&amp;""#, r#" BondpaperUnits="LogMass""#, r#" BondpaperMassRange="1 2""#, r#" BondpaperShowSize="no""#,
        r#" BondpaperStyle="Hollow""#, r#" BondpaperDistanceRange="nan 1""#, "",
    ];
    let docs = [crate::tests_r12_3::MAP, crate::tests_r12_3::GEL, crate::tests_r12_4::GEL];
    let mut r = Rng(0x0012_0C1E_A40B_0003);
    let rounds = std::env::var("FUZZ_R12").ok().and_then(|v| v.parse().ok()).unwrap_or(400);
    for round in 0..rounds {
        let xml = docs[round % docs.len()];
        let mut spots = vec![];
        let mut k = 0;
        while let Some(off) = xml[k..].find("=\"") {
            let start = k + off + 2;
            let name_start = xml[..k + off].rfind(|c: char| c.is_whitespace()).map_or(0, |i| i + 1);
            let Some(len) = xml[start..].find('"') else { break };
            if NAMES.contains(&&xml[name_start..k + off]) {
                spots.push((start, start + len));
            }
            k = start + len;
        }
        let mut picks: Vec<usize> = (0..1 + r.below(3)).map(|_| r.below(spots.len())).collect();
        picks.sort_unstable();
        picks.dedup();
        let (mut s, mut at) = (String::new(), 0);
        for i in picks {
            let (a, b) = spots[i];
            s.push_str(&xml[at..a]);
            s.push_str(HOSTILE[r.below(HOSTILE.len())]);
            at = b;
        }
        s.push_str(&xml[at..]);
        // One private attribute on a random gel element.
        let extra = EXTRA[r.below(EXTRA.len())];
        let tag = ["<gepplate ", "<geplane ", "<gepband "][r.below(3)];
        if let Some(i) = s.find(tag) {
            s.insert_str(i + tag.len() - 1, extra);
        }
        let Ok(d) = Doc::parse(&s, "cdxml") else { continue };
        let out = d.cdxml();
        // The geometry Bondpaper writes is numbers (other attributes are
        // kept verbatim, as read).
        let written = roxmltree::Document::parse(&out).unwrap();
        for n in written.descendants().filter(|n| n.has_tag_name("plasmidregion") || n.has_tag_name("gepplate")) {
            for k in ["BoundingBox", "MajorAxisEnd3D", "MinorAxisEnd3D"] {
                if let Some(v) = n.attribute(k) {
                    assert!(v.split_whitespace().all(|x| x.parse::<f64>().is_ok_and(f64::is_finite)), "round {round}: {k}={v}");
                }
            }
        }
        let back = Doc::parse(&out, "cdxml").unwrap_or_else(|e| panic!("round {round}: {e}\n{out}"));
        Doc::from_cdx(&d.to_cdx().unwrap()).unwrap();
        assert_eq!(back.gels.len(), d.gels.len(), "round {round}: {out}");
        for (g, b) in d.gels.iter().zip(&back.gels) {
            assert_eq!((g.units, g.lane_labels, g.lanes.len()), (b.units, b.lane_labels, b.lanes.len()), "round {round}: {out}");
            for (x, y) in g.lanes.iter().zip(&b.lanes) {
                assert_eq!(x.label, y.label, "round {round}");
                for (p, q) in x.bands.iter().zip(&y.bands) {
                    assert!((p.t - q.t).abs() < 1e-5 && p.style == q.style && p.show_size == q.show_size, "round {round}: {p:?} {q:?}\n{out}");
                }
            }
        }
    }
}

/// R12-H1: mutated HELM never panics the reader, the builder or the
/// recogniser, and whatever reads writes back to the same model.
#[test]
fn mutated_helm_and_monomer_files_are_harmless() {
    let lib = crate::monomers::Library::built_in();
    let ix = crate::helm_read::Index::new(&lib);
    let seeds = [
        "PEPTIDE1{A.C.D.E.F.G}$PEPTIDE1,PEPTIDE1,1:R1-6:R2$$$V2.0",
        "PEPTIDE1{G.C.C}|PEPTIDE2{F.C.K}$PEPTIDE1,PEPTIDE2,2:R3-2:R3|PEPTIDE1,PEPTIDE1,1:R3-3:R3$$$V2.0",
        "RNA1{R(A)P.[dR](T)P.R(U)}|CHEM1{[SMCC]}$RNA1,CHEM1,1:R1-1:R2$$$V2.0",
        "PEPTIDE1{[ac].(G.A)'2'.W'3'.[[*:1]NCC(=O)[*:2]]\"x\".[am]}\"n\"|BLOB1{y}$$G1(PEPTIDE1)${}$V2.0",
    ];
    const BITS: &[&str] = &["{", "}", "[", "]", "(", ")", ".", "$", "|", ",", ":", "-", "'", "\"", "R", "P", "A", "1", "3", "9", "R3", "pair", "?", "[*:1]", "CHEM", "V2.0", "*"];
    let mut r = Rng(12);
    for round in 0..4000 {
        let mut t: String = seeds[r.below(seeds.len())].into();
        for _ in 0..1 + r.below(4) {
            let i = r.below(t.len() + 1);
            if !t.is_char_boundary(i) {
                continue;
            }
            match r.below(3) {
                0 => t.insert_str(i, BITS[r.below(BITS.len())]),
                1 if i < t.len() => {
                    let e = (i + 1 + r.below(4)).min(t.len());
                    if t.is_char_boundary(e) {
                        t.replace_range(i..e, "")
                    }
                }
                _ => {
                    let e = (i + r.below(6)).min(t.len());
                    if t.is_char_boundary(e) {
                        t.replace_range(i..e, BITS[r.below(BITS.len())])
                    }
                }
            }
        }
        let Ok(h) = crate::helm::Helm::parse(&t) else { continue };
        let again = crate::helm::Helm::parse(&h.write()).unwrap_or_else(|e| panic!("round {round}: {t} -> {}: {e}", h.write()));
        assert_eq!(again, h, "round {round}: {t}");
        if let Ok(d) = crate::helm_build::to_doc(&h, &lib) {
            assert!(d.clone().validate().is_ok(), "round {round}: {t}");
            let _ = crate::helm_read::recognize(&d, &lib, &ix);
        }
    }
    // Monomer files: truncated and mutated JSON.
    let file = r#"[{"symbol":"Nva","polymerType":"PEPTIDE","monomerType":"Backbone","smiles":"CCC[C@H](N[H:1])C([OH:2])=O","rgroups":[{"label":"R1","capGroupName":"H"},{"label":"R2","capGroupName":"OH"}]}]"#;
    for _ in 0..2000 {
        let mut t: Vec<u8> = file.as_bytes().to_vec();
        for _ in 0..1 + r.below(3) {
            let i = r.below(t.len());
            let pool = b"[]{}\":,R0123HO*@x";
            t[i] = pool[r.below(pool.len())]
        }
        t.truncate(t.len() - r.below(8));
        let mut l = crate::monomers::Library::default();
        l.load_json(&String::from_utf8_lossy(&t), "fuzz");
        for m in &l.monomers {
            let _ = m.build();
            let _ = crate::helm_build::structure(&format!("PEPTIDE1{{{}.{}}}$$$$", m.helm_id(), m.helm_id()), &l);
        }
    }
}

// ------------------------------------------- round-12 ChemDraw item export

/// Random style sheets export as ChemDraw style sheets and read back
/// identically; hostile values in the written file never panic and read
/// as a usable sheet.
#[test]
fn r12_style_sheet_export_never_panics_and_round_trips() {
    use crate::item_export as x;
    use crate::style::Paper;
    const HOSTILE: &[&str] = &[
        "", "0", "-1", "nan", "inf", "1e39", "x", "yes", "no", "99999", "0 0 0 0", "1 2", "0 0 1e30 1e30", "-5 -5 -5 -5", "&amp;", "&lt;b&gt;", "{", "{}", "[]", "null",
        r#"{&quot;name&quot;:&quot;X&quot;}"#,
    ];
    let builtin = x::builtin_sheets();
    let mut r = Rng(0x0012_57E5_0D0C_5EED);
    let rounds = std::env::var("FUZZ_R12_W").ok().and_then(|v| v.parse().ok()).unwrap_or(300);
    let mut equal = 0;
    for round in 0..rounds {
        let mut sheet = builtin[r.below(builtin.len())].clone();
        let st = &mut sheet.style;
        st.stroke = r.f(0.5, 4.);
        st.bold = r.f(1., 16.);
        st.hash = if r.below(3) == 0 { 0. } else { r.f(2., 24.) };
        st.spacing = r.f(3., 12.);
        st.label = r.f(6., 48.);
        st.caption = r.f(6., 48.);
        st.bond_length = r.f(10., 100.);
        st.chain_angle = r.f(60., 180.);
        st.margin_width = r.f(0., 8.);
        st.margin = r.f(0., 72.);
        st.ink = [r.below(256) as u8, r.below(256) as u8, r.below(256) as u8];
        st.show_c = r.below(2) == 0;
        st.landscape = r.below(2) == 0;
        st.paper = match r.below(4) {
            0 => Paper::Custom(r.f(200., 1200.), r.f(200., 1200.)),
            1 => Paper::A4,
            _ => Paper::STANDARD[r.below(Paper::STANDARD.len())],
        };
        sheet.settings.label_bold = r.below(2) == 0;
        sheet.settings.label_italic = r.below(2) == 0;
        sheet.palette = (0..r.below(21)).map(|_| [r.below(256) as u8, r.below(256) as u8, r.below(256) as u8]).collect();
        let what = format!("round {round}: {}", sheet.name);
        let Ok(bytes) = x::sheet_cds(&sheet) else { continue };
        let back = crate::migrate::style_sheet(&sheet.name, &bytes).unwrap_or_else(|e| panic!("{what}: {e}"));
        assert!(back.valid(), "{what}");
        if back == sheet {
            equal += 1
        }
        // The file with hostile values: never a panic, always a usable sheet.
        let xml = x::sheet_cdxml(&sheet);
        let mut spots = vec![];
        let mut k = 0;
        while let Some(off) = xml[k..].find("=\"") {
            let start = k + off + 2;
            let Some(len) = xml[start..].find('"') else { break };
            spots.push((start, start + len));
            k = start + len;
        }
        let mut picks: Vec<usize> = (0..1 + r.below(4)).map(|_| r.below(spots.len())).collect();
        picks.sort_unstable();
        picks.dedup();
        let (mut m, mut at) = (String::new(), 0);
        for i in picks {
            m.push_str(&xml[at..spots[i].0]);
            m.push_str(HOSTILE[r.below(HOSTILE.len())]);
            at = spots[i].1;
        }
        m.push_str(&xml[at..]);
        if let Ok(doc) = roxmltree::Document::parse(&m) {
            if let Ok(s) = x::read_sheet("Mutated", doc.root_element()) {
                assert!(s.valid(), "{what}: mutated sheet is not valid\n{m}");
                // And it exports again.
                let _ = x::sheet_cds(&s);
            }
        }
        if let Ok(cdx) = crate::cdx::from_cdxml(&m) {
            let _ = crate::migrate::style_sheet("Mutated", &cdx);
        }
    }
    assert_eq!(equal, rounds, "only {equal} of {rounds} sheets read back identically");
}

/// Template documents written by Bondpaper, with hostile grid, page and
/// group values, never panic on reading, and what they give exports again.
#[test]
fn r12_template_export_never_panics() {
    use crate::item_export as x;
    const HOSTILE: &[&str] = &[
        "", "0", "-1", "nan", "1e39", "65536", "x", "0 0", "1e30 1e30", "-3 -3", "&amp;", "&lt;&gt;", "\u{7f}", "  ", "9 9 9 9",
    ];
    let palettes = crate::templates::palettes();
    let mut r = Rng(0x0012_7E3A_0C7F_5EED);
    let rounds = std::env::var("FUZZ_R12_W").ok().and_then(|v| v.parse().ok()).unwrap_or(120);
    let mut read = 0;
    for round in 0..rounds {
        let (set, list) = &palettes[r.below(palettes.len())];
        let mut pick: Vec<(String, Doc)> = (0..1 + r.below(6)).map(|_| list[r.below(list.len())].clone()).collect();
        if r.below(4) == 0 {
            pick[0].0 = "\u{0} \"odd\" <name> & more".into()
        }
        let what = format!("round {round}: {set}");
        let Ok((xml, _)) = x::set_cdxml(&pick, &x::set_style(&pick)) else { continue };
        let mut spots = vec![];
        let mut k = 0;
        while let Some(off) = xml[k..].find("=\"") {
            let start = k + off + 2;
            let name_start = xml[..k + off].rfind(|c: char| c.is_whitespace()).map_or(0, |i| i + 1);
            let Some(len) = xml[start..].find('"') else { break };
            if ["NumRows", "NumColumns", "PaneHeight", "Extent", "BoundingBox", "BondpaperName", "id", "p", "BondLength"].contains(&&xml[name_start..k + off]) {
                spots.push((start, start + len));
            }
            k = start + len;
        }
        let mut picks: Vec<usize> = (0..1 + r.below(5)).map(|_| r.below(spots.len())).collect();
        picks.sort_unstable();
        picks.dedup();
        let (mut m, mut at) = (String::new(), 0);
        for i in picks {
            m.push_str(&xml[at..spots[i].0]);
            m.push_str(HOSTILE[r.below(HOSTILE.len())]);
            at = spots[i].1;
        }
        m.push_str(&xml[at..]);
        let Ok(cdx) = crate::cdx::from_cdxml(&m) else { continue };
        if let Ok((back, _)) = crate::migrate::templates_report(set, &cdx) {
            read += 1;
            for (name, t) in &back {
                assert!(!name.is_empty() && !name.chars().any(char::is_control), "{what}: name {name:?}");
                assert!(t.clone().validate().is_ok(), "{what}: {name}");
            }
            let _ = x::set_ctp(&back).unwrap_or_else(|e| panic!("{what}: export again: {e}"));
        }
    }
    assert!(read * 2 > rounds, "only {read} of {rounds} read");
}

/// R12-H2: random biopolymer edits never panic, always leave a drawing
/// that saves and reads back, and keep the chain readable as HELM. Hostile
/// sequence attributes in a file never break reading either.
#[test]
fn r12_biopolymer_edits_never_panic() {
    let rounds: usize = std::env::var("FUZZ_R12_H2").ok().and_then(|v| v.parse().ok()).unwrap_or(250);
    let mut r = Rng(0x5eed_b100);
    const CODES: &[char] = &['A', 'C', 'D', 'E', 'F', 'G', 'K', 'L', 'P', 'S', 'W', 'Y'];
    for round in 0..rounds {
        let n = 1 + r.below(8);
        let labels: Vec<String> = (0..n).map(|_| crate::sequence::three_letter(CODES[r.below(CODES.len())]).unwrap().to_string()).collect();
        let Ok(mut d) = crate::biopoly::build(&labels, vec2(0., 0.), &Default::default()) else { continue };
        let what = format!("round {round}: {labels:?}");
        for _ in 0..1 + r.below(6) {
            let chains = crate::biopoly::chains(&d);
            if chains.is_empty() {
                break;
            }
            let c = chains[r.below(chains.len())].clone();
            let pick = c.residues[r.below(c.len())];
            let label = crate::sequence::three_letter(CODES[r.below(CODES.len())]).unwrap().to_string();
            match r.below(7) {
                0 => {
                    let pos = r.below(c.len() + 1);
                    let _ = crate::biopoly::insert(&mut d, &c, pos, &label);
                }
                1 => {
                    let _ = crate::biopoly::delete(&mut d, pick);
                }
                2 => {
                    let _ = crate::biopoly::replace(&mut d, pick, &label);
                }
                3 => {
                    let _ = crate::biopoly::cyclize(&mut d, &c);
                }
                4 => {
                    let other = c.residues[r.below(c.len())];
                    let _ = crate::biopoly::cross_link(&mut d, pick, other);
                }
                5 => {
                    let _ = crate::biopoly::clean_up(&mut d);
                }
                _ => {
                    d.display.bio.ids = !d.display.bio.ids;
                    d.display.bio.color_by_type = !d.display.bio.color_by_type;
                    crate::biopoly::sync(&mut d);
                }
            }
            let d2 = d.clone().validate().unwrap_or_else(|e| panic!("{what}: {e}"));
            d = d2;
            if d.atoms.is_empty() {
                // The last residue was deleted: nothing left to check.
                break;
            }
            // The chemistry is computable and the drawing saves and reads.
            let f = d.analyze().formula();
            assert!(!f.is_empty(), "{what}");
            let x = d.cdxml();
            let back = Doc::parse(&x, "cdxml").unwrap_or_else(|e| panic!("{what}: {e}\n{x}"));
            assert_eq!(back.analyze().formula(), f, "{what}: resave\n{x}");
            let cdx = d.to_cdx().unwrap_or_else(|e| panic!("{what}: cdx {e}"));
            let c2 = Doc::from_cdx(&cdx).unwrap_or_else(|e| panic!("{what}: cdx read {e}"));
            assert_eq!(c2.analyze().formula(), f, "{what}: cdx");
            // Expanding and contracting again never panics.
            let mut full = d.clone();
            if let Some(ch) = crate::biopoly::chains(&full).first().cloned() {
                let _ = crate::biopoly::expand(&mut full, &ch);
                assert!(full.clone().validate().is_ok(), "{what}: expanded");
                let mut again = full.clone();
                let _ = crate::biopoly::contract(&mut again, &[]);
                assert!(again.validate().is_ok(), "{what}: contracted");
            }
        }
    }
    // Hostile sequence attributes in a file.
    const VALUES: &[&str] = &["", "0", "-1", "nan", "255", "256", "4294967296", "yes", "no", "maybe", "1 2", "x"];
    const KEYS: &[&str] = &[
        "ShowSequenceTermini", "ShowSequenceBonds", "ShowResidueID", "ResidueZigZag", "ResidueWrapCount", "ResidueBlocks", "ResidueBlockCount",
        "NumberResidueBlocks", "SequenceType", "ResidueID", "ExternalConnectionType", "Connectivity",
    ];
    let base = crate::biopoly::build(&["Cys".into(), "Gly".into(), "Lys".into()], vec2(0., 0.), &Default::default()).unwrap();
    let xml = base.cdxml();
    for round in 0..rounds {
        let mut m = xml.clone();
        for _ in 0..1 + r.below(3) {
            let k = KEYS[r.below(KEYS.len())];
            let v = VALUES[r.below(VALUES.len())];
            if let Some(at) = m.find(&format!("{k}=\"")) {
                let start = at + k.len() + 2;
                if let Some(len) = m[start..].find('"') {
                    m.replace_range(start..start + len, v);
                }
            }
        }
        let what = format!("attr round {round}");
        if let Ok(d) = Doc::parse(&m, "cdxml") {
            assert!(d.display.bio.valid(), "{what}");
            assert!(d.clone().validate().is_ok(), "{what}");
            let _ = crate::biopoly::chains(&d);
            let again = Doc::parse(&d.cdxml(), "cdxml").unwrap_or_else(|e| panic!("{what}: {e}"));
            assert_eq!(again.display.bio, d.display.bio, "{what}");
        }
    }
}

/// R12-0: CDXML values in odd spellings (line heights, base64 pictures,
/// residue termini) never break the CDX writer, read back as written and
/// leave ChemDraw's view of the file (private properties skipped) readable.
#[test]
fn r12_0_odd_spellings_in_cdx_never_panic_and_read_back() {
    const VALUES: &[&str] = &[
        "", "0", "1", "0.05", "0.1", "3.90", "3.33", "12.5", "3276.75", "3276.8", "65535", "1e9", "-4", "nan", "inf", "auto", "variable", " 7 ",
        "AAEC", "AAEC AwQF", "AAEC\nAwQF", "A", "====", "!!", "H/OH", "HOH", "NH2COOH", "X/Y", "&amp;", "&#10;",
    ];
    const KEYS: &[&str] = &["LineHeight", "CaptionLineHeight", "LabelLineHeight", "CompressedEnhancedMetafile", "AminoAcidTermini"];
    let mut r = Rng(0x0012_0000_0D0D_5EED);
    let rounds = std::env::var("FUZZ_R12_0").ok().and_then(|v| v.parse().ok()).unwrap_or(500);
    for _ in 0..rounds {
        let mut attrs = String::new();
        let mut want = vec![];
        for k in KEYS {
            if r.below(2) == 0 {
                let v = VALUES[r.below(VALUES.len())];
                attrs += &format!(r#" {k}="{v}""#);
                want.push((*k, v));
            }
        }
        let host = ["t", "fragment", "embeddedobject", "page"][r.below(4)];
        let xml = format!(r#"<CDXML><page id="1"><{host} id="9"{attrs}/></page></CDXML>"#);
        let Ok(cdx) = crate::cdx::from_cdxml(&xml) else { continue };
        let back = crate::cdx::to_cdxml(&cdx).unwrap_or_else(|e| panic!("{xml}: {e}"));
        let a = roxmltree::Document::parse(&xml).unwrap();
        let b = roxmltree::Document::parse(&back).unwrap_or_else(|e| panic!("{xml} -> {back}: {e}"));
        let find = |d: &roxmltree::Document, k: &str| d.descendants().find(|n| n.attribute("id") == Some("9")).and_then(|n| n.attribute(k)).map(|v| v.trim().to_string());
        // Surrounding spaces of a number are not kept (as before R12-0).
        for (k, _) in &want {
            if *k == "LineHeight" && find(&a, k).as_deref() == Some("variable") {
                continue;
            }
            assert_eq!(find(&b, k), find(&a, k), "{k}: {xml} -> {back}");
        }
        // ChemDraw's view: every private property removed.
        let mut seen = cdx[..28].to_vec();
        let mut i = 28;
        while i + 2 <= cdx.len() {
            let t = u16::from_le_bytes([cdx[i], cdx[i + 1]]);
            let step = if t == 0 {
                2
            } else if t & 0x8000 != 0 {
                6
            } else {
                let n = usize::from(u16::from_le_bytes([cdx[i + 2], cdx[i + 3]]));
                if n == 0xffff {
                    8 + u32::from_le_bytes(cdx[i + 4..i + 8].try_into().unwrap()) as usize
                } else {
                    4 + n
                }
            };
            if t == 0 || t & 0x8000 != 0 || (t != 0x7bd0 && t != 0x7bd1) {
                seen.extend(&cdx[i..i + step]);
            }
            i += step;
        }
        let view = crate::cdx::to_cdxml(&seen).unwrap_or_else(|e| panic!("{xml}: ChemDraw view: {e}"));
        roxmltree::Document::parse(&view).unwrap_or_else(|e| panic!("{xml}: ChemDraw view {view}: {e}"));
    }
}

// ------------------------------------------------- review-12: biopolymers

/// A contracted peptide of one-letter codes (review-12).
fn r12r_peptide(codes: &str) -> Doc {
    let labels: Vec<String> = codes.chars().map(|c| crate::sequence::three_letter(c).unwrap().to_string()).collect();
    crate::biopoly::build(&labels, V::ZERO, &Default::default()).unwrap()
}

/// The residue labels of each chain, with "(ring)" after a cyclic one.
fn r12r_chains(d: &Doc) -> Vec<String> {
    crate::biopoly::chains(d)
        .iter()
        .map(|c| {
            let s: Vec<String> = c.residues.iter().map(|&i| d.atoms[i].e.clone()).collect();
            format!("{}{}", s.join("-"), if c.cyclic { " (ring)" } else { "" })
        })
        .collect()
}

/// The drawing reads as `helm`, and that HELM builds a molecule of the
/// drawing's own formula (so the expanded drawing is that molecule).
fn r12r_reads_as(d: &Doc, helm: &str, what: &str) {
    let got = crate::helm_read::helm_of(d).unwrap_or_else(|e| panic!("{what}: {e}"));
    assert_eq!(got, helm, "{what}");
    let built = crate::helm_build::structure(&got, crate::monomers::global()).unwrap();
    assert_eq!(built.analyze().formula(), d.analyze().formula(), "{what}");
}

/// A residue inserted next to a cross-linked cysteine, before the first
/// residue, or a ring closed after the cross-link was drawn: the new
/// backbone bond comes after the cross-link in the bond list, and the
/// expansion used to put the link on the backbone (an N–N bond, and the
/// HELM could not be read).
#[test]
fn review12_edits_after_a_cross_link_keep_the_backbone() {
    let mut ox = r12r_peptide("CYFQNCPRG");
    let c = crate::biopoly::chains(&ox)[0].clone();
    crate::biopoly::cross_link(&mut ox, c.residues[0], c.residues[5]).unwrap();
    let cases: [(usize, &str); 3] = [
        (1, "PEPTIDE1{C.G.Y.F.Q.N.C.P.R.G}$PEPTIDE1,PEPTIDE1,1:R3-7:R3$$$V2.0"),
        (0, "PEPTIDE1{G.C.Y.F.Q.N.C.P.R.G}$PEPTIDE1,PEPTIDE1,2:R3-7:R3$$$V2.0"),
        (9, "PEPTIDE1{C.Y.F.Q.N.C.P.R.G.G}$PEPTIDE1,PEPTIDE1,1:R3-6:R3$$$V2.0"),
    ];
    for (pos, helm) in cases {
        let mut d = ox.clone();
        let c = crate::biopoly::chains(&d)[0].clone();
        crate::biopoly::insert(&mut d, &c, pos, "Gly").unwrap();
        r12r_reads_as(&d, helm, &format!("insert at {pos}"));
        // No N–N bond in the expanded molecule.
        let x = crate::labels::expanded(&d);
        assert!(!x.bonds.iter().any(|b| x.atoms[b.0].e == "N" && x.atoms[b.1].e == "N"), "insert at {pos}");
    }
    let mut d = ox.clone();
    let c = crate::biopoly::chains(&d)[0].clone();
    crate::biopoly::cyclize(&mut d, &c).unwrap();
    r12r_reads_as(&d, "PEPTIDE1{C.Y.F.Q.N.C.P.R.G}$PEPTIDE1,PEPTIDE1,1:R1-9:R2|PEPTIDE1,PEPTIDE1,1:R3-6:R3$$$V2.0", "cyclized");
    // Expand Residues gives the same molecule, through the editor.
    let mut e = Editor { doc: d.clone(), ..Default::default() };
    e.selection.atoms = vec![crate::biopoly::chains(&d)[0].residues[0]];
    e.bio_expand();
    assert!(e.error.is_none(), "{:?}", e.error);
    assert_eq!(crate::helm_read::helm_of(&e.doc).unwrap(), crate::helm_read::helm_of(&d).unwrap());
}

/// Deleting the first or last residue of a ring opened it (the others
/// kept it closed), and inserting before the first or after the last
/// residue hung the new one off the ring.
#[test]
fn review12_ring_edits_keep_the_ring_closed() {
    let mut ring = r12r_peptide("ACDEFG");
    let c = crate::biopoly::chains(&ring)[0].clone();
    crate::biopoly::cyclize(&mut ring, &c).unwrap();
    let codes = ['A', 'C', 'D', 'E', 'F', 'G'];
    for k in 0..6 {
        let mut d = ring.clone();
        let i = crate::biopoly::chains(&d)[0].residues[k];
        crate::biopoly::delete(&mut d, i).unwrap();
        let left: Vec<String> = codes.iter().enumerate().filter(|x| x.0 != k).map(|x| x.1.to_string()).collect();
        r12r_reads_as(&d, &format!("PEPTIDE1{{{}}}$PEPTIDE1,PEPTIDE1,1:R1-5:R2$$$V2.0", left.join(".")), &format!("delete {k}"));
    }
    for pos in [0, 6] {
        let mut d = ring.clone();
        let c = crate::biopoly::chains(&d)[0].clone();
        crate::biopoly::insert(&mut d, &c, pos, "Trp").unwrap();
        r12r_reads_as(&d, "PEPTIDE1{A.C.D.E.F.G.W}$PEPTIDE1,PEPTIDE1,1:R1-7:R2$$$V2.0", &format!("insert at {pos}"));
    }
    // The Monomer tool: the insertion point on the last residue, a typed
    // code, undo and redo.
    let mut e = Editor { doc: ring.clone(), tool: Tool::Monomer, ..Default::default() };
    let last = *crate::biopoly::chains(&ring)[0].residues.last().unwrap();
    e.bio.cursor.set(Some(last));
    assert!(crate::biopoly::typed(&mut e, 'W'));
    assert!(e.error.is_none(), "{:?}", e.error);
    assert_eq!(r12r_chains(&e.doc), ["Ala-Cys-Asp-Glu-Phe-Gly-Trp (ring)"]);
    let typed = e.doc.cdxml();
    e.history(true);
    assert_eq!(e.doc.cdxml(), ring.cdxml());
    e.history(false);
    assert_eq!(e.doc.cdxml(), typed);
    // Delete with the Monomer tool on the first residue.
    let first = crate::biopoly::chains(&e.doc)[0].residues[0];
    assert!(crate::biopoly::delete_at(&mut e, first));
    assert_eq!(r12r_chains(&e.doc), ["Cys-Asp-Glu-Phe-Gly-Trp (ring)"]);
}

/// A cross-linked cysteine replaced by a monomer without a thiol would keep
/// the link on its backbone: refused, and the drawing is unchanged.
#[test]
fn review12_replacing_a_cross_linked_residue_needs_a_thiol() {
    let mut ox = r12r_peptide("CYFQNCPRG");
    let c = crate::biopoly::chains(&ox)[0].clone();
    crate::biopoly::cross_link(&mut ox, c.residues[0], c.residues[5]).unwrap();
    let mut d = ox.clone();
    let err = crate::biopoly::replace(&mut d, c.residues[5], "Ala").unwrap_err();
    assert!(err.contains("cross-link"), "{err}");
    assert_eq!(d.cdxml(), ox.cdxml());
    // Another thiol residue is fine; so is any residue that is not linked.
    crate::biopoly::replace(&mut d, c.residues[5], "Cys").unwrap();
    crate::biopoly::replace(&mut d, c.residues[1], "Ala").unwrap();
    r12r_reads_as(&d, "PEPTIDE1{C.A.F.Q.N.C.P.R.G}$PEPTIDE1,PEPTIDE1,1:R3-6:R3$$$V2.0", "replaced");
}

/// A drawn D-peptide was written as its L form by Copy As HELM (the only
/// monomer with that skeleton was taken whatever its configuration), and
/// Contract Residues turned it into L residues.
#[test]
fn review12_a_d_peptide_is_never_read_as_its_l_form() {
    let l = crate::helm_build::structure("PEPTIDE1{A.G.C.F}$$$$V2.0", crate::monomers::global()).unwrap();
    let mut d = l.clone();
    for b in &mut d.bonds {
        b.2 = match b.2 {
            4 => 5,
            5 => 4,
            k => k,
        }
    }
    let labels = |x: &Doc| x.stereo().centres.iter().map(|c| c.1).collect::<Vec<_>>();
    assert_eq!(labels(&l), [Some('S'), Some('R'), Some('S')]);
    assert_eq!(labels(&d), [Some('R'), Some('S'), Some('R')]);
    assert_eq!(crate::helm_read::helm_of(&l).unwrap(), "PEPTIDE1{A.G.C.F}$$$$V2.0");
    // R13-3: the built-in library now has the D forms, so the mirror image
    // reads as D residues (before, with L forms only, it was refused).
    assert_eq!(crate::helm_read::helm_of(&d).unwrap(), "PEPTIDE1{[dA].G.[dC].[dF]}$$$$V2.0");
    let mut e = Editor { doc: d.clone(), ..Default::default() };
    e.bio_contract();
    assert!(e.error.is_none(), "{:?}", e.error);
    let c = crate::biopoly::chains(&e.doc);
    let got: Vec<&str> = c[0].residues.iter().map(|&i| e.doc.atoms[i].e.as_str()).collect();
    assert_eq!(got, ["D-Ala", "Gly", "D-Cys", "D-Phe"]);
    // A D form missing from the library is still never taken as L.
    let lib = crate::monomers::Library { monomers: crate::monomers::Library::built_in().monomers.into_iter().filter(|m| m.symbol != "dF").collect(), ..Default::default() };
    let ix = crate::helm_read::Index::new(&lib);
    // (Since verify-16 such a residue is written as an inline-SMILES
    // monomer, which keeps the drawn configuration.)
    match crate::helm_read::recognize(&d, &lib, &ix) {
        Err(_) => {}
        Ok(h) => {
            let h = h.write();
            assert!(h.contains("[*:1]") && !h.contains(".F}"), "{h}");
            let back = crate::helm_build::structure(&h, &lib).unwrap();
            assert_eq!(back.analyze().formula(), d.analyze().formula(), "{h}");
            let mut a = labels(&back);
            let mut b = labels(&d);
            a.sort();
            b.sort();
            assert_eq!(a, b, "{h}: the D configuration is kept");
        }
    }
    // Undefined centres still read (a drawing without wedges).
    let mut flat = l.clone();
    for b in &mut flat.bonds {
        if matches!(b.2, 4 | 5) {
            b.2 = 1
        }
    }
    assert_eq!(crate::helm_read::helm_of(&flat).unwrap(), "PEPTIDE1{A.G.C.F}$$$$V2.0");
}

/// HELM that builds more atoms than a drawing holds (5000, `Doc::validate`)
/// was pasted, saved, and could not be opened again; and an inline monomer
/// whose caps sit on each other silently dropped its neighbours' bond.
#[test]
fn review12_hostile_helm_is_refused_before_it_reaches_the_drawing() {
    let lib = crate::monomers::global();
    for h in ["PEPTIDE1{A'2000'}$$$$", "PEPTIDE1{(A.G)'1000'}$$$$", "PEPTIDE1{C'1000'}$$$$"] {
        let err = crate::helm_build::structure(h, lib).unwrap_err();
        assert!(err.contains("5000"), "{h}: {err}");
        let mut e = Editor::default();
        assert!(e.paste_text(Cmd::PasteHelm, h).is_err());
        assert!(e.doc.atoms.is_empty() && e.undo.is_empty(), "{h}");
    }
    // Every HELM that builds makes a drawing that saves and opens again.
    for h in ["PEPTIDE1{A'700'}$$$$", "PEPTIDE1{C.C}$PEPTIDE1,PEPTIDE1,1:R3-2:R3$$$", "RNA1{R(A)P.R(C)}$$$$"] {
        let d = crate::helm_build::structure(h, lib).unwrap();
        let text = serde_json::to_string(&d).unwrap();
        Doc::parse(&text, "bond").unwrap_or_else(|e| panic!("{h}: {e}"));
        Doc::parse(&d.cdxml(), "cdxml").unwrap_or_else(|e| panic!("{h}: {e}"));
    }
    for h in ["PEPTIDE1{A.[[*:1][*:2]].G}$$$$", "PEPTIDE1{A.[[*:1]C[*:1]].G}$$$$", "PEPTIDE1{A}$PEPTIDE1,PEPTIDE1,1:R1-1:R2$$$", "PEPTIDE1{[[*:1]CÄ[*:2]]}$$$$"] {
        assert!(crate::helm_build::structure(h, lib).is_err(), "{h}");
    }
}

/// Random edits of contracted peptides (insert, delete, replace, cyclise,
/// cross-link, through the editor with undo): whenever the drawing reads
/// as HELM, that HELM builds the drawing's own formula, and undo returns
/// every earlier state.
#[test]
fn review12_random_sequence_edits_read_as_the_molecule_drawn() {
    let rounds = std::env::var("FUZZ_R12_REVIEW").ok().and_then(|v| v.parse().ok()).unwrap_or(150);
    let mut r = Rng(0x5EED_1212);
    let codes: Vec<char> = "ACDEFGHIKLMNPQRSTVWY".chars().collect();
    let mut checked = 0;
    for round in 0..rounds {
        let n = 3 + r.below(8);
        let seq: String = (0..n).map(|_| if r.below(3) == 0 { 'C' } else { codes[r.below(codes.len())] }).collect();
        let mut e = Editor { doc: r12r_peptide(&seq), tool: Tool::Monomer, ..Default::default() };
        let mut states = vec![e.doc.cdxml()];
        for step in 0..6 {
            let before = e.doc.cdxml();
            let Some(c) = crate::biopoly::chains(&e.doc).first().cloned() else { break };
            let pick = c.residues[r.below(c.len())];
            match r.below(6) {
                0 => {
                    e.bio.cursor.set(Some(pick));
                    crate::biopoly::typed(&mut e, codes[r.below(codes.len())]);
                }
                1 => {
                    crate::biopoly::delete_at(&mut e, pick);
                }
                2 => {
                    let mut d = e.doc.clone();
                    let l = crate::sequence::three_letter(codes[r.below(codes.len())]).unwrap();
                    if crate::biopoly::replace(&mut d, pick, l).is_ok() {
                        e.change(d)
                    }
                }
                3 => {
                    e.selection.atoms = vec![pick];
                    e.bio_cyclize();
                }
                _ => {
                    let cys: Vec<usize> = c.residues.iter().copied().filter(|&i| e.doc.atoms[i].e == "Cys").collect();
                    if cys.len() >= 2 {
                        let (a, b) = (cys[r.below(cys.len())], cys[r.below(cys.len())]);
                        e.selection.atoms = vec![a, b];
                        e.bio_cross_link();
                    }
                }
            }
            e.error = None;
            if e.doc.cdxml() != before {
                states.push(e.doc.cdxml());
            }
            if let Ok(h) = crate::helm_read::helm_of(&e.doc) {
                let built = crate::helm_build::structure(&h, crate::monomers::global()).unwrap_or_else(|err| panic!("round {round} step {step}: {h}: {err}"));
                assert_eq!(built.analyze().formula(), e.doc.analyze().formula(), "round {round} step {step} {seq}: {h} {:?}", r12r_chains(&e.doc));
                checked += 1;
            } else {
                // Only a chain the HELM reader cannot express: a two-residue ring.
                let cs = crate::biopoly::chains(&e.doc);
                assert!(cs.iter().any(|c| c.len() < 3) || cs.is_empty(), "round {round} step {step} {seq}: {:?}", r12r_chains(&e.doc));
            }
        }
        for s in states.iter().rev().skip(1) {
            e.history(true);
            assert_eq!(&e.doc.cdxml(), s, "round {round}: undo");
        }
    }
    assert!(checked > rounds, "{checked}");
}

/// Template export kept only atoms, text, shapes and arrows: a template's
/// enhanced stereo flags, ring fills and own groups were dropped, and a
/// gel, TLC plate or table was left out without a word.
#[test]
fn review12_template_export_keeps_or_refuses_every_object() {
    let mut t = Doc::from_smiles("C[C@H](N)C(=O)O").unwrap();
    let centre = t.stereo().centres[0].0;
    t.stereo_flags.push(crate::enhanced::StereoFlag { kind: crate::enhanced::FlagKind::Racemic, atom: centre, offset: vec2(8., 8.) });
    t.groups.push(crate::groups::Group { atoms: vec![0, 1, 2], notes: vec![], figures: vec![], arrows: vec![], parent: None, integral: false, keep: 0 });
    let mut ring = Doc::from_smiles("c1ccccc1").unwrap();
    ring.ring_fills.push(crate::colors::RingFill { atoms: (0..6).collect(), rgb: [255, 0, 0] });
    let list = vec![("flagged".to_string(), t.clone()), ("filled".to_string(), ring.clone())];
    let (bytes, n) = crate::item_export::set_ctp(&list).unwrap();
    assert_eq!(n, 2);
    let back = crate::migrate::templates("x", &bytes).unwrap();
    assert_eq!(back.len(), 2);
    assert_eq!(back[0].1.stereo_flags.len(), 1, "stereo flag");
    assert_eq!(back[0].1.stereo_flags[0].kind, crate::enhanced::FlagKind::Racemic);
    assert_eq!(back[1].1.ring_fills.len(), 1, "ring fill");
    // Objects a template page cannot hold are refused by name.
    let mut gel = Doc::from_smiles("CC").unwrap();
    gel.gels.push(crate::gel::Gel::new(vec2(0., 0.), 2));
    let mut with_gel = list.clone();
    with_gel.push(("Gel and ethane".into(), gel));
    let err = crate::item_export::set_ctp(&with_gel).unwrap_err();
    assert!(err.contains("Gel and ethane"), "{err}");
}

/// ChemDraw-written CDX on this machine (templates, style sheets, help
/// pages, and the Samples saved as CDX when present), truncated, cut,
/// duplicated and overwritten: the reader never panics, and whatever reads
/// saves and opens again as CDXML and CDX. Skipped without ChemDraw.
#[test]
fn review12_damaged_chemdraw_written_cdx_never_panics() {
    let files = crate::tests_r12_c1::corpus();
    let rounds = std::env::var("FUZZ_R12_REVIEW").ok().and_then(|v| v.parse().ok()).unwrap_or(2);
    let mut r = Rng(0xCD_1212);
    for f in &files {
        let base = std::fs::read(f).unwrap();
        if base.len() < 64 {
            continue;
        }
        for round in 0..rounds {
            let mut b = base.clone();
            let n = b.len();
            match r.below(5) {
                0 => b.truncate(22 + r.below(n - 21)),
                1 => {
                    for _ in 0..1 + r.below(8) {
                        let i = 22 + r.below(n - 22);
                        b[i] = r.next() as u8
                    }
                }
                2 => {
                    let i = 22 + r.below(n - 24);
                    let v = [0u16, 1, 2, 0x7fff, 0x8000, 0xfffe, 0xffff][r.below(7)].to_le_bytes();
                    b[i] = v[0];
                    b[i + 1] = v[1];
                }
                3 => {
                    let i = 22 + r.below(n - 22);
                    let e = (i + 1 + r.below(64)).min(n);
                    b.drain(i..e);
                }
                _ => {
                    let i = 22 + r.below(n - 22);
                    let e = (i + 1 + r.below(256)).min(n);
                    let piece = b[i..e].to_vec();
                    let at = 22 + r.below(b.len() - 22);
                    b.splice(at..at, piece);
                }
            }
            let what = format!("{} round {round}", f.display());
            let _ = crate::cdx::unknown_tags(&b);
            let _ = crate::cdx::unread_note(&b);
            let _ = crate::cdx::to_cdxml(&b);
            let _ = crate::migrate::templates_report("x", &b);
            if let Ok(d) = Doc::from_cdx(&b) {
                Doc::parse(&d.cdxml(), "cdxml").unwrap_or_else(|e| panic!("{what}: CDXML: {e}"));
                Doc::from_cdx(&d.to_cdx().unwrap_or_else(|e| panic!("{what}: {e}"))).unwrap_or_else(|e| panic!("{what}: CDX: {e}"));
            }
        }
    }
}

/// With the termini hidden, a chain's ends are still H and OH: the end
/// residues' bonds took the wrong attachment point, so the molecule came
/// out with an N–N bond, one amide too few and an extra oxygen.
#[test]
fn review12_a_sequence_without_drawn_termini_is_the_same_molecule() {
    for codes in ["AG", "LSL", "ACDEFG"] {
        let with = r12r_peptide(codes);
        let (f, m) = (with.analyze().formula(), with.analyze().mass);
        let labels: Vec<String> = codes.chars().map(|c| crate::sequence::three_letter(c).unwrap().to_string()).collect();
        let hidden = crate::biopoly::build(&labels, V::ZERO, &crate::biopoly::BioDisplay { termini: false, ..Default::default() }).unwrap();
        assert_eq!(hidden.analyze().formula(), f, "{codes}");
        assert!((hidden.analyze().mass - m).abs() < 0.01, "{codes}");
        let x = crate::labels::expanded(&hidden);
        assert!(!x.bonds.iter().any(|b| x.atoms[b.0].e == "N" && x.atoms[b.1].e == "N"), "{codes}: N–N");
        let helm: String = format!("PEPTIDE1{{{}}}$$$$V2.0", codes.chars().map(String::from).collect::<Vec<_>>().join("."));
        r12r_reads_as(&hidden, &helm, codes);
        // Structure ▸ Biopolymer ▸ Show Termini off and on again.
        let mut e = Editor { doc: with.clone(), ..Default::default() };
        e.bio_toggle(crate::biopoly::Setting::Termini);
        assert_eq!(e.doc.analyze().formula(), f, "{codes}: termini off");
        r12r_reads_as(&e.doc, &helm, &format!("{codes}: termini off"));
        e.bio_toggle(crate::biopoly::Setting::Termini);
        assert_eq!(e.doc.analyze().formula(), f, "{codes}: termini on again");
    }
}

/// Closing a ring over a cross-link replaced that bond, so the drawing
/// silently lost the disulfide; and a second cross-link on one residue
/// would end on the sulfur the first one uses.
#[test]
fn review12_a_cross_link_is_never_replaced_or_doubled() {
    let mut ox = r12r_peptide("CYFQNC");
    let c = crate::biopoly::chains(&ox)[0].clone();
    crate::biopoly::cross_link(&mut ox, c.residues[0], c.residues[5]).unwrap();
    let before = ox.cdxml();
    let mut d = ox.clone();
    let c = crate::biopoly::chains(&d)[0].clone();
    let err = crate::biopoly::cyclize(&mut d, &c).unwrap_err();
    assert!(err.contains("already linked"), "{err}");
    assert_eq!(d.cdxml(), before);
    // A second cross-link on a residue that has one is refused.
    let mut d = ox.clone();
    let c = crate::biopoly::chains(&d)[0].clone();
    let err = crate::biopoly::cross_link(&mut d, c.residues[0], c.residues[2]).unwrap_err();
    assert!(err.contains("already has a cross-link"), "{err}");
    assert_eq!(d.cdxml(), before);
    // The one disulfide is still there, in the drawing and in both files.
    r12r_reads_as(&ox, "PEPTIDE1{C.Y.F.Q.N.C}$PEPTIDE1,PEPTIDE1,1:R3-6:R3$$$V2.0", "cross-linked ends");
    for back in [Doc::parse(&ox.cdxml(), "cdxml").unwrap(), Doc::from_cdx(&ox.to_cdx().unwrap()).unwrap()] {
        assert_eq!(back.analyze().formula(), ox.analyze().formula());
        assert_eq!(crate::helm_read::helm_of(&back).unwrap(), crate::helm_read::helm_of(&ox).unwrap());
    }
}

/// R13-3: library residues (D forms, Aib, Nle), Switch Amino Acid Stereo,
/// the one-letter style, Replace Current Monomer, Expand and Contract
/// through the monomers, and HELM paste as residues, in random order. Each
/// step leaves a valid drawing that saves and reads back with the same
/// formula and the same HELM; a pasted HELM is the same molecule as its
/// full build; hostile one-letter node text never breaks reading.
#[test]
fn r13_library_residue_edits_never_panic() {
    let rounds: usize = std::env::var("FUZZ_R13_3").ok().and_then(|v| v.parse().ok()).unwrap_or(150);
    let mut r = Rng(0x05ee_dd1a);
    const LABELS: &[&str] = &["Ala", "D-Ala", "Cys", "D-Cys", "Gly", "Aib", "Nle", "Ser", "D-Ser", "Lys", "D-Pro", "Trp"];
    const SYMBOLS: &[&str] = &["A", "[dA]", "C", "[dC]", "G", "[Aib]", "[Nle]", "S", "[dS]", "K", "[dP]", "W", "[Nope]"];
    for round in 0..rounds {
        // A HELM paste: residues when it reads as residues, the same
        // molecule as the full build.
        let n = 1 + r.below(6);
        let ids: Vec<&str> = (0..n).map(|_| SYMBOLS[r.below(SYMBOLS.len())]).collect();
        let mut helm = format!("PEPTIDE1{{{}}}$", ids.join("."));
        if n >= 3 && r.below(3) == 0 {
            helm += &format!("PEPTIDE1,PEPTIDE1,1:R1-{n}:R2");
        }
        helm += "$$$V2.0";
        let mut e = Editor::default();
        match e.paste_text(Cmd::PasteHelm, &helm) {
            Ok(()) => {
                let full = crate::helm_build::structure(&helm, crate::monomers::global()).unwrap();
                assert_eq!(e.doc.analyze().formula(), full.analyze().formula(), "{helm}");
                assert_eq!(e.copy_as_text(Cmd::CopyHelm).unwrap(), helm, "{helm}");
            }
            Err(_) => assert!(e.doc.atoms.is_empty() && e.undo.is_empty(), "{helm}"),
        }
        // Random editing of a chain of library residues.
        let n = 1 + r.below(7);
        let labels: Vec<String> = (0..n).map(|_| LABELS[r.below(LABELS.len())].to_string()).collect();
        let Ok(d) = crate::biopoly::build(&labels, vec2(0., 0.), &Default::default()) else { continue };
        let mut e = Editor { doc: d, ..Default::default() };
        let what = format!("round {round}: {labels:?}");
        for step in 0..1 + r.below(6) {
            let chains = crate::biopoly::chains(&e.doc);
            let Some(c) = chains.first().cloned() else { break };
            let pick = c.residues[r.below(c.len())];
            e.selection = Default::default();
            if r.below(2) == 0 {
                e.selection.atoms = vec![pick];
            }
            let before = e.doc.analyze().formula();
            match r.below(7) {
                6 => {
                    // A C-terminal amide (review R13: it hid the D residues
                    // from Copy As HELM).
                    if let Some(t) = c.c_term {
                        e.doc.atoms[t].e = "NH2".into()
                    }
                }
                0 => {
                    e.exec(Cmd::BioSwitchStereo, &Context::default());
                    // L and D have the same formula.
                    assert_eq!(e.doc.analyze().formula(), before, "{what} step {step}: switch");
                }
                1 => {
                    e.exec(Cmd::BioToggleStyle, &Context::default());
                    assert_eq!(e.doc.analyze().formula(), before, "{what} step {step}: style");
                }
                2 => {
                    e.bio.set = 0;
                    e.bio.monomer = ["dA", "Aib", "Nle", "C", "dK", "G"][r.below(6)].into();
                    e.selection.atoms = vec![pick];
                    e.exec(Cmd::BioReplaceMonomer, &Context::default());
                }
                3 => {
                    let other = c.residues[r.below(c.len())];
                    let _ = crate::biopoly::cross_link(&mut e.doc, pick, other);
                }
                4 => {
                    let _ = crate::biopoly::cyclize(&mut e.doc, &c);
                }
                _ => {
                    let pos = r.below(c.len() + 1);
                    let _ = crate::biopoly::insert(&mut e.doc, &c, pos, LABELS[r.below(LABELS.len())]);
                }
            }
            e.error = None;
            let d = e.doc.clone().validate().unwrap_or_else(|err| panic!("{what} step {step}: {err}"));
            let f = d.analyze().formula();
            let helm = crate::biopoly::helm_of(&d);
            // Every D residue is a D monomer in the HELM.
            if let Ok(h) = &helm {
                let ds = d.atoms.iter().filter(|a| a.e.starts_with("D-")).count();
                assert_eq!(h.matches("[d").count(), ds, "{what} step {step}: {h}");
            }
            // Saved and read back: the same chemistry and the same HELM.
            for (how, back) in [
                ("cdxml", Doc::parse(&d.cdxml(), "cdxml").unwrap_or_else(|err| panic!("{what} step {step}: {err}"))),
                ("cdx", Doc::from_cdx(&d.to_cdx().unwrap()).unwrap_or_else(|err| panic!("{what} step {step}: {err}"))),
            ] {
                assert_eq!(back.analyze().formula(), f, "{what} step {step}: {how}");
                // The style is each residue's own since R16-3 (fixtures 41f,
                // 41g: ChemDraw keeps it per monomer node), so what each
                // residue of a sequence shows comes back, not one document
                // style (the document's default is the style most nodes
                // show).
                let shows = |x: &Doc| -> Vec<Vec<Option<String>>> {
                    crate::biopoly::chains(x).iter().filter(|c| c.len() > 1).map(|c| c.residues.iter().map(|&i| crate::residue_lib::shown(x, i)).collect()).collect()
                };
                assert_eq!(shows(&back), shows(&d), "{what} step {step}: {how}");
                if let Ok(h) = &helm {
                    assert_eq!(crate::biopoly::helm_of(&back).as_ref(), Ok(h), "{what} step {step}: {how}");
                }
            }
            // Expand through the monomers and contract again: same formula
            // and HELM.
            let mut full = d.clone();
            let Some(c) = crate::biopoly::chains(&full).first().cloned() else { break };
            if crate::biopoly::expand(&mut full, &c).is_ok() && !crate::labels::has_custom(&full) {
                assert!(full.clone().validate().is_ok(), "{what} step {step}: expanded");
                assert_eq!(full.analyze().formula(), f, "{what} step {step}: expanded");
                if let Ok(h) = &helm {
                    assert_eq!(crate::biopoly::helm_of(&full).as_ref(), Ok(h), "{what} step {step}: expanded");
                    let mut again = full.clone();
                    if crate::biopoly::contract(&mut again, &[]).is_ok() {
                        assert_eq!(again.analyze().formula(), f, "{what} step {step}: contracted");
                    }
                }
            }
        }
    }
    // One-letter node text in hostile places: a peptide node whose text is
    // any character, in a fragment of any SequenceType.
    let d = crate::biopoly::build(&["Ala".to_string(), "Gly".to_string()], vec2(0., 0.), &Default::default()).unwrap();
    let mut e = Editor { doc: d, ..Default::default() };
    e.exec(Cmd::BioToggleStyle, &Context::default());
    let xml = e.doc.cdxml();
    for text in ["A", "a", "X", "x", "B", "1", "", "Ä", "<", "D-", "D-Xyz"] {
        for ty in ["Peptide1", "Peptide3", "DNA", "Bogus"] {
            let t = xml.replace(">A</s>", &format!(">{}</s>", crate::files::escape(text))).replace("Peptide1", ty);
            if let Ok(back) = Doc::parse(&t, "cdxml") {
                let _ = back.analyze();
                let _ = back.cdxml();
                let _ = crate::biopoly::helm_of(&back);
            }
        }
    }
}

/// R13-5 fuzz: random bridges between random attachment points of random
/// peptides, plus the strands and links Contract Residues now draws.
/// Whatever the dialog allows must leave a drawing that is still the
/// molecule it reads as, survives both file formats, and never panics.
#[test]
fn review13_random_attachment_links_stay_the_molecule_drawn() {
    use crate::biopoly;
    let rounds = std::env::var("FUZZ_R13_5").ok().and_then(|v| v.parse().ok()).unwrap_or(120);
    let mut r = Rng(0x5EED_1305);
    let codes: Vec<char> = "ACDEFGHIKLMNPQRSTVWY".chars().collect();
    let mut made = 0;
    for round in 0..rounds {
        let n = 2 + r.below(7);
        // Residues with a side chain to link are over-represented, so most
        // rounds have something the dialog can offer.
        let side: Vec<char> = "CDEKRSTY".chars().collect();
        let seq: String = (0..n).map(|_| if r.below(3) == 0 { codes[r.below(codes.len())] } else { side[r.below(side.len())] }).collect();
        let mut d = r12r_peptide(&seq);
        for _ in 0..1 + r.below(3) {
            let Some(c) = biopoly::chains(&d).first().cloned() else { break };
            let i = r.below(c.len());
            let j = (i + 1 + r.below(c.len().max(2) - 1)) % c.len();
            let (a, b) = (c.residues[i], c.residues[j]);
            // Half the links are the pair the dialog proposes, half are any
            // pair at all (most of those are refused).
            let (ra, rb) = match biopoly::suggest_points(&d, a, b).filter(|_| r.below(2) == 0) {
                Some(p) => p,
                None => ((1 + r.below(3)) as u8, (1 + r.below(3)) as u8),
            };
            let before = d.clone();
            let name = biopoly::bridge_name(&d, a, ra, b, rb);
            match biopoly::cross_link_at(&mut d, a, ra, b, rb) {
                Err(_) => {
                    // A refused link leaves the drawing as it was.
                    assert_eq!(d.cdxml(), before.cdxml(), "round {round} {seq}: {a}:R{ra}-{b}:R{rb}");
                    continue;
                }
                Ok(()) => made += 1,
            }
            assert!(!name.is_empty());
            // The expanded drawing is one molecule with no N–N or O–O bond
            // where the bridge was drawn, and every point is used once.
            let x = crate::labels::expanded(&d);
            assert!(x.analyze().counts.contains_key("C"), "round {round} {seq}");
            for (k, _) in x.bonds.iter().enumerate().filter(|(_, b)| x.atoms[b.0].e == x.atoms[b.1].e) {
                let crate::model::Bond(p, q, _) = x.bonds[k];
                assert!(
                    !matches!(x.atoms[p].e.as_str(), "N" | "O") || x.atoms[p].e != x.atoms[q].e,
                    "round {round} {seq}: {}–{} bond after a {name}: {:?}",
                    x.atoms[p].e,
                    x.atoms[q].e,
                    r12r_chains(&d)
                );
            }
            // Both file formats keep the bridge and its points.
            for back in [Doc::parse(&d.cdxml(), "cdxml").unwrap(), Doc::from_cdx(&d.to_cdx().unwrap()).unwrap()] {
                assert_eq!(back.analyze().formula(), d.analyze().formula(), "round {round} {seq}");
                assert_eq!(crate::labels::expanded(&back).analyze().formula(), crate::labels::expanded(&d).analyze().formula(), "round {round} {seq}");
            }
            // When the drawing reads as HELM, that HELM is the same molecule
            // and Contract Residues draws it again.
            if let Ok(h) = crate::helm_read::helm_of(&d) {
                let built = crate::helm_build::structure(&h, crate::monomers::global()).unwrap_or_else(|e| panic!("round {round} {seq}: {h}: {e}"));
                assert_eq!(built.analyze().formula(), crate::labels::expanded(&d).analyze().formula(), "round {round} {seq}: {h}");
                let mut again = built.clone();
                if biopoly::contract(&mut again, &[]).is_ok() {
                    assert_eq!(crate::labels::expanded(&again).analyze().formula(), built.analyze().formula(), "round {round} {seq}: {h} contracted");
                }
            }
        }
    }
    assert!(made > rounds / 8, "{made} links made");
}

/// R13-5 fuzz: damaged attachment-point attributes and strands are read
/// without panicking, and a contract of random nucleotide HELM either
/// refuses or keeps the molecule.
#[test]
fn review13_damaged_attachment_attributes_and_strands_are_harmless() {
    use crate::biopoly;
    let mut r = Rng(0x5EED_1306);
    let mut d = r12r_peptide("KAAE");
    let c = biopoly::chains(&d)[0].clone();
    // Side chain to tail, so the attachment points are written out.
    biopoly::cross_link_at(&mut d, c.residues[0], 3, c.residues[3], 2).unwrap();
    // R14-2: written as connection points and BondOrdering; the private
    // form of older files is put back here to damage it too.
    let xml = d.cdxml();
    assert!(xml.contains("BondOrdering=") && !xml.contains("BondpaperBridgePoints"), "{xml}");
    let at = xml.find(r#"Connectivity="Bridged""#).unwrap();
    let mut old = xml.clone();
    old.insert_str(at, r#"BondpaperBridgePoints="3,2" "#);
    for value in ["", "3", "3,3,3", "0,3", "9,9", "x,y", "-1,2", "3;2", "2,2", "１,３"] {
        let text = old.replace(r#"BondpaperBridgePoints="3,2""#, &format!(r#"BondpaperBridgePoints="{value}""#));
        let back = Doc::parse(&text, "cdxml");
        if let Ok(back) = back {
            let _ = crate::labels::expanded(&back).analyze().formula();
            let _ = crate::helm_read::helm_of(&back);
        }
    }
    // Random nucleotide HELM: contract either refuses with a message or
    // draws the same molecule.
    let parts = ["[dR]", "R", "P", "(A)", "(C)", "(G)", "(T)", "(U)", "[mR]"];
    for round in 0..200 {
        let n = 1 + r.below(6);
        let body: String = (0..n).map(|_| parts[r.below(parts.len())]).collect::<Vec<_>>().join(if r.below(2) == 0 { "." } else { "" });
        let helm = format!("RNA1{{{body}}}$$$$V2.0");
        let Ok(built) = crate::helm_build::structure(&helm, crate::monomers::global()) else { continue };
        let mut seq = built.clone();
        match biopoly::contract(&mut seq, &[]) {
            Ok(()) => assert_eq!(crate::labels::expanded(&seq).analyze().formula(), built.analyze().formula(), "round {round}: {helm}"),
            Err(e) => assert!(!e.is_empty(), "round {round}: {helm}"),
        }
    }
}

/// R13-8: damaged 2D JCAMP-DX files, damaged 2D spectrum pictures and
/// extreme spectrum edits never panic, and what is read is valid.
#[test]
fn r13_8_damaged_2d_spectra_and_edits_never_panic() {
    let mut r = Rng(0x13_08);
    let good = crate::tests_r13_8::jcamp_2d(10, 16);
    for _ in 0..300 {
        let mut t: Vec<char> = good.chars().collect();
        for _ in 0..1 + r.below(6) {
            let k = r.below(t.len());
            match r.below(4) {
                0 => t[k] = ['#', '=', ',', '-', '9', 'e', ' ', '\n', 'A', '@'][r.below(10)],
                1 => {
                    t.remove(k);
                }
                2 => t.insert(k, ['#', '=', '\n', '0'][r.below(4)]),
                _ => t.truncate(k),
            }
        }
        let text: String = t.into_iter().collect();
        if let Ok(d) = crate::spectrum::doc_from_jcamp(&text) {
            assert!(d.figures.iter().all(|f| f.valid()), "a valid figure");
        }
    }
    // A picture whose private data is damaged is read as a picture.
    let d = crate::spectrum::doc_from_jcamp(&good).unwrap();
    let xml = d.cdxml();
    for bad in ["{}", "{\"spectrum\":{\"matrix\":{\"rows\":5000,\"cols\":2,\"q\":\"AAAA\"}},\"rgb\":[0,0,0],\"width\":1}", "not json"] {
        let start = xml.find(crate::spectrum2d::ATTR).unwrap() + crate::spectrum2d::ATTR.len() + 2;
        let end = start + xml[start..].find('"').unwrap();
        let damaged = format!("{}{}{}", &xml[..start], crate::files::escape(bad), &xml[end..]);
        let back = Doc::parse(&damaged, "cdxml").unwrap();
        assert!(back.figures.iter().all(|f| f.spectrum.as_deref().is_none_or(|s| s.matrix.is_none())));
        assert_eq!(back.figures.len(), 1, "kept as a picture");
    }
    // Extreme edits of tiny and odd spectra.
    use crate::spectrum_edit as se;
    for n in [1usize, 2, 3, 4, 7] {
        let mut s = crate::spectrum::Spectrum { ys: (0..n).map(|i| [0., f64::NAN, 1e300, -3., 2.][i % 5]).collect(), ..Default::default() };
        s.full_view();
        for order in [0, 3, 6, 9] {
            let mut t = s.clone();
            let _ = se::correct_polynomial(&mut t, order);
        }
        let mut t = s.clone();
        let _ = se::smooth(&mut t, 0);
        let _ = se::smooth(&mut t, 999);
        let _ = se::flatten(&mut t, f64::NEG_INFINITY, 5.);
        let _ = se::flatten(&mut t, 0., 1.);
        let _ = se::crop(&mut t, 0., 0.);
        let _ = se::auto_points(&t, 100);
        t.baseline = vec![0.5, 0.5, f64::MAX];
        let _ = se::correct_points(&mut t);
        let _ = se::set_point(&mut t, 0., f64::NAN);
        let _ = se::delete_point(&mut t, 0.);
    }
}

/// R13-4 fuzz: random residue-menu actions, Biopolymer Display settings
/// (document and per sequence), line breaks and merges on random peptides.
/// Whatever runs keeps the molecule drawn (only termini change the formula,
/// and only by showing or hiding them), survives CDXML, CDX and .bond with
/// the same settings, and never panics. Damaged sequence-setting attributes
/// are read harmlessly.
#[test]
fn r13_4_residue_menu_and_display_settings_never_panic() {
    use crate::bio_display::{self, BioAct, Field, TerminiStyle};
    let rounds: usize = std::env::var("FUZZ_R13_4").ok().and_then(|v| v.parse().ok()).unwrap_or(120);
    let mut r = Rng(0x13_4b10);
    const LABELS: &[&str] = &["Ala", "Asp", "Glu", "Cys", "Gly", "Lys", "Ser", "D-Ala", "Aib", "Trp"];
    const FIELDS: [Field; 6] = [Field::BlockNumbers, Field::ResidueIds, Field::Termini, Field::Bonds, Field::Unlinked, Field::Linear];
    let ctx = Context::default();
    for round in 0..rounds {
        let n = 1 + r.below(14);
        let labels: Vec<String> = (0..n).map(|_| LABELS[r.below(LABELS.len())].to_string()).collect();
        let Ok(mut d) = crate::biopoly::build(&labels, vec2(0., 0.), &Default::default()) else { continue };
        if n >= 3 && r.below(4) == 0 {
            let c = crate::biopoly::chains(&d)[0].clone();
            let _ = crate::biopoly::cyclize(&mut d, &c);
        }
        let mut e = Editor { doc: d, ..Default::default() };
        let what = format!("round {round}: {labels:?}");
        for step in 0..1 + r.below(8) {
            let chains = crate::biopoly::chains(&e.doc);
            let Some(c) = chains.first().cloned() else { break };
            let pick = c.residues[r.below(c.len())];
            e.selection = Default::default();
            if r.below(3) > 0 {
                e.selection.atoms = vec![pick];
            }
            let residues = |d: &Doc| crate::biopoly::chains(d).iter().map(|c| c.len()).sum::<usize>();
            let before = residues(&e.doc);
            match r.below(9) {
                0 => e.bio_act(BioAct::Toggle(pick, FIELDS[r.below(FIELDS.len())])),
                1 => e.bio_act(BioAct::CleanUp(pick)),
                2 => e.bio_act(BioAct::SelectBackbone(pick)),
                3 => e.bio_act(BioAct::LineBreak(pick)),
                4 => {
                    // Something drawn on a residue, then merged.
                    let p = e.doc.atoms[pick].p + vec2(0., 30.);
                    let x = e.doc.add(p, ["N", "C", "O", "S"][r.below(4)]);
                    e.doc.link(pick, x, 1);
                    e.bio_act(BioAct::Merge(pick));
                    if e.error.is_some() {
                        // Refused: the atom stays as drawn; take it away.
                        e.doc.remove(vec![x]);
                    }
                }
                5 => {
                    e.exec(Cmd::BioLineBreak, &ctx);
                }
                6 | 7 => {
                    // Random settings, for the document or this sequence.
                    let mut b = crate::bio_display::of_chain(&e.doc, &c);
                    b.wrap = 1 + r.below(30) as u8;
                    b.block_count = 1 + r.below(12) as u8;
                    b.number_blocks = r.below(2) == 0;
                    b.ids = r.below(2) == 0;
                    b.termini = r.below(2) == 0;
                    b.bonds = r.below(2) == 0;
                    b.zigzag = r.below(2) == 0;
                    b.termini_style = if r.below(2) == 0 { TerminiStyle::AmineCarboxyl } else { TerminiStyle::HydrogenHydroxyl };
                    b.linear = r.below(3) == 0;
                    if r.below(2) == 0 {
                        e.selection.atoms = vec![pick];
                        let mut v = crate::objsettings::values(&e.doc, &e.selection);
                        v.bio = Some(b);
                        e.object_settings_ok(&v);
                    } else {
                        b.linear = false;
                        crate::docsettings::draft_bio(&ctx, &e.doc, b);
                        if let Some(d) = crate::docsettings::dialog_apply(&ctx, &e.doc) {
                            e.change(d)
                        }
                    }
                }
                _ => {
                    e.exec(Cmd::BioShowBonds, &ctx);
                }
            }
            e.error = None;
            // Merges may change a residue, never the count.
            assert_eq!(residues(&e.doc), before, "{what} step {step}");
            let d = e.doc.clone().validate().unwrap_or_else(|err| panic!("{what} step {step}: {err}"));
            let _ = d.svg(true);
            let f = d.analyze().formula();
            let helm = crate::biopoly::helm_of(&d);
            let shown = |x: &Doc| -> Vec<(usize, crate::biopoly::BioDisplay, Vec<bool>)> {
                crate::biopoly::chains(x)
                    .iter()
                    .map(|c| (c.len(), crate::bio_display::of_chain(x, c), c.residues.iter().map(|&i| bio_display::line_break(x, i)).collect()))
                    .collect()
            };
            for (how, back) in [
                ("cdxml", Doc::parse(&d.cdxml(), "cdxml").unwrap_or_else(|err| panic!("{what} step {step}: {err}"))),
                ("cdx", Doc::from_cdx(&d.to_cdx().unwrap()).unwrap_or_else(|err| panic!("{what} step {step}: {err}"))),
                ("bond", Doc::parse(&serde_json::to_string(&d).unwrap(), "bond").unwrap_or_else(|err| panic!("{what} step {step}: {err}"))),
            ] {
                assert_eq!(back.analyze().formula(), f, "{what} step {step}: {how}");
                if let Ok(h) = &helm {
                    assert_eq!(crate::biopoly::helm_of(&back).as_ref(), Ok(h), "{what} step {step}: {how}");
                }
                // One residue makes no sequence fragment: its own settings
                // are not kept there.
                if crate::biopoly::chains(&d).iter().all(|c| c.len() > 1) {
                    let mut a = shown(&d);
                    let mut z = shown(&back);
                    let rings = |x: &Doc| crate::biopoly::chains(x).iter().map(|c| c.cyclic).collect::<Vec<_>>();
                    let (ra, rz) = (rings(&d), rings(&back));
                    // The amino-acid style is the document's.
                    for (x, &ring) in a.iter_mut().zip(&ra).chain(z.iter_mut().zip(&rz)) {
                        x.1.one_letter = false;
                        x.1.blocks = x.1.blocks || x.1.number_blocks;
                        x.1.number_blocks = x.1.blocks;
                        // R14-2: CDXML and CDX keep a line break as the
                        // layout, as the reference program does, so a break
                        // that changes nothing there (under Linear Peptide,
                        // where the row wraps anyway, after the last
                        // residue) is not kept.
                        if how != "bond" {
                            let wrap = x.1.wrap.max(1) as usize;
                            let mut col = 0;
                            let n = x.2.len();
                            for k in 0..n {
                                col += 1;
                                let shows = !x.1.linear && k + 1 < n && col < wrap;
                                if x.2[k] && shows || col >= wrap {
                                    col = 0
                                }
                                if !shows {
                                    x.2[k] = false
                                }
                            }
                            // Linear Peptide that lays the chain out as the
                            // plain rows do is not seen either.
                            if x.1.linear && !ring && !x.1.zigzag && x.0 <= wrap {
                                x.1.linear = false
                            }
                        }
                    }
                    assert_eq!(a, z, "{what} step {step}: {how}");
                }
            }
        }
    }
    // Damaged sequence settings on the root, a fragment and a node.
    let d = crate::biopoly::build(&["Ala".into(), "Gly".into(), "Ser".into()], vec2(0., 0.), &Default::default()).unwrap();
    let mut e = Editor { doc: d, ..Default::default() };
    e.bio_act(BioAct::Toggle(crate::biopoly::chains(&e.doc)[0].residues[0], Field::Linear));
    e.selection.atoms = vec![crate::biopoly::chains(&e.doc)[0].residues[0]];
    e.exec(Cmd::BioLineBreak, &ctx);
    let xml = e.doc.cdxml();
    for (k, v) in [
        ("ResidueWrapCount", "0"),
        ("ResidueWrapCount", "999"),
        ("ResidueWrapCount", "-4"),
        ("ResidueBlockCount", "abc"),
        ("AminoAcidTermini", "Bogus"),
        ("AminoAcidTermini", ""),
        ("ShowSequenceBonds", "maybe"),
        ("NumberResidueBlocks", "1"),
        ("BondpaperLinearPeptide", "no"),
        ("BondpaperLineBreak", "&#0;"),
    ] {
        // Every value of attribute k becomes v.
        let mut t = String::new();
        let mut rest = xml.as_str();
        let key = format!(r#"{k}=""#);
        while let Some(at) = rest.find(&key) {
            t += &rest[..at + key.len()];
            t += v;
            rest = &rest[at + key.len()..];
            rest = &rest[rest.find('"').unwrap_or(0)..];
        }
        t += rest;
        assert!(t != xml || !xml.contains(&key), "{k}");
        if let Ok(back) = Doc::parse(&t, "cdxml") {
            assert!(back.clone().validate().is_ok(), "{k}={v}");
            let _ = back.svg(true);
            let _ = back.cdxml();
            let _ = back.to_cdx();
            for c in crate::biopoly::chains(&back) {
                let mut b = Editor { doc: back.clone(), ..Default::default() };
                b.bio_act(BioAct::CleanUp(c.residues[0]));
            }
        }
    }
}

/// R13-7: random edits in the Biomolecule Editor's three views never
/// panic and keep the views in sync (a view without an error shows the
/// draft; the HELM view is the draft's text, the sequence text reads back
/// as the draft, the residue list lists it); Apply gives the molecule
/// Paste Special ▸ HELM gives for that text and one Undo restores the
/// drawing exactly; an edit with an error leaves the draft and the
/// drawing alone.
#[test]
fn r13_7_biomolecule_editor_edits_never_panic() {
    use crate::bio_editor::{self as be, View};
    let rounds: usize = std::env::var("FUZZ_R13_7").ok().and_then(|v| v.parse().ok()).unwrap_or(150);
    let mut r = Rng(0x07b1_0ed1);
    const SYMBOLS: &[&str] = &["A", "[dA]", "C", "G", "[Aib]", "[Nle]", "S", "K", "D", "W", "[dC]"];
    const TYPED: &[&str] = &["G", "Ala", "D-Ala", "[Aib]", "c", "Cys", "{K}", "Zzz", "", "A", "T", "[", "{R(A)P}"];
    const NOISE: &[char] = &['A', 'c', '[', ']', '{', '}', '-', '.', '$', '|', ':', '(', ')', ' ', '\n', 'R', 'P', '1', 'x', 'é'];
    let mutate = |r: &mut Rng, s: &str| -> String {
        let mut cs: Vec<char> = s.chars().collect();
        for _ in 0..1 + r.below(3) {
            let at = r.below(cs.len() + 1);
            match r.below(3) {
                0 if at < cs.len() => {
                    cs.remove(at);
                }
                1 if at < cs.len() => cs[at] = NOISE[r.below(NOISE.len())],
                _ => cs.insert(at, NOISE[r.below(NOISE.len())]),
            }
        }
        cs.into_iter().collect()
    };
    for round in 0..rounds {
        let helm = match r.below(4) {
            0 => {
                let n = 2 + r.below(4);
                let s: String = (0..n).map(|_| ['A', 'C', 'G', 'T'][r.below(4)].to_string()).collect::<Vec<_>>().join("");
                be::from_sequence(&format!("DNA 1: {s}"), None).unwrap().write()
            }
            k => {
                let n = 1 + r.below(6);
                let ids: Vec<&str> = (0..n).map(|_| SYMBOLS[r.below(SYMBOLS.len())]).collect();
                let mut h = format!("PEPTIDE1{{{}}}$", ids.join("."));
                if k == 1 && n >= 3 {
                    h += &format!("PEPTIDE1,PEPTIDE1,1:R1-{n}:R2");
                }
                h + "$$$V2.0"
            }
        };
        let mut e = Editor::default();
        if e.paste_text(Cmd::PasteHelm, &helm).is_err() {
            continue;
        }
        let what = format!("round {round}: {helm}");
        e.selection = Default::default();
        if r.below(4) > 0 {
            e.selection.atoms = vec![r.below(e.doc.atoms.len())];
        }
        e.exec(Cmd::BiomoleculeEditor, &Context::default());
        for step in 0..1 + r.below(8) {
            let before_draft = e.bio_editor.draft.clone();
            let ed = &mut e.bio_editor;
            let kind = r.below(6);
            match kind {
                0 => {
                    let t = mutate(&mut r, &ed.helm.clone());
                    ed.edit_helm(&t)
                }
                1 => {
                    let t = mutate(&mut r, &ed.sequence.clone());
                    ed.edit_sequence(&t)
                }
                2 if !ed.rows.is_empty() => {
                    let k = r.below(ed.rows.len());
                    ed.set_row(k, TYPED[r.below(TYPED.len())])
                }
                3 if !ed.rows.is_empty() => {
                    let k = r.below(ed.rows.len());
                    ed.delete_row(k)
                }
                4 => {
                    let k = (!ed.rows.is_empty() && r.below(4) > 0).then(|| r.below(ed.rows.len()));
                    ed.insert_after(k, TYPED[r.below(TYPED.len())])
                }
                _ => {
                    let on = r.below(2) == 0;
                    ed.set_one_letter(on)
                }
            }
            let ed = &e.bio_editor;
            let w = format!("{what} step {step} kind {kind}");
            match &ed.message {
                // Opened with nothing selected and nothing typed yet.
                None if ed.draft.is_none() => assert!(ed.rows.is_empty() && ed.target.is_none(), "{w}"),
                None => {
                    let h = ed.draft.clone().unwrap();
                    be::check(&h).unwrap_or_else(|x| panic!("{w}: {x}"));
                    // The typed HELM may be spelled differently (a missing
                    // section): it reads as the draft.
                    assert_eq!(crate::helm::Helm::parse(&ed.helm).ok(), Some(h.clone()), "{w}");
                    let back = be::from_sequence(&ed.sequence, Some(&h)).unwrap_or_else(|x| panic!("{w}: {:?} {x}", ed.sequence));
                    assert_eq!(back, h, "{w}: {:?}", ed.sequence);
                    assert_eq!(ed.rows, be::rows(&h), "{w}");
                }
                Some((View::Residues, _)) => assert_eq!(ed.draft, before_draft, "{w}"),
                Some(_) => assert_eq!(ed.draft, before_draft, "{w}"),
            }
            if r.below(3) == 0 {
                let doc = e.doc.clone();
                let depth = e.undo.len();
                let text = e.bio_editor.ready();
                let spawn = e.bio_editor.target.is_none();
                e.error = None;
                e.bio_editor_apply();
                match (&text, &e.error) {
                    // Applying what is drawn already changes nothing.
                    (Ok(_), None) if !spawn && e.doc == doc => assert_eq!(e.undo.len(), depth, "{w}"),
                    (Ok(t), None) if !spawn => {
                        assert_eq!(e.undo.len(), depth + 1, "{w}: one undo step");
                        let sub = e.doc.subset(&e.selection.atoms);
                        let mut p = Editor::default();
                        p.paste_text(Cmd::PasteHelm, t).unwrap();
                        assert_eq!(sub.analyze().formula(), p.doc.analyze().formula(), "{w}: {t}");
                        e.exec(Cmd::Undo, &Context::default());
                        assert_eq!(e.doc, doc, "{w}: undo restores");
                        e.exec(Cmd::Redo, &Context::default());
                        assert!(!e.doc.analyze().formula().is_empty(), "{w}");
                        // The editor's target was the applied part: reload.
                        e.bio_editor_reload();
                    }
                    (Ok(_), None) => {
                        assert_eq!(e.doc, doc, "{w}");
                        assert!(e.query_search.expand_spawn.take().is_some(), "{w}");
                    }
                    _ => {
                        assert_eq!(e.doc, doc, "{w}: nothing changes");
                        assert_eq!(e.undo.len(), depth, "{w}");
                    }
                }
            }
        }
    }
}

/// R13-0: random strand edits (typing, inserting anywhere, deleting,
/// replacing, saving) always leave a DNA or RNA strand of residue labels
/// that is the strand its bases spell: the same formula as the HELM build,
/// and Copy As HELM gives that HELM. Before R13-0 a typed strand joined
/// nucleosides without phosphates.
#[test]
fn r13_0_random_strand_edits_stay_the_strand() {
    use crate::biopoly;
    let rounds = std::env::var("FUZZ_R13_0").ok().and_then(|v| v.parse().ok()).unwrap_or(120);
    let mut r = Rng(0x5EED_1300);
    let lib = crate::monomers::Library::built_in();
    for round in 0..rounds {
        let dna = r.below(2) == 0;
        let (bases, prefix): (&[char], char) = if dna { (&['A', 'C', 'G', 'T'], 'd') } else { (&['A', 'C', 'G', 'U'], 'r') };
        let label = |r: &mut Rng| format!("{prefix}{}", bases[r.below(bases.len())]);
        let first = label(&mut r);
        let mut d = biopoly::build(&[first], Default::default(), &Default::default()).unwrap();
        let mut log = vec![];
        for _ in 0..2 + r.below(8) {
            let Some(c) = biopoly::chains(&d).first().cloned() else { break };
            match r.below(6) {
                0..=2 => {
                    let pos = r.below(c.len() + 1);
                    let l = label(&mut r);
                    log.push(format!("insert {l} at {pos}"));
                    biopoly::insert(&mut d, &c, pos, &l).unwrap_or_else(|e| panic!("round {round} {log:?}: {e}"));
                }
                3 if c.len() > 1 => {
                    let k = r.below(c.len());
                    log.push(format!("delete {k}"));
                    biopoly::delete(&mut d, c.residues[k]).unwrap_or_else(|e| panic!("round {round} {log:?}: {e}"));
                }
                4 => {
                    let k = r.below(c.len());
                    let l = label(&mut r);
                    log.push(format!("replace {k} by {l}"));
                    biopoly::replace(&mut d, c.residues[k], &l).unwrap_or_else(|e| panic!("round {round} {log:?}: {e}"));
                }
                _ => {
                    let format = ["cdxml", "bond"][r.below(2)];
                    log.push(format!("save {format}"));
                    let text = String::from_utf8(crate::savefmt::encode(&d, format, true, "").unwrap()).unwrap();
                    d = Doc::parse(&text, format).unwrap_or_else(|e| panic!("round {round} {log:?}: {e}"));
                }
            }
        }
        let c = biopoly::chains(&d).first().cloned().unwrap_or_else(|| panic!("round {round} {log:?}: no strand"));
        let spelled: Vec<String> = c.residues.iter().map(|&i| d.atoms[i].e.chars().last().unwrap().to_string()).collect();
        let sugar = if dna { "[dR]" } else { "R" };
        let units: Vec<String> = spelled.iter().map(|b| format!("{sugar}({b})")).collect();
        let helm = format!("RNA1{{{}}}$$$$V2.0", units.join("P."));
        let want = crate::helm_build::structure(&helm, &lib).unwrap();
        let got = crate::labels::expanded(&d);
        assert_eq!(got.analyze().formula(), want.analyze().formula(), "round {round} {log:?}");
        assert_eq!(crate::biopolymer::helm_text(&d).as_deref(), Ok(helm.as_str()), "round {round} {log:?}");
    }
}

/// Review R13: a residue chain with a C-terminal amide ("NH2" terminus).
/// Copy As HELM and Expand Residues read it through the monomers (the
/// `am` cap), so a D residue stays D; before, the chain was read through
/// its labels, which carry no stereo, and `[dA]` copied as `A`. Paste
/// Special ▸ HELM, Contract Residues and the Biomolecule Editor keep an
/// amide chain as residues (they drew it as atoms).
#[test]
fn review13_an_amide_chain_keeps_its_d_residues_and_stays_residues() {
    use crate::biopoly;
    let ctx = Context::default();
    let labels = |d: &Doc| -> Vec<Vec<String>> { biopoly::chains(d).iter().map(|c| c.residues.iter().map(|&i| d.atoms[i].e.clone()).collect()).collect() };
    // Drawn as residues, then the C-terminal OH relabelled NH2.
    let mut e = Editor::default();
    e.paste_text(Cmd::PasteHelm, "PEPTIDE1{[dA].[Aib].[Nle]}$$$$V2.0").unwrap();
    let c = biopoly::chains(&e.doc)[0].clone();
    e.doc.atoms[c.c_term.unwrap()].e = "NH2".into();
    let want = "PEPTIDE1{[dA].[Aib].[Nle].[am]}$$$$V2.0";
    let full = crate::helm_build::structure(want, crate::monomers::global()).unwrap();
    assert_eq!(e.doc.analyze().formula(), full.analyze().formula());
    assert_eq!(e.copy_as_text(Cmd::CopyHelm).unwrap(), want);
    for back in [Doc::parse(&e.doc.cdxml(), "cdxml").unwrap(), Doc::from_cdx(&e.doc.to_cdx().unwrap()).unwrap()] {
        assert_eq!(biopoly::helm_of(&back).unwrap(), want);
    }
    // Expand: the monomers' stereocentres, the same HELM.
    e.selection.atoms = vec![c.residues[0]];
    e.exec(Cmd::BioExpandResidues, &ctx);
    assert!(e.error.is_none(), "{:?}", e.error);
    assert!(biopoly::chains(&e.doc).is_empty());
    assert_eq!(e.doc.analyze().formula(), full.analyze().formula());
    assert_eq!(e.doc.stereo().centres.iter().filter(|c| c.1.is_some()).count(), 2, "D-Ala and Nle");
    assert_eq!(e.copy_as_text(Cmd::CopyHelm).unwrap(), want);
    // Contract: residues with the NH2 terminus again.
    e.selection = Default::default();
    e.exec(Cmd::BioContractResidues, &ctx);
    assert!(e.error.is_none(), "{:?}", e.error);
    assert_eq!(labels(&e.doc), [["D-Ala", "Aib", "Nle"]]);
    let c = biopoly::chains(&e.doc)[0].clone();
    assert_eq!(e.doc.atoms[c.c_term.unwrap()].e, "NH2");
    assert_eq!(e.copy_as_text(Cmd::CopyHelm).unwrap(), want);
    // Paste Special ▸ HELM of an amide: residues, the same molecule.
    for helm in [want, "PEPTIDE1{A.[am]}$$$$V2.0", "PEPTIDE1{C.[dA].C.[am]}$PEPTIDE1,PEPTIDE1,1:R3-3:R3$$$V2.0"] {
        let mut p = Editor::default();
        p.paste_text(Cmd::PasteHelm, helm).unwrap();
        assert!(!biopoly::chains(&p.doc).is_empty(), "{helm}: residues");
        let f = crate::helm_build::structure(helm, crate::monomers::global()).unwrap().analyze().formula();
        assert_eq!(p.doc.analyze().formula(), f, "{helm}");
        assert_eq!(p.copy_as_text(Cmd::CopyHelm).unwrap(), helm);
    }
    // A cap that cannot be drawn as a terminus is still refused cleanly.
    let h = crate::helm::Helm::parse("PEPTIDE1{A.[am]}$$$$V2.0").unwrap();
    let hidden = biopoly::BioDisplay { termini: false, ..Default::default() };
    assert!(biopoly::contracted(&h, V::ZERO, &hidden, 20.).is_err(), "hidden termini have nowhere to draw the amide");
    // The Biomolecule Editor on the amide chain: Apply keeps residues.
    e.selection.atoms = vec![c.residues[1]];
    e.exec(Cmd::BiomoleculeEditor, &ctx);
    e.bio_editor.edit_helm("PEPTIDE1{G.[dA].[Aib].[Nle].[am]}$$$$V2.0");
    e.bio_editor_apply();
    assert!(e.error.is_none(), "{:?}", e.error);
    assert_eq!(labels(&e.doc), [["Gly", "D-Ala", "Aib", "Nle"]]);
    assert_eq!(e.copy_as_text(Cmd::CopyHelm).unwrap(), "PEPTIDE1{G.[dA].[Aib].[Nle].[am]}$$$$V2.0");
    e.exec(Cmd::Undo, &ctx);
    assert_eq!(labels(&e.doc), [["D-Ala", "Aib", "Nle"]]);
}

/// Review R13: hostile user monomer files. Whatever a `monomers.json`
/// holds, reading it never panics, and only a peptide monomer capped H on
/// R1 and OH on R2 (the termini a residue is drawn with) whose symbol is
/// not chemistry of its own ("NH2", "HOH", "CO2") becomes a residue label;
/// before, a user `NH2` monomer made every amine label a residue and an
/// H-capped R2 copied as another molecule.
#[test]
fn review13_hostile_user_monomers_never_become_wrong_residues() {
    use crate::monomers::{Library, PolymerType};
    use crate::residue_lib::{label_of, nickname_smiles};
    let one = |symbol: &str, smiles: &str, caps: &[(&str, &str)]| -> Library {
        let rg: Vec<serde_json::Value> = caps.iter().map(|(l, c)| serde_json::json!({"label": l, "capGroupName": c})).collect();
        let mut lib = Library::built_in();
        let text = serde_json::json!([{"symbol": symbol, "polymerType": "PEPTIDE", "monomerType": "Backbone", "smiles": smiles, "rgroups": rg}]).to_string();
        assert_eq!(lib.load_json(&text, "user"), 1, "{symbol} loads");
        lib
    };
    let ala = "[*:1]N[C@@H](C)C(=O)[*:2]";
    let h_oh = [("R1", "H"), ("R2", "OH")];
    let label = |lib: &Library| label_of(lib.monomers.last().unwrap(), lib);
    assert_eq!(label(&one("Xyz", ala, &h_oh)).as_deref(), Some("Xyz"));
    for s in ["NH2", "HOH", "CO2", "OH", "NO2", "CH3"] {
        assert_eq!(label(&one(s, ala, &h_oh)), None, "{s} reads as a formula");
    }
    // Real residue symbols that only look like element pairs stay residues.
    for s in ["Hyp", "Sar", "Nal", "Bal", "Hse", "Orn"] {
        assert_eq!(label(&one(s, ala, &h_oh)).as_deref(), Some(s), "{s}");
    }
    for caps in [[("R1", "H"), ("R2", "H")], [("R1", "OH"), ("R2", "OH")], [("R1", "H"), ("R2", "NH2")], [("R1", "Cl"), ("R2", "OH")]] {
        assert_eq!(label(&one("Xyz", ala, &caps)), None, "{caps:?}");
    }
    // Random damaged entries: no panic, and every label obeys the rules.
    let mut r = Rng(0x13_6ec0);
    let symbols = ["OH", "H", "NH2", "Ac", "Xx", "D-Ala", "Ala", "dA", "dZz", "C", "Cl", "Hyp", "a", "Ä", "x1", "R", "P", "HOH", "Gly-OH", "1"];
    let smiles = [
        ala,
        "[*:2]C(=O)CN[*:1]",
        "[*:1]N[C@@H](CS[*:3])C(=O)[*:2]",
        "[*:1][*:2]",
        "[*:1]N(((((((((C)))))))))C(=O)[*:2]",
        "[*:1]N[C@@H](C)C(=O)[*:2",
        "[*:1]N[C@@H](C)C(=O)[*:20]",
        "[H:1]N[C@@H](C)C([OH:2])=O",
        "[*:1]NC%99C%99(=O)[*:2]",
        "C",
    ];
    let caps = ["H", "OH", "NH2", "Cl", "", "Boc", "[*:1][H]", "SH"];
    let types = ["PEPTIDE", "RNA", "CHEM", "BLOB", "", "DNA"];
    let mut labelled = 0;
    for _ in 0..3000 {
        let mut entries = vec![];
        for _ in 0..1 + r.below(4) {
            let mut rg = vec![];
            for k in 1..=r.below(4) {
                let label = if r.below(8) == 0 { ["R0", "R33", "R", "Rx"][r.below(4)].to_string() } else { format!("R{k}") };
                let cap = if k == 1 && r.below(2) == 0 { "H" } else if k == 2 && r.below(2) == 0 { "OH" } else { caps[r.below(caps.len())] };
                rg.push(serde_json::json!({"label": label, "capGroupName": cap}));
            }
            let (sy, ty, sm) = (symbols[r.below(symbols.len())], types[r.below(types.len())], smiles[r.below(smiles.len())]);
            let mt = ["Backbone", "Branch", "Undefined"][r.below(3)];
            entries.push(serde_json::json!({"symbol": sy, "polymerType": ty, "monomerType": mt, "smiles": sm, "rgroups": rg}));
        }
        let mut text = serde_json::to_string(&entries).unwrap();
        if r.below(6) == 0 {
            let mut k = r.below(text.len());
            while !text.is_char_boundary(k) {
                k -= 1
            }
            text.truncate(k);
        }
        let mut lib = Library::built_in();
        lib.load_json(&text, "hostile");
        let _ = lib.summary();
        for m in lib.monomers.iter().skip(Library::built_in().monomers.len()) {
            let _ = m.build();
            let Some(l) = label_of(m, &lib) else { continue };
            labelled += 1;
            assert_eq!(m.polymer, PolymerType::Peptide);
            let cap = |n: u8| m.caps.iter().find(|c| c.0 == n).map(|c| c.1.as_str());
            assert_eq!((cap(1), cap(2)), (Some("H"), Some("O")), "{l}");
            assert!(!["OH", "H", "NH2", "HOH"].contains(&l.as_str()), "{l}");
            if let Some(s) = nickname_smiles(m) {
                crate::nicknames::parse(&s).unwrap_or_else(|e| panic!("{l}: {s}: {e}"));
            }
            let _ = crate::helm_build::structure(&format!("PEPTIDE1{{A.{}.G}}$$$$V2.0", m.helm_id()), &lib);
        }
    }
    assert!(labelled > 5, "{labelled} labelled");
}

/// R14-0: residue nodes with labels unknown here, their inner structure
/// randomly damaged (atoms dropped, elements changed, ports removed or
/// added, bond orders changed), and `.bond` label definitions of random
/// text never panic; a label that is read keeps the document's formula
/// free of R. Acetyl-capped peptides of random residues paste as residues
/// with the HELM formula and copy back as the same HELM, also after the
/// terminal groups are hidden.
#[test]
fn r14_0_read_label_structures_never_panic() {
    use crate::biopoly;
    let rounds = std::env::var("FUZZ_R14_0").ok().and_then(|v| v.parse().ok()).unwrap_or(60);
    let mut r = Rng(0x5EED_1400);
    let mut base = Editor::default();
    base.paste_text(Cmd::PasteHelm, "PEPTIDE1{A.[Nle].G}$$$$V2.0").unwrap();
    // The text-label form, whose node text names the residue (R16-1).
    let xml = crate::monomer_write::text_label_form(|| base.doc.cdxml());
    let start = xml.find(">Nle</s>").unwrap();
    let node = xml[..start].rfind("NodeType=\"Nickname\"").unwrap();
    let frag = xml[node..].find("<fragment").unwrap() + node;
    let frag_end = xml[frag..].find("</fragment>").unwrap() + frag;
    let mut read = 0;
    for round in 0..rounds {
        let name = format!("Zr{round}q");
        let mut inner = xml[frag..frag_end].to_string();
        for _ in 0..r.below(4) {
            match r.below(5) {
                0 => inner = inner.replacen("Element=\"7\"", "Element=\"8\"", 1),
                1 => inner = inner.replacen("NodeType=\"ExternalConnectionPoint\"", "", 1),
                2 => inner = inner.replacen("Order=\"2\"", "Order=\"3\"", 1),
                3 => {
                    if let Some(k) = inner.find("<n ").filter(|_| r.below(2) == 0) {
                        let end = inner[k..].find("/>").map(|e| k + e + 2).unwrap_or(inner.len());
                        inner.replace_range(k..end, "");
                    }
                }
                _ => inner += r#"<n id="9001" p="0 0" NodeType="ExternalConnectionPoint"/>"#,
            }
        }
        let text = format!("{}{inner}{}", &xml[..frag], &xml[frag_end..]).replace(">Nle</s>", &format!(">{name}</s>"));
        if let Ok(d) = Doc::parse(&text, "cdxml") {
            if crate::nickname_read::lookup(&name).is_some() {
                read += 1;
                assert!(crate::labels::expanded(&d).atoms.iter().all(|a| a.e != "R"), "round {round}");
                let bond = String::from_utf8(crate::savefmt::encode(&d, "bond", true, "").unwrap()).unwrap();
                Doc::parse(&bond, "bond").unwrap_or_else(|e| panic!("round {round}: {e}"));
            }
            let _ = d.cdxml();
            let _ = d.analyze().formula();
        }
        // Random .bond definitions.
        let junk: String = (0..r.below(12)).map(|_| ['*', 'C', '(', ')', '=', 'N', '[', ']', '1', 'O', ':', '@'][r.below(12)]).collect();
        crate::nickname_read::register_from_bond(&format!(r#"{{"atoms":[],"bonds":[],"notes":[],"label_structures":{{"Zj{round}":"{}"}}}}"#, junk));
        // An acetyl-capped peptide.
        let pool = ["A", "G", "L", "S", "[dA]", "[Aib]", "[Nle]", "K", "E"];
        let n = 1 + r.below(5);
        let mut ids: Vec<&str> = (0..n).map(|_| pool[r.below(pool.len())]).collect();
        ids.insert(0, "[ac]");
        if r.below(3) == 0 {
            ids.push("[am]");
        }
        let helm = format!("PEPTIDE1{{{}}}$$$$V2.0", ids.join("."));
        let mut e = Editor::default();
        e.paste_text(Cmd::PasteHelm, &helm).unwrap_or_else(|x| panic!("{helm}: {x}"));
        let f = crate::helm_build::structure(&helm, crate::monomers::global()).unwrap().analyze().formula();
        assert!(!biopoly::chains(&e.doc).is_empty(), "{helm}: residues");
        assert_eq!(e.doc.analyze().formula(), f, "{helm}");
        assert_eq!(e.copy_as_text(Cmd::CopyHelm).unwrap(), helm);
        if r.below(2) == 0 {
            biopoly::set_termini(&mut e.doc, false);
            assert_eq!(crate::labels::expanded(&e.doc).analyze().formula(), f, "{helm} hidden termini");
            assert_eq!(e.copy_as_text(Cmd::CopyHelm).unwrap(), helm, "{helm} hidden termini");
        }
    }
    assert!(read * 4 > rounds, "{read} of {rounds} damaged residues read");
}

/// R14-3 fuzz: random HELM with repeats, unknown monomers, strands and
/// random connections (ring closures and second links between bonded
/// residues) through Paste Special ▸ HELM, Copy As HELM, Expand and
/// Contract Residues and the context menu. Whatever pastes as residues is
/// the molecule the full build gives, copies as a HELM that builds the same
/// formula, and nothing panics.
#[test]
fn r14_3_random_helm_pastes_stay_the_molecule() {
    use crate::biopoly;
    let rounds: usize = std::env::var("FUZZ_R14_3").ok().and_then(|v| v.parse().ok()).unwrap_or(150);
    let mut r = Rng(0x5EED_1403);
    let codes: Vec<&str> = vec!["A", "C", "D", "E", "G", "K", "S", "?", "dA", "Aib", "C", "K", "E"];
    let mut residues = 0;
    for round in 0..rounds {
        let helm = if r.below(4) == 0 {
            let bases = ["A", "C", "G", "U", "T"];
            let sugar = if r.below(2) == 0 { "R" } else { "[dR]" };
            let n = 1 + r.below(4);
            let units: Vec<String> = (0..n).map(|k| format!("{sugar}({}){}", bases[r.below(bases.len())], if k + 1 < n || r.below(3) == 0 { "P" } else { "" })).collect();
            let body = if r.below(3) == 0 && n > 1 { format!("({})'{}'", units[0], 1 + r.below(3)) + "." + &units[1..].join(".") } else { units.join(".") };
            format!("RNA1{{{body}}}$$$$V2.0")
        } else {
            let n = 1 + r.below(6);
            let ids: Vec<String> = (0..n).map(|_| crate::monomers::helm_id(codes[r.below(codes.len())])).collect();
            let body = match r.below(4) {
                0 if n > 1 => format!("({}.{})'{}'.{}", ids[0], ids[1], 1 + r.below(3), ids[2..].join(".")).trim_end_matches('.').to_string(),
                1 => format!("{}'{}'", ids.join("."), 1 + r.below(3)),
                _ => ids.join("."),
            };
            let total = body.matches(['.', '\'']).count() + 2;
            let conn = match r.below(4) {
                0 => format!("PEPTIDE1,PEPTIDE1,1:R1-{}:R2", 1 + r.below(total)),
                1 => format!("PEPTIDE1,PEPTIDE1,{}:R3-{}:R3", 1 + r.below(total), 1 + r.below(total)),
                2 => format!("PEPTIDE1,PEPTIDE1,{}:R{}-{}:R{}", 1 + r.below(total), 1 + r.below(3), 1 + r.below(total), 1 + r.below(3)),
                _ => String::new(),
            };
            format!("PEPTIDE1{{{body}}}${conn}$$$V2.0")
        };
        let Ok((d, as_residues)) = crate::residue_lib::paste(&helm, &Doc::default()) else { continue };
        let lib = crate::monomers::global();
        let full = crate::helm_build::structure(&helm, lib).ok();
        if as_residues {
            residues += 1;
            let unknown = (0..d.atoms.len()).any(|i| crate::helm_extra::is_unknown(&d, i));
            if let (Some(f), false) = (&full, unknown) {
                assert_eq!(d.analyze().formula(), f.analyze().formula(), "round {round}: {helm}");
            }
            if let Ok(back) = crate::helm_read::helm_of(&d) {
                if let (Some(f), Ok(b)) = (&full, crate::helm_build::structure(&back, lib)) {
                    assert_eq!(b.analyze().formula(), f.analyze().formula(), "round {round}: {helm} → {back}");
                }
            }
            let mut x = d.clone();
            if let Some(c) = biopoly::chains(&x).first().cloned() {
                if biopoly::expand(&mut x, &c).is_ok() {
                    if let Some(f) = &full {
                        assert_eq!(x.analyze().formula(), f.analyze().formula(), "round {round}: {helm} expanded");
                    }
                }
            }
            for format in ["bond", "cdxml"] {
                let text = String::from_utf8(crate::savefmt::encode(&d, format, true, "").unwrap()).unwrap();
                let back = Doc::parse(&text, format).unwrap_or_else(|e| panic!("round {round} {format}: {e}"));
                assert_eq!(back.analyze().formula(), d.analyze().formula(), "round {round} {format}: {helm}");
            }
        }
        if let Some(f) = full {
            let mut e = Editor { doc: f, ..Default::default() };
            let i = r.below(e.doc.atoms.len().max(1));
            if i < e.doc.atoms.len() {
                let _ = crate::menus::context_layout(&e, crate::context_menu::Target::Atom(i), V::ZERO);
                e.bio_act(crate::bio_display::BioAct::Contract(i));
                assert_consistent(&e, &format!("round {round}: contract {helm}"));
            }
        }
    }
    assert!(residues > rounds / 4, "{residues} of {rounds} pasted as residues");
}

/// R14-4: hostile monomer library files and documents that carry monomer
/// definitions. Mutated library text never panics the reader, the library
/// builder or the Manager's listing; mutated `BondpaperMonomers` attributes
/// and `.bond` monomer lists never panic opening, Copy As HELM or saving,
/// and a document that opens saves and opens again.
#[test]
fn r14_4_monomer_files_and_document_monomers_never_panic() {
    use crate::monomer_libs::{self as libs, LibrarySetting, Source};
    let rounds: usize = std::env::var("FUZZ_R14_4").ok().and_then(|v| v.parse().ok()).unwrap_or(120);
    let mut r = Rng(0x0144_0bad);
    libs::reset_test_state();
    let entry = |sym: &str, smiles: &str| {
        crate::monomer_manager::Draft {
            symbol: sym.into(),
            smiles: smiles.into(),
            caps: vec![(1, "H".into()), (2, "O".into())],
            ..Default::default()
        }
        .entry(None, 1)
        .unwrap()
    };
    let base = vec![entry("BpFz", "[*:1]NC(C)(CC)C(=O)[*:2]"), entry("BpFy", "[*:1]NC1(CC1)C(=O)[*:2]")];
    let text = libs::file_text(&base).unwrap();
    const NOISE: &[char] = &['"', '{', '}', '[', ']', ',', ':', '*', '1', '2', 'R', 'H', 'O', 'N', '(', ')', '=', '@', 'x', ' ', '\n', '\\', 'é', '9'];
    let mutate = |r: &mut Rng, s: &str| -> String {
        let mut cs: Vec<char> = s.chars().collect();
        for _ in 0..1 + r.below(4) {
            let at = r.below(cs.len() + 1);
            match r.below(3) {
                0 if at < cs.len() => {
                    cs.remove(at);
                }
                1 if at < cs.len() => cs[at] = NOISE[r.below(NOISE.len())],
                _ => cs.insert(at, NOISE[r.below(NOISE.len())]),
            }
        }
        cs.into_iter().collect()
    };
    let dir = std::env::temp_dir().join(format!("bondpaper_fuzz_r14_4_{}", std::process::id()));
    std::fs::create_dir_all(&dir).unwrap();
    let file = dir.join("lib.json");
    // A document that carries both monomers.
    std::fs::write(&file, &text).unwrap();
    libs::save_settings(vec![LibrarySetting::new("Fuzz", Source::User(file.clone()))]);
    let labels = ["Ala".to_string(), "BpFz".to_string(), "BpFy".to_string(), "Gly".to_string()];
    let doc = crate::biopoly::build(&labels, V::ZERO, &crate::biopoly::BioDisplay::default()).unwrap();
    let cdxml = doc.cdxml();
    // (R15-2: carried on the residue nodes in ChemDraw's monomer form.)
    assert!(cdxml.contains(r#"Name="monomerSymbol" Value="BpFz""#) && !cdxml.contains("BondpaperMonomers"));
    let bond = String::from_utf8(crate::savefmt::encode(&doc, "bond", false, "").unwrap()).unwrap();
    for round in 0..rounds {
        libs::reset_test_state();
        match r.below(3) {
            0 => {
                let t = mutate(&mut r, &text);
                std::fs::write(&file, &t).unwrap();
                let lib = libs::save_settings(vec![
                    LibrarySetting::new("Built-in", Source::BuiltIn),
                    LibrarySetting::new("Fuzz", Source::User(file.clone())),
                    LibrarySetting::new("Document", Source::Document),
                ]);
                if let Ok(list) = libs::parse_entries(&t) {
                    // What reads writes out and reads back the same.
                    let again = libs::file_text(&list).unwrap();
                    assert_eq!(libs::parse_entries(&again).unwrap(), list, "round {round}");
                }
                let _ = crate::monomer_manager::rows();
                for m in lib.monomers.iter().filter(|m| m.symbol.starts_with("Bp")) {
                    let _ = crate::helm_build::structure(&format!("PEPTIDE1{{A.{}.G}}$$$$V2.0", m.helm_id()), lib);
                }
            }
            1 => {
                // A mutated carried definition in CDXML: a monomer node
                // (R15-2), its structure and object tags.
                let Some(s) = cdxml.find(r#"NodeType="Monomer""#) else { continue };
                let start = cdxml[..s].rfind("<n id=").unwrap();
                let end = start + cdxml[start..].find("</n>").unwrap();
                let t = format!("{}{}{}", &cdxml[..start], mutate(&mut r, &cdxml[start..end]), &cdxml[end..]);
                if let Ok(d) = Doc::parse(&t, "cdxml") {
                    let _ = crate::biopoly::helm_of(&d);
                    let back = Doc::parse(&d.cdxml(), "cdxml").unwrap_or_else(|e| panic!("round {round}: {e}"));
                    assert_eq!(back.atoms.len(), d.atoms.len(), "round {round}");
                }
            }
            _ => {
                let t = mutate(&mut r, &bond);
                if let Ok(d) = Doc::parse(&t, "bond") {
                    let _ = crate::biopoly::helm_of(&d);
                    let out = crate::savefmt::encode(&d, "bond", false, "").unwrap();
                    Doc::parse(&String::from_utf8(out).unwrap(), "bond").unwrap_or_else(|e| panic!("round {round}: {e}"));
                }
            }
        }
    }
    // The untouched document opens with the library gone and copies as HELM.
    libs::reset_test_state();
    let d = Doc::parse(&cdxml, "cdxml").unwrap();
    assert_eq!(crate::biopoly::helm_of(&d).unwrap(), "PEPTIDE1{A.[BpFz].[BpFy].G}$$$$V2.0");
    libs::reset_test_state();
    let _ = std::fs::remove_dir_all(dir);
}

/// R14-5: random sessions with the Monomers window's defaults, filters and
/// BLOBs never panic; every HELM Bondpaper copies parses, and a chain of
/// residues with a BLOB pastes back to the same HELM.
#[test]
fn r14_5_blobs_defaults_and_filters_never_panic() {
    use crate::biopoly;
    use crate::monomer_window::{palette, BackboneFilter, StereoFilter};
    use crate::monomers::PolymerType;
    let rounds = std::env::var("FUZZ_R14_5").ok().and_then(|v| v.parse().ok()).unwrap_or(60);
    let mut r = Rng(0x5EED_1405);
    let lib = crate::monomers::global();
    let parts: Vec<&crate::monomers::Monomer> = lib.monomers.iter().filter(|m| crate::monomer_window::part_of(m).is_some()).collect();
    let blobs = ["Bead", "Resin", "Surface", "Antibody", "Protein", "Particle", "My blob"];
    for round in 0..rounds {
        let mut e = Editor { tool: Tool::Monomer, ..Default::default() };
        let mut log = vec![];
        for _ in 0..3 + r.below(10) {
            match r.below(9) {
                0..=3 => {
                    e.bio.set = r.below(3);
                    let c = b"ACGTUKDEW"[r.below(9)] as char;
                    log.push(format!("set {} type {c}", e.bio.set));
                    e.error = None;
                    e.hotkey_char(c);
                }
                4 => {
                    let m = parts[r.below(parts.len())];
                    let kind = [crate::sequence::Kind::Rna, crate::sequence::Kind::Dna][r.below(2)];
                    log.push(format!("default {} on {kind:?}", m.symbol));
                    let _ = e.bio.nucleotide.set(kind, m);
                    assert!(e.bio.nucleotide.rna.valid() && e.bio.nucleotide.dna.valid(), "round {round} {log:?}");
                }
                5 | 6 => {
                    e.bio.set = 4;
                    e.bio.monomer = blobs[r.below(blobs.len())].into();
                    let res: Vec<usize> = (0..e.doc.atoms.len()).filter(|&i| biopoly::is_residue(&e.doc, i)).collect();
                    let cursor = if res.is_empty() || r.below(4) == 0 { None } else { Some(res[r.below(res.len())]) };
                    e.bio.cursor.set(cursor);
                    log.push(format!("blob {} at {cursor:?}", e.bio.monomer));
                    let mut d = e.doc.clone();
                    biopoly::gesture(&e, &mut d, vec2(r.f(-200., 200.), r.f(-200., 200.)));
                    e.doc = d;
                }
                7 => {
                    let format = ["cdxml", "bond"][r.below(2)];
                    log.push(format!("save {format}"));
                    let text = String::from_utf8(crate::savefmt::encode(&e.doc, format, true, "").unwrap()).unwrap();
                    let n = crate::blob::blobs(&e.doc).len();
                    e.doc = Doc::parse(&text, format).unwrap_or_else(|err| panic!("round {round} {log:?}: {err}"));
                    assert_eq!(crate::blob::blobs(&e.doc).len(), n, "round {round} {log:?}");
                }
                _ => {
                    let q: String = (0..r.below(3)).map(|_| b"aAdlG1 "[r.below(7)] as char).collect();
                    let s = StereoFilter::ALL[r.below(3)];
                    let b = BackboneFilter::ALL[r.below(4)];
                    let all = palette(lib, PolymerType::Peptide, &q, StereoFilter::All, BackboneFilter::All, usize::MAX).len();
                    assert!(palette(lib, PolymerType::Peptide, &q, s, b, usize::MAX).len() <= all);
                }
            }
            assert_consistent(&e, &format!("round {round} {log:?}"));
            let _ = e.doc.analyze();
            let _ = crate::blob::marks(&e.doc);
            if let Ok(h) = crate::biopolymer::helm_text(&e.doc) {
                let parsed = crate::helm::Helm::parse(&h).unwrap_or_else(|err| panic!("round {round} {log:?}: {h}: {err}"));
                // A single peptide chain with its BLOBs pastes back the same.
                let one = parsed.polymers.iter().filter(|p| p.kind != PolymerType::Blob).count() == 1
                    && parsed.polymers.iter().any(|p| p.kind == PolymerType::Blob)
                    && parsed.polymers.iter().all(|p| matches!(p.kind, PolymerType::Peptide | PolymerType::Blob));
                if one {
                    if let Ok((p, true)) = crate::residue_lib::paste(&h, &Doc::default()) {
                        // R19-P: a nucleotide label inside a peptide reads as
                        // an inline residue with its sugar's configuration
                        // now; its SMILES written from the pasted atoms may
                        // number the ring closures the other way round.
                        let back = crate::biopolymer::helm_text(&p).ok();
                        if back.as_deref() != Some(h.as_str()) {
                            // Each unit, an inline SMILES read as its molecule.
                            let units = |t: &str| -> Option<Vec<String>> {
                                let hp = crate::helm::Helm::parse(t).ok()?;
                                let mut out = vec![];
                                for p in &hp.polymers {
                                    for el in p.expanded(1000).ok()? {
                                        out.push(if el.id.contains("[*:") {
                                            let raw = el.id.strip_prefix('[').and_then(|x| x.strip_suffix(']')).filter(|x| x.contains("[*:")).unwrap_or(&el.id);
                                            let s = raw.replace("[*:1]", "[H]").replace("[*:2]", "O").replace("[*:3]", "[H]");
                                            crate::inchi::inchi(&Doc::from_smiles(&s).ok()?).ok()?
                                        } else {
                                            el.id.clone()
                                        })
                                    }
                                }
                                Some(out)
                            };
                            assert!(back.as_deref().and_then(units).is_some() && back.as_deref().and_then(units) == units(&h), "round {round} {log:?}: {back:?} vs {h}");
                        }
                    }
                }
            }
        }
    }
    // Hostile HELM with BLOBs pastes or reports an error.
    for _ in 0..400 {
        let pieces = ["PEPTIDE1{A.K.G}", "RNA1{R(A)P.R(C)}", "BLOB1{Bead}", "BLOB2{}", "BLOB3{x y}", "CHEM1{[PEG2]}"];
        let links = ["PEPTIDE1,BLOB1,3:R2-?:?", "PEPTIDE1,BLOB1,2:R3-?:?", "BLOB1,PEPTIDE1,?:?-1:R1", "BLOB1,BLOB3,?:?-?:?", "PEPTIDE1,BLOB1,9:R3-?:?", "RNA1,BLOB1,1:R1-?:?", "PEPTIDE1,BLOB3,1:R9-?:?"];
        let ps: Vec<&str> = (0..1 + r.below(3)).map(|_| pieces[r.below(pieces.len())]).collect();
        let ls: Vec<&str> = (0..r.below(3)).map(|_| links[r.below(links.len())]).collect();
        let text = format!("{}${}$$$V2.0", ps.join("|"), ls.join("|"));
        if let Ok((d, _)) = crate::residue_lib::paste(&text, &Doc::default()) {
            let _ = crate::biopolymer::helm_text(&d);
            let _ = d.analyze();
        }
    }
}

/// R14-2: biopolymers with random bridges, second links, line breaks and
/// Linear Peptide round-trip through CDXML and CDX in the reference
/// program's form (no private attribute but the root markers, the same
/// HELM and formula), and damaged `BondOrdering`, connection points and
/// duplicate bonds are read without panicking.
#[test]
fn r14_2_biopolymer_forms_never_panic() {
    use crate::biopoly;
    let rounds = std::env::var("FUZZ_R14_2").ok().and_then(|v| v.parse().ok()).unwrap_or(80);
    let mut r = Rng(0x5EED_1402);
    let ctx = Context::default();
    let codes = b"AGKDECSTVLFY";
    let mut bridged = 0;
    for round in 0..rounds {
        let n = 2 + r.below(9);
        let seq: String = (0..n).map(|_| codes[r.below(codes.len())] as char).collect();
        let mut d = r12r_peptide(&seq);
        let mut log = vec![seq.clone()];
        // Up to two bridges on free points.
        for _ in 0..r.below(3) {
            let c = biopoly::chain_at(&d, biopoly::chains(&d)[0].residues[0]).unwrap();
            let (a, b) = (c.residues[r.below(c.len())], c.residues[r.below(c.len())]);
            if a == b {
                continue;
            }
            let (pa, pb) = (biopoly::attachment_points(&d, a), biopoly::attachment_points(&d, b));
            if pa.is_empty() || pb.is_empty() {
                continue;
            }
            let (ra, rb) = (pa[r.below(pa.len())].r, pb[r.below(pb.len())].r);
            let mut t = d.clone();
            let made = if t.find(a, b).is_some() { crate::helm_extra::add_also(&mut t, a, ra, b, rb, &[]) } else { biopoly::cross_link_at(&mut t, a, ra, b, rb) };
            if made.is_ok() && crate::helm_read::helm_of(&t).is_ok() {
                log.push(format!("link {a}:R{ra}-{b}:R{rb}"));
                d = t;
                bridged += 1;
            }
        }
        let mut e = Editor { doc: d, ..Default::default() };
        let c = biopoly::chains(&e.doc)[0].clone();
        match r.below(4) {
            0 if !c.cyclic && c.len() > 2 => {
                e.selection.atoms = vec![c.residues[r.below(c.len() - 1)]];
                e.exec(Cmd::BioLineBreak, &ctx);
                log.push("break".into());
            }
            1 => {
                e.selection.atoms = vec![c.residues[0]];
                e.exec(Cmd::BioLinearPeptide, &ctx);
                log.push("linear".into());
            }
            _ => {}
        }
        let d = e.doc.clone();
        let helm = crate::helm_read::helm_of(&d).ok();
        let f = crate::labels::expanded(&d).analyze().formula();
        let xml = d.cdxml();
        let mut rest = xml.as_str();
        while let Some(at) = rest.find(" Bondpaper") {
            let name: String = rest[at + 1..].chars().take_while(|c| c.is_ascii_alphanumeric()).collect();
            assert!(crate::clean_attrs::ROOT_MARKERS.contains(&name.as_str()), "round {round} {log:?}: {name}");
            rest = &rest[at + 1..];
        }
        for (how, back) in [("cdxml", Doc::parse(&xml, "cdxml")), ("cdx", d.to_cdx().and_then(|b| Doc::from_cdx(&b)))] {
            let back = back.unwrap_or_else(|err| panic!("round {round} {log:?} {how}: {err}"));
            assert_eq!(crate::labels::expanded(&back).analyze().formula(), f, "round {round} {log:?} {how}");
            assert_eq!(crate::helm_read::helm_of(&back).ok(), helm, "round {round} {log:?} {how}");
            let bc = biopoly::chains(&back);
            assert_eq!(bc.len(), 1, "round {round} {log:?} {how}");
            assert_eq!(crate::bio_display::of_chain(&back, &bc[0]).linear, crate::bio_display::of_chain(&d, &c).linear, "round {round} {log:?} {how}");
        }
        // Damage: BondOrdering values, connection points, duplicated bonds.
        for _ in 0..4 {
            let mut t = xml.clone();
            match r.below(5) {
                0 => t = t.replacen("BondOrdering=\"", &format!("BondOrdering=\"{} ", ["0", "x", "-3", "999999", "92"][r.below(5)]), 1 + r.below(3)),
                1 => t = t.replace("BondOrdering=\"", "BondOrdering=\"0 0 0 "),
                2 => t = t.replacen(r#" NodeType="ExternalConnectionPoint""#, "", 1 + r.below(4)),
                3 => {
                    if let Some(at) = t.find("<b id=") {
                        let end = t[at..].find("/>").map(|x| x + at + 2).unwrap_or(at);
                        let dup = t[at..end].replacen("<b id=\"", "<b id=\"8", 1);
                        t.insert_str(end, &dup);
                    }
                }
                _ => {
                    let k = r.below(t.len().max(1));
                    if t.is_char_boundary(k) {
                        t.insert_str(k, "<n id=\"7\"/>");
                    }
                }
            }
            if let Ok(back) = Doc::parse(&t, "cdxml") {
                assert!(back.clone().validate().is_ok(), "round {round} {log:?}");
                for k in 0..back.bonds.len() {
                    if let Some((a, b)) = back.meta(k).also {
                        assert!((1..=3).contains(&a) && (1..=3).contains(&b), "round {round} {log:?}: also {a},{b}");
                    }
                }
                let _ = crate::labels::expanded(&back).analyze().formula();
                let _ = crate::helm_read::helm_of(&back);
                let _ = back.cdxml();
            }
        }
    }
    assert!(bridged > rounds / 10, "{bridged} links made");
}

/// R14 wave 2: random sessions of inserts, prepends, BLOBs at chain ends,
/// terminal-group toggles, clean-ups, replaces and side-chain merges (into
/// library or new document monomers) never panic, and whenever Copy As
/// HELM reads the drawing, that HELM pasted back is the same molecule.
#[test]
fn r14_9_blob_ends_merges_and_replaces_stay_the_molecule() {
    use crate::biopoly;
    let rounds = std::env::var("FUZZ_R14_9").ok().and_then(|v| v.parse().ok()).unwrap_or(80);
    let mut r = Rng(0x5EED_1409);
    let ctx = eframe::egui::Context::default();
    for round in 0..rounds {
        crate::monomer_libs::reset_test_state();
        let mut e = Editor { tool: Tool::Monomer, ..Default::default() };
        let mut log = vec![];
        for c in "AKGD".chars().take(2 + r.below(3)) {
            e.hotkey_char(c);
        }
        for _ in 0..3 + r.below(9) {
            e.error = None;
            let res: Vec<usize> = (0..e.doc.atoms.len()).filter(|&i| biopoly::is_residue(&e.doc, i)).collect();
            let pick = |r: &mut Rng| (!res.is_empty()).then(|| res[r.below(res.len())]);
            match r.below(9) {
                0 | 1 => {
                    let c = b"AKGDSEW"[r.below(7)] as char;
                    let at = pick(&mut r);
                    log.push(format!("type {c} after {at:?}"));
                    e.bio.set = 0;
                    e.bio.cursor.set(at);
                    e.hotkey_char(c);
                }
                2 => {
                    if let Some(c) = pick(&mut r).and_then(|i| biopoly::chain_at(&e.doc, i)) {
                        let pos = [0, c.len()][r.below(2)];
                        log.push(format!("insert Phe at {pos}"));
                        let mut d = e.doc.clone();
                        if biopoly::insert(&mut d, &c, pos, "Phe").is_ok() {
                            e.doc = d;
                        }
                    }
                }
                3 => {
                    e.bio.set = 4;
                    e.bio.monomer = ["Bead", "Resin", "Antibody"][r.below(3)].into();
                    let at = pick(&mut r);
                    log.push(format!("blob {} at {at:?}", e.bio.monomer));
                    e.bio.cursor.set(at);
                    let mut d = e.doc.clone();
                    biopoly::gesture(&e, &mut d, vec2(r.f(-200., 200.), r.f(-200., 200.)));
                    e.doc = d;
                    e.bio.set = 0;
                }
                4 => {
                    log.push("termini".into());
                    e.exec(crate::commands::Cmd::BioTermini, &ctx);
                }
                5 => {
                    log.push("clean up".into());
                    e.selection.atoms = pick(&mut r).into_iter().collect();
                    e.exec(crate::commands::Cmd::BioCleanUp, &ctx);
                }
                6 => {
                    e.bio.set = 0;
                    e.bio.monomer = ["W", "dA", "Aib", "G"][r.below(4)].into();
                    e.selection.atoms = pick(&mut r).into_iter().collect();
                    log.push(format!("replace {:?} with {}", e.selection.atoms, e.bio.monomer));
                    e.bio_replace();
                }
                _ => {
                    // A short side chain drawn on a residue, then merged.
                    if let Some(i) = pick(&mut r) {
                        let mut prev = i;
                        let n = 1 + r.below(3);
                        for k in 0..n {
                            let p = e.doc.atoms[prev].p + vec2(r.f(-20., 20.), 26.);
                            let a = e.doc.add(p, ["C", "C", "N", "O", "S"][r.below(5)]);
                            e.doc.link(prev, a, 1);
                            prev = a;
                            let _ = k;
                        }
                        e.selection.atoms = vec![i];
                        log.push(format!("merge {n} atoms on {}", e.doc.atoms[i].e));
                        e.bio_merge();
                    }
                }
            }
            assert_consistent(&e, &format!("round {round} {log:?}"));
            let _ = e.doc.analyze();
            if let Ok(h) = crate::biopolymer::helm_text(&e.doc) {
                crate::helm::Helm::parse(&h).unwrap_or_else(|err| panic!("round {round} {log:?}: {h}: {err}"));
                if let Ok((p, true)) = crate::residue_lib::paste(&h, &Doc::default()) {
                    // R17-1: a HELM with an inline residue now pastes as
                    // residues and atoms too; it is the HELM's molecule
                    // (whether Copy As HELM of a hypervalent drawing is the
                    // drawing is the reader's matter, as before).
                    if h.contains("[*:") {
                        // (A BLOB has no structure to build: `blob::paste`.)
                        if let Ok(built) = crate::helm_build::structure(&h, crate::monomers::global()) {
                            assert_eq!(p.analyze().formula(), built.analyze().formula(), "round {round} {log:?}: {h}");
                        }
                    } else {
                        assert_eq!(p.analyze().formula(), e.doc.analyze().formula(), "round {round} {log:?}: {h}");
                    }
                }
            }
        }
    }
    crate::monomer_libs::reset_test_state();
}

// ------------------------------------------------------ review 14 probes

/// Review 14: whether a `?` atom is an unknown monomer walked its run of
/// `?` atoms scanning every bond at each step, for every atom: a drawing
/// with a run of 1600 `?` labels took 3 s per `biopoly::chains` and 9 s per
/// analysis (and the canvas asks every frame).
#[test]
fn review14_a_long_run_of_unknown_labels_stays_fast() {
    for known_end in [false, true] {
        let mut d = Doc::default();
        let n = 1600;
        for i in 0..n {
            let a = d.add(vec2(i as f32 * 20., 0.), "?");
            if i > 0 {
                d.link(a - 1, a, 1);
            }
        }
        if known_end {
            let a = d.add(vec2(n as f32 * 20., 0.), "Ala");
            d.link(a - 1, a, 1);
        }
        let t = std::time::Instant::now();
        let chains = crate::biopoly::chains(&d);
        eprintln!("{known_end} chains {:?}", t.elapsed());
        let _ = d.analyze();
        let took = t.elapsed();
        eprintln!("{known_end} analyze {took:?}");
        assert_eq!(chains.iter().map(|c| c.len()).sum::<usize>(), if known_end { n + 1 } else { 0 });
        assert!(crate::helm_extra::is_unknown(&d, 0) == known_end);
        // Was 12 s; now a few hundredths.
        assert!(took < std::time::Duration::from_secs(3), "{known_end}: {took:?}");
        // A label next to the run changed: the answer follows.
        if known_end {
            d.atoms[n].e = "C".into();
            assert!(!crate::helm_extra::is_unknown(&d, 0));
        }
    }
}

/// Review 14: saving a document that carries many monomers looked each
/// carried entry's label up again for every label of the drawing: 1000
/// entries and 1000 other labels took 4.6 s per save (and per
/// crash-recovery snapshot).
#[test]
fn review14_many_document_monomers_save_quickly() {
    use crate::monomer_libs as libs;
    libs::reset_test_state();
    let n = 1000;
    let entries: Vec<libs::Entry> = (0..n)
        .map(|k| libs::Entry {
            name: format!("Probe {k}"),
            polymer: "PEPTIDE".into(),
            role: "Backbone".into(),
            symbol: format!("Zq{k}"),
            natural: "X".into(),
            smiles: format!("[*:1]NC({})C(=O)[*:2]", "C".repeat(1 + k % 5)),
            rgroups: libs::rgroups(&[(1, "H".into()), (2, "O".into())]),
            ..Default::default()
        })
        .collect();
    let json = serde_json::to_string(&entries).unwrap();
    let mut xml = format!(r#"<CDXML BondpaperMonomers="{}"><page><fragment>"#, crate::files::escape(&json));
    for k in 0..n {
        xml += &format!(r#"<n id="{}" p="{} 0" NodeType="GenericNickname"><t><s>Lab{k}</s></t></n>"#, k + 1, k * 20);
    }
    xml += "</fragment></page></CDXML>";
    let t = std::time::Instant::now();
    let d = Doc::parse(&xml, "cdxml").unwrap();
    eprintln!("read {:?} monomers {}", t.elapsed(), d.monomers.len());
    let mut d = d;
    for k in 0..n {
        d.add(vec2(k as f32 * 20., 50.), &format!("Lab{k}"));
    }
    let t = std::time::Instant::now();
    let out = crate::savefmt::encode(&d, "cdxml", true, "").unwrap();
    let took = t.elapsed();
    eprintln!("save {took:?} {}", out.len());
    assert!(took < std::time::Duration::from_secs(2), "{took:?}");
    let r = Doc::parse(&String::from_utf8_lossy(&out), "cdxml").unwrap();
    assert_eq!(r.atoms.len(), d.atoms.len());
    libs::reset_test_state();
}

/// A user library with one peptide monomer `symbol`, switched on.
fn review14_user_library(tag: &str, symbol: &str) -> (std::path::PathBuf, Vec<crate::monomer_libs::LibrarySetting>) {
    use crate::monomer_libs as libs;
    libs::reset_test_state();
    let dir = std::env::temp_dir().join(format!("bondpaper_review14_{tag}_{}", std::process::id()));
    let _ = std::fs::remove_dir_all(&dir);
    std::fs::create_dir_all(&dir).unwrap();
    let path = dir.join("lib.json");
    let e = libs::Entry {
        name: format!("{symbol} review"),
        polymer: "PEPTIDE".into(),
        role: "Backbone".into(),
        symbol: symbol.into(),
        natural: "G".into(),
        smiles: "[*:1]NC(CC)(CC)C(=O)[*:2]".into(),
        rgroups: libs::rgroups(&[(1, "H".into()), (2, "O".into())]),
        ..Default::default()
    };
    libs::write_file(&path, &[e]).unwrap();
    let mut v = libs::settings();
    let at = v.len() - 1;
    v.insert(at, libs::LibrarySetting::new("Review user", libs::Source::User(path.clone())));
    libs::save_settings(v.clone());
    assert!(crate::residue_lib::monomer_of(symbol).is_some());
    (path, libs::settings())
}

/// Review 14: switching a user library off kept the monomers of the
/// drawing Preferences was opened from only. Another open drawing and the
/// undo history lost their residues (formula with R), and saving the other
/// drawing lost the definitions.
#[test]
fn review14_library_off_keeps_the_monomers_of_every_open_drawing() {
    use crate::monomer_libs as libs;
    let (_, mut v) = review14_user_library("tabs", "BpZq");
    let mut w = crate::workspace::Workspace::new();
    w.tabs[0].paste_text(Cmd::PasteHelm, "PEPTIDE1{A.[BpZq].G}$$$$V2.0").unwrap();
    let mut b = Editor::default();
    b.paste_text(Cmd::PasteHelm, "PEPTIDE1{G.[BpZq].C}$$$$V2.0").unwrap();
    w.insert(b);
    let fa = w.tabs[0].doc.analyze().formula();
    let fb = w.tabs[1].doc.analyze().formula();
    assert!(!fa.contains('R') && !fb.contains('R'), "{fa} {fb}");
    // Drawing A: everything deleted (the undo history keeps it).
    let gone = w.tabs[0].doc.clone();
    w.tabs[0].change(Doc::default());
    // Preferences in drawing A switches the user library off.
    let before = crate::monomers::global();
    let u = v.iter().position(|s| s.name == "Review user").unwrap();
    v[u].enabled = false;
    libs::keep_used(&w.tabs[0].doc);
    libs::save_settings(v.clone());
    w.keep_monomers(before);
    assert_eq!(w.tabs[1].doc.analyze().formula(), fb, "the other drawing");
    assert_eq!(gone.analyze().formula(), fa, "the undo history");
    w.tabs[0].history(true);
    assert_eq!(w.tabs[0].doc.analyze().formula(), fa, "after Undo");
    let saved = crate::savefmt::encode(&w.tabs[1].doc, "cdxml", true, "").unwrap();
    libs::reset_test_state();
    let r = Doc::parse(&String::from_utf8_lossy(&saved), "cdxml").unwrap();
    assert_eq!(r.analyze().formula(), fb, "the other drawing saved and reopened without the library");
    // Forgotten document monomers are not brought back.
    let (_, mut v) = review14_user_library("tabs2", "BpZr");
    let mut e = Editor::default();
    e.paste_text(Cmd::PasteHelm, "PEPTIDE1{A.[BpZr].G}$$$$V2.0").unwrap();
    let before = crate::monomers::global();
    let u = v.iter().position(|s| s.name == "Review user").unwrap();
    v.remove(u);
    libs::save_settings(v);
    assert!(libs::keep_lost(&[&e.doc], before));
    assert!(crate::residue_lib::monomer_of("BpZr").is_some());
    let before = crate::monomers::global();
    libs::clear_documents();
    assert!(!libs::keep_lost(&[&e.doc], before));
    assert!(crate::residue_lib::monomer_of("BpZr").is_none());
    libs::reset_test_state();
}


/// Review 14: random sessions that switch a user library on and off, undo,
/// redo, save and reopen through every format while other drawings are open,
/// and open documents whose carried monomers are well-formed JSON but
/// hostile (symbols of other monomers, of labels, of nothing; SMILES with
/// no, one or many points, huge or invalid). Nothing panics; a drawing that
/// had a formula keeps it through every library switch; whatever reads
/// saves and reads back with the same atoms.
#[test]
fn review14_library_switches_and_hostile_document_monomers() {
    use crate::monomer_libs as libs;
    let rounds: usize = std::env::var("FUZZ_R14_REVIEW").ok().and_then(|v| v.parse().ok()).unwrap_or(60);
    let mut r = Rng(0x0014_4e71);
    const SYMBOLS: &[&str] = &["BpQa", "A", "G", "Ala", "?", "", " ", "D-Ala", "dA", "Lab", "NH2", "Ph", "BpQa ", "Bp\u{e9}", "BpQaBpQaBpQaBpQa", "R", "Xx_1", "[x]", "Bp\"q", "Cys", "OH", "Bead"];
    const POLYMERS: &[&str] = &["PEPTIDE", "RNA", "CHEM", "BLOB", "peptide", "", "DNA"];
    let big = format!("[*:1]N{}C(=O)[*:2]", "C(C)".repeat(400));
    let smiles: Vec<String> = vec![
        "[*:1]NC(CC)(CC)C(=O)[*:2]".into(),
        "[*:1]NCC(=O)[*:2]".into(),
        "NCC(=O)O".into(),
        "[*:1]NCC(=O)[*:1]".into(),
        "[*:1]N[C@@H](CS[*:3])C(=O)[*:2]".into(),
        "[*:1][*:2]".into(),
        "[*:1]NC(C[*:3])(C[*:4])C(=O)[*:2]".into(),
        "((((".into(),
        "".into(),
        big,
        "[*:1]N1CCC1C(=O)[*:2]".into(),
        "[*:9]NCC(=O)[*:2]".into(),
    ];
    let caps: Vec<Vec<(u8, String)>> = vec![
        vec![(1, "H".into()), (2, "O".into())],
        vec![(1, "H".into()), (2, "H".into())],
        vec![(1, "H".into())],
        vec![],
        vec![(1, "H".into()), (2, "O".into()), (3, "H".into())],
        vec![(1, "Xx".into()), (2, "O".into())],
    ];
    let hostile = |r: &mut Rng| -> Vec<libs::Entry> {
        (0..1 + r.below(4))
            .map(|_| libs::Entry {
                name: "hostile".into(),
                polymer: POLYMERS[r.below(POLYMERS.len())].into(),
                role: ["Backbone", "Branch", "", "Undefined"][r.below(4)].into(),
                symbol: SYMBOLS[r.below(SYMBOLS.len())].into(),
                natural: ["G", "", "X", "Ala"][r.below(4)].into(),
                smiles: smiles[r.below(smiles.len())].clone(),
                rgroups: libs::rgroups(&caps[r.below(caps.len())]),
                deprecated: [None, Some(true), Some(false)][r.below(3)],
                ..Default::default()
            })
            .collect()
    };
    for round in 0..rounds {
        let (_, mut v) = review14_user_library(&format!("fz{}", round % 3), "BpQa");
        let mut w = crate::workspace::Workspace::new();
        let helms = ["PEPTIDE1{A.[BpQa].G}$$$$V2.0", "PEPTIDE1{C.[BpQa].[dA].C}$PEPTIDE1,PEPTIDE1,1:R3-4:R3$$$V2.0", "PEPTIDE1{[BpQa].?.G}$$$$V2.0"];
        w.tabs[0].paste_text(Cmd::PasteHelm, helms[r.below(helms.len())]).unwrap();
        let mut b = Editor::default();
        b.paste_text(Cmd::PasteHelm, helms[r.below(helms.len())]).unwrap();
        w.insert(b);
        let mut log = vec![];
        let formulas: Vec<String> = w.tabs.iter().map(|t| t.doc.analyze().formula()).collect();
        for step in 0..6 {
            let t = r.below(w.tabs.len());
            match r.below(6) {
                0 => {
                    let before = crate::monomers::global();
                    let u = v.iter().position(|s| s.name == "Review user").unwrap();
                    v[u].enabled = !v[u].enabled;
                    log.push(format!("library {}", v[u].enabled));
                    libs::keep_used(&w.tabs[w.current].doc);
                    libs::save_settings(v.clone());
                    w.keep_monomers(before);
                }
                1 => {
                    log.push(format!("undo {t}"));
                    w.tabs[t].history(true);
                }
                2 => {
                    log.push(format!("redo {t}"));
                    w.tabs[t].history(false);
                }
                3 => {
                    let ext = ["cdxml", "cdx", "bond"][r.below(3)];
                    log.push(format!("resave {t} {ext}"));
                    let bytes = crate::savefmt::encode(&w.tabs[t].doc, ext, true, "").unwrap();
                    let d = if ext == "cdx" { Doc::from_cdx(&bytes) } else { Doc::parse(&String::from_utf8_lossy(&bytes), ext) };
                    let d = d.unwrap_or_else(|e| panic!("round {round} {log:?}: {e}"));
                    w.tabs[t].change(d);
                }
                4 => {
                    // A hostile document opened in a new tab.
                    let entries = hostile(&mut r);
                    let json = serde_json::to_string(&entries).unwrap();
                    let mut d = w.tabs[t].doc.clone();
                    d.monomers = entries;
                    let ext = ["cdxml", "cdx", "bond"][r.below(3)];
                    log.push(format!("hostile {ext} {json}"));
                    let bytes = crate::savefmt::encode(&d, ext, true, "").unwrap();
                    let bytes = if ext == "cdxml" {
                        let mut s = String::from_utf8_lossy(&bytes).into_owned();
                        if let Some(at) = s.find(" BondpaperMonomers=\"") {
                            let start = at + " BondpaperMonomers=\"".len();
                            let end = start + s[start..].find('"').unwrap();
                            s.replace_range(at..end + 1, "");
                        }
                        s.replacen("<CDXML", &format!(r#"<CDXML BondpaperMonomers="{}""#, crate::files::escape(&json)), 1).into_bytes()
                    } else {
                        bytes
                    };
                    let opened = if ext == "cdx" { Doc::from_cdx(&bytes) } else { Doc::parse(&String::from_utf8_lossy(&bytes), ext) };
                    if let Ok(d) = opened {
                        let _ = d.analyze();
                        let _ = crate::biopoly::chains(&d);
                        let _ = crate::biopoly::helm_of(&d);
                        for x in ["cdxml", "cdx", "bond"] {
                            let out = crate::savefmt::encode(&d, x, true, "").unwrap();
                            let back = if x == "cdx" { Doc::from_cdx(&out) } else { Doc::parse(&String::from_utf8_lossy(&out), x) };
                            let back = back.unwrap_or_else(|e| panic!("round {round} {log:?} {x}: {e}"));
                            assert_eq!(back.atoms.len(), d.atoms.len(), "round {round} {log:?} {x}");
                        }
                        w.insert(Editor { doc: d, ..Default::default() });
                    }
                }
                _ => {
                    log.push(format!("expand/contract {t}"));
                    let e = &mut w.tabs[t];
                    if let Some(c) = crate::biopoly::chains(&e.doc).first().cloned() {
                        e.selection = Default::default();
                        e.selection.atoms = vec![c.residues[0]];
                        e.bio_expand();
                        e.selection = Default::default();
                        e.bio_contract();
                    }
                }
            }
            let _ = step;
            for (k, f) in formulas.iter().enumerate() {
                let e = &w.tabs[k];
                if !f.contains('R') && e.undo.is_empty() && e.redo.is_empty() {
                    assert_eq!(&e.doc.analyze().formula(), f, "round {round} {log:?}: tab {k}");
                }
                let _ = crate::biopoly::helm_of(&e.doc);
                assert_consistent(e, &format!("round {round} {log:?}"));
            }
        }
    }
    libs::reset_test_state();
}

/// Review 14: HELM edge cases with `?`, repeats, BLOBs, strands and CHEM
/// linkers either paste and copy back the same through every format, or
/// refuse with a message; the status line names a BLOB left out of the
/// formula (a BLOB alone said "Pasted 0 residues").
#[test]
fn review14_helm_edge_cases_paste_or_refuse() {
    crate::monomer_libs::reset_test_state();
    for (h, ok) in [
        ("PEPTIDE1{?}$$$$V2.0", false),
        ("PEPTIDE1{A.?}$$$$V2.0", true),
        ("PEPTIDE1{?.A}$$$$V2.0", true),
        ("PEPTIDE1{[ac].?.[am]}$$$$V2.0", false),
        ("PEPTIDE1{A'3'}$$$$V2.0", true),
        ("PEPTIDE1{(A.G)'2-4'}$$$$V2.0", false),
        ("PEPTIDE1{(A.?)'2'}$$$$V2.0", true),
        ("RNA1{R(?)P.R(A)}$$$$V2.0", false),
        ("RNA1{(R(A)P)'2'.R(C)}$$$$V2.0", true),
        ("BLOB1{Bead}$$$$V2.0", true),
        ("PEPTIDE1{A.G}|BLOB1{Bead}$PEPTIDE1,BLOB1,1:R1-?:?|PEPTIDE1,BLOB1,2:R2-?:?$$$V2.0", true),
        ("PEPTIDE1{C.?.C}$PEPTIDE1,PEPTIDE1,1:R3-3:R3$$$V2.0", true),
        ("PEPTIDE1{A.G.?}$PEPTIDE1,PEPTIDE1,1:R1-3:R2$$$V2.0", true),
        ("PEPTIDE1{C.G.C}|CHEM1{[SMCC]}$PEPTIDE1,CHEM1,1:R3-1:R1|PEPTIDE1,CHEM1,3:R3-1:R2$$$V2.0", true),
        ("PEPTIDE1{(A)'10000'}$$$$V2.0", false),
    ] {
        let mut e = Editor::default();
        let res = e.paste_text(Cmd::PasteHelm, h);
        assert_eq!(res.is_ok(), ok, "{h}: {res:?}");
        if !ok {
            assert!(e.doc.atoms.is_empty(), "{h}");
            continue;
        }
        if h.contains("BLOB") {
            assert!(e.status.contains("BLOB Bead not in the formula") && !e.status.contains("0 residues"), "{h}: {}", e.status);
        }
        let f = e.doc.analyze().formula();
        let copy = e.copy_as_text(Cmd::CopyHelm).unwrap_or_else(|err| panic!("{h}: {err}"));
        for x in ["cdxml", "cdx", "bond"] {
            let out = crate::savefmt::encode(&e.doc, x, true, "").unwrap();
            let back = if x == "cdx" { Doc::from_cdx(&out) } else { Doc::parse(&String::from_utf8_lossy(&out), x) }.unwrap();
            assert_eq!(back.analyze().formula(), f, "{h} via {x}");
            let ee = Editor { doc: back, ..Default::default() };
            assert_eq!(ee.copy_as_text(Cmd::CopyHelm).unwrap(), copy, "{h} via {x}");
        }
    }
}

/// Review 14: reading the attachment points of a bridge matched the
/// residue node's inner fragment into the residue's structure scanning
/// every bond for every candidate atom at every step: an 80-atom inner
/// fragment against a large document monomer took 0.86 s per node (300
/// side-chain carbons, 1.4 s at 380), so a file of such nodes hung.
#[test]
fn review14_a_hostile_residue_node_reads_quickly() {
    use crate::monomer_libs as libs;
    libs::reset_test_state();
    let dir = std::env::temp_dir().join(format!("bondpaper_probe14_big_{}", std::process::id()));
    let _ = std::fs::remove_dir_all(&dir);
    std::fs::create_dir_all(&dir).unwrap();
    let path = dir.join("lib.json");
    let side = "C".repeat(380);
    let e = libs::Entry {
        name: "big".into(),
        polymer: "PEPTIDE".into(),
        role: "Backbone".into(),
        symbol: "BpBig".into(),
        natural: "C".into(),
        smiles: format!("[*:1]NC({side}S[*:3])C(=O)[*:2]"),
        rgroups: libs::rgroups(&[(1, "H".into()), (2, "O".into()), (3, "H".into())]),
        ..Default::default()
    };
    libs::write_file(&path, &[e]).unwrap();
    let mut v = libs::settings();
    let at = v.len() - 1;
    v.insert(at, libs::LibrarySetting::new("Big", libs::Source::User(path)));
    libs::save_settings(v);
    let mut ed = Editor::default();
    ed.paste_text(Cmd::PasteHelm, "PEPTIDE1{[BpBig].G.C}$PEPTIDE1,PEPTIDE1,1:R3-3:R3$$$V2.0").unwrap();
    let xml = ed.doc.cdxml();
    let t = std::time::Instant::now();
    let d0 = Doc::parse(&xml, "cdxml").unwrap();
    eprintln!("honest read {:?} {}", t.elapsed(), d0.analyze().formula());
    let at = xml.find(">BpBig<").unwrap();
    // (R15-2: a user-library residue is written in ChemDraw's monomer form,
    // its structure inside the node like a nickname's.)
    let nick = xml[..at].rfind("NodeType=\"Monomer\"").unwrap();
    let node = xml[..nick].rfind("<n id=").unwrap();
    let fs = node + xml[node..].find("<fragment").unwrap();
    let fe = fs + xml[fs..].find("</fragment>").unwrap() + "</fragment>".len();
    let mut frag = String::from(r#"<fragment id="8000">"#);
    for k in 0..80 {
        frag += &format!(r#"<n id="{}" p="0 0"/>"#, 8001 + k);
        if k > 0 {
            frag += &format!(r#"<b id="{}" B="{}" E="{}"/>"#, 8200 + k, 8000 + k, 8001 + k);
        }
    }
    frag += r#"<n id="8100" p="0 0" NodeType="ExternalConnectionPoint"/><b id="8300" B="8080" E="8100"/></fragment>"#;
    let hostile = format!("{}{}{}", &xml[..fs], frag, &xml[fe..]);
    let t = std::time::Instant::now();
    let d = Doc::parse(&hostile, "cdxml").unwrap();
    let took = t.elapsed();
    eprintln!("hostile read {took:?}");
    assert!(took < std::time::Duration::from_millis(500), "{took:?}");
    assert_eq!(d.atoms.len(), d0.atoms.len());
    // The honest file's bridge still reads at its points.
    assert_eq!(Editor { doc: d0, ..Default::default() }.copy_as_text(Cmd::CopyHelm).unwrap(), "PEPTIDE1{[BpBig].G.C}$PEPTIDE1,PEPTIDE1,1:R3-3:R3$$$V2.0");
    libs::reset_test_state();
}

/// Review 14: Merge Side Chains names its document monomers `Lys1`, `Lys2`
/// … afresh in every session, so two documents made on different days both
/// carried a `Lys1` with different structures. Opened in one session, the
/// second read as the first one's structure (a status note only), and
/// saving it replaced its own definition for good. The second now keeps its
/// chemistry under a free symbol.
#[test]
fn review14_two_documents_with_the_same_merged_symbol_keep_their_chemistry() {
    use crate::monomer_libs as libs;
    // H-Ala-Lys-Gly-OH with `n` carbons drawn on the Lys side chain, merged.
    let merged = |n: usize| -> (Doc, String, Vec<Vec<u8>>) {
        libs::reset_test_state();
        let mut e = Editor::default();
        e.paste_text(Cmd::PasteHelm, "PEPTIDE1{A.K.G}$$$$V2.0").unwrap();
        let lys = crate::biopoly::chains(&e.doc)[0].residues[1];
        let mut prev = lys;
        for k in 0..n {
            let p = e.doc.atoms[prev].p + vec2(10. * k as f32, 30.);
            let c = e.doc.add(p, "C");
            e.doc.link(prev, c, 1);
            prev = c;
        }
        e.selection.atoms = vec![lys];
        e.bio_merge();
        assert!(e.error.is_none(), "{:?}", e.error);
        let c = crate::biopoly::chains(&e.doc)[0].clone();
        assert_eq!(e.doc.atoms[c.residues[1]].e, "Lys1");
        let f = e.doc.analyze().formula();
        let files = ["cdxml", "cdx", "bond"].iter().map(|x| crate::savefmt::encode(&e.doc, x, true, "").unwrap()).collect();
        (e.doc, f, files)
    };
    let (_, fa, files_a) = merged(1);
    let (_, fb, files_b) = merged(2);
    assert_eq!((fa.as_str(), fb.as_str()), ("C12H24N4O4", "C13H26N4O4"));
    let read = |ext: &str, bytes: &[u8]| if ext == "cdx" { Doc::from_cdx(bytes).unwrap() } else { Doc::parse(&String::from_utf8_lossy(bytes), ext).unwrap() };
    for (k, ext) in ["cdxml", "cdx", "bond"].into_iter().enumerate() {
        let (fa_bytes, fb_bytes) = (&files_a[k], &files_b[k]);
        libs::reset_test_state();
        let ra = read(ext, fa_bytes);
        let _ = libs::take_notes();
        let rb = read(ext, fb_bytes);
        let notes = libs::take_notes();
        assert_eq!(ra.analyze().formula(), fa, "{ext}: the first document");
        assert_eq!(rb.analyze().formula(), fb, "{ext}: the second document");
        assert!(notes.iter().any(|n| n.contains("it is Lys2 here")), "{ext}: {notes:?}");
        let ha = Editor { doc: ra.clone(), ..Default::default() }.copy_as_text(Cmd::CopyHelm).unwrap();
        let hb = Editor { doc: rb.clone(), ..Default::default() }.copy_as_text(Cmd::CopyHelm).unwrap();
        assert_eq!((ha.as_str(), hb.as_str()), ("PEPTIDE1{A.[Lys1].G}$$$$V2.0", "PEPTIDE1{A.[Lys2].G}$$$$V2.0"), "{ext}");
        // Opened again in the same session: the same symbol, no third one.
        let rb2 = read(ext, fb_bytes);
        assert_eq!(rb2.atoms.iter().map(|x| &x.e).collect::<Vec<_>>(), rb.atoms.iter().map(|x| &x.e).collect::<Vec<_>>(), "{ext}");
        assert!(crate::residue_lib::monomer_of("Lys3").is_none(), "{ext}");
        // Saved again and opened alone, the second keeps its structure.
        let again = crate::savefmt::encode(&rb, ext, true, "").unwrap();
        libs::reset_test_state();
        assert_eq!(read(ext, &again).analyze().formula(), fb, "{ext}: the second document resaved");
        // The same document twice changes nothing.
        libs::reset_test_state();
        let once = read(ext, fa_bytes);
        let twice = read(ext, fa_bytes);
        assert_eq!(once.atoms.iter().map(|x| &x.e).collect::<Vec<_>>(), twice.atoms.iter().map(|x| &x.e).collect::<Vec<_>>(), "{ext}");
    }
    libs::reset_test_state();
}


/// Review 14: a BLOB on the side chain of a chain's first or last residue
/// read as joined at that end once the end had no terminus label: hiding
/// the termini (a display setting) changed the formula and Copy As HELM's
/// `R3` to `R2` or `R1`, and so did pasting such HELM into a document with
/// the termini hidden, or placing the BLOB there with the Monomer tool.
#[test]
fn review14_a_side_chain_blob_on_an_end_residue_stays_on_the_side_chain() {
    crate::monomer_libs::reset_test_state();
    let hide = |d: &mut Doc| {
        let old = d.display.bio.clone();
        d.display.bio.termini = false;
        crate::bio_display::doc_changed(d, &old);
    };
    for h in [
        "PEPTIDE1{G.K}|BLOB1{Bead}$PEPTIDE1,BLOB1,2:R3-?:?$$$V2.0",
        "PEPTIDE1{K.G}|BLOB1{Bead}$PEPTIDE1,BLOB1,1:R3-?:?$$$V2.0",
        "PEPTIDE1{K}|BLOB1{Bead}$PEPTIDE1,BLOB1,1:R3-?:?$$$V2.0",
        "PEPTIDE1{G.K}|BLOB1{Bead}$PEPTIDE1,BLOB1,2:R2-?:?$$$V2.0",
    ] {
        let mut e = Editor::default();
        e.paste_text(Cmd::PasteHelm, h).unwrap();
        let f = e.doc.analyze().formula();
        assert_eq!(e.copy_as_text(Cmd::CopyHelm).unwrap(), h);
        hide(&mut e.doc);
        assert_eq!(e.doc.analyze().formula(), f, "{h}: termini hidden");
        assert_eq!(e.copy_as_text(Cmd::CopyHelm).unwrap(), h, "{h}: termini hidden");
        // Pasted into a document whose termini are hidden.
        let mut e = Editor::default();
        hide(&mut e.doc);
        e.paste_text(Cmd::PasteHelm, h).unwrap();
        assert_eq!(e.doc.analyze().formula(), f, "{h}: pasted with the termini hidden");
        assert_eq!(e.copy_as_text(Cmd::CopyHelm).unwrap(), h, "{h}: pasted with the termini hidden");
    }
    // The Monomer tool on the first residue's side chain, termini hidden.
    let mut e = Editor::default();
    e.paste_text(Cmd::PasteHelm, "PEPTIDE1{K.G}$$$$V2.0").unwrap();
    hide(&mut e.doc);
    let k = crate::biopoly::chains(&e.doc)[0].residues[0];
    crate::blob::place(&mut e.doc, Some(k), V::ZERO, "Bead").unwrap();
    assert_eq!(e.copy_as_text(Cmd::CopyHelm).unwrap(), "PEPTIDE1{K.G}|BLOB1{Bead}$PEPTIDE1,BLOB1,1:R3-?:?$$$V2.0");
}

/// R15-3 fuzz: random strands of library sugars, bases and phosphates
/// (LNA, MOE, 5-methylcytosine among them, hand-written in
/// `tests_r15_3`). Paste Special ▸ HELM either draws residues with the
/// formula of the atom-by-atom build and copies back as the same HELM, or
/// draws the atoms; random strand edits keep a strand whose residues are
/// its HELM; damaged generated labels are no residues and never panic.
#[test]
fn r15_3_random_modified_strands_keep_the_molecule() {
    use crate::biopoly;
    crate::tests_r15_3::install();
    let rounds: usize = std::env::var("FUZZ_R15_3").ok().and_then(|v| v.parse().ok()).unwrap_or(150);
    let mut r = Rng(0x15_03);
    let sugars = ["R", "[dR]", "[mR]", "[LR]", "[MOE]"];
    let bases = ["A", "C", "G", "T", "U", "[5meC]"];
    let links = ["P", "[sP]"];
    let lib = crate::monomers::global();
    let formula_of = |h: &str| crate::helm_build::structure(h, lib).map(|d| d.analyze().formula());
    for round in 0..rounds {
        let n = 1 + r.below(6);
        let mut units = vec![];
        for k in 0..n {
            let mut u = format!("{}({})", sugars[r.below(sugars.len())], bases[r.below(bases.len())]);
            if k + 1 < n || r.below(8) == 0 {
                u += links[r.below(links.len())];
            }
            units.push(u);
        }
        let h = format!("RNA1{{{}}}$$$$V2.0", units.join("."));
        let Ok(want) = formula_of(&h) else { continue };
        let (d, residues) = crate::residue_lib::paste(&h, &Doc::default()).unwrap_or_else(|e| panic!("round {round}: {h}: {e}"));
        assert_eq!(crate::labels::expanded(&d).analyze().formula(), want, "round {round}: {h}");
        if !residues {
            // Only a strand that ends in a phosphate stays atoms.
            assert!(h.ends_with("P}$$$$V2.0") || h.ends_with("P]}$$$$V2.0"), "round {round}: {h}");
            continue;
        }
        assert_eq!(crate::helm_read::helm_of(&d).unwrap(), h, "round {round}");
        // A random edit: insert, delete or replace with a random residue.
        let mut e = d.clone();
        let c = biopoly::chains(&e)[0].clone();
        let pos = r.below(c.len() + 1);
        let sugar = sugars[r.below(sugars.len())].trim_matches(['[', ']']);
        let base = bases[r.below(bases.len())].trim_matches(['[', ']']);
        let link = links[r.below(links.len())].trim_matches(['[', ']']);
        let Ok(label) = crate::nucleotide_parts::residue_label(sugar, base, (pos > 0).then_some(link)) else { continue };
        let done = match r.below(3) {
            0 => biopoly::insert(&mut e, &c, pos, &label).map(|_| ()),
            1 if c.len() > 1 => biopoly::delete(&mut e, c.residues[pos.min(c.len() - 1)]),
            _ => biopoly::replace(&mut e, c.residues[pos.min(c.len() - 1)], &label),
        };
        if done.is_err() {
            continue;
        }
        if let Ok(back) = crate::helm_read::helm_of(&e) {
            assert_eq!(crate::labels::expanded(&e).analyze().formula(), formula_of(&back).unwrap(), "round {round}: {h} → {back}");
        }
    }
    // Damaged generated labels.
    let good = ["sP-LR(A)", "MOE(5meC)", "P-dR(U)"];
    for round in 0..300 {
        let mut t: Vec<char> = good[round % good.len()].chars().collect();
        for _ in 0..1 + r.below(3) {
            let k = r.below(t.len() + 1);
            match r.below(3) {
                0 if k < t.len() => t[k] = ['(', ')', '-', 'P', 's', 'A', '[', 'é', ' '][r.below(9)],
                1 if k < t.len() => {
                    t.remove(k);
                }
                _ => t.insert(k, ['(', ')', '-', 'X', '1'][r.below(5)]),
            }
        }
        let s: String = t.into_iter().collect();
        if let Some(g) = crate::nucleotide_parts::resolve(&s) {
            assert_eq!(crate::nucleotide_parts::label(&g.sugar, &g.base, g.phosphate.as_deref()), s);
            assert!(crate::nicknames::parse(g.smiles).is_ok());
        } else if crate::residue_keys::kind_of(&s).is_none() {
            assert_ne!(biopoly::residue_kind(&s), Some(crate::monomers::PolymerType::Rna), "{s}");
        }
        let _ = crate::labels::parse(&s);
    }
}

/// R15-4: random drags of random selections between tabs of the example
/// drawings keep both documents consistent, give one undo step on each
/// side and undo exactly; hostile drop data never panics.
#[test]
fn random_drags_between_tabs_stay_consistent() {
    use crate::dragdrop::{self, DropContent, Offered};
    use crate::selection::Selection;
    let docs: Vec<Doc> = [
        (include_str!("../examples/arrows.bond"), "bond"),
        (include_str!("../examples/captions.bond"), "bond"),
        (include_str!("../examples/illustrations.bond"), "bond"),
        (include_str!("../examples/linked.bond"), "bond"),
        (include_str!("../examples/reaction.cdxml"), "cdxml"),
        (include_str!("../examples/aspirin.smi"), "smi"),
    ]
    .iter()
    .map(|(t, ext)| Doc::parse(t, ext).unwrap())
    .collect();
    let mut r = Rng(0x15_4d_a6);
    let rounds: usize = std::env::var("FUZZ_R15_4").ok().and_then(|v| v.parse().ok()).unwrap_or(60);
    for round in 0..rounds {
        let mut ws = crate::workspace::Workspace::new();
        ws.tabs[0] = editor(docs[r.below(docs.len())].clone());
        ws.insert(editor(docs[r.below(docs.len())].clone()));
        let (from, to) = if r.below(2) == 0 { (0, 1) } else { (1, 0) };
        random_selection(&mut r, &mut ws.tabs[from]);
        if r.below(4) == 0 {
            ws.tabs[from].selection = Selection::all(&ws.tabs[from].doc)
        }
        let set = ws.tabs[from].selection.clone();
        let before = (ws.tabs[from].doc.clone(), ws.tabs[to].doc.clone());
        let copy = r.below(2) == 0;
        let at = (r.below(2) == 0).then(|| vec2(r.f(-3000., 3000.), r.f(-3000., 3000.)));
        let grab = vec2(r.f(-500., 500.), r.f(-500., 500.));
        let what = format!("round {round}: {} atoms, copy {copy}, at {at:?}", set.atoms.len());
        let done = ws.drag_to_tab(from, to, &set, grab, at, copy);
        assert_consistent(&ws.tabs[from], &what);
        assert_consistent(&ws.tabs[to], &what);
        if done {
            assert_eq!(ws.tabs[to].undo.len(), 1, "{what}");
            assert_eq!(ws.tabs[from].undo.len(), usize::from(!copy), "{what}");
            for t in [from, to] {
                ws.tabs[t].history(true);
            }
        }
        assert_eq!(ws.tabs[from].doc, before.0, "{what}");
        assert_eq!(ws.tabs[to].doc, before.1, "{what}");
    }
    // Hostile drop data.
    for _ in 0..300 {
        let n = r.below(200);
        let junk: Vec<u8> = (0..n).map(|_| r.next() as u8).collect();
        let _ = dragdrop::hdrop_paths(&junk);
        let text = String::from_utf8_lossy(&junk).into_owned();
        let _ = dragdrop::parse_token(&text);
        let mut cdx = b"VjCD0100".to_vec();
        cdx.extend(&junk);
        let offered = Offered {
            token: (r.below(2) == 0).then(|| text.clone()),
            cdx: (r.below(2) == 0).then(|| cdx.clone()),
            text: (r.below(2) == 0).then(|| text.clone()),
            mol: (r.below(2) == 0).then(|| junk.clone()),
            emf: (r.below(3) == 0).then(|| junk.clone()),
            files: vec![],
        };
        if let Some(what @ DropContent::Drawing { .. }) = dragdrop::choose(&offered) {
            let mut e = editor(docs[r.below(docs.len())].clone());
            let _ = e.drop_content(what, Some(eframe::egui::pos2(r.f(-1e6, 1e6), r.f(-1e6, 1e6))));
            assert_consistent(&e, "hostile drop");
        }
    }
}

/// R15-5: monomer SMILES with `@`/`@@` and `/` `\` never panic, never
/// change the formula and never write a configuration the drawing does
/// not have; copying a configuration onto a flat copy keeps the formula.
#[test]
fn r15_5_stereo_smiles_and_configuration_copies_stay_the_molecule() {
    let rounds = std::env::var("FUZZ_R15_5").ok().and_then(|v| v.parse().ok()).unwrap_or(300);
    let mut r = Rng(0x5EED_1505);
    let pieces = [
        "C", "/C=C/", "/C=C\\", "\\C=C\\", "[C@H](N)", "[C@@H](O)", "C(=O)", "N", "O", "C1CC=CC1", "c1ccccc1", "/N=C/", "C(C)", "[C@@H](/C=C/C)", "Cl", "[*:1]", "[*:2]",
    ];
    let mut checked = 0;
    for round in 0..rounds {
        let mut s = String::from("C");
        for _ in 0..2 + r.below(5) {
            s += pieces[r.below(pieces.len())];
        }
        // A monomer numbers each attachment point once.
        if s.matches("[*:1]").count() > 1 || s.matches("[*:2]").count() > 1 {
            continue;
        }
        let Ok(d) = Doc::from_smiles(&s) else { continue };
        let what = format!("round {round}: {s}");
        // Every atom numbered, so the read-back atoms are known.
        let mut tagged = d.clone();
        for (i, a) in tagged.atoms.iter_mut().enumerate() {
            a.map = i as u16 + 1
        }
        let st = tagged.stereo();
        if let Ok(out) = crate::monomer_manager::stereo_smiles(&tagged) {
            let back = Doc::from_smiles(&out).unwrap_or_else(|e| panic!("{what} → {out}: {e}"));
            let mut fd = d.clone();
            let mut fb = back.clone();
            for a in fd.atoms.iter_mut().chain(fb.atoms.iter_mut()) {
                a.map = 0
            }
            assert_eq!(fd.analyze().formula(), fb.analyze().formula(), "{what} → {out}");
            let bst = back.stereo();
            let of = |j: usize| back.atoms[j].map as usize - 1;
            // Never the opposite configuration of a drawn one.
            for &(j, c) in &bst.centres {
                let (Some(c), Some(&(_, Some(want)))) = (c, st.centres.iter().find(|x| x.0 == of(j))) else { continue };
                assert_eq!(c, want, "{what} → {out}: centre {}", of(j));
            }
            for &(k, c) in &bst.bonds {
                let (x, y) = (of(back.bonds[k].0), of(back.bonds[k].1));
                let drawn = st.bonds.iter().find(|&&(m, _)| {
                    let b = &tagged.bonds[m];
                    (b.0 == x && b.1 == y) || (b.0 == y && b.1 == x)
                });
                let Some(&(_, want)) = drawn else { continue };
                // Only a bond the writer marked is promised (a mark right
                // before the bracket of an end or of an end's neighbour);
                // an unmarked one reads as the reader's layout gives.
                let before = |i: usize| {
                    let Some(end) = out.find(&format!(":{}]", i + 1)) else { return false };
                    let Some(p) = out[..end].rfind('[') else { return false };
                    p > 0 && matches!(out.as_bytes()[p - 1], b'/' | b'\\')
                };
                let (mut xs, mut ys) = (false, false);
                for b in tagged.bonds.iter().filter(|b| b.2 == 1) {
                    for (e, flag) in [(x, &mut xs), (y, &mut ys)] {
                        if (b.0 == e || b.1 == e) && (before(b.0) || before(b.1)) {
                            *flag = true
                        }
                    }
                }
                if xs && ys {
                    assert_eq!(c, want, "{what} → {out}: double bond {x}={y}");
                }
            }
            checked += 1;
        }
        let mut flat = d.clone();
        for b in &mut flat.bonds {
            if matches!(b.2, 4 | 5) {
                b.2 = 1
            }
        }
        let f = flat.analyze().formula();
        let avoid = [r.below(flat.atoms.len().max(1))];
        crate::monomer_stereo::configure_like(&mut flat, &d, &avoid);
        assert_eq!(flat.analyze().formula(), f, "{what}");
    }
    assert!(checked > rounds / 4, "{checked} of {rounds}");
}

/// R15-2: ChemDraw 23's monomer form (`crate::monomer_form`) damaged at
/// random: attribute values swapped for hostile ones, nodes, bonds and
/// object tags dropped or repeated, CDX bytes changed. Opening never
/// panics, and what opens copies as HELM, saves as CDXML and CDX and opens
/// again. `FUZZ_R15_2` sets the rounds.
#[test]
fn r15_2_damaged_monomer_form_never_panics() {
    let rounds: usize = std::env::var("FUZZ_R15_2").ok().and_then(|v| v.parse().ok()).unwrap_or(150);
    let dir = std::path::PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("tests/fixtures/chemdraw_authored");
    let mut seeds: Vec<String> = ["41c_helm_peptide_bridges", "41d_helm_cyclic", "43_helm_blob", "44_helm_modified_strand", "41b_user_monomer", "41e_helm_caps_repeat"]
        .iter()
        .filter_map(|n| std::fs::read_to_string(dir.join(format!("{n}.cdxml"))).ok())
        .collect();
    let cdx: Vec<Vec<u8>> = ["41c_helm_peptide_bridges", "43_helm_blob", "44_helm_modified_strand"].iter().filter_map(|n| std::fs::read(dir.join(format!("{n}.cdx"))).ok()).collect();
    // Bondpaper's own writes: a BLOB and a carried monomer.
    crate::monomer_libs::reset_test_state();
    let (blob, _) = crate::residue_lib::paste("PEPTIDE1{G.A}|BLOB1{Bead}$PEPTIDE1,BLOB1,2:R2-?:?$$$V2.0", &Doc::default()).unwrap();
    seeds.push(blob.cdxml());
    let (mut e, lys) = crate::tests_r14_9::methyl_lysine();
    e.selection.atoms = vec![lys];
    e.bio_merge();
    seeds.push(e.doc.cdxml());
    const VALUES: &[&str] = &["", "0", "-1", "1", "2", "3", "99999", "4294967296", "1e30", "NaN", "Monomer", "Fragment", "Terminus", "UnlinkedBranch", "Residue", "Peptide", "RNA", "Diamond", "Cyclic", "Bridged", "Staggered", "1 2 3", "8 8 8 8", "R1 H,R2 OH,", "R9 Zz,", "[*:1]C[*:2]", "a b c", "&lt;CDXML&gt;"];
    let mut r = Rng(0x1502_f00d);
    for round in 0..rounds {
        let mut t = seeds[r.below(seeds.len())].clone();
        for _ in 0..1 + r.below(6) {
            match r.below(4) {
                // An attribute value swapped.
                0 | 1 => {
                    let starts: Vec<usize> = t.match_indices("=\"").map(|(i, _)| i + 2).collect();
                    if starts.is_empty() {
                        continue;
                    }
                    let s = starts[r.below(starts.len())];
                    let Some(len) = t[s..].find('"') else { continue };
                    t.replace_range(s..s + len, VALUES[r.below(VALUES.len())]);
                }
                // An element dropped or repeated.
                _ => {
                    let tag = ["<n ", "<b ", "<objecttag ", "<fragment "][r.below(4)];
                    let starts: Vec<usize> = t.match_indices(tag).map(|(i, _)| i).collect();
                    if starts.is_empty() {
                        continue;
                    }
                    let s = starts[r.below(starts.len())];
                    let Some(end) = t[s..].find("/>").map(|e| s + e + 2) else { continue };
                    let chunk = t[s..end].to_string();
                    if chunk.contains('<') && chunk[1..].contains('<') {
                        continue; // not a leaf element
                    }
                    if r.below(2) == 0 {
                        t.replace_range(s..end, "")
                    } else {
                        t.insert_str(end, &chunk)
                    }
                }
            }
        }
        crate::monomer_libs::reset_test_state();
        if let Ok(d) = Doc::parse(&t, "cdxml") {
            let _ = crate::biopolymer::helm_text(&d);
            let xml = d.cdxml();
            let back = Doc::parse(&xml, "cdxml").unwrap_or_else(|e| panic!("round {round}: {e}"));
            // (A damaged chain may read as termini and residues the first
            // time and as written from then on: the second save is the
            // fixed point.)
            let again = Doc::parse(&back.cdxml(), "cdxml").unwrap_or_else(|e| panic!("round {round}: {e}"));
            if again.atoms.len() != back.atoms.len() {
                if let Some(p) = std::env::var_os("R15_2_DUMP") {
                    std::fs::write(std::path::Path::new(&p).join("in.cdxml"), &t).unwrap();
                    std::fs::write(std::path::Path::new(&p).join("out.cdxml"), &xml).unwrap();
                }
            }
            assert_eq!(again.atoms.len(), back.atoms.len(), "round {round}");
            let bytes = d.to_cdx().unwrap_or_else(|e| panic!("round {round}: {e}"));
            Doc::from_cdx(&bytes).unwrap_or_else(|e| panic!("round {round}: {e}"));
        }
        if !cdx.is_empty() {
            let mut b = cdx[r.below(cdx.len())].clone();
            for _ in 0..1 + r.below(8) {
                let i = r.below(b.len());
                b[i] = r.next() as u8;
            }
            if let Ok(d) = Doc::from_cdx(&b) {
                let _ = crate::biopolymer::helm_text(&d);
                let _ = d.cdxml();
            }
        }
    }
    crate::monomer_libs::reset_test_state();
}

/// Round 15 leftovers (`FUZZ_R15_0`, default 200 rounds): random frames
/// through `paste_key::amend` add at most one paste event and never a
/// second one; random strands of stereoisomeric sugars (hand-written
/// 2'-fluoro ribose and arabinose) with mixed phosphates paste as residues
/// and copy back as the same HELM, with the HELM's formula.
#[test]
fn r15_0_paste_key_frames_and_stereoisomer_strands() {
    use crate::monomers::{Library, Monomer, PolymerType, Role};
    use eframe::egui::{Event, Key, Modifiers, RawInput};
    let rounds: usize = std::env::var("FUZZ_R15_0").ok().and_then(|v| v.parse().ok()).unwrap_or(200);
    let mut r = Rng(0x5eed_1500);
    for round in 0..rounds {
        let m = Modifiers { ctrl: r.below(2) == 0, command: r.below(2) == 0, alt: r.below(4) == 0, shift: r.below(3) == 0, mac_cmd: false };
        let mut events = vec![];
        for _ in 0..r.below(4) {
            events.push(match r.below(4) {
                0 => Event::Paste(["", "CCO", "x"][r.below(3)].into()),
                1 => Event::Key { key: [Key::V, Key::C, Key::A][r.below(3)], physical_key: None, pressed: r.below(2) == 0, repeat: false, modifiers: m },
                2 => Event::Text("v".into()),
                _ => Event::Copy,
            });
        }
        let presses = r.below(3) as u32;
        let own = events.iter().any(|e| matches!(e, Event::Paste(_) | Event::Key { key: Key::V, pressed: true, .. }));
        let mut raw = RawInput { modifiers: m, events: events.clone(), ..Default::default() };
        let added = crate::paste_key::amend(&mut raw, presses);
        assert_eq!(added, presses > 0 && (m.ctrl || m.command) && !m.alt && !own, "round {round}: {m:?} {events:?}");
        assert_eq!(raw.events.len(), events.len() + added as usize, "round {round}");
        // Amending again adds nothing.
        assert!(!added || !crate::paste_key::amend(&mut raw, presses), "round {round}");
    }
    let mut lib = Library::built_in();
    let caps = [(1, "H"), (2, "H"), (3, "OH")];
    lib.monomers.insert(0, Monomer::new("aFR", "2'-Fluoroarabinose", PolymerType::Rna, Role::Backbone, "R", "[*:1]OC[C@H]1O[C@@H]([*:3])[C@H](F)[C@@H]1O[*:2]", &caps));
    lib.monomers.push(Monomer::new("fR", "2'-Fluororibose", PolymerType::Rna, Role::Backbone, "R", "[*:1]OC[C@H]1O[C@@H]([*:3])[C@@H](F)[C@@H]1O[*:2]", &caps));
    let lib = crate::monomers::install(lib);
    let mut done = 0;
    for round in 0..rounds.div_ceil(4) {
        let n = 1 + r.below(5);
        let units: Vec<String> = (0..n)
            .map(|k| {
                let sugar = ["fR", "aFR", "R", "dR", "mR"][r.below(5)];
                let base = ["A", "C", "G", "U", "T"][r.below(5)];
                let link = if k + 1 < n { ["P", "[sP]"][r.below(2)] } else { "" };
                let s = if sugar.len() > 1 { format!("[{sugar}]") } else { sugar.to_string() };
                format!("{s}({base}){link}")
            })
            .collect();
        let h = format!("RNA1{{{}}}$$$$V2.0", units.join("."));
        let Ok((d, residues)) = crate::residue_lib::paste(&h, &Doc::default()) else { panic!("round {round}: {h}") };
        if !residues {
            continue;
        }
        let back = crate::helm_read::helm_of(&d).unwrap_or_else(|e| panic!("round {round}: {h}: {e}"));
        assert_eq!(back, h, "round {round}");
        let atoms = crate::helm_build::structure(&h, lib).unwrap();
        assert_eq!(crate::labels::expanded(&d).analyze().formula(), atoms.analyze().formula(), "round {round}: {h}");
        done += 1;
    }
    assert!(done * 2 >= rounds.div_ceil(4), "{done}");
}

/// Review-15: a residue deleted from a modified strand leaves a strand
/// that is still the molecule its own Copy As HELM says. The strand's new
/// first residue must lose the phosphate that joined it to the one before,
/// which `strand_forms::nucleoside_form` did not know for the
/// phosphorothioate labels of the nickname table (`sDNAC`, `sOMeRNAG`): a
/// gapmer's first residue deleted left a dangling 5'-phosphorothioate, one
/// P and one S too many, and the strand was no biopolymer at all.
/// `FUZZ_R15_REVIEW` sets the rounds of the random part.
#[test]
fn review15_a_deleted_residue_leaves_the_strand_its_helm_says() {
    use crate::biopoly;
    crate::tests_r15_3::install();
    let lib = crate::monomers::global();
    let built = |h: &str| crate::helm_build::structure(h, lib).map(|d| d.analyze().formula());
    // The acceptance case: a DNA gapmer with phosphorothioate links.
    let h = "RNA1{[MOE](A)[sP].[dR](C)[sP].[dR](G)[sP].[MOE](T)}$$$$V2.0";
    let (d, residues) = crate::residue_lib::paste(h, &Doc::default()).unwrap();
    assert!(residues);
    let c = biopoly::chains(&d)[0].clone();
    assert_eq!(c.residues.iter().map(|&i| d.atoms[i].e.clone()).collect::<Vec<_>>(), ["MOE(A)", "sDNAC", "sDNAG", "sP-MOE(T)"]);
    let mut e = d.clone();
    biopoly::delete(&mut e, c.residues[0]).unwrap();
    let back = crate::helm_read::helm_of(&e).expect("still a strand");
    assert_eq!(back, "RNA1{[dR](C)[sP].[dR](G)[sP].[MOE](T)}$$$$V2.0");
    assert_eq!(crate::labels::expanded(&e).analyze().formula(), built(&back).unwrap());
    // Every position of every strand of table and generated residues.
    let rounds: usize = std::env::var("FUZZ_R15_REVIEW").ok().and_then(|v| v.parse().ok()).unwrap_or(120);
    let mut r = Rng(0x15_de_1e_7e);
    let sugars = ["R", "[dR]", "[mR]", "[LR]", "[MOE]"];
    let bases = ["A", "C", "G", "T", "U", "[5meC]"];
    let links = ["P", "[sP]"];
    for round in 0..rounds {
        let n = 2 + r.below(5);
        let units: Vec<String> = (0..n)
            .map(|k| {
                let u = format!("{}({})", sugars[r.below(sugars.len())], bases[r.below(bases.len())]);
                if k + 1 < n {
                    u + links[r.below(links.len())]
                } else {
                    u
                }
            })
            .collect();
        let h = format!("RNA1{{{}}}$$$$V2.0", units.join("."));
        let Ok((d, true)) = crate::residue_lib::paste(&h, &Doc::default()) else { continue };
        for pos in 0..n {
            let mut e = d.clone();
            let c = biopoly::chains(&e)[0].clone();
            if biopoly::delete(&mut e, c.residues[pos]).is_err() {
                continue;
            }
            let what = format!("round {round}: {h} less residue {pos}");
            if biopoly::chains(&e).is_empty() {
                continue;
            }
            let back = crate::helm_read::helm_of(&e).unwrap_or_else(|err| panic!("{what}: {err}"));
            assert_eq!(crate::labels::expanded(&e).analyze().formula(), built(&back).unwrap(), "{what} → {back}");
            assert_eq!(biopoly::chains(&e)[0].len(), n - 1, "{what}");
            // At an end the strand is exactly the HELM with that unit gone
            // (and, at the 3' end, without the phosphate that would dangle);
            // in the middle the surviving residue keeps its own phosphate,
            // which may be the other kind, so only the formula is checked.
            let mut want: Vec<String> = units.clone();
            want.remove(pos);
            if pos + 1 == n {
                let last = want.len() - 1;
                let u = &want[last];
                let cut = u.find(')').map(|i| i + 1).unwrap_or(u.len());
                want[last] = u[..cut].to_string();
            }
            if pos == 0 || pos + 1 == n {
                assert_eq!(back, format!("RNA1{{{}}}$$$$V2.0", want.join(".")), "{what}");
            }
        }
    }
}

/// Review-15: drops of real ChemDraw and Bondpaper documents damaged at
/// random (attribute values swapped, elements dropped or repeated, CDX
/// bytes changed, the data truncated) never panic and never leave the
/// editor inconsistent; the drop never takes longer than a few seconds.
/// `FUZZ_R15_REVIEW` sets the rounds.
#[test]
fn review15_damaged_drop_payloads_never_panic() {
    use crate::dragdrop::{self, DropContent, Offered};
    let rounds: usize = std::env::var("FUZZ_R15_REVIEW").ok().and_then(|v| v.parse().ok()).unwrap_or(120);
    let dir = std::path::PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("tests/fixtures/chemdraw_authored");
    let mut xml: Vec<String> = ["41a_helm_dna", "41c_helm_peptide_bridges", "43_helm_blob", "44_helm_modified_strand", "41b_user_monomer", "36_page_definitions"]
        .iter()
        .filter_map(|n| std::fs::read_to_string(dir.join(format!("{n}.cdxml"))).ok())
        .collect();
    let mut cdx: Vec<Vec<u8>> = ["41a_helm_dna", "43_helm_blob", "44_helm_modified_strand"].iter().filter_map(|n| std::fs::read(dir.join(format!("{n}.cdx"))).ok()).collect();
    // Bondpaper's own: a BLOB on a strand and a document monomer.
    crate::monomer_libs::reset_test_state();
    let (blob, _) = crate::residue_lib::paste("RNA1{R(A)P.R(C)}|BLOB1{Bead}$RNA1,BLOB1,4:R2-?:?$$$V2.0", &Doc::default()).unwrap();
    xml.push(blob.cdxml());
    cdx.push(blob.to_cdx().unwrap());
    let (mut m, lys) = crate::tests_r14_9::methyl_lysine();
    m.selection.atoms = vec![lys];
    m.bio_merge();
    xml.push(m.doc.cdxml());
    cdx.push(m.doc.to_cdx().unwrap());
    const VALUES: &[&str] = &["", "0", "-1", "99999", "4294967296", "1e30", "NaN", "Monomer", "Residue", "RNA", "Peptide", "Bead", "Lys1", "sDNAC", "[*:1]C[*:2]", "a b c", "&amp;", "&lt;CDXML&gt;"];
    let mut r = Rng(0x15_d0_09);
    let target = Doc::parse(include_str!("../examples/reaction.cdxml"), "cdxml").unwrap();
    for round in 0..rounds {
        let text = if r.below(2) == 0 {
            let mut t = xml[r.below(xml.len())].clone();
            for _ in 0..1 + r.below(6) {
                match r.below(3) {
                    0 => {
                        let starts: Vec<usize> = t.match_indices("=\"").map(|(i, _)| i + 2).collect();
                        if starts.is_empty() {
                            continue;
                        }
                        let s = starts[r.below(starts.len())];
                        let Some(len) = t[s..].find('"') else { continue };
                        t.replace_range(s..s + len, VALUES[r.below(VALUES.len())]);
                    }
                    1 => {
                        let tag = ["<n ", "<b ", "<objecttag ", "<fragment ", "<t "][r.below(5)];
                        let starts: Vec<usize> = t.match_indices(tag).map(|(i, _)| i).collect();
                        if starts.is_empty() {
                            continue;
                        }
                        let s = starts[r.below(starts.len())];
                        let Some(end) = t[s..].find("/>").map(|e| s + e + 2) else { continue };
                        let chunk = t[s..end].to_string();
                        if chunk[1..].contains('<') {
                            continue;
                        }
                        if r.below(2) == 0 {
                            t.replace_range(s..end, "")
                        } else {
                            t.insert_str(end, &chunk)
                        }
                    }
                    _ => {
                        // Truncated part way (a drag cut short).
                        let k = r.below(t.len());
                        t.truncate(k);
                        if !t.is_char_boundary(k) {
                            continue;
                        }
                    }
                }
            }
            Some(t)
        } else {
            None
        };
        let bytes = if text.is_none() {
            let mut b = cdx[r.below(cdx.len())].clone();
            for _ in 0..1 + r.below(8) {
                let i = r.below(b.len());
                b[i] = r.next() as u8;
            }
            if r.below(4) == 0 {
                let k = r.below(b.len());
                b.truncate(k);
            }
            Some(b)
        } else {
            None
        };
        let offered = Offered {
            token: (r.below(4) == 0).then(|| dragdrop::token(r.next() % 4)),
            cdx: bytes.clone(),
            text: text.clone(),
            mol: None,
            emf: None,
            files: vec![],
        };
        crate::monomer_libs::reset_test_state();
        let started = std::time::Instant::now();
        if let Some(what @ DropContent::Drawing { .. }) = dragdrop::choose(&offered) {
            let mut e = editor(target.clone());
            let _ = e.drop_content(what, (r.below(2) == 0).then(|| eframe::egui::pos2(r.f(-1e5, 1e5), r.f(-1e5, 1e5))));
            assert_consistent(&e, &format!("round {round}"));
            // What landed saves and opens again.
            let x = e.doc.cdxml();
            let back = Doc::parse(&x, "cdxml").unwrap_or_else(|err| panic!("round {round}: {err}"));
            let _ = crate::biopolymer::helm_text(&back);
            let b = e.doc.to_cdx().unwrap_or_else(|err| panic!("round {round}: {err}"));
            Doc::from_cdx(&b).unwrap_or_else(|err| panic!("round {round}: {err}"));
            // One undo step takes the drop back.
            e.history(true);
            assert_eq!(e.doc, target, "round {round}: undo");
        }
        assert!(started.elapsed().as_secs() < 20, "round {round}: {:?}", started.elapsed());
        // The same data read as a drop of text only, or as files.
        if let Some(t) = &text {
            let _ = dragdrop::choose(&Offered { text: Some(t.clone()), ..Default::default() });
        }
        if let Some(b) = &bytes {
            let _ = dragdrop::hdrop_paths(b);
        }
    }
    crate::monomer_libs::reset_test_state();
}

/// Review-15: a drawing whose stereocentres are all mirrored is not the
/// HELM of the library monomers it was drawn from. Reading a residue now
/// falls back to the two drawings' own handedness when the CIP labels
/// disagree (verify-15, so that a strand of LNA residues is recognised at
/// all); this checks that the fallback has not made the match blind to
/// configuration: whatever HELM comes back must describe the molecule in
/// front of it, mirrored centres included.
#[test]
fn review15_a_mirrored_drawing_is_not_the_helm_it_was_drawn_from() {
    use crate::biopoly;
    // The installed ChemDraw libraries when they are there (their sugars
    // carry stereo; the hand-written ones of `tests_r15_3` do not), else
    // those, so the peptide rows still run.
    let mut lib = crate::tests_r15_3::library_with_modified_parts();
    for dir in crate::monomers::chemdraw_dirs() {
        lib.load_dir(&dir);
    }
    let lib = crate::monomers::install(lib);
    let mut read_back = 0;
    for h in [
        "RNA1{[LR](A)[sP].[LR](C)[sP].[LR](G)}$$$$V2.0",
        "RNA1{[MOE](A)[sP].[dR](C)[sP].[MOE](T)}$$$$V2.0",
        "RNA1{R(A)P.R(C)}$$$$V2.0",
        "PEPTIDE1{A.C.K}$$$$V2.0",
        "PEPTIDE1{[dA].C.[dK]}$$$$V2.0",
    ] {
        let Ok((d, true)) = crate::residue_lib::paste(h, &Doc::default()) else { continue };
        let mut full = d.clone();
        let c = biopoly::chains(&full)[0].clone();
        biopoly::expand(&mut full, &c).unwrap_or_else(|e| panic!("{h}: {e}"));
        // A library without stereo (the hand-written parts) has nothing
        // to mirror.
        if !full.bonds.iter().any(|b| matches!(b.2, 4 | 5)) {
            continue;
        }
        // Every wedge becomes a hash and back: the enantiomer.
        let mut mirror = full.clone();
        for b in &mut mirror.bonds {
            b.2 = match b.2 {
                4 => 5,
                5 => 4,
                k => k,
            }
        }
        let want: Vec<Option<char>> = mirror.stereo().centres.iter().map(|c| c.1).collect();
        let flipped: Vec<Option<char>> = full.stereo().centres.iter().map(|c| c.1).collect();
        assert_ne!(want, flipped, "{h}: mirroring changed no CIP label");
        let Ok(back) = crate::helm_read::helm_of(&mirror) else { continue };
        read_back += 1;
        let built = crate::helm_build::structure(&back, lib).unwrap_or_else(|e| panic!("{h} → {back}: {e}"));
        let got: Vec<Option<char>> = built.stereo().centres.iter().map(|c| c.1).collect();
        let count = |v: &[Option<char>], c: char| v.iter().filter(|x| **x == Some(c)).count();
        assert_eq!(
            (count(&got, 'R'), count(&got, 'S')),
            (count(&want, 'R'), count(&want, 'S')),
            "{h}: the mirrored drawing ({want:?}) copies as {back}, which is {got:?}"
        );
    }
    // Not vacuous: some mirrored drawing did come back as a HELM.
    assert!(read_back > 0, "no mirrored drawing was read as a biopolymer");
}

/// R16-1: random chains (peptides of L, D and unusual residues with caps,
/// rings and bridges; DNA, RNA and modified strands; a BLOB on a side
/// chain) pasted from HELM, written as CDXML and CDX and read back give
/// the same HELM and formula; most are written as ChemDraw's monomer
/// nodes, and none names a Bondpaper attribute below the root.
#[test]
fn r16_1_monomer_form_round_trips() {
    let rounds = std::env::var("FUZZ_R16_1").ok().and_then(|v| v.parse().ok()).unwrap_or(60);
    let mut r = Rng(0x5EED_1601);
    crate::monomer_libs::reset_test_state();
    crate::tests_r15_3::install();
    let peptide = ["A", "C", "D", "E", "F", "G", "K", "L", "P", "S", "W", "Y", "[dA]", "[dF]", "[Aib]", "[Nle]"];
    let sugars = ["R", "[dR]", "[mR]", "[LR]", "[MOE]"];
    let bases = ["A", "C", "G", "U", "T", "[5meC]"];
    let links = ["P", "[sP]"];
    let mut monomer_form = 0;
    for round in 0..rounds {
        let helm = match r.below(3) {
            0 | 1 => {
                let n = 2 + r.below(7);
                let mut units: Vec<String> = (0..n).map(|_| peptide[r.below(peptide.len())].to_string()).collect();
                match r.below(5) {
                    // A ring.
                    0 => format!("PEPTIDE1{{{}}}$PEPTIDE1,PEPTIDE1,{n}:R2-1:R1$$$V2.0", units.join(".")),
                    // A disulfide bridge.
                    1 if n >= 3 => {
                        units[0] = "C".into();
                        units[n - 1] = "C".into();
                        format!("PEPTIDE1{{{}}}$PEPTIDE1,PEPTIDE1,1:R3-{n}:R3$$$V2.0", units.join("."))
                    }
                    // Caps.
                    2 => {
                        units.insert(0, "[ac]".into());
                        if r.below(2) == 0 {
                            units.push("[am]".into())
                        }
                        format!("PEPTIDE1{{{}}}$$$$V2.0", units.join("."))
                    }
                    // A BLOB on a cysteine.
                    3 => {
                        units[n - 1] = "C".into();
                        format!("PEPTIDE1{{{}}}|BLOB1{{Bead}}$PEPTIDE1,BLOB1,{n}:R3-?:?$$$V2.0", units.join("."))
                    }
                    _ => format!("PEPTIDE1{{{}}}$$$$V2.0", units.join(".")),
                }
            }
            _ => {
                let n = 1 + r.below(6);
                let dna = r.below(2) == 0;
                let parts: Vec<String> = (0..n)
                    .map(|k| {
                        let sugar = if dna { "[dR]" } else { sugars[r.below(sugars.len())] };
                        let base = bases[r.below(bases.len())];
                        let link = if k + 1 < n { links[r.below(links.len())] } else { "" };
                        format!("{sugar}({base}){link}")
                    })
                    .collect();
                format!("RNA1{{{}}}$$$$V2.0", parts.join("."))
            }
        };
        let what = format!("round {round}: {helm}");
        let Ok((d, true)) = crate::residue_lib::paste(&helm, &Doc::default()) else { continue };
        let want = crate::biopolymer::helm_text(&d).unwrap_or_else(|e| panic!("{what}: {e}"));
        let f = crate::labels::expanded(&d).analyze().formula();
        let xml = d.cdxml();
        if xml.contains("NodeType=\"Monomer\"") {
            monomer_form += 1
        }
        let opts = roxmltree::ParsingOptions { allow_dtd: true, nodes_limit: 4_000_000 };
        let doc = roxmltree::Document::parse_with_options(&xml, opts).unwrap();
        // (Verify-18, `FUZZ_R16_1=300` round 211: a long strand laid out by
        // R17-2 may outgrow the page, and `BondpaperPages` on the page is
        // the page count, as in `r17_1_inline_residue_chains_round_trip`.)
        for n in doc.descendants().filter(|n| n.is_element() && *n != doc.root_element() && !n.has_tag_name("page")) {
            assert!(n.attributes().all(|a| !a.name().starts_with("Bondpaper")), "{what}: {}", n.tag_name().name());
        }
        for (how, back) in [
            ("cdxml", Doc::parse(&xml, "cdxml").unwrap_or_else(|e| panic!("{what}: {e}"))),
            ("cdx", Doc::from_cdx(&d.to_cdx().unwrap()).unwrap_or_else(|e| panic!("{what}: {e}"))),
        ] {
            assert_eq!(crate::biopolymer::helm_text(&back).as_deref(), Ok(want.as_str()), "{what}: {how}");
            assert_eq!(crate::labels::expanded(&back).analyze().formula(), f, "{what}: {how}");
            assert_eq!(back.atoms.len(), d.atoms.len(), "{what}: {how}");
        }
    }
    crate::monomer_libs::reset_test_state();
    assert!(monomer_form * 4 >= rounds * 3, "only {monomer_form} of {rounds} in the monomer form");
}

/// R16-2 (E1): random drawings with heteroatom labels, moved anywhere and
/// in either style: the EMF's label outlines stay on their atoms and inside
/// the frame (`FUZZ_R16_2` rounds, default 40).
#[test]
fn r16_2_emf_labels_follow_their_atoms() {
    let pool = ["O", "N", "Cl", "Br", "S", "F", "I"];
    let mut r = Rng(0x16_2e_f1);
    let rounds: usize = std::env::var("FUZZ_R16_2").ok().and_then(|v| v.parse().ok()).unwrap_or(40);
    for round in 0..rounds {
        let len = 2 + r.below(6);
        let mut smiles = String::new();
        for i in 0..len {
            smiles.push('C');
            if r.below(2) == 0 && i + 1 < len {
                smiles += &format!("({})", pool[r.below(pool.len())]);
            }
        }
        smiles += pool[r.below(pool.len())];
        let mut d = Doc::from_smiles(&smiles).unwrap();
        let shift = vec2(r.below(2000) as f32 - 1000., r.below(2000) as f32 - 1000.);
        for a in &mut d.atoms {
            a.p += shift;
        }
        if r.below(2) == 0 {
            crate::docstyle::apply_preset(&mut d, crate::docstyle::preset("ACS Document 1996").unwrap());
        }
        let labels = d.atoms.iter().filter(|a| a.e != "C").count();
        let emf = d.emf(r.below(2) == 0).unwrap();
        assert_eq!(crate::tests_r16_2::labels_sit_on_their_atoms(&d, &emf), labels, "round {round}: {smiles}");
    }
}

/// R16-4 (`FUZZ_R16_4`, default 300 rounds): random Structure menus
/// (shuffled commands, submenus, separators and context actions) through
/// `menu_fit::arrange` keep every command exactly once, open each group as
/// a submenu, and leave no leading, trailing or doubled separator; random
/// editors' real menus keep every command of their `commands::TABLE` rows.
#[test]
fn r16_4_menu_regrouping_keeps_every_command() {
    use crate::commands::{menu_of, Cmd, Menu, TABLE};
    use crate::menus::{flat_cmds, menu_layout, Act, Item};
    let rounds: usize = std::env::var("FUZZ_R16_4").ok().and_then(|v| v.parse().ok()).unwrap_or(300);
    let mut r = Rng(0x5eed_1604);
    let pool: Vec<Cmd> = TABLE.iter().map(|row| row.0).filter(|&c| menu_of(c) == Menu::Structure).collect();
    let sorted = |v: Vec<Cmd>| {
        let mut v: Vec<String> = v.into_iter().map(|c| format!("{c:?}")).collect();
        v.sort();
        v
    };
    for round in 0..rounds {
        let mut v = vec![];
        for _ in 0..r.below(40) {
            v.push(match r.below(6) {
                0 => Item::Sep,
                1 => Item::Sub(["Biopolymer", "Reaction Numbering", "Query", "Other"][r.below(4)], vec![Item::Cmd(pool[r.below(pool.len())])], true),
                2 => Item::Act { text: "R-Logic…".into(), act: Act::RLogic, on: None, enabled: true },
                _ => Item::Cmd(pool[r.below(pool.len())]),
            })
        }
        let before = sorted(flat_cmds(&v));
        let mut after = v.clone();
        crate::menu_fit::arrange(Menu::Structure, &mut after);
        assert_eq!(sorted(flat_cmds(&after)), before, "round {round}: {v:?}");
        assert!(after.first() != Some(&Item::Sep) && after.last() != Some(&Item::Sep), "round {round}");
        assert!(after.windows(2).all(|w| !(w[0] == Item::Sep && w[1] == Item::Sep)), "round {round}");
        // Regrouping twice changes nothing more than the first time did,
        // apart from groups nested inside themselves, which never happens.
        let mut again = after.clone();
        crate::menu_fit::arrange(Menu::Structure, &mut again);
        assert_eq!(sorted(flat_cmds(&again)), before, "round {round}");
        // Other menus are left alone.
        let mut other = v.clone();
        crate::menu_fit::arrange(Menu::Edit, &mut other);
        assert_eq!(other, v);
    }
    // Real menus of random editors.
    for round in 0..(rounds / 30).max(3) {
        let mut e = Editor::default();
        for k in 0..r.below(4) {
            let a = e.doc.add(vec2(60. * k as f32, 0.), "C");
            let b = e.doc.add(vec2(60. * k as f32 + 40., 10.), "O");
            e.doc.link(a, b, 1);
        }
        random_selection(&mut r, &mut e);
        for menu in Menu::ALL {
            let cmds = flat_cmds(&menu_layout(&e, menu));
            for row in TABLE.iter().filter(|row| menu_of(row.0) == menu && row.0 != Cmd::ZoomOther) {
                assert!(cmds.contains(&row.0), "round {round}: {:?} left the {} menu", row.0, menu.title());
            }
        }
    }
}

/// R16-3 fuzz: random peptides (standard residues, D forms, Aib, Nle, an
/// acetyl cap), random per-residue style toggles (a residue, a selection,
/// a terminus, nothing picked), per-residue Show Residue ID from the residue
/// menu and Structure ▸ Biopolymer, document defaults changed, and undo.
/// Each step keeps the molecule, is one undo step, and what each residue
/// shows (code or name, number) survives CDXML, CDX, .bond and the
/// text-label form.
#[test]
fn r16_3_per_residue_display_round_trips() {
    use crate::bio_display::{BioAct, Field};
    use crate::biopoly;
    let rounds: usize = std::env::var("FUZZ_R16_3").ok().and_then(|v| v.parse().ok()).unwrap_or(40);
    let mut r = Rng(0x16_3d15);
    const LABELS: &[&str] = &["Ala", "Gly", "Leu", "Phe", "Cys", "Lys", "Ser", "D-Ala", "D-Phe", "Aib", "Nle"];
    let ctx = Context::default();
    let shows = |d: &Doc| -> Vec<Vec<(String, String)>> {
        biopoly::chains(d)
            .iter()
            .map(|c| c.residues.iter().map(|&i| (crate::residue_lib::shown(d, i).unwrap_or_else(|| d.atoms[i].e.clone()), d.atoms[i].number.text.clone())).collect())
            .collect()
    };
    for round in 0..rounds {
        let n = 2 + r.below(9);
        let labels: Vec<String> = (0..n).map(|_| LABELS[r.below(LABELS.len())].to_string()).collect();
        let what = format!("round {round}: {labels:?}");
        let helm = format!(
            "PEPTIDE1{{{}{}}}$$$$V2.0",
            if r.below(3) == 0 { "[ac]." } else { "" },
            labels
                .iter()
                .map(|l| {
                    let m = crate::residue_lib::monomer_of(l).unwrap();
                    if m.symbol.chars().count() == 1 { m.symbol.clone() } else { format!("[{}]", m.symbol) }
                })
                .collect::<Vec<_>>()
                .join(".")
        );
        let mut e = Editor::default();
        if e.paste_text(Cmd::PasteHelm, &helm).is_err() {
            continue;
        }
        e.selection = Default::default();
        let f0 = e.doc.analyze().formula();
        for step in 0..1 + r.below(7) {
            let Some(c) = biopoly::chains(&e.doc).first().cloned() else { break };
            let pick = c.residues[r.below(c.len())];
            let before = e.doc.clone();
            e.selection = Default::default();
            e.error = None;
            let op = r.below(8);
            let what = format!("{what} op {op}");
            match op {
                0 => {
                    e.selection.atoms = vec![pick];
                    e.exec(Cmd::BioToggleStyle, &ctx);
                }
                1 => {
                    e.selection.atoms = c.residues.iter().copied().filter(|_| r.below(2) == 0).collect();
                    e.exec(Cmd::BioToggleStyle, &ctx);
                }
                2 => {
                    e.selection.atoms = c.n_term.into_iter().collect();
                    e.exec(Cmd::BioToggleStyle, &ctx);
                }
                3 => {
                    e.exec(Cmd::BioToggleStyle, &ctx);
                }
                4 => e.bio_act(BioAct::Toggle(pick, Field::ResidueIds)),
                5 => {
                    if r.below(2) == 0 {
                        e.selection.atoms = vec![pick];
                    }
                    e.exec(Cmd::BioResidueIds, &ctx);
                }
                6 => {
                    let old = e.doc.display.bio.clone();
                    let mut d = e.doc.clone();
                    d.display.bio.one_letter = r.below(2) == 0;
                    d.display.bio.number_blocks = r.below(3) == 0;
                    d.display.bio.block_count = 1 + r.below(4) as u8;
                    crate::bio_display::doc_changed(&mut d, &old);
                    e.change(d)
                }
                _ => e.bio_act(BioAct::Toggle(pick, Field::BlockNumbers)),
            }
            assert!(e.error.is_none(), "{what} step {step}: {:?}", e.error);
            let d = e.doc.clone().validate().unwrap_or_else(|err| panic!("{what} step {step}: {err}"));
            assert_eq!(d.analyze().formula(), f0, "{what} step {step}");
            let want = shows(&d);
            let text_label = crate::monomer_write::text_label_form(|| d.cdxml());
            for (how, back) in [
                ("cdxml", Doc::parse(&d.cdxml(), "cdxml").unwrap_or_else(|err| panic!("{what} step {step}: {err}"))),
                ("cdx", Doc::from_cdx(&d.to_cdx().unwrap()).unwrap_or_else(|err| panic!("{what} step {step}: {err}"))),
                ("bond", Doc::parse(&serde_json::to_string(&d).unwrap(), "bond").unwrap_or_else(|err| panic!("{what} step {step}: {err}"))),
                ("text-label", Doc::parse(&text_label, "cdxml").unwrap_or_else(|err| panic!("{what} step {step}: {err}"))),
            ] {
                assert_eq!(back.analyze().formula(), f0, "{what} step {step}: {how}");
                assert_eq!(shows(&back), want, "{what} step {step}: {how}");
            }
            // One undo step back.
            if e.doc != before && r.below(3) == 0 {
                e.exec(Cmd::Undo, &ctx);
                assert_eq!(e.doc, before, "{what} step {step}: undo");
            }
        }
    }
}

/// R16-5 (`FUZZ_R16_5`, default 120 rounds): random page counts in a
/// ChemDraw page (0, 1…99, above the maximum, above 255, signs, junk) read
/// within 1…`print::MAX_PAGES`, a file whose count is in range resaves it
/// unchanged, and random HELM with repeat ranges, counts and `?` never
/// panics: a range is always refused with its message, and a chain with `?`
/// is never written as monomer nodes yet reads back to the same HELM.
#[test]
fn r16_5_page_counts_ranges_and_unknowns_never_panic() {
    let rounds: usize = std::env::var("FUZZ_R16_5").ok().and_then(|v| v.parse().ok()).unwrap_or(120);
    let mut r = Rng(0x5eed_1605);
    let base = Doc::from_smiles("CC(=O)O").unwrap().cdxml();
    assert!(base.contains(r#"WidthPages="1""#) && base.contains(r#"HeightPages="1""#), "{base}");
    let max = crate::print::MAX_PAGES;
    let (mut big, mut unknowns) = (0, 0);
    for round in 0..rounds {
        let pick = |r: &mut Rng| -> String {
            match r.below(6) {
                0 => "0".into(),
                1 => (1 + r.below(usize::from(max))).to_string(),
                2 => (usize::from(max) + 1 + r.below(150)).to_string(),
                3 => (256 + r.below(70_000)).to_string(),
                4 => format!("-{}", r.below(40)),
                _ => ["", " 12 ", "3.5", "x", "1e2"][r.below(5)].into(),
            }
        };
        let (w, h) = (pick(&mut r), pick(&mut r));
        let xml = base
            .replacen(r#"WidthPages="1""#, &format!(r#"WidthPages="{w}""#), 1)
            .replacen(r#"HeightPages="1""#, &format!(r#"HeightPages="{h}""#), 1);
        let Ok(d) = Doc::parse(&xml, "cdxml") else { continue };
        assert!((1..=max).contains(&d.print.across) && (1..=max).contains(&d.print.down), "round {round}: {w} {h}");
        assert!(d.print.valid(), "round {round}");
        big += usize::from(d.print.across > 10 || d.print.down > 10);
        let back = Doc::parse(&d.cdxml(), "cdxml").unwrap();
        assert_eq!((back.print.across, back.print.down), (d.print.across, d.print.down), "round {round}: {w} {h}");
        let _ = Doc::from_cdx(&d.to_cdx().unwrap()).unwrap();
        // HELM with ranges, counts and unknowns.
        let units = ["A", "G", "C", "[dA]", "?", "K"];
        let mut seq: Vec<String> = (0..1 + r.below(5)).map(|_| units[r.below(units.len())].to_string()).collect();
        let range = r.below(3) == 0;
        if range {
            let k = r.below(seq.len());
            let a = 1 + r.below(3);
            seq[k] = format!("({})'{}-{}'", seq[k], a, a + 1 + r.below(3));
        } else if r.below(3) == 0 {
            let k = r.below(seq.len());
            seq[k] = format!("({})'{}'", seq[k], 1 + r.below(3));
        }
        let h = format!("PEPTIDE1{{{}}}$$$$V2.0", seq.join("."));
        match crate::residue_lib::paste(&h, &Doc::default()) {
            Err(e) => assert!(!range || e.contains("is a range"), "round {round}: {h}: {e}"),
            Ok((d, _)) => {
                assert!(!range, "round {round}: {h} drew a range");
                let Ok(copied) = crate::biopolymer::helm_text(&d) else { continue };
                let xml = d.cdxml();
                if copied.contains('?') {
                    unknowns += 1;
                    assert!(!xml.contains(r#"NodeType="Monomer""#), "round {round}: {h}");
                }
                let again = Doc::parse(&xml, "cdxml").unwrap();
                assert_eq!(crate::biopolymer::helm_text(&again).ok().as_deref(), Some(copied.as_str()), "round {round}: {h}");
            }
        }
    }
    assert!(rounds < 60 || (big > 0 && unknowns > 0), "pages above 10: {big}, chains with ?: {unknowns}");
}

// ------------------------------------------------- review of round 16

/// HELM edge cases for the R16-1 writer: single residues, two chains, a
/// bridge between chains, a branch on a side chain, 5' and 3' phosphates,
/// a ring with a bridge, two BLOBs, one BLOB on two chains, a
/// peptide–oligo conjugate. Each pasted chain written as CDXML and CDX
/// reads back (also in a fresh session) to the same HELM, formula and
/// atoms, and a second save is the same file.
#[test]
fn review16_monomer_writer_edge_chains_round_trip() {
    const EDGE: &[&str] = &[
        "PEPTIDE1{A}$$$$V2.0",
        "PEPTIDE1{[dA]}$$$$V2.0",
        "PEPTIDE1{A.G}|PEPTIDE2{K.L}$$$$V2.0",
        "PEPTIDE1{A.C}|PEPTIDE2{G.C}$PEPTIDE1,PEPTIDE2,2:R3-2:R3$$$V2.0",
        "PEPTIDE1{K.A}|PEPTIDE2{G}$PEPTIDE1,PEPTIDE2,1:R3-1:R1$$$V2.0",
        "PEPTIDE1{C.A.C}$PEPTIDE1,PEPTIDE1,1:R3-3:R3|PEPTIDE1,PEPTIDE1,3:R2-1:R1$$$V2.0",
        "PEPTIDE1{A.G.L}$PEPTIDE1,PEPTIDE1,3:R2-1:R1$$$V2.0",
        "PEPTIDE1{[ac].A}$$$$V2.0",
        "PEPTIDE1{A.[am]}$$$$V2.0",
        "PEPTIDE1{[ac].K.[am]}$$$$V2.0",
        "PEPTIDE1{A.G}|BLOB1{Bead}|BLOB2{Resin}$PEPTIDE1,BLOB1,2:R2-?:?|PEPTIDE1,BLOB2,1:R1-?:?$$$V2.0",
        "PEPTIDE1{A.C}|PEPTIDE2{G.C}|BLOB1{Bead}$PEPTIDE1,BLOB1,2:R3-?:?|PEPTIDE2,BLOB1,2:R3-?:?$$$V2.0",
        "PEPTIDE1{A.G.K}|RNA1{R(A)P.R(C)}$PEPTIDE1,RNA1,3:R3-1:R1$$$V2.0",
        "RNA1{R(A)}$$$$V2.0",
        "RNA1{P.R(A)P.R(C)}$$$$V2.0",
        "RNA1{R(A)P.R(C)P}$$$$V2.0",
        "RNA1{R(A)P.R(C)}|RNA2{R(G)P.R(U)}$$$$V2.0",
        "RNA1{[dR](A)P.[dR](C)}|PEPTIDE1{A.G}$$$$V2.0",
        "RNA1{R(A)P.R(C)P.R(G)}$RNA1,RNA1,7:R2-1:R1$$$V2.0",
        "PEPTIDE1{C.C}$PEPTIDE1,PEPTIDE1,1:R3-2:R3$$$V2.0",
    ];
    crate::monomer_libs::reset_test_state();
    let mut monomer_form = 0;
    for &h in EDGE {
        crate::monomer_libs::reset_test_state();
        let Ok((d, _)) = crate::residue_lib::paste(h, &Doc::default()) else { continue };
        let Ok(want) = crate::biopolymer::helm_text(&d) else { continue };
        let f = crate::labels::expanded(&d).analyze().formula();
        let xml = d.cdxml();
        monomer_form += usize::from(xml.contains(r#"NodeType="Monomer""#));
        let cdx = d.to_cdx().unwrap();
        for how in ["cdxml", "cdx"] {
            crate::monomer_libs::reset_test_state();
            let back = if how == "cdx" { Doc::from_cdx(&cdx) } else { Doc::parse(&xml, "cdxml") }.unwrap_or_else(|e| panic!("{h} ({how}): {e}"));
            assert_eq!(crate::biopolymer::helm_text(&back).as_deref(), Ok(want.as_str()), "{h} ({how})");
            assert_eq!(crate::labels::expanded(&back).analyze().formula(), f, "{h} ({how})");
            assert_eq!(back.atoms.len(), d.atoms.len(), "{h} ({how})");
            assert_eq!(back.bonds.len(), d.bonds.len(), "{h} ({how})");
            // Saves settle: a coordinate computed inside a monomer node can
            // round once more (1e-4) on the first resave, never after.
            let once = Doc::parse(&back.cdxml(), "cdxml").unwrap().cdxml();
            let twice = Doc::parse(&once, "cdxml").unwrap().cdxml();
            let at = once.bytes().zip(twice.bytes()).position(|(a, b)| a != b).unwrap_or(once.len().min(twice.len()));
            assert!(once == twice, "{h} ({how}): a second save differs:\n{}\n---\n{}", &once[at.saturating_sub(300)..(at + 300).min(once.len())], &twice[at.saturating_sub(300)..(at + 300).min(twice.len())]);
        }
    }
    crate::monomer_libs::reset_test_state();
    assert!(monomer_form >= 12, "only {monomer_form} edge chains in the monomer form");
}

/// Edits after a paste (move, delete a residue, delete a terminus, change
/// a residue's label, bond a plain atom to a residue, undo) never write a
/// fragment that reads back as another molecule: the expanded formula of
/// what was written is what was drawn, through CDXML and CDX.
#[test]
fn review16_edited_chains_save_as_what_is_drawn() {
    let mut r = Rng(0x16_e1);
    let rounds: usize = std::env::var("FUZZ_R16_REVIEW").ok().and_then(|v| v.parse().ok()).unwrap_or(80);
    let pool = [
        "PEPTIDE1{A.C.D.E.F.G}$$$$V2.0",
        "PEPTIDE1{[ac].A.G.L.[am]}$$$$V2.0",
        "PEPTIDE1{C.[dA].K.C}$PEPTIDE1,PEPTIDE1,1:R3-4:R3$$$V2.0",
        "PEPTIDE1{G.A.F.L}$PEPTIDE1,PEPTIDE1,4:R2-1:R1$$$V2.0",
        "RNA1{[dR](A)P.[dR](C)P.[dR](G)}$$$$V2.0",
        "RNA1{R(A)[sP].R(U)P.R(G)}$$$$V2.0",
        "PEPTIDE1{A.G.C}|BLOB1{Bead}$PEPTIDE1,BLOB1,3:R3-?:?$$$V2.0",
    ];
    crate::monomer_libs::reset_test_state();
    for round in 0..rounds {
        let h = pool[r.below(pool.len())];
        let Ok((mut d, _)) = crate::residue_lib::paste(h, &Doc::default()) else { continue };
        let mut what = format!("round {round}: {h}");
        for _ in 0..1 + r.below(3) {
            if d.atoms.is_empty() {
                break;
            }
            let i = r.below(d.atoms.len());
            match r.below(6) {
                0 => d.atoms[i].p += vec2(r.f(-30., 30.), r.f(-30., 30.)),
                1 => {
                    what += &format!(" delete {}", d.atoms[i].e);
                    let mut e = Editor { doc: d.clone(), ..Default::default() };
                    e.selection.atoms = vec![i];
                    e.delete();
                    d = e.doc;
                }
                // (A BLOB keeps its name here: renaming one is
                // `review16_a_blob_named_like_an_element_stays_a_blob`.)
                2 if !d.atoms[i].extra.blob => {
                    let l = ["Gly", "Ala", "D-Ala", "Xyz", "OH", "H", "NH2", "Ac", "dA", "C"][r.below(10)];
                    what += &format!(" relabel {}→{l}", d.atoms[i].e);
                    d.atoms[i].e = l.into();
                }
                2 => {}
                3 => {
                    let p = d.atoms[i].p + vec2(0., 40.);
                    let c = d.add(p, "C");
                    d.link(i, c, 1);
                    what += &format!(" bond C to {}", d.atoms[c.min(i)].e);
                }
                4 => {
                    if let Some(k) = (!d.bonds.is_empty()).then(|| r.below(d.bonds.len())) {
                        what += " delete a bond";
                        let mut e = Editor { doc: d.clone(), ..Default::default() };
                        e.selection.bonds = vec![k];
                        e.delete();
                        d = e.doc;
                    }
                }
                _ => {
                    if let Some(k) = (!d.bonds.is_empty()).then(|| r.below(d.bonds.len())) {
                        d.bonds[k].2 = 2;
                        what += " double a bond";
                    }
                }
            }
        }
        let Ok(d) = d.validate() else { continue };
        let f = crate::labels::expanded(&d).analyze().formula();
        let xml = d.cdxml();
        let back = Doc::parse(&xml, "cdxml").unwrap_or_else(|e| panic!("{what}: {e}"));
        assert_eq!(crate::labels::expanded(&back).analyze().formula(), f, "{what}: cdxml");
        // R17-1: a residue with atoms drawn on it is written as one inline
        // monomer node (ChemDraw's form for a residue it has no monomer
        // for), which reads back as atoms: the same molecule and Copy As
        // HELM, not the same atoms.
        if crate::tests_r17_1::inline_skeleton(&xml).is_empty() {
            // (A drawn H terminus that a group replaces is not written,
            // review-19: CDXML writes the drawing every export writes.)
            let drawn = crate::residue_export::prepared(&d).map_or(d.atoms.len(), |p| p.atoms.len());
            assert_eq!(back.atoms.len(), drawn, "{what}: cdxml");
        } else {
            // The inline node reads back as atoms after the other
            // fragments, so separate chains may come out in another order.
            let unordered = |h: Option<String>| h.map(|h| chains_in_any_order(&h));
            assert_eq!(unordered(crate::biopolymer::helm_text(&back).ok()), unordered(crate::biopolymer::helm_text(&d).ok()), "{what}: cdxml");
        }
        let back = Doc::from_cdx(&d.to_cdx().unwrap()).unwrap_or_else(|e| panic!("{what}: {e}"));
        assert_eq!(crate::labels::expanded(&back).analyze().formula(), f, "{what}: cdx");
    }
    crate::monomer_libs::reset_test_state();
}

/// A HELM with no connections, its chains sorted and renamed by order, so
/// two drawings of the same unconnected chains compare equal whichever
/// fragment comes first. A HELM with connections is kept as it is.
fn chains_in_any_order(h: &str) -> String {
    let mut parts = h.splitn(3, '$');
    let (Some(chains), Some(links), Some(rest)) = (parts.next(), parts.next(), parts.next()) else { return h.into() };
    if !links.is_empty() {
        return h.into();
    }
    let mut bodies: Vec<(String, String)> = chains
        .split('|')
        .map(|c| {
            let kind: String = c.chars().take_while(|ch| ch.is_ascii_alphabetic()).collect();
            let body = c.find('{').map_or(c, |i| &c[i..]).to_string();
            (kind, body)
        })
        .collect();
    bodies.sort();
    let chains: Vec<String> = bodies.iter().enumerate().map(|(i, (k, b))| format!("{k}{}{b}", i + 1)).collect();
    format!("{}$${rest}", chains.join("|"))
}

/// Mutation fuzz of Bondpaper's own monomer-node files (CDXML text and CDX
/// bytes): hostile values in the monomer attributes and object tags,
/// swapped node and connection types, cut files, flipped bytes. Reading
/// never panics or hangs, and whatever reads saves and reads again.
#[test]
fn review16_damaged_monomer_node_files_never_panic() {
    let mut r = Rng(0x16_da_3a);
    let rounds: usize = std::env::var("FUZZ_R16_REVIEW").ok().and_then(|v| v.parse().ok()).unwrap_or(80);
    crate::monomer_libs::reset_test_state();
    let seeds: Vec<Doc> = [
        "PEPTIDE1{[ac].C.[dA].K.C.[am]}$PEPTIDE1,PEPTIDE1,2:R3-5:R3$$$V2.0",
        "RNA1{[dR](A)P.[dR](C)[sP].R(G)}$$$$V2.0",
        "PEPTIDE1{A.G.C}|BLOB1{Bead}$PEPTIDE1,BLOB1,3:R3-?:?$$$V2.0",
        "PEPTIDE1{G.A.F}$PEPTIDE1,PEPTIDE1,3:R2-1:R1$$$V2.0",
        // R17-1: inline-SMILES nodes (no structure inside).
        "PEPTIDE1{A.[C[C@H](N(C)[*:1])C([*:2])=O].G.[CCC(CC)(N[*:1])C([*:2])=O]}$$$$V2.0",
    ]
    .iter()
    .map(|h| crate::residue_lib::paste(h, &Doc::default()).unwrap().0)
    .collect();
    let texts: Vec<String> = seeds.iter().map(|d| d.cdxml()).collect();
    let cdxs: Vec<Vec<u8>> = seeds.iter().map(|d| d.to_cdx().unwrap()).collect();
    for t in &texts {
        assert!(t.contains(r#"NodeType="Monomer""#));
    }
    const HOSTILE: &[&str] = &[
        "", "0", "-1", "99999999", "4294967296", "1e30", "NaN", "R9", "R0", "R1 H,R1 OH,", "R255 H,", "x", "&amp;", "Peptide", "RNA", "Terminus",
        "UnlinkedBranch", "Monomer", "Fragment", "Bridged", "Cyclic", "Staggered", "Linear", "1 1 1 1", "2 2", "&lt;CDXML&gt;", "C(", "[*:1]C[*:1]",
        "[*:2]C[*:1]", "N[*:1]C(=O)[*:2][*:3]", "[*:0]C",
    ];
    const NAMES: &[&str] = &[
        "NodeType", "ExternalConnectionType", "ExternalConnectionNum", "ConnectionOrder", "BondOrdering", "Connectivity", "ResidueID", "ShowResidueID",
        "Value", "Name", "TagType", "B", "E", "Element", "id", "p", "SequenceType",
    ];
    let check = |what: &str, d: Doc| {
        let t = std::time::Instant::now();
        let xml = d.cdxml();
        let _ = d.to_cdx();
        let _ = crate::biopolymer::helm_text(&d);
        let _ = Doc::parse(&xml, "cdxml").unwrap_or_else(|e| panic!("{what}: a save does not read: {e}"));
        assert!(t.elapsed().as_secs() < 20, "{what}: {:?}", t.elapsed());
    };
    for round in 0..rounds {
        let k = r.below(texts.len());
        let mut x = texts[k].clone();
        for _ in 0..1 + r.below(4) {
            match r.below(4) {
                0 | 1 => {
                    // A hostile value for some attribute.
                    let name = NAMES[r.below(NAMES.len())];
                    let key = format!(" {name}=\"");
                    let hits: Vec<usize> = x.match_indices(&key).map(|m| m.0).collect();
                    if hits.is_empty() {
                        continue;
                    }
                    let at = hits[r.below(hits.len())] + key.len();
                    let end = at + x[at..].find('"').unwrap();
                    x.replace_range(at..end, HOSTILE[r.below(HOSTILE.len())]);
                }
                2 => {
                    // Drop an element's text span.
                    let n = x.len();
                    let a = r.below(n);
                    let b = (a + r.below(400)).min(n);
                    if x.is_char_boundary(a) && x.is_char_boundary(b) {
                        x.replace_range(a..b, "");
                    }
                }
                _ => {
                    // Duplicate a monomer node.
                    if let Some(a) = x.find(r#"<n id=""#) {
                        if let Some(len) = x[a..].find("</n>") {
                            let piece = x[a..a + len + 4].to_string();
                            x.insert_str(a, &piece);
                        }
                    }
                }
            }
        }
        let what = format!("round {round} (cdxml {k})");
        let t = std::time::Instant::now();
        if let Ok(d) = Doc::parse(&x, "cdxml") {
            check(&what, d);
        }
        assert!(t.elapsed().as_secs() < 30, "{what}: {:?}", t.elapsed());
        // CDX bytes.
        let mut b = cdxs[r.below(cdxs.len())].clone();
        for _ in 0..1 + r.below(8) {
            let i = r.below(b.len());
            match r.below(3) {
                0 => b[i] = r.below(256) as u8,
                1 => b[i] ^= 1 << r.below(8),
                _ => b.truncate(i.max(22)),
            }
        }
        let what = format!("round {round} (cdx)");
        let t = std::time::Instant::now();
        if let Ok(d) = Doc::from_cdx(&b) {
            check(&what, d);
        }
        assert!(t.elapsed().as_secs() < 30, "{what}: {:?}", t.elapsed());
    }
    crate::monomer_libs::reset_test_state();
}

/// E1 with rotated, scaled and nested text, subscripts and captions: the
/// EMF's glyph outlines lie where usvg places the text (its absolute
/// bounding box), whatever transforms the groups around the text carry.
#[test]
fn review16_emf_text_follows_every_transform() {
    let cases = [
        r#"<text x="50" y="50" font-size="12">OH</text>"#,
        r#"<g transform="translate(100,80)"><text x="0" y="0" font-size="12">NH<tspan baseline-shift="sub" font-size="8">2</tspan></text></g>"#,
        r#"<g transform="translate(120,120) rotate(35)"><text x="0" y="0" font-size="14">Cl</text></g>"#,
        r#"<g transform="translate(60,140) scale(2.5)"><g transform="rotate(-90)"><text x="0" y="0" font-size="6">Br</text></g></g>"#,
        r#"<g transform="matrix(1,0.3,-0.2,1,30,30)"><text x="10" y="20" font-size="10">Caption text</text></g>"#,
        r#"<text x="20" y="180" font-size="10" transform="rotate(10 20 180)">Rotated caption</text>"#,
    ];
    for (n, body) in cases.iter().enumerate() {
        let svg = format!(r#"<svg xmlns="http://www.w3.org/2000/svg" width="200" height="200" viewBox="0 0 200 200">{body}</svg>"#);
        let tree = crate::style::parse_svg(&svg).unwrap();
        let mut boxes = vec![];
        fn walk(g: &resvg::usvg::Group, out: &mut Vec<resvg::usvg::Rect>) {
            for c in g.children() {
                match c {
                    resvg::usvg::Node::Group(g) => walk(g, out),
                    resvg::usvg::Node::Text(t) => out.push(t.abs_bounding_box()),
                    _ => {}
                }
            }
        }
        walk(tree.root(), &mut boxes);
        assert_eq!(boxes.len(), 1, "case {n}");
        let want = boxes[0];
        let emf = crate::emf::from_svg(&svg, 1.).unwrap();
        // Every point of every path, in SVG units (20 twips per unit here).
        let u32_at = |i: usize| u32::from_le_bytes(emf[i..i + 4].try_into().unwrap());
        let i32_at = |i: usize| i32::from_le_bytes(emf[i..i + 4].try_into().unwrap());
        let (mut lo, mut hi) = ([f32::MAX; 2], [f32::MIN; 2]);
        let mut add = |x: i32, y: i32| {
            let q = [x as f32 / 20., y as f32 / 20.];
            for i in 0..2 {
                lo[i] = lo[i].min(q[i]);
                hi[i] = hi[i].max(q[i]);
            }
        };
        let mut at = u32_at(4) as usize;
        while at + 8 <= emf.len() {
            let (ty, size) = (u32_at(at), u32_at(at + 4) as usize);
            match ty {
                27 | 54 => add(i32_at(at + 8), i32_at(at + 12)),
                5 => {
                    for k in 0..u32_at(at + 24) as usize {
                        add(i32_at(at + 28 + 8 * k), i32_at(at + 32 + 8 * k))
                    }
                }
                _ => {}
            }
            at += size.max(8);
        }
        // usvg's box is the text's metric box (ascent to descent): the
        // outlines lie inside it and fill most of it.
        let tol = 1.0;
        assert!(lo[0] < hi[0], "case {n}: nothing drawn");
        assert!(
            lo[0] > want.left() - tol && lo[1] > want.top() - tol && hi[0] < want.right() + tol && hi[1] < want.bottom() + tol,
            "case {n}: EMF {lo:?}–{hi:?} outside usvg's {want:?}"
        );
        assert!(
            (hi[0] - lo[0]).max(hi[1] - lo[1]) > 0.5 * want.width().max(want.height()),
            "case {n}: EMF {lo:?}–{hi:?} much smaller than usvg's {want:?}"
        );
    }
}

/// Clipboard and drag formats: with or without the picture, the bitmap
/// or the molfile, the order is ChemDraw's (CDX, MDLCT, EMF, metafile
/// picture, bitmaps) with no text unless asked for; the OLE item list
/// matches `formats` after its two object formats and every metafile
/// picture item is made from the EMF.
#[cfg(windows)]
#[test]
fn review16_clipboard_formats_keep_chemdraws_order() {
    use crate::clipboard as cb;
    let rank = |f: &str| [cb::CDX_FORMAT, cb::MOL_FORMAT, cb::EMF_FORMAT, cb::MFPICT_FORMAT, cb::DIB_FORMAT, cb::PNG_FORMAT, cb::TEXT_FORMAT].iter().position(|x| *x == f).unwrap();
    for smiles in ["CCO", "c1ccccc1[N+](=O)[O-]", ""] {
        let d = if smiles.is_empty() { Doc::default() } else { Doc::from_smiles(smiles).unwrap() };
        for image in [false, true] {
            for text in [false, true] {
                let mut p = cb::payload(&d, true, image);
                p.text = text;
                let f = cb::formats(&p);
                assert!(f.windows(2).all(|w| rank(w[0]) < rank(w[1])), "{smiles} {image} {text}: {f:?}");
                assert_eq!(f.contains(&cb::TEXT_FORMAT), text);
                assert_eq!(f.contains(&cb::MFPICT_FORMAT), p.emf.is_some());
                let items = crate::ole_com::clip_items(&p);
                let plain = if p.emf.is_some() { &items[2..] } else { &items[..] };
                assert_eq!(plain.len(), f.len(), "{smiles} {image} {text}");
                for (cf, item) in plain {
                    if let crate::ole_com::ClipItem::MfPict(b) = item {
                        assert_eq!(Some(b), p.emf.as_ref());
                        assert_eq!(*cf, crate::ole_com::CF_METAFILEPICT);
                    }
                }
            }
        }
    }
}

/// A BLOB named like an element (a gold surface `Au`, `Si`, `C`) stays a
/// BLOB in the text-label form too (a chain with `?`, a chain bonded to a
/// drawn atom, a ChemDraw text-label document): it was written as a plain
/// atom of that element and read back as gold, silicon or carbon, changing
/// the formula and the HELM (review of round 16).
#[test]
fn review16_a_blob_named_like_an_element_stays_a_blob() {
    crate::monomer_libs::reset_test_state();
    for sym in ["Au", "Si", "C", "Bead"] {
        let h = format!("PEPTIDE1{{A.G.C}}|BLOB1{{{sym}}}$PEPTIDE1,BLOB1,3:R3-?:?$$$V2.0");
        let d = crate::residue_lib::paste(&h, &Doc::default()).unwrap().0;
        let want = crate::biopolymer::helm_text(&d).unwrap();
        let f = crate::labels::expanded(&d).analyze().formula();
        // A drawn methyl on the alanine's terminus: not a pure chain.
        let mut loose = d.clone();
        let t = loose.atoms.iter().position(|a| a.e == "H").unwrap();
        let o = loose.add(loose.atoms[t].p + vec2(0., 60.), "O");
        let c = loose.add(loose.atoms[t].p + vec2(30., 60.), "C");
        loose.link(o, c, 1);
        let lf = crate::labels::expanded(&loose).analyze().formula();
        for (how, xml, f, helm) in [
            ("monomer form", d.cdxml(), &f, Some(&want)),
            ("text-label form", crate::monomer_write::text_label_form(|| d.cdxml()), &f, Some(&want)),
            ("with a loose molecule", loose.cdxml(), &lf, None),
        ] {
            for back in [Doc::parse(&xml, "cdxml").unwrap(), Doc::from_cdx(&crate::cdx::from_cdxml(&xml).unwrap()).unwrap()] {
                assert_eq!(back.atoms.iter().filter(|a| a.extra.blob).count(), 1, "{sym}: {how}");
                assert_eq!(&crate::labels::expanded(&back).analyze().formula(), f, "{sym}: {how}");
                if let Some(w) = helm {
                    assert_eq!(&crate::biopolymer::helm_text(&back).unwrap(), w, "{sym}: {how}");
                }
            }
        }
    }
    crate::monomer_libs::reset_test_state();
}

/// Per-residue display on every ChemDraw-authored sequence fixture
/// (41a–41h, 43, 44, CDXML and CDX): random style toggles and residue IDs
/// on random residues, termini, BLOBs and selections keep the molecule and
/// the HELM; what each residue shows survives a save in a fresh session;
/// undoing every step gives back the document as read, which saves as it
/// did before (ChemDraw's own nodes kept).
#[test]
fn review16_per_residue_display_on_chemdraw_fixtures_undoes_cleanly() {
    use crate::bio_display::{BioAct, Field};
    let dir = std::path::PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("tests/fixtures/chemdraw_authored");
    let mut r = Rng(0x16_3f_1e);
    let ctx = Context::default();
    let shows = |d: &Doc| -> Vec<(String, String)> {
        crate::biopoly::chains(d)
            .iter()
            .flat_map(|c| c.residues.clone())
            .map(|i| (crate::residue_lib::shown(d, i).unwrap_or_else(|| d.atoms[i].e.clone()), d.atoms[i].number.text.clone()))
            .collect()
    };
    let rounds: usize = std::env::var("FUZZ_R16_REVIEW").ok().and_then(|v| v.parse().ok()).map_or(1, |n: usize| (n / 100).max(1));
    for name in (0..rounds).flat_map(|_| ["41a_helm_dna", "41b_helm_rna", "41c_helm_peptide_bridges", "41d_helm_cyclic", "41e_helm_caps_repeat", "41f_display_per_residue", "41g_display_toggle_all", "41h_helm_inline_smiles", "43_helm_blob", "44_helm_modified_strand"]) {
        for ext in ["cdxml", "cdx"] {
            crate::monomer_libs::reset_test_state();
            let bytes = std::fs::read(dir.join(format!("{name}.{ext}"))).unwrap();
            let d = if ext == "cdx" { Doc::from_cdx(&bytes) } else { Doc::parse(&String::from_utf8_lossy(&bytes), "cdxml") }.unwrap();
            let saved = d.cdxml();
            let f = crate::labels::expanded(&d).analyze().formula();
            let helm = crate::biopolymer::helm_text(&d).ok();
            let mut e = Editor { doc: d.clone(), ..Default::default() };
            let mut steps = 0;
            for _ in 0..6 {
                if e.doc.atoms.is_empty() {
                    break;
                }
                let pick = r.below(e.doc.atoms.len());
                let before = e.doc.clone();
                e.selection = Default::default();
                e.error = None;
                match r.below(4) {
                    0 => {
                        e.selection.atoms = vec![pick];
                        e.exec(Cmd::BioToggleStyle, &ctx);
                    }
                    1 => {
                        e.selection.atoms = (0..e.doc.atoms.len()).filter(|_| r.below(2) == 0).collect();
                        e.exec(Cmd::BioToggleStyle, &ctx);
                    }
                    2 => e.bio_act(BioAct::Toggle(pick, Field::ResidueIds)),
                    _ => {
                        e.selection.atoms = vec![pick];
                        e.exec(Cmd::BioResidueIds, &ctx);
                    }
                }
                let what = format!("{name}.{ext} step {steps} (selection {:?}, pick {pick} {})", e.selection.atoms, e.doc.atoms[pick].e);
                if e.doc != before {
                    steps += 1;
                }
                assert_eq!(crate::labels::expanded(&e.doc).analyze().formula(), f, "{what}");
                assert_eq!(crate::biopolymer::helm_text(&e.doc).ok(), helm, "{what}");
                let want = shows(&e.doc);
                let (xml, cdx) = (e.doc.cdxml(), e.doc.to_cdx().unwrap());
                // Read in a fresh session (the file carries its monomers),
                // then the session is the one the drawing was opened in
                // again (Bondpaper's session library only grows while it
                // runs).
                for how in ["cdxml", "cdx"] {
                    crate::monomer_libs::reset_test_state();
                    let back = if how == "cdx" { Doc::from_cdx(&cdx) } else { Doc::parse(&xml, "cdxml") }.unwrap_or_else(|err| panic!("{what} {how}: {err}"));
                    assert_eq!(crate::labels::expanded(&back).analyze().formula(), f, "{what} {how}");
                    assert_eq!(shows(&back), want, "{what} {how}");
                }
                crate::monomer_libs::reset_test_state();
                let _ = if ext == "cdx" { Doc::from_cdx(&bytes) } else { Doc::parse(&String::from_utf8_lossy(&bytes), "cdxml") };
            }
            for _ in 0..steps {
                e.exec(Cmd::Undo, &ctx);
            }
            assert_eq!(e.doc, d, "{name}.{ext}: undo all");
            assert!(e.doc.cdxml() == saved, "{name}.{ext}: saves differently after undo");
        }
    }
    crate::monomer_libs::reset_test_state();
}

/// Bondpaper's own older files (the text-label form with its root markers,
/// as rounds before 16 wrote every chain) read to the same chain and, saved
/// now in the monomer-node form, read back to the same HELM and formula,
/// also in a fresh session; a user monomer the old file carried keeps its
/// structure.
#[test]
fn review16_older_bondpaper_text_label_files_still_read_and_upgrade() {
    // (Each old file is written in the session its drawing was made in: a
    // merged monomer lives in the session's document library until saved.)
    let old_file = |d: &Doc| {
        let want = crate::biopolymer::helm_text(d).unwrap();
        let f = crate::labels::expanded(d).analyze().formula();
        (crate::monomer_write::text_label_form(|| d.cdxml()), want, f)
    };
    crate::monomer_libs::reset_test_state();
    crate::tests_r15_3::install();
    let mut files: Vec<(String, (String, String, String))> =
        crate::tests_r16_1::CHAINS.iter().map(|h| (h.to_string(), old_file(&crate::residue_lib::paste(h, &Doc::default()).unwrap().0))).collect();
    crate::monomer_libs::reset_test_state();
    let (mut e, lys) = crate::tests_r14_9::methyl_lysine();
    e.selection.atoms = vec![lys];
    e.bio_merge();
    assert!(e.error.is_none(), "{:?}", e.error);
    files.push(("user monomer".into(), old_file(&e.doc)));
    for (what, (old, want, f)) in files {
        assert!(!old.contains(r#"ExternalConnectionType="RNA""#), "{what}: an old file");
        let session = || {
            crate::monomer_libs::reset_test_state();
            if what != "user monomer" {
                crate::tests_r15_3::install();
            }
        };
        session();
        let read = Doc::parse(&old, "cdxml").unwrap();
        assert_eq!(crate::biopolymer::helm_text(&read).as_deref(), Ok(want.as_str()), "{what}: old file read");
        assert_eq!(crate::labels::expanded(&read).analyze().formula(), f, "{what}: old file read");
        let now = read.cdxml();
        let cdx = read.to_cdx().unwrap();
        assert!(now.contains(r#"NodeType="Monomer""#), "{what}: resaved in the monomer form");
        session();
        for back in [Doc::parse(&now, "cdxml").unwrap(), Doc::from_cdx(&cdx).unwrap()] {
            assert_eq!(crate::biopolymer::helm_text(&back).as_deref(), Ok(want.as_str()), "{what}: upgraded");
            assert_eq!(crate::labels::expanded(&back).analyze().formula(), f, "{what}: upgraded");
        }
    }
    crate::monomer_libs::reset_test_state();
}

/// R17-1: random peptides with 0–2 inline-SMILES residues (N-methyl amino
/// acids, an α,α-disubstituted one, at any place), with or without a
/// methyl drawn on a library residue, pasted from HELM, written as CDXML
/// and CDX and read back give the same Copy As HELM and formula; a chain
/// with an inline residue is written in the monomer form with one inline
/// node per inline residue, and its second save keeps that form
/// (`FUZZ_R17_1` rounds, default 60).
#[test]
fn r17_1_inline_residue_chains_round_trip() {
    let rounds = std::env::var("FUZZ_R17_1").ok().and_then(|v| v.parse().ok()).unwrap_or(60);
    let mut r = Rng(0x5EED_1701);
    crate::monomer_libs::reset_test_state();
    let library = ["A", "D", "F", "G", "K", "L", "P", "S", "V", "Y", "[dA]", "[Aib]"];
    let inline = [
        "[C[C@H](N(C)[*:1])C([*:2])=O]",
        "[CC(C)C[C@@H](N(C)[*:1])C([*:2])=O]",
        "[CCC(CC)(N[*:1])C([*:2])=O]",
        "[O=C([*:2])[C@@H]1CCCCN1[*:1]]",
    ];
    let mut inline_form = 0;
    let mut with_inline = 0;
    for round in 0..rounds {
        let n = 2 + r.below(6);
        let mut units: Vec<String> = (0..n).map(|_| library[r.below(library.len())].to_string()).collect();
        let k = r.below(3);
        for _ in 0..k {
            let at = r.below(n);
            units[at] = inline[r.below(inline.len())].to_string();
        }
        let helm = format!("PEPTIDE1{{{}}}$$$$V2.0", units.join("."));
        let what = format!("round {round}: {helm}");
        let Ok((mut d, _)) = crate::residue_lib::paste(&helm, &Doc::default()) else { continue };
        // Sometimes a methyl drawn on a library residue.
        if r.below(3) == 0 {
            let residues: Vec<usize> = (0..d.atoms.len()).filter(|&i| crate::biopoly::is_residue(&d, i)).collect();
            if !residues.is_empty() {
                let i = residues[r.below(residues.len())];
                let p = d.atoms[i].p;
                let m = d.add(p + vec2(0., -20.), "C");
                d.link(i, m, 1);
            }
        }
        let Ok(want) = crate::biopolymer::helm_text(&d) else { continue };
        let f = crate::labels::expanded(&d).analyze().formula();
        let xml = d.cdxml();
        // Expected in the monomer form: an inline residue next to residue
        // labels whose configuration Copy As HELM reads (a D residue next
        // to drawn atoms is pasted as atoms, `inline_chain::paste`).
        let labelled = (0..d.atoms.len()).any(|i| crate::biopoly::is_residue(&d, i));
        let inline_here = want.contains("[*:") && labelled && !helm.contains("[dA]");
        if inline_here {
            with_inline += 1;
            if !crate::tests_r17_1::inline_skeleton(&xml).is_empty() {
                inline_form += 1
            } else if std::env::var("R17_1_DUMP").is_ok() {
                eprintln!("TEXT FORM {what} -> {want}");
            }
        }
        let opts = roxmltree::ParsingOptions { allow_dtd: true, nodes_limit: 4_000_000 };
        let doc = roxmltree::Document::parse_with_options(&xml, opts).unwrap();
        // (A long chain may outgrow the page: `BondpaperPages` on the page is
        // the page size, not the chain.)
        for n in doc.descendants().filter(|n| n.is_element() && *n != doc.root_element() && !n.has_tag_name("page")) {
            assert!(n.attributes().all(|a| !a.name().starts_with("Bondpaper")), "{what}: {} {:?}", n.tag_name().name(), n.attributes().map(|a| a.name()).collect::<Vec<_>>());
        }
        for (how, back) in [
            ("cdxml", Doc::parse(&xml, "cdxml").unwrap_or_else(|e| panic!("{what}: {e}"))),
            ("cdx", Doc::from_cdx(&d.to_cdx().unwrap()).unwrap_or_else(|e| panic!("{what}: {e}"))),
        ] {
            assert_eq!(crate::biopolymer::helm_text(&back).as_deref(), Ok(want.as_str()), "{what}: {how}");
            assert_eq!(crate::labels::expanded(&back).analyze().formula(), f, "{what}: {how}");
            let again = back.cdxml();
            assert_eq!(again.contains("NodeType=\"Monomer\""), xml.contains("NodeType=\"Monomer\""), "{what}: {how} saved again");
            let twice = Doc::parse(&again, "cdxml").unwrap_or_else(|e| panic!("{what}: {e}"));
            assert_eq!(crate::biopolymer::helm_text(&twice).as_deref(), Ok(want.as_str()), "{what}: {how} twice");
        }
    }
    crate::monomer_libs::reset_test_state();
    assert!(with_inline > 0 && inline_form * 10 >= with_inline * 9, "only {inline_form} of {with_inline} inline chains in the monomer form");
}

/// R18-1: random chains typed with the Monomer tool, some residues D, with
/// a side-chain protecting group drawn on one inner residue (Boc, Fmoc, Cbz
/// or Alloc on Lys, tBu or Bn on Asp, Glu, Ser or Tyr, Trt or tBu on Cys):
/// Copy As HELM gives one inline residue (two attachment points, the group
/// inside it) and library residues elsewhere, the HELM's own build has the
/// drawing's formula, the chain is written in the monomer form, CDXML and
/// CDX reopen in a fresh session with the same HELM, and some rounds Expand
/// and Contract give the same HELM back (`FUZZ_R18_1` rounds, default 40).
#[test]
fn r18_1_protected_chains_round_trip() {
    let rounds: usize = std::env::var("FUZZ_R18_1").ok().and_then(|v| v.parse().ok()).unwrap_or(40);
    let mut r = Rng(0x5eed_1801);
    crate::monomer_libs::reset_test_state();
    let plain = ['A', 'F', 'G', 'L', 'V', 'K', 'S'];
    let protected: [(char, &[&str]); 6] = [('K', &["Boc", "Fmoc", "Cbz", "Alloc"]), ('D', &["tBu", "Bn"]), ('E', &["tBu", "Bn"]), ('S', &["tBu", "Bn"]), ('Y', &["tBu", "Bn"]), ('C', &["Trt", "tBu"])];
    let copy = |d: &Doc| {
        let e = crate::editor::Editor { doc: d.clone(), ..Default::default() };
        e.copy_as_text(crate::commands::Cmd::CopyHelm)
    };
    let formula = |d: &Doc| crate::labels::expanded(d).analyze().formula();
    let mut expanded = 0;
    for round in 0..rounds {
        let n = 3 + r.below(5);
        let at = 1 + r.below(n - 2);
        let (res, groups) = protected[r.below(protected.len())];
        let group = groups[r.below(groups.len())];
        let text: String = (0..n).map(|k| if k == at { res } else { plain[r.below(plain.len())] }).collect();
        let ds: Vec<usize> = (0..n).filter(|&k| k != at && !text[k..].starts_with('G') && r.below(4) == 0).collect();
        let what = format!("round {round}: {text} D{ds:?} {group}@{at}");
        let d = crate::tests_r18_1::typed_with(&text, &ds, at, group);
        let f = formula(&d);
        let h = copy(&d).unwrap_or_else(|e| panic!("{what}: {e}"));
        let units: Vec<String> = crate::helm::Helm::parse(&h).unwrap().polymers[0].expanded(100).unwrap().into_iter().map(|e| e.id).collect();
        assert_eq!(units.len(), n, "{what}: {h}");
        assert_eq!(units.iter().filter(|u| u.contains("[*:")).count(), 1, "{what}: {h}");
        assert!(units[at].contains("[*:1]") && units[at].contains("[*:2]"), "{what}: {h}");
        let b = crate::helm_build::structure(&h, crate::monomers::global()).unwrap_or_else(|e| panic!("{what}: {e}"));
        assert_eq!(b.analyze().formula(), f, "{what}: {h}");
        assert_eq!(b.stereo().centres.iter().filter(|c| c.1.is_none()).count(), 0, "{what}: {h}");
        let xml = d.cdxml();
        assert!(xml.contains("NodeType=\"Monomer\""), "{what}: not in the monomer form");
        let cdx = d.to_cdx().unwrap();
        for (how, back) in [("cdxml", Doc::parse(&xml, "cdxml")), ("cdx", Doc::from_cdx(&cdx))] {
            crate::monomer_libs::reset_test_state();
            let back = back.unwrap_or_else(|e| panic!("{what}: {how}: {e}"));
            assert_eq!(formula(&back), f, "{what}: {how}");
            assert_eq!(copy(&back).as_deref(), Ok(h.as_str()), "{what}: {how}");
        }
        if round % 4 == 0 {
            let mut e = crate::editor::Editor { doc: d.clone(), ..Default::default() };
            e.selection.atoms = (0..e.doc.atoms.len()).collect();
            e.bio_expand();
            assert!(e.error.is_none(), "{what}: expand: {:?}", e.error);
            assert_eq!(formula(&e.doc), f, "{what}: expanded");
            assert_eq!(copy(&e.doc).as_deref(), Ok(h.as_str()), "{what}: expanded");
            e.selection = Default::default();
            e.bio_contract();
            assert!(e.error.is_none(), "{what}: contract: {:?}", e.error);
            assert_eq!(formula(&e.doc), f, "{what}: contracted");
            assert_eq!(copy(&e.doc).as_deref(), Ok(h.as_str()), "{what}: contracted");
            expanded += 1;
        }
    }
    crate::monomer_libs::reset_test_state();
    assert!(rounds == 0 || expanded > 0);
}

/// R17-2: strands of random short and wide nucleotide labels, in random
/// display settings and label sizes, lay out with no label over another
/// (termini included), the same again on a second Clean Up, and keep
/// their HELM.
#[test]
fn r17_2_strand_layout_never_overlaps() {
    let rounds: usize = std::env::var("FUZZ_R17_2").ok().and_then(|v| v.parse().ok()).unwrap_or(60);
    let mut r = Rng(0x5eed_1702);
    crate::monomer_libs::reset_test_state();
    crate::tests_r15_3::install();
    const SUGARS: &[&str] = &["R", "[dR]", "[LR]", "[MOE]", "[mR]"];
    const BASES: &[&str] = &["A", "C", "G", "U", "T", "[5meC]"];
    const LINKS: &[&str] = &["P", "[sP]"];
    let mut laid = 0;
    for round in 0..rounds {
        let n = 1 + r.below(12);
        let body: Vec<String> = (0..n)
            .map(|k| {
                let link = if k + 1 < n { LINKS[r.below(LINKS.len())] } else { "" };
                format!("{}({}){link}", SUGARS[r.below(SUGARS.len())], BASES[r.below(BASES.len())])
            })
            .collect();
        let helm = format!("RNA1{{{}}}$$$$V2.0", body.join("."));
        let mut e = Editor::default();
        if e.paste_text(crate::commands::Cmd::PasteHelm, &helm).is_err() || e.error.is_some() {
            continue;
        }
        let mut d = e.doc.clone();
        let Some(c) = crate::biopoly::chains(&d).into_iter().next() else { continue };
        let copied = |d: &Doc| Editor { doc: d.clone(), ..Default::default() }.copy_as_text(crate::commands::Cmd::CopyHelm);
        let before = copied(&d);
        d.style.label = [10., 14., 18., 24.][r.below(4)];
        let mut disp = crate::bio_display::of_chain(&d, &c);
        disp.zigzag = r.below(3) != 0;
        disp.wrap = 1 + r.below(9) as u8;
        disp.blocks = r.below(3) == 0;
        disp.block_count = 1 + r.below(4) as u8;
        disp.linear = r.below(5) == 0;
        crate::bio_display::apply_to_chain(&mut d, &c, disp.clone());
        if let Some(c) = crate::biopoly::chains(&d).into_iter().next() {
            if c.len() > 2 && r.below(2) == 0 {
                crate::bio_display::set_line_break(&mut d, c.residues[1 + r.below(c.len() - 2)], true);
            }
        }
        crate::biopoly::clean_up(&mut d).unwrap();
        let what = format!("round {round}: {helm} {disp:?} label {}", d.style.label);
        assert_eq!(crate::strand_layout::overlaps(&d), vec![], "{what}");
        let shape = |d: &Doc| {
            let c = crate::biopoly::chains(d).into_iter().next().unwrap();
            let p0 = d.atoms[c.residues[0]].p;
            c.atoms().iter().map(|&i| d.atoms[i].p - p0).collect::<Vec<V>>()
        };
        let once = shape(&d);
        crate::biopoly::clean_up(&mut d).unwrap();
        let twice = shape(&d);
        assert!(once.iter().zip(&twice).all(|(a, b)| (*a - *b).length() < 1e-2), "{what}: {once:?} / {twice:?}");
        assert_eq!(copied(&d), before, "{what}");
        laid += 1;
    }
    assert!(laid * 2 > rounds, "only {laid} of {rounds} strands pasted");
    crate::monomer_libs::reset_test_state();
}

/// R17-3: chains with groups drawn on random residues (some D) expand with
/// the same formula, and Contract either refuses or gives the same molecule
/// back; nothing panics.
#[test]
fn r17_3_drawn_groups_on_residues_expand_and_contract_safely() {
    crate::monomer_libs::reset_test_state();
    let bare = |d: &Doc| crate::residue_expand::plain_inchi(&crate::labels::expanded(d));
    let rounds: usize = std::env::var("FUZZ_R17_3").ok().and_then(|v| v.parse().ok()).unwrap_or(24);
    let mut r = Rng(0x5eed_1703);
    for round in 0..rounds {
        let letters = ['A', 'G', 'I', 'L', 'K', 'F', 'S', 'T', 'V', 'D', 'E', 'P'];
        let text: String = (0..2 + r.below(4)).map(|_| letters[r.below(letters.len())]).collect();
        let mut e = Editor { tool: Tool::Monomer, ..Default::default() };
        e.bio.set = 0;
        for c in text.chars() {
            assert!(e.hotkey_char(c));
        }
        let c = crate::biopoly::chains(&e.doc)[0].clone();
        if r.below(2) == 0 {
            e.selection.atoms = c.residues.iter().copied().filter(|_| r.below(2) == 0).collect();
            e.bio_switch_stereo();
            e.error = None;
            e.selection = Default::default();
        }
        let c = crate::biopoly::chains(&e.doc)[0].clone();
        for _ in 0..1 + r.below(2) {
            let on = c.residues[r.below(c.len())];
            let g = ["C", "Boc", "Ac", "Et"][r.below(4)];
            let p = e.doc.atoms[on].p + vec2(r.f(-30., 30.), 30.);
            let a = e.doc.add(p, g);
            e.doc.link(on, a, 1);
        }
        let log = format!("round {round}: {text} {:?}", e.doc.atoms.iter().map(|a| a.e.clone()).collect::<Vec<_>>());
        let f = e.doc.analyze().formula();
        let before = e.doc.clone();
        e.bio_expand();
        if e.error.is_some() {
            assert_eq!(e.doc, before, "{log}");
            continue;
        }
        assert_eq!(e.doc.analyze().formula(), f, "{log}");
        let expanded = e.doc.clone();
        e.bio_contract();
        if e.error.is_some() {
            assert_eq!(e.doc, expanded, "{log}");
            continue;
        }
        assert_eq!(e.doc.analyze().formula(), f, "{log}");
        assert_eq!(bare(&e.doc), bare(&before), "{log}");
    }
    crate::monomer_libs::reset_test_state();
}

/// Review of round 17: hostile and stereo-bearing inline-SMILES residues
/// (N-methyl, R1 on carbon, rings, disconnected parts, extra or doubled
/// points, charges, isotopes, odd point numbers) at the start, middle and
/// end of a chain, next to caps, D residues and a second chain. Paste never
/// panics or hangs; what pastes means the HELM's own build, stereo included
/// (the residues read as their Copy As HELM), through CDXML and CDX; Expand
/// and Contract keep it, and undo gives the paste back.
#[test]
fn review17_hostile_inline_residues_keep_the_molecule_and_its_stereo() {
    crate::monomer_libs::reset_test_state();
    let full_inchi = |d: &Doc| crate::inchi::inchi(&crate::labels::expanded(d)).ok();
    // The molecule a drawing of residues means: its Copy As HELM built.
    let meant = |d: &Doc| crate::biopolymer::helm_text(d).ok().and_then(|h| crate::helm_build::structure(&h, crate::monomers::global()).ok()).and_then(|x| crate::inchi::inchi(&x).ok());
    const X: &[&str] = &[
        "C[C@H](N(C)[*:1])C([*:2])=O",
        "C[C@@H](N(C)[*:1])C([*:2])=O",
        "[*:1][C@@H](C)C([*:2])=O",
        "[*:1][C@H](C)C([*:2])=O",
        "N([*:1])[C@@H]([C@H](C)CC)C([*:2])=O",
        "C[C@H](N[*:1])[C@@H](C)C([*:2])=O",
        "O=C([*:2])[C@@H]1CCCN1[*:1]",
        "N[*:1]",
        "C([*:2])=O",
        "[*:1][*:2]",
        "[*:1]C[*:2]",
        "[*:2]NCC([*:1])=O",
        "N([*:1])CC([*:2])=O.CCO",
        "N([*:1])CC([*:2])=O.[*:3]C",
        "N([*:1])C(C[*:3])C([*:2])=O",
        "[*:1]N1CC1C([*:2])=O",
        "N([*:1])[13CH2]C([*:2])=O",
        "[NH+]([*:1])CC([*:2])=O",
        "N([*:1])C=C([*:2])",
        "N([*:1])c1ccc(cc1)C([*:2])=O",
        "N([*:1])CC([*:2])=O([*:1])",
        "N([*:1])CC([*:1])=O",
        "N([*:01])CC([*:002])=O",
        "N([*:999])CC([*:2])=O",
        "N([*:1)CC([*:2])=O",
        "N([*:1])C/C=C/C([*:2])=O",
        "N([*:1])[C@@H](CS[*:3])C([*:2])=O",
        "N([*:1])[C@H]([C@@H](O)C)C([*:2])=O",
        "N([*:1])C(C)(C)C([*:2])=O",
    ];
    const SHAPES: &[&str] = &["A.{X}.G", "{X}.A", "A.{X}", "{X}", "[ac].A.{X}.G.[am]", "{X}.{X}", "[dA].{X}.F", "A.{X}.G|PEPTIDE2{K.{X}}"];
    let mut pasted_mixed = 0;
    for x in X {
        for shape in SHAPES {
            let body = shape.replace("{X}", &format!("[{x}]"));
            let helm = format!("PEPTIDE1{{{body}}}$$$$V2.0");
            let t = std::time::Instant::now();
            crate::monomer_libs::reset_test_state();
            let r = std::panic::catch_unwind(|| crate::residue_lib::paste(&helm, &Doc::default()));
            let Ok(r) = r else { panic!("{helm}: paste panicked") };
            assert!(t.elapsed().as_secs() < 10, "{helm}: {:?}", t.elapsed());
            let Ok((d, labelled)) = r else { continue };
            let Ok(full) = crate::helm_build::structure(&helm, crate::monomers::global()) else { continue };
            let want = full_inchi(&full);
            let mixed = labelled && d.atoms.iter().any(|a| a.e == "C");
            pasted_mixed += usize::from(mixed);
            assert_eq!(if mixed { meant(&d) } else { full_inchi(&d) }, want, "{helm}: paste ({})", if mixed { "mixed" } else { "plain" });
            for how in ["cdxml", "cdx"] {
                let back = if how == "cdx" { Doc::from_cdx(&d.to_cdx().unwrap()) } else { Doc::parse(&d.cdxml(), "cdxml") }.unwrap_or_else(|e| panic!("{helm} {how}: {e}"));
                assert_eq!(if mixed { meant(&back) } else { full_inchi(&back) }, want, "{helm}: {how}");
            }
            if !mixed {
                continue;
            }
            let mut e = Editor { doc: d.clone(), ..Default::default() };
            e.selection.atoms = (0..e.doc.atoms.len()).collect();
            e.bio_expand();
            let mut steps = 0;
            if e.error.is_none() {
                steps += 1;
                assert_eq!(full_inchi(&e.doc), want, "{helm}: expand");
                e.selection.atoms = (0..e.doc.atoms.len()).collect();
                e.bio_contract();
                if e.error.is_none() {
                    steps += 1;
                    assert_eq!(meant(&e.doc), want, "{helm}: contract");
                }
            }
            e.error = None;
            for _ in 0..steps {
                e.history(true);
            }
            assert_eq!(e.doc, d, "{helm}: undo");
        }
    }
    eprintln!("mixed pastes: {pasted_mixed}");
    crate::monomer_libs::reset_test_state();
}

/// Review of round 17: strands pasted at extreme label sizes (0, tiny,
/// huge, NaN) and a 100-mer gapmer lay out quickly with finite positions
/// and, at usual sizes, no label over another; `first_clear` with thousands
/// of letter boxes stays quick.
#[test]
fn review17_strand_layout_at_extreme_sizes_and_lengths() {
    crate::monomer_libs::reset_test_state();
    crate::tests_r15_3::install();
    let long: String = (0..100).map(|k| ["[LR](A)[sP]", "[MOE]([5meC])P", "R(U)[sP]", "[dR](T)P"][k % 4]).collect::<Vec<_>>().join(".");
    let cases = [
        format!("RNA1{{{}.R(A)}}$$$$V2.0", long),
        "RNA1{R([*:1]c1ncnc2c1ncn2CCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCC)P.R(A)P.R(C)}$$$$V2.0".to_string(),
        "RNA1{[LR](A)[sP].[MOE](T)[sP].[mR](G)}$$$$V2.0".to_string(),
        "PEPTIDE1{A.G.L.K.F.[dA].[Aib]}$$$$V2.0".to_string(),
    ];
    for helm in &cases {
        for size in [0.0f32, 0.01, 1., 10., 72., 400., f32::NAN, 1e30] {
            let mut e = Editor::default();
            e.doc.style.label = size;
            let t = std::time::Instant::now();
            let r = e.paste_text(crate::commands::Cmd::PasteHelm, helm);
            let el = t.elapsed();
            assert!(el.as_secs() < 20, "{} size {size}: paste {el:?}", &helm[..40.min(helm.len())]);
            if r.is_err() || e.error.is_some() {
                continue;
            }
            let t = std::time::Instant::now();
            let mut d = e.doc.clone();
            let _ = crate::biopoly::clean_up(&mut d);
            let _ = d.cdxml();
            // R23-0: about 1 s unloaded for the 100-mer (was 1.5–4 s, over
            // 20 s under the parallel suite).
            assert!(t.elapsed().as_secs() < 10, "size {size}: clean up {:?}", t.elapsed());
            assert!(d.atoms.iter().all(|a| a.p.x.is_finite() && a.p.y.is_finite()) || !size.is_finite() || size > 1e6, "size {size}: non-finite positions");
            if (1. ..=72.).contains(&size) && helm.len() < 400 {
                assert_eq!(crate::strand_layout::overlaps(&d), vec![], "{helm} size {size}");
            }
        }
    }
    // first_clear with many boxes stays quick.
    let many: Vec<emath::Rect> = (0..3000).map(|k| emath::Rect::from_min_size(emath::pos2(k as f32 * 0.5, 0.), vec2(0.4, 1.))).collect();
    let fixed: Vec<(V, &[emath::Rect])> = (0..4).map(|k| (vec2(k as f32 * 3., 0.), many.as_slice())).collect();
    let t = std::time::Instant::now();
    let x = crate::strand_layout::first_clear(&fixed, &many, V::ZERO, vec2(1., 0.), 0.);
    assert!(x.is_finite() && t.elapsed().as_secs() < 10, "first_clear: {x} in {:?}", t.elapsed());
    crate::monomer_libs::reset_test_state();
}

/// Review of round 17: an inline-SMILES monomer node whose SMILES (value
/// and label) is hostile (empty, 20 000 atoms, 5000 open brackets, 98 ring
/// closures, 300 points, bad stereo, another HELM) reads, saves, expands and
/// contracts without a panic, quickly.
#[test]
fn review17_damaged_inline_nodes_never_panic() {
    crate::monomer_libs::reset_test_state();
    let d = crate::residue_lib::paste("PEPTIDE1{A.[C[C@H](N(C)[*:1])C([*:2])=O].G}$$$$V2.0", &Doc::default()).unwrap().0;
    let xml = d.cdxml();
    assert!(xml.contains("monomerSymbol"));
    let deep = "(".repeat(5000);
    let long = "C".repeat(20000) + "N[*:1]C([*:2])=O";
    let rings: String = (1..99).map(|k| format!("C%{k:02}")).collect();
    let many_marks: String = (1..300).map(|k| format!("C[*:{k}]")).collect();
    let hostile = [
        "", "[*:1]", "[*:1][*:2]", "C([*:2])=O", "N[*:1]", &deep, &long, &rings, &many_marks, "[*:1]N1CC1C([*:2])=O", "N([*:1])CC([*:2])=O.CCO",
        "C@@@@", "[C@@H@](N[*:1])C([*:2])=O", "[*:1]N[C@@](C)(C)(C)(C)C([*:2])=O", "[U+12]([*:1])[*:2]", "[*:1]N[*:2]", "[Xx][*:1]", "N([*:1])C([*:2])=O%00",
        "N([*:1])C([*:2])=O CCC", "[*:1]NCC(=O)[*:2]|PEPTIDE2{A}", "N([*:1])C(=O)[*:2]$$$$", "A", "G", "PEPTIDE1{A}",
    ];
    let mut tried = 0;
    for h in hostile {
        for (k, m) in xml.match_indices("Name=\"monomerSymbol\" Value=\"").map(|(k, m)| (k, m.len())).collect::<Vec<_>>() {
            let at = k + m;
            let end = at + xml[at..].find('"').unwrap();
            let mut x = xml.clone();
            x.replace_range(at..end, &crate::files::escape(h));
            // The label text too.
            for variant in [x.clone(), x.replacen(&crate::files::escape("C[C@H](N(C)[*:1])C([*:2])=O"), &crate::files::escape(h), 8)] {
                tried += 1;
                let t = std::time::Instant::now();
                let r = std::panic::catch_unwind(|| {
                    if let Ok(back) = Doc::parse(&variant, "cdxml") {
                        let _ = crate::biopolymer::helm_text(&back);
                        let again = back.cdxml();
                        let _ = Doc::parse(&again, "cdxml").unwrap();
                        let _ = back.to_cdx().map(|c| Doc::from_cdx(&c));
                        let mut e = Editor { doc: back, ..Default::default() };
                        e.selection.atoms = (0..e.doc.atoms.len()).collect();
                        e.bio_expand();
                        e.selection.atoms = (0..e.doc.atoms.len()).collect();
                        e.bio_contract();
                    }
                });
                assert!(r.is_ok(), "{h:.60}: panicked");
                assert!(t.elapsed().as_secs() < 15, "{h:.60}: {:?}", t.elapsed());
            }
        }
    }
    assert!(tried > 0);
    crate::monomer_libs::reset_test_state();
}

/// Review of round 17: chains with inline residues, a disulfide, caps, a
/// BLOB or D residues, with or without a group drawn on a residue, expanded
/// and then contracted whole or in part. Contract keeps the molecule or
/// changes nothing: a part of an expanded chain read as a HELM with inline
/// residues was contracted and its bonds to the atoms left out were dropped
/// (`biopoly::contract`). Expand keeps every centre; undo goes back to the
/// start (`FUZZ_R17_REVIEW` rounds, default 60).
#[test]
fn review17_contract_of_part_of_a_chain_keeps_the_molecule() {
    crate::monomer_libs::reset_test_state();
    let meant = |d: &Doc| crate::biopolymer::helm_text(d).ok().and_then(|h| crate::helm_build::structure(&h, crate::monomers::global()).ok()).and_then(|x| crate::inchi::inchi(&x).ok());
    let mut r = Rng(0x17_ab);
    let rounds: usize = std::env::var("FUZZ_R17_REVIEW").ok().and_then(|v| v.parse().ok()).unwrap_or(60);
    let pool = [
        "PEPTIDE1{A.[C[C@H](N(C)[*:1])C([*:2])=O].G.L}$$$$V2.0",
        "PEPTIDE1{[ac].F.[CC(C)C[C@@H](N(C)[*:1])C([*:2])=O].K.[am]}$$$$V2.0",
        "PEPTIDE1{C.[CCC(CC)(N[*:1])C([*:2])=O].C}$PEPTIDE1,PEPTIDE1,1:R3-3:R3$$$V2.0",
        "PEPTIDE1{A.[O=C([*:2])[C@@H]1CCCCN1[*:1]].S}|PEPTIDE2{G.[C[C@H](N(C)[*:1])C([*:2])=O]}$$$$V2.0",
        "PEPTIDE1{A.G.C}|BLOB1{Bead}$PEPTIDE1,BLOB1,3:R3-?:?$$$V2.0",
        "PEPTIDE1{[dA].I.T}$$$$V2.0",
    ];
    for round in 0..rounds {
        let h = pool[r.below(pool.len())];
        let Ok((d, _)) = crate::residue_lib::paste(h, &Doc::default()) else { continue };
        let mut e = Editor { doc: d.clone(), ..Default::default() };
        let mut what = format!("round {round}: {h}");
        let f0 = crate::labels::expanded(&d).analyze().formula();
        // Something drawn on a random residue first, sometimes.
        if r.below(2) == 0 {
            // (A residue whose every point is taken has no room for it.)
            let res: Vec<usize> = (0..e.doc.atoms.len()).filter(|&i| crate::biopoly::is_residue(&e.doc, i) && e.doc.bonds.iter().filter(|b| b.0 == i || b.1 == i).count() < 3).collect();
            if !res.is_empty() {
                let on = res[r.below(res.len())];
                let g = ["C", "Boc", "Ac", "OMe", "Cl"][r.below(5)];
                let p = e.doc.atoms[on].p + vec2(r.f(-20., 20.), 30.);
                let a = e.doc.add(p, g);
                e.doc.link(on, a, 1);
                what += &format!(" {g} on {}", e.doc.atoms[on].e);
                e.undo.clear();
            }
        }
        let start = e.doc.clone();
        let f = crate::labels::expanded(&start).analyze().formula();
        let m0 = meant(&start);
        let _ = f0;
        let mut steps = 0;
        e.selection.atoms = (0..e.doc.atoms.len()).collect();
        e.bio_expand();
        if e.error.take().is_none() {
            steps += 1;
            assert_eq!(e.doc.analyze().formula(), f, "{what}: expand");
            if let Some(m) = &m0 {
                assert_eq!(crate::inchi::inchi(&e.doc).ok().as_ref(), Some(m), "{what}: expand stereo");
            }
        }
        // Contract all or a random part.
        let n = e.doc.atoms.len();
        let part: Vec<usize> = if r.below(2) == 0 { (0..n).collect() } else { (0..n).filter(|_| r.below(4) != 0).collect() };
        e.selection.atoms = part.clone();
        let before = e.doc.clone();
        let t = std::time::Instant::now();
        e.bio_contract();
        assert!(t.elapsed().as_secs() < 20, "{what}: contract {:?}", t.elapsed());
        if e.error.take().is_none() {
            steps += 1;
            assert_eq!(crate::labels::expanded(&e.doc).analyze().formula(), f, "{what}: contract (part of {} of {n})", part.len());
            if part.len() == n {
                if let (Some(m), Some(now)) = (&m0, meant(&e.doc)) {
                    assert_eq!(&now, m, "{what}: contract stereo");
                }
            }
        } else {
            assert_eq!(e.doc, before, "{what}: refused contract changed the drawing");
        }
        // Files.
        let xml = e.doc.cdxml();
        let back = Doc::parse(&xml, "cdxml").unwrap_or_else(|err| panic!("{what}: {err}"));
        assert_eq!(crate::labels::expanded(&back).analyze().formula(), f, "{what}: cdxml");
        if let (Some(a), Some(b)) = (meant(&e.doc), meant(&back)) {
            assert_eq!(a, b, "{what}: cdxml stereo");
        }
        for _ in 0..steps {
            e.history(true);
        }
        assert_eq!(e.doc, start, "{what}: undo");
    }
    crate::monomer_libs::reset_test_state();
}

/// Review of round 17: strands of monomers with 150-character symbols paste
/// and clean up quickly (as atoms today), and a strand drawn as residues has
/// no label over another.
#[test]
fn review17_strands_of_very_long_symbols_stay_quick() {
    use crate::monomers::{Library, Monomer, PolymerType, Role};
    crate::monomer_libs::reset_test_state();
    let mut lib = Library::built_in();
    let sugar = [(1, "H"), (2, "H"), (3, "OH")];
    let long_s = format!("S{}", "x".repeat(150));
    let long_b = format!("B{}", "(y)".repeat(40));
    lib.monomers.push(Monomer::new(&long_s, "long sugar", PolymerType::Rna, Role::Backbone, "R", "[*:1]OCC1OC([*:3])C(O)C1O[*:2]", &sugar));
    lib.monomers.push(Monomer::new(&long_b, "long base", PolymerType::Rna, Role::Branch, "C", "[*:1]N1C(=O)N=C(N)C(C)=C1", &[(1, "H")]));
    crate::monomers::install(lib);
    for n in [1usize, 2, 5, 30] {
        let body: Vec<String> = (0..n).map(|k| format!("[{long_s}]([{long_b}]){}", if k + 1 < n { "P" } else { "" })).collect();
        let helm = format!("RNA1{{{}}}$$$$V2.0", body.join("."));
        let mut e = Editor::default();
        let t = std::time::Instant::now();
        let r = e.paste_text(crate::commands::Cmd::PasteHelm, &helm);
        eprintln!("long {n}: {:?} {:?} {:?} in {:?}", r.err(), e.error, e.doc.atoms.first().map(|a| a.e.len()), t.elapsed());
        assert!(t.elapsed().as_secs() < 20, "{n}: {:?}", t.elapsed());
        let mut d = e.doc.clone();
        let t = std::time::Instant::now();
        let _ = crate::biopoly::clean_up(&mut d);
        assert!(t.elapsed().as_secs() < 20, "{n}: clean up {:?}", t.elapsed());
        if crate::biopoly::chains(&d).len() == 1 {
            assert_eq!(crate::strand_layout::overlaps(&d), vec![], "{n}");
        }
    }
    crate::monomer_libs::reset_test_state();
}

/// Review of round 17: a wedge flipped after Expand (with or without a
/// group drawn on a residue) is kept by Contract: expanding the contracted
/// chain again gives the drawing's own stereo (`FUZZ_R17_REVIEW` rounds).
#[test]
fn review17_a_flipped_wedge_survives_contract() {
    crate::monomer_libs::reset_test_state();
    let meant = |d: &Doc| crate::biopolymer::helm_text(d).ok().and_then(|h| crate::helm_build::structure(&h, crate::monomers::global()).ok()).and_then(|x| crate::inchi::inchi(&x).ok());
    let mut r = Rng(0x17_f1);
    let rounds: usize = std::env::var("FUZZ_R17_REVIEW").ok().and_then(|v| v.parse().ok()).unwrap_or(60);
    let mut kept = 0;
    for round in 0..rounds {
        let letters = ['A', 'I', 'L', 'K', 'F', 'S', 'T', 'V', 'G'];
        let text: String = (0..2 + r.below(3)).map(|_| letters[r.below(letters.len())]).collect();
        let mut e = Editor { tool: Tool::Monomer, ..Default::default() };
        e.bio.set = 0;
        for c in text.chars() {
            assert!(e.hotkey_char(c));
        }
        let mut what = format!("round {round}: {text}");
        if r.below(2) == 0 {
            let c = crate::biopoly::chains(&e.doc)[0].clone();
            let on = c.residues[r.below(c.len())];
            let g = ["C", "Boc", "Et"][r.below(3)];
            let p = e.doc.atoms[on].p + vec2(0., 30.);
            let a = e.doc.add(p, g);
            e.doc.link(on, a, 1);
            what += &format!(" {g} on {}", e.doc.atoms[on].e);
        }
        e.selection.atoms = (0..e.doc.atoms.len()).collect();
        e.bio_expand();
        if e.error.take().is_some() {
            continue;
        }
        let wedges: Vec<usize> = (0..e.doc.bonds.len()).filter(|&k| matches!(e.doc.bonds[k].2, 4 | 5)).collect();
        if wedges.is_empty() {
            continue;
        }
        let k = wedges[r.below(wedges.len())];
        // (An undefined centre reads as the library's L residue, as it
        // always has: only a flipped wedge is checked.)
        e.doc.bonds[k].2 = if e.doc.bonds[k].2 == 4 { 5 } else { 4 };
        what += " flip a wedge";
        let drawn = crate::inchi::inchi(&e.doc).unwrap();
        e.selection.atoms = (0..e.doc.atoms.len()).collect();
        e.bio_contract();
        if e.error.take().is_some() {
            continue;
        }
        kept += 1;
        // What the residues mean, expanded with their configuration.
        let mut x = Editor { doc: e.doc.clone(), ..Default::default() };
        x.selection.atoms = (0..x.doc.atoms.len()).collect();
        x.bio_expand();
        let again = if x.error.is_none() { crate::inchi::inchi(&x.doc).ok() } else { None };
        assert_eq!(again.as_deref(), Some(drawn.as_str()), "{what}: contract then expand ({:?}, helm {:?}, meant {:?})", x.error, crate::biopolymer::helm_text(&e.doc), meant(&e.doc).map(|m| m == drawn));
    }
    eprintln!("contracted {kept}");
    crate::monomer_libs::reset_test_state();
}

/// Review of round 17: chains with inline residues edited (groups drawn on
/// any atom, residues switched to D, wedges flipped, atoms moved) save as
/// CDXML and CDX with the same formula, Copy As HELM and stereo
/// (`FUZZ_R17_REVIEW` rounds).
#[test]
fn review17_edited_inline_chains_save_with_their_stereo() {
    crate::monomer_libs::reset_test_state();
    let meant = |d: &Doc| crate::biopolymer::helm_text(d).ok().and_then(|h| crate::helm_build::structure(&h, crate::monomers::global()).ok()).and_then(|x| crate::inchi::inchi(&x).ok());
    let mut r = Rng(0x17_ed);
    let rounds: usize = std::env::var("FUZZ_R17_REVIEW").ok().and_then(|v| v.parse().ok()).unwrap_or(60);
    let pool = [
        "PEPTIDE1{A.[C[C@H](N(C)[*:1])C([*:2])=O].G.L}$$$$V2.0",
        "PEPTIDE1{[ac].F.[CC(C)C[C@@H](N(C)[*:1])C([*:2])=O].K.[am]}$$$$V2.0",
        "PEPTIDE1{A.[O=C([*:2])[C@@H]1CCCCN1[*:1]].S}|PEPTIDE2{G.[C[C@H](N(C)[*:1])C([*:2])=O]}$$$$V2.0",
        "PEPTIDE1{[C[C@H](N(C)[*:1])C([*:2])=O].I.T}$$$$V2.0",
        "PEPTIDE1{V.I.[CCC(CC)(N[*:1])C([*:2])=O]}$$$$V2.0",
        "PEPTIDE1{A.I.G}$$$$V2.0",
    ];
    let mut monomer_form = 0;
    for round in 0..rounds {
        let h = pool[r.below(pool.len())];
        let Ok((mut d, _)) = crate::residue_lib::paste(h, &Doc::default()) else { continue };
        let mut what = format!("round {round}: {h}");
        for _ in 0..1 + r.below(3) {
            let i = r.below(d.atoms.len());
            match r.below(5) {
                0 | 1 => {
                    let g = ["C", "C", "Et", "OMe", "Boc", "Cl", "CF3"][r.below(7)];
                    let p = d.atoms[i].p + vec2(r.f(-25., 25.), 30.);
                    let a = d.add(p, g);
                    d.link(i, a, 1);
                    what += &format!(" {g} on {}", d.atoms[i].e);
                }
                2 => {
                    let mut e = Editor { doc: d.clone(), ..Default::default() };
                    e.selection.atoms = vec![i];
                    e.bio_switch_stereo();
                    if e.error.is_none() {
                        what += &format!(" switch {}", d.atoms[i].e);
                        d = e.doc;
                    }
                }
                3 => d.atoms[i].p += vec2(r.f(-30., 30.), r.f(-30., 30.)),
                _ => {
                    let wedges: Vec<usize> = (0..d.bonds.len()).filter(|&k| matches!(d.bonds[k].2, 4 | 5)).collect();
                    if !wedges.is_empty() {
                        let k = wedges[r.below(wedges.len())];
                        d.bonds[k].2 = 9 - d.bonds[k].2;
                        what += " flip a wedge";
                    }
                }
            }
        }
        let Ok(d) = d.validate() else { continue };
        let f = crate::labels::expanded(&d).analyze().formula();
        let m = meant(&d);
        let helm = crate::biopolymer::helm_text(&d).ok().map(|h| chains_in_any_order(&h));
        let xml = d.cdxml();
        monomer_form += usize::from(xml.contains(r#"NodeType="Monomer""#));
        for (how, back) in [("cdxml", Doc::parse(&xml, "cdxml")), ("cdx", Doc::from_cdx(&d.to_cdx().unwrap()))] {
            let back = back.unwrap_or_else(|err| panic!("{what} {how}: {err}"));
            assert_eq!(crate::labels::expanded(&back).analyze().formula(), f, "{what}: {how} formula");
            assert_eq!(crate::biopolymer::helm_text(&back).ok().map(|h| chains_in_any_order(&h)), helm, "{what}: {how} helm");
            assert_eq!(meant(&back), m, "{what}: {how} stereo");
        }
    }
    eprintln!("monomer form {monomer_form} of {rounds}");
    crate::monomer_libs::reset_test_state();
}

/// Review of round 17: Contract Residues (which the context menu runs to
/// offer it on right-click) of long full-atom peptides with methyls drawn on
/// some nitrogens finishes in a few seconds at most, and still contracts a
/// 40-mer and an 80-mer with every methyl on its residue; amide polymers
/// that are no peptide are refused quickly. Before, the drawn-group reading
/// compared two InChIs of the whole chain (3 s for 600 atoms) and read up to
/// 48 times whatever the size (21 s for a 160-mer).
/// Methylated α-nitrogens (N–Cα–C=O with a carbon drawn on them beyond
/// Cα and the amide) whose residue's side chain holds a heteroatom (a
/// side-chain point: Lys, Ser).
fn nalpha_on_side_chain_residues(d: &Doc) -> usize {
    let nb = |i: usize| -> Vec<usize> { d.bonds.iter().filter(|b| b.0 == i || b.1 == i).map(|b| b.0 + b.1 - i).collect() };
    let carbonyl = |c: usize| d.atoms[c].e == "C" && d.bonds.iter().any(|b| b.2 == 2 && (b.0 == c || b.1 == c) && d.atoms[b.0 + b.1 - c].e == "O");
    let mut count = 0;
    for n in (0..d.atoms.len()).filter(|&i| d.atoms[i].e == "N") {
        let Some(ca) = nb(n).into_iter().find(|&c| d.atoms[c].e == "C" && nb(c).iter().any(|&z| carbonyl(z))) else { continue };
        let methyl = nb(n).iter().any(|&c| c != ca && d.atoms[c].e == "C" && nb(c).len() == 1);
        if !methyl {
            continue;
        }
        // The side chain: Cα's branch away from N and the carbonyl.
        let mut side: Vec<usize> = nb(ca).into_iter().filter(|&x| x != n && !carbonyl(x)).collect();
        let mut k = 0;
        while k < side.len() {
            for x in nb(side[k]) {
                if x != ca && !side.contains(&x) {
                    side.push(x)
                }
            }
            k += 1
        }
        if side.iter().any(|&x| d.atoms[x].e != "C") {
            count += 1
        }
    }
    count
}

#[test]
fn review17_contract_of_long_chains_with_drawn_groups_stays_quick() {
    crate::monomer_libs::reset_test_state();
    let chain = |n: usize, every: usize| {
        let h = format!("PEPTIDE1{{{}}}$$$$V2.0", ["A", "K", "L", "F", "S"].iter().cycle().take(n).cloned().collect::<Vec<_>>().join("."));
        let mut d = crate::helm_build::structure(&h, crate::monomers::global()).unwrap();
        let ns: Vec<usize> = (0..d.atoms.len()).filter(|&i| d.atoms[i].e == "N").collect();
        for (k, &n) in ns.iter().enumerate() {
            if every > 0 && k % every == 3 {
                let p = d.atoms[n].p + vec2(0., 20.);
                let c = d.add(p, "C");
                d.link(n, c, 1);
            }
        }
        d
    };
    let cases: Vec<(&str, Doc, Option<bool>, f32)> = vec![
        ("nylon", Doc::from_smiles(&format!("N{}C(=O)O", "CCCCCC(=O)N".repeat(40))).unwrap(), Some(false), 3.),
        ("N-methyl-Ala 30-mer", Doc::from_smiles(&format!("CN{}C(=O)O", "[C@@H](C)C(=O)N(C)".repeat(30))).unwrap(), None, 3.),
        ("40-mer", chain(40, 0), Some(true), 1.),
        ("40-mer with 4 methyls", chain(40, 10), Some(true), 3.),
        ("80-mer with 8 methyls", chain(80, 10), None, 5.),
        ("160-mer with 16 methyls", chain(160, 10), None, 10.),
    ];
    for (name, d, want, limit) in cases {
        let ids: Vec<usize> = (0..d.atoms.len()).collect();
        let t = std::time::Instant::now();
        let ok = crate::helm_extra::contractable(&d, &ids);
        let took = t.elapsed().as_secs_f32();
        eprintln!("{name}: {} atoms, contractable {ok} in {took:.2} s", d.atoms.len());
        assert!(took < limit, "{name}: {took:.2} s");
        if let Some(w) = want {
            assert_eq!(ok, w, "{name}");
        }
        if ok {
            let mut x = d.clone();
            crate::biopoly::contract(&mut x, &[]).unwrap();
            assert_eq!(crate::labels::expanded(&x).analyze().formula(), d.analyze().formula(), "{name}");
            let residues = (0..x.atoms.len()).filter(|&i| crate::biopoly::is_residue(&x, i)).count();
            let drawn = x.atoms.iter().filter(|a| a.e == "C").count();
            eprintln!("{name}: {residues} residues, {drawn} drawn carbons");
            // Every residue with its methyl drawn on it, as before the
            // speed-up, except an Nα-methyl on a residue with a side-chain
            // point (Lys, Ser): since R18-1 a group drawn on such a label
            // goes on its side chain, so that residue stays inline atoms.
            let total: usize = name.split('-').next().and_then(|t| t.parse().ok()).unwrap_or(0);
            if name.starts_with("40-mer") || name.starts_with("80-mer") {
                assert_eq!(residues, total - nalpha_on_side_chain_residues(&d), "{name}");
            }
        }
    }
    crate::monomer_libs::reset_test_state();
}

/// Review of round 17: the quick same-molecule test of Contract Residues
/// agrees with the InChI main layers: the same molecule renumbered, or with
/// its aromatic double bonds drawn in the other places, or with a hydrogen
/// drawn, is the same; an isomer, another charge or isotope, or one hydrogen
/// more is not. Contract of a chain with drawn methyls still contracts every
/// residue (a first version compared atom counts, and a drawn hydrogen of the
/// expansion made every such chain fall back to inline atoms).
#[test]
fn review17_same_skeleton_agrees_with_the_inchi() {
    crate::monomer_libs::reset_test_state();
    let renumbered = |a: &Doc, seed: u64| {
        let mut r = Rng(seed);
        let n = a.atoms.len();
        let mut perm: Vec<usize> = (0..n).collect();
        for i in (1..n).rev() {
            perm.swap(i, r.below(i + 1));
        }
        let mut b = a.clone();
        for (i, &p) in perm.iter().enumerate() {
            b.atoms[p] = a.atoms[i].clone();
        }
        for x in &mut b.bonds {
            *x = crate::model::Bond(perm[x.0], perm[x.1], x.2);
        }
        b
    };
    let h = format!("PEPTIDE1{{{}}}$$$$V2.0", ["A", "K", "L", "F", "S", "W", "Y", "H"].iter().cycle().take(24).cloned().collect::<Vec<_>>().join("."));
    let mut pool: Vec<Doc> = vec![crate::helm_build::structure(&h, crate::monomers::global()).unwrap()];
    for s in ["c1ccccc1C(=O)NCC(=O)O", "C1=CC=CC=C1C(=O)NCC(=O)O", "OC(=O)CNC(=O)c1ccccc1", "CC(C)C[C@H](N)C(=O)O", "CC(C)C[C@@H](N)C(=O)O", "CCC(C)C(N)C(=O)O", "C[N+](C)(C)CC(=O)[O-]", "C[13CH2]C(=O)O", "CCC(=O)O", "CC=CC(=O)O", "C12CC3CC(CC(C3)C1)C2", "[H]OC(=O)CC", "[2H]OC(=O)CC"] {
        pool.push(Doc::from_smiles(s).unwrap());
    }
    for (x, a) in pool.iter().enumerate() {
        for (y, b) in pool.iter().enumerate() {
            let inchi = matches!((crate::residue_expand::plain_inchi(a), crate::residue_expand::plain_inchi(b)), (Some(p), Some(q)) if p == q);
            for seed in [1u64, 7, 99] {
                let b2 = renumbered(b, seed + y as u64);
                assert_eq!(crate::residue_expand::same_skeleton(a, &b2), inchi, "{x} vs {y} (seed {seed})");
            }
        }
    }
    crate::monomer_libs::reset_test_state();
}

/// R18-2: random head-to-tail peptide rings with inline-SMILES residues
/// (and sometimes a methyl drawn on a residue label) and random cyclic
/// strands: pasted, written (CDXML and CDX) and read back with the same
/// Copy As HELM and formula; a ring written in the monomer form has exactly
/// one `Cyclic` bond. `FUZZ_R18_2` sets the rounds (default 40).
#[test]
fn r18_2_cyclic_chains_round_trip() {
    let rounds = std::env::var("FUZZ_R18_2").ok().and_then(|v| v.parse().ok()).unwrap_or(40);
    let mut r = Rng(0x5EED_1802);
    crate::monomer_libs::reset_test_state();
    let library = ["A", "D", "F", "G", "K", "L", "P", "S", "V", "Y"];
    let inline = ["[C[C@H](N(C)[*:1])C([*:2])=O]", "[CC(C)C[C@@H](N(C)[*:1])C([*:2])=O]", "[CCC(CC)(N[*:1])C([*:2])=O]"];
    let sugars = ["R", "[dR]"];
    let bases = ["A", "C", "G", "T", "U"];
    let cyclic_count = |xml: &str| xml.matches(r#"Connectivity="Cyclic""#).count();
    let (mut rings, mut monomer_form) = (0, 0);
    for round in 0..rounds {
        let helm = if r.below(3) == 0 {
            let n = 2 + r.below(4);
            let units: Vec<String> = (0..n).map(|_| format!("{}({})P", sugars[r.below(2)], bases[r.below(bases.len())])).collect();
            format!("RNA1{{{}}}$RNA1,RNA1,1:R1-{}:R2$$$V2.0", units.join("."), 3 * n)
        } else {
            let n = 3 + r.below(5);
            let mut units: Vec<String> = (0..n).map(|_| library[r.below(library.len())].to_string()).collect();
            for _ in 0..1 + r.below(2) {
                let at = r.below(n);
                units[at] = inline[r.below(inline.len())].to_string();
            }
            format!("PEPTIDE1{{{}}}$PEPTIDE1,PEPTIDE1,1:R1-{n}:R2$$$V2.0", units.join("."))
        };
        let what = format!("round {round}: {helm}");
        let Ok((mut d, _)) = crate::residue_lib::paste(&helm, &Doc::default()) else { continue };
        let full = crate::helm_build::structure(&helm, crate::monomers::global()).unwrap_or_else(|e| panic!("{what}: {e}"));
        assert_eq!(d.analyze().formula(), full.analyze().formula(), "{what}");
        let residues: Vec<usize> = (0..d.atoms.len()).filter(|&i| crate::biopoly::is_residue(&d, i)).collect();
        if residues.is_empty() {
            continue;
        }
        if helm.starts_with("PEPTIDE") && r.below(3) == 0 {
            let i = residues[r.below(residues.len())];
            let p = d.atoms[i].p;
            let m = d.add(p + vec2(0., -20.), "C");
            d.link(i, m, 1);
        }
        let want = match crate::biopolymer::helm_text(&d) {
            Ok(w) => w,
            Err(e) => {
                if std::env::var("R18_2_DUMP").is_ok() {
                    eprintln!("NO HELM {what}: {e}");
                }
                continue;
            }
        };
        rings += 1;
        let f = crate::labels::expanded(&d).analyze().formula();
        let xml = d.cdxml();
        if xml.contains(r#"NodeType="Monomer""#) {
            monomer_form += 1;
            assert_eq!(cyclic_count(&xml), 1, "{what}");
        } else if std::env::var("R18_2_DUMP").is_ok() {
            eprintln!("TEXT FORM {what} -> {want}");
        }
        for (how, back) in [
            ("cdxml", Doc::parse(&xml, "cdxml").unwrap_or_else(|e| panic!("{what}: {e}"))),
            ("cdx", Doc::from_cdx(&d.to_cdx().unwrap()).unwrap_or_else(|e| panic!("{what}: {e}"))),
        ] {
            let got = crate::biopolymer::helm_text(&back).unwrap_or_else(|e| panic!("{what}: {how}: {e}"));
            assert!(crate::inline_chain::same_helm(&got, &want), "{what}: {how}: {got} vs {want}");
            assert_eq!(crate::labels::expanded(&back).analyze().formula(), f, "{what}: {how}");
            let again = back.cdxml();
            assert_eq!(cyclic_count(&again), cyclic_count(&xml), "{what}: {how} saved again");
        }
    }
    crate::monomer_libs::reset_test_state();
    assert!(rings > 0 && monomer_form * 10 >= rings * 9, "only {monomer_form} of {rings} rings in the monomer form");
}

// ------------------------------------------------------------ review 18

/// The plain-InChI-with-stereo of `d` (its labels expanded).
fn r18_inchi(d: &Doc) -> String {
    // Expand Residues takes one chain at a time.
    let has = |d: &Doc| (0..d.atoms.len()).any(|i| crate::biopoly::is_residue(d, i));
    if has(d) {
        let mut e = Editor { doc: d.clone(), ..Default::default() };
        for _ in 0..20 {
            if !has(&e.doc) {
                break;
            }
            e.selection.atoms = (0..e.doc.atoms.len()).collect();
            e.bio_expand();
            assert!(e.error.is_none(), "expand: {:?}", e.error);
        }
        return crate::inchi::inchi(&crate::labels::expanded(&e.doc)).unwrap_or_default();
    }
    crate::inchi::inchi(&crate::labels::expanded(d)).unwrap_or_default()
}

/// Whether the expansion of `d` has a neutral C, N or O with more bonds
/// than it can take (a group drawn on the nitrogen of an N-terminal residue
/// that also has its H terminus drawn: the drawing is no molecule).
fn r18_overfull(d: &Doc) -> bool {
    let x = crate::labels::expanded(d);
    let v = x.valences();
    x.atoms.iter().enumerate().any(|(i, a)| a.q == 0 && v[i] > match a.e.as_str() { "C" => 4, "N" => 3, "O" => 2, _ => 99 })
}

/// Review of round 18: peptides with groups on side chains and backbones
/// drawn atom by atom (depsipeptides, β-amino acids, isopeptides, β-aspartyl
/// links, side-chain lactones, di-Boc, branches, N-terminal and C-terminal
/// protection, a residue acylated by another protected residue): Copy As
/// HELM builds the very molecule drawn (InChI with stereo) or refuses, and
/// Contract Residues keeps it or changes nothing.
#[test]
fn review18_protected_side_chains_never_change_the_molecule() {
    crate::monomer_libs::reset_test_state();
    let cases = [
        // depsipeptide: Ala-Lac ester in the backbone, then Gly
        "N[C@@H](C)C(=O)O[C@@H](C)C(=O)NCC(=O)O",
        // a beta-amino acid with no library monomer between residues
        "N[C@@H](C)C(=O)N[C@@H](Cc1ccccc1)CC(=O)NCC(=O)O",
        "N[C@@H](C)C(=O)NC[C@@H](CC(C)C)C(=O)NCC(=O)O",
        // isopeptide branch: Gly on Lys Nε
        "N[C@@H](C)C(=O)N[C@@H](CCCCNC(=O)CN)C(=O)NCC(=O)O",
        // Boc-Gly on Lys Nε
        "N[C@@H](C)C(=O)N[C@@H](CCCCNC(=O)CNC(=O)OC(C)(C)C)C(=O)NCC(=O)O",
        // beta-aspartyl link
        "N[C@@H](C)C(=O)N[C@@H](C(=O)O)CC(=O)NCC(=O)O",
        // side-chain lactone Ser-O to Asp
        "N[C@@H](C)C(=O)N[C@@H]1COC(=O)C[C@H](NC1=O)C(=O)NCC(=O)O",
        "NCC(=O)N[C@@H](CO)C(=O)NCC(=O)N[C@@H](CC(=O)OC[C@H](N)C(=O)O)C(=O)O",
        // di-Boc Lys
        "N[C@@H](C)C(=O)N[C@@H](CCCCN(C(=O)OC(C)(C)C)C(=O)OC(C)(C)C)C(=O)NCC(=O)O",
        // Boc on Nα and Nε at the N terminus, OtBu at the C end
        "CC(C)(C)OC(=O)N[C@@H](CCCCNC(=O)OC(C)(C)C)C(=O)NCC(=O)OC(C)(C)C",
        // Lys(Boc) with an N-methyl too
        "N[C@@H](C)C(=O)N(C)[C@@H](CCCCNC(=O)OC(C)(C)C)C(=O)NCC(=O)O",
        // Ser(Ac): an acyl on a side-chain oxygen, Thr(tBu), Tyr(Bn)
        "N[C@@H](C)C(=O)N[C@@H](COC(C)=O)C(=O)N[C@@H]([C@@H](C)OC(C)(C)C)C(=O)N[C@@H](Cc1ccc(OCc2ccccc2)cc1)C(=O)O",
        // Asp(OtBu) whose ester alcohol is a serine of the next residue
        "N[C@@H](C)C(=O)N[C@@H](CC(=O)OC[C@H](NC(=O)C)C(=O)O)C(=O)NCC(=O)O",
        // the protecting group is a whole amino acid ester: Lys Nε carbamate to Ser
        "N[C@@H](C)C(=O)N[C@@H](CCCCNC(=O)OC[C@H](N)C(=O)O)C(=O)NCC(=O)O",
        // Gln/Asn side-chain Trt amides
        "N[C@@H](C)C(=O)N[C@@H](CCC(=O)NC(c1ccccc1)(c1ccccc1)c1ccccc1)C(=O)N[C@@H](CC(=O)NC(c1ccccc1)(c1ccccc1)c1ccccc1)C(=O)O",
        // Arg(Pbf)-like sulfonyl; His(Trt)
        "N[C@@H](C)C(=O)N[C@@H](CCCNC(=N)NS(=O)(=O)c1ccccc1)C(=O)N[C@@H](Cc1cn(C(c2ccccc2)(c2ccccc2)c2ccccc2)cn1)C(=O)O",
        // Lys side chain acylated by the next residue's backbone carbonyl (branch)
        "N[C@@H](C)C(=O)N[C@@H](CCCCNC(=O)[C@H](C)NC(=O)OC(C)(C)C)C(=O)O",
        // two Lys(Boc) whose Boc carbonyls are one urea between them
        "N[C@@H](C)C(=O)N[C@@H](CCCCNC(=O)NCCCC[C@H](NC(C)=O)C(=O)O)C(=O)NCC(=O)O",
        // cyclic head-to-tail with Lys(Boc)
        "O=C1CNC(=O)[C@H](CCCCNC(=O)OC(C)(C)C)NC(=O)[C@H](C)NC(=O)[C@H](Cc2ccccc2)N1",
        // backbone thioester
        "N[C@@H](C)C(=O)S[C@@H](C)C(=O)NCC(=O)O",
        // ester of the C terminus to the side chain of the same chain's Ser (lactone)
        "N[C@@H]1COC(=O)[C@H](C)NC(=O)CNC1=O",
    ];
    for s in cases {
        let d = Doc::from_smiles(s).unwrap_or_else(|e| panic!("{s}: {e}"));
        let want = r18_inchi(&d);
        if let Ok(h) = crate::helm_read::helm_of(&d) {
            let b = crate::helm_build::structure(&h, crate::monomers::global()).unwrap_or_else(|e| panic!("{s}: {h}: {e}"));
            assert_eq!(r18_inchi(&b), want, "{s}: Copy As HELM {h}");
            // Pasted back, saved and read again.
            if let Ok((p, _)) = crate::residue_lib::paste(&h, &Doc::default()) {
                assert_eq!(r18_inchi(&p), want, "{s}: pasted {h}");
                let back = Doc::parse(&p.cdxml(), "cdxml").unwrap();
                assert_eq!(r18_inchi(&back), want, "{s}: pasted {h}, cdxml");
                let back = Doc::from_cdx(&p.to_cdx().unwrap()).unwrap();
                assert_eq!(r18_inchi(&back), want, "{s}: pasted {h}, cdx");
            }
        }
        let mut e = Editor { doc: d.clone(), ..Default::default() };
        e.bio_contract();
        if e.error.is_none() {
            assert_eq!(r18_inchi(&e.doc), want, "{s}: contracted");
            let back = Doc::parse(&e.doc.cdxml(), "cdxml").unwrap();
            assert_eq!(r18_inchi(&back), want, "{s}: contracted, cdxml");
            let back = Doc::from_cdx(&e.doc.to_cdx().unwrap()).unwrap();
            assert_eq!(r18_inchi(&back), want, "{s}: contracted, cdx");
        }
    }
    crate::monomer_libs::reset_test_state();
}

/// Review of round 18: long chains with every other residue protected
/// (Lys(Boc), Asp(OtBu), Cys(Trt)) copy as HELM, and are offered and given
/// Contract Residues (the context menu's `helm_extra::contractable`),
/// quickly, as the same molecule. The reading built each piece's graph from
/// every bond of the drawing and perceived the stereo twice: a 200-mer took
/// 4.3 s to copy and 12.9 s to right-click (1.7 s and 5.0 s after round 18;
/// 3.15 s and 8.4 s by round 21, when the reading rebuilt every piece per
/// trial cut and Contract Residues read the chain twice; 0.72 s and 1.65 s
/// since R22-0, and more than 10 s under the R23 fuzz run; 0.15 s and
/// 0.42 s since R24-0, which shares the CIP digraphs of a drawing's
/// centres, remembers each residue's canonical SMILES and makes few large
/// allocations).
#[test]
fn review18_long_protected_chains_stay_quick() {
    crate::monomer_libs::reset_test_state();
    let prot = ["[CC(C)(C)OC(=O)NCCCC[C@H](N[*:1])C([*:2])=O]", "[CC(C)(C)OC(=O)C[C@H](N[*:1])C([*:2])=O]", "[C(SC[C@H](N[*:1])C([*:2])=O)(c1ccccc1)(c1ccccc1)c1ccccc1]"];
    for protected in [false, true] {
        for n in [10usize, 40, 120, 200] {
            let units: Vec<String> = (0..n).map(|k| if protected && k % 2 == 1 { prot[(k / 2) % 3].to_string() } else { ["A", "K", "D", "C"][k % 4].to_string() }).collect();
            let h0 = format!("PEPTIDE1{{{}}}$$$$V2.0", units.join("."));
            let d = crate::helm_build::structure(&h0, crate::monomers::global()).unwrap();
            let want = crate::inchi::inchi(&d).unwrap();
            let t = std::time::Instant::now();
            let h = crate::helm_read::helm_of(&d).unwrap_or_else(|e| panic!("n={n}: {e}"));
            let th = t.elapsed().as_secs_f32();
            let t = std::time::Instant::now();
            let all: Vec<usize> = (0..d.atoms.len()).collect();
            let ok = crate::helm_extra::contractable(&d, &all);
            let tc = t.elapsed().as_secs_f32();
            eprintln!("protected {protected} n={n}: Copy As HELM {th:.2} s, contractable {ok} {tc:.2} s");
            assert!(ok, "n={n}");
            let b = crate::helm_build::structure(&h, crate::monomers::global()).unwrap();
            assert_eq!(crate::inchi::inchi(&b).unwrap(), want, "n={n}");
            let mut e = Editor { doc: d.clone(), ..Default::default() };
            e.bio_contract();
            assert!(e.error.is_none(), "n={n}: {:?}", e.error);
            assert_eq!(r18_inchi(&e.doc), want, "n={n}");
            // (Alone, protected, R24-0: 0.03 / 0.10 / 0.15 s to copy and
            // 0.17 / 0.30 / 0.42 s for the menu at n = 40 / 120 / 200, from
            // 0.05 / 0.30 / 0.72 s and 1.2 / 1.6 / 1.65 s at R22-0; the
            // limits leave room for a loaded machine running the whole suite,
            // where every allocation of 16 KB or more is slow: in the fuzz
            // run's first minutes the menu took 0.74 / 1.56 / 2.21 s at
            // n = 10 / 40 / 120, from 1.8 / 3.3 / 22 s before R24-0 cut
            // those allocations.)
            assert!(th < 6., "n={n}: Copy As HELM {th:.2} s");
            assert!(tc < 4. + n as f32 * 0.05, "n={n}: contractable {tc:.2} s");
        }
    }
    crate::monomer_libs::reset_test_state();
}

/// Review of round 18: a random group (Boc, Fmoc, tBu, Trt, an acetyl, a
/// hydroxyl, a hydrogen, a chlorine, a phenyl, an amine…) drawn on a random
/// residue label (any of the 20, some D, at an end or inside, in a chain or
/// a head-to-tail ring, sometimes two groups or a group bonded to two
/// residues): whatever Copy As HELM gives builds the molecule Expand
/// Residues draws (InChI with stereo), CDXML and CDX reopen as that
/// molecule with the same HELM, and Expand then Contract keeps it
/// (`FUZZ_R18_REVIEW` rounds, default 60).
#[test]
fn review18_groups_on_residue_labels_keep_the_molecule() {
    let rounds: usize = std::env::var("FUZZ_R18_REVIEW").ok().and_then(|v| v.parse().ok()).unwrap_or(60);
    let mut r = Rng(0x5eed_1818);
    crate::monomer_libs::reset_test_state();
    let letters: Vec<char> = "ACDEFGHIKLMNPQRSTVWY".chars().collect();
    let groups = ["C", "Boc", "Fmoc", "tBu", "Bn", "Trt", "Ac", "OH", "H", "Cl", "CF3", "Ph", "OMe", "NH2", "Cbz", "Alloc", "N", "O", "S", "Me"];
    let (mut copied, mut contracted) = (0, 0);
    for round in 0..rounds {
        let n = 2 + r.below(6);
        let text: String = (0..n).map(|_| letters[r.below(letters.len())]).collect();
        let cyclic = n >= 3 && r.below(3) == 0;
        let mut d = if cyclic {
            let units: Vec<String> = text.chars().map(|c| c.to_string()).collect();
            let h = format!("PEPTIDE1{{{}}}$PEPTIDE1,PEPTIDE1,1:R1-{n}:R2$$$V2.0", units.join("."));
            match crate::residue_lib::paste(&h, &Doc::default()) {
                Ok((d, _)) => d,
                Err(_) => continue,
            }
        } else {
            let ds: Vec<usize> = (0..n).filter(|&k| !text[k..].starts_with('G') && r.below(4) == 0).collect();
            crate::tests_r18_1::typed_with(&text, &ds, r.below(n), groups[r.below(groups.len())])
        };
        let residues: Vec<usize> = (0..d.atoms.len()).filter(|&i| crate::biopoly::is_residue(&d, i)).collect();
        if residues.is_empty() {
            continue;
        }
        let extra = if cyclic { 1 + r.below(2) } else { r.below(2) };
        for _ in 0..extra {
            let i = residues[r.below(residues.len())];
            let g = groups[r.below(groups.len())];
            let p = d.atoms[i].p + vec2(r.f(-30., 30.), r.f(-30., 30.));
            let a = d.add(p, g);
            d.link(i, a, 1);
            // Sometimes the group is bonded to a second residue too.
            if r.below(8) == 0 {
                let j = residues[r.below(residues.len())];
                if j != i && ["C", "N", "O", "S"].contains(&g) {
                    d.link(j, a, 1);
                }
            }
        }
        let what = format!("round {round}: {text} cyclic {cyclic}: {}", d.atoms.iter().map(|a| a.e.as_str()).collect::<Vec<_>>().join(","));
        let res = std::panic::catch_unwind(|| {
            // R19-P: a group on a nitrogen with no hydrogen left replaces the
            // drawn H terminus there; with none to replace, every export,
            // Copy As HELM and Expand Residues refuse with one message (the
            // over-full nitrogen review-18 skipped is never written).
            if let Err(msg) = crate::residue_export::prepared(&d) {
                assert_eq!(crate::biopolymer::helm_text(&d).err(), Some(msg.clone()), "Copy As HELM");
                assert_eq!(crate::inchi::inchi(&d).err(), Some(msg), "InChI");
                return 0;
            }
            assert!(!r18_overfull(&d), "over full");
            let want = r18_inchi(&d);
            if let Ok(h) = crate::biopolymer::helm_text(&d) {
                let b = crate::helm_build::structure(&h, crate::monomers::global()).unwrap_or_else(|e| panic!("{h}: {e}"));
                assert_eq!(crate::inchi::inchi(&b).unwrap_or_default(), want, "Copy As HELM {h}");
                for (how, back) in [("cdxml", Doc::parse(&d.cdxml(), "cdxml").unwrap()), ("cdx", Doc::from_cdx(&d.to_cdx().unwrap()).unwrap())] {
                    assert_eq!(r18_inchi(&back), want, "{how}: {h}");
                    let got = crate::biopolymer::helm_text(&back).unwrap_or_else(|e| panic!("{how}: {h}: {e}"));
                    assert!(crate::inline_chain::same_helm(&got, &h), "{how}: {got} vs {h}");
                }
                1
            } else {
                0
            }
        });
        let one = res.unwrap_or_else(|_| panic!("{what}"));
        copied += one;
        if round % 3 == 0 {
            let mut e = Editor { doc: d.clone(), ..Default::default() };
            e.selection.atoms = (0..e.doc.atoms.len()).collect();
            e.bio_expand();
            if e.error.is_none() {
                let want = crate::inchi::inchi(&crate::labels::expanded(&e.doc)).unwrap_or_default();
                e.selection = Default::default();
                e.bio_contract();
                if e.error.is_none() {
                    contracted += 1;
                    assert_eq!(r18_inchi(&e.doc), want, "{what}: contracted");
                }
            }
        }
    }
    eprintln!("{copied} of {rounds} copied as HELM, {contracted} contracted");
    crate::monomer_libs::reset_test_state();
    assert!(rounds < 20 || copied * 2 > rounds);
}

/// Review of round 18: the files of protected chains, head-to-tail rings
/// with inline residues and cyclic strands, damaged at random (an attribute
/// dropped or changed, `Cyclic` and `BondOrdering` moved, a node or a bond
/// removed or doubled, bytes changed, the file cut short), read, copy as
/// HELM, save, expand and contract without a panic and quickly
/// (`FUZZ_R18_DAMAGE` rounds, default 150).
#[test]
fn review18_damaged_ring_and_protected_files_never_panic() {
    let rounds: usize = std::env::var("FUZZ_R18_DAMAGE").ok().and_then(|v| v.parse().ok()).unwrap_or(150);
    let mut r = Rng(0x5eed_18da);
    crate::monomer_libs::reset_test_state();
    let mut sources: Vec<Doc> = vec![];
    for h in [
        "PEPTIDE1{G.[CC(C)C[C@H](N(C)[*:1])C([*:2])=O].A.F.L}$PEPTIDE1,PEPTIDE1,1:R1-5:R2$$$V2.0",
        "PEPTIDE1{G.[CC(C)(C)OC(=O)NCCCC[C@H](N[*:1])C([*:2])=O].[dF].[C[C@H](N(C)[*:1])C([*:2])=O].L}$PEPTIDE1,PEPTIDE1,1:R1-5:R2$$$V2.0",
        "RNA1{R(A)P.R(C)P}$RNA1,RNA1,1:R1-6:R2$$$V2.0",
        "RNA1{[dR](A)P.[dR](C)P.[dR](G)P.[dR](T)P}$RNA1,RNA1,1:R1-12:R2$$$V2.0",
        "PEPTIDE1{[CC(C)(C)OC(=O)N[C@@H](C)C([*:2])=O].[CC(C)(C)OC(=O)NCCCC[C@H](N[*:1])C([*:2])=O].[dF].[C(SC[C@H](N[*:1])C([*:2])=O)(c1ccccc1)(c1ccccc1)c1ccccc1].[CC(C)(C)OC(=O)[C@H](C)N[*:1]]}$$$$V2.0",
    ] {
        sources.push(crate::residue_lib::paste(h, &Doc::default()).unwrap().0);
    }
    sources.push(crate::tests_r18_1::typed_with("FKLKA", &[1], 3, "Boc"));
    sources.push(crate::tests_r18_1::typed_with("ACA", &[], 1, "Trt"));
    let xmls: Vec<String> = sources.iter().map(|d| d.cdxml()).collect();
    let cdxs: Vec<Vec<u8>> = sources.iter().map(|d| d.to_cdx().unwrap()).collect();
    let attr = r18_attributes;
    let mut slowest = 0f32;
    for round in 0..rounds {
        let k = r.below(sources.len());
        let t = std::time::Instant::now();
        let what;
        let parsed = if r.below(3) > 0 {
            let mut x = xmls[k].clone();
            for _ in 0..1 + r.below(3) {
                let spans = attr(&x);
                if spans.is_empty() {
                    break;
                }
                let (a, b, name) = spans[r.below(spans.len())].clone();
                match r.below(9) {
                    0 => x.replace_range(a..b, ""),
                    1 => x.replace_range(a..b, &format!(" {name}=\"{}\"", ["", "0", "-1", "99999", "Cyclic", "1 2 3", "nan", "Monomer", "Peptide"][r.below(9)])),
                    2 => x = x.replacen("Connectivity=\"Cyclic\"", "", 1),
                    3 => x = x.replacen("BondOrdering=\"", "BondOrdering=\"7 ", 1),
                    4 => {
                        if let Some(p) = x.find("<b ") {
                            let e = p + x[p..].find("/>").unwrap_or(0) + 2;
                            let dup = x[p..e].to_string();
                            x.insert_str(p, &dup);
                        }
                    }
                    5 => {
                        let ns: Vec<usize> = x.match_indices("<n ").map(|m| m.0).collect();
                        if !ns.is_empty() {
                            let p = ns[r.below(ns.len())];
                            if let Some(e) = x[p..].find('>') {
                                x.insert_str(p + e, " Connectivity=\"Cyclic\" ResidueID=\"1\"");
                            }
                        }
                    }
                    6 => {
                        let cut = r.below(x.len());
                        x.truncate(x.floor_char_boundary(cut));
                    }
                    7 => x = x.replacen("ExternalConnectionType=\"Peptide\"", "ExternalConnectionType=\"Nucleotide\"", 1 + r.below(3)),
                    _ => x = x.replacen("NodeType=\"Monomer\"", "NodeType=\"Fragment\"", 1),
                }
            }
            what = format!("round {round}: cdxml {k}");
            Doc::parse(&x, "cdxml")
        } else {
            let mut c = cdxs[k].clone();
            for _ in 0..1 + r.below(6) {
                let at = r.below(c.len());
                match r.below(3) {
                    0 => c[at] = (r.next() & 0xff) as u8,
                    1 => c.truncate(at.max(8)),
                    _ => {
                        let b = (at + 1 + r.below(16)).min(c.len());
                        c.drain(at..b);
                    }
                }
            }
            what = format!("round {round}: cdx {k}");
            Doc::from_cdx(&c)
        };
        let res = std::panic::catch_unwind(|| {
            if let Ok(back) = parsed {
                let _ = crate::biopolymer::helm_text(&back);
                let again = back.cdxml();
                let _ = Doc::parse(&again, "cdxml");
                let _ = back.to_cdx().map(|c| Doc::from_cdx(&c));
                let mut e = Editor { doc: back, ..Default::default() };
                e.selection.atoms = (0..e.doc.atoms.len()).collect();
                e.bio_expand();
                e.selection = Default::default();
                e.bio_contract();
                let _ = e.doc.cdxml();
            }
        });
        assert!(res.is_ok(), "{what}: panicked");
        let took = t.elapsed().as_secs_f32();
        slowest = slowest.max(took);
        assert!(took < 15., "{what}: {took:.1} s");
    }
    eprintln!("slowest {slowest:.2} s");
    crate::monomer_libs::reset_test_state();
}

/// The (start, end, name) of every attribute ` name="…"` of `x`.
fn r18_attributes(x: &str) -> Vec<(usize, usize, String)> {
    let b = x.as_bytes();
    let mut out = vec![];
    let mut i = 0;
    while let Some(q) = x[i..].find("=\"") {
        let eq = i + q;
        let mut s = eq;
        while s > 0 && (b[s - 1].is_ascii_alphanumeric() || b[s - 1] == b'_') {
            s -= 1;
        }
        let Some(close) = x[eq + 2..].find('"') else { break };
        let end = eq + 2 + close + 1;
        if s > 0 && b[s - 1] == b' ' && s < eq {
            out.push((s - 1, end, x[s..eq].to_string()));
        }
        i = end;
    }
    out
}

/// Review of round 18: edge rings and strands (a two-residue ring with an
/// inline residue, a ring of inline residues only, a one-nucleotide ring, a
/// closure written backwards, a ring with a disulfide or a second
/// connection, a 5'-phosphate strand, a strand closing through a sugar, a
/// ring with a protected residue at the closure) paste, copy, save and read
/// back as the molecule the HELM builds, or are refused; never another one.
#[test]
fn review18_edge_rings_and_strands_keep_the_molecule() {
    crate::monomer_libs::reset_test_state();
    let nme = "[C[C@H](N(C)[*:1])C([*:2])=O]";
    let boc = "[CC(C)(C)OC(=O)NCCCC[C@H](N[*:1])C([*:2])=O]";
    let cases = vec![
        format!("PEPTIDE1{{{nme}.G}}$PEPTIDE1,PEPTIDE1,1:R1-2:R2$$$V2.0"),
        format!("PEPTIDE1{{{nme}.{boc}}}$PEPTIDE1,PEPTIDE1,1:R1-2:R2$$$V2.0"),
        format!("PEPTIDE1{{{nme}.{boc}.{nme}}}$PEPTIDE1,PEPTIDE1,1:R1-3:R2$$$V2.0"),
        format!("PEPTIDE1{{{boc}.A.F.G}}$PEPTIDE1,PEPTIDE1,4:R2-1:R1$$$V2.0"),
        format!("PEPTIDE1{{C.{nme}.C.A.G}}$PEPTIDE1,PEPTIDE1,1:R1-5:R2|PEPTIDE1,PEPTIDE1,1:R3-3:R3$$$V2.0"),
        format!("PEPTIDE1{{K.{nme}.E.A.G}}$PEPTIDE1,PEPTIDE1,1:R1-5:R2|PEPTIDE1,PEPTIDE1,1:R3-3:R3$$$V2.0"),
        format!("PEPTIDE1{{A.{nme}.G}}|PEPTIDE2{{G.{boc}.L}}$PEPTIDE1,PEPTIDE1,1:R1-3:R2|PEPTIDE2,PEPTIDE2,1:R1-3:R2$$$V2.0"),
        "RNA1{R(A)P}$RNA1,RNA1,1:R1-3:R2$$$V2.0".into(),
        "RNA1{R(A)P.R(C)P}$RNA1,RNA1,6:R2-1:R1$$$V2.0".into(),
        "RNA1{P.R(A)P.R(C)}$$$$V2.0".into(),
        "RNA1{P.[dR](A)P.[dR](C)P.[dR](G)}$$$$V2.0".into(),
        "RNA1{R(A)P.R(C)}$RNA1,RNA1,1:R1-5:R2$$$V2.0".into(),
        "RNA1{R(A)P.R(C)P.R(G)P}$RNA1,RNA1,1:R1-9:R2|RNA1,RNA1,2:R1-4:R3$$$V2.0".into(),
        "RNA1{R(A)P.R(C)P}|RNA2{R(G)P.R(U)P}$RNA1,RNA1,1:R1-6:R2|RNA2,RNA2,1:R1-6:R2$$$V2.0".into(),
        "RNA1{R(A)P.R(C)P}|PEPTIDE1{A.G.F}$RNA1,RNA1,1:R1-6:R2|PEPTIDE1,PEPTIDE1,1:R1-3:R2$$$V2.0".into(),
        "RNA1{R(A)sP.R(C)sP.R(G)sP}$RNA1,RNA1,1:R1-9:R2$$$V2.0".into(),
        "RNA1{[LR](A)P.[MOE](C)P.R(U)P}$RNA1,RNA1,1:R1-9:R2$$$V2.0".into(),
    ];
    for h in cases {
        let Ok(full) = crate::helm_build::structure(&h, crate::monomers::global()) else { continue };
        let want = crate::inchi::inchi(&full).unwrap();
        if let Ok(back) = crate::helm_read::helm_of(&full) {
            let b = crate::helm_build::structure(&back, crate::monomers::global()).unwrap_or_else(|e| panic!("{h}: {back}: {e}"));
            assert_eq!(crate::inchi::inchi(&b).unwrap(), want, "{h}: atoms copy as {back}");
        }
        let Ok((d, _)) = crate::residue_lib::paste(&h, &Doc::default()) else { continue };
        assert_eq!(r18_inchi(&d), want, "{h}: pasted");
        if let Ok(c) = crate::biopolymer::helm_text(&d) {
            let b = crate::helm_build::structure(&c, crate::monomers::global()).unwrap_or_else(|e| panic!("{h}: {c}: {e}"));
            assert_eq!(crate::inchi::inchi(&b).unwrap(), want, "{h}: pasted copies as {c}");
        }
        for (how, back) in [("cdxml", Doc::parse(&d.cdxml(), "cdxml").unwrap()), ("cdx", Doc::from_cdx(&d.to_cdx().unwrap()).unwrap())] {
            assert_eq!(r18_inchi(&back), want, "{h}: {how}");
            let again = back.cdxml();
            assert_eq!(r18_inchi(&Doc::parse(&again, "cdxml").unwrap()), want, "{h}: {how} saved again");
        }
        let mut e = Editor { doc: d.clone(), ..Default::default() };
        e.selection.atoms = (0..e.doc.atoms.len()).collect();
        e.bio_expand();
        if e.error.is_none() {
            e.selection = Default::default();
            e.bio_contract();
            if e.error.is_none() {
                assert_eq!(r18_inchi(&e.doc), want, "{h}: expanded and contracted");
            }
        }
    }
    crate::monomer_libs::reset_test_state();
}


/// Review of round 18: Show Terminal Groups is display only. A group drawn
/// on an end residue's label takes the side-chain point when the terminus
/// label is drawn (R18-1) and the backbone end when it is not, so hiding the
/// H of H-Lys(Boc)-Ala-Gly-OH moved the Boc from Nε to Nα, and hiding the OH
/// of H-Ala-Gly-Asp(OtBu)-OH made the tBu a ketone on the C terminus. Such
/// an end keeps its terminus label, hidden or shown, and the molecule and
/// its HELM stay the same either way.
#[test]
fn review18_hiding_termini_never_moves_a_drawn_group() {
    crate::monomer_libs::reset_test_state();
    let toggle = |d: &Doc| {
        let mut e = Editor { doc: d.clone(), ..Default::default() };
        e.bio_toggle(crate::biopoly::Setting::Termini);
        e.doc
    };
    for (text, on, g) in [("KAG", 0usize, "Boc"), ("AGD", 2, "tBu"), ("AGK", 2, "Boc"), ("DAG", 0, "tBu"), ("CAG", 0, "Trt"), ("SAG", 0, "Bn"), ("KAG", 1, "Fmoc"), ("IAG", 0, "C"), ("AGF", 2, "C")] {
        let what = format!("{text} {g}@{on}");
        // Drawn with the termini shown, then hidden and shown again.
        let d = crate::tests_r18_1::typed_with(text, &[], on, g);
        let want = r18_inchi(&d);
        let h = crate::biopolymer::helm_text(&d).unwrap_or_else(|e| panic!("{what}: {e}"));
        let hidden = toggle(&d);
        assert!(!hidden.display.bio.termini, "{what}");
        assert_eq!(r18_inchi(&hidden), want, "{what}: termini hidden");
        assert_eq!(crate::biopolymer::helm_text(&hidden).as_deref(), Ok(h.as_str()), "{what}: termini hidden");
        let shown = toggle(&hidden);
        assert_eq!(r18_inchi(&shown), want, "{what}: termini shown again");
        assert_eq!(crate::biopolymer::helm_text(&shown).as_deref(), Ok(h.as_str()), "{what}: termini shown again");
        // Drawn with the termini hidden, then shown.
        let mut bare = toggle(&crate::tests_r18_1::typed_with(text, &[], on, "H"));
        let c = crate::biopoly::chains(&bare)[0].clone();
        let r = c.residues[on];
        let gone: Vec<usize> = (0..bare.atoms.len()).filter(|&i| bare.atoms[i].e == "H" && bare.find(i, r).is_some() && Some(i) != c.n_term).collect();
        bare.remove(gone);
        let r = crate::biopoly::chains(&bare)[0].residues[on];
        let p = bare.atoms[r].p + vec2(0., 30.);
        let a = bare.add(p, g);
        bare.link(r, a, 1);
        let want = r18_inchi(&bare);
        let h = crate::biopolymer::helm_text(&bare);
        let shown = toggle(&bare);
        assert!(shown.display.bio.termini, "{what}");
        assert_eq!(r18_inchi(&shown), want, "{what}: drawn hidden, termini shown");
        assert_eq!(crate::biopolymer::helm_text(&shown), h, "{what}: drawn hidden, termini shown");
    }
    crate::monomer_libs::reset_test_state();
}

/// Review of round 18: a group drawn on a residue label next to an inline
/// residue (drawn as atoms) goes on the side chain, as it does next to a
/// library residue: the Boc on Lys in A-NMeAla-Lys-G and A-Lys-NMeAla-G,
/// and the tBu on Asp in A-Asp-NMeAla-G, went on Nα (the chain read from
/// the label had no residue on that side), so the same drawing beside a
/// library residue and beside an inline one were different molecules, and
/// Contract then Expand moved the group.
#[test]
fn review18_groups_beside_inline_residues_go_on_the_side_chain() {
    crate::monomer_libs::reset_test_state();
    let nme = crate::tests_verify18::NME_ALA;
    let (boc, otbu) = (crate::tests_verify18::LYS_BOC, crate::tests_verify18::ASP_OTBU);
    for (h, label, group, same) in [
        (format!("PEPTIDE1{{A.{nme}.K.G}}$$$$V2.0"), "Lys", "Boc", format!("PEPTIDE1{{A.{nme}.{boc}.G}}$$$$V2.0")),
        (format!("PEPTIDE1{{A.K.{nme}.G}}$$$$V2.0"), "Lys", "Boc", format!("PEPTIDE1{{A.{boc}.{nme}.G}}$$$$V2.0")),
        (format!("PEPTIDE1{{A.D.{nme}.G}}$$$$V2.0"), "Asp", "tBu", format!("PEPTIDE1{{A.{otbu}.{nme}.G}}$$$$V2.0")),
        (format!("PEPTIDE1{{{nme}.K.{nme}}}$$$$V2.0"), "Lys", "Boc", format!("PEPTIDE1{{{nme}.{boc}.{nme}}}$$$$V2.0")),
        (format!("PEPTIDE1{{G.{nme}.K.L}}$PEPTIDE1,PEPTIDE1,1:R1-4:R2$$$V2.0"), "Lys", "Boc", format!("PEPTIDE1{{G.{nme}.{boc}.L}}$PEPTIDE1,PEPTIDE1,1:R1-4:R2$$$V2.0")),
    ] {
        let (mut d, _) = crate::residue_lib::paste(&h, &Doc::default()).unwrap();
        let k = (0..d.atoms.len()).find(|&i| crate::biopoly::is_residue(&d, i) && d.atoms[i].e == label).unwrap();
        let p = d.atoms[k].p + vec2(0., 30.);
        let g = d.add(p, group);
        d.link(k, g, 1);
        let want = crate::inchi::inchi(&crate::helm_build::structure(&same, crate::monomers::global()).unwrap()).unwrap();
        let c = crate::biopolymer::helm_text(&d).unwrap_or_else(|e| panic!("{h}: {e}"));
        let b = crate::helm_build::structure(&c, crate::monomers::global()).unwrap();
        assert_eq!(crate::inchi::inchi(&b).unwrap(), want, "{h} + {group} on {label}: copies as {c}");
        assert_eq!(r18_inchi(&d), want, "{h} + {group} on {label}: expanded");
        for (how, back) in [("cdxml", Doc::parse(&d.cdxml(), "cdxml").unwrap()), ("cdx", Doc::from_cdx(&d.to_cdx().unwrap()).unwrap())] {
            assert_eq!(r18_inchi(&back), want, "{h}: {how}");
        }
        // Expanded and contracted, then expanded again: the same molecule.
        let mut e = Editor { doc: d.clone(), ..Default::default() };
        e.selection.atoms = (0..e.doc.atoms.len()).collect();
        e.bio_expand();
        assert!(e.error.is_none(), "{h}: {:?}", e.error);
        e.selection = Default::default();
        e.bio_contract();
        if e.error.is_none() {
            assert_eq!(r18_inchi(&e.doc), want, "{h}: contracted");
        }
    }
    crate::monomer_libs::reset_test_state();
}

/// Review of round 19 (R19-1): inline nodes with a structure inside, damaged
/// (points renumbered, duplicated or removed, `ConnectionOrder` garbage,
/// another structure, an empty or huge fragment, the private SMILES tag
/// hostile) read, save, expand and contract without a panic, quickly; and a
/// damaged node never makes a residue that is no inline residue a
/// document monomer under an inline SMILES (`FUZZ_R19_1_DAMAGE` rounds,
/// default 120).
#[test]
fn review19_damaged_inline_nodes_with_structure_never_panic() {
    crate::monomer_libs::reset_test_state();
    let d = crate::residue_lib::paste("PEPTIDE1{A.[C[C@H](N(C)[*:1])C([*:2])=O].G}$$$$V2.0", &Doc::default()).unwrap().0;
    let sources = [d.cdxml(), crate::inline_node::with_document_form(true, || d.cdxml())];
    let rounds: usize = std::env::var("FUZZ_R19_1_DAMAGE").ok().and_then(|v| v.parse().ok()).unwrap_or(120);
    let mut r = Rng(0x19_01);
    let huge: String = (0..600).map(|k| format!(r#"<n id="{}" p="{k} 0"/>"#, 90_000 + k)).collect();
    for round in 0..rounds {
        let xml = &sources[r.below(2)];
        let mut x = xml.clone();
        for _ in 0..1 + r.below(3) {
            match r.below(10) {
                0 => x = x.replacen("ExternalConnectionNum=\"1\"", "ExternalConnectionNum=\"2\"", 1 + r.below(3)),
                1 => x = x.replacen("ExternalConnectionNum=\"2\"", &format!("ExternalConnectionNum=\"{}\"", r.below(300)), 1 + r.below(3)),
                2 => {
                    if let Some(k) = x.find("ConnectionOrder=\"") {
                        let end = k + 17 + x[k + 17..].find('"').unwrap();
                        let junk = ["", "0", "x y z", "999999 1", "1 1 1 1 1 1"][r.below(5)];
                        x.replace_range(k + 17..end, junk);
                    }
                }
                3 => x = x.replacen("NodeType=\"ExternalConnectionPoint\"", "", 1 + r.below(4)),
                4 => x = x.replacen("Element=\"7\"", "Element=\"16\"", 1 + r.below(3)),
                5 => {
                    // The inline node's fragment emptied or swollen.
                    if let Some(k) = x.rfind("<fragment id=") {
                        let at = k + x[k..].find('>').unwrap() + 1;
                        if r.below(2) == 0 {
                            let end = at + x[at..].find("</fragment>").unwrap();
                            x.replace_range(at..end, "");
                        } else {
                            x.insert_str(at, &huge);
                        }
                    }
                }
                6 => x = x.replace(crate::inline_node::SMILES_TAG, ["monomerSymbol", "Bogus", crate::inline_node::SMILES_TAG][r.below(3)]),
                7 => x = x.replacen("[*:1]", ["", "[*:3]", "[*:1][*:1]", "(((", "[*:2]"][r.below(5)], 1 + r.below(2)),
                8 => x = x.replacen("<b id=", "<b B=\"1\" E=\"1\" id=", 1 + r.below(5)),
                _ => x = x.replacen("Display=\"WedgedHashBegin\"", "Display=\"WedgeBegin\"", 3),
            }
        }
        let t = std::time::Instant::now();
        let res = std::panic::catch_unwind(|| {
            if let Ok(back) = Doc::parse(&x, "cdxml") {
                let _ = crate::biopolymer::helm_text(&back);
                // An inline SMILES is never carried as a document monomer.
                assert!(back.monomers.iter().all(|m| !m.symbol.contains("[*:")), "carried an inline SMILES");
                let again = back.cdxml();
                let _ = Doc::parse(&again, "cdxml").unwrap();
                let _ = back.to_cdx().map(|c| Doc::from_cdx(&c));
                let mut e = Editor { doc: back, ..Default::default() };
                e.selection.atoms = (0..e.doc.atoms.len()).collect();
                e.bio_expand();
                e.selection.atoms = (0..e.doc.atoms.len()).collect();
                e.bio_contract();
            }
        });
        assert!(res.is_ok(), "round {round}: panicked");
        assert!(t.elapsed().as_secs() < 15, "round {round}: {:?}", t.elapsed());
        crate::monomer_libs::reset_test_state();
    }
}

/// Review of round 19 (R19-1): random chains of library, D, N-methyl and
/// protected inline residues (rings too), written in both node forms
/// (inline SMILES with a structure, and the document-monomer fallback):
/// every inline node holds its structure, the atoms the nodes hold add up
/// to the formula, and CDXML and CDX read back, in a fresh session, as the
/// same Copy As HELM and formula (`FUZZ_R19_1` rounds, default 40).
#[test]
fn review19_inline_nodes_hold_their_structure_in_both_forms() {
    use crate::tests_verify18::{ASP_OTBU, CYS_TRT, GLU_OBN, LYS_BOC, LYS_FMOC, NME_ALA, NME_LEU};
    let rounds: usize = std::env::var("FUZZ_R19_1").ok().and_then(|v| v.parse().ok()).unwrap_or(40);
    let pool = ["A", "G", "F", "L", "K", "[dA]", "P", "S", "[Aib]", LYS_BOC, LYS_FMOC, ASP_OTBU, GLU_OBN, CYS_TRT, NME_ALA, NME_LEU];
    let mut r = Rng(0x19_1a);
    let mut problems = vec![];
    let mut written = 0;
    for round in 0..rounds {
        let len = 3 + r.below(5);
        let units: Vec<&str> = (0..len).map(|_| pool[r.below(pool.len())]).collect();
        let h = if r.below(3) == 0 { format!("PEPTIDE1{{{}}}$PEPTIDE1,PEPTIDE1,1:R1-{len}:R2$$$V2.0", units.join(".")) } else { format!("PEPTIDE1{{{}}}$$$$V2.0", units.join(".")) };
        crate::monomer_libs::reset_test_state();
        let Ok((d, _)) = crate::residue_lib::paste(&h, &Doc::default()) else { continue };
        let Ok(want) = crate::biopolymer::helm_text(&d) else { continue };
        let f = crate::tests_r7_3::hill(&crate::tests_r7_3::elements(&crate::labels::expanded(&d)));
        for document in [false, true] {
            let (xml, cdx) = crate::inline_node::with_document_form(document, || (d.cdxml(), d.to_cdx().unwrap()));
            let doc = roxmltree::Document::parse(&xml).unwrap();
            let inline = doc.descendants().filter(|n| crate::monomer_form::is_monomer_node(*n) && crate::inline_node::declared(*n).is_some()).count();
            if inline == 0 {
                continue;
            }
            written += 1;
            if doc.descendants().any(|n| crate::monomer_form::is_monomer_node(n) && !n.children().any(|c| c.has_tag_name("fragment"))) {
                problems.push(format!("{round} {document}: {h}: a monomer node without structure"));
            }
            if crate::tests_r19_1::engine_formula(&xml).as_deref() != Some(f.as_str()) {
                problems.push(format!("{round} {document}: {h}: nodes hold {:?}, drawing {f}", crate::tests_r19_1::engine_formula(&xml)));
            }
            crate::monomer_libs::reset_test_state();
            for (ext, back) in [("cdxml", Doc::parse(&xml, "cdxml")), ("cdx", Doc::from_cdx(&cdx))] {
                match back {
                    Ok(b) => {
                        let got = crate::biopolymer::helm_text(&b).unwrap_or_else(|e| format!("ERR {e}"));
                        let bf = crate::tests_r7_3::hill(&crate::tests_r7_3::elements(&crate::labels::expanded(&b)));
                        if got != want || bf != f || !b.monomers.is_empty() {
                            problems.push(format!("{round} {document} {ext}: {h}: {got} {bf} vs {want} {f}"));
                        }
                    }
                    Err(e) => problems.push(format!("{round} {document} {ext}: {h}: {e}")),
                }
            }
        }
    }
    crate::monomer_libs::reset_test_state();
    assert!(problems.is_empty(), "{}", problems.join("\n"));
    assert!(written > 0 || rounds == 0);
}

/// Review of R19-P: random peptides (typed, some residues D, sometimes a
/// head-to-tail ring) and strands with random groups on random residues
/// (often on an end residue whose H terminus is drawn, on Pro or Ile, or
/// twice on one residue): either every export refuses with Copy As HELM's
/// and Expand Residues' message, or Copy As InChI, SMILES, MOL V2000/V3000
/// and CML are the molecule Expand Residues draws, stereo included, and so
/// is what Copy As HELM builds (`FUZZ_R19_P` rounds, default 40).
#[test]
fn review19_exports_are_the_expanded_molecule() {
    let rounds: usize = std::env::var("FUZZ_R19_P").ok().and_then(|v| v.parse().ok()).unwrap_or(40);
    let mut r = Rng(0x5eed_190f);
    crate::monomer_libs::reset_test_state();
    let letters: Vec<char> = "ACDEFGIKLMNPQRSTVWYPPII".chars().collect();
    let groups = ["C", "Boc", "Fmoc", "tBu", "Ac", "OH", "Cl", "Ph", "OMe", "Cbz", "Me", "Bn"];
    let strands = ["RNA1{R(A)P.R(U)P.R(G)}$$$$V2.0", "RNA1{[dR](A)P.[dR](C)P.[dR](T)}$$$$V2.0", "RNA1{R(C)P.R(G)}$$$$V2.0"];
    let (mut refused, mut compared, mut helm) = (0, 0, 0);
    for round in 0..rounds {
        let mut d = match r.below(6) {
            0 => crate::residue_lib::paste(strands[r.below(strands.len())], &Doc::default()).unwrap().0,
            1 => {
                let n = 3 + r.below(3);
                let units: Vec<String> = (0..n).map(|_| letters[r.below(letters.len())].to_string()).collect();
                let h = format!("PEPTIDE1{{{}}}$PEPTIDE1,PEPTIDE1,1:R1-{n}:R2$$$V2.0", units.join("."));
                match crate::residue_lib::paste(&h, &Doc::default()) {
                    Ok((d, _)) => d,
                    Err(_) => continue,
                }
            }
            _ => {
                let n = 2 + r.below(4);
                let text: String = (0..n).map(|_| letters[r.below(letters.len())]).collect();
                let ds: Vec<usize> = (0..n).filter(|&k| !text[k..].starts_with('G') && r.below(3) == 0).collect();
                // Often on the first residue, next to its drawn H terminus.
                let on = if r.below(2) == 0 { 0 } else { r.below(n) };
                crate::tests_r18_1::typed_with(&text, &ds, on, groups[r.below(groups.len())])
            }
        };
        let residues: Vec<usize> = (0..d.atoms.len()).filter(|&i| crate::biopoly::is_residue(&d, i)).collect();
        if residues.is_empty() {
            continue;
        }
        for _ in 0..r.below(3) {
            let i = if r.below(2) == 0 { residues[0] } else { residues[r.below(residues.len())] };
            let p = d.atoms[i].p + vec2(r.f(-30., 30.), r.f(-30., 30.));
            let a = d.add(p, groups[r.below(groups.len())]);
            d.link(i, a, 1);
        }
        let what = format!("round {round}: {}", d.atoms.iter().map(|a| a.e.as_str()).collect::<Vec<_>>().join(","));
        if let Err(msg) = crate::residue_export::prepared(&d) {
            refused += 1;
            let e = Editor { doc: d.clone(), ..Default::default() };
            for c in [Cmd::CopyHelm, Cmd::CopySmiles, Cmd::CopyInchi, Cmd::CopyMolfile, Cmd::CopyMolV3000] {
                assert_eq!(e.copy_as_text(c).err().as_deref(), Some(msg.as_str()), "{what}: {c:?}");
            }
            assert_eq!(crate::tests_r19_p::expanded_by_command(&d).err().as_deref(), Some(msg.as_str()), "{what}: Expand");
            continue;
        }
        // Expand Residues may refuse a drawing it cannot expand (a group on
        // a residue it reads as no backbone): nothing to compare.
        let Ok(x) = crate::tests_r19_p::expanded_by_command(&d) else { continue };
        let want = crate::inchi::inchi(&x).unwrap_or_else(|e| panic!("{what}: {e}"));
        let v = x.valences();
        assert!(
            !x.atoms.iter().enumerate().any(|(i, a)| a.q == 0 && v[i] > match a.e.as_str() { "C" => 4, "N" => 3, "O" => 2, "P" => 5, _ => 99 }),
            "{what}: Expand Residues wrote an over-full atom"
        );
        compared += 1;
        for (how, got) in crate::tests_r19_p::exports(&d) {
            assert_eq!(got.unwrap_or_else(|e| panic!("{what}: {how}: {e}")), want, "{what}: {how}");
        }
        let e = Editor { doc: d.clone(), ..Default::default() };
        if let Ok(h) = e.copy_as_text(Cmd::CopyHelm) {
            helm += 1;
            let b = crate::helm_build::structure(&h, crate::monomers::global()).unwrap_or_else(|e| panic!("{what}: {h}: {e}"));
            assert_eq!(crate::inchi::inchi(&b).unwrap_or_default(), want, "{what}: Copy As HELM {h}");
        }
    }
    eprintln!("{rounds} rounds: {refused} refused, {compared} compared, {helm} copied as HELM");
    crate::monomer_libs::reset_test_state();
    assert!(rounds < 20 || compared * 2 > rounds);
}

/// Adversarial review of round 19: inline residues of many kinds (E/Z side
/// chains, ring centres, two centres, charges, isotopes, a third point,
/// residues with no centre) round-trip through CDXML and CDX in both node
/// forms as the same Copy As HELM, formula and atom count (never
/// duplicated), and every inline node holds its structure.
#[test]
fn review19b_inline_residue_kinds_round_trip() {
    let kinds = [
        "[*:1]N[C@@H](C/C=C/C)C([*:2])=O",
        "[*:1]N[C@@H](C/C=C\\C)C([*:2])=O",
        "[*:1]N1C[C@H](O)C[C@H]1C([*:2])=O",
        "[*:1]N1C[C@@H](F)C[C@H]1C([*:2])=O",
        "[*:1]N[C@@H]([C@@H](C)CC)C([*:2])=O",
        "[*:1]N[C@@H]([C@H](C)CC)C([*:2])=O",
        "[*:1]N[C@@H](CCCC[N+](C)(C)C)C([*:2])=O",
        "[*:1]N[C@@H](Cc1ccc(cc1)[N+](=O)[O-])C([*:2])=O",
        "[*:1]N[C@@H](C([2H])([2H])[2H])C([*:2])=O",
        "[*:1]NC(CC)(CC)C([*:2])=O",
        "[*:1]N(CC=C)CC([*:2])=O",
        "[*:1]N[C@H](C(C)(C)C)C([*:2])=O",
        "[*:1]N[C@@H](CSSC(C)(C)C)C([*:2])=O",
        // Ring cis/trans without CIP centres (R20-S: the inline SMILES lost
        // it before).
        "[*:1]N[C@@H](C[C@@H]1CC[C@H](O)CC1)C([*:2])=O",
        "[*:1]NCCOCCOCC([*:2])=O",
        "[*:1]N[C@@H](CO[Si](C)(C)C(C)(C)C)C([*:2])=O",
    ];
    let mut problems = vec![];
    for (k, s) in kinds.iter().enumerate() {
        for h in [format!("PEPTIDE1{{A.[{s}].G}}$$$$V2.0"), format!("PEPTIDE1{{[{s}].F.[{s}]}}$$$$V2.0"), format!("PEPTIDE1{{A.[{s}].L.G}}$PEPTIDE1,PEPTIDE1,1:R1-4:R2$$$V2.0")] {
            crate::monomer_libs::reset_test_state();
            let Ok((d, _)) = crate::residue_lib::paste(&h, &Doc::default()) else {
                problems.push(format!("{k}: paste {h}"));
                continue;
            };
            // A PEG-like residue at a chain end copies as HELM since R20-S.
            let want = crate::biopolymer::helm_text(&d).unwrap_or_else(|e| panic!("{h}: {e}"));
            let x0 = crate::labels::expanded(&d);
            let f = crate::tests_r7_3::hill(&crate::tests_r7_3::elements(&x0));
            let want_inchi = crate::inchi::inchi(&x0).unwrap_or_default();
            for document in [false, true] {
                let (xml, cdx) = crate::inline_node::with_document_form(document, || (d.cdxml(), d.to_cdx().unwrap()));
                let doc = roxmltree::Document::parse(&xml).unwrap();
                let inline = doc.descendants().filter(|n| crate::monomer_form::is_monomer_node(*n) && crate::inline_node::declared(*n).is_some()).count();
                if inline == 0 {
                    // Written in the text-label form: the formula must still hold.
                    let back = Doc::parse(&xml, "cdxml").unwrap();
                    let bf = crate::tests_r7_3::hill(&crate::tests_r7_3::elements(&crate::labels::expanded(&back)));
                    if bf != f {
                        problems.push(format!("{k} {document}: text form {h}: {bf} vs {f}"));
                    }
                    continue;
                }
                if crate::tests_r19_1::engine_formula(&xml).as_deref() != Some(f.as_str()) {
                    problems.push(format!("{k} {document}: {h}: nodes hold {:?}, drawing {f}", crate::tests_r19_1::engine_formula(&xml)));
                }
                crate::monomer_libs::reset_test_state();
                for (ext, back) in [("cdxml", Doc::parse(&xml, "cdxml")), ("cdx", Doc::from_cdx(&cdx))] {
                    match back {
                        Ok(b) => {
                            let got = crate::biopolymer::helm_text(&b).unwrap_or_else(|e| format!("ERR {e}"));
                            let xb = crate::labels::expanded(&b);
                            let bf = crate::tests_r7_3::hill(&crate::tests_r7_3::elements(&xb));
                            let bi = crate::inchi::inchi(&xb).unwrap_or_default();
                            if got != want || bf != f || xb.atoms.len() != x0.atoms.len() || bi != want_inchi || !b.monomers.is_empty() {
                                problems.push(format!("{k} {document} {ext}: {h}: {got} {bf} {} {bi} vs {want} {f} {} {want_inchi}", xb.atoms.len(), x0.atoms.len()));
                            }
                        }
                        Err(e) => problems.push(format!("{k} {document} {ext}: {h}: {e}")),
                    }
                }
            }
        }
    }
    crate::monomer_libs::reset_test_state();
    assert!(problems.is_empty(), "{}", problems.join("\n"));
}

/// Adversarial review of round 19: a long chain with many inline residues
/// writes and reads (CDXML and CDX) in reasonable time.
#[test]
fn review19b_long_inline_chains_are_quick() {
    crate::monomer_libs::reset_test_state();
    let units: Vec<&str> = (0..80).map(|k| if k % 2 == 0 { "[C[C@H](N(C)[*:1])C([*:2])=O]" } else if k % 3 == 0 { "[[*:1]N[C@@H](CCCCNC(=O)OC(C)(C)C)C([*:2])=O]" } else { "A" }).collect();
    let h = format!("PEPTIDE1{{{}}}$$$$V2.0", units.join("."));
    let (d, _) = crate::residue_lib::paste(&h, &Doc::default()).unwrap();
    let want = crate::biopolymer::helm_text(&d).unwrap();
    let t = std::time::Instant::now();
    let xml = d.cdxml();
    let cdx = d.to_cdx().unwrap();
    let w = t.elapsed();
    crate::monomer_libs::reset_test_state();
    let t = std::time::Instant::now();
    let b = Doc::parse(&xml, "cdxml").unwrap();
    let c = Doc::from_cdx(&cdx).unwrap();
    let r = t.elapsed();
    eprintln!("write {w:?} read {r:?}");
    assert_eq!(crate::biopolymer::helm_text(&b).unwrap(), want);
    assert_eq!(crate::biopolymer::helm_text(&c).unwrap(), want);
    assert!(w.as_secs() < 20 && r.as_secs() < 20, "write {w:?} read {r:?}");
}

/// Adversarial review of round 19 (verify-19 fix 6): turning over the
/// wedges of a centre Clean Up inverted never makes a drawing that the
/// layout alone kept right wrong (pseudo-asymmetric and meso centres,
/// whose descriptors depend on each other, included), on random stereo
/// molecules randomly displaced, whole or with a random selection.
#[test]
fn review19b_cleanup_keeps_configuration() {
    let smiles = [
        "C[C@H](N)C(=O)O",
        "C[C@@H]1CC[C@H](C)CC1",
        "OC(=O)[C@H](O)[C@@H](O)C(O)=O",
        "OC(=O)[C@H](O)[C@H](O)C(O)=O",
        "C[C@H](O)[C@@H](O)[C@H](C)O",
        "C[C@H](O)[C@H](O)[C@H](C)O",
        "OC[C@H](O)[C@@H](O)[C@H](O)CO",
        "C[C@H]1C(=O)N[C@@H](C)C(=O)N1",
        "C[C@@H]1C(=O)NCC(=O)N1",
        "C[C@H]1CCCC[C@@H]1O",
        "O[C@H]1[C@H](O)[C@@H](O)[C@H](O)[C@@H](O)[C@@H]1O",
        "C[C@@H]1C[C@H]2CC[C@@H]1C2",
        "C/C=C/[C@H](C)O",
        "CC(C)(C)[C@@H](N)C(=O)O",
        "F[C@](Cl)(Br)I",
        "C1C[C@H]2CC[C@@H]1O2",
        "N[C@@H](Cc1ccccc1)C(=O)N[C@@H](C)C(=O)O",
        "C[C@@H]1O[C@H](CO)[C@@H](O)[C@H](O)[C@H]1O",
    ];
    let mut r = Rng(0x19_c1);
    let mut problems = vec![];
    let mut tried = 0;
    for s in smiles {
        let d0 = Doc::from_smiles(s).unwrap();
        let want = crate::inchi::inchi(&d0).unwrap();
        for round in 0..60 {
            let mut d = d0.clone();
            for a in d.atoms.iter_mut() {
                if r.below(3) == 0 {
                    a.p += vec2(r.f(-20., 20.), r.f(-20., 20.));
                }
            }
            if crate::inchi::inchi(&d).unwrap_or_default() != want {
                // The displacement itself changed the drawing's meaning.
                continue;
            }
            tried += 1;
            let sel: Vec<usize> = if r.below(2) == 0 { vec![] } else { (0..d.atoms.len()).filter(|_| r.below(2) == 0).collect() };
            let mut layout_only = d.clone();
            let _ = d.cleanup(&sel);
            let _ = layout_only.cleanup_layout(&sel);
            let got = crate::inchi::inchi(&d).unwrap_or_default();
            if got != want && crate::inchi::inchi(&layout_only).unwrap_or_default() == want {
                problems.push(format!("{s} round {round} sel {}: {got} vs {want}", sel.len()));
            }
        }
    }
    assert!(tried > 300);
    assert!(problems.is_empty(), "{}", problems.join("\n"));
}

/// Adversarial review of round 19 (verify-19 fix 2): InChI stereo of
/// molecules with terminal twins next to real centres; written to
/// `REVIEW19_INCHI` (a folder) for the ChemScript oracle when set.
#[test]
fn review19b_inchi_terminal_twins() {
    let cases = [
        ("val", "CC(C)[C@H](N)C(=O)O"),
        ("tleu", "CC(C)(C)[C@@H](N)C(=O)O"),
        ("dmch", "C[C@@H]1CC[C@H](C)CC1"),
        ("tart", "OC(=O)[C@H](O)[C@@H](O)C(O)=O"),
        ("sulfox", "C[S@](=O)c1ccccc1"),
        ("phos", "CC[P@](C)(=O)OC"),
        ("chrys", "CC1(C)[C@H](C=C(C)C)[C@@H]1C(=O)O"),
        ("quat", "C[N+](C)(C)[C@@H](C)C(=O)[O-]"),
        ("cf3", "FC(F)(F)[C@H](O)c1ccccc1"),
        ("tbuoh", "CC(C)(C)O[C@@H](C)C(=O)O"),
        ("diiso", "CC(C)[C@H](C(C)C)[C@@H](C)O"),
        ("mesodimethyl", "C[C@H]1CC[C@@H](C)O1"),
        ("gem", "CC1(C)C[C@@H](O)CC(C)(C)C1"),
        ("nitro", "C[C@H]([N+](=O)[O-])c1ccccc1"),
        ("sulfone", "C[C@H](S(=O)(=O)C)c1ccccc1"),
        ("deut", "[2H]C([2H])([2H])[C@H](O)CC"),
        ("deut2", "[2H][C@H](C)O"),
        ("cf3cf3", "FC(F)(F)C(O)(C(F)(F)F)[C@@H](C)N"),
        ("tbu4", "CC(C)(C)OC(=O)C[C@H](NC(=O)OC(C)(C)C)C(=O)OC(C)(C)C"),
        ("ipr2n", "CC(C)N(C(C)C)C[C@H](C)O"),
    ];
    let dir = std::env::var("REVIEW19_INCHI").ok();
    let mut tsv = String::new();
    for (name, s) in cases {
        let d = Doc::from_smiles(s).unwrap();
        let i = crate::inchi::inchi(&d).unwrap_or_else(|e| panic!("{name}: {e}"));
        // A stereocentre written with `?` would be a false undefined centre.
        assert!(!i.contains('?'), "{name}: {i}");
        if let Some(dir) = &dir {
            std::fs::write(format!("{dir}/{name}.smi"), s).unwrap();
            tsv += &format!("{name}\t{i}\tsmi\n");
        }
    }
    if let Some(dir) = &dir {
        std::fs::write(format!("{dir}/want.tsv"), tsv).unwrap();
    }
}

/// Over-full atoms (by bond orders, connection points counted as single
/// bonds) in the inner fragments of `xml`'s nodes.
fn review19b_overfull_inner(xml: &str) -> Vec<String> {
    let doc = roxmltree::Document::parse(xml).unwrap();
    let mut out = vec![];
    for f in doc.descendants().filter(|n| n.has_tag_name("fragment") && n.parent().is_some_and(|p| p.has_tag_name("n"))) {
        let owner = crate::monomer_form::label_text(f.parent().unwrap());
        for a in f.children().filter(|c| c.has_tag_name("n") && c.attribute("NodeType").is_none()) {
            let id = a.attribute("id").unwrap_or("");
            let el = a.attribute("Element").unwrap_or("6");
            let q: i32 = a.attribute("Charge").and_then(|v| v.parse().ok()).unwrap_or(0);
            let v: i32 = f
                .children()
                .filter(|b| b.has_tag_name("b") && (b.attribute("B") == Some(id) || b.attribute("E") == Some(id)))
                .map(|b| b.attribute("Order").and_then(|o| o.parse::<f32>().ok()).unwrap_or(1.) as i32)
                .sum();
            let max = match el { "6" => 4, "7" => 3, "8" => 2, _ => 99 };
            if q == 0 && v > max {
                out.push(format!("{owner}: element {el} with {v} bonds"));
            }
        }
    }
    out
}

/// Adversarial review of R19-P: a group on a residue whose nitrogen has no
/// H left is written by CDXML and CDX (the label nodes' inner fragments)
/// without an over-full atom, as every other export.
#[test]
fn review19b_label_fragments_never_overfull() {
    crate::monomer_libs::reset_test_state();
    let mut problems = vec![];
    for (text, on, group) in [("PAG", 0, "Boc"), ("PAG", 0, "Fmoc"), ("PAG", 0, "Ac"), ("PAG", 0, "Me"), ("PAG", 0, "Bn"), ("IAG", 0, "Me"), ("IAG", 0, "Ac"), ("APG", 1, "Boc"), ("AGP", 2, "Ac"), ("PGF", 0, "Cbz")] {
        let mut d = crate::tests_r18_1::typed_with(text, &[], on, group);
        if text == "IAG" {
            // Two groups on Ile's nitrogen.
            let r = crate::biopoly::chains(&d)[0].residues[0];
            let g = d.add(d.atoms[r].p + vec2(30., 30.), "Me");
            d.link(r, g, 1);
        }
        // A drawing every export refuses is saved as drawn.
        let Ok(p) = crate::residue_export::prepared(&d) else { continue };
        let want = crate::inchi::inchi(&crate::labels::expanded(&p)).unwrap();
        let xml = d.cdxml();
        let bad = review19b_overfull_inner(&xml);
        if !bad.is_empty() {
            problems.push(format!("{text} {group} on {on}: {}", bad.join("; ")));
        }
        crate::monomer_libs::reset_test_state();
        for (ext, back) in [("cdxml", Doc::parse(&xml, "cdxml")), ("cdx", Doc::from_cdx(&d.to_cdx().unwrap()))] {
            let got = back.map_err(|e| e.to_string()).and_then(|b| crate::inchi::inchi(&b));
            if got.as_deref() != Ok(want.as_str()) {
                problems.push(format!("{text} {group} on {on} {ext}: {got:?} vs {want}"));
            }
        }
    }
    // A carbon on the 5' nucleotide whose H terminus is drawn (its 5'
    // oxygen was written with three bonds).
    for h in ["RNA1{R(A)[sP].R(U)P.R(G)}$$$$V2.0", "RNA1{[dR](A)P.[dR](C)P.[dR](G)}$$$$V2.0"] {
        crate::monomer_libs::reset_test_state();
        let (mut d, _) = crate::residue_lib::paste(h, &Doc::default()).unwrap();
        let first = crate::biopoly::chains(&d)[0].residues[0];
        let c = d.add(d.atoms[first].p + vec2(0., 40.), "C");
        d.link(first, c, 1);
        let p = crate::residue_export::prepared(&d).unwrap();
        assert!(p.atoms.len() < d.atoms.len(), "{h}: no H terminus replaced");
        let want = crate::inchi::inchi(&crate::labels::expanded(&p)).unwrap();
        let xml = d.cdxml();
        let bad = review19b_overfull_inner(&xml);
        if !bad.is_empty() {
            problems.push(format!("{h} C on 5': {}", bad.join("; ")));
        }
        let got = Doc::parse(&xml, "cdxml").map_err(|e| e.to_string()).and_then(|b| crate::inchi::inchi(&b));
        if got.as_deref() != Ok(want.as_str()) {
            problems.push(format!("{h} C on 5': {got:?} vs {want}"));
        }
    }
    crate::monomer_libs::reset_test_state();
    assert!(problems.is_empty(), "{}", problems.join("\n"));
}


/// Adversarial review of round 19 (verify-19 fix 1): Copy As SMILES of a
/// wedged drawing is the drawing, stereo included (explicit H, charges,
/// isotopes, aromatic rings, E/Z next to a centre, two components, a
/// steroid), read back as the same InChI.
#[test]
fn review19b_wedged_smiles_are_the_drawing() {
    let cases = [
        "C[C@H](N)C(=O)O",
        "[H][C@@](C)(N)C(=O)O",
        "C[C@H]([NH3+])C(=O)[O-]",
        "[2H][C@@](C)(O)CC",
        "C[C@H](O)c1ccccc1",
        "C/C=C/[C@@H](C)O",
        "C[C@H](O)CC.Cl[C@@H](F)Br",
        "O[C@H]1[C@H](O)[C@@H](O)[C@H](O)[C@@H](O)[C@@H]1O",
        "C[C@@H]1CC[C@H](C)CC1",
        "C[C@]12CC[C@H]3[C@@H](CC[C@@H]4CC(=O)CC[C@]34C)[C@@H]1CC[C@@H]2O",
        "N[C@@H](CS)C(=O)N[C@@H](CO)C(=O)O",
    ];
    let no_cip = ["O[C@H]1[C@H](O)[C@@H](O)[C@H](O)[C@@H](O)[C@@H]1O", "C[C@@H]1CC[C@H](C)CC1"];
    let mut problems = vec![];
    for s in cases {
        let d = Doc::from_smiles(s).unwrap();
        assert!(d.bonds.iter().any(|b| matches!(b.2, 4 | 5)), "{s}: no wedge drawn");
        let want = crate::inchi::inchi(&d).unwrap();
        match d.smiles() {
            Ok(out) => {
                let got = Doc::from_smiles(&out).map_err(|e| e.to_string()).and_then(|b| crate::inchi::inchi(&b));
                if got.as_deref() != Ok(want.as_str()) {
                    problems.push(format!("{s}: {out} -> {got:?} vs {want}"));
                }
            }
            // Centres with no R/S (ring cis/trans) are written since R20-S.
            Err(e) => problems.push(format!("{s}: {e}{}", if no_cip.contains(&s) { " (no CIP centre)" } else { "" })),
        }
    }
    assert!(problems.is_empty(), "{}", problems.join("\n"));
}

/// Review of R20-1 (X8): random head-to-tail rings of 2 to 14 residues
/// (D residues, Pro, inline N-methyl and protected residues, sometimes a
/// disulfide across the ring) expand, by Expand Residues and by the export
/// expansion, with no bond longer than 1.6 × the median and the HELM's own
/// InChI; a random partial Clean Up of the expanded ring keeps the InChI.
/// `FUZZ_R20_REVIEW` sets the rounds.
#[test]
fn review20_random_rings_expand_cleanly() {
    use crate::tests_verify18::{ASP_OTBU, LYS_BOC, NME_ALA};
    let rounds: usize = std::env::var("FUZZ_R20_REVIEW").ok().and_then(|v| v.parse().ok()).unwrap_or(16);
    let pool: Vec<String> = ["A", "G", "L", "[dF]", "P", "V", "K", "E", "S", "[dA]", "F", "Y"].iter().map(|s| s.to_string()).chain([NME_ALA, ASP_OTBU, LYS_BOC].iter().map(|s| s.to_string())).collect();
    let mut r = Rng(0x20_a1);
    let mut problems = vec![];
    crate::monomer_libs::reset_test_state();
    for round in 0..rounds {
        let k = 2 + r.below(13);
        let mut units: Vec<String> = (0..k).map(|_| pool[r.below(pool.len())].clone()).collect();
        let bridge = k >= 5 && r.below(3) == 0;
        if bridge {
            units[0] = "C".into();
            units[k - 2] = "C".into();
        }
        let mut links = format!("PEPTIDE1,PEPTIDE1,1:R1-{k}:R2");
        if bridge {
            links = format!("PEPTIDE1,PEPTIDE1,1:R3-{}:R3|{links}", k - 1);
        }
        let helm = format!("PEPTIDE1{{{}}}${links}$$$V2.0", units.join("."));
        let Ok(want) = crate::helm_build::structure(&helm, crate::monomers::global()).and_then(|b| crate::inchi::inchi(&b)) else { continue };
        let mut e = Editor::default();
        if e.paste_text(crate::commands::Cmd::PasteHelm, &helm).is_err() {
            continue;
        }
        // A paste of inline residues only is atoms, laid out.
        if !(0..e.doc.atoms.len()).any(|i| crate::biopoly::is_residue(&e.doc, i)) && crate::tests_r20_1::longest(&e.doc) > 1.6 {
            problems.push(format!("round {round} paste {helm}: bond {:.2} × median", crate::tests_r20_1::longest(&e.doc)));
        }
        let Ok(x) = crate::tests_r19_p::expanded_by_command(&e.doc) else {
            problems.push(format!("round {round} {helm}: Expand Residues failed"));
            continue;
        };
        let ex = crate::labels::expanded(&e.doc);
        for (how, d) in [("expand", &x), ("export", &ex)] {
            let l = crate::tests_r20_1::longest(d);
            if l > 1.6 {
                problems.push(format!("round {round} {how} {helm}: bond {l:.2} × median"));
            }
            let got = crate::inchi::inchi(d).unwrap_or_default();
            if got != want {
                problems.push(format!("round {round} {how} {helm}: {got} vs {want}"));
            }
        }
        let mut y = x.clone();
        let sel: Vec<usize> = (0..y.atoms.len()).filter(|_| r.below(3) == 0).collect();
        for &i in &sel {
            y.atoms[i].p += vec2(r.f(-15., 15.), r.f(-15., 15.));
        }
        if crate::inchi::inchi(&y).unwrap_or_default() == want {
            let _ = y.cleanup(&sel);
            let got = crate::inchi::inchi(&y).unwrap_or_default();
            if got != want {
                problems.push(format!("round {round} partial Clean Up {helm}: {got} vs {want}"));
            }
        }
    }
    crate::monomer_libs::reset_test_state();
    assert!(problems.is_empty(), "{}", problems.join("\n"));
}

/// Adversarial review of R20-S: random stereo molecules (rings with cis/trans
/// pairs, polyols with pseudo-asymmetric centres, sulfoxides, phosphorus
/// and sulfonium centres, CHD and 13C centres) keep one InChI, stereo and
/// isotopic layers included, through Copy As SMILES, the molfile, CDXML
/// and CDX, and the SMILES carries no mark for an atom the InChI does not
/// list as a defined centre (600 rounds, `FUZZ_R20S`).
#[test]
fn review20s_stereo_exports_agree() {
    let mut r = crate::tests_r20_s::Rng(0x05ee_d205);
    let (mut tried, mut problems) = (0, vec![]);
    let rounds = crate::tests_r20_s::fuzz_rounds(600);
    while tried < rounds {
        let s = if r.below(2) == 0 { crate::tests_r20_s::random_chain(&mut r) } else { crate::tests_r20_s::random_ring(&mut r) };
        let Ok(d) = Doc::from_smiles(&s) else { continue };
        let Ok(want) = crate::inchi::inchi(&d) else { continue };
        tried += 1;
        let marks = crate::inchi::defined_centres(&d).len();
        match d.smiles() {
            Ok(out) => {
                let n = out.matches('@').count() - out.matches("@@").count();
                if n > marks {
                    problems.push(format!("{s}: {out}: {n} marks, {marks} centres"))
                }
                let got = Doc::from_smiles(&out).map_err(|e| e.to_string()).and_then(|b| crate::inchi::inchi(&b));
                if got.as_deref() != Ok(want.as_str()) {
                    problems.push(format!("{s}: SMILES {out}: {got:?} vs {want}"))
                }
            }
            Err(e) => problems.push(format!("{s}: SMILES refused: {e}")),
        }
        let files = [
            ("mol", d.to_mol().and_then(|m| Doc::parse(&m, "mol"))),
            ("cdxml", Doc::parse(&d.cdxml(), "cdxml")),
            ("cdx", d.to_cdx().and_then(|c| Doc::from_cdx(&c))),
        ];
        for (how, back) in files {
            let got = back.and_then(|b| crate::inchi::inchi(&b));
            if got.as_deref() != Ok(want.as_str()) {
                problems.push(format!("{s}: {how}: {got:?} vs {want}"))
            }
        }
    }
    assert!(problems.is_empty(), "{} problems:\n{}", problems.len(), problems.iter().take(20).cloned().collect::<Vec<_>>().join("\n"));
}

/// Merge of R20-1 and R20-S: a head-to-tail ring and a linear chain with
/// an inline residue whose ring side chain is cis/trans only (no R/S), and
/// a chain with a PEG-like end residue, expand (Expand Residues and the
/// export expansion) with no stretched bond and the HELM's own InChI, no
/// `?` centre; Copy As HELM of the drawing builds that InChI, Copy As
/// SMILES of the expanded drawing reads back as it, and a partial Clean Up
/// of the expanded drawing keeps it.
#[test]
fn review20_merge_laid_out_expansions_keep_stereo_without_cip() {
    let trans = "[*:1]N[C@@H](C[C@H]1CC[C@@H](O)CC1)C([*:2])=O";
    let cis = "[*:1]N[C@@H](C[C@@H]1CC[C@@H](O)CC1)C([*:2])=O";
    let peg = "[*:1]NCCOCCOCC([*:2])=O";
    let cases = [
        format!("PEPTIDE1{{A.[{trans}].G.L.[dF].P}}$PEPTIDE1,PEPTIDE1,1:R1-6:R2$$$V2.0"),
        format!("PEPTIDE1{{[{cis}].K.E.F.G.S.V}}$PEPTIDE1,PEPTIDE1,1:R1-7:R2$$$V2.0"),
        format!("PEPTIDE1{{A.[{trans}].G.F}}$$$$V2.0"),
        format!("PEPTIDE1{{[{peg}].F.[dA].P}}$$$$V2.0"),
    ];
    let mut r = Rng(0x20_5e_a1);
    for helm in &cases {
        crate::monomer_libs::reset_test_state();
        let want = crate::inchi::inchi(&crate::helm_build::structure(helm, crate::monomers::global()).unwrap()).unwrap();
        assert!(!want.contains('?'), "{helm}: {want}");
        let mut e = Editor::default();
        e.paste_text(crate::commands::Cmd::PasteHelm, helm).unwrap();
        let copied = crate::biopolymer::helm_text(&e.doc).unwrap_or_else(|err| panic!("{helm}: {err}"));
        let built = crate::helm_build::structure(&copied, crate::monomers::global()).unwrap();
        assert_eq!(crate::inchi::inchi(&built).unwrap(), want, "{helm}: Copy As HELM {copied}");
        let x = crate::tests_r19_p::expanded_by_command(&e.doc).unwrap_or_else(|err| panic!("{helm}: {err}"));
        let ex = crate::labels::expanded(&e.doc);
        for (how, d) in [("expand", &x), ("export", &ex)] {
            let l = crate::tests_r20_1::longest(d);
            assert!(l <= 1.6, "{helm} {how}: bond {l:.2} × median");
            assert_eq!(crate::inchi::inchi(d).unwrap(), want, "{helm} {how}");
            let smi = Editor { doc: d.clone(), ..Default::default() }.copy_as_text(crate::commands::Cmd::CopySmiles).unwrap_or_else(|err| panic!("{helm} {how}: {err}"));
            assert_eq!(crate::inchi::inchi(&Doc::from_smiles(&smi).unwrap()).unwrap(), want, "{helm} {how}: {smi}");
        }
        for _ in 0..5 {
            let mut y = x.clone();
            let sel: Vec<usize> = (0..y.atoms.len()).filter(|_| r.below(3) == 0).collect();
            for &i in &sel {
                y.atoms[i].p += vec2(r.f(-15., 15.), r.f(-15., 15.));
            }
            if crate::inchi::inchi(&y).unwrap() == want {
                let _ = y.cleanup(&sel);
                assert_eq!(crate::inchi::inchi(&y).unwrap(), want, "{helm}: partial Clean Up");
            }
        }
    }
    crate::monomer_libs::reset_test_state();
}

/// Review-20: the drawing `d` with its atoms renumbered by `perm`
/// (`perm[old] = new`) and its bonds in another order; every bond keeps its
/// direction (a wedge's narrow end stays its centre).
fn review20r_permuted(d: &Doc, perm: &[usize], bond_order: &[usize]) -> Doc {
    let mut out = d.clone();
    for (old, a) in d.atoms.iter().enumerate() {
        out.atoms[perm[old]] = a.clone();
    }
    out.bonds = bond_order.iter().map(|&k| { let b = &d.bonds[k]; Bond(perm[b.0], perm[b.1], b.2) }).collect();
    out
}

/// Review-20: random stereo molecules (the R20-S generators plus symmetric
/// macrocycles with repeated marks, where the canonical numbering ties)
/// drawn again with their atoms renumbered, their bonds reordered, rotated
/// or mirrored: Copy As SMILES reads back as the drawing's InChI, carries
/// one mark per defined centre (never on an atom that is not one), and a
/// mirrored drawing gives the mirror InChI unless the molecule is meso
/// (`FUZZ_R20_REVIEW` rounds, 300 by default). With `R20R_DUMP` set, writes
/// each case as `input<TAB>mutation<TAB>Bondpaper InChI<TAB>SMILES` for a
/// ChemScript check.
#[test]
fn review20r_stereo_smiles_survive_renumbering_and_mirroring() {
    let rounds: usize = std::env::var("FUZZ_R20_REVIEW").ok().and_then(|v| v.parse().ok()).unwrap_or(300);
    let mut r = crate::tests_r20_s::Rng(0x0ad7_e520);
    let mut dump = String::new();
    let (mut tried, mut problems) = (0, vec![]);
    let symmetric = |r: &mut crate::tests_r20_s::Rng| -> String {
        // A ring of n repeated units, each with one or two centres.
        let n = 3 + r.below(6);
        let unit = r.pick(&["[C@@H](C)C", "[C@H](O)C", "[C@@H](O)[C@H](O)C", "[C@H](C)[C@@H](C)C", "[C@@H](N)CC"]);
        let first = unit.replacen("]", "]9", 1);
        let mut s = first;
        for _ in 1..n {
            s += unit;
        }
        // Close on the last atom of the last unit.
        s + "9"
    };
    while tried < rounds {
        let s = match r.below(5) {
            0 | 1 => crate::tests_r20_s::random_ring(&mut r),
            2 => crate::tests_r20_s::random_chain(&mut r),
            _ => symmetric(&mut r),
        };
        let Ok(d) = Doc::from_smiles(&s) else { continue };
        if !d.bonds.iter().any(|b| matches!(b.2, 4 | 5 | 15 | 16)) {
            continue;
        }
        let Ok(base) = crate::inchi::inchi(&d) else { continue };
        tried += 1;
        let n = d.atoms.len();
        let mut perm: Vec<usize> = (0..n).collect();
        for i in (1..n).rev() {
            perm.swap(i, r.below(i + 1));
        }
        let mut order: Vec<usize> = (0..d.bonds.len()).collect();
        for i in (1..order.len()).rev() {
            order.swap(i, r.below(i + 1));
        }
        let ident: Vec<usize> = (0..n).collect();
        let keep: Vec<usize> = (0..d.bonds.len()).collect();
        let mut rotated = d.clone();
        let (sn, cs) = (r.below(360) as f32).to_radians().sin_cos();
        for a in &mut rotated.atoms {
            a.p = vec2(a.p.x * cs - a.p.y * sn, a.p.x * sn + a.p.y * cs);
        }
        let mut mirrored = d.clone();
        for a in &mut mirrored.atoms {
            a.p.x = -a.p.x;
        }
        let cases = [
            ("as drawn", d.clone()),
            ("renumbered", review20r_permuted(&d, &perm, &keep)),
            ("bonds reordered", review20r_permuted(&d, &ident, &order)),
            ("both", review20r_permuted(&d, &perm, &order)),
            ("rotated", rotated),
            ("mirrored", review20r_permuted(&mirrored, &perm, &order)),
        ];
        for (how, m) in cases {
            let Ok(want) = crate::inchi::inchi(&m) else {
                problems.push(format!("{s} {how}: no InChI"));
                continue;
            };
            if how != "mirrored" && want != base {
                problems.push(format!("{s} {how}: drawing InChI {want} vs {base}"));
            }
            let centres = crate::inchi::defined_centres(&m).len();
            match m.smiles() {
                Ok(out) => {
                    let marks = out.matches('@').count() - out.matches("@@").count();
                    if marks != centres {
                        problems.push(format!("{s} {how}: {out}: {marks} marks, {centres} centres"));
                    }
                    let got = Doc::from_smiles(&out).map_err(|e| e.to_string()).and_then(|b| crate::inchi::inchi(&b));
                    if got.as_deref() != Ok(want.as_str()) {
                        problems.push(format!("{s} {how}: {out}: {got:?} vs {want}"));
                    }
                    dump += &format!("{s}\t{how}\t{want}\t{out}\n");
                }
                Err(e) => problems.push(format!("{s} {how}: refused: {e}")),
            }
        }
    }
    if let Ok(path) = std::env::var("R20R_DUMP") {
        std::fs::write(path, dump).unwrap();
    }
    assert!(problems.is_empty(), "{} of {tried}:\n{}", problems.len(), problems.iter().take(25).cloned().collect::<Vec<_>>().join("\n"));
}

/// Review-20: Copy As SMILES of large wedged molecules (a 40-membered ring
/// with 20 centres, repeated so its numbering ties everywhere; a 30-unit
/// polyol chain; a long peptide-like chain) answers quickly and reads back
/// as the drawing.
#[test]
fn review20r_stereo_smiles_of_large_molecules_stay_quick() {
    let ring = format!("[C@@H]9(C)C{}9", "[C@H](C)C".repeat(19));
    let polyol = format!("OC{}CO", "[C@H](O)[C@@H](O)".repeat(15));
    let peptide = format!("N{}C(=O)O", "[C@@H](C)C(=O)N[C@H](CC(C)C)C(=O)N".repeat(10).trim_end_matches('N'));
    // No wedge: a 360-atom chain with 120 C=O bonds and a polyene with 30
    // E/Z bonds (verify-20 sends any drawing with a double bond through the
    // stereo perception first).
    let plain = format!("N{}CC(=O)O", "C(C)C(=O)N".repeat(60));
    let polyene = format!("C{}C", "/C=C/C".repeat(30));
    for s in [ring, polyol, peptide, plain, polyene] {
        let d = Doc::from_smiles(&s).unwrap_or_else(|e| panic!("{s}: {e}"));
        let want = crate::inchi::inchi(&d).unwrap();
        let t = std::time::Instant::now();
        let out = d.smiles().unwrap_or_else(|e| panic!("{s}: {e}"));
        let secs = t.elapsed().as_secs_f32();
        eprintln!("{} atoms: {secs:.2} s", d.atoms.len());
        assert!(secs < 10., "{s}: {secs:.1} s");
        assert_eq!(crate::inchi::inchi(&Doc::from_smiles(&out).unwrap()).unwrap(), want, "{s}: {out}");
    }
}
/// Review-20: a lone-pair centre (sulfoxide, sulfinate, sulfonium,
/// phosphine) drawn as the first atom is not written first: ChemDraw's
/// engine places the lone pair of `[S@](C)(=O)CC` after the first listed
/// atom, OpenSMILES and Bondpaper before it, so Copy As SMILES of a
/// renumbered sulfoxide read in ChemDraw as the other enantiomer.
#[test]
fn review20r_lone_pair_centres_are_never_written_first() {
    for smi in ["C[S@@](=O)CC", "CC[S@@](=O)OC", "CCC[S@+](N(C)C)C", "C[P@@](CC)c1ccccc1", "C[S@](=O)c1ccccc1", "CC[S@@](=O)c1ccccc1"] {
        let d = Doc::from_smiles(smi).unwrap();
        let want = crate::inchi::inchi(&d).unwrap();
        let centre = d.atoms.iter().position(|a| a.e == "S" || a.e == "P").unwrap();
        // The centre first, the rest in reverse.
        let n = d.atoms.len();
        let mut perm = vec![0; n];
        let mut next = 1;
        for old in (0..n).rev() {
            if old == centre {
                continue;
            }
            perm[old] = next;
            next += 1;
        }
        let keep: Vec<usize> = (0..d.bonds.len()).collect();
        let m = review20r_permuted(&d, &perm, &keep);
        assert_eq!(m.atoms[0].e, d.atoms[centre].e);
        assert_eq!(crate::inchi::inchi(&m).unwrap(), want, "{smi}");
        let out = m.smiles().unwrap_or_else(|e| panic!("{smi}: {e}"));
        assert!(!out.starts_with("[S") && !out.starts_with("[P"), "{smi}: {out}");
        assert_eq!(out.matches('@').count() - out.matches("@@").count(), 1, "{smi}: {out}");
        assert_eq!(crate::inchi::inchi(&Doc::from_smiles(&out).unwrap()).unwrap(), want, "{smi}: {out}");
    }
}

/// Review-20: the cis,trans isomers of 1,3,5-trisubstituted rings keep
/// their three centres in the InChI, as standard InChI writes them (the
/// /t layer was dropped, so Copy As SMILES and Copy As InChI lost the
/// relative configuration), while a centre that is not stereogenic beside
/// defined ones is still dropped (C2 of trans-1,2,3-trimethylcyclohexane,
/// C3 of (2R,4R)-pentane-2,3,4-triol, a lone methylcyclohexane centre).
#[test]
fn review20r_ring_relative_centres_keep_their_layer() {
    let t = |smi: &str| -> (String, usize) {
        let d = Doc::from_smiles(smi).unwrap();
        let inchi = crate::inchi::inchi(&d).unwrap();
        let out = d.smiles().unwrap_or_else(|e| panic!("{smi}: {e}"));
        assert_eq!(crate::inchi::inchi(&Doc::from_smiles(&out).unwrap()).unwrap(), inchi, "{smi}: {out}");
        let layer = inchi.split('/').find(|l| l.starts_with('t')).map_or(0, |l| l.split(',').count());
        assert_eq!(crate::inchi::defined_centres(&d).len(), layer, "{smi}: {inchi}");
        (inchi, layer)
    };
    for (cis, trans) in [
        ("C[C@H]1C[C@@H](C)C[C@@H](C)C1", "C[C@H]1C[C@H](C)C[C@@H](C)C1"),
        ("O[C@H]1C[C@@H](O)C[C@@H](O)C1", "O[C@H]1C[C@H](O)C[C@@H](O)C1"),
        ("N[C@H]1CC[C@@H](N)CC[C@@H](N)CC1", "N[C@H]1CC[C@H](N)CC[C@@H](N)CC1"),
    ] {
        let (a, na) = t(cis);
        let (b, nb) = t(trans);
        assert_eq!((na, nb), (3, 3), "{a}\n{b}");
        assert_ne!(a, b);
        // Both isomers are achiral: the mirror image is the same InChI.
        let mirror = |x: &str| x.replace("@@", "%").replace('@', "@@").replace('%', "@");
        assert_eq!(t(&mirror(trans)).0, b, "{trans}");
        assert_eq!(t(&mirror(cis)).0, a, "{cis}");
    }
    assert_eq!(t("C[C@H]1CCC[C@H](C)[C@H]1C").1, 2);
    assert_eq!(t("C[C@H](O)[C@@H](O)[C@H](C)O").1, 2);
    assert_eq!(t("C[C@@H]1CCCCC1").1, 0);
    assert_eq!(t("C[C@@H]1CCCC[C@@H]1C").1, 2);
}

/// Review-20: Expand Residues of head-to-tail rings of 50 to 80 residues
/// (one with a disulfide bridge) beside a separately drawn wedged molecule:
/// quick, no stretched bond, the HELM's InChI, and the drawn molecule keeps
/// every atom where it was and its configuration.
#[test]
fn review20r_large_macrocycles_expand_quickly_and_leave_drawn_atoms() {
    let pool = ["A", "G", "L", "[dF]", "P", "V", "K", "E", "S", "Y", "[dA]", "F", "W", "T"];
    let mut r = Rng(0x20_7e57);
    for (k, bridge) in [(50, false), (64, true), (80, false)] {
        let mut units: Vec<&str> = (0..k).map(|_| pool[r.below(pool.len())]).collect();
        let mut links = format!("PEPTIDE1,PEPTIDE1,1:R1-{k}:R2");
        if bridge {
            units[4] = "C";
            units[k - 9] = "C";
            links = format!("PEPTIDE1,PEPTIDE1,5:R3-{}:R3|{links}", k - 8);
        }
        let helm = format!("PEPTIDE1{{{}}}${links}$$$V2.0", units.join("."));
        crate::monomer_libs::reset_test_state();
        let want = crate::inchi::inchi(&crate::helm_build::structure(&helm, crate::monomers::global()).unwrap()).unwrap();
        let mut e = Editor::default();
        e.paste_text(Cmd::PasteHelm, &helm).unwrap();
        // A drawn molecule well to the left of the chain.
        let left = e.doc.atoms.iter().map(|a| a.p.x).fold(f32::MAX, f32::min);
        let mut drawn = Doc::from_smiles("C[C@H](O)[C@@H](N)C(=O)O").unwrap();
        for a in &mut drawn.atoms {
            a.p += vec2(left - 30000., 0.);
        }
        let drawn_inchi = crate::inchi::inchi(&drawn).unwrap();
        let base = e.doc.atoms.len();
        e.doc.atoms.extend(drawn.atoms.iter().cloned());
        e.doc.bonds.extend(drawn.bonds.iter().map(|b| Bond(b.0 + base, b.1 + base, b.2)));
        let t = std::time::Instant::now();
        let x = crate::tests_r19_p::expanded_by_command(&e.doc).unwrap_or_else(|err| panic!("{k}: {err}"));
        let expand_secs = t.elapsed().as_secs_f32();
        assert!(expand_secs < 30., "{k}-mer: Expand Residues {expand_secs:.1} s");
        // The drawn molecule: same atoms at the same places.
        let near: Vec<usize> = (0..x.atoms.len()).filter(|&i| x.atoms[i].p.x < left - 15000.).collect();
        assert_eq!(near.len(), drawn.atoms.len(), "{k}-mer");
        for a in &drawn.atoms {
            assert!(near.iter().any(|&i| x.atoms[i].e == a.e && (x.atoms[i].p - a.p).length() < 1e-3), "{k}-mer: drawn {} moved", a.e);
        }
        assert_eq!(crate::inchi::inchi(&x.subset(&near)).unwrap(), drawn_inchi, "{k}-mer");
        let rest: Vec<usize> = (0..x.atoms.len()).filter(|i| !near.contains(i)).collect();
        let ring = x.subset(&rest);
        let l = crate::tests_r20_1::longest(&ring);
        assert!(l <= 1.6, "{k}-mer: bond {l:.2} × median");
        assert_eq!(crate::inchi::inchi(&ring).unwrap(), want, "{k}-mer");
        let t = std::time::Instant::now();
        let ex = crate::labels::expanded(&e.doc);
        let secs = t.elapsed().as_secs_f32();
        assert!(secs < 30., "{k}-mer: export expansion {secs:.1} s");
        let rest: Vec<usize> = (0..ex.atoms.len()).filter(|&i| ex.atoms[i].p.x >= left - 15000.).collect();
        assert_eq!(crate::inchi::inchi(&ex.subset(&rest)).unwrap(), want, "{k}-mer export");
        eprintln!("{k}-mer: Expand Residues {expand_secs:.2} s, export expansion {secs:.2} s, longest {l:.2}");
    }
    crate::monomer_libs::reset_test_state();
}

/// Review-20: partial Clean Up of random stereo molecules (ring cis/trans,
/// pseudo-asymmetric chains, sulfoxides, E/Z dienes) with random atoms
/// selected and shaken: the InChI, stereo layers included, never changes
/// and atoms not selected never move (`FUZZ_R20_REVIEW` rounds, 300 by
/// default).
#[test]
fn review20r_partial_cleanup_of_random_stereo_drawings() {
    let rounds: usize = std::env::var("FUZZ_R20_REVIEW").ok().and_then(|v| v.parse().ok()).unwrap_or(300);
    let mut g = crate::tests_r20_s::Rng(0x20_c1ea);
    let mut r = Rng(0x20_c1eb);
    let dienes = ["C/C=C/C=C\\C[C@H](O)C", "C/C=C(/C)C[C@@H]1CC[C@H](C)CC1", "OC(=O)/C=C/c1ccccc1", "C\\C=C/[C@H](C)/C=C/C"];
    let (mut tried, mut problems) = (0, vec![]);
    while tried < rounds {
        let s = match g.below(4) {
            0 => g.pick(&dienes).to_string(),
            1 => crate::tests_r20_s::random_chain(&mut g),
            _ => crate::tests_r20_s::random_ring(&mut g),
        };
        let Ok(d) = Doc::from_smiles(&s) else { continue };
        let Ok(want) = crate::inchi::inchi(&d) else { continue };
        let mut y = d.clone();
        let sel: Vec<usize> = (0..y.atoms.len()).filter(|_| r.below(3) == 0).collect();
        if sel.is_empty() || sel.len() == y.atoms.len() {
            continue;
        }
        for &i in &sel {
            y.atoms[i].p += vec2(r.f(-12., 12.), r.f(-12., 12.));
        }
        if crate::inchi::inchi(&y).ok().as_deref() != Some(want.as_str()) {
            continue;
        }
        tried += 1;
        let before = y.clone();
        if y.cleanup(&sel).is_err() {
            continue;
        }
        let got = crate::inchi::inchi(&y).unwrap_or_default();
        if got != want {
            problems.push(format!("{s} sel {sel:?}: {got} vs {want}"));
        }
        for i in 0..y.atoms.len() {
            if !sel.contains(&i) && (y.atoms[i].p - before.atoms[i].p).length() > 1e-3 {
                problems.push(format!("{s} sel {sel:?}: unselected atom {i} moved"));
                break;
            }
        }
    }
    assert!(problems.is_empty(), "{} of {tried}:\n{}", problems.len(), problems.iter().take(20).cloned().collect::<Vec<_>>().join("\n"));
}

/// Review-20: the inline SMILES of a residue (`helm_read::canonical_smiles`)
/// is the same text whatever order its atoms and bonds are drawn in, for
/// random residues with stereo ring side chains (cis/trans pairs, phenyl
/// and other symmetric substituents), and reads back as the residue
/// (`FUZZ_R20_REVIEW` rounds, 300 by default).
#[test]
fn review20r_inline_smiles_text_ignores_drawing_order() {
    let rounds: usize = std::env::var("FUZZ_R20_REVIEW").ok().and_then(|v| v.parse().ok()).unwrap_or(300);
    let mut g = crate::tests_r20_s::Rng(0x20_ca70);
    let (mut tried, mut problems) = (0, vec![]);
    while tried < rounds {
        let side = crate::tests_r20_s::ring_with(&mut g, true);
        let m = g.pick(&["@", "@@"]);
        let s = format!("[*:1]N[C{m}H](C{side})C([*:2])=O");
        let Ok(d) = Doc::from_smiles(&s) else { continue };
        // The InChI with the attachment points as distinct atoms.
        let capped = |x: &str| x.replace("[*:1]", "[Cl]").replace("[*:2]", "[Br]");
        let Ok(want) = Doc::from_smiles(&capped(&s)).map_err(|e| e.to_string()).and_then(|c| crate::inchi::inchi(&c)) else { continue };
        tried += 1;
        let t = std::time::Instant::now();
        let first = match crate::helm_read::canonical_smiles(&d) {
            Ok(x) => x,
            Err(e) => {
                problems.push(format!("{s}: refused: {e}"));
                continue;
            }
        };
        let secs = t.elapsed().as_secs_f32();
        if secs > 0.5 {
            problems.push(format!("{s}: {secs:.1} s"));
        }
        match Doc::from_smiles(&capped(&first)).map_err(|e| e.to_string()).and_then(|b| crate::inchi::inchi(&b)) {
            Ok(got) if got == want => {}
            got => problems.push(format!("{s}: {first} reads back as {got:?}, want {want}")),
        }
        for _ in 0..3 {
            let n = d.atoms.len();
            let mut perm: Vec<usize> = (0..n).collect();
            for i in (1..n).rev() {
                perm.swap(i, g.below(i + 1));
            }
            let mut order: Vec<usize> = (0..d.bonds.len()).collect();
            for i in (1..order.len()).rev() {
                order.swap(i, g.below(i + 1));
            }
            let p = review20r_permuted(&d, &perm, &order);
            match crate::helm_read::canonical_smiles(&p) {
                Ok(t) if t == first => {}
                t => {
                    problems.push(format!("{s}: {first} vs {t:?}"));
                    break;
                }
            }
        }
    }
    assert!(problems.is_empty(), "{} of {tried}:\n{}", problems.len(), problems.iter().take(20).cloned().collect::<Vec<_>>().join("\n"));
}

/// R21-1 (X9): random peptide chains with an `[ac]` and/or `[am]` cap next
/// to inline residues (N-methyl residues, Hcha, N-methyl-Gln with its side
/// chain amide) and library residues between them. Paste Special ▸ HELM
/// is the HELM's molecule; Copy As HELM of the paste and of the chain drawn
/// atom by atom reads the same units (the caps as `[ac]`/`[am]`, never
/// folded into an inline residue) and builds the same InChI; a paste drawn
/// as residues reopens from CDXML as the same units. `FUZZ_R21_1` sets the
/// rounds (40 by default).
#[test]
fn review21_caps_beside_inline_residues() {
    use crate::tests_r21_1::{copied, HCHA, NME_ALA, NME_GLN, NME_LEU};
    let rounds: usize = std::env::var("FUZZ_R21_1").ok().and_then(|v| v.parse().ok()).unwrap_or(40);
    let units = |helm: &str| -> Vec<String> {
        let h = crate::helm::Helm::parse(helm).unwrap();
        h.polymers[0].expanded(crate::helm_build::MAX_MONOMERS).unwrap().iter().map(|e| if e.id.contains("[*:") { "*".into() } else { e.id.clone() }).collect()
    };
    let inchi = |d: &Doc| crate::inchi::inchi(d).unwrap_or_else(|e| format!("ERR {e}"));
    let inline = [NME_ALA, NME_LEU, HCHA, NME_GLN];
    let library = ["A", "G", "L", "F", "K", "S", "[dA]"];
    let mut g = Rng(0x2121_0001);
    let (mut problems, mut as_residues) = (vec![], 0);
    for _ in 0..rounds {
        let n = 2 + g.below(4);
        let mut mid: Vec<String> = (0..n).map(|_| if g.below(2) == 0 { inline[g.below(4)].to_string() } else { library[g.below(library.len())].to_string() }).collect();
        // A cap beside an inline residue at one end or both.
        let (ac, am) = match g.below(3) {
            0 => (true, false),
            1 => (false, true),
            _ => (true, true),
        };
        if ac && g.below(3) > 0 {
            mid[0] = inline[g.below(4)].to_string()
        }
        if am && g.below(3) > 0 {
            mid[n - 1] = inline[g.below(4)].to_string()
        }
        if !mid.iter().any(|u| u.contains("[*:")) {
            mid[g.below(n)] = inline[g.below(4)].to_string()
        }
        // (R22-1, X9b: two inline residues alone with a free amine end are
        // read as that chain too; they were a small molecule before.)
        let mut all = vec![];
        if ac {
            all.push("[ac]".to_string())
        }
        all.extend(mid);
        if am {
            all.push("[am]".to_string())
        }
        let helm = format!("PEPTIDE1{{{}}}$$$$V2.0", all.join("."));
        crate::monomer_libs::reset_test_state();
        let Ok(full) = crate::helm_build::structure(&helm, crate::monomers::global()) else {
            problems.push(format!("{helm}: does not build"));
            continue;
        };
        let want = inchi(&full);
        let pasted = match crate::residue_lib::paste(&helm, &Doc::default()) {
            Ok((d, _)) => d,
            Err(e) => {
                problems.push(format!("{helm}: paste: {e}"));
                continue;
            }
        };
        if inchi(&crate::labels::expanded(&pasted)) != want {
            problems.push(format!("{helm}: pasted another molecule"));
        }
        let residues = !crate::biopoly::chains(&pasted).is_empty();
        as_residues += usize::from(residues);
        for (what, d) in [("paste", &pasted), ("atoms", &full)] {
            match copied(d) {
                Ok(h) if units(&h) == units(&helm) && crate::helm_build::structure(&h, crate::monomers::global()).is_ok_and(|b| inchi(&b) == want) => {}
                got => problems.push(format!("{helm}: {what} copied as {got:?}")),
            }
        }
        if residues {
            let bytes = crate::savefmt::encode(&pasted, "cdxml", true, "").unwrap();
            crate::monomer_libs::reset_test_state();
            let r = Doc::parse(&String::from_utf8_lossy(&bytes), "cdxml").unwrap();
            match copied(&r) {
                Ok(h) if units(&h) == units(&helm) => {}
                got => problems.push(format!("{helm}: reopened as {got:?}")),
            }
        }
    }
    crate::monomer_libs::reset_test_state();
    assert!(problems.is_empty(), "{} of {rounds}:\n{}", problems.len(), problems.iter().take(20).cloned().collect::<Vec<_>>().join("\n"));
    // Most such chains paste as residues (an inline residue first in a
    // chain without `[ac]` may still be drawn as atoms).
    assert!(as_residues * 2 >= rounds, "{as_residues} of {rounds} drawn as residues");
}

/// R21-1 (X10): random lone-pair and P=O/S=O centres (sulfoxides,
/// sulfinates, sulfinamides, sulfoximines, sulfonium, phosphines, phosphine
/// oxides, phosphinates, phosphonates, phosphates, thiophosphates) with
/// random achiral groups, some repeated. A centre gets an (R)/(S) label
/// exactly when the InChI says it is stereogenic (the drawing and its
/// mirror image differ), the mirror image has the other label, and the
/// label survives renumbering the atoms and a molfile round trip.
/// `FUZZ_R21_1` sets the rounds (300 by default); with `R21R_DUMP=<file>`
/// the cases are written as `name<TAB>SMILES` for `tests_r21_1::dump_cip_cases`
/// and `tools/cs_cip.py`.
#[test]
fn review21_lone_pair_centres_are_labelled_only_when_stereogenic() {
    let rounds: usize = std::env::var("FUZZ_R21_1").ok().and_then(|v| v.parse().ok()).unwrap_or(300);
    let groups = ["C", "CC", "CCC", "C(C)C", "c1ccccc1", "c1ccc(C)cc1", "CC=C", "C(C)(C)C", "CCO", "CC#N", "CF", "C1CC1", "Cc1ccccc1", "[2H]", "C([2H])([2H])[2H]"];
    // The same groups written to end at their attachment (before the centre).
    let leading = ["C", "CC", "CCC", "CC(C)", "c1ccccc1", "Cc1ccc(cc1)", "C=CC", "CC(C)(C)", "OCC", "N#CC", "FC", "C1CC1", "c1ccccc1C", "[2H]", "[2H]C([2H])([2H])"];
    // (Review-21: S, [S-], so P(=S)O- and P(=O)SH phosphorothioates.)
    let hetero = ["OC", "OCC", "N(C)C", "NC", "Oc1ccccc1", "SC", "O", "[O-]", "N", "S", "[S-]"];
    let mut g = Rng(0x2121_0010);
    let pick = |g: &mut Rng, v: &[&'static str]| v[g.below(v.len())];
    let mirror = |d: &Doc| {
        let mut m = d.clone();
        for b in &mut m.bonds {
            b.2 = match b.2 {
                4 => 5,
                5 => 4,
                k => k,
            }
        }
        m
    };
    let mut dump = String::new();
    let (mut problems, mut labelled, mut plain) = (vec![], 0, 0);
    for round in 0..rounds {
        let mark = if g.below(2) == 0 { "@" } else { "@@" };
        let k = g.below(groups.len());
        let a = leading[k];
        let b = if g.below(5) == 0 { groups[k] } else { pick(&mut g, &groups) };
        let c = pick(&mut g, &groups);
        let (h1, h2) = (pick(&mut g, &hetero), pick(&mut g, &hetero));
        let smi = match g.below(12) {
            0 => format!("{a}[S{mark}](=O){b}"),
            1 => format!("{a}[S{mark}](=O){h1}"),
            2 => format!("{a}[S{mark}](=O)(=N{b}){c}"),
            3 => format!("{a}[S{mark}+]({b}){c}"),
            4 => format!("{a}[P{mark}]({b}){c}"),
            5 => format!("{a}[P{mark}](=O)({b}){c}"),
            6 => format!("{a}[P{mark}](=O)({h1}){b}"),
            7 => format!("{a}[P{mark}](=O)({h1}){h2}"),
            8 => format!("{a}O[P{mark}](=O)(O{b})O{c}"),
            9 => format!("{a}[P{mark}](=S)({h1}){b}"),
            // Review-21: oxosulfonium.
            10 => format!("{a}[S{mark}+](=O)({b}){c}"),
            _ => format!("{a}[Se{mark}](=O){b}"),
        };
        let Ok(d) = Doc::from_smiles(&smi) else { continue };
        let degree = |i: usize| d.bonds.iter().filter(|k| k.0 == i || k.1 == i).count();
        let Some(centre) = (0..d.atoms.len()).find(|&i| matches!(d.atoms[i].e.as_str(), "S" | "P" | "Se") && degree(i) >= 3) else { continue };
        dump += &format!("fz{round:03}\t{smi}\n");
        let label = |d: &Doc, i: usize| d.stereo().centres.iter().find(|c| c.0 == i).and_then(|c| c.1);
        let (Ok(x), Ok(y)) = (crate::inchi::inchi(&d), crate::inchi::inchi(&mirror(&d))) else {
            problems.push(format!("{smi}: no InChI"));
            continue;
        };
        // Only the centre carries stereo (the groups are achiral). The
        // InChI's mobile hydrogens also make an N–H next to P=O/S=O, and a
        // hydrogen isotope on the centre, part of a tautomer group, though
        // the centre keeps its configuration (ChemScript labels those):
        // there the InChI is no judge and only the label's consistency is
        // checked.
        let v = d.valences();
        let next: Vec<usize> = d.bonds.iter().filter(|k| k.0 == centre || k.1 == centre).map(|k| k.0 + k.1 - centre).collect();
        // (R22-1: nor for a free acid, P(=O)OH, S(=O)OH, P(=S)SH, which
        // ChemScript labels and standard InChI does not.)
        let terminal = |j: usize| d.bonds.iter().filter(|k| k.0 == j || k.1 == j).all(|k| k.0 + k.1 - j == centre || d.atoms[k.0 + k.1 - j].e == "H");
        let acid = next.iter().any(|&x| {
            terminal(x) && matches!(d.atoms[x].e.as_str(), "O" | "S") && next.iter().any(|&y| y != x && terminal(y) && d.atoms[y].e == d.atoms[x].e && (d.hydrogens(y, v[y]) > 0 || d.bonds.iter().any(|k| (k.0 == y || k.1 == y) && d.atoms[k.0 + k.1 - y].e == "H")))
        });
        let judged = !acid && !next.iter().any(|&j| d.atoms[j].e == "H" || d.atoms[j].e == "N" && d.hydrogens(j, v[j]) > 0);
        let got = label(&d, centre);
        let stereogenic = if judged { x != y } else { got.is_some() };
        match (stereogenic, got) {
            (true, Some(l)) => {
                labelled += 1;
                let other = if l == 'R' { 'S' } else { 'R' };
                if label(&mirror(&d), centre) != Some(other) {
                    problems.push(format!("{smi}: mirror image not {other}"))
                }
                let n = d.atoms.len();
                let mut perm: Vec<usize> = (0..n).collect();
                for i in (1..n).rev() {
                    perm.swap(i, g.below(i + 1));
                }
                let order: Vec<usize> = (0..d.bonds.len()).rev().collect();
                if label(&review20r_permuted(&d, &perm, &order), perm[centre]) != Some(l) {
                    problems.push(format!("{smi}: renumbered"))
                }
                let back = Doc::parse(&d.to_mol().unwrap(), "mol").unwrap();
                if label(&back, centre) != Some(l) {
                    problems.push(format!("{smi}: molfile"))
                }
            }
            (false, None) => plain += 1,
            (s, l) => problems.push(format!("{smi}: stereogenic {s}, label {l:?} ({x})")),
        }
    }
    if let Ok(f) = std::env::var("R21R_DUMP") {
        std::fs::write(f, dump).unwrap();
    }
    assert!(problems.is_empty(), "{} of {rounds}:\n{}", problems.len(), problems.iter().take(20).cloned().collect::<Vec<_>>().join("\n"));
    assert!(labelled > rounds / 3 && plain > 0, "{labelled} labelled, {plain} not");
}

/// Review-21 (X10): three centres R21-1 lost, each against ChemScript 23
/// (`DetectAtomStereoCIP` of the SMILES and of Bondpaper's molfile, and its
/// InChI). A phosphorothioate P(=S)O- / P(=O)SH keeps an S and an O apart
/// whichever carries the charge or the H (Rp/Sp; only two terminal atoms of
/// one element are a tautomeric pair); an oxosulfonium S+(=O) is a centre
/// like the isoelectronic sulfoximine; and a sulfoximine laid out as a cross
/// with its two single bonds opposite (one wedge, which ChemDraw reads as
/// no configuration) gets its terminal methyl and =O swapped so a wedge and
/// a hash sit side by side.
#[test]
fn review21_phosphorothioate_oxosulfonium_and_crossed_sulfoximine() {
    let inchi = |d: &Doc| crate::inchi::inchi(d).unwrap_or_else(|e| format!("ERR {e}"));
    for (smi, want, chemscript) in [
        ("CO[P@](=S)([O-])c1ccccc1", "P3=R", "InChI=1S/C7H9O2PS/c1-9-10(8,11)7-5-3-2-4-6-7/h2-6H,1H3,(H,8,11)/p-1/t10-/m1/s1"),
        ("CO[P@@](=S)([O-])c1ccccc1", "P3=S", "InChI=1S/C7H9O2PS/c1-9-10(8,11)7-5-3-2-4-6-7/h2-6H,1H3,(H,8,11)/p-1/t10-/m0/s1"),
        ("CO[P@](=S)(O)c1ccccc1", "P3=R", "InChI=1S/C7H9O2PS/c1-9-10(8,11)7-5-3-2-4-6-7/h2-6H,1H3,(H,8,11)/t10-/m1/s1"),
        ("CO[P@](=O)(S)OCC", "P3=S", "InChI=1S/C3H9O3PS/c1-3-6-7(4,8)5-2/h3H2,1-2H3,(H,4,8)/t7-/m0/s1"),
        ("C[S@+](=O)(CC)c1ccccc1", "S2=S", "InChI=1S/C9H13OS/c1-3-11(2,10)9-7-5-4-6-8-9/h4-8H,3H2,1-2H3/q+1/t11-/m0/s1"),
        ("C[S@@+](=O)(CC)c1ccccc1", "S2=R", "InChI=1S/C9H13OS/c1-3-11(2,10)9-7-5-4-6-8-9/h4-8H,3H2,1-2H3/q+1/t11-/m1/s1"),
        ("C[S@@](=O)(=NC(=O)OC(C)(C)C)c1ccccc1", "S2=S", "InChI=1S/C12H17NO3S/c1-12(2,3)16-11(14)13-17(4,15)10-8-6-5-7-9-10/h5-9H,1-4H3/t17-/m0/s1"),
    ] {
        let d = Doc::from_smiles(smi).unwrap();
        assert_eq!(crate::tests_r21_1::labels(&d), want, "{smi}");
        assert_eq!(inchi(&d), chemscript, "{smi}");
        // The molfile (what ChemDraw reads) keeps the label and the InChI.
        let back = Doc::parse(&d.to_mol().unwrap(), "mol").unwrap();
        assert_eq!(crate::tests_r21_1::labels(&back), want, "{smi}: molfile");
        assert_eq!(inchi(&back), chemscript, "{smi}: molfile");
    }
    // The crossed sulfoximine: two stereo bonds, on neighbouring single
    // bonds of the centre (not across from each other).
    let d = Doc::from_smiles("C[S@@](=O)(=NC(=O)OC(C)(C)C)c1ccccc1").unwrap();
    let wedges: Vec<usize> = d.bonds.iter().filter(|b| (b.0 == 1 || b.1 == 1) && matches!(b.2, 4 | 5)).map(|b| b.0 + b.1 - 1).collect();
    assert_eq!(wedges.len(), 2, "{wedges:?}");
    let ang = |j: usize| {
        let v = d.atoms[j].p - d.atoms[1].p;
        v.y.atan2(v.x)
    };
    let t = (ang(wedges[0]) - ang(wedges[1])).abs() % std::f32::consts::TAU;
    assert!(t.min(std::f32::consts::TAU - t).to_degrees() < 150., "stereo bonds across the centre");
    // A configured sulfilimine S=N or sulfonium-ylide C=S is the centre's
    // ligand, not also an E/Z bond (ChemScript's DetectBondStereoCIP gives
    // none; the InChI has no /b).
    for (smi, want) in [("C[S@](=NC(C)=O)c1ccccc1", "S2=S"), ("CC=[S@@](C)CC", "S3=S")] {
        let d = Doc::from_smiles(smi).unwrap();
        assert_eq!(crate::tests_r21_1::labels(&d), want, "{smi}");
        assert!(d.stereo().bonds.is_empty(), "{smi}: {:?}", d.stereo().bonds);
    }
    // R22-1 (X10a): a free acid is labelled as ChemScript labels it (its
    // OH/SH above its =O/=S); still none where the two are alike (P=O
    // beside P-O-, P=S beside P-S-), and none on a sulfone.
    for (smi, want) in [
        ("C[P@@](=S)(S)CC", "P2=R"),
        ("C[P@@](=O)([S-])S", "P2=R"),
        ("CC[P@](=S)([O-])O", "P3=S"),
        ("C[S@@](=O)O", "S2=S"),
        ("C[P@@](=S)([S-])CC", ""),
        ("C[P@@](=O)([O-])CC", ""),
        ("CS(=O)(=O)CC", ""),
    ] {
        let d = Doc::from_smiles(smi).unwrap();
        assert_eq!(crate::tests_r21_1::labels(&d), want, "{smi}");
    }
}

/// R22-1 (X9b, X9c): random chains of 2–5 residues where most or all are
/// inline residues (N-methyl Ala/Leu/Gln, Hcha, an N-methyl norvaline), with
/// and without `[ac]` / `[am]`. Paste Special ▸ HELM is the HELM's molecule;
/// Copy As HELM of the paste and of the chain drawn atom by atom reads the
/// same units and builds the same InChI; a chain drawn as residues is saved
/// in the monomer form (one `Monomer` node per HELM monomer, caps
/// included) and its CDXML and CDX reopen as the same HELM and formula; a
/// chain drawn as atoms reopens as the same HELM. Every random dipeptide
/// shape with an acylated, doubly alkylated or charged amine, or ending in
/// an ester or an N-alkyl amide, stays a small molecule. `FUZZ_R22_1` sets the rounds (40 by default).
#[test]
fn review22_inline_chains_and_their_caps() {
    use crate::tests_r21_1::{copied, HCHA, NME_ALA, NME_GLN, NME_LEU};
    let rounds: usize = std::env::var("FUZZ_R22_1").ok().and_then(|v| v.parse().ok()).unwrap_or(40);
    let units = |helm: &str| -> Vec<String> {
        let h = crate::helm::Helm::parse(helm).unwrap();
        h.polymers[0].expanded(crate::helm_build::MAX_MONOMERS).unwrap().iter().map(|e| if e.id.contains("[*:") { "*".into() } else { e.id.clone() }).collect()
    };
    let inchi = |d: &Doc| crate::inchi::inchi(d).unwrap_or_else(|e| format!("ERR {e}"));
    let formula = |d: &Doc| crate::labels::expanded(d).analyze().formula();
    let inline = [NME_ALA, NME_LEU, HCHA, NME_GLN, "[CCC[C@H](N(C)[*:1])C([*:2])=O]"];
    let library = ["A", "G", "F", "[dA]"];
    let mut g = Rng(0x2222_0001);
    let (mut problems, mut as_residues, mut inline_only) = (vec![], 0, 0);
    for _ in 0..rounds {
        let n = 2 + g.below(4);
        let only = g.below(2) == 0;
        let mid: Vec<String> = (0..n).map(|_| if only || g.below(3) > 0 { inline[g.below(inline.len())].to_string() } else { library[g.below(library.len())].to_string() }).collect();
        let (ac, am) = (g.below(2) == 0, g.below(2) == 0);
        let mut all = vec![];
        if ac {
            all.push("[ac]".to_string())
        }
        all.extend(mid.iter().cloned());
        if am {
            all.push("[am]".to_string())
        }
        inline_only += usize::from(mid.iter().all(|u| u.contains("[*:")));
        let helm = format!("PEPTIDE1{{{}}}$$$$V2.0", all.join("."));
        crate::monomer_libs::reset_test_state();
        let Ok(full) = crate::helm_build::structure(&helm, crate::monomers::global()) else {
            problems.push(format!("{helm}: does not build"));
            continue;
        };
        let want = inchi(&full);
        let pasted = match crate::residue_lib::paste(&helm, &Doc::default()) {
            Ok((d, _)) => d,
            Err(e) => {
                problems.push(format!("{helm}: paste: {e}"));
                continue;
            }
        };
        if inchi(&crate::labels::expanded(&pasted)) != want {
            problems.push(format!("{helm}: pasted another molecule"));
        }
        let mut copy = None;
        for (what, d) in [("paste", &pasted), ("atoms", &full)] {
            match copied(d) {
                Ok(h) if units(&h) == units(&helm) && crate::helm_build::structure(&h, crate::monomers::global()).is_ok_and(|b| inchi(&b) == want) => copy = copy.or(Some(h)),
                got => problems.push(format!("{helm}: {what} copied as {got:?}")),
            }
        }
        let Some(h) = copy else { continue };
        let residues = !crate::biopoly::chains(&pasted).is_empty();
        as_residues += usize::from(residues);
        if residues {
            let nodes = pasted.cdxml().matches(r#"NodeType="Monomer""#).count();
            if nodes != all.len() {
                problems.push(format!("{helm}: {nodes} monomer nodes for {} monomers", all.len()));
            }
        }
        let f = formula(&pasted);
        for ext in ["cdxml", "cdx"] {
            let bytes = crate::savefmt::encode(&pasted, ext, true, "").unwrap();
            crate::monomer_libs::reset_test_state();
            let r = if ext == "cdx" { Doc::from_cdx(&bytes) } else { Doc::parse(&String::from_utf8_lossy(&bytes), ext) };
            match r {
                Ok(r) if copied(&r).as_deref() == Ok(h.as_str()) && formula(&r) == f => {}
                Ok(r) => problems.push(format!("{helm} {ext}: reopened as {:?} {}", copied(&r), formula(&r))),
                Err(e) => problems.push(format!("{helm} {ext}: {e}")),
            }
        }
    }
    // Dipeptide shapes that are no chain of amino acids with free ends: an
    // amine that is not free, or an ester or N-alkyl amide at the end.
    let amines = ["CN(C)", "CC(=O)N(C)", "C[NH2+]", "O=C(OC)N(C)", "CCN(CC)", "CN"];
    let ends = ["O", "[O-]", "OC", "NC", "OCC", "N(C)C"];
    let sides = ["C", "CC(C)C", "Cc1ccccc1", "CCSC"];
    let mut small = 0;
    for _ in 0..rounds {
        let (amine, end) = loop {
            let (a, e) = (amines[g.below(amines.len())], ends[g.below(ends.len())]);
            // A free amine with a free acid is a dipeptide (X9b).
            if !(a == "CN" && matches!(e, "O" | "[O-]")) {
                break (a, e);
            }
        };
        let smi = format!("{amine}[C@@H]({})C(=O)N(C)[C@@H]({})C(=O){end}", sides[g.below(sides.len())], sides[g.below(sides.len())]);
        let Ok(d) = Doc::from_smiles(&smi) else { continue };
        small += 1;
        crate::monomer_libs::reset_test_state();
        let got = copied(&d);
        // An acetyl cap before the chain is a peptide (R21-1); every other
        // shape stays a small molecule.
        let capped = smi.starts_with("CC(=O)N(C)");
        if !capped && matches!(&got, Ok(h) if h.contains("[*:")) {
            problems.push(format!("{smi}: read as {got:?}"));
        }
    }
    crate::monomer_libs::reset_test_state();
    assert!(problems.is_empty(), "{} problems:\n{}", problems.len(), problems.iter().take(20).cloned().collect::<Vec<_>>().join("\n"));
    assert!(inline_only * 4 >= rounds && as_residues > 0 && small == rounds, "{inline_only} inline-only, {as_residues} as residues, {small} small");
}

/// R22-1 (X10a, X10b, X10c): random free phosphinic, phosphonic, sulfinic
/// and seleninic acids, their anions and thio forms; secondary phosphines,
/// arsines, sulfonium and S(=O)H centres written with their hydrogen in the
/// bracket (`C[P@H]Ph`); sulfoximines, sulfonimidamides and sulfonediimines
/// with ring groups, and secondary phosphine oxides. Each labelled centre
/// gets the other label in the mirror image, keeps its label when the atoms
/// are renumbered, through the molfile and through Bondpaper's own SMILES;
/// a marked hydrogen-bearing lone-pair centre is drawn with its H as an atom
/// and labelled; a four-ligand centre's stereo bonds are never a lone wedge
/// in a half circle of plain bonds or a wedge and hash across from each
/// other (what ChemScript reads as no configuration); and the InChI stays
/// the standard one (a free acid's mirror image has the same InChI, no
/// `/t`). `FUZZ_R22_1` sets the rounds (300 by default); with
/// `R22R_DUMP=<file>` the cases are written as `name<TAB>SMILES` for
/// `tests_r21_1::dump_cip_cases` and `tools/cs_cip.py` (2000 rounds:
/// 0 differences from ChemScript 23).
#[test]
fn review22_acids_hydrogen_centres_and_crossed_sulfoximines_follow_chemscript() {
    let rounds: usize = std::env::var("FUZZ_R22_1").ok().and_then(|v| v.parse().ok()).unwrap_or(300);
    let groups = ["C", "CC", "CCC", "C(C)C", "c1ccccc1", "c1ccc(C)cc1", "CC=C", "C(C)(C)C", "CCO", "CC#N", "CF", "C1CC1", "Cc1ccccc1", "C1CCCCC1", "c1ccncc1", "C1CCOCC1", "c1ccccc1C", "C([2H])([2H])[2H]"];
    let leading = ["C", "CC", "CCC", "CC(C)", "c1ccccc1", "Cc1ccc(cc1)", "C=CC", "CC(C)(C)", "OCC", "N#CC", "FC", "C1CC1", "c1ccccc1C", "C1CCCCC1", "c1ccncc1", "O1CCC(CC1)", "Cc1ccccc1", "[2H]C([2H])([2H])"];
    let hetero = ["OC", "OCC", "N(C)C", "NC", "Oc1ccccc1", "SC", "O", "[O-]", "N", "S", "[S-]", "O[2H]", "F"];
    let mut g = Rng(0x2222_0010);
    let pick = |g: &mut Rng, v: &[&'static str]| v[g.below(v.len())];
    let mirror = |d: &Doc| {
        let mut m = d.clone();
        for b in &mut m.bonds {
            b.2 = match b.2 {
                4 => 5,
                5 => 4,
                k => k,
            }
        }
        m
    };
    let label = |d: &Doc, i: usize| d.stereo().centres.iter().find(|c| c.0 == i).and_then(|c| c.1);
    let mut dump = String::new();
    let (mut problems, mut labelled, mut hydrogen) = (vec![], 0, 0);
    for round in 0..rounds {
        let mark = if g.below(2) == 0 { "@" } else { "@@" };
        let k = g.below(groups.len());
        let a = leading[k];
        let b = if g.below(5) == 0 { groups[k] } else { pick(&mut g, &groups) };
        let c = pick(&mut g, &groups);
        let (h1, h2) = (pick(&mut g, &hetero), pick(&mut g, &hetero));
        let kind = g.below(16);
        let smi = match kind {
            0 => format!("{a}[P{mark}](=O)(O){b}"),
            1 => format!("{a}[P{mark}](=O)({h1}){h2}"),
            2 => format!("{a}[S{mark}](=O){}", if g.below(3) == 0 { "[O-]" } else { "O" }),
            3 => format!("{a}[P{mark}](=S)({h1}){b}"),
            4 => format!("{a}[P{mark}H]{b}"),
            5 => format!("[P{mark}H]({b}){c}"),
            6 => format!("{a}[S{mark}H]=O"),
            7 => format!("{a}[As{mark}H]{b}"),
            8 => format!("{a}[S{mark}H+]{b}"),
            9 => format!("{a}[S{mark}](=O)(=N{b}){c}"),
            10 => format!("{a}[S{mark}](=N{b})(=N{c}){}", pick(&mut g, &groups)),
            11 => format!("{a}[S{mark}](=O)(=N{b}){h1}"),
            12 => format!("{a}O[P{mark}](=O)({h1}){c}"),
            13 => format!("{a}[Se{mark}](=O){}", if g.below(2) == 0 { "O" } else { "[O-]" }),
            14 => format!("{a}[P{mark}H](=O){b}"),
            _ => format!("{a}[P{mark}](=S)(S){b}"),
        };
        let Ok(d) = Doc::from_smiles(&smi) else {
            problems.push(format!("{smi}: not read"));
            continue;
        };
        let nbrs = |d: &Doc, i: usize| d.bonds.iter().filter(|k| k.0 == i || k.1 == i).map(|k| k.0 + k.1 - i).collect::<Vec<_>>();
        let Some(centre) = (0..d.atoms.len()).find(|&i| matches!(d.atoms[i].e.as_str(), "S" | "P" | "Se" | "As") && nbrs(&d, i).len() >= 3) else {
            problems.push(format!("{smi}: no centre drawn"));
            continue;
        };
        dump += &format!("x22_{round:04}\t{smi}\n");
        let got = label(&d, centre);
        // A hydrogen written in the bracket of a lone-pair centre is drawn.
        if matches!(kind, 4..=8) {
            hydrogen += 1;
            if !nbrs(&d, centre).iter().any(|&j| d.atoms[j].e == "H") {
                problems.push(format!("{smi}: H not drawn"))
            }
        }
        let Some(l) = got else { continue };
        labelled += 1;
        let other = if l == 'R' { 'S' } else { 'R' };
        if label(&mirror(&d), centre) != Some(other) {
            problems.push(format!("{smi}: mirror image not {other}"))
        }
        let n = d.atoms.len();
        let mut perm: Vec<usize> = (0..n).collect();
        for i in (1..n).rev() {
            perm.swap(i, g.below(i + 1));
        }
        let order: Vec<usize> = (0..d.bonds.len()).rev().collect();
        if label(&review20r_permuted(&d, &perm, &order), perm[centre]) != Some(l) {
            problems.push(format!("{smi}: renumbered"))
        }
        let back = Doc::parse(&d.to_mol().unwrap(), "mol").unwrap();
        if label(&back, centre) != Some(l) {
            problems.push(format!("{smi}: molfile"))
        }
        match d.smiles().map(|s| (Doc::from_smiles(&s), s)) {
            Ok((Ok(r), s)) => {
                let theirs: Vec<char> = r.stereo().centres.iter().filter(|c| r.atoms[c.0].e == d.atoms[centre].e && c.1.is_some()).filter_map(|c| c.1).collect();
                if theirs != [l] {
                    problems.push(format!("{smi}: own SMILES {s} gives {theirs:?}"))
                }
            }
            _ => problems.push(format!("{smi}: own SMILES")),
        }
        // No stereo bond layout ChemScript reads as no configuration.
        let around = nbrs(&d, centre);
        if around.len() == 4 {
            let angle = |j: usize| {
                let v = d.atoms[j].p - d.atoms[centre].p;
                v.y.atan2(v.x).to_degrees().rem_euclid(360.)
            };
            let stereo: Vec<usize> = d.bonds.iter().filter(|b| b.0 == centre && matches!(b.2, 4 | 5)).map(|b| b.1).collect();
            let gap = |x: f32, y: f32| {
                let t = (x - y).rem_euclid(360.);
                t.min(360. - t)
            };
            let bad = match stereo[..] {
                [w] => {
                    let mut rest: Vec<f32> = around.iter().filter(|&&j| j != w).map(|&j| angle(j)).collect();
                    rest.sort_by(f32::total_cmp);
                    (0..3).any(|i| (rest[(i + 1) % 3] - rest[i]).rem_euclid(360.) >= 170.)
                }
                [x, y] => gap(angle(x), angle(y)) >= 150.,
                _ => false,
            };
            if bad {
                problems.push(format!("{smi}: ambiguous stereo bonds {stereo:?}"))
            }
        }
        // Standard InChI: a free acid (two terminal O/S of one element,
        // one carrying the H) has no /t, so both mirror images share it.
        let terminal: Vec<usize> = around.iter().copied().filter(|&j| matches!(d.atoms[j].e.as_str(), "O" | "S" | "Se") && nbrs(&d, j).iter().all(|&x| x == centre || d.atoms[x].e == "H")).collect();
        let v = d.valences();
        let acid = terminal.iter().any(|&x| terminal.iter().any(|&y| y != x && d.atoms[x].e == d.atoms[y].e && (d.hydrogens(y, v[y]) > 0 || nbrs(&d, y).len() > 1)));
        if acid {
            match (crate::inchi::inchi(&d), crate::inchi::inchi(&mirror(&d))) {
                (Ok(x), Ok(y)) if x == y && !x.contains("/t") => {}
                (x, y) => problems.push(format!("{smi}: acid InChI {x:?} / {y:?}")),
            }
        }
    }
    if let Ok(f) = std::env::var("R22R_DUMP") {
        std::fs::write(f, dump).unwrap();
    }
    assert!(problems.is_empty(), "{} of {rounds}:\n{}", problems.len(), problems.iter().take(20).cloned().collect::<Vec<_>>().join("\n"));
    assert!(labelled > rounds / 3 && hydrogen > rounds / 8, "{labelled} labelled, {hydrogen} with H");
}

/// Review-22 (R22-1, X9b): the ACE inhibitors and hydantoin are no
/// peptides. Ramipril, perindopril, trandolapril, quinapril, moexipril,
/// imidapril, spirapril, ramiprilat and perindoprilat (an amine carrying a
/// 1-carboxyalkyl group, the other half a bicyclic or ring amino acid of no
/// library monomer) were read by Copy As HELM as chains of two inline
/// residues once a chain of inline residues only could start at a free
/// amine; hydantoin was a cyclic `PEPTIDE1{G.[[*:1]NC([*:2])=O]}`. The
/// dictionary's ACE inhibitors built on a library proline (enalapril,
/// lisinopril) are read as before, and so are inline-only chains starting
/// at an NH2, an N-methyl, an N-ethyl or a ring amine.
#[test]
fn review22_ace_inhibitors_and_hydantoin_stay_small_molecules() {
    use crate::tests_r21_1::{copied, NME_LEU};
    crate::monomer_libs::reset_test_state();
    for (name, smi) in [
        ("ramipril", "CCOC(=O)[C@H](CCc1ccccc1)N[C@@H](C)C(=O)N1[C@H]2CCC[C@H]2C[C@H]1C(O)=O"),
        ("perindopril", "CCC[C@H](N[C@@H](C)C(=O)N1[C@H]2CCCC[C@H]2C[C@H]1C(O)=O)C(=O)OCC"),
        ("trandolapril", "CCOC(=O)[C@H](CCc1ccccc1)N[C@@H](C)C(=O)N1[C@H]2CCCC[C@@H]2C[C@H]1C(O)=O"),
        ("quinapril", "CCOC(=O)[C@H](CCc1ccccc1)N[C@@H](C)C(=O)N1Cc2ccccc2C[C@H]1C(O)=O"),
        ("moexipril", "CCOC(=O)[C@H](CCc1ccccc1)N[C@@H](C)C(=O)N1Cc2cc(OC)c(OC)cc2C[C@H]1C(O)=O"),
        ("imidapril", "CCOC(=O)[C@H](CCc1ccccc1)N[C@@H](C)C(=O)N1[C@H](C(O)=O)CN(C)C1=O"),
        ("spirapril", "CCOC(=O)[C@H](CCc1ccccc1)N[C@@H](C)C(=O)N1CC2(C[C@H]1C(O)=O)SCCS2"),
        ("ramiprilat", "OC(=O)[C@H](CCc1ccccc1)N[C@@H](C)C(=O)N1[C@H]2CCC[C@H]2C[C@H]1C(O)=O"),
        ("perindoprilat", "CCC[C@H](N[C@@H](C)C(=O)N1[C@H]2CCCC[C@H]2C[C@H]1C(O)=O)C(=O)O"),
        ("N-benzyl", "C(c1ccccc1)N[C@@H](C)C(=O)N[C@@H](CCC)C(=O)O"),
        ("N-hydroxyethyl", "OCCN[C@@H](C)C(=O)N[C@@H](CCC)C(=O)O"),
        ("hydantoin", "O=C1CNC(=O)N1"),
        ("5,5-dimethylhydantoin", "CC1(C)NC(=O)NC1=O"),
    ] {
        let d = Doc::from_smiles(smi).unwrap();
        let got = copied(&d);
        assert!(got.is_err(), "{name}: read as {got:?}");
    }
    for name in ["ramipril", "hydantoin"] {
        let d = Doc::from_smiles(crate::names::lookup(name).unwrap()).unwrap();
        assert!(copied(&d).is_err(), "dictionary {name}");
    }
    // Still read: Pro-based ACE inhibitors (a library residue beside), and
    // inline-only chains from an NH2, N-Me, N-Et or ring amine.
    for name in ["enalapril", "lisinopril"] {
        let d = Doc::from_smiles(crate::names::lookup(name).unwrap()).unwrap();
        assert!(copied(&d).is_ok_and(|h| h.contains(".P}")), "dictionary {name}");
    }
    for first in ["[CC[C@H](N[*:1])C([*:2])=O]", "[CCN([*:1])[C@@H](CC(C)C)C([*:2])=O]", "[FC1(F)C[C@@H](C([*:2])=O)N([*:1])C1]", "[C1CC[C@@H](C([*:2])=O)N([*:1])C1C]"] {
        let helm = format!("PEPTIDE1{{{first}.{NME_LEU}}}$$$$V2.0");
        let full = crate::helm_build::structure(&helm, crate::monomers::global()).unwrap();
        let want = crate::inchi::inchi(&full).unwrap();
        let h = copied(&full).unwrap_or_else(|e| panic!("{helm}: {e}"));
        assert!(h.starts_with("PEPTIDE1{[") && h.matches("].[").count() == 1 && !h.contains('|'), "{helm}: {h}");
        assert_eq!(crate::inchi::inchi(&crate::helm_build::structure(&h, crate::monomers::global()).unwrap()).unwrap(), want, "{helm}: {h}");
    }
}

/// Review-22 mutation fuzz of the X9b guard: random dipeptide shapes whose
/// two halves are no library amino acids, with a free acid end. The amine's
/// other group decides: none, a methyl, an ethyl, a propyl or an isopropyl
/// (a chain, read back as the same molecule) or a carboxyalkyl, an
/// ester-bearing alkyl, a benzyl, a hydroxyethyl, an aminoethyl or an
/// allyl (a small molecule, never read as a peptide). `FUZZ_R22_1` sets
/// the rounds (200 by default).
#[test]
fn review22_amine_groups_decide_inline_only_chains() {
    use crate::tests_r21_1::copied;
    let rounds: usize = std::env::var("FUZZ_R22_1").ok().and_then(|v| v.parse().ok()).unwrap_or(200);
    let chain_groups = ["", "C", "CC", "CCC", "CC(C)"];
    let small_groups = ["OC(=O)C(CCc1ccccc1)", "CCOC(=O)C(CCC)", "c1ccccc1C", "OCC", "NCC", "C=CC", "N#CC", "FC(F)(F)C"];
    let sides = ["CC", "CCC", "CC1CCCCC1", "C(C)(C)C", "CCOC", "CC1CC1"];
    let seconds = ["N[C@@H]({s})C(=O)O", "N(C)[C@@H]({s})C(=O)O", "N1[C@H]2CCC[C@H]2C[C@H]1C(=O)O", "N1Cc2ccccc2C[C@H]1C(=O)O", "N[C@@H]({s})C(N)=O"];
    let mut g = Rng(0x2222_0300);
    let mut problems = vec![];
    let (mut chains, mut small) = (0, 0);
    for _ in 0..rounds {
        let chain = g.below(2) == 0;
        let group = if chain { chain_groups[g.below(chain_groups.len())] } else { small_groups[g.below(small_groups.len())] };
        let s1 = sides[g.below(sides.len())];
        let second = seconds[g.below(seconds.len())].replace("{s}", sides[g.below(sides.len())]);
        let smi = format!("{group}N[C@@H]({s1})C(=O){second}");
        let Ok(d) = Doc::from_smiles(&smi) else {
            problems.push(format!("{smi}: not read"));
            continue;
        };
        crate::monomer_libs::reset_test_state();
        let got = copied(&d);
        if !chain {
            small += 1;
            if got.is_ok() {
                problems.push(format!("{smi}: read as {got:?}"));
            }
            continue;
        }
        // A chain: when read, it builds the same molecule and has two
        // inline residues (and an `[am]` for the primary amide).
        let Ok(h) = got else { continue };
        chains += 1;
        let want = crate::inchi::inchi(&d).unwrap();
        match crate::helm_build::structure(&h, crate::monomers::global()) {
            Ok(b) if crate::inchi::inchi(&b).as_deref() == Ok(want.as_str()) => {}
            _ => problems.push(format!("{smi}: {h} is another molecule")),
        }
    }
    crate::monomer_libs::reset_test_state();
    assert!(problems.is_empty(), "{} problems:\n{}", problems.len(), problems.iter().take(20).cloned().collect::<Vec<_>>().join("\n"));
    assert!(chains * 6 >= rounds && small * 4 >= rounds, "{chains} chains, {small} small");
}

/// Review-22: Copy As SMILES of a wedged free phosphinic or sulfinic-type
/// acid whose configuration is a ring's cis/trans (no R/S for Bondpaper, r/s
/// for ChemScript, no InChI centre: its two oxygens are one mobile-H group)
/// dropped the marks of the acid and of its ring partner, so cis and trans
/// copied as the same `CC(C1)CCP(C1)(=O)O`. Both are marked now, cis and
/// trans copy differently, and each copy reads back as itself (ChemScript
/// 23 labels the copies as it labels the drawings: P r/s, C r/s). An
/// open-chain acid and the 1,4-dimethyl analogue copy as before.
#[test]
fn review22_ring_acids_keep_their_cis_trans_in_smiles() {
    let marks = |s: &str| s.matches('@').count() - s.matches("@@").count();
    for (cis, trans) in [
        ("C[C@H]1CC[P@](=O)(O)CC1", "C[C@H]1CC[P@@](=O)(O)CC1"),
        ("C[C@H]1CC[P@](=S)(S)CC1", "C[C@H]1CC[P@@](=S)(S)CC1"),
        ("C[C@H]1CC[P@](=O)(O)C1C", "C[C@H]1CC[P@@](=O)(O)C1C"),
    ] {
        let a = Doc::from_smiles(cis).unwrap().smiles().unwrap();
        let b = Doc::from_smiles(trans).unwrap().smiles().unwrap();
        assert_ne!(a, b, "{cis} / {trans}");
        for (s, own) in [(cis, &a), (trans, &b)] {
            assert!(marks(own) >= 2, "{s}: {own}");
            assert_eq!(Doc::from_smiles(own).unwrap().smiles().as_ref(), Ok(own), "{s}: {own} reads back otherwise");
        }
    }
    // Unchanged: an open-chain acid and the carbon analogue.
    assert_eq!(Doc::from_smiles("C[P@@](=O)(O)CC").unwrap().smiles().unwrap(), "C[P@@](=O)(O)CC");
    assert_eq!(Doc::from_smiles("C[C@H]1CC[C@@H](C)CC1").unwrap().smiles().unwrap().matches('@').count(), Doc::from_smiles("C[C@H]1CC[C@@H](C)CC1").unwrap().smiles().unwrap().matches('@').count());
    assert_eq!(Doc::from_smiles("CP(=O)(O)C").unwrap().smiles().unwrap(), "CP(=O)(O)C");
}

/// Review-22: Copy As SMILES never starts at a marked P, As, N+, S or Se
/// centre with four drawn neighbours. ChemScript 23 reads such a first atom
/// (`[P@@](=O)(OC)(C)CC`, `[P@@](=O)(O)(C)CC`, `[N@@+]([O-])(C)(CC)CCC`) as
/// the other configuration, while its first C or Si atoms read as
/// OpenSMILES says; a drawing whose P came first was copied so (the
/// drawing's own atom order decides the start). The copy keeps the labels
/// and is still read back as the same configuration by Bondpaper.
#[test]
fn review22_four_ligand_heteroatom_centres_are_never_written_first() {
    for smi in [
        "[P@@](=O)(OC)(C)CC",
        "[P@@](=O)(O)(C)CC",
        "[P@@](=O)(C)(O)CC",
        "[P@@](=S)(O)(C)CC",
        "[P@](C)(=O)(O)CC",
        "[N@@+]([O-])(C)(CC)CCC",
        "[S@](=O)(=NC)(C)CC",
        "[As@@](=O)(OC)(C)CC",
    ] {
        let d = Doc::from_smiles(smi).unwrap();
        let labels = crate::tests_r21_1::labels(&d);
        assert!(!labels.is_empty(), "{smi}: no label");
        let out = d.smiles().unwrap();
        assert!(!["[P", "[N", "[S", "[As"].iter().any(|p| out.starts_with(p)), "{smi}: {out}");
        let back = Doc::from_smiles(&out).unwrap();
        let kinds = |l: &str| {
            let mut v: Vec<String> = l.split(' ').map(|x| x.chars().filter(|c| !c.is_ascii_digit()).collect()).collect();
            v.sort();
            v
        };
        assert_eq!(kinds(&crate::tests_r21_1::labels(&back)), kinds(&labels), "{smi}: {out}");
    }
    // A first carbon or silicon centre is written as before.
    assert_eq!(Doc::from_smiles("[C@@](F)(O)(C)CC").unwrap().smiles().unwrap(), "[C@@](F)(O)(C)CC");
}

/// Review of round 23 (R23-0): random strands (LNA, MOE, 2'-OMe, DNA and
/// RNA units, phosphorothioates) and peptides (linear, head-to-tail and
/// disulfide rings) pasted at random label sizes and cleaned up expand to
/// the same layout, bit for bit, whether `expansion_layout::flip_branches`
/// keeps its grid, branches and clash scan between rounds or rebuilds them
/// every round as before; their CDXML is the same either way, and a second
/// CDXML (the label nodes' expansion now made only when needed) is the same
/// as the first. `FUZZ_R23_0` sets the rounds (24 by default).
#[test]
fn review23_kept_flip_state_changes_no_expansion_layout() {
    crate::monomer_libs::reset_test_state();
    crate::tests_r15_3::install();
    let rounds: usize = std::env::var("FUZZ_R23_0").ok().and_then(|v| v.parse().ok()).unwrap_or(24);
    let nucleotides = ["[LR](A)[sP]", "[LR](G)P", "[MOE]([5meC])P", "[MOE](T)[sP]", "R(U)[sP]", "[dR](T)P", "[mR](G)P", "R(A)P", "[dR](C)[sP]"];
    let residues = ["A", "G", "L", "K", "F", "[dA]", "[Aib]", "P", "S", "V", "W", "Y"];
    let sizes = [0.0f32, 0.01, 1., 7., 10., 14., 72., 400., f32::NAN, 1e7, 1e30];
    let mut g = Rng(0x2323_0000);
    let (mut laid, mut compared) = (0, 0);
    for round in 0..rounds {
        let helm = match g.below(3) {
            0 => {
                let n = 2 + g.below(14);
                let mut u: Vec<&str> = (0..n).map(|_| nucleotides[g.below(nucleotides.len())]).collect();
                u.push(["R(A)", "[LR](T)", "[dR](G)"][g.below(3)]);
                format!("RNA1{{{}}}$$$$V2.0", u.join("."))
            }
            1 => {
                let n = 5 + g.below(10);
                let u: Vec<&str> = (0..n).map(|_| residues[g.below(residues.len())]).collect();
                format!("PEPTIDE1{{{}}}$PEPTIDE1,PEPTIDE1,{n}:R2-1:R1$$$V2.0", u.join("."))
            }
            _ => {
                let n = 4 + g.below(10);
                let mut u: Vec<&str> = (0..n).map(|_| residues[g.below(residues.len())]).collect();
                let (a, b) = (g.below(n / 2), n / 2 + g.below(n - n / 2));
                u[a] = "C";
                u[b] = "C";
                format!("PEPTIDE1{{{}}}$PEPTIDE1,PEPTIDE1,{}:R3-{}:R3$$$V2.0", u.join("."), a + 1, b + 1)
            }
        };
        let size = sizes[g.below(sizes.len())];
        let Some(mut d) = crate::tests_r23_0::pasted(&helm, size) else { continue };
        let _ = crate::biopoly::clean_up(&mut d);
        let fast = crate::expansion_layout::with_reference(false, || crate::residue_export::configured(&d).map(|x| crate::tests_r23_0::exact(&x.0)));
        let slow = crate::expansion_layout::with_reference(true, || crate::residue_export::configured(&d).map(|x| crate::tests_r23_0::exact(&x.0)));
        assert_eq!(fast, slow, "round {round} {helm} size {size}: expansion layout");
        laid += usize::from(fast.is_some());
        let a = crate::expansion_layout::with_reference(false, || d.cdxml());
        let b = crate::expansion_layout::with_reference(true, || d.cdxml());
        assert!(a == b, "round {round} {helm} size {size}: CDXML");
        assert!(d.cdxml() == a, "round {round} {helm} size {size}: second CDXML");
        compared += 1;
    }
    eprintln!("R23-0 fuzz: {compared} compared, {laid} expanded");
    assert!(compared * 2 >= rounds, "{compared} of {rounds}");
    crate::monomer_libs::reset_test_state();
}

/// R23-1 (X9d) fuzz: random chains of one to four inline residues (no
/// library residue), with or without `[ac]` / `[am]` (one residue only
/// between both caps), pasted: each copies back as its units and InChI, is
/// saved as one `Monomer` node per HELM unit and nothing else, and its
/// CDXML and CDX reopen as the same HELM, InChI and formula and save in the
/// same form again. Random N-acyl amino amides and acids that are no capped
/// residue (another acyl, an ester or N-alkyl amide end, a β-amine, one
/// cap only) are never saved as monomers. `FUZZ_R23_1` sets the rounds (40
/// by default).
#[test]
fn review23_inline_only_chains_save_as_monomer_nodes() {
    use crate::tests_r21_1::{copied, HCHA, NME_ALA, NME_GLN, NME_LEU};
    let rounds: usize = std::env::var("FUZZ_R23_1").ok().and_then(|v| v.parse().ok()).unwrap_or(40);
    let units = |helm: &str| -> Vec<String> {
        let h = crate::helm::Helm::parse(helm).unwrap();
        h.polymers[0].expanded(crate::helm_build::MAX_MONOMERS).unwrap().iter().map(|e| if e.id.contains("[*:") { "*".into() } else { e.id.clone() }).collect()
    };
    let inchi = |d: &Doc| crate::inchi::inchi(d).unwrap_or_else(|e| format!("ERR {e}"));
    let formula = |d: &Doc| crate::labels::expanded(d).analyze().formula();
    let nodes = |d: &Doc| crate::tests_r23_1::top_nodes(&d.cdxml());
    let inline = [NME_ALA, NME_LEU, HCHA, NME_GLN, "[CCC[C@H](N(C)[*:1])C([*:2])=O]", "[CCN([*:1])[C@@H](CC(C)C)C([*:2])=O]"];
    let mut g = Rng(0x2323_0001);
    let mut problems = vec![];
    let (mut chains, mut single) = (0, 0);
    for _ in 0..rounds {
        let n = 1 + g.below(4);
        let (ac, am) = if n == 1 { (true, true) } else { (g.below(2) == 0, g.below(2) == 0) };
        let mut all = vec![];
        if ac {
            all.push("[ac]".to_string())
        }
        all.extend((0..n).map(|_| inline[g.below(inline.len())].to_string()));
        if am {
            all.push("[am]".to_string())
        }
        let helm = format!("PEPTIDE1{{{}}}$$$$V2.0", all.join("."));
        crate::monomer_libs::reset_test_state();
        let Ok(full) = crate::helm_build::structure(&helm, crate::monomers::global()) else {
            problems.push(format!("{helm}: does not build"));
            continue;
        };
        let want = inchi(&full);
        let Ok((d, _)) = crate::residue_lib::paste(&helm, &Doc::default()) else {
            problems.push(format!("{helm}: no paste"));
            continue;
        };
        let h = match copied(&d) {
            Ok(h) if units(&h) == units(&helm) && crate::helm_build::structure(&h, crate::monomers::global()).is_ok_and(|b| inchi(&b) == want) => h,
            got => {
                problems.push(format!("{helm}: copied as {got:?}"));
                continue;
            }
        };
        chains += 1;
        single += usize::from(n == 1);
        let top = nodes(&d);
        if top.len() != all.len() || top.iter().any(|t| t != "Monomer") {
            problems.push(format!("{helm}: saved as {top:?}"));
        }
        let f = formula(&d);
        for ext in ["cdxml", "cdx"] {
            let bytes = crate::savefmt::encode(&d, ext, true, "").unwrap();
            crate::monomer_libs::reset_test_state();
            let r = if ext == "cdx" { Doc::from_cdx(&bytes) } else { Doc::parse(&String::from_utf8_lossy(&bytes), ext) };
            match r {
                Ok(r) if copied(&r).as_deref() == Ok(h.as_str()) && formula(&r) == f && inchi(&crate::labels::expanded(&r)) == want => {
                    if nodes(&r).len() != all.len() {
                        problems.push(format!("{helm} {ext}: second save {:?}", nodes(&r)));
                    }
                }
                Ok(r) => problems.push(format!("{helm} {ext}: reopened as {:?} {}", copied(&r), formula(&r))),
                Err(e) => problems.push(format!("{helm} {ext}: {e}")),
            }
        }
    }
    // Shapes that are no chain of inline residues only.
    let starts = ["CCC(=O)N(C)", "c1ccccc1C(=O)N(C)", "CC(C)(C)OC(=O)N(C)", "CC(=O)N(C)", "CC(=O)NC", "CN"];
    let ends = ["C(N)=O", "C(=O)NC", "C(=O)OC", "C(=O)O", "CC(N)=O"];
    let sides = ["C", "CC(C)C", "CCC(N)=O", "C1CCCCC1"];
    let mut small = 0;
    for _ in 0..rounds {
        let (s, e) = loop {
            let (s, e) = (starts[g.below(starts.len())], ends[g.below(ends.len())]);
            // An acetyl on an α-amino acid amide is `[ac].[X].[am]`.
            if !(s.starts_with("CC(=O)N") && e == "C(N)=O") {
                break (s, e);
            }
        };
        let side = sides[g.below(sides.len())];
        let smi = format!("{s}[C@@H]({side}){e}");
        let Ok(d) = Doc::from_smiles(&smi) else { continue };
        small += 1;
        crate::monomer_libs::reset_test_state();
        let top = nodes(&d);
        if top.iter().any(|t| t == "Monomer") {
            problems.push(format!("{smi}: saved as {top:?}"));
        }
    }
    crate::monomer_libs::reset_test_state();
    assert!(problems.is_empty(), "{} problems:\n{}", problems.len(), problems.iter().take(20).cloned().collect::<Vec<_>>().join("\n"));
    assert!(chains == rounds && single > 0 && small == rounds, "{chains} chains, {single} single, {small} small");
}

/// Review of round 23 (X9d): Copy As HELM reads many peptidomimetic drugs
/// and protected peptides drawn as atoms as chains of inline units only
/// (bortezomib as `[pyrazinoyl].[Phe-boroLeu]`, saquinavir, boceprevir,
/// telaprevir); `inline_chain::inline_only` saved all of them as monomer
/// nodes, so ChemDraw opened a drug as a biopolymer. Only chains whose
/// every inline unit is an α-amino acid (N-alkyl or free amine at the
/// start, `[*:2]` or a free acid at the end) are now. 40+ drugs keep their
/// atoms, alone and together on one page (the save stays quick), and random
/// N-acyl, N-sulfonyl, Boc and Cbz peptides with ester, nitrile, boronic,
/// ketone, alcohol or N-alkyl amide ends are never saved as monomers; a
/// random chain of N-alkyl amino acids with a free amine and an acid or
/// aldehyde end (as a pasted chain ends) still is, and reopens as the same
/// molecule. `FUZZ_R23_REVIEW` sets the rounds (200 by default).
#[test]
fn review23_peptidomimetic_drugs_are_never_saved_as_monomers() {
    const DRUGS: &[(&str, &str)] = &[
        ("bortezomib", "CC(C)C[C@@H](NC(=O)[C@H](Cc1ccccc1)NC(=O)c1cnccn1)B(O)O"),
        ("ixazomib", "CC(C)C[C@@H](NC(=O)CNC(=O)c1cc(Cl)ccc1Cl)B(O)O"),
        ("carfilzomib", "CC(C)C[C@H](NC(=O)[C@H](Cc1ccccc1)NC(=O)[C@H](CC(C)C)NC(=O)[C@H](CCc1ccccc1)NC(=O)CN1CCOCC1)C(=O)[C@@]1(C)CO1"),
        ("saquinavir", "CC(C)(C)NC(=O)[C@@H]1C[C@@H]2CCCC[C@@H]2CN1C[C@@H](O)[C@H](Cc1ccccc1)NC(=O)[C@H](CC(N)=O)NC(=O)c1ccc2ccccc2n1"),
        ("atazanavir", "COC(=O)N[C@H](C(=O)N[C@@H](Cc1ccccc1)[C@@H](O)CN(Cc1ccc(cc1)-c1ccccn1)NC(=O)[C@@H](NC(=O)OC)C(C)(C)C)C(C)(C)C"),
        ("ritonavir", "CC(C)[C@H](NC(=O)N(C)Cc1csc(n1)C(C)C)C(=O)N[C@@H](C[C@@H](O)[C@H](Cc1ccccc1)NC(=O)OCc1cncs1)Cc1ccccc1"),
        ("lopinavir", "CC(C)[C@H](N1CCCNC1=O)C(=O)N[C@@H](C[C@H](O)[C@H](Cc1ccccc1)NC(=O)COc1c(C)cccc1C)Cc1ccccc1"),
        ("boceprevir", "CC(C)(C)NC(=O)N[C@H](C(=O)N1C[C@H]2[C@@H]([C@H]1C(=O)NC(CC1CCC1)C(=O)C(N)=O)C2(C)C)C(C)(C)C"),
        ("nirmatrelvir", "CC1([C@@H]2[C@H]1[C@H](N(C2)C(=O)[C@H](C(C)(C)C)NC(=O)C(F)(F)F)C(=O)N[C@@H](C[C@@H]3CCNC3=O)C#N)C"),
        ("sitagliptin", "N[C@@H](CC(=O)N1CCn2c(C1)nnc2C(F)(F)F)Cc1cc(F)c(F)cc1F"),
        ("saxagliptin", "N[C@H](C(=O)N1[C@H]2C[C@H]2C[C@H]1C#N)C12CC3CC(CC(O)(C3)C1)C2"),
        ("vildagliptin", "N#C[C@@H]1CCCN1C(=O)CNC12CC3CC(CC(O)(C3)C1)C2"),
        ("captopril", "C[C@H](CS)C(=O)N1CCC[C@H]1C(O)=O"),
        ("lisinopril", "NCCCC[C@H](N[C@@H](CCc1ccccc1)C(O)=O)C(=O)N1CCC[C@H]1C(O)=O"),
        ("enalapril", "CCOC(=O)[C@H](CCc1ccccc1)N[C@@H](C)C(=O)N1CCC[C@H]1C(O)=O"),
        ("acetylcysteine", "CC(=O)N[C@@H](CS)C(O)=O"),
        ("glutathione", "N[C@@H](CCC(=O)N[C@@H](CS)C(=O)NCC(O)=O)C(O)=O"),
        ("carnosine", "NCCC(=O)N[C@@H](Cc1cnc[nH]1)C(O)=O"),
        ("neotame", "CC(C)(C)CCN[C@@H](CC(O)=O)C(=O)N[C@@H](Cc1ccccc1)C(=O)OC"),
        ("alitame", "C[C@@H](C(=O)NC1C(C)(C)SC1(C)C)NC(=O)[C@@H](N)CC(O)=O"),
        ("valaciclovir", "CC(C)[C@H](N)C(=O)OCCOCn1cnc2c1nc(N)[nH]c2=O"),
        ("ubenimex", "CC(C)C[C@H](NC(=O)[C@@H](O)[C@H](N)Cc1ccccc1)C(O)=O"),
        ("cilastatin", "CC1(C)C[C@@H]1C(=O)N/C(=C\\CCCCSC[C@H](N)C(O)=O)C(O)=O"),
        ("methotrexate", "CN(Cc1cnc2nc(N)nc(N)c2n1)c1ccc(cc1)C(=O)N[C@@H](CCC(O)=O)C(O)=O"),
        ("aliskiren", "COCCCOc1cc(C[C@@H](C[C@H](N)[C@@H](O)C[C@@H](C(C)C)C(=O)NCC(C)(C)C(N)=O)C(C)C)ccc1OC"),
        ("sacubitril", "CCOC(=O)[C@H](C)C[C@@H](Cc1ccc(cc1)-c1ccccc1)NC(=O)CCC(O)=O"),
        ("daclatasvir", "COC(=O)N[C@@H](C(C)C)C(=O)N1CCC[C@H]1c1ncc([nH]1)-c1ccc(cc1)-c1ccc(cc1)-c1cnc([nH]1)[C@@H]1CCCN1C(=O)[C@@H](NC(=O)OC)C(C)C"),
        ("ampicillin", "CC1(C)S[C@@H]2[C@H](NC(=O)[C@H](N)c3ccccc3)C(=O)N2[C@H]1C(O)=O"),
        ("cefalexin", "CC1=C(N2[C@@H](SC1)[C@H](NC(=O)[C@H](N)c1ccccc1)C2=O)C(O)=O"),
        ("thalidomide", "O=C1CCC(N2C(=O)c3ccccc3C2=O)C(=O)N1"),
        ("lacosamide", "COC[C@@H](NC(C)=O)C(=O)NCc1ccccc1"),
        ("levetiracetam", "CC[C@H](C(N)=O)N1CCCC1=O"),
        ("aspartame", "COC(=O)[C@H](Cc1ccccc1)NC(=O)[C@@H](N)CC(=O)O"),
        ("mmae", "CC[C@H](C)[C@@H]([C@@H](CC(=O)N1CCC[C@H]1[C@H](OC)[C@@H](C)C(=O)N[C@H](C)[C@@H](O)c1ccccc1)OC)N(C)C(=O)[C@@H](NC(=O)[C@H](C(C)C)NC)C(C)C"),
        ("perindopril", "CCC[C@H](N[C@@H](C)C(=O)N1[C@H]2CCCC[C@H]2C[C@H]1C(O)=O)C(=O)OCC"),
        ("telaprevir", "CCC[C@H](NC(=O)[C@@H]1[C@H]2CCC[C@H]2CN1C(=O)[C@@H](NC(=O)[C@@H](NC(=O)c1cnccn1)C1CCCCC1)C(C)(C)C)C(=O)C(=O)NC1CC1"),
        ("zofenopril", "C[C@H](CSC(=O)c1ccccc1)C(=O)N1C[C@H](Sc2ccccc2)C[C@H]1C(O)=O"),
        ("bivalirudin_frag", "N[C@H](Cc1ccccc1)C(=O)N1CCC[C@H]1C(=O)N[C@@H](CCCNC(N)=N)C(=O)N1CCC[C@H]1C(O)=O"),
        ("pomalidomide", "Nc1cccc2C(=O)N(C3CCC(=O)NC3=O)C(=O)c12"),
        ("penicillin_g", "CC1(C)S[C@@H]2[C@H](NC(=O)Cc3ccccc3)C(=O)N2[C@H]1C(O)=O"),
        ("oseltamivir", "CCOC(=O)C1=C[C@@H](OC(CC)CC)[C@H](NC(C)=O)[C@@H](N)C1"),
        ("ac_leu_nh2_like", "CC(=O)N[C@@H](CC(C)C)C(N)=O"),
        ("nme_dipeptide_amide", "CN[C@@H](C)C(=O)N(C)[C@@H](CC(C)C)C(N)=O"),
        ("dipeptide_ester_boc", "CC(C)(C)OC(=O)N(C)[C@@H](C)C(=O)N(C)[C@@H](CC(C)C)C(=O)OC"),
    ];
    crate::monomer_libs::reset_test_state();
    let mono = |xml: &str| xml.matches(r#"NodeType="Monomer""#).count();
    let mut bad = vec![];
    let mut page = Doc::default();
    for (name, smi) in DRUGS {
        let d = Doc::from_smiles(smi).unwrap_or_else(|e| panic!("{name}: {e}"));
        if mono(&d.cdxml()) > 0 {
            bad.push(format!("{name}: saved as monomers ({:?})", crate::tests_r21_1::copied(&d)));
        }
        let (off, dx) = (page.atoms.len(), page.bounds().1.x + 100.);
        page.atoms.extend(d.atoms.into_iter().map(|mut a| {
            a.p.x += dx;
            a
        }));
        page.bonds.extend(d.bonds.into_iter().map(|mut b| {
            b.0 += off;
            b.1 += off;
            b
        }));
    }
    let t = std::time::Instant::now();
    let xml = page.cdxml();
    assert!(t.elapsed().as_secs() < 10, "{:?}", t.elapsed());
    assert_eq!(mono(&xml), 0, "drugs on one page");
    let rounds: usize = std::env::var("FUZZ_R23_REVIEW").ok().and_then(|v| v.parse().ok()).unwrap_or(200);
    let mut g = Rng(0x2323_5ca1);
    let starts = ["", "", "CC(=O)", "CCC(=O)", "c1ccccc1C(=O)", "CC(C)(C)OC(=O)", "O=C(OCc1ccccc1)", "CS(=O)(=O)", "n1ccncc1C(=O)"];
    let nsub = ["N", "N(C)", "N(CC)", "N(C(C)C)"];
    let sides = ["C", "CC(C)C", "C(C)C", "CCC(N)=O", "C1CCCCC1", "Cc1ccccc1", "CCSC", "CO", "C(C)(C)C", "CCCCN", "CC(=O)O"];
    let ends = ["C(=O)O", "C(=O)O", "C(=O)NC", "C(=O)OC", "C(=O)N(C)C", "C#N", "B(O)O", "C(=O)C", "CO", "C(=O)NCc1ccccc1", "C(=O)C(N)=O", "C=O"];
    let (mut chains, mut small) = (0, 0);
    for _ in 0..rounds {
        let (s, e) = (starts[g.below(starts.len())], ends[g.below(ends.len())]);
        let n = 2 + g.below(3);
        let mut smi = s.to_string();
        for k in 0..n {
            let chir = ["[C@@H]", "[C@H]"][g.below(2)];
            smi += &format!("{}{chir}({})", nsub[g.below(nsub.len())], sides[g.below(sides.len())]);
            if k + 1 < n {
                smi += "C(=O)";
            }
        }
        smi += e;
        let Ok(d) = Doc::from_smiles(&smi) else { continue };
        crate::monomer_libs::reset_test_state();
        let saved = mono(&d.cdxml());
        // An amino acid chain: free amine start (no acyl), free acid end or
        // the aldehyde end a pasted chain of inline residues has (each
        // inline point capped with H).
        let chain = s.is_empty() && matches!(e, "C(=O)O" | "C=O");
        if !chain {
            small += 1;
            if saved > 0 {
                bad.push(format!("{smi}: saved as {saved} monomers ({:?})", crate::tests_r21_1::copied(&d)));
            }
            continue;
        }
        if saved == 0 {
            continue;
        }
        chains += 1;
        let want = crate::inchi::inchi(&d).unwrap_or_default();
        let h = crate::tests_r21_1::copied(&d);
        for ext in ["cdxml", "cdx"] {
            let bytes = crate::savefmt::encode(&d, ext, true, "").unwrap();
            crate::monomer_libs::reset_test_state();
            let r = if ext == "cdx" { Doc::from_cdx(&bytes) } else { Doc::parse(&String::from_utf8_lossy(&bytes), ext) };
            match r {
                Ok(r) if crate::inchi::inchi(&crate::labels::expanded(&r)).unwrap_or_default() == want && crate::tests_r21_1::copied(&r) == h && mono(&r.cdxml()) == saved => {}
                Ok(r) => bad.push(format!("{smi} {ext}: reopened as {:?}", crate::tests_r21_1::copied(&r))),
                Err(e) => bad.push(format!("{smi} {ext}: {e}")),
            }
        }
    }
    crate::monomer_libs::reset_test_state();
    eprintln!("review-23 drugs: {chains} amino acid chains saved as monomers, {small} small molecules");
    assert!(bad.is_empty(), "{} problems:\n{}", bad.len(), bad.iter().take(20).cloned().collect::<Vec<_>>().join("\n"));
    assert!(small * 2 > rounds, "{small} of {rounds}");
}

/// Review of round 23 (R23-0): `expansion_layout::tidy` leaves a molecule
/// as placed only where f32 cannot tell its atoms apart. The first bound
/// (one f32 step under 1 % of a bond) also skipped strands pasted at label
/// size 1e5–1e7 and drawings moved 1e7 out, whose expansions were laid out
/// before (their label nodes' inner fragments and MOL export changed).
#[test]
fn review23_far_drawings_are_still_laid_out() {
    use emath::vec2;
    let r = crate::expansion_layout::resolvable;
    for (p, median) in [(vec2(1e5, -1e5), 14.4f32), (vec2(2e6, 0.), 14.4), (vec2(1e7, -1e7), 14.4), (vec2(0., 1e8), 14.4), (vec2(3e6, 3e6), 1.)] {
        assert!(r(p, median), "{p:?} {median}");
    }
    for (p, median) in [(vec2(1e30, 0.), 14.4f32), (vec2(0., -1e12), 14.4), (vec2(2e8, 0.), 14.4), (vec2(1e9, 0.), 50.)] {
        assert!(!r(p, median), "{p:?} {median}");
    }
}

/// Review of round 24 (R24-0): the CIP digraphs shared between a drawing's
/// centres, the remembered canonical SMILES of residues and the defined
/// centres read without writing the InChI layers change no output. Random
/// drawings (`tests_r24_0::drawing`: protected, inline, capped, cyclic and
/// long chains, groups drawn on residues and expanded, chains pasted with
/// labels, chains beside small molecules and cages, random ring-rich graphs
/// with wedges, some moved or cut) give the same stereo perception, Copy As
/// HELM, canonical SMILES and Contract Residues (the document to the bit,
/// or its message; of everything and of a right-click's atoms) as the
/// reference mode, twice in a row (the second time from what the first
/// remembered). `FUZZ_R24_0` sets the rounds (120 by default).
#[test]
fn review24_contract_shortcuts_change_nothing() {
    let rounds: usize = std::env::var("FUZZ_R24_0").ok().and_then(|v| v.parse().ok()).unwrap_or(120);
    crate::monomer_libs::reset_test_state();
    let mut r = crate::tests_r24_0::Rng24(0x2424_f022);
    let (mut contracted, mut chains, mut atoms) = (0, 0, 0);
    for round in 0..rounds {
        let (d, part) = crate::tests_r24_0::drawing(&mut r);
        let slow = crate::stereo::with_reference(true, || crate::tests_r24_0::outputs(&d, &part));
        let fast = crate::stereo::with_reference(false, || {
            let once = crate::tests_r24_0::outputs(&d, &part);
            let again = crate::tests_r24_0::outputs(&d, &part);
            assert!(once == again, "round {round}: a second reading differs");
            once
        });
        if fast != slow {
            let at = fast.iter().zip(&slow).position(|(a, b)| a != b);
            panic!("round {round} ({} atoms): output {at:?} differs from the reference:\n{:?}\n{:?}", d.atoms.len(), at.map(|k| &fast[k]), at.map(|k| &slow[k]));
        }
        contracted += usize::from(!fast[3].starts_with("Err"));
        chains += usize::from(fast[4] == "true");
        atoms += d.atoms.len();
    }
    eprintln!("review-24: {rounds} drawings ({atoms} atoms), {contracted} contracted, {chains} to chains, all as the reference");
    crate::monomer_libs::reset_test_state();
    assert!(rounds < 50 || contracted * 4 > rounds, "{contracted} of {rounds}");
}

/// Review of round 24: `helm_extra::contractable` (whether the context
/// menu offers Contract Residues, remembered because the menu is laid out
/// every frame) remembered its answer by the elements, charges, isotopes
/// and bonds of the atoms only. A drawing asked about after another that
/// differs only in an explicit H count, a radical, an atom moved, or a bond
/// from the atoms to one left out of them got the other drawing's answer
/// (312 of 600 such pairs on five chains: the menu offered Contract
/// Residues on a chain bonded to an atom outside the selection, where it
/// then fails with "needs the whole chain"). Each answer is now the one
/// Contract Residues gives that drawing.
#[test]
fn review24_contract_menu_answers_for_the_drawing_asked_about() {
    crate::monomer_libs::reset_test_state();
    let actual = |d: &Doc, atoms: &[usize]| {
        let mut t = d.clone();
        crate::biopoly::contract(&mut t, atoms).is_ok() && !crate::biopoly::chains(&t).is_empty()
    };
    let helms = ["PEPTIDE1{A.G.S.L}$$$$V2.0", "PEPTIDE1{A.C.G.C}$PEPTIDE1,PEPTIDE1,2:R3-4:R3$$$V2.0", "RNA1{R(A)P.R(C)P.R(G)}$$$$V2.0"];
    let mut asked = 0;
    for h in helms {
        let d = crate::helm_build::structure(h, crate::monomers::global()).unwrap();
        let all: Vec<usize> = (0..d.atoms.len()).collect();
        assert!(crate::helm_extra::contractable(&d, &all), "{h}");
        // The chain bonded to an atom left out of the atoms asked about.
        let mut out = d.clone();
        let x = out.add(out.atoms[0].p + vec2(0., 40.), "C");
        out.link(0, x, 1);
        assert!(crate::helm_extra::contractable(&d, &all));
        assert!(!crate::helm_extra::contractable(&out, &all), "{h}: bonded to an atom left out");
        assert!(!actual(&out, &all));
        for i in 0..d.atoms.len() {
            let mut variants = vec![];
            for k in 0..4 {
                let mut v = d.clone();
                match k {
                    0 => v.atoms[i].fixed_h = Some(0),
                    1 => v.atoms[i].fixed_h = Some(3),
                    2 => v.atoms[i].radical = crate::atoms::Radical::Doublet,
                    _ => v.atoms[i].p.x += 300.,
                }
                variants.push(v);
            }
            for v in variants {
                // The plain chain first, so a key that misses the change
                // finds its answer.
                assert!(crate::helm_extra::contractable(&d, &all));
                assert_eq!(crate::helm_extra::contractable(&v, &all), actual(&v, &all), "{h}, atom {i}: {:?}", v.atoms[i]);
                asked += 1;
            }
        }
    }
    assert!(asked > 100);
    crate::monomer_libs::reset_test_state();
}

/// Review of round 24: the canonical SMILES R24-0 remembers per drawing
/// (`helm_read::canonical_smiles`) is found by the drawing's `Debug` text
/// and `==`. A drawing with a NaN coordinate is never `==` to itself, so
/// each reading of it added another copy under the same key, without end
/// (the memo is cleared by its number of keys): 20 000 readings took 6.2 s
/// and kept 20 000 drawings. A key now keeps at most four drawings, and
/// the text is the same every time.
#[test]
fn review24_remembered_smiles_stay_bounded() {
    let mut d = Doc::from_smiles("C[C@H](N)C(=O)O").unwrap();
    d.atoms[0].p.x = f32::NAN;
    let first = crate::helm_read::canonical_smiles(&d);
    for _ in 0..2000 {
        assert_eq!(crate::helm_read::canonical_smiles(&d), first);
    }
    let kept = crate::helm_read::smiles_remembered();
    assert!(kept < 50, "{kept} drawings remembered");
    // Twins that differ by one ulp or the sign of a zero are not each
    // other's answer: each is the text written without the memo.
    let mut a = Doc::from_smiles("C[C@H](N)C(=O)O").unwrap();
    a.bonds.iter_mut().find(|b| b.2 == 1).unwrap().2 = 4;
    a.atoms[0].p.x = 0.0;
    let mut b = a.clone();
    b.atoms[0].p.x = -0.0;
    let mut c = a.clone();
    c.atoms[1].p.y = f32::from_bits(c.atoms[1].p.y.to_bits() + 1);
    let fresh: Vec<_> = [&a, &b, &c].iter().map(|x| crate::stereo::with_reference(true, || crate::helm_read::canonical_smiles(x))).collect();
    for _ in 0..2 {
        for (x, want) in [&a, &b, &c].iter().zip(&fresh) {
            assert_eq!(&crate::helm_read::canonical_smiles(x), want);
        }
    }
}
