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
    let what = match r.below(38) {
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
                let want = crate::cdxml_attrs::counts(&e.doc);
                let back = Doc::parse(&e.doc.cdxml(), "cdxml").unwrap();
                assert_eq!(crate::cdxml_attrs::counts(&back), want, "R7-1 attributes through CDXML");
                if let Some(back) = e.doc.to_cdx().ok().and_then(|b| Doc::from_cdx(&b).ok()).filter(|b| whole(b)) {
                    assert_eq!(crate::cdxml_attrs::counts(&back), want, "R7-1 attributes through CDX");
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
            use crate::docprops::{DocProperty, PropType};
            let kind = PropType::ALL[r.below(3)];
            let value = match kind {
                PropType::Text => format!("t{}", r.below(9)),
                PropType::Number => format!("{}", r.below(500)),
                PropType::Date => format!("2026-0{}-1{}", 1 + r.below(9), r.below(10)),
            };
            e.set_doc_properties(vec![DocProperty { name: format!("P{}", r.below(3)), kind, value, required: r.below(2) == 0 }]);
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
