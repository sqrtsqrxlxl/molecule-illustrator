//! Cross-package regression tests from the post-integration review: random
//! editing sessions must keep every parallel array (bond metadata, groups,
//! symbols, aromatic circles, arrow links, selection) consistent with the
//! atoms and bonds, and the document must stay savable and reloadable.
use crate::{
    commands::Cmd,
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
        assert!(s.atom < n, "{what}: symbol on atom {} of {n}", s.atom);
    }
    for (k, a) in d.attachments.iter().enumerate() {
        assert!(a.node < n && a.atoms.iter().all(|&i| i < n && i != a.node), "{what}: attachment {k} {a:?}");
    }
    for f in &d.ring_fills {
        assert!(f.atoms.iter().all(|&i| i < n), "{what}: ring fill {:?}", f.atoms);
    }
    for f in &d.stereo_flags {
        assert!(f.atom < n, "{what}: stereo flag on atom {} of {n}", f.atom);
    }
    for (k, c) in d.notes.iter().enumerate() {
        if let Some(l) = &c.2.link {
            assert!(l.anchor < n, "{what}: linked caption {k} anchor {} of {n}", l.anchor);
        }
    }
    for a in &d.arrows {
        for t in [a.6.from, a.6.to].into_iter().flatten() {
            assert!(t.target.pos(d).is_some(), "{what}: arrow link {t:?}");
        }
    }
    let s = &e.selection;
    assert!(s.atoms.iter().all(|&i| i < n), "{what}: selected atoms {:?} of {n}", s.atoms);
    assert!(s.bonds.iter().all(|&i| i < d.bonds.len()), "{what}: selected bonds");
    assert!(s.notes.iter().all(|&i| i < d.notes.len()), "{what}: selected notes");
    assert!(s.figures.iter().all(|&i| i < d.figures.len()), "{what}: selected figures");
    assert!(s.arrows.iter().all(|&i| i < d.arrows.len()), "{what}: selected arrows");
    // Everything that runs on every frame or on save must cope.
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
];
const CMDS: &[Cmd] = &[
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
    let what = match r.below(14) {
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
                e.hotkey_char(c);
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
                    e.apply_label(&[i], ["OMe", "CO2Me", "Ph", "NHBoc", "OH", "Xyz"][r.below(6)]);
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

#[test]
fn random_sessions_stay_consistent() {
    let ctx = Context::default();
    for seed in 1..=std::env::var("FUZZ").ok().and_then(|s| s.parse().ok()).unwrap_or(60u64) {
        let mut r = Rng(seed.wrapping_mul(0x9E37_79B9_7F4A_7C15) | 1);
        let mut e = Editor::default();
        let mut log = vec![];
        let mut max = 0;
        for _ in 0..80 {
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
        CopyMolfile, CopyHelm, CopyImage, Paste, PasteSmiles, PasteMol, PasteHelm, CopyInchi,
        CopyInchiKey, PasteInchi, PasteFastaPeptide, PasteFastaDna, PasteFastaRna, PasteBiopolymer,
        Revert, InsertFile, HelpContents, Minimize, Repeat,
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
