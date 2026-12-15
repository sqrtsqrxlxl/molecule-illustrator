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

fn step(r: &mut Rng, e: &mut Editor, ctx: &Context) -> String {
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
            let what = step(&mut r, &mut e, &ctx);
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
