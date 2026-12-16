//! WP-F wiring: reaction commands, menus, context menus and the map tool.
use crate::{
    commands::{Cmd, Menu},
    context_menu::Target,
    editor::{Editor, Tool},
    menus::{context_layout, flat_acts, flat_cmds, menu_layout, submenu, Act},
    model::Doc,
    reaction_flags::{RxnCenter, RxnStereo},
};
use eframe::egui::{vec2, Context, Vec2 as V};

fn steps() -> Editor {
    let text = std::fs::read_to_string(concat!(env!("CARGO_MANIFEST_DIR"), "/examples/steps.bond"))
        .unwrap();
    Editor {
        doc: Doc::parse(&text, "bond").unwrap(),
        ..Default::default()
    }
}

#[test]
fn reaction_commands_sit_in_their_menus_and_run() {
    let ctx = Context::default();
    let mut e = steps();
    let structure = flat_cmds(&menu_layout(&e, Menu::Structure));
    for c in [
        Cmd::MapReactionAtoms,
        Cmd::ClearReactionMap,
        Cmd::AutonumberReaction,
        Cmd::ClearReactionNumbers,
    ] {
        assert!(structure.contains(&c), "{c:?}");
    }
    assert!(submenu(&menu_layout(&e, Menu::Structure), "Reaction Numbering").is_some());
    assert!(flat_cmds(&menu_layout(&e, Menu::View)).contains(&Cmd::ShowReactionInterpretation));
    // Enabled only when there is something to act on.
    assert!(e.enabled(Cmd::AutonumberReaction) && e.enabled(Cmd::MapReactionAtoms));
    assert!(!e.enabled(Cmd::ClearReactionNumbers) && !e.enabled(Cmd::ClearReactionMap));
    assert!(e.exec(Cmd::AutonumberReaction, &ctx));
    assert!(e.enabled(Cmd::ClearReactionNumbers));
    assert_eq!(e.cmds.undo_names.last().unwrap(), "Autonumber Reaction");
    assert!(e.exec(Cmd::ClearReactionNumbers, &ctx));
    assert!(!e.doc.has_reaction_numbers());
    assert!(e.exec(Cmd::MapReactionAtoms, &ctx));
    assert!(e.doc.atoms.iter().any(|a| a.map != 0));
    assert!(e.exec(Cmd::ClearReactionMap, &ctx));
    assert!(e.doc.atoms.iter().all(|a| a.map == 0));
    // View ▸ Show Reaction Interpretation is a checked toggle.
    assert_eq!(e.checked(Cmd::ShowReactionInterpretation), Some(false));
    e.exec(Cmd::ShowReactionInterpretation, &ctx);
    assert_eq!(e.checked(Cmd::ShowReactionInterpretation), Some(true));
    // No reaction: the reaction commands are unavailable.
    let plain = Editor {
        doc: Doc::from_smiles("CCO").unwrap(),
        ..Default::default()
    };
    assert!(!plain.enabled(Cmd::AutonumberReaction) && !plain.enabled(Cmd::MapReactionAtoms));
}

#[test]
fn bond_and_atom_context_menus_set_reaction_flags() {
    let ctx = Context::default();
    let mut e = Editor {
        doc: Doc::from_smiles("CCO").unwrap(),
        ..Default::default()
    };
    let mid = (e.doc.atoms[0].p + e.doc.atoms[1].p) * 0.5;
    let Target::Bond(b) = e.context_press(mid) else {
        panic!("bond expected")
    };
    let items = context_layout(&e, Target::Bond(b), V::ZERO);
    let centre = flat_acts(submenu(&items, "Reaction Center").unwrap());
    let names: Vec<&str> = centre.iter().map(|a| a.0.as_str()).collect();
    assert_eq!(
        names,
        [
            "Unspecified",
            "Center",
            "Make/Break",
            "Change",
            "Make and Change",
            "Not Center",
            "Not Modified",
            "Unmapped"
        ]
    );
    e.act(Act::RxnCenter(b, RxnCenter::MakeBreak), &ctx);
    assert_eq!(e.doc.meta(b).rxn, RxnCenter::MakeBreak);
    // The check mark follows the bond's mark.
    let items = context_layout(&e, Target::Bond(b), V::ZERO);
    assert!(items_checked(&items, "Make/Break"));
    let p = e.doc.atoms[2].p;
    let Target::Atom(i) = e.context_press(p) else {
        panic!("atom expected")
    };
    let items = context_layout(&e, Target::Atom(i), V::ZERO);
    let stereo = flat_acts(submenu(&items, "Reaction Stereo").unwrap());
    assert!(stereo
        .iter()
        .any(|a| a.1 == Act::RxnStereo(i, RxnStereo::Inversion)));
    e.act(Act::RxnStereo(i, RxnStereo::Retention), &ctx);
    e.act(Act::RxnChange(i), &ctx);
    assert_eq!(e.doc.atoms[i].rxn.stereo, RxnStereo::Retention);
    assert!(e.doc.atoms[i].rxn.change);
    // Undo removes the last flag only.
    e.history(true);
    assert!(!e.doc.atoms[i].rxn.change);
    assert_eq!(e.doc.atoms[i].rxn.stereo, RxnStereo::Retention);
}

fn items_checked(items: &[crate::menus::Item], text: &str) -> bool {
    use crate::menus::Item;
    items.iter().any(|it| match it {
        Item::Act { text: t, on, .. } => t == text && *on == Some(true),
        Item::Sub(_, v, _) => items_checked(v, text),
        _ => false,
    })
}

#[test]
fn map_tool_is_named_and_draws_nothing_on_a_click() {
    let mut e = steps();
    e.tool = Tool::AtomMap;
    assert_eq!(Tool::AtomMap.name(), "Reaction map");
    assert_eq!(crate::commands::tool_action(Tool::AtomMap), "Reaction Map");
    let p = e.doc.atoms[0].p;
    let (d, _) = e.gesture(Tool::AtomMap, p, p, false);
    assert_eq!(d, e.doc, "a click maps nothing");
    let (d, _) = e.gesture(Tool::AtomMap, vec2(-500., -500.), vec2(0., 0.), false);
    assert_eq!(d, e.doc, "a drag from empty space maps nothing");
}

#[test]
fn bundled_examples_still_load() {
    let dir = concat!(env!("CARGO_MANIFEST_DIR"), "/examples");
    for entry in std::fs::read_dir(dir).unwrap() {
        let path = entry.unwrap().path();
        let ext = path.extension().unwrap().to_string_lossy().to_string();
        let text = std::fs::read_to_string(&path).unwrap();
        let d = Doc::parse(text.trim(), &ext);
        assert!(d.is_ok(), "{}: {:?}", path.display(), d.err());
        let d = d.unwrap();
        assert!(d.atoms.iter().all(|a| a.rxn == Default::default()));
        assert!((0..d.bonds.len()).all(|i| d.meta(i).rxn == RxnCenter::Unspecified));
    }
}
