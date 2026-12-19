//! R16-4: every menu-bar menu and submenu fits the screen.
//!
//! The whole window is laid out headlessly (`Editor::draw_ui`, the
//! application style and fonts, as in `first_window`'s layout test). Each
//! menu is opened as Alt+letter would open it, and every submenu is opened by
//! hovering its button, as the pointer would. `menu_fit::record` reports the
//! rectangle of every item drawn; the test asserts that each one lies inside
//! the screen and is visible without scrolling.
use crate::{
    commands::Menu,
    editor::Editor,
    menu_fit::{self, Seen},
    menus::{flat_cmds, menu_layout, Item},
};
use eframe::egui::*;
use std::collections::BTreeSet;

/// The work area of a maximized window on a 1366 × 768 (logical) screen at
/// 150 %: the taskbar (48 px) and title bar (31 px) scaled to points.
fn designed_screen() -> (Rect, f32) {
    (Rect::from_min_size(Pos2::ZERO, vec2(1366., 768. - 79.)), 1.5)
}

struct Harness {
    ctx: Context,
    e: Editor,
    screen: Rect,
    ppp: f32,
}

impl Harness {
    fn new(screen: Rect, ppp: f32) -> Self {
        let ctx = Context::default();
        crate::first_window::style(&ctx);
        crate::captions::install(&ctx);
        let mut h = Harness {
            ctx,
            e: Editor::default(),
            screen,
            ppp,
        };
        h.frames(None, 3);
        h
    }
    /// Runs `n` frames with the pointer at `at`; returns what the last
    /// frame drew.
    fn frames(&mut self, at: Option<Pos2>, n: usize) -> Vec<Seen> {
        let mut seen = vec![];
        for _ in 0..n {
            let mut input = RawInput {
                screen_rect: Some(self.screen),
                ..Default::default()
            };
            input.viewports.entry(ViewportId::ROOT).or_default().native_pixels_per_point = Some(self.ppp);
            if let Some(p) = at {
                input.events.push(Event::PointerMoved(p));
            }
            menu_fit::take();
            let e = &mut self.e;
            let _ = self.ctx.run(input, |c| e.draw_ui(c));
            seen = menu_fit::take();
        }
        seen
    }
    /// Opens `menu`, then hovers each submenu button in `path` (their
    /// rectangles from earlier passes); returns the items drawn.
    fn open(&mut self, menu: usize, path: &[Rect]) -> Vec<Seen> {
        let away = self.screen.right_bottom() - vec2(4., 4.);
        // Close whatever is open, then open the menu fresh.
        self.frames(Some(away), 1);
        self.e.cmds.open_menu = Some(menu);
        let mut seen = self.frames(Some(away), 3);
        for r in path {
            seen = self.frames(Some(r.center()), 4);
        }
        seen
    }
}

/// Opens every menu and submenu and returns every drawn item, keyed by
/// the menu, its submenu path and the item.
fn walk(h: &mut Harness) -> (Vec<Seen>, Vec<String>) {
    let mut all: Vec<Seen> = vec![];
    let mut unopened = vec![];
    for (i, menu) in Menu::ALL.into_iter().enumerate() {
        // (submenu titles, hover rectangles) still to open.
        let mut todo: Vec<(Vec<String>, Vec<Rect>)> = vec![(vec![menu.title().into()], vec![])];
        let mut done = BTreeSet::new();
        while let Some((path, rects)) = todo.pop() {
            if !done.insert(path.clone()) {
                continue;
            }
            let seen = h.open(i, &rects);
            let here: Vec<Seen> = seen.into_iter().filter(|s| s.path == path).collect();
            if here.is_empty() {
                unopened.push(format!("{path:?} does not open when its button is hovered"));
                continue;
            }
            for s in &here {
                // A submenu button scrolled out of view cannot be hovered;
                // `outside` reports it on the designed screen.
                if s.sub && s.clip.expand(0.5).contains_rect(s.rect) {
                    let mut p = path.clone();
                    p.push(s.what.clone());
                    let mut r = rects.clone();
                    r.push(s.rect);
                    todo.push((p, r));
                }
            }
            all.extend(here);
        }
    }
    (all, unopened)
}

fn outside(all: &[Seen], screen: Rect) -> Vec<String> {
    let mut bad = vec![];
    for s in all {
        let inside = screen.expand(0.5).contains_rect(s.rect);
        let visible = s.clip.expand(0.5).contains_rect(s.rect);
        if !inside || !visible {
            bad.push(format!("{:?} {} at {:?} (visible {:?})", s.path, s.what, s.rect, s.clip));
        }
    }
    bad
}

#[test]
fn every_menu_item_lies_inside_the_designed_screen() {
    let (screen, ppp) = designed_screen();
    let mut h = Harness::new(screen, ppp);
    let (all, unopened) = walk(&mut h);
    if std::env::var("MENU_LOG").is_ok() {
        for s in &all {
            eprintln!("{:?} {} {:?}", s.path, s.what, s.rect);
        }
    }
    let mut bad = outside(&all, screen);
    bad.extend(unopened);
    assert!(bad.is_empty(), "{} items leave the screen:\n{}", bad.len(), bad.join("\n"));
    // Every command item of every menu (outside the widget panels, whose
    // own submenus are not walked) was drawn, so each is reachable.
    fn listed(items: &[Item]) -> Vec<crate::commands::Cmd> {
        let mut out = vec![];
        for it in items {
            match it {
                Item::Cmd(c) => out.push(*c),
                Item::Sub(_, v, true) => out.extend(listed(v)),
                _ => {}
            }
        }
        out
    }
    let drawn: BTreeSet<String> = all.iter().map(|s| s.what.clone()).collect();
    let mut count = 0;
    for menu in Menu::ALL {
        for c in listed(&menu_layout(&h.e, menu)) {
            count += 1;
            assert!(drawn.contains(&format!("{:?}", Item::Cmd(c))), "{c:?} of {} not drawn", menu.title());
        }
    }
    assert!(count > 150, "{count} commands");
}

/// On a smaller screen (1366 × 768 pixels at 150 %: a work area of about
/// 910 × 433 points) the tallest menus scroll: every menu body stays inside
/// the screen and the items it cannot show lie below it, one scroll away.
#[test]
fn menus_scroll_instead_of_leaving_a_small_screen() {
    let screen = Rect::from_min_size(Pos2::ZERO, vec2(1366. / 1.5, (768. - 79. * 1.5) / 1.5));
    let mut h = Harness::new(screen, 1.5);
    let (all, _) = walk(&mut h);
    let mut bad = vec![];
    let mut scrolled = 0;
    for s in &all {
        if !screen.expand(0.5).contains_rect(s.clip) {
            bad.push(format!("{:?} body {:?} leaves the screen", s.path, s.clip));
        }
        if !s.clip.expand(0.5).contains_rect(s.rect) {
            scrolled += 1;
            if s.rect.top() < s.clip.top() - 0.5 || s.rect.left() < s.clip.left() - 0.5 {
                bad.push(format!("{:?} {} at {:?} is not below its body {:?}", s.path, s.what, s.rect, s.clip));
            }
        }
    }
    assert!(bad.is_empty(), "{}", bad.join("\n"));
    // The Structure menu really is taller than this screen.
    assert!(scrolled > 0);
}

/// The regrouped Structure menu: every command it had is still there, with
/// its shortcut, and the groups are submenus.
#[test]
fn structure_menu_keeps_every_command_and_shortcut() {
    use crate::commands::{accel, Cmd, TABLE};
    let e = Editor::default();
    let st = menu_layout(&e, Menu::Structure);
    let cmds = flat_cmds(&st);
    for row in TABLE.iter().filter(|r| crate::commands::menu_of(r.0) == Menu::Structure) {
        assert!(cmds.contains(&row.0), "{:?}", row.0);
    }
    for title in menu_fit::STRUCTURE_GROUPS {
        assert!(crate::menus::submenu(&st, title).is_some(), "{title}");
    }
    let bio = crate::menus::submenu(&st, "Biopolymer").unwrap();
    assert!(flat_cmds(bio).contains(&Cmd::InsertSequence));
    assert!(flat_cmds(bio).contains(&Cmd::BioLineBreak));
    // Top level: no doubled or trailing separators, and short enough.
    assert!(st.windows(2).all(|w| !(w[0] == Item::Sep && w[1] == Item::Sep)));
    assert!(st.last() != Some(&Item::Sep) && st.first() != Some(&Item::Sep));
    assert!(st.len() <= 34, "{} rows", st.len());
    // Shortcuts are unchanged and still run from the keyboard.
    assert!(accel(Cmd::CleanUpReaction).is_some());
    assert!(accel(Cmd::CleanUp3D).is_some());
    assert!(accel(Cmd::StructurePerspective).is_some());
    for c in [Cmd::CleanUp3D, Cmd::StructurePerspective, Cmd::MapReactionAtoms, Cmd::ExpandGeneric] {
        if let Some(k) = accel(c) {
            assert_eq!(crate::commands::lookup(k.modifiers, k.logical_key), Some(c));
        }
    }
}

// ------------------------------------------------- R16-0: fixture rows

/// Every ChemDraw-authored fixture of round 15 has a row in `expected.tsv`
/// with counts (so `tests_r7_3` checks it), and each HELM fixture's formula
/// is the one Bondpaper builds from the HELM ChemDraw copied back from that
/// drawing (fixture 42), so the rows are not just Bondpaper agreeing with
/// itself. Skipped when the fixtures are not present.
#[test]
fn new_chemdraw_fixtures_have_rows_that_match_chemdraws_helm() {
    let dir = std::path::PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("tests/fixtures/chemdraw_authored");
    let Ok(tsv) = std::fs::read_to_string(dir.join("expected.tsv")) else { return };
    let rows = crate::tests_r7_3::expectations(&tsv);
    let row = |name: &str| -> Vec<(String, String)> {
        rows.iter().filter(|(n, _)| n == name).flat_map(|(_, kv)| kv.clone()).collect()
    };
    let names = [
        "36_page_definitions_user",
        "41a_helm_dna",
        "41b_helm_rna",
        "41b_user_monomer",
        "41c_helm_peptide_bridges",
        "41d_helm_cyclic",
        "41e_helm_caps_repeat",
        "41f_display_per_residue",
        "41g_display_toggle_all",
        "41h_helm_inline_smiles",
        "43_helm_blob",
        "44_helm_modified_strand",
    ];
    let mut checked = 0;
    for name in names {
        if !dir.join(format!("{name}.cdxml")).exists() {
            continue;
        }
        let kv = row(name);
        assert!(!kv.is_empty(), "{name}: no counts in expected.tsv");
        for ext in ["cdxml", "cdx"] {
            let p = dir.join(format!("{name}.{ext}"));
            assert_eq!(crate::tests_r7_3::check_authored(&p, &kv), Vec::<String>::new(), "{name}.{ext}");
        }
        checked += 1;
    }
    // Cross-check with ChemDraw: the copied-back HELM of each row.
    let Ok(helm) = std::fs::read_to_string(dir.join("42_chemdraw_helm.txt")) else { return };
    let mut crossed = 0;
    for l in helm.lines().filter(|l| !l.starts_with('#') && !l.trim().is_empty()) {
        let f: Vec<&str> = l.split('\t').collect();
        let [name, _, back] = f[..] else { continue };
        let Some(want) = row(name).into_iter().find(|(k, _)| k == "formula").map(|(_, v)| v) else {
            panic!("{name}: no formula in expected.tsv")
        };
        // BpZq is a monomer only the lead's ChemDraw has.
        let Ok((d, _)) = crate::residue_lib::paste(back.trim(), &crate::model::Doc::default()) else {
            assert_eq!(name, "41b_user_monomer");
            continue;
        };
        let got = crate::tests_r7_3::hill(&crate::tests_r7_3::elements(&d));
        assert_eq!(got, want, "{name}: ChemDraw's HELM {back}");
        crossed += 1;
    }
    assert!(checked == 0 || (checked == names.len() && crossed >= 8), "{checked} checked, {crossed} crossed");
}
