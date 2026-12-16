//! R5-1: first-run usability (palette, toolbars, undo defaults).
use crate::editor::{Editor, Tool, Tool::*};
use crate::palette::{groups, Choice};
use crate::prefs::{self, Prefs};
use crate::toolbars::Toolbar;
use eframe::egui::*;

#[test]
fn no_tool_sits_in_two_palette_groups() {
    let gs = groups();
    let mut seen: Vec<(Choice, &str)> = vec![];
    for g in &gs {
        for &c in &g.choices {
            if let Some((_, other)) = seen.iter().find(|(s, _)| *s == c) {
                panic!("{} is in both {other} and {}", c.name(), g.name);
            }
            seen.push((c, g.name));
        }
    }
    let group_of = |t: Tool| gs.iter().find(|g| g.choices.contains(&Choice::Tool(t))).unwrap();
    // The Table tool has its own button; TLC and gel share Chromatography;
    // the reaction map is only among the query tools.
    assert_eq!(group_of(Table).choices.len(), 1);
    assert_eq!(group_of(Table).name, "Table");
    assert_eq!(group_of(Tlc).id, group_of(Gel).id);
    assert_eq!(group_of(Gel).name, "Chromatography");
    assert_eq!(group_of(AtomMap).id, "query");
}

#[test]
fn only_one_palette_button_lights_up_for_the_reaction_map() {
    let e = Editor { tool: AtomMap, ..Default::default() };
    let lit = groups().iter().filter(|g| g.choices.iter().any(|&c| e.is_choice(c))).count();
    assert_eq!(lit, 1);
}

/// Runs the palette for two frames with the pointer at `at`; returns the
/// status-bar hint it set.
fn hover_palette(ctx: &Context, e: &mut Editor, at: Pos2) -> Option<String> {
    let mut hint = None;
    for _ in 0..2 {
        e.cmds.hint = None;
        let input = RawInput {
            screen_rect: Some(Rect::from_min_size(Pos2::ZERO, vec2(1000., 900.))),
            events: vec![Event::PointerMoved(at)],
            ..Default::default()
        };
        let _ = ctx.run(input, |c| {
            SidePanel::left("tools").exact_width(165.).resizable(false).show(c, |ui| {
                crate::palette::show(e, ui);
            });
        });
        hint = e.cmds.hint.clone();
    }
    hint
}

#[test]
fn hovering_the_gel_button_shows_its_help_in_the_status_bar() {
    let ctx = Context::default();
    // The Chromatography button shows the gel while the gel tool is active.
    let mut e = Editor { tool: Gel, ..Default::default() };
    let help = crate::toolhelp::tool_help(Gel);
    let mut found = None;
    'scan: for y in (8..820).step_by(14) {
        for x in (12..160).step_by(16) {
            let at = pos2(x as f32, y as f32);
            if let Some(h) = hover_palette(&ctx, &mut e, at) {
                if h.starts_with("Gel plate") {
                    found = Some(h);
                    break 'scan;
                }
            }
        }
    }
    let hint = found.expect("a palette button shows the gel plate");
    assert!(hint.contains(help), "{hint}");
    // The status bar shows the hint while hovering.
    e.cmds.hint = Some(hint.clone());
    assert_eq!(e.status_line(), crate::toolhelp::Line::Hint(hint));
}

#[test]
fn palette_captions_and_triangles_are_readable() {
    use crate::palette::*;
    const { assert!(CAPTION >= 10. && MIN_CAPTION >= 8.5) };
    const { assert!(TRIANGLE >= 8. && CORNER >= 14.) };
    let r = Rect::from_min_size(Pos2::ZERO, BUTTON);
    assert!(corner_rect(r).contains(r.right_bottom() - vec2(12., 12.)));
    // Short names get the full size; long ones shrink, but not below the floor.
    assert_eq!(caption_size(2.0, 44.), CAPTION);
    assert!(caption_size(5.0, 44.) < CAPTION);
    assert_eq!(caption_size(50.0, 44.), MIN_CAPTION);
}

#[test]
fn the_periodic_table_button_is_not_called_table() {
    let general = Toolbar::General.buttons();
    let (_, text) = general.iter().find(|(c, _)| *c == crate::commands::Cmd::PeriodicTable).unwrap();
    assert_eq!(*text, "Periodic");
    assert_eq!(crate::atombar::PERIODIC, "Periodic");
    assert!(!general.iter().any(|(_, t)| *t == "Table"));
}

#[test]
fn general_toolbar_is_on_for_new_users_only() {
    assert!(Toolbar::General.shown(&Prefs::default()));
    // A prefs file without the key (older versions) shows it too…
    let p: Prefs = serde_json::from_str(r#"{"undo_depth": 50}"#).unwrap();
    assert!(Toolbar::General.shown(&p));
    assert_eq!(p.undo_depth, 50, "an explicit undo depth is kept");
    // …but a user who turned it off keeps it off.
    let p: Prefs = serde_json::from_str(r#"{"toolbar_general": false}"#).unwrap();
    assert!(!Toolbar::General.shown(&p));
    assert!(!Toolbar::Style.shown(&Prefs::default()));
}

#[test]
fn undo_is_unlimited_by_default() {
    let mut e = Editor::default();
    for i in 0..150 {
        let mut d = e.doc.clone();
        d.add(vec2(i as f32 * 30., 0.), "C");
        e.change(d);
    }
    assert_eq!(e.undo.len(), 150, "nothing dropped");
    assert_eq!(prefs::undo_depth(), usize::MAX);
    // A set depth still trims.
    prefs::with_test(Prefs { undo_depth: 7, ..Default::default() }, || {
        let mut d = e.doc.clone();
        d.add(vec2(0., 90.), "N");
        e.change(d);
        assert_eq!(e.undo.len(), 7);
    });
}
