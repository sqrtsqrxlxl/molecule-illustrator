//! Menus that fit the screen (R16-4).
//!
//! - `arrange`: the Structure menu was 45 rows (about 860 points) and ran
//!   past the bottom of a 1366 × 768 screen at 150 % (a work area of about
//!   1366 × 689 points), and egui then pushed it, and its Biopolymer
//!   submenu, up over the menu bar. Five small groups now open as submenus
//!   beside it (`STRUCTURE_GROUPS`), so it is about 620 points tall.
//! - `body`: every menu-bar menu and submenu body is laid out in a vertical
//!   scroll area no taller than the screen (a menu-bar menu: no lower than
//!   the bottom of the screen from under the bar), so on a smaller screen
//!   (1366 × 768 pixels at 150 % is 910 × 433 points) every item stays
//!   reachable by scrolling instead of lying past the screen edge.
//! - `record`/`enter`/`leave` (tests only): the rectangle of every drawn menu
//!   item and the submenu path it sits in, for the headless layout test in
//!   `tests_r16_4`.
use crate::{
    commands::{Cmd, Menu},
    menus::{Act, Item},
};
use eframe::egui::*;

/// Space kept free around a menu body, in points (frame and shadow).
pub const HEIGHT_MARGIN: f32 = 12.;

/// The tallest a menu body that starts at `top` may be on `ctx`'s screen.
/// A menu-bar menu stays below the bar (`top`); a submenu may be moved up by
/// egui to fit, so it may take the whole screen height.
pub fn max_body_height(ctx: &Context, top: f32, submenu: bool) -> f32 {
    let screen = ctx.screen_rect();
    let room = if submenu { screen.height() } else { screen.bottom() - top };
    (room - HEIGHT_MARGIN).max(80.)
}

/// Lays out a menu body in a vertical scroll area that never runs past the
/// screen. The scroll bar only appears on a screen too small for the menu.
pub fn body(ui: &mut Ui, submenu: bool, add: impl FnOnce(&mut Ui)) {
    let h = max_body_height(ui.ctx(), ui.cursor().top(), submenu);
    // `min_scrolled_height` too: egui sizes a new popup at most 400 points
    // tall on its first frame, and the scroll area would keep that height.
    ScrollArea::vertical()
        .max_height(h)
        .min_scrolled_height(h)
        .auto_shrink([true, true])
        .show(ui, |ui| {
            ui.with_layout(Layout::top_down_justified(Align::LEFT), add);
        });
}

/// Moves the top-level items that `pick` selects into a submenu `title`,
/// placed where the first of them was. Returns false when none matched.
fn group(v: &mut Vec<Item>, title: &'static str, pick: impl Fn(&Item) -> bool) -> bool {
    let Some(at) = v.iter().position(&pick) else {
        return false;
    };
    let mut moved = vec![];
    let mut kept = vec![];
    for it in v.drain(..) {
        if pick(&it) {
            moved.push(it)
        } else {
            kept.push(it)
        }
    }
    kept.insert(at, Item::Sub(title, moved, true));
    *v = kept;
    true
}
fn is_cmd(it: &Item, list: &[Cmd]) -> bool {
    matches!(it, Item::Cmd(c) if list.contains(c))
}
fn is_sub(it: &Item, title: &str) -> bool {
    matches!(it, Item::Sub(t, ..) if *t == title)
}
/// Drops leading, trailing and doubled separators.
fn tidy(v: &mut Vec<Item>) {
    let mut out: Vec<Item> = vec![];
    for it in v.drain(..) {
        if it == Item::Sep && matches!(out.last(), None | Some(Item::Sep)) {
            continue;
        }
        out.push(it)
    }
    while out.last() == Some(&Item::Sep) {
        out.pop();
    }
    *v = out;
}

/// The submenus that keep the Structure menu within a 1366 × 768 screen at
/// 150 % (R16-4): 3D, reaction mapping and numbering, attachments,
/// hydrogens and generic structures each open beside the menu, and Insert
/// Sequence joins the Biopolymer submenu. Every command keeps its shortcut.
#[cfg(test)]
pub const STRUCTURE_GROUPS: [&str; 5] = ["3D", "Reaction", "Attachments", "Hydrogens", "Generic Structures"];

/// Regroups a menu-bar menu after every module added its items.
pub fn arrange(menu: Menu, v: &mut Vec<Item>) {
    use Cmd::*;
    if menu != Menu::Structure {
        return;
    }
    group(v, "3D", |it| is_cmd(it, &[StructurePerspective, CleanUp3D]));
    if group(v, "Reaction", |it| {
        is_cmd(it, &[MapReactionAtoms, ClearReactionMap, AutonumberReaction, ClearReactionNumbers])
            || is_sub(it, "Reaction Numbering")
    }) {
        if let Some(Item::Sub(_, items, _)) = v.iter_mut().find(|it| is_sub(it, "Reaction")) {
            if let Some(k) = items.iter().position(|it| is_cmd(it, &[AutonumberReaction])) {
                items.insert(k, Item::Sep)
            }
        }
    }
    group(v, "Attachments", |it| {
        is_cmd(it, &[AddMultiCenterAttachment, AddVariableAttachment])
    });
    group(v, "Hydrogens", |it| {
        is_cmd(it, &[ToggleHydrogens, ExpandHydrogens, CollapseHydrogens])
    });
    group(v, "Generic Structures", |it| {
        is_cmd(it, &[ExpandGeneric, ExpandGenericSdf]) || matches!(it, Item::Act { act: Act::RLogic, .. })
    });
    // Insert Sequence… opens with the other biopolymer commands.
    if let Some(k) = v.iter().position(|it| is_cmd(it, &[InsertSequence])) {
        if let Some(Item::Sub(_, items, _)) = v.iter_mut().find(|it| is_sub(it, "Biopolymer")) {
            let at = items
                .iter()
                .position(|it| is_cmd(it, &[MonomerManager]))
                .map_or(items.len(), |i| i + 1);
            items.insert(at, Item::Cmd(InsertSequence));
            v.remove(k);
        }
    }
    tidy(v)
}

#[cfg(test)]
thread_local! {
    static PATH: std::cell::RefCell<Vec<String>> = const { std::cell::RefCell::new(Vec::new()) };
    static SEEN: std::cell::RefCell<Vec<Seen>> = const { std::cell::RefCell::new(Vec::new()) };
}

/// One drawn menu item (tests only).
#[cfg(test)]
#[derive(Clone, Debug)]
pub struct Seen {
    /// Menu title, then the submenu titles leading to the item.
    pub path: Vec<String>,
    pub what: String,
    pub rect: Rect,
    /// True for a submenu button that can open.
    pub sub: bool,
    /// The visible part of the menu body the item lies in.
    pub clip: Rect,
}

/// Enters a menu or submenu called `title`.
#[inline]
pub fn enter(_title: &str) {
    #[cfg(test)]
    PATH.with(|p| p.borrow_mut().push(_title.to_string()));
}
/// Leaves the innermost menu or submenu.
#[inline]
pub fn leave() {
    #[cfg(test)]
    PATH.with(|p| {
        p.borrow_mut().pop();
    });
}
/// Records an item drawn from `top` to the bottom of `ui`'s content so far.
#[inline]
pub fn record(_ui: &Ui, _what: &dyn Fn() -> String, _top: f32, _sub: bool) {
    #[cfg(test)]
    {
        let m = _ui.min_rect();
        let rect = Rect::from_x_y_ranges(m.x_range(), _top.min(m.bottom())..=m.bottom());
        let path = PATH.with(|p| p.borrow().clone());
        if path.is_empty() {
            return;
        }
        let clip = _ui.clip_rect();
        SEEN.with(|s| {
            s.borrow_mut().push(Seen {
                path,
                what: _what(),
                rect,
                sub: _sub,
                clip,
            })
        });
    }
}
/// Records the button of `cmd` drawn by `Editor::item` (also inside the
/// Text and Colors panels).
#[inline]
pub fn record_cmd(_ui: &Ui, _cmd: Cmd, _rect: Rect) {
    #[cfg(test)]
    record(_ui, &|| format!("{:?}", Item::Cmd(_cmd)), _rect.top(), false);
}
/// Takes everything recorded since the last call.
#[cfg(test)]
pub fn take() -> Vec<Seen> {
    PATH.with(|p| p.borrow_mut().clear());
    SEEN.with(|s| std::mem::take(&mut *s.borrow_mut()))
}
