//! View ▸ Toolbars (WP-D): General, Style, Object and Structure strips,
//! and the Curves strip (R5-5).
//! Each strip is generated from a list of [`Cmd`]s; a button runs
//! `Editor::exec` and is disabled exactly when `Editor::enabled` is false.
//! Right-click a strip to show or hide toolbars.
use crate::{commands::Cmd, editor::Editor, prefs::Prefs};
use eframe::egui::*;

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Toolbar {
    General,
    Style,
    Object,
    Structure,
    /// Curve line styles and fills (R5-5).
    Curves,
}
impl Toolbar {
    pub const ALL: [Self; 5] = [Self::General, Self::Style, Self::Object, Self::Structure, Self::Curves];
    pub fn cmd(self) -> Cmd {
        match self {
            Self::General => Cmd::ToolbarGeneral,
            Self::Style => Cmd::ToolbarStyle,
            Self::Object => Cmd::ToolbarObject,
            Self::Structure => Cmd::ToolbarStructure,
            Self::Curves => Cmd::ToolbarCurves,
        }
    }
    pub fn of(cmd: Cmd) -> Option<Self> {
        Self::ALL.into_iter().find(|t| t.cmd() == cmd)
    }
    pub fn shown(self, p: &Prefs) -> bool {
        match self {
            Self::General => p.toolbar_general,
            Self::Style => p.toolbar_style,
            Self::Object => p.toolbar_object,
            Self::Structure => p.toolbar_structure,
            Self::Curves => p.toolbar_curves,
        }
    }
    pub fn toggle(self, p: &mut Prefs) {
        let f = match self {
            Self::General => &mut p.toolbar_general,
            Self::Style => &mut p.toolbar_style,
            Self::Object => &mut p.toolbar_object,
            Self::Structure => &mut p.toolbar_structure,
            Self::Curves => &mut p.toolbar_curves,
        };
        *f = !*f
    }
    /// (command, button text) in strip order.
    pub fn buttons(self) -> &'static [(Cmd, &'static str)] {
        use Cmd::*;
        match self {
            Self::General => &[
                (New, "New"),
                (Open, "Open"),
                (Save, "Save"),
                (Print, "Print"),
                (Undo, "Undo"),
                (Redo, "Redo"),
                (Cut, "Cut"),
                (Copy, "Copy"),
                (Paste, "Paste"),
                (ActualSize, "1:1"),
                (Magnify, "+"),
                (Reduce, "−"),
                (ShowDocument, "Fit"),
                (PeriodicTable, crate::atombar::PERIODIC),
                (ChemicalProperties, "Props"),
            ],
            Self::Style => &[
                (Plain, "Plain"),
                (Bold, "B"),
                (Italic, "I"),
                (Underline, "U"),
                (Formula, "Formula"),
                (Subscript, "x₂"),
                (Superscript, "x²"),
                (FlushLeft, "Left"),
                (Centered, "Center"),
                (FlushRight, "Right"),
            ],
            Self::Object => &[
                (Join, "Join"),
                (Group, "Group"),
                (Ungroup, "Ungroup"),
                (IntegralGroup, "Integral"),
                (BringToFront, "Front"),
                (SendToBack, "Back"),
                (Rotate180H, "180° H"),
                (Rotate180V, "180° V"),
                (FlipH, "Flip H"),
                (FlipV, "Flip V"),
                (CenterOnPage, "Center"),
                (AlignLeft, "⇤"),
                (AlignHCenter, "↔"),
                (AlignRight, "⇥"),
                (AlignTop, "⤒"),
                (AlignVCenter, "↕"),
                (AlignBottom, "⤓"),
                (DistributeH, "Dist H"),
                (DistributeV, "Dist V"),
            ],
            Self::Structure => &[
                (NameToStructure, "Name→Str"),
                (StructureToName, "Str→Name"),
                (NmrWindow, "NMR"),
                (CleanUpStructure, "Clean"),
                (CleanUpReaction, "Clean Rxn"),
                (AnalyzeStoichiometry, "Stoich"),
                (CheckStructure, "Check"),
                (ExpandLabel, "Expand"),
                (ContractLabel, "Contract"),
            ],
            // The Curves menu styles, in the strip order of the reference.
            Self::Curves => &[
                (CurvePlain, "Plain"),
                (CurveClosed, "Closed"),
                (CurveDashed, "Dashed"),
                (CurveBold, "Bold"),
                (CurveDoubled, "Doubled"),
                (CurveFaded, "Faded"),
                (CurveShaded, "Shaded"),
                (CurveFilled, "Filled"),
            ],
        }
    }
    pub fn title(self) -> &'static str {
        crate::commands::label(self.cmd())
    }
}

/// What a strip shows: (command, text, enabled).
pub fn states(e: &Editor, t: Toolbar) -> Vec<(Cmd, &'static str, bool)> {
    t.buttons()
        .iter()
        .map(|&(c, text)| (c, text, e.enabled(c)))
        .collect()
}

impl Editor {
    /// One toolbar strip. Returns each button's command and rectangle.
    pub fn toolbar_strip(&mut self, ui: &mut Ui, ctx: &Context, t: Toolbar) -> Vec<(Cmd, Rect)> {
        let mut rects = vec![];
        ui.label(RichText::new(t.title()).small().color(Color32::from_gray(110)));
        for (cmd, text, enabled) in states(self, t) {
            let mut tip = crate::commands::label(cmd).to_string();
            if let Some(s) = crate::commands::shortcut_text(cmd) {
                tip += &format!("   {s}")
            }
            let mut b = Button::new(text).small();
            if let Some(on) = self.checked(cmd) {
                b = b.selected(on)
            }
            let r = ui.add_enabled(enabled, b).on_hover_text(tip);
            rects.push((cmd, r.rect));
            if r.clicked() {
                self.exec(cmd, ctx);
            }
        }
        if t == Toolbar::Style {
            ui.add_enabled_ui(!self.selection.notes.is_empty(), |ui| {
                ui.menu_button("Size", |ui| {
                    self.show_items(ui, ctx, &[crate::menus::Item::Panel(crate::menus::Panel::TextSize)])
                });
            });
        }
        rects
    }
    /// The visible toolbars, under the menu bar.
    pub fn toolbars_ui(&mut self, ctx: &Context) {
        let p = crate::prefs::get();
        for t in Toolbar::ALL {
            if !t.shown(&p) {
                continue;
            }
            let r = TopBottomPanel::top(Id::new(("toolbar", t.title()))).show(ctx, |ui| {
                ui.horizontal_wrapped(|ui| {
                    ui.spacing_mut().item_spacing = vec2(3., 2.);
                    self.toolbar_strip(ui, ctx, t);
                });
            });
            r.response.context_menu(|ui| {
                for t in Toolbar::ALL {
                    self.item(ui, ctx, t.cmd())
                }
                self.item(ui, ctx, Cmd::Palette);
                self.item(ui, ctx, Cmd::AtomBar);
            });
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::captions::Caption;
    fn frame(e: &mut Editor, ctx: &Context, t: Toolbar, events: Vec<Event>) -> Vec<(Cmd, Rect)> {
        let mut rects = vec![];
        let input = RawInput {
            events,
            screen_rect: Some(Rect::from_min_size(Pos2::ZERO, vec2(1600., 400.))),
            ..Default::default()
        };
        let _ = ctx.run(input, |c| {
            CentralPanel::default().show(c, |ui| {
                ui.horizontal_wrapped(|ui| rects = e.toolbar_strip(ui, c, t));
            });
        });
        rects
    }
    fn click(e: &mut Editor, ctx: &Context, t: Toolbar, cmd: Cmd) {
        let rects = frame(e, ctx, t, vec![]);
        let pos = rects.iter().find(|r| r.0 == cmd).unwrap().1.center();
        let button = |pressed| Event::PointerButton {
            pos,
            button: PointerButton::Primary,
            pressed,
            modifiers: Modifiers::NONE,
        };
        frame(e, ctx, t, vec![Event::PointerMoved(pos), button(true)]);
        frame(e, ctx, t, vec![button(false)]);
    }
    #[test]
    fn buttons_mirror_enabled_and_run_their_command() {
        let mut e = Editor::default();
        e.doc.notes.push(Caption::plain(vec2(0., 0.), "CH3".into()));
        for state in 0..2 {
            if state == 1 {
                e.selection.notes = vec![0];
            }
            for t in Toolbar::ALL {
                assert!(!t.buttons().is_empty());
                for (cmd, _, enabled) in states(&e, t) {
                    assert_eq!(enabled, e.enabled(cmd), "{t:?} {cmd:?}");
                }
            }
        }
        // Every toolbar has a View ▸ Toolbars command.
        for t in Toolbar::ALL {
            assert_eq!(Toolbar::of(t.cmd()), Some(t));
        }
        let ctx = Context::default();
        // A click on an enabled button runs the command.
        click(&mut e, &ctx, Toolbar::Style, Cmd::Bold);
        assert!(e.doc.notes[0].faces().iter().all(|f| f.flags & 1 != 0), "Bold applied");
        assert_eq!(e.menu_text(Cmd::Undo), "Undo Text Style", "WP-B names style changes Text Style");
        click(&mut e, &ctx, Toolbar::General, Cmd::Undo);
        assert!(e.doc.notes[0].faces().iter().all(|f| f.flags & 1 == 0), "Undo ran");
        // A disabled button does nothing.
        e.selection = Default::default();
        let before = e.doc.clone();
        click(&mut e, &ctx, Toolbar::Style, Cmd::Italic);
        assert_eq!(e.doc, before);
        // Toggling a toolbar flips its preference.
        let mut p = Prefs::default();
        assert!(!Toolbar::Object.shown(&p));
        Toolbar::Object.toggle(&mut p);
        assert!(Toolbar::Object.shown(&p));
    }
}
