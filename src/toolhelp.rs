//! Gesture help for every tool (R5-1).
//!
//! `help` gives a one-line description of how a palette choice is used
//! (click versus drag, Alt, Shift and Ctrl). The palette shows it as the
//! second tooltip line and in the status bar while a button is hovered; the
//! status bar shows the active tool's help whenever no other message is being
//! reported, and the empty canvas repeats it under its title.
//!
//! A key typed over empty canvas that has no Generic binding is not silent:
//! the status bar says what the key needs for two seconds.
use crate::arrows::Kind;
use crate::editor::{Editor, Tool, Tool::*};
use crate::enhanced::QueryTool;
use crate::figures::FigureKind as F;
use crate::hotkeys::Object;
use crate::palette::Choice;
use crate::symbols::SymKind;
use std::time::{Duration, Instant};

/// How long the "key has no binding here" message stays in the status bar.
pub const MISS_SECONDS: f32 = 2.;
/// The labelling tip shown on the empty canvas.
pub const LABEL_TIP: &str = "Hover an atom and type a symbol (O, N, Cl…) to label it  ·  F1 for help";

/// One-line gesture help for a palette choice.
pub fn help(c: Choice) -> &'static str {
    match c {
        Choice::Tool(t) => tool_help(t),
        Choice::Arrow(k) => arrow_help(k),
        Choice::Library => "Open the template library; pick a template, then click to place it or click a bond to fuse it",
    }
}

/// Help for the editor's active tool (arrows use the current arrow style).
pub fn current(e: &Editor) -> &'static str {
    match e.tool {
        Arrow => arrow_help(e.arrow_kind),
        t => tool_help(t),
    }
}

pub fn arrow_help(k: Kind) -> &'static str {
    if k.curved() {
        "Drag from an atom or bond to an atom or bond; the ends stay linked when the structure moves"
    } else if k.equilibrium() {
        "Drag to draw (15° steps, Alt: free); click an arrow to restyle it; Alt+drag one end of a selected arrow shortens that half"
    } else {
        "Drag to draw (15° steps, Alt: free); click an arrow to restyle it, again to reverse; Shift+drag from an arrow connects"
    }
}

fn bond_help(k: u8) -> &'static str {
    match k {
        1 => "Click: bond (on an atom: the next zig-zag bond); drag: bond that way; click a bond: raise its order; Alt: free angle",
        2 | 3 | 10 => "Click or drag to draw; drag end to end over a bond to set this order; Alt: free angle and length",
        4 | 5 | 15 | 16 => "Click or drag from the narrow end; click a wedge of this kind to reverse it; Alt: free angle",
        6 | 8 => "Click or drag to draw; click a double bond to make it dashed or bold double; Alt: free angle",
        7 => "Click or drag to draw; click a wavy bond for a double bond, then an either double bond",
        9 => "Click or drag to draw a hashed bond; click a bond to change it; Alt: free angle",
        14 => "Click or drag from the donor atom; click a dative bond to reverse it; Alt: free angle",
        17 => "Drag from an explicit H to the acceptor atom (N, O, F, S, Cl, Br, I)",
        32 | 36 | 40 | 44 => "Click or drag to draw a query bond; click a bond to give it this query type",
        _ => "Click or drag to draw; click a bond to change it to this kind; Alt: free angle and length",
    }
}

fn figure_help(k: F) -> &'static str {
    match k {
        F::Brackets | F::Parentheses | F::Braces => "Drag a box around atoms for a pair; set the repeat count or label in the bar that appears",
        F::Bracket | F::Paren | F::Brace => "Drag end to end at any angle for a single bracket; Shift: 45° steps",
        F::POrbital | F::DOrbital | F::Dxy | F::Hybrid | F::Hybrid2 | F::SOrbital | F::Sigma | F::SpLobe | F::Dz2 | F::Dz2Ring => {
            "Click or drag from an atom to put the orbital on it; drag sets size and direction"
        }
        F::Polygon => "Click for a regular polygon (sides in the bar), drag to stretch it; Shift: equal sides",
        F::Line | F::WavyLine | F::BoldLine | F::Dagger | F::DoubleDagger => "Drag to draw; Shift: 45° steps; click for the default size",
        F::Arc90 | F::Arc120 | F::Arc180 | F::Arc270 => "Drag across the arc's span; click for the default size",
        F::Curve => "Drag to draw a curve",
        F::Rectangle | F::Rounded | F::Ellipse => "Drag to size the shape, click for the default size; Shift: equal sides",
    }
}

fn symbol_help(k: SymKind) -> &'static str {
    match k {
        SymKind::CirclePlus | SymKind::Plus | SymKind::CircleMinus | SymKind::Minus => {
            "Click an atom (or near one) to attach and change its charge; drag from the atom to pick the side"
        }
        SymKind::RadicalCation | SymKind::RadicalAnion | SymKind::Radical => {
            "Click an atom to attach; the charge and radical follow; drag from the atom to pick the side"
        }
        SymKind::LonePair => "Click an atom to add a lone pair (Alt+click: a bar); drag from the atom to pick the side",
        _ => "Click an atom (or near one) to attach the mark; drag from the atom to pick the side",
    }
}

fn query_help(q: QueryTool) -> &'static str {
    match q {
        QueryTool::FreeSite => "Click an atom: one more free site (*0 … *9); Alt+click: one fewer, then none",
        QueryTool::AltGroup => "Drag a box for an alternative group (R1, R2 …) and draw the alternatives inside",
        QueryTool::Flag(_) => "Click beside a structure to give it this stereo flag (one flag per structure)",
    }
}

/// One-line gesture help for a tool.
pub fn tool_help(t: Tool) -> &'static str {
    match t {
        Template => "Click to place the template; click a bond or atom to fuse it; Alt+drag to resize",
        Select => "Click to select, Shift+click to add; drag a box around objects; drag a selection to move it",
        Number => "Click an atom for the next number; Shift+click removes its number",
        Perspective => {
            "Click: select structure or bond; drag inside the selection: turn in 3D (Shift: X/Y axis only); Shift+Alt+Arrows: 12° steps"
        }
        Lasso => "Drag a loop around objects to select them; Shift+drag adds or removes; drag a selection to move it",
        Figure(k) => figure_help(k),
        Bio(crate::bioshapes::BioKind::MembraneArc) => {
            "Click for an upper half membrane; drag from end to end to set its width and direction"
        }
        Bio(_) => "Click for the default size; drag from one side to the other to set its width and direction",
        Erase => "Click to delete; a bond loses one order per click and a label goes before its atom",
        Draw(k) => bond_help(k),
        Ring(6, true) | Ring(5, true) | Cyclopentadiene => {
            "Click: place; drag: turn it; click a bond to fuse, an atom to spiro-fuse; Ctrl: with a circle; Shift: start single"
        }
        Ring(..) => "Click: place; drag: turn it (Alt: free); click a bond to fuse, an atom to spiro-fuse (Alt: through a bond)",
        Atom(_) => "Click an atom to change its element, or empty space for a new atom",
        Labeled(..) => "Click an atom to give it this isotope label",
        Charge(1) => "Click an atom to raise its charge by one",
        Charge(_) => "Click an atom to lower its charge by one",
        LonePair => "Click an atom to add a lone pair (up to four, then none)",
        Text => "Click empty space for a caption or a caption to edit it; click an atom to type its label",
        Arrow => arrow_help(Kind::Forward),
        Pan => "Drag to move the view; scroll to zoom (Space+drag pans with any tool)",
        Chain => "Drag for a zig-zag chain (atom count at the pointer); click to type a count; Alt+click repeats it",
        Chair(_) => "Click to place a chair cyclohexane; click a bond to fuse it; drag to turn it",
        Snake => "Drag: an atom every bond length along the pointer path",
        Symbol(k) => symbol_help(k),
        Tlc => "Click: 3-lane plate; drag: a plate filling the box; click in a plate: a spot at that Rf; Alt+drag a lane: shift it; Ctrl+drag a lane label: copy the lane",
        Pen(false) => "Drag to start; press and drag for each smooth point, click for a corner; click the first point to close",
        Pen(true) => "Click a curve, then drag anchors or handles; click empty space to extend; Alt+Shift+click removes a point",
        AtomMap => "Drag from a reactant atom to its product atom to map both; drag a mapped atom to empty space to unmap",
        Query(q) => query_help(q),
        MassFrag => "Drag across bonds to label the fragments with formula and mass; Alt+drag keeps a curved cut",
        SynthCut(false) => "Drag across product bonds: the fragments, a forward arrow, then the product",
        SynthCut(true) => "Drag across product bonds: a retrosynthetic arrow and the precursors to the right",
        Table => "Drag: 2 × 2 table; click: Insert Table…; click a cell to edit it; drag a border to resize",
        PeakAssign => "Click a spectrum peak, then an atom (or drag between them) to link them; again to unlink",
        Plasmid => "Click: new plasmid map (drag: its radius); drag along the ring: region; click the ring: marker; drag a region's end, middle, marker or label to move it",
        Integrate => "Drag across a spectrum to integrate that range; click an integral to remove it",
        Baseline => "Click a spectrum to place a baseline point (click it again to remove it); drag across a range to flatten the trace there. Subtract the baseline in the Spectrum bar",
        Monomer => "Click empty space for the chosen monomer, a residue to put the insertion point after it (Alt+click replaces it); then type one-letter codes",
        Gel => "Click: 4-lane gel; drag: one lane per 40 pt; Alt+click in a lane adds a band; Alt+drag: shift a lane or move a size label; Ctrl+drag a band or lane label copies it",
    }
}

/// Palette button tooltip: name and key, the gesture help, and (for groups
/// with variants) how to reach them.
pub fn palette_tooltip(group: &str, c: Choice, key: &str, variants: bool) -> String {
    let mut s = format!("{group}: {}", c.name());
    if !key.is_empty() {
        s += &format!("   [{key}]");
    }
    s += "\n";
    s += help(c);
    if variants {
        s += "\nHold for variants (or click the corner triangle)";
    }
    s
}
/// Status-bar text while a palette button is hovered.
pub fn palette_hint(c: Choice, key: &str) -> String {
    if key.is_empty() {
        format!("{}: {}", c.name(), help(c))
    } else {
        format!("{} [{key}]: {}", c.name(), help(c))
    }
}

/// The two lines under "Draw your first structure" on the empty canvas.
pub fn empty_canvas(e: &Editor) -> [String; 2] {
    [format!("{}: {}", e.tool.name(), current(e)), LABEL_TIP.into()]
}

/// What the status bar's message field shows.
#[derive(Clone, Debug, PartialEq)]
pub enum Line {
    /// A palette or toolbar hover hint.
    Hint(String),
    /// A key with no binding here (shown for `MISS_SECONDS`).
    Miss(String),
    /// The last status message.
    Status(String),
    /// The active tool's gesture help.
    Help(&'static str),
}

/// Status-bar state: which message is current and the last key miss.
pub struct HelpBar {
    seen_status: String,
    seen_tool: Option<Tool>,
    show_help: bool,
    miss: Option<(String, Instant)>,
}
impl Default for HelpBar {
    fn default() -> Self {
        Self {
            seen_status: String::new(),
            seen_tool: None,
            show_help: true,
            miss: None,
        }
    }
}
/// Messages that report nothing (the tool help replaces them).
fn idle(status: &str) -> bool {
    status.is_empty() || status == "Ready"
}
impl HelpBar {
    /// Picks the line for this frame: a hover hint first, then a recent key
    /// miss, then a status message set since the tool last changed, else the
    /// tool's help.
    pub fn line(&mut self, tool: Tool, help: &'static str, status: &str, hint: Option<&str>, now: Instant) -> Line {
        if status != self.seen_status {
            self.seen_status = status.to_string();
            self.show_help = idle(status);
        }
        if self.seen_tool != Some(tool) {
            if self.seen_tool.is_some() {
                self.show_help = true;
            }
            self.seen_tool = Some(tool);
        }
        if let Some(h) = hint {
            return Line::Hint(h.to_string());
        }
        if let Some((m, t)) = &self.miss {
            if now.saturating_duration_since(*t) < Duration::from_secs_f32(MISS_SECONDS) {
                return Line::Miss(m.clone());
            }
            self.miss = None;
        }
        if self.show_help {
            Line::Help(help)
        } else {
            Line::Status(status.to_string())
        }
    }
    pub fn miss(&mut self, text: String, now: Instant) {
        self.miss = Some((text, now));
    }
    /// The pending key-miss message, if any.
    #[cfg(test)]
    pub fn pending_miss(&self) -> Option<&str> {
        self.miss.as_ref().map(|m| m.0.as_str())
    }
}

/// The message for a key that has no binding over empty canvas.
pub fn miss_text(e: &Editor, ch: char) -> String {
    let t = &e.keys.table;
    if t.get(Object::Atom, ch).is_some() || t.get(Object::Bond, ch).is_some() {
        format!("Hover an atom or bond to use '{ch}'")
    } else {
        format!("'{ch}' has no shortcut here; hover an atom and type a symbol to label it")
    }
}

impl Editor {
    /// A typed character: runs the hotkey of the hotspot, or reports a key
    /// with no binding over empty canvas in the status bar.
    pub fn typed_key(&mut self, ch: char) -> bool {
        if self.hotkey_char(ch) {
            return true;
        }
        if self.hot().is_none() {
            let text = miss_text(self, ch);
            self.help_bar.miss(text, Instant::now());
        }
        false
    }
    /// The status bar's message field for this frame.
    pub fn status_line(&mut self) -> Line {
        let help = current(self);
        let hint = self.cmds.hint.clone();
        self.help_bar.line(self.tool, help, &self.status, hint.as_deref(), Instant::now())
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::palette::groups;

    #[test]
    fn every_palette_choice_has_help() {
        for g in groups() {
            for c in &g.choices {
                let h = help(*c);
                assert!(h.len() > 20, "{}: {} has no help", g.name, c.name());
                assert!(!palette_tooltip(g.name, *c, "", g.choices.len() > 1).is_empty());
            }
        }
        // Tools outside the palette too.
        for t in [Number, Template, Atom(0), Labeled(0, 13), Arrow, Draw(99)] {
            assert!(!tool_help(t).is_empty(), "{}", t.name());
        }
        for &k in Kind::ALL.iter() {
            assert!(!arrow_help(k).is_empty());
        }
        // The examples from the backlog.
        assert!(help(Choice::Tool(Draw(1))).contains("raise its order"));
        assert!(help(Choice::Tool(MassFrag)).contains("Alt+drag"));
        assert!(help(Choice::Tool(Table)).contains("Insert Table"));
    }

    #[test]
    fn status_bar_shows_tool_help_until_a_message_arrives() {
        let mut bar = HelpBar::default();
        let now = Instant::now();
        let h = tool_help(Draw(1));
        assert_eq!(bar.line(Draw(1), h, "Ready", None, now), Line::Help(h));
        // A new message replaces the help…
        assert_eq!(bar.line(Draw(1), h, "Saved x.bond", None, now), Line::Status("Saved x.bond".into()));
        assert_eq!(bar.line(Draw(1), h, "Saved x.bond", None, now), Line::Status("Saved x.bond".into()));
        // …until the tool changes.
        let g = tool_help(Gel);
        assert_eq!(bar.line(Gel, g, "Saved x.bond", None, now), Line::Help(g));
        // A hover hint wins over everything.
        assert_eq!(bar.line(Gel, g, "Saved x.bond", Some("Undo"), now), Line::Hint("Undo".into()));
        // A key miss shows for two seconds.
        bar.miss("Hover an atom or bond to use 'q'".into(), now);
        assert!(matches!(bar.line(Gel, g, "Saved x.bond", None, now + Duration::from_millis(1500)), Line::Miss(_)));
        assert_eq!(bar.line(Gel, g, "Saved x.bond", None, now + Duration::from_millis(2100)), Line::Help(g));
    }

    #[test]
    fn unbound_key_over_empty_canvas_reports_itself() {
        let mut e = Editor::default();
        assert!(e.hot().is_none());
        // 'q' is an atom/bond key only; it does nothing over empty canvas.
        let before = e.doc.clone();
        let q = (b'a'..=b'z')
            .map(char::from)
            .find(|&c| {
                let t = &e.keys.table;
                t.get(Object::Generic, c).is_none() && (t.get(Object::Atom, c).is_some() || t.get(Object::Bond, c).is_some())
            })
            .expect("an atom-only key");
        assert!(!e.typed_key(q));
        assert!(e.doc == before);
        assert_eq!(e.help_bar.pending_miss(), Some(format!("Hover an atom or bond to use '{q}'").as_str()));
        assert!(matches!(e.status_line(), Line::Miss(m) if m.contains(q)));
        // A key with a Generic binding works and reports nothing.
        let mut e = Editor::default();
        assert!(e.typed_key('t'));
        assert!(e.tool == Text && e.help_bar.pending_miss().is_none());
        // A character bound nowhere says so.
        let mut e = Editor::default();
        e.typed_key('§');
        assert!(e.help_bar.pending_miss().unwrap().contains("no shortcut"));
    }

    #[test]
    fn empty_canvas_prompt_follows_the_start_tool() {
        use crate::prefs::{with_test, Prefs, StartTool};
        for st in StartTool::ALL {
            let p = Prefs {
                start_tool: st,
                ..Default::default()
            };
            let e = with_test(p, Editor::default);
            let [first, tip] = empty_canvas(&e);
            assert!(first.contains(tool_help(st.tool())), "{first}");
            assert!(first.starts_with(st.tool().name()));
            assert!(tip.contains("type a symbol"));
        }
        let e = with_test(Prefs { start_tool: StartTool::Select, ..Default::default() }, Editor::default);
        assert!(!empty_canvas(&e)[0].contains("draw a bond"));
    }
}
