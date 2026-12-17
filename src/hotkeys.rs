//! Hotspot hotkeys (WP2): case-sensitive character dispatch on the object
//! under the pointer or the keyboard hotspot.
//!
//! The hotspot is an atom, a bond or nothing. Each has its own table (Atom,
//! Bond, Generic). A key without an entry in the hotspot's table changes
//! nothing and never falls back to tool switching; over empty canvas the
//! status bar says so (`crate::toolhelp`). Only the Generic dialog keys (`=`,
//! `/`, `?`) also work over atoms and bonds.
//!
//! The default tables follow the reference program's default hotkey file.
//! A user file `%APPDATA%\Bondpaper\hotkeys.xml` in the same format
//! (`Objects/Object[type]/Hotkeys/Hotkey[key,command,value]`) replaces the
//! table of every object type it contains.
use crate::editor::{hit_zoom, Editor, Hit, Tool};
use crate::figures::FigureKind;
use crate::model::*;
use crate::sprout::{self, Fuse, Sprout};
use eframe::egui::*;
use emath::Vec2 as V;
use std::sync::OnceLock;

/// The object that receives hotkeys.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Hot {
    Atom(usize),
    Bond(usize),
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Object {
    Atom,
    Bond,
    Generic,
}
impl Object {
    pub const ALL: [Object; 3] = [Object::Atom, Object::Bond, Object::Generic];
    fn from_name(s: &str) -> Option<Self> {
        match s {
            "Atom" => Some(Object::Atom),
            "Bond" => Some(Object::Bond),
            "Generic" => Some(Object::Generic),
            _ => None,
        }
    }
    pub fn title(self) -> &'static str {
        match self {
            Object::Atom => "Over an atom",
            Object::Bond => "Over a bond",
            Object::Generic => "Over empty canvas",
        }
    }
}

#[derive(Clone, Copy, PartialEq)]
pub enum ToolMode {
    Tool(Tool),
    /// The TLC plate drawing tool (click or drag a plate).
    Tlc,
}
impl std::fmt::Debug for ToolMode {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        match self {
            ToolMode::Tool(t) => write!(f, "Tool({})", t.name()),
            ToolMode::Tlc => write!(f, "Tlc"),
        }
    }
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Dialog {
    ChooseNickname,
    Properties,
}

#[derive(Clone, Debug, PartialEq)]
pub enum Action {
    Label(String),
    Sprout(Sprout),
    Charge(i32),
    AttachPoint,
    AtomNumber,
    Select,
    Order(u8),
    Display(u8),
    Position(DoublePos),
    Front,
    Back,
    Fuse(Fuse),
    Tool(ToolMode),
    Dialog(Dialog),
    /// FREE_SITE / UPTO_SITE / EXACT_SITE (WP-I, `crate::query`).
    Site(crate::query::SiteCmd),
}
impl Action {
    pub fn describe(&self) -> String {
        match self {
            Action::Label(s) => format!("Label {s}"),
            Action::Sprout(s) => format!("Sprout {}", s.name()),
            Action::Charge(q) if *q > 0 => "Raise charge".into(),
            Action::Charge(_) => "Lower charge".into(),
            Action::AttachPoint => "Add attachment point".into(),
            Action::AtomNumber => "Show atom number".into(),
            Action::Select => "Select it".into(),
            Action::Order(n) => format!("{} bond", ["", "Single", "Double", "Triple", "Quadruple"][(*n as usize).min(4)]),
            Action::Display(k) => format!("{} bond (again: reverse a wedge)", crate::bonds::kind_name(*k)),
            Action::Position(p) => format!("Double bond {}", match p {
                DoublePos::Left => "left",
                DoublePos::Right => "right",
                DoublePos::Center => "centered",
                DoublePos::Auto => "automatic",
            }),
            Action::Front => "Bring to front at crossings".into(),
            Action::Back => "Send to back at crossings".into(),
            Action::Fuse(f) => {
                let mut s = f.name();
                s[..1].make_ascii_uppercase();
                s
            }
            Action::Tool(ToolMode::Tool(t)) => format!("{} tool", t.name()),
            Action::Tool(ToolMode::Tlc) => "TLC plate tool".into(),
            Action::Dialog(Dialog::ChooseNickname) => "Choose nickname".into(),
            Action::Dialog(Dialog::Properties) => "Properties".into(),
            Action::Site(s) => s.describe(),
        }
    }
}

/// Hotkey tables, one per object type, in file order.
#[derive(Clone, Debug, Default, PartialEq)]
pub struct Table {
    pub atom: Vec<(char, Action)>,
    pub bond: Vec<(char, Action)>,
    pub generic: Vec<(char, Action)>,
    /// AA1 / DNA / RNA residue keys (R6-5, `crate::residue_keys`).
    pub residues: crate::residue_keys::Tables,
}
impl Table {
    pub fn entries(&self, o: Object) -> &Vec<(char, Action)> {
        match o {
            Object::Atom => &self.atom,
            Object::Bond => &self.bond,
            Object::Generic => &self.generic,
        }
    }
    fn entries_mut(&mut self, o: Object) -> &mut Vec<(char, Action)> {
        match o {
            Object::Atom => &mut self.atom,
            Object::Bond => &mut self.bond,
            Object::Generic => &mut self.generic,
        }
    }
    pub fn get(&self, o: Object, c: char) -> Option<&Action> {
        self.entries(o).iter().find(|e| e.0 == c).map(|e| &e.1)
    }
    /// Adds an entry; a later entry for the same key replaces the earlier one.
    fn set(&mut self, o: Object, c: char, a: Action) {
        let v = self.entries_mut(o);
        match v.iter_mut().find(|e| e.0 == c) {
            Some(e) => e.1 = a,
            None => v.push((c, a)),
        }
    }
    #[cfg(test)]
    pub fn len(&self) -> usize {
        self.atom.len() + self.bond.len() + self.generic.len()
    }
    /// The built-in tables.
    pub fn builtin() -> &'static Table {
        static T: OnceLock<Table> = OnceLock::new();
        T.get_or_init(|| parse_xml(DEFAULT_XML).expect("built-in hotkeys").table)
    }
    /// Built-in tables with the object types found in `xml` replaced. A file
    /// that cannot be read keeps the built-in tables; the message explains.
    pub fn with_custom(xml: &str) -> (Table, Option<String>) {
        let mut t = Table::builtin().clone();
        match parse_xml(xml) {
            Ok(p) => {
                for o in p.present {
                    *t.entries_mut(o) = p.table.entries(o).clone()
                }
                for (k, v) in p.table.residues.0 {
                    t.residues.0.insert(k, v);
                }
                let note = (!p.warnings.is_empty()).then(|| {
                    format!(
                        "hotkeys.xml: {}{}",
                        p.warnings[0],
                        if p.warnings.len() > 1 {
                            format!(" (+{} more)", p.warnings.len() - 1)
                        } else {
                            String::new()
                        }
                    )
                });
                (t, note)
            }
            Err(e) => (t, Some(format!("hotkeys.xml not used ({e}); default hotkeys active"))),
        }
    }
}

/// Default tables in the hotkeys.xml format (99 entries: 57 atom, 27 bond,
/// 15 generic).
pub const DEFAULT_XML: &str = r#"<?xml version="1.0" encoding="UTF-8"?>
<Objects>
<Object type="Atom"><Hotkeys>
<Hotkey key="c" command="LABELTEXT" value="C"/>
<Hotkey key="h" command="LABELTEXT" value="H"/>
<Hotkey key="n" command="LABELTEXT" value="N"/>
<Hotkey key="w" command="LABELTEXT" value="N"/>
<Hotkey key="o" command="LABELTEXT" value="O"/>
<Hotkey key="q" command="LABELTEXT" value="O"/>
<Hotkey key="s" command="LABELTEXT" value="S"/>
<Hotkey key="p" command="LABELTEXT" value="P"/>
<Hotkey key="f" command="LABELTEXT" value="F"/>
<Hotkey key="l" command="LABELTEXT" value="Cl"/>
<Hotkey key="C" command="LABELTEXT" value="Cl"/>
<Hotkey key="b" command="LABELTEXT" value="Br"/>
<Hotkey key="B" command="LABELTEXT" value="B"/>
<Hotkey key="i" command="LABELTEXT" value="I"/>
<Hotkey key="d" command="LABELTEXT" value="D"/>
<Hotkey key="r" command="LABELTEXT" value="R"/>
<Hotkey key="x" command="LABELTEXT" value="X"/>
<Hotkey key="L" command="LABELTEXT" value="Li"/>
<Hotkey key="S" command="LABELTEXT" value="Si"/>
<Hotkey key="m" command="LABELTEXT" value="Me"/>
<Hotkey key="e" command="LABELTEXT" value="Et"/>
<Hotkey key="A" command="LABELTEXT" value="Ac"/>
<Hotkey key="P" command="LABELTEXT" value="Ph"/>
<Hotkey key="F" command="LABELTEXT" value="CF3"/>
<Hotkey key="N" command="LABELTEXT" value="NO2"/>
<Hotkey key="O" command="LABELTEXT" value="OMe"/>
<Hotkey key="E" command="LABELTEXT" value="CO2Me"/>
<Hotkey key="M" command="LABELTEXT" value="MgBr"/>
<Hotkey key="Z" command="LABELTEXT" value="N3"/>
<Hotkey key="H" command="LABELTEXT" value="Cbz"/>
<Hotkey key="Q" command="LABELTEXT" value="Fmoc"/>
<Hotkey key="y" command="LABELTEXT" value="Boc"/>
<Hotkey key="!" command="LABELTEXT" value="?"/>
<Hotkey key="1" command="SPROUT" value="1"/>
<Hotkey key="0" command="SPROUT" value="0"/>
<Hotkey key="2" command="SPROUT" value="2"/>
<Hotkey key="3" command="SPROUT" value="3"/>
<Hotkey key="a" command="SPROUT" value="3"/>
<Hotkey key="4" command="SPROUT" value="4"/>
<Hotkey key="5" command="SPROUT" value="5"/>
<Hotkey key="6" command="SPROUT" value="6"/>
<Hotkey key="7" command="SPROUT" value="7"/>
<Hotkey key="8" command="SPROUT" value="8"/>
<Hotkey key="9" command="SPROUT" value="9"/>
<Hotkey key="z" command="SPROUT" value="10"/>
<Hotkey key="v" command="SPROUT" value="11"/>
<Hotkey key="u" command="SPROUT" value="12"/>
<Hotkey key="K" command="SPROUT" value="13"/>
<Hotkey key="k" command="SPROUT" value="14"/>
<Hotkey key="j" command="SPROUT" value="15"/>
<Hotkey key="J" command="SPROUT" value="16"/>
<Hotkey key="&gt;" command="SPROUT" value="?"/>
<Hotkey key="+" command="CHARGE" value="+"/>
<Hotkey key="-" command="CHARGE" value="-"/>
<Hotkey key="." command="ATTACHMENTPOINT" value="True"/>
<Hotkey key="&apos;" command="ATOMNUMBER" value="True"/>
<Hotkey key="g" command="SELECT" value="True"/>
</Hotkeys></Object>
<Object type="Bond"><Hotkeys>
<Hotkey key="1" command="BONDORDER" value="1"/>
<Hotkey key="2" command="BONDORDER" value="2"/>
<Hotkey key="3" command="BONDORDER" value="3"/>
<Hotkey key="d" command="BONDDISPLAY" value="DASHED"/>
<Hotkey key="D" command="BONDDISPLAY" value="TAUTOMERIC"/>
<Hotkey key="b" command="BONDDISPLAY" value="BOLD"/>
<Hotkey key="B" command="BONDDISPLAY" value="DOUBLEBOLD"/>
<Hotkey key="w" command="BONDDISPLAY" value="WEDGED"/>
<Hotkey key="h" command="BONDDISPLAY" value="HASHEDWEDGED"/>
<Hotkey key="W" command="BONDDISPLAY" value="HASHEDWEDGED"/>
<Hotkey key="H" command="BONDDISPLAY" value="HASHED"/>
<Hotkey key="y" command="BONDDISPLAY" value="WAVY"/>
<Hotkey key="l" command="BONDDOUBLEPOSITION" value="LEFT"/>
<Hotkey key="r" command="BONDDOUBLEPOSITION" value="RIGHT"/>
<Hotkey key="c" command="BONDDOUBLEPOSITION" value="CENTER"/>
<Hotkey key="f" command="BONDPOSITION" value="FRONT"/>
<Hotkey key="v" command="FUSERING" value="3"/>
<Hotkey key="4" command="FUSERING" value="4"/>
<Hotkey key="5" command="FUSERING" value="5"/>
<Hotkey key="6" command="FUSERING" value="6"/>
<Hotkey key="7" command="FUSERING" value="7"/>
<Hotkey key="8" command="FUSERING" value="8"/>
<Hotkey key="9" command="FUSERING" value="9"/>
<Hotkey key="0" command="FUSERING" value="10"/>
<Hotkey key="a" command="FUSERING" value="2"/>
<Hotkey key="z" command="FUSERING" value="1"/>
<Hotkey key="g" command="SELECT" value="True"/>
</Hotkeys></Object>
<Object type="Generic"><Hotkeys>
<Hotkey key=" " command="TOOLMODE" value="MARQUEE"/>
<Hotkey key="x" command="TOOLMODE" value="SOLIDBOND"/>
<Hotkey key="X" command="TOOLMODE" value="ACYCLICCHAIN"/>
<Hotkey key="t" command="TOOLMODE" value="TEXT"/>
<Hotkey key="T" command="TOOLMODE" value="BRACKET"/>
<Hotkey key="e" command="TOOLMODE" value="ARROW"/>
<Hotkey key="E" command="TOOLMODE" value="CHEMICALSYMBOLS"/>
<Hotkey key="j" command="TOOLMODE" value="BENZENE"/>
<Hotkey key="J" command="TOOLMODE" value="CYCLOPENTADIENE"/>
<Hotkey key="g" command="TOOLMODE" value="TLCPLATE"/>
<Hotkey key="G" command="TOOLMODE" value="ORBITAL"/>
<Hotkey key="K" command="TOOLMODE" value="MASSFRAGMENTATION"/>
<Hotkey key="=" command="DIALOG" value="CHOOSENICKNAME"/>
<Hotkey key="/" command="DIALOG" value="PROPERTIES"/>
<Hotkey key="?" command="DIALOG" value="PROPERTIES"/>
</Hotkeys></Object>
</Objects>
"#;

pub struct ParsedXml {
    pub table: Table,
    pub present: Vec<Object>,
    pub warnings: Vec<String>,
}

/// Parses a hotkeys.xml document. Entries with reserved keys (function keys,
/// Enter, Backspace, arrows: anything that is not a single character) or
/// unknown commands are skipped with a warning.
pub fn parse_xml(text: &str) -> Result<ParsedXml, String> {
    // Reference files carry a DOCTYPE line; allow it (nothing is fetched).
    let opt = roxmltree::ParsingOptions {
        allow_dtd: true,
        ..Default::default()
    };
    let doc = roxmltree::Document::parse_with_options(text, opt).map_err(|e| e.to_string())?;
    let root = doc.root_element();
    if root.tag_name().name() != "Objects" {
        return Err(format!("root element is <{}>, not <Objects>", root.tag_name().name()));
    }
    let mut out = ParsedXml {
        table: Table::default(),
        present: vec![],
        warnings: vec![],
    };
    for obj in root.children().filter(|n| n.has_tag_name("Object")) {
        let ty = obj.attribute("type").unwrap_or("");
        // Residue object types set one-letter residues (R6-5).
        if let Some(p) = crate::residue_keys::Polymer::from_type(ty) {
            out.table.residues.read(p, obj, &mut out.warnings);
            continue;
        }
        let Some(o) = Object::from_name(ty) else {
            if !ty.is_empty() {
                out.warnings.push(format!("object type {ty} is not supported"))
            }
            continue;
        };
        if !out.present.contains(&o) {
            out.present.push(o)
        }
        for hk in obj.descendants().filter(|n| n.has_tag_name("Hotkey")) {
            let key = hk.attribute("key").unwrap_or("");
            let command = hk.attribute("command").unwrap_or("").trim().to_ascii_uppercase();
            let value = hk.attribute("value").unwrap_or("").trim();
            let mut chars = key.chars();
            let (Some(c), None) = (chars.next(), chars.next()) else {
                out.warnings.push(format!("key \"{key}\" is reserved or not a single character"));
                continue;
            };
            if c.is_control() {
                out.warnings.push("control characters cannot be hotkeys".into());
                continue;
            }
            match command_action(o, &command, value) {
                Ok(a) => out.table.set(o, c, a),
                Err(e) => out.warnings.push(format!("{key}: {e}")),
            }
        }
    }
    Ok(out)
}

fn command_action(o: Object, command: &str, value: &str) -> Result<Action, String> {
    let up = value.to_ascii_uppercase();
    let bad = || Err(format!("{command} value \"{value}\" is not supported"));
    let action = match (o, command) {
        (_, "DIALOG") => match up.as_str() {
            "CHOOSENICKNAME" => Action::Dialog(Dialog::ChooseNickname),
            "PROPERTIES" => Action::Dialog(Dialog::Properties),
            _ => return bad(),
        },
        (Object::Atom | Object::Bond, "SELECT") => Action::Select,
        (Object::Atom, "LABELTEXT") => {
            if value.is_empty() || !crate::labels::storable(value) {
                return bad();
            }
            Action::Label(value.to_string())
        }
        (Object::Atom, "SPROUT") => match Sprout::from_value(value) {
            Some(s) => Action::Sprout(s),
            None => return bad(),
        },
        (Object::Atom, "CHARGE") => match value {
            "+" => Action::Charge(1),
            "-" => Action::Charge(-1),
            v => match v.parse::<i32>() {
                Ok(n) if n != 0 && n.abs() <= 8 => Action::Charge(n),
                _ => return bad(),
            },
        },
        (Object::Atom, "FREE_SITE" | "UPTO_SITE" | "EXACT_SITE") => {
            match crate::query::SiteCmd::parse(command, value) {
                Some(s) => Action::Site(s),
                None => return bad(),
            }
        }
        (Object::Atom, "ATTACHMENTPOINT") => Action::AttachPoint,
        (Object::Atom, "ATOMNUMBER") => Action::AtomNumber,
        (Object::Bond, "BONDORDER") => match value {
            "1" => Action::Order(1),
            "2" => Action::Order(2),
            "3" => Action::Order(3),
            "4" => Action::Order(10),
            _ => return bad(),
        },
        (Object::Bond, "BONDDISPLAY") => Action::Display(match up.as_str() {
            "SOLID" | "PLAIN" => 1,
            "WEDGED" | "WEDGEBEGIN" => 4,
            "HASHEDWEDGED" | "WEDGEDHASHBEGIN" => 5,
            "DASHED" | "DASH" => 6,
            "WAVY" => 7,
            "BOLD" => 8,
            "HASHED" | "HASH" => 9,
            "DOUBLEBOLD" => 11,
            "TAUTOMERIC" => 12,
            "AROMATIC" => 13,
            "DATIVE" => 14,
            "HOLLOWWEDGED" => 15,
            "BOLDWEDGED" => 16,
            "HYDROGENBOND" => 17,
            "DOUBLEEITHER" | "EITHER" => 18,
            _ => return bad(),
        }),
        (Object::Bond, "BONDDOUBLEPOSITION") => Action::Position(match up.as_str() {
            "LEFT" => DoublePos::Left,
            "RIGHT" => DoublePos::Right,
            "CENTER" => DoublePos::Center,
            "AUTO" => DoublePos::Auto,
            _ => return bad(),
        }),
        (Object::Bond, "BONDPOSITION") => match up.as_str() {
            "FRONT" => Action::Front,
            "BACK" => Action::Back,
            _ => return bad(),
        },
        (Object::Bond, "FUSERING") => match Fuse::from_value(value) {
            Some(f) => Action::Fuse(f),
            None => return bad(),
        },
        (Object::Generic, "TOOLMODE") => match tool_mode(&up) {
            Some(t) => Action::Tool(t),
            None => return Err(format!("tool {value} is not available")),
        },
        _ => return Err(format!("command {command} is not supported for {o:?}")),
    };
    Ok(action)
}

/// Bondpaper tool for a TOOLMODE value (closest equivalent where Bondpaper
/// has no dedicated tool).
pub fn tool_mode(v: &str) -> Option<ToolMode> {
    use Tool::*;
    Some(ToolMode::Tool(match v {
        "LASSO" => Lasso,
        "3DTRACKBALL" => Perspective,
        "MARQUEE" => Select,
        "ERASER" => Erase,
        "TEXT" => Text,
        "SOLIDBOND" => Draw(1),
        "MULTIBOND" => Draw(2),
        "DASHEDBOND" => Draw(6),
        "HASHEDBOND" => Draw(9),
        "HASHEDWEDGEDBOND" => Draw(5),
        "WEDGEDBOND" => Draw(4),
        "HOLLOWWEDGEDBOND" => Draw(15),
        "BOLDBOND" => Draw(8),
        "WAVYBOND" => Draw(7),
        "ARROW" => Arrow,
        "ORBITAL" => Figure(FigureKind::POrbital),
        "DRAWINGELEMENTS" => Figure(FigureKind::Rectangle),
        "BRACKET" => Figure(FigureKind::Brackets),
        "PEN" => Figure(FigureKind::Polygon),
        "BENZENE" => Ring(6, true),
        "CYCLOPENTADIENE" => Cyclopentadiene,
        "CYCLOHEXANECHAIR1" => Chair(1),
        "CYCLOHEXANECHAIR2" => Chair(2),
        "CYCLOHEXANE" => Ring(6, false),
        "CYCLOOCTANE" => Ring(8, false),
        "CYCLOHEPTANE" => Ring(7, false),
        "CYCLOPENTANE" => Ring(5, false),
        "CYCLOBUTANE" => Ring(4, false),
        "CYCLOPROPANE" => Ring(3, false),
        "TEMPLATE" => Template,
        "ACYCLICCHAIN" => Chain,
        "SNAKINGCHAIN" => Snake,
        // Chemical symbols tool (WP8), starting with the circled plus.
        "CHEMICALSYMBOLS" => Symbol(crate::symbols::SymKind::CirclePlus),
        "TLCPLATE" => return Some(ToolMode::Tlc),
        // Query Tools group, starting with the Free Site tool (WP-I).
        "QUERY" => Query(crate::enhanced::QueryTool::FreeSite),
        // Fragmentation group (R4-2).
        "MASSFRAGMENTATION" => MassFrag,
        "SYNTHESIS" => SynthCut(false),
        "RETROSYNTHESIS" => SynthCut(true),
        _ => return None,
    }))
}

/// Location of the user hotkey file.
pub fn user_file() -> Option<std::path::PathBuf> {
    std::env::var_os("APPDATA").map(|d| std::path::PathBuf::from(d).join("Bondpaper").join("hotkeys.xml"))
}
/// Tables in use: the built-in ones, or those from the user file.
fn active() -> &'static (Table, Option<String>) {
    static A: OnceLock<(Table, Option<String>)> = OnceLock::new();
    A.get_or_init(|| match user_file().and_then(|p| std::fs::read_to_string(p).ok()) {
        Some(text) => Table::with_custom(&text),
        None => (Table::builtin().clone(), None),
    })
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum PropTarget {
    Atom(usize),
    Bond(usize),
    Selection,
}

/// Editor-side hotkey state.
pub struct KeyState {
    pub table: Table,
    /// Hotspot object (persists when the pointer leaves the canvas).
    pub hot: Option<Hot>,
    /// Set by keyboard navigation; the pointer takes over once it moves.
    pub lock: bool,
    screen: Option<Pos2>,
    /// Pointer in world coordinates while it is over the canvas.
    pub pointer: Option<V>,
    /// Last atom that held the hotspot.
    pub remembered: Option<usize>,
    pub last_draw: Option<Tool>,
    pub last_select: Option<Tool>,
    space: bool,
    pub space_panned: bool,
    pub props: Option<PropTarget>,
    notice: Option<String>,
}
impl Default for KeyState {
    fn default() -> Self {
        let (table, notice) = active().clone();
        Self {
            table,
            hot: None,
            lock: false,
            screen: None,
            pointer: None,
            remembered: None,
            last_draw: None,
            last_select: None,
            space: false,
            space_panned: false,
            props: None,
            notice,
        }
    }
}

fn valid(d: &Doc, h: Hot) -> bool {
    match h {
        Hot::Atom(i) => i < d.atoms.len(),
        Hot::Bond(i) => i < d.bonds.len() && d.bonds[i].0 < d.atoms.len() && d.bonds[i].1 < d.atoms.len(),
    }
}
fn hot_pos(d: &Doc, h: Hot) -> V {
    match h {
        Hot::Atom(i) => d.atoms[i].p,
        Hot::Bond(i) => (d.atoms[d.bonds[i].0].p + d.atoms[d.bonds[i].1].p) * 0.5,
    }
}
fn from_hit(h: Hit) -> Option<Hot> {
    match h {
        Hit::Node(i) => Some(Hot::Atom(i)),
        Hit::Edge(i) => Some(Hot::Bond(i)),
        _ => None,
    }
}
/// True when a selection drag on empty canvas should draw a lasso: the Lasso
/// tool, or the Marquee (Select) tool with Alt held, and the reverse.
pub fn lasso_active(tool: Tool, alt: bool) -> bool {
    match tool {
        Tool::Lasso => !alt,
        Tool::Select => alt,
        _ => false,
    }
}

/// Called once per canvas frame with the pointer: the hovered atom or bond
/// becomes the hotspot unless keyboard navigation placed it and the pointer
/// has not moved since.
pub fn track_pointer(ed: &mut Editor, hovered: bool, q: V, screen: Pos2) {
    let hit = if hovered { from_hit(hit_zoom(&ed.doc, q, ed.zoom)) } else { None };
    let ks = &mut ed.keys;
    if hovered {
        let moved = ks.screen.is_none_or(|s| s.distance(screen) > 0.5);
        ks.screen = Some(screen);
        ks.pointer = Some(q);
        if moved || !ks.lock {
            ks.lock = false;
            ks.hot = hit;
            if let Some(Hot::Atom(i)) = hit {
                ks.remembered = Some(i)
            }
        }
    } else {
        ks.screen = None;
        ks.pointer = None;
    }
    if ks.hot.is_some_and(|h| !valid(&ed.doc, h)) {
        ks.hot = None
    }
    ed.hotspot = if hovered && !ks.lock {
        Some(q)
    } else {
        ks.hot.map(|h| hot_pos(&ed.doc, h))
    };
}

/// Paints the hotspot: a light-blue disc with a green dot on an atom, a
/// light-blue band on a bond.
pub fn paint_hotspot(ed: &Editor, d: &Doc, painter: &Painter, o: Pos2, z: f32) {
    let Some(h) = ed.hot() else { return };
    if !valid(d, h) {
        return;
    }
    let fill = Color32::from_rgba_unmultiplied(120, 190, 255, 90);
    match h {
        Hot::Atom(i) => {
            let c = o + d.atoms[i].p * z;
            painter.circle_filled(c, 11. * z.max(0.5), fill);
            painter.circle_filled(c, 2.6, Color32::from_rgb(40, 170, 70));
        }
        Hot::Bond(i) => {
            let (a, b) = (d.atoms[d.bonds[i].0].p, d.atoms[d.bonds[i].1].p);
            let len = (b - a).length();
            if len < 1. {
                return;
            }
            let u = (b - a) / len;
            let n = u.rot90() * 6.;
            let inset = (len * 0.2).min(10.);
            let (a, b) = (a + u * inset, b - u * inset);
            let pts = [a + n, b + n, b - n, a - n].map(|p| o + p * z);
            painter.add(Shape::convex_polygon(pts.to_vec(), fill, Stroke::NONE));
        }
    }
}

impl Editor {
    /// The object that receives hotkeys now.
    pub fn hot(&self) -> Option<Hot> {
        if let Some(h) = self.keys.hot.filter(|&h| valid(&self.doc, h)) {
            return Some(h);
        }
        if self.keys.lock {
            return None;
        }
        from_hit(hit_zoom(&self.doc, self.hotspot?, self.zoom))
    }
    /// Places the hotspot from the keyboard.
    pub fn set_hot(&mut self, h: Option<Hot>) {
        let h = h.filter(|&h| valid(&self.doc, h));
        self.keys.hot = h;
        self.keys.lock = true;
        if let Some(Hot::Atom(i)) = h {
            self.keys.remembered = Some(i)
        }
        self.hotspot = h.map(|h| hot_pos(&self.doc, h));
    }
    /// Runs the hotkey for character `c` on the hotspot. Returns true when it
    /// had an entry. Keys without an entry do nothing.
    pub fn hotkey_char(&mut self, c: char) -> bool {
        // The Monomer tool takes one-letter residue codes (R12-H2).
        if crate::biopoly::typed(self, c) {
            return true;
        }
        let target = self.hot();
        // Over a sequence residue, the AA1 / DNA / RNA keys come first (R6-5).
        if let Some(Hot::Atom(i)) = target {
            let t = &self.keys.table.residues;
            let label = &self.doc.atoms[i].e;
            if crate::residue_keys::handles(t, label, c) {
                if let Some(label) = crate::residue_keys::key_label(t, label, c) {
                    self.run_hotkey(target, Action::Label(label));
                }
                return true;
            }
        }
        let t = &self.keys.table;
        let dialog = |a: &&Action| matches!(a, Action::Dialog(_));
        let action = match target {
            Some(Hot::Atom(_)) => t
                .get(Object::Atom, c)
                .or_else(|| t.get(Object::Generic, c).filter(dialog)),
            Some(Hot::Bond(_)) => t
                .get(Object::Bond, c)
                .or_else(|| t.get(Object::Generic, c).filter(dialog)),
            None => t.get(Object::Generic, c),
        }
        .cloned();
        match action {
            Some(a) => {
                self.run_hotkey(target, a);
                true
            }
            None => false,
        }
    }
    fn run_hotkey(&mut self, target: Option<Hot>, action: Action) {
        let mut d = self.doc.clone();
        let name: &str = match (target, action) {
            (Some(Hot::Atom(i)), a) => match a {
                Action::Label(s) => {
                    let ids = if self.selection.atoms.contains(&i) {
                        self.selection.atoms.clone()
                    } else {
                        vec![i]
                    };
                    for j in ids {
                        d.set_label(j, &s)
                    }
                    "Label"
                }
                Action::Sprout(s) => {
                    let Some(g) = sprout::apply(&mut d, i, s) else { return };
                    self.cmds.action = Some("Sprout".into());
                    self.change(d);
                    self.set_hot(Some(Hot::Atom(g.hot)));
                    if g.edit_label {
                        self.open_label_editor(g.hot)
                    }
                    return;
                }
                Action::Charge(x) => {
                    let a = &mut d.atoms[i];
                    a.q = (a.q + x).clamp(-8, 8);
                    "Charge"
                }
                Action::AttachPoint => {
                    // ATTACHMENTPOINT flags the atom itself with a numbered
                    // attachment point (no new atom); a flagged atom or an
                    // attachment node is left alone.
                    let flagged = d
                        .symbols
                        .iter()
                        .any(|s| s.atom == i && s.kind == crate::symbols::SymKind::Diamond);
                    if d.atoms[i].e == "*" || flagged {
                        return;
                    }
                    crate::symbols::attach(&mut d, i, crate::symbols::SymKind::Diamond, None);
                    "Attachment Point"
                }
                Action::Site(s) => {
                    let ids = if self.selection.atoms.contains(&i) {
                        self.selection.atoms.clone()
                    } else {
                        vec![i]
                    };
                    for j in ids {
                        crate::query::apply_site(&mut d, j, s)
                    }
                    "Free Sites"
                }
                Action::AtomNumber => {
                    let n = &mut d.atoms[i].number;
                    if n.empty() {
                        n.text = (i + 1).to_string()
                    }
                    n.hidden = false;
                    "Atom Number"
                }
                Action::Select => {
                    self.tool = Tool::Select;
                    self.selection = Default::default();
                    self.selection.atoms = vec![i];
                    return;
                }
                Action::Dialog(k) => return self.open_dialog(k, target),
                _ => return,
            },
            (Some(Hot::Bond(i)), a) => match a {
                Action::Order(n) => {
                    d.set_kind(i, n);
                    "Bond Order"
                }
                Action::Display(k) => {
                    if d.bonds[i].2 == k && matches!(k, 4 | 5 | 14 | 15 | 16) {
                        d.click_bond(i, k)
                    } else {
                        d.set_kind(i, k)
                    }
                    "Bond Type"
                }
                Action::Position(p) => {
                    d.set_double_pos(i, p);
                    "Bond Position"
                }
                Action::Front => {
                    d.bring_front(i);
                    "Bring to Front"
                }
                Action::Back => {
                    d.send_back(i);
                    "Send to Back"
                }
                Action::Fuse(f) => {
                    let pointer = self.keys.pointer.filter(|_| !self.keys.lock);
                    let side = sprout::fuse_side(&d, i, pointer);
                    sprout::fuse(&mut d, i, f, side);
                    "Fuse Ring"
                }
                Action::Select => {
                    // The bond itself is selected (WP-E): Delete then
                    // removes only the bond.
                    self.tool = Tool::Select;
                    self.selection = Default::default();
                    self.selection.bonds = vec![i];
                    return;
                }
                Action::Dialog(k) => return self.open_dialog(k, target),
                _ => return,
            },
            (None, a) => {
                match a {
                    Action::Tool(ToolMode::Tool(t)) => {
                        self.start = None;
                        self.tool = t;
                        self.selection = Default::default()
                    }
                    // Generic `g` selects the TLC plate drawing tool (WP-D).
                    Action::Tool(ToolMode::Tlc) => {
                        self.start = None;
                        self.tool = Tool::Tlc;
                        self.selection = Default::default()
                    }
                    Action::Dialog(k) => self.open_dialog(k, None),
                    _ => {}
                }
                return;
            }
        };
        self.cmds.action = Some(name.into());
        self.change(d)
    }
    fn open_dialog(&mut self, k: Dialog, target: Option<Hot>) {
        match k {
            Dialog::ChooseNickname => self.choose_nickname(false),
            Dialog::Properties => {
                self.keys.props = Some(match target {
                    Some(Hot::Atom(i)) => {
                        if !self.selection.atoms.contains(&i) {
                            self.selection = Default::default();
                            self.selection.atoms = vec![i]
                        }
                        PropTarget::Atom(i)
                    }
                    Some(Hot::Bond(i)) => PropTarget::Bond(i),
                    None => PropTarget::Selection,
                })
            }
        }
    }
    /// Backspace/Delete on the hotspot: a label goes first, then the atom; a
    /// bond is deleted. A selection is deleted instead when there is one.
    pub fn hotkey_delete(&mut self) -> bool {
        // The Monomer tool deletes a whole residue and rejoins the chain
        // (R12-H2).
        if let Some(Hot::Atom(i)) = self.hot() {
            if crate::biopoly::delete_at(self, i) {
                return true;
            }
        }
        if self.selection.len() > 0 {
            self.delete();
            return true;
        }
        let mut d = self.doc.clone();
        match self.hot() {
            Some(Hot::Atom(i)) => {
                let a = &mut d.atoms[i];
                let labeled = a.e != "C"
                    || a.q != 0
                    || a.isotope != 0
                    || a.fixed_h.is_some()
                    || a.radical != Radical::None;
                if labeled {
                    a.relabel("C");
                    a.isotope = 0;
                    a.fixed_h = None;
                    a.radical = Radical::None;
                    a.q = 0;
                    self.cmds.action = Some("Remove Label".into());
                    self.change(d)
                } else {
                    d.remove(vec![i]);
                    self.cmds.action = Some("Delete Atom".into());
                    self.change(d);
                    self.set_hot(None)
                }
                true
            }
            Some(Hot::Bond(i)) => {
                d.remove_bond(i);
                self.cmds.action = Some("Delete Bond".into());
                self.change(d);
                self.set_hot(None);
                true
            }
            None => false,
        }
    }
    /// Enter: with a whole molecule selected, put the hotspot on its most
    /// useful atom; on an atom, open the label editor.
    pub fn hotkey_enter(&mut self) -> bool {
        if let Some(i) = placement(&self.doc, &self.selection.atoms, self.keys.remembered) {
            self.selection = Default::default();
            self.set_hot(Some(Hot::Atom(i)));
            return true;
        }
        if let Some(Hot::Atom(i)) = self.hot() {
            self.open_label_editor(i);
            return true;
        }
        false
    }
    /// Arrow key without a selection: walk atom -> bond -> atom toward `dir`.
    pub fn walk(&mut self, dir: V) -> bool {
        let dir = dir.normalized();
        let d = &self.doc;
        let next = match self.hot() {
            Some(Hot::Atom(i)) => d
                .bonds
                .iter()
                .enumerate()
                .filter(|(_, b)| b.0 == i || b.1 == i)
                .map(|(k, b)| (k, (d.atoms[b.0 + b.1 - i].p - d.atoms[i].p).normalized().dot(dir)))
                .filter(|x| x.1 > 0.1)
                .max_by(|x, y| x.1.total_cmp(&y.1))
                .map(|x| Hot::Bond(x.0)),
            Some(Hot::Bond(k)) => {
                let mid = hot_pos(d, Hot::Bond(k));
                [d.bonds[k].0, d.bonds[k].1]
                    .into_iter()
                    .map(|a| (a, (d.atoms[a].p - mid).normalized().dot(dir)))
                    .filter(|x| x.1 > 0.1)
                    .max_by(|x, y| x.1.total_cmp(&y.1))
                    .map(|x| Hot::Atom(x.0))
            }
            None => None,
        };
        match next {
            Some(h) => {
                self.set_hot(Some(h));
                true
            }
            None => false,
        }
    }
    /// Shift+Arrow: jump about three bonds toward `dir` within the molecule.
    pub fn jump(&mut self, dir: V) -> bool {
        let dir = dir.normalized();
        let Some(from) = self.hot_atom_toward(dir) else { return false };
        let d = &self.doc;
        let p = d.atoms[from].p;
        let len = d.bond_length();
        // Graph distance from `from`; prefer atoms three bonds away, then the
        // ones best aligned with the arrow.
        let g = crate::bonds::Graph::new(d);
        let mut dist = vec![usize::MAX; d.atoms.len()];
        dist[from] = 0;
        let mut queue = std::collections::VecDeque::from([from]);
        while let Some(x) = queue.pop_front() {
            for &(y, _) in &g.adj[x] {
                if dist[y] == usize::MAX {
                    dist[y] = dist[x] + 1;
                    queue.push_back(y)
                }
            }
        }
        let score = |j: usize| {
            let v = d.atoms[j].p - p;
            (dist[j].abs_diff(3), -v.normalized().dot(dir))
        };
        let best = (0..d.atoms.len())
            .filter(|&j| j != from && dist[j] != usize::MAX && (d.atoms[j].p - p).dot(dir) > 0.25 * len)
            .min_by(|&x, &y| {
                let (a, b) = (score(x), score(y));
                a.0.cmp(&b.0).then(a.1.total_cmp(&b.1))
            });
        match best {
            Some(j) => {
                self.set_hot(Some(Hot::Atom(j)));
                true
            }
            None => false,
        }
    }
    /// Shift+Alt+Arrow: move to the nearest other fragment toward `dir`.
    pub fn jump_fragment(&mut self, dir: V) -> bool {
        let dir = dir.normalized();
        let Some(from) = self.hot_atom_toward(dir) else { return false };
        let d = &self.doc;
        let p = d.atoms[from].p;
        let own = d.component(from);
        let best = (0..d.atoms.len())
            .filter(|j| !own.contains(j))
            .map(|j| {
                let v = d.atoms[j].p - p;
                let along = v.dot(dir);
                (j, along, along + 2. * (v - dir * along).length())
            })
            .filter(|x| x.1 > 1.)
            .min_by(|x, y| x.2.total_cmp(&y.2));
        match best {
            Some((j, ..)) => {
                self.set_hot(Some(Hot::Atom(j)));
                true
            }
            None => false,
        }
    }
    fn hot_atom_toward(&self, dir: V) -> Option<usize> {
        match self.hot()? {
            Hot::Atom(i) => Some(i),
            Hot::Bond(k) => {
                let b = &self.doc.bonds[k];
                let (pa, pb) = (self.doc.atoms[b.0].p, self.doc.atoms[b.1].p);
                Some(if (pb - pa).dot(dir) >= 0. { b.1 } else { b.0 })
            }
        }
    }
    /// Ctrl+Alt+Tab: toggle between the selection tool and the last drawing tool.
    pub fn toggle_select_tool(&mut self) {
        let old = self.tool;
        if matches!(old, Tool::Select | Tool::Lasso) {
            self.tool = self.keys.last_draw.unwrap_or(Tool::Draw(1));
            self.keys.last_select = Some(old);
        } else {
            self.tool = self.keys.last_select.unwrap_or(Tool::Select);
            self.keys.last_draw = Some(old);
        }
        self.start = None
    }
    fn track_tools(&mut self) {
        match self.tool {
            Tool::Select | Tool::Lasso => self.keys.last_select = Some(self.tool),
            Tool::Pan => {}
            t => self.keys.last_draw = Some(t),
        }
    }
}

/// Atom that receives the hotspot when Enter is pressed with a whole molecule
/// selected: its single heteroatom; with a reaction arrow, the heteroatom (or
/// atom) farthest from the arrowhead; otherwise the remembered hotspot, the
/// right-most heteroatom, or the right-most atom.
pub fn placement(d: &Doc, selected: &[usize], remembered: Option<usize>) -> Option<usize> {
    let &first = selected.first()?;
    if first >= d.atoms.len() {
        return None;
    }
    let comp = d.component(first);
    if !comp.iter().all(|j| selected.contains(j)) {
        return None;
    }
    let hetero: Vec<usize> = comp
        .iter()
        .copied()
        .filter(|&j| !matches!(d.atoms[j].e.as_str(), "C" | "H"))
        .collect();
    if hetero.len() == 1 {
        return Some(hetero[0]);
    }
    let pool = if hetero.is_empty() { &comp } else { &hetero };
    if !d.arrows.is_empty() {
        let c = comp.iter().fold(V::ZERO, |s, &j| s + d.atoms[j].p) / comp.len() as f32;
        let head = d
            .arrows
            .iter()
            .map(|a| a.1)
            .min_by(|x, y| (*x - c).length().total_cmp(&(*y - c).length()))?;
        return pool
            .iter()
            .copied()
            .max_by(|&x, &y| (d.atoms[x].p - head).length().total_cmp(&(d.atoms[y].p - head).length()));
    }
    if let Some(r) = remembered.filter(|r| comp.contains(r)) {
        return Some(r);
    }
    pool.iter()
        .copied()
        .max_by(|&x, &y| d.atoms[x].p.x.total_cmp(&d.atoms[y].p.x))
}

/// Character for an egui key plus Shift (US layout), for code paths that only
/// have `Key` events.
pub fn key_char(key: Key, shift: bool) -> Option<char> {
    let c = match key {
        Key::Num1 if shift => return Some('!'),
        Key::Period if shift => return Some('>'),
        Key::Slash if shift => return Some('?'),
        Key::Equals if shift => return Some('+'),
        Key::Minus => '-',
        Key::Quote => '\'',
        Key::Plus => '+',
        Key::Equals => '=',
        Key::Period => '.',
        Key::Slash => '/',
        Key::Questionmark => '?',
        Key::Exclamationmark => '!',
        _ => {
            let mut chars = key.name().chars();
            let c = chars.next()?;
            if chars.next().is_some() || !c.is_ascii_alphanumeric() {
                return None;
            }
            c
        }
    };
    Some(match key {
        _ if c.is_ascii_alphabetic() => {
            if shift {
                c.to_ascii_uppercase()
            } else {
                c.to_ascii_lowercase()
            }
        }
        _ => c,
    })
}

/// Modified chords that belong to the hotspot layer (run before the menu
/// accelerators, which swallow all other modified chords).
pub fn pre_dispatch(ed: &mut Editor, c: &Context) -> bool {
    ed.track_tools();
    if let Some(n) = ed.keys.notice.take() {
        ed.status = n
    }
    let events = c.input(|i| i.events.clone());
    let mut used = false;
    for e in events {
        if let Event::Key {
            key,
            pressed: true,
            modifiers: m,
            ..
        } = e
        {
            let ctrl = m.command || m.ctrl;
            if key == Key::Tab && ctrl && m.alt && !m.shift {
                ed.toggle_select_tool();
                used = true
            } else if m.alt && m.shift && !ctrl && ed.selection.len() == 0 {
                if let Some(v) = arrow(key) {
                    ed.jump_fragment(v);
                    used = true
                }
            } else if m.alt && m.shift && !ctrl {
                // 3D rotation of the selection, 12° per press (R5-4).
                if let Some(v) = arrow(key) {
                    crate::perspective::rotate_step(ed, v);
                    used = true
                }
            }
        }
    }
    used
}
fn arrow(key: Key) -> Option<V> {
    Some(match key {
        Key::ArrowUp => V::new(0., -1.),
        Key::ArrowDown => V::new(0., 1.),
        Key::ArrowLeft => V::new(-1., 0.),
        Key::ArrowRight => V::new(1., 0.),
        _ => return None,
    })
}

/// Unmodified keys: typed characters go to the hotspot tables; Enter,
/// Backspace/Delete, arrows, Esc and Space are handled here.
pub fn handle_keys(ed: &mut Editor, c: &Context) {
    let events = c.input(|i| i.events.clone());
    for e in events {
        match e {
            Event::Text(t) => {
                for ch in t.chars().filter(|ch| !ch.is_whitespace() && !ch.is_control()) {
                    // An unbound key over empty canvas says so (R5-1).
                    ed.typed_key(ch);
                }
            }
            Event::Key {
                key,
                pressed: true,
                repeat,
                modifiers: m,
                ..
            } => match key {
                Key::Enter => {
                    if ed.hotkey_enter() {
                        c.input_mut(|i| i.consume_key(Modifiers::NONE, Key::Enter));
                    }
                }
                Key::Backspace | Key::Delete => {
                    ed.hotkey_delete();
                }
                Key::Escape => ed.selection = Default::default(),
                Key::Space if !repeat => {
                    ed.keys.space = true;
                    ed.keys.space_panned = false
                }
                k => {
                    if let Some(v) = arrow(k) {
                        if ed.selection.len() > 0 {
                            ed.nudge(v * if m.shift { 10. } else { 1. })
                        } else if m.shift {
                            ed.jump(v);
                        } else {
                            ed.walk(v);
                        }
                    }
                }
            },
            Event::Key {
                key: Key::Space,
                pressed: false,
                ..
            } => {
                // A tap (no pan) runs the Generic Space entry.
                if std::mem::take(&mut ed.keys.space) && !ed.keys.space_panned && ed.hot().is_none() {
                    ed.hotkey_char(' ');
                }
            }
            _ => {}
        }
    }
}

/// Help window contents generated from the active tables.
pub fn help_grid(ed: &Editor, ui: &mut Ui) {
    for o in Object::ALL {
        ui.strong(o.title());
        Grid::new(("hotkeys", o as usize)).num_columns(2).spacing([18., 2.]).striped(true).show(ui, |ui| {
            for (c, a) in ed.keys.table.entries(o) {
                ui.monospace(if *c == ' ' { "Space".to_string() } else { c.to_string() });
                ui.label(a.describe());
                ui.end_row()
            }
        });
        ui.add_space(6.);
    }
    ui.strong("Hotspot keys");
    Grid::new("hotspot-keys").num_columns(2).spacing([18., 2.]).show(ui, |ui| {
        for (k, v) in [
            ("Arrows", "Walk the hotspot atom → bond → atom (nudge a selection)"),
            ("Shift+Arrows", "Jump about three bonds (nudge 10 with a selection)"),
            ("Shift+Alt+Arrows", "Jump to the nearest other structure; with a selection, turn it 12° in 3D"),
            ("Enter", "Edit the atom label; with a whole molecule selected, place the hotspot"),
            ("Backspace / Delete", "Remove the label, then the atom; delete the bond"),
            ("Space (tap)", "Marquee selection tool; hold and drag to pan"),
            ("Alt (hold)", "Lasso and marquee swap behavior"),
            ("Ctrl+Alt+Tab", "Selection tool ↔ last drawing tool"),
            ("Esc", "Deselect"),
        ] {
            ui.monospace(k);
            ui.label(v);
            ui.end_row()
        }
    });
    if let Some(p) = user_file() {
        ui.small(format!("Custom table: {}", p.display()));
    }
}

/// Atom, bond or selection properties window opened by `/` or `?`.
pub fn properties_ui(ed: &mut Editor, ctx: &Context) {
    let Some(target) = ed.keys.props else { return };
    let mut open = true;
    let title = match target {
        PropTarget::Atom(_) => "Atom Properties",
        PropTarget::Bond(_) => "Bond Properties",
        PropTarget::Selection => "Properties",
    };
    Window::new(title)
        .id(Id::new("hotkey-properties"))
        .open(&mut open)
        .resizable(false)
        .collapsible(false)
        .show(ctx, |ui| match target {
            PropTarget::Atom(i) if i < ed.doc.atoms.len() => {
                ui.label(format!("Atom {} · {}", i + 1, ed.doc.atoms[i].e));
                if ed.selection.atoms.is_empty() {
                    ed.selection.atoms = vec![i]
                }
                ed.atom_menu(ui);
                // Translation, abundance, abnormal valence, link node (R4-5).
                crate::query_ext::atom_properties_ui(ed, ui)
            }
            PropTarget::Bond(i) if i < ed.doc.bonds.len() => bond_properties(ed, ui, i),
            PropTarget::Selection if !ed.selection.atoms.is_empty() => ed.atom_menu(ui),
            _ => {
                ui.label("Point at an atom or a bond, or select atoms, then press / or ?.");
            }
        });
    if !open {
        ed.keys.props = None
    }
}
fn bond_properties(ed: &mut Editor, ui: &mut Ui, i: usize) {
    let mut d = ed.doc.clone();
    let kind = d.bonds[i].2;
    let mut changed = None;
    ui.small("Type");
    Grid::new("bond-kinds").num_columns(3).show(ui, |ui| {
        for k in 1..=MAX_BOND_KIND {
            if ui.selectable_label(kind == k, crate::bonds::kind_name(k)).clicked() && kind != k {
                d.set_kind(i, k);
                changed = Some("Bond Type")
            }
            if k % 3 == 0 {
                ui.end_row()
            }
        }
    });
    ui.separator();
    ui.small("Double bond position");
    ui.horizontal(|ui| {
        let pos = d.meta(i).pos;
        for (p, name) in [
            (DoublePos::Auto, "Auto"),
            (DoublePos::Left, "Left"),
            (DoublePos::Center, "Center"),
            (DoublePos::Right, "Right"),
        ] {
            if ui.selectable_label(pos == p, name).clicked() && pos != p {
                d.set_double_pos(i, p);
                changed = Some("Bond Position")
            }
        }
    });
    let mut front = d.meta(i).front;
    if ui.checkbox(&mut front, "In front at crossings").changed() {
        if front {
            d.bring_front(i)
        } else {
            d.send_back(i)
        }
        changed = Some("Bond Position")
    }
    if let Some(name) = changed {
        ed.cmds.action = Some(name.into());
        ed.change(d)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::labels::LabelKind;
    use eframe::egui::vec2;

    /// Zig-zag hexane (atoms 0-5) plus an isolated iron (atom 6).
    fn fixture() -> Editor {
        let mut e = Editor::default();
        e.keys.table = Table::builtin().clone();
        for k in 0..6 {
            e.doc.add(vec2(k as f32 * 41.57, if k % 2 == 1 { -24. } else { 0. }), "C");
        }
        for k in 0..5 {
            e.doc.link(k, k + 1, 1)
        }
        e.doc.add(vec2(100., 200.), "Fe");
        e
    }
    fn on(e: &mut Editor, h: Option<Hot>) {
        e.set_hot(h)
    }

    #[test]
    fn default_table_has_99_entries() {
        let t = Table::builtin();
        assert_eq!((t.atom.len(), t.bond.len(), t.generic.len()), (57, 27, 15));
        assert_eq!(t.len(), 99);
        assert!(parse_xml(DEFAULT_XML).unwrap().warnings.is_empty());
    }

    #[test]
    fn every_default_entry_acts() {
        let t = Table::builtin().clone();
        for (c, a) in &t.atom {
            let mut e = fixture();
            let before = e.doc.clone();
            on(&mut e, Some(Hot::Atom(2)));
            assert!(e.hotkey_char(*c), "atom {c}");
            match a {
                Action::Label(s) => {
                    let mut x = before.clone();
                    x.set_label(2, s);
                    assert_eq!(e.doc.atoms[2], x.atoms[2], "label {c}");
                    assert_eq!(e.undo.len(), usize::from(x != before));
                    if ["Me", "Et", "Ph", "CF3", "NO2", "OMe", "CO2Me", "MgBr", "N3", "Cbz", "Fmoc", "Boc"]
                        .contains(&s.as_str())
                    {
                        let p = crate::labels::parse_ctx(&e.doc.atoms[2].e, 2, 2);
                        assert!(
                            matches!(p.kind, LabelKind::Nickname | LabelKind::Formula),
                            "{s}: {:?}",
                            p.kind
                        );
                        assert!(p.expansion.is_some(), "{s} expands");
                    }
                }
                Action::Sprout(_) => {
                    assert!(e.doc.atoms.len() > before.atoms.len(), "sprout {c}");
                    assert!(matches!(e.hot(), Some(Hot::Atom(_))));
                }
                Action::Charge(q) => assert_eq!(e.doc.atoms[2].q, *q),
                Action::AttachPoint => {
                    // The atom itself is flagged; no `*` atom is sprouted.
                    assert_eq!(e.doc.atoms.len(), before.atoms.len());
                    assert!(e.doc.symbols.iter().any(|s| s.atom == 2
                        && s.kind == crate::symbols::SymKind::Diamond));
                }
                Action::AtomNumber => assert_eq!(e.doc.atoms[2].number.text, "3"),
                Action::Select => {
                    assert!(e.tool == Tool::Select);
                    assert_eq!(e.selection.atoms, vec![2]);
                }
                other => panic!("unexpected atom action {other:?}"),
            }
        }
        for (c, a) in &t.bond {
            let mut e = fixture();
            let before = e.doc.clone();
            on(&mut e, Some(Hot::Bond(0)));
            assert!(e.hotkey_char(*c), "bond {c}");
            match a {
                Action::Order(n) => assert_eq!(e.doc.bonds[0].2, *n),
                Action::Display(k) => assert_eq!(e.doc.bonds[0].2, *k),
                Action::Position(p) => assert_eq!(e.doc.meta(0).pos, *p),
                Action::Front => assert!(e.doc.meta(0).front),
                Action::Fuse(f) => {
                    let added = e.doc.atoms.len() - before.atoms.len();
                    let want = match f {
                        Fuse::Ring(n) => n - 2,
                        Fuse::Cyclopentadiene => 3,
                        _ => 4,
                    };
                    assert_eq!(added, want, "fuse {c}");
                }
                Action::Select => {
                    assert_eq!(e.selection.bonds, vec![0]);
                    assert!(e.selection.atoms.is_empty());
                }
                other => panic!("unexpected bond action {other:?}"),
            }
        }
        for (c, a) in &t.generic {
            let mut e = fixture();
            e.tool = Tool::Erase;
            on(&mut e, None);
            if *c == ' ' {
                // Space acts on a tap (release), see `space_tap_selects_marquee`.
                continue;
            }
            assert!(e.hotkey_char(*c), "generic {c}");
            match a {
                Action::Tool(ToolMode::Tool(t)) => assert!(e.tool == *t, "tool {c}"),
                Action::Tool(ToolMode::Tlc) => assert!(e.tool == Tool::Tlc, "g selects the TLC tool"),
                Action::Dialog(Dialog::ChooseNickname) => assert!(e.labels.chooser.is_some()),
                Action::Dialog(Dialog::Properties) => assert_eq!(e.keys.props, Some(PropTarget::Selection)),
                other => panic!("unexpected generic action {other:?}"),
            }
            assert_eq!(e.doc, fixture().doc, "generic {c} must not edit");
        }
    }

    #[test]
    fn case_sensitive_and_no_fallthrough() {
        let mut e = fixture();
        e.tool = Tool::Draw(1);
        on(&mut e, Some(Hot::Atom(0)));
        e.hotkey_char('m');
        assert!(e.tool == Tool::Draw(1), "m over an atom keeps the tool");
        assert_eq!(e.doc.atoms[0].e, "Me");
        assert_eq!(crate::labels::parse(&e.doc.atoms[0].e).kind, LabelKind::Nickname);
        e.hotkey_char('e');
        assert_eq!(e.doc.atoms[0].e, "Et");
        assert!(e.tool == Tool::Draw(1));
        // Keys without an atom entry do nothing.
        let doc = e.doc.clone();
        assert!(!e.hotkey_char('T'));
        assert!(!e.hotkey_char('X'));
        assert_eq!(e.doc, doc);
        assert!(e.tool == Tool::Draw(1));
        // Over a bond: d and D differ.
        on(&mut e, Some(Hot::Bond(1)));
        e.hotkey_char('D');
        assert_eq!(e.doc.bonds[1].2, 12);
        e.hotkey_char('d');
        assert_eq!(e.doc.bonds[1].2, 6);
        e.hotkey_char('B');
        assert_eq!(e.doc.bonds[1].2, 11);
        e.hotkey_char('W');
        assert_eq!(e.doc.bonds[1].2, 5);
        // `l` over a bond sets the position instead of picking the lasso.
        e.hotkey_char('2');
        e.hotkey_char('l');
        assert_eq!(e.doc.meta(1).pos, DoublePos::Left);
        assert!(e.tool == Tool::Draw(1));
        // `=` works over an atom too (Generic dialog).
        on(&mut e, Some(Hot::Atom(3)));
        assert!(e.hotkey_char('='));
        assert!(e.labels.chooser.is_some());
        // Empty canvas: tool keys.
        let mut e = fixture();
        on(&mut e, None);
        e.hotkey_char('X');
        assert!(e.tool == Tool::Chain);
        e.hotkey_char('x');
        assert!(e.tool == Tool::Draw(1));
        e.hotkey_char('T');
        assert!(e.tool == Tool::Figure(FigureKind::Brackets));
        e.hotkey_char('J');
        assert!(e.tool == Tool::Cyclopentadiene);
        assert!(!e.hotkey_char('m'), "m has no Generic entry");
    }

    #[test]
    fn wedge_twice_reverses_and_delete_bond() {
        let mut e = fixture();
        on(&mut e, Some(Hot::Bond(0)));
        e.hotkey_char('w');
        assert_eq!((e.doc.bonds[0].0, e.doc.bonds[0].1, e.doc.bonds[0].2), (0, 1, 4));
        e.hotkey_char('w');
        assert_eq!((e.doc.bonds[0].0, e.doc.bonds[0].1, e.doc.bonds[0].2), (1, 0, 4));
        e.hotkey_char('h');
        e.hotkey_char('h');
        assert_eq!((e.doc.bonds[0].0, e.doc.bonds[0].1, e.doc.bonds[0].2), (0, 1, 5));
        let atoms = e.doc.atoms.len();
        let bonds = e.doc.bonds.len();
        on(&mut e, Some(Hot::Bond(2)));
        assert!(e.hotkey_delete());
        assert_eq!(e.doc.bonds.len(), bonds - 1);
        assert_eq!(e.doc.atoms.len(), atoms);
        assert!(e.doc.find(2, 3).is_none());
        assert!(e.hot().is_none());
    }

    #[test]
    fn atom_delete_two_presses() {
        let mut e = fixture();
        on(&mut e, Some(Hot::Atom(5)));
        e.hotkey_char('o');
        assert_eq!(e.doc.atoms[5].e, "O");
        assert!(e.hotkey_delete());
        assert_eq!(e.doc.atoms[5].e, "C");
        assert_eq!(e.doc.atoms.len(), 7);
        assert!(e.hotkey_delete());
        assert_eq!(e.doc.atoms.len(), 6);
        assert_eq!(e.doc.bonds.len(), 4);
    }

    #[test]
    fn label_applies_to_selection_in_one_step() {
        let mut e = fixture();
        e.selection.atoms = vec![1, 3, 5];
        on(&mut e, Some(Hot::Atom(3)));
        e.hotkey_char('o');
        assert!([1, 3, 5].iter().all(|&i| e.doc.atoms[i].e == "O"));
        assert_eq!(e.undo.len(), 1);
        e.history(true);
        assert!(e.doc.atoms.iter().all(|a| a.e != "O"));
        // A hotspot outside the selection labels only that atom.
        e.selection.atoms = vec![1, 5];
        on(&mut e, Some(Hot::Atom(2)));
        e.hotkey_char('n');
        assert_eq!(e.doc.atoms.iter().filter(|a| a.e == "N").count(), 1);
    }

    #[test]
    fn sprouts_move_the_hotspot() {
        let mut e = fixture();
        e.doc = Doc::default();
        e.doc.add(V::ZERO, "C");
        on(&mut e, Some(Hot::Atom(0)));
        for _ in 0..3 {
            e.hotkey_char('1');
        }
        assert_eq!(e.doc.atoms.len(), 4);
        assert_eq!(e.doc.analyze().formula(), "C4H10");
        assert_eq!(e.hot(), Some(Hot::Atom(3)));
        // `2` on the CH3-CH3 end gives a ketone carbon.
        let mut e = fixture();
        e.doc = Doc::default();
        e.doc.add(V::ZERO, "C");
        e.doc.add(vec2(L, 0.), "C");
        e.doc.link(0, 1, 1);
        on(&mut e, Some(Hot::Atom(1)));
        e.hotkey_char('2');
        assert_eq!(e.doc.analyze().formula(), "C4H8O");
        // `j` twice on Fe: two Cp rings, hotspot stays on the metal.
        let mut e = fixture();
        on(&mut e, Some(Hot::Atom(6)));
        e.hotkey_char('j');
        e.hotkey_char('j');
        assert_eq!(e.hot(), Some(Hot::Atom(6)));
        // Each ring hangs on a multicenter node bonded to Fe (WP-H).
        assert_eq!(e.doc.atoms.len(), 19);
        let fe = e.doc.atoms[6].p;
        assert!(e.doc.atoms[7..13].iter().all(|a| a.p.y > fe.y));
        assert!(e.doc.atoms[13..19].iter().all(|a| a.p.y < fe.y));
    }

    #[test]
    fn arrow_walk_and_jumps() {
        let mut e = fixture();
        on(&mut e, Some(Hot::Atom(0)));
        for _ in 0..4 {
            assert!(e.walk(vec2(1., 0.)));
        }
        assert_eq!(e.hot(), Some(Hot::Atom(2)));
        e.walk(vec2(1., 0.));
        assert_eq!(e.hot(), Some(Hot::Bond(2)));
        e.walk(vec2(-1., 0.));
        assert_eq!(e.hot(), Some(Hot::Atom(2)));
        // Shift+Right from atom 0: about three bonds along.
        on(&mut e, Some(Hot::Atom(0)));
        assert!(e.jump(vec2(1., 0.)));
        assert_eq!(e.hot(), Some(Hot::Atom(3)));
        // Shift+Alt+Down: the iron below.
        assert!(e.jump_fragment(vec2(0., 1.)));
        assert_eq!(e.hot(), Some(Hot::Atom(6)));
        assert!(!e.jump_fragment(vec2(0., 1.)), "nothing further down");
    }

    #[test]
    fn enter_places_hotspot_on_selected_molecule() {
        let mut e = Editor {
            doc: Doc::from_smiles("CC(=O)Oc1ccccc1C(=O)O").unwrap(),
            ..Default::default()
        };
        e.select_all();
        assert!(e.hotkey_enter());
        let Some(Hot::Atom(i)) = e.hot() else { panic!("no hotspot") };
        assert_eq!(e.doc.atoms[i].e, "O");
        assert!(e.selection.atoms.is_empty());
        // One heteroatom wins outright.
        let mut d = Doc::from_smiles("CCCN").unwrap();
        d.atoms[0].p.x = 1000.;
        assert_eq!(d.atoms[placement(&d, &[0, 1, 2, 3], None).unwrap()].e, "N");
        // Partial selection: no placement.
        assert_eq!(placement(&d, &[0, 1], None), None);
        // With an arrow: the atom farthest from the arrowhead.
        let mut d = Doc::default();
        d.add(V::ZERO, "C");
        d.add(vec2(L, 0.), "C");
        d.link(0, 1, 1);
        d.arrows.push(crate::arrows::Shaft::new(vec2(-200., 0.), vec2(-100., 0.), Default::default()));
        assert_eq!(placement(&d, &[0, 1], None), Some(1));
        // Enter on an atom opens the label editor.
        let mut e = fixture();
        on(&mut e, Some(Hot::Atom(1)));
        assert!(e.hotkey_enter());
        assert_eq!(e.labels.edit.as_ref().map(|x| x.atom), Some(1));
    }

    #[test]
    fn ctrl_alt_tab_and_alt_swap() {
        let mut e = fixture();
        e.tool = Tool::Draw(4);
        e.track_tools();
        e.toggle_select_tool();
        assert!(e.tool == Tool::Select);
        e.track_tools();
        e.toggle_select_tool();
        assert!(e.tool == Tool::Draw(4));
        assert!(lasso_active(Tool::Lasso, false));
        assert!(!lasso_active(Tool::Lasso, true));
        assert!(lasso_active(Tool::Select, true));
        assert!(!lasso_active(Tool::Draw(1), true));
    }

    fn key_event(key: Key, pressed: bool, m: Modifiers) -> Event {
        Event::Key {
            key,
            physical_key: None,
            pressed,
            repeat: false,
            modifiers: m,
        }
    }
    fn run(e: &mut Editor, ctx: &Context, m: Modifiers, events: Vec<Event>) {
        let input = RawInput {
            events,
            modifiers: m,
            ..Default::default()
        };
        let _ = ctx.run(input, |c| e.keys(c));
    }

    #[test]
    fn keyboard_events_end_to_end() {
        let ctx = Context::default();
        // Space tap selects the marquee tool; Space with a pan does not.
        let mut e = fixture();
        e.tool = Tool::Draw(1);
        on(&mut e, None);
        run(&mut e, &ctx, Modifiers::NONE, vec![key_event(Key::Space, true, Modifiers::NONE), Event::Text(" ".into())]);
        run(&mut e, &ctx, Modifiers::NONE, vec![key_event(Key::Space, false, Modifiers::NONE)]);
        assert!(e.tool == Tool::Select);
        e.tool = Tool::Draw(1);
        run(&mut e, &ctx, Modifiers::NONE, vec![key_event(Key::Space, true, Modifiers::NONE)]);
        e.keys.space_panned = true;
        run(&mut e, &ctx, Modifiers::NONE, vec![key_event(Key::Space, false, Modifiers::NONE)]);
        assert!(e.tool == Tool::Draw(1));
        // Ctrl+Alt+Tab twice restores the tool.
        let ca = Modifiers {
            ctrl: true,
            command: true,
            alt: true,
            ..Default::default()
        };
        run(&mut e, &ctx, ca, vec![key_event(Key::Tab, true, ca)]);
        assert!(e.tool == Tool::Select);
        run(&mut e, &ctx, ca, vec![key_event(Key::Tab, true, ca)]);
        assert!(e.tool == Tool::Draw(1));
        // Typed characters: Shift+D arrives as "D".
        on(&mut e, Some(Hot::Bond(0)));
        run(&mut e, &ctx, Modifiers::SHIFT, vec![key_event(Key::D, true, Modifiers::SHIFT), Event::Text("D".into())]);
        assert_eq!(e.doc.bonds[0].2, 12);
        // Arrows walk the hotspot when nothing is selected.
        on(&mut e, Some(Hot::Atom(0)));
        for _ in 0..4 {
            run(&mut e, &ctx, Modifiers::NONE, vec![key_event(Key::ArrowRight, true, Modifiers::NONE)]);
        }
        assert_eq!(e.hot(), Some(Hot::Atom(2)));
        // Shift+Alt+Down jumps to the iron.
        let sa = Modifiers {
            shift: true,
            alt: true,
            ..Default::default()
        };
        run(&mut e, &ctx, sa, vec![key_event(Key::ArrowDown, true, sa)]);
        assert_eq!(e.hot(), Some(Hot::Atom(6)));
        // Delete on the hotspot atom: label first? Fe is labeled, so it becomes C.
        run(&mut e, &ctx, Modifiers::NONE, vec![key_event(Key::Delete, true, Modifiers::NONE)]);
        assert_eq!(e.doc.atoms[6].e, "C");
        // Unhandled key over an atom does not switch tools.
        e.tool = Tool::Draw(1);
        run(&mut e, &ctx, Modifiers::NONE, vec![Event::Text("t".into())]);
        assert!(e.tool == Tool::Draw(1));
    }

    #[test]
    fn custom_hotkey_file() {
        let xml = r#"<?xml version="1.0"?>
<!DOCTYPE Objects SYSTEM "hotkeys.dtd">
<Objects>
 <Object type="Atom">
  <Commands><Command id="LABELTEXT" description="Label"/></Commands>
  <Hotkeys>
   <Hotkey key="m" command="LABELTEXT" value="Pr" description="first"/>
   <Hotkey key="m" command="LABELTEXT" value="Et" description="last wins"/>
   <Hotkey key="F5" command="LABELTEXT" value="O"/>
   <Hotkey key="u" command="NOSUCH" value="1"/>
  </Hotkeys>
 </Object>
</Objects>"#;
        let (t, note) = Table::with_custom(xml);
        assert_eq!(t.get(Object::Atom, 'm'), Some(&Action::Label("Et".into())));
        assert_eq!(t.atom.len(), 1, "the file replaces the atom table");
        assert_eq!(t.bond, Table::builtin().bond, "other objects keep their defaults");
        let note = note.unwrap();
        assert!(note.contains("reserved"), "{note}");
        assert!(note.contains("+1 more"), "{note}");
        let mut e = fixture();
        e.keys.table = t;
        on(&mut e, Some(Hot::Atom(0)));
        e.hotkey_char('m');
        assert_eq!(e.doc.atoms[0].e, "Et");
        // Malformed file: defaults and a warning.
        let (t, note) = Table::with_custom("<Objects><Object type=\"Atom\">");
        assert_eq!(&t, Table::builtin());
        assert!(note.unwrap().contains("default hotkeys"));
        let (t, note) = Table::with_custom("<Other/>");
        assert_eq!(&t, Table::builtin());
        assert!(note.is_some());
    }

    #[test]
    fn key_chars() {
        assert_eq!(key_char(Key::D, true), Some('D'));
        assert_eq!(key_char(Key::D, false), Some('d'));
        assert_eq!(key_char(Key::Num1, false), Some('1'));
        assert_eq!(key_char(Key::Period, false), Some('.'));
        assert_eq!(key_char(Key::Enter, false), None);
    }
}
