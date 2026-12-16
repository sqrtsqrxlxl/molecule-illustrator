//! Query extras (R4-5): the Translation, Isotopic Abundance and Abnormal
//! Valence atom properties, per-object Show Query Indicator / Show Reaction
//! Indicator toggles, link nodes (`[CH2]3-7` repeat ranges) and the full
//! Insert Generic Label list (Reaxys generics plus a user file).
//!
//! Exchange: CDXML `Translation`, `IsotopicAbundance`, `AbnormalValence`,
//! `ShowAtomQuery`, `LinkCountLow/High` on nodes and `ShowBondQuery`,
//! `ShowBondRxn` on bonds; MOL V3000 `LINKNODE` and V2000 `M  LIN`
//! (`crate::molquery`). MOL has no fields for translation, abundance or
//! abnormal valence, so those three travel through CDXML and `.bond` only.
use crate::{
    commands::Cmd,
    editor::Editor,
    menus::{Act, Item},
    model::*,
    query::AtomQuery,
    render::Mark,
};
use eframe::egui::{self, vec2, Color32, Vec2 as V};
use serde::{Deserialize, Serialize};
use std::sync::OnceLock;

const TEAL: Color32 = Color32::from_rgb(0, 117, 115);

/// Atom translation: how strictly the atom must be preserved between a
/// query reaction's reactant and product.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Serialize, Deserialize)]
pub enum Translation {
    Equal,
    Broad,
    Narrow,
    Any,
}
impl Translation {
    pub const ALL: [Translation; 4] = [Self::Equal, Self::Broad, Self::Narrow, Self::Any];
    pub fn name(self) -> &'static str {
        match self {
            Self::Equal => "Equal",
            Self::Broad => "Broad",
            Self::Narrow => "Narrow",
            Self::Any => "Any",
        }
    }
    pub fn from_name(s: &str) -> Option<Self> {
        Self::ALL.into_iter().find(|t| t.name().eq_ignore_ascii_case(s.trim()))
    }
    fn short(self) -> &'static str {
        match self {
            Self::Equal => "T=",
            Self::Broad => "Tb",
            Self::Narrow => "Tn",
            Self::Any => "T*",
        }
    }
}

/// Isotopic abundance of a query atom.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Serialize, Deserialize)]
pub enum Abundance {
    Any,
    Natural,
    Enriched,
    Deficient,
    NonNatural,
}
impl Abundance {
    pub const ALL: [Abundance; 5] = [Self::Any, Self::Natural, Self::Enriched, Self::Deficient, Self::NonNatural];
    pub fn name(self) -> &'static str {
        match self {
            Self::Any => "Any",
            Self::Natural => "Natural",
            Self::Enriched => "Enriched",
            Self::Deficient => "Deficient",
            Self::NonNatural => "Nonnatural",
        }
    }
    pub fn from_name(s: &str) -> Option<Self> {
        Self::ALL.into_iter().find(|t| t.name().eq_ignore_ascii_case(s.trim()))
    }
    fn short(self) -> &'static str {
        match self {
            Self::Any => "iso*",
            Self::Natural => "nat",
            Self::Enriched => "enr",
            Self::Deficient => "dfc",
            Self::NonNatural => "nn",
        }
    }
}

/// Indicator text for the R4-5 atom properties (appended to the query note).
pub fn atom_note(q: &AtomQuery) -> Vec<String> {
    let mut v = vec![];
    if let Some(t) = q.translation {
        v.push(t.short().to_string())
    }
    if let Some(a) = q.abundance {
        v.push(a.short().to_string())
    }
    match q.abnormal_valence {
        Some(true) => v.push("AbV".into()),
        Some(false) => v.push("NoAbV".into()),
        None => {}
    }
    v
}

// ---------------------------------------------------------------------------
// Generic labels
// ---------------------------------------------------------------------------

/// Reaxys-style generic groups with a short description of our own.
pub const REAXYS: [(&str, &str, &str); 43] = [
    ("With hydrogen", "AH", "any atom, or H"),
    ("With hydrogen", "QH", "heteroatom, or H"),
    ("With hydrogen", "MH", "metal, or H"),
    ("With hydrogen", "XH", "halogen, or H"),
    ("Any group", "G", "any group"),
    ("Any group", "GH", "any group, or H"),
    ("Any group", "G*", "any group, may close a ring"),
    ("Any group", "GH*", "any group or H, may close a ring"),
    ("Acyclic", "ACY", "acyclic group"),
    ("Acyclic", "ACH", "acyclic group, or H"),
    ("Acyclic", "ABC", "acyclic carbon group"),
    ("Acyclic", "ABH", "acyclic carbon group, or H"),
    ("Acyclic", "AYL", "alkynyl"),
    ("Acyclic", "AYH", "alkynyl, or H"),
    ("Acyclic", "ALK", "alkyl"),
    ("Acyclic", "ALH", "alkyl, or H"),
    ("Acyclic", "AEL", "alkenyl"),
    ("Acyclic", "AEH", "alkenyl, or H"),
    ("Acyclic", "AHC", "acyclic group with heteroatoms"),
    ("Acyclic", "AHH", "acyclic group with heteroatoms, or H"),
    ("Acyclic", "AOX", "alkoxy"),
    ("Acyclic", "AOH", "alkoxy, or H"),
    ("Cyclic", "CYC", "cyclic group"),
    ("Cyclic", "CYH", "cyclic group, or H"),
    ("Cyclic", "CBC", "carbocyclic group"),
    ("Cyclic", "CBH", "carbocyclic group, or H"),
    ("Cyclic", "ARY", "aryl"),
    ("Cyclic", "ARH", "aryl, or H"),
    ("Cyclic", "CAL", "cycloalkyl"),
    ("Cyclic", "CAH", "cycloalkyl, or H"),
    ("Cyclic", "CEL", "cycloalkenyl"),
    ("Cyclic", "CEH", "cycloalkenyl, or H"),
    ("Cyclic", "CHC", "heterocyclic group"),
    ("Cyclic", "CHH", "heterocyclic group, or H"),
    ("Cyclic", "HAR", "heteroaryl"),
    ("Cyclic", "HAH", "heteroaryl, or H"),
    ("Cyclic", "CXX", "any ring system"),
    ("Cyclic", "CXH", "any ring system, or H"),
    // Element-level ones kept in the first block of the menu.
    ("", "A", "any atom except H"),
    ("", "Q", "any heteroatom"),
    ("", "M", "any metal"),
    ("", "X", "any halogen"),
    ("", "R", "any group"),
];
const SUBMENUS: [&str; 4] = ["With hydrogen", "Any group", "Acyclic", "Cyclic"];

/// True for the codes stored as named query generics (`AtomQuery::name`).
pub fn is_named(code: &str) -> bool {
    REAXYS.iter().any(|r| !r.0.is_empty() && r.1 == code)
}
/// SMARTS primitive for a named generic: element-level ones match their
/// atom classes, group-level ones match any atom at the attachment.
pub fn smarts(code: &str) -> String {
    match code {
        "AH" => "*".into(),
        "QH" => "!#6".into(),
        "XH" => "#1,#9,#17,#35,#53".into(),
        "MH" => "#1,#3,#4,#11,#12,#13,#19,#20,#21,#22,#23,#24,#25,#26,#27,#28,#29,#30,#31,#37,#38,#39,#40,#41,#42,#43,#44,#45,#46,#47,#48,#49,#50,#55,#56,#57,#72,#73,#74,#75,#76,#77,#78,#79,#80,#81,#82,#83".into(),
        _ => "*".into(),
    }
}

/// One entry of the user generic-label file.
#[derive(Clone, Debug, PartialEq)]
pub enum UserEntry {
    Label { text: &'static str, shown: String },
    Sub { name: &'static str, items: Vec<UserEntry> },
}
fn leak(s: String) -> &'static str {
    Box::leak(s.into_boxed_str())
}
/// Text with `;`-delimited runs turned into superscript characters.
pub fn superscripted(raw: &str) -> String {
    let mut out = String::new();
    let mut sup = false;
    for c in raw.chars() {
        if c == ';' {
            sup = !sup;
            continue;
        }
        if !sup {
            out.push(c);
            continue;
        }
        out.push(match c {
            '0' => '⁰',
            '1' => '¹',
            '2' => '²',
            '3' => '³',
            '4' => '⁴',
            '5' => '⁵',
            '6' => '⁶',
            '7' => '⁷',
            '8' => '⁸',
            '9' => '⁹',
            '+' => '⁺',
            '-' => '⁻',
            '=' => '⁼',
            '(' => '⁽',
            ')' => '⁾',
            'n' => 'ⁿ',
            'i' => 'ⁱ',
            '\'' => '′',
            '"' => '″',
            c => c,
        })
    }
    out
}
/// Parses a user generic-label file: one label per line (an optional tab
/// separates a description); a line `-Name` opens a submenu, a line holding
/// only `-` closes it; `;` toggles superscript; `#` starts a comment line.
pub fn parse_user(text: &str) -> Vec<UserEntry> {
    let mut stack: Vec<(String, Vec<UserEntry>)> = vec![(String::new(), vec![])];
    for line in text.lines() {
        let l = line.trim_end();
        let t = l.trim();
        if t.is_empty() || t.starts_with('#') {
            continue;
        }
        if t == "-" {
            if stack.len() > 1 {
                let (name, items) = stack.pop().unwrap();
                stack.last_mut().unwrap().1.push(UserEntry::Sub { name: leak(name), items })
            }
            continue;
        }
        if let Some(name) = t.strip_prefix('-') {
            stack.push((superscripted(name.trim()), vec![]));
            continue;
        }
        let (label, desc) = match l.trim_start().split_once('\t') {
            Some((a, b)) => (a.trim(), b.trim()),
            None => (t, ""),
        };
        let text = superscripted(label);
        if text.is_empty() || text.chars().count() > 24 {
            continue;
        }
        let shown = if desc.is_empty() { text.clone() } else { format!("{text} — {desc}") };
        stack.last_mut().unwrap().1.push(UserEntry::Label { text: leak(text), shown })
    }
    while stack.len() > 1 {
        let (name, items) = stack.pop().unwrap();
        stack.last_mut().unwrap().1.push(UserEntry::Sub { name: leak(name), items })
    }
    stack.pop().unwrap().1
}
/// `%APPDATA%\Bondpaper\generic_nicknames.txt`.
pub fn user_file() -> Option<std::path::PathBuf> {
    std::env::var_os("APPDATA").map(|d| std::path::PathBuf::from(d).join("Bondpaper").join("generic_nicknames.txt"))
}
/// The user entries, read once per session.
pub fn user_entries() -> &'static [UserEntry] {
    static CACHE: OnceLock<Vec<UserEntry>> = OnceLock::new();
    CACHE.get_or_init(|| {
        user_file()
            .and_then(|p| std::fs::read_to_string(p).ok())
            .map(|s| parse_user(&s))
            .unwrap_or_default()
    })
}
fn user_items(entries: &[UserEntry], i: usize) -> Vec<Item> {
    entries
        .iter()
        .map(|e| match e {
            UserEntry::Label { text, shown } => act(shown.clone(), Act::Generic(i, text)),
            UserEntry::Sub { name, items } => Item::Sub(name, user_items(items, i), !items.is_empty()),
        })
        .collect()
}
/// Insert Generic Label ▸ for atom `i`, with `user` entries appended.
pub fn generic_label_menu_with(i: usize, user: &[UserEntry]) -> Item {
    let mut v: Vec<Item> = REAXYS
        .iter()
        .filter(|r| r.0.is_empty())
        .map(|&(_, code, desc)| act(format!("{code} — {desc}"), Act::Generic(i, code)))
        .collect();
    v.push(Item::Sep);
    for name in SUBMENUS {
        v.push(Item::Sub(
            name,
            REAXYS
                .iter()
                .filter(|r| r.0 == name)
                .map(|&(_, code, desc)| act(format!("{code} — {desc}"), Act::Generic(i, code)))
                .collect(),
            true,
        ));
    }
    if !user.is_empty() {
        v.push(Item::Sep);
        v.extend(user_items(user, i));
    }
    Item::Sub("Insert Generic Label", v, true)
}
pub fn generic_label_menu(i: usize) -> Item {
    generic_label_menu_with(i, user_entries())
}

// ---------------------------------------------------------------------------
// Context menus
// ---------------------------------------------------------------------------

/// Context actions of this module (`menus::Act::Query`).
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum QAct {
    Translation(usize, Option<Translation>),
    Abundance(usize, Option<Abundance>),
    AbnormalValence(usize, Option<bool>),
    /// Toggles Show Query Indicator on an atom.
    AtomIndicator(usize),
    BondQueryIndicator(usize),
    BondRxnIndicator(usize),
    LinkNode(usize, Option<(u8, u8)>),
}
fn act(text: impl Into<String>, a: Act) -> Item {
    Item::Act { text: text.into(), act: a, on: None, enabled: true }
}
fn check(text: impl Into<String>, a: QAct, on: bool, enabled: bool) -> Item {
    Item::Act { text: text.into(), act: Act::Query(a), on: Some(on), enabled }
}
/// Ranges offered by the Link Node submenu.
pub const LINK_RANGES: [(u8, u8); 6] = [(1, 2), (1, 3), (1, 4), (1, 5), (2, 4), (3, 7)];
/// Whether atom `i` shows anything the query indicator would hide.
fn has_indicator(a: &Atom) -> bool {
    a.query.is_some() || a.free_sites.is_some()
}
/// Atom context entries: Translation ▸, Isotopic Abundance ▸, Abnormal
/// Valence ▸, Link Node ▸, Show Query Indicator.
pub fn atom_context(e: &Editor, i: usize) -> Vec<Item> {
    let a = &e.doc.atoms[i];
    let q = a.query.as_deref().cloned().unwrap_or_default();
    let mut v = vec![];
    let mut t = vec![check("Unspecified", QAct::Translation(i, None), q.translation.is_none(), true)];
    t.extend(Translation::ALL.map(|x| check(x.name(), QAct::Translation(i, Some(x)), q.translation == Some(x), true)));
    v.push(Item::Sub("Translation", t, true));
    let mut ab = vec![check("Unspecified", QAct::Abundance(i, None), q.abundance.is_none(), true)];
    ab.extend(Abundance::ALL.map(|x| check(x.name(), QAct::Abundance(i, Some(x)), q.abundance == Some(x), true)));
    v.push(Item::Sub("Isotopic Abundance", ab, true));
    v.push(Item::Sub(
        "Abnormal Valence",
        [(None, "Unspecified"), (Some(true), "Allowed"), (Some(false), "Not Allowed")]
            .into_iter()
            .map(|(x, n)| check(n, QAct::AbnormalValence(i, x), q.abnormal_valence == x, true))
            .collect(),
        true,
    ));
    let mut l = vec![check("None", QAct::LinkNode(i, None), a.link.is_none(), true)];
    l.extend(LINK_RANGES.map(|r| check(format!("{}–{}", r.0, r.1), QAct::LinkNode(i, Some(r)), a.link == Some(r), true)));
    if let Some(r) = a.link.filter(|r| !LINK_RANGES.contains(r)) {
        l.push(check(format!("{}–{}", r.0, r.1), QAct::LinkNode(i, Some(r)), true, true))
    }
    v.push(Item::Sub("Link Node", l, true));
    v.push(check(
        "Show Query Indicator",
        QAct::AtomIndicator(i),
        has_indicator(a) && a.query_shown != Some(false),
        has_indicator(a),
    ));
    v
}
/// Bond context entries: Show Query Indicator, Show Reaction Indicator.
pub fn bond_context(e: &Editor, i: usize) -> Vec<Item> {
    let m = e.doc.meta(i);
    let query = crate::query::is_query_bond(e.doc.bonds[i].2);
    let rxn = !m.rxn.is_unspecified();
    vec![
        check("Show Query Indicator", QAct::BondQueryIndicator(i), query && m.query_shown != Some(false), query),
        check("Show Reaction Indicator", QAct::BondRxnIndicator(i), rxn && m.rxn_shown != Some(false), rxn),
    ]
}
/// Structure menu entries.
pub fn structure_menu() -> Vec<Item> {
    vec![Item::Cmd(Cmd::ExpandGeneric), Item::Cmd(Cmd::ExpandGenericSdf)]
}

impl Editor {
    /// The clicked atom, or the selected atoms when it is selected.
    fn query_targets(&self, i: usize) -> Vec<usize> {
        let n = self.doc.atoms.len();
        if self.selection.atoms.contains(&i) {
            self.selection.atoms.iter().copied().filter(|&j| j < n).collect()
        } else if i < n {
            vec![i]
        } else {
            vec![]
        }
    }
    fn query_bond_targets(&self, i: usize) -> Vec<usize> {
        let n = self.doc.bonds.len();
        if self.selection.bonds.contains(&i) {
            self.selection.bonds.iter().copied().filter(|&j| j < n).collect()
        } else if i < n {
            vec![i]
        } else {
            vec![]
        }
    }
    /// Sets the named generic (AH, ARY, G*…) on atom `i`.
    pub fn set_generic_name(&mut self, i: usize, code: &str) {
        let mut d = self.doc.clone();
        for j in self.query_targets(i) {
            let a = &mut d.atoms[j];
            let q = a.query.as_deref().cloned().unwrap_or_default();
            a.query = Some(Box::new(AtomQuery {
                generic: crate::query::Generic::Element,
                list: vec![],
                not: false,
                name: code.to_string(),
                ..q
            }));
        }
        self.cmds.action = Some("Generic Label".into());
        self.change(d)
    }
    /// Runs a query context action.
    pub fn query_act(&mut self, a: QAct) {
        let mut d = self.doc.clone();
        let with_query = |d: &mut Doc, ids: &[usize], f: &dyn Fn(&mut AtomQuery)| {
            for &j in ids {
                let at = &mut d.atoms[j];
                let mut q = at.query.as_deref().cloned().unwrap_or_default();
                f(&mut q);
                at.query = (!q.is_empty()).then(|| Box::new(q));
            }
        };
        let name = match a {
            QAct::Translation(i, t) => {
                with_query(&mut d, &self.query_targets(i), &|q| q.translation = t);
                "Translation"
            }
            QAct::Abundance(i, t) => {
                with_query(&mut d, &self.query_targets(i), &|q| q.abundance = t);
                "Isotopic Abundance"
            }
            QAct::AbnormalValence(i, t) => {
                with_query(&mut d, &self.query_targets(i), &|q| q.abnormal_valence = t);
                "Abnormal Valence"
            }
            QAct::AtomIndicator(i) => {
                let ids = self.query_targets(i);
                let on = ids.first().is_some_and(|&j| d.atoms[j].query_shown != Some(false));
                for j in ids {
                    d.atoms[j].query_shown = if on { Some(false) } else { None }
                }
                "Show Query Indicator"
            }
            QAct::BondQueryIndicator(i) | QAct::BondRxnIndicator(i) => {
                let rxn = matches!(a, QAct::BondRxnIndicator(_));
                let ids = self.query_bond_targets(i);
                let get = |m: &BondMeta| if rxn { m.rxn_shown } else { m.query_shown };
                let on = ids.first().is_some_and(|&k| get(&d.meta(k)) != Some(false));
                for k in ids {
                    let m = d.meta_mut(k);
                    let v = if on { Some(false) } else { None };
                    if rxn {
                        m.rxn_shown = v
                    } else {
                        m.query_shown = v
                    }
                }
                if rxn {
                    "Show Reaction Indicator"
                } else {
                    "Show Query Indicator"
                }
            }
            QAct::LinkNode(i, r) => {
                for j in self.query_targets(i) {
                    d.atoms[j].link = r.map(|(lo, hi)| (lo.clamp(1, 20), hi.clamp(lo.clamp(1, 20), 20)))
                }
                "Link Node"
            }
        };
        if d != self.doc {
            self.cmds.action = Some(name.into());
            self.change(d)
        }
    }
}

/// Atom Properties dialog rows for Translation, Isotopic Abundance,
/// Abnormal Valence, link node range and the query indicator (selected
/// atoms).
pub fn atom_properties_ui(ed: &mut Editor, ui: &mut egui::Ui) {
    let ids: Vec<usize> = ed.selection.atoms.iter().copied().filter(|&i| i < ed.doc.atoms.len()).collect();
    let Some(&first) = ids.first() else { return };
    ui.separator();
    ui.small("Query properties");
    let mut q = ed.doc.atoms[first].query.as_deref().cloned().unwrap_or_default();
    let old = q.clone();
    egui::Grid::new("r45-atom-props").num_columns(2).show(ui, |ui| {
        ui.label("Translation");
        egui::ComboBox::from_id_salt("r45-translation")
            .selected_text(q.translation.map_or("Unspecified", Translation::name))
            .show_ui(ui, |ui| {
                ui.selectable_value(&mut q.translation, None, "Unspecified");
                for t in Translation::ALL {
                    ui.selectable_value(&mut q.translation, Some(t), t.name());
                }
            });
        ui.end_row();
        ui.label("Isotopic abundance");
        egui::ComboBox::from_id_salt("r45-abundance")
            .selected_text(q.abundance.map_or("Unspecified", Abundance::name))
            .show_ui(ui, |ui| {
                ui.selectable_value(&mut q.abundance, None, "Unspecified");
                for t in Abundance::ALL {
                    ui.selectable_value(&mut q.abundance, Some(t), t.name());
                }
            });
        ui.end_row();
        ui.label("Abnormal valence");
        ui.horizontal(|ui| {
            for (v, n) in [(None, "Unspecified"), (Some(true), "Allowed"), (Some(false), "Not allowed")] {
                ui.selectable_value(&mut q.abnormal_valence, v, n);
            }
        });
        ui.end_row();
    });
    let mut link = ed.doc.atoms[first].link;
    let old_link = link;
    ui.horizontal(|ui| {
        let mut on = link.is_some();
        let (mut lo, mut hi) = link.unwrap_or((1, 3));
        ui.checkbox(&mut on, "Link node, repeat");
        ui.add_enabled(on, egui::DragValue::new(&mut lo).range(1..=20));
        ui.label("to");
        ui.add_enabled(on, egui::DragValue::new(&mut hi).range(1..=20));
        link = on.then_some((lo, hi.max(lo)));
    });
    let mut shown = ed.doc.atoms[first].query_shown != Some(false);
    let old_shown = shown;
    ui.checkbox(&mut shown, "Show query indicator");
    if q != old || link != old_link || shown != old_shown {
        let mut d = ed.doc.clone();
        for &i in &ids {
            let a = &mut d.atoms[i];
            let mut cur = a.query.as_deref().cloned().unwrap_or_default();
            cur.apply_diff(&old, &q);
            a.query = (!cur.is_empty()).then(|| Box::new(cur));
            if link != old_link {
                a.link = link
            }
            if shown != old_shown {
                a.query_shown = (!shown).then_some(false)
            }
        }
        ed.cmds.action = Some("Atom Properties".into());
        ed.change(d)
    }
}

// ---------------------------------------------------------------------------
// Display
// ---------------------------------------------------------------------------

/// Short text of a reaction-centre indicator.
pub fn rxn_note(c: crate::reaction_flags::RxnCenter) -> &'static str {
    use crate::reaction_flags::RxnCenter as R;
    match c {
        R::Unspecified => "",
        R::Center => "Rxn",
        R::MakeBreak => "Rxn ±",
        R::Change => "Rxn Δ",
        R::MakeAndChange => "Rxn ±Δ",
        R::NotCenter => "no Rxn",
        R::NotModified => "Rxn =",
        R::Unmapped => "Rxn ?",
    }
}
fn neighbours(d: &Doc, i: usize) -> Vec<usize> {
    d.bonds
        .iter()
        .filter(|b| b.0 == i || b.1 == i)
        .map(|b| b.0 + b.1 - i)
        .collect()
}
/// Link-node brackets, link ranges and reaction-centre indicators.
pub fn marks(d: &Doc) -> Vec<Mark> {
    let mut out = vec![];
    let scale = d.style.label / 18.;
    for (k, &Bond(i, j, _)) in d.bonds.iter().enumerate() {
        let m = d.meta(k);
        let note = rxn_note(m.rxn);
        if note.is_empty() || m.rxn_shown == Some(false) {
            continue;
        }
        let (a, b) = (d.atoms[i].p, d.atoms[j].p);
        let mut n = (b - a).normalized().rot90();
        if n.y < 0. || (n.y == 0. && n.x > 0.) {
            n = -n
        }
        out.push(Mark::Text((a + b) * 0.5 + n * 12., note.into(), 10., TEAL))
    }
    let len = d.bond_length().max(10.);
    for (i, a) in d.atoms.iter().enumerate() {
        let Some((lo, hi)) = a.link else { continue };
        let nb = neighbours(d, i);
        // Bracket ticks across the bonds (or around a lone atom).
        let mut cuts: Vec<(V, V)> = nb
            .iter()
            .take(2)
            .map(|&j| {
                let dir = (d.atoms[j].p - a.p).normalized();
                (a.p + dir * (0.5 * len), dir)
            })
            .collect();
        if cuts.is_empty() {
            cuts = vec![(a.p - vec2(0.4 * len, 0.), vec2(-1., 0.)), (a.p + vec2(0.4 * len, 0.), vec2(1., 0.))];
        } else if cuts.len() == 1 {
            let dir = -cuts[0].1;
            cuts.push((a.p + dir * (0.4 * len), dir));
        }
        let h = 0.3 * len;
        for &(c, dir) in &cuts {
            let perp = dir.rot90();
            let back = -dir * (0.12 * len);
            out.push(Mark::Line(c + perp * h, c - perp * h));
            out.push(Mark::Line(c + perp * h, c + perp * h + back));
            out.push(Mark::Line(c - perp * h, c - perp * h + back));
        }
        let (c, dir) = cuts[1];
        let mut perp = dir.rot90();
        if perp.y < 0. {
            perp = -perp
        }
        let text = if lo == hi { lo.to_string() } else { format!("{lo}-{hi}") };
        out.push(Mark::Text(c + perp * (h + 6. * scale) + dir * 6., text, 10. * scale, d.style.color()))
    }
    out
}

// ---------------------------------------------------------------------------
// CDXML
// ---------------------------------------------------------------------------

/// Extra CDXML node attributes.
pub fn cdxml_atom(a: &Atom) -> String {
    let mut s = String::new();
    if let Some(q) = a.query.as_deref() {
        if let Some(t) = q.translation {
            s += &format!(r#" Translation="{}""#, t.name())
        }
        if let Some(t) = q.abundance {
            s += &format!(r#" IsotopicAbundance="{}""#, t.name())
        }
        if let Some(v) = q.abnormal_valence {
            s += &format!(r#" AbnormalValence="{}""#, if v { "yes" } else { "no" })
        }
    }
    if let Some((lo, hi)) = a.link {
        s += &format!(r#" LinkCountLow="{lo}" LinkCountHigh="{hi}""#)
    }
    if a.query_shown == Some(false) {
        s += r#" ShowAtomQuery="no""#
    }
    s
}
pub fn read_cdxml_atom(n: roxmltree::Node, a: &mut Atom, q: &mut AtomQuery) {
    if let Some(t) = n.attribute("Translation").and_then(Translation::from_name) {
        q.translation = Some(t)
    }
    if let Some(t) = n.attribute("IsotopicAbundance").and_then(Abundance::from_name) {
        q.abundance = Some(t)
    }
    match n.attribute("AbnormalValence") {
        Some("yes") => q.abnormal_valence = Some(true),
        Some("no") => q.abnormal_valence = Some(false),
        _ => {}
    }
    let num = |k: &str| n.attribute(k).and_then(|v| v.trim().parse::<u8>().ok());
    if let (Some(lo), hi) = (num("LinkCountLow"), num("LinkCountHigh")) {
        let lo = lo.clamp(1, 20);
        a.link = Some((lo, hi.unwrap_or(lo).clamp(lo, 20)))
    }
    if n.attribute("ShowAtomQuery") == Some("no") {
        a.query_shown = Some(false)
    }
}
/// Extra CDXML bond attributes.
pub fn cdxml_bond(d: &Doc, i: usize) -> String {
    let m = d.meta(i);
    let mut s = String::new();
    if m.query_shown == Some(false) {
        s += r#" ShowBondQuery="no""#
    }
    if m.rxn_shown == Some(false) {
        s += r#" ShowBondRxn="no""#
    }
    s
}
pub fn read_cdxml_bond(n: roxmltree::Node, d: &mut Doc, i: usize) {
    if n.attribute("ShowBondQuery") == Some("no") {
        d.meta_mut(i).query_shown = Some(false)
    }
    if n.attribute("ShowBondRxn") == Some("no") {
        d.meta_mut(i).rxn_shown = Some(false)
    }
}

/// Palette icon of a query tool.
pub fn paint_icon(p: &egui::Painter, o: egui::Pos2, t: crate::enhanced::QueryTool, color: Color32) {
    use crate::enhanced::{FlagKind, QueryTool as T};
    let font = egui::FontId::proportional(12.);
    match t {
        T::FreeSite => {
            p.text(o, egui::Align2::CENTER_CENTER, "*n", egui::FontId::proportional(15.), color);
        }
        T::AltGroup => {
            let r = egui::Rect::from_center_size(o, vec2(22., 18.));
            p.rect_stroke(r, 1., egui::Stroke::new(1.2, color), egui::StrokeKind::Inside);
            p.text(r.left_top() + vec2(3., 1.), egui::Align2::LEFT_TOP, "R", egui::FontId::proportional(9.), color);
        }
        T::Flag(k) => {
            let s = match k {
                FlagKind::Absolute => "Abs",
                FlagKind::Racemic => "Rac",
                FlagKind::Relative => "Rel",
            };
            p.text(o, egui::Align2::CENTER_CENTER, s, font, color);
        }
    }
}
