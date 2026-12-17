//! Annotations and attached data (R4-6).
//!
//! - **Annotate…**: keyword/content pairs on one object (atom, bond,
//!   caption, shape, arrow, table) or on the document (Document
//!   Annotations…). Name, Description, Type and Other Info are always
//!   offered; custom keywords can be added and deleted. Stored in
//!   `Doc::annotations` and written as CDXML `<annotation>` children of the
//!   annotated element. A template's document annotations become its
//!   tooltip in the template library.
//! - **Attach Data…**: a field name, search operator, data, an optional
//!   one-character tag and a tag position, attached to atoms. The data is
//!   drawn as a caption linked to its atoms (it moves with them, follows
//!   Position… and can be dragged) and is exported as MDL data S-groups
//!   (`M  STY … DAT`, `SAL`, `SDT`, `SDD`, `SCD`/`SED`) and CDXML
//!   `<objecttag>`.
//! - **Position…** for attached data, linked captions and atom-number
//!   indicators: an angle and distance or an offset from the anchor, or an
//!   absolute position; **Select Linked Objects** selects what a linked
//!   caption or data field describes.
use crate::{
    captions::{Caption, Justify},
    commands::Menu,
    context_menu::Target,
    editor::{hit_zoom, Editor, Hit},
    groups::Kind,
    menus::{Act, Item},
    model::Doc,
    render::{Mark, BLUE},
    selection::Selection,
    table::TableAct,
};
use eframe::egui::*;
use serde::{Deserialize, Serialize};
use std::cell::Cell;
use std::collections::HashMap;

/// Keywords every Annotate dialog offers.
pub const STANDARD: [&str; 4] = ["Name", "Description", "Type", "Other Info"];
/// Search operators offered by Attach Data.
pub const OPERATORS: [&str; 10] = ["=", "<", ">", "<=", ">=", "<>", "like", "contains", "between", ""];
const TEXT_LIMIT: usize = 4096;

/// What an annotation belongs to. Bonds are named by their atoms so they
/// survive renumbering of the bond list.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash, Serialize, Deserialize)]
pub enum Subject {
    Document,
    Atom(usize),
    Bond(usize, usize),
    Note(usize),
    Figure(usize),
    Arrow(usize),
    Table(usize),
}
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct Annotation {
    pub subject: Subject,
    /// Keyword, content.
    #[serde(default)]
    pub entries: Vec<(String, String)>,
}

/// Where a data field or indicator sits relative to what it describes.
#[derive(Clone, Copy, Debug, Default, PartialEq, Serialize, Deserialize)]
pub enum Place {
    /// Centred below the structure (stacked when there are several).
    #[default]
    Auto,
    /// `dist` from the anchor at `deg` degrees counter-clockwise from +x.
    Angle { deg: f32, dist: f32 },
    /// Offset from the anchor.
    Offset(Vec2),
    /// Fixed drawing position; does not follow the structure.
    Absolute(Vec2),
}
impl Place {
    pub fn valid(self) -> bool {
        let ok = |v: f32| v.is_finite() && v.abs() < 1e6;
        match self {
            Place::Auto => true,
            Place::Angle { deg, dist } => ok(deg) && ok(dist),
            Place::Offset(v) | Place::Absolute(v) => ok(v.x) && ok(v.y),
        }
    }
}
/// Side of the structure where a data tag is drawn.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq, Serialize, Deserialize)]
pub enum TagPos {
    #[default]
    Above,
    Below,
    Left,
    Right,
}
impl TagPos {
    pub const ALL: [Self; 4] = [Self::Above, Self::Below, Self::Left, Self::Right];
    pub fn name(self) -> &'static str {
        match self {
            Self::Above => "Above",
            Self::Below => "Below",
            Self::Left => "Left",
            Self::Right => "Right",
        }
    }
}
/// Attach Data: one data field (an MDL data S-group).
#[derive(Clone, Debug, Default, PartialEq, Serialize, Deserialize)]
#[serde(default)]
pub struct DataAttachment {
    /// Atoms the data describes (sorted).
    pub atoms: Vec<usize>,
    pub field: String,
    pub operator: String,
    pub value: String,
    /// Optional single-character tag drawn beside the structure.
    pub tag: String,
    pub tag_pos: TagPos,
    pub place: Place,
}
impl DataAttachment {
    /// Caption text: "MP = 120 °C", "MP: 120 °C" without an operator.
    pub fn display(&self) -> String {
        let (f, v, op) = (self.field.trim(), self.value.trim(), self.operator.trim());
        let body = if f.is_empty() {
            v.to_string()
        } else if op.is_empty() {
            format!("{f}: {v}")
        } else {
            format!("{f} {op} {v}")
        };
        if self.tag.trim().is_empty() {
            body
        } else {
            format!("{}  {body}", self.tag.trim())
        }
    }
}

fn clean(s: &str) -> String {
    s.chars().filter(|c| !c.is_control() || *c == '\n').take(TEXT_LIMIT).collect()
}

// ------------------------------------------------------------ document data

impl Doc {
    /// Annotation entries of `s` (empty when none).
    pub fn annotations_of(&self, s: Subject) -> &[(String, String)] {
        self.annotations.iter().find(|a| a.subject == s).map_or(&[], |a| &a.entries)
    }
    /// Replaces the entries of `s`; entries with empty content are dropped.
    pub fn set_annotations(&mut self, s: Subject, entries: Vec<(String, String)>) {
        let entries: Vec<_> = entries
            .into_iter()
            .map(|(k, v)| (clean(k.trim()), clean(&v)))
            .filter(|(k, v)| !k.is_empty() && !v.trim().is_empty())
            .collect();
        self.annotations.retain(|a| a.subject != s);
        if !entries.is_empty() {
            self.annotations.push(Annotation { subject: s, entries })
        }
    }
}

/// True when the subject exists in `d`.
fn exists(d: &Doc, s: Subject) -> bool {
    match s {
        Subject::Document => true,
        Subject::Atom(i) => i < d.atoms.len(),
        Subject::Bond(a, b) => d.find(a, b).is_some(),
        Subject::Note(i) => i < d.notes.len(),
        Subject::Figure(i) => i < d.figures.len(),
        Subject::Arrow(i) => i < d.arrows.len(),
        Subject::Table(i) => i < d.tables.len(),
    }
}

/// Call before objects of kind `k` at the sorted indices `removed` are
/// deleted (from `groups::forget`): data and annotations on them go,
/// later indices shift down.
pub fn forget(d: &mut Doc, k: Kind, removed: &[usize]) {
    if removed.is_empty() || (d.annotations.is_empty() && d.data_attachments.is_empty()) {
        return;
    }
    let shift = |i: usize| -> Option<usize> {
        removed.binary_search(&i).is_err().then(|| i - removed.partition_point(|r| *r < i))
    };
    if k == Kind::Atom {
        for da in &mut d.data_attachments {
            da.atoms = da.atoms.iter().filter_map(|&i| shift(i)).collect();
        }
        d.data_attachments.retain(|da| !da.atoms.is_empty());
    }
    d.annotations.retain_mut(|a| {
        let s = match (k, a.subject) {
            (Kind::Atom, Subject::Atom(i)) => shift(i).map(Subject::Atom),
            (Kind::Atom, Subject::Bond(x, y)) => shift(x).zip(shift(y)).map(|(x, y)| Subject::Bond(x, y)),
            (Kind::Note, Subject::Note(i)) => shift(i).map(Subject::Note),
            (Kind::Figure, Subject::Figure(i)) => shift(i).map(Subject::Figure),
            (Kind::Arrow, Subject::Arrow(i)) => shift(i).map(Subject::Arrow),
            (_, s) => Some(s),
        };
        match s {
            Some(s) => {
                a.subject = s;
                true
            }
            None => false,
        }
    });
}
/// Objects of kind `k` were reordered (Bring to Front / Send to Back): the
/// object at old index `i` is now at `new_of_old[i]`.
pub fn permuted(d: &mut Doc, k: Kind, new_of_old: &[usize]) {
    let to = |i: usize| new_of_old.get(i).copied().unwrap_or(i);
    for a in &mut d.annotations {
        a.subject = match (k, a.subject) {
            (Kind::Note, Subject::Note(i)) => Subject::Note(to(i)),
            (Kind::Figure, Subject::Figure(i)) => Subject::Figure(to(i)),
            (Kind::Arrow, Subject::Arrow(i)) => Subject::Arrow(to(i)),
            (_, s) => s,
        }
    }
}
/// Table `k` was removed.
pub fn table_removed(d: &mut Doc, k: usize) {
    d.annotations.retain_mut(|a| match a.subject {
        Subject::Table(i) if i == k => false,
        Subject::Table(i) if i > k => {
            a.subject = Subject::Table(i - 1);
            true
        }
        _ => true,
    })
}
/// Drops references that no longer point at anything (after every edit
/// and on load).
pub fn sync(d: &mut Doc) {
    let n = d.atoms.len();
    for da in &mut d.data_attachments {
        da.atoms.retain(|&i| i < n);
        da.atoms.sort_unstable();
        da.atoms.dedup();
    }
    d.data_attachments.retain(|da| !da.atoms.is_empty());
    let keep: Vec<bool> = d
        .annotations
        .iter()
        .map(|a| exists(d, a.subject) && !a.entries.is_empty())
        .collect();
    let mut it = keep.into_iter();
    d.annotations.retain(|_| it.next().unwrap_or(false));
    // One annotation per subject.
    let mut seen = std::collections::HashSet::new();
    d.annotations.retain(|a| seen.insert(a.subject));
}
/// File validation for tables, annotations and data.
pub fn valid(d: &Doc) -> bool {
    let text = |s: &str| s.chars().count() <= TEXT_LIMIT;
    d.tables.len() <= 256
        && d.tables.iter().all(|t| t.valid())
        && d.annotations.len() <= 100_000
        && d.annotations.iter().all(|a| a.entries.len() <= 1000 && a.entries.iter().all(|(k, v)| text(k) && text(v)))
        && d.data_attachments.len() <= 10_000
        && d.data_attachments.iter().all(|x| {
            x.atoms.len() <= 5000
                && text(&x.field)
                && text(&x.operator)
                && text(&x.value)
                && x.tag.chars().count() <= 1
                && x.place.valid()
        })
}

// ------------------------------------------------------------ geometry

/// Bounds of the atoms `ids` (a point for one atom).
fn atoms_rect(d: &Doc, ids: &[usize]) -> Option<Rect> {
    let mut r = Rect::NOTHING;
    for &i in ids {
        r.extend_with(d.atoms.get(i)?.p.to_pos2())
    }
    r.is_finite().then_some(r)
}
/// Where `place` puts a point relative to `anchor`.
pub fn resolve(place: Place, anchor: Vec2, auto: Vec2) -> Vec2 {
    match place {
        Place::Auto => auto,
        Place::Angle { deg, dist } => {
            let t = deg.to_radians();
            anchor + vec2(t.cos(), -t.sin()) * dist
        }
        Place::Offset(v) => anchor + v,
        Place::Absolute(v) => v,
    }
}
/// The anchor (centre of the attached atoms) of data field `k`.
pub fn data_anchor(d: &Doc, k: usize) -> Option<Vec2> {
    atoms_rect(d, &d.data_attachments.get(k)?.atoms).map(|r| r.center().to_vec2())
}
/// Data field `k` as a caption at its drawing position.
pub fn data_caption(d: &Doc, k: usize) -> Option<Caption> {
    let da = d.data_attachments.get(k)?;
    let r = atoms_rect(d, &da.atoms)?;
    let stack = d.data_attachments[..k]
        .iter()
        .filter(|x| x.place == Place::Auto && x.atoms == da.atoms)
        .count();
    let auto = vec2(r.center().x, r.max.y + 24. + 16. * stack as f32);
    let at = resolve(da.place, r.center().to_vec2(), auto);
    let mut c = Caption::plain(at, da.display());
    c.2.align = Justify::Center;
    Some(c)
}
fn tag_point(d: &Doc, k: usize) -> Option<Vec2> {
    let da = d.data_attachments.get(k)?;
    let r = atoms_rect(d, &da.atoms)?.expand(14.);
    Some(match da.tag_pos {
        TagPos::Above => vec2(r.center().x, r.top()),
        TagPos::Below => vec2(r.center().x, r.bottom()),
        TagPos::Left => vec2(r.left(), r.center().y),
        TagPos::Right => vec2(r.right(), r.center().y),
    })
}
/// Data field whose caption contains `q`.
pub fn data_at(d: &Doc, q: Vec2) -> Option<usize> {
    (0..d.data_attachments.len())
        .rev()
        .find(|&k| data_caption(d, k).is_some_and(|c| c.layout(d.style).0.expand(3.).contains(q.to_pos2())))
}
/// Tables, attached data and data tags (drawn with the other marks).
pub fn marks(d: &Doc) -> Vec<Mark> {
    let mut out = crate::table::marks(d);
    let [r, g, b] = d.style.ink;
    for k in 0..d.data_attachments.len() {
        if let Some(c) = data_caption(d, k) {
            out.extend(c.layout(d.style).1.into_iter().map(Mark::CaptionSpan))
        }
        let tag = d.data_attachments[k].tag.trim();
        if !tag.is_empty() {
            if let Some(p) = tag_point(d, k) {
                out.push(Mark::Text(p, tag.to_string(), 12., Color32::from_rgb(r, g, b)))
            }
        }
    }
    out
}
/// Points that the drawing bounds must include.
pub fn extent(d: &Doc) -> Vec<Vec2> {
    let mut out: Vec<Vec2> = d.tables.iter().flat_map(|t| t.corners()).collect();
    for k in 0..d.data_attachments.len() {
        if let Some(c) = data_caption(d, k) {
            let r = c.layout(d.style).0;
            if r.is_finite() {
                out.extend([r.min.to_vec2(), r.max.to_vec2()])
            }
        }
    }
    out
}

// ------------------------------------------------------------ editing hooks

/// Right-click target among tables and data captions (on empty canvas).
pub fn context_target(d: &Doc, p: Vec2, zoom: f32) -> Option<Target> {
    if let Some(k) = data_at(d, p) {
        return Some(Target::Data(k));
    }
    d.table_at(p, 4. / zoom.max(0.05)).map(|_| Target::Table)
}
/// Selection-tool drag of a data caption (it keeps its placement kind:
/// absolute stays absolute, otherwise it becomes an offset), then tables.
pub fn drag(e: &Editor, p: Vec2, q: Vec2) -> Option<(Doc, Selection)> {
    if !matches!(hit_zoom(&e.doc, p, e.zoom), Hit::Empty) || e.doc.label_hit(p).is_some() {
        return None;
    }
    if let Some(k) = data_at(&e.doc, p) {
        e.annot.active_data.set(Some(k));
        let mut d = e.doc.clone();
        let delta = q - p;
        if delta.length() >= 3. {
            let at = data_caption(&d, k)?.0 + delta;
            let anchor = data_anchor(&d, k)?;
            let da = &mut d.data_attachments[k];
            da.place = match da.place {
                Place::Absolute(_) => Place::Absolute(at),
                _ => Place::Offset(at - anchor),
            };
        }
        return Some((d, Selection::default()));
    }
    e.annot.active_data.set(None);
    crate::table::drag(e, p, q)
}
/// Erase tool on empty canvas: a data caption, then a table.
pub fn erase(d: &mut Doc, q: Vec2) -> bool {
    if let Some(k) = data_at(d, q) {
        d.data_attachments.remove(k);
        return true;
    }
    crate::table::erase(d, q)
}
/// Canvas overlay: the active table and data caption.
pub fn paint(e: &Editor, d: &Doc, painter: &Painter, o: Pos2, z: f32) {
    crate::table::highlight(e, d, painter, o, z);
    let k = e.annot.active_data.get().or(e.annot.data.as_ref().and_then(|x| x.index));
    if let Some(c) = k.and_then(|k| data_caption(d, k)) {
        let r = c.layout(d.style).0;
        if r.is_finite() {
            painter.rect_filled(
                Rect::from_min_max(o + r.min.to_vec2() * z, o + r.max.to_vec2() * z).expand(3.),
                3.,
                BLUE.gamma_multiply(0.14),
            );
        }
    }
}
/// Copies data and atom/bond annotations of the atoms `atoms` (sorted)
/// into the cropped drawing `out`.
pub fn crop(src: &Doc, atoms: &[usize], out: &mut Doc) {
    let at = |i: usize| atoms.binary_search(&i).ok();
    for da in &src.data_attachments {
        let mapped: Option<Vec<usize>> = da.atoms.iter().map(|&i| at(i)).collect();
        if let Some(ids) = mapped {
            out.data_attachments.push(DataAttachment { atoms: ids, ..da.clone() })
        }
    }
    for a in &src.annotations {
        let s = match a.subject {
            Subject::Atom(i) => at(i).map(Subject::Atom),
            Subject::Bond(x, y) => at(x).zip(at(y)).map(|(x, y)| Subject::Bond(x, y)),
            _ => None,
        };
        if let Some(subject) = s {
            out.annotations.push(Annotation { subject, entries: a.entries.clone() })
        }
    }
}
/// Pastes the data and atom/bond annotations of `clip` whose atoms were
/// appended at `offset` and moved by `delta`.
pub fn pasted(d: &mut Doc, clip: &Doc, offset: usize, delta: Vec2) {
    for da in &clip.data_attachments {
        let mut x = da.clone();
        x.atoms = x.atoms.iter().map(|i| i + offset).collect();
        if let Place::Absolute(v) = x.place {
            x.place = Place::Absolute(v + delta)
        }
        d.data_attachments.push(x)
    }
    for a in &clip.annotations {
        let subject = match a.subject {
            Subject::Atom(i) => Subject::Atom(i + offset),
            Subject::Bond(x, y) => Subject::Bond(x + offset, y + offset),
            _ => continue,
        };
        d.annotations.push(Annotation { subject, entries: a.entries.clone() })
    }
}
/// Tooltip text from a template drawing's document annotations
/// (Description, else Name).
pub fn tooltip_of(d: &Doc) -> Option<&str> {
    let e = d.annotations_of(Subject::Document);
    ["Description", "Name"]
        .iter()
        .find_map(|k| e.iter().find(|(key, _)| key == k).map(|(_, v)| v.as_str()))
}

// ------------------------------------------------------------ menus

/// What Select Linked Objects starts from.
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum Linked {
    Data(usize),
    Caption(usize),
}
/// What Position… moves.
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum PosTarget {
    Data(usize),
    Caption(usize),
    AtomNumber(usize),
}
/// Context and menu actions of this package.
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum AnnotAct {
    Annotate(Subject),
    /// Object ▸ Annotate… on the single selected object.
    AnnotateSelection,
    AttachData,
    EditData(usize),
    DeleteData(usize),
    SelectLinked(Linked),
    Position(PosTarget),
    Table(Vec2, TableAct),
}
fn item(text: &str, a: AnnotAct, enabled: bool) -> Item {
    Item::Act {
        text: text.into(),
        act: Act::Annot(a),
        on: None,
        enabled,
    }
}
/// The single object the selection holds, for Annotate….
pub fn single_subject(e: &Editor) -> Option<Subject> {
    let s = &e.selection;
    let d = &e.doc;
    let others = |n: usize| s.atoms.len() + s.bonds.len() + s.notes.len() + s.figures.len() + s.arrows.len() == n;
    if s.notes.len() == 1 && others(1) {
        return Some(Subject::Note(s.notes[0]));
    }
    if s.figures.len() == 1 && others(1) {
        return Some(Subject::Figure(s.figures[0]));
    }
    if s.arrows.len() == 1 && others(1) {
        return Some(Subject::Arrow(s.arrows[0]));
    }
    if s.atoms.len() == 1 && others(1) {
        return Some(Subject::Atom(s.atoms[0]));
    }
    if s.bonds.len() == 1 && others(1) {
        let b = d.bonds.get(s.bonds[0])?;
        return Some(Subject::Bond(b.0.min(b.1), b.0.max(b.1)));
    }
    if s.atoms.len() == 2 && others(2) && d.find(s.atoms[0], s.atoms[1]).is_some() {
        return Some(Subject::Bond(s.atoms[0].min(s.atoms[1]), s.atoms[0].max(s.atoms[1])));
    }
    None
}
/// Menu-bar entries: File ▸ Document Annotations…, Object ▸ Attach Data…
/// and Annotate….
pub fn menu_extras(e: &Editor, menu: Menu, v: &mut Vec<Item>) {
    match menu {
        Menu::File => {
            let at = v
                .iter()
                .position(|it| matches!(it, Item::Act { act: Act::DocumentSettings, .. }))
                .map_or(v.len(), |i| i + 1);
            v.insert(at, item("Document Annotations…", AnnotAct::Annotate(Subject::Document), true));
        }
        Menu::Object => {
            v.push(Item::Sep);
            let atoms = !e.selection.atom_set(&e.doc).is_empty();
            v.push(item("Attach Data…", AnnotAct::AttachData, atoms));
            v.push(item("Annotate…", AnnotAct::AnnotateSelection, single_subject(e).is_some()));
        }
        _ => {}
    }
}
/// Context-menu entries for a right-click target at `p`.
pub fn context_extras(e: &Editor, t: Target, p: Vec2, v: &mut Vec<Item>) {
    let d = &e.doc;
    let annotate = |s: Subject| item("Annotate…", AnnotAct::Annotate(s), true);
    let attach = || item("Attach Data…", AnnotAct::AttachData, true);
    match t {
        Target::Canvas => v.push(item("Document Annotations…", AnnotAct::Annotate(Subject::Document), true)),
        Target::Atom(i) => {
            v.push(Item::Sep);
            v.push(attach());
            v.push(annotate(Subject::Atom(i)));
            if d.atoms.get(i).is_some_and(|a| a.number.visible()) {
                v.push(item("Position…", AnnotAct::Position(PosTarget::AtomNumber(i)), true));
            }
        }
        Target::Bond(i) => {
            if let Some(b) = d.bonds.get(i) {
                v.push(Item::Sep);
                v.push(attach());
                v.push(annotate(Subject::Bond(b.0.min(b.1), b.0.max(b.1))));
            }
        }
        Target::Caption(i) => {
            let linked = d.notes.get(i).is_some_and(|n| n.2.link.is_some());
            v.push(Item::Sep);
            v.push(item("Select Linked Objects", AnnotAct::SelectLinked(Linked::Caption(i)), linked));
            v.push(item("Position…", AnnotAct::Position(PosTarget::Caption(i)), true));
            v.push(annotate(Subject::Note(i)));
        }
        Target::Figure(i) => {
            v.push(Item::Sep);
            v.push(annotate(Subject::Figure(i)));
        }
        Target::Arrow(i) => {
            v.push(Item::Sep);
            v.push(annotate(Subject::Arrow(i)));
        }
        Target::Selection => {
            v.push(Item::Sep);
            v.push(attach());
        }
        Target::Table => {
            v.extend(crate::table::context_items(e, p));
            if let Some(k) = d.table_at(p, 4. / e.zoom.max(0.05)) {
                v.push(annotate(Subject::Table(k)));
            }
        }
        Target::Data(k) => {
            v.push(item("Edit Attached Data…", AnnotAct::EditData(k), true));
            v.push(item("Select Linked Objects", AnnotAct::SelectLinked(Linked::Data(k)), true));
            v.push(item("Position…", AnnotAct::Position(PosTarget::Data(k)), true));
            v.push(Item::Sep);
            v.push(item("Delete Attached Data", AnnotAct::DeleteData(k), true));
        }
        Target::Plate | Target::Symbol(_) => {}
    }
}

// ------------------------------------------------------------ dialogs

pub struct AnnotEdit {
    pub subject: Subject,
    pub rows: Vec<(String, String)>,
    pub new_key: String,
}
pub struct DataEdit {
    /// None: a new field.
    pub index: Option<usize>,
    pub data: DataAttachment,
}
pub struct PosEdit {
    pub target: PosTarget,
    /// 0 automatic (data only), 1 angle, 2 offset, 3 absolute.
    pub mode: u8,
    pub deg: f32,
    pub dist: f32,
    pub off: Vec2,
    pub abs: Vec2,
}
#[derive(Default)]
pub struct AnnotState {
    pub annotate: Option<AnnotEdit>,
    pub data: Option<DataEdit>,
    pub position: Option<PosEdit>,
    /// Data caption last touched on the canvas.
    pub active_data: Cell<Option<usize>>,
}

/// Current point and anchor of a Position… target.
pub fn position_of(d: &Doc, t: PosTarget) -> Option<(Vec2, Option<Vec2>)> {
    match t {
        PosTarget::Data(k) => Some((data_caption(d, k)?.0, data_anchor(d, k))),
        PosTarget::Caption(i) => {
            let n = d.notes.get(i)?;
            let anchor = n
                .2
                .link
                .as_ref()
                .filter(|l| l.anchor < d.atoms.len())
                .and_then(|l| atoms_rect(d, &d.component(l.anchor)))
                .map(|r| r.center().to_vec2());
            Some((n.0, anchor))
        }
        PosTarget::AtomNumber(i) => {
            let a = d.atoms.get(i)?;
            let at = match a.number.offset {
                Some(v) => a.p + v,
                None => d
                    .label_positions(&d.base_marks(false))
                    .into_iter()
                    .find(|x| x.0 == i)
                    .map_or(a.p + vec2(0., -17.), |x| x.1),
            };
            Some((at, Some(a.p)))
        }
    }
}

impl Editor {
    pub fn annot_act(&mut self, a: AnnotAct) {
        match a {
            AnnotAct::Annotate(s) => self.open_annotate(s),
            AnnotAct::AnnotateSelection => {
                if let Some(s) = single_subject(self) {
                    self.open_annotate(s)
                }
            }
            AnnotAct::AttachData => self.open_attach_data(),
            AnnotAct::EditData(k) => {
                if let Some(x) = self.doc.data_attachments.get(k) {
                    self.annot.data = Some(DataEdit { index: Some(k), data: x.clone() })
                }
            }
            AnnotAct::DeleteData(k) => self.delete_data(k),
            AnnotAct::SelectLinked(l) => self.select_linked(l),
            AnnotAct::Position(t) => self.open_position(t),
            AnnotAct::Table(p, t) => self.table_act(p, t),
        }
    }
    pub fn open_annotate(&mut self, s: Subject) {
        if !exists(&self.doc, s) {
            return;
        }
        let have = self.doc.annotations_of(s).to_vec();
        let mut rows: Vec<(String, String)> = STANDARD
            .iter()
            .map(|k| {
                let v = have.iter().find(|(x, _)| x == k).map_or(String::new(), |x| x.1.clone());
                (k.to_string(), v)
            })
            .collect();
        rows.extend(have.into_iter().filter(|(k, _)| !STANDARD.contains(&k.as_str())));
        self.annot.annotate = Some(AnnotEdit { subject: s, rows, new_key: String::new() });
    }
    /// Sets the annotations of `s` (one undo step).
    pub fn annotate(&mut self, s: Subject, entries: Vec<(String, String)>) {
        let mut d = self.doc.clone();
        d.set_annotations(s, entries);
        self.cmds.action = Some(if s == Subject::Document { "Document Annotations" } else { "Annotate" }.into());
        self.change(d)
    }
    /// Opens Attach Data for the selected atoms.
    pub fn open_attach_data(&mut self) {
        let atoms = self.selection.atom_set(&self.doc);
        if atoms.is_empty() {
            self.status = "Select the atoms or structure to attach data to".into();
            return;
        }
        self.annot.data = Some(DataEdit {
            index: None,
            data: DataAttachment { atoms, operator: "=".into(), ..Default::default() },
        })
    }
    /// Adds (`index` None) or replaces a data field.
    pub fn attach_data(&mut self, index: Option<usize>, mut x: DataAttachment) -> Option<usize> {
        x.field = clean(x.field.trim());
        x.operator = clean(x.operator.trim());
        x.value = clean(&x.value);
        x.tag = x.tag.trim().chars().take(1).collect();
        x.atoms.retain(|&i| i < self.doc.atoms.len());
        x.atoms.sort_unstable();
        x.atoms.dedup();
        if x.atoms.is_empty() || (x.field.is_empty() && x.value.trim().is_empty()) {
            return None;
        }
        let mut d = self.doc.clone();
        let k = match index.filter(|&k| k < d.data_attachments.len()) {
            Some(k) => {
                d.data_attachments[k] = x;
                k
            }
            None => {
                d.data_attachments.push(x);
                d.data_attachments.len() - 1
            }
        };
        self.cmds.action = Some(if index.is_some() { "Edit Attached Data" } else { "Attach Data" }.into());
        self.change(d);
        Some(k)
    }
    pub fn delete_data(&mut self, k: usize) {
        if k < self.doc.data_attachments.len() {
            let mut d = self.doc.clone();
            d.data_attachments.remove(k);
            self.annot.active_data.set(None);
            self.cmds.action = Some("Delete Attached Data".into());
            self.change(d)
        }
    }
    pub fn select_linked(&mut self, l: Linked) {
        let mut s = Selection::default();
        match l {
            Linked::Data(k) => {
                let Some(x) = self.doc.data_attachments.get(k) else { return };
                s.atoms = x.atoms.clone();
            }
            Linked::Caption(i) => {
                let Some(link) = self.doc.notes.get(i).and_then(|n| n.2.link.as_ref()) else { return };
                if link.anchor >= self.doc.atoms.len() {
                    return;
                }
                s.atoms = self.doc.component(link.anchor);
                s.atoms.sort_unstable();
                s.notes = vec![i];
            }
        }
        self.tool = crate::editor::Tool::Select;
        self.selection = s
    }
    pub fn open_position(&mut self, t: PosTarget) {
        let Some((at, anchor)) = position_of(&self.doc, t) else { return };
        let rel = anchor.map_or(Vec2::ZERO, |a| at - a);
        let mode = match t {
            PosTarget::Data(k) => match self.doc.data_attachments[k].place {
                Place::Auto => 0,
                Place::Angle { .. } => 1,
                Place::Offset(_) => 2,
                Place::Absolute(_) => 3,
            },
            _ if anchor.is_some() => 2,
            _ => 3,
        };
        self.annot.position = Some(PosEdit {
            target: t,
            mode,
            deg: (-rel.y).atan2(rel.x).to_degrees(),
            dist: rel.length(),
            off: rel,
            abs: at,
        })
    }
    /// Moves a Position… target. `Place::Auto` only applies to data.
    pub fn set_position(&mut self, t: PosTarget, place: Place) {
        if !place.valid() {
            return;
        }
        let Some((_, anchor)) = position_of(&self.doc, t) else { return };
        let mut d = self.doc.clone();
        match t {
            PosTarget::Data(k) => d.data_attachments[k].place = place,
            PosTarget::Caption(i) => {
                let Some(at) = (match (place, anchor) {
                    (Place::Absolute(v), _) => Some(v),
                    (Place::Auto, _) => None,
                    (p, Some(a)) => Some(resolve(p, a, a)),
                    (_, None) => None,
                }) else {
                    return;
                };
                d.notes[i].0 = at;
                if let Some(l) = d.notes[i].2.link.as_mut() {
                    l.at = at;
                    // R9-X: an absolute position stays when the structure
                    // moves (ChemDraw `PositioningType`).
                    l.absolute = Some(matches!(place, Place::Absolute(_)))
                }
            }
            PosTarget::AtomNumber(i) => {
                let a = d.atoms[i].p;
                let at = match place {
                    Place::Auto => {
                        d.atoms[i].number.offset = None;
                        a
                    }
                    p => resolve(p, a, a),
                };
                if place != Place::Auto {
                    let v = at - a;
                    if v.length() > 10000. {
                        return;
                    }
                    d.atoms[i].number.offset = Some(v)
                }
            }
        }
        self.cmds.action = Some("Position".into());
        self.change(d)
    }
    /// Annotate, Attach Data and Position windows.
    pub fn annotate_ui(&mut self, ctx: &Context) {
        self.annotate_window(ctx);
        self.data_window(ctx);
        self.position_window(ctx);
        self.table_ui(ctx);
    }
    fn annotate_window(&mut self, ctx: &Context) {
        let Some(mut ed) = self.annot.annotate.take() else { return };
        if !exists(&self.doc, ed.subject) {
            return;
        }
        let title = match ed.subject {
            Subject::Document => "Document Annotations",
            _ => "Annotate",
        };
        let mut open = true;
        let (mut ok, mut cancel) = (false, false);
        Window::new(title).open(&mut open).collapsible(false).default_width(360.).show(ctx, |ui| {
            let mut remove = None;
            Grid::new("annotations").num_columns(3).striped(true).show(ui, |ui| {
                ui.strong("Keyword");
                ui.strong("Content");
                ui.label("");
                ui.end_row();
                for (i, (k, v)) in ed.rows.iter_mut().enumerate() {
                    if STANDARD.contains(&k.as_str()) {
                        ui.label(k.as_str());
                    } else {
                        ui.add(TextEdit::singleline(k).desired_width(100.).char_limit(64));
                    }
                    ui.add(TextEdit::singleline(v).desired_width(200.).char_limit(TEXT_LIMIT));
                    if !STANDARD.contains(&k.as_str()) && ui.small_button("Delete").clicked() {
                        remove = Some(i)
                    } else {
                        ui.label("");
                    }
                    ui.end_row();
                }
            });
            if let Some(i) = remove {
                ed.rows.remove(i);
            }
            ui.horizontal(|ui| {
                ui.add(TextEdit::singleline(&mut ed.new_key).hint_text("New keyword").desired_width(140.).char_limit(64));
                let key = ed.new_key.trim().to_string();
                let fresh = !key.is_empty() && !ed.rows.iter().any(|(k, _)| *k == key);
                if ui.add_enabled(fresh, Button::new("Add Keyword")).clicked() {
                    ed.rows.push((key, String::new()));
                    ed.new_key.clear()
                }
            });
            ui.separator();
            ui.horizontal(|ui| {
                ok = ui.button("OK").clicked();
                cancel = ui.button("Cancel").clicked();
            });
        });
        if ok {
            self.annotate(ed.subject, ed.rows)
        } else if !cancel && open {
            self.annot.annotate = Some(ed)
        }
    }
    fn data_window(&mut self, ctx: &Context) {
        let Some(mut ed) = self.annot.data.take() else { return };
        if ed.index.is_some_and(|k| k >= self.doc.data_attachments.len()) {
            return;
        }
        let mut open = true;
        let (mut ok, mut cancel) = (false, false);
        let title = if ed.index.is_some() { "Edit Attached Data" } else { "Attach Data" };
        Window::new(title).open(&mut open).collapsible(false).default_width(320.).show(ctx, |ui| {
            let x = &mut ed.data;
            Grid::new("attach_data").num_columns(2).show(ui, |ui| {
                ui.label("Field name");
                ui.horizontal(|ui| {
                    ui.add(TextEdit::singleline(&mut x.field).desired_width(140.).char_limit(200));
                    ComboBox::from_id_salt("data_fields").selected_text("…").width(30.).show_ui(ui, |ui| {
                        for f in ["MP", "BP", "Name", "CAS", "Yield", "Purity", "Solubility", "Source", "Comment"] {
                            if ui.selectable_label(x.field == f, f).clicked() {
                                x.field = f.into()
                            }
                        }
                    });
                });
                ui.end_row();
                ui.label("Operator");
                ComboBox::from_id_salt("data_operator")
                    .selected_text(if x.operator.is_empty() { "(none)" } else { x.operator.as_str() })
                    .show_ui(ui, |ui| {
                        for op in OPERATORS {
                            let name = if op.is_empty() { "(none)" } else { op };
                            ui.selectable_value(&mut x.operator, op.to_string(), name);
                        }
                    });
                ui.end_row();
                ui.label("Data");
                ui.add(TextEdit::multiline(&mut x.value).desired_rows(2).desired_width(200.).char_limit(TEXT_LIMIT));
                ui.end_row();
                ui.label("Tag");
                ui.horizontal(|ui| {
                    ui.add(TextEdit::singleline(&mut x.tag).desired_width(24.).char_limit(1));
                    ComboBox::from_id_salt("data_tag_pos").selected_text(x.tag_pos.name()).show_ui(ui, |ui| {
                        for t in TagPos::ALL {
                            ui.selectable_value(&mut x.tag_pos, t, t.name());
                        }
                    });
                });
                ui.end_row();
            });
            ui.weak(format!("Shown as: {}", x.display()));
            ui.weak(format!("Attached to {} atom(s)", x.atoms.len()));
            ui.horizontal(|ui| {
                ok = ui.button("OK").clicked();
                cancel = ui.button("Cancel").clicked();
            });
        });
        if ok {
            self.attach_data(ed.index, ed.data);
        } else if !cancel && open {
            self.annot.data = Some(ed)
        }
    }
    fn position_window(&mut self, ctx: &Context) {
        let Some(mut ed) = self.annot.position.take() else { return };
        let Some((_, anchor)) = position_of(&self.doc, ed.target) else { return };
        let data = matches!(ed.target, PosTarget::Data(_));
        let mut open = true;
        let (mut ok, mut apply, mut cancel) = (false, false, false);
        Window::new("Position").open(&mut open).collapsible(false).resizable(false).show(ctx, |ui| {
            if data {
                ui.radio_value(&mut ed.mode, 0, "Automatic (below the structure)");
            }
            ui.add_enabled_ui(anchor.is_some(), |ui| {
                ui.horizontal(|ui| {
                    ui.radio_value(&mut ed.mode, 1, "Angle");
                    ui.add(DragValue::new(&mut ed.deg).range(-360. ..=360.).suffix("°"));
                    ui.label("distance");
                    ui.add(DragValue::new(&mut ed.dist).range(0. ..=5000.).suffix(" pt"));
                });
                ui.horizontal(|ui| {
                    ui.radio_value(&mut ed.mode, 2, "Offset");
                    ui.add(DragValue::new(&mut ed.off.x).range(-5000. ..=5000.).prefix("x "));
                    ui.add(DragValue::new(&mut ed.off.y).range(-5000. ..=5000.).prefix("y "));
                });
            });
            ui.horizontal(|ui| {
                ui.radio_value(&mut ed.mode, 3, "Absolute");
                ui.add(DragValue::new(&mut ed.abs.x).range(-1e5..=1e5).prefix("x "));
                ui.add(DragValue::new(&mut ed.abs.y).range(-1e5..=1e5).prefix("y "));
            });
            ui.weak("Angles count counter-clockwise from the right; offsets are from the centre of what the item describes.");
            ui.horizontal(|ui| {
                ok = ui.button("OK").clicked();
                apply = ui.button("Apply").clicked();
                cancel = ui.button("Cancel").clicked();
            });
        });
        if ok || apply {
            let place = match ed.mode {
                0 if data => Place::Auto,
                1 if anchor.is_some() => Place::Angle { deg: ed.deg, dist: ed.dist },
                2 if anchor.is_some() => Place::Offset(ed.off),
                _ => Place::Absolute(ed.abs),
            };
            self.set_position(ed.target, place);
        }
        if !ok && !cancel && open {
            self.annot.position = Some(ed)
        }
    }
}

// ------------------------------------------------------------ CDXML

/// `<annotation>` elements of a subject.
pub fn cdxml_children(d: &Doc, s: Subject, next: &mut usize) -> String {
    let mut out = String::new();
    for (k, v) in d.annotations_of(s) {
        out += &format!(
            r#"<annotation id="{next}" Keyword="{}" Content="{}"/>"#,
            crate::files::escape(k),
            crate::files::escape(v)
        );
        *next += 1
    }
    out
}
/// Inserts `children` into the element whose start tag begins at `start`.
fn insert_children(xml: &mut String, start: usize, children: &str) {
    if children.is_empty() {
        return;
    }
    let Some(rel) = xml[start..].find('>') else { return };
    let end = start + rel;
    if xml[..end].ends_with('/') {
        let name: String = xml[start + 1..].chars().take_while(|c| c.is_alphanumeric()).collect();
        xml.replace_range(end - 1..=end, &format!(">{children}</{name}>"));
    } else {
        xml.insert_str(end + 1, children)
    }
}
fn place_attrs(p: Place, k: f32, pos: &dyn Fn(Vec2) -> String) -> String {
    let num = crate::cdxml_doc::num;
    match p {
        Place::Auto => r#" Positioning="auto""#.into(),
        Place::Angle { deg, dist } => format!(
            r#" Positioning="angle" PositioningAngle="{}" BondpaperDistance="{}""#,
            num(deg),
            num(dist * k)
        ),
        Place::Offset(v) => format!(
            r#" Positioning="offset" PositioningOffset="{} {}""#,
            num(v.x * k),
            num(v.y * k)
        ),
        Place::Absolute(v) => format!(r#" Positioning="absolute" BondpaperAt="{}""#, pos(v)),
    }
}
/// Adds annotations and attached data to the CDXML items (`cdxml_doc`):
/// `<annotation>` children for atoms, bonds, captions, arrows and shapes,
/// and an `<objecttag>` per data field inside its structure's fragment.
pub fn cdxml_patch(
    d: &Doc,
    items: &mut [(String, Vec<(Kind, usize)>)],
    next: &mut usize,
    pos: &dyn Fn(Vec2) -> String,
    k: f32,
    colors: &mut Vec<[u8; 3]>,
) {
    if d.annotations.is_empty() && d.data_attachments.is_empty() {
        return;
    }
    for (xml, members) in items.iter_mut() {
        match members.as_slice() {
            [(kind @ (Kind::Note | Kind::Figure | Kind::Arrow), i)] => {
                let s = match kind {
                    Kind::Note => Subject::Note(*i),
                    Kind::Figure => Subject::Figure(*i),
                    _ => Subject::Arrow(*i),
                };
                let c = cdxml_children(d, s, next);
                if let Some(start) = xml.find('<') {
                    insert_children(xml, start, &c)
                }
            }
            list if !list.is_empty() && list.iter().all(|m| m.0 == Kind::Atom) => {
                let atoms: Vec<usize> = list.iter().map(|m| m.1).collect();
                for &j in &atoms {
                    let c = cdxml_children(d, Subject::Atom(j), next);
                    if let Some(start) = xml.find(&format!(r#"<n id="{}" "#, j + 2)) {
                        insert_children(xml, start, &c)
                    }
                }
                for a in &d.annotations {
                    let Subject::Bond(x, y) = a.subject else { continue };
                    if !atoms.contains(&x) {
                        continue;
                    }
                    let c = cdxml_children(d, a.subject, next);
                    let (bx, by) = (format!(r#" B="{}" E="{}" "#, x + 2, y + 2), format!(r#" B="{}" E="{}" "#, y + 2, x + 2));
                    let mut from = 0;
                    while let Some(rel) = xml[from..].find("<b ") {
                        let start = from + rel;
                        let end = start + xml[start..].find('>').unwrap_or(0);
                        let tag = &xml[start..end];
                        if tag.contains(&bx) || tag.contains(&by) {
                            insert_children(xml, start, &c);
                            break;
                        }
                        from = start + 3
                    }
                }
                let mut tags = String::new();
                for (di, da) in d.data_attachments.iter().enumerate() {
                    if !da.atoms.first().is_some_and(|a| atoms.contains(a)) {
                        continue;
                    }
                    let ids: Vec<String> = da.atoms.iter().map(|a| (a + 2).to_string()).collect();
                    let mut extra = String::new();
                    if !da.operator.is_empty() {
                        extra += &format!(r#" BondpaperOperator="{}""#, crate::files::escape(&da.operator))
                    }
                    if !da.tag.is_empty() {
                        extra += &format!(
                            r#" BondpaperTag="{}" BondpaperTagPosition="{}""#,
                            crate::files::escape(&da.tag),
                            da.tag_pos.name()
                        )
                    }
                    tags += &format!(
                        r#"<objecttag id="{next}" TagType="String" Name="{}" StringValue="{}" Persistent="yes" Visible="yes"{}{extra} BondpaperAtoms="{}">"#,
                        crate::files::escape(&da.field),
                        crate::files::escape(&da.value),
                        place_attrs(da.place, k, pos),
                        ids.join(" ")
                    );
                    *next += 1;
                    if let Some(c) = data_caption(d, di) {
                        tags += &c.xml(&pos(c.baseline_anchor(d.style.caption)), *next, d.style, colors);
                        *next += 1;
                    }
                    tags += "</objecttag>";
                }
                if let Some(end) = xml.rfind("</fragment>") {
                    xml.insert_str(end, &tags)
                }
            }
            _ => {}
        }
    }
}
/// Document annotations, written after the page.
pub fn cdxml_document(d: &Doc, next: &mut usize) -> String {
    cdxml_children(d, Subject::Document, next)
}
/// Reads tables, annotations and object tags of a CDXML page.
pub fn read_cdxml(
    root: roxmltree::Node,
    d: &mut Doc,
    map: &HashMap<&str, usize>,
    objects: &[(roxmltree::NodeId, Kind, usize)],
    scale: f32,
    colors: &[[u8; 3]],
) -> crate::files::Result<()> {
    let mut tables: Vec<roxmltree::NodeId> = vec![];
    // Stoichiometry grids (R4-2) are `<table BondpaperStoich>` too; they
    // belong to `crate::stoich`.
    for n in root.descendants().filter(|n| n.has_tag_name("table") && !crate::stoich::is_grid_xml(*n)) {
        d.tables.push(crate::table::from_cdxml(n, scale, colors)?);
        tables.push(n.id());
    }
    let pt = |s: &str| -> Option<Vec2> {
        let v: Vec<f32> = s.split_whitespace().filter_map(|x| x.parse().ok()).collect();
        (v.len() >= 2 && v[0].is_finite() && v[1].is_finite()).then(|| vec2(v[0], v[1]))
    };
    for n in root.descendants().filter(|n| n.has_tag_name("annotation")) {
        let Some(parent) = n.parent_element() else { continue };
        let subject = match parent.tag_name().name() {
            "CDXML" | "page" => Some(Subject::Document),
            "n" => parent.attribute("id").and_then(|id| map.get(id)).map(|&i| Subject::Atom(i)),
            "b" => {
                let at = |k: &str| parent.attribute(k).and_then(|id| map.get(id)).copied();
                at("B").zip(at("E")).map(|(x, y)| Subject::Bond(x.min(y), x.max(y)))
            }
            "table" => tables.iter().position(|&t| t == parent.id()).map(Subject::Table),
            _ => objects.iter().find(|o| o.0 == parent.id()).map(|&(_, kind, i)| match kind {
                Kind::Note => Subject::Note(i),
                Kind::Figure => Subject::Figure(i),
                Kind::Arrow => Subject::Arrow(i),
                Kind::Atom => Subject::Atom(i),
            }),
        };
        let (Some(s), Some(key)) = (subject, n.attribute("Keyword")) else { continue };
        let mut entries = d.annotations_of(s).to_vec();
        entries.push((key.to_string(), n.attribute("Content").unwrap_or("").to_string()));
        d.set_annotations(s, entries);
    }
    for n in root.descendants().filter(|n| n.has_tag_name("objecttag")) {
        let Some(frag) = n.parent_element().filter(|p| p.has_tag_name("fragment")) else { continue };
        let mut atoms: Vec<usize> = n
            .attribute("BondpaperAtoms")
            .unwrap_or("")
            .split_whitespace()
            .filter_map(|id| map.get(id).copied())
            .collect();
        if atoms.is_empty() {
            atoms = frag
                .children()
                .filter(|c| c.has_tag_name("n"))
                .filter_map(|c| c.attribute("id").and_then(|id| map.get(id)).copied())
                .collect();
        }
        let value = n.attribute("StringValue").map(str::to_string).unwrap_or_else(|| {
            n.descendants().filter(|c| c.is_text()).filter_map(|c| c.text()).collect::<String>()
        });
        let num = |k: &str| n.attribute(k).and_then(|v| v.parse::<f32>().ok());
        let place = match n.attribute("Positioning") {
            Some("angle") => Place::Angle {
                deg: num("PositioningAngle").unwrap_or(0.),
                dist: num("BondpaperDistance").unwrap_or(30. / scale) * scale,
            },
            Some("offset") => n
                .attribute("PositioningOffset")
                .and_then(pt)
                .map_or(Place::Auto, |v| Place::Offset(v * scale)),
            Some("absolute") => n.attribute("BondpaperAt").and_then(pt).map_or(Place::Auto, |v| Place::Absolute(v * scale)),
            _ => Place::Auto,
        };
        let tag_pos = TagPos::ALL
            .into_iter()
            .find(|t| Some(t.name()) == n.attribute("BondpaperTagPosition"))
            .unwrap_or_default();
        atoms.sort_unstable();
        atoms.dedup();
        if atoms.is_empty() {
            continue;
        }
        d.data_attachments.push(DataAttachment {
            atoms,
            field: n.attribute("Name").unwrap_or("").to_string(),
            operator: n.attribute("BondpaperOperator").unwrap_or("").to_string(),
            value,
            tag: n.attribute("BondpaperTag").unwrap_or("").chars().take(1).collect(),
            tag_pos,
            place,
        })
    }
    Ok(())
}

// ------------------------------------------------------------ MOL

fn chars(s: &str, a: usize, b: usize) -> String {
    s.chars().skip(a).take(b.saturating_sub(a)).collect()
}
/// `Doc::to_mol` with attached data: the drawing is written without it and
/// a data S-group per field is appended (None without data).
pub fn write_mol(d: &Doc) -> Option<crate::files::Result<String>> {
    if d.data_attachments.is_empty() {
        return None;
    }
    let mut plain = d.clone();
    plain.data_attachments.clear();
    Some(plain.to_mol().map(|text| add_sgroups(d, &text)))
}
fn add_sgroups(d: &Doc, text: &str) -> String {
    let mut lines: Vec<String> = text.lines().map(str::to_string).collect();
    let Some(h) = lines.iter().position(|l| l.contains("V2000")) else { return text.to_string() };
    let n = chars(&lines[h], 0, 3).trim().parse::<usize>().unwrap_or(0);
    // Atom numbers by coordinates (writers may add or drop atoms).
    let coords: Vec<(f32, f32)> = lines[h + 1..(h + 1 + n).min(lines.len())]
        .iter()
        .map(|l| {
            let f = |a, b| chars(l, a, b).trim().parse::<f32>().unwrap_or(f32::NAN);
            (f(0, 10), f(10, 20))
        })
        .collect();
    let number = |i: usize| -> Option<usize> {
        let p = d.atoms.get(i)?.p;
        let (x, y) = (p.x / 32., -p.y / 32.);
        coords
            .iter()
            .position(|&(a, b)| (a - x).abs() < 2e-3 && (b - y).abs() < 2e-3)
            .or_else(|| (coords.len() == d.atoms.len()).then_some(i))
            .map(|j| j + 1)
    };
    let Some(end) = lines.iter().skip(h).position(|l| l.starts_with("M  END")).map(|e| e + h) else {
        return text.to_string();
    };
    let mut base = 0;
    for l in &lines[h..end] {
        if l.starts_with("M  STY") {
            let t: Vec<&str> = l.split_whitespace().skip(3).collect();
            for p in t.chunks(2) {
                base = base.max(p[0].parse::<usize>().unwrap_or(0))
            }
        }
    }
    let mut out = vec![];
    let mut s = base;
    for (k, da) in d.data_attachments.iter().enumerate() {
        let atoms: Vec<usize> = da.atoms.iter().filter_map(|&i| number(i)).collect();
        if atoms.is_empty() {
            continue;
        }
        s += 1;
        out.push(format!("M  STY  1 {s:>3} DAT"));
        for chunk in atoms.chunks(15) {
            let mut l = format!("M  SAL {s:>3}{:>3}", chunk.len());
            for a in chunk {
                l += &format!(" {a:>3}")
            }
            out.push(l)
        }
        let field: String = da.field.chars().take(30).collect();
        let ty = if da.value.trim().parse::<f64>().is_ok() { "N" } else { "T" };
        out.push(format!("M  SDT {s:>3} {field:<30}{ty:<2}{:<20}  {}", "", da.operator).trim_end().to_string());
        let anchor = data_anchor(d, k).unwrap_or_default();
        let (f, g, v) = match da.place {
            Place::Auto => ('R', 'A', Vec2::ZERO),
            Place::Absolute(v) => ('A', 'D', v),
            p => ('R', 'D', resolve(p, anchor, anchor) - anchor),
        };
        let tag = da.tag.chars().next().unwrap_or(' ');
        out.push(format!(
            "M  SDD {s:>3} {:>10.4}{:>10.4}    {f}{g}    ALL  1    {tag} 0  ",
            v.x / 32.,
            -v.y / 32.
        ));
        let value: Vec<char> = da.value.replace('\n', " ").chars().collect();
        let chunks: Vec<String> = if value.is_empty() {
            vec![String::new()]
        } else {
            value.chunks(69).map(|c| c.iter().collect()).collect()
        };
        for (i, c) in chunks.iter().enumerate() {
            let key = if i + 1 == chunks.len() { "SED" } else { "SCD" };
            out.push(format!("M  {key} {s:>3} {c}").trim_end().to_string())
        }
    }
    lines.splice(end..end, out);
    lines.join("\n") + "\n"
}
/// `Doc::mol` for V2000 molfiles with data S-groups: they are removed from
/// the text, the rest is read as usual and the data attached (None when the
/// file has none).
pub fn read_mol(s: &str) -> Option<crate::files::Result<Doc>> {
    let lines: Vec<&str> = s.lines().collect();
    let h = lines.iter().position(|l| l.contains("V2000"))?;
    let mut dat = std::collections::BTreeMap::<usize, DataAttachment>::new();
    for l in &lines[h..] {
        if l.starts_with("M  STY") {
            let t: Vec<&str> = l.split_whitespace().skip(3).collect();
            for p in t.chunks(2) {
                if p.len() == 2 && p[1] == "DAT" {
                    dat.insert(p[0].parse().ok()?, DataAttachment::default());
                }
            }
        }
    }
    if dat.is_empty() {
        return None;
    }
    let mut keep = vec![];
    let mut sdd: HashMap<usize, (char, char, Vec2, char)> = HashMap::new();
    for (row, l) in lines.iter().enumerate() {
        if row <= h || !l.starts_with("M  ") {
            keep.push(l.to_string());
            continue;
        }
        let key = chars(l, 0, 6);
        if key == "M  STY" {
            let t: Vec<&str> = l.split_whitespace().skip(3).collect();
            let rest: Vec<&[&str]> = t.chunks(2).filter(|p| p.len() == 2 && p[1] != "DAT").collect();
            if !rest.is_empty() {
                let mut x = format!("M  STY{:>3}", rest.len());
                for p in rest {
                    x += &format!(" {:>3} {}", p[0], p[1])
                }
                keep.push(x)
            }
            continue;
        }
        let idx = chars(l, 7, 10).trim().parse::<usize>().ok();
        let Some(da) = idx.and_then(|i| dat.get_mut(&i)) else {
            keep.push(l.to_string());
            continue;
        };
        match key.as_str() {
            "M  SAL" => {
                for a in l.split_whitespace().skip(4) {
                    if let Ok(a) = a.parse::<usize>() {
                        if a > 0 {
                            da.atoms.push(a - 1)
                        }
                    }
                }
            }
            "M  SDT" => {
                da.field = chars(l, 11, 41).trim().to_string();
                da.operator = chars(l, 65, 200).trim().to_string();
            }
            "M  SDD" => {
                let f = |a, b| chars(l, a, b).trim().parse::<f32>().unwrap_or(0.);
                let c = |i: usize| l.chars().nth(i).unwrap_or(' ');
                sdd.insert(idx.unwrap_or(0), (c(35), c(36), vec2(f(11, 21), f(21, 31)), c(51)));
            }
            "M  SCD" | "M  SED" => da.value += &chars(l, 11, 300),
            _ => {}
        }
    }
    let text = keep.join("\n") + "\n";
    let mut d = match Doc::parse(&text, "mol") {
        Ok(d) => d,
        Err(e) => return Some(Err(e)),
    };
    for (i, mut da) in dat {
        if let Some(&(f, g, v, tag)) = sdd.get(&i) {
            let v = vec2(v.x * 32., -v.y * 32.);
            da.place = match (f, g) {
                (_, 'A') => Place::Auto,
                ('A', _) => Place::Absolute(v),
                _ => Place::Offset(v),
            };
            if tag != ' ' {
                da.tag = tag.to_string()
            }
        }
        da.value = da.value.trim_end().to_string();
        da.atoms.retain(|&a| a < d.atoms.len());
        da.atoms.sort_unstable();
        da.atoms.dedup();
        if !da.atoms.is_empty() {
            d.data_attachments.push(da)
        }
    }
    Some(Ok(d))
}
