//! File ▸ Page Definition ▸ User Defined and the canvas menu's Individual
//! Definition (R9-5).
//!
//! - **User Defined** is the document's own placement rule: horizontal
//!   placement, top or centred, an optional maximum printed width and a
//!   left indent (`PrintSetup::user`). It is edited in Page Setup, kept in
//!   the document (`.bond`, and CDXML/CDX as `PageDefinition="UserDefined"`
//!   with a private `BondpaperUserDef`) and remembered in the preferences
//!   as the starting point for the next document.
//! - **Individual Definition** gives selected objects a page definition of
//!   their own. Printing, PDF export and the canvas page outline place
//!   each such object (a structure, caption, arrow or shape) by its own
//!   rule on the page grid, at the drawing's printed scale; the rest of the
//!   drawing is placed by the document's definition without them. The
//!   choice is stored on the objects (`AtomExtra::page_def`,
//!   `Format::page_def`, `Style::page_def`, `Look::page_def`), so it
//!   survives moves, copies and undo, and is saved in `.bond` files.
use crate::{
    editor::Editor,
    model::Doc,
    pagedef::{HAlign, PageDef, Params},
    selection::Selection,
};
use eframe::egui::{self, vec2, Vec2};
use serde::{Deserialize, Serialize};

/// Placement rules of the User Defined page definition. Lengths are
/// printed points; a maximum width of 0 means no limit.
#[derive(Clone, Copy, Debug, PartialEq, Serialize, Deserialize)]
#[serde(default)]
pub struct UserDef {
    pub h: HAlign,
    pub top: bool,
    pub max_width: f32,
    pub indent: f32,
}
impl Default for UserDef {
    fn default() -> Self {
        Self { h: HAlign::Left, top: true, max_width: 0., indent: 0. }
    }
}
/// Longest maximum width or indent accepted (points; 40 in).
pub const MAX_LEN: f32 = 2880.;
impl UserDef {
    pub fn is_default(&self) -> bool {
        *self == Self::default()
    }
    pub fn valid(&self) -> bool {
        (0.0..=MAX_LEN).contains(&self.max_width) && (0.0..=MAX_LEN).contains(&self.indent)
    }
    pub fn params(self) -> Params {
        Params {
            h: self.h,
            top: self.top,
            max_width: (self.max_width > 0.).then_some(self.max_width),
            indent: self.indent,
        }
    }
    /// The private CDXML value: alignment, top, maximum width, indent.
    pub fn attr(self) -> String {
        let h = match self.h {
            HAlign::Left => "Left",
            HAlign::Center => "Center",
            HAlign::Right => "Right",
        };
        let n = crate::cdxml_doc::num;
        format!("{h} {} {} {}", if self.top { "top" } else { "middle" }, n(self.max_width), n(self.indent))
    }
    pub fn from_attr(v: &str) -> Option<Self> {
        let w: Vec<&str> = v.split_whitespace().collect();
        let [h, top, max, indent] = w[..] else { return None };
        let u = Self {
            h: match h {
                "Left" => HAlign::Left,
                "Center" => HAlign::Center,
                "Right" => HAlign::Right,
                _ => return None,
            },
            top: top == "top",
            max_width: max.parse().ok().filter(|v: &f32| v.is_finite())?,
            indent: indent.parse().ok().filter(|v: &f32| v.is_finite())?,
        };
        u.valid().then_some(u)
    }
}

/// Private CDXML attribute of an Individual Definition (ChemDraw has none).
pub const ATTR: &str = "BondpaperPageDefinition";
/// ` BondpaperPageDefinition=".."` for an object, empty without one.
pub fn attr(def: Option<PageDef>) -> String {
    def.map(|d| format!(r#" {ATTR}="{}""#, crate::page_exchange::def_name(d))).unwrap_or_default()
}
/// Reads the Individual Definitions of captions, arrows and shapes.
pub fn read_cdxml(root: roxmltree::Node, d: &mut Doc, objects: &[(roxmltree::NodeId, crate::groups::Kind, usize)]) {
    use crate::groups::Kind;
    let doc = root.document();
    for &(id, kind, i) in objects {
        let Some(def) = doc.get_node(id).and_then(|n| n.attribute(ATTR)).and_then(crate::page_exchange::def_from) else { continue };
        let slot = match kind {
            Kind::Note => d.notes.get_mut(i).map(|c| &mut c.2.page_def),
            Kind::Arrow => d.arrows.get_mut(i).map(|a| &mut a.5.page_def),
            Kind::Figure => d.figures.get_mut(i).map(|f| &mut f.look.page_def),
            Kind::Atom => None,
        };
        if let Some(s) = slot {
            *s = Some(def)
        }
    }
}

/// The placement rules of the document's page definition.
pub fn rules(d: &Doc) -> Params {
    def_rules(d, d.print.page_def)
}
/// The placement rules of `def` in document `d`.
pub fn def_rules(d: &Doc, def: PageDef) -> Params {
    match def {
        PageDef::UserDefined => d.print.user.params(),
        x => x.params(),
    }
}

/// Choosing User Defined in a document that has no rules of its own
/// starts from the ones last set in Page Setup.
pub fn adopt_preference(d: &mut Doc) {
    if d.print.user.is_default() {
        if let Some(u) = crate::prefs::lookup(|p| p.page_user_def).filter(UserDef::valid) {
            d.print.user = u
        }
    }
}
/// Remembers `u` for new User Defined documents.
pub fn remember(u: UserDef) {
    if u.valid() {
        crate::prefs::set(|p| p.page_user_def = Some(u))
    }
}

// ------------------------------------------------------------ individual

/// The definitions Individual Definition offers (the multi-column ones
/// flow the whole drawing and do not apply to one object).
pub const INDIVIDUAL: [PageDef; 6] = [
    PageDef::Center,
    PageDef::Tl4,
    PageDef::IdTerm,
    PageDef::FlushLeft,
    PageDef::FlushRight,
    PageDef::UserDefined,
];

/// The Individual Definition of a top-level object (`pagedef::items`).
pub fn own_def(d: &Doc, s: &Selection) -> Option<PageDef> {
    if let Some(&a) = s.atoms.first() {
        return s.atoms.iter().find_map(|&i| d.atoms.get(i)?.extra.page_def).or(d.atoms.get(a)?.extra.page_def);
    }
    if let Some(&i) = s.notes.first() {
        return d.notes.get(i)?.2.page_def;
    }
    if let Some(&i) = s.arrows.first() {
        return d.arrows.get(i)?.5.page_def;
    }
    if let Some(&i) = s.figures.first() {
        return d.figures.get(i)?.look.page_def;
    }
    None
}

/// True when some object has an Individual Definition (and the page is a
/// real paper size).
pub fn has_individual(d: &Doc) -> bool {
    d.style.paper != crate::style::Paper::Drawing
        && (d.atoms.iter().any(|a| a.extra.page_def.is_some())
            || d.notes.iter().any(|c| c.2.page_def.is_some())
            || d.arrows.iter().any(|a| a.5.page_def.is_some())
            || d.figures.iter().any(|f| f.look.page_def.is_some()))
}

/// The drawing without its individually defined objects, and each of
/// those objects as a drawing of its own with its placement rules.
pub struct Split {
    pub main: Doc,
    pub parts: Vec<(Doc, Params)>,
}

/// `None` when no object has an Individual Definition.
pub fn split(d: &Doc) -> Option<Split> {
    if !has_individual(d) {
        return None;
    }
    let mut gone = Selection::default();
    let mut parts = vec![];
    for item in crate::pagedef::items(d) {
        let Some(def) = own_def(d, &item) else { continue };
        let mut part = item.crop(d);
        part.print = d.print.clone();
        parts.push((part, def_rules(d, def)));
        gone.atoms.extend(&item.atoms);
        gone.notes.extend(&item.notes);
        gone.arrows.extend(&item.arrows);
        gone.figures.extend(&item.figures);
    }
    let mut main = d.clone();
    gone.delete(&mut main);
    Some(Split { main, parts })
}

/// Bounds of the drawing the document's own definition places.
pub fn main_bounds(d: &Doc) -> (Vec2, Vec2) {
    match split(d) {
        Some(s) => s.main.drawing_bounds(),
        None => d.drawing_bounds(),
    }
}

/// Where an individually defined `part` prints: the position of its SVG
/// origin in the printable area of the page grid (points) and its scale
/// (points per drawing unit), on the layout `l` of the whole document.
pub fn place_part(d: &Doc, l: &crate::print::Layout, part: &Doc, rules: Params) -> (Vec2, f32) {
    let (lo, hi) = part.drawing_bounds();
    let size = if lo.x.is_finite() && hi.x >= lo.x { hi - lo + Vec2::splat(120.) } else { Vec2::splat(120.) };
    let mut k = l.scale;
    if let Some(w) = rules.max_width {
        k = k.min(w / size.x)
    }
    let k = k.max(1e-4);
    let free = l.total(d) - size * k;
    let x = match rules.h {
        HAlign::Left => rules.indent.min(free.x.max(0.)),
        HAlign::Center => free.x * 0.5,
        HAlign::Right => free.x,
    };
    let y = if rules.top { 0. } else { free.y * 0.5 };
    (vec2(x, y), k)
}

/// Rectangles (drawing units) where each individually defined object
/// prints, as the canvas shows them against the page outline.
pub fn part_rects(d: &Doc) -> Vec<(egui::Rect, PageDef)> {
    let Some(sp) = split(d) else { return vec![] };
    let l = crate::print::layout(d);
    let (lo, _) = sp.main.drawing_bounds();
    let origin = if lo.x.is_finite() { lo - Vec2::splat(60.) } else { Vec2::splat(-60.) };
    let mut defs = crate::pagedef::items(d).into_iter().filter_map(|s| own_def(d, &s));
    sp.parts
        .iter()
        .filter_map(|(part, rules)| {
            let def = defs.next()?;
            let (at, k) = place_part(d, &l, part, *rules);
            let (plo, phi) = part.drawing_bounds();
            let size = if plo.x.is_finite() { phi - plo + Vec2::splat(120.) } else { Vec2::splat(120.) };
            let min = origin + (at - l.offset) / l.scale;
            Some((egui::Rect::from_min_size(min.to_pos2(), size * k / l.scale), def))
        })
        .collect()
}

/// Paints a dashed frame where each individually defined object prints.
pub fn paint_parts(d: &Doc, painter: &egui::Painter, o: egui::Pos2, z: f32) {
    let c = egui::Color32::from_rgb(110, 140, 190);
    for (r, def) in part_rects(d) {
        let r = egui::Rect::from_min_max(o + r.min.to_vec2() * z, o + r.max.to_vec2() * z);
        let pts = [r.left_top(), r.right_top(), r.right_bottom(), r.left_bottom(), r.left_top()];
        painter.extend(egui::Shape::dashed_line(&pts, egui::Stroke::new(1., c), 5., 4.));
        painter.text(r.left_top() + vec2(2., -2.), egui::Align2::LEFT_BOTTOM, def.name(), egui::FontId::proportional(9.), c);
    }
}

/// Sets (or with `None` clears) the Individual Definition of every
/// top-level object of `s`: whole structures of its atoms, and its
/// captions, arrows and shapes. Returns how many objects changed.
pub fn set_individual(d: &mut Doc, s: &Selection, def: Option<PageDef>) -> usize {
    let mut n = 0;
    let atoms = s.atom_set(d);
    let mut done = vec![false; d.atoms.len()];
    for &a in &atoms {
        if a >= d.atoms.len() || done[a] {
            continue;
        }
        for i in d.component(a) {
            done[i] = true;
            if d.atoms[i].extra.page_def != def {
                d.atoms[i].extra.page_def = def;
                n += 1
            }
        }
    }
    for &i in &s.notes {
        if let Some(c) = d.notes.get_mut(i).filter(|c| c.2.page_def != def) {
            c.2.page_def = def;
            n += 1
        }
    }
    for &i in &s.arrows {
        if let Some(a) = d.arrows.get_mut(i).filter(|a| a.5.page_def != def) {
            a.5.page_def = def;
            n += 1
        }
    }
    for &i in &s.figures {
        if let Some(f) = d.figures.get_mut(i).filter(|f| f.look.page_def != def) {
            f.look.page_def = def;
            n += 1
        }
    }
    n
}

/// The Individual Definition every selected object shares, for the check
/// marks in the menu.
fn shared_def(e: &Editor) -> Option<Option<PageDef>> {
    let d = &e.doc;
    let s = &e.selection;
    let mut defs = s
        .atom_set(d)
        .into_iter()
        .filter_map(|i| d.atoms.get(i).map(|a| a.extra.page_def))
        .chain(s.notes.iter().filter_map(|&i| d.notes.get(i).map(|c| c.2.page_def)))
        .chain(s.arrows.iter().filter_map(|&i| d.arrows.get(i).map(|a| a.5.page_def)))
        .chain(s.figures.iter().filter_map(|&i| d.figures.get(i).map(|f| f.look.page_def)));
    let first = defs.next()?;
    defs.all(|x| x == first).then_some(first)
}

/// Context actions (`menus::Act::PageDef`).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum PdAct {
    /// Individual Definition of the selection; `None` follows the document.
    Individual(Option<PageDef>),
}

fn selected_any(e: &Editor) -> bool {
    let s = &e.selection;
    !s.atom_set(&e.doc).is_empty() || !s.notes.is_empty() || !s.arrows.is_empty() || !s.figures.is_empty()
}

/// The canvas menu's Individual Definition submenu.
pub fn context_extras(e: &Editor, t: crate::context_menu::Target, v: &mut Vec<crate::menus::Item>) {
    use crate::menus::{Act, Item};
    if !matches!(t, crate::context_menu::Target::Canvas | crate::context_menu::Target::Selection) {
        return;
    }
    let on = selected_any(e);
    let shared = shared_def(e);
    let mut sub: Vec<Item> = INDIVIDUAL
        .iter()
        .map(|&def| Item::Act {
            text: def.name().into(),
            act: Act::PageDef(PdAct::Individual(Some(def))),
            on: Some(shared == Some(Some(def))),
            enabled: on,
        })
        .collect();
    sub.push(Item::Sep);
    sub.push(Item::Act {
        text: "Document Definition".into(),
        act: Act::PageDef(PdAct::Individual(None)),
        on: Some(shared == Some(None)),
        enabled: on,
    });
    v.push(Item::Sep);
    v.push(Item::Sub("Individual Definition", sub, on));
}

impl Editor {
    pub fn page_def_act(&mut self, a: PdAct) {
        match a {
            PdAct::Individual(def) => {
                let mut d = self.doc.clone();
                if def == Some(PageDef::UserDefined) {
                    adopt_preference(&mut d)
                }
                let n = set_individual(&mut d, &self.selection, def);
                let name = def.map_or("Document Definition", PageDef::name);
                if n == 0 && d == self.doc {
                    self.status = format!("Individual Definition: already {name}");
                    return;
                }
                self.cmds.action = Some(format!("Individual Definition {name}"));
                self.change(d);
                self.status = match def {
                    Some(_) => format!("Individual Definition: {name} for {n} object(s); printing places them apart"),
                    None => "Individual Definition cleared: the document's page definition applies".into(),
                };
            }
        }
    }
    /// File ▸ Page Definition ▸ User Defined…: makes User Defined the
    /// document's definition and opens Page Setup to edit it.
    pub fn user_defined_page(&mut self) {
        if self.doc.print.page_def != PageDef::UserDefined {
            let mut d = self.doc.clone();
            crate::pagedef::apply(&mut d, PageDef::UserDefined);
            self.cmds.action = Some("Page Definition User Defined".into());
            self.change(d);
        }
        self.cmds.dialog = Some(crate::commands::Dialog::PageSetup);
    }
}

/// Page Setup rows of the User Defined definition.
pub fn setup_rows(ui: &mut egui::Ui, u: &mut UserDef) {
    ui.horizontal(|ui| {
        ui.label("Place");
        ui.selectable_value(&mut u.h, HAlign::Left, "Left");
        ui.selectable_value(&mut u.h, HAlign::Center, "Centre");
        ui.selectable_value(&mut u.h, HAlign::Right, "Right");
        ui.separator();
        ui.selectable_value(&mut u.top, true, "Top");
        ui.selectable_value(&mut u.top, false, "Middle");
    });
    ui.horizontal(|ui| {
        let mut w = u.max_width / 72.;
        ui.add(egui::DragValue::new(&mut w).range(0.0..=40.).speed(0.05).fixed_decimals(2).prefix("Max width ").suffix(" in"))
            .on_hover_text("0 means no limit");
        u.max_width = (w * 72.).clamp(0., MAX_LEN);
        let mut i = u.indent / 72.;
        ui.add(egui::DragValue::new(&mut i).range(0.0..=40.).speed(0.05).fixed_decimals(2).prefix("Indent ").suffix(" in"));
        u.indent = (i * 72.).clamp(0., MAX_LEN);
    });
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn user_definition_places_and_limits_the_drawing() {
        let mut d = Doc::from_smiles("CCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCC").unwrap();
        d.style.scale = 1.;
        d.print.page_def = PageDef::UserDefined;
        d.print.user = UserDef { h: HAlign::Left, top: true, max_width: 3. * 72., indent: 36. };
        let l = crate::print::layout(&d);
        let (lo, hi) = d.drawing_bounds();
        assert!((hi.x - lo.x + 120.) * l.scale <= 3. * 72. + 0.01);
        assert_eq!(l.offset, vec2(36., 0.));
        d.print.user.h = HAlign::Right;
        d.print.user.top = false;
        let r = crate::print::layout(&d);
        let free = r.total(&d) - (hi - lo + Vec2::splat(120.)) * r.scale;
        assert!((r.offset.x - free.x).abs() < 1e-3 && (r.offset.y - free.y * 0.5).abs() < 1e-3);
        assert!(UserDef::from_attr(&d.print.user.attr()) == Some(d.print.user));
    }

    #[test]
    fn individual_definition_prints_an_object_apart() {
        let mut d = Doc::from_smiles("CCCC.c1ccccc1").unwrap();
        let items = crate::pagedef::items(&d);
        assert_eq!(items.len(), 2);
        // The benzene goes flush right; the butane stays centred.
        let ring = items.iter().find(|s| s.atoms.len() == 6).unwrap().clone();
        assert!(set_individual(&mut d, &ring, Some(PageDef::FlushRight)) == 6);
        let sp = split(&d).unwrap();
        assert_eq!(sp.main.atoms.len(), 4);
        assert_eq!(sp.parts.len(), 1);
        let l = crate::print::layout(&d);
        let (at, k) = place_part(&d, &l, &sp.parts[0].0, sp.parts[0].1);
        let (plo, phi) = sp.parts[0].0.drawing_bounds();
        // Against the right edge of the printable area, at the top.
        assert!((at.x + (phi.x - plo.x + 120.) * k - l.total(&d).x).abs() < 1e-2);
        assert_eq!(at.y, 0.);
        // The PDF goes through the page writer and holds both objects.
        let pages = crate::print::page_svgs(&d, false, "x");
        assert_eq!(pages.len(), 1);
        assert_eq!(pages[0].matches("<svg").count(), 3);
        assert!(crate::print::pdf(&d, false, "x").unwrap().starts_with(b"%PDF"));
        // The outline shows where the ring prints.
        let rects = part_rects(&d);
        assert_eq!(rects.len(), 1);
        assert_eq!(rects[0].1, PageDef::FlushRight);
        // Saved in .bond; clearing it restores the plain layout.
        let back = Doc::parse(&serde_json::to_string(&d).unwrap(), "bond").unwrap();
        assert!(has_individual(&back));
        set_individual(&mut d, &ring, None);
        assert!(split(&d).is_none());
    }
}
