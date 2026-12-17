//! Colour (WP-C): per-object colour, the document palette, Color by Element,
//! highlight halos and ring fills.
//!
//! Colours live on the objects themselves: `Atom::color`, `BondMeta::color`,
//! arrow `Style::color`, figure pens and caption faces. Highlights are
//! `Atom::highlight` and `BondMeta::highlight`; ring fills are
//! `Doc::ring_fills` (atom cycles) and disappear when their ring is broken.
//! `crate::render` calls [`underlay`] (drawn under everything) and
//! [`bond_marks`]/[`tint`] while it builds the marks.
use crate::{
    editor::Editor,
    figures::Pen,
    model::Doc,
    render::Mark,
    selection::Selection,
};
use eframe::egui::{self, *};
use emath::Vec2 as V;
use serde::{Deserialize, Serialize};

pub type Rgb = [u8; 3];
/// The document palette holds at most this many custom colours.
pub const MAX_PALETTE: usize = 20;

/// A filled ring: its atoms in ring order and the fill colour.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct RingFill {
    pub atoms: Vec<usize>,
    pub rgb: Rgb,
}

/// The 20 fixed highlight colours (light tints so the drawing stays legible).
pub const HIGHLIGHTS: [Rgb; 20] = [
    [255, 241, 118],
    [255, 213, 128],
    [255, 183, 160],
    [255, 171, 196],
    [240, 170, 230],
    [212, 180, 255],
    [180, 196, 255],
    [160, 216, 255],
    [150, 236, 245],
    [150, 240, 210],
    [176, 240, 170],
    [210, 244, 150],
    [236, 236, 236],
    [210, 210, 210],
    [255, 226, 180],
    [255, 204, 204],
    [204, 229, 255],
    [204, 255, 229],
    [229, 204, 255],
    [255, 255, 190],
];
/// The 25 fixed ring-fill colours.
pub const RING_FILLS: [Rgb; 25] = [
    [255, 250, 160],
    [255, 226, 140],
    [255, 200, 150],
    [255, 176, 176],
    [255, 170, 210],
    [242, 176, 242],
    [214, 186, 255],
    [190, 200, 255],
    [170, 214, 255],
    [160, 232, 250],
    [160, 240, 224],
    [176, 240, 184],
    [206, 244, 170],
    [232, 244, 170],
    [240, 240, 240],
    [220, 220, 220],
    [200, 200, 200],
    [250, 210, 120],
    [240, 150, 150],
    [150, 200, 240],
    [150, 220, 160],
    [210, 160, 220],
    [250, 190, 110],
    [140, 210, 200],
    [190, 170, 140],
];

fn color32([r, g, b]: Rgb) -> Color32 {
    Color32::from_rgb(r, g, b)
}

// ------------------------------------------------------------ selection

/// Bonds a selection covers: bonds selected as such and bonds whose two atoms
/// are selected.
pub fn selected_bonds(d: &Doc, s: &Selection) -> Vec<usize> {
    let mut out: Vec<usize> = s.bonds.iter().copied().filter(|&b| b < d.bonds.len()).collect();
    for (k, b) in d.bonds.iter().enumerate() {
        if s.atoms.contains(&b.0) && s.atoms.contains(&b.1) {
            out.push(k)
        }
    }
    out.sort_unstable();
    out.dedup();
    out
}

/// Colours the selected atoms (labels), bonds, captions, figures and arrows.
/// `None` is the Foreground colour.
pub fn apply_color(d: &mut Doc, s: &Selection, rgb: Option<Rgb>) {
    for &i in &s.atoms {
        if let Some(a) = d.atoms.get_mut(i) {
            a.color = rgb
        }
    }
    for e in selected_bonds(d, s) {
        d.meta_mut(e).color = rgb
    }
    let ink = d.style.ink;
    for &i in &s.figures {
        if let Some(f) = d.figures.get_mut(i) {
            f.pen.rgb = rgb.unwrap_or(ink)
        }
    }
    for &i in &s.notes {
        if let Some(c) = d.notes.get_mut(i) {
            let mut faces = c.faces();
            for f in &mut faces {
                f.color = rgb
            }
            c.set_faces(&faces)
        }
    }
    for &i in &s.arrows {
        if let Some(a) = d.arrows.get_mut(i) {
            a.5.color = rgb
        }
    }
}

/// Every colour used by the selection (Foreground as the document ink), for
/// the check marks of the Colors menu.
pub fn in_use(d: &Doc, s: &Selection) -> Vec<Rgb> {
    let ink = d.style.ink;
    let mut out = vec![];
    for &i in &s.atoms {
        if let Some(a) = d.atoms.get(i) {
            out.push(a.color.unwrap_or(ink))
        }
    }
    for e in selected_bonds(d, s) {
        out.push(d.meta(e).color.unwrap_or(ink))
    }
    for &i in &s.figures {
        if let Some(f) = d.figures.get(i) {
            out.push(f.pen.rgb)
        }
    }
    for &i in &s.notes {
        if let Some(c) = d.notes.get(i) {
            out.extend(c.faces().iter().map(|f| f.color.unwrap_or(ink)))
        }
    }
    for &i in &s.arrows {
        if let Some(a) = d.arrows.get(i) {
            out.push(a.5.color.unwrap_or(ink))
        }
    }
    out.sort_unstable();
    out.dedup();
    out
}

/// Adds a custom colour to the document palette (the oldest one goes when
/// the palette is full).
pub fn add_to_palette(d: &mut Doc, rgb: Rgb) {
    if !d.palette.contains(&rgb) {
        d.palette.push(rgb);
        while d.palette.len() > MAX_PALETTE {
            d.palette.remove(0);
        }
    }
}

// ------------------------------------------------------------ by element

/// Built-in Color by Element colour; `None` for elements drawn in ink.
pub fn default_element_rgb(e: &str) -> Option<Rgb> {
    let c = crate::render::color(e);
    (c != crate::render::INK).then(|| [c.r(), c.g(), c.b()])
}
/// Colour by element for `e`: the user's choice from the periodic table
/// (persisted in the preferences), else the built-in colour.
pub fn element_rgb(e: &str) -> Option<Rgb> {
    crate::prefs::get()
        .element_colors
        .get(e)
        .copied()
        .or_else(|| default_element_rgb(e))
}
/// Persists the Color by Element colour of element `e`.
pub fn set_element_rgb(e: &str, rgb: Rgb) {
    crate::prefs::set(|p| {
        p.element_colors.insert(e.to_string(), rgb);
    })
}
/// Restores the built-in Color by Element colour of element `e`.
pub fn reset_element_rgb(e: &str) {
    crate::prefs::set(|p| {
        p.element_colors.remove(e);
    })
}
/// Colors > By Element: colours the element labels among `ids` once. The
/// colour is static: relabeling an atom later keeps it.
pub fn apply_by_element(d: &mut Doc, ids: &[usize], table: &dyn Fn(&str) -> Option<Rgb>) -> usize {
    let mut n = 0;
    for &i in ids {
        let Some(a) = d.atoms.get_mut(i) else { continue };
        if crate::model::element(&a.e).is_none() {
            continue;
        }
        if let Some(rgb) = table(&a.e) {
            a.color = Some(rgb);
            n += 1
        } else if a.e != "C" {
            a.color = None
        }
    }
    n
}

// ------------------------------------------------------------ highlight and ring fill

/// Sets (or with `None` removes) the highlight of the selected atoms and
/// bonds. Returns the number of objects changed.
pub fn set_highlight(d: &mut Doc, s: &Selection, rgb: Option<Rgb>) -> usize {
    let mut n = 0;
    for i in s.atom_set(d) {
        if d.atoms[i].highlight != rgb {
            d.atoms[i].highlight = rgb;
            n += 1
        }
    }
    let mut bonds = selected_bonds(d, s);
    // A selected bond's atoms count as selected (atom_set), so their bonds too.
    let atoms = s.atom_set(d);
    for (k, b) in d.bonds.iter().enumerate() {
        if atoms.contains(&b.0) && atoms.contains(&b.1) {
            bonds.push(k)
        }
    }
    bonds.sort_unstable();
    bonds.dedup();
    for e in bonds {
        if d.meta(e).highlight != rgb {
            d.meta_mut(e).highlight = rgb;
            n += 1
        }
    }
    n
}
/// True while `f` is still a closed ring of bonds.
pub fn valid(d: &Doc, f: &RingFill) -> bool {
    let r = &f.atoms;
    r.len() >= 3
        && r.iter().all(|&i| i < d.atoms.len())
        && (0..r.len()).all(|k| d.find(r[k], r[(k + 1) % r.len()]).is_some())
}
/// Drops ring fills whose ring was broken.
pub fn prune(d: &mut Doc) {
    if d.ring_fills.iter().all(|f| valid(d, f)) {
        return;
    }
    let keep: Vec<bool> = d.ring_fills.iter().map(|f| valid(d, f)).collect();
    let mut k = 0;
    d.ring_fills.retain(|_| {
        k += 1;
        keep[k - 1]
    })
}
/// Keeps `ring_fills` consistent after atom `i` was removed.
pub fn forget_atom(d: &mut Doc, i: usize) {
    d.ring_fills.retain(|f| !f.atoms.contains(&i));
    for f in &mut d.ring_fills {
        for x in &mut f.atoms {
            *x -= usize::from(*x > i)
        }
    }
}
/// Copies the fills of `src` whose atoms all map through `index` into `dst`.
pub fn copy_fills(src: &Doc, index: &[Option<usize>], dst: &mut Doc) {
    for f in &src.ring_fills {
        if let Some(atoms) = f
            .atoms
            .iter()
            .map(|&i| index.get(i).copied().flatten())
            .collect::<Option<Vec<_>>>()
        {
            dst.ring_fills.push(RingFill { atoms, rgb: f.rgb })
        }
    }
}
fn same_ring(a: &[usize], b: &[usize]) -> bool {
    let mut x = a.to_vec();
    let mut y = b.to_vec();
    x.sort_unstable();
    y.sort_unstable();
    x == y
}
/// Fills (or with `None` unfills) the rings whose atoms are all selected.
/// Returns the number of rings changed.
pub fn set_ring_fill(d: &mut Doc, s: &Selection, rgb: Option<Rgb>) -> usize {
    let atoms = s.atom_set(d);
    let rings = crate::aromatic::rings_among(d, &atoms);
    let mut n = 0;
    for r in rings {
        let at = d.ring_fills.iter().position(|f| same_ring(&f.atoms, &r));
        match (at, rgb) {
            (Some(k), None) => {
                d.ring_fills.remove(k);
                n += 1
            }
            (Some(k), Some(c)) => {
                if d.ring_fills[k].rgb != c {
                    d.ring_fills[k].rgb = c;
                    n += 1
                }
            }
            (None, Some(c)) => {
                d.ring_fills.push(RingFill { atoms: r, rgb: c });
                n += 1
            }
            (None, None) => {}
        }
    }
    n
}
/// Expand Label: the atoms that replace label atom `i` (including `i`) and
/// the bonds among them take its colour and highlight.
pub fn propagate(d: &mut Doc, color: Option<Rgb>, highlight: Option<Rgb>, atoms: &[usize]) {
    if color.is_none() && highlight.is_none() {
        return;
    }
    for &j in atoms {
        if let Some(a) = d.atoms.get_mut(j) {
            a.highlight = a.highlight.or(highlight);
            a.color = a.color.or(color);
        }
    }
    for k in 0..d.bonds.len() {
        let b = &d.bonds[k];
        if atoms.contains(&b.0) && atoms.contains(&b.1) {
            let m = d.meta_mut(k);
            m.highlight = m.highlight.or(highlight);
            m.color = m.color.or(color);
        }
    }
}

// ------------------------------------------------------------ rendering

/// Width of a highlight halo along a bond.
pub fn halo_width(d: &Doc) -> f32 {
    (d.style.bond_length * 0.3).clamp(5., 24.)
}
/// Marks drawn under everything else: ring fills, then highlight halos
/// (one segment per highlighted bond, one disc per highlighted atom).
pub fn underlay(d: &Doc) -> Vec<Mark> {
    let mut out = vec![];
    for f in d.ring_fills.iter().filter(|f| valid(d, f)) {
        let mut pts: Vec<V> = f.atoms.iter().map(|&i| d.atoms[i].p).collect();
        pts.push(pts[0]);
        out.push(Mark::Path(
            pts,
            Pen {
                filled: true,
                fill: f.rgb,
                rgb: f.rgb,
                opacity: 100,
                outline: false,
                ..Pen::default()
            },
        ))
    }
    let w = halo_width(d);
    for (k, b) in d.bonds.iter().enumerate() {
        if let Some(rgb) = d.meta(k).highlight {
            out.push(Mark::Path(
                vec![d.atoms[b.0].p, d.atoms[b.1].p],
                Pen {
                    width: w,
                    rgb,
                    ..Pen::default()
                },
            ))
        }
    }
    // Discs are filled paths so the canvas paints them in the same (first)
    // pass as the halos, under coloured bonds.
    for a in &d.atoms {
        if let Some(rgb) = a.highlight {
            let disc = (0..=24)
                .map(|k| a.p + V::angled(k as f32 * std::f32::consts::TAU / 24.) * w * 0.75)
                .collect();
            out.push(filled(disc, rgb))
        }
    }
    out
}

/// The mark drawn in colour `rgb`. Lines and heads become coloured paths
/// (stroke width `stroke`), so every renderer that handles paths shows them.
pub fn tint(m: Mark, rgb: Rgb, stroke: f32) -> Mark {
    match m {
        Mark::Line(a, b) => Mark::Path(
            vec![a, b],
            Pen {
                width: stroke,
                rgb,
                ..Pen::default()
            },
        ),
        Mark::Head(a, b, c) => filled(vec![a, b, c, a], rgb),
        Mark::Path(p, pen) => Mark::Path(
            p,
            Pen {
                rgb,
                fill: if pen.filled && !pen.outline { rgb } else { pen.fill },
                ..pen
            },
        ),
        Mark::Dot(p, r, _) => Mark::Dot(p, r, color32(rgb)),
        Mark::Text(p, t, s, _) => Mark::Text(p, t, s, color32(rgb)),
        m => m,
    }
}
fn filled(pts: Vec<V>, rgb: Rgb) -> Mark {
    Mark::Path(
        pts,
        Pen {
            filled: true,
            fill: rgb,
            rgb,
            opacity: 100,
            outline: false,
            ..Pen::default()
        },
    )
}
/// Clips polygon `poly` to the side of the line through `mid` (normal `n`)
/// where `(p - mid)·n` has sign `keep`.
fn clip(poly: &[V], mid: V, n: V, keep: f32) -> Vec<V> {
    let s = |p: V| (p - mid).dot(n) * keep;
    let mut out = vec![];
    for k in 0..poly.len() {
        let (a, b) = (poly[k], poly[(k + 1) % poly.len()]);
        let (sa, sb) = (s(a), s(b));
        if sa >= 0. {
            out.push(a)
        }
        if (sa >= 0.) != (sb >= 0.) {
            out.push(a + (b - a) * (sa / (sa - sb)))
        }
    }
    out
}
/// Splits the marks of one bond at the perpendicular bisector of `a`-`b`
/// and colours each half (`None` keeps the original colour).
fn split(marks: Vec<Mark>, a: V, b: V, ca: Option<Rgb>, cb: Option<Rgb>, stroke: f32) -> Vec<Mark> {
    let mid = (a + b) * 0.5;
    let n = b - a;
    let side = |p: V| if (p - mid).dot(n) < 0. { ca } else { cb };
    let paint = |m: Mark, c: Option<Rgb>| match c {
        Some(rgb) => tint(m, rgb, stroke),
        None => m,
    };
    let mut out = vec![];
    for m in marks {
        match m {
            Mark::Line(p, q) => {
                let (sp, sq) = ((p - mid).dot(n), (q - mid).dot(n));
                if (sp < 0.) == (sq < 0.) || ca == cb {
                    out.push(paint(Mark::Line(p, q), side((p + q) * 0.5)));
                } else {
                    let x = p + (q - p) * (sp / (sp - sq));
                    out.push(paint(Mark::Line(p, x), side(p)));
                    out.push(paint(Mark::Line(x, q), side(q)));
                }
            }
            Mark::Head(p, q, r) => {
                for (keep, c) in [(-1., ca), (1., cb)] {
                    let poly = clip(&[p, q, r], mid, n, keep);
                    if poly.len() < 3 {
                        continue;
                    }
                    match c {
                        Some(rgb) => {
                            let mut closed = poly.clone();
                            closed.push(poly[0]);
                            out.push(filled(closed, rgb))
                        }
                        None => {
                            for k in 1..poly.len() - 1 {
                                out.push(Mark::Head(poly[0], poly[k], poly[k + 1]))
                            }
                        }
                    }
                }
            }
            Mark::Path(pts, pen) if !pen.filled => {
                for w in pts.windows(2) {
                    let (p, q) = (w[0], w[1]);
                    let (sp, sq) = ((p - mid).dot(n), (q - mid).dot(n));
                    let pieces = if (sp < 0.) == (sq < 0.) {
                        vec![(p, q)]
                    } else {
                        let x = p + (q - p) * (sp / (sp - sq));
                        vec![(p, x), (x, q)]
                    };
                    for (s, e) in pieces {
                        out.push(paint(Mark::Path(vec![s, e], pen), side((s + e) * 0.5)))
                    }
                }
            }
            Mark::Path(pts, pen) => {
                let c = pts.iter().fold(V::ZERO, |s, &p| s + p) / pts.len().max(1) as f32;
                out.push(paint(Mark::Path(pts, pen), side(c)))
            }
            Mark::Dot(p, r, c) => out.push(paint(Mark::Dot(p, r, c), side(p))),
            m => out.push(m),
        }
    }
    out
}
/// Bond marks (one list per bond) with bond colours applied: a coloured
/// bond is drawn entirely in its colour; an uncoloured bond takes, half by
/// half, the colour of an unlabeled coloured end atom.
pub fn bond_marks(d: &Doc, per: Vec<Vec<Mark>>, visible: &dyn Fn(usize) -> bool) -> Vec<Mark> {
    let stroke = d.style.stroke;
    let mut out = vec![];
    for (k, marks) in per.into_iter().enumerate() {
        let Some(b) = d.bonds.get(k) else {
            out.extend(marks);
            continue;
        };
        if let Some(rgb) = d.meta(k).color {
            out.extend(marks.into_iter().map(|m| tint(m, rgb, stroke)));
            continue;
        }
        let end = |i: usize| d.atoms[i].color.filter(|_| !visible(i) && !d.display.plain_bonds);
        let (ca, cb) = (end(b.0), end(b.1));
        if ca.is_none() && cb.is_none() {
            out.extend(marks)
        } else {
            out.extend(split(marks, d.atoms[b.0].p, d.atoms[b.1].p, ca, cb, stroke))
        }
    }
    out
}

/// Chemical symbols; a symbol on a coloured atom takes the atom's colour.
pub fn symbol_marks(d: &Doc) -> Vec<Mark> {
    let tinted = |s: &crate::symbols::Symbol| crate::symbol_ink::color(d, s);
    if !d.symbols.iter().any(|s| tinted(s).is_some()) {
        return crate::symbols::marks(d);
    }
    let mut one = d.clone();
    let mut out = vec![];
    for s in &d.symbols {
        one.symbols = vec![*s];
        let marks = crate::symbols::marks(&one);
        match tinted(s) {
            Some(rgb) => out.extend(marks.into_iter().map(|m| tint(m, rgb, d.style.stroke))),
            None => out.extend(marks),
        }
    }
    out
}

// ------------------------------------------------------------ editor and UI

/// What the Other… colour dialog applies its colour to.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub enum Target {
    #[default]
    Color,
    Highlight,
    RingFill,
}
#[derive(Default)]
pub struct ColorUi {
    /// Open Other… dialog: target and colour being chosen.
    pub other: Option<(Target, Rgb)>,
    /// Show Highlight Colors Toolbar.
    pub highlight_bar: bool,
    /// Show Ring Fill Colors Toolbar.
    pub ring_bar: bool,
    /// Last custom highlight and ring-fill colours ("Apply custom").
    pub custom_highlight: Option<Rgb>,
    pub custom_ring: Option<Rgb>,
}

impl Editor {
    fn color_change(&mut self, action: &str, f: impl FnOnce(&mut Doc, &Selection) -> usize) {
        let mut d = self.doc.clone();
        let s = self.selection.clone();
        f(&mut d, &s);
        self.cmds.action = Some(action.into());
        self.change(d)
    }
    /// Colors menu: colour the selection (`None` = Foreground).
    pub fn apply_color(&mut self, rgb: Option<Rgb>) {
        self.color_change("Color", |d, s| {
            apply_color(d, s, rgb);
            0
        })
    }
    /// Colors > Other…: adds the colour to the document palette and applies it.
    pub fn apply_custom_color(&mut self, rgb: Rgb) {
        self.color_change("Color", |d, s| {
            add_to_palette(d, rgb);
            apply_color(d, s, Some(rgb));
            0
        })
    }
    pub fn apply_highlight(&mut self, rgb: Option<Rgb>) {
        self.color_change(
            if rgb.is_some() { "Highlight" } else { "Remove Highlight" },
            |d, s| set_highlight(d, s, rgb),
        )
    }
    pub fn apply_ring_fill(&mut self, rgb: Option<Rgb>) {
        let mut d = self.doc.clone();
        let n = set_ring_fill(&mut d, &self.selection, rgb);
        if n == 0 && rgb.is_some() {
            self.status = "Select a ring to fill".into();
            return;
        }
        self.cmds.action = Some(if rgb.is_some() { "Ring Fill" } else { "Remove Ring Fill" }.into());
        self.change(d)
    }
    /// Colors > By Element: colours the selected labels (all labels when
    /// nothing is selected) with the periodic-table colours, once.
    pub fn color_by_element(&mut self) {
        let mut ids = self.selection.atom_set(&self.doc);
        if self.selection.len() == 0 {
            ids = (0..self.doc.atoms.len()).collect()
        }
        let mut d = self.doc.clone();
        apply_by_element(&mut d, &ids, &element_rgb);
        self.cmds.action = Some("Color by Element".into());
        self.change(d)
    }
    /// Document palette entries and Other… for the Colors menu.
    pub fn palette_menu(&mut self, ui: &mut Ui) {
        let used = if self.selection.len() > 0 {
            in_use(&self.doc, &self.selection)
        } else {
            vec![]
        };
        let enabled = self.selection.len() > 0;
        for rgb in self.doc.palette.clone() {
            ui.horizontal(|ui| {
                swatch(ui, rgb);
                let check = if used.contains(&rgb) { "✔" } else { "   " };
                let text = format!("{check} #{:02X}{:02X}{:02X}", rgb[0], rgb[1], rgb[2]);
                if ui.add_enabled(enabled, Button::new(text)).clicked() {
                    self.apply_color(Some(rgb));
                    ui.close_menu()
                }
            });
        }
        if ui.add_enabled(enabled, Button::new("Other…")).clicked() {
            let start = used.first().copied().unwrap_or(self.doc.style.ink);
            self.color_ui.other = Some((Target::Color, start));
            ui.close_menu()
        }
    }
    /// The Other… dialog and the Highlight / Ring Fill colour toolbars.
    pub fn color_windows(&mut self, ctx: &Context) {
        if let Some((target, mut rgb)) = self.color_ui.other {
            let mut open = true;
            let mut done = None;
            Window::new("Choose a colour")
                .collapsible(false)
                .resizable(false)
                .open(&mut open)
                .show(ctx, |ui| {
                    let mut c = color32(rgb);
                    egui::widgets::color_picker::color_picker_color32(
                        ui,
                        &mut c,
                        egui::widgets::color_picker::Alpha::Opaque,
                    );
                    rgb = [c.r(), c.g(), c.b()];
                    ui.horizontal(|ui| {
                        if ui.button("OK").clicked() {
                            done = Some(true)
                        }
                        if ui.button("Cancel").clicked() {
                            done = Some(false)
                        }
                    });
                });
            self.color_ui.other = (open && done.is_none()).then_some((target, rgb));
            if done == Some(true) {
                match target {
                    Target::Color => self.apply_custom_color(rgb),
                    Target::Highlight => {
                        self.color_ui.custom_highlight = Some(rgb);
                        self.apply_highlight(Some(rgb))
                    }
                    Target::RingFill => {
                        self.color_ui.custom_ring = Some(rgb);
                        self.apply_ring_fill(Some(rgb))
                    }
                }
            }
        }
        for target in [Target::Highlight, Target::RingFill] {
            let (open, title, colors, custom) = match target {
                Target::Highlight => (
                    self.color_ui.highlight_bar,
                    "Highlight Colors",
                    &HIGHLIGHTS[..],
                    self.color_ui.custom_highlight,
                ),
                _ => (
                    self.color_ui.ring_bar,
                    "Ring Fill Colors",
                    &RING_FILLS[..],
                    self.color_ui.custom_ring,
                ),
            };
            if !open {
                continue;
            }
            let mut keep = true;
            let mut pick: Option<Option<Rgb>> = None;
            let mut change_custom = false;
            Window::new(title)
                .open(&mut keep)
                .resizable(false)
                .collapsible(true)
                .default_width(150.)
                .show(ctx, |ui| {
                    Grid::new(title).spacing(vec2(3., 3.)).show(ui, |ui| {
                        for (k, &rgb) in colors.iter().enumerate() {
                            if swatch_button(ui, rgb).clicked() {
                                pick = Some(Some(rgb))
                            }
                            if k % 5 == 4 {
                                ui.end_row()
                            }
                        }
                    });
                    ui.horizontal(|ui| {
                        if let Some(c) = custom {
                            if swatch_button(ui, c).on_hover_text("Apply custom").clicked() {
                                pick = Some(Some(c))
                            }
                        }
                        if ui.small_button("Custom…").clicked() {
                            change_custom = true
                        }
                        if ui.small_button("Remove").clicked() {
                            pick = Some(None)
                        }
                    });
                });
            match target {
                Target::Highlight => self.color_ui.highlight_bar = keep,
                _ => self.color_ui.ring_bar = keep,
            }
            if change_custom {
                self.color_ui.other = Some((target, custom.unwrap_or(colors[0])))
            }
            match (pick, target) {
                (Some(c), Target::Highlight) => self.apply_highlight(c),
                (Some(c), _) => self.apply_ring_fill(c),
                _ => {}
            }
        }
    }
}
pub fn swatch(ui: &mut Ui, rgb: Rgb) {
    let (r, _) = ui.allocate_exact_size(vec2(12., 12.), Sense::hover());
    ui.painter().rect_filled(r, 2., color32(rgb));
}
fn swatch_button(ui: &mut Ui, rgb: Rgb) -> Response {
    let (r, resp) = ui.allocate_exact_size(vec2(22., 18.), Sense::click());
    ui.painter().rect_filled(r, 3., color32(rgb));
    if resp.hovered() {
        ui.painter().rect_stroke(
            r,
            3.,
            Stroke::new(1.5, crate::render::BLUE),
            StrokeKind::Inside,
        );
    }
    resp.on_hover_text(format!("#{:02X}{:02X}{:02X}", rgb[0], rgb[1], rgb[2]))
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::editor::Tool;
    use emath::vec2;

    const RED: Rgb = [255, 0, 0];
    const GREEN: Rgb = [0, 160, 0];

    fn chain(n: usize) -> Doc {
        let mut d = Doc::default();
        for k in 0..n {
            d.add(vec2(k as f32 * 48., (k % 2) as f32 * 26.), "C");
        }
        for k in 1..n {
            d.link(k - 1, k, 1)
        }
        d
    }
    fn hexagon(d: &mut Doc) -> Vec<usize> {
        let ids: Vec<usize> = (0..6)
            .map(|k| d.add(V::angled(k as f32 * std::f32::consts::TAU / 6.) * 48., "C"))
            .collect();
        for k in 0..6 {
            d.link(ids[k], ids[(k + 1) % 6], 1)
        }
        ids
    }
    fn paths_with(marks: &[Mark], rgb: Rgb) -> usize {
        marks
            .iter()
            .filter(|m| matches!(m, Mark::Path(_, pen) if pen.rgb == rgb))
            .count()
    }

    #[test]
    fn one_red_bond_in_svg_and_cdxml_round_trip() {
        let mut d = chain(3);
        let s = Selection {
            bonds: vec![0],
            ..Default::default()
        };
        apply_color(&mut d, &s, Some(RED));
        assert_eq!(d.meta(0).color, Some(RED));
        assert_eq!(d.meta(1).color, None);
        let svg = d.svg(false);
        roxmltree::Document::parse(&svg).unwrap();
        assert_eq!(svg.matches(r##"stroke="#ff0000""##).count(), 1, "{svg}");
        let xml = d.cdxml();
        let b = xml.split("<b ").nth(1).unwrap();
        assert!(b.split("/>").next().unwrap().contains(" color=\""), "{xml}");
        assert!(xml.contains("<colortable>"));
        let back = Doc::parse(&xml, "cdxml").unwrap();
        assert_eq!(back.meta(0).color, Some(RED));
        assert_eq!(back.meta(1).color, None);
        // Native format keeps it too; Foreground removes it.
        let json = serde_json::to_string(&d).unwrap();
        assert_eq!(Doc::parse(&json, "bond").unwrap().meta(0).color, Some(RED));
        apply_color(&mut d, &s, None);
        assert_eq!(d.meta(0).color, None);
        assert_eq!(d.svg(false).matches(r##"stroke="#ff0000""##).count(), 0);
    }
    #[test]
    fn atom_label_and_unlabeled_half_bonds() {
        let mut d = chain(3);
        d.atoms[2].e = "O".into();
        let s = Selection {
            atoms: vec![1, 2],
            ..Default::default()
        };
        // Atoms 1 and 2 plus the bond between them.
        apply_color(&mut d, &s, Some(GREEN));
        assert_eq!(d.meta(1).color, Some(GREEN));
        let m = d.marks(false);
        assert!(m.iter().any(|m| matches!(m, Mark::Text(_, t, _, c) if t == "O" && *c == color32(GREEN))));
        // Bond 0 is uncoloured, but its half at unlabeled atom 1 is green.
        let mut only = d.clone();
        only.meta_mut(1).color = None;
        only.atoms[2].color = None;
        let marks = only.marks(false);
        assert_eq!(paths_with(&marks, GREEN), 2, "half of bond 0 and half of bond 1");
        // The labeled O's colour stays on its label.
        let mut o = chain(3);
        o.atoms[2].e = "O".into();
        o.atoms[2].color = Some(GREEN);
        assert_eq!(paths_with(&o.marks(false), GREEN), 0);
        // CDXML keeps the atom colour.
        let back = Doc::parse(&o.cdxml(), "cdxml").unwrap();
        assert_eq!(back.atoms[2].color, Some(GREEN));
    }
    #[test]
    fn arrows_and_captions_take_colours_and_mixed_selection_shows_each() {
        let mut d = chain(2);
        d.arrows.push(crate::arrows::Shaft::new(vec2(0., 100.), vec2(80., 100.), Default::default()));
        let s = Selection {
            atoms: vec![0, 1],
            arrows: vec![0],
            ..Default::default()
        };
        apply_color(&mut d, &s, Some(RED));
        assert_eq!(d.arrows[0].5.color, Some(RED));
        assert!(d.svg(false).contains(r##"fill="#ff0000""##), "arrowhead is red");
        let back = Doc::parse(&d.cdxml(), "cdxml").unwrap();
        assert_eq!(back.arrows[0].5.color, Some(RED));
        d.atoms[0].color = Some(GREEN);
        let used = in_use(&d, &s);
        assert!(used.contains(&RED) && used.contains(&GREEN));
    }
    #[test]
    fn symbols_follow_their_atom_colour() {
        let mut d = chain(2);
        d.symbols.push(crate::symbols::Symbol {
            atom: 1,
            kind: crate::symbols::SymKind::CirclePlus,
            offset: vec2(10., -10.),
            n: 0,
            z: None,
            ink: Default::default(),
        });
        let plain = symbol_marks(&d).len();
        assert!(plain > 0);
        d.atoms[1].color = Some(RED);
        let m = symbol_marks(&d);
        assert_eq!(m.len(), plain);
        assert!(m.iter().all(|m| match m {
            Mark::Path(_, pen) => pen.rgb == RED,
            Mark::Dot(_, _, c) | Mark::Text(_, _, _, c) => *c == color32(RED),
            _ => false,
        }));
    }
    #[test]
    fn palette_keeps_twenty_and_other_adds_and_applies() {
        let mut d = Doc::default();
        for k in 0..25u8 {
            add_to_palette(&mut d, [k, k, k]);
        }
        assert_eq!(d.palette.len(), MAX_PALETTE);
        assert_eq!(d.palette[0], [5, 5, 5]);
        let mut e = Editor {
            doc: chain(2),
            ..Default::default()
        };
        e.selection.atoms = vec![0, 1];
        e.apply_custom_color([1, 2, 3]);
        assert_eq!(e.doc.palette, vec![[1, 2, 3]]);
        assert_eq!(e.doc.meta(0).color, Some([1, 2, 3]));
        // Old documents without colour fields still load.
        let old = r#"{"atoms":[{"p":[0,0],"e":"C","q":0}],"bonds":[],"notes":[],"arrows":[],"bond_meta":[{"pos":"Auto","front":false}]}"#;
        let d = Doc::parse(old, "bond").unwrap();
        assert!(d.atoms[0].color.is_none() && d.palette.is_empty() && d.ring_fills.is_empty());
    }
    #[test]
    fn by_element_is_static() {
        let mut d = chain(3);
        d.atoms[2].e = "N".into();
        let table = |e: &str| match e {
            "O" => Some(GREEN),
            "N" => Some([0, 0, 200]),
            _ => None,
        };
        apply_by_element(&mut d, &[0, 1, 2], &table);
        assert_eq!(d.atoms[2].color, Some([0, 0, 200]));
        assert_eq!(d.atoms[0].color, None);
        // Relabel N -> O: the label is not recoloured.
        d.set_label(2, "O");
        assert_eq!(d.atoms[2].e, "O");
        assert_eq!(d.atoms[2].color, Some([0, 0, 200]));
        // A new O drawn later is not coloured either.
        let k = d.add(vec2(0., 100.), "O");
        assert_eq!(d.atoms[k].color, None);
        assert_eq!(default_element_rgb("O"), Some([206, 52, 53]));
        assert_eq!(default_element_rgb("C"), None);
    }
    #[test]
    fn highlighted_benzene_has_six_halos_and_six_discs() {
        let mut d = Doc::default();
        d.ring(vec2(0., 0.), 6, true);
        let s = Selection {
            atoms: (0..6).collect(),
            ..Default::default()
        };
        assert_eq!(set_highlight(&mut d, &s, Some(HIGHLIGHTS[0])), 12);
        let u = underlay(&d);
        let w = halo_width(&d);
        let halos = u
            .iter()
            .filter(|m| matches!(m, Mark::Path(p, pen) if p.len() == 2 && pen.width == w))
            .count();
        let discs = u
            .iter()
            .filter(|m| matches!(m, Mark::Path(p, pen) if p.len() == 25 && pen.filled))
            .count();
        assert_eq!((halos, discs), (6, 6));
        // Drawn under everything: the halos come first in the marks.
        let marks = d.marks(false);
        assert!(matches!(&marks[0], Mark::Path(_, pen) if pen.width == w));
        assert_eq!(set_highlight(&mut d, &s, None), 12);
        assert!(underlay(&d).is_empty());
    }
    #[test]
    fn expand_label_keeps_the_highlight() {
        let mut d = Doc::default();
        let c = d.add(vec2(0., 0.), "C");
        let ph = d.add(vec2(48., 0.), "Ph");
        d.link(c, ph, 1);
        d.atoms[ph].highlight = Some(HIGHLIGHTS[3]);
        d.expand_label(ph).unwrap();
        let lit = d.atoms.iter().filter(|a| a.highlight.is_some()).count();
        assert_eq!(lit, 6);
        assert_eq!(d.atoms[c].highlight, None);
        let ring_bonds = (0..d.bonds.len()).filter(|&k| d.meta(k).highlight.is_some()).count();
        assert_eq!(ring_bonds, 6);
    }
    #[test]
    fn ring_fill_goes_when_the_ring_breaks() {
        let mut e = Editor::default();
        let ids = hexagon(&mut e.doc);
        e.selection.atoms = ids.clone();
        e.apply_ring_fill(Some(RING_FILLS[2]));
        assert_eq!(e.doc.ring_fills.len(), 1);
        let svg = e.doc.svg(false);
        assert!(svg.contains("<polygon"), "{svg}");
        // Survives a copy into a new document and a save.
        let crop = e.selection.crop(&e.doc);
        assert_eq!(crop.ring_fills.len(), 1);
        let json = serde_json::to_string(&e.doc).unwrap();
        assert_eq!(Doc::parse(&json, "bond").unwrap().ring_fills.len(), 1);
        // Erase one ring bond with the Erase tool.
        let mid = (e.doc.atoms[ids[0]].p + e.doc.atoms[ids[1]].p) * 0.5;
        let (d, _) = e.gesture(Tool::Erase, mid, mid, false);
        assert_eq!(d.bonds.len(), 5);
        e.change(d);
        assert!(e.doc.ring_fills.is_empty());
        assert!(underlay(&e.doc).is_empty());
    }
    #[test]
    fn ring_fill_follows_atom_removal_and_remove_command() {
        let mut d = chain(2);
        let ids = hexagon(&mut d);
        let s = Selection {
            atoms: ids.clone(),
            ..Default::default()
        };
        assert_eq!(set_ring_fill(&mut d, &s, Some(RED)), 1);
        // Removing an atom outside the ring renumbers the fill.
        d.remove(vec![0]);
        let mut got = d.ring_fills[0].atoms.clone();
        got.sort_unstable();
        assert_eq!(got, ids.iter().map(|i| i - 1).collect::<Vec<_>>());
        assert!(valid(&d, &d.ring_fills[0]));
        let s = Selection {
            atoms: ids.iter().map(|i| i - 1).collect(),
            ..Default::default()
        };
        assert_eq!(set_ring_fill(&mut d, &s, None), 1);
        assert!(d.ring_fills.is_empty());
    }
}
