//! Chemical warnings: red wavy boxes on the canvas, Check Structure,
//! Explain This Warning and the per-atom Display Warnings switch.
//!
//! Warnings are a screen overlay only. They are painted by the canvas hook
//! [`paint`] (contract C4) and never reach SVG, PNG, PDF or print output,
//! which are generated from `Doc::marks`.
use crate::{editor::Editor, layout::Grid, model::*};
use eframe::egui::*;
use emath::Vec2 as V;
use std::cell::RefCell;

/// What a warning is about.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Spot {
    Atom(usize),
    Bond(usize),
    /// A text caption (unbalanced parentheses, R4-3).
    Caption(usize),
}
#[derive(Clone, Debug, PartialEq)]
pub struct Warning {
    pub spot: Spot,
    /// Preference key (`crate::prefs::WARNINGS`).
    pub key: &'static str,
    pub text: String,
}
/// Red used for the wavy boxes.
pub const RED: Color32 = Color32::from_rgb(220, 32, 38);

/// Stereo checks are skipped on very large drawings to keep painting fast.
const STEREO_LIMIT: usize = 600;

/// All warnings for the drawing, in atom order, for the enabled categories.
pub fn check(d: &Doc) -> Vec<Warning> {
    let prefs = crate::prefs::get();
    let on = |k: &str| prefs.warning(k);
    let mut out = vec![];
    if d.atoms.is_empty() {
        // Captions are still checked (parentheses).
        extra_checks(d, &on, &mut out);
        return out;
    }
    let len = if d.bond_length() > 1. {
        d.bond_length()
    } else {
        L
    };
    let vals = d.valences();
    let degree = |i: usize| d.bonds.iter().filter(|b| b.0 == i || b.1 == i).count();
    // Valence, charge and label problems come from the analysis, which
    // expands nicknames and formula labels first.
    let mut seen = std::collections::BTreeSet::new();
    for (i, msg) in d.analyze().warnings {
        if i >= d.atoms.len() || !seen.insert((i, msg.clone())) {
            continue;
        }
        let a = &d.atoms[i];
        if msg.starts_with("Unrecognized label") {
            // The more specific parenthesis warning explains this label.
            if on("label") && !(on("parens") && label_parens(a)) {
                out.push(Warning {
                    spot: Spot::Atom(i),
                    key: "label",
                    text: format!(
                        "Unrecognized label \"{}\": it is not an element, nickname or formula, so it is treated as plain text.",
                        a.e
                    ),
                })
            }
        } else if msg.contains("exceeds simple valence") {
            let label = crate::labels::is_label(d, i);
            let mut neutral = a.clone();
            neutral.q = 0;
            let fine_neutral = !label
                && a.q != 0
                && neutral.has_target()
                && neutral.inferred(vals[i]) >= i32::from(a.fixed_h.unwrap_or(0));
            let (key, text) = if fine_neutral {
                (
                    "charge",
                    format!(
                        "A formal charge of {:+} does not fit {} with these bonds.",
                        a.q, a.e
                    ),
                )
            } else if label {
                ("valence", format!("Valence error in label {}: {msg}.", a.e))
            } else if msg.starts_with("Fixed H") {
                (
                    "valence",
                    format!(
                        "The fixed hydrogen count on {} exceeds its usual valence.",
                        a.e
                    ),
                )
            } else {
                let over = -d.hydrogens(i, vals[i]);
                (
                    "valence",
                    format!(
                        "{} has {} bond{} plus charge exceeding its usual valence by {over}.",
                        a.e,
                        vals[i],
                        if vals[i] == 1 { "" } else { "s" }
                    ),
                )
            };
            if on(key) {
                out.push(Warning {
                    spot: Spot::Atom(i),
                    key,
                    text,
                })
            }
        }
    }
    for (i, a) in d.atoms.iter().enumerate() {
        let flagged = out.iter().any(|w| w.spot == Spot::Atom(i));
        if on("charge") && !flagged && a.q.abs() >= 3 && a.has_target() {
            out.push(Warning {
                spot: Spot::Atom(i),
                key: "charge",
                text: format!("A formal charge of {:+} is unusual for {}.", a.q, a.e),
            })
        }
    }
    // Geometry: overlapping atoms and atoms lying on bonds they do not share.
    if on("overlap") {
        let grid = Grid::new(d.atoms.iter().map(|a| a.p).enumerate(), len);
        let nodes = crate::attach::nodes(d);
        for (i, a) in d.atoms.iter().enumerate() {
            if nodes[i] {
                continue;
            }
            if let Some(j) = grid
                .around(a.p)
                .filter(|&j| j < i && (d.atoms[j].p - a.p).length() < 0.2 * len)
                .min()
            {
                out.push(Warning {
                    spot: Spot::Atom(i),
                    key: "overlap",
                    text: format!(
                        "This atom overlaps atom {}; they look like one atom but are separate.",
                        j + 1
                    ),
                })
            }
        }
    }
    if on("near") && !d.bonds.is_empty() {
        let mut cells: std::collections::HashMap<(i32, i32), Vec<usize>> = Default::default();
        for (k, b) in d.bonds.iter().enumerate() {
            let (p, q) = (d.atoms[b.0].p, d.atoms[b.1].p);
            let lo = p.min(q) / len;
            let hi = p.max(q) / len;
            let (x0, y0, x1, y1) = (
                lo.x.floor() as i32,
                lo.y.floor() as i32,
                hi.x.floor() as i32,
                hi.y.floor() as i32,
            );
            if (x1 - x0 + 1) * (y1 - y0 + 1) > 256 {
                continue;
            }
            for x in x0..=x1 {
                for y in y0..=y1 {
                    cells.entry((x, y)).or_default().push(k)
                }
            }
        }
        for (i, a) in d.atoms.iter().enumerate() {
            let key = ((a.p.x / len).floor() as i32, (a.p.y / len).floor() as i32);
            let hit = cells.get(&key).into_iter().flatten().copied().find(|&k| {
                let b = &d.bonds[k];
                if b.0 == i || b.1 == i || crate::attach::touches(d, b) {
                    return false;
                }
                let (p, q) = (d.atoms[b.0].p, d.atoms[b.1].p);
                let t = (a.p - p).dot(q - p) / (q - p).length_sq().max(1e-6);
                (0.1..=0.9).contains(&t) && segment(a.p, p, q) < 0.2 * len
            });
            if hit.is_some() {
                out.push(Warning {
                    spot: Spot::Atom(i),
                    key: "near",
                    text: "This atom lies on a bond it is not connected to.".into(),
                })
            }
        }
    }
    if on("isolated") {
        for (k, b) in d.bonds.iter().enumerate() {
            let bare = |i: usize| {
                let a = &d.atoms[i];
                a.e == "C" && a.q == 0 && a.isotope == 0 && degree(i) == 1 && a.show_c != Some(true)
            };
            if b.2 == 1 && bare(b.0) && bare(b.1) {
                out.push(Warning {
                    spot: Spot::Bond(k),
                    key: "isolated",
                    text: "Isolated bond: an unlabeled lone line is read as ethane. Label it or join it to a structure.".into(),
                })
            }
        }
    }
    let wedges = d.bonds.iter().any(|b| matches!(b.2, 4 | 5 | 15 | 16));
    if d.atoms.len() <= STEREO_LIMIT && (wedges && on("stereo") || on("unspecified")) {
        let s = d.stereo();
        let centre = |i: usize| s.centres.iter().any(|c| c.0 == i);
        if on("stereo") {
            for (k, b) in d.bonds.iter().enumerate() {
                if !matches!(b.2, 4 | 5 | 15 | 16) {
                    continue;
                }
                let text = if !centre(b.0) {
                    "The stereo bond starts at an atom that is not a stereocenter, so it does not define a configuration."
                } else if centre(b.1) && d.bonds.iter().any(|x| x.0 == b.1 && matches!(x.2, 4 | 5 | 15 | 16))
                {
                    "The stereo bond joins two stereocenters; it is ambiguous which one it describes."
                } else {
                    continue;
                };
                out.push(Warning {
                    spot: Spot::Bond(k),
                    key: "stereo",
                    text: text.into(),
                })
            }
        }
        if on("unspecified") {
            for &(i, rs) in &s.centres {
                if rs.is_none() {
                    out.push(Warning {
                        spot: Spot::Atom(i),
                        key: "unspecified",
                        text: "Unspecified stereocenter: add a wedged or hashed bond to define its configuration.".into(),
                    })
                }
            }
        }
    }
    if on("stereo") && d.atoms.len() <= STEREO_LIMIT {
        for (i, text) in crate::enhanced::warnings(d) {
            out.push(Warning {
                spot: Spot::Atom(i),
                key: "stereo",
                text,
            })
        }
    }
    extra_checks(d, &on, &mut out);
    out
}

/// Atoms that can accept a hydrogen bond.
fn acceptor(a: &Atom) -> bool {
    let el = |s: &str| matches!(s, "N" | "O" | "F" | "S" | "Se" | "Cl" | "Br" | "I" | "P");
    if a.q < 0 || el(&a.e) {
        return true;
    }
    // A label such as OMe or NH2 accepts through its first element.
    let two: String = a.e.chars().take(2).collect();
    let one: String = a.e.chars().take(1).collect();
    crate::labels::custom(&a.e) && if element(&two).is_some() { el(&two) } else { el(&one) }
}
/// True when the parentheses of `s` do not pair up.
pub fn unbalanced(s: &str) -> bool {
    let mut depth = 0i32;
    for c in s.chars() {
        match c {
            '(' => depth += 1,
            ')' => {
                depth -= 1;
                if depth < 0 {
                    return true;
                }
            }
            _ => {}
        }
    }
    depth != 0
}
/// An interpreted atom label whose parentheses do not pair up.
fn label_parens(a: &Atom) -> bool {
    !crate::textfmt::plain(a) && unbalanced(&a.e)
}

/// The round-4 categories: hydrogen bonds, linear geometry, parentheses and
/// isotopes.
fn extra_checks(d: &Doc, on: &dyn Fn(&str) -> bool, out: &mut Vec<Warning>) {
    if on("hbond") {
        for (k, b) in d.bonds.iter().enumerate().filter(|(_, b)| b.2 == 17) {
            let (from, to) = (&d.atoms[b.0], &d.atoms[b.1]);
            let text = if from.e != "H" {
                "A hydrogen bond should start at an explicit hydrogen atom (H) of the donor."
            } else if !acceptor(to) {
                "A hydrogen bond should end at an acceptor atom with a lone pair, such as N, O, F or S."
            } else {
                continue;
            };
            out.push(Warning {
                spot: Spot::Bond(k),
                key: "hbond",
                text: text.into(),
            })
        }
    }
    if on("linear") {
        let nodes = crate::attach::nodes(d);
        let mut at: Vec<Vec<usize>> = vec![vec![]; d.atoms.len()];
        for (k, b) in d.bonds.iter().enumerate() {
            at[b.0].push(k);
            at[b.1].push(k);
        }
        for (i, ks) in at.iter().enumerate() {
            if ks.len() != 2 || nodes[i] {
                continue;
            }
            let kinds = [d.bonds[ks[0]].2, d.bonds[ks[1]].2];
            let triple = kinds.contains(&3);
            let cumulated = kinds.iter().all(|k| matches!(k, 2 | 11 | 18));
            if !triple && !cumulated {
                continue;
            }
            let other = |k: usize| {
                let b = &d.bonds[k];
                d.atoms[b.0 + b.1 - i].p - d.atoms[i].p
            };
            let (u, v) = (other(ks[0]), other(ks[1]));
            if u.length() < 1e-3 || v.length() < 1e-3 {
                continue;
            }
            let angle = u.normalized().dot(v.normalized()).clamp(-1., 1.).acos().to_degrees();
            if angle < 170. {
                out.push(Warning {
                    spot: Spot::Atom(i),
                    key: "linear",
                    text: format!(
                        "This atom has {}, so its two bonds should form a straight line (180°); they meet at {angle:.0}°.",
                        if triple { "a triple bond" } else { "two double bonds" }
                    ),
                })
            }
        }
    }
    if on("parens") {
        for (i, a) in d.atoms.iter().enumerate() {
            if label_parens(a) {
                out.push(Warning {
                    spot: Spot::Atom(i),
                    key: "parens",
                    text: format!("The parentheses in label \"{}\" are not balanced.", a.e),
                })
            }
        }
        for (k, n) in d.notes.iter().enumerate() {
            if n.2.interpret && unbalanced(&n.1) {
                out.push(Warning {
                    spot: Spot::Caption(k),
                    key: "parens",
                    text: "The parentheses in this chemically interpreted caption are not balanced.".into(),
                })
            }
        }
    }
    if on("isotope") {
        for (i, a) in d.atoms.iter().enumerate() {
            if a.isotope != 0
                && element(&a.e).is_some()
                && crate::isotopes::isotope_mass(&a.e, a.isotope).is_none()
            {
                out.push(Warning {
                    spot: Spot::Atom(i),
                    key: "isotope",
                    text: format!(
                        "{}{} is not a known isotope of {}; formula and mass cannot use it.",
                        a.isotope, a.e, a.e
                    ),
                })
            }
        }
    }
}

/// True when the warning's object has Display Warnings switched off.
fn hidden(d: &Doc, w: &Warning) -> bool {
    match w.spot {
        Spot::Atom(i) => d.atoms.get(i).is_none_or(|a| a.warn_off),
        Spot::Bond(k) => d
            .bonds
            .get(k)
            .is_none_or(|b| d.atoms[b.0].warn_off || d.atoms[b.1].warn_off),
        Spot::Caption(k) => k >= d.notes.len(),
    }
}

/// World-space box drawn around the warning's object.
pub fn spot_rect(d: &Doc, spot: Spot) -> Rect {
    let size = d.style.label;
    match spot {
        Spot::Atom(i) => {
            let a = &d.atoms[i];
            let half = if a.e != "C" || a.q != 0 || a.isotope != 0 {
                let h = d.hydrogens(i, d.valences()[i]).clamp(0, 9) as usize;
                let chars = a.e.chars().count() + usize::from(h > 0) + usize::from(h > 1);
                vec2(0.32 * size * chars as f32 + 4., 0.55 * size + 2.)
            } else {
                V::splat(0.45 * size)
            };
            Rect::from_center_size(a.p.to_pos2(), half * 2.)
        }
        Spot::Bond(k) => {
            let b = &d.bonds[k];
            Rect::from_two_pos(d.atoms[b.0].p.to_pos2(), d.atoms[b.1].p.to_pos2()).expand(6.)
        }
        Spot::Caption(k) => d.notes[k].layout(d.style).0.expand(2.),
    }
}

/// A closed wavy outline of `r` (screen space).
pub fn wavy(r: Rect, amplitude: f32, wavelength: f32) -> Vec<Pos2> {
    let corners = [
        r.left_top(),
        r.right_top(),
        r.right_bottom(),
        r.left_bottom(),
    ];
    let perimeter = 2. * (r.width() + r.height());
    let steps = ((perimeter / (wavelength / 6.)).ceil() as usize).clamp(24, 4000);
    let mut out = Vec::with_capacity(steps + 1);
    for k in 0..=steps {
        let s = perimeter * k as f32 / steps as f32;
        let mut rest = s;
        let mut point = corners[0];
        let mut normal = vec2(0., -1.);
        for e in 0..4 {
            let (a, b) = (corners[e], corners[(e + 1) % 4]);
            let l = (b - a).length();
            if rest <= l || e == 3 {
                let dir = (b - a) / l.max(1e-6);
                point = a + dir * rest.min(l);
                normal = vec2(dir.y, -dir.x);
                break;
            }
            rest -= l
        }
        let wave = (s / wavelength * std::f32::consts::TAU).sin() * amplitude;
        out.push(point + normal * wave)
    }
    out
}

/// Canvas shapes for the visible warnings: one closed wavy box each.
pub fn screen_shapes(d: &Doc, list: &[Warning], o: Pos2, z: f32) -> Vec<Shape> {
    let mut done: Vec<Spot> = vec![];
    let mut shapes = vec![];
    for w in list {
        if hidden(d, w) || done.contains(&w.spot) {
            continue;
        }
        done.push(w.spot);
        let r = spot_rect(d, w.spot);
        let r = Rect::from_min_max(o + r.min.to_vec2() * z, o + r.max.to_vec2() * z).expand(2.);
        shapes.push(Shape::line(wavy(r, 1.3, 6.), Stroke::new(1.1, RED)))
    }
    shapes
}

/// Per-tab warning state, kept in `Editor::warn`.
#[derive(Default)]
pub struct WarnState {
    cache: RefCell<Option<(Doc, std::rc::Rc<Vec<Warning>>)>>,
    pub session: Option<Session>,
    pub explain: Option<String>,
}
/// A running Check Structure.
#[derive(Clone, Debug, PartialEq)]
pub struct Session {
    pub items: Vec<Warning>,
    pub index: usize,
    pub ignored: Vec<&'static str>,
}
impl WarnState {
    /// Warnings for `d`, recomputed only when the drawing changes.
    pub fn list(&self, d: &Doc) -> std::rc::Rc<Vec<Warning>> {
        let mut cache = self.cache.borrow_mut();
        if let Some((doc, list)) = cache.as_ref() {
            if doc == d {
                return list.clone();
            }
        }
        let list = std::rc::Rc::new(check(d));
        *cache = Some((d.clone(), list.clone()));
        list
    }
}

/// Canvas hook (C4): paints the wavy boxes when View > Show Chemical
/// Warnings is on.
pub fn paint(e: &Editor, d: &Doc, painter: &Painter, o: Pos2, z: f32) {
    // Preference overlays: 35 mm slide guides, map numbers (R4-3).
    crate::objsettings::paint(e, d, painter, o, z);
    if !crate::prefs::lookup(|p| p.show_warnings) {
        return;
    }
    let list = e.warn.list(d);
    painter.extend(screen_shapes(d, &list, o, z));
}

fn touches(d: &Doc, spot: Spot, scope: &crate::selection::Selection) -> bool {
    let atoms = &scope.atoms;
    (atoms.is_empty() && scope.notes.is_empty())
        || match spot {
            Spot::Atom(i) => atoms.contains(&i),
            Spot::Bond(k) => atoms.contains(&d.bonds[k].0) || atoms.contains(&d.bonds[k].1),
            Spot::Caption(k) => scope.notes.contains(&k),
        }
}

impl Editor {
    /// Structure > Check Structure: steps through the problems in the
    /// selection (or the whole drawing). Returns the number found.
    pub fn check_structure(&mut self) -> usize {
        let scope = self.selection.clone();
        let items: Vec<Warning> = check(&self.doc)
            .into_iter()
            .filter(|w| touches(&self.doc, w.spot, &scope))
            .collect();
        let n = items.len();
        if n == 0 {
            self.warn.session = None;
            self.status = "Check Structure: no problems found".into();
        } else {
            self.warn.session = Some(Session {
                items,
                index: 0,
                ignored: vec![],
            });
            self.check_focus()
        }
        n
    }
    fn check_focus(&mut self) {
        let Some(s) = &self.warn.session else { return };
        let Some(w) = s.items.get(s.index) else { return };
        // The drawing may have been edited while the (non-modal) window was
        // open: a problem whose atom or bond is gone has nothing to show.
        let atoms = match w.spot {
            Spot::Atom(i) if i < self.doc.atoms.len() => vec![i],
            Spot::Bond(k) if k < self.doc.bonds.len() => {
                vec![self.doc.bonds[k].0, self.doc.bonds[k].1]
            }
            Spot::Caption(k) if k < self.doc.notes.len() => {
                self.selection = Default::default();
                self.selection.notes = vec![k];
                self.pan = -self.doc.notes[k].0;
                self.status = format!("Problem {} of {}: {}", s.index + 1, s.items.len(), w.text);
                return;
            }
            _ => return,
        };
        let center =
            atoms.iter().fold(V::ZERO, |a, &i| a + self.doc.atoms[i].p) / atoms.len() as f32;
        self.selection = Default::default();
        self.selection.atoms = atoms;
        self.pan = -center;
        self.status = format!("Problem {} of {}: {}", s.index + 1, s.items.len(), w.text);
    }
    /// Ignore: go to the next problem.
    pub fn check_ignore(&mut self) {
        let Some(s) = &mut self.warn.session else {
            return;
        };
        let (atoms, bonds, notes) = (self.doc.atoms.len(), self.doc.bonds.len(), self.doc.notes.len());
        let gone = |w: &Warning| match w.spot {
            Spot::Atom(i) => i >= atoms,
            Spot::Bond(k) => k >= bonds,
            Spot::Caption(k) => k >= notes,
        };
        s.index += 1;
        while s.index < s.items.len()
            && (s.ignored.contains(&s.items[s.index].key) || gone(&s.items[s.index]))
        {
            s.index += 1
        }
        if s.index >= s.items.len() {
            self.warn.session = None;
            self.status = "Check Structure finished".into();
        } else {
            self.check_focus()
        }
    }
    /// Ignore All: skip every remaining problem of this kind.
    pub fn check_ignore_all(&mut self) {
        let Some(s) = &mut self.warn.session else {
            return;
        };
        let key = s.items[s.index].key;
        s.ignored.push(key);
        self.check_ignore()
    }
    pub fn check_stop(&mut self) {
        if self.warn.session.take().is_some() {
            self.status = "Check Structure stopped".into()
        }
    }
    /// Reasons for the warnings on an atom or bond.
    pub fn explain(&self, spot: Spot) -> Option<String> {
        let list = self.warn.list(&self.doc);
        let bonds_of = |i: usize| -> Vec<usize> {
            (0..self.doc.bonds.len())
                .filter(|&k| self.doc.bonds[k].0 == i || self.doc.bonds[k].1 == i)
                .collect()
        };
        let texts: Vec<&str> = list
            .iter()
            .filter(|w| match (spot, w.spot) {
                (a, b) if a == b => true,
                (Spot::Atom(i), Spot::Bond(k)) => bonds_of(i).contains(&k) && w.key == "isolated",
                (Spot::Bond(k), Spot::Atom(i)) => {
                    let b = &self.doc.bonds[k];
                    b.0 == i || b.1 == i
                }
                _ => false,
            })
            .map(|w| w.text.as_str())
            .collect();
        (!texts.is_empty()).then(|| texts.join("\n"))
    }
    /// Display Warnings on/off for atoms (a bond uses its two atoms).
    pub fn toggle_display_warnings(&mut self, atoms: &[usize]) {
        let Some(&first) = atoms.first() else { return };
        let off = !self.doc.atoms[first].warn_off;
        let mut d = self.doc.clone();
        for &i in atoms {
            d.atoms[i].warn_off = off
        }
        self.cmds.action = Some("Display Warnings".into());
        self.change(d)
    }
    /// "Check structure on copy" preference: runs Check Structure on what
    /// was copied.
    pub fn check_after_copy(&mut self) {
        if crate::prefs::get().check_on_copy && !self.doc.atoms.is_empty() {
            let keep = self.selection.clone();
            if self.check_structure() == 0 {
                self.selection = keep;
                self.status = "Copied; Check Structure found no problems".into()
            }
        }
    }
    /// Context-menu entries for an atom or bond (Display Warnings, Explain
    /// This Warning).
    pub fn warning_menu(&mut self, ui: &mut Ui, spot: Spot) {
        let atoms = match spot {
            Spot::Atom(i) => vec![i],
            Spot::Bond(k) => vec![self.doc.bonds[k].0, self.doc.bonds[k].1],
            Spot::Caption(_) => vec![],
        };
        let shown = !atoms.iter().all(|&i| self.doc.atoms[i].warn_off);
        if !atoms.is_empty()
            && ui
            .button(format!(
                "{} Display Warnings",
                if shown { "✔" } else { "   " }
            ))
            .clicked()
        {
            self.toggle_display_warnings(&atoms);
            ui.close_menu()
        }
        let reason = self.explain(spot);
        if ui
            .add_enabled(reason.is_some(), Button::new("Explain This Warning"))
            .clicked()
        {
            self.warn.explain = reason;
            ui.close_menu()
        }
    }
    /// Check Structure and Explain This Warning windows.
    pub fn warnings_ui(&mut self, ctx: &Context) {
        if let Some(text) = self.warn.explain.clone() {
            let mut open = true;
            Window::new("Warning")
                .collapsible(false)
                .resizable(false)
                .open(&mut open)
                .show(ctx, |ui| {
                    ui.set_max_width(340.);
                    for line in text.lines() {
                        ui.label(RichText::new(line).color(RED));
                    }
                    if ui.button("OK").clicked() {
                        self.warn.explain = None
                    }
                });
            if !open {
                self.warn.explain = None
            }
        }
        let Some(s) = self.warn.session.clone() else {
            return;
        };
        let Some(w) = s.items.get(s.index) else {
            self.warn.session = None;
            return;
        };
        let mut open = true;
        Window::new("Check Structure")
            .collapsible(false)
            .resizable(false)
            .open(&mut open)
            .show(ctx, |ui| {
                ui.set_max_width(360.);
                ui.label(format!("Problem {} of {}", s.index + 1, s.items.len()));
                ui.label(RichText::new(&w.text).color(RED));
                ui.horizontal(|ui| {
                    if ui.button("Ignore").clicked() {
                        self.check_ignore()
                    }
                    if ui
                        .button("Ignore All")
                        .on_hover_text("Skip this kind of problem")
                        .clicked()
                    {
                        self.check_ignore_all()
                    }
                    if ui.button("Stop").clicked() {
                        self.check_stop()
                    }
                });
            });
        if !open {
            self.check_stop()
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use emath::vec2;

    fn pentavalent() -> Doc {
        let mut d = Doc::default();
        let c = d.add(V::ZERO, "C");
        for k in 0..5 {
            let j = d.add(V::angled(k as f32 * 1.2566) * L, "C");
            d.link(c, j, 1);
        }
        d
    }

    #[test]
    fn pentavalent_carbon_is_boxed_on_screen_only() {
        let d = pentavalent();
        let list = check(&d);
        assert_eq!(list.len(), 1, "{list:?}");
        assert_eq!(list[0].spot, Spot::Atom(0));
        assert_eq!(list[0].key, "valence");
        let e = Editor {
            doc: d.clone(),
            ..Default::default()
        };
        let shapes = screen_shapes(&d, &e.warn.list(&d), pos2(100., 100.), 1.);
        assert_eq!(shapes.len(), 1);
        // Exports carry no warning mark.
        let svg = d.svg(false);
        let red = format!("#{:02x}{:02x}{:02x}", RED.r(), RED.g(), RED.b());
        assert!(!svg.contains(&red));
        assert!(!d.svg(true).contains(&red));
    }

    #[test]
    fn categories() {
        // Charge: N with +3 and three bonds.
        let mut d = Doc::from_smiles("CN(C)C").unwrap();
        d.atoms[1].q = 3;
        assert!(check(&d)
            .iter()
            .any(|w| w.key == "charge" && w.spot == Spot::Atom(1)));
        // Unrecognized label.
        let mut d = Doc::from_smiles("CC").unwrap();
        d.atoms[1].e = "Xyz9".into();
        assert!(check(&d).iter().any(|w| w.key == "label"));
        // Isolated bond.
        let d = Doc::from_smiles("CC").unwrap();
        assert!(check(&d)
            .iter()
            .any(|w| w.key == "isolated" && w.spot == Spot::Bond(0)));
        // Atom lying on a bond, and overlapping atoms.
        let mut d = Doc::from_smiles("CCC").unwrap();
        let mid = (d.atoms[0].p + d.atoms[1].p) * 0.5;
        d.add(mid + vec2(0., 2.), "O");
        d.add(d.atoms[2].p + vec2(1., 1.), "N");
        let list = check(&d);
        assert!(
            list.iter()
                .any(|w| w.key == "near" && w.spot == Spot::Atom(3)),
            "{list:?}"
        );
        assert!(list
            .iter()
            .any(|w| w.key == "overlap" && w.spot == Spot::Atom(4)));
        // Wedge on a non-stereocenter.
        let mut d = Doc::from_smiles("CCC").unwrap();
        d.bonds[0] = Bond(1, 0, 4);
        assert!(check(&d).iter().any(|w| w.key == "stereo"));
        // A clean molecule has none (unspecified stereo is off by default).
        let d = Doc::from_smiles("CC(O)CC").unwrap();
        assert!(check(&d).is_empty(), "{:?}", check(&d));
    }

    #[test]
    fn check_structure_session() {
        let mut d = pentavalent();
        let extra = d.add(vec2(400., 0.), "C");
        let other = d.add(vec2(448., 0.), "C");
        d.link(extra, other, 1);
        let mut e = Editor {
            doc: d,
            ..Default::default()
        };
        assert_eq!(e.check_structure(), 2);
        assert_eq!(e.selection.atoms, vec![0]);
        e.check_ignore();
        assert_eq!(e.warn.session.as_ref().unwrap().index, 1);
        e.check_ignore();
        assert!(e.warn.session.is_none());
        // Ignore All skips the rest of a kind; Stop closes.
        e.selection = Default::default();
        e.check_structure();
        e.check_ignore_all();
        assert!(e
            .warn
            .session
            .as_ref()
            .is_some_and(|s| s.items[s.index].key == "isolated"));
        e.check_stop();
        assert!(e.warn.session.is_none());
        // Scope is the selection.
        e.selection = Default::default();
        e.selection.atoms = vec![extra, other];
        assert_eq!(e.check_structure(), 1);
    }

    #[test]
    fn explain_and_display_toggle() {
        let mut e = Editor {
            doc: pentavalent(),
            ..Default::default()
        };
        let why = e.explain(Spot::Atom(0)).unwrap();
        assert!(why.contains("valence"), "{why}");
        assert!(e.explain(Spot::Atom(1)).is_none());
        e.toggle_display_warnings(&[0]);
        assert!(e.doc.atoms[0].warn_off);
        let list = e.warn.list(&e.doc);
        assert_eq!(list.len(), 1);
        assert!(screen_shapes(&e.doc, &list, Pos2::ZERO, 1.).is_empty());
        e.history(true);
        assert!(!e.doc.atoms[0].warn_off);
        assert!(wavy(Rect::from_min_size(Pos2::ZERO, vec2(20., 10.)), 1., 5.).len() > 24);
    }

    #[test]
    fn check_session_survives_edits_while_open() {
        // The Check Structure window is not modal: the drawing can change
        // under it, and Ignore must not index removed atoms or bonds.
        let mut d = Doc::from_smiles("CC(C)(C)(C)C.CC(C)(C)(C)C").unwrap();
        d.atoms[0].q = 5;
        let mut e = Editor {
            doc: d,
            ..Default::default()
        };
        assert!(e.check_structure() >= 2);
        e.selection = crate::selection::Selection::all(&e.doc);
        e.delete();
        e.check_ignore();
        e.check_ignore_all();
        assert!(e.warn.session.is_none());
        assert!(e.selection.atoms.iter().all(|&i| i < e.doc.atoms.len()));
    }
}
