//! Tool palette with flyouts (WP-D).
//!
//! Twenty-three primary buttons, each standing for a group of related tools. A
//! button shows the group's last-used variant (persisted in `prefs.json`).
//! Press and hold a button for 300 ms, or click its corner triangle, to open
//! the group's flyout (R5-1: tooltips and the status bar give each tool's
//! gesture help from `toolhelp`); a flyout can be torn off into a floating window.
//! Alt+click on the selection button swaps it between Marquee and Lasso,
//! and the swap persists until the next Alt+click.
use crate::{
    arrows,
    editor::{Editor, Tool, Tool::*},
    figures::{self, FigureKind as F},
    model::Doc,
    render::{BLUE, INK},
    symbols,
};
use eframe::egui::*;
use std::collections::{BTreeMap, BTreeSet};

/// One variant inside a group.
#[derive(Clone, Copy, PartialEq)]
pub enum Choice {
    Tool(Tool),
    /// The arrow tool with an arrow style.
    Arrow(arrows::Kind),
    /// Opens the template library.
    Library,
}
pub struct Group {
    /// Key in `Prefs::palette`.
    pub id: &'static str,
    pub name: &'static str,
    pub choices: Vec<Choice>,
}
/// Hold time before a flyout opens.
pub const HOLD_SECONDS: f64 = 0.3;
/// Size of a primary palette button.
pub const BUTTON: Vec2 = vec2(48., 42.);
/// Caption font size (shrunk to fit long names, never below `MIN_CAPTION`).
pub const CAPTION: f32 = 10.5;
pub const MIN_CAPTION: f32 = 8.5;
/// Side of the flyout corner triangle; its click target is `CORNER` wide.
pub const TRIANGLE: f32 = 9.;
pub const CORNER: f32 = 15.;

/// The corner of button `r` that opens its flyout on a click.
pub fn corner_rect(r: Rect) -> Rect {
    Rect::from_min_max(r.right_bottom() - Vec2::splat(CORNER), r.right_bottom())
}
/// Font size for a caption of `width_at_one` points per font point in a
/// button `room` wide.
pub fn caption_size(width_at_one: f32, room: f32) -> f32 {
    (room / width_at_one.max(1e-3)).clamp(MIN_CAPTION, CAPTION)
}
/// A button caption, as large as fits.
fn caption(p: &Painter, r: Rect, at: Pos2, text: &str, color: Color32) {
    let room = r.width() - 4.;
    let w = p.layout_no_wrap(text.into(), FontId::proportional(10.), color).size().x / 10.;
    let size = caption_size(w, room);
    let galley = p.layout_no_wrap(text.into(), FontId::proportional(size), color);
    let at = at - galley.size() * 0.5;
    // Still too long at the smallest size: clip to the button.
    p.with_clip_rect(r).galley(at, galley, color);
}

fn tools(list: &[Tool]) -> Vec<Choice> {
    list.iter().map(|&t| Choice::Tool(t)).collect()
}
fn shapes(list: &[F]) -> Vec<Choice> {
    list.iter().map(|&k| Choice::Tool(Figure(k))).collect()
}
pub fn groups() -> Vec<Group> {
    let g = |id, name, choices| Group { id, name, choices };
    let mut symbols: Vec<Choice> = symbols::SymKind::ALL.iter().map(|&k| Choice::Tool(Symbol(k))).collect();
    symbols.extend(tools(&[Charge(1), Charge(-1), LonePair]));
    // Drawing elements end with the Pen tools (WP-C Draw / Edit Curve).
    let mut drawing = shapes(&[
        F::Line,
        F::Rectangle,
        F::Rounded,
        F::Ellipse,
        F::Polygon,
        F::WavyLine,
        F::BoldLine,
        F::Arc90,
        F::Arc120,
        F::Arc180,
        F::Arc270,
        F::Dagger,
        F::DoubleDagger,
    ]);
    drawing.extend(tools(&[Pen(false), Pen(true)]));
    vec![
        g("select", "Selection", tools(&[Select, Lasso, Perspective])),
        g("erase", "Eraser", tools(&[Erase])),
        g("pan", "Pan", tools(&[Pan])),
        g("text", "Text", tools(&[Text])),
        g("solid", "Solid bond", tools(&[Draw(1)])),
        g(
            "multiple",
            "Multiple bonds",
            // Query bonds Any, S/D, S/A, D/A (R4-5).
            tools(&[
                Draw(2), Draw(3), Draw(10), Draw(11), Draw(12), Draw(13), Draw(14), Draw(18),
                Draw(32), Draw(36), Draw(40), Draw(44),
            ]),
        ),
        g("dashed", "Dashed bonds", tools(&[Draw(6), Draw(17)])),
        g("wedge", "Wedged bonds", tools(&[Draw(4), Draw(5), Draw(15), Draw(16)])),
        g("hashed", "Hashed bond", tools(&[Draw(9)])),
        g("bold", "Bold bond", tools(&[Draw(8)])),
        g("wavy", "Wavy bond", tools(&[Draw(7)])),
        g("chain", "Chains", tools(&[Chain, Snake])),
        g(
            "ring",
            "Rings",
            tools(&[
                Ring(6, true),
                Ring(6, false),
                Ring(5, false),
                Ring(3, false),
                Ring(4, false),
                Ring(7, false),
                Ring(8, false),
                Cyclopentadiene,
                Chair(1),
                Chair(2),
            ]),
        ),
        g("arrow", "Arrows", arrows::Kind::ALL.iter().map(|&k| Choice::Arrow(k)).collect()),
        g(
            "bracket",
            "Brackets",
            shapes(&[F::Brackets, F::Parentheses, F::Braces, F::Bracket, F::Paren, F::Brace]),
        ),
        g("symbol", "Chemical symbols", symbols),
        g(
            "orbital",
            "Orbitals",
            shapes(&[
                F::POrbital,
                F::DOrbital,
                F::Dxy,
                F::Hybrid,
                F::Hybrid2,
                F::SOrbital,
                F::Sigma,
                F::SpLobe,
                F::Dz2,
                F::Dz2Ring,
            ]),
        ),
        g("drawing", "Drawing elements", drawing),
        g("template", "Templates", vec![Choice::Library]),
        // Mass Fragmentation, Synthesis and Retrosynthesis cuts (R4-2).
        g("fragment", "Fragmentation", tools(&[MassFrag, SynthCut(false), SynthCut(true)])),
        // Query Tools flyout (R4-5); the reaction map lives only here (R5-1).
        g("query", "Query tools", {
            let mut v: Vec<Choice> =
                crate::enhanced::QueryTool::ALL.iter().map(|&t| Choice::Tool(Query(t))).collect();
            v.push(Choice::Tool(AtomMap));
            v
        }),
        // Peak assignment for spectra (R6-6) beside the other analytical
        // objects.
        g("tlc", "Chromatography", tools(&[Tlc, Gel, PeakAssign, Integrate, Baseline])),
        // BioDraw shapes (R6-5).
        g("bio", "Bio shapes", {
            let mut v = tools(&crate::bioshapes::BioKind::PALETTE.map(Bio));
            // Plasmid maps (R7-6).
            v.push(Choice::Tool(Plasmid));
            // Biopolymer residues (R12-H2).
            v.push(Choice::Tool(Monomer));
            v
        }),
        // The Table tool has its own button (R5-1).
        g("table", "Table", tools(&[Table])),
    ]
}
/// Index of the variant a group button shows.
pub fn shown_index(map: &BTreeMap<String, usize>, g: &Group) -> usize {
    map.get(g.id).copied().unwrap_or(0).min(g.choices.len().saturating_sub(1))
}
pub fn shown(map: &BTreeMap<String, usize>, g: &Group) -> Choice {
    g.choices[shown_index(map, g)]
}
impl Choice {
    pub fn name(self) -> &'static str {
        match self {
            Choice::Tool(t) => t.name(),
            Choice::Arrow(k) => k.name(),
            Choice::Library => "Template library",
        }
    }
    fn short(self) -> &'static str {
        match self {
            Choice::Tool(Select) => "Marquee",
            Choice::Tool(t) => crate::rings::short_name(t),
            Choice::Arrow(k) => k.name(),
            Choice::Library => "Templates",
        }
    }
    fn hint(self) -> &'static str {
        match self {
            Choice::Tool(t) => t.hint(),
            Choice::Arrow(arrows::Kind::Forward) => Arrow.hint(),
            _ => "",
        }
    }
}
impl Editor {
    /// True when the editor's current tool is this variant.
    pub fn is_choice(&self, c: Choice) -> bool {
        match c {
            Choice::Tool(t) => self.tool == t,
            Choice::Arrow(k) => self.tool == Arrow && self.arrow_kind == k,
            Choice::Library => self.tool == Template,
        }
    }
    pub fn apply_choice(&mut self, c: Choice) {
        self.start = None;
        match c {
            Choice::Tool(t) => {
                self.tool = t;
                self.selection = Default::default()
            }
            Choice::Arrow(k) => {
                self.tool = Arrow;
                self.arrow_kind = k;
                self.selection = Default::default()
            }
            Choice::Library => {
                self.library.open = true;
                self.library.reload()
            }
        }
    }
    /// Chooses variant `ci` of group `gi` and remembers it.
    pub fn palette_pick(&mut self, map: &mut BTreeMap<String, usize>, gi: usize, ci: usize) {
        let gs = groups();
        let Some(g) = gs.get(gi) else { return };
        let ci = ci.min(g.choices.len() - 1);
        map.insert(g.id.into(), ci);
        self.apply_choice(g.choices[ci])
    }
    /// A plain click on a group button: its shown variant.
    pub fn palette_click(&mut self, map: &mut BTreeMap<String, usize>, gi: usize) {
        let gs = groups();
        let ci = shown_index(map, &gs[gi]);
        self.palette_pick(map, gi, ci)
    }
    /// Alt+click: the selection button swaps Marquee and Lasso until the next
    /// Alt+click; other buttons treat it as a plain click.
    pub fn palette_alt_click(&mut self, map: &mut BTreeMap<String, usize>, gi: usize) {
        let gs = groups();
        if gs[gi].id == "select" {
            let ci = 1 - shown_index(map, &gs[gi]);
            self.palette_pick(map, gi, ci)
        } else {
            self.palette_click(map, gi)
        }
    }
}

/// Paints a variant icon centred at `o`.
fn paint_choice(p: &Painter, o: Pos2, c: Choice, active: bool) {
    let color = if active { BLUE } else { INK };
    let k = 0.66f32;
    let t = match c {
        Choice::Arrow(kind) => {
            let s = arrows::Shaft::new(vec2(-26., 0.), vec2(26., 0.), kind);
            for m in s.marks() {
                m.draw(p, o, 0.42, active)
            }
            return;
        }
        Choice::Library => {
            let mut d = Doc::default();
            d.ring(Vec2::ZERO, 6, true);
            for m in d.marks(false) {
                m.draw(p, o, 0.22, active)
            }
            p.rect_stroke(
                Rect::from_center_size(o, vec2(30., 24.)),
                2.,
                Stroke::new(1., color),
                StrokeKind::Inside,
            );
            return;
        }
        Choice::Tool(t) => t,
    };
    match t {
        Bio(kind) => {
            if let Some(f) = crate::bioshapes::icon(kind, active) {
                for m in f.marks() {
                    m.draw(p, o, k, active)
                }
            }
        }
        Figure(kind) => {
            let mut pen = figures::Pen::default();
            if active {
                pen.rgb = [26, 95, 205]
            }
            let end = if kind.linear() {
                vec2(34., -18.)
            } else {
                vec2(32., 19.)
            };
            for m in figures::Figure::new(kind, -end * 0.5, end * 0.5, pen).marks() {
                m.draw(p, o, k, active)
            }
        }
        Lasso => {
            let pts = (0..=32)
                .map(|i| {
                    let t = i as f32 * std::f32::consts::TAU / 32.;
                    o + vec2(9. * t.cos(), 5.5 * t.sin())
                })
                .collect::<Vec<_>>();
            p.extend(Shape::dashed_line(&pts, Stroke::new(1.4, color), 3., 2.));
        }
        Select => {
            p.extend(Shape::dashed_line(
                &[
                    o + vec2(-10., -7.),
                    o + vec2(10., -7.),
                    o + vec2(10., 7.),
                    o + vec2(-10., 7.),
                    o + vec2(-10., -7.),
                ],
                Stroke::new(1.3, color),
                3.,
                2.,
            ));
        }
        Ring(n, ar) => {
            let mut d = Doc::default();
            d.ring(Vec2::ZERO, n, ar);
            let scale = 0.28 * (std::f32::consts::PI / n as f32).sin();
            for m in d.marks(false) {
                m.draw(p, o, scale, active);
            }
            let pts = (0..n)
                .map(|i| {
                    o + Vec2::angled(
                        i as f32 * std::f32::consts::TAU / n as f32 - std::f32::consts::FRAC_PI_2,
                    ) * 8.
                })
                .collect();
            p.add(Shape::closed_line(pts, Stroke::new(1.3, color)));
        }
        Draw(kind) => {
            let mut d = Doc::default();
            d.add(vec2(-20., 10.), "C");
            d.add(vec2(20., -10.), "C");
            d.link(0, 1, kind);
            for m in d.marks(false) {
                m.draw(p, o, 0.5, active)
            }
        }
        Arrow => {
            p.arrow(o - vec2(11., 0.), vec2(22., 0.), Stroke::new(1.5, color));
        }
        Cyclopentadiene | Chair(_) | Snake => crate::rings::icon(t, p, o, active),
        Pan => {
            for v in [vec2(9., 0.), vec2(0., 8.)] {
                p.arrow(o, v, Stroke::new(1.4, color));
                p.arrow(o, -v, Stroke::new(1.4, color));
            }
        }
        Symbol(sk) => {
            for m in symbols::icon(sk) {
                m.draw(p, o, 1.7, active)
            }
        }
        Chain => {
            p.add(Shape::line(
                vec![
                    o + vec2(-13., 4.),
                    o + vec2(-6., -4.),
                    o + vec2(3., 4.),
                    o + vec2(12., -4.),
                ],
                Stroke::new(1.5, color),
            ));
        }
        Pen(edit) => {
            let pts = [vec2(-13., 6.), vec2(-6., -12.), vec2(5., 12.), vec2(13., -6.)];
            let f = crate::curves::new_curve(&pts, figures::Pen::default());
            for m in f.marks() {
                m.draw(p, o, 1., active)
            }
            if edit {
                for v in [pts[0], pts[3]] {
                    p.rect_filled(Rect::from_center_size(o + v, Vec2::splat(4.)), 0.5, color);
                }
            } else {
                p.circle_filled(o + pts[3], 2., color);
            }
        }
        AtomMap => {
            // Two atoms joined by a dashed pairing line, the right one ringed.
            let (a, b) = (o + vec2(-9., 4.), o + vec2(9., -4.));
            p.extend(Shape::dashed_line(&[a, b], Stroke::new(1.3, color), 3., 2.));
            p.circle_filled(a, 2.6, color);
            p.circle_stroke(b, 4.5, Stroke::new(1.3, color));
            p.circle_filled(b, 2.2, color);
        }
        MassFrag | SynthCut(_) => {
            // A bond with a cut line across it; the reaction cuts add an
            // arrow (open for retrosynthesis).
            p.line_segment([o + vec2(-12., 5.), o + vec2(0., -5.)], Stroke::new(1.5, color));
            p.line_segment([o + vec2(0., -5.), o + vec2(6., 2.)], Stroke::new(1.5, color));
            p.extend(Shape::dashed_line(
                &[o + vec2(-9., -10.), o + vec2(-2., 9.)],
                Stroke::new(1.2, color),
                2.5,
                1.5,
            ));
            match t {
                SynthCut(false) => p.arrow(o + vec2(5., 8.), vec2(9., 0.), Stroke::new(1.2, color)),
                SynthCut(true) => {
                    for y in [6.5, 9.5] {
                        p.line_segment([o + vec2(5., y), o + vec2(13., y)], Stroke::new(1., color));
                    }
                    p.line_segment([o + vec2(11., 5.), o + vec2(14., 8.)], Stroke::new(1., color));
                    p.line_segment([o + vec2(11., 11.), o + vec2(14., 8.)], Stroke::new(1., color));
                }
                _ => {
                    p.text(o + vec2(10., 8.), Align2::CENTER_CENTER, "m/z", FontId::proportional(7.), color);
                }
            }
        }
        Query(q) => crate::query_ext::paint_icon(p, o, q, color),
        Table => {
            // A 3 × 3 grid.
            let r = Rect::from_center_size(o, vec2(22., 18.));
            p.rect_stroke(r, 0., Stroke::new(1.2, color), StrokeKind::Inside);
            for k in [1., 2.] {
                let x = r.left() + r.width() * k / 3.;
                let y = r.top() + r.height() * k / 3.;
                p.line_segment([pos2(x, r.top()), pos2(x, r.bottom())], Stroke::new(0.8, color));
                p.line_segment([pos2(r.left(), y), pos2(r.right(), y)], Stroke::new(0.8, color));
            }
        }
        Perspective => {
            // A ring seen at a tilt around a vertical axis, with a turn arrow.
            let pts: Vec<_> = (0..=6)
                .map(|i| {
                    let t = i as f32 * std::f32::consts::TAU / 6.;
                    o + vec2(10. * t.cos(), 4. * t.sin())
                })
                .collect();
            p.add(Shape::line(pts, Stroke::new(1.3, color)));
            p.line_segment([o + vec2(0., -10.), o + vec2(0., 10.)], Stroke::new(1., color));
            p.add(Shape::convex_polygon(
                vec![o + vec2(3., 6.5), o + vec2(-2., 4.), o + vec2(3., 1.5)],
                color,
                Stroke::NONE,
            ));
        }
        Monomer => {
            // Three beads of a chain, the last one being added.
            for (k, x) in [-9., -1., 7.].iter().enumerate() {
                let c = o + vec2(*x, if k % 2 == 0 { -2. } else { 3. });
                if k == 2 {
                    p.circle_stroke(c, 3.6, Stroke::new(1.2, color));
                } else {
                    p.circle_filled(c, 3.6, color);
                }
            }
            p.line_segment([o + vec2(-6., -1.), o + vec2(-4., 2.)], Stroke::new(1.1, color));
            p.line_segment([o + vec2(2., 2.), o + vec2(4., -1.)], Stroke::new(1.1, color));
            p.line_segment([o + vec2(7., -9.), o + vec2(7., -6.)], Stroke::new(1.2, color));
        }
        Plasmid => {
            // A ring with one arc region and a marker tick.
            p.circle_stroke(o, 9., Stroke::new(1.1, color));
            let arc: Vec<Pos2> = (0..=12).map(|i| {
                let a = (-80. + i as f32 * 9.).to_radians();
                o + vec2(a.cos(), a.sin()) * 9.
            }).collect();
            p.add(Shape::line(arc, Stroke::new(3.2, color)));
            p.line_segment([o + vec2(-9., 0.), o + vec2(-13., 0.)], Stroke::new(1.1, color));
        }
        Integrate => {
            // A peak with its running integral.
            let peak: Vec<Pos2> = (0..=16)
                .map(|i| {
                    let x = -13. + i as f32 * 1.6;
                    o + vec2(x, 9. - 12. * (-(x * x) / 8.).exp())
                })
                .collect();
            p.add(Shape::line(peak, Stroke::new(1.1, color)));
            let s: Vec<Pos2> = (0..=16)
                .map(|i| {
                    let x = -8. + i as f32;
                    o + vec2(x, -2. - 8. / (1. + (-(x) * 0.9).exp()))
                })
                .collect();
            p.add(Shape::line(s, Stroke::new(1.4, color)));
        }
        Baseline => {
            // A sloping trace with its baseline points and the flat line.
            let pts: Vec<Pos2> = (0..=16)
                .map(|i| {
                    let x = -13. + i as f32 * 1.6;
                    o + vec2(x, 6. - x * 0.25 - 11. * (-(x * x) / 6.).exp())
                })
                .collect();
            p.add(Shape::line(pts, Stroke::new(1.2, color)));
            p.line_segment([o + vec2(-13., 11.), o + vec2(13., 11.)], Stroke::new(1., color));
            for x in [-11., 10.] {
                let c = o + vec2(x, 6. - x * 0.25);
                p.add(Shape::convex_polygon(vec![c + vec2(0., -2.5), c + vec2(2.5, 0.), c + vec2(0., 2.5), c + vec2(-2.5, 0.)], color, Stroke::NONE));
            }
        }
        PeakAssign => {
            // A small spectrum with one peak tied to an atom.
            let pts: Vec<Pos2> = (0..=16)
                .map(|i| {
                    let x = -13. + i as f32 * 1.4;
                    let y = 8. - 14. * (-(x + 5.) * (x + 5.) / 4.).exp();
                    o + vec2(x, y)
                })
                .collect();
            p.add(Shape::line(pts, Stroke::new(1.2, color)));
            p.extend(Shape::dashed_line(&[o + vec2(-5., -7.), o + vec2(9., -2.)], Stroke::new(1., color), 2.5, 1.5));
            p.circle_stroke(o + vec2(10., -1.), 3.5, Stroke::new(1.3, color));
        }
        Gel => {
            let r = Rect::from_center_size(o, vec2(22., 20.));
            p.rect_stroke(r, 1., Stroke::new(1.2, color), StrokeKind::Inside);
            for x in [-6., 0., 6.] {
                p.rect_filled(Rect::from_center_size(o + vec2(x, -7.), vec2(4., 2.)), 0., color);
            }
            for (x, y) in [(-6., -2.), (-6., 2.), (-6., 6.), (0., 1.), (6., -1.), (6., 5.)] {
                p.line_segment(
                    [o + vec2(x - 2., y), o + vec2(x + 2., y)],
                    Stroke::new(1.4, color),
                );
            }
        }
        Tlc => {
            let r = Rect::from_center_size(o, vec2(22., 20.));
            p.rect_stroke(r, 1., Stroke::new(1.2, color), StrokeKind::Inside);
            p.line_segment(
                [pos2(r.left(), r.bottom() - 4.), pos2(r.right(), r.bottom() - 4.)],
                Stroke::new(0.8, color),
            );
            for x in [-5., 5.] {
                p.circle_filled(o + vec2(x, x * 0.6 - 1.), 2.2, color);
            }
        }
        _ => {
            p.text(
                o,
                Align2::CENTER_CENTER,
                match t {
                    Erase => "×",
                    Text => "T",
                    Charge(1) => "⊕",
                    LonePair => ":",
                    Charge(_) => "⊖",
                    _ => "?",
                },
                FontId::proportional(20.),
                color,
            );
        }
    }
}

/// Transient palette UI state (egui memory).
#[derive(Clone, Default)]
struct FlyoutUi {
    /// Group whose flyout is open.
    open: Option<usize>,
    /// Group being pressed and when the press started.
    press: Option<(usize, f64)>,
    /// The current press already opened a flyout, so its release is no click.
    held: bool,
    /// Torn-off groups shown as floating windows.
    torn: BTreeSet<usize>,
}

/// A variant button of `size`; returns its response.
fn choice_button(ed: &mut Editor, ui: &mut Ui, c: Choice, size: Vec2) -> Response {
    let active = ed.is_choice(c);
    let (r, resp) = ui.allocate_exact_size(size, Sense::click());
    let p = ui.painter();
    p.rect_filled(
        r,
        4.,
        if active {
            Color32::from_rgb(216, 232, 255)
        } else if resp.hovered() {
            Color32::from_rgb(227, 234, 244)
        } else {
            Color32::TRANSPARENT
        },
    );
    paint_choice(p, r.center() - vec2(0., 5.), c, active);
    caption(p, r, r.center() + vec2(0., size.y * 0.33), c.short(), if active { BLUE } else { INK });
    let key = c.hint().trim_matches(|ch| ch == '(' || ch == ')');
    if resp.hovered() {
        ed.cmds.hint = Some(crate::toolhelp::palette_hint(c, key));
    }
    let tip = if key.is_empty() {
        c.name().to_string()
    } else {
        format!("{}   [{key}]", c.name())
    };
    resp.on_hover_text(format!("{tip}\n{}", crate::toolhelp::help(c)))
}
/// The flyout grid for one group; returns the variant clicked.
fn flyout_grid(ed: &mut Editor, ui: &mut Ui, g: &Group) -> Option<usize> {
    let mut picked = None;
    ui.spacing_mut().item_spacing = vec2(2., 2.);
    for (row, chunk) in g.choices.chunks(4).enumerate() {
        ui.horizontal(|ui| {
            for (n, &c) in chunk.iter().enumerate() {
                if choice_button(ed, ui, c, vec2(52., 44.)).clicked() {
                    picked = Some(row * 4 + n)
                }
            }
        });
    }
    picked
}

/// Draws the palette in the left panel.
pub fn show(ed: &mut Editor, ui: &mut Ui) {
    let ctx = ui.ctx().clone();
    let id = Id::new("palette_flyouts");
    let mut st: FlyoutUi = ctx.data(|d| d.get_temp(id)).unwrap_or_default();
    let mut map = crate::prefs::get().palette;
    let before = map.clone();
    let gs = groups();
    let now = ui.input(|i| i.time);
    let alt = ui.input(|i| i.modifiers.alt);
    let mut anchor = None;
    ui.spacing_mut().item_spacing = vec2(3., 3.);
    ui.add_space(3.);
    for (row, chunk) in gs.chunks(3).enumerate() {
        ui.horizontal(|ui| {
            for (n, g) in chunk.iter().enumerate() {
                let gi = row * 3 + n;
                let active_member = g.choices.iter().copied().find(|&c| ed.is_choice(c));
                let c = active_member.unwrap_or_else(|| shown(&map, g));
                let active = active_member.is_some();
                let (r, resp) = ui.allocate_exact_size(BUTTON, Sense::click_and_drag());
                let p = ui.painter();
                p.rect_filled(
                    r,
                    4.,
                    if active {
                        Color32::from_rgb(216, 232, 255)
                    } else if resp.hovered() {
                        Color32::from_rgb(227, 234, 244)
                    } else {
                        Color32::TRANSPARENT
                    },
                );
                if active {
                    p.rect_stroke(r, 4., Stroke::new(1., BLUE), StrokeKind::Inside);
                }
                paint_choice(p, r.center() - vec2(0., 7.), c, active);
                caption(p, r, r.center() + vec2(0., 14.), c.short(), if active { BLUE } else { INK });
                let corner = corner_rect(r);
                if g.choices.len() > 1 {
                    let ink = if active { BLUE } else { Color32::from_gray(100) };
                    let t = TRIANGLE;
                    p.add(Shape::convex_polygon(
                        vec![
                            r.right_bottom() - vec2(2., 2.),
                            r.right_bottom() - vec2(2. + t, 2.),
                            r.right_bottom() - vec2(2., 2. + t),
                        ],
                        ink,
                        Stroke::NONE,
                    ));
                }
                if st.open == Some(gi) {
                    anchor = Some(r);
                }
                // Press and hold opens the flyout.
                if resp.is_pointer_button_down_on() && g.choices.len() > 1 {
                    match st.press {
                        Some((pg, t0)) if pg == gi => {
                            if !st.held && now - t0 >= HOLD_SECONDS {
                                st.held = true;
                                st.open = Some(gi);
                                anchor = Some(r);
                            }
                        }
                        _ => {
                            st.press = Some((gi, now));
                            st.held = false
                        }
                    }
                    ctx.request_repaint_after(std::time::Duration::from_millis(60));
                } else if st.press.is_some_and(|(pg, _)| pg == gi) {
                    st.press = None
                }
                // Name, key and gesture help (R5-1, `toolhelp`).
                let key = c.hint().trim_matches(|ch| ch == '(' || ch == ')');
                let tip = crate::toolhelp::palette_tooltip(g.name, c, key, g.choices.len() > 1);
                let resp = resp.on_hover_text(tip);
                if resp.hovered() {
                    ed.cmds.hint = Some(crate::toolhelp::palette_hint(c, key));
                }
                if resp.clicked() {
                    let at = resp.interact_pointer_pos().unwrap_or(r.center());
                    if std::mem::take(&mut st.held) {
                        // The release that ends a hold keeps the flyout open.
                    } else if g.choices.len() > 1 && corner.expand(2.).contains(at) {
                        st.open = if st.open == Some(gi) { None } else { Some(gi) };
                        anchor = Some(r);
                    } else {
                        st.open = None;
                        if alt {
                            ed.palette_alt_click(&mut map, gi)
                        } else {
                            ed.palette_click(&mut map, gi)
                        }
                    }
                }
            }
        });
    }
    // A hold that ended without a click event must not swallow the next click.
    if ctx.input(|i| i.pointer.any_released()) {
        st.held = false
    }
    // The open flyout, beside its button.
    if let (Some(gi), Some(r)) = (st.open, anchor) {
        let g = &gs[gi];
        let area = Area::new(id.with("flyout"))
            .order(Order::Foreground)
            .fixed_pos(r.right_top() + vec2(4., 0.))
            .show(&ctx, |ui| {
                Frame::popup(ui.style()).show(ui, |ui| {
                    ui.horizontal(|ui| {
                        ui.strong(g.name);
                        if ui
                            .small_button("⇱")
                            .on_hover_text("Tear off into a floating palette")
                            .clicked()
                        {
                            st.torn.insert(gi);
                            st.open = None
                        }
                    });
                    if let Some(ci) = flyout_grid(ed, ui, g) {
                        ed.palette_pick(&mut map, gi, ci);
                        st.open = None
                    }
                });
            });
        let clicked_out = ctx.input(|i| i.pointer.any_pressed())
            && ctx
                .pointer_interact_pos()
                .is_some_and(|p| !area.response.rect.contains(p) && !r.contains(p));
        if clicked_out || ctx.input(|i| i.key_pressed(Key::Escape)) {
            st.open = None
        }
    } else if st.open.is_some() && anchor.is_none() {
        st.open = None
    }
    // Torn-off flyouts.
    for gi in st.torn.clone() {
        let Some(g) = gs.get(gi) else { continue };
        let mut open = true;
        Window::new(g.name)
            .id(id.with(("torn", gi)))
            .open(&mut open)
            .resizable(false)
            .collapsible(true)
            .default_pos(ui.max_rect().right_top() + vec2(12., 40. + 30. * gi as f32))
            .show(&ctx, |ui| {
                if let Some(ci) = flyout_grid(ed, ui, g) {
                    ed.palette_pick(&mut map, gi, ci)
                }
            });
        if !open {
            st.torn.remove(&gi);
        }
    }
    if map != before {
        crate::prefs::set(|p| p.palette = map)
    }
    ctx.data_mut(|d| d.insert_temp(id, st));
}

#[cfg(test)]
mod tests {
    use super::*;
    fn group(id: &str) -> usize {
        groups().iter().position(|g| g.id == id).unwrap()
    }
    #[test]
    fn the_palette_reaches_every_tool() {
        let gs = groups();
        // The reference program's main toolbar has more than twenty primary
        // buttons once the Query Tools flyout exists (R4-5).
        assert!(gs.len() <= 24, "{} primary buttons", gs.len());
        let mut ids: Vec<&str> = gs.iter().map(|g| g.id).collect();
        ids.sort();
        ids.dedup();
        assert_eq!(ids.len(), gs.len(), "group ids are unique");
        let reach = |t: Tool| gs.iter().any(|g| g.choices.contains(&Choice::Tool(t)));
        // Every tool of the old flat palette and every shape is reachable.
        for k in 1..=18u8 {
            assert!(reach(Draw(k)), "bond {k}");
        }
        for t in [Select, Lasso, Erase, Pan, Text, Chain, Snake, Cyclopentadiene, Chair(1), Chair(2), Charge(1), Charge(-1), LonePair, Tlc, Gel, Pen(false), Pen(true), AtomMap, Table, PeakAssign] {
            assert!(reach(t), "{}", t.name());
        }
        for n in 3..=8 {
            assert!(reach(Ring(n, false)), "ring {n}");
        }
        for &k in symbols::SymKind::ALL.iter() {
            assert!(reach(Symbol(k)));
        }
        for &k in F::ALL.iter() {
            assert!(reach(Figure(k)), "{}", k.name());
        }
        for &k in arrows::Kind::ALL.iter() {
            assert!(gs.iter().any(|g| g.choices.contains(&Choice::Arrow(k))));
        }
    }
    #[test]
    fn flyout_choice_is_shown_and_survives_a_restart() {
        let mut e = Editor::default();
        let mut map = BTreeMap::new();
        let wedge = group("wedge");
        let gs = groups();
        assert!(shown(&map, &gs[wedge]) == Choice::Tool(Draw(4)));
        let hollow = gs[wedge].choices.iter().position(|&c| c == Choice::Tool(Draw(15))).unwrap();
        e.palette_pick(&mut map, wedge, hollow);
        assert!(e.tool == Draw(15));
        assert!(shown(&map, &gs[wedge]) == Choice::Tool(Draw(15)));
        // Another tool, then a plain click on the button: hollow wedge again.
        e.palette_click(&mut map, group("solid"));
        assert!(e.tool == Draw(1));
        e.palette_click(&mut map, wedge);
        assert!(e.tool == Draw(15));
        // Restart: the map lives in prefs.json.
        let dir = std::env::temp_dir().join(format!("bondpaper-palette-{}", std::process::id()));
        let path = dir.join("prefs.json");
        let prefs = crate::prefs::Prefs {
            palette: map.clone(),
            ..Default::default()
        };
        prefs.save_to(&path).unwrap();
        let back = crate::prefs::Prefs::load_from(&path);
        let _ = std::fs::remove_dir_all(&dir);
        assert!(shown(&back.palette, &groups()[wedge]) == Choice::Tool(Draw(15)));
        let mut fresh = Editor::default();
        let mut map2 = back.palette;
        fresh.palette_click(&mut map2, wedge);
        assert!(fresh.tool == Draw(15));
        // Arrow variants set the arrow style.
        let arrows_g = group("arrow");
        fresh.palette_pick(&mut map2, arrows_g, 1);
        assert!(fresh.tool == Arrow && fresh.arrow_kind == arrows::Kind::ALL[1]);
    }
    #[test]
    fn alt_click_swaps_marquee_and_lasso() {
        let mut e = Editor::default();
        let mut map = BTreeMap::new();
        let sel = group("select");
        e.palette_click(&mut map, sel);
        assert!(e.tool == Select);
        assert!(!crate::hotkeys::lasso_active(e.tool, false), "marquee drags a rectangle");
        e.palette_alt_click(&mut map, sel);
        assert!(e.tool == Lasso);
        assert!(crate::hotkeys::lasso_active(e.tool, false), "empty-canvas drags lasso");
        // Persistent: a plain click keeps the lasso.
        e.palette_click(&mut map, group("solid"));
        e.palette_click(&mut map, sel);
        assert!(e.tool == Lasso);
        e.palette_alt_click(&mut map, sel);
        assert!(e.tool == Select);
        // Alt+click elsewhere is a plain click.
        e.palette_alt_click(&mut map, group("text"));
        assert!(e.tool == Text);
    }
}
