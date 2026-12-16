//! Reaction recognition and View ▸ Show Reaction Interpretation (WP-F).
//!
//! Every reaction arrow defines a step. Molecules on the arrow's line before
//! its tail are reactants, those after its head are products (bounded by the
//! neighbouring arrows of the same row, so a molecule between two arrows is
//! the product of one step and a reactant of the next). Molecules and text
//! over the shaft are the above-arrow and below-arrow objects (reagents and
//! conditions).
//!
//! With Show Reaction Interpretation on, hovering a reaction tints its
//! reactants red, products magenta, above-arrow objects cyan and below-arrow
//! objects blue. The tint is painted on the canvas only and never reaches
//! an export.
use crate::{editor::Editor, model::*};
use eframe::egui::{Color32, Painter, Pos2, Rect, Stroke, StrokeKind};
use emath::Vec2 as V;

/// Role of an object in a reaction step.
#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord)]
pub enum Role {
    Reactant,
    Product,
    Above,
    Below,
}
impl Role {
    pub fn color(self) -> Color32 {
        match self {
            Role::Reactant => Color32::from_rgb(222, 38, 38),
            Role::Product => Color32::from_rgb(204, 0, 204),
            Role::Above => Color32::from_rgb(0, 178, 214),
            Role::Below => Color32::from_rgb(30, 76, 230),
        }
    }
}
/// An object of a step: a molecule (index into `Doc::groups`) or a caption.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Part {
    Molecule(usize),
    Note(usize),
}
/// One reaction step as drawn.
#[derive(Clone, Debug, Default)]
pub struct Step {
    /// Index into `Doc::arrows`.
    pub arrow: usize,
    pub parts: Vec<(Role, Part)>,
}
impl Step {
    pub fn molecules(&self, role: Role) -> impl Iterator<Item = usize> + '_ {
        self.parts.iter().filter_map(move |&(r, p)| match p {
            Part::Molecule(m) if r == role => Some(m),
            _ => None,
        })
    }
}

/// Bond length used for the recognition distances.
pub fn unit(d: &Doc) -> f32 {
    if d.bond_length() > 1. {
        d.bond_length()
    } else {
        L
    }
}
fn is_plus(text: &str) -> bool {
    matches!(text.trim(), "+" | "＋")
}

/// Every reaction step of the drawing, in arrow order. `groups` is
/// `d.groups()` (passed in so callers can share it).
pub fn steps(d: &Doc, groups: &[Vec<usize>]) -> Vec<Step> {
    let len = unit(d);
    let boxes: Vec<Rect> = groups
        .iter()
        .map(|g| crate::reaction_layout::molecule_box(d, g))
        .collect();
    let arrows: Vec<usize> = (0..d.arrows.len())
        .filter(|&k| d.arrows[k].2.reaction())
        .collect();
    let mut out = vec![];
    for &k in &arrows {
        let a = &d.arrows[k];
        let (tail, head) = if a.2.retro() { (a.1, a.0) } else { (a.0, a.1) };
        let span = (head - tail).length();
        if span < 10. {
            continue;
        }
        let u = (head - tail) / span;
        // Screen "up" for a left-to-right arrow.
        let up = V::new(u.y, -u.x);
        let lane = 2.5 * len;
        let (mut low, mut high) = (f32::NEG_INFINITY, f32::INFINITY);
        for &j in &arrows {
            if j == k {
                continue;
            }
            let b = &d.arrows[j];
            let w = b.1 - b.0;
            if w.length() < 10. || w.normalized().dot(u).abs() < 0.99 {
                continue;
            }
            if ((b.0 + b.1) * 0.5 - tail).dot(up).abs() > 1.5 * len {
                continue;
            }
            let (x, y) = ((b.0 - tail).dot(u), (b.1 - tail).dot(u));
            if x.max(y) < 0. {
                low = low.max(x.max(y))
            } else if x.min(y) > span {
                high = high.min(x.min(y))
            }
        }
        let mut step = Step {
            arrow: k,
            parts: vec![],
        };
        let place = |r: Rect| {
            let c = r.center().to_vec2() - tail;
            (c.dot(u), c.dot(up))
        };
        // Half the extent of a box across the arrow.
        let across = |r: Rect| (r.width() * up.x.abs() + r.height() * up.y.abs()) * 0.5;
        for (m, &r) in boxes.iter().enumerate() {
            let (t, s) = place(r);
            if (0. ..=span).contains(&t) {
                // Over or under the shaft, clear of it.
                if s.abs() > across(r) && s.abs() <= across(r) + lane {
                    let role = if s > 0. { Role::Above } else { Role::Below };
                    step.parts.push((role, Part::Molecule(m)))
                }
            } else if s.abs() <= lane {
                if t < 0. && t > low {
                    step.parts.push((Role::Reactant, Part::Molecule(m)))
                } else if t > span && t < high {
                    step.parts.push((Role::Product, Part::Molecule(m)))
                }
            }
        }
        for (n, c) in d.notes.iter().enumerate() {
            if is_plus(&c.1) || c.2.link.is_some() {
                continue;
            }
            let r = c.layout(d.style).0;
            let (t, s) = place(r);
            if (-0.25 * len..=span + 0.25 * len).contains(&t)
                && s.abs() > 0.
                && s.abs() <= across(r) + lane
            {
                let role = if s > 0. { Role::Above } else { Role::Below };
                step.parts.push((role, Part::Note(n)))
            }
        }
        // Roles stored in a ChemDraw reaction scheme win while the arrow
        // is where the file put it (R6-1).
        if let Some(s) = crate::cdxml_compat::stored_step(d, k) {
            let parts = crate::cdxml_compat::stored_parts(d, groups, s);
            if !parts.is_empty() {
                step.parts = parts
            }
        }
        out.push(step)
    }
    out
}

/// Box of a step object.
pub fn part_box(d: &Doc, groups: &[Vec<usize>], p: Part) -> Rect {
    match p {
        Part::Molecule(m) => crate::reaction_layout::molecule_box(d, &groups[m]).expand(6.),
        Part::Note(n) => d.notes[n].layout(d.style).0.expand(2.),
    }
}

/// The step under world point `q`: the one whose objects or arrow contain
/// it, preferring the arrow nearest to `q`.
pub fn step_at(d: &Doc, q: V) -> Option<Step> {
    let groups = d.groups();
    let len = unit(d);
    steps(d, &groups)
        .into_iter()
        .filter(|s| !s.parts.is_empty())
        .filter_map(|s| {
            let a = &d.arrows[s.arrow];
            let near = segment(q, a.0, a.1);
            let inside = near <= 0.5 * len
                || s.parts
                    .iter()
                    .any(|&(_, p)| part_box(d, &groups, p).contains(q.to_pos2()));
            inside.then_some((near, s))
        })
        .min_by(|x, y| x.0.total_cmp(&y.0))
        .map(|x| x.1)
}

/// Tinted boxes for the reaction under `q` (world coordinates).
pub fn overlay(d: &Doc, q: V) -> Vec<(Rect, Color32)> {
    let Some(step) = step_at(d, q) else {
        return vec![];
    };
    let groups = d.groups();
    step.parts
        .iter()
        .map(|&(role, p)| (part_box(d, &groups, p), role.color()))
        .collect()
}

/// Per-editor reaction view state.
#[derive(Default)]
pub struct ViewState {
    /// View ▸ Show Reaction Interpretation.
    pub show: bool,
}

/// Canvas hook: interpretation tint and the atom-map tool overlay.
pub fn paint(e: &Editor, d: &Doc, p: &Painter, o: Pos2, z: f32, q: V, hovered: bool) {
    if !hovered {
        return;
    }
    if e.rxn_view.show && e.start.is_none() {
        for (r, c) in overlay(d, q) {
            let r = Rect::from_min_max(o + r.min.to_vec2() * z, o + r.max.to_vec2() * z);
            p.rect_filled(r, 4., c.gamma_multiply(0.16));
            p.rect_stroke(r, 4., Stroke::new(1.5, c), StrokeKind::Outside);
        }
    }
    if e.tool == crate::editor::Tool::AtomMap {
        crate::reaction_map::paint(e, d, p, o, z, q);
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::captions::Caption;
    use emath::vec2;

    fn bundled() -> Doc {
        let text = std::fs::read_to_string(concat!(
            env!("CARGO_MANIFEST_DIR"),
            "/examples/reaction.cdxml"
        ))
        .unwrap();
        Doc::parse(&text, "cdxml").unwrap()
    }

    #[test]
    fn bundled_reaction_shows_four_role_colours() {
        let mut d = bundled();
        let a = d.arrows[0].clone();
        let mid = (a.0 + a.1) * 0.5;
        d.notes
            .push(Caption::plain(mid + vec2(-15., -30.), "H2SO4".into()));
        d.notes
            .push(Caption::plain(mid + vec2(-15., 22.), "reflux".into()));
        let colours: std::collections::BTreeSet<[u8; 4]> =
            overlay(&d, mid).iter().map(|x| x.1.to_array()).collect();
        assert_eq!(colours.len(), 4, "{colours:?}");
        for role in [Role::Reactant, Role::Product, Role::Above, Role::Below] {
            assert!(colours.contains(&role.color().to_array()));
        }
        let groups = d.groups();
        let s = &steps(&d, &groups)[0];
        assert_eq!(s.molecules(Role::Reactant).count(), 2);
        assert_eq!(s.molecules(Role::Product).count(), 2);
        // Hovering a reactant shows the same reaction; empty canvas none.
        let reactant = d.atoms[0].p;
        assert_eq!(overlay(&d, reactant).len(), 6);
        assert!(overlay(&d, vec2(5000., 5000.)).is_empty());
        // Screen only: no export carries the tint.
        let svg = d.svg(true);
        for role in [Role::Reactant, Role::Product, Role::Above, Role::Below] {
            let [r, g, b, _] = role.color().to_array();
            let hex = format!("{r:02x}{g:02x}{b:02x}");
            assert!(!svg.to_lowercase().contains(&hex), "{hex} in SVG");
            let table = crate::captions::color_table(&[[r, g, b]]);
            let triple = table
                .trim_start_matches("<colortable>")
                .trim_end_matches("</colortable>");
            assert!(!d.cdxml().contains(triple), "{triple} in CDXML");
        }
    }

    #[test]
    fn shared_intermediate_belongs_to_both_steps() {
        let text =
            std::fs::read_to_string(concat!(env!("CARGO_MANIFEST_DIR"), "/examples/steps.bond"))
                .unwrap();
        let d = Doc::parse(&text, "bond").unwrap();
        let groups = d.groups();
        let s = steps(&d, &groups);
        assert_eq!(s.len(), 2);
        let ethanol = groups.iter().position(|g| g.contains(&3)).unwrap();
        assert!(s[0].molecules(Role::Product).any(|m| m == ethanol));
        assert!(s[1].molecules(Role::Reactant).any(|m| m == ethanol));
        assert_eq!(s[0].molecules(Role::Reactant).count(), 2);
        assert_eq!(s[1].molecules(Role::Product).count(), 2);
    }
}
