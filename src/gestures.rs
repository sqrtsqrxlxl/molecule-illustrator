//! Selection and transform gestures (WP-E): pendant rotation about the
//! attachment atom, rotated atom labels (Ctrl+rotate and the Rotate…
//! option), Join of three or more atoms, the "scale settings too?" prompt
//! after a corner scale, Alt+drag clone, Ctrl+Alt chain reversal, the
//! hydrogen-bond start rule, and the bookkeeping that keeps groups and
//! electron-pushing arrow links right when structures are duplicated or
//! transformed.
use crate::{
    arrows::Target,
    editor::{hit_zoom, Editor, Hit, Tool},
    model::{Atom, Doc},
    render::Mark,
    selection::Selection,
    transform::Handle,
};
use eframe::egui::{self, Context, Id, Modal};
use emath::{vec2, Rot2, Vec2 as V};

/// Serde helper: a label angle of (practically) zero is not written.
pub fn is_upright(a: &f32) -> bool {
    a.abs() < 1e-4
}

fn wrap_deg(a: f32) -> f32 {
    let a = a.rem_euclid(360.);
    let a = if a > 180. { a - 360. } else { a };
    if is_upright(&a) || (a.abs() - 360.).abs() < 1e-4 {
        0.
    } else {
        a
    }
}

// ------------------------------------------------------------ labels

/// True when atom `i` shows a text label that can be rotated.
fn labeled(d: &Doc, i: usize) -> bool {
    let a = &d.atoms[i];
    a.e != "C" || a.show_c.unwrap_or(d.style.show_c)
}

/// Turns the labels of the selected atoms by `angle` radians (clockwise on
/// screen), as Ctrl+drag of the rotation handle and Rotate… with "Rotate
/// atom labels" do. Bare carbons are left alone.
pub fn turn_labels(d: &mut Doc, s: &Selection, angle: f32) {
    let deg = angle.to_degrees();
    if !deg.is_finite() {
        return;
    }
    for i in s.atom_set(d) {
        if labeled(d, i) {
            let a = &mut d.atoms[i];
            a.label_angle = wrap_deg(a.label_angle + deg)
        }
    }
}

/// Label marks of atom `a` turned to `a.label_angle`: text positions turn
/// about the atom and each piece of text is drawn rotated.
pub fn turn_label(a: &Atom, marks: &mut [Mark]) {
    if is_upright(&a.label_angle) || !a.label_angle.is_finite() {
        return;
    }
    let rad = a.label_angle.to_radians();
    let r = Rot2::from_angle(rad);
    let turn = |p: V| a.p + r * (p - a.p);
    for m in marks.iter_mut() {
        match m {
            Mark::Text(p, t, size, c) => {
                let at = turn(*p);
                let mut span = crate::captions::Span::new(
                    vec2(0., at.y),
                    t.clone(),
                    0,
                    *size,
                    [c.r(), c.g(), c.b()],
                    None,
                );
                span.p.x = at.x - span.width() / 2.;
                span.angle = rad;
                *m = Mark::CaptionSpan(span)
            }
            Mark::CaptionSpan(span) => {
                let half = vec2(span.width() / 2., 0.);
                span.p = turn(span.p + half) - half;
                span.angle += rad
            }
            _ => {}
        }
    }
}

/// Direction `d` seen from a label turned to `a.label_angle` (bond clipping
/// works in the label's own frame).
pub fn unturn(a: &Atom, d: V) -> V {
    if is_upright(&a.label_angle) || !a.label_angle.is_finite() {
        d
    } else {
        Rot2::from_angle(-a.label_angle.to_radians()) * d
    }
}

/// Rotate… dialog extra: the "Rotate atom labels" option.
pub fn rotate_options(ui: &mut egui::Ui, st: &mut crate::transform::FrameState) {
    ui.checkbox(&mut st.rotate_labels, "Rotate atom labels too");
}

/// Rotate… dialog: rotates the selection and, with the option on, its
/// labels, as one undo step.
pub fn rotate_from_dialog(ed: &mut Editor, angle: f32) {
    let before = ed.doc.clone();
    ed.rotate_selection(angle);
    if ed.frame.rotate_labels && ed.doc != before {
        let s = ed.selection.clone();
        turn_labels(&mut ed.doc, &s, angle)
    }
}

// ------------------------------------------------------------ pendant

/// The unselected atom a pendant selection hangs from: the selection holds
/// only atoms and bonds and is joined to the rest of its structure by
/// exactly one bond.
pub fn pendant_pivot(d: &Doc, s: &Selection) -> Option<usize> {
    if !s.notes.is_empty() || !s.figures.is_empty() || !s.arrows.is_empty() {
        return None;
    }
    let atoms = s.atom_set(d);
    if atoms.is_empty() {
        return None;
    }
    let inside = |i: usize| atoms.binary_search(&i).is_ok();
    let mut pivot = None;
    let mut crossing = 0;
    for b in &d.bonds {
        let (x, y) = (inside(b.0), inside(b.1));
        if x != y {
            crossing += 1;
            pivot = Some(if x { b.1 } else { b.0 })
        }
    }
    if crossing == 1 {
        pivot
    } else {
        None
    }
}

// ------------------------------------------------------------ join

/// Join of three or more atoms none of which overlap: every other atom's
/// structure moves so the atom lands on the first selected atom, the atoms
/// fuse there, and the label of the front-most (last drawn) atom is kept.
/// Returns the merge pairs, or None when the rule does not apply.
pub fn join_many(d: &mut Doc, order: &[usize]) -> Option<Vec<(usize, usize)>> {
    let mut ids: Vec<usize> = order.iter().copied().filter(|&i| i < d.atoms.len()).collect();
    let mut seen = vec![];
    ids.retain(|i| {
        let new = !seen.contains(i);
        seen.push(*i);
        new
    });
    if ids.len() < 3 {
        return None;
    }
    for (x, &i) in ids.iter().enumerate() {
        for &j in &ids[x + 1..] {
            if (d.atoms[i].p - d.atoms[j].p).length() < 11. {
                return None;
            }
        }
    }
    let keep = ids[0];
    let at = d.atoms[keep].p;
    for &g in &ids[1..] {
        let comp = d.component(g);
        let alone = !comp.contains(&keep) && ids.iter().all(|&o| o == g || !comp.contains(&o));
        if alone {
            let delta = at - d.atoms[g].p;
            for j in comp {
                d.atoms[j].p += delta
            }
        }
    }
    let front = *ids.iter().max()?;
    if front != keep {
        let mut label = d.atoms[front].clone();
        label.p = at;
        label.number = d.atoms[keep].number.clone();
        d.atoms[keep] = label
    }
    Some(ids[1..].iter().map(|&g| (keep, g)).collect())
}

// ------------------------------------------------------------ scale prompt

/// A corner scale waiting for the "scale settings too?" answer.
#[derive(Clone, Debug, PartialEq)]
pub struct ScalePrompt {
    pub selection: Selection,
    pub factor: f32,
}

/// Before a handle drag from `p` to `q` is committed: the prompt to show
/// afterwards when it is a proportional corner scale of a structure.
pub fn prompt_for(ed: &Editor, p: V, q: V) -> Option<ScalePrompt> {
    if !matches!(ed.tool, Tool::Select | Tool::Lasso) || (q - p).length() < 5. {
        return None;
    }
    let h = crate::transform::handle_at(ed, p)?;
    if !matches!(h, Handle::Corner(_)) || ed.frame.mods.shift {
        return None;
    }
    if ed.selection.atom_set(&ed.doc).is_empty() {
        return None;
    }
    let f = crate::transform::frame(ed)?;
    let (k, _, _) = crate::transform::scale_factors(ed, &f, h, p, q);
    ((k - 1.).abs() > 1e-3 && k.is_finite()).then(|| ScalePrompt {
        selection: ed.selection.clone(),
        factor: k,
    })
}

/// "Yes": scale the drawing settings of the scaled objects by `k`. When
/// everything is selected the document settings (bond length, line widths,
/// label and caption sizes) scale; otherwise the selected labels and
/// captions get explicit sizes.
pub fn scale_settings(d: &mut Doc, s: &Selection, k: f32) {
    if !k.is_finite() || k <= 0. {
        return;
    }
    let atoms = s.atom_set(d);
    let whole = atoms.len() == d.atoms.len() && s.notes.len() >= d.notes.len();
    let size = |x: f32| (x * k).clamp(4., 200.);
    if whole {
        // Document settings stay inside the ranges Document Settings accepts.
        let st = &mut d.style;
        st.bond_length = (st.bond_length * k).clamp(10., 200.);
        st.label = (st.label * k).clamp(6., 48.);
        st.caption = (st.caption * k).clamp(6., 48.);
        st.stroke = (st.stroke * k).clamp(0.5, 4.);
        st.bold = (st.bold * k).clamp(1., 16.);
        if st.hash != 0. {
            st.hash = (st.hash * k).clamp(2., 24.)
        }
        st.spacing = (st.spacing * k).clamp(3., 12.);
        for a in &mut d.atoms {
            if let Some(v) = a.label_fmt.size.as_mut() {
                *v = size(*v)
            }
        }
    } else {
        let label = d.style.label;
        for i in atoms {
            if labeled(d, i) {
                let f = &mut d.atoms[i].label_fmt;
                f.size = Some(size(f.size.unwrap_or(label)))
            }
        }
    }
    let caption = d.style.caption;
    let notes: Vec<usize> = if whole {
        (0..d.notes.len()).collect()
    } else {
        s.notes.clone()
    };
    for i in notes {
        let Some(note) = d.notes.get_mut(i) else { continue };
        let mut faces = note.faces();
        for f in &mut faces {
            f.size = match f.size {
                Some(v) => Some(size(v)),
                // Document-size text follows the scaled document setting.
                None if whole => None,
                None => Some(size(caption)),
            }
        }
        note.set_faces(&faces)
    }
}

/// The modal asking whether a corner scale also scales the settings.
pub fn scale_prompt_ui(ed: &mut Editor, ctx: &Context) {
    let Some(prompt) = ed.frame.prompt.clone() else {
        return;
    };
    let mut answer = None;
    Modal::new(Id::new("scale_settings_prompt")).show(ctx, |ui| {
        ui.heading("Scale");
        ui.label(format!(
            "Scaled to {:.0}%. Also scale bond length, line widths and text sizes?",
            prompt.factor * 100.
        ));
        ui.horizontal(|ui| {
            if ui.button("Yes").clicked() || ui.input(|i| i.key_pressed(egui::Key::Enter)) {
                answer = Some(true)
            }
            if ui.button("No").clicked() || ui.input(|i| i.key_pressed(egui::Key::Escape)) {
                answer = Some(false)
            }
        });
    });
    if let Some(yes) = answer {
        answer_prompt(ed, yes)
    }
}

/// Applies the answer to a pending scale prompt; the settings change joins
/// the scale's undo step.
pub fn answer_prompt(ed: &mut Editor, yes: bool) {
    let Some(prompt) = ed.frame.prompt.take() else {
        return;
    };
    if yes {
        scale_settings(&mut ed.doc, &prompt.selection, prompt.factor);
        ed.status = format!("Scaled drawing settings to {:.0}%", prompt.factor * 100.)
    }
}

// ------------------------------------------------------------ drags

/// Alt+drag (or Ctrl+drag) of a selected object clones the selection.
pub fn clone_drag(ed: &Editor, covered: bool) -> bool {
    let m = ed.frame.mods;
    m.command || m.ctrl || (covered && (m.alt || ed.frame.press_alt))
}

/// Ctrl+Alt with the acyclic chain tool (Fixed Lengths off, Fixed Angles
/// on) grows the chain away from the pointer.
pub fn chain_reversed(e: &Editor, alt: bool) -> bool {
    e.tool == Tool::Chain
        && alt
        && e.ring_tools.ctrl
        && !e.bond_tools.fixed_lengths
        && e.bond_tools.fixed_angles
}

/// A hydrogen bond (dotted, kind 17) must start at an explicit H atom.
pub fn hbond_start(d: &Doc, p: V, zoom: f32) -> bool {
    matches!(hit_zoom(d, p, zoom), Hit::Node(i) if d.atoms[i].e == "H")
}

/// Status text when a hydrogen-bond drag was refused.
pub fn hbond_refusal(ed: &Editor, p: V) -> Option<&'static str> {
    (ed.tool == Tool::Draw(17)
        && !matches!(hit_zoom(&ed.doc, p, ed.zoom), Hit::Edge(_))
        && !hbond_start(&ed.doc, p, ed.zoom))
    .then_some("A hydrogen bond starts at an explicit H atom")
}

// ------------------------------------------------------------ links and groups

/// Before the atoms `atoms` (sorted) are mapped by `f`: arrow ends linked
/// to them (on arrows that are not themselves mapped) keep their place
/// relative to the moved atoms, so curved arrows follow a rotation or flip.
pub fn carry_links(d: &mut Doc, mapped: &[usize], atoms: &[usize], f: &dyn Fn(V) -> V) {
    let moved = |t: Target| match t {
        Target::Atom(i) => atoms.binary_search(&i).is_ok(),
        Target::Bond(i, j) => atoms.binary_search(&i).is_ok() && atoms.binary_search(&j).is_ok(),
    };
    let o = f(V::ZERO);
    let (ex, ey) = (f(vec2(1., 0.)) - o, f(vec2(0., 1.)) - o);
    let mirrored = ex.x * ey.y - ex.y * ey.x < 0.;
    for k in 0..d.arrows.len() {
        if mapped.contains(&k) || d.arrows[k].6.is_empty() {
            continue;
        }
        let mut links = d.arrows[k].6;
        let mut both = true;
        for slot in [&mut links.from, &mut links.to] {
            match slot {
                Some(a) if moved(a.target) => {
                    if let Some(p) = a.target.pos(d) {
                        let v = f(p + a.offset) - f(p);
                        if v.is_finite() {
                            a.offset = v
                        }
                    }
                }
                _ => both = false,
            }
        }
        d.arrows[k].6 = links;
        if both && mirrored {
            d.arrows[k].3 = -d.arrows[k].3
        }
    }
}

/// Completes a duplicate (Ctrl/Alt+drag): copied arrows link to the copied
/// atoms (links to atoms left behind are dropped), and groups wholly inside
/// the selection are copied too. `index` maps old atoms to their copies and
/// the copied arrows start at `first_arrow`.
pub fn finish_duplicate(
    src: &Doc,
    ids: &Selection,
    index: &[Option<usize>],
    out: &mut Doc,
    first_arrow: usize,
) {
    for a in &mut out.arrows[first_arrow..] {
        crate::arrows::remap(a, &|i| index.get(i).copied().flatten())
    }
    if src.groups.is_empty() {
        return;
    }
    let atoms = ids.atom_set(src);
    let mut copy = Doc::default();
    crate::groups::crop(src, ids, &atoms, &mut copy);
    if !copy.groups.is_empty() {
        crate::groups::pasted(out, &copy, src)
    }
}

#[cfg(test)]
mod tests;
