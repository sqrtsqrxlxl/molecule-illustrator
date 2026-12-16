//! Caption word-wrap width (R8-T, backlog R8-2): ChemDraw's
//! `WordWrapWidth`. A lone selected caption shows a wrap handle on the side
//! away from its anchor; dragging it sets the width (the text rewraps while
//! dragging, one undo step), double-clicking it clears the width. Text ▸
//! caption editor also offers the width as a number. `Caption::layout`
//! does the breaking (`chemtext::wrap_points`).
use crate::{
    captions::{Caption, Justify},
    editor::{Editor, Tool},
    model::Doc,
    selection::Selection,
};
use eframe::egui::{self, Color32, CursorIcon, Painter, Pos2, Rect, Stroke, Ui};
use emath::{vec2, Vec2 as V};

/// Grab radius of the handle in screen pixels.
const GRAB: f32 = 7.;

/// ` WordWrapWidth="…"` for a caption wrapped at `wrap` drawing units.
pub fn wrap_attr(wrap: Option<f32>, scale: f32) -> String {
    match wrap {
        Some(w) if w.is_finite() => format!(r#" WordWrapWidth="{}""#, crate::cdxml_doc::num(w * scale)),
        _ => String::new(),
    }
}

/// Caption with a wrap handle: the only selected object, upright, with
/// the Select or Lasso tool.
fn target(ed: &Editor) -> Option<usize> {
    if !matches!(ed.tool, Tool::Select | Tool::Lasso) {
        return None;
    }
    let s = &ed.selection;
    let [i] = s.notes[..] else { return None };
    if s.len() != 1 {
        return None;
    }
    let note = ed.doc.notes.get(i)?;
    crate::cdxml_attrs::upright(&note.2.angle).then_some(i)
}

/// Handle position of caption `note`: the right edge of the wrap box (the
/// left edge for right-justified text), at mid height.
pub fn handle_pos(d: &Doc, note: &Caption) -> V {
    let bounds = note.layout(d.style).0;
    let x0 = note.0.x;
    let x = match (note.2.wrap, note.2.align) {
        (Some(w), Justify::Left | Justify::Justified) => x0 + w,
        (Some(w), Justify::Center) => x0 + w / 2.,
        (Some(w), Justify::Right) => x0 - w,
        (None, Justify::Right) => bounds.min.x,
        (None, _) => bounds.max.x,
    };
    vec2(x, bounds.center().y)
}

/// Wrap width when the handle is dragged to `q`.
pub fn width_at(d: &Doc, note: &Caption, q: V) -> f32 {
    let x0 = note.0.x;
    let w = match note.2.align {
        Justify::Left | Justify::Justified => q.x - x0,
        Justify::Center => 2. * (q.x - x0).abs(),
        Justify::Right => x0 - q.x,
    };
    // At least about one character of the caption's text.
    let least = note.first_size(d.style.caption).max(1.);
    w.clamp(least, 100_000.)
}

fn grabbed(ed: &Editor, p: V) -> Option<usize> {
    let i = target(ed)?;
    let h = handle_pos(&ed.doc, &ed.doc.notes[i]);
    ((h - p).length() * ed.zoom.max(1e-3) <= GRAB).then_some(i)
}

/// Select-tool drag from `p` to `q` that starts on the wrap handle.
pub fn drag(ed: &Editor, p: V, q: V) -> Option<(Doc, Selection)> {
    let i = grabbed(ed, p)?;
    let mut d = ed.doc.clone();
    if (q - p).length() * ed.zoom.max(1e-3) >= 2. {
        let w = width_at(&d, &d.notes[i], q);
        d.notes[i].2.wrap = Some(w)
    }
    Some((d, ed.selection.clone()))
}

/// Double-click on the wrap handle: the caption no longer wraps.
pub fn double_click(ed: &mut Editor, p: V) -> bool {
    let Some(i) = grabbed(ed, p) else { return false };
    if ed.doc.notes[i].2.wrap.is_some() {
        let mut d = ed.doc.clone();
        d.notes[i].2.wrap = None;
        ed.change(d);
        ed.selection.notes = vec![i];
    }
    true
}

/// Draws the handle of the lone selected caption (and the wrap edge while
/// a width is set); shows the resize cursor over it.
pub fn paint(ed: &Editor, d: &Doc, painter: &Painter, o: Pos2, z: f32, hover: Option<V>) {
    let Some(i) = target(ed) else { return };
    let Some(note) = d.notes.get(i) else { return };
    let h = handle_pos(d, note);
    let at = o + h * z;
    let blue = crate::render::BLUE;
    if note.2.wrap.is_some() {
        let b = note.layout(d.style).0;
        let top = o + vec2(h.x, b.min.y) * z;
        let bottom = o + vec2(h.x, b.max.y) * z;
        painter.extend(egui::Shape::dashed_line(&[top, bottom], Stroke::new(1., blue.gamma_multiply(0.6)), 3., 3.));
    }
    let r = Rect::from_center_size(at, vec2(5., 12.));
    painter.rect_filled(r, 1., Color32::WHITE);
    painter.rect_stroke(r, 1., Stroke::new(1.2, blue), egui::StrokeKind::Middle);
    if hover.is_some_and(|q| (q - h).length() * z <= GRAB) {
        painter.ctx().set_cursor_icon(CursorIcon::ResizeHorizontal)
    }
}

/// Wrap width control for the caption editor (points).
pub fn wrap_ui(ui: &mut Ui, wrap: &mut Option<f32>, default: f32) {
    let mut on = wrap.is_some();
    ui.checkbox(&mut on, "Wrap at")
        .on_hover_text("Break lines longer than this width (drag the handle of a selected caption)");
    let mut w = wrap.unwrap_or(default);
    if on {
        ui.add(egui::DragValue::new(&mut w).range(1.0..=10_000.).speed(1.).suffix(" pt"));
    }
    *wrap = on.then_some(w)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::captions::Caption;

    fn doc_with(text: &str, wrap: Option<f32>) -> Doc {
        let mut d = Doc::default();
        let mut c = Caption::plain(vec2(100., 100.), text.into());
        c.2.wrap = wrap;
        d.notes.push(c);
        d
    }

    #[test]
    fn wrapped_caption_breaks_into_lines_within_the_width() {
        let d = doc_with("one two three four five six", None);
        let one = d.notes[0].layout(d.style);
        let lines = |spans: &[crate::captions::Span]| {
            let mut ys: Vec<i32> = spans.iter().map(|s| s.p.y.round() as i32).collect();
            ys.dedup();
            ys.len()
        };
        assert_eq!(lines(&one.1), 1);
        let d = doc_with("one two three four five six", Some(one.0.width() / 2.5));
        let (bounds, spans) = d.notes[0].layout(d.style);
        assert!(lines(&spans) >= 3, "{}", lines(&spans));
        for s in &spans {
            assert!(s.p.x + s.width() <= 100. + one.0.width() / 2.5 + 0.01);
        }
        assert!(bounds.height() > one.0.height() * 2.5);
    }

    #[test]
    fn dragging_the_handle_sets_the_width_in_one_undo_step() {
        let mut e = Editor {
            tool: Tool::Select,
            doc: doc_with("alpha beta gamma delta", None),
            ..Default::default()
        };
        e.selection.notes = vec![0];
        let h = handle_pos(&e.doc, &e.doc.notes[0]);
        let (d, s) = drag(&e, h, h - vec2(40., 0.)).expect("handle grabbed");
        let w = d.notes[0].2.wrap.expect("wrap width set");
        assert!((w - (h.x - 40. - 100.)).abs() < 0.01, "{w}");
        assert_eq!(s.notes, vec![0]);
        let before = e.doc.clone();
        let steps = e.undo.len();
        e.change(d);
        assert_eq!(e.undo.len(), steps + 1);
        e.exec(crate::commands::Cmd::Undo, &egui::Context::default());
        assert_eq!(e.doc, before);
        // A click on the handle changes nothing.
        e.selection.notes = vec![0];
        let (same, _) = drag(&e, h, h + vec2(0.5, 0.)).unwrap();
        assert_eq!(same, e.doc);
        // Away from the handle the drag is not the handle's.
        assert!(drag(&e, h + vec2(0., 40.), h).is_none());
    }

    #[test]
    fn double_click_on_the_handle_clears_the_width() {
        let mut e = Editor {
            tool: Tool::Select,
            doc: doc_with("alpha beta gamma delta", Some(60.)),
            ..Default::default()
        };
        e.selection.notes = vec![0];
        let h = handle_pos(&e.doc, &e.doc.notes[0]);
        assert!((h.x - 160.).abs() < 0.01);
        assert!(double_click(&mut e, h));
        assert_eq!(e.doc.notes[0].2.wrap, None);
    }

    #[test]
    fn centred_and_right_justified_captions_wrap_about_their_anchor() {
        let mut d = doc_with("x", Some(80.));
        d.notes[0].2.align = Justify::Center;
        assert!((handle_pos(&d, &d.notes[0]).x - 140.).abs() < 0.01);
        assert!((width_at(&d, &d.notes[0], vec2(130., 0.)) - 60.).abs() < 0.01);
        d.notes[0].2.align = Justify::Right;
        assert!((handle_pos(&d, &d.notes[0]).x - 20.).abs() < 0.01);
        assert!((width_at(&d, &d.notes[0], vec2(50., 0.)) - 50.).abs() < 0.01);
    }
}
