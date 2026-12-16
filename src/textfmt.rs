//! Text menu behaviour shared by captions and atom labels (WP-B): fonts,
//! sizes, alignment (Flush Left/Centered/Flush Right/Justified/Stacked
//! Above/Automatic), line spacing, Interpret Chemically, Show Atom ID, the
//! Normalize Aromatic Display preference and the Text menu itself.
use crate::{
    captions::{Justify, LineSpacing},
    commands::Cmd,
    editor::Editor,
    model::{Atom, Doc},
    render::Mark,
};
use eframe::egui::*;
use serde::{Deserialize, Serialize};

const BOLD: u8 = 1;
const ITALIC: u8 = 2;
const UNDERLINE: u8 = 4;
const SUB: u8 = 32;
const SUP: u8 = 64;

/// Atom label alignment (Text ▸ Flush Left … Automatic).
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq, Serialize, Deserialize)]
pub enum LabelAlign {
    /// Reverse the label when its bond comes from the right (HO vs OH).
    #[default]
    Auto,
    Left,
    Center,
    Right,
    /// Stacked Above: the other tokens sit above the attachment token.
    Above,
}

/// Per-atom label formatting. Stored on `Atom::label_fmt`.
#[derive(Clone, Debug, Default, PartialEq, Serialize, Deserialize)]
#[serde(default)]
pub struct AtomText {
    #[serde(skip_serializing_if = "is_auto")]
    pub align: LabelAlign,
    /// Interpret Chemically switched off: the label is plain text.
    #[serde(skip_serializing_if = "std::ops::Not::not")]
    pub plain: bool,
    /// Show Atom ID.
    #[serde(skip_serializing_if = "std::ops::Not::not")]
    pub show_id: bool,
    /// Bold, italic and underline bits (as in caption faces).
    #[serde(skip_serializing_if = "crate::model::is_zero")]
    pub flags: u8,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub font: Option<String>,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub size: Option<f32>,
}
fn is_auto(a: &LabelAlign) -> bool {
    *a == LabelAlign::Auto
}
impl AtomText {
    pub fn is_default(&self) -> bool {
        *self == Self::default()
    }
    pub fn styled(&self) -> bool {
        self.flags != 0 || self.font.is_some() || self.size.is_some()
    }
}

/// True when the atom's label is plain text (Interpret Chemically off).
pub fn plain(a: &Atom) -> bool {
    a.label_fmt.plain
}

/// Editor state for the WP-B windows and dialogs.
pub struct TextTools {
    pub charmap: crate::charmap::CharMap,
    /// Analysis window and analysis captions: decimal places.
    pub decimals: u8,
    pub size_dialog: Option<f32>,
    pub spacing_dialog: Option<LineSpacing>,
    pub font_dialog: Option<String>,
}
impl Default for TextTools {
    fn default() -> Self {
        Self {
            charmap: Default::default(),
            decimals: 2,
            size_dialog: None,
            spacing_dialog: None,
            font_dialog: None,
        }
    }
}
impl TextTools {
    pub fn dialog_open(&self) -> bool {
        self.size_dialog.is_some() || self.spacing_dialog.is_some() || self.font_dialog.is_some()
    }
}

/// Removes key presses of `key` with exactly the modifiers `m` from this
/// frame's input. Returns true when one was there.
pub fn take_key(ctx: &Context, key: Key, m: Modifiers) -> bool {
    ctx.input_mut(|i| {
        let before = i.events.len();
        i.events.retain(|e| {
            !matches!(e, Event::Key { key: k, pressed: true, modifiers, .. }
                if *k == key
                    && modifiers.alt == m.alt
                    && modifiers.shift == m.shift
                    && (modifiers.command || modifiers.ctrl) == (m.command || m.ctrl))
        });
        i.events.len() != before
    })
}

/// Font picker used by the caption editor and Font ▸.
pub fn font_combo(ui: &mut Ui, id: &str, font: &mut Option<String>) {
    let shown = font.clone().unwrap_or_else(|| "Arial".into());
    ComboBox::from_id_salt(id)
        .width(150.)
        .selected_text(shown)
        .show_ui(ui, |ui| {
            if ui.selectable_label(font.is_none(), "Arial (document)").clicked() {
                *font = None
            }
            for q in &crate::fonts::QUICK[1..] {
                if ui.selectable_label(font.as_deref() == Some(*q), *q).clicked() {
                    *font = Some((*q).into())
                }
            }
            ui.separator();
            ScrollArea::vertical().max_height(260.).show(ui, |ui| {
                for f in crate::fonts::families() {
                    if ui
                        .selectable_label(font.as_deref() == Some(f.as_str()), f)
                        .clicked()
                    {
                        *font = if crate::fonts::is_default(f) {
                            None
                        } else {
                            Some(f.clone())
                        }
                    }
                }
            });
        });
}

/// Line Spacing: Automatic / Variable / Fixed (drawing units).
pub fn spacing_ui(ui: &mut Ui, spacing: &mut LineSpacing, base: f32) {
    ui.label("Line spacing");
    let mut kind = match spacing {
        LineSpacing::Auto => 0,
        LineSpacing::Variable => 1,
        LineSpacing::Fixed(_) => 2,
    };
    ui.selectable_value(&mut kind, 0, "Automatic");
    ui.selectable_value(&mut kind, 1, "Variable");
    ui.selectable_value(&mut kind, 2, "Fixed");
    let mut value = match spacing {
        LineSpacing::Fixed(v) => *v,
        _ => (base * 1.36).round(),
    };
    if kind == 2 {
        ui.add(
            DragValue::new(&mut value)
                .range(1.0..=500.)
                .speed(0.25)
                .suffix(" pt"),
        );
    }
    *spacing = match kind {
        0 => LineSpacing::Auto,
        1 => LineSpacing::Variable,
        _ => LineSpacing::Fixed(value),
    };
}

/// One Text menu action on the selected captions and atom labels.
#[derive(Clone, Debug, PartialEq)]
pub enum TextOp {
    Plain,
    Toggle(u8),
    Align(Justify, LabelAlign),
    Font(Option<String>),
    Size(f32),
    Spacing(LineSpacing),
    Interpret,
}

/// Visible text of atom `i`'s label (element with its hydrogens and charge,
/// or the label text).
pub fn display_text(d: &Doc, i: usize) -> String {
    let a = &d.atoms[i];
    if crate::labels::custom(&a.e) {
        return a.e.clone();
    }
    let v = d.valences()[i];
    let h = d.hydrogens(i, v).max(0);
    let mut s = a.e.clone();
    if a.isotope != 0 {
        s = format!("{}{s}", a.isotope)
    }
    match h {
        0 => {}
        1 => s += "H",
        n => s += &format!("H{n}"),
    }
    match a.q {
        0 => {}
        1 => s += "+",
        -1 => s += "-",
        q => s += &format!("{}{}", q.abs(), if q > 0 { "+" } else { "-" }),
    }
    s
}

/// Label marks of atom `a` drawn with its label font, style and size.
pub fn style_marks(a: &Atom, label_size: f32, marks: &mut [Mark]) {
    let f = &a.label_fmt;
    if !f.styled() {
        return;
    }
    let k = f.size.map_or(1., |s| s / label_size.max(1.));
    for m in marks.iter_mut() {
        if let Mark::Text(p, t, s, c) = m {
            let at = a.p + (*p - a.p) * k;
            let mut span = crate::captions::Span::new(
                vec2(0., at.y),
                t.clone(),
                f.flags & (BOLD | ITALIC | UNDERLINE),
                *s * k,
                [c.r(), c.g(), c.b()],
                f.font.clone(),
            );
            span.p.x = at.x - span.width() / 2.;
            *m = Mark::CaptionSpan(span)
        }
    }
}

/// Side (+1 right, -1 left) for the hydrogens of an element label, from the
/// atom's alignment and the automatic choice `auto`.
pub fn h_side(a: &Atom, auto: f32) -> f32 {
    match a.label_fmt.align {
        LabelAlign::Left | LabelAlign::Center | LabelAlign::Above => 1.,
        LabelAlign::Right => -1.,
        LabelAlign::Auto if crate::prefs::label_options().0 => auto,
        LabelAlign::Auto => 1.,
    }
}

/// Show Atom ID marks (the atom's index, as in the Info window).
pub fn id_marks(d: &Doc) -> Vec<Mark> {
    d.atoms
        .iter()
        .enumerate()
        .filter(|(_, a)| a.label_fmt.show_id)
        .map(|(i, a)| {
            Mark::Text(
                a.p + vec2(11., 12.),
                (i + 1).to_string(),
                10.,
                Color32::from_rgb(120, 90, 30),
            )
        })
        .collect()
}

/// The drawing without plain-text (uninterpreted) labels, with each kept
/// atom's original index. `None` when every label is interpreted.
pub fn strip_plain(d: &Doc) -> Option<(Doc, Vec<usize>)> {
    if !d.atoms.iter().any(plain) {
        return None;
    }
    let keep: Vec<usize> = (0..d.atoms.len()).filter(|&i| !plain(&d.atoms[i])).collect();
    // Neighbours keep the hydrogens they had next to the text.
    let vals = d.valences();
    let mut sub = d.subset(&keep);
    for (k, &i) in keep.iter().enumerate() {
        let touches = d.bonds.iter().any(|b| {
            (b.0 == i && plain(&d.atoms[b.1])) || (b.1 == i && plain(&d.atoms[b.0]))
        });
        if touches && sub.atoms[k].fixed_h.is_none() && d.atoms[i].has_target() {
            sub.atoms[k].fixed_h = Some(d.hydrogens(i, vals[i]).clamp(0, 9) as u8)
        }
    }
    Some((sub, keep))
}

/// Normalize Aromatic Display: rings that arrive in Kekulé form (ring
/// tools, templates, paste, insertion) are redrawn with a circle.
pub fn normalize_new_rings(old: &Doc, d: &mut Doc) {
    if !crate::prefs::get().normalize_aromatic || d.atoms.len() <= old.atoms.len() {
        return;
    }
    let circled: Vec<usize> = d.ring_circles.concat();
    let fresh: Vec<usize> = (old.atoms.len()..d.atoms.len())
        .filter(|i| !circled.contains(i))
        .collect();
    if fresh.len() >= 3 {
        crate::aromatic::toggle(d, &fresh);
    }
}

fn label_atoms(e: &Editor) -> Vec<usize> {
    e.selection
        .atoms
        .iter()
        .copied()
        .filter(|&i| {
            e.doc
                .atoms
                .get(i)
                .is_some_and(|a| a.e != "C" || a.show_c == Some(true))
        })
        .collect()
}

impl Editor {
    /// Atom labels the Text menu applies to: the selected labeled atoms, or
    /// the atom being edited in the label editor.
    pub fn text_label_targets(&self) -> Vec<usize> {
        if let Some(edit) = &self.labels.edit {
            // The editor can outlive its atom (undo or delete while open).
            return if edit.atom < self.doc.atoms.len() { vec![edit.atom] } else { vec![] };
        }
        label_atoms(self)
    }
    pub fn text_targets(&self) -> bool {
        !self.selection.notes.is_empty() || !self.text_label_targets().is_empty()
    }
    /// Applies a Text menu action to the selected captions and atom labels
    /// as one undo step.
    pub fn text_op(&mut self, op: TextOp) {
        let mut d = self.doc.clone();
        let notes = self.selection.notes.clone();
        let atoms = self.text_label_targets();
        let all_on = |flag: u8, d: &Doc| {
            notes.iter().all(|&i| {
                let f = d.notes[i].faces();
                !f.is_empty() && f.iter().all(|x| x.flags & flag != 0)
            }) && atoms.iter().all(|&i| d.atoms[i].label_fmt.flags & flag != 0)
        };
        match &op {
            TextOp::Toggle(flag) => {
                let on = all_on(*flag, &d);
                for &i in &notes {
                    let c = &mut d.notes[i];
                    let mut faces = c.faces();
                    for f in &mut faces {
                        if flag & (SUB | SUP) != 0 {
                            f.flags &= !(SUB | SUP)
                        }
                        if on {
                            f.flags &= !flag
                        } else {
                            f.flags |= flag
                        }
                    }
                    c.set_faces(&faces)
                }
                if flag & (SUB | SUP) == 0 {
                    for &i in &atoms {
                        let f = &mut d.atoms[i].label_fmt.flags;
                        if on {
                            *f &= !flag
                        } else {
                            *f |= flag
                        }
                    }
                }
            }
            TextOp::Plain => {
                for &i in &notes {
                    let c = &mut d.notes[i];
                    let mut faces = c.faces();
                    for f in &mut faces {
                        f.flags &= SUB | SUP
                    }
                    c.set_faces(&faces)
                }
                for &i in &atoms {
                    d.atoms[i].label_fmt.flags = 0
                }
            }
            TextOp::Align(j, l) => {
                // Stacked Above and Automatic are label alignments; captions
                // keep theirs. Justified is a caption alignment.
                if !matches!(l, LabelAlign::Above | LabelAlign::Auto) || *j != Justify::Left {
                    for &i in &notes {
                        d.notes[i].2.align = *j
                    }
                }
                if *j != Justify::Justified {
                    for &i in &atoms {
                        d.atoms[i].label_fmt.align = *l
                    }
                }
            }
            TextOp::Font(f) => {
                for &i in &notes {
                    d.notes[i].2.font = f.clone()
                }
                for &i in &atoms {
                    d.atoms[i].label_fmt.font = f.clone()
                }
            }
            TextOp::Size(s) => {
                for &i in &notes {
                    let c = &mut d.notes[i];
                    let mut faces = c.faces();
                    for f in &mut faces {
                        f.size = Some(*s)
                    }
                    c.set_faces(&faces)
                }
                for &i in &atoms {
                    d.atoms[i].label_fmt.size = Some(*s)
                }
            }
            TextOp::Spacing(s) => {
                for &i in &notes {
                    d.notes[i].2.spacing = *s
                }
            }
            TextOp::Interpret => {
                let on = !(notes.iter().all(|&i| d.notes[i].2.interpret)
                    && atoms.iter().all(|&i| !plain(&d.atoms[i])));
                for &i in &notes {
                    d.notes[i].2.interpret = on
                }
                for &i in &atoms {
                    set_interpret(&mut d, i, on)
                }
            }
        }
        self.cmds.action = Some(
            match op {
                TextOp::Interpret => "Interpret Chemically",
                TextOp::Font(_) => "Text Font",
                TextOp::Size(_) => "Text Size",
                TextOp::Spacing(_) => "Line Spacing",
                TextOp::Align(..) => "Text Alignment",
                _ => "Text Style",
            }
            .into(),
        );
        self.change(d)
    }
    /// Interpret Chemically for one atom label (context menu).
    pub fn set_label_interpret(&mut self, i: usize, on: bool) {
        if i >= self.doc.atoms.len() {
            return;
        }
        let mut d = self.doc.clone();
        set_interpret(&mut d, i, on);
        self.cmds.action = Some("Interpret Chemically".into());
        self.change(d)
    }
    /// Show Atom ID on the selected atoms (all atoms when none is selected).
    pub fn toggle_atom_id(&mut self) {
        let ids: Vec<usize> = if self.selection.atoms.is_empty() {
            (0..self.doc.atoms.len()).collect()
        } else {
            self.selection.atoms.clone()
        };
        let mut d = self.doc.clone();
        let show = !ids.iter().all(|&i| d.atoms[i].label_fmt.show_id);
        for &i in &ids {
            d.atoms[i].label_fmt.show_id = show
        }
        self.cmds.action = Some("Show Atom ID".into());
        self.change(d)
    }
    /// Runs the WP-B Text commands. Returns false for other commands.
    pub fn exec_text(&mut self, cmd: Cmd) -> bool {
        use Cmd::*;
        let op = match cmd {
            Plain => TextOp::Plain,
            Bold => TextOp::Toggle(BOLD),
            Italic => TextOp::Toggle(ITALIC),
            Underline => TextOp::Toggle(UNDERLINE),
            Subscript => TextOp::Toggle(SUB),
            Superscript => TextOp::Toggle(SUP),
            FlushLeft => TextOp::Align(Justify::Left, LabelAlign::Left),
            Centered => TextOp::Align(Justify::Center, LabelAlign::Center),
            FlushRight => TextOp::Align(Justify::Right, LabelAlign::Right),
            Justified => TextOp::Align(Justify::Justified, LabelAlign::Auto),
            StackedAbove => TextOp::Align(Justify::Left, LabelAlign::Above),
            Automatic => TextOp::Align(Justify::Left, LabelAlign::Auto),
            InterpretChemically => TextOp::Interpret,
            Font => {
                self.text_tools.font_dialog = Some(String::new());
                return true;
            }
            SizeOther => {
                self.text_tools.size_dialog = Some(self.current_size());
                return true;
            }
            LineSpacing => {
                let s = self
                    .selection
                    .notes
                    .first()
                    .map_or(crate::captions::LineSpacing::Auto, |&i| self.doc.notes[i].2.spacing);
                self.text_tools.spacing_dialog = Some(s);
                return true;
            }
            CharacterMap => {
                self.text_tools.charmap.open = !self.text_tools.charmap.open;
                return true;
            }
            ShowAtomId => {
                self.toggle_atom_id();
                return true;
            }
            _ => return false,
        };
        self.text_op(op);
        true
    }
    fn current_size(&self) -> f32 {
        if let Some(&i) = self.selection.notes.first() {
            return self.doc.notes[i]
                .faces()
                .first()
                .and_then(|f| f.size)
                .unwrap_or(self.doc.style.caption);
        }
        self.text_label_targets()
            .first()
            .and_then(|&i| self.doc.atoms[i].label_fmt.size)
            .unwrap_or(self.doc.style.label)
    }
    /// The Text menu (Text ▸ Font, Size, styles, alignment, line spacing).
    pub fn text_menu(&mut self, ui: &mut Ui, ctx: &Context) {
        use Cmd::*;
        let any = self.text_targets();
        ui.add_enabled_ui(any, |ui| {
            ui.menu_button("Font", |ui| self.font_menu(ui));
            ui.menu_button("Size", |ui| {
                for size in [5., 6., 7., 8., 9., 10., 12., 14., 16., 18., 24., 36.] {
                    if ui.button(format!("{size}")).clicked() {
                        self.text_op(TextOp::Size(size));
                        ui.close_menu()
                    }
                }
                ui.separator();
                self.item(ui, ctx, SizeOther);
            });
        });
        ui.separator();
        for c in [Plain, Bold, Italic, Underline, Formula, Subscript, Superscript] {
            self.item(ui, ctx, c)
        }
        ui.separator();
        for c in [FlushLeft, Centered, FlushRight, Justified, StackedAbove, Automatic] {
            self.item(ui, ctx, c)
        }
        ui.separator();
        for c in [LineSpacing, InterpretChemically, CharacterMap] {
            self.item(ui, ctx, c)
        }
    }
    pub fn font_menu(&mut self, ui: &mut Ui) {
        for q in crate::fonts::QUICK {
            if ui.button(q).clicked() {
                let f = (!crate::fonts::is_default(q)).then(|| q.to_string());
                self.text_op(TextOp::Font(f));
                ui.close_menu()
            }
        }
        ui.separator();
        ScrollArea::vertical().max_height(320.).show(ui, |ui| {
            for f in crate::fonts::families() {
                if ui.button(f).clicked() {
                    let f = (!crate::fonts::is_default(f)).then(|| f.clone());
                    self.text_op(TextOp::Font(f));
                    ui.close_menu()
                }
            }
        });
        ui.separator();
        let ctx = ui.ctx().clone();
        self.item(ui, &ctx, Cmd::Font);
    }
    /// Text items for the atom-label context menu (WP-D wires the menu).
    pub fn atom_text_context(&mut self, ui: &mut Ui, i: usize) {
        if i >= self.doc.atoms.len() {
            return;
        }
        let interpreted = !plain(&self.doc.atoms[i]);
        if ui
            .button(format!("{} Interpret Chemically", if interpreted { "✔" } else { "   " }))
            .clicked()
        {
            self.set_label_interpret(i, !interpreted);
            ui.close_menu()
        }
        let shown = self.doc.atoms[i].label_fmt.show_id;
        if ui
            .button(format!("{} Show Atom ID", if shown { "✔" } else { "   " }))
            .clicked()
        {
            if !self.selection.atoms.contains(&i) {
                self.selection = Default::default();
                self.selection.atoms = vec![i];
            }
            self.toggle_atom_id();
            ui.close_menu()
        }
        ui.menu_button("Font", |ui| self.font_menu(ui));
        ui.menu_button("Alignment", |ui| {
            let ctx = ui.ctx().clone();
            for c in [
                Cmd::FlushLeft,
                Cmd::Centered,
                Cmd::FlushRight,
                Cmd::StackedAbove,
                Cmd::Automatic,
            ] {
                self.item(ui, &ctx, c)
            }
        });
        ui.menu_button("Analysis", |ui| self.analysis_menu(ui));
    }
    /// Text items for the caption context menu (WP-D wires the menu).
    pub fn caption_text_context(&mut self, ui: &mut Ui, i: usize) {
        let Some(note) = self.doc.notes.get(i) else {
            return;
        };
        let interpreted = note.2.interpret;
        let link = note.2.link.clone();
        if ui
            .button(format!("{} Interpret Chemically", if interpreted { "✔" } else { "   " }))
            .clicked()
        {
            self.text_op(TextOp::Interpret);
            ui.close_menu()
        }
        if let Some(l) = link {
            if ui
                .button(format!("{} Auto-update", if l.auto { "✔" } else { "   " }))
                .clicked()
            {
                self.set_auto_update(i, !l.auto);
                ui.close_menu()
            }
        }
        ui.menu_button("Font", |ui| self.font_menu(ui));
        let ctx = ui.ctx().clone();
        self.item(ui, &ctx, Cmd::LineSpacing);
        ui.menu_button("Analysis", |ui| self.analysis_menu(ui));
    }
    /// Size…, Line Spacing…, Font… dialogs and the Character Map window.
    pub fn text_ui(&mut self, ctx: &Context) {
        if let Some(mut size) = self.text_tools.size_dialog {
            let mut keep = true;
            Modal::new(Id::new("text-size")).show(ctx, |ui| {
                ui.heading("Text size");
                ui.add(DragValue::new(&mut size).range(1.0..=512.).speed(0.25).suffix(" pt"));
                ui.horizontal(|ui| {
                    if ui.button("OK").clicked() {
                        self.text_op(TextOp::Size(size));
                        keep = false
                    }
                    if ui.button("Cancel").clicked() || ui.input(|i| i.key_pressed(Key::Escape)) {
                        keep = false
                    }
                });
            });
            self.text_tools.size_dialog = keep.then_some(size);
        }
        if let Some(mut s) = self.text_tools.spacing_dialog {
            let mut keep = true;
            let base = self.doc.style.caption;
            Modal::new(Id::new("line-spacing")).show(ctx, |ui| {
                ui.heading("Line spacing");
                ui.horizontal(|ui| spacing_ui(ui, &mut s, base));
                ui.small("Automatic uses the tallest character of the caption for every line; Variable the tallest of each line.");
                ui.horizontal(|ui| {
                    if ui.button("OK").clicked() {
                        self.text_op(TextOp::Spacing(s));
                        keep = false
                    }
                    if ui.button("Cancel").clicked() || ui.input(|i| i.key_pressed(Key::Escape)) {
                        keep = false
                    }
                });
            });
            self.text_tools.spacing_dialog = keep.then_some(s);
        }
        if let Some(mut q) = self.text_tools.font_dialog.take() {
            let mut keep = true;
            let mut pick = None;
            Modal::new(Id::new("text-font")).show(ctx, |ui| {
                ui.heading("Font");
                ui.add(TextEdit::singleline(&mut q).hint_text("Type to filter"));
                ScrollArea::vertical().max_height(300.).show(ui, |ui| {
                    let lower = q.to_lowercase();
                    for f in crate::fonts::families()
                        .iter()
                        .filter(|f| f.to_lowercase().contains(&lower))
                    {
                        if ui.selectable_label(false, f).clicked() {
                            pick = Some(f.clone())
                        }
                    }
                });
                if ui.button("Cancel").clicked() || ui.input(|i| i.key_pressed(Key::Escape)) {
                    keep = false
                }
            });
            if let Some(f) = pick {
                self.text_op(TextOp::Font((!crate::fonts::is_default(&f)).then_some(f)));
                keep = false
            }
            if keep {
                self.text_tools.font_dialog = Some(q)
            }
        }
        self.charmap_ui(ctx);
    }
}

fn set_interpret(d: &mut Doc, i: usize, on: bool) {
    let was_plain = plain(&d.atoms[i]);
    if on != was_plain {
        return;
    }
    if on {
        d.atoms[i].label_fmt.plain = false;
        let text = d.atoms[i].e.clone();
        d.set_label(i, &text);
    } else {
        let text = display_text(d, i);
        let a = &mut d.atoms[i];
        a.e = text;
        a.q = 0;
        a.fixed_h = None;
        a.isotope = 0;
        a.label_fmt.plain = true;
    }
}
