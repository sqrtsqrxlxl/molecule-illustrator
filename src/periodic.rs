use crate::{
    editor::{Editor, Tool},
    elements::{ELEMENTS, NAMES},
    isotopes::{estimated, nuclides},
    model::element,
    render::{BLUE, INK},
};
use eframe::egui::*;

#[derive(Default)]
pub struct Picker {
    pub open: bool,
    pub chosen: usize,
    pub isotope: u16,
    pub query: String,
    focus: bool,
    /// Element whose Color by Element colour is being edited (double-click).
    pub edit_color: Option<usize>,
}

// One-based column and row. The two detached rows are offset below group 3.
pub fn cell(z: usize) -> (usize, usize) {
    match z {
        1 => (1, 1),
        2 => (18, 1),
        3..=4 => (z - 2, 2),
        5..=10 => (z + 8, 2),
        11..=12 => (z - 10, 3),
        13..=18 => (z, 3),
        19..=36 => (z - 18, 4),
        37..=54 => (z - 36, 5),
        55..=56 => (z - 54, 6),
        57..=71 => (z - 54, 8),
        72..=86 => (z - 68, 6),
        87..=88 => (z - 86, 7),
        89..=103 => (z - 86, 9),
        104..=118 => (z - 100, 7),
        _ => unreachable!(),
    }
}
fn block(z: usize) -> usize {
    let (x, y) = cell(z);
    if y >= 8 {
        3
    } else if x <= 2 || z == 2 {
        0
    } else if x >= 13 {
        1
    } else {
        2
    }
}
const TINT: [Color32; 4] = [
    Color32::from_rgb(210, 232, 255),
    Color32::from_rgb(201, 240, 229),
    Color32::from_rgb(255, 230, 199),
    Color32::from_rgb(234, 221, 255),
];
fn isotope_query(query: &str) -> Option<(&str, u16)> {
    let q = query.trim();
    let n = q.bytes().take_while(u8::is_ascii_digit).count();
    let (name, mass) = if n > 0 && n < q.len() {
        (&q[n..], &q[..n])
    } else {
        q.split_once('-')?
    };
    let mass = mass.trim().parse::<u16>().ok()?;
    (mass > 0 && !name.trim().is_empty()).then_some((name.trim(), mass))
}
fn matches_query(i: usize, query: &str) -> bool {
    let (s, z, ..) = ELEMENTS[i];
    if let Some((name, n)) = isotope_query(query) {
        return z != 0
            && (s.eq_ignore_ascii_case(name) || NAMES[z].eq_ignore_ascii_case(name))
            && crate::isotopes::isotope_mass(s, n).is_some();
    }
    let q = query.trim().to_ascii_lowercase();
    z != 0
        && (q.is_empty()
            || z.to_string() == q
            || s.to_ascii_lowercase().starts_with(&q)
            || NAMES[z].to_ascii_lowercase().starts_with(&q)
            || [(13, "aluminum"), (16, "sulphur"), (55, "cesium")]
                .iter()
                .any(|&(k, name)| z == k && name.starts_with(&q)))
}
impl Picker {
    fn choose(&mut self, i: usize) {
        if self.chosen != i {
            self.chosen = i;
            self.isotope = 0
        }
    }
    pub fn search(&mut self) -> bool {
        if self.query.trim().is_empty() {
            return true;
        }
        let found = (0..ELEMENTS.len())
            .filter(|&i| matches_query(i, &self.query))
            .min_by_key(|&i| {
                let (s, z, ..) = ELEMENTS[i];
                (!s.eq_ignore_ascii_case(self.query.trim()), z)
            });
        if let Some(i) = found {
            self.choose(i);
            self.isotope = isotope_query(&self.query).map_or(0, |(_, n)| n);
            true
        } else {
            false
        }
    }
    fn grid(&mut self, ui: &mut Ui) {
        let w = (ui.available_width() / 18.).floor().clamp(32., 46.);
        let h = (ui.ctx().screen_rect().height() * 0.064).clamp(30., 44.);
        let (rect, _) = ui.allocate_exact_size(vec2(w * 18., h * 9. + 10.), Sense::hover());
        let corner = |x: usize, y: usize| {
            rect.min
                + vec2(
                    (x - 1) as f32 * w,
                    (y - 1) as f32 * h + if y >= 8 { 10. } else { 0. },
                )
        };
        for (row, s) in [(6, "57–71"), (7, "89–103")] {
            ui.painter().text(
                corner(3, row) + vec2(w, h) * 0.5,
                Align2::CENTER_CENTER,
                s,
                FontId::proportional(10.),
                INK,
            );
        }
        for (i, &(s, z, _, weight)) in ELEMENTS.iter().enumerate() {
            if z == 0 {
                continue;
            }
            let (x, y) = cell(z);
            let r = Rect::from_min_size(corner(x, y), vec2(w, h)).shrink(1.);
            let resp = ui.interact(r, ui.id().with(z), Sense::click());
            if resp.clicked() {
                self.choose(i);
                self.query.clear()
            }
            if resp.double_clicked() {
                self.edit_color = Some(i)
            }
            let active = self.chosen == i;
            let matched = matches_query(i, &self.query);
            let color = if active {
                BLUE
            } else if !matched {
                Color32::from_gray(239)
            } else {
                TINT[block(z)]
            };
            let ink = if active {
                Color32::WHITE
            } else if matched {
                INK
            } else {
                Color32::GRAY
            };
            let painter = ui.painter();
            painter.rect_filled(r, 4., color);
            if resp.hovered() {
                painter.rect_stroke(r, 4., Stroke::new(1.8, BLUE), StrokeKind::Inside);
            }
            painter.text(
                r.left_top() + vec2(3., 1.),
                Align2::LEFT_TOP,
                z.to_string(),
                FontId::proportional(10.),
                ink,
            );
            painter.text(
                r.center() + vec2(0., 4.),
                Align2::CENTER_CENTER,
                s,
                FontId::proportional(16.),
                ink,
            );
            if let Some([cr, cg, cb]) = crate::colors::element_rgb(s) {
                painter.circle_filled(
                    r.right_top() + vec2(-6., 6.),
                    3.5,
                    Color32::from_rgb(cr, cg, cb),
                );
            }
            let mass = if weight > 0. {
                format!("{weight} g/mol")
            } else {
                "Choose an isotope for mass".into()
            };
            resp.on_hover_text(format!("{} · {z}\n{mass}", NAMES[z]));
        }
        if let Some(i) = self.edit_color {
            let s = ELEMENTS[i].0;
            ui.horizontal(|ui| {
                ui.label(format!("Color by Element for {s}:"));
                let mut rgb = crate::colors::element_rgb(s).unwrap_or([0, 0, 0]);
                if ui.color_edit_button_srgb(&mut rgb).changed() {
                    crate::colors::set_element_rgb(s, rgb)
                }
                if ui.button("Default").clicked() {
                    crate::colors::reset_element_rgb(s)
                }
                if ui.button("Done").clicked() {
                    self.edit_color = None
                }
            });
        } else {
            ui.small("Double-click an element to set its Color by Element colour.");
        }
        let (_, z, v, weight) = ELEMENTS[self.chosen];
        let at = corner(4, 1) + vec2(5., 4.);
        ui.painter().text(
            at,
            Align2::LEFT_TOP,
            format!("{}     {}   {}", z, NAMES[z], ELEMENTS[self.chosen].0),
            FontId::proportional(21.),
            INK,
        );
        let symbol = ELEMENTS[self.chosen].0;
        let mass = if let Some(m) = crate::isotopes::isotope_mass(symbol, self.isotope) {
            let note = if estimated(symbol, self.isotope) {
                " (estimate)"
            } else {
                ""
            };
            format!("{}{symbol}    {m:.7} Da{note}", self.isotope)
        } else if weight == 0. {
            "No standard atomic weight".into()
        } else {
            format!("Atomic weight   {weight}")
        };
        ui.painter().text(
            at + vec2(0., 25.),
            Align2::LEFT_TOP,
            mass,
            FontId::proportional(13.),
            BLUE,
        );
        ui.painter().text(
            at + vec2(0., 44.),
            Align2::LEFT_TOP,
            if v == 0 {
                "Hydrogens must be drawn explicitly"
            } else {
                "Simple implicit hydrogen model"
            },
            FontId::proportional(12.),
            INK,
        );
    }
}
pub fn isotope_list(ui: &mut Ui, s: &str, current: u16, edit: &mut Option<u16>) {
    let data = nuclides(s);
    ui.small("Mass (Da)  ·  abundance  ·  * estimated mass");
    ScrollArea::vertical()
        .max_height(235.)
        .id_salt(("isotopes", s))
        .show(ui, |ui| {
            for natural in [true, false] {
                if !natural {
                    ui.separator();
                    ui.small("No representative abundance");
                }
                for &(n, m, f) in data.iter().filter(|x| (x.2 > 0.) == natural) {
                    let star = if estimated(s, n) { "*" } else { "" };
                    let abundance = if natural {
                        format!("    {:.5}%", f * 100.)
                    } else {
                        String::new()
                    };
                    if ui
                        .selectable_label(
                            current == n,
                            format!("{n}{s}    {m:.7}{star}{abundance}"),
                        )
                        .clicked()
                    {
                        *edit = Some(n)
                    }
                }
            }
        });
}
impl Editor {
    pub fn open_table(&mut self) {
        let (chosen, isotope) = if let Some(&i) = self.selection.atoms.first() {
            let a = &self.doc.atoms[i];
            (element(&a.e).unwrap_or(2), a.isotope)
        } else {
            match self.tool {
                Tool::Atom(i) => (i, 0),
                Tool::Labeled(i, n) => (i, n),
                _ => (2, 0),
            }
        };
        self.periodic = Picker {
            open: true,
            focus: true,
            chosen: if ELEMENTS[chosen].1 == 0 { 2 } else { chosen },
            isotope,
            ..Default::default()
        };
        self.start = None;
    }
    pub fn use_element(&mut self, replace: bool) {
        let i = self.periodic.chosen;
        let n = self.periodic.isotope;
        if replace {
            let mut d = self.doc.clone();
            for &j in &self.selection.atoms {
                d.atoms[j].relabel(ELEMENTS[i].0);
                d.atoms[j].isotope = n;
            }
            self.change(d);
            self.tool = Tool::Select;
        } else {
            self.tool = if n == 0 {
                Tool::Atom(i)
            } else {
                Tool::Labeled(i, n)
            };
            self.selection = Default::default();
        }
        self.periodic.open = false;
    }
    pub fn periodic_ui(&mut self, ctx: &Context) {
        if !self.periodic.open {
            return;
        }
        let p = &mut self.periodic;
        let mut apply = None;
        Modal::new(Id::new("periodic_table")).show(ctx, |ui| {
            ui.set_width((ctx.screen_rect().width() - 65.).clamp(640., 828.));
            let mut valid = true;
            ui.horizontal(|ui| {
                ui.heading("Periodic table");
                let field = ui.add(
                    TextEdit::singleline(&mut p.query)
                        .hint_text("Name, symbol, number or 65Cu")
                        .desired_width(240.),
                );
                if p.focus {
                    field.request_focus();
                    p.focus = ui.is_sizing_pass()
                }
                if field.changed() {
                    p.search();
                }
                valid = matches_query(p.chosen, &p.query);
                if !valid {
                    ui.label("No match");
                }
                ui.with_layout(Layout::right_to_left(Align::Center), |ui| {
                    for (i, name) in ["s", "p", "d", "f"].into_iter().enumerate().rev() {
                        ui.label(
                            RichText::new(format!(" {name} "))
                                .background_color(TINT[i])
                                .strong(),
                        );
                    }
                    ui.small("Block");
                });
            });
            ui.add_space(6.);
            p.grid(ui);
            ui.separator();
            let s = ELEMENTS[p.chosen].0;
            ui.horizontal_wrapped(|ui| {
                let label = if p.isotope == 0 {
                    format!("{s} · No isotope label")
                } else {
                    format!("{}{s}", p.isotope)
                };
                ComboBox::from_id_salt("isotope_choice")
                    .width(165.)
                    .selected_text(label)
                    .show_ui(ui, |ui| {
                        let mut edit = None;
                        if ui
                            .selectable_label(p.isotope == 0, "No isotope label")
                            .clicked()
                        {
                            edit = Some(0)
                        }
                        isotope_list(ui, s, p.isotope, &mut edit);
                        if let Some(n) = edit {
                            p.isotope = n;
                            p.query.clear();
                            ui.close_menu()
                        }
                    });
                if ui.add_enabled(valid, Button::new("Draw element")).clicked()
                    || valid && ctx.input(|i| i.key_pressed(Key::Enter))
                {
                    apply = Some(false)
                }
                let count = self.selection.atoms.len();
                if ui
                    .add_enabled(
                        valid && count > 0,
                        Button::new(format!("Replace selected ({count})")),
                    )
                    .clicked()
                {
                    apply = Some(true)
                }
                if ui.button("Cancel").clicked() || ctx.input(|i| i.key_pressed(Key::Escape)) {
                    p.open = false
                }
            });
        });
        if let Some(replace) = apply {
            self.use_element(replace)
        }
    }
}
