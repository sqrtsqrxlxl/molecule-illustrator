#![windows_subsystem = "windows"]
mod amounts;
mod analysis;
mod arrows;
mod atoms;
mod captions;
mod catalog;
mod cdx;
mod editor;
mod elements;
mod figures;
mod files;
mod isotopes;
mod layout;
mod mapping;
mod model;
mod numbering;
mod periodic;
mod reaction;
mod render;
mod rxn;
mod selection;
mod smiles;
mod style;
mod templates;
mod workspace;
use editor::{Editor, Tool::*};
use eframe::egui::*;
use model::{Doc, ELEMENTS};
use render::*;
use rfd::FileDialog;
use std::{fs, path::PathBuf};
fn main() -> eframe::Result<()> {
    let options = eframe::NativeOptions {
        viewport: ViewportBuilder::default()
            .with_inner_size([1220., 745.])
            .with_min_inner_size([980., 680.]),
        ..Default::default()
    };
    eframe::run_native(
        "Bondpaper",
        options,
        Box::new(|cc| {
            let mut style = Style {
                visuals: Visuals::light(),
                ..Default::default()
            };
            style.visuals.panel_fill = Color32::from_rgb(245, 248, 252);
            style.visuals.selection.bg_fill = BLUE;
            style.visuals.selection.stroke.color = Color32::WHITE;
            style.visuals.widgets.inactive.weak_bg_fill = Color32::from_rgb(231, 237, 245);
            style.spacing.button_padding = vec2(9., 6.);
            cc.egui_ctx.set_style(style);
            captions::install(&cc.egui_ctx);
            let mut app = workspace::Workspace::new();
            for p in std::env::args_os().skip(1) {
                app.open(p.into())
            }
            Ok(Box::new(app))
        }),
    )
}
fn atomic_save(p: &std::path::Path, bytes: &[u8]) -> files::Result<()> {
    let ext = p.extension().unwrap_or_default().to_string_lossy();
    let tmp = p.with_extension(format!("{ext}.{}.tmp", std::process::id()));
    let mut f = fs::File::create_new(&tmp).map_err(|e| e.to_string())?;
    use std::io::Write;
    let result = f.write_all(bytes).and_then(|_| f.sync_all());
    drop(f);
    if let Err(e) = result.and_then(|_| fs::rename(&tmp, p)) {
        let _ = fs::remove_file(tmp);
        return Err(e.to_string());
    }
    Ok(())
}
impl Editor {
    fn load(&mut self, path: PathBuf) -> files::Result<()> {
        let ext = path
            .extension()
            .unwrap_or_default()
            .to_string_lossy()
            .to_lowercase();
        let d = if ext == "cdx" {
            Doc::from_cdx(&fs::read(&path).map_err(|e| e.to_string())?)?
        } else {
            Doc::parse(&fs::read_to_string(&path).map_err(|e| e.to_string())?, &ext)?
        };
        *self = Self {
            saved: d.clone(),
            doc: d,
            fit: true,
            source: Some(path.clone()),
            path: (ext == "bond").then_some(path),
            status: if ext == "sdf" {
                "2D only • SDF metadata omitted".into()
            } else if ext == "bond" {
                "Opened project".into()
            } else {
                "Imported geometry • Check labels and valences".into()
            },
            ..Default::default()
        };
        Ok(())
    }
    fn write(&mut self, ext: &str, save_as: bool) -> files::Result<bool> {
        let bytes = if ext == "pdf" {
            self.doc.pdf(self.colors)?
        } else if ext == "png" {
            self.doc
                .raster(self.colors, self.doc.style.png_scale, false)?
                .encode_png()
                .map_err(|e| e.to_string())?
        } else if ext == "cdx" {
            self.doc.to_cdx()?
        } else {
            match ext {
                "svg" => self.doc.svg(self.colors),
                "mol" => self.doc.to_mol()?,
                "rxn" => self.doc.to_rxn()?,
                "sdf" => self.doc.to_sdf()?,
                "smi" => self.doc.smiles()?,
                "cdxml" => {
                    self.doc.check_unmapped()?;
                    if !self.doc.figures.is_empty() {
                        return Err(
                            "Use a project or drawing export to preserve illustrations".into()
                        );
                    }
                    self.doc.cdxml()
                }
                _ => serde_json::to_string_pretty(&self.doc).map_err(|e| e.to_string())?,
            }
            .into_bytes()
        };
        let old = if !save_as && ext == "bond" {
            self.path.clone()
        } else {
            None
        };
        let Some(mut p) = old.or_else(|| {
            FileDialog::new()
                .add_filter(ext, &[ext])
                .set_file_name(format!("Structure.{ext}"))
                .save_file()
        }) else {
            return Ok(false);
        };
        if p.extension().is_none() {
            p.set_extension(ext);
            if p.exists() {
                return Err("File exists. Select it explicitly to overwrite.".into());
            }
        }
        if !p.extension().unwrap_or_default().eq_ignore_ascii_case(ext) {
            return Err(format!("Choose a .{ext} filename"));
        }
        atomic_save(&p, &bytes)?;
        self.status = format!("Saved {}", p.file_name().unwrap().to_string_lossy());
        if self.doc.atoms.iter().any(|a| !a.number.empty()) {
            if matches!(ext, "smi" | "mol" | "sdf" | "rxn") {
                self.status += " · Atom numbers omitted";
            } else if matches!(ext, "cdxml" | "cdx")
                && self.doc.atoms.iter().any(|a| a.number.offset.is_some())
            {
                self.status += " · Number positions reset";
            }
        }
        if ext == "bond" {
            self.source = None;
            self.path = Some(p);
            self.saved = self.doc.clone()
        }
        Ok(true)
    }
    fn save(&mut self, ext: &str, save_as: bool) -> bool {
        match self.write(ext, save_as) {
            Ok(v) => v,
            Err(e) => {
                self.error = Some(e);
                false
            }
        }
    }
    fn request(&mut self, cmd: &'static str, _: &Context) {
        if cmd == "Close" && self.doc != self.saved {
            self.pending = Some(cmd)
        } else {
            self.command = Some(cmd)
        }
    }
    fn run(&mut self, cmd: &'static str, _: &Context) {
        self.pending = None;
        self.command = Some(cmd)
    }
    fn keys(&mut self, c: &Context) {
        if c.wants_keyboard_input() {
            return;
        }
        let key = |k| c.input(|i| i.key_pressed(k));
        if c.input(|i| i.modifiers.command) {
            if key(Key::D) && self.selection.len() != 0 {
                self.copy();
                self.paste()
            }
            if key(Key::P) {
                self.open_table();
                return;
            }
            if key(Key::W) {
                self.request("Close", c)
            }
            if key(Key::S) {
                self.save("bond", c.input(|i| i.modifiers.shift));
            }
            if key(Key::O) {
                self.request("Open", c)
            }
            if key(Key::N) {
                self.request("New", c)
            }
            if key(Key::Z) {
                self.history(!c.input(|i| i.modifiers.shift))
            }
            if key(Key::Y) {
                self.history(false)
            }
            if key(Key::A) {
                self.tool = Select;
                self.select_all()
            }
            if c.input(|i| {
                i.events
                    .iter()
                    .any(|e| matches!(e, Event::Copy | Event::Cut))
            }) || key(Key::C)
                || key(Key::X)
            {
                self.copy();
                if key(Key::X) || c.input(|i| i.events.contains(&Event::Cut)) {
                    self.delete()
                }
            }
            if key(Key::V) || c.input(|i| i.events.iter().any(|e| matches!(e, Event::Paste(_)))) {
                self.paste()
            }
        } else {
            let pressed = c.input(|i| {
                i.events.iter().find_map(|e| {
                    if let Event::Key {
                        key,
                        pressed: true,
                        modifiers,
                        ..
                    } = e
                    {
                        Some((*key, modifiers.shift))
                    } else {
                        None
                    }
                })
            });
            if let Some((k, shift)) = pressed {
                if self.hotkey(k, shift) {
                    return;
                }
            }
            for (k, t) in [
                (Key::Escape, Select),
                (Key::L, Lasso),
                (Key::Num1, Draw(1)),
                (Key::Num2, Draw(2)),
                (Key::Num3, Draw(3)),
                (Key::B, Ring(6, true)),
                (Key::Num6, Ring(6, false)),
                (Key::E, Erase),
                (Key::T, Text),
                (Key::A, Arrow),
                (Key::C, Atom(2)),
                (Key::N, Atom(3)),
                (Key::O, Atom(4)),
                (Key::S, Atom(8)),
                (Key::F, Atom(5)),
            ] {
                if key(k) {
                    self.start = None;
                    self.tool = t;
                    self.selection = Default::default()
                }
            }
            for (k, v) in [
                (Key::ArrowUp, vec2(0., -1.)),
                (Key::ArrowDown, vec2(0., 1.)),
                (Key::ArrowLeft, vec2(-1., 0.)),
                (Key::ArrowRight, vec2(1., 0.)),
            ] {
                if key(k) {
                    self.nudge(
                        v * if c.input(|i| i.modifiers.shift) {
                            10.
                        } else {
                            1.
                        },
                    )
                }
            }
            if key(Key::Delete) || key(Key::Backspace) {
                self.delete()
            }
            if key(Key::Home) {
                self.fit = true
            }
        }
    }
    fn palette(&mut self, ui: &mut Ui) {
        ui.spacing_mut().item_spacing = vec2(5., 5.);
        for (title, tools) in [
            (
                "EDIT",
                vec![
                    Select,
                    Erase,
                    Pan,
                    Text,
                    Lasso,
                    Figure(figures::FigureKind::Rectangle),
                ],
            ),
            (
                "BONDS",
                vec![
                    Draw(1),
                    Draw(2),
                    Draw(3),
                    Chain,
                    Draw(4),
                    Draw(5),
                    Draw(6),
                    Draw(7),
                    Draw(8),
                    Draw(9),
                ],
            ),
            (
                "RINGS",
                vec![
                    Ring(6, true),
                    Ring(6, false),
                    Ring(5, false),
                    Ring(3, false),
                    Ring(4, false),
                    Ring(7, false),
                    Ring(8, false),
                    Arrow,
                ],
            ),
            ("CHARGE", vec![Charge(1), Charge(-1)]),
            (
                "ILLUSTRATION",
                figures::FigureKind::ALL
                    .iter()
                    .copied()
                    .map(Figure)
                    .collect(),
            ),
        ] {
            ui.add_space(6.);
            ui.label(
                RichText::new(title)
                    .size(11.)
                    .strong()
                    .color(Color32::from_gray(100)),
            );
            for pair in tools.chunks(2) {
                ui.horizontal(|ui| {
                    for &t in pair {
                        let quick = title == "EDIT" && matches!(t, Figure(_));
                        let active = if quick {
                            matches!(self.tool, Figure(_))
                        } else {
                            self.tool == t
                        };
                        let (r, resp) = ui.allocate_exact_size(vec2(72., 43.), Sense::click());
                        let p = ui.painter();
                        let color = if active { BLUE } else { INK };
                        p.rect_filled(
                            r,
                            5.,
                            if active {
                                Color32::from_rgb(216, 232, 255)
                            } else if resp.hovered() {
                                Color32::from_rgb(227, 234, 244)
                            } else {
                                Color32::TRANSPARENT
                            },
                        );
                        let o = r.center() - vec2(0., 7.);
                        match t {
                            Figure(k) => {
                                let mut pen = figures::Pen::default();
                                if active {
                                    pen.rgb = [26, 95, 205]
                                }
                                let end = if k == figures::FigureKind::Line {
                                    vec2(34., -18.)
                                } else {
                                    vec2(32., 19.)
                                };
                                for m in figures::Figure::new(k, -end * 0.5, end * 0.5, pen).marks()
                                {
                                    m.draw(p, o, 1., active)
                                }
                            }
                            Lasso => {
                                let pts = (0..=32)
                                    .map(|i| {
                                        let t = i as f32 * std::f32::consts::TAU / 32.;
                                        o + vec2(13. * t.cos(), 8. * t.sin())
                                    })
                                    .collect::<Vec<_>>();
                                p.extend(Shape::dashed_line(&pts, Stroke::new(1.6, color), 4., 2.));
                                p.line_segment(
                                    [o + vec2(6., 7.), o + vec2(13., 12.)],
                                    Stroke::new(1.5, color),
                                );
                            }
                            Ring(n, ar) => {
                                let mut d = Doc::default();
                                d.ring(Vec2::ZERO, n, ar);
                                let scale = 0.42 * (std::f32::consts::PI / n as f32).sin();
                                for m in d.marks(false) {
                                    m.draw(p, o, scale, active);
                                }
                                let pts = (0..n)
                                    .map(|i| {
                                        o + Vec2::angled(
                                            i as f32 * std::f32::consts::TAU / n as f32
                                                - std::f32::consts::FRAC_PI_2,
                                        ) * 10.
                                    })
                                    .collect();
                                p.add(Shape::closed_line(pts, Stroke::new(1.35, color)));
                            }
                            Draw(k) => {
                                let mut d = Doc::default();
                                d.add(vec2(-20., 10.), "C");
                                d.add(vec2(20., -10.), "C");
                                d.link(0, 1, k);
                                for m in d.marks(false) {
                                    m.draw(p, o, 0.69, active)
                                }
                            }
                            Arrow => {
                                p.arrow(o - vec2(15., 0.), vec2(30., 0.), Stroke::new(1.6, color));
                            }
                            Pan => {
                                for v in [vec2(12., 0.), vec2(0., 11.)] {
                                    p.arrow(o, v, Stroke::new(1.5, color));
                                    p.arrow(o, -v, Stroke::new(1.5, color));
                                }
                            }
                            Chain => {
                                p.add(Shape::line(
                                    vec![
                                        o + vec2(-17., 5.),
                                        o + vec2(-8., -5.),
                                        o + vec2(4., 5.),
                                        o + vec2(15., -5.),
                                    ],
                                    Stroke::new(1.6, color),
                                ));
                            }
                            _ => {
                                p.text(
                                    o,
                                    Align2::CENTER_CENTER,
                                    match t {
                                        Select => "↖",
                                        Erase => "×",
                                        Text => "T",

                                        Charge(1) => "+",
                                        _ => "−",
                                    },
                                    FontId::proportional(21.),
                                    color,
                                );
                            }
                        }
                        p.text(
                            r.center() + vec2(0., 11.),
                            Align2::CENTER_CENTER,
                            if quick { "Shapes" } else { t.name() },
                            FontId::proportional(12.),
                            color,
                        );
                        if resp.clicked() {
                            self.tool = t;
                            self.selection = Default::default()
                        }
                    }
                });
            }
        }
    }
}
impl Editor {
    fn draw_ui(&mut self, ctx: &Context) {
        let dirty = self.doc != self.saved;
        if self.pending.is_none()
            && self.error.is_none()
            && self.smiles_input.is_none()
            && self.caption.is_none()
            && !self.periodic.open
        {
            self.keys(ctx)
        }
        let name = self.filename();
        ctx.send_viewport_cmd(ViewportCommand::Title(format!(
            "{}{}   —   Bondpaper",
            name,
            if dirty { " *" } else { "" }
        )));
        TopBottomPanel::top("header").show(ctx, |ui| {
            ui.add_space(5.);
            ui.horizontal(|ui| {
                ui.label(RichText::new("Bondpaper").size(21.).strong().color(BLUE));
                ui.add_space(12.);
                for cmd in ["New", "Open"] {
                    if ui.button(cmd).clicked() {
                        self.request(cmd, ctx)
                    }
                }
                if ui.button("Save").clicked() {
                    self.save("bond", false);
                }
                ui.menu_button("Export", |ui| {
                    for (label, ext) in [
                        ("Save project as…", "bond"),
                        ("CDXML (.cdxml)", "cdxml"),
                        ("CDX (.cdx)", "cdx"),
                        ("MDL Molfile", "mol"),
                        ("Reaction (.rxn)", "rxn"),
                        ("SDF by molecule", "sdf"),
                        ("SMILES", "smi"),
                        ("SVG drawing", "svg"),
                        ("Transparent PNG", "png"),
                        ("PDF page", "pdf"),
                    ] {
                        if ui.button(label).clicked() {
                            ui.close_menu();
                            self.save(ext, true);
                        }
                    }
                });
                ui.separator();
                if ui
                    .add_enabled(!self.undo.is_empty(), Button::new("Undo"))
                    .clicked()
                {
                    self.history(true)
                }
                if ui
                    .add_enabled(!self.redo.is_empty(), Button::new("Redo"))
                    .clicked()
                {
                    self.history(false)
                }
                ui.menu_button("Style", |ui| self.style_menu(ui));
                ui.menu_button("Edit", |ui| {
                    ui.add_enabled_ui(self.selection.len() > 0, |ui| {
                        ui.menu_button("Enclose selection", |ui| {
                            for k in &figures::FigureKind::ALL[1..7] {
                                if ui.button(k.name()).clicked() {
                                    self.enclose(*k);
                                    ui.close_menu()
                                }
                            }
                        });
                    });
                    if ui.button("Clean up structure").clicked() {
                        let mut d = self.doc.clone();
                        match d.cleanup(&self.selection.atoms) {
                            Ok(()) => self.change(d),
                            Err(e) => self.error = Some(e),
                        }
                        ui.close_menu()
                    }
                    if ui.button("Copy as image").clicked() {
                        match self.doc.raster(self.colors, 3, true) {
                            Ok(b) => {
                                ctx.copy_image(ColorImage::from_rgba_unmultiplied(
                                    [b.width() as usize, b.height() as usize],
                                    b.data(),
                                ));
                                self.status = "Copied image".into()
                            }
                            Err(e) => self.error = Some(e),
                        }
                        ui.close_menu()
                    }
                    if ui.button("Copy as SMILES").clicked() {
                        match self.doc.smiles() {
                            Ok(s) => ctx.copy_text(s),
                            Err(e) => self.error = Some(e),
                        }
                        ui.close_menu()
                    }
                    if ui.button("Insert SMILES…").clicked() {
                        self.smiles_input = Some(String::new());
                        ui.close_menu()
                    }
                    for cmd in [
                        "Select all",
                        "Copy",
                        "Paste",
                        "Delete selection",
                        "Rotate 30°",
                        "Mirror horizontally",
                    ] {
                        if ui.button(cmd).clicked() {
                            match cmd {
                                "Select all" => {
                                    self.tool = Select;
                                    self.select_all()
                                }
                                "Copy" => self.copy(),
                                "Paste" => self.paste(),
                                "Delete selection" => self.delete(),
                                "Rotate 30°" => self.transform(std::f32::consts::PI / 6., false),
                                _ => self.transform(0., true),
                            }
                            ui.close_menu()
                        }
                    }
                });
                ui.with_layout(Layout::right_to_left(Align::Center), |ui| {
                    if ui.button("Fit").clicked() {
                        self.fit = true
                    }
                    if ui.button("+").clicked() {
                        self.zoom = (self.zoom * 1.2).min(5.)
                    }
                    if ui.button(format!("{:.0}%", self.zoom * 100.)).clicked() {
                        self.zoom = 1.
                    }
                    if ui.button("−").clicked() {
                        self.zoom = (self.zoom / 1.2).max(0.1)
                    }
                    if ui
                        .toggle_value(&mut self.analysis_open, "Analyze")
                        .changed()
                        && !self.doc.atoms.is_empty()
                    {
                        self.fit = true
                    }
                    ui.checkbox(&mut self.grid, "Grid");
                    ui.checkbox(&mut self.snap, "Snap");
                    ui.checkbox(&mut self.colors, "Color");
                });
            });
            ui.add_space(4.);
            ui.separator();
            ui.horizontal_wrapped(|ui| {
                ui.strong("Atoms");
                for (i, e) in ELEMENTS.iter().take(18).enumerate() {
                    if ui
                        .add_sized(
                            [32., 26.],
                            Button::new(RichText::new(e.0).color(color(e.0)).strong())
                                .selected(self.tool == Atom(i)),
                        )
                        .clicked()
                    {
                        self.tool = Atom(i);
                        self.selection = Default::default()
                    }
                }
                if ui
                    .button("Table")
                    .on_hover_text("Periodic table (Ctrl+P)")
                    .clicked()
                {
                    self.open_table()
                }
                ui.menu_button("Atom", |ui| self.atom_menu(ui));
                ui.menu_button("Isotope", |ui| self.isotope_menu(ui));
                if ui
                    .selectable_label(self.tool == Number, "Numbers")
                    .clicked()
                {
                    self.start_numbering()
                }
                ui.menu_button("Map", |ui| self.map_menu(ui));
                ui.menu_button("More", |ui| {
                    for (i, e) in ELEMENTS.iter().enumerate().skip(18).take(3) {
                        if ui.button(e.0).clicked() {
                            self.tool = Atom(i);
                            self.selection = Default::default();
                            ui.close_menu()
                        }
                    }
                });
                if ui.button("Templates").clicked() {
                    self.library.open = true;
                    self.library.reload()
                }
                if self.tool == Template {
                    ui.label(&self.library.name);
                }
                if self.tool == Text {
                    ui.small("Click to add or edit a caption");
                }
            });
            ui.add_space(4.);
        });
        if self.tool == Number {
            TopBottomPanel::top("numbering").show(ctx, |ui| self.number_ui(ui));
        }
        if matches!(self.tool, Figure(_)) || !self.selection.figures.is_empty() {
            TopBottomPanel::top("illustrations").show(ctx, |ui| self.figure_options(ui));
        }
        if self.tool == Arrow || !self.selection.arrows.is_empty() {
            TopBottomPanel::top("arrows").show(ctx, |ui| {
                ui.horizontal(|ui| {
                    ui.strong("Arrow");
                    self.arrow_options(ui);
                });
            });
        }
        TopBottomPanel::bottom("info").show(ctx, |ui| {
            ui.add_space(3.);
            ui.horizontal(|ui| {
                if let Labeled(i, n) = self.tool {
                    ui.colored_label(BLUE, format!("{n}{}", ELEMENTS[i].0));
                } else {
                    ui.colored_label(BLUE, self.tool.name());
                }
                ui.separator();
                ui.label(format!(
                    "{} atoms   {} bonds   {} selected",
                    self.doc.atoms.len(),
                    self.doc.bonds.len(),
                    self.selection.len()
                ));
                ui.separator();
                ui.label(&self.status);
                if !self.doc.atoms.is_empty() {
                    let (f, m) = self.doc.summary();
                    ui.with_layout(Layout::right_to_left(Align::Center), |ui| {
                        ui.label(m);
                        ui.strong(f);
                    });
                }
            });
            ui.add_space(3.);
        });
        SidePanel::left("tools").exact_width(165.).resizable(false).show(ctx,|ui|{ScrollArea::vertical().show(ui,|ui|{self.palette(ui);ui.separator();ui.small("Alt   Free angle & length\nSpace   Pan\nRight click   Erase\nEsc   Select\nHome   Fit drawing");});});
        if self.analysis_open {
            SidePanel::right("analysis")
                .default_width(270.)
                .width_range(195.0..=330.)
                .show(ctx, |ui| {
                    ScrollArea::vertical().show(ui, |ui| self.inspect(ui));
                });
        }
        CentralPanel::default()
            .frame(Frame::NONE)
            .show(ctx, |ui| self.canvas(ui));
        self.library_ui(ctx);
        self.caption_ui(ctx);
        self.periodic_ui(ctx);
        if self.error.is_none() && self.smiles_input.is_some() {
            Modal::new(Id::new("smi")).show(ctx, |ui| {
                ui.heading("Insert SMILES");
                let text = self.smiles_input.as_mut().unwrap();
                ui.add(TextEdit::singleline(text).desired_width(380.));
                ui.label("Example   CC(=O)Oc1ccccc1C(=O)O");
                ui.horizontal(|ui| {
                    if ui.button("Insert").clicked() {
                        match Doc::from_smiles(self.smiles_input.as_ref().unwrap()) {
                            Ok(mut d) => {
                                let delta = self.doc.bounds().1.x - d.bounds().0.x + 60.;
                                for atom in &mut d.atoms {
                                    atom.p.x += delta
                                }
                                for arrow in &mut d.arrows {
                                    arrow.0.x += delta;
                                    arrow.1.x += delta;
                                }
                                let saved = std::mem::replace(&mut self.clip, d);
                                self.paste();
                                self.clip = saved;
                                self.fit = true;
                                self.smiles_input = None
                            }
                            Err(e) => self.error = Some(e),
                        }
                    }
                    if ui.button("Cancel").clicked() {
                        self.smiles_input = None
                    }
                });
            });
        }
        if let Some(e) = self.error.clone() {
            Modal::new(Id::new("error")).show(ctx, |ui| {
                ui.heading("File error");
                ui.label(e);
                if ui.button("OK").clicked() {
                    self.error = None
                }
            });
        } else if let Some(cmd) = self.pending {
            Modal::new(Id::new("save")).show(ctx, |ui| {
                ui.heading(format!("Save changes to {}?", self.filename()));
                ui.horizontal(|ui| {
                    if ui.button("Save").clicked() && self.save("bond", false) {
                        self.run(cmd, ctx)
                    }
                    if ui.button("Discard").clicked() {
                        self.run(cmd, ctx)
                    }
                    if ui.button("Cancel").clicked() {
                        self.pending = None
                    }
                });
            });
        }
    }
}
#[cfg(test)]
mod tests;
