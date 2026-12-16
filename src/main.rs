#![windows_subsystem = "windows"]
mod amounts;
mod analysis;
mod aromatic;
mod arrows;
mod atoms;
mod attach;
mod bonds;
mod captions;
mod charmap;
mod chains;
mod colors;
mod curves;
mod catalog;
mod chemprops;
mod cdx;
mod cdxml_doc;
mod emf;
mod biopolymer;
mod paste_settings;
mod clipboard;
mod cml;
mod exchange;
mod exchange_labels;
mod figure_xml;
mod print;
mod pagedef;
mod docsettings;
mod stylesheets;
mod printing;
mod imgexport;
mod eps;
mod v3000;
mod commands;
mod context_menu;
mod docstyle;
mod editor;
mod elements;
mod figures;
mod files;
mod fonts;
mod gestures;
mod groups;
mod hotkeys;
mod hdisplay;
mod isotopes;
mod labels;
mod linked;
mod iupac;
mod layout;
mod mapping;
mod model;
mod names;
mod nicknames;
mod nmr;
mod numbering;
mod periodic;
mod prefs;
mod query;
mod brackets;
mod enhanced;
mod molquery;
#[cfg(test)]
mod tests_wpi;
mod reaction;
mod reaction_layout;
mod reaction_builder;
mod render;
mod rings;
mod rxn;
mod selection;
mod sequence;
mod smiles;
mod sprout;
mod stereo;
mod style;
mod symbols;
mod templates;
mod textfmt;
mod tlc;
mod transform;
mod warnings;
mod workspace;
mod menus;
mod palette;
mod shell;
mod toolbars;
mod zoom;
mod autonumber;
mod reaction_flags;
mod reaction_map;
mod reaction_view;
use editor::{Editor, Tool::*};
use eframe::egui::*;
use model::{Doc, ELEMENTS};
use render::*;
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
            docstyle::init();
            prefs::init();
            let mut app = workspace::Workspace::new();
            for p in std::env::args_os().skip(1) {
                app.open(p.into())
            }
            app.recover();
            app.first_launch();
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
        let d = shell::read_doc(&path)?;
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
        let image = imgexport::ImageFormat::from_ext(ext);
        if image.is_none() {
            files::check_plates(&self.doc, ext)?;
        }
        let bytes = if ext == "pdf" {
            print::pdf(&self.doc, self.colors, &self.file_label())?
        } else if let Some(f) = image {
            // PNG, BMP, TIF, JPG, GIF, EMF and EPS (WP-G).
            imgexport::export(&self.doc, f, self.colors, imgexport::ImageOptions::saved())?
        } else if ext == "cdx" {
            self.doc.to_cdx()?
        } else {
            match ext {
                "svg" => self.doc.svg(self.colors),
                "mol" => self.doc.to_mol()?,
                "rxn" => self.doc.to_rxn()?,
                "sdf" => self.doc.to_sdf()?,
                "smi" => self.doc.smiles()?,
                "cml" => cml::write(&self.doc)?,
                "cdxml" => {
                    self.doc.check_unmapped()?;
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
            docstyle::dialog()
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
        docstyle::remember(&p);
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
        if matches!(ext, "mol" | "sdf" | "rxn" | "cml") {
            if let Some(note) = exchange::mol_losses(&self.doc) {
                self.status += &format!(" · {note}");
            }
            if let Some(note) = attach::v2000_note(&self.doc).filter(|_| ext != "cml") {
                self.status += &format!(" · {note}");
            }
        }
        if ext == "bond" {
            shell::remember_recent(&p);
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
        // Ctrl+Arrow builds a reaction step from the selection (WP8).
        if reaction_builder::keys(self, c) {
            return;
        }
        // Alt+arrow rotation, Tab cycling and Esc (transform.rs).
        if crate::transform::keys(self, c) {
            return;
        }
        // Hotspot chords that use modifiers (Ctrl+Alt+Tab, Shift+Alt+arrows).
        if hotkeys::pre_dispatch(self, c) {
            return;
        }
        // Menu accelerators with exact modifier matching (commands.rs).
        if self.dispatch(c) || c.input(|i| i.modifiers.command || i.modifiers.alt) {
            return;
        }
        // Case-sensitive hotkeys on the hotspot (hotkeys.rs).
        hotkeys::handle_keys(self, c)
    }
    fn palette(&mut self, ui: &mut Ui) {
        palette::show(self, ui)
    }
}
impl Editor {
    fn help_ui(&mut self, ctx: &Context) {
        if !self.help {
            return;
        }
        let mut open = true;
        Window::new("Keyboard shortcuts")
            .open(&mut open)
            .collapsible(false)
            .resizable(false)
            .show(ctx, |ui| {
                ScrollArea::vertical().max_height(560.).show(ui, |ui| {
                    hotkeys::help_grid(self, ui);
                    ui.add_space(6.);
                    ui.strong("Other shortcuts");
                    Grid::new("help").num_columns(2).spacing([24., 3.]).show(ui, |ui| {
                        for (k, v) in [
                            ("Double-click atom", "Type a label (Esc commits)"),
                            ("Triple-click atom", "Repeat the last label"),
                            ("Alt (hold)", "Free angle and length while drawing"),
                            ("Space + drag, scroll", "Pan, zoom"),
                            ("Right-click", "Context menu for the object"),
                            ("Ctrl+Arrow", "Add a reaction arrow and a copy of the selection"),
                            ("Arrow tool on an arrow", "Click: reset, then reverse; Shift: connect"),
                            ("Delete", "Clear selection"),
                            ("Ctrl+Z / Ctrl+Shift+Z", "Undo / redo"),
                            ("Ctrl+Y", "Repeat the last action"),
                            ("Ctrl+C X V A", "Copy, cut, paste, select all"),
                            ("Ctrl+D / Ctrl+Alt+C", "Copy as CDXML / SMILES"),
                            ("Ctrl+P / Ctrl+Shift+P", "Print / page setup"),
                            ("Ctrl+Shift+T", "Periodic table"),
                            ("F5 F6 F7 F8", "Actual size, whole drawing, magnify, reduce"),
                            ("Alt+letter", "Open a menu"),
                            ("Menus", "Every command shows its shortcut"),
                        ] {
                            ui.strong(k);
                            ui.label(v);
                            ui.end_row();
                        }
                    });
                });
            });
        self.help = open;
    }
    fn draw_ui(&mut self, ctx: &Context) {
        let dirty = self.doc != self.saved;
        if self.pending.is_none()
            && self.error.is_none()
            && self.smiles_input.is_none()
            && self.caption.is_none()
            && !self.periodic.open
            && !self.sequence.open
            && !self.labels.modal_open()
            && !self.dialog_open()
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
            ui.add_space(2.);
            self.menu_bar(ui, ctx);
            if !prefs::get().show_atom_bar {
                ui.add_space(2.);
                return;
            }
            ui.add_space(4.);
            ui.separator();
            ui.horizontal_wrapped(|ui| {
                ui.label(RichText::new("Bondpaper").strong().color(BLUE));
                ui.separator();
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
                    .on_hover_text("Periodic table (Ctrl+Shift+T)")
                    .clicked()
                {
                    self.open_table()
                }
                ui.menu_button("Atom", |ui| self.atom_menu(ui));
                ui.menu_button("Label", |ui| self.label_menu(ui));
                ui.menu_button("Isotope", |ui| self.isotope_menu(ui));
                if ui
                    .selectable_label(self.tool == Number, "Numbers")
                    .clicked()
                {
                    self.start_numbering()
                }
                ui.menu_button("Map", |ui| self.map_menu(ui));
                ui.menu_button("Query", |ui| self.query_menu(ui));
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
                ui.with_layout(Layout::right_to_left(Align::Center), |ui| {
                    if ui
                        .toggle_value(&mut self.analysis_open, "Analyze")
                        .changed()
                        && !self.doc.atoms.is_empty()
                    {
                        self.fit = true
                    }
                    ui.checkbox(&mut self.colors, "Color");
                    ui.checkbox(&mut self.grid, "Grid");
                });
            });
            ui.add_space(4.);
        });
        self.toolbars_ui(ctx);
        self.help_ui(ctx);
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
                match &self.cmds.hint {
                    Some(h) => ui.colored_label(BLUE, h),
                    None => ui.label(&self.status),
                };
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
        // The status bar above showed last frame's hover hint; the palette
        // sets the next one.
        self.cmds.hint = None;
        if prefs::get().show_palette {
            SidePanel::left("tools").exact_width(165.).resizable(false).show(ctx,|ui|{ScrollArea::vertical().show(ui,|ui|{self.palette(ui);ui.separator();ui.small("Alt   Free angle & length\nSpace   Marquee (hold: pan)\nRight click   Context menu\nEsc   Deselect\nF6   Whole drawing\nF1   Help contents");});});
        }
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
        self.chain_dialog_ui(ctx);
        crate::gestures::scale_prompt_ui(self, ctx);
        self.caption_ui(ctx);
        self.periodic_ui(ctx);
        self.docstyle_ui(ctx);
        self.properties_ui(ctx);
        self.nmr_ui(ctx);
        self.query_ui(ctx);
        self.sequence_ui(ctx);
        self.paste_settings_ui(ctx);
        self.tlc_ui(ctx);
        self.labels_ui(ctx);
        hotkeys::properties_ui(self, ctx);
        self.warnings_ui(ctx);
        self.crosshair_ui(ctx);
        self.info_ui(ctx);
        self.color_windows(ctx);
        self.prefs_ui(ctx);
        self.text_ui(ctx);
        self.dialogs_ui(ctx);
        if self.error.is_none() && self.smiles_input.is_some() {
            Modal::new(Id::new("smi")).show(ctx, |ui| {
                ui.heading("Insert structure from SMILES or name");
                let text = self.smiles_input.as_mut().unwrap();
                ui.add(TextEdit::singleline(text).desired_width(380.));
                ui.label("SMILES, a common name or an IUPAC name   e.g. CC(=O)Oc1ccccc1C(=O)O, caffeine, 3-methylbutan-2-ol");
                let sugg = names::suggestions(text);
                if let Some(pick) = sugg.iter().find(|n| ui.small_button(**n).clicked()) {
                    *text = (*pick).to_string()
                }
                ui.horizontal(|ui| {
                    if ui.button("Insert").clicked() {
                        let typed = self.smiles_input.clone().unwrap();
                        match Doc::from_smiles(names::lookup(&typed).unwrap_or(&typed)) {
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
#[cfg(test)]
mod tests_review;
#[cfg(test)]
mod tests_wpb;
#[cfg(test)]
mod tests_wpa;
#[cfg(test)]
mod tests_wpf;
