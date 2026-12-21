#![windows_subsystem = "windows"]
mod amounts;
mod analysis;
mod aromatic;
mod arrow_spacing;
mod arrows;
mod atoms;
mod attach;
mod bonds;
mod cage;
mod captions;
mod kept_runs;
mod kept_fonts;
mod capwrap;
mod chemtext;
mod labeltext;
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
mod helm;
mod helm_build;
mod helm_extra;
mod helm_read;
mod monomers;
mod paste_settings;
mod clipboard;
mod cml;
mod exchange;
mod exchange_labels;
mod figure_xml;
mod figure_native;
mod newman;
mod orbitals;
mod pictures;
mod visual_fix;
mod screen_text;
mod arc_ellipse;
mod symbol_ink;
mod page_exchange;
mod pagedef_user;
mod node_display;
mod gel_values;
mod positioning;
mod plasmid_marker;
mod gel_marker;
mod fidelity;
mod fills;
mod print;
mod pagedef;
mod pagesize;
mod perspective;
mod embed3d;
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
mod highlight_xml;
mod hotkeys;
mod hdisplay;
mod isotopes;
mod label_attach;
mod labels;
mod linked;
mod link_basis;
mod clean_attrs;
mod kept_geometry;
mod iupac;
mod iupac_ext;
mod inchi;
mod insert;
mod ringsys;
mod layout;
// Clean Up's spring relaxation keeps drawn stereo (R20-1).
mod layout_stereo;
// Expanded residues laid out without stretched bonds (R20-1, X8).
mod expansion_layout;
mod mapping;
mod model;
mod name_style;
mod names;
mod names_ui;
mod nicknames;
mod nmr;
mod numbering;
mod periodic;
mod prefs;
mod query;
mod query_ext;
mod enumerate;
mod brackets;
mod enhanced;
mod molquery;
#[cfg(test)]
mod tests_wpi;
#[cfg(test)]
mod tests_r4_1;
mod reaction;
mod reaction_layout;
mod reaction_builder;
mod render;
mod rings;
mod rxn;
mod selection;
mod sequence;
mod smiles;
mod smiles_stereo;
mod cas;
mod sprout;
mod stereo;
mod style;
mod symbols;
mod templates;
mod template_sets;
mod textfmt;
mod tlc;
mod chrom;
mod chrom_lanes;
mod gel;
mod transform;
mod warnings;
mod workspace;
mod menus;
// R16-4: menus that fit the screen.
mod menu_fit;
// R16-4: is a registration visible to Office (packaged parent process)?
mod reg_visibility;
mod palette;
mod shell;
mod toolbars;
mod zoom;
mod autonumber;
mod reaction_flags;
mod reaction_map;
mod reaction_view;
mod objsettings;
mod colormerge;
mod rdf;
mod stoich;
mod fragment;
#[cfg(test)]
mod tests_r4_2;
mod table;
mod annotate;
mod toolhelp;
mod savefmt;
mod atombar;
mod migrate;
mod item_export;
mod cdxml_attrs;
mod cdxml_compat;
mod docprops;
mod welcome;
mod nickname_import;
mod nickname_whole;
mod nickname_read;
mod biopoly;
// Residue menu, sequence display settings, line breaks (R13-4).
mod bio_display;
mod bio_forms;
mod bio_editor;
// R14-4: Monomer Libraries and the Monomer Manager.
mod monomer_libs;
mod monomer_manager;
mod strand_forms;
// R14-5: BLOB monomers; the Monomers window's filters and nucleotide defaults.
mod blob;
// R14 wave 2: BLOBs at chain ends follow inserts, termini and layout;
// Merge Side Chains into a new document monomer.
mod blob_ends;
// R17-2: strand rows spaced by label width; termini and end BLOBs clear them.
mod strand_layout;
mod merge_monomer;
mod monomer_stereo;
mod monomer_window;
// R15-3: any library sugar × base × phosphate as one nucleotide residue.
mod nucleotide_parts;
// R15-2: ChemDraw 23's own monomer form of biopolymers.
mod monomer_form;
// R16-1: chains written in ChemDraw 23's monomer-node form.
mod monomer_write;
mod inline_chain;
mod inline_node;
mod ring_strand;
mod bioshapes;
mod plasmid;
mod resave;
mod resave_table;
mod residue_keys;
mod residue_labels;
// Library monomers as residues, HELM paste as residues, L/D, 1/3 letter (R13-3).
mod residue_lib;
// Per-residue amino-acid style and residue ID (R16-3).
mod residue_display;
// Expand Residues with drawn substituents keeps the library stereo (R17-3).
mod residue_expand;
// A group drawn on a residue goes on its side chain; side-chain
// protecting groups read as one inline residue (R18-1).
mod side_groups;
// The export expansion keeps residue configuration; a group replaces the
// drawn H terminus on its nitrogen, over-full residues are refused (R19-P).
mod residue_export;
#[cfg(test)]
mod tests_r6_5;
// Spectra, the second view and CIF import (R6-6).
mod jcamp;
mod spectrum;
mod spectrum_ext;
mod spectrum_edit;
mod spectrum2d;
mod spc;
mod ms_analysis;
mod plasmid_edit;
mod splitter;
mod cif;
#[cfg(test)]
mod tests_r6_2;
#[cfg(test)]
mod tests_r7_4;
#[cfg(test)]
mod tests_r5_1;
#[cfg(test)]
mod tests_r5_5;
#[cfg(test)]
mod tests_r6_1;
// Editing drawings embedded in Office (R7-5).
mod ole;
#[cfg(windows)]
mod ole_com;
mod ole_reg;
mod ole_ui;
// First-run polish (R9-4) and the 3D Preview window (R9-6).
mod first_window;
mod office_notice;
mod preview3d;
#[cfg(all(test, windows))]
mod tests_r7_5;
// Drag and drop of selections (R15-4).
mod dragdrop;
#[cfg(windows)]
mod dragdrop_ole;
#[cfg(test)]
mod tests_r15_4;
// Ctrl+V with no text on the clipboard (round 15, window check H1).
mod paste_key;
#[cfg(test)]
mod tests_r15_0;
use editor::{Editor, Tool::*};
use eframe::egui::*;
use model::ELEMENTS;
#[cfg(test)]
use model::Doc;
use render::*;
use std::{fs, path::PathBuf};
fn main() -> eframe::Result<()> {
    // R7-5: --register/--unregister run without a window; -Embedding
    // serves an embedded drawing.
    let args: Vec<String> = std::env::args_os()
        .skip(1)
        .map(|a| a.to_string_lossy().into_owned())
        .collect();
    let cli = ole_reg::parse(&args);
    if let Some(c @ (ole_reg::Cli::Register { .. } | ole_reg::Cli::Unregister { .. })) = cli {
        std::process::exit(ole_reg::run(c))
    }
    let embedding = cli == Some(ole_reg::Cli::Embedding);
    let options = eframe::NativeOptions {
        viewport: ViewportBuilder::default()
            // R9-4: maximized on screens where this does not fit
            // (`first_window::fit_to_monitor`).
            .with_inner_size(first_window::START)
            .with_min_inner_size(first_window::MIN),
        ..Default::default()
    };
    eframe::run_native(
        "Bondpaper",
        options,
        Box::new(|cc| {
            first_window::style(&cc.egui_ctx);
            captions::install(&cc.egui_ctx);
            docstyle::init();
            prefs::init();
            let mut app = workspace::Workspace::new();
            if embedding {
                ole::start(cc.egui_ctx.clone())
            }
            for p in std::env::args_os().skip(1) {
                if !ole_reg::is_cli_switch(&p.to_string_lossy()) {
                    app.open(p.into())
                }
            }
            if !embedding {
                app.recover();
                app.first_launch();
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
        // Notes of the document monomers it carries go to the status line.
        crate::monomer_libs::take_notes();
        let d = shell::read_doc(&path)?;
        let unread = savefmt::unread_in(&path);
        // R6-6: what a spectrum or crystal structure file gave.
        let imported = match ext.as_str() {
            "jdx" | "dx" | "jcamp" | "spc" => spectrum::summary(&d),
            "cif" => Some(format!("Imported crystal structure • {} atoms in perspective (Alt+D)", d.atoms.len())),
            _ => None,
        };
        *self = Self {
            saved: d.clone(),
            doc: d,
            fit: true,
            source: Some(path.clone()),
            path: (ext == "bond").then_some(path.clone()),
            // Objects Bondpaper drops on reading make Save ask before
            // writing over the file (R5-1 review).
            save_flow: savefmt::SaveFlow {
                unread: unread.clone(),
                ..Default::default()
            },
            status: if ext == "sdf" {
                "2D only • SDF metadata omitted".into()
            } else if ext == "bond" {
                "Opened project".into()
            } else if matches!(ext.as_str(), "cdxml" | "cdx") {
                // R6-1: what ChemDraw content was left out.
                let name = path.file_name().unwrap_or_default().to_string_lossy();
                cdxml_compat::open_status(&name, unread.as_deref())
            } else if let Some(s) = imported {
                s
            } else {
                "Imported geometry • Check labels and valences".into()
            },
            ..Default::default()
        };
        self.status = crate::monomer_libs::with_notes(std::mem::take(&mut self.status));
        Ok(())
    }
    fn write(&mut self, ext: &str, save_as: bool) -> files::Result<bool> {
        // File ▸ Save / Save As (Open/Save ▸ save format) saves the document
        // itself; Export writes a copy (R4-3, R5-1).
        let native = prefs::native_save();
        let old = if save_as || !native { None } else { savefmt::target(self, ext) };
        let Some(p) = old.or_else(|| savefmt::dialog(self, ext, native)) else {
            return Ok(false);
        };
        self.write_to(p, ext, native)
    }
    /// Writes to `p`; its extension selects the writer (R5-1).
    fn write_to(&mut self, p: PathBuf, ext: &str, native: bool) -> files::Result<bool> {
        let (p, ext) = savefmt::resolve(p, ext);
        let ext = ext.as_str();
        let bytes = savefmt::encode(&self.doc, ext, self.colors, &self.file_label())?;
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
        // A saved document follows its file: .bond becomes the project path,
        // the other writable formats the file Save writes back to.
        if native && savefmt::IN_PLACE.contains(&ext) {
            shell::remember_recent(&p);
            // The file now holds only what Bondpaper wrote.
            self.save_flow.unread = None;
            if ext == "bond" {
                self.source = None;
                self.path = Some(p);
            } else {
                self.path = None;
                self.source = Some(p);
            }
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
        welcome::apply_theme(ctx);
        if self.pending.is_none()
            && self.error.is_none()
            && self.smiles_input.is_none()
            && self.caption.is_none()
            && !self.periodic.open
            && !self.sequence.open
            && !self.labels.modal_open()
            && !self.dialog_open()
            && self.save_flow.question.is_none()
        {
            self.keys(ctx)
        }
        // R16-2 (E5): an embedded drawing's title names its container.
        ctx.send_viewport_cmd(ViewportCommand::Title(crate::ole_ui::window_title(self)));
        TopBottomPanel::top("header").show(ctx, |ui| {
            ui.add_space(2.);
            self.menu_bar(ui, ctx);
            if !prefs::get().show_atom_bar {
                ui.add_space(2.);
                return;
            }
            ui.add_space(4.);
            ui.separator();
            // Compact atom bar that fits a 1366 px window (R5-1, atombar.rs).
            let bar = ui.scope(|ui| self.atom_bar(ui)).response.rect;
            first_window::probe(ctx, "atom bar", bar);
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
            // R9-4: the formula and mass are laid out first, at the right,
            // and the rest of the row shortens its message to the space
            // left, so on a narrow window (1366 × 768 at 150 %) the two
            // never overlap (the full message shows on hover).
            let row = ui.horizontal(|ui| {
                ui.with_layout(Layout::right_to_left(Align::Center), |ui| {
                    if !self.doc.atoms.is_empty() {
                        let (f, m) = self.doc.summary();
                        // BLOBs are left out of the formula (R14-5).
                        if let Some(note) = crate::blob::formula_note(&self.doc) {
                            ui.small(note);
                        }
                        let at = ui
                            .scope(|ui| {
                                ui.label(m);
                                ui.strong(f);
                            })
                            .response
                            .rect;
                        first_window::probe(ctx, "formula", at);
                    }
                    ui.with_layout(Layout::left_to_right(Align::Center), |ui| {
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
                        // Hover hint, key miss, last message or the tool's
                        // gesture help (R5-1, toolhelp.rs).
                        let text = match self.status_line() {
                            toolhelp::Line::Hint(h) => RichText::new(h).color(BLUE),
                            toolhelp::Line::Miss(m) => {
                                // Repaint when the message is due to go, even
                                // without input (R5 review).
                                ctx.request_repaint_after(std::time::Duration::from_secs_f32(toolhelp::MISS_SECONDS));
                                RichText::new(m).color(Color32::from_rgb(170, 90, 0))
                            }
                            toolhelp::Line::Status(m) => RichText::new(m),
                            toolhelp::Line::Help(h) => RichText::new(h).color(Color32::from_gray(90)),
                        };
                        let shown = ui.add(Label::new(text).truncate()).rect;
                        first_window::probe(ctx, "message", shown);
                    });
                });
            });
            first_window::probe(ctx, "status", row.response.rect);
            ui.add_space(3.);
        });
        // The status bar above showed last frame's hover hint; the palette
        // sets the next one.
        self.cmds.hint = None;
        if prefs::get().show_palette {
            SidePanel::left("tools").exact_width(165.).resizable(false).show(ctx,|ui|{ScrollArea::vertical().show(ui,|ui|{self.palette(ui);ui.separator();ui.small("Hover + type O   Label an atom\nAlt   Free angle & length\nSpace   Marquee (hold: pan)\nRight click   Context menu\nEsc   Deselect\nF6   Whole drawing\nF1   Help contents");first_window::probe(ctx, "palette", ui.min_rect());});});
        }
        if self.analysis_open {
            SidePanel::right("analysis")
                .default_width(270.)
                .width_range(195.0..=330.)
                .show(ctx, |ui| {
                    ScrollArea::vertical().show(ui, |ui| self.inspect(ui));
                });
        }
        // View ▸ Templates strips beside the canvas (R5-5).
        self.template_strips_ui(ctx);
        CentralPanel::default()
            .frame(Frame::NONE)
            .show(ctx, |ui| splitter::show(self, ui));
        self.library_ui(ctx);
        self.chain_dialog_ui(ctx);
        crate::gestures::scale_prompt_ui(self, ctx);
        self.caption_ui(ctx);
        self.periodic_ui(ctx);
        self.docstyle_ui(ctx);
        self.properties_ui(ctx);
        self.stoich_ui(ctx);
        self.nmr_ui(ctx);
        self.query_ui(ctx);
        self.sequence_ui(ctx);
        self.bio_ui(ctx);
        self.bio_attach_ui(ctx);
        self.bio_editor_ui(ctx);
        self.monomer_manager_ui(ctx);
        self.paste_settings_ui(ctx);
        self.tlc_ui(ctx);
        self.annotate_ui(ctx);
        self.labels_ui(ctx);
        hotkeys::properties_ui(self, ctx);
        self.warnings_ui(ctx);
        self.crosshair_ui(ctx);
        self.info_ui(ctx);
        self.color_windows(ctx);
        self.prefs_ui(ctx);
        self.objsettings_ui(ctx);
        self.text_ui(ctx);
        self.dialogs_ui(ctx);
        self.name_dialogs_ui(ctx);
        self.doc_properties_ui(ctx);
        self.welcome_ui(ctx);
        self.preview3d_ui(ctx);
        crate::office_notice::ui(self, ctx);
        if let Some(e) = self.error.clone() {
            Modal::new(Id::new("error")).show(ctx, |ui| {
                ui.heading("File error");
                ui.label(e);
                if ui.button("OK").clicked() {
                    self.error = None
                }
            });
        } else if self.save_flow.question.is_some() {
            self.save_question_ui(ctx)
        } else if let Some(cmd) = self.pending {
            Modal::new(Id::new("save")).show(ctx, |ui| {
                ui.heading(format!("Save changes to {}?", self.filename()));
                ui.horizontal(|ui| {
                    if ui.button("Save").clicked() {
                        // Saves in the document's own format (R5-1).
                        self.save_native(false, Some(cmd));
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
mod tests_r12_h1;
#[cfg(test)]
mod tests_review;
#[cfg(test)]
mod tests_r4_4;
#[cfg(test)]
mod tests_r5_3;
#[cfg(test)]
mod tests_wpb;
#[cfg(test)]
mod tests_wpa;
#[cfg(test)]
mod tests_wpf;
#[cfg(test)]
mod tests_r43;
#[cfg(test)]
mod tests_r4_8;
#[cfg(test)]
mod tests_r5_4;
#[cfg(test)]
mod tests_r4_5;
#[cfg(test)]
mod tests_r4_6;
#[cfg(test)]
mod tests_r4_7;
#[cfg(test)]
mod tests_r5_2;
#[cfg(test)]
mod tests_r5_6;
#[cfg(test)]
mod tests_r6_4;
#[cfg(test)]
mod tests_r5_review;
#[cfg(test)]
mod tests_r6_3;
#[cfg(test)]
mod tests_r6_6;
#[cfg(test)]
mod tests_r7_6;
#[cfg(test)]
mod tests_r6_review;
#[cfg(test)]
mod tests_r7_1;
#[cfg(test)]
mod tests_r7_2;
#[cfg(test)]
mod tests_r7_3;
#[cfg(test)]
mod tests_r7_review;
#[cfg(test)]
mod tests_visual;
#[cfg(test)]
mod tests_r8_f;
#[cfg(test)]
mod tests_r8_t;
#[cfg(test)]
mod tests_r8_m;
#[cfg(test)]
mod tests_r8_o;
#[cfg(test)]
mod tests_r8_v;
#[cfg(test)]
mod tests_r9_r;
#[cfg(test)]
mod tests_r9_review;
#[cfg(test)]
mod tests_r9_v;
#[cfg(test)]
mod tests_r9_x;
#[cfg(test)]
mod tests_r10_2;
#[cfg(test)]
mod tests_r10_3;
#[cfg(test)]
mod tests_r10_4;
#[cfg(test)]
mod tests_r10_5;
#[cfg(test)]
mod tests_r10_v;
#[cfg(test)]
mod tests_r10_review;
#[cfg(test)]
mod tests_r11_l;
#[cfg(test)]
mod tests_r11_a2;
#[cfg(test)]
mod tests_r11_3;
#[cfg(test)]
mod tests_r11_a4;
#[cfg(test)]
mod tests_r11_0;
#[cfg(test)]
mod tests_verify11;
#[cfg(test)]
mod tests_verify12;
#[cfg(test)]
mod tests_r12_c1;
#[cfg(test)]
mod tests_r12_3;
#[cfg(test)]
mod tests_r12_4;
#[cfg(test)]
mod tests_r12_w;
#[cfg(test)]
mod tests_r12_h2;
#[cfg(test)]
mod tests_r12_0;
#[cfg(test)]
mod tests_r13_2;
#[cfg(test)]
mod tests_r13_3;
#[cfg(test)]
mod tests_r13_4;
#[cfg(test)]
mod tests_r13_5;
#[cfg(test)]
mod tests_r13_7;
#[cfg(test)]
mod tests_r13_8;
#[cfg(test)]
mod tests_r13_0;
#[cfg(test)]
mod tests_r14_3;
#[cfg(test)]
mod tests_r14_4;
#[cfg(test)]
mod tests_verify13;
#[cfg(test)]
mod tests_r14_0;
#[cfg(test)]
mod tests_r14_5;
#[cfg(test)]
mod tests_r14_2;
#[cfg(test)]
mod tests_r14_9;
#[cfg(test)]
mod tests_r15_5;
#[cfg(test)]
mod tests_verify14;
#[cfg(test)]
mod tests_verify15;
#[cfg(test)]
mod tests_r15_3;
#[cfg(test)]
mod tests_r15_2;
#[cfg(test)]
mod tests_r16_1;
#[cfg(test)]
mod tests_r16_2;
#[cfg(test)]
mod tests_r16_3;
#[cfg(test)]
mod tests_r16_4;
#[cfg(test)]
mod tests_r16_5;
#[cfg(test)]
mod tests_verify16;
#[cfg(test)]
mod tests_r17_1;
#[cfg(test)]
mod tests_r17_2;
#[cfg(test)]
mod tests_r17_3;
#[cfg(test)]
mod tests_verify17;
#[cfg(test)]
mod tests_r18_1;
#[cfg(test)]
mod tests_r18_2;
#[cfg(test)]
mod tests_r19_1;
#[cfg(test)]
mod tests_verify18;
// Export expansion keeps residue configuration; over-full nitrogens (R19-P).
#[cfg(test)]
mod tests_r19_p;
// Verify-19: a peptide/oligo chemist's session with every export checked.
#[cfg(test)]
mod tests_verify19;
// R20-1: expanded macrocycles, partial Clean Up, over-full CDXML.
#[cfg(test)]
mod tests_r20_1;
// Stereo without R/S in SMILES/HELM, heteroatom and isotopic InChI stereo (R20-S).
#[cfg(test)]
mod tests_r20_s;
// Verify-20: a medicinal and peptide chemist's session, configuration at every step.
#[cfg(test)]
mod tests_verify20;
// R21-1: caps after inline residues, CIP labels on lone-pair and P=O centres.
#[cfg(test)]
mod tests_r21_1;
// R22-1 (X9b, X9c) and R22-0: chains of inline residues, their caps, speed.
#[cfg(test)]
mod tests_r22_1_chains;
// R22-1: (R)/(S) on free P/S acids, P-H/S-H lone-pair centres, crossed sulfoximines.
#[cfg(test)]
mod tests_r22_1;
// R23-0: Clean Up of long strands is quick.
#[cfg(test)]
mod tests_r23_0;
// R23-1 (X9d): chains of inline residues only saved as monomer nodes.
#[cfg(test)]
mod tests_r23_1;
// R24-0: Contract Residues of long protected chains is quick.
#[cfg(test)]
mod tests_r24_0;
