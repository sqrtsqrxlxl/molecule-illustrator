use crate::selection::Selection;
use crate::{model::*, render::*};
use eframe::egui::*;
use emath::Vec2 as V;
use std::path::PathBuf;

/// Offset of a pasted copy from the original (also applied to inserted drawings).
pub const PASTE_SHIFT: V = V::new(32., 32.);
#[derive(Clone, Copy, PartialEq)]
pub enum Tool {
    Template,
    Select,
    Number,
    Lasso,
    Figure(crate::figures::FigureKind),
    Erase,
    Draw(u8),
    Ring(usize, bool),
    Atom(usize),
    Labeled(usize, u16),
    Charge(i32),
    LonePair,
    Text,
    Arrow,
    Pan,
    Chain,
    /// Cyclopentadiene ring tool (two double bonds).
    Cyclopentadiene,
    /// Chair cyclohexane, orientation 1 or 2.
    Chair(u8),
    /// Snaking chain tool (atoms follow the pointer path).
    Snake,
    /// Chemical symbols attached to atoms (WP8).
    Symbol(crate::symbols::SymKind),
    /// TLC plate: click for a 3-lane plate, drag for a plate filling the
    /// rectangle with one lane per lane width (WP-D, generic `g`).
    Tlc,
    /// Pen tools (WP-C): Draw Curve (`false`) and Edit Curve (`true`).
    Pen(bool),
    /// Reaction atom-to-atom map tool (WP-F, `crate::reaction_map`).
    AtomMap,
    /// Query tools (WP-I): Free Site, Alternative Group, stereo flags.
    Query(crate::enhanced::QueryTool),
    /// Mass Fragmentation (R4-2, `crate::fragment`): drag across bonds.
    MassFrag,
    /// Synthesis (`false`) / Retrosynthesis (`true`) cut (R4-2).
    SynthCut(bool),
    /// Table tool (R4-6, `crate::table`): drag for a 2 × 2 table, click for
    /// Insert Table or to edit a cell.
    Table,
    /// Gel electrophoresis plate (R4-7, `crate::gel`).
    Gel,
    /// Structure Perspective (R5-4, `crate::perspective`): selects like the
    /// Lasso; dragging inside the selection turns it in 3D.
    Perspective,
    /// BioDraw shapes (R6-5, `crate::bioshapes`): click for the default
    /// size, drag along the shape's width.
    Bio(crate::bioshapes::BioKind),
    /// Peak Assignment (R6-6, `crate::spectrum`): click a spectrum peak,
    /// then an atom, to link them.
    PeakAssign,
    /// Plasmid Map (R7-6, `crate::plasmid_edit`): new maps, regions and
    /// markers by clicking and dragging.
    Plasmid,
    /// Integrate (R7-6, `crate::spectrum_ext`): drag across a spectrum to
    /// integrate that range.
    Integrate,
    /// Monomer tool (R12-H2, `crate::biopoly`): draws a biopolymer residue
    /// by residue and sets the insertion point of typed sequences.
    Monomer,
    /// Baseline (R13-8, `crate::spectrum_edit`): click a spectrum to place
    /// or remove a baseline point, drag across it to flatten that range.
    Baseline,
}
use Tool::*;
impl Tool {
    pub fn hint(self) -> &'static str {
        match self {
            // Empty-canvas hotkeys (crate::hotkeys, Generic table).
            Select => "(Space)",
            Text => "(t)",
            Arrow => "(e)",
            Chain => "(X)",
            Draw(1) => "(x)",
            Ring(6, true) => "(j)",
            Ring(5, true) | Cyclopentadiene => "(J)",
            Figure(crate::figures::FigureKind::Brackets) => "(T)",
            Figure(crate::figures::FigureKind::POrbital) => "(G)",
            Symbol(crate::symbols::SymKind::CirclePlus) => "(E)",
            Tlc => "(g)",
            MassFrag => "(K)",
            _ => "",
        }
    }
    pub fn name(self) -> &'static str {
        match self {
            Template => "Template",
            Select => "Select",
            Number => "Atom numbering",
            Lasso => "Lasso",
            Figure(k) => k.name(),
            Erase => "Erase",
            Draw(k) => crate::bonds::kind_name(k),
            Ring(5, true) => "Cyclopentadiene",
            Ring(_, true) => "Benzene",
            Ring(n, _) => [
                "", "", "", "Triangle", "Square", "Pentagon", "Hexagon", "Heptagon", "Octagon",
            ][n],
            Atom(i) | Labeled(i, _) => ELEMENTS[i].0,
            Charge(1) => "Charge +",
            Charge(_) => "Charge −",
            LonePair => "Lone pair",
            Text => "Text",
            Arrow => "Arrow",
            Pan => "Pan",
            Chain => "Chain",
            Cyclopentadiene => "Cyclopentadiene",
            Chair(1) => "Chair 1",
            Chair(_) => "Chair 2",
            Snake => "Snaking chain",
            Symbol(k) => k.name(),
            Tlc => "TLC plate",
            Pen(false) => "Draw curve",
            Pen(true) => "Edit curve",
            AtomMap => "Reaction map",
            Query(t) => t.name(),
            MassFrag => "Mass fragmentation",
            SynthCut(false) => "Synthesis",
            SynthCut(true) => "Retrosynthesis",
            Table => "Table",
            Gel => "Gel plate",
            Perspective => "Structure Perspective",
            Bio(k) => k.name(),
            PeakAssign => "Peak assignment",
            Plasmid => "Plasmid map",
            Integrate => "Integrate",
            Monomer => "Monomer",
            Baseline => "Baseline",
        }
    }
}
#[derive(Clone, Copy)]
pub(crate) enum Hit {
    Node(usize),
    Edge(usize),
    Note(usize),
    Arr(usize),
    Graphic(usize),
    Empty,
}
#[cfg(test)]
pub(crate) fn hit(d: &Doc, p: V) -> Hit {
    hit_zoom(d, p, 1.)
}
/// Object under `p`; atom and bond tolerances are in screen pixels at `zoom`.
pub(crate) fn hit_zoom(d: &Doc, p: V, zoom: f32) -> Hit {
    if let Some(i) = crate::bonds::pick_atom(d, p, zoom) {
        Hit::Node(i)
    } else if let Some(i) = crate::bonds::pick_bond(d, p, zoom) {
        Hit::Edge(i)
    } else if let Some(i) = d
        .notes
        .iter()
        .rposition(|note| note.layout(d.style).0.expand(4.).contains(p.to_pos2()))
    {
        Hit::Note(i)
    } else if let Some(i) = d.arrows.iter().position(|arrow| arrow.touches(p)) {
        Hit::Arr(i)
    } else if let Some(i) = d.figures.iter().rposition(|f| f.touches(p)) {
        Hit::Graphic(i)
    } else {
        Hit::Empty
    }
}
pub struct Editor {
    /// Set while the tab edits a drawing embedded in Office (R7-5).
    pub embed: Option<crate::ole_ui::Embed>,
    pub periodic: crate::periodic::Picker,
    pub nmr: crate::nmr::NmrPanel,
    pub library: crate::templates::Library,
    pub doc: Doc,
    pub saved: Doc,
    pub command: Option<&'static str>,
    pub source: Option<PathBuf>,
    pub path: Option<PathBuf>,
    pub undo: Vec<Doc>,
    pub redo: Vec<Doc>,
    pub tool: Tool,
    pub arrow_kind: crate::arrows::Kind,
    pub arrow_tool: crate::arrows::ToolState,
    pub selection: Selection,
    pub pen: crate::figures::Pen,
    pub sides: usize,
    pub edit_points: bool,
    pub lasso: Vec<V>,
    pub zoom: f32,
    pub pan: V,
    pub fit: bool,
    pub analysis_open: bool,
    pub numbering: bool,
    pub stereo: crate::stereo::StereoView,
    pub numbers: crate::numbering::Numbering,
    pub reaction_step: usize,
    pub map_number: u16,
    pub grid: bool,
    pub colors: bool,
    pub snap: bool,
    pub status: String,
    pub caption: Option<crate::captions::Draft>,
    pub smiles_input: Option<String>,
    pub clip: Doc,
    /// Which system-clipboard copy `clip` holds (`crate::clipboard`).
    pub clip_seq: u64,
    pub start: Option<V>,
    pub hotspot: Option<V>,
    pub help: bool,
    pub pending: Option<&'static str>,
    pub error: Option<String>,
    pub query_search: crate::query::SearchState,
    pub sequence: crate::sequence::Dialog,
    pub tlc: crate::tlc::TlcState,
    pub bond_tools: crate::bonds::BondTools,
    pub labels: crate::labels::LabelState,
    pub cmds: crate::commands::State,
    pub frame: crate::transform::FrameState,
    pub ring_tools: crate::rings::ToolState,
    pub keys: crate::hotkeys::KeyState,
    pub warn: crate::warnings::WarnState,
    /// Colour dialogs and the Highlight / Ring Fill toolbars (WP-C).
    pub color_ui: crate::colors::ColorUi,
    /// Character Map, text dialogs and analysis decimals (WP-B).
    pub text_tools: crate::textfmt::TextTools,
    /// Pasted ChemDraw drawing waiting on the Change Settings question (WP-A).
    pub paste_settings: Option<Box<Doc>>,
    /// View ▸ Show Reaction Interpretation (WP-F).
    pub rxn_view: crate::reaction_view::ViewState,
    /// Object Settings and Prompt for Comment dialogs (R4-3).
    pub objset: crate::objsettings::ObjState,
    /// Table dialogs (R4-6).
    pub tables_ui: crate::table::TableState,
    /// Annotate, Attach Data and Position dialogs (R4-6).
    pub annot: crate::annotate::AnnotState,
    /// Status-bar tool help and key-miss messages (R5-1).
    pub help_bar: crate::toolhelp::HelpBar,
    /// Save in place: the format question and its follow-up (R5-1).
    pub save_flow: crate::savefmt::SaveFlow,
    /// Welcome panel and Document Properties dialog (R5-5).
    pub r55: crate::migrate::R55Ui,
    /// Peak Assignment tool state (R6-6).
    pub assign: crate::spectrum::AssignState,
    /// View ▸ Add Splitter: the second view of the document (R6-6).
    pub split: crate::splitter::Split,
    /// View ▸ 3D Preview (R9-6).
    pub preview3d: crate::preview3d::Preview,
    /// Monomer tool and monomer palette (R12-H2, `crate::biopoly`).
    pub bio: crate::biopoly::BioState,
    /// File ▸ Biomolecule Editor (R13-7, `crate::bio_editor`).
    pub bio_editor: crate::bio_editor::BioEditor,
    /// Monomer Manager and Preferences ▸ Monomer Libraries (R14-4).
    pub monomer_manager: crate::monomer_manager::Manager,
    /// Drag and drop of selections (R15-4).
    pub dnd: crate::dragdrop::DragState,
}
impl Default for Editor {
    fn default() -> Self {
        let prefs = crate::docstyle::prefs();
        Self {
            embed: None,
            periodic: Default::default(),
            nmr: Default::default(),
            library: Default::default(),
            doc: crate::docstyle::new_doc(),
            saved: crate::docstyle::new_doc(),
            source: None,
            command: None,
            path: None,
            undo: vec![],
            redo: vec![],
            tool: crate::prefs::get().start_tool.tool(),
            arrow_kind: Default::default(),
            arrow_tool: Default::default(),
            selection: Default::default(),
            pen: Default::default(),
            sides: 6,
            edit_points: false,
            lasso: vec![],
            zoom: 1.,
            pan: V::ZERO,
            fit: false,
            analysis_open: false,
            numbering: false,
            stereo: Default::default(),
            numbers: Default::default(),
            reaction_step: 0,
            map_number: 1,
            grid: prefs.grid,
            colors: prefs.colors,
            snap: prefs.snap,
            status: "Ready".into(),
            caption: None,
            smiles_input: None,
            clip: Doc::default(),
            clip_seq: 0,
            start: None,
            hotspot: None,
            help: false,
            pending: None,
            error: None,
            query_search: Default::default(),
            sequence: Default::default(),
            tlc: Default::default(),
            bond_tools: crate::bonds::BondTools {
                fixed_angles: prefs.snap,
                fixed_lengths: crate::prefs::get().fixed_lengths,
            },
            labels: Default::default(),
            cmds: Default::default(),
            frame: Default::default(),
            ring_tools: Default::default(),
            keys: Default::default(),
            warn: Default::default(),
            color_ui: Default::default(),
            text_tools: Default::default(),
            paste_settings: None,
            rxn_view: Default::default(),
            objset: Default::default(),
            tables_ui: Default::default(),
            annot: Default::default(),
            help_bar: Default::default(),
            save_flow: Default::default(),
            r55: Default::default(),
            assign: Default::default(),
            split: Default::default(),
            preview3d: Default::default(),
            bio: Default::default(),
            bio_editor: Default::default(),
            monomer_manager: Default::default(),
            dnd: Default::default(),
        }
    }
}
impl Editor {
    pub fn change(&mut self, d: Doc) {
        let name = self.cmds.action.take();
        let mut d = d;
        crate::arrows::reroute(&mut d);
        crate::attach::sync(&mut d);
        crate::colors::prune(&mut d);
        crate::annotate::sync(&mut d);
        crate::spectrum::prune(&mut d);
        crate::residue_labels::sync(&mut d);
        // An edit that moves anything past the coordinate limit would make
        // a file that cannot be opened again: refuse it (R5 review).
        if !d.in_range() && self.doc.in_range() {
            self.status = "Not done: that would move objects outside the drawing area".into();
            // The caller may already have selected objects of the refused
            // drawing: keep only what exists.
            let d = &self.doc;
            let s = &mut self.selection;
            s.atoms.retain(|&i| i < d.atoms.len());
            s.bonds.retain(|&i| i < d.bonds.len());
            s.notes.retain(|&i| i < d.notes.len());
            s.figures.retain(|&i| i < d.figures.len());
            s.arrows.retain(|&i| i < d.arrows.len());
            s.symbols.retain(|&i| i < d.symbols.len());
            return;
        }
        if self.doc != d {
            // WP-B: Normalize Aromatic Display, then linked analysis captions.
            crate::textfmt::normalize_new_rings(&self.doc, &mut d);
            crate::linked::after_edit(&self.doc, &mut d);
            self.undo.push(std::mem::replace(&mut self.doc, d));
            let names = &mut self.cmds.undo_names;
            names.truncate(self.undo.len() - 1);
            names.push(name.unwrap_or_else(|| crate::commands::tool_action(self.tool).into()));
            while self.undo.len() > crate::prefs::undo_depth() {
                self.undo.remove(0);
                self.cmds.undo_names.remove(0);
            }
            self.redo.clear();
            self.cmds.redo_names.clear();
            let notes = self.doc.notes.len();
            self.selection.notes.retain(|&i| i < notes);
            let symbols = self.doc.symbols.len();
            self.selection.symbols.retain(|&j| j < symbols);
        }
    }
    pub fn history(&mut self, back: bool) {
        let (src, dst) = if back {
            (&mut self.undo, &mut self.redo)
        } else {
            (&mut self.redo, &mut self.undo)
        };
        if let Some(d) = src.pop() {
            let (from, to) = if back {
                (&mut self.cmds.undo_names, &mut self.cmds.redo_names)
            } else {
                (&mut self.cmds.redo_names, &mut self.cmds.undo_names)
            };
            let name = if from.len() > src.len() {
                from.truncate(src.len() + 1);
                from.pop()
            } else {
                None
            };
            let name = name.unwrap_or_else(|| "Change".into());
            to.truncate(dst.len());
            to.push(name);
            dst.push(std::mem::replace(&mut self.doc, d));
            self.selection = Default::default();
            self.start = None
        }
    }
    pub fn delete(&mut self) {
        let mut d = self.doc.clone();
        std::mem::take(&mut self.selection).delete(&mut d);
        self.change(d)
    }
    pub fn copy(&mut self) {
        self.clip = if self.selection.len() == 0 {
            self.doc.clone()
        } else {
            self.selection.crop(&self.doc)
        }
    }
    pub fn paste(&mut self) {
        let mut d = self.doc.clone();
        let offset = d.atoms.len();
        let delta = PASTE_SHIFT;
        for a in &mut self.clip.atoms {
            a.p += delta;
            d.atoms.push(a.clone())
        }
        for (n, &Bond(a, b, k)) in self.clip.bonds.iter().enumerate() {
            d.link(a + offset, b + offset, k);
            if let Some(e) = d.find(a + offset, b + offset) {
                *d.meta_mut(e) = self.clip.meta(n)
            }
        }
        for r in &self.clip.ring_circles {
            d.ring_circles.push(r.iter().map(|i| i + offset).collect())
        }
        crate::attach::pasted(&mut d, &self.clip, offset);
        // Residue inner labels and tags (R7-1, R8-4) stay on their residues.
        crate::residue_labels::pasted(&mut d, &self.clip, offset);
        crate::annotate::pasted(&mut d, &self.clip, offset, delta);
        for f in &self.clip.ring_fills {
            d.ring_fills.push(crate::colors::RingFill {
                atoms: f.atoms.iter().map(|i| i + offset).collect(),
                rgb: f.rgb,
            })
        }
        let first_note = d.notes.len();
        for note in &mut self.clip.notes {
            note.0 += delta;
            d.notes.push(note.clone())
        }
        // Linked captions describe the pasted molecules, not the originals.
        crate::linked::remap(&mut d.notes[first_note..], |a| Some(a + offset));
        crate::linked::copy_flags(&self.clip, &mut d, |a| Some(a + offset));
        let first_figure = d.figures.len();
        for f in &mut self.clip.figures {
            f.center += delta;
            d.figures.push(f.clone())
        }
        // Peak assignments follow the pasted atoms (R6-6).
        crate::spectrum::remap(&mut d.figures[first_figure..], |a| Some(a + offset));
        for arrow in &mut self.clip.arrows {
            arrow.0 += delta;
            arrow.1 += delta;
            d.arrows.push(arrow.clone())
        }
        crate::symbols::pasted(&mut d, &self.clip, offset, self.doc.arrows.len());
        crate::groups::pasted(&mut d, &self.clip, &self.doc);
        let free = crate::symbols::pasted_free(&mut d, &self.clip, delta);
        crate::insert::paste_extras(&mut d, &mut self.clip, delta, self.doc.arrows.len());
        // ChemDraw drawing order (R8-V): the pasted objects keep theirs, above the drawing.
        crate::visual_fix::pasted_z(&mut d, self.doc.figures.len(), self.doc.arrows.len(), self.doc.symbols.len());
        self.selection = Default::default();
        self.selection.symbols = free;
        self.selection.atoms = (offset..d.atoms.len()).collect();
        self.selection.notes = (self.doc.notes.len()..d.notes.len()).collect();
        self.selection.figures = (self.doc.figures.len()..d.figures.len()).collect();
        self.selection.arrows = (self.doc.arrows.len()..d.arrows.len()).collect();
        self.tool = Select;
        self.change(d)
    }
    pub fn gesture(&self, tool: Tool, p: V, q: V, free: bool) -> (Doc, Selection) {
        let mut d = self.doc.clone();
        let mut ids = Selection::default();
        let h = hit_zoom(&d, p, self.zoom);
        let delta = q - p;
        let click = delta.length() < 5.;
        let a = if let Hit::Node(i) = h {
            d.atoms[i].p
        } else {
            p
        };
        match tool {
            Pen(edit) => crate::curves::gesture(self, edit, &mut d, &mut ids, p, q),
            Bio(k) => crate::bioshapes::place(&mut d, k, p, q, self.pen, &mut ids),
            Figure(k) if crate::figures::place(&mut d, k, p, q, self.pen, self.zoom, &mut ids) => {}
            Figure(k) => {
                let end = if click {
                    p + vec2(
                        96.,
                        match k {
                            k if k.linear() => 0.,
                            crate::figures::FigureKind::Polygon => 96.,
                            _ => 64.,
                        },
                    )
                } else {
                    q
                };
                let mut figure = crate::figures::Figure::new(k, p, end, self.pen);
                if k == crate::figures::FigureKind::Polygon {
                    figure.vertices = crate::figures::regular(self.sides)
                }
                // A drag that runs past the coordinate limit places nothing.
                if figure.valid() {
                    d.figures.push(figure);
                }
            }
            Select | Lasso => return self.select_drag(p, q, false),
            Erase if crate::symbols::erase(&mut d, p, self.zoom) => {}
            Erase if crate::stoich::erase(&mut d, p) => {}
            Erase if crate::enhanced::erase(&mut d, p, self.zoom, self.stereo.show) => {}
            Erase => match h {
                Hit::Graphic(i) => {
                    crate::groups::remove_object(&mut d, crate::groups::Kind::Figure, i)
                }
                // A label goes first, then the atom; bonds lose one order at a time.
                Hit::Node(i) if d.atoms[i].e != "C" => d.atoms[i].relabel("C"),
                Hit::Node(i) => d.remove(vec![i]),
                Hit::Edge(i) => d.erase_bond(i),
                Hit::Note(i) => crate::groups::remove_object(&mut d, crate::groups::Kind::Note, i),
                Hit::Arr(i) => crate::groups::remove_object(&mut d, crate::groups::Kind::Arrow, i),
                Hit::Empty => {
                    if !crate::annotate::erase(&mut d, p) {
                        d.erase_plate_item(p);
                    }
                }
            },
            Draw(k) => {
                if let Hit::Edge(i) = h {
                    if click {
                        d.click_bond(i, k);
                        return (d, ids);
                    }
                }
                // A hydrogen bond starts at an explicit H (WP-E).
                if k == 17 && !crate::gestures::hbond_start(&d, p, self.zoom) {
                    return (d, ids);
                }
                if click {
                    let i = d.vertex(a);
                    // A multi-token label sprouts from its end (WP3); otherwise
                    // the 120° zig-zag / quaternary rules apply (WP1).
                    if let Some(end) = crate::labels::sprout(&d, i) {
                        let j = d.vertex(end);
                        d.link(i, j, k);
                    } else {
                        d.sprout(i, k);
                    }
                    return (d, ids);
                }
                // Landing on an atom connects to it, ignoring both constraints.
                let target = crate::bonds::pick_atom(&d, q, self.zoom);
                let end = target.map_or_else(|| self.bond_end(&d, a, q, free), |j| d.atoms[j].p);
                if (a - end).length() > 11. {
                    let i = d.vertex(a);
                    let j = target.unwrap_or_else(|| d.vertex(end));
                    // A bond drawn between two residues asks which
                    // attachment points to join instead (R13-5).
                    if crate::biopoly::bond_between_residues(self, &d, i, j) {
                        return (self.doc.clone(), ids);
                    }
                    match d.find(i, j) {
                        Some(e) if i != j => {
                            if let Some(n) = crate::bonds::raise_rule(k, d.bonds[e].2) {
                                d.set_kind(e, n)
                            } else {
                                d.link(i, j, k)
                            }
                        }
                        _ => d.link(i, j, k),
                    }
                }
            }
            Chain | Snake => crate::chains::gesture(self, &mut d, p, q, free),
            Template => ids.atoms = crate::templates::place(self, &mut d, p, q, free),
            Ring(..) | Cyclopentadiene | Chair(_) => {
                crate::rings::gesture(self, &mut d, tool, p, q, free);
            }
            Atom(i) | Labeled(i, _) => {
                let j = d.vertex(a);
                d.atoms[j].relabel(ELEMENTS[i].0);
                if let Labeled(_, n) = tool {
                    d.atoms[j].isotope = n
                }
            }
            Charge(x) => {
                if let Hit::Node(i) = h {
                    d.atoms[i].q = (d.atoms[i].q + x).clamp(-8, 8)
                }
            }
            LonePair => {
                if let Hit::Node(i) = h {
                    let a = &mut d.atoms[i];
                    a.lone_pairs = (a.lone_pairs + 1) % 5
                }
            }
            Text | Number => {}
            Arrow => crate::arrows::draw(self, &mut d, p, q, free),
            Symbol(k) => crate::symbols::gesture(&mut d, k, p, q, free, self.zoom),
            Tlc => {
                if let Some(k) = crate::tlc::tool_gesture(self, &mut d, p, q) {
                    self.tlc.active.set(Some(k))
                }
            }
            Query(t) => crate::enhanced::gesture(self, t, &mut d, &mut ids, p, q, free),
            Pan => {}
            AtomMap => crate::reaction_map::gesture(self, &mut d, p, q),
            MassFrag => crate::fragment::gesture(&mut d, &mut ids, p, q, free),
            SynthCut(retro) => crate::fragment::synth_gesture(&mut d, &mut ids, p, q, retro),
            Table => crate::table::gesture(self, &mut d, p, q),
            Gel => {
                crate::gel::tool_gesture(self, &mut d, p, q, free);
            }
            Perspective => return crate::perspective::gesture(self, p, q),
            // Links are made on release (`crate::spectrum::release`).
            PeakAssign => {}
            Plasmid => crate::plasmid_edit::gesture(&mut d, &mut ids, p, q, self.pen, self.zoom),
            Integrate => crate::spectrum_ext::gesture(&mut d, &mut ids, p, q, self.zoom),
            Monomer => crate::biopoly::gesture(self, &mut d, q),
            Baseline => crate::spectrum_edit::gesture(&mut d, &mut ids, p, q, self.zoom),
        }
        (d, ids)
    }
    /// Hotkey for a `Key` plus Shift (callers without text events); see
    /// `crate::hotkeys` for the character-based dispatch.
    #[allow(dead_code)]
    pub fn hotkey(&mut self, key: Key, shift: bool) -> bool {
        match key {
            Key::Backspace | Key::Delete => self.hotkey_delete(),
            _ => crate::hotkeys::key_char(key, shift).is_some_and(|c| self.hotkey_char(c)),
        }
    }
    pub fn canvas(&mut self, ui: &mut Ui) {
        let (r, response) = ui.allocate_exact_size(ui.available_size(), Sense::click_and_drag());
        let painter = ui.painter_at(r);
        let c = r.center();
        if self.fit {
            let (lo, hi) = self.doc.drawing_bounds();
            self.pan = -(hi + lo) * 0.5;
            self.zoom = ((r.width() - 96.) / (hi.x - lo.x + 80.))
                .min((r.height() - 96.) / (hi.y - lo.y + 80.))
                .clamp(0.1, 1.5);
            self.fit = false
        }
        crate::dragdrop::record_view(self, r);
        let pos = ui.input(|i| i.pointer.interact_pos()).unwrap_or(c);
        let (shift, alt) = ui.input(|i| (i.modifiers.shift, i.modifiers.alt));
        self.arrow_tool.shift = shift;
        self.arrow_tool.alt = alt;
        let (pressed, released, free, space, mid, move_by, scroll) = ui.input(|i| {
            (
                i.pointer.primary_pressed(),
                i.pointer.primary_released(),
                i.modifiers.alt,
                i.key_down(Key::Space) && !ui.ctx().wants_keyboard_input(),
                i.pointer.middle_down(),
                i.pointer.delta(),
                i.smooth_scroll_delta.y,
            )
        });
        self.frame.mods = ui.input(|i| i.modifiers);
        if response.hovered() && scroll != 0. {
            let z = self.zoom;
            self.zoom = crate::zoom::clamp(z * (scroll * 0.003).exp());
            self.pan += (pos - c) * (1. / self.zoom - 1. / z)
        }
        if response.hovered()
            && (mid || ((space || self.tool == Pan) && ui.input(|i| i.pointer.primary_down())))
        {
            self.pan += move_by / self.zoom;
            self.start = None;
            if space {
                self.keys.space_panned = true
            }
        }
        self.cmds.view = r.size();
        let z = self.zoom;
        let o = c + self.pan * z;
        let q = (pos - o) / z;
        crate::hotkeys::track_pointer(self, response.hovered(), q, pos);
        crate::rings::track(self, ui, q);
        painter.rect_filled(r, 0., crate::docsettings::canvas_background(&self.doc));
        if self.grid {
            let mut gap = 24. * z;
            while gap < 15. {
                gap *= 2.
            }
            let mut x = r.left() + (o.x - r.left()).rem_euclid(gap);
            while x < r.right() {
                let mut y = r.top() + (o.y - r.top()).rem_euclid(gap);
                while y < r.bottom() {
                    painter.circle_filled(pos2(x, y), 0.85, Color32::from_rgb(217, 225, 236));
                    y += gap
                }
                x += gap
            }
        }
        crate::docstyle::page_overlay(&self.doc, ui, &painter, r, o, z);
        if response.hovered() {
            ui.ctx().set_cursor_icon(if space || self.tool == Pan {
                CursorIcon::Grab
            } else if matches!(self.tool, Select | Lasso) {
                // Ctrl+drag duplicates (WP4).
                if self.frame.mods.command || self.frame.mods.ctrl {
                    CursorIcon::Copy
                } else {
                    CursorIcon::Default
                }
            } else {
                CursorIcon::Crosshair
            });
            if pressed && !space && self.tool != Pan {
                self.lasso.clear();
                self.frame.press_alt = free;
                self.start = Some(q)
            }
            if response.secondary_clicked() {
                self.context_press(q);
            }
            if matches!(self.tool, Select | Lasso) && response.double_clicked() {
                if crate::capwrap::double_click(self, q) || crate::transform::handle_dialog(self, q) {
                    self.start = None
                } else if let Hit::Note(i) = hit_zoom(&self.doc, q, self.zoom) {
                    self.begin_caption(q, Some(i));
                    self.start = None
                } else if crate::stoich::double_click(self, ui.ctx(), q) || crate::table::double_click(self, q) {
                    self.start = None
                } else if let Some(s) = crate::transform::double_click(self, q) {
                    self.selection = s;
                    self.start = None
                }
            }
        }
        response.context_menu(|ui| self.context_menu_ui(ui));
        let mut preview = None;
        if let Some(p) = self.start {
            let shift = ui.input(|i| i.modifiers.shift);
            let lasso = matches!(self.tool, Select | Lasso) && crate::transform::lasso_mode(self)
                || crate::perspective::lassoing(self, p);
            let (d, ids) = if lasso && matches!(hit_zoom(&self.doc, p, self.zoom), Hit::Empty) {
                if self.lasso.is_empty() {
                    self.lasso.push(p)
                }
                if self.lasso.len() < 2048 && (q - *self.lasso.last().unwrap()).length() * z >= 2. {
                    self.lasso.push(q)
                }
                if !released && self.lasso.len() >= 2 {
                    let points: Vec<_> = self.lasso.iter().map(|&v| o + v * z).collect();
                    painter.add(Shape::line(points, Stroke::new(1.7, BLUE)));
                    painter.extend(Shape::dashed_line(
                        &[o + p * z, pos],
                        Stroke::new(1., BLUE),
                        4.,
                        3.,
                    ));
                }
                let ids = if released {
                    self.selection.lassoed(&self.doc, &self.lasso, shift)
                } else {
                    self.selection.clone()
                };
                (self.doc.clone(), ids)
            } else if matches!(self.tool, Select | Lasso) {
                if crate::transform::move_center(self, p, q) {
                    (self.doc.clone(), self.selection.clone())
                } else {
                    if let Some(s) = crate::transform::drag_status(self, p, q) {
                        self.status = s
                    }
                    self.select_drag(p, q, shift)
                }
            } else if let Some(r) = crate::transform::bond_tool_move(self, p, q, shift) {
                r
            } else if let Figure(k) = self.tool {
                let mut v = q - p;
                if shift {
                    if k.linear() || k.single() {
                        let step = std::f32::consts::FRAC_PI_4;
                        v = V::angled((v.angle() / step).round() * step) * v.length()
                    } else {
                        v = vec2(v.x.signum(), v.y.signum()) * v.abs().max_elem()
                    }
                }
                self.gesture(self.tool, p, p + v, free)
            } else {
                self.gesture(self.tool, p, q, free)
            };
            // R15-4: a selection dragged out of the canvas (to a tab or another program).
            crate::dragdrop::track(self, ui.ctx(), p, r, released);
            if released {
                if r.contains(pos) {
                    if self.tool == Number {
                        self.click_number(p, shift)
                    } else if self.tool == Text && self.doc.near(p, 12.).is_some() {
                        if let Some(i) = self.doc.near(p, 12.) {
                            self.open_label_editor(i)
                        }
                    } else if crate::chains::release(self, p, q, free)
                        || crate::table::release(self, p, q)
                        || crate::spectrum::release(self, p, q)
                    {
                    } else if self.tool == Text {
                        let index = self.doc.notes.iter().rposition(|note| {
                            note.layout(self.doc.style)
                                .0
                                .expand(4.)
                                .contains(p.to_pos2())
                        });
                        self.begin_caption(p, index);
                    } else {
                        // Corner scale: ask about the settings (WP-E).
                        let prompt = crate::gestures::prompt_for(self, p, q);
                        if let Some(msg) = crate::gestures::hbond_refusal(self, p) {
                            self.status = msg.into()
                        }
                        if let Some(msg) = crate::perspective::refusal(self, p) {
                            self.status = msg.into()
                        }
                        self.selection = ids;
                        let changed = d != self.doc;
                        self.change(d);
                        if changed {
                            self.frame.prompt = prompt
                        }
                    }
                }
                self.start = None
            } else {
                if matches!(self.tool, Select | Lasso)
                    && !lasso
                    && matches!(hit_zoom(&self.doc, p, self.zoom), Hit::Empty)
                    && d == self.doc
                {
                    painter.rect_filled(
                        Rect::from_two_pos(o + p * z, pos),
                        0.,
                        BLUE.gamma_multiply(0.12),
                    );
                }
                preview = Some(d)
            }
        } else if response.hovered()
            && matches!(self.tool, Ring(..) | Chain | Template | Cyclopentadiene | Chair(_))
        {
            preview = Some(self.gesture(self.tool, q, q, false).0)
        }
        let d = preview.as_ref().unwrap_or(&self.doc);
        let marks = d.marks(self.colors);
        for m in &marks {
            if matches!(m, Mark::Path(..)) {
                m.paint(&painter, o, z, d.style.color(), d.style.stroke, false)
            }
        }
        for &i in &self.selection.figures {
            if let Some(f) = d.figures.get(i) {
                if f.kind == crate::figures::FigureKind::Curve
                    && self.selection.len() == 1
                    && (self.edit_points || matches!(self.tool, Pen(_)))
                {
                    crate::curves::paint_handles(f, &painter, o, z)
                } else if self.edit_points && self.selection.len() == 1 && !f.vertices.is_empty() {
                    for v in f.world_vertices() {
                        painter.circle_filled(o + v * z, 4., BLUE);
                    }
                } else {
                    crate::figures::preview_handles(f, &painter, o, z)
                }
            }
        }
        for &i in &self.selection.notes {
            if let Some(note) = d.notes.get(i) {
                let bounds = note.layout(d.style).0;
                painter.rect_filled(
                    Rect::from_min_max(o + bounds.min.to_vec2() * z, o + bounds.max.to_vec2() * z)
                        .expand(3.),
                    3.,
                    BLUE.gamma_multiply(0.16),
                );
            }
        }
        // Gels and TLC plates selected by Select All (R13-8).
        let boxes = self.selection.gels.iter().filter_map(|&i| d.gels.get(i)).map(|g| g.rect());
        for r in boxes.chain(self.selection.plates.iter().filter_map(|&i| d.plates.get(i)).map(|p| p.rect())) {
            painter.rect_filled(Rect::from_min_max(o + r.min.to_vec2() * z, o + r.max.to_vec2() * z).expand(3.), 3., BLUE.gamma_multiply(0.10));
        }
        let alone = self.selection.len() == 1;
        for &i in &self.selection.arrows {
            if let Some(arrow) = d.arrows.get(i) {
                crate::arrows::paint_selected(arrow, alone, &painter, o, z)
            }
        }
        crate::symbols::paint_selected(&self.selection.symbols, d, &painter, o, z);
        crate::transform::paint_handles(self, d, &painter, o, z);
        crate::capwrap::paint(self, d, &painter, o, z, response.hovered().then_some(q));
        crate::tlc::highlight(self, d, &painter, o, z);
        crate::annotate::paint(self, d, &painter, o, z);
        crate::spectrum::paint(self, d, &painter, o, z, q, response.hovered());
        crate::spectrum_ext::paint(self, &painter, o, z, q);
        crate::spectrum_edit::paint(self, &painter, o, z, q);
        if self.start.is_none() {
            if response.hovered() {
                crate::arrows::paint_hover(d, q, &painter, o, z);
            }
            crate::hotkeys::paint_hotspot(self, d, &painter, o, z);
        }
        if self.numbering {
            for (i, a) in d.atoms.iter().enumerate() {
                painter.text(
                    o + (a.p + vec2(-10., -15.)) * z,
                    Align2::CENTER_CENTER,
                    (i + 1).to_string(),
                    FontId::proportional((10. * z).max(8.)),
                    BLUE,
                );
            }
        }
        if self.stereo.show {
            for m in self.stereo.marks(d) {
                m.paint(&painter, o, z, d.style.color(), d.style.stroke, false)
            }
        }
        for m in marks {
            if !matches!(m, Mark::Path(..)) {
                m.paint(&painter, o, z, d.style.color(), d.style.stroke, false)
            }
        }
        crate::warnings::paint(self, d, &painter, o, z);
        crate::reaction_view::paint(self, d, &painter, o, z, q, response.hovered());
        crate::chains::overlay(self, &painter, o, z, q, free);
        crate::fragment::overlay(self, &painter, o, z, q, free);
        // The second view of the splitter only draws (R6-6).
        if !self.split.passive {
            crate::templates::drop_payload(self, &response, q);
            crate::labels::inline_editor(self, ui, &response, o, z);
        }
        if self.doc.atoms.is_empty()
            && self.doc.notes.is_empty()
            && self.doc.figures.is_empty()
            && self.doc.arrows.is_empty()
            && self.doc.plates.is_empty()
            && self.doc.tables.is_empty()
            && self.doc.gels.is_empty()
            && preview.is_none()
        {
            painter.text(
                c - vec2(0., 18.),
                Align2::CENTER_CENTER,
                "Draw your first structure",
                FontId::proportional(23.),
                INK,
            );
            // The active tool's gesture help, then the labelling tip (R5-1).
            for (k, line) in crate::toolhelp::empty_canvas(self).iter().enumerate() {
                painter.text(
                    c + vec2(0., 14. + 22. * k as f32),
                    Align2::CENTER_CENTER,
                    line,
                    FontId::proportional(if k == 0 { 15. } else { 13.5 }),
                    Color32::GRAY,
                );
            }
        }
    }
}
