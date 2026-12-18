//! Save in place and Save As by extension (R5-1).
//!
//! File ▸ Save writes a document back to the file it came from, in that
//! file's format, for every format Bondpaper can write without turning the
//! drawing into a picture (.bond, .cdxml, .cdx, .mol, .rxn, .cml). Before the
//! first in-place save into a format that cannot hold everything in the
//! drawing, it asks once: keep the format, or save a .bond project instead.
//!
//! Save As offers .bond, .cdxml, .cdx and .mol; the extension of the chosen
//! or typed name selects the writer. A name without a known extension gets
//! the format's extension appended.
use crate::{editor::Editor, files::Result, model::Doc};
use eframe::egui::*;
use std::path::{Path, PathBuf};

/// Save As filters, in dialog order after the current format.
pub const SAVE_AS: [(&str, &str); 4] = [
    ("bond", "Bondpaper project"),
    ("cdxml", "ChemDraw XML (CDXML)"),
    ("cdx", "ChemDraw binary (CDX)"),
    ("mol", "MDL Molfile"),
];
/// Formats File ▸ Save writes back to the file the document was opened from.
pub const IN_PLACE: [&str; 6] = ["bond", "cdxml", "cdx", "mol", "rxn", "cml"];
/// Document (not image) formats `encode` writes.
const DOCUMENTS: [&str; 12] = ["bond", "cdxml", "cdx", "mol", "rxn", "sdf", "rdf", "rgf", "smi", "cml", "svg", "pdf"];

/// Lower-case extension of `p`.
pub fn ext_of(p: &Path) -> Option<String> {
    p.extension().map(|x| x.to_string_lossy().to_lowercase())
}
/// True when `encode` has a writer for `ext`.
pub fn writable(ext: &str) -> bool {
    DOCUMENTS.contains(&ext) || crate::imgexport::ImageFormat::from_ext(ext).is_some()
}
/// The writer's canonical extension name (`jpeg` → `jpg`, `tiff` → `tif`).
fn canonical(ext: &str) -> String {
    match crate::imgexport::ImageFormat::from_ext(ext) {
        Some(f) => f.ext().to_string(),
        None => ext.to_string(),
    }
}
/// The file to write and the format to write it in: a name ending in a
/// known extension keeps it and selects that writer; any other name gets
/// `wanted`'s extension appended.
pub fn resolve(p: PathBuf, wanted: &str) -> (PathBuf, String) {
    match ext_of(&p) {
        Some(x) if writable(&x) => (p, canonical(&x)),
        Some(_) => {
            let mut s = p.into_os_string();
            s.push(format!(".{wanted}"));
            (PathBuf::from(s), wanted.to_string())
        }
        None => (p.with_extension(wanted), wanted.to_string()),
    }
}
/// The format File ▸ Save keeps for a document that has a file: .bond for a
/// project, else the opened file's own format when Bondpaper writes it.
pub fn in_place_ext(e: &Editor) -> Option<&'static str> {
    if e.path.is_some() {
        return Some("bond");
    }
    let x = e.source.as_deref().and_then(ext_of)?;
    IN_PLACE.iter().copied().find(|f| *f == x)
}
/// The existing file File ▸ Save overwrites when writing `ext`.
pub fn target(e: &Editor, ext: &str) -> Option<PathBuf> {
    if ext == "bond" {
        return e.path.clone();
    }
    e.source.clone().filter(|p| ext_of(p).as_deref() == Some(ext))
}

/// The bytes of `d` in format `ext` (a canonical writer extension).
pub fn encode(d: &Doc, ext: &str, colors: bool, label: &str) -> Result<Vec<u8>> {
    if let Some(f) = crate::imgexport::ImageFormat::from_ext(ext) {
        // PNG, BMP, TIF, JPG, GIF, EMF, WMF and EPS (WP-G).
        return crate::imgexport::export(d, f, colors, crate::imgexport::ImageOptions::saved());
    }
    crate::files::check_plates(d, ext)?;
    Ok(match ext {
        "pdf" => crate::print::pdf(d, colors, label)?,
        "cdx" => d.to_cdx()?,
        "svg" => d.svg(colors).into_bytes(),
        // Stereo flag options may ask for V3000 (R4-3).
        "mol" => crate::prefs::molfile(d)?.into_bytes(),
        "rxn" => d.to_rxn()?.into_bytes(),
        "sdf" => d.to_sdf()?.into_bytes(),
        "rdf" => crate::rdf::write(d)?.into_bytes(),
        "rgf" => crate::rdf::rgfile(d)?.into_bytes(),
        "smi" => d.smiles()?.into_bytes(),
        "cml" => crate::cml::write(d)?.into_bytes(),
        // Atom maps travel as reaction-step maps (R7-1).
        "cdxml" => d.cdxml().into_bytes(),
        // With the definitions of the monomers its residues use (R14-4) and
        // the structures of labels read from their nodes (R14-0).
        "bond" => match crate::monomer_libs::for_bond(d) {
            Some(c) => crate::nickname_read::bond_json(&c),
            None => crate::nickname_read::bond_json(d),
        }?
        .into_bytes(),
        other => return Err(format!("Bondpaper cannot write .{other} files")),
    })
}
/// Reads back bytes written by `encode`.
fn decode(bytes: &[u8], ext: &str) -> Result<Doc> {
    if ext == "cdx" {
        Doc::from_cdx(bytes)
    } else {
        Doc::parse(&String::from_utf8_lossy(bytes), ext)
    }
}

/// What saving `d` as `ext` would lose, found by writing the file and
/// reading it back: `Ok(None)` when everything comes back, `Ok(Some(list))`
/// for what is dropped, `Err` when the format cannot be written at all.
pub fn losses(d: &Doc, ext: &str) -> Result<Option<String>> {
    if ext == "bond" {
        return Ok(None);
    }
    let back = encode(d, ext, false, "").and_then(|b| decode(&b, ext))?;
    let numbers = |d: &Doc| d.atoms.iter().filter(|a| !a.number.empty()).count();
    let maps = |d: &Doc| d.atoms.iter().filter(|a| a.map != 0).count();
    // Highlights (R6-1): atoms and bonds with a highlight colour.
    let highlights = |d: &Doc| {
        d.atoms.iter().filter(|a| a.highlight.is_some()).count()
            + (0..d.bonds.len()).filter(|&k| d.meta(k).highlight.is_some()).count()
    };
    let counts = |d: &Doc| {
        let fixed = [
            (d.atoms.len(), "atoms"),
            (d.bonds.len(), "bonds"),
            (d.notes.len(), "captions"),
            (d.figures.len(), "shapes"),
            (d.arrows.len(), "arrows"),
            (d.symbols.len(), "chemical symbols"),
            (d.plates.len(), "TLC plates"),
            (d.gels.len(), "gel plates"),
            (d.tables.len(), "tables"),
            (d.grids.len(), "stoichiometry grids"),
            (d.groups.len(), "groups"),
            (d.ring_circles.len(), "ring circles"),
            (d.ring_fills.len(), "ring fills"),
            (highlights(d), "highlights"),
            (crate::cdxml_compat::live_steps(d), "reaction steps"),
            (d.attachments.len(), "multicenter attachments"),
            (d.stereo_flags.len(), "stereo flags"),
            (d.annotations.len(), "annotations"),
            (d.data_attachments.len(), "attached data"),
            (numbers(d), "atom numbers"),
            (maps(d), "atom maps"),
            // Round-5 content (R5 review): typed document properties and
            // 3D depth.
            (d.properties.len(), "document properties"),
            (d.atoms.iter().filter(|a| a.z != 0.).count(), "atom depths"),
        ];
        // Display attributes (R7-1): rotation, alignment, shown stereo,
        // arrowheads, page tiling, linked captions…
        fixed
            .into_iter()
            .chain(crate::cdxml_attrs::counts(d))
            // Fills, shading, shadows, block arrows, background (R8-F).
            .chain(crate::fills::counts(d))
            // Orbital types, arcs, single brackets and daggers (R8-O).
            .chain(crate::orbitals::counts(d))
            // Page exchange, label display, perspective flags (R9-X) and
            // page definitions (R9-5).
            .chain(crate::page_exchange::counts(d))
            .chain(crate::node_display::counts(d))
            .collect::<Vec<_>>()
    };
    let lost: Vec<String> = counts(d)
        .iter()
        .zip(counts(&back))
        .filter(|(a, b)| b.0 < a.0)
        .map(|(a, b)| format!("{} {}", a.0 - b.0, a.1))
        .collect();
    Ok((!lost.is_empty()).then(|| lost.join(", ")))
}

/// Format for the first save of a new document when "Save new documents
/// as" is automatic (R6-3): CDXML, which ChemDraw users can open, when it
/// keeps everything in the drawing; otherwise .bond, with the reason.
pub fn new_document_format(d: &Doc) -> (&'static str, Option<String>) {
    match losses(d, "cdxml") {
        Ok(None) => ("cdxml", None),
        Ok(Some(lost)) => ("bond", Some(format!("Saved as .bond because CDXML would lose {lost}"))),
        Err(e) => ("bond", Some(format!("Saved as .bond because CDXML cannot hold this drawing: {e}"))),
    }
}

/// CDXML elements the reader turns into drawing objects, plus those that
/// only carry formatting or are rebuilt from the structure (bracket
/// attachments and crossing bonds). Anything else in an opened file is
/// dropped on reading, so saving over that file would delete it.
const READ_TAGS: &[&str] = &[
    "CDXML", "page", "fragment", "n", "b", "t", "s", "font", "fonttable", "color", "colortable", "represent",
    "group", "graphic", "curve", "arrow", "tlcplate", "tlclane", "tlcspot", "gepplate", "geplane", "gepband",
    "table", "objecttag", "annotation", "property", "bracketedgroup", "bracketattachment", "crossingbond",
    // R6-1: reaction schemes, pictures, ring fills and highlights, table
    // cells (merged into the page) and their borders (drawn as lines).
    "scheme", "step", "embeddedobject", "ColoredMolecularArea",
    // R6-5: BioDraw shapes and plasmid maps.
    "bioshape", "plasmidmap", "plasmidregion", "plasmidmarker",
    // R6-6: spectra.
    "spectrum",
    // R7-1: linked captions.
    "chemicalproperty",
    // R11-3: document properties in ChemDraw's form.
    "DocumentProperties", "Property",
];
/// Objects in CDXML text that Bondpaper drops on reading, as "2 spectrum,
/// 1 curve" (element name and count), or `None`.
pub fn unread_cdxml(text: &str) -> Option<String> {
    let xml = roxmltree::Document::parse_with_options(
        text,
        roxmltree::ParsingOptions {
            allow_dtd: true,
            nodes_limit: 4_000_000,
        },
    )
    .ok()?;
    let root = xml.root_element();
    let mut seen: Vec<(String, usize)> = vec![];
    let mut note = |name: &str| match seen.iter_mut().find(|x| x.0 == name) {
        Some(x) => x.1 += 1,
        None => seen.push((name.to_string(), 1)),
    };
    for n in root.descendants().filter(|n| n.is_element()) {
        let name = n.tag_name().name();
        // Cell borders of a table are drawn as lines (R6-1).
        let cell_border = name == "border" && n.ancestors().any(|a| a.has_tag_name("table"));
        // A gel band's value marker is read with its band (R10-3).
        let band_marker = name == "marker" && n.parent_element().is_some_and(|p| p.has_tag_name("gepband"));
        if !READ_TAGS.contains(&name) && !cell_border && !band_marker {
            note(name);
        }
    }
    // Objects the reader skipped (unknown graphics, curves it cannot
    // shape, unreadable atoms…) (R6-1).
    let mut all = crate::cdxml_compat::Skipped(seen);
    if let Ok((_, skipped)) = Doc::xml_report(text) {
        all.merge(&skipped)
    }
    all.list()
}
/// Objects in the file at `p` that Bondpaper cannot read (CDX and CDXML).
pub fn unread_in(p: &Path) -> Option<String> {
    match ext_of(p)?.as_str() {
        "cdxml" => unread_cdxml(&std::fs::read_to_string(p).ok()?),
        "cdx" => {
            let bytes = std::fs::read(p).ok()?;
            let text = crate::cdx::to_cdxml(&bytes).ok()?;
            let list: Vec<String> = unread_cdxml(&text).into_iter().chain(crate::cdx::unread_note(&bytes)).collect();
            (!list.is_empty()).then(|| list.join(", "))
        }
        // A molfile's name and comment lines and anything after M  END are
        // not kept: Bondpaper writes its own header.
        "mol" => {
            let text = std::fs::read_to_string(p).ok()?;
            let lines: Vec<&str> = text.lines().collect();
            let mut list = vec![];
            if lines.first().is_some_and(|l| !l.trim().is_empty() && l.trim() != "Bondpaper") {
                list.push("the molecule name");
            }
            if lines.get(2).is_some_and(|l| !l.trim().is_empty()) {
                list.push("the comment line");
            }
            if let Some(end) = lines.iter().position(|l| l.starts_with("M  END")) {
                if lines[end + 1..].iter().any(|l| !l.trim().is_empty()) {
                    list.push("data after M  END");
                }
            }
            (!list.is_empty()).then(|| list.join(", "))
        }
        _ => None,
    }
}

/// The in-place format question and what to do after the save.
#[derive(Clone, Debug, PartialEq)]
pub struct Question {
    pub ext: &'static str,
    pub reason: String,
    /// False when the format cannot hold the drawing at all.
    pub can_keep: bool,
    pub then: Option<&'static str>,
}
#[derive(Default)]
pub struct SaveFlow {
    pub question: Option<Question>,
    /// The file whose format the user chose to keep (asked once).
    pub kept: Option<PathBuf>,
    /// Objects in the opened file that Bondpaper could not read (`unread_in`):
    /// saving over that file asks first, every time, until it has been
    /// overwritten once.
    pub unread: Option<String>,
}

/// The Save As dialog: the document's format first, then the others.
pub fn dialog(e: &Editor, ext: &str, native: bool) -> Option<PathBuf> {
    let mut d = crate::docstyle::dialog();
    let first = SAVE_AS.iter().find(|f| f.0 == ext);
    match first {
        Some((x, name)) if native => d = d.add_filter(*name, &[*x]),
        _ => d = d.add_filter(ext.to_uppercase(), &[ext]),
    }
    if native {
        for (x, name) in SAVE_AS.iter().filter(|f| f.0 != ext) {
            d = d.add_filter(*name, &[*x]);
        }
    }
    if let Some(dir) = e.path.as_ref().or(e.source.as_ref()).and_then(|p| p.parent()).filter(|p| p.is_dir()) {
        d = d.set_directory(dir);
    }
    d.set_file_name(proposed_name(e, ext)).save_file()
}
/// The file name the Save dialog proposes: the document's own name, or
/// "Structure", with the extension of the format being written.
pub fn proposed_name(e: &Editor, ext: &str) -> String {
    let stem = e
        .path
        .as_ref()
        .or(e.source.as_ref())
        .and_then(|p| p.file_stem())
        .map_or_else(|| "Structure".to_string(), |s| s.to_string_lossy().into_owned());
    format!("{stem}.{ext}")
}

impl Editor {
    /// File ▸ Save / Save As in the document's format. Asks first when an
    /// in-place save would lose content; `then` runs after a successful save
    /// (Close or Exit from the "Save changes?" prompt).
    pub fn save_native(&mut self, save_as: bool, then: Option<&'static str>) -> bool {
        // Required document properties first (R5-5).
        if self.hold_save_for_properties(save_as, then) {
            return false;
        }
        let (ext, why) = crate::prefs::save_choice(self);
        if !save_as && ext != "bond" {
            if let Some(p) = target(self, ext) {
                // Objects in the file that Bondpaper did not read would be
                // deleted by writing over it: always ask (R5-1 review).
                let unread = self.save_flow.unread.clone().map(|u| {
                    format!("{} holds objects Bondpaper cannot read or write ({u}); saving over it deletes them.", self.filename())
                });
                if unread.is_some() || self.save_flow.kept.as_ref() != Some(&p) {
                    let (reason, can_keep) = match losses(&self.doc, ext) {
                        Ok(None) => (None, true),
                        Ok(Some(lost)) => (Some(format!(".{ext} cannot keep everything in this drawing: {lost}.")), true),
                        Err(e) => (Some(format!("This drawing cannot be saved as .{ext}: {e}.")), false),
                    };
                    let reason = match (unread, reason) {
                        (Some(u), Some(r)) => Some(format!("{u} {r}")),
                        (u, r) => u.or(r),
                    };
                    if let Some(reason) = reason {
                        self.save_flow.question = Some(Question { ext, reason, can_keep, then });
                        self.pending = None;
                        return false;
                    }
                }
            }
        }
        let ok = self.finish_save(ext, save_as, then);
        if let Some(why) = why.filter(|_| ok) {
            self.status = format!("{} · {why}", self.status);
        }
        ok
    }
    fn finish_save(&mut self, ext: &str, save_as: bool, then: Option<&'static str>) -> bool {
        let ok = self.write_native(ext, save_as);
        if ok {
            if let Some(cmd) = then {
                self.pending = None;
                self.command = Some(cmd)
            }
        }
        ok
    }
    /// Answers the format question: keep the file's format, or save a .bond
    /// project (Save As) instead.
    pub fn answer_save_question(&mut self, keep: Option<bool>) {
        let Some(q) = self.save_flow.question.take() else { return };
        match keep {
            Some(true) if q.can_keep => {
                self.save_flow.kept = target(self, q.ext);
                if self.finish_save(q.ext, false, q.then) {
                    // The file now holds only what Bondpaper wrote.
                    self.save_flow.unread = None;
                }
            }
            Some(false) => {
                self.finish_save("bond", true, q.then);
            }
            _ => {}
        }
    }
    /// The "keep this format?" window.
    pub fn save_question_ui(&mut self, ctx: &Context) {
        let Some(q) = self.save_flow.question.clone() else { return };
        let mut answer = None;
        Modal::new(Id::new("save-format")).show(ctx, |ui| {
            ui.heading(format!("Save {} as .{}?", self.filename(), q.ext));
            ui.label(&q.reason);
            ui.label(if self.save_flow.unread.is_some() {
                "Save as .bond… keeps the original file as it is."
            } else {
                "A .bond project keeps it all."
            });
            ui.add_space(6.);
            ui.horizontal(|ui| {
                if ui.add_enabled(q.can_keep, Button::new(format!("Keep .{}", q.ext))).clicked() {
                    answer = Some(Some(true))
                }
                if ui.button("Save as .bond…").clicked() {
                    answer = Some(Some(false))
                }
                if ui.button("Cancel").clicked() {
                    answer = Some(None)
                }
            });
        });
        if let Some(a) = answer {
            self.answer_save_question(a)
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use emath::vec2;

    fn scratch(name: &str) -> PathBuf {
        let d = std::env::temp_dir().join(format!("bondpaper-r51-{name}-{}", std::process::id()));
        let _ = std::fs::remove_dir_all(&d);
        std::fs::create_dir_all(&d).unwrap();
        d
    }
    /// Opens `p`, adds a methyl to atom 0 and presses Ctrl+S.
    fn edit_and_save(p: &Path) -> Editor {
        let mut e = Editor::default();
        e.load(p.to_path_buf()).unwrap();
        let n = e.doc.atoms.len();
        let mut d = e.doc.clone();
        let j = d.add(d.atoms[0].p + vec2(0., 40.), "C");
        d.link(0, j, 1);
        e.change(d);
        assert_eq!(e.doc.atoms.len(), n + 1);
        e.exec(crate::commands::Cmd::Save, &Context::default());
        e
    }

    #[test]
    fn ctrl_s_rewrites_an_opened_cdx_in_place() {
        let dir = scratch("cdx");
        let p = dir.join("x.cdx");
        std::fs::write(&p, Doc::from_smiles("CCO").unwrap().to_cdx().unwrap()).unwrap();
        let e = edit_and_save(&p);
        assert!(e.error.is_none(), "{:?}", e.error);
        assert!(e.save_flow.question.is_none());
        assert!(e.doc == e.saved, "saved state follows the file");
        assert_eq!(e.source.as_deref(), Some(p.as_path()));
        assert!(e.path.is_none());
        let back = Doc::from_cdx(&std::fs::read(&p).unwrap()).unwrap();
        assert_eq!(back.atoms.len(), 4, "the edit is in the file");
        assert!(!dir.join("x.bond").exists());
        let _ = std::fs::remove_dir_all(&dir);
    }

    #[test]
    fn ctrl_s_rewrites_cdxml_and_mol_in_place() {
        let dir = scratch("cdxml");
        for ext in ["cdxml", "mol"] {
            let p = dir.join(format!("x.{ext}"));
            let d = Doc::from_smiles("CCN").unwrap();
            let text = if ext == "mol" { d.to_mol().unwrap() } else { d.cdxml() };
            std::fs::write(&p, text).unwrap();
            let e = edit_and_save(&p);
            assert!(e.error.is_none(), "{ext}: {:?}", e.error);
            assert!(e.doc == e.saved, "{ext}");
            let back = crate::shell::read_doc(&p).unwrap();
            assert_eq!(back.atoms.len(), 4, "{ext}");
        }
        let _ = std::fs::remove_dir_all(&dir);
    }

    #[test]
    fn content_the_format_cannot_hold_asks_once() {
        let dir = scratch("ask");
        let p = dir.join("x.mol");
        std::fs::write(&p, Doc::from_smiles("CC").unwrap().to_mol().unwrap()).unwrap();
        let mut e = Editor::default();
        e.load(p.clone()).unwrap();
        // Atom numbers do not travel in a molfile.
        let mut d = e.doc.clone();
        d.atoms[0].number.text = "1".into();
        e.change(d);
        let ctx = Context::default();
        e.exec(crate::commands::Cmd::Save, &ctx);
        let q = e.save_flow.question.clone().expect("asks");
        assert_eq!(q.ext, "mol");
        assert!(q.can_keep && q.reason.contains("1 atom numbers"), "{}", q.reason);
        assert!(e.doc != e.saved, "nothing written yet");
        // Keep the molfile.
        e.answer_save_question(Some(true));
        assert!(e.error.is_none() && e.doc == e.saved);
        // Asked once: the next save goes straight through.
        let mut d = e.doc.clone();
        d.atoms[1].number.text = "2".into();
        e.change(d);
        e.exec(crate::commands::Cmd::Save, &ctx);
        assert!(e.save_flow.question.is_none() && e.doc == e.saved);
        // A caption cannot be written to a molfile at all: Keep is refused,
        // Cancel leaves the document unsaved.
        let mut f = Editor::default();
        f.load(p.clone()).unwrap();
        let mut d = f.doc.clone();
        d.notes.push(crate::captions::Caption::plain(vec2(0., 80.), "x".into()));
        f.change(d);
        f.exec(crate::commands::Cmd::Save, &ctx);
        assert!(!f.save_flow.question.as_ref().unwrap().can_keep);
        f.answer_save_question(Some(true));
        assert!(f.save_flow.question.is_none() && f.doc != f.saved && f.error.is_none());
        f.exec(crate::commands::Cmd::Save, &ctx);
        f.answer_save_question(None);
        assert!(f.save_flow.question.is_none() && f.doc != f.saved);
        let _ = std::fs::remove_dir_all(&dir);
    }

    #[test]
    fn save_as_picks_the_writer_from_the_extension() {
        let dir = scratch("saveas");
        // A typed or chosen known extension selects that writer.
        assert_eq!(resolve(dir.join("y.cdxml"), "bond"), (dir.join("y.cdxml"), "cdxml".into()));
        assert_eq!(resolve(dir.join("y.CDX"), "bond").1, "cdx");
        assert_eq!(resolve(dir.join("y.jpeg"), "png").1, "jpg");
        // No or an unknown extension appends the format's own.
        assert_eq!(resolve(dir.join("y"), "cdxml"), (dir.join("y.cdxml"), "cdxml".into()));
        assert_eq!(resolve(dir.join("y.v2"), "bond"), (dir.join("y.v2.bond"), "bond".into()));
        // Save As "y.cdxml" from a new document writes CDXML and makes it
        // the document's file.
        let mut e = Editor {
            doc: Doc::from_smiles("c1ccccc1O").unwrap(),
            ..Default::default()
        };
        let p = dir.join("y.cdxml");
        assert!(e.write_to(p.clone(), "bond", true).unwrap());
        let text = std::fs::read_to_string(&p).unwrap();
        assert!(text.contains("<CDXML"), "{}", &text[..80.min(text.len())]);
        assert_eq!(crate::shell::read_doc(&p).unwrap().atoms.len(), 7);
        assert!(e.doc == e.saved && e.source.as_deref() == Some(p.as_path()) && e.path.is_none());
        // Ctrl+S now stays in CDXML.
        assert_eq!(crate::prefs::save_ext(&e), "cdxml");
        // …and Save As "z.bond" turns it into a project.
        let z = dir.join("z.bond");
        assert!(e.write_to(z.clone(), "cdxml", true).unwrap());
        assert_eq!(e.path.as_deref(), Some(z.as_path()));
        assert_eq!(crate::prefs::save_ext(&e), "bond");
        let _ = std::fs::remove_dir_all(&dir);
    }

    #[test]
    fn in_place_formats() {
        let mut e = Editor::default();
        assert_eq!(in_place_ext(&e), None);
        for ext in IN_PLACE {
            e.source = Some(format!("a.{}", ext.to_uppercase()).into());
            assert_eq!(in_place_ext(&e), Some(ext));
        }
        // SDF and SMILES files hold more than one drawing: Save asks for a
        // new file.
        e.source = Some("a.sdf".into());
        assert_eq!(in_place_ext(&e), None);
        // A new file in the format for new documents: CDXML by default
        // since R6-3; an empty drawing is a valid CDXML document since R6-1.
        assert_eq!(crate::prefs::save_ext(&e), "cdxml");
        let d = Doc::from_smiles("CCO").unwrap();
        for ext in IN_PLACE.iter().filter(|x| **x != "rxn") {
            assert_eq!(losses(&d, ext), Ok(None), "{ext}");
        }
        // A reaction file needs a reaction: Save explains instead of writing.
        assert!(losses(&d, "rxn").is_err());
    }
}
