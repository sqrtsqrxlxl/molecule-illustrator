//! File ▸ Print… (WP-G): printer choice, page range or selection only,
//! copies, scaling 25–400 %, print background colour and print to file.
//!
//! The job is built as page SVGs (the same pages as PDF export, see
//! `crate::print`). On Windows the pages are rendered and sent straight to the
//! chosen printer through GDI (no PDF handler involved); elsewhere the job
//! PDF goes to `lp`. Print to file writes the job as a PDF.
use crate::{files::Result, model::Doc, style::Paper};
use eframe::egui::{self, vec2, Vec2};

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Range {
    All,
    /// First and last page, 1-based and inclusive.
    Pages(usize, usize),
    /// Only the selected objects.
    Selection,
}

#[derive(Clone, Debug, PartialEq)]
pub struct PrintOptions {
    pub printer: String,
    pub range: Range,
    pub copies: u16,
    /// Scaling in percent (25–400); 100 fits the drawing to the pages.
    pub scale: f32,
    pub background: bool,
    pub to_file: bool,
}
impl Default for PrintOptions {
    fn default() -> Self {
        Self {
            printer: String::new(),
            range: Range::All,
            copies: 1,
            scale: 100.,
            background: false,
            to_file: false,
        }
    }
}
impl PrintOptions {
    pub fn valid(&self) -> bool {
        (1..=99).contains(&self.copies)
            && (25.0..=400.).contains(&self.scale)
            && match self.range {
                Range::Pages(a, b) => a >= 1 && a <= b,
                _ => true,
            }
    }
    fn zoom(&self) -> Option<f32> {
        ((self.scale - 100.).abs() > 0.01).then_some(self.scale / 100.)
    }
}

/// The printed pages of a job as SVGs and their size in points. `selection`
/// is the selected objects (for Range::Selection).
pub fn job_pages(
    d: &Doc,
    selection: Option<&Doc>,
    o: &PrintOptions,
    colored: bool,
    file: &str,
) -> Result<(Vec<String>, Vec2)> {
    if !o.valid() {
        return Err("Check the print settings".into());
    }
    let source = match o.range {
        Range::Selection => selection.ok_or("Nothing is selected")?,
        _ => d,
    };
    let doc = crate::docsettings::for_print(source, o.background);
    let (pages, size) = if doc.style.paper == Paper::Drawing {
        // Fit drawing: one page the size of the drawing.
        let svg = doc.svg(colored);
        let k = doc.style.scale * doc.style.page_scale * o.zoom().unwrap_or(1.);
        let tree = crate::style::parse_svg(&svg)?;
        let size = vec2(tree.size().width(), tree.size().height()) * k;
        let (w, h) = (size.x, size.y);
        (
            vec![format!(
                r#"<svg xmlns="http://www.w3.org/2000/svg" width="{w}" height="{h}" viewBox="0 0 {w} {h}"><g transform="scale({k})">{svg}</g></svg>"#
            )],
            size,
        )
    } else {
        let pages = crate::print::page_svgs_at(&doc, colored, file, o.zoom());
        (pages, crate::print::layout(&doc).page)
    };
    let pages = match o.range {
        Range::Pages(a, b) => {
            let picked: Vec<String> = pages
                .into_iter()
                .enumerate()
                .filter(|(i, _)| (a..=b).contains(&(i + 1)))
                .map(|(_, p)| p)
                .collect();
            if picked.is_empty() {
                return Err(format!("The document has no page {a}"));
            }
            picked
        }
        _ => pages,
    };
    Ok((pages, size))
}

/// Number of pages the document prints on.
pub fn page_count(d: &Doc) -> usize {
    if d.style.paper == Paper::Drawing {
        1
    } else {
        d.print.pages()
    }
}

/// The job as a PDF; `copies` collated copies when `with_copies`.
pub fn job_pdf(pages: &[String], size: Vec2, copies: u16, with_copies: bool) -> Result<Vec<u8>> {
    let n = if with_copies { copies.max(1) as usize } else { 1 };
    let all: Vec<String> = (0..n).flat_map(|_| pages.iter().cloned()).collect();
    crate::print::pdf_pages(&all, size)
}

/// Installed printers, the default first.
pub fn printers() -> Vec<String> {
    let mut list = sys::printers();
    if let Some(def) = sys::default_printer() {
        list.retain(|p| *p != def);
        list.insert(0, def)
    }
    list
}

/// Renders a page SVG to opaque pixels at `dpi`.
pub fn render_page(svg: &str, dpi: f32) -> Result<resvg::tiny_skia::Pixmap> {
    use resvg::tiny_skia;
    let tree = crate::style::parse_svg(svg)?;
    let k = dpi / 72.;
    let w = (tree.size().width() * k).ceil() as u32;
    let h = (tree.size().height() * k).ceil() as u32;
    if w == 0 || h == 0 || u64::from(w) * u64::from(h) > 80_000_000 {
        return Err("Page too large to print".into());
    }
    let mut px = tiny_skia::Pixmap::new(w, h).ok_or("Invalid page size")?;
    px.fill(tiny_skia::Color::WHITE);
    resvg::render(&tree, tiny_skia::Transform::from_scale(k, k), &mut px.as_mut());
    Ok(px)
}

/// Sends the job to `printer` (`copies` collated copies), asking the driver
/// for the paper size, orientation and bin in `media` (Page Setup).
pub fn send(
    pages: &[String],
    size: Vec2,
    printer: &str,
    copies: u16,
    title: &str,
    media: Option<crate::pagesize::Media>,
) -> Result<()> {
    sys::send(pages, size, printer, copies.max(1), title, None, media)
}

#[cfg(windows)]
mod sys {
    use super::*;
    use windows_sys::Win32::{
        Graphics::{Gdi::*, Printing::*},
        Storage::Xps::*,
    };

    fn wide(s: &str) -> Vec<u16> {
        s.encode_utf16().chain(Some(0)).collect()
    }
    unsafe fn from_wide(p: *const u16) -> String {
        if p.is_null() {
            return String::new();
        }
        let mut n = 0;
        // SAFETY: `p` is a NUL-terminated string written by the spooler.
        while unsafe { *p.add(n) } != 0 {
            n += 1
        }
        // SAFETY: the `n` characters before the terminator are initialised.
        String::from_utf16_lossy(unsafe { std::slice::from_raw_parts(p, n) })
    }

    pub fn printers() -> Vec<String> {
        let flags = PRINTER_ENUM_LOCAL | PRINTER_ENUM_CONNECTIONS;
        let (mut needed, mut count) = (0u32, 0u32);
        // SAFETY: a size query with a null buffer.
        unsafe { EnumPrintersW(flags, std::ptr::null(), 4, std::ptr::null_mut(), 0, &mut needed, &mut count) };
        if needed == 0 {
            return vec![];
        }
        // u64 storage keeps the PRINTER_INFO_4W array aligned.
        let mut buf = vec![0u64; (needed as usize).div_ceil(8)];
        // SAFETY: the buffer holds `needed` bytes.
        let ok = unsafe {
            EnumPrintersW(flags, std::ptr::null(), 4, buf.as_mut_ptr().cast(), needed, &mut needed, &mut count)
        };
        if ok == 0 {
            return vec![];
        }
        let info = buf.as_ptr().cast::<PRINTER_INFO_4W>();
        (0..count as usize)
            // SAFETY: the spooler wrote `count` entries whose strings live in `buf`.
            .map(|i| unsafe { from_wide((*info.add(i)).pPrinterName) })
            .filter(|n| !n.is_empty())
            .collect()
    }

    pub fn default_printer() -> Option<String> {
        let mut len = 0u32;
        // SAFETY: size query.
        unsafe { GetDefaultPrinterW(std::ptr::null_mut(), &mut len) };
        if len == 0 {
            return None;
        }
        let mut buf = vec![0u16; len as usize];
        // SAFETY: the buffer has `len` characters.
        let ok = unsafe { GetDefaultPrinterW(buf.as_mut_ptr(), &mut len) };
        // SAFETY: NUL-terminated on success.
        (ok != 0).then(|| unsafe { from_wide(buf.as_ptr()) })
    }

    /// The printer's DEVMODE (driver part included) with `m` applied, as
    /// 8-byte aligned storage; `None` when the driver refuses.
    fn devmode(name: &[u16], m: crate::pagesize::Media) -> Option<Vec<u64>> {
        use windows_sys::Win32::Foundation::HANDLE;
        let mut h: HANDLE = std::ptr::null_mut();
        // SAFETY: `name` is NUL-terminated; `h` receives the handle.
        if unsafe { OpenPrinterW(name.as_ptr(), &mut h, std::ptr::null()) } == 0 {
            return None;
        }
        let null = std::ptr::null_mut();
        // SAFETY: size query (fMode 0) on an open printer.
        let size = unsafe { DocumentPropertiesW(null, h, name.as_ptr(), null.cast(), std::ptr::null(), 0) };
        let result = (|| {
            if size < std::mem::size_of::<DEVMODEW>() as i32 {
                return None;
            }
            let mut buf = vec![0u64; (size as usize).div_ceil(8)];
            let dm = buf.as_mut_ptr().cast::<DEVMODEW>();
            // SAFETY: `buf` holds `size` bytes for the driver's DEVMODE.
            if unsafe { DocumentPropertiesW(null, h, name.as_ptr(), dm, std::ptr::null(), DM_OUT_BUFFER) } < 0 {
                return None;
            }
            // SAFETY: `dm` points at the DEVMODE just written.
            unsafe {
                let d = &mut *dm;
                let f = &mut d.Anonymous1.Anonymous1;
                f.dmOrientation = if m.landscape { DMORIENT_LANDSCAPE as i16 } else { DMORIENT_PORTRAIT as i16 };
                d.dmFields |= DM_ORIENTATION;
                if m.paper != 0 {
                    f.dmPaperSize = m.paper;
                    d.dmFields |= DM_PAPERSIZE;
                    d.dmFields &= !(DM_PAPERLENGTH | DM_PAPERWIDTH);
                } else {
                    f.dmPaperSize = 0;
                    f.dmPaperWidth = m.size_mm10.0;
                    f.dmPaperLength = m.size_mm10.1;
                    d.dmFields |= DM_PAPERLENGTH | DM_PAPERWIDTH;
                    d.dmFields &= !DM_PAPERSIZE;
                }
                if m.source != 0 {
                    f.dmDefaultSource = m.source as i16;
                    d.dmFields |= DM_DEFAULTSOURCE;
                }
            }
            // Let the driver validate and merge the changes.
            // SAFETY: in and out buffers are the same complete DEVMODE.
            let ok = unsafe {
                DocumentPropertiesW(null, h, name.as_ptr(), dm, dm, DM_IN_BUFFER | DM_OUT_BUFFER)
            };
            (ok >= 0).then_some(buf)
        })();
        // SAFETY: opened above.
        unsafe { ClosePrinter(h) };
        result
    }

    /// `output`: spool to this file instead of the printer port.
    pub fn send(
        pages: &[String],
        size: Vec2,
        printer: &str,
        copies: u16,
        title: &str,
        output: Option<&std::path::Path>,
        media: Option<crate::pagesize::Media>,
    ) -> Result<()> {
        let name = wide(printer);
        let driver = wide("WINSPOOL");
        // The driver's DEVMODE with the Page Setup paper, orientation and
        // bin merged in; a null DEVMODE uses the printer defaults.
        let mode = media.and_then(|m| devmode(&name, m));
        let mode_ptr = mode
            .as_ref()
            .map_or(std::ptr::null(), |b| b.as_ptr().cast::<DEVMODEW>());
        // SAFETY: valid NUL-terminated strings; `mode` (when set) is a
        // complete driver DEVMODE that outlives the call.
        let dc = unsafe { CreateDCW(driver.as_ptr(), name.as_ptr(), std::ptr::null(), mode_ptr) };
        if dc.is_null() {
            return Err(format!("Cannot open printer {printer}"));
        }
        let result = (|| {
            // SAFETY: `dc` is a printer DC.
            let caps = |i: u32| unsafe { GetDeviceCaps(dc, i as i32) };
            let dpi_x = caps(LOGPIXELSX).max(72) as f32;
            let dpi_y = caps(LOGPIXELSY).max(72) as f32;
            let (off_x, off_y) = (caps(PHYSICALOFFSETX), caps(PHYSICALOFFSETY));
            let doc_name = wide(title);
            let out = output.map(|p| wide(&p.to_string_lossy()));
            let info = DOCINFOW {
                cbSize: std::mem::size_of::<DOCINFOW>() as i32,
                lpszDocName: doc_name.as_ptr(),
                lpszOutput: out.as_ref().map_or(std::ptr::null(), |o| o.as_ptr()),
                lpszDatatype: std::ptr::null(),
                fwType: 0,
            };
            // SAFETY: `info` and its strings outlive the call.
            if unsafe { StartDocW(dc, &info) } <= 0 {
                return Err("The printer refused the job".to_string());
            }
            // Render at most 300 dpi; GDI scales to the device.
            let dpi = dpi_x.min(300.);
            for _ in 0..copies {
                for svg in pages {
                    let px = render_page(svg, dpi)?;
                    let (w, h) = (px.width() as i32, px.height() as i32);
                    // Top-down 32-bit BGRA rows.
                    let mut bits = Vec::with_capacity(px.data().len());
                    for c in px.data().chunks_exact(4) {
                        bits.extend_from_slice(&[c[2], c[1], c[0], 0]);
                    }
                    let mut bmi: BITMAPINFO = unsafe { std::mem::zeroed() };
                    bmi.bmiHeader.biSize = std::mem::size_of::<BITMAPINFOHEADER>() as u32;
                    bmi.bmiHeader.biWidth = w;
                    bmi.bmiHeader.biHeight = -h;
                    bmi.bmiHeader.biPlanes = 1;
                    bmi.bmiHeader.biBitCount = 32;
                    bmi.bmiHeader.biCompression = BI_RGB;
                    let dest_w = (size.x / 72. * dpi_x).round() as i32;
                    let dest_h = (size.y / 72. * dpi_y).round() as i32;
                    // SAFETY: `dc` is in a document; `bits` matches `bmi`.
                    unsafe {
                        if StartPage(dc) <= 0 {
                            AbortDoc(dc);
                            return Err("The printer refused a page".into());
                        }
                        SetStretchBltMode(dc, HALFTONE);
                        StretchDIBits(
                            dc,
                            -off_x,
                            -off_y,
                            dest_w,
                            dest_h,
                            0,
                            0,
                            w,
                            h,
                            bits.as_ptr().cast(),
                            &bmi,
                            DIB_RGB_COLORS,
                            SRCCOPY,
                        );
                        EndPage(dc);
                    }
                }
            }
            // SAFETY: matches StartDocW.
            unsafe { EndDoc(dc) };
            Ok(())
        })();
        // SAFETY: created above.
        unsafe { DeleteDC(dc) };
        result
    }
}

#[cfg(not(windows))]
mod sys {
    use super::*;
    pub fn printers() -> Vec<String> {
        std::process::Command::new("lpstat")
            .arg("-e")
            .output()
            .map(|o| {
                String::from_utf8_lossy(&o.stdout)
                    .lines()
                    .map(|l| l.trim().to_string())
                    .filter(|l| !l.is_empty())
                    .collect()
            })
            .unwrap_or_default()
    }
    pub fn default_printer() -> Option<String> {
        let o = std::process::Command::new("lpstat").arg("-d").output().ok()?;
        let text = String::from_utf8_lossy(&o.stdout);
        text.split(':').nth(1).map(|s| s.trim().to_string()).filter(|s| !s.is_empty())
    }
    pub fn send(
        pages: &[String],
        size: Vec2,
        printer: &str,
        copies: u16,
        title: &str,
        output: Option<&std::path::Path>,
        media: Option<crate::pagesize::Media>,
    ) -> Result<()> {
        let pdf = job_pdf(pages, size, 1, false)?;
        let p = std::env::temp_dir().join(format!("bondpaper-print-{}.pdf", std::process::id()));
        std::fs::write(&p, pdf).map_err(|e| e.to_string())?;
        let mut c = std::process::Command::new("lp");
        if !printer.is_empty() {
            c.args(["-d", printer]);
        }
        c.args(["-n", &copies.to_string(), "-t", title]);
        if let Some(m) = media {
            // CUPS takes the sheet as a custom portrait size in points (it
            // turns landscape PDF pages itself); bins are driver-specific
            // and left to the queue default.
            let (w, h) = (m.size_mm10.0 as f32 / 254. * 72., m.size_mm10.1 as f32 / 254. * 72.);
            c.args(["-o", &format!("media=Custom.{w:.0}x{h:.0}")]);
        }
        c.arg(&p);
        if let Some(o) = output {
            std::fs::copy(&p, o).map_err(|e| e.to_string())?;
            return Ok(());
        }
        c.spawn().map_err(|e| format!("Print: {e}"))?;
        Ok(())
    }
}

#[derive(Clone, Default)]
struct Draft {
    options: PrintOptions,
    printers: Vec<String>,
}
fn draft_id() -> egui::Id {
    egui::Id::new("print_dialog_draft")
}

/// Print dialog body. Edits a draft kept until OK or Cancel.
pub fn dialog_ui(ui: &mut egui::Ui, d: &Doc, has_selection: bool) {
    let mut draft = ui.ctx().data(|m| m.get_temp::<Draft>(draft_id())).unwrap_or_else(|| {
        let printers = printers();
        Draft {
            options: PrintOptions {
                printer: printers.first().cloned().unwrap_or_default(),
                background: crate::docstyle::prefs().print_background,
                ..Default::default()
            },
            printers,
        }
    });
    let o = &mut draft.options;
    let pages = page_count(d);
    ui.heading("Print");
    ui.horizontal(|ui| {
        ui.label("Printer");
        egui::ComboBox::from_id_salt("print_printer")
            .width(240.)
            .selected_text(if o.printer.is_empty() { "None found" } else { o.printer.as_str() })
            .show_ui(ui, |ui| {
                for p in &draft.printers {
                    ui.selectable_value(&mut o.printer, p.clone(), p);
                }
            });
    });
    ui.checkbox(&mut o.to_file, "Print to file (PDF)");
    ui.separator();
    ui.label(format!("Pages ({pages} in the document)"));
    let (mut from, mut to) = match o.range {
        Range::Pages(a, b) => (a, b),
        _ => (1, pages),
    };
    ui.horizontal(|ui| {
        if ui.radio(o.range == Range::All, "All").clicked() {
            o.range = Range::All
        }
        let pages_on = matches!(o.range, Range::Pages(..));
        if ui.radio(pages_on, "Pages").clicked() {
            o.range = Range::Pages(from, to)
        }
        ui.add_enabled_ui(pages_on || pages > 1, |ui| {
            let a = ui.add(egui::DragValue::new(&mut from).range(1..=pages));
            ui.label("to");
            let b = ui.add(egui::DragValue::new(&mut to).range(from..=pages));
            if a.changed() || b.changed() {
                o.range = Range::Pages(from, to.max(from))
            }
        });
        if ui
            .add_enabled(has_selection, egui::RadioButton::new(o.range == Range::Selection, "Selection"))
            .clicked()
        {
            o.range = Range::Selection
        }
    });
    if o.range == Range::Selection && !has_selection {
        o.range = Range::All
    }
    egui::Grid::new("print_grid").num_columns(2).show(ui, |ui| {
        ui.label("Copies");
        ui.add(egui::DragValue::new(&mut o.copies).range(1..=99));
        ui.end_row();
        ui.label("Scaling");
        ui.add(egui::DragValue::new(&mut o.scale).range(25.0..=400.).suffix(" %"))
            .on_hover_text("100 % fits the drawing to the pages");
        ui.end_row();
    });
    ui.checkbox(&mut o.background, "Print background color");
    ui.ctx().data_mut(|m| m.insert_temp(draft_id(), draft));
}

/// Runs the job from the draft (OK). Clears the draft.
pub fn dialog_apply(e: &mut crate::editor::Editor, ctx: &egui::Context) -> Result<()> {
    let Some(draft) = ctx.data_mut(|m| m.remove_temp::<Draft>(draft_id())) else {
        return Ok(());
    };
    let o = draft.options;
    crate::docstyle::set_print_background(o.background);
    let selection = (e.selection.len() > 0).then(|| e.selection.crop(&e.doc));
    let file = e.file_label();
    let (pages, size) = job_pages(&e.doc, selection.as_ref(), &o, e.colors, &file)?;
    if o.to_file {
        let Some(mut p) = crate::docstyle::dialog()
            .add_filter("PDF", &["pdf"])
            .set_file_name("Print.pdf")
            .save_file()
        else {
            return Ok(());
        };
        if p.extension().is_none() {
            p.set_extension("pdf");
        }
        let bytes = job_pdf(&pages, size, o.copies, true)?;
        crate::atomic_save(&p, &bytes)?;
        e.status = format!("Printed {} pages to {}", pages.len() * o.copies as usize, p.display());
        return Ok(());
    }
    if o.printer.is_empty() {
        return Err("No printer is installed".into());
    }
    let media = crate::pagesize::media(&e.doc.style, size);
    send(&pages, size, &o.printer, o.copies, &file, Some(media))?;
    e.status = format!(
        "Sent {} page{} to {}",
        pages.len() * o.copies as usize,
        if pages.len() * o.copies as usize == 1 { "" } else { "s" },
        o.printer
    );
    Ok(())
}

pub fn dialog_cancel(ctx: &egui::Context) {
    ctx.data_mut(|m| m.remove_temp::<Draft>(draft_id()));
}

#[cfg(test)]
mod tests {
    use super::*;

    fn count_pages(pdf: &[u8]) -> usize {
        let text = String::from_utf8_lossy(pdf);
        text.matches("/Type /Page").count() - text.matches("/Type /Pages").count()
    }

    fn three_pages() -> Doc {
        let mut d = Doc::from_smiles("CCCCCCCCCCCCCCCCCCCCCCCC").unwrap();
        d.print.across = 3;
        d
    }

    #[test]
    fn page_range_two_to_two_prints_one_page() {
        let d = three_pages();
        let all = job_pages(&d, None, &PrintOptions::default(), false, "x").unwrap();
        assert_eq!(all.0.len(), 3);
        let o = PrintOptions {
            range: Range::Pages(2, 2),
            ..Default::default()
        };
        let (pages, size) = job_pages(&d, None, &o, false, "x").unwrap();
        assert_eq!(pages, vec![all.0[1].clone()]);
        let pdf = job_pdf(&pages, size, o.copies, true).unwrap();
        assert!(pdf.starts_with(b"%PDF"));
        assert_eq!(count_pages(&pdf), 1);
        // Copies are collated in a print-to-file job.
        assert_eq!(count_pages(&job_pdf(&pages, size, 2, true).unwrap()), 2);
        let bad = PrintOptions {
            range: Range::Pages(5, 6),
            ..Default::default()
        };
        assert!(job_pages(&d, None, &bad, false, "x").is_err());
    }

    #[test]
    fn selection_scaling_and_background() {
        let mut d = Doc::from_smiles("CCO.c1ccccc1").unwrap();
        d.doc_settings.background = Some([1, 2, 3]);
        let sel = crate::selection::Selection {
            atoms: vec![0, 1, 2],
            ..Default::default()
        }
        .crop(&d);
        let o = PrintOptions {
            range: Range::Selection,
            ..Default::default()
        };
        assert!(job_pages(&d, None, &o, false, "x").is_err());
        let (pages, _) = job_pages(&d, Some(&sel), &o, false, "x").unwrap();
        assert_eq!(pages.len(), 1);
        assert!(!pages[0].contains("#010203"));
        let with_bg = PrintOptions {
            background: true,
            ..Default::default()
        };
        assert!(job_pages(&d, None, &with_bg, false, "x").unwrap().0[0].contains("#010203"));
        // 200 % prints at twice the document scale.
        d.style.scale = 0.3;
        let big = PrintOptions {
            scale: 200.,
            ..Default::default()
        };
        let p = job_pages(&d, None, &big, false, "x").unwrap().0;
        assert!(p[0].contains("scale(0.6)"), "{}", &p[0][..400]);
        assert!(!PrintOptions { scale: 500., ..Default::default() }.valid());
        // Fit-drawing paper prints one page the size of the drawing.
        d.style.paper = Paper::Drawing;
        let (pages, size) = job_pages(&d, None, &PrintOptions::default(), false, "x").unwrap();
        assert_eq!(pages.len(), 1);
        assert!(size.x > 1. && size.y > 1.);
        assert_eq!(count_pages(&job_pdf(&pages, size, 1, false).unwrap()), 1);
    }

    #[test]
    fn pages_render_white_at_the_requested_resolution() {
        let d = three_pages();
        let (pages, size) = job_pages(&d, None, &PrintOptions::default(), false, "x").unwrap();
        let px = render_page(&pages[0], 36.).unwrap();
        assert_eq!(px.width(), (size.x / 2.).ceil() as u32);
        assert!(px.pixels().iter().all(|p| p.alpha() == 255));
    }

    #[cfg(windows)]
    #[test]
    fn windows_lists_at_least_one_printer() {
        // Windows installs "Microsoft Print to PDF" by default; a machine
        // without any printer queue skips the check.
        let list = printers();
        assert!(!list.is_empty());
        assert!(list.iter().all(|p| !p.is_empty()));
        if let Some(def) = sys::default_printer() {
            assert_eq!(list.first(), Some(&def));
        }
        // A real GDI job: page 2 of 3 through the built-in PDF printer,
        // spooled to a file instead of asking for a file name.
        let pdf_printer = "Microsoft Print to PDF";
        if list.iter().any(|p| p == pdf_printer) {
            let o = PrintOptions {
                range: Range::Pages(2, 2),
                ..Default::default()
            };
            let (pages, size) = job_pages(&three_pages(), None, &o, false, "x").unwrap();
            let out = std::env::temp_dir().join(format!("bondpaper-gdi-{}.pdf", std::process::id()));
            let _ = std::fs::remove_file(&out);
            sys::send(&pages, size, pdf_printer, 1, "Bondpaper test", Some(&out), None).unwrap();
            let bytes = std::fs::read(&out).unwrap();
            assert!(bytes.starts_with(b"%PDF"));
            assert_eq!(count_pages(&bytes), 1);
            let _ = std::fs::remove_file(&out);
        }
    }
}
