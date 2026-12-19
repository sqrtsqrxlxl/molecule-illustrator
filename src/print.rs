//! Printing and PDF pages: multi-page (across × down) documents, poster
//! tiling, header/footer codes and the Page Setup dialog body.
use crate::{
    files::{escape, Result},
    model::Doc,
    style::{DrawingStyle, Paper},
};
use eframe::egui::{self, vec2, Vec2};
use serde::{Deserialize, Serialize};

/// Page layout stored with the document.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(default)]
pub struct PrintSetup {
    /// Pages across and down; the drawing is tiled over all of them.
    pub across: u8,
    pub down: u8,
    /// Header and footer text with codes &f file, &p page, &d date, &t time,
    /// &l / &c / &r left / centre / right section, && a literal ampersand.
    pub header: String,
    pub footer: String,
    /// Document type Poster: one large drawing tiled over the pages with
    /// `overlap` points shared between neighbours and registration marks.
    pub poster: bool,
    pub overlap: f32,
    pub marks: bool,
    /// File ▸ Page Definition (crate::pagedef).
    pub page_def: crate::pagedef::PageDef,
    /// Distance of the header from the top edge of the page and of the
    /// footer from the bottom edge, in points (ChemDraw `HeaderPosition`,
    /// `FooterPosition`; R9-X, `crate::page_exchange`).
    pub header_pos: f32,
    pub footer_pos: f32,
    /// Placement rules of the User Defined page definition (R9-5,
    /// `crate::pagedef_user`).
    #[serde(skip_serializing_if = "crate::pagedef_user::UserDef::is_default")]
    pub user: crate::pagedef_user::UserDef,
    /// The page definition was chosen or read from a file, so it is
    /// written even when it is Center (ChemDraw `PageDefinition`).
    #[serde(skip_serializing_if = "std::ops::Not::not")]
    pub def_stored: bool,
}
impl Default for PrintSetup {
    fn default() -> Self {
        Self {
            across: 1,
            down: 1,
            header: String::new(),
            footer: String::new(),
            poster: false,
            overlap: 18.,
            marks: true,
            page_def: Default::default(),
            header_pos: crate::page_exchange::EDGE,
            footer_pos: crate::page_exchange::EDGE,
            user: Default::default(),
            def_stored: false,
        }
    }
}
/// Most pages across or down. ChemDraw 23 saved 31 × 12 pages (fixture
/// 36_page_definitions); its own maximum is not known.
pub const MAX_PAGES: u8 = 99;

impl PrintSetup {
    pub fn is_default(&self) -> bool {
        *self == Self::default()
    }
    pub fn valid(&self) -> bool {
        (1..=MAX_PAGES).contains(&self.across)
            && (1..=MAX_PAGES).contains(&self.down)
            && self.header.chars().count() <= 256
            && self.footer.chars().count() <= 256
            && (0.0..=144.).contains(&self.overlap)
            && (0.0..=crate::page_exchange::MAX_EDGE).contains(&self.header_pos)
            && (0.0..=crate::page_exchange::MAX_EDGE).contains(&self.footer_pos)
            && self.user.valid()
            && !self
                .header
                .chars()
                .chain(self.footer.chars())
                .any(char::is_control)
    }
    pub fn pages(&self) -> usize {
        self.across as usize * self.down as usize
    }
}

/// Local date and time as (year, month, day, hour, minute).
pub fn now() -> (u16, u16, u16, u16, u16) {
    #[cfg(windows)]
    {
        #[repr(C)]
        #[derive(Default)]
        struct SystemTime {
            year: u16,
            month: u16,
            weekday: u16,
            day: u16,
            hour: u16,
            minute: u16,
            second: u16,
            millis: u16,
        }
        #[link(name = "kernel32")]
        extern "system" {
            fn GetLocalTime(t: *mut SystemTime);
        }
        let mut t = SystemTime::default();
        // SAFETY: GetLocalTime only writes a SYSTEMTIME into the provided struct.
        unsafe { GetLocalTime(&mut t) };
        (t.year, t.month, t.day, t.hour, t.minute)
    }
    #[cfg(not(windows))]
    {
        // UTC civil time from the Unix clock (no time-zone database).
        let secs = std::time::SystemTime::now()
            .duration_since(std::time::UNIX_EPOCH)
            .map_or(0, |d| d.as_secs()) as i64;
        let (days, rem) = (secs.div_euclid(86400), secs.rem_euclid(86400));
        let z = days + 719468;
        let era = z.div_euclid(146097);
        let doe = z - era * 146097;
        let yoe = (doe - doe / 1460 + doe / 36524 - doe / 146096) / 365;
        let doy = doe - (365 * yoe + yoe / 4 - yoe / 100);
        let mp = (5 * doy + 2) / 153;
        let d = doy - (153 * mp + 2) / 5 + 1;
        let m = if mp < 10 { mp + 3 } else { mp - 9 };
        let y = yoe + era * 400 + i64::from(m <= 2);
        (
            y as u16,
            m as u16,
            d as u16,
            (rem / 3600) as u16,
            (rem % 3600 / 60) as u16,
        )
    }
}

/// Expands header/footer codes into (left, centre, right) text. Text before
/// any section code goes to the centre.
pub fn expand(code: &str, file: &str, page: usize, when: (u16, u16, u16, u16, u16)) -> [String; 3] {
    let mut out = [String::new(), String::new(), String::new()];
    let mut section = 1;
    let mut chars = code.chars();
    while let Some(c) = chars.next() {
        if c != '&' {
            out[section].push(c);
            continue;
        }
        match chars.next() {
            Some('f' | 'F') => out[section] += file,
            Some('p' | 'P') => out[section] += &page.to_string(),
            Some('d' | 'D') => {
                out[section] += &format!("{:04}-{:02}-{:02}", when.0, when.1, when.2)
            }
            Some('t' | 'T') => out[section] += &format!("{:02}:{:02}", when.3, when.4),
            Some('l' | 'L') => section = 0,
            Some('c' | 'C') => section = 1,
            Some('r' | 'R') => section = 2,
            Some('&') => out[section].push('&'),
            Some(other) => {
                out[section].push('&');
                out[section].push(other)
            }
            None => out[section].push('&'),
        }
    }
    out
}

fn paper(s: &DrawingStyle) -> Vec2 {
    crate::pagesize::page_size(s)
}

/// Placement of the drawing over the page grid: page size, printable area of
/// one page, points per drawing unit, the offset of the SVG origin within
/// the whole printable area, and the distance between neighbouring pages'
/// printable areas (the area less the poster overlap).
pub struct Layout {
    pub page: Vec2,
    pub area: Vec2,
    pub scale: f32,
    pub offset: Vec2,
    pub step: Vec2,
}
impl Layout {
    /// Printable area covered by the whole page grid.
    pub fn total(&self, d: &Doc) -> Vec2 {
        let n = vec2(d.print.across.max(1) as f32, d.print.down.max(1) as f32);
        self.step * (n - Vec2::splat(1.)) + self.area
    }
    /// Page margin (the printable area is centred on the page).
    pub fn margin(&self) -> f32 {
        (self.page.x - self.area.x) * 0.5
    }
}
pub fn layout(d: &Doc) -> Layout {
    layout_at(d, None)
}
/// Like [`layout`]; `zoom` (Print ▸ Scaling) prints at that multiple of the
/// document scale instead of fitting the drawing to the pages.
pub fn layout_at(d: &Doc, zoom: Option<f32>) -> Layout {
    let s = d.style;
    let page = paper(&s);
    let m = s.margin.min(page.min_elem() * 0.4);
    let area = (page - Vec2::splat(2. * m)).max(Vec2::splat(1.));
    let overlap = if d.print.poster {
        d.print.overlap.clamp(0., area.min_elem() * 0.5)
    } else {
        0.
    };
    let step = area - Vec2::splat(overlap);
    let n = vec2(d.print.across.max(1) as f32, d.print.down.max(1) as f32);
    let total = step * (n - Vec2::splat(1.)) + area;
    // Objects with their own page definition are placed apart (R9-5).
    let (lo, hi) = crate::pagedef_user::main_bounds(d);
    let size = if lo.x.is_finite() && hi.x >= lo.x {
        hi - lo + Vec2::splat(120.)
    } else {
        Vec2::splat(120.)
    };
    let rules = crate::pagedef_user::rules(d);
    // Page Setup ▸ Scaling multiplies the document scale (R4-4).
    let nominal = s.scale * s.page_scale;
    let mut k = match zoom {
        Some(z) => nominal * z,
        None => (total.x / size.x).min(total.y / size.y).min(nominal),
    };
    if let Some(w) = rules.max_width {
        k = k.min(w / size.x)
    }
    let k = k.max(1e-4);
    let free = total - size * k;
    use crate::pagedef::HAlign;
    let x = match rules.h {
        HAlign::Left => rules.indent.min(free.x.max(0.)),
        HAlign::Center => free.x * 0.5,
        HAlign::Right => free.x,
    };
    let y = if rules.top { 0. } else { free.y * 0.5 };
    Layout {
        page,
        area,
        scale: k,
        offset: vec2(x, y),
        step,
    }
}

/// Registration and crop marks of one poster page, in page points: short
/// trim ticks in the margins on every cut line that crosses the page (the
/// middle of each overlap strip and the outer edges of the poster) and a
/// target on the cut lines shared with a neighbour. Empty unless the
/// document is a poster with marks on.
pub fn poster_marks(d: &Doc, l: &Layout, col: usize, row: usize) -> Vec<(Vec2, Vec2)> {
    if !d.print.poster || !d.print.marks {
        return vec![];
    }
    let m = l.margin();
    let total = l.total(d);
    let overlap = l.area - l.step;
    let cuts = |n: u8, step: f32, total: f32, overlap: f32| {
        let mut v = vec![0.];
        v.extend((1..n.max(1) as usize).map(|c| c as f32 * step + overlap * 0.5));
        v.push(total);
        v
    };
    let xs = cuts(d.print.across, l.step.x, total.x, overlap.x);
    let ys = cuts(d.print.down, l.step.y, total.y, overlap.y);
    let origin = vec2(col as f32 * l.step.x, row as f32 * l.step.y);
    let inside = |v: f32, lo: f32, len: f32| v >= lo - 1e-3 && v <= lo + len + 1e-3;
    // Tick length within the margin (or a short inward tick without margins).
    let (a, b) = if m >= 6. { (m * 0.15, m * 0.85) } else { (0., 6.) };
    let mut out = vec![];
    let (w, h) = (l.page.x, l.page.y);
    for &x in xs.iter().filter(|x| inside(**x, origin.x, l.area.x)) {
        let px = m + x - origin.x;
        out.push((vec2(px, a), vec2(px, b)));
        out.push((vec2(px, h - a), vec2(px, h - b)));
    }
    for &y in ys.iter().filter(|y| inside(**y, origin.y, l.area.y)) {
        let py = m + y - origin.y;
        out.push((vec2(a, py), vec2(b, py)));
        out.push((vec2(w - a, py), vec2(w - b, py)));
    }
    out
}

fn marks_svg(d: &Doc, l: &Layout, col: usize, row: usize) -> String {
    let mut out = String::new();
    let m = l.margin();
    for (a, b) in poster_marks(d, l, col, row) {
        out += &format!(
            r##"<line x1="{:.3}" y1="{:.3}" x2="{:.3}" y2="{:.3}" stroke="#000000" stroke-width="0.4"/>"##,
            a.x, a.y, b.x, b.y
        );
        // A registration target on interior cut lines.
        let c = (a + b) * 0.5;
        let interior = |v: f32, page: f32| v > m + 1e-3 && v < page - m - 1e-3;
        if m >= 6. && (interior(a.x, l.page.x) && a.x == b.x || interior(a.y, l.page.y) && a.y == b.y)
        {
            let r = (m * 0.18).min(5.);
            out += &format!(
                r##"<circle cx="{:.3}" cy="{:.3}" r="{r:.3}" fill="none" stroke="#000000" stroke-width="0.4"/>"##,
                c.x, c.y
            );
        }
    }
    out
}

/// One SVG per printed page, in reading order (left to right, top to bottom).
pub fn page_svgs(d: &Doc, colored: bool, file: &str) -> Vec<String> {
    page_svgs_at(d, colored, file, None)
}
/// [`page_svgs`] at a Print ▸ Scaling factor (see [`layout_at`]).
pub fn page_svgs_at(d: &Doc, colored: bool, file: &str, zoom: Option<f32>) -> Vec<String> {
    let s = d.style;
    let l = layout_at(d, zoom);
    let m = (l.page.x - l.area.x) * 0.5;
    // Objects with an Individual Definition are drawn apart, each at its
    // own place on the page (R9-5).
    let split = crate::pagedef_user::split(d);
    let svg = match &split {
        Some(sp) => sp.main.svg(colored),
        None => d.svg(colored),
    };
    let parts: Vec<(Vec2, f32, String)> = split
        .as_ref()
        .map(|sp| {
            sp.parts
                .iter()
                .map(|(part, rules)| {
                    let (at, k) = crate::pagedef_user::place_part(d, &l, part, *rules);
                    (at, k, part.svg(colored))
                })
                .collect()
        })
        .unwrap_or_default();
    let when = now();
    let (w, h) = (l.page.x, l.page.y);
    let band = m.max(18.);
    let text = |code: &str, y: f32, page: usize| {
        let sections = expand(code, file, page, when);
        let mut out = String::new();
        for (part, (x, anchor)) in
            sections
                .iter()
                .zip([(band, "start"), (w * 0.5, "middle"), (w - band, "end")])
        {
            if !part.is_empty() {
                out += &format!(
                    r##"<text x="{x:.2}" y="{y:.2}" font-size="9" font-family="Arial,sans-serif" fill="#333333" text-anchor="{anchor}" xml:space="preserve">{}</text>"##,
                    escape(part)
                )
            }
        }
        out
    };
    let mut pages = vec![];
    for row in 0..d.print.down.max(1) as usize {
        for col in 0..d.print.across.max(1) as usize {
            let n = pages.len() + 1;
            let x = m - col as f32 * l.step.x + l.offset.x;
            let y = m - row as f32 * l.step.y + l.offset.y;
            let origin = vec2(m - col as f32 * l.step.x, m - row as f32 * l.step.y);
            let own: String = parts
                .iter()
                .map(|(at, k, svg)| format!(r#"<g transform="translate({} {}) scale({k})">{svg}</g>"#, origin.x + at.x, origin.y + at.y))
                .collect();
            let (header_y, footer_y) = crate::page_exchange::header_footer_y(&d.print, h);
            pages.push(format!(
                r#"<svg xmlns="http://www.w3.org/2000/svg" width="{w}" height="{h}" viewBox="0 0 {w} {h}"><defs><clipPath id="area"><rect x="{m}" y="{m}" width="{}" height="{}"/></clipPath></defs><g clip-path="url(#area)"><g transform="translate({x} {y}) scale({})">{svg}</g>{own}</g>{}{}{}</svg>"#,
                l.area.x,
                l.area.y,
                l.scale,
                marks_svg(d, &l, col, row),
                text(&d.print.header, header_y, n),
                text(&d.print.footer, footer_y, n),
            ))
        }
    }
    let _ = s;
    pages
}

/// PDF for printing or export. A one-page document without header or
/// footer (or a "fit drawing" page) uses the single-page writer.
pub fn pdf(d: &Doc, colored: bool, file: &str) -> Result<Vec<u8>> {
    let p = &d.print;
    if d.style.paper == Paper::Drawing
        || (p.pages() == 1
            && !(p.poster && p.marks)
            && p.header.trim().is_empty()
            && p.footer.trim().is_empty()
            && !crate::pagedef_user::has_individual(d))
    {
        return d.pdf(colored);
    }
    let pages = page_svgs(d, colored, file);
    pdf_pages(&pages, layout(d).page)
}

/// A PDF with one page of `size` points per SVG.
pub fn pdf_pages(pages: &[String], size: Vec2) -> Result<Vec<u8>> {
    let mut alloc = pdf_writer::Ref::new(1);
    let catalog = alloc.bump();
    let tree = alloc.bump();
    let mut out = pdf_writer::Pdf::new();
    let mut parts = vec![];
    for svg in pages {
        let t = crate::style::parse_svg(svg)?;
        let (chunk, root) = svg2pdf::to_chunk(&t, Default::default()).map_err(|e| e.to_string())?;
        let mut map = std::collections::HashMap::new();
        let chunk = chunk.renumber(|old| *map.entry(old).or_insert_with(|| alloc.bump()));
        let x = *map.get(&root).ok_or("PDF conversion lost the page")?;
        parts.push((alloc.bump(), alloc.bump(), x, chunk));
    }
    out.catalog(catalog).pages(tree);
    out.pages(tree)
        .kids(parts.iter().map(|p| p.0))
        .count(parts.len() as i32);
    for (page_id, content_id, x, chunk) in &parts {
        let name = pdf_writer::Name(b"P0");
        let mut page = out.page(*page_id);
        page.media_box(pdf_writer::Rect::new(0., 0., size.x, size.y));
        page.parent(tree);
        page.contents(*content_id);
        page.resources().x_objects().pair(name, *x);
        drop(page);
        let mut c = pdf_writer::Content::new();
        c.save_state();
        c.transform([size.x, 0., 0., size.y, 0., 0.]);
        c.x_object(name);
        c.restore_state();
        out.stream(*content_id, &c.finish());
        out.extend(chunk);
    }
    Ok(out.finish())
}

/// Page tiles in drawing units, for the canvas page outline.
pub fn tiles(d: &Doc) -> Vec<egui::Rect> {
    let l = layout(d);
    let (lo, _) = crate::pagedef_user::main_bounds(d);
    let origin = if lo.x.is_finite() {
        lo - Vec2::splat(60.)
    } else {
        Vec2::splat(-60.)
    };
    let m = (l.page - l.area) * 0.5;
    let mut out = vec![];
    for row in 0..d.print.down.max(1) {
        for col in 0..d.print.across.max(1) {
            // Page corner in printable-area coordinates, mapped to drawing units.
            let corner = vec2(col as f32 * l.step.x, row as f32 * l.step.y) - m;
            let min = origin + (corner - l.offset) / l.scale;
            out.push(egui::Rect::from_min_size(min.to_pos2(), l.page / l.scale))
        }
    }
    out
}

/// Paints page breaks for multi-page documents (called with the canvas page outline).
pub fn paint_breaks(d: &Doc, painter: &egui::Painter, o: egui::Pos2, z: f32) {
    if d.print.pages() <= 1 || d.style.paper == Paper::Drawing {
        return;
    }
    let c = egui::Color32::from_rgb(150, 162, 182);
    for (i, r) in tiles(d).into_iter().enumerate() {
        let r = egui::Rect::from_min_max(o + r.min.to_vec2() * z, o + r.max.to_vec2() * z);
        painter.rect_stroke(r, 0., egui::Stroke::new(1., c), egui::StrokeKind::Inside);
        painter.text(
            r.right_top() + vec2(-4., 4.),
            egui::Align2::RIGHT_TOP,
            format!("Page {}", i + 1),
            egui::FontId::proportional(10.),
            c,
        );
    }
}

#[derive(Clone, Default)]
struct Draft(DrawingStyle, PrintSetup);

/// Page Setup dialog body: paper, orientation, margins, pages and
/// header/footer. Edits a draft kept until OK or Cancel.
pub fn page_setup_ui(ui: &mut egui::Ui, d: &Doc) {
    let id = egui::Id::new("page_setup_draft");
    let mut draft = ui
        .ctx()
        .data(|m| m.get_temp::<Draft>(id))
        .unwrap_or_else(|| Draft(d.style, d.print.clone()));
    let Draft(style, setup) = &mut draft;
    ui.heading("Page Setup");
    // Paper bins of the default printer, queried once per dialog.
    let bins_id = egui::Id::new("page_setup_bins");
    let bins = ui.ctx().data(|m| m.get_temp::<Vec<crate::pagesize::Bin>>(bins_id)).unwrap_or_else(|| {
        let b = crate::printing::printers()
            .first()
            .map(|p| crate::pagesize::bins(p))
            .unwrap_or_default();
        ui.ctx().data_mut(|m| m.insert_temp(bins_id, b.clone()));
        b
    });
    crate::pagesize::setup_rows(ui, style, &bins);
    ui.add_enabled_ui(style.paper != Paper::Drawing, |ui| {
        ui.horizontal(|ui| {
            ui.selectable_value(&mut style.landscape, false, "Portrait");
            ui.selectable_value(&mut style.landscape, true, "Landscape");
        });
        let mut inches = style.margin / 72.;
        ui.add(
            egui::Slider::new(&mut inches, 0.0..=1.38)
                .text("Margins (in)")
                .fixed_decimals(2),
        );
        style.margin = (inches * 72.).clamp(0., 100.);
        ui.horizontal(|ui| {
            ui.label("Pages");
            ui.add(
                egui::DragValue::new(&mut setup.across)
                    .range(1..=MAX_PAGES)
                    .suffix(" across"),
            );
            ui.add(
                egui::DragValue::new(&mut setup.down)
                    .range(1..=MAX_PAGES)
                    .suffix(" down"),
            );
        });
        ui.horizontal(|ui| {
            ui.selectable_value(&mut setup.poster, false, "Pages")
                .on_hover_text("Separate pages that abut");
            ui.selectable_value(&mut setup.poster, true, "Poster")
                .on_hover_text("One large drawing tiled with overlap and registration marks");
        });
        if setup.poster {
            ui.horizontal(|ui| {
                let mut inches = setup.overlap / 72.;
                ui.add(
                    egui::DragValue::new(&mut inches)
                        .range(0.0..=2.0)
                        .speed(0.01)
                        .fixed_decimals(2)
                        .prefix("Overlap ")
                        .suffix(" in"),
                );
                setup.overlap = (inches * 72.).clamp(0., 144.);
                ui.checkbox(&mut setup.marks, "Registration marks");
            });
        }
        // R9-X: header and footer distance from the page edges.
        crate::page_exchange::position_rows(ui, setup);
        ui.horizontal(|ui| {
            ui.label("Page definition");
            egui::ComboBox::from_id_salt("page_def")
                .selected_text(setup.page_def.name())
                .show_ui(ui, |ui| {
                    for def in crate::pagedef::PageDef::ALL {
                        ui.selectable_value(&mut setup.page_def, def, def.name())
                            .on_hover_text(def.hint());
                    }
                });
        });
        // R9-5: the User Defined placement.
        if setup.page_def == crate::pagedef::PageDef::UserDefined {
            crate::pagedef_user::setup_rows(ui, &mut setup.user);
        }
        ui.horizontal(|ui| {
            ui.label("Header");
            ui.add(egui::TextEdit::singleline(&mut setup.header).desired_width(220.));
        });
        ui.horizontal(|ui| {
            ui.label("Footer");
            ui.add(egui::TextEdit::singleline(&mut setup.footer).desired_width(220.));
        });
        ui.small("Codes: &f file  &p page  &d date  &t time  &l &c &r left/centre/right");
    });
    ui.small("Printing and PDF export use this page.");
    ui.ctx().data_mut(|m| m.insert_temp(id, draft));
}
/// The document with the Page Setup draft applied (None when unchanged);
/// clears the draft. Call on OK.
pub fn page_setup_apply(ctx: &egui::Context, d: &Doc) -> Option<Doc> {
    ctx.data_mut(|m| m.remove_temp::<Vec<crate::pagesize::Bin>>(egui::Id::new("page_setup_bins")));
    let draft = ctx.data_mut(|m| m.remove_temp::<Draft>(egui::Id::new("page_setup_draft")))?;
    let mut setup = draft.1;
    setup.header.retain(|c| !c.is_control());
    setup.footer.retain(|c| !c.is_control());
    if !setup.valid() {
        return None;
    }
    let mut out = d.clone();
    out.style = draft.0;
    let def = setup.page_def;
    if def == crate::pagedef::PageDef::UserDefined {
        crate::pagedef_user::remember(setup.user)
    }
    out.print = setup;
    if def != d.print.page_def {
        // Multi-column definitions also flow the objects into rows.
        crate::pagedef::apply(&mut out, def)
    }
    (out != *d && out.style.valid()).then_some(out)
}
/// Discards the Page Setup draft (Cancel).
pub fn page_setup_cancel(ctx: &egui::Context) {
    ctx.data_mut(|m| m.remove_temp::<Draft>(egui::Id::new("page_setup_draft")));
    ctx.data_mut(|m| m.remove_temp::<Vec<crate::pagesize::Bin>>(egui::Id::new("page_setup_bins")));
}

#[cfg(test)]
mod tests {
    use super::*;

    fn count_pages(pdf: &[u8]) -> usize {
        let text = String::from_utf8_lossy(pdf);
        text.matches("/Type /Page").count() - text.matches("/Type /Pages").count()
    }

    #[test]
    fn two_page_document_prints_two_pages_with_header() {
        let mut d = Doc::from_smiles("CCCCCCCCCC").unwrap();
        d.print.across = 2;
        d.print.header = "&f – &p".into();
        d.print.footer = "&lLeft&rRight &&".into();
        let pages = page_svgs(&d, false, "Reaction.bond");
        assert_eq!(pages.len(), 2);
        assert!(pages[0].contains("Reaction.bond – 1"), "{}", pages[0]);
        assert!(pages[1].contains("Reaction.bond – 2"));
        assert!(pages[1].contains(">Right &amp;<") && pages[1].contains(">Left<"));
        let bytes = pdf(&d, false, "Reaction.bond").unwrap();
        assert!(bytes.starts_with(b"%PDF"));
        assert_eq!(count_pages(&bytes), 2);
        d.print.down = 2;
        assert_eq!(count_pages(&pdf(&d, false, "x").unwrap()), 4);
        // A plain one-page document keeps the single-page writer.
        d.print = PrintSetup::default();
        assert_eq!(count_pages(&pdf(&d, false, "x").unwrap()), 1);
    }

    #[test]
    fn poster_pages_overlap_and_their_crop_marks_align() {
        let mut d = Doc::from_smiles("CCCCCCCCCCCCCCCCCCCCCCCCCCCCCC").unwrap();
        d.print.across = 2;
        d.print.down = 2;
        d.print.poster = true;
        d.print.overlap = 0.25 * 72.;
        let l = layout(&d);
        assert_eq!(l.area - l.step, Vec2::splat(18.));
        let pages = page_svgs(&d, false, "p");
        assert_eq!(pages.len(), 4);
        assert_eq!(count_pages(&pdf(&d, false, "p").unwrap()), 4);
        assert!(pages.iter().all(|p| p.contains("<circle") && p.contains("<line")));
        let m = l.margin();
        // Cut lines of each page in poster coordinates (hundredths of a point).
        let cuts = |col: usize, row: usize, vertical: bool| -> std::collections::BTreeSet<i64> {
            poster_marks(&d, &l, col, row)
                .iter()
                .filter(|(a, b)| if vertical { a.x == b.x } else { a.y == b.y })
                .map(|(a, _)| {
                    let v = if vertical {
                        a.x - m + col as f32 * l.step.x
                    } else {
                        a.y - m + row as f32 * l.step.y
                    };
                    (v * 100.).round() as i64
                })
                .collect()
        };
        let shared_x = ((l.step.x + 9.) * 100.).round() as i64;
        let shared_y = ((l.step.y + 9.) * 100.).round() as i64;
        for k in 0..2 {
            assert!(cuts(0, k, true).contains(&shared_x) && cuts(1, k, true).contains(&shared_x));
            assert!(cuts(k, 0, false).contains(&shared_y) && cuts(k, 1, false).contains(&shared_y));
        }
        // Page 1 shows the left poster edge, page 2 the right one; never both.
        assert!(cuts(0, 0, true).contains(&0) && !cuts(1, 0, true).contains(&0));
        // On the canvas neighbouring tiles share the overlap plus both margins.
        let t = tiles(&d);
        let shared = (t[0].max.x - t[1].min.x) * l.scale;
        assert!((shared - (18. + 2. * m)).abs() < 0.1, "{shared}");
        // Pages mode keeps abutting tiles and draws no marks.
        d.print.poster = false;
        assert!(poster_marks(&d, &layout(&d), 0, 0).is_empty());
        assert!(!page_svgs(&d, false, "p")[0].contains("<line"));
    }

    #[test]
    fn codes_expand_into_sections() {
        let w = (2026, 3, 4, 9, 5);
        assert_eq!(
            expand("&lA &f&c&p&r&d &t", "a.bond", 3, w),
            [
                "A a.bond".to_string(),
                "3".into(),
                "2026-03-04 09:05".into()
            ]
        );
        assert_eq!(expand("&f – &p", "f", 2, w)[1], "f – 2");
        assert_eq!(expand("100&& &x", "f", 1, w)[1], "100& &x");
    }

    #[test]
    fn tiles_cover_the_drawing_and_default_margin_is_half_inch() {
        assert_eq!(DrawingStyle::default().margin, 36.);
        let mut d = Doc::from_smiles("CCCCCCCCCCCCCCCCCCCC").unwrap();
        d.print.across = 3;
        let t = tiles(&d);
        assert_eq!(t.len(), 3);
        // Adjacent printable areas abut: the tiles overlap by twice the margin.
        let l = layout(&d);
        let overlap = (t[0].max.x - t[1].min.x) * l.scale;
        assert!((overlap - 2. * d.style.margin).abs() < 0.1, "{overlap}");
        let (lo, hi) = d.drawing_bounds();
        assert!(t[0].min.x <= lo.x && t[2].max.x >= hi.x);
        // Old documents without a print setup still load.
        let json = serde_json::to_string(&Doc::from_smiles("C").unwrap()).unwrap();
        assert!(!json.contains("\"print\""));
        assert_eq!(
            Doc::parse(&json, "bond").unwrap().print,
            PrintSetup::default()
        );
    }
}
