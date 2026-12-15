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
}
impl Default for PrintSetup {
    fn default() -> Self {
        Self {
            across: 1,
            down: 1,
            header: String::new(),
            footer: String::new(),
        }
    }
}
impl PrintSetup {
    pub fn is_default(&self) -> bool {
        *self == Self::default()
    }
    pub fn valid(&self) -> bool {
        (1..=10).contains(&self.across)
            && (1..=10).contains(&self.down)
            && self.header.chars().count() <= 256
            && self.footer.chars().count() <= 256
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
    let p = match s.paper {
        Paper::Letter => vec2(612., 792.),
        _ => vec2(595.28, 841.89),
    };
    if s.landscape {
        vec2(p.y, p.x)
    } else {
        p
    }
}

/// Placement of the drawing over the page grid: page size, printable area of
/// one page, points per drawing unit and the offset of the SVG origin within
/// the whole printable area.
pub struct Layout {
    pub page: Vec2,
    pub area: Vec2,
    pub scale: f32,
    pub offset: Vec2,
}
pub fn layout(d: &Doc) -> Layout {
    let s = d.style;
    let page = paper(&s);
    let m = s.margin.min(page.min_elem() * 0.4);
    let area = (page - Vec2::splat(2. * m)).max(Vec2::splat(1.));
    let total = area * vec2(d.print.across.max(1) as f32, d.print.down.max(1) as f32);
    let (lo, hi) = d.drawing_bounds();
    let size = if lo.x.is_finite() && hi.x >= lo.x {
        hi - lo + Vec2::splat(120.)
    } else {
        Vec2::splat(120.)
    };
    let k = (total.x / size.x)
        .min(total.y / size.y)
        .min(s.scale)
        .max(1e-4);
    Layout {
        page,
        area,
        scale: k,
        offset: (total - size * k) * 0.5,
    }
}

/// One SVG per printed page, in reading order (left to right, top to bottom).
pub fn page_svgs(d: &Doc, colored: bool, file: &str) -> Vec<String> {
    let s = d.style;
    let l = layout(d);
    let m = (l.page.x - l.area.x) * 0.5;
    let svg = d.svg(colored);
    let when = now();
    let (w, h) = (l.page.x, l.page.y);
    let band = m.max(18.);
    let text = |code: &str, y: f32, page: usize| {
        let parts = expand(code, file, page, when);
        let mut out = String::new();
        for (part, (x, anchor)) in
            parts
                .iter()
                .zip([(band, "start"), (w * 0.5, "middle"), (w - band, "end")])
        {
            if !part.is_empty() {
                out += &format!(
                    r##"<text x="{x:.2}" y="{y:.2}" font-size="9" font-family="Arial,sans-serif" fill="#333333" text-anchor="{anchor}" dominant-baseline="central" xml:space="preserve">{}</text>"##,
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
            let x = m - col as f32 * l.area.x + l.offset.x;
            let y = m - row as f32 * l.area.y + l.offset.y;
            pages.push(format!(
                r#"<svg xmlns="http://www.w3.org/2000/svg" width="{w}" height="{h}" viewBox="0 0 {w} {h}"><defs><clipPath id="area"><rect x="{m}" y="{m}" width="{}" height="{}"/></clipPath></defs><g clip-path="url(#area)"><g transform="translate({x} {y}) scale({})">{svg}</g></g>{}{}</svg>"#,
                l.area.x,
                l.area.y,
                l.scale,
                text(&d.print.header, (m * 0.5).max(10.), n),
                text(&d.print.footer, h - (m * 0.5).max(10.), n),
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
        || (p.pages() == 1 && p.header.trim().is_empty() && p.footer.trim().is_empty())
    {
        return d.pdf(colored);
    }
    let pages = page_svgs(d, colored, file);
    let size = layout(d).page;
    let mut alloc = pdf_writer::Ref::new(1);
    let catalog = alloc.bump();
    let tree = alloc.bump();
    let mut out = pdf_writer::Pdf::new();
    let mut parts = vec![];
    for svg in &pages {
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
    let (lo, _) = d.drawing_bounds();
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
            let corner = vec2(col as f32 * l.area.x, row as f32 * l.area.y) - m;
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
    ui.horizontal(|ui| {
        ui.label("Paper");
        ui.selectable_value(&mut style.paper, Paper::A4, "A4");
        ui.selectable_value(&mut style.paper, Paper::Letter, "Letter");
        ui.selectable_value(&mut style.paper, Paper::Drawing, "Fit drawing");
    });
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
                    .range(1..=10)
                    .suffix(" across"),
            );
            ui.add(
                egui::DragValue::new(&mut setup.down)
                    .range(1..=10)
                    .suffix(" down"),
            );
        });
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
    let draft = ctx.data_mut(|m| m.remove_temp::<Draft>(egui::Id::new("page_setup_draft")))?;
    let mut setup = draft.1;
    setup.header.retain(|c| !c.is_control());
    setup.footer.retain(|c| !c.is_control());
    if !setup.valid() {
        return None;
    }
    let mut out = d.clone();
    out.style = draft.0;
    out.print = setup;
    (out != *d && out.style.valid()).then_some(out)
}
/// Discards the Page Setup draft (Cancel).
pub fn page_setup_cancel(ctx: &egui::Context) {
    ctx.data_mut(|m| m.remove_temp::<Draft>(egui::Id::new("page_setup_draft")));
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
