//! Page Setup paper sizes, scaling and paper source (R4-4).
//!
//! Paper sizes are in PostScript points (1/72 in), portrait. The Page Setup
//! dialog offers the standard sheets, a custom width × height, a scaling
//! percentage (applied to printing and PDF pages through
//! `DrawingStyle::page_scale`) and the printer's paper bins. On Windows the
//! bins come from the driver (`DeviceCapabilities`, `DC_BINS`/`DC_BINNAMES`)
//! and the job is started with a DEVMODE carrying the paper size,
//! orientation and bin (`crate::printing`).
use crate::style::{DrawingStyle, Paper};
use eframe::egui::{self, vec2, Vec2};

/// Page Setup ▸ Scaling range (10–400 %).
pub const SCALE_RANGE: std::ops::RangeInclusive<f32> = 0.1..=4.0;
pub fn valid_scale(k: f32) -> bool {
    k.is_finite() && SCALE_RANGE.contains(&k)
}
/// Custom paper limits in points (1 in to 120 in).
pub const CUSTOM_RANGE: std::ops::RangeInclusive<f32> = 72.0..=8640.0;

const MM: f32 = 72. / 25.4;

impl Paper {
    /// Standard sheets in menu order (Drawing and Custom are separate).
    pub const STANDARD: [Paper; 7] = [
        Paper::Letter,
        Paper::Legal,
        Paper::Tabloid,
        Paper::A3,
        Paper::A4,
        Paper::A5,
        Paper::B5,
    ];
    /// Portrait size in points; `None` for the drawing-bounds page.
    pub fn size(self) -> Option<Vec2> {
        Some(match self {
            Paper::Letter => vec2(612., 792.),
            Paper::Legal => vec2(612., 1008.),
            Paper::Tabloid => vec2(792., 1224.),
            Paper::A3 => vec2(297. * MM, 420. * MM),
            Paper::A4 => vec2(595.28, 841.89),
            Paper::A5 => vec2(148. * MM, 210. * MM),
            // JIS B5, the sheet Windows drivers call B5.
            Paper::B5 => vec2(182. * MM, 257. * MM),
            Paper::Custom(w, h) => vec2(w, h),
            Paper::Drawing => return None,
        })
    }
    pub fn name(self) -> &'static str {
        match self {
            Paper::Letter => "Letter",
            Paper::Legal => "Legal",
            Paper::Tabloid => "Tabloid",
            Paper::A3 => "A3",
            Paper::A4 => "A4",
            Paper::A5 => "A5",
            Paper::B5 => "B5",
            Paper::Custom(..) => "Custom",
            Paper::Drawing => "Drawing bounds",
        }
    }
    /// Size as shown in the paper list.
    pub fn label(self) -> String {
        match self.size() {
            Some(s) if matches!(self, Paper::Letter | Paper::Legal | Paper::Tabloid) => {
                format!("{} ({:.1} × {:.0} in)", self.name(), s.x / 72., s.y / 72.)
            }
            Some(s) => format!(
                "{} ({:.0} × {:.0} mm)",
                self.name(),
                s.x / MM,
                s.y / MM
            ),
            None => self.name().into(),
        }
    }
    pub fn valid(self) -> bool {
        match self {
            Paper::Custom(w, h) => CUSTOM_RANGE.contains(&w) && CUSTOM_RANGE.contains(&h),
            _ => true,
        }
    }
    /// The Windows `DMPAPER_*` code (0 for custom and drawing pages).
    pub fn dm_paper(self) -> i16 {
        match self {
            Paper::Letter => 1,
            Paper::Legal => 5,
            Paper::Tabloid => 3,
            Paper::A3 => 8,
            Paper::A4 => 9,
            Paper::A5 => 11,
            Paper::B5 => 13,
            Paper::Custom(..) | Paper::Drawing => 0,
        }
    }
}

/// Page size in points for `s` (orientation applied); A4 for the drawing
/// page, which callers size from the drawing instead.
pub fn page_size(s: &DrawingStyle) -> Vec2 {
    let p = s.paper.size().unwrap_or(vec2(595.28, 841.89));
    if s.landscape {
        vec2(p.y, p.x)
    } else {
        p
    }
}

/// What the printer is asked for when a job starts.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Media {
    /// `DMPAPER_*`, or 0 with `size_mm10` for a custom sheet.
    pub paper: i16,
    /// Portrait width and length in tenths of a millimetre.
    pub size_mm10: (i16, i16),
    pub landscape: bool,
    /// `DMBIN_*`, 0 for the printer's choice.
    pub source: u16,
}
/// The printer request for a page of `size` points from `s`.
pub fn media(s: &DrawingStyle, size: Vec2) -> Media {
    let portrait = if size.x > size.y {
        vec2(size.y, size.x)
    } else {
        size
    };
    let tenth = |pt: f32| (pt / MM * 10.).round().clamp(1., i16::MAX as f32) as i16;
    Media {
        paper: s.paper.dm_paper(),
        size_mm10: (tenth(portrait.x), tenth(portrait.y)),
        landscape: size.x > size.y,
        source: s.paper_source,
    }
}

/// A printer paper bin: `DMBIN_*` number and the driver's name for it.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Bin {
    pub id: u16,
    pub name: String,
}
/// Paper bins of `printer` (empty when the driver reports none or on
/// systems without bin queries).
pub fn bins(printer: &str) -> Vec<Bin> {
    sys::bins(printer)
}

#[cfg(windows)]
mod sys {
    use super::Bin;
    use windows_sys::Win32::Storage::Xps::{DeviceCapabilitiesW, DC_BINNAMES, DC_BINS};
    pub fn bins(printer: &str) -> Vec<Bin> {
        if printer.is_empty() {
            return vec![];
        }
        let name: Vec<u16> = printer.encode_utf16().chain(Some(0)).collect();
        let null = std::ptr::null();
        // SAFETY: a count query with a null output buffer.
        let n = unsafe { DeviceCapabilitiesW(name.as_ptr(), null, DC_BINS, std::ptr::null_mut(), std::ptr::null()) };
        if n <= 0 || n > 256 {
            return vec![];
        }
        let n = n as usize;
        let mut ids = vec![0u16; n];
        let mut names = vec![0u16; n * 24];
        // SAFETY: DC_BINS writes `n` WORDs and DC_BINNAMES `n` 24-character
        // names into buffers of exactly that size.
        let (a, b) = unsafe {
            (
                DeviceCapabilitiesW(name.as_ptr(), null, DC_BINS, ids.as_mut_ptr(), std::ptr::null()),
                DeviceCapabilitiesW(name.as_ptr(), null, DC_BINNAMES, names.as_mut_ptr(), std::ptr::null()),
            )
        };
        if a <= 0 {
            return vec![];
        }
        (0..(a as usize).min(n))
            .map(|k| {
                let raw = if b > 0 { &names[k * 24..k * 24 + 24] } else { &[][..] };
                let end = raw.iter().position(|&c| c == 0).unwrap_or(raw.len());
                let text = String::from_utf16_lossy(&raw[..end]).trim().to_string();
                Bin {
                    id: ids[k],
                    name: if text.is_empty() { format!("Bin {}", ids[k]) } else { text },
                }
            })
            .filter(|b| b.id != 0)
            .collect()
    }
}
#[cfg(not(windows))]
mod sys {
    use super::Bin;
    pub fn bins(_printer: &str) -> Vec<Bin> {
        vec![]
    }
}

/// Paper list: the standard sheets, Custom and (for export) the drawing page.
pub fn paper_combo(ui: &mut egui::Ui, id: &str, paper: &mut Paper) {
    egui::ComboBox::from_id_salt(id)
        .selected_text(paper.name())
        .show_ui(ui, |ui| {
            for p in Paper::STANDARD {
                ui.selectable_value(paper, p, p.label());
            }
            let custom = matches!(paper, Paper::Custom(..));
            if ui.selectable_label(custom, "Custom size").clicked() && !custom {
                let s = paper.size().unwrap_or(vec2(612., 792.));
                *paper = Paper::Custom(s.x, s.y)
            }
            ui.selectable_value(paper, Paper::Drawing, "Fit drawing");
        });
}

/// Page Setup rows for paper, custom size, scaling and paper source.
/// `bins` lists the default printer's paper bins.
pub fn setup_rows(ui: &mut egui::Ui, s: &mut DrawingStyle, bins: &[Bin]) {
    ui.horizontal(|ui| {
        ui.label("Paper");
        paper_combo(ui, "page_setup_paper", &mut s.paper);
    });
    if let Paper::Custom(w, h) = &mut s.paper {
        ui.horizontal(|ui| {
            let (mut wi, mut hi) = (*w / 72., *h / 72.);
            let r = (CUSTOM_RANGE.start() / 72.)..=(CUSTOM_RANGE.end() / 72.);
            ui.add(
                egui::DragValue::new(&mut wi)
                    .range(r.clone())
                    .speed(0.05)
                    .fixed_decimals(2)
                    .prefix("W ")
                    .suffix(" in"),
            );
            ui.label("×");
            ui.add(
                egui::DragValue::new(&mut hi)
                    .range(r)
                    .speed(0.05)
                    .fixed_decimals(2)
                    .prefix("H ")
                    .suffix(" in"),
            );
            *w = (wi * 72.).clamp(*CUSTOM_RANGE.start(), *CUSTOM_RANGE.end());
            *h = (hi * 72.).clamp(*CUSTOM_RANGE.start(), *CUSTOM_RANGE.end());
        });
    }
    ui.horizontal(|ui| {
        ui.label("Scaling");
        let mut pct = s.page_scale * 100.;
        ui.add(
            egui::DragValue::new(&mut pct)
                .range(10.0..=400.)
                .speed(1.)
                .suffix(" %"),
        )
        .on_hover_text("Printed and PDF size as a percentage of the document scale");
        s.page_scale = (pct / 100.).clamp(*SCALE_RANGE.start(), *SCALE_RANGE.end());
    });
    ui.add_enabled_ui(s.paper != Paper::Drawing, |ui| {
        ui.horizontal(|ui| {
            ui.label("Source");
            let current = if s.paper_source == 0 {
                "Automatic".to_string()
            } else {
                bins.iter()
                    .find(|b| b.id == s.paper_source)
                    .map_or_else(|| format!("Bin {}", s.paper_source), |b| b.name.clone())
            };
            egui::ComboBox::from_id_salt("page_setup_source")
                .selected_text(current)
                .show_ui(ui, |ui| {
                    ui.selectable_value(&mut s.paper_source, 0, "Automatic");
                    for b in bins {
                        ui.selectable_value(&mut s.paper_source, b.id, &b.name);
                    }
                });
        });
    });
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::model::Doc;

    #[test]
    fn standard_sizes() {
        let pt = |p: Paper| p.size().unwrap();
        assert_eq!(pt(Paper::Letter), vec2(612., 792.));
        assert_eq!(pt(Paper::Legal), vec2(612., 1008.));
        assert_eq!(pt(Paper::Tabloid), vec2(792., 1224.));
        assert!((pt(Paper::A3) - vec2(841.89, 1190.55)).length() < 0.05);
        assert!((pt(Paper::A5) - vec2(419.53, 595.28)).length() < 0.05);
        assert!((pt(Paper::B5) - vec2(515.91, 728.5)).length() < 0.05);
        assert_eq!(Paper::Drawing.size(), None);
        assert!(!Paper::Custom(10., 10.).valid());
        assert!(Paper::Custom(300., 400.).valid());
        // Old files name only A4, Letter and Drawing; custom sizes round-trip.
        let mut s = DrawingStyle {
            paper: Paper::Custom(300., 500.),
            page_scale: 0.75,
            paper_source: 7,
            ..Default::default()
        };
        let back: DrawingStyle = serde_json::from_str(&serde_json::to_string(&s).unwrap()).unwrap();
        assert_eq!(back, s);
        let old: DrawingStyle = serde_json::from_str(r#"{"paper":"Letter"}"#).unwrap();
        assert_eq!((old.paper, old.page_scale, old.paper_source), (Paper::Letter, 1., 0));
        s.page_scale = 9.;
        assert!(!s.valid());
    }

    fn small_doc() -> Doc {
        Doc::from_smiles("CCO").unwrap()
    }

    /// A3 landscape at 50 %: a 1190 × 842 pt PDF page, drawing at half scale.
    #[test]
    fn a3_landscape_half_scale_pdf() {
        let mut d = small_doc();
        d.style.paper = Paper::A3;
        d.style.landscape = true;
        let full = crate::print::layout(&d);
        d.style.page_scale = 0.5;
        assert!(d.style.valid());
        let l = crate::print::layout(&d);
        assert!((l.page - vec2(1190.55, 841.89)).length() < 0.05, "{:?}", l.page);
        assert!((l.scale - d.style.scale * 0.5).abs() < 1e-6);
        assert!((l.scale - full.scale * 0.5).abs() < 1e-6);
        let pdf = crate::print::pdf(&d, false, "x").unwrap();
        let text = String::from_utf8_lossy(&pdf);
        let media = text
            .split("/MediaBox")
            .nth(1)
            .and_then(|t| t.split(']').next())
            .unwrap()
            .to_string();
        let nums: Vec<f32> = media
            .trim_start_matches([' ', '['])
            .split_whitespace()
            .filter_map(|x| x.parse().ok())
            .collect();
        assert_eq!(nums.len(), 4, "{media}");
        assert!((nums[2] - 1190.55).abs() < 0.1 && (nums[3] - 841.89).abs() < 0.1, "{nums:?}");
        // The drawing inside is half the 100 % size: compare the page
        // outline in drawing units.
        d.style.page_scale = 1.;
        let a = crate::docstyle::page_rect(&d);
        d.style.page_scale = 0.5;
        let b = crate::docstyle::page_rect(&d);
        assert!((b.width() / a.width() - 2.).abs() < 1e-3);
    }

    #[test]
    fn drawing_page_scales_and_custom_paper() {
        let mut d = small_doc();
        d.style.paper = Paper::Drawing;
        let (a, ..) = crate::docstyle::layout(&d);
        d.style.page_scale = 2.;
        let (b, k, _) = crate::docstyle::layout(&d);
        assert!((b.x / a.x - 2.).abs() < 1e-4 && (k - d.style.scale * 2.).abs() < 1e-6);
        assert!(d.pdf(false).unwrap().starts_with(b"%PDF"));
        d.style.paper = Paper::Custom(400., 300.);
        d.style.page_scale = 1.;
        assert_eq!(crate::print::layout(&d).page, vec2(400., 300.));
        let m = media(&d.style, vec2(400., 300.));
        assert!(m.landscape && m.paper == 0);
        assert_eq!(m.size_mm10, (1058, 1411));
        d.style.paper = Paper::A3;
        d.style.paper_source = 4;
        let m = media(&d.style, page_size(&d.style));
        assert_eq!((m.paper, m.source, m.landscape), (8, 4, false));
    }

    #[test]
    fn print_job_uses_page_scale() {
        let mut d = small_doc();
        d.style.paper = Paper::Drawing;
        let o = crate::printing::PrintOptions::default();
        let (_, full) = crate::printing::job_pages(&d, None, &o, false, "x").unwrap();
        d.style.page_scale = 0.5;
        let (_, half) = crate::printing::job_pages(&d, None, &o, false, "x").unwrap();
        assert!((full.x / half.x - 2.).abs() < 1e-3);
        // Bins are never invented for an unknown printer.
        assert!(bins("No such printer 1234").is_empty());
    }
}
