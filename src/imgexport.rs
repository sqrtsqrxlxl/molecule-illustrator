//! Image export (WP-G): PNG (dpi and transparency), BMP, TIFF, JPEG and GIF
//! from the rendered drawing, and EMF and EPS vector files from the drawing
//! marks (`crate::emf`, `crate::eps`).
//!
//! Every format is cropped to the ink with a 2 pt border. Raster sizes follow
//! the printed size: at `dpi` one printed point is `dpi / 72` pixels, so a
//! drawing is `dpi / 72 × its size in points` pixels.
use crate::{files::Result, model::Doc, render::Mark};
use emath::Vec2 as V;
use resvg::tiny_skia;

/// Border around the ink in exported graphics, in points.
pub const BORDER_PT: f32 = 2.;

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum ImageFormat {
    Png,
    Bmp,
    Tif,
    Jpg,
    Gif,
    Emf,
    Eps,
    /// Windows Metafile (R4-8).
    Wmf,
}
impl ImageFormat {
    pub const ALL: [ImageFormat; 8] = [
        ImageFormat::Png,
        ImageFormat::Bmp,
        ImageFormat::Tif,
        ImageFormat::Jpg,
        ImageFormat::Gif,
        ImageFormat::Emf,
        ImageFormat::Eps,
        ImageFormat::Wmf,
    ];
    pub fn ext(self) -> &'static str {
        match self {
            ImageFormat::Png => "png",
            ImageFormat::Bmp => "bmp",
            ImageFormat::Tif => "tif",
            ImageFormat::Jpg => "jpg",
            ImageFormat::Gif => "gif",
            ImageFormat::Emf => "emf",
            ImageFormat::Eps => "eps",
            ImageFormat::Wmf => "wmf",
        }
    }
    pub fn label(self) -> &'static str {
        match self {
            ImageFormat::Png => "PNG image",
            ImageFormat::Bmp => "BMP image",
            ImageFormat::Tif => "TIFF image",
            ImageFormat::Jpg => "JPEG image",
            ImageFormat::Gif => "GIF image",
            ImageFormat::Emf => "Enhanced metafile (EMF)",
            ImageFormat::Eps => "Encapsulated PostScript (EPS)",
            ImageFormat::Wmf => "Windows metafile (WMF)",
        }
    }
    pub fn from_ext(ext: &str) -> Option<Self> {
        let e = ext.to_ascii_lowercase();
        let e = match e.as_str() {
            "tiff" => "tif",
            "jpeg" => "jpg",
            other => other,
        };
        Self::ALL.into_iter().find(|f| f.ext() == e)
    }
}

#[derive(Clone, Copy, Debug, PartialEq)]
pub struct ImageOptions {
    pub dpi: u32,
    /// PNG and GIF only: no background behind the drawing.
    pub transparent: bool,
}
impl Default for ImageOptions {
    fn default() -> Self {
        Self {
            dpi: 300,
            // An opaque white (or background-coloured) page unless the
            // user asks for transparency (R8-F).
            transparent: false,
        }
    }
}
impl ImageOptions {
    /// The options saved in the application preferences.
    pub fn saved() -> Self {
        let p = crate::docstyle::prefs();
        Self {
            dpi: p.image_dpi.clamp(72, 1200),
            transparent: p.png_transparent,
        }
    }
}

/// Bytes of `d` in `format`.
pub fn export(d: &Doc, format: ImageFormat, colored: bool, o: ImageOptions) -> Result<Vec<u8>> {
    match format {
        // Metafiles carry the drawing's CDX for the Office round trip (R4-8).
        ImageFormat::Emf => {
            let emf = crate::emf::write(d, colored);
            Ok(match d.to_cdx() {
                Ok(cdx) => crate::emf::embed::embed_emf(&emf, &cdx),
                Err(_) => emf,
            })
        }
        ImageFormat::Wmf => Ok(crate::emf::wmf::write(d, colored, d.to_cdx().ok().as_deref())),
        ImageFormat::Eps => Ok(crate::eps::write(d, colored)),
        ImageFormat::Png => {
            let px = raster(d, colored, o.dpi, o.transparent)?;
            let png = px.encode_png().map_err(|e| e.to_string())?;
            Ok(png_with_dpi(png, o.dpi))
        }
        ImageFormat::Gif => {
            let px = raster(d, colored, o.dpi, o.transparent)?;
            gif(&px, o.transparent)
        }
        ImageFormat::Bmp | ImageFormat::Tif | ImageFormat::Jpg => {
            let px = raster(d, colored, o.dpi, false)?;
            let (w, h) = (px.width(), px.height());
            let mut out = std::io::Cursor::new(Vec::new());
            let rgb = image::RgbImage::from_raw(w, h, opaque_rgb(&px)).ok_or("Invalid image size")?;
            match format {
                ImageFormat::Jpg => {
                    image::codecs::jpeg::JpegEncoder::new_with_quality(&mut out, 92)
                        .encode_image(&rgb)
                        .map_err(|e| e.to_string())?;
                }
                ImageFormat::Bmp => rgb
                    .write_to(&mut out, image::ImageFormat::Bmp)
                    .map_err(|e| e.to_string())?,
                _ => rgb
                    .write_to(&mut out, image::ImageFormat::Tiff)
                    .map_err(|e| e.to_string())?,
            }
            Ok(out.into_inner())
        }
    }
}

/// RGB bytes of a premultiplied pixmap composited on white.
fn opaque_rgb(px: &tiny_skia::Pixmap) -> Vec<u8> {
    let mut out = Vec::with_capacity(px.data().len() / 4 * 3);
    for p in px.pixels() {
        let a = 255 - p.alpha() as u16;
        out.extend([p.red(), p.green(), p.blue()].map(|c| (c as u16 + a).min(255) as u8));
    }
    out
}

/// The drawing rendered at `dpi`, cropped to the ink plus the 2 pt border.
/// Without `transparent` the background (document colour or white) is
/// filled.
pub fn raster(d: &Doc, colored: bool, dpi: u32, transparent: bool) -> Result<tiny_skia::Pixmap> {
    let dpi = dpi.clamp(36, 2400) as f32;
    // Pixels per drawing unit.
    let k = dpi / 72. * d.style.scale.max(1e-4);
    // Find the ink without the background so the crop follows the drawing.
    let mut bare = d.clone();
    bare.doc_settings.background = None;
    let tree = crate::style::parse_svg(&bare.svg(colored))?;
    let size = tree.size();
    let (w, h) = ((size.width() * k).ceil() as u32, (size.height() * k).ceil() as u32);
    if w == 0 || h == 0 || w > 20000 || h > 20000 || u64::from(w) * u64::from(h) > 64_000_000 {
        return Err("Image too large. Lower the resolution or export SVG, EMF or EPS.".into());
    }
    let mut ink = tiny_skia::Pixmap::new(w, h).ok_or("Invalid image size")?;
    resvg::render(&tree, tiny_skia::Transform::from_scale(k, k), &mut ink.as_mut());
    let (mut x0, mut y0, mut x1, mut y1) = (w, h, 0, 0);
    for (i, p) in ink.pixels().iter().enumerate() {
        if p.alpha() > 0 {
            let (x, y) = (i as u32 % w, i as u32 / w);
            x0 = x0.min(x);
            y0 = y0.min(y);
            x1 = x1.max(x);
            y1 = y1.max(y);
        }
    }
    if x1 < x0 {
        return Err("Nothing to export".into());
    }
    let b = (BORDER_PT * dpi / 72.).round() as i32;
    let (cw, ch) = (x1 - x0 + 1 + 2 * b as u32, y1 - y0 + 1 + 2 * b as u32);
    let mut out = tiny_skia::Pixmap::new(cw, ch).ok_or("Invalid image size")?;
    if !transparent {
        let [r, g, bl] = d.doc_settings.background.unwrap_or([255, 255, 255]);
        out.fill(tiny_skia::Color::from_rgba8(r, g, bl, 255))
    }
    let shift = tiny_skia::Transform::from_translate(b as f32 - x0 as f32, b as f32 - y0 as f32);
    if d.doc_settings.background.is_some() && !transparent {
        // Draw the real drawing (with its background rectangle) over the fill.
        let tree = crate::style::parse_svg(&d.svg(colored))?;
        resvg::render(&tree, shift.pre_scale(k, k), &mut out.as_mut());
    } else {
        out.draw_pixmap(
            0,
            0,
            ink.as_ref(),
            &tiny_skia::PixmapPaint::default(),
            shift,
            None,
        );
    }
    Ok(out)
}

fn crc32(bytes: &[u8]) -> u32 {
    let mut c = !0u32;
    for &b in bytes {
        c ^= b as u32;
        for _ in 0..8 {
            c = if c & 1 != 0 { 0xEDB8_8320 ^ (c >> 1) } else { c >> 1 }
        }
    }
    !c
}

/// Adds a pHYs chunk (pixels per metre) after IHDR.
pub fn png_with_dpi(png: Vec<u8>, dpi: u32) -> Vec<u8> {
    // Signature (8) + IHDR chunk (4 + 4 + 13 + 4).
    const AT: usize = 8 + 25;
    if png.len() < AT || &png[12..16] != b"IHDR" {
        return png;
    }
    let ppm = (dpi as f64 / 0.0254).round() as u32;
    let mut chunk = b"pHYs".to_vec();
    chunk.extend(ppm.to_be_bytes());
    chunk.extend(ppm.to_be_bytes());
    chunk.push(1);
    let mut out = png[..AT].to_vec();
    out.extend(9u32.to_be_bytes());
    out.extend(&chunk);
    out.extend(crc32(&chunk).to_be_bytes());
    out.extend(&png[AT..]);
    out
}

/// GIF89a with a 216-colour cube palette (exact colours when there are
/// few), index 255 transparent when `transparent`.
pub fn gif(px: &tiny_skia::Pixmap, transparent: bool) -> Result<Vec<u8>> {
    let (w, h) = (px.width(), px.height());
    if w > 65535 || h > 65535 {
        return Err("Image too large for GIF".into());
    }
    let clear = |p: &tiny_skia::PremultipliedColorU8| transparent && p.alpha() < 128;
    let rgb = |p: &tiny_skia::PremultipliedColorU8| {
        if transparent {
            let c = p.demultiply();
            [c.red(), c.green(), c.blue()]
        } else {
            let a = 255 - p.alpha() as u16;
            [p.red(), p.green(), p.blue()].map(|c| (c as u16 + a).min(255) as u8)
        }
    };
    // Exact palette when the image has at most 255 colours.
    let mut palette: Vec<[u8; 3]> = vec![];
    let mut exact = true;
    for p in px.pixels().iter().filter(|p| !clear(p)) {
        let c = rgb(p);
        if !palette.contains(&c) {
            if palette.len() == 255 {
                exact = false;
                break;
            }
            palette.push(c)
        }
    }
    if !exact {
        palette = (0..216u32)
            .map(|i| [i / 36, i / 6 % 6, i % 6].map(|v| (v * 51) as u8))
            .collect();
    }
    let index = |c: [u8; 3]| -> u8 {
        if exact {
            palette.iter().position(|q| *q == c).unwrap_or(0) as u8
        } else {
            let q = c.map(|v| ((v as u32 * 5 + 127) / 255) as u8);
            q[0] * 36 + q[1] * 6 + q[2]
        }
    };
    let mut cache = std::collections::HashMap::new();
    let indices: Vec<u8> = px
        .pixels()
        .iter()
        .map(|p| {
            if clear(p) {
                255
            } else {
                let c = rgb(p);
                *cache.entry(c).or_insert_with(|| index(c))
            }
        })
        .collect();
    let mut out = b"GIF89a".to_vec();
    out.extend((w as u16).to_le_bytes());
    out.extend((h as u16).to_le_bytes());
    out.extend([0xF7, 0, 0]);
    for i in 0..256 {
        out.extend(palette.get(i).copied().unwrap_or([255, 255, 255]));
    }
    if transparent {
        out.extend([0x21, 0xF9, 4, 1, 0, 0, 255, 0]);
    }
    out.push(0x2C);
    out.extend([0, 0, 0, 0]);
    out.extend((w as u16).to_le_bytes());
    out.extend((h as u16).to_le_bytes());
    out.push(0);
    out.push(8);
    let data = weezl::encode::Encoder::new(weezl::BitOrder::Lsb, 8)
        .encode(&indices)
        .map_err(|e| e.to_string())?;
    for block in data.chunks(255) {
        out.push(block.len() as u8);
        out.extend(block);
    }
    out.push(0);
    out.push(0x3B);
    Ok(out)
}

// ---------------------------------------------------------------------------
// Vector primitives shared by the EMF and EPS writers
// ---------------------------------------------------------------------------

#[derive(Clone, Debug, PartialEq)]
pub struct Stroke {
    pub rgb: [u8; 3],
    pub width: f32,
    pub dashed: bool,
}

#[derive(Clone, Debug, PartialEq)]
pub enum Prim {
    /// A polyline, closed when it is filled.
    Poly {
        pts: Vec<V>,
        stroke: Option<Stroke>,
        fill: Option<[u8; 3]>,
    },
    Dot {
        c: V,
        r: f32,
        rgb: [u8; 3],
    },
    Text {
        /// Anchor: the centre of the text, or its left end when `left`.
        p: V,
        text: String,
        size: f32,
        rgb: [u8; 3],
        bold: bool,
        italic: bool,
        font: Option<String>,
        left: bool,
        width: f32,
        /// Clockwise turn (radians) about the text's centre (R7-1).
        angle: f32,
    },
}

/// Left end of the baseline of a text primitive turned by `angle` about
/// the text's centre (R7-1 rotated captions).
pub fn baseline_start(p: V, left: bool, width: f32, size: f32, angle: f32) -> V {
    let c = if left { V::new(p.x + width * 0.5, p.y) } else { p };
    c + emath::Rot2::from_angle(angle) * V::new(-width * 0.5, size * 0.35)
}
/// GDI font escapement (tenths of a degree counter-clockwise on screen).
pub fn escapement(angle: f32) -> i32 {
    ((-angle.to_degrees() * 10.).round() as i32).rem_euclid(3600)
}

/// The drawing as primitives in points, with the page size in points. The
/// origin is the top left of the ink box less the 2 pt border; y grows down.
pub fn prims(d: &Doc, colored: bool) -> (Vec<Prim>, V) {
    let ink = d.style.ink;
    let label = &d.doc_settings;
    let rgb = |c: eframe::egui::Color32| [c.r(), c.g(), c.b()];
    let mut out = vec![];
    for m in d.marks(colored) {
        match m {
            Mark::CaptionSpan(s) => out.push(Prim::Text {
                p: s.p,
                width: s.width(),
                text: s.text.clone(),
                size: s.size,
                rgb: s.rgb,
                bold: s.flags & 1 != 0,
                italic: s.flags & 2 != 0,
                font: s.font.clone().or_else(|| label.caption_font.clone()),
                left: true,
                angle: s.angle,
            }),
            Mark::Path(pts, pen) => out.push(Prim::Poly {
                pts,
                stroke: pen.outline.then_some(Stroke {
                    rgb: pen.rgb,
                    width: pen.width,
                    dashed: pen.dashed,
                }),
                // EPS and WMF have no transparency: a translucent fill (a
                // shadow tint, a see-through shape) is mixed with the paper,
                // as the EMF writer does.
                fill: pen.filled.then(|| {
                    let paper = d.doc_settings.background.unwrap_or([255, 255, 255]);
                    crate::figures::blend(paper, pen.fill_rgb(), f32::from(pen.opacity.min(100)) / 100.)
                }),
            }),
            Mark::Line(a, b) => out.push(Prim::Poly {
                pts: vec![a, b],
                stroke: Some(Stroke {
                    rgb: ink,
                    width: d.style.stroke,
                    dashed: false,
                }),
                fill: None,
            }),
            Mark::Dot(c, r, col) => out.push(Prim::Dot { c, r, rgb: rgb(col) }),
            Mark::Head(a, b, c) => out.push(Prim::Poly {
                pts: vec![a, b, c],
                stroke: None,
                fill: Some(ink),
            }),
            Mark::Text(p, text, size, col) => {
                let width = size * 0.6 * text.chars().count() as f32;
                out.push(Prim::Text {
                    p,
                    text,
                    size,
                    rgb: rgb(col),
                    bold: label.label_bold,
                    italic: label.label_italic,
                    font: label.label_font.clone(),
                    left: false,
                    width,
                    angle: 0.,
                })
            }
        }
    }
    // Ink bounds in drawing units.
    let (mut lo, mut hi) = (V::splat(f32::INFINITY), V::splat(f32::NEG_INFINITY));
    let mut add = |a: V, b: V| {
        lo = lo.min(a);
        hi = hi.max(b)
    };
    for p in &out {
        match p {
            Prim::Poly { pts, stroke, .. } => {
                let w = stroke.as_ref().map_or(0., |s| s.width * 0.5);
                for q in pts {
                    add(*q - V::splat(w), *q + V::splat(w))
                }
            }
            Prim::Dot { c, r, .. } => add(*c - V::splat(*r), *c + V::splat(*r)),
            Prim::Text { p, size, left, width, angle, .. } => {
                let x0 = if *left { p.x } else { p.x - width * 0.5 };
                if *angle == 0. {
                    add(V::new(x0, p.y - size * 0.5), V::new(x0 + width, p.y + size * 0.5))
                } else {
                    let c = V::new(x0 + width * 0.5, p.y);
                    let r = emath::Rot2::from_angle(*angle);
                    for corner in [V::new(-1., -1.), V::new(1., -1.), V::new(1., 1.), V::new(-1., 1.)] {
                        let q = c + r * V::new(corner.x * width * 0.5, corner.y * size * 0.5);
                        add(q, q)
                    }
                }
            }
        }
    }
    if !lo.x.is_finite() {
        lo = V::ZERO;
        hi = V::ZERO;
    }
    let k = d.style.scale.max(1e-4);
    let origin = lo - V::splat(BORDER_PT / k);
    let to = |v: V| (v - origin) * k;
    let size = (hi - lo) * k + V::splat(2. * BORDER_PT);
    let mut prims: Vec<Prim> = vec![];
    if let Some(bg) = d.doc_settings.background {
        prims.push(Prim::Poly {
            pts: vec![V::ZERO, V::new(size.x, 0.), size, V::new(0., size.y)],
            stroke: None,
            fill: Some(bg),
        })
    }
    prims.extend(out.into_iter().map(|p| match p {
        Prim::Poly { pts, stroke, fill } => Prim::Poly {
            pts: pts.into_iter().map(to).collect(),
            stroke: stroke.map(|s| Stroke { width: s.width * k, ..s }),
            fill,
        },
        Prim::Dot { c, r, rgb } => Prim::Dot { c: to(c), r: r * k, rgb },
        Prim::Text { p, text, size, rgb, bold, italic, font, left, width, angle } => Prim::Text {
            p: to(p),
            text,
            size: size * k,
            rgb,
            bold,
            italic,
            font,
            left,
            width: width * k,
            angle,
        },
    }));
    (prims, size)
}

impl crate::editor::Editor {
    /// Export ▸ image formats with the resolution and transparency options.
    pub fn image_export_menu(&mut self, ui: &mut eframe::egui::Ui) {
        use eframe::egui;
        let mut o = ImageOptions::saved();
        ui.horizontal(|ui| {
            ui.label("Resolution");
            ui.add(egui::DragValue::new(&mut o.dpi).range(72..=1200).suffix(" dpi"));
        });
        ui.checkbox(&mut o.transparent, "Transparent PNG/GIF background");
        if o != ImageOptions::saved() {
            crate::docstyle::set_image_options(o.dpi, o.transparent)
        }
        for f in ImageFormat::ALL {
            if ui.button(format!("{} (.{})", f.label(), f.ext())).clicked() {
                ui.close_menu();
                self.save(f.ext(), true);
            }
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn doc() -> Doc {
        let mut d = Doc::from_smiles("CC(=O)Oc1ccccc1C(=O)O").unwrap();
        d.notes.push(crate::captions::Caption::plain(
            emath::vec2(0., 200.),
            "Aspirin".into(),
        ));
        d
    }

    #[test]
    fn every_format_writes_its_magic_bytes() {
        let d = doc();
        let o = ImageOptions { dpi: 72, transparent: true };
        let magic: [(ImageFormat, &[u8]); 6] = [
            (ImageFormat::Png, b"\x89PNG\r\n\x1a\n"),
            (ImageFormat::Bmp, b"BM"),
            (ImageFormat::Jpg, b"\xFF\xD8\xFF"),
            (ImageFormat::Gif, b"GIF89a"),
            (ImageFormat::Eps, b"%!PS-Adobe-3.0 EPSF-3.0"),
            (ImageFormat::Emf, &[1, 0, 0, 0]),
        ];
        for (f, m) in magic {
            let bytes = export(&d, f, true, o).unwrap();
            assert!(bytes.starts_with(m), "{f:?}: {:?}", &bytes[..8.min(bytes.len())]);
        }
        let tif = export(&d, ImageFormat::Tif, true, o).unwrap();
        assert!(tif.starts_with(b"II*\0") || tif.starts_with(b"MM\0*"));
        let emf = export(&d, ImageFormat::Emf, true, o).unwrap();
        assert_eq!(&emf[40..44], b" EMF");
        assert!(export(&d, ImageFormat::Gif, true, o).unwrap().ends_with(&[0, 0x3B]));
        for f in ImageFormat::ALL {
            assert_eq!(ImageFormat::from_ext(f.ext()), Some(f));
        }
        assert_eq!(ImageFormat::from_ext("JPEG"), Some(ImageFormat::Jpg));
    }

    #[test]
    fn png_size_follows_dpi_and_printed_size() {
        let mut d = doc();
        d.style.scale = 0.5;
        let at = |dpi| raster(&d, false, dpi, true).unwrap();
        let (a, b) = (at(72), at(300));
        let ratio: f32 = 300. / 72.;
        // Same ink box; only the 2 pt border rounding differs.
        let ink72 = a.width() as f32 - 4.;
        let ink300 = b.width() as f32 - 2. * (2. * ratio).round();
        assert!((ink300 / ink72 - ratio).abs() < 0.05 * ratio, "{} {}", a.width(), b.width());
        // At 72 dpi one pixel is one printed point.
        let (prims, size) = prims(&d, false);
        assert!(!prims.is_empty());
        assert!((a.width() as f32 - size.x).abs() <= 0.1 * size.x + 4., "{} {}", a.width(), size.x);
        // pHYs records 300 dpi (11811 px/m).
        let png = export(&d, ImageFormat::Png, false, ImageOptions { dpi: 300, transparent: true }).unwrap();
        let at = png.windows(4).position(|w| w == b"pHYs").unwrap();
        assert_eq!(u32::from_be_bytes(png[at + 4..at + 8].try_into().unwrap()), 11811);
        // The border is 2 pt of empty space on every side.
        let edge = b.pixels()[..b.width() as usize].iter().all(|p| p.alpha() == 0);
        assert!(edge);
    }

    #[test]
    fn opaque_exports_use_the_background() {
        let mut d = doc();
        d.doc_settings.background = Some([0, 0, 80]);
        let px = raster(&d, false, 72, false).unwrap();
        let c = px.pixels()[0];
        assert_eq!((c.red(), c.green(), c.blue(), c.alpha()), (0, 0, 80, 255));
        let gif = gif(&px, false).unwrap();
        assert!(gif.starts_with(b"GIF89a"));
    }
}
