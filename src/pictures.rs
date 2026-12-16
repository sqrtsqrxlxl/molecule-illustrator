//! Embedded pictures (R8-O): the PNG, JPEG, BMP or TIFF data of a ChemDraw
//! `<embeddedobject>` drawn instead of a placeholder.
//!
//! The picture is scaled to at most `MAX_SIDE` pixels a side, its colours
//! are rounded to 5 bits a channel, and runs of equal pixels are merged
//! into rectangles. Each rectangle is a filled `Mark::Path`, so the canvas
//! and every exporter (PNG, SVG, PDF, EMF/WMF, EPS) draw the same picture
//! without image support of their own. Transparent pixels are left out.
//! Pictures that only have metafile or PICT data keep the placeholder.
use crate::{
    figures::{Figure, Pen, Shade},
    render::Mark,
};
use std::{
    collections::HashMap,
    sync::{Arc, Mutex, OnceLock},
};

/// Largest side of the decoded picture in pixels.
pub const MAX_SIDE: u32 = 200;

/// One rectangle of equal colour, in pixels of the scaled picture.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Cell {
    pub x0: u16,
    pub y0: u16,
    pub x1: u16,
    pub y1: u16,
    pub rgb: [u8; 3],
}
/// A decoded picture: its scaled size and rectangles.
#[derive(Debug, PartialEq)]
pub struct Picture {
    pub w: u32,
    pub h: u32,
    pub cells: Vec<Cell>,
}

/// The picture data an embedded object is drawn from, best first.
fn data(e: &crate::cdxml_compat::Embedded) -> Option<&str> {
    ["PNG", "JPEG", "BMP", "TIFF"].into_iter().find_map(|k| e.attrs.iter().find(|a| a.0 == k).map(|a| a.1.as_str()))
}

fn key(s: &str) -> u64 {
    use std::hash::{Hash, Hasher};
    let mut h = std::collections::hash_map::DefaultHasher::new();
    s.len().hash(&mut h);
    let b = s.as_bytes();
    let step = (b.len() / 4096).max(1);
    for i in (0..b.len()).step_by(step) {
        b[i].hash(&mut h)
    }
    if let Some(&last) = b.last() {
        last.hash(&mut h)
    }
    h.finish()
}

fn quantize(v: u8) -> u8 {
    let q = (u16::from(v) * 31 + 127) / 255;
    ((q * 255 + 15) / 31) as u8
}

/// Rectangles of equal colour covering the opaque pixels of `img`.
pub fn cells(img: &image::RgbaImage) -> Vec<Cell> {
    let (w, h) = img.dimensions();
    let mut out: Vec<Cell> = vec![];
    // Rectangles still open below the previous row, by run.
    let mut open: HashMap<(u16, u16, [u8; 3]), usize> = HashMap::new();
    for y in 0..h {
        let mut next = HashMap::new();
        let mut x = 0;
        while x < w {
            let p = img.get_pixel(x, y).0;
            if p[3] < 128 {
                x += 1;
                continue;
            }
            let rgb = [quantize(p[0]), quantize(p[1]), quantize(p[2])];
            let start = x;
            while x < w {
                let q = img.get_pixel(x, y).0;
                if q[3] < 128 || [quantize(q[0]), quantize(q[1]), quantize(q[2])] != rgb {
                    break;
                }
                x += 1
            }
            let run = (start as u16, x as u16, rgb);
            match open.remove(&run) {
                Some(i) => {
                    out[i].y1 = y as u16 + 1;
                    next.insert(run, i);
                }
                None => {
                    out.push(Cell { x0: run.0, y0: y as u16, x1: run.1, y1: y as u16 + 1, rgb });
                    next.insert(run, out.len() - 1);
                }
            }
        }
        open = next;
    }
    out
}

/// Decodes picture bytes and scales them to at most `MAX_SIDE` a side.
pub fn decode(bytes: &[u8]) -> Option<Picture> {
    let img = image::load_from_memory(bytes).ok()?;
    let (w, h) = (img.width(), img.height());
    if w == 0 || h == 0 {
        return None;
    }
    let s = (MAX_SIDE as f32 / w.max(h) as f32).min(1.);
    let (nw, nh) = (((w as f32 * s).round() as u32).max(1), ((h as f32 * s).round() as u32).max(1));
    let img = if (nw, nh) == (w, h) { img.to_rgba8() } else { img.resize_exact(nw, nh, image::imageops::FilterType::Triangle).to_rgba8() };
    Some(Picture { w: nw, h: nh, cells: cells(&img) })
}

/// Picture bytes from CDXML text: ChemDraw writes them in hexadecimal;
/// base64 is accepted too.
pub fn bytes(text: &str) -> Option<Vec<u8>> {
    let t: Vec<u8> = text.bytes().filter(|c| !c.is_ascii_whitespace()).collect();
    if !t.is_empty() && t.len().is_multiple_of(2) && t.iter().all(u8::is_ascii_hexdigit) {
        let v = |c: u8| (c as char).to_digit(16).unwrap_or(0) as u8;
        return Some(t.chunks_exact(2).map(|p| (v(p[0]) << 4) | v(p[1])).collect());
    }
    crate::cdxml_compat::base64(text)
}

type Cache = Mutex<HashMap<u64, Option<Arc<Picture>>>>;
/// Decoded rectangles the cache holds before it starts again (about 48 MB).
const CACHE_CELLS: usize = 4_000_000;
fn cache() -> &'static Cache {
    static C: OnceLock<Cache> = OnceLock::new();
    C.get_or_init(Default::default)
}

/// The decoded picture of an embedded object (cached by its data).
pub fn picture(e: &crate::cdxml_compat::Embedded) -> Option<Arc<Picture>> {
    let text = data(e)?;
    let k = key(text);
    if let Some(p) = cache().lock().ok()?.get(&k) {
        return p.clone();
    }
    let p = bytes(text).and_then(|b| decode(&b)).map(Arc::new);
    let mut c = cache().lock().ok()?;
    // Bounded by the rectangles held, not by the number of pictures: a
    // count limit below a document's picture count emptied the cache on
    // every frame, decoding every picture again each time it was drawn.
    let cells: usize = c.values().flatten().map(|p| p.cells.len() + 1).sum::<usize>() + c.len();
    if cells > CACHE_CELLS {
        c.clear()
    }
    c.insert(k, p.clone());
    p
}

/// True when the picture of `e` is decoded and kept (tests).
#[cfg(test)]
pub fn cached(e: &crate::cdxml_compat::Embedded) -> bool {
    data(e).is_some_and(|t| cache().lock().is_ok_and(|c| c.contains_key(&key(t))))
}

/// The marks of a decoded embedded picture, in the figure's frame; `None`
/// when the figure has no picture that decodes.
pub fn marks(f: &Figure) -> Option<Vec<Mark>> {
    let pic = picture(f.embedded.as_ref()?)?;
    let corner = f.center - f.x - f.y;
    let (ux, uy) = (f.x * 2. / pic.w as f32, f.y * 2. / pic.h as f32);
    // A sliver of overlap hides seams between neighbouring cells.
    let pad = 0.35;
    let at = |x: f32, y: f32| corner + ux * x + uy * y;
    Some(
        pic.cells
            .iter()
            .map(|c| {
                let (x0, y0) = (f32::from(c.x0), f32::from(c.y0));
                let x1 = f32::from(c.x1) + if u32::from(c.x1) < pic.w { pad } else { 0. };
                let y1 = f32::from(c.y1) + if u32::from(c.y1) < pic.h { pad } else { 0. };
                Mark::Path(
                    vec![at(x0, y0), at(x1, y0), at(x1, y1), at(x0, y1), at(x0, y0)],
                    Pen {
                        filled: true,
                        fill: c.rgb,
                        rgb: c.rgb,
                        opacity: 100,
                        outline: false,
                        dashed: false,
                        doubled: false,
                        shade: Shade::Flat,
                        width: 0.25,
                        ..Pen::default()
                    },
                )
            })
            .collect(),
    )
}

#[cfg(test)]
mod tests {
    use super::*;

    fn png(w: u32, h: u32, f: impl Fn(u32, u32) -> [u8; 4]) -> Vec<u8> {
        let img = image::RgbaImage::from_fn(w, h, |x, y| image::Rgba(f(x, y)));
        let mut out = vec![];
        image::DynamicImage::ImageRgba8(img).write_to(&mut std::io::Cursor::new(&mut out), image::ImageFormat::Png).unwrap();
        out
    }

    #[test]
    fn runs_merge_into_rectangles_and_skip_transparency() {
        // Left half red, right half transparent, a blue bottom row.
        let bytes = png(8, 6, |x, y| match (x, y) {
            (_, 5) => [0, 0, 255, 255],
            (0..=3, _) => [255, 0, 0, 255],
            _ => [0, 0, 0, 0],
        });
        let p = decode(&bytes).unwrap();
        assert_eq!((p.w, p.h), (8, 6));
        assert_eq!(p.cells.len(), 2, "{:?}", p.cells);
        assert_eq!(p.cells[0], Cell { x0: 0, y0: 0, x1: 4, y1: 5, rgb: [255, 0, 0] });
        assert_eq!(p.cells[1], Cell { x0: 0, y0: 5, x1: 8, y1: 6, rgb: [0, 0, 255] });
    }

    #[test]
    fn large_pictures_are_scaled_down() {
        let bytes = png(800, 400, |x, _| if x < 400 { [0, 0, 0, 255] } else { [255, 255, 255, 255] });
        let p = decode(&bytes).unwrap();
        assert_eq!((p.w, p.h), (MAX_SIDE, MAX_SIDE / 2));
        assert!(p.cells.len() <= 4, "{}", p.cells.len());
    }
}
