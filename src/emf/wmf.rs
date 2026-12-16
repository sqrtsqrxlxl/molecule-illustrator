//! Windows Metafile (WMF) export (R4-8): the 16-bit predecessor of EMF that
//! older Office versions and many publishing tools still read. Written from
//! the same vector primitives as the EMF and EPS files (`imgexport::prims`),
//! with an Aldus placeable header that carries the printed size, and the
//! drawing's CDX in comment escapes (`super::embed`) so the picture opens
//! back into an editable structure.
//!
//! Text is written in the ANSI code page: characters outside Latin-1 become
//! "?" (use EMF for Greek letters and other symbols).
use super::embed;
use crate::{
    imgexport::{prims, Prim},
    model::Doc,
};

const KEY: u32 = 0x9AC6_CDD7;
const META_EOF: u16 = 0x0000;
const META_SETBKMODE: u16 = 0x0102;
const META_SETPOLYFILLMODE: u16 = 0x0106;
const META_SETTEXTCOLOR: u16 = 0x0209;
const META_SETWINDOWORG: u16 = 0x020B;
const META_SETWINDOWEXT: u16 = 0x020C;
const META_SELECTOBJECT: u16 = 0x012D;
const META_SETTEXTALIGN: u16 = 0x012E;
const META_DELETEOBJECT: u16 = 0x01F0;
const META_CREATEPENINDIRECT: u16 = 0x02FA;
const META_CREATEFONTINDIRECT: u16 = 0x02FB;
const META_CREATEBRUSHINDIRECT: u16 = 0x02FC;
const META_POLYGON: u16 = 0x0324;
const META_POLYLINE: u16 = 0x0325;
const META_ELLIPSE: u16 = 0x0418;
const META_EXTTEXTOUT: u16 = 0x0A32;

/// Logical units per inch (twips) unless the drawing is too large for
/// 16-bit coordinates.
const TWIPS: f32 = 1440.;
const MAX_COORD: f32 = 32_000.;

struct Writer {
    body: Vec<u8>,
    max_words: u32,
    /// Object table slots in use (GDI reuses the lowest free index).
    slots: Vec<bool>,
}
impl Writer {
    fn rec(&mut self, func: u16, params: &[u8]) {
        let mut p = params.to_vec();
        if p.len() % 2 == 1 {
            p.push(0)
        }
        let words = 3 + p.len() as u32 / 2;
        self.max_words = self.max_words.max(words);
        self.body.extend(words.to_le_bytes());
        self.body.extend(func.to_le_bytes());
        self.body.extend(p);
    }
    fn raw(&mut self, rec: &[u8]) {
        let words = rec.len() as u32 / 2;
        self.max_words = self.max_words.max(words);
        self.body.extend_from_slice(rec)
    }
    fn words(&mut self, func: u16, w: &[i16]) {
        let p: Vec<u8> = w.iter().flat_map(|v| v.to_le_bytes()).collect();
        self.rec(func, &p)
    }
    /// Records a created object and returns its table index.
    fn create(&mut self, func: u16, params: &[u8]) -> u16 {
        self.rec(func, params);
        let i = match self.slots.iter().position(|used| !used) {
            Some(i) => i,
            None => {
                self.slots.push(false);
                self.slots.len() - 1
            }
        };
        self.slots[i] = true;
        i as u16
    }
    fn delete(&mut self, i: u16) {
        self.words(META_DELETEOBJECT, &[i as i16]);
        self.slots[i as usize] = false
    }
    fn select(&mut self, i: u16) {
        self.words(META_SELECTOBJECT, &[i as i16])
    }
}

fn colorref([r, g, b]: [u8; 3]) -> [u8; 4] {
    [r, g, b, 0]
}
fn pen(style: u16, width: i16, rgb: [u8; 3]) -> Vec<u8> {
    let mut p = vec![];
    p.extend(style.to_le_bytes());
    p.extend(width.to_le_bytes());
    p.extend(0i16.to_le_bytes());
    p.extend(colorref(rgb));
    p
}
fn brush(style: u16, rgb: [u8; 3]) -> Vec<u8> {
    let mut p = vec![];
    p.extend(style.to_le_bytes());
    p.extend(colorref(rgb));
    p.extend(0u16.to_le_bytes());
    p
}
fn font(height: i16, bold: bool, italic: bool, face: &str, escapement: i16) -> Vec<u8> {
    let mut p = vec![];
    p.extend((-height.max(1)).to_le_bytes());
    p.extend(0i16.to_le_bytes()); // width
    p.extend(escapement.to_le_bytes()); // escapement and orientation (R7-1)
    p.extend(escapement.to_le_bytes());
    p.extend((if bold { 700i16 } else { 400 }).to_le_bytes());
    // italic, underline, strike-out, ANSI charset, precisions, antialiased quality, pitch.
    p.extend([italic as u8, 0, 0, 0, 0, 0, 4, 0]);
    let mut name: Vec<u8> = ansi(face).into_iter().take(31).collect();
    name.resize(32, 0);
    p.extend(name);
    p
}
/// Latin-1 bytes of `s` ("?" for other characters).
fn ansi(s: &str) -> Vec<u8> {
    s.chars().map(|c| if (c as u32) < 256 { c as u8 } else { b'?' }).collect()
}

/// The drawing as a placeable WMF file, with its CDX in comments when
/// `cdx` is given.
pub fn write(d: &Doc, colored: bool, cdx: Option<&[u8]>) -> Vec<u8> {
    let (list, size) = prims(d, colored);
    let largest = size.x.max(size.y).max(1.) * TWIPS / 72.;
    let inch = if largest > MAX_COORD { (TWIPS * MAX_COORD / largest).floor().max(1.) } else { TWIPS };
    let k = inch / 72.;
    let u = |v: f32| (v * k).round().clamp(-32_767., 32_767.) as i16;
    let (w, h) = (u(size.x).max(1), u(size.y).max(1));
    let mut e = Writer {
        body: vec![],
        max_words: 0,
        slots: vec![],
    };
    for c in embed::wmf_comments(cdx.unwrap_or(&[])) {
        e.raw(&c)
    }
    e.words(META_SETWINDOWORG, &[0, 0]);
    e.words(META_SETWINDOWEXT, &[h, w]);
    e.words(META_SETBKMODE, &[1]); // TRANSPARENT
    e.words(META_SETPOLYFILLMODE, &[2]); // WINDING
    // Permanent objects: null pen, null brush and a base font, so temporary
    // objects are never deleted while selected.
    let null_pen = e.create(META_CREATEPENINDIRECT, &pen(5, 0, [0, 0, 0]));
    let null_brush = e.create(META_CREATEBRUSHINDIRECT, &brush(1, [0, 0, 0]));
    let base_font = e.create(META_CREATEFONTINDIRECT, &font(u(10.), false, false, "Arial", 0));
    e.select(null_pen);
    e.select(null_brush);
    e.select(base_font);
    for p in &list {
        match p {
            Prim::Poly { pts, stroke, fill } => {
                if pts.len() < 2 {
                    continue;
                }
                let pn = stroke.as_ref().map(|s| {
                    // PS_SOLID or PS_DASH; widths above one unit draw with round caps.
                    let i = e.create(META_CREATEPENINDIRECT, &pen(u16::from(s.dashed), u(s.width).max(1), s.rgb));
                    e.select(i);
                    i
                });
                let br = fill.map(|c| {
                    let i = e.create(META_CREATEBRUSHINDIRECT, &brush(0, c));
                    e.select(i);
                    i
                });
                let mut params = vec![];
                params.extend((pts.len().min(16_000) as i16).to_le_bytes());
                for q in pts.iter().take(16_000) {
                    params.extend(u(q.x).to_le_bytes());
                    params.extend(u(q.y).to_le_bytes());
                }
                e.rec(if fill.is_some() { META_POLYGON } else { META_POLYLINE }, &params);
                if let Some(i) = pn {
                    e.select(null_pen);
                    e.delete(i)
                }
                if let Some(i) = br {
                    e.select(null_brush);
                    e.delete(i)
                }
            }
            Prim::Dot { c, r, rgb } => {
                let i = e.create(META_CREATEBRUSHINDIRECT, &brush(0, *rgb));
                e.select(i);
                e.words(META_ELLIPSE, &[u(c.y + r), u(c.x + r), u(c.y - r), u(c.x - r)]);
                e.select(null_brush);
                e.delete(i)
            }
            Prim::Text { p, text, size, rgb, bold, italic, font: face, left, width, angle } => {
                let bytes = ansi(text);
                if bytes.is_empty() {
                    continue;
                }
                let face = face.as_deref().filter(|f| !f.trim().is_empty()).unwrap_or("Arial");
                let f = e.create(META_CREATEFONTINDIRECT, &font(u(*size), *bold, *italic, face, crate::imgexport::escapement(*angle) as i16));
                e.select(f);
                let mut c = vec![];
                c.extend(colorref(*rgb));
                e.rec(META_SETTEXTCOLOR, &c);
                // TA_BASELINE with TA_CENTER or TA_LEFT.
                let turned = *angle != 0.;
                e.words(META_SETTEXTALIGN, &[24 | if *left || turned { 0 } else { 6 }]);
                let n = bytes.len().min(4_000);
                let mut params = vec![];
                let at = if turned {
                    crate::imgexport::baseline_start(*p, *left, *width, *size, *angle)
                } else {
                    emath::vec2(p.x, p.y + size * 0.35)
                };
                params.extend(u(at.y).to_le_bytes());
                params.extend(u(at.x).to_le_bytes());
                params.extend((n as i16).to_le_bytes());
                params.extend(0u16.to_le_bytes()); // no clipping rectangle
                params.extend(&bytes[..n]);
                if n % 2 == 1 {
                    params.push(0)
                }
                let advance = u(width / bytes.len() as f32).max(1);
                for _ in 0..n {
                    params.extend(advance.to_le_bytes())
                }
                e.rec(META_EXTTEXTOUT, &params);
                e.select(base_font);
                e.delete(f)
            }
        }
    }
    e.words(META_EOF, &[]);
    // META_HEADER, then the placeable header in front of it.
    let mut meta = vec![];
    meta.extend(1u16.to_le_bytes()); // memory metafile
    meta.extend(9u16.to_le_bytes());
    meta.extend(0x0300u16.to_le_bytes());
    meta.extend((9 + e.body.len() as u32 / 2).to_le_bytes());
    meta.extend((e.slots.len() as u16).to_le_bytes());
    meta.extend(e.max_words.to_le_bytes());
    meta.extend(0u16.to_le_bytes());
    let mut out = vec![];
    out.extend(KEY.to_le_bytes());
    out.extend(0u16.to_le_bytes());
    for v in [0i16, 0, w, h] {
        out.extend(v.to_le_bytes())
    }
    out.extend((inch as u16).to_le_bytes());
    out.extend(0u32.to_le_bytes());
    let checksum = out
        .chunks_exact(2)
        .fold(0u16, |x, c| x ^ u16::from_le_bytes([c[0], c[1]]));
    out.extend(checksum.to_le_bytes());
    out.extend(meta);
    out.extend(e.body);
    out
}

#[cfg(test)]
mod tests {
    use super::*;

    fn u16_at(b: &[u8], i: usize) -> u16 {
        u16::from_le_bytes(b[i..i + 2].try_into().unwrap())
    }
    fn u32_at(b: &[u8], i: usize) -> u32 {
        u32::from_le_bytes(b[i..i + 4].try_into().unwrap())
    }

    #[test]
    fn records_are_well_formed_and_carry_the_structure() {
        let mut d = Doc::from_smiles("OC(=O)c1ccccc1").unwrap();
        d.notes.push(crate::captions::Caption::plain(emath::vec2(0., 150.), "Benzoic acid".into()));
        let cdx = d.to_cdx().unwrap();
        let b = write(&d, true, Some(&cdx));
        assert_eq!(u32_at(&b, 0), KEY);
        let checksum = (0..10).fold(0u16, |x, i| x ^ u16_at(&b, 2 * i));
        assert_eq!(u16_at(&b, 20), checksum);
        let m = &b[22..];
        assert_eq!(u16_at(m, 2), 9);
        assert_eq!(2 * u32_at(m, 6) as usize, m.len());
        let (mut at, mut funcs, mut max) = (18, vec![], 0);
        while at < m.len() {
            let words = u32_at(m, at);
            max = max.max(words);
            funcs.push(u16_at(m, at + 4));
            at += 2 * words as usize;
        }
        assert_eq!(at, m.len());
        assert_eq!(u32_at(m, 12), max);
        assert_eq!(*funcs.last().unwrap(), META_EOF);
        for f in [META_POLYLINE, META_EXTTEXTOUT, META_CREATEPENINDIRECT, 0x0626] {
            assert!(funcs.contains(&f), "{f:#x}");
        }
        // Printed size: bounding box at 1440 units per inch.
        let (_, size) = prims(&d, true);
        assert!((u16_at(&b, 10) as f32 - size.x * 20.).abs() <= 1.);
        assert_eq!(u16_at(&b, 14), 1440);
        let back = embed::read_metafile(&b).unwrap();
        assert_eq!(back.summary(), d.summary());
        assert_eq!(back.notes.len(), 1);
        // Without a payload the picture has no structure.
        let plain = write(&d, true, None);
        assert_eq!(embed::read_metafile(&plain).unwrap().notes[0].1, embed::NO_STRUCTURE);
    }

    #[test]
    fn large_drawings_shrink_the_unit_to_fit_16_bits() {
        let mut d = Doc::from_smiles("CCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCC").unwrap();
        d.style.scale = 4.;
        let b = write(&d, false, None);
        let inch = u16_at(&b, 14);
        assert!(inch < 1440, "{inch}");
        assert!(u16_at(&b, 10) as i16 > 0);
    }

    #[cfg(windows)]
    #[test]
    fn windows_plays_the_metafile() {
        use windows_sys::Win32::Graphics::Gdi::{
            CreateCompatibleDC, DeleteDC, DeleteMetaFile, PlayMetaFile, SetMetaFileBitsEx,
        };
        let mut d = Doc::from_smiles("c1ccccc1CC(=O)N").unwrap();
        d.notes.push(crate::captions::Caption::plain(emath::vec2(0., 120.), "Amide".into()));
        let b = write(&d, true, Some(&d.to_cdx().unwrap()));
        let m = &b[22..];
        // SAFETY: GDI copies the bytes; every handle is released below.
        unsafe {
            let h = SetMetaFileBitsEx(m.len() as u32, m.as_ptr());
            assert!(!h.is_null());
            let dc = CreateCompatibleDC(std::ptr::null_mut());
            assert_ne!(PlayMetaFile(dc, h), 0);
            DeleteDC(dc);
            DeleteMetaFile(h);
        }
    }
}
