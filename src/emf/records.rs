//! Enhanced Metafile (EMF) file-export writer (WP-G; `crate::emf::write`). The
//! clipboard picture uses the parent module's SVG-tree writer. Vector output from `imgexport::prims`: pens with
//! round caps and joins, solid brushes, ellipses for dots and TrueType text.
//!
//! One logical unit is 0.01 mm (the reference device is declared at 100
//! pixels per millimetre), so `rclFrame` and `rclBounds` share one scale.
use crate::{
    imgexport::{prims, Prim},
    model::Doc,
};

/// Logical units per printed point.
const UNITS_PER_PT: f32 = 2540. / 72.;

const EMR_HEADER: u32 = 1;
const EMR_POLYGON: u32 = 3;
const EMR_POLYLINE: u32 = 4;
const EMR_EOF: u32 = 14;
const EMR_SETMAPMODE: u32 = 17;
const EMR_SETBKMODE: u32 = 18;
const EMR_SETTEXTALIGN: u32 = 22;
const EMR_SETTEXTCOLOR: u32 = 24;
const EMR_SELECTOBJECT: u32 = 37;
const EMR_CREATEBRUSHINDIRECT: u32 = 39;
const EMR_DELETEOBJECT: u32 = 40;
const EMR_ELLIPSE: u32 = 42;
const EMR_EXTCREATEFONTINDIRECTW: u32 = 82;
const EMR_EXTTEXTOUTW: u32 = 84;
const EMR_EXTCREATEPEN: u32 = 95;

const NULL_BRUSH: u32 = 0x8000_0005;
const NULL_PEN: u32 = 0x8000_0008;
const SYSTEM_FONT: u32 = 0x8000_000D;

const PEN: u32 = 1;
const BRUSH: u32 = 2;
const FONT: u32 = 3;

struct Writer {
    out: Vec<u8>,
    records: u32,
    lo: (i32, i32),
    hi: (i32, i32),
}
impl Writer {
    fn rec(&mut self, ty: u32, body: &[u8]) {
        let mut body = body.to_vec();
        while !body.len().is_multiple_of(4) {
            body.push(0)
        }
        self.out.extend(ty.to_le_bytes());
        self.out.extend((8 + body.len() as u32).to_le_bytes());
        self.out.extend(body);
        self.records += 1
    }
    fn select(&mut self, h: u32) {
        self.rec(EMR_SELECTOBJECT, &h.to_le_bytes())
    }
    fn delete(&mut self, h: u32) {
        self.rec(EMR_DELETEOBJECT, &h.to_le_bytes())
    }
}

fn colorref([r, g, b]: [u8; 3]) -> u32 {
    r as u32 | (g as u32) << 8 | (b as u32) << 16
}
fn unit(v: f32) -> i32 {
    (v * UNITS_PER_PT).round() as i32
}
fn rect(l: i32, t: i32, r: i32, b: i32) -> Vec<u8> {
    [l, t, r, b].iter().flat_map(|v| v.to_le_bytes()).collect()
}

/// The drawing as an EMF file.
pub fn write(d: &Doc, colored: bool) -> Vec<u8> {
    let (list, size) = prims(d, colored);
    let (w, h) = (unit(size.x).max(1), unit(size.y).max(1));
    let mut e = Writer {
        out: vec![],
        records: 0,
        lo: (0, 0),
        hi: (w, h),
    };
    // Header is patched at the end.
    e.rec(EMR_HEADER, &[0u8; 100]);
    e.rec(EMR_SETMAPMODE, &1u32.to_le_bytes()); // MM_TEXT
    e.rec(EMR_SETBKMODE, &1u32.to_le_bytes()); // TRANSPARENT
    for p in &list {
        match p {
            Prim::Poly { pts, stroke, fill } => {
                if pts.len() < 2 {
                    continue;
                }
                let pen = stroke.as_ref().map(|s| {
                    // PS_GEOMETRIC | PS_ENDCAP_ROUND | PS_JOIN_ROUND, solid or dashed.
                    let style = 0x0001_0000u32 | if s.dashed { 1 } else { 0 };
                    let mut b = vec![];
                    b.extend(PEN.to_le_bytes());
                    b.extend([0u8; 16]); // no DIB pattern
                    b.extend(style.to_le_bytes());
                    b.extend((unit(s.width).max(1) as u32).to_le_bytes());
                    b.extend(0u32.to_le_bytes()); // BS_SOLID
                    b.extend(colorref(s.rgb).to_le_bytes());
                    b.extend(0u32.to_le_bytes()); // hatch
                    b.extend(0u32.to_le_bytes()); // no style entries
                    b
                });
                match &pen {
                    Some(b) => {
                        e.rec(EMR_EXTCREATEPEN, b);
                        e.select(PEN)
                    }
                    None => e.select(NULL_PEN),
                }
                match fill {
                    Some(c) => {
                        let mut b = vec![];
                        b.extend(BRUSH.to_le_bytes());
                        b.extend(0u32.to_le_bytes()); // BS_SOLID
                        b.extend(colorref(*c).to_le_bytes());
                        b.extend(0u32.to_le_bytes());
                        e.rec(EMR_CREATEBRUSHINDIRECT, &b);
                        e.select(BRUSH)
                    }
                    None => e.select(NULL_BRUSH),
                }
                let ps: Vec<(i32, i32)> = pts.iter().map(|v| (unit(v.x), unit(v.y))).collect();
                let (mut l, mut t, mut r, mut bm) = (i32::MAX, i32::MAX, i32::MIN, i32::MIN);
                for &(x, y) in &ps {
                    l = l.min(x);
                    t = t.min(y);
                    r = r.max(x);
                    bm = bm.max(y);
                }
                let mut b = rect(l, t, r, bm);
                b.extend((ps.len() as u32).to_le_bytes());
                for (x, y) in &ps {
                    b.extend(x.to_le_bytes());
                    b.extend(y.to_le_bytes());
                }
                e.rec(if fill.is_some() { EMR_POLYGON } else { EMR_POLYLINE }, &b);
                e.select(NULL_PEN);
                e.select(NULL_BRUSH);
                if pen.is_some() {
                    e.delete(PEN)
                }
                if fill.is_some() {
                    e.delete(BRUSH)
                }
            }
            Prim::Dot { c, r, rgb } => {
                let mut b = vec![];
                b.extend(BRUSH.to_le_bytes());
                b.extend(0u32.to_le_bytes());
                b.extend(colorref(*rgb).to_le_bytes());
                b.extend(0u32.to_le_bytes());
                e.rec(EMR_CREATEBRUSHINDIRECT, &b);
                e.select(BRUSH);
                e.select(NULL_PEN);
                e.rec(
                    EMR_ELLIPSE,
                    &rect(unit(c.x - r), unit(c.y - r), unit(c.x + r), unit(c.y + r)),
                );
                e.select(NULL_BRUSH);
                e.delete(BRUSH)
            }
            Prim::Text { p, text, size, rgb, bold, italic, font, left, width, angle } => {
                let chars: Vec<u16> = text.encode_utf16().collect();
                if chars.is_empty() {
                    continue;
                }
                // LOGFONTW.
                let mut f = vec![];
                f.extend(FONT.to_le_bytes());
                f.extend((-unit(*size).max(1)).to_le_bytes()); // character height
                f.extend(0i32.to_le_bytes());
                // Escapement and orientation of a rotated caption (R7-1).
                let esc = crate::imgexport::escapement(*angle);
                f.extend(esc.to_le_bytes());
                f.extend(esc.to_le_bytes());
                f.extend((if *bold { 700i32 } else { 400 }).to_le_bytes());
                f.extend([*italic as u8, 0, 0, 1, 0, 0, 4, 0]); // charset DEFAULT, quality ANTIALIASED
                let face = font.as_deref().filter(|f| !f.trim().is_empty()).unwrap_or("Arial");
                let mut name: Vec<u16> = face.encode_utf16().take(31).collect();
                name.resize(32, 0);
                f.extend(name.iter().flat_map(|c| c.to_le_bytes()));
                e.rec(EMR_EXTCREATEFONTINDIRECTW, &f);
                e.select(FONT);
                e.rec(EMR_SETTEXTCOLOR, &colorref(*rgb).to_le_bytes());
                // TA_BASELINE | TA_CENTER or TA_LEFT.
                let turned = *angle != 0.;
                let align: u32 = 24 | if *left || turned { 0 } else { 6 };
                e.rec(EMR_SETTEXTALIGN, &align.to_le_bytes());
                let base = if turned {
                    let q = crate::imgexport::baseline_start(*p, *left, *width, *size, *angle);
                    (unit(q.x), unit(q.y))
                } else {
                    (unit(p.x), unit(p.y + size * 0.35))
                };
                let n = chars.len() as u32;
                let string_at = 76u32;
                let string_len = (n * 2).div_ceil(4) * 4;
                let mut b = rect(0, 0, -1, -1);
                b.extend(1u32.to_le_bytes()); // GM_COMPATIBLE
                b.extend(1f32.to_le_bytes());
                b.extend(1f32.to_le_bytes());
                b.extend(base.0.to_le_bytes());
                b.extend(base.1.to_le_bytes());
                b.extend(n.to_le_bytes());
                b.extend(string_at.to_le_bytes());
                b.extend(0u32.to_le_bytes()); // options
                b.extend(rect(0, 0, -1, -1));
                b.extend((string_at + string_len).to_le_bytes()); // offDx
                let mut s: Vec<u8> = chars.iter().flat_map(|c| c.to_le_bytes()).collect();
                s.resize(string_len as usize, 0);
                b.extend(s);
                let advance = unit(width / n as f32).max(1);
                for _ in 0..n {
                    b.extend(advance.to_le_bytes());
                }
                e.rec(EMR_EXTTEXTOUTW, &b);
                e.select(SYSTEM_FONT);
                e.delete(FONT)
            }
        }
    }
    let mut eof = vec![];
    eof.extend(0u32.to_le_bytes());
    eof.extend(16u32.to_le_bytes());
    eof.extend(20u32.to_le_bytes());
    e.rec(EMR_EOF, &eof);
    // Header.
    let (lo, hi) = (e.lo, e.hi);
    let mut hdr = vec![];
    hdr.extend(rect(lo.0, lo.1, hi.0 - 1, hi.1 - 1)); // rclBounds (device units)
    hdr.extend(rect(lo.0, lo.1, hi.0, hi.1)); // rclFrame (0.01 mm)
    hdr.extend(0x464D_4520u32.to_le_bytes());
    hdr.extend(0x0001_0000u32.to_le_bytes());
    hdr.extend((e.out.len() as u32).to_le_bytes());
    hdr.extend(e.records.to_le_bytes());
    hdr.extend(4u16.to_le_bytes()); // handles: 0 reserved + pen, brush, font
    hdr.extend(0u16.to_le_bytes());
    hdr.extend(0u32.to_le_bytes()); // no description
    hdr.extend(0u32.to_le_bytes());
    hdr.extend(0u32.to_le_bytes()); // no palette
    hdr.extend(21000i32.to_le_bytes()); // reference device: 210 x 297 mm
    hdr.extend(29700i32.to_le_bytes());
    hdr.extend(210i32.to_le_bytes());
    hdr.extend(297i32.to_le_bytes());
    hdr.extend(0u32.to_le_bytes()); // no pixel format
    hdr.extend(0u32.to_le_bytes());
    hdr.extend(0u32.to_le_bytes()); // not OpenGL
    hdr.extend(210_000i32.to_le_bytes());
    hdr.extend(297_000i32.to_le_bytes());
    e.out[8..108].copy_from_slice(&hdr);
    e.out
}

#[cfg(test)]
mod tests {
    use super::*;

    fn u32_at(b: &[u8], i: usize) -> u32 {
        u32::from_le_bytes(b[i..i + 4].try_into().unwrap())
    }

    #[test]
    fn records_are_well_formed() {
        let mut d = Doc::from_smiles("OC(=O)c1ccccc1").unwrap();
        d.notes.push(crate::captions::Caption::plain(emath::vec2(0., 150.), "Benzoic acid".into()));
        let b = write(&d, true);
        assert_eq!(u32_at(&b, 0), EMR_HEADER);
        assert_eq!(u32_at(&b, 4), 108);
        assert_eq!(&b[40..44], b" EMF");
        assert_eq!(u32_at(&b, 48) as usize, b.len());
        // Walk the records: sizes are multiples of 4 and add up; EOF is last.
        let (mut at, mut n, mut types) = (0, 0, vec![]);
        while at < b.len() {
            let (ty, size) = (u32_at(&b, at), u32_at(&b, at + 4) as usize);
            assert!(size >= 8 && size.is_multiple_of(4));
            types.push(ty);
            at += size;
            n += 1;
        }
        assert_eq!(at, b.len());
        assert_eq!(n, u32_at(&b, 52));
        assert_eq!(*types.last().unwrap(), EMR_EOF);
        for ty in [EMR_POLYLINE, EMR_EXTTEXTOUTW, EMR_EXTCREATEPEN] {
            assert!(types.contains(&ty), "{ty}");
        }
        // Frame size follows the printed size (0.01 mm units).
        let (_, size) = prims(&d, true);
        let frame_w = u32_at(&b, 32) as f32;
        assert!((frame_w - size.x * UNITS_PER_PT).abs() < 2.);
    }

    #[cfg(windows)]
    #[test]
    fn windows_accepts_the_metafile() {
        use windows_sys::Win32::Graphics::Gdi::{DeleteEnhMetaFile, GetEnhMetaFileHeader, SetEnhMetaFileBits, ENHMETAHEADER};
        let d = Doc::from_smiles("CCO").unwrap();
        let b = write(&d, false);
        // SAFETY: `b` outlives the call; the handle is released below.
        let h = unsafe { SetEnhMetaFileBits(b.len() as u32, b.as_ptr()) };
        assert!(!h.is_null());
        let mut hdr: ENHMETAHEADER = unsafe { std::mem::zeroed() };
        // SAFETY: valid handle and buffer of the header size.
        let n = unsafe { GetEnhMetaFileHeader(h, std::mem::size_of::<ENHMETAHEADER>() as u32, &mut hdr) };
        assert!(n > 0);
        assert_eq!(hdr.nBytes as usize, b.len());
        // SAFETY: created by SetEnhMetaFileBits.
        unsafe { DeleteEnhMetaFile(h) };
    }
}
