//! Office round trip (R4-8): the drawing's binary CDX travels inside the
//! metafile pictures Bondpaper writes, so a picture pasted into Word or
//! PowerPoint and copied back (or saved to a file and opened) restores the
//! editable structure instead of a dead picture.
//!
//! - EMF: one `EMR_GDICOMMENT` record right after the header. Its data is the
//!   private identifier `BPCD` followed by the CDX bytes.
//! - WMF: `META_ESCAPE` / `MFCOMMENT` records. Escapes carry at most 64 KB, so
//!   the CDX is split into numbered chunks (`BPCD`, chunk index, chunk count,
//!   total length, bytes).
//!
//! Reading also accepts a comment that simply contains raw CDX (`VjCD0100`)
//! or CDXML text, as other programs write them.
use crate::{captions::Caption, files::Result, model::Doc};

/// Private comment identifier ("Bondpaper CDX").
pub const TAG: &[u8; 4] = b"BPCD";
/// Note inserted for a metafile without a structure.
pub const NO_STRUCTURE: &str = "Picture has no structure";

const EMR_GDICOMMENT: u32 = 70;
const WMF_PLACEABLE_KEY: u32 = 0x9AC6_CDD7;
const META_ESCAPE: u16 = 0x0626;
const MFCOMMENT: u16 = 15;
/// Payload bytes per WMF comment chunk (the escape byte count is 16-bit).
const WMF_CHUNK: usize = 32_000;

fn u32_at(b: &[u8], i: usize) -> Option<u32> {
    Some(u32::from_le_bytes(b.get(i..i + 4)?.try_into().ok()?))
}
fn u16_at(b: &[u8], i: usize) -> Option<u16> {
    Some(u16::from_le_bytes(b.get(i..i + 2)?.try_into().ok()?))
}

/// True for the bytes of an Enhanced Metafile.
pub fn is_emf(b: &[u8]) -> bool {
    u32_at(b, 0) == Some(1) && b.get(40..44) == Some(b" EMF")
}
/// True for a Windows Metafile, with or without the placeable header.
pub fn is_wmf(b: &[u8]) -> bool {
    u32_at(b, 0) == Some(WMF_PLACEABLE_KEY)
        || (matches!(u16_at(b, 0), Some(1 | 2)) && u16_at(b, 2) == Some(9) && matches!(u16_at(b, 4), Some(0x0100 | 0x0300)))
}

/// The EMF `emf` with `cdx` stored in a comment record after the header.
/// The header's byte and record counts are updated.
pub fn embed_emf(emf: &[u8], cdx: &[u8]) -> Vec<u8> {
    let Some(header) = u32_at(emf, 4).map(|n| n as usize).filter(|&n| n >= 88 && n <= emf.len()) else {
        return emf.to_vec();
    };
    if !is_emf(emf) {
        return emf.to_vec();
    }
    let mut data = TAG.to_vec();
    data.extend_from_slice(cdx);
    let padded = data.len().div_ceil(4) * 4;
    let mut rec = vec![];
    rec.extend(EMR_GDICOMMENT.to_le_bytes());
    rec.extend((12 + padded as u32).to_le_bytes());
    rec.extend((data.len() as u32).to_le_bytes());
    rec.extend(&data);
    rec.resize(12 + padded, 0);
    let mut out = Vec::with_capacity(emf.len() + rec.len());
    out.extend_from_slice(&emf[..header]);
    out.extend(rec);
    out.extend_from_slice(&emf[header..]);
    let bytes = out.len() as u32;
    out[48..52].copy_from_slice(&bytes.to_le_bytes());
    let records = u32_at(&out, 52).unwrap_or(0) + 1;
    out[52..56].copy_from_slice(&records.to_le_bytes());
    out
}

/// META_ESCAPE/MFCOMMENT records carrying `cdx` in chunks.
pub fn wmf_comments(cdx: &[u8]) -> Vec<Vec<u8>> {
    let chunks: Vec<&[u8]> = if cdx.is_empty() { vec![] } else { cdx.chunks(WMF_CHUNK).collect() };
    let count = chunks.len() as u16;
    chunks
        .iter()
        .enumerate()
        .map(|(i, part)| {
            let mut data = TAG.to_vec();
            data.extend((i as u16).to_le_bytes());
            data.extend(count.to_le_bytes());
            data.extend((cdx.len() as u32).to_le_bytes());
            data.extend_from_slice(part);
            let n = data.len();
            data.resize(n.div_ceil(2) * 2, 0);
            let mut rec = vec![];
            let words = 3 + 2 + data.len() / 2;
            rec.extend((words as u32).to_le_bytes());
            rec.extend(META_ESCAPE.to_le_bytes());
            rec.extend(MFCOMMENT.to_le_bytes());
            rec.extend((n as u16).to_le_bytes());
            rec.extend(data);
            rec
        })
        .collect()
}

/// What a metafile comment carried.
#[derive(Debug, PartialEq)]
pub enum Embedded {
    Cdx(Vec<u8>),
    Cdxml(String),
}

/// A structure in comment data: our tag, raw CDX or CDXML text.
fn from_comment(data: &[u8]) -> Option<Embedded> {
    if let Some(rest) = data.strip_prefix(TAG) {
        if rest.starts_with(b"VjCD") {
            return Some(Embedded::Cdx(rest.to_vec()));
        }
    }
    if let Some(at) = data.windows(8).position(|w| w == b"VjCD0100") {
        return Some(Embedded::Cdx(data[at..].to_vec()));
    }
    let at = data.windows(6).position(|w| w == b"<CDXML")?;
    let start = data[..at].windows(5).rposition(|w| w == b"<?xml").unwrap_or(at);
    let text = String::from_utf8_lossy(&data[start..]);
    let end = text.find("</CDXML>")? + "</CDXML>".len();
    Some(Embedded::Cdxml(text[..end].to_string()))
}

/// The structure stored in an EMF, if any.
pub fn extract_emf(b: &[u8]) -> Option<Embedded> {
    if !is_emf(b) {
        return None;
    }
    let mut at = 0;
    while at + 8 <= b.len() {
        let ty = u32_at(b, at)?;
        let size = u32_at(b, at + 4)? as usize;
        if size < 8 || at + size > b.len() {
            return None;
        }
        if ty == EMR_GDICOMMENT && size >= 12 {
            let n = (u32_at(b, at + 8)? as usize).min(size - 12);
            if let Some(e) = from_comment(&b[at + 12..at + 12 + n]) {
                return Some(e);
            }
        }
        if ty == 14 {
            break;
        }
        at += size
    }
    None
}

/// The structure stored in a WMF, if any (chunks are joined in order).
pub fn extract_wmf(b: &[u8]) -> Option<Embedded> {
    let mut at = if u32_at(b, 0) == Some(WMF_PLACEABLE_KEY) { 22 } else { 0 };
    // META_HEADER: header size in words at +2.
    at += 2 * u16_at(b, at + 2)? as usize;
    let mut chunks: Vec<(u16, Vec<u8>)> = vec![];
    let mut total = None;
    while at + 6 <= b.len() {
        let words = u32_at(b, at)? as usize;
        let func = u16_at(b, at + 4)?;
        if words < 3 || at + 2 * words > b.len() {
            break;
        }
        if func == 0 {
            break;
        }
        if func == META_ESCAPE && words >= 5 && u16_at(b, at + 6)? == MFCOMMENT {
            let n = (u16_at(b, at + 8)? as usize).min(2 * words - 10);
            let data = &b[at + 10..at + 10 + n];
            if data.len() >= 12 && data.starts_with(TAG) {
                let index = u16_at(data, 4)?;
                total = Some((u16_at(data, 6)?, u32_at(data, 8)? as usize));
                chunks.push((index, data[12..].to_vec()));
            } else if let Some(e) = from_comment(data) {
                return Some(e);
            }
        }
        at += 2 * words
    }
    let (count, len) = total?;
    chunks.sort_by_key(|c| c.0);
    chunks.dedup_by_key(|c| c.0);
    if chunks.len() != count as usize {
        return None;
    }
    let cdx: Vec<u8> = chunks.into_iter().flat_map(|c| c.1).collect();
    (cdx.len() == len && cdx.starts_with(b"VjCD")).then_some(Embedded::Cdx(cdx))
}

/// The structure stored in a metafile (EMF or WMF), if any.
pub fn extract(b: &[u8]) -> Option<Embedded> {
    if is_emf(b) {
        extract_emf(b)
    } else if is_wmf(b) {
        extract_wmf(b)
    } else {
        None
    }
}

/// The drawing a metafile restores: its embedded structure, or a document
/// holding only the note "Picture has no structure".
pub fn read_metafile(b: &[u8]) -> Result<Doc> {
    if !is_emf(b) && !is_wmf(b) {
        return Err("Not a Windows metafile".into());
    }
    match extract(b) {
        Some(Embedded::Cdx(cdx)) => Doc::from_cdx(&cdx),
        Some(Embedded::Cdxml(text)) => Doc::parse(&text, "cdxml"),
        None => Ok(no_structure()),
    }
}
/// A document with the "Picture has no structure" note.
pub fn no_structure() -> Doc {
    let mut d = Doc::default();
    d.notes.push(Caption::plain(emath::Vec2::ZERO, NO_STRUCTURE.into()));
    d
}

impl Doc {
    /// The clipboard EMF picture with the drawing's CDX embedded.
    pub fn emf_with_structure(&self, colored: bool, cdx: Option<&[u8]>) -> Result<Vec<u8>> {
        let emf = self.emf(colored)?;
        Ok(match cdx {
            Some(c) => embed_emf(&emf, c),
            None => emf,
        })
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn records(b: &[u8]) -> Vec<u32> {
        let mut out = vec![];
        let mut at = 0;
        while at + 8 <= b.len() {
            let size = u32_at(b, at + 4).unwrap() as usize;
            assert!(size >= 8 && size.is_multiple_of(4) && at + size <= b.len());
            out.push(u32_at(b, at).unwrap());
            at += size
        }
        assert_eq!(at, b.len());
        out
    }

    #[test]
    fn emf_comment_round_trips_and_header_is_patched() {
        let d = Doc::from_smiles("c1ccccc1").unwrap();
        let cdx = d.to_cdx().unwrap();
        for emf in [d.emf(false).unwrap(), crate::emf::write(&d, false)] {
            let with = embed_emf(&emf, &cdx);
            let types = records(&with);
            assert_eq!(types[0], 1);
            assert_eq!(types[1], EMR_GDICOMMENT);
            assert_eq!(*types.last().unwrap(), 14);
            assert_eq!(u32_at(&with, 48).unwrap() as usize, with.len());
            assert_eq!(u32_at(&with, 52).unwrap() as usize, types.len());
            assert_eq!(extract(&with), Some(Embedded::Cdx(cdx.clone())));
            assert_eq!(extract(&emf), None);
            assert_eq!(read_metafile(&with).unwrap().atoms.len(), 6);
            let plain = read_metafile(&emf).unwrap();
            assert!(plain.atoms.is_empty());
            assert_eq!(plain.notes[0].1, NO_STRUCTURE);
        }
        assert!(read_metafile(b"not a picture at all, really").is_err());
    }

    #[test]
    fn foreign_comments_with_cdx_or_cdxml_are_read() {
        let d = Doc::from_smiles("CCO").unwrap();
        let mut data = b"XXXXsome header ".to_vec();
        data.extend(d.to_cdx().unwrap());
        assert!(matches!(from_comment(&data), Some(Embedded::Cdx(c)) if c.starts_with(b"VjCD0100")));
        let xml = format!("junk{}trailing", d.cdxml());
        match from_comment(xml.as_bytes()) {
            Some(Embedded::Cdxml(t)) => assert_eq!(Doc::parse(&t, "cdxml").unwrap().atoms.len(), 3),
            other => panic!("{other:?}"),
        }
        assert_eq!(from_comment(b"nothing here"), None);
    }

    #[test]
    fn wmf_chunks_reassemble_large_payloads() {
        // A long chain gives a CDX larger than one escape record.
        let cdx: Vec<u8> = b"VjCD0100".iter().copied().chain((0..70_000).map(|i| (i % 251) as u8)).collect();
        let recs = wmf_comments(&cdx);
        assert_eq!(recs.len(), 3);
        let mut wmf = vec![1, 0, 9, 0, 0, 3];
        wmf.extend([0u8; 12]);
        for r in &recs {
            assert_eq!(r.len(), 2 * u32_at(r, 0).unwrap() as usize);
            wmf.extend(r);
        }
        wmf.extend([3, 0, 0, 0, 0, 0]);
        assert!(is_wmf(&wmf));
        assert_eq!(extract(&wmf), Some(Embedded::Cdx(cdx.clone())));
        // A missing chunk gives no structure rather than a broken one.
        let mut broken = vec![1, 0, 9, 0, 0, 3];
        broken.extend([0u8; 12]);
        broken.extend(&recs[0]);
        broken.extend([3, 0, 0, 0, 0, 0]);
        assert_eq!(extract(&broken), None);
    }

    #[cfg(windows)]
    #[test]
    fn windows_accepts_the_metafile_with_its_comment() {
        use windows_sys::Win32::Graphics::Gdi::{DeleteEnhMetaFile, GetEnhMetaFileBits, SetEnhMetaFileBits};
        let d = Doc::from_smiles("c1ccccc1O").unwrap();
        let with = d.emf_with_structure(true, Some(&d.to_cdx().unwrap())).unwrap();
        // SAFETY: GDI copies the bytes; the handle is released below.
        let h = unsafe { SetEnhMetaFileBits(with.len() as u32, with.as_ptr()) };
        assert!(!h.is_null());
        // GDI hands the comment back unchanged (as the clipboard does).
        // SAFETY: valid handle; first call asks for the size.
        let n = unsafe { GetEnhMetaFileBits(h, 0, std::ptr::null_mut()) } as usize;
        let mut back = vec![0u8; n];
        // SAFETY: `back` holds `n` bytes.
        unsafe { GetEnhMetaFileBits(h, n as u32, back.as_mut_ptr()) };
        // SAFETY: created above.
        unsafe { DeleteEnhMetaFile(h) };
        assert_eq!(read_metafile(&back).unwrap().summary(), d.summary());
    }
}
