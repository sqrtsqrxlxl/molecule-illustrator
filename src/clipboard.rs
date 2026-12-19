//! System clipboard. Copy publishes binary CDX under "ChemDraw Interchange
//! Format" (as ChemDraw does), an MDL molfile ("MDLCT"), an Enhanced
//! Metafile picture (Office pastes this vector picture), a metafile
//! picture and a bitmap/PNG, in that order (R16-2: ChemDraw's order, with
//! no plain text; the CDXML goes on as Unicode text, last, only with the
//! preference "Copy CDXML as text"); Paste reads CDX, CDXML, MOL, RXN, CML or SMILES
//! from the OS clipboard, falls back to plain text as a caption, and to the
//! internal buffer when the clipboard holds nothing usable. Pasting a
//! CDX/CDXML drawing into an empty document asks whether to adopt its
//! drawing settings (ChemDraw's "Change Settings").
use crate::{captions::Caption, editor::Editor, files::Result, model::Doc};
use std::sync::Mutex;

/// Windows clipboard format names.
pub const CDX_FORMAT: &str = "ChemDraw Interchange Format";
pub const MOL_FORMAT: &str = "MDLCT";
pub const PNG_FORMAT: &str = "PNG";
pub const TEXT_FORMAT: &str = "CF_UNICODETEXT";
pub const EMF_FORMAT: &str = "CF_ENHMETAFILE";
/// The Windows metafile picture made from the EMF (R16-2).
pub const MFPICT_FORMAT: &str = "CF_METAFILEPICT";
pub const DIB_FORMAT: &str = "CF_DIB";

/// What Copy puts on the clipboard.
pub struct Payload {
    pub cdxml: String,
    /// Binary CDX of the same drawing.
    pub cdx: Option<Vec<u8>>,
    pub mol: Option<String>,
    /// Width, height and straight RGBA pixels.
    pub image: Option<(u32, u32, Vec<u8>)>,
    /// Enhanced Metafile picture.
    pub emf: Option<Vec<u8>>,
    /// The CDXML also goes on the clipboard as plain text (the preference
    /// "Copy CDXML as text"; off by default, R16-2).
    pub text: bool,
}

/// Builds the clipboard formats for `d`. CDXML always succeeds; MOL is
/// included when the drawing is a plain structure or reaction.
pub fn payload(d: &Doc, colored: bool, image: bool) -> Payload {
    let mol = if d.arrows.is_empty() {
        d.to_mol().ok()
    } else {
        d.to_rxn().ok()
    };
    let cdxml = d.cdxml();
    let cdx = crate::cdx::from_cdxml(&cdxml).ok();
    // The metafile carries the CDX so Office pictures paste back (R4-8).
    let (picture, emf) = if image {
        (
            d.raster(colored, 2, true)
                .ok()
                .map(|p| (p.width(), p.height(), p.data().to_vec())),
            d.emf_with_structure(colored, cdx.as_deref()).ok(),
        )
    } else {
        (None, None)
    };
    Payload {
        cdx,
        cdxml,
        mol,
        image: picture,
        emf,
        text: crate::prefs::lookup(|p| p.copy_cdxml_text),
    }
}

/// Clipboard formats a copy of `p` publishes, in the order they are set:
/// ChemDraw's order (CDX, MDLCT, EMF, metafile picture), then the bitmaps,
/// and the CDXML text last and only when asked for (R16-2), so Office's
/// plain Paste takes the drawing, never a text box of XML.
pub fn formats(p: &Payload) -> Vec<&'static str> {
    let mut out = vec![];
    if p.cdx.is_some() {
        out.push(CDX_FORMAT)
    }
    if p.mol.is_some() {
        out.push(MOL_FORMAT)
    }
    if p.emf.is_some() {
        out.extend([EMF_FORMAT, MFPICT_FORMAT])
    }
    if p.image.is_some() {
        out.extend([DIB_FORMAT, PNG_FORMAT])
    }
    if p.text {
        out.push(TEXT_FORMAT)
    }
    out
}

/// "CDXML, CDX, molfile, metafile, picture" for the status bar.
pub fn describe(p: &Payload) -> String {
    let mut out: Vec<&str> = vec![];
    for f in formats(p) {
        let name = match f {
            TEXT_FORMAT => "CDXML",
            CDX_FORMAT => "CDX",
            MOL_FORMAT => "molfile",
            EMF_FORMAT | MFPICT_FORMAT => "metafile",
            DIB_FORMAT | PNG_FORMAT => "picture",
            _ => continue,
        };
        if !out.contains(&name) {
            out.push(name)
        }
    }
    out.join(", ")
}

/// MDLCT clipboard encoding: each line prefixed by its length byte.
pub fn mdlct(mol: &str) -> Vec<u8> {
    let mut out = vec![];
    for line in mol.lines() {
        let b = &line.as_bytes()[..line.len().min(255)];
        out.push(b.len() as u8);
        out.extend_from_slice(b)
    }
    out
}
pub fn from_mdlct(data: &[u8]) -> Option<String> {
    let mut out = String::new();
    let mut rest = data;
    while let Some((&n, tail)) = rest.split_first() {
        let line = tail.get(..n as usize)?;
        out += std::str::from_utf8(line).ok()?;
        out.push('\n');
        rest = &tail[n as usize..];
    }
    out.contains("M  END").then_some(out)
}

/// A 32-bit bottom-up device-independent bitmap (CF_DIB) from RGBA pixels.
pub fn dib(w: u32, h: u32, rgba: &[u8]) -> Vec<u8> {
    let mut out = Vec::with_capacity(40 + rgba.len());
    for v in [40u32, w] {
        out.extend(v.to_le_bytes())
    }
    out.extend((h as i32).to_le_bytes());
    out.extend(1u16.to_le_bytes());
    out.extend(32u16.to_le_bytes());
    out.extend(0u32.to_le_bytes()); // BI_RGB
    out.extend((w * h * 4).to_le_bytes());
    out.extend([0u8; 16]);
    for row in (0..h as usize).rev() {
        for px in rgba[row * w as usize * 4..(row + 1) * w as usize * 4].chunks_exact(4) {
            out.extend([px[2], px[1], px[0], px[3]])
        }
    }
    out
}

/// Content read from the OS clipboard.
#[derive(Clone, Debug, PartialEq)]
pub enum Incoming {
    Cdx(Vec<u8>),
    Text(String),
    /// An EMF or WMF picture; restores the structure embedded in it (R4-8).
    Metafile(Vec<u8>),
}

/// What pasted clipboard text turns into.
#[derive(Debug)]
pub enum Decoded {
    Drawing(Box<Doc>),
    /// Plain text that is not a structure becomes a caption.
    Caption(String),
}

/// Recognizes CDXML, MOL/SDF/RXN (V2000 and V3000), CML and SMILES text.
pub fn decode_text(text: &str) -> Result<Decoded> {
    let t = text.trim_start_matches('\u{feff}').trim();
    if t.is_empty() {
        return Err("The clipboard is empty".into());
    }
    let ext = if t.contains("<CDXML") {
        Some("cdxml")
    } else if t.contains("<cml") || t.contains("<molecule") {
        Some("cml")
    } else if t.starts_with("$RDFILE") {
        Some("rdf")
    } else if t.starts_with("$RXN") {
        Some("rxn")
    } else if t.contains("M  END") && t.contains("$$$$") {
        Some("sdf")
    } else if t.contains("M  END") || t.contains("V2000") || t.contains("V3000") {
        Some("mol")
    } else {
        None
    };
    if let Some(ext) = ext {
        // Molfiles keep their three header lines, which may be blank.
        let body = if ext == "mol" || ext == "sdf" {
            text.trim_start_matches('\u{feff}').trim_end()
        } else {
            t
        };
        return Doc::parse(body, ext).map(|d| Decoded::Drawing(Box::new(d)));
    }
    let single = !t.contains(char::is_whitespace);
    if single {
        if let Ok(d) = Doc::from_smiles(t) {
            return Ok(Decoded::Drawing(Box::new(d)));
        }
    }
    if let Some(smiles) = crate::names::lookup(t) {
        if let Ok(d) = Doc::from_smiles(smiles) {
            return Ok(Decoded::Drawing(Box::new(d)));
        }
    }
    if t.chars().count() > crate::captions::LIMIT {
        return Err("Clipboard text is too long".into());
    }
    Ok(Decoded::Caption(t.replace("\r\n", "\n")))
}

pub fn decode(incoming: &Incoming) -> Result<Decoded> {
    match incoming {
        Incoming::Cdx(bytes) => Doc::from_cdx(bytes).map(|d| Decoded::Drawing(Box::new(d))),
        Incoming::Text(t) => decode_text(t),
        Incoming::Metafile(b) => crate::emf::embed::read_metafile(b).map(|d| Decoded::Drawing(Box::new(d))),
    }
}

/// The last drawing this process copied, with the CDXML and CDX that identify it.
struct Last {
    seq: u64,
    text: String,
    cdx: Option<Vec<u8>>,
    doc: Doc,
}
static LAST: Mutex<Option<Last>> = Mutex::new(None);

fn remember(p: &Payload, d: &Doc) -> u64 {
    let mut last = LAST.lock().unwrap_or_else(|e| e.into_inner());
    let seq = last.as_ref().map_or(1, |l| l.seq + 1);
    *last = Some(Last {
        seq,
        text: p.cdxml.clone(),
        cdx: p.cdx.clone(),
        doc: d.clone(),
    });
    seq
}
/// The copied drawing when `incoming` is what this process put on the clipboard.
fn ours(incoming: &Incoming) -> Option<(u64, Doc)> {
    let last = LAST.lock().unwrap_or_else(|e| e.into_inner());
    let l = last.as_ref()?;
    match incoming {
        Incoming::Text(t) if t.trim() == l.text.trim() => Some((l.seq, l.doc.clone())),
        Incoming::Cdx(b) if l.cdx.as_ref() == Some(b) => Some((l.seq, l.doc.clone())),
        Incoming::Metafile(b) => match crate::emf::embed::extract(b) {
            Some(crate::emf::embed::Embedded::Cdx(c)) if l.cdx.as_ref() == Some(&c) => Some((l.seq, l.doc.clone())),
            _ => None,
        },
        _ => None,
    }
}

/// The last system copy included an embedded object (R7-5).
static EMBEDDED: std::sync::atomic::AtomicBool = std::sync::atomic::AtomicBool::new(false);

/// The desktop clipboard is used outside unit tests (and in tests that opt in).
fn system() -> bool {
    !cfg!(test) || std::env::var_os("BONDPAPER_TEST_CLIPBOARD").is_some()
}
fn write_os(p: &Payload) -> Result<()> {
    if system() {
        write_system(p)
    } else {
        Ok(())
    }
}
fn read_os() -> Option<Incoming> {
    if system() {
        read_system()
    } else {
        None
    }
}

#[cfg(windows)]
fn write_system(p: &Payload) -> Result<()> {
    // R7-5: while Bondpaper Drawing is registered, the copy is an OLE data
    // object whose first formats are an embedded object, so Office pastes
    // something it can open in Bondpaper; Paste Special offers the rest.
    EMBEDDED.store(false, std::sync::atomic::Ordering::Relaxed);
    if p.cdx.is_some() && p.emf.is_some() && crate::ole_reg::offer_embed() && crate::ole_com::write_clipboard(p).is_ok() {
        EMBEDDED.store(true, std::sync::atomic::Ordering::Relaxed);
        return Ok(());
    }
    use clipboard_win::{options::NoClear, raw, register_format, Clipboard};
    let _open = Clipboard::new_attempts(10).map_err(|e| format!("Clipboard: {e}"))?;
    raw::empty().map_err(|e| format!("Clipboard: {e}"))?;
    // R16-2: the order of `formats`; Windows adds the metafile picture
    // from the EMF itself.
    if let (Some(cdx), Some(f)) = (&p.cdx, register_format(CDX_FORMAT)) {
        let _ = raw::set_without_clear(f.get(), cdx);
    }
    if let (Some(mol), Some(f)) = (&p.mol, register_format(MOL_FORMAT)) {
        let _ = raw::set_without_clear(f.get(), &mdlct(mol));
    }
    if let Some(emf) = &p.emf {
        if let Ok(m) = raw::EnhMetafileInput::new(emf) {
            let _ = raw::set_enh_metafile_with(m, NoClear);
        }
    }
    if let Some((w, h, rgba)) = &p.image {
        const CF_DIB: u32 = 8;
        let _ = raw::set_without_clear(CF_DIB, &dib(*w, *h, rgba));
        if let (Some(pm), Some(f)) = (png(*w, *h, rgba), register_format(PNG_FORMAT)) {
            let _ = raw::set_without_clear(f.get(), &pm);
        }
    }
    if p.text {
        raw::set_string_with(&p.cdxml, NoClear).map_err(|e| format!("Clipboard: {e}"))?;
    }
    Ok(())
}
/// PNG bytes of straight RGBA pixels (the clipboard "PNG" format).
#[cfg(windows)]
pub fn png(w: u32, h: u32, rgba: &[u8]) -> Option<Vec<u8>> {
    resvg::tiny_skia::IntSize::from_wh(w, h)
        .and_then(|s| resvg::tiny_skia::Pixmap::from_vec(premultiply(rgba), s))
        .and_then(|p| p.encode_png().ok())
}
#[cfg(windows)]
fn premultiply(rgba: &[u8]) -> Vec<u8> {
    rgba.chunks_exact(4)
        .flat_map(|p| {
            let a = p[3] as u16;
            [
                (p[0] as u16 * a / 255) as u8,
                (p[1] as u16 * a / 255) as u8,
                (p[2] as u16 * a / 255) as u8,
                p[3],
            ]
        })
        .collect()
}
#[cfg(not(windows))]
fn write_system(p: &Payload) -> Result<()> {
    arboard::Clipboard::new()
        .and_then(|mut c| c.set_text(p.cdxml.clone()))
        .map_err(|e| format!("Clipboard: {e}"))
}

#[cfg(windows)]
fn read_system() -> Option<Incoming> {
    use clipboard_win::{raw, register_format, Clipboard};
    let _open = Clipboard::new_attempts(10).ok()?;
    if let Some(f) = register_format(CDX_FORMAT).filter(|f| raw::is_format_avail(f.get())) {
        let mut v = vec![];
        if raw::get_vec(f.get(), &mut v).is_ok() && !v.is_empty() {
            if v.starts_with(b"VjCD") {
                return Some(Incoming::Cdx(v));
            }
            while v.last() == Some(&0) {
                v.pop();
            }
            if let Ok(s) = String::from_utf8(v) {
                return Some(Incoming::Text(s));
            }
        }
    }
    // A metafile with an embedded structure (an Office picture) comes before text.
    let metafile = read_metafile();
    if metafile.as_ref().is_some_and(|b| crate::emf::embed::extract(b).is_some()) {
        return metafile.map(Incoming::Metafile);
    }
    if raw::is_format_avail(13) {
        let mut v = vec![];
        if raw::get_string(&mut v).is_ok() {
            if let Ok(s) = String::from_utf8(v) {
                if !s.trim().is_empty() {
                    return Some(Incoming::Text(s));
                }
            }
        }
    }
    if let Some(f) = register_format(MOL_FORMAT).filter(|f| raw::is_format_avail(f.get())) {
        let mut v = vec![];
        if raw::get_vec(f.get(), &mut v).is_ok() {
            return from_mdlct(&v).map(Incoming::Text);
        }
    }
    metafile.map(Incoming::Metafile)
}
/// The CF_ENHMETAFILE picture's bytes (the clipboard must be open).
#[cfg(windows)]
fn read_metafile() -> Option<Vec<u8>> {
    use windows_sys::Win32::Graphics::Gdi::GetEnhMetaFileBits;
    const CF_ENHMETAFILE: u32 = 14;
    if !clipboard_win::raw::is_format_avail(CF_ENHMETAFILE) {
        return None;
    }
    let h = clipboard_win::raw::get_clipboard_data(CF_ENHMETAFILE).ok()?.as_ptr();
    // SAFETY: `h` is the clipboard's HENHMETAFILE, valid while the clipboard
    // is open; the first call returns the size, the second fills `out`.
    let n = unsafe { GetEnhMetaFileBits(h, 0, std::ptr::null_mut()) } as usize;
    if n == 0 || n > 256 << 20 {
        return None;
    }
    let mut out = vec![0u8; n];
    // SAFETY: `out` holds `n` bytes.
    let got = unsafe { GetEnhMetaFileBits(h, n as u32, out.as_mut_ptr()) } as usize;
    (got == n).then_some(out)
}
#[cfg(not(windows))]
fn read_system() -> Option<Incoming> {
    arboard::Clipboard::new()
        .and_then(|mut c| c.get_text())
        .ok()
        .filter(|t| !t.trim().is_empty())
        .map(Incoming::Text)
}

impl Editor {
    /// Copy (Ctrl+C): the selection, or the whole drawing, goes to the
    /// internal buffer and to the system clipboard.
    pub fn copy_to_system(&mut self) {
        self.copy();
        let p = payload(&self.clip, self.colors, true);
        self.clip_seq = remember(&p, &self.clip);
        match write_os(&p) {
            Ok(()) => {
                let embedded = EMBEDDED.load(std::sync::atomic::Ordering::Relaxed) && system();
                self.status = format!("Copied ({}{})", describe(&p), if embedded { ", embedded object" } else { "" });
                // R9-4: the one-time Register for Office notice.
                crate::office_notice::copied(embedded);
            }
            Err(e) => self.status = format!("Copied inside Bondpaper only · {e}"),
        }
    }
    /// Paste (Ctrl+V) from the system clipboard.
    pub fn paste_from_system(&mut self) {
        let incoming = read_os();
        if let Err(e) = self.paste_incoming(incoming) {
            self.error = Some(e)
        }
    }
    /// Pastes clipboard content; `None` (or content copied by this process)
    /// uses the internal buffer.
    pub fn paste_incoming(&mut self, incoming: Option<Incoming>) -> Result<()> {
        let empty = |d: &Doc| {
            d.atoms.is_empty() && d.notes.is_empty() && d.figures.is_empty() && d.arrows.is_empty()
        };
        let Some(incoming) = incoming else {
            if empty(&self.clip) {
                return Err("Nothing to paste".into());
            }
            self.paste();
            return Ok(());
        };
        if let Some((seq, doc)) = ours(&incoming) {
            if self.clip_seq != seq {
                self.clip = doc;
                self.clip_seq = seq
            }
            // Colours join this document's palette (R4-8).
            let palette = crate::colormerge::merge(&self.doc, &mut self.clip);
            self.paste();
            self.doc.palette = palette;
            return Ok(());
        }
        crate::monomer_libs::take_notes();
        match decode(&incoming) {
            Ok(Decoded::Drawing(d)) => {
                let chemdraw = match &incoming {
                    Incoming::Cdx(_) => true,
                    Incoming::Text(t) => t.contains("<CDXML"),
                    Incoming::Metafile(_) => !d.atoms.is_empty(),
                };
                if chemdraw && crate::paste_settings::should_ask(&self.doc, &d) {
                    self.paste_settings = Some(d);
                    self.status = "Pasted drawing uses other settings".into();
                    return Ok(());
                }
                let picture_only = matches!(incoming, Incoming::Metafile(_)) && d.atoms.is_empty();
                self.insert_external(*d);
                self.status = if picture_only {
                    "The pasted picture has no structure".into()
                } else {
                    // With the notes of the document monomers it carries.
                    crate::monomer_libs::with_notes(crate::cdxml_compat::paste_status(&incoming))
                };
                Ok(())
            }
            Ok(Decoded::Caption(text)) => {
                let mut d = Doc::default();
                d.notes.push(Caption::plain(emath::Vec2::ZERO, text));
                if !d.notes[0].valid() {
                    return Err("Clipboard text cannot be pasted".into());
                }
                self.insert_doc(d);
                self.status = "Pasted text as a caption".into();
                Ok(())
            }
            Err(_) if !empty(&self.clip) => {
                self.paste();
                Ok(())
            }
            Err(e) => Err(format!("Paste: {e}")),
        }
    }
    /// Inserts a drawing from outside the document, autoscaled so its median
    /// bond length matches this document's bond length.
    pub fn insert_external(&mut self, mut d: Doc) {
        crate::exchange::autoscale(&mut d, self.doc.bond_length());
        self.insert_doc(d)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn copied_text_is_cdxml_and_pastes_back() {
        let d = Doc::from_smiles("CC(=O)O").unwrap();
        let p = payload(&d, false, true);
        assert!(p.cdxml.starts_with("<?xml") && p.cdxml.contains("<CDXML"));
        let mol = p.mol.unwrap();
        assert_eq!(from_mdlct(&mdlct(&mol)).unwrap().trim_end(), mol.trim_end());
        let (w, h, rgba) = p.image.unwrap();
        let bmp = dib(w, h, &rgba);
        assert_eq!(bmp.len(), 40 + (w * h * 4) as usize);
        match decode_text(&p.cdxml).unwrap() {
            Decoded::Drawing(back) => assert_eq!(back.summary(), d.summary()),
            _ => panic!(),
        }
    }

    #[test]
    fn pasting_text_formats() {
        for (text, formula) in [
            ("c1ccccc1O", "C6H6O"),
            ("  CCO\r\n", "C2H6O"),
            ("benzene", "C6H6"),
        ] {
            match decode_text(text).unwrap() {
                Decoded::Drawing(d) => assert_eq!(d.summary().0, formula, "{text}"),
                _ => panic!("{text}"),
            }
        }
        let mol = Doc::from_smiles("CN").unwrap().to_mol().unwrap();
        assert!(matches!(decode_text(&mol).unwrap(), Decoded::Drawing(_)));
        let v3 = crate::v3000::write(&Doc::from_smiles("CN").unwrap()).unwrap();
        assert!(matches!(decode_text(&v3).unwrap(), Decoded::Drawing(_)));
        let rxn = Doc::from_smiles("CC>>C=C").unwrap().to_rxn().unwrap();
        match decode_text(&rxn).unwrap() {
            Decoded::Drawing(d) => assert_eq!(d.arrows.len(), 1),
            _ => panic!(),
        }
        assert!(matches!(
            decode_text("Hello world, 42 mg").unwrap(),
            Decoded::Caption(t) if t == "Hello world, 42 mg"
        ));
    }

    #[test]
    fn paste_inserts_scaled_structure_or_internal_copy() {
        let mut e = Editor::default();
        e.paste_incoming(Some(Incoming::Text("CCO".into())))
            .unwrap();
        assert_eq!(e.doc.summary().0, "C2H6O");
        assert_eq!(e.selection.atoms.len(), 3);
        // A CDXML with 14.4 pt bonds pasted into a 30 pt document.
        let mut e = Editor::default();
        crate::docstyle::apply_preset(&mut e.doc, crate::docstyle::preset("New Document").unwrap());
        let xml = r#"<CDXML BondLength="14.4"><page><fragment><n id="1" p="0 0"/><n id="2" p="14.4 0"/><n id="3" p="21.6 12.47"/><n id="4" p="36 12.47"/><b B="1" E="2"/><b B="2" E="3"/><b B="3" E="4"/></fragment></page></CDXML>"#;
        e.paste_incoming(Some(Incoming::Text(xml.into()))).unwrap();
        // Into an empty document ChemDraw asks first; "No" autoscales (WP-A).
        assert!(e.paste_settings.is_some());
        e.resolve_paste_settings(false);
        let pt = crate::exchange::median_bond(&e.doc).unwrap() * e.doc.style.scale;
        assert!((pt - 30.).abs() <= 0.1, "{pt}");
        // Text that is ours pastes the internal copy (keeps Bondpaper-only data).
        let mut e = Editor {
            doc: Doc::from_smiles("CCN").unwrap(),
            ..Default::default()
        };
        e.doc.atoms[0].map = 7;
        e.select_all();
        e.copy();
        let p = payload(&e.clip, false, false);
        e.clip_seq = remember(&p, &e.clip);
        e.paste_incoming(Some(Incoming::Text(p.cdxml.clone()))).unwrap();
        assert_eq!(e.doc.atoms.len(), 6);
        // So does our own binary CDX.
        e.paste_incoming(Some(Incoming::Cdx(p.cdx.unwrap()))).unwrap();
        e.history(true);
        assert_eq!(e.doc.atoms.len(), 6);
        assert_eq!(e.doc.atoms[3].map, 7);
        // Nothing usable on the clipboard: the internal buffer is used.
        e.paste_incoming(None).unwrap();
        assert_eq!(e.doc.atoms.len(), 9);
        let mut blank = Editor::default();
        assert!(blank.paste_incoming(None).is_err());
    }

    /// Writes to and reads from the real Windows clipboard.
    #[test]
    #[ignore = "uses the desktop clipboard; run with BONDPAPER_TEST_CLIPBOARD=1"]
    fn system_clipboard_round_trip() {
        assert!(system(), "set BONDPAPER_TEST_CLIPBOARD=1");
        let mut e = Editor {
            doc: Doc::from_smiles("CCO").unwrap(),
            ..Default::default()
        };
        e.copy_to_system();
        // R16-2: no CDXML text unless "Copy CDXML as text" is on.
        let text = arboard::Clipboard::new().unwrap().get_text();
        assert!(!matches!(text, Ok(t) if t.contains("<CDXML")));
        #[cfg(windows)]
        {
            use clipboard_win::{raw, Clipboard};
            let _open = Clipboard::new_attempts(10).unwrap();
            let names: Vec<String> = raw::EnumFormats::new()
                .map(|f| match f {
                    14 => EMF_FORMAT.to_string(),
                    f => raw::format_name_big(f).unwrap_or_default(),
                })
                .collect();
            for want in [CDX_FORMAT, MOL_FORMAT, EMF_FORMAT, PNG_FORMAT] {
                assert!(names.iter().any(|n| n == want), "{want} missing from {names:?}");
            }
        }
        let incoming = read_os().unwrap();
        assert!(matches!(incoming, Incoming::Cdx(_)));
        assert!(matches!(decode(&incoming).unwrap(), Decoded::Drawing(_)));
    }

    #[test]
    fn cdx_payload_decodes_to_the_same_drawing() {
        let mut d = Doc::from_smiles("CC(=O)O").unwrap();
        d.notes.push(Caption::plain(emath::vec2(0., 90.), "Acetic acid".into()));
        let (lo, hi) = d.bounds();
        d.arrows.push(crate::arrows::Shaft::new(
            emath::vec2(hi.x + 20., lo.y),
            emath::vec2(hi.x + 120., lo.y),
            crate::arrows::Kind::Forward,
        ));
        let p = payload(&d, false, true);
        let cdx = p.cdx.as_ref().unwrap();
        assert!(cdx.starts_with(b"VjCD0100"));
        let back = Doc::from_cdx(cdx).unwrap();
        assert_eq!(back.atoms.len(), d.atoms.len());
        assert_eq!(back.bonds, d.bonds);
        assert_eq!(back.summary(), d.summary());
        assert_eq!(back.notes.len(), 1);
        assert_eq!(back.notes[0].1, "Acetic acid");
        assert_eq!(back.arrows.len(), 1);
        assert_eq!(back.arrows[0].2, crate::arrows::Kind::Forward);
        assert!(p.emf.as_ref().is_some_and(|e| e.len() > 108));
        // R16-2: ChemDraw's order and no plain text by default.
        assert_eq!(
            formats(&p),
            [CDX_FORMAT, EMF_FORMAT, MFPICT_FORMAT, DIB_FORMAT, PNG_FORMAT]
        );
        let p = payload(&Doc::from_smiles("CCO").unwrap(), false, true);
        for f in [CDX_FORMAT, MOL_FORMAT, EMF_FORMAT, PNG_FORMAT] {
            assert!(formats(&p).contains(&f), "{f}")
        }
        // Binary CDX from another program pastes as a drawing.
        let mut e = Editor::default();
        e.doc.atoms.push(Doc::from_smiles("C").unwrap().atoms[0].clone());
        e.paste_incoming(Some(Incoming::Cdx(cdx.clone()))).unwrap();
        assert_eq!(e.doc.notes.len(), 1);
    }
}
