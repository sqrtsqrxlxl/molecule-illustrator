//! Editing drawings embedded in Office documents (R7-5).
//!
//! When COM starts Bondpaper with `-Embedding`, `ole_com` serves one
//! "Bondpaper Drawing" object from a thread of its own (an OLE local
//! server). This module is the bridge between that thread and the window:
//! the server sends [`ToUi`] messages (open this drawing, show, the
//! container closed it), the window hands back the edited drawing, and
//! File ▸ Update or closing the window asks the server to write the CDX and
//! the picture back into the container. It also holds the pieces that need
//! no Windows API: the object content (CDX + EMF), its size, and the Object
//! Descriptor clipboard record.
use crate::model::Doc;
use std::collections::VecDeque;
use std::sync::{Arc, Condvar, Mutex};
use std::time::Duration;

/// What the server asks of the window.
#[derive(Clone, Debug, PartialEq)]
pub enum ToUi {
    /// Edit this drawing (the object was created or loaded); `app` and
    /// `object` are the container's names for itself and its document.
    Open { doc: Box<Doc>, app: String, object: String },
    Show,
    Hide,
    /// The container closed the object (its last edits are saved).
    Closed,
    /// The container let go of the object; nothing is embedded any more.
    Released,
    /// The container renamed itself or its document after the drawing
    /// opened (R16-2, E5: the window title follows).
    Names { app: String, object: String },
}

/// What the window asks of the server thread.
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum ToCom {
    /// Write the newest drawing into the container now.
    Update,
    /// The user closed the drawing: update, then close the object.
    UserClosed,
}

#[derive(Default)]
pub struct Shared {
    pub to_ui: VecDeque<ToUi>,
    pub to_com: VecDeque<ToCom>,
    /// The newest drawing from the window not yet taken by the server.
    pub edits: Option<Doc>,
    pub ctx: Option<eframe::egui::Context>,
    /// Server thread id (Windows), for waking its message loop.
    pub thread: u32,
    pub running: bool,
    /// Requests the server finished (`UserClosed` waits on this).
    pub done: u64,
    pub asked: u64,
}

#[cfg(not(test))]
static SHARED: std::sync::LazyLock<Arc<(Mutex<Shared>, Condvar)>> = std::sync::LazyLock::new(Default::default);
#[cfg(test)]
thread_local! {
    // Each test thread has its own bridge.
    static SHARED: Arc<(Mutex<Shared>, Condvar)> = Default::default();
}
fn cell() -> Arc<(Mutex<Shared>, Condvar)> {
    #[cfg(not(test))]
    return SHARED.clone();
    #[cfg(test)]
    SHARED.with(|s| s.clone())
}
pub fn with<R>(f: impl FnOnce(&mut Shared) -> R) -> R {
    let c = cell();
    let mut g = c.0.lock().unwrap_or_else(|e| e.into_inner());
    f(&mut g)
}

/// True in a process started by COM to serve an embedded drawing.
pub fn serving() -> bool {
    with(|s| s.running)
}

/// Starts the server thread (`-Embedding`).
pub fn start(ctx: eframe::egui::Context) {
    with(|s| {
        s.ctx = Some(ctx);
        s.running = true
    });
    #[cfg(windows)]
    crate::ole_com::spawn_server();
}

/// Messages for the window (called once per frame).
pub fn poll() -> Vec<ToUi> {
    with(|s| s.to_ui.drain(..).collect())
}

/// Server side: queue a message for the window and wake it.
pub fn push_ui(m: ToUi) {
    let ctx = with(|s| {
        s.to_ui.push_back(m);
        s.ctx.clone()
    });
    if let Some(c) = ctx {
        c.request_repaint()
    }
}

/// The window's newest drawing, so a save the container starts on its own
/// gets it too.
pub fn send_edits(doc: Doc) {
    with(|s| s.edits = Some(doc))
}
pub fn take_edits() -> Option<Doc> {
    with(|s| s.edits.take())
}
pub fn has_edits() -> bool {
    with(|s| s.edits.is_some())
}
/// Server side: requests from the window.
pub fn take_requests() -> Vec<ToCom> {
    with(|s| s.to_com.drain(..).collect())
}
/// Server side: a request from `take_requests` is finished.
pub fn finished() {
    let c = cell();
    let mut g = c.0.lock().unwrap_or_else(|e| e.into_inner());
    g.done += 1;
    c.1.notify_all()
}

fn request(r: ToCom) -> u64 {
    let (thread, n) = with(|s| {
        s.to_com.push_back(r);
        s.asked += 1;
        (s.thread, s.asked)
    });
    #[cfg(windows)]
    crate::ole_com::wake(thread);
    #[cfg(not(windows))]
    let _ = thread;
    n
}

/// File ▸ Update: send `doc` to the container now.
pub fn update(doc: Doc) {
    send_edits(doc);
    request(ToCom::Update);
}

/// The user closed the embedded drawing: send it back and close the object.
/// With `wait`, blocks until the server finished (at most `timeout`), so the
/// process does not end in the middle of the container's save.
pub fn close(doc: Option<Doc>, wait: Option<Duration>) -> bool {
    if !serving() {
        return true;
    }
    if let Some(d) = doc {
        send_edits(d)
    }
    let n = request(ToCom::UserClosed);
    let Some(timeout) = wait else { return true };
    let c = cell();
    let g = c.0.lock().unwrap_or_else(|e| e.into_inner());
    let (g, _) = c
        .1
        .wait_timeout_while(g, timeout, |s| s.done < n && s.thread != 0)
        .unwrap_or_else(|e| e.into_inner());
    g.done >= n || g.thread == 0
}

/// Size of an EMF picture in hundredths of a millimetre (its frame).
pub fn emf_extent(emf: &[u8]) -> (i32, i32) {
    let at = |i: usize| {
        emf.get(i..i + 4)
            .map_or(0, |b| i32::from_le_bytes(b.try_into().unwrap()))
    };
    let (w, h) = (at(32) - at(24), at(36) - at(28));
    (w.max(1), h.max(1))
}

/// The drawing an embedded object holds: CDX in the container's storage
/// and an EMF picture (with the CDX in a comment, like copies) for the
/// container's cache.
#[derive(Clone, Debug)]
pub struct Content {
    pub doc: Doc,
    pub cdx: Vec<u8>,
    pub emf: Vec<u8>,
}
impl Content {
    pub fn new(doc: Doc) -> Self {
        let cdx = doc.to_cdx().unwrap_or_default();
        let emf = doc
            .emf_with_structure(true, (!cdx.is_empty()).then_some(&cdx[..]))
            .unwrap_or_else(|_| blank_emf());
        Self { doc, cdx, emf }
    }
    /// Reads stored object data: CDX, or CDXML text.
    pub fn from_bytes(data: &[u8]) -> crate::files::Result<Self> {
        let doc = if data.starts_with(b"VjCD") {
            Doc::from_cdx(data)?
        } else {
            let text = std::str::from_utf8(data).map_err(|_| "The embedded drawing is not CDX or CDXML")?;
            Doc::parse(text.trim_start_matches('\u{feff}'), "cdxml")?
        };
        Ok(Self::new(doc))
    }
    /// HIMETRIC size of the picture.
    pub fn extent(&self) -> (i32, i32) {
        emf_extent(&self.emf)
    }
}

/// A valid 1 × 1 cm EMF for an empty drawing.
pub fn blank_emf() -> Vec<u8> {
    Doc::default().emf(false).unwrap_or_default()
}

/// The OBJECTDESCRIPTOR record of the "Object Descriptor" clipboard
/// format: class, aspect, size (HIMETRIC), status, then the user type
/// name and source as UTF-16 strings.
pub fn object_descriptor(extent: (i32, i32), source: &str) -> Vec<u8> {
    let name: Vec<u16> = crate::ole_reg::USER_TYPE.encode_utf16().chain([0]).collect();
    let src: Vec<u16> = source.encode_utf16().chain([0]).collect();
    const HEAD: u32 = 52;
    let total = HEAD + 2 * (name.len() + src.len()) as u32;
    let mut out = vec![];
    out.extend(total.to_le_bytes());
    out.extend(clsid_bytes());
    out.extend(1u32.to_le_bytes()); // DVASPECT_CONTENT
    out.extend(extent.0.to_le_bytes());
    out.extend(extent.1.to_le_bytes());
    out.extend([0u8; 8]); // pointl
    out.extend(0u32.to_le_bytes()); // OLEMISC
    out.extend(HEAD.to_le_bytes());
    out.extend((HEAD + 2 * name.len() as u32).to_le_bytes());
    for u in name.into_iter().chain(src) {
        out.extend(u.to_le_bytes())
    }
    out
}
/// The class id in its in-memory GUID layout.
pub fn clsid_bytes() -> Vec<u8> {
    let (a, b, c, d) = crate::ole_reg::CLSID_PARTS;
    let mut out = a.to_le_bytes().to_vec();
    out.extend(b.to_le_bytes());
    out.extend(c.to_le_bytes());
    out.extend(d);
    out
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn content_round_trips_cdx_and_cdxml_with_a_sized_picture() {
        let d = Doc::from_smiles("CC(=O)Oc1ccccc1C(=O)O").unwrap();
        let c = Content::new(d.clone());
        assert!(c.cdx.starts_with(b"VjCD"));
        assert!(matches!(
            crate::emf::embed::extract(&c.emf),
            Some(crate::emf::embed::Embedded::Cdx(x)) if x == c.cdx
        ));
        let back = Content::from_bytes(&c.cdx).unwrap();
        assert_eq!(back.doc.atoms.len(), d.atoms.len());
        assert_eq!(back.doc.bonds.len(), d.bonds.len());
        let x = Content::from_bytes(d.cdxml().as_bytes()).unwrap();
        assert_eq!(x.doc.atoms.len(), d.atoms.len());
        assert!(Content::from_bytes(b"\x00\x01junk").is_err());
        // The picture's HIMETRIC size is the drawing's printed size.
        let (w, h) = c.extent();
        assert!(w > 500 && h > 500, "{w}×{h}");
        assert!(w < 20_000 && h < 20_000, "{w}×{h}");
        // An empty drawing still has a valid picture.
        let e = Content::new(Doc::default());
        assert!(e.emf.len() >= 108);
        let (ew, eh) = e.extent();
        assert!(ew >= 1 && eh >= 1);
    }

    #[test]
    fn object_descriptor_layout() {
        let b = object_descriptor((5080, 2540), "Bondpaper");
        let u32_at = |i: usize| u32::from_le_bytes(b[i..i + 4].try_into().unwrap());
        assert_eq!(u32_at(0) as usize, b.len());
        assert_eq!(&b[4..20], &clsid_bytes()[..]);
        assert_eq!(u32_at(20), 1);
        assert_eq!(u32_at(24), 5080);
        assert_eq!(u32_at(28), 2540);
        let name_at = u32_at(44) as usize;
        let src_at = u32_at(48) as usize;
        let text = |at: usize| {
            let w: Vec<u16> = b[at..]
                .chunks_exact(2)
                .map(|c| u16::from_le_bytes([c[0], c[1]]))
                .take_while(|&u| u != 0)
                .collect();
            String::from_utf16(&w).unwrap()
        };
        assert_eq!(text(name_at), "Bondpaper Drawing");
        assert_eq!(text(src_at), "Bondpaper");
        // GUID text and bytes agree.
        let hex: String = crate::ole_reg::CLSID.chars().filter(|c| c.is_ascii_hexdigit()).collect();
        assert_eq!(&hex[..8].to_lowercase(), &format!("{:08x}", crate::ole_reg::CLSID_PARTS.0));
        assert_eq!(&hex[16..].to_lowercase(), &crate::ole_reg::CLSID_PARTS.3.iter().map(|x| format!("{x:02x}")).collect::<String>());
    }

    #[test]
    fn bridge_queues_messages_and_edits() {
        assert!(!serving());
        // Closing without a server returns at once.
        assert!(close(None, Some(Duration::from_millis(1))));
        push_ui(ToUi::Show);
        push_ui(ToUi::Closed);
        assert_eq!(poll(), vec![ToUi::Show, ToUi::Closed]);
        assert!(poll().is_empty());
        let d = Doc::from_smiles("CCO").unwrap();
        update(d.clone());
        assert!(has_edits());
        assert_eq!(take_requests(), vec![ToCom::Update]);
        assert_eq!(take_edits().unwrap(), d);
        assert!(!has_edits());
        // A close waits for the server to finish (here: no server thread
        // id, so it returns), and `finished` counts the reply.
        with(|s| s.running = true);
        assert!(close(Some(d), Some(Duration::from_millis(10))));
        assert_eq!(take_requests(), vec![ToCom::UserClosed]);
        finished();
        assert_eq!(with(|s| s.done), 1);
    }
}
