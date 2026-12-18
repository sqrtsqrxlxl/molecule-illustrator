//! Windows OLE plumbing of drag and drop (R15-4, `crate::dragdrop`).
//!
//! - [`run`] starts a system drag (`DoDragDrop`) of a [`DragData`]: the
//!   formats of Copy (`ole_com::clip_items`, with the embedded object only
//!   while Bondpaper Drawing is registered) plus the private drag token.
//! - [`DropTarget`] is registered on the main window in place of the
//!   window library's file-only target ([`register`]); it takes files,
//!   CDX, CDXML and the other text formats, and Office pictures that carry
//!   a structure, and queues them for the next frame.
//!
//! Nothing here writes the registry.
#![allow(non_snake_case)]
use crate::dragdrop::{self, Dropped, Effect, Kinds, Offered};
use crate::ole_com::{cf, cf_cdx, clip_items, global_bytes, medium_bytes, ClipData, ClipItem, CF_ENHMETAFILE, CF_UNICODETEXT};
use std::cell::Cell;
use std::sync::atomic::{AtomicBool, AtomicIsize, Ordering};
use std::sync::{Arc, Mutex};
use windows::{
    core::*,
    Win32::{
        Foundation::*,
        Graphics::Gdi::*,
        System::{Com::*, Ole::*, SystemServices::*},
        UI::WindowsAndMessaging::*,
    },
};

pub const CF_HDROP: u16 = 15;
const ASPECT: u32 = 1; // DVASPECT_CONTENT

/// A FORMATETC for the content aspect.
pub fn fmt(cf: u16, tymed: TYMED) -> FORMATETC {
    FORMATETC {
        cfFormat: cf,
        ptd: std::ptr::null_mut(),
        dwAspect: ASPECT,
        lindex: -1,
        tymed: tymed.0 as u32,
    }
}

/// The formats of a system drag of `p`: those of Copy, without the
/// embedded object unless `embed`, then the drag token.
pub fn drag_items(p: &crate::clipboard::Payload, token: &str, embed: bool) -> Vec<(u16, ClipItem)> {
    let mut items = clip_items(p);
    if !embed {
        let (es, od) = (cf("Embed Source"), cf("Object Descriptor"));
        items.retain(|(c, _)| *c != es && *c != od)
    }
    let mut t = token.as_bytes().to_vec();
    t.push(0);
    items.push((cf(dragdrop::DRAG_FORMAT), ClipItem::Bytes(t)));
    items
}

/// The dragged data object: [`ClipData`] plus a flag a Bondpaper drop
/// target sets (through `SetData` with [`dragdrop::TAKEN_FORMAT`]) when it
/// took a move.
#[implement(IDataObject)]
pub struct DragData {
    inner: IDataObject,
    taken: Arc<AtomicBool>,
}
impl DragData {
    pub fn object(items: Vec<(u16, ClipItem)>) -> (IDataObject, Arc<AtomicBool>) {
        let taken = Arc::new(AtomicBool::new(false));
        let inner: IDataObject = ClipData { items }.into();
        (DragData { inner, taken: taken.clone() }.into(), taken)
    }
}
impl IDataObject_Impl for DragData_Impl {
    fn GetData(&self, f: *const FORMATETC) -> Result<STGMEDIUM> {
        // SAFETY: forwarded unchanged to our own data object.
        unsafe { self.inner.GetData(f) }
    }
    fn GetDataHere(&self, f: *const FORMATETC, m: *mut STGMEDIUM) -> Result<()> {
        // SAFETY: as above.
        unsafe { self.inner.GetDataHere(f, m) }
    }
    fn QueryGetData(&self, f: *const FORMATETC) -> HRESULT {
        // SAFETY: as above.
        unsafe { self.inner.QueryGetData(f) }
    }
    fn GetCanonicalFormatEtc(&self, fin: *const FORMATETC, fout: *mut FORMATETC) -> HRESULT {
        // SAFETY: as above.
        unsafe { self.inner.GetCanonicalFormatEtc(fin, fout) }
    }
    fn SetData(&self, f: *const FORMATETC, m: *const STGMEDIUM, release: BOOL) -> Result<()> {
        if f.is_null() {
            return Err(E_INVALIDARG.into());
        }
        // SAFETY: checked non-null; with `release` the medium is ours to free.
        unsafe {
            if (*f).cfFormat != cf(dragdrop::TAKEN_FORMAT) {
                return Err(E_NOTIMPL.into());
            }
            self.taken.store(true, Ordering::SeqCst);
            if release.as_bool() && !m.is_null() {
                ReleaseStgMedium(m as *mut STGMEDIUM)
            }
        }
        Ok(())
    }
    fn EnumFormatEtc(&self, dir: u32) -> Result<IEnumFORMATETC> {
        // SAFETY: as above.
        unsafe { self.inner.EnumFormatEtc(dir) }
    }
    fn DAdvise(&self, _: *const FORMATETC, _: u32, _: Option<&IAdviseSink>) -> Result<u32> {
        Err(Error::from_hresult(OLE_E_ADVISENOTSUPPORTED))
    }
    fn DUnadvise(&self, _: u32) -> Result<()> {
        Err(Error::from_hresult(OLE_E_ADVISENOTSUPPORTED))
    }
    fn EnumDAdvise(&self) -> Result<IEnumSTATDATA> {
        Err(Error::from_hresult(OLE_E_ADVISENOTSUPPORTED))
    }
}

/// The drag source: drops on release, cancels on Esc.
#[implement(IDropSource)]
pub struct DropSource;
impl IDropSource_Impl for DropSource_Impl {
    fn QueryContinueDrag(&self, escape: BOOL, keys: MODIFIERKEYS_FLAGS) -> HRESULT {
        query_continue(escape.as_bool(), keys)
    }
    fn GiveFeedback(&self, _: DROPEFFECT) -> HRESULT {
        DRAGDROP_S_USEDEFAULTCURSORS
    }
}
pub fn query_continue(escape: bool, keys: MODIFIERKEYS_FLAGS) -> HRESULT {
    if escape {
        DRAGDROP_S_CANCEL
    } else if keys.0 & MK_LBUTTON.0 == 0 {
        DRAGDROP_S_DROP
    } else {
        S_OK
    }
}

fn to_effect(e: DROPEFFECT) -> Effect {
    if e.0 & DROPEFFECT_MOVE.0 != 0 {
        Effect::Move
    } else if e.0 & DROPEFFECT_COPY.0 != 0 {
        Effect::Copy
    } else {
        Effect::None
    }
}
fn from_effect(e: Effect) -> DROPEFFECT {
    match e {
        Effect::None => DROPEFFECT_NONE,
        Effect::Copy => DROPEFFECT_COPY,
        Effect::Move => DROPEFFECT_MOVE,
    }
}

/// The main window (set by [`register`]).
static WINDOW: AtomicIsize = AtomicIsize::new(0);

/// Runs a system drag of `p` until the user drops or cancels; returns the
/// effect and whether a Bondpaper target took it as a move.
pub fn run(p: &crate::clipboard::Payload, token: &str, embed: bool) -> std::result::Result<(Effect, bool), String> {
    let (data, taken) = DragData::object(drag_items(p, token, embed));
    let source: IDropSource = DropSource.into();
    let mut effect = DROPEFFECT_NONE;
    // SAFETY: OLE calls on the UI (apartment) thread; a successful
    // OleInitialize is balanced by OleUninitialize.
    let hr = unsafe {
        let init = OleInitialize(None).is_ok();
        let hr = DoDragDrop(&data, &source, DROPEFFECT(DROPEFFECT_COPY.0 | DROPEFFECT_MOVE.0), &mut effect);
        if init {
            OleUninitialize()
        }
        hr
    };
    release_button();
    if hr == DRAGDROP_S_DROP {
        Ok((to_effect(effect), taken.load(Ordering::SeqCst)))
    } else if hr == DRAGDROP_S_CANCEL {
        Ok((Effect::None, false))
    } else {
        Err(format!("Drag: {}", Error::from_hresult(hr).message()))
    }
}
/// The drag loop swallowed the button release: hand the window one so the
/// canvas does not think the button is still down.
fn release_button() {
    let h = WINDOW.load(Ordering::Relaxed);
    if h == 0 {
        return;
    }
    let hwnd = HWND(h as *mut core::ffi::c_void);
    let mut pt = POINT::default();
    // SAFETY: plain window calls on our own window.
    unsafe {
        if GetCursorPos(&mut pt).is_ok() && ScreenToClient(hwnd, &mut pt).as_bool() {
            let lp = ((pt.y as u16 as u32) << 16 | pt.x as u16 as u32) as isize;
            let _ = PostMessageW(hwnd, WM_LBUTTONUP, WPARAM(0), LPARAM(lp));
        }
    }
}

/// Where drops go: the global queue, or a list of a test.
pub enum Sink {
    Queue,
    List(Arc<Mutex<Vec<Dropped>>>),
}

/// The window's drop target.
#[implement(IDropTarget)]
pub struct DropTarget {
    hwnd: HWND,
    ctx: Option<eframe::egui::Context>,
    sink: Sink,
    kinds: Cell<Kinds>,
}
impl DropTarget {
    pub fn new(hwnd: HWND, ctx: Option<eframe::egui::Context>, sink: Sink) -> Self {
        Self { hwnd, ctx, sink, kinds: Cell::new(Kinds::default()) }
    }
    fn point(&self, pt: &POINTL) -> eframe::egui::Pos2 {
        let mut p = POINT { x: pt.x, y: pt.y };
        if !self.hwnd.is_invalid() {
            // SAFETY: plain conversion on our own window.
            let _ = unsafe { ScreenToClient(self.hwnd, &mut p) };
        }
        let ppp = self.ctx.as_ref().map_or(1., |c| c.pixels_per_point());
        eframe::egui::pos2(p.x as f32 / ppp, p.y as f32 / ppp)
    }
}

fn has(data: &IDataObject, cf: u16, tymed: TYMED) -> bool {
    // SAFETY: a query with a valid FORMATETC.
    unsafe { data.QueryGetData(&fmt(cf, tymed)) == S_OK }
}
/// What `data` carries, without reading it.
pub fn kinds(data: &IDataObject) -> Kinds {
    Kinds {
        files: has(data, CF_HDROP, TYMED_HGLOBAL),
        token: has(data, cf(dragdrop::DRAG_FORMAT), TYMED_HGLOBAL),
        structure: has(data, cf_cdx(), TYMED_HGLOBAL)
            || has(data, CF_UNICODETEXT, TYMED_HGLOBAL)
            || has(data, cf(crate::clipboard::MOL_FORMAT), TYMED_HGLOBAL)
            || has(data, CF_ENHMETAFILE, TYMED_ENHMF),
    }
}
fn hglobal_of(data: &IDataObject, cf: u16) -> Option<Vec<u8>> {
    if !has(data, cf, TYMED_HGLOBAL) {
        return None;
    }
    // SAFETY: the medium is released after its bytes are copied.
    unsafe {
        let mut m = data.GetData(&fmt(cf, TYMED_HGLOBAL)).ok()?;
        let out = (m.tymed == TYMED_HGLOBAL.0 as u32).then(|| global_bytes(m.u.hGlobal));
        ReleaseStgMedium(&mut m);
        out
    }
}
fn emf_of(data: &IDataObject) -> Option<Vec<u8>> {
    if !has(data, CF_ENHMETAFILE, TYMED_ENHMF) {
        return None;
    }
    // SAFETY: the metafile handle is valid until the medium is released;
    // the first call gives the size, the second fills `out`.
    unsafe {
        let mut m = data.GetData(&fmt(CF_ENHMETAFILE, TYMED_ENHMF)).ok()?;
        let mut out = None;
        if m.tymed == TYMED_ENHMF.0 as u32 {
            let h = m.u.hEnhMetaFile;
            let n = GetEnhMetaFileBits(h, None) as usize;
            if n > 0 && n <= 256 << 20 {
                let mut v = vec![0u8; n];
                if GetEnhMetaFileBits(h, Some(&mut v)) as usize == n {
                    out = Some(v)
                }
            }
        }
        ReleaseStgMedium(&mut m);
        out
    }
}
fn utf16_text(b: &[u8]) -> String {
    let units: Vec<u16> = b.chunks_exact(2).map(|c| u16::from_le_bytes([c[0], c[1]])).take_while(|&u| u != 0).collect();
    String::from_utf16_lossy(&units)
}
/// Reads every format the drop logic uses from `data`.
pub fn offered(data: &IDataObject) -> Offered {
    let text_of = |b: Vec<u8>| String::from_utf8_lossy(&b).trim_end_matches('\0').to_string();
    Offered {
        files: hglobal_of(data, CF_HDROP).map(|b| dragdrop::hdrop_paths(&b)).unwrap_or_default(),
        token: hglobal_of(data, cf(dragdrop::DRAG_FORMAT)).map(text_of),
        cdx: hglobal_of(data, cf_cdx()),
        text: hglobal_of(data, CF_UNICODETEXT).map(|b| utf16_text(&b)),
        mol: hglobal_of(data, cf(crate::clipboard::MOL_FORMAT)),
        emf: emf_of(data),
    }
}

fn ctrl(keys: MODIFIERKEYS_FLAGS) -> bool {
    keys.0 & MK_CONTROL.0 != 0
}
fn decide(k: Kinds, keys: MODIFIERKEYS_FLAGS, allowed: DROPEFFECT) -> Effect {
    dragdrop::effect(k, ctrl(keys), allowed.0 & DROPEFFECT_COPY.0 != 0, allowed.0 & DROPEFFECT_MOVE.0 != 0)
}
/// Sets `*e` (the effects the source allows on entry) to the effect taken.
fn answer(e: *mut DROPEFFECT, k: Kinds, keys: MODIFIERKEYS_FLAGS) -> Effect {
    if e.is_null() {
        return Effect::None;
    }
    // SAFETY: checked non-null; OLE passes an in/out effect.
    unsafe {
        let chosen = decide(k, keys, *e);
        *e = from_effect(chosen);
        chosen
    }
}

impl IDropTarget_Impl for DropTarget_Impl {
    fn DragEnter(&self, data: Option<&IDataObject>, keys: MODIFIERKEYS_FLAGS, _: &POINTL, e: *mut DROPEFFECT) -> Result<()> {
        let k = data.map(kinds).unwrap_or_default();
        self.kinds.set(k);
        answer(e, k, keys);
        Ok(())
    }
    fn DragOver(&self, keys: MODIFIERKEYS_FLAGS, _: &POINTL, e: *mut DROPEFFECT) -> Result<()> {
        answer(e, self.kinds.get(), keys);
        Ok(())
    }
    fn DragLeave(&self) -> Result<()> {
        self.kinds.set(Kinds::default());
        Ok(())
    }
    fn Drop(&self, data: Option<&IDataObject>, keys: MODIFIERKEYS_FLAGS, pt: &POINTL, e: *mut DROPEFFECT) -> Result<()> {
        self.kinds.set(Kinds::default());
        let Some(data) = data else {
            answer(e, Kinds::default(), keys);
            return Ok(());
        };
        let k = kinds(data);
        let what = if decide(k, keys, if e.is_null() { DROPEFFECT_NONE } else { unsafe { *e } }) == Effect::None {
            None
        } else {
            dragdrop::choose(&offered(data))
        };
        let Some(what) = what else {
            answer(e, Kinds::default(), keys);
            return Ok(());
        };
        let chosen = answer(e, k, keys);
        let dropped = Dropped { at: Some(self.point(pt)), what };
        match &self.sink {
            Sink::Queue => dragdrop::queue(dropped),
            Sink::List(l) => l.lock().unwrap_or_else(|e| e.into_inner()).push(dropped),
        }
        if chosen == Effect::Move {
            // Tell the source it may delete its copy.
            if let Ok(mut m) = medium_bytes(b"1") {
                // SAFETY: on failure the medium is still ours to release.
                unsafe {
                    if data.SetData(&fmt(cf(dragdrop::TAKEN_FORMAT), TYMED_HGLOBAL), &m, true).is_err() {
                        ReleaseStgMedium(&mut m)
                    }
                }
            }
        }
        if let Some(c) = &self.ctx {
            c.request_repaint()
        }
        Ok(())
    }
}

/// Puts [`DropTarget`] on the main window in place of the window
/// library's file-only target (files still open as before).
pub fn register(frame: &eframe::Frame, ctx: &eframe::egui::Context) {
    use raw_window_handle::{HasWindowHandle, RawWindowHandle};
    let Ok(handle) = frame.window_handle() else { return };
    let RawWindowHandle::Win32(w) = handle.as_raw() else { return };
    let hwnd = HWND(w.hwnd.get() as *mut core::ffi::c_void);
    WINDOW.store(w.hwnd.get(), Ordering::Relaxed);
    let target: IDropTarget = DropTarget::new(hwnd, Some(ctx.clone()), Sink::Queue).into();
    // SAFETY: the window belongs to this (OLE-initialized UI) thread.
    unsafe {
        let _ = RevokeDragDrop(hwnd);
        let _ = RegisterDragDrop(hwnd, &target);
    }
}
