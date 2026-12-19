//! The "Bondpaper Drawing" OLE local server (R7-5, Windows only).
//!
//! - [`Server`] implements `IOleObject`, `IDataObject` and `IPersistStorage`
//!   for one embedded drawing. The container's storage holds the drawing
//!   as CDX in a `CONTENTS` stream; the container's cache gets the picture
//!   as an enhanced metafile (or a metafile picture) through `GetData` and
//!   data advises. `DoVerb` opens the drawing in the window; File ▸ Update
//!   and closing the window send the edits back through the client site
//!   (`SaveObject`) and the data advise holder.
//! - [`spawn_server`] runs the class factory on an apartment thread of its
//!   own (`REGCLS_SINGLEUSE`: one object per process), so the window's
//!   event loop is never re-entered by COM.
//! - [`ClipData`] is the data object Copy puts on the OLE clipboard while
//!   the class is registered: "Embed Source" and "Object Descriptor" first,
//!   so Office pastes an editable object, then every format of a plain copy
//!   in ChemDraw's order (Paste Special still offers the picture).
//! - The container's picture never goes stale (R16-2, E2): whenever the
//!   object takes a newer drawing from the window (Update, the container's
//!   own Save, Close, the user closing the window), the data advise holder
//!   sends the new picture and the object's advise sinks get
//!   `OnViewChange`.
//!
//! Nothing here writes the registry; registration is `ole_reg`.
#![allow(non_snake_case)]
use crate::ole::{self, Content, ToCom, ToUi};
use std::cell::{Cell, RefCell};
use std::mem::ManuallyDrop;
use windows::{
    core::*,
    Win32::{
        Foundation::*,
        Graphics::Gdi::*,
        System::{
            Com::{StructuredStorage::*, *},
            DataExchange::RegisterClipboardFormatW,
            Memory::*,
            Ole::*,
            Threading::GetCurrentThreadId,
        },
        UI::WindowsAndMessaging::*,
    },
};

pub const CF_METAFILEPICT: u16 = 3;
pub const CF_DIB: u16 = 8;
pub const CF_ENHMETAFILE: u16 = 14;
pub const CF_UNICODETEXT: u16 = 13;
const ASPECT: u32 = 1; // DVASPECT_CONTENT
/// The storage stream that holds the drawing.
pub const STREAM: &str = "CONTENTS";

pub fn clsid() -> GUID {
    let (a, b, c, d) = crate::ole_reg::CLSID_PARTS;
    GUID::from_values(a, b, c, d)
}
/// A registered clipboard format.
pub fn cf(name: &str) -> u16 {
    // SAFETY: plain registration of a format name.
    unsafe { RegisterClipboardFormatW(&HSTRING::from(name)) as u16 }
}
pub fn cf_cdx() -> u16 {
    cf(crate::clipboard::CDX_FORMAT)
}

fn fail(e: impl std::fmt::Display) -> Error {
    Error::new(E_FAIL, e.to_string())
}

// ---------------------------------------------------------------- storage

/// Writes the drawing into an object's storage: class, format, CONTENTS.
pub fn write_storage(stg: &IStorage, cdx: &[u8]) -> Result<()> {
    // SAFETY: COM calls on a live storage; the buffers outlive the calls.
    unsafe {
        WriteClassStg(stg, &clsid())?;
        WriteFmtUserTypeStg(stg, cf_cdx(), &HSTRING::from(crate::ole_reg::USER_TYPE))?;
        let s = stg.CreateStream(
            &HSTRING::from(STREAM),
            STGM_CREATE | STGM_READWRITE | STGM_SHARE_EXCLUSIVE,
            0,
            0,
        )?;
        s.SetSize(cdx.len() as u64)?;
        let mut at = 0;
        while at < cdx.len() {
            let mut n = 0u32;
            let chunk = &cdx[at..];
            s.Write(chunk.as_ptr() as *const _, chunk.len() as u32, Some(&mut n)).ok()?;
            if n == 0 {
                return Err(fail("short write"));
            }
            at += n as usize
        }
        s.Commit(STGC_DEFAULT)?;
    }
    Ok(())
}

/// Reads the drawing from an object's storage.
pub fn read_storage(stg: &IStorage) -> Result<Vec<u8>> {
    // SAFETY: COM calls on a live storage; `buf` has the stated length.
    unsafe {
        let s = stg.OpenStream(&HSTRING::from(STREAM), None, STGM_READ | STGM_SHARE_EXCLUSIVE, 0)?;
        let mut st = STATSTG::default();
        s.Stat(&mut st, STATFLAG_NONAME)?;
        if st.cbSize > 64 << 20 {
            return Err(fail("embedded drawing too large"));
        }
        let mut buf = vec![0u8; st.cbSize as usize];
        let mut at = 0;
        while at < buf.len() {
            let mut n = 0u32;
            let rest = &mut buf[at..];
            s.Read(rest.as_mut_ptr() as *mut _, rest.len() as u32, Some(&mut n)).ok()?;
            if n == 0 {
                break;
            }
            at += n as usize
        }
        buf.truncate(at);
        Ok(buf)
    }
}

/// A compound file in memory.
pub fn memory_storage() -> Result<(ILockBytes, IStorage)> {
    // SAFETY: the lock bytes own their memory (delete on release).
    unsafe {
        let lb = CreateILockBytesOnHGlobal(HGLOBAL::default(), true)?;
        let stg = StgCreateDocfileOnILockBytes(&lb, STGM_CREATE | STGM_READWRITE | STGM_SHARE_EXCLUSIVE, 0)?;
        Ok((lb, stg))
    }
}

/// The bytes of a compound file holding the drawing, as an embedded
/// object's storage (what "Embed Source" carries).
#[cfg(test)]
pub fn docfile(cdx: &[u8]) -> Result<Vec<u8>> {
    let (lb, stg) = memory_storage()?;
    write_storage(&stg, cdx)?;
    // SAFETY: committed storage on our lock bytes; the global stays locked
    // only while it is copied.
    unsafe {
        stg.Commit(STGC_DEFAULT.0 as u32)?;
        drop(stg);
        let mut st = STATSTG::default();
        lb.Stat(&mut st, STATFLAG_NONAME.0 as u32)?;
        let h = GetHGlobalFromILockBytes(&lb)?;
        let p = GlobalLock(h) as *const u8;
        if p.is_null() {
            return Err(fail("GlobalLock"));
        }
        let n = (st.cbSize as usize).min(GlobalSize(h));
        let out = std::slice::from_raw_parts(p, n).to_vec();
        let _ = GlobalUnlock(h);
        Ok(out)
    }
}

/// Opens compound-file bytes (read only).
#[cfg(test)]
pub fn open_docfile(bytes: &[u8]) -> Result<IStorage> {
    // SAFETY: the global is filled before the lock bytes take it over.
    unsafe {
        let h = hglobal(bytes)?;
        let lb = CreateILockBytesOnHGlobal(h, true)?;
        StgOpenStorageOnILockBytes(&lb, None, STGM_READ | STGM_SHARE_EXCLUSIVE, None, 0)
    }
}

// ----------------------------------------------------------------- media

/// A movable global holding `bytes`.
pub fn hglobal(bytes: &[u8]) -> Result<HGLOBAL> {
    // SAFETY: the block has room for `bytes`; it is unlocked before return.
    unsafe {
        let h = GlobalAlloc(GMEM_MOVEABLE, bytes.len().max(1))?;
        let p = GlobalLock(h) as *mut u8;
        if p.is_null() {
            let _ = GlobalFree(h);
            return Err(fail("GlobalLock"));
        }
        std::ptr::copy_nonoverlapping(bytes.as_ptr(), p, bytes.len());
        let _ = GlobalUnlock(h);
        Ok(h)
    }
}
/// The bytes of a global.
pub fn global_bytes(h: HGLOBAL) -> Vec<u8> {
    // SAFETY: the global is locked while it is copied.
    unsafe {
        let p = GlobalLock(h) as *const u8;
        if p.is_null() {
            return vec![];
        }
        let out = std::slice::from_raw_parts(p, GlobalSize(h)).to_vec();
        let _ = GlobalUnlock(h);
        out
    }
}

fn medium(tymed: TYMED, u: STGMEDIUM_0) -> STGMEDIUM {
    STGMEDIUM {
        tymed: tymed.0 as u32,
        u,
        pUnkForRelease: ManuallyDrop::new(None),
    }
}
pub fn medium_bytes(bytes: &[u8]) -> Result<STGMEDIUM> {
    Ok(medium(TYMED_HGLOBAL, STGMEDIUM_0 { hGlobal: hglobal(bytes)? }))
}
pub fn medium_emf(emf: &[u8]) -> Result<STGMEDIUM> {
    // SAFETY: GDI copies the bytes; the receiver owns the handle.
    let h = unsafe { SetEnhMetaFileBits(emf) };
    if h.is_invalid() {
        return Err(Error::new(DV_E_FORMATETC, "picture is not a valid EMF"));
    }
    Ok(medium(TYMED_ENHMF, STGMEDIUM_0 { hEnhMetaFile: h }))
}
#[repr(C)]
struct MetafilePict {
    mm: i32,
    x: i32,
    y: i32,
    hmf: HMETAFILE,
}
/// A Windows metafile picture (CF_METAFILEPICT) converted from the EMF.
pub fn medium_mfpict(emf: &[u8], extent: (i32, i32)) -> Result<STGMEDIUM> {
    // SAFETY: GDI conversion with a screen reference DC that is released;
    // the WMF handle is owned by the METAFILEPICT handed to the caller.
    unsafe {
        let hemf = SetEnhMetaFileBits(emf);
        if hemf.is_invalid() {
            return Err(Error::new(DV_E_FORMATETC, "picture is not a valid EMF"));
        }
        let dc = GetDC(None);
        let n = GetWinMetaFileBits(hemf, None, MM_ANISOTROPIC.0, dc);
        let mut wmf = vec![0u8; n as usize];
        let got = if n > 0 {
            GetWinMetaFileBits(hemf, Some(&mut wmf), MM_ANISOTROPIC.0, dc)
        } else {
            0
        };
        ReleaseDC(None, dc);
        let _ = DeleteEnhMetaFile(hemf);
        if got == 0 {
            return Err(fail("GetWinMetaFileBits"));
        }
        let hmf = SetMetaFileBitsEx(&wmf);
        if hmf.is_invalid() {
            return Err(fail("SetMetaFileBitsEx"));
        }
        let pict = MetafilePict {
            mm: MM_ANISOTROPIC.0,
            x: extent.0,
            y: extent.1,
            hmf,
        };
        let bytes = std::slice::from_raw_parts(
            &pict as *const MetafilePict as *const u8,
            std::mem::size_of::<MetafilePict>(),
        );
        let h = match hglobal(bytes) {
            Ok(h) => h,
            Err(e) => {
                let _ = DeleteMetaFile(hmf);
                return Err(e);
            }
        };
        Ok(medium(TYMED_MFPICT, STGMEDIUM_0 { hMetaFilePict: h.0 }))
    }
}
/// A new in-memory storage holding the drawing.
pub fn medium_storage(cdx: &[u8]) -> Result<STGMEDIUM> {
    let (_lb, stg) = memory_storage()?;
    write_storage(&stg, cdx)?;
    // SAFETY: plain commit of our own storage.
    unsafe { stg.Commit(STGC_DEFAULT.0 as u32)? };
    Ok(medium(TYMED_ISTORAGE, STGMEDIUM_0 { pstg: ManuallyDrop::new(Some(stg)) }))
}

fn fmt(cf: u16, tymed: TYMED) -> FORMATETC {
    FORMATETC {
        cfFormat: cf,
        ptd: std::ptr::null_mut(),
        dwAspect: ASPECT,
        lindex: -1,
        tymed: tymed.0 as u32,
    }
}

/// A FORMATETC enumerator.
#[implement(IEnumFORMATETC)]
pub struct FormatEnum {
    list: Vec<FORMATETC>,
    at: Cell<usize>,
}
impl FormatEnum {
    pub fn boxed(list: Vec<FORMATETC>) -> IEnumFORMATETC {
        FormatEnum { list, at: Cell::new(0) }.into()
    }
}
impl IEnumFORMATETC_Impl for FormatEnum_Impl {
    fn Next(&self, celt: u32, rgelt: *mut FORMATETC, fetched: *mut u32) -> HRESULT {
        let mut n = 0;
        while n < celt as usize && self.at.get() < self.list.len() {
            // SAFETY: the caller provides room for `celt` elements.
            unsafe { *rgelt.add(n) = self.list[self.at.get()] };
            self.at.set(self.at.get() + 1);
            n += 1
        }
        if !fetched.is_null() {
            // SAFETY: optional out parameter checked above.
            unsafe { *fetched = n as u32 }
        }
        if n == celt as usize {
            S_OK
        } else {
            S_FALSE
        }
    }
    fn Skip(&self, celt: u32) -> Result<()> {
        let to = self.at.get() + celt as usize;
        self.at.set(to.min(self.list.len()));
        if to <= self.list.len() {
            Ok(())
        } else {
            Err(Error::from_hresult(S_FALSE))
        }
    }
    fn Reset(&self) -> Result<()> {
        self.at.set(0);
        Ok(())
    }
    fn Clone(&self) -> Result<IEnumFORMATETC> {
        Ok(FormatEnum {
            list: self.list.clone(),
            at: Cell::new(self.at.get()),
        }
        .into())
    }
}

// ----------------------------------------------------------------- server

/// The window side of a server object (the bridge in `ole`, or a test log).
pub trait Host {
    fn to_ui(&self, m: ToUi);
    fn take_edits(&self) -> Option<crate::model::Doc>;
    fn has_edits(&self) -> bool;
    fn released(&self);
}
/// The real host: the `ole` bridge.
pub struct Bridge;
impl Host for Bridge {
    fn to_ui(&self, m: ToUi) {
        ole::push_ui(m)
    }
    fn take_edits(&self) -> Option<crate::model::Doc> {
        ole::take_edits()
    }
    fn has_edits(&self) -> bool {
        ole::has_edits()
    }
    fn released(&self) {
        ole::push_ui(ToUi::Released);
        QUIT.with(|q| q.set(true));
    }
}

/// One embedded drawing.
#[implement(IOleObject, IDataObject, IPersistStorage)]
pub struct Server {
    host: Box<dyn Host>,
    content: RefCell<Content>,
    storage: RefCell<Option<IStorage>>,
    site: RefCell<Option<IOleClientSite>>,
    advise: RefCell<Option<IOleAdviseHolder>>,
    data_advise: RefCell<Option<IDataAdviseHolder>>,
    /// The object advise sinks by connection, for `OnViewChange` (OLE's
    /// advise holder cannot enumerate them).
    sinks: RefCell<Vec<(u32, IAdviseSink)>>,
    dirty: Cell<bool>,
    /// The container's cache has the picture of the current content.
    pictured: Cell<bool>,
    /// The window shows the drawing.
    shown: Cell<bool>,
    opened: Cell<bool>,
    closed: Cell<bool>,
    /// Container application and document names.
    names: RefCell<(String, String)>,
}

impl Server {
    pub fn new(host: Box<dyn Host>) -> Self {
        Self {
            host,
            content: RefCell::new(Content::new(Default::default())),
            storage: RefCell::new(None),
            site: RefCell::new(None),
            advise: RefCell::new(None),
            data_advise: RefCell::new(None),
            sinks: RefCell::new(vec![]),
            dirty: Cell::new(false),
            pictured: Cell::new(true),
            shown: Cell::new(false),
            opened: Cell::new(false),
            closed: Cell::new(false),
            names: RefCell::new(("the container".into(), String::new())),
        }
    }
    pub fn content(&self) -> std::cell::Ref<'_, Content> {
        self.content.borrow()
    }
    /// Takes the window's newest drawing; true when there was one.
    fn take_edits(&self) -> bool {
        match self.host.take_edits() {
            Some(d) => {
                *self.content.borrow_mut() = Content::new(d);
                self.dirty.set(true);
                self.pictured.set(false);
                true
            }
            None => false,
        }
    }
    fn site(&self) -> Option<IOleClientSite> {
        self.site.borrow().clone()
    }
    fn advise_holder(&self) -> Result<IOleAdviseHolder> {
        if let Some(h) = self.advise.borrow().clone() {
            return Ok(h);
        }
        // SAFETY: plain OLE factory call.
        let h = unsafe { CreateOleAdviseHolder()? };
        *self.advise.borrow_mut() = Some(h.clone());
        Ok(h)
    }
    fn data_holder(&self) -> Result<IDataAdviseHolder> {
        if let Some(h) = self.data_advise.borrow().clone() {
            return Ok(h);
        }
        // SAFETY: plain OLE factory call.
        let h = unsafe { CreateDataAdviseHolder()? };
        *self.data_advise.borrow_mut() = Some(h.clone());
        Ok(h)
    }
    /// The medium for a format request, if this object offers it.
    fn render(&self, f: &FORMATETC) -> Result<STGMEDIUM> {
        if f.dwAspect != ASPECT {
            return Err(DV_E_DVASPECT.into());
        }
        let c = self.content.borrow();
        let wants = |t: TYMED| f.tymed & t.0 as u32 != 0;
        match f.cfFormat {
            CF_ENHMETAFILE if wants(TYMED_ENHMF) => medium_emf(&c.emf),
            CF_METAFILEPICT if wants(TYMED_MFPICT) => medium_mfpict(&c.emf, c.extent()),
            // A cache that asks for "any picture" gets the EMF.
            0 if wants(TYMED_ENHMF) => medium_emf(&c.emf),
            0 if wants(TYMED_MFPICT) => medium_mfpict(&c.emf, c.extent()),
            x if x == cf_cdx() && wants(TYMED_HGLOBAL) => medium_bytes(&c.cdx),
            CF_ENHMETAFILE | CF_METAFILEPICT => Err(DV_E_TYMED.into()),
            x if x == cf_cdx() => Err(DV_E_TYMED.into()),
            _ => Err(DV_E_FORMATETC.into()),
        }
    }
    fn query(f: &FORMATETC) -> HRESULT {
        if f.dwAspect != ASPECT {
            return DV_E_DVASPECT;
        }
        let ok = |t: TYMED| f.tymed & t.0 as u32 != 0;
        match f.cfFormat {
            CF_ENHMETAFILE if ok(TYMED_ENHMF) => S_OK,
            CF_METAFILEPICT if ok(TYMED_MFPICT) => S_OK,
            0 if ok(TYMED_ENHMF) || ok(TYMED_MFPICT) => S_OK,
            x if x == cf_cdx() && ok(TYMED_HGLOBAL) => S_OK,
            CF_ENHMETAFILE | CF_METAFILEPICT => DV_E_TYMED,
            _ => DV_E_FORMATETC,
        }
    }
    pub fn formats(dir: u32) -> Vec<FORMATETC> {
        if dir == DATADIR_SET.0 as u32 {
            vec![fmt(cf_cdx(), TYMED_HGLOBAL)]
        } else {
            vec![
                fmt(CF_ENHMETAFILE, TYMED_ENHMF),
                fmt(CF_METAFILEPICT, TYMED_MFPICT),
                fmt(cf_cdx(), TYMED_HGLOBAL),
            ]
        }
    }
    fn open_in_window(&self) {
        if !self.opened.replace(true) {
            let (app, object) = self.names.borrow().clone();
            self.host.to_ui(ToUi::Open {
                doc: Box::new(self.content.borrow().doc.clone()),
                app,
                object,
            });
        }
    }
}

impl Server_Impl {
    fn me_data(&self) -> IDataObject {
        self.to_interface()
    }
    /// Sends the newest drawing to the container: the cache gets the new
    /// picture, the container saves the storage (File ▸ Update).
    pub fn update_container(&self) {
        self.take_edits();
        self.notify_container()
    }
    /// Sends the current picture to the container's cache (data advises)
    /// and tells the object's advise sinks that the view changed (R16-2).
    pub fn send_picture(&self) {
        if self.closed.get() {
            return;
        }
        if let Some(h) = self.data_advise.borrow().clone() {
            // SAFETY: COM call; the holder calls back GetData.
            let _ = unsafe { h.SendOnDataChange(&self.me_data(), 0, 0) };
        }
        let sinks: Vec<IAdviseSink> = self.sinks.borrow().iter().map(|s| s.1.clone()).collect();
        for s in sinks {
            // SAFETY: COM call on a sink the container gave us.
            unsafe { s.OnViewChange(ASPECT, -1) }
        }
        self.pictured.set(true);
    }
    fn notify_container(&self) {
        if self.closed.get() {
            return;
        }
        self.send_picture();
        if let Some(site) = self.site() {
            // SAFETY: COM call; the container calls back Save/SaveCompleted.
            let _ = unsafe { site.SaveObject() };
        }
    }
    /// Ends the object: the container hides its hatching, drops its
    /// connections and releases the object.
    pub fn close_object(&self) {
        if self.closed.replace(true) {
            return;
        }
        if self.shown.replace(false) {
            if let Some(site) = self.site() {
                // SAFETY: COM call.
                let _ = unsafe { site.OnShowWindow(false) };
            }
        }
        if let Some(h) = self.data_advise.borrow_mut().take() {
            // SAFETY: COM call; final data for ADVF_DATAONSTOP advises.
            let _ = unsafe { h.SendOnDataChange(&self.me_data(), 0, ADVF_DATAONSTOP.0 as u32) };
        }
        if let Some(h) = self.advise.borrow().clone() {
            // SAFETY: COM call.
            let _ = unsafe { h.SendOnClose() };
        }
        self.sinks.borrow_mut().clear();
        self.site.borrow_mut().take();
        let me: IUnknown = self.to_interface();
        // SAFETY: drops remote connections to this object.
        let _ = unsafe { CoDisconnectObject(&me, 0) };
    }
    /// The user closed the window: update the container, then close.
    pub fn user_closed(&self) {
        // An Update just before closing (the usual case) left nothing new.
        if self.take_edits() || self.dirty.get() {
            self.notify_container()
        } else if !self.pictured.get() {
            // The container saved the drawing itself but the picture was
            // not sent (R16-2, E2).
            self.send_picture()
        }
        self.close_object()
    }
    fn show(&self) {
        self.open_in_window();
        self.host.to_ui(ToUi::Show);
        self.shown.set(true);
        if let Some(site) = self.site() {
            // SAFETY: COM calls on the container's site.
            unsafe {
                let _ = site.ShowObject();
                let _ = site.OnShowWindow(true);
            }
        }
    }
}

impl Drop for Server {
    fn drop(&mut self) {
        let me = self as *const Server;
        LIVE.with(|l| {
            if l.get() == Some(me) {
                l.set(None)
            }
        });
        self.host.released()
    }
}

fn wide(s: &PCWSTR) -> String {
    if s.is_null() {
        String::new()
    } else {
        // SAFETY: the caller passes a NUL-terminated string.
        unsafe { s.to_string().unwrap_or_default() }
    }
}
fn co_string(s: &str) -> Result<PWSTR> {
    let w: Vec<u16> = s.encode_utf16().chain([0]).collect();
    // SAFETY: the block is sized for `w`; the caller frees it with
    // CoTaskMemFree.
    unsafe {
        let p = CoTaskMemAlloc(w.len() * 2) as *mut u16;
        if p.is_null() {
            return Err(E_OUTOFMEMORY.into());
        }
        std::ptr::copy_nonoverlapping(w.as_ptr(), p, w.len());
        Ok(PWSTR(p))
    }
}

impl IOleObject_Impl for Server_Impl {
    fn SetClientSite(&self, site: Option<&IOleClientSite>) -> Result<()> {
        *self.site.borrow_mut() = site.cloned();
        Ok(())
    }
    fn GetClientSite(&self) -> Result<IOleClientSite> {
        self.site().ok_or_else(|| E_FAIL.into())
    }
    fn SetHostNames(&self, app: &PCWSTR, obj: &PCWSTR) -> Result<()> {
        let app = wide(app);
        let names = (if app.is_empty() { "the container".into() } else { app }, wide(obj));
        let changed = *self.names.borrow() != names;
        *self.names.borrow_mut() = names.clone();
        // R16-2 (E5): names that arrive after the drawing opened still
        // reach the window title.
        if changed && self.opened.get() {
            self.host.to_ui(ToUi::Names { app: names.0, object: names.1 })
        }
        Ok(())
    }
    fn Close(&self, option: &OLECLOSE) -> Result<()> {
        if *option != OLECLOSE_NOSAVE {
            self.take_edits();
            if self.dirty.get() {
                self.update_container();
            } else if !self.pictured.get() {
                self.send_picture();
            }
        }
        if self.opened.get() {
            self.host.to_ui(ToUi::Closed);
        }
        self.close_object();
        Ok(())
    }
    fn SetMoniker(&self, _: &OLEWHICHMK, _: Option<&IMoniker>) -> Result<()> {
        Ok(())
    }
    fn GetMoniker(&self, assign: &OLEGETMONIKER, which: &OLEWHICHMK) -> Result<IMoniker> {
        match self.site() {
            // SAFETY: COM call.
            Some(s) => unsafe { s.GetMoniker(*assign, *which) },
            None => Err(E_NOTIMPL.into()),
        }
    }
    fn InitFromData(&self, _: Option<&IDataObject>, _: BOOL, _: u32) -> Result<()> {
        Err(E_NOTIMPL.into())
    }
    fn GetClipboardData(&self, _: u32) -> Result<IDataObject> {
        Err(E_NOTIMPL.into())
    }
    fn DoVerb(&self, verb: i32, _: *const MSG, site: Option<&IOleClientSite>, _: i32, _: HWND, _: *const RECT) -> Result<()> {
        if self.site.borrow().is_none() {
            if let Some(s) = site {
                *self.site.borrow_mut() = Some(s.clone())
            }
        }
        match verb {
            v if v == OLEIVERB_HIDE.0 => {
                if self.shown.replace(false) {
                    self.host.to_ui(ToUi::Hide);
                    if let Some(s) = self.site() {
                        // SAFETY: COM call.
                        let _ = unsafe { s.OnShowWindow(false) };
                    }
                }
                Ok(())
            }
            v if v == OLEIVERB_DISCARDUNDOSTATE.0 => Ok(()),
            // Edit (0), Open (1), Show, Open, in-place requests: there is
            // no in-place editing, the drawing opens in Bondpaper's window.
            0 | 1 => {
                self.show();
                Ok(())
            }
            v if v < 0 => {
                self.show();
                Ok(())
            }
            _ => {
                self.show();
                Err(Error::from_hresult(OLEOBJ_S_INVALIDVERB))
            }
        }
    }
    fn EnumVerbs(&self) -> Result<IEnumOLEVERB> {
        Err(Error::from_hresult(OLE_S_USEREG))
    }
    fn Update(&self) -> Result<()> {
        Ok(())
    }
    fn IsUpToDate(&self) -> Result<()> {
        Ok(())
    }
    fn GetUserClassID(&self) -> Result<GUID> {
        Ok(clsid())
    }
    fn GetUserType(&self, form: &USERCLASSTYPE) -> Result<PWSTR> {
        co_string(match *form {
            // ChemDraw answers its full name for the short form too (R16-2,
            // E3); Office builds the "<name> Object" menu item from it.
            USERCLASSTYPE_SHORT => crate::ole_reg::SHORT_TYPE,
            USERCLASSTYPE_APPNAME => crate::ole_reg::APP_NAME,
            _ => crate::ole_reg::USER_TYPE,
        })
    }
    fn SetExtent(&self, aspect: DVASPECT, _: *const SIZE) -> Result<()> {
        // The drawing keeps its own size; the container scales the picture.
        if aspect.0 == ASPECT {
            Ok(())
        } else {
            Err(E_FAIL.into())
        }
    }
    fn GetExtent(&self, aspect: DVASPECT) -> Result<SIZE> {
        if aspect.0 != ASPECT {
            return Err(E_INVALIDARG.into());
        }
        let (cx, cy) = self.content.borrow().extent();
        Ok(SIZE { cx, cy })
    }
    fn Advise(&self, sink: Option<&IAdviseSink>) -> Result<u32> {
        let h = self.advise_holder()?;
        // SAFETY: COM call.
        let c = unsafe { h.Advise(sink) }?;
        if let Some(s) = sink {
            self.sinks.borrow_mut().push((c, s.clone()))
        }
        Ok(c)
    }
    fn Unadvise(&self, c: u32) -> Result<()> {
        let h = self.advise_holder()?;
        self.sinks.borrow_mut().retain(|s| s.0 != c);
        // SAFETY: COM call.
        unsafe { h.Unadvise(c) }
    }
    fn EnumAdvise(&self) -> Result<IEnumSTATDATA> {
        let h = self.advise_holder()?;
        // SAFETY: COM call.
        unsafe { h.EnumAdvise() }
    }
    fn GetMiscStatus(&self, _: DVASPECT) -> Result<OLEMISC> {
        Ok(OLEMISC(0))
    }
    fn SetColorScheme(&self, _: *const LOGPALETTE) -> Result<()> {
        Err(E_NOTIMPL.into())
    }
}

impl IDataObject_Impl for Server_Impl {
    fn GetData(&self, f: *const FORMATETC) -> Result<STGMEDIUM> {
        if f.is_null() {
            return Err(E_INVALIDARG.into());
        }
        // SAFETY: checked non-null; COM passes a valid FORMATETC.
        self.render(unsafe { &*f })
    }
    fn GetDataHere(&self, _: *const FORMATETC, _: *mut STGMEDIUM) -> Result<()> {
        Err(DV_E_FORMATETC.into())
    }
    fn QueryGetData(&self, f: *const FORMATETC) -> HRESULT {
        if f.is_null() {
            return E_INVALIDARG;
        }
        // SAFETY: checked non-null.
        Server::query(unsafe { &*f })
    }
    fn GetCanonicalFormatEtc(&self, fin: *const FORMATETC, fout: *mut FORMATETC) -> HRESULT {
        if fin.is_null() || fout.is_null() {
            return E_INVALIDARG;
        }
        // SAFETY: both checked non-null.
        unsafe {
            *fout = *fin;
            (*fout).ptd = std::ptr::null_mut();
        }
        DATA_S_SAMEFORMATETC
    }
    fn SetData(&self, f: *const FORMATETC, m: *const STGMEDIUM, release: BOOL) -> Result<()> {
        if f.is_null() || m.is_null() {
            return Err(E_INVALIDARG.into());
        }
        // SAFETY: both checked non-null; a released medium is freed once.
        unsafe {
            let (f, med) = (&*f, &*m);
            let result = if f.cfFormat == cf_cdx() && med.tymed == TYMED_HGLOBAL.0 as u32 {
                let bytes = global_bytes(med.u.hGlobal);
                Content::from_bytes(&bytes).map_err(fail).map(|c| {
                    let doc = c.doc.clone();
                    *self.content.borrow_mut() = c;
                    self.dirty.set(true);
                    self.pictured.set(false);
                    if self.opened.get() {
                        let (app, object) = self.names.borrow().clone();
                        self.host.to_ui(ToUi::Open { doc: Box::new(doc), app, object })
                    }
                })
            } else {
                Err(DV_E_FORMATETC.into())
            };
            if release.as_bool() {
                ReleaseStgMedium(m as *mut STGMEDIUM)
            }
            result
        }
    }
    fn EnumFormatEtc(&self, dir: u32) -> Result<IEnumFORMATETC> {
        Ok(FormatEnum::boxed(Server::formats(dir)))
    }
    fn DAdvise(&self, f: *const FORMATETC, advf: u32, sink: Option<&IAdviseSink>) -> Result<u32> {
        let h = self.data_holder()?;
        // SAFETY: COM call; with ADVF_PRIMEFIRST the holder calls GetData.
        unsafe { h.Advise(&self.me_data(), f, advf, sink) }
    }
    fn DUnadvise(&self, c: u32) -> Result<()> {
        match self.data_advise.borrow().clone() {
            // SAFETY: COM call.
            Some(h) => unsafe { h.Unadvise(c) },
            None => Err(OLE_E_NOCONNECTION.into()),
        }
    }
    fn EnumDAdvise(&self) -> Result<IEnumSTATDATA> {
        match self.data_advise.borrow().clone() {
            // SAFETY: COM call.
            Some(h) => unsafe { h.EnumAdvise() },
            None => Err(Error::from_hresult(OLE_E_ADVISENOTSUPPORTED)),
        }
    }
}

impl IPersist_Impl for Server_Impl {
    fn GetClassID(&self) -> Result<GUID> {
        Ok(clsid())
    }
}
impl IPersistStorage_Impl for Server_Impl {
    fn IsDirty(&self) -> HRESULT {
        if self.dirty.get() || self.host.has_edits() {
            S_OK
        } else {
            S_FALSE
        }
    }
    fn InitNew(&self, stg: Option<&IStorage>) -> Result<()> {
        let stg = stg.ok_or(Error::from(E_INVALIDARG))?;
        *self.storage.borrow_mut() = Some(stg.clone());
        *self.content.borrow_mut() = Content::new(Default::default());
        self.dirty.set(true);
        Ok(())
    }
    fn Load(&self, stg: Option<&IStorage>) -> Result<()> {
        let stg = stg.ok_or(Error::from(E_INVALIDARG))?;
        let bytes = read_storage(stg)?;
        let c = Content::from_bytes(&bytes).map_err(fail)?;
        *self.content.borrow_mut() = c;
        *self.storage.borrow_mut() = Some(stg.clone());
        self.dirty.set(false);
        Ok(())
    }
    fn Save(&self, stg: Option<&IStorage>, _same: BOOL) -> Result<()> {
        let stg = stg.ok_or(Error::from(E_INVALIDARG))?;
        self.take_edits();
        let cdx = self.content.borrow().cdx.clone();
        write_storage(stg, &cdx)?;
        // R16-2 (E2): a save the container started on its own (Ctrl+S in
        // Word while the window has unsent edits) also refreshes the
        // picture, as File ▸ Update does; otherwise the stored drawing and
        // the cached picture would disagree for good.
        if !self.pictured.get() {
            self.send_picture()
        }
        Ok(())
    }
    fn SaveCompleted(&self, new: Option<&IStorage>) -> Result<()> {
        if let Some(s) = new {
            *self.storage.borrow_mut() = Some(s.clone())
        }
        self.dirty.set(false);
        if let Some(h) = self.advise.borrow().clone() {
            // SAFETY: COM call.
            let _ = unsafe { h.SendOnSave() };
        }
        Ok(())
    }
    fn HandsOffStorage(&self) -> Result<()> {
        self.storage.borrow_mut().take();
        Ok(())
    }
}

// ----------------------------------------------------------- server thread

thread_local! {
    /// The live object of this server thread (cleared by its Drop).
    static LIVE: Cell<Option<*const Server>> = const { Cell::new(None) };
    static QUIT: Cell<bool> = const { Cell::new(false) };
    static LOCKS: Cell<i32> = const { Cell::new(0) };
}

/// Runs `f` on the live object while holding a reference to it.
fn with_live(f: impl FnOnce(&Server_Impl)) {
    let Some(p) = LIVE.with(|l| l.get()) else { return };
    // SAFETY: LIVE is cleared in Server::drop, so `p` points to a live
    // object inside its ComObject; `keep` holds a reference while `f` runs.
    unsafe {
        let imp = <Server_Impl as IUnknownImpl>::from_inner_ref(&*p);
        let keep = imp.to_object();
        f(imp);
        drop(keep)
    }
}

#[implement(IClassFactory)]
struct Factory;
impl IClassFactory_Impl for Factory_Impl {
    fn CreateInstance(&self, outer: Option<&IUnknown>, riid: *const GUID, out: *mut *mut core::ffi::c_void) -> Result<()> {
        if outer.is_some() {
            return Err(CLASS_E_NOAGGREGATION.into());
        }
        if out.is_null() || riid.is_null() {
            return Err(E_POINTER.into());
        }
        let obj = ComObject::new(Server::new(Box::new(Bridge)));
        LIVE.with(|l| l.set(Some(obj.get() as *const Server)));
        let unk: IUnknown = obj.to_interface();
        // SAFETY: COM out parameters checked above.
        unsafe { unk.query(riid, out).ok() }
    }
    fn LockServer(&self, lock: BOOL) -> Result<()> {
        LOCKS.with(|l| l.set(l.get() + if lock.as_bool() { 1 } else { -1 }));
        Ok(())
    }
}

const WM_WAKE: u32 = WM_APP + 0x3b;

/// Wakes the server thread's message loop.
pub fn wake(thread: u32) {
    if thread != 0 {
        // SAFETY: posting a message to a thread id; failure is harmless
        // (the loop also polls on a timer).
        unsafe {
            let _ = PostThreadMessageW(thread, WM_WAKE, WPARAM(0), LPARAM(0));
        }
    }
}

fn drain() {
    for r in ole::take_requests() {
        match r {
            ToCom::Update => with_live(|s| s.update_container()),
            ToCom::UserClosed => {
                with_live(|s| s.user_closed());
            }
        }
        ole::finished()
    }
}

/// Registers the class factory and serves COM calls until the object is
/// gone (`-Embedding`).
pub fn spawn_server() {
    std::thread::Builder::new()
        .name("ole-server".into())
        .spawn(serve)
        .ok();
}
fn serve() {
    // SAFETY: OLE setup, class registration (in this process only, not in
    // the registry) and a standard message loop on this thread.
    unsafe {
        if OleInitialize(None).is_err() {
            ole::with(|s| s.thread = 0);
            return;
        }
        let factory: IClassFactory = Factory.into();
        let cookie = match CoRegisterClassObject(&clsid(), &factory, CLSCTX_LOCAL_SERVER, REGCLS_SINGLEUSE) {
            Ok(c) => c,
            Err(_) => {
                OleUninitialize();
                return;
            }
        };
        ole::with(|s| s.thread = GetCurrentThreadId());
        let timer = SetTimer(None, 0, 250, None);
        let mut msg = MSG::default();
        loop {
            drain();
            if QUIT.with(|q| q.get()) && LOCKS.with(|l| l.get()) <= 0 && LIVE.with(|l| l.get()).is_none() {
                break;
            }
            if !GetMessageW(&mut msg, None, 0, 0).as_bool() {
                break;
            }
            if msg.message != WM_WAKE {
                let _ = TranslateMessage(&msg);
                DispatchMessageW(&msg);
            }
        }
        let _ = KillTimer(None, timer);
        let _ = CoRevokeClassObject(cookie);
        drain();
        ole::with(|s| s.thread = 0);
        let c = ole::with(|s| s.ctx.clone());
        ole::finished();
        OleUninitialize();
        if let Some(c) = c {
            c.request_repaint()
        }
    }
}

// -------------------------------------------------------------- clipboard

/// One clipboard format of [`ClipData`].
pub enum ClipItem {
    Bytes(Vec<u8>),
    Emf(Vec<u8>),
    /// A metafile picture (CF_METAFILEPICT) made from these EMF bytes.
    MfPict(Vec<u8>),
    /// An object storage holding this CDX ("Embed Source").
    Storage(Vec<u8>),
}
impl ClipItem {
    fn tymed(&self) -> TYMED {
        match self {
            ClipItem::Bytes(_) => TYMED_HGLOBAL,
            ClipItem::Emf(_) => TYMED_ENHMF,
            ClipItem::MfPict(_) => TYMED_MFPICT,
            ClipItem::Storage(_) => TYMED_ISTORAGE,
        }
    }
}

/// The data object Copy places on the OLE clipboard.
#[implement(IDataObject)]
pub struct ClipData {
    pub items: Vec<(u16, ClipItem)>,
}
impl ClipData {
    fn find(&self, f: &FORMATETC) -> std::result::Result<&ClipItem, HRESULT> {
        if f.dwAspect != ASPECT {
            return Err(DV_E_DVASPECT);
        }
        let mut seen = false;
        for (cf, item) in &self.items {
            if *cf == f.cfFormat {
                seen = true;
                if f.tymed & item.tymed().0 as u32 != 0 {
                    return Ok(item);
                }
            }
        }
        Err(if seen { DV_E_TYMED } else { DV_E_FORMATETC })
    }
}
impl IDataObject_Impl for ClipData_Impl {
    fn GetData(&self, f: *const FORMATETC) -> Result<STGMEDIUM> {
        if f.is_null() {
            return Err(E_INVALIDARG.into());
        }
        // SAFETY: checked non-null.
        match self.find(unsafe { &*f }).map_err(Error::from)? {
            ClipItem::Bytes(b) => medium_bytes(b),
            ClipItem::Emf(b) => medium_emf(b),
            ClipItem::MfPict(b) => medium_mfpict(b, ole::emf_extent(b)),
            ClipItem::Storage(cdx) => medium_storage(cdx),
        }
    }
    fn GetDataHere(&self, f: *const FORMATETC, m: *mut STGMEDIUM) -> Result<()> {
        if f.is_null() || m.is_null() {
            return Err(E_INVALIDARG.into());
        }
        // SAFETY: both checked non-null; the caller owns the storage.
        unsafe {
            match self.find(&*f).map_err(Error::from)? {
                ClipItem::Storage(cdx) if (*m).tymed == TYMED_ISTORAGE.0 as u32 => {
                    let stg = (*m).u.pstg.as_ref().ok_or(Error::from(E_INVALIDARG))?;
                    write_storage(stg, cdx)?;
                    stg.Commit(STGC_DEFAULT.0 as u32)
                }
                _ => Err(DV_E_FORMATETC.into()),
            }
        }
    }
    fn QueryGetData(&self, f: *const FORMATETC) -> HRESULT {
        if f.is_null() {
            return E_INVALIDARG;
        }
        // SAFETY: checked non-null.
        match self.find(unsafe { &*f }) {
            Ok(_) => S_OK,
            Err(e) => e,
        }
    }
    fn GetCanonicalFormatEtc(&self, fin: *const FORMATETC, fout: *mut FORMATETC) -> HRESULT {
        if fin.is_null() || fout.is_null() {
            return E_INVALIDARG;
        }
        // SAFETY: both checked non-null.
        unsafe {
            *fout = *fin;
            (*fout).ptd = std::ptr::null_mut();
        }
        DATA_S_SAMEFORMATETC
    }
    fn SetData(&self, _: *const FORMATETC, _: *const STGMEDIUM, _: BOOL) -> Result<()> {
        Err(E_NOTIMPL.into())
    }
    fn EnumFormatEtc(&self, dir: u32) -> Result<IEnumFORMATETC> {
        if dir != DATADIR_GET.0 as u32 {
            return Err(E_NOTIMPL.into());
        }
        Ok(FormatEnum::boxed(self.items.iter().map(|(cf, i)| fmt(*cf, i.tymed())).collect()))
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

/// The clipboard formats of a copy that offers an embedded object, in
/// order (R16-2, E4): Embed Source, Object Descriptor, then the plain
/// copy's formats in ChemDraw's order (CDX, MDLCT, EMF, metafile picture),
/// the bitmaps last, and the CDXML as plain text only when "Copy CDXML as
/// text" is on. With no plain text and the object first, Word's and
/// PowerPoint's plain Paste insert the Bondpaper Drawing object.
pub fn clip_items(p: &crate::clipboard::Payload) -> Vec<(u16, ClipItem)> {
    use crate::clipboard as cb;
    let mut out = vec![];
    if let (Some(cdx), Some(emf)) = (&p.cdx, &p.emf) {
        out.push((cf("Embed Source"), ClipItem::Storage(cdx.clone())));
        out.push((
            cf("Object Descriptor"),
            ClipItem::Bytes(ole::object_descriptor(ole::emf_extent(emf), crate::ole_reg::APP_NAME)),
        ));
    }
    if let Some(cdx) = &p.cdx {
        out.push((cf(cb::CDX_FORMAT), ClipItem::Bytes(cdx.clone())));
    }
    if let Some(mol) = &p.mol {
        out.push((cf(cb::MOL_FORMAT), ClipItem::Bytes(cb::mdlct(mol))));
    }
    if let Some(emf) = &p.emf {
        out.push((CF_ENHMETAFILE, ClipItem::Emf(emf.clone())));
        out.push((CF_METAFILEPICT, ClipItem::MfPict(emf.clone())));
    }
    if let Some((w, h, rgba)) = &p.image {
        out.push((CF_DIB, ClipItem::Bytes(cb::dib(*w, *h, rgba))));
        if let Some(png) = cb::png(*w, *h, rgba) {
            out.push((cf(cb::PNG_FORMAT), ClipItem::Bytes(png)));
        }
    }
    if p.text {
        let text: Vec<u8> = p.cdxml.encode_utf16().chain([0]).flat_map(|u| u.to_le_bytes()).collect();
        out.push((CF_UNICODETEXT, ClipItem::Bytes(text)));
    }
    out
}

/// Puts a copy on the OLE clipboard with an embedded object, and leaves
/// it there after Bondpaper exits (OleFlushClipboard).
pub fn write_clipboard(p: &crate::clipboard::Payload) -> std::result::Result<(), String> {
    let obj: IDataObject = ClipData { items: clip_items(p) }.into();
    // SAFETY: OLE clipboard calls on this (apartment) thread; the matching
    // OleUninitialize balances a successful OleInitialize.
    unsafe {
        let init = OleInitialize(None).is_ok();
        let r = OleSetClipboard(&obj).and_then(|_| OleFlushClipboard());
        if init {
            OleUninitialize()
        }
        r.map_err(|e| format!("Clipboard: {e}"))
    }
}

