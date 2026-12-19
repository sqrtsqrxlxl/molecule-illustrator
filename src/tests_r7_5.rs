//! R7-5: the OLE server and the embedded-object clipboard, exercised the
//! way Word and PowerPoint drive them (Insert ▸ Object, double-click,
//! Update, Close, Paste), with in-process test doubles for the container's
//! client site and advise sink. Nothing here touches the registry or the
//! desktop clipboard.
use crate::model::Doc;
use crate::ole::{Content, ToUi};
use crate::ole_com::*;
use crate::ole_com::{CF_DIB, CF_ENHMETAFILE, CF_METAFILEPICT, CF_UNICODETEXT};
use std::{cell::RefCell, rc::Rc};
use windows::{
    core::*,
    Win32::{
        Foundation::*,
        Graphics::Gdi::*,
        System::{
            Com::{
                Marshal::{CoMarshalInterface, CoUnmarshalInterface},
                StructuredStorage::*,
                *,
            },
            Ole::*,
        },
        UI::WindowsAndMessaging::*,
    },
};

/// OLE on this test thread.
struct Ole;
impl Ole {
    fn init() -> Self {
        // SAFETY: balanced by Drop on the same thread.
        unsafe { OleInitialize(None).unwrap() };
        Ole
    }
}
impl Drop for Ole {
    fn drop(&mut self) {
        // SAFETY: matches `init`.
        unsafe { OleUninitialize() }
    }
}

#[derive(Default)]
struct HostLog {
    ui: Vec<ToUi>,
    edits: Option<Doc>,
    released: bool,
    /// Threads the object called the window from.
    threads: Vec<u32>,
}
struct TestHost(Rc<RefCell<HostLog>>);
impl Host for TestHost {
    fn to_ui(&self, m: ToUi) {
        let mut l = self.0.borrow_mut();
        l.ui.push(m);
        // SAFETY: thread id query.
        l.threads.push(unsafe { windows::Win32::System::Threading::GetCurrentThreadId() })
    }
    fn take_edits(&self) -> Option<Doc> {
        self.0.borrow_mut().edits.take()
    }
    fn has_edits(&self) -> bool {
        self.0.borrow().edits.is_some()
    }
    fn released(&self) {
        self.0.borrow_mut().released = true
    }
}

#[derive(Default)]
struct SiteLog {
    saves: u32,
    show_object: u32,
    shown: Vec<bool>,
}
/// A container's client site: SaveObject saves the object into the
/// container's storage, as Word does.
#[implement(IOleClientSite)]
struct Site {
    log: Rc<RefCell<SiteLog>>,
    object: RefCell<Option<IPersistStorage>>,
    stg: IStorage,
}
impl IOleClientSite_Impl for Site_Impl {
    fn SaveObject(&self) -> Result<()> {
        let o = self.object.borrow().clone().ok_or(Error::from(E_FAIL))?;
        // SAFETY: COM calls on the test object.
        unsafe {
            o.Save(&self.stg, true)?;
            o.SaveCompleted(None)?;
        }
        self.log.borrow_mut().saves += 1;
        Ok(())
    }
    fn GetMoniker(&self, _: &OLEGETMONIKER, _: &OLEWHICHMK) -> Result<IMoniker> {
        Err(E_NOTIMPL.into())
    }
    fn GetContainer(&self) -> Result<IOleContainer> {
        Err(E_NOINTERFACE.into())
    }
    fn ShowObject(&self) -> Result<()> {
        self.log.borrow_mut().show_object += 1;
        Ok(())
    }
    fn OnShowWindow(&self, show: BOOL) -> Result<()> {
        self.log.borrow_mut().shown.push(show.as_bool());
        Ok(())
    }
    fn RequestNewObjectLayout(&self) -> Result<()> {
        Err(E_NOTIMPL.into())
    }
}

#[derive(Default)]
struct SinkLog {
    /// EMF bytes received through OnDataChange.
    pictures: Vec<Vec<u8>>,
    closes: u32,
    saves: u32,
}
/// The container's cache: records pictures and notifications.
#[implement(IAdviseSink)]
struct Sink(Rc<RefCell<SinkLog>>);
impl IAdviseSink_Impl for Sink_Impl {
    fn OnDataChange(&self, f: *const FORMATETC, m: *const STGMEDIUM) {
        // SAFETY: the holder passes valid pointers for the call.
        unsafe {
            if f.is_null() || m.is_null() || (*m).tymed != TYMED_ENHMF.0 as u32 {
                return;
            }
            self.0.borrow_mut().pictures.push(emf_bytes((*m).u.hEnhMetaFile));
        }
    }
    fn OnViewChange(&self, _: u32, _: i32) {}
    fn OnRename(&self, _: Option<&IMoniker>) {}
    fn OnSave(&self) {
        self.0.borrow_mut().saves += 1
    }
    fn OnClose(&self) {
        self.0.borrow_mut().closes += 1
    }
}

fn emf_bytes(h: HENHMETAFILE) -> Vec<u8> {
    // SAFETY: size query, then a buffer of that size.
    unsafe {
        let n = GetEnhMetaFileBits(h, None);
        let mut b = vec![0u8; n as usize];
        GetEnhMetaFileBits(h, Some(&mut b));
        b
    }
}
fn content_fmt(cf: u16, tymed: TYMED) -> FORMATETC {
    FORMATETC {
        cfFormat: cf,
        ptd: std::ptr::null_mut(),
        dwAspect: DVASPECT_CONTENT.0,
        lindex: -1,
        tymed: tymed.0 as u32,
    }
}
/// The CDX inside an EMF picture's comment.
fn cdx_in(emf: &[u8]) -> Option<Vec<u8>> {
    match crate::emf::embed::extract(emf) {
        Some(crate::emf::embed::Embedded::Cdx(c)) => Some(c),
        _ => None,
    }
}

struct Fixture {
    obj: ComObject<Server>,
    host: Rc<RefCell<HostLog>>,
    site_log: Rc<RefCell<SiteLog>>,
    sink: Rc<RefCell<SinkLog>>,
    stg: IStorage,
    ole: IOleObject,
    data: IDataObject,
    persist: IPersistStorage,
}
impl Fixture {
    /// A server object connected the way a container connects it.
    fn new(load: Option<&IStorage>) -> Self {
        let host = Rc::new(RefCell::new(HostLog::default()));
        let obj = ComObject::new(Server::new(Box::new(TestHost(host.clone()))));
        let ole: IOleObject = obj.to_interface();
        let data: IDataObject = obj.to_interface();
        let persist: IPersistStorage = obj.to_interface();
        let stg = match load {
            Some(s) => s.clone(),
            None => memory_storage().unwrap().1,
        };
        let site_log = Rc::new(RefCell::new(SiteLog::default()));
        let site: IOleClientSite = Site {
            log: site_log.clone(),
            object: RefCell::new(Some(persist.clone())),
            stg: stg.clone(),
        }
        .into();
        let sink = Rc::new(RefCell::new(SinkLog::default()));
        let s: IAdviseSink = Sink(sink.clone()).into();
        // SAFETY: COM calls on the test object.
        unsafe {
            match load {
                Some(_) => persist.Load(&stg).unwrap(),
                None => persist.InitNew(&stg).unwrap(),
            }
            ole.SetClientSite(&site).unwrap();
            ole.SetHostNames(w!("Microsoft Word"), w!("Report.docx")).unwrap();
            ole.Advise(&s).unwrap();
            data.DAdvise(&content_fmt(CF_ENHMETAFILE, TYMED_ENHMF), 0, &s).unwrap();
        }
        Self {
            obj,
            host,
            site_log,
            sink,
            stg,
            ole,
            data,
            persist,
        }
    }
    fn imp(&self) -> &Server_Impl {
        // SAFETY: the object lives in `self.obj`.
        unsafe { <Server_Impl as IUnknownImpl>::from_inner_ref(self.obj.get()) }
    }
    fn edit(&self, smiles: &str) -> Doc {
        let d = Doc::from_smiles(smiles).unwrap();
        self.host.borrow_mut().edits = Some(d.clone());
        d
    }
    fn stored(&self) -> Content {
        Content::from_bytes(&read_storage(&self.stg).unwrap()).unwrap()
    }
}

#[test]
fn storage_round_trip_and_embed_source_docfile() {
    let _o = Ole::init();
    let d = Doc::from_smiles("O=C(O)c1ccccc1O").unwrap();
    let cdx = d.to_cdx().unwrap();
    let (_lb, stg) = memory_storage().unwrap();
    write_storage(&stg, &cdx).unwrap();
    assert_eq!(read_storage(&stg).unwrap(), cdx);
    // SAFETY: plain OLE reads of our storage.
    unsafe { assert_eq!(ReadClassStg(&stg).unwrap(), clsid()) };
    let bytes = docfile(&cdx).unwrap();
    assert_eq!(&bytes[..8], &[0xD0, 0xCF, 0x11, 0xE0, 0xA1, 0xB1, 0x1A, 0xE1], "compound file");
    let back = open_docfile(&bytes).unwrap();
    assert_eq!(read_storage(&back).unwrap(), cdx);
    // SAFETY: as above.
    unsafe { assert_eq!(ReadClassStg(&back).unwrap(), clsid()) };
    // A storage without the stream does not load.
    let (_lb2, empty) = memory_storage().unwrap();
    assert!(read_storage(&empty).is_err());
}

/// Insert ▸ Object ▸ Bondpaper Drawing: a new object opens empty in the
/// window; Update writes the drawing and its picture back.
#[test]
fn insert_object_edit_and_update() {
    let _o = Ole::init();
    let f = Fixture::new(None);
    // SAFETY: COM calls on the test object.
    unsafe {
        assert_eq!(f.persist.IsDirty(), S_OK, "a new object is unsaved");
        f.ole.DoVerb(OLEIVERB_SHOW.0, std::ptr::null(), None, 0, None, std::ptr::null()).unwrap();
    }
    {
        let h = f.host.borrow();
        match &h.ui[..] {
            [ToUi::Open { doc, app, object }, ToUi::Show] => {
                assert!(doc.atoms.is_empty());
                assert_eq!(app, "Microsoft Word");
                assert_eq!(object, "Report.docx");
            }
            other => panic!("{other:?}"),
        }
        let s = f.site_log.borrow();
        assert_eq!(s.show_object, 1);
        assert_eq!(s.shown, vec![true]);
    }
    // The user draws aspirin and chooses File ▸ Update Word.
    let d = f.edit("CC(=O)Oc1ccccc1C(=O)O");
    f.imp().update_container();
    assert_eq!(f.site_log.borrow().saves, 1, "the container saved the object");
    let stored = f.stored();
    assert_eq!(stored.doc.atoms.len(), d.atoms.len());
    assert_eq!(stored.doc.bonds.len(), d.bonds.len());
    // The container's cache got the new picture, and it is this drawing.
    {
        let sink = f.sink.borrow();
        let pic = sink.pictures.last().expect("picture sent to the cache");
        let raw = read_storage(&f.stg).unwrap();
        assert_eq!(raw, f.imp().content().cdx, "the storage holds the drawing's CDX");
        assert_eq!(cdx_in(pic).unwrap(), raw, "the EMF matches the drawing");
        assert_eq!(sink.saves, 1);
    }
    // SAFETY: COM calls on the test object.
    unsafe {
        assert_eq!(f.persist.IsDirty(), S_FALSE);
        let size = f.ole.GetExtent(DVASPECT_CONTENT).unwrap();
        assert_eq!((size.cx, size.cy), stored.extent());
        assert!(size.cx > 500 && size.cy > 500);
    }
    // Editing again and updating replaces both.
    f.edit("c1ccncc1");
    f.imp().update_container();
    assert_eq!(f.stored().doc.atoms.len(), 6);
    assert_eq!(f.site_log.borrow().saves, 2);
    // Closing the window right after an Update saves nothing again; it
    // hides the hatching, closes and disconnects.
    f.imp().user_closed();
    assert_eq!(f.site_log.borrow().saves, 2);
    assert_eq!(f.site_log.borrow().shown, vec![true, false]);
    assert_eq!(f.sink.borrow().closes, 1);
}

/// Double-click an embedded drawing: it loads from the container's storage
/// and opens in the window; the container closing the object saves the
/// pending edits first.
#[test]
fn double_click_edit_and_container_close() {
    let _o = Ole::init();
    let (_lb, stg) = memory_storage().unwrap();
    let first = Doc::from_smiles("CCO").unwrap();
    write_storage(&stg, &first.to_cdx().unwrap()).unwrap();
    let f = Fixture::new(Some(&stg));
    // SAFETY: COM calls on the test object.
    unsafe {
        assert_eq!(f.persist.IsDirty(), S_FALSE, "a loaded object is clean");
        f.ole.DoVerb(OLEIVERB_PRIMARY.0, std::ptr::null(), None, 0, None, std::ptr::null()).unwrap();
    }
    match &f.host.borrow().ui[0] {
        ToUi::Open { doc, .. } => assert_eq!(doc.atoms.len(), first.atoms.len()),
        other => panic!("{other:?}"),
    }
    // A second Edit only shows the window again.
    // SAFETY: as above.
    unsafe { f.ole.DoVerb(0, std::ptr::null(), None, 0, None, std::ptr::null()).unwrap() };
    assert_eq!(f.host.borrow().ui.iter().filter(|m| matches!(m, ToUi::Open { .. })).count(), 1);
    // The user edits; the container is saved while the window is open.
    let d = f.edit("CC(C)O");
    // SAFETY: as above.
    unsafe {
        assert_eq!(f.persist.IsDirty(), S_OK, "the window's edits count");
        f.persist.Save(&f.stg, true).unwrap();
        f.persist.SaveCompleted(None).unwrap();
    }
    assert_eq!(f.stored().doc.atoms.len(), d.atoms.len());
    // More edits, then Word closes the document: the object saves them.
    f.edit("CC(C)(C)O");
    // SAFETY: as above.
    unsafe { f.ole.Close(OLECLOSE_SAVEIFDIRTY).unwrap() };
    assert_eq!(f.stored().doc.atoms.len(), 5);
    assert!(f.host.borrow().ui.contains(&ToUi::Closed));
    assert_eq!(f.sink.borrow().closes, 1);
    // A verb outside the list still opens the drawing but says so.
    let g = Fixture::new(Some(&stg));
    // SAFETY: as above.
    // (Raw vtable call: the wrapper folds success codes into Ok.)
    let r = unsafe {
        (Interface::vtable(&g.ole).DoVerb)(
            g.ole.as_raw(),
            7,
            std::ptr::null(),
            std::ptr::null_mut(),
            0,
            HWND::default(),
            std::ptr::null(),
        )
    };
    assert_eq!(r, OLEOBJ_S_INVALIDVERB);
    assert!(g.host.borrow().ui.contains(&ToUi::Show));
    // Once the container closes it and releases the last reference, the
    // window is told.
    let host = g.host.clone();
    // SAFETY: as above.
    unsafe { g.ole.Close(OLECLOSE_NOSAVE).unwrap() };
    assert!(!host.borrow().released);
    drop(g);
    assert!(host.borrow().released);
}

#[test]
fn data_formats_and_object_queries() {
    let _o = Ole::init();
    let f = Fixture::new(None);
    let d = f.edit("c1ccc2ccccc2c1");
    f.imp().update_container();
    let cdx = d.to_cdx().unwrap();
    // SAFETY: COM calls; every returned medium is released.
    unsafe {
        let mut m = f.data.GetData(&content_fmt(CF_ENHMETAFILE, TYMED_ENHMF)).unwrap();
        assert_eq!(cdx_in(&emf_bytes(m.u.hEnhMetaFile)).unwrap().len(), cdx.len());
        ReleaseStgMedium(&mut m);
        let mut m = f.data.GetData(&content_fmt(CF_METAFILEPICT, TYMED_MFPICT)).unwrap();
        assert_eq!(m.tymed, TYMED_MFPICT.0 as u32);
        let pict = global_bytes(HGLOBAL(m.u.hMetaFilePict));
        let i = |k: usize| i32::from_le_bytes(pict[k..k + 4].try_into().unwrap());
        assert_eq!(i(0), MM_ANISOTROPIC.0);
        assert_eq!((i(4), i(8)), f.imp().content().extent());
        ReleaseStgMedium(&mut m);
        // "Any picture" (a cache created with OLERENDER_DRAW) gets the EMF.
        let mut m = f.data.GetData(&content_fmt(0, TYMED_ENHMF)).unwrap();
        assert_eq!(m.tymed, TYMED_ENHMF.0 as u32);
        ReleaseStgMedium(&mut m);
        let mut m = f.data.GetData(&content_fmt(cf_cdx(), TYMED_HGLOBAL)).unwrap();
        let got = global_bytes(m.u.hGlobal);
        assert_eq!(&got[..cdx.len()], &cdx[..]);
        ReleaseStgMedium(&mut m);

        assert_eq!(f.data.QueryGetData(&content_fmt(CF_ENHMETAFILE, TYMED_ENHMF)), S_OK);
        assert_eq!(f.data.QueryGetData(&content_fmt(CF_ENHMETAFILE, TYMED_HGLOBAL)), DV_E_TYMED);
        assert_eq!(f.data.QueryGetData(&content_fmt(CF_UNICODETEXT, TYMED_HGLOBAL)), DV_E_FORMATETC);
        let mut icon = content_fmt(CF_ENHMETAFILE, TYMED_ENHMF);
        icon.dwAspect = DVASPECT_ICON.0;
        assert_eq!(f.data.QueryGetData(&icon), DV_E_DVASPECT);

        let e = f.data.EnumFormatEtc(DATADIR_GET.0 as u32).unwrap();
        let mut got = [FORMATETC::default(); 5];
        let mut n = 0;
        let _ = e.Next(&mut got, Some(&mut n));
        assert_eq!(n, 3);
        assert_eq!(got[0].cfFormat, CF_ENHMETAFILE);

        let mut out = FORMATETC::default();
        assert_eq!(
            f.data.GetCanonicalFormatEtc(&content_fmt(CF_ENHMETAFILE, TYMED_ENHMF), &mut out),
            DATA_S_SAMEFORMATETC
        );

        let name = f.ole.GetUserType(USERCLASSTYPE_FULL).unwrap();
        assert_eq!(name.to_string().unwrap(), "Bondpaper Drawing");
        CoTaskMemFree(Some(name.0 as *const _));
        let name = f.ole.GetUserType(USERCLASSTYPE_APPNAME).unwrap();
        assert_eq!(name.to_string().unwrap(), "Bondpaper");
        CoTaskMemFree(Some(name.0 as *const _));
        assert_eq!(f.ole.GetUserClassID().unwrap(), clsid());
        assert_eq!(f.persist.GetClassID().unwrap(), clsid());
        // Verbs and formats otherwise come from the registry entries.
        let mut verbs = std::ptr::null_mut();
        assert_eq!((Interface::vtable(&f.ole).EnumVerbs)(f.ole.as_raw(), &mut verbs), OLE_S_USEREG);

        // SetData with CDX replaces the drawing.
        let pyr = Doc::from_smiles("c1cc[nH]c1").unwrap().to_cdx().unwrap();
        let m = STGMEDIUM {
            tymed: TYMED_HGLOBAL.0 as u32,
            u: STGMEDIUM_0 { hGlobal: hglobal(&pyr).unwrap() },
            pUnkForRelease: std::mem::ManuallyDrop::new(None),
        };
        f.data.SetData(&content_fmt(cf_cdx(), TYMED_HGLOBAL), &m, true).unwrap();
        assert_eq!(f.imp().content().doc.atoms.len(), 5);
    }
}

/// Word and PowerPoint call the server from another process. Here the
/// object lives on an apartment thread of its own and is marshalled with
/// the cross-process context, so every call goes through COM's standard
/// proxies and stubs (the media are copied as they would be between
/// processes) and runs on the server thread.
#[test]
fn server_works_through_cross_process_marshalling() {
    struct SendPtr(*mut core::ffi::c_void);
    // SAFETY: a marshalled stream pointer handed to exactly one thread.
    unsafe impl Send for SendPtr {}
    let (tx, rx) = std::sync::mpsc::channel::<SendPtr>();
    let (done_tx, done_rx) = std::sync::mpsc::channel::<()>();
    let server = std::thread::spawn(move || {
        let _o = Ole::init();
        // SAFETY: thread id query.
        let me = unsafe { windows::Win32::System::Threading::GetCurrentThreadId() };
        let host = Rc::new(RefCell::new(HostLog::default()));
        let obj: IOleObject = ComObject::new(Server::new(Box::new(TestHost(host.clone())))).into_interface();
        // SAFETY: marshals the interface as for another process; the
        // message loop serves its calls until the client is done.
        unsafe {
            let s = CreateStreamOnHGlobal(HGLOBAL::default(), true).unwrap();
            CoMarshalInterface(&s, &IOleObject::IID, &obj, MSHCTX_LOCAL.0 as u32, None, MSHLFLAGS_NORMAL.0 as u32).unwrap();
            s.Seek(0, STREAM_SEEK_SET, None).unwrap();
            tx.send(SendPtr(s.into_raw())).unwrap();
            let mut msg = MSG::default();
            loop {
                while PeekMessageW(&mut msg, None, 0, 0, PM_REMOVE).as_bool() {
                    let _ = TranslateMessage(&msg);
                    DispatchMessageW(&msg);
                }
                if done_rx.try_recv().is_ok() {
                    break;
                }
                std::thread::sleep(std::time::Duration::from_millis(1));
            }
        }
        drop(obj);
        let h = host.borrow();
        let opened = h.ui.iter().any(|m| matches!(m, ToUi::Open { .. })) && h.threads.iter().all(|&t| t == me);
        (me, opened, h.released)
    });
    // SAFETY: client apartment; every interface is released before the
    // server is told to stop, and the server ends before CoUninitialize.
    unsafe {
        CoInitializeEx(None, COINIT_MULTITHREADED).unwrap();
        {
            let stream = IStream::from_raw(rx.recv().unwrap().0);
            let ole: IOleObject = CoUnmarshalInterface(&stream).unwrap();
            drop(stream);
            let persist: IPersistStorage = ole.cast().unwrap();
            let data: IDataObject = ole.cast().unwrap();
            let (_lb, stg) = memory_storage().unwrap();
            let first = Doc::from_smiles("CC(=O)O").unwrap();
            write_storage(&stg, &first.to_cdx().unwrap()).unwrap();
            persist.Load(&stg).unwrap();
            assert_eq!(persist.GetClassID().unwrap(), clsid());
            let size = ole.GetExtent(DVASPECT_CONTENT).unwrap();
            assert!(size.cx > 0 && size.cy > 0);
            let mut m = data.GetData(&content_fmt(CF_ENHMETAFILE, TYMED_ENHMF)).unwrap();
            let pic = emf_bytes(m.u.hEnhMetaFile);
            assert_eq!(cdx_in(&pic).map(|c| Doc::from_cdx(&c).unwrap().atoms.len()), Some(4));
            ReleaseStgMedium(&mut m);
            let mut m = data.GetData(&content_fmt(CF_METAFILEPICT, TYMED_MFPICT)).unwrap();
            ReleaseStgMedium(&mut m);
            let mut m = data.GetData(&content_fmt(cf_cdx(), TYMED_HGLOBAL)).unwrap();
            assert!(global_bytes(m.u.hGlobal).starts_with(b"VjCD"));
            ReleaseStgMedium(&mut m);
            let name = ole.GetUserType(USERCLASSTYPE_FULL).unwrap();
            assert_eq!(name.to_string().unwrap(), "Bondpaper Drawing");
            CoTaskMemFree(Some(name.0 as *const _));
            ole.DoVerb(0, std::ptr::null(), None, 0, None, std::ptr::null()).unwrap();
            let (_lb2, copy) = memory_storage().unwrap();
            persist.Save(&copy, false).unwrap();
            persist.SaveCompleted(None).unwrap();
            assert_eq!(read_storage(&copy).unwrap(), first.to_cdx().unwrap());
            ole.Close(OLECLOSE_NOSAVE).unwrap();
            // Close disconnects the container's proxies, so the object can go.
            assert_eq!(persist.HandsOffStorage().err().map(|e| e.code()), Some(RPC_E_DISCONNECTED));
        }
        done_tx.send(()).unwrap();
        let (server_thread, opened, released) = server.join().unwrap();
        assert_ne!(server_thread, windows::Win32::System::Threading::GetCurrentThreadId());
        assert!(opened, "DoVerb reached the window from the server thread");
        assert!(released, "the object was freed on its own thread");
        CoUninitialize();
    }
}

/// A copy offers Embed Source and Object Descriptor first, then every
/// format of a plain copy; OLE builds an embedded object from it the way
/// Office's Paste does, with the picture cached, without starting
/// Bondpaper.
#[test]
fn clipboard_object_pastes_as_an_embedded_drawing() {
    let _o = Ole::init();
    let d = Doc::from_smiles("Cn1cnc2c1c(=O)n(C)c(=O)n2C").unwrap();
    let p = crate::clipboard::payload(&d, true, true);
    let items = clip_items(&p);
    assert_eq!(items[0].0, cf("Embed Source"));
    assert_eq!(items[1].0, cf("Object Descriptor"));
    let rest: Vec<u16> = items[2..].iter().map(|i| i.0).collect();
    for f in [cf_cdx(), CF_ENHMETAFILE, CF_METAFILEPICT, CF_DIB] {
        assert!(rest.contains(&f), "{f}");
    }
    // R16-2: no CDXML on plain text unless the preference asks for it.
    assert!(!rest.contains(&CF_UNICODETEXT));
    let obj: IDataObject = ClipData { items }.into();
    let cdx = p.cdx.clone().unwrap();
    // SAFETY: COM calls on our data object; media are released.
    unsafe {
        let es = content_fmt(cf("Embed Source"), TYMED_ISTORAGE);
        assert_eq!(obj.QueryGetData(&es), S_OK);
        let mut m = obj.GetData(&es).unwrap();
        let stg = (*m.u.pstg).clone().unwrap();
        assert_eq!(read_storage(&stg).unwrap(), cdx);
        assert_eq!(ReadClassStg(&stg).unwrap(), clsid());
        drop(stg);
        ReleaseStgMedium(&mut m);
        // GetDataHere into the caller's storage (how OleFlushClipboard
        // renders it).
        let (_lb, mine) = memory_storage().unwrap();
        let mut here = STGMEDIUM {
            tymed: TYMED_ISTORAGE.0 as u32,
            u: STGMEDIUM_0 { pstg: std::mem::ManuallyDrop::new(Some(mine.clone())) },
            pUnkForRelease: std::mem::ManuallyDrop::new(None),
        };
        obj.GetDataHere(&es, &mut here).unwrap();
        std::mem::ManuallyDrop::drop(&mut here.u.pstg);
        assert_eq!(read_storage(&mine).unwrap(), cdx);
        let mut m = obj.GetData(&content_fmt(cf("Object Descriptor"), TYMED_HGLOBAL)).unwrap();
        let od = global_bytes(m.u.hGlobal);
        assert_eq!(&od[4..20], &crate::ole::clsid_bytes()[..]);
        ReleaseStgMedium(&mut m);
        let mut m = obj.GetData(&content_fmt(CF_ENHMETAFILE, TYMED_ENHMF)).unwrap();
        assert_eq!(cdx_in(&emf_bytes(m.u.hEnhMetaFile)).unwrap(), cdx);
        ReleaseStgMedium(&mut m);
        assert_eq!(obj.QueryGetData(&content_fmt(cf("Embed Source"), TYMED_HGLOBAL)), DV_E_TYMED);
        assert_eq!(obj.QueryGetData(&content_fmt(cf("Link Source"), TYMED_ISTREAM)), DV_E_FORMATETC);

        // What Word's Paste does with it.
        let (_lb, dest) = memory_storage().unwrap();
        let mut out = std::ptr::null_mut();
        OleCreateFromData(&obj, &IOleObject::IID, OLERENDER_DRAW, std::ptr::null(), None, &dest, &mut out).unwrap();
        let pasted = IOleObject::from_raw(out);
        assert_eq!(pasted.GetUserClassID().unwrap(), clsid());
        // The pasted object's picture comes from the cache, so the
        // container shows it without running Bondpaper.
        let cached: IDataObject = pasted.cast().unwrap();
        let mut m = cached.GetData(&content_fmt(CF_ENHMETAFILE, TYMED_ENHMF)).unwrap();
        assert_eq!(cdx_in(&emf_bytes(m.u.hEnhMetaFile)).unwrap(), cdx);
        ReleaseStgMedium(&mut m);
        let ps: IPersistStorage = pasted.cast().unwrap();
        OleSave(&ps, &dest, true).unwrap();
        ps.SaveCompleted(None).unwrap();
        assert_eq!(read_storage(&dest).unwrap(), cdx, "the container stores the CDX");
        drop(ps);
        drop(cached);
        drop(pasted);
        // Reopened later, the stored object loads in Bondpaper.
        let f = Fixture::new(Some(&dest));
        assert_eq!(f.imp().content().doc.atoms.len(), d.atoms.len());
    }
}

/// Closing the window with edits that were never sent with Update still
/// puts them in the document.
#[test]
fn closing_the_window_sends_unsent_edits() {
    let _o = Ole::init();
    let (_lb, stg) = memory_storage().unwrap();
    write_storage(&stg, &Doc::from_smiles("C").unwrap().to_cdx().unwrap()).unwrap();
    let f = Fixture::new(Some(&stg));
    // SAFETY: COM call on the test object.
    unsafe { f.ole.DoVerb(0, std::ptr::null(), None, 0, None, std::ptr::null()).unwrap() };
    f.edit("C1CCCCC1");
    f.imp().user_closed();
    assert_eq!(f.site_log.borrow().saves, 1);
    assert_eq!(f.stored().doc.atoms.len(), 6);
    assert_eq!(cdx_in(f.sink.borrow().pictures.last().unwrap()).unwrap(), read_storage(&f.stg).unwrap());
    assert_eq!(f.sink.borrow().closes, 1);
    // Requests after the close change nothing.
    f.edit("CC");
    f.imp().update_container();
    assert_eq!(f.site_log.borrow().saves, 1);
}
