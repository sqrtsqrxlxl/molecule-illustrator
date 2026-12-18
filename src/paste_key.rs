//! Ctrl+V when the clipboard holds no text (round 15, window check H1).
//!
//! The window library turns Ctrl+V into a paste event only when the
//! clipboard has text, and then drops the key press. ChemDraw's Copy puts
//! CDX, MDLCT, metafiles and SMILES on the clipboard but no plain text, so
//! Ctrl+V after a copy in ChemDraw reached nothing in Bondpaper. On Windows
//! the main window's procedure is chained ([`install`]) to note a V key
//! press; [`amend`] then adds the missing paste event to the next frame's
//! input when Ctrl (and not Alt) was held and no paste event came, and the
//! usual Paste (`Cmd::Paste`) reads the system clipboard's formats.
use eframe::egui::{Event, RawInput};
use std::sync::atomic::{AtomicU32, Ordering};

/// V key presses seen by the window procedure since the last frame.
static PRESSES: AtomicU32 = AtomicU32::new(0);

/// Notes a V key press (called from the window procedure).
pub fn note() {
    PRESSES.fetch_add(1, Ordering::Relaxed);
}
/// The V key presses noted since the last call.
pub fn take() -> u32 {
    PRESSES.swap(0, Ordering::Relaxed)
}

/// Adds one paste event to `raw` for `presses` V key presses when Ctrl was
/// held without Alt and the frame has no paste event (or V key event) of
/// its own. Returns whether it added one.
pub fn amend(raw: &mut RawInput, presses: u32) -> bool {
    let m = raw.modifiers;
    if presses == 0 || !(m.command || m.ctrl) || m.alt {
        return false;
    }
    let own = raw.events.iter().any(|e| match e {
        Event::Paste(_) => true,
        Event::Key { key, pressed: true, .. } => *key == eframe::egui::Key::V,
        _ => false,
    });
    if own {
        return false;
    }
    // Empty text: a text field pastes nothing, the canvas runs Paste.
    raw.events.push(Event::Paste(String::new()));
    true
}

/// Chains the main window's procedure once, to see V key presses.
#[cfg(all(windows, target_pointer_width = "64"))]
pub fn install(frame: &eframe::Frame) {
    use raw_window_handle::{HasWindowHandle, RawWindowHandle};
    use std::sync::atomic::AtomicIsize;
    use windows::Win32::Foundation::{HWND, LPARAM, LRESULT, WPARAM};
    use windows::Win32::UI::WindowsAndMessaging::{CallWindowProcW, SetWindowLongPtrW, GWLP_WNDPROC, WM_KEYDOWN};
    static OLD: AtomicIsize = AtomicIsize::new(0);
    unsafe extern "system" fn proc(hwnd: HWND, msg: u32, w: WPARAM, l: LPARAM) -> LRESULT {
        if msg == WM_KEYDOWN && w.0 == 0x56 {
            note()
        }
        let old = OLD.load(Ordering::Relaxed);
        // SAFETY: `old` is the procedure the window had before ours
        // (non-zero, set before ours was installed).
        let old: windows::Win32::UI::WindowsAndMessaging::WNDPROC = unsafe { std::mem::transmute::<isize, windows::Win32::UI::WindowsAndMessaging::WNDPROC>(old) };
        // SAFETY: forwarding the message unchanged to the previous procedure.
        unsafe { CallWindowProcW(old, hwnd, msg, w, l) }
    }
    if OLD.load(Ordering::Relaxed) != 0 {
        return;
    }
    let Ok(handle) = frame.window_handle() else { return };
    let RawWindowHandle::Win32(win) = handle.as_raw() else { return };
    let hwnd = HWND(win.hwnd.get() as *mut core::ffi::c_void);
    // SAFETY: the window belongs to this (UI) thread; the old procedure is
    // stored before ours can run, because messages for this window are
    // only dispatched on this thread.
    unsafe {
        let old = SetWindowLongPtrW(hwnd, GWLP_WNDPROC, proc as *const () as usize as isize);
        if old == 0 {
            return;
        }
        OLD.store(old, Ordering::Relaxed);
    }
}
#[cfg(not(all(windows, target_pointer_width = "64")))]
pub fn install(_: &eframe::Frame) {}
