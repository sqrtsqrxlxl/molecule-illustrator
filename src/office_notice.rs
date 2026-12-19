//! One-time "Register for Office" notice (R9-4).
//!
//! Word and PowerPoint can open a pasted drawing in Bondpaper only while the
//! "Bondpaper Drawing" class is registered (`crate::ole_reg`). Nothing told
//! a new user that. Now the first copy in a session, on Windows, while the
//! class is not registered for this program, opens a small notice with three
//! answers:
//!
//! - Register for me: writes the per-user registration (HKEY_CURRENT_USER
//!   only) through the `Registry` trait. This is the only way the notice
//!   writes anything, and only on that click.
//! - Not now: closes the notice for this session; a later session asks once
//!   more.
//! - Don't ask again: closes it for good (`Prefs::office_notice_off`).
//!
//! The logic is in [`Notice`], which takes the registry, the server path and
//! the preferences as arguments, so the tests run it on `MemRegistry`. The
//! window uses the real `Hkcu`, which refuses writes in test builds anyway.
use crate::{
    editor::Editor,
    ole_reg::{self, Registry, Status},
    prefs::Prefs,
};
use eframe::egui::*;
use std::{path::Path, sync::Mutex};

/// The user's answer.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Answer {
    Register,
    NotNow,
    Never,
}

/// Session state of the notice.
#[derive(Clone, Debug, Default, PartialEq)]
pub struct Notice {
    /// The notice is on screen.
    pub open: bool,
    /// It was shown in this session (it appears at most once).
    pub asked: bool,
}

pub const QUESTION: &str = "Register Bondpaper so Word and PowerPoint can edit pasted drawings?";
pub const DETAIL: &str = "Registering adds Bondpaper Drawing for your Windows account only \
    (no administrator rights). Pasted drawings then open in Bondpaper on a double-click. \
    You can undo it in Preferences ▸ Open/Save.";

impl Notice {
    /// Called after a copy. Opens the notice when it applies: on Windows,
    /// not yet registered for this program, not switched off, and not
    /// already shown in this session. Returns true when it opened.
    pub fn after_copy(&mut self, windows: bool, status: &Status, never: bool) -> bool {
        let registered = matches!(status, Status::Registered { current: true, .. });
        if self.asked || !windows || registered || never {
            return false;
        }
        self.asked = true;
        self.open = true;
        true
    }
    /// Applies an answer. Only `Register` writes to `reg`; `Never` sets the
    /// preference. Returns the line for the status bar.
    pub fn answer(&mut self, a: Answer, reg: &mut dyn Registry, exe: &Path, prefs: &mut Prefs) -> String {
        self.open = false;
        match a {
            Answer::Register => match ole_reg::register(reg, exe) {
                Ok(()) => "Registered Bondpaper Drawing for this user: Office can now edit pasted drawings".into(),
                Err(e) => format!("Registration failed: {e} (try again from Preferences ▸ Open/Save)"),
            },
            Answer::NotNow => "Not registered. Preferences ▸ Open/Save can register Bondpaper later".into(),
            Answer::Never => {
                prefs.office_notice_off = true;
                "Not registered. You will not be asked again; Preferences ▸ Open/Save can register Bondpaper".into()
            }
        }
    }
}

static NOTICE: Mutex<Notice> = Mutex::new(Notice { open: false, asked: false });

fn state() -> std::sync::MutexGuard<'static, Notice> {
    NOTICE.lock().unwrap_or_else(|e| e.into_inner())
}

/// Hook in `Editor::copy_to_system`: `embedded` is true when the copy was
/// already an embedded object (so the class is registered).
pub fn copied(embedded: bool) {
    // Tests never read or write the machine's registry from here.
    if cfg!(test) || embedded || state().asked {
        return;
    }
    let never = crate::prefs::lookup(|p| p.office_notice_off);
    if never {
        return;
    }
    let status = ole_reg::current_status();
    state().after_copy(cfg!(windows), &status, never);
}

/// The notice window, drawn once per frame.
pub fn ui(e: &mut Editor, ctx: &Context) {
    if !state().open {
        return;
    }
    let mut answer = None;
    Window::new("Office embedding")
        .collapsible(false)
        .resizable(false)
        .anchor(Align2::RIGHT_BOTTOM, [-16., -40.])
        .default_width(360.)
        .show(ctx, |ui| {
            ui.set_max_width(360.);
            ui.strong(QUESTION);
            ui.add_space(4.);
            ui.label(DETAIL);
            ui.add_space(6.);
            ui.horizontal_wrapped(|ui| {
                if ui.button("Register for me").clicked() {
                    answer = Some(Answer::Register)
                }
                if ui.button("Not now").clicked() {
                    answer = Some(Answer::NotNow)
                }
                if ui.button("Don't ask again").clicked() {
                    answer = Some(Answer::Never)
                }
            });
        });
    if let Some(a) = answer {
        let exe = std::env::current_exe().unwrap_or_default();
        let mut p = crate::prefs::get();
        let mut line = state().answer(a, &mut ole_reg::Hkcu, &exe, &mut p);
        // R16-4: say so when the registration went to a packaged app's
        // private registry, where Office cannot see it.
        if a == Answer::Register {
            line = crate::reg_visibility::after_register(line, &crate::reg_visibility::check());
        }
        if p.office_notice_off {
            crate::prefs::set(|q| q.office_notice_off = true)
        }
        e.status = line;
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::ole_reg::MemRegistry;
    use std::path::PathBuf;

    fn exe() -> PathBuf {
        if cfg!(windows) {
            PathBuf::from(r"C:\Tools\Bondpaper\bondpaper.exe")
        } else {
            PathBuf::from("/opt/bondpaper/bondpaper")
        }
    }

    #[test]
    fn appears_once_and_never_writes_without_a_click() {
        let mut n = Notice::default();
        let mut reg = MemRegistry::default();
        let mut prefs = Prefs::default();
        // Not on Windows, or already registered, or switched off: nothing.
        assert!(!n.after_copy(false, &Status::NotRegistered, false));
        let here = Status::Registered { exe: exe(), current: true };
        assert!(!n.after_copy(true, &here, false));
        assert!(!n.after_copy(true, &Status::NotRegistered, true));
        assert!(!n.open && !n.asked);
        // The first copy opens it; the registry is untouched until a click.
        assert!(n.after_copy(true, &Status::NotRegistered, false));
        assert!(n.open);
        assert!(reg.keys.is_empty(), "showing the notice writes nothing");
        // Not now closes it and still writes nothing.
        let line = n.answer(Answer::NotNow, &mut reg, &exe(), &mut prefs);
        assert!(line.contains("Preferences"));
        assert!(!n.open);
        assert!(reg.keys.is_empty());
        assert!(!prefs.office_notice_off);
        // Later copies in the same session do not ask again.
        for _ in 0..5 {
            assert!(!n.after_copy(true, &Status::NotRegistered, false));
        }
        // A copy of another Bondpaper registered elsewhere still asks once.
        let other = Status::Registered { exe: PathBuf::from("old.exe"), current: false };
        assert!(Notice::default().after_copy(true, &other, false));
    }

    #[test]
    fn register_for_me_writes_the_per_user_class() {
        let mut n = Notice::default();
        let mut reg = MemRegistry::default();
        let mut prefs = Prefs::default();
        assert!(n.after_copy(true, &Status::NotRegistered, false));
        let line = n.answer(Answer::Register, &mut reg, &exe(), &mut prefs);
        assert!(line.starts_with("Registered"), "{line}");
        assert_eq!(ole_reg::status(&reg, &exe()), Status::Registered { exe: exe(), current: true });
        // Everything written is below HKCU\Software\Classes.
        assert!(!reg.keys.is_empty());
        let root = ole_reg::CLASSES.to_lowercase();
        assert!(reg.keys.keys().all(|k| k.starts_with(&root) || root.starts_with(k.as_str())), "{:?}", reg.keys.keys());
        // Registered now: no further notice in a new session either.
        let status = ole_reg::status(&reg, &exe());
        assert!(!Notice::default().after_copy(true, &status, false));
        // A relative path is refused and reported, not written.
        let mut reg = MemRegistry::default();
        let line = Notice::default().answer(Answer::Register, &mut reg, Path::new("bondpaper.exe"), &mut prefs);
        assert!(line.starts_with("Registration failed"));
        assert!(reg.keys.is_empty());
    }

    #[test]
    fn dont_ask_again_persists() {
        let mut n = Notice::default();
        let mut reg = MemRegistry::default();
        let mut prefs = Prefs::default();
        assert!(n.after_copy(true, &Status::NotRegistered, false));
        n.answer(Answer::Never, &mut reg, &exe(), &mut prefs);
        assert!(prefs.office_notice_off);
        assert!(reg.keys.is_empty());
        // Saved and loaded again (a new session): still off, so no notice.
        let dir = std::env::temp_dir().join(format!("bondpaper-r9p-notice-{}", std::process::id()));
        let path = dir.join("prefs.json");
        prefs.save_to(&path).unwrap();
        let back = Prefs::load_from(&path);
        let _ = std::fs::remove_dir_all(&dir);
        assert!(back.office_notice_off);
        assert!(!Notice::default().after_copy(true, &Status::NotRegistered, back.office_notice_off));
        // Preferences written before R9-4 load with the notice on.
        let mut v = serde_json::to_value(Prefs::default()).unwrap();
        assert!(v.as_object_mut().unwrap().remove("office_notice_off").is_some());
        let old: Prefs = serde_json::from_value(v).unwrap();
        assert!(!old.office_notice_off);
    }

    #[test]
    fn the_hook_does_nothing_in_tests_and_the_window_is_quiet_when_closed() {
        copied(false);
        assert!(!state().open);
        let ctx = Context::default();
        let mut e = Editor::default();
        let _ = ctx.run(RawInput::default(), |c| ui(&mut e, c));
        assert_eq!(e.status, "Ready");
    }
}
