//! Is a registration visible to Office? (R16-4, optional P3 diagnosis.)
//!
//! A program started from inside a packaged (MSIX) app, for example from a
//! terminal of such an app, runs in that package's container: its writes to
//! HKEY_CURRENT_USER\Software\Classes land in the package's private copy of
//! the registry. Bondpaper itself then reads its registration back fine, but
//! Word, PowerPoint and the COM service read the real registry and never see
//! the class (the window session of round 15 met exactly this: Insert ▸
//! Object had no Bondpaper Drawing and activation gave REGDB_E_CLASSNOTREG).
//!
//! `check` asks Windows whether this process has a package identity
//! (`GetCurrentPackageFullName`). It reads nothing from the registry, starts
//! nothing and writes nothing. (Asking the COM service directly with
//! `CoGetClassObject(CLSCTX_LOCAL_SERVER)` would start a second Bondpaper
//! as the server whenever the class *is* visible, so it is not used.)
//! `after_register` turns the result into the line the user reads after
//! "Register for me".

/// Where a registration made by this process ends up.
#[derive(Clone, Debug, PartialEq, Eq)]
pub enum Visibility {
    /// The real per-user registry: Office sees it.
    SystemWide,
    /// The private registry of the named package: Office does not see it.
    PrivateCopy(String),
}

/// The package this process runs in, if any (Windows only).
#[cfg(windows)]
fn package_name() -> Option<String> {
    #[link(name = "kernel32")]
    extern "system" {
        fn GetCurrentPackageFullName(len: *mut u32, name: *mut u16) -> i32;
    }
    const ERROR_INSUFFICIENT_BUFFER: i32 = 122;
    let mut len = 0u32;
    // SAFETY: a length query with a null buffer, then a buffer of the
    // returned length (in UTF-16 units, terminator included).
    unsafe {
        if GetCurrentPackageFullName(&mut len, std::ptr::null_mut()) != ERROR_INSUFFICIENT_BUFFER || len == 0 {
            // APPMODEL_ERROR_NO_PACKAGE (15700): an ordinary desktop process.
            return None;
        }
        let mut buf = vec![0u16; len as usize];
        if GetCurrentPackageFullName(&mut len, buf.as_mut_ptr()) != 0 {
            return Some(String::new());
        }
        let end = buf.iter().position(|&c| c == 0).unwrap_or(buf.len());
        Some(String::from_utf16_lossy(&buf[..end]))
    }
}
#[cfg(not(windows))]
fn package_name() -> Option<String> {
    None
}

/// Where this process's registry writes go.
pub fn check() -> Visibility {
    match package_name() {
        Some(p) => Visibility::PrivateCopy(p),
        None => Visibility::SystemWide,
    }
}

/// The package's family-style name for the message: the part before the
/// first underscore (`Vendor.App_1.2.3.0_x64__hash` → `Vendor.App`).
fn short(package: &str) -> &str {
    package.split('_').next().unwrap_or(package)
}

/// The status line after "Register for me": `line` as `office_notice`
/// produced it, with a warning when the registration went to a private copy.
pub fn after_register(line: String, v: &Visibility) -> String {
    match v {
        Visibility::PrivateCopy(p) if line.starts_with("Registered") => {
            let from = if short(p).is_empty() {
                "a packaged app".to_string()
            } else {
                format!("the packaged app {}", short(p))
            };
            format!(
                "Registered, but Word and PowerPoint will not see it: Bondpaper was started from {from}, \
                 whose registry is private. Start Bondpaper from the Start menu or Explorer and register \
                 again, or run bondpaper.exe --register in your own terminal."
            )
        }
        _ => line,
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn a_private_registration_is_reported_and_a_normal_one_is_not() {
        let ok = "Registered Bondpaper Drawing for this user: Office can now edit pasted drawings".to_string();
        assert_eq!(after_register(ok.clone(), &Visibility::SystemWide), ok);
        let pkg = Visibility::PrivateCopy("Vendor.App_1.2.3.0_x64__abcdef".into());
        let warned = after_register(ok.clone(), &pkg);
        assert!(warned.starts_with("Registered, but Word and PowerPoint will not see it"), "{warned}");
        assert!(warned.contains("Vendor.App,") && !warned.contains("abcdef"), "{warned}");
        assert!(warned.contains("--register"));
        assert!(after_register(ok, &Visibility::PrivateCopy(String::new())).contains("a packaged app"));
        // Failures and the other answers pass through unchanged.
        let failed = "Registration failed: access denied".to_string();
        assert_eq!(after_register(failed.clone(), &pkg), failed);
    }

    /// The check itself only asks Windows for the package name: it runs in
    /// tests, and a test runner started from a terminal is a desktop process
    /// unless that terminal belongs to a packaged app.
    #[test]
    fn the_check_runs_without_side_effects() {
        let v = check();
        if let Visibility::PrivateCopy(p) = &v {
            assert!(!p.contains('\0'));
        }
        assert_eq!(check(), v);
    }
}
