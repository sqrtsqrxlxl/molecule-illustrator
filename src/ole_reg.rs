//! Per-user registration of the "Bondpaper Drawing" OLE class (R7-5).
//!
//! Office lists a class under Insert ▸ Object and can start its server for
//! double-click editing only when the class is in the registry. Bondpaper
//! writes it under HKEY_CURRENT_USER\Software\Classes (no administrator
//! rights, nothing system-wide), and only when the user asks: the
//! Preferences ▸ Open/Save buttons or `bondpaper --register` /
//! `--unregister`. The key list and both operations are written against the
//! [`Registry`] trait, so the tests run them on [`MemRegistry`] and never
//! touch the real registry; the HKCU implementation refuses to write in test
//! builds.
use std::path::{Path, PathBuf};

/// Class id of "Bondpaper Drawing" (generated for Bondpaper).
pub const CLSID: &str = "{6B1D9F3E-4C2A-4E8B-9A57-2F0C3D8E5B71}";
/// The same id as numbers, for COM.
pub const CLSID_PARTS: (u32, u16, u16, [u8; 8]) =
    (0x6B1D_9F3E, 0x4C2A, 0x4E8B, [0x9A, 0x57, 0x2F, 0x0C, 0x3D, 0x8E, 0x5B, 0x71]);
pub const PROGID: &str = "Bondpaper.Drawing.1";
pub const PROGID_ANY: &str = "Bondpaper.Drawing";
/// Full user type name (Insert ▸ Object list, Word's Edit menu).
pub const USER_TYPE: &str = "Bondpaper Drawing";
/// Short user type (`AuxUserType\2`, `USERCLASSTYPE_SHORT`). ChemDraw
/// registers its full name here, and Office builds the "<name> Object"
/// context-menu item from it, so Bondpaper does the same (R16-2, E3).
pub const SHORT_TYPE: &str = USER_TYPE;
pub const APP_NAME: &str = "Bondpaper";
/// Registry root of per-user classes, relative to HKEY_CURRENT_USER.
pub const CLASSES: &str = r"Software\Classes";

/// The registry operations registration needs; keys are relative to
/// HKEY_CURRENT_USER and `None` names the default value.
pub trait Registry {
    /// Sets a string value, creating the key and its parents.
    fn set(&mut self, key: &str, name: Option<&str>, value: &str) -> Result<(), String>;
    /// Creates an empty key.
    fn create(&mut self, key: &str) -> Result<(), String>;
    fn get(&self, key: &str, name: Option<&str>) -> Option<String>;
    fn exists(&self, key: &str) -> bool;
    /// Deletes a key with everything below it; a missing key is not an error.
    fn delete_tree(&mut self, key: &str) -> Result<(), String>;
}

/// One registry entry: key, value name (None = default value) and value.
/// A `None` value is an empty key (such as `Insertable`).
#[derive(Clone, Debug, PartialEq)]
pub struct Entry {
    pub key: String,
    pub name: Option<&'static str>,
    pub value: Option<String>,
}

fn clsid_key() -> String {
    format!(r"{CLASSES}\CLSID\{CLSID}")
}

/// Everything `register` writes for the server at `exe`.
pub fn entries(exe: &Path) -> Vec<Entry> {
    let exe = exe.display().to_string();
    let c = clsid_key();
    let v = |key: String, name: Option<&'static str>, value: &str| Entry {
        key,
        name,
        value: Some(value.to_string()),
    };
    let empty = |key: String| Entry {
        key,
        name: None,
        value: None,
    };
    vec![
        v(c.clone(), None, USER_TYPE),
        v(format!(r"{c}\ProgID"), None, PROGID),
        v(format!(r"{c}\VersionIndependentProgID"), None, PROGID_ANY),
        // COM appends " -Embedding" when it starts the server.
        v(format!(r"{c}\LocalServer32"), None, &format!("\"{exe}\"")),
        // The OLE default handler draws the cached picture while the server
        // is not running.
        v(format!(r"{c}\InprocHandler32"), None, "ole32.dll"),
        empty(format!(r"{c}\Insertable")),
        v(format!(r"{c}\DefaultIcon"), None, &format!("{exe},0")),
        // Short type = full name and the application name, as ChemDraw
        // registers them (R16-2, E3).
        v(format!(r"{c}\AuxUserType\2"), None, SHORT_TYPE),
        v(format!(r"{c}\AuxUserType\3"), None, APP_NAME),
        v(format!(r"{c}\MiscStatus"), None, "0"),
        // name, menu flags, verb flags (2 = show on the container's menu).
        v(format!(r"{c}\Verb\0"), None, "&Edit,0,2"),
        v(format!(r"{c}\Verb\1"), None, "&Open,0,2"),
        // format, aspect (1 = content), medium, direction (1 get, 2 set).
        v(format!(r"{c}\DataFormats\GetSet\0"), None, "14,1,64,1"),
        v(format!(r"{c}\DataFormats\GetSet\1"), None, "3,1,32,1"),
        v(
            format!(r"{c}\DataFormats\GetSet\2"),
            None,
            &format!("{},1,1,3", crate::clipboard::CDX_FORMAT),
        ),
        v(format!(r"{CLASSES}\{PROGID}"), None, USER_TYPE),
        v(format!(r"{CLASSES}\{PROGID}\CLSID"), None, CLSID),
        empty(format!(r"{CLASSES}\{PROGID}\Insertable")),
        v(format!(r"{CLASSES}\{PROGID_ANY}"), None, USER_TYPE),
        v(format!(r"{CLASSES}\{PROGID_ANY}\CLSID"), None, CLSID),
        v(format!(r"{CLASSES}\{PROGID_ANY}\CurVer"), None, PROGID),
    ]
}

/// Writes the class for the server at `exe` (replacing an older one).
pub fn register(reg: &mut dyn Registry, exe: &Path) -> Result<(), String> {
    if !exe.is_absolute() {
        return Err(format!("The server path must be absolute: {}", exe.display()));
    }
    // Stale verbs or formats of an older version go first.
    reg.delete_tree(&clsid_key())?;
    for e in entries(exe) {
        match &e.value {
            Some(v) => reg.set(&e.key, e.name, v)?,
            None => reg.create(&e.key)?,
        }
    }
    Ok(())
}

/// Removes the class. Program ids are removed only while they still point to
/// Bondpaper's class id. Returns how many keys were removed.
pub fn unregister(reg: &mut dyn Registry) -> Result<usize, String> {
    let mut n = 0;
    let c = clsid_key();
    if reg.exists(&c) {
        reg.delete_tree(&c)?;
        n += 1
    }
    for p in [PROGID, PROGID_ANY] {
        let key = format!(r"{CLASSES}\{p}");
        let ours = reg
            .get(&format!(r"{key}\CLSID"), None)
            .is_some_and(|v| v.eq_ignore_ascii_case(CLSID));
        if reg.exists(&key) && ours {
            reg.delete_tree(&key)?;
            n += 1
        }
    }
    Ok(n)
}

/// What the registry says about the class.
#[derive(Clone, Debug, PartialEq)]
pub enum Status {
    NotRegistered,
    /// Registered for `exe`; `current` when that is this program.
    Registered { exe: PathBuf, current: bool },
}

/// The server path of a LocalServer32 value: quoted, or up to the first
/// switch.
pub fn server_path(value: &str) -> PathBuf {
    let v = value.trim();
    let path = if let Some(rest) = v.strip_prefix('"') {
        rest.split('"').next().unwrap_or_default()
    } else {
        v.split(" -").next().unwrap_or(v).split(" /").next().unwrap_or(v).trim()
    };
    PathBuf::from(path)
}

pub fn status(reg: &dyn Registry, exe: &Path) -> Status {
    match reg.get(&format!(r"{}\LocalServer32", clsid_key()), None) {
        None => Status::NotRegistered,
        Some(v) => {
            let path = server_path(&v);
            let current = path.to_string_lossy().eq_ignore_ascii_case(&exe.to_string_lossy());
            Status::Registered { exe: path, current }
        }
    }
}

/// One line for Preferences.
pub fn describe(s: &Status) -> String {
    match s {
        Status::NotRegistered => "Not registered: Office does not list Bondpaper Drawing.".into(),
        Status::Registered { current: true, .. } => {
            "Registered for this user: Insert ▸ Object lists Bondpaper Drawing.".into()
        }
        Status::Registered { exe, .. } => format!(
            "Registered for another copy ({}). Register again to use this one.",
            exe.display()
        ),
    }
}

/// Command-line switches handled before the window opens.
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum Cli {
    Register { quiet: bool },
    Unregister { quiet: bool },
    /// Started by COM to serve an embedded object.
    Embedding,
}

fn is_switch(a: &str, names: &[&str]) -> bool {
    let a = a.trim_start_matches(['-', '/']).to_ascii_lowercase();
    names.contains(&a.as_str())
}

/// Reads the registration and embedding switches (`--register`,
/// `/RegServer`, `--unregister`, `/UnregServer`, `-Embedding`, plus
/// `--quiet`/`/s`).
pub fn parse(args: &[String]) -> Option<Cli> {
    let quiet = args.iter().any(|a| is_switch(a, &["quiet", "s", "silent"]));
    if args.iter().any(|a| is_switch(a, &["register", "regserver"])) {
        Some(Cli::Register { quiet })
    } else if args.iter().any(|a| is_switch(a, &["unregister", "unregserver"])) {
        Some(Cli::Unregister { quiet })
    } else if args.iter().any(|a| is_switch(a, &["embedding", "automation"])) {
        Some(Cli::Embedding)
    } else {
        None
    }
}

/// True for an argument that is one of the switches above, so it is not
/// opened as a file.
pub fn is_cli_switch(a: &str) -> bool {
    (a.starts_with('-') || a.starts_with('/') && !a[1..].contains(['/', '\\', '.']))
        && is_switch(
            a,
            &[
                "register",
                "regserver",
                "unregister",
                "unregserver",
                "embedding",
                "automation",
                "quiet",
                "s",
                "silent",
            ],
        )
}

/// Registers this program for the current user (Preferences button and
/// `--register`).
pub fn register_current_user() -> Result<String, String> {
    let exe = std::env::current_exe().map_err(|e| e.to_string())?;
    let mut reg = Hkcu;
    register(&mut reg, &exe)?;
    Ok(format!("Registered Bondpaper Drawing for this user ({})", exe.display()))
}
pub fn unregister_current_user() -> Result<String, String> {
    let n = unregister(&mut Hkcu)?;
    Ok(if n == 0 {
        "Bondpaper Drawing was not registered".into()
    } else {
        "Removed the Bondpaper Drawing registration for this user".into()
    })
}
/// Registration of the class for this program (reads the registry only).
pub fn current_status() -> Status {
    let exe = std::env::current_exe().unwrap_or_default();
    status(&Hkcu, &exe)
}
/// Copies offer an embedded object only while the class is registered for
/// this program; otherwise Office could not edit what it pastes.
pub fn offer_embed() -> bool {
    !cfg!(test) && matches!(current_status(), Status::Registered { current: true, .. })
}

/// Runs `--register`/`--unregister` and returns the exit code.
pub fn run(cli: Cli) -> i32 {
    let (result, quiet) = match cli {
        Cli::Register { quiet } => (register_current_user(), quiet),
        Cli::Unregister { quiet } => (unregister_current_user(), quiet),
        Cli::Embedding => return 0,
    };
    let (code, text) = cli_outcome(cli, result, &crate::reg_visibility::check());
    if !quiet {
        message_box(&text, code != 0)
    }
    code
}

/// Exit code and message of a command-line (un)registration. A
/// registration made from inside a packaged app's container (the case
/// `reg_visibility` explains) says that Office will not see it, as the
/// Preferences button does (review of round 16: `--register` run from such
/// an app's terminal reported plain success).
fn cli_outcome(cli: Cli, result: Result<String, String>, v: &crate::reg_visibility::Visibility) -> (i32, String) {
    match result {
        Ok(t) if matches!(cli, Cli::Register { .. }) => (0, crate::reg_visibility::after_register(t, v)),
        Ok(t) => (0, t),
        Err(e) => (1, format!("Bondpaper registration failed: {e}")),
    }
}

#[cfg(windows)]
fn message_box(text: &str, error: bool) {
    use windows::{core::HSTRING, Win32::UI::WindowsAndMessaging::*};
    let style = if error { MB_ICONERROR } else { MB_ICONINFORMATION };
    // SAFETY: both strings live across the call; no owner window.
    unsafe {
        MessageBoxW(None, &HSTRING::from(text), &HSTRING::from("Bondpaper"), MB_OK | style);
    }
}
#[cfg(not(windows))]
fn message_box(text: &str, _error: bool) {
    eprintln!("{text}")
}

/// HKEY_CURRENT_USER. Writes are refused in test builds, so no test can
/// change the machine's registry.
pub struct Hkcu;

#[cfg(windows)]
mod hkcu {
    use super::Hkcu;
    use windows::{
        core::{HSTRING, PCWSTR},
        Win32::{Foundation::*, System::Registry::*},
    };
    fn name_arg(name: Option<&str>) -> (Option<HSTRING>, PCWSTR) {
        match name {
            Some(n) => {
                let h = HSTRING::from(n);
                let p = PCWSTR(h.as_ptr());
                (Some(h), p)
            }
            None => (None, PCWSTR::null()),
        }
    }
    struct Key(HKEY);
    impl Drop for Key {
        fn drop(&mut self) {
            // SAFETY: the handle came from RegOpenKeyExW/RegCreateKeyExW.
            unsafe {
                let _ = RegCloseKey(self.0);
            }
        }
    }
    fn open(key: &str) -> Option<Key> {
        let mut h = HKEY::default();
        // SAFETY: `h` receives the opened key; the path outlives the call.
        let r = unsafe { RegOpenKeyExW(HKEY_CURRENT_USER, &HSTRING::from(key), 0, KEY_READ, &mut h) };
        (r == ERROR_SUCCESS).then_some(Key(h))
    }
    fn create(key: &str) -> Result<Key, String> {
        if cfg!(test) {
            return Err("registry writes are disabled in tests".into());
        }
        let mut h = HKEY::default();
        // SAFETY: plain per-user key creation; `h` receives the key.
        let r = unsafe {
            RegCreateKeyExW(
                HKEY_CURRENT_USER,
                &HSTRING::from(key),
                0,
                PCWSTR::null(),
                REG_OPTION_NON_VOLATILE,
                KEY_WRITE | KEY_READ,
                None,
                &mut h,
                None,
            )
        };
        if r == ERROR_SUCCESS {
            Ok(Key(h))
        } else {
            Err(format!("cannot create HKCU\\{key} (error {})", r.0))
        }
    }
    impl super::Registry for Hkcu {
        fn set(&mut self, key: &str, name: Option<&str>, value: &str) -> Result<(), String> {
            let k = create(key)?;
            let (_keep, n) = name_arg(name);
            let wide: Vec<u8> = value
                .encode_utf16()
                .chain([0])
                .flat_map(|u| u.to_le_bytes())
                .collect();
            // SAFETY: `wide` is a NUL-terminated UTF-16 string as bytes.
            let r = unsafe { RegSetValueExW(k.0, n, 0, REG_SZ, Some(&wide)) };
            if r == ERROR_SUCCESS {
                Ok(())
            } else {
                Err(format!("cannot write HKCU\\{key} (error {})", r.0))
            }
        }
        fn create(&mut self, key: &str) -> Result<(), String> {
            create(key).map(|_| ())
        }
        fn get(&self, key: &str, name: Option<&str>) -> Option<String> {
            let k = open(key)?;
            let (_keep, n) = name_arg(name);
            let mut size = 0u32;
            let mut ty = REG_VALUE_TYPE::default();
            // SAFETY: first call asks for the size only.
            let r = unsafe { RegQueryValueExW(k.0, n, None, Some(&mut ty), None, Some(&mut size)) };
            if r != ERROR_SUCCESS || (ty != REG_SZ && ty != REG_EXPAND_SZ) {
                return None;
            }
            let mut buf = vec![0u16; size as usize / 2 + 1];
            let mut bytes = (buf.len() * 2) as u32;
            // SAFETY: `buf` holds `bytes` bytes.
            let r = unsafe {
                RegQueryValueExW(k.0, n, None, None, Some(buf.as_mut_ptr() as *mut u8), Some(&mut bytes))
            };
            if r != ERROR_SUCCESS {
                return None;
            }
            let len = (bytes as usize / 2).min(buf.len());
            let s = String::from_utf16_lossy(&buf[..len]);
            Some(s.trim_end_matches('\0').to_string())
        }
        fn exists(&self, key: &str) -> bool {
            open(key).is_some()
        }
        fn delete_tree(&mut self, key: &str) -> Result<(), String> {
            if cfg!(test) {
                return Err("registry writes are disabled in tests".into());
            }
            // SAFETY: deletes one per-user key below HKCU\Software\Classes.
            let r = unsafe { RegDeleteTreeW(HKEY_CURRENT_USER, &HSTRING::from(key)) };
            if r == ERROR_SUCCESS || r == ERROR_FILE_NOT_FOUND {
                Ok(())
            } else {
                Err(format!("cannot delete HKCU\\{key} (error {})", r.0))
            }
        }
    }
}
#[cfg(not(windows))]
impl Registry for Hkcu {
    fn set(&mut self, _: &str, _: Option<&str>, _: &str) -> Result<(), String> {
        Err("OLE registration needs Windows".into())
    }
    fn create(&mut self, _: &str) -> Result<(), String> {
        Err("OLE registration needs Windows".into())
    }
    fn get(&self, _: &str, _: Option<&str>) -> Option<String> {
        None
    }
    fn exists(&self, _: &str) -> bool {
        false
    }
    fn delete_tree(&mut self, _: &str) -> Result<(), String> {
        Err("OLE registration needs Windows".into())
    }
}

/// In-memory registry for tests: key (lower case) → value name → value.
#[cfg(test)]
#[derive(Default, Debug)]
pub struct MemRegistry {
    pub keys: std::collections::BTreeMap<String, std::collections::BTreeMap<String, String>>,
}
#[cfg(test)]
impl Registry for MemRegistry {
    fn set(&mut self, key: &str, name: Option<&str>, value: &str) -> Result<(), String> {
        self.create(key)?;
        self.keys
            .get_mut(&key.to_lowercase())
            .unwrap()
            .insert(name.unwrap_or("").to_lowercase(), value.into());
        Ok(())
    }
    fn create(&mut self, key: &str) -> Result<(), String> {
        // Parents exist implicitly, as in the real registry.
        let mut at = String::new();
        for part in key.split('\\') {
            if !at.is_empty() {
                at.push('\\')
            }
            at += &part.to_lowercase();
            self.keys.entry(at.clone()).or_default();
        }
        Ok(())
    }
    fn get(&self, key: &str, name: Option<&str>) -> Option<String> {
        self.keys
            .get(&key.to_lowercase())?
            .get(&name.unwrap_or("").to_lowercase())
            .cloned()
    }
    fn exists(&self, key: &str) -> bool {
        self.keys.contains_key(&key.to_lowercase())
    }
    fn delete_tree(&mut self, key: &str) -> Result<(), String> {
        let k = key.to_lowercase();
        let below = format!("{k}\\");
        self.keys.retain(|x, _| *x != k && !x.starts_with(&below));
        Ok(())
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn exe() -> PathBuf {
        PathBuf::from(r"C:\Tools\Bondpaper\bondpaper.exe")
    }

    #[test]
    fn register_writes_an_insertable_local_server() {
        let mut r = MemRegistry::default();
        register(&mut r, &exe()).unwrap();
        let c = format!(r"Software\Classes\CLSID\{CLSID}");
        assert_eq!(r.get(&c, None).as_deref(), Some("Bondpaper Drawing"));
        assert_eq!(
            r.get(&format!(r"{c}\LocalServer32"), None).as_deref(),
            Some(r#""C:\Tools\Bondpaper\bondpaper.exe""#)
        );
        assert_eq!(r.get(&format!(r"{c}\InprocHandler32"), None).as_deref(), Some("ole32.dll"));
        assert!(r.exists(&format!(r"{c}\Insertable")));
        assert!(r.exists(r"Software\Classes\Bondpaper.Drawing.1\Insertable"));
        assert_eq!(r.get(&format!(r"{c}\Verb\0"), None).as_deref(), Some("&Edit,0,2"));
        assert_eq!(
            r.get(r"software\classes\bondpaper.drawing\curver", None).as_deref(),
            Some(PROGID)
        );
        assert_eq!(r.get(r"Software\Classes\Bondpaper.Drawing.1\CLSID", None).as_deref(), Some(CLSID));
        // Every entry lies below HKCU\Software\Classes: nothing machine-wide.
        for e in entries(&exe()) {
            assert!(e.key.starts_with(r"Software\Classes\"), "{}", e.key)
        }
        assert_eq!(
            status(&r, &exe()),
            Status::Registered {
                exe: exe(),
                current: true
            }
        );
        let other = PathBuf::from(r"D:\old\bondpaper.exe");
        assert!(matches!(status(&r, &other), Status::Registered { current: false, .. }));
        assert!(register(&mut r, Path::new("bondpaper.exe")).is_err());
    }

    #[test]
    fn registering_again_replaces_stale_entries() {
        let mut r = MemRegistry::default();
        let c = format!(r"Software\Classes\CLSID\{CLSID}");
        r.set(&format!(r"{c}\Verb\7"), None, "&Old,0,2").unwrap();
        r.set(r"Software\Classes\Unrelated", None, "keep").unwrap();
        register(&mut r, &exe()).unwrap();
        assert!(!r.exists(&format!(r"{c}\Verb\7")));
        assert_eq!(r.get(r"Software\Classes\Unrelated", None).as_deref(), Some("keep"));
    }

    #[test]
    fn unregister_removes_only_bondpaper_keys() {
        let mut r = MemRegistry::default();
        r.set(r"Software\Classes\Other.Thing", None, "x").unwrap();
        r.set(r"Software\Classes\CLSID\{00000000-0000-0000-0000-000000000001}", None, "x")
            .unwrap();
        register(&mut r, &exe()).unwrap();
        assert_eq!(unregister(&mut r).unwrap(), 3);
        assert_eq!(status(&r, &exe()), Status::NotRegistered);
        assert!(!r.exists(r"Software\Classes\Bondpaper.Drawing"));
        assert!(!r.exists(r"Software\Classes\Bondpaper.Drawing.1"));
        assert!(r.exists(r"Software\Classes\Other.Thing"));
        assert!(r.exists(r"Software\Classes\CLSID\{00000000-0000-0000-0000-000000000001}"));
        assert_eq!(unregister(&mut r).unwrap(), 0);
        // A program id taken over by another class is left alone.
        r.set(r"Software\Classes\Bondpaper.Drawing\CLSID", None, "{11111111-0000-0000-0000-000000000000}")
            .unwrap();
        assert_eq!(unregister(&mut r).unwrap(), 0);
        assert!(r.exists(r"Software\Classes\Bondpaper.Drawing"));
    }

    #[test]
    fn command_line_switches() {
        let a = |v: &[&str]| v.iter().map(|s| s.to_string()).collect::<Vec<_>>();
        assert_eq!(parse(&a(&["--register"])), Some(Cli::Register { quiet: false }));
        assert_eq!(parse(&a(&["/RegServer", "/s"])), Some(Cli::Register { quiet: true }));
        assert_eq!(parse(&a(&["--unregister", "--quiet"])), Some(Cli::Unregister { quiet: true }));
        assert_eq!(parse(&a(&["-UnregServer"])), Some(Cli::Unregister { quiet: false }));
        assert_eq!(parse(&a(&["-Embedding"])), Some(Cli::Embedding));
        assert_eq!(parse(&a(&["/Embedding"])), Some(Cli::Embedding));
        assert_eq!(parse(&a(&["drawing.cdx"])), None);
        assert!(is_cli_switch("-Embedding"));
        assert!(is_cli_switch("/Embedding"));
        assert!(!is_cli_switch("/home/me/s"));
        assert!(!is_cli_switch("C:/x/register.cdx"));
        assert!(!is_cli_switch("register"));
    }

    #[test]
    fn server_path_reads_quoted_and_bare_values() {
        assert_eq!(server_path(r#""C:\A B\bp.exe" -Embedding"#), PathBuf::from(r"C:\A B\bp.exe"));
        assert_eq!(server_path(r"C:\bp.exe /Automation"), PathBuf::from(r"C:\bp.exe"));
        assert_eq!(server_path(r"C:\bp.exe"), PathBuf::from(r"C:\bp.exe"));
    }

    #[test]
    fn real_registry_refuses_writes_in_tests() {
        let mut h = Hkcu;
        assert!(h.set(r"Software\Classes\BondpaperTest", None, "x").is_err());
        assert!(h.delete_tree(r"Software\Classes\BondpaperTest").is_err());
        assert!(!offer_embed());
    }

    /// `--register` from a packaged app's terminal warns as the
    /// Preferences button does; unregistering and failures are unchanged.
    #[test]
    fn a_command_line_registration_in_a_package_warns() {
        use crate::reg_visibility::Visibility;
        let ok = || Ok::<String, String>(format!("Registered Bondpaper Drawing for this user ({})", exe().display()));
        let pkg = Visibility::PrivateCopy("Vendor.App_1.0.0.0_x64__abc".into());
        let reg = Cli::Register { quiet: false };
        assert_eq!(cli_outcome(reg, ok(), &Visibility::SystemWide), (0, ok().unwrap()));
        let (code, text) = cli_outcome(reg, ok(), &pkg);
        assert_eq!(code, 0);
        assert!(text.starts_with("Registered, but Word and PowerPoint will not see it") && text.contains("Vendor.App"), "{text}");
        let un = Cli::Unregister { quiet: true };
        assert_eq!(cli_outcome(un, Ok("Unregistered".into()), &pkg), (0, "Unregistered".to_string()));
        assert_eq!(cli_outcome(reg, Err("denied".into()), &pkg).0, 1);
    }
}
