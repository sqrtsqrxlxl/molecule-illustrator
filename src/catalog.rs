//! User-created molecular fragments. Built-ins never enter this file.
use crate::{files::Result, model::Doc};
use serde::{Deserialize, Serialize};
use std::{
    collections::HashSet,
    fs,
    io::Read,
    path::{Path, PathBuf},
};

const LIMIT: u64 = 16 * 1024 * 1024;
#[derive(Default, Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Catalog {
    pub fragments: Vec<(String, Doc)>,
    /// Template annotations shown as tooltips, by template name (R4-4).
    #[serde(default, skip_serializing_if = "std::collections::BTreeMap::is_empty")]
    pub notes: std::collections::BTreeMap<String, String>,
}
/// Longest template annotation, in characters.
pub const NOTE_LIMIT: usize = 400;
fn msg(e: std::io::Error) -> String {
    e.to_string()
}
pub fn location() -> Result<PathBuf> {
    // Preferences ▸ Directories ▸ items folder (R4-3).
    if let Some(dir) = crate::prefs::items_dir() {
        return Ok(dir.join("templates.bondlib"));
    }
    let base = std::env::var_os("LOCALAPPDATA")
        .filter(|s| !s.is_empty())
        .map(PathBuf::from)
        .or_else(|| std::env::var_os("HOME").map(|s| PathBuf::from(s).join(".local/share")))
        .filter(|p| p.is_absolute())
        .ok_or("No local application data folder available")?;
    Ok(base.join("Bondpaper/templates.bondlib"))
}
impl Catalog {
    fn check(mut self) -> Result<Self> {
        if self.fragments.len() > 1000 {
            return Err("A library can hold up to 1000 templates".into());
        }
        let mut names = HashSet::new();
        for (name, d) in &mut self.fragments {
            if name.trim() != name
                || name.is_empty()
                || name.chars().count() > 64
                || name.chars().any(char::is_control)
            {
                return Err("Use a template name of 1 to 64 characters".into());
            }
            if !names.insert(name.to_lowercase()) {
                return Err(format!("Duplicate template name {name}"));
            }
            if d.atoms.is_empty()
                || !d.arrows.is_empty()
                || !d.figures.is_empty()
                || !d.notes.is_empty()
                || !d.plates.is_empty()
                || !d.gels.is_empty()
            {
                return Err("Templates must contain only atoms and bonds".into());
            }
            *d = std::mem::take(d).validate()?;
        }
        self.fragments.sort_by_cached_key(|(n, _)| n.to_lowercase());
        // Annotations follow their template; empty and orphaned ones go.
        let names: HashSet<&str> = self.fragments.iter().map(|(n, _)| n.as_str()).collect();
        self.notes.retain(|k, v| {
            *v = v.chars().filter(|c| !c.is_control()).collect::<String>().trim().to_string();
            names.contains(k.as_str()) && !v.is_empty()
        });
        if self.notes.values().any(|v| v.chars().count() > NOTE_LIMIT) {
            return Err(format!("Keep template notes under {NOTE_LIMIT} characters"));
        }
        Ok(self)
    }
    fn decode(file: fs::File) -> Result<Self> {
        let mut bytes = Vec::new();
        file.take(LIMIT + 1).read_to_end(&mut bytes).map_err(msg)?;
        if bytes.len() as u64 > LIMIT {
            return Err("Template library exceeds 16 MiB".into());
        }
        serde_json::from_slice::<Self>(&bytes)
            .map_err(|e| e.to_string())?
            .check()
    }
    pub fn load(path: &Path) -> Result<Self> {
        match fs::File::open(path) {
            Err(e) if e.kind() == std::io::ErrorKind::NotFound => Ok(Self::default()),
            Err(e) => Err(msg(e)),
            Ok(file) => Self::decode(file),
        }
    }
    pub fn merge(&mut self, path: &Path) -> Result<()> {
        let other = Self::decode(fs::File::open(path).map_err(msg)?)?;
        let mut combined = self.clone();
        for entry in other.fragments {
            if !combined.fragments.contains(&entry) {
                combined.fragments.push(entry)
            }
        }
        for (name, note) in other.notes {
            combined.notes.entry(name).or_insert(note);
        }
        *self = combined.check()?;
        Ok(())
    }
    pub fn export(&self, path: &Path) -> Result<()> {
        let bytes = serde_json::to_vec(self).map_err(|e| e.to_string())?;
        if bytes.len() as u64 > LIMIT {
            return Err("Template library exceeds 16 MiB".into());
        }
        crate::atomic_save(path, &bytes)
    }
    /// The annotation of template `name` (its tooltip), if any.
    pub fn note(&self, name: &str) -> Option<&str> {
        self.notes.get(name).map(String::as_str)
    }
    /// Renames template `i`, carrying its annotation along.
    pub fn rename(&mut self, i: usize, name: String) {
        let old = std::mem::replace(&mut self.fragments[i].0, name.clone());
        if let Some(note) = self.notes.remove(&old) {
            self.notes.insert(name, note);
        }
    }
    pub fn commit(&mut self, path: &Path, next: Self) -> Result<()> {
        let next = next.check()?;
        fs::create_dir_all(path.parent().ok_or("Invalid library location")?).map_err(msg)?;
        let lock = fs::File::options()
            .create(true)
            .truncate(false)
            .write(true)
            .open(path.with_extension("lock"))
            .map_err(msg)?;
        lock.try_lock()
            .map_err(|_| "Library in use. Please try again.")?;
        if *self != Self::load(path)? {
            return Err("Library changed in another window. Reload before editing.".into());
        }
        next.export(path)?;
        *self = next;
        Ok(())
    }
}
#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn catalog_round_trip_and_conflicts() {
        let dir = std::env::temp_dir().join(format!(
            "bondpaper-{}-{}",
            std::process::id(),
            std::time::SystemTime::now()
                .duration_since(std::time::UNIX_EPOCH)
                .unwrap()
                .as_nanos()
        ));
        let path = dir.join("library.bondlib");
        let backup = dir.join("backup.bondlib");
        let mut lib = Catalog::load(&path).unwrap();
        let mut stale = lib.clone();
        let mut next = lib.clone();
        next.fragments
            .push(("Phenyl".into(), Doc::from_smiles("*c1ccccc1").unwrap()));
        lib.commit(&path, next).unwrap();
        assert_eq!(Catalog::load(&path).unwrap(), lib);
        assert!(stale.commit(&path, Catalog::default()).is_err());
        lib.export(&backup).unwrap();
        let mut other = lib.clone();
        other.fragments[0].0 = "phenyl".into();
        assert!(other.merge(&backup).is_err());
        assert_eq!(other.fragments.len(), 1);
        lib.commit(&path, other).unwrap();
        lib.commit(&path, Catalog::default()).unwrap();
        assert!(Catalog::load(&path).unwrap().fragments.is_empty());
        lib.merge(&backup).unwrap();
        lib.merge(&backup).unwrap();
        assert_eq!(lib.fragments.len(), 1);
        // Annotations: kept with renames, dropped with their template, and
        // old libraries without the field still load.
        let mut fresh = Catalog::load(&path).unwrap();
        let mut noted = lib.clone();
        noted.notes.insert("Phenyl".into(), "  C6H5 group \u{7}".into());
        fresh.commit(&path, noted).unwrap();
        assert_eq!(fresh.note("Phenyl"), Some("C6H5 group"));
        let mut renamed = fresh.clone();
        renamed.rename(0, "Phenyl ring".into());
        fresh.commit(&path, renamed).unwrap();
        assert_eq!(fresh.note("Phenyl ring"), Some("C6H5 group"));
        assert!(fs::read_to_string(&path).unwrap().contains("\"notes\""));
        let mut orphan = fresh.clone();
        orphan.notes.insert("Gone".into(), "x".into());
        fresh.commit(&path, orphan).unwrap();
        assert_eq!(fresh.notes.len(), 1);
        let mut long = fresh.clone();
        long.notes.insert("Phenyl ring".into(), "y".repeat(NOTE_LIMIT + 1));
        assert!(fresh.commit(&path, long).is_err());
        let old: Catalog = serde_json::from_str(r#"{"fragments":[]}"#).unwrap();
        assert!(old.notes.is_empty());
        fs::write(&path, b"broken").unwrap();
        assert!(lib.commit(&path, Catalog::default()).is_err());
        assert_eq!(fs::read(&path).unwrap(), b"broken");
        for file in [backup, path.with_extension("lock"), path] {
            fs::remove_file(file).unwrap()
        }
        fs::remove_dir(dir).unwrap()
    }
}
