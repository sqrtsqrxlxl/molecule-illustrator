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
}
fn msg(e: std::io::Error) -> String {
    e.to_string()
}
pub fn location() -> Result<PathBuf> {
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
            {
                return Err("Templates must contain only atoms and bonds".into());
            }
            *d = std::mem::take(d).validate()?;
        }
        self.fragments.sort_by_cached_key(|(n, _)| n.to_lowercase());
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
        fs::write(&path, b"broken").unwrap();
        assert!(lib.commit(&path, Catalog::default()).is_err());
        assert_eq!(fs::read(&path).unwrap(), b"broken");
        for file in [backup, path.with_extension("lock"), path] {
            fs::remove_file(file).unwrap()
        }
        fs::remove_dir(dir).unwrap()
    }
}
