//! File ▸ ChemDraw Items ▸ Import ChemDraw Nicknames (R6-2).
//!
//! ChemDraw keeps one CDXML document per nickname in its `Nicknames`
//! folder: the file name is the nickname and the drawing is the group, with
//! `ExternalConnectionPoint` nodes as attachment points. The fragment's
//! `ConnectionOrder` lists the points in order (first = the bond to the rest
//! of the molecule, second = the C terminus of a residue). Each file becomes
//! a user nickname (SMILES with `*`), so imported definitions win over the
//! built-ins of the same name. Files whose structure equals the built-in are
//! counted and not stored again; files the reader cannot use are skipped and
//! listed.
use crate::editor::Editor;
use crate::model::{Bond, Doc};
use eframe::egui::Vec2 as V;
use std::path::{Path, PathBuf};

/// Formula without attachment points, and the number of attachment points.
pub fn core_formula(d: &Doc) -> (String, usize) {
    let mut a = d.analyze();
    let stars = a.counts.remove("*").unwrap_or(0);
    (a.formula(), stars)
}

/// Formula and attachment count of a nickname's SMILES.
pub fn smiles_formula(smiles: &str) -> Option<(String, usize)> {
    crate::nicknames::parse(smiles).ok().map(|d| core_formula(&d))
}

/// True when atom `s` is an acyl, phosphoryl or sulfonyl atom (double bond
/// to O or S): an unused second attachment there is capped with OH.
pub fn acyl_end(d: &Doc, s: usize) -> bool {
    matches!(d.atoms[s].e.as_str(), "C" | "P" | "S")
        && d.bonds.iter().any(|&Bond(a, b, k)| {
            (a == s || b == s) && k == 2 && matches!(d.atoms[a + b - s].e.as_str(), "O" | "S")
        })
}

/// Reads one ChemDraw nickname document: the group as SMILES with `*`
/// attachment points in the document's connection order. Generic atoms
/// (a GenericNickname R, the element list N,O) are written as `[R]` and
/// `[N,O]`; a document without attachment points (S8) is a whole molecule
/// (R7-4).
pub fn read_nickname(xml: &str) -> Result<String, String> {
    let doc = Doc::parse(xml, "cdxml")?;
    if doc.atoms.is_empty() {
        return Err("no structure".into());
    }
    let stars: Vec<usize> = (0..doc.atoms.len()).filter(|&i| doc.atoms[i].e == "*").collect();
    // Attachment points in connection order, matched to atoms by position.
    let order = connection_order(xml)?;
    let scale = crate::model::L / bond_length(xml);
    let mut ordered: Vec<usize> = vec![];
    for p in order {
        let p = p * scale;
        if let Some(&i) = stars
            .iter()
            .filter(|i| !ordered.contains(i))
            .min_by(|&&a, &&b| (doc.atoms[a].p - p).length().total_cmp(&(doc.atoms[b].p - p).length()))
        {
            ordered.push(i)
        }
    }
    let rest: Vec<usize> = stars.iter().copied().filter(|i| !ordered.contains(i)).collect();
    ordered.extend(rest);
    let mut ids = ordered.clone();
    ids.extend((0..doc.atoms.len()).filter(|i| !stars.contains(i)));
    let mut d = doc.subset(&ids);
    // Wedges and other stereo bond styles are not written to SMILES.
    for b in &mut d.bonds {
        if matches!(b.2, 4 | 5 | 15 | 16) {
            b.2 = 1
        }
    }
    let smiles = crate::nicknames::write(&d)?;
    let back = smiles_formula(&smiles).ok_or("the group could not be read back")?;
    if back != core_formula(&d) {
        return Err("the group could not be read back".into());
    }
    Ok(smiles)
}

fn bond_length(xml: &str) -> f32 {
    let root = roxmltree::Document::parse_with_options(
        xml,
        roxmltree::ParsingOptions {
            allow_dtd: true,
            nodes_limit: 100000,
        },
    );
    root.ok()
        .and_then(|d| d.root_element().attribute("BondLength").and_then(|s| s.parse().ok()))
        .filter(|x: &f32| *x > 0.)
        .unwrap_or(30.)
}

/// Positions of the top-level attachment points, in the fragment's
/// `ConnectionOrder` when it has one, else in document order.
fn connection_order(xml: &str) -> Result<Vec<V>, String> {
    let doc = roxmltree::Document::parse_with_options(
        xml,
        roxmltree::ParsingOptions {
            allow_dtd: true,
            nodes_limit: 100000,
        },
    )
    .map_err(|e| e.to_string())?;
    let Some(fragment) = doc.descendants().find(|n| n.has_tag_name("fragment")) else {
        return Ok(vec![]);
    };
    let points: Vec<roxmltree::Node> = fragment
        .children()
        .filter(|n| n.has_tag_name("n") && n.attribute("NodeType") == Some("ExternalConnectionPoint"))
        .collect();
    let pos = |n: &roxmltree::Node| {
        let mut it = n.attribute("p")?.split_whitespace().map(|x| x.parse::<f32>().ok());
        Some(V::new(it.next()??, it.next()??))
    };
    let mut out = vec![];
    if let Some(order) = fragment.attribute("ConnectionOrder") {
        for id in order.split_whitespace() {
            if let Some(n) = points.iter().find(|n| n.attribute("id") == Some(id)) {
                out.extend(pos(n))
            }
        }
    }
    for n in &points {
        if let Some(p) = pos(n) {
            if !out.contains(&p) {
                out.push(p)
            }
        }
    }
    Ok(out)
}

/// What an import did.
#[derive(Debug, Default, Clone, PartialEq)]
pub struct Report {
    /// Nicknames stored in the user table.
    pub imported: Vec<String>,
    /// Files whose structure equals the built-in of the same name.
    pub same: usize,
    /// Files that could not be used, with the reason.
    pub skipped: Vec<(String, String)>,
}

impl Report {
    pub fn status(&self, dir: &Path) -> String {
        let mut s = format!(
            "Imported {} nicknames from {}",
            self.imported.len(),
            dir.file_name().unwrap_or(dir.as_os_str()).to_string_lossy()
        );
        if self.same > 0 {
            s += &format!(" · {} already built in", self.same);
        }
        if !self.skipped.is_empty() {
            let names: Vec<&str> = self.skipped.iter().take(5).map(|x| x.0.as_str()).collect();
            let more = if self.skipped.len() > 5 { ", …" } else { "" };
            s += &format!(" · {} skipped ({}{more})", self.skipped.len(), names.join(", "));
        }
        s
    }
}

/// The `*.cdxml` files of `dir`, sorted by name.
pub fn nickname_files(dir: &Path) -> Vec<PathBuf> {
    let mut v: Vec<PathBuf> = std::fs::read_dir(dir)
        .into_iter()
        .flatten()
        .flatten()
        .map(|e| e.path())
        .filter(|p| p.is_file() && p.extension().is_some_and(|x| x.eq_ignore_ascii_case("cdxml")))
        .collect();
    v.sort_by_key(|p| p.file_name().map(|n| n.to_string_lossy().to_lowercase()));
    v
}

/// Reads every nickname document of `dir`: the report and the definitions
/// an import would store.
pub fn scan_dir(dir: &Path) -> Result<(Report, Vec<(String, String)>), String> {
    let files = nickname_files(dir);
    if files.is_empty() {
        return Err(format!("No ChemDraw nickname files (.cdxml) in {}", dir.display()));
    }
    let mut report = Report::default();
    let mut define = vec![];
    for path in files {
        let name = path.file_stem().unwrap_or_default().to_string_lossy().trim().to_string();
        if name.is_empty() || name.contains(char::is_whitespace) {
            report.skipped.push((name, "the name has spaces".into()));
            continue;
        }
        let text = std::fs::read(&path)
            .map_err(|e| e.to_string())
            .and_then(|b| crate::migrate::cdxml_text(&b));
        match text.and_then(|t| read_nickname(&t)) {
            Ok(smiles) => {
                let same = crate::nicknames::builtin(&name)
                    .is_some_and(|b| smiles_formula(b) == smiles_formula(&smiles));
                if same && !crate::nicknames::is_user(&name) {
                    report.same += 1
                } else {
                    define.push((name.clone(), smiles));
                    report.imported.push(name)
                }
            }
            Err(e) => report.skipped.push((name, e)),
        }
    }
    Ok((report, define))
}

/// Imports every nickname document of `dir` into the user table at `store`.
pub fn import_dir(dir: &Path, store: &Path) -> Result<Report, String> {
    let (report, define) = scan_dir(dir)?;
    if !define.is_empty() {
        crate::nicknames::define_many(store, &define)?;
    }
    Ok(report)
}

/// The installed ChemDraw `Nicknames` folder: under the ChemDraw Items
/// folder of Preferences ▸ Directories, else in the usual install places.
pub fn default_dir() -> Option<PathBuf> {
    let has_files = |d: &Path| d.is_dir() && !nickname_files(d).is_empty();
    if let Some(items) = crate::prefs::lookup(|p| p.chemdraw_items_dir.clone()) {
        for d in [items.join("Nicknames"), items.clone()] {
            if has_files(&d) {
                return Some(d);
            }
        }
    }
    let data = std::env::var_os("ProgramData").map(PathBuf::from)?;
    let known = data.join("RevvitySignalsSoftware/ChemDrawApplications/ChemDraw/ChemDraw Items/Nicknames");
    if has_files(&known) {
        return Some(known);
    }
    // Older versions: <ProgramData>/<vendor>/<product>/ChemDraw/ChemDraw Items/Nicknames.
    let list = |d: &Path| -> Vec<PathBuf> {
        std::fs::read_dir(d).into_iter().flatten().flatten().map(|e| e.path()).filter(|p| p.is_dir()).collect()
    };
    for vendor in list(&data) {
        let name = vendor.file_name().unwrap_or_default().to_string_lossy().to_lowercase();
        if !["revvity", "perkinelmer", "cambridgesoft"].iter().any(|v| name.contains(v)) {
            continue;
        }
        for product in list(&vendor) {
            let d = product.join("ChemDraw/ChemDraw Items/Nicknames");
            if has_files(&d) {
                return Some(d);
            }
        }
    }
    None
}

impl Editor {
    /// File ▸ ChemDraw Items ▸ Import ChemDraw Nicknames….
    pub fn import_chemdraw_nicknames_dialog(&mut self) {
        let mut dialog = crate::docstyle::dialog();
        if let Some(dir) = default_dir() {
            dialog = dialog.set_directory(dir)
        }
        if let Some(dir) = dialog.pick_folder() {
            self.import_chemdraw_nicknames(&dir, &crate::nicknames::user_file())
        }
    }
    /// Imports the nickname documents of `dir` into the user table `store`.
    pub fn import_chemdraw_nicknames(&mut self, dir: &Path, store: &Path) {
        // A ChemDraw Items folder: use its Nicknames subfolder.
        let dir = if nickname_files(dir).is_empty() && dir.join("Nicknames").is_dir() {
            dir.join("Nicknames")
        } else {
            dir.to_path_buf()
        };
        match import_dir(&dir, store) {
            Ok(r) => self.status = r.status(&dir),
            Err(e) => self.error = Some(e),
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn acyl_end_caps_only_acyl() {
        let d = Doc::from_smiles("NCC(=O)O").unwrap();
        assert!(acyl_end(&d, 2));
        assert!(!acyl_end(&d, 1));
        let p = Doc::from_smiles("OP(=O)(O)O").unwrap();
        assert!(acyl_end(&p, 1));
    }
}
