//! Built-in nickname table and user-defined nicknames.
//!
//! Each nickname is SMILES where `*` marks the attachment point. Amino-acid
//! residues carry a second `*` for the C-terminal attachment; when that end
//! is unused it becomes OH.
use std::collections::BTreeMap;
use std::path::{Path, PathBuf};
use std::sync::{OnceLock, RwLock};

pub const BUILTIN: &[(&str, &str)] = &[
    // Alkyl and aryl groups
    ("Me", "*C"),
    ("Et", "*CC"),
    ("Pr", "*CCC"),
    ("nPr", "*CCC"),
    ("iPr", "*C(C)C"),
    ("Bu", "*CCCC"),
    ("nBu", "*CCCC"),
    ("iBu", "*CC(C)C"),
    ("sBu", "*C(C)CC"),
    ("tBu", "*C(C)(C)C"),
    ("Am", "*CCCCC"),
    ("Np", "*CC(C)(C)C"),
    ("Cy", "*C1CCCCC1"),
    ("Cp", "*C1C=CC=C1"),
    ("Ad", "*C12CC3CC(CC(C3)C1)C2"),
    ("Ph", "*c1ccccc1"),
    ("Tol", "*c1ccc(C)cc1"),
    ("Mes", "*c1c(C)cc(C)cc1C"),
    ("Bn", "*Cc1ccccc1"),
    ("PMB", "*Cc1ccc(OC)cc1"),
    ("Tr", "*C(c1ccccc1)(c1ccccc1)c1ccccc1"),
    ("Py", "*c1ccccn1"),
    // Acyl and sulfonyl groups
    ("Ac", "*C(C)=O"),
    ("Bz", "*C(=O)c1ccccc1"),
    ("Piv", "*C(=O)C(C)(C)C"),
    ("Boc", "*C(=O)OC(C)(C)C"),
    ("Cbz", "*C(=O)OCc1ccccc1"),
    ("Fmoc", "*C(=O)OCC1c2ccccc2-c2ccccc12"),
    ("Alloc", "*C(=O)OCC=C"),
    ("Ts", "*S(=O)(=O)c1ccc(C)cc1"),
    ("Ms", "*S(=O)(=O)C"),
    ("Tf", "*S(=O)(=O)C(F)(F)F"),
    // Silyl and acetal protecting groups
    ("TMS", "*[Si](C)(C)C"),
    ("TES", "*[Si](CC)(CC)CC"),
    ("TBS", "*[Si](C)(C)C(C)(C)C"),
    ("TBDMS", "*[Si](C)(C)C(C)(C)C"),
    ("TIPS", "*[Si](C(C)C)(C(C)C)C(C)C"),
    ("TBDPS", "*[Si](c1ccccc1)(c1ccccc1)C(C)(C)C"),
    ("MOM", "*COC"),
    ("SEM", "*COCC[Si](C)(C)C"),
    ("THP", "*C1CCCCO1"),
    ("Bpin", "*B1OC(C)(C)C(C)(C)O1"),
    // Functional groups
    ("CF3", "*C(F)(F)F"),
    ("CCl3", "*C(Cl)(Cl)Cl"),
    ("NO2", "*[N+](=O)[O-]"),
    ("N3", "*N=[N+]=[N-]"),
    ("CN", "*C#N"),
    ("CHO", "*C=O"),
    ("CO2H", "*C(=O)O"),
    ("COOH", "*C(=O)O"),
    ("CO2Me", "*C(=O)OC"),
    ("CO2Et", "*C(=O)OCC"),
    ("CO2tBu", "*C(=O)OC(C)(C)C"),
    ("CONH2", "*C(N)=O"),
    ("OMe", "*OC"),
    ("OEt", "*OCC"),
    ("OPh", "*Oc1ccccc1"),
    ("OBn", "*OCc1ccccc1"),
    ("OAc", "*OC(C)=O"),
    ("OTs", "*OS(=O)(=O)c1ccc(C)cc1"),
    ("OMs", "*OS(=O)(=O)C"),
    ("OTf", "*OS(=O)(=O)C(F)(F)F"),
    ("NHAc", "*NC(C)=O"),
    ("NHBoc", "*NC(=O)OC(C)(C)C"),
    ("NMe2", "*N(C)C"),
    ("NEt2", "*N(CC)CC"),
    ("SMe", "*SC"),
    ("SO2Me", "*S(=O)(=O)C"),
    ("SO3H", "*S(=O)(=O)O"),
    ("MgBr", "*[Mg]Br"),
    ("MgCl", "*[Mg]Cl"),
    // Amino-acid residues (N-terminal *, C-terminal *)
    ("Gly", "*NCC(=O)*"),
    ("Ala", "*NC(C)C(=O)*"),
    ("Val", "*NC(C(C)C)C(=O)*"),
    ("Leu", "*NC(CC(C)C)C(=O)*"),
    ("Ile", "*NC(C(C)CC)C(=O)*"),
    ("Pro", "*N1CCCC1C(=O)*"),
    ("Phe", "*NC(Cc1ccccc1)C(=O)*"),
    ("Trp", "*NC(Cc1c[nH]c2ccccc12)C(=O)*"),
    ("Met", "*NC(CCSC)C(=O)*"),
    ("Ser", "*NC(CO)C(=O)*"),
    ("Thr", "*NC(C(C)O)C(=O)*"),
    ("Cys", "*NC(CS)C(=O)*"),
    ("Tyr", "*NC(Cc1ccc(O)cc1)C(=O)*"),
    ("Asn", "*NC(CC(N)=O)C(=O)*"),
    ("Gln", "*NC(CCC(N)=O)C(=O)*"),
    ("Asp", "*NC(CC(=O)O)C(=O)*"),
    ("Glu", "*NC(CCC(=O)O)C(=O)*"),
    ("Lys", "*NC(CCCCN)C(=O)*"),
    ("Arg", "*NC(CCCNC(=N)N)C(=O)*"),
    ("His", "*NC(Cc1c[nH]cn1)C(=O)*"),
];

#[derive(serde::Serialize, serde::Deserialize, Default, Clone, Debug, PartialEq)]
pub struct UserNicknames {
    #[serde(default)]
    pub nicknames: BTreeMap<String, String>,
}

fn user() -> &'static RwLock<BTreeMap<String, &'static str>> {
    static USER: OnceLock<RwLock<BTreeMap<String, &'static str>>> = OnceLock::new();
    USER.get_or_init(|| {
        let mut map = BTreeMap::new();
        if !cfg!(test) {
            if let Some(file) = load(&user_file()) {
                for (k, v) in file.nicknames {
                    map.insert(k, &*Box::leak(v.into_boxed_str()));
                }
            }
        }
        RwLock::new(map)
    })
}

/// `%LOCALAPPDATA%\Bondpaper\nicknames.json` (or the platform equivalent).
pub fn user_file() -> PathBuf {
    // Preferences ▸ Directories ▸ items folder (R4-3).
    if let Some(dir) = crate::prefs::items_dir() {
        return dir.join("nicknames.json");
    }
    std::env::var_os("LOCALAPPDATA")
        .or_else(|| std::env::var_os("XDG_DATA_HOME"))
        .map(PathBuf::from)
        .or_else(|| std::env::var_os("HOME").map(|h| PathBuf::from(h).join(".local/share")))
        .unwrap_or_else(std::env::temp_dir)
        .join("Bondpaper")
        .join("nicknames.json")
}

pub fn load(path: &Path) -> Option<UserNicknames> {
    serde_json::from_str(&std::fs::read_to_string(path).ok()?).ok()
}

/// Adds or replaces a user nickname in `path` and in the live table.
pub fn define(path: &Path, name: &str, smiles: &str) -> Result<(), String> {
    let mut file = load(path).unwrap_or_default();
    file.nicknames.insert(name.into(), smiles.into());
    if let Some(dir) = path.parent() {
        std::fs::create_dir_all(dir).map_err(|e| e.to_string())?;
    }
    let text = serde_json::to_string_pretty(&file).map_err(|e| e.to_string())?;
    std::fs::write(path, text).map_err(|e| e.to_string())?;
    register(name, smiles);
    Ok(())
}

/// Adds a nickname to the live table without saving it.
pub fn register(name: &str, smiles: &str) {
    let leaked: &'static str = Box::leak(smiles.to_string().into_boxed_str());
    user().write().unwrap().insert(name.into(), leaked);
    crate::labels::forget_cache();
}

/// SMILES (with `*`) for a nickname. User definitions override built-ins.
pub fn nickname(name: &str) -> Option<&'static str> {
    if let Some(s) = user().read().unwrap().get(name) {
        return Some(s);
    }
    BUILTIN.iter().find(|x| x.0 == name).map(|x| x.1)
}

/// Every nickname name, sorted case-insensitively.
pub fn names() -> Vec<String> {
    let mut v: Vec<String> = BUILTIN.iter().map(|x| x.0.to_string()).collect();
    for k in user().read().unwrap().keys() {
        if !v.contains(k) {
            v.push(k.clone())
        }
    }
    v.sort_by_key(|s| (s.to_lowercase(), s.clone()));
    v
}

/// Nickname names ordered longest first, for tokenizing formula labels.
pub fn longest_first() -> Vec<String> {
    let mut v = names();
    v.sort_by_key(|s| std::cmp::Reverse(s.len()));
    v
}
