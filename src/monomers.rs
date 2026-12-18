//! HELM monomer libraries (R12-H1).
//!
//! A monomer is a small molecule with numbered attachment points R1, R2 …
//! Each attachment point has a cap (H or OH for the natural monomers) that
//! stays on the atom while the point is free and leaves when the point is
//! linked to another monomer, so linking two monomers is a condensation.
//!
//! Monomer SMILES may be written in either of the two common conventions:
//! `[*:n]` marks the cap position of Rn and the cap comes from the R-group
//! list, or the cap atom itself carries the map number (`[H:1]`, `[OH:2]`).
//! Both become the second form when a monomer is read.
//!
//! The library is Bondpaper's own natural set (`BUILT_IN`, hand-written from
//! textbook structures) followed, at run time, by the monomer files of an
//! installed ChemDraw (read only, never copied) and the user's own
//! `monomers.json` in Bondpaper's settings folder. Lookups take the first
//! monomer with the symbol. Since R14-4 the libraries, their order and
//! whether each is used are the Monomer Libraries preferences
//! (`crate::monomer_libs`); the default order keeps the built-in set first.
use crate::{files::Result, model::Doc};
use std::path::PathBuf;
use std::sync::OnceLock;

#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash, PartialOrd, Ord)]
pub enum PolymerType {
    Peptide,
    Rna,
    Chem,
    Blob,
}
impl PolymerType {
    pub fn parse(s: &str) -> Option<Self> {
        Some(match s {
            "PEPTIDE" => Self::Peptide,
            "RNA" => Self::Rna,
            "CHEM" => Self::Chem,
            "BLOB" => Self::Blob,
            _ => return None,
        })
    }
    pub fn name(self) -> &'static str {
        match self {
            Self::Peptide => "PEPTIDE",
            Self::Rna => "RNA",
            Self::Chem => "CHEM",
            Self::Blob => "BLOB",
        }
    }
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Role {
    /// Part of the chain (amino acids, sugars, phosphates).
    Backbone,
    /// Hangs off a backbone monomer (nucleobases).
    Branch,
    Unspecified,
}

/// A monomer with its built structure (cached on first use).
#[derive(Clone, Debug)]
pub struct Monomer {
    pub symbol: String,
    pub name: String,
    pub polymer: PolymerType,
    pub role: Role,
    /// Natural analog (one letter), empty when unknown.
    pub natural: String,
    /// SMILES whose cap atoms carry the R number as atom map.
    pub smiles: String,
    /// (R number, cap element) for every attachment point.
    pub caps: Vec<(u8, String)>,
    /// "built-in" or the file it came from.
    pub origin: String,
    built: OnceLock<std::result::Result<Built, String>>,
    /// The library's `stereoType` ("l", "d", "undetermined" …), empty when
    /// the entry has none (R14-5: the L/D filter of the Monomers window).
    pub stereo: String,
    /// The library's `topologyType` ("alpha", "beta", "gamma" …), empty
    /// when the entry has none (R14-5: the α/β filter).
    pub topology: String,
}

/// A monomer's structure: the capped molecule and, per attachment point,
/// (R number, cap atom, attachment atom).
#[derive(Clone, Debug)]
pub struct Built {
    pub doc: Doc,
    pub attach: Vec<(u8, usize, usize)>,
}

impl Monomer {
    pub fn new(symbol: &str, name: &str, polymer: PolymerType, role: Role, natural: &str, smiles: &str, caps: &[(u8, &str)]) -> Self {
        let caps: Vec<(u8, String)> = caps.iter().map(|(r, c)| (*r, cap_element(c).unwrap_or_else(|| "H".into()))).collect();
        Monomer {
            symbol: symbol.into(),
            name: name.into(),
            polymer,
            role,
            natural: natural.into(),
            smiles: normalize_smiles(smiles, &caps),
            caps,
            origin: "built-in".into(),
            built: OnceLock::new(),
            stereo: String::new(),
            topology: String::new(),
        }
    }
    /// A BLOB monomer (R14-5): a named object without a structure (a bead,
    /// an antibody, a surface), drawn as a labelled box.
    pub fn blob(symbol: &str, name: &str, origin: &str) -> Self {
        let mut m = Monomer::new(symbol, if name.is_empty() { symbol } else { name }, PolymerType::Blob, Role::Unspecified, "", "", &[]);
        m.origin = origin.into();
        m
    }
    pub fn has_r(&self, r: u8) -> bool {
        self.caps.iter().any(|c| c.0 == r)
    }
    /// Symbol as written in HELM: one character plain, otherwise in brackets.
    pub fn helm_id(&self) -> String {
        helm_id(&self.symbol)
    }
    /// The capped molecule and its attachment points.
    pub fn build(&self) -> Result<&Built> {
        if self.polymer == PolymerType::Blob {
            return Err(format!("{} is a BLOB and has no structure", self.symbol));
        }
        self.built
            .get_or_init(|| build(&self.smiles, &self.caps).map_err(|e| format!("Monomer {}: {e}", self.symbol)))
            .as_ref()
            .map_err(Clone::clone)
    }
}

/// The SMILES of the mirror image: every `@` centre turned the other way.
pub fn mirrored(smiles: &str) -> String {
    smiles.replace("@@", "\u{1}").replace('@', "@@").replace('\u{1}', "@")
}

pub fn helm_id(symbol: &str) -> String {
    if symbol.chars().count() == 1 {
        symbol.into()
    } else {
        format!("[{symbol}]")
    }
}

/// The single-atom element of a cap name or cap SMILES: "H", "OH", "O",
/// "[*:2]O", "[*:1][H]" … `None` for caps of more than one heavy atom.
pub fn cap_element(cap: &str) -> Option<String> {
    let mut t = cap.trim().to_string();
    // Drop the attachment marker of a cap SMILES.
    while let Some(s) = t.find("[*") {
        let e = t[s..].find(']')? + s;
        t.replace_range(s..=e, "");
    }
    let t: String = t.chars().filter(|c| !"[]+-".contains(*c)).collect();
    if t == "H" {
        return Some(t);
    }
    // One heavy atom, then only its hydrogens: "OH", "NH2", "Cl".
    let mut chars = t.chars();
    let first = chars.next()?.to_ascii_uppercase();
    let rest: String = chars.collect();
    let (e, tail) = match rest.chars().next() {
        Some(c) if c.is_ascii_lowercase() => (format!("{first}{c}"), &rest[1..]),
        _ => (first.to_string(), &rest[..]),
    };
    let tail = tail.strip_prefix('H').map_or(tail, |t| t.trim_start_matches(|c: char| c.is_ascii_digit()));
    (tail.is_empty() && crate::model::element(&e).is_some()).then_some(e)
}

/// Rewrites the two spellings of a cap marker that are not `[*:n]`:
/// `[null:n]` (the placeholder of some installed entries, R13-5: `dK`) and a
/// branch written inside the brackets, `[Se([H:3])]` (R13-5: `seC`), which
/// becomes `[Se]([H:3])`.
fn fix_markers(smiles: &str) -> String {
    let mut out = String::new();
    let mut rest = smiles;
    while let Some(s) = rest.find('[') {
        out += &rest[..s];
        let tail = &rest[s + 1..];
        // The atom body, up to `]` or the branch that follows it.
        let stop = tail.find([']', '(']);
        let Some(stop) = stop else {
            out.push('[');
            rest = tail;
            continue;
        };
        let body = &tail[..stop];
        if tail.as_bytes()[stop] == b']' {
            out += &format!("[{}]", body.replace("null", "H"));
            rest = &tail[stop + 1..];
            continue;
        }
        // `[body(branch)]`: the branch belongs after the atom.
        let mut depth = 0usize;
        let mut end = None;
        for (k, c) in tail[stop..].char_indices() {
            match c {
                '(' => depth += 1,
                ')' => {
                    depth -= 1;
                    if depth == 0 {
                        end = Some(stop + k + 1);
                        break;
                    }
                }
                _ => {}
            }
        }
        match end.filter(|&e| tail[e..].starts_with(']')) {
            Some(e) => {
                out += &format!("[{}]{}", body.replace("null", "H"), &tail[stop..e]);
                rest = &tail[e + 1..];
            }
            None => {
                out.push('[');
                rest = tail;
            }
        }
    }
    out + rest
}

/// Rewrites `[*:n]` as `[H:n]`: the cap element is set when the monomer is
/// built, so either SMILES convention gives the same structure.
pub fn normalize_smiles(smiles: &str, _caps: &[(u8, String)]) -> String {
    let fixed = fix_markers(smiles);
    let mut out = String::new();
    let mut rest = fixed.as_str();
    while let Some(s) = rest.find("[*:") {
        out += &rest[..s];
        let tail = &rest[s + 3..];
        let digits: String = tail.chars().take_while(char::is_ascii_digit).collect();
        if !digits.is_empty() && tail[digits.len()..].starts_with(']') {
            out += &format!("[H:{digits}]");
            rest = &tail[digits.len() + 1..];
        } else {
            out += "[*:";
            rest = tail
        }
    }
    out + rest
}

fn build(smiles: &str, caps: &[(u8, String)]) -> Result<Built> {
    let mut doc = Doc::from_smiles(smiles)?;
    let mut attach = vec![];
    for i in 0..doc.atoms.len() {
        let r = doc.atoms[i].map;
        if r == 0 {
            continue;
        }
        let r = u8::try_from(r).map_err(|_| "R number out of range")?;
        let neighbors: Vec<usize> = doc
            .bonds
            .iter()
            .filter(|b| b.0 == i || b.1 == i)
            .map(|b| b.0 + b.1 - i)
            .collect();
        let [a] = neighbors[..] else {
            return Err(format!("R{r} cap must have one neighbour"));
        };
        let cap = caps.iter().find(|c| c.0 == r).ok_or(format!("R{r} has no cap"))?;
        let atom = &mut doc.atoms[i];
        atom.e = cap.1.clone();
        atom.q = 0;
        atom.fixed_h = None;
        atom.isotope = 0;
        atom.map = 0;
        if attach.iter().any(|x: &(u8, usize, usize)| x.0 == r) {
            return Err(format!("R{r} appears twice"));
        }
        attach.push((r, i, a));
    }
    attach.sort_unstable();
    // A cap bonded to another cap (`[*:1][*:2]`) leaves no monomer between
    // them: linking both would drop every atom of it (review-12).
    if attach.iter().any(|x| attach.iter().any(|y| y.1 == x.2)) {
        return Err("An attachment point sits on another cap".into());
    }
    // An attachment point that the SMILES does not mark, with a hydrogen
    // cap: some installed entries leave R1 of an α-amino acid implicit
    // (R13-5: the second `R`, arginine). The point goes on the amine
    // nitrogen of the α-carbon, which is the carbon next to the carboxyl
    // carbon that carries R2 — the only reading that makes the monomer the
    // amino acid its name says. Anything less definite is refused.
    for (r, cap) in caps {
        if attach.iter().any(|x| x.0 == *r) {
            continue;
        }
        if *r != 1 || cap != "H" {
            return Err(format!("R{r} is not in the SMILES"));
        }
        let acid = attach.iter().find(|x| x.0 == 2).ok_or("R1 is not in the SMILES")?.2;
        let nb = |i: usize| -> Vec<usize> { doc.bonds.iter().filter(|b| b.0 == i || b.1 == i).map(|b| b.0 + b.1 - i).collect() };
        let alphas: Vec<usize> = nb(acid).into_iter().filter(|&i| doc.atoms[i].e == "C").collect();
        let [alpha] = alphas[..] else {
            return Err("R1 is not in the SMILES".into());
        };
        let amines: Vec<usize> = nb(alpha).into_iter().filter(|&i| doc.atoms[i].e == "N").collect();
        let [n] = amines[..] else {
            return Err("R1 is not in the SMILES".into());
        };
        let p = doc.extend(doc.atoms[n].p);
        let h = doc.add(p, "H");
        doc.link(n, h, 1);
        attach.push((*r, h, n));
        attach.sort_unstable();
    }
    cross(&mut doc, &attach);
    for a in &mut doc.atoms {
        a.map = 0
    }
    Ok(Built { doc, attach })
}

/// An atom whose four neighbours are all terminal (the phosphorus of a
/// phosphate linker) is laid out as a cross, with its first two caps
/// opposite each other, so the chain passes straight through it.
fn cross(doc: &mut Doc, attach: &[(u8, usize, usize)]) {
    for c in 0..doc.atoms.len() {
        let nb: Vec<usize> = doc.bonds.iter().filter(|b| b.0 == c || b.1 == c).map(|b| b.0 + b.1 - c).collect();
        let terminal = |i: usize| doc.bonds.iter().filter(|b| b.0 == i || b.1 == i).count() == 1;
        if nb.len() != 4 || !nb.iter().all(|&i| terminal(i)) {
            continue;
        }
        let mut order: Vec<usize> = attach.iter().filter(|x| x.2 == c).map(|x| x.1).collect();
        let rest: Vec<usize> = nb.iter().copied().filter(|i| !order.contains(i)).collect();
        order.extend(rest);
        let centre = doc.atoms[c].p;
        let len = (doc.atoms[order[0]].p - centre).length().max(1.);
        // Opposite pairs: 0/180 for the caps, 90/270 for the rest.
        for (k, &i) in order.iter().enumerate() {
            let angle = [0f32, 180., 90., 270.][k].to_radians();
            doc.atoms[i].p = centre + emath::Vec2::angled(angle) * len
        }
    }
}

const H: &str = "H";
const OH: &str = "OH";
/// (symbol, name, polymer type, role, natural analog, SMILES, caps).
type Row = (&'static str, &'static str, PolymerType, Role, &'static str, &'static str, &'static [(u8, &'static str)]);
/// Bondpaper's natural set. Structures are written from textbook chemistry
/// (L-amino acids, β-D-ribose and 2-deoxyribose, the five nucleobases in
/// the tautomers `crate::sequence` draws). `[*:n]` marks Rn.
#[rustfmt::skip]
const BUILT_IN: &[Row] = {
    use PolymerType::*;
    use Role::*;
    &[
        ("A", "Alanine", Peptide, Backbone, "A", "[*:1]N[C@@H](C)C(=O)[*:2]", &[(1, H), (2, OH)]),
        ("R", "Arginine", Peptide, Backbone, "R", "[*:1]N[C@@H](CCCNC(=N)N)C(=O)[*:2]", &[(1, H), (2, OH)]),
        ("N", "Asparagine", Peptide, Backbone, "N", "[*:1]N[C@@H](CC(=O)N)C(=O)[*:2]", &[(1, H), (2, OH)]),
        ("D", "Aspartic acid", Peptide, Backbone, "D", "[*:1]N[C@@H](CC(=O)[*:3])C(=O)[*:2]", &[(1, H), (2, OH), (3, OH)]),
        ("C", "Cysteine", Peptide, Backbone, "C", "[*:1]N[C@@H](CS[*:3])C(=O)[*:2]", &[(1, H), (2, OH), (3, H)]),
        ("E", "Glutamic acid", Peptide, Backbone, "E", "[*:1]N[C@@H](CCC(=O)[*:3])C(=O)[*:2]", &[(1, H), (2, OH), (3, OH)]),
        ("Q", "Glutamine", Peptide, Backbone, "Q", "[*:1]N[C@@H](CCC(=O)N)C(=O)[*:2]", &[(1, H), (2, OH)]),
        ("G", "Glycine", Peptide, Backbone, "G", "[*:1]NCC(=O)[*:2]", &[(1, H), (2, OH)]),
        ("H", "Histidine", Peptide, Backbone, "H", "[*:1]N[C@@H](CC1=CNC=N1)C(=O)[*:2]", &[(1, H), (2, OH)]),
        ("I", "Isoleucine", Peptide, Backbone, "I", "[*:1]N[C@@H]([C@@H](C)CC)C(=O)[*:2]", &[(1, H), (2, OH)]),
        ("L", "Leucine", Peptide, Backbone, "L", "[*:1]N[C@@H](CC(C)C)C(=O)[*:2]", &[(1, H), (2, OH)]),
        ("K", "Lysine", Peptide, Backbone, "K", "[*:1]N[C@@H](CCCCN[*:3])C(=O)[*:2]", &[(1, H), (2, OH), (3, H)]),
        ("M", "Methionine", Peptide, Backbone, "M", "[*:1]N[C@@H](CCSC)C(=O)[*:2]", &[(1, H), (2, OH)]),
        ("F", "Phenylalanine", Peptide, Backbone, "F", "[*:1]N[C@@H](CC1=CC=CC=C1)C(=O)[*:2]", &[(1, H), (2, OH)]),
        ("P", "Proline", Peptide, Backbone, "P", "[*:1]N1CCC[C@H]1C(=O)[*:2]", &[(1, H), (2, OH)]),
        ("S", "Serine", Peptide, Backbone, "S", "[*:1]N[C@@H](CO)C(=O)[*:2]", &[(1, H), (2, OH)]),
        ("T", "Threonine", Peptide, Backbone, "T", "[*:1]N[C@@H]([C@H](O)C)C(=O)[*:2]", &[(1, H), (2, OH)]),
        ("W", "Tryptophan", Peptide, Backbone, "W", "[*:1]N[C@@H](CC1=CNC2=CC=CC=C12)C(=O)[*:2]", &[(1, H), (2, OH)]),
        ("Y", "Tyrosine", Peptide, Backbone, "Y", "[*:1]N[C@@H](CC1=CC=C(O)C=C1)C(=O)[*:2]", &[(1, H), (2, OH)]),
        ("V", "Valine", Peptide, Backbone, "V", "[*:1]N[C@@H](C(C)C)C(=O)[*:2]", &[(1, H), (2, OH)]),
        // Two common non-natural residues (R13-3): 2-aminoisobutyric acid
        // and L-norleucine. The D forms of the natural set follow in
        // `Library::built_in` (each L SMILES mirrored).
        ("Aib", "2-Aminoisobutyric acid", Peptide, Backbone, "A", "[*:1]NC(C)(C)C(=O)[*:2]", &[(1, H), (2, OH)]),
        ("Nle", "Norleucine", Peptide, Backbone, "L", "[*:1]N[C@@H](CCCC)C(=O)[*:2]", &[(1, H), (2, OH)]),
        // Terminal groups: N-acetyl and C-terminal amide.
        ("ac", "N-Acetyl", Peptide, Backbone, "X", "CC(=O)[*:2]", &[(2, OH)]),
        ("am", "C-Terminal amide", Peptide, Backbone, "X", "N[*:1]", &[(1, H)]),
        // Sugars: R1 is the 5'-oxygen, R2 the 3'-oxygen, R3 the anomeric carbon.
        ("R", "Ribose", Rna, Backbone, "R", "[*:1]OC[C@H]1O[C@@H]([*:3])[C@H](O)[C@@H]1O[*:2]", &[(1, H), (2, H), (3, OH)]),
        ("dR", "Deoxyribose", Rna, Backbone, "R", "[*:1]OC[C@H]1O[C@@H]([*:3])C[C@@H]1O[*:2]", &[(1, H), (2, H), (3, OH)]),
        ("P", "Phosphate", Rna, Backbone, "P", "[*:1]P(=O)(O)[*:2]", &[(1, OH), (2, OH)]),
        // R14-5: the 2'-O-methyl sugar and the phosphorothioate link, so a
        // strand typed with those defaults reads back without an installed
        // library.
        ("mR", "2'-O-Methylribose", Rna, Backbone, "R", "[*:1]OC[C@H]1O[C@@H]([*:3])[C@H](OC)[C@@H]1O[*:2]", &[(1, H), (2, H), (3, OH)]),
        ("sP", "Phosphorothioate", Rna, Backbone, "P", "[*:1]P(=S)(O)[*:2]", &[(1, OH), (2, OH)]),
        // Bases, written from the glycosidic nitrogen.
        ("A", "Adenine", Rna, Branch, "A", "[*:1]N1C=NC2=C1N=CN=C2N", &[(1, H)]),
        ("C", "Cytosine", Rna, Branch, "C", "[*:1]N1C(=O)N=C(N)C=C1", &[(1, H)]),
        ("G", "Guanine", Rna, Branch, "G", "[*:1]N1C=NC2=C1N=C(N)NC2=O", &[(1, H)]),
        ("T", "Thymine", Rna, Branch, "T", "[*:1]N1C(=O)NC(=O)C(C)=C1", &[(1, H)]),
        ("U", "Uracil", Rna, Branch, "U", "[*:1]N1C(=O)NC(=O)C=C1", &[(1, H)]),
        // Linkers.
        ("PEG2", "Diethylene glycol", Chem, Unspecified, "", "[*:1]OCCOCCO[*:2]", &[(1, H), (2, H)]),
        ("SMCC", "Maleimidomethylcyclohexanecarbonyl (thiol adduct)", Chem, Unspecified, "", "[*:1]C(=O)C1CCC(CN2C(=O)CC([*:2])C2=O)CC1", &[(1, OH), (2, H)]),
    ]
};

/// Bondpaper's built-in BLOBs (R14-5), generic objects written for it:
/// (symbol, name).
const BLOBS: &[(&str, &str)] = &[
    ("Bead", "Bead"),
    ("Resin", "Solid-phase resin"),
    ("Surface", "Surface"),
    ("Particle", "Nanoparticle"),
    ("Antibody", "Antibody"),
    ("Protein", "Protein"),
];

#[derive(Clone, Debug, Default)]
pub struct Library {
    pub monomers: Vec<Monomer>,
    /// Entries left out, each with its file and reason.
    pub skipped: Vec<String>,
    /// Ambiguity codes (B, Z, X …) and deprecated entries, not loaded.
    pub not_loaded: usize,
    /// (file name, monomers loaded from it).
    pub sources: Vec<(String, usize)>,
}

impl Library {
    pub fn built_in() -> Self {
        let mut monomers: Vec<Monomer> = BUILT_IN
            .iter()
            .map(|&(s, n, p, r, nat, smi, caps)| Monomer::new(s, n, p, r, nat, smi, caps))
            .collect();
        // D-amino acids (R13-3): the mirror image of each chiral natural
        // residue, under the HELM symbol `d` + its letter (dA, dC …). They
        // follow the L forms, so a drawing without stereo reads as L.
        for &(s, n, p, r, nat, smi, caps) in BUILT_IN {
            if p == PolymerType::Peptide && s.len() == 1 && smi.contains('@') {
                monomers.push(Monomer::new(&format!("d{s}"), &format!("D-{n}"), p, r, nat, &mirrored(smi), caps))
            }
        }
        // Library metadata of the natural set (R14-5): every amino acid is
        // an α-amino acid; the chiral ones are L, their mirror images D.
        for m in monomers.iter_mut().filter(|m| m.polymer == PolymerType::Peptide) {
            let amino = m.has_r(1) && m.has_r(2);
            m.topology = if amino { "alpha" } else { "undetermined" }.into();
            m.stereo = if !amino || !m.smiles.contains('@') {
                "undetermined"
            } else if m.name.starts_with("D-") {
                "d"
            } else {
                "l"
            }
            .into();
        }
        // BLOBs (R14-5): Bondpaper's own few generic objects.
        for (s, n) in BLOBS {
            monomers.push(Monomer::blob(s, n, "built-in"))
        }
        let n = monomers.len();
        Library {
            monomers,
            sources: vec![("built-in".into(), n)],
            ..Default::default()
        }
    }
    pub fn find(&self, polymer: PolymerType, symbol: &str) -> Option<&Monomer> {
        self.monomers.iter().find(|m| m.polymer == polymer && m.symbol == symbol)
    }
    /// Reads a monomer file in the Pistoia / ChemDraw JSON shape: an array
    /// of objects with `symbol`, `polymerType`, `monomerType`, `smiles`,
    /// `naturalAnalog`, `name` and `rgroups` (`label` "R1", `capGroupName`
    /// or `capGroupSMILES`). Unknown fields are ignored; malformed entries
    /// are skipped and listed in `skipped`. Returns the number loaded.
    pub fn load_json(&mut self, text: &str, origin: &str) -> usize {
        let text = text.trim_start_matches('\u{feff}');
        if text.trim().is_empty() {
            self.sources.push((origin.into(), 0));
            return 0;
        }
        let v: serde_json::Value = match serde_json::from_str(text) {
            Ok(v) => v,
            Err(e) => {
                self.skipped.push(format!("{origin}: not a monomer file ({e})"));
                self.sources.push((origin.into(), 0));
                return 0;
            }
        };
        let entries = match &v {
            serde_json::Value::Array(a) => a.as_slice(),
            serde_json::Value::Object(o) => match o.get("monomers") {
                Some(serde_json::Value::Array(a)) => a.as_slice(),
                _ => &[][..],
            },
            _ => &[][..],
        };
        let mut n = 0;
        for (k, e) in entries.iter().enumerate() {
            match entry(e, origin) {
                Ok(Some(m)) => {
                    self.monomers.push(m);
                    n += 1
                }
                Ok(None) => self.not_loaded += 1,
                Err(why) => {
                    let sym = e.get("symbol").and_then(|s| s.as_str()).unwrap_or("?");
                    self.skipped.push(format!("{origin} #{}: {sym}: {why}", k + 1))
                }
            }
        }
        self.sources.push((origin.into(), n));
        n
    }
    /// Reads every `*.json` in `dir` (the natural, Pistoia and Signals files
    /// first, the user file last). The editor reads the files of the
    /// Monomer Libraries settings instead (R14-4); tests use this.
    #[cfg(test)]
    pub fn load_dir(&mut self, dir: &std::path::Path) -> usize {
        let Ok(rd) = std::fs::read_dir(dir) else {
            return 0;
        };
        let mut files: Vec<PathBuf> = rd
            .flatten()
            .map(|e| e.path())
            .filter(|p| p.extension().is_some_and(|x| x.eq_ignore_ascii_case("json")))
            .collect();
        let rank = |p: &PathBuf| {
            let n = p.file_name().map(|n| n.to_string_lossy().to_lowercase()).unwrap_or_default();
            (
                ["natural", "pistoia", "signals"]
                    .iter()
                    .position(|k| n.starts_with(k))
                    .unwrap_or(if n.starts_with("user") { 4 } else { 3 }),
                n,
            )
        };
        files.sort_by_key(rank);
        let mut total = 0;
        for f in files {
            let name = f.file_name().map(|n| n.to_string_lossy().into_owned()).unwrap_or_default();
            match std::fs::read(&f) {
                Ok(bytes) if bytes.len() <= 64 << 20 => total += self.load_json(&String::from_utf8_lossy(&bytes), &name),
                Ok(_) => self.skipped.push(format!("{name}: file too large")),
                Err(e) => self.skipped.push(format!("{name}: {e}")),
            }
        }
        total
    }
    /// One line for the status bar: what was loaded and what was skipped.
    pub fn summary(&self) -> String {
        let parts: Vec<String> = self.sources.iter().map(|(f, n)| format!("{f} {n}")).collect();
        let mut s = format!("Monomers: {}", parts.join(", "));
        if !self.skipped.is_empty() {
            s += &format!("; {} skipped", self.skipped.len())
        }
        s
    }
}

/// One JSON entry; `Ok(None)` for ambiguity codes and deprecated monomers.
fn entry(e: &serde_json::Value, origin: &str) -> std::result::Result<Option<Monomer>, String> {
    let s = |k: &str| e.get(k).and_then(|v| v.as_str()).map(str::trim).unwrap_or("");
    if !e.is_object() {
        return Err("not an object".into());
    }
    if e.get("deprecated").and_then(|v| v.as_bool()) == Some(true) || e.get("collectionType").is_some_and(|v| !v.is_null()) {
        return Ok(None);
    }
    let symbol = s("symbol");
    if symbol.is_empty() || symbol.len() > 64 || symbol.contains(|c: char| "[]{}().|$\"',".contains(c) || c.is_whitespace()) {
        return Err("missing or invalid symbol".into());
    }
    let polymer = PolymerType::parse(s("polymerType")).ok_or("unknown polymer type")?;
    let role = match s("monomerType") {
        "Backbone" => Role::Backbone,
        "Branch" => Role::Branch,
        _ => Role::Unspecified,
    };
    let smiles = s("smiles");
    if polymer == PolymerType::Blob {
        // A BLOB has no structure: only its symbol and name (R14-5).
        return Ok(Some(Monomer::blob(symbol, s("name"), origin)));
    }
    if smiles.is_empty() || !smiles.is_ascii() || smiles.len() > 4096 {
        return Err("missing SMILES".into());
    }
    if smiles.contains("[R") || smiles == "[*]" {
        // Placeholder structure of an ambiguity code.
        return Ok(None);
    }
    let mut caps: Vec<(u8, String)> = vec![];
    for r in e.get("rgroups").and_then(|v| v.as_array()).map(Vec::as_slice).unwrap_or(&[]) {
        let label = r.get("label").and_then(|v| v.as_str()).unwrap_or("");
        let n: u8 = label
            .strip_prefix('R')
            .and_then(|d| d.parse().ok())
            .filter(|n| (1..=32).contains(n))
            .ok_or_else(|| format!("bad R-group label {label:?}"))?;
        let name = r.get("capGroupName").and_then(|v| v.as_str()).unwrap_or("");
        let smi = r.get("capGroupSMILES").and_then(|v| v.as_str()).unwrap_or("");
        let cap = cap_element(name)
            .or_else(|| cap_element(smi))
            .ok_or_else(|| format!("unsupported cap {name:?}"))?;
        if caps.iter().any(|c| c.0 == n) {
            return Err(format!("R{n} listed twice"));
        }
        caps.push((n, cap))
    }
    caps.sort();
    let smiles = normalize_smiles(smiles, &caps);
    // Every R-group must be marked in the SMILES, and every mark listed.
    let marks = map_numbers(&smiles);
    let mut implicit = false;
    for (n, cap) in &caps {
        if marks.contains(n) {
            continue;
        }
        // R1 with a hydrogen cap may be left implicit; `build` places it and
        // the monomer is only loaded when that works (R13-5).
        if *n == 1 && cap == "H" {
            implicit = true;
            continue;
        }
        return Err(format!("R{n} is not marked in the SMILES"));
    }
    if let Some(m) = marks.iter().find(|m| !caps.iter().any(|c| c.0 == **m)) {
        return Err(format!("R{m} has no R-group entry"));
    }
    let name = s("name");
    if implicit {
        build(&smiles, &caps).map_err(|e| format!("{e} (R1 is not marked in the SMILES)"))?;
    }
    Ok(Some(Monomer {
        symbol: symbol.into(),
        name: if name.is_empty() { symbol.into() } else { name.into() },
        polymer,
        role,
        natural: s("naturalAnalog").into(),
        smiles,
        caps,
        origin: origin.into(),
        built: OnceLock::new(),
        stereo: s("stereoType").to_ascii_lowercase(),
        topology: s("topologyType").to_ascii_lowercase(),
    }))
}

/// Atom-map numbers in a SMILES (`[H:1]`, `[OH:12]`).
fn map_numbers(smiles: &str) -> Vec<u8> {
    let mut out = vec![];
    let mut rest = smiles;
    while let Some(s) = rest.find('[') {
        let Some(e) = rest[s..].find(']') else { break };
        let inner = &rest[s + 1..s + e];
        if let Some((_, d)) = inner.rsplit_once(':') {
            if let Ok(n) = d.parse::<u8>() {
                out.push(n)
            }
        }
        rest = &rest[s + e + 1..];
    }
    out
}

/// Where ChemDraw installs its monomer libraries.
pub fn chemdraw_dirs() -> Vec<PathBuf> {
    let base = std::env::var_os("ProgramData").map(PathBuf::from).unwrap_or_else(|| PathBuf::from("C:/ProgramData"));
    [base.join("RevvitySignalsSoftware/ChemDrawApplications/ChemDraw/ChemDraw Items/Monomers")]
        .into_iter()
        .filter(|d| d.is_dir())
        .collect()
}

/// The user's own library: `monomers.json` in Bondpaper's settings folder.
pub fn user_file() -> Option<PathBuf> {
    crate::stylesheets::dir().ok()?.parent().map(|p| p.join("monomers.json"))
}

/// The library the editor uses (R14-4: replaceable). Each library the
/// editor ever used stays alive for the rest of the session, so a
/// `&'static Monomer` taken from an earlier one stays valid; caches built
/// from a library (`residue_lib`'s label index, `helm_read`'s index) are
/// keyed by [`library_key`] and rebuild when the library changes. A new
/// library is made only by an explicit action (Preferences ▸ Monomer
/// Libraries, the Monomer Manager, opening a document that carries its
/// own monomers), so the memory kept is small.
///
/// The first use composes the library from the Monomer Libraries settings
/// (`crate::monomer_libs::compose`); under `cfg(test)` that is the built-in
/// set, and [`install`] replaces the library of the calling test thread
/// only, so tests do not see each other's monomers.
pub fn global() -> &'static Library {
    #[cfg(test)]
    if let Some(l) = TEST_LIB.with(|c| c.get()) {
        return l;
    }
    #[cfg(test)]
    {
        static BUILT_IN: OnceLock<Library> = OnceLock::new();
        BUILT_IN.get_or_init(Library::built_in)
    }
    #[cfg(not(test))]
    {
        if let Some(l) = *CURRENT.read().unwrap_or_else(|e| e.into_inner()) {
            return l;
        }
        let mut w = CURRENT.write().unwrap_or_else(|e| e.into_inner());
        if let Some(l) = *w {
            return l;
        }
        let l: &'static Library = Box::leak(Box::new(crate::monomer_libs::compose()));
        *w = Some(l);
        l
    }
}

#[cfg(not(test))]
static CURRENT: std::sync::RwLock<Option<&'static Library>> = std::sync::RwLock::new(None);
#[cfg(test)]
thread_local! {
    static TEST_LIB: std::cell::Cell<Option<&'static Library>> = const { std::cell::Cell::new(None) };
}
static GENERATION: std::sync::atomic::AtomicU64 = std::sync::atomic::AtomicU64::new(0);

/// Makes `lib` the editor's library (the calling test thread's under
/// `cfg(test)`). Label parses that may have read the old one are dropped.
pub fn install(lib: Library) -> &'static Library {
    let l: &'static Library = Box::leak(Box::new(lib));
    #[cfg(test)]
    TEST_LIB.with(|c| c.set(Some(l)));
    #[cfg(not(test))]
    {
        *CURRENT.write().unwrap_or_else(|e| e.into_inner()) = Some(l);
    }
    GENERATION.fetch_add(1, std::sync::atomic::Ordering::SeqCst);
    crate::labels::forget_cache();
    l
}

/// Number of libraries installed so far (for windows that cache lists).
pub fn generation() -> u64 {
    GENERATION.load(std::sync::atomic::Ordering::SeqCst)
}

/// Identity of a library for caches: libraries are never freed, so the
/// address of one is never reused by another.
pub fn library_key(lib: &Library) -> usize {
    lib as *const Library as usize
}

/// One JSON entry of a monomer file as a monomer (`Ok(None)` for
/// ambiguity codes and deprecated entries; R14-4).
pub fn parse_entry(e: &serde_json::Value, origin: &str) -> std::result::Result<Option<Monomer>, String> {
    entry(e, origin)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn caps_and_smiles_conventions() {
        assert_eq!(cap_element("H").as_deref(), Some("H"));
        assert_eq!(cap_element("OH").as_deref(), Some("O"));
        assert_eq!(cap_element("[*:2]O").as_deref(), Some("O"));
        assert_eq!(cap_element("[*:1][H]").as_deref(), Some("H"));
        assert_eq!(cap_element("NH2").as_deref(), Some("N"));
        assert_eq!(cap_element("Boc"), None);
        assert_eq!(normalize_smiles("[*:1]NCC(=O)[*:2]", &[]), "[H:1]NCC(=O)[H:2]");
        assert_eq!(map_numbers("[H:1]NCC([OH:2])=O"), [1, 2]);
    }

    #[test]
    fn every_built_in_monomer_builds() {
        let lib = Library::built_in();
        // A BLOB has no structure (R14-5).
        for m in lib.monomers.iter().filter(|m| m.polymer != PolymerType::Blob) {
            let b = m.build().unwrap_or_else(|e| panic!("{e}"));
            assert_eq!(b.attach.len(), m.caps.len(), "{}", m.symbol);
            for &(r, cap, at) in &b.attach {
                assert!(b.doc.find(cap, at).is_some(), "{} R{r}", m.symbol);
            }
        }
        // Free glycine is C2H5NO2.
        let g = lib.find(PolymerType::Peptide, "G").unwrap().build().unwrap();
        assert_eq!(g.doc.summary().0, "C2H5NO2");
    }
}
