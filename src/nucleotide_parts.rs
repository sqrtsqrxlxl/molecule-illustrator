//! R15-3: any sugar × base × phosphate of the monomer library as one
//! nucleotide residue.
//!
//! Bondpaper draws a nucleotide of a strand as one residue label. Round 14
//! only knew the labels of its nickname table (`rA`, `DNAC`, `sOMeRNAG` …),
//! so the default sugar could only be R, dR or mR and the phosphate P or
//! sP, and a HELM strand with any other part (LNA `[LR]`, MOE `[MOE]`,
//! 5-methylcytosine `[5meC]`) pasted atom by atom. This module makes the
//! label and its structure from the three library monomers instead:
//!
//! - Label: `sugar(base)` for a nucleoside (the first residue of a strand,
//!   5'-OH) and `phosphate-sugar(base)` for a nucleotide that carries the
//!   phosphate joining it to the one before (`LR(A)`, `sP-LR(C)`,
//!   `P-MOE(5meC)`), the HELM symbols in strand order. This is Bondpaper's
//!   own spelling: what ChemDraw shows on such a residue has not been seen
//!   (unconfirmed until the lead's fixture 44).
//! - Structure ([`nickname`]): the sugar's R3 joined to the base's R1, the
//!   phosphate's R2 to the sugar's R1; the remaining R1 (phosphate, else
//!   sugar) is the first `*`, the sugar's R2 the second, as in the nickname
//!   table (`dA` = `*OCC1…C1O*`, `DNAA` = `*P(=O)(O)OCC1…C1O*`). Stereo marks
//!   are dropped, as for every nickname; Copy As HELM reads the residues
//!   back by their structure.
//! - [`residue_label`] keeps the nickname-table labels wherever the table
//!   has both forms of a nucleotide (R, dR and mR with A, C, G, T or U; P
//!   and sP), so existing strands and files are unchanged, and makes the
//!   rest. A label is only made when the library has all three parts and
//!   the points that can end a strand carry the cap a drawn end gets (H on
//!   an oxygen, OH on a phosphorus), so a strand of these residues is the
//!   same molecule as its HELM.
use crate::files::Result;
use crate::model::Doc;
use crate::monomer_window::Part;
use crate::monomers::{Library, Monomer, PolymerType};
use std::collections::HashMap;
use std::sync::{OnceLock, RwLock};

/// Nickname-table sugars: HELM symbol → (nucleoside label prefix,
/// 5'-phosphate label prefix).
const TABLE_SUGARS: &[(&str, &str, &str)] = &[("R", "r", "RNA"), ("dR", "d", "DNA"), ("mR", "m", "OMeRNA")];
/// Nickname-table phosphates: HELM symbol → prefix before the 5'-phosphate
/// form.
const TABLE_LINKS: &[(&str, &str)] = &[("P", ""), ("sP", "s")];

/// The longest generated label Bondpaper accepts.
const MAX_LABEL: usize = 48;

/// A generated nucleotide label read back into its parts.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Generated {
    /// The phosphate on the 5' side, `None` for the nucleoside form.
    pub phosphate: Option<String>,
    pub sugar: String,
    pub base: String,
    /// The structure as a two-point nickname SMILES.
    pub smiles: &'static str,
}

/// The generated label of these parts (no library check).
pub fn label(sugar: &str, base: &str, phosphate: Option<&str>) -> String {
    match phosphate {
        Some(p) => format!("{p}-{sugar}({base})"),
        None => format!("{sugar}({base})"),
    }
}

/// A HELM symbol that can stand in a generated label.
fn symbol_ok(s: &str) -> bool {
    (1..=16).contains(&s.len()) && s.chars().all(|c| c.is_ascii_alphanumeric() || c == '-' || c == '_')
}

/// The library monomer `symbol` when it is a nucleotide part `part`
/// with the attachment points (and caps) a residue needs.
fn part<'a>(lib: &'a Library, symbol: &str, part: Part) -> Option<&'a Monomer> {
    let m = lib.find(PolymerType::Rna, symbol)?;
    if crate::monomer_window::part_of(m) != Some(part) || m.build().is_err() {
        return None;
    }
    let ok = match part {
        Part::Sugar => terminal_cap(m, 1) && terminal_cap(m, 2) && m.has_r(3),
        Part::Base => m.has_r(1),
        Part::Phosphate => terminal_cap(m, 1) && m.has_r(2) && !m.has_r(3),
    };
    ok.then_some(m)
}

/// True when point `r` of `m` is capped the way a strand end is drawn
/// (`crate::biopoly::point_cap`): OH on a phosphorus or an acyl carbon, H
/// on anything else. Only then is a strand of these residues the molecule
/// its HELM builds (the usual sugars: H on the 5'- and 3'-oxygens; the
/// usual phosphates: OH on the phosphorus).
fn terminal_cap(m: &Monomer, r: u8) -> bool {
    let Ok(b) = m.build() else { return false };
    let Some(&(_, cap, at)) = b.attach.iter().find(|x| x.0 == r) else { return false };
    let d = &b.doc;
    let acyl = d.atoms[at].e == "P"
        || d.bonds.iter().any(|x| (x.0 == at || x.1 == at) && d.atoms[x.0 + x.1 - at].e == "O" && crate::model::bond_order(x.2) == 2.);
    d.atoms[cap].e == if acyl { "O" } else { "H" }
}

/// Text that has the shape of a generated label: (text before `(`, base).
fn shape(label: &str) -> Option<(&str, &str)> {
    if label.len() > MAX_LABEL {
        return None;
    }
    let body = label.strip_suffix(')')?;
    let open = body.find('(')?;
    let (head, base) = (&body[..open], &body[open + 1..]);
    (!head.is_empty() && symbol_ok(base) && head.chars().all(|c| c.is_ascii_alphanumeric() || c == '-' || c == '_')).then_some((head, base))
}

/// The parts of a generated label in library `lib`: (phosphate, sugar,
/// base) monomers.
fn parts_in<'a>(lib: &'a Library, label: &str) -> Option<(Option<&'a Monomer>, &'a Monomer, &'a Monomer)> {
    let (head, base) = shape(label)?;
    let b = part(lib, base, Part::Base)?;
    if let Some(s) = symbol_ok(head).then(|| part(lib, head, Part::Sugar)).flatten() {
        return Some((None, s, b));
    }
    // `phosphate-sugar`: the first split where both are library parts.
    head.match_indices('-').find_map(|(k, _)| {
        let (p, s) = (&head[..k], &head[k + 1..]);
        if !symbol_ok(p) || !symbol_ok(s) {
            return None;
        }
        Some((Some(part(lib, p, Part::Phosphate)?), part(lib, s, Part::Sugar)?, b))
    })
}

/// The structure of a nucleotide made of these monomers, as a two-point
/// nickname SMILES (first `*` the 5' side). `None` when the parts do not
/// join.
fn structure(phosphate: Option<&Monomer>, sugar: &Monomer, base: &Monomer) -> Option<String> {
    let mut d = Doc::default();
    // (R, cap, attachment atom) of each part, offset into `d`.
    let mut add = |m: &Monomer| -> Option<Vec<(u8, usize, usize)>> {
        let b = m.build().ok()?;
        let off = d.atoms.len();
        d.atoms.extend(b.doc.atoms.iter().cloned());
        for bond in &b.doc.bonds {
            // Wedges become plain single bonds: nicknames carry no stereo.
            let k = if matches!(bond.2, 4 | 5 | 15 | 16) { 1 } else { bond.2 };
            d.bonds.push(crate::model::Bond(bond.0 + off, bond.1 + off, k));
        }
        Some(b.attach.iter().map(|&(r, c, a)| (r, c + off, a + off)).collect())
    };
    let s = add(sugar)?;
    let b = add(base)?;
    let p = match phosphate {
        Some(m) => Some(add(m)?),
        None => None,
    };
    let at = |v: &[(u8, usize, usize)], r: u8| v.iter().find(|x| x.0 == r).map(|x| (x.1, x.2));
    let mut drop = vec![];
    // Sugar R3 – base R1 (the glycosidic bond).
    let (s3, sa3) = at(&s, 3)?;
    let (b1, ba1) = at(&b, 1)?;
    d.link(sa3, ba1, 1);
    drop.extend([s3, b1]);
    // The base's other points (none in the usual bases) keep their caps.
    let (s1, sa1) = at(&s, 1)?;
    let (s2, _) = at(&s, 2)?;
    let star1 = match &p {
        Some(p) => {
            let (p2, pa2) = at(p, 2)?;
            d.link(pa2, sa1, 1);
            drop.extend([p2, s1]);
            at(p, 1)?.0
        }
        None => s1,
    };
    for (i, map) in [(star1, 1), (s2, 2)] {
        let a = &mut d.atoms[i];
        a.e = "*".into();
        a.map = map;
        a.q = 0;
        a.isotope = 0;
        a.fixed_h = None;
    }
    let order: Vec<usize> = std::iter::once(star1).chain((0..d.atoms.len()).filter(|&i| i != star1 && !drop.contains(&i))).collect();
    let text = crate::nicknames::write(&d.subset(&order)).ok()?;
    // Nicknames carry no stereo.
    let text: String = text.chars().filter(|c| !matches!(c, '@' | '/' | '\\')).collect();
    if text.find("[*:1]")? > text.find("[*:2]")? {
        return None;
    }
    let text = text.replace("[*:1]", "*").replace("[*:2]", "*");
    let back = crate::nicknames::parse(&text).ok()?;
    (back.atoms.iter().filter(|a| a.e == "*").count() == 2).then_some(text)
}

/// The generated label `label` read in the editor's library, with its
/// structure (cached per library and label, leaked once as nicknames are).
pub fn resolve(label: &str) -> Option<&'static Generated> {
    shape(label)?;
    type Cache = RwLock<HashMap<(usize, String), Option<&'static Generated>>>;
    static CACHE: OnceLock<Cache> = OnceLock::new();
    let lib = crate::monomers::global();
    let cache = CACHE.get_or_init(Default::default);
    let key = (crate::monomers::library_key(lib), label.to_string());
    if let Some(v) = cache.read().unwrap_or_else(|e| e.into_inner()).get(&key) {
        return *v;
    }
    let made = parts_in(lib, label).and_then(|(p, s, b)| {
        let smiles = structure(p, s, b)?;
        Some(&*Box::leak(Box::new(Generated {
            phosphate: p.map(|m| m.symbol.clone()),
            sugar: s.symbol.clone(),
            base: b.symbol.clone(),
            smiles: Box::leak(smiles.into_boxed_str()),
        })))
    });
    let mut w = cache.write().unwrap_or_else(|e| e.into_inner());
    if w.len() < 100_000 {
        w.insert(key, made);
    }
    made
}

/// Nickname SMILES of a generated label, for `crate::nicknames::nickname`.
pub fn nickname(label: &str) -> Option<&'static str> {
    resolve(label).map(|g| g.smiles)
}

/// True for a generated nucleotide label the library can draw.
pub fn is_generated(label: &str) -> bool {
    resolve(label).is_some()
}

/// True when generated label `label` is a DNA nucleotide (deoxyribose).
pub fn is_dna(label: &str) -> bool {
    resolve(label).is_some_and(|g| g.sugar == "dR")
}

/// The one-letter natural analog of the base of generated label `label`
/// (`5meC` → C), for residue colours and base hotkeys.
pub fn base_letter(label: &str) -> Option<char> {
    let g = resolve(label)?;
    let m = crate::monomers::global().find(PolymerType::Rna, &g.base)?;
    let mut n = m.natural.chars();
    match (n.next(), n.next()) {
        (Some(c), None) if c.is_ascii_alphabetic() => Some(c.to_ascii_uppercase()),
        _ => g.base.chars().next(),
    }
}

/// Generated label `label` with base `base` instead (a base hotkey), when
/// the library can draw it.
pub fn with_base(label: &str, base: &str) -> Option<String> {
    let g = resolve(label)?;
    let out = self::label(&g.sugar, base, g.phosphate.as_deref());
    is_generated(&out).then_some(out)
}

/// The same generated nucleoside with a phosphate (P) on its 5' side.
pub fn phosphate_form(label: &str) -> Option<String> {
    let g = resolve(label)?;
    if g.phosphate.is_some() {
        return None;
    }
    let out = self::label(&g.sugar, &g.base, Some("P"));
    is_generated(&out).then_some(out)
}

/// The nucleoside of a generated 5'-phosphate form (`sP-LR(A)` → `LR(A)`).
pub fn nucleoside_form(label: &str) -> Option<String> {
    let g = resolve(label)?;
    g.phosphate.as_ref()?;
    let out = self::label(&g.sugar, &g.base, None);
    is_generated(&out).then_some(out)
}

/// The nickname-table label of a nucleotide, when the table has both its
/// nucleoside and its 5'-phosphate form (and the phosphorothioate form for
/// sP).
fn table_label(sugar: &str, base: &str, phosphate: Option<&str>) -> Option<String> {
    let &(_, nuc, pho) = TABLE_SUGARS.iter().find(|s| s.0 == sugar)?;
    if base.chars().count() != 1 || !"ACGTU".contains(base) {
        return None;
    }
    let known = |l: &str| crate::nicknames::builtin(l).is_some();
    let (n, p) = (format!("{nuc}{base}"), format!("{pho}{base}"));
    if !known(&n) || !known(&p) {
        return None;
    }
    match phosphate {
        None => Some(n),
        Some(ph) => {
            let &(_, s) = TABLE_LINKS.iter().find(|l| l.0 == ph)?;
            let out = format!("{s}{p}");
            known(&out).then_some(out)
        }
    }
}

/// The residue label of the nucleotide made of library parts `sugar`,
/// `base` and (for every residue after the first) the `phosphate` on its
/// 5' side: the nickname-table label where the table has the nucleotide,
/// else a generated one. An error names the part the library lacks.
pub fn residue_label(sugar: &str, base: &str, phosphate: Option<&str>) -> Result<String> {
    // The table label only where the table has both forms (`table_label`
    // checks), so the first and the later residues of a strand are spelled
    // alike.
    if let Some(l) = table_label(sugar, base, phosphate) {
        return Ok(l);
    }
    let lib = crate::monomers::global();
    if !symbol_ok(sugar) || part(lib, sugar, Part::Sugar).is_none() {
        return Err(format!("The monomer library has no sugar {sugar} that can be drawn as part of a residue"));
    }
    if !symbol_ok(base) || part(lib, base, Part::Base).is_none() {
        return Err(format!("The monomer library has no base {base} that can be drawn as part of a residue"));
    }
    if let Some(p) = phosphate {
        if !symbol_ok(p) || part(lib, p, Part::Phosphate).is_none() {
            return Err(format!("The monomer library has no phosphate {p} that can be drawn as part of a residue"));
        }
    }
    let out = label(sugar, base, phosphate);
    if resolve(&out).is_some() {
        Ok(out)
    } else {
        Err(format!("Bondpaper cannot join {sugar}, {base} and {} into one residue", phosphate.unwrap_or("a 5'-OH")))
    }
}

/// The HELM parts of nucleotide residue `label`: (the phosphate on its 5'
/// side, sugar, base), for a generated label or one of the nickname table
/// (`dA`, `DNAC`, `sRNAG` …). R16-1 writes a residue as these three
/// monomer nodes.
pub fn parts_of(label: &str) -> Option<(Option<String>, String, String)> {
    if let Some(g) = resolve(label) {
        return Some((g.phosphate.clone(), g.sugar.clone(), g.base.clone()));
    }
    for &(sugar, ..) in TABLE_SUGARS {
        for base in ["A", "C", "G", "T", "U"] {
            for p in [None, Some("P"), Some("sP")] {
                if table_label(sugar, base, p).as_deref() == Some(label) {
                    return Some((p.map(str::to_string), sugar.to_string(), base.to_string()));
                }
            }
        }
    }
    None
}
