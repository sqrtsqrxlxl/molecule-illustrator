//! Residues backed by the monomer library (R13-3).
//!
//! A contracted residue is a labeled atom ("Ala", "D-Ala", "Aib"). Round
//! 12 knew only the residues of Bondpaper's own nickname table; this module
//! lets any peptide monomer of the loaded libraries (built-in, ChemDraw's
//! installed Natural/Pistoia/Signals files read at run time, the user's
//! `monomers.json`) be a residue:
//!
//! - [`label_of`] / [`monomer_of`]: the label a monomer is drawn with and
//!   back. Natural L residues use the three-letter code, their mirror
//!   images `D-` + that code (the spelling ChemDraw's own program strings
//!   use for D-cysteine; unconfirmed for the others until the lead's
//!   biopolymer fixture exists), every other monomer its HELM symbol.
//! - [`nickname`]: the label's structure as a two-point nickname, the
//!   fallback of `crate::nicknames::nickname`, so formula, analysis,
//!   export and Expand Label work for these labels like for any other.
//!   Nickname structures carry no stereo (as every nickname); D and L are
//!   kept by the HELM routes below.
//! - [`component_helm`]: the HELM of a drawing part made only of
//!   contracted residues and termini, read from the labels. Expand
//!   Residues ([`expand_chain`]) and Copy As HELM ([`for_helm`]) build it
//!   with `crate::helm_build`, so the full-atom structure has the
//!   monomers' own stereocentres (Switch Amino Acid Stereo shows after
//!   Expand) and Copy As HELM writes `[dA]` for a D-Ala label.
//! - [`paste`]: Edit ▸ Paste Special ▸ HELM as a contracted chain.
//! - One-letter display ([`shown`], [`one_letter`], [`from_one_letter`])
//!   and Switch Amino Acid Stereo ([`mirror_label`]).
use crate::{
    biopoly::{self, Chain},
    files::Result,
    model::Doc,
    monomers::{Library, Monomer, PolymerType, Role},
};
use emath::Vec2 as V;
use std::collections::HashMap;
use std::sync::{OnceLock, RwLock};

// ------------------------------------------------------------------ labels

/// The residue label of a peptide monomer, or `None` when the monomer
/// cannot be drawn as one contracted residue (no R1 or R2, a symbol that
/// is an element or another nickname, an ambiguity code).
pub fn label_of(m: &Monomer, lib: &Library) -> Option<String> {
    if m.polymer != PolymerType::Peptide || m.role == Role::Branch || !m.has_r(1) || !m.has_r(2) {
        return None;
    }
    // A residue's ends are drawn as the H and OH termini (or hidden, which
    // reads the same): a monomer capped otherwise would change formula on
    // Expand and copy as another molecule (review R13: a user library
    // entry with an H cap on R2).
    let cap = |r: u8| m.caps.iter().find(|c| c.0 == r).map(|c| c.1.as_str());
    if cap(1) != Some("H") || cap(2) != Some("O") {
        return None;
    }
    let s = m.symbol.as_str();
    let mut cs = s.chars();
    // One-letter natural residues: their three-letter code.
    if let (Some(c), None) = (cs.next(), cs.next()) {
        return three(c).map(String::from);
    }
    // `d` + a natural letter: the mirror image of that residue.
    if let Some(rest) = s.strip_prefix('d') {
        let mut r = rest.chars();
        if let (Some(c), None) = (r.next(), r.next()) {
            if lib.find(PolymerType::Peptide, rest).is_some() {
                return three(c).map(|t| format!("D-{t}"));
            }
            return None;
        }
    }
    usable_symbol(s).then(|| s.to_string())
}

/// The three-letter code of a natural amino acid's letter, the 21st and
/// 22nd (selenocysteine U, pyrrolysine O) included.
fn three(c: char) -> Option<&'static str> {
    match c {
        'U' => Some("Sec"),
        'O' => Some("Pyl"),
        c => crate::sequence::three_letter(c),
    }
}

/// A HELM symbol that can stand as a label of its own: short, plain ASCII,
/// not an element, not a nucleotide label and not a nickname of another
/// kind (a built-in two-point nickname of the same name is the same
/// residue, as Aib or Nle).
pub(crate) fn usable_symbol(s: &str) -> bool {
    let n = s.chars().count();
    if !(2..=12).contains(&n)
        || !s.chars().all(|c| c.is_ascii_alphanumeric() || c == '-' || c == '_')
        || !s.chars().any(|c| c.is_ascii_alphabetic())
        || s.starts_with("D-")
        || crate::model::element(s).is_some()
        || formula_like(s)
        || crate::residue_keys::kind_of(s).is_some()
    {
        return false;
    }
    match crate::nicknames::builtin(s) {
        Some(smiles) => smiles.matches('*').count() == 2,
        None => !crate::nicknames::is_user(s),
    }
}

/// Text that reads as a condensed formula (element symbols and counts:
/// "NH2", "HOH", "CO2"): an atom label with that text is chemistry of its
/// own, never a library monomer (review R13: a user library symbol "NH2"
/// turned every amine label into a residue). No installed ChemDraw
/// peptide symbol is one.
fn formula_like(s: &str) -> bool {
    let b = s.as_bytes();
    let mut k = 0;
    while k < b.len() {
        if b[k].is_ascii_digit() {
            k += 1;
        } else if !b[k].is_ascii_uppercase() {
            return false;
        } else if k + 1 < b.len() && b[k + 1].is_ascii_lowercase() && crate::model::element(&s[k..k + 2]).is_some() {
            k += 2;
        } else if crate::model::element(&s[k..k + 1]).is_some() {
            k += 1;
        } else {
            return false;
        }
    }
    true
}

/// Labels of the global library: label → monomer, built once.
struct Index {
    by_label: HashMap<String, &'static Monomer>,
    by_symbol: HashMap<String, &'static Monomer>,
}

/// The index of the editor's current library, built once per library
/// (R14-4: the library can be replaced; libraries are never freed, so the
/// `&'static` monomers of an index stay valid).
fn index() -> &'static Index {
    index_in(crate::monomers::global())
}

fn index_in(lib: &'static Library) -> &'static Index {
    static IX: OnceLock<RwLock<HashMap<usize, &'static Index>>> = OnceLock::new();
    let key = crate::monomers::library_key(lib);
    let ix = IX.get_or_init(Default::default);
    if let Some(i) = ix.read().unwrap_or_else(|e| e.into_inner()).get(&key) {
        return i;
    }
    let made: &'static Index = Box::leak(Box::new(index_of(lib)));
    ix.write().unwrap_or_else(|e| e.into_inner()).entry(key).or_insert(made)
}

fn index_of(lib: &'static Library) -> Index {
    let mut by_label = HashMap::new();
    let mut by_symbol = HashMap::new();
    for m in lib.monomers.iter().filter(|m| m.polymer == PolymerType::Peptide) {
        by_symbol.entry(m.symbol.clone()).or_insert(m);
        if let Some(l) = label_of(m, lib) {
            // The first monomer with a label wins (the built-in set first).
            by_label.entry(l).or_insert(m);
        }
    }
    Index { by_label, by_symbol }
}

/// The library monomer a residue label stands for.
pub fn monomer_of(label: &str) -> Option<&'static Monomer> {
    if !plausible(label) {
        return None;
    }
    index().by_label.get(label).copied()
}

/// The monomer a residue label stands for in library `lib` (one the editor
/// used before, `crate::monomer_libs::keep_lost`).
pub fn monomer_in(label: &str, lib: &'static Library) -> Option<&'static Monomer> {
    if !plausible(label) {
        return None;
    }
    index_in(lib).by_label.get(label).copied()
}

/// The residue label of the peptide monomer with HELM symbol `symbol`.
pub fn peptide_label(symbol: &str) -> Option<String> {
    let m = index().by_symbol.get(symbol)?;
    let l = label_of(m, crate::monomers::global())?;
    // Another monomer may already own that label (a later library's
    // duplicate symbol): only the one the label reads back as counts.
    (monomer_of(&l).map(|x| x.symbol.as_str()) == Some(symbol)).then_some(l)
}

/// Cheap test before any library lookup: label text a monomer could have.
fn plausible(label: &str) -> bool {
    (2..=24).contains(&label.len()) && label.chars().all(|c| c.is_ascii_alphanumeric() || c == '-' || c == '_')
}

/// Nickname SMILES (two `*`, first the N side) of library-backed labels,
/// for `crate::nicknames::nickname` (leaked once per label, as user
/// nicknames are).
pub fn nickname(label: &str) -> Option<&'static str> {
    if !plausible(label) || crate::model::element(label).is_some() {
        return None;
    }
    // Per library (R14-4): a label can stand for another monomer, or for
    // none, once the library changes.
    type Cache = RwLock<HashMap<(usize, String), Option<&'static str>>>;
    static CACHE: OnceLock<Cache> = OnceLock::new();
    let cache = CACHE.get_or_init(Default::default);
    let key = (crate::monomers::library_key(crate::monomers::global()), label.to_string());
    if let Some(v) = cache.read().unwrap_or_else(|e| e.into_inner()).get(&key) {
        return *v;
    }
    let made = monomer_of(label)
        .and_then(nickname_smiles)
        .map(|s| &*Box::leak(s.into_boxed_str()));
    let mut w = cache.write().unwrap_or_else(|e| e.into_inner());
    if w.len() < 100_000 {
        w.insert(key, made);
    }
    made
}

/// The monomer's SMILES as a nickname: the caps of R1 and R2 become `*`
/// (R1 must come first in the text), the other caps stay as their element
/// (H caps are left out), stereo marks are dropped.
pub fn nickname_smiles(m: &Monomer) -> Option<String> {
    let s = &m.smiles;
    let mut out = String::new();
    let mut rest = s.as_str();
    let mut stars = vec![];
    while let Some(start) = rest.find('[') {
        let end = rest[start..].find(']')? + start;
        out += &rest[..start];
        let inner = &rest[start + 1..end];
        if inner.contains(['[', '(', ')']) {
            return None;
        }
        match inner.rsplit_once(':').and_then(|(_, n)| n.parse::<u8>().ok()) {
            Some(r) => {
                if r == 1 || r == 2 {
                    stars.push(r);
                    out += &format!("[*:{r}]");
                } else {
                    let cap = &m.caps.iter().find(|c| c.0 == r)?.1;
                    if cap != "H" {
                        out += cap
                    }
                }
            }
            None => {
                out.push('[');
                out += &inner.replace('@', "");
                out.push(']');
            }
        }
        rest = &rest[end + 1..];
    }
    out += rest;
    // A left-out H cap leaves an empty branch.
    let out = out.replace("()", "");
    stars.sort_unstable();
    if stars != [1, 2] {
        return None;
    }
    // The first `*` is the first attachment point: when R2 comes first in
    // the text, write the SMILES again starting from R1's cap.
    let out = if out.find("[*:1]") < out.find("[*:2]") {
        out
    } else {
        let d = crate::nicknames::parse(&out).ok()?;
        let r1 = d.atoms.iter().position(|a| a.e == "*" && a.map == 1)?;
        let order: Vec<usize> = std::iter::once(r1).chain((0..d.atoms.len()).filter(|&i| i != r1)).collect();
        let again = crate::nicknames::write(&d.subset(&order)).ok()?;
        if again.find("[*:1]")? > again.find("[*:2]")? {
            return None;
        }
        again
    };
    let out = out.replace("[*:1]", "*").replace("[*:2]", "*");
    // Only a SMILES the nickname reader takes is a nickname.
    crate::nicknames::parse(&out).is_ok().then_some(out)
}

/// True for a label Bondpaper draws as one residue of a sequence.
pub fn is_residue_label(label: &str) -> bool {
    biopoly::residue_kind(label).is_some()
}

// ------------------------------------------------------- one-letter style

/// The one-letter code a standard residue label shows in the one-letter
/// style: upper case for the L form, lower case for the D form. Other
/// residues keep their label.
pub fn one_letter(label: &str) -> Option<char> {
    let (d, base) = match label.strip_prefix("D-") {
        Some(b) => (true, b),
        None => (false, label),
    };
    let c = crate::sequence::AMINO_ACIDS.iter().find(|a| a.1 == base)?.0;
    Some(if d { c.to_ascii_lowercase() } else { c })
}

/// The residue label of a one-letter code shown in the one-letter style.
pub fn from_one_letter(c: char) -> Option<String> {
    let t = crate::sequence::three_letter(c.to_ascii_uppercase())?;
    Some(if c.is_ascii_lowercase() { format!("D-{t}") } else { t.to_string() })
}

/// The text atom `i` shows instead of its label: the one-letter code of a
/// standard residue of a sequence while its style is one-letter (its own,
/// else the document's: R16-3, `crate::residue_display`).
pub fn shown(d: &Doc, i: usize) -> Option<String> {
    if !crate::residue_display::one_letter(d, i) {
        return None;
    }
    let a = d.atoms.get(i)?;
    let c = one_letter(&a.e)?;
    // Only inside a sequence (a residue bonded to another one): that is
    // where the file marks the node as a peptide residue, so the code
    // reads back as the residue and not as an element.
    let in_sequence = d.bonds.iter().any(|b| (b.0 == i || b.1 == i) && biopoly::is_residue(d, b.0 + b.1 - i));
    in_sequence.then(|| c.to_string())
}

/// `SequenceType` for a peptide fragment of a document read from ChemDraw,
/// whose other attributes are kept as ChemDraw wrote them: written only
/// when the one-letter style no longer matches the kept value, so an
/// unchanged document gets nothing new.
pub fn kept_style_attr(d: &Doc, group: &[usize]) -> String {
    let Some(src) = &d.source else { return String::new() };
    let Some(&r) = group.iter().find(|&&i| biopoly::is_residue(d, i)) else { return String::new() };
    if biopoly::chain_at(d, r).is_none_or(|c| c.kind != PolymerType::Peptide || c.len() < 2) {
        return String::new();
    }
    let kept = group
        .iter()
        .map(|&j| crate::resave::fragment_handle(d, j))
        .find(|&h| h != 0)
        .and_then(|h| src.sets.get(&h))
        .and_then(|set| set.iter().find(|a| a.0 == "SequenceType").map(|a| a.1.as_str()));
    // The style most of the chain's residues show (R16-3: per residue).
    let one = biopoly::chain_at(d, r).is_some_and(|c| crate::residue_display::chain_one_letter(d, &c));
    let want = if one { "Peptide1" } else { "Peptide3" };
    match kept {
        Some(k) if k != want && matches!(k, "Peptide1" | "Peptide3") => format!(r#" SequenceType="{want}""#),
        None if one => format!(r#" SequenceType="{want}""#),
        _ => String::new(),
    }
}

// ------------------------------------------------------------ L and D

/// The label of the other stereo form of residue `label` (Ala ↔ D-Ala,
/// Nle ↔ dNle when the library has it). An error names why there is none.
pub fn mirror_label(label: &str) -> Result<String> {
    let lib = crate::monomers::global();
    let m = monomer_of(label).ok_or_else(|| format!("{label} is not a library residue"))?;
    if !m.smiles.contains('@') {
        return Err(format!("{label} has no stereocentre"));
    }
    let s = m.symbol.as_str();
    let other = match s.strip_prefix('d') {
        Some(rest) if lib.find(PolymerType::Peptide, rest).is_some() => rest.to_string(),
        _ => format!("d{s}"),
    };
    let o = lib.find(PolymerType::Peptide, &other).ok_or_else(|| format!("The monomer library has no other stereo form of {label}"))?;
    label_of(o, lib)
        .filter(|l| monomer_of(l).is_some_and(|x| x.symbol == other))
        .ok_or_else(|| format!("The other stereo form of {label} cannot be drawn as a residue"))
}

// ------------------------------------------------------ residues as HELM

/// The HELM of a drawing part (`atoms`, a whole connected part) made only
/// of contracted peptide residues of library monomers, "H"/"OH" termini
/// (or none), backbone bonds, head-to-tail ring closures and bridges at
/// their recorded attachment points (R3–R3 when none were recorded).
/// `None` for anything else.
pub fn component_helm(d: &Doc, atoms: &[usize]) -> Option<String> {
    let all = biopoly::chains(d);
    let mut chains: Vec<&Chain> = vec![];
    for c in &all {
        if c.residues.iter().any(|r| atoms.contains(r)) {
            chains.push(c)
        }
    }
    if chains.is_empty() || chains.iter().any(|c| c.kind != PolymerType::Peptide) {
        return None;
    }
    // Every atom of the part is a residue or a terminus of these chains.
    let mut place: HashMap<usize, (usize, usize)> = HashMap::new();
    let mut termini = vec![];
    // A C-terminal amide ("NH2", the amide of `crate::biopoly`'s termini)
    // is the library's `am` cap monomer; without it a chain with D
    // residues and an amide end was read through its labels, which carry
    // no stereo, and copied as the L peptide (review R13).
    let amide = crate::monomers::global().find(PolymerType::Peptide, "am").filter(|m| m.has_r(1) && !m.has_r(2));
    let mut amides = vec![false; chains.len()];
    // An N-terminal "Ac" is the library's `ac` cap monomer (R14-0).
    let acetyl = crate::monomers::global().find(PolymerType::Peptide, "ac").filter(|m| m.has_r(2) && !m.has_r(1));
    let mut acetyls = vec![false; chains.len()];
    for (k, c) in chains.iter().enumerate() {
        for (n, &r) in c.residues.iter().enumerate() {
            place.insert(r, (k, n));
        }
        match c.n_term.map(|t| d.atoms[t].e.as_str()) {
            None | Some("H") => {}
            Some("Ac") if acetyl.is_some() => acetyls[k] = true,
            _ => return None,
        }
        match c.c_term.map(|t| d.atoms[t].e.as_str()) {
            None | Some("OH") => {}
            Some("NH2") if amide.is_some() => amides[k] = true,
            _ => return None,
        }
        termini.extend(c.n_term);
        termini.extend(c.c_term);
    }
    if atoms.len() != place.len() + termini.len() || atoms.iter().any(|a| !place.contains_key(a) && !termini.contains(a)) {
        return None;
    }
    // `None` stands for an unknown monomer, written `?` (R14-3).
    let mono: Vec<Vec<Option<&Monomer>>> = chains
        .iter()
        .map(|c| {
            c.residues
                .iter()
                .map(|&r| if crate::helm_extra::is_unknown(d, r) { Some(None) } else { monomer_of(&d.atoms[r].e).map(Some) })
                .collect::<Option<Vec<_>>>()
        })
        .collect::<Option<Vec<_>>>()?;
    let mut links = vec![];
    for (k, b) in d.bonds.iter().enumerate() {
        let (x, y) = (b.0, b.1);
        if !atoms.contains(&x) {
            continue;
        }
        if b.2 != 1 {
            return None;
        }
        if termini.contains(&x) || termini.contains(&y) {
            continue;
        }
        let (Some(&(ka, na)), Some(&(kb, nb))) = (place.get(&x), place.get(&y)) else { return None };
        // A bridge joins the attachment points the Attachments window
        // recorded (R13-5; a side-chain pair when none were kept), even
        // between neighbours; any other bond is the backbone.
        let bridge = biopoly::bridge_points(d, k);
        // Both monomers need the attachment points a link uses.
        let has = |k: usize, n: usize, r: u8| mono[k][n].is_some_and(|m| m.has_r(r));
        if bridge.is_none() {
            // A second link on a backbone bond (R14-3).
            if let Some((ra, rb)) = d.meta(k).also {
                if !has(ka, na, ra) || !has(kb, nb, rb) {
                    return None;
                }
                links.push(format!("PEPTIDE{},PEPTIDE{},{}:R{ra}-{}:R{rb}", ka + 1, kb + 1, na + 1 + acetyls[ka] as usize, nb + 1 + acetyls[kb] as usize));
            }
            if ka == kb && na.abs_diff(nb) == 1 {
                continue;
            }
            let c = chains[ka];
            if ka == kb && c.cyclic && na.abs_diff(nb) + 1 == c.len() {
                continue;
            }
        }
        let (ra, rb) = bridge.unwrap_or((3, 3));
        if !has(ka, na, ra) || !has(kb, nb, rb) {
            return None;
        }
        // HELM positions count the acetyl cap.
        let (pa, pb) = (na + 1 + acetyls[ka] as usize, nb + 1 + acetyls[kb] as usize);
        links.push(format!("PEPTIDE{},PEPTIDE{},{pa}:R{ra}-{pb}:R{rb}", ka + 1, kb + 1));
    }
    let mut conns = vec![];
    for (k, c) in chains.iter().enumerate() {
        if c.cyclic {
            conns.push(format!("PEPTIDE{},PEPTIDE{},1:R1-{}:R2", k + 1, k + 1, c.len()))
        }
    }
    conns.extend(links);
    let polymers: Vec<String> = mono
        .iter()
        .enumerate()
        .map(|(k, ms)| {
            let mut ids: Vec<String> = acetyl.filter(|_| acetyls[k]).map(|m| m.helm_id()).into_iter().collect();
            ids.extend(ms.iter().map(|m| m.map_or_else(|| "?".into(), |m| m.helm_id())));
            if amides[k] {
                ids.extend(amide.map(|m| m.helm_id()));
            }
            format!("PEPTIDE{}{{{}}}", k + 1, ids.join("."))
        })
        .collect();
    Some(format!("{}${}$$$V2.0", polymers.join("|"), conns.join("|")))
}

/// The full-atom structure of a residue part, from its HELM, scaled to
/// `d`'s bond length and centred where the part was.
fn built_part(d: &Doc, atoms: &[usize]) -> Option<Doc> {
    let helm = component_helm(d, atoms)?;
    let mut built = crate::helm_build::structure(&helm, crate::monomers::global()).ok()?;
    let k = d.bond_length() / crate::model::L;
    let part = d.subset(atoms);
    let (lo, hi) = part.bounds();
    let (blo, bhi) = built.bounds();
    let (c, bc) = ((lo + hi) * 0.5, (blo + bhi) * 0.5);
    for a in &mut built.atoms {
        a.p = c + (a.p - bc) * k
    }
    Some(built)
}

/// The drawing Copy As HELM and Contract Residues read: every part made
/// only of contracted library residues is replaced by its full-atom
/// structure built from the monomers (so stereocentres are the monomers'
/// own); the rest is left as it is. Parts stay in drawing order. A drawing
/// with no library residue is lent as it is (R24-0: copying it for every
/// reading was slow when the heap is busy).
pub fn for_helm(d: &Doc) -> std::borrow::Cow<'_, Doc> {
    if !d.atoms.iter().any(|a| monomer_of(&a.e).is_some()) {
        return std::borrow::Cow::Borrowed(d);
    }
    let groups = d.groups();
    let built: Vec<Option<Doc>> = groups
        .iter()
        .map(|g| if g.iter().any(|&i| biopoly::is_residue(d, i)) { built_part(d, g) } else { None })
        .collect();
    if built.iter().all(Option::is_none) {
        return std::borrow::Cow::Borrowed(d);
    }
    let mut out = Doc::default();
    for (g, b) in groups.iter().zip(built) {
        let part = b.unwrap_or_else(|| d.subset(g));
        let offset = out.atoms.len();
        out.atoms.extend(part.atoms.iter().cloned());
        for (k, bond) in part.bonds.iter().enumerate() {
            out.bonds.push(crate::model::Bond(bond.0 + offset, bond.1 + offset, bond.2));
            let m = part.meta(k);
            if m != Default::default() {
                *out.meta_mut(out.bonds.len() - 1) = m
            }
        }
    }
    std::borrow::Cow::Owned(out)
}

/// Expand Residues through the monomer library: the chain's whole part is
/// replaced by the structure its HELM builds (with the monomers' stereo).
/// `None` when the part is not one [`component_helm`] reads; the caller
/// then expands the labels one by one.
pub fn expand_chain(d: &mut Doc, chain: &Chain) -> Option<Result<()>> {
    let start = *chain.residues.first()?;
    let mut part = d.component(start);
    part.sort_unstable();
    part.dedup();
    let built = built_part(d, &part).or_else(|| strand_part(d, chain, &part)).or_else(|| inline_part(d, &part))?;
    if d.atoms.len() - part.len() + built.atoms.len() > 5000 {
        return Some(Err("The expanded structure would have more than 5000 atoms".into()));
    }
    d.remove(part);
    let offset = d.atoms.len();
    d.atoms.extend(built.atoms.iter().cloned());
    for b in &built.bonds {
        d.link(b.0 + offset, b.1 + offset, b.2)
    }
    Some(Ok(()))
}

/// A DNA/RNA strand's part built from the HELM it copies as, so each
/// sugar keeps its library configuration (verify-15: strands were expanded
/// label by label, which carries no stereo, and Contract then read a
/// 2'-fluoro ribose `fR` back as its arabino isomer `aFR`). `None` (the
/// labels are expanded instead) unless the build is the same molecule as
/// the labels.
fn strand_part(d: &Doc, chain: &Chain, atoms: &[usize]) -> Option<Doc> {
    if chain.kind != PolymerType::Rna {
        return None;
    }
    let part = d.subset(atoms);
    let helm = crate::helm_read::helm_of(&part).ok()?;
    let mut built = crate::helm_build::structure(&helm, crate::monomers::global()).ok()?;
    if built.analyze().formula() != crate::labels::expanded_plain(&part).analyze().formula() {
        return None;
    }
    let k = d.bond_length() / crate::model::L;
    let (lo, hi) = part.bounds();
    let (blo, bhi) = built.bounds();
    let (c, bc) = ((lo + hi) * 0.5, (blo + bhi) * 0.5);
    for a in &mut built.atoms {
        a.p = c + (a.p - bc) * k
    }
    Some(built)
}

/// A peptide part whose sequence is split into several chains by the atoms
/// of inline-SMILES residues between them (a pasted or reopened
/// `A.[inline].G`), built from the HELM it copies as, so every residue
/// keeps its configuration (verify-17: Expand Residues expanded one of the
/// pieces only, label by label). `None` (the chain's labels are expanded
/// instead) for a part of one chain, or unless the build is the same
/// molecule as the labels.
fn inline_part(d: &Doc, atoms: &[usize]) -> Option<Doc> {
    let chains: Vec<Chain> = biopoly::chains(d).into_iter().filter(|c| c.residues.iter().any(|r| atoms.binary_search(r).is_ok())).collect();
    if chains.len() < 2 || chains.iter().any(|c| c.kind != PolymerType::Peptide) {
        return None;
    }
    let part = d.subset(atoms);
    let helm = crate::helm_read::helm_of(&part).ok()?;
    if !helm.contains("[*:") {
        return None;
    }
    let mut built = crate::helm_build::structure(&helm, crate::monomers::global()).ok()?;
    if built.analyze().formula() != crate::labels::expanded_plain(&part).analyze().formula() {
        return None;
    }
    let k = d.bond_length() / crate::model::L;
    let (lo, hi) = part.bounds();
    let (blo, bhi) = built.bounds();
    let (c, bc) = ((lo + hi) * 0.5, (blo + bhi) * 0.5);
    for a in &mut built.atoms {
        a.p = c + (a.p - bc) * k
    }
    Some(built)
}

/// Edit ▸ Paste Special ▸ HELM: the contracted residue chain when every
/// polymer is a peptide of library residues (true), else the full-atom
/// structure (false). The HELM is built first either way, so its errors
/// (unknown monomer, a point linked twice, too large) are the same.
pub fn paste(text: &str, target: &Doc) -> Result<(Doc, bool)> {
    // BLOB polymers are drawn as boxes on the rest (R14-5).
    if let Some(r) = crate::blob::paste(text, target) {
        return r;
    }
    let lib = crate::monomers::global();
    let h = crate::helm::Helm::parse(text)?;
    // A HELM with unknown monomers (`?`) has no full structure: it can only
    // be drawn as residues (R14-3).
    let unknown = crate::helm_extra::has_unknown(&h);
    let full = match crate::helm_build::to_doc(&h, lib) {
        Ok(f) => Some(f),
        Err(_) if unknown => None,
        Err(e) => return Err(e),
    };
    let step = (target.bond_length() * 0.52).max(12.);
    // Peptides, and DNA/RNA strands while `helm_extra::STRANDS_AS_RESIDUES`
    // says so (R14-3; R13-3 drew strands atom by atom).
    if crate::helm_extra::pastes_as_residues(&h) {
        match biopoly::contracted(&h, V::ZERO, &target.display.bio, step) {
            // The residues must be the same molecule as the full build.
            Ok(d) => match &full {
                Some(f) if d.analyze().formula() == f.analyze().formula() => return Ok((d, true)),
                None => return Ok((d, true)),
                _ => {}
            },
            Err(e) if full.is_none() => return Err(e),
            Err(_) => {}
        }
    }
    // Inline-SMILES residues between library residues (R17-1): the
    // library residues as labels, the inline ones as their atoms.
    if let Some(f) = &full {
        if let Some(mut mixed) = crate::inline_chain::paste(&h, target, f, step) {
            // Inline residues only: a molecule of atoms, laid out as one
            // (R20-1: a ring of two inline residues closed by a long bond).
            if !(0..mixed.atoms.len()).any(|i| biopoly::is_residue(&mixed, i)) {
                let all = vec![true; mixed.atoms.len()];
                crate::expansion_layout::tidy(&mut mixed, &all);
            }
            return Ok((mixed, true));
        }
    }
    // The full-atom structure, with no stretched ring closure or cross-link
    // (R20-1).
    let full = full.map(|mut f| {
        let all = vec![true; f.atoms.len()];
        crate::expansion_layout::tidy(&mut f, &all);
        f
    });
    full.map(|f| (f, false)).ok_or_else(|| "This HELM has unknown monomers (?) and cannot be drawn as residues".into())
}

// ------------------------------------------------------------- commands

use crate::editor::Editor;

impl Editor {
    /// Residues the selection names: the selected ones, else every residue
    /// of the one sequence in the drawing.
    fn bio_targets(&self) -> Vec<usize> {
        let picked: Vec<usize> = self.selection.atoms.iter().copied().filter(|&i| biopoly::is_residue(&self.doc, i)).collect();
        if !picked.is_empty() {
            return picked;
        }
        biopoly::chain_of(&self.doc, &[]).map(|c| c.residues).unwrap_or_default()
    }
    /// Structure ▸ Biopolymer ▸ Switch Amino Acid Stereo: each selected
    /// residue (or the whole sequence) to its other stereo form, L ↔ D.
    pub fn bio_switch_stereo(&mut self) {
        let targets = self.bio_targets();
        if targets.is_empty() {
            self.error = Some("Select residues of a sequence".into());
            return;
        }
        let mut d = self.doc.clone();
        let mut done = 0;
        let mut why = None;
        for i in targets {
            match mirror_label(&d.atoms[i].e).and_then(|l| biopoly::replace(&mut d, i, &l)) {
                Ok(()) => done += 1,
                Err(e) => why = why.or(Some(e)),
            }
        }
        if done == 0 {
            self.error = Some(why.unwrap_or_else(|| "No residue to switch".into()));
            return;
        }
        // A label ChemDraw wrote no longer matches.
        for a in &mut d.atoms {
            if a.written.as_ref().is_some_and(|w| w.sig.e != a.e) {
                a.written = None
            }
        }
        self.cmds.action = Some("Switch Amino Acid Stereo".into());
        self.status = format!("Switched {done} residue{}", if done == 1 { "" } else { "s" });
        self.change(d)
    }
    /// Structure ▸ Biopolymer ▸ Toggle Standard Amino Acid Style: each
    /// targeted residue flips between its one-letter and three-letter code
    /// by its own state, as ChemDraw 23 does (R16-3, fixtures 41f/41g;
    /// `crate::residue_display`).
    pub fn bio_toggle_style(&mut self) {
        let mut d = self.doc.clone();
        let n = match crate::residue_display::style_targets(self) {
            Some(t) => crate::residue_display::toggle_style(&mut d, &t),
            // Nothing picked: every residue of the drawing, the document's
            // default with them.
            None => crate::residue_display::toggle_style_everywhere(&mut d),
        };
        if n == 0 && d == self.doc {
            // (Aib, Nle and the like have no one-letter code.)
            self.status = "No standard amino acid to restyle there".into();
            return;
        }
        self.cmds.action = Some("Toggle Amino Acid Style".into());
        self.status = format!("Amino acid style switched on {n} residue{}", if n == 1 { "" } else { "s" });
        self.change(d)
    }
    /// Structure ▸ Biopolymer ▸ Replace Current Monomer: the selected
    /// residues (or the one at the insertion point) become the monomer
    /// chosen in the Monomers window.
    pub fn bio_replace(&mut self) {
        let Some(label) = self.bio.label() else {
            self.error = Some("Choose a monomer in the Monomers window first".into());
            return;
        };
        let mut targets: Vec<usize> = self.selection.atoms.iter().copied().filter(|&i| biopoly::is_residue(&self.doc, i)).collect();
        if targets.is_empty() {
            targets.extend(self.bio.cursor.get().filter(|&i| i < self.doc.atoms.len() && biopoly::is_residue(&self.doc, i)));
        }
        if targets.is_empty() {
            self.error = Some("Select the residues to replace".into());
            return;
        }
        let kind = biopoly::residue_kind(&label);
        let mut d = self.doc.clone();
        for &i in &targets {
            if biopoly::residue_kind(&d.atoms[i].e) != kind {
                self.error = Some(format!("{} is not the same kind of monomer as {label}", d.atoms[i].e));
                return;
            }
            // A nucleotide takes the form of its place with the tab's
            // defaults (a phosphorothioate default stays one in the middle
            // of a strand), as Alt+click with the Monomer tool does.
            let first = biopoly::chain_at(&d, i).is_some_and(|c| c.index_of(i) == Some(0));
            let label = self.bio.label_for(first).unwrap_or_else(|| label.clone());
            if let Err(e) = biopoly::replace(&mut d, i, &label) {
                self.error = Some(e);
                return;
            }
        }
        self.cmds.action = Some("Replace Monomer".into());
        self.status = format!("Replaced {} residue{} with {label}", targets.len(), if targets.len() == 1 { "" } else { "s" });
        self.change(d)
    }
}
