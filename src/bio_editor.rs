//! File ▸ Biomolecule Editor (R13-7).
//!
//! A window that shows one biopolymer three ways, editable in each and
//! kept in sync:
//!
//! - **HELM**: the HELM 2.0 text (`crate::helm`).
//! - **Sequence**: one line per simple polymer, Bondpaper's own plain
//!   notation (see [`to_sequence`] / [`from_sequence`]):
//!   `Peptide 1: cyclo(ACD[Aib]E)`, `Peptide 1: Ala-D-Ala-Aib`,
//!   `DNA 1: ACGT`, `RNA 2: ACGU`, `Chem 1: [SMCC]`. Single-letter codes
//!   run together, a longer symbol is written in brackets, a lower-case
//!   letter is the D form of a residue, `cyclo(…)` is a head-to-tail ring
//!   and `{…}` holds a HELM unit the notation cannot spell (a modified
//!   nucleotide, a repeat).
//! - **Residues**: a list of the monomers with their library details
//!   (name, natural analog, attachment points and caps, library, formula),
//!   where a monomer can be changed, deleted or inserted; connections are
//!   renumbered.
//!
//! The draft is a [`Helm`]; an edit in one view that parses and builds
//! (`crate::helm_build`) becomes the draft and rewrites the other two
//! views; an edit that does not shows its error and changes nothing.
//! Apply replaces the biopolymer the editor was opened on (the whole
//! connected part, termini and cross-linked chains included) in one undo
//! step, at the same place, as residues when it was drawn as residues
//! (`crate::residue_lib::paste`, the same route as Paste Special ▸ HELM)
//! or as atoms when it was drawn as atoms. Opened with nothing selected,
//! Apply puts the biopolymer in a new document.
use crate::editor::Editor;
use crate::files::Result;
use crate::helm::{Connection, Elem, Helm, Polymer, Unit};
use crate::model::Doc;
use crate::monomers::{Library, PolymerType};
use emath::Vec2 as V;

/// Most monomers one polymer of the draft may expand to.
const LIMIT: usize = 5000;

/// The view an edit came from.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub enum View {
    #[default]
    Helm,
    Sequence,
    Residues,
}

/// One row of the residue list: a monomer of the draft.
#[derive(Clone, Debug, PartialEq)]
pub struct Row {
    /// Index of the polymer in the draft.
    pub polymer: usize,
    /// HELM position (1-based, branches counted).
    pub pos: usize,
    pub kind: PolymerType,
    pub id: String,
    /// A base, written in parentheses.
    pub branch: bool,
    /// The text field of the row.
    pub text: String,
}

/// What Apply replaces: the drawing part the editor was opened on.
#[derive(Clone, Debug, PartialEq)]
pub struct Target {
    pub atoms: Vec<usize>,
    /// The part as it was, to notice a drawing changed in the meantime.
    pub part: Doc,
    /// Drawn as contracted residues (else as atoms).
    pub residues: bool,
}

/// State of the Biomolecule Editor window.
#[derive(Clone, Debug, Default)]
pub struct BioEditor {
    pub open: bool,
    pub helm: String,
    pub sequence: String,
    pub rows: Vec<Row>,
    /// The sequence view writes one-letter codes (else three-letter).
    pub one_letter: bool,
    /// The last valid content.
    pub draft: Option<Helm>,
    /// Error of the last edit, and the view it came from.
    pub message: Option<(View, String)>,
    /// Formula, mass and counts of the draft.
    pub summary: String,
    pub target: Option<Target>,
    /// Residue list row whose details are shown.
    pub picked: Option<usize>,
    /// Text of the monomer Insert adds.
    pub insert: String,
}

fn lib() -> &'static Library {
    crate::monomers::global()
}

fn elem(id: &str) -> Elem {
    Elem { id: id.into(), bracket: id.chars().count() > 1, branch: false, note: None }
}

// ------------------------------------------------------------ checking

/// Builds `h` with the monomer library: the structure, or the error the
/// builder gives (unknown monomer, a point linked twice, too large).
pub fn check(h: &Helm) -> Result<Doc> {
    if h.polymers.is_empty() {
        return Err("No polymer: type a sequence or a HELM string".into());
    }
    let text = h.write();
    let again = Helm::parse(&text)?;
    if &again != h {
        return Err("This HELM does not read back the same".into());
    }
    for p in &h.polymers {
        if p.kind != PolymerType::Blob && p.expanded(LIMIT)?.is_empty() {
            return Err(format!("{} has no monomers", p.id));
        }
    }
    if crate::helm_extra::has_unknown(h) {
        // `?` has no structure (R14-3): the residues Paste Special draws,
        // whose formula leaves it out (verify-14: the editor refused a
        // chain with an unknown monomer as "not a biopolymer").
        return crate::residue_lib::paste(&text, &Doc::default()).map(|x| x.0);
    }
    crate::helm_build::to_doc(h, lib())
}

fn summary(h: &Helm, built: &Doc) -> String {
    let a = built.analyze();
    let n: usize = h.polymers.iter().filter_map(|p| p.expanded(LIMIT).ok()).map(|v| v.len()).sum();
    let c = h.connections.len();
    format!(
        "{} · {:.2} g/mol · {} polymer{}, {} monomer{}, {} connection{}",
        a.formula(),
        a.mass,
        h.polymers.len(),
        if h.polymers.len() == 1 { "" } else { "s" },
        n,
        if n == 1 { "" } else { "s" },
        c,
        if c == 1 { "" } else { "s" }
    )
}

// ------------------------------------------------------------ sequence text

/// The head-to-tail ring closure of polymer `p` (its index in the
/// connections), when there is one.
fn ring_closure(h: &Helm, p: usize) -> Option<usize> {
    let poly = &h.polymers[p];
    if poly.kind != PolymerType::Peptide {
        return None;
    }
    let n = poly.expanded(LIMIT).ok()?.len();
    if n < 2 {
        return None;
    }
    let n = n.to_string();
    h.connections.iter().position(|c| {
        c.from == poly.id
            && c.to == poly.id
            && ((c.from_pos == "1" && c.from_r == "R1" && c.to_pos == n && c.to_r == "R2")
                || (c.from_pos == n && c.from_r == "R2" && c.to_pos == "1" && c.to_r == "R1"))
    })
}

fn ring_connection(id: &str, n: usize) -> Connection {
    Connection {
        from: id.into(),
        to: id.into(),
        from_pos: "1".into(),
        from_r: "R1".into(),
        to_pos: n.to_string(),
        to_r: "R2".into(),
        note: None,
    }
}

/// Number part of a HELM polymer id (`PEPTIDE12` → 12).
fn id_number(id: &str) -> String {
    id.trim_start_matches(|c: char| c.is_ascii_alphabetic()).to_string()
}

/// Bracketed exactly when longer than one character, as the sequence
/// text writes it (`[A]` is kept as HELM).
fn canonical(e: &Elem) -> bool {
    e.bracket == (e.id.chars().count() > 1)
}

/// A nucleotide unit: sugar, base (branch) and phosphate.
fn nucleotide(u: &Unit) -> Option<(&str, &str, bool)> {
    let Unit::Plain(e, None) = u else { return None };
    if e.iter().any(|x| x.note.is_some() || !canonical(x)) {
        return None;
    }
    match e.as_slice() {
        [s, b] if !s.branch && b.branch => Some((&s.id, &b.id, false)),
        [s, b, p] if !s.branch && b.branch && !p.branch && p.id == "P" => Some((&s.id, &b.id, true)),
        _ => None,
    }
}

/// True when every nucleotide of a strand has the deoxyribose sugar.
fn is_dna(p: &Polymer) -> bool {
    let sugars: Vec<&str> = p.units.iter().filter_map(nucleotide).map(|n| n.0).collect();
    !sugars.is_empty() && sugars.iter().all(|&s| s == "dR")
}

fn kind_word(p: &Polymer) -> &'static str {
    match p.kind {
        PolymerType::Peptide => "Peptide",
        PolymerType::Rna if is_dna(p) => "DNA",
        PolymerType::Rna => "RNA",
        PolymerType::Chem => "Chem",
        PolymerType::Blob => "Blob",
    }
}

/// A single-letter peptide symbol with a library D form (`dA`).
fn d_letter(sym: &str) -> Option<char> {
    let rest = sym.strip_prefix('d')?;
    let mut cs = rest.chars();
    let (Some(c), None) = (cs.next(), cs.next()) else { return None };
    c.is_ascii_uppercase().then_some(c.to_ascii_lowercase())
}

/// Text that cannot be mistaken for anything but one bracketed symbol.
fn plain_symbol(s: &str) -> bool {
    !s.is_empty() && !s.contains(['[', ']', '{', '}', '(', ')', '-', ' ', '.', '$', '|', '"', '\''])
}

/// The draft as sequence text (one line per polymer).
pub fn to_sequence(h: &Helm, one_letter: bool) -> String {
    let lib = lib();
    let mut lines = vec![];
    for (k, p) in h.polymers.iter().enumerate() {
        let head = format!("{} {}: ", kind_word(p), id_number(&p.id));
        let body = match p.kind {
            PolymerType::Peptide => {
                let mut toks: Vec<String> = vec![];
                for u in &p.units {
                    let single = match u {
                        Unit::Plain(e, None) if e.len() == 1 && !e[0].branch && e[0].note.is_none() && canonical(&e[0]) => Some(&e[0]),
                        _ => None,
                    };
                    let Some(e) = single else {
                        toks.push(format!("{{{}}}", u.write()));
                        continue;
                    };
                    let id = e.id.as_str();
                    let t = if one_letter {
                        if id.chars().count() == 1 && !e.bracket {
                            id.to_string()
                        } else if let Some(c) = d_letter(id).filter(|_| lib.find(PolymerType::Peptide, id).is_some()) {
                            c.to_string()
                        } else if plain_symbol(id) {
                            format!("[{id}]")
                        } else {
                            format!("{{{}}}", u.write())
                        }
                    } else {
                        match crate::residue_lib::peptide_label(id) {
                            Some(l) if plain_symbol(&l) || l.starts_with("D-") && plain_symbol(&l[2..]) => l,
                            _ if plain_symbol(id) => format!("[{id}]"),
                            _ => format!("{{{}}}", u.write()),
                        }
                    };
                    toks.push(t)
                }
                // One-letter codes that also spell one longer symbol ("ac"
                // is a library monomer): the first is written as its symbol.
                if one_letter && toks.len() > 1 && !toks.concat().contains(['[', '{']) && peptide_symbol(&toks.concat()).is_some() {
                    if let Some(Unit::Plain(e, None)) = p.units.first() {
                        toks[0] = format!("[{}]", e[0].id)
                    }
                }
                let joined = if one_letter { toks.concat() } else { toks.join("-") };
                // One three-letter token alone is bracketed, so it is not
                // read as one-letter codes.
                let joined = if !one_letter && toks.len() == 1 && !joined.starts_with(['[', '{']) { format!("[{joined}]") } else { joined };
                if ring_closure(h, k).is_some() {
                    format!("cyclo({joined})")
                } else {
                    joined
                }
            }
            PolymerType::Rna => {
                let dna = is_dna(p);
                let sugar = if dna { "dR" } else { "R" };
                let n = p.units.len();
                let mut s = String::new();
                for (i, u) in p.units.iter().enumerate() {
                    match nucleotide(u) {
                        Some((sg, base, phos))
                            if sg == sugar && phos == (i + 1 < n) && base.chars().count() == 1 && base.chars().all(|c| c.is_ascii_uppercase()) =>
                        {
                            s += base
                        }
                        _ => s += &format!("{{{}}}", u.write()),
                    }
                }
                s
            }
            PolymerType::Chem => p.units.iter().map(Unit::write).collect::<Vec<_>>().join("."),
            PolymerType::Blob => p.blob.clone(),
        };
        let note = p.note.as_ref().map(|n| format!(" \"{n}\"")).unwrap_or_default();
        lines.push(format!("{head}{body}{note}"));
    }
    lines.join("\n")
}

/// Splits sequence text at `-` and spaces outside brackets and braces.
fn split_tokens(s: &str) -> Result<Vec<String>> {
    let mut out = vec![];
    let mut cur = String::new();
    let mut depth: Vec<char> = vec![];
    for c in s.chars() {
        match c {
            '[' | '{' => {
                depth.push(c);
                cur.push(c)
            }
            ']' | '}' => {
                let want = if c == ']' { '[' } else { '{' };
                if depth.pop() != Some(want) {
                    return Err(format!("Unmatched {c}"));
                }
                cur.push(c)
            }
            '-' | ' ' | '\t' | '·' if depth.is_empty() => {
                if !cur.is_empty() {
                    out.push(std::mem::take(&mut cur))
                }
            }
            _ => cur.push(c),
        }
    }
    if !depth.is_empty() {
        return Err("Unclosed bracket".into());
    }
    if !cur.is_empty() {
        out.push(cur)
    }
    Ok(out)
}

/// The HELM symbol of a peptide token: a library symbol, a residue label
/// (`Ala`, `D-Ala`, `Aib`), `L-Ala`, or a label in other letter case.
fn peptide_symbol(tok: &str) -> Option<String> {
    let lib = lib();
    if lib.find(PolymerType::Peptide, tok).is_some() {
        return Some(tok.into());
    }
    if let Some(m) = crate::residue_lib::monomer_of(tok) {
        return Some(m.symbol.clone());
    }
    if let Some(rest) = tok.strip_prefix("L-").or_else(|| tok.strip_prefix("l-")) {
        return peptide_symbol(rest).filter(|s| s.chars().count() == 1);
    }
    // "ala", "ALA", "d-ala": the label's own case.
    let fix = |s: &str| -> String {
        let mut cs = s.chars();
        cs.next().map(|c| c.to_ascii_uppercase().to_string() + &cs.as_str().to_ascii_lowercase()).unwrap_or_default()
    };
    let t = match tok.split_once('-') {
        Some((d, r)) if d.eq_ignore_ascii_case("d") => format!("D-{}", fix(r)),
        _ => fix(tok),
    };
    (t != tok).then(|| crate::residue_lib::monomer_of(&t).map(|m| m.symbol.clone())).flatten()
}

fn unknown(tok: &str, line: usize) -> String {
    format!("Line {line}: \"{tok}\" is not a monomer of the loaded libraries")
}

/// HELM units of `raw` (the text of a `{…}` token) in a polymer of `kind`.
fn raw_units(kind: PolymerType, raw: &str) -> Result<Vec<Unit>> {
    let ty = match kind {
        PolymerType::Peptide => "PEPTIDE",
        PolymerType::Rna => "RNA",
        PolymerType::Chem => "CHEM",
        PolymerType::Blob => "BLOB",
    };
    let h = Helm::parse(&format!("{ty}1{{{raw}}}$$$$V2.0"))?;
    Ok(h.polymers.into_iter().next().map(|p| p.units).unwrap_or_default())
}

/// The units of a peptide line body.
fn peptide_units(body: &str, line: usize) -> Result<Vec<Unit>> {
    let body = body.trim();
    let outside: String = {
        let mut d = 0i32;
        body.chars()
            .filter(|&c| {
                match c {
                    '[' | '{' => d += 1,
                    ']' | '}' => d -= 1,
                    _ => return d == 0,
                }
                false
            })
            .collect()
    };
    let three = outside.contains(['-', ' ', '\t', '·']) || (outside.chars().count() > 1 && peptide_symbol(body).is_some() && !outside.chars().all(|c| c.is_ascii_uppercase()));
    let mut units = vec![];
    let bracketed = |t: &str| -> Result<Unit> {
        let s = peptide_symbol(t).ok_or_else(|| unknown(t, line))?;
        Ok(Unit::Plain(vec![elem(&s)], None))
    };
    if three {
        let mut toks = split_tokens(body)?;
        // Terminal groups written around the residues.
        if toks.len() > 1 && toks[0] == "H" {
            toks.remove(0);
        }
        if toks.len() > 1 && toks.last().is_some_and(|t| t == "OH") {
            toks.pop();
        }
        let mut k = 0;
        while k < toks.len() {
            let t = toks[k].clone();
            k += 1;
            if let Some(r) = t.strip_prefix('{').and_then(|r| r.strip_suffix('}')) {
                units.extend(raw_units(PolymerType::Peptide, r)?);
                continue;
            }
            if let Some(r) = t.strip_prefix('[').and_then(|r| r.strip_suffix(']')) {
                units.push(bracketed(r)?);
                continue;
            }
            // "D-Ala" was split at its hyphen.
            let t = if (t == "D" || t == "L" || t == "d" || t == "l") && k < toks.len() {
                k += 1;
                format!("{t}-{}", toks[k - 1])
            } else {
                t
            };
            units.push(bracketed(&t)?)
        }
    } else {
        let cs: Vec<char> = body.chars().collect();
        let mut k = 0;
        while k < cs.len() {
            let c = cs[k];
            match c {
                '[' | '{' => {
                    let close = if c == '[' { ']' } else { '}' };
                    let end = cs[k..].iter().position(|&x| x == close).ok_or_else(|| format!("Line {line}: unclosed {c}"))? + k;
                    let inner: String = cs[k + 1..end].iter().collect();
                    if c == '[' {
                        units.push(bracketed(&inner)?)
                    } else {
                        units.extend(raw_units(PolymerType::Peptide, &inner)?)
                    }
                    k = end + 1;
                }
                c if c.is_whitespace() => k += 1,
                c if c.is_ascii_uppercase() => {
                    let s = c.to_string();
                    if lib().find(PolymerType::Peptide, &s).is_none() {
                        return Err(unknown(&s, line));
                    }
                    units.push(Unit::Plain(vec![elem(&s)], None));
                    k += 1
                }
                c if c.is_ascii_lowercase() => {
                    let s = format!("d{}", c.to_ascii_uppercase());
                    if lib().find(PolymerType::Peptide, &s).is_none() {
                        return Err(format!("Line {line}: \"{c}\" (the D form of {}) is not in the loaded libraries", c.to_ascii_uppercase()));
                    }
                    units.push(Unit::Plain(vec![elem(&s)], None));
                    k += 1
                }
                _ => return Err(format!("Line {line}: \"{c}\" is not a residue code")),
            }
        }
    }
    Ok(units)
}

/// The units of a DNA or RNA line body: one nucleotide per base letter.
fn strand_units(body: &str, dna: bool, line: usize) -> Result<Vec<Unit>> {
    let sugar = if dna { "dR" } else { "R" };
    let cs: Vec<char> = body.trim().chars().collect();
    let mut units = vec![];
    // Whether the unit came from a letter (the last one has no phosphate).
    let mut letters = vec![];
    let mut k = 0;
    while k < cs.len() {
        let c = cs[k];
        match c {
            '{' => {
                let end = cs[k..].iter().position(|&x| x == '}').ok_or_else(|| format!("Line {line}: unclosed {{"))? + k;
                let inner: String = cs[k + 1..end].iter().collect();
                for u in raw_units(PolymerType::Rna, &inner)? {
                    units.push(u);
                    letters.push(false)
                }
                k = end + 1
            }
            c if c.is_whitespace() || c == '-' => k += 1,
            c if c.is_ascii_alphabetic() => {
                let b = c.to_ascii_uppercase().to_string();
                if lib().find(PolymerType::Rna, &b).is_none() {
                    return Err(format!("Line {line}: \"{c}\" is not a base of the loaded libraries"));
                }
                units.push(Unit::Plain(
                    vec![elem(sugar), Elem { id: b, bracket: false, branch: true, note: None }, elem("P")],
                    None,
                ));
                letters.push(true);
                k += 1
            }
            _ => return Err(format!("Line {line}: \"{c}\" is not a base code")),
        }
    }
    if letters.last() == Some(&true) {
        if let Some(Unit::Plain(e, _)) = units.last_mut() {
            e.pop();
        }
    }
    Ok(units)
}

/// Reads the line head `Peptide 1:` / `DNA:` / `PEPTIDE1:`: the HELM
/// type, whether it is DNA, and the number.
fn line_head(head: &str) -> Option<(PolymerType, bool, Option<String>)> {
    let h = head.trim();
    let word: String = h.chars().take_while(|c| c.is_ascii_alphabetic()).collect();
    let num = h[word.len()..].trim();
    if !num.chars().all(|c| c.is_ascii_digit()) {
        return None;
    }
    let (kind, dna) = match word.to_ascii_lowercase().as_str() {
        "peptide" => (PolymerType::Peptide, false),
        "rna" => (PolymerType::Rna, false),
        "dna" => (PolymerType::Rna, true),
        "chem" => (PolymerType::Chem, false),
        "blob" => (PolymerType::Blob, false),
        _ => return None,
    };
    Some((kind, dna, (!num.is_empty()).then(|| num.to_string())))
}

fn type_name(kind: PolymerType) -> &'static str {
    match kind {
        PolymerType::Peptide => "PEPTIDE",
        PolymerType::Rna => "RNA",
        PolymerType::Chem => "CHEM",
        PolymerType::Blob => "BLOB",
    }
}

/// Sequence text to HELM. `old` is the draft it was shown from: a line
/// without a head keeps the type of the polymer on that line, and the
/// draft's connections other than ring closures are kept at their
/// positions (cyclo(…) gives the ring closure).
pub fn from_sequence(text: &str, old: Option<&Helm>) -> Result<Helm> {
    let mut polymers: Vec<Polymer> = vec![];
    let mut cyclic: Vec<bool> = vec![];
    for (n, raw) in text.lines().map(str::trim).filter(|l| !l.is_empty()).enumerate() {
        let line = n + 1;
        let (head, rest) = match raw.split_once(':').and_then(|(h, r)| line_head(h).map(|x| (x, r))) {
            Some((x, r)) => (Some(x), r.trim()),
            None => (None, raw),
        };
        let before = old.and_then(|h| h.polymers.get(n));
        let (kind, dna, num) = head.unwrap_or_else(|| match before {
            Some(p) => (p.kind, is_dna(p), Some(id_number(&p.id))),
            None => (PolymerType::Peptide, false, None),
        });
        // A polymer annotation at the end: `"…"`.
        let (body, note) = match rest.strip_suffix('"').and_then(|r| r.rfind('"').map(|k| (&r[..k], &r[k + 1..]))) {
            Some((b, n)) if !n.contains('"') => (b.trim_end(), Some(n.to_string())),
            _ => (rest, None),
        };
        let (body, ring) = match body.strip_prefix("cyclo(").and_then(|b| b.strip_suffix(')')) {
            Some(b) => (b, true),
            None => (body, false),
        };
        if ring && kind != PolymerType::Peptide {
            return Err(format!("Line {line}: cyclo(…) is for peptides; join other polymers in the HELM view"));
        }
        let mut p = Polymer { kind, id: String::new(), units: vec![], blob: String::new(), note };
        match kind {
            PolymerType::Peptide => p.units = peptide_units(body, line)?,
            PolymerType::Rna => p.units = strand_units(body, dna, line)?,
            PolymerType::Chem => p.units = raw_units(kind, body)?,
            PolymerType::Blob => p.blob = body.to_string(),
        }
        if kind != PolymerType::Blob && p.units.is_empty() {
            return Err(format!("Line {line} has no monomers"));
        }
        let ty = type_name(kind);
        p.id = match num {
            Some(k) => format!("{ty}{k}"),
            // The polymer on this line keeps its id.
            None if before.is_some_and(|b| b.kind == kind) => before.unwrap().id.clone(),
            None => {
                let mut k = 1;
                while polymers.iter().any(|q| q.id == format!("{ty}{k}")) || old.is_some_and(|h| h.polymers.iter().skip(n).any(|q| q.id == format!("{ty}{k}"))) {
                    k += 1
                }
                format!("{ty}{k}")
            }
        };
        if polymers.iter().any(|q| q.id == p.id) {
            return Err(format!("Line {line}: {} is used twice", p.id));
        }
        polymers.push(p);
        cyclic.push(ring);
    }
    let mut h = Helm {
        polymers,
        connections: vec![],
        groups: old.map(|h| h.groups.clone()).unwrap_or_default(),
        annotation: old.map(|h| h.annotation.clone()).unwrap_or_default(),
        v2: old.is_none_or(|h| h.v2),
    };
    if let Some(o) = old {
        let rings: Vec<usize> = (0..o.polymers.len()).filter_map(|p| ring_closure(o, p)).collect();
        for (k, c) in o.connections.iter().enumerate() {
            if rings.contains(&k) || h.polymer(&c.from).is_none() || h.polymer(&c.to).is_none() {
                continue;
            }
            h.connections.push(c.clone())
        }
    }
    for (k, ring) in cyclic.into_iter().enumerate() {
        if ring {
            let n = h.polymers[k].expanded(LIMIT)?.len();
            if n < 2 {
                return Err("A ring needs two residues or more".into());
            }
            h.connections.push(ring_connection(&h.polymers[k].id, n))
        }
    }
    Ok(h)
}

// ------------------------------------------------------------ residue list

/// The residue list of a draft.
pub fn rows(h: &Helm) -> Vec<Row> {
    let mut out = vec![];
    for (k, p) in h.polymers.iter().enumerate() {
        if p.kind == PolymerType::Blob {
            continue;
        }
        let Ok(es) = p.expanded(LIMIT) else { continue };
        for (i, e) in es.iter().enumerate() {
            out.push(Row { polymer: k, pos: i + 1, kind: p.kind, id: e.id.clone(), branch: e.branch, text: e.id.clone() })
        }
    }
    out
}

/// (unit, element) of HELM position `pos` of a polymer without repeats.
fn locate(p: &Polymer, pos: usize) -> Option<(usize, usize)> {
    let mut n = 0;
    for (u, unit) in p.units.iter().enumerate() {
        let Unit::Plain(e, None) = unit else { return None };
        for k in 0..e.len() {
            n += 1;
            if n == pos {
                return Some((u, k));
            }
        }
    }
    None
}

fn simple(p: &Polymer) -> bool {
    p.units.iter().all(|u| matches!(u, Unit::Plain(_, None)))
}

/// Moves every connection position of polymer `id` after `at` by `by`
/// and drops the connections at `gone` (positions, inclusive range).
fn renumber(h: &mut Helm, id: &str, gone: Option<(usize, usize)>, at: usize, by: isize) {
    let hit = |p: &str| p.parse::<usize>().ok().is_some_and(|x| gone.is_some_and(|(a, b)| (a..=b).contains(&x)));
    h.connections.retain(|c| !((c.from == id && hit(&c.from_pos)) || (c.to == id && hit(&c.to_pos))));
    let shift = |p: &mut String| {
        if let Ok(x) = p.parse::<usize>() {
            if x > at {
                *p = ((x as isize + by).max(1) as usize).to_string()
            }
        }
    };
    for c in &mut h.connections {
        if c.from == id {
            shift(&mut c.from_pos)
        }
        if c.to == id {
            shift(&mut c.to_pos)
        }
    }
}

/// The unit a residue-list text makes in a polymer of `kind`: a peptide
/// symbol or label, a base letter (a whole nucleotide in a strand), or
/// `{…}` HELM.
fn unit_of(text: &str, p: &Polymer) -> Result<Unit> {
    let t = text.trim();
    if let Some(r) = t.strip_prefix('{').and_then(|r| r.strip_suffix('}')) {
        let mut v = raw_units(p.kind, r)?;
        return if v.len() == 1 { Ok(v.remove(0)) } else { Err("Insert one unit at a time".into()) };
    }
    match p.kind {
        PolymerType::Peptide => {
            let s = peptide_symbol(t.trim_start_matches('[').trim_end_matches(']')).ok_or_else(|| unknown(t, 1))?;
            Ok(Unit::Plain(vec![elem(&s)], None))
        }
        PolymerType::Rna => {
            let mut v = strand_units(t, is_dna(p), 1)?;
            if v.len() != 1 {
                return Err("Type one base letter".into());
            }
            // A nucleotide inside the strand keeps its phosphate.
            let Unit::Plain(mut e, r) = v.remove(0) else { unreachable!() };
            if e.len() == 2 {
                e.push(elem("P"))
            }
            Ok(Unit::Plain(e, r))
        }
        _ => {
            let mut v = raw_units(p.kind, t)?;
            if v.len() == 1 {
                Ok(v.remove(0))
            } else {
                Err("Insert one unit at a time".into())
            }
        }
    }
}

/// The draft with the monomer at `pos` of polymer `k` changed to `text`.
pub fn set_monomer(h: &Helm, k: usize, pos: usize, text: &str) -> Result<Helm> {
    let mut h = h.clone();
    let p = h.polymers.get_mut(k).ok_or("No such polymer")?;
    let (u, e) = locate(p, pos).ok_or("This polymer has repeats: change it in the HELM view")?;
    let t = text.trim();
    let id = match p.kind {
        PolymerType::Peptide => peptide_symbol(t.trim_start_matches('[').trim_end_matches(']')).ok_or_else(|| unknown(t, 1))?,
        kind => {
            let s = t.trim_start_matches('[').trim_end_matches(']');
            if lib().find(kind, s).is_none() && !s.contains(['*', '=', '(']) {
                return Err(unknown(s, 1));
            }
            s.to_string()
        }
    };
    let Unit::Plain(es, _) = &mut p.units[u] else { unreachable!() };
    es[e].bracket = id.chars().count() > 1;
    es[e].id = id;
    Ok(h)
}

/// The draft without the unit holding position `pos` of polymer `k` (a
/// residue, or a whole nucleotide); connections are renumbered and a
/// ring stays a ring. The last unit of a polymer removes the polymer.
pub fn delete_unit(h: &Helm, k: usize, pos: usize) -> Result<Helm> {
    let mut h = h.clone();
    let p = h.polymers.get(k).ok_or("No such polymer")?;
    if !simple(p) {
        return Err("This polymer has repeats: change it in the HELM view".into());
    }
    let (u, _) = locate(p, pos).ok_or("No such monomer")?;
    let id = p.id.clone();
    let ring = ring_closure(&h, k);
    let first = p.units[..u].iter().map(|x| if let Unit::Plain(e, _) = x { e.len() } else { 0 }).sum::<usize>() + 1;
    let len = if let Unit::Plain(e, _) = &p.units[u] { e.len() } else { 0 };
    if let Some(r) = ring {
        h.connections.remove(r);
    }
    if h.polymers[k].units.len() == 1 {
        h.polymers.remove(k);
        h.connections.retain(|c| c.from != id && c.to != id);
        return Ok(h);
    }
    let p = &mut h.polymers[k];
    let open_end = p.kind == PolymerType::Rna && u + 1 == p.units.len() && nucleotide(&p.units[u]).is_some_and(|n| !n.2);
    p.units.remove(u);
    renumber(&mut h, &id, Some((first, first + len - 1)), first + len - 1, -(len as isize));
    // A strand that ended without a phosphate still does.
    if open_end {
        let p = &mut h.polymers[k];
        let last = p.units.len() - 1;
        if nucleotide(&p.units[last]).is_some_and(|n| n.2) {
            let n = p.expanded(LIMIT)?.len();
            if let Unit::Plain(e, _) = &mut p.units[last] {
                e.pop();
            }
            renumber(&mut h, &id, Some((n, n)), n, 0);
        }
    }
    if ring.is_some() {
        let n = h.polymers[k].expanded(LIMIT)?.len();
        if n >= 2 {
            h.connections.push(ring_connection(&id, n))
        }
    }
    Ok(h)
}

/// The draft with `text` inserted after the unit holding position `pos`
/// of polymer `k` (`pos` 0: at the start).
pub fn insert_unit(h: &Helm, k: usize, pos: usize, text: &str) -> Result<Helm> {
    let mut h = h.clone();
    let p = h.polymers.get(k).ok_or("No such polymer")?;
    if !simple(p) || p.kind == PolymerType::Blob {
        return Err("This polymer has repeats: change it in the HELM view".into());
    }
    let mut unit = unit_of(text, p)?;
    // After the last nucleotide of a strand that ends without a
    // phosphate: that one gets the phosphate, the new end has none.
    let n_units = p.units.len();
    let end_fix = p.kind == PolymerType::Rna
        && pos > 0
        && locate(p, pos).is_some_and(|(u, _)| u + 1 == n_units)
        && nucleotide(&p.units[n_units - 1]).is_some_and(|n| !n.2)
        && nucleotide(&unit).is_some_and(|n| n.2);
    if end_fix {
        if let Unit::Plain(e, _) = &mut unit {
            e.pop();
        }
    }
    let add = if let Unit::Plain(e, _) = &unit { e.len() } else { 0 };
    let (at_unit, after) = if pos == 0 {
        (0, 0)
    } else {
        let (u, _) = locate(p, pos).ok_or("No such monomer")?;
        let end = p.units[..=u].iter().map(|x| if let Unit::Plain(e, _) = x { e.len() } else { 0 }).sum::<usize>();
        (u + 1, end)
    };
    let id = p.id.clone();
    let ring = ring_closure(&h, k);
    if let Some(r) = ring {
        h.connections.remove(r);
    }
    h.polymers[k].units.insert(at_unit, unit);
    if end_fix {
        if let Unit::Plain(e, _) = &mut h.polymers[k].units[at_unit - 1] {
            e.push(elem("P"))
        }
    }
    renumber(&mut h, &id, None, after, add as isize);
    if ring.is_some() {
        let n = h.polymers[k].expanded(LIMIT)?.len();
        h.connections.push(ring_connection(&id, n))
    }
    Ok(h)
}

/// Details of a residue-list row's monomer, as label/value lines.
pub fn details(row: &Row) -> Vec<(String, String)> {
    let lib = lib();
    let mut v = vec![("Symbol".to_string(), row.id.clone())];
    let Some(m) = lib.find(row.kind, &row.id) else {
        v.push(("Library".into(), "not in the loaded libraries (inline structure)".into()));
        return v;
    };
    if !m.name.is_empty() {
        v.push(("Name".into(), m.name.clone()));
    }
    if let Some(l) = crate::residue_lib::label_of(m, lib) {
        v.push(("Residue label".into(), l));
    }
    if !m.natural.is_empty() {
        v.push(("Natural analog".into(), m.natural.clone()));
    }
    let points: Vec<String> = m.caps.iter().map(|(r, c)| format!("R{r} ({c})")).collect();
    v.push(("Attachment points".into(), points.join(", ")));
    if let Ok(b) = m.build() {
        let a = b.doc.analyze();
        v.push(("Formula (capped)".into(), format!("{} · {:.2} g/mol", a.formula(), a.mass)));
    }
    v.push(("Library".into(), m.origin.clone()));
    v
}

// ------------------------------------------------------------ the state

impl BioEditor {
    /// Makes `h` the draft and rewrites the views other than `from`.
    fn take(&mut self, h: Helm, built: &Doc, from: Option<View>) {
        self.summary = summary(&h, built);
        if from != Some(View::Helm) {
            self.helm = h.write()
        }
        if from != Some(View::Sequence) {
            self.sequence = to_sequence(&h, self.one_letter)
        }
        self.rows = rows(&h);
        if self.picked.is_some_and(|k| k >= self.rows.len()) {
            self.picked = None
        }
        self.draft = Some(h);
        self.message = None;
    }
    /// Loads HELM text into all three views.
    pub fn load(&mut self, text: &str) -> Result<()> {
        let h = Helm::parse(text)?;
        let built = check(&h)?;
        self.take(h, &built, None);
        Ok(())
    }
    /// Starts with nothing.
    pub fn clear(&mut self) {
        *self = BioEditor { open: self.open, one_letter: self.one_letter, insert: self.insert.clone(), ..Default::default() }
    }
    /// The HELM view was edited.
    pub fn edit_helm(&mut self, text: &str) {
        self.helm = text.to_string();
        match Helm::parse(text).and_then(|h| check(&h).map(|b| (h, b))) {
            Ok((h, b)) => self.take(h, &b, Some(View::Helm)),
            Err(e) => self.message = Some((View::Helm, e)),
        }
    }
    /// The sequence view was edited.
    pub fn edit_sequence(&mut self, text: &str) {
        self.sequence = text.to_string();
        match from_sequence(text, self.draft.as_ref()).and_then(|h| check(&h).map(|b| (h, b))) {
            Ok((h, b)) => self.take(h, &b, Some(View::Sequence)),
            Err(e) => self.message = Some((View::Sequence, e)),
        }
    }
    /// A residue-list edit (the draft changed by `f`).
    fn edit_rows(&mut self, f: impl FnOnce(&Helm) -> Result<Helm>) {
        let Some(old) = self.draft.clone() else {
            self.message = Some((View::Residues, "Nothing to edit yet".into()));
            return;
        };
        match f(&old).and_then(|h| check(&h).map(|b| (h, b))) {
            Ok((h, b)) => self.take(h, &b, None),
            Err(e) => {
                self.message = Some((View::Residues, e));
                // The list shows the draft again.
                self.rows = rows(&old)
            }
        }
    }
    /// Residue list: row `r` becomes the monomer `text`.
    pub fn set_row(&mut self, r: usize, text: &str) {
        let Some(row) = self.rows.get(r).cloned() else { return };
        self.edit_rows(|h| set_monomer(h, row.polymer, row.pos, text))
    }
    pub fn delete_row(&mut self, r: usize) {
        let Some(row) = self.rows.get(r).cloned() else { return };
        self.edit_rows(|h| delete_unit(h, row.polymer, row.pos))
    }
    /// Inserts `text` after row `r`; `None` puts it at the start of the
    /// first polymer.
    pub fn insert_after(&mut self, r: Option<usize>, text: &str) {
        let (k, pos) = match r.and_then(|r| self.rows.get(r)) {
            Some(row) => (row.polymer, row.pos),
            None => (0, 0),
        };
        self.edit_rows(|h| insert_unit(h, k, pos, text))
    }
    /// The sequence view in the other letter style.
    pub fn set_one_letter(&mut self, on: bool) {
        self.one_letter = on;
        if let Some(h) = &self.draft {
            if self.message.as_ref().is_none_or(|m| m.0 != View::Sequence) {
                self.sequence = to_sequence(h, on)
            }
        }
    }
    /// The HELM Apply uses, or the error that stops it.
    pub fn ready(&self) -> Result<String> {
        if let Some((v, e)) = &self.message {
            let what = match v {
                View::Helm => "HELM",
                View::Sequence => "sequence",
                View::Residues => "residue list",
            };
            return Err(format!("Fix the {what} first: {e}"));
        }
        self.draft.as_ref().map(Helm::write).ok_or_else(|| "Nothing to apply: type a sequence or a HELM string".into())
    }
}

// ------------------------------------------------------------ the drawing

/// The drawing part named by the selection: every atom connected to a
/// selected atom (termini and cross-linked chains included).
fn part_of(d: &Doc, selection: &[usize]) -> Vec<usize> {
    let mut part: Vec<usize> = vec![];
    for &i in selection.iter().filter(|&&i| i < d.atoms.len()) {
        if !part.contains(&i) {
            part.extend(d.component(i))
        }
    }
    part.sort_unstable();
    part.dedup();
    part
}

fn centre(d: &Doc, ids: &[usize]) -> V {
    let mut lo = V::splat(f32::MAX);
    let mut hi = V::splat(f32::MIN);
    for &i in ids {
        lo = lo.min(d.atoms[i].p);
        hi = hi.max(d.atoms[i].p);
    }
    if ids.is_empty() {
        V::ZERO
    } else {
        (lo + hi) * 0.5
    }
}

/// Adds `add` to `d` with its bond settings; returns the first new index.
fn merge(d: &mut Doc, add: &Doc) -> usize {
    let offset = d.atoms.len();
    d.atoms.extend(add.atoms.iter().cloned());
    for (k, b) in add.bonds.iter().enumerate() {
        d.link(b.0 + offset, b.1 + offset, b.2);
        if let Some(n) = d.find(b.0 + offset, b.1 + offset) {
            *d.meta_mut(n) = add.meta(k)
        }
    }
    offset
}

/// The structure Apply draws for `text`: residues when `residues` (and
/// the HELM is a peptide of library residues, as Paste Special ▸ HELM
/// gives it), else atoms at `bond`'s bond length.
fn piece(text: &str, residues: bool, target: &Doc) -> Result<Doc> {
    let mut d = if residues {
        match crate::residue_lib::paste(text, target)? {
            (d, true) => return Ok(d),
            (d, false) => d,
        }
    } else {
        crate::helm_build::to_doc(&Helm::parse(text)?, lib())?
    };
    crate::exchange::autoscale(&mut d, target.bond_length());
    // A DNA or RNA strand that was residues stays residues: Paste Special
    // draws strands atom by atom, so contract them here (verify-13; an edited
    // contracted strand came back as atoms). Kept only when it is the same
    // molecule.
    if residues {
        let mut c = d.clone();
        if crate::biopoly::contract(&mut c, &[]).is_ok() && !crate::biopoly::chains(&c).is_empty() && c.analyze().formula() == d.analyze().formula() {
            return Ok(c);
        }
    }
    Ok(d)
}

impl Editor {
    /// File ▸ Biomolecule Editor…: opens the window on the selected
    /// biopolymer (or empty, when nothing is selected).
    pub fn bio_editor_open(&mut self) {
        let one = self.doc.display.bio.one_letter;
        let ed = &mut self.bio_editor;
        ed.clear();
        ed.open = true;
        ed.one_letter = one;
        if ed.insert.is_empty() {
            ed.insert = "G".into()
        }
        self.bio_editor_reload();
    }
    /// Takes the selected biopolymer into the editor again.
    pub fn bio_editor_reload(&mut self) {
        let sel: Vec<usize> = self.selection.atoms.clone();
        let ed = &mut self.bio_editor;
        ed.target = None;
        if sel.is_empty() {
            ed.clear();
            ed.message = None;
            ed.summary = "Nothing selected: Apply opens a new document".into();
            return;
        }
        let atoms = part_of(&self.doc, &sel);
        let part = self.doc.subset(&atoms);
        let residues = atoms.iter().any(|&i| crate::biopoly::is_residue(&self.doc, i));
        match crate::biopolymer::helm_text(&part).and_then(|t| ed.load(&t)) {
            Ok(()) => ed.target = Some(Target { atoms, part, residues }),
            Err(e) => {
                ed.clear();
                ed.message = Some((View::Helm, format!("The selection is not a biopolymer: {e}")));
            }
        }
    }
    /// Apply: the draft replaces the biopolymer it was opened on, in one
    /// undo step, at the same place; with no target it opens in a new
    /// document.
    pub fn bio_editor_apply(&mut self) {
        let text = match self.bio_editor.ready() {
            Ok(t) => t,
            Err(e) => {
                self.error = Some(e);
                return;
            }
        };
        let Some(t) = self.bio_editor.target.clone() else {
            let mut nd = crate::docstyle::new_doc();
            match piece(&text, true, &nd) {
                Ok(mut p) => {
                    let delta = crate::insert::placement(&nd, &p, V::ZERO);
                    crate::insert::translate(&mut p, delta);
                    merge(&mut nd, &p);
                    crate::biopoly::sync(&mut nd);
                    self.query_search.expand_spawn = Some(nd);
                    self.status = "Opened the biopolymer in a new document".into()
                }
                Err(e) => self.error = Some(e),
            }
            return;
        };
        let fresh = t.atoms.iter().all(|&i| i < self.doc.atoms.len()) && self.doc.subset(&t.atoms) == t.part;
        if !fresh {
            self.error = Some("The drawing changed since the editor took the biopolymer: select it and press Reload".into());
            return;
        }
        let mut p = match piece(&text, t.residues, &self.doc) {
            Ok(p) => p,
            Err(e) => {
                self.error = Some(e);
                return;
            }
        };
        let at = centre(&self.doc, &t.atoms);
        let all: Vec<usize> = (0..p.atoms.len()).collect();
        let shift = at - centre(&p, &all);
        crate::insert::translate(&mut p, shift);
        let mut d = self.doc.clone();
        d.remove(t.atoms.clone());
        let offset = merge(&mut d, &p);
        crate::biopoly::sync(&mut d);
        let n = p.atoms.len();
        self.cmds.action = Some("Biomolecule Editor".into());
        self.selection = Default::default();
        self.selection.atoms = (offset..offset + n).collect();
        self.change(d);
        // Apply again replaces what was just drawn.
        if self.doc.atoms.len() >= offset + n {
            let atoms: Vec<usize> = (offset..offset + n).collect();
            let part = self.doc.subset(&atoms);
            self.bio_editor.target = Some(Target { atoms, part, residues: t.residues });
            self.status = "Applied the Biomolecule Editor".into();
        } else {
            self.selection = Default::default();
            self.bio_editor.target = None
        }
    }
    /// The Biomolecule Editor window.
    pub fn bio_editor_ui(&mut self, ctx: &eframe::egui::Context) {
        use eframe::egui::*;
        if !self.bio_editor.open {
            return;
        }
        let mut open = true;
        let mut apply = false;
        let mut reload = false;
        let err = ctx.style().visuals.error_fg_color;
        let ed = &mut self.bio_editor;
        let mut helm = ed.helm.clone();
        let mut seq = ed.sequence.clone();
        let mut one = ed.one_letter;
        let mut set: Option<(usize, String)> = None;
        let mut del: Option<usize> = None;
        let mut ins: Option<Option<usize>> = None;
        let shows = |ed: &BioEditor, v: View| ed.message.as_ref().filter(|m| m.0 == v).map(|m| m.1.clone());
        Window::new("Biomolecule Editor")
            .open(&mut open)
            .default_width(560.)
            .resizable(true)
            .show(ctx, |ui| {
                ui.horizontal(|ui| {
                    ui.label(match &ed.target {
                        Some(t) => format!("Editing the selected biopolymer ({} atoms in the drawing)", t.atoms.len()),
                        None => "New biopolymer".into(),
                    });
                    if ui.button("Reload").on_hover_text("Take the selected biopolymer again").clicked() {
                        reload = true
                    }
                });
                ui.separator();
                ui.strong("HELM");
                if ui.add(TextEdit::multiline(&mut helm).code_editor().desired_rows(2).desired_width(f32::INFINITY)).changed() {
                    ed.edit_helm(&helm)
                }
                if let Some(m) = shows(ed, View::Helm) {
                    ui.colored_label(err, m);
                }
                ui.add_space(4.);
                ui.horizontal(|ui| {
                    ui.strong("Sequence");
                    if ui.checkbox(&mut one, "One-letter codes").changed() {
                        ed.set_one_letter(one)
                    }
                });
                if ui.add(TextEdit::multiline(&mut seq).code_editor().desired_rows(2).desired_width(f32::INFINITY)).changed() {
                    ed.edit_sequence(&seq)
                }
                ui.small("One line per polymer. cyclo(…) closes a peptide ring; a lower-case letter is a D residue; [Aib] is a library symbol; {…} is HELM.");
                if let Some(m) = shows(ed, View::Sequence) {
                    ui.colored_label(err, m);
                }
                ui.add_space(4.);
                ui.strong("Residues");
                ScrollArea::vertical().id_salt("bio_editor_rows").max_height(220.).show(ui, |ui| {
                    Grid::new("bio_editor_grid").striped(true).num_columns(5).show(ui, |ui| {
                        let names: Vec<String> = ed.draft.as_ref().map(|h| h.polymers.iter().map(|p| p.id.clone()).collect()).unwrap_or_default();
                        for r in 0..ed.rows.len() {
                            let row = &mut ed.rows[r];
                            let on = ed.picked == Some(r);
                            if ui.selectable_label(on, format!("{} {}", names.get(row.polymer).map_or("", |s| s), row.pos)).clicked() {
                                ed.picked = Some(r)
                            }
                            let resp = ui.add(TextEdit::singleline(&mut row.text).desired_width(90.));
                            if resp.lost_focus() && row.text != row.id {
                                set = Some((r, row.text.clone()))
                            }
                            if resp.gained_focus() {
                                ed.picked = Some(r)
                            }
                            let lib = lib();
                            ui.label(lib.find(row.kind, &row.id).map_or("—".to_string(), |m| m.name.clone()));
                            if ui.small_button("Delete").on_hover_text("Remove this residue (a whole nucleotide in a strand)").clicked() {
                                del = Some(r)
                            }
                            if ui.small_button("Insert after").clicked() {
                                ins = Some(Some(r))
                            }
                            ui.end_row();
                        }
                    });
                });
                ui.horizontal(|ui| {
                    ui.label("Insert");
                    ui.add(TextEdit::singleline(&mut ed.insert).desired_width(80.).hint_text("G, Ala, [Aib]"));
                    if ui.small_button("At the start").clicked() {
                        ins = Some(None)
                    }
                });
                if let Some(m) = shows(ed, View::Residues) {
                    ui.colored_label(err, m);
                }
                if let Some(row) = ed.picked.and_then(|r| ed.rows.get(r)) {
                    ui.group(|ui| {
                        Grid::new("bio_editor_details").num_columns(2).show(ui, |ui| {
                            for (k, v) in details(row) {
                                ui.label(k);
                                ui.label(v);
                                ui.end_row();
                            }
                        });
                    });
                }
                ui.separator();
                ui.label(&ed.summary);
                ui.horizontal(|ui| {
                    let can = ed.ready().is_ok();
                    let label = if ed.target.is_some() { "Apply" } else { "Apply to a New Document" };
                    if ui.add_enabled(can, Button::new(label)).clicked() {
                        apply = true
                    }
                    if ui.add_enabled(ed.draft.is_some(), Button::new("Copy HELM")).clicked() {
                        if let Some(h) = &ed.draft {
                            ui.ctx().copy_text(h.write())
                        }
                    }
                });
            });
        if let Some((r, t)) = set {
            self.bio_editor.set_row(r, &t)
        }
        if let Some(r) = del {
            self.bio_editor.delete_row(r)
        }
        if let Some(r) = ins {
            let t = self.bio_editor.insert.clone();
            self.bio_editor.insert_after(r, &t)
        }
        if reload {
            self.bio_editor_reload()
        }
        if apply {
            self.bio_editor_apply()
        }
        self.bio_editor.open = open;
    }
}
