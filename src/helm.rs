//! HELM notation (R12-H1): the text model, its reader and its writer.
//!
//! `PEPTIDE1{A.C.[dK]}|RNA1{R(A)P.R(U)}|CHEM1{[SMCC]}$<connections>$<groups>$<annotation>$V2.0`
//!
//! - Simple polymers are separated by `|`; each is a type (PEPTIDE, RNA,
//!   CHEM, BLOB) with a number and its monomers in braces. A one-character
//!   monomer is written plain, a longer one (or inline SMILES) in brackets;
//!   `(…)` after an RNA backbone monomer is its branch (the base); `"…"` is
//!   a monomer or polymer annotation; `'n'` (or `'n-m'`) repeats a monomer
//!   or a parenthesised group of monomers.
//! - Connections are `POLY1,POLY2,pos:Rn-pos:Rm` with an optional `"…"`;
//!   `pair` instead of `Rn` is a base pair (hydrogen bonds, no structure).
//! - The groups and annotation sections are kept as written.
//!
//! Text read and written back is the same string. Positions count monomers
//! in order of writing, branches included, after repeats are expanded.
//! `crate::helm_build` turns a `Helm` into a structure and
//! `crate::helm_read` recognises one in a drawing.
use crate::files::Result;
use crate::monomers::PolymerType;

#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Helm {
    pub polymers: Vec<Polymer>,
    pub connections: Vec<Connection>,
    /// Third section as written (HELM 2 groups, HELM 1 base pairs).
    pub groups: String,
    pub annotation: String,
    /// Ends with `V2.0`.
    pub v2: bool,
}

#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Polymer {
    pub kind: PolymerType,
    /// The full id, e.g. `PEPTIDE1`.
    pub id: String,
    pub units: Vec<Unit>,
    /// Text of a BLOB polymer.
    pub blob: String,
    pub note: Option<String>,
}

#[derive(Clone, Debug, PartialEq, Eq)]
pub enum Unit {
    /// Monomers written together (`A`, `R(A)P`), with an optional repeat.
    Plain(Vec<Elem>, Option<String>),
    /// `(A.G)'3'`.
    Group(Vec<Unit>, String),
}

#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Elem {
    /// Monomer symbol or inline SMILES, without brackets.
    pub id: String,
    pub bracket: bool,
    /// Written in parentheses: a branch of the monomer before it.
    pub branch: bool,
    pub note: Option<String>,
}

#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Connection {
    pub from: String,
    pub to: String,
    pub from_pos: String,
    pub from_r: String,
    pub to_pos: String,
    pub to_r: String,
    pub note: Option<String>,
}

const MAX_TEXT: usize = 1 << 20;
const MAX_DEPTH: usize = 8;

/// Splits `s` at `sep` outside brackets, braces, parentheses and quotes.
fn split_top(s: &str, sep: char) -> Result<Vec<&str>> {
    let mut out = vec![];
    let mut depth: Vec<char> = vec![];
    let mut quote = false;
    let mut start = 0;
    for (i, c) in s.char_indices() {
        if quote {
            quote = c != '"';
            continue;
        }
        match c {
            '"' => quote = true,
            '[' | '{' | '(' => depth.push(c),
            ']' | '}' | ')' => {
                let open = match c {
                    ']' => '[',
                    '}' => '{',
                    _ => '(',
                };
                if depth.pop() != Some(open) {
                    return Err(format!("Unbalanced {c} in HELM"));
                }
            }
            _ if c == sep && depth.is_empty() => {
                out.push(&s[start..i]);
                start = i + c.len_utf8()
            }
            _ => {}
        }
    }
    if quote {
        return Err("Unclosed quote in HELM".into());
    }
    if !depth.is_empty() {
        return Err("Unbalanced brackets in HELM".into());
    }
    out.push(&s[start..]);
    Ok(out)
}

/// Index just past the bracket that closes the one at `s[0]`.
fn close(s: &str, open: char, shut: char) -> Result<usize> {
    let mut depth = 0;
    let mut quote = false;
    for (i, c) in s.char_indices() {
        if quote {
            quote = c != '"';
            continue;
        }
        if c == '"' {
            quote = true
        } else if c == open {
            depth += 1
        } else if c == shut {
            depth -= 1;
            if depth == 0 {
                return Ok(i + 1);
            }
        }
    }
    Err(format!("Missing {shut} in HELM"))
}

/// A `"…"` annotation at the start of `s`: (text, rest).
fn note(s: &str) -> Result<(Option<String>, &str)> {
    match s.strip_prefix('"') {
        Some(t) => {
            let e = t.find('"').ok_or("Unclosed quote in HELM")?;
            Ok((Some(t[..e].into()), &t[e + 1..]))
        }
        None => Ok((None, s)),
    }
}

/// A `'n'` repeat at the start of `s`: (count text, rest).
fn repeat(s: &str) -> Result<(Option<String>, &str)> {
    match s.strip_prefix('\'') {
        Some(t) => {
            let e = t.find('\'').ok_or("Unclosed repeat in HELM")?;
            let r = &t[..e];
            let ok = |x: &str| !x.is_empty() && x.chars().all(|c| c.is_ascii_digit());
            let valid = match r.split_once('-') {
                Some((a, b)) => ok(a) && ok(b),
                None => ok(r),
            };
            if !valid {
                return Err(format!("Invalid HELM repeat '{r}'"));
            }
            Ok((Some(r.into()), &t[e + 1..]))
        }
        None => Ok((None, s)),
    }
}

fn elem(s: &str, branch: bool) -> Result<(Elem, &str)> {
    let (id, bracket, rest) = if s.starts_with('[') {
        let e = close(s, '[', ']')?;
        (&s[1..e - 1], true, &s[e..])
    } else {
        let c = s.chars().next().ok_or("Missing HELM monomer")?;
        if !(c.is_ascii_alphanumeric() || c == '*' || c == '_' || c == '?') {
            return Err(format!("Unexpected {c} in HELM"));
        }
        (&s[..c.len_utf8()], false, &s[c.len_utf8()..])
    };
    if id.is_empty() || id.chars().any(char::is_control) {
        return Err("Empty HELM monomer".into());
    }
    let (n, rest) = note(rest)?;
    Ok((Elem { id: id.into(), bracket, branch, note: n }, rest))
}

fn unit(s: &str, depth: usize) -> Result<Unit> {
    if depth > MAX_DEPTH {
        return Err("HELM repeats are nested too deeply".into());
    }
    if s.starts_with('(') {
        let e = close(s, '(', ')')?;
        let (r, rest) = repeat(&s[e..])?;
        if let Some(r) = r.filter(|_| rest.is_empty()) {
            let inner = split_top(&s[1..e - 1], '.')?
                .into_iter()
                .map(|u| unit(u, depth + 1))
                .collect::<Result<Vec<_>>>()?;
            return Ok(Unit::Group(inner, r));
        }
    }
    let mut elems = vec![];
    let mut rest = s;
    while !rest.is_empty() && !rest.starts_with('\'') {
        if let Some(t) = rest.strip_prefix('(') {
            let e = close(rest, '(', ')')?;
            let (x, left) = elem(t, true)?;
            if left.len() != rest.len() - e + 1 || !left.starts_with(')') {
                return Err("A HELM branch holds one monomer".into());
            }
            if elems.is_empty() {
                return Err("A HELM branch needs a monomer before it".into());
            }
            elems.push(x);
            rest = &rest[e..];
        } else {
            let (x, left) = elem(rest, false)?;
            elems.push(x);
            rest = left
        }
    }
    let (r, rest) = repeat(rest)?;
    if !rest.is_empty() {
        return Err(format!("Unexpected {rest} in HELM"));
    }
    if elems.is_empty() {
        return Err("Empty HELM unit".into());
    }
    Ok(Unit::Plain(elems, r))
}

fn polymer(s: &str) -> Result<Polymer> {
    let open = s.find('{').ok_or("Not a HELM polymer")?;
    let id = s[..open].trim();
    let digits = id.trim_start_matches(|c: char| c.is_ascii_uppercase());
    let kind = PolymerType::parse(&id[..id.len() - digits.len()]).ok_or_else(|| format!("Unknown HELM polymer type {id}"))?;
    if digits.is_empty() || !digits.chars().all(|c| c.is_ascii_digit()) || digits.len() > 6 {
        return Err(format!("Invalid HELM polymer id {id}"));
    }
    let e = open + close(&s[open..], '{', '}')?;
    let body = &s[open + 1..e - 1];
    let (n, rest) = note(&s[e..])?;
    if !rest.trim().is_empty() {
        return Err(format!("Unexpected {rest} after {id}"));
    }
    let mut p = Polymer { kind, id: id.into(), units: vec![], blob: String::new(), note: n };
    if kind == PolymerType::Blob {
        p.blob = body.into();
        return Ok(p);
    }
    for u in split_top(body, '.')? {
        p.units.push(unit(u, 0)?)
    }
    if kind == PolymerType::Chem && p.units.len() != 1 {
        return Err(format!("{id} must hold one monomer"));
    }
    Ok(p)
}

fn connection(s: &str) -> Result<Connection> {
    let (body, n) = match s.find('"') {
        Some(q) => {
            let (n, rest) = note(&s[q..])?;
            if !rest.is_empty() {
                return Err("Unexpected text after a HELM connection note".into());
            }
            (&s[..q], n)
        }
        None => (s, None),
    };
    let parts: Vec<&str> = body.split(',').collect();
    let [from, to, link] = parts[..] else {
        return Err(format!("Invalid HELM connection {s}"));
    };
    let (a, b) = link.split_once('-').ok_or_else(|| format!("Invalid HELM connection {s}"))?;
    let side = |x: &str| -> Result<(String, String)> {
        let (p, r) = x.split_once(':').ok_or_else(|| format!("Invalid HELM connection {s}"))?;
        if p.is_empty() || r.is_empty() {
            return Err(format!("Invalid HELM connection {s}"));
        }
        Ok((p.trim().into(), r.trim().into()))
    };
    let ((from_pos, from_r), (to_pos, to_r)) = (side(a)?, side(b)?);
    if from.trim().is_empty() || to.trim().is_empty() {
        return Err(format!("Invalid HELM connection {s}"));
    }
    Ok(Connection { from: from.trim().into(), to: to.trim().into(), from_pos, from_r, to_pos, to_r, note: n })
}

impl Helm {
    pub fn parse(text: &str) -> Result<Helm> {
        let t = text.trim();
        if t.is_empty() || t.len() > MAX_TEXT {
            return Err("Not a HELM string".into());
        }
        let sections = split_top(t, '$')?;
        if sections.len() > 5 {
            return Err("Too many HELM sections".into());
        }
        let get = |i: usize| sections.get(i).map_or("", |s| s.trim());
        let v2 = match get(4) {
            "" => false,
            "V2.0" => true,
            v => return Err(format!("Unknown HELM version {v}")),
        };
        let mut polymers = vec![];
        for p in split_top(get(0), '|')? {
            let p = polymer(p.trim())?;
            if polymers.iter().any(|q: &Polymer| q.id == p.id) {
                return Err(format!("HELM polymer {} appears twice", p.id));
            }
            polymers.push(p)
        }
        let connections = if get(1).is_empty() {
            vec![]
        } else {
            split_top(get(1), '|')?.into_iter().map(|c| connection(c.trim())).collect::<Result<_>>()?
        };
        Ok(Helm { polymers, connections, groups: get(2).into(), annotation: get(3).into(), v2 })
    }

    pub fn write(&self) -> String {
        let polymers: Vec<String> = self.polymers.iter().map(Polymer::write).collect();
        let connections: Vec<String> = self.connections.iter().map(Connection::write).collect();
        format!(
            "{}${}${}${}${}",
            polymers.join("|"),
            connections.join("|"),
            self.groups,
            self.annotation,
            if self.v2 { "V2.0" } else { "" }
        )
    }
    pub fn polymer(&self, id: &str) -> Option<usize> {
        self.polymers.iter().position(|p| p.id == id)
    }
}

impl Polymer {
    pub fn write(&self) -> String {
        let body = if self.kind == PolymerType::Blob {
            self.blob.clone()
        } else {
            self.units.iter().map(Unit::write).collect::<Vec<_>>().join(".")
        };
        let mut s = format!("{}{{{body}}}", self.id);
        if let Some(n) = &self.note {
            s += &format!("\"{n}\"")
        }
        s
    }
    /// Every monomer in order, repeats expanded (at most `limit`).
    pub fn expanded(&self, limit: usize) -> Result<Vec<Elem>> {
        let mut out = vec![];
        for u in &self.units {
            u.expand(&mut out, limit)?
        }
        Ok(out)
    }
}

fn count(r: &str) -> Result<usize> {
    // R15-3: a range (`'2-4'`) is refused with a message that says what to
    // write instead; it is not expanded to its minimum, which would draw
    // another molecule than the one the HELM describes. ChemDraw's own
    // answer to a range is not known yet (unconfirmed).
    if let Some((a, b)) = r.split_once('-') {
        return Err(format!(
            "The HELM repeat '{r}' is a range ({a} to {b} copies) and has no single structure: write one count, e.g. '{a}', to draw it"
        ));
    }
    r.parse::<usize>()
        .ok()
        .filter(|n| (1..=10_000).contains(n))
        .ok_or_else(|| format!("The HELM repeat '{r}' has no single structure"))
}

impl Unit {
    pub fn write(&self) -> String {
        match self {
            Unit::Plain(elems, r) => {
                let mut s: String = elems.iter().map(Elem::write).collect();
                if let Some(r) = r {
                    s += &format!("'{r}'")
                }
                s
            }
            Unit::Group(units, r) => {
                format!("({})'{r}'", units.iter().map(Unit::write).collect::<Vec<_>>().join("."))
            }
        }
    }
    fn expand(&self, out: &mut Vec<Elem>, limit: usize) -> Result<()> {
        let (n, inner): (usize, Vec<Elem>) = match self {
            Unit::Plain(elems, r) => (r.as_deref().map_or(Ok(1), count)?, elems.clone()),
            Unit::Group(units, r) => {
                let mut v = vec![];
                for u in units {
                    u.expand(&mut v, limit)?
                }
                (count(r)?, v)
            }
        };
        if out.len() + n * inner.len() > limit {
            return Err(format!("HELM with more than {limit} monomers"));
        }
        for _ in 0..n {
            out.extend(inner.iter().cloned())
        }
        Ok(())
    }
}

impl Elem {
    pub fn write(&self) -> String {
        let mut s = if self.bracket { format!("[{}]", self.id) } else { self.id.clone() };
        if let Some(n) = &self.note {
            s += &format!("\"{n}\"")
        }
        if self.branch {
            s = format!("({s})")
        }
        s
    }
}

impl Connection {
    pub fn write(&self) -> String {
        let mut s = format!("{},{},{}:{}-{}:{}", self.from, self.to, self.from_pos, self.from_r, self.to_pos, self.to_r);
        if let Some(n) = &self.note {
            s += &format!("\"{n}\"")
        }
        s
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn sections_and_units() {
        let h = Helm::parse("PEPTIDE1{A.[dK].(G.C)'3'.W'2'}\"cyclo\"|RNA1{R(A)P.[dR](T)[sP]}$$$$V2.0").unwrap();
        assert_eq!(h.polymers.len(), 2);
        assert_eq!(h.polymers[0].note.as_deref(), Some("cyclo"));
        let e = h.polymers[0].expanded(100).unwrap();
        let ids: Vec<&str> = e.iter().map(|x| x.id.as_str()).collect();
        assert_eq!(ids, ["A", "dK", "G", "C", "G", "C", "G", "C", "W", "W"]);
        let r = h.polymers[1].expanded(100).unwrap();
        assert_eq!(r.iter().filter(|x| x.branch).count(), 2);
        assert!(Helm::parse("PEPTIDE1{A.(G)}$$$$").is_err());
        assert!(Helm::parse("PEPTIDE1{A}|PEPTIDE1{G}$$$$").is_err());
        assert!(Helm::parse("PEPTIDE1{A.G'2-4'}$$$$").unwrap().polymers[0].expanded(100).is_err());
    }
}
