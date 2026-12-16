//! MDL V3000 molfiles and RXN V3000 reactions. Both are translated to and
//! from the V2000 reader/writer so that bond kinds, labels (SUP S-groups),
//! charges, isotopes, radicals and valences follow exactly the same rules.
use crate::{files::Result, model::*};

/// Splits a V3000 field list, keeping `(…)` lists and quoted strings whole.
fn tokens(s: &str) -> Vec<String> {
    let mut out = vec![];
    let mut cur = String::new();
    let mut depth = 0;
    let mut quoted = false;
    for c in s.chars() {
        match c {
            '"' => {
                quoted = !quoted;
                cur.push(c)
            }
            '(' if !quoted => {
                depth += 1;
                cur.push(c)
            }
            ')' if !quoted => {
                depth -= 1;
                cur.push(c)
            }
            c if c.is_whitespace() && depth == 0 && !quoted => {
                if !cur.is_empty() {
                    out.push(std::mem::take(&mut cur))
                }
            }
            _ => cur.push(c),
        }
    }
    if !cur.is_empty() {
        out.push(cur)
    }
    out
}
fn unquote(s: &str) -> String {
    s.trim_matches('"').replace("\"\"", "\"")
}
fn list(s: &str) -> Result<Vec<usize>> {
    let inner = s.trim_start_matches('(').trim_end_matches(')');
    let mut v = inner
        .split_whitespace()
        .map(|x| x.parse::<usize>().map_err(|_| "Bad V3000 list".to_string()));
    let n = v.next().ok_or("Empty V3000 list")??;
    let items: Vec<usize> = v.collect::<Result<_>>()?;
    if items.len() != n {
        return Err("V3000 list count mismatch".into());
    }
    Ok(items)
}
/// `M  V30` content lines with continuations joined.
fn v30_lines(s: &str) -> Vec<String> {
    let mut out: Vec<String> = vec![];
    let mut cont = false;
    for l in s.lines() {
        let Some(body) = l.strip_prefix("M  V30 ") else {
            cont = false;
            continue;
        };
        let (body, more) = match body.trim_end().strip_suffix('-') {
            Some(b) => (b.to_string(), true),
            None => (body.trim_end().to_string(), false),
        };
        if cont {
            out.last_mut().unwrap().push_str(&body)
        } else {
            out.push(body)
        }
        cont = more
    }
    out
}

/// Converts a V3000 molfile to equivalent V2000 text.
pub fn to_v2000(s: &str) -> Result<String> {
    let header: Vec<&str> = s.lines().take(3).collect();
    if header.len() < 3 {
        return Err("Missing molfile header".into());
    }
    let mut atoms = vec![];
    let mut bonds = vec![];
    let mut props = String::new();
    let mut section = String::new();
    let mut sgroups = 0;
    let mut sg = String::new();
    for l in v30_lines(s) {
        let t = tokens(&l);
        match t.first().map(String::as_str) {
            Some("BEGIN") => {
                section = t.get(1).cloned().unwrap_or_default();
                continue;
            }
            Some("END") => {
                section.clear();
                continue;
            }
            Some("COUNTS") | None => continue,
            _ => {}
        }
        let kv = |k: &str| {
            t.iter()
                .find_map(|x| x.strip_prefix(k).and_then(|r| r.strip_prefix('=')))
                .map(str::to_string)
        };
        match section.as_str() {
            "ATOM" => {
                if t.len() < 6 {
                    return Err("Bad V3000 atom".into());
                }
                let n = atoms.len() + 1;
                let num = |v: &str| v.parse::<f32>().map_err(|_| "Bad V3000 coordinate");
                let (x, y, z) = (num(&t[2])?, num(&t[3])?, num(&t[4])?);
                let map: usize = t[5].parse().map_err(|_| "Bad V3000 atom map")?;
                let val = match kv("VAL").map(|v| v.parse::<i32>()) {
                    Some(Ok(-1)) => 15,
                    Some(Ok(v @ 1..=14)) => v,
                    Some(_) => return Err("Bad V3000 valence".into()),
                    None => 0,
                };
                let sym = unquote(&t[1]);
                if sym.len() > 3 || map > 999 {
                    return Err("Unsupported V3000 atom".into());
                }
                // Reaction stereo and exact change (WP-F).
                let flag = |k: &str| kv(k).and_then(|v| v.parse::<i32>().ok()).unwrap_or(0);
                let (invret, exachg) = (flag("INVRET"), flag("EXACHG"));
                atoms.push(format!(
                    "{x:10.4}{y:10.4}{z:10.4} {sym:<3} 0  0  0  0  0{val:3}  0  0  0{map:3}{invret:3}{exachg:3}"
                ));
                for (key, tag) in [("CHG", "CHG"), ("RAD", "RAD"), ("MASS", "ISO")] {
                    if let Some(v) = kv(key) {
                        let v: i32 = v.parse().map_err(|_| format!("Bad V3000 {key}"))?;
                        props += &format!("M  {tag}  1{n:4}{v:4}\n")
                    }
                }
            }
            "BOND" => {
                if t.len() < 4 {
                    return Err("Bad V3000 bond".into());
                }
                let ty: usize = t[1].parse().map_err(|_| "Bad V3000 bond type")?;
                let cfg = kv("CFG")
                    .map(|v| v.parse::<usize>().unwrap_or(0))
                    .unwrap_or(0);
                let st = match (ty, cfg) {
                    (1, 1) => 1,
                    (1, 2) => 4,
                    (1, 3) => 6,
                    (2, 2) => 3,
                    _ => 0,
                };
                let a: usize = t[2].parse().map_err(|_| "Bad V3000 bond atom")?;
                let b: usize = t[3].parse().map_err(|_| "Bad V3000 bond atom")?;
                let rxctr = kv("RXCTR").and_then(|v| v.parse::<i32>().ok()).unwrap_or(0);
                bonds.push(format!("{a:3}{b:3}{ty:3}{st:3}  0  0{rxctr:3}"))
            }
            "SGROUP" => {
                if t.get(1).map(String::as_str) != Some("SUP") {
                    continue;
                }
                sgroups += 1;
                let n = sgroups;
                sg += &format!("M  STY  1 {n:3} SUP\n");
                if let Some(a) = kv("ATOMS") {
                    for chunk in list(&a)?.chunks(15) {
                        sg += &format!("M  SAL {n:3}{:3}", chunk.len());
                        for x in chunk {
                            sg += &format!(" {x:3}")
                        }
                        sg.push('\n')
                    }
                }
                if let Some(b) = kv("XBONDS") {
                    for chunk in list(&b)?.chunks(15) {
                        sg += &format!("M  SBL {n:3}{:3}", chunk.len());
                        for x in chunk {
                            sg += &format!(" {x:3}")
                        }
                        sg.push('\n')
                    }
                }
                if let Some(label) = kv("LABEL") {
                    sg += &format!("M  SMT {n:3} {}\n", unquote(&label))
                }
                if kv("ESTATE").as_deref() == Some("E") {
                    sg += &format!("M  SDS EXP  1 {n:3}\n")
                }
            }
            _ => {}
        }
    }
    if atoms.len() > 999 || bonds.len() > 999 {
        return Err("V3000 import supports up to 999 atoms and bonds".into());
    }
    Ok(format!(
        "{}\n{}\n{}\n{:3}{:3}  0  0  0  0            999 V2000\n{}{}{props}{sg}M  END\n",
        header[0],
        header[1],
        header[2],
        atoms.len(),
        bonds.len(),
        atoms.iter().map(|a| format!("{a}\n")).collect::<String>(),
        bonds.iter().map(|b| format!("{b}\n")).collect::<String>(),
    ))
}

/// V3000 text equivalent to the V2000 molfile `v2`.
fn from_v2000(v2: &str) -> Result<String> {
    let lines: Vec<&str> = v2.lines().collect();
    let col =
        |s: &str, a: usize, b: usize| s.get(a..b.min(s.len())).unwrap_or("").trim().to_string();
    let counts = lines.get(3).ok_or("Missing counts")?;
    let n: usize = col(counts, 0, 3).parse().map_err(|_| "Bad counts")?;
    let m: usize = col(counts, 3, 6).parse().map_err(|_| "Bad counts")?;
    let mut props: Vec<Vec<String>> = vec![vec![]; n];
    let mut sgroups: Vec<(usize, Vec<usize>, Vec<usize>, String)> = vec![];
    let group = |sgroups: &mut Vec<(usize, Vec<usize>, Vec<usize>, String)>, i: usize| {
        if let Some(k) = sgroups.iter().position(|g| g.0 == i) {
            k
        } else {
            sgroups.push((i, vec![], vec![], String::new()));
            sgroups.len() - 1
        }
    };
    for l in lines.iter().skip(4 + n + m) {
        let t: Vec<&str> = l.split_whitespace().collect();
        if t.first() != Some(&"M") || t.len() < 3 {
            continue;
        }
        let num = |s: &str| s.parse::<usize>().map_err(|_| "Bad property".to_string());
        match t[1] {
            "CHG" | "RAD" | "ISO" => {
                let key = match t[1] {
                    "ISO" => "MASS",
                    k => k,
                };
                for pair in t[3..].chunks(2) {
                    if let [i, v] = pair {
                        props[num(i)? - 1].push(format!("{key}={v}"))
                    }
                }
            }
            "STY" => {
                for pair in t[3..].chunks(2) {
                    if let [i, _] = pair {
                        group(&mut sgroups, num(i)?);
                    }
                }
            }
            "SAL" | "SBL" => {
                let k = group(&mut sgroups, num(t[2])?);
                let items: Vec<usize> = t[4..].iter().map(|x| num(x)).collect::<Result<_>>()?;
                if t[1] == "SAL" {
                    sgroups[k].1.extend(items)
                } else {
                    sgroups[k].2.extend(items)
                }
            }
            "SMT" => {
                let k = group(&mut sgroups, num(t[2])?);
                sgroups[k].3 = l.get(11..).unwrap_or("").trim().to_string()
            }
            _ => {}
        }
    }
    let mut s = format!(
        "{}\n{}\n{}\n  0  0  0     0  0            999 V3000\nM  V30 BEGIN CTAB\nM  V30 COUNTS {n} {m} {} 0 0\nM  V30 BEGIN ATOM\n",
        lines[0],
        lines[1],
        lines[2],
        sgroups.len()
    );
    for i in 0..n {
        let l = lines[4 + i];
        let (x, y, z) = (col(l, 0, 10), col(l, 10, 20), col(l, 20, 30));
        let sym = col(l, 31, 34);
        let val: i32 = col(l, 48, 51).parse().unwrap_or(0);
        let map = col(l, 60, 63);
        let mut extra = props[i].clone();
        if val != 0 {
            extra.push(format!("VAL={}", if val == 15 { -1 } else { val }))
        }
        for (key, start) in [("INVRET", 63), ("EXACHG", 66)] {
            let v = crate::reaction_flags::mdl_column(l, start);
            if v != 0 {
                extra.push(format!("{key}={v}"))
            }
        }
        let tail: String = extra.iter().map(|e| format!(" {e}")).collect();
        s += &format!(
            "M  V30 {} {sym} {x} {y} {z} {}{tail}\n",
            i + 1,
            if map.is_empty() { "0" } else { &map }
        )
    }
    s += "M  V30 END ATOM\nM  V30 BEGIN BOND\n";
    for j in 0..m {
        let l = lines[4 + n + j];
        let (a, b, ord, st) = (col(l, 0, 3), col(l, 3, 6), col(l, 6, 9), col(l, 9, 12));
        let cfg = match (ord.as_str(), st.as_str()) {
            ("1", "1") => " CFG=1",
            ("1", "6") => " CFG=3",
            ("1", "4") => " CFG=2",
            ("2", "3") => " CFG=2",
            _ => "",
        };
        let rxctr = match crate::reaction_flags::mdl_column(l, 18) {
            0 => String::new(),
            v => format!(" RXCTR={v}"),
        };
        s += &format!("M  V30 {} {ord} {a} {b}{cfg}{rxctr}\n", j + 1)
    }
    s += "M  V30 END BOND\n";
    if !sgroups.is_empty() {
        s += "M  V30 BEGIN SGROUP\n";
        for (k, (_, atoms, xb, label)) in sgroups.iter().enumerate() {
            let fmt = |v: &[usize]| {
                format!(
                    "({}{})",
                    v.len(),
                    v.iter().map(|x| format!(" {x}")).collect::<String>()
                )
            };
            let label = if label.contains(' ') || label.contains('"') {
                format!("\"{}\"", label.replace('"', "\"\""))
            } else {
                label.clone()
            };
            s += &format!(
                "M  V30 {} SUP 0 ATOMS={} XBONDS={} LABEL={label}\n",
                k + 1,
                fmt(atoms),
                fmt(xb)
            );
        }
        s += "M  V30 END SGROUP\n";
    }
    Ok(s + "M  V30 END CTAB\nM  END\n")
}

/// MOL V3000 text for a structure (labels as SUP S-groups).
pub fn write(d: &Doc) -> Result<String> {
    // Query features, S-groups and enhanced stereo collections (WP-I).
    if let Some(s) = crate::molquery::write_v3000(d) {
        return s;
    }
    crate::attach::write_v3000(d, |p| from_v2000(&p.to_mol()?))
}

/// A multicenter / variable attachment bond of a V3000 molfile:
/// (atom 1, atom 2, `ENDPTS` atoms, `ATTACH` value), 1-based.
pub type EndpointBond = (usize, usize, Vec<usize>, String);
/// Every `ENDPTS` bond of a V3000 molfile.
pub fn endpoint_bonds(s: &str) -> Result<Vec<EndpointBond>> {
    let mut out = vec![];
    let mut section = String::new();
    for l in v30_lines(s) {
        let t = tokens(&l);
        match t.first().map(String::as_str) {
            Some("BEGIN") => section = t.get(1).cloned().unwrap_or_default(),
            Some("END") => section.clear(),
            _ if section == "BOND" && t.len() >= 4 => {
                let kv = |k: &str| t.iter().find_map(|x| x.strip_prefix(k).and_then(|r| r.strip_prefix('=')));
                if let Some(pts) = kv("ENDPTS") {
                    let a = t[2].parse().map_err(|_| "Bad V3000 bond atom")?;
                    let b = t[3].parse().map_err(|_| "Bad V3000 bond atom")?;
                    out.push((a, b, list(pts)?, kv("ATTACH").unwrap_or("ALL").to_string()))
                }
            }
            _ => {}
        }
    }
    Ok(out)
}

/// RXN V3000 for a drawing with one forward arrow.
pub fn write_rxn(d: &Doc) -> Result<String> {
    let (groups, left) = d.exchange_groups()?;
    let mut out = format!(
        "$RXN V3000\nBondpaper\n  Bondpaper\n\nM  V30 COUNTS {} {}\n",
        left,
        groups.len() - left
    );
    for (side, range) in [("REACTANT", 0..left), ("PRODUCT", left..groups.len())] {
        out += &format!("M  V30 BEGIN {side}\n");
        for g in &groups[range] {
            let mol = write(&d.subset(g))?;
            let start = mol.find("M  V30 BEGIN CTAB").ok_or("Bad CTAB")?;
            let end = mol.find("M  END").ok_or("Bad CTAB")?;
            out += &mol[start..end];
        }
        out += &format!("M  V30 END {side}\n");
    }
    Ok(out + "M  END\n")
}

/// Reads an RXN V3000 reaction.
pub fn read_rxn(s: &str) -> Result<Doc> {
    let mut parts = vec![];
    let mut left = None;
    let mut side = "";
    let mut block: Option<String> = None;
    for l in s.lines() {
        let body = l.strip_prefix("M  V30 ").map(str::trim);
        match body {
            Some(b) if b.starts_with("BEGIN REACTANT") => side = "R",
            Some(b) if b.starts_with("BEGIN PRODUCT") => {
                side = "P";
                left = Some(parts.len())
            }
            Some(b) if b.starts_with("BEGIN AGENT") => {
                return Err("RXN supports reactants and products without agents".into())
            }
            Some(b) if b.starts_with("END REACTANT") || b.starts_with("END PRODUCT") => side = "",
            Some(b) if b.starts_with("BEGIN CTAB") => {
                if side.is_empty() {
                    return Err("RXN component outside a reaction side".into());
                }
                block = Some(format!("{l}\n"))
            }
            Some(b) if b.starts_with("END CTAB") => {
                let mut text = block.take().ok_or("Unexpected END CTAB")?;
                text += l;
                text.push('\n');
                let mol = format!(
                    "\n  Bondpaper\n\n  0  0  0     0  0            999 V3000\n{text}M  END\n"
                );
                let part = Doc::parse(&mol, "mol")?;
                if parts.len() >= 256 {
                    return Err("RXN supports up to 256 components".into());
                }
                parts.push(part)
            }
            _ => {
                if let Some(b) = block.as_mut() {
                    b.push_str(l);
                    b.push('\n')
                }
            }
        }
    }
    let left = left.unwrap_or(parts.len());
    Doc::assemble(parts, left)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn v3000_round_trip_with_kinds_and_labels() {
        let mut d = Doc::from_smiles("CC(=O)NC").unwrap();
        d.atoms[0].q = 1;
        d.atoms[0].isotope = 13;
        d.bonds[0].2 = 4;
        let cn = d.find(1, 3).unwrap();
        d.bonds[cn].2 = 14;
        d.set_label(4, "OMe");
        let text = write(&d).unwrap();
        assert!(text.contains("V3000") && text.contains("SUP") && text.contains("LABEL=OMe"));
        assert!(text.contains("CFG=1") && text.contains("CHG=1") && text.contains("MASS=13"));
        let back = Doc::parse(&text, "mol").unwrap();
        assert_eq!(back.summary(), d.summary());
        assert!(back.atoms.iter().any(|a| a.e == "OMe"));
        assert!(back.bonds.iter().any(|b| b.2 == 14) && back.bonds.iter().any(|b| b.2 == 4));
        // Continuation lines and quoted labels are accepted.
        let wrapped = text.replace("LABEL=OMe", "-\nM  V30 LABEL=\"OMe\"");
        let back = Doc::parse(&wrapped, "mol").unwrap();
        assert!(back.atoms.iter().any(|a| a.e == "OMe"));
    }

    #[test]
    fn rxn_v3000_round_trip() {
        let d = Doc::from_smiles("CCO.CC(=O)O>>CCOC(C)=O").unwrap();
        let text = write_rxn(&d).unwrap();
        assert!(text.starts_with("$RXN V3000"));
        let back = Doc::parse(&text, "rxn").unwrap();
        assert_eq!(back.exchange_groups().unwrap().1, 2);
        assert_eq!(back.smiles().unwrap(), d.smiles().unwrap());
    }
}
