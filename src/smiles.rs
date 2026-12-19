//! Conservative SMILES subset for single and disconnected structure exchange.
use crate::{files::Result, model::*};
use emath::{vec2, Vec2};
use std::collections::HashMap;
/// `monomer_manager::stereo_smiles` of a wedged drawing, refused when the
/// SMILES does not keep the drawing's stereo (review-19: it writes `@`/`@@`
/// only for centres with an R/S descriptor, so the ring cis/trans of
/// trans-1,4-dimethylcyclohexane or of an inositol was dropped without a
/// word; before verify-19 every wedged drawing was refused). The InChI of
/// the SMILES read back must equal the drawing's.
fn stereo_checked(d: &Doc) -> Result<String> {
    let out = crate::monomer_manager::stereo_smiles(d)?;
    let Ok(want) = crate::inchi::inchi(d) else { return Ok(out) };
    if want.split('/').any(|l| l.starts_with('t') || l.starts_with('b')) {
        let got = Doc::from_smiles(&out).ok().and_then(|b| crate::inchi::inchi(&b).ok());
        if got.as_deref() != Some(want.as_str()) {
            return Err("SMILES export cannot keep this drawing's stereo (a centre with no R/S, such as ring cis/trans): use Copy As InChI, MOL or CDXML".into());
        }
    }
    Ok(out)
}

impl Doc {
    pub fn from_smiles(input: &str) -> Result<Self> {
        let input = input.trim();
        if !input.is_ascii() || input.is_empty() || input.len() > 4096 {
            return Err("Expected a short ASCII SMILES string".into());
        }
        if input.contains('>') {
            let (l, r) = input
                .split_once(">>")
                .filter(|(l, r)| !l.contains('>') && !r.contains('>'))
                .ok_or("Expected reactants>>products without agents")?;
            return Self::assemble(vec![Self::from_smiles(l)?, Self::from_smiles(r)?], 1);
        }
        let mut chars = input.chars().peekable();
        let mut doc = Self::default();
        let mut cur: Option<usize> = None;
        let mut branches = vec![];
        let mut rings: HashMap<u32, (usize, Option<u8>)> = HashMap::new();
        let mut pending = None;
        let mut aromatic = vec![];
        let mut required = vec![];
        let mut explicit = vec![];
        let mut last = '.';
        // Stereo marks (R7-2): `@`/`@@` and `/` `\\` bonds.
        let mut stereo = crate::smiles_stereo::Recorder::default();
        let mut dir: Option<char> = None;
        while let Some(ch) = chars.next() {
            match ch {
                '(' if pending.is_none() && last != '(' => {
                    branches.push(cur.ok_or("Missing branch point")?)
                }
                ')' if pending.is_none() && last != '(' && cur.is_some() => {
                    cur = Some(branches.pop().ok_or("Unexpected closing parenthesis")?)
                }
                '.' if pending.is_none()
                    && cur.is_some()
                    && branches.is_empty()
                    && rings.is_empty() =>
                {
                    cur = None
                }
                '/' | '\\' if cur.is_some() && pending.is_none() => {
                    pending = Some(1);
                    dir = Some(ch);
                }
                '-' | '=' | '#' if cur.is_some() && pending.is_none() => {
                    pending = Some(match ch {
                        '=' => 2,
                        '#' => 3,
                        _ => 1,
                    })
                }
                '0'..='9' | '%' => {
                    let i = cur.ok_or("Ring before atom")?;
                    let key = if ch == '%' {
                        let mut digit = || {
                            chars
                                .next()
                                .and_then(|c| c.to_digit(10))
                                .ok_or("Missing ring digit")
                        };
                        10 * digit()? + digit()?
                    } else {
                        ch.to_digit(10).unwrap()
                    };
                    if let Some((j, k)) = rings.remove(&key) {
                        if i == j
                            || doc.find(i, j).is_some()
                            || pending.is_some() && k.is_some() && k != pending
                        {
                            return Err("Invalid ring closure".into());
                        }
                        doc.link(j, i, pending.take().or(k).unwrap_or(1));
                        stereo.ring_close(i, j, key, dir.take());
                    } else {
                        rings.insert(key, (i, pending.take()));
                        stereo.ring_open(i, key, dir.take());
                    }
                }
                '[' | 'A'..='Z' | 'c' | 'n' | 'o' | 's' | '*' => {
                    let bracket = ch == '[';
                    let mut isotope = 0;
                    if bracket && chars.peek().is_some_and(char::is_ascii_digit) {
                        let mut digits = String::new();
                        while let Some(c) = chars.next_if(char::is_ascii_digit) {
                            digits.push(c)
                        }
                        isotope = digits
                            .parse::<u16>()
                            .ok()
                            .filter(|n| *n != 0)
                            .ok_or("Invalid isotope")?;
                    }
                    let first = if bracket {
                        chars.next().ok_or("Missing element")?
                    } else {
                        ch
                    };
                    let ar = first.is_ascii_lowercase();
                    if ar && !matches!(first, 'c' | 'n' | 'o' | 's') {
                        return Err("Unsupported aromatic atom".into());
                    }
                    let mut e = first.to_ascii_uppercase().to_string();
                    if matches!((first, chars.peek()), ('B', Some('r')) | ('C', Some('l')))
                        || (bracket && chars.peek().is_some_and(char::is_ascii_lowercase))
                    {
                        e.push(chars.next().unwrap())
                    }
                    if element(&e).is_none()
                        || special(&e)
                        || !bracket
                            && !matches!(
                                e.as_str(),
                                "B" | "C" | "N" | "O" | "P" | "S" | "Cl" | "Br" | "I" | "F" | "*"
                            )
                    {
                        return Err(format!("Unsupported SMILES atom {e}"));
                    }
                    let mut map = 0;
                    let mut q = 0;
                    let mut h = 0;
                    let mut chiral = 0;
                    if bracket {
                        while chars.next_if_eq(&'@').is_some() {
                            chiral += 1
                        }
                        if chiral > 2 {
                            return Err("Unsupported stereochemistry class".into());
                        }
                        if chars.next_if_eq(&'H').is_some() {
                            h = chars
                                .next_if(char::is_ascii_digit)
                                .map_or(1, |c| c as i32 - 48)
                        }
                        if let Some(sign) = chars.next_if(|c| matches!(c, '+' | '-')) {
                            let amount = chars
                                .next_if(char::is_ascii_digit)
                                .map_or(1, |c| c as i32 - 48);
                            q = if sign == '+' { amount } else { -amount }
                        }
                        if chars.next_if_eq(&':').is_some() {
                            let digits: String =
                                std::iter::from_fn(|| chars.next_if(char::is_ascii_digit))
                                    .collect();
                            map = digits
                                .parse::<u16>()
                                .ok()
                                .filter(|&n| n > 0)
                                .ok_or("Expected map number 1-65535")?;
                        }
                        if chars.next() != Some(']') {
                            return Err("Unsupported bracket, isotope or stereochemistry".into());
                        }
                    }
                    let p = if let Some(i) = cur {
                        let origin = doc.atoms[i].p;
                        let mut p = doc.extend(origin);
                        if let Some(b) = doc.bonds.iter().find(|b| b.1 == i) {
                            let axis = (origin - doc.atoms[b.0].p).angle();
                            for t in [1., -1.] {
                                let candidate = origin
                                    + Vec2::angled(axis + t * std::f32::consts::FRAC_PI_3) * L;
                                if doc.near(candidate, L * 0.8).is_none() {
                                    p = candidate;
                                    break;
                                }
                            }
                        }
                        p
                    } else {
                        vec2(doc.bounds().1.x + L * 2., 0.)
                    };
                    let j = doc.add(p, &e);
                    doc.atoms[j].q = q;
                    doc.atoms[j].isotope = isotope;
                    doc.atoms[j].map = map;
                    if let Some(i) = cur {
                        doc.link(i, j, pending.take().unwrap_or(1))
                    }
                    stereo.atom(j, cur, chiral, h, dir.take());
                    aromatic.push(ar);
                    required.push(ar && !(e == "O" || e == "S" || e == "N" && h > 0));
                    if bracket {
                        explicit.push((j, h))
                    }
                    cur = Some(j);
                    if j >= 400 {
                        return Err("SMILES import supports 400 atoms".into());
                    }
                }
                _ => return Err(format!("Unexpected or unsupported SMILES character {ch}")),
            }
            last = ch;
        }
        if !branches.is_empty() || !rings.is_empty() || pending.is_some() || cur.is_none() {
            return Err("Incomplete SMILES".into());
        }
        for (i, ar) in aromatic.iter().enumerate() {
            if *ar
                && doc
                    .bonds
                    .iter()
                    .filter(|b| (b.0 == i && aromatic[b.1]) || (b.1 == i && aromatic[b.0]))
                    .count()
                    < 2
            {
                return Err("Incomplete aromatic ring".into());
            }
        }
        fn pair(d: &mut Doc, need: &mut [bool], budget: &mut usize) -> bool {
            let Some(i) = need.iter().position(|x| *x) else {
                return true;
            };
            if *budget == 0 {
                return false;
            }
            *budget -= 1;
            need[i] = false;
            for k in 0..d.bonds.len() {
                let Bond(a, b, v) = d.bonds[k];
                if v != 1 || a != i && b != i {
                    continue;
                }
                let j = a + b - i;
                if !need[j] {
                    continue;
                }
                need[j] = false;
                d.bonds[k].2 = 2;
                if pair(d, need, budget) {
                    return true;
                }
                d.bonds[k].2 = 1;
                need[j] = true
            }
            need[i] = true;
            false
        }
        // A neutral aromatic nitrogen with three connections ("Cn1ccnc1",
        // N9 of a nucleoside) and an aromatic atom that already carries a
        // written exocyclic double bond ("c(=O)") take no ring double bond.
        for (i, need) in required.iter_mut().enumerate() {
            let mine = || doc.bonds.iter().filter(move |b| b.0 == i || b.1 == i);
            if *need
                && (doc.atoms[i].e == "N" && doc.atoms[i].q == 0 && mine().count() == 3
                    || mine().any(|b| b.2 == 2))
            {
                *need = false
            } else if aromatic[i] && doc.atoms[i].e == "N" && doc.atoms[i].q > 0 && mine().count() == 2 {
                // Pyridinium "[nH+]" keeps its ring double bond.
                *need = true
            }
        }
        if !pair(&mut doc, &mut required, &mut 10000) {
            return Err("Cannot assign aromatic bond orders".into());
        }
        let vals = doc.valences();
        for (i, h) in explicit {
            if doc.hydrogens(i, vals[i]) == h {
                continue;
            }
            // A bracket donor atom on a metal ("[P](Ph)3" in Pd(PPh3)4, an
            // NHC carbon) has one bond more than its valence: a dative bond,
            // not a radical (R7-2).
            let on_metal = doc.bonds.iter().any(|b| {
                (b.0 == i || b.1 == i) && crate::inchi::is_metal(&doc.atoms[b.0 + b.1 - i].e)
            });
            if on_metal && doc.hydrogens(i, vals[i]) - h == 1 && !crate::inchi::is_metal(&doc.atoms[i].e) {
                doc.atoms[i].fixed_h = Some(h as u8);
            } else {
                doc.atoms[i].read_count(vals[i], h)?
            }
        }
        doc.cleanup(&[])?;
        stereo.apply(&mut doc);
        doc.validate()
    }
    pub fn smiles(&self) -> Result<String> {
        if crate::labels::has_custom(self) {
            // Residues expand with their configuration, written as `@`/`@@`
            // (R19-P), as are wedges drawn on the atoms around them.
            return stereo_checked(&crate::labels::expanded(&*crate::residue_export::prepared(self)?));
        }
        if !self.arrows.is_empty() {
            let (groups, left) = self.exchange_groups()?;
            let side = |ids: &[Vec<usize>]| self.subset(&ids.concat()).smiles();
            let out = format!("{}>>{}", side(&groups[..left])?, side(&groups[left..])?);
            if out.len() > 4096 {
                return Err("Reaction exceeds SMILES size limit".into());
            }
            return Ok(out);
        }
        // Wedged centres are written as `@`/`@@` (verify-19: Copy As SMILES
        // of any wedged drawing, an expanded peptide included, refused with
        // "…without annotations or stereo bonds"). `stereo_smiles` writes
        // the drawing without its wedges, so this does not recurse.
        if self.bonds.iter().any(|b| matches!(b.2, 4 | 5 | 15 | 16)) {
            return stereo_checked(self);
        }
        if self.atoms.iter().any(|a| special(&a.e)) {
            return Err("Use CDXML for special atoms".into());
        }
        if self.atoms.iter().any(|a| a.query.is_some()) {
            return Err("Use Copy as SMARTS for query atoms".into());
        }
        if self.atoms.is_empty()
            || self.atoms.len() > 400
            || !self.notes.is_empty()
            || !self.figures.is_empty()
            || !self.arrows.is_empty()
            || self
                .bonds
                .iter()
                .any(|b| matches!(b.2, 4 | 5 | 15 | 16) || b.2 > MAX_BOND_KIND)
        {
            return Err(
                "SMILES export supports up to 400 atoms without annotations or stereo bonds".into(),
            );
        }
        let mut children = vec![vec![]; self.atoms.len()];
        let mut tags = vec![String::new(); self.atoms.len()];
        let mut seen = vec![false; self.atoms.len()];
        let mut roots = vec![];
        let mut ring = 0;
        // Aromatic (kind 12/13) bonds export as lowercase aromatic atoms.
        let aromatic: Vec<bool> = (0..self.atoms.len())
            .map(|i| {
                matches!(self.atoms[i].e.as_str(), "B" | "C" | "N" | "O" | "P" | "S" | "As" | "Se")
                    && self
                        .bonds
                        .iter()
                        .any(|b| (b.0 == i || b.1 == i) && matches!(b.2, 12 | 13))
            })
            .collect();
        let symbol = |a: usize, b: usize, k: u8| match k {
            2 | 11 | 18 => "=",
            3 => "#",
            10 => "$",
            12 | 13 if aromatic[a] && aromatic[b] => "",
            12 | 13 => ":",
            _ if aromatic[a] && aromatic[b] => "-",
            _ => "",
        };
        for i in 0..self.atoms.len() {
            if seen[i] {
                continue;
            }
            roots.push(i);
            seen[i] = true;
            let mut stack = vec![i];
            while let Some(j) = stack.pop() {
                for &Bond(a, b, k) in &self.bonds {
                    // Hydrogen bonds are not part of the connection table.
                    if a != j && b != j || k == 17 {
                        continue;
                    }
                    let x = a + b - j;
                    if !seen[x] {
                        seen[x] = true;
                        children[j].push((x, symbol(j, x, k)));
                        stack.push(x)
                    } else if a == j
                        && !children[j].iter().any(|&(v, _)| v == x)
                        && !children[x].iter().any(|&(v, _)| v == j)
                    {
                        ring += 1;
                        if ring > 99 {
                            return Err("Too many ring closures".into());
                        }
                        let label = if ring < 10 {
                            ring.to_string()
                        } else {
                            format!("%{ring}")
                        };
                        tags[j] += symbol(j, x, k);
                        tags[j] += &label;
                        tags[x] += &label
                    }
                }
            }
        }
        let vals = self.valences();
        for (i, a) in self.atoms.iter().enumerate() {
            let h = self.hydrogens(i, vals[i]);
            if h < 0 {
                return Err("Check valence before exporting SMILES".into());
            }
            if matches!(a.radical, Radical::Singlet | Radical::Triplet) {
                return Err("Use a project or MOL to preserve spin multiplicity".into());
            }
            if a.fixed_h.is_some() || !a.radical.absent() {
                let mut copy = a.clone();
                copy.radical = Radical::None;
                copy.read_count(vals[i], h)?;
                if copy.radical != a.radical {
                    return Err("SMILES cannot retain this radical assignment".into());
                }
            }
            let mut s = if aromatic[i] {
                a.e.to_lowercase()
            } else {
                a.e.clone()
            };
            if !a.radical.absent()
                || a.fixed_h.is_some()
                || a.map != 0
                || a.isotope != 0
                || a.q != 0
                || !matches!(
                    a.e.as_str(),
                    "B" | "C" | "N" | "O" | "P" | "S" | "Cl" | "Br" | "I" | "F" | "*"
                )
            {
                if h > 0 {
                    s += "H";
                    if h > 1 {
                        s += &h.to_string()
                    }
                }
                if a.q != 0 {
                    s += if a.q > 0 { "+" } else { "-" };
                    if a.q.abs() > 1 {
                        s += &a.q.abs().to_string()
                    }
                }
                if a.isotope != 0 {
                    s = format!("{}{s}", a.isotope)
                }
                if a.map != 0 {
                    s += &format!(":{}", a.map)
                }
                s = format!("[{s}]")
            }
            tags[i] = s + &tags[i]
        }
        fn walk(i: usize, children: &[Vec<(usize, &str)>], tags: &[String]) -> String {
            let mut out = tags[i].clone();
            for (k, &(x, sym)) in children[i].iter().enumerate() {
                let branch = k + 1 < children[i].len();
                if branch {
                    out += "("
                }
                out += sym;
                out += &walk(x, children, tags);
                if branch {
                    out += ")"
                }
            }
            out
        }
        Ok(roots
            .into_iter()
            .map(|i| walk(i, &children, &tags))
            .collect::<Vec<_>>()
            .join("."))
    }
}
