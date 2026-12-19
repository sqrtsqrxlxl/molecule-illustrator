//! Biopolymer text exchange (WP-A): Copy As HELM recognises peptide and
//! DNA/RNA structures, Paste Special reads FASTA and three-letter peptide
//! text (`H-Ala-Gly-NH2`).
//!
//! Recognition cuts a structure into residues (peptide bonds, phosphodiester
//! links) and compares each residue with the residues `crate::sequence`
//! builds, using a graph invariant over element, charge, hydrogen count and
//! connectivity. Kekulé placement does not matter; a drawing that is not
//! made of standard residues is "Not a biopolymer".
//!
//! Copy As HELM (Natural Analog) (R4-8) also accepts modified residues: a
//! residue that matches a standard one by its heavy-atom skeleton (charge,
//! isotope, hydrogen count and bond orders ignored) is written as that
//! residue, and a residue that matches nothing becomes `X` (peptides) or
//! `N` (nucleotides).
use crate::{
    files::Result,
    model::Doc,
    sequence::{Kind, AMINO_ACIDS},
};
use std::{
    collections::hash_map::DefaultHasher,
    hash::{Hash, Hasher},
    sync::OnceLock,
};

fn hash<T: Hash>(t: T) -> u64 {
    let mut h = DefaultHasher::new();
    t.hash(&mut h);
    h.finish()
}
fn neighbors(d: &Doc) -> Vec<Vec<usize>> {
    let mut adj = vec![vec![]; d.atoms.len()];
    for b in &d.bonds {
        adj[b.0].push(b.1);
        adj[b.1].push(b.0)
    }
    adj
}
/// Weisfeiler-Lehman invariant of a whole drawing (sorted atom classes).
fn invariant(d: &Doc) -> Vec<u64> {
    let adj = neighbors(d);
    let v = d.valences();
    let mut label: Vec<u64> = (0..d.atoms.len())
        .map(|i| {
            let a = &d.atoms[i];
            hash((&a.e, a.q, a.isotope, d.hydrogens(i, v[i]), adj[i].len()))
        })
        .collect();
    for _ in 0..d.atoms.len().min(40) {
        label = (0..label.len())
            .map(|i| {
                let mut around: Vec<u64> = adj[i].iter().map(|&j| label[j]).collect();
                around.sort_unstable();
                hash((label[i], around))
            })
            .collect();
    }
    label.sort_unstable();
    label
}

/// Heavy-atom skeleton invariant: element and connectivity only.
fn skeleton(d: &Doc) -> Vec<u64> {
    let adj = neighbors(d);
    let mut label: Vec<u64> = (0..d.atoms.len()).map(|i| hash((&d.atoms[i].e, adj[i].len()))).collect();
    for _ in 0..d.atoms.len().min(40) {
        label = (0..label.len())
            .map(|i| {
                let mut around: Vec<u64> = adj[i].iter().map(|&j| label[j]).collect();
                around.sort_unstable();
                hash((label[i], around))
            })
            .collect();
    }
    label.sort_unstable();
    label
}

fn carbonyl(d: &Doc, c: usize) -> bool {
    d.atoms[c].e == "C"
        && d.bonds.iter().any(|b| {
            b.2 == 2 && (b.0 == c || b.1 == c) && d.atoms[b.0 + b.1 - c].e == "O"
        })
}
/// Connected pieces after removing bond index set `cut`, and atom → piece.
fn pieces(d: &Doc, cut: &[usize], skip: &[bool]) -> (Vec<Vec<usize>>, Vec<usize>) {
    let mut of = vec![usize::MAX; d.atoms.len()];
    let mut out: Vec<Vec<usize>> = vec![];
    for s in 0..d.atoms.len() {
        if of[s] != usize::MAX || skip[s] {
            continue;
        }
        let k = out.len();
        let mut stack = vec![s];
        of[s] = k;
        let mut members = vec![];
        while let Some(x) = stack.pop() {
            members.push(x);
            for (bi, b) in d.bonds.iter().enumerate() {
                if cut.contains(&bi) || (b.0 != x && b.1 != x) {
                    continue;
                }
                let y = b.0 + b.1 - x;
                if !skip[y] && of[y] == usize::MAX {
                    of[y] = k;
                    stack.push(y)
                }
            }
        }
        members.sort_unstable();
        out.push(members)
    }
    (out, of)
}
/// Orders pieces along `links` (from → to); every piece must be on one chain.
fn chain(n: usize, links: &[(usize, usize)]) -> Option<Vec<usize>> {
    let mut next = vec![None; n];
    let mut incoming = vec![0; n];
    for &(a, b) in links {
        if a == b || next[a].is_some() {
            return None;
        }
        next[a] = Some(b);
        incoming[b] += 1
    }
    let starts: Vec<usize> = (0..n).filter(|&i| incoming[i] == 0).collect();
    if starts.len() != 1 || incoming.iter().any(|&c| c > 1) {
        return None;
    }
    let mut order = vec![starts[0]];
    while let Some(x) = next[*order.last()?] {
        if order.contains(&x) {
            return None;
        }
        order.push(x)
    }
    (order.len() == n).then_some(order)
}
/// Peptide residues in N → C order, cut at the backbone amide bonds.
fn peptide_residues(d: &Doc) -> Option<Vec<Doc>> {
    let adj = neighbors(d);
    let mut cut = vec![];
    let mut links = vec![];
    for (bi, b) in d.bonds.iter().enumerate() {
        if b.2 != 1 {
            continue;
        }
        for (c, n) in [(b.0, b.1), (b.1, b.0)] {
            let backbone_n = d.atoms[n].e == "N"
                && adj[n].iter().any(|&ca| {
                    ca != c
                        && d.atoms[ca].e == "C"
                        && adj[ca].iter().any(|&c2| c2 != c && c2 != n && carbonyl(d, c2))
                });
            if carbonyl(d, c) && backbone_n {
                cut.push(bi);
                links.push((c, n))
            }
        }
    }
    let (parts, of) = pieces(d, &cut, &vec![false; d.atoms.len()]);
    let order = chain(
        parts.len(),
        &links.iter().map(|&(c, n)| (of[c], of[n])).collect::<Vec<_>>(),
    )?;
    Some(order.into_iter().map(|k| d.subset(&parts[k])).collect())
}
/// Nucleotides in 5′ → 3′ order, cut at the phosphates.
fn nucleic_residues(d: &Doc) -> Option<Vec<Doc>> {
    let adj = neighbors(d);
    let mut skip = vec![false; d.atoms.len()];
    let mut bridges = vec![];
    for p in (0..d.atoms.len()).filter(|&i| d.atoms[i].e == "P") {
        skip[p] = true;
        let mut ends = vec![];
        for &o in &adj[p] {
            if d.atoms[o].e != "O" {
                return None;
            }
            if adj[o].len() == 1 {
                skip[o] = true
            } else {
                ends.push(o)
            }
        }
        if ends.len() != 2 {
            return None;
        }
        bridges.push(ends)
    }
    let (parts, of) = pieces(d, &[], &skip);
    let v = d.valences();
    // The 5′ oxygen sits on a CH2 outside the sugar ring.
    let five_prime = |o: usize| {
        adj[o]
            .iter()
            .any(|&c| !skip[c] && d.atoms[c].e == "C" && d.hydrogens(c, v[c]) == 2)
    };
    let mut links = vec![];
    for ends in bridges {
        let (a, b) = (ends[0], ends[1]);
        match (five_prime(a), five_prime(b)) {
            (false, true) => links.push((of[a], of[b])),
            (true, false) => links.push((of[b], of[a])),
            _ => return None,
        }
    }
    let order = chain(parts.len(), &links)?;
    Some(order.into_iter().map(|k| d.subset(&parts[k])).collect())
}

struct Refs {
    mid: Vec<(char, Vec<u64>)>,
    end: Vec<(char, Vec<u64>)>,
    dna: Vec<(char, Vec<u64>)>,
    rna: Vec<(char, Vec<u64>)>,
}
fn refs() -> &'static Refs {
    static R: OnceLock<Refs> = OnceLock::new();
    R.get_or_init(|| {
        let build = |seq: &[char], kind| crate::sequence::structure(seq, kind).ok();
        let mut r = Refs {
            mid: vec![],
            end: vec![],
            dna: vec![],
            rna: vec![],
        };
        for &(c, ..) in &AMINO_ACIDS {
            if let Some(d) = build(&[c], Kind::Peptide) {
                r.end.push((c, invariant(&d)))
            }
            if let Some(parts) = build(&['G', c, 'G'], Kind::Peptide).and_then(|d| peptide_residues(&d)) {
                if parts.len() == 3 {
                    r.mid.push((c, invariant(&parts[1])))
                }
            }
        }
        for (kind, bases, out) in [
            (Kind::Dna, "ACGT", &mut r.dna),
            (Kind::Rna, "ACGU", &mut r.rna),
        ] {
            for c in bases.chars() {
                if let Some(d) = build(&[c], kind) {
                    out.push((c, invariant(&d)))
                }
            }
        }
        r
    })
}
/// The reference tables keyed by `skeleton` instead of `invariant`.
fn loose_refs() -> &'static Refs {
    static R: OnceLock<Refs> = OnceLock::new();
    R.get_or_init(|| {
        let strict = refs();
        let redo = |t: &[(char, Vec<u64>)], kind: Kind, mid: bool| -> Vec<(char, Vec<u64>)> {
            t.iter()
                .filter_map(|&(c, _)| {
                    let d = if mid {
                        crate::sequence::structure(&['G', c, 'G'], kind)
                            .ok()
                            .and_then(|d| peptide_residues(&d))
                            .filter(|p| p.len() == 3)?
                            .swap_remove(1)
                    } else {
                        crate::sequence::structure(&[c], kind).ok()?
                    };
                    Some((c, skeleton(&d)))
                })
                .collect()
        };
        Refs {
            mid: redo(&strict.mid, Kind::Peptide, true),
            end: redo(&strict.end, Kind::Peptide, false),
            dna: redo(&strict.dna, Kind::Dna, false),
            rna: redo(&strict.rna, Kind::Rna, false),
        }
    })
}
/// A residue by exact match, else by skeleton.
fn find_analog(strict: &[(char, Vec<u64>)], loose: &[(char, Vec<u64>)], d: &Doc) -> Option<char> {
    find(strict, d).or_else(|| {
        let sk = skeleton(d);
        loose.iter().find(|r| r.1 == sk).map(|r| r.0)
    })
}
/// The natural-analog sequence of one structure: unknown residues are `X`
/// or `N`; at least one residue must be recognised.
pub fn recognize_analog(d: &Doc) -> Option<(Vec<char>, Kind)> {
    if let Some(found) = recognize(d) {
        return Some(found);
    }
    let (r, l) = (refs(), loose_refs());
    let has_p = d.atoms.iter().any(|a| a.e == "P");
    if !has_p {
        if let Some(parts) = peptide_residues(d) {
            let last = parts.len() - 1;
            let seq: Vec<Option<char>> = parts
                .iter()
                .enumerate()
                .map(|(i, p)| {
                    let (s, lo) = if i == last { (&r.end, &l.end) } else { (&r.mid, &l.mid) };
                    // A terminal residue may also be an amide or ester: try the mid table.
                    find_analog(s, lo, p).or_else(|| (i == last).then(|| find_analog(&r.mid, &l.mid, p)).flatten())
                })
                .collect();
            if seq.iter().any(Option::is_some) {
                return Some((seq.into_iter().map(|c| c.unwrap_or('X')).collect(), Kind::Peptide));
            }
        }
    }
    let parts = nucleic_residues(d)?;
    let score = |s: &[(char, Vec<u64>)], lo: &[(char, Vec<u64>)]| -> Vec<Option<char>> {
        parts.iter().map(|p| find_analog(s, lo, p)).collect()
    };
    let (dna, rna) = (score(&r.dna, &l.dna), score(&r.rna, &l.rna));
    let count = |v: &[Option<char>]| v.iter().filter(|c| c.is_some()).count();
    let (seq, kind) = if count(&rna) > count(&dna) { (rna, Kind::Rna) } else { (dna, Kind::Dna) };
    (count(&seq) > 0).then(|| (seq.into_iter().map(|c| c.unwrap_or('N')).collect(), kind))
}

fn find(table: &[(char, Vec<u64>)], d: &Doc) -> Option<char> {
    let inv = invariant(d);
    table.iter().find(|r| r.1 == inv).map(|r| r.0)
}

/// The sequence of one connected structure, if it is a standard peptide,
/// DNA or RNA strand.
pub fn recognize(d: &Doc) -> Option<(Vec<char>, Kind)> {
    let r = refs();
    if d.atoms.iter().any(|a| a.e == "P") || !d.atoms.iter().any(|a| a.e == "N") {
        let parts = nucleic_residues(d)?;
        for (kind, table) in [(Kind::Dna, &r.dna), (Kind::Rna, &r.rna)] {
            if let Some(seq) = parts.iter().map(|p| find(table, p)).collect::<Option<Vec<_>>>() {
                return Some((seq, kind));
            }
        }
        return None;
    }
    let parts = peptide_residues(d)?;
    let last = parts.len() - 1;
    if let Some(seq) = parts
        .iter()
        .enumerate()
        .map(|(i, p)| find(if i == last { &r.end } else { &r.mid }, p))
        .collect::<Option<Vec<_>>>()
    {
        return Some((seq, Kind::Peptide));
    }
    // Single nucleosides contain N but no phosphate.
    let parts = nucleic_residues(d)?;
    for (kind, table) in [(Kind::Dna, &r.dna), (Kind::Rna, &r.rna)] {
        if let Some(seq) = parts.iter().map(|p| find(table, p)).collect::<Option<Vec<_>>>() {
            return Some((seq, kind));
        }
    }
    None
}

/// HELM notation of every structure in `d` (Copy As HELM, Ctrl+Alt+E).
/// Monomers are recognised with the HELM monomer library
/// (`crate::helm_read`, R12-H1); the standard-residue recogniser stays as
/// a fallback.
pub fn helm_text(d: &Doc) -> Result<String> {
    // The drawing every export expands (R19-P): a group that replaces a
    // drawn H terminus reads as on the drawing without that H, and a
    // residue left over full by its groups is refused with one message.
    let d = &*crate::residue_export::prepared(d)?;
    crate::helm_read::helm_of(d).or_else(|e| helm_with(d, recognize).map_err(|_| e))
}
/// Copy As HELM (Natural Analog): modified residues as their natural
/// analogs, unknown ones as X (peptide) or N (nucleotide).
pub fn helm_natural_analog(d: &Doc) -> Result<String> {
    // Library monomers (R12-H1) first: a modified residue the library knows
    // is written as its natural analog; otherwise the skeleton matcher.
    match crate::helm_read::natural_analog_read(d) {
        Ok((h, false)) => Ok(h),
        // An inline-SMILES residue (verify-16): the skeleton matcher first.
        Ok((h, true)) => helm_with(d, recognize_analog).or(Ok(h)),
        Err(_) => helm_with(d, recognize_analog),
    }
}
/// Puts Edit ▸ Copy As ▸ HELM (Natural Analog) after HELM (R4-8).
pub fn copy_as_extras(v: &mut [crate::menus::Item]) {
    use crate::{commands::Cmd, menus::Item};
    for item in v.iter_mut() {
        if let Item::Sub("Copy As", items, _) = item {
            if items.iter().any(|i| matches!(i, Item::Cmd(Cmd::CopyHelmNatural))) {
                continue;
            }
            let at = items
                .iter()
                .position(|i| matches!(i, Item::Cmd(Cmd::CopyHelm)))
                .map_or(items.len(), |k| k + 1);
            items.insert(at, Item::Cmd(Cmd::CopyHelmNatural))
        }
    }
}
/// A recogniser: the sequence and polymer kind of one structure.
type Recognizer = fn(&Doc) -> Option<(Vec<char>, Kind)>;
fn helm_with(d: &Doc, recognize: Recognizer) -> Result<String> {
    let groups = d.groups();
    if groups.is_empty() {
        return Err("Not a biopolymer".into());
    }
    let mut polymers = vec![];
    let (mut peptides, mut nucleic) = (0, 0);
    for g in groups {
        let (seq, kind) = recognize(&d.subset(&g)).ok_or("Not a biopolymer")?;
        let h = crate::sequence::helm(&seq, kind);
        let body = h.split('$').next().unwrap_or("");
        let (_, inner) = body.split_once('{').ok_or("Not a biopolymer")?;
        polymers.push(if kind == Kind::Peptide {
            peptides += 1;
            format!("PEPTIDE{peptides}{{{inner}")
        } else {
            nucleic += 1;
            format!("RNA{nucleic}{{{inner}")
        })
    }
    Ok(polymers.join("|") + "$$$$V2.0")
}

/// Sequences of a FASTA text (`>` and `;` lines are headers; `*` ends a record).
pub fn parse_fasta(text: &str, kind: Kind) -> Result<Vec<Vec<char>>> {
    let mut records: Vec<String> = vec![];
    let mut current = String::new();
    let mut header = false;
    for line in text.lines() {
        let l = line.trim();
        if l.starts_with('>') || l.starts_with(';') {
            if !current.is_empty() {
                records.push(std::mem::take(&mut current))
            }
            header = true;
            continue;
        }
        current.extend(l.chars().filter(|c| c.is_ascii_alphabetic()));
        if l.ends_with('*') && !current.is_empty() {
            records.push(std::mem::take(&mut current))
        }
    }
    if !current.is_empty() {
        records.push(current)
    }
    if records.is_empty() {
        return Err(if header {
            "The FASTA record has no sequence".into()
        } else {
            "Expected FASTA text".into()
        });
    }
    if records.len() > 50 {
        return Err("Paste at most 50 FASTA records".into());
    }
    records
        .iter()
        .map(|r| crate::sequence::parse(r, kind))
        .collect()
}
/// Full structures for FASTA text, side by side.
pub fn from_fasta(text: &str, kind: Kind) -> Result<Doc> {
    let mut out = Doc::default();
    for seq in parse_fasta(text, kind)? {
        let d = crate::sequence::structure(&seq, kind)?;
        append(&mut out, d);
    }
    Ok(out)
}
fn append(out: &mut Doc, mut d: Doc) {
    if !out.atoms.is_empty() {
        let shift = emath::vec2(out.bounds().1.x - d.bounds().0.x + 2. * crate::model::L, 0.);
        for a in &mut d.atoms {
            a.p += shift
        }
    }
    let k = out.atoms.len();
    out.atoms.extend(d.atoms);
    for b in d.bonds {
        out.bonds.push(crate::model::Bond(b.0 + k, b.1 + k, b.2))
    }
}
/// A peptide from biopolymer text such as `H-Ala-Gly-NH2` (one- or
/// three-letter codes; `-OH` or no suffix gives the free acid, `-NH2` the
/// C-terminal amide).
pub fn from_text(text: &str) -> Result<Doc> {
    let t = text.trim();
    let (body, amide) = match t.strip_suffix("-NH2").or_else(|| t.strip_suffix("-NH₂")) {
        Some(b) => (b, true),
        None => (t, false),
    };
    let seq = crate::sequence::parse(body, Kind::Peptide)?;
    let mut d = crate::sequence::structure(&seq, Kind::Peptide)?;
    if amide {
        // The terminal hydroxyl is the last atom the builder adds.
        let last = d.atoms.len() - 1;
        if d.atoms[last].e != "O" || d.bonds.iter().filter(|b| b.0 == last || b.1 == last).count() != 1 {
            return Err("Cannot form the C-terminal amide".into());
        }
        d.atoms[last].e = "N".into()
    }
    Ok(d)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn sequences_are_recognized() {
        for (seq, kind) in [
            ("ACG", Kind::Peptide),
            ("PLIKW", Kind::Peptide),
            ("G", Kind::Peptide),
            ("DENQRHYFMSTV", Kind::Peptide),
            ("ACGT", Kind::Dna),
            ("AUGC", Kind::Rna),
            ("C", Kind::Dna),
        ] {
            let chars: Vec<char> = seq.chars().collect();
            let d = crate::sequence::structure(&chars, kind).unwrap();
            assert_eq!(recognize(&d), Some((chars.clone(), kind)), "{seq}");
        }
        // Leucine and isoleucine differ only in topology.
        let d = crate::sequence::structure(&['L', 'I'], Kind::Peptide).unwrap();
        assert_eq!(recognize(&d).unwrap().0, ['L', 'I']);
        // A drawing parsed from SMILES (other atom order, other Kekulé form).
        let d = Doc::from_smiles(&crate::sequence::smiles(&['F', 'Y'], Kind::Peptide)).unwrap();
        assert_eq!(recognize(&d).unwrap().0, ['F', 'Y']);
        for s in ["c1ccccc1", "CCO", "NCC(=O)NC"] {
            assert!(recognize(&Doc::from_smiles(s).unwrap()).is_none(), "{s}");
        }
    }

    #[test]
    fn helm_for_whole_drawings() {
        let d = crate::sequence::structure(&['A', 'C', 'G'], Kind::Peptide).unwrap();
        assert_eq!(helm_text(&d).unwrap(), "PEPTIDE1{A.C.G}$$$$V2.0");
        let mut two = d.clone();
        append(&mut two, crate::sequence::structure(&['A', 'T'], Kind::Dna).unwrap());
        assert_eq!(
            helm_text(&two).unwrap(),
            "PEPTIDE1{A.C.G}|RNA1{[dR](A)P.[dR](T)}$$$$V2.0"
        );
        assert_eq!(
            helm_text(&Doc::from_smiles("CCO").unwrap()).unwrap_err(),
            "Not a biopolymer"
        );
    }

    #[test]
    fn natural_analog_writes_unknown_residues_as_x_or_n() {
        // A-G-A with the middle glycine N-methylated: no library monomer, so
        // plain HELM writes it as an inline-SMILES residue, as ChemDraw does
        // (verify-16; it refused it before), and the natural analog writes X.
        let d = Doc::from_smiles("CC(N)C(=O)N(C)CC(=O)NC(C)C(=O)O").unwrap();
        let h = helm_text(&d).unwrap();
        assert!(h.starts_with("PEPTIDE1{A.[") && h.contains("[*:1]") && h.contains("[*:2]") && h.ends_with("].A}$$$$V2.0"), "{h}");
        assert_eq!(helm_natural_analog(&d).unwrap(), "PEPTIDE1{A.X.A}$$$$V2.0");
        // Charged lysine matches by skeleton.
        let d = Doc::from_smiles("[NH3+]CCCCC(N)C(=O)NCC(=O)O").unwrap();
        assert_eq!(helm_natural_analog(&d).unwrap(), "PEPTIDE1{K.G}$$$$V2.0");
        // Standard sequences give the same text as plain HELM.
        let d = crate::sequence::structure(&['A', 'C', 'G'], Kind::Peptide).unwrap();
        assert_eq!(helm_natural_analog(&d).unwrap(), helm_text(&d).unwrap());
        // A DNA strand with an unknown base becomes N.
        let mut d = crate::sequence::structure(&['A', 'T'], Kind::Dna).unwrap();
        // Thymine's methyl is the only carbon with a single bond.
        let methyl = (0..d.atoms.len())
            .find(|&i| d.atoms[i].e == "C" && d.bonds.iter().filter(|b| b.0 == i || b.1 == i).count() == 1)
            .unwrap();
        d.atoms[methyl].e = "Cl".into();
        assert_eq!(helm_natural_analog(&d).unwrap(), "RNA1{[dR](A)P.[dR](N)}$$$$V2.0");
        assert_eq!(helm_natural_analog(&Doc::from_smiles("CCO").unwrap()).unwrap_err(), "Not a biopolymer");
    }

    #[test]
    fn fasta_and_peptide_text() {
        let recs = parse_fasta(">x\nACGT", Kind::Dna).unwrap();
        assert_eq!(recs, [vec!['A', 'C', 'G', 'T']]);
        let recs = parse_fasta(">a\nAC\nG*\n>b desc\nMK\n", Kind::Peptide).unwrap();
        assert_eq!(recs.len(), 2);
        assert!(parse_fasta(">x\nACGU", Kind::Dna).is_err());
        assert!(parse_fasta(">only header", Kind::Dna).is_err());
        let d = from_text("H-Ala-Gly-NH2").unwrap();
        assert_eq!(d.summary().0, "C5H11N3O2");
        let d = from_text("H-Ala-Gly-OH").unwrap();
        assert_eq!(d.summary().0, "C5H10N2O3");
        assert_eq!(recognize(&d).unwrap().0, ['A', 'G']);
    }
}
