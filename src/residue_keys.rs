//! Residue hotkeys (R6-5): the `AA1`, `DNA` and `RNA` object types of a
//! hotkeys.xml file.
//!
//! Each entry sets the one-letter residue of the residue under the hotspot:
//! over an amino-acid label (Ala, Gly …) an `AA1` key with value `G` makes
//! it Gly; over a nucleotide label (dA, DNAA, rU, RNAG …) a `DNA` or `RNA`
//! key swaps the base and keeps the residue form. Keys without a residue
//! entry, and atoms that are not residues of that kind, use the Atom table.
//! The shipped reference file has no entries for these types, so the
//! built-in tables are empty too.
use std::collections::BTreeMap;

#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord)]
pub enum Polymer {
    Aa1,
    Dna,
    Rna,
}
impl Polymer {
    pub fn from_type(s: &str) -> Option<Self> {
        match s.trim().to_ascii_uppercase().as_str() {
            "AA1" => Some(Polymer::Aa1),
            "DNA" => Some(Polymer::Dna),
            "RNA" => Some(Polymer::Rna),
            _ => None,
        }
    }
    pub fn name(self) -> &'static str {
        match self {
            Polymer::Aa1 => "AA1",
            Polymer::Dna => "DNA",
            Polymer::Rna => "RNA",
        }
    }
    /// One-letter codes this type accepts.
    fn letters(self) -> &'static str {
        match self {
            Polymer::Aa1 => "ACDEFGHIKLMNOPQRSTUVWY",
            Polymer::Dna => "ACGTU",
            Polymer::Rna => "ACGTU",
        }
    }
    /// Residue label forms: prefix before the base letter.
    fn prefixes(self) -> &'static [&'static str] {
        match self {
            Polymer::Aa1 => &[],
            Polymer::Dna => &["d", "DNA", "sDNA"],
            Polymer::Rna => &["r", "m", "RNA", "sRNA", "OMeRNA", "sOMeRNA"],
        }
    }
}

/// Residue key tables by polymer type: key → one-letter code.
#[derive(Clone, Debug, Default, PartialEq)]
pub struct Tables(pub BTreeMap<Polymer, Vec<(char, char)>>);
impl Tables {
    pub fn get(&self, p: Polymer, key: char) -> Option<char> {
        self.0.get(&p)?.iter().find(|e| e.0 == key).map(|e| e.1)
    }
    /// Entries of one hotkeys.xml `<Object>` of type `p`; problems go to
    /// `warnings`. A later entry for the same key replaces the earlier one.
    pub fn read(&mut self, p: Polymer, obj: roxmltree::Node, warnings: &mut Vec<String>) {
        let list = self.0.entry(p).or_default();
        list.clear();
        for hk in obj.descendants().filter(|n| n.has_tag_name("Hotkey")) {
            let key = hk.attribute("key").unwrap_or("");
            let command = hk.attribute("command").unwrap_or("").trim().to_ascii_uppercase();
            let value = hk.attribute("value").unwrap_or("").trim();
            let mut chars = key.chars();
            let (Some(c), None) = (chars.next(), chars.next()) else {
                warnings.push(format!("key \"{key}\" is reserved or not a single character"));
                continue;
            };
            if c.is_control() {
                warnings.push("control characters cannot be hotkeys".into());
                continue;
            }
            if command != p.name() && command != "LABELTEXT" {
                warnings.push(format!("{key}: command {command} is not supported for {}", p.name()));
                continue;
            }
            let mut v = value.chars();
            let letter = match (v.next(), v.next()) {
                (Some(l), None) if p.letters().contains(l.to_ascii_uppercase()) => l.to_ascii_uppercase(),
                _ => {
                    warnings.push(format!("{key}: {} value \"{value}\" is not a one-letter residue", p.name()));
                    continue;
                }
            };
            match list.iter_mut().find(|e| e.0 == c) {
                Some(e) => e.1 = letter,
                None => list.push((c, letter)),
            }
        }
    }
}

/// The polymer type of a residue label, if it is one.
pub fn kind_of(label: &str) -> Option<Polymer> {
    if crate::sequence::AMINO_ACIDS.iter().any(|a| a.1 == label) || matches!(label, "Sec" | "Pyl") {
        return Some(Polymer::Aa1);
    }
    [Polymer::Dna, Polymer::Rna].into_iter().find(|&p| split(p, label).is_some()).or_else(|| {
        // R15-3: a nucleotide made from library parts; DNA on deoxyribose.
        crate::nucleotide_parts::is_generated(label).then(|| if crate::nucleotide_parts::is_dna(label) { Polymer::Dna } else { Polymer::Rna })
    })
}
fn split(p: Polymer, label: &str) -> Option<&'static str> {
    let mut best = None;
    for &prefix in p.prefixes() {
        if let Some(rest) = label.strip_prefix(prefix) {
            let mut c = rest.chars();
            if let (Some(l), None) = (c.next(), c.next()) {
                if "ACGTU".contains(l) && crate::nicknames::builtin(label).is_some() {
                    // The longest prefix wins ("sDNA" before "d").
                    if best.is_none_or(|b: &str| b.len() < prefix.len()) {
                        best = Some(prefix)
                    }
                }
            }
        }
    }
    best
}
/// The label residue `label` becomes with one-letter code `letter`, or
/// `None` when that residue does not exist in the same form.
pub fn relabel(label: &str, p: Polymer, letter: char) -> Option<String> {
    let out = match p {
        Polymer::Aa1 => {
            kind_of(label).filter(|&k| k == Polymer::Aa1)?;
            match letter {
                'U' => "Sec".to_string(),
                'O' => "Pyl".to_string(),
                l => crate::sequence::three_letter(l)?.to_string(),
            }
        }
        Polymer::Dna | Polymer::Rna => match split(p, label) {
            Some(prefix) => format!("{prefix}{letter}"),
            // R15-3: the same sugar and phosphate with the new base.
            None if kind_of(label) == Some(p) => return crate::nucleotide_parts::with_base(label, &letter.to_string()),
            None => return None,
        },
    };
    crate::nicknames::builtin(&out).is_some().then_some(out)
}

/// True when `key` has an entry for the residue kind of `label`.
pub fn handles(t: &Tables, label: &str, key: char) -> bool {
    kind_of(label).is_some_and(|p| t.get(p, key).is_some())
}
/// The new label for residue `label` when `key` is pressed over it.
pub fn key_label(t: &Tables, label: &str, key: char) -> Option<String> {
    let p = kind_of(label)?;
    relabel(label, p, t.get(p, key)?).filter(|l| l != label)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn residue_labels() {
        assert_eq!(kind_of("Ala"), Some(Polymer::Aa1));
        assert_eq!(kind_of("dA"), Some(Polymer::Dna));
        assert_eq!(kind_of("sDNAG"), Some(Polymer::Dna));
        assert_eq!(kind_of("rU"), Some(Polymer::Rna));
        assert_eq!(kind_of("C"), None);
        assert_eq!(kind_of("Boc"), None);
        assert_eq!(relabel("Ala", Polymer::Aa1, 'G').as_deref(), Some("Gly"));
        assert_eq!(relabel("dA", Polymer::Dna, 'T').as_deref(), Some("dT"));
        assert_eq!(relabel("DNAA", Polymer::Dna, 'G').as_deref(), Some("DNAG"));
        assert_eq!(relabel("RNAA", Polymer::Rna, 'U').as_deref(), Some("RNAU"));
        // No DNAU residue: nothing changes.
        assert_eq!(relabel("DNAA", Polymer::Dna, 'U'), None);
        // A DNA key does not touch an RNA residue.
        assert_eq!(relabel("rA", Polymer::Dna, 'G'), None);
        assert_eq!(relabel("Ala", Polymer::Dna, 'G'), None);
    }
}
