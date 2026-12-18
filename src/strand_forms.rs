//! R13-0: the residue forms of a DNA or RNA strand drawn as labels.
//!
//! A strand of residue labels is one molecule only when every nucleotide
//! after the first carries the phosphate that joins it to the one before:
//! `dA` (5'-HO…3'-O) then `DNAC`, `DNAG` … (5'-phosphate…3'-O), the
//! convention Contract Residues already reads strands with (R13-5).
//! Typing `ACG` with the DNA set used to join three nucleosides `dA-dC-dG`
//! directly, an O–O bond between each pair and no phosphate at all.
//! [`normalize`] is run after every strand edit (build, insert, delete,
//! replace), so the labels always draw the strand the user typed.
use crate::biopoly::{point_cap, Chain};
use crate::model::Doc;
use crate::monomers::PolymerType;

/// The nucleoside and 5'-phosphate label prefixes of the plain DNA and RNA
/// residues of Bondpaper's nickname table (and, R14-5, of 2'-O-methyl RNA,
/// the sugar the Monomers window can make the default).
const PAIRS: [(&str, &str); 3] = [("d", "DNA"), ("r", "RNA"), ("m", "OMeRNA")];

fn known(label: &str) -> bool {
    crate::nicknames::nickname(label).is_some()
}

/// `dA` → `DNAA`, `rU` → `RNAU`: the same nucleotide carrying its
/// 5'-phosphate. `None` for anything else (already a phosphate form, a
/// modified nucleotide without a phosphate twin, a peptide residue).
pub fn phosphate_form(label: &str) -> Option<String> {
    PAIRS
        .iter()
        .find_map(|(nuc, pho)| {
            let base = label.strip_prefix(nuc)?;
            (base.len() == 1 && base.chars().all(|c| "ACGTU".contains(c)))
                .then(|| format!("{pho}{base}"))
                .filter(|p| known(label) && known(p))
        })
        // R15-3: a nucleoside made from library parts (`LR(A)` → `P-LR(A)`).
        .or_else(|| crate::nucleotide_parts::phosphate_form(label))
}

/// The inverse of [`phosphate_form`]: `DNAC` → `dC`; for a residue made
/// from library parts any 5'-phosphate (`sP-LR(A)` → `LR(A)`, R15-3).
pub fn nucleoside_form(label: &str) -> Option<String> {
    PAIRS
        .iter()
        .find_map(|(nuc, pho)| {
            let base = label.strip_prefix(pho)?;
            let n = format!("{nuc}{base}");
            (phosphate_form(&n).as_deref() == Some(label)).then_some(n)
        })
        // Review-15: a 5'-phosphorothioate of the table (`sDNAC` → `dC`), so
        // a strand whose first residue was deleted starts with its 5'-OH.
        .or_else(|| {
            let rest = label.strip_prefix('s')?;
            let n = PAIRS.iter().find_map(|(nuc, pho)| {
                let base = rest.strip_prefix(pho)?;
                let n = format!("{nuc}{base}");
                (phosphate_form(&n).as_deref() == Some(rest)).then_some(n)
            })?;
            known(label).then_some(n)
        })
        .or_else(|| crate::nucleotide_parts::nucleoside_form(label))
}

fn plain(label: &str) -> bool {
    phosphate_form(label).is_some() || nucleoside_form(label).is_some()
}

/// Gives every residue of a nucleotide `chain` the form that makes the
/// strand one molecule: the phosphate form after the first residue (and
/// all around a ring); a first residue capped with H keeps its 5'-OH as the
/// nucleoside. The terminal groups of plain residues get the cap of their
/// own attachment point (H on a 5'- or 3'-oxygen, OH on a 5'-phosphate), so
/// prepending to a strand never leaves an O–OH or P–H end. Peptide chains
/// and residues outside the plain DNA/RNA set are left alone.
pub fn normalize(d: &mut Doc, chain: &Chain) {
    if chain.kind != PolymerType::Rna || chain.residues.iter().any(|&r| r >= d.atoms.len()) {
        return;
    }
    for (k, &r) in chain.residues.iter().enumerate() {
        let label = d.atoms[r].e.clone();
        let want = if k > 0 || chain.cyclic {
            phosphate_form(&label)
        } else if chain.n_term.is_some_and(|t| d.atoms.get(t).is_some_and(|a| a.e == "H")) {
            nucleoside_form(&label)
        } else {
            None
        };
        if let Some(w) = want {
            d.set_label(r, &w)
        }
    }
    if chain.cyclic {
        return;
    }
    let ends = [(chain.n_term, chain.residues.first(), 1), (chain.c_term, chain.residues.last(), 2)];
    for (t, r, point) in ends {
        let (Some(t), Some(&r)) = (t, r) else { continue };
        if t >= d.atoms.len() || !plain(&d.atoms[r].e) {
            continue;
        }
        let cap = point_cap(&d.atoms[r].e, point);
        if d.atoms[t].e != cap {
            // Written as `Doc::add` writes a terminus: the label "OH" itself
            // (a typed label would be simplified to an O atom).
            let a = &mut d.atoms[t];
            a.e = cap.into();
            a.fixed_h = None;
            a.q = 0;
            a.isotope = 0;
        }
    }
}

/// The direction of an open strand whose two ends say nothing by their
/// terminal groups (5'-OH and 3'-OH are both H): the end that is a plain
/// nucleoside (`dA`) is 5' when the other end carries its phosphate
/// (`DNAC`). `Some(true)` when `res` runs 3' to 5' and must be reversed,
/// `None` when the forms do not tell.
pub fn reversed(d: &Doc, res: &[usize]) -> Option<bool> {
    let (&a, &b) = (res.first()?, res.last()?);
    if a == b {
        return None;
    }
    let (la, lb) = (&d.atoms.get(a)?.e, &d.atoms.get(b)?.e);
    let nuc = |l: &str| phosphate_form(l).is_some();
    let pho = |l: &str| nucleoside_form(l).is_some();
    if nuc(la) && pho(lb) {
        Some(false)
    } else if pho(la) && nuc(lb) {
        Some(true)
    } else {
        None
    }
}

/// The direction of an open strand `res` with these end caps (`Some(true)`
/// for an H terminus, `Some(false)` for another one): first by the residue
/// forms ([`reversed`]), then by the cap, since only a 5'-phosphate is
/// capped with OH (only for the plain residues, whose caps are known).
/// `Some(true)` when `res` must be reversed.
pub fn direction(d: &Doc, res: &[usize], head: Option<bool>, tail: Option<bool>) -> Option<bool> {
    let ends_plain = [res.first(), res.last()].iter().all(|r| r.and_then(|&r| d.atoms.get(r)).is_some_and(|a| plain(&a.e)));
    if !ends_plain {
        return None;
    }
    reversed(d, res).or(match (head, tail) {
        (Some(false), Some(true)) => Some(false),
        (Some(true), Some(false)) => Some(true),
        _ => None,
    })
}
