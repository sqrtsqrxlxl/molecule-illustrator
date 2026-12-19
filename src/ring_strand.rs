//! R18-2: cyclic DNA and RNA strands as residues.
//!
//! A cyclic strand is written in HELM with its last phosphate closing the
//! ring onto the first sugar (`RNA1{R(A)P.R(C)P}$RNA1,RNA1,1:R1-6:R2$$$V2.0`).
//! Bondpaper's strand residues carry the phosphate on their 5' side
//! (`crate::biopoly`'s `nucleotide_labels`), so the trailing phosphate is
//! the first residue's 5'-phosphate and the ring closes from the last
//! residue's 3' end (R2) onto it (R1), as a peptide ring does.
//! `crate::biopoly::contracted` asks [`labels`] before its plain reading and
//! treats [`is_closure`] as the ring; `crate::monomer_write` writes the
//! closure as a `Cyclic` bond.
use crate::helm::{Connection, Helm, Polymer};
use crate::monomers::PolymerType;

/// The positions of polymer `p`, written out (`None` when it cannot be).
fn flat(p: &Polymer) -> Option<Vec<(String, bool)>> {
    Some(p.expanded(crate::helm_build::MAX_MONOMERS).ok()?.into_iter().map(|e| (e.id, e.branch)).collect())
}

fn is_phosphate(id: &str) -> bool {
    let lib = crate::monomers::global();
    lib.find(PolymerType::Rna, id).and_then(crate::monomer_window::part_of) == Some(crate::monomer_window::Part::Phosphate)
}

/// True when `c` closes strand polymer `p` head to tail through a trailing
/// phosphate: the first monomer's R1 to the last monomer's R2, the last
/// monomer a phosphate (not a branch).
pub fn is_closure(p: &Polymer, c: &Connection) -> bool {
    if p.kind != PolymerType::Rna || c.from != p.id || c.to != p.id {
        return false;
    }
    let Some(f) = flat(p) else { return false };
    let n = f.len();
    let Some((last, branch)) = f.last() else { return false };
    if n < 4 || *branch || !is_phosphate(last) {
        return false;
    }
    let n = n.to_string();
    let ends = [(c.from_pos.as_str(), c.from_r.as_str()), (c.to_pos.as_str(), c.to_r.as_str())];
    ends == [("1", "R1"), (n.as_str(), "R2")] || ends == [(n.as_str(), "R2"), ("1", "R1")]
}

/// The closure of polymer `p` among the connections of `h`, if any.
pub fn closure_of<'a>(h: &'a Helm, p: &Polymer) -> Option<&'a Connection> {
    h.connections.iter().find(|c| is_closure(p, c))
}

/// Residue labels and the residue of each HELM position (as
/// `crate::biopoly::polymer_labels` gives them) of a strand that [`is_closure`]
/// closes: the trailing phosphate read as the first residue's 5'-phosphate.
/// `None` for any other polymer.
pub fn labels(h: &Helm, p: &Polymer) -> Option<crate::files::Result<(Vec<String>, Vec<usize>)>> {
    closure_of(h, p)?;
    let f = flat(p)?;
    let n = f.len();
    let mut rotated = vec![f[n - 1].clone()];
    rotated.extend(f[..n - 1].iter().cloned());
    Some(crate::biopoly::nucleotide_labels(&rotated).map(|(labels, spot)| {
        // Position i (0-based) of the HELM is position i + 1 of the rotated
        // strand; the trailing phosphate is its position 0.
        let mut out: Vec<usize> = spot[1..].to_vec();
        out.push(spot[0]);
        (labels, out)
    }))
}
