//! R19-P: the export expansion of residue labels (Copy As SMILES, MOL
//! V2000/V3000, InChI, CML, the inner fragments of label nodes in CDXML and
//! CDX, the 3D preview) is the molecule Expand Residues and Copy As HELM
//! give.
//!
//! - Configuration: [`configured`] is `labels::expand_all` (same atoms in the
//!   same order, the drawing's own atoms first) with each library residue
//!   given its monomer's configuration by `residue_expand::configure`, the
//!   function Expand Residues runs after its label-by-label expansion. A
//!   typed A-dK-F used to export three undefined centres. Drawn atoms keep
//!   their own wedges, as in the drawing.
//! - Over-full nitrogens: a group drawn on a residue's nitrogen that has no
//!   hydrogen left for it (N-terminal Pro, or two groups on Ile's nitrogen,
//!   with the H terminus drawn) replaces that drawn H terminus, as Copy As
//!   HELM already read it (Boc drawn on H-Pro is Boc-Pro): the drawing is
//!   read as if that H were not drawn, by every export, Copy As HELM,
//!   Expand Residues and Analysis alike. With no drawn H to replace (a group
//!   on a Pro inside a chain, three groups on one nitrogen, a group on a
//!   nucleotide whose phosphate is full) the drawing is no molecule:
//!   [`prepared`] refuses it with one message, and no export, Expand
//!   Residues or Copy As HELM writes the over-full atom.
use crate::files::Result;
use crate::model::Doc;
use std::borrow::Cow;

/// `labels::expand_all` with the residues' configuration (same atom order
/// and origin map).
pub fn configured(doc: &Doc) -> Option<(Doc, Vec<usize>)> {
    let (mut d, origin) = crate::labels::expand_all(doc)?;
    let residues: Vec<usize> = (0..doc.atoms.len()).filter(|&i| crate::labels::is_label(doc, i) && crate::biopoly::is_residue(doc, i)).collect();
    if !residues.is_empty() {
        crate::residue_expand::configure(&mut d, doc, &origin, &residues);
        let new: Vec<bool> = (0..d.atoms.len()).map(|i| i >= doc.atoms.len()).collect();
        tidy_small_rings(&mut d, &new);
    }
    Some((d, origin))
}

/// Cleans up each molecule of `d` with a ring of at most seven atoms that
/// has a stretched bond (more than 1.6 times the median bond). Expanding a
/// two-residue ring (cyclo(Gly-D-Ala), a diketopiperazine) drew the ring
/// as a zig-zag closed by one long bond; ChemDraw's engine reads such a
/// six-membered ring as a perspective drawing and gave the wedged Ala the
/// other configuration (verify-19, ChemScript: L instead of D). Clean Up
/// keeps every configuration (`layout`), and atom indices do not change.
/// Only rings with an atom marked in `new` (made by the expansion) count,
/// so a ring the user drew in perspective is left alone.
pub fn tidy_small_rings(d: &mut Doc, new: &[bool]) {
    let n = d.atoms.len();
    let len = |d: &Doc, a: usize, b: usize| (d.atoms[a].p - d.atoms[b].p).length();
    let mut lens: Vec<f32> = d.bonds.iter().filter(|b| b.0 < n && b.1 < n && b.0 != b.1).map(|b| len(d, b.0, b.1)).collect();
    if lens.is_empty() {
        return;
    }
    lens.sort_by(|a, b| a.total_cmp(b));
    let median = lens[lens.len() / 2];
    let mut adj = vec![vec![]; n];
    for b in &d.bonds {
        if b.0 < n && b.1 < n && b.0 != b.1 {
            adj[b.0].push(b.1);
            adj[b.1].push(b.0);
        }
    }
    // Shortest path from a to b without the bond a-b, at most `max` bonds.
    let ring = |a: usize, b: usize, max: usize| -> Option<Vec<usize>> {
        let mut prev = vec![usize::MAX; n];
        let mut dist = vec![usize::MAX; n];
        dist[a] = 0;
        let mut q = std::collections::VecDeque::from([a]);
        while let Some(x) = q.pop_front() {
            if dist[x] >= max {
                continue;
            }
            for &y in &adj[x] {
                if (x == a && y == b) || dist[y] != usize::MAX {
                    continue;
                }
                dist[y] = dist[x] + 1;
                prev[y] = x;
                if y == b {
                    let mut path = vec![b];
                    while *path.last().unwrap() != a {
                        path.push(prev[*path.last().unwrap()]);
                    }
                    return Some(path);
                }
                q.push_back(y);
            }
        }
        None
    };
    let mut todo: Vec<usize> = vec![];
    for b in &d.bonds {
        if b.0 < n && b.1 < n && b.0 != b.1 && len(d, b.0, b.1) > 1.6 * median {
            if let Some(path) = ring(b.0, b.1, 6).filter(|p| p.iter().any(|&x| new.get(x) == Some(&true))) {
                todo.extend(path);
            }
        }
    }
    if todo.is_empty() {
        return;
    }
    // The whole molecule of each such ring, so Clean Up lays it out anew.
    let mut seen = vec![false; n];
    let mut stack = todo;
    let mut part = vec![];
    while let Some(x) = stack.pop() {
        if std::mem::replace(&mut seen[x], true) {
            continue;
        }
        part.push(x);
        stack.extend(adj[x].iter().copied().filter(|&y| !seen[y]));
    }
    let _ = d.cleanup(&part);
}

/// The drawing every export expands: `doc`, or `doc` without the drawn H
/// termini that groups on the same nitrogen replace. An error when a
/// residue's atom would still have more bonds than it can take.
pub fn prepared(doc: &Doc) -> Result<Cow<'_, Doc>> {
    let gone = replaced_termini(doc, None)?;
    if gone.is_empty() {
        return Ok(Cow::Borrowed(doc));
    }
    let mut d = doc.clone();
    d.remove(gone);
    if !replaced_termini(&d, None)?.is_empty() {
        return Err(overfull_message(doc, None));
    }
    Ok(Cow::Owned(d))
}

/// Expand Residues' part of [`prepared`]: removes from `d` the drawn H
/// termini that groups on the residues of `chain` replace, and returns the
/// chain with its residues renumbered (`None` when nothing was removed).
pub fn prepare_chain(d: &mut Doc, chain: &crate::biopoly::Chain) -> Result<Option<crate::biopoly::Chain>> {
    let gone = replaced_termini(d, Some(&chain.residues))?;
    if gone.is_empty() {
        return Ok(None);
    }
    let first = chain.residues[0];
    let at = first - gone.iter().filter(|&&g| g < first).count();
    d.remove(gone);
    let c = crate::biopoly::chains(d).into_iter().find(|c| c.residues.contains(&at)).ok_or_else(|| overfull_message(d, None))?;
    if !replaced_termini(d, Some(&c.residues))?.is_empty() {
        return Err(overfull_message(d, None));
    }
    Ok(Some(c))
}

/// `labels::expanded`: the prepared drawing (or the drawing itself when it
/// is refused) expanded with its residues' configuration.
pub fn expanded(doc: &Doc) -> Doc {
    let p = prepared(doc).unwrap_or(Cow::Borrowed(doc));
    match configured(&p) {
        Some((d, _)) => d,
        None => p.into_owned(),
    }
}

/// Most bonds a neutral atom of a residue's expansion can take.
fn max_bonds(e: &str) -> Option<i32> {
    match e {
        "C" => Some(4),
        "N" => Some(3),
        "O" => Some(2),
        // A group drawn on a nucleotide's phosphate goes on its P.
        "P" => Some(5),
        _ => None,
    }
}

fn degree(d: &Doc, i: usize) -> usize {
    d.bonds.iter().filter(|b| b.0 == i || b.1 == i).count()
}

/// The drawn H atoms (atoms of `doc`) that groups replace, or the error
/// for a residue atom left over-full with no drawn H to replace; only the
/// residues `only` when given.
pub fn replaced_termini(doc: &Doc, only: Option<&[usize]>) -> Result<Vec<usize>> {
    // Cheap test first: only a residue with three or more bonds can end up
    // with too many.
    let n = doc.atoms.len();
    if !(0..n).any(|i| degree(doc, i) >= 3 && crate::biopoly::is_residue(doc, i)) {
        return Ok(vec![]);
    }
    let Some((e, origin)) = crate::labels::expand_all(doc) else { return Ok(vec![]) };
    let v = e.valences();
    let mut gone = vec![];
    for (x, (a, &vx)) in e.atoms.iter().zip(&v).enumerate() {
        let i = origin.get(x).copied().unwrap_or(usize::MAX);
        if i >= n || only.is_some_and(|o| !o.contains(&i)) || !crate::labels::is_label(doc, i) || !crate::biopoly::is_residue(doc, i) {
            continue;
        }
        let Some(max) = max_bonds(&a.e).filter(|_| a.q == 0) else { continue };
        let over = vx - max;
        if over <= 0 {
            continue;
        }
        // Drawn H atoms bonded to this residue alone that the expansion put
        // on this atom: the H terminus.
        let hs: Vec<usize> = e
            .bonds
            .iter()
            .filter(|b| b.0 == x || b.1 == x)
            .map(|b| b.0 + b.1 - x)
            .filter(|&h| h < n && h != i && doc.atoms[h].e == "H" && doc.atoms[h].q == 0 && degree(doc, h) == 1)
            .collect();
        if hs.len() < over as usize {
            return Err(overfull_message(doc, Some((i, &a.e, vx))));
        }
        gone.extend(hs.into_iter().take(over as usize));
    }
    gone.sort_unstable();
    gone.dedup();
    Ok(gone)
}

fn overfull_message(doc: &Doc, at: Option<(usize, &str, i32)>) -> String {
    let name = |e: &str| match e {
        "N" => "nitrogen",
        "O" => "oxygen",
        "P" => "phosphorus",
        _ => "carbon",
    };
    match at {
        Some((i, e, v)) => format!(
            "{} cannot take every group drawn on it: its {} would have {v} bonds. Remove a group (or draw it on the side chain as atoms)",
            doc.atoms[i].e,
            name(e)
        ),
        None => "A residue cannot take every group drawn on it: one of its atoms would have too many bonds".into(),
    }
}
