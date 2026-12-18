//! R14-5: BLOB monomers.
//!
//! A BLOB is a monomer without a structure: a bead, a resin, an antibody, a
//! surface. HELM writes it as its own polymer (`BLOB1{Bead}`) joined to a
//! residue by a connection whose BLOB side has no position or attachment
//! point (`PEPTIDE1,BLOB1,3:R2-?:?`).
//!
//! In a drawing a BLOB is one atom whose label is the BLOB's symbol, with
//! Interpret Chemically off (so it adds nothing to the formula, and a
//! program that does not know BLOBs still shows the text) and the
//! `AtomExtra::blob` flag; it is drawn as a labelled box. The Monomer tool
//! places one at the end of the chain at the insertion point (in place of
//! the C- or 3'-terminus label), on a free side chain, or on its own.
//!
//! Exchange: `.bond` keeps the flag; CDXML and CDX write the node in
//! ChemDraw 23's own form since R15-2 (fixture 43: a monomer node of
//! connection type `Residue` with the BLOB's object tags,
//! `crate::monomer_form::blob_node`). The private `BondpaperBlob="yes"`
//! that R14-5 wrote is still read, and a plain-text label whose text is a
//! BLOB of the monomer library is read as a BLOB too.
use crate::biopoly::{self, Chain};
use crate::files::Result;
use crate::helm::{Connection, Helm, Polymer};
use crate::model::{Bond, Doc};
use crate::monomers::PolymerType;
use eframe::egui::{vec2, Vec2 as V};

/// True when atom `i` is a BLOB.
pub fn is_blob(d: &Doc, i: usize) -> bool {
    d.atoms.get(i).is_some_and(|a| a.extra.blob)
}

/// Every BLOB atom of `d`.
pub fn blobs(d: &Doc) -> Vec<usize> {
    (0..d.atoms.len()).filter(|&i| is_blob(d, i)).collect()
}

/// True when `symbol` can be a BLOB label: short, one line, not empty.
pub fn valid_symbol(symbol: &str) -> bool {
    let s = symbol.trim();
    !s.is_empty() && s.chars().count() <= 40 && !s.chars().any(|c| c.is_control() || "{}|$\"".contains(c))
}

/// Adds a BLOB atom labelled `symbol` at `p` and returns its index.
pub fn add(d: &mut Doc, p: V, symbol: &str) -> usize {
    let i = d.add(p, "C");
    let a = &mut d.atoms[i];
    a.e = symbol.trim().into();
    a.label_fmt.plain = true;
    a.extra.blob = true;
    i
}

fn neighbors(d: &Doc, i: usize) -> Vec<usize> {
    d.bonds.iter().filter(|b| b.0 == i || b.1 == i).map(|b| b.0 + b.1 - i).collect()
}

/// The attachment point a BLOB bonded to residue `r` of `chain` uses: the
/// chain's free C/3' end (R2), its free N/5' end (R1), or a peptide side
/// chain (R3).
fn point_of(d: &Doc, chain: &Chain, r: usize) -> Option<u8> {
    let k = chain.index_of(r)?;
    if !chain.cyclic && k + 1 == chain.len() && chain.c_term.is_none() {
        return Some(2);
    }
    if !chain.cyclic && k == 0 && chain.n_term.is_none() {
        return Some(1);
    }
    (chain.kind == PolymerType::Peptide && biopoly::site(&d.atoms[r].e, 3).is_some()).then_some(3)
}

/// Places BLOB `symbol` for the Monomer tool: at the end of the chain whose
/// last residue is `cursor` (the C- or 3'-terminus label makes way), on a
/// free side chain of `cursor`, or alone at `q` when there is no insertion
/// point. Returns the new atom.
pub fn place(d: &mut Doc, cursor: Option<usize>, q: V, symbol: &str) -> Result<usize> {
    if !valid_symbol(symbol) {
        return Err("Choose a BLOB in the Monomers window".into());
    }
    let Some(r) = cursor.filter(|&r| biopoly::is_residue(d, r)) else {
        return Ok(add(d, q, symbol));
    };
    let chain = biopoly::chain_at(d, r).ok_or("Not a residue of a sequence")?;
    if neighbors(d, r).iter().any(|&j| is_blob(d, j)) {
        return Err(format!("{} already carries a BLOB", d.atoms[r].e));
    }
    let step = biopoly::step(d);
    let k = chain.index_of(r).unwrap_or(0);
    let last = !chain.cyclic && k + 1 == chain.len();
    if last {
        // The C (3') end: the BLOB takes the terminus label's place.
        let dir = match k.checked_sub(1).map(|p| chain.residues[p]) {
            Some(prev) => (d.atoms[r].p - d.atoms[prev].p).normalized(),
            None => vec2(1., 0.),
        };
        let mut at = d.atoms[r].p + dir * step * 1.6;
        let mut r = r;
        if let Some(t) = chain.c_term {
            at = d.atoms[t].p + dir * step * 0.6;
            d.remove(vec![t]);
            if t < r {
                r -= 1
            }
        }
        let b = add(d, at, symbol);
        d.link(r, b, 1);
        return Ok(b);
    }
    if chain.kind == PolymerType::Peptide && biopoly::site(&d.atoms[r].e, 3).is_some() {
        // On the first residue with its N terminus hidden the BLOB would
        // read as joined at the N end: the terminus is drawn (review 14).
        if k == 0 && !chain.cyclic && chain.n_term.is_none() {
            biopoly::add_terminus(d, &chain, false)
        }
        let b = add(d, d.atoms[r].p + vec2(0., step * 1.6), symbol);
        d.link(r, b, 1);
        return Ok(b);
    }
    Err("A BLOB goes at the end of a chain or on a free side chain: put the insertion point on the last residue".into())
}

// ------------------------------------------------------------------- HELM

/// The HELM of a drawing with BLOBs (`None` when it has none): the rest is
/// read by `inner` (Copy As HELM or its natural-analog form), then each
/// BLOB is added as a BLOB polymer with its connection.
pub fn helm(d: &Doc, inner: fn(&Doc) -> Result<String>) -> Option<Result<String>> {
    let bs = blobs(d);
    if bs.is_empty() {
        return None;
    }
    Some(helm_with(d, &bs, inner))
}

fn helm_with(d: &Doc, bs: &[usize], inner: fn(&Doc) -> Result<String>) -> Result<String> {
    let keep: Vec<usize> = (0..d.atoms.len()).filter(|i| !bs.contains(i)).collect();
    let mut index = vec![usize::MAX; d.atoms.len()];
    for (k, &i) in keep.iter().enumerate() {
        index[i] = k
    }
    let sub = d.subset(&keep);
    let mut h = if sub.atoms.is_empty() {
        Helm { polymers: vec![], connections: vec![], groups: String::new(), annotation: String::new(), v2: true }
    } else {
        Helm::parse(&inner(&sub)?)?
    };
    let chains = biopoly::chains(&sub);
    let mut n = 0;
    for &b in bs {
        if !valid_symbol(&d.atoms[b].e) {
            return Err("A BLOB needs a name for HELM".into());
        }
        n += 1;
        let id = format!("BLOB{n}");
        h.polymers.push(Polymer { kind: PolymerType::Blob, id: id.clone(), units: vec![], blob: d.atoms[b].e.trim().into(), note: None });
        for j in neighbors(d, b) {
            if is_blob(d, j) {
                return Err("Copy As HELM cannot write two BLOBs joined to each other".into());
            }
            let r = index[j];
            let chain = chains
                .iter()
                .find(|c| c.residues.contains(&r))
                .ok_or("Copy As HELM writes a BLOB only when it is bonded to a residue of a sequence")?;
            let point = point_of(&sub, chain, r).ok_or("Copy As HELM cannot tell which attachment point of the residue the BLOB uses")?;
            // An atom drawn on that end residue would be read as the end's
            // cap, so the BLOB and the atom would share the point.
            if point < 3 && neighbors(&sub, r).into_iter().any(|j| !biopoly::is_residue(&sub, j) && Some(j) != chain.n_term && Some(j) != chain.c_term) {
                return Err(format!("Copy As HELM cannot tell what is at the end of {}: a BLOB and drawn atoms", d.atoms[j].e));
            }
            let (poly, pos) = locate(&sub, &h, &chains, chain, r, point, inner)?;
            h.connections.push(Connection {
                from: poly,
                to: id.clone(),
                from_pos: pos.to_string(),
                from_r: format!("R{point}"),
                to_pos: "?".into(),
                to_r: "?".into(),
                note: None,
            });
        }
    }
    Ok(h.write())
}

/// The HELM polymer id and the position of residue `r` of `chain` (at
/// attachment point `point`) in `h`, the HELM of `sub`.
fn locate(sub: &Doc, h: &Helm, chains: &[Chain], chain: &Chain, r: usize, point: u8, inner: fn(&Doc) -> Result<String>) -> Result<(String, usize)> {
    let lost = || "Copy As HELM cannot find the residue the BLOB is bonded to".to_string();
    let alone = Helm::parse(&inner(&sub.subset(&chain.atoms()))?)?;
    let [one] = &alone.polymers[..] else { return Err(lost()) };
    // The same polymer in the whole drawing's HELM; identical chains in
    // drawing order.
    let same = |c: &Chain| -> bool {
        inner(&sub.subset(&c.atoms()))
            .ok()
            .and_then(|t| Helm::parse(&t).ok())
            .is_some_and(|x| x.polymers.len() == 1 && x.polymers[0].kind == one.kind && x.polymers[0].units == one.units)
    };
    let mut twins: Vec<&Chain> = chains.iter().filter(|c| same(c)).collect();
    twins.sort_by_key(|c| c.residues.iter().min().copied().unwrap_or(0));
    let rank = twins.iter().position(|c| c.residues == chain.residues).ok_or_else(lost)?;
    let poly = h.polymers.iter().filter(|p| p.kind == one.kind && p.units == one.units).nth(rank).ok_or_else(lost)?;
    let elems = one.expanded(100_000)?;
    let k = chain.index_of(r).ok_or_else(lost)?;
    let pos = match point {
        1 => 1,
        2 => elems.iter().rposition(|e| !e.branch).map(|p| p + 1).ok_or_else(lost)?,
        _ => {
            // A peptide: one HELM monomer per residue, except the caps
            // drawn as termini (verify-15: a BLOB on the Lys of an
            // acetylated peptide was written one position too early).
            if one.kind != PolymerType::Peptide || elems.len() < chain.len() {
                return Err(lost());
            }
            let spot = biopoly::polymer_labels(one)?.1;
            spot.iter().position(|&r| r == k).map(|p| p + 1).ok_or_else(lost)?
        }
    };
    Ok((poly.id.clone(), pos))
}

/// Paste Special ▸ HELM of text with BLOB polymers (`None` without any):
/// the rest is pasted as before (`crate::residue_lib::paste`), then each
/// BLOB is drawn as a box bonded to the residue its connection names.
pub fn paste(text: &str, target: &Doc) -> Option<Result<(Doc, bool)>> {
    let h = Helm::parse(text).ok()?;
    if !h.polymers.iter().any(|p| p.kind == PolymerType::Blob) {
        return None;
    }
    Some(paste_helm(&h, target))
}

fn paste_helm(h: &Helm, target: &Doc) -> Result<(Doc, bool)> {
    let is_blob_id = |id: &str| h.polymers.iter().any(|p| p.id == id && p.kind == PolymerType::Blob);
    let mut rest = h.clone();
    rest.polymers.retain(|p| p.kind != PolymerType::Blob);
    rest.connections.retain(|c| !is_blob_id(&c.from) && !is_blob_id(&c.to));
    let (mut d, residues) = if rest.polymers.is_empty() {
        (Doc::default(), true)
    } else {
        crate::residue_lib::paste(&rest.write(), target)?
    };
    let step = (target.bond_length() * 0.52).max(12.);
    let mut spare = d.bounds().1.x + step * 2.;
    for p in h.polymers.iter().filter(|p| p.kind == PolymerType::Blob) {
        let name = p.blob.trim();
        if !valid_symbol(name) {
            return Err(format!("{} has no name Bondpaper can draw", p.id));
        }
        let links: Vec<(&str, &str, &str)> = h
            .connections
            .iter()
            .filter_map(|c| {
                if c.to == p.id {
                    Some((c.from.as_str(), c.from_pos.as_str(), c.from_r.as_str()))
                } else if c.from == p.id {
                    Some((c.to.as_str(), c.to_pos.as_str(), c.to_r.as_str()))
                } else {
                    None
                }
            })
            .collect();
        if links.is_empty() {
            let y = if d.atoms.is_empty() { 0. } else { d.bounds().0.y };
            add(&mut d, vec2(spare, y), name);
            spare += step * 3.;
            continue;
        }
        if !residues {
            return Err("Paste HELM draws a BLOB connection only on a chain drawn as residues".into());
        }
        let mut blob: Option<usize> = None;
        for (poly, pos, r) in links {
            if is_blob_id(poly) {
                return Err("Paste HELM cannot draw two BLOBs joined to each other".into());
            }
            let k = rest.polymers.iter().position(|x| x.id == poly).ok_or_else(|| format!("No polymer {poly} for {}", p.id))?;
            // The chains in drawing order are the polymers in HELM order.
            let chains = biopoly::chains(&d);
            let n_chains = chains.len();
            let c = chains
                .into_iter()
                .nth(k)
                .filter(|_| n_chains == rest.polymers.len())
                .ok_or("Paste HELM cannot find the chain a BLOB is joined to")?;
            let res = match r {
                "R1" => c.residues[0],
                "R2" => *c.residues.last().unwrap(),
                "R3" => {
                    // A HELM position is not a residue: a cap drawn as a
                    // terminus, and a nucleotide's base and phosphate, have
                    // positions of their own (verify-15: a BLOB on the Lys
                    // of an acetylated peptide landed on the next residue).
                    let n: usize = pos.parse().map_err(|_| format!("Paste HELM cannot read the position {pos}"))?;
                    let spot = biopoly::polymer_labels(&rest.polymers[k])?.1;
                    let at = spot.get(n.wrapping_sub(1)).copied().filter(|&r| r != usize::MAX).ok_or_else(|| format!("Paste HELM cannot read the position {pos}"))?;
                    *c.residues.get(at).ok_or_else(|| format!("Paste HELM cannot read the position {pos}"))?
                }
                _ => return Err(format!("Paste HELM cannot read the attachment point {r} of a BLOB connection")),
            };
            let drop = match r {
                "R1" => c.n_term,
                "R2" => c.c_term,
                _ => None,
            };
            let at = match drop {
                Some(t) => d.atoms[t].p,
                None if r == "R3" => d.atoms[res].p + vec2(0., step * 1.6),
                None => d.atoms[res].p + vec2(step * 1.6, 0.),
            };
            // A side-chain BLOB on an end residue whose terminus is hidden
            // would read as joined at that end: that end gets its terminus
            // drawn (review 14).
            if r == "R3" && !c.cyclic {
                if res == c.residues[0] && c.n_term.is_none() {
                    biopoly::add_terminus(&mut d, &c, false)
                }
                if Some(&res) == c.residues.last() && c.c_term.is_none() {
                    let c = biopoly::chain_at(&d, res).unwrap_or(c.clone());
                    biopoly::add_terminus(&mut d, &c, true)
                }
            }
            let mut res = res;
            let b = match blob {
                Some(b) => b,
                None => add(&mut d, at, name),
            };
            let mut b = b;
            if let Some(t) = drop {
                d.remove(vec![t]);
                if t < res {
                    res -= 1
                }
                if t < b {
                    b -= 1
                }
            }
            d.link(res, b, 1);
            blob = Some(b);
        }
    }
    Ok((d, residues))
}

// ---------------------------------------------------------------- display

/// The box around each BLOB label.
pub fn marks(d: &Doc) -> Vec<crate::render::Mark> {
    let mut out = vec![];
    for i in blobs(d) {
        let nb: Vec<(usize, usize)> = d
            .bonds
            .iter()
            .enumerate()
            .filter_map(|(k, &Bond(a, b, _))| {
                if a == i {
                    Some((b, k))
                } else if b == i {
                    Some((a, k))
                } else {
                    None
                }
            })
            .collect();
        let n = d.atoms[i].e.chars().count();
        let p = d.atoms[i].p;
        let mut lo = V::splat(f32::MAX);
        let mut hi = V::splat(f32::MIN);
        for k in 0..n {
            if let Some((c, half)) = crate::labels::char_box(d, i, k, &nb) {
                lo = lo.min(c - half);
                hi = hi.max(c + half);
            }
        }
        if lo.x > hi.x {
            // A one-character label (or a rotated one): its own size.
            let s = d.style.label.max(6.);
            lo = vec2(-0.5 * s, -0.65 * s);
            hi = vec2(0.5 * s, 0.65 * s);
        }
        let pad = (d.style.label * 0.15).max(1.);
        let (a, b) = (p + lo - V::splat(pad), p + hi + V::splat(pad));
        let pen = crate::figures::Pen {
            width: 1.,
            closed: true,
            rgb: d.atoms[i].color.unwrap_or([24, 36, 54]),
            ..Default::default()
        };
        out.push(crate::render::Mark::Path(vec![a, vec2(b.x, a.y), b, vec2(a.x, b.y)], pen));
    }
    out
}

/// The analysis of a drawing with BLOBs (`None` without any, or with no
/// labels to expand): the residues are expanded first, so the attachment
/// point a BLOB is joined at has no cap, as in the expanded drawing; then
/// the BLOB boxes are left out (with the hydrogens their neighbours had).
pub fn analyze(d: &Doc) -> Option<crate::analysis::Analysis> {
    if !d.atoms.iter().any(|a| a.extra.blob) {
        return None;
    }
    let (x, origin) = crate::labels::expand_all(d)?;
    let (sub, keep) = crate::textfmt::strip_plain(&x)?;
    if sub.atoms.iter().any(|a| a.extra.blob) {
        return None;
    }
    let mut a = sub.analyze();
    for w in &mut a.warnings {
        w.0 = origin.get(keep[w.0]).copied().unwrap_or(0)
    }
    Some(a)
}

/// The note shown next to a formula that leaves BLOBs out, or `None`.
pub fn formula_note(d: &Doc) -> Option<String> {
    let mut names: Vec<String> = blobs(d).into_iter().map(|i| d.atoms[i].e.clone()).collect();
    if names.is_empty() {
        return None;
    }
    names.sort();
    names.dedup();
    Some(format!("BLOB {} not in the formula", names.join(", ")))
}

// --------------------------------------------------------------- exchange

/// The CDXML node attribute of a BLOB atom: none since R15-2, which writes
/// the node in ChemDraw's own form (`crate::monomer_form::blob_node`).
pub fn node_attr(_d: &Doc, _i: usize) -> &'static str {
    ""
}

/// Marks the BLOB atoms of a CDXML document: nodes Bondpaper wrote as
/// BLOBs, and generic nicknames or plain-text labels whose text is a BLOB
/// of the library (the label text survives a program that drops the
/// private attribute: a plain label is written as a `GenericNickname`).
pub fn read(root: roxmltree::Node, d: &mut Doc, map: &std::collections::HashMap<&str, usize>) {
    let lib = crate::monomers::global();
    let known = |s: &str| lib.monomers.iter().any(|m| m.polymer == PolymerType::Blob && m.symbol == s.trim());
    for n in root.descendants().filter(|n| n.has_tag_name("n")) {
        // Bondpaper's private marker (R14-5, still read), or ChemDraw's
        // monomer node of connection type Residue (R15-2, fixture 43).
        let ours = n.attribute("BondpaperBlob") == Some("yes") || (n.attribute("NodeType") == Some("Monomer") && n.attribute("ExternalConnectionType") == Some("Residue"));
        let generic = n.attribute("NodeType") == Some("GenericNickname") && n.attribute("GenericNickname").is_some_and(known);
        if !ours && !generic {
            continue;
        }
        if let Some(&i) = n.attribute("id").and_then(|id| map.get(id)).filter(|&&i| i < d.atoms.len()) {
            if ours || known(&d.atoms[i].e) {
                mark(d, i)
            }
        }
    }
    for i in 0..d.atoms.len() {
        let a = &d.atoms[i];
        if !a.extra.blob && a.label_fmt.plain && known(&a.e) {
            mark(d, i)
        }
    }
}

fn mark(d: &mut Doc, i: usize) {
    let a = &mut d.atoms[i];
    if valid_symbol(&a.e) {
        a.extra.blob = true;
        a.label_fmt.plain = true;
    }
}
