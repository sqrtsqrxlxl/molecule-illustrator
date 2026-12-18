//! Merge Side Chains With Residue into a monomer no library has (R14 wave
//! 2, after R14-3 and R14-4).
//!
//! `bio_display::merge` relabels a residue with the library monomer that
//! the residue plus the atoms drawn on it make (Asp + NH2 is Asn). When no
//! library monomer is that structure, [`document_monomer`] makes one: the
//! residue's own structure with the side chain joined at its R3 point, R1
//! on the backbone nitrogen and R2 on the carbonyl carbon, capped H and OH
//! as the Monomer Manager caps them (`monomer_manager::capture`). It joins
//! the document library (`monomer_libs::register`), so the residue keeps
//! its place in the chain, Copy As HELM writes it as `[symbol]`, Expand
//! Residues draws it, and a saved document carries its definition
//! (`BondpaperMonomers`, `Doc::monomers`).
//!
//! The symbol is the old residue's label followed by the first free number
//! (`Lys1`, `Lys2` …), so it reads as neither an element, a formula nor a
//! nickname. Since R15-5 it keeps the residue's configuration: the
//! nickname structure (drawn without stereo) gets the wedges of the library
//! monomer the residue stands for (`monomer_stereo::configure_like`), and
//! its SMILES carries them as `@`/`@@` (`monomer_manager::stereo_smiles`),
//! so a merged L-lysine stays L.
use crate::files::Result;
use crate::model::Doc;
use crate::monomer_manager::{capture, Draft};
use crate::monomers::PolymerType;

/// Makes the document monomer of residue `i` of `d` with the atoms `side`
/// (sorted, as `bio_display::side_atoms` gives them) joined at its
/// side-chain point, registers it and returns its residue label.
pub fn document_monomer(d: &Doc, i: usize, side: &[usize]) -> Result<String> {
    let label = d.atoms.get(i).map(|a| a.e.clone()).ok_or("No such atom")?;
    if side.is_empty() || side.len() > 300 {
        return Err(format!("No monomer of the library is {label} with that side chain"));
    }
    let site = crate::biopoly::site(&label, 3).ok_or_else(|| format!("{label} has no side-chain attachment point"))?;
    let (nd, places) = crate::labels::nickname_places(&label).ok_or_else(|| format!("No structure for {label}"))?;
    let at = places.iter().position(|p| *p == Some(site.at)).ok_or("No side-chain attachment point")?;
    let leaves = site.leaves.and_then(|l| places.iter().position(|p| *p == Some(l)));
    let mut m = nd.clone();
    if let Some(lib) = crate::residue_lib::monomer_of(&label).and_then(|x| x.build().ok()) {
        crate::monomer_stereo::configure_like(&mut m, &lib.doc, leaves.as_slice());
    }
    // The backbone points: the nickname's first star is R1, its second R2.
    let stars: Vec<usize> = (0..m.atoms.len()).filter(|&k| m.atoms[k].e == "*").collect();
    let [r1, r2] = stars[..] else {
        return Err(format!("{label} is not a residue with two backbone points"));
    };
    for a in &mut m.atoms {
        a.map = 0
    }
    m.atoms[r1].map = 1;
    m.atoms[r2].map = 2;
    // The side chain joins the attachment atom.
    let offset = m.atoms.len();
    for &j in side {
        let mut a = d.atoms.get(j).ok_or("No such atom")?.clone();
        a.extra.bio = None;
        a.keep = 0;
        a.map = 0;
        m.atoms.push(a)
    }
    let index = |j: usize| side.binary_search(&j).ok().map(|k| k + offset);
    for b in &d.bonds {
        match (index(b.0), index(b.1)) {
            (Some(x), Some(y)) => m.link(x, y, b.2),
            (Some(x), None) if b.1 == i => m.link(at, x, b.2),
            (None, Some(y)) if b.0 == i => m.link(at, y, b.2),
            _ => {}
        }
    }
    if let Some(l) = leaves {
        m.remove(vec![l]);
    }
    let all: Vec<usize> = (0..m.atoms.len()).collect();
    let captured = capture(&m, &all)?;
    if captured.points.iter().map(|p| p.0).collect::<Vec<_>>() != [1, 2] {
        return Err(format!("No monomer of the library is {label} with that side chain"));
    }
    let mut draft = Draft::from_captured(&captured)?;
    draft.polymer = PolymerType::Peptide;
    draft.role = crate::monomers::Role::Backbone;
    let natural = crate::residue_lib::monomer_of(&label).map(|m| m.natural.clone()).unwrap_or_default();
    draft.natural = if natural.chars().count() == 1 { natural } else { "X".into() };
    draft.name = format!("{label} with a merged side chain");
    let lib = crate::monomers::global();
    let base: String = label.chars().filter(|c| c.is_ascii_alphanumeric()).collect();
    let base = if base.is_empty() { "X".to_string() } else { base };
    let id = crate::monomer_libs::documents().len() as u64 + 1;
    for n in 1..1000 {
        let symbol = format!("{base}{n}");
        if lib.find(PolymerType::Peptide, &symbol).is_some()
            || crate::nicknames::nickname(&symbol).is_some()
            || crate::model::element(&symbol).is_some()
        {
            continue;
        }
        draft.symbol = symbol.clone();
        let entry = draft.entry(None, id)?;
        // The label it is drawn with must be the symbol itself (not read as
        // a formula or a nucleotide).
        if crate::monomer_libs::entry_label(&entry).as_deref() != Some(symbol.as_str()) {
            continue;
        }
        crate::monomer_libs::register(std::slice::from_ref(&entry));
        return match crate::residue_lib::monomer_of(&symbol) {
            Some(_) => Ok(symbol),
            None => Err("The document library is switched off in Preferences ▸ Monomer Libraries".into()),
        };
    }
    Err(format!("No free symbol for {label} with that side chain"))
}

/// True when residue label `label` is a monomer of the document library.
pub fn is_document(label: &str) -> bool {
    crate::residue_lib::monomer_of(label).is_some_and(|m| crate::monomer_libs::documents().iter().any(|e| e.symbol == m.symbol))
}
