//! R14-5: the Monomers window's filters and nucleotide defaults.
//!
//! - Peptide tab: an L/D filter and an α/β/γ backbone filter. They use the
//!   library's own `stereoType` and `topologyType` of each monomer (the
//!   installed ChemDraw libraries carry both); a monomer without them is
//!   classed from its structure (the bonds between the R1 and R2 atoms:
//!   two for an α-amino acid, three for β, four for γ) and its stereo is
//!   "undetermined", which only the All filter shows.
//! - RNA and DNA tabs: the default sugar, base and phosphate of a typed or
//!   placed nucleotide (R, A and P on the RNA tab; dR, A and P on the DNA
//!   tab). Shift+click on a sugar, base or phosphate in the list makes it
//!   the default; a plain click places that part with the defaults for the
//!   other two. A nucleotide is drawn as one residue label of the nickname
//!   table, so only the combinations that have one can be chosen: sugars
//!   R, dR and mR, phosphates P and sP.
use crate::files::Result;
use crate::monomers::{Monomer, PolymerType, Role};
use crate::sequence::Kind;

#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub enum StereoFilter {
    #[default]
    All,
    L,
    D,
}
impl StereoFilter {
    pub const ALL: [StereoFilter; 3] = [StereoFilter::All, StereoFilter::L, StereoFilter::D];
    pub fn name(self) -> &'static str {
        match self {
            StereoFilter::All => "All",
            StereoFilter::L => "L",
            StereoFilter::D => "D",
        }
    }
}

#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub enum BackboneFilter {
    #[default]
    All,
    Alpha,
    Beta,
    Gamma,
}
impl BackboneFilter {
    pub const ALL: [BackboneFilter; 4] = [BackboneFilter::All, BackboneFilter::Alpha, BackboneFilter::Beta, BackboneFilter::Gamma];
    pub fn name(self) -> &'static str {
        match self {
            BackboneFilter::All => "All",
            BackboneFilter::Alpha => "α",
            BackboneFilter::Beta => "β",
            BackboneFilter::Gamma => "γ",
        }
    }
    fn word(self) -> &'static str {
        match self {
            BackboneFilter::All => "",
            BackboneFilter::Alpha => "alpha",
            BackboneFilter::Beta => "beta",
            BackboneFilter::Gamma => "gamma",
        }
    }
}

/// "l", "d" or "undetermined": the library's stereo type of a peptide
/// monomer.
pub fn stereo_of(m: &Monomer) -> &str {
    match m.stereo.as_str() {
        "l" | "d" => &m.stereo,
        _ => "undetermined",
    }
}

/// "alpha", "beta", "gamma" or "undetermined": the library's topology of a
/// peptide monomer, else the one its structure shows.
pub fn topology_of(m: &Monomer) -> String {
    if !m.topology.is_empty() {
        return m.topology.clone();
    }
    let Ok(b) = m.build() else { return "undetermined".into() };
    let at = |r: u8| b.attach.iter().find(|x| x.0 == r).map(|x| x.2);
    let (Some(a1), Some(a2)) = (at(1), at(2)) else { return "undetermined".into() };
    // Bonds between the two attachment atoms, outside the caps.
    let caps: Vec<usize> = b.attach.iter().map(|x| x.1).collect();
    let n = b.doc.atoms.len();
    let mut dist = vec![usize::MAX; n];
    dist[a1] = 0;
    let mut queue = std::collections::VecDeque::from([a1]);
    while let Some(x) = queue.pop_front() {
        for bond in &b.doc.bonds {
            let y = if bond.0 == x {
                bond.1
            } else if bond.1 == x {
                bond.0
            } else {
                continue;
            };
            if dist[y] == usize::MAX && !caps.contains(&y) {
                dist[y] = dist[x] + 1;
                queue.push_back(y)
            }
        }
    }
    match dist[a2] {
        2 => "alpha",
        3 => "beta",
        4 => "gamma",
        _ => "undetermined",
    }
    .into()
}

/// True when peptide monomer `m` passes the two filters (other monomers
/// always do).
pub fn passes(m: &Monomer, stereo: StereoFilter, backbone: BackboneFilter) -> bool {
    if m.polymer != PolymerType::Peptide {
        return true;
    }
    let s = match stereo {
        StereoFilter::All => true,
        StereoFilter::L => stereo_of(m) == "l",
        StereoFilter::D => stereo_of(m) == "d",
    };
    s && (backbone == BackboneFilter::All || topology_of(m) == backbone.word())
}

// ------------------------------------------------------------ nucleotides

/// The part of a nucleotide an RNA monomer is.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Part {
    Sugar,
    Base,
    Phosphate,
}
impl Part {
    pub fn name(self) -> &'static str {
        match self {
            Part::Sugar => "sugar",
            Part::Base => "base",
            Part::Phosphate => "phosphate",
        }
    }
}

/// Which part of a nucleotide `m` is: a base hangs off the backbone, a
/// sugar has a third attachment point for it, a phosphate joins two sugars.
pub fn part_of(m: &Monomer) -> Option<Part> {
    if m.polymer != PolymerType::Rna {
        return None;
    }
    Some(if m.role == Role::Branch {
        Part::Base
    } else if m.has_r(3) {
        Part::Sugar
    } else {
        Part::Phosphate
    })
}

/// Sugars Bondpaper draws as residues: HELM symbol → (nucleoside label
/// prefix, 5'-phosphate label prefix).
const SUGARS: &[(&str, &str, &str)] = &[("R", "r", "RNA"), ("dR", "d", "DNA"), ("mR", "m", "OMeRNA")];
/// Phosphates: HELM symbol → prefix before the 5'-phosphate form.
const LINKS: &[(&str, &str)] = &[("P", ""), ("sP", "s")];

/// A nucleotide by its parts (HELM symbols).
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Parts {
    pub sugar: String,
    pub base: String,
    pub phosphate: String,
}
impl Parts {
    pub fn new(sugar: &str, base: &str, phosphate: &str) -> Self {
        Parts { sugar: sugar.into(), base: base.into(), phosphate: phosphate.into() }
    }
    /// The residue label of this nucleotide: the nucleoside (5'-OH) form for
    /// the first of a strand, else the form that carries its 5'-phosphate.
    pub fn label(&self, first: bool) -> Result<String> {
        let (_, nuc, pho) = SUGARS
            .iter()
            .find(|s| s.0 == self.sugar)
            .ok_or_else(|| format!("Bondpaper has no nucleotide residues with the sugar {}", self.sugar))?;
        let (_, s) = LINKS
            .iter()
            .find(|l| l.0 == self.phosphate)
            .ok_or_else(|| format!("Bondpaper has no nucleotide residues with the phosphate {}", self.phosphate))?;
        if self.base.chars().count() != 1 || !"ACGTU".contains(self.base.as_str()) {
            return Err(format!("Bondpaper has no nucleotide residues with the base {}", self.base));
        }
        let label = if first { format!("{nuc}{}", self.base) } else { format!("{s}{pho}{}", self.base) };
        if crate::nicknames::nickname(&label).is_none() {
            return Err(format!("Bondpaper has no residue for {} with {} and {}", self.sugar, self.base, self.phosphate));
        }
        Ok(label)
    }
    /// Both forms exist.
    pub fn valid(&self) -> bool {
        self.label(true).is_ok() && self.label(false).is_ok()
    }
    /// These parts with `m` in its place.
    pub fn with(&self, m: &Monomer) -> Parts {
        let mut p = self.clone();
        match part_of(m) {
            Some(Part::Sugar) => p.sugar = m.symbol.clone(),
            Some(Part::Base) => p.base = m.symbol.clone(),
            Some(Part::Phosphate) => p.phosphate = m.symbol.clone(),
            None => {}
        }
        p
    }
}

/// The default nucleotide of the RNA and the DNA tab.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Defaults {
    pub rna: Parts,
    pub dna: Parts,
}
impl Default for Defaults {
    fn default() -> Self {
        Defaults { rna: Parts::new("R", "A", "P"), dna: Parts::new("dR", "A", "P") }
    }
}
impl Defaults {
    pub fn of(&self, kind: Kind) -> &Parts {
        if kind == Kind::Dna {
            &self.dna
        } else {
            &self.rna
        }
    }
    /// Shift+click: `m` becomes the default of its part on the `kind` tab.
    /// Returns the status text, or why it cannot be the default.
    pub fn set(&mut self, kind: Kind, m: &Monomer) -> Result<String> {
        let part = part_of(m).ok_or_else(|| format!("{} is not part of a nucleotide", m.symbol))?;
        let next = self.of(kind).with(m);
        next.label(true)?;
        next.label(false)?;
        if kind == Kind::Dna {
            self.dna = next
        } else {
            self.rna = next
        }
        Ok(format!("Default {}: {}", part.name(), m.symbol))
    }
}

/// The residue label for a typed one-letter base code `c` on the `kind`
/// tab, with that tab's default sugar and phosphate.
pub fn typed_label(defaults: &Defaults, c: char, kind: Kind, first: bool) -> Result<String> {
    let c = c.to_ascii_uppercase();
    match kind {
        Kind::Peptide => crate::biopoly::code_label(c, kind),
        Kind::Dna if !"ACGT".contains(c) => Err(format!("{c} is not a DNA base")),
        Kind::Rna if !"ACGU".contains(c) => Err(format!("{c} is not an RNA base")),
        _ => {
            let mut p = defaults.of(kind).clone();
            p.base = c.to_string();
            p.label(first)
        }
    }
}

/// The monomers the window lists for a tab: the search (as
/// `crate::biopoly::search`), then the Peptide tab's filters, at most
/// `limit`.
pub fn palette<'a>(lib: &'a crate::monomers::Library, polymer: PolymerType, text: &str, stereo: StereoFilter, backbone: BackboneFilter, limit: usize) -> Vec<&'a Monomer> {
    let mut v = crate::biopoly::search(lib, polymer, text, usize::MAX);
    v.retain(|m| passes(m, stereo, backbone));
    v.truncate(limit);
    v
}
