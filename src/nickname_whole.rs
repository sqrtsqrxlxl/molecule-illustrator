//! Nicknames that are whole molecules (R7-4): a nickname whose SMILES has
//! no attachment point, such as ChemDraw's S8 (cyclooctasulfur), labels an
//! atom with no bonds and expands to the molecule.
use crate::model::{Doc, L};

/// The molecule of `name` laid out with its first atom at the origin and
/// bonds of the document length, or `None` when `name` is not a nickname
/// or has an attachment point.
pub fn whole(name: &str) -> Option<Doc> {
    let smiles = crate::nicknames::nickname(name)?;
    let mut d = crate::nicknames::parse(smiles).ok()?;
    if d.atoms.is_empty() || d.atoms.iter().any(|a| a.e == "*") {
        return None;
    }
    let mean = if d.bonds.is_empty() {
        L
    } else {
        d.bonds.iter().map(|b| (d.atoms[b.0].p - d.atoms[b.1].p).length()).sum::<f32>() / d.bonds.len() as f32
    };
    let scale = L / mean.max(0.01);
    let origin = d.atoms[0].p;
    for a in &mut d.atoms {
        a.p = (a.p - origin) * scale;
    }
    Some(d)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn s8_is_a_ring_of_eight_sulfur_atoms() {
        let d = whole("S8").unwrap();
        assert_eq!(d.atoms.len(), 8);
        assert_eq!(d.bonds.len(), 8);
        assert!(d.atoms.iter().all(|a| a.e == "S"));
        assert_eq!(d.atoms[0].p, eframe::egui::Vec2::ZERO);
        assert_eq!(d.analyze().formula(), "S8");
        // Groups with an attachment point are not whole molecules.
        assert!(whole("Ph").is_none());
        assert!(whole("NoSuchName").is_none());
    }
}
