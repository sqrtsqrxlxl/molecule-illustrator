//! Structure > Toggle Hydrogen Display.
//!
//! Hides explicit terminal hydrogens on carbon, or shows them again when
//! none are left to hide. Hydrogens that carry information stay drawn:
//! charged, isotopic, mapped or numbered H, H on heteroatoms, on charged
//! atoms or on stereocentres, H drawn with a stereo bond, H whose parent
//! has a valence problem, and lone H–X fragments. Built on
//! `Doc::collapse_h` / `Doc::expand_h`.
use crate::{editor::Editor, files::Result, model::*};

impl Doc {
    /// Explicit H atoms that Toggle Hydrogen Display may hide. `scope`
    /// limits the search to H atoms or parents in it (empty: everything).
    pub fn hideable_h(&self, scope: &[usize]) -> Vec<usize> {
        let v = self.valences();
        let centres: Vec<usize> = if self.atoms.len() <= 600 {
            self.stereo().centres.iter().map(|c| c.0).collect()
        } else {
            vec![]
        };
        let degree = |i: usize| self.bonds.iter().filter(|b| b.0 == i || b.1 == i).count();
        let mut out = vec![];
        for b in &self.bonds {
            for (h, parent) in [(b.0, b.1), (b.1, b.0)] {
                let a = &self.atoms[h];
                let p = &self.atoms[parent];
                let ok = a.e == "H"
                    && b.2 == 1
                    && degree(h) == 1
                    && a.q == 0
                    && a.isotope == 0
                    && a.map == 0
                    && a.number.empty()
                    && a.radical.absent()
                    && a.fixed_h.unwrap_or(0) == 0
                    && p.e == "C"
                    && p.q == 0
                    && degree(parent) > 1
                    && !centres.contains(&parent)
                    && self.hydrogens(parent, v[parent]) >= 0
                    && (scope.is_empty() || scope.contains(&h) || scope.contains(&parent));
                if ok && !out.contains(&h) {
                    out.push(h)
                }
            }
        }
        out.sort_unstable();
        out
    }
    /// Hide the hideable hydrogens, or, when there are none, draw the
    /// implicit hydrogens of carbons in `scope` explicitly.
    pub fn toggle_h_display(&self, scope: &[usize]) -> Result<(Doc, bool)> {
        let hide = self.hideable_h(scope);
        if !hide.is_empty() {
            return Ok((self.collapse_h(&hide), false));
        }
        let v = self.valences();
        let carbons: Vec<usize> = (0..self.atoms.len())
            .filter(|&i| {
                let a = &self.atoms[i];
                a.e == "C"
                    && a.q == 0
                    && (scope.is_empty() || scope.contains(&i))
                    && self.hydrogens(i, v[i]) > 0
                    && a.has_target()
                    && self.hydrogens(i, v[i]) <= a.inferred(v[i])
            })
            .collect();
        if carbons.is_empty() {
            return Err("No hydrogens to show or hide".into());
        }
        Ok((self.expand_h(&carbons)?, true))
    }
}

impl Editor {
    pub fn toggle_hydrogens(&mut self) {
        match self.doc.toggle_h_display(&self.selection.atoms) {
            Ok((d, shown)) => {
                let n = d.atoms.len().abs_diff(self.doc.atoms.len());
                self.status = format!("{n} hydrogens {}", if shown { "shown" } else { "hidden" });
                self.selection = Default::default();
                self.change(d)
            }
            Err(e) => self.status = e,
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn toggle_round_trip_and_exclusions() {
        // Ethanol: carbons gain explicit H, oxygen keeps its label H.
        let d = Doc::from_smiles("CCO").unwrap();
        let (shown, on) = d.toggle_h_display(&[]).unwrap();
        assert!(on);
        assert_eq!(shown.atoms.iter().filter(|a| a.e == "H").count(), 5);
        let (hidden, on) = shown.toggle_h_display(&[]).unwrap();
        assert!(!on);
        assert_eq!(hidden.atoms.len(), 3);
        assert_eq!(hidden.analyze().formula(), d.analyze().formula());
        // Kept: H on O, isotopic H, H on a charged atom, H–X fragment.
        let mut k = Doc::from_smiles("CO").unwrap();
        let o = 1;
        let h = k.add(k.atoms[o].p + emath::vec2(30., 0.), "H");
        k.link(o, h, 1);
        k.atoms[o].fixed_h = Some(0);
        let d2 = k.add(k.atoms[0].p + emath::vec2(-30., 0.), "H");
        k.atoms[d2].isotope = 2;
        k.link(0, d2, 1);
        let hcl = k.add(emath::vec2(500., 0.), "H");
        let cl = k.add(emath::vec2(548., 0.), "Cl");
        k.link(hcl, cl, 1);
        assert!(k.hideable_h(&[]).is_empty());
        // A stereocentre keeps its explicit H.
        let mut s = Doc::from_smiles("CC(O)CC").unwrap();
        let h = s.add(s.atoms[1].p + emath::vec2(0., 40.), "H");
        s.bonds.push(Bond(1, h, 1));
        assert!(s.hideable_h(&[]).is_empty(), "{:?}", s.hideable_h(&[]));
        // ...while an ordinary CH keeps toggling.
        let mut c = Doc::from_smiles("CC(C)C").unwrap();
        let h = c.add(c.atoms[1].p + emath::vec2(0., 40.), "H");
        c.link(1, h, 1);
        assert_eq!(c.hideable_h(&[]), vec![h]);
    }
}
