//! Two-sided reaction exchange. Rebuild the lane from component-local coordinates.
use crate::{arrows::Kind, files::Result, model::*};
use emath::vec2;

impl Doc {
    pub fn exchange_groups(&self) -> Result<(Vec<Vec<usize>>, usize)> {
        if self.arrows.len() != 1
            || self.arrows[0].2 != Kind::Forward
            || !self.notes.is_empty()
            || !self.figures.is_empty()
        {
            return Err("Use one forward arrow without annotations for reaction exchange".into());
        }
        self.step_groups(0)
    }
    pub fn assemble(parts: Vec<Doc>, left: usize) -> Result<Self> {
        if left == 0
            || left >= parts.len()
            || parts.iter().map(|p| p.atoms.len()).sum::<usize>() > 5000
        {
            return Err("Expected two sides with at most 5000 atoms total".into());
        }
        let mut d = Self::default();
        let mut x = 0.;
        for (i, part) in parts.into_iter().enumerate() {
            if part.atoms.is_empty() {
                return Err("Empty reaction component".into());
            }
            if i == left {
                d.arrows.push((vec2(x - 8., 0.), vec2(x + 88., 0.)).into());
                x += 160.;
            }
            let (a, b) = part.bounds();
            let shift = vec2(x - a.x, -(a.y + b.y) * 0.5);
            let offset = d.atoms.len();
            for atom in &part.atoms {
                let mut atom = atom.clone();
                atom.p += shift;
                d.atoms.push(atom)
            }
            for (n, &Bond(u, v, k)) in part.bonds.iter().enumerate() {
                d.bonds.push(Bond(u + offset, v + offset, k));
                // Bond display data and reaction-centre marks (WP-F).
                if part.meta(n) != Default::default() {
                    *d.meta_mut(d.bonds.len() - 1) = part.meta(n)
                }
            }
            x += b.x - a.x + 72.;
        }
        d.validate()
    }
    pub fn rxn(s: &str) -> Result<Self> {
        if s.lines().next().is_some_and(|l| l.trim_end() == "$RXN V3000") {
            return crate::v3000::read_rxn(s);
        }
        let mut lines = s.lines();
        if lines.next() != Some("$RXN") {
            return Err("Expected a V2000 RXN header".into());
        }
        let counts = lines.nth(3).ok_or("Missing RXN counts")?;
        let count = |i| {
            counts
                .get(i..i + 3)
                .and_then(|s| s.trim().parse::<usize>().ok())
                .ok_or("Invalid RXN counts")
        };
        let left = count(0)?;
        let right = count(3)?;
        if !matches!(counts.get(6..).unwrap_or("").trim(), "" | "0")
            || left == 0
            || right == 0
            || left + right > 256
        {
            return Err("RXN supports 1–256 components with both sides and no agents".into());
        }
        let mut parts = vec![];
        let mut total = 0;
        for _ in 0..left + right {
            if lines.next() != Some("$MOL") {
                return Err("Missing RXN component".into());
            }
            let mut block = String::new();
            for line in lines.by_ref() {
                block.push_str(line);
                block.push('\n');
                if line.starts_with("M  END") {
                    break;
                }
            }
            let part = Self::parse(&block, "mol")?;
            total += part.atoms.len();
            if total > 5000 {
                return Err("RXN exceeds 5000 atoms".into());
            }
            parts.push(part)
        }
        if lines.any(|s| !s.trim().is_empty()) {
            return Err("Unexpected trailing RXN data".into());
        }
        Self::assemble(parts, left)
    }
    pub fn to_rxn(&self) -> Result<String> {
        let (groups, left) = self.exchange_groups()?;
        if groups.len() > 256 {
            return Err("RXN supports up to 256 components".into());
        }
        let mut out = format!(
            "$RXN\nBondpaper\n  Bondpaper\n\n{:3}{:3}\n",
            left,
            groups.len() - left
        );
        for group in groups {
            out += "$MOL\n";
            out += &self.subset(&group).to_mol()?;
        }
        Ok(out)
    }
}
