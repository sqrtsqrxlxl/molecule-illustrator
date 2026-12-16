//! Property estimates for the Chemical Properties window (R4-2).
//!
//! - Normal boiling and melting points by the Joback group-contribution
//!   method (Joback and Reid, Chem. Eng. Commun. 1987, 57, 233):
//!   Tb = 198 + Σ ΔTb and Tm = 122.5 + Σ ΔTm, in kelvin.
//! - Aqueous solubility by ESOL (Delaney, J. Chem. Inf. Comput. Sci. 2004,
//!   44, 1000): log S = 0.16 − 0.63 cLogP − 0.0062 MW + 0.066 RB − 0.74 AP,
//!   with the Crippen cLogP of this window and AP the aromatic fraction of
//!   the heavy atoms.
use super::{Mol, B};

/// Joback group increments: name, ΔTb, ΔTm (None: no melting increment).
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Group(pub &'static str, pub f64, pub Option<f64>);
const CH3: Group = Group("-CH3", 23.58, Some(-5.10));
const CH2: Group = Group("-CH2-", 22.88, Some(11.27));
const CH: Group = Group(">CH-", 21.74, Some(12.64));
const C: Group = Group(">C<", 18.25, Some(46.43));
const EQ_CH2: Group = Group("=CH2", 18.18, Some(-4.32));
const EQ_CH: Group = Group("=CH-", 24.96, Some(8.73));
const EQ_C: Group = Group("=C<", 24.14, Some(11.14));
const ALLENE: Group = Group("=C=", 26.15, Some(17.78));
const TR_CH: Group = Group("#CH", 9.20, Some(-11.18));
const TR_C: Group = Group("#C-", 27.38, Some(64.32));
const R_CH2: Group = Group("ring -CH2-", 27.15, Some(7.75));
const R_CH: Group = Group("ring >CH-", 21.78, Some(19.88));
const R_C: Group = Group("ring >C<", 21.32, Some(60.15));
const R_EQ_CH: Group = Group("ring =CH-", 26.73, Some(8.13));
const R_EQ_C: Group = Group("ring =C<", 31.01, Some(37.02));
const F: Group = Group("-F", -0.03, Some(-15.78));
const CL: Group = Group("-Cl", 38.13, Some(13.55));
const BR: Group = Group("-Br", 66.86, Some(43.43));
const I: Group = Group("-I", 93.84, Some(41.69));
const OH: Group = Group("-OH (alcohol)", 92.88, Some(44.45));
const PHENOL: Group = Group("-OH (phenol)", 76.34, Some(82.83));
const ETHER: Group = Group("-O-", 22.42, Some(22.23));
const R_ETHER: Group = Group("ring -O-", 31.22, Some(23.05));
const KETONE: Group = Group(">C=O", 76.75, Some(61.20));
const R_KETONE: Group = Group("ring >C=O", 94.97, Some(75.97));
const ALDEHYDE: Group = Group("O=CH-", 72.24, Some(36.90));
const ACID: Group = Group("-COOH", 169.09, Some(155.50));
const ESTER: Group = Group("-COO-", 81.10, Some(53.60));
const OXO: Group = Group("=O (other)", -10.50, Some(2.08));
const NH2: Group = Group("-NH2", 73.23, Some(66.89));
const NH: Group = Group(">NH", 50.17, Some(52.66));
const R_NH: Group = Group("ring >NH", 52.82, Some(101.51));
const N3: Group = Group(">N-", 11.74, Some(48.84));
const IMINE: Group = Group("-N=", 74.60, None);
const R_IMINE: Group = Group("ring -N=", 57.55, Some(68.40));
const EQ_NH: Group = Group("=NH", 83.08, Some(68.91));
const NITRILE: Group = Group("-CN", 125.66, Some(59.89));
const NITRO: Group = Group("-NO2", 152.54, Some(127.24));
const SH: Group = Group("-SH", 63.56, Some(20.09));
const THIOETHER: Group = Group("-S-", 68.78, Some(34.40));
const R_THIOETHER: Group = Group("ring -S-", 52.10, Some(79.93));

/// Joback groups of the molecule, or why it has none.
pub fn joback_groups(m: &Mol) -> Result<Vec<Group>, String> {
    let n = m.n();
    let mut used = vec![false; n];
    let mut out = vec![];
    let ring = |i: usize| m.adj[i].iter().any(|&(_, k)| m.in_ring[k]);
    let bonds = |i: usize, b: B| m.adj[i].iter().filter(|&&(_, k)| m.bt(k) == b).count();
    let no = |e: &str| Err(format!("no Joback group for {e} here"));
    if n == 0 {
        return Err("empty".into());
    }
    // Carbon first, so carbonyl and nitrile groups take their partners.
    for i in (0..n).filter(|&i| m.e(i) == "C") {
        if m.q[i] != 0 {
            return no("a charged carbon");
        }
        let h = m.h[i];
        let oxo = m.adj[i]
            .iter()
            .find(|&&(j, k)| m.e(j) == "O" && m.bt(k) == B::D && m.deg(j) == 1 && m.h[j] == 0)
            .map(|x| x.0);
        if let Some(o) = oxo {
            used[o] = true;
            let single_o: Vec<usize> = m.adj[i]
                .iter()
                .filter(|&&(j, k)| m.e(j) == "O" && m.bt(k) == B::S && !used[j])
                .map(|x| x.0)
                .collect();
            if let Some(&oh) = single_o.iter().find(|&&j| m.h[j] == 1 && m.deg(j) == 1) {
                used[oh] = true;
                out.push(ACID)
            } else if let Some(&eo) = single_o.iter().find(|&&j| m.deg(j) == 2 && !ring(j)) {
                used[eo] = true;
                out.push(ESTER)
            } else if h >= 1 {
                out.push(ALDEHYDE)
            } else {
                out.push(if ring(i) { R_KETONE } else { KETONE })
            }
            continue;
        }
        if let Some(&(nn, _)) = m.adj[i]
            .iter()
            .find(|&&(j, k)| m.e(j) == "N" && m.bt(k) == B::T && m.deg(j) == 1)
        {
            used[nn] = true;
            out.push(NITRILE);
            continue;
        }
        let g = if m.arom[i] {
            match h {
                1 => R_EQ_CH,
                0 => R_EQ_C,
                _ => return no("this aromatic carbon"),
            }
        } else if bonds(i, B::T) == 1 {
            if h == 1 {
                TR_CH
            } else {
                TR_C
            }
        } else if bonds(i, B::D) == 2 {
            ALLENE
        } else if bonds(i, B::D) == 1 {
            match (h, ring(i)) {
                (2, _) => EQ_CH2,
                (1, true) => R_EQ_CH,
                (1, false) => EQ_CH,
                (0, true) => R_EQ_C,
                _ => EQ_C,
            }
        } else if bonds(i, B::A) > 0 {
            if h == 1 {
                R_EQ_CH
            } else {
                R_EQ_C
            }
        } else {
            match (h, ring(i)) {
                (3, _) => CH3,
                (2, true) => R_CH2,
                (2, false) => CH2,
                (1, true) => R_CH,
                (1, false) => CH,
                (0, true) => R_C,
                (0, false) => C,
                _ => return no("methane"),
            }
        };
        out.push(g)
    }
    for i in 0..n {
        if used[i] || m.e(i) == "C" {
            continue;
        }
        let (h, deg, q) = (m.h[i], m.deg(i), m.q[i]);
        let aromatic = m.arom[i] || bonds(i, B::A) > 0;
        let g = match m.e(i) {
            "F" | "Cl" | "Br" | "I" if deg == 1 && h == 0 && q == 0 => match m.e(i) {
                "F" => F,
                "Cl" => CL,
                "Br" => BR,
                _ => I,
            },
            "O" if q == 0 && h == 1 && deg == 1 => {
                let j = m.adj[i][0].0;
                if m.arom[j] {
                    PHENOL
                } else {
                    OH
                }
            }
            "O" if q == 0 && h == 0 && deg == 2 && (aromatic || bonds(i, B::S) == 2) => {
                if ring(i) {
                    R_ETHER
                } else {
                    ETHER
                }
            }
            "O" if q == 0 && h == 0 && deg == 1 && bonds(i, B::D) == 1 => OXO,
            "N" => {
                let oxygens: Vec<usize> = m.adj[i]
                    .iter()
                    .map(|x| x.0)
                    .filter(|&j| m.e(j) == "O" && m.deg(j) == 1 && m.h[j] == 0 && !used[j])
                    .collect();
                if oxygens.len() == 2 && deg == 3 {
                    for &o in &oxygens {
                        used[o] = true
                    }
                    NITRO
                } else if q != 0 {
                    return no("a charged nitrogen");
                } else if aromatic {
                    if h == 1 {
                        R_NH
                    } else {
                        R_IMINE
                    }
                } else if bonds(i, B::D) == 1 {
                    match (h, ring(i)) {
                        (1, _) => EQ_NH,
                        (0, true) => R_IMINE,
                        _ => IMINE,
                    }
                } else {
                    match (h, deg, ring(i)) {
                        (2, 1, _) => NH2,
                        (1, 2, true) => R_NH,
                        (1, 2, false) => NH,
                        (0, 3, _) => N3,
                        _ => return no("this nitrogen"),
                    }
                }
            }
            "S" if q == 0 && h == 1 && deg == 1 => SH,
            "S" if q == 0 && h == 0 && deg == 2 && (aromatic || bonds(i, B::S) == 2) => {
                if ring(i) {
                    R_THIOETHER
                } else {
                    THIOETHER
                }
            }
            e => return no(e),
        };
        out.push(g)
    }
    Ok(out)
}
/// Joback normal boiling point (K).
pub fn boiling_point(m: &Mol) -> Result<f64, String> {
    Ok(198. + joback_groups(m)?.iter().map(|g| g.1).sum::<f64>())
}
/// Joback melting point (K).
pub fn melting_point(m: &Mol) -> Result<f64, String> {
    let groups = joback_groups(m)?;
    let mut t = 122.5;
    for g in &groups {
        t += g.2.ok_or_else(|| format!("no melting increment for {}", g.0))?
    }
    Ok(t)
}
/// ESOL log S (mol/L).
pub fn esol(clogp: f64, mw: f64, rotatable: usize, m: &Mol) -> f64 {
    let heavy = (0..m.n()).filter(|&i| m.e(i) != "H").count().max(1);
    let aromatic = (0..m.n()).filter(|&i| m.arom[i]).count();
    0.16 - 0.63 * clogp - 0.0062 * mw + 0.066 * rotatable as f64 - 0.74 * aromatic as f64 / heavy as f64
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::model::Doc;
    fn mol(smi: &str) -> Mol {
        Mol::new(&crate::aromatic::whole_orders(&Doc::from_smiles(smi).unwrap()))
    }
    fn tb(smi: &str) -> f64 {
        boiling_point(&mol(smi)).unwrap()
    }
    #[test]
    fn joback_boiling_and_melting_points() {
        assert!((tb("CCO") - 337.34).abs() < 0.01);
        assert!((tb("c1ccccc1") - 358.38).abs() < 0.01);
        assert!((tb("CC(=O)O") - 390.67).abs() < 0.01);
        assert!((tb("CC(=O)OCC") - 349.14).abs() < 0.01);
        assert!((tb("CC(C)=O") - 321.91).abs() < 0.01);
        assert!((tb("C1CCCCC1") - 360.90).abs() < 0.01);
        assert!((tb("Oc1ccccc1") - (198. + 5. * 26.73 + 31.01 + 76.34)).abs() < 0.01);
        assert!((tb("CC#N") - (198. + 23.58 + 125.66)).abs() < 0.01);
        assert!((tb("C[N+](=O)[O-]") - (198. + 23.58 + 152.54)).abs() < 0.01);
        assert!((tb("c1ccncc1") - (198. + 5. * 26.73 + 57.55)).abs() < 0.01);
        assert!((melting_point(&mol("CCO")).unwrap() - 173.12).abs() < 0.01);
        assert!((melting_point(&mol("c1ccccc1")).unwrap() - 171.28).abs() < 0.01);
        // Groups outside the method are reported, not guessed.
        assert!(boiling_point(&mol("C[Si](C)(C)C")).is_err());
        assert!(boiling_point(&mol("C")).is_err());
        assert!(melting_point(&mol("CN=CC")).is_err());
    }
    #[test]
    fn esol_orders_solubility() {
        let p = |s: &str| crate::chemprops::chem_props(&Doc::from_smiles(s).unwrap()).unwrap();
        let (ethanol, octane, benzene) = (p("CCO"), p("CCCCCCCC"), p("c1ccccc1"));
        assert!(ethanol.logs > benzene.logs && benzene.logs > octane.logs);
        // Delaney's equation with this window's Crippen cLogP.
        let expect = 0.16 - 0.63 * benzene.logp - 0.0062 * benzene.mw - 0.74;
        assert!((benzene.logs - expect).abs() < 1e-9);
    }
}
