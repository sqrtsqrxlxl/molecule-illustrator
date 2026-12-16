//! Henry's law constant estimate for the Chemical Properties window (R6-4).
//!
//! A bond-contribution scheme after Meylan and Howard (Environ. Toxicol.
//! Chem. 1991, 10, 1283): the log water-to-air partition coefficient
//! (log Cw/Ca, "LWAPC") is the sum of one value per bond, counting bonds to
//! hydrogen, plus a few structural corrections. Atoms are typed as sp3 C,
//! aromatic C (Car), olefinic C (Cd), acetylenic C (Ct), the carbonyl unit
//! CO, the nitrile unit CN, the nitro unit NO2, aromatic N/O/S and the
//! heteroatoms O, N, S, F, Cl, Br, I.
//!
//! The bond values are Bondpaper's own set in the spirit of that method,
//! checked against well-known experimental constants at 25 °C (alkanes,
//! alcohols, ethers, ketones, aldehydes, esters, amines, nitriles, nitro
//! compounds, aromatics and halobenzenes agree within about 0.5 log units).
//! Bonds without a value (for example C–Cl on a carbon carrying several
//! halogens, imines, pyrrole-type N–H, phosphorus) make the estimate "not
//! available" with the bond named, rather than a guess.
//!
//! H (atm·m³/mol) = Kaw · RT with Kaw = 10^−LWAPC and RT = 0.024465 at 298.15 K.
use super::{Mol, B};

/// Henry's law estimate.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Henry {
    /// log10 of the dimensionless air/water ratio Kaw (Ca/Cw).
    pub log_kaw: f64,
}
/// RT in atm·m³/mol at 298.15 K.
const RT: f64 = 0.024_465;
impl Henry {
    /// H in atm·m³/mol.
    pub fn h(&self) -> f64 {
        10f64.powf(self.log_kaw) * RT
    }
    pub fn log_h(&self) -> f64 {
        self.log_kaw + RT.log10()
    }
    /// "5.67e-6 atm·m³/mol (log H −5.25; log Kaw −3.64; estimate)".
    pub fn text(&self) -> String {
        format!(
            "{:.2e} atm·m³/mol (log H {:.2}; log Kaw {:.2}; estimate)",
            self.h(),
            self.log_h(),
            self.log_kaw
        )
        .replace('-', "−")
    }
}

/// Bond value in log units of Cw/Ca; the two atom types in either order.
fn bond_value(a: &str, b: &str, order: B) -> Option<f64> {
    let (a, b) = if a <= b { (a, b) } else { (b, a) };
    use B::*;
    Some(match (a, b, order) {
        // Bonds to hydrogen.
        ("C", "H", S) => -0.1197,
        ("Car", "H", S) => -0.1543,
        ("Cd", "H", S) => -0.1005,
        ("Ct", "H", S) => 0.0040,
        ("CO", "H", S) => 1.2102,
        ("H", "O", S) => 3.2318,
        ("H", "N", S) => 1.2835,
        ("H", "S", S) => 0.2324,
        // sp3 carbon.
        ("C", "C", S) => 0.1163,
        ("C", "Car", S) => 0.1619,
        ("C", "Cd", S) => 0.0635,
        ("C", "Ct", S) => 0.5375,
        ("C", "CO", S) => 1.7057,
        ("C", "CN", S) => 3.2624,
        ("C", "NO2", S) => 3.1231,
        ("C", "N", S) => 1.3001,
        ("C", "O", S) => 1.0855,
        ("C", "S", S) => 1.1056,
        ("C", "Cl", S) => 0.85,
        ("Br", "C", S) => 0.97,
        ("C", "I", S) => 1.0074,
        // Aromatic carbon.
        ("Car", "Car", A) => 0.2638,
        ("Car", "Car", S) => 0.2638,
        ("Car", "Cd", S) => 0.44,
        ("CO", "Car", S) => 1.2387,
        ("CN", "Car", S) => 2.2470,
        ("Car", "NO2", S) => 2.2496,
        ("Car", "N", S) => 0.7304,
        ("Car", "O", S) => 0.45,
        ("Car", "F", S) => -0.2214,
        ("Car", "Cl", S) => -0.0241,
        ("Br", "Car", S) => 0.2454,
        ("Car", "I", S) => 0.4806,
        ("Car", "Nar", A) => 1.53,
        ("Car", "Oar", A) => 0.24,
        ("Car", "Sar", A) => 0.37,
        // Olefinic and acetylenic carbon.
        ("Cd", "Cd", D) => 0.0,
        ("Cd", "Cd", S) => 0.0997,
        ("CO", "Cd", S) => 1.40,
        ("Ct", "Ct", T) => 0.0,
        // Carbonyl unit.
        ("CO", "O", S) => 0.0714,
        ("CO", "N", S) => 2.4261,
        _ => return None,
    })
}

/// Henry's law estimate, or why the bond table does not cover the molecule.
pub fn estimate(m: &Mol) -> Result<Henry, String> {
    let n = m.n();
    if n == 0 {
        return Err("empty".into());
    }
    let mut kind: Vec<Option<&'static str>> = vec![None; n];
    // Atoms absorbed into a unit (the O of C=O, the N of C≡N, the O of NO2).
    let mut inner = vec![false; n];
    // Bonds inside a unit.
    let mut unit_bond = vec![false; m.ends.len()];
    let no = |what: String| Err(format!("no bond value for {what}"));
    // Nitro groups first: N with two terminal oxygens (charge-separated or not).
    for i in (0..n).filter(|&i| m.e(i) == "N") {
        let oxy: Vec<(usize, usize)> = m.adj[i]
            .iter()
            .copied()
            .filter(|&(j, _)| m.e(j) == "O" && m.deg(j) == 1 && m.h[j] == 0)
            .collect();
        if oxy.len() == 2 && m.deg(i) == 3 && m.h[i] == 0 {
            kind[i] = Some("NO2");
            for (j, k) in oxy {
                inner[j] = true;
                unit_bond[k] = true;
            }
        }
    }
    // Carbonyl and nitrile units, before any oxygen or nitrogen is typed.
    for i in (0..n).filter(|&i| m.e(i) == "C" && !m.arom[i] && m.q[i] == 0) {
        let doubles = m.adj[i].iter().filter(|&&(_, k)| m.bt(k) == B::D).count();
        let oxo = m.adj[i].iter().find(|&&(j, k)| {
            m.e(j) == "O" && m.bt(k) == B::D && m.deg(j) == 1 && m.h[j] == 0 && m.q[j] == 0
        });
        let nitrile = m.adj[i].iter().find(|&&(j, k)| {
            m.e(j) == "N" && m.bt(k) == B::T && m.deg(j) == 1 && m.h[j] == 0 && m.q[j] == 0
        });
        let (unit, &(j, k)) = match (oxo, nitrile) {
            (Some(x), _) if doubles == 1 => ("CO", x),
            (None, Some(x)) if doubles == 0 => ("CN", x),
            _ => continue,
        };
        kind[i] = Some(unit);
        inner[j] = true;
        unit_bond[k] = true;
    }
    for i in 0..n {
        if kind[i].is_some() || inner[i] {
            continue;
        }
        if m.q[i] != 0 {
            return Err(format!("charged {} outside the method", m.e(i)));
        }
        let doubles = m.adj[i].iter().filter(|&&(_, k)| m.bt(k) == B::D).count();
        let triples = m.adj[i].iter().filter(|&&(_, k)| m.bt(k) == B::T).count();
        let aromatic = m.arom[i];
        let t = match m.e(i) {
            "C" => {
                if aromatic {
                    "Car"
                } else if triples == 1 && doubles == 0 {
                    "Ct"
                } else if doubles == 1 && triples == 0 {
                    // Only C=C double bonds are in the table.
                    match m.adj[i].iter().find(|&&(_, k)| m.bt(k) == B::D) {
                        Some(&(j, _)) if m.e(j) == "C" => "Cd",
                        Some(&(j, _)) => return no(format!("C={}", m.e(j))),
                        None => unreachable!(),
                    }
                } else if doubles == 0 && triples == 0 {
                    "C"
                } else {
                    return no("a cumulated or multiply unsaturated carbon".into());
                }
            }
            "O" if aromatic => "Oar",
            "O" if doubles == 0 && triples == 0 => "O",
            "N" if aromatic && m.h[i] == 0 && m.deg(i) == 2 => "Nar",
            "N" if aromatic => return no("a pyrrole-type aromatic nitrogen".into()),
            "N" if doubles == 0 && triples == 0 => "N",
            "S" if aromatic => "Sar",
            "S" if doubles == 0 && triples == 0 && m.deg(i) + m.h[i] as usize <= 2 => "S",
            "F" | "Cl" | "Br" | "I" if m.deg(i) == 1 && m.h[i] == 0 => match m.e(i) {
                "F" => "F",
                "Cl" => "Cl",
                "Br" => "Br",
                _ => "I",
            },
            e => return no(format!("bonds to {e} in this state")),
        };
        kind[i] = Some(t);
    }
    // Aliphatic C–F, and C–X on a carbon with several halogens, are not covered.
    for i in (0..n).filter(|&i| kind[i] == Some("C")) {
        let halogens: Vec<&str> = m.adj[i]
            .iter()
            .map(|&(j, _)| m.e(j))
            .filter(|e| matches!(*e, "F" | "Cl" | "Br" | "I"))
            .collect();
        if halogens.contains(&"F") {
            return no("an aliphatic C–F bond".into());
        }
        if halogens.len() > 1 {
            return no(format!(
                "C–{} on a carbon carrying {} halogens",
                halogens[0],
                halogens.len()
            ));
        }
    }
    let mut lwapc = 0.;
    for (i, a) in kind.iter().enumerate() {
        let Some(a) = *a else { continue };
        if m.h[i] > 0 {
            lwapc += m.h[i] as f64
                * bond_value(a, "H", B::S).ok_or_else(|| format!("no bond value for {a}–H"))?;
        }
    }
    for (k, &(i, j)) in m.ends.iter().enumerate() {
        if unit_bond[k] {
            continue;
        }
        let (Some(a), Some(b)) = (kind[i], kind[j]) else {
            return no(format!("the {}–{} bond", m.e(i), m.e(j)));
        };
        let order = m.bt(k);
        let sym = match order {
            B::S => "–",
            B::D => "=",
            B::T => "≡",
            B::A => ":",
        };
        lwapc += bond_value(a, b, order).ok_or_else(|| format!("no bond value for {a}{sym}{b}"))?;
    }
    lwapc += corrections(m, &kind);
    Ok(Henry { log_kaw: -lwapc })
}

/// Structural corrections of the bond method.
fn corrections(m: &Mol, kind: &[Option<&'static str>]) -> f64 {
    let n = m.n();
    let els = |e: &str| (0..n).filter(|&i| m.e(i) == e).count();
    let carbons = els("C");
    let cyclic = m.cyclomatic > 0;
    let mut c = 0.;
    if carbons == n {
        // Hydrocarbons.
        let aromatic = (0..n).any(|i| m.arom[i]);
        let doubles = (0..m.ends.len()).filter(|&k| m.bt(k) == B::D).count();
        let triples = (0..m.ends.len()).filter(|&k| m.bt(k) == B::T).count();
        if !aromatic && triples == 0 {
            c += match (doubles, cyclic) {
                (0, false) => -0.75,
                (0, true) => -0.28,
                (1, false) => -0.20,
                (1, true) => 0.25,
                _ => 0.,
            }
        }
    } else if carbons + els("O") == n {
        let oxygens: Vec<usize> = (0..n).filter(|&i| m.e(i) == "O").collect();
        let aliphatic_oh =
            |i: usize| m.h[i] == 1 && kind[i] == Some("O") && kind[m.adj[i][0].0] == Some("C");
        if oxygens.iter().all(|&i| aliphatic_oh(i)) {
            // Aliphatic alcohols; each additional hydroxyl group much more.
            c += -0.20 - 2.5 * (oxygens.len() as f64 - 1.)
        } else if let [o] = oxygens[..] {
            let ring = m.adj[o].iter().any(|&(_, k)| m.in_ring[k]);
            if ring && kind[o] == Some("O") && m.deg(o) == 2 {
                // Cyclic monoether.
                c += 0.90
            }
        }
    }
    c
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::model::Doc;
    fn log_h(smi: &str) -> f64 {
        let m = Mol::new(&crate::aromatic::whole_orders(&Doc::from_smiles(smi).unwrap()));
        estimate(&m).unwrap_or_else(|e| panic!("{smi}: {e}")).log_h()
    }
    fn reason(smi: &str) -> String {
        let m = Mol::new(&crate::aromatic::whole_orders(&Doc::from_smiles(smi).unwrap()));
        estimate(&m).unwrap_err()
    }
    #[test]
    fn henry_matches_experimental_constants() {
        // Experimental H at 25 °C in atm·m³/mol (Sander's compilation,
        // rounded) and the agreement the bond method is expected to reach.
        let cases = [
            ("CCO", 5.0e-6),
            ("CO", 4.6e-6),
            ("CCCCO", 8.8e-6),
            ("CCCCCC", 1.7),
            ("CCCCCCCC", 3.2),
            ("C1CCCCC1", 0.18),
            ("c1ccccc1", 5.5e-3),
            ("Cc1ccccc1", 6.6e-3),
            ("c1ccc2ccccc2c1", 4.8e-4),
            ("CCOCC", 1.23e-3),
            ("CC(C)=O", 3.5e-5),
            ("CC=O", 6.7e-5),
            ("CC(=O)OCC", 1.34e-4),
            ("CN", 1.1e-5),
            ("CCN(CC)CC", 1.4e-4),
            ("CC#N", 3.45e-5),
            ("C[N+](=O)[O-]", 2.9e-5),
            ("O=[N+]([O-])c1ccccc1", 2.4e-5),
            ("Nc1ccccc1", 1.9e-6),
            ("Oc1ccccc1", 3.3e-7),
            ("c1ccncc1", 1.1e-5),
            ("Clc1ccccc1", 3.1e-3),
            ("Brc1ccccc1", 2.1e-3),
            ("CCCCCl", 1.7e-2),
            ("C1CCOC1", 7.1e-5),
            ("C1COCCO1", 4.8e-6),
            ("CC(=O)c1ccccc1", 1.1e-5),
            ("CCCCC=C", 0.41),
            ("OCCO", 6.0e-8),
            ("CN(C)C=O", 7.4e-8),
        ];
        for (smi, h) in cases {
            let d = (log_h(smi) - f64::log10(h)).abs();
            assert!(d < 0.6, "{smi}: {} vs {}", log_h(smi), f64::log10(h));
        }
        // The acceptance case: ethanol within 0.5 of log H = −5.30.
        assert!((log_h("CCO") + 5.30).abs() < 0.5);
        // Volatility order: alkane > aromatic > ether > ketone > alcohol.
        assert!(log_h("CCCCCC") > log_h("c1ccccc1"));
        assert!(log_h("c1ccccc1") > log_h("CCOCC"));
        assert!(log_h("CCOCC") > log_h("CC(C)=O"));
        assert!(log_h("CC(C)=O") > log_h("CCO"));
    }
    #[test]
    fn henry_reports_uncovered_bonds() {
        assert!(reason("ClC(Cl)Cl").contains("halogens"));
        assert!(reason("CF").contains("C–F"));
        assert!(reason("C[Si](C)(C)C").contains("Si"));
        assert!(reason("CC=NC").contains("C=N"));
        assert!(reason("c1cc[nH]c1").contains("pyrrole"));
        assert!(reason("CP(C)C").contains("P"));
    }
    #[test]
    fn henry_text_is_labelled_estimate() {
        let m = Mol::new(&crate::aromatic::whole_orders(&Doc::from_smiles("CCO").unwrap()));
        let t = estimate(&m).unwrap().text();
        assert!(t.contains("atm·m³/mol") && t.contains("estimate") && t.contains("log H −5.2"), "{t}");
    }
}
