//! Generated template palettes added in R4-4: more bicyclics, conformers and
//! stereocentres, hexoses (Haworth and Fischer), polyhedra and amino acid
//! side chains, plus the annotations shown as template tooltips.
//!
//! Everything is built from coordinates or SMILES here; no template data is
//! copied from other programs.
use crate::model::*;
use eframe::egui::{vec2, Vec2};

type Entry = (String, Doc);

/// Annotation (tooltip text) of a built-in template.
pub fn note(name: &str) -> Option<&'static str> {
    Some(match name {
        "Norbornane" => "Bicyclo[2.2.1]heptane",
        "Bicyclo[2.2.2]octane" => "Three two-carbon bridges",
        "Bicyclo[3.3.1]nonane" => "Adamantane less one methylene bridge",
        "Bicyclo[3.2.1]octane" => "The tropane skeleton",
        "Pinane" => "2,6,6-Trimethylbicyclo[3.1.1]heptane",
        "Camphor" => "1,7,7-Trimethylbicyclo[2.2.1]heptan-2-one",
        "Tropane" => "8-Methyl-8-azabicyclo[3.2.1]octane",
        "Adamantane" => "Tricyclo[3.3.1.1³,⁷]decane",
        "Cubane" => "Pentacyclo[4.2.0.0²,⁵.0³,⁸.0⁴,⁷]octane",
        "Decalin" => "Bicyclo[4.4.0]decane",
        "Hydrindane" => "Bicyclo[4.3.0]nonane",
        "Spiro[4.5]decane" => "Spiro ring junction at one atom",
        "Tetrahedrane" => "Tricyclo[1.1.0.0²,⁴]butane",
        "Prismane" => "Triangular prism, C6H6 valence isomer of benzene",
        "Pentaprismane" => "Pentagonal prism (Schlegel diagram)",
        "Dodecahedrane" => "C20H20 (Schlegel diagram)",
        "Chair 1" | "Chair 2" => "Cyclohexane chair, two orientations",
        "Boat" => "Cyclohexane boat",
        "Twist boat" => "Cyclohexane twist boat",
        "Half-chair" => "Cyclohexene half-chair",
        "Envelope" => "Cyclopentane envelope",
        "Sawhorse ethane" => "Staggered ethane in sawhorse projection",
        "Fischer cross" => "Fischer projection: horizontal bonds point toward the viewer",
        "Wedge/hash pair" => "Tetrahedral centre with one wedge and one hash",
        "α-D-Glucopyranose" => "Haworth projection, anomeric OH down",
        "β-D-Glucopyranose" => "Haworth projection, anomeric OH up",
        "α-D-Galactopyranose" => "Haworth projection, C4 epimer of glucose",
        "α-D-Mannopyranose" => "Haworth projection, C2 epimer of glucose",
        "β-D-Fructofuranose" => "Haworth projection of the furanose",
        "D-Glucose (Fischer)" => "Open chain, Fischer projection",
        "D-Galactose (Fischer)" => "Open chain, Fischer projection",
        "D-Mannose (Fischer)" => "Open chain, Fischer projection",
        "D-Fructose (Fischer)" => "Open-chain ketohexose, Fischer projection",
        "Chair glucose" => "β-D-Glucopyranose, all substituents equatorial",
        _ => return None,
    })
}

/// A Doc from coordinates in bond-length units (y down) and bonds.
fn sketch(atoms: &[(&str, f32, f32)], bonds: &[(usize, usize, u8)]) -> Doc {
    let mut d = Doc::default();
    for &(e, x, y) in atoms {
        d.add(vec2(x, y) * L, e);
    }
    for &(a, b, k) in bonds {
        d.link(a, b, k)
    }
    d
}

/// The Clean Up cage depictions (`crate::cage`) as carbon skeletons.
pub fn cage_doc(name: &str) -> Option<Doc> {
    let c = crate::cage::CAGES.iter().find(|c| c.name == name)?;
    let mut d = Doc::default();
    for &(x, y) in c.points {
        d.add(vec2(x, y) * L, "C");
    }
    for &(a, b) in c.edges {
        d.link(a as usize, b as usize, 1)
    }
    Some(d)
}

/// `d` with atom `i` relabelled and/or substituents added along `dirs`.
fn sprout(d: &mut Doc, i: usize, e: &str, dir: Vec2, kind: u8) -> usize {
    let p = d.atoms[i].p + dir * L;
    let j = d.add(p, e);
    d.link(i, j, kind);
    j
}

pub fn extra_bicyclics() -> Vec<Entry> {
    let mut out = vec![];
    for (name, cage) in [
        ("Bicyclo[3.3.1]nonane", "bicyclo[3.3.1]nonane"),
        ("Bicyclo[3.2.1]octane", "bicyclo[3.2.1]octane"),
    ] {
        if let Some(d) = cage_doc(cage) {
            out.push((name.to_string(), d))
        }
    }
    // Pinane: bicyclo[3.1.1] with the gem-dimethyl on the outer one-atom
    // bridge and a methyl next to a bridgehead.
    if let Some(mut d) = cage_doc("bicyclo[3.1.1]heptane") {
        sprout(&mut d, 1, "C", vec2(-0.5, -0.866), 1);
        sprout(&mut d, 1, "C", vec2(0.5, -0.866), 1);
        sprout(&mut d, 3, "C", vec2(0.866, 0.5), 1);
        out.push(("Pinane".into(), d))
    }
    // Camphor: norbornane with a 2-one, a bridgehead methyl and the
    // gem-dimethyl bridge.
    if let Some(mut d) = cage_doc("bicyclo[2.2.1]heptane") {
        sprout(&mut d, 1, "O", vec2(-0.5, -0.866), 2);
        sprout(&mut d, 0, "C", vec2(-1., 0.), 1);
        // Gem-dimethyl on the bridge, drawn into the lower half of the ring.
        d.atoms[6].p = vec2(0., -0.35) * L;
        sprout(&mut d, 6, "C", vec2(-0.45, 0.75), 1);
        sprout(&mut d, 6, "C", vec2(0.45, 0.75), 1);
        out.push(("Camphor".into(), d))
    }
    // Tropane: N-methyl bridge of bicyclo[3.2.1]octane.
    if let Some(mut d) = cage_doc("bicyclo[3.2.1]octane") {
        d.atoms[7].e = "N".into();
        sprout(&mut d, 7, "C", vec2(0., 0.8), 1);
        out.push(("Tropane".into(), d))
    }
    for (name, cage) in [("Adamantane", "adamantane"), ("Cubane", "cubane")] {
        if let Some(d) = cage_doc(cage) {
            out.push((name.to_string(), d))
        }
    }
    out
}

/// Projected ring conformer of `n` atoms; `z` is each atom's height above
/// the mean plane (bond-length units).
fn puckered(z: &[f32], bonds_kind: &[(usize, usize, u8)]) -> Doc {
    let n = z.len();
    let tilt = 22f32.to_radians();
    let r = 0.5 / (std::f32::consts::PI / n as f32).sin() * 1.15;
    let mut d = Doc::default();
    for (k, h) in z.iter().enumerate() {
        let th = k as f32 * std::f32::consts::TAU / n as f32;
        d.add(vec2(th.cos() * r, -(h * tilt.cos() + th.sin() * r * tilt.sin())) * L, "C");
    }
    for k in 0..n {
        let kind = bonds_kind
            .iter()
            .find(|b| (b.0, b.1) == (k, (k + 1) % n))
            .map_or(1, |b| b.2);
        d.link(k, (k + 1) % n, kind)
    }
    d
}

pub fn extra_conformers() -> Vec<Entry> {
    let h = 0.3;
    vec![
        ("Half-chair".into(), puckered(&[h, -h, 0., 0., 0., 0.], &[(2, 3, 2)])),
        ("Envelope".into(), puckered(&[2. * h, 0., 0., 0., 0.], &[])),
        ("Chair glucose".into(), chair_glucose()),
    ]
}

/// β-D-glucopyranose on a chair with every substituent equatorial.
fn chair_glucose() -> Doc {
    let mut d = crate::rings::chair_doc(1, L);
    // Ring oxygen at position 0; the remaining substituents point outward.
    d.atoms[0].e = "O".into();
    let c: Vec<Vec2> = d.atoms.iter().map(|a| a.p).collect();
    let mid = c.iter().fold(Vec2::ZERO, |s, p| s + *p) / c.len() as f32;
    for (k, &at) in c.iter().enumerate().skip(1) {
        let out = (at - mid).normalized();
        let e = if k == 5 { "C" } else { "O" };
        let j = sprout(&mut d, k, e, out, 1);
        if k == 5 {
            sprout(&mut d, j, "O", vec2(out.x.signum() * 0.866, -0.5), 1);
        }
    }
    d
}

pub fn extra_stereo() -> Vec<Entry> {
    let star = |e: &str, k: u8| {
        let mut d = Doc::default();
        d.add(Vec2::ZERO, "*");
        d.add(vec2(L * 0.866, L * 0.5), e);
        d.link(0, 1, k);
        d
    };
    let fischer = sketch(
        &[("C", 0., 0.), ("C", 0., -1.), ("C", 0., 1.), ("C", -1., 0.), ("C", 1., 0.)],
        &[(0, 1, 1), (0, 2, 1), (0, 3, 1), (0, 4, 1)],
    );
    let pair = sketch(
        &[("C", 0., 0.), ("C", -0.866, 0.5), ("C", 0.866, 0.5), ("C", -0.3, -0.95), ("C", 0.3, -0.95)],
        &[(0, 1, 1), (0, 2, 1), (0, 3, 4), (0, 4, 5)],
    );
    vec![
        ("Wedged NH2".into(), star("N", 4)),
        ("Hashed NH2".into(), star("N", 5)),
        ("Bold bond".into(), star("C", 8)),
        ("Wavy bond".into(), star("C", 7)),
        ("Fischer cross".into(), fischer),
        ("Wedge/hash pair".into(), pair),
    ]
}

/// Haworth pyranose: ring O at the back right; `up[k]` says whether the OH
/// on ring carbon C(k+1) (C1..C4) points up. C5 carries CH2OH up (D series).
fn haworth_pyranose(up: [bool; 4]) -> Doc {
    // Ring order: O5, C1, C2, C3, C4, C5.
    let mut d = sketch(
        &[
            ("O", 0.55, -0.45),
            ("C", 1.15, 0.05),
            ("C", 0.55, 0.55),
            ("C", -0.55, 0.55),
            ("C", -1.15, 0.05),
            ("C", -0.55, -0.45),
        ],
        // The front edge C1-C2-C3-C4 is drawn bold, as in a Haworth view.
        &[(0, 1, 1), (1, 2, 8), (2, 3, 8), (3, 4, 8), (4, 5, 1), (5, 0, 1)],
    );
    for (k, &u) in up.iter().enumerate() {
        let dir = if u { vec2(0., -0.8) } else { vec2(0., 0.8) };
        sprout(&mut d, k + 1, "O", dir, 1);
    }
    let c6 = sprout(&mut d, 5, "C", vec2(0., -0.8), 1);
    sprout(&mut d, c6, "O", vec2(-0.7, -0.45), 1);
    d
}

/// Haworth furanose of fructose: ring O at the back.
fn haworth_fructofuranose() -> Doc {
    // Ring order: O5, C2, C3, C4, C5.
    let mut d = sketch(
        &[("O", 0., -0.55), ("C", 0.95, -0.05), ("C", 0.6, 0.75), ("C", -0.6, 0.75), ("C", -0.95, -0.05)],
        &[(0, 1, 1), (1, 2, 8), (2, 3, 8), (3, 4, 8), (4, 0, 1)],
    );
    // β: anomeric OH up, C1 (CH2OH) down; C3 OH up, C4 OH down; C6 up.
    sprout(&mut d, 1, "O", vec2(0., -0.8), 1);
    let c1 = sprout(&mut d, 1, "C", vec2(0.35, 0.75), 1);
    sprout(&mut d, c1, "O", vec2(0.866, 0.5), 1);
    sprout(&mut d, 2, "O", vec2(0., -0.8), 1);
    sprout(&mut d, 3, "O", vec2(0., 0.8), 1);
    let c6 = sprout(&mut d, 4, "C", vec2(0., -0.8), 1);
    sprout(&mut d, c6, "O", vec2(-0.7, -0.45), 1);
    d
}

/// Open-chain Fischer projection C1 (top) to C6; `right[k]` puts the OH of
/// C(k+2) on the right. `keto` makes C2 a ketone (fructose).
fn fischer(right: &[bool], keto: bool) -> Doc {
    let mut d = Doc::default();
    let n = 6;
    for k in 0..n {
        d.add(vec2(0., k as f32) * L, "C");
        if k > 0 {
            d.link(k - 1, k, 1)
        }
    }
    if keto {
        // C1 CH2OH, C2=O.
        sprout(&mut d, 0, "O", vec2(0.866, -0.5), 1);
        sprout(&mut d, 1, "O", vec2(1., 0.), 2);
    } else {
        sprout(&mut d, 0, "O", vec2(0.866, -0.5), 2);
    }
    let first = if keto { 2 } else { 1 };
    for (k, &r) in right.iter().enumerate() {
        sprout(&mut d, first + k, "O", vec2(if r { 1. } else { -1. }, 0.), 1);
    }
    sprout(&mut d, n - 1, "O", vec2(0.866, 0.5), 1);
    d
}

pub fn hexoses() -> Vec<Entry> {
    vec![
        ("α-D-Glucopyranose".into(), haworth_pyranose([false, false, true, false])),
        ("β-D-Glucopyranose".into(), haworth_pyranose([true, false, true, false])),
        ("α-D-Galactopyranose".into(), haworth_pyranose([false, false, true, true])),
        ("α-D-Mannopyranose".into(), haworth_pyranose([false, true, true, false])),
        ("β-D-Fructofuranose".into(), haworth_fructofuranose()),
        ("D-Glucose (Fischer)".into(), fischer(&[true, false, true, true], false)),
        ("D-Galactose (Fischer)".into(), fischer(&[true, false, false, true], false)),
        ("D-Mannose (Fischer)".into(), fischer(&[false, false, true, true], false)),
        ("D-Fructose (Fischer)".into(), fischer(&[false, true, true], true)),
    ]
}

/// Prism of two concentric `n`-gons (Schlegel diagram).
fn prism(n: usize, outer: f32, inner: f32) -> Doc {
    let mut d = Doc::default();
    let tau = std::f32::consts::TAU;
    for r in [outer, inner] {
        for k in 0..n {
            let a = -std::f32::consts::FRAC_PI_2 + tau * k as f32 / n as f32;
            d.add(Vec2::angled(a) * r * L, "C");
        }
    }
    for k in 0..n {
        d.link(k, (k + 1) % n, 1);
        d.link(n + k, n + (k + 1) % n, 1);
        d.link(k, n + k, 1)
    }
    d
}

/// Dodecahedrane as a Schlegel diagram: outer pentagon, a ring of ten and
/// an inner pentagon.
fn dodecahedrane() -> Doc {
    let mut d = Doc::default();
    let tau = std::f32::consts::TAU;
    let at = |r: f32, k: f32, n: f32| Vec2::angled(-std::f32::consts::FRAC_PI_2 + tau * k / n) * r * L;
    for k in 0..5 {
        d.add(at(2.4, k as f32, 5.), "C");
    }
    for k in 0..10 {
        // Even members sit under the outer vertices, odd ones between.
        let r = if k % 2 == 0 { 1.55 } else { 1.25 };
        d.add(at(r, k as f32 * 0.5, 5.), "C");
    }
    for k in 0..5 {
        d.add(at(0.75, k as f32 + 0.5, 5.), "C");
    }
    for k in 0..5 {
        d.link(k, (k + 1) % 5, 1);
        d.link(k, 5 + 2 * k, 1);
        d.link(15 + k, 15 + (k + 1) % 5, 1);
        d.link(5 + 2 * k + 1, 15 + k, 1);
    }
    for k in 0..10 {
        d.link(5 + k, 5 + (k + 1) % 10, 1)
    }
    d
}

pub fn polyhedra() -> Vec<Entry> {
    let tetra = sketch(
        &[("C", 0., -1.), ("C", -0.95, 0.55), ("C", 0.95, 0.55), ("C", 0.1, 0.05)],
        &[(0, 1, 1), (1, 2, 1), (2, 0, 1), (3, 0, 1), (3, 1, 1), (3, 2, 1)],
    );
    let mut out = vec![("Tetrahedrane".to_string(), tetra), ("Prismane".into(), prism(3, 1.25, 0.45))];
    if let Some(c) = cage_doc("cubane") {
        out.push(("Cubane".into(), c))
    }
    out.push(("Pentaprismane".into(), prism(5, 1.5, 0.8)));
    out.push(("Dodecahedrane".into(), dodecahedrane()));
    out
}

/// Side chains with a star at the alpha carbon (Gly and Pro have none).
pub fn side_chains() -> Vec<Entry> {
    [
        ("Ala", "*C"),
        ("Val", "*C(C)C"),
        ("Leu", "*CC(C)C"),
        ("Ile", "*C(C)CC"),
        ("Phe", "*Cc1ccccc1"),
        ("Trp", "*Cc1c[nH]c2ccccc12"),
        ("Met", "*CCSC"),
        ("Ser", "*CO"),
        ("Thr", "*C(C)O"),
        ("Cys", "*CS"),
        ("Tyr", "*Cc1ccc(O)cc1"),
        ("Asn", "*CC(N)=O"),
        ("Gln", "*CCC(N)=O"),
        ("Asp", "*CC(=O)O"),
        ("Glu", "*CCC(=O)O"),
        ("Lys", "*CCCCN"),
        ("Arg", "*CCCNC(N)=N"),
        ("His", "*Cc1c[nH]cn1"),
    ]
    .iter()
    .filter_map(|(n, s)| Doc::from_smiles(s).ok().map(|d| (n.to_string(), d)))
    .collect()
}

#[cfg(test)]
mod tests {
    use super::*;

    fn formula(e: &[Entry], name: &str) -> String {
        e.iter().find(|x| x.0 == name).unwrap().1.summary().0
    }

    #[test]
    fn generated_sets_have_the_right_formulas() {
        let b = extra_bicyclics();
        assert_eq!(formula(&b, "Bicyclo[3.3.1]nonane"), "C9H16");
        assert_eq!(formula(&b, "Bicyclo[3.2.1]octane"), "C8H14");
        assert_eq!(formula(&b, "Pinane"), "C10H18");
        assert_eq!(formula(&b, "Camphor"), "C10H16O");
        assert_eq!(formula(&b, "Tropane"), "C8H15N");
        assert_eq!(formula(&b, "Adamantane"), "C10H16");
        assert_eq!(formula(&b, "Cubane"), "C8H8");
        let h = hexoses();
        for name in [
            "α-D-Glucopyranose",
            "β-D-Glucopyranose",
            "α-D-Galactopyranose",
            "α-D-Mannopyranose",
            "β-D-Fructofuranose",
            "D-Glucose (Fischer)",
            "D-Galactose (Fischer)",
            "D-Mannose (Fischer)",
            "D-Fructose (Fischer)",
        ] {
            assert_eq!(formula(&h, name), "C6H12O6", "{name}");
        }
        assert_eq!(formula(&extra_conformers(), "Chair glucose"), "C6H12O6");
        assert_eq!(formula(&extra_conformers(), "Half-chair"), "C6H10");
        assert_eq!(formula(&extra_conformers(), "Envelope"), "C5H10");
        let p = polyhedra();
        assert_eq!(formula(&p, "Tetrahedrane"), "C4H4");
        assert_eq!(formula(&p, "Prismane"), "C6H6");
        assert_eq!(formula(&p, "Pentaprismane"), "C10H10");
        assert_eq!(formula(&p, "Dodecahedrane"), "C20H20");
        let dd = &p.iter().find(|x| x.0 == "Dodecahedrane").unwrap().1;
        assert_eq!(dd.bonds.len(), 30);
        assert!((0..20).all(|i| dd.bonds.iter().filter(|b| b.0 == i || b.1 == i).count() == 3));
        let s = side_chains();
        assert_eq!(s.len(), 18);
        assert!(s.iter().all(|(_, d)| d.atoms.iter().filter(|a| a.e == "*").count() == 1));
        // Galactose and glucose differ at C4 only (an up/down flip).
        assert_ne!(
            h.iter().find(|x| x.0 == "α-D-Galactopyranose").unwrap().1,
            h.iter().find(|x| x.0 == "α-D-Glucopyranose").unwrap().1
        );
    }

    #[test]
    fn notes_cover_the_named_templates() {
        for name in ["Norbornane", "Camphor", "Tropane", "Cubane", "Dodecahedrane", "β-D-Glucopyranose"] {
            assert!(note(name).is_some(), "{name}");
        }
        assert_eq!(note("Benzene"), None);
    }
}
