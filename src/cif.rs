//! CIF import (R6-6): the atoms of a crystallographic information file as
//! a structure with depth (`Atom::z`), Structure Perspective shading on.
//!
//! Reads small-molecule CIF (`_atom_site_fract_x/y/z` with the cell from
//! `_cell_length_*` and `_cell_angle_*`) and mmCIF (`_atom_site.Cartn_x/y/z`;
//! hetero groups other than water when the file has any, otherwise every
//! atom). Only the first data block is read and the asymmetric unit is
//! drawn as stored: symmetry operators are not applied. Bonds come from
//! covalent radii and are single bonds (CIF does not store bond orders).
//! The structure is turned so that its widest extent lies in the drawing
//! plane, and scaled so that the median bond has the standard length.
use crate::model::{Doc, L};
use eframe::egui::vec2;

pub type Result<T> = std::result::Result<T, String>;
/// Most atoms read.
pub const MAX_ATOMS: usize = 5000;

/// Values of a CIF line: bare words, 'quoted' and "quoted" strings.
fn words(line: &str) -> Vec<String> {
    let mut out = vec![];
    let mut chars = line.chars().peekable();
    while let Some(&c) = chars.peek() {
        if c.is_whitespace() {
            chars.next();
            continue;
        }
        if c == '#' {
            break;
        }
        if c == '\'' || c == '"' {
            chars.next();
            let mut s = String::new();
            while let Some(x) = chars.next() {
                // A quote ends the value only before white space.
                if x == c && chars.peek().is_none_or(|n| n.is_whitespace()) {
                    break;
                }
                s.push(x)
            }
            out.push(s)
        } else {
            let mut s = String::new();
            while let Some(&x) = chars.peek() {
                if x.is_whitespace() {
                    break;
                }
                s.push(x);
                chars.next();
            }
            out.push(s)
        }
    }
    out
}

/// Data items and loops of the first data block.
#[derive(Default)]
struct Block {
    items: Vec<(String, String)>,
    loops: Vec<(Vec<String>, Vec<String>)>,
}
fn norm(tag: &str) -> String {
    tag.to_ascii_lowercase().replace('.', "_")
}
fn block(text: &str) -> Result<Block> {
    // Tokens in order, a semicolon text field being one token.
    let mut toks: Vec<String> = vec![];
    let mut lines = text.lines();
    let mut blocks = 0;
    while let Some(line) = lines.next() {
        if let Some(rest) = line.strip_prefix(';') {
            let mut s = rest.to_string();
            for l in lines.by_ref() {
                if l.starts_with(';') {
                    break;
                }
                s.push('\n');
                s += l
            }
            toks.push(s);
            continue;
        }
        for w in words(line) {
            if w.to_ascii_lowercase().starts_with("data_") {
                blocks += 1;
                if blocks > 1 {
                    return finish(toks);
                }
            }
            toks.push(w)
        }
    }
    if blocks == 0 {
        return Err("Expected a CIF file (data_ block)".into());
    }
    finish(toks)
}
fn finish(toks: Vec<String>) -> Result<Block> {
    let mut b = Block::default();
    let mut i = 0;
    while i < toks.len() {
        let t = &toks[i];
        if t.eq_ignore_ascii_case("loop_") {
            i += 1;
            let mut tags = vec![];
            while i < toks.len() && toks[i].starts_with('_') {
                tags.push(norm(&toks[i]));
                i += 1
            }
            let mut vals = vec![];
            while i < toks.len() {
                let v = &toks[i];
                let lower = v.to_ascii_lowercase();
                if v.starts_with('_') || lower == "loop_" || lower.starts_with("data_") || lower.starts_with("save_") {
                    break;
                }
                vals.push(v.clone());
                i += 1
            }
            if !tags.is_empty() {
                b.loops.push((tags, vals))
            }
        } else if t.starts_with('_') {
            let v = toks.get(i + 1).cloned().unwrap_or_default();
            b.items.push((norm(t), v));
            i += 2
        } else {
            i += 1
        }
    }
    Ok(b)
}
/// "1.2345(6)" → 1.2345; "." and "?" are missing.
fn number(s: &str) -> Option<f64> {
    let s = s.split('(').next()?.trim();
    s.parse::<f64>().ok().filter(|v| v.is_finite())
}
/// Element symbol from a type symbol ("O2-", "Fe3+") or a site label
/// ("C12A", "Cl1", "H3B").
fn element(type_symbol: Option<&str>, label: &str) -> String {
    let src = type_symbol.filter(|t| !matches!(*t, "." | "?")).unwrap_or(label);
    let letters: Vec<char> = src.chars().take_while(|c| c.is_ascii_alphabetic()).collect();
    let known = |s: &str| crate::model::ELEMENTS.iter().any(|e| e.0 == s && e.1 > 0);
    if letters.len() >= 2 {
        let two: String = [letters[0].to_ascii_uppercase(), letters[1].to_ascii_lowercase()].iter().collect();
        // A site label such as "CA1" is carbon A, not calcium, unless the
        // type symbol says so.
        if known(&two) && (type_symbol.is_some() || letters[1].is_ascii_lowercase()) {
            return two;
        }
    }
    let one = letters.first().map(|c| c.to_ascii_uppercase().to_string()).unwrap_or_default();
    if known(&one) {
        one
    } else {
        "C".into()
    }
}
/// Covalent radius in Å.
fn radius(e: &str) -> f64 {
    match e {
        "H" => 0.31,
        "B" => 0.84,
        "C" => 0.76,
        "N" => 0.71,
        "O" => 0.66,
        "F" => 0.57,
        "Si" => 1.11,
        "P" => 1.07,
        "S" => 1.05,
        "Cl" => 1.02,
        "Se" => 1.2,
        "Br" => 1.2,
        "I" => 1.39,
        "As" => 1.19,
        "Ge" | "Ga" => 1.21,
        "Li" => 1.28,
        "Na" => 1.66,
        "K" => 2.03,
        "Mg" => 1.41,
        "Ca" => 1.76,
        "Al" => 1.21,
        "Ti" => 1.6,
        "Cr" | "Mn" => 1.39,
        "Fe" => 1.32,
        "Co" => 1.26,
        "Ni" => 1.24,
        "Cu" | "Hg" => 1.32,
        "Zn" => 1.22,
        "Zr" => 1.75,
        "Ru" => 1.46,
        "Rh" => 1.42,
        "Pd" | "Sn" => 1.39,
        "Ag" => 1.45,
        "Pt" | "Au" => 1.36,
        _ => 1.5,
    }
}
type P3 = [f64; 3];
fn sub(a: P3, b: P3) -> P3 {
    [a[0] - b[0], a[1] - b[1], a[2] - b[2]]
}
fn dot(a: P3, b: P3) -> f64 {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}
fn cross(a: P3, b: P3) -> P3 {
    [a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]]
}
/// Eigenvectors of a symmetric 3 × 3 matrix by Jacobi rotations, sorted by
/// decreasing eigenvalue.
#[allow(clippy::needless_range_loop)]
fn principal_axes(mut m: [[f64; 3]; 3]) -> [P3; 3] {
    let mut v = [[1., 0., 0.], [0., 1., 0.], [0., 0., 1.]];
    for _ in 0..50 {
        let (mut p, mut q, mut big) = (0, 1, 0.);
        for i in 0..3 {
            for j in i + 1..3 {
                if m[i][j].abs() > big {
                    big = m[i][j].abs();
                    p = i;
                    q = j
                }
            }
        }
        if big < 1e-12 {
            break;
        }
        let theta = 0.5 * (2. * m[p][q]).atan2(m[q][q] - m[p][p]);
        let (s, c) = theta.sin_cos();
        let mut r = [[1., 0., 0.], [0., 1., 0.], [0., 0., 1.]];
        r[p][p] = c;
        r[q][q] = c;
        r[p][q] = s;
        r[q][p] = -s;
        // m = rᵀ m r, v = v r
        let mul = |a: &[[f64; 3]; 3], b: &[[f64; 3]; 3]| {
            let mut o = [[0.; 3]; 3];
            for i in 0..3 {
                for j in 0..3 {
                    o[i][j] = (0..3).map(|k| a[i][k] * b[k][j]).sum()
                }
            }
            o
        };
        let rt = [[r[0][0], r[1][0], r[2][0]], [r[0][1], r[1][1], r[2][1]], [r[0][2], r[1][2], r[2][2]]];
        m = mul(&mul(&rt, &m), &r);
        v = mul(&v, &r);
    }
    let mut axes: Vec<(f64, P3)> = (0..3).map(|k| (m[k][k], [v[0][k], v[1][k], v[2][k]])).collect();
    axes.sort_by(|a, b| b.0.total_cmp(&a.0));
    [axes[0].1, axes[1].1, axes[2].1]
}

/// Element and Cartesian position (Å) of every atom read.
pub fn atoms(text: &str) -> Result<Vec<(String, P3)>> {
    let b = block(text)?;
    let item = |k: &str| b.items.iter().find(|i| i.0 == k).and_then(|i| number(&i.1));
    let site = b
        .loops
        .iter()
        .find(|l| l.0.iter().any(|t| t.starts_with("_atom_site_fract_") || t.starts_with("_atom_site_cartn_")))
        .ok_or("The CIF has no atom sites")?;
    let (tags, vals) = site;
    let col = |name: &str| tags.iter().position(|t| t == name);
    let n = tags.len();
    if vals.len() % n != 0 {
        return Err("The atom site loop is incomplete".into());
    }
    let label = col("_atom_site_label").or(col("_atom_site_label_atom_id"));
    let symbol = col("_atom_site_type_symbol");
    let group = col("_atom_site_group_pdb");
    let residue = col("_atom_site_label_comp_id");
    let disorder = col("_atom_site_disorder_group");
    let cart = [col("_atom_site_cartn_x"), col("_atom_site_cartn_y"), col("_atom_site_cartn_z")];
    let frac = [col("_atom_site_fract_x"), col("_atom_site_fract_y"), col("_atom_site_fract_z")];
    // Fractional to Cartesian.
    let to_cart: Option<Box<dyn Fn(P3) -> P3>> = if cart.iter().all(Option::is_some) {
        None
    } else if frac.iter().all(Option::is_some) {
        let (a, bb, c) = (
            item("_cell_length_a").ok_or("Missing _cell_length_a")?,
            item("_cell_length_b").ok_or("Missing _cell_length_b")?,
            item("_cell_length_c").ok_or("Missing _cell_length_c")?,
        );
        let deg = |k: &str| item(k).unwrap_or(90.).to_radians();
        let (al, be, ga) = (deg("_cell_angle_alpha"), deg("_cell_angle_beta"), deg("_cell_angle_gamma"));
        let cy = c * (al.cos() - be.cos() * ga.cos()) / ga.sin();
        let cz2 = c * c - (c * be.cos()).powi(2) - cy * cy;
        if !(a > 0. && bb > 0. && c > 0. && cz2 > 0. && ga.sin().abs() > 1e-6) {
            return Err("The unit cell is not valid".into());
        }
        let cz = cz2.sqrt();
        let m = [[a, bb * ga.cos(), c * be.cos()], [0., bb * ga.sin(), cy], [0., 0., cz]];
        Some(Box::new(move |f: P3| {
            [
                m[0][0] * f[0] + m[0][1] * f[1] + m[0][2] * f[2],
                m[1][1] * f[1] + m[1][2] * f[2],
                m[2][2] * f[2],
            ]
        }))
    } else {
        return Err("The atom sites have no coordinates".into());
    };
    let rows: Vec<&[String]> = vals.chunks_exact(n).collect();
    // mmCIF: hetero groups (not water) when there are any.
    let het = group.is_some_and(|g| {
        rows.iter().any(|r| r[g] == "HETATM" && residue.is_none_or(|k| !matches!(r[k].as_str(), "HOH" | "WAT" | "DOD")))
    });
    let mut out = vec![];
    for r in rows {
        if het {
            let g = group.unwrap_or(0);
            if r[g] != "HETATM" || residue.is_some_and(|k| matches!(r[k].as_str(), "HOH" | "WAT" | "DOD")) {
                continue;
            }
        }
        // The second component of a disordered site is left out.
        if disorder.is_some_and(|k| number(&r[k]).is_some_and(|v| v >= 2.)) {
            continue;
        }
        let get = |c: [Option<usize>; 3]| -> Option<P3> {
            Some([number(&r[c[0]?])?, number(&r[c[1]?])?, number(&r[c[2]?])?])
        };
        let pos = match &to_cart {
            None => get(cart),
            Some(f) => get(frac).map(f),
        };
        let Some(pos) = pos else { continue };
        let lab = label.map_or("", |k| r[k].as_str());
        out.push((element(symbol.map(|k| r[k].as_str()), lab), pos));
        if out.len() > MAX_ATOMS {
            return Err(format!("The CIF has more than {MAX_ATOMS} atoms"));
        }
    }
    if out.is_empty() {
        return Err("The CIF has no readable atom sites".into());
    }
    Ok(out)
}

/// A drawing of the atoms of a CIF file, in perspective.
pub fn read(text: &str) -> crate::files::Result<Doc> {
    let atoms = atoms(text)?;
    let n = atoms.len();
    // Bonds from covalent radii.
    let mut bonds = vec![];
    for i in 0..n {
        for j in i + 1..n {
            let d = sub(atoms[i].1, atoms[j].1);
            let r = dot(d, d).sqrt();
            let max = radius(&atoms[i].0) + radius(&atoms[j].0) + 0.4;
            if r > 0.4 && r <= max && !(atoms[i].0 == "H" && atoms[j].0 == "H") {
                bonds.push((i, j, r))
            }
        }
    }
    // Principal axes: the widest extent in the drawing plane.
    let c = atoms.iter().fold([0.; 3], |s, a| [s[0] + a.1[0], s[1] + a.1[1], s[2] + a.1[2]]);
    let c = [c[0] / n as f64, c[1] / n as f64, c[2] / n as f64];
    let mut m = [[0.; 3]; 3];
    for a in &atoms {
        let d = sub(a.1, c);
        for (i, row) in m.iter_mut().enumerate() {
            for (j, v) in row.iter_mut().enumerate() {
                *v += d[i] * d[j]
            }
        }
    }
    let [e1, e2, _] = principal_axes(m);
    let e3 = cross(e1, e2);
    let mut lengths: Vec<f64> = bonds.iter().filter(|b| atoms[b.0].0 != "H" && atoms[b.1].0 != "H").map(|b| b.2).collect();
    if lengths.is_empty() {
        lengths = bonds.iter().map(|b| b.2).collect()
    }
    lengths.sort_by(f64::total_cmp);
    let median = lengths.get(lengths.len() / 2).copied().unwrap_or(1.5);
    let k = f64::from(L) / median.max(0.5);
    let mut d = crate::docstyle::new_doc();
    for (e, p) in &atoms {
        let r = sub(*p, c);
        // Screen y points down; z is positive away from the viewer.
        let i = d.add(vec2((dot(r, e1) * k) as f32, (-dot(r, e2) * k) as f32), e);
        d.atoms[i].z = (-dot(r, e3) * k) as f32;
    }
    for (i, j, _) in bonds {
        d.link(i, j, 1)
    }
    d.depth_cue = true;
    Ok(d)
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Ethanol in a made-up orthorhombic cell (coordinates from an ideal
    /// geometry, written for this test).
    const ETHANOL: &str = "data_test\n_cell_length_a 10.000(2)\n_cell_length_b 10\n_cell_length_c 10\n\
        _cell_angle_alpha 90\n_cell_angle_beta 90\n_cell_angle_gamma 90\nloop_\n_atom_site_label\n\
        _atom_site_type_symbol\n_atom_site_fract_x\n_atom_site_fract_y\n_atom_site_fract_z\n\
        C1 C 0.1000 0.1000 0.1000\nC2 C 0.2540 0.1000 0.1000\nO1 O 0.3010 0.2340 0.1000\n\
        H1 H 0.3990 0.2340 0.1000\n";

    #[test]
    fn ethanol_reads_with_depth_and_bonds() {
        let d = read(ETHANOL).unwrap();
        assert_eq!(d.atoms.len(), 4);
        let els: Vec<&str> = d.atoms.iter().map(|a| a.e.as_str()).collect();
        assert_eq!(els, ["C", "C", "O", "H"]);
        assert_eq!(d.bonds.len(), 3);
        assert!(d.depth_cue);
        // Median heavy-atom bond scaled to the standard length.
        let len = |b: &crate::model::Bond| (d.atoms[b.0].p - d.atoms[b.1].p).length();
        let mut ls: Vec<f32> = d.bonds.iter().filter(|b| d.atoms[b.0].e != "H" && d.atoms[b.1].e != "H").map(len).collect();
        ls.sort_by(f32::total_cmp);
        assert!((ls[ls.len() / 2] - L).abs() < 1.);
    }

    #[test]
    fn labels_quotes_and_mmcif() {
        assert_eq!(element(None, "Cl1"), "Cl");
        assert_eq!(element(None, "CA1"), "C");
        assert_eq!(element(Some("Ca2+"), "CA1"), "Ca");
        assert_eq!(element(Some("O2-"), "O1"), "O");
        assert_eq!(words("a 'b c' \"d'e\" f # g"), ["a", "b c", "d'e", "f"]);
        let mm = "data_x\nloop_\n_atom_site.group_PDB\n_atom_site.type_symbol\n_atom_site.label_atom_id\n\
                  _atom_site.label_comp_id\n_atom_site.Cartn_x\n_atom_site.Cartn_y\n_atom_site.Cartn_z\n\
                  ATOM N N ALA 0 0 0\nHETATM C C1 LIG 10 0 0\nHETATM O O1 LIG 11.2 0 0\nHETATM O O HOH 20 0 0\n";
        let a = atoms(mm).unwrap();
        assert_eq!(a.iter().map(|x| x.0.as_str()).collect::<Vec<_>>(), ["C", "O"]);
        assert!(read("hello").is_err());
        assert!(read("data_x\n_cell_length_a 5\n").is_err());
    }
}
