//! Shared exchange tables: how every bond kind (contract C1) and its display
//! data map to CDXML/CDX, MDL Molfile and SMILES, plus autoscaling of pasted
//! or inserted drawings.
use crate::{files::Result, model::*};
use emath::Vec2 as V;

/// CDXML bond attributes for a bond kind: (`Order`, `Display`, `Display2`).
/// An empty string means the attribute is omitted (its default applies).
pub fn cdxml_bond(k: u8) -> (&'static str, &'static str, &'static str) {
    match k {
        2 => ("2", "", ""),
        3 => ("3", "", ""),
        4 => ("", "WedgeBegin", ""),
        5 => ("", "WedgedHashBegin", ""),
        6 => ("", "Dash", ""),
        7 => ("", "Wavy", ""),
        8 => ("", "Bold", ""),
        9 => ("", "Hash", ""),
        10 => ("4", "", ""),
        11 => ("2", "Bold", ""),
        12 => ("1.5", "", "Dash"),
        13 => ("1.5", "Dash", "Dash"),
        14 => ("dative", "", ""),
        15 => ("", "HollowWedgeBegin", ""),
        16 => ("", "WedgeBegin", "Bold"),
        17 => ("hydrogen", "", ""),
        18 => ("2", "Wavy", ""),
        _ => ("", "", ""),
    }
}

/// Bond kind for CDXML/CDX attributes. The flag is true when the stored
/// begin/end atoms must be swapped (`…End` wedge displays).
pub fn bond_kind(order: &str, display: &str, display2: &str) -> Result<(u8, bool)> {
    let order = if order.is_empty() { "1" } else { order };
    let display = if display.is_empty() { "Solid" } else { display };
    let reverse = display.ends_with("End");
    let base = display.trim_end_matches("Begin").trim_end_matches("End");
    let k = match (order, base) {
        ("1", "Solid") => 1,
        ("1", "Wedge") if display2 == "Bold" => 16,
        ("1", "Wedge") => 4,
        ("1", "WedgedHash") => 5,
        ("1", "Dash" | "DashDot") => 6,
        ("1", "Wavy" | "WavyWedge") => 7,
        ("1", "Bold") => 8,
        ("1", "Hash") => 9,
        ("1", "HollowWedge") => 15,
        ("1", "Dot") => 17,
        ("2", "Bold") => 11,
        ("2", "Wavy") => 18,
        ("2", _) => 2,
        ("3", _) => 3,
        ("4", _) => 10,
        ("1.5", "Dash") => 13,
        ("1.5", _) => 12,
        ("dative", _) => 14,
        ("hydrogen" | "0.5", _) => 17,
        _ => {
            return Err(format!(
                "Unsupported bond order {order} with display {display}"
            ))
        }
    };
    Ok((k, reverse))
}

/// CDX binary bond order bits (kCDXProp_Bond_Order) for a CDXML order string.
pub fn cdx_order(order: &str) -> u16 {
    match order {
        "2" => 0x0002,
        "3" => 0x0004,
        "4" => 0x0008,
        "1.5" => 0x0080,
        "dative" => 0x1000,
        "hydrogen" => 0x4000,
        _ => 0x0001,
    }
}
pub fn cdx_order_name(bits: u16) -> Result<&'static str> {
    Ok(match bits {
        0x0001 => "1",
        0x0002 => "2",
        0x0004 => "3",
        0x0008 => "4",
        0x0040 => "0.5",
        0x0080 => "1.5",
        0x1000 => "dative",
        0x4000 => "hydrogen",
        _ => return Err("Unsupported CDX bond order".into()),
    })
}
/// CDX bond display values, in enumeration order.
pub const CDX_DISPLAY: [&str; 15] = [
    "Solid",
    "Dash",
    "Hash",
    "WedgedHashBegin",
    "WedgedHashEnd",
    "Bold",
    "WedgeBegin",
    "WedgeEnd",
    "Wavy",
    "HollowWedgeBegin",
    "HollowWedgeEnd",
    "WavyWedgeBegin",
    "WavyWedgeEnd",
    "Dot",
    "DashDot",
];
pub fn cdx_display(name: &str) -> u16 {
    CDX_DISPLAY.iter().position(|d| *d == name).unwrap_or(0) as u16
}

/// CDXML `DoublePosition` value for an explicit double-bond position.
pub fn double_pos_name(p: DoublePos) -> Option<&'static str> {
    match p {
        DoublePos::Auto => None,
        DoublePos::Left => Some("Left"),
        DoublePos::Right => Some("Right"),
        DoublePos::Center => Some("Center"),
    }
}
pub fn double_pos(name: &str) -> DoublePos {
    match name {
        "Left" => DoublePos::Left,
        "Right" => DoublePos::Right,
        "Center" => DoublePos::Center,
        _ => DoublePos::Auto,
    }
}
/// CDX `DoublePosition` (user-set values carry 0x0100).
pub fn cdx_double_pos(p: DoublePos) -> Option<u16> {
    match p {
        DoublePos::Auto => None,
        DoublePos::Center => Some(0x0100),
        DoublePos::Right => Some(0x0101),
        DoublePos::Left => Some(0x0102),
    }
}
pub fn cdx_double_pos_value(v: u16) -> DoublePos {
    if v & 0x0100 == 0 {
        return DoublePos::Auto;
    }
    match v & 0xff {
        0 => DoublePos::Center,
        1 => DoublePos::Right,
        2 => DoublePos::Left,
        _ => DoublePos::Auto,
    }
}

/// Stacking value written as CDXML `Z` / CDX `ZOrder`: bonds drawn later sit
/// higher, and a bond brought to the front sits above all others.
pub fn z_order(d: &Doc, i: usize) -> usize {
    i + 1 + if d.meta(i).front { d.bonds.len() } else { 0 }
}
/// Restores `front` flags from imported stacking values so that, at every
/// crossing, the bond with the higher Z is drawn continuous.
pub fn apply_z(d: &mut Doc, z: &[Option<i64>]) {
    if z.iter().all(Option::is_none) {
        return;
    }
    let zz = |i: usize| z.get(i).copied().flatten().unwrap_or(i as i64);
    let mut pairs = vec![];
    for i in 0..d.bonds.len() {
        for j in crate::bonds::crossing(d, i) {
            if i < j {
                pairs.push((i, j))
            }
        }
    }
    for _ in 0..4 {
        let mut changed = false;
        for &(i, j) in &pairs {
            let (fi, fj) = (d.meta(i).front, d.meta(j).front);
            // Effective front bond: the lower index only wins when it alone is flagged.
            let lower_wins = fi && !fj;
            let want_lower = zz(i) > zz(j);
            if want_lower && !lower_wins {
                d.meta_mut(i).front = true;
                if fj {
                    d.meta_mut(j).front = false
                }
                changed = true
            } else if !want_lower && lower_wins {
                d.meta_mut(j).front = true;
                changed = true
            }
        }
        if !changed {
            break;
        }
    }
}

/// MDL V2000 bond (type, stereo) for a bond kind, and whether the kind is
/// only approximated. Query bonds are not handled here.
pub fn mol_bond(k: u8) -> (u8, u8, bool) {
    match k {
        1 => (1, 0, false),
        2 => (2, 0, false),
        3 => (3, 0, false),
        4 => (1, 1, false),
        5 => (1, 6, false),
        7 => (1, 4, false),
        13 => (4, 0, false),
        14 => (9, 0, false),
        17 => (10, 0, false),
        18 => (2, 3, false),
        // Nearest equivalents.
        6 | 8 | 9 => (1, 0, true),
        10 => (3, 0, true),
        11 => (2, 0, true),
        12 => (4, 0, true),
        15 | 16 => (1, 1, true),
        _ => (1, 0, true),
    }
}
/// Bond kind for an MDL bond type and stereo value.
pub fn mol_kind(ty: usize, stereo: usize) -> Result<u8> {
    Ok(match (ty, stereo) {
        (1, 1) => 4,
        (1, 6) => 5,
        (1, 4) => 7,
        (2, 3) => 18,
        (t @ 1..=3, 0) => t as u8,
        (2, _) => 2,
        (4, 0) => 13,
        (8, 0) => 32, // query: any bond
        (9, 0) => 14,
        (10, 0) => 17,
        _ => return Err("Unsupported MOL bond".into()),
    })
}
fn kind_name(k: u8) -> &'static str {
    match k {
        6 => "dashed",
        8 => "bold",
        9 => "hashed",
        10 => "quadruple",
        11 => "bold double",
        12 => "tautomeric",
        15 => "hollow wedge",
        16 => "bold wedge",
        _ => "other",
    }
}
/// Status-bar note listing bond kinds that MDL formats only approximate,
/// e.g. "2 bonds saved as nearest MOL equivalent (bold, hashed)".
pub fn mol_losses(d: &Doc) -> Option<String> {
    let mut kinds: Vec<u8> = vec![];
    let mut n = 0;
    for b in &d.bonds {
        if !crate::query::is_query_bond(b.2) && mol_bond(b.2).2 {
            n += 1;
            if !kinds.contains(&b.2) {
                kinds.push(b.2)
            }
        }
    }
    if n == 0 {
        return None;
    }
    kinds.sort_unstable();
    let names: Vec<&str> = kinds.iter().map(|&k| kind_name(k)).collect();
    Some(format!(
        "{n} bond{} saved as nearest MOL equivalent ({})",
        if n == 1 { "" } else { "s" },
        names.join(", ")
    ))
}

/// Median bond length in drawing units.
pub fn median_bond(d: &Doc) -> Option<f32> {
    let mut v: Vec<f32> = d
        .bonds
        .iter()
        .map(|b| (d.atoms[b.0].p - d.atoms[b.1].p).length())
        .filter(|x| x.is_finite() && *x > 1e-3)
        .collect();
    if v.is_empty() {
        return None;
    }
    v.sort_by(f32::total_cmp);
    let n = v.len();
    Some(if n % 2 == 1 {
        v[n / 2]
    } else {
        (v[n / 2 - 1] + v[n / 2]) * 0.5
    })
}

/// Autoscale on paste or insert: scales `d` about its centre so that its
/// median bond length equals `target` (drawing units). Caption text with an
/// explicit size scales by the same ratio. Returns the factor applied.
pub fn autoscale(d: &mut Doc, target: f32) -> f32 {
    let Some(m) = median_bond(d) else { return 1. };
    let k = target / m;
    if !k.is_finite() || (k - 1.).abs() < 1e-4 || !(1e-3..=1e3).contains(&k) {
        return 1.;
    }
    let (lo, hi) = d.bounds();
    let c = (lo + hi) * 0.5;
    crate::selection::Selection::all(d).map(d, |v: V| c + (v - c) * k);
    for note in &mut d.notes {
        for (_, face) in &mut note.2.runs {
            if let Some(s) = &mut face.size {
                *s = (*s * k).clamp(1., 512.)
            }
        }
    }
    k
}

#[cfg(test)]
mod tests {
    use super::*;
    use emath::vec2;

    fn all_kinds() -> Doc {
        let mut d = Doc::default();
        for k in 1..=MAX_BOND_KIND {
            let y = k as f32 * 60.;
            let a = d.add(vec2(0., y), "C");
            let b = d.add(vec2(L, y), "C");
            d.bonds.push(Bond(a, b, k));
        }
        d.set_double_pos(1, DoublePos::Left);
        d.set_double_pos(10, DoublePos::Right);
        d.set_double_pos(17, DoublePos::Center);
        d
    }

    #[test]
    fn every_kind_survives_bond_and_cdxml() {
        let d = all_kinds();
        let json = serde_json::to_string(&d).unwrap();
        assert_eq!(Doc::parse(&json, "bond").unwrap(), d);
        let back = Doc::parse(&d.cdxml(), "cdxml").unwrap();
        assert_eq!(back.bonds, d.bonds);
        for i in 0..d.bonds.len() {
            assert_eq!(back.meta(i).pos, d.meta(i).pos, "bond {i}");
        }
        let cdx = Doc::from_cdx(&d.to_cdx().unwrap()).unwrap();
        assert_eq!(cdx.bonds, d.bonds);
        for i in 0..d.bonds.len() {
            assert_eq!(cdx.meta(i).pos, d.meta(i).pos, "bond {i}");
        }
    }

    #[test]
    fn table_is_invertible() {
        for k in 1..=MAX_BOND_KIND {
            let (o, d1, d2) = cdxml_bond(k);
            assert_eq!(bond_kind(o, d1, d2).unwrap(), (k, false), "kind {k}");
            let bits = cdx_order(if o.is_empty() { "1" } else { o });
            let name = cdx_order_name(bits).unwrap();
            let disp = CDX_DISPLAY[cdx_display(if d1.is_empty() { "Solid" } else { d1 }) as usize];
            assert_eq!(bond_kind(name, disp, d2).unwrap().0, k);
        }
        assert_eq!(bond_kind("1", "WedgeEnd", "").unwrap(), (4, true));
        assert_eq!(bond_kind("1", "HollowWedgeEnd", "").unwrap(), (15, true));
        assert!(bond_kind("5", "", "").is_err());
    }

    #[test]
    fn front_flags_survive_cdxml() {
        let mut d = Doc::default();
        d.add(vec2(0., 0.), "C");
        d.add(vec2(L, 0.), "C");
        d.add(vec2(L / 2., -L / 2.), "C");
        d.add(vec2(L / 2., L / 2.), "C");
        d.link(0, 1, 1);
        d.link(2, 3, 1);
        d.bring_front(0);
        assert_eq!(crate::bonds::crossings(&d)[0].1, 0);
        let back = Doc::parse(&d.cdxml(), "cdxml").unwrap();
        let c = crate::bonds::crossings(&back);
        assert_eq!(back.bonds[c[0].1], d.bonds[0]);
        // Without a front flag the later bond stays in front and no flag is set.
        let mut plain = d.clone();
        plain.bond_meta.clear();
        let back = Doc::parse(&plain.cdxml(), "cdxml").unwrap();
        assert!(back.bond_meta.iter().all(|m| !m.front));
    }

    #[test]
    fn mol_degrades_and_reports() {
        let d = all_kinds();
        let mol = d.to_mol().unwrap();
        let back = Doc::parse(&mol, "mol").unwrap();
        let kinds: Vec<u8> = back.bonds.iter().map(|b| b.2).collect();
        assert_eq!(
            kinds,
            [1, 2, 3, 4, 5, 1, 7, 1, 1, 3, 2, 13, 13, 14, 4, 4, 17, 18]
        );
        let note = mol_losses(&d).unwrap();
        assert!(
            note.starts_with("8 bonds saved as nearest MOL equivalent"),
            "{note}"
        );
        assert!(note.contains("bold") && note.contains("hollow wedge"));
        assert!(mol_losses(&Doc::from_smiles("CC=O").unwrap()).is_none());
    }

    #[test]
    fn smiles_writes_aromatic_lowercase() {
        let mut d = Doc::default();
        d.ring(vec2(0., 0.), 6, false);
        for b in &mut d.bonds {
            b.2 = 13
        }
        let s = d.smiles().unwrap();
        assert_eq!(s.matches('c').count(), 6, "{s}");
        assert!(!s.contains('C') && !s.contains('='));
        assert_eq!(Doc::from_smiles(&s).unwrap().summary().0, "C6H6");
        // Pyridine N stays aromatic; display variants export as their order.
        d.atoms[0].e = "N".into();
        let s = d.smiles().unwrap();
        assert!(s.contains('n') && !s.contains('N'), "{s}");
        assert_eq!(Doc::from_smiles(&s).unwrap().summary().0, "C5H5N");
        let mut e = Doc::from_smiles("CC").unwrap();
        e.bonds[0].2 = 8;
        assert_eq!(e.smiles().unwrap(), "CC");
        e.bonds[0].2 = 11;
        assert_eq!(e.smiles().unwrap(), "C=C");
    }

    #[test]
    fn autoscale_to_document_bond_length() {
        // A CDXML drawn with 14.4 pt bonds, pasted into a 30 pt document.
        let xml = r#"<CDXML><page><fragment><n id="1" p="0 0"/><n id="2" p="14.4 0"/><n id="3" p="21.6 12.47"/><b B="1" E="2"/><b B="2" E="3"/></fragment></page></CDXML>"#;
        let mut src = Doc::parse(xml, "cdxml").unwrap();
        let mut target = Doc::default();
        crate::docstyle::apply_preset(
            &mut target,
            crate::docstyle::preset("New Document").unwrap(),
        );
        assert!((target.bond_length() * target.style.scale - 30.).abs() < 1e-3);
        autoscale(&mut src, target.bond_length());
        let pt = median_bond(&src).unwrap() * target.style.scale;
        assert!((pt - 30.).abs() <= 0.1, "{pt}");
        // Caption sizes follow the same ratio.
        let mut d = Doc::from_smiles("CC").unwrap();
        let mut c = crate::captions::Caption::plain(V::ZERO, "x".into());
        c.2.runs.push((
            1,
            crate::captions::Face {
                size: Some(10.),
                ..Default::default()
            },
        ));
        d.notes.push(c);
        let target = 2. * median_bond(&d).unwrap();
        let k = autoscale(&mut d, target);
        assert!((k - 2.).abs() < 1e-4);
        assert_eq!(d.notes[0].2.runs[0].1.size, Some(20.));
    }
}
