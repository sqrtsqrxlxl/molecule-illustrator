//! Chemical Markup Language (CML) structure exchange.
use crate::{
    files::{escape, Result},
    model::*,
};
use emath::vec2;
use std::collections::HashMap;

/// Reads every `<molecule>` atom and bond of a CML document.
pub fn read(s: &str) -> Result<Doc> {
    let xml = roxmltree::Document::parse_with_options(
        s,
        roxmltree::ParsingOptions {
            allow_dtd: true,
            nodes_limit: 100000,
        },
    )
    .map_err(|e| e.to_string())?;
    let mut d = Doc::default();
    let mut ids: HashMap<String, usize> = HashMap::new();
    let num = |n: roxmltree::Node, k: &str| -> Result<Option<f32>> {
        n.attribute(k)
            .map(|v| v.trim().parse::<f32>().map_err(|_| format!("Bad CML {k}")))
            .transpose()
    };
    for n in xml.descendants().filter(|n| n.has_tag_name("atom")) {
        let e = n.attribute("elementType").unwrap_or("C");
        let e = if e == "R" || element(e).is_some() {
            e
        } else {
            return Err(format!("Unsupported CML element {e}"));
        };
        let (x, y) = match (num(n, "x2")?, num(n, "y2")?) {
            (Some(x), Some(y)) => (x, y),
            _ => (num(n, "x3")?.unwrap_or(0.), num(n, "y3")?.unwrap_or(0.)),
        };
        let i = d.add(vec2(x, -y) * 32., e);
        let a = &mut d.atoms[i];
        a.q = num(n, "formalCharge")?.unwrap_or(0.) as i32;
        a.isotope = num(n, "isotopeNumber")?.unwrap_or(0.) as u16;
        if let Some(h) = num(n, "hydrogenCount")? {
            a.fixed_h = Some(h.clamp(0., 9.) as u8)
        }
        if num(n, "spinMultiplicity")? == Some(2.) {
            a.radical = Radical::Doublet
        }
        let id = n.attribute("id").ok_or("CML atom without id")?;
        if ids.insert(id.to_string(), i).is_some() {
            return Err("Duplicate CML atom id".into());
        }
    }
    for n in xml.descendants().filter(|n| n.has_tag_name("bond")) {
        let refs: Vec<&str> = n
            .attribute("atomRefs2")
            .ok_or("CML bond without atomRefs2")?
            .split_whitespace()
            .collect();
        let [a, b] = refs[..] else {
            return Err("Bad CML atomRefs2".into());
        };
        let get = |r: &str| ids.get(r).copied().ok_or("Unknown CML atom reference");
        let (a, b) = (get(a)?, get(b)?);
        let stereo = n
            .children()
            .find(|c| c.has_tag_name("bondStereo"))
            .and_then(|c| c.text())
            .unwrap_or("")
            .trim();
        let k = match (n.attribute("order").unwrap_or("1"), stereo) {
            ("1" | "S", "W") => 4,
            ("1" | "S", "H") => 5,
            ("1" | "S", _) => 1,
            ("2" | "D", _) => 2,
            ("3" | "T", _) => 3,
            ("A", _) => 13,
            (o, _) => return Err(format!("Unsupported CML bond order {o}")),
        };
        d.bonds.push(Bond(a, b, k))
    }
    if d.atoms.is_empty() {
        return Err("No CML atoms".into());
    }
    d.validate()
}

/// Writes structures as CML (labels expanded; bond kinds MOL cannot keep
/// are written as their nearest order, like MOL export).
pub fn write(doc: &Doc) -> Result<String> {
    let d = crate::labels::expanded(&*crate::residue_export::prepared(doc)?);
    if !d.notes.is_empty() || !d.figures.is_empty() || !d.arrows.is_empty() || d.atoms.is_empty() {
        return Err("CML export requires structures without annotations".into());
    }
    if d.atoms
        .iter()
        .any(|a| special(&a.e) || a.e == "*" || a.query.is_some())
        || d.bonds.iter().any(|b| crate::query::is_query_bond(b.2))
    {
        return Err("CML cannot retain special, query or attachment atoms".into());
    }
    let vals = d.valences();
    let mut s = String::from(
        "<?xml version=\"1.0\" encoding=\"UTF-8\"?>\n<cml xmlns=\"http://www.xml-cml.org/schema\">\n",
    );
    for (m, mut group) in d.groups().into_iter().enumerate() {
        group.sort_unstable();
        s += &format!("<molecule id=\"m{}\">\n<atomArray>\n", m + 1);
        for &i in &group {
            let a = &d.atoms[i];
            let mut attr = format!(
                r#"id="a{}" elementType="{}" x2="{:.4}" y2="{:.4}""#,
                i + 1,
                escape(&a.e),
                a.p.x / 32.,
                -a.p.y / 32.
            );
            if a.q != 0 {
                attr += &format!(r#" formalCharge="{}""#, a.q)
            }
            if a.isotope != 0 {
                attr += &format!(r#" isotopeNumber="{}""#, a.isotope)
            }
            if a.fixed_h.is_some() {
                attr += &format!(r#" hydrogenCount="{}""#, d.hydrogens(i, vals[i]).max(0))
            }
            if a.radical == Radical::Doublet {
                attr += r#" spinMultiplicity="2""#
            }
            s += &format!("<atom {attr}/>\n")
        }
        s += "</atomArray>\n<bondArray>\n";
        for (j, &Bond(a, b, k)) in d.bonds.iter().enumerate() {
            if !group.contains(&a) {
                continue;
            }
            let (ty, st, _) = crate::exchange::mol_bond(k);
            let order = match ty {
                2 => "2",
                3 => "3",
                4 => "A",
                _ => "1",
            };
            let stereo = match (ty, st) {
                (1, 1) => "<bondStereo>W</bondStereo>",
                (1, 6) => "<bondStereo>H</bondStereo>",
                _ => "",
            };
            s += &format!(
                "<bond id=\"b{}\" atomRefs2=\"a{} a{}\" order=\"{order}\">{stereo}</bond>\n",
                j + 1,
                a + 1,
                b + 1
            )
        }
        s += "</bondArray>\n</molecule>\n"
    }
    Ok(s + "</cml>\n")
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn cml_round_trip() {
        let mut d = Doc::from_smiles("CC(N)C(=O)[O-]").unwrap();
        d.bonds[0].2 = 4;
        let text = write(&d).unwrap();
        assert!(
            text.contains("<bondStereo>W</bondStereo>") && text.contains("formalCharge=\"-1\"")
        );
        let back = Doc::parse(&text, "cml").unwrap();
        assert_eq!(back.summary(), d.summary());
        assert_eq!(back.bonds, d.bonds);
        for (a, b) in back.atoms.iter().zip(&d.atoms) {
            assert!((a.p - b.p).length() < 0.01)
        }
        // Aromatic bonds read as kind 13 and labels expand on export.
        let mut e = Doc::from_smiles("CC").unwrap();
        e.set_label(1, "OMe");
        let back = Doc::parse(&write(&e).unwrap(), "cml").unwrap();
        assert_eq!(back.summary().0, e.summary().0);
        assert!(Doc::parse("<cml><molecule><atomArray><atom id=\"a1\" elementType=\"Xx\"/></atomArray></molecule></cml>", "cml").is_err());
    }
}
