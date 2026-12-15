use crate::model::*;
use emath::{vec2, Vec2 as V};
use std::collections::HashMap;
pub type Result<T> = std::result::Result<T, String>;
pub fn escape(s: &str) -> String {
    s.replace('&', "&amp;")
        .replace('<', "&lt;")
        .replace('>', "&gt;")
        .replace('"', "&quot;")
}
fn point(s: &str) -> Result<V> {
    let mut it = s.split_whitespace();
    let mut num = || {
        it.next()
            .and_then(|n| n.parse().ok())
            .ok_or("Invalid coordinate")
    };
    Ok(vec2(num()?, num()?))
}
impl Doc {
    pub fn parse(s: &str, ext: &str) -> Result<Self> {
        let d: Self = match ext {
            "cdxml" => Self::xml(s)?,
            "mol" => Self::mol(s)?,
            "rxn" => Self::rxn(s)?,
            "sdf" => Self::sdf(s)?,
            "smi" => Self::from_smiles(s)?,
            "bond" => serde_json::from_str(s).map_err(|e| e.to_string())?,
            _ => return Err("Open a .bond, .cdxml or .mol file".into()),
        };
        d.validate()
    }
    pub fn validate(self) -> Result<Self> {
        let mut d = self;
        for atom in &mut d.atoms {
            if atom.e == "C•" {
                atom.e = "C".into();
                atom.radical = Radical::Doublet
            }
        }
        let valid = |p: V| p.is_finite() && p.abs().max_elem() < 1e6;
        if !d.style.valid()
            || d.atoms.len() > 5000
            || d.atoms.iter().any(|a| {
                element(&a.e).is_none()
                    || !a.number.valid()
                    || a.fixed_h.is_some_and(|n| n > 9)
                    || (a.isotope != 0 && crate::isotopes::isotope_mass(&a.e, a.isotope).is_none())
                    || !valid(a.p)
                    || !(-8..=8).contains(&a.q)
            })
            || d.figures.len() > 2048
            || d.figures.iter().any(|f| !f.valid())
            || d.notes.iter().any(|n| !valid(n.0) || !n.valid())
            || d.arrows
                .iter()
                .any(|a| !a.valid() || !valid(a.0) || !valid(a.1))
        {
            return Err("Unsupported atom, charge, size or coordinate".into());
        }
        let mut pairs = std::collections::HashSet::new();
        for &Bond(a, b, k) in &d.bonds {
            if a == b
                || a.max(b) >= d.atoms.len()
                || !(1..=9).contains(&k)
                || !pairs.insert((a.min(b), a.max(b)))
            {
                return Err("Invalid bond".into());
            }
        }
        Ok(d)
    }
    fn xml(s: &str) -> Result<Self> {
        let xml = roxmltree::Document::parse_with_options(
            s,
            roxmltree::ParsingOptions {
                allow_dtd: true,
                nodes_limit: 100000,
            },
        )
        .map_err(|e| e.to_string())?;
        let root = xml.root_element();
        if !root.has_tag_name("CDXML")
            || root
                .descendants()
                .filter(|n| n.has_tag_name("page"))
                .count()
                != 1
        {
            return Err("Expected one CDXML page".into());
        }
        let scale = L / root
            .attribute("BondLength")
            .unwrap_or("30")
            .parse::<f32>()
            .map_err(|_| "Bad bond length")?;
        let mut d = Self::default();
        let mut map = HashMap::new();
        let colors = crate::captions::palette(root);
        let mut nested = Vec::new();
        for n in root.descendants().filter(|n| n.is_element()) {
            match n.tag_name().name() {
                "n" => {
                    if n.attribute("NodeType") == Some("Fragment") {
                        nested.push(n);
                        continue;
                    }

                    let e = match n.attribute("NodeType").unwrap_or("Element") {
                        "ExternalConnectionPoint" => "*",
                        "ElementList"
                            if matches!(n.attribute("ElementList"), Some("7 8" | "8 7")) =>
                        {
                            "[N,O]"
                        }
                        "GenericNickname" if n.attribute("GenericNickname") == Some("R") => "R",
                        "Element" => {
                            let z: usize = n
                                .attribute("Element")
                                .unwrap_or("6")
                                .parse()
                                .map_err(|_| "Bad element")?;
                            ELEMENTS
                                .iter()
                                .find(|e| e.1 == z)
                                .ok_or("Unsupported element")?
                                .0
                        }
                        _ => return Err("Expand nicknames or query atoms before import".into()),
                    };
                    let i = d.add(
                        point(n.attribute("p").ok_or("Missing position")?)? * scale,
                        e,
                    );
                    if let Some(text) = n.attribute("AtomNumber").filter(|t| !t.is_empty()) {
                        let show = n
                            .ancestors()
                            .find_map(|parent| parent.attribute("ShowAtomNumber"))
                            .unwrap_or("no");
                        d.atoms[i].number.text = text.into();
                        d.atoms[i].number.hidden = !matches!(show, "yes" | "true" | "1");
                    }
                    d.atoms[i].fixed_h = n
                        .attribute("NumHydrogens")
                        .map(str::parse)
                        .transpose()
                        .map_err(|_| "Invalid hydrogen count")?;
                    d.atoms[i].radical =
                        Radical::from_xml(n.attribute("Radical").unwrap_or("None"))?;
                    d.atoms[i].isotope = n
                        .attribute("Isotope")
                        .unwrap_or("0")
                        .parse()
                        .map_err(|_| "Invalid isotope")?;
                    d.atoms[i].q = n
                        .attribute("Charge")
                        .unwrap_or("0")
                        .parse()
                        .map_err(|_| "Bad charge")?;
                    if map
                        .insert(n.attribute("id").ok_or("Missing id")?, i)
                        .is_some()
                    {
                        return Err("Duplicate id".into());
                    }
                }
                "t" if !n.ancestors().any(|x| x.has_tag_name("n")) => {
                    d.notes.push(crate::captions::Caption::from_xml(
                        n,
                        point(n.attribute("p").ok_or("Missing label position")?)? * scale,
                        scale,
                        &colors,
                    )?)
                }
                "arrow" => d.arrows.push(crate::arrows::Shaft::from_xml(
                    n,
                    point(n.attribute("Tail3D").ok_or("Missing arrow tail")?)? * scale,
                    point(n.attribute("Head3D").ok_or("Missing arrow head")?)? * scale,
                )?),
                "graphic"
                    if n.attribute("SymbolType") == Some("Electron")
                        && n.children().any(|x| {
                            x.attribute("attribute") == Some("Radical")
                                && x.attribute("object")
                                    .and_then(|id| map.get(id))
                                    .is_some_and(|&i| !d.atoms[i].radical.absent())
                        }) => {}
                "graphic" | "bracketedgroup" | "embeddedobject" | "scheme" => {
                    return Err("Unsupported CDXML graphic or reaction metadata".into())
                }
                _ => {}
            }
        }
        // A one-port expanded group aliases its enclosing ID to the atom beside the port.
        let mut ports = vec![];
        for group in nested.into_iter().rev() {
            let mut external = group
                .children()
                .filter(|n| n.has_tag_name("fragment"))
                .flat_map(|n| n.children())
                .filter(|n| n.attribute("NodeType") == Some("ExternalConnectionPoint"));
            let port = external
                .next()
                .and_then(|n| n.attribute("id"))
                .ok_or("No group attachment")?;
            if external.next().is_some() {
                return Err("Multiple group ports".into());
            }
            let mut links = group
                .descendants()
                .filter(|n| n.has_tag_name("b"))
                .filter_map(|n| {
                    let a = n.attribute("B")?;
                    let b = n.attribute("E")?;
                    if a == port {
                        Some(b)
                    } else if b == port {
                        Some(a)
                    } else {
                        None
                    }
                });
            let atom = *map
                .get(links.next().ok_or("Unconnected port")?)
                .ok_or("Unknown port neighbor")?;
            if links.next().is_some()
                || map
                    .insert(group.attribute("id").ok_or("Missing group ID")?, atom)
                    .is_some()
            {
                return Err("Invalid expanded group".into());
            }
            ports.push(*map.get(port).ok_or("Unknown port")?);
        }
        for n in root.descendants().filter(|n| n.has_tag_name("b")) {
            let id = |k: &str| {
                map.get(n.attribute(k).unwrap_or(""))
                    .copied()
                    .ok_or("Unknown bond endpoint")
            };
            let (mut a, mut b) = (id("B")?, id("E")?);
            let order = match n.attribute("Order").unwrap_or("1") {
                "1" => 1,
                "2" => 2,
                "3" => 3,
                _ => return Err("Unsupported bond order".into()),
            };
            let disp = n.attribute("Display").unwrap_or("Solid");
            if disp.ends_with("End") {
                std::mem::swap(&mut a, &mut b)
            }
            let k = match disp {
                "Solid" => order,
                "WedgeBegin" | "WedgeEnd" if order == 1 => 4,
                "Dash" if order == 1 => 6,
                "Wavy" if order == 1 => 7,
                "Bold" if order == 1 => 8,
                "Hash" if order == 1 => 9,
                "WedgedHashBegin" | "WedgedHashEnd" if order == 1 => 5,
                _ => return Err("Unsupported bond style".into()),
            };
            d.bonds.push(Bond(a, b, k))
        }
        d.remove(ports);
        if d.atoms.is_empty() && d.notes.is_empty() && d.arrows.is_empty() {
            return Err("No supported objects".into());
        }
        Ok(d)
    }
    pub fn cdxml(&self) -> String {
        let mut s = String::from(
            r#"<?xml version="1.0" encoding="UTF-8"?>
<CDXML BondLength="30" LineWidth="1" LabelFont="3" LabelSize="10"><fonttable><font id="3" charset="iso-8859-1" name="Arial"/></fonttable>"#,
        );
        let (lo, hi) = self.bounds();
        let insert = s.len();
        let mut colors = vec![[255, 255, 255], [0, 0, 0]];
        let size = (hi - lo) * 0.625 + V::splat(90.);
        let pos = |p: V| {
            let v = (p - lo) * 0.625 + V::splat(45.);
            format!("{:.4} {:.4}", v.x, v.y)
        };
        s += &format!(
            r#"<page id="1" BoundingBox="0 0 {} {}">"#,
            size.x.max(540.),
            size.y.max(720.)
        );
        let mut next = self.atoms.len() + 2;
        let mut seen = vec![false; self.atoms.len()];
        for i in 0..self.atoms.len() {
            if seen[i] {
                continue;
            }
            s += &format!(r#"<fragment id="{next}">"#);
            next += 1;
            let group = self.component(i);
            for &j in &group {
                seen[j] = true;
                let a = &self.atoms[j];
                let mut attr = match a.e.as_str() {
                    "*" => "NodeType=\"ExternalConnectionPoint\"".into(),
                    "R" => "NodeType=\"GenericNickname\" GenericNickname=\"R\"".into(),
                    "[N,O]" => "NodeType=\"ElementList\" ElementList=\"7 8\"".into(),
                    "C•" => "Radical=\"Doublet\"".into(),
                    "C" => String::new(),
                    _ => format!("Element=\"{}\"", ELEMENTS[element(&a.e).unwrap()].1),
                };
                if !a.number.empty() {
                    attr += &format!(
                        " AtomNumber=\"{}\" ShowAtomNumber=\"{}\"",
                        escape(&a.number.text),
                        if a.number.hidden { "no" } else { "yes" }
                    )
                }
                if let Some(h) = a.fixed_h {
                    attr += &format!(" NumHydrogens=\"{h}\"")
                }
                if !a.radical.absent() {
                    attr += &format!(" Radical=\"{:?}\"", a.radical)
                }
                if a.isotope != 0 {
                    attr += &format!(" Isotope=\"{}\"", a.isotope)
                }
                if a.q != 0 {
                    attr += &format!(" Charge=\"{}\"", a.q)
                }
                s += &format!(r#"<n id="{}" p="{}" {attr}/>"#, j + 2, pos(a.p))
            }
            for &Bond(a, b, k) in &self.bonds {
                if group.contains(&a) {
                    let style = match k {
                        4 => "Display=\"WedgeBegin\"".into(),
                        5 => "Display=\"WedgedHashBegin\"".into(),
                        6..=9 => format!(
                            "Display=\"{}\"",
                            ["Dash", "Wavy", "Bold", "Hash"][(k - 6) as usize]
                        ),
                        _ => format!("Order=\"{k}\""),
                    };
                    s += &format!(r#"<b id="{next}" B="{}" E="{}" {style}/>"#, a + 2, b + 2);
                    next += 1
                }
            }
            s += "</fragment>"
        }
        for note in &self.notes {
            s += &note.xml(&pos(note.0), next, self.style, &mut colors);
            next += 1;
        }
        for arrow in &self.arrows {
            let props = arrow.attributes(&pos);
            s += &format!(
                r#"<arrow id="{next}" Tail3D="{} 0" Head3D="{} 0" {props}/>"#,
                pos(arrow.0),
                pos(arrow.1)
            );
            next += 1
        }
        if !self.notes.is_empty() {
            s.insert_str(insert, &crate::captions::color_table(&colors));
        }
        s + "</page></CDXML>"
    }
    fn sdf(s: &str) -> Result<Self> {
        let mut docs = vec![];
        let mut lines = vec![];
        let mut total = 0;
        for line in s.lines().chain(std::iter::once("$$$$")) {
            if line.trim() != "$$$$" {
                lines.push(line);
                continue;
            }
            if lines.iter().all(|l| l.trim().is_empty()) {
                lines.clear();
                continue;
            }
            let d = Self::parse(&lines.join("\n"), "mol")
                .map_err(|e| format!("SDF record {}: {e}", docs.len() + 1))?;
            total += d.atoms.len();
            if total > 5000 || docs.len() >= 256 {
                return Err("SDF exceeds 256 records or 5000 atoms".into());
            }
            if d.atoms.is_empty() {
                return Err("Empty SDF molecule".into());
            }
            docs.push(d);
            lines.clear()
        }
        if docs.is_empty() {
            return Err("No SDF records".into());
        }
        let columns = (docs.len() as f32).sqrt().ceil() as usize;
        let mut out = Self::default();
        let mut size = V::ZERO;
        for d in &docs {
            let (a, b) = d.bounds();
            size = size.max(b - a + V::splat(110.))
        }
        for (i, d) in docs.into_iter().enumerate() {
            let (a, b) = d.bounds();
            let delta = vec2((i % columns) as f32, (i / columns) as f32) * size - (a + b) * 0.5;
            let offset = out.atoms.len();
            for mut atom in d.atoms {
                atom.p += delta;
                out.atoms.push(atom)
            }
            for Bond(a, b, k) in d.bonds {
                out.bonds.push(Bond(a + offset, b + offset, k))
            }
        }
        Ok(out)
    }
    pub fn to_sdf(&self) -> Result<String> {
        if !self.arrows.is_empty()
            || !self.notes.is_empty()
            || !self.figures.is_empty()
            || self.atoms.is_empty()
        {
            return Err("SDF requires structures without annotations".into());
        }
        let mut out = String::new();
        for group in self.groups() {
            out += &self.subset(&group).to_mol()?;
            out += "$$$$\n"
        }
        Ok(out)
    }
    fn mol(s: &str) -> Result<Self> {
        let mut lines = s.lines().skip(3);
        let hdr = lines.next().ok_or("Missing counts")?;
        if !hdr.contains("V2000") {
            return Err("Expected MOL V2000".into());
        }
        let num = |s: &str, i: usize| {
            s.get(i..i + 3)
                .and_then(|x| x.trim().parse::<usize>().ok())
                .ok_or("Invalid MOL field")
        };
        let mut d = Self::default();
        let mut valence_fields = vec![];
        for _ in 0..num(hdr, 0)? {
            let line = lines.next().ok_or("Missing atom")?;
            let p = point(line)? * vec2(32., -32.);
            let i = d.add(p, line.get(31..34).ok_or("Missing symbol")?.trim());
            if !matches!(line.get(34..36).unwrap_or("").trim(), "" | "0") {
                let diff = line
                    .get(34..36)
                    .unwrap_or("")
                    .trim()
                    .parse::<i16>()
                    .map_err(|_| "Invalid mass difference")?;
                let base = crate::isotopes::principal(&d.atoms[i].e)
                    .ok_or("Unsupported element")?
                    .0;
                d.atoms[i].isotope = base
                    .checked_add_signed(diff)
                    .filter(|n| *n != 0)
                    .ok_or("Invalid mass difference")?;
            }
            if let Some(field) = line.get(60..63).map(str::trim).filter(|v| !v.is_empty()) {
                d.atoms[i].map = field.parse().map_err(|_| "Invalid atom map")?;
            }
            valence_fields.push(num(line, 48).unwrap_or(0));
            d.atoms[i].q = match num(line, 36).unwrap_or(0) {
                4 => {
                    d.atoms[i].radical = Radical::Doublet;
                    0
                }
                0 => 0,
                k @ (1..=3 | 5..=7) => 4 - k as i32,
                _ => return Err("Unsupported charge".into()),
            }
        }
        for _ in 0..num(hdr, 3)? {
            let line = lines.next().ok_or("Missing bond")?;
            let k = match (num(line, 6)?, num(line, 9).unwrap_or(0)) {
                (1, 1) => 4,
                (1, 6) => 5,
                (k @ 1..=3, 0) => k as u8,
                _ => return Err("Unsupported MOL bond".into()),
            };
            d.bonds.push(Bond(
                num(line, 0)?.checked_sub(1).ok_or("Bad index")?,
                num(line, 3)?.checked_sub(1).ok_or("Bad index")?,
                k,
            ))
        }
        for l in lines {
            if l.starts_with("M  END") {
                let mut d = d.validate()?;
                let vals = d.valences();
                for (i, total) in valence_fields.into_iter().enumerate() {
                    let total = match total {
                        0 => continue,
                        15 => 0,
                        1..=14 => total as i32,
                        _ => return Err("Invalid V2000 valence".into()),
                    };
                    let h = total - vals[i];
                    let a = &mut d.atoms[i];
                    if a.radical.absent() && a.has_target() && a.capacity(vals[i]) - h == 1 {
                        a.radical = Radical::Doublet
                    }
                    if !(0..=9).contains(&h) {
                        return Err("Unsupported V2000 hydrogen count".into());
                    }
                    a.fixed_h = Some(h as u8);
                }
                return Ok(d);
            }
            let isotope = l.starts_with("M  ISO");
            let radical = l.starts_with("M  RAD");
            if !isotope && !radical && !l.starts_with("M  CHG") {
                return Err("Unsupported MOL property".into());
            }
            let mut fields = l[6..].split_whitespace();
            let mut value = || {
                fields
                    .next()
                    .and_then(|s| s.parse::<i32>().ok())
                    .ok_or("Bad charge")
            };
            for _ in 0..value()? {
                let i = value()?;
                let atom = d
                    .atoms
                    .get_mut((i as usize).wrapping_sub(1))
                    .ok_or("Bad property index")?;
                if radical {
                    atom.radical = Radical::decode(value()?)?
                } else if isotope {
                    atom.isotope = u16::try_from(value()?).map_err(|_| "Bad isotope")?
                } else {
                    atom.q = value()?
                }
            }
        }
        Err("Missing M  END".into())
    }
    pub fn to_mol(&self) -> Result<String> {
        if self.atoms.iter().any(|a| a.map > 999) {
            return Err("V2000 map numbers must be below 1000".into());
        }
        if !self.notes.is_empty()
            || !self.figures.is_empty()
            || !self.arrows.is_empty()
            || self.atoms.len() > 999
            || self.bonds.len() > 999
            || self
                .atoms
                .iter()
                .any(|a| a.p.abs().max_elem() > 31999. || a.e == "*" || special(&a.e))
        {
            return Err(
                "V2000 export requires a small structure without annotations or attachment points"
                    .into(),
            );
        }
        let mut s = format!(
            "Bondpaper\n  Bondpaper          2D\n\n{:3}{:3}  0  0  0  0            999 V2000\n",
            self.atoms.len(),
            self.bonds.len()
        );
        for (i, v) in self.valences().into_iter().enumerate() {
            let a = &self.atoms[i];
            let valence = if a.fixed_h.is_some() || !a.radical.absent() {
                let h = self.hydrogens(i, v);
                if a.radical.absent() && a.has_target() && a.capacity(v) - h == 1 {
                    return Err(
                        "Assign a doublet or use a project to retain the fixed H count".into(),
                    );
                }
                if h < 0 || v + h > 14 {
                    return Err("Unsupported V2000 valence".into());
                }
                if v + h == 0 {
                    15
                } else {
                    v + h
                }
            } else {
                0
            };
            s += &format!(
                "{:10.4}{:10.4}{:10.4} {:3} 0  0  0  0  0{valence:3}  0  0  0{:3}  0  0\n",
                a.p.x / 32.,
                -a.p.y / 32.,
                0.,
                a.e,
                a.map
            )
        }
        for &Bond(a, b, k) in &self.bonds {
            if k > 5 {
                return Err("MOL cannot retain this bond style".into());
            }
            let (ord, st) = match k {
                4 => (1, 1),
                5 => (1, 6),
                _ => (k, 0),
            };
            s += &format!("{:3}{:3}{ord:3}{st:3}  0  0  0\n", a + 1, b + 1)
        }
        for (i, a) in self.atoms.iter().enumerate() {
            if !a.radical.absent() {
                s += &format!("M  RAD  1{:4}{:4}\n", i + 1, a.radical as u8)
            }
            if a.isotope != 0 {
                s += &format!("M  ISO  1{:4}{:4}\n", i + 1, a.isotope)
            }
            if a.q != 0 {
                s += &format!("M  CHG  1{:4}{:4}\n", i + 1, a.q)
            }
        }
        Ok(s + "M  END\n")
    }
    pub fn bounds(&self) -> (V, V) {
        let mut lo = V::splat(f32::INFINITY);
        let mut hi = -lo;
        for p in self
            .atoms
            .iter()
            .map(|a| a.p)
            .chain(self.figures.iter().flat_map(|f| f.corners()))
            .chain(self.arrows.iter().flat_map(|a| a.path()))
            .chain(self.notes.iter().flat_map(|note| {
                let r = note.layout(self.style).0;
                [r.min.to_vec2(), r.max.to_vec2()]
            }))
        {
            lo = lo.min(p);
            hi = hi.max(p)
        }
        if lo.is_finite() {
            (lo, hi)
        } else {
            (V::ZERO, V::ZERO)
        }
    }
}
