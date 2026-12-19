use crate::model::*;
use emath::{vec2, Vec2 as V};
use std::collections::HashMap;
pub type Result<T> = std::result::Result<T, String>;
pub fn escape(s: &str) -> String {
    // Characters XML 1.0 cannot hold at all (C0 controls other than tab and
    // line breaks, U+FFFE/U+FFFF) are dropped, so text from SPC/JCAMP titles
    // or pasted labels cannot make a file unreadable.
    let s: std::borrow::Cow<str> = if s.chars().any(|c| (c < ' ' && !matches!(c, '\t' | '\n' | '\r')) || matches!(c, '\u{FFFE}' | '\u{FFFF}')) {
        s.chars().filter(|&c| !((c < ' ' && !matches!(c, '\t' | '\n' | '\r')) || matches!(c, '\u{FFFE}' | '\u{FFFF}'))).collect::<String>().into()
    } else {
        s.into()
    };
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
/// CDXML attributes of a plain atom node (element, numbering, charge…).
pub fn atom_attributes(a: &Atom) -> String {
    let mut attr = match a.e.as_str() {
        "*" => "NodeType=\"ExternalConnectionPoint\"".into(),
        "R" => "NodeType=\"GenericNickname\" GenericNickname=\"R\"".into(),
        "[N,O]" => "NodeType=\"ElementList\" ElementList=\"7 8\"".into(),
        "C•" => "Radical=\"Doublet\"".into(),
        "C" => String::new(),
        e => match element(e) {
            Some(z) => format!("Element=\"{}\"", ELEMENTS[z].1),
            None => format!(
                "NodeType=\"GenericNickname\" GenericNickname=\"{}\"",
                escape(e)
            ),
        },
    };
    if let Some(q) = crate::query::cdxml_atom(a) {
        attr = q
    }
    attr += &crate::query::cdxml_atom_extra(a);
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
    attr + &crate::reaction_flags::cdxml_atom(a)
}
/// ` color="n"` for an object colour, adding it to the colour table
/// (indices 0 and 1 are black and white; the table starts at 2) (WP-C).
pub fn color_attribute(rgb: Option<[u8; 3]>, table: &mut Vec<[u8; 3]>) -> String {
    let Some(rgb) = rgb else { return String::new() };
    format!(r#" color="{}""#, crate::fidelity::color_index(table, rgb))
}
/// Object colour from a CDXML `color` attribute; black reads as Foreground.
fn cdxml_color(n: roxmltree::Node, table: &[[u8; 3]]) -> Option<[u8; 3]> {
    let k: usize = n.attribute("color")?.parse().ok()?;
    let rgb = match k {
        0 => [0, 0, 0],
        1 => [255, 255, 255],
        k => *table.get(k - 2)?,
    };
    (rgb != [0, 0, 0]).then_some(rgb)
}
/// CDXML attributes of bond `i` with kind `k` (order, display, position).
pub fn bond_attributes(d: &Doc, i: usize, k: u8) -> String {
    if crate::query::is_query_bond(k) {
        return crate::query::cdxml_bond(k) + &crate::query_ext::cdxml_bond(d, i);
    }
    let (order, display, display2) = crate::visual_fix::cdxml_bond(d, i, k);
    let mut s = String::new();
    for (name, v) in [("Order", order), ("Display", display), ("Display2", display2)] {
        if !v.is_empty() {
            s += &format!(r#" {name}="{v}""#)
        }
    }
    if let Some(p) = crate::exchange::double_pos_name(d.meta(i).pos) {
        s += &format!(r#" DoublePosition="{p}""#)
    }
    s += &crate::reaction_flags::cdxml_bond(d, i);
    s += &crate::query_ext::cdxml_bond(d, i);
    s += crate::visual_fix::bridge_attr(d, i);
    s.trim_start().to_string()
}
impl Doc {
    pub fn parse(s: &str, ext: &str) -> Result<Self> {
        let d: Self = match ext {
            "cdxml" => Self::xml(s)?,
            "mol" => Self::mol(s)?,
            "rxn" => Self::rxn(s)?,
            "cml" => crate::cml::read(s)?,
            "sdf" => Self::sdf(s)?,
            // RDfile and RGfile (R4-8).
            "rdf" => crate::rdf::read(s)?,
            "rgf" | "rg" => Self::mol(s)?,
            "smi" => Self::from_smiles(s)?,
            // JCAMP-DX spectra and CIF crystal structures (R6-6).
            "jdx" | "dx" | "jcamp" => crate::spectrum::doc_from_jcamp(s)?,
            "cif" => crate::cif::read(s)?,
            "bond" => {
                // Label structures defined by a file it was read from (R14-0).
                crate::nickname_read::register_from_bond(s);
                serde_json::from_str(s).map_err(|e| e.to_string())?
            }
            _ => return Err("Open a .bond, .cdxml or .mol file".into()),
        };
        // The monomers a .bond document carries (R14-4; CDXML registers
        // them before its nodes are read).
        let mut d = d;
        if ext == "bond" {
            crate::monomer_libs::register_doc(&mut d);
        }
        let mut d = d.validate()?;
        // The state a ChemDraw document was opened in (R9-R).
        if ext == "cdxml" {
            crate::resave::seal(&mut d)
        }
        Ok(d)
    }
    /// True when every position is one `validate` accepts, so the drawing
    /// can be saved and opened again (checked on every edit, R5 review).
    pub fn in_range(&self) -> bool {
        let valid = |p: V| p.is_finite() && p.abs().max_elem() < 1e6;
        self.atoms.iter().all(|a| valid(a.p))
            && self.notes.iter().all(|n| valid(n.0))
            && self.arrows.iter().all(|a| valid(a.0) && valid(a.1))
            && self.figures.iter().all(|f| f.valid())
            && self.plates.iter().all(|p| p.valid())
            && self.gels.iter().all(|g| g.valid())
            && crate::symbols::valid(self)
            && crate::annotate::valid(self)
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
            || !d.print.valid()
            || d.atoms.len() > 5000
            || d.atoms.iter().any(|a| {
                element(&a.e).is_none() && !crate::labels::storable(&a.e)
                    || !a.number.valid()
                    || a.fixed_h.is_some_and(|n| n > 9)
                    || (a.isotope != 0 && crate::isotopes::isotope_mass(&a.e, a.isotope).is_none())
                    || !valid(a.p)
                    || !(-8..=8).contains(&a.q)
                    || a.query.as_ref().is_some_and(|q| !q.valid())
            })
            || d.figures.len() > 2048
            || d.figures.iter().any(|f| !f.valid())
            || d.plates.len() > 256
            || d.plates.iter().any(|p| !p.valid())
            || d.gels.len() > 256
            || d.gels.iter().any(|g| !g.valid())
            || d.notes.iter().any(|n| !valid(n.0) || !n.valid())
            || d.arrows
                .iter()
                .any(|a| !a.valid() || !valid(a.0) || !valid(a.1))
            || !crate::symbols::valid(&d)
            || !crate::annotate::valid(&d)
            || !d.display.bio.valid()
            || !crate::bio_display::valid(&d)
        {
            return Err("Unsupported atom, charge, size or coordinate".into());
        }
        let mut pairs = std::collections::HashSet::new();
        for &Bond(a, b, k) in &d.bonds {
            if a == b
                || a.max(b) >= d.atoms.len()
                || !(1..=crate::model::MAX_BOND_KIND).contains(&k) && !crate::query::is_query_bond(k)
                || !pairs.insert((a.min(b), a.max(b)))
            {
                return Err("Invalid bond".into());
            }
        }
        d.bond_meta.truncate(d.bonds.len());
        crate::symbols::sanitize(&mut d);
        crate::stoich::sanitize(&mut d);
        let atoms = d.atoms.len();
        d.ring_circles.retain(|r| r.iter().all(|&i| i < atoms));
        d.ring_fills.retain(|f| f.atoms.len() <= 64 && f.atoms.iter().all(|&i| i < atoms));
        d.palette.truncate(crate::colors::MAX_PALETTE);
        // Round-3 references into the atom list (stereo flags, linked
        // captions) and per-atom values read every frame.
        d.stereo_flags.retain(|f| f.atom < atoms && valid(f.offset));
        for n in &mut d.notes {
            if n.2.link.as_ref().is_some_and(|l| l.anchor >= atoms) {
                n.2.link = None
            }
        }
        crate::link_basis::sanitize(&mut d);
        for a in &mut d.atoms {
            if !a.label_angle.is_finite() {
                a.label_angle = 0.
            }
            a.label_angle %= 360.;
            if !a.z.is_finite() || a.z.abs() >= 1e6 {
                a.z = 0.
            }
            a.free_sites = a.free_sites.map(|n| n.min(9));
            // Link-node ranges as the Atom Properties menu sets them (R4-5).
            a.link = a.link.map(|(lo, hi)| (lo.clamp(1, 20), hi.clamp(lo.clamp(1, 20), 20)));
        }
        crate::objsettings::sanitize(&mut d);
        crate::groups::sanitize(&mut d);
        crate::attach::sanitize(&mut d);
        crate::annotate::sync(&mut d);
        crate::docprops::sanitize(&mut d);
        crate::cdxml_compat::sanitize(&mut d);
        crate::spectrum::prune(&mut d);
        crate::cdxml_attrs::sanitize(&mut d);
        crate::labeltext::sanitize(&mut d);
        crate::residue_labels::sanitize(&mut d);
        crate::resave::sanitize(&mut d);
        Ok(d)
    }
    fn xml(s: &str) -> Result<Self> {
        Self::xml_report(s).map(|r| r.0)
    }
    /// Reads CDXML, skipping (and counting) objects that cannot be read
    /// instead of failing the whole document (R6-1).
    pub fn xml_report(s: &str) -> Result<(Self, crate::cdxml_compat::Skipped)> {
        let (text, mut skipped) = crate::cdxml_compat::normalize(s)?;
        let xml = roxmltree::Document::parse_with_options(
            &text,
            roxmltree::ParsingOptions {
                allow_dtd: true,
                nodes_limit: 4_000_000,
            },
        )
        .map_err(|e| e.to_string())?;
        let root = xml.root_element();
        if !root.has_tag_name("CDXML") {
            return Err("Expected a CDXML document".into());
        }
        let scale = crate::cdxml_doc::model_bond(root) / root
            .attribute("BondLength")
            .unwrap_or("30")
            .trim()
            .parse::<f32>()
            .ok()
            .filter(|b| b.is_finite() && *b > 0.)
            .unwrap_or(30.);
        let mut d = Self::default();
        // Monomers the document carries, before any residue node (R14-4).
        let renames = crate::monomer_libs::read_root(root, &mut d);
        // Sequences in ChemDraw 23's monomer form are read last, as residue
        // chains (R15-2, `crate::monomer_form`).
        let monomer_frags = crate::monomer_form::fragments(root);
        let mut renames = renames;
        renames.extend(crate::monomer_form::read_definitions(root, &mut d, &monomer_frags));
        let mut map = HashMap::new();
        let colors = crate::captions::palette(root);
        let mut nested = Vec::new();
        let mut pending = Vec::new();
        // WP-A: objects per element (groups, arrow links) and graphics read last.
        let mut objects = vec![];
        let mut deferred = vec![];
        let mut grids = vec![];
        // Nickname and formula nodes kept as one labeled atom; their inner
        // fragment is skipped.
        let mut labeled: Vec<roxmltree::NodeId> = vec![];
        let mut bracketed = vec![];
        let inside_label = |n: roxmltree::Node, labeled: &[roxmltree::NodeId]| {
            n.ancestors().skip(1).any(|a| labeled.contains(&a.id()))
        };
        for n in root.descendants().filter(|n| n.is_element()) {
            // Plasmid map contents are read with the map (R6-5).
            if inside_label(n, &labeled) || crate::plasmid::inside(n) || crate::gel_marker::inside(n) || crate::monomer_form::inside(n, &monomer_frags) {
                continue;
            }
            match n.tag_name().name() {
                "n" => {
                    let mut label = crate::exchange_labels::node_label(n);
                    // A residue whose label is unknown here is read from
                    // the structure inside its node (R14-0).
                    if label.is_none() {
                        label = crate::nickname_read::label_from_inner(n);
                    }
                    if label.is_none() && n.attribute("NodeType") == Some("Fragment") {
                        // A one-port expanded group is expanded; others (a
                        // residue joined on two sides) keep their label.
                        // ChemDraw shows the label of a group holding a
                        // generic R ("OR", "CO2R"), so it stays contracted (R8-V).
                        if crate::cdxml_compat::ports(n) == 1 && !crate::visual_fix::generic_group(n) {
                            nested.push(n);
                            continue;
                        }
                        label = crate::cdxml_compat::text_label(n);
                        if label.is_none() {
                            nested.push(n);
                            continue;
                        }
                    }
                    if label.is_none()
                        && !matches!(
                            n.attribute("NodeType").unwrap_or("Element"),
                            "Element"
                                | "ExternalConnectionPoint"
                                | "MultiAttachment"
                                | "VariableAttachment"
                                | "ElementList"
                                | "GenericNickname"
                        )
                    {
                        // Node kinds Bondpaper has no model for keep their text.
                        label = crate::cdxml_compat::text_label(n);
                    }
                    let read = (|| -> Result<()> {
                        let e = match (&label, n.attribute("NodeType").unwrap_or("Element")) {
                            (Some(text), _) => text.as_str(),
                            (None, "ExternalConnectionPoint") => "*",
                            (None, "MultiAttachment" | "VariableAttachment") => "*",
                            (None, "ElementList")
                                if matches!(n.attribute("ElementList"), Some("7 8" | "8 7")) =>
                            {
                                "[N,O]"
                            }
                            (None, "GenericNickname") if n.attribute("GenericNickname") == Some("R") => {
                                "R"
                            }
                            (None, "ElementList" | "GenericNickname")
                                if crate::query::cdxml_node_element(n).is_some() =>
                            {
                                crate::query::cdxml_node_element(n).unwrap_or("C")
                            }
                            (None, "Element") => {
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
                        let id = n.attribute("id").ok_or("Missing id")?;
                        if map.contains_key(id) {
                            return Err("Duplicate id".into());
                        }
                        let p = point(n.attribute("p").ok_or("Missing position")?)? * scale;
                        let mut a = Self::default();
                        let i = a.add(p, e);
                        let atom = &mut a.atoms[i];
                        if let Some(text) = n.attribute("AtomNumber").filter(|t| !t.is_empty()) {
                            let show = n
                                .ancestors()
                                .find_map(|parent| parent.attribute("ShowAtomNumber"))
                                .unwrap_or("no");
                            atom.number.text = text.into();
                            atom.number.hidden = !matches!(show, "yes" | "true" | "1");
                        }
                        atom.fixed_h = n
                            .attribute("NumHydrogens")
                            .map(str::parse)
                            .transpose()
                            .map_err(|_| "Invalid hydrogen count")?;
                        atom.radical = Radical::from_xml(n.attribute("Radical").unwrap_or("None"))?;
                        atom.isotope = n
                            .attribute("Isotope")
                            .unwrap_or("0")
                            .parse()
                            .map_err(|_| "Invalid isotope")?;
                        atom.q = n
                            .attribute("Charge")
                            .unwrap_or("0")
                            .parse()
                            .map_err(|_| "Bad charge")?;
                        let mut atom = a.atoms.pop().ok_or("No atom")?;
                        let i = d.atoms.len();
                        crate::query::read_cdxml_atom(n, &mut atom);
                        atom.color = cdxml_color(n, &colors);
                        crate::reaction_flags::read_cdxml_atom(n, &mut atom);
                        crate::objsettings::read_cdxml_atom(n, &mut atom, scale);
                        crate::perspective::read_cdxml_atom(n, &mut atom, scale);
                        d.atoms.push(atom);
                        pending.extend(crate::attach::cdxml_pending(n, i));
                        map.insert(id, i);
                        Ok(())
                    })();
                    match read {
                        Ok(()) => {
                            if label.is_some() {
                                labeled.push(n.id())
                            }
                        }
                        Err(_) => skipped.add("atom"),
                    }
                }
                "t" if !n.ancestors().any(|x| x.has_tag_name("n") || x.has_tag_name("table") || x.has_tag_name("objecttag")) => {
                    let note = n
                        .attribute("p")
                        .ok_or_else(|| "Missing label position".to_string())
                        .and_then(point)
                        .and_then(|p| crate::captions::Caption::from_xml(n, p * scale, scale, &colors));
                    match note {
                        Ok(c) => {
                            d.notes.push(c);
                            objects.push((n.id(), crate::groups::Kind::Note, d.notes.len() - 1))
                        }
                        Err(_) => skipped.add("caption"),
                    }
                }
                "arrow" => {
                    let ends = n
                        .attribute("Tail3D")
                        .ok_or_else(|| "Missing arrow tail".to_string())
                        .and_then(point)
                        .and_then(|t| Ok((t * scale, point(n.attribute("Head3D").ok_or("Missing arrow head")?)? * scale)));
                    let Ok((tail, head)) = ends else {
                        skipped.add("arrow");
                        continue;
                    };
                    match crate::arrows::Shaft::from_xml(n, tail, head) {
                        Ok(mut a) => {
                            a.5.color = cdxml_color(n, &colors);
                            a.5.z = crate::visual_fix::z_attr(n);
                            d.arrows.push(a);
                            objects.push((n.id(), crate::groups::Kind::Arrow, d.arrows.len() - 1))
                        }
                        // An arrow style Bondpaper has no kind for is drawn
                        // as a line with the same arrowheads.
                        Err(_) => match crate::cdxml_compat::arrow_line(n, tail, head, scale, &colors) {
                            Some(f) => {
                                d.figures.push(f);
                                objects.push((n.id(), crate::groups::Kind::Figure, d.figures.len() - 1))
                            }
                            None => skipped.add("arrow"),
                        },
                    }
                }
                "graphic" if crate::cdxml_doc::deferred(n) => deferred.push(n),
                "tlcplate" => match crate::cdxml_doc::plate_from(n, scale, &colors) {
                    Ok(p) => d.plates.push(p),
                    Err(_) => skipped.add("TLC plate"),
                },
                "table" if crate::stoich::is_grid_xml(n) => grids.push(n),
                "gepplate" => match crate::gel::Gel::from_cdxml(n, scale, &colors) {
                    Ok(g) => d.gels.push(g),
                    Err(_) => skipped.add("gel"),
                },
                "graphic" | "curve" => match crate::figure_xml::from_xml(n, scale, &colors) {
                    Ok(Some(f)) => {
                        d.figures.push(f);
                        objects.push((n.id(), crate::groups::Kind::Figure, d.figures.len() - 1))
                    }
                    // (A curve that draws nothing is kept as written, R11-4.)
                    Ok(None) if crate::fidelity::degenerate_curve(n) => {}
                    Ok(None) | Err(_) => skipped.add(n.tag_name().name()),
                },
                // A 2D spectrum Bondpaper wrote as a picture (R13-8).
                "embeddedobject" => match crate::spectrum2d::from_cdxml(n, scale).or_else(|| crate::cdxml_compat::picture(n, scale)) {
                    Some(f) => {
                        d.figures.push(f);
                        objects.push((n.id(), crate::groups::Kind::Figure, d.figures.len() - 1))
                    }
                    None => skipped.add("embedded picture"),
                },
                "spectrum" => match crate::spectrum::from_cdxml(n, scale, &colors) {
                    Some(f) => {
                        d.figures.push(f);
                        objects.push((n.id(), crate::groups::Kind::Figure, d.figures.len() - 1))
                    }
                    None => skipped.add("spectrum"),
                },
                "bracketedgroup" => bracketed.push(n),
                // BioDraw shapes and plasmid maps (R6-5).
                "bioshape" | "plasmidmap" => {
                    let f = if n.has_tag_name("bioshape") {
                        crate::bioshapes::from_cdxml(n, scale, &colors)
                    } else {
                        crate::plasmid::from_cdxml(n, scale, &colors)
                    };
                    match f {
                        Some(f) => {
                            d.figures.push(f);
                            objects.push((n.id(), crate::groups::Kind::Figure, d.figures.len() - 1))
                        }
                        None => skipped.add(if n.has_tag_name("bioshape") { "bio shape" } else { "plasmid map" }),
                    }
                }
                _ => {}
            }
        }
        // A one-port expanded group aliases its enclosing ID to the atom beside the port.
        let mut ports = vec![];
        for group in nested.into_iter().rev() {
            let external: Vec<&str> = group
                .children()
                .filter(|n| n.has_tag_name("fragment"))
                .flat_map(|n| n.children())
                .filter(|n| n.attribute("NodeType") == Some("ExternalConnectionPoint"))
                .filter_map(|n| n.attribute("id"))
                .collect();
            // Ports are never atoms of the drawing.
            ports.extend(external.iter().filter_map(|p| map.get(p).copied()));
            let [port] = external[..] else {
                if !external.is_empty() {
                    skipped.add("expanded group")
                }
                continue;
            };
            let links: Vec<&str> = group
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
                })
                .collect();
            let (Some(id), [link]) = (group.attribute("id"), &links[..]) else {
                skipped.add("expanded group");
                continue;
            };
            match map.get(link).copied() {
                Some(atom) if !map.contains_key(id) => {
                    map.insert(id, atom);
                }
                _ => skipped.add("expanded group"),
            }
        }
        let mut z = vec![];
        let mut one_line = vec![];
        // The element of each bond, for the kept attributes (R9-R).
        let mut bond_nodes = vec![];
        for n in root.descendants().filter(|n| n.has_tag_name("b")) {
            if inside_label(n, &labeled) || crate::monomer_form::inside(n, &monomer_frags) {
                continue;
            }
            let id = |k: &str| map.get(n.attribute(k).unwrap_or("")).copied();
            let (Some(mut a), Some(mut b)) = (id("B"), id("E")) else {
                skipped.add("bond");
                continue;
            };
            let kind = match crate::query::cdxml_bond_kind(n) {
                Some(k) => Ok((k, false)),
                None => crate::exchange::bond_kind(
                    n.attribute("Order").unwrap_or(""),
                    n.attribute("Display").unwrap_or(""),
                    n.attribute("Display2").unwrap_or(""),
                ),
            };
            let (k, reverse) = match kind {
                Ok(x) => x,
                // A bond style without a Bondpaper kind stays a bond of
                // its order.
                Err(_) => crate::exchange::bond_kind(n.attribute("Order").unwrap_or(""), "", "").unwrap_or((1, false)),
            };
            if a == b || d.bonds.iter().any(|x| (x.0, x.1) == (a, b) || (x.0, x.1) == (b, a)) {
                // A second link between two residues (R14-2) is kept on
                // the first bond.
                if a == b || !crate::bio_forms::duplicate_bond(n, &mut d, a, b) {
                    skipped.add("bond");
                }
                continue;
            }
            if reverse {
                std::mem::swap(&mut a, &mut b)
            }
            d.bonds.push(Bond(a, b, k));
            bond_nodes.push((n.id(), reverse));
            let pos = crate::exchange::double_pos(n.attribute("DoublePosition").unwrap_or(""));
            if pos != DoublePos::Auto {
                d.set_double_pos(d.bonds.len() - 1, pos)
            }
            if let Some(c) = cdxml_color(n, &colors) {
                d.meta_mut(d.bonds.len() - 1).color = Some(c)
            }
            let last = d.bonds.len() - 1;
            crate::reaction_flags::read_cdxml_bond(n, &mut d, last);
            crate::query_ext::read_cdxml_bond(n, &mut d, last);
            crate::objsettings::read_cdxml_bond(n, &mut d, last, scale);
            crate::visual_fix::read_bond(n, &mut d, last, &mut one_line);
            z.push(n.attribute("Z").and_then(|v| v.parse::<i64>().ok()));
        }
        crate::visual_fix::settle_one_line(&mut d, &one_line);
        if ports.is_empty() {
            crate::exchange::apply_z(&mut d, &z);
        }
        let mut step = |r: Result<()>, what: &str| {
            if r.is_err() {
                skipped.add(what)
            }
        };
        step(crate::attach::resolve_cdxml(&mut d, pending, &map), "attachment");
        step(
            crate::cdxml_doc::finish(root, &mut d, deferred, &map, &mut objects, scale, &colors),
            "graphic",
        );
        // What a ChemDraw document keeps for writing it back (R9-R).
        crate::resave::read(root, &mut d, &map, &objects, &bond_nodes, scale, s);
        crate::stoich::read_cdxml(&mut d, &grids, scale);
        step(crate::annotate::read_cdxml(root, &mut d, &map, &objects, scale, &colors), "annotation");
        crate::docprops::read_cdxml(root, &mut d);
        d.style = crate::cdxml_doc::style_from(root);
        crate::objsettings::read_cdxml_root(root, &mut d);
        // Polymer brackets ChemDraw drew as two single brackets (R8-O).
        let paired_away = crate::figure_native::pair_group_brackets(root, &mut d, &bracketed, &objects);
        step(crate::brackets::resolve_cdxml(&mut d, &bracketed, &map), "bracket");
        crate::molquery::adopt_flag_captions(&mut d);
        let (ids, arrow_ids) = crate::cdxml_compat::step_ids(root, &d, &map, &objects);
        crate::cdxml_compat::read_schemes(root, &mut d, &ids, &arrow_ids);
        crate::spectrum::read_links(root, &mut d, &map, &objects);
        // Display attributes: shown stereo, label alignment and rotation,
        // atom maps, page set-up, linked captions (R7-1).
        crate::cdxml_attrs::read(root, &mut d, &map, &objects, scale);
        // Individual Definitions of captions, arrows and shapes (R9-5).
        crate::pagedef_user::read_cdxml(root, &mut d, &objects);
        // Document background colour (R8-F).
        crate::fills::read_root(root, &mut d, &colors);
        crate::visual_fix::read_root(root, &mut d);
        crate::cdxml_compat::read_colored_areas(root, &mut d, &map, &colors, &mut skipped);
        crate::highlight_xml::read(root, &mut d, &map, &colors);
        crate::residue_labels::read(root, &mut d, &map);
        crate::biopoly::read(root, &mut d);
        // Residues of carried monomers renamed on a clash (review 14).
        crate::monomer_libs::relabel(&mut d, &renames);
        crate::bio_display::read(root, &mut d, &map);
        // Bridge points and layout in the reference program's form (R14-2).
        crate::bio_forms::read(root, &mut d, &map);
        crate::blob::read(root, &mut d, &map);
        for &k in paired_away.iter().rev() {
            crate::groups::remove_object(&mut d, crate::groups::Kind::Figure, k)
        }
        ports.sort_unstable();
        ports.dedup();
        // Linked captions stay on their own atoms (R11-L).
        crate::link_basis::remove_atoms(&mut d, ports);
        crate::cdxml_compat::repair(&mut d, &mut skipped);
        // (A sequence that is no HELM, such as a monomer without a
        // structure, reads as labels: nothing is lost.)
        crate::monomer_form::read(root, &mut d, &monomer_frags, scale);
        crate::resave::seal(&mut d);
        // A document with nothing Bondpaper can read opens empty; the
        // open status lists what was left out.
        Ok((d, skipped))
    }
    /// The drawing as CDXML (`crate::cdxml_doc`).
    pub fn cdxml(&self) -> String {
        crate::cdxml_doc::write(self)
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
        check_plates(self, "sdf")?;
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
        // Attach Data fields as data S-groups (R4-6).
        if let Some(d) = crate::annotate::read_mol(s) {
            return d;
        }
        // Query features, polymer S-groups, R-groups, enhanced stereo (WP-I).
        if let Some(d) = crate::molquery::read(s) {
            return d;
        }
        let mut lines = s.lines().skip(3);
        let hdr = lines.next().ok_or("Missing counts")?;
        if hdr.contains("V3000") {
            let mut d = Self::mol(&crate::v3000::to_v2000(s)?)?;
            crate::attach::from_v3000(&mut d, &crate::v3000::endpoint_bonds(s)?)?;
            return Ok(d);
        }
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
            d.atoms[i].z = crate::perspective::mol_z(line);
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
            // Reaction stereo (64–66) and exact change (67–69) (WP-F).
            d.atoms[i].rxn.stereo = crate::reaction_flags::RxnStereo::from_mdl(
                crate::reaction_flags::mdl_column(line, 63),
            );
            d.atoms[i].rxn.change = crate::reaction_flags::mdl_column(line, 66) == 1;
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
            let k = crate::exchange::mol_kind(num(line, 6)?, num(line, 9).unwrap_or(0))?;
            d.bonds.push(Bond(
                num(line, 0)?.checked_sub(1).ok_or("Bad index")?,
                num(line, 3)?.checked_sub(1).ok_or("Bad index")?,
                k,
            ));
            // Reacting-centre status, bond columns 19–21 (WP-F).
            let rc = crate::reaction_flags::mdl_column(line, 18);
            if rc != 0 {
                d.meta_mut(d.bonds.len() - 1).rxn = crate::reaction_flags::RxnCenter::from_mdl(rc)
            }
        }
        let mut sgroups = crate::exchange_labels::Sgroups::default();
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
                sgroups.apply(&mut d);
                return Ok(d);
            }
            if sgroups.read(l)? {
                continue;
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
        // Attach Data fields as data S-groups (R4-6).
        if let Some(s) = crate::annotate::write_mol(self) {
            return s;
        }
        // Query features, polymer S-groups, R-groups, chiral flag (WP-I).
        if let Some(s) = crate::molquery::write_v2000(self) {
            return s;
        }
        if !self.attachments.is_empty() {
            // V2000 has no multicenter bonds (status note: attach::v2000_note).
            return crate::attach::without_nodes(self).to_mol();
        }
        if crate::labels::has_custom(self) {
            // The S-groups number the atoms of the same prepared drawing
            // (R19-P: a group may replace a drawn H terminus).
            let p = crate::residue_export::prepared(self)?;
            let mut s = crate::labels::expanded(&p).to_mol()?;
            s.truncate(s.len() - "M  END\n".len());
            return Ok(s + &crate::exchange_labels::mol_sgroups(&p) + "M  END\n");
        }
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
            "Bondpaper\n  Bondpaper          {}\n\n{:3}{:3}  0  0  0  0            999 V2000\n",
            crate::perspective::mol_dim(self),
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
                "{:10.4}{:10.4}{:10.4} {:3} 0  0  0  0  0{valence:3}  0  0  0{:3}{:3}{:3}\n",
                a.p.x / 32.,
                -a.p.y / 32.,
                crate::perspective::mol_column(a),
                a.e,
                a.map,
                a.rxn.stereo.mdl(),
                i32::from(a.rxn.change)
            )
        }
        for (n, &Bond(a, b, k)) in self.bonds.iter().enumerate() {
            if crate::query::is_query_bond(k) {
                return Err("MOL cannot retain this bond style".into());
            }
            let (ord, st, _) = crate::exchange::mol_bond(k);
            let rc = self.meta(n).rxn.mdl();
            s += &format!("{:3}{:3}{ord:3}{st:3}  0  0{rc:3}\n", a + 1, b + 1)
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
            .chain(self.figures.iter().flat_map(crate::bioshapes::extent))
            .chain(self.plates.iter().flat_map(|p| p.corners()))
            .chain(crate::annotate::extent(self))
            .chain(self.gels.iter().flat_map(|g| g.extent()))
            .chain(self.arrows.iter().flat_map(|a| a.path()))
            .chain(crate::stoich::corners(self))
            .chain(
                self.symbols
                    .iter()
                    .filter(|s| s.atom == crate::symbols::FREE)
                    .flat_map(|s| {
                        let r = crate::symbols::free_box(self, s);
                        [r.min.to_vec2(), r.max.to_vec2()]
                    })
                    .collect::<Vec<_>>(),
            )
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

/// TLC plates live in .bond, CDXML/CDX (WP-A) and the vector/raster exports;
/// refuse other chemistry formats instead of silently dropping them.
pub fn check_plates(d: &Doc, ext: &str) -> Result<()> {
    if (d.plates.is_empty() && d.gels.is_empty()) || matches!(ext, "bond" | "svg" | "png" | "pdf" | "cdxml" | "cdx") {
        Ok(())
    } else {
        Err("Use a project or drawing export to preserve TLC and gel plates".into())
    }
}
