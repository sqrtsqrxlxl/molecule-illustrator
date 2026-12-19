//! CDXML document writer and the reader parts for document settings,
//! chemical symbols, delocalized ring circles, groups, electron-arrow links
//! and TLC plates (WP-A).
//!
//! Coordinates are written in printed points (`DrawingStyle::scale` points
//! per drawing unit) and the document attributes carry the drawing settings,
//! so a 14.4 pt ACS drawing exports `BondLength="14.4"`. The reader maps the
//! file's bond length to the model length `L` and restores the settings in
//! `DrawingStyle` (printed sizes are preserved).
use crate::{
    files::{atom_attributes, bond_attributes, color_attribute, escape, Result},
    groups::{Group, Kind},
    model::*,
    style::DrawingStyle,
    symbols::{SymKind, Symbol},
    tlc::{Lane, Plate, Spot},
};
use emath::{vec2, Vec2 as V};
use std::collections::HashMap;

/// A number with at most four decimals and no trailing zeros.
pub fn num(v: f32) -> String {
    let s = format!("{v:.4}");
    let s = s.trim_end_matches('0').trim_end_matches('.');
    if s == "-0" {
        "0".into()
    } else {
        s.into()
    }
}

/// ChemDraw symbol type, Bondpaper-only kind (private attribute) and the
/// atom properties the symbol stands for.
fn symbol_names(k: SymKind) -> (Option<&'static str>, Option<&'static str>, &'static [&'static str]) {
    use SymKind::*;
    match k {
        CirclePlus => (Some("CirclePlus"), None, &["Charge"]),
        Plus => (Some("Plus"), None, &["Charge"]),
        CircleMinus => (Some("CircleMinus"), None, &["Charge"]),
        Minus => (Some("Minus"), None, &["Charge"]),
        RadicalCation => (Some("RadicalCation"), None, &["Charge", "Radical"]),
        RadicalAnion => (Some("RadicalAnion"), None, &["Charge", "Radical"]),
        Radical => (Some("Electron"), None, &["Radical"]),
        LonePair => (Some("LonePair"), None, &[]),
        LonePairBar => (Some("LonePair"), Some("LonePairBar"), &[]),
        HDot => (Some("Electron"), Some("HDot"), &[]),
        HDash => (None, Some("HDash"), &[]),
        Diamond => (None, Some("Diamond"), &[]),
        Star => (None, Some("Star"), &[]),
        Wavy => (None, Some("Wavy"), &[]),
        Bead => (None, Some("Bead"), &[]),
    }
}
fn symbol_kind(n: roxmltree::Node) -> Option<SymKind> {
    use SymKind::*;
    if let Some(p) = n.attribute("BondpaperSymbol") {
        return [LonePairBar, HDot, HDash, Diamond, Star, Wavy, Bead]
            .into_iter()
            .find(|k| symbol_names(*k).1 == Some(p));
    }
    Some(match n.attribute("SymbolType")? {
        "CirclePlus" => CirclePlus,
        "Plus" => Plus,
        "CircleMinus" => CircleMinus,
        "Minus" => Minus,
        "RadicalCation" => RadicalCation,
        "RadicalAnion" => RadicalAnion,
        "Electron" => Radical,
        "LonePair" => LonePair,
        _ => return None,
    })
}

/// Centre and radius of the inner circle of a delocalized ring.
fn ring_circle(d: &Doc, r: &[usize]) -> (V, f32) {
    let c = r.iter().fold(V::ZERO, |s, &i| s + d.atoms[i].p) / r.len() as f32;
    let inner = (0..r.len())
        .map(|k| segment(c, d.atoms[r[k]].p, d.atoms[r[(k + 1) % r.len()]].p))
        .fold(f32::MAX, f32::min);
    (c, inner * 0.62)
}

fn plate_xml(p: &Plate, id: &mut usize, k: f32, at: &dyn Fn(V) -> V, colors: &mut Vec<[u8; 3]>) -> String {
    let pt = |v: V| {
        let q = at(v);
        format!("{} {}", num(q.x), num(q.y))
    };
    let [a, b, c, e] = p.corners();
    let yes = |v: bool| if v { "yes" } else { "no" };
    let travel = (p.origin_y() - p.front_y()).max(1e-3);
    let mut s = format!(
        r#"<tlcplate id="{id}" TopLeft="{}" TopRight="{}" BottomRight="{}" BottomLeft="{}" OriginFraction="{}" SolventFrontFraction="{}" ShowOrigin="{}" ShowSolventFront="{}" ShowBorders="{}" BondpaperRfLabels="{}" BondpaperOriginMarks="{}" BondpaperLaneLabels="{}" BondpaperSolvent="{}"{}{}>"#,
        pt(a),
        pt(b),
        pt(c),
        pt(e),
        num(p.base / p.size.y),
        num(p.front / p.size.y),
        yes(p.origin_line),
        yes(p.front_line),
        yes(p.border),
        yes(p.rf_labels),
        yes(p.origin_marks),
        yes(p.lane_labels),
        escape(&p.solvent),
        color_attribute(Some(p.spot_color), colors),
        crate::tlc::plate_xml_extra(p)
    );
    *id += 1;
    for lane in &p.lanes {
        s += &format!(r#"<tlclane id="{id}" BondpaperLabel="{}"{}>"#, escape(&lane.label), crate::tlc::lane_xml_extra(lane, k));
        *id += 1;
        for spot in &lane.spots {
            s += &format!(
                r#"<tlcspot id="{id}" Rf="{}" Width="{}" Height="{}" Tail="{}" ShowRf="{}"{}/>"#,
                num(spot.rf),
                num(spot.size * 2. * k),
                num(spot.ry() * 2. * k),
                num(spot.tail * travel * k),
                yes(p.rf_labels),
                crate::tlc::spot_xml(spot, colors)
            );
            *id += 1
        }
        s += "</tlclane>"
    }
    s + "</tlcplate>"
}

/// The drawing as CDXML.
pub fn write(d: &Doc) -> String {
    // A group that replaces a drawn H terminus on a residue's nitrogen
    // (R19-P, `residue_export::prepared`): the drawing without that H, as
    // the monomer form and every other export write it. Written as drawn,
    // the label's inner fragment had an over-full nitrogen (review-19:
    // Ac on H-Pro written in the text-label form).
    if let Ok(std::borrow::Cow::Owned(p)) = crate::residue_export::prepared(d) {
        return write(&p);
    }
    crate::kept_runs::reset();
    let st = d.style;
    let k = st.scale;
    let hash = if st.hash > 0. {
        format!(r#" HashSpacing="{}""#, num(st.hash * k))
    } else {
        String::new()
    };
    // Colour table, with the background colour first (R8-F).
    let mut colors = vec![[255, 255, 255], [0, 0, 0]];
    let background = crate::fills::root_attr(d, &mut colors);
    let mut s = format!(
        r#"<?xml version="1.0" encoding="UTF-8"?>
<CDXML BondLength="{}" LineWidth="{}" BoldWidth="{}"{hash} BondSpacing="{}" ChainAngle="{}" LabelFont="3" LabelSize="{}" LabelFace="96" CaptionFont="3" CaptionSize="{}"{}{}{background}>"#,
        num(st.bond_length * k),
        num(st.stroke * k),
        num(st.bold * k),
        num(st.spacing / st.bond_length * 100.),
        num(st.chain_angle),
        num(st.label * k),
        num(st.caption * k),
        crate::objsettings::root_cdxml(d),
        crate::cdxml_attrs::root_attrs(d),
    );
    if st.bond_length != crate::model::L {
        let at = s.rfind('>').unwrap_or(s.len());
        s.insert_str(at, &format!(r#" BondpaperBondLength="{}""#, num(st.bond_length)))
    }
    // Definitions of the monomers the residues use (R14-4) go on the root
    // once the fragments are written: those on a monomer node are not
    // repeated there (R16-1).
    // Page and coordinates: a ChemDraw document keeps its own, a new
    // drawing gets the pages it needs (R9-R).
    let place = crate::resave::place(d, k);
    let at = s.rfind('>').unwrap_or(s.len());
    let extra = crate::resave::root_attrs(d, &s, &place.bounds);
    s.insert_str(at, &extra);
    // Caption typefaces (WP-B Text ▸ Font); id 3 is always Arial. A
    // ChemDraw document keeps its label and caption fonts (R9-R).
    let (label_font, caption_font) = crate::resave::doc_fonts(d);
    for (name, font) in [("LabelFont", &label_font), ("CaptionFont", &caption_font)] {
        if let Some(f) = font {
            s = s.replacen(&format!(r#" {name}="3""#), &format!(r#" {name}="{}""#, crate::fonts::cdxml_id(Some(f))), 1)
        }
    }
    let root_close = s.rfind('>').unwrap_or(s.len());
    let mut on_nodes: Vec<(crate::monomers::PolymerType, String)> = vec![];
    s += &crate::fonts::cdxml_table(
        d.notes.iter().map(|n| n.2.font.as_deref()).chain(crate::labeltext::fonts(d)).chain([label_font.as_deref(), caption_font.as_deref()])
            .chain(crate::gel_marker::fonts(d)),
    );
    let insert = s.len();
    // The reader keeps Bondpaper's bond length (`model_bond`), so the
    // drawing reads back at its own size.
    let (origin, offset) = (place.origin, place.offset);
    let at = |p: V| (p - origin) * k + offset;
    let pos = |p: V| {
        let v = at(p);
        format!("{:.4} {:.4}", v.x, v.y)
    };
    s += &format!(r#"<page id="1"{}>"#, place.page);
    // Shown CIP descriptors written as object tags (R7-1).
    let stereo = crate::cdxml_attrs::Stereo::new(d);
    // Items: (xml, members); nickname and formula labels are nodes with an
    // inner fragment, so ChemDraw can expand them and Bondpaper keeps the label.
    let labels = crate::exchange_labels::Labels::new(d);
    let mut next = d.atoms.len() + 2;
    let mut items: Vec<(String, Vec<(Kind, usize)>)> = vec![];
    let mut loose: Vec<(String, Option<usize>)> = vec![];
    let mut bond_ids: HashMap<(usize, usize), usize> = HashMap::new();
    let mut second_ids: HashMap<usize, usize> = HashMap::new();
    let mut seen = vec![false; d.atoms.len()];
    // CDXML ids of each atom's fragment, of captions and of arrows, for
    // reaction schemes (R6-1).
    let mut fragment_of = vec![0; d.atoms.len()];
    let mut note_ids = vec![];
    let mut arrow_ids = vec![];
    for i in 0..d.atoms.len() {
        if seen[i] {
            continue;
        }
        let frag = next;
        // Parts of one ChemDraw fragment stay one fragment (R9-R).
        let group = crate::resave::fragment_atoms(d, i, &seen);
        // Kept fragment attributes (R9-R).
        let fh = group.iter().map(|&j| crate::resave::fragment_handle(d, j)).find(|&h| h != 0).unwrap_or(0);
        // A sequence read from ChemDraw's monomer form and not changed
        // since is written back as it was (R15-2).
        let mut kept_next = next + 1;
        let kept = crate::monomer_form::kept_xml(d, &group, frag, &mut kept_next, &pos).map(|xml| {
            let symbols = crate::monomer_write::node_symbols(&xml);
            (xml, symbols)
        });
        // Any other chain whose residues all resolve: ChemDraw 23's
        // monomer-node form (R16-1).
        let made = kept.or_else(|| crate::monomer_write::chain_xml(d, &group, frag, &mut kept_next, &pos));
        if let Some((xml, symbols)) = made {
            on_nodes.extend(symbols);
            next = kept_next;
            for &j in &group {
                seen[j] = true;
                fragment_of[j] = frag;
            }
            items.push((xml, group.iter().map(|&j| (Kind::Atom, j)).collect()));
            continue;
        }
        let mut x = format!(
            r#"<fragment id="{next}"{}{}>"#,
            crate::resave::keep_marker(d, fh),
            crate::biopoly::fragment_attrs(d, &group)
        );
        next += 1;
        for &j in &group {
            seen[j] = true;
            fragment_of[j] = frag;
            // Label text kept from ChemDraw (R8-T).
            let written = crate::labeltext::t_xml(d, j, &pos, &crate::cdxml_attrs::label_t_attrs(&d.atoms[j]), &mut colors);
            if let Some(xml) = labels.node(j, &pos, &mut next, written.as_deref()) {
                let xml = crate::cdxml_attrs::decorate_label_node(d, j, xml, &pos, &stereo, k);
                let mut xml = crate::highlight_xml::insert(xml, &crate::highlight_xml::atom_attr(d, j, &mut colors));
                crate::resave::insert_attrs(&mut xml, &crate::resave::node_extra(d, j));
                // The label node's own colour (R11-4).
                crate::resave::insert_attrs(&mut xml, &color_attribute(d.atoms[j].color, &mut colors));
                // Sequence residue and terminus attributes (R12-H2).
                crate::resave::insert_attrs(&mut xml, &crate::biopoly::node_attrs(d, j));
                x += &xml;
                continue;
            }
            let inner = written.unwrap_or_default() + &crate::cdxml_attrs::node_children(d, j, &pos, &stereo, k);
            x += &format!(
                r#"<n id="{}" p="{}"{} {}{}{}{}{}{}"#,
                j + 2,
                pos(d.atoms[j].p),
                crate::perspective::cdxml_xyz(d, j, &pos(d.atoms[j].p), k),
                crate::attach::cdxml_attributes(d, j)
                    .unwrap_or_else(|| atom_attributes(&d.atoms[j])),
                color_attribute(d.atoms[j].color, &mut colors),
                crate::objsettings::atom_cdxml(d, j),
                crate::cdxml_attrs::node_attrs(d, j),
                crate::highlight_xml::atom_attr(d, j, &mut colors) + &crate::resave::node_extra(d, j) + &crate::biopoly::node_attrs(d, j),
                if inner.is_empty() { "/>".to_string() } else { format!(">{inner}</n>") }
            )
        }
        for (bi, &Bond(a, b, kind)) in d.bonds.iter().enumerate() {
            if group.contains(&a) {
                let inner = crate::cdxml_attrs::bond_children(bi, &pos, &stereo);
                x += &format!(
                    r#"<b id="{next}" Z="{}" B="{}" E="{}" {}{}{}{}{}{}"#,
                    crate::exchange::z_order(d, bi),
                    a + 2,
                    b + 2,
                    bond_attributes(d, bi, kind),
                    color_attribute(d.meta(bi).color, &mut colors),
                    crate::objsettings::bond_cdxml(d, bi),
                    crate::cdxml_attrs::bond_attrs(d, bi),
                    crate::highlight_xml::bond_attr(d, bi, &mut colors) + &crate::resave::bond_extra(d, bi) + &crate::biopoly::bond_attrs(d, bi),
                    if inner.is_empty() { "/>".to_string() } else { format!(">{inner}</b>") }
                );
                bond_ids.insert((a.min(b), a.max(b)), next);
                next += 1;
                // A second link between two residues is a bond of its own
                // (R14-2, `crate::bio_forms::second_link_xml`).
                if let Some(xml) = crate::bio_forms::second_link_xml(d, bi, next, &crate::exchange::z_order(d, bi).to_string()) {
                    x += &xml;
                    second_ids.insert(bi, next);
                    next += 1
                }
            }
        }
        // Which bond each connection point of a residue node takes, in the
        // reference program's form (R14-2, `crate::bio_forms`).
        for &j in &group {
            let attr = labels.bond_ordering(j, &|a, b| bond_ids.get(&(a.min(b), a.max(b))).copied(), &|k| second_ids.get(&k).copied());
            crate::bio_forms::insert_node_attr(&mut x, j + 2, &attr);
        }
        // Ring fills and highlights (R6-1).
        x += &crate::cdxml_compat::colored_areas_xml(
            d,
            &group,
            &|a, b| bond_ids.get(&(a.min(b), a.max(b))).copied(),
            &mut |rgb| {
                let tag = color_attribute(Some(rgb), &mut colors);
                tag.trim_start_matches(" color=\"").trim_end_matches('"').parse().unwrap_or(0)
            },
            &mut next,
        );
        x += "</fragment>";
        for sym in d.symbols.iter().filter(|s| group.contains(&s.atom)) {
            let (ty, private, represents) = symbol_names(sym.kind);
            let c = at(sym.pos(d));
            // A symbol ChemDraw had in another group than its atom's is
            // written there (verify-11).
            let elsewhere = crate::resave::symbol_home(d, c.x, c.y, crate::groups::innermost(d, Kind::Atom, sym.atom));
            let whole = std::mem::take(&mut x);
            let c = format!("{} {}", num(c.x), num(c.y));
            x += &format!(r#"<graphic id="{next}" BoundingBox="{c} {c}" GraphicType="Symbol" BondpaperLayer="symbol""#);
            if let Some(z) = sym.z {
                x += &format!(r#" BondpaperZ="{z}""#)
            }
            if let Some(t) = ty {
                x += &format!(r#" SymbolType="{t}""#)
            }
            if let Some(p) = private {
                x += &format!(r#" BondpaperSymbol="{p}""#)
            }
            if sym.n != 0 {
                x += &format!(r#" BondpaperRank="{}""#, sym.n)
            }
            x += &color_attribute(crate::symbol_ink::color(d, sym), &mut colors);
            x += ">";
            for r in represents {
                x += &format!(r#"<represent object="{}" attribute="{r}"/>"#, sym.atom + 2)
            }
            x += "</graphic>";
            next += 1;
            match elsewhere {
                Some(h) => {
                    loose.push((std::mem::replace(&mut x, whole), h));
                }
                None => x = whole + &x,
            }
        }
        for r in d
            .ring_circles
            .iter()
            .filter(|r| crate::aromatic::valid(d, r) && group.contains(&r[0]))
        {
            let (c, rad) = ring_circle(d, r);
            let (a, b) = (at(c - V::splat(rad)), at(c + V::splat(rad)));
            x += &format!(
                r#"<graphic id="{next}" BondpaperLayer="ring" BoundingBox="{} {} {} {}" GraphicType="Oval" OvalType="Circle" Center3D="{} 0" MajorAxisEnd3D="{} 0" MinorAxisEnd3D="{} 0" LineWidth="{}"/>"#,
                num(a.x),
                num(a.y),
                num(b.x),
                num(b.y),
                pos(c),
                pos(c + vec2(rad, 0.)),
                pos(c + vec2(0., rad)),
                num(st.stroke * k)
            );
            next += 1
        }
        items.push((x, group.iter().map(|&j| (Kind::Atom, j)).collect()));
    }
    let monomers = crate::monomer_libs::root_attr_except(d, &on_nodes);
    s.insert_str(root_close, &monomers);
    // Free-standing reaction "+" signs (R4-2): a Plus symbol without a
    // represented atom.
    let mut plus_ids = vec![];
    for sym in d.symbols.iter().filter(|s| s.atom == crate::symbols::FREE) {
        plus_ids.push(next);
        let r = crate::symbols::free_box(d, sym);
        let (a, b) = (at(r.min.to_vec2()), at(r.max.to_vec2()));
        items.push((
            format!(
                r#"<graphic id="{next}" BondpaperLayer="symbol" BoundingBox="{} {} {} {}" GraphicType="Symbol" SymbolType="Plus"/>"#,
                num(a.x),
                num(a.y),
                num(b.x),
                num(b.y)
            ),
            vec![],
        ));
        next += 1
    }
    // Stoichiometry grids (R4-2).
    for g in 0..d.grids.len() {
        let mut xml = crate::stoich::to_cdxml(d, g, &mut next, &at, k);
        crate::resave::insert_attrs(&mut xml, r#" BondpaperLayer="top""#);
        items.push((xml, vec![]));
    }
    for (i, note) in d.notes.iter().enumerate() {
        // ChemDraw places a caption by its first baseline (R8-T).
        let anchor = note.baseline_anchor(d.style.caption);
        let mut xml = note.xml(&pos(anchor), next, d.style, &mut colors);
        crate::resave::insert_attrs(&mut xml, &crate::resave::object_marker(d, note.2.keep, note));
        crate::resave::insert_attrs(&mut xml, &crate::pagedef_user::attr(note.2.page_def));
        crate::resave::insert_attrs(&mut xml, &crate::node_display::line_heights_attr(&note.2.chem_heights));
        items.push((xml, vec![(Kind::Note, i)]));
        note_ids.push(next);
        next += 1;
    }
    let target_id = |t: crate::arrows::Target| match t {
        crate::arrows::Target::Atom(i) => Some(i + 2),
        crate::arrows::Target::Bond(a, b) => bond_ids.get(&(a.min(b), a.max(b))).copied(),
    };
    // Arrows ChemDraw draws under a shape take that shape's Z (R8-V).
    let mut under = vec![];
    for (i, arrow) in d.arrows.iter().enumerate() {
        // Shaft spacings in hundredths of the line width written here.
        let arrow = &crate::fills::for_line_width(arrow, arrow.5.line_width.unwrap_or(st.stroke));
        let mut props = arrow.attributes(&pos) + &color_attribute(arrow.5.color, &mut colors) + &crate::cdxml_attrs::arrow_attrs(arrow, k);
        for (name, slot) in [("BondpaperTail", arrow.6.from), ("BondpaperHead", arrow.6.to)] {
            if let Some(id) = slot.and_then(|a| target_id(a.target)) {
                props += &format!(r#" {name}="{id}""#)
            }
        }
        if let Some(j) = crate::visual_fix::arrow_figure(d, i) {
            under.push((items.len(), j))
        }
        items.push((
            format!(
                r#"<arrow id="{next}"{}{} Tail3D="{} 0" Head3D="{} 0" {props}/>"#,
                crate::resave::stacked_marker(d, arrow.5.keep, &d.arrows[i], d.arrows[i].5.z),
                crate::pagedef_user::attr(arrow.5.page_def),
                pos(arrow.0),
                pos(arrow.1)
            ),
            vec![(Kind::Arrow, i)],
        ));
        arrow_ids.push(next);
        next += 1
    }
    // Graphic id of each figure, for the bracket attachments (R7-3).
    let mut figure_ids = vec![0; d.figures.len()];
    for (i, f) in d.figures.iter().enumerate() {
        // Bio shapes and plasmid maps number their own elements (R6-5).
        let mut xml = match &f.bio {
            Some(b) => crate::bioshapes::to_xml(f, b, &mut next, &at, k, &mut colors),
            None => {
                next += 1;
                figure_ids[i] = next - 1;
                crate::figure_xml::to_xml(f, next - 1, &at, k, &mut colors)
            }
        };
        crate::resave::insert_attrs(&mut xml, &crate::resave::stacked_marker(d, f.look.keep, f, f.look.z));
        crate::resave::insert_attrs(&mut xml, &crate::pagedef_user::attr(f.look.page_def));
        items.push((xml, vec![(Kind::Figure, i)]));
    }
    for (item, j) in under {
        if figure_ids[j] != 0 {
            crate::visual_fix::with_z(&mut items[item].0, figure_ids[j])
        }
    }
    for p in &d.plates {
        items.push((plate_xml(p, &mut next, k, &at, &mut colors), vec![]));
    }
    // Tables, annotations and attached data (R4-6).
    items.extend(crate::table::cdxml(d, &mut next, &at, k, &mut colors).into_iter().map(|x| (x, vec![])));
    crate::annotate::cdxml_patch(d, &mut items, &mut next, &pos, k, &mut colors);
    for g in &d.gels {
        items.push((g.to_cdxml(&mut next, k, &at, &mut colors, d.style), vec![]));
    }
    // Polymer bracket S-groups and stereo flags (WP-I).
    let bond_id = |b: usize| d.bonds.get(b).and_then(|b| bond_ids.get(&(b.0.min(b.1), b.0.max(b.1))).copied());
    items.push((crate::brackets::cdxml_extras(d, &pos, &mut next, &figure_ids, &bond_id), vec![]));
    // Groups nest their members; an item goes into the deepest group that
    // holds all of its objects.
    let depth = |g: usize| {
        let mut n = 0;
        let mut x = d.groups[g].parent;
        while let Some(p) = x {
            n += 1;
            x = d.groups.get(p).and_then(|q| q.parent);
            if n > d.groups.len() {
                break;
            }
        }
        n
    };
    let mut home: Vec<Option<usize>> = items
        .iter()
        .map(|(_, members)| {
            if members.is_empty() {
                return None;
            }
            (0..d.groups.len())
                .filter(|&g| members.iter().all(|&(k, i)| d.groups[g].has(k, i)))
                .max_by_key(|&g| depth(g))
        })
        .collect();
    // Items keep their order: a group opens where its first item comes.
    fn emit(
        d: &Doc,
        c: Option<usize>,
        items: &[(String, Vec<(Kind, usize)>)],
        home: &[Option<usize>],
        next: &mut usize,
        out: &mut String,
        level: usize,
    ) {
        if level > d.groups.len() {
            return;
        }
        // The child of `c` on the way from `c` down to group `h`.
        let child = |h: Option<usize>| -> Option<Option<usize>> {
            let mut x = h;
            for _ in 0..=d.groups.len() {
                if x == c {
                    return Some(None);
                }
                let g = x?;
                if d.groups[g].parent == c {
                    return Some(Some(g));
                }
                x = d.groups[g].parent
            }
            None
        };
        let open = |g: usize, out: &mut String, next: &mut usize| {
            *out += &format!(
                r#"<group id="{next}"{}{}>"#,
                if d.groups[g].integral { r#" Integral="yes""# } else { "" },
                crate::resave::keep_marker(d, d.groups[g].keep)
            );
            *next += 1;
            emit(d, Some(g), items, home, next, out, level + 1);
            *out += "</group>"
        };
        let mut done = vec![false; d.groups.len()];
        for (i, item) in items.iter().enumerate() {
            match child(home[i]) {
                Some(None) => *out += &item.0,
                Some(Some(g)) if !done[g] => {
                    done[g] = true;
                    open(g, out, next)
                }
                _ => {}
            }
        }
        for (g, group) in d.groups.iter().enumerate() {
            if group.parent == c && Some(g) != c && !done[g] {
                open(g, out, next)
            }
        }
    }
    // Curves that draw nothing, kept from ChemDraw (R11-4).
    for (x, g) in crate::fidelity::kept_curves(d, &mut next) {
        items.push((x, vec![]));
        home.push(g);
    }
    // Symbols in another group than their atom's (verify-11).
    for (x, g) in loose {
        items.push((x, vec![]));
        home.push(g);
    }
    emit(d, None, &items, &home, &mut next, &mut s, 0);
    s += &crate::cdxml_compat::schemes_xml(d, &fragment_of, &note_ids, &arrow_ids, &plus_ids, &mut next);
    // Mapped reactions and linked captions (R7-1).
    s += &crate::cdxml_attrs::page_xml(d, &fragment_of, &note_ids, &bond_ids, &arrow_ids, &plus_ids, &mut next, &at);
    // (Also when anything names an entry: a gel's black is entry 3,
    // verify-11.)
    if !d.notes.is_empty() || !d.figures.is_empty() || colors.len() > 2 || names_colour_entry(&s) {
        s.insert_str(insert, &crate::captions::color_table(&colors));
    }
    // Document annotations go where the ChemDraw document had them: on
    // its page, or (Bondpaper's own files) after it (R10-2).
    let on_page = crate::resave::annotations_on_page(d);
    let notes = crate::annotate::cdxml_document(d, &mut next);
    let (inside, after) = if on_page { (notes, String::new()) } else { (String::new(), notes) };
    // Document properties last, in ChemDraw's form (R11-3).
    let props = crate::docprops::cdxml(d, &mut next);
    let s = s + &inside + "</page>" + &after + &props + "</CDXML>";
    // Drawing order and kept attributes (R9-R); kept font names get this
    // file's ids (R11-0).
    let mut s = crate::kept_fonts::resolve(crate::resave::finish(s, d));
    // Every font a written run or text object names (R11-2: kept runs,
    // Symbol; R11-0: kept CaptionFont and inner labels).
    crate::kept_runs::fonts_used(&mut s);
    // Colours of kept elements get this file's indices (R11-4).
    crate::fidelity::resolve_colours(s)
}

// ------------------------------------------------------------------ reading

fn attr_f32(n: roxmltree::Node, k: &str) -> Option<f32> {
    n.attribute(k)?.trim().parse::<f32>().ok().filter(|v| v.is_finite())
}
fn pair(n: roxmltree::Node, k: &str) -> Option<V> {
    let v: Vec<f32> = n
        .attribute(k)?
        .split_whitespace()
        .map(|x| x.parse().ok())
        .collect::<Option<_>>()?;
    (v.len() >= 2).then(|| vec2(v[0], v[1]))
}

/// Model length of one bond of the document: `L`, or for a drawing
/// Bondpaper wrote with another bond length, that length
/// (`BondpaperBondLength`, R8-4). Reading in these units keeps every
/// position and size of Bondpaper's own drawing as it was: scaling such a
/// drawing to `L` moved a far-off table past the ±1e6 coordinate limit and
/// widened its columns.
pub fn model_bond(root: roxmltree::Node) -> f32 {
    attr_f32(root, "BondpaperBondLength").filter(|b| (10.0..=200.).contains(b)).unwrap_or(L)
}

/// Drawing settings from the CDXML document attributes (ChemDraw defaults
/// for missing ones). Bonds of `BondLength` points become `L` units
/// ([`model_bond`] units in a Bondpaper file).
pub fn style_from(root: roxmltree::Node) -> DrawingStyle {
    let get = |k: &str, default: f32| attr_f32(root, k).filter(|v| *v > 0.).unwrap_or(default);
    let bond = get("BondLength", 30.).clamp(2.4, 192.);
    let unit = model_bond(root);
    let s = bond / unit;
    DrawingStyle {
        scale: s,
        bond_length: unit,
        stroke: (get("LineWidth", 1.) / s).clamp(0.5, 4.),
        bold: (get("BoldWidth", 4.) / s).clamp(1., 16.),
        hash: attr_f32(root, "HashSpacing")
            .filter(|v| *v > 0.)
            .map_or(0., |h| (h / s).clamp(2., 24.)),
        spacing: (get("BondSpacing", 18.) / 100. * L).clamp(3., 12.),
        chain_angle: get("ChainAngle", 120.).clamp(60., 180.),
        label: (get("LabelSize", 10.) / s).clamp(6., 48.),
        caption: (get("CaptionSize", 10.) / s).clamp(6., 48.),
        ..DrawingStyle::default()
    }
}

/// Graphics handled after all atoms are known: chemical symbols and ovals
/// that may be ring circles.
pub fn deferred(n: roxmltree::Node) -> bool {
    match n.attribute("GraphicType") {
        Some("Symbol") => true,
        Some("Oval") => {
            n.attribute("OvalType").is_some_and(|t| t.contains("Circle"))
                && n.attribute("BondpaperKind").is_none()
        }
        _ => false,
    }
}

/// A TLC plate from `<tlcplate>`; `scale` converts points to drawing units.
pub fn plate_from(n: roxmltree::Node, scale: f32, colors: &[[u8; 3]]) -> Result<Plate> {
    let corner = |k: &str| pair(n, k).map(|v| v * scale);
    let (a, c) = match (corner("TopLeft"), corner("BottomRight")) {
        (Some(a), Some(c)) => (a, c),
        _ => return Err("TLC plate without corners".into()),
    };
    let lo = a.min(c);
    // A plate drawn at another bond length can come out below the smallest
    // plate size once scaled; it is read at that size instead of refused.
    let size = (a - c).abs().max(V::new(20., 40.));
    let yes = |k: &str, default: bool| n.attribute(k).map_or(default, |v| v == "yes");
    let mut p = Plate::new(lo, 1);
    p.size = size;
    p.base = attr_f32(n, "OriginFraction").unwrap_or(0.12).clamp(0., 0.45) * size.y;
    p.front = attr_f32(n, "SolventFrontFraction").unwrap_or(0.1).clamp(0., 0.45) * size.y;
    p.origin_line = yes("ShowOrigin", true);
    p.front_line = yes("ShowSolventFront", true);
    p.border = yes("ShowBorders", true);
    p.rf_labels = yes("BondpaperRfLabels", true);
    p.origin_marks = yes("BondpaperOriginMarks", true);
    p.lane_labels = yes("BondpaperLaneLabels", true);
    crate::tlc::plate_from_extra(n, &mut p);
    p.solvent = n.attribute("BondpaperSolvent").unwrap_or("").chars().take(200).collect();
    if let Some(c) = n
        .attribute("color")
        .and_then(|v| v.parse::<usize>().ok())
        .and_then(|i| i.checked_sub(2))
        .and_then(|i| colors.get(i))
    {
        p.spot_color = *c
    }
    let travel = (p.origin_y() - p.front_y()).max(1e-3);
    p.lanes = n
        .children()
        .filter(|l| l.has_tag_name("tlclane"))
        .take(64)
        .enumerate()
        .map(|(i, l)| Lane {
            label: l
                .attribute("BondpaperLabel")
                .map(|s| s.chars().take(64).collect())
                .unwrap_or_else(|| ((b'A' + (i % 26) as u8) as char).to_string()),
            offset: crate::tlc::lane_offset_from(l, scale),
            spots: l
                .children()
                .filter(|s| s.has_tag_name("tlcspot"))
                .take(64)
                .map(|s| {
                    let mut spot = Spot {
                        rf: attr_f32(s, "Rf").unwrap_or(0.5).clamp(0., 1.),
                        size: (attr_f32(s, "Width").unwrap_or(12. / scale) * scale / 2.).clamp(1., 60.),
                        tail: (attr_f32(s, "Tail").unwrap_or(0.) * scale / travel).clamp(0., 1.),
                        ..Spot::default()
                    };
                    crate::tlc::spot_from_xml(s, &mut spot, scale, colors);
                    spot
                })
                .collect(),
        })
        .collect();
    if p.lanes.is_empty() {
        p.lanes.push(Lane::default())
    }
    if !p.valid() {
        return Err("Invalid TLC plate".into());
    }
    Ok(p)
}

/// True when CDXML text `s` has a `color`/`bgcolor` naming a colour table
/// entry (2 or more).
fn names_colour_entry(s: &str) -> bool {
    s.match_indices("color=\"").any(|(i, m)| s[i + m.len()..].split('"').next().and_then(|v| v.trim().parse::<u32>().ok()).is_some_and(|v| v >= 2))
}

/// The innermost `<group>` around element `n`, if any.
fn innermost_group(n: roxmltree::Node) -> Option<roxmltree::NodeId> {
    n.ancestors().skip(1).find(|a| a.has_tag_name("group")).map(|g| g.id())
}

/// The innermost group of each atom read from a node of `root`.
fn innermost_groups(root: roxmltree::Node, map: &HashMap<&str, usize>) -> HashMap<usize, Option<roxmltree::NodeId>> {
    root.descendants()
        .filter(|n| n.has_tag_name("n"))
        .filter_map(|n| Some((*map.get(n.attribute("id")?)?, innermost_group(n))))
        .collect()
}

/// The atom nearest `p` within `r`, preferring one for which `same` holds.
fn near_in_group(d: &Doc, p: V, r: f32, same: impl Fn(usize) -> bool) -> Option<usize> {
    let close = || d.atoms.iter().enumerate().map(|(i, a)| (i, (a.p - p).length())).filter(|(_, x)| *x < r);
    close().filter(|(i, _)| same(*i)).min_by(|a, b| a.1.total_cmp(&b.1)).or_else(|| close().min_by(|a, b| a.1.total_cmp(&b.1))).map(|a| a.0)
}

/// Restores symbols, ring circles, arrow links and groups once every object
/// of the CDXML page was read. `objects` lists the captions, arrows and
/// figures created per element; figures made from unmatched ovals are added.
pub fn finish(
    root: roxmltree::Node,
    d: &mut Doc,
    deferred: Vec<roxmltree::Node>,
    map: &HashMap<&str, usize>,
    objects: &mut Vec<(roxmltree::NodeId, Kind, usize)>,
    scale: f32,
    colors: &[[u8; 3]],
) -> Result<()> {
    let mut bonds: HashMap<&str, (usize, usize)> = HashMap::new();
    for b in root.descendants().filter(|n| n.has_tag_name("b")) {
        if let (Some(id), Some(x), Some(y)) = (
            b.attribute("id"),
            b.attribute("B").and_then(|v| map.get(v)),
            b.attribute("E").and_then(|v| map.get(v)),
        ) {
            bonds.insert(id, (*x, *y));
        }
    }
    let all: Vec<usize> = (0..d.atoms.len()).collect();
    let mut rings: Option<Vec<Vec<usize>>> = None;
    let mut atom_groups: Option<HashMap<usize, Option<roxmltree::NodeId>>> = None;
    for n in deferred {
        if n.attribute("GraphicType") == Some("Symbol") {
            // Daggers are figures (R8-O).
            if n.attribute("SymbolType").and_then(crate::figure_native::dagger_kind).is_some() {
                if let Ok(Some(f)) = crate::figure_xml::from_xml(n, scale, colors) {
                    d.figures.push(f);
                    objects.push((n.id(), Kind::Figure, d.figures.len() - 1))
                }
                continue;
            }
            let Some(kind) = symbol_kind(n) else { continue };
            let bb: Vec<f32> = n
                .attribute("BoundingBox")
                .unwrap_or("")
                .split_whitespace()
                .filter_map(|v| v.parse().ok())
                .collect();
            if bb.len() != 4 {
                continue;
            }
            // A charge or electron sits at the box's first point (R9-V).
            let c = crate::symbol_ink::position(kind, &bb) * scale;
            let linked = n
                .children()
                .filter(|r| r.has_tag_name("represent"))
                .find_map(|r| map.get(r.attribute("object")?).copied());
            // A Plus representing no atom is a reaction "+" (R4-2).
            if kind == SymKind::Plus && !n.children().any(|r| r.has_tag_name("represent")) {
                d.symbols.push(crate::symbols::free_plus(c));
                continue;
            }
            // A symbol that represents no atom goes with the nearest atom
            // of its own ChemDraw group, so it is written back in that
            // group (verify-11: Carbon Hybridization's lone pairs).
            let Some(atom) = linked.or_else(|| {
                let groups = atom_groups.get_or_insert_with(|| innermost_groups(root, map));
                let own = innermost_group(n);
                near_in_group(d, c, 2. * L, |i| groups.get(&i).copied() == Some(own))
            }) else {
                continue;
            };
            d.symbols.push(Symbol {
                atom,
                kind,
                offset: c - d.atoms[atom].p,
                n: n.attribute("BondpaperRank").and_then(|v| v.parse().ok()).unwrap_or(0),
                z: crate::visual_fix::z_attr(n),
                ink: crate::symbol_ink::read(n, colors),
            });
            continue;
        }
        // An oval centred in an aromatic ring is its delocalization circle.
        let center = pair(n, "Center3D").or_else(|| {
            let bb: Vec<f32> = n
                .attribute("BoundingBox")?
                .split_whitespace()
                .filter_map(|v| v.parse().ok())
                .collect();
            (bb.len() == 4).then(|| vec2(bb[0] + bb[2], bb[1] + bb[3]) * 0.5)
        });
        let rings = rings.get_or_insert_with(|| crate::aromatic::rings_among(d, &all));
        let hit = center.map(|c| c * scale).and_then(|c| {
            rings.iter().find(|r| {
                let (rc, rad) = ring_circle(d, r);
                (rc - c).length() < 0.2 * L.max(rad) && !d.ring_circles.contains(r)
            })
        });
        match hit {
            Some(r) if crate::aromatic::valid(d, r) => d.ring_circles.push(r.clone()),
            _ => {
                if let Some(f) = crate::figure_xml::from_xml(n, scale, colors)? {
                    d.figures.push(f);
                    objects.push((n.id(), Kind::Figure, d.figures.len() - 1))
                }
            }
        }
    }
    // Figures in ChemDraw's drawing order, so a page-size background shape
    // stays behind the rest (R8-F).
    crate::fills::sort_by_z(root, d, objects);
    // Electron-pushing arrow links.
    let target = |id: &str| -> Option<crate::arrows::Target> {
        if let Some(&(a, b)) = bonds.get(id) {
            return Some(crate::arrows::Target::Bond(a, b));
        }
        map.get(id).map(|&i| crate::arrows::Target::Atom(i))
    };
    for &(node, kind, i) in objects.iter() {
        if kind != Kind::Arrow {
            continue;
        }
        let Some(n) = root.document().get_node(node) else { continue };
        for (name, end) in [("BondpaperTail", 0), ("BondpaperHead", 1)] {
            let Some(t) = n.attribute(name).and_then(target) else { continue };
            let Some(p) = t.pos(d) else { continue };
            let s = &mut d.arrows[i];
            let anchor = crate::arrows::Anchor {
                target: t,
                offset: if end == 0 { s.0 } else { s.1 } - p,
            };
            if end == 0 {
                s.6.from = Some(anchor)
            } else {
                s.6.to = Some(anchor)
            }
        }
    }
    // Groups, in document order (parents first).
    let groups: Vec<roxmltree::Node> = root.descendants().filter(|n| n.has_tag_name("group")).collect();
    for g in &groups {
        let inside = |id: roxmltree::NodeId| {
            root.document()
                .get_node(id)
                .is_some_and(|x| x.ancestors().any(|a| a == *g))
        };
        let mut group = Group {
            integral: g.attribute("Integral") == Some("yes"),
            parent: g
                .ancestors()
                .skip(1)
                .find(|a| a.has_tag_name("group"))
                .and_then(|a| groups.iter().position(|x| *x == a)),
            ..Default::default()
        };
        for n in g.descendants().filter(|n| n.has_tag_name("n")) {
            if let Some(&i) = n.attribute("id").and_then(|id| map.get(id)) {
                if !group.atoms.contains(&i) {
                    group.atoms.push(i)
                }
            }
        }
        for &(node, kind, i) in objects.iter() {
            if inside(node) {
                match kind {
                    Kind::Note => group.notes.push(i),
                    Kind::Figure => group.figures.push(i),
                    Kind::Arrow => group.arrows.push(i),
                    Kind::Atom => {}
                }
            }
        }
        d.groups.push(group)
    }
    Ok(())
}
