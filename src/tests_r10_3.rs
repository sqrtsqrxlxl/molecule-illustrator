//! R10-3: gel band markers, plasmid MarkerAngle/MarkerOffset and linked
//! caption PositioningOffset survive Bondpaper's CDXML and CDX like ChemDraw
//! wrote them.
//!
//! The gated corpus test runs over every CDXML ChemDraw installs (nothing
//! is copied from those files): the multiset of `MarkerAngle`,
//! `MarkerOffset` and `chemicalproperty` `PositioningOffset` values, and
//! the gel markers (band value, caption text, caption point, arrow head),
//! must be the same in the original, in Bondpaper's CDXML and in
//! Bondpaper's CDX converted back. `objecttag` positioning (residue IDs
//! inside label nodes) is counted apart: it belongs to the label's inner
//! fragment (R10-2).
use crate::model::Doc;
use std::collections::BTreeMap;
use std::path::{Path, PathBuf};

fn chemdraw_dir() -> Option<PathBuf> {
    let base = std::env::var_os("ProgramData").map(PathBuf::from).unwrap_or_else(|| PathBuf::from("C:/ProgramData"));
    let d = base.join("RevvitySignalsSoftware/ChemDrawApplications/ChemDraw");
    d.is_dir().then_some(d)
}
fn walk(dir: &Path, out: &mut Vec<PathBuf>) {
    for e in std::fs::read_dir(dir).into_iter().flatten().flatten() {
        let p = e.path();
        if p.is_dir() {
            walk(&p, out)
        } else if p.extension().is_some_and(|x| x.eq_ignore_ascii_case("cdxml")) {
            out.push(p)
        }
    }
}

type Counts = BTreeMap<String, usize>;

/// The values R10-3 asks to carry, as "kind value" with their count.
fn values(xml: &str) -> Counts {
    let x = roxmltree::Document::parse_with_options(xml, roxmltree::ParsingOptions { allow_dtd: true, nodes_limit: 4_000_000 }).unwrap();
    let mut out = Counts::new();
    let mut add = |k: String| *out.entry(k).or_default() += 1;
    for n in x.descendants().filter(|n| n.is_element()) {
        match n.tag_name().name() {
            "plasmidmarker" => {
                for k in ["MarkerAngle", "MarkerOffset"] {
                    if let Some(v) = n.attribute(k) {
                        add(format!("{k} {v}"))
                    }
                }
            }
            "chemicalproperty" => {
                if let Some(v) = n.attribute("PositioningOffset") {
                    add(format!("PositioningOffset {} {v}", n.attribute("PositioningType").unwrap_or("")))
                }
            }
            "marker" if n.parent_element().is_some_and(|p| p.has_tag_name("gepband")) => {
                let t = n.children().find(|c| c.has_tag_name("t"));
                let a = n.children().find(|c| c.has_tag_name("arrow"));
                let text: String = t.map(|t| t.descendants().filter(|c| c.is_text()).filter_map(|c| c.text()).collect()).unwrap_or_default();
                add(format!(
                    "gel marker {} {text:?} p={} head={} tail={}",
                    n.parent_element().and_then(|b| b.attribute("BandValue")).unwrap_or(""),
                    t.and_then(|t| t.attribute("p")).unwrap_or(""),
                    a.and_then(|a| a.attribute("Head3D")).unwrap_or(""),
                    a.and_then(|a| a.attribute("Tail3D")).unwrap_or(""),
                ))
            }
            _ => {}
        }
    }
    out
}
/// Values only in `a`, and only in `b`.
fn diff(a: &Counts, b: &Counts) -> Vec<String> {
    let mut out = vec![];
    for (k, &n) in a {
        let m = b.get(k).copied().unwrap_or(0);
        if m != n {
            out.push(format!("{k}: {n} → {m}"))
        }
    }
    for (k, &m) in b {
        if !a.contains_key(k) {
            out.push(format!("{k}: 0 → {m}"))
        }
    }
    out
}

fn resaves(orig: &str) -> Result<(String, String), String> {
    let d = Doc::parse(orig, "cdxml")?;
    let xml = String::from_utf8(crate::savefmt::encode(&d, "cdxml", true, "")?).map_err(|e| e.to_string())?;
    let cdx = crate::savefmt::encode(&d, "cdx", true, "")?;
    Ok((xml, crate::cdx::to_cdxml(&cdx)?))
}

#[test]
fn chemdraw_corpus_keeps_marker_and_positioning_values() {
    let Some(dir) = chemdraw_dir() else { return };
    let mut files = vec![];
    walk(&dir, &mut files);
    files.sort();
    let mut problems = vec![];
    let mut total = Counts::new();
    for p in &files {
        let Ok(orig) = std::fs::read_to_string(p) else { continue };
        let want = values(&orig);
        if want.is_empty() {
            continue;
        }
        for (k, n) in &want {
            *total.entry(k.split(' ').next().unwrap_or("").to_string() + if k.starts_with("gel") { " marker" } else { "" }).or_default() += n
        }
        let name = p.strip_prefix(&dir).unwrap_or(p).display().to_string();
        match resaves(&orig) {
            Ok((xml, back)) => {
                for (how, text) in [("cdxml", xml), ("cdx", back)] {
                    for d in diff(&want, &values(&text)) {
                        problems.push(format!("{name} ({how}): {d}"))
                    }
                }
            }
            Err(e) => problems.push(format!("{name}: {e}")),
        }
    }
    println!("{total:?}");
    assert!(problems.is_empty(), "{}", problems.join("\n"));
}

// ------------------------------------------------------------------ fixtures
//
// Written by hand in ChemDraw's CDXML vocabulary.

/// Two copies of a peptide-like chain with a residue caption under each
/// residue, linked to that residue only (ChemDraw's basis is part of the
/// molecule), and a gel with a marked band.
const DOC: &str = r#"<?xml version="1.0" encoding="UTF-8"?>
<CDXML BondLength="14.4" CaptionSize="10"><colortable><color r="1" g="1" b="1"/><color r="0" g="0" b="0"/></colortable>
<fonttable><font id="3" charset="iso-8859-1" name="Arial"/></fonttable><page id="1">
<fragment id="10" Z="1"><n id="11" p="100 100" Z="2"/><n id="12" p="112.47 107.2" Z="3"/><n id="13" p="124.94 100" Z="4"/><n id="14" p="137.41 107.2" Z="5"/>
<b id="15" B="11" E="12" Z="6"/><b id="16" B="12" E="13" Z="7"/><b id="17" B="13" E="14" Z="8"/></fragment>
<t id="20" p="106.24 140" Z="9" Justification="Center"><s font="3" size="10" face="0">Gly</s></t>
<t id="21" p="131.18 140" Z="10" Justification="Center"><s font="3" size="10" face="0">Ala</s></t>
<chemicalproperty id="22" ChemicalPropertyDisplayID="20" ChemicalPropertyIsActive="no" ChemicalPropertyType="1" BasisObjects="11 12 15" PositioningType="offset" PositioningOffset="0 36.4"/>
<chemicalproperty id="23" ChemicalPropertyDisplayID="21" ChemicalPropertyIsActive="no" ChemicalPropertyType="1" BasisObjects="13 14 17" PositioningType="offset" PositioningOffset="0 36.4"/>
<gepplate id="30" TopLeft="200 100" TopRight="260 100" BottomRight="260 300" BottomLeft="200 300" ShowBorders="yes" Z="11" UnitID="2" StartRange="5" EndRange="300" ShowScale="yes">
<geplane id="31"><gepband id="32" BandValue="50" ShowValue="yes" Width="1966080" Height="131072"><marker id="33" TagType="Unknown" CaptionLineHeight="variable" Name="marker"><t id="33" p="232 180" BoundingBox="230 172.5 258 180.1" CaptionLineHeight="variable"><s font="3" size="9" color="0">50 kDa</s></t><arrow id="34" BoundingBox="230 178.4 231.1 179.5" FillType="None" ArrowheadType="Solid" Head3D="231 178.9 0" Tail3D="230.1 179 0"/></marker></gepband></geplane></gepplate>
</page></CDXML>"#;

#[test]
fn hand_written_document_keeps_its_values() {
    let want = values(DOC);
    assert_eq!(want.len(), 2, "{want:?}");
    assert_eq!(want.get("PositioningOffset offset 0 36.4"), Some(&2));
    let (xml, back) = resaves(DOC).unwrap();
    assert!(diff(&want, &values(&xml)).is_empty(), "{:?}", diff(&want, &values(&xml)));
    assert!(diff(&want, &values(&back)).is_empty(), "{:?}", diff(&want, &values(&back)));
    // And again from Bondpaper's own file.
    let (again, _) = resaves(&xml).unwrap();
    assert!(diff(&want, &values(&again)).is_empty(), "{:?}", diff(&want, &values(&again)));
}
