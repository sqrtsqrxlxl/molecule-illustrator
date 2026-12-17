//! R12-2: reading CDX that ChemDraw wrote (the clipboard and Office path).
//!
//! Every corpus test before round 12 started from CDXML. Here every CDX
//! ChemDraw installs (templates `.ctp`, style sheets `.cds`, the HTML
//! examples) and, when the lead has saved them, ChemDraw's own CDX of the
//! 36 Samples are read; each must read without error, with every property
//! and object either decoded or listed in `cdx::IGNORED_PROPS` with the reason, and
//! must come back the same through Bondpaper's CDX and CDXML. For a Sample
//! with a CDX twin, Bondpaper's reading of the CDX is diffed against
//! ChemDraw's own CDXML with the R11-4 differ, which is the reading-side
//! equivalent of the resave corpus tests. Nothing is copied from the
//! installed files; the fixtures at the end are written by hand.
use crate::model::Doc;
use crate::tests_r11_a4::{diff, Diff, Table};
use crate::tests_r9_r::{chemdraw_dir, compare};
use std::collections::BTreeMap;
use std::path::{Path, PathBuf};

/// The lead's ChemDraw Save As CDX of the Samples (complete once DONE.txt is
/// there), and the folder of the matching ChemDraw CDXML.
fn sample_twins() -> Option<(PathBuf, PathBuf)> {
    let base = std::env::var_os("R12C1_CDX").map(PathBuf::from).unwrap_or_else(|| PathBuf::from("C:/Users/Forre/AppData/Local/Temp/claude/s/791711847535/scratchpad/cdx_samples"));
    let xml = std::env::var_os("R12C1_CDXML").map(PathBuf::from).unwrap_or_else(|| PathBuf::from("C:/Users/Forre/AppData/Local/Temp/claude/s/791711847535/scratchpad/visual/samples"));
    (base.join("DONE.txt").is_file() || std::env::var_os("R12C1_PARTIAL").is_some()).then_some((base, xml))
}

fn files_in(dir: &Path, exts: &[&str], out: &mut Vec<PathBuf>) {
    for e in std::fs::read_dir(dir).into_iter().flatten().flatten() {
        let p = e.path();
        if p.is_file() && p.extension().and_then(|x| x.to_str()).is_some_and(|x| exts.iter().any(|e| x.eq_ignore_ascii_case(e))) {
            out.push(p)
        }
    }
}

/// Every ChemDraw-written CDX on this machine.
pub(crate) fn corpus() -> Vec<PathBuf> {
    let mut out = vec![];
    if let Some(dir) = chemdraw_dir() {
        files_in(&dir.join("ChemDraw Items"), &["ctp", "cds"], &mut out);
    }
    let pf = std::env::var_os("ProgramFiles").map(PathBuf::from).unwrap_or_else(|| PathBuf::from("C:/Program Files"));
    let apps = pf.join("RevvitySignalsSoftware/ChemDrawApplications");
    files_in(&apps.join("ChemDraw/Html"), &["cdx"], &mut out);
    files_in(&apps.join("Chem3D/Html/Models"), &["cdx"], &mut out);
    if let Some((dir, _)) = sample_twins() {
        files_in(&dir, &["cdx"], &mut out);
    }
    out.retain(|p| std::fs::read(p).is_ok_and(|b| b.starts_with(b"VjCD")));
    out.sort();
    out
}

/// Bondpaper's CDXML of a CDX document and that drawing read back through
/// Bondpaper's own CDX and CDXML.
fn round_trip(cdx: &[u8]) -> Result<(String, String, String), String> {
    let d = Doc::from_cdx(cdx)?;
    let xml = String::from_utf8(crate::savefmt::encode(&d, "cdxml", true, "")?).map_err(|e| e.to_string())?;
    let out = crate::savefmt::encode(&d, "cdx", true, "")?;
    let via_cdx = Doc::from_cdx(&out)?;
    let via_xml = Doc::parse(&xml, "cdxml")?;
    let a = String::from_utf8(crate::savefmt::encode(&via_cdx, "cdxml", true, "")?).map_err(|e| e.to_string())?;
    let b = String::from_utf8(crate::savefmt::encode(&via_xml, "cdxml", true, "")?).map_err(|e| e.to_string())?;
    Ok((xml, a, b))
}

/// Unknown objects and properties of a file, by (object tag, property
/// tag), without the ones `cdx::IGNORED_PROPS` explains.
fn unexplained(data: &[u8]) -> BTreeMap<(u16, u16), usize> {
    let mut m = crate::cdx::unknown_tags(data);
    m.retain(|k, _| k.1 == 0 || !crate::cdx::IGNORED_PROPS.iter().any(|i| (i.0 == 0 || i.0 == k.0) && i.1 == k.1));
    m
}

/// Every ChemDraw-written CDX on the machine reads without error, with no
/// unexplained unknown tag, and comes back the same through Bondpaper's CDX
/// and CDXML (skipped without ChemDraw). `R12C1_REPORT=<file>` writes the
/// per-file table.
#[test]
fn chemdraw_written_cdx_reads_completely_and_round_trips() {
    let files = corpus();
    if files.is_empty() {
        return;
    }
    let mut report = String::new();
    let mut failures = vec![];
    let mut tags: BTreeMap<(u16, u16), (usize, usize)> = BTreeMap::new();
    for p in &files {
        let name = p.file_name().unwrap().to_string_lossy().to_string();
        let data = std::fs::read(p).unwrap();
        for (k, n) in unexplained(&data) {
            let e = tags.entry(k).or_default();
            e.0 += 1;
            e.1 += n;
        }
        match round_trip(&data) {
            Ok((first, via_cdx, via_xml)) => {
                let a = compare(&first, &via_cdx);
                let b = compare(&first, &via_xml);
                report += &format!("{name}\t{}\t{}\n", a.len(), b.len());
                if !a.is_empty() || !b.is_empty() {
                    failures.push(format!("{name}: cdx {:?} cdxml {:?}", a.iter().take(4).collect::<Vec<_>>(), b.iter().take(4).collect::<Vec<_>>()))
                }
            }
            Err(e) => failures.push(format!("{name}: read error {e}")),
        }
    }
    for ((o, t), (f, n)) in &tags {
        report += &format!("unknown {o:#06x} {t:#06x}: {f} files, {n} times\n");
        failures.push(format!("unknown tag {o:#06x}/{t:#06x} in {f} files ({n} times)"))
    }
    if let Some(out) = std::env::var_os("R12C1_REPORT") {
        std::fs::write(out, &report).unwrap();
    }
    assert!(failures.is_empty(), "{} files\n{failures:#?}", files.len());
}

/// Differences between ChemDraw 23's CDX of a Sample and the installed
/// CDXML, which an older ChemDraw (16 to 21) wrote, that are in ChemDraw's
/// CDX itself (the decoder alone shows them with the same values), as
/// (kind, attribute, reason). Each was checked on the raw CDX properties
/// (the tag is absent, or holds the decoded value). Any other open
/// difference of the decoder from ChemDraw's CDXML fails the test.
pub(crate) const RESAVED: &[(&str, &str, &str)] = &[
    // The document.
    ("CDXML", "CreationProgram", "ChemDraw 23 writes its own version"),
    ("CDXML", "Name", "the file name, now with .cdx"),
    ("CDXML", "Window*", "ChemDraw 23's window when the lead saved"),
    ("CDXML", "MacPrintInfo", "print settings ChemDraw 23 rewrote"),
    ("CDXML", "FixInPlaceExtent", "not in ChemDraw 23's CDX"),
    ("CDXML", "ChemProp*", "ChemDraw 23 writes its Analysis labels into every document"),
    ("CDXML", "RxnAutonumber*", "ChemDraw 23 writes its reaction numbering defaults"),
    ("CDXML", "Residue*", "ChemDraw 23's sequence defaults"),
    ("CDXML", "NumberResidueBlocks", "ChemDraw 23's sequence defaults"),
    ("CDXML", "ShowResidueID", "ChemDraw 23's sequence defaults"),
    ("CDXML", "ShowSequence*", "ChemDraw 23's sequence defaults"),
    ("CDXML", "AminoAcidTermini", "ChemDraw 23's default, and HOH where an older ChemDraw wrote H/OH for the same value"),
    ("fragment", "NumberResidueBlocks", "ChemDraw 23's sequence defaults"),
    // Geometry ChemDraw 23 recomputed.
    ("*", "BoundingBox", "bounds recomputed by ChemDraw 23"),
    ("t", "p", "label and caption positions recomputed by ChemDraw 23"),
    ("t", "LineStarts", "line breaks recomputed by ChemDraw 23"),
    ("t", "LineHeight", "line height recomputed (whole 1/20 pt)"),
    ("t", "CaptionLineHeight", "line height recomputed (whole 1/20 pt)"),
    ("t", "WordWrapWidth", "whole points in ChemDraw 23's CDX"),
    ("t", "#justification", "label alignment recomputed by ChemDraw 23"),
    ("t", "LabelAlignment", "label alignment recomputed by ChemDraw 23"),
    ("arrow", "Head3D", "arrow geometry recomputed by ChemDraw 23"),
    ("arrow", "Tail3D", "arrow geometry recomputed by ChemDraw 23"),
    ("arrow", "Center3D", "arrow geometry recomputed by ChemDraw 23"),
    ("arrow", "MajorAxisEnd3D", "arrow geometry recomputed by ChemDraw 23"),
    ("arrow", "MinorAxisEnd3D", "arrow geometry recomputed by ChemDraw 23"),
    ("arrow", "Arrowhead*", "arrowhead sizes ChemDraw 23 writes"),
    ("arrow", "HeadSize", "arrowhead sizes ChemDraw 23 writes"),
    ("graphic", "HeadSize", "arrowhead sizes ChemDraw 23 writes"),
    ("bioshape", "MembraneStartAngle", "0 where the older file had -360"),
    ("plasmidmarker", "MarkerAngle", "marker placement recomputed by ChemDraw 23"),
    ("plasmidmarker", "MarkerOffset", "marker placement recomputed by ChemDraw 23"),
    ("plasmidmarker", "PositioningOffset", "marker placement recomputed by ChemDraw 23"),
    ("plasmidmarker/arrow", "#extra", "ChemDraw 23 draws a marker's leader as an arrow"),
    ("plasmidmarker/curve", "#lost", "ChemDraw 23 draws a marker's leader as an arrow"),
    // Styles ChemDraw 23 rewrote.
    ("*", "color", "colour table rebuilt by ChemDraw 23 (other indices, 16-bit rounding)"),
    ("t", "#runs", "run styles ChemDraw 23 rewrote (bold Arial merged into Arial, label run colours)"),
    ("*", "LabelSize", "label styles ChemDraw 23 left out where no label uses them"),
    ("*", "LabelFace", "65535 written as ChemDraw 23's default face"),
    ("t", "CaptionSize", "caption style ChemDraw 23 rewrote (3276.75, an unset value, among them)"),
    ("t", "CaptionFace", "65535 written as ChemDraw 23's default face"),
    ("t", "IgnoreWarnings", "warning flags ChemDraw 23 set"),
    ("graphic", "OvalType", "ChemDraw 23 rewrote the oval flags"),
    ("graphic", "OrbitalType", "ChemDraw 23 rewrote the orbital type"),
    ("embeddedobject", "PNG", "ChemDraw 23 adds a PNG preview"),
    ("embeddedobject", "CompressedEnhancedMetafile", "the same bytes: the installed CDXML breaks its base64 into lines"),
    // Chemistry ChemDraw 23 recomputed.
    ("n", "AtomID", "ChemDraw 23 numbers every atom"),
    ("n", "AS", "stereo descriptors recomputed by ChemDraw 23"),
    ("b", "BS", "stereo descriptors recomputed by ChemDraw 23"),
    ("b/objecttag", "#lost", "bond stereo labels ChemDraw 23 dropped with the recomputed descriptor"),
    ("objecttag/t", "#lost", "bond stereo labels ChemDraw 23 dropped with the recomputed descriptor"),
    ("n/objecttag", "#extra", "stereo labels ChemDraw 23 added"),
    ("objecttag/t", "#extra", "stereo labels ChemDraw 23 added"),
    ("*", "Warning", "ChemDraw 23's warnings and their wording"),
    ("n", "NeedsClean", "ChemDraw 23 marks atoms to clean"),
    ("n", "NumHydrogens", "ChemDraw 23 recomputed implicit hydrogens"),
    ("n", "Charge", "not in ChemDraw 23's CDX (Constitutional Isomerism, an N+ N- pair)"),
    ("n", "ExternalConnectionNum", "ChemDraw 23 numbers attachment points"),
    ("n", "GenericNickname", "R where the older file had R4 (the label still reads R4)"),
    ("n", "Attachments", "ChemDraw 23 reordered the attachment list"),
    ("b", "CrossingBonds", "not in ChemDraw 23's CDX"),
    ("b", "HashSpacing", "ChemDraw 23 swapped two bonds' hash spacing"),
    ("b", "Order", "ChemDraw 23 saved Condensation's rings as aromatic (ChemScript reads the same formulas from the CDX)"),
    ("represent", "object", "ChemDraw 23 points the charge circle at the other atom"),
    ("bracketedgroup", "RepeatCount", "not in ChemDraw 23's CDX"),
    // Objects ChemDraw 23 recomputed or added.
    ("graphic", "#Z-order", "ChemDraw 23 leaves out the Z of superseded graphics"),
    ("scheme", "#extra", "reaction schemes recomputed by ChemDraw 23"),
    ("scheme", "#lost", "reaction schemes recomputed by ChemDraw 23"),
    ("step", "#extra", "reaction steps recomputed by ChemDraw 23"),
    ("step", "#lost", "reaction steps recomputed by ChemDraw 23"),
    ("step", "ReactionStep*", "reaction steps recomputed by ChemDraw 23"),
    ("gepplate/marker", "#extra", "ChemDraw 23's extra markers on the gel plate"),
    ("gepband/marker", "#extra", "ChemDraw 23's extra markers on the gel plate"),
    ("marker/t", "#extra", "ChemDraw 23's extra markers on the gel plate"),
    ("marker/arrow", "#extra", "ChemDraw 23's extra markers on the gel plate"),
    ("n/t", "#extra", "labels of atoms ChemDraw 23 recomputed"),
];

/// The decoder's output, Bondpaper's CDXML of the drawing read from it, and
/// the three diffs: ChemDraw's CDXML against the decoder (`decoder`), the
/// decoder against Bondpaper's CDXML (`model`, the R11-4 resave check on the
/// decoded document) and ChemDraw's CDXML against Bondpaper's (`whole`).
struct Twin {
    decoder: Vec<Diff>,
    model: Vec<Diff>,
    whole: Vec<Diff>,
}
fn twin(cdx: &[u8], cdxml: &str, stem: Option<&str>) -> Result<Twin, String> {
    let raw = crate::cdx::to_cdxml(cdx)?;
    let d = Doc::from_cdx(cdx)?;
    let xml = String::from_utf8(crate::savefmt::encode(&d, "cdxml", true, "")?).map_err(|e| e.to_string())?;
    if let (Some(dir), Some(stem)) = (std::env::var_os("R12C1_OUT"), stem) {
        let dir = PathBuf::from(dir);
        std::fs::write(dir.join(format!("{stem}.decoded.cdxml")), &raw).map_err(|e| e.to_string())?;
        std::fs::write(dir.join(format!("{stem}.bondpaper.cdxml")), &xml).map_err(|e| e.to_string())?;
    }
    Ok(Twin { decoder: diff(cdxml, &raw), model: diff(&raw, &xml), whole: diff(cdxml, &xml) })
}

/// A difference's identity across diffs from the same original: kind,
/// attribute and the original's object (`#extra` rows by kind and attribute
/// only, since they have no original object). The values may differ: the
/// decoder diff gives ChemDraw 23's, and the model diff, which must have no
/// open row, shows Bondpaper keeps their meaning.
fn key(d: &Diff) -> String {
    if d.attr == "#extra" {
        return format!("{}\t{}", d.kind, d.attr);
    }
    let at = d.at.split("->").next().unwrap_or("");
    format!("{}\t{}\t{at}", d.kind, d.attr)
}

/// A row of a reaction scheme or step.
fn scheme(d: &Diff) -> bool {
    d.kind.ends_with("/scheme") || d.kind.ends_with("/step")
}

/// A colour one 8-bit step away in a channel: ChemDraw 23's 16-bit colour
/// table rounds to the other value (`37200e` against `37200d`). The differ
/// compares colour indices first, so the decoder diff does not show these
/// where the index is the same.
fn rounded_colour(d: &Diff) -> bool {
    let rgb = |v: &str| -> Option<[i32; 3]> {
        let h = v.split('=').nth(1)?;
        let c = |i: usize| i32::from_str_radix(h.get(i..i + 2)?, 16).ok();
        Some([c(0)?, c(2)?, c(4)?])
    };
    matches!(d.attr.as_str(), "color" | "bgcolor") && rgb(&d.a).zip(rgb(&d.b)).is_some_and(|(a, b)| (0..3).all(|i| (a[i] - b[i]).abs() <= 1))
}

fn resaved(d: &Diff) -> bool {
    let k = d.kind.trim_start_matches("inner:");
    RESAVED.iter().any(|(kind, attr, _)| (*kind == "*" || k == *kind || k.ends_with(&format!("/{kind}"))) && (d.attr == *attr || attr.strip_suffix('*').is_some_and(|p| d.attr.starts_with(p))))
}

/// For every Sample with a ChemDraw-written CDX twin, Bondpaper reads the
/// CDX as ChemDraw's CDXML says: the drawing read from the CDX resaves with
/// 0 open rows of the R11-4 differ against the decoded CDX (`model`); every
/// difference of the decoded CDX from ChemDraw's CDXML is one ChemDraw 23
/// made in its own CDX ([`RESAVED`]); every difference of Bondpaper's CDXML
/// from ChemDraw's CDXML is an R11-4 allowed or known one or such a ChemDraw
/// 23 one, with the same values; and the chemistry (formula of every
/// structure) is the same. Skipped until the lead's folder is complete
/// (`DONE.txt`); `R12C1_PARTIAL` runs the twins present, `R12C1_ONLY` limits
/// the names, `R12C1_TWIN_REPORT` writes the tables and `R12C1_DUMP` every
/// difference, `R12C1_OUT=<dir>` the decoded CDX and Bondpaper's CDXML of
/// each.
#[test]
fn chemdraw_cdx_reads_like_chemdraws_own_cdxml() {
    let Some((cdx_dir, xml_dir)) = sample_twins() else { return };
    let only = std::env::var("R12C1_ONLY").ok();
    let mut cdx = vec![];
    files_in(&cdx_dir, &["cdx"], &mut cdx);
    cdx.sort();
    let (mut model, mut decoder, mut whole) = (Table::default(), Table::default(), Table::default());
    let mut dump = String::new();
    let mut chem = vec![];
    let mut changed = vec![];
    let mut unexplained: Vec<String> = vec![];
    let mut rest_decoder = Table::default();
    let mut n = 0;
    for p in &cdx {
        let stem = p.file_stem().unwrap().to_string_lossy().to_string();
        if only.as_ref().is_some_and(|o| !stem.contains(o.as_str())) {
            continue;
        }
        let Ok(xml) = std::fs::read_to_string(xml_dir.join(format!("{stem}.cdxml"))) else { continue };
        let data = std::fs::read(p).unwrap();
        n += 1;
        match twin(&data, &xml, Some(&stem)) {
            Ok(t) => {
                if std::env::var_os("R12C1_DUMP").is_some() {
                    for (prefix, v) in [("decoder:", &t.decoder), ("model:", &t.model), ("whole:", &t.whole)] {
                        for d in v {
                            dump += &format!("{stem}\t{prefix}{}\t{}\t{}\t{}\t{}\n", d.kind, d.attr, d.at, d.a, d.b);
                        }
                    }
                }
                model.add(&stem, "", &t.model);
                // ChemDraw 23's own differences, as the decoder shows them.
                let mut own: BTreeMap<String, usize> = BTreeMap::new();
                for d in &t.decoder {
                    *own.entry(key(d)).or_default() += 1;
                }
                let not_resaved: Vec<Diff> = t.decoder.iter().filter(|d| !resaved(d)).cloned().collect();
                rest_decoder.add(&stem, "", &not_resaved);
                decoder.add(&stem, "", &t.decoder);
                if t.decoder.iter().any(|d| resaved(d) && ["Order", "Charge", "NumHydrogens", "GenericNickname"].contains(&d.attr.as_str())) {
                    changed.push(stem.clone())
                }
                let mut rest = vec![];
                let schemes = t.decoder.iter().any(|d| scheme(d) && resaved(d));
                let coloured: Vec<String> = t.decoder.iter().filter(|d| d.attr == "color" && resaved(d)).map(key).collect();
                for d in t.whole {
                    match own.get_mut(&key(&d)) {
                        Some(k) if *k > 0 && resaved(&d) => *k -= 1,
                        // Steps are paired by their contents; ChemDraw 23
                        // rebuilt this file's schemes.
                        _ if schemes && scheme(&d) => {}
                        _ if rounded_colour(&d) => {}
                        // A shape without a bgcolor is filled with its
                        // colour, which ChemDraw 23 changed (decoder row).
                        _ if d.attr == "bgcolor" && coloured.contains(&key(&Diff { attr: "color".into(), ..d.clone() })) => {}
                        _ => rest.push(d),
                    }
                }
                whole.add(&stem, "", &rest);
            }
            Err(e) => unexplained.push(format!("{stem}: {e}")),
        }
        // The chemistry: the formula of every structure read from the CDX
        // is that of ChemDraw's CDXML, unless ChemDraw 23 changed the
        // chemistry in its CDX (above), and always that of the decoded CDX.
        if let (Ok(a), Ok(b), Ok(raw)) = (Doc::from_cdx(&data), Doc::parse(&xml, "cdxml"), crate::cdx::to_cdxml(&data).and_then(|r| Doc::parse(&r, "cdxml"))) {
            let (fa, fb, fr) = (formulas(&a), formulas(&b), formulas(&raw));
            if fa != fr || (fa != fb && !changed.contains(&stem)) {
                chem.push(format!("{stem}: {fa:?} | {fb:?}"))
            }
        }
    }
    if let Some(f) = std::env::var_os("R12C1_DUMP") {
        std::fs::write(f, &dump).unwrap();
    }
    let text = format!(
        "{n} twins\n-- model: decoded CDX resaved by Bondpaper --\n{}\n-- whole: ChemDraw's CDXML against Bondpaper's (ChemDraw 23's own differences taken out) --\n{}\n-- decoder: ChemDraw's CDXML against the decoded CDX --\n{}",
        model.text(),
        whole.text(),
        decoder.text()
    );
    if let Some(out) = std::env::var_os("R12C1_TWIN_REPORT") {
        std::fs::write(out, &text).unwrap();
    }
    let open: Vec<String> = model.open().into_iter().map(|o| format!("model {o}")).chain(whole.open().into_iter().map(|o| format!("whole {o}"))).collect();
    unexplained.extend(rest_decoder.open().into_iter().map(|o| format!("decoder {o}")));
    unexplained.truncate(60);
    assert!(n > 0 && open.is_empty() && chem.is_empty() && unexplained.is_empty(), "{open:#?}\n{chem:#?}\n{unexplained:#?}");
}

/// The formulas of a drawing's structures, sorted.
fn formulas(d: &Doc) -> Vec<String> {
    let mut v: Vec<String> = d.groups().iter().map(|g| d.subset(g).analyze().formula()).collect();
    v.sort();
    v
}

// ------------------------------------------------------------ fixtures
//
// Written by hand in the shape ChemDraw 23 writes (R12-2); nothing here is
// copied from an installed file.

/// A CDX object: tag, id, properties, children.
pub(crate) struct O(pub u16, pub u32, pub Vec<(u16, Vec<u8>)>, pub Vec<O>);

fn put(o: &O, out: &mut Vec<u8>) {
    out.extend(o.0.to_le_bytes());
    out.extend(o.1.to_le_bytes());
    for (t, v) in &o.2 {
        out.extend(t.to_le_bytes());
        out.extend((v.len() as u16).to_le_bytes());
        out.extend(v);
    }
    for k in &o.3 {
        put(k, out)
    }
    out.extend([0, 0]);
}

/// A CDX file holding document object `doc`.
pub(crate) fn cdx_of(doc: &O) -> Vec<u8> {
    let mut out = b"VjCD0100\x04\x03\x02\x01".to_vec();
    out.extend([0; 16]);
    put(doc, &mut out);
    out
}

fn fixed(v: f64) -> Vec<u8> {
    ((v * 65536.) as i32).to_le_bytes().to_vec()
}
/// A 2D point as CDX stores it (y, then x).
fn at(x: f64, y: f64) -> Vec<u8> {
    [fixed(y), fixed(x)].concat()
}
fn at3(x: f64, y: f64, z: f64) -> Vec<u8> {
    [fixed(x), fixed(y), fixed(z)].concat()
}
/// One style run (start, font 3, face 0, 10 pt, colour 3) and its text.
fn runs(text: &[u8]) -> Vec<u8> {
    let mut v = vec![1, 0, 0, 0, 3, 0, 0, 0, 200, 0, 3, 0];
    v.extend(text);
    v
}

/// ChemDraw 23's way with a document: a caption written twice (charset
/// text with `?` for é, and UTF-8 runs) with a carriage return between its
/// lines, atoms with AtomID, Geometry and HDot, an automatic double-bond
/// position, an arrow whose source and target are 2-byte ids, a curve with
/// 3D points and the document's RxnAutonumberConditions flag.
pub(crate) fn chemdraw23() -> O {
    let t = O(0x8006, 2, vec![(0x0200, at(20., 40.)), (0x0702, vec![0, 0]), (0x0700, runs(b"Caf?\rB")), (0x0709, runs("Café\rB".as_bytes()))], vec![]);
    let atoms = O(
        0x8003,
        3,
        vec![],
        vec![
            O(0x8004, 4, vec![(0x0200, at(100., 100.)), (0x044d, 7i32.to_le_bytes().to_vec()), (0x0430, vec![7]), (0x042e, vec![])], vec![]),
            O(0x8004, 5, vec![(0x0200, at(114.4, 100.))], vec![]),
            O(0x8005, 6, vec![(0x0604, 4u32.to_le_bytes().to_vec()), (0x0605, 5u32.to_le_bytes().to_vec()), (0x0603, vec![1, 0])], vec![]),
        ],
    );
    let arrow = O(0x8021, 7, vec![(0x0a3e, vec![4, 0]), (0x0a3f, vec![3, 0]), (0x0207, at3(200., 100., 0.)), (0x0208, at3(150., 100., 0.))], vec![]);
    let mut pts = 1u16.to_le_bytes().to_vec();
    pts.extend(at(10., 20.));
    let mut pts3 = 1u16.to_le_bytes().to_vec();
    pts3.extend(at3(10., 20., 0.));
    let curve = O(0x8008, 8, vec![(0x0a23, pts), (0x0a2e, pts3)], vec![]);
    let page = O(0x8001, 1, vec![], vec![t, atoms, arrow, curve]);
    let mut program = vec![0, 0];
    program.extend(b"ChemDraw 23");
    O(0x8000, 0, vec![(0x0003, program), (0x0c09, vec![0])], vec![page])
}

fn element<'a>(x: &'a roxmltree::Document, tag: &str) -> roxmltree::Node<'a, 'a> {
    x.descendants().find(|n| n.has_tag_name(tag)).unwrap_or_else(|| panic!("no <{tag}>"))
}

#[test]
fn chemdraw_23_cdx_decodes_every_property_it_writes() {
    let data = cdx_of(&chemdraw23());
    // Only the automatic double-bond position goes unread, as ignored.
    assert!(unexplained(&data).is_empty(), "{:?}", unexplained(&data));
    assert_eq!(crate::cdx::unknown_tags(&data).into_keys().collect::<Vec<_>>(), [(0x8005, 0x0603)]);
    assert_eq!(crate::cdx::unread_note(&data), None);
    let xml = crate::cdx::to_cdxml(&data).unwrap();
    let x = roxmltree::Document::parse(&xml).unwrap();
    let root = x.root_element();
    assert_eq!((root.attribute("CreationProgram"), root.attribute("RxnAutonumberConditions")), (Some("ChemDraw 23"), Some("no")));
    // The UTF-8 runs win over the charset text, and \r is a line break.
    let t = element(&x, "t");
    let text: String = t.descendants().filter(|n| n.is_text()).filter_map(|n| n.text()).collect();
    assert_eq!(text, "Café\nB");
    // ChemDraw's CDXML leaves a text's own line height of 0 out.
    assert_eq!(t.attribute("LineHeight"), None);
    let n = element(&x, "n");
    assert_eq!((n.attribute("AtomID"), n.attribute("Geometry"), n.attribute("HDot")), (Some("7"), Some("Tetrahedral"), Some("yes")));
    // The automatic double-bond position is not CDXML.
    assert_eq!(element(&x, "b").attribute("DoublePosition"), None);
    let a = element(&x, "arrow");
    assert_eq!((a.attribute("ArrowSource"), a.attribute("ArrowTarget")), (Some("4"), Some("3")));
    assert_eq!(element(&x, "curve").attribute("CurvePoints3D"), Some("10 20 0"));
    // Bondpaper reads the caption with its two lines.
    let d = Doc::from_cdx(&data).unwrap();
    assert!(d.notes.iter().any(|c| c.1 == "Café\nB"), "{:?}", d.notes.iter().map(|c| &c.1).collect::<Vec<_>>());
    // and keeps what it does not draw itself.
    let out = d.cdxml();
    for kept in ["HDot=\"yes\"", "AtomID=\"7\"", "Geometry=\"Tetrahedral\"", "CurvePoints3D=\"10 20 0\""] {
        assert!(out.contains(kept), "{kept}\n{out}")
    }
}

#[test]
fn chemdraw_23_properties_come_back_through_bondpapers_cdx() {
    let xml = crate::cdx::to_cdxml(&cdx_of(&chemdraw23())).unwrap();
    let again = crate::cdx::to_cdxml(&crate::cdx::from_cdxml(&xml).unwrap()).unwrap();
    let (a, b) = (roxmltree::Document::parse(&xml).unwrap(), roxmltree::Document::parse(&again).unwrap());
    for (tag, attr) in [("n", "AtomID"), ("n", "Geometry"), ("n", "HDot"), ("arrow", "ArrowSource"), ("arrow", "ArrowTarget"), ("curve", "CurvePoints3D"), ("CDXML", "RxnAutonumberConditions")] {
        assert_eq!(element(&a, tag).attribute(attr), element(&b, tag).attribute(attr), "{tag} {attr}")
    }
    // A 2-byte id stays 2 bytes, as ChemDraw 23 writes it.
    let out = crate::cdx::from_cdxml(&xml).unwrap();
    assert!(out.windows(6).any(|w| w == [0x3e, 0x0a, 2, 0, 4, 0]));
}

#[test]
fn line_breaks_are_carriage_returns_in_cdx() {
    let xml = r#"<CDXML><page id="1"><t id="2" p="10 20"><s font="3" size="10" face="0">ab
cd</s></t></page></CDXML>"#;
    let out = crate::cdx::from_cdxml(xml).unwrap();
    assert!(out.windows(5).any(|w| w == b"ab\rcd"));
    assert!(!out.windows(5).any(|w| w == b"ab\ncd"));
    let back = crate::cdx::to_cdxml(&out).unwrap();
    assert!(back.contains("ab\ncd"), "{back}");
}

#[test]
fn unknown_cdx_objects_and_properties_are_counted_and_reported() {
    let mut doc = chemdraw23();
    // An object and a property no table names.
    doc.3[0].3.push(O(0x80fe, 30, vec![], vec![]));
    doc.3[0].2.push((0x0bff, vec![1, 2, 3]));
    let data = cdx_of(&doc);
    let tags = crate::cdx::unknown_tags(&data);
    assert_eq!(tags.get(&(0x80fe, 0)), Some(&1));
    assert_eq!(tags.get(&(0x8001, 0x0bff)), Some(&1));
    assert_eq!(crate::cdx::unread_note(&data).as_deref(), Some("1 unknown CDX objects, 1 unknown CDX properties"));
    // The ignored automatic double-bond position is counted but not
    // reported, and every ignored entry gives its reason.
    assert_eq!(tags.get(&(0x8005, 0x0603)), Some(&1));
    assert!(crate::cdx::IGNORED_PROPS.iter().all(|i| !i.2.is_empty()));
}

#[test]
fn gel_markers_chemdraw_23_keeps_on_the_plate_are_kept_there() {
    let xml = r#"<?xml version="1.0" encoding="UTF-8"?>
<CDXML BondLength="30" CaptionSize="12"><colortable><color r="1" g="1" b="1"/><color r="0" g="0" b="0"/></colortable>
<fonttable><font id="3" charset="iso-8859-1" name="Arial"/></fonttable><page id="1">
<gepplate id="2" TopLeft="100 100" TopRight="200 100" BottomRight="200 400" BottomLeft="100 400" ShowBorders="yes" UnitID="2" StartRange="5" EndRange="300" ShowScale="yes">
<marker id="20" TagType="Unknown" CaptionLineHeight="variable" Name="marker"><t id="20" p="160 300" BoundingBox="158 292.5 188.5 300.1" CaptionLineHeight="variable"><s font="3" size="9" color="0">10 kDa</s></t><arrow id="21" BoundingBox="158 298.4 159.1 299.5" FillType="None" ArrowheadType="Solid" Head3D="159 298.9 0" Tail3D="158.1 299 0"/></marker>
<geplane id="3"><gepband id="4" BandValue="10" ShowValue="yes" Width="1966080" Height="131072">
<marker id="5" TagType="Unknown" CaptionLineHeight="variable" Name="marker"><t id="5" p="160 300" BoundingBox="158 292.5 188.5 300.1" CaptionLineHeight="variable"><s font="3" size="9" color="0">10 kDa</s></t><arrow id="6" BoundingBox="158 298.4 159.1 299.5" FillType="None" ArrowheadType="Solid" Head3D="159 298.9 0" Tail3D="158.1 299 0"/></marker></gepband>
</geplane></gepplate></page></CDXML>"#;
    let d = Doc::parse(xml, "cdxml").unwrap();
    assert_eq!(d.gels.len(), 1);
    let g = &d.gels[0];
    assert_eq!(g.plate_markers.len(), 1);
    assert!(g.lanes[0].bands[0].marker.is_some());
    // Drawn once: the band's marker, not the copy on the plate.
    let texts = crate::gel_marker::marks(&d).iter().filter(|m| matches!(m, crate::render::Mark::CaptionSpan(_))).count();
    assert_eq!(texts, 1);
    // Written back on the plate, before the lanes, and nothing else read
    // it as a page object.
    let out = d.cdxml();
    let x = roxmltree::Document::parse(&out).unwrap();
    let plate = element(&x, "gepplate");
    let kids: Vec<&str> = plate.children().filter(|n| n.is_element()).map(|n| n.tag_name().name()).collect();
    assert_eq!(kids, ["marker", "geplane"]);
    assert_eq!(x.descendants().filter(|n| n.has_tag_name("marker")).count(), 2);
    assert_eq!(d.notes.len(), 0);
    let back = Doc::parse(&out, "cdxml").unwrap();
    assert_eq!(back.gels[0].plate_markers.len(), 1);
}

#[test]
fn plasmid_marker_leaders_chemdraw_23_draws_as_arrows_stay_arrows() {
    let xml = r#"<?xml version="1.0" encoding="UTF-8"?>
<CDXML BondLength="14.4"><page id="1">
<plasmidmap id="2" NumberBasePairs="1000" RingRadius="6553600" p="300 300" Z="1">
<graphic BoundingBox="400 300 300 300" GraphicType="Oval" OvalType="Circle" Center3D="300 300 0" MajorAxisEnd3D="400 300 0" MinorAxisEnd3D="300 400 0"/>
<plasmidmarker id="3" MarkerOffset="3277" MarkerAngle="0" TagType="Long" Name="marker" Value="250"><t id="3" p="500 300" BoundingBox="500 290 530 302"><s font="3" size="10">A(250)</s></t><arrow id="10" BoundingBox="399 299 501 301" FillType="None" ArrowheadType="Solid" Head3D="400 300 0" Tail3D="500 300 0" Center3D="450 400 0" MajorAxisEnd3D="460 400 0" MinorAxisEnd3D="450 410 0"/></plasmidmarker>
</plasmidmap></page></CDXML>"#;
    let d = Doc::parse(xml, "cdxml").unwrap();
    let map = d
        .figures
        .iter()
        .find_map(|f| match f.bio.as_deref() {
            Some(crate::bioshapes::Bio::Plasmid(p)) => Some(p),
            _ => None,
        })
        .unwrap();
    let m = &map.markers[0];
    assert!(m.leader.is_some() && m.leader_arrow.is_some());
    let out = d.cdxml();
    let x = roxmltree::Document::parse(&out).unwrap();
    let marker = element(&x, "plasmidmarker");
    assert!(marker.children().all(|n| !n.has_tag_name("curve")), "{out}");
    let a = marker.children().find(|n| n.has_tag_name("arrow")).unwrap_or_else(|| panic!("{out}"));
    assert_eq!((a.attribute("Head3D"), a.attribute("Tail3D")), (Some("400 300 0"), Some("500 300 0")));
    assert_eq!((a.attribute("Center3D"), a.attribute("FillType"), a.attribute("BoundingBox")), (Some("450 400 0"), Some("None"), Some("399 299 501 301")));
    // Nothing inside the map is read a second time as a page arrow.
    assert_eq!(x.descendants().filter(|n| n.has_tag_name("arrow")).count(), 1);
}
