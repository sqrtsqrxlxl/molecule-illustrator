//! Round 7, package 3: conformance against ChemDraw itself.
//!
//! Two directions:
//!
//! - **Bondpaper → ChemDraw.** `features` builds one small drawing per
//!   Bondpaper feature. Every one must survive Bondpaper's own CDXML and CDX
//!   writers (always tested here). With `BONDPAPER_REVERSE_OUT` set,
//!   `export_reverse_check_files` also writes them, with a manifest of
//!   Bondpaper's formula and molar mass, for `tools/chemdraw_reverse.py`,
//!   which loads each file in ChemDraw's own chemistry engine (ChemScript)
//!   and writes `docs/dev/chemdraw_check.md`.
//! - **ChemDraw → Bondpaper.** Files a person drew and saved in ChemDraw go
//!   in `tests/fixtures/chemdraw_authored/` (protocol: `tools/chemdraw_check.md`).
//!   `chemdraw_authored_fixtures_open_and_round_trip` opens each one, checks
//!   the counts in its CDXML (and `expected.tsv`) and round-trips it through
//!   CDXML and CDX with nothing lost. With no files there it checks nothing.
use crate::editor::Editor;
use crate::figures::{Figure, FigureKind, Pen};
use crate::model::Doc;
use eframe::egui::{vec2, Vec2};
use std::collections::BTreeMap;
use std::path::{Path, PathBuf};

fn root() -> PathBuf {
    PathBuf::from(env!("CARGO_MANIFEST_DIR"))
}
fn smiles(s: &str) -> Doc {
    Doc::parse(s, "smi").unwrap_or_else(|e| panic!("{s}: {e}"))
}
fn file(rel: &str) -> Doc {
    crate::shell::read_doc(&root().join(rel)).unwrap_or_else(|e| panic!("{rel}: {e}"))
}
fn centre(d: &Doc) -> Vec2 {
    let n = d.atoms.len().max(1) as f32;
    d.atoms.iter().fold(Vec2::ZERO, |s, a| s + a.p) / n
}
fn right_of(d: &Doc) -> Vec2 {
    let x = d.atoms.iter().map(|a| a.p.x).fold(0f32, f32::max);
    vec2(x + 60., centre(d).y)
}
fn with_editor(d: Doc, f: impl FnOnce(&mut Editor)) -> Doc {
    let mut e = Editor { doc: d, ..Default::default() };
    f(&mut e);
    e.doc
}
fn terminal(d: &Doc) -> Vec<usize> {
    (0..d.atoms.len()).filter(|&i| d.bonds.iter().filter(|b| b.0 == i || b.1 == i).count() == 1).collect()
}

/// One small drawing per Bondpaper feature, named for the check table.
pub(crate) fn features() -> Vec<(&'static str, Doc)> {
    use crate::brackets::{set_usage, Usage};
    use crate::enhanced::{FlagKind, StereoFlag, StereoGroup};
    use crate::symbols::{SymKind, Symbol};
    // Plain structures.
    let mut v: Vec<(&'static str, Doc)> = vec![
        ("benzene", smiles("c1ccccc1")),
        ("aspirin", file("examples/aspirin.smi")),
        ("naphthalene_indole", smiles("c1ccc2ccccc2c1.c1ccc2[nH]ccc2c1")),
        ("triple_cumulene", smiles("C#CC=C=CC")),
        ("charges", smiles("C[N+](=O)[O-].[NH4+].[Cl-]")),
        ("elements_ions", file("examples/elements.smi")),
        ("isotopes", file("examples/isotopes.smi")),
        ("deuterium", smiles("[2H]C([2H])([2H])O")),
        ("radicals", file("examples/radicals.smi")),
        ("stereo_wedges", smiles("N[C@@H](C)C(=O)O")),
        ("ez_alkene", smiles("C/C=C/C(=O)O")),
        ("bicyclic_stereo", smiles("C[C@@]12CC[C@H](C1)C2(C)C")),
    ];
    // Shown stereo descriptors (R7-1).
    let mut d = smiles("N[C@@H](C)C(=O)O");
    for a in &mut d.atoms {
        a.stereo_shown = Some(true)
    }
    v.push(("shown_stereo", d));
    // Enhanced stereo: an "or" group and an absolute flag.
    let mut d = smiles("N[C@@H](C)C(=O)O");
    d.atoms[1].stereo_group = Some(StereoGroup::Or(1));
    d.stereo_flags.push(StereoFlag { kind: FlagKind::Absolute, atom: 1, offset: vec2(30., 30.) });
    v.push(("enhanced_stereo", d));
    // Abbreviation labels on a ring.
    let mut d = smiles("Cc1ccccc1C");
    let t = terminal(&d);
    d.atoms[t[0]].e = "CO2Me".into();
    d.atoms[t[1]].e = "OMe".into();
    v.push(("nickname_labels", d));
    // Generic R and a query atom list. (A list of exactly N and O is read
    // back as the legacy `[N,O]` atom, which has no element formula; N,S
    // keeps the list form.)
    let mut d = smiles("CCC1CCNCC1");
    let t = terminal(&d);
    d.atoms[t[0]].e = "R".into();
    v.push(("generic_r", d));
    let mut d = smiles("c1ccncc1");
    let n = d.atoms.iter().position(|a| a.e == "N").unwrap();
    d.atoms[n].query = Some(Box::new(crate::query::AtomQuery { list: vec!["N".into(), "S".into()], ..Default::default() }));
    v.push(("query_list", d));
    // Polymer bracket with SRU n around the middle CH2–CH2.
    let mut d = smiles("CCCC");
    let (lo, hi) = (d.atoms[1].p.min(d.atoms[2].p), d.atoms[1].p.max(d.atoms[2].p));
    let mut f = Figure::new(FigureKind::Brackets, lo - vec2(14., 20.), hi + vec2(14., 20.), Pen::default());
    set_usage(&mut f, Usage::Sru);
    d.figures.push(f);
    v.push(("polymer_sru", d));
    // Multiple group: the whole molecule in brackets, ×2.
    let mut d = smiles("CCO");
    let lo = d.atoms.iter().fold(Vec2::splat(f32::INFINITY), |m, a| m.min(a.p));
    let hi = d.atoms.iter().fold(Vec2::splat(f32::NEG_INFINITY), |m, a| m.max(a.p));
    let mut f = Figure::new(FigureKind::Brackets, lo - vec2(14., 20.), hi + vec2(14., 20.), Pen::default());
    set_usage(&mut f, Usage::Multiple(2));
    d.figures.push(f);
    v.push(("multiple_group", d));
    // Multicenter (η⁶-like) attachment: Cr–* over a benzene ring.
    v.push(("multicenter", multicenter()));
    // Colours: an atom colour, an atom and bond highlight, a ring fill.
    let mut d = smiles("c1ccccc1O");
    d.atoms[6].color = Some([200, 0, 0]);
    d.atoms[0].highlight = Some([255, 241, 118]);
    d.meta_mut(0).highlight = Some([255, 241, 118]);
    d.ring_fills.push(crate::colors::RingFill { atoms: (0..6).collect(), rgb: [170, 210, 255] });
    v.push(("colors_highlights_fill", d));
    // Aromatic circle.
    let mut d = smiles("C1=CC=CC=C1");
    crate::aromatic::toggle(&mut d, &(0..6).collect::<Vec<_>>());
    assert_eq!(d.ring_circles.len(), 1);
    v.push(("ring_circle", d));
    // Chemical symbols.
    let mut d = smiles("C[NH3+]");
    d.symbols.push(Symbol { atom: 1, kind: SymKind::CirclePlus, offset: vec2(12., -12.), n: 0, z: None, ink: Default::default() });
    d.symbols.push(Symbol { atom: 0, kind: SymKind::LonePair, offset: vec2(-12., 0.), n: 0, z: None, ink: Default::default() });
    v.push(("chemical_symbols", d));
    // Rotated caption (R7-1) and a plain caption.
    let mut d = smiles("CCO");
    let mut c = crate::captions::Caption::plain(centre(&d) + vec2(0., 50.), "ethanol".into());
    c.2.angle = 30.;
    d.notes.push(c);
    d.notes.push(crate::captions::Caption::plain(centre(&d) + vec2(0., 90.), "bp 78 °C".into()));
    v.push(("rotated_caption", d));
    // Orbitals and shapes.
    let mut d = Doc::default();
    for (k, kind) in [FigureKind::POrbital, FigureKind::Hybrid, FigureKind::DOrbital, FigureKind::Rectangle, FigureKind::Ellipse, FigureKind::Rounded]
        .into_iter()
        .enumerate()
    {
        let p = vec2(60. * k as f32, 0.);
        d.figures.push(Figure::new(kind, p, p + vec2(40., 40.), Pen::default()))
    }
    v.push(("orbitals_shapes", d));
    // Attached data, annotations and a stereo flag.
    let mut d = smiles("CC(=O)O");
    d.data_attachments.push(crate::annotate::DataAttachment { atoms: vec![1, 2, 3], field: "pKa".into(), value: "4.76".into(), ..Default::default() });
    d.notes.push(crate::captions::Caption::plain(centre(&d) + vec2(0., 60.), "acetic acid".into()));
    d.annotations.push(crate::annotate::Annotation {
        subject: crate::annotate::Subject::Note(0),
        entries: vec![("Comment".into(), "reagent grade".into())],
    });
    v.push(("data_annotations", d));
    // TLC plate, gel, table next to a structure.
    let mut d = smiles("c1ccccc1C(=O)O");
    d.plates.push(crate::tlc::Plate::new(right_of(&d), 3));
    v.push(("tlc_plate", d));
    let mut d = smiles("CC(N)C(=O)O");
    d.gels.push(crate::gel::Gel::new(right_of(&d), 3));
    v.push(("gel", d));
    let mut d = smiles("CO");
    d.tables.push(crate::table::Table::new(right_of(&d), 2, 3));
    v.push(("table", d));
    // Two pages across.
    let mut d = smiles("CCCCCCCCCC");
    d.print.across = 2;
    v.push(("two_pages", d));
    // Reactions.
    v.push(("mapped_reaction", file("examples/mapped.smi")));
    v.push(("reaction_cdxml", file("examples/reaction.cdxml")));
    v.push(("stoichiometry_grid", with_editor(file("examples/reaction.cdxml"), |e| e.analyze_stoichiometry())));
    v.push(("reaction_steps", file("examples/steps.bond")));
    // Bondpaper's examples.
    v.push(("example_arrows", file("examples/arrows.bond")));
    v.push(("example_captions", file("examples/captions.bond")));
    v.push(("example_fills", file("examples/fills.bond")));
    v.push(("example_illustrations", file("examples/illustrations.bond")));
    v.push(("example_linked", file("examples/linked.bond")));
    v.push(("example_numbered", file("examples/numbered.bond")));
    // Spectrum, BioDraw and plasmid objects.
    v.push(("spectrum_1h", file("tests/fixtures/spectra/ethyl_acetate_1h.jdx")));
    v.push(("spectrum_ms", file("tests/fixtures/spectra/acetophenone_ms.jdx")));
    v.push(("biodraw_cell", file("tests/fixtures/chemdraw/biodraw_cell.cdxml")));
    v.push(("plasmid_map", file("tests/fixtures/chemdraw/plasmid_map.cdxml")));
    v
}

/// Cr bonded to a `*` node that is attached to all six ring atoms.
fn multicenter() -> Doc {
    use crate::attach::{AttachKind, Attachment};
    let mut d = Doc::default();
    let node = d.add(vec2(0., 0.), "*");
    let cr = d.add(vec2(0., -40.), "Cr");
    d.link(node, cr, 1);
    let ring: Vec<usize> = (0..6)
        .map(|k| {
            let t = k as f32 * std::f32::consts::TAU / 6.;
            d.add(vec2(30. * t.cos(), 30. * t.sin()), "C")
        })
        .collect();
    for k in 0..6 {
        d.link(ring[k], ring[(k + 1) % 6], if k % 2 == 0 { 2 } else { 1 })
    }
    d.attachments.push(Attachment { node, atoms: ring, kind: AttachKind::Multi });
    d
}

/// Element counts with isotopes folded into their element (D and T are H),
/// the formula form ChemDraw's analysis compares.
pub(crate) fn elements(d: &Doc) -> BTreeMap<String, usize> {
    let mut out = BTreeMap::new();
    for (k, n) in d.analyze().counts {
        let (sym, _) = crate::isotopes::split_key(&k);
        let sym = match sym {
            "D" | "T" => "H",
            s => s,
        };
        *out.entry(sym.to_string()).or_default() += n
    }
    out
}
/// Hill-order formula string of `elements`.
pub(crate) fn hill(m: &BTreeMap<String, usize>) -> String {
    let mut keys: Vec<&String> = m.keys().collect();
    let organic = m.contains_key("C");
    keys.sort_by_key(|k| (if organic && k.as_str() == "C" { 0 } else if organic && k.as_str() == "H" { 1 } else { 2 }, k.to_string()));
    keys.into_iter().map(|k| if m[k] > 1 { format!("{k}{}", m[k]) } else { k.clone() }).collect()
}

fn reopen(bytes: &[u8], ext: &str) -> Doc {
    if ext == "cdx" {
        Doc::from_cdx(bytes).unwrap()
    } else {
        Doc::parse(&String::from_utf8_lossy(bytes), ext).unwrap()
    }
}

// ------------------------------------------------- Bondpaper → ChemDraw

/// Every feature drawing writes CDXML and CDX that Bondpaper reads back
/// with nothing lost and the same formula (the precondition for the
/// ChemScript check to mean anything).
#[test]
fn every_feature_round_trips_through_cdxml_and_cdx() {
    let all = features();
    assert!(all.len() >= 40, "{}", all.len());
    let mut failed = vec![];
    for (name, d) in &all {
        let f = elements(d);
        for ext in ["cdxml", "cdx"] {
            match crate::savefmt::losses(d, ext) {
                Ok(None) => {}
                Ok(Some(l)) => failed.push(format!("{name}.{ext}: loses {l}")),
                Err(e) => failed.push(format!("{name}.{ext}: {e}")),
            }
            let back = reopen(&crate::savefmt::encode(d, ext, true, "").unwrap(), ext);
            if elements(&back) != f {
                failed.push(format!("{name}.{ext}: formula {} → {}", hill(&f), hill(&elements(&back))))
            }
        }
    }
    assert!(failed.is_empty(), "{failed:#?}");
}

/// Writes every feature as `<name>.cdxml` and `<name>.cdx` plus
/// `manifest.tsv` into `$BONDPAPER_REVERSE_OUT` for
/// `tools/chemdraw_reverse.py`. Does nothing when the variable is unset.
#[test]
fn export_reverse_check_files() {
    let Some(out) = std::env::var_os("BONDPAPER_REVERSE_OUT").map(PathBuf::from) else { return };
    std::fs::create_dir_all(&out).unwrap();
    let mut manifest = String::from("name\tformula\tmw\tcharge\tatoms\tbonds\treaction\tprobe\tlist_formula\tlist_mw\tpolymer\n");
    for (name, mut d) in features() {
        // ChemScript returns nothing for a file without structures, the same
        // as for a file it rejects; a methane far from the drawing shows
        // that the rest of the file was read past.
        let probe = d.atoms.is_empty();
        if probe {
            let far = d
                .figures
                .iter()
                .map(|f| f.center.y + f.x.length() + f.y.length())
                .chain(d.notes.iter().map(|c| c.0.y))
                .fold(0f32, f32::max)
                + 200.;
            d.add(vec2(0., far), "C");
        }
        for ext in ["cdxml", "cdx"] {
            std::fs::write(out.join(format!("{name}.{ext}")), crate::savefmt::encode(&d, ext, true, "").unwrap()).unwrap();
        }
        let a = d.analyze();
        let reaction = !d.arrows.is_empty() || d.atoms.iter().any(|a| a.map != 0);
        manifest += &format!(
            "{name}\t{}\t{:.4}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\n",
            hill(&elements(&d)),
            a.mass,
            a.charge,
            d.atoms.len(),
            d.bonds.len(),
            reaction as u8,
            probe as u8,
            list_formula(&d).map(|(f, m)| format!("{f}\t{m:.4}")).unwrap_or_else(|| "\t".into()),
            polymer_brackets(&d)
        );
    }
    std::fs::write(out.join("manifest.tsv"), manifest).unwrap();
}

/// Brackets with a polymer or other S-group usage except Multiple Group.
fn polymer_brackets(d: &Doc) -> usize {
    use crate::brackets::Usage;
    d.figures
        .iter()
        .filter_map(crate::brackets::bracket)
        .filter(|b| !matches!(b.usage, Usage::Unspecified | Usage::Multiple(_)))
        .count()
}

/// Formula and molar mass as ChemDraw computes them for a drawing with
/// element-list query atoms: each list atom (and its implicit hydrogens)
/// counts as one `L` without mass. `None` without list atoms.
pub(crate) fn list_formula(d: &Doc) -> Option<(String, f64)> {
    let lists: Vec<usize> = (0..d.atoms.len()).filter(|&i| d.atoms[i].query.as_ref().is_some_and(|q| !q.list.is_empty())).collect();
    if lists.is_empty() {
        return None;
    }
    let v = d.valences();
    let mut m = elements(d);
    let mut mass = d.analyze().mass;
    for &i in &lists {
        let e = crate::isotopes::split_key(&d.atoms[i].composition_key()).0.to_string();
        let h = d.hydrogens(i, v[i]).max(0) as usize;
        *m.entry(e.clone()).or_default() -= 1;
        *m.entry("H".into()).or_default() -= h;
        mass -= crate::isotopes::weight(&d.atoms[i].composition_key()) + h as f64 * crate::isotopes::weight("H");
    }
    m.retain(|_, n| *n > 0);
    m.insert("L".into(), lists.len());
    Some((hill(&m), mass))
}

#[test]
fn formula_helpers_fold_isotopes_and_use_hill_order() {
    let mut d = smiles("c1ccncc1");
    let n = d.atoms.iter().position(|a| a.e == "N").unwrap();
    assert_eq!(list_formula(&d), None);
    d.atoms[n].query = Some(Box::new(crate::query::AtomQuery { list: vec!["N".into(), "S".into()], ..Default::default() }));
    let (f, m) = list_formula(&d).unwrap();
    assert_eq!(f, "C5H5L");
    assert!((m - 65.09).abs() < 0.01, "{m}");
    let d = smiles("[2H]C([2H])([2H])[13CH2]Cl");
    let m = elements(&d);
    assert_eq!(hill(&m), "C2H5Cl");
    assert_eq!(hill(&elements(&smiles("[Na+].[Cl-]"))), "ClNa");
}

// ------------------------------------------------- ChemDraw → Bondpaper

const AUTHORED: &str = "tests/fixtures/chemdraw_authored";

/// Counts compared between a ChemDraw-authored file, its reading in
/// Bondpaper and Bondpaper's CDXML and CDX of it.
pub(crate) fn object_counts(d: &Doc) -> BTreeMap<&'static str, usize> {
    let spectra = d.figures.iter().filter(|f| f.spectrum.is_some()).count();
    let brackets = d.figures.iter().filter(|f| crate::brackets::bracket(f).is_some()).count();
    let lanes = d.plates.iter().map(|p| p.lanes.len()).sum::<usize>() + d.gels.iter().map(|g| g.lanes.len()).sum::<usize>();
    BTreeMap::from([
        ("atoms", d.atoms.len()),
        ("bonds", d.bonds.len()),
        ("captions", d.notes.len()),
        ("arrows", d.arrows.len()),
        ("figures", d.figures.len()),
        ("brackets", brackets),
        ("spectra", spectra),
        ("plates", d.plates.len()),
        ("gels", d.gels.len()),
        ("lanes", lanes),
        ("grids", d.grids.len()),
        ("tables", d.tables.len()),
        ("symbols", d.symbols.len()),
        ("attachments", d.attachments.len()),
        ("ring_fills", d.ring_fills.len()),
        ("highlights", d.atoms.iter().filter(|a| a.highlight.is_some()).count()),
        ("maps", d.atoms.iter().filter(|a| a.map != 0).count()),
        ("isotopes", d.atoms.iter().filter(|a| a.isotope != 0).count()),
        ("charges", d.atoms.iter().filter(|a| a.q != 0).count()),
        ("radicals", d.atoms.iter().filter(|a| a.radical != crate::atoms::Radical::None).count()),
        ("queries", d.atoms.iter().filter(|a| a.query.is_some()).count()),
        ("stereo_groups", d.atoms.iter().filter(|a| a.stereo_group.is_some()).count()),
        ("stereo_flags", d.stereo_flags.len()),
        ("shown_stereo", d.atoms.iter().filter(|a| a.stereo_shown == Some(true)).count()),
        ("rotated_captions", d.notes.iter().filter(|c| !crate::cdxml_attrs::upright(&c.2.angle)).count()),
        ("data", d.data_attachments.len()),
        ("annotations", d.annotations.len()),
        ("schemes", d.schemes.len()),
        ("pages_across", d.print.across.max(1) as usize),
        ("pages_down", d.print.down.max(1) as usize),
        ("properties", d.properties.len()),
    ])
}

/// `expected.tsv`: `file  key=value  key=value …`, `#` starts a comment.
/// Keys are those of `object_counts` plus `formula` (Hill order, isotopes
/// folded). Rows for files not present are skipped.
pub(crate) fn expectations(text: &str) -> Vec<(String, Vec<(String, String)>)> {
    text.lines()
        .map(|l| l.split('#').next().unwrap_or("").trim())
        .filter(|l| !l.is_empty())
        .map(|l| {
            let mut it = l.split_whitespace();
            let name = it.next().unwrap().to_string();
            let kv = it.filter_map(|p| p.split_once('=')).map(|(k, v)| (k.to_string(), v.to_string())).collect();
            (name, kv)
        })
        .collect()
}

/// Atoms, bonds and captions as ChemDraw stored them in a CDXML file
/// (top-level fragments: nickname and abbreviation contents not counted).
fn cdxml_counts(text: &str) -> Option<(usize, usize, usize)> {
    let (norm, _) = crate::cdxml_compat::normalize(text).ok()?;
    let x = roxmltree::Document::parse_with_options(&norm, roxmltree::ParsingOptions { allow_dtd: true, nodes_limit: 4_000_000 }).ok()?;
    let in_node = |n: &roxmltree::Node| n.ancestors().skip(1).any(|a| a.has_tag_name("n"));
    let atoms = x.descendants().filter(|n| n.has_tag_name("n") && !in_node(n)).count();
    let bonds = x.descendants().filter(|n| n.has_tag_name("b") && !in_node(n)).count();
    let captions = x
        .descendants()
        .filter(|n| {
            n.has_tag_name("t")
                && !n.ancestors().any(|a| {
                    a.has_tag_name("n")
                        || a.has_tag_name("objecttag")
                        || a.has_tag_name("plasmidmap")
                        || a.has_tag_name("tlcplate")
                        || a.has_tag_name("gepplate")
                        || a.has_tag_name("spectrum")
                        || a.has_tag_name("table")
                        || a.has_tag_name("stoichiometrygrid")
                })
        })
        .count();
    Some((atoms, bonds, captions))
}

fn open_authored(p: &Path) -> Result<Doc, String> {
    let bytes = std::fs::read(p).map_err(|e| e.to_string())?;
    match p.extension().and_then(|e| e.to_str()).map(str::to_ascii_lowercase).as_deref() {
        Some("cdx") => Doc::from_cdx(&bytes),
        _ => Doc::xml_report(&String::from_utf8_lossy(&bytes)).map(|(d, _)| d),
    }
}

/// Checks one ChemDraw-authored file; returns the problems found.
pub(crate) fn check_authored(p: &Path, expected: &[(String, String)]) -> Vec<String> {
    let name = p.file_name().unwrap().to_string_lossy().to_string();
    let d = match open_authored(p) {
        Ok(d) => d,
        Err(e) => return vec![format!("{name}: does not open: {e}")],
    };
    let mut bad = vec![];
    // What the file itself says (CDXML only: atoms and bonds as stored).
    if p.extension().is_some_and(|e| e.eq_ignore_ascii_case("cdxml")) {
        let text = String::from_utf8_lossy(&std::fs::read(p).unwrap()).to_string();
        // (R15-2: ChemDraw 23 stores a HELM sequence as one node per
        // monomer, three per nucleotide, with second links as second bonds;
        // Bondpaper reads it as one residue per nucleotide, so node counts
        // differ by design. Its tests compare HELM and formula instead.)
        let monomer_form = text.contains(r#"NodeType="Monomer""#);
        if let Some((a, b, _)) = cdxml_counts(&text).filter(|_| !monomer_form) {
            if (d.atoms.len(), d.bonds.len()) != (a, b) {
                bad.push(format!("{name}: {a} atoms/{b} bonds in the file, {}/{} read", d.atoms.len(), d.bonds.len()))
            }
        }
        if let Some(why) = crate::savefmt::unread_cdxml(&text) {
            bad.push(format!("{name}: not read: {why}"))
        }
    }
    // What the person who drew it wrote down.
    let counts = object_counts(&d);
    for (k, v) in expected {
        if k == "formula" {
            let f = hill(&elements(&d));
            if &f != v {
                bad.push(format!("{name}: formula {f}, expected {v}"))
            }
        } else if let Some(&n) = counts.get(k.as_str()) {
            if v.parse::<usize>().ok() != Some(n) {
                bad.push(format!("{name}: {k} = {n}, expected {v}"))
            }
        } else {
            bad.push(format!("{name}: unknown key {k} in expected.tsv"))
        }
    }
    // Round trip through Bondpaper's writers: nothing lost, same counts and
    // formula.
    let f = elements(&d);
    for ext in ["cdxml", "cdx"] {
        match crate::savefmt::losses(&d, ext) {
            Ok(None) => {}
            Ok(Some(l)) => bad.push(format!("{name} → {ext}: loses {l}")),
            Err(e) => bad.push(format!("{name} → {ext}: {e}")),
        }
        let Ok(bytes) = crate::savefmt::encode(&d, ext, true, "") else { continue };
        let back = reopen(&bytes, ext);
        if object_counts(&back) != counts {
            let diff: Vec<String> = counts
                .iter()
                .filter(|(k, v)| object_counts(&back).get(*k) != Some(v))
                .map(|(k, v)| format!("{k} {v}→{}", object_counts(&back)[k]))
                .collect();
            bad.push(format!("{name} → {ext}: {}", diff.join(", ")))
        }
        if elements(&back) != f {
            bad.push(format!("{name} → {ext}: formula {} → {}", hill(&f), hill(&elements(&back))))
        }
        // Document Properties, each with its name, type, rule and value
        // (R11-0, fixture 33).
        if back.properties != d.properties {
            bad.push(format!("{name} → {ext}: document properties {:?} → {:?}", d.properties, back.properties))
        }
    }
    bad
}

/// The CDX and the CDXML of the same drawing (`p` is the .cdx) read the
/// same: counts, formula and Document Properties (R11-0).
pub(crate) fn check_twin(p: &Path) -> Option<String> {
    if !p.extension().is_some_and(|e| e.eq_ignore_ascii_case("cdx")) {
        return None;
    }
    let (Ok(a), Ok(b)) = (open_authored(p), open_authored(&p.with_extension("cdxml"))) else { return None };
    let same = object_counts(&a) == object_counts(&b) && elements(&a) == elements(&b) && a.properties == b.properties;
    let name = p.file_name().unwrap_or_default().to_string_lossy();
    let stem = p.file_stem().unwrap_or_default().to_string_lossy();
    (!same).then(|| format!("{name}: the .cdx and .cdxml of {stem} read differently"))
}

/// Every file in `tests/fixtures/chemdraw_authored/` (saved from ChemDraw
/// itself) opens, matches its counts and `expected.tsv`, the CDX and CDXML
/// of the same drawing agree, and both round-trip through Bondpaper's CDXML
/// and CDX with nothing lost.
#[test]
fn chemdraw_authored_fixtures_open_and_round_trip() {
    let dir = root().join(AUTHORED);
    let expected = std::fs::read_to_string(dir.join("expected.tsv")).map(|t| expectations(&t)).unwrap_or_default();
    let mut files: Vec<PathBuf> = std::fs::read_dir(&dir)
        .into_iter()
        .flatten()
        .flatten()
        .map(|e| e.path())
        .filter(|p| p.extension().is_some_and(|e| e.eq_ignore_ascii_case("cdx") || e.eq_ignore_ascii_case("cdxml")))
        .collect();
    files.sort();
    let mut bad = vec![];
    for p in &files {
        let name = p.file_name().unwrap().to_string_lossy();
        let stem = p.file_stem().unwrap().to_string_lossy();
        // A row names the file ("x.cdx") or both formats ("x").
        let exp: Vec<(String, String)> =
            expected.iter().filter(|(n, _)| *n == *name || *n == *stem).flat_map(|(_, kv)| kv.clone()).collect();
        bad.extend(check_authored(p, &exp));
        bad.extend(check_twin(p));
    }
    assert!(bad.is_empty(), "{bad:#?}");
}

/// The fixture checker itself, on hand-written ChemDraw-style files (the
/// real ChemDraw-authored ones are added by a person; see
/// tools/chemdraw_check.md).
#[test]
fn fixture_checker_finds_mismatches() {
    let dir = std::env::temp_dir().join(format!("bondpaper-r73-{}", std::process::id()));
    std::fs::create_dir_all(&dir).unwrap();
    let p = dir.join("scheme.cdxml");
    std::fs::write(&p, include_str!("../tests/fixtures/chemdraw/reaction_scheme.cdxml")).unwrap();
    let d = open_authored(&p).unwrap();
    let f = hill(&elements(&d));
    let ok = vec![("formula".to_string(), f.clone()), ("arrows".into(), d.arrows.len().to_string())];
    assert_eq!(check_authored(&p, &ok), Vec::<String>::new());
    let wrong = vec![("formula".to_string(), "C99".to_string()), ("plates".into(), "1".into()), ("nonsense".into(), "1".into())];
    let bad = check_authored(&p, &wrong);
    assert_eq!(bad.len(), 3, "{bad:#?}");
    // The CDX Bondpaper writes of it checks clean too.
    let c = dir.join("scheme.cdx");
    std::fs::write(&c, d.to_cdx().unwrap()).unwrap();
    assert_eq!(check_authored(&c, &ok), Vec::<String>::new());
    // A broken file is reported, not a panic.
    let b = dir.join("broken.cdx");
    std::fs::write(&b, b"VjCD0100garbage").unwrap();
    assert_eq!(check_authored(&b, &[]).len(), 1);
    assert_eq!(
        expectations("# c\nx.cdx atoms=3 formula=CH4 # note\n\ny plates=1\n"),
        vec![
            ("x.cdx".to_string(), vec![("atoms".into(), "3".into()), ("formula".into(), "CH4".into())]),
            ("y".to_string(), vec![("plates".into(), "1".into())])
        ]
    );
    let _ = std::fs::remove_dir_all(&dir);
}

// ------------------------------------------- writer fixes found by ChemScript

fn bracketed(usage: crate::brackets::Usage) -> Doc {
    features()
        .into_iter()
        .find(|(n, _)| *n == if usage == crate::brackets::Usage::Sru { "polymer_sru" } else { "multiple_group" })
        .map(|(_, mut d)| {
            let k = d.figures.len() - 1;
            crate::brackets::set_usage(&mut d.figures[k], usage);
            d
        })
        .unwrap()
}

/// ChemDraw's engine reads no structure from a bracketed group without its
/// two `<bracketattachment>` children (found by tools/chemdraw_reverse.py):
/// each names the bracket graphic, and the bonds crossing that side are
/// `<crossingbond>`s with their inner atom.
#[test]
fn bracketed_groups_name_their_bracket_and_crossing_bonds() {
    use crate::brackets::Usage;
    let d = bracketed(Usage::Sru);
    let xml = d.cdxml();
    let x = roxmltree::Document::parse(&xml).unwrap();
    let graphic = x.descendants().find(|n| n.attribute("GraphicType") == Some("Bracket")).unwrap().attribute("id").unwrap();
    let group = x.descendants().find(|n| n.has_tag_name("bracketedgroup")).unwrap();
    let att: Vec<_> = group.children().filter(|n| n.has_tag_name("bracketattachment")).collect();
    assert_eq!(att.len(), 2);
    assert!(att.iter().all(|a| a.attribute("GraphicID") == Some(graphic)));
    // CCCC with C2–C3 inside: bonds 1–2 and 3–4 cross, one on each side.
    let crossing: Vec<(&str, &str)> = att
        .iter()
        .map(|a| {
            let c: Vec<_> = a.children().filter(|n| n.has_tag_name("crossingbond")).collect();
            assert_eq!(c.len(), 1);
            (c[0].attribute("BondID").unwrap(), c[0].attribute("InnerAtomID").unwrap())
        })
        .collect();
    let bond_of = |id: &str| x.descendants().find(|n| n.has_tag_name("b") && n.attribute("id") == Some(id)).unwrap();
    for (b, inner) in &crossing {
        let b = bond_of(b);
        assert!([b.attribute("B"), b.attribute("E")].contains(&Some(*inner)));
        assert!(["3", "4"].contains(inner));
    }
    assert_ne!(crossing[0].1, crossing[1].1);
    // Object ids are unique in the document (font ids are their own table).
    let mut ids: Vec<&str> = x.descendants().filter(|n| !n.has_tag_name("font")).filter_map(|n| n.attribute("id")).collect();
    let n = ids.len();
    ids.sort_unstable();
    ids.dedup();
    assert_eq!(ids.len(), n);
    // Reading it back keeps the usage and label, and the file reports
    // nothing unread.
    let (back, skipped) = Doc::xml_report(&xml).unwrap();
    assert_eq!(skipped.list(), None);
    assert_eq!(crate::brackets::bracket(back.figures.last().unwrap()).unwrap().usage, Usage::Sru);
    assert_eq!(back.figures.last().unwrap().label, "n");
    // A Multiple Group over a whole molecule has no crossing bonds but still
    // both attachments.
    let m = bracketed(Usage::Multiple(2)).cdxml();
    assert_eq!(m.matches("<bracketattachment").count(), 2);
    assert_eq!(m.matches("<crossingbond").count(), 0);
}

/// CDX stores bracketed-group properties under ChemDraw's numbers
/// (0x0a24 usage, 0x0a25 pattern, 0x0a26 flip, 0x0a27 objects, 0x0a28
/// repeat count, 0x0a2a SRU label, 0x0a2b–0x0a2d attachment ids), not as
/// Bondpaper-private properties ChemDraw ignores. ChemScript computes the
/// ×2 formula of `multiple_group.cdx` from them.
#[test]
fn bracket_properties_use_chemdraw_cdx_numbers() {
    use crate::brackets::Usage;
    let has = |bytes: &[u8], tag: u16, value: &[u8]| {
        let mut pat = tag.to_le_bytes().to_vec();
        pat.extend((value.len() as u16).to_le_bytes());
        pat.extend(value);
        bytes.windows(pat.len()).any(|w| w == pat.as_slice())
    };
    let cdx = bracketed(Usage::Multiple(2)).to_cdx().unwrap();
    assert!(has(&cdx, 0x0a24, &[16]), "usage MultipleGroup");
    assert!(has(&cdx, 0x0a28, &2f64.to_le_bytes()), "repeat count");
    let text = String::from_utf8_lossy(&cdx);
    for private in ["BracketUsage", "RepeatCount", "BracketedObjectIDs", "GraphicID"] {
        assert!(!text.contains(private), "{private} written as a private property");
    }
    let sru = bracketed(Usage::Sru);
    let cdx = sru.to_cdx().unwrap();
    assert!(has(&cdx, 0x0a24, &[3]), "usage SRU");
    assert!(has(&cdx, 0x0a25, &[0]), "head-to-tail");
    // Everything comes back from CDX.
    for d in [bracketed(Usage::Multiple(3)), sru] {
        let back = Doc::from_cdx(&d.to_cdx().unwrap()).unwrap();
        let (a, b) = (crate::brackets::bracket(d.figures.last().unwrap()), crate::brackets::bracket(back.figures.last().unwrap()));
        assert_eq!(a, b);
        assert_eq!(d.figures.last().unwrap().label, back.figures.last().unwrap().label);
        assert_eq!(elements(&d), elements(&back));
        assert_eq!(crate::savefmt::losses(&d, "cdx").unwrap(), None);
    }
    // Every usage Bondpaper offers survives CDX (values ChemDraw has no
    // number for stay private).
    for u in Usage::MENU {
        let d = bracketed(u);
        let back = Doc::from_cdx(&d.to_cdx().unwrap()).unwrap();
        assert_eq!(crate::brackets::bracket(back.figures.last().unwrap()).map(|b| b.usage), Some(u), "{u:?}");
    }
}

/// The shipped `expected.tsv` uses only keys the checker knows, and names
/// the fixtures of the protocol in tools/chemdraw_check.md.
#[test]
fn expected_table_is_well_formed() {
    let text = std::fs::read_to_string(root().join(AUTHORED).join("expected.tsv")).unwrap();
    let rows = expectations(&text);
    // Rows 01–38 of the protocol (backlog10 §5 G), plus the round-13
    // biopolymer drawings 41 and 41b (42 is a HELM text, not a drawing),
    // plus the round-15 window's 36_page_definitions_user and 41a–41h, 43
    // and 44 (R16-0).
    assert_eq!(rows.len(), 51);
    let known = object_counts(&Doc::default());
    let protocol = std::fs::read_to_string(root().join("tools/chemdraw_check.md")).unwrap();
    for (name, kv) in &rows {
        assert!(protocol.contains(name.as_str()), "{name} is not in tools/chemdraw_check.md");
        for (k, v) in kv {
            assert!(k == "formula" || known.contains_key(k.as_str()), "{name}: {k}");
            if k == "formula" {
                assert!(v.chars().all(|c| c.is_ascii_alphanumeric()), "{name}: {v}")
            } else {
                assert!(v.parse::<usize>().is_ok(), "{name}: {k}={v}")
            }
        }
    }
}
