//! Round 6, package 5: biology objects without silent loss.
//!
//! The fixtures in `tests/fixtures/chemdraw` are written by hand to mimic
//! ChemDraw's BioDraw objects. When ChemDraw is installed, the sample tests
//! also open its own documents (nothing is copied from them).
use crate::bioshapes::{Bio, BioKind};
use crate::editor::Editor;
use crate::hotkeys::{Hot, Table};
use crate::model::Doc;
use std::path::{Path, PathBuf};

const CELL: &str = include_str!("../tests/fixtures/chemdraw/biodraw_cell.cdxml");
const MAP: &str = include_str!("../tests/fixtures/chemdraw/plasmid_map.cdxml");
const BIO_TAGS: [&str; 4] = ["bioshape", "plasmidmap", "plasmidregion", "plasmidmarker"];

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
/// Curves with at least two distinct points.
fn drawn_curves(xml: &str) -> usize {
    let doc = roxmltree::Document::parse_with_options(xml, roxmltree::ParsingOptions { allow_dtd: true, nodes_limit: 4_000_000 }).unwrap();
    doc.descendants()
        .filter(|n| n.has_tag_name("curve"))
        .filter(|n| {
            let v: Vec<&str> = n.attribute("CurvePoints").unwrap_or("").split_whitespace().collect();
            v.chunks_exact(2).any(|p| p != &v[..2])
        })
        .count()
}
/// Elements named `tag` in CDXML text.
fn count(xml: &str, tag: &str) -> usize {
    let doc = roxmltree::Document::parse_with_options(
        xml,
        roxmltree::ParsingOptions {
            allow_dtd: true,
            nodes_limit: 4_000_000,
        },
    )
    .unwrap();
    doc.descendants().filter(|n| n.has_tag_name(tag)).count()
}
fn shapes(d: &Doc) -> Vec<BioKind> {
    d.figures
        .iter()
        .filter_map(|f| match f.bio.as_deref() {
            Some(Bio::Shape(s)) => Some(s.kind),
            _ => None,
        })
        .collect()
}
fn maps(d: &Doc) -> Vec<&crate::plasmid::PlasmidMap> {
    d.figures
        .iter()
        .filter_map(|f| match f.bio.as_deref() {
            Some(Bio::Plasmid(p)) => Some(p),
            _ => None,
        })
        .collect()
}
/// Opens `xml`, checks that every bio object was read and drawn, saves it
/// as CDXML and CDX, and checks the bio element counts of the saved file.
fn round_trip(name: &str, xml: &str) -> Doc {
    let d = Doc::parse(xml, "cdxml").unwrap_or_else(|e| panic!("{name}: {e}"));
    assert_eq!(shapes(&d).len(), count(xml, "bioshape"), "{name}: bio shapes read");
    assert_eq!(maps(&d).len(), count(xml, "plasmidmap"), "{name}: plasmid maps read");
    assert_eq!(maps(&d).iter().map(|m| m.regions.len()).sum::<usize>(), count(xml, "plasmidregion"), "{name}: regions");
    assert_eq!(maps(&d).iter().map(|m| m.markers.len()).sum::<usize>(), count(xml, "plasmidmarker"), "{name}: markers");
    // Recognisable: every bio object draws an outline of its own, not the
    // plain ellipse of its frame.
    for f in d.figures.iter().filter(|f| f.bio.is_some()) {
        let marks: Vec<_> = f.marks().collect();
        assert!(!marks.is_empty(), "{name}");
        let plain = crate::figures::Figure { bio: None, ..f.clone() };
        assert_ne!(f.paths(), plain.paths(), "{name}");
    }
    let saved = d.cdxml();
    for tag in BIO_TAGS {
        assert_eq!(count(&saved, tag), count(xml, tag), "{name}: <{tag}> after saving");
    }
    // Groups are written together, so compare kinds, not their order.
    let sorted = |d: &Doc| {
        let mut v: Vec<String> = shapes(d).iter().map(|k| format!("{k:?}")).collect();
        v.sort();
        v
    };
    let back = Doc::parse(&saved, "cdxml").unwrap();
    assert_eq!(sorted(&back), sorted(&d), "{name}");
    assert_eq!(back.figures.len(), d.figures.len(), "{name}");
    let cdx = Doc::from_cdx(&d.to_cdx().unwrap()).unwrap();
    assert_eq!(sorted(&cdx), sorted(&d), "{name}: CDX");
    assert_eq!(maps(&cdx).len(), maps(&d).len(), "{name}: CDX");
    d
}

// ------------------------------------------------------------ fixtures

#[test]
fn hand_written_cell_opens_draws_and_saves_back() {
    let d = round_trip("biodraw_cell", CELL);
    use BioKind::*;
    assert_eq!(
        shapes(&d),
        vec![MembraneEllipse, Mitochondrion, Golgi, EndoplasmicReticulum, RibosomeA, RibosomeB, MembraneArc, Receptor, Dna, HelixProtein]
    );
    // Groups keep their bio members; the arrow and caption are unchanged.
    assert_eq!(d.groups.len(), 2);
    assert_eq!(d.groups[0].figures.len(), 7);
    assert_eq!(d.groups[1].figures.len(), 2);
    assert_eq!((d.arrows.len(), d.notes.len()), (1, 1));
    let saved = d.cdxml();
    assert_eq!(count(&saved, "group"), 2);
    // The open status has nothing to report.
    assert_eq!(crate::savefmt::unread_cdxml(CELL), None);
    // Saving in place keeps everything (no loss question).
    assert_eq!(crate::savefmt::losses(&d, "cdxml"), Ok(None));
    assert_eq!(crate::savefmt::losses(&d, "cdx"), Ok(None));
}

#[test]
fn hand_written_plasmid_map_opens_draws_and_saves_back() {
    let d = round_trip("plasmid_map", MAP);
    let m = maps(&d)[0];
    assert_eq!((m.base_pairs, m.regions.len(), m.markers.len()), (Some(2000), 3, 2));
    assert_eq!(crate::savefmt::unread_cdxml(MAP), None);
    // Moving the map moves everything it draws.
    let mut moved = d.clone();
    moved.figures[0].map(&|p| p + emath::vec2(30., 0.));
    let before = crate::bioshapes::extent(&d.figures[0]);
    let after = crate::bioshapes::extent(&moved.figures[0]);
    assert!(before.iter().zip(&after).all(|(a, b)| (*b - *a - emath::vec2(30., 0.)).length() < 1e-3));
}

#[test]
fn bio_figures_survive_bond_files() {
    let d = Doc::parse(CELL, "cdxml").unwrap();
    let mut m = Doc::parse(MAP, "cdxml").unwrap();
    m.figures.extend(d.figures.iter().cloned());
    let text = serde_json::to_string(&m).unwrap();
    let back = Doc::parse(&text, "bond").unwrap();
    assert_eq!(back.figures, m.figures);
}

// ------------------------------------------------------------ installed ChemDraw

/// The two samples named in the acceptance criteria.
#[test]
fn installed_plasmid_and_cell_samples_open_and_save_back() {
    let Some(dir) = chemdraw_dir() else { return };
    for name in ["pBI Plasmid.cdxml", "Cell Structure.cdxml"] {
        let p = dir.join("Samples").join(name);
        let Ok(xml) = std::fs::read_to_string(&p) else { continue };
        let d = round_trip(name, &xml);
        let saved = d.cdxml();
        // Everything else in these samples comes back too.
        for tag in ["group", "arrow", "t"] {
            assert_eq!(count(&saved, tag), count(&xml, tag), "{name}: <{tag}>");
        }
        // Curves too, also empty ones (no points, or one point repeated),
        // which draw nothing but are kept as ChemDraw wrote them (R11-4).
        assert_eq!(count(&saved, "curve"), count(&xml, "curve"), "{name}: <curve>");
        assert!(drawn_curves(&xml) < count(&xml, "curve") || name.starts_with("pBI"));
        let unread = crate::savefmt::unread_cdxml(&xml).unwrap_or_default();
        assert!(!unread.contains("bio") && !unread.contains("plasmid"), "{name}: {unread}");
        if name.starts_with("pBI") {
            let m = maps(&d)[0];
            assert_eq!(m.base_pairs, Some(4400));
            assert_eq!((m.regions.len(), m.markers.len()), (11, 16));
            assert!(m.markers.iter().any(|k| k.label.as_ref().is_some_and(|l| l.text == "EagI(4353)")));
        } else {
            assert_eq!(shapes(&d).len(), 26);
        }
    }
}

/// Every installed document with BioDraw objects.
#[test]
fn installed_biodraw_documents_keep_their_objects() {
    let Some(dir) = chemdraw_dir() else { return };
    let mut files = vec![];
    walk(&dir, &mut files);
    let mut seen = 0;
    for p in files {
        let Ok(xml) = std::fs::read_to_string(&p) else { continue };
        if !BIO_TAGS.iter().any(|t| xml.contains(&format!("<{t}"))) {
            continue;
        }
        seen += 1;
        round_trip(&p.display().to_string(), &xml);
    }
    assert!(seen >= 10, "{seen}");
}

// ------------------------------------------------------------ residue hotkeys

const RESIDUE_KEYS: &str = r#"<?xml version="1.0"?>
<!DOCTYPE Objects SYSTEM "hotkeys.dtd">
<Objects>
 <Object type="AA1">
  <Commands><Command id="AA1" description="Residue"/></Commands>
  <Hotkeys>
   <Hotkey key="A" command="AA1" value="A" description="Alanine"/>
   <Hotkey key="g" command="AA1" value="G" description="Glycine"/>
   <Hotkey key="z" command="AA1" value="Z" description="not a residue"/>
  </Hotkeys>
 </Object>
 <Object type="DNA">
  <Commands><Command id="DNA" description="Base"/></Commands>
  <Hotkeys><Hotkey key="t" command="DNA" value="T" description="Thymine"/></Hotkeys>
 </Object>
 <Object type="RNA">
  <Commands><Command id="RNA" description="Base"/></Commands>
  <Hotkeys><Hotkey key="u" command="RNA" value="U" description="Uracil"/></Hotkeys>
 </Object>
</Objects>"#;

fn residues(labels: &[&str]) -> Editor {
    let mut d = Doc::default();
    for (i, l) in labels.iter().enumerate() {
        let a = d.add(emath::vec2(i as f32 * 48., 0.), "C");
        d.set_label(a, l);
        if i > 0 {
            d.bonds.push(crate::model::Bond(i - 1, i, 1));
        }
    }
    let mut e = Editor { doc: d, ..Default::default() };
    let (t, note) = Table::with_custom(RESIDUE_KEYS);
    assert!(note.is_some_and(|n| n.contains("Z")), "the bad entry is reported");
    e.keys.table = t;
    e
}

#[test]
fn aa1_hotkey_relabels_a_residue() {
    let mut e = residues(&["Ala", "Ser", "Val"]);
    assert_eq!(e.doc.atoms[1].e, "Ser");
    e.set_hot(Some(Hot::Atom(1)));
    assert!(e.hotkey_char('g'));
    assert_eq!(e.doc.atoms[1].e, "Gly");
    assert!(e.hotkey_char('A'));
    assert_eq!(e.doc.atoms[1].e, "Ala");
    // Undo restores the residue.
    e.exec(crate::commands::Cmd::Undo, &eframe::egui::Context::default());
    assert_eq!(e.doc.atoms[1].e, "Gly");
    // A plain atom keeps the Atom table: residue keys do not apply.
    let mut c = residues(&["Ala"]);
    let i = c.doc.add(emath::vec2(0., 48.), "C");
    c.doc.bonds.push(crate::model::Bond(0, i, 1));
    c.set_hot(Some(Hot::Atom(i)));
    c.hotkey_char('g');
    assert_ne!(c.doc.atoms[i].e, "Gly");
}

#[test]
fn dna_and_rna_hotkeys_swap_the_base() {
    let mut e = residues(&["dA", "DNAC", "rA", "RNAG"]);
    for (i, key, want) in [(0, 't', "dT"), (1, 't', "DNAT"), (2, 'u', "rU"), (3, 'u', "RNAU")] {
        e.set_hot(Some(Hot::Atom(i)));
        assert!(e.hotkey_char(key));
        assert_eq!(e.doc.atoms[i].e, want);
    }
    // An RNA key over a DNA residue is not a residue key.
    e.set_hot(Some(Hot::Atom(0)));
    let before = e.doc.atoms[0].e.clone();
    e.hotkey_char('u');
    assert!(e.doc.atoms[0].e == before || !e.doc.atoms[0].e.starts_with('r'));
    // The built-in tables have no residue keys, as in the shipped file.
    assert_eq!(Table::builtin().residues, Default::default());
    assert!(crate::hotkeys::parse_xml(RESIDUE_KEYS).unwrap().warnings.iter().all(|w| !w.contains("not supported")));
}


