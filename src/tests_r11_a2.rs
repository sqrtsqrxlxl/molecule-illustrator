//! R11-2: text runs kept. A Bondpaper save of a ChemDraw document writes
//! every caption and atom label with the runs ChemDraw wrote (font by name
//! through the font table, face, size, text), so Symbol-font Greek stays
//! Symbol-font Latin codes, a Symbol "-" stays an ASCII hyphen, and the font
//! table keeps every font those runs use.
//!
//! [`compare`] checks run signatures and the font table; the gated corpus
//! test runs it over every CDXML ChemDraw installs, through CDXML and
//! through CDX (nothing is copied from those files). The fixtures here are
//! written by hand.
use crate::model::Doc;
use crate::tests_r9_r::{chemdraw_dir, parse, resaves, walk};
use roxmltree::Node;
use std::collections::{BTreeMap, BTreeSet, HashMap};
use std::path::PathBuf;

/// Font names by id of a document's font table.
fn font_table(doc: &roxmltree::Document) -> HashMap<String, String> {
    doc.descendants()
        .filter(|n| n.has_tag_name("font") && n.parent().is_some_and(|p| p.has_tag_name("fonttable")))
        .filter_map(|n| Some((n.attribute("id")?.to_string(), n.attribute("name")?.to_string())))
        .collect()
}

/// Where a text object is: a node's label or a caption.
fn kind(t: Node) -> &'static str {
    if t.parent().is_some_and(|p| p.has_tag_name("n")) {
        "label"
    } else {
        "caption"
    }
}

/// The run signature of text object `t`: each run's font name, face, size
/// and text, adjacent runs that look the same merged. `None` for a font id
/// the table does not have.
fn runs(t: Node, fonts: &HashMap<String, String>) -> Result<String, String> {
    let mut out: Vec<(String, String, String, String)> = vec![];
    for s in t.children().filter(|s| s.has_tag_name("s")) {
        let font = match s.attribute("font") {
            Some(id) => fonts.get(id).cloned().ok_or_else(|| format!("font id {id} not in the font table"))?,
            None => String::new(),
        };
        let face = s.attribute("face").unwrap_or("0").to_string();
        let size = s.attribute("size").and_then(|v| v.trim().parse::<f64>().ok()).map_or(String::new(), |v| format!("{v:.2}"));
        let text = s.text().unwrap_or("").replace("\r\n", "\n").replace('\r', "\n");
        match out.last_mut() {
            Some(last) if last.0 == font && last.1 == face && last.2 == size => last.3 += &text,
            _ => out.push((font, face, size, text)),
        }
    }
    if out.is_empty() {
        // Text without runs.
        let text: String = t.children().filter(|c| c.is_text()).filter_map(|c| c.text()).collect();
        if !text.trim().is_empty() {
            out.push((String::new(), String::new(), String::new(), text));
        }
    }
    Ok(out.iter().map(|r| format!("[{}|{}|{}|{:?}]", r.0, r.1, r.2, r.3)).collect())
}

/// Text objects that carry visible text, by kind and run signature.
fn signatures(doc: &roxmltree::Document, fonts: &HashMap<String, String>, errors: &mut Vec<String>) -> BTreeMap<String, usize> {
    let mut out = BTreeMap::new();
    for t in doc.descendants().filter(|n| n.has_tag_name("t")) {
        // Object tags and annotations of objects are not this package's.
        if t.ancestors().skip(1).any(|a| a.has_tag_name("objecttag") || a.has_tag_name("annotation")) {
            continue;
        }
        match runs(t, fonts) {
            Ok(r) if r.is_empty() => {}
            Ok(r) => *out.entry(format!("{} {r}", kind(t))).or_default() += 1,
            Err(e) => errors.push(e),
        }
    }
    out
}

/// Font names the runs of a document use.
fn used_fonts(doc: &roxmltree::Document, fonts: &HashMap<String, String>) -> BTreeSet<String> {
    doc.descendants().filter(|n| n.has_tag_name("s")).filter_map(|s| fonts.get(s.attribute("font")?).cloned()).collect()
}

/// Differences in caption and label runs and in the font table between a
/// ChemDraw document and Bondpaper's resave of it.
pub fn compare(orig: &str, out: &str) -> Vec<String> {
    let (a, b) = (parse(orig), parse(out));
    let (fa, fb) = (font_table(&a), font_table(&b));
    let mut diffs = vec![];
    let mut errors = vec![];
    let sa = signatures(&a, &fa, &mut vec![]);
    let sb = signatures(&b, &fb, &mut errors);
    for e in errors {
        diffs.push(format!("font: {e}"))
    }
    for (k, &n) in &sa {
        let m = sb.get(k).copied().unwrap_or(0);
        if m < n {
            diffs.push(format!("lost {k}"))
        }
    }
    for (k, &n) in &sb {
        let m = sa.get(k).copied().unwrap_or(0);
        if m < n {
            diffs.push(format!("new {k}"))
        }
    }
    let names_b: BTreeSet<String> = fb.values().map(|v| v.to_ascii_lowercase()).collect();
    for f in used_fonts(&a, &fa) {
        if !names_b.contains(&f.to_ascii_lowercase()) {
            diffs.push(format!("font table lost {f}"))
        }
    }
    diffs
}

/// Every installed ChemDraw CDXML, resaved by Bondpaper as CDXML and as
/// CDX, compared run by run (skipped without ChemDraw). With
/// `R11_2_REPORT` set, the per-file differences are written there;
/// `R11_2_ONLY` limits the files to names containing it.
#[test]
fn chemdraw_corpus_keeps_caption_and_label_runs() {
    let Some(dir) = chemdraw_dir() else { return };
    let mut files = vec![];
    walk(&dir, &mut files);
    files.sort();
    let mut report = String::new();
    let mut totals: BTreeMap<String, usize> = BTreeMap::new();
    let mut differing = 0;
    let only = std::env::var("R11_2_ONLY").ok();
    for p in &files {
        if only.as_ref().is_some_and(|o| !p.to_string_lossy().contains(o.as_str())) {
            continue;
        }
        let Ok(orig) = std::fs::read_to_string(p) else { continue };
        let mut all: BTreeMap<String, usize> = BTreeMap::new();
        match resaves(&orig) {
            Ok((xml, back)) => {
                if let Some(out) = std::env::var_os("R11_2_OUT") {
                    let name = p.strip_prefix(&dir).unwrap_or(p).to_string_lossy().replace(['\\', '/', ' '], "_");
                    std::fs::write(PathBuf::from(&out).join(&name), &xml).unwrap();
                    std::fs::write(PathBuf::from(&out).join(name + ".cdx.cdxml"), &back).unwrap();
                }
                for d in compare(&orig, &xml) {
                    *all.entry(d).or_default() += 1
                }
                for d in compare(&orig, &back) {
                    *all.entry(format!("cdx: {d}")).or_default() += 1
                }
            }
            Err(e) => {
                all.insert(format!("error {e}"), 1);
            }
        }
        if !all.is_empty() {
            differing += 1;
            report += &format!("## {}\n", p.strip_prefix(&dir).unwrap_or(p).display());
            for (k, v) in &all {
                report += &format!("{v}\t{k}\n");
                *totals.entry(k.clone()).or_default() += 1
            }
        }
    }
    let mut summary = format!("{differing} of {} files differ\n", files.len());
    let mut t: Vec<_> = totals.into_iter().collect();
    t.sort_by(|a, b| b.1.cmp(&a.1));
    for (k, v) in t.iter().take(60) {
        summary += &format!("{v}\t{k}\n")
    }
    if let Some(out) = std::env::var_os("R11_2_REPORT") {
        std::fs::write(out, format!("{summary}\n{report}")).unwrap();
    }
    println!("{summary}");
    assert_eq!(differing, 0, "{summary}");
}

// ------------------------------------------------------------------ fixtures
//
// Written by hand in ChemDraw's CDXML vocabulary.

/// Reaction conditions with a Symbol "D" (Δ), a protein name with a Symbol
/// "b" (β), a Symbol hyphen between two solvents, a mixed-font caption in
/// the Formula face, and an atom label whose first letter is a Symbol "b".
pub(crate) const SYMBOL_DOC: &str = r#"<?xml version="1.0" encoding="UTF-8" ?>
<CDXML BondLength="14.4" LabelFont="3" LabelSize="10" CaptionFont="3" CaptionSize="10"><fonttable><font id="3" charset="iso-8859-1" name="Arial"/><font id="4" charset="iso-8859-1" name="Times New Roman"/><font id="7" charset="Unknown" name="Symbol"/><font id="9" charset="iso-8859-1" name="Arial Bold"/></fonttable><colortable><color r="1" g="1" b="1"/><color r="0" g="0" b="0"/><color r="1" g="0" b="0"/></colortable><page id="1" BoundingBox="0 0 540 720"
><t id="10" p="100 100" Z="1" Justification="Left"><s font="3" size="10" color="0">DMSO, </s><s font="7" size="10" color="0">D</s></t
><t id="11" p="100 130" Z="2"><s font="3" size="12" face="1" color="4">G</s><s font="7" size="12" face="1" color="4">b</s><s font="3" size="12" face="1" color="4">L</s></t
><t id="12" p="100 160" Z="3"><s font="4" size="10" face="96">H2O</s><s font="7" size="10" face="96">-</s><s font="9" size="10" face="96">DMSO</s></t
><fragment id="20" Z="4"><n id="21" p="200 100" Z="5" NodeType="Unspecified"><t p="196.4 103.6" BoundingBox="196.4 96 222 104" LabelJustification="Left"><s font="7" size="10" face="96">b</s><s font="3" size="10" face="96">Ala</s></t></n><n id="22" p="214.4 100" Z="6"/><b id="23" Z="7" B="21" E="22"/></fragment
></page></CDXML>"#;

/// The text and font name of each run of `xml`, in document order.
fn run_list(xml: &str) -> Vec<(String, String, String)> {
    let doc = parse(xml);
    let fonts = font_table(&doc);
    doc.descendants()
        .filter(|s| s.has_tag_name("s"))
        .map(|s| {
            (
                fonts.get(s.attribute("font").unwrap_or("")).cloned().unwrap_or_default(),
                s.attribute("face").unwrap_or("0").to_string(),
                s.text().unwrap_or("").to_string(),
            )
        })
        .collect()
}

fn run(font: &str, face: &str, text: &str) -> (String, String, String) {
    (font.into(), face.into(), text.into())
}

#[test]
fn symbol_runs_are_written_back_as_chemdraw_wrote_them() {
    let (out, back) = resaves(SYMBOL_DOC).unwrap();
    for (x, how) in [(&out, "CDXML"), (&back, "CDX")] {
        assert_eq!(compare(SYMBOL_DOC, x), Vec::<String>::new(), "{how}\n{x}");
        let runs = run_list(x);
        for r in [
            run("Arial", "0", "DMSO, "),
            run("Symbol", "0", "D"),
            run("Symbol", "1", "b"),
            run("Times New Roman", "96", "H2O"),
            run("Symbol", "96", "-"),
            run("Arial Bold", "96", "DMSO"),
            run("Symbol", "96", "b"),
            run("Arial", "96", "Ala"),
        ] {
            assert!(runs.contains(&r), "{how}: {r:?} missing from {runs:?}");
        }
        // No Unicode Greek, no minus sign: ChemDraw's own codes.
        for c in ['Δ', 'β', '−'] {
            assert!(!x.contains(c), "{how}: {c}\n{x}");
        }
        // The colours are the original's by value.
        let doc = parse(x);
        let palette = crate::captions::palette(doc.root_element());
        let red = doc.descendants().find(|s| s.has_tag_name("s") && s.text() == Some("G")).and_then(|s| s.attribute("color")).and_then(|c| c.parse::<usize>().ok()).unwrap();
        assert_eq!(palette[red - 2], [255, 0, 0], "{how}");
    }
    // Bondpaper itself shows the Greek letters.
    let d = Doc::parse(SYMBOL_DOC, "cdxml").unwrap();
    let texts: Vec<&str> = d.notes.iter().map(|n| n.1.as_str()).collect();
    assert_eq!(texts, ["DMSO, Δ", "GβL", "H2O−DMSO"]);
}

#[test]
fn the_font_table_keeps_the_fonts_the_runs_use() {
    let (out, _) = resaves(SYMBOL_DOC).unwrap();
    let doc = parse(&out);
    let table = font_table(&doc);
    let names: BTreeSet<&str> = table.values().map(String::as_str).collect();
    for f in ["Arial", "Times New Roman", "Symbol", "Arial Bold"] {
        assert!(names.contains(f), "{f}: {names:?}");
    }
    // ChemDraw's character set for the Symbol font.
    let symbol = doc.descendants().find(|f| f.has_tag_name("font") && f.attribute("name") == Some("Symbol")).unwrap();
    assert_eq!(symbol.attribute("charset"), Some("Unknown"));
    // Every run names a font of the table.
    for s in doc.descendants().filter(|s| s.has_tag_name("s")) {
        assert!(table.contains_key(s.attribute("font").unwrap()), "{out}");
    }
}

/// An edited caption is written from Bondpaper's text: Greek that came
/// from a Symbol run goes back to the Symbol font, Greek typed into an
/// Arial run stays Unicode in Arial, and Latin letters typed into a Symbol
/// run are written in the caption's font.
#[test]
fn edited_captions_write_symbol_greek_back_in_the_symbol_font() {
    let mut d = Doc::parse(SYMBOL_DOC, "cdxml").unwrap();
    // "DMSO, Δ" → "DMSO, Δx, 2 h"; "GβL" → "α GβL"; "H2O−DMSO" unchanged.
    d.notes[0].replace_text("DMSO, Δx, 2 h".into());
    d.notes[1].replace_text("α GβL".into());
    for x in [d.cdxml(), Doc::from_cdx(&d.to_cdx().unwrap()).unwrap().cdxml()] {
        let doc = parse(&x);
        let fonts = font_table(&doc);
        let caps: Vec<Vec<(String, String)>> = doc
            .descendants()
            .filter(|t| t.has_tag_name("t") && kind(*t) == "caption")
            .map(|t| t.children().filter(|s| s.has_tag_name("s")).map(|s| (fonts[s.attribute("font").unwrap()].clone(), s.text().unwrap_or("").to_string())).collect())
            .collect();
        let find = |text: &str| caps.iter().find(|c| c.iter().map(|r| r.1.as_str()).collect::<String>() == text).unwrap_or_else(|| panic!("{text}: {caps:?}"));
        let first = find("DMSO, Dx, 2 h");
        assert_eq!(first[1], ("Symbol".to_string(), "D".to_string()), "{first:?}");
        assert!(first[2..].iter().all(|r| r.0 == "Arial"), "{first:?}");
        let second = find("α GbL");
        assert_eq!(second.iter().map(|r| r.0.as_str()).collect::<Vec<_>>(), ["Arial", "Symbol", "Arial"], "{second:?}");
        assert_eq!(second[0].1, "α G");
        // The unchanged caption keeps ChemDraw's runs: a Symbol hyphen,
        // never U+2212.
        let third = find("H2O-DMSO");
        assert_eq!(third[1], ("Symbol".to_string(), "-".to_string()));
        assert!(!x.contains('−') && !x.contains('Δ') && !x.contains('β'), "{x}");
    }
    // Retyping the text as it was gives ChemDraw's runs back.
    d.notes[0].replace_text("DMSO, Δ".into());
    let (out, _) = (d.cdxml(), ());
    assert!(run_list(&out).contains(&run("Symbol", "0", "D")));
}

/// A caption moved, or a label whose atom moved, keeps its runs; a
/// restyled caption is written from the model (Bold face on the Symbol
/// run included).
#[test]
fn moved_text_keeps_its_runs_and_restyled_text_follows_the_model() {
    let mut d = Doc::parse(SYMBOL_DOC, "cdxml").unwrap();
    d.notes[2].0 += emath::vec2(30., 40.);
    for a in &mut d.atoms {
        a.p += emath::vec2(-20., 15.);
    }
    let x = d.cdxml();
    assert_eq!(compare(SYMBOL_DOC, &x), Vec::<String>::new(), "{x}");
    let mut faces = d.notes[0].faces();
    for f in &mut faces {
        f.flags |= 1
    }
    d.notes[0].set_faces(&faces);
    let runs = run_list(&d.cdxml());
    assert!(runs.contains(&run("Symbol", "1", "D")), "{runs:?}");
    assert!(runs.contains(&run("Arial", "1", "DMSO, ")), "{runs:?}");
}

/// A Bondpaper drawing of its own (no ChemDraw runs) writes Unicode Greek
/// in its caption font, as before.
#[test]
fn typed_greek_in_a_new_caption_stays_unicode() {
    let mut d = Doc::default();
    d.notes.push(crate::captions::Caption::plain(emath::vec2(10., 10.), "ΔG = −5 kJ".into()));
    let x = d.cdxml();
    assert!(x.contains("ΔG = −5 kJ"), "{x}");
    assert!(!x.contains(r#"name="Symbol""#), "{x}");
}

/// A .bond file keeps the runs (and old .bond files without them load).
#[test]
fn kept_runs_survive_a_bond_file() {
    let d = Doc::parse(SYMBOL_DOC, "cdxml").unwrap();
    let json = serde_json::to_string(&d).unwrap();
    let again = Doc::parse(&json, "bond").unwrap();
    assert_eq!(again.cdxml(), d.cdxml());
    assert!(run_list(&again.cdxml()).contains(&run("Symbol", "96", "-")));
}
