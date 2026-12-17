//! Text runs as ChemDraw wrote them (R11-2).
//!
//! ChemDraw writes Greek letters and some signs in the Symbol font as Latin
//! codes ("D" for Δ, "b" for β, "-" for a minus), and formula labels in its
//! Formula face (`face="96"`). Bondpaper reads those as Unicode text with
//! per-character faces (`crate::captions::Face`), which is what it draws and
//! edits. Writing that model back would change the file in ways ChemDraw
//! shows: Unicode Greek in another font, U+2212 for a Symbol hyphen,
//! resolved Formula faces, "Arial Bold" as Arial with a bold face.
//!
//! So a caption or label read from ChemDraw keeps its runs ([`Kept`]) with
//! a fingerprint of the text and formatting it was read as. While the
//! caption still matches, [`xml`] writes the runs as they were (font by
//! name, face, size, colour by value, text). Once it is edited, the model is
//! written, and characters that came from a Symbol run (`Face::symbol`) go
//! back to the Symbol font while they have a Symbol code ([`symbol_split`]);
//! anything else is Unicode in the caption's font.
//!
//! The font table is completed by [`fonts_used`] after the page is
//! written: every font a run names is in it, Symbol included.
use crate::captions::{Caption, Face};
use crate::style::DrawingStyle;
use serde::{Deserialize, Serialize};
use std::cell::RefCell;
use std::collections::{BTreeMap, HashMap};

/// One `<s>` run as read.
#[derive(Clone, Debug, Default, PartialEq, Serialize, Deserialize)]
#[serde(default)]
pub struct Run {
    /// Font name from the font table (`None`: no font, or an id the table
    /// does not have).
    #[serde(skip_serializing_if = "Option::is_none")]
    pub font: Option<String>,
    /// `face` as written.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub face: Option<String>,
    /// `size` as written, and in drawing units.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub size: Option<String>,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub size_units: Option<f32>,
    /// Colour by value (`None`: no colour attribute).
    #[serde(skip_serializing_if = "Option::is_none")]
    pub color: Option<[u8; 3]>,
    pub text: String,
}

/// The runs of a text object and the state of the caption they describe.
#[derive(Clone, Debug, Default, PartialEq, Serialize, Deserialize)]
#[serde(default)]
pub struct Kept {
    pub runs: Vec<Run>,
    pub sig: u64,
}

/// Most runs kept for one text object.
const MAX_RUNS: usize = 10_000;

/// Fingerprint of what a caption's runs are made from: its text, faces,
/// font and Interpret Chemically.
pub fn sig(c: &Caption) -> u64 {
    crate::resave::geo_hash(&(&c.1, &c.2.runs, &c.2.font, c.2.interpret))
}

/// The runs of text object `n`, read as `c`.
pub fn read(n: roxmltree::Node, fonts: &HashMap<String, String>, scale: f32, palette: &[[u8; 3]], c: &Caption) -> Option<Kept> {
    let mut runs = vec![];
    let mut text = String::new();
    for s in n.children().filter(|s| s.has_tag_name("s")) {
        if runs.len() >= MAX_RUNS {
            return None;
        }
        let t = s.text().unwrap_or("").replace("\r\n", "\n").replace('\r', "\n");
        text += &t;
        let font = s.attribute("font").and_then(|id| fonts.get(id)).filter(|f| sane_name(f)).cloned();
        let face = s.attribute("face").filter(|v| v.trim().parse::<u8>().is_ok()).map(String::from);
        let size_units = s.attribute("size").and_then(|v| v.trim().parse::<f32>().ok()).map(|v| v * scale).filter(|v| v.is_finite() && *v > 0.);
        let size = size_units.and(s.attribute("size")).map(|v| v.trim().to_string());
        // Colour 0 is ChemDraw's black, read as the foreground ink like
        // the file's other colours (R11-4).
        let color = s.attribute("color").and_then(|v| v.parse::<usize>().ok()).and_then(|id| match id {
            0 => Some(crate::fidelity::INK_RGB),
            1 => Some([255, 255, 255]),
            _ => palette.get(id - 2).copied(),
        });
        runs.push(Run { font, face, size, size_units, color, text: t });
    }
    // Kept only when the runs are the text Bondpaper read (a Symbol run's
    // characters become one Unicode character each).
    (!runs.is_empty() && text.chars().count() == c.1.chars().count()).then(|| Kept { runs, sig: sig(c) })
}

/// True for a file Bondpaper wrote from its own drawing (as
/// `resave::read` decides): its runs are Bondpaper's and are not kept.
pub fn own_file(root: roxmltree::Node) -> bool {
    root.attribute("BondpaperRxnAutonumberStyle").is_some() && root.attribute("BondpaperSource").is_none()
}

/// A font name that can go into the font table.
pub fn sane_name(f: &str) -> bool {
    !f.trim().is_empty() && f.len() < 64 && !f.chars().any(char::is_control)
}

/// The kept runs of `c` while it is unchanged.
pub fn current(c: &Caption) -> Option<&Kept> {
    c.2.kept_runs.as_deref().filter(|k| k.sig == sig(c) && valid(k, c))
}

/// Kept runs that can be written for `c` (a .bond file can hold
/// anything): as many characters as the caption, none XML cannot hold.
fn valid(k: &Kept, c: &Caption) -> bool {
    let chars: usize = k.runs.iter().map(|r| r.text.chars().count()).sum();
    k.runs.len() <= MAX_RUNS
        && chars == c.1.chars().count()
        && k.runs.iter().all(|r| {
            !r.text.chars().any(|ch| ch.is_control() && !matches!(ch, '\n' | '\t'))
                && r.font.as_deref().is_none_or(sane_name)
                && r.face.as_deref().is_none_or(|f| f.trim().parse::<u8>().is_ok())
                && r.size.as_deref().is_none_or(|s| s.trim().parse::<f32>().is_ok_and(|v| v.is_finite() && v > 0.))
                && r.size_units.is_none_or(|v| v.is_finite() && v > 0.)
        })
}

/// The runs of `k` as ChemDraw wrote them, with this file's font ids and
/// colour indices (`palette` gains the colours it lacks).
pub fn xml(k: &Kept, caption_font: Option<&str>, style: DrawingStyle, palette: &mut Vec<[u8; 3]>) -> String {
    let mut out = String::new();
    for r in &k.runs {
        let font = match r.font.as_deref() {
            Some(name) => font_id(name),
            None => crate::fonts::cdxml_id(caption_font),
        };
        out += &format!(r#"<s font="{font}""#);
        // The size as written while the document's scale still gives it.
        if let (Some(raw), Some(units)) = (r.size.as_deref(), r.size_units) {
            let now = units * style.scale;
            let same = raw.parse::<f32>().is_ok_and(|v| (v - now).abs() <= 0.005 * v.abs().max(1.));
            if same {
                out += &format!(r#" size="{raw}""#)
            } else {
                out += &format!(r#" size="{now}""#)
            }
        }
        if let Some(f) = &r.face {
            out += &format!(r#" face="{}""#, f.trim())
        }
        if let Some(rgb) = r.color {
            // Black (the ink) is 0 and white 1, as ChemDraw writes them (R11-4).
            let index = if rgb == [255, 255, 255] { 1 } else { crate::fidelity::color_index(palette, rgb) };
            out += &format!(r#" color="{index}""#)
        }
        out += &format!(">{}</s>", crate::files::escape(&r.text))
    }
    out
}

thread_local! {
    /// Fonts named by runs written since the last [`fonts_used`] (by id).
    static USED: RefCell<BTreeMap<u32, String>> = const { RefCell::new(BTreeMap::new()) };
}

/// The CDXML font id of `name`, noted for the font table.
fn font_id(name: &str) -> u32 {
    let id = crate::fonts::cdxml_id(Some(name));
    if id != 3 {
        USED.with(|u| {
            u.borrow_mut().entry(id).or_insert_with(|| name.to_string());
        })
    }
    id
}

/// The CDXML font id of `name` (`None`: Arial), noted for the font table.
pub fn noted_id(name: Option<&str>) -> u32 {
    name.map_or(3, font_id)
}

/// The font id of the Symbol font, noted for the font table.
pub fn symbol_id() -> u32 {
    font_id("Symbol")
}

/// Forgets the fonts noted so far (start of a CDXML write).
pub fn reset() {
    USED.with(|u| u.borrow_mut().clear())
}

/// Adds to the `<fonttable>` of `xml` every font a written run named that
/// the table lacks, and forgets them.
pub fn fonts_used(xml: &mut String) {
    let used = USED.with(|u| std::mem::take(&mut *u.borrow_mut()));
    let Some(end) = xml.find("</fonttable>") else { return };
    let table = &xml[..end];
    let mut add = String::new();
    for (id, name) in used {
        // (A run's `font`, or a text object's CaptionFont/LabelFont, R11-0.)
        let named = xml[end..].contains(&format!(r#" font="{id}""#)) || xml[end..].contains(&format!(r#"Font="{id}""#));
        if table.contains(&format!(r#"<font id="{id}" "#)) || !named {
            continue;
        }
        let charset = if crate::chemtext::is_symbol(&name) { "Unknown" } else { "iso-8859-1" };
        add += &format!(r#"<font id="{id}" charset="{charset}" name="{}"/>"#, crate::files::escape(&name));
    }
    xml.insert_str(end, &add)
}

/// The Symbol-font code of `c` (Adobe Symbol encoding), when it has one:
/// the inverse of `chemtext::from_symbol`. ASCII characters the encoding
/// keeps (digits, brackets, "+") are their own code; codes the table does
/// not map are not used.
pub fn to_symbol(c: char) -> Option<char> {
    use crate::chemtext::from_symbol;
    if c.is_ascii() && from_symbol(c) == c || matches!(c, '°' | '±') {
        return Some(c);
    }
    (' '..='\u{ff}').find(|&l| l != c && from_symbol(l) == c)
}

/// Pieces of a caption's chunks to write: a chunk read from a Symbol run
/// is written in the Symbol font (as Symbol codes) for its Greek letters
/// and signs, and in the caption's font for the rest (text typed into it
/// later). Other chunks are written as they are.
pub fn symbol_split(chunks: &[(Face, &str)]) -> Vec<(Face, String)> {
    let mut out: Vec<(Face, String)> = vec![];
    for (face, text) in chunks {
        if !face.symbol {
            out.push((*face, text.to_string()));
            continue;
        }
        for c in text.chars() {
            // (Characters the Symbol font shares with others, such as digits,
            // spaces and brackets typed after a Greek letter, are written in
            // the caption's font.)
            let (f, ch) = match to_symbol(c).filter(|&code| code != c) {
                Some(code) => (*face, code),
                None => (Face { symbol: false, ..*face }, c),
            };
            match out.last_mut() {
                Some(last) if last.0 == f => last.1.push(ch),
                _ => out.push((f, ch.to_string())),
            }
        }
    }
    out
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::chemtext::from_symbol;

    #[test]
    fn every_symbol_code_comes_back() {
        for l in ' '..='\u{ff}' {
            let c = from_symbol(l);
            if c == l && !l.is_ascii() && !matches!(l, '°' | '±') {
                // A code the table does not map.
                continue;
            }
            let back = to_symbol(c).unwrap_or_else(|| panic!("{l:?} → {c:?}"));
            assert_eq!(from_symbol(back), c, "{l:?}");
        }
        assert_eq!(to_symbol('Δ'), Some('D'));
        assert_eq!(to_symbol('β'), Some('b'));
        assert_eq!(to_symbol('−'), Some('-'));
        assert_eq!(to_symbol('('), Some('('));
        assert_eq!(to_symbol('a'), None);
        assert_eq!(to_symbol('é'), None);
    }

    #[test]
    fn symbol_chunks_split_into_symbol_codes_and_typed_text() {
        let sym = Face { symbol: true, flags: 1, ..Default::default() };
        let plain = Face::default();
        let out = symbol_split(&[(plain, "DMSO, "), (sym, "Δx−"), (sym, "(2)")]);
        let typed = Face { symbol: false, ..sym };
        assert_eq!(
            out,
            vec![(plain, "DMSO, ".to_string()), (sym, "D".to_string()), (typed, "x".to_string()), (sym, "-".to_string()), (typed, "(2)".to_string())]
        );
    }
}
