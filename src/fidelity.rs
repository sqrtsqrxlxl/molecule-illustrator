//! R11-4: resave fidelity fixes found by the attribute-level differ
//! (`tests_r11_a4`).
//!
//! - Bondpaper's foreground ink is ChemDraw's black: an object, fill or
//!   text run in the ink colour is written as colour 0 (black), not as a
//!   dark blue entry of the colour table ([`color_index`]); colour 1 reads
//!   as white ([`table_color`]).
//! - Elements kept as ChemDraw wrote them (the curves inside a bioshape,
//!   curves without points) are stored with their colours as RGB
//!   ([`portable`]) and get this file's colour indices at the end of
//!   writing ([`resolve_colours`]).
//! - An unchanged node label keeps its layout attributes
//!   ([`label_t_read`], [`label_t_merge`]).
use crate::render::INK;

/// Prefix of a colour value that still has to be given an index.
const RGB: &str = "@rgb:";

/// Whether attribute `name` holds a colour-table index.
fn colour_attr(name: &str) -> bool {
    matches!(name, "color" | "bgcolor" | "highlightColor")
}

/// Whether byte `pos` of XML text `s` is inside a start tag, outside any
/// attribute value (review R11: text that merely reads like an attribute
/// is not one).
pub fn in_tag(s: &str, pos: usize) -> bool {
    let Some(lt) = s[..pos].rfind('<') else { return false };
    let mut quote = None;
    for c in s[lt..pos].chars() {
        match (quote, c) {
            (None, '"' | '\'') => quote = Some(c),
            (Some(q), c) if c == q => quote = None,
            (None, '>') => return false,
            _ => {}
        }
    }
    quote.is_none()
}

/// The next `@rgb:` placeholder of `s` at or after `from` that is the value
/// of a colour attribute (not text a user typed).
fn next_rgb(s: &str, from: usize) -> Option<usize> {
    let mut i = from;
    while let Some(k) = s[i..].find(RGB) {
        let at = i + k;
        let start = s[..at].strip_suffix('"').and_then(|p| p.strip_suffix('=')).map(|p| p.len());
        let named = start.is_some_and(|e| ["color", "bgcolor", "highlightColor"].iter().any(|n| s[..e].ends_with(&format!(" {n}")) && in_tag(s, e - n.len() - 1)));
        if named {
            return Some(at);
        }
        i = at + RGB.len();
    }
    None
}

/// Element `n` and its element children as XML text, without `id`
/// attributes, with every colour index replaced by its RGB value (black
/// and white stay 0 and 1).
pub fn portable(n: roxmltree::Node, palette: &[[u8; 3]]) -> String {
    let mut s = format!("<{}", n.tag_name().name());
    for a in n.attributes().filter(|a| a.name() != "id") {
        let v = if colour_attr(a.name()) { portable_colour(a.value(), palette) } else { a.value().to_string() };
        s += &format!(r#" {}="{}""#, a.name(), crate::files::escape(&v));
    }
    let kids: String = n.children().filter(|c| c.is_element()).map(|c| portable(c, palette)).collect();
    if kids.is_empty() {
        s + "/>"
    } else {
        format!("{s}>{kids}</{}>", n.tag_name().name())
    }
}

/// Colour index `v` of a file with colour table `palette` in a form that
/// [`resolve_colours`] turns into an index of the file being written.
pub fn portable_colour(v: &str, palette: &[[u8; 3]]) -> String {
    match v.trim() {
        "1" => "1".into(),
        v => match table_color(v, palette) {
            Some(c) => rgb_value(c),
            None => "0".into(),
        },
    }
}

/// A colour attribute value that [`resolve_colours`] turns into an index
/// of the file being written.
pub fn rgb_value(c: [u8; 3]) -> String {
    if c == [255, 255, 255] {
        return "1".into();
    }
    format!("{RGB}{:02x}{:02x}{:02x}", c[0], c[1], c[2])
}

/// XML text `xml` (elements of a file with colour table `palette`) with
/// its colour indices in the form of [`portable_colour`].
pub fn portable_text(xml: &str, palette: &[[u8; 3]]) -> String {
    let mut out = String::with_capacity(xml.len());
    let mut rest = xml;
    loop {
        let next = ["color", "bgcolor", "highlightColor"].iter().filter_map(|k| rest.find(&format!(" {k}=\"")).map(|i| (i, k.len() + 3))).min();
        let Some((at, len)) = next else { break };
        let Some(end) = rest[at + len..].find('"') else { break };
        out += &rest[..at + len];
        // (Only an attribute: text that reads like one stays as it is.)
        let v = &rest[at + len..at + len + end];
        if in_tag(xml, xml.len() - rest.len() + at) {
            out += &portable_colour(v, palette);
        } else {
            out += v;
        }
        rest = &rest[at + len + end..];
    }
    out + rest
}

/// Whether colour attribute value `v` of kept text can be written:
/// black, white, or a colour still to be indexed.
pub fn writable_colour(v: &str) -> bool {
    matches!(v, "0" | "1") || v.starts_with(RGB)
}

/// Gives every `@rgb:` colour in `xml` its index in the document's colour
/// table, adding the colours the table lacks (the table and the root's
/// start tag come before any drawn object).
pub fn resolve_colours(xml: String) -> String {
    let Some(first_use) = next_rgb(&xml, 0) else { return xml };
    let opts = roxmltree::ParsingOptions { allow_dtd: true, nodes_limit: 4_000_000 };
    let (mut palette, table, root_start) = {
        let Ok(doc) = roxmltree::Document::parse_with_options(&xml, opts) else { return black(xml) };
        let root = doc.root_element();
        let table = root.children().find(|n| n.has_tag_name("colortable")).map(|t| (t.range(), xml[..t.range().end].ends_with("</colortable>")));
        let first = root.first_child().map_or(root.range().end, |c| c.range().start);
        (crate::captions::palette(root), table, first)
    };
    if table.as_ref().is_some_and(|t| t.0.end > first_use) || root_start > first_use {
        return black(xml);
    }
    let known = palette.len();
    let mut out = String::with_capacity(xml.len());
    let mut done = 0;
    while let Some(at) = next_rgb(&xml, done) {
        let hex: String = xml[at + RGB.len()..].chars().take_while(|c| c.is_ascii_hexdigit()).take(6).collect();
        let rgb = if hex.len() == 6 { [0, 2, 4].map(|i| u8::from_str_radix(&hex[i..i + 2], 16).unwrap_or(0)) } else { [0, 0, 0] };
        out += &xml[done..at];
        out += &color_index(&mut palette, rgb).to_string();
        done = at + RGB.len() + hex.len();
    }
    out += &xml[done..];
    if palette.len() > known {
        // (Everything before the first use is unchanged in `out`.)
        let added: String = palette[known..].iter().map(|c| format!(r#"<color r="{}" g="{}" b="{}"/>"#, c[0] as f32 / 255., c[1] as f32 / 255., c[2] as f32 / 255.)).collect();
        match table {
            Some((r, true)) => out.insert_str(r.end - "</colortable>".len(), &added),
            Some((r, false)) => out.replace_range(r, &format!("<colortable>{added}</colortable>")),
            None => out.insert_str(root_start, &format!("<colortable>{added}</colortable>")),
        }
    }
    out
}

/// The kept curves that draw nothing (`resave::Source::curves`) as
/// elements with new ids, each with the group it goes in.
pub fn kept_curves(d: &crate::model::Doc, next: &mut usize) -> Vec<(String, Option<usize>)> {
    let Some(s) = &d.source else { return vec![] };
    let mut out = vec![];
    for (xml, group, keep) in &s.curves {
        // (A sound element: from a .bond file it could be anything.)
        let sound = roxmltree::Document::parse(xml).is_ok_and(|x| x.root_element().has_tag_name("curve") && x.root_element().attribute("id").is_none() && !x.root_element().has_children());
        if !sound || xml.len() > 1 << 16 {
            continue;
        }
        let home = (*group != 0).then(|| d.groups.iter().position(|g| g.keep == *group)).flatten();
        out.push((xml.replacen("<curve", &format!(r#"<curve id="{next}"{}"#, crate::resave::keep_marker(d, *keep)), 1), home));
        *next += 1;
    }
    out
}

/// `xml` with every colour still to be indexed made black (a file that
/// cannot be parsed).
fn black(xml: String) -> String {
    let mut out = String::with_capacity(xml.len());
    let mut done = 0;
    while let Some(at) = next_rgb(&xml, done) {
        let n = xml[at + RGB.len()..].chars().take_while(|c| c.is_ascii_hexdigit()).take(6).count();
        out += &xml[done..at];
        out += "0";
        done = at + RGB.len() + n;
    }
    out + &xml[done..]
}

/// A curve that draws nothing: no points, all in one place, or one anchor
/// with its two handles. ChemDraw keeps such curves; Bondpaper's reader
/// does not make figures of them.
pub fn degenerate_curve(n: roxmltree::Node) -> bool {
    if !n.has_tag_name("curve") {
        return false;
    }
    let v: Vec<f64> = n.attribute("CurvePoints").unwrap_or("").split_whitespace().filter_map(|x| x.parse().ok()).collect();
    v.len() < 4 || v.len() == 6 || v.chunks_exact(2).all(|c| (c[0] - v[0]).abs() < 1e-6 && (c[1] - v[1]).abs() < 1e-6)
}

/// Layout attributes of a node label's `<t>` that Bondpaper writes from
/// its own model and keeps as ChemDraw wrote them while the label is
/// unchanged (`labeltext::Written::attrs`).
const LABEL_LAYOUT: &[&str] = &["Justification", "LabelJustification", "CaptionJustification", "LabelAlignment", "LineStarts", "LineHeight"];

/// Text style attributes of a node label's `<t>` that ChemDraw may set
/// apart from its node (a terminus "OH" whose text is 6.3 pt in a 7 pt
/// node): kept while the label is unchanged, as its kept runs are, and
/// otherwise left to the node (verify-11).
const LABEL_STYLE: &[&str] = &["LabelSize", "LabelFace"];

/// The label layout attributes of ChemDraw's label `<t>` element `t`, and
/// its own text style (`LABEL_STYLE`, numbers only).
pub fn label_t_read(t: roxmltree::Node) -> Vec<(String, String)> {
    let v: Vec<(String, String)> = LABEL_LAYOUT
        .iter()
        .filter_map(|k| {
            let v = t.attribute(*k)?;
            (v.len() <= 256 && !v.chars().any(char::is_control)).then(|| (k.to_string(), v.to_string()))
        })
        .chain(LABEL_STYLE.iter().filter_map(|k| {
            let v = t.attribute(*k)?.trim();
            (v.len() <= 16 && v.parse::<f64>().is_ok_and(f64::is_finite)).then(|| (k.to_string(), v.to_string()))
        }))
        .collect();
    // (An empty list means "none kept": mark a label without any.)
    if v.is_empty() {
        vec![("-".into(), String::new())]
    } else {
        v
    }
}

/// `generated` (a label `<t>`'s attributes as ` name="value"` pairs) with
/// its layout attributes replaced by the `kept` ones; unchanged when none
/// were kept. A kept text style attribute replaces the generated one; a
/// generated one is kept when ChemDraw's `<t>` had none.
pub fn label_t_merge(generated: &str, kept: &[(String, String)]) -> String {
    if kept.is_empty() {
        return generated.to_string();
    }
    let mut out = String::new();
    let mut rest = generated;
    while let Some(eq) = rest.find("=\"") {
        let name = rest[..eq].trim();
        let Some(end) = rest[eq + 2..].find('"') else { break };
        let value = &rest[eq + 2..eq + 2 + end];
        if !LABEL_LAYOUT.contains(&name) && !kept.iter().any(|(k, _)| k == name && LABEL_STYLE.contains(&name)) {
            out += &format!(r#" {name}="{value}""#)
        }
        rest = &rest[eq + 3 + end..];
    }
    for (k, v) in kept.iter().filter(|(k, _)| LABEL_LAYOUT.contains(&k.as_str()) || LABEL_STYLE.contains(&k.as_str())) {
        out += &format!(r#" {k}="{}""#, crate::files::escape(v))
    }
    out
}

/// The foreground ink as an RGB triple.
pub const INK_RGB: [u8; 3] = [INK.r(), INK.g(), INK.b()];

/// The colour a CDXML colour index names: `None` for 0 (black, the
/// foreground ink), white for 1, else the table entry (which starts at 2).
pub fn table_color(v: &str, palette: &[[u8; 3]]) -> Option<[u8; 3]> {
    match v.trim().parse::<usize>().ok()? {
        0 => None,
        1 => Some([255, 255, 255]),
        i => palette.get(i - 2).copied(),
    }
}

/// The colour-table index of `rgb` in the table being written (indices 0
/// and 1 are black and white, the table starts at 2), adding it when
/// needed. The foreground ink is black (0): ChemDraw's black reads as
/// foreground, so the round trip is the identity.
pub fn color_index(palette: &mut Vec<[u8; 3]>, rgb: [u8; 3]) -> usize {
    if rgb == INK_RGB {
        return 0;
    }
    palette.iter().position(|&c| c == rgb).unwrap_or_else(|| {
        palette.push(rgb);
        palette.len() - 1
    }) + 2
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn colour_indices_0_and_1_are_black_and_white() {
        let p = [[255, 0, 0]];
        assert_eq!(table_color("0", &p), None);
        assert_eq!(table_color("1", &p), Some([255, 255, 255]));
        assert_eq!(table_color(" 2", &p), Some([255, 0, 0]));
        assert_eq!(table_color("3", &p), None);
        assert_eq!(table_color("x", &p), None);
    }

    #[test]
    fn kept_elements_get_this_files_colour_indices() {
        let src = r#"<CDXML><colortable><color r="1" g="0" b="0"/><color r="0" g="0" b="1"/></colortable><page><bioshape id="5" color="3"><curve id="6" color="2" ArrowheadType="Solid"/><curve color="0"/></bioshape></page></CDXML>"#;
        let doc = roxmltree::Document::parse(src).unwrap();
        let shape = doc.descendants().find(|n| n.has_tag_name("bioshape")).unwrap();
        let kept = portable(shape, &crate::captions::palette(doc.root_element()));
        assert_eq!(kept, r#"<bioshape color="@rgb:0000ff"><curve color="@rgb:ff0000" ArrowheadType="Solid"/><curve color="0"/></bioshape>"#);
        // Written into a file whose table has blue but not red.
        let out = format!(r#"<CDXML><colortable><color r="0" g="0" b="1"/></colortable><page>{kept}</page></CDXML>"#);
        let out = resolve_colours(out);
        assert_eq!(
            out,
            r#"<CDXML><colortable><color r="0" g="0" b="1"/><color r="1" g="0" b="0"/></colortable><page><bioshape color="2"><curve color="3" ArrowheadType="Solid"/><curve color="0"/></bioshape></page></CDXML>"#
        );
        // Without a table, one is made.
        let out = resolve_colours(r#"<CDXML><page><curve color="@rgb:ff0000"/></page></CDXML>"#.into());
        assert_eq!(out, r#"<CDXML><colortable><color r="1" g="0" b="0"/></colortable><page><curve color="2"/></page></CDXML>"#);
        // A file that cannot be read: black.
        assert_eq!(resolve_colours(r#"<CDXML><curve color="@rgb:ff0000"></CDXML>"#.into()), r#"<CDXML><curve color="0"></CDXML>"#);
    }

    #[test]
    fn kept_text_colours_are_portable() {
        let p = [[1, 2, 3], [255, 0, 0]];
        let x = r#"<t color="3" bgcolor="1"><s font="3" color="2" size="10">A</s><s color="0">B</s></t>"#;
        assert_eq!(portable_text(x, &p), r#"<t color="@rgb:ff0000" bgcolor="1"><s font="3" color="@rgb:010203" size="10">A</s><s color="0">B</s></t>"#);
        assert!(writable_colour("@rgb:ff0000") && writable_colour("0") && writable_colour("1"));
        // (Raw indices from older files are not.)
        assert!(!writable_colour("5"));
    }

    #[test]
    fn degenerate_curves() {
        let c = |p: &str| {
            let x = format!(r#"<curve CurvePoints="{p}"/>"#);
            degenerate_curve(roxmltree::Document::parse(&x).unwrap().root_element())
        };
        assert!(c(""));
        assert!(c("1 2"));
        assert!(c("1 2 3 4 5 6"));
        assert!(c("1 2 1 2 1 2 1 2 1 2"));
        assert!(!c("1 2 3 4"));
        assert!(!c("1 2 3 4 5 6 7 8 9 10 11 12"));
    }

    #[test]
    fn an_unchanged_label_keeps_chemdraws_layout() {
        let doc = roxmltree::Document::parse(r#"<t p="1 2" LabelJustification="Left" LabelAlignment="Right" LineStarts="3 4"/>"#).unwrap();
        let kept = label_t_read(doc.root_element());
        let merged = label_t_merge(r#" Justification="Left" LabelJustification="Right" LabelAlignment="Right" WordWrapWidth="20""#, &kept);
        assert_eq!(merged, r#" WordWrapWidth="20" LabelJustification="Left" LabelAlignment="Right" LineStarts="3 4""#);
        // A ChemDraw label without any: Bondpaper's are dropped too.
        let doc = roxmltree::Document::parse(r#"<t p="1 2"/>"#).unwrap();
        assert_eq!(label_t_merge(r#" Justification="Left""#, &label_t_read(doc.root_element())), "");
        // Older files kept none: Bondpaper's own.
        assert_eq!(label_t_merge(r#" Justification="Left""#, &[]), r#" Justification="Left""#);
    }

    #[test]
    fn ink_is_black_and_other_colours_index_the_table() {
        let mut p = vec![];
        assert_eq!(color_index(&mut p, [24, 36, 54]), 0);
        assert!(p.is_empty());
        assert_eq!(color_index(&mut p, [255, 0, 0]), 2);
        assert_eq!(color_index(&mut p, [0, 0, 255]), 3);
        assert_eq!(color_index(&mut p, [255, 0, 0]), 2);
    }
}
