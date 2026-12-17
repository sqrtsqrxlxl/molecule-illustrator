//! Font references kept from a ChemDraw document (R11-0).
//!
//! ChemDraw names fonts by their id in the file's `<fonttable>`. Text kept
//! as written (a caption's own `CaptionFont`/`LabelFont`, the runs inside
//! an expanded label's structure, object tags) is stored with each font id
//! replaced by `@font:<name>` ([`portable_text`], [`portable_id`]). When a
//! file is written, [`resolve`] gives every such name its id in that file
//! (`kept_runs` notes it, and `kept_runs::fonts_used` adds it to the font
//! table). Before R11-0 these ids were written as Arial (3) or dropped, so
//! a Times New Roman caption or residue label lost its font.
use std::collections::HashMap;

/// Prefix of a font kept by name.
pub const FONT: &str = "@font:";

/// Attributes that hold a font id.
pub const FONT_ATTRS: &[&str] = &["font", "CaptionFont", "LabelFont"];

/// The font table of a CDXML document (`<fonttable>` under the root),
/// by id: cheap enough to look up per kept object.
pub fn table(doc: &roxmltree::Document) -> HashMap<String, String> {
    doc.root_element()
        .children()
        .filter(|n| n.has_tag_name("fonttable"))
        .flat_map(|t| t.children())
        .filter(|n| n.has_tag_name("font"))
        .filter_map(|n| Some((n.attribute("id")?.to_string(), n.attribute("name")?.to_string())))
        .collect()
}

/// A font name that can be kept: one the font table can hold, and that
/// needs no escaping inside an attribute value.
pub fn keepable(name: &str) -> bool {
    crate::kept_runs::sane_name(name) && !name.chars().any(|c| matches!(c, '&' | '<' | '>' | '"' | '\''))
}

/// Font id `id` of a file whose table is `fonts`, as a kept name (`None`
/// for an id the table lacks or a name that cannot be kept).
pub fn portable_id(id: &str, fonts: &HashMap<String, String>) -> Option<String> {
    fonts.get(id.trim()).filter(|n| keepable(n)).map(|n| format!("{FONT}{n}"))
}

/// XML text `xml` (elements of a file with font table `fonts`) with the
/// font ids of [`FONT_ATTRS`] replaced by kept names; ids the table lacks
/// stay as they are.
pub fn portable_text(xml: &str, fonts: &HashMap<String, String>) -> String {
    if fonts.is_empty() {
        return xml.to_string();
    }
    let mut out = String::with_capacity(xml.len());
    let mut rest = xml;
    loop {
        let next = FONT_ATTRS.iter().filter_map(|k| rest.find(&format!(" {k}=\"")).map(|i| (i, k.len() + 3))).min();
        let Some((at, len)) = next else { break };
        let Some(end) = rest[at + len..].find('"') else { break };
        out += &rest[..at + len];
        let v = &rest[at + len..at + len + end];
        // (Only an attribute: text that reads like one stays as it is.)
        match portable_id(v, fonts).filter(|_| crate::fidelity::in_tag(xml, xml.len() - rest.len() + at)) {
            Some(p) => out += &p,
            None => out += v,
        }
        rest = &rest[at + len + end..];
    }
    out + rest
}

/// Gives every kept font name in `xml` (an attribute value `"@font:…"`)
/// its id in the file being written, noting it for the font table.
pub fn resolve(xml: String) -> String {
    let pat = format!("=\"{FONT}");
    if !xml.contains(&pat) {
        return xml;
    }
    let mut out = String::with_capacity(xml.len());
    let mut rest = &xml[..];
    while let Some(at) = rest.find(&pat) {
        let start = at + pat.len();
        let Some(end) = rest[start..].find('"') else { break };
        let name = &rest[start..start + end];
        out += &rest[..at + 2];
        // (Only in a font attribute: ` font=`, `CaptionFont=`, `LabelFont=`.)
        let attr = FONT_ATTRS.iter().find(|k| rest[..at].ends_with(&format!(" {k}")));
        if attr.is_some_and(|k| crate::fidelity::in_tag(&xml, xml.len() - rest.len() + at - k.len() - 1)) {
            out += &crate::kept_runs::noted_id(Some(name).filter(|n| keepable(n))).to_string();
        } else {
            out += &rest[at + 2..start + end];
        }
        rest = &rest[start + end..];
    }
    out += rest;
    out
}

/// A kept font attribute value as it may be written: a kept name, or (an
/// id of the original file, meaningless here) `None`.
pub fn writable(v: &str) -> bool {
    v.strip_prefix(FONT).is_some_and(keepable)
}

#[cfg(test)]
mod tests {
    use super::*;

    fn table() -> HashMap<String, String> {
        HashMap::from([("3".to_string(), "Arial".to_string()), ("4".to_string(), "Times New Roman".to_string()), ("9".to_string(), "Bad\"Name".to_string())])
    }

    #[test]
    fn font_ids_become_names_and_back() {
        let x = r#"<t CaptionFont="4" LabelFont="3"><s font="4" size="10">A</s><s font="9">B</s><s font="77">C</s></t>"#;
        let p = portable_text(x, &table());
        assert_eq!(p, r#"<t CaptionFont="@font:Times New Roman" LabelFont="@font:Arial"><s font="@font:Times New Roman" size="10">A</s><s font="9">B</s><s font="77">C</s></t>"#);
        assert!(writable("@font:Times New Roman") && !writable("4") && !writable("@font:"));
        crate::kept_runs::reset();
        let mut out = resolve(format!("<CDXML><fonttable><font id=\"3\" charset=\"iso-8859-1\" name=\"Arial\"/></fonttable><page>{p}</page></CDXML>"));
        let times = crate::fonts::cdxml_id(Some("Times New Roman"));
        assert!(out.contains(&format!(r#"<t CaptionFont="{times}" LabelFont="3"><s font="{times}""#)), "{out}");
        crate::kept_runs::fonts_used(&mut out);
        assert!(out.contains(&format!(r#"<font id="{times}" charset="iso-8859-1" name="Times New Roman"/>"#)), "{out}");
    }

    #[test]
    fn a_font_named_only_by_caption_font_is_in_the_table() {
        crate::kept_runs::reset();
        let mut out = resolve(r#"<CDXML><fonttable></fonttable><page><t CaptionFont="@font:Courier New"><s font="3">x</s></t></page></CDXML>"#.into());
        crate::kept_runs::fonts_used(&mut out);
        let id = crate::fonts::cdxml_id(Some("Courier New"));
        assert!(out.contains(&format!(r#"<font id="{id}" charset="iso-8859-1" name="Courier New"/>"#)), "{out}");
    }

    #[test]
    fn text_without_kept_fonts_is_unchanged() {
        let x = r#"<t p="1 2" Name="@font:z"><s font="3">@font:x "@font:y" a="@font:w"</s></t>"#;
        assert_eq!(resolve(x.into()), x);
        assert_eq!(portable_text(x, &HashMap::new()), x);
    }
}
