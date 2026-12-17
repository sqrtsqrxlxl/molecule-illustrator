//! R10 verification: what an independent diff of the resaved ChemDraw
//! Samples still found after round 10.
//!
//! - Chemical symbols keep ChemDraw's `<represent>` links: a lone pair names
//!   its atom (`attribute="Radical"`), a free charge names nothing, and a
//!   symbol linked to a caption stays linked to that caption.
//! - A label node keeps its own label text next to its expanded structure
//!   (a peptide terminus "H" whose expansion is a hydrogen atom).
//!
//! The fixtures are written by hand in ChemDraw's CDXML vocabulary.
use crate::tests_r10_2::compare;
use crate::tests_r9_r::{parse, resaves};

/// A symbol type and its links (attribute, object tag, place or text).
type Links = (String, Vec<(String, String, String)>);

/// Represent links of every symbol: (SymbolType, [(attribute, tag of the
/// object, its position or text)]).
fn links(x: &str) -> Vec<Links> {
    let doc = parse(x);
    let mut v: Vec<_> = doc
        .descendants()
        .filter(|g| g.has_tag_name("graphic") && g.attribute("GraphicType") == Some("Symbol"))
        .map(|g| {
            let reps = g
                .children()
                .filter(|r| r.has_tag_name("represent"))
                .map(|r| {
                    let o = r.attribute("object").and_then(|id| doc.descendants().find(|n| n.attribute("id") == Some(id) && !n.has_tag_name("font") && !n.has_tag_name("color")));
                    let what = o.map_or(String::new(), |o| if o.has_tag_name("t") { o.descendants().filter(|t| t.is_text()).filter_map(|t| t.text()).collect() } else { o.attribute("p").unwrap_or("").split_whitespace().map(|v| format!("{:.1}", v.parse::<f64>().unwrap_or(0.))).collect::<Vec<_>>().join(" ") });
                    (r.attribute("attribute").unwrap_or("").to_string(), o.map_or("-".into(), |o| o.tag_name().name().to_string()), what)
                })
                .collect();
            (g.attribute("SymbolType").unwrap_or("").to_string(), reps)
        })
        .collect();
    v.sort();
    v
}

/// A carbanion with a lone pair on it (linked as a radical, the way ChemDraw
/// writes lone pairs), a charge symbol ChemDraw linked to nothing, and an
/// electron linked to a caption.
const SYMBOL_DOC: &str = r#"<CDXML BondLength="14.4"><page id="1" BoundingBox="0 0 540 720"
><fragment id="2" Z="1"><n id="3" p="100 100" Z="2" Charge="-1"/><n id="4" p="112.47 107.2" Z="3"/><b id="5" Z="4" B="3" E="4"/></fragment
><t id="6" p="125 112" Z="5"><s font="3" size="10" face="96">O</s></t
><graphic id="7" Z="6" BoundingBox="98.5 92 101.5 92" GraphicType="Symbol" SymbolType="LonePair"><represent attribute="Radical" object="3"/></graphic
><graphic id="8" Z="7" BoundingBox="112.47 98 108.47 98" GraphicType="Symbol" SymbolType="CircleMinus"/><graphic id="9" Z="8" BoundingBox="130 104 130 104" GraphicType="Symbol" SymbolType="Electron"><represent attribute="Radical" object="6"/></graphic
></page></CDXML>"#;

#[test]
fn symbols_keep_chemdraws_represent_links() {
    let want = links(SYMBOL_DOC);
    assert_eq!(want.len(), 3);
    let (out, back) = resaves(SYMBOL_DOC).unwrap();
    for x in [&out, &back] {
        assert_eq!(links(x), want, "{x}");
        assert_eq!(compare(SYMBOL_DOC, x), Vec::<String>::new(), "{x}");
    }
    // A symbol moved with its atom is Bondpaper's own again: the lone pair
    // links its atom the way Bondpaper writes it (no link).
    let mut d = crate::model::Doc::parse(SYMBOL_DOC, "cdxml").unwrap();
    let a = d.atoms.iter().position(|a| a.q == -1).unwrap();
    d.atoms[a].p += emath::vec2(20., 0.);
    let moved = d.cdxml();
    let doc = parse(&moved);
    let lp = doc.descendants().find(|g| g.attribute("SymbolType") == Some("LonePair")).expect(&moved);
    assert!(lp.children().all(|r| !r.has_tag_name("represent")), "{moved}");
}

/// A peptide's N terminus: a fragment node labelled "H" (smaller) whose
/// expanded structure is a hydrogen atom with its own "H".
const TERMINUS_DOC: &str = r#"<CDXML BondLength="14.4"><page id="1" BoundingBox="0 0 540 720"
><fragment id="2" Z="1" SequenceType="Peptide3"><n id="3" p="100 100" Z="2" LabelSize="7" LabelFace="65535" NodeType="Fragment" ExternalConnectionType="Terminus"
><fragment id="4"><n id="5" p="100 100" Element="1" NumHydrogens="0"><t p="96.72 103.52" LabelJustification="Left"><s font="3" size="9" face="96">H</s></t></n
><n id="6" p="114.4 100" NodeType="ExternalConnectionPoint"/><b id="7" B="6" E="5"/></fragment
><t p="97.72 102.45" LabelSize="6.3" LabelFace="65535" LabelJustification="Left"><s font="3" size="6.3" face="96">H</s></t></n
><n id="8" p="114.4 100" Z="3"/><b id="9" Z="4" B="3" E="8"/></fragment></page></CDXML>"#;

#[test]
fn a_terminus_labelled_h_keeps_its_label() {
    let (out, back) = resaves(TERMINUS_DOC).unwrap();
    for x in [&out, &back] {
        let doc = parse(x);
        let n = doc.descendants().find(|n| n.has_tag_name("n") && n.attribute("NodeType") == Some("Fragment")).expect(x);
        let own: String = n.children().filter(|c| c.has_tag_name("t")).flat_map(|t| t.descendants().filter(|s| s.is_text()).filter_map(|s| s.text())).collect();
        assert_eq!(own, "H", "{x}");
        assert_eq!(doc.descendants().filter(|t| t.has_tag_name("t")).count(), 2, "{x}");
        assert_eq!(compare(TERMINUS_DOC, x), Vec::<String>::new(), "{x}");
    }
}

/// Kept symbol links and label texts of a `.bond` file set to hostile
/// values still give a sound file without private markers.
#[test]
fn hostile_kept_symbol_links_and_labels_are_harmless() {
    const HOSTILE: &[&str] = &["", "=", "Radical", "Radical=", "=5", "Radical=99999999999999999999", "a b=c Charge=1 Radical=0", "<", "\"/><x y=\"", "<t", "<t/></n><n>", "<t p=\"nan inf\"><s>H</s></t>", "<fragment/>"];
    for base in [SYMBOL_DOC, TERMINUS_DOC] {
        let json: serde_json::Value = serde_json::to_value(crate::model::Doc::parse(base, "cdxml").unwrap()).unwrap();
        let mut spots = vec![];
        for (h, set) in json["source"]["sets"].as_object().unwrap() {
            for (i, e) in set.as_array().into_iter().flatten().enumerate() {
                if matches!(e[0].as_str(), Some("@rep" | "@label")) {
                    spots.push((h.clone(), i))
                }
            }
        }
        assert!(!spots.is_empty(), "{base}");
        for (h, i) in &spots {
            for bad in HOSTILE {
                let mut v = json.clone();
                v["source"]["sets"][h.as_str()][*i][1] = serde_json::Value::String((*bad).into());
                let Ok(d) = crate::model::Doc::parse(&v.to_string(), "bond") else { continue };
                let xml = d.cdxml();
                let back = crate::model::Doc::parse(&xml, "cdxml").unwrap_or_else(|e| panic!("{bad:?}: {e}\n{xml}"));
                back.validate().unwrap_or_else(|e| panic!("{bad:?}: {e}"));
                for m in ["BondpaperKeep", "BondpaperLayer", "BondpaperZ", "BondpaperGeo", "BondpaperSig"] {
                    assert!(!xml.contains(m), "{bad:?}: {m}");
                }
                let _ = d.to_cdx();
            }
        }
    }
}

/// Each caption's line height as ChemDraw applies it: its own `LineHeight`,
/// else the document's `CaptionLineHeight`, listed by caption text.
fn caption_heights(x: &str) -> Vec<(String, String)> {
    let doc = parse(x);
    let root = doc.root_element().attribute("CaptionLineHeight").unwrap_or("auto");
    let mut v: Vec<_> = doc
        .descendants()
        .filter(|t| t.has_tag_name("t") && t.parent().is_some_and(|p| p.has_tag_name("page")))
        .map(|t| {
            let text: String = t.descendants().filter(|s| s.is_text()).filter_map(|s| s.text()).collect();
            let h = t.attribute("LineHeight").unwrap_or(root);
            let h = h.parse::<f64>().map_or(h.to_string(), |v| format!("{v:.1}"));
            (text, h)
        })
        .collect();
    v.sort();
    v
}

/// A document whose default caption line height is fixed, with one caption
/// set to automatic spacing and one that takes the default.
const LINE_HEIGHT_DOC: &str = r#"<CDXML BondLength="14.4" CaptionLineHeight="11.5"><page id="1" BoundingBox="0 0 540 720"
><t id="2" p="100 100" Z="1" LineHeight="auto" LineStarts="2 4 5"><s font="3" size="14">a
b
c</s></t
><t id="3" p="200 100" Z="2" LineStarts="2 3"><s font="3" size="12">d
e</s></t
></page></CDXML>"#;

#[test]
fn captions_keep_automatic_and_document_line_heights() {
    let want = caption_heights(LINE_HEIGHT_DOC);
    assert_eq!(want, vec![("a\nb\nc".to_string(), "auto".to_string()), ("d\ne".to_string(), "11.5".to_string())]);
    let (out, back) = resaves(LINE_HEIGHT_DOC).unwrap();
    for x in [&out, &back] {
        assert_eq!(caption_heights(x), want, "{x}");
    }
}
