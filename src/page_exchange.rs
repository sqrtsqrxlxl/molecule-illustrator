//! ChemDraw page attributes ⇄ Bondpaper's page setup (R9-X).
//!
//! | CDXML on `<page>` | CDX | `PrintSetup` |
//! |---|---|---|
//! | `DrawingSpace="poster"` | 0x0811 | `poster` |
//! | `PageOverlap` (points) | 0x0814 | `overlap` |
//! | `Width`, `Height` (poster size) | 0x0812, 0x0813 | written from the layout |
//! | `PrintTrimMarks` (present = on) | 0x0819 | `marks` |
//! | `HeaderPosition`, `FooterPosition` | 0x0816, 0x0818 | `header_pos`, `footer_pos` |
//! | `PageDefinition` | private | `page_def` (+ private `BondpaperUserDef`) |
//!
//! ChemDraw writes `HeaderPosition`, `FooterPosition` and (when on)
//! `PrintTrimMarks` on every page; a page that has a header position but no
//! trim marks has them off. Files from older Bondpaper versions have none of
//! these and keep the defaults.
//!
//! A document read from ChemDraw keeps its page attributes as written
//! (`resave::place`); [`merge`] replaces only those whose setting was
//! changed in Bondpaper.
use crate::{model::Doc, pagedef::PageDef, print::PrintSetup};
use eframe::egui;

/// ChemDraw's header and footer distance from the page edge (0.5 in).
pub const EDGE: f32 = 36.;
/// Largest header or footer distance accepted (points).
pub const MAX_EDGE: f32 = 300.;

/// ChemDraw `PageDefinition` names.
const DEF_NAMES: [(&str, PageDef); 10] = [
    ("Center", PageDef::Center),
    ("TL4", PageDef::Tl4),
    ("IDTerm", PageDef::IdTerm),
    ("FlushLeft", PageDef::FlushLeft),
    ("FlushRight", PageDef::FlushRight),
    ("Reaction1", PageDef::Reaction1),
    ("Reaction2", PageDef::Reaction2),
    ("MulticolumnTL4", PageDef::MultiTl4),
    ("MulticolumnNonTL4", PageDef::MultiNonTl4),
    ("UserDefined", PageDef::UserDefined),
];
pub fn def_name(d: PageDef) -> &'static str {
    DEF_NAMES.iter().find(|n| n.1 == d).map_or("Center", |n| n.0)
}
pub fn def_from(s: &str) -> Option<PageDef> {
    DEF_NAMES.iter().find(|n| n.0.eq_ignore_ascii_case(s.trim())).map(|n| n.1)
}

/// Baselines of the header (from the top) and the footer (from the
/// bottom) on a page `h` points high: the header text ends at its
/// distance, the footer text starts at its distance.
pub fn header_footer_y(p: &PrintSetup, h: f32) -> (f32, f32) {
    let header = p.header_pos.clamp(9., (h * 0.5).max(9.));
    // 9 pt Arial: capitals reach 6.5 pt above the baseline.
    let footer = (h - p.footer_pos + 6.5).clamp(h * 0.5, (h - 2.).max(h * 0.5));
    (header, footer)
}

fn num(v: f32) -> String {
    crate::cdxml_doc::num(v)
}

/// The page attributes Bondpaper writes for `d`, in the order ChemDraw
/// writes them (after `WidthPages`/`HeightPages`, which `cdxml_attrs`
/// writes).
pub fn attrs(d: &Doc) -> String {
    let p = &d.print;
    let mut s = String::new();
    if p.poster {
        let l = crate::print::layout(d);
        let t = l.total(d);
        s += &format!(r#" Width="{}" Height="{}""#, num(t.x), num(t.y));
    }
    s += &format!(r#" HeaderPosition="{}" FooterPosition="{}""#, num(p.header_pos), num(p.footer_pos));
    if p.poster {
        s += &format!(r#" PageOverlap="{}""#, num(p.overlap));
    }
    if p.marks {
        s += r#" PrintTrimMarks="yes""#
    }
    if p.poster {
        s += r#" DrawingSpace="poster""#
    }
    if p.def_stored || p.page_def != PageDef::Center {
        s += &format!(r#" PageDefinition="{}""#, def_name(p.page_def));
        if p.page_def == PageDef::UserDefined {
            s += &format!(r#" BondpaperUserDef="{}""#, p.user.attr())
        }
    }
    s
}

/// Reads the page attributes (`get` looks one up) into `p`.
pub fn read_with<'a>(get: impl Fn(&str) -> Option<&'a str>, p: &mut PrintSetup) {
    let pts = |k: &str| get(k).and_then(|v| v.trim().parse::<f32>().ok()).filter(|v| v.is_finite());
    if let Some(v) = get("DrawingSpace") {
        p.poster = v.trim() == "poster"
    }
    if let Some(v) = pts("PageOverlap") {
        p.overlap = v.clamp(0., 144.)
    }
    let header = pts("HeaderPosition");
    if let Some(v) = header {
        p.header_pos = v.clamp(0., MAX_EDGE)
    }
    if let Some(v) = pts("FooterPosition") {
        p.footer_pos = v.clamp(0., MAX_EDGE)
    }
    match get("PrintTrimMarks") {
        Some(v) => p.marks = v.trim() != "no",
        // ChemDraw leaves the flag out when it is off.
        None if header.is_some() => p.marks = false,
        None => {}
    }
    if let Some(def) = get("PageDefinition").and_then(def_from) {
        p.page_def = def;
        p.def_stored = true;
        if let Some(u) = get("BondpaperUserDef").and_then(crate::pagedef_user::UserDef::from_attr) {
            p.user = u
        }
    }
}
/// Reads `<page>` element `page` into `d.print`.
pub fn read(page: roxmltree::Node, d: &mut Doc) {
    read_with(|k| page.attribute(k), &mut d.print)
}

/// The kept page attributes of a ChemDraw document with the settings
/// changed since it was read written from the model: `src` as read, the
/// result in the same order with changed values replaced, attributes no
/// longer wanted dropped and new ones appended.
pub fn merge(src: &[(String, String)], d: &Doc) -> Vec<(String, String)> {
    let mut was = d.print.clone();
    read_with(|k| src.iter().find(|a| a.0 == k).map(|a| a.1.as_str()), &mut was);
    let now = &d.print;
    let mut changed: Vec<&str> = vec![];
    if was.poster != now.poster || (now.poster && was.overlap != now.overlap) {
        changed.extend(["DrawingSpace", "PageOverlap", "Width", "Height"]);
    }
    if was.marks != now.marks {
        changed.push("PrintTrimMarks")
    }
    if was.header_pos != now.header_pos {
        changed.push("HeaderPosition")
    }
    if was.footer_pos != now.footer_pos {
        changed.push("FooterPosition")
    }
    if was.page_def != now.page_def || was.def_stored != now.def_stored || (now.page_def == PageDef::UserDefined && was.user != now.user) {
        changed.extend(["PageDefinition", "BondpaperUserDef"]);
    }
    if changed.is_empty() {
        return src.to_vec();
    }
    let ours = parse(&attrs(d));
    let mut out: Vec<(String, String)> = vec![];
    for (k, v) in src {
        if !changed.contains(&k.as_str()) {
            out.push((k.clone(), v.clone()))
        } else if let Some(o) = ours.iter().find(|o| &o.0 == k) {
            out.push(o.clone())
        }
    }
    for o in ours {
        if changed.contains(&o.0.as_str()) && !out.iter().any(|x| x.0 == o.0) {
            out.push(o)
        }
    }
    out
}

/// ` name="value"` text as pairs.
fn parse(s: &str) -> Vec<(String, String)> {
    let mut out = vec![];
    let mut rest = s;
    while let Some(eq) = rest.find("=\"") {
        let name = rest[..eq].trim().to_string();
        let after = &rest[eq + 2..];
        let Some(end) = after.find('"') else { break };
        out.push((name, after[..end].to_string()));
        rest = &after[end + 1..];
    }
    out
}

/// Page Setup rows: header and footer distance from the page edges.
pub fn position_rows(ui: &mut egui::Ui, p: &mut PrintSetup) {
    ui.horizontal(|ui| {
        let mut h = p.header_pos / 72.;
        ui.add(egui::DragValue::new(&mut h).range(0.0..=4.).speed(0.01).fixed_decimals(2).prefix("Header at ").suffix(" in"))
            .on_hover_text("Distance of the header from the top edge of the page");
        p.header_pos = (h * 72.).clamp(0., MAX_EDGE);
        let mut f = p.footer_pos / 72.;
        ui.add(egui::DragValue::new(&mut f).range(0.0..=4.).speed(0.01).fixed_decimals(2).prefix("Footer at ").suffix(" in"))
            .on_hover_text("Distance of the footer from the bottom edge of the page");
        p.footer_pos = (f * 72.).clamp(0., MAX_EDGE);
    });
}

/// Counts for `savefmt::losses`: poster pages, header/footer positions
/// other than ChemDraw's default, page definitions and Individual
/// Definitions.
pub fn counts(d: &Doc) -> Vec<(usize, &'static str)> {
    let p = &d.print;
    let individual = d.atoms.iter().filter(|a| a.extra.page_def.is_some()).count()
        + d.notes.iter().filter(|c| c.2.page_def.is_some()).count()
        + d.arrows.iter().filter(|a| a.5.page_def.is_some()).count()
        + d.figures.iter().filter(|f| f.look.page_def.is_some()).count();
    vec![
        (usize::from(p.poster), "poster page layout"),
        (usize::from(p.header_pos != EDGE || p.footer_pos != EDGE), "header and footer positions"),
        (usize::from(p.page_def != PageDef::Center), "page definition"),
        (individual, "individual page definitions"),
    ]
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn poster_header_and_marks_round_trip_through_cdxml_and_cdx() {
        let mut d = Doc::from_smiles("CCCCCCCCCC").unwrap();
        d.print.across = 2;
        d.print.down = 2;
        d.print.poster = true;
        d.print.overlap = 18.;
        d.print.marks = false;
        d.print.header_pos = 30.;
        d.print.footer_pos = 24.;
        d.print.page_def = PageDef::FlushRight;
        let xml = d.cdxml();
        assert!(xml.contains(r#"DrawingSpace="poster""#) && xml.contains(r#"PageOverlap="18""#), "{xml}");
        assert!(xml.contains(r#"HeaderPosition="30""#) && xml.contains(r#"FooterPosition="24""#));
        assert!(!xml.contains("PrintTrimMarks") && xml.contains(r#"PageDefinition="FlushRight""#));
        for back in [Doc::parse(&xml, "cdxml").unwrap(), Doc::from_cdx(&d.to_cdx().unwrap()).unwrap()] {
            let p = &back.print;
            assert!(p.poster && !p.marks);
            assert_eq!((p.overlap, p.header_pos, p.footer_pos, p.page_def), (18., 30., 24., PageDef::FlushRight));
        }
        // Defaults: ChemDraw's 36 pt positions and trim marks on, Pages.
        let plain = Doc::from_smiles("CC").unwrap().cdxml();
        assert!(plain.contains(r#"HeaderPosition="36" FooterPosition="36" PrintTrimMarks="yes""#));
        assert!(!plain.contains("DrawingSpace") && !plain.contains("PageDefinition"));
        assert_eq!(Doc::parse(&plain, "cdxml").unwrap().print, PrintSetup::default());
    }

    #[test]
    fn a_chemdraw_poster_page_opens_as_a_poster_and_resaves_as_written() {
        let xml = r#"<?xml version="1.0" encoding="UTF-8"?>
<CDXML BondLength="30" PrintMargins="36 36 36 36">
<page id="1" BoundingBox="0 0 1080 1440" Width="1080" Height="1440" HeaderPosition="36" FooterPosition="36" PageOverlap="0" PrintTrimMarks="yes" HeightPages="2" WidthPages="2" DrawingSpace="poster">
<fragment id="2"><n id="3" p="100 100"/><n id="4" p="125.98 115"/><b id="5" B="3" E="4"/></fragment>
</page></CDXML>"#;
        let mut d = Doc::parse(xml, "cdxml").unwrap();
        assert!(d.print.poster && d.print.marks && d.print.overlap == 0.);
        assert_eq!((d.print.across, d.print.down), (2, 2));
        let out = d.cdxml();
        let page = &out[out.find("<page").unwrap()..];
        let page = &page[..page.find('>').unwrap()];
        for a in [r#"Width="1080""#, r#"PageOverlap="0""#, r#"DrawingSpace="poster""#, r#"PrintTrimMarks="yes""#] {
            assert_eq!(page.matches(a).count(), 1, "{page}");
        }
        // Turned into Pages in Bondpaper: the poster attributes go.
        d.print.poster = false;
        d.print.header_pos = 50.;
        let out = d.cdxml();
        let page = &out[out.find("<page").unwrap()..];
        let page = &page[..page.find('>').unwrap()];
        assert!(!page.contains("DrawingSpace") && !page.contains("PageOverlap") && !page.contains(r#" Width="#), "{page}");
        assert!(page.contains(r#"HeaderPosition="50""#) && page.contains(r#"FooterPosition="36""#));
        let back = Doc::parse(&out, "cdxml").unwrap();
        assert!(!back.print.poster && back.print.header_pos == 50.);
    }

    #[test]
    fn printed_header_and_footer_follow_their_positions() {
        let mut d = Doc::from_smiles("CCCC").unwrap();
        d.print.header = "TOP".into();
        d.print.footer = "BOTTOM".into();
        d.print.header_pos = 50.;
        d.print.footer_pos = 60.;
        let page = &crate::print::page_svgs(&d, false, "f")[0];
        let h = crate::print::layout(&d).page.y;
        let y_of = |t: &str| -> f32 {
            let at = page.find(&format!(">{t}<")).unwrap();
            let tag = &page[page[..at].rfind("<text").unwrap()..at];
            let y = &tag[tag.find(" y=\"").unwrap() + 4..];
            y[..y.find('"').unwrap()].parse().unwrap()
        };
        assert!((y_of("TOP") - 50.).abs() < 0.01);
        assert!((y_of("BOTTOM") - (h - 60. + 6.5)).abs() < 0.01);
    }
}
