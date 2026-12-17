//! Typefaces for captions and atom labels (Text ▸ Font, WP-B).
//!
//! The installed system fonts come from `fontdb`. A family is loaded the
//! first time a caption or label uses it: its file is parsed with
//! `ttf_parser` for measuring and handed to egui for painting. Exports name
//! the family (`font-family` in SVG, the CDXML `<fonttable>`).
use eframe::egui::{Context, FontData, FontDefinitions, FontFamily};
use resvg::usvg::fontdb;
use std::{
    collections::{HashMap, HashSet},
    sync::{Mutex, OnceLock},
};

/// Families offered at the top of Font ▸ (sans, serif and symbol).
pub const QUICK: [&str; 3] = ["Arial", "Times New Roman", "Symbol"];

fn db() -> &'static fontdb::Database {
    static DB: OnceLock<fontdb::Database> = OnceLock::new();
    DB.get_or_init(|| {
        let mut db = fontdb::Database::new();
        db.load_system_fonts();
        db
    })
}

/// Installed font families, sorted, without duplicates.
pub fn families() -> &'static [String] {
    static LIST: OnceLock<Vec<String>> = OnceLock::new();
    LIST.get_or_init(|| {
        let mut v: Vec<String> = db()
            .faces()
            .filter_map(|f| f.families.first().map(|x| x.0.clone()))
            .collect();
        v.sort_by_key(|s| s.to_lowercase());
        v.dedup();
        v
    })
}

/// True when `name` is the default caption typeface (Arial).
pub fn is_default(name: &str) -> bool {
    name.trim().eq_ignore_ascii_case("arial")
}

type Key = (String, bool, bool);
type Data = Option<(&'static [u8], u32)>;
/// File bytes and face index of the closest face of `name`.
fn face_data(name: &str, bold: bool, italic: bool) -> Data {
    static CACHE: OnceLock<Mutex<HashMap<Key, Data>>> = OnceLock::new();
    let cache = CACHE.get_or_init(Default::default);
    let key = (name.to_lowercase(), bold, italic);
    if let Some(d) = cache.lock().unwrap_or_else(|e| e.into_inner()).get(&key) {
        return *d;
    }
    let query = fontdb::Query {
        families: &[fontdb::Family::Name(name)],
        weight: if bold {
            fontdb::Weight::BOLD
        } else {
            fontdb::Weight::NORMAL
        },
        stretch: fontdb::Stretch::Normal,
        style: if italic {
            fontdb::Style::Italic
        } else {
            fontdb::Style::Normal
        },
    };
    // A style name such as "Arial Black" or "Arial Narrow" is listed under
    // its typographic family ("Arial"): look it up as that family's weight
    // or width (R9-V: ChemDraw documents name such faces directly).
    let id = db().query(&query).or_else(|| {
        let (base, weight, stretch) = styled_face(name)?;
        db().query(&fontdb::Query {
            families: &[fontdb::Family::Name(&base)],
            weight: fontdb::Weight(weight.max(query.weight.0)),
            stretch,
            style: query.style,
        })
    });
    let found = id.and_then(|id| {
        db().with_face_data(id, |data, index| {
            let bytes: &'static [u8] = Box::leak(data.to_vec().into_boxed_slice());
            (bytes, index)
        })
    });
    cache
        .lock()
        .unwrap_or_else(|e| e.into_inner())
        .insert(key, found);
    found
}

/// Weight and width words that end a style name such as "Arial Black".
const STYLE_WORDS: [(&str, u16, fontdb::Stretch); 13] = [
    ("black", 900, fontdb::Stretch::Normal),
    ("heavy", 900, fontdb::Stretch::Normal),
    ("extrabold", 800, fontdb::Stretch::Normal),
    ("bold", 700, fontdb::Stretch::Normal),
    ("semibold", 600, fontdb::Stretch::Normal),
    ("demibold", 600, fontdb::Stretch::Normal),
    ("medium", 500, fontdb::Stretch::Normal),
    ("regular", 400, fontdb::Stretch::Normal),
    ("light", 300, fontdb::Stretch::Normal),
    ("thin", 100, fontdb::Stretch::Normal),
    ("narrow", 400, fontdb::Stretch::Condensed),
    ("condensed", 400, fontdb::Stretch::Condensed),
    ("italic", 400, fontdb::Stretch::Normal),
];

/// The family, weight and width a style name stands for: "Arial Black" is
/// Arial at weight 900, "Arial Narrow" Arial condensed. `None` when the last
/// word is not a weight or width.
fn styled_face(name: &str) -> Option<(String, u16, fontdb::Stretch)> {
    let words: Vec<&str> = name.split_whitespace().collect();
    let mut weight = 400;
    let mut stretch = fontdb::Stretch::Normal;
    let mut end = words.len();
    while end > 1 {
        let Some(&(_, w, s)) = STYLE_WORDS.iter().find(|(k, ..)| words[end - 1].eq_ignore_ascii_case(k)) else { break };
        weight = weight.max(w);
        if s != fontdb::Stretch::Normal {
            stretch = s
        }
        end -= 1
    }
    (end < words.len()).then(|| (words[..end].join(" "), weight, stretch))
}

/// SVG font attributes for a caption face: the family list and, for a style
/// name that SVG renderers only know by its family ("Arial Black"), the
/// weight and width that select it.
pub fn svg_face(name: &str) -> (String, Option<u16>, Option<&'static str>) {
    match styled_face(name) {
        Some((base, weight, stretch)) => (
            format!("{name},{base}"),
            (weight != 400).then_some(weight),
            (stretch == fontdb::Stretch::Condensed).then_some("condensed"),
        ),
        None => (name.to_string(), None, None),
    }
}

/// Parsed face for measuring text in `name`; `None` when the family is not
/// installed.
pub fn metrics(name: &str, bold: bool, italic: bool) -> Option<&'static ttf_parser::Face<'static>> {
    type Faces = HashMap<Key, Option<&'static ttf_parser::Face<'static>>>;
    static FACES: OnceLock<Mutex<Faces>> = OnceLock::new();
    let faces = FACES.get_or_init(Default::default);
    let key = (name.to_lowercase(), bold, italic);
    if let Some(f) = faces.lock().unwrap_or_else(|e| e.into_inner()).get(&key) {
        return *f;
    }
    let face = face_data(name, bold, italic).and_then(|(data, index)| {
        ttf_parser::Face::parse(data, index)
            .ok()
            .map(|f| &*Box::leak(Box::new(f)))
    });
    faces
        .lock()
        .unwrap_or_else(|e| e.into_inner())
        .insert(key, face);
    face
}

/// Whether the face found for (`name`, `bold`, `italic`) really is bold or
/// italic (otherwise the painter fakes the style).
pub fn has_style(name: &str, bold: bool, italic: bool) -> (bool, bool) {
    match metrics(name, bold, italic) {
        Some(f) => (f.is_bold() || !bold, f.is_italic() || !italic),
        None => (false, false),
    }
}

static DEFS: Mutex<Option<FontDefinitions>> = Mutex::new(None);
static INSTALLED: OnceLock<Mutex<HashSet<String>>> = OnceLock::new();

/// Keeps the application's font definitions so that families can be added
/// later (called by `captions::install`).
pub fn remember(defs: &FontDefinitions) {
    *DEFS.lock().unwrap_or_else(|e| e.into_inner()) = Some(defs.clone());
}

/// egui family for painting text in `name`. The first call loads the font
/// and returns `None` until the next frame, when egui has rebuilt its atlas.
pub fn family(ctx: &Context, name: &str, bold: bool, italic: bool) -> Option<FontFamily> {
    let key = format!("bp-font:{}:{}{}", name.to_lowercase(), u8::from(bold), u8::from(italic));
    let installed = INSTALLED.get_or_init(Default::default);
    let family = FontFamily::Name(key.clone().into());
    if installed.lock().unwrap_or_else(|e| e.into_inner()).contains(&key) {
        return ctx
            .fonts(|f| f.families().contains(&family))
            .then_some(family);
    }
    installed
        .lock()
        .unwrap_or_else(|e| e.into_inner())
        .insert(key.clone());
    let (data, index) = face_data(name, bold, italic)?;
    let mut guard = DEFS.lock().unwrap_or_else(|e| e.into_inner());
    let defs = guard.get_or_insert_with(FontDefinitions::default);
    let mut font = FontData::from_static(data);
    font.index = index;
    defs.font_data.insert(key.clone(), font.into());
    let mut list = vec![key];
    list.extend(
        defs.families
            .get(&FontFamily::Proportional)
            .cloned()
            .unwrap_or_default(),
    );
    defs.families.insert(family, list);
    ctx.set_fonts(defs.clone());
    None
}

/// Stable CDXML font id for a family name (3 is Arial, as written before).
pub fn cdxml_id(name: Option<&str>) -> u32 {
    match name {
        None => 3,
        Some(n) if is_default(n) => 3,
        Some(n) => {
            // FNV-1a over the lower-case name keeps ids stable between the
            // font table and the caption runs without passing a table around.
            let mut h: u32 = 0x811c_9dc5;
            for b in n.to_lowercase().bytes() {
                h ^= u32::from(b);
                h = h.wrapping_mul(0x0100_0193);
            }
            100 + h % 30_000
        }
    }
}

/// `<fonttable>` for the given caption font names (Arial always present).
pub fn cdxml_table<'a>(names: impl Iterator<Item = Option<&'a str>>) -> String {
    let mut seen = vec![(3, "Arial".to_string())];
    for n in names.flatten() {
        let id = cdxml_id(Some(n));
        if !seen.iter().any(|s| s.0 == id) {
            seen.push((id, n.to_string()))
        }
    }
    let mut s = String::from("<fonttable>");
    for (id, name) in seen {
        // ChemDraw names no character set for the Symbol font (R11-2).
        let charset = if name.eq_ignore_ascii_case("symbol") {
            "Unknown"
        } else {
            "iso-8859-1"
        };
        s += &format!(
            r#"<font id="{id}" charset="{charset}" name="{}"/>"#,
            crate::files::escape(&name)
        );
    }
    s + "</fonttable>"
}

/// Font names by id from a CDXML document's `<fonttable>`.
pub fn read_table(doc: &roxmltree::Document) -> HashMap<String, String> {
    doc.descendants()
        .filter(|n| n.has_tag_name("font"))
        .filter_map(|n| Some((n.attribute("id")?.to_string(), n.attribute("name")?.to_string())))
        .collect()
}
