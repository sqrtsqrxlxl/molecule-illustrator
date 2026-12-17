//! Atom label text as ChemDraw wrote it (R8-T).
//!
//! A ChemDraw document stores each shown label as a text object inside its
//! node: the characters in display order ("KMnO4", "H2O", "D", "COOH"),
//! their runs (font size, bold, Formula face, colour) and the point on the
//! first baseline where the text starts. ChemDraw draws that text as it is
//! until the atom changes. Bondpaper keeps it the same way: `Atom::written`
//! holds the text as a caption anchored relative to the atom, together with
//! the atom state it describes (`Sig`). While the atom still matches, the
//! label is drawn, clipped and saved from the written text; once the user
//! changes the element, charge, bonds or side, the generated label is used.
//!
//! Only text objects that ChemDraw wrote are kept: they carry a
//! `BoundingBox` (Bondpaper's own generated label text never has one).
use crate::{
    captions::{Caption, Justify, Span},
    model::Doc,
    render::Mark,
};
use emath::{vec2, Rot2, Vec2 as V};
use serde::{Deserialize, Serialize};

/// The atom state a written label belongs to.
#[derive(Clone, Debug, Default, PartialEq, Serialize, Deserialize)]
#[serde(default)]
pub struct Sig {
    pub e: String,
    pub q: i32,
    pub isotope: u16,
    pub fixed_h: Option<u8>,
    /// Number of bonds at the atom.
    pub bonds: u8,
    /// Which side the bonds leave from: −1 left, 0 balanced, 1 right; and
    /// −1 up, 0, 1 down.
    pub side: (i8, i8),
    /// Label rotation in tenths of a degree.
    pub angle: i32,
    /// Label alignment (Text ▸ Flush Left …) as a number.
    pub align: u8,
}

/// Label text kept from a ChemDraw document.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct Written {
    /// The text and its runs; `.0` is the anchor's offset from the atom.
    pub text: Caption,
    pub sig: Sig,
    /// ChemDraw's layout attributes of the label's `<t>` (justification,
    /// alignment, line starts, line height), written back while the label
    /// is unchanged (R11-4; absent in older files).
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub attrs: Vec<(String, String)>,
}

/// The current state of atom `i`.
pub fn sig(d: &Doc, i: usize) -> Sig {
    let a = &d.atoms[i];
    let mut n = 0;
    let mut sum = V::ZERO;
    for b in &d.bonds {
        if b.0 == i || b.1 == i {
            n += 1;
            let o = b.0 + b.1 - i;
            if let Some(other) = d.atoms.get(o) {
                sum += (other.p - a.p).normalized()
            }
        }
    }
    let coarse = |v: f32| {
        if n == 0 {
            0
        } else if v / (n as f32) > 0.25 {
            1
        } else if v / (n as f32) < -0.25 {
            -1
        } else {
            0
        }
    };
    Sig {
        e: a.e.clone(),
        q: a.q,
        isotope: a.isotope,
        fixed_h: a.fixed_h,
        bonds: n.min(255) as u8,
        side: (coarse(sum.x), coarse(sum.y)),
        angle: (a.label_angle * 10.).round() as i32,
        align: a.label_fmt.align as u8,
    }
}

/// The written label of atom `i` while the atom still matches it.
pub fn current(d: &Doc, i: usize) -> Option<&Caption> {
    let w = d.atoms.get(i)?.written.as_deref()?;
    (w.sig == sig(d, i)).then_some(&w.text)
}

/// Reads the label text of node `n` (atom `i`) when ChemDraw wrote it.
pub fn read(n: roxmltree::Node, d: &mut Doc, i: usize, scale: f32, palette: &[[u8; 3]]) {
    let Some(t) = n.children().find(|c| c.has_tag_name("t")) else { return };
    if t.attribute("BoundingBox").is_none() || i >= d.atoms.len() {
        return;
    }
    let Some(p) = t.attribute("p").and_then(|v| {
        let v: Vec<f32> = v.split_whitespace().filter_map(|x| x.parse().ok()).collect();
        (v.len() >= 2).then(|| vec2(v[0], v[1]) * scale)
    }) else {
        return;
    };
    if !p.is_finite() {
        return;
    }
    let Ok(mut text) = Caption::from_xml(t, p, scale, palette) else { return };
    if text.1.trim().is_empty() || !text.valid() {
        return;
    }
    if t.attribute("Justification").is_none() {
        // Labels state their alignment as LabelJustification; moving the
        // anchor keeps the baseline point where the file put it.
        let base = text.baseline_anchor(10.);
        text.2.align = match t.attribute("LabelJustification") {
            Some("Right") => Justify::Right,
            Some("Center") => Justify::Center,
            _ => Justify::Left,
        };
        text.set_baseline_anchor(base, 10.);
    }
    text.0 -= d.atoms[i].p;
    if text.0.length() > 10_000. {
        return;
    }
    let s = sig(d, i);
    let attrs = crate::fidelity::label_t_read(t);
    d.atoms[i].written = Some(Box::new(Written { text, sig: s, attrs }))
}

/// The written text of atom `i` in reading order, placed at the atom.
fn stored(d: &Doc, i: usize) -> Option<Caption> {
    let mut c = current(d, i)?.clone();
    c.0 += d.atoms[i].p;
    Some(c)
}

/// The written text of atom `i` as ChemDraw shows it, placed at the atom.
fn placed(d: &Doc, i: usize) -> Option<Caption> {
    let mut c = stored(d, i)?;
    if let Some(s) = stacked(d, i, &c) {
        return Some(s);
    }
    // A label forced flush left keeps its written order.
    if c.2.align == Justify::Right && d.atoms[i].label_fmt.align != crate::textfmt::LabelAlign::Left {
        c = reversed(&c)
    }
    Some(c)
}

/// A label ChemDraw stacks (`LabelAlignment` Above or Below, as "N" over
/// "H"): the attachment element keeps its place on the written baseline
/// and the rest of the formula goes on a line above or below it, each line
/// centred on the element (R8-V). `None` for any other label.
fn stacked(d: &Doc, i: usize, c: &Caption) -> Option<Caption> {
    use crate::textfmt::LabelAlign;
    let below = match crate::cdxml_attrs::align_of(d, &d.atoms[i]) {
        LabelAlign::Below => true,
        LabelAlign::Above => false,
        _ => return None,
    };
    let chars: Vec<char> = c.1.chars().collect();
    if c.2.angle != 0. || chars.len() < 2 || !chars[0].is_ascii_uppercase() {
        return None;
    }
    let k = 1 + chars[1..].iter().take_while(|ch| ch.is_ascii_lowercase()).count();
    if k >= chars.len() || !chars[k..].iter().all(|ch| ch.is_ascii_alphanumeric()) {
        return None;
    }
    let st = d.style;
    let (_, spans) = c.layout(st);
    let b = boxes(&spans);
    if b.len() != chars.len() {
        return None;
    }
    let lo = b[..k].iter().map(|x| x.0.x).fold(f32::INFINITY, f32::min);
    let hi = b[..k].iter().map(|x| x.1.x).fold(f32::NEG_INFINITY, f32::max);
    let base = c.baseline_anchor(st.caption);
    let faces = c.faces();
    let (top, bottom) = if below { (0..k, k..chars.len()) } else { (k..chars.len(), 0..k) };
    let mut text: String = chars[top.clone()].iter().collect();
    text.push('\n');
    text.extend(&chars[bottom.clone()]);
    let mut f: Vec<_> = faces[top.clone()].to_vec();
    f.push(faces[top.end - 1]);
    f.extend_from_slice(&faces[bottom]);
    let tallest = faces.iter().map(|x| x.size.unwrap_or(st.caption)).fold(0f32, f32::max);
    let mut out = c.clone();
    out.1 = text;
    out.set_faces(&f);
    out.2.align = Justify::Center;
    // ChemDraw stacks label lines closer than caption lines (R9-V, V7).
    let pitch = crate::chemtext::LABEL_PITCH * tallest;
    out.2.spacing = crate::captions::LineSpacing::Fixed(pitch);
    let y = if below { base.y } else { base.y - pitch };
    out.set_baseline_anchor(vec2((lo + hi) * 0.5, y), st.caption);
    Some(out)
}

/// A right-justified formula label is stored in reading order ("CH3",
/// "CO2H") and shown with its element groups reversed ("H3C", "HO2C") so
/// that the bonded atom ends the label. Text that is not a one-line formula
/// stays as written.
pub fn reversed(c: &Caption) -> Caption {
    let chars: Vec<char> = c.1.chars().collect();
    let formula = chars.len() > 1
        && chars[0].is_ascii_uppercase()
        && chars.iter().all(|ch| ch.is_ascii_alphanumeric() || matches!(ch, '+' | '-' | '−' | '•'));
    if !formula {
        return c.clone();
    }
    let faces = c.faces();
    let mut groups: Vec<Vec<(char, crate::captions::Face)>> = vec![];
    for (&ch, &f) in chars.iter().zip(&faces) {
        if ch.is_ascii_uppercase() || groups.is_empty() {
            groups.push(vec![])
        }
        groups.last_mut().unwrap().push((ch, f))
    }
    if groups.len() < 2 {
        return c.clone();
    }
    groups.reverse();
    let flat: Vec<(char, crate::captions::Face)> = groups.into_iter().flatten().collect();
    let mut out = c.clone();
    out.1 = flat.iter().map(|x| x.0).collect();
    out.set_faces(&flat.iter().map(|x| x.1).collect::<Vec<_>>());
    out
}

/// Marks of the written label of atom `i` (`None` when it has none or the
/// atom changed). Runs without a colour take the atom's colour.
pub fn marks(d: &Doc, i: usize) -> Option<Vec<Mark>> {
    let mut c = placed(d, i)?;
    if let Some(rgb) = d.atoms[i].color {
        let mut faces = c.faces();
        for f in &mut faces {
            if f.color.is_none() {
                f.color = Some(rgb)
            }
        }
        c.set_faces(&faces);
    }
    Some(c.layout(d.style).1.into_iter().map(Mark::CaptionSpan).collect())
}

/// Character boxes of a written label in its own unturned frame.
fn boxes(spans: &[Span]) -> Vec<(V, V)> {
    let mut out = vec![];
    for s in spans {
        let adv = crate::captions::advances(&s.text, s.flags, s.size, s.font.as_deref());
        let mut x = s.p.x;
        for (c, w) in s.text.chars().zip(adv) {
            if !c.is_whitespace() {
                out.push((vec2(x, s.p.y - 0.39 * s.size), vec2(x + w, s.p.y + 0.33 * s.size)))
            }
            x += w
        }
    }
    out
}

/// How far a bond leaving atom `i` along unit direction `dir` is cut back
/// by the written label: to where it leaves the characters it starts in
/// (plus the margin).
pub fn clip(d: &Doc, i: usize, dir: V) -> Option<f32> {
    let mut c = placed(d, i)?;
    let anchor = c.0;
    let turn = Rot2::from_angle(-c.2.angle.to_radians());
    c.2.angle = 0.;
    let (_, spans) = c.layout(d.style);
    let origin = anchor + turn * (d.atoms[i].p - anchor);
    let dir = turn * dir;
    let margin = crate::objsettings::atom_style(d, i).margin_width.max(0.);
    let mut hits: Vec<(f32, f32)> = boxes(&spans)
        .into_iter()
        .filter_map(|(lo, hi)| {
            let (lo, hi) = (lo - V::splat(margin), hi + V::splat(margin));
            let mut t0 = f32::NEG_INFINITY;
            let mut t1 = f32::INFINITY;
            for k in 0..2 {
                let (o, v, a, b) = (origin[k], dir[k], lo[k], hi[k]);
                if v.abs() < 1e-6 {
                    if o < a || o > b {
                        return None;
                    }
                } else {
                    let (x, y) = ((a - o) / v, (b - o) / v);
                    t0 = t0.max(x.min(y));
                    t1 = t1.min(x.max(y));
                }
            }
            (t1 >= t0 && t1 > 0.).then_some((t0, t1))
        })
        .collect();
    hits.sort_by(|a, b| a.0.total_cmp(&b.0));
    let mut cut = 0f32;
    for (t0, t1) in hits {
        if t0 <= cut + 0.5 {
            cut = cut.max(t1)
        }
    }
    Some(cut)
}

/// The `<t>` of atom `i` written from its kept text (with the label
/// attributes `extra`).
pub fn t_xml(d: &Doc, i: usize, pos: &dyn Fn(V) -> String, extra: &str, palette: &mut Vec<[u8; 3]>) -> Option<String> {
    let c = stored(d, i)?;
    let st = d.style;
    let (bounds, _) = placed(d, i)?.layout(st);
    let just = match c.2.align {
        Justify::Right => "Right",
        Justify::Center => "Center",
        _ => "Left",
    };
    let corner = |v: V| pos(v);
    let (lo, hi) = (corner(bounds.min.to_vec2()), corner(bounds.max.to_vec2()));
    let wrap = crate::capwrap::wrap_attr(c.2.wrap, st.scale);
    // ChemDraw's own layout attributes of the unchanged label (R11-4).
    let kept = d.atoms[i].written.as_ref().map_or(&[][..], |w| &w.attrs[..]);
    let layout = crate::fidelity::label_t_merge(&format!(r#" Justification="{just}"{extra}{wrap}"#), kept);
    Some(format!(r#"<t p="{}" BoundingBox="{lo} {hi}"{layout}>{}</t>"#, pos(c.baseline_anchor(st.caption)), c.runs_xml(st, palette)))
}

/// Fonts used by kept label texts (for the CDXML font table).
pub fn fonts(d: &Doc) -> impl Iterator<Item = Option<&str>> {
    d.atoms.iter().filter_map(|a| a.written.as_ref().map(|w| w.text.2.font.as_deref()))
}

/// Drops kept texts that are invalid (file validation).
pub fn sanitize(d: &mut Doc) {
    for a in &mut d.atoms {
        if a.written.as_ref().is_some_and(|w| !w.text.valid() || !w.text.0.is_finite() || w.text.0.length() > 10_000.) {
            a.written = None
        }
    }
}

/// True for an atom without bonds or label text that ChemDraw draws as
/// nothing: a carbon whose node had no text object (its file warns that the
/// atom "may appear to be invisible"). Such atoms are read with
/// `show_c = Some(false)`.
pub fn read_unlabeled(n: roxmltree::Node, d: &mut Doc, i: usize) {
    let plain = matches!(n.attribute("NodeType"), None | Some("Element")) && matches!(n.attribute("Element"), None | Some("6"));
    let text = n.children().any(|c| c.has_tag_name("t"));
    let bonded = d.bonds.iter().any(|b| b.0 == i || b.1 == i);
    let a = &mut d.atoms[i];
    if plain && !text && !bonded && a.e == "C" && a.q == 0 && a.isotope == 0 && a.show_c.is_none() {
        a.show_c = Some(false)
    }
}

/// A carbon without bonds that is drawn ("CH4"): the CDXML writer gives it
/// a text object so that ChemDraw shows it too.
pub fn lone_carbon_shown(d: &Doc, i: usize) -> bool {
    let a = &d.atoms[i];
    a.e == "C" && a.show_c != Some(false) && a.query.is_none() && !d.bonds.iter().any(|b| b.0 == i || b.1 == i)
}

/// "D" or "T" for deuterium and tritium, which ChemDraw labels by symbol.
pub fn isotope_symbol(a: &crate::model::Atom) -> Option<&'static str> {
    match (a.e.as_str(), a.isotope) {
        ("H", 2) => Some("D"),
        ("H", 3) => Some("T"),
        _ => None,
    }
}
