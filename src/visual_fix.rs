//! Drawing details matched to ChemDraw's own rendering of its Samples
//! (R8-V, compared by eye and by geometry with `tests_visual.rs`).
//!
//! - An aromatic bond (order 1.5) outside any ring that a ChemDraw file
//!   gives no second-line display is drawn by ChemDraw as its first line
//!   only (a plain or hashed single bond). Bondpaper keeps the bond
//!   aromatic, marks it in `BondMeta::one_line` and writes it back the same
//!   way.
//! - Drawing order: ChemDraw draws every object in `Z` order, so an arrow or
//!   chemical symbol can lie under a filled shape (the arrows behind the
//!   reagent circles of Grignard C-C, a charge hidden behind a grey panel
//!   in Carbon Hybridization). Figures keep their file `Z` in
//!   `Look::z`, arrows in `Style::z` and symbols in `Symbol::z`; [`Layers`]
//!   draws each such arrow or symbol just before the first shape ChemDraw
//!   draws after it. Objects without a `Z` (drawn in Bondpaper) stay on top.
use crate::model::Doc;
use crate::render::Mark;

/// A one-port ChemDraw group (`NodeType="Fragment"`) whose inner fragment
/// holds a generic nickname such as R: Bondpaper has no nickname for it, and
/// ChemDraw draws its label, so it is read as a labeled atom, not expanded.
pub fn generic_group(n: roxmltree::Node) -> bool {
    n.children()
        .filter(|c| c.has_tag_name("fragment"))
        .flat_map(|f| f.children())
        .any(|c| c.has_tag_name("n") && c.attribute("NodeType") == Some("GenericNickname"))
        && crate::cdxml_compat::text_label(n).is_some()
}

/// ChemDraw draws an uncoloured bond in the foreground colour even when an
/// end atom is coloured; Bondpaper colours half of it. A CDXML document
/// keeps ChemDraw's look unless Bondpaper wrote it with half-coloured bonds
/// (it always writes `BondpaperRxnAutonumberStyle`).
pub fn read_root(root: roxmltree::Node, d: &mut Doc) {
    d.display.plain_bonds =
        root.attribute("BondpaperRxnAutonumberStyle").is_none() || root.attribute("BondpaperPlainBonds") == Some("yes");
}

/// The root attribute that keeps [`read_root`]'s choice in Bondpaper's own CDXML.
pub fn root_attr(d: &Doc) -> &'static str {
    if d.display.plain_bonds {
        r#" BondpaperPlainBonds="yes""#
    } else {
        ""
    }
}

/// Called for each CDXML `<b>` after the bond is pushed: an order 1.5 bond
/// without `Display2` is a candidate, settled once every bond is read.
pub fn read_bond(n: roxmltree::Node, d: &mut Doc, i: usize, candidates: &mut Vec<(usize, u8)>) {
    if n.attribute("Connectivity") == Some("Bridged") {
        d.meta_mut(i).bridged = true
    }
    // The attachment points a bridge joins, in Bondpaper's own CDXML (R13-5).
    crate::biopoly::read_bond(n, d, i);
    if d.bonds[i].2 != 12 || n.attribute("Order").map(str::trim) != Some("1.5") || n.attribute("Display2").is_some() {
        return;
    }
    let shown = crate::exchange::bond_kind("1", n.attribute("Display").unwrap_or(""), "").map_or(1, |(k, _)| k);
    candidates.push((i, shown))
}

/// Marks the candidates that lie on no ring.
pub fn settle_one_line(d: &mut Doc, candidates: &[(usize, u8)]) {
    if candidates.is_empty() {
        return;
    }
    let g = crate::bonds::Graph::new(d);
    let acyclic: Vec<(usize, u8)> =
        candidates.iter().copied().filter(|&(i, _)| i < d.bonds.len() && g.rings(d, i).is_empty()).collect();
    for (i, k) in acyclic {
        d.meta_mut(i).one_line = Some(k)
    }
}

/// ` Connectivity="Bridged"` for a bridged bond.
pub fn bridge_attr(d: &Doc, i: usize) -> &'static str {
    if d.meta(i).bridged { r#" Connectivity="Bridged""# } else { "" }
}

/// A bridged bond between two labels on one row: out from the first label,
/// across, and back to the second, as ChemDraw draws a disulfide bridge
/// over a sequence. `None` for any other bond.
pub fn bridge_marks(d: &Doc, g: &crate::bonds::Graph, i: usize, visible: &dyn Fn(usize) -> bool) -> Option<Vec<Mark>> {
    if !d.meta(i).bridged {
        return None;
    }
    let crate::model::Bond(a, b, _) = d.bonds[i];
    let (pa, pb) = (d.atoms[a].p, d.atoms[b].p);
    if (pa.y - pb.y).abs() > 0.5 || (pa.x - pb.x).abs() < 1. {
        return None;
    }
    // Over the row, unless more of the other bridges leave the span
    // upwards (interchain bridges), then under it.
    let (lo, hi) = (pa.x.min(pb.x) - 0.5, pa.x.max(pb.x) + 0.5);
    let on_span = |j: usize| (d.atoms[j].p.y - pa.y).abs() < 0.5 && (lo..=hi).contains(&d.atoms[j].p.x);
    let (mut above, mut below) = (0, 0);
    for (k, bond) in d.bonds.iter().enumerate() {
        let (s, t) = (on_span(bond.0), on_span(bond.1));
        if k == i || s == t || !d.meta(k).bridged {
            continue;
        }
        let other = if s { bond.1 } else { bond.0 };
        if d.atoms[other].p.y < pa.y { above += 1 } else { below += 1 }
    }
    let up = emath::vec2(0., if above > below { 1. } else { -1. });
    let clear = |j: usize| if visible(j) { crate::labels::clip_nb(d, j, up, &g.adj[j]) } else { 0. };
    let (ca, cb) = (clear(a), clear(b));
    let rise = d.meta(i).obj_style.and_then(|o| o.hash).unwrap_or(d.style.bond_length * 0.5).max(ca.max(cb) + 2.);
    let (a0, b0) = (pa + up * ca, pb + up * cb);
    let (a1, b1) = (pa + up * rise, pb + up * rise);
    Some(vec![Mark::Line(a0, a1), Mark::Line(a1, b1), Mark::Line(b1, b0)])
}

/// The kind bond `i` is drawn as.
pub fn drawn_kind(d: &Doc, i: usize, k: u8) -> u8 {
    match (k, d.meta(i).one_line) {
        (12, Some(s)) if s != 12 => s,
        _ => k,
    }
}

/// CDXML `Order`, `Display` and `Display2` of bond `i` of kind `k`.
pub fn cdxml_bond(d: &Doc, i: usize, k: u8) -> (&'static str, &'static str, &'static str) {
    match drawn_kind(d, i, k) {
        s if s != k => ("1.5", crate::exchange::cdxml_bond(s).1, ""),
        _ => crate::exchange::cdxml_bond(k),
    }
}

/// The `Z` attribute of a CDXML element.
pub fn z_attr(n: roxmltree::Node) -> Option<i64> {
    n.attribute("Z")?.trim().parse().ok()
}

/// The figure an object with drawing order `z` is drawn under: the first
/// figure ChemDraw draws after it (a figure without a `Z` counts as drawn
/// last; an arrow Bondpaper wrote with a figure's `Z` goes under that
/// figure). `None` when no figure is drawn after it.
fn slot(d: &Doc, z: Option<i64>) -> Option<usize> {
    let z = z?;
    d.figures.iter().position(|f| f.look.z.is_none_or(|fz| fz >= z))
}

/// Arrows and symbols drawn among the figures.
pub struct Layers {
    /// Per figure, the arrows and symbols drawn just before it.
    before: Vec<(Vec<usize>, Vec<usize>)>,
    arrows: Vec<bool>,
    symbols: Vec<bool>,
}
impl Layers {
    pub fn new(d: &Doc) -> Self {
        let mut l = Self { before: vec![], arrows: vec![false; d.arrows.len()], symbols: vec![false; d.symbols.len()] };
        if !d.arrows.iter().any(|a| a.5.z.is_some()) && !d.symbols.iter().any(|s| s.z.is_some()) {
            return l;
        }
        l.before = vec![(vec![], vec![]); d.figures.len()];
        for (i, a) in d.arrows.iter().enumerate() {
            if let Some(j) = slot(d, a.5.z) {
                l.before[j].0.push(i);
                l.arrows[i] = true
            }
        }
        for (i, s) in d.symbols.iter().enumerate() {
            if let Some(j) = slot(d, s.z) {
                l.before[j].1.push(i);
                l.symbols[i] = true
            }
        }
        l
    }
    /// True when arrow `i` is drawn with the figures.
    pub fn arrow_drawn(&self, i: usize) -> bool {
        self.arrows.get(i).copied().unwrap_or(false)
    }
    /// Every figure's marks, with the arrows and symbols under it first.
    pub fn figure_marks(&self, d: &Doc) -> Vec<Mark> {
        if self.before.is_empty() {
            return d.figures.iter().flat_map(|f| f.marks()).collect();
        }
        let light = self.symbols.iter().any(|&b| b).then(|| symbol_doc(d));
        let mut out = vec![];
        for (f, (arrows, symbols)) in d.figures.iter().zip(&self.before) {
            for &i in arrows {
                out.extend(crate::fills::block_fills_of(d, &|k| k == i));
                out.extend(arrow_marks(d, i));
            }
            if let (Some(one), false) = (&light, symbols.is_empty()) {
                out.extend(symbol_marks(one, d, symbols));
            }
            out.extend(f.marks())
        }
        out
    }
    /// The symbols not drawn with the figures.
    pub fn symbols_on_top(&self, d: &Doc) -> Vec<Mark> {
        if !self.symbols.iter().any(|&b| b) {
            return crate::colors::symbol_marks(d);
        }
        let rest: Vec<usize> = (0..d.symbols.len()).filter(|&i| !self.symbols[i]).collect();
        symbol_marks(&symbol_doc(d), d, &rest)
    }
}

/// A copy of the drawing with only what symbols need to be drawn.
fn symbol_doc(d: &Doc) -> Doc {
    Doc { atoms: d.atoms.clone(), style: d.style, ..Default::default() }
}
fn symbol_marks(one: &Doc, d: &Doc, which: &[usize]) -> Vec<Mark> {
    let mut one = Doc { symbols: which.iter().filter_map(|&i| d.symbols.get(i).copied()).collect(), ..one.clone() };
    one.notes.clear();
    crate::colors::symbol_marks(&one)
}

/// Arrow `i` in its colour and line width (R7-1).
pub fn arrow_marks(d: &Doc, i: usize) -> Vec<Mark> {
    let arrow = &d.arrows[i];
    match (arrow.5.color, arrow.5.line_width) {
        (None, None) => arrow.marks(),
        (rgb, w) => arrow
            .marks()
            .into_iter()
            .map(|m| crate::colors::tint(m, rgb.unwrap_or(d.style.ink), w.unwrap_or(d.style.stroke)))
            .collect(),
    }
}

/// The figure whose written `Z` an arrow takes, so that ChemDraw and a
/// later read draw it under that figure (Bondpaper writes a figure's `Z` as
/// its id).
pub fn arrow_figure(d: &Doc, i: usize) -> Option<usize> {
    slot(d, d.arrows.get(i)?.5.z)
}

/// Pasted figures, arrows and symbols (those from `figures`, `arrows` and
/// `symbols` on) keep their drawing order among themselves above
/// everything already there: their `Z`s move past the document's, so a
/// pasted arrow goes under the pasted shape it was under, not under the
/// original.
pub fn pasted_z(d: &mut Doc, figures: usize, arrows: usize, symbols: usize) {
    let old = d.figures[..figures.min(d.figures.len())]
        .iter()
        .map(|f| f.look.z)
        .chain(d.arrows[..arrows.min(d.arrows.len())].iter().map(|a| a.5.z))
        .chain(d.symbols[..symbols.min(d.symbols.len())].iter().map(|s| s.z))
        .flatten()
        .max();
    let new = d.figures.iter().skip(figures).map(|f| f.look.z)
        .chain(d.arrows.iter().skip(arrows).map(|a| a.5.z))
        .chain(d.symbols.iter().skip(symbols).map(|s| s.z))
        .flatten()
        .min();
    let (Some(old), Some(new)) = (old, new) else { return };
    if new > old {
        return;
    }
    let shift = old.saturating_sub(new).saturating_add(1);
    let up = |z: &mut Option<i64>| {
        if let Some(v) = z {
            *v = v.saturating_add(shift)
        }
    };
    d.figures.iter_mut().skip(figures).for_each(|f| up(&mut f.look.z));
    d.arrows.iter_mut().skip(arrows).for_each(|a| up(&mut a.5.z));
    d.symbols.iter_mut().skip(symbols).for_each(|s| up(&mut s.z));
}

/// Gives the arrow element `xml` the drawing order `z`.
pub fn with_z(xml: &mut String, z: usize) {
    if let Some(at) = xml.find(" Tail3D=") {
        xml.insert_str(at, &format!(r#" Z="{z}""#))
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::model::Bond;

    #[test]
    fn only_bonds_outside_rings_draw_one_line() {
        let xml = r#"<CDXML BondLength="48"><page id="1"><fragment id="2">
            <n id="3" p="0 0"/><n id="4" p="48 0"/><n id="5" p="72 40"/><n id="6" p="96 0"/><n id="7" p="72 -40"/>
            <b id="8" B="3" E="4" Order="1.5" Display="WedgedHashBegin"/>
            <b id="9" B="4" E="5" Order="1.5"/><b id="10" B="5" E="6" Order="1.5"/>
            <b id="11" B="6" E="7" Order="1.5"/><b id="12" B="7" E="4" Order="1.5"/>
            <b id="13" B="5" E="7" Order="1.5" Display2="Dash"/>
            </fragment></page></CDXML>"#;
        let d = Doc::parse(xml, "cdxml").unwrap();
        assert!(d.bonds.iter().all(|b| b.2 == 12), "{:?}", d.bonds);
        assert_eq!(d.meta(0).one_line, Some(5));
        assert!((1..d.bonds.len()).all(|i| d.meta(i).one_line.is_none()));
        // The chain bond is drawn as a hashed wedge; ring bonds keep both lines.
        assert_eq!(drawn_kind(&d, 0, 12), 5);
        assert_eq!(drawn_kind(&d, 1, 12), 12);
        // Written back as ChemDraw wrote it, and read the same again.
        let out = d.cdxml();
        assert!(out.contains(r#"Order="1.5" Display="WedgedHashBegin""#), "{out}");
        let again = Doc::parse(&out, "cdxml").unwrap();
        assert_eq!(again.meta(0).one_line, Some(5));
        assert_eq!(again.bonds[0], Bond(0, 1, 12));
        // Bondpaper's own acyclic dashed double bond keeps its second line.
        let own = Doc { atoms: again.atoms[..2].to_vec(), bonds: vec![Bond(0, 1, 12)], ..Default::default() };
        let own = Doc::parse(&own.cdxml(), "cdxml").unwrap();
        assert_eq!(own.meta(0).one_line, None);
    }
}
