//! File ▸ Page Definition: named page layouts that decide where the drawing
//! sits on the printed page and, for the multi-column definitions, flow the
//! separate objects into rows of a fixed column width (WP-G).
//!
//! The definitions are Bondpaper's own: each fixes a horizontal placement,
//! top or centred vertical placement, an optional maximum printed width and a
//! left indent. Printing, PDF export and the canvas page outline all read them
//! through `crate::print::layout`.
use crate::{model::Doc, selection::Selection};
use emath::Vec2 as V;
use serde::{Deserialize, Serialize};

#[derive(Clone, Copy, Debug, Default, PartialEq, Eq, Serialize, Deserialize)]
pub enum PageDef {
    /// Centred on the page (the behaviour before page definitions existed).
    #[default]
    Center,
    /// Top left, at most 4 in wide.
    Tl4,
    /// Top left, indented 0.5 in, at most 3.25 in wide.
    IdTerm,
    FlushLeft,
    FlushRight,
    /// Top left, one journal column (3.25 in).
    Reaction1,
    /// Top left, two journal columns (7 in).
    Reaction2,
    /// Objects flow into left-aligned rows at most 4 in wide.
    MultiTl4,
    /// Objects flow into centred rows at most 4 in wide.
    MultiNonTl4,
    /// The document's own placement (`PrintSetup::user`, R9-5,
    /// `crate::pagedef_user`).
    UserDefined,
}

#[derive(Clone, Copy, Debug, Default, PartialEq, Eq, Serialize, Deserialize)]
pub enum HAlign {
    #[default]
    Left,
    Center,
    Right,
}

/// Placement rules of a page definition. Lengths are printed points.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Params {
    pub h: HAlign,
    pub top: bool,
    pub max_width: Option<f32>,
    pub indent: f32,
}

impl PageDef {
    pub const ALL: [PageDef; 10] = [
        PageDef::Center,
        PageDef::Tl4,
        PageDef::IdTerm,
        PageDef::FlushLeft,
        PageDef::FlushRight,
        PageDef::Reaction1,
        PageDef::Reaction2,
        PageDef::MultiTl4,
        PageDef::MultiNonTl4,
        PageDef::UserDefined,
    ];
    pub fn name(self) -> &'static str {
        match self {
            PageDef::Center => "Center",
            PageDef::Tl4 => "TL,4",
            PageDef::IdTerm => "ID Term",
            PageDef::FlushLeft => "Flush Left",
            PageDef::FlushRight => "Flush Right",
            PageDef::Reaction1 => "Reaction-1-column",
            PageDef::Reaction2 => "Reaction-2-column",
            PageDef::MultiTl4 => "Multi-Column TL,4",
            PageDef::MultiNonTl4 => "Multi-Column Non-TL,4",
            PageDef::UserDefined => "User Defined",
        }
    }
    pub fn hint(self) -> &'static str {
        match self {
            PageDef::Center => "Centred on the page",
            PageDef::Tl4 => "Top left, no wider than 4 in",
            PageDef::IdTerm => "Top left, indented 0.5 in, no wider than 3.25 in",
            PageDef::FlushLeft => "Against the top and left margins",
            PageDef::FlushRight => "Against the top and right margins",
            PageDef::Reaction1 => "Top left, one column (3.25 in)",
            PageDef::Reaction2 => "Top left, two columns (7 in)",
            PageDef::MultiTl4 => "Objects in left-aligned rows up to 4 in wide",
            PageDef::MultiNonTl4 => "Objects in centred rows up to 4 in wide",
            PageDef::UserDefined => "Your own placement, width and indent (Page Setup)",
        }
    }
    pub fn params(self) -> Params {
        let p = |h, top, max_width: Option<f32>, indent: f32| Params {
            h,
            top,
            max_width: max_width.map(|w| w * 72.),
            indent: indent * 72.,
        };
        use HAlign::*;
        match self {
            PageDef::Center => p(Center, false, None, 0.),
            PageDef::Tl4 => p(Left, true, Some(4.), 0.),
            PageDef::IdTerm => p(Left, true, Some(3.25), 0.5),
            PageDef::FlushLeft => p(Left, true, None, 0.),
            PageDef::FlushRight => p(Right, true, None, 0.),
            PageDef::Reaction1 => p(Left, true, Some(3.25), 0.),
            PageDef::Reaction2 => p(Left, true, Some(7.), 0.),
            PageDef::MultiTl4 => p(Left, true, Some(4.), 0.),
            PageDef::MultiNonTl4 => p(Center, true, Some(4.), 0.),
            // The document's own rules: `crate::pagedef_user::rules`.
            PageDef::UserDefined => p(Center, false, None, 0.),
        }
    }
    /// Row width in points and centring for the multi-column definitions.
    pub fn flow(self) -> Option<(f32, bool)> {
        match self {
            PageDef::MultiTl4 => Some((4. * 72., false)),
            PageDef::MultiNonTl4 => Some((4. * 72., true)),
            _ => None,
        }
    }
}

/// Top-level objects: each connected structure, caption, arrow and figure.
pub fn items(d: &Doc) -> Vec<Selection> {
    let n = d.atoms.len();
    let mut parent: Vec<usize> = (0..n).collect();
    fn find(p: &mut [usize], mut i: usize) -> usize {
        while p[i] != i {
            p[i] = p[p[i]];
            i = p[i]
        }
        i
    }
    for b in &d.bonds {
        if b.0 < n && b.1 < n {
            let (x, y) = (find(&mut parent, b.0), find(&mut parent, b.1));
            parent[x] = y
        }
    }
    let mut groups: Vec<(usize, Selection)> = vec![];
    for i in 0..n {
        let r = find(&mut parent, i);
        match groups.iter_mut().find(|g| g.0 == r) {
            Some(g) => g.1.atoms.push(i),
            None => groups.push((
                r,
                Selection {
                    atoms: vec![i],
                    ..Default::default()
                },
            )),
        }
    }
    let mut out: Vec<Selection> = groups.into_iter().map(|g| g.1).collect();
    out.extend((0..d.notes.len()).map(|i| Selection {
        notes: vec![i],
        ..Default::default()
    }));
    out.extend((0..d.arrows.len()).map(|i| Selection {
        arrows: vec![i],
        ..Default::default()
    }));
    out.extend((0..d.figures.len()).map(|i| Selection {
        figures: vec![i],
        ..Default::default()
    }));
    out
}

/// Flows the objects into rows at most `width` drawing units wide, keeping
/// their reading order (top to bottom, then left to right).
pub fn flow(d: &mut Doc, width: f32, centered: bool) {
    let gap = d.bond_length() * 0.75;
    let mut list: Vec<(Selection, V, V)> = items(d)
        .into_iter()
        .map(|s| {
            let (lo, hi) = s.crop(d).bounds();
            (s, lo, hi)
        })
        .filter(|(_, lo, hi)| lo.x.is_finite() && hi.x >= lo.x)
        .collect();
    if list.len() < 2 {
        return;
    }
    let (start, _) = d.bounds();
    list.sort_by(|a, b| {
        let row = |lo: V| (lo.y / (gap * 4.)).floor();
        row(a.1)
            .total_cmp(&row(b.1))
            .then(a.1.x.total_cmp(&b.1.x))
    });
    // Rows of (item, width, height).
    let mut rows: Vec<Vec<usize>> = vec![vec![]];
    let mut x = 0.;
    for (k, (_, lo, hi)) in list.iter().enumerate() {
        let w = hi.x - lo.x;
        let row = rows.last_mut().unwrap();
        if !row.is_empty() && x + gap + w > width {
            rows.push(vec![k]);
            x = w
        } else {
            x += if row.is_empty() { w } else { gap + w };
            rows.last_mut().unwrap().push(k)
        }
    }
    let mut y = start.y;
    let mut moves = vec![];
    for row in &rows {
        let row_w: f32 = row.iter().map(|&k| list[k].2.x - list[k].1.x).sum::<f32>()
            + gap * (row.len() as f32 - 1.);
        let row_h = row
            .iter()
            .map(|&k| list[k].2.y - list[k].1.y)
            .fold(0., f32::max);
        let mut x = start.x + if centered { (width - row_w).max(0.) * 0.5 } else { 0. };
        for &k in row {
            let (lo, hi) = (list[k].1, list[k].2);
            // Vertically centred in the row.
            let top = y + (row_h - (hi.y - lo.y)) * 0.5;
            moves.push((k, V::new(x, top) - lo));
            x += hi.x - lo.x + gap
        }
        y += row_h + gap
    }
    for (k, delta) in moves {
        list[k].0.map(d, |p| p + delta)
    }
}

/// Applies a page definition: records it in the page setup and, for the
/// multi-column definitions, flows the objects into rows.
pub fn apply(d: &mut Doc, def: PageDef) {
    d.print.page_def = def;
    d.print.def_stored = true;
    if def == PageDef::UserDefined {
        crate::pagedef_user::adopt_preference(d)
    }
    if let Some((width_pt, centered)) = def.flow() {
        let scale = d.style.scale.max(1e-4);
        flow(d, width_pt / scale, centered)
    }
}

impl crate::editor::Editor {
    /// File ▸ Page Definition ▸ items.
    pub fn page_definition_menu(&mut self, ui: &mut eframe::egui::Ui) {
        for def in PageDef::ALL {
            if ui
                .radio(self.doc.print.page_def == def, def.name())
                .on_hover_text(def.hint())
                .clicked()
            {
                let mut d = self.doc.clone();
                apply(&mut d, def);
                if d != self.doc {
                    self.cmds.action = Some(format!("Page Definition {}", def.name()));
                    self.change(d);
                    self.fit = true;
                }
                self.status = format!("Page definition: {}", def.name());
                ui.close_menu()
            }
        }
        // R9-5: edit the User Defined placement in Page Setup.
        ui.separator();
        if ui.button("User Defined…").on_hover_text("Set your own placement, maximum width and indent").clicked() {
            self.user_defined_page();
            ui.close_menu()
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn flush_left_and_right_place_the_drawing_against_the_margins() {
        let mut d = Doc::from_smiles("CCO").unwrap();
        let center = crate::print::layout(&d);
        d.print.page_def = PageDef::FlushLeft;
        let left = crate::print::layout(&d);
        assert_eq!(left.offset.x, 0.);
        assert_eq!(left.offset.y, 0.);
        assert!(center.offset.x > 1. && center.offset.y > 1.);
        d.print.page_def = PageDef::FlushRight;
        let right = crate::print::layout(&d);
        assert!((right.offset.x - 2. * center.offset.x).abs() < 1e-3);
        // The single-page PDF placement agrees with the multi-page one.
        let (_, k, offset) = crate::docstyle::layout(&d);
        assert!((k - right.scale).abs() < 1e-6);
        assert!((offset.x - (right.offset.x + d.style.margin)).abs() < 1e-3);
    }

    #[test]
    fn column_definitions_limit_the_printed_width() {
        let mut d = Doc::from_smiles("CCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCC").unwrap();
        d.style.scale = 1.;
        d.print.page_def = PageDef::Reaction1;
        let l = crate::print::layout(&d);
        let (lo, hi) = d.drawing_bounds();
        let printed = (hi.x - lo.x + 120.) * l.scale;
        assert!(printed <= 3.25 * 72. + 0.01, "{printed}");
        d.print.page_def = PageDef::Reaction2;
        let wide = crate::print::layout(&d).scale;
        assert!(wide > l.scale);
    }

    #[test]
    fn multi_column_flows_objects_into_rows() {
        let mut d = Doc::from_smiles("CCCC.CCCC.CCCC.CCCC.CCCC.CCCC").unwrap();
        // Put every fragment on one line first.
        let parts = items(&d);
        assert_eq!(parts.len(), 6);
        for (k, s) in parts.iter().enumerate() {
            let (lo, _) = s.crop(&d).bounds();
            let target = V::new(k as f32 * 400., 0.);
            s.map(&mut d, |p| p + target - lo);
        }
        d.style.scale = 0.5;
        apply(&mut d, PageDef::MultiTl4);
        assert_eq!(d.print.page_def, PageDef::MultiTl4);
        let width = 4. * 72. / 0.5;
        let boxes: Vec<(V, V)> = items(&d).iter().map(|s| s.crop(&d).bounds()).collect();
        let (lo, hi) = d.bounds();
        assert!(hi.x - lo.x <= width + 1e-3, "{} > {width}", hi.x - lo.x);
        // More than one row now, and no two objects overlap.
        let tops: std::collections::BTreeSet<i32> = boxes.iter().map(|b| b.0.y.round() as i32).collect();
        assert!(tops.len() > 1);
        for (i, a) in boxes.iter().enumerate() {
            for b in &boxes[i + 1..] {
                let apart = a.1.x <= b.0.x || b.1.x <= a.0.x || a.1.y <= b.0.y || b.1.y <= a.0.y;
                assert!(apart, "{a:?} {b:?}");
            }
        }
    }
}
