//! Stoichiometry grid (R4-2): Structure ▸ Analyze Stoichiometry places an
//! editable table under a reaction. One row per species of the step (the
//! reactants, then the products); the columns are molecular weight, the
//! limiting reagent, sample mass, equivalents, moles, percent by weight,
//! volume, molarity, density and the theoretical product yield.
//!
//! The grid stores only what the user typed (`RowData`) and which rows and
//! columns are hidden; every number is recomputed from the balanced step
//! (`crate::reaction`, the same `scale_for` / `amounts` arithmetic that
//! `crate::amounts` uses). Entering the limiting reagent's mass also sets
//! the arrow's amounts, so the Reaction panel agrees with the grid. The grid
//! hangs from its arrow: it moves, prints and exports with it.
use crate::{
    commands::Cmd,
    context_menu::Target,
    editor::Editor,
    files::escape,
    menus::{Act, Item},
    model::Doc,
    render::Mark,
};
use eframe::egui::{Context, Id, Key, Rect, Window};
use emath::{pos2, vec2, Vec2 as V};
use serde::{Deserialize, Serialize};

pub const STRUCTURE_MENU: &[Cmd] = &[Cmd::AnalyzeStoichiometry];

/// Grid columns, in display order.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Serialize, Deserialize, Hash)]
pub enum Col {
    Mw,
    Limiting,
    Mass,
    Equiv,
    Moles,
    Weight,
    Volume,
    Molarity,
    Density,
    Yield,
}
impl Col {
    pub const ALL: [Col; 10] = [
        Col::Mw,
        Col::Limiting,
        Col::Mass,
        Col::Equiv,
        Col::Moles,
        Col::Weight,
        Col::Volume,
        Col::Molarity,
        Col::Density,
        Col::Yield,
    ];
    pub fn title(self) -> &'static str {
        match self {
            Col::Mw => "MW",
            Col::Limiting => "Limiting",
            Col::Mass => "Mass (g)",
            Col::Equiv => "Equiv.",
            Col::Moles => "mmol",
            Col::Weight => "% wt",
            Col::Volume => "Vol. (mL)",
            Col::Molarity => "Molarity (M)",
            Col::Density => "Density (g/mL)",
            Col::Yield => "Theo. yield (g)",
        }
    }
    /// The column takes a typed value (Limiting is set by click or menu).
    pub fn editable(self) -> bool {
        matches!(self, Col::Mass | Col::Equiv | Col::Weight | Col::Molarity | Col::Density)
    }
}

/// What was typed into one row.
#[derive(Clone, Copy, Debug, Default, PartialEq, Serialize, Deserialize)]
#[serde(default)]
pub struct RowData {
    /// Sample mass in g (for a product: the mass obtained).
    pub mass: Option<f64>,
    pub equiv: Option<f64>,
    /// Percent by weight of the species in the sample (100 when empty).
    pub weight: Option<f64>,
    pub molarity: Option<f64>,
    pub density: Option<f64>,
}

#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct Grid {
    /// Index of its reaction arrow in `Doc::arrows`.
    pub arrow: usize,
    /// Top-left corner relative to the arrow's midpoint.
    pub offset: V,
    #[serde(default)]
    pub limiting: usize,
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub rows: Vec<RowData>,
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub hidden_cols: Vec<Col>,
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub hidden_rows: Vec<usize>,
}

/// Computed values of one row.
#[derive(Clone, Debug, Default, PartialEq)]
pub struct Row {
    pub formula: String,
    pub product: bool,
    pub mw: f64,
    pub limiting: bool,
    pub mass: Option<f64>,
    pub equiv: Option<f64>,
    pub mmol: Option<f64>,
    pub weight: f64,
    pub volume: Option<f64>,
    pub molarity: Option<f64>,
    pub density: Option<f64>,
    pub theo: Option<f64>,
}
impl Row {
    pub fn cell(&self, c: Col) -> String {
        let f = |v: Option<f64>, n: usize| v.map_or(String::new(), |x| format!("{x:.n$}"));
        match c {
            Col::Mw => format!("{:.2}", self.mw),
            Col::Limiting => {
                if self.limiting {
                    "Yes".into()
                } else {
                    String::new()
                }
            }
            Col::Mass => f(self.mass, 3),
            Col::Equiv => f(self.equiv, 2),
            Col::Moles => f(self.mmol, 3),
            Col::Weight => format!("{}", self.weight),
            Col::Volume => f(self.volume, 3),
            Col::Molarity => f(self.molarity, 3),
            Col::Density => f(self.density, 3),
            Col::Yield => f(self.theo, 3),
        }
    }
}

/// Reaction-step index of arrow `arrow` (None when it is no reaction arrow).
pub fn step_of(d: &Doc, arrow: usize) -> Option<usize> {
    let a = d.arrows.get(arrow)?;
    a.2.reaction()
        .then(|| d.arrows[..arrow].iter().filter(|x| x.2.reaction()).count())
}
pub fn can_analyze(d: &Doc) -> bool {
    (0..d.arrows.len()).any(|i| step_of(d, i).is_some_and(|s| d.step(s).is_ok()))
}

/// Every row of grid `gi`, recomputed.
pub fn compute(d: &Doc, gi: usize) -> crate::files::Result<Vec<Row>> {
    let g = d.grids.get(gi).ok_or("No grid")?;
    let step = step_of(d, g.arrow).ok_or("The grid's arrow is not a reaction arrow")?;
    let r = d.step(step)?;
    let n = r.molecules.len();
    let data = |i: usize| g.rows.get(i).copied().unwrap_or_default();
    let lim = g.limiting.min(r.left - 1);
    let mw: Vec<f64> = r.molecules.iter().map(|m| m.analyze().mass).collect();
    let pct = |i: usize| data(i).weight.unwrap_or(100.);
    // Pure mass (g) of a typed sample mass.
    let pure = |i: usize| data(i).mass.map(|m| m * pct(i) / 100.);
    // Extent in the units of `Reaction::amounts` (mmol per coefficient).
    let extent = pure(lim).map(|g| r.scale_for(lim, g * 1000., true));
    let lim_mmol = extent.map(|x| r.amounts(lim, x, 100.).0);
    let mut out = vec![];
    for (i, &mwi) in mw.iter().enumerate().take(n) {
        let row = data(i);
        let product = i >= r.left;
        let mut x = Row {
            formula: r.molecules[i].analyze().formula(),
            product,
            mw: mwi,
            limiting: i == lim,
            weight: pct(i),
            molarity: row.molarity,
            density: row.density,
            ..Default::default()
        };
        if let (Some(ext), Some(base)) = (extent, lim_mmol) {
            let balanced = r.amounts(i, ext, 100.).0;
            if product {
                let (mmol, mg) = r.amounts(i, ext, 100.);
                x.theo = Some(mg / 1000.);
                x.mass = row.mass;
                x.mmol = Some(row.mass.map_or(mmol, |m| m * pct(i) / 100. / mwi * 1000.));
                x.equiv = Some(mmol / base);
            } else if i == lim {
                x.mass = row.mass;
                x.mmol = Some(base);
                x.equiv = Some(1.);
            } else if let Some(m) = pure(i) {
                x.mass = row.mass;
                x.mmol = Some(m / mwi * 1000.);
                x.equiv = Some(m / mwi * 1000. / base);
            } else {
                let eq = row.equiv.unwrap_or(balanced / base);
                x.equiv = Some(eq);
                x.mmol = Some(eq * base);
                x.mass = Some(eq * base * mwi / 1000. / (pct(i) / 100.));
            }
        } else if product {
            x.mass = row.mass;
        } else {
            x.mass = row.mass;
            x.equiv = row.equiv;
        }
        x.volume = match (x.mmol, row.molarity, x.mass, row.density) {
            (Some(mmol), Some(m), ..) if m > 0. && !product => Some(mmol / m),
            (_, _, Some(mass), Some(rho)) if rho > 0. => Some(mass / rho),
            _ => None,
        };
        out.push(x)
    }
    Ok(out)
}

/// Visible columns and rows.
fn visible(g: &Grid, n: usize) -> (Vec<Col>, Vec<usize>) {
    (
        Col::ALL.into_iter().filter(|c| !g.hidden_cols.contains(c)).collect(),
        (0..n).filter(|i| !g.hidden_rows.contains(i)).collect(),
    )
}
/// Drawn table: text size, column edges, row edges, columns, rows.
pub struct Layout {
    pub size: f32,
    pub xs: Vec<f32>,
    pub ys: Vec<f32>,
    pub cols: Vec<Col>,
    pub rows: Vec<usize>,
    pub cells: Vec<Vec<String>>,
}
impl Layout {
    pub fn rect(&self) -> Rect {
        Rect::from_min_max(
            pos2(self.xs[0], self.ys[0]),
            pos2(*self.xs.last().unwrap(), *self.ys.last().unwrap()),
        )
    }
}
fn anchor(d: &Doc, g: &Grid) -> Option<V> {
    d.arrows.get(g.arrow).map(|a| (a.0 + a.1) * 0.5)
}
pub fn layout(d: &Doc, gi: usize) -> Option<Layout> {
    let g = d.grids.get(gi)?;
    let origin = anchor(d, g)? + g.offset;
    let rows = compute(d, gi).ok()?;
    let (cols, shown) = visible(g, rows.len());
    let size = (d.style.caption * 0.8).max(4.);
    let mut cells = vec![std::iter::once("Compound".to_string())
        .chain(cols.iter().map(|c| c.title().to_string()))
        .collect::<Vec<_>>()];
    for &i in &shown {
        let r = &rows[i];
        cells.push(
            std::iter::once(r.formula.clone())
                .chain(cols.iter().map(|&c| r.cell(c)))
                .collect(),
        )
    }
    let mut xs = vec![origin.x];
    for k in 0..=cols.len() {
        let chars = cells.iter().map(|row| row[k].chars().count()).max().unwrap_or(1);
        let w = (chars.max(3) as f32 * 0.56 + 1.2) * size;
        xs.push(xs[k] + w)
    }
    let h = size * 1.7;
    let ys = (0..=cells.len()).map(|k| origin.y + k as f32 * h).collect();
    Some(Layout {
        size,
        xs,
        ys,
        cols,
        rows: shown,
        cells,
    })
}
pub fn marks(d: &Doc) -> Vec<Mark> {
    let mut out = vec![];
    let pen = crate::figures::Pen {
        width: (d.style.stroke * 0.6).max(0.5),
        rgb: d.style.ink,
        ..Default::default()
    };
    let ink = d.style.color();
    for gi in 0..d.grids.len() {
        let Some(l) = layout(d, gi) else { continue };
        let r = l.rect();
        for &x in &l.xs {
            out.push(Mark::Path(vec![vec2(x, r.top()), vec2(x, r.bottom())], pen))
        }
        for &y in &l.ys {
            out.push(Mark::Path(vec![vec2(r.left(), y), vec2(r.right(), y)], pen))
        }
        for (k, row) in l.cells.iter().enumerate() {
            for (c, text) in row.iter().enumerate() {
                if !text.is_empty() {
                    let at = vec2((l.xs[c] + l.xs[c + 1]) * 0.5, (l.ys[k] + l.ys[k + 1]) * 0.5);
                    out.push(Mark::Text(at, text.clone(), l.size, ink))
                }
            }
        }
    }
    out
}
/// Corners of every grid, for the drawing bounds.
pub fn corners(d: &Doc) -> Vec<V> {
    (0..d.grids.len())
        .filter_map(|gi| layout(d, gi))
        .flat_map(|l| {
            let r = l.rect();
            [r.min.to_vec2(), r.max.to_vec2()]
        })
        .collect()
}
/// The cell under `p`: grid, species row (None: header) and column (None:
/// the compound column).
pub fn cell_at(d: &Doc, p: V) -> Option<(usize, Option<usize>, Option<Col>)> {
    (0..d.grids.len()).rev().find_map(|gi| {
        let l = layout(d, gi)?;
        if !l.rect().contains(p.to_pos2()) {
            return None;
        }
        let k = l.ys.windows(2).position(|w| p.y >= w[0] && p.y <= w[1])?;
        let c = l.xs.windows(2).position(|w| p.x >= w[0] && p.x <= w[1])?;
        Some((gi, k.checked_sub(1).map(|k| l.rows[k]), c.checked_sub(1).map(|c| l.cols[c])))
    })
}

// ---------------------------------------------------------------- editing

/// Sets the typed value of a cell (None clears it). Entering the limiting
/// reagent's mass also updates the arrow's amounts (`crate::amounts`).
pub fn set_cell(d: &mut Doc, gi: usize, row: usize, col: Col, v: Option<f64>) -> crate::files::Result<()> {
    if v.is_some_and(|x| !x.is_finite() || !(0. ..=1e9).contains(&x)) {
        return Err("Enter a positive number".into());
    }
    if col == Col::Weight && v.is_some_and(|x| x <= 0. || x > 100.) {
        return Err("Percent by weight is between 0 and 100".into());
    }
    let g = d.grids.get_mut(gi).ok_or("No grid")?;
    if g.rows.len() <= row {
        g.rows.resize(row + 1, RowData::default())
    }
    let r = &mut g.rows[row];
    match col {
        Col::Mass => r.mass = v,
        Col::Equiv => r.equiv = v,
        Col::Weight => r.weight = v,
        Col::Molarity => r.molarity = v,
        Col::Density => r.density = v,
        _ => return Err("This column is calculated".into()),
    }
    sync_amounts(d, gi);
    Ok(())
}
/// The arrow's amounts follow the limiting reagent's mass.
fn sync_amounts(d: &mut Doc, gi: usize) {
    let g = d.grids[gi].clone();
    let Some(step) = step_of(d, g.arrow) else { return };
    let Ok(r) = d.step(step) else { return };
    let lim = g.limiting.min(r.left - 1);
    let Some(row) = g.rows.get(lim) else { return };
    let Some(m) = row.mass else { return };
    let pure = m * row.weight.unwrap_or(100.) / 100.;
    let q = &mut d.arrows[g.arrow].4;
    let mut new = q.clone();
    new.use_basis = true;
    new.basis = lim;
    new.basis_mass = true;
    new.extent = r.scale_for(lim, pure * 1000., true);
    if new.valid() {
        *q = new
    }
}
pub fn set_limiting(d: &mut Doc, gi: usize, row: usize) -> bool {
    let Some(g) = d.grids.get(gi) else { return false };
    let left = step_of(d, g.arrow).and_then(|s| d.step(s).ok()).map_or(0, |r| r.left);
    if row >= left {
        return false;
    }
    d.grids[gi].limiting = row;
    sync_amounts(d, gi);
    true
}
/// Places a grid under the reaction of `arrow`.
pub fn add_grid(d: &mut Doc, arrow: usize) -> crate::files::Result<usize> {
    let step = step_of(d, arrow).ok_or("Select a reaction arrow")?;
    d.step(step)?;
    if let Some(i) = d.grids.iter().position(|g| g.arrow == arrow) {
        return Ok(i);
    }
    let (groups, _) = d.step_groups(step)?;
    let mut r = Rect::NOTHING;
    for ids in &groups {
        r = r.union(crate::reaction_layout::molecule_box(d, ids))
    }
    let a = &d.arrows[arrow];
    r = r.union(Rect::from_two_pos(a.0.to_pos2(), a.1.to_pos2()));
    let len = d.bond_length().max(1.);
    let mid = (a.0 + a.1) * 0.5;
    d.grids.push(Grid {
        arrow,
        offset: vec2(r.left(), r.bottom() + 0.8 * len) - mid,
        limiting: 0,
        rows: vec![],
        hidden_cols: vec![],
        hidden_rows: vec![],
    });
    Ok(d.grids.len() - 1)
}
pub fn erase(d: &mut Doc, p: V) -> bool {
    match cell_at(d, p) {
        Some((gi, ..)) => {
            d.grids.remove(gi);
            true
        }
        None => false,
    }
}
pub fn arrows_removed(d: &mut Doc, removed: &[usize]) {
    d.grids.retain(|g| removed.binary_search(&g.arrow).is_err());
    for g in &mut d.grids {
        g.arrow -= removed.partition_point(|&r| r < g.arrow)
    }
}
pub fn arrows_permuted(d: &mut Doc, new_of_old: &[usize]) {
    for g in &mut d.grids {
        if let Some(&n) = new_of_old.get(g.arrow) {
            g.arrow = n
        }
    }
}
/// Loading: drop grids whose arrow is gone and bound the data.
pub fn sanitize(d: &mut Doc) {
    let n = d.arrows.len();
    d.grids.retain(|g| g.arrow < n && g.offset.is_finite() && g.offset.length() < 1e6 && g.rows.len() <= 64);
    for g in &mut d.grids {
        g.hidden_rows.retain(|&r| r < 64);
        g.hidden_cols.dedup();
    }
}

// ---------------------------------------------------------------- CDXML

/// A `<table>` with the grid's cells as text and its data in a private
/// attribute, so Bondpaper reads the grid back.
pub fn to_cdxml(d: &Doc, gi: usize, next: &mut usize, at: &dyn Fn(V) -> V, k: f32) -> String {
    let Some(l) = layout(d, gi) else { return String::new() };
    let r = l.rect();
    let (a, b) = (at(r.min.to_vec2()), at(r.max.to_vec2()));
    let mut g = d.grids[gi].clone();
    g.offset *= k;
    let json = serde_json::to_string(&g).unwrap_or_default();
    let mut s = format!(
        r#"<table id="{}" BoundingBox="{} {} {} {}" BondpaperStoich="{}">"#,
        *next,
        a.x,
        a.y,
        b.x,
        b.y,
        escape(&json)
    );
    *next += 1;
    for (row, cells) in l.cells.iter().enumerate() {
        for (c, text) in cells.iter().enumerate() {
            if text.is_empty() {
                continue;
            }
            let p = at(vec2((l.xs[c] + l.xs[c + 1]) * 0.5, (l.ys[row] + l.ys[row + 1]) * 0.5));
            s += &format!(
                r#"<t id="{}" p="{} {}" Justification="Center"><s font="3" size="{}">{}</s></t>"#,
                *next,
                p.x,
                p.y,
                l.size * k,
                escape(text)
            );
            *next += 1
        }
    }
    s + "</table>"
}
pub fn is_grid_xml(n: roxmltree::Node) -> bool {
    n.has_tag_name("table") && n.attribute("BondpaperStoich").is_some()
}
/// Grids from `<table BondpaperStoich>` elements, after the arrows were read.
pub fn read_cdxml(d: &mut Doc, nodes: &[roxmltree::Node], scale: f32) {
    for n in nodes {
        let Some(mut g) = n
            .attribute("BondpaperStoich")
            .and_then(|j| serde_json::from_str::<Grid>(j).ok())
        else {
            continue;
        };
        g.offset *= scale;
        if step_of(d, g.arrow).is_none() {
            // Keep the grid with the nearest reaction arrow.
            let bb: Vec<f32> = n
                .attribute("BoundingBox")
                .unwrap_or("")
                .split_whitespace()
                .filter_map(|v| v.parse().ok())
                .collect();
            if bb.len() != 4 {
                continue;
            }
            let top = vec2(bb[0], bb[1]) * scale;
            let Some(k) = (0..d.arrows.len())
                .filter(|&k| d.arrows[k].2.reaction())
                .min_by(|&x, &y| {
                    let m = |k: usize| ((d.arrows[k].0 + d.arrows[k].1) * 0.5 - top).length();
                    m(x).total_cmp(&m(y))
                })
            else {
                continue;
            };
            g.arrow = k;
            g.offset = top - (d.arrows[k].0 + d.arrows[k].1) * 0.5;
        }
        d.grids.push(g)
    }
    sanitize(d)
}

// ---------------------------------------------------------------- UI

/// Context actions on a grid.
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum GridAct {
    Edit(usize, usize, Col),
    HideRow(usize, usize),
    HideCol(usize, Col),
    ShowAll(usize),
    SetLimiting(usize, usize),
    SelectComponent(usize, usize),
    Delete(usize),
}
fn item(text: impl Into<String>, a: GridAct, enabled: bool) -> Item {
    Item::Act {
        text: text.into(),
        act: Act::Grid(a),
        on: None,
        enabled,
    }
}
/// Arrow context menu: Analyze Stoichiometry for a reaction arrow, or
/// Delete Grid when it already has one.
pub fn arrow_items(e: &Editor, arrow: usize) -> Vec<Item> {
    if step_of(&e.doc, arrow).is_none() {
        return vec![];
    }
    match e.doc.grids.iter().position(|g| g.arrow == arrow) {
        Some(gi) => vec![Item::Sep, item("Delete Stoichiometry Grid", GridAct::Delete(gi), true)],
        None => vec![Item::Sep, Item::Cmd(Cmd::AnalyzeStoichiometry)],
    }
}
/// The context menu of a grid cell (right-click on the grid).
pub fn context_items(e: &Editor, t: Target, p: V) -> Option<Vec<Item>> {
    if t != Target::Canvas {
        return None;
    }
    let (gi, row, col) = cell_at(&e.doc, p)?;
    let g = &e.doc.grids[gi];
    let rows = compute(&e.doc, gi).unwrap_or_default();
    let reactant = row.is_some_and(|r| rows.get(r).is_some_and(|x| !x.product));
    let mut v = vec![];
    if let (Some(r), Some(c)) = (row, col) {
        v.push(item(format!("Edit {}…", c.title()), GridAct::Edit(gi, r, c), c.editable()));
    }
    v.push(item("Hide Row", GridAct::HideRow(gi, row.unwrap_or(0)), row.is_some()));
    v.push(item("Hide Column", GridAct::HideCol(gi, col.unwrap_or(Col::Mw)), col.is_some()));
    v.push(item(
        "Show All",
        GridAct::ShowAll(gi),
        !g.hidden_rows.is_empty() || !g.hidden_cols.is_empty(),
    ));
    v.push(Item::Sep);
    v.push(item("Set Limiting", GridAct::SetLimiting(gi, row.unwrap_or(0)), reactant));
    v.push(item(
        "Select Reaction Component",
        GridAct::SelectComponent(gi, row.unwrap_or(0)),
        row.is_some(),
    ));
    v.push(Item::Sep);
    v.push(item("Delete Grid", GridAct::Delete(gi), true));
    Some(v)
}
#[derive(Clone)]
struct EditState {
    grid: usize,
    row: usize,
    col: Col,
    text: String,
    focus: bool,
}
const EDIT: &str = "stoich_cell_edit";
fn open_editor(ctx: &Context, d: &Doc, gi: usize, row: usize, col: Col) {
    let typed = d.grids[gi].rows.get(row).copied().unwrap_or_default();
    let v = match col {
        Col::Mass => typed.mass,
        Col::Equiv => typed.equiv,
        Col::Weight => typed.weight,
        Col::Molarity => typed.molarity,
        _ => typed.density,
    };
    let state = EditState {
        grid: gi,
        row,
        col,
        text: v.map_or(String::new(), |x| x.to_string()),
        focus: true,
    };
    ctx.data_mut(|m| m.insert_temp(Id::new(EDIT), Some(state)));
}
/// Double-click on a grid: edit a typed cell, or make a reactant limiting.
pub fn double_click(e: &mut Editor, ctx: &Context, q: V) -> bool {
    let Some((gi, Some(row), Some(col))) = cell_at(&e.doc, q) else {
        return cell_at(&e.doc, q).is_some();
    };
    if col == Col::Limiting {
        let mut d = e.doc.clone();
        if set_limiting(&mut d, gi, row) {
            e.cmds.action = Some("Set Limiting".into());
            e.change(d)
        }
    } else if col.editable() {
        open_editor(ctx, &e.doc, gi, row, col)
    }
    true
}
pub fn run(e: &mut Editor, a: GridAct, ctx: &Context) {
    let mut d = e.doc.clone();
    let name = match a {
        GridAct::Edit(gi, row, col) => return open_editor(ctx, &e.doc, gi, row, col),
        GridAct::HideRow(gi, r) => {
            d.grids[gi].hidden_rows.push(r);
            "Hide Row"
        }
        GridAct::HideCol(gi, c) => {
            d.grids[gi].hidden_cols.push(c);
            "Hide Column"
        }
        GridAct::ShowAll(gi) => {
            d.grids[gi].hidden_rows.clear();
            d.grids[gi].hidden_cols.clear();
            "Show All"
        }
        GridAct::SetLimiting(gi, r) => {
            if !set_limiting(&mut d, gi, r) {
                return;
            }
            "Set Limiting"
        }
        GridAct::SelectComponent(gi, r) => {
            let g = &e.doc.grids[gi];
            if let Some(Ok((groups, _))) = step_of(&e.doc, g.arrow).map(|s| e.doc.step_groups(s)) {
                if let Some(ids) = groups.get(r) {
                    e.tool = crate::editor::Tool::Select;
                    e.selection = Default::default();
                    e.selection.atoms = ids.clone()
                }
            }
            return;
        }
        GridAct::Delete(gi) => {
            d.grids.remove(gi);
            "Delete Grid"
        }
    };
    e.cmds.action = Some(name.into());
    e.change(d)
}
impl Editor {
    /// Structure ▸ Analyze Stoichiometry: a grid under the selected
    /// reaction (the selected arrow, the step of the selected atoms, or the
    /// first step).
    pub fn analyze_stoichiometry(&mut self) {
        let d = &self.doc;
        let steps: Vec<usize> = (0..d.arrows.len()).filter(|&i| step_of(d, i).is_some()).collect();
        let arrow = self
            .selection
            .arrows
            .iter()
            .copied()
            .find(|i| steps.contains(i))
            .or_else(|| {
                steps.iter().copied().find(|&i| {
                    step_of(d, i)
                        .and_then(|s| d.step_groups(s).ok())
                        .is_some_and(|(g, _)| g.iter().flatten().any(|a| self.selection.atoms.contains(a)))
                })
            })
            .or_else(|| steps.iter().copied().find(|&i| step_of(d, i).is_some_and(|s| d.step(s).is_ok())));
        let Some(arrow) = arrow else {
            self.status = "Draw a balanced reaction first".into();
            return;
        };
        let mut d = self.doc.clone();
        let before = d.grids.len();
        match add_grid(&mut d, arrow) {
            Ok(_) if d.grids.len() == before => self.status = "This reaction already has a stoichiometry grid".into(),
            Ok(_) => {
                self.cmds.action = Some("Analyze Stoichiometry".into());
                self.change(d);
                self.status = "Double-click a cell to enter a value".into()
            }
            Err(e) => self.status = e,
        }
    }
    /// The cell editor opened by a double-click or Edit… in the context menu.
    pub fn stoich_ui(&mut self, ctx: &Context) {
        let id = Id::new(EDIT);
        let Some(mut st) = ctx.data(|m| m.get_temp::<Option<EditState>>(id)).flatten() else {
            return;
        };
        if st.grid >= self.doc.grids.len() {
            ctx.data_mut(|m| m.remove::<Option<EditState>>(id));
            return;
        }
        let mut open = true;
        let mut done = None;
        Window::new("Stoichiometry Cell")
            .open(&mut open)
            .collapsible(false)
            .resizable(false)
            .show(ctx, |ui| {
                let formula = compute(&self.doc, st.grid)
                    .ok()
                    .and_then(|r| r.get(st.row).map(|x| x.formula.clone()))
                    .unwrap_or_default();
                ui.label(format!("{formula} · {}", st.col.title()));
                let r = ui.text_edit_singleline(&mut st.text);
                if st.focus {
                    r.request_focus();
                    st.focus = false
                }
                let enter = r.lost_focus() && ui.input(|i| i.key_pressed(Key::Enter));
                ui.horizontal(|ui| {
                    if ui.button("OK").clicked() || enter {
                        done = Some(true)
                    }
                    if ui.button("Clear").clicked() {
                        st.text.clear();
                        done = Some(true)
                    }
                    if ui.button("Cancel").clicked() || ui.input(|i| i.key_pressed(Key::Escape)) {
                        done = Some(false)
                    }
                });
                ui.small("Leave empty to use the calculated value.");
            });
        match done {
            Some(true) => {
                let text = st.text.trim().replace(',', ".");
                let v = if text.is_empty() { Ok(None) } else { text.parse::<f64>().map(Some) };
                match v {
                    Ok(v) => {
                        let mut d = self.doc.clone();
                        match set_cell(&mut d, st.grid, st.row, st.col, v) {
                            Ok(()) => {
                                self.cmds.action = Some("Edit Stoichiometry".into());
                                self.change(d);
                                ctx.data_mut(|m| m.remove::<Option<EditState>>(id));
                            }
                            Err(e) => self.status = e,
                        }
                    }
                    Err(_) => self.status = "Enter a number".into(),
                }
                if ctx.data(|m| m.get_temp::<Option<EditState>>(id)).is_some() {
                    ctx.data_mut(|m| m.insert_temp(id, Some(st)));
                }
            }
            Some(false) => ctx.data_mut(|m| m.remove::<Option<EditState>>(id)),
            None if !open => ctx.data_mut(|m| m.remove::<Option<EditState>>(id)),
            None => ctx.data_mut(|m| m.insert_temp(id, Some(st))),
        }
    }
}
