//! Tables (R4-6): a grid of styled captions with per-edge borders.
//!
//! Geometry: `p` is the top-left corner, `cols` the column widths and `rows`
//! the row heights. Cell (r, c) is the caption `cells[r * ncols + c]`. Its
//! stored position is ignored: the caption is placed inside the cell rectangle
//! by its alignment and centred vertically.
//!
//! Gestures: the Table tool drags out a 2 × 2 table, and a click opens Insert
//! Table (rows × columns) or, inside a table, edits the clicked cell. With
//! the selection tools, dragging a border resizes the row or column before
//! it; the top and left borders scale every row or column proportionally;
//! dragging inside the table moves it; a double-click edits the cell.
use crate::{
    captions::{Caption, Justify},
    editor::{hit_zoom, Editor, Hit, Tool},
    figures::Pen,
    menus::{Act, Item},
    model::Doc,
    render::{Mark, BLUE},
    selection::Selection,
    style::DrawingStyle,
};
use eframe::egui::*;
use serde::{Deserialize, Serialize};
use std::cell::Cell;

/// Gap between a cell's text and its borders.
pub const PAD: f32 = 3.;
/// Smallest row height or column width.
pub const MIN_CELL: f32 = 6.;
pub const CELL_W: f32 = 64.;
pub const CELL_H: f32 = 22.;
/// Most rows or columns in one table.
pub const MAX_CELLS: usize = 64;
/// Border grab distance in screen pixels.
const GRAB: f32 = 4.;
/// Caption face flags (`crate::captions`).
const BOLD: u8 = 1;
const ITALIC: u8 = 2;

/// Which borders are drawn: the four outer edges and the inner lines.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Serialize, Deserialize)]
#[serde(default)]
pub struct Borders {
    pub top: bool,
    pub bottom: bool,
    pub left: bool,
    pub right: bool,
    /// Lines between rows.
    pub inner_h: bool,
    /// Lines between columns.
    pub inner_v: bool,
}
impl Default for Borders {
    fn default() -> Self {
        Self {
            top: true,
            bottom: true,
            left: true,
            right: true,
            inner_h: true,
            inner_v: true,
        }
    }
}
impl Borders {
    /// Compact form for CDXML: one letter per drawn border.
    pub fn code(self) -> String {
        [
            (self.top, 't'),
            (self.bottom, 'b'),
            (self.left, 'l'),
            (self.right, 'r'),
            (self.inner_h, 'h'),
            (self.inner_v, 'v'),
        ]
        .iter()
        .filter(|x| x.0)
        .map(|x| x.1)
        .collect()
    }
    pub fn from_code(s: &str) -> Self {
        Self {
            top: s.contains('t'),
            bottom: s.contains('b'),
            left: s.contains('l'),
            right: s.contains('r'),
            inner_h: s.contains('h'),
            inner_v: s.contains('v'),
        }
    }
}

/// A grid line: `Col(k)` is the vertical line left of column k (k = ncols
/// is the right edge), `Row(k)` the horizontal line above row k.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Edge {
    Col(usize),
    Row(usize),
}

#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(default)]
pub struct Table {
    /// Top-left corner.
    pub p: Vec2,
    pub cols: Vec<f32>,
    pub rows: Vec<f32>,
    /// Row-major cell captions.
    pub cells: Vec<Caption>,
    pub borders: Borders,
}
impl Default for Table {
    fn default() -> Self {
        Self::new(Vec2::ZERO, 2, 2)
    }
}
fn blank() -> Caption {
    Caption::plain(Vec2::ZERO, String::new())
}

impl Table {
    pub fn new(p: Vec2, rows: usize, cols: usize) -> Self {
        let (rows, cols) = (rows.clamp(1, MAX_CELLS), cols.clamp(1, MAX_CELLS));
        Self {
            p,
            cols: vec![CELL_W; cols],
            rows: vec![CELL_H; rows],
            cells: vec![blank(); rows * cols],
            borders: Borders::default(),
        }
    }
    /// A table of `rows` × `cols` equal cells filling the rectangle.
    pub fn spanning(lo: Vec2, size: Vec2, rows: usize, cols: usize) -> Self {
        let mut t = Self::new(lo, rows, cols);
        let w = (size.x / t.ncols() as f32).clamp(MIN_CELL, 5000.);
        let h = (size.y / t.nrows() as f32).clamp(MIN_CELL, 5000.);
        t.cols.fill(w);
        t.rows.fill(h);
        t
    }
    pub fn nrows(&self) -> usize {
        self.rows.len()
    }
    pub fn ncols(&self) -> usize {
        self.cols.len()
    }
    pub fn size(&self) -> Vec2 {
        vec2(self.cols.iter().sum(), self.rows.iter().sum())
    }
    pub fn rect(&self) -> Rect {
        Rect::from_min_size(self.p.to_pos2(), self.size())
    }
    pub fn corners(&self) -> [Vec2; 4] {
        let (a, s) = (self.p, self.size());
        [a, a + vec2(s.x, 0.), a + s, a + vec2(0., s.y)]
    }
    /// x of the line left of column `c`.
    pub fn x_at(&self, c: usize) -> f32 {
        self.p.x + self.cols[..c.min(self.ncols())].iter().sum::<f32>()
    }
    /// y of the line above row `r`.
    pub fn y_at(&self, r: usize) -> f32 {
        self.p.y + self.rows[..r.min(self.nrows())].iter().sum::<f32>()
    }
    fn index(&self, r: usize, c: usize) -> usize {
        r * self.ncols() + c
    }
    pub fn cell(&self, r: usize, c: usize) -> &Caption {
        &self.cells[self.index(r, c)]
    }
    pub fn cell_mut(&mut self, r: usize, c: usize) -> &mut Caption {
        let i = self.index(r, c);
        &mut self.cells[i]
    }
    pub fn text(&self, r: usize, c: usize) -> &str {
        &self.cell(r, c).1
    }
    pub fn cell_rect(&self, r: usize, c: usize) -> Rect {
        Rect::from_min_max(
            pos2(self.x_at(c), self.y_at(r)),
            pos2(self.x_at(c + 1), self.y_at(r + 1)),
        )
    }
    /// Row and column of the grid slot containing `q`, clamped to the table.
    pub fn slot(&self, q: Vec2) -> (usize, usize) {
        let r = (0..self.nrows()).rposition(|r| q.y >= self.y_at(r)).unwrap_or(0);
        let c = (0..self.ncols()).rposition(|c| q.x >= self.x_at(c)).unwrap_or(0);
        (r, c)
    }
    /// The grid line within `tol` of `q`, nearest first.
    pub fn edge_at(&self, q: Vec2, tol: f32) -> Option<Edge> {
        let r = self.rect();
        let mut best: Option<(f32, Edge)> = None;
        let mut consider = |d: f32, e: Edge| {
            if d <= tol && best.is_none_or(|b| d < b.0) {
                best = Some((d, e))
            }
        };
        if (r.top() - tol..=r.bottom() + tol).contains(&q.y) {
            for k in 0..=self.ncols() {
                consider((q.x - self.x_at(k)).abs(), Edge::Col(k))
            }
        }
        if (r.left() - tol..=r.right() + tol).contains(&q.x) {
            for k in 0..=self.nrows() {
                consider((q.y - self.y_at(k)).abs(), Edge::Row(k))
            }
        }
        best.map(|b| b.1)
    }
    /// The caption of cell (r, c) at its drawing position.
    pub fn placed(&self, r: usize, c: usize, style: DrawingStyle) -> Caption {
        let mut cap = self.cell(r, c).clone();
        cap.0 = Vec2::ZERO;
        let rect = self.cell_rect(r, c);
        let (b, _) = cap.layout(style);
        let x = match cap.2.align {
            Justify::Left | Justify::Justified => rect.left() + PAD,
            Justify::Center => rect.center().x,
            Justify::Right => rect.right() - PAD,
        };
        let y = rect.center().y - if b.is_finite() { b.center().y } else { 0. };
        cap.0 = vec2(x, y);
        cap
    }
    /// Size of the text of cell (r, c); zero for an empty cell.
    pub fn content(&self, r: usize, c: usize, style: DrawingStyle) -> Vec2 {
        let cap = self.cell(r, c);
        if cap.1.trim().is_empty() {
            return Vec2::ZERO;
        }
        let b = cap.layout(style).0;
        if b.is_finite() {
            b.size()
        } else {
            Vec2::ZERO
        }
    }
    /// Size To Fit Contents: each column as wide as its widest text plus
    /// padding on both sides, each row as tall as its tallest text.
    pub fn size_to_fit(&mut self, style: DrawingStyle) {
        for c in 0..self.ncols() {
            let w = (0..self.nrows()).map(|r| self.content(r, c, style).x).fold(0., f32::max);
            self.cols[c] = (w + 2. * PAD).clamp(2. * MIN_CELL, 5000.)
        }
        for r in 0..self.nrows() {
            let h = (0..self.ncols()).map(|c| self.content(r, c, style).y).fold(0., f32::max);
            self.rows[r] = (h + 2. * PAD).clamp(2. * MIN_CELL, 5000.)
        }
    }
    /// Inserts an empty row at index `at` (as tall as its neighbour).
    pub fn insert_row(&mut self, at: usize) {
        if self.nrows() >= MAX_CELLS {
            return;
        }
        let at = at.min(self.nrows());
        let h = self.rows[at.min(self.nrows() - 1)];
        self.rows.insert(at, h);
        let n = self.ncols();
        let start = at * n;
        self.cells.splice(start..start, std::iter::repeat_n(blank(), n));
    }
    /// Inserts an empty column at index `at` (as wide as its neighbour).
    pub fn insert_col(&mut self, at: usize) {
        if self.ncols() >= MAX_CELLS {
            return;
        }
        let at = at.min(self.ncols());
        let w = self.cols[at.min(self.ncols() - 1)];
        let old = self.ncols();
        for r in (0..self.nrows()).rev() {
            self.cells.insert(r * old + at, blank())
        }
        self.cols.insert(at, w);
    }
    pub fn delete_row(&mut self, r: usize) {
        if self.nrows() <= 1 || r >= self.nrows() {
            return;
        }
        let n = self.ncols();
        self.cells.drain(r * n..(r + 1) * n);
        self.rows.remove(r);
    }
    pub fn delete_col(&mut self, c: usize) {
        if self.ncols() <= 1 || c >= self.ncols() {
            return;
        }
        let n = self.ncols();
        for r in (0..self.nrows()).rev() {
            self.cells.remove(r * n + c);
        }
        self.cols.remove(c);
    }
    /// Clear Contents: empties every cell, keeping alignment and borders.
    pub fn clear(&mut self) {
        for cell in &mut self.cells {
            cell.1.clear();
            cell.2.runs.clear()
        }
    }
    pub fn set_align(&mut self, j: Justify) {
        for cell in &mut self.cells {
            cell.2.align = j
        }
    }
    /// Moves grid line `e` by `delta`. The left and top lines scale every
    /// column or row so the opposite edge stays put; other lines resize the
    /// column or row before them.
    pub fn drag_edge(&mut self, e: Edge, delta: Vec2) {
        fn scale(list: &mut [f32], start: &mut f32, d: f32) {
            let total: f32 = list.iter().sum();
            let min = MIN_CELL * list.len() as f32;
            let new = (total - d).clamp(min, 5000. * list.len() as f32);
            let f = new / total.max(1e-3);
            for v in list.iter_mut() {
                *v = (*v * f).clamp(MIN_CELL, 5000.)
            }
            *start += total - list.iter().sum::<f32>()
        }
        match e {
            Edge::Col(0) => scale(&mut self.cols, &mut self.p.x, delta.x),
            Edge::Row(0) => scale(&mut self.rows, &mut self.p.y, delta.y),
            Edge::Col(k) if k <= self.ncols() => {
                self.cols[k - 1] = (self.cols[k - 1] + delta.x).clamp(MIN_CELL, 5000.)
            }
            Edge::Row(k) if k <= self.nrows() => {
                self.rows[k - 1] = (self.rows[k - 1] + delta.y).clamp(MIN_CELL, 5000.)
            }
            _ => {}
        }
    }
    pub fn valid(&self) -> bool {
        let finite = |v: Vec2| v.is_finite() && v.abs().max_elem() < 1e6;
        let sizes = |l: &[f32]| {
            (1..=MAX_CELLS).contains(&l.len()) && l.iter().all(|v| (MIN_CELL..=5000.).contains(v))
        };
        finite(self.p)
            && sizes(&self.cols)
            && sizes(&self.rows)
            && self.cells.len() == self.ncols() * self.nrows()
            && self.cells.iter().all(|c| c.valid() && c.1.chars().count() <= 4096)
    }
    pub fn marks(&self, style: DrawingStyle) -> Vec<Mark> {
        let mut out = vec![];
        let pen = Pen {
            width: (style.stroke * 0.6).clamp(0.5, 3.),
            rgb: style.ink,
            phases: false,
            ..Pen::default()
        };
        let r = self.rect();
        let (l, t, rt, b) = (r.left(), r.top(), r.right(), r.bottom());
        let mut line = |a: Vec2, z: Vec2| out.push(Mark::Path(vec![a, z], pen));
        let bd = self.borders;
        if bd.top {
            line(vec2(l, t), vec2(rt, t))
        }
        if bd.bottom {
            line(vec2(l, b), vec2(rt, b))
        }
        if bd.left {
            line(vec2(l, t), vec2(l, b))
        }
        if bd.right {
            line(vec2(rt, t), vec2(rt, b))
        }
        if bd.inner_h {
            for k in 1..self.nrows() {
                let y = self.y_at(k);
                line(vec2(l, y), vec2(rt, y))
            }
        }
        if bd.inner_v {
            for k in 1..self.ncols() {
                let x = self.x_at(k);
                line(vec2(x, t), vec2(x, b))
            }
        }
        for row in 0..self.nrows() {
            for c in 0..self.ncols() {
                if !self.text(row, c).is_empty() {
                    out.extend(self.placed(row, c, style).layout(style).1.into_iter().map(Mark::CaptionSpan))
                }
            }
        }
        out
    }
}

impl Doc {
    /// Topmost table whose rectangle (grown by `tol`) contains `q`.
    pub fn table_at(&self, q: Vec2, tol: f32) -> Option<usize> {
        self.tables.iter().rposition(|t| t.rect().expand(tol).contains(q.to_pos2()))
    }
}

/// All table drawing marks.
pub fn marks(d: &Doc) -> Vec<Mark> {
    d.tables.iter().flat_map(|t| t.marks(d.style)).collect()
}

/// Table tool drag (part of `Editor::gesture`): on a border it resizes, else
/// it draws a 2 × 2 table filling the dragged rectangle. Clicks are handled
/// on release ([`release`]).
pub fn gesture(e: &Editor, d: &mut Doc, p: Vec2, q: Vec2) {
    let delta = q - p;
    if delta.length() < 5. {
        return;
    }
    let tol = GRAB / e.zoom.max(0.05);
    if let Some(k) = d.table_at(p, tol) {
        if let Some(edge) = d.tables[k].edge_at(p, tol) {
            d.tables[k].drag_edge(edge, delta);
            e.tables_ui.active.set(Some(k));
            return;
        }
    }
    let size = delta.abs().max(Vec2::splat(4. * MIN_CELL));
    d.tables.push(Table::spanning(p.min(q), size, 2, 2));
    e.tables_ui.active.set(Some(d.tables.len() - 1));
}

/// Selection-tool drag on a table: a border resizes, the inside moves the
/// table. None when the press is on another object or off every table.
pub fn drag(e: &Editor, p: Vec2, q: Vec2) -> Option<(Doc, Selection)> {
    if !matches!(hit_zoom(&e.doc, p, e.zoom), Hit::Empty) || e.doc.label_hit(p).is_some() {
        return None;
    }
    let tol = GRAB / e.zoom.max(0.05);
    let k = e.doc.table_at(p, tol)?;
    e.tables_ui.active.set(Some(k));
    let mut d = e.doc.clone();
    let delta = q - p;
    let t = &mut d.tables[k];
    if let Some(edge) = t.edge_at(p, tol) {
        t.drag_edge(edge, delta)
    } else if !t.rect().contains(p.to_pos2()) {
        return None;
    } else if delta.length() >= 5. {
        t.p += delta
    }
    Some((d, Selection::default()))
}

/// Erases the table under `q`.
pub fn erase(d: &mut Doc, q: Vec2) -> bool {
    match d.table_at(q, 0.) {
        Some(k) => {
            remove(d, k);
            true
        }
        None => false,
    }
}
/// Removes table `k`, keeping table annotations in step.
pub fn remove(d: &mut Doc, k: usize) {
    if k < d.tables.len() {
        d.tables.remove(k);
        crate::annotate::table_removed(d, k)
    }
}

/// A cell being edited.
#[derive(Clone, Debug, PartialEq)]
pub struct CellEdit {
    pub table: usize,
    pub r: usize,
    pub c: usize,
    pub text: String,
    pub align: Justify,
    pub bold: bool,
    pub italic: bool,
}
/// Dialog state.
#[derive(Default)]
pub struct TableState {
    /// Insert Table: position, rows, columns.
    pub insert: Option<(Vec2, usize, usize)>,
    pub cell: Option<CellEdit>,
    /// Borders dialog: table and the edited borders.
    pub borders: Option<(usize, Borders)>,
    /// Table outlined on the canvas (last one touched).
    pub active: Cell<Option<usize>>,
}

/// Context actions on a table at a point.
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum TableAct {
    EditCell,
    Borders,
    AddRowBefore,
    AddRowAfter,
    AddColBefore,
    AddColAfter,
    DeleteRow,
    DeleteCol,
    Clear,
    SizeToFit,
    Align(Justify),
    Delete,
}

/// Context menu for the table under `p`.
pub fn context_items(e: &Editor, p: Vec2) -> Vec<Item> {
    let t = e.doc.table_at(p, GRAB / e.zoom.max(0.05)).map(|k| &e.doc.tables[k]);
    let (rows, cols) = t.map_or((0, 0), |t| (t.nrows(), t.ncols()));
    let item = |text: &str, a: TableAct, enabled: bool| Item::Act {
        text: text.into(),
        act: Act::Annot(crate::annotate::AnnotAct::Table(p, a)),
        on: None,
        enabled,
    };
    let full = rows < MAX_CELLS;
    let wide = cols < MAX_CELLS;
    vec![
        item("Edit Cell…", TableAct::EditCell, true),
        item("Borders…", TableAct::Borders, true),
        Item::Sep,
        item("Add Row Before", TableAct::AddRowBefore, full),
        item("Add Row After", TableAct::AddRowAfter, full),
        item("Add Column Before", TableAct::AddColBefore, wide),
        item("Add Column After", TableAct::AddColAfter, wide),
        item("Delete Row", TableAct::DeleteRow, rows > 1),
        item("Delete Column", TableAct::DeleteCol, cols > 1),
        Item::Sep,
        item("Clear Contents", TableAct::Clear, true),
        item("Size To Fit Contents", TableAct::SizeToFit, true),
        Item::Sub(
            "Align",
            vec![
                item("Left", TableAct::Align(Justify::Left), true),
                item("Center", TableAct::Align(Justify::Center), true),
                item("Right", TableAct::Align(Justify::Right), true),
            ],
            true,
        ),
        Item::Sep,
        item("Delete Table", TableAct::Delete, true),
    ]
}

/// Table tool release: a click inside a table edits the cell, elsewhere it
/// opens Insert Table. Returns false for drags (the gesture handles them).
pub fn release(e: &mut Editor, p: Vec2, q: Vec2) -> bool {
    if e.tool != Tool::Table || (q - p).length() >= 5. {
        return false;
    }
    if let Some(k) = e.doc.table_at(p, 0.) {
        let (r, c) = e.doc.tables[k].slot(p);
        e.edit_cell(k, r, c);
    } else {
        e.tables_ui.insert = Some((p, 3, 3));
    }
    true
}
/// Selection-tool double-click on a table cell edits it.
pub fn double_click(e: &mut Editor, q: Vec2) -> bool {
    if !matches!(hit_zoom(&e.doc, q, e.zoom), Hit::Empty) {
        return false;
    }
    let Some(k) = e.doc.table_at(q, 0.) else { return false };
    let (r, c) = e.doc.tables[k].slot(q);
    e.edit_cell(k, r, c);
    true
}

/// Outlines the active table and the cell being edited.
pub fn highlight(e: &Editor, d: &Doc, painter: &Painter, o: Pos2, z: f32) {
    let screen = |r: Rect| Rect::from_min_max(o + r.min.to_vec2() * z, o + r.max.to_vec2() * z);
    if let Some(t) = e.tables_ui.active.get().and_then(|k| d.tables.get(k)) {
        if matches!(e.tool, Tool::Table | Tool::Select | Tool::Lasso) {
            painter.rect_stroke(
                screen(t.rect()).expand(3.),
                2.,
                Stroke::new(1.2, BLUE.gamma_multiply(0.5)),
                StrokeKind::Outside,
            );
        }
    }
    if let Some(c) = &e.tables_ui.cell {
        if let Some(t) = d.tables.get(c.table).filter(|t| c.r < t.nrows() && c.c < t.ncols()) {
            painter.rect_filled(screen(t.cell_rect(c.r, c.c)), 0., BLUE.gamma_multiply(0.12));
        }
    }
}

fn face_flags(cap: &Caption) -> (bool, bool) {
    let faces = cap.faces();
    let all = |f: u8| !faces.is_empty() && faces.iter().all(|x| x.flags & f != 0);
    (all(BOLD), all(ITALIC))
}

impl Editor {
    /// Opens the cell editor on cell (r, c) of table `k`.
    pub fn edit_cell(&mut self, k: usize, r: usize, c: usize) {
        let Some(t) = self.doc.tables.get(k).filter(|t| r < t.nrows() && c < t.ncols()) else {
            return;
        };
        let cap = t.cell(r, c);
        let (bold, italic) = face_flags(cap);
        self.tables_ui.active.set(Some(k));
        self.tables_ui.cell = Some(CellEdit {
            table: k,
            r,
            c,
            text: cap.1.clone(),
            align: cap.2.align,
            bold,
            italic,
        });
    }
    /// Writes the cell editor's text and style into the document.
    pub fn commit_cell(&mut self, edit: &CellEdit) {
        let mut d = self.doc.clone();
        let Some(t) = d.tables.get_mut(edit.table).filter(|t| edit.r < t.nrows() && edit.c < t.ncols()) else {
            return;
        };
        let text: String = edit.text.chars().filter(|&ch| !ch.is_control() || ch == '\n').take(4096).collect();
        let cap = t.cell_mut(edit.r, edit.c);
        cap.replace_text(text);
        cap.2.align = edit.align;
        let (bold, italic) = face_flags(cap);
        if bold != edit.bold || italic != edit.italic {
            let mut faces = cap.faces();
            for f in &mut faces {
                for (on, flag) in [(edit.bold, BOLD), (edit.italic, ITALIC)] {
                    if on {
                        f.flags |= flag
                    } else {
                        f.flags &= !flag
                    }
                }
            }
            cap.set_faces(&faces);
        }
        if d != self.doc {
            self.cmds.action = Some("Table Text".into());
            self.change(d)
        }
    }
    /// Places a new rows × cols table with its top-left corner at `at`.
    pub fn insert_table(&mut self, at: Vec2, rows: usize, cols: usize) {
        let mut d = self.doc.clone();
        d.tables.push(Table::new(at, rows, cols));
        self.tables_ui.active.set(Some(d.tables.len() - 1));
        self.cmds.action = Some("Insert Table".into());
        self.change(d)
    }
    /// Runs a table context action at point `p`.
    pub fn table_act(&mut self, p: Vec2, a: TableAct) {
        let tol = GRAB / self.zoom.max(0.05);
        let Some(k) = self.doc.table_at(p, tol) else { return };
        let (r, c) = self.doc.tables[k].slot(p);
        self.tables_ui.active.set(Some(k));
        let mut d = self.doc.clone();
        let style = d.style;
        let t = &mut d.tables[k];
        let name = match a {
            TableAct::EditCell => return self.edit_cell(k, r, c),
            TableAct::Borders => {
                self.tables_ui.borders = Some((k, t.borders));
                return;
            }
            TableAct::AddRowBefore => {
                t.insert_row(r);
                "Add Row"
            }
            TableAct::AddRowAfter => {
                t.insert_row(r + 1);
                "Add Row"
            }
            TableAct::AddColBefore => {
                t.insert_col(c);
                "Add Column"
            }
            TableAct::AddColAfter => {
                t.insert_col(c + 1);
                "Add Column"
            }
            TableAct::DeleteRow => {
                t.delete_row(r);
                "Delete Row"
            }
            TableAct::DeleteCol => {
                t.delete_col(c);
                "Delete Column"
            }
            TableAct::Clear => {
                t.clear();
                "Clear Contents"
            }
            TableAct::SizeToFit => {
                t.size_to_fit(style);
                "Size To Fit"
            }
            TableAct::Align(j) => {
                t.set_align(j);
                "Align Table"
            }
            TableAct::Delete => {
                remove(&mut d, k);
                self.tables_ui.active.set(None);
                "Delete Table"
            }
        };
        self.tables_ui.cell = None;
        self.cmds.action = Some(name.into());
        self.change(d)
    }
    /// Insert Table, cell editor and Borders windows.
    pub fn table_ui(&mut self, ctx: &Context) {
        if let Some((at, mut rows, mut cols)) = self.tables_ui.insert {
            let (mut ok, mut cancel) = (false, false);
            let mut open = true;
            Window::new("Insert Table")
                .open(&mut open)
                .collapsible(false)
                .resizable(false)
                .show(ctx, |ui| {
                    Grid::new("insert_table").num_columns(2).show(ui, |ui| {
                        ui.label("Rows");
                        ui.add(DragValue::new(&mut rows).range(1..=MAX_CELLS));
                        ui.end_row();
                        ui.label("Columns");
                        ui.add(DragValue::new(&mut cols).range(1..=MAX_CELLS));
                        ui.end_row();
                    });
                    ui.horizontal(|ui| {
                        ok = ui.button("Insert").clicked();
                        cancel = ui.button("Cancel").clicked();
                    });
                });
            self.tables_ui.insert = Some((at, rows, cols));
            if ok {
                self.tables_ui.insert = None;
                self.insert_table(at, rows, cols)
            } else if cancel || !open {
                self.tables_ui.insert = None
            }
        }
        if let Some(mut edit) = self.tables_ui.cell.clone() {
            let Some(t) = self.doc.tables.get(edit.table).filter(|t| edit.r < t.nrows() && edit.c < t.ncols()) else {
                self.tables_ui.cell = None;
                return;
            };
            let (rows, cols) = (t.nrows(), t.ncols());
            let mut open = true;
            let mut action = None;
            Window::new("Table Cell")
                .open(&mut open)
                .collapsible(false)
                .default_width(280.)
                .show(ctx, |ui| {
                    ui.label(format!("Row {}, column {}", edit.r + 1, edit.c + 1));
                    let r = ui.add(TextEdit::multiline(&mut edit.text).desired_rows(3).desired_width(260.));
                    if !r.has_focus() && !ui.ctx().wants_keyboard_input() {
                        r.request_focus()
                    }
                    ui.horizontal(|ui| {
                        ui.toggle_value(&mut edit.bold, RichText::new("B").strong());
                        ui.toggle_value(&mut edit.italic, RichText::new("I").italics());
                        ui.separator();
                        for (j, name) in [(Justify::Left, "Left"), (Justify::Center, "Center"), (Justify::Right, "Right")] {
                            ui.selectable_value(&mut edit.align, j, name);
                        }
                    });
                    ui.horizontal(|ui| {
                        if ui.button("OK").clicked() {
                            action = Some(0)
                        }
                        if ui.button("◀ Previous").clicked() {
                            action = Some(1)
                        }
                        if ui.button("Next ▶").on_hover_text("Next cell (Tab)").clicked()
                            || ui.input(|i| i.key_pressed(Key::Tab) && !i.modifiers.shift)
                        {
                            action = Some(2)
                        }
                        if ui.button("Cancel").clicked() {
                            action = Some(3)
                        }
                    });
                });
            match action {
                Some(3) => self.tables_ui.cell = None,
                Some(n) => {
                    self.commit_cell(&edit);
                    self.tables_ui.cell = None;
                    let i = edit.r * cols + edit.c;
                    let total = rows * cols;
                    let next = match n {
                        1 => Some((i + total - 1) % total),
                        2 => Some((i + 1) % total),
                        _ => None,
                    };
                    if let Some(j) = next {
                        self.edit_cell(edit.table, j / cols, j % cols)
                    }
                }
                None if !open => {
                    self.commit_cell(&edit);
                    self.tables_ui.cell = None
                }
                None => self.tables_ui.cell = Some(edit),
            }
        }
        if let Some((k, mut b)) = self.tables_ui.borders {
            let mut open = true;
            let (mut ok, mut cancel) = (false, false);
            Window::new("Table Borders")
                .open(&mut open)
                .collapsible(false)
                .resizable(false)
                .show(ctx, |ui| {
                    ui.checkbox(&mut b.top, "Top");
                    ui.checkbox(&mut b.bottom, "Bottom");
                    ui.checkbox(&mut b.left, "Left");
                    ui.checkbox(&mut b.right, "Right");
                    ui.checkbox(&mut b.inner_h, "Between rows");
                    ui.checkbox(&mut b.inner_v, "Between columns");
                    ui.horizontal(|ui| {
                        if ui.button("All").clicked() {
                            b = Borders::default()
                        }
                        if ui.button("None").clicked() {
                            b = Borders::from_code("")
                        }
                        if ui.button("Outline").clicked() {
                            b = Borders::from_code("tblr")
                        }
                    });
                    ui.horizontal(|ui| {
                        ok = ui.button("OK").clicked();
                        cancel = ui.button("Cancel").clicked();
                    });
                });
            self.tables_ui.borders = Some((k, b));
            if ok {
                self.tables_ui.borders = None;
                self.set_table_borders(k, b)
            } else if cancel || !open {
                self.tables_ui.borders = None
            }
        }
    }
    pub fn set_table_borders(&mut self, k: usize, b: Borders) {
        let mut d = self.doc.clone();
        if let Some(t) = d.tables.get_mut(k) {
            t.borders = b;
            self.cmds.action = Some("Table Borders".into());
            self.change(d)
        }
    }
}

// ------------------------------------------------------------------ CDXML

/// `<table>` elements: the cells are captions (`<t>`) tagged with their row
/// and column; widths, heights and borders are Bondpaper attributes.
pub fn cdxml(
    d: &Doc,
    next: &mut usize,
    at: &dyn Fn(Vec2) -> Vec2,
    k: f32,
    colors: &mut Vec<[u8; 3]>,
) -> Vec<String> {
    let num = crate::cdxml_doc::num;
    let list = |v: &[f32]| v.iter().map(|x| num(x * k)).collect::<Vec<_>>().join(" ");
    let mut out = vec![];
    for (ti, t) in d.tables.iter().enumerate() {
        let (a, b) = (at(t.p), at(t.p + t.size()));
        let mut s = format!(
            r#"<table id="{next}" BoundingBox="{} {} {} {}" BondpaperColumns="{}" BondpaperRows="{}" BondpaperBorders="{}">"#,
            num(a.x),
            num(a.y),
            num(b.x),
            num(b.y),
            list(&t.cols),
            list(&t.rows),
            t.borders.code()
        );
        *next += 1;
        for r in 0..t.nrows() {
            for c in 0..t.ncols() {
                let cap = t.placed(r, c, d.style);
                let q = at(cap.baseline_anchor(d.style.caption));
                let xml = cap.xml(&format!("{} {}", num(q.x), num(q.y)), *next, d.style, colors);
                *next += 1;
                s += &xml.replacen("<t ", &format!(r#"<t BondpaperCell="{r} {c}" "#), 1);
            }
        }
        s += &crate::annotate::cdxml_children(d, crate::annotate::Subject::Table(ti), next);
        s += "</table>";
        out.push(s)
    }
    out
}

/// Reads one `<table>` element.
pub fn from_cdxml(n: roxmltree::Node, scale: f32, colors: &[[u8; 3]]) -> crate::files::Result<Table> {
    let floats = |key: &str| -> Vec<f32> {
        n.attribute(key)
            .unwrap_or("")
            .split_whitespace()
            .filter_map(|v| v.parse::<f32>().ok())
            .collect()
    };
    let bb = floats("BoundingBox");
    if bb.len() != 4 {
        return Err("Table without bounds".into());
    }
    let (lo, hi) = (vec2(bb[0].min(bb[2]), bb[1].min(bb[3])), vec2(bb[0].max(bb[2]), bb[1].max(bb[3])));
    let cells: Vec<_> = n.children().filter(|c| c.has_tag_name("t")).collect();
    let spot = |c: &roxmltree::Node| -> Option<(usize, usize)> {
        let v: Vec<usize> = c.attribute("BondpaperCell")?.split_whitespace().filter_map(|x| x.parse().ok()).collect();
        (v.len() == 2).then(|| (v[0], v[1]))
    };
    let mut cols: Vec<f32> = floats("BondpaperColumns").iter().map(|v| v * scale).collect();
    let mut rows: Vec<f32> = floats("BondpaperRows").iter().map(|v| v * scale).collect();
    if cols.is_empty() || rows.is_empty() {
        // A table from another program: one row per caption line-up is
        // unknown, so the cells' positions decide the grid.
        let n_cols = cells.iter().filter_map(spot).map(|s| s.1 + 1).max().unwrap_or(1);
        let n_rows = cells.iter().filter_map(spot).map(|s| s.0 + 1).max().unwrap_or(1);
        cols = vec![(hi.x - lo.x) * scale / n_cols as f32; n_cols];
        rows = vec![(hi.y - lo.y) * scale / n_rows as f32; n_rows];
    }
    if cols.len() > MAX_CELLS || rows.len() > MAX_CELLS {
        return Err("Table too large".into());
    }
    let mut t = Table::new(lo * scale, rows.len(), cols.len());
    for (dst, src) in t.cols.iter_mut().zip(&cols) {
        *dst = src.clamp(MIN_CELL, 5000.)
    }
    for (dst, src) in t.rows.iter_mut().zip(&rows) {
        *dst = src.clamp(MIN_CELL, 5000.)
    }
    if let Some(code) = n.attribute("BondpaperBorders") {
        t.borders = Borders::from_code(code)
    }
    for c in &cells {
        let Some((r, col)) = spot(c) else { continue };
        if r < t.nrows() && col < t.ncols() {
            let mut cap = crate::captions::Caption::from_xml(*c, Vec2::ZERO, scale, colors)?;
            cap.0 = Vec2::ZERO;
            *t.cell_mut(r, col) = cap
        }
    }
    Ok(t)
}
