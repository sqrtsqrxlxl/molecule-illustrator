//! View ▸ 3D Preview (R9-6): a read-only window that shows the selected
//! structures (or the whole drawing) in 3D.
//!
//! The model is built from a copy of the drawing: nickname and formula
//! labels are expanded (`labels::expanded`), implicit hydrogens become
//! atoms, and `embed3d::clean_up` places everything in 3D, keeping the
//! configuration that wedges and hashed wedges draw. The document itself is
//! never touched. The model is rebuilt on a worker thread whenever the
//! drawing or the selection changes, so the window follows every edit.
//!
//! Display styles: wireframe, sticks, ball and stick, cylindrical bonds,
//! space filling. Balls and cylinders are lit (ambient plus diffuse light
//! from the upper left front, with a soft highlight); double and triple
//! bonds are drawn as two or three parallel sticks in the plane of their
//! neighbours; Labels shows the element symbol of every atom (R10-6). Drag
//! to rotate, scroll to zoom; Rock swings the model to and fro, Spin turns
//! it about the vertical axis.
use crate::{editor::Editor, model::*};
use eframe::egui::*;
use std::sync::mpsc;

pub type P3 = [f32; 3];
type M3 = [[f32; 3]; 3];

/// Length of one model unit (a C–C single bond) in ångström.
const UNIT_A: f32 = 1.54;
/// X–H bond length in model units (1.09 Å).
const XH: f32 = 1.09 / UNIT_A;

#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub enum Display {
    Wireframe,
    Sticks,
    #[default]
    BallAndStick,
    /// Thick lit cylinders joined by balls of the same radius.
    Cylinders,
    SpaceFilling,
}
impl Display {
    pub const ALL: [Self; 5] = [Self::Wireframe, Self::Sticks, Self::BallAndStick, Self::Cylinders, Self::SpaceFilling];
    pub fn name(self) -> &'static str {
        match self {
            Self::Wireframe => "Wireframe",
            Self::Sticks => "Sticks",
            Self::BallAndStick => "Ball and stick",
            Self::Cylinders => "Cylindrical bonds",
            Self::SpaceFilling => "Space filling",
        }
    }
}

#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub enum Motion {
    #[default]
    Still,
    Rock,
    Spin,
}

/// The embedded structures: atoms (position in bond units, element) and
/// bonds (atom indices, order).
#[derive(Clone, Debug, Default, PartialEq)]
pub struct Model {
    pub atoms: Vec<(P3, String)>,
    pub bonds: Vec<(usize, usize, f32)>,
    /// Drawing atom each model atom stands for; `None` for an added
    /// hydrogen or an atom of an expanded label.
    pub source: Vec<Option<usize>>,
}

type Job = (Doc, mpsc::Receiver<Result<Model, String>>);

pub struct Preview {
    pub open: bool,
    pub display: Display,
    pub motion: Motion,
    /// Show the element symbol of every atom.
    pub labels: bool,
    rot: M3,
    zoom: f32,
    /// Rock: time since the motion started and the angle applied so far.
    rock: (f32, f32),
    /// Drawing the shown model was built from, and the model.
    built: Option<(Doc, Result<Model, String>)>,
    job: Option<Job>,
}
impl Default for Preview {
    fn default() -> Self {
        Self {
            open: false,
            display: Display::default(),
            motion: Motion::default(),
            labels: false,
            rot: IDENTITY,
            zoom: 1.,
            rock: (0., 0.),
            built: None,
            job: None,
        }
    }
}
const IDENTITY: M3 = [[1., 0., 0.], [0., 1., 0.], [0., 0., 1.]];

// ------------------------------------------------------------ model

/// The structures the preview shows: those holding a selected atom, or the
/// whole drawing. Atoms keep their order; bonds between them are copied.
pub fn scope_doc(d: &Doc, selected: &[usize]) -> (Doc, Vec<usize>) {
    let mut ids: Vec<usize> = if selected.is_empty() {
        (0..d.atoms.len()).collect()
    } else {
        selected
            .iter()
            .filter(|&&i| i < d.atoms.len())
            .flat_map(|&i| d.component(i))
            .collect()
    };
    ids.sort_unstable();
    ids.dedup();
    let mut sub = Doc {
        style: d.style,
        ..Doc::default()
    };
    let mut local = vec![usize::MAX; d.atoms.len()];
    for (k, &i) in ids.iter().enumerate() {
        local[i] = k;
        sub.atoms.push(d.atoms[i].clone());
    }
    for b in &d.bonds {
        let (a, c) = (local[b.0], local[b.1]);
        if a != usize::MAX && c != usize::MAX {
            sub.bonds.push(Bond(a, c, b.2))
        }
    }
    (sub, ids)
}

/// Adds every implicit hydrogen as an atom, in the widest free direction of
/// its atom (in the plane: the embedder gives it its place in 3D). Returns
/// (hydrogen, its atom) pairs.
fn add_hydrogens(d: &mut Doc) -> Vec<(usize, usize)> {
    let mut added = vec![];
    let val = d.valences();
    let unit = d.bond_length().max(1.);
    let n = d.atoms.len();
    for (i, &v) in val.iter().enumerate().take(n) {
        let a = &d.atoms[i];
        if a.e == "H" || special(&a.e) || element(&a.e).is_none() {
            continue;
        }
        let h = d.hydrogens(i, v).clamp(0, 4) as usize;
        if h == 0 {
            continue;
        }
        let c = d.atoms[i].p;
        let mut taken: Vec<f32> = d
            .bonds
            .iter()
            .filter(|b| b.0 == i || b.1 == i)
            .map(|b| (d.atoms[b.0 + b.1 - i].p - c).angle())
            .collect();
        for k in 0..h {
            let t = if taken.is_empty() {
                -std::f32::consts::FRAC_PI_2 + k as f32 * std::f32::consts::TAU / h as f32
            } else {
                let mut s = taken.clone();
                s.sort_by(f32::total_cmp);
                s.push(s[0] + std::f32::consts::TAU);
                let gap = s
                    .windows(2)
                    .max_by(|x, y| (x[1] - x[0]).total_cmp(&(y[1] - y[0])))
                    .unwrap();
                (gap[0] + gap[1]) * 0.5
            };
            taken.push(t);
            let j = d.add(c + Vec2::angled(t) * unit * 0.7, "H");
            d.atoms[j].z = d.atoms[i].z;
            d.bonds.push(Bond(i, j, 1));
            added.push((j, i));
        }
    }
    added
}

/// Starting depth for the embedder. On a flat drawing, the wide ends of
/// wedges come toward the viewer (negative depth) and of hashed wedges go
/// away, as `embed3d` does; a hydrogen added at a wedged centre starts on
/// the other side, so the force field does not have to push it through the
/// centre (where it could stick on the wrong side). A small fixed jitter
/// breaks the plane.
fn start_depth(d: &mut Doc, added: &[(usize, usize)]) {
    let flat = d.atoms.iter().all(|a| a.z == 0.);
    if flat {
        for k in 0..d.bonds.len() {
            let Bond(a, b, kind) = d.bonds[k];
            let dz = 0.6 * (d.atoms[b].p - d.atoms[a].p).length();
            match kind {
                4 | 15 | 16 => d.atoms[b].z = d.atoms[a].z - dz,
                5 => d.atoms[b].z = d.atoms[a].z + dz,
                _ => {}
            }
        }
    }
    for &(h, c) in added {
        let pull: f32 = d
            .bonds
            .iter()
            .filter(|b| b.0 == c && matches!(b.2, 4 | 5 | 15 | 16))
            .map(|b| d.atoms[b.1].z - d.atoms[c].z)
            .sum();
        if pull != 0. {
            let len = (d.atoms[h].p - d.atoms[c].p).length();
            d.atoms[h].z = d.atoms[c].z - pull.signum() * 0.8 * len
        }
    }
    let unit = d.bond_length().max(1.);
    for (k, a) in d.atoms.iter_mut().enumerate() {
        let v = ((k as u64 + 1).wrapping_mul(0x9E37_79B9_7F4A_7C15) >> 40) % 1000;
        a.z += 0.15 * unit * (v as f32 / 1000. - 0.5);
        // Keep the embedder in "has depth" mode even for a zero result.
        if a.z == 0. {
            a.z = 1e-3
        }
    }
}

/// Builds the 3D model of `sub` (a copy; see `scope_doc`). `source` gives
/// the drawing atom of each of its atoms.
pub fn build(sub: Doc, source: &[usize]) -> Result<Model, String> {
    if sub.atoms.is_empty() {
        return Err("Nothing to show: draw a structure".into());
    }
    let drawn = sub.atoms.len();
    let mut d = crate::labels::expanded(&sub);
    // Expanded labels keep the drawing's atoms first.
    let kept = if d.atoms.len() >= drawn { drawn } else { 0 };
    let added = add_hydrogens(&mut d);
    start_depth(&mut d, &added);
    if d.atoms.len() > 500 {
        return Err(format!(
            "{} atoms with hydrogens: select fewer structures for the 3D preview",
            d.atoms.len()
        ));
    }
    if d.bonds.iter().any(|b| bond_order(b.2) > 0.) {
        crate::embed3d::clean_up(&mut d, &[])?;
    }
    // Bond unit: the median heavy-atom bond after embedding.
    let len = |b: &Bond| {
        let (p, q) = (&d.atoms[b.0], &d.atoms[b.1]);
        ((p.p - q.p).length_sq() + (p.z - q.z).powi(2)).sqrt()
    };
    let mut lens: Vec<f32> = d
        .bonds
        .iter()
        .filter(|b| d.atoms[b.0].e != "H" && d.atoms[b.1].e != "H" && bond_order(b.2) > 0.)
        .map(len)
        .collect();
    if lens.is_empty() {
        lens = d.bonds.iter().map(len).collect();
    }
    lens.sort_by(f32::total_cmp);
    let unit = lens.get(lens.len() / 2).copied().unwrap_or(d.bond_length()).max(1e-3);
    let mut atoms: Vec<(P3, String)> = d
        .atoms
        .iter()
        .map(|a| ([a.p.x / unit, a.p.y / unit, a.z / unit], a.e.clone()))
        .collect();
    // X–H bonds at their real, shorter length.
    for b in &d.bonds {
        for (x, h) in [(b.0, b.1), (b.1, b.0)] {
            if atoms[h].1 == "H" && atoms[x].1 != "H" && neighbours(&d, h) == 1 {
                let (p, q) = (atoms[x].0, atoms[h].0);
                let v = sub3(q, p);
                let r = norm(v).max(1e-4);
                atoms[h].0 = [p[0] + v[0] * XH / r, p[1] + v[1] * XH / r, p[2] + v[2] * XH / r];
            }
        }
    }
    // Centred on the origin.
    let n = atoms.len() as f32;
    let mut m = [0.; 3];
    for (p, _) in &atoms {
        for c in 0..3 {
            m[c] += p[c] / n
        }
    }
    for (p, _) in &mut atoms {
        for c in 0..3 {
            p[c] -= m[c]
        }
    }
    let bonds = d
        .bonds
        .iter()
        .filter(|b| bond_order(b.2) > 0.)
        .map(|b| (b.0, b.1, bond_order(b.2)))
        .collect();
    let source = (0..atoms.len())
        .map(|k| (k < kept).then(|| source.get(k).copied()).flatten())
        .collect();
    Ok(Model { atoms, bonds, source })
}
fn neighbours(d: &Doc, i: usize) -> usize {
    d.bonds.iter().filter(|b| b.0 == i || b.1 == i).count()
}

/// The model of the structures holding `selected` (all when empty).
#[cfg(test)]
pub fn model_of(d: &Doc, selected: &[usize]) -> Result<Model, String> {
    let (sub, ids) = scope_doc(d, selected);
    build(sub, &ids)
}

fn sub3(a: P3, b: P3) -> P3 {
    [a[0] - b[0], a[1] - b[1], a[2] - b[2]]
}
fn norm(a: P3) -> f32 {
    (a[0] * a[0] + a[1] * a[1] + a[2] * a[2]).sqrt()
}
/// Signed volume of the tetrahedron at `c` spanned by `a`, `b` and `d`.
#[cfg(test)]
pub fn signed_volume(c: P3, a: P3, b: P3, d: P3) -> f32 {
    let (u, v, w) = (sub3(a, c), sub3(b, c), sub3(d, c));
    u[0] * (v[1] * w[2] - v[2] * w[1]) - u[1] * (v[0] * w[2] - v[2] * w[0]) + u[2] * (v[0] * w[1] - v[1] * w[0])
}

// ------------------------------------------------------------ view

fn mul(a: &M3, b: &M3) -> M3 {
    let mut m = [[0.; 3]; 3];
    for (i, row) in m.iter_mut().enumerate() {
        for (j, x) in row.iter_mut().enumerate() {
            *x = (0..3).map(|k| a[i][k] * b[k][j]).sum()
        }
    }
    m
}
fn apply(m: &M3, p: P3) -> P3 {
    [
        m[0][0] * p[0] + m[0][1] * p[1] + m[0][2] * p[2],
        m[1][0] * p[0] + m[1][1] * p[1] + m[1][2] * p[2],
        m[2][0] * p[0] + m[2][1] * p[1] + m[2][2] * p[2],
    ]
}
/// Rotation about the screen's vertical axis.
fn rot_y(t: f32) -> M3 {
    let (s, c) = t.sin_cos();
    [[c, 0., s], [0., 1., 0.], [-s, 0., c]]
}
/// Rotation about the screen's horizontal axis.
fn rot_x(t: f32) -> M3 {
    let (s, c) = t.sin_cos();
    [[1., 0., 0.], [0., c, -s], [0., s, c]]
}

/// Ball colour of an element (the usual molecular-model colours).
pub fn atom_color(e: &str) -> Color32 {
    match e {
        "H" => Color32::from_rgb(240, 240, 240),
        "C" => Color32::from_rgb(90, 90, 90),
        "N" => Color32::from_rgb(48, 80, 248),
        "O" => Color32::from_rgb(230, 30, 30),
        "F" | "Cl" => Color32::from_rgb(40, 200, 40),
        "Br" => Color32::from_rgb(160, 40, 40),
        "I" => Color32::from_rgb(140, 0, 160),
        "S" => Color32::from_rgb(230, 200, 40),
        "P" => Color32::from_rgb(255, 128, 0),
        "B" => Color32::from_rgb(255, 170, 170),
        "Si" => Color32::from_rgb(200, 160, 120),
        _ => crate::colors::default_element_rgb(e)
            .map_or(Color32::from_rgb(200, 120, 200), |c| Color32::from_rgb(c[0], c[1], c[2])),
    }
}
/// Van der Waals radius in ångström (Bondi).
pub fn vdw(e: &str) -> f32 {
    match e {
        "H" => 1.20,
        "C" => 1.70,
        "N" => 1.55,
        "O" => 1.52,
        "F" => 1.47,
        "P" | "S" => 1.80,
        "Cl" => 1.75,
        "Br" => 1.85,
        "I" => 1.98,
        "Si" => 2.10,
        "B" => 1.92,
        _ => 1.80,
    }
}

impl Preview {
    /// Starts rebuilding when `sub` differs from what is shown. One build
    /// runs at a time: edits made meanwhile (a drag) are picked up when it
    /// finishes, so a drag never starts a thread per frame.
    fn refresh(&mut self, sub: Doc, ids: Vec<usize>, ctx: &Context) {
        if let Some((doc, rx)) = &self.job {
            match rx.try_recv() {
                Ok(m) => {
                    self.built = Some((doc.clone(), m));
                    self.job = None
                }
                // The build failed (panicked): shown as failed for this
                // drawing, not started again every frame (R9 review).
                Err(mpsc::TryRecvError::Disconnected) => {
                    self.built = Some((doc.clone(), Err("The 3D model could not be built.".into())));
                    self.job = None
                }
                Err(mpsc::TryRecvError::Empty) => {
                    ctx.request_repaint_after(std::time::Duration::from_millis(30));
                    return;
                }
            }
        }
        if self.built.as_ref().is_some_and(|b| b.0 == sub) {
            return;
        }
        let (tx, rx) = mpsc::channel();
        let copy = sub.clone();
        let repaint = ctx.clone();
        std::thread::spawn(move || {
            let m = build(copy, &ids);
            let _ = tx.send(m);
            repaint.request_repaint();
        });
        self.job = Some((sub, rx));
        ctx.request_repaint_after(std::time::Duration::from_millis(30));
    }
    /// The model shown now, if any.
    pub fn model(&self) -> Option<&Result<Model, String>> {
        self.built.as_ref().map(|b| &b.1)
    }
    pub fn busy(&self) -> bool {
        self.job.is_some()
    }
    fn reset_view(&mut self) {
        self.rot = IDENTITY;
        self.zoom = 1.;
        self.rock = (0., 0.);
    }
    /// Turns the view by a drag of (dx, dy) points.
    pub fn drag(&mut self, dx: f32, dy: f32) {
        self.rot = mul(&rot_x(-dy * 0.01), &mul(&rot_y(dx * 0.01), &self.rot));
    }
    /// Advances Rock or Spin by `dt` seconds.
    pub fn animate(&mut self, dt: f32) {
        match self.motion {
            Motion::Still => {}
            Motion::Spin => self.rot = mul(&rot_y(dt * 0.9), &self.rot),
            Motion::Rock => {
                self.rock.0 += dt;
                let want = 0.5 * (self.rock.0 * 1.6).sin();
                self.rot = mul(&rot_y(want - self.rock.1), &self.rot);
                self.rock.1 = want
            }
        }
    }
    #[cfg(test)]
    pub fn rotation(&self) -> M3 {
        self.rot
    }

    /// What the preview paints for `m` in `rect`, far to near (R10-6).
    pub fn scene(&self, m: &Model, rect: Rect) -> Vec<Prim> {
        if m.atoms.is_empty() {
            return vec![];
        }
        let pts: Vec<P3> = m.atoms.iter().map(|a| apply(&self.rot, a.0)).collect();
        let radius_of = |e: &str| match self.display {
            Display::Wireframe => 0.,
            Display::Sticks => 0.09,
            Display::BallAndStick => if e == "H" { 0.15 } else { 0.24 },
            Display::Cylinders => 0.13,
            Display::SpaceFilling => vdw(e) / UNIT_A,
        };
        let extent = m
            .atoms
            .iter()
            .zip(&pts)
            .map(|(a, p)| (p[0] * p[0] + p[1] * p[1]).sqrt() + radius_of(&a.1))
            .fold(0.6, f32::max);
        let scale = rect.size().min_elem() * 0.45 / extent * self.zoom;
        let at = |p: P3| rect.center() + vec2(p[0], p[1]) * scale;
        let stick = match self.display {
            Display::Wireframe => 1.5,
            Display::Sticks => 0.18 * scale,
            Display::BallAndStick => 0.08 * scale,
            Display::Cylinders => 0.26 * scale,
            Display::SpaceFilling => 0.,
        }
        .max(1.);
        let lit = matches!(self.display, Display::BallAndStick | Display::Cylinders);
        let mut degree = vec![0usize; m.atoms.len()];
        for b in &m.bonds {
            degree[b.0] += 1;
            degree[b.1] += 1;
        }
        // Painter's order: far first (depth grows away from the viewer).
        let mut items: Vec<(f32, Prim)> = vec![];
        for (i, p) in pts.iter().enumerate() {
            let e = &m.atoms[i].1;
            let c = at(*p);
            let color = atom_color(e);
            let ball = match self.display {
                Display::Wireframe => (degree[i] == 0).then_some((2.5, false, false)),
                Display::Sticks => Some((stick * 0.5, false, false)),
                Display::Cylinders if degree[i] > 0 => Some((stick * 0.5, true, false)),
                Display::Cylinders => Some((0.24 * scale, true, true)),
                _ => Some((radius_of(e) * scale, true, true)),
            };
            if let Some((r, lit, outline)) = ball {
                items.push((p[2], Prim::Ball { c, r, color, lit, outline, atom: i }))
            }
            if self.labels {
                // On a ball the symbol sits on it in a contrasting colour;
                // on a line drawing it gets a backdrop, as a 2D label.
                let on_ball = matches!(self.display, Display::BallAndStick | Display::SpaceFilling)
                    || (self.display == Display::Cylinders && degree[i] == 0);
                let lum = 0.299 * color.r() as f32 + 0.587 * color.g() as f32 + 0.114 * color.b() as f32;
                let (text_color, backdrop) = if on_ball {
                    (if lum > 150. { Color32::BLACK } else { Color32::WHITE }, None)
                } else {
                    (Color32::from_gray(20), Some(BACKGROUND))
                };
                items.push((
                    p[2] - 1e-3,
                    Prim::Label {
                        at: c,
                        text: e.clone(),
                        size: (0.32 * scale).clamp(9., 18.),
                        color: text_color,
                        backdrop,
                        atom: i,
                    },
                ))
            }
        }
        if self.display != Display::SpaceFilling {
            let dirs = offset_dirs(m);
            for (k, b) in m.bonds.iter().enumerate() {
                let (pa, pb) = (pts[b.0], pts[b.1]);
                let axis = sub3(pb, pa);
                let len = norm(axis).max(1e-6);
                let u = [axis[0] / len, axis[1] / len, axis[2] / len];
                let n = sticks_of(b.2);
                // The plane of the neighbours, turned with the view; a bond
                // without one (acetylene) spreads across the screen.
                let d = dirs[k].map(|d| apply(&self.rot, d)).unwrap_or_else(|| {
                    let c = cross(u, [0., 0., 1.]);
                    let l = norm(c);
                    if l > 1e-4 { [c[0] / l, c[1] / l, c[2] / l] } else { [1., 0., 0.] }
                });
                let gap = if self.display == Display::Cylinders { 0.17 } else { 0.2 };
                let w = if n > 1 && self.display != Display::Wireframe { stick.min(0.6 * gap * scale).max(1.) } else { stick };
                let colors = [atom_color(&m.atoms[b.0].1), atom_color(&m.atoms[b.1].1)];
                for s in 0..n {
                    let off = (s as f32 - (n - 1) as f32 * 0.5) * gap;
                    let shift = |p: P3| [p[0] + d[0] * off, p[1] + d[1] * off, p[2] + d[2] * off];
                    // The second line of an aromatic bond is thinner.
                    let w = if (b.2 - 1.5).abs() < 0.01 && s == 1 { (w * 0.6).max(1.) } else { w };
                    // Bonds just behind the atoms they join.
                    items.push((
                        (pa[2] + pb[2]) * 0.5 + 0.01,
                        Prim::Stick { a: at(shift(pa)), b: at(shift(pb)), axis: u, w, colors, lit, bond: k },
                    ))
                }
            }
        }
        items.sort_by(|a, b| b.0.total_cmp(&a.0));
        items.into_iter().map(|(_, p)| p).collect()
    }

    fn paint(&self, m: &Model, painter: &Painter, rect: Rect) {
        painter.rect_filled(rect, 4., BACKGROUND);
        let clip = painter.with_clip_rect(rect);
        let outline = Color32::from_gray(40);
        for p in self.scene(m, rect) {
            match p {
                Prim::Stick { a, b, axis, w, colors, lit, .. } => {
                    let mid = a.lerp(b, 0.5);
                    if self.display != Display::Wireframe {
                        clip.line_segment([a, b], Stroke::new(w + 1.5, outline));
                    }
                    if lit {
                        clip.add(Shape::mesh(cylinder_mesh(a, mid, axis, w, colors[0])));
                        clip.add(Shape::mesh(cylinder_mesh(mid, b, axis, w, colors[1])));
                    } else {
                        clip.line_segment([a, mid], Stroke::new(w, colors[0]));
                        clip.line_segment([mid, b], Stroke::new(w, colors[1]));
                    }
                }
                Prim::Ball { c, r, color, lit, outline: edge, .. } => {
                    if lit {
                        clip.add(Shape::mesh(sphere_mesh(c, r, color)));
                    } else {
                        clip.circle_filled(c, r, color);
                    }
                    if edge {
                        clip.circle_stroke(c, r, Stroke::new(1., outline));
                    }
                }
                Prim::Label { at, text, size, color, backdrop, .. } => {
                    let font = FontId::proportional(size);
                    if let Some(bg) = backdrop {
                        let galley = clip.layout_no_wrap(text.clone(), font.clone(), color);
                        let r = Rect::from_center_size(at, galley.size() + vec2(2., 0.));
                        clip.rect_filled(r, 2., bg);
                    }
                    clip.text(at, Align2::CENTER_CENTER, text, font, color);
                }
            }
        }
    }
}

const BACKGROUND: Color32 = Color32::from_rgb(250, 251, 253);

/// One thing the preview paints, in screen points.
#[derive(Clone, Debug, PartialEq)]
pub enum Prim {
    /// One stick of bond `bond` (a double bond has two): the half at `a`
    /// in `colors[0]`, the half at `b` in `colors[1]`. `axis` is the bond
    /// direction in view space (for the lighting).
    Stick { a: Pos2, b: Pos2, axis: P3, w: f32, colors: [Color32; 2], lit: bool, bond: usize },
    Ball { c: Pos2, r: f32, color: Color32, lit: bool, outline: bool, atom: usize },
    Label { at: Pos2, text: String, size: f32, color: Color32, backdrop: Option<Color32>, atom: usize },
}

/// Number of parallel sticks of a bond of `order`: aromatic 1.5 gives two.
pub fn sticks_of(order: f32) -> usize {
    if (order - 1.5).abs() < 0.01 {
        2
    } else {
        order.round().clamp(1., 4.) as usize
    }
}

fn cross(a: P3, b: P3) -> P3 {
    [a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]]
}
fn dot(a: P3, b: P3) -> f32 {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}
fn unit(a: P3) -> Option<P3> {
    let l = norm(a);
    (l > 1e-4).then(|| [a[0] / l, a[1] / l, a[2] / l])
}

/// For each bond drawn with more than one stick: the unit direction (in
/// model space) across the bond, in the plane of the bond and a neighbour
/// (a heavy one first). `None` for single bonds and for bonds whose
/// neighbours all lie on, or within about 15° of, the bond's line.
pub fn offset_dirs(m: &Model) -> Vec<Option<P3>> {
    let mut adj = vec![vec![]; m.atoms.len()];
    for b in &m.bonds {
        adj[b.0].push(b.1);
        adj[b.1].push(b.0);
    }
    m.bonds
        .iter()
        .map(|&(a, b, order)| {
            if sticks_of(order) < 2 {
                return None;
            }
            let u = unit(sub3(m.atoms[b].0, m.atoms[a].0))?;
            let mut cands: Vec<(usize, usize)> = adj[a]
                .iter()
                .map(|&c| (a, c))
                .chain(adj[b].iter().map(|&c| (b, c)))
                .filter(|&(_, c)| c != a && c != b)
                .collect();
            cands.sort_by_key(|&(_, c)| m.atoms[c].1 == "H");
            cands.into_iter().find_map(|(x, c)| {
                let w = sub3(m.atoms[c].0, m.atoms[x].0);
                let along = dot(w, u);
                let across = [w[0] - along * u[0], w[1] - along * u[1], w[2] - along * u[2]];
                // A neighbour within ~15° of the bond's line gives no plane.
                (norm(across) > 0.25 * norm(w)).then(|| unit(across)).flatten()
            })
        })
        .collect()
}

/// Direction toward the light, in view space (x right, y down, depth away
/// from the viewer): upper left, in front.
const LIGHT: P3 = [-0.4512, -0.5514, -0.7018];
const AMBIENT: f32 = 0.38;
const DIFFUSE: f32 = 0.72;

/// The colour of a surface of colour `base` whose outward normal (view
/// space) is `n`: ambient plus diffuse light, and a soft highlight.
pub fn shade(base: Color32, n: P3) -> Color32 {
    let lambert = dot(n, LIGHT).max(0.);
    let f = AMBIENT + DIFFUSE * lambert;
    // Blinn highlight; the viewer looks along +depth.
    let h = unit([LIGHT[0], LIGHT[1], LIGHT[2] - 1.]).unwrap_or(LIGHT);
    let spec = 0.35 * dot(n, h).max(0.).powi(24);
    let ch = |c: u8| ((c as f32 * f) * (1. - spec) + 255. * spec).clamp(0., 255.) as u8;
    Color32::from_rgb(ch(base.r()), ch(base.g()), ch(base.b()))
}

/// A lit ball: rings from the point facing the viewer out to the rim, each
/// vertex coloured by `shade` with the sphere's normal there.
pub fn sphere_mesh(c: Pos2, r: f32, color: Color32) -> Mesh {
    let mut mesh = Mesh::default();
    let rings = 8u32;
    let seg = ((r * 0.8) as u32).clamp(12, 40);
    mesh.colored_vertex(c, shade(color, [0., 0., -1.]));
    for j in 1..=rings {
        let s = (j as f32 / rings as f32 * std::f32::consts::FRAC_PI_2).sin();
        let z = -(1. - s * s).max(0.).sqrt();
        for k in 0..seg {
            let t = k as f32 / seg as f32 * std::f32::consts::TAU;
            let (sn, cs) = t.sin_cos();
            mesh.colored_vertex(c + vec2(cs, sn) * r * s, shade(color, [s * cs, s * sn, z]));
        }
    }
    for k in 0..seg {
        mesh.add_triangle(0, 1 + k, 1 + (k + 1) % seg);
    }
    for j in 1..rings {
        let (inner, outer) = (1 + (j - 1) * seg, 1 + j * seg);
        for k in 0..seg {
            let k1 = (k + 1) % seg;
            mesh.add_triangle(inner + k, outer + k, outer + k1);
            mesh.add_triangle(inner + k, outer + k1, inner + k1);
        }
    }
    mesh
}

/// A lit stick from `a` to `b` (screen), `w` wide: a strip across its
/// width, coloured by the cylinder's normal at each point across.
pub fn cylinder_mesh(a: Pos2, b: Pos2, axis: P3, w: f32, color: Color32) -> Mesh {
    let mut mesh = Mesh::default();
    let along = b - a;
    if along.length() < 0.5 {
        return mesh;
    }
    let perp = along.normalized().rot90();
    // Across the cylinder in view space, as seen on screen, and the
    // direction facing the viewer.
    let side = [perp.x, perp.y, 0.];
    let e1 = unit(sub3(side, scale3(axis, dot(side, axis)))).unwrap_or(side);
    let view = [0., 0., -1.];
    let v = sub3(sub3(view, scale3(axis, dot(view, axis))), scale3(e1, dot(view, e1)));
    let v = unit(v).unwrap_or(view);
    let steps = 8u32;
    for i in 0..=steps {
        let s = i as f32 / steps as f32 * 2. - 1.;
        let n = unit([
            s * e1[0] + (1. - s * s).sqrt() * v[0],
            s * e1[1] + (1. - s * s).sqrt() * v[1],
            s * e1[2] + (1. - s * s).sqrt() * v[2],
        ])
        .unwrap_or(v);
        let col = shade(color, n);
        let o = perp * s * w * 0.5;
        mesh.colored_vertex(a + o, col);
        mesh.colored_vertex(b + o, col);
    }
    for i in 0..steps {
        let (p, q) = (2 * i, 2 * i + 2);
        mesh.add_triangle(p, p + 1, q + 1);
        mesh.add_triangle(p, q + 1, q);
    }
    mesh
}
fn scale3(a: P3, k: f32) -> P3 {
    [a[0] * k, a[1] * k, a[2] * k]
}

/// The View-menu row: View ▸ 3D Preview after the Analysis Window row.
pub fn menu_extras(menu: crate::commands::Menu, v: &mut Vec<crate::menus::Item>) {
    use crate::{commands::Cmd, menus::Item};
    if menu == crate::commands::Menu::View {
        let at = v
            .iter()
            .position(|it| matches!(it, Item::Cmd(Cmd::AnalysisPanel)))
            .map_or(v.len(), |i| i + 1);
        v.insert(at, Item::Cmd(Cmd::Preview3d))
    }
}

impl Editor {
    /// The 3D Preview window (open from View ▸ 3D Preview).
    pub fn preview3d_ui(&mut self, ctx: &Context) {
        if !self.preview3d.open {
            return;
        }
        let (sub, ids) = scope_doc(&self.doc, &self.selection.atoms);
        let whole = self.selection.atoms.is_empty();
        let pv = &mut self.preview3d;
        pv.refresh(sub, ids, ctx);
        let mut open = true;
        Window::new("3D Preview")
            .open(&mut open)
            .default_size([360., 400.])
            .min_size([240., 260.])
            .resizable(true)
            .collapsible(true)
            .show(ctx, |ui| {
                ui.horizontal_wrapped(|ui| {
                    ComboBox::from_id_salt("preview3d_display")
                        .selected_text(pv.display.name())
                        .show_ui(ui, |ui| {
                            for d in Display::ALL {
                                ui.selectable_value(&mut pv.display, d, d.name());
                            }
                        });
                    ui.selectable_value(&mut pv.motion, Motion::Still, "Still");
                    ui.selectable_value(&mut pv.motion, Motion::Rock, "Rock");
                    ui.selectable_value(&mut pv.motion, Motion::Spin, "Spin");
                    ui.checkbox(&mut pv.labels, "Labels").on_hover_text("Show the element symbol of every atom");
                    if ui.button("Reset").on_hover_text("Front view, original size").clicked() {
                        pv.reset_view()
                    }
                });
                let what = if whole { "Whole drawing" } else { "Selected structures" };
                let line = match pv.model() {
                    Some(Ok(m)) => format!("{what} • {} atoms with hydrogens", m.atoms.len()),
                    Some(Err(e)) => e.clone(),
                    None => "Building the 3D model…".into(),
                };
                ui.horizontal(|ui| {
                    ui.small(line);
                    if pv.busy() {
                        ui.spinner();
                    }
                });
                let size = ui.available_size().max(vec2(200., 200.));
                let (rect, resp) = ui.allocate_exact_size(size, Sense::drag());
                if resp.dragged() {
                    let d = resp.drag_delta();
                    pv.drag(d.x, d.y);
                }
                if resp.hovered() {
                    let s = ui.input(|i| i.smooth_scroll_delta.y);
                    if s != 0. {
                        pv.zoom = (pv.zoom * (s * 0.003).exp()).clamp(0.2, 8.);
                    }
                }
                if pv.motion != Motion::Still {
                    let dt = ui.input(|i| i.stable_dt).min(0.1);
                    pv.animate(dt);
                    ctx.request_repaint();
                }
                match pv.model() {
                    Some(Ok(m)) => pv.paint(m, ui.painter(), rect),
                    _ => {
                        ui.painter().rect_filled(rect, 4., BACKGROUND);
                    }
                }
                resp.on_hover_text("Drag to rotate, scroll to zoom. The preview never changes the drawing.");
            });
        if !open {
            self.preview3d.open = false
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// A stereocentre C with Cl lower left, Br lower right and F up, F on a
    /// wedge (`kind` 4) or hashed wedge (5); H is implicit.
    fn halomethane(kind: u8) -> (Doc, [usize; 4]) {
        let mut d = Doc::default();
        let l = d.bond_length();
        let c = d.add(vec2(0., 0.), "C");
        let cl = d.add(vec2(-0.87 * l, 0.5 * l), "Cl");
        let br = d.add(vec2(0.87 * l, 0.5 * l), "Br");
        let f = d.add(vec2(0., -l), "F");
        d.link(c, cl, 1);
        d.link(c, br, 1);
        d.link(c, f, kind);
        (d, [c, cl, br, f])
    }
    fn at(m: &Model, i: usize) -> P3 {
        m.atoms[m.source.iter().position(|s| *s == Some(i)).unwrap()].0
    }

    #[test]
    fn wedge_stereocentre_keeps_its_drawn_configuration() {
        // In the drawing, a wedge points at the viewer (depth < 0 in
        // Bondpaper's frame, y down): the expected sign of the volume
        // (C; Cl, Br, F) with F lifted toward the viewer.
        let drawn = |kind: u8| {
            let (d, [c, cl, br, f]) = halomethane(kind);
            let p = |i: usize, z: f32| [d.atoms[i].p.x, d.atoms[i].p.y, z];
            let dz = if kind == 4 { -20. } else { 20. };
            signed_volume(p(c, 0.), p(cl, 0.), p(br, 0.), p(f, dz)).signum()
        };
        assert_eq!(drawn(4), -drawn(5));
        for kind in [4u8, 5] {
            let (d, [c, cl, br, f]) = halomethane(kind);
            let m = model_of(&d, &[]).unwrap();
            // Five atoms: the implicit hydrogen is in the model.
            assert_eq!(m.atoms.len(), 5);
            let h = m.atoms.iter().position(|a| a.1 == "H").unwrap();
            let v = signed_volume(at(&m, c), at(&m, cl), at(&m, br), at(&m, f));
            assert_eq!(v.signum(), drawn(kind), "kind {kind}: {v}");
            assert!(v.abs() > 0.2, "a real tetrahedron, not a flat centre: {v}");
            // The hydrogen takes the fourth corner, opposite F.
            let vh = signed_volume(at(&m, c), at(&m, cl), at(&m, br), m.atoms[h].0);
            assert_eq!(vh.signum(), -v.signum());
            // Near-tetrahedral angles and the real X–H length.
            let ends = [at(&m, cl), at(&m, br), at(&m, f), m.atoms[h].0];
            for i in 0..4 {
                for j in i + 1..4 {
                    let (u, w) = (sub3(ends[i], at(&m, c)), sub3(ends[j], at(&m, c)));
                    let cos = (u[0] * w[0] + u[1] * w[1] + u[2] * w[2]) / (norm(u) * norm(w));
                    let deg = cos.acos().to_degrees();
                    assert!((95. ..125.).contains(&deg), "kind {kind}: angle {deg}");
                }
            }
            let r = norm(sub3(m.atoms[h].0, at(&m, c)));
            assert!((r - XH).abs() < 0.02, "C–H {r}");
        }
    }

    #[test]
    fn the_model_matches_the_cip_label_of_the_drawing() {
        // (R)- and (S)-alanine from SMILES: the drawn wedge gives opposite
        // signed volumes at the stereocentre in the 3D preview.
        let sign = |smi: &str| {
            let d = Doc::from_smiles(smi).unwrap();
            assert!(d.bonds.iter().any(|b| matches!(b.2, 4 | 5)), "{smi} has a wedge");
            let m = model_of(&d, &[]).unwrap();
            // Stereocentre: the carbon with N.
            let n = d.atoms.iter().position(|a| a.e == "N").unwrap();
            let c = d.bonds.iter().find_map(|b| (b.0 == n).then_some(b.1).or((b.1 == n).then_some(b.0))).unwrap();
            let nb: Vec<usize> = d
                .bonds
                .iter()
                .filter_map(|b| (b.0 == c).then_some(b.1).or((b.1 == c).then_some(b.0)))
                .collect();
            // N, carboxyl C, methyl C in a fixed chemical order.
            let carboxyl = *nb.iter().find(|&&j| d.bonds.iter().any(|b| (b.0 == j || b.1 == j) && b.2 == 2)).unwrap();
            let methyl = *nb.iter().find(|&&j| j != n && j != carboxyl).unwrap();
            signed_volume(at(&m, c), at(&m, n), at(&m, carboxyl), at(&m, methyl)).signum()
        };
        let l = sign("N[C@@H](C)C(=O)O");
        let d = sign("N[C@H](C)C(=O)O");
        assert_eq!(l, -d, "enantiomers give mirror-image models");
    }

    #[test]
    fn selection_scope_labels_and_hydrogens() {
        let mut d = Doc::from_smiles("CCO").unwrap();
        let far = Doc::from_smiles("N").unwrap();
        let k = d.atoms.len();
        let mut far_doc = far.clone();
        for a in &mut far_doc.atoms {
            a.p.x += 500.
        }
        for a in far_doc.atoms {
            d.atoms.push(a)
        }
        // Whole drawing: ethanol C2H6O (9) and ammonia NH3 (4).
        assert_eq!(model_of(&d, &[]).unwrap().atoms.len(), 13);
        // Selecting one atom of ammonia shows only ammonia.
        let m = model_of(&d, &[k]).unwrap();
        assert_eq!(m.atoms.len(), 4);
        assert_eq!(m.atoms.iter().filter(|a| a.1 == "H").count(), 3);
        // A nickname is expanded: OMe on benzene gives anisole C7H8O.
        let mut d = Doc::default();
        d.ring(Vec2::ZERO, 6, true);
        let j = d.add(vec2(0., -80.), "OMe");
        d.link(0, j, 1);
        let m = model_of(&d, &[]).unwrap();
        let count = |e: &str| m.atoms.iter().filter(|a| a.1 == e).count();
        assert_eq!((count("C"), count("H"), count("O")), (7, 8, 1), "{:?}", m.atoms);
        // An empty drawing explains itself.
        assert!(model_of(&Doc::default(), &[]).is_err());
        // A lone atom without bonds still shows (argon).
        assert_eq!(model_of(&Doc::from_smiles("[Ar]").unwrap(), &[]).unwrap().atoms.len(), 1);
    }

    #[test]
    fn rotation_stays_orthonormal_and_motion_moves() {
        let mut p = Preview::default();
        p.drag(40., -25.);
        p.motion = Motion::Spin;
        for _ in 0..100 {
            p.animate(0.016)
        }
        p.motion = Motion::Rock;
        for _ in 0..100 {
            p.animate(0.016)
        }
        let r = p.rotation();
        assert_ne!(r, IDENTITY);
        for i in 0..3 {
            for j in 0..3 {
                let d: f32 = (0..3).map(|k| r[i][k] * r[j][k]).sum();
                assert!((d - if i == j { 1. } else { 0. }).abs() < 1e-3);
            }
        }
        // Rock swings back: a full period returns to the start.
        let mut q = Preview { motion: Motion::Rock, ..Default::default() };
        let period = std::f32::consts::TAU / 1.6;
        for _ in 0..1000 {
            q.animate(period / 1000.)
        }
        let r = q.rotation();
        assert!((r[0][0] - 1.).abs() < 1e-2, "{r:?}");
    }

    #[test]
    fn the_window_follows_edits_and_never_changes_the_document() {
        let ctx = Context::default();
        let mut e = Editor::default();
        let (d, _) = halomethane(4);
        e.doc = d.clone();
        e.saved = d.clone();
        e.preview3d.open = true;
        let frame = |e: &mut Editor| {
            let input = RawInput {
                screen_rect: Some(Rect::from_min_size(Pos2::ZERO, vec2(1200., 800.))),
                ..Default::default()
            };
            let _ = ctx.run(input, |c| e.preview3d_ui(c));
        };
        let wait = |e: &mut Editor| {
            for _ in 0..400 {
                frame(e);
                if !e.preview3d.busy() && e.preview3d.model().is_some() {
                    return;
                }
                std::thread::sleep(std::time::Duration::from_millis(10));
            }
            panic!("the 3D model was not built");
        };
        wait(&mut e);
        assert_eq!(e.preview3d.model().unwrap().as_ref().unwrap().atoms.len(), 5);
        for display in Display::ALL {
            for labels in [false, true] {
                e.preview3d.display = display;
                e.preview3d.labels = labels;
                e.preview3d.motion = Motion::Spin;
                frame(&mut e);
            }
        }
        assert_eq!(e.doc, d, "the preview never changes the drawing");
        assert!(e.undo.is_empty());
        // An edit (Br → I) rebuilds the model.
        e.doc.atoms[2].e = "I".into();
        wait(&mut e);
        let m = e.preview3d.model().unwrap().as_ref().unwrap();
        assert!(m.atoms.iter().any(|a| a.1 == "I"));
        // View ▸ 3D Preview toggles the window and shows its state.
        assert_eq!(e.checked(crate::commands::Cmd::Preview3d), Some(true));
        assert!(e.exec(crate::commands::Cmd::Preview3d, &ctx));
        assert!(!e.preview3d.open);
        let items = crate::menus::menu_layout(&e, crate::commands::Menu::View);
        assert!(items.iter().any(|i| matches!(i, crate::menus::Item::Cmd(crate::commands::Cmd::Preview3d))));
    }

    /// R9 review: a build that fails without an answer (its thread
    /// panicked) is not started again on every frame.
    #[test]
    fn a_failed_build_is_not_restarted_every_frame() {
        let ctx = Context::default();
        let mut p = Preview::default();
        let mut d = Doc::default();
        d.add(vec2(0., 0.), "C");
        let (tx, rx) = mpsc::channel();
        drop(tx);
        p.job = Some((d.clone(), rx));
        p.refresh(d.clone(), vec![], &ctx);
        assert!(!p.busy(), "no new build for the same drawing");
        assert!(matches!(p.model(), Some(Err(_))));
        // The drawing edited: built again.
        d.add(vec2(20., 0.), "C");
        p.refresh(d, vec![], &ctx);
        assert!(p.busy());
    }

    fn sticks_of_bond(p: &Preview, m: &Model, k: usize) -> Vec<(Pos2, Pos2)> {
        let rect = Rect::from_min_size(Pos2::ZERO, vec2(400., 400.));
        p.scene(m, rect)
            .into_iter()
            .filter_map(|x| match x {
                Prim::Stick { a, b, bond, .. } if bond == k => Some((a, b)),
                _ => None,
            })
            .collect()
    }

    /// R10-6: a double bond is two parallel sticks and a triple bond three,
    /// in every style that draws bonds; space filling draws none.
    #[test]
    fn double_and_triple_bonds_are_parallel_sticks() {
        for (smi, order, want) in [("C=C", 2., 2usize), ("C#C", 3., 3), ("CC", 1., 1)] {
            let m = model_of(&Doc::from_smiles(smi).unwrap(), &[]).unwrap();
            let k = m.bonds.iter().position(|b| b.2 == order && m.atoms[b.0].1 == "C" && m.atoms[b.1].1 == "C").unwrap();
            for display in [Display::Wireframe, Display::Sticks, Display::BallAndStick, Display::Cylinders] {
                let mut p = Preview { display, ..Default::default() };
                p.drag(35., 20.);
                let s = sticks_of_bond(&p, &m, k);
                assert_eq!(s.len(), want, "{smi} {display:?}");
                // Every C–H bond is one stick.
                for (j, b) in m.bonds.iter().enumerate() {
                    if m.atoms[b.0].1 == "H" || m.atoms[b.1].1 == "H" {
                        assert_eq!(sticks_of_bond(&p, &m, j).len(), 1);
                    }
                }
                // Parallel, the same length, and apart from each other.
                for w in s.windows(2) {
                    let (u, v) = (w[0].1 - w[0].0, w[1].1 - w[1].0);
                    assert!((u.length() - v.length()).abs() < 0.5, "{smi} {display:?}");
                    assert!(u.normalized().dot(v.normalized()) > 0.999);
                    let gap = (w[1].0 - w[0].0).length();
                    assert!(gap > 3., "{smi} {display:?}: sticks {gap} apart");
                }
            }
            let p = Preview { display: Display::SpaceFilling, ..Default::default() };
            assert!(sticks_of_bond(&p, &m, k).is_empty());
        }
        // Ethylene: the second stick lies in the plane of the molecule.
        let m = model_of(&Doc::from_smiles("C=C").unwrap(), &[]).unwrap();
        let k = m.bonds.iter().position(|b| b.2 == 2.).unwrap();
        let (a, b, _) = m.bonds[k];
        let h = m.bonds.iter().find_map(|x| (x.0 == a && m.atoms[x.1].1 == "H").then_some(x.1)).unwrap();
        let normal = unit(cross(sub3(m.atoms[b].0, m.atoms[a].0), sub3(m.atoms[h].0, m.atoms[a].0))).unwrap();
        let d = offset_dirs(&m)[k].unwrap();
        assert!(dot(d, normal).abs() < 0.1, "offset {d:?} out of the plane {normal:?}");
        assert!(dot(d, unit(sub3(m.atoms[b].0, m.atoms[a].0)).unwrap()).abs() < 1e-3);
        // Acetylene is linear: no neighbour plane, the sticks spread
        // across the screen instead (checked above), whatever the view.
        let m = model_of(&Doc::from_smiles("C#C").unwrap(), &[]).unwrap();
        let k = m.bonds.iter().position(|b| b.2 == 3.).unwrap();
        assert_eq!(offset_dirs(&m)[k], None);
        assert_eq!(sticks_of(1.5), 2);
        assert_eq!(sticks_of(1.), 1);
    }

    /// R10-6: Labels shows one element symbol per atom; off, none.
    #[test]
    fn labels_toggle() {
        let m = model_of(&Doc::from_smiles("C=O").unwrap(), &[]).unwrap();
        let rect = Rect::from_min_size(Pos2::ZERO, vec2(300., 300.));
        for display in Display::ALL {
            let mut p = Preview { display, ..Default::default() };
            let labels = |p: &Preview| -> Vec<String> {
                p.scene(&m, rect)
                    .into_iter()
                    .filter_map(|x| match x {
                        Prim::Label { text, .. } => Some(text),
                        _ => None,
                    })
                    .collect()
            };
            assert!(labels(&p).is_empty(), "{display:?}");
            p.labels = true;
            let mut l = labels(&p);
            l.sort();
            assert_eq!(l, ["C", "H", "H", "O"], "{display:?}");
            p.labels = false;
            assert!(labels(&p).is_empty());
        }
        // A label is drawn just after its own atom, so nearer atoms still
        // cover it.
        let p = Preview { display: Display::BallAndStick, labels: true, ..Default::default() };
        let sc = p.scene(&m, rect);
        for (i, x) in sc.iter().enumerate() {
            if let Prim::Label { atom, .. } = x {
                assert!(matches!(&sc[i - 1], Prim::Ball { atom: a, .. } if a == atom));
            }
        }
    }

    fn lum(c: Color32) -> f32 {
        0.299 * c.r() as f32 + 0.587 * c.g() as f32 + 0.114 * c.b() as f32
    }
    fn colour_near(mesh: &Mesh, p: Pos2) -> Color32 {
        mesh.vertices.iter().min_by(|a, b| (a.pos - p).length().total_cmp(&(b.pos - p).length())).unwrap().color
    }

    /// R10-6: the side facing the light (upper left, in front) is brighter
    /// than the side away from it, on balls and on sticks.
    #[test]
    fn lighting_makes_the_facing_side_brighter() {
        let base = atom_color("C");
        assert!(lum(shade(base, LIGHT)) > lum(shade(base, [0., 0., -1.])));
        assert!(lum(shade(base, [0., 0., -1.])) > lum(shade(base, [0.45, 0.55, 0.7])));
        // Ambient light: the dark side is not black.
        assert!(lum(shade(base, [0.45, 0.55, 0.7])) >= AMBIENT * lum(base) - 1.);
        // A ball: upper left brighter than lower right, centre than rim.
        let c = pos2(100., 100.);
        let ball = sphere_mesh(c, 40., base);
        let ul = colour_near(&ball, c + vec2(-20., -20.));
        let lr = colour_near(&ball, c + vec2(20., 20.));
        assert!(lum(ul) > lum(lr) + 30., "{ul:?} {lr:?}");
        assert!(lum(colour_near(&ball, c)) > lum(colour_near(&ball, c + vec2(39., 0.))));
        assert!(ball.is_valid());
        // A horizontal stick: its upper edge is brighter than its lower.
        let stick = cylinder_mesh(pos2(0., 50.), pos2(100., 50.), [1., 0., 0.], 20., base);
        assert!(stick.is_valid());
        let top = colour_near(&stick, pos2(50., 42.));
        let bottom = colour_near(&stick, pos2(50., 58.));
        assert!(lum(top) > lum(bottom) + 20., "{top:?} {bottom:?}");
        // Lit styles: ball and stick and cylinders; sticks stay flat.
        let m = model_of(&Doc::from_smiles("CO").unwrap(), &[]).unwrap();
        let rect = Rect::from_min_size(Pos2::ZERO, vec2(300., 300.));
        for (display, lit) in [(Display::BallAndStick, true), (Display::Cylinders, true), (Display::Sticks, false)] {
            let p = Preview { display, ..Default::default() };
            for x in p.scene(&m, rect) {
                match x {
                    Prim::Stick { lit: l, .. } => assert_eq!(l, lit, "{display:?}"),
                    Prim::Ball { lit: l, .. } => assert_eq!(l, lit, "{display:?}"),
                    _ => {}
                }
            }
        }
    }
}
