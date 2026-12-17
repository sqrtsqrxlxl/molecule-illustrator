//! 2.5D drawing (R5-4): atom z coordinates, the Structure Perspective tool,
//! Shift+Alt+Arrow 3D rotation, Object ▸ Flatten, depth shading and the
//! 3D exchange helpers (MOL z column, CDXML `xyz`, CDX 3D position through
//! `crate::cdx`).
//!
//! Coordinates: `Atom.p` is the drawn (projected) position and `Atom.z` the
//! depth in the same units, positive *away from* the viewer. With y pointing
//! down the frame (x, y, z) is right-handed, so a MOL file's (x, y, z) maps
//! to (32x, −32y, −32z): a proper rotation, which keeps handedness.
//! The projection is orthographic, so rotations are exactly reversible.
use crate::{
    editor::{hit_zoom, Editor, Hit, Tool},
    model::*,
    selection::Selection,
};
use emath::{vec2, Rect, Vec2 as V};

/// Shift+Alt+Arrow step.
pub const STEP_DEG: f32 = 12.;
/// Trackball drag: degrees per pixel of pointer travel (world units).
pub const DEG_PER_PX: f32 = 0.5;

pub type P3 = [f32; 3];
pub type M3 = [[f32; 3]; 3];

/// `serde` skip test for `Atom.z`.
pub fn flat(z: &f32) -> bool {
    *z == 0.
}

pub fn pos(d: &Doc, i: usize) -> P3 {
    let a = &d.atoms[i];
    [a.p.x, a.p.y, a.z]
}
fn put(d: &mut Doc, i: usize, v: P3) {
    let a = &mut d.atoms[i];
    a.p = vec2(v[0], v[1]);
    a.z = if v[2] == 0. { 0. } else { v[2] };
}
fn sub(a: P3, b: P3) -> P3 {
    [a[0] - b[0], a[1] - b[1], a[2] - b[2]]
}
fn add(a: P3, b: P3) -> P3 {
    [a[0] + b[0], a[1] + b[1], a[2] + b[2]]
}
fn mul(a: P3, k: f32) -> P3 {
    [a[0] * k, a[1] * k, a[2] * k]
}
fn dot(a: P3, b: P3) -> f32 {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}
fn norm(a: P3) -> f32 {
    dot(a, a).sqrt()
}
fn apply(m: &M3, v: P3) -> P3 {
    [dot(m[0], v), dot(m[1], v), dot(m[2], v)]
}

/// Right-handed rotation by `angle` (radians) about unit `axis` (Rodrigues).
pub fn axis_angle(axis: P3, angle: f32) -> M3 {
    let n = norm(axis);
    if n < 1e-9 || angle == 0. {
        return [[1., 0., 0.], [0., 1., 0.], [0., 0., 1.]];
    }
    let [x, y, z] = mul(axis, 1. / n);
    let (s, c) = angle.sin_cos();
    let t = 1. - c;
    [
        [t * x * x + c, t * x * y - s * z, t * x * z + s * y],
        [t * x * y + s * z, t * y * y + c, t * y * z - s * x],
        [t * x * z - s * y, t * y * z + s * x, t * z * z + c],
    ]
}
/// Rotation about the screen X axis (Shift+Alt+Up is −12°: the front tips up).
pub fn rot_x(deg: f32) -> M3 {
    axis_angle([1., 0., 0.], deg.to_radians())
}
/// Rotation about the screen Y axis (Shift+Alt+Left is +12°: the front turns left).
pub fn rot_y(deg: f32) -> M3 {
    axis_angle([0., 1., 0.], deg.to_radians())
}

/// Mean 3D position of `ids`.
pub fn centre(d: &Doc, ids: &[usize]) -> P3 {
    let mut c = [0.; 3];
    for &i in ids {
        c = add(c, pos(d, i))
    }
    mul(c, 1. / ids.len().max(1) as f32)
}

fn wedge(k: u8) -> bool {
    matches!(k, 4 | 15 | 16)
}

/// Gives the wide end of a flat wedge or hashed wedge the depth it stands
/// for (wedge toward the viewer, hash away), so that turning the structure
/// in 3D keeps its configuration. Only bonds with both ends in `ids`.
fn lift(d: &mut Doc, ids: &[usize]) {
    for k in 0..d.bonds.len() {
        let Bond(a, b, kind) = d.bonds[k];
        if !(wedge(kind) || kind == 5) || !ids.contains(&a) || !ids.contains(&b) {
            continue;
        }
        let (za, zb) = (d.atoms[a].z, d.atoms[b].z);
        if (zb - za).abs() > 1e-3 {
            continue;
        }
        let dz = 0.5 * (d.atoms[b].p - d.atoms[a].p).length();
        d.atoms[b].z = za + if wedge(kind) { -dz } else { dz };
    }
}
/// Wedges whose wide end now lies behind the narrow end become hashed
/// wedges and the other way round.
pub fn fix_wedges(d: &mut Doc, ids: &[usize]) {
    for bond in &mut d.bonds {
        let Bond(a, b, kind) = *bond;
        if !ids.contains(&a) || !ids.contains(&b) {
            continue;
        }
        let dz = d.atoms[b].z - d.atoms[a].z;
        if wedge(kind) && dz > 1e-3 {
            bond.2 = 5
        } else if kind == 5 && dz < -1e-3 {
            bond.2 = 4
        }
    }
}

/// Rotates atoms `ids` by `m` about `c` (wedges lifted first, then matched
/// to the new depth).
pub fn rotate(d: &mut Doc, ids: &[usize], c: P3, m: &M3) {
    lift(d, ids);
    for &i in ids {
        let v = add(c, apply(m, sub(pos(d, i), c)));
        put(d, i, v)
    }
    fix_wedges(d, ids);
}

/// Atoms the 3D gestures act on: selected atoms and the ends of selected
/// bonds.
pub fn targets(ed: &Editor) -> Vec<usize> {
    ed.selection.atom_set(&ed.doc)
}

/// True when the selection holds an orbital, which cannot turn in 3D.
fn has_orbital(ed: &Editor) -> bool {
    ed.selection.figures.iter().any(|&i| {
        ed.doc
            .figures
            .get(i)
            .is_some_and(|f| f.kind.orbital())
    })
}

/// Shift+Alt+Arrow: 12° about the screen X (Up/Down) or Y (Left/Right) axis.
pub fn rotate_step(ed: &mut Editor, v: V) {
    if has_orbital(ed) {
        ed.status = "Orbitals cannot be rotated in 3D".into();
        return;
    }
    let ids = targets(ed);
    if ids.is_empty() {
        return;
    }
    let m = if v.y != 0. {
        rot_x(STEP_DEG * v.y.signum())
    } else {
        rot_y(-STEP_DEG * v.x.signum())
    };
    let mut d = ed.doc.clone();
    let c = centre(&d, &ids);
    rotate(&mut d, &ids, c, &m);
    ed.cmds.action = Some("3D Rotate".into());
    ed.change(d);
    ed.status = format!(
        "Rotated 12° about the {} axis",
        if v.y != 0. { "X" } else { "Y" }
    );
}

/// Rotation about a bond: fixed end, moving end, atoms that turn.
pub type Axis = (usize, usize, Vec<usize>);
/// The single bond the selection consists of, if any: (fixed end, moving
/// end, side that turns). The moving side is the smaller one.
pub fn bond_axis(d: &Doc, s: &Selection) -> Option<Result<Axis, &'static str>> {
    if s.bonds.len() != 1 || !s.notes.is_empty() || !s.figures.is_empty() || !s.arrows.is_empty() {
        return None;
    }
    let Bond(a, b, _) = *d.bonds.get(s.bonds[0])?;
    if s.atoms.iter().any(|&i| i != a && i != b) {
        return None;
    }
    let side = |from: usize, other: usize| {
        let mut out = vec![from];
        let mut k = 0;
        while k < out.len() {
            let i = out[k];
            k += 1;
            for bd in &d.bonds {
                let j = if bd.0 == i {
                    bd.1
                } else if bd.1 == i {
                    bd.0
                } else {
                    continue;
                };
                if (i == from && j == other) || out.contains(&j) {
                    continue;
                }
                out.push(j)
            }
        }
        out
    };
    let (sa, sb) = (side(a, b), side(b, a));
    if sa.contains(&b) {
        return Some(Err("A ring bond cannot be a rotation axis"));
    }
    Some(Ok(if sb.len() <= sa.len() { (a, b, sb) } else { (b, a, sa) }))
}

/// World rectangle a Structure Perspective drag must start in to rotate:
/// the selected atoms' box, or the whole structure around a selected axis
/// bond, padded by 10 screen pixels.
pub fn grab_rect(ed: &Editor) -> Option<Rect> {
    let ids = match bond_axis(&ed.doc, &ed.selection) {
        Some(Ok((a, _, _))) => ed.doc.component(a),
        _ => targets(ed),
    };
    if ids.is_empty() {
        return None;
    }
    let mut r = Rect::NOTHING;
    for i in ids {
        r.extend_with(ed.doc.atoms[i].p.to_pos2())
    }
    Some(r.expand(10. / ed.zoom.max(0.05)))
}
/// A Structure Perspective press at `p` rotates (true) or selects (false).
pub fn inside(ed: &Editor, p: V) -> bool {
    ed.tool == Tool::Perspective && grab_rect(ed).is_some_and(|r| r.contains(p.to_pos2()))
}
/// The editor draws a lasso for a Structure Perspective drag starting
/// outside the selection.
pub fn lassoing(ed: &Editor, p: V) -> bool {
    ed.tool == Tool::Perspective && !inside(ed, p)
}

/// Rotation for a trackball drag by `v` (world units); Shift keeps the
/// larger component only, so the turn is about the X or the Y axis.
pub fn trackball(v: V, shift: bool) -> M3 {
    let v = if shift {
        if v.x.abs() >= v.y.abs() {
            vec2(v.x, 0.)
        } else {
            vec2(0., v.y)
        }
    } else {
        v
    };
    // Grabbing the front of a ball: the near side follows the pointer.
    axis_angle([v.y, -v.x, 0.], (v.length() * DEG_PER_PX).to_radians())
}

/// The Structure Perspective gesture from `p` to `q`.
pub fn gesture(ed: &Editor, p: V, q: V) -> (Doc, Selection) {
    let mut d = ed.doc.clone();
    let click = (q - p).length() * ed.zoom < 4.;
    if !inside(ed, p) {
        // Click selection: a bond on its own (an axis), or a whole structure.
        let mut s = Selection::default();
        match hit_zoom(&d, p, ed.zoom) {
            Hit::Edge(i) => s.bonds = vec![i],
            Hit::Node(i) => s.atoms = d.component(i),
            _ => {}
        }
        return (d, s);
    }
    if click || has_orbital(ed) {
        return (d, ed.selection.clone());
    }
    match bond_axis(&d, &ed.selection) {
        Some(Err(_)) => {}
        Some(Ok((fixed, moving, side))) => {
            let (o, e) = (pos(&d, fixed), pos(&d, moving));
            let axis = sub(e, o);
            let screen = vec2(axis[0], axis[1]);
            let perp = if screen.length() > 1e-3 {
                vec2(-screen.y, screen.x).normalized()
            } else {
                vec2(1., 0.)
            };
            let angle = ((q - p).dot(perp) * DEG_PER_PX).to_radians();
            let m = axis_angle(axis, angle);
            rotate(&mut d, &side, o, &m)
        }
        None => {
            let ids = targets(ed);
            let c = centre(&d, &ids);
            rotate(&mut d, &ids, c, &trackball(q - p, ed.frame.mods.shift))
        }
    }
    // A turn of a very wide selection would carry atoms out of the
    // coordinate range documents keep (|x|, |y|, |z| < 1e6): no turn.
    if d.atoms.iter().any(|a| !(a.p.is_finite() && a.p.abs().max_elem() < 1e6 && a.z.is_finite() && a.z.abs() < 1e6)) {
        return (ed.doc.clone(), ed.selection.clone());
    }
    (d, ed.selection.clone())
}

/// Status text when a Structure Perspective drag cannot turn anything.
pub fn refusal(ed: &Editor, p: V) -> Option<&'static str> {
    if !inside(ed, p) {
        return None;
    }
    if has_orbital(ed) {
        return Some("Orbitals cannot be rotated in 3D");
    }
    match bond_axis(&ed.doc, &ed.selection) {
        Some(Err(e)) => Some(e),
        _ => None,
    }
}

/// Object ▸ Flatten: z = 0 for the selection, or for everything when
/// nothing is selected. The drawing does not change.
pub fn flatten(d: &mut Doc, ids: &[usize]) {
    let all: Vec<usize>;
    let ids = if ids.is_empty() {
        all = (0..d.atoms.len()).collect();
        &all
    } else {
        ids
    };
    for &i in ids {
        if let Some(a) = d.atoms.get_mut(i) {
            a.z = 0.
        }
    }
}

/// Rotate 180° Horizontal/Vertical is a turn out of the plane: depth flips.
pub fn turn_over(d: &mut Doc, ids: &[usize]) {
    if !ids.iter().any(|&i| d.atoms[i].z != 0.) {
        return;
    }
    let c = centre(d, ids)[2];
    for &i in ids {
        let z = 2. * c - d.atoms[i].z;
        d.atoms[i].z = if z.abs() < 1e-6 { 0. } else { z }
    }
}

/// Scale by `k` in depth too (about the selection's mean depth).
pub fn scale_z(d: &mut Doc, ids: &[usize], k: f32) {
    if !k.is_finite() || !ids.iter().any(|&i| d.atoms[i].z != 0.) {
        return;
    }
    let c = centre(d, ids)[2];
    for &i in ids {
        d.atoms[i].z = c + (d.atoms[i].z - c) * k
    }
}

/// True when any atom has a depth.
pub fn has_depth(d: &Doc) -> bool {
    d.atoms.iter().any(|a| a.z != 0.)
}

/// Front and back depth of the drawing when depth shading is on and the
/// drawing has depth. Computed once per drawing pass, not per atom or bond
/// (R5 review: the per-call scan made rendering quadratic).
pub fn depth_range(d: &Doc) -> Option<(f32, f32)> {
    // Per-object ChemDraw `ShowPerspective` flags count too (R9-X).
    if !d.depth_cue && !crate::node_display::any_perspective(d) {
        return None;
    }
    let (lo, hi) = d
        .atoms
        .iter()
        .fold((f32::INFINITY, f32::NEG_INFINITY), |(l, h), a| (l.min(a.z), h.max(a.z)));
    (hi - lo > 1e-3).then_some((lo, hi))
}
/// Depth shading: 0 at the front of the drawing, up to 0.65 at the back.
fn fade(range: Option<(f32, f32)>, z: f32) -> Option<f32> {
    range.map(|(lo, hi)| 0.65 * ((z - lo) / (hi - lo)).clamp(0., 1.))
}
fn toward_white(rgb: [u8; 3], t: f32) -> [u8; 3] {
    rgb.map(|c| (c as f32 + (255. - c as f32) * t).round() as u8)
}
/// Bond marks with Structure Perspective depth shading: rear bonds lighter
/// and slightly thinner. Bonds with their own colour keep it.
pub fn depth_cue(d: &Doc, per: Vec<Vec<crate::render::Mark>>) -> Vec<Vec<crate::render::Mark>> {
    let range = depth_range(d);
    if range.is_none() {
        return per;
    }
    per.into_iter()
        .enumerate()
        .map(|(k, marks)| {
            let Some(b) = d.bonds.get(k) else { return marks };
            if d.meta(k).color.is_some() || !(d.depth_cue || d.meta(k).perspective) {
                return marks;
            }
            let z = (d.atoms[b.0].z + d.atoms[b.1].z) * 0.5;
            let Some(t) = fade(range, z).filter(|t| *t > 0.01) else { return marks };
            let rgb = toward_white(d.style.ink, t);
            let width = d.style.stroke * (1. - 0.4 * t);
            marks
                .into_iter()
                .map(|m| crate::colors::tint(m, rgb, width))
                .collect()
        })
        .collect()
}
/// Atom label colour with depth shading; `range` from [`depth_range`].
pub fn fade_label(range: Option<(f32, f32)>, z: f32, c: eframe::egui::Color32) -> eframe::egui::Color32 {
    match fade(range, z) {
        Some(t) if t > 0.01 => {
            let [r, g, b] = toward_white([c.r(), c.g(), c.b()], t);
            eframe::egui::Color32::from_rgb(r, g, b)
        }
        _ => c,
    }
}

// --- Exchange ---------------------------------------------------------

/// Bondpaper z from a MOL V2000 atom line (z column, Å, toward the viewer).
pub fn mol_z(line: &str) -> f32 {
    let z = line
        .get(20..30)
        .and_then(|s| s.trim().parse::<f32>().ok())
        .filter(|z| z.is_finite())
        .map_or(0., |z| -z * 32.);
    if z == 0. {
        0.
    } else {
        z
    }
}
/// MOL z column value for an atom.
pub fn mol_column(a: &Atom) -> f32 {
    0. - a.z / 32.
}
/// MOL header dimension code.
pub fn mol_dim(d: &Doc) -> &'static str {
    if has_depth(d) {
        "3D"
    } else {
        "2D"
    }
}
/// CDXML ` xyz="x y z"` for atom `i` when the document has depth; `p` is
/// the node's formatted `p` value, `k` CDXML units per Bondpaper unit.
pub fn cdxml_xyz(d: &Doc, i: usize, p: &str, k: f32) -> String {
    if !has_depth(d) {
        return String::new();
    }
    format!(r#" xyz="{p} {:.4}""#, 0. + d.atoms[i].z * k)
}
/// Reads a CDXML node's 3D position (`xyz`), keeping `p` as drawn.
pub fn read_cdxml_atom(n: roxmltree::Node, a: &mut Atom, scale: f32) {
    if let Some(z) = n
        .attribute("xyz")
        .and_then(|s| s.split_whitespace().nth(2))
        .and_then(|s| s.parse::<f32>().ok())
        .filter(|z| z.is_finite() && z.abs() < 1e5)
    {
        let z = z * scale;
        a.z = if z == 0. { 0. } else { z }
    }
}

// --- Commands -----------------------------------------------------------

impl Editor {
    /// Object ▸ Flatten.
    pub fn flatten_selection(&mut self) {
        let mut d = self.doc.clone();
        let ids = targets(self);
        flatten(&mut d, &ids);
        self.cmds.action = Some("Flatten".into());
        self.change(d);
        self.status = "Flattened: depth removed (z = 0)".into();
    }
    /// Structure ▸ Structure Perspective (Alt+D): depth shading on/off; on
    /// also picks the Structure Perspective tool.
    pub fn toggle_perspective(&mut self) {
        let mut d = self.doc.clone();
        d.depth_cue = !d.depth_cue;
        let on = d.depth_cue;
        if !on {
            crate::node_display::clear_perspective(&mut d)
        }
        self.cmds.action = Some("Structure Perspective".into());
        self.change(d);
        if on {
            self.tool = Tool::Perspective;
        }
        self.status = if on {
            "Structure Perspective on: drag the selection to turn it in 3D".into()
        } else {
            "Structure Perspective off".into()
        };
    }
    /// Structure ▸ 3D Clean Up (Ctrl+Shift+D).
    pub fn clean_up_3d(&mut self) {
        let mut d = self.doc.clone();
        let ids = targets(self);
        match crate::embed3d::clean_up(&mut d, &ids) {
            Ok(n) => {
                d.depth_cue = true;
                self.cmds.action = Some("3D Clean Up".into());
                self.change(d);
                self.tool = Tool::Perspective;
                self.status = format!("3D Clean Up: {n} atoms placed in 3D");
            }
            Err(e) => self.status = e,
        }
    }
}

/// Menu entries (R5-4): Object ▸ Flatten after the transforms, Structure ▸
/// Structure Perspective and 3D Clean Up after Clean Up Structure.
pub fn menu_extras(menu: crate::commands::Menu, v: &mut Vec<crate::menus::Item>) {
    use crate::commands::{Cmd, Menu};
    use crate::menus::Item;
    let after = |v: &Vec<Item>, c: Cmd| {
        v.iter()
            .position(|it| matches!(it, Item::Cmd(x) if *x == c))
            .map_or(v.len(), |i| i + 1)
    };
    match menu {
        Menu::Object => {
            let at = after(v, Cmd::Scale);
            v.insert(at, Item::Cmd(Cmd::Flatten))
        }
        Menu::Structure => {
            let at = after(v, Cmd::CleanUpReaction);
            v.insert(at, Item::Cmd(Cmd::CleanUp3D));
            v.insert(at, Item::Cmd(Cmd::StructurePerspective));
        }
        _ => {}
    }
}
