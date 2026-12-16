//! Enhanced stereochemistry (abs, orN and &N groups), the per-structure
//! stereo flags Absolute / Racemic / Relative, and the query tools of the
//! Query Tools group: Free Site, Alternative Group and the three flags (WP-I).
//!
//! Group labels and flags are drawn with the structure (so they print and
//! export); `crate::molquery` writes them to MOL V3000 `MDLV30/STEABS`,
//! `STERELn` and `STERACn` collections and the V2000/V3000 chiral flag, and
//! `crate::query` / `crate::brackets` carry them in CDXML.
use crate::{
    editor::{hit_zoom, Editor, Hit},
    model::*,
    render::Mark,
    selection::Selection,
};
use eframe::egui::{vec2, Color32, Vec2 as V};
use serde::{Deserialize, Serialize};

/// Enhanced stereo group of a stereocentre.
#[derive(Clone, Copy, PartialEq, Eq, Serialize, Deserialize, Debug)]
pub enum StereoGroup {
    /// Absolute configuration as drawn.
    Abs,
    /// "or" group n: the drawn configuration or its enantiomer (relative).
    Or(u8),
    /// "and" group n: a mixture of the drawn configuration and its
    /// enantiomer (racemic).
    And(u8),
}
impl StereoGroup {
    /// Indicator text: `abs`, `or1`, `&1`.
    pub fn label(self) -> String {
        match self {
            StereoGroup::Abs => "abs".into(),
            StereoGroup::Or(n) => format!("or{n}"),
            StereoGroup::And(n) => format!("&{n}"),
        }
    }
    pub fn valid(self) -> bool {
        match self {
            StereoGroup::Abs => true,
            StereoGroup::Or(n) | StereoGroup::And(n) => (1..=99).contains(&n),
        }
    }
}

/// Structure stereo flag kinds.
#[derive(Clone, Copy, PartialEq, Eq, Serialize, Deserialize, Debug)]
pub enum FlagKind {
    Absolute,
    Racemic,
    Relative,
}
impl FlagKind {
    pub const ALL: [FlagKind; 3] = [FlagKind::Absolute, FlagKind::Racemic, FlagKind::Relative];
    pub fn name(self) -> &'static str {
        match self {
            FlagKind::Absolute => "Absolute",
            FlagKind::Racemic => "Racemic",
            FlagKind::Relative => "Relative",
        }
    }
    pub fn from_name(s: &str) -> Option<Self> {
        Self::ALL.into_iter().find(|k| k.name() == s)
    }
}

/// A stereo flag: a text object that belongs to the structure containing
/// `atom` and keeps its offset from that atom when the structure moves.
#[derive(Clone, Copy, PartialEq, Serialize, Deserialize, Debug)]
pub struct StereoFlag {
    pub kind: FlagKind,
    pub atom: usize,
    pub offset: V,
}
impl StereoFlag {
    pub fn pos(&self, d: &Doc) -> V {
        d.atoms.get(self.atom).map_or(self.offset, |a| a.p + self.offset)
    }
}

/// Tools of the Query Tools group.
#[derive(Clone, Copy, PartialEq, Eq, Debug)]
pub enum QueryTool {
    /// Click an atom: free sites +1 (`*0`…`*9`); Alt+click: −1.
    FreeSite,
    /// Drag a titled box (R1, R2…) for alternative group fragments.
    AltGroup,
    /// Click next to a structure to give it a stereo flag.
    Flag(FlagKind),
}
impl QueryTool {
    pub const ALL: [QueryTool; 5] = [
        QueryTool::FreeSite,
        QueryTool::AltGroup,
        QueryTool::Flag(FlagKind::Absolute),
        QueryTool::Flag(FlagKind::Racemic),
        QueryTool::Flag(FlagKind::Relative),
    ];
    pub fn name(self) -> &'static str {
        match self {
            QueryTool::FreeSite => "Free site",
            QueryTool::AltGroup => "Alternative group",
            QueryTool::Flag(FlagKind::Absolute) => "Absolute flag",
            QueryTool::Flag(FlagKind::Racemic) => "Racemic flag",
            QueryTool::Flag(FlagKind::Relative) => "Relative flag",
        }
    }
}

/// Keeps flags attached when atom `gone` is about to be removed: a flag on
/// it moves to a bonded neighbour (keeping its place on the page) or is
/// dropped with an isolated atom. Called before the atom leaves `d.atoms`.
pub fn atom_removed(d: &mut Doc, gone: usize) {
    if d.stereo_flags.is_empty() {
        return;
    }
    let neighbour = d
        .bonds
        .iter()
        .find(|b| (b.0 == gone) != (b.1 == gone) && (b.0 == gone || b.1 == gone))
        .map(|b| b.0 + b.1 - gone);
    let atoms = &d.atoms;
    d.stereo_flags.retain_mut(|f| {
        if f.atom == gone {
            let Some(j) = neighbour else { return false };
            let at = atoms[gone].p + f.offset;
            f.offset = at - atoms[j].p;
            f.atom = j
        }
        f.atom -= usize::from(f.atom > gone);
        true
    });
}

/// The flag of the structure containing atom `i`, if any.
pub fn flag_of(d: &Doc, i: usize) -> Option<usize> {
    let comp = d.component(i);
    d.stereo_flags.iter().position(|f| comp.contains(&f.atom))
}

/// Places a flag of `kind` at `p` for the structure with an atom within one
/// bond length of `p` (replacing that structure's flag). False when no
/// structure is close enough.
pub fn place_flag(d: &mut Doc, kind: FlagKind, p: V) -> bool {
    let reach = d.bond_length().max(L * 0.5);
    let Some(i) = d.near(p, reach) else {
        return false;
    };
    let flag = StereoFlag {
        kind,
        atom: i,
        offset: p - d.atoms[i].p,
    };
    match flag_of(d, i) {
        Some(k) => d.stereo_flags[k] = flag,
        None => d.stereo_flags.push(flag),
    }
    true
}

/// Enhanced stereochemistry commands (Structure > Enhanced Stereochemistry).
#[derive(Clone, Copy, PartialEq, Eq, Debug)]
pub enum EnhCmd {
    MarkAbsolute,
    CreateOr,
    CreateAnd,
    /// Remove the group from the given atoms.
    Clear,
    /// Remove every group in the drawing.
    ClearAll,
}

/// Next free group number for Or (`and = false`) or And groups.
pub fn next_group(d: &Doc, and: bool) -> u8 {
    d.atoms
        .iter()
        .filter_map(|a| match (a.stereo_group, and) {
            (Some(StereoGroup::Or(n)), false) | (Some(StereoGroup::And(n)), true) => Some(n),
            _ => None,
        })
        .max()
        .unwrap_or(0)
        .saturating_add(1)
        .min(99)
}

/// Applies `cmd` to the stereocentres among `ids`. Returns the number of
/// atoms changed and the group that was assigned.
pub fn apply(d: &mut Doc, ids: &[usize], cmd: EnhCmd) -> (usize, Option<StereoGroup>) {
    if cmd == EnhCmd::ClearAll {
        let mut n = 0;
        for a in &mut d.atoms {
            n += usize::from(a.stereo_group.take().is_some())
        }
        return (n, None);
    }
    let centres: Vec<usize> = d.stereo().centres.iter().map(|c| c.0).collect();
    let targets: Vec<usize> = ids
        .iter()
        .copied()
        .filter(|&i| i < d.atoms.len() && (centres.contains(&i) || cmd == EnhCmd::Clear))
        .collect();
    let group = match cmd {
        EnhCmd::MarkAbsolute => Some(StereoGroup::Abs),
        EnhCmd::CreateOr => Some(StereoGroup::Or(next_group(d, false))),
        EnhCmd::CreateAnd => Some(StereoGroup::And(next_group(d, true))),
        _ => None,
    };
    for &i in &targets {
        d.atoms[i].stereo_group = group
    }
    (targets.len(), group)
}

/// Problems with enhanced stereo data, for the warnings layer:
/// a group on an atom that is not a stereocentre.
pub fn warnings(d: &Doc) -> Vec<(usize, String)> {
    if d.atoms.iter().all(|a| a.stereo_group.is_none()) {
        return vec![];
    }
    let centres: Vec<usize> = d.stereo().centres.iter().map(|c| c.0).collect();
    d.atoms
        .iter()
        .enumerate()
        .filter(|(i, a)| a.stereo_group.is_some() && !centres.contains(i))
        .map(|(i, a)| {
            (
                i,
                format!(
                    "Enhanced stereo group {} on an atom that is not a stereocentre",
                    a.stereo_group.unwrap().label()
                ),
            )
        })
        .collect()
}

pub const TINT: Color32 = Color32::from_rgb(150, 40, 165);

/// Free directions around atom `i`, best first, avoiding bonds, symbols,
/// the hydrogen side of a label and the query note below the atom.
pub fn spots(d: &Doc, i: usize, count: usize) -> Vec<V> {
    let p = d.atoms[i].p;
    let mut taken: Vec<V> = d
        .bonds
        .iter()
        .filter(|b| b.0 == i || b.1 == i)
        .map(|b| (d.atoms[b.0 + b.1 - i].p - p).normalized())
        .collect();
    taken.extend(
        d.symbols
            .iter()
            .filter(|s| s.atom == i && s.offset.length() > 0.1)
            .map(|s| s.offset.normalized()),
    );
    let a = &d.atoms[i];
    if a.query.is_some() || a.free_sites.is_some() {
        taken.push(vec2(0., 1.))
    }
    if a.q != 0 {
        taken.push(vec2(0.8, -0.6).normalized())
    }
    let mut out = vec![];
    for _ in 0..count {
        let best = (0..16)
            .map(|k| V::angled(k as f32 * std::f32::consts::TAU / 16. + 0.2))
            .min_by(|x, y| {
                let crowd = |v: &V| taken.iter().map(|t| t.dot(*v)).fold(-1f32, f32::max);
                crowd(x).total_cmp(&crowd(y))
            })
            .unwrap_or(vec2(0., -1.));
        taken.push(best);
        out.push(best)
    }
    out
}

/// One drawn WP-I indicator: what it belongs to, where, and its text.
#[derive(Clone, Debug, PartialEq)]
pub enum Item {
    Flag(usize),
    Group(usize),
}
/// Positions and texts of the enhanced-stereo labels and stereo flags.
pub fn items(d: &Doc) -> Vec<(Item, V, String, f32)> {
    let scale = d.style.label / 18.;
    let mut out = vec![];
    for (i, a) in d.atoms.iter().enumerate() {
        if let Some(g) = a.stereo_group {
            // The first free spot is kept for the CIP descriptor.
            let dir = spots(d, i, 2)[1];
            let r = if a.e == "C" { 15. } else { 20. } * scale;
            out.push((Item::Group(i), a.p + dir * r, g.label(), 10. * scale))
        }
    }
    for (k, f) in d.stereo_flags.iter().enumerate() {
        out.push((Item::Flag(k), f.pos(d), flag_text(f.kind), 12. * scale))
    }
    out
}
/// Text of a stereo flag: General ▸ Show Chiral shows Absolute as "Chiral"
/// (R4-3).
pub fn flag_text(kind: FlagKind) -> String {
    if kind == FlagKind::Absolute && crate::prefs::lookup(|p| p.show_chiral) {
        "Chiral".into()
    } else {
        kind.name().into()
    }
}
/// Canvas and export marks for enhanced-stereo labels and stereo flags.
pub fn marks(d: &Doc) -> Vec<Mark> {
    items(d)
        .into_iter()
        .map(|(item, p, text, size)| {
            let color = match item {
                Item::Group(_) => TINT,
                Item::Flag(_) => d.style.color(),
            };
            Mark::Text(p, text, size, color)
        })
        .collect()
}
fn hit_text(p: V, at: V, text: &str, size: f32) -> bool {
    let half = vec2(text.chars().count() as f32 * size * 0.3 + 3., size * 0.6 + 2.);
    let d = (p - at).abs();
    d.x <= half.x && d.y <= half.y
}
/// Eraser on WP-I indicators: a stereo flag is removed, an enhanced-stereo
/// label clears the group, a CIP descriptor is hidden for that atom/bond.
/// Atoms under the pointer keep priority.
pub fn erase(d: &mut Doc, p: V, zoom: f32, show_all: bool) -> bool {
    if crate::bonds::pick_atom(d, p, zoom).is_some() {
        return false;
    }
    for (item, at, text, size) in items(d).into_iter().rev() {
        if hit_text(p, at, &text, size) {
            match item {
                Item::Flag(k) => {
                    d.stereo_flags.remove(k);
                }
                Item::Group(i) => d.atoms[i].stereo_group = None,
            }
            return true;
        }
    }
    crate::stereo::erase_indicator(d, p, show_all)
}

/// Canvas gesture of a query tool (press at `p`, release at `q`).
pub fn gesture(ed: &Editor, tool: QueryTool, d: &mut Doc, ids: &mut Selection, p: V, q: V, alt: bool) {
    let click = (q - p).length() < 5.;
    match tool {
        QueryTool::FreeSite => {
            if let Hit::Node(i) = hit_zoom(d, p, ed.zoom) {
                crate::query::step_free_sites(&mut d.atoms[i], if alt { -1 } else { 1 })
            }
        }
        QueryTool::AltGroup => {
            let k = crate::brackets::place_alt_group(d, p, q, click);
            ids.figures = vec![k]
        }
        QueryTool::Flag(kind) => {
            place_flag(d, kind, p);
        }
    }
}

impl Editor {
    /// Structure > Enhanced Stereochemistry ▸ commands on the selection.
    pub fn enhanced_stereo(&mut self, cmd: EnhCmd) {
        let ids = self.selection.atoms.clone();
        if ids.is_empty() && cmd != EnhCmd::ClearAll {
            self.status = "Select stereocentres first".into();
            return;
        }
        let mut d = self.doc.clone();
        let (n, group) = apply(&mut d, &ids, cmd);
        if n == 0 {
            self.status = match cmd {
                EnhCmd::ClearAll | EnhCmd::Clear => "No enhanced stereochemistry to clear".into(),
                _ => "The selection has no stereocentres".into(),
            };
            return;
        }
        self.status = match group {
            Some(g) => format!("{} stereocentre{} marked {}", n, if n == 1 { "" } else { "s" }, g.label()),
            None => "Enhanced stereochemistry cleared".into(),
        };
        self.cmds.action = Some("Enhanced Stereochemistry".into());
        self.change(d)
    }
    /// Menu block with the enhanced stereochemistry commands.
    pub fn enhanced_menu(&mut self, ui: &mut eframe::egui::Ui) {
        for (cmd, name) in [
            (EnhCmd::MarkAbsolute, "Mark as Absolute"),
            (EnhCmd::CreateOr, "Create Or Group"),
            (EnhCmd::CreateAnd, "Create And Group"),
            (EnhCmd::Clear, "Clear Selected"),
            (EnhCmd::ClearAll, "Clear All"),
        ] {
            if ui.button(name).clicked() {
                self.enhanced_stereo(cmd);
                ui.close_menu()
            }
        }
    }
}
