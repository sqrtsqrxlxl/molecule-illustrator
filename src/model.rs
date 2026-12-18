use eframe::egui::Vec2 as V;
use serde::{Deserialize, Serialize};

pub const L: f32 = 48.;
pub use crate::atoms::Radical;
pub use crate::elements::ELEMENTS;
pub fn element(s: &str) -> Option<usize> {
    ELEMENTS.iter().position(|e| e.0 == s)
}
#[derive(Clone, PartialEq, Serialize, Deserialize, Debug)]
pub struct Atom {
    pub p: V,
    pub e: String,
    pub q: i32,
    #[serde(default)]
    pub isotope: u16,
    #[serde(default)]
    pub map: u16,
    #[serde(default, skip_serializing_if = "crate::numbering::Number::empty")]
    pub number: crate::numbering::Number,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub fixed_h: Option<u8>,
    #[serde(default, skip_serializing_if = "Radical::absent")]
    pub radical: Radical,
    #[serde(default, skip_serializing_if = "crate::model::is_zero")]
    pub lone_pairs: u8,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub query: Option<Box<crate::query::AtomQuery>>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub show_c: Option<bool>,
    /// Display Warnings switched off for this atom (WP7).
    #[serde(default, skip_serializing_if = "std::ops::Not::not")]
    pub warn_off: bool,
    /// Colour of the label (and, at an unlabeled atom, of the bond halves
    /// meeting there) (WP-C).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub color: Option<[u8; 3]>,
    /// Highlight colour: a halo disc drawn behind the atom (WP-C).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub highlight: Option<[u8; 3]>,
    /// The highlight is ChemDraw's own per-atom `highlightColor` (R8-4,
    /// `crate::highlight_xml`), written back as that attribute instead of
    /// a coloured area.
    #[serde(default, skip_serializing_if = "std::ops::Not::not")]
    pub highlight_own: bool,
    /// Label font, style, alignment, Interpret Chemically and Atom ID (WP-B).
    #[serde(default, skip_serializing_if = "crate::textfmt::AtomText::is_default")]
    pub label_fmt: crate::textfmt::AtomText,
    /// Reaction stereo, exact change and automatic-map flags (WP-F).
    #[serde(default, skip_serializing_if = "crate::reaction_flags::AtomRxn::is_default")]
    pub rxn: crate::reaction_flags::AtomRxn,
    /// Label rotation in degrees, clockwise on screen (WP-E: Ctrl+rotate
    /// and Rotate… with "Rotate atom labels").
    #[serde(default, skip_serializing_if = "crate::gestures::is_upright")]
    pub label_angle: f32,
    /// Free sites query `*n` (WP-I, `crate::query`).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub free_sites: Option<u8>,
    /// Enhanced stereochemistry group: abs, orN or &N (WP-I, `crate::enhanced`).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub stereo_group: Option<crate::enhanced::StereoGroup>,
    /// Show Stereochemistry for this atom: `None` follows the view toggle,
    /// `Some(true)` shows the indicator, `Some(false)` erased (WP-I).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub stereo_shown: Option<bool>,
    /// Object Settings: drawing values that override the document (R4-3,
    /// `crate::objsettings`).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub obj_style: Option<crate::objsettings::ObjStyle>,
    /// Link node: this atom repeats `.0`…`.1` times in its chain (R4-5,
    /// `crate::query_ext`).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub link: Option<(u8, u8)>,
    /// Show Query Indicator: `None` shows it, `Some(false)` hides it (R4-5).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub query_shown: Option<bool>,
    /// Depth (R5-4, `crate::perspective`): same units as `p`, positive away
    /// from the viewer; 0 for a flat drawing.
    #[serde(default, skip_serializing_if = "crate::perspective::flat")]
    pub z: f32,
    /// Label text as ChemDraw wrote it, drawn while the atom still matches
    /// it (R8-T, `crate::labeltext`).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub written: Option<Box<crate::labeltext::Written>>,
    /// Attributes kept from the ChemDraw file this atom was read from
    /// (R9-R, `crate::resave`): a handle into `Doc::source`.
    #[serde(default, skip_serializing_if = "crate::resave::no_keep")]
    pub keep: u64,
    /// ChemDraw node display flags and the Individual Definition (R9-X,
    /// `crate::node_display`).
    #[serde(default, skip_serializing_if = "crate::node_display::AtomExtra::is_default")]
    pub extra: crate::node_display::AtomExtra,
}
pub fn is_zero(n: &u8) -> bool {
    *n == 0
}
/// A bond between atoms `.0` and `.1`. Kind codes (contract C1):
/// 1 single, 2 double, 3 triple, 4 wedge, 5 hash wedge, 6 dashed, 7 wavy,
/// 8 bold, 9 hashed, 10 quadruple, 11 bold double, 12 tautomeric (solid +
/// dashed), 13 aromatic (dashed + dashed), 14 dative (arrow `.0` -> `.1`),
/// 15 hollow wedge, 16 bold wedge, 17 hydrogen bond (dotted), 18 double
/// either (crossed); 20.. are query bonds (`crate::query`).
#[derive(Clone, PartialEq, Serialize, Deserialize, Debug)]
pub struct Bond(pub usize, pub usize, pub u8);
/// Where the second line of a double bond goes, relative to the bond
/// direction `.0` -> `.1`.
#[derive(Clone, Copy, Default, PartialEq, Eq, Serialize, Deserialize, Debug)]
pub enum DoublePos {
    #[default]
    Auto,
    Left,
    Right,
    Center,
}
/// Per-bond display data kept parallel to `Doc::bonds` (a shorter vector
/// means the remaining bonds use the defaults).
#[derive(Clone, Copy, Default, PartialEq, Serialize, Deserialize, Debug)]
#[serde(default)]
pub struct BondMeta {
    pub pos: DoublePos,
    /// Drawn continuous where it crosses another bond.
    pub front: bool,
    /// Bond colour; `None` draws in the foreground colour (WP-C).
    #[serde(skip_serializing_if = "Option::is_none")]
    pub color: Option<[u8; 3]>,
    /// Highlight colour: a halo drawn behind the bond (WP-C).
    #[serde(skip_serializing_if = "Option::is_none")]
    pub highlight: Option<[u8; 3]>,
    /// Reaction-centre mark (WP-F, `crate::reaction_flags`).
    #[serde(default, skip_serializing_if = "crate::reaction_flags::RxnCenter::is_unspecified")]
    pub rxn: crate::reaction_flags::RxnCenter,
    /// Show Stereochemistry (E/Z) for this bond, as `Atom::stereo_shown` (WP-I).
    #[serde(skip_serializing_if = "Option::is_none")]
    pub stereo_shown: Option<bool>,
    /// Object Settings: bond drawing values that override the document
    /// (R4-3, `crate::objsettings`).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub obj_style: Option<crate::objsettings::ObjStyle>,
    /// Show Query Indicator for a query bond: `None` shows it (R4-5).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub query_shown: Option<bool>,
    /// Show Reaction Indicator for the reaction-centre mark: `None` shows
    /// it (R4-5).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub rxn_shown: Option<bool>,
    /// ChemDraw BeginAttach / EndAttach: the label character each end of
    /// the bond attaches to (R7-1, `crate::cdxml_attrs`).
    #[serde(default, skip_serializing_if = "crate::cdxml_attrs::no_attach")]
    pub attach: [Option<u8>; 2],
    /// The highlight is ChemDraw's per-bond `highlightColor` (R8-4).
    #[serde(default, skip_serializing_if = "std::ops::Not::not")]
    pub highlight_own: bool,
    /// An aromatic bond (kind 12) that ChemDraw draws with its first line
    /// only, as this kind: order 1.5 outside any ring with no second-line
    /// display in the file (R8-V, `crate::visual_fix`).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub one_line: Option<u8>,
    /// ChemDraw `Connectivity="Bridged"`: a disulfide bridge between two
    /// residues of one sequence row, drawn as a bracket over the row at
    /// the bond's hash spacing (R8-V, `crate::visual_fix`).
    #[serde(default, skip_serializing_if = "std::ops::Not::not")]
    pub bridged: bool,
    /// The attachment points a cross-link between two residues joins, as
    /// the Attachments dialog recorded them: the R number at the bond's
    /// first atom and the one at its second (R13-5,
    /// `crate::biopoly::bridge_points`). `None` on any other bond, and on a
    /// cross-link written before this was kept, which is a side-chain pair.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub points: Option<(u8, u8)>,
    /// A second link the bond stands for between the same two residues,
    /// as (R number at the bond's first atom, R number at its second): the
    /// ring closure of a cyclic dipeptide or a side-chain bridge between
    /// residues that are already bonded (R14-3, `crate::helm_extra`).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub also: Option<(u8, u8)>,
    /// Attributes kept from the ChemDraw file (R9-R, `crate::resave`).
    #[serde(default, skip_serializing_if = "crate::resave::no_keep")]
    pub keep: u64,
    /// ChemDraw `ShowPerspective` on the bond (R9-X, `crate::node_display`).
    #[serde(default, skip_serializing_if = "std::ops::Not::not")]
    pub perspective: bool,
}
pub const MAX_BOND_KIND: u8 = 18;
/// Valence contribution of a bond kind (tautomeric and aromatic count 1.5;
/// dative and hydrogen bonds do not change the valence).
pub fn bond_order(kind: u8) -> f32 {
    match kind {
        20.. => crate::query::nominal(kind) as f32,
        2 | 11 | 18 => 2.,
        3 => 3.,
        10 => 4.,
        12 | 13 => 1.5,
        14 | 17 => 0.,
        _ => 1.,
    }
}
/// Integer order for code that only understands whole orders (partial
/// orders round down; dative and hydrogen bonds count as single).
pub fn int_order(kind: u8) -> u8 {
    (bond_order(kind) as u8).max(1)
}
#[derive(Default, Clone, PartialEq, Serialize, Deserialize, Debug)]
pub struct Doc {
    #[serde(default)]
    pub style: crate::style::DrawingStyle,
    pub atoms: Vec<Atom>,
    pub bonds: Vec<Bond>,
    pub notes: Vec<crate::captions::Caption>,
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub figures: Vec<crate::figures::Figure>,
    pub arrows: Vec<crate::arrows::Shaft>,
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub plates: Vec<crate::tlc::Plate>,
    /// Gel electrophoresis plates (R4-7, `crate::gel`).
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub gels: Vec<crate::gel::Gel>,
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub bond_meta: Vec<BondMeta>,
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub groups: Vec<crate::groups::Group>,
    /// Delocalized rings drawn with an inner circle (atom ids in ring order).
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub ring_circles: Vec<Vec<usize>>,
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub symbols: Vec<crate::symbols::Symbol>,
    #[serde(default, skip_serializing_if = "crate::print::PrintSetup::is_default")]
    pub print: crate::print::PrintSetup,
    /// Multicenter and variable attachment nodes (WP-H, `crate::attach`).
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub attachments: Vec<crate::attach::Attachment>,
    /// Document colour palette: custom colours, at most 20 (WP-C).
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub palette: Vec<[u8; 3]>,
    /// Filled rings (WP-C); dropped when a ring is broken.
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub ring_fills: Vec<crate::colors::RingFill>,
    /// Document Settings: label/caption faces and background (WP-G).
    #[serde(default, skip_serializing_if = "crate::docsettings::DocSettings::is_default")]
    pub doc_settings: crate::docsettings::DocSettings,
    /// Absolute / Racemic / Relative stereo flags (WP-I, `crate::enhanced`).
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub stereo_flags: Vec<crate::enhanced::StereoFlag>,
    /// Document comment (Preferences ▸ Open/Save ▸ Prompt for Comment;
    /// CDXML `Comment`) (R4-3).
    #[serde(default, skip_serializing_if = "String::is_empty")]
    pub comment: String,
    /// Stoichiometry grids under reaction arrows (R4-2, `crate::stoich`).
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub grids: Vec<crate::stoich::Grid>,
    /// Tables (R4-6, `crate::table`).
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub tables: Vec<crate::table::Table>,
    /// Keyword annotations of objects and of the document (R4-6, `crate::annotate`).
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub annotations: Vec<crate::annotate::Annotation>,
    /// Attach Data fields, MDL data S-groups (R4-6, `crate::annotate`).
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub data_attachments: Vec<crate::annotate::DataAttachment>,
    /// Structure Perspective depth shading (R5-4, Alt+D).
    #[serde(default, skip_serializing_if = "std::ops::Not::not")]
    pub depth_cue: bool,
    /// File ▸ Document Properties: typed name/value pairs (R5-5, `crate::docprops`).
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub properties: Vec<crate::docprops::DocProperty>,
    /// Reaction steps read from a ChemDraw scheme (R6-1, `crate::cdxml_compat`).
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub schemes: Vec<crate::cdxml_compat::SchemeStep>,
    /// ChemDraw document display attributes (R7-1, `crate::cdxml_attrs`).
    #[serde(default, skip_serializing_if = "crate::cdxml_attrs::DocDisplay::is_default")]
    pub display: crate::cdxml_attrs::DocDisplay,
    /// Page, document attributes and kept object attributes of the
    /// ChemDraw file this drawing was read from (R9-R, `crate::resave`).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub source: Option<Box<crate::resave::Source>>,
    /// Definitions of the library monomers the drawing's residue labels
    /// use, carried with the document (R14-4, `crate::monomer_libs`).
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub monomers: Vec<crate::monomer_libs::Entry>,
}
pub fn segment(p: V, a: V, b: V) -> f32 {
    let d = b - a;
    (p - a - d * ((p - a).dot(d) / d.length_sq().max(0.001)).clamp(0., 1.)).length()
}
pub fn special(s: &str) -> bool {
    matches!(s, "R" | "[N,O]" | "C•")
}
impl Doc {
    pub fn add(&mut self, p: V, e: &str) -> usize {
        self.atoms.push(Atom {
            p,
            e: e.into(),
            q: 0,
            isotope: 0,
            map: 0,
            number: Default::default(),
            fixed_h: None,
            radical: Radical::None,
            lone_pairs: 0,
            query: None,
            show_c: None,
            warn_off: false,
            color: None,
            highlight: None,
            highlight_own: false,
            label_fmt: Default::default(),
            rxn: Default::default(),
            label_angle: 0.,
            free_sites: None,
            stereo_group: None,
            stereo_shown: None,
            obj_style: None,
            link: None,
            query_shown: None,
            z: 0.,
            written: None,
            keep: 0,
            extra: Default::default(),
        });
        self.atoms.len() - 1
    }
    pub fn near(&self, p: V, r: f32) -> Option<usize> {
        self.atoms
            .iter()
            .enumerate()
            .map(|(i, a)| (i, (a.p - p).length()))
            .filter(|(_, d)| *d < r)
            .min_by(|a, b| a.1.total_cmp(&b.1))
            .map(|a| a.0)
    }
    pub fn vertex(&mut self, p: V) -> usize {
        self.near(p, 11.).unwrap_or_else(|| self.add(p, "C"))
    }
    pub fn edge(&self, p: V) -> Option<usize> {
        self.bonds
            .iter()
            .position(|b| segment(p, self.atoms[b.0].p, self.atoms[b.1].p) < 8.)
    }
    pub fn find(&self, a: usize, b: usize) -> Option<usize> {
        self.bonds
            .iter()
            .position(|x| (x.0 == a && x.1 == b) || (x.1 == a && x.0 == b))
    }
    pub fn link(&mut self, a: usize, b: usize, k: u8) {
        if a != b {
            if let Some(i) = self.find(a, b) {
                self.bonds[i] = Bond(a, b, k)
            } else {
                self.bonds.push(Bond(a, b, k))
            }
        }
    }
    pub fn remove(&mut self, mut ids: Vec<usize>) {
        crate::attach::removal(self, &mut ids);
        ids.sort_unstable();
        ids.dedup();
        crate::groups::forget(self, crate::groups::Kind::Atom, &ids);
        for i in ids.into_iter().rev() {
            crate::enhanced::atom_removed(self, i);
            self.atoms.remove(i);
            crate::aromatic::forget_atom(self, i);
            crate::colors::forget_atom(self, i);
            crate::cdxml_compat::atom_removed(self, i);
            crate::cdxml_attrs::atom_removed(self, i);
            crate::residue_labels::atom_removed(self, i);
            crate::spectrum::atom_removed(self, i);
            crate::symbols::atom_removed(self, i);
            crate::attach::atom_removed(self, i);
            for k in (0..self.bonds.len()).rev() {
                if self.bonds[k].0 == i || self.bonds[k].1 == i {
                    self.remove_bond(k);
                } else {
                    let b = &mut self.bonds[k];
                    b.0 -= usize::from(b.0 > i);
                    b.1 -= usize::from(b.1 > i);
                }
            }
        }
    }
    /// Remove bond `i`, keeping `bond_meta` parallel.
    pub fn remove_bond(&mut self, i: usize) {
        self.bonds.remove(i);
        if i < self.bond_meta.len() {
            self.bond_meta.remove(i);
        }
    }
    pub fn meta(&self, i: usize) -> BondMeta {
        self.bond_meta.get(i).copied().unwrap_or_default()
    }
    pub fn meta_mut(&mut self, i: usize) -> &mut BondMeta {
        if self.bond_meta.len() <= i {
            self.bond_meta.resize(i + 1, BondMeta::default())
        }
        &mut self.bond_meta[i]
    }
    pub fn set_kind(&mut self, i: usize, k: u8) {
        self.bonds[i].2 = k
    }
    pub fn set_double_pos(&mut self, i: usize, p: DoublePos) {
        self.meta_mut(i).pos = p
    }
    /// Draw bond `i` continuous at crossings; the bonds it crosses go behind.
    pub fn bring_front(&mut self, i: usize) {
        for j in crate::bonds::crossing(self, i) {
            self.meta_mut(j).front = false
        }
        self.meta_mut(i).front = true
    }
    /// Draw bond `i` with gaps where it crosses other bonds.
    #[allow(dead_code)] // contract C1 API for Send to Back (WP4/WP6)
    pub fn send_back(&mut self, i: usize) {
        for j in crate::bonds::crossing(self, i) {
            self.meta_mut(j).front = true
        }
        self.meta_mut(i).front = false
    }
    /// Length used for new bonds while Fixed Lengths is on.
    pub fn bond_length(&self) -> f32 {
        self.style.bond_length
    }
    pub fn component(&self, start: usize) -> Vec<usize> {
        let mut out = vec![start];
        let mut i = 0;
        while i < out.len() {
            for b in &self.bonds {
                if b.0 == out[i] || b.1 == out[i] {
                    let j = b.0 + b.1 - out[i];
                    if !out.contains(&j) {
                        out.push(j)
                    }
                }
            }
            for j in crate::attach::linked(self, out[i]) {
                if !out.contains(&j) {
                    out.push(j)
                }
            }
            i += 1
        }
        out
    }
    pub fn extend(&self, p: V) -> V {
        let mut best = (0., V::ZERO);
        for angle in [
            -30., 30., -90., 90., 150., -150., 0., 60., 120., 180., 240., 300.,
        ] {
            let d = V::angled(f32::to_radians(angle)) * L;
            let score = self
                .atoms
                .iter()
                .filter(|a| (a.p - p).length() > 1.)
                .map(|a| (a.p - p - d).length().min(2. * L))
                .fold(2. * L, f32::min);
            if score > best.0 + 0.01 {
                best = (score, d)
            }
        }
        p + best.1
    }
    pub fn ring(&mut self, p: V, n: usize, aromatic: bool) {
        crate::rings::ring(self, p, n, aromatic);
    }
    pub fn valences(&self) -> Vec<i32> {
        // Count half bonds so aromatic 1.5 orders add exactly, then round
        // down: two aromatic bonds give 3, a ring-fusion atom (three) gives 4.
        let mut v = vec![0; self.atoms.len()];
        for b in &self.bonds {
            let k = (bond_order(b.2) * 2.).round() as i32;
            v[b.0] += k;
            v[b.1] += k
        }
        v.into_iter().map(|x| x / 2).collect()
    }
    pub fn hydrogens(&self, i: usize, v: i32) -> i32 {
        let a = &self.atoms[i];
        a.fixed_h.map_or_else(|| a.inferred(v), i32::from)
    }
    pub fn summary(&self) -> (String, String) {
        let a = self.analyze();
        if a.counts.keys().any(|s| special(s)) {
            return ("Special atom".into(), "Check atom properties".into());
        }
        if a.counts.contains_key("*") {
            return ("Attachment point".into(), "Mass unavailable".into());
        }
        (
            a.formula(),
            if a.warnings.is_empty() {
                format!("{:.3} g/mol", a.mass)
            } else if self.atoms.iter().any(|a| a.needs_isotope()) {
                "Choose isotope for mass".into()
            } else {
                "Check valence".into()
            },
        )
    }
}
