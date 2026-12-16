//! Reaction-centre flags on bonds and reaction flags on atoms (WP-F).
//!
//! Bonds carry a reaction-centre mark (Bond ▸ Reaction Center): Center,
//! Make/Break, Change, Make and Change, Not Center, Not Modified or Unmapped.
//! Atoms carry a reaction-stereo mark (Inversion / Retention) and an exact
//! change flag. All of them are written to and read from MOL/RXN (V2000 and
//! V3000) and CDXML. Atoms also remember whether their map number was
//! assigned by automatic mapping, so a manual mapping can redo the automatic
//! part (`crate::reaction_map`).
use crate::{editor::Editor, model::Doc};
use serde::{Deserialize, Serialize};

/// Bond reaction-centre mark.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq, Serialize, Deserialize)]
pub enum RxnCenter {
    #[default]
    Unspecified,
    Center,
    MakeBreak,
    Change,
    MakeAndChange,
    NotCenter,
    NotModified,
    Unmapped,
}
impl RxnCenter {
    pub const ALL: [Self; 8] = [
        Self::Unspecified,
        Self::Center,
        Self::MakeBreak,
        Self::Change,
        Self::MakeAndChange,
        Self::NotCenter,
        Self::NotModified,
        Self::Unmapped,
    ];
    pub fn is_unspecified(&self) -> bool {
        *self == Self::Unspecified
    }
    /// Menu text.
    pub fn title(self) -> &'static str {
        match self {
            Self::Unspecified => "Unspecified",
            Self::Center => "Center",
            Self::MakeBreak => "Make/Break",
            Self::Change => "Change",
            Self::MakeAndChange => "Make and Change",
            Self::NotCenter => "Not Center",
            Self::NotModified => "Not Modified",
            Self::Unmapped => "Unmapped",
        }
    }
    /// MDL reacting-centre status (bond column 19–21, V3000 `RXCTR`).
    /// MDL has no "unmapped" code, so Unmapped is written as unmarked.
    pub fn mdl(self) -> i32 {
        match self {
            Self::Unspecified | Self::Unmapped => 0,
            Self::Center => 1,
            Self::NotCenter => -1,
            Self::NotModified => 2,
            Self::MakeBreak => 4,
            Self::Change => 8,
            Self::MakeAndChange => 12,
        }
    }
    pub fn from_mdl(v: i32) -> Self {
        match v {
            1 => Self::Center,
            -1 => Self::NotCenter,
            2 => Self::NotModified,
            4 | 5 => Self::MakeBreak,
            8 | 9 => Self::Change,
            12 | 13 => Self::MakeAndChange,
            _ => Self::Unspecified,
        }
    }
    /// CDXML `RxnParticipation` value.
    pub fn cdxml(self) -> &'static str {
        match self {
            Self::Unspecified => "Unspecified",
            Self::Center => "ReactionCenter",
            Self::MakeBreak => "MakeOrBreak",
            Self::Change => "ChangeType",
            Self::MakeAndChange => "MakeAndChange",
            Self::NotCenter => "NotReactionCenter",
            Self::NotModified => "NoChange",
            Self::Unmapped => "Unmapped",
        }
    }
    pub fn from_cdxml(s: &str) -> Self {
        Self::ALL
            .into_iter()
            .find(|c| c.cdxml() == s)
            .unwrap_or_default()
    }
}

/// Atom reaction stereo (Atom ▸ Reaction Stereo).
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq, Serialize, Deserialize)]
pub enum RxnStereo {
    #[default]
    Unspecified,
    Inversion,
    Retention,
}
impl RxnStereo {
    pub const ALL: [Self; 3] = [Self::Unspecified, Self::Inversion, Self::Retention];
    pub fn title(self) -> &'static str {
        match self {
            Self::Unspecified => "Unspecified",
            Self::Inversion => "Inversion",
            Self::Retention => "Retention",
        }
    }
    /// MDL inversion/retention flag (atom column 64–66, V3000 `INVRET`).
    pub fn mdl(self) -> i32 {
        self as i32
    }
    pub fn from_mdl(v: i32) -> Self {
        match v {
            1 => Self::Inversion,
            2 => Self::Retention,
            _ => Self::Unspecified,
        }
    }
}

/// Reaction data of an atom.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq, Serialize, Deserialize)]
#[serde(default)]
pub struct AtomRxn {
    pub stereo: RxnStereo,
    /// Exact change: the atom's properties must change exactly as drawn.
    pub change: bool,
    /// The map number came from automatic mapping (redone after a manual map).
    pub auto_map: bool,
}
impl AtomRxn {
    pub fn is_default(&self) -> bool {
        *self == Self::default()
    }
}

/// Parses a fixed-width MDL integer column, blank meaning 0.
pub fn mdl_column(line: &str, start: usize) -> i32 {
    line.get(start..(start + 3).min(line.len()))
        .and_then(|s| s.trim().parse().ok())
        .unwrap_or(0)
}

/// CDXML attributes of the atom's reaction flags (leading space each).
pub fn cdxml_atom(a: &crate::model::Atom) -> String {
    let mut s = String::new();
    if a.rxn.stereo != RxnStereo::Unspecified {
        s += &format!(r#" RxnStereo="{}""#, a.rxn.stereo.title())
    }
    if a.rxn.change {
        s += r#" RxnChange="yes""#
    }
    s
}
/// Reads the atom reaction flags of a CDXML node.
pub fn read_cdxml_atom(n: roxmltree::Node, a: &mut crate::model::Atom) {
    if let Some(v) = n.attribute("RxnStereo") {
        a.rxn.stereo = RxnStereo::ALL
            .into_iter()
            .find(|s| s.title() == v)
            .unwrap_or_default()
    }
    a.rxn.change = matches!(n.attribute("RxnChange"), Some("yes" | "true" | "1"));
}
/// CDXML attribute of a bond's reaction-centre mark (leading space).
pub fn cdxml_bond(d: &Doc, i: usize) -> String {
    match d.meta(i).rxn {
        RxnCenter::Unspecified => String::new(),
        c => format!(r#" RxnParticipation="{}""#, c.cdxml()),
    }
}
/// Reads a bond's reaction-centre mark (`RxnParticipation`; the spelled-out
/// `ReactionParticipation` is accepted too).
pub fn read_cdxml_bond(n: roxmltree::Node, d: &mut Doc, i: usize) {
    if let Some(v) = n
        .attribute("RxnParticipation")
        .or_else(|| n.attribute("ReactionParticipation"))
    {
        let c = RxnCenter::from_cdxml(v);
        if c != RxnCenter::Unspecified {
            d.meta_mut(i).rxn = c
        }
    }
}

impl Editor {
    /// Bonds a Reaction Center command applies to: the selected bonds, or
    /// the bond under the context-menu click.
    fn rxn_bonds(&self, at: Option<usize>) -> Vec<usize> {
        if let Some(i) = at.filter(|i| !self.selection.bonds.contains(i)) {
            return vec![i];
        }
        self.selection.bonds.clone()
    }
    fn rxn_atoms(&self, at: Option<usize>) -> Vec<usize> {
        if let Some(i) = at.filter(|i| !self.selection.atoms.contains(i)) {
            return vec![i];
        }
        self.selection.atoms.clone()
    }
    /// Bond ▸ Reaction Center ▸ `c` for the selected bonds or bond `at`.
    pub fn set_reaction_center(&mut self, at: Option<usize>, c: RxnCenter) -> usize {
        let ids = self.rxn_bonds(at);
        let mut d = self.doc.clone();
        let n = d.bonds.len();
        for &i in ids.iter().filter(|&&i| i < n) {
            d.meta_mut(i).rxn = c
        }
        self.cmds.action = Some("Reaction Center".into());
        self.change(d);
        ids.len()
    }
    /// Atom ▸ Reaction Stereo ▸ `s` for the selected atoms or atom `at`.
    pub fn set_reaction_stereo(&mut self, at: Option<usize>, s: RxnStereo) -> usize {
        let ids = self.rxn_atoms(at);
        let mut d = self.doc.clone();
        let n = d.atoms.len();
        for &i in ids.iter().filter(|&&i| i < n) {
            d.atoms[i].rxn.stereo = s
        }
        self.cmds.action = Some("Reaction Stereo".into());
        self.change(d);
        ids.len()
    }
    /// Atom ▸ Reaction Change (toggle) for the selected atoms or atom `at`.
    pub fn toggle_reaction_change(&mut self, at: Option<usize>) {
        let ids = self.rxn_atoms(at);
        let mut d = self.doc.clone();
        let on = !ids
            .iter()
            .all(|&i| d.atoms.get(i).is_some_and(|a| a.rxn.change));
        let n = d.atoms.len();
        for &i in ids.iter().filter(|&&i| i < n) {
            d.atoms[i].rxn.change = on
        }
        self.cmds.action = Some("Reaction Change".into());
        self.change(d)
    }
    /// Current reaction-centre mark shared by the target bonds (for a check
    /// mark in the menu).
    pub fn reaction_center_of(&self, at: Option<usize>) -> Option<RxnCenter> {
        let ids = self.rxn_bonds(at);
        let first = self.doc.meta(*ids.first()?).rxn;
        ids.iter()
            .all(|&i| self.doc.meta(i).rxn == first)
            .then_some(first)
    }
    pub fn reaction_stereo_of(&self, at: Option<usize>) -> Option<RxnStereo> {
        let ids = self.rxn_atoms(at);
        let first = self.doc.atoms.get(*ids.first()?)?.rxn.stereo;
        ids.iter()
            .all(|&i| self.doc.atoms.get(i).is_some_and(|a| a.rxn.stereo == first))
            .then_some(first)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::model::Bond;

    fn esterification() -> Doc {
        // Ethanol + acetic acid -> ethyl acetate + water, one forward arrow.
        let mut d = Doc::from_smiles("CCO.CC(=O)O").unwrap();
        let right = Doc::from_smiles("CCOC(C)=O.O").unwrap();
        let parts: Vec<Doc> = d
            .groups()
            .iter()
            .map(|g| d.subset(g))
            .chain(right.groups().iter().map(|g| right.subset(g)))
            .collect();
        d = Doc::assemble(parts, 2).unwrap();
        d
    }

    #[test]
    fn codes_round_trip() {
        for c in RxnCenter::ALL {
            if c != RxnCenter::Unmapped {
                assert_eq!(RxnCenter::from_mdl(c.mdl()), c);
            }
            assert_eq!(RxnCenter::from_cdxml(c.cdxml()), c);
        }
        for s in RxnStereo::ALL {
            assert_eq!(RxnStereo::from_mdl(s.mdl()), s)
        }
    }

    #[test]
    fn make_break_survives_rxn_v2000() {
        let mut d = esterification();
        // Mark the C–O bond of the ethanol hydroxyl as Make/Break.
        let k = d
            .bonds
            .iter()
            .position(|&Bond(a, b, _)| {
                let (x, y) = (&d.atoms[a].e, &d.atoms[b].e);
                (x == "O" || y == "O") && d.component(a).len() == 3
            })
            .unwrap();
        d.meta_mut(k).rxn = RxnCenter::MakeBreak;
        let o = d.atoms.iter().position(|a| a.e == "O").unwrap();
        d.atoms[o].rxn.stereo = RxnStereo::Retention;
        d.atoms[o].rxn.change = true;
        let text = d.to_rxn().unwrap();
        // Column 19–21 of the bond line holds the MDL code 4.
        assert!(
            text.lines().any(|l| l.len() >= 21 && &l[18..21] == "  4"),
            "{text}"
        );
        let back = Doc::parse(&text, "rxn").unwrap();
        let marked: Vec<_> = (0..back.bonds.len())
            .filter(|&i| back.meta(i).rxn == RxnCenter::MakeBreak)
            .collect();
        assert_eq!(marked.len(), 1);
        let b = &back.bonds[marked[0]];
        assert!(back.atoms[b.0].e == "O" || back.atoms[b.1].e == "O");
        let o = back.atoms.iter().find(|a| a.e == "O").unwrap();
        assert_eq!(o.rxn.stereo, RxnStereo::Retention);
        assert!(o.rxn.change);
        // V3000 RXN keeps it too.
        let v3 = crate::v3000::write_rxn(&d).unwrap();
        assert!(v3.contains("RXCTR=4") && v3.contains("INVRET=2"), "{v3}");
        let back = Doc::parse(&v3, "rxn").unwrap();
        assert_eq!(
            (0..back.bonds.len())
                .filter(|&i| back.meta(i).rxn == RxnCenter::MakeBreak)
                .count(),
            1
        );
    }

    #[test]
    fn make_break_survives_cdxml() {
        let mut d = Doc::from_smiles("CCO").unwrap();
        d.meta_mut(1).rxn = RxnCenter::MakeBreak;
        d.meta_mut(0).rxn = RxnCenter::NotModified;
        d.atoms[2].rxn.stereo = RxnStereo::Inversion;
        let xml = d.cdxml();
        assert!(xml.contains(r#"RxnParticipation="MakeOrBreak""#));
        let back = Doc::parse(&xml, "cdxml").unwrap();
        let find = |c| {
            (0..back.bonds.len())
                .filter(|&i| back.meta(i).rxn == c)
                .count()
        };
        assert_eq!(find(RxnCenter::MakeBreak), 1);
        assert_eq!(find(RxnCenter::NotModified), 1);
        assert_eq!(
            back.atoms
                .iter()
                .filter(|a| a.rxn.stereo == RxnStereo::Inversion)
                .count(),
            1
        );
        // The spelled-out attribute name is read as well.
        let alt = xml.replace("RxnParticipation", "ReactionParticipation");
        let back = Doc::parse(&alt, "cdxml").unwrap();
        assert_eq!(
            (0..back.bonds.len())
                .filter(|&i| back.meta(i).rxn == RxnCenter::MakeBreak)
                .count(),
            1
        );
    }

    #[test]
    fn editor_sets_flags_with_undo_names() {
        let mut e = Editor {
            doc: Doc::from_smiles("CCO").unwrap(),
            ..Default::default()
        };
        assert_eq!(e.set_reaction_center(Some(1), RxnCenter::Change), 1);
        assert_eq!(e.doc.meta(1).rxn, RxnCenter::Change);
        assert_eq!(e.reaction_center_of(Some(1)), Some(RxnCenter::Change));
        assert_eq!(e.cmds.undo_names.last().unwrap(), "Reaction Center");
        e.set_reaction_stereo(Some(0), RxnStereo::Inversion);
        assert_eq!(e.doc.atoms[0].rxn.stereo, RxnStereo::Inversion);
        e.toggle_reaction_change(Some(0));
        assert!(e.doc.atoms[0].rxn.change);
        e.toggle_reaction_change(Some(0));
        assert!(!e.doc.atoms[0].rxn.change);
        // .bond keeps the flags; old files without them still load.
        let json = serde_json::to_string(&e.doc).unwrap();
        let back: Doc = serde_json::from_str(&json).unwrap();
        assert_eq!(back.meta(1).rxn, RxnCenter::Change);
        assert_eq!(back.atoms[0].rxn.stereo, RxnStereo::Inversion);
    }
}
