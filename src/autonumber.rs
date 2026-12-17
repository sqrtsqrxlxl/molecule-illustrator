//! Structure ▸ Autonumber Reaction / Clear Reaction Numbers (WP-F).
//!
//! Every reactant and product of the chosen reaction scheme gets a bold
//! compound number centred below it, in reading order (rows top to bottom,
//! left to right). A compound drawn more than once (the product of one step
//! redrawn as the reactant of the next, water formed in two steps) keeps a
//! single number. Reagents drawn over and under the arrows are numbered
//! only when the document's Number Conditions setting is on (ChemDraw's
//! `RxnAutonumberConditions`, R8-4).
//!
//! The numbers are linked captions (`crate::linked`, property `Compound`):
//! they move with their molecule and disappear with it. The style (Arabic,
//! Roman or alphabetic) and the first value live in the document style.
use crate::{
    captions::{Caption, Face, Justify},
    editor::Editor,
    linked::{Link, Prop},
    model::*,
    reaction_view::{steps, Part, Role, Step},
};
use eframe::egui::Ui;
use emath::vec2;
use serde::{Deserialize, Serialize};
use std::collections::{BTreeMap, BTreeSet};

/// Numbering style of compound numbers.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq, Serialize, Deserialize)]
pub enum NumberKind {
    #[default]
    Arabic,
    /// I, II, III …
    Roman,
    /// i, ii, iii …
    RomanLower,
    /// a, b, c …
    Alpha,
    /// A, B, C …
    AlphaUpper,
}
impl NumberKind {
    pub const ALL: [Self; 5] = [
        Self::Arabic,
        Self::Roman,
        Self::RomanLower,
        Self::Alpha,
        Self::AlphaUpper,
    ];
    pub fn title(self) -> &'static str {
        match self {
            Self::Arabic => "1, 2, 3",
            Self::Roman => "I, II, III",
            Self::RomanLower => "i, ii, iii",
            Self::Alpha => "a, b, c",
            Self::AlphaUpper => "A, B, C",
        }
    }
}
fn one() -> u32 {
    1
}
/// Document setting for Autonumber Reaction.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Serialize, Deserialize)]
pub struct NumberStyle {
    #[serde(default)]
    pub kind: NumberKind,
    /// Value of the first number (1 = "1", "I" or "a").
    #[serde(default = "one")]
    pub start: u32,
}
impl Default for NumberStyle {
    fn default() -> Self {
        Self {
            kind: NumberKind::Arabic,
            start: 1,
        }
    }
}
fn roman(mut n: u32) -> String {
    const R: [(u32, &str); 13] = [
        (1000, "M"),
        (900, "CM"),
        (500, "D"),
        (400, "CD"),
        (100, "C"),
        (90, "XC"),
        (50, "L"),
        (40, "XL"),
        (10, "X"),
        (9, "IX"),
        (5, "V"),
        (4, "IV"),
        (1, "I"),
    ];
    let mut s = String::new();
    for (v, t) in R {
        while n >= v {
            s += t;
            n -= v
        }
    }
    s
}
fn alpha(mut n: u32) -> String {
    // Bijective base 26: a … z, aa, ab …
    let mut out = vec![];
    while n > 0 {
        n -= 1;
        out.push(b'a' + (n % 26) as u8);
        n /= 26
    }
    out.reverse();
    String::from_utf8(out).unwrap_or_default()
}
impl NumberStyle {
    /// Text of the `k`-th number (0-based).
    pub fn text(self, k: usize) -> String {
        let n = self.start.max(1).saturating_add(k as u32);
        match self.kind {
            NumberKind::Arabic => n.to_string(),
            NumberKind::Roman if n < 4000 => roman(n),
            NumberKind::RomanLower if n < 4000 => roman(n).to_lowercase(),
            NumberKind::Alpha => alpha(n),
            NumberKind::AlphaUpper => alpha(n).to_uppercase(),
            _ => n.to_string(),
        }
    }
}

/// Structure signature: equal for two drawings of the same compound
/// (element, isotope, charge and bond-order graph; refined neighbourhood
/// labels, independent of atom order and position).
pub fn signature(d: &Doc, ids: &[usize]) -> Vec<u64> {
    use std::hash::{DefaultHasher, Hash, Hasher};
    let index: BTreeMap<usize, usize> = ids.iter().enumerate().map(|(k, &i)| (i, k)).collect();
    let mut adj: Vec<Vec<(usize, u8)>> = vec![vec![]; ids.len()];
    for &Bond(a, b, k) in &d.bonds {
        if let (Some(&x), Some(&y)) = (index.get(&a), index.get(&b)) {
            let o = (bond_order(k) * 2.) as u8;
            adj[x].push((y, o));
            adj[y].push((x, o))
        }
    }
    let mut label: Vec<u64> = ids
        .iter()
        .map(|&i| {
            let a = &d.atoms[i];
            let mut h = DefaultHasher::new();
            (a.composition_key(), a.q, format!("{:?}", a.radical)).hash(&mut h);
            h.finish()
        })
        .collect();
    for _ in 0..ids.len().min(8) {
        label = (0..ids.len())
            .map(|x| {
                let mut n: Vec<(u8, u64)> = adj[x].iter().map(|&(y, o)| (o, label[y])).collect();
                n.sort_unstable();
                let mut h = DefaultHasher::new();
                (label[x], n).hash(&mut h);
                h.finish()
            })
            .collect()
    }
    label.sort_unstable();
    label
}

/// Steps of the scheme the selection belongs to (every step when nothing
/// relevant is selected). Steps sharing a molecule form one scheme.
pub fn scheme_steps(
    d: &Doc,
    groups: &[Vec<usize>],
    atoms: &[usize],
    arrows: &[usize],
) -> Vec<Step> {
    let all: Vec<Step> = steps(d, groups)
        .into_iter()
        .filter(|s| !s.parts.is_empty())
        .collect();
    let picked: BTreeSet<usize> = groups
        .iter()
        .enumerate()
        .filter(|(_, g)| g.iter().any(|i| atoms.contains(i)))
        .map(|(m, _)| m)
        .collect();
    let mut keep: Vec<bool> = all
        .iter()
        .map(|s| {
            arrows.contains(&s.arrow)
                || s.parts
                    .iter()
                    .any(|&(_, p)| matches!(p, Part::Molecule(m) if picked.contains(&m)))
        })
        .collect();
    if !keep.iter().any(|&k| k) {
        return all;
    }
    // Grow to the connected scheme.
    let molecules = |s: &Step| -> BTreeSet<usize> {
        s.parts
            .iter()
            .filter_map(|&(_, p)| match p {
                Part::Molecule(m) => Some(m),
                _ => None,
            })
            .collect()
    };
    loop {
        let reached: BTreeSet<usize> = all
            .iter()
            .zip(&keep)
            .filter(|x| *x.1)
            .flat_map(|x| molecules(x.0))
            .collect();
        let mut grew = false;
        for (s, k) in all.iter().zip(keep.iter_mut()) {
            if !*k && !molecules(s).is_disjoint(&reached) {
                *k = true;
                grew = true
            }
        }
        if !grew {
            break;
        }
    }
    all.into_iter()
        .zip(keep)
        .filter_map(|(s, k)| k.then_some(s))
        .collect()
}

fn is_number(c: &Caption) -> bool {
    c.2.link.as_ref().is_some_and(|l| l.prop == Prop::Compound)
}

impl Doc {
    /// Indices of the compound-number captions of molecules `ids`.
    fn numbers_of(&self, ids: &[usize]) -> Vec<usize> {
        (0..self.notes.len())
            .filter(|&k| {
                self.notes[k]
                    .2
                    .link
                    .as_ref()
                    .is_some_and(|l| l.prop == Prop::Compound && ids.contains(&l.anchor))
            })
            .collect()
    }
    /// Autonumber Reaction: numbers the reactants and products of the
    /// scheme of `atoms`/`arrows` (every scheme when both are empty),
    /// replacing their earlier numbers. Returns how many numbers were placed.
    pub fn autonumber(&mut self, atoms: &[usize], arrows: &[usize]) -> Result<usize, String> {
        let groups = self.groups();
        let scheme = scheme_steps(self, &groups, atoms, arrows);
        let mut members: BTreeSet<usize> = BTreeSet::new();
        let roles: &[Role] = if self.display.rxn_conditions {
            &[Role::Reactant, Role::Product, Role::Above, Role::Below]
        } else {
            &[Role::Reactant, Role::Product]
        };
        for s in &scheme {
            for &role in roles {
                members.extend(s.molecules(role))
            }
        }
        if members.is_empty() {
            return Err("Draw a reaction with molecules on both sides of an arrow".into());
        }
        // Old numbers of these molecules go first.
        let mut old: Vec<usize> = members
            .iter()
            .flat_map(|&m| self.numbers_of(&groups[m]))
            .collect();
        old.sort_unstable();
        old.dedup();
        for k in old.into_iter().rev() {
            crate::groups::remove_object(self, crate::groups::Kind::Note, k)
        }
        // Reading order: rows top to bottom, then left to right.
        let len = crate::reaction_view::unit(self);
        let boxes: BTreeMap<usize, eframe::egui::Rect> = members
            .iter()
            .map(|&m| (m, crate::reaction_layout::molecule_box(self, &groups[m])))
            .collect();
        let mut order: Vec<usize> = members.iter().copied().collect();
        order.sort_by(|a, b| boxes[a].center().y.total_cmp(&boxes[b].center().y));
        let mut rows: Vec<Vec<usize>> = vec![];
        let mut row_y = f32::NAN;
        for m in order {
            let y = boxes[&m].center().y;
            if rows.is_empty() || (y - row_y).abs() > 2. * len {
                rows.push(vec![]);
                row_y = y
            }
            rows.last_mut().unwrap().push(m)
        }
        let style = self.style.rxn_numbers;
        let size = self.style.caption;
        let mut seen: Vec<(Vec<u64>, usize)> = vec![];
        let mut placed = 0;
        for mut row in rows {
            row.sort_by(|a, b| boxes[a].center().x.total_cmp(&boxes[b].center().x));
            for m in row {
                let sig = signature(self, &groups[m]);
                let k = match seen.iter().find(|s| s.0 == sig) {
                    Some(s) => s.1,
                    None => {
                        seen.push((sig, seen.len()));
                        seen.len() - 1
                    }
                };
                let b = boxes[&m];
                let at = vec2(b.center().x, b.bottom() + 0.25 * len + 0.8 * size);
                let mut c = Caption::plain(at, crate::cdxml_attrs::number_format(self, style.text(k)));
                c.2.align = Justify::Center;
                let n = c.1.chars().count();
                c.set_faces(&vec![
                    Face {
                        flags: 1,
                        ..Default::default()
                    };
                    n
                ]);
                c.2.link = Some(Link {
                    prop: Prop::Compound,
                    anchor: groups[m][0],
                    auto: false,
                    decimals: 0,
                    at,
                    absolute: None,
                    kept: None,
                    chem: None,
                });
                self.notes.push(c);
                placed += 1
            }
        }
        Ok(placed)
    }
    /// Clear Reaction Numbers: removes the compound numbers of the scheme of
    /// `atoms`/`arrows` (all of them when both are empty) and nothing else.
    pub fn clear_reaction_numbers(&mut self, atoms: &[usize], arrows: &[usize]) -> usize {
        let mut drop: Vec<usize> = if atoms.is_empty() && arrows.is_empty() {
            (0..self.notes.len())
                .filter(|&k| is_number(&self.notes[k]))
                .collect()
        } else {
            let groups = self.groups();
            let scheme = scheme_steps(self, &groups, atoms, arrows);
            let ids: Vec<usize> = scheme
                .iter()
                .flat_map(|s| s.parts.iter())
                .filter_map(|&(_, p)| match p {
                    Part::Molecule(m) => Some(m),
                    _ => None,
                })
                .flat_map(|m| groups[m].clone())
                .collect();
            self.numbers_of(&ids)
        };
        drop.sort_unstable();
        drop.dedup();
        for &k in drop.iter().rev() {
            crate::groups::remove_object(self, crate::groups::Kind::Note, k)
        }
        drop.len()
    }
    pub fn has_reaction_numbers(&self) -> bool {
        self.notes.iter().any(is_number)
    }
}

impl Editor {
    pub fn autonumber_reaction(&mut self) -> usize {
        let mut d = self.doc.clone();
        match d.autonumber(&self.selection.atoms, &self.selection.arrows) {
            Ok(n) => {
                self.cmds.action = Some("Autonumber Reaction".into());
                self.change(d);
                self.status = format!("Numbered {n} compounds");
                n
            }
            Err(e) => {
                self.status = e;
                0
            }
        }
    }
    pub fn clear_reaction_numbers(&mut self) -> usize {
        let mut d = self.doc.clone();
        let n = d.clear_reaction_numbers(&self.selection.atoms, &self.selection.arrows);
        self.cmds.action = Some("Clear Reaction Numbers".into());
        self.change(d);
        self.status = format!("Removed {n} compound numbers");
        n
    }
    /// Structure ▸ Reaction Numbering ▸ style and first value (a document
    /// setting, saved with the drawing).
    pub fn reaction_numbering_menu(&mut self, ui: &mut Ui) {
        let mut s = self.doc.style.rxn_numbers;
        ui.label("Numbering style");
        for k in NumberKind::ALL {
            ui.radio_value(&mut s.kind, k, k.title());
        }
        ui.horizontal(|ui| {
            ui.label("Start at");
            ui.add(eframe::egui::DragValue::new(&mut s.start).range(1..=9999));
            ui.weak(s.text(0));
        });
        let mut conditions = self.doc.display.rxn_conditions;
        ui.checkbox(&mut conditions, "Number conditions (reagents over and under arrows)");
        if s != self.doc.style.rxn_numbers || conditions != self.doc.display.rxn_conditions {
            let mut d = self.doc.clone();
            d.style.rxn_numbers = s;
            d.display.rxn_conditions = conditions;
            self.cmds.action = Some("Reaction Numbering".into());
            self.change(d)
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn steps_example() -> Doc {
        let text =
            std::fs::read_to_string(concat!(env!("CARGO_MANIFEST_DIR"), "/examples/steps.bond"))
                .unwrap();
        Doc::parse(&text, "bond").unwrap()
    }
    fn numbers(d: &Doc) -> Vec<(f32, String)> {
        let mut v: Vec<(f32, String)> = d
            .notes
            .iter()
            .filter(|c| is_number(c))
            .map(|c| (c.0.x, c.1.clone()))
            .collect();
        v.sort_by(|a, b| a.0.total_cmp(&b.0));
        v
    }

    #[test]
    fn styles() {
        let s = |kind, start| NumberStyle { kind, start };
        assert_eq!(s(NumberKind::Arabic, 1).text(2), "3");
        assert_eq!(s(NumberKind::Roman, 1).text(3), "IV");
        assert_eq!(s(NumberKind::RomanLower, 9).text(0), "ix");
        assert_eq!(s(NumberKind::Alpha, 1).text(25), "z");
        assert_eq!(s(NumberKind::Alpha, 1).text(26), "aa");
        assert_eq!(s(NumberKind::AlphaUpper, 3).text(0), "C");
        assert_eq!(s(NumberKind::Arabic, 10).text(1), "11");
        // Old documents have no setting: Arabic from 1.
        let style: crate::style::DrawingStyle = serde_json::from_str("{}").unwrap();
        assert_eq!(style.rxn_numbers, NumberStyle::default());
    }

    #[test]
    fn steps_are_numbered_in_reading_order_and_repeats_share_a_number() {
        let mut d = steps_example();
        let before = d.notes.clone();
        assert_eq!(d.autonumber(&[], &[]).unwrap(), 5);
        let n = numbers(&d);
        let texts: Vec<&str> = n.iter().map(|x| x.1.as_str()).collect();
        // Ethylene, water, ethanol (shared intermediate: one number),
        // diethyl ether, water again (same compound: same number).
        assert_eq!(texts, ["1", "2", "3", "4", "2"]);
        // Centred below each molecule, bold.
        let groups = d.groups();
        for c in d.notes.iter().filter(|c| is_number(c)) {
            let l = c.2.link.as_ref().unwrap();
            let g = groups.iter().find(|g| g.contains(&l.anchor)).unwrap();
            let b = crate::reaction_layout::molecule_box(&d, g);
            assert!((c.0.x - b.center().x).abs() < 0.01);
            assert!(c.layout(d.style).0.top() > b.bottom());
            assert!(c.faces().iter().all(|f| f.flags & 1 == 1));
        }
        // Running again replaces instead of adding.
        d.autonumber(&[], &[]).unwrap();
        assert_eq!(numbers(&d).len(), 5);
        // Clear removes exactly those captions.
        assert_eq!(d.clear_reaction_numbers(&[], &[]), 5);
        assert_eq!(d.notes, before);
    }

    #[test]
    fn roman_style_selected_scheme_and_numbers_follow_molecules() {
        let mut e = Editor {
            doc: steps_example(),
            ..Default::default()
        };
        e.doc.style.rxn_numbers = NumberStyle {
            kind: NumberKind::Roman,
            start: 1,
        };
        // Selecting one molecule numbers its whole (connected) scheme.
        e.selection.atoms = vec![0];
        assert_eq!(e.autonumber_reaction(), 5);
        let texts: Vec<String> = numbers(&e.doc).into_iter().map(|x| x.1).collect();
        assert_eq!(texts, ["I", "II", "III", "IV", "II"]);
        // Moving a molecule moves its number; deleting it deletes the number.
        let mut d = e.doc.clone();
        let k = d
            .notes
            .iter()
            .position(|c| is_number(c) && c.1 == "I")
            .unwrap();
        let was = d.notes[k].0;
        d.atoms[0].p += vec2(0., 40.);
        d.atoms[1].p += vec2(0., 40.);
        e.change(d);
        assert!((e.doc.notes[k].0 - (was + vec2(0., 40.))).length() < 0.01);
        let mut d = e.doc.clone();
        d.remove(vec![0, 1]);
        e.change(d);
        assert_eq!(numbers(&e.doc).len(), 4);
        // Undo restores; the .bond file keeps the numbers.
        let json = serde_json::to_string(&e.doc).unwrap();
        let back: Doc = serde_json::from_str(&json).unwrap();
        assert_eq!(numbers(&back).len(), 4);
        assert_eq!(e.clear_reaction_numbers(), 4);
        assert!(!e.doc.has_reaction_numbers());
    }

    #[test]
    fn signature_ignores_drawing_order() {
        let a = Doc::from_smiles("OCC").unwrap();
        let b = Doc::from_smiles("CCO").unwrap();
        let c = Doc::from_smiles("COC").unwrap();
        let all = |d: &Doc| (0..d.atoms.len()).collect::<Vec<_>>();
        assert_eq!(signature(&a, &all(&a)), signature(&b, &all(&b)));
        assert_ne!(signature(&a, &all(&a)), signature(&c, &all(&c)));
    }
}
