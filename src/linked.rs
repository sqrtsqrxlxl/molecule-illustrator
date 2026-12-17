//! Linked analysis captions (Analysis ▸ Name, Chemical Formula, Exact Mass,
//! Molecular Weight, m/z, Elemental Analysis, All; Structure to Name).
//!
//! A linked caption stores the property and one atom of its molecule. After
//! every edit (`Editor::change`) the caption follows that molecule: its text
//! is recomputed when Auto-update is on, it moves when the molecule moves,
//! it re-anchors when the anchor atom is deleted, and it is deleted with the
//! molecule.
use crate::{
    captions::{Caption, Face, Justify},
    editor::Editor,
    model::Doc,
};
use eframe::egui::{vec2, Ui, Vec2};
use serde::{Deserialize, Serialize};

#[derive(Clone, Copy, Debug, PartialEq, Eq, Serialize, Deserialize)]
pub enum Prop {
    Name,
    Formula,
    ExactMass,
    MolWeight,
    MassCharge,
    Elemental,
    All,
    /// Compound number from Autonumber Reaction (`crate::autonumber`); its
    /// text is never recomputed.
    Compound,
    /// A ChemDraw linked property Bondpaper cannot compute (residue and
    /// fragment labels, R7-1): it follows its molecule and keeps its text.
    Kept,
}
impl Prop {
    pub const ALL: [Self; 7] = [
        Self::Name,
        Self::Formula,
        Self::ExactMass,
        Self::MolWeight,
        Self::MassCharge,
        Self::Elemental,
        Self::All,
    ];
    pub fn title(self) -> &'static str {
        match self {
            Self::Name => "Name",
            Self::Formula => "Chemical Formula",
            Self::ExactMass => "Exact Mass",
            Self::MolWeight => "Molecular Weight",
            Self::MassCharge => "m/z",
            Self::Elemental => "Elemental Analysis",
            Self::All => "All",
            Self::Compound => "Compound Number",
            Self::Kept => "Linked Label",
        }
    }
}

fn yes() -> bool {
    true
}
fn two() -> u8 {
    2
}
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct Link {
    pub prop: Prop,
    /// One atom of the molecule the caption describes.
    pub anchor: usize,
    /// Auto-update (context menu): recompute the text after each edit.
    #[serde(default = "yes")]
    pub auto: bool,
    #[serde(default = "two")]
    pub decimals: u8,
    /// Caption position after the last update; a different position means
    /// the user moved the caption.
    #[serde(default)]
    pub at: Vec2,
    /// ChemDraw `PositioningType` (R9-X): `Some(true)` keeps the caption
    /// where it is when its structure moves (absolute), `Some(false)` and
    /// `None` move it with the structure (offset; `None` was not stated).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub absolute: Option<bool>,
    /// ChemDraw's reference point of an offset caption read from a file
    /// (R10-3, `crate::positioning`).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub kept: Option<crate::positioning::Kept>,
    /// ChemDraw's own basis, Name, type and IsActive of a caption read from
    /// a ChemDraw file (R11-L, `crate::link_basis`); `None` for captions
    /// made in Bondpaper, which describe their whole molecule.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub chem: Option<crate::link_basis::Chem>,
}

fn fixed(v: f64, decimals: u8) -> String {
    format!("{v:.*}", usize::from(decimals.min(6)))
}

/// Text of one property for the molecule `ids` of `d`.
pub fn text(prop: Prop, d: &Doc, ids: &[usize], decimals: u8) -> String {
    let sub = d.subset(ids);
    let a = sub.analyze();
    let ok = a.warnings.is_empty() && !a.counts.is_empty();
    let line = |p: Prop| -> String {
        let value = match p {
            Prop::Name => {
                // The systematic name, else a dictionary name, else why
                // the structure cannot be named ("not supported: …").
                // Names follow the naming preferences (R4-3).
                return match crate::iupac::name_or_reason(&sub) {
                    Ok(n) => crate::prefs::style_name(&n),
                    Err(why) => crate::names::name_of(&sub)
                        .map(|n| crate::prefs::style_name(&n))
                        .unwrap_or(why),
                };
            }
            Prop::Formula => a.formula(),
            Prop::ExactMass => a
                .exact_mass()
                .map_or_else(|| "n/a".into(), |m| fixed(m, decimals)),
            Prop::MolWeight if ok => fixed(a.mass, decimals),
            Prop::MolWeight => "n/a".into(),
            Prop::MassCharge => match a.peaks() {
                Some(peaks) => {
                    let max = peaks.iter().map(|p| p.fraction).fold(0., f64::max);
                    let mut list: Vec<_> = peaks
                        .iter()
                        .filter(|p| p.fraction >= max * 0.02)
                        .collect();
                    list.sort_by(|x, y| y.fraction.total_cmp(&x.fraction));
                    list.truncate(5);
                    list.sort_by(|x, y| x.mass.total_cmp(&y.mass));
                    list.iter()
                        .map(|p| {
                            format!("{} ({:.1}%)", fixed(p.mass, decimals), p.fraction / max * 100.)
                        })
                        .collect::<Vec<_>>()
                        .join(", ")
                }
                None => "n/a".into(),
            },
            Prop::Elemental if ok => {
                let mut parts = a.percentages();
                parts.sort_by_key(|(s, _)| match crate::isotopes::split_key(s).0 {
                    "C" => 0,
                    "H" => 1,
                    _ => 2,
                });
                parts
                    .iter()
                    .map(|(s, pct)| format!("{s}, {}", fixed(*pct, decimals)))
                    .collect::<Vec<_>>()
                    .join("; ")
            }
            Prop::Elemental => "n/a".into(),
            Prop::All | Prop::Compound | Prop::Kept => unreachable!(),
        };
        // Document Settings ▸ Property Labels (R4-3).
        format!("{}: {value}", crate::docsettings::property_label(d, p))
    };
    match prop {
        Prop::All => Prop::ALL[..6]
            .iter()
            .map(|&p| line(p))
            .collect::<Vec<_>>()
            .join("\n"),
        // A compound number has no derived text; it keeps its own.
        Prop::Compound | Prop::Kept => String::new(),
        p => line(p),
    }
}

/// A caption with formula digits lowered; the formula line starts with the
/// document's Property Labels text.
pub fn caption_in(d: &Doc, at: Vec2, text: String, align: Justify) -> Caption {
    caption_labeled(at, text, align, &crate::docsettings::property_label(d, Prop::Formula))
}
fn caption_labeled(at: Vec2, text: String, align: Justify, formula: &str) -> Caption {
    let prefix = format!("{formula}: ");
    let mut c = Caption::plain(at, text);
    c.2.align = align;
    let mut faces = c.faces();
    let mut offset = 0;
    for line in c.1.split('\n') {
        let n = line.chars().count();
        if let Some(rest) = line.strip_prefix(prefix.as_str()) {
            let start = offset + line.chars().count() - rest.chars().count();
            for (k, ch) in rest.chars().enumerate() {
                if ch == ' ' {
                    break;
                }
                if ch.is_ascii_digit() {
                    faces[start + k] = Face {
                        flags: 32,
                        ..Default::default()
                    }
                }
            }
        }
        offset += n + 1;
    }
    c.set_faces(&faces);
    c
}

/// Re-anchors the linked captions of `notes` (copied with their molecule)
/// through `f`; a caption whose molecule was not copied becomes plain text.
/// Each caption then follows its molecule from where it is now.
pub fn remap(notes: &mut [Caption], f: impl Fn(usize) -> Option<usize>) {
    for n in notes {
        let at = n.0;
        if let Some(l) = n.2.link.as_mut() {
            // A ChemDraw basis keeps the copied members (R11-L).
            let had = crate::link_basis::has_atoms(l);
            crate::link_basis::remap(l, &f, &|_, _| true);
            let anchor = f(l.anchor).or_else(|| crate::link_basis::first_atom(l));
            match anchor {
                Some(a) if !(had && crate::link_basis::emptied(l)) => {
                    l.anchor = a;
                    l.at = at
                }
                _ => n.2.link = None,
            }
        }
    }
}

/// Copies the stereo flags of `src` whose atom maps through `f` into `dst`.
pub fn copy_flags(src: &Doc, dst: &mut Doc, f: impl Fn(usize) -> Option<usize>) {
    for fl in &src.stereo_flags {
        if let Some(atom) = f(fl.atom) {
            dst.stereo_flags.push(crate::enhanced::StereoFlag { atom, ..*fl })
        }
    }
}

/// The atom map of a merge (`transform::merge_atoms`): atoms before it, old
/// atom to new atom, and a fingerprint of the result.
type MergeMap = (usize, Vec<Option<usize>>, u64);
thread_local! {
    static MERGED: std::cell::RefCell<Option<MergeMap>> = const { std::cell::RefCell::new(None) };
}

fn atoms_fingerprint(d: &Doc) -> u64 {
    use std::hash::{Hash, Hasher};
    let mut h = std::collections::hash_map::DefaultHasher::new();
    for a in &d.atoms {
        (a.p.x.to_bits(), a.p.y.to_bits(), &a.e).hash(&mut h)
    }
    d.bonds.len().hash(&mut h);
    h.finish()
}

/// Notes the atom map of a merge of `before` atoms into `after` (review
/// R11: a drag that drops a moved molecule onto another moves every atom
/// and removes some in one edit, so atoms cannot be found by position).
pub fn note_merge(before: usize, map: Vec<Option<usize>>, after: &Doc) {
    MERGED.with(|m| *m.borrow_mut() = Some((before, map, atoms_fingerprint(after))))
}

/// The noted merge map, when it describes the edit from `old` to `new`.
fn merge_map(old: &Doc, new: &Doc) -> Option<Vec<Option<usize>>> {
    let (before, map, fp) = MERGED.with(|m| m.borrow_mut().take())?;
    (before == old.atoms.len() && map.len() == before && fp == atoms_fingerprint(new)).then_some(map)
}

/// Keeps linked captions in step with an edit from `old` to `new`.
pub fn after_edit(old: &Doc, new: &mut Doc) {
    let merged = merge_map(old, new);
    if !new.notes.iter().any(|n| n.2.link.is_some()) {
        return;
    }
    let removed = new.atoms.len() < old.atoms.len();
    let same = |i: usize, j: usize| {
        old.atoms[i].p == new.atoms[j].p && old.atoms[i].e == new.atoms[j].e
    };
    let find = |i: usize| -> Option<usize> {
        if let Some(m) = &merged {
            return m.get(i).copied().flatten().filter(|&j| j < new.atoms.len());
        }
        if !removed && i < new.atoms.len() {
            return Some(i);
        }
        if i < new.atoms.len() && same(i, i) {
            return Some(i);
        }
        (0..new.atoms.len()).find(|&j| same(i, j))
    };
    let mut drop = vec![];
    let bonds: std::collections::HashSet<(usize, usize)> = if new.notes.iter().any(|n| n.2.link.as_ref().is_some_and(|l| l.chem.is_some())) {
        new.bonds.iter().map(|b| (b.0.min(b.1), b.0.max(b.1))).collect()
    } else {
        Default::default()
    };
    for k in 0..new.notes.len() {
        let Some(link) = new.notes[k].2.link.clone() else {
            continue;
        };
        if link.anchor >= old.atoms.len() {
            // Stale link (from a file): keep the text, forget the link.
            if link.anchor >= new.atoms.len() {
                new.notes[k].2.link = None
            }
            continue;
        }
        // A ChemDraw basis (R11-L) is followed before the rest of the molecule.
        let basis: Vec<usize> = crate::link_basis::atoms(old, &link);
        let survivor = std::iter::once(link.anchor)
            .chain(basis.iter().copied().filter(|_| link.chem.is_some()))
            .chain(old.component(link.anchor))
            .find_map(|i| find(i).map(|j| (i, j)));
        let Some((was, now)) = survivor else {
            drop.push(k);
            continue;
        };
        let note = &mut new.notes[k];
        if note.0 == link.at && link.absolute != Some(true) {
            note.0 = new.atoms[now].p + (link.at - old.atoms[was].p);
        }
        let mut l = link;
        if l.chem.is_some() {
            let had = crate::link_basis::has_atoms(&l);
            crate::link_basis::remap(&mut l, &|i| if i < old.atoms.len() { find(i) } else { None }, &|a, b| bonds.contains(&(a.min(b), a.max(b))));
            // A residue whose listed atoms are all deleted goes with them;
            // it is never widened to the whole molecule.
            if had && crate::link_basis::emptied(&l) {
                drop.push(k);
                continue;
            }
        }
        l.anchor = now;
        l.at = note.0;
        let ids = new.component(now);
        if l.auto && !matches!(l.prop, Prop::Compound | Prop::Kept) {
            let t = text(l.prop, new, &ids, l.decimals);
            if t != new.notes[k].1 {
                let mut c = caption_in(new, new.notes[k].0, t, new.notes[k].2.align);
                c.2.font = new.notes[k].2.font.clone();
                c.2.spacing = new.notes[k].2.spacing;
                c.2.angle = new.notes[k].2.angle;
                new.notes[k] = c
            }
        }
        new.notes[k].2.link = Some(l);
    }
    for k in drop.into_iter().rev() {
        crate::groups::remove_object(new, crate::groups::Kind::Note, k)
    }
}

impl Editor {
    /// Molecules the Analysis menu applies to: those of the selected atoms,
    /// or every molecule when no atom is selected.
    fn analysis_targets(&self) -> Vec<Vec<usize>> {
        let groups = self.doc.groups();
        if self.selection.atoms.is_empty() {
            return groups;
        }
        groups
            .into_iter()
            .filter(|g| g.iter().any(|i| self.selection.atoms.contains(i)))
            .collect()
    }
    /// Analysis ▸ property: adds a linked caption under each target
    /// molecule, or removes the existing one (the menu item is a toggle).
    pub fn toggle_analysis(&mut self, prop: Prop) -> usize {
        let targets = self.analysis_targets();
        if targets.is_empty() {
            self.status = "Draw a structure first".into();
            return 0;
        }
        let mut d = self.doc.clone();
        let decimals = self.text_tools.decimals;
        let mut existing = vec![];
        for ids in &targets {
            if let Some(k) = d.notes.iter().position(|n| {
                n.2.link
                    .as_ref()
                    .is_some_and(|l| l.prop == prop && ids.contains(&l.anchor))
            }) {
                existing.push(k)
            }
        }
        let count;
        if existing.len() == targets.len() {
            existing.sort_unstable();
            count = existing.len();
            for k in existing.into_iter().rev() {
                crate::groups::remove_object(&mut d, crate::groups::Kind::Note, k)
            }
        } else {
            let mut added = 0;
            for ids in &targets {
                if d.notes.iter().any(|n| {
                    n.2.link
                        .as_ref()
                        .is_some_and(|l| l.prop == prop && ids.contains(&l.anchor))
                }) {
                    continue;
                }
                let (lo, hi) = d.subset(ids).bounds();
                let style = d.style;
                // Below the molecule and below its other linked captions.
                let mut bottom = hi.y;
                for n in d.notes.iter().filter(|n| {
                    n.2.link.as_ref().is_some_and(|l| ids.contains(&l.anchor))
                }) {
                    bottom = bottom.max(n.layout(style).0.max.y)
                }
                let at = vec2((lo.x + hi.x) / 2., bottom + 12. + 0.8 * style.caption);
                let mut c = caption_in(&d, at, text(prop, &d, ids, decimals), Justify::Center);
                c.2.link = Some(Link {
                    prop,
                    anchor: ids[0],
                    auto: true,
                    decimals,
                    at,
                    absolute: None,
                    kept: None,
                    chem: None,
                });
                d.notes.push(c);
                added += 1
            }
            count = added;
        }
        self.cmds.action = Some(format!("Analysis {}", prop.title()));
        self.change(d);
        count
    }
    /// Caption ▸ Auto-update.
    pub fn set_auto_update(&mut self, i: usize, on: bool) {
        let mut d = self.doc.clone();
        if let Some(l) = d.notes.get_mut(i).and_then(|n| n.2.link.as_mut()) {
            l.auto = on
        }
        self.cmds.action = Some("Auto-update".into());
        self.change(d)
    }
    /// Analysis ▸ submenu (context menus and the Analysis window).
    pub fn analysis_menu(&mut self, ui: &mut Ui) {
        let targets = self.analysis_targets();
        for prop in Prop::ALL {
            let on = !targets.is_empty()
                && targets.iter().all(|ids| {
                    self.doc.notes.iter().any(|n| {
                        n.2.link
                            .as_ref()
                            .is_some_and(|l| l.prop == prop && ids.contains(&l.anchor))
                    })
                });
            if ui
                .button(format!("{} {}", if on { "✔" } else { "   " }, prop.title()))
                .clicked()
            {
                self.toggle_analysis(prop);
                ui.close_menu()
            }
        }
    }
    /// Structure ▸ Convert Structure to Name (Ctrl+Alt+N): a name caption
    /// under the structure, linked to it when it is one molecule.
    pub fn structure_to_name(&mut self, d: &Doc) {
        let Some(name) = crate::iupac::name(d).map(|n| crate::prefs::style_name(&n)) else {
            self.status = "No name could be generated for this structure".into();
            return;
        };
        let (lo, hi) = d.bounds();
        let mut doc = self.doc.clone();
        let at = vec2(lo.x, hi.y + 30.);
        let mut c = Caption::plain(at, name.clone());
        let ids: Vec<usize> = if self.selection.atoms.is_empty() {
            (0..doc.atoms.len()).collect()
        } else {
            let mut s = self.selection.atoms.clone();
            s.sort_unstable();
            s
        };
        if let Some(&first) = ids.first() {
            let mut comp = doc.component(first);
            comp.sort_unstable();
            if comp == ids {
                c.2.link = Some(Link {
                    prop: Prop::Name,
                    anchor: first,
                    auto: true,
                    decimals: self.text_tools.decimals,
                    at,
                    absolute: None,
                    kept: None,
                    chem: None,
                })
            }
        }
        doc.notes.push(c);
        self.selection = Default::default();
        self.selection.notes = vec![doc.notes.len() - 1];
        self.change(doc);
        self.status = format!("Name: {name}")
    }
    /// Analysis window ▸ Paste: the shown values as a caption below the
    /// selection, or below the drawing when nothing is selected.
    pub fn paste_analysis(&mut self) {
        let ids: Vec<usize> = if self.selection.atoms.is_empty() {
            (0..self.doc.atoms.len()).collect()
        } else {
            self.selection.atoms.clone()
        };
        if ids.is_empty() {
            self.status = "Draw a structure first".into();
            return;
        }
        let (lo, hi) = if self.selection.len() == 0 {
            self.doc.drawing_bounds()
        } else {
            self.selection.crop(&self.doc).bounds()
        };
        let mut d = self.doc.clone();
        let t = Prop::ALL[1..6]
            .iter()
            .map(|&p| text(p, &d, &ids, self.text_tools.decimals))
            .collect::<Vec<_>>()
            .join("\n");
        let at = vec2(lo.x, hi.y + 20. + 0.8 * d.style.caption);
        let c = caption_in(&d, at, t, Justify::Left);
        d.notes.push(c);
        self.selection = Default::default();
        self.selection.notes = vec![d.notes.len() - 1];
        self.cmds.action = Some("Paste Analysis".into());
        self.change(d)
    }
}
