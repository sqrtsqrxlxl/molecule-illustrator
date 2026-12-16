//! Reaction atom-to-atom mapping: the Reaction Map tool and Structure ▸
//! Map Reaction Atoms / Clear Reaction Map (WP-F).
//!
//! Tool: dragging from a reactant atom to a product atom of the same step
//! (either direction) gives both the next free map number. The automatic
//! part of the step's mapping is then redone around the new manual pair, so
//! each drag improves the whole map. Dragging from a mapped atom to empty
//! space removes that mapping (from both partners). Hovering a mapped atom
//! rings its partners.
//!
//! Map Reaction Atoms maps every step of the selected scheme (every step
//! when nothing is selected) at once; numbers carry through intermediates,
//! so an atom keeps its number from the first reactant to the last product.
//! Atoms mapped automatically are flagged (`AtomRxn::auto_map`); manual
//! pairs are never changed by automatic mapping.
use crate::{editor::Editor, model::*};
use eframe::egui::{Color32, Painter, Pos2, Stroke};
use emath::Vec2 as V;
use std::collections::{BTreeMap, BTreeSet};

/// Atoms of the reactant (0) and product (1) side of reaction step `k`.
pub fn sides(d: &Doc, k: usize) -> Option<[Vec<usize>; 2]> {
    let (groups, left) = d.step_groups(k).ok()?;
    Some([groups[..left].concat(), groups[left..].concat()])
}
/// Number of reaction steps (reaction arrows).
pub fn step_count(d: &Doc) -> usize {
    d.arrows.iter().filter(|a| a.2.reaction()).count()
}
/// The step in which `a` and `b` lie on opposite sides.
pub fn step_of_pair(d: &Doc, a: usize, b: usize) -> Option<usize> {
    (0..step_count(d)).find(|&k| {
        sides(d, k).is_some_and(|[l, r]| {
            (l.contains(&a) && r.contains(&b)) || (l.contains(&b) && r.contains(&a))
        })
    })
}
fn next_free(d: &Doc) -> u16 {
    let used: BTreeSet<u16> = d.atoms.iter().map(|a| a.map).collect();
    (1..=u16::MAX).find(|n| !used.contains(n)).unwrap_or(0)
}
/// Removes map number `n` from every atom.
fn clear_number(d: &mut Doc, n: u16) {
    if n == 0 {
        return;
    }
    for a in &mut d.atoms {
        if a.map == n {
            a.map = 0;
            a.rxn.auto_map = false
        }
    }
}

/// Automatic mapping of step `k`, keeping every existing number. An atom
/// whose number has no partner on the other side passes it on. Returns the
/// number of pairs made.
pub fn suggest(d: &mut Doc, k: usize) -> usize {
    let Some(sides) = sides(d, k) else {
        return 0;
    };
    let mut adjacent = vec![vec![]; d.atoms.len()];
    for &Bond(i, j, _) in &d.bonds {
        adjacent[i].push(j);
        adjacent[j].push(i)
    }
    let mut count = 0;
    for pass in 0..=64 {
        let numbers: [BTreeSet<u16>; 2] = [0, 1].map(|s| {
            sides[s]
                .iter()
                .map(|&i| d.atoms[i].map)
                .filter(|&n| n != 0)
                .collect()
        });
        let anchors: BTreeSet<u16> = numbers[0].intersection(&numbers[1]).copied().collect();
        let mut buckets: BTreeMap<(String, Vec<u16>), [Vec<usize>; 2]> = BTreeMap::new();
        for (s, ids) in sides.iter().enumerate() {
            for &i in ids {
                let a = &d.atoms[i];
                let open = a.map == 0 || !numbers[1 - s].contains(&a.map);
                if !open || a.e == "*" || special(&a.e) {
                    continue;
                }
                let mut key = vec![];
                if pass > 0 {
                    key = adjacent[i]
                        .iter()
                        .map(|&j| d.atoms[j].map)
                        .filter(|n| anchors.contains(n))
                        .collect();
                    if key.is_empty() {
                        continue;
                    }
                    key.sort_unstable();
                }
                buckets.entry((a.composition_key(), key)).or_default()[s].push(i)
            }
        }
        let before = count;
        for [l, r] in buckets.values() {
            let ([i], [j]) = (l.as_slice(), r.as_slice()) else {
                continue;
            };
            let (i, j) = (*i, *j);
            let n = match (d.atoms[i].map, d.atoms[j].map) {
                (0, 0) => next_free(d),
                (0, n) | (n, 0) => n,
                _ => continue,
            };
            if n == 0 {
                break;
            }
            for x in [i, j] {
                if d.atoms[x].map == 0 {
                    d.atoms[x].map = n;
                    d.atoms[x].rxn.auto_map = true
                }
            }
            count += 1
        }
        if pass > 0 && before == count {
            break;
        }
    }
    count
}

/// Steps of the scheme of `atoms`/`arrows` (indices for `Doc::step_groups`);
/// every recognisable step when nothing relevant is selected.
pub fn scope_steps(d: &Doc, atoms: &[usize], arrows: &[usize]) -> Vec<usize> {
    let reaction: Vec<usize> = (0..d.arrows.len())
        .filter(|&i| d.arrows[i].2.reaction())
        .collect();
    let all: Vec<(usize, BTreeSet<usize>)> = (0..reaction.len())
        .filter_map(|k| sides(d, k).map(|[l, r]| (k, l.into_iter().chain(r).collect())))
        .collect();
    let mut keep: Vec<bool> = all
        .iter()
        .map(|(k, ids)| arrows.contains(&reaction[*k]) || atoms.iter().any(|i| ids.contains(i)))
        .collect();
    if !keep.iter().any(|&x| x) {
        return all.into_iter().map(|x| x.0).collect();
    }
    loop {
        let reached: BTreeSet<usize> = all
            .iter()
            .zip(&keep)
            .filter(|x| *x.1)
            .flat_map(|x| x.0 .1.iter().copied())
            .collect();
        let mut grew = false;
        for (s, k) in all.iter().zip(keep.iter_mut()) {
            if !*k && !s.1.is_disjoint(&reached) {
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
        .filter_map(|(s, k)| k.then_some(s.0))
        .collect()
}

/// Map Reaction Atoms over `steps`, repeated until no step adds a pair (a
/// number found in a later step can complete an earlier one).
pub fn map_steps(d: &mut Doc, steps: &[usize]) -> usize {
    let mut total = 0;
    for _ in 0..8 {
        let n: usize = steps.iter().map(|&k| suggest(d, k)).sum();
        total += n;
        if n == 0 {
            break;
        }
    }
    total
}

/// One drag of the map tool from atom `from` to atom `to` (`None`: empty
/// space, which clears `from`'s mapping).
pub fn drag(d: &mut Doc, from: usize, to: Option<usize>) -> Result<(), String> {
    let Some(to) = to else {
        let n = d.atoms.get(from).ok_or("Unknown atom")?.map;
        if n == 0 {
            return Err("The atom is not mapped".into());
        }
        clear_number(d, n);
        return Ok(());
    };
    if from == to || to >= d.atoms.len() || from >= d.atoms.len() {
        return Err("Drag to an atom on the other side of the arrow".into());
    }
    let k = step_of_pair(d, from, to)
        .ok_or("Drag between a reactant atom and a product atom of one step")?;
    if d.atoms[from].composition_key() != d.atoms[to].composition_key() {
        return Err("Mapped atoms must be the same element".into());
    }
    for x in [from, to] {
        let n = d.atoms[x].map;
        clear_number(d, n)
    }
    // Redo the automatic part of this step around the new pair, unless
    // Automatic Reaction Mapping is off (R4-3).
    let auto = crate::prefs::lookup(|p| p.auto_reaction_map);
    if let Some([l, r]) = sides(d, k).filter(|_| auto) {
        for i in l.into_iter().chain(r) {
            if d.atoms[i].rxn.auto_map {
                let n = d.atoms[i].map;
                clear_number(d, n)
            }
        }
    }
    let n = next_free(d);
    if n == 0 {
        return Err("No free map numbers".into());
    }
    for x in [from, to] {
        d.atoms[x].map = n;
        d.atoms[x].rxn.auto_map = false
    }
    if auto {
        let all: Vec<usize> = (0..step_count(d)).collect();
        map_steps(d, &all);
    }
    Ok(())
}

/// Map tool gesture from `p` to `q` (world points).
pub fn gesture(e: &Editor, d: &mut Doc, p: V, q: V) {
    let Some(from) = crate::bonds::pick_atom(d, p, e.zoom) else {
        return;
    };
    let to = crate::bonds::pick_atom(d, q, e.zoom);
    if to == Some(from) || (to.is_none() && (q - p).length() * e.zoom < 6.) {
        return;
    }
    let mut work = d.clone();
    if drag(&mut work, from, to).is_ok() {
        *d = work
    }
}

const PARTNER: Color32 = Color32::from_rgb(214, 96, 0);

/// Map tool overlay: the rubber band of a drag and the partners of the
/// hovered atom.
pub fn paint(e: &Editor, d: &Doc, p: &Painter, o: Pos2, z: f32, q: V) {
    let ring = |i: usize, c: Color32| {
        p.circle_stroke(o + d.atoms[i].p * z, 11. * z.max(0.5), Stroke::new(2., c))
    };
    // During a drag `d` is the preview; the source atom is in the document.
    if let Some(start) = e.start {
        let Some(from) = crate::bonds::pick_atom(&e.doc, start, e.zoom) else {
            return;
        };
        let a = e.doc.atoms[from].p;
        let to = crate::bonds::pick_atom(&e.doc, q, e.zoom);
        let ok = to.is_some_and(|t| {
            t != from
                && step_of_pair(&e.doc, from, t).is_some()
                && e.doc.atoms[t].composition_key() == e.doc.atoms[from].composition_key()
        });
        let colour = if ok || to.is_none() {
            crate::render::BLUE
        } else {
            Color32::from_rgb(200, 40, 40)
        };
        p.extend(eframe::egui::Shape::dashed_line(
            &[o + a * z, o + q * z],
            Stroke::new(1.5, colour),
            5.,
            3.,
        ));
        if from < d.atoms.len() {
            ring(from, colour);
        }
        if let (Some(t), true) = (to, ok) {
            if t < d.atoms.len() {
                ring(t, colour);
            }
        }
        return;
    }
    let Some(i) = crate::bonds::pick_atom(d, q, e.zoom) else {
        return;
    };
    let n = d.atoms[i].map;
    if n == 0 {
        ring(i, crate::render::BLUE);
        return;
    }
    for j in partners(d, i) {
        ring(j, PARTNER);
    }
    ring(i, crate::render::BLUE);
}
/// Atoms other than `i` carrying `i`'s map number.
pub fn partners(d: &Doc, i: usize) -> Vec<usize> {
    let n = d.atoms[i].map;
    if n == 0 {
        return vec![];
    }
    (0..d.atoms.len())
        .filter(|&j| j != i && d.atoms[j].map == n)
        .collect()
}

impl Editor {
    /// Structure ▸ Map Reaction Atoms.
    pub fn map_reaction_atoms(&mut self) -> usize {
        let mut d = self.doc.clone();
        let steps = scope_steps(&d, &self.selection.atoms, &self.selection.arrows);
        if steps.is_empty() {
            self.status = "Draw molecules on both sides of a reaction arrow".into();
            return 0;
        }
        let n = map_steps(&mut d, &steps);
        self.cmds.action = Some("Map Reaction Atoms".into());
        self.change(d);
        self.status = format!("Mapped {n} atom pairs in {} steps", steps.len());
        n
    }
    /// Structure ▸ Clear Reaction Map: the selected scheme's atoms (all
    /// atoms when nothing is selected).
    pub fn clear_reaction_map(&mut self) -> usize {
        let mut d = self.doc.clone();
        let s = &self.selection;
        let ids: Vec<usize> = if s.atoms.is_empty() && s.arrows.is_empty() {
            (0..d.atoms.len()).collect()
        } else {
            let mut v = vec![];
            for k in scope_steps(&d, &s.atoms, &s.arrows) {
                if let Some([l, r]) = sides(&d, k) {
                    v.extend(l);
                    v.extend(r)
                }
            }
            v
        };
        let mut n = 0;
        for &i in &ids {
            if d.atoms[i].map != 0 {
                n += 1
            }
            d.atoms[i].map = 0;
            d.atoms[i].rxn.auto_map = false
        }
        self.cmds.action = Some("Clear Reaction Map".into());
        self.change(d);
        self.status = format!("Cleared {n} atom maps");
        n
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::editor::Tool;

    fn mapped() -> Doc {
        let text =
            std::fs::read_to_string(concat!(env!("CARGO_MANIFEST_DIR"), "/examples/mapped.smi"))
                .unwrap();
        Doc::parse(text.trim(), "smi").unwrap()
    }
    fn maps(d: &Doc) -> Vec<u16> {
        d.atoms.iter().map(|a| a.map).collect()
    }

    #[test]
    fn two_drags_reproduce_the_stored_mapping() {
        let stored = mapped();
        let want = maps(&stored);
        assert!(want.iter().all(|&n| n != 0), "{want:?}");
        let mut e = Editor {
            doc: stored.clone(),
            ..Default::default()
        };
        assert!(e.map_reaction_atoms() == 0 || maps(&e.doc) == want);
        e.selection = Default::default();
        e.clear_reaction_map();
        assert!(e.doc.atoms.iter().all(|a| a.map == 0));
        // The partner of each atom in the stored file.
        let partner = |i: usize| {
            (0..stored.atoms.len())
                .find(|&j| j != i && stored.atoms[j].map == stored.atoms[i].map)
                .unwrap()
        };
        let carbons: Vec<usize> = (0..stored.atoms.len())
            .filter(|&i| stored.atoms[i].e == "C" && sides(&stored, 0).unwrap()[0].contains(&i))
            .collect();
        let mut by_map = carbons.clone();
        by_map.sort_by_key(|&i| stored.atoms[i].map);
        e.tool = Tool::AtomMap;
        for &i in &by_map {
            let (p, q) = (e.doc.atoms[i].p, e.doc.atoms[partner(i)].p);
            let (d, _) = e.gesture(Tool::AtomMap, p, q, false);
            e.change(d);
        }
        // Map Reaction Atoms (auto-suggest) completes it.
        e.map_reaction_atoms();
        assert_eq!(maps(&e.doc), want);
        for &i in &by_map {
            assert!(!e.doc.atoms[i].rxn.auto_map);
        }
        // Hovering a mapped atom finds its partner.
        assert_eq!(partners(&e.doc, by_map[0]), vec![partner(by_map[0])]);
        // Dragging to empty space clears that atom's mapping.
        let p = e.doc.atoms[by_map[0]].p;
        let (d, _) = e.gesture(Tool::AtomMap, p, p + emath::vec2(0., 300.), false);
        assert_eq!(d.atoms[by_map[0]].map, 0);
        assert_eq!(d.atoms[partner(by_map[0])].map, 0);
        assert_eq!(d.atoms.iter().filter(|a| a.map != 0).count(), 4);
    }

    #[test]
    fn invalid_drags_change_nothing() {
        let mut d = mapped();
        for a in &mut d.atoms {
            a.map = 0
        }
        let [l, r] = sides(&d, 0).unwrap();
        // Same side.
        assert!(drag(&mut d.clone(), l[0], Some(l[1])).is_err());
        // Different elements.
        let c = *l.iter().find(|&&i| d.atoms[i].e == "C").unwrap();
        let o = *r.iter().find(|&&i| d.atoms[i].e == "O").unwrap();
        assert!(drag(&mut d.clone(), c, Some(o)).is_err());
        // A manual pair survives automatic mapping.
        let c2 = *r.iter().find(|&&i| d.atoms[i].e == "C").unwrap();
        drag(&mut d, c, Some(c2)).unwrap();
        assert_eq!(d.atoms[c].map, d.atoms[c2].map);
        map_steps(&mut d, &[0]);
        assert_eq!(d.atoms[c].map, d.atoms[c2].map);
        assert!(!d.atoms[c].rxn.auto_map);
    }

    /// Three molecules in a row with an arrow between each pair.
    fn two_steps(smiles: [&str; 3]) -> Doc {
        let mut d = Doc::default();
        for (k, s) in smiles.iter().enumerate() {
            let m = Doc::from_smiles(s).unwrap();
            let (lo, hi) = m.bounds();
            let shift = emath::vec2(400. * k as f32, 0.) - (lo + hi) * 0.5;
            let base = d.atoms.len();
            for a in &m.atoms {
                let mut a = a.clone();
                a.p += shift;
                d.atoms.push(a)
            }
            for &Bond(a, b, o) in &m.bonds {
                d.link(a + base, b + base, o);
            }
        }
        for x in [120., 520.] {
            d.arrows.push(crate::arrows::Shaft::new(
                emath::vec2(x, 0.),
                emath::vec2(x + 160., 0.),
                Default::default(),
            ));
        }
        d
    }

    #[test]
    fn whole_scheme_numbers_carry_through_intermediates() {
        let mut e = Editor {
            doc: two_steps(["NCCO", "NCC=O", "NCC(=O)Cl"]),
            ..Default::default()
        };
        assert_eq!(scope_steps(&e.doc, &[], &[]), vec![0, 1]);
        // Both steps at once: 4 pairs in step 1, 4 in step 2.
        assert_eq!(e.map_reaction_atoms(), 8);
        let d = &e.doc;
        let n: Vec<usize> = (0..d.atoms.len())
            .filter(|&i| d.atoms[i].e == "N")
            .collect();
        assert_eq!(n.len(), 3);
        // The nitrogen keeps one number from start to end.
        let m = d.atoms[n[0]].map;
        assert!(m != 0 && n.iter().all(|&i| d.atoms[i].map == m));
        // Every mapped number is used once per molecule.
        let cl = d.atoms.iter().position(|a| a.e == "Cl").unwrap();
        assert_eq!(d.atoms[cl].map, 0);
        // Selecting one arrow maps its connected scheme too.
        e.clear_reaction_map();
        e.selection.arrows = vec![1];
        assert_eq!(e.map_reaction_atoms(), 8);
        // Clear Reaction Map with the arrow selected clears every step.
        e.clear_reaction_map();
        assert!(e.doc.atoms.iter().all(|a| a.map == 0 && !a.rxn.auto_map));
    }
}
