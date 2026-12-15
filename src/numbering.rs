//! Persistent atom labels. Reaction maps and temporary indices are independent.
use crate::{
    editor::{Editor, Tool},
    model::{Bond, Doc},
    render::{Mark, BLUE},
};
use eframe::egui::*;
use serde::{Deserialize, Serialize};
use std::collections::{HashMap, HashSet};

#[derive(Clone, Debug, Default, PartialEq, Serialize, Deserialize)]
#[serde(default)]
pub struct Number {
    pub text: String,
    pub hidden: bool,
    pub offset: Option<Vec2>,
}
impl Number {
    pub fn empty(&self) -> bool {
        self.text.is_empty()
    }
    pub fn valid(&self) -> bool {
        self.text.chars().count() <= 64
            && !self.text.chars().any(char::is_control)
            && self
                .offset
                .is_none_or(|d| d.is_finite() && d.length() <= 10001.)
    }
    pub fn visible(&self) -> bool {
        !self.hidden && !self.empty()
    }
    pub fn set(&mut self, text: String) {
        self.text = text;
        self.hidden = false
    }
    pub fn size(&self) -> Vec2 {
        vec2(self.text.chars().count() as f32 * 7. + 3., 14.)
    }
}
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub enum Series {
    #[default]
    Decimal,
    Upper,
    Lower,
    Roman,
    /// α, β, γ … (WP-B atom number styles); after ω the letters repeat
    /// with primes.
    Greek,
}
impl Series {
    fn label(self, mut n: usize) -> String {
        match self {
            Self::Decimal => n.to_string(),
            Self::Upper | Self::Lower => {
                let base = if self == Self::Upper { b'A' } else { b'a' };
                let mut s = String::new();
                while n > 0 {
                    n -= 1;
                    s.insert(0, char::from(base + (n % 26) as u8));
                    n /= 26
                }
                s
            }
            Self::Greek => {
                const GREEK: [char; 24] = [
                    'α', 'β', 'γ', 'δ', 'ε', 'ζ', 'η', 'θ', 'ι', 'κ', 'λ', 'μ', 'ν', 'ξ', 'ο',
                    'π', 'ρ', 'σ', 'τ', 'υ', 'φ', 'χ', 'ψ', 'ω',
                ];
                let k = n.max(1) - 1;
                let mut s = GREEK[k % 24].to_string();
                for _ in 0..k / 24 {
                    s.push('′')
                }
                s
            }
            Self::Roman => {
                if n > 3999 {
                    return n.to_string();
                }
                let mut s = String::new();
                for (v, t) in [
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
                ] {
                    while n >= v {
                        s += t;
                        n -= v
                    }
                }
                s
            }
        }
    }
}
pub struct Numbering {
    pub next: usize,
    pub series: Series,
    pub prefix: String,
    pub suffix: String,
    pub reverse: bool,
    pub skip_h: bool,
    pub custom: String,
    pub restart: bool,
}
impl Default for Numbering {
    fn default() -> Self {
        Self {
            next: 1,
            series: Series::Decimal,
            prefix: String::new(),
            suffix: String::new(),
            reverse: false,
            skip_h: true,
            custom: String::new(),
            restart: false,
        }
    }
}
impl Numbering {
    pub fn label(&self, n: usize) -> String {
        format!("{}{}{}", self.prefix, self.series.label(n), self.suffix)
    }
    pub fn assign(&self, d: &mut Doc, ids: &[usize]) -> usize {
        let targets: HashSet<_> = ids
            .iter()
            .copied()
            .filter(|&i| !self.skip_h || d.atoms[i].e != "H")
            .collect();
        let mut next = self.next;
        let groups = if self.restart {
            d.groups()
        } else {
            vec![(0..d.atoms.len()).collect()]
        };
        for mut group in groups {
            let mut taken: HashSet<_> = group
                .iter()
                .filter(|i| !targets.contains(i))
                .map(|&i| d.atoms[i].number.text.clone())
                .collect();
            if self.reverse {
                group.reverse()
            }
            let mut n = self.next;
            for i in group.into_iter().filter(|i| targets.contains(i)) {
                while taken.contains(&self.label(n)) {
                    n += 1
                }
                let text = self.label(n);
                taken.insert(text.clone());
                d.atoms[i].number.set(text);
                n += 1
            }
            next = next.max(n)
        }
        next
    }
}
fn box_at(p: Vec2, size: Vec2) -> Rect {
    Rect::from_center_size(p.to_pos2(), size)
}
fn bucket(p: Vec2) -> (i32, i32) {
    ((p.x / 64.).floor() as i32, (p.y / 64.).floor() as i32)
}
impl Doc {
    // Keep annotation extents out of the geometry used to classify reaction sides.
    pub fn drawing_bounds(&self) -> (Vec2, Vec2) {
        let (mut lo, mut hi) = self.bounds();
        for a in &self.atoms {
            if !a.number.visible() {
                continue;
            }
            let pad = a.number.size() * 0.5;
            if let Some(offset) = a.number.offset {
                lo = lo.min(a.p + offset - pad);
                hi = hi.max(a.p + offset + pad)
            } else {
                let room = Vec2::splat(30.) + pad * 2.;
                lo = lo.min(a.p - room);
                hi = hi.max(a.p + room)
            }
        }
        (lo, hi)
    }
    pub fn label_positions(&self, marks: &[Mark]) -> Vec<(usize, Vec2)> {
        if !self.atoms.iter().any(|a| a.number.visible()) {
            return vec![];
        }
        let mut adj = vec![vec![]; self.atoms.len()];
        for &Bond(i, j, _) in &self.bonds {
            let u = (self.atoms[j].p - self.atoms[i].p).normalized();
            adj[i].push(u);
            adj[j].push(-u)
        }
        let mut obstacles: HashMap<_, Vec<Rect>> = HashMap::new();
        let add = |grid: &mut HashMap<_, Vec<Rect>>, p: Vec2, size: Vec2| {
            grid.entry(bucket(p)).or_default().push(box_at(p, size));
        };
        for m in marks {
            match m {
                Mark::Text(p, t, s, _) => add(
                    &mut obstacles,
                    *p,
                    vec2(*s * 0.62 * t.chars().count() as f32, *s),
                ),
                Mark::Dot(p, _, _) => add(&mut obstacles, *p, Vec2::splat(5.)),
                _ => {}
            }
        }
        let mut out = vec![];
        for (i, a) in self.atoms.iter().enumerate() {
            add(&mut obstacles, a.p, Vec2::splat(9.));
            if a.number.visible() {
                if let Some(v) = a.number.offset {
                    add(&mut obstacles, a.p + v, a.number.size());
                    out.push((i, a.p + v))
                }
            }
        }
        for (i, a) in self.atoms.iter().enumerate() {
            if !a.number.visible() || a.number.offset.is_some() {
                continue;
            }
            let size = a.number.size();
            let mut best = (f32::INFINITY, a.p);
            for j in 0..16 {
                let u = Vec2::angled(std::f32::consts::TAU * (j as f32 / 16. - 0.25));
                let align = adj[i].iter().map(|v| v.dot(u)).fold(-1f32, f32::max);
                for extra in [0., 8., 16.] {
                    let p = a.p + u * (17. + extra + u.x.abs() * (size.x - 10.) * 0.5);
                    let rect = box_at(p, size);
                    let (x, y) = bucket(p);
                    let mut cost = align * 8. + extra * 0.22;
                    for x in x - 1..=x + 1 {
                        for y in y - 1..=y + 1 {
                            if let Some(list) = obstacles.get(&(x, y)) {
                                for b in list {
                                    if rect.intersects(*b) {
                                        cost += 25. + rect.intersect(*b).area()
                                    }
                                }
                            }
                        }
                    }
                    if cost < best.0 {
                        best = (cost, p)
                    }
                }
            }
            out.push((i, best.1));
            add(&mut obstacles, best.1, size)
        }
        out
    }
    pub fn label_hit(&self, p: Vec2) -> Option<(usize, Vec2)> {
        if !self.atoms.iter().any(|a| a.number.visible()) {
            return None;
        }
        self.label_positions(&self.base_marks(false))
            .into_iter()
            .rev()
            .find(|&(i, c)| {
                box_at(c, self.atoms[i].number.size())
                    .expand(2.)
                    .contains(p.to_pos2())
            })
    }
    pub fn marks(&self, colored: bool) -> Vec<Mark> {
        let mut items = self.base_marks(colored);
        for (i, p) in self.label_positions(&items) {
            items.push(Mark::Text(p, self.atoms[i].number.text.clone(), 12., BLUE))
        }
        items.extend(crate::textfmt::id_marks(self));
        items
    }
}
impl Editor {
    pub fn click_number(&mut self, p: Vec2, remove: bool) {
        let Some(i) = self
            .doc
            .near(p, 12.)
            .or_else(|| self.doc.label_hit(p).map(|x| x.0))
        else {
            return;
        };
        let mut d = self.doc.clone();
        if remove {
            d.atoms[i].number = Number::default()
        } else {
            let mut counter = std::mem::take(&mut self.numbers);
            let skip = counter.skip_h;
            counter.skip_h = false;
            counter.next = counter.assign(&mut d, &[i]);
            counter.skip_h = skip;
            self.numbers = counter
        }
        self.selection = Default::default();
        self.selection.atoms.push(i);
        self.numbers.custom = d.atoms[i].number.text.clone();
        self.change(d)
    }
    pub fn start_numbering(&mut self) {
        self.tool = Tool::Number;
        self.numbers.custom = self
            .selection
            .atoms
            .first()
            .map(|&i| self.doc.atoms[i].number.text.clone())
            .unwrap_or_default();
    }
    pub fn number_ui(&mut self, ui: &mut Ui) {
        let mut d = self.doc.clone();
        let selected = &self.selection.atoms;
        let ids: Vec<usize> = if selected.is_empty() {
            (0..d.atoms.len()).collect()
        } else {
            selected.clone()
        };
        let n = &mut self.numbers;
        ui.horizontal_wrapped(|ui| {
            ui.strong("Atom numbering");
            ui.add(
                DragValue::new(&mut n.next)
                    .range(1..=999999)
                    .prefix("Next "),
            );
            ComboBox::from_id_salt("series")
                .width(80.)
                .selected_text(n.series.label(n.next))
                .show_ui(ui, |ui| {
                    for (series, name) in [
                        (Series::Decimal, "1, 2, 3"),
                        (Series::Upper, "A, B, C"),
                        (Series::Lower, "a, b, c"),
                        (Series::Roman, "I, II, III"),
                        (Series::Greek, "α, β, γ"),
                    ] {
                        ui.selectable_value(&mut n.series, series, name);
                    }
                });
            ui.add(
                TextEdit::singleline(&mut n.prefix)
                    .char_limit(12)
                    .hint_text("Prefix")
                    .desired_width(58.),
            );
            ui.add(
                TextEdit::singleline(&mut n.suffix)
                    .char_limit(12)
                    .hint_text("Suffix")
                    .desired_width(58.),
            );
            n.prefix.retain(|c| !c.is_control());
            n.suffix.retain(|c| !c.is_control());
            ui.checkbox(&mut n.reverse, "Reverse");
            ui.checkbox(&mut n.skip_h, "Skip H");
            ui.checkbox(&mut n.restart, "Restart per molecule");
            if ui
                .button(if selected.is_empty() {
                    "Number all"
                } else {
                    "Number selected"
                })
                .clicked()
            {
                n.next = n.assign(&mut d, &ids)
            }
            if ui.button("Done").clicked() {
                self.tool = Tool::Select
            }
        });
        ui.horizontal_wrapped(|ui| {
            if let [i] = selected.as_slice() {
                ui.label(format!("Atom {}", i + 1));
                ui.add(
                    TextEdit::singleline(&mut n.custom)
                        .char_limit(64)
                        .desired_width(98.)
                        .hint_text("Custom label"),
                );
                n.custom.retain(|c| !c.is_control());
                if ui
                    .add_enabled(!n.custom.trim().is_empty(), Button::new("Set label"))
                    .clicked()
                {
                    d.atoms[*i].number.set(n.custom.trim().into())
                }
            }
            let scope = if selected.is_empty() {
                "all"
            } else {
                "selected"
            };
            for cmd in ["Show", "Hide", "Clear", "Reposition"] {
                if ui.button(format!("{cmd} {scope}")).clicked() {
                    for &i in &ids {
                        let label = &mut d.atoms[i].number;
                        if label.empty() {
                            continue;
                        }
                        match cmd {
                            "Clear" => *label = Number::default(),
                            "Reposition" => label.offset = None,
                            _ => label.hidden = cmd == "Hide",
                        }
                    }
                }
            }
            ui.small("Click atoms in order. Shift-click clears a label. Drag a label with Select.");
        });
        self.change(d)
    }
}
