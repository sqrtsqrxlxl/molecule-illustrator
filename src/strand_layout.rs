//! Strand layout by label width (R17-2).
//!
//! `bio_display::layout_rows` puts the residues of a row one residue step
//! (`biopoly::step`) apart. That suits three-letter amino acids and the
//! natural nucleotides (`Ala`, `DNAC`), but the labels generated for
//! modified nucleotides (`LR(A)`, `sP-MOE(T)`, `sOMeRNAG`) are two to four
//! times as wide, and a pasted gapmer drew every label over its neighbours.
//! Here each residue moves right, never left, until its letters clear the
//! letters of the residues before it in the row; termini and the BLOB at a
//! chain end move out past the widened ends the same way.
//!
//! Letters are measured from the marks the drawing itself paints
//! (`labels::label_marks_nb`, `labeltext::marks`, the NH2/COOH terminus
//! marks) with the same advances the screen and the exports use, so what
//! is laid out apart is drawn apart. Each letter's box is its ink, not its
//! advance: trimmed by the side bearings (0.06 em a side) and, upright, by
//! the letter class (capitals and ascenders ±0.30 em about the text
//! centre, x-height letters from −0.12 em, descenders and brackets down to
//! +0.52 em). With that box the zig-zag of the natural strands, whose
//! levels are 0.61 em apart, still interleaves as before, while a label
//! with brackets or descenders is kept clear of both neighbours.
use crate::biopoly::Chain;
use crate::model::Doc;
use crate::render::Mark;
use eframe::egui::{vec2, Rect, Vec2 as V};

/// Residues of the same row looked back at: far enough for a label three
/// residue steps wide.
const LOOK: usize = 4;

/// Clearance between the letters of neighbouring labels, in em of the
/// document's label size.
const PAD_EM: f32 = 0.04;

/// Vertical ink of character `c`, in em from the text centre (down is +).
fn band(c: char) -> (f32, f32) {
    match c {
        '(' | ')' | '[' | ']' | '{' | '}' | '|' => (-0.36, 0.52),
        // Descenders as the x-height letters: the natural zig-zag of
        // three-letter residues (`Asp` over `Leu`) has always let them
        // reach the other level, and moving every peptide is not wanted.
        'a' | 'c' | 'g' | 'j' | 'p' | 'q' | 'y' | 'e' | 'i' | 'm' | 'n' | 'o' | 'r' | 's' | 'u' | 'v' | 'w' | 'x' | 'z' => (-0.12, 0.30),
        '-' | '−' | '–' | '+' | '=' | '~' | '•' | '·' => (-0.05, 0.20),
        '\'' | '"' | '′' | '″' | '‘' | '’' | '*' | '^' | '°' => (-0.36, -0.08),
        ',' | '.' | '_' => (0.18, 0.45),
        _ => (-0.30, 0.30),
    }
}

/// Ink boxes of the characters of `text` drawn at `size` with its advance
/// box starting at `x0` and its centre line at `cy`.
fn char_inks(out: &mut Vec<Rect>, text: &str, size: f32, font: Option<&str>, flags: u8, x0: f32, cy: f32) {
    let adv = crate::captions::advances(text, flags, size, font);
    let mut x = x0;
    for (c, w) in text.chars().zip(adv) {
        if !c.is_whitespace() && w > 0. {
            let side = (0.06 * size).min(w * 0.2);
            let (t, b) = band(c);
            out.push(Rect::from_min_max(
                emath::pos2(x + side, cy + t * size),
                emath::pos2(x + w - side, cy + b * size),
            ));
        }
        x += w
    }
}

/// The marks atom `i` draws for its label, as `Doc::base_marks` draws them.
fn label_marks(d: &Doc, i: usize, termini: &[(usize, &'static str)]) -> Vec<Mark> {
    let a = &d.atoms[i];
    if let Some(m) = crate::bio_display::terminus_marks(d, i, false, termini) {
        return m;
    }
    if let Some(m) = crate::labeltext::marks(d, i) {
        return m;
    }
    if (crate::labels::custom(&a.e) || crate::textfmt::plain(a)) && !crate::query::relabeled(a) {
        let nb: Vec<(usize, usize)> = d
            .bonds
            .iter()
            .enumerate()
            .filter(|(_, b)| b.0 == i || b.1 == i)
            .map(|(k, b)| (b.0 + b.1 - i, k))
            .collect();
        let mut m = crate::labels::label_marks_nb(d, i, false, &nb);
        crate::gestures::turn_label(a, &mut m);
        return m;
    }
    vec![Mark::Text(a.p, crate::query::label(a), d.style.label, crate::render::INK)]
}

/// Ink boxes of the label of atom `i`, relative to the atom.
pub fn ink(d: &Doc, i: usize, termini: &[(usize, &'static str)]) -> Vec<Rect> {
    let Some(a) = d.atoms.get(i) else { return vec![] };
    let mut out = vec![];
    for m in label_marks(d, i, termini) {
        match m {
            Mark::Text(p, t, size, _) => {
                let w: f32 = crate::captions::advances(&t, 0, size, None).iter().sum();
                char_inks(&mut out, &t, size, None, 0, p.x - w / 2., p.y)
            }
            Mark::CaptionSpan(s) if s.angle == 0. => {
                char_inks(&mut out, &s.text, s.size, s.font.as_deref(), s.flags, s.p.x, s.p.y - 0.03 * s.size)
            }
            Mark::CaptionSpan(s) => {
                // A turned span: the square its turned box sweeps.
                let c = s.p + vec2(s.width() * 0.5, 0.);
                let r = vec2(s.width(), s.size * 0.72).length() * 0.5;
                out.push(Rect::from_center_size(emath::pos2(c.x, c.y), V::splat(2. * r)))
            }
            _ => {}
        }
    }
    let off = a.p;
    out.into_iter().map(|r| r.translate(-off)).collect()
}

/// The ink of every residue and terminus of `c`, by atom index.
fn inks(d: &Doc, c: &Chain) -> Vec<(usize, Vec<Rect>)> {
    let termini = crate::bio_display::termini_texts(d);
    c.residues
        .iter()
        .chain(c.n_term.iter())
        .chain(c.c_term.iter())
        .filter(|&&i| i < d.atoms.len())
        .map(|&i| (i, ink(d, i, &termini)))
        .collect()
}

fn of(all: &[(usize, Vec<Rect>)], i: usize) -> &[Rect] {
    all.iter().find(|x| x.0 == i).map_or(&[], |x| &x.1)
}

/// The smallest `t ≥ t0` at which boxes `moving`, placed at `origin +
/// dir·t`, overlap none of `fixed` (each box list with its position).
/// `dir` is a unit vector.
pub fn first_clear(fixed: &[(V, &[Rect])], moving: &[Rect], origin: V, dir: V, t0: f32) -> f32 {
    // Per pair, the open interval of t over which the boxes overlap.
    let mut spans: Vec<(f32, f32)> = vec![];
    let axis = |lo_f: f32, hi_f: f32, lo_m: f32, hi_m: f32, o: f32, v: f32| -> Option<(f32, f32)> {
        // Overlap when lo_f < o + v t + hi_m and o + v t + lo_m < hi_f.
        if v.abs() < 1e-6 {
            return (lo_f < o + hi_m && o + lo_m < hi_f).then_some((f32::NEG_INFINITY, f32::INFINITY));
        }
        let a = (lo_f - o - hi_m) / v;
        let b = (hi_f - o - lo_m) / v;
        Some((a.min(b), a.max(b)))
    };
    for (p, boxes) in fixed {
        for f in boxes.iter() {
            let f = f.translate(*p);
            for m in moving {
                let Some(x) = axis(f.min.x, f.max.x, m.min.x, m.max.x, origin.x, dir.x) else { continue };
                let Some(y) = axis(f.min.y, f.max.y, m.min.y, m.max.y, origin.y, dir.y) else { continue };
                let (lo, hi) = (x.0.max(y.0), x.1.min(y.1));
                if lo < hi {
                    spans.push((lo, hi))
                }
            }
        }
    }
    spans.sort_by(|a, b| a.0.total_cmp(&b.0));
    let mut t = t0;
    // Step past every interval that holds t until none does (t only grows,
    // so this ends after at most one step per interval).
    for _ in 0..=spans.len() {
        let mut moved = false;
        for &(lo, hi) in &spans {
            if lo < t && t < hi && hi.is_finite() {
                t = hi;
                moved = true
            }
        }
        if !moved {
            break;
        }
    }
    t
}

/// Boxes widened by `pad` along x.
fn padded(boxes: &[Rect], pad: f32) -> Vec<Rect> {
    boxes.iter().map(|r| r.expand2(vec2(pad * 0.5, 0.))).collect()
}

/// Moves the residues of `chain` (already in their rows, `rows[k]` the row
/// of residue k) right so that no label overlaps one before it in its row.
/// Each residue keeps at least the distance it had from the one before it,
/// so short labels stay exactly where the rows put them.
pub fn spread(d: &mut Doc, chain: &Chain, rows: &[usize]) {
    let n = chain.residues.len();
    if n < 2 || rows.len() != n || chain.residues.iter().any(|&i| i >= d.atoms.len()) {
        return;
    }
    let base: Vec<V> = chain.residues.iter().map(|&i| d.atoms[i].p).collect();
    let pad = PAD_EM * d.style.label;
    let mut all = inks(d, chain);
    // Labels may read differently once their neighbours are in a row (an
    // end label turns to face its bond): measure again until they agree.
    for _ in 0..3 {
        let mut shift = 0.;
        for k in 0..n {
            if k == 0 || rows[k] != rows[k - 1] {
                shift = 0.;
                d.atoms[chain.residues[k]].p = base[k];
                continue;
            }
            let fixed: Vec<(V, &[Rect])> = (k.saturating_sub(LOOK)..k)
                .filter(|&j| rows[j] == rows[k])
                .map(|j| (d.atoms[chain.residues[j]].p, of(&all, chain.residues[j])))
                .collect();
            let moving = padded(of(&all, chain.residues[k]), pad);
            let x = first_clear(&fixed, &moving, vec2(0., base[k].y), vec2(1., 0.), base[k].x + shift);
            shift = x - base[k].x;
            d.atoms[chain.residues[k]].p = vec2(x, base[k].y);
        }
        let again = inks(d, chain);
        if again == all {
            break;
        }
        all = again;
    }
}

/// Moves the drawn termini of `chain` out past the labels at its ends
/// (they start one residue step from the end residue).
pub fn clear_termini(d: &mut Doc, chain: &Chain) {
    if chain.residues.is_empty() || chain.atoms().iter().any(|&i| i >= d.atoms.len()) {
        return;
    }
    let pad = PAD_EM * d.style.label;
    let all = inks(d, chain);
    let n = chain.residues.len();
    for (t, ends, dir) in [
        (chain.n_term, &chain.residues[..LOOK.min(n)], vec2(-1., 0.)),
        (chain.c_term, &chain.residues[n.saturating_sub(LOOK)..], vec2(1., 0.)),
    ] {
        let Some(t) = t else { continue };
        let p = d.atoms[t].p;
        let fixed: Vec<(V, &[Rect])> = ends.iter().map(|&j| (d.atoms[j].p, of(&all, j))).collect();
        let moving = padded(of(&all, t), pad);
        let along = first_clear(&fixed, &moving, vec2(0., p.y), dir, p.x * dir.x);
        d.atoms[t].p = vec2(along * dir.x, p.y);
    }
}

/// How far along unit `dir` from residue `r` the box of BLOB `b` goes so
/// that it clears the labels of `near` (residues, with `r`), at least `t0`.
/// The BLOB's box is its label's ink plus the frame `blob::marks` draws.
pub fn blob_distance(d: &Doc, r: usize, b: usize, near: &[usize], dir: V, t0: f32) -> f32 {
    if r >= d.atoms.len() || b >= d.atoms.len() || dir.length() < 1e-6 {
        return t0;
    }
    let termini = crate::bio_display::termini_texts(d);
    let frame = (d.style.label * 0.15).max(1.) + PAD_EM * d.style.label;
    let mut moving = ink(d, b, &termini);
    if moving.is_empty() {
        let s = d.style.label.max(6.);
        moving.push(Rect::from_center_size(emath::pos2(0., 0.), vec2(s, 1.3 * s)))
    }
    let bounds = moving.iter().fold(Rect::NOTHING, |acc, r| acc.union(*r)).expand(frame);
    let near_inks: Vec<(usize, Vec<Rect>)> = near.iter().filter(|&&j| j < d.atoms.len()).map(|&j| (j, ink(d, j, &termini))).collect();
    let fixed: Vec<(V, &[Rect])> = near_inks.iter().map(|(j, v)| (d.atoms[*j].p, v.as_slice())).collect();
    first_clear(&fixed, &[bounds], d.atoms[r].p, dir.normalized(), t0)
}

/// Label boxes (ink, absolute) of every residue and terminus of every chain
/// of `d` that overlap another label of the same chain: (atom, atom).
#[cfg(test)]
pub fn overlaps(d: &Doc) -> Vec<(usize, usize)> {
    let mut out = vec![];
    for c in crate::biopoly::chains(d) {
        let all = inks(d, &c);
        let abs: Vec<(usize, Vec<Rect>)> =
            all.iter().map(|(i, v)| (*i, v.iter().map(|r| r.translate(d.atoms[*i].p)).collect())).collect();
        for x in 0..abs.len() {
            for y in x + 1..abs.len() {
                let hit = abs[x].1.iter().any(|a| abs[y].1.iter().any(|b| a.intersects(*b) && a.intersect(*b).area() > 1e-3));
                if hit {
                    out.push((abs[x].0, abs[y].0))
                }
            }
        }
    }
    out
}
