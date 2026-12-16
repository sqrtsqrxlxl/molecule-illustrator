//! Colour merge on paste and insert (R4-8). A drawing that comes from
//! another document brings its colours into this document's palette, as
//! the reference program does:
//!
//! - black and the source document's foreground become this document's
//!   foreground (the object simply has no colour of its own);
//! - every other colour is added to `Doc::palette` while it has room
//!   (`colors::MAX_PALETTE`);
//! - beyond the cap, a colour is replaced by the nearest palette colour (or
//!   the foreground, whichever is closer), so the palette never overflows.
use crate::{
    colors::{Rgb, MAX_PALETTE},
    model::Doc,
};

/// Squared RGB distance.
fn distance(a: Rgb, b: Rgb) -> i32 {
    (0..3).map(|i| (a[i] as i32 - b[i] as i32).pow(2)).sum()
}

struct Merge {
    palette: Vec<Rgb>,
    ink: Rgb,
    source_ink: Rgb,
}
impl Merge {
    /// The colour `c` maps to; `None` is the document foreground.
    fn map(&mut self, c: Rgb) -> Option<Rgb> {
        if c == [0, 0, 0] || c == self.source_ink || c == self.ink {
            return None;
        }
        if self.palette.contains(&c) {
            return Some(c);
        }
        if self.palette.len() < MAX_PALETTE {
            self.palette.push(c);
            return Some(c);
        }
        let nearest = *self.palette.iter().min_by_key(|&&p| distance(p, c))?;
        (distance(nearest, c) < distance(self.ink, c)).then_some(nearest)
    }
    fn option(&mut self, c: &mut Option<Rgb>) {
        if let Some(rgb) = *c {
            *c = self.map(rgb)
        }
    }
    fn solid(&mut self, c: &mut Rgb) {
        *c = self.map(*c).unwrap_or(self.ink)
    }
}

/// Remaps the colours of `incoming` for `target` and returns `target`'s
/// palette with the new colours added.
pub fn merge(target: &Doc, incoming: &mut Doc) -> Vec<Rgb> {
    let mut m = Merge {
        palette: target.palette.clone(),
        ink: target.style.ink,
        source_ink: incoming.style.ink,
    };
    // The source palette's own entries come first, in their order.
    for c in incoming.palette.clone() {
        m.map(c);
    }
    for a in &mut incoming.atoms {
        m.option(&mut a.color)
    }
    for b in &mut incoming.bond_meta {
        m.option(&mut b.color)
    }
    for a in &mut incoming.arrows {
        m.option(&mut a.5.color)
    }
    for f in &mut incoming.figures {
        m.solid(&mut f.pen.rgb);
        if f.pen.filled {
            m.solid(&mut f.pen.fill)
        }
    }
    for n in &mut incoming.notes {
        let mut faces = n.faces();
        if faces.iter().any(|f| f.color.is_some()) {
            for f in &mut faces {
                m.option(&mut f.color)
            }
            n.set_faces(&faces)
        }
    }
    incoming.palette = m.palette.clone();
    incoming.style.ink = m.ink;
    m.palette
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::editor::Editor;

    #[test]
    fn colours_join_the_palette_and_black_becomes_foreground() {
        let target = Doc {
            palette: vec![[200, 0, 0]],
            ..Default::default()
        };
        let mut d = Doc::from_smiles("CCO").unwrap();
        d.atoms[0].color = Some([0, 0, 0]);
        d.atoms[1].color = Some([0, 128, 0]);
        d.atoms[2].color = Some([200, 0, 0]);
        d.meta_mut(0).color = Some([0, 0, 255]);
        let palette = merge(&target, &mut d);
        assert_eq!(palette, vec![[200, 0, 0], [0, 128, 0], [0, 0, 255]]);
        assert_eq!(d.atoms[0].color, None);
        assert_eq!(d.atoms[1].color, Some([0, 128, 0]));
        assert_eq!(d.meta(0).color, Some([0, 0, 255]));
    }

    #[test]
    fn beyond_the_cap_colours_go_to_the_nearest_entry() {
        let target = Doc {
            palette: (0..MAX_PALETTE as u8).map(|k| [k * 12, 0, 0]).collect(),
            ..Default::default()
        };
        let mut d = Doc::from_smiles("CC").unwrap();
        d.atoms[0].color = Some([97, 3, 0]);
        d.atoms[1].color = Some([30, 200, 210]);
        let palette = merge(&target, &mut d);
        assert_eq!(palette.len(), MAX_PALETTE);
        assert_eq!(d.atoms[0].color, Some([96, 0, 0]));
        // Closer to the default foreground than to any red: drawn in foreground.
        let ink = target.style.ink;
        let nearest_red = target.palette.iter().map(|&p| distance(p, [30, 200, 210])).min().unwrap();
        assert_eq!(d.atoms[1].color.is_none(), distance(ink, [30, 200, 210]) < nearest_red);
    }

    #[test]
    fn insert_adds_colours_in_the_same_undo_step() {
        let mut e = Editor {
            doc: Doc::from_smiles("C").unwrap(),
            ..Default::default()
        };
        let mut d = Doc::from_smiles("CN").unwrap();
        d.atoms[1].color = Some([10, 120, 230]);
        let pen = crate::figures::Pen {
            rgb: [0, 0, 0],
            ..Default::default()
        };
        d.figures.push(crate::figures::Figure::new(
            crate::figures::FigureKind::Rectangle,
            emath::vec2(-80., -80.),
            emath::vec2(-40., -40.),
            pen,
        ));
        e.insert_external(d);
        assert_eq!(e.doc.palette, vec![[10, 120, 230]]);
        assert_eq!(e.doc.atoms[2].color, Some([10, 120, 230]));
        assert_eq!(e.doc.figures[0].pen.rgb, e.doc.style.ink);
        e.history(true);
        assert!(e.doc.palette.is_empty());
        assert_eq!(e.doc.atoms.len(), 1);
    }
}
