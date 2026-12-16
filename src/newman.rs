//! Newman projections (R8-O). ChemDraw draws one as two atoms at the same
//! place with an open s orbital (or another opaque circle) centred on
//! them, stacked between the two: the back atom's bonds are drawn first,
//! the white circle hides their inner part, and the front atom's bonds are
//! drawn over it, meeting at the centre. Bondpaper draws figures under all
//! bonds, so the back atom's bonds start at the rim of the circle instead,
//! which looks the same on the canvas and in every exporter.
use crate::{
    figures::{Figure, FigureKind},
    model::Doc,
};
use emath::Vec2 as V;

/// True when a figure hides what lies under it inside its outline: open
/// orbitals are opaque, other closed shapes when solidly filled.
fn opaque_circle(f: &Figure) -> bool {
    f.bio.is_none()
        && f.spectrum.is_none()
        && f.embedded.is_none()
        && match f.kind {
            FigureKind::SOrbital | FigureKind::Sigma => true,
            FigureKind::Ellipse => f.pen.filled && f.pen.opacity >= 100,
            _ => false,
        }
}

/// Distance from atom `i` along `dir` (a unit vector) at which its bonds
/// start because a Newman circle hides their inner part: `i` sits at the
/// circle's centre together with a later (front) atom. `None` otherwise.
pub fn clip(d: &Doc, i: usize, dir: V) -> Option<f32> {
    let p = d.atoms.get(i)?.p;
    let tol = |r: f32| (0.04 * r).max(0.2);
    let f = d.figures.iter().find(|f| {
        let r = f.x.length().min(f.y.length());
        opaque_circle(f) && (f.center - p).length() <= tol(r)
    })?;
    let r = f.x.length().min(f.y.length());
    // A front atom drawn at the same place, after this one.
    if !d.atoms[i + 1..].iter().any(|a| (a.p - p).length() <= tol(r)) {
        return None;
    }
    // Distance to the ellipse boundary along `dir`.
    let (ex, ey) = (f.x.normalized(), f.y.normalized());
    let (a, b) = (f.x.length(), f.y.length());
    let t = ((dir.dot(ex) / a).powi(2) + (dir.dot(ey) / b).powi(2)).sqrt();
    (t > 1e-6).then(|| 1. / t)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::figures::Pen;
    use emath::vec2;

    #[test]
    fn back_bonds_start_at_the_rim() {
        // Two atoms at the origin, a 20-unit s orbital on them, one bond
        // from each.
        let mut d = Doc::default();
        let back = d.add(vec2(0., 0.), "C");
        let b1 = d.add(vec2(0., 40.), "C");
        let front = d.add(vec2(0., 0.), "C");
        let f1 = d.add(vec2(0., -40.), "C");
        d.bonds.push(crate::model::Bond(back, b1, 1));
        d.bonds.push(crate::model::Bond(front, f1, 1));
        let mut s = Figure::new(FigureKind::SOrbital, vec2(-20., -20.), vec2(20., 20.), Pen::default());
        s.center = vec2(0., 0.);
        d.figures.push(s);
        assert!((clip(&d, back, vec2(0., 1.)).unwrap() - 20.).abs() < 1e-3);
        assert_eq!(clip(&d, front, vec2(0., -1.)), None);
        assert_eq!(clip(&d, b1, vec2(0., -1.)), None);
        // The drawn back bond starts on the rim; the front bond at the centre.
        let lines: Vec<(V, V)> = d
            .base_marks(false)
            .into_iter()
            .filter_map(|m| match m {
                crate::render::Mark::Line(a, b) => Some((a, b)),
                _ => None,
            })
            .collect();
        assert!(lines.iter().any(|(a, b)| a.y.min(b.y) > 19. && a.y.max(b.y) > 30.), "{lines:?}");
        assert!(lines.iter().any(|(a, b)| a.y.max(b.y) < 1. && a.y.min(b.y) < -30. && a.y.max(b.y) > -1.), "{lines:?}");
        // Without the circle both bonds meet at the centre.
        d.figures.clear();
        assert_eq!(clip(&d, back, vec2(0., 1.)), None);
    }
}
