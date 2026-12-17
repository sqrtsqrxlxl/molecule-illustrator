//! Text on the canvas at its true size (R9-V, round-9 reverse check R4).
//!
//! egui lays text out in whole screen pixels: it rounds the font scale to a
//! whole number of pixels and the pen position to a pixel after every glyph.
//! At the sizes a whole-page view shows (5 to 15 px) that made a line up to
//! 15 % wider or narrower than the font's own advance widths, which every
//! exporter, the caption layout (wrapping, justification, box fitting) and
//! ChemDraw use. A caption that fits its box in ChemDraw and in the PDF then
//! ran past it on screen. [`fit`] moves each glyph of a laid-out line back to
//! the pen position the font metrics give and scales it about its baseline by
//! the ratio of the true to the rounded font size, so the canvas shows the
//! same widths as the exports.
use eframe::egui::{epaint::Galley, Color32, FontFamily, FontId, Painter, Pos2, Rect, Vec2};
use std::{cell::RefCell, collections::HashMap, sync::Arc};

/// A galley egui laid out and the same galley fitted.
type Fitted = (Arc<Galley>, Arc<Galley>);

thread_local! {
    /// Fitted galleys by the galley egui laid out (kept alive here, so its
    /// address is not reused while the entry exists).
    static FITTED: RefCell<HashMap<usize, Fitted>> = RefCell::new(HashMap::new());
}

/// [`fit`] with the result kept for the next frame: egui hands back the
/// same galley for the same text, so a redraw costs one lookup.
pub fn fit_cached(galley: Arc<Galley>, advances: impl FnOnce() -> Vec<f32>) -> Arc<Galley> {
    let key = Arc::as_ptr(&galley) as usize;
    if let Some(hit) = FITTED.with(|c| c.borrow().get(&key).filter(|(src, _)| Arc::ptr_eq(src, &galley)).map(|e| e.1.clone())) {
        return hit;
    }
    let fitted = fit(galley.clone(), &advances());
    FITTED.with(|c| {
        let mut c = c.borrow_mut();
        if c.len() > 8192 {
            c.clear()
        }
        c.insert(key, (galley, fitted.clone()));
    });
    fitted
}

/// Places the glyphs of a one-line galley at the pen positions given by
/// `advances` (one per character, in the galley's points) and scales each
/// glyph by the ratio of those advances to egui's. Galleys that are not one
/// line of exactly those characters are returned unchanged.
pub fn fit(galley: Arc<Galley>, advances: &[f32]) -> Arc<Galley> {
    if galley.rows.len() != 1 {
        return galley;
    }
    let row = &galley.rows[0];
    if row.glyphs.len() != advances.len() || advances.is_empty() {
        return galley;
    }
    let theirs: f32 = row.glyphs.iter().map(|g| g.advance_width).sum();
    let ours: f32 = advances.iter().sum();
    if !(theirs > 0. && ours.is_finite() && ours > 0.) {
        return galley;
    }
    let k = (ours / theirs).clamp(0.5, 2.);
    let visible = row.glyphs.iter().filter(|g| !g.uv_rect.is_nothing()).count();
    let range = row.visuals.glyph_vertex_range.clone();
    if range.len() != visible * 4 || range.end > row.visuals.mesh.vertices.len() {
        return galley;
    }
    let mut g = (*galley).clone();
    let row = &mut g.rows[0];
    let x0 = row.glyphs[0].pos.x;
    let old_width = (row.rect.max.x - x0).max(1e-3);
    let mut pen = x0;
    let mut v = range.start;
    for (glyph, &adv) in row.glyphs.iter_mut().zip(advances) {
        if !glyph.uv_rect.is_nothing() {
            for vert in &mut row.visuals.mesh.vertices[v..v + 4] {
                vert.pos.x = pen + (vert.pos.x - glyph.pos.x) * k;
                vert.pos.y = glyph.pos.y + (vert.pos.y - glyph.pos.y) * k;
            }
            v += 4;
        }
        glyph.pos.x = pen;
        glyph.advance_width = adv;
        pen += adv;
    }
    // Underlines and strike-throughs come after the glyphs: stretch them
    // along the line.
    let stretch = ours / old_width;
    for vert in &mut row.visuals.mesh.vertices[range.end..] {
        vert.pos.x = x0 + (vert.pos.x - x0) * stretch;
    }
    row.rect.max.x = x0 + ours;
    let mut bounds = Rect::NOTHING;
    for vert in &row.visuals.mesh.vertices {
        bounds.extend_with(vert.pos);
    }
    row.visuals.mesh_bounds = bounds;
    g.rect.max.x = g.rect.min.x.max(row.rect.max.x);
    g.mesh_bounds = bounds;
    Arc::new(g)
}

/// The caption face (Arial) when it is installed, else egui's own.
fn label_family(p: &Painter) -> FontFamily {
    let face = FontFamily::Name("caption0".into());
    if p.fonts(|f| f.families().contains(&face)) {
        face
    } else {
        FontFamily::Proportional
    }
}

/// Paints a short label centred on `at` at `size` screen points, in the
/// document face with true advance widths, the way the SVG writer's
/// `text-anchor="middle"` labels come out.
pub fn centered(p: &Painter, at: Pos2, text: &str, size: f32, color: Color32) {
    if text.is_empty() || size.is_nan() || size <= 0. {
        return;
    }
    let family = label_family(p);
    let real = family != FontFamily::Proportional;
    let galley = p.layout_no_wrap(text.into(), FontId::new(size, family), color);
    let galley = if real {
        fit_cached(galley, || crate::captions::advances(text, 0, size, None))
    } else {
        galley
    };
    let half = Vec2::new(galley.rect.width(), galley.size().y) * 0.5;
    p.galley(at - half, galley, color);
}

#[cfg(test)]
mod tests {
    use super::*;
    use eframe::egui::Context;

    fn context(ppp: f32) -> Context {
        let ctx = Context::default();
        crate::captions::install(&ctx);
        ctx.set_pixels_per_point(ppp);
        let _ = ctx.run(Default::default(), |_| {});
        ctx
    }

    /// Width of the fitted galley's ink and pen against the font metrics.
    #[test]
    fn fitted_lines_have_the_fonts_own_width_at_every_size() {
        if !crate::captions::face_installed() {
            return; // no Arial on this machine
        }
        let text = "Excess ethanol ingestion";
        let mut worst_before = 0f32;
        for ppp in [1.0f32, 1.25, 1.5, 2.] {
            let ctx = context(ppp);
            for i in 0..80 {
                let size = 4. + i as f32 * 0.25;
                let adv = crate::captions::advances(text, 0, size, None);
                let want: f32 = adv.iter().sum();
                let raw = ctx.fonts(|f| {
                    f.layout_no_wrap(text.into(), FontId::new(size, FontFamily::Name("caption0".into())), Color32::BLACK)
                });
                worst_before = worst_before.max((raw.rect.width() / want - 1.).abs());
                let fitted = fit(raw, &adv);
                let pen = fitted.rect.width();
                assert!((pen / want - 1.).abs() < 0.002, "ppp {ppp} size {size}: pen {pen} vs {want}");
                // The ink of the last glyph ends near the true line end.
                let ink = fitted.mesh_bounds.width();
                assert!((ink / want - 1.).abs() < 0.04, "ppp {ppp} size {size}: ink {ink} vs {want}");
            }
        }
        // The rounding this module corrects is real: several percent.
        assert!(worst_before > 0.05, "{worst_before}");
    }

    /// Glyphs keep their order and do not overlap after fitting, and a
    /// galley of other characters is left alone.
    #[test]
    fn fitting_keeps_glyph_order_and_refuses_mismatches() {
        if !crate::captions::face_installed() {
            return;
        }
        let ctx = context(1.);
        let text = "Glucose-6-Phosphate";
        let galley = ctx.fonts(|f| f.layout_no_wrap(text.into(), FontId::new(7.3, FontFamily::Name("caption0".into())), Color32::BLACK));
        let adv = crate::captions::advances(text, 1, 7.3, None);
        let fitted = fit(galley.clone(), &adv);
        let xs: Vec<f32> = fitted.rows[0].glyphs.iter().map(|g| g.pos.x).collect();
        assert!(xs.windows(2).all(|w| w[1] > w[0]));
        let short = fit(galley.clone(), &adv[1..]);
        assert!(Arc::ptr_eq(&short, &galley));
    }
}
