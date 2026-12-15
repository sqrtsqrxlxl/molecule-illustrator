use crate::{files::escape, model::*};
use eframe::egui::*;
use emath::Vec2 as V;
pub const INK: Color32 = Color32::from_rgb(24, 36, 54);
pub const BLUE: Color32 = Color32::from_rgb(26, 95, 205);
pub fn color(s: &str) -> Color32 {
    match s {
        "O" => Color32::from_rgb(206, 52, 53),
        "N" => BLUE,
        "Cl" | "F" => Color32::from_rgb(0, 130, 85),
        "Br" | "P" | "S" => Color32::from_rgb(175, 87, 14),
        "I" => Color32::from_rgb(120, 59, 177),
        _ => INK,
    }
}
pub enum Mark {
    Line(V, V),
    Head(V, V, V),
    Text(V, String, f32, Color32),
}
impl Mark {
    pub fn draw(&self, p: &Painter, o: Pos2, z: f32, preview: bool) {
        let at = |v: V| o + v * z;
        let ink = if preview { BLUE } else { INK };
        match self {
            Self::Line(a, b) => {
                p.line_segment([at(*a), at(*b)], Stroke::new(1.8 * z, ink));
            }
            Self::Head(a, b, c) => {
                p.add(Shape::convex_polygon(
                    vec![at(*a), at(*b), at(*c)],
                    ink,
                    Stroke::NONE,
                ));
            }
            Self::Text(v, t, size, c) => {
                p.text(
                    at(*v),
                    Align2::CENTER_CENTER,
                    t,
                    FontId::proportional(size * z),
                    if preview { BLUE } else { *c },
                );
            }
        }
    }
}
impl Doc {
    pub fn marks(&self, colored: bool) -> Vec<Mark> {
        use Mark::*;
        let mut items = vec![];
        let vals = self.valences();
        let visible = |i: usize| self.atoms[i].e != "C" || self.atoms[i].q != 0 || vals[i] == 0;
        for &Bond(i, j, k) in &self.bonds {
            let (mut a, mut b) = (self.atoms[i].p, self.atoms[j].p);
            let d = (b - a).normalized();
            let n = d.rot90();
            if visible(i) {
                a += d * 10.
            }
            if visible(j) {
                b -= d * 10.
            }
            match k {
                6 => {
                    for i in 0..6 {
                        let x = a + (b - a) * (i as f32 / 6.);
                        items.push(Line(x, x + (b - a) / 10.))
                    }
                }
                7 => {
                    let mut prev = a;
                    for i in 1..=48 {
                        let t = i as f32 / 48.;
                        let pt = a + (b - a) * t + n * 3. * (t * std::f32::consts::TAU * 4.).sin();
                        items.push(Line(prev, pt));
                        prev = pt
                    }
                }
                8 => {
                    items.push(Head(a + n * 2.5, b + n * 2.5, b - n * 2.5));
                    items.push(Head(a + n * 2.5, a - n * 2.5, b - n * 2.5))
                }
                9 => {
                    for i in 0..=6 {
                        let x = a + (b - a) * (i as f32 / 6.);
                        items.push(Line(x + n * 4., x - n * 4.))
                    }
                }
                4 => items.push(Head(a, b + n * 5., b - n * 5.)),
                5 => {
                    for x in 1..=7 {
                        let t = x as f32 / 7.;
                        let p = a + (b - a) * t;
                        items.push(Line(p + n * t * 5., p - n * t * 5.))
                    }
                }
                2 if !visible(i) && !visible(j) && vals[i] >= 3 && vals[j] >= 3 => {
                    let mut side = 0.;
                    for e in &self.bonds {
                        if e.0 == i || e.1 == i {
                            side += (self.atoms[e.0 + e.1 - i].p - a).dot(n)
                        }
                    }
                    let offset = n * if side < 0. { -6. } else { 6. };
                    items.push(Line(a, b));
                    items.push(Line(a + d * 4. + offset, b - d * 4. + offset))
                }
                _ => {
                    for m in 0..k {
                        let offset = n * (m as f32 - (k - 1) as f32 / 2.) * 5.;
                        items.push(Line(a + offset, b + offset))
                    }
                }
            }
        }
        for (i, a) in self.atoms.iter().enumerate() {
            if !visible(i) {
                continue;
            }
            let c = if colored { color(&a.e) } else { INK };
            items.push(Text(a.p, a.e.clone(), 18., c));
            let h = self.hydrogens(i, vals[i]);
            let mut right = 0.;
            let mut left = 0.;
            for e in &self.bonds {
                if e.0 == i || e.1 == i {
                    let dx = (self.atoms[e.0 + e.1 - i].p - a.p).normalized().x;
                    right = f32::max(right, dx);
                    left = f32::max(left, -dx)
                }
            }
            let sign = if right > left
                || (vals[i] == 0
                    && matches!(a.e.as_str(), "O" | "S" | "Se" | "F" | "Cl" | "Br" | "I"))
            {
                -1.
            } else {
                1.
            };
            let spacing = if a.e.len() > 1 { 17. } else { 13. };
            if h > 0 {
                let extra = if h > 1 && sign < 0. { 7. } else { 0. };
                items.push(Text(
                    a.p + vec2(sign * (spacing + extra), 0.),
                    "H".into(),
                    18.,
                    c,
                ));
                if h > 1 {
                    items.push(Text(
                        a.p + vec2(sign * (spacing + extra) + 10., 5.),
                        h.to_string(),
                        12.,
                        c,
                    ))
                }
            }
            if a.q != 0 {
                let mut q = if a.q.abs() == 1 {
                    String::new()
                } else {
                    a.q.abs().to_string()
                };
                q += if a.q > 0 { "+" } else { "−" };
                items.push(Text(a.p + vec2(spacing - 2., -12.), q, 13., c))
            }
        }
        for &(a, b) in &self.arrows {
            let d = (b - a).normalized();
            let q = b - d * 13.;
            items.push(Line(a, b - d * 6.));
            items.push(Head(b, q + d.rot90() * 5., q - d.rot90() * 5.))
        }
        for (p, s) in &self.notes {
            items.push(Text(
                *p + vec2(5. * s.chars().count() as f32, 0.),
                s.clone(),
                18.,
                INK,
            ))
        }
        items
    }
    pub fn raster(
        &self,
        colored: bool,
        scale: u32,
        white: bool,
    ) -> crate::files::Result<resvg::tiny_skia::Pixmap> {
        use resvg::{tiny_skia, usvg};
        let mut options = usvg::Options::default();
        options.fontdb_mut().load_system_fonts();
        let tree = usvg::Tree::from_str(&self.svg(colored), &options).map_err(|e| e.to_string())?;
        let size = tree.size();
        let w = (size.width() * scale as f32).ceil() as u32;
        let h = (size.height() * scale as f32).ceil() as u32;
        if w > 16384 || h > 16384 || u64::from(w) * u64::from(h) > 32_000_000 {
            return Err("Image too large. Try SVG or a smaller drawing.".into());
        }
        let mut buffer = tiny_skia::Pixmap::new(w, h).ok_or("Invalid image size")?;
        if white {
            buffer.fill(tiny_skia::Color::WHITE)
        }
        resvg::render(
            &tree,
            tiny_skia::Transform::from_scale(scale as f32, scale as f32),
            &mut buffer.as_mut(),
        );
        Ok(buffer)
    }
    pub fn svg(&self, colored: bool) -> String {
        let (lo, hi) = self.bounds();
        let size = hi - lo + V::splat(120.);
        let mut s = format!(
            r##"<svg xmlns="http://www.w3.org/2000/svg" viewBox="{} {} {} {}" width="{}" height="{}" fill="#182436" font-family="Arial,sans-serif">"##,
            lo.x - 60.,
            lo.y - 60.,
            size.x,
            size.y,
            size.x,
            size.y
        );
        for mark in self.marks(colored) {
            s += &match mark {
                Mark::Line(a, b) => format!(
                    r##"<path d="M{} {} L{} {}" stroke="#182436" stroke-width="1.8" stroke-linecap="round"/>"##,
                    a.x, a.y, b.x, b.y
                ),
                Mark::Head(a, b, c) => format!(
                    r#"<polygon points="{},{} {},{} {},{}"/>"#,
                    a.x, a.y, b.x, b.y, c.x, c.y
                ),
                Mark::Text(p, t, size, c) => format!(
                    r##"<text x="{}" y="{}" font-size="{size}" fill="#{:02x}{:02x}{:02x}" text-anchor="middle" dominant-baseline="central">{}</text>"##,
                    p.x,
                    p.y,
                    c.r(),
                    c.g(),
                    c.b(),
                    escape(&t)
                ),
            }
        }
        s + "</svg>"
    }
}
