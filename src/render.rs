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
    CaptionSpan(crate::captions::Span),
    Path(Vec<V>, crate::figures::Pen),
    Line(V, V),
    Dot(V, f32, Color32),
    Head(V, V, V),
    Text(V, String, f32, Color32),
}
impl Mark {
    pub fn draw(&self, p: &Painter, o: Pos2, z: f32, preview: bool) {
        self.paint(p, o, z, if preview { BLUE } else { INK }, 1.8, preview)
    }
    pub fn paint(&self, p: &Painter, o: Pos2, z: f32, ink: Color32, width: f32, preview: bool) {
        let at = |v: V| o + v * z;

        match self {
            Self::CaptionSpan(span) => span.paint(p, o, z),
            Self::Path(path, pen) => {
                let [r, g, b] = pen.rgb;
                let stroke = Stroke::new(
                    pen.width * z,
                    if preview {
                        BLUE
                    } else {
                        Color32::from_rgb(r, g, b)
                    },
                );
                let points: Vec<_> = path.iter().copied().map(at).collect();
                if pen.filled {
                    let [r, g, b] = pen.fill;
                    let color = Color32::from_rgba_unmultiplied(
                        r,
                        g,
                        b,
                        (pen.opacity as f32 * 2.55).round() as u8,
                    );
                    let mut closed = points.clone();
                    *closed.last_mut().unwrap() = points[0];
                    p.add(Shape::mesh(crate::figures::fill_mesh(&closed, color)));
                }
                if !pen.outline {
                    return;
                }
                if pen.dashed {
                    p.extend(Shape::dashed_line(&points, stroke, 7. * z, 4. * z))
                } else {
                    p.add(Shape::line(points, stroke));
                }
            }
            Self::Dot(v, r, c) => {
                p.circle_filled(at(*v), r * z, if preview { BLUE } else { *c });
            }
            Self::Line(a, b) => {
                p.line_segment([at(*a), at(*b)], Stroke::new(width * z, ink));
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
    pub fn base_marks(&self, colored: bool) -> Vec<Mark> {
        use Mark::*;
        let mut items: Vec<_> = self.figures.iter().flat_map(|f| f.marks()).collect();
        let vals = self.valences();
        let style = self.style;
        let visible = |i: usize| {
            style.show_c
                || self.atoms[i].isotope != 0
                || !self.atoms[i].radical.absent()
                || self.atoms[i].fixed_h.is_some()
                    && self.hydrogens(i, vals[i]) != self.atoms[i].inferred(vals[i])
                || self.atoms[i].e != "C"
                || self.atoms[i].q != 0
                || vals[i] == 0
        };
        for &Bond(i, j, k) in &self.bonds {
            let (mut a, mut b) = (self.atoms[i].p, self.atoms[j].p);
            let d = (b - a).normalized();
            let n = d.rot90();
            if visible(i) {
                a += d
                    * (style.label
                        * if self.atoms[i].e.len() > 1 {
                            0.78
                        } else {
                            0.55
                        })
            }
            if visible(j) {
                b -= d
                    * (style.label
                        * if self.atoms[j].e.len() > 1 {
                            0.78
                        } else {
                            0.55
                        })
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
                    let offset = n * style.spacing * if side < 0. { -1.2 } else { 1.2 };
                    items.push(Line(a, b));
                    items.push(Line(a + d * 4. + offset, b - d * 4. + offset))
                }
                _ => {
                    for m in 0..k {
                        let offset = n * (m as f32 - (k - 1) as f32 / 2.) * style.spacing;
                        items.push(Line(a + offset, b + offset))
                    }
                }
            }
        }
        for (i, a) in self.atoms.iter().enumerate() {
            if a.map != 0 {
                let down = vec2(0., 1.);
                let mut directions = vec![down, vec2(0., -1.), vec2(0.7, 0.8), vec2(-0.7, 0.8)];
                if a.q != 0 || a.isotope != 0 || !a.radical.absent() {
                    directions.remove(1);
                }
                let score = |dir: V| {
                    self.bonds
                        .iter()
                        .filter(|b| b.0 == i || b.1 == i)
                        .map(|b| {
                            (self.atoms[b.0 + b.1 - i].p - a.p)
                                .normalized()
                                .dot(dir.normalized())
                        })
                        .fold(-1f32, f32::max)
                };
                let dir = directions
                    .into_iter()
                    .min_by(|x, y| score(*x).total_cmp(&score(*y)))
                    .unwrap_or(down);
                items.push(Text(
                    a.p + dir * 19.,
                    format!(":{}", a.map),
                    11.,
                    Color32::from_rgb(0, 117, 115),
                ));
            }
            if !visible(i) {
                continue;
            }
            let c = if colored && color(&a.e) != INK {
                color(&a.e)
            } else {
                style.color()
            };
            let first = items.len();
            items.push(Text(a.p, a.e.clone(), 18., c));
            if a.isotope != 0 {
                items.push(Text(
                    a.p + vec2(
                        -12. - if a.e.len() > 1 { 5. } else { 0. }
                            - if a.isotope >= 100 { 3. } else { 0. },
                        -12.,
                    ),
                    a.isotope.to_string(),
                    11.,
                    c,
                ))
            }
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
            if !a.radical.absent() {
                // Keep the marker above the element, avoiding vertical bonds.
                let scale = style.label / 18.;
                let above = self
                    .bonds
                    .iter()
                    .filter(|b| b.0 == i || b.1 == i)
                    .any(|b| (self.atoms[b.0 + b.1 - i].p - a.p).normalized().y < -0.87);
                let y = if above { 13. } else { -13. };
                let offsets: &[f32] = match a.radical {
                    Radical::Doublet => &[0.],
                    Radical::Singlet => &[-2.1, 2.1],
                    Radical::Triplet => &[-5.2, 5.2],
                    Radical::None => unreachable!(),
                };
                for &x in offsets {
                    items.push(Dot(a.p + vec2(x, y) * scale, 1.55 * scale, c))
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
            for item in &mut items[first..] {
                if let Text(p, _, size, _) = item {
                    *p = a.p + (*p - a.p) * (style.label / 18.);
                    *size *= style.label / 18.
                }
            }
        }
        for arrow in &self.arrows {
            items.extend(arrow.marks())
        }
        for note in &self.notes {
            items.extend(note.layout(style).1.into_iter().map(CaptionSpan))
        }
        items
    }
    pub fn raster(
        &self,
        colored: bool,
        scale: u32,
        white: bool,
    ) -> crate::files::Result<resvg::tiny_skia::Pixmap> {
        use resvg::tiny_skia;
        let tree = crate::style::parse_svg(&self.svg(colored))?;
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
        let (lo, hi) = self.drawing_bounds();
        let size = hi - lo + V::splat(120.);
        let [r, g, b] = self.style.ink;
        let ink = format!("#{r:02x}{g:02x}{b:02x}");
        let width = self.style.stroke;
        let mut s = format!(
            r##"<svg xmlns="http://www.w3.org/2000/svg" viewBox="{} {} {} {}" width="{}" height="{}" fill="{ink}" font-family="Arial,sans-serif">"##,
            lo.x - 60.,
            lo.y - 60.,
            size.x,
            size.y,
            size.x,
            size.y
        );
        for mark in self.marks(colored) {
            s += &match mark {
                Mark::CaptionSpan(span) => span.svg(),
                Mark::Path(path, pen) => {
                    let [r, g, b] = pen.rgb;
                    let points = path
                        .iter()
                        .map(|v| format!("{:.4},{:.4}", v.x, v.y))
                        .collect::<Vec<_>>()
                        .join(" ");
                    let dash = if pen.dashed {
                        r#" stroke-dasharray="7 4""#
                    } else {
                        ""
                    };
                    let fill = if pen.filled {
                        let [r, g, b] = pen.fill;
                        format!(
                            r##"fill="#{r:02x}{g:02x}{b:02x}" fill-opacity="{}""##,
                            pen.opacity as f32 / 100.
                        )
                    } else {
                        r#"fill="none""#.into()
                    };
                    let stroke = if pen.outline {
                        format!("#{r:02x}{g:02x}{b:02x}")
                    } else {
                        "none".into()
                    };
                    format!(
                        r##"<polyline points="{points}" {fill} stroke="{stroke}" stroke-width="{}" stroke-linecap="round" stroke-linejoin="round"{dash}/>"##,
                        pen.width
                    )
                }
                Mark::Dot(p, r, c) => format!(
                    r##"<circle cx="{}" cy="{}" r="{r}" fill="#{:02x}{:02x}{:02x}"/>"##,
                    p.x,
                    p.y,
                    c.r(),
                    c.g(),
                    c.b()
                ),
                Mark::Line(a, b) => format!(
                    r##"<path d="M{} {} L{} {}" stroke="{ink}" stroke-width="{width}" stroke-linecap="round"/>"##,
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
