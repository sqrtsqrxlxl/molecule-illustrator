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
                    let [r, g, b] = pen.fill_rgb();
                    let alpha = (pen.opacity as f32 * 2.55).round() as u8;
                    let color = Color32::from_rgba_unmultiplied(r, g, b, alpha);
                    let mut closed = points.clone();
                    *closed.last_mut().unwrap() = points[0];
                    let mut mesh = crate::figures::fill_mesh(&closed, color);
                    if pen.shade == crate::figures::Shade::Shaded {
                        // Linear gradient: white at the top left to the fill colour.
                        let mut bounds = Rect::NOTHING;
                        for q in &closed {
                            bounds.extend_with(*q)
                        }
                        let span = (bounds.width() + bounds.height()).max(1e-3);
                        for v in &mut mesh.vertices {
                            let t = ((v.pos.x - bounds.left()) + (v.pos.y - bounds.top())) / span;
                            let c = crate::figures::blend([255, 255, 255], [r, g, b], t);
                            v.color = Color32::from_rgba_unmultiplied(c[0], c[1], c[2], alpha);
                        }
                    }
                    p.add(Shape::mesh(mesh));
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
                // Arial at true widths, as the exports draw it (R9-V).
                crate::screen_text::centered(p, at(*v), t, size * z, if preview { BLUE } else { *c });
            }
        }
    }
}
impl Doc {
    pub fn base_marks(&self, colored: bool) -> Vec<Mark> {
        use Mark::*;
        // Ring fills and highlight halos go under everything (WP-C).
        let mut items: Vec<_> = crate::colors::underlay(self);
        items.extend(self.plates.iter().flat_map(|p| p.marks()));
        items.extend(crate::annotate::marks(self));
        items.extend(self.gels.iter().flat_map(|g| g.marks()));
        items.extend(crate::gel_marker::marks(self));
        // Shapes, with the arrows and symbols ChemDraw draws among them (R8-V).
        let layers = crate::visual_fix::Layers::new(self);
        items.extend(layers.figure_marks(self));
        let vals = self.valences();
        let style = self.style;
        let degrees = crate::cdxml_attrs::carbon_degrees(self);
        let visible = |i: usize| {
            !crate::attach::hidden(self, i) && (crate::labeltext::current(self, i).is_some()
                || self.atoms[i].show_c.unwrap_or_else(|| style.show_c || crate::cdxml_attrs::carbon_shown(self, i, &degrees))
                || self.atoms[i].isotope != 0
                || !self.atoms[i].radical.absent() && !crate::symbols::radical_shown(self, i)
                || self.atoms[i].lone_pairs > 0
                || self.atoms[i].fixed_h.is_some()
                    && self.hydrogens(i, vals[i]) != self.atoms[i].inferred(vals[i])
                || self.atoms[i].e != "C"
                || crate::query::relabeled(&self.atoms[i])
                || self.atoms[i].q != 0 && !crate::symbols::charge_shown(self, i)
                || vals[i] == 0 && self.atoms[i].show_c != Some(false) && !self.bonds.iter().any(|b| b.0 == i || b.1 == i))
        };
        // Bond kinds, double-bond placement and crossing gaps: crate::bonds.
        // Object Settings: each bond in its own style (R4-3).
        items.extend(crate::colors::bond_marks(
            self,
            // Show Bonds and Linear Peptide of sequences (R13-4).
            crate::perspective::depth_cue(self, crate::bio_display::bond_marks(self, crate::objsettings::marks_per_bond(self, &visible))),
            &visible,
        ));
        items.extend(crate::aromatic::marks(self));
        let graph = std::cell::OnceCell::new();
        // Structure Perspective depth shading of labels (R5-4).
        let depth = crate::perspective::depth_range(self);
        // NH2/COOH terminal groups of sequences (R13-4).
        let termini = crate::bio_display::termini_texts(self);
        // Atom-map numbers unless Always display is off (R4-3).
        if crate::prefs::lookup(|p| p.show_atom_map) {
            items.extend(crate::objsettings::map_marks(self));
        }
        for (i, a) in self.atoms.iter().enumerate() {
            if !visible(i) {
                continue;
            }
            if let Some(marks) = crate::bio_display::terminus_marks(self, i, colored, &termini) {
                items.extend(marks);
                continue;
            }
            // The label text as ChemDraw wrote it (R8-T).
            if let Some(marks) = crate::labeltext::marks(self, i) {
                items.extend(marks);
                continue;
            }
            if (crate::labels::custom(&a.e) || crate::textfmt::plain(a)) && !crate::query::relabeled(a) {
                let g = graph.get_or_init(|| crate::bonds::Graph::new(self));
                let mut marks = crate::labels::label_marks_nb(self, i, colored, &g.adj[i]);
                crate::gestures::turn_label(a, &mut marks);
                match a.color {
                    Some(rgb) => items.extend(
                        marks
                            .into_iter()
                            .map(|m| crate::colors::tint(m, rgb, style.stroke)),
                    ),
                    None => items.extend(marks),
                }
                continue;
            }
            let c = if let Some([r, g, b]) = a.color {
                Color32::from_rgb(r, g, b)
            } else if colored && color(&a.e) != INK {
                color(&a.e)
            } else {
                style.color()
            };
            let c = crate::perspective::fade_label(depth.filter(|_| self.depth_cue || a.extra.perspective), a.z, c);
            let first = items.len();
            // Deuterium and tritium show as D and T (R8-T).
            let dt = crate::labeltext::isotope_symbol(a).filter(|_| !crate::query::relabeled(a));
            items.push(Text(a.p, dt.map_or_else(|| crate::query::label(a), String::from), 18., c));
            if a.isotope != 0 && dt.is_none() {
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
            let h = if crate::query::relabeled(a) || crate::cdxml_attrs::hides_h(self, i) {
                0
            } else {
                self.hydrogens(i, vals[i])
            };
            let mut right = 0.;
            let mut left = 0.;
            for e in &self.bonds {
                if e.0 == i || e.1 == i {
                    let dx = (self.atoms[e.0 + e.1 - i].p - a.p).normalized().x;
                    right = f32::max(right, dx);
                    left = f32::max(left, -dx)
                }
            }
            let auto = if right > left
                || (vals[i] == 0
                    && matches!(a.e.as_str(), "O" | "S" | "Se" | "F" | "Cl" | "Br" | "I"))
            {
                -1.
            } else {
                1.
            };
            // Text alignment and the Automatic Label Alignment preference;
            // Stacked Above/Below put the hydrogens over or under (R7-1).
            let place = crate::cdxml_attrs::h_place(self, a, auto);
            let sign = place.unwrap_or(1.);
            let spacing = if a.e.len() > 1 { 17. } else { 13. };
            if let (Err(dy), true) = (place, h > 0) {
                let w = if h > 1 { 5. } else { 0. };
                // At ChemDraw's stacked-label pitch (R9-V).
                let pitch = crate::chemtext::LABEL_PITCH * 18.;
                items.push(Text(a.p + vec2(-w, dy * pitch), "H".into(), 18., c));
                if h > 1 {
                    items.push(Text(a.p + vec2(10. - w, dy * pitch + 5.), h.to_string(), 12., c))
                }
            } else if h > 0 {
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
            if !a.radical.absent() && !crate::symbols::radical_shown(self, i) {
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
            if a.lone_pairs > 0 {
                // Place each pair in the direction farthest from bonds, labels and other pairs.
                let scale = style.label / 18.;
                let mut taken: Vec<V> = self
                    .bonds
                    .iter()
                    .filter(|b| b.0 == i || b.1 == i)
                    .map(|b| (self.atoms[b.0 + b.1 - i].p - a.p).normalized())
                    .collect();
                if h > 0 {
                    taken.push(vec2(sign, 0.))
                }
                if a.q != 0 {
                    taken.push(vec2(0.8, -0.6))
                }
                if !a.radical.absent() {
                    taken.push(vec2(0., -1.))
                }
                for _ in 0..a.lone_pairs.min(4) {
                    let dir = (0..16)
                        .map(|k| V::angled(k as f32 * std::f32::consts::TAU / 16. - std::f32::consts::FRAC_PI_2))
                        .max_by(|x, y| {
                            let gap = |v: &V| taken.iter().map(|t| t.dot(*v)).fold(-1f32, f32::max);
                            gap(y).total_cmp(&gap(x))
                        })
                        .unwrap();
                    taken.push(dir);
                    // Dots sit just outside the label box.
                    let r = 9.5 + 3.5 * dir.x.abs() + if a.e.len() > 1 { 3. * dir.x.abs() } else { 0. };
                    let centre = a.p + dir * r * scale;
                    for s in [-1., 1.] {
                        items.push(Dot(centre + dir.rot90() * 2.3 * s * scale, 1.45 * scale, c))
                    }
                }
            }
            if a.q != 0 && !crate::symbols::charge_shown(self, i) {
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
            crate::textfmt::style_marks(a, style.label, &mut items[first..]);
            crate::gestures::turn_label(a, &mut items[first..]);
        }
        items.extend(crate::query::marks(self));
        // Kept ChemDraw object tags such as residue IDs (R7-1).
        items.extend(crate::cdxml_attrs::marks(self));
        // Tinted block arrow interiors under their outlines (R8-F).
        items.extend(crate::fills::block_fills_of(self, &|i| !layers.arrow_drawn(i)));
        for i in (0..self.arrows.len()).filter(|&i| !layers.arrow_drawn(i)) {
            items.extend(crate::visual_fix::arrow_marks(self, i));
        }
        items.extend(layers.symbols_on_top(self));
        for note in &self.notes {
            items.extend(note.layout(style).1.into_iter().map(CaptionSpan))
        }
        // Show Unlinked Branches: free attachment points of residues (R13-5).
        items.extend(crate::biopoly::unlinked_marks(self));
        items.extend(crate::blob::marks(self));
        items.extend(crate::stoich::marks(self));
        // Shaded fills as flat bands, the same in every renderer (R8-F).
        crate::fills::expand(&mut items);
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
            r##"<svg xmlns="http://www.w3.org/2000/svg" viewBox="{} {} {} {}" width="{}" height="{}" fill="{ink}"{}>"##,
            lo.x - 60.,
            lo.y - 60.,
            size.x,
            size.y,
            size.x,
            size.y,
            crate::docsettings::svg_root_attrs(self)
        );
        s += &crate::docsettings::svg_background(self, lo.x - 60., lo.y - 60., size.x, size.y);
        let mut gradients = 0;
        for mark in self.marks(colored) {
            s += &match mark {
                Mark::CaptionSpan(span) => crate::docsettings::caption_svg(self, &span),
                Mark::Path(path, pen) => {
                    let [r, g, b] = pen.rgb;
                    let points = path
                        .iter()
                        .map(|v| format!("{:.4},{:.4}", v.x, v.y))
                        .collect::<Vec<_>>()
                        .join(" ");
                    let mut defs = String::new();
                    let dash = if pen.dashed {
                        r#" stroke-dasharray="7 4""#
                    } else {
                        ""
                    };
                    let fill = if pen.filled {
                        let [r, g, b] = pen.fill_rgb();
                        let paint = if pen.shade == crate::figures::Shade::Shaded {
                            gradients += 1;
                            defs = format!(
                                r##"<defs><linearGradient id="bpshade{gradients}" x1="0" y1="0" x2="1" y2="1"><stop offset="0" stop-color="#ffffff"/><stop offset="1" stop-color="#{r:02x}{g:02x}{b:02x}"/></linearGradient></defs>"##
                            );
                            format!("url(#bpshade{gradients})")
                        } else {
                            format!("#{r:02x}{g:02x}{b:02x}")
                        };
                        format!(
                            r##"fill="{paint}" fill-opacity="{}""##,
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
                    if pen.filled && !pen.outline {
                        // A pure fill (arrowheads, ring fills, shadows).
                        format!(r##"{defs}<polygon points="{points}" {fill} stroke="none"/>"##)
                    } else {
                        format!(
                            r##"{defs}<polyline points="{points}" {fill} stroke="{stroke}" stroke-width="{}" stroke-linecap="round" stroke-linejoin="round"{dash}/>"##,
                            pen.width
                        )
                    }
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
