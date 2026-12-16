//! Encapsulated PostScript export (WP-G): EPSF-3.0 from
//! `imgexport::prims`, with round caps and joins, Latin-1 re-encoded
//! standard fonts and the bounding box at the ink plus the 2 pt border.
use crate::{
    imgexport::{prims, Prim},
    model::Doc,
};
use std::fmt::Write;

/// The standard PostScript font closest to a face name and style.
fn ps_font(face: Option<&str>, bold: bool, italic: bool) -> String {
    let f = face.unwrap_or("Arial").to_lowercase();
    let (base, slant) = if f.contains("times") || f.contains("serif") && !f.contains("sans") {
        ("Times", "Italic")
    } else if f.contains("courier") || f.contains("mono") {
        ("Courier", "Oblique")
    } else if f.contains("symbol") {
        return "Symbol".into();
    } else {
        ("Helvetica", "Oblique")
    };
    match (bold, italic, base) {
        (false, false, "Times") => "Times-Roman".into(),
        (false, false, b) => b.into(),
        (true, false, b) => format!("{b}-Bold"),
        (false, true, b) => format!("{b}-{slant}"),
        (true, true, b) => format!("{b}-Bold{slant}"),
    }
}

/// A PostScript string literal in Latin-1; other characters become `?`.
fn ps_string(s: &str) -> String {
    let mut out = String::from("(");
    for c in s.chars() {
        match c {
            '(' | ')' | '\\' => {
                out.push('\\');
                out.push(c)
            }
            ' '..='~' => out.push(c),
            '\u{a0}'..='\u{ff}' => {
                let _ = write!(out, "\\{:03o}", c as u32);
            }
            _ => out.push('?'),
        }
    }
    out.push(')');
    out
}

fn rgb([r, g, b]: [u8; 3]) -> String {
    format!("{:.3} {:.3} {:.3} setrgbcolor", r as f32 / 255., g as f32 / 255., b as f32 / 255.)
}

/// The drawing as an EPS file.
pub fn write(d: &Doc, colored: bool) -> Vec<u8> {
    let (list, size) = prims(d, colored);
    let h = size.y;
    let y = |v: f32| h - v;
    let mut s = String::new();
    let _ = writeln!(s, "%!PS-Adobe-3.0 EPSF-3.0");
    let _ = writeln!(s, "%%BoundingBox: 0 0 {} {}", size.x.ceil() as i32, size.y.ceil() as i32);
    let _ = writeln!(s, "%%HiResBoundingBox: 0 0 {:.3} {:.3}", size.x, size.y);
    let _ = writeln!(s, "%%Creator: Bondpaper");
    let _ = writeln!(s, "%%LanguageLevel: 2");
    let _ = writeln!(s, "%%Pages: 1");
    let _ = writeln!(s, "%%EndComments");
    let _ = writeln!(s, "%%BeginProlog");
    s += "/bpfont { findfont dup length dict begin { 1 index /FID ne { def } { pop pop } ifelse } forall \
/Encoding ISOLatin1Encoding def currentdict end /BP-font exch definefont pop /BP-font findfont exch scalefont setfont } bind def\n";
    let _ = writeln!(s, "%%EndProlog");
    let _ = writeln!(s, "%%Page: 1 1");
    let _ = writeln!(s, "gsave 1 setlinecap 1 setlinejoin");
    for p in &list {
        match p {
            Prim::Poly { pts, stroke, fill } => {
                if pts.len() < 2 {
                    continue;
                }
                let mut path = String::from("newpath ");
                for (i, q) in pts.iter().enumerate() {
                    let _ = write!(path, "{:.3} {:.3} {} ", q.x, y(q.y), if i == 0 { "moveto" } else { "lineto" });
                }
                if let Some(c) = fill {
                    let _ = writeln!(s, "{path}closepath {} fill", rgb(*c));
                }
                if let Some(st) = stroke {
                    let dash = if st.dashed {
                        format!("[{:.2} {:.2}] 0 setdash", st.width * 3.9, st.width * 2.2)
                    } else {
                        "[] 0 setdash".into()
                    };
                    let close = if fill.is_some() { "closepath " } else { "" };
                    let _ = writeln!(s, "{path}{close}{} {:.3} setlinewidth {dash} stroke", rgb(st.rgb), st.width);
                }
            }
            Prim::Dot { c, r, rgb: col } => {
                let _ = writeln!(s, "newpath {:.3} {:.3} {:.3} 0 360 arc closepath {} fill", c.x, y(c.y), r, rgb(*col));
            }
            Prim::Text { p, text, size, rgb: col, bold, italic, font, left, width, angle } => {
                if text.is_empty() {
                    continue;
                }
                let name = ps_font(font.as_deref(), *bold, *italic);
                let lit = ps_string(text);
                let base = y(p.y + size * 0.35);
                if *angle != 0. {
                    // A rotated caption (R7-1): turn about the text centre.
                    let cx = if *left { p.x + width * 0.5 } else { p.x };
                    let _ = writeln!(
                        s,
                        "gsave {:.3} {:.3} translate {:.3} rotate {:.3} /{name} bpfont {} {lit} stringwidth pop 2 div neg {:.3} moveto {lit} show grestore",
                        cx,
                        y(p.y),
                        -angle.to_degrees(),
                        size,
                        rgb(*col),
                        -size * 0.35
                    );
                    continue;
                }
                let shift = if *left { String::new() } else { format!("{lit} stringwidth pop 2 div neg 0 rmoveto ") };
                let _ = writeln!(
                    s,
                    "{:.3} /{name} bpfont {} {:.3} {:.3} moveto {shift}{lit} show",
                    size,
                    rgb(*col),
                    p.x,
                    base
                );
            }
        }
    }
    let _ = writeln!(s, "grestore");
    let _ = writeln!(s, "showpage");
    let _ = writeln!(s, "%%Trailer");
    let _ = writeln!(s, "%%EOF");
    s.into_bytes()
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn eps_has_a_bounding_box_paths_and_text() {
        let mut d = Doc::from_smiles("OC(=O)c1ccccc1").unwrap();
        d.notes.push(crate::captions::Caption::plain(emath::vec2(0., 150.), "Säure (1)".into()));
        let text = String::from_utf8(write(&d, true)).unwrap();
        assert!(text.starts_with("%!PS-Adobe-3.0 EPSF-3.0\n%%BoundingBox: 0 0 "));
        assert!(text.contains(" lineto ") && text.contains(" stroke"));
        assert!(text.contains(r"(S\344ure \(1\)) show"), "{text}");
        assert!(text.contains("/Helvetica bpfont"));
        assert!(text.trim_end().ends_with("%%EOF"));
        assert_eq!(ps_font(Some("Times New Roman"), true, true), "Times-BoldItalic");
        assert_eq!(ps_font(None, false, true), "Helvetica-Oblique");
    }
}
