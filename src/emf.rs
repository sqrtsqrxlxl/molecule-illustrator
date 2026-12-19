//! Enhanced Metafile (EMF) pictures of a drawing (WP-A clipboard picture;
//! shared with the image export). The drawing's SVG is parsed with usvg and
//! every filled or stroked path is written as an EMF path, so the picture
//! stays vector in Office and other Windows programs; text is written as
//! glyph outlines. Logical units are twips (1/1440 inch) and the frame
//! carries the printed size (`DrawingStyle::scale` points per unit).
use crate::{files::Result, model::Doc};

/// File export writer with editable text (WP-G): `Export ▸ EMF`.
mod records;
pub use records::write;
/// CDX embedded in metafile comments for the Office round trip (R4-8).
pub mod embed;
/// Windows Metafile export (R4-8).
pub mod wmf;
use resvg::usvg::{self, tiny_skia_path::PathSegment, Node, Paint, Transform};

const EMR_HEADER: u32 = 1;
const EMR_POLYBEZIERTO: u32 = 5;
const EMR_EOF: u32 = 14;
const EMR_SETMAPMODE: u32 = 17;
const EMR_SETBKMODE: u32 = 18;
const EMR_SETPOLYFILLMODE: u32 = 19;
const EMR_MOVETOEX: u32 = 27;
const EMR_SELECTOBJECT: u32 = 37;
const EMR_CREATEBRUSHINDIRECT: u32 = 39;
const EMR_DELETEOBJECT: u32 = 40;
const EMR_LINETO: u32 = 54;
const EMR_BEGINPATH: u32 = 59;
const EMR_ENDPATH: u32 = 60;
const EMR_CLOSEFIGURE: u32 = 61;
const EMR_FILLPATH: u32 = 62;
const EMR_STROKEANDFILLPATH: u32 = 63;
const EMR_STROKEPATH: u32 = 64;
const EMR_EXTCREATEPEN: u32 = 95;
const NULL_BRUSH: u32 = 0x8000_0005;
const NULL_PEN: u32 = 0x8000_0008;
const TWIPS_PER_PT: f32 = 20.;

struct Writer {
    body: Vec<u8>,
    records: u32,
    /// Logical units per SVG unit.
    k: f32,
}
fn le(v: &mut Vec<u8>, xs: &[u32]) {
    for x in xs {
        v.extend(x.to_le_bytes())
    }
}
impl Writer {
    fn record(&mut self, ty: u32, fields: &[u32]) {
        le(&mut self.body, &[ty, 8 + 4 * fields.len() as u32]);
        le(&mut self.body, fields);
        self.records += 1
    }
    fn point(&self, t: &Transform, x: f32, y: f32) -> [u32; 2] {
        let px = t.sx * x + t.kx * y + t.tx;
        let py = t.ky * x + t.sy * y + t.ty;
        [
            (px * self.k).round() as i32 as u32,
            (py * self.k).round() as i32 as u32,
        ]
    }
    fn path(&mut self, p: &usvg::Path, opacity: f32, t: Transform) {
        if !p.is_visible() {
            return;
        }
        let color = |paint: &Paint, alpha: f32| -> u32 {
            let c = match paint {
                Paint::Color(c) => *c,
                Paint::LinearGradient(g) => g.stops().last().map_or(usvg::Color::black(), |s| s.color()),
                Paint::RadialGradient(g) => g.stops().last().map_or(usvg::Color::black(), |s| s.color()),
                Paint::Pattern(_) => usvg::Color::black(),
            };
            // EMF has no alpha: blend translucent paint onto white paper.
            let a = alpha.clamp(0., 1.);
            let mix = |v: u8| (f32::from(v) * a + 255. * (1. - a)).round() as u32;
            mix(c.red) | (mix(c.green) << 8) | (mix(c.blue) << 16)
        };
        let fill = p.fill().map(|f| {
            (
                color(f.paint(), f.opacity().get() * opacity),
                f.rule() == usvg::FillRule::EvenOdd,
            )
        });
        let stroke = p.stroke().map(|s| {
            let scale = (t.sx * t.sy - t.kx * t.ky).abs().sqrt();
            let width = (s.width().get() * scale * self.k).round().max(1.) as u32;
            let dashes: Vec<u32> = s
                .dasharray()
                .unwrap_or(&[])
                .iter()
                .map(|v| (v * scale * self.k).round().max(1.) as u32)
                .collect();
            (color(s.paint(), s.opacity().get() * opacity), width, dashes)
        });
        if fill.is_none() && stroke.is_none() {
            return;
        }
        match fill {
            Some((c, even_odd)) => {
                self.record(EMR_SETPOLYFILLMODE, &[if even_odd { 1 } else { 2 }]);
                self.record(EMR_CREATEBRUSHINDIRECT, &[1, 0, c, 0]);
                self.record(EMR_SELECTOBJECT, &[1]);
            }
            None => self.record(EMR_SELECTOBJECT, &[NULL_BRUSH]),
        }
        match &stroke {
            Some((c, width, dashes)) => {
                // PS_GEOMETRIC, round caps and joins; PS_USERSTYLE for dashes.
                let style = 0x0001_0000 | if dashes.is_empty() { 0 } else { 7 };
                let mut f = vec![2, 0, 0, 0, 0, style, *width, 0, *c, 0, dashes.len() as u32];
                f.extend(dashes);
                self.record(EMR_EXTCREATEPEN, &f);
                self.record(EMR_SELECTOBJECT, &[2]);
            }
            None => self.record(EMR_SELECTOBJECT, &[NULL_PEN]),
        }
        self.record(EMR_BEGINPATH, &[]);
        let (mut lo, mut hi) = ([i32::MAX; 2], [i32::MIN; 2]);
        let mut track = |q: [u32; 2]| {
            for i in 0..2 {
                lo[i] = lo[i].min(q[i] as i32);
                hi[i] = hi[i].max(q[i] as i32)
            }
        };
        let mut last = (0f32, 0f32);
        for seg in p.data().segments() {
            match seg {
                PathSegment::MoveTo(a) => {
                    let q = self.point(&t, a.x, a.y);
                    track(q);
                    self.record(EMR_MOVETOEX, &q);
                    last = (a.x, a.y)
                }
                PathSegment::LineTo(a) => {
                    let q = self.point(&t, a.x, a.y);
                    track(q);
                    self.record(EMR_LINETO, &q);
                    last = (a.x, a.y)
                }
                PathSegment::QuadTo(c, a) => {
                    // Raise to a cubic Bézier.
                    let c1 = (last.0 + (c.x - last.0) * 2. / 3., last.1 + (c.y - last.1) * 2. / 3.);
                    let c2 = (a.x + (c.x - a.x) * 2. / 3., a.y + (c.y - a.y) * 2. / 3.);
                    let pts = [
                        self.point(&t, c1.0, c1.1),
                        self.point(&t, c2.0, c2.1),
                        self.point(&t, a.x, a.y),
                    ];
                    self.bezier(&pts, &mut track);
                    last = (a.x, a.y)
                }
                PathSegment::CubicTo(c1, c2, a) => {
                    let pts = [
                        self.point(&t, c1.x, c1.y),
                        self.point(&t, c2.x, c2.y),
                        self.point(&t, a.x, a.y),
                    ];
                    self.bezier(&pts, &mut track);
                    last = (a.x, a.y)
                }
                PathSegment::Close => self.record(EMR_CLOSEFIGURE, &[]),
            }
        }
        self.record(EMR_ENDPATH, &[]);
        let bounds = [lo[0] as u32, lo[1] as u32, hi[0] as u32, hi[1] as u32];
        let op = match (fill.is_some(), stroke.is_some()) {
            (true, true) => EMR_STROKEANDFILLPATH,
            (true, false) => EMR_FILLPATH,
            _ => EMR_STROKEPATH,
        };
        self.record(op, &bounds);
        if fill.is_some() {
            self.record(EMR_SELECTOBJECT, &[NULL_BRUSH]);
            self.record(EMR_DELETEOBJECT, &[1]);
        }
        if stroke.is_some() {
            self.record(EMR_SELECTOBJECT, &[NULL_PEN]);
            self.record(EMR_DELETEOBJECT, &[2]);
        }
    }
    fn bezier(&mut self, pts: &[[u32; 2]; 3], track: &mut impl FnMut([u32; 2])) {
        let mut f = vec![0; 4];
        let (mut lo, mut hi) = ([i32::MAX; 2], [i32::MIN; 2]);
        for q in pts {
            track(*q);
            for i in 0..2 {
                lo[i] = lo[i].min(q[i] as i32);
                hi[i] = hi[i].max(q[i] as i32)
            }
        }
        f[..4].copy_from_slice(&[lo[0] as u32, lo[1] as u32, hi[0] as u32, hi[1] as u32]);
        f.push(3);
        for q in pts {
            f.extend(q)
        }
        self.record(EMR_POLYBEZIERTO, &f)
    }
    /// Writes a group's paths. `within` is the transform of the text node a
    /// flattened text group belongs to: usvg's flattened glyph outlines are
    /// in the text's own coordinates and carry no absolute transform, so the
    /// text node's transform (and the transforms of groups inside the
    /// flattened text) must be applied here (R16-2, E1).
    fn group(&mut self, g: &usvg::Group, opacity: f32, within: Option<Transform>) {
        let opacity = opacity * g.opacity().get();
        for n in g.children() {
            match n {
                Node::Group(c) => {
                    let inner = within.map(|t| t.pre_concat(c.transform()));
                    self.group(c, opacity, inner)
                }
                Node::Path(p) => {
                    let t = match within {
                        Some(t) => t.pre_concat(p.abs_transform()),
                        None => p.abs_transform(),
                    };
                    self.path(p, opacity, t)
                }
                Node::Text(t) => self.group(t.flattened(), opacity, Some(t.abs_transform())),
                Node::Image(_) => {}
            }
        }
    }
}

/// An EMF picture of an SVG document; `pt_per_unit` is the printed size of
/// one SVG unit in points.
pub fn from_svg(svg: &str, pt_per_unit: f32) -> Result<Vec<u8>> {
    let tree = crate::style::parse_svg(svg)?;
    let k = pt_per_unit * TWIPS_PER_PT;
    let mut w = Writer {
        body: vec![],
        records: 0,
        k,
    };
    w.record(EMR_SETMAPMODE, &[1]); // MM_TEXT
    w.record(EMR_SETBKMODE, &[1]); // TRANSPARENT
    w.group(tree.root(), 1., None);
    w.record(EMR_EOF, &[0, 16, 20]);
    let size = tree.size();
    let (wl, hl) = (
        (size.width() * k).ceil().max(1.) as u32,
        (size.height() * k).ceil().max(1.) as u32,
    );
    // Reference device: 1440 pixels per inch (one pixel per twip).
    let hundredths = |twips: u32| (twips as f32 * 2540. / 1440.).round() as u32;
    let mut out = vec![];
    let bytes = 108 + w.body.len() as u32;
    le(&mut out, &[EMR_HEADER, 108, 0, 0, wl - 1, hl - 1]);
    le(&mut out, &[0, 0, hundredths(wl), hundredths(hl)]);
    le(&mut out, &[0x464d_4520, 0x0001_0000, bytes, w.records + 1]);
    out.extend(3u16.to_le_bytes()); // handles: reserved 0, brush 1, pen 2
    out.extend(0u16.to_le_bytes());
    le(&mut out, &[0, 0, 0, 14400, 14400, 254, 254, 0, 0, 0, 254_000, 254_000]);
    out.extend(w.body);
    Ok(out)
}

impl Doc {
    /// The drawing as an EMF picture at its printed size.
    pub fn emf(&self, colored: bool) -> Result<Vec<u8>> {
        from_svg(&self.svg(colored), self.style.scale)
    }
}

/// Windows GDI check that the bytes form a metafile Windows accepts.
#[cfg(all(windows, test))]
mod gdi {
    use std::ffi::c_void;
    #[link(name = "gdi32")]
    extern "system" {
        fn SetEnhMetaFileBits(size: u32, data: *const u8) -> *mut c_void;
        fn DeleteEnhMetaFile(h: *mut c_void) -> i32;
    }
    /// An owned HENHMETAFILE.
    pub struct Metafile(pub *mut c_void);
    impl Metafile {
        pub fn new(bytes: &[u8]) -> Option<Self> {
            // SAFETY: GDI copies `bytes` (valid for `len` bytes) into a new
            // metafile and returns null when they are not a valid EMF.
            let h = unsafe { SetEnhMetaFileBits(bytes.len() as u32, bytes.as_ptr()) };
            (!h.is_null()).then_some(Self(h))
        }
    }
    impl Drop for Metafile {
        fn drop(&mut self) {
            // SAFETY: the handle came from SetEnhMetaFileBits and is still owned.
            unsafe { DeleteEnhMetaFile(self.0) };
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn records(b: &[u8]) -> Vec<(u32, &[u8])> {
        let mut out = vec![];
        let mut at = 0;
        while at + 8 <= b.len() {
            let ty = u32::from_le_bytes(b[at..at + 4].try_into().unwrap());
            let size = u32::from_le_bytes(b[at + 4..at + 8].try_into().unwrap()) as usize;
            assert!(size >= 8 && size.is_multiple_of(4) && at + size <= b.len());
            out.push((ty, &b[at..at + size]));
            at += size
        }
        assert_eq!(at, b.len());
        out
    }

    #[test]
    fn metafile_is_well_formed_and_sized() {
        let mut d = Doc::from_smiles("c1ccccc1C(=O)O").unwrap();
        d.notes.push(crate::captions::Caption::plain(emath::vec2(0., 120.), "Benzoic acid".into()));
        crate::docstyle::apply_preset(&mut d, crate::docstyle::preset("ACS Document 1996").unwrap());
        let emf = d.emf(true).unwrap();
        let r = records(&emf);
        assert_eq!(r[0].0, EMR_HEADER);
        let header = r[0].1;
        let u = |i: usize| u32::from_le_bytes(header[i..i + 4].try_into().unwrap());
        assert_eq!(u(40), 0x464d_4520);
        assert_eq!(u(48) as usize, emf.len());
        assert_eq!(u(52) as usize, r.len());
        assert_eq!(r.last().unwrap().0, EMR_EOF);
        assert!(r.iter().any(|x| x.0 == EMR_STROKEPATH || x.0 == EMR_STROKEANDFILLPATH));
        // Labels and the caption become filled glyph outlines.
        let fills = |emf: &[u8]| records(emf).iter().filter(|x| x.0 == EMR_FILLPATH).count();
        let mut plain = d.clone();
        plain.notes.clear();
        assert!(fills(&emf) > fills(&plain.emf(true).unwrap()), "caption outlines");
        assert!(fills(&plain.emf(true).unwrap()) >= 2, "label outlines");
        // Frame (0.01 mm) matches the printed width of the SVG at 0.3 pt/unit.
        let tree = crate::style::parse_svg(&d.svg(true)).unwrap();
        let mm = tree.size().width() * d.style.scale / 72. * 25.4;
        assert!((u(32) as f32 / 100. - mm).abs() < 0.2, "{} vs {mm}", u(32));
    }

    #[cfg(windows)]
    #[test]
    fn windows_accepts_the_metafile() {
        let emf = Doc::from_smiles("CCO").unwrap().emf(false).unwrap();
        assert!(gdi::Metafile::new(&emf).is_some());
        assert!(gdi::Metafile::new(&emf[..40]).is_none());
    }
}
