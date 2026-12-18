//! 2D spectra (R13-8): a matrix of intensities over two frequency axes
//! (F2 across, F1 down, as 2D NMR is drawn), shown as a contour plot.
//!
//! A 2D spectrum is a spectrum figure whose [`Spectrum`] carries a
//! [`Matrix`]; its trace data is the F2 projection (the largest value of
//! each column), so the X range, title, axis label and pen controls of the
//! Spectrum bar work as for a 1D spectrum. Contours are drawn at `levels`
//! heights per sign, the lowest at `base` × the largest absolute value and
//! each next one `factor` times higher; negative contours (phase-sensitive
//! spectra) are drawn in their own colour.
//!
//! The matrix is read from JCAMP-DX `##NTUPLES` files with one `##PAGE=`
//! per F1 value (`##DATA TABLE= (F2++(Y..Y))`), and written back in the same
//! form. Larger matrices are reduced to [`MAX_SIDE`] points a side by
//! keeping the largest absolute value of each block, so no peak is lost.
//! Values are kept as 16-bit integers times a scale, which `.bond` files
//! store as base64.
//!
//! ChemDraw has no 2D spectrum object, so the CDXML and CDX writers put the
//! contour plot in a picture (`<embeddedobject>` with PNG data) of the
//! figure's size: ChemDraw shows exactly what Bondpaper drew. The picture
//! carries the spectrum in a private attribute (`BondpaperSpectrum2D`), from
//! which Bondpaper reads the 2D spectrum back.
use crate::{
    figures::{Figure, FigureKind, Pen},
    render::Mark,
    spectrum::{fmt, nice, Class, Spectrum},
};
use eframe::egui::*;
use serde::{Deserialize, Serialize};
use std::{cell::RefCell, rc::Rc};
type V = Vec2;

/// Most points a side kept from an imported matrix.
pub const MAX_SIDE: usize = 256;
/// Most points a side a matrix may have (files written elsewhere).
pub const MAX_STORED: usize = 1024;
/// Most contour levels per sign.
pub const MAX_LEVELS: u8 = 32;
/// Private attribute of the picture that carries the spectrum.
pub const ATTR: &str = "BondpaperSpectrum2D";
/// Private attribute: the figure's frame in points (the picture has a
/// small border around it).
pub const FRAME_ATTR: &str = "BondpaperFrame";
/// Resolution of the picture written for ChemDraw.
pub const PICTURE_DPI: u32 = 200;
const INK: [u8; 3] = [24, 36, 54];
const TICK: f32 = 12.;
const AXIS_LABEL: f32 = 13.;
const TITLE: f32 = 14.;

/// The intensity matrix of a 2D spectrum.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(default)]
pub struct Matrix {
    /// Rows (F1 points) and columns (F2 points).
    pub rows: usize,
    pub cols: usize,
    /// Values, row by row, as multiples of `scale`.
    #[serde(with = "qcodec")]
    pub q: Vec<i16>,
    pub scale: f64,
    /// F1 of the first and last row, F2 of the first and last column.
    pub f1: [f64; 2],
    pub f2: [f64; 2],
    pub f1_label: String,
    /// F1 at the top and at the bottom of the plot.
    pub f1_view: [f64; 2],
    /// Contour levels per sign, the lowest as a fraction of the largest
    /// absolute value, and the ratio between neighbouring levels.
    pub levels: u8,
    pub base: f32,
    pub factor: f32,
    /// Draw negative contours, in `neg_rgb`.
    pub negative: bool,
    pub neg_rgb: [u8; 3],
}
impl Default for Matrix {
    fn default() -> Self {
        Self {
            rows: 0,
            cols: 0,
            q: vec![],
            scale: 1.,
            f1: [0., 1.],
            f2: [0., 1.],
            f1_label: String::new(),
            f1_view: [0., 1.],
            levels: 8,
            base: 0.05,
            factor: 1.4,
            negative: true,
            neg_rgb: [200, 40, 40],
        }
    }
}

/// Base64 text for the 16-bit values (little endian), so `.bond` files and
/// the private attribute stay compact.
mod qcodec {
    use serde::{Deserialize, Deserializer, Serializer};
    pub fn serialize<S: Serializer>(q: &[i16], s: S) -> Result<S::Ok, S::Error> {
        let bytes: Vec<u8> = q.iter().flat_map(|v| v.to_le_bytes()).collect();
        s.serialize_str(&super::base64(&bytes))
    }
    pub fn deserialize<'de, D: Deserializer<'de>>(d: D) -> Result<Vec<i16>, D::Error> {
        let text = String::deserialize(d)?;
        let bytes = crate::cdxml_compat::base64(&text).ok_or_else(|| serde::de::Error::custom("bad matrix data"))?;
        Ok(bytes.chunks_exact(2).map(|c| i16::from_le_bytes([c[0], c[1]])).collect())
    }
}
/// Standard base64 with padding.
pub fn base64(bytes: &[u8]) -> String {
    const T: &[u8; 64] = b"ABCDEFGHIJKLMNOPQRSTUVWXYZabcdefghijklmnopqrstuvwxyz0123456789+/";
    let mut out = String::with_capacity(bytes.len().div_ceil(3) * 4);
    for c in bytes.chunks(3) {
        let n = (u32::from(c[0]) << 16) | (u32::from(*c.get(1).unwrap_or(&0)) << 8) | u32::from(*c.get(2).unwrap_or(&0));
        for k in 0..4 {
            if k <= c.len() {
                out.push(T[((n >> (18 - 6 * k)) & 63) as usize] as char)
            } else {
                out.push('=')
            }
        }
    }
    out
}

impl Matrix {
    /// A matrix of `rows` (F1, first to last) of equally long F2 rows,
    /// reduced to [`MAX_SIDE`] a side. `None` without at least 2 × 2 finite
    /// values.
    pub fn from_rows(rows: &[Vec<f64>], f1: [f64; 2], f2: [f64; 2]) -> Option<Self> {
        let cols = rows.iter().map(Vec::len).max()?;
        if rows.len() < 2 || cols < 2 || ![f1[0], f1[1], f2[0], f2[1]].iter().all(|v| v.is_finite()) || f1[0] == f1[1] || f2[0] == f2[1] {
            return None;
        }
        let at = |i: usize, j: usize| rows[i].get(j).copied().filter(|v| v.is_finite()).unwrap_or(0.);
        // Blocks of `bi` × `bj` points keep their largest absolute value.
        let (bi, bj) = (rows.len().div_ceil(MAX_SIDE), cols.div_ceil(MAX_SIDE));
        let (nr, nc) = (rows.len().div_ceil(bi), cols.div_ceil(bj));
        let mut z = vec![0f64; nr * nc];
        for (r, zr) in z.chunks_mut(nc).enumerate() {
            for (c, v) in zr.iter_mut().enumerate() {
                let mut best = 0f64;
                for i in r * bi..((r + 1) * bi).min(rows.len()) {
                    for j in c * bj..((c + 1) * bj).min(cols) {
                        let x = at(i, j);
                        if x.abs() > best.abs() {
                            best = x
                        }
                    }
                }
                *v = best
            }
        }
        // The first and last kept rows and columns stand for the block
        // starts; the axis ends follow them.
        let step1 = (f1[1] - f1[0]) / (rows.len() - 1) as f64;
        let step2 = (f2[1] - f2[0]) / (cols - 1) as f64;
        let f1 = [f1[0], f1[0] + step1 * ((nr - 1) * bi) as f64];
        let f2 = [f2[0], f2[0] + step2 * ((nc - 1) * bj) as f64];
        let mut m = Self::quantized(&z, nr, nc, f1, f2)?;
        m.f1_view = [f1[0].min(f1[1]), f1[0].max(f1[1])];
        Some(m)
    }
    /// Values `z` (row by row) as 16-bit multiples of a scale.
    fn quantized(z: &[f64], rows: usize, cols: usize, f1: [f64; 2], f2: [f64; 2]) -> Option<Self> {
        let top = z.iter().fold(0f64, |a, v| a.max(v.abs()));
        if !(top.is_finite() && top > 0.) || f1[0] == f1[1] || f2[0] == f2[1] {
            return None;
        }
        let scale = top / 32767.;
        Some(Self {
            rows,
            cols,
            q: z.iter().map(|v| (v / scale).round().clamp(-32767., 32767.) as i16).collect(),
            scale,
            f1,
            f2,
            ..Default::default()
        })
    }
    pub fn valid(&self) -> bool {
        let fin = |v: f64| v.is_finite() && v.abs() < 1e300;
        (2..=MAX_STORED).contains(&self.rows)
            && (2..=MAX_STORED).contains(&self.cols)
            && self.q.len() == self.rows * self.cols
            && fin(self.scale)
            && self.scale > 0.
            && self.f1.iter().chain(&self.f2).chain(&self.f1_view).all(|&v| fin(v))
            && self.f1[0] != self.f1[1]
            && self.f2[0] != self.f2[1]
            && self.f1_view[0] != self.f1_view[1]
            && (1..=MAX_LEVELS).contains(&self.levels)
            && self.base > 0.
            && self.base <= 1.
            && (1.01..=10.).contains(&self.factor)
            && self.f1_label.chars().count() <= 200
    }
    pub fn value(&self, i: usize, j: usize) -> f64 {
        f64::from(self.q[i * self.cols + j]) * self.scale
    }
    /// F1 of (fractional) row `r` and F2 of column `c`.
    pub fn f1_at(&self, r: f64) -> f64 {
        self.f1[0] + (self.f1[1] - self.f1[0]) * r / (self.rows - 1) as f64
    }
    pub fn f2_at(&self, c: f64) -> f64 {
        self.f2[0] + (self.f2[1] - self.f2[0]) * c / (self.cols - 1) as f64
    }
    /// The largest absolute value.
    pub fn top(&self) -> f64 {
        f64::from(self.q.iter().map(|v| v.unsigned_abs()).max().unwrap_or(0)) * self.scale
    }
    /// The contour heights (positive), lowest first.
    pub fn heights(&self) -> Vec<f64> {
        let top = self.top();
        (0..self.levels).map(|k| top * f64::from(self.base) * f64::from(self.factor).powi(i32::from(k))).filter(|h| *h <= top).collect()
    }
    /// The F1 range of the data, low to high.
    pub fn f1_range(&self) -> [f64; 2] {
        [self.f1[0].min(self.f1[1]), self.f1[0].max(self.f1[1])]
    }
}

/// A 2D spectrum: the matrix plus its F2 projection as the trace.
pub fn spectrum(title: &str, m: Matrix, x_label: &str) -> Spectrum {
    let ys: Vec<f64> = (0..m.cols).map(|j| (0..m.rows).map(|i| m.value(i, j)).fold(f64::NEG_INFINITY, f64::max)).collect();
    let mut s = Spectrum {
        class: Class::Nmr,
        x_type: if x_label == "ppm" { "PartsPerMillion".into() } else if x_label == "Hz" { "Hertz".into() } else { "Other".into() },
        y_type: "ArbitraryUnits".into(),
        title: title.chars().take(200).collect(),
        x_label: x_label.chars().take(200).collect(),
        x_first: m.f2[0],
        x_step: (m.f2[1] - m.f2[0]) / (m.cols - 1) as f64,
        ys,
        show_y_axis: true,
        matrix: Some(Box::new(m)),
        ..Default::default()
    };
    s.full_view();
    s
}

// ------------------------------------------------------------ JCAMP-DX

/// True when `text` is a JCAMP-DX file of a 2D spectrum (`##NTUPLES` with
/// more than one page).
pub fn is_2d(text: &str) -> bool {
    let recs = crate::jcamp::records(text);
    recs.iter().any(|r| r.label == "NTUPLES") && recs.iter().filter(|r| r.label == "PAGE").count() >= 2
}
fn unit_label(u: &str) -> String {
    match u.trim().to_uppercase().as_str() {
        "PPM" => "ppm".into(),
        "HZ" => "Hz".into(),
        "" => String::new(),
        u => u.to_lowercase(),
    }
}
/// The 2D spectrum of a JCAMP-DX `##NTUPLES` file.
pub fn from_jcamp(text: &str) -> Result<Spectrum, String> {
    use crate::jcamp::{list, norm_label, num, xydata};
    let recs = crate::jcamp::records(text);
    let first_page = recs.iter().position(|r| r.label == "PAGE").ok_or("The file has no pages")?;
    let head = &recs[..first_page];
    let get = |l: &str| head.iter().find(|r| r.label == l).map(|r| r.value.as_str());
    let symbols = list(get("SYMBOL").unwrap_or(""));
    let col = |sym: &str, l: &str| -> Option<String> {
        let i = symbols.iter().position(|s| s.eq_ignore_ascii_case(sym))?;
        list(get(l)?).get(i).cloned()
    };
    let colnum = |sym: &str, l: &str| col(sym, l).and_then(|v| num(&v));
    let mut rows: Vec<Vec<f64>> = vec![];
    let mut f1s: Vec<f64> = vec![];
    let (mut xsym, mut ysym, mut psym) = (String::new(), String::new(), String::new());
    let mut starts0: Vec<(f64, usize)> = vec![];
    for (k, r) in recs.iter().enumerate().skip(first_page) {
        if r.label != "PAGE" {
            continue;
        }
        let (sym, v) = r.value.split_once('=').ok_or_else(|| format!("Unreadable page \"{}\"", r.value))?;
        psym = sym.trim().to_string();
        let f1 = num(v).ok_or_else(|| format!("Unreadable page \"{}\"", r.value))?;
        let table = recs[k + 1..].iter().take_while(|t| t.label != "PAGE").find(|t| t.label == "DATATABLE").ok_or("A page has no DATA TABLE")?;
        let form = norm_label(&table.value).to_uppercase();
        let inner = form.strip_prefix('(').ok_or_else(|| format!("Unsupported DATA TABLE form {}", table.value))?;
        let (x, rest) = inner.split_once("++(").ok_or_else(|| format!("Unsupported DATA TABLE form {}", table.value))?;
        xsym = x.to_string();
        ysym = rest.split("..").next().unwrap_or("Y").to_string();
        let (ys, starts) = xydata(&table.lines)?;
        if rows.is_empty() {
            starts0 = starts
        }
        rows.push(ys);
        f1s.push(f1);
        if rows.len() > 4 * MAX_STORED || rows.iter().map(Vec::len).sum::<usize>() > crate::jcamp::MAX_POINTS * 4 {
            return Err("The 2D spectrum is too large".into());
        }
    }
    if rows.len() < 2 {
        return Err("A 2D spectrum needs at least two pages".into());
    }
    let yf = colnum(&ysym, "FACTOR").unwrap_or(1.);
    let xf = colnum(&xsym, "FACTOR").unwrap_or(1.);
    let n = colnum(&xsym, "VARDIM").map(|v| v.round().max(0.) as usize).filter(|&v| v >= 2);
    for r in &mut rows {
        if let Some(n) = n {
            r.resize(n, 0.)
        }
        for v in r.iter_mut() {
            *v *= yf
        }
    }
    let cols = rows.iter().map(Vec::len).max().unwrap_or(0);
    if cols < 2 {
        return Err("The rows of the 2D spectrum have fewer than two points".into());
    }
    let f2_first = colnum(&xsym, "FIRST").or_else(|| starts0.first().map(|s| s.0 * xf)).ok_or("Missing the first F2 value")?;
    let f2_last = colnum(&xsym, "LAST").or_else(|| match &starts0[..] {
        [a, b, ..] if b.1 > a.1 => Some(a.0 * xf + (b.0 - a.0) * xf / (b.1 - a.1) as f64 * (cols - 1) as f64),
        _ => None,
    });
    let f2_last = f2_last.ok_or("Missing the last F2 value")?;
    let mut f1 = [f1s[0], *f1s.last().unwrap()];
    let mut f2 = [f2_first, f2_last];
    let mut u1 = col(&psym, "UNITS").unwrap_or_default().to_uppercase();
    let mut u2 = col(&xsym, "UNITS").unwrap_or_default().to_uppercase();
    // Hz become ppm with the observe frequency (one value: both axes of a
    // homonuclear spectrum, or F2 only; two or more: in symbol order).
    let freqs: Vec<f64> = get(".OBSERVEFREQUENCY").map(|v| list(v).iter().filter_map(|x| num(x)).filter(|x| *x > 0.).collect()).unwrap_or_default();
    let nuclei = list(get(".NUCLEUS").unwrap_or(""));
    let homo = nuclei.len() < 2 || nuclei.iter().all(|x| x.eq_ignore_ascii_case(&nuclei[0]));
    let (fr1, fr2) = match freqs[..] {
        [a] => (homo.then_some(a), Some(a)),
        [a, b, ..] => {
            let i1 = symbols.iter().position(|s| s.eq_ignore_ascii_case(&psym)).unwrap_or(0);
            let i2 = symbols.iter().position(|s| s.eq_ignore_ascii_case(&xsym)).unwrap_or(1);
            let pick = |i: usize| freqs.get(i).copied().or(if i == 0 { Some(a) } else { Some(b) });
            (pick(i1), pick(i2))
        }
        _ => (None, None),
    };
    if u1 == "HZ" {
        if let Some(fr) = fr1 {
            f1 = f1.map(|v| v / fr);
            u1 = "PPM".into()
        }
    }
    if u2 == "HZ" {
        if let Some(fr) = fr2 {
            f2 = f2.map(|v| v / fr);
            u2 = "PPM".into()
        }
    }
    let mut m = Matrix::from_rows(&rows, f1, f2).ok_or("The 2D spectrum has no values")?;
    m.f1_label = unit_label(&u1);
    let title = recs.iter().find(|r| r.label == "TITLE").map(|r| r.value.trim().to_string()).unwrap_or_default();
    Ok(spectrum(&title, m, &unit_label(&u2)))
}
fn unit_name(label: &str) -> String {
    match label {
        "ppm" => "PPM".into(),
        "Hz" => "HZ".into(),
        "" => "ARBITRARY UNITS".into(),
        l => l.to_uppercase(),
    }
}
/// The 2D spectrum as a JCAMP-DX 6.0 `##NTUPLES` file: one page per F1
/// value, plain numbers, the values as integers with a `FACTOR`.
pub fn to_jcamp(s: &Spectrum, m: &Matrix) -> String {
    use std::fmt::Write as _;
    let title = if s.title.is_empty() { "2D spectrum" } else { &s.title };
    let mut t = String::new();
    let _ = writeln!(t, "##TITLE= {}", title.replace('\n', " "));
    t += "##JCAMP-DX= 6.00\n##DATA TYPE= nD NMR SPECTRUM\n##DATA CLASS= NTUPLES\n##ORIGIN= Bondpaper\n##OWNER= \n";
    t += "##NTUPLES= nD NMR SPECTRUM\n##VAR_NAME= FREQUENCY1, FREQUENCY2, SPECTRUM\n##SYMBOL= F1, F2, Y\n";
    t += "##VAR_TYPE= INDEPENDENT, INDEPENDENT, DEPENDENT\n##VAR_FORM= AFFN, AFFN, AFFN\n";
    let _ = writeln!(t, "##VAR_DIM= {}, {}, {}", m.rows, m.cols, m.cols);
    let _ = writeln!(t, "##UNITS= {}, {}, ARBITRARY UNITS", unit_name(&m.f1_label), unit_name(&s.x_label));
    let _ = writeln!(t, "##FIRST= {}, {}, ", m.f1[0], m.f2[0]);
    let _ = writeln!(t, "##LAST= {}, {}, ", m.f1[1], m.f2[1]);
    let _ = writeln!(t, "##FACTOR= 1, 1, {:e}", m.scale);
    for i in 0..m.rows {
        let _ = writeln!(t, "##PAGE= F1={}", m.f1_at(i as f64));
        let _ = writeln!(t, "##NPOINTS= {}", m.cols);
        t += "##DATA TABLE= (F2++(Y..Y)), PROFILE\n";
        for start in (0..m.cols).step_by(10) {
            let _ = write!(t, "{}", m.f2_at(start as f64));
            for j in start..(start + 10).min(m.cols) {
                let _ = write!(t, " {}", m.q[i * m.cols + j]);
            }
            t.push('\n');
        }
    }
    t += "##END NTUPLES= nD NMR SPECTRUM\n##END=\n";
    t
}

// ------------------------------------------------------------ contours

/// Contour lines of one height, in (column, row) index coordinates.
#[derive(Clone, Debug, PartialEq)]
pub struct Contour {
    pub negative: bool,
    pub level: usize,
    pub lines: Vec<Vec<[f32; 2]>>,
}

/// The lines where the matrix crosses `h` (marching squares; a saddle is
/// split by the cell's mean).
pub fn isolines(m: &Matrix, h: f64) -> Vec<Vec<[f32; 2]>> {
    let (rows, cols) = (m.rows, m.cols);
    let z = |i: usize, j: usize| m.value(i, j);
    // Edge keys: horizontal (i, j)–(i, j+1) and vertical (i, j)–(i+1, j).
    let key = |i: usize, j: usize, vertical: bool| ((i * (cols + 1) + j) * 2 + usize::from(vertical)) as u64;
    let point = |k: u64| -> [f32; 2] {
        let v = (k % 2) == 1;
        let ij = (k / 2) as usize;
        let (i, j) = (ij / (cols + 1), ij % (cols + 1));
        let (a, b, (di, dj)) = if v { (z(i, j), z(i + 1, j), (1., 0.)) } else { (z(i, j), z(i, j + 1), (0., 1.)) };
        let t = if b != a { ((h - a) / (b - a)).clamp(0., 1.) } else { 0.5 };
        [(j as f64 + dj * t) as f32, (i as f64 + di * t) as f32]
    };
    let mut segs: Vec<(u64, u64)> = vec![];
    for i in 0..rows - 1 {
        for j in 0..cols - 1 {
            let (a, b, c, d) = (z(i, j), z(i, j + 1), z(i + 1, j + 1), z(i + 1, j));
            let case = usize::from(a > h) | usize::from(b > h) << 1 | usize::from(c > h) << 2 | usize::from(d > h) << 3;
            let (top, right, bottom, left) = (key(i, j, false), key(i, j + 1, true), key(i + 1, j, false), key(i, j, true));
            let center_high = (a + b + c + d) * 0.25 > h;
            match case {
                0 | 15 => {}
                1 | 14 => segs.push((left, top)),
                2 | 13 => segs.push((top, right)),
                3 | 12 => segs.push((left, right)),
                4 | 11 => segs.push((right, bottom)),
                6 | 9 => segs.push((top, bottom)),
                7 | 8 => segs.push((left, bottom)),
                5 => {
                    if center_high {
                        segs.push((left, bottom));
                        segs.push((top, right))
                    } else {
                        segs.push((left, top));
                        segs.push((right, bottom))
                    }
                }
                10 => {
                    if center_high {
                        segs.push((left, top));
                        segs.push((right, bottom))
                    } else {
                        segs.push((left, bottom));
                        segs.push((top, right))
                    }
                }
                _ => {}
            }
        }
    }
    // Chain the segments through their shared edges.
    let mut at: std::collections::HashMap<u64, Vec<usize>> = std::collections::HashMap::new();
    for (k, s) in segs.iter().enumerate() {
        at.entry(s.0).or_default().push(k);
        at.entry(s.1).or_default().push(k);
    }
    let mut used = vec![false; segs.len()];
    let mut out = vec![];
    for start in 0..segs.len() {
        if used[start] {
            continue;
        }
        used[start] = true;
        let mut keys = std::collections::VecDeque::from([segs[start].0, segs[start].1]);
        for front in [false, true] {
            loop {
                let end = if front { keys[0] } else { keys[keys.len() - 1] };
                let Some(&next) = at.get(&end).and_then(|v| v.iter().find(|&&k| !used[k])) else { break };
                used[next] = true;
                let other = if segs[next].0 == end { segs[next].1 } else { segs[next].0 };
                if front {
                    keys.push_front(other)
                } else {
                    keys.push_back(other)
                }
            }
        }
        out.push(keys.into_iter().map(point).collect())
    }
    out
}

thread_local! {
    static CACHE: RefCell<Vec<(u64, Rc<Vec<Contour>>)>> = const { RefCell::new(Vec::new()) };
}
fn fingerprint(m: &Matrix) -> u64 {
    use std::hash::{Hash, Hasher};
    let mut h = std::collections::hash_map::DefaultHasher::new();
    (m.rows, m.cols, &m.q, m.scale.to_bits(), m.levels, m.base.to_bits(), m.factor.to_bits(), m.negative).hash(&mut h);
    h.finish()
}
/// Every contour of the matrix (cached: the canvas draws them each frame).
pub fn contours(m: &Matrix) -> Rc<Vec<Contour>> {
    let key = fingerprint(m);
    if let Some(c) = CACHE.with(|c| c.borrow().iter().find(|e| e.0 == key).map(|e| e.1.clone())) {
        return c;
    }
    let mut out = vec![];
    for (level, h) in m.heights().into_iter().enumerate() {
        out.push(Contour { negative: false, level, lines: isolines(m, h) });
        if m.negative {
            // Negative contours: where the values fall below -h.
            let neg = Matrix { q: m.q.iter().map(|v| v.saturating_neg()).collect(), ..m.clone() };
            out.push(Contour { negative: true, level, lines: isolines(&neg, h) });
        }
    }
    let out = Rc::new(out);
    CACHE.with(|c| {
        let mut c = c.borrow_mut();
        if c.len() >= 8 {
            c.remove(0);
        }
        c.push((key, out.clone()))
    });
    out
}

// ------------------------------------------------------------ drawing

/// The plot area of a 2D spectrum figure, in its local frame (u right,
/// v down from the top-left corner).
pub struct Plot {
    origin: V,
    ux: V,
    uy: V,
    pub w: f32,
    pub left: f32,
    pub right: f32,
    pub top: f32,
    pub bottom: f32,
    x0: f64,
    x1: f64,
    y0: f64,
    y1: f64,
}
impl Plot {
    pub fn world(&self, l: V) -> V {
        self.origin + self.ux * l.x + self.uy * l.y
    }
    /// Local u of F2 value `x`, local v of F1 value `y`.
    pub fn u(&self, x: f64) -> f32 {
        self.left + ((x - self.x0) / (self.x1 - self.x0)) as f32 * (self.right - self.left)
    }
    pub fn v(&self, y: f64) -> f32 {
        self.top + ((y - self.y0) / (self.y1 - self.y0)) as f32 * (self.bottom - self.top)
    }
    pub fn inside(&self, l: V) -> bool {
        l.x >= self.left - 0.01 && l.x <= self.right + 0.01 && l.y >= self.top - 0.01 && l.y <= self.bottom + 0.01
    }
}
pub fn plot(f: &Figure, s: &Spectrum, m: &Matrix) -> Plot {
    let c = f.corners();
    let (w, h) = (f.x.length() * 2., f.y.length() * 2.);
    let mut top = 6.;
    if s.show_title && !s.title.is_empty() {
        top += TITLE + 6.
    }
    let bottom = h - if s.show_x_axis { 2. * TICK + 18. } else { 6. };
    let left = 8.;
    let right = w - if s.show_y_axis { 58. } else { 10. };
    let (top, bottom) = if bottom - top < 12. { (h * 0.2, h * 0.8) } else { (top, bottom) };
    let (left, right) = if right - left < 12. { (w * 0.1, w * 0.9) } else { (left, right) };
    Plot {
        origin: c[0],
        ux: f.x.normalized(),
        uy: f.y.normalized(),
        w,
        left,
        right,
        top,
        bottom,
        x0: s.view[0],
        x1: s.view[1],
        y0: m.f1_view[0],
        y1: m.f1_view[1],
    }
}

/// Drawing marks of a 2D spectrum figure: the box, the contours, the F2
/// axis below, the F1 axis on the right and the title.
pub fn marks(f: &Figure, s: &Spectrum, m: &Matrix) -> Vec<Mark> {
    let l = plot(f, s, m);
    let ink = Color32::from_rgb(INK[0], INK[1], INK[2]);
    let axis = Pen { width: 1., rgb: INK, ..Default::default() };
    let w = |x: f32, y: f32| l.world(vec2(x, y));
    let mut out = vec![Mark::Path(vec![w(l.left, l.top), w(l.right, l.top), w(l.right, l.bottom), w(l.left, l.bottom), w(l.left, l.top)], axis)];
    let width = (f.pen.width * 0.6).clamp(0.3, 2.);
    let pos = Pen { width, ..Pen { rgb: f.pen.rgb, ..axis } };
    let neg = Pen { rgb: m.neg_rgb, ..pos };
    for c in contours(m).iter() {
        let pen = if c.negative { neg } else { pos };
        for line in &c.lines {
            let mut run: Vec<V> = vec![];
            for p in line {
                let q = vec2(l.u(m.f2_at(f64::from(p[0]))), l.v(m.f1_at(f64::from(p[1]))));
                if l.inside(q) {
                    run.push(l.world(q))
                } else if run.len() > 1 {
                    out.push(Mark::Path(std::mem::take(&mut run), pen))
                } else {
                    run.clear()
                }
            }
            if run.len() > 1 {
                out.push(Mark::Path(run, pen))
            }
        }
    }
    if s.show_title && !s.title.is_empty() {
        out.push(Mark::Text(w(l.w * 0.5, 6. + TITLE * 0.5), s.title.clone(), TITLE, ink))
    }
    let tick_text = |step: f64| (-step.log10().floor()).clamp(0., 6.) as usize;
    if s.show_x_axis {
        let y = l.bottom;
        let span = (l.x1 - l.x0).abs();
        let step = nice(span / f64::from(((l.right - l.left) / 64.).max(1.)));
        let (lo, hi) = (l.x0.min(l.x1), l.x0.max(l.x1));
        let mut t = (lo / step).ceil() * step;
        let mut n = 0;
        while t <= hi + step * 1e-9 && n < 200 {
            let u = l.u(t);
            out.push(Mark::Path(vec![w(u, y), w(u, y + 4.)], axis));
            out.push(Mark::Text(w(u, y + 5. + TICK * 0.6), fmt(t, tick_text(step)), TICK, ink));
            t += step;
            n += 1
        }
        if !s.x_label.is_empty() {
            out.push(Mark::Text(w((l.left + l.right) * 0.5, y + 8. + TICK + AXIS_LABEL * 0.6), s.x_label.clone(), AXIS_LABEL, ink))
        }
    }
    if s.show_y_axis {
        let x = l.right;
        let span = (l.y1 - l.y0).abs();
        let step = nice(span / f64::from(((l.bottom - l.top) / 36.).max(1.)));
        let (lo, hi) = (l.y0.min(l.y1), l.y0.max(l.y1));
        let mut t = (lo / step).ceil() * step;
        let mut n = 0;
        while t <= hi + step * 1e-9 && n < 200 {
            let v = l.v(t);
            out.push(Mark::Path(vec![w(x, v), w(x + 4., v)], axis));
            let label = fmt(t, tick_text(step));
            let tw = label.chars().count() as f32 * TICK * 0.56 + 4.;
            out.push(Mark::Text(w(x + 6. + tw * 0.5, v), label, TICK, ink));
            t += step;
            n += 1
        }
        if !m.f1_label.is_empty() {
            let tw = m.f1_label.chars().count() as f32 * AXIS_LABEL * 0.56 + 4.;
            out.push(Mark::Text(w((x + 6. + tw * 0.5).min(l.w - tw * 0.5), l.top - AXIS_LABEL * 0.6), m.f1_label.clone(), AXIS_LABEL, ink))
        }
    }
    out
}

// ------------------------------------------------------------ CDXML

#[derive(Serialize, Deserialize)]
struct Payload {
    spectrum: Spectrum,
    rgb: [u8; 3],
    /// Pen width in points.
    width: f32,
}
/// The picture of a 2D spectrum figure for ChemDraw: `<embeddedobject>`
/// with the contour plot as PNG over the frame `lo`–`hi` (points) and the
/// spectrum in [`ATTR`]. `k` is points per drawing unit.
pub fn to_cdxml(f: &Figure, s: &Spectrum, id: usize, lo: V, hi: V, k: f32) -> String {
    use crate::files::escape;
    let payload = Payload { spectrum: s.clone(), rgb: f.pen.rgb, width: f.pen.width * k };
    let json = serde_json::to_string(&payload).unwrap_or_default();
    let mut x = format!(r#"<embeddedobject id="{id}""#);
    match picture(f, k) {
        Some((png, pad)) => {
            x += &format!(r#" BoundingBox="{:.4} {:.4} {:.4} {:.4}""#, lo.x - pad, lo.y - pad, hi.x + pad, hi.y + pad);
            let hex: String = png.iter().map(|b| format!("{b:02X}")).collect();
            x += &format!(r#" PNG="{hex}""#)
        }
        None => x += &format!(r#" BoundingBox="{:.4} {:.4} {:.4} {:.4}""#, lo.x, lo.y, hi.x, hi.y),
    }
    x += &format!(r#" {FRAME_ATTR}="{:.4} {:.4} {:.4} {:.4}" {ATTR}="{}"/>"#, lo.x, lo.y, hi.x, hi.y, escape(&json));
    x
}
/// The figure drawn as a PNG at [`PICTURE_DPI`], and the border in points
/// the picture has around the frame.
fn picture(f: &Figure, k: f32) -> Option<(Vec<u8>, f32)> {
    let mut d = crate::model::Doc::default();
    d.style.scale = k.max(1e-4);
    let c = f.corners();
    let (mut lo, mut hi) = (c[0], c[0]);
    for q in &c[1..] {
        lo = lo.min(*q);
        hi = hi.max(*q);
    }
    // A white frame makes the picture exactly the figure's size.
    let edge = 0.5;
    d.figures.push(Figure::new(FigureKind::Rectangle, lo, hi, Pen { width: edge, rgb: [255, 255, 255], ..Default::default() }));
    let mut g = f.clone();
    g.attrs = Default::default();
    d.figures.push(g);
    let px = crate::imgexport::raster(&d, true, PICTURE_DPI, false).ok()?;
    let png = px.encode_png().ok()?;
    Some((png, crate::imgexport::BORDER_PT + edge * 0.5 * k))
}
/// A 2D spectrum figure from a picture Bondpaper wrote (`None` for other
/// pictures).
pub fn from_cdxml(n: roxmltree::Node, scale: f32) -> Option<Figure> {
    let json = n.attribute(ATTR)?;
    let frame: Vec<f32> = n.attribute(FRAME_ATTR)?.split_whitespace().filter_map(|v| v.parse().ok()).collect();
    let [x0, y0, x1, y1] = frame[..] else { return None };
    let p: Payload = serde_json::from_str(json).ok()?;
    p.spectrum.matrix.as_ref()?;
    let a = vec2(x0.min(x1), y0.min(y1)) * scale;
    let b = (vec2(x0.max(x1), y0.max(y1)) * scale).max(a + V::splat(40.));
    let pen = Pen { width: (p.width * scale).clamp(0.25, 16.), rgb: p.rgb, ..Default::default() };
    let mut f = Figure::new(FigureKind::Rectangle, a, b, pen);
    f.spectrum = Some(Box::new(p.spectrum));
    f.valid().then_some(f)
}

// ------------------------------------------------------------ Spectrum bar

/// The 2D section of the Spectrum bar: F1 range, contour levels and the
/// negative contours. Edits `s` in place; returns the action name of an edit.
pub fn bar(ui: &mut Ui, s: &mut Spectrum) -> Option<&'static str> {
    let m = s.matrix.as_deref_mut()?;
    let before = m.clone();
    ui.horizontal_wrapped(|ui| {
        ui.strong("2D");
        let [a, b] = m.f1_range();
        let speed = ((b - a).abs() / 500.).max(1e-6);
        ui.label("F1 from");
        let mut v = m.f1_view;
        ui.add(DragValue::new(&mut v[0]).speed(speed).max_decimals(4));
        ui.label("to");
        ui.add(DragValue::new(&mut v[1]).speed(speed).max_decimals(4));
        if v[0] != v[1] && v.iter().all(|x| x.is_finite()) {
            m.f1_view = v
        }
        if ui.button("Full F1").clicked() {
            m.f1_view = m.f1_range()
        }
        ui.label("F1 label");
        ui.add(TextEdit::singleline(&mut m.f1_label).desired_width(50.).char_limit(200));
        ui.separator();
        ui.add(DragValue::new(&mut m.levels).range(1..=MAX_LEVELS).prefix("Levels "));
        let mut pct = m.base * 100.;
        if ui.add(DragValue::new(&mut pct).range(0.1..=100.).speed(0.1).max_decimals(2).prefix("Lowest ").suffix("%")).changed() {
            m.base = (pct / 100.).clamp(0.001, 1.)
        }
        ui.add(DragValue::new(&mut m.factor).range(1.01..=10.).speed(0.01).max_decimals(2).prefix("× "));
        ui.checkbox(&mut m.negative, "Negative");
        if m.negative {
            ui.color_edit_button_srgb(&mut m.neg_rgb);
        }
    });
    (*m != before).then_some("2D Spectrum")
}
