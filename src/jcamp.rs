//! JCAMP-DX spectra (R6-6): the reader behind File ▸ Open of `.jdx`, `.dx`
//! and `.jcamp` files, and a writer used by File ▸ Export of a selected
//! spectrum.
//!
//! A JCAMP-DX file is a list of labelled data records, `##LABEL= value`.
//! Labels compare without case, spaces, dashes, slashes or underscores.
//! The reader understands:
//! - `##XYDATA= (X++(Y..Y))`: evenly spaced data, one abscissa per line
//!   followed by ordinates, written as plain numbers (AFFN) or in the
//!   compressed ASCII forms (ASDF): SQZ digits (`@`, `A`–`I`, `a`–`i`), DIF
//!   differences (`%`, `J`–`R`, `j`–`r`), DUP repeat counts (`S`–`Z`, `s`)
//!   and PAC signs, with the DIF "Y check" value at the start of a line;
//! - `##PEAK TABLE= (XY..XY)` or `(XYW..XYW)`: a stick spectrum (mass
//!   spectra, peak lists);
//! - `##XYPOINTS= (XY..XY)`: unevenly spaced points;
//! - `##NTUPLES` with `##DATA TABLE= (X++(R..R)), XYDATA` pages (the real
//!   part of NMR data), using the per-variable `FIRST`, `LAST` and `FACTOR`;
//! - compound files (`##BLOCKS`): the first block that holds data.
//!
//! NMR data with Hz abscissae and `##.OBSERVE FREQUENCY` become ppm.
use std::fmt::Write as _;

pub type Result<T> = std::result::Result<T, String>;

/// Largest number of points read (larger files are refused, not cut).
pub const MAX_POINTS: usize = 1 << 20;

/// The data of one spectrum as read.
#[derive(Clone, Debug, PartialEq)]
pub enum Data {
    /// Evenly spaced: the x of the first point, the step (may be negative)
    /// and the ordinates.
    Even { first: f64, step: f64, ys: Vec<f64> },
    /// Unevenly spaced points, in file order.
    Points(Vec<[f64; 2]>),
    /// Stick spectrum (peak table), in file order.
    Sticks(Vec<[f64; 2]>),
}
impl Data {
    pub fn count(&self) -> usize {
        match self {
            Self::Even { ys, .. } => ys.len(),
            Self::Points(p) | Self::Sticks(p) => p.len(),
        }
    }
}

/// One spectrum read from a JCAMP-DX file.
#[derive(Clone, Debug, PartialEq)]
pub struct Jcamp {
    pub title: String,
    /// `##DATA TYPE`, upper case ("NMR SPECTRUM", "INFRARED SPECTRUM"…).
    pub data_type: String,
    /// `##XUNITS` / `##YUNITS`, upper case ("PPM", "1/CM", "TRANSMITTANCE"…).
    pub x_units: String,
    pub y_units: String,
    /// `##.OBSERVE NUCLEUS` ("^1H"), when given.
    pub nucleus: String,
    /// `##.OBSERVE FREQUENCY` in MHz, when given.
    pub observe_mhz: Option<f64>,
    pub data: Data,
}

/// A labelled data record: normalised label, value (first line) and the
/// lines after it up to the next record.
pub(crate) struct Ldr<'a> {
    pub(crate) label: String,
    pub(crate) value: String,
    pub(crate) lines: Vec<&'a str>,
}

/// "##.OBSERVE FREQUENCY" → ".OBSERVEFREQUENCY".
pub fn norm_label(s: &str) -> String {
    s.chars()
        .filter(|c| !matches!(c, ' ' | '-' | '/' | '_' | '\t'))
        .flat_map(char::to_uppercase)
        .collect()
}
/// Strips a `$$` comment.
fn uncomment(line: &str) -> &str {
    match line.find("$$") {
        Some(i) => &line[..i],
        None => line,
    }
}
pub(crate) fn records(text: &str) -> Vec<Ldr<'_>> {
    let mut out: Vec<Ldr> = vec![];
    for raw in text.lines() {
        let line = uncomment(raw).trim_end();
        let t = line.trim_start();
        if let Some(rest) = t.strip_prefix("##") {
            let (label, value) = rest.split_once('=').unwrap_or((rest, ""));
            out.push(Ldr {
                label: norm_label(label),
                value: value.trim().to_string(),
                lines: vec![],
            });
        } else if let Some(last) = out.last_mut() {
            if !t.is_empty() {
                last.lines.push(t)
            }
        }
    }
    out
}

/// Plain numbers on a line: `None` when the line is not AFFN.
fn affn(line: &str) -> Option<Vec<f64>> {
    let mut out = vec![];
    let mut cur = String::new();
    let mut prev = ' ';
    let flush = |cur: &mut String, out: &mut Vec<f64>| -> Option<()> {
        if !cur.is_empty() {
            if cur == "?" {
                out.push(f64::NAN)
            } else {
                out.push(cur.parse::<f64>().ok().filter(|v| v.is_finite())?)
            }
            cur.clear()
        }
        Some(())
    };
    for c in line.chars() {
        match c {
            ' ' | '\t' | ',' | ';' => flush(&mut cur, &mut out)?,
            // A sign starts a number unless it follows an exponent mark.
            '+' | '-' if !matches!(prev, 'E' | 'e') => {
                flush(&mut cur, &mut out)?;
                cur.push(c)
            }
            '0'..='9' | '.' | 'E' | 'e' | '+' | '-' | '?' => cur.push(c),
            _ => return None,
        }
        prev = c;
    }
    flush(&mut cur, &mut out)?;
    Some(out)
}

/// One token of a compressed line.
#[derive(Clone, Copy, Debug, PartialEq)]
enum Tok {
    Abs(f64),
    Dif(f64),
    Dup(u32),
}
/// Tokens of an ASDF line (also reads plain numbers and PAC signs).
fn asdf(line: &str) -> Result<Vec<Tok>> {
    #[derive(Clone, Copy, PartialEq)]
    enum K {
        Abs,
        Dif,
        Dup,
    }
    let mut out = vec![];
    let mut cur: Option<(K, String)> = None;
    let flush = |cur: &mut Option<(K, String)>, out: &mut Vec<Tok>| -> Result<()> {
        if let Some((k, s)) = cur.take() {
            let bad = || format!("Unreadable compressed value \"{s}\"");
            match k {
                K::Dup => out.push(Tok::Dup(s.parse().map_err(|_| bad())?)),
                K::Abs | K::Dif => {
                    let v: f64 = if s == "-" || s == "+" {
                        return Err(bad());
                    } else {
                        s.parse().map_err(|_| bad())?
                    };
                    out.push(if k == K::Abs { Tok::Abs(v) } else { Tok::Dif(v) })
                }
            }
        }
        Ok(())
    };
    for c in line.chars() {
        let start = |k: K, sign: char, digit: u32| -> (K, String) {
            let mut s = String::new();
            if sign == '-' {
                s.push('-')
            }
            s.push(char::from_digit(digit, 10).unwrap_or('0'));
            (k, s)
        };
        match c {
            '0'..='9' | '.' => match cur.as_mut() {
                Some((K::Dup, _)) if c == '.' => return Err("A repeat count cannot have a decimal point".into()),
                Some((_, s)) => s.push(c),
                None => cur = Some((K::Abs, c.to_string())),
            },
            '@' | 'A'..='I' | 'a'..='i' => {
                flush(&mut cur, &mut out)?;
                cur = Some(match c {
                    '@' => start(K::Abs, '+', 0),
                    'A'..='I' => start(K::Abs, '+', c as u32 - 'A' as u32 + 1),
                    _ => start(K::Abs, '-', c as u32 - 'a' as u32 + 1),
                })
            }
            '%' | 'J'..='R' | 'j'..='r' => {
                flush(&mut cur, &mut out)?;
                cur = Some(match c {
                    '%' => start(K::Dif, '+', 0),
                    'J'..='R' => start(K::Dif, '+', c as u32 - 'J' as u32 + 1),
                    _ => start(K::Dif, '-', c as u32 - 'j' as u32 + 1),
                })
            }
            'S'..='Z' | 's' => {
                flush(&mut cur, &mut out)?;
                let n = if c == 's' { 9 } else { c as u32 - 'S' as u32 + 1 };
                cur = Some((K::Dup, n.to_string()))
            }
            '+' | '-' => {
                flush(&mut cur, &mut out)?;
                cur = Some((K::Abs, c.to_string()))
            }
            '?' => {
                flush(&mut cur, &mut out)?;
                out.push(Tok::Abs(f64::NAN))
            }
            ' ' | '\t' | ',' | ';' => flush(&mut cur, &mut out)?,
            _ => return Err(format!("Unexpected character '{c}' in spectrum data")),
        }
    }
    flush(&mut cur, &mut out)?;
    Ok(out)
}
/// Characters that only occur in compressed lines (E and e are also
/// exponent marks in plain numbers).
fn compressed(line: &str) -> bool {
    line.chars().any(|c| {
        matches!(c, '@' | 'A'..='D' | 'F'..='I' | 'a'..='d' | 'f'..='i' | '%' | 'J'..='R' | 'j'..='r' | 'S'..='Z' | 's')
    })
}

/// One data line of an `(X++(Y..Y))` table: its abscissa, its ordinates
/// and whether it ended in DIF form (the next line then starts with a Y
/// check value).
pub fn xy_line(line: &str) -> Result<(f64, Vec<f64>, bool)> {
    if !compressed(line) {
        if let Some(v) = affn(line) {
            let (&x, ys) = v.split_first().ok_or("Empty data line")?;
            return Ok((x, ys.to_vec(), false));
        }
    }
    let toks = asdf(line)?;
    let Some((&Tok::Abs(x), rest)) = toks.split_first() else {
        return Err("A data line must start with its X value".into());
    };
    let mut ys: Vec<f64> = vec![];
    let mut prev: Option<Tok> = None;
    let mut dif = false;
    for &t in rest {
        match t {
            Tok::Abs(v) => {
                ys.push(v);
                prev = Some(t);
                dif = false
            }
            Tok::Dif(d) => {
                let last = *ys.last().ok_or("A difference without a value before it")?;
                ys.push(last + d);
                prev = Some(t);
                dif = true
            }
            Tok::Dup(n) => {
                for _ in 1..n {
                    match prev {
                        Some(Tok::Abs(v)) => ys.push(v),
                        Some(Tok::Dif(d)) => {
                            let last = *ys.last().ok_or("Bad repeat")?;
                            ys.push(last + d)
                        }
                        _ => return Err("A repeat count without a value before it".into()),
                    }
                    if ys.len() > MAX_POINTS {
                        return Err("Too many points".into());
                    }
                }
            }
        }
    }
    Ok((x, ys, dif))
}

/// The ordinates of an `(X++(Y..Y))` table, Y checks removed, and the
/// abscissa of each line's first ordinate (unscaled).
/// Ordinates and (abscissa, index of the line's first ordinate).
type Table = (Vec<f64>, Vec<(f64, usize)>);
pub(crate) fn xydata(lines: &[&str]) -> Result<Table> {
    let mut ys: Vec<f64> = vec![];
    let mut starts = vec![];
    let mut checking = false;
    for line in lines {
        let (x, mut v, dif) = xy_line(line)?;
        if checking && !v.is_empty() && !ys.is_empty() {
            // The Y check repeats the previous line's last value.
            let last = *ys.last().unwrap();
            if (v[0] - last).abs() <= 1e-6 * last.abs().max(1.) {
                v.remove(0);
            } else {
                return Err(format!("Y check failed at X = {x}"));
            }
        }
        starts.push((x, ys.len()));
        ys.extend(v);
        if ys.len() > MAX_POINTS {
            return Err("Too many points".into());
        }
        checking = dif;
    }
    Ok((ys, starts))
}
/// Numbers of an `(XY..XY)` table, grouped by `n` (2 or 3).
fn pairs(lines: &[&str], n: usize) -> Result<Vec<[f64; 2]>> {
    let mut v = vec![];
    for line in lines {
        let nums = affn(line).ok_or_else(|| format!("Unreadable peak line \"{line}\""))?;
        v.extend(nums);
        if v.len() > MAX_POINTS * n {
            return Err("Too many points".into());
        }
    }
    if v.len() % n != 0 {
        return Err("Incomplete peak table".into());
    }
    Ok(v.chunks_exact(n).map(|c| [c[0], c[1]]).collect())
}
pub(crate) fn num(s: &str) -> Option<f64> {
    s.trim().parse::<f64>().ok().filter(|v| v.is_finite())
}
pub(crate) fn list(s: &str) -> Vec<String> {
    s.split(',').map(|x| x.trim().to_string()).collect()
}

#[derive(Default)]
struct Block<'a> {
    rec: Vec<Ldr<'a>>,
}
impl Block<'_> {
    fn get(&self, label: &str) -> Option<&str> {
        self.rec.iter().find(|r| r.label == label).map(|r| r.value.as_str())
    }
    fn num(&self, label: &str) -> Option<f64> {
        self.get(label).and_then(num)
    }
    fn has_data(&self) -> bool {
        self.rec
            .iter()
            .any(|r| matches!(r.label.as_str(), "XYDATA" | "PEAKTABLE" | "XYPOINTS" | "DATATABLE"))
    }
}

/// Reads the first spectrum of a JCAMP-DX file.
pub fn parse(text: &str) -> Result<Jcamp> {
    let all = records(text);
    if !all.iter().any(|r| r.label == "JCAMPDX" || r.label == "TITLE") {
        return Err("Expected a JCAMP-DX file (##TITLE= …)".into());
    }
    // Split into blocks at ##TITLE; nested link blocks each start with one.
    let mut blocks: Vec<Block> = vec![Block::default()];
    for r in all {
        if r.label == "TITLE" && blocks.last().is_some_and(|b| b.get("TITLE").is_some()) {
            blocks.push(Block::default())
        }
        blocks.last_mut().unwrap().rec.push(r)
    }
    let b = blocks
        .iter()
        .find(|b| b.has_data())
        .ok_or("The file has no spectrum data (XYDATA, PEAK TABLE or XYPOINTS)")?;
    read_block(b)
}

fn read_block(b: &Block) -> Result<Jcamp> {
    let up = |l: &str| b.get(l).unwrap_or("").trim().to_uppercase();
    let mut j = Jcamp {
        title: b.get("TITLE").unwrap_or("").trim().chars().take(200).collect(),
        data_type: up("DATATYPE"),
        x_units: up("XUNITS"),
        y_units: up("YUNITS"),
        nucleus: b.get(".OBSERVENUCLEUS").unwrap_or("").trim().to_string(),
        observe_mhz: b.num(".OBSERVEFREQUENCY").filter(|f| *f > 0.),
        data: Data::Points(vec![]),
    };
    let xf = b.num("XFACTOR").unwrap_or(1.);
    let yf = b.num("YFACTOR").unwrap_or(1.);
    let rec = |label: &str| b.rec.iter().find(|r| r.label == label);
    if let Some(r) = rec("XYDATA") {
        let form = norm_label(&r.value);
        if !form.starts_with("(X++(") {
            return Err(format!("Unsupported XYDATA form {}", r.value));
        }
        let (ys, starts) = xydata(&r.lines)?;
        j.data = even(b.num("FIRSTX"), b.num("LASTX"), b.num("NPOINTS"), b.num("DELTAX"), xf, yf, ys, &starts)?;
    } else if let Some(r) = rec("PEAKTABLE") {
        let n = if norm_label(&r.value).starts_with("(XYW") { 3 } else { 2 };
        let p = pairs(&r.lines, n)?;
        j.data = Data::Sticks(p.into_iter().map(|[x, y]| [x * xf, y * yf]).collect());
    } else if let Some(r) = rec("XYPOINTS") {
        let p = pairs(&r.lines, 2)?;
        j.data = Data::Points(p.into_iter().map(|[x, y]| [x * xf, y * yf]).collect());
    } else {
        ntuples(b, &mut j)?;
    }
    if j.data.count() == 0 {
        return Err("The spectrum has no points".into());
    }
    // NMR abscissae in Hz become ppm.
    if j.x_units == "HZ" && j.data_type.contains("NMR") {
        if let Some(mhz) = j.observe_mhz {
            scale_x(&mut j.data, 1. / mhz);
            j.x_units = "PPM".into()
        }
    }
    Ok(j)
}
fn scale_x(d: &mut Data, k: f64) {
    match d {
        Data::Even { first, step, .. } => {
            *first *= k;
            *step *= k
        }
        Data::Points(p) | Data::Sticks(p) => {
            for q in p {
                q[0] *= k
            }
        }
    }
}
#[allow(clippy::too_many_arguments)]
fn even(
    firstx: Option<f64>,
    lastx: Option<f64>,
    npoints: Option<f64>,
    deltax: Option<f64>,
    xf: f64,
    yf: f64,
    mut ys: Vec<f64>,
    starts: &[(f64, usize)],
) -> Result<Data> {
    if let Some(n) = npoints {
        let n = n.round().max(0.) as usize;
        if ys.len() > n {
            ys.truncate(n)
        }
    }
    let n = ys.len();
    if n == 0 {
        return Err("The spectrum has no points".into());
    }
    let first = firstx.or_else(|| starts.first().map(|s| s.0 * xf)).ok_or("Missing ##FIRSTX")?;
    let step = match (lastx, deltax) {
        (Some(last), _) if n > 1 => (last - first) / (n - 1) as f64,
        (_, Some(d)) => d,
        _ => match starts {
            // From the abscissae of the first two lines.
            [a, b, ..] if b.1 > a.1 => (b.0 - a.0) * xf / (b.1 - a.1) as f64,
            _ => 1.,
        },
    };
    for y in &mut ys {
        *y *= yf
    }
    Ok(Data::Even { first, step, ys })
}
/// `##NTUPLES`: the first page's real (or Y) column.
fn ntuples(b: &Block, j: &mut Jcamp) -> Result<()> {
    let r = b
        .rec
        .iter()
        .find(|r| r.label == "DATATABLE")
        .ok_or("The file has no spectrum data")?;
    let symbols = list(b.get("SYMBOL").unwrap_or(""));
    let col = |sym: &str, l: &str| -> Option<f64> {
        let i = symbols.iter().position(|s| s.eq_ignore_ascii_case(sym))?;
        list(b.get(l)?).get(i).and_then(|v| num(v))
    };
    let units = list(b.get("UNITS").unwrap_or(""));
    let unit = |sym: &str| -> String {
        symbols
            .iter()
            .position(|s| s.eq_ignore_ascii_case(sym))
            .and_then(|i| units.get(i))
            .map(|u| u.to_uppercase())
            .unwrap_or_default()
    };
    let form = norm_label(&r.value);
    if j.data_type.is_empty() {
        j.data_type = b.get("NTUPLES").unwrap_or("").trim().to_uppercase()
    }
    if let Some(y) = form.strip_prefix("(X++(").and_then(|s| s.split("..").next()) {
        let (ys, starts) = xydata(&r.lines)?;
        let xf = col("X", "FACTOR").unwrap_or(1.);
        let yf = col(y, "FACTOR").unwrap_or(1.);
        let n = col("X", "VARDIM");
        j.data = even(col("X", "FIRST"), col("X", "LAST"), n, None, xf, yf, ys, &starts)?;
        if j.x_units.is_empty() {
            j.x_units = unit("X")
        }
        if j.y_units.is_empty() {
            j.y_units = unit(y)
        }
        Ok(())
    } else if form.starts_with("(XY..XY)") {
        let xf = col("X", "FACTOR").unwrap_or(1.);
        let yf = col("Y", "FACTOR").unwrap_or(1.);
        let p = pairs(&r.lines, 2)?;
        j.data = Data::Sticks(p.into_iter().map(|[x, y]| [x * xf, y * yf]).collect());
        Ok(())
    } else {
        Err(format!("Unsupported DATA TABLE form {}", r.value))
    }
}

// ------------------------------------------------------------ writing

/// Compressed (DIFDUP) form of integer ordinates, one line per `per_line`
/// values with the Y check repeated at the start of the next line.
fn difdup(ys: &[i64]) -> String {
    let sqz = |v: i64| -> String {
        let s = v.unsigned_abs().to_string();
        let d = s.as_bytes()[0] - b'0';
        let c = if v < 0 { (b'a' + d - 1) as char } else if d == 0 { '@' } else { (b'A' + d - 1) as char };
        format!("{c}{}", &s[1..])
    };
    let dif = |v: i64| -> String {
        let s = v.unsigned_abs().to_string();
        let d = s.as_bytes()[0] - b'0';
        let c = if v < 0 { (b'j' + d - 1) as char } else if d == 0 { '%' } else { (b'J' + d - 1) as char };
        format!("{c}{}", &s[1..])
    };
    let dup = |n: usize| -> String {
        let s = n.to_string();
        let d = s.as_bytes()[0] - b'0';
        let c = if d == 9 { 's' } else { (b'S' + d - 1) as char };
        format!("{c}{}", &s[1..])
    };
    let mut out = String::new();
    if ys.is_empty() {
        return out;
    }
    out += &sqz(ys[0]);
    let mut i = 1;
    while i < ys.len() {
        let d = ys[i] - ys[i - 1];
        let mut n = 1;
        while i + n < ys.len() && ys[i + n] - ys[i + n - 1] == d {
            n += 1
        }
        out += &dif(d);
        if n > 1 {
            out += &dup(n)
        }
        i += n
    }
    out
}
/// A JCAMP-DX 4.24 file of evenly spaced data in DIFDUP form (`compress`)
/// or plain numbers.
#[allow(clippy::too_many_arguments)]
pub fn write_even(
    title: &str,
    data_type: &str,
    x_units: &str,
    y_units: &str,
    first: f64,
    step: f64,
    ys: &[f64],
    compress: bool,
) -> String {
    let n = ys.len();
    let ymax = ys.iter().fold(0f64, |m, y| m.max(y.abs()));
    // Ordinates as integers with about 7 significant digits.
    let yf = if ymax > 0. { ymax / 9_999_999. } else { 1. };
    let ints: Vec<i64> = ys.iter().map(|y| (y / yf).round() as i64).collect();
    let mut s = String::new();
    let last = first + step * (n.max(1) - 1) as f64;
    let _ = write!(
        s,
        "##TITLE= {title}\n##JCAMP-DX= 4.24\n##DATA TYPE= {data_type}\n##ORIGIN= Bondpaper\n##OWNER= \n\
         ##XUNITS= {x_units}\n##YUNITS= {y_units}\n##XFACTOR= 1\n##YFACTOR= {yf:e}\n\
         ##FIRSTX= {first}\n##LASTX= {last}\n##DELTAX= {step}\n##NPOINTS= {n}\n##FIRSTY= {}\n\
         ##XYDATA= (X++(Y..Y))\n",
        ints.first().map_or(0., |&v| v as f64 * yf)
    );
    let per = 10;
    let mut i = 0;
    while i < n {
        let end = (i + per).min(n);
        let x = first + step * i as f64;
        if compress {
            // The DIF Y check: each line after the first repeats the
            // previous line's last value.
            let from = if i == 0 { 0 } else { i - 1 };
            let x = first + step * from as f64;
            let _ = writeln!(s, "{x}{}", difdup(&ints[from..end]));
        } else {
            let vals: Vec<String> = ints[i..end].iter().map(|v| v.to_string()).collect();
            let _ = writeln!(s, "{x} {}", vals.join(" "));
        }
        i = end
    }
    s + "##END=\n"
}
/// A JCAMP-DX file of a stick spectrum (`##PEAK TABLE= (XY..XY)`).
pub fn write_sticks(title: &str, data_type: &str, x_units: &str, y_units: &str, sticks: &[[f64; 2]]) -> String {
    let mut s = format!(
        "##TITLE= {title}\n##JCAMP-DX= 4.24\n##DATA TYPE= {data_type}\n##ORIGIN= Bondpaper\n##OWNER= \n\
         ##XUNITS= {x_units}\n##YUNITS= {y_units}\n##NPOINTS= {}\n##PEAK TABLE= (XY..XY)\n",
        sticks.len()
    );
    for c in sticks.chunks(5) {
        let v: Vec<String> = c.iter().map(|p| format!("{},{}", p[0], p[1])).collect();
        s += &v.join(" ");
        s.push('\n')
    }
    s + "##END=\n"
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn compressed_forms_decode_by_hand() {
        // 100 102 104 104 104 101 written five ways.
        let want = vec![100., 102., 104., 104., 104., 101.];
        for line in [
            "1 100 102 104 104 104 101",
            "1+100+102+104+104+104+101",
            "1A00A02A04A04A04A01",
            "1A00KK%%l",
            "1A00KT%Tl",
        ] {
            let (x, ys, _) = xy_line(line).unwrap();
            assert_eq!(x, 1., "{line}");
            assert_eq!(ys, want, "{line}");
        }
        // Negative SQZ, decimals and a DUP of an absolute value.
        assert_eq!(xy_line("5a5 b2.5 @T").unwrap().1, vec![-15., -22.5, 0., 0.]);
        // A plain line with exponents.
        assert_eq!(xy_line("1.0E+02 2.5e-1 -3").unwrap().1, vec![0.25, -3.]);
        assert!(xy_line("1 A00 ~").is_err());
        assert!(xy_line("1 J2").is_err(), "a difference needs a value before it");
    }

    #[test]
    fn y_check_is_removed_and_checked() {
        let (ys, starts) = xydata(&["1A00KK", "4A04%%l"]).unwrap();
        assert_eq!(ys, vec![100., 102., 104., 104., 104., 101.]);
        assert_eq!(starts[1], (4., 3));
        assert!(xydata(&["1A00KK", "4A05%%l"]).is_err());
    }

    #[test]
    fn writer_round_trips_both_forms() {
        let ys: Vec<f64> = (0..137).map(|i| ((i as f64) * 0.3).sin() * 1000. + 20.).collect();
        for compress in [true, false] {
            let t = write_even("t", "INFRARED SPECTRUM", "1/CM", "ABSORBANCE", 4000., -2., &ys, compress);
            let j = parse(&t).unwrap();
            let Data::Even { first, step, ys: back } = &j.data else { panic!() };
            assert_eq!((*first, *step), (4000., -2.));
            assert_eq!(back.len(), ys.len());
            for (a, b) in back.iter().zip(&ys) {
                assert!((a - b).abs() < 1e-3, "{a} {b}");
            }
        }
        let st = [[15., 20.], [43., 100.], [58., 35.5]];
        let j = parse(&write_sticks("ms", "MASS SPECTRUM", "M/Z", "RELATIVE ABUNDANCE", &st)).unwrap();
        assert_eq!(j.data, Data::Sticks(st.to_vec()));
    }

    #[test]
    fn hz_become_ppm_and_ntuples_read() {
        let t = "##TITLE= n\n##JCAMP-DX= 5.01\n##DATA TYPE= NMR SPECTRUM\n##.OBSERVE FREQUENCY= 400\n\
                 ##NTUPLES= NMR SPECTRUM\n##VAR_NAME= FREQUENCY, SPECTRUM/REAL, PAGE NUMBER\n\
                 ##SYMBOL= X, R, N\n##UNITS= HZ, ARBITRARY UNITS,\n##FIRST= 4000, 5,\n##LAST= 0, 1,\n\
                 ##FACTOR= 1, 1,\n##VAR_DIM= 5, 5,\n##PAGE= N=1\n##DATA TABLE= (X++(R..R)), XYDATA\n\
                 4000 5 4 3\n1000 2 1\n##END NTUPLES= NMR SPECTRUM\n##END=\n";
        let j = parse(t).unwrap();
        assert_eq!(j.x_units, "PPM");
        let Data::Even { first, step, ys } = j.data else { panic!() };
        assert_eq!((first, step, ys), (10., -2.5, vec![5., 4., 3., 2., 1.]));
    }

    #[test]
    fn refuses_what_is_not_jcamp() {
        assert!(parse("hello").is_err());
        assert!(parse("##TITLE= x\n##JCAMP-DX= 4.24\n##END=").is_err());
        assert!(parse("##TITLE= x\n##XYDATA= (X++(Y..Y))\n1 2 3 4\n##END=").is_ok());
    }
}
