//! Galactic / Thermo SPC spectra (R7-6).
//!
//! An SPC file is a 512-byte header (new format, little-endian `K` or
//! big-endian `L` version byte) or a 256-byte header (old `M` format)
//! followed by one or more subfiles, each with a 32-byte subheader and its
//! ordinates. X values are evenly spaced between the first and last x of
//! the header, or given once for all subfiles (`TXVALS`), or per subfile
//! (`TXYXYS`). Y values are IEEE floats when the exponent byte is 0x80, and
//! otherwise 32-bit (or, with `TSPREC`, 16-bit) integers scaled by
//! 2^(exponent − 32) or 2^(exponent − 16); the old format stores 32-bit
//! integers with their two 16-bit words swapped.
//!
//! The first subfile becomes the spectrum; further subfiles of a multifile
//! become overlays on the same axes. The experiment type and the axis unit
//! codes give the kind of spectrum and the axis labels.
use crate::{
    files::Result,
    model::Doc,
    spectrum::{Class, Spectrum, MAX_POINTS},
    spectrum_ext::{Overlay, MAX_OVERLAYS, OVERLAY_COLORS},
};

const TSPREC: u8 = 0x01;
const TMULTI: u8 = 0x04;
const TXYXYS: u8 = 0x40;
const TXVALS: u8 = 0x80;

struct Reader<'a> {
    b: &'a [u8],
    big: bool,
}
impl Reader<'_> {
    fn bytes<const N: usize>(&self, at: usize) -> Result<[u8; N]> {
        let s = self.b.get(at..at + N).ok_or("The SPC file is cut short")?;
        let mut a = [0u8; N];
        a.copy_from_slice(s);
        if self.big {
            a.reverse()
        }
        Ok(a)
    }
    fn i16(&self, at: usize) -> Result<i16> {
        Ok(i16::from_le_bytes(self.bytes(at)?))
    }
    fn u32(&self, at: usize) -> Result<u32> {
        Ok(u32::from_le_bytes(self.bytes(at)?))
    }
    fn i32(&self, at: usize) -> Result<i32> {
        Ok(i32::from_le_bytes(self.bytes(at)?))
    }
    fn f32(&self, at: usize) -> Result<f32> {
        Ok(f32::from_le_bytes(self.bytes(at)?))
    }
    fn f64(&self, at: usize) -> Result<f64> {
        Ok(f64::from_le_bytes(self.bytes(at)?))
    }
    fn text(&self, at: usize, len: usize) -> String {
        let s = self.b.get(at..(at + len).min(self.b.len())).unwrap_or(&[]);
        let end = s.iter().position(|&c| c == 0).unwrap_or(s.len());
        // Latin-1 text.
        s[..end].iter().map(|&c| c as char).collect::<String>().trim().to_string()
    }
}

/// One subfile: x (evenly spaced or given) and y.
struct Sub {
    xs: Option<Vec<f64>>,
    ys: Vec<f64>,
    z: f32,
}

/// Kind of spectrum from the experiment type and the x unit.
fn class_of(exper: u8, xtype: u8) -> Class {
    match exper {
        1..=3 | 14 => Class::Chromatogram,
        4 | 5 if xtype == 13 => Class::Raman,
        4 | 5 => Class::Infrared,
        7 => Class::UVVis,
        8 => Class::XRayDiffraction,
        9 => Class::MassSpectrum,
        10 => Class::Nmr,
        11 => Class::Raman,
        12 => Class::Fluorescence,
        13 => Class::Atomic,
        _ => match xtype {
            1 => Class::Infrared,
            13 => Class::Raman,
            9 => Class::MassSpectrum,
            10 => Class::Nmr,
            3 => Class::UVVis,
            4 | 5 => Class::Chromatogram,
            _ => Class::Unknown,
        },
    }
}
/// CDXML `XType` and the axis label of an SPC x unit code.
fn x_unit(code: u8) -> (&'static str, &'static str) {
    match code {
        1 => ("Wavenumbers", "cm-1"),
        2 => ("Microns", "µm"),
        3 => ("Other", "nm"),
        4 => ("Other", "s"),
        5 => ("Other", "min"),
        6 => ("Hertz", "Hz"),
        7 => ("Other", "kHz"),
        8 => ("Other", "MHz"),
        9 => ("MassUnits", "m/z"),
        10 => ("PartsPerMillion", "ppm"),
        11 => ("Other", "days"),
        12 => ("Other", "years"),
        13 => ("Wavenumbers", "Raman shift (cm-1)"),
        14 => ("Other", "eV"),
        16 => ("Other", "diode"),
        17 => ("Other", "channel"),
        18 => ("Other", "degrees"),
        19 => ("Other", "°F"),
        20 => ("Other", "°C"),
        21 => ("Other", "K"),
        22 => ("Other", "points"),
        23 => ("Other", "ms"),
        24 => ("Other", "µs"),
        25 => ("Other", "ns"),
        26 => ("Other", "GHz"),
        27 => ("Other", "cm"),
        28 => ("Other", "m"),
        29 => ("Other", "mm"),
        30 => ("Other", "h"),
        _ => ("Unknown", ""),
    }
}
/// CDXML `YType`, the axis label and peaks-point-down of an SPC y code.
fn y_unit(code: u8) -> (&'static str, &'static str, bool) {
    match code {
        1 => ("Other", "Interferogram", false),
        2 => ("Absorbance", "Absorbance", false),
        3 => ("Other", "Kubelka-Munk", false),
        4 => ("Other", "Counts", false),
        5 => ("Other", "V", false),
        6 => ("Other", "degrees", false),
        7 => ("Other", "mA", false),
        8 => ("Other", "mm", false),
        9 => ("Other", "mV", false),
        10 => ("Other", "log(1/R)", false),
        11 => ("Other", "%", false),
        12 => ("Other", "Intensity", false),
        13 => ("Other", "Relative intensity", false),
        14 => ("Other", "Energy", false),
        16 => ("Other", "dB", false),
        19 => ("Other", "°F", false),
        20 => ("Other", "°C", false),
        21 => ("Other", "K", false),
        22 => ("Other", "Refractive index", false),
        23 => ("Other", "Extinction coeff.", false),
        24 => ("Other", "Real", false),
        25 => ("Other", "Imaginary", false),
        26 => ("Other", "Complex", false),
        128 => ("Transmittance", "Transmittance", true),
        129 => ("Other", "Reflectance", true),
        130 => ("ArbitraryUnits", "", true),
        131 => ("Other", "Emission", false),
        _ => ("ArbitraryUnits", "", false),
    }
}

/// Y values of one subfile at `at`; (values, bytes used).
fn ordinates(r: &Reader, at: usize, n: usize, exp: i32, flags: u8, old: bool) -> Result<(Vec<f64>, usize)> {
    let mut ys = Vec::with_capacity(n);
    if exp == -128 || exp == 128 {
        for i in 0..n {
            ys.push(f64::from(r.f32(at + 4 * i)?))
        }
        return Ok((ys, 4 * n));
    }
    if flags & TSPREC != 0 {
        let k = 2f64.powi(exp - 16);
        for i in 0..n {
            ys.push(f64::from(r.i16(at + 2 * i)?) * k)
        }
        return Ok((ys, 2 * n));
    }
    let k = 2f64.powi(exp - 32);
    for i in 0..n {
        let v = if old {
            // Old format: high word first, each word little-endian.
            let b = r.b.get(at + 4 * i..at + 4 * i + 4).ok_or("The SPC file is cut short")?;
            i32::from_le_bytes([b[2], b[3], b[0], b[1]])
        } else {
            r.i32(at + 4 * i)?
        };
        ys.push(f64::from(v) * k)
    }
    Ok((ys, 4 * n))
}

/// Spectra of an SPC file: the first subfile with the others as overlays.
pub fn parse(b: &[u8]) -> Result<Spectrum> {
    if b.len() < 256 {
        return Err("Not an SPC file (too short)".into());
    }
    let flags = b[0];
    let version = b[1];
    let (big, old) = match version {
        0x4B => (false, false),
        0x4C => (true, false),
        0x4D => (false, true),
        _ => return Err("Not an SPC file (unknown version byte)".into()),
    };
    let r = Reader { b, big };
    let (exper, exp, npts, first, last, nsub, xtype, ytype, title, mut at);
    if old {
        exper = 0;
        exp = i32::from(r.i16(2)?);
        npts = r.f32(4)?.round().max(0.) as usize;
        first = f64::from(r.f32(8)?);
        last = f64::from(r.f32(12)?);
        xtype = b[16];
        ytype = b[17];
        title = r.text(64, 130);
        nsub = if flags & TMULTI != 0 { usize::MAX } else { 1 };
        at = 224;
    } else {
        if b.len() < 512 {
            return Err("Not an SPC file (header cut short)".into());
        }
        exper = b[2];
        exp = i32::from(b[3] as i8);
        npts = r.u32(4)? as usize;
        first = r.f64(8)?;
        last = r.f64(16)?;
        nsub = if flags & TMULTI != 0 { (r.u32(24)? as usize).max(1) } else { 1 };
        xtype = b[28];
        ytype = b[29];
        title = r.text(88, 130);
        at = 512;
    }
    if !(first.is_finite() && last.is_finite()) {
        return Err("The SPC file has no valid x range".into());
    }
    if flags & TXYXYS == 0 && (npts == 0 || npts > MAX_POINTS) {
        return Err(format!("The SPC file has {npts} points per subfile"));
    }
    let mut shared_x = None;
    if flags & TXVALS != 0 && flags & TXYXYS == 0 {
        let mut xs = Vec::with_capacity(npts);
        for i in 0..npts {
            xs.push(f64::from(r.f32(at + 4 * i)?))
        }
        at += 4 * npts;
        shared_x = Some(xs);
    }
    let mut subs: Vec<Sub> = vec![];
    while subs.len() < nsub && subs.len() <= MAX_OVERLAYS && at + 32 <= b.len() {
        let sub_exp = i32::from(b[at + 1] as i8);
        let z = r.f32(at + 4)?;
        let sub_n = r.u32(at + 16)? as usize;
        at += 32;
        let n = if flags & TXYXYS != 0 { sub_n } else { npts };
        if n == 0 || n > MAX_POINTS {
            return Err(format!("An SPC subfile has {n} points"));
        }
        let xs = if flags & TXYXYS != 0 {
            let mut xs = Vec::with_capacity(n);
            for i in 0..n {
                xs.push(f64::from(r.f32(at + 4 * i)?))
            }
            at += 4 * n;
            Some(xs)
        } else {
            shared_x.clone()
        };
        let e = if flags & TMULTI != 0 && !old { sub_exp } else { exp };
        let (ys, used) = ordinates(&r, at, n, e, flags, old)?;
        at += used;
        subs.push(Sub { xs, ys, z });
        if old && flags & TMULTI == 0 {
            break;
        }
    }
    if subs.is_empty() {
        return Err("The SPC file holds no data".into());
    }
    let class = class_of(exper, xtype);
    let (x_type, x_label) = x_unit(xtype);
    let (y_type, y_label, inverted) = y_unit(ytype);
    let multi = subs.len() > 1;
    let fill = |s: &mut Spectrum, sub: &Sub| {
        match &sub.xs {
            Some(xs) => {
                s.points = xs.iter().zip(&sub.ys).map(|(&x, &y)| [x, y]).filter(|p| p[0].is_finite()).collect();
                s.sticks = class == Class::MassSpectrum && flags & TXYXYS != 0;
                s.ys.clear();
            }
            None => {
                s.x_first = first;
                s.x_step = if sub.ys.len() > 1 { (last - first) / (sub.ys.len() - 1) as f64 } else { 1. };
                if s.x_step == 0. {
                    s.x_step = 1.
                }
                s.ys = sub.ys.clone();
            }
        }
    };
    let name = |k: usize, sub: &Sub| -> String {
        let base = if title.is_empty() { "SPC spectrum".to_string() } else { title.clone() };
        if !multi {
            base
        } else if sub.z != 0. && sub.z.is_finite() {
            format!("{base} · z = {}", sub.z)
        } else {
            format!("{base} · {}", k + 1)
        }
    };
    let mut s = Spectrum {
        class,
        x_type: x_type.into(),
        y_type: y_type.into(),
        x_label: x_label.into(),
        y_label: y_label.into(),
        title: name(0, &subs[0]),
        inverted,
        ..Default::default()
    };
    fill(&mut s, &subs[0]);
    if s.count() == 0 {
        return Err("The SPC file holds no data".into());
    }
    s.finish(false);
    for (k, sub) in subs.iter().enumerate().skip(1) {
        let mut t = Spectrum::default();
        fill(&mut t, sub);
        let mut o = Overlay::from_spectrum(&t, OVERLAY_COLORS[(k - 1) % OVERLAY_COLORS.len()]);
        o.title = name(k, sub);
        o.class = class;
        o.x_type = s.x_type.clone();
        o.y_type = s.y_type.clone();
        o.x_label = s.x_label.clone();
        o.y_label = s.y_label.clone();
        if s.overlays.len() < MAX_OVERLAYS && o.count() > 0 {
            s.overlays.push(o)
        }
    }
    if !s.valid() {
        return Err("The SPC file has values Bondpaper cannot draw".into());
    }
    Ok(s)
}
/// A document holding the spectrum of an SPC file.
pub fn doc_from_spc(b: &[u8]) -> Result<Doc> {
    let s = parse(b)?;
    let mut d = crate::docstyle::new_doc();
    d.figures.push(crate::spectrum::figure(s, emath::Vec2::ZERO));
    d.validate()
}

/// SPC writing for tests: the new little-endian format with float or
/// 32-bit integer ordinates.
#[cfg(test)]
pub mod write {
    pub struct Sub {
        pub xs: Option<Vec<f32>>,
        pub ys: Vec<f64>,
    }
    /// `exp` = None writes floats; Some(e) writes integers scaled by 2^(e−32)
    /// (16-bit integers scaled by 2^(e−16) when `short`).
    #[allow(clippy::too_many_arguments)]
    pub fn spc(flags: u8, exper: u8, xtype: u8, ytype: u8, first: f64, last: f64, memo: &str, exp: Option<i8>, short: bool, shared_x: Option<&[f32]>, subs: &[Sub]) -> Vec<u8> {
        let mut h = vec![0u8; 512];
        let flags = flags | if short { super::TSPREC } else { 0 } | if subs.len() > 1 { super::TMULTI } else { 0 } | if shared_x.is_some() { super::TXVALS } else { 0 };
        h[0] = flags;
        h[1] = 0x4B;
        h[2] = exper;
        h[3] = exp.map_or(0x80, |e| e as u8);
        let npts = subs[0].ys.len() as u32;
        h[4..8].copy_from_slice(&npts.to_le_bytes());
        h[8..16].copy_from_slice(&first.to_le_bytes());
        h[16..24].copy_from_slice(&last.to_le_bytes());
        h[24..28].copy_from_slice(&(subs.len() as u32).to_le_bytes());
        h[28] = xtype;
        h[29] = ytype;
        for (i, c) in memo.bytes().take(129).enumerate() {
            h[88 + i] = c
        }
        if let Some(xs) = shared_x {
            for x in xs {
                h.extend(x.to_le_bytes())
            }
        }
        for (k, s) in subs.iter().enumerate() {
            let mut sh = vec![0u8; 32];
            sh[1] = exp.map_or(0x80, |e| e as u8);
            sh[2..4].copy_from_slice(&(k as u16).to_le_bytes());
            sh[4..8].copy_from_slice(&(k as f32 * 10.).to_le_bytes());
            sh[16..20].copy_from_slice(&(s.ys.len() as u32).to_le_bytes());
            h.extend(sh);
            if let Some(xs) = &s.xs {
                for x in xs {
                    h.extend(x.to_le_bytes())
                }
            }
            for &y in &s.ys {
                match exp {
                    None => h.extend((y as f32).to_le_bytes()),
                    Some(e) if short => h.extend(((y / 2f64.powi(i32::from(e) - 16)).round() as i16).to_le_bytes()),
                    Some(e) => h.extend(((y / 2f64.powi(i32::from(e) - 32)).round() as i32).to_le_bytes()),
                }
            }
        }
        h
    }
}
