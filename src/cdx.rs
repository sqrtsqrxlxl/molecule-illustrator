//! Structure-only CDX binary exchange. Unknown drawable objects are rejected.
use crate::{files::Result, model::*};
use emath::vec2;
use std::collections::HashMap;
const HEADER: &[u8] = b"VjCD0100\x04\x03\x02\x01\0\0\0\0\0\0\0\0\0\0";
const UNIT: f32 = 65536. * 30. / L;
fn take<'a>(data: &mut &'a [u8], n: usize) -> Result<&'a [u8]> {
    let (a, b) = data.split_at_checked(n).ok_or("Truncated CDX record")?;
    *data = b;
    Ok(a)
}
fn short(s: &[u8]) -> Result<u16> {
    Ok(u16::from_le_bytes(
        s.try_into().map_err(|_| "Invalid CDX short")?,
    ))
}
fn long(s: &[u8]) -> Result<u32> {
    Ok(u32::from_le_bytes(
        s.try_into().map_err(|_| "Invalid CDX integer")?,
    ))
}
fn object(out: &mut Vec<u8>, tag: u16, id: usize) {
    out.extend(tag.to_le_bytes());
    out.extend((id as u32).to_le_bytes())
}
fn prop(out: &mut Vec<u8>, tag: u16, value: &[u8]) {
    out.extend(tag.to_le_bytes());
    out.extend((value.len() as u16).to_le_bytes());
    out.extend(value)
}
impl Doc {
    pub fn from_cdx(data: &[u8]) -> Result<Self> {
        let mut src = data
            .strip_prefix(HEADER)
            .ok_or("Expected a CDX binary document")?;
        let mut doc = Self::default();
        let mut stack = vec![];
        let mut visibility = vec![false];
        let mut ids = HashMap::new();
        let mut edges = vec![];
        let mut pages = 0;
        let mut pos = None;
        let mut a = None;
        let mut b = None;
        let mut order = 1;
        let mut display = 0;
        let mut display2 = 0;
        let mut double = 0;
        let mut zorder = None;
        while !src.is_empty() {
            let t = short(take(&mut src, 2)?)?;
            if t == 0 {
                if visibility.len() > 1 {
                    visibility.pop();
                }
                match stack.pop() {
                    Some(0x8004) => {
                        if doc.atoms.last().unwrap().number.empty() {
                            doc.atoms.last_mut().unwrap().number.hidden = false
                        }
                        doc.atoms.last_mut().unwrap().p =
                            pos.take().ok_or("Missing CDX position")?
                    }
                    Some(0x8005) => {
                        let name = |v: u16| {
                            crate::exchange::CDX_DISPLAY
                                .get(v as usize)
                                .copied()
                                .ok_or("Unsupported CDX bond display")
                        };
                        let (style, reverse) = crate::exchange::bond_kind(
                            crate::exchange::cdx_order_name(order)?,
                            name(display)?,
                            if display2 == 0 { "" } else { name(display2)? },
                        )
                        .map_err(|_| "Unsupported CDX bond")?;
                        if reverse {
                            std::mem::swap(&mut a, &mut b)
                        }
                        edges.push((
                            a.take().ok_or("Missing start")?,
                            b.take().ok_or("Missing end")?,
                            style,
                            crate::exchange::cdx_double_pos_value(double),
                            zorder.take(),
                        ));
                        order = 1;
                        display = 0;
                        display2 = 0;
                        double = 0;
                    }
                    None if !src.is_empty() => return Err("Unexpected CDX terminator".into()),
                    _ => {}
                }
                continue;
            }
            if t >= 0x8000 {
                let id = long(take(&mut src, 4)?)?;
                let parent = stack.last().copied().unwrap_or(0);
                match (parent, t) {
                    (0, 0x8000) => {}
                    (0x8000, 0x8001) => pages += 1,
                    (0x8001 | 0x8002, 0x8002 | 0x8003) => {}
                    (0x8003, 0x8004) => {
                        if ids.insert(id, doc.add(emath::Vec2::ZERO, "C")).is_some() {
                            return Err("Duplicate CDX atom".into());
                        }
                    }
                    (0x8003, 0x8005) | (0x8004, 0x8006) => {}
                    _ => return Err(format!("Unsupported CDX object 0x{t:04x}")),
                }
                let show = *visibility.last().unwrap();
                visibility.push(show);
                if t == 0x8004 {
                    doc.atoms.last_mut().unwrap().number.hidden = !show
                }
                stack.push(t);
                continue;
            }
            let n = short(take(&mut src, 2)?)?;
            let n = if n == 65535 {
                long(take(&mut src, 4)?)? as usize
            } else {
                n as usize
            };
            let s = take(&mut src, n)?;
            if t == 0x43c {
                if n != 1 || s[0] > 1 {
                    return Err("Invalid atom number visibility".into());
                }
                *visibility.last_mut().unwrap() = s[0] == 1;
                if stack.last() == Some(&0x8004) {
                    doc.atoms.last_mut().unwrap().number.hidden = s[0] == 0
                }
                continue;
            }
            match stack.last() {
                Some(0x8004) => {
                    let atom = doc.atoms.last_mut().unwrap();
                    match t {
                        0x200 if n == 8 => {
                            pos = Some(
                                vec2(long(&s[4..])? as i32 as f32, long(&s[..4])? as i32 as f32)
                                    / UNIT,
                            )
                        }
                        0x400 => match short(s)? {
                            0 | 1 => {}
                            12 => atom.e = "*".into(),
                            _ => return Err("Unsupported CDX node".into()),
                        },
                        0x402 => {
                            let z = short(s)? as usize;
                            atom.e = ELEMENTS
                                .iter()
                                .find(|e| e.1 == z)
                                .ok_or("Unsupported CDX element")?
                                .0
                                .into()
                        }
                        0x439 => {
                            let runs =
                                short(s.get(..2).ok_or("Missing atom number header")?)? as usize;
                            let text = s.get(2 + runs * 10..).ok_or("Truncated atom number")?;
                            if !text.is_ascii() {
                                return Err("Use CDXML for non-ASCII atom numbers".into());
                            }
                            atom.number.text = String::from_utf8_lossy(text).into_owned()
                        }
                        0x420 => atom.isotope = short(s)?,
                        0x421 if n == 1 => atom.q = s[0] as i8 as i32,
                        0x422 if n == 1 => atom.radical = Radical::decode(i32::from(s[0]))?,
                        0x42b => {
                            atom.fixed_h = Some(
                                u8::try_from(short(s)?).map_err(|_| "Invalid hydrogen count")?,
                            )
                        }
                        0x421..=0x422 => {
                            return Err("Unsupported isotope, charge or radical".into())
                        }
                        _ => {}
                    }
                }
                Some(0x8005) => match t {
                    0x600 => order = short(s)?,
                    0x601 => display = short(s)?,
                    0x602 => display2 = short(s)?,
                    0x603 => double = short(s)?,
                    0x000a if n == 2 => zorder = Some(short(s)? as i16 as i64),
                    0x604 => a = Some(long(s)?),
                    0x605 => b = Some(long(s)?),
                    _ => {}
                },
                None => return Err("Invalid CDX hierarchy".into()),
                _ => {}
            }
        }
        if !stack.is_empty() || pages != 1 || ids.is_empty() {
            return Err("Expected a complete single-page structure".into());
        }
        let mut z = vec![];
        for (a, b, k, pos, order) in edges {
            doc.bonds.push(Bond(
                *ids.get(&a).ok_or("Bad CDX bond start")?,
                *ids.get(&b).ok_or("Bad CDX bond end")?,
                k,
            ));
            if pos != DoublePos::Auto {
                doc.set_double_pos(doc.bonds.len() - 1, pos)
            }
            z.push(order)
        }
        let mut doc = doc.validate()?;
        crate::exchange::apply_z(&mut doc, &z);
        Ok(doc)
    }
    pub fn to_cdx(&self) -> Result<Vec<u8>> {
        if crate::labels::has_custom(self) {
            return crate::labels::expanded(self).to_cdx();
        }
        self.check_unmapped()?;
        if self.atoms.iter().any(|a| special(&a.e)) {
            return Err("Use CDXML for special atoms".into());
        }
        if self.atoms.is_empty()
            || !self.notes.is_empty()
            || !self.figures.is_empty()
            || !self.arrows.is_empty()
        {
            return Err("CDX currently exports structures only".into());
        }
        let mut out = HEADER.to_vec();
        object(&mut out, 0x8000, 0);
        object(&mut out, 0x8001, 1);
        let mut id = self.atoms.len() + 2;
        let mut seen = vec![false; self.atoms.len()];
        for i in 0..self.atoms.len() {
            if seen[i] {
                continue;
            }
            object(&mut out, 0x8003, id);
            id += 1;
            let group = self.component(i);
            for &j in &group {
                seen[j] = true;
                let a = &self.atoms[j];
                object(&mut out, 0x8004, j + 2);
                let mut coords = vec![];
                for x in [a.p.y, a.p.x] {
                    if (x * UNIT).abs() >= i32::MAX as f32 {
                        return Err("CDX coordinate out of range".into());
                    }
                    coords.extend(((x * UNIT).round() as i32).to_le_bytes())
                }
                prop(&mut out, 0x200, &coords);
                if a.e == "*" {
                    prop(&mut out, 0x400, &12u16.to_le_bytes())
                } else if a.e != "C" {
                    prop(
                        &mut out,
                        0x402,
                        &(ELEMENTS[element(&a.e).unwrap()].1 as u16).to_le_bytes(),
                    )
                }
                if !a.number.empty() {
                    if !a.number.text.is_ascii() {
                        return Err("Use CDXML for non-ASCII atom numbers".into());
                    }
                    let mut s = vec![0, 0];
                    s.extend(a.number.text.as_bytes());
                    prop(&mut out, 0x439, &s);
                    prop(&mut out, 0x43c, &[u8::from(!a.number.hidden)]);
                }
                if let Some(h) = a.fixed_h {
                    prop(&mut out, 0x42b, &u16::from(h).to_le_bytes())
                }
                if !a.radical.absent() {
                    prop(&mut out, 0x422, &[a.radical as u8])
                }
                if a.isotope != 0 {
                    prop(&mut out, 0x420, &a.isotope.to_le_bytes())
                }
                if a.q != 0 {
                    prop(&mut out, 0x421, &[a.q as u8])
                }
                out.extend([0, 0]);
            }
            for (bi, &Bond(a, b, k)) in self.bonds.iter().enumerate() {
                if !group.contains(&a) {
                    continue;
                }
                if crate::query::is_query_bond(k) {
                    return Err("Use CDXML for query bonds".into());
                }
                object(&mut out, 0x8005, id);
                id += 1;
                let z = crate::exchange::z_order(self, bi).min(i16::MAX as usize) as u16;
                prop(&mut out, 0x000a, &z.to_le_bytes());
                prop(&mut out, 0x604, &((a + 2) as u32).to_le_bytes());
                prop(&mut out, 0x605, &((b + 2) as u32).to_le_bytes());
                let (order, display, display2) = crate::exchange::cdxml_bond(k);
                if !order.is_empty() {
                    prop(&mut out, 0x600, &crate::exchange::cdx_order(order).to_le_bytes())
                }
                if !display.is_empty() {
                    prop(&mut out, 0x601, &crate::exchange::cdx_display(display).to_le_bytes())
                }
                if !display2.is_empty() {
                    prop(&mut out, 0x602, &crate::exchange::cdx_display(display2).to_le_bytes())
                }
                if let Some(p) = crate::exchange::cdx_double_pos(self.meta(bi).pos) {
                    prop(&mut out, 0x603, &p.to_le_bytes())
                }
                out.extend([0, 0])
            }
            out.extend([0, 0])
        }
        out.extend([0; 6]);
        Ok(out)
    }
}
